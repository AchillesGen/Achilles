#include "Achilles/fortran/FNuclearModel.hh"
#include "Achilles/FourVector.hh"
#include "Achilles/Nucleus.hh"
#include "Achilles/Particle.hh"

#include <cmath>

using achilles::FortranModel;
using achilles::NuclearModel;

FortranModel::FortranModel(const YAML::Node &config, const YAML::Node &form_factor,
                           FormFactorBuilder &builder = FormFactorBuilder::Instance())
    : NuclearModel(form_factor, builder),
      m_ward{ToEnum(config["NuclearModel"]["Ward"].as<std::string>())} {
    // Setup fortran side
    auto modelname = config["NuclearModel"]["Name"].as<std::string>();
    size_t len_model = modelname.size();
    auto cmodelname = std::make_unique<char[]>(len_model + 1);
    strcpy(cmodelname.get(), modelname.c_str());

    if(!CreateModel(cmodelname.get(), m_model)) {
        auto msg = fmt::format(
            "NuclearModel: Invalid model requested {}. Please ensure the model is registered",
            modelname);
        throw std::runtime_error(msg);
    }

    // Load model parameters from yml file
    if(config["NuclearModel"]["ModelParamsFile"]) {
        auto Model_Params = LoadModelParams(config);
        for(const auto &params : Model_Params["Parameters"]) {
            param_map[params.first.as<std::string>()] = params.second.as<double>();
        }
    }

    // Load Configuration, currently sets up spectral functions only
    auto filename = config["NuclearModel"]["ConfigFile"].as<std::string>();
    size_t len = filename.size();
    auto cfilename = std::make_unique<char[]>(len + 1);
    strcpy(cfilename.get(), filename.c_str());

    if(!InitModel(cfilename.get(), &param_map, m_model)) {
        auto msg = fmt::format("NuclearModel: Could not initialize model {} using file {}.",
                               modelname, filename);
        throw std::runtime_error(msg);
    }

    if(config["NuclearModel"]["PauliBlocking"])
        throw std::runtime_error("FortranModel: the PauliBlocking option was removed; the primary "
                                 "vertex is always Pauli "
                                 "blocked like the cascade, following the nucleus' FermiGas Type");
}

// Tabulate, on p in 1 MeV steps, the fraction of tau-nucleons (tau=proton,neutron) that
// the cascade would NOT block for an outgoing momentum p. Averaged over r, the fraction
// is the nucleon density r^2 rho_tau(r) where p >= kF_tau(r) over the total density sum.
// Global FG makes kF constant, so this reduces to a step at kF.
void FortranModel::SetNucleus(std::shared_ptr<Nucleus> nucleus) {
    m_pauli_unblocked_p.clear();
    m_pauli_unblocked_n.clear();
    if(!nucleus || nucleus->NNucleons() <= 1) return; // free nucleon: nothing to block

    constexpr size_t npts = 1001, nr = 4000;
    const double rmax = nucleus->Radius(), dr = rmax / static_cast<double>(nr);
    for(const auto &pid : {PID::proton(), PID::neutron()}) {
        std::vector<double> weight(nr), kf(nr);
        double total = 0;
        for(size_t i = 0; i < nr; ++i) {
            const double r = (static_cast<double>(i) + 0.5) * dr;
            weight[i] =
                r * r * (pid == PID::proton() ? nucleus->ProtonRho(r) : nucleus->NeutronRho(r));
            kf[i] = nucleus->FermiMomentum(r, pid);
            total += weight[i];
        }
        auto &table = pid == PID::proton() ? m_pauli_unblocked_p : m_pauli_unblocked_n;
        table.resize(npts);
        for(size_t j = 0; j < npts; ++j) {
            const double p = static_cast<double>(j) * m_pauli_dp;
            double unblocked = 0;
            for(size_t i = 0; i < nr; ++i)
                if(p >= kf[i]) unblocked += weight[i];
            table[j] = total > 0 ? unblocked / total : 1.0;
        }
    }
    spdlog::info("FortranModel: primary-vertex Pauli blocking as in the cascade for {}",
                 nucleus->ToString());
}

// Probability that the outgoing nucleon is not Pauli blocked, averaged over where the struck
// nucleon sits; 1 for hydrogen / no nucleus.
double FortranModel::PauliBlockingFactor(const Particle &nucleon) const {
    const auto &table = nucleon.ID() == PID::proton() ? m_pauli_unblocked_p : m_pauli_unblocked_n;
    if(table.empty() || !nucleon.Info().IsNucleon()) return 1.0;
    const double x = nucleon.Momentum().Vec3().Magnitude() / m_pauli_dp;
    if(x >= static_cast<double>(table.size() - 1)) return 1.0;
    const auto i = static_cast<size_t>(x);
    return table[i] + (x - static_cast<double>(i)) * (table[i + 1] - table[i]);
}

NuclearModel::Currents FortranModel::CalcCurrents(const std::vector<Particle> &had_in,
                                                  const std::vector<Particle> &had_out,
                                                  const std::vector<Particle> &had_spect,
                                                  const FourVector &qVec,
                                                  const FFInfoMap &ff) const {
    // Special case for hydrogen and free neutron
    if(had_in[0].ID() == PID::neutron() && is_hydrogen) return {};
    if(had_in[0].ID() == PID::proton() && is_free_neutron) return {};

    NuclearModel::Currents result;

    // Amplitude scales as sqrt of the unblocked probability, so that |J|^2 picks up the factor
    const double pauli = PauliBlockingFactor(had_out[0]);
    if(pauli <= 0) return {};
    const double pauli_amp = std::sqrt(pauli);

    // Create momentum variables to pass to fortran
    const size_t nin = had_in.size();
    const size_t nout = had_out.size();
    const size_t nspect = had_spect.size();

    auto omega = qVec[0];

    auto ffVals = EvalFormFactor(-qVec.M2() / 1.0_GeV / 1.0_GeV);
    std::vector<long> pids_in;
    std::vector<long> pids_out;
    std::vector<long> pids_spect;
    std::vector<FourVector> moms;
    for(const auto &part : had_in) {
        pids_in.push_back(part.ID());
        moms.push_back(part.Momentum());
    }
    for(const auto &part : had_out) {
        pids_out.push_back(part.ID());
        moms.push_back(part.Momentum());
    }
    for(const auto &part : had_spect) {
        pids_spect.push_back(part.ID());
        moms.push_back(part.Momentum());
    }

    // Loop over the pid of q
    for(const auto &ffinfo : ff) {
        // Load the form factors to pass to fortran
        // TODO: Have the model specify the needed form factors to load.
        //       This will be needed outside the interface as well
        auto formfactors = CouplingsFF(ffVals, ffinfo.second);

        // Get current from fortran and convert to right format
        std::complex<double> *cur = new std::complex<double>[NSpins() * 4];

        std::map<std::string, std::complex<double>> ffmap;
        for(const auto &factor : formfactors) { ffmap[ToString(factor.first)] = factor.second; }

        GetCurrents(m_model, pids_in.data(), pids_out.data(), pids_spect.data(), moms.data(), nin,
                    nout, nspect, &qVec, &ffmap, cur, NSpins(), 4);

        // Convert from array to Current
        for(size_t j = 0; j < NSpins(); ++j) {
            std::vector<std::complex<double>> tmp(4);
            for(size_t k = 0; k < tmp.size(); ++k) { tmp[k] = pauli_amp * cur[j + NSpins() * k]; }
            result[ffinfo.first].push_back(tmp);
        }

        // Correct the Ward identity
        for(auto &subcur : result[ffinfo.first]) {
            switch(m_ward) {
            case WardGauge::None:
                continue;
                break;
            case WardGauge::Coulomb:
                CoulombGauge(subcur, qVec, omega);
                break;
            case WardGauge::Weyl:
                WeylGauge(subcur, qVec, omega);
                break;
            case WardGauge::Landau:
                LandauGauge(subcur, qVec);
                break;
            }
        }

        delete[] cur;
        cur = nullptr;
    }

    return result;
}

// Returns weight from nuclear ground state (i.e. SF or FG)
double FortranModel::InitialStateWeight(const std::vector<Particle> &had_in,
                                        const std::vector<Particle> &had_spect, size_t nproton,
                                        size_t nneutron) const {
    if(is_hydrogen) return had_in[0].ID() == PID::proton() ? 1 : 0;
    if(is_free_neutron) return had_in[0].ID() == PID::neutron() ? 1 : 0;

    size_t nin = had_in.size();
    size_t nspect = had_spect.size();
    std::vector<long> pids_in;
    std::vector<long> pids_spect;
    std::vector<FourVector> moms;
    for(const auto &part : had_in) {
        pids_in.push_back(part.ID());
        moms.push_back(part.Momentum());
    }

    for(const auto &part : had_spect) {
        pids_spect.push_back(part.ID());
        moms.push_back(part.Momentum());
    }

    return GetInitialStateWeight(m_model, pids_in.data(), pids_spect.data(), moms.data(), nin,
                                 nspect, nproton, nneutron);
}

std::unique_ptr<NuclearModel> FortranModel::Construct(const YAML::Node &config) {
    auto form_factor = LoadFormFactor(config);
    return std::make_unique<FortranModel>(config, form_factor);
}

// Return name of initial state phase space needed
std::string FortranModel::PhaseSpace(PID nuc_pid) const {
    if(nuc_pid != PID::hydrogen() && nuc_pid != PID::free_neutron()) { return PSName(); }
    if(nuc_pid == PID::hydrogen())
        is_hydrogen = true;
    else
        is_free_neutron = true;
    return "Coherent";
}
