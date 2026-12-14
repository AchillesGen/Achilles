// SPDX-FileCopyrightText: 2018-2026 Achilles Developers
// SPDX-License-Identifier: GPL-3.0-or-later

#include "Achilles/QEFermiGas.hh"
#include "Achilles/Constants.hh"
#include "Achilles/Nucleus.hh"
#include "Achilles/Particle.hh"
#include "Achilles/ReferenceHandler.hh"
#include "Achilles/Spinor.hh"
#include "Achilles/Units.hh"

#include "spdlog/spdlog.h"
#include "yaml-cpp/yaml.h"

#include <algorithm>
#include <cmath>

using achilles::QEFermiGas;

QEFermiGas::QEFermiGas(const YAML::Node &config, const YAML::Node &form_factor,
                       FormFactorBuilder &builder)
    : NuclearModel(form_factor, builder),
      m_ward{ToEnum(config["NuclearModel"]["Ward"].as<std::string>())} {
    const auto fg = config["NuclearModel"]["FermiGas"];
    if(!fg) throw std::runtime_error("QEFermiGas: missing 'FermiGas' block");

    const auto dist = fg["Distribution"].as<std::string>();
    if(dist == "RFG")
        m_distribution = QEFermiGas::MomentumDistribution::RFG;
    else if(dist == "CFG")
        m_distribution = QEFermiGas::MomentumDistribution::CFG;
    else
        throw std::runtime_error(
            fmt::format("QEFermiGas: unknown Distribution '{}' (RFG|CFG)", dist));

    if(fg["kF"].as<std::string>() == "Local") {
        if(m_distribution != QEFermiGas::MomentumDistribution::RFG)
            throw std::runtime_error("QEFermiGas: kF: Local is only implemented for RFG");
        m_local = true;
    } else {
        m_kf = fg["kF"].as<double>();
    }
    m_eb = fg["Binding"].as<double>();
    if(fg["PauliBlocking"]) m_pauli = fg["PauliBlocking"].as<bool>();

    ReferenceHandler::Handle().AddReference(
        {ReferenceType::inspire, "Smith:1972xh", "Relativistic Fermi gas"});
    spdlog::info("QEFermiGas: {} with kF = {}, Eb = {} MeV, Pauli blocking {}", dist,
                 m_local ? "local" : fmt::format("{} MeV", m_kf), m_eb, m_pauli ? "on" : "off");

    if(m_distribution == QEFermiGas::MomentumDistribution::CFG) {
        m_c0 = fg["c0"].as<double>();
        m_lambda = fg["lambda"].as<double>();
        if(m_lambda <= 1) throw std::runtime_error("QEFermiGas: CFG requires lambda > 1");
        m_alpha0 = 1 - (1 - 1 / m_lambda) * m_c0 / (M_PI * M_PI);
        m_alpha1 = m_c0 * std::pow(m_kf, 4) / (3 * M_PI * M_PI);
        ReferenceHandler::Handle().AddReference(
            {ReferenceType::inspire, "Hen:2014yfa", "Correlated Fermi gas"});
        spdlog::info("QEFermiGas: c0 = {}, lambda = {}, alpha0 = {}, tail fraction = {}", m_c0,
                     m_lambda, m_alpha0, 1 - m_alpha0);
    }
}

std::unique_ptr<achilles::NuclearModel> QEFermiGas::Construct(const YAML::Node &config) {
    auto form_factor = LoadFormFactor(config);
    return std::make_unique<QEFermiGas>(config, form_factor, FormFactorBuilder::Instance());
}

std::string QEFermiGas::InspireHEP() const {
    return m_distribution == QEFermiGas::MomentumDistribution::CFG ? "Hen:2014yfa" : "Smith:1972xh";
}

void QEFermiGas::SetNucleus(const Nucleus &nucleus) {
    if(nucleus.ID() == PID::hydrogen() || nucleus.ID() == PID::free_neutron())
        throw std::runtime_error("QEFermiGas: not valid for hydrogen or a free neutron");
    if(!m_local) return;
    m_nucleus = &nucleus;
    m_kf_max = 0;
    for(double r = 0; r < nucleus.Radius(); r += 0.01)
        m_kf_max = std::max({m_kf_max, LocalFermiMomentum(r, PID::proton()),
                             LocalFermiMomentum(r, PID::neutron())});
    spdlog::info("QEFermiGas: local Fermi gas of {}, max kF = {:.1f} MeV", nucleus.ID(), m_kf_max);
}

double QEFermiGas::LocalFermiMomentum(double r, PID nucleon) const {
    const double rho =
        nucleon == PID::proton() ? m_nucleus->ProtonRho(r) : m_nucleus->NeutronRho(r);
    return Constant::HBARC * std::cbrt(3 * M_PI * M_PI * std::max(rho, 0.0));
}

// RFG weight of each nucleon of the configuration with its own kF; zero if it cannot be struck
std::vector<double> QEFermiGas::StruckNucleonWeights(const Particle &in, const Particle &out,
                                                     const std::vector<Particle> &config) const {
    if(!m_local) return {};
    std::vector<double> weights(config.size());
    for(size_t i = 0; i < config.size(); ++i) {
        if(config[i].ID() != in.ID()) continue;
        const double r = config[i].Position().Magnitude();
        const double kf = LocalFermiMomentum(r, in.ID());
        if(kf <= in.Momentum().P()) continue;
        if(m_pauli && LocalFermiMomentum(r, out.ID()) > out.Momentum().P()) continue;
        weights[i] = 3 / (4 * M_PI * std::pow(kf, 3));
    }
    return weights;
}

YAML::Node QEFermiGas::PhaseSpaceSettings() const {
    YAML::Node settings;
    settings["PCut"] = PCut();
    settings["Binding"] = m_eb;
    return settings;
}

double QEFermiGas::Occupation(double k) const {
    if(k < m_kf) return m_alpha0; // = 1 for RFG
    if(m_distribution == QEFermiGas::MomentumDistribution::CFG && k < m_lambda * m_kf)
        return m_alpha1 / std::pow(k, 4);
    return 0;
}

double QEFermiGas::Density(double p) const {
    return 3.0 / (4 * M_PI * std::pow(m_kf, 3)) * Occupation(p);
}

std::string QEFermiGas::PhaseSpace(PID) const {
    return PSName();
}

// NOTE: the second argument is the list of spectators (see XSecBackend::InitialStateFactor),
// not the outgoing nucleon, so Pauli blocking is applied in CalcCurrents instead.
double QEFermiGas::InitialStateWeight(const std::vector<Particle> &had_in,
                                      const std::vector<Particle> &, size_t nprotons,
                                      size_t nneutrons) const {
    const double nucleons = had_in[0].ID() == PID::proton() ? static_cast<double>(nprotons)
                                                            : static_cast<double>(nneutrons);
    return nucleons * Density(had_in[0].Momentum().P());
}

double QEFermiGas::PauliFactor(double pout) const {
    if(!m_pauli) return 1;
    return 1 - Occupation(pout);
}

// Identical to QESpectral::CalcCurrents: nucleon put on shell, binding moved into q0
achilles::NuclearModel::Currents QEFermiGas::CalcCurrents(const std::vector<Particle> &had_in,
                                                          const std::vector<Particle> &had_out,
                                                          const std::vector<Particle> &,
                                                          const FourVector &q,
                                                          const FFInfoMap &ff) const {
    auto pIn = had_in[0].Momentum();
    auto pOut = had_out[0].Momentum();
    auto qVec = q;
    auto free_energy = sqrt(pIn.P2() + Constant::mN2);
    auto ffVals = EvalFormFactor(-qVec.M2() / 1.0_GeV / 1.0_GeV);
    auto omega = qVec.E();
    qVec.E() = qVec.E() + pIn.E() - free_energy;

    Currents results;
    // Pauli blocking: |J|^2 -> [1 - occupation(|p'|)] |J|^2, so scale the amplitude by the sqrt
    // (kF: Local applies it per nucleon in StruckNucleonWeights)
    const double pauli = m_local ? 1 : PauliFactor(pOut.P());
    if(pauli <= 0) return results;
    const double pauli_amp = std::sqrt(pauli);

    pIn.E() = free_energy;
    std::array<Spinor, 2> ubar, u;
    ubar[0] = UBarSpinor(-1, pOut);
    ubar[1] = UBarSpinor(1, pOut);
    u[0] = USpinor(-1, -pIn);
    u[1] = USpinor(1, -pIn);

    for(const auto &formFactor : ff) {
        auto ffVal = CouplingsFF(ffVals, formFactor.second);
        auto current = OneBodyCurrent(ubar, u, qVec, ffVal);
        for(auto &subcur : current) {
            for(auto &comp : subcur) comp *= pauli_amp;
            switch(m_ward) {
            case WardGauge::None:
                continue;
            case WardGauge::Coulomb:
                CoulombGauge(subcur, q, omega);
                break;
            case WardGauge::Weyl:
                WeylGauge(subcur, q, omega);
                break;
            case WardGauge::Landau:
                LandauGauge(subcur, q);
                break;
            }
        }
        results[formFactor.first] = current;
    }
    return results;
}
