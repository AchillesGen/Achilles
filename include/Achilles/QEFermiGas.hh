// SPDX-FileCopyrightText: 2018-2026 Achilles Developers
// SPDX-License-Identifier: GPL-3.0-or-later

#ifndef QE_FERMI_GAS_HH
#define QE_FERMI_GAS_HH

#include "Achilles/NuclearModel.hh"

#include <vector>

namespace achilles {

// Quasielastic scattering on a (correlated) relativistic Fermi gas.
//
//   RFG: n(p) = 3/(4 pi kF^3) theta(kF - p),        occupation(k) = theta(kF - k)
//   CFG: n(p) = 3/(4 pi kF^3) n_CFG(p),             occupation(k) = n_CFG(k)
//        n_CFG = alpha0 (k < kF), alpha1/k^4 (kF < k < lambda kF), 0 otherwise
//        alpha0 = 1 - (1 - 1/lambda) c0/pi^2,  alpha1 = c0 kF^4 / (3 pi^2)
//
// Bound nucleon: E_in(p) = sqrt(p^2 + mN^2) - Eb. With the off-shell prescription of
// QESpectral this gives the Smith-Moniz shift  q0 -> omega - Eb  in the hadronic current.
// Weight: A_N * n(|p|) (InitialStateWeight, A_N = Z or N) times the Pauli factor
// [1 - occupation(|p'|)], applied to |J|^2 in CalcCurrents (the only hook that sees p').
//
// kF: Local (RFG only) uses kF_N(r) = hbar c (3 pi^2 rho_N(r))^{1/3} from the nucleus densities.
// Each nucleon i of the configuration gets the RFG weight with its own kF (StruckNucleonWeights):
//   w_i = 3/(4 pi kF(r_i)^3) theta(kF(r_i) - p) theta(p' - kF'(r_i))
// Their sum is the initial-state weight, and the struck nucleon is picked with probability w_i.
class QEFermiGas : public NuclearModel, RegistrableNuclearModel<QEFermiGas> {
  public:
    enum class MomentumDistribution { RFG, CFG };

    QEFermiGas(const YAML::Node &, const YAML::Node &, FormFactorBuilder &);

    NuclearMode Mode() const override { return NuclearMode::Quasielastic; }
    std::string PhaseSpace(PID) const override;
    Currents CalcCurrents(const std::vector<Particle> &, const std::vector<Particle> &,
                          const std::vector<Particle> &, const FourVector &,
                          const FFInfoMap &) const override;
    size_t NSpins() const override { return 4; }
    double InitialStateWeight(const std::vector<Particle> &, const std::vector<Particle> &, size_t,
                              size_t) const override;
    std::string GetName() const override { return QEFermiGas::Name(); }
    std::string InspireHEP() const override;
    std::string PSName() const override { return "OneBodyMomentum"; }
    YAML::Node PhaseSpaceSettings() const override;
    void SetNucleus(const Nucleus &) override;
    std::vector<double> StruckNucleonWeights(const Particle &, const Particle &,
                                             const std::vector<Particle> &) const override;

    // Required factory methods
    static std::unique_ptr<NuclearModel> Construct(const YAML::Node &);
    static std::string Name() { return "QEFermiGas"; }

    // Exposed for testing
    double Density(double p) const;        // normalized: int d^3p Density = 1
    double Occupation(double k) const;     // 0 <= occupation <= 1
    double PauliFactor(double pout) const; // global kF: 1 - occupation(|p'|), or 1 if disabled
    double LocalFermiMomentum(double r, PID nucleon) const;
    double PCut() const {
        if(m_local) return m_kf_max;
        return m_distribution == MomentumDistribution::CFG ? m_lambda * m_kf : m_kf;
    }
    bool IsLocal() const { return m_local; }

  private:
    const WardGauge m_ward;
    MomentumDistribution m_distribution{MomentumDistribution::RFG};
    double m_kf{}, m_eb{}, m_c0{}, m_lambda{1};
    double m_alpha0{1}, m_alpha1{0};
    bool m_pauli{true};
    bool m_local{false};
    const Nucleus *m_nucleus{nullptr}; // kF: Local only
    double m_kf_max{};
};

} // namespace achilles

#endif
