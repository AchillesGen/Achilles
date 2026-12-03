#include "catch2/catch.hpp"

#include "Achilles/Nucleus.hh"
#include "Achilles/Particle.hh"
#include "Achilles/Process.hh"
#include "mock_classes.hh"

using achilles::PID;

namespace {
// Nucleus with hand-checkable densities: two-zone protons, uniform neutrons
class StepNucleus : public achilles::Nucleus {
  public:
    std::size_t NNucleons() const noexcept override { return 40; }
    const double &Radius() const noexcept override { return m_radius; }
    double ProtonRho(const double &r) const noexcept override {
        return r > m_radius ? 0 : (r < 3.0 ? 0.08 : 0.02);
    }
    double NeutronRho(const double &r) const noexcept override { return r > m_radius ? 0 : 0.05; }

  private:
    double m_radius{5.0};
};

achilles::Particle Nucleon(PID pid, double p) {
    const double m = 938.0;
    return achilles::Particle(pid, achilles::FourVector(std::sqrt(m * m + p * p), 0, 0, p));
}
} // namespace

TEST_CASE("Primary-vertex Pauli blocking", "[Process]") {
    auto beam = std::make_shared<MockBeam>();
    // kF(r) = hbarc (3 pi^2 rho)^(1/3): protons 263.04 (r < 3 fm) / 165.71 MeV, neutrons 224.90 MeV
    auto nucleus = std::make_shared<StepNucleus>();
    achilles::ProcessGroup group(beam, nucleus);
    const double f_mid = 0.02 * (125. - 27.) / (0.08 * 27. + 0.02 * 98.); // 0.4757

    SECTION("Protons: two-zone density") {
        CHECK(group.PauliBlockingFactor(PID::proton(), Nucleon(PID::proton(), 100)) == Approx(0));
        CHECK(group.PauliBlockingFactor(PID::proton(), Nucleon(PID::proton(), 200)) ==
              Approx(f_mid).epsilon(2e-3));
        CHECK(group.PauliBlockingFactor(PID::proton(), Nucleon(PID::proton(), 250)) ==
              Approx(f_mid).epsilon(2e-3));
        CHECK(group.PauliBlockingFactor(PID::proton(), Nucleon(PID::proton(), 300)) == Approx(1));
    }

    SECTION("Neutrons: uniform density, a step at their own kF") {
        CHECK(group.PauliBlockingFactor(PID::neutron(), Nucleon(PID::neutron(), 200)) == Approx(0));
        CHECK(group.PauliBlockingFactor(PID::neutron(), Nucleon(PID::neutron(), 250)) == Approx(1));
    }

    SECTION("Charged current: struck-species density, outgoing-species kF") {
        // n -> p: neutrons are uniform out to 5 fm; protons are unblocked at 200 MeV only for r > 3
        // fm
        CHECK(group.PauliBlockingFactor(PID::neutron(), Nucleon(PID::proton(), 200)) ==
              Approx((125. - 27.) / 125.).epsilon(2e-3));
        // p -> n: the neutron kF is 224.9 MeV everywhere inside
        CHECK(group.PauliBlockingFactor(PID::proton(), Nucleon(PID::neutron(), 200)) == Approx(0));
        CHECK(group.PauliBlockingFactor(PID::proton(), Nucleon(PID::neutron(), 250)) == Approx(1));
    }

    SECTION("Non-nucleons and momenta beyond the table are never blocked") {
        achilles::Particle pion(PID::pionp(), achilles::FourVector(200, 0, 0, 100));
        CHECK(group.PauliBlockingFactor(PID::proton(), pion) == 1);
        CHECK(group.PauliBlockingFactor(PID::proton(), Nucleon(PID::proton(), 2000)) == 1);
    }
}

TEST_CASE("Primary-vertex Pauli blocking is off for a free nucleon", "[Process]") {
    auto beam = std::make_shared<MockBeam>();
    auto nucleus = std::make_shared<MockNucleus>();
    ALLOW_CALL(*nucleus, NNucleons()).RETURN(size_t{1});
    achilles::ProcessGroup group(beam, nucleus);
    CHECK(group.PauliBlockingFactor(PID::proton(), Nucleon(PID::proton(), 50)) == 1);
}
