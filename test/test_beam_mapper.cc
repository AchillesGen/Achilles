// SPDX-FileCopyrightText: 2018-2026 Achilles Developers
// SPDX-License-Identifier: GPL-3.0-or-later

#include "catch2/catch_test_macros.hpp"
#include "catch2/matchers/catch_matchers_vector.hpp"

#include "Achilles/BeamMapper.hh"
#include "Achilles/Event.hh"
#include "Achilles/ParticleInfo.hh"
#include "Approx.hh"
#include "mock_classes.hh"

TEST_CASE("BeamMapper", "[PhaseSpace]") {
    static constexpr auto electron = achilles::PID::electron();
    const std::set<achilles::PID> beam_ids{electron};
    const achilles::FourVector beam_mom{1000, 0, 0, 1000};
    const std::vector<double> beam_rans{0.5};
    std::vector<double> new_rans(1);
    static constexpr int nvars = 1;

    SECTION("Variables is passed through") {
        auto beam = std::make_shared<MockBeam>();
        REQUIRE_CALL(*beam, NVariables()).TIMES(1).LR_RETURN((nvars));
        achilles::BeamMapper mapper(0, beam);
        CHECK(mapper.NDims() == nvars);
    }

    SECTION("Forward and Backward pass") {
        auto beam = std::make_shared<MockBeam>();
        REQUIRE_CALL(*beam, BeamIDs()).TIMES(2).LR_RETURN((beam_ids));
        REQUIRE_CALL(*beam, Flux(electron, beam_rans, trompeloeil::ge(0)))
            .TIMES(1)
            .LR_RETURN((beam_mom));
        REQUIRE_CALL(*beam, GenerateWeight(electron, beam_mom, trompeloeil::_, trompeloeil::ge(0)))
            .LR_SIDE_EFFECT(_3[0] = 0.5)
            .TIMES(1)
            .RETURN(1.0);

        SECTION("Forward") {
            achilles::BeamMapper mapper(0, beam);
            mapper.SetMasses({0, achilles::Constant::mN2});
            std::vector<achilles::FourVector> mom(1);
            achilles::Event event(mom);
            mapper.GeneratePoint(event, beam_rans);
            double wgt = mapper.GenerateWeight(event, new_rans);
            CHECK_THAT(beam_rans, Catch::Matchers::Approx(new_rans));
            CHECK(wgt == 1.0);
            CHECK_THAT(event.Momentum(), AllFourVectorApprox({beam_mom}));
        }

        SECTION("Reverse") {
            achilles::BeamMapper mapper(0, beam);
            mapper.SetMasses({0, achilles::Constant::mN2});
            std::vector<achilles::FourVector> mom = {beam_mom};
            achilles::Event event(mom);
            double wgt = mapper.GenerateWeight(event, new_rans);
            std::vector<achilles::FourVector> mom2(1);
            achilles::Event event2(mom2);
            mapper.GeneratePoint(event2, new_rans);
            CHECK_THAT(beam_rans, Catch::Matchers::Approx(new_rans));
            CHECK(wgt == 1.0);
            CHECK_THAT(event2.Momentum(), AllFourVectorApprox({beam_mom}));
        }
    }
}
