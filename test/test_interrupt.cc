// SPDX-FileCopyrightText: 2018-2026 Achilles Developers
// SPDX-License-Identifier: GPL-3.0-or-later

#include "Achilles/Interrupt.hh"
#include "catch2/catch_test_macros.hpp"
#include "catch2/generators/catch_generators.hpp"

#include <csignal>

TEST_CASE("A SIGINT or SIGTERM requests a stop", "[interrupt]") {
    const int signal = GENERATE(SIGINT, SIGTERM);
    auto previous_int = std::signal(SIGINT, SIG_DFL);
    auto previous_term = std::signal(SIGTERM, SIG_DFL);
    achilles::interrupt::Install();
    achilles::interrupt::Clear();

    CHECK_NOTHROW(achilles::interrupt::Check());
    std::raise(signal);
    CHECK(achilles::interrupt::Signal() == signal);
    CHECK_THROWS_AS(achilles::interrupt::Check(), achilles::Interrupted);

    achilles::interrupt::Clear();
    std::signal(SIGINT, previous_int);
    std::signal(SIGTERM, previous_term);
}
