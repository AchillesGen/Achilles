// SPDX-FileCopyrightText: 2018-2026 Achilles Developers
// SPDX-License-Identifier: GPL-3.0-or-later

#include "Achilles/Interrupt.hh"

#include <csignal>
#include <unistd.h>

namespace {

volatile std::sig_atomic_t requested = 0;

void RequestStop(int signal) {
    requested = signal;
    std::signal(signal, SIG_DFL);
    constexpr char message[] = "\nStopping after the current step, interrupt again to quit now\n";
    [[maybe_unused]] auto written = write(STDERR_FILENO, message, sizeof(message) - 1);
}

} // namespace

void achilles::interrupt::Install() {
    std::signal(SIGINT, RequestStop);
    std::signal(SIGTERM, RequestStop);
}

int achilles::interrupt::Signal() {
    return requested;
}

std::string achilles::interrupt::Name(int signal) {
    return signal == SIGINT ? "SIGINT" : signal == SIGTERM ? "SIGTERM" : std::to_string(signal);
}

void achilles::interrupt::Check() {
    if(requested) throw Interrupted{};
}

void achilles::interrupt::Clear() {
    requested = 0;
}
