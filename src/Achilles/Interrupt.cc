// SPDX-FileCopyrightText: 2018-2026 Achilles Developers
// SPDX-License-Identifier: GPL-3.0-or-later

#include "Achilles/Interrupt.hh"

#include "spdlog/spdlog.h"

#include <csignal>

namespace {

volatile std::sig_atomic_t requested = 0;
bool notified = false;

void RequestStop(int signal) {
    requested = signal;
    std::signal(signal, SIG_DFL);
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

bool achilles::interrupt::Stopping() {
    if(!requested) return false;
    // Logged here rather than in the handler, which cannot safely touch the progress line
    if(!notified) spdlog::warn("Stopping, interrupt again to quit now");
    notified = true;
    return true;
}

void achilles::interrupt::Check() {
    if(Stopping()) throw Interrupted{};
}

void achilles::interrupt::Clear() {
    requested = 0;
    notified = false;
}
