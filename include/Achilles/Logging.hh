// SPDX-FileCopyrightText: 2018-2026 Achilles Developers
// SPDX-License-Identifier: GPL-3.0-or-later

#ifndef LOGGING_HH
#define LOGGING_HH

#include "Achilles/Console.hh"
#include "spdlog/spdlog.h"

inline void CreateLogger(int level, int log_level, int flush_time,
                         std::string destination = "achilles.log") {
    achilles::console::SetupLoggers(level, log_level, flush_time, destination);
}

#endif
