// SPDX-FileCopyrightText: 2018-2026 Achilles Developers
// SPDX-License-Identifier: GPL-3.0-or-later

#ifndef INTERRUPT_HH
#define INTERRUPT_HH

#include <exception>
#include <string>

namespace achilles {

struct Interrupted : std::exception {};

// SIGINT and SIGTERM request a stop that the long loops poll for; a second one quits at once
namespace interrupt {

void Install();
// The signal that requested a stop, or 0
int Signal();
std::string Name(int signal);
// True once a stop was requested; the first call tells the user
bool Stopping();
// Throws Interrupted if a stop was requested
void Check();
void Clear();

} // namespace interrupt

} // namespace achilles

#endif
