// SPDX-FileCopyrightText: 2018-2026 Achilles Developers
// SPDX-License-Identifier: GPL-3.0-or-later

#include "Achilles/ProcessInfo.hh"

extern "C" {
void ProcessIDs(achilles::ProcessInfo *info, long *ids, size_t &len) {
    auto pids = info->Ids();
    len = pids.size();
    ids = pids.data();
}
size_t ProcessMultiplicity(achilles::ProcessInfo *info) {
    return info->Multiplicity();
}
void ProcessMasses(achilles::ProcessInfo *info, double *masses, size_t &len) {
    masses = info->Masses().data();
    len = info->Masses().size();
}
void ProcessAddState(achilles::ProcessInfo *info, long *initial, long *final, size_t in,
                     size_t out) {
    for(size_t i = 0; i < in; ++i) info->m_incoming.push_back(achilles::PID(initial[i]));
    for(size_t i = 0; i < out; ++i) info->m_outgoing.push_back(achilles::PID(final[i]));
}
}