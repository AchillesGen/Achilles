// SPDX-FileCopyrightText: 2018-2026 Achilles Developers
// SPDX-License-Identifier: GPL-3.0-or-later

#include "Achilles/ProcessInfo.hh"

size_t achilles::ProcessInfo::FinalStateMultiplicity() const {
    return m_outgoing.size();
}

size_t achilles::ProcessInfo::Multiplicity() const {
    return m_incoming.size() + FinalStateMultiplicity();
}

std::vector<double> achilles::ProcessInfo::Masses() const {
    std::vector<double> masses;

    // Get Leptonic current masses
    for(const PID &part : m_outgoing) { masses.push_back(pow(ParticleInfo(part).Mass(), 2)); }

    return masses;
}

std::vector<long> achilles::ProcessInfo::Ids() const {
    std::vector<long> ids;

    for(const PID &part : m_incoming) ids.push_back(part.AsInt());

    for(const PID &part : m_outgoing) ids.push_back(part.AsInt());

    for(const PID &part : m_spectator) ids.push_back(part.AsInt());

    return ids;
}

int achilles::ProcessInfo::TransferredCharge() const {
    int charge = -ParticleInfo(Beam()).IntCharge();
    for(const PID &part : m_outgoing) {
        if(part.IsLepton()) charge += ParticleInfo(part).IntCharge();
    }
    return charge / 3;
}

bool achilles::ProcessInfo::SaveState(std::ostream &os) const {
    os << m_incoming.size() << " ";
    for(const PID &part : m_incoming) os << part << " ";
    os << m_outgoing.size() << " ";
    for(const PID &part : m_outgoing) os << part << " ";
    os << m_spectator.size() << " ";
    for(const PID &part : m_spectator) os << part << " ";
    os << m_dis_hadron_in.has_value() << " ";
    if(m_dis_hadron_in) os << *m_dis_hadron_in << " ";
    return true;
}

bool achilles::ProcessInfo::LoadState(std::istream &is) {
    size_t size;
    is >> size;
    m_incoming.resize(size);
    for(PID &part : m_incoming) is >> part;
    is >> size;
    m_outgoing.resize(size);
    for(PID &part : m_outgoing) is >> part;
    is >> size;
    m_spectator.resize(size);
    for(PID &part : m_spectator) is >> part;
    bool hasDISHadron;
    is >> hasDISHadron;
    if(hasDISHadron) {
        PID disHadron;
        is >> disHadron;
        m_dis_hadron_in = disHadron;
    }
    return true;
}
