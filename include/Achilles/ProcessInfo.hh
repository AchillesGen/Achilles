// SPDX-FileCopyrightText: 2018-2026 Achilles Developers
// SPDX-License-Identifier: GPL-3.0-or-later

#ifndef PROCESS_INFO_HH
#define PROCESS_INFO_HH

#include "Achilles/ParticleInfo.hh"
#include "fmt/format.h"

#include <optional>
#include <sstream>

#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wsign-conversion"
#include "yaml-cpp/yaml.h"
#pragma GCC diagnostic pop

namespace achilles {

class PID;
using vPIDs = std::vector<PID>;

struct ProcessInfo {
    ProcessInfo() = default;

    vPIDs m_incoming{}, m_outgoing{}, m_spectator{};
    /// Target Hadron goes here in DIS;
    /// for other processes, it's included in incoming
    std::optional<PID> m_dis_hadron_in{};

    size_t FinalStateMultiplicity() const;
    size_t Multiplicity() const;
    std::vector<double> Masses() const;
    std::vector<long> Ids() const;
    std::vector<long> m_mom_map;
    /// The amount of charge transferred from the Hadronic state to the Leptonic state,
    /// calculated as (final leptonic charge) - (initial leptonic charge).
    int TransferredCharge() const;

    /// Current Implementation: Beam is always first in incoming
    const PID &Beam() const { return m_incoming[0]; }

    bool operator==(const ProcessInfo &other) const {
        return m_incoming == other.m_incoming && m_outgoing == other.m_outgoing &&
               m_spectator == other.m_spectator && m_dis_hadron_in == other.m_dis_hadron_in;
    }

    /// Tests whether two ProcessInfos have the same "structure":
    /// whether the numbers of incoming/outgoing/spectator PIDs are equal,
    /// even if the actual PIDs don't match.
    /// This check must pass in order to reassign a built Event's ProcessInfo.
    bool equalStructureTo(const ProcessInfo &other) const {
        return m_incoming.size() == other.m_incoming.size() &&
               m_outgoing.size() == other.m_outgoing.size() &&
               m_spectator.size() == other.m_spectator.size() &&
               m_dis_hadron_in.has_value() == other.m_dis_hadron_in.has_value();
    }

    template <typename OStream> friend OStream &operator<<(OStream &os, const ProcessInfo &info) {
        os << fmt::format("{}", info);
        return os;
    }

    bool SaveState(std::ostream &) const;
    bool LoadState(std::istream &);
};

} // namespace achilles

namespace fmt {

template <> struct formatter<achilles::ProcessInfo> {
    constexpr auto parse(format_parse_context &ctx) -> format_parse_context::iterator {
        return ctx.begin();
    }

    auto format(const achilles::ProcessInfo &info, format_context &ctx) const
        -> format_context::iterator {
        return format_to(ctx.out(), "ProcessInfo([{}] -> [{}])",
                         fmt::join(info.m_incoming.begin(), info.m_incoming.end(), ", "),
                         fmt::join(info.m_outgoing.begin(), info.m_outgoing.end(), ", "));
    }
};
} // namespace fmt

namespace YAML {

template <> struct convert<achilles::ProcessInfo> {
    static bool decode(const Node &node, achilles::ProcessInfo &info) {
        if(!node.IsMap()) return false;
        if(!node["Leptons"].IsSequence()) return false;
        info.m_incoming = {node["Leptons"][0].as<achilles::PID>()};
        info.m_outgoing = node["Leptons"][1].as<achilles::vPIDs>();
        return true;
    }
};

} // namespace YAML

template <> struct std::hash<achilles::ProcessInfo> {
    std::size_t operator()(const achilles::ProcessInfo &p) const {
        return std::hash<std::string>{}(fmt::format("{}", p));
    }
};

#endif