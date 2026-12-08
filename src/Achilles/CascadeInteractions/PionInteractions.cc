// SPDX-FileCopyrightText: 2018-2026 Achilles Developers
// SPDX-License-Identifier: GPL-3.0-or-later

#include "Achilles/CascadeInteractions/PionInteractions.hh"
#include "Achilles/Particle.hh"
#include "Achilles/ParticleInfo.hh"

using namespace achilles;

PionInteraction::PionInteraction(const YAML::Node &node) {
    auto hard_scatter_node = node["HardScatter"];
    auto absorption_node = node["Absorption"];
    hard_scatter = InteractionFactory::Initialize(hard_scatter_node["Name"].as<std::string>(),
                                                  hard_scatter_node["Options"]);
    absorption = InteractionFactory::Initialize(absorption_node["Name"].as<std::string>(),
                                                absorption_node["Options"]);
}

std::vector<std::pair<PID, PID>> PionInteraction::InitialStates() const {
    return {{PID::pion0(), PID::proton()},  {PID::pionp(), PID::proton()},
            {-PID::pionp(), PID::proton()}, {PID::pion0(), PID::neutron()},
            {PID::pionp(), PID::neutron()}, {-PID::pionp(), PID::neutron()},
            {PID::eta(), PID::neutron()},   {PID::eta(), PID::proton()}};
}

std::vector<Particle> PionInteraction::GenerateMomentum(const Particle &particle1,
                                                        const Particle &particle2,
                                                        const std::vector<PID> &out_pids,
                                                        Random &random) const {
    bool is_meson = false;
    for(const auto &pid : out_pids) {
        // If there is a meson in the final state set flag to true
        if(ParticleInfo(pid).IsBoson()) {
            is_meson = true;
            break;
        }
    }

    // Meson in final state means we use MB generate momentum
    if(is_meson) return hard_scatter->GenerateMomentum(particle1, particle2, out_pids, random);
    // No meson in final state maens we use pion absorption to generate momentum
    return absorption->GenerateMomentum(particle1, particle2, out_pids, random);
}

InteractionResults PionInteraction::CrossSection(const Particle &kicked, Particle *remnant,
                                                 size_t rem_idx, const Nucleus *nuc) const {
    InteractionResults Quasielastic_xsec =
        hard_scatter->CrossSection(kicked, remnant, rem_idx, nuc);
    InteractionResults Absorption_xsec = absorption->CrossSection(kicked, remnant, rem_idx, nuc);

    InteractionResults results = Quasielastic_xsec;
    results.insert(results.begin(), Absorption_xsec.begin(), Absorption_xsec.end());

    return results;
}
