// SPDX-FileCopyrightText: 2018-2026 Achilles Developers
// SPDX-License-Identifier: GPL-3.0-or-later

#include "Achilles/CombinedCuts.hh"
#include "Achilles/Particle.hh"

bool achilles::CutCollection::EvaluateCuts(Event &event) {
    dqParticles &parts = event.Particles();
    ntot++;
    spdlog::debug("Evaluating Cuts");
    for(size_t i = 0; i < parts.size(); ++i) {
        const Particle &part = parts[i];
        if(!part.IsFinal() && !part.IsPropagating()) continue;
        spdlog::trace("Making cut for particle {} (PID {})", i, part.ID());
        // Single Particle Cuts
        for(const CombinedOneParticleCut &cut : one_part_cuts)
            if(cut.Contains(part.ID()))
				if(!cut.MakeCut(part.Momentum())) {
					spdlog::debug("Cuts Failed.");
					return false;
				}
        if(two_part_cuts.empty()) continue;
        // Two Particle Cuts
        for(size_t j = i + 1; j < parts.size(); ++j) {
            const Particle &part_j = parts[j];
            if(!part_j.IsFinal() && !part.IsPropagating()) continue;
            for(const CombinedTwoParticleCut &cut : two_part_cuts)
                if(cut.Contains(part.ID(), part_j.ID()))
                    if(!cut.MakeCut(part.Momentum(), part_j.Momentum())) {
						spdlog::debug("Cuts Failed.");
						return false;
					}
        }
    }

    npass++;
	spdlog::debug("Cuts Passed.");
    return true;
}

double achilles::CutCollection::CutEfficiency() const {
    return static_cast<double>(npass) / static_cast<double>(ntot);
}

bool achilles::CutCollection::AddCut(const std::set<PID> &pids,
                                     std::unique_ptr<OneParticleCut> cut) {
    bool combined = false;
    for(auto &combined_cut : one_part_cuts) {
        if(combined_cut.m_pids == pids) {
            combined_cut.m_cuts.push_back(std::move(cut));
            combined = true;
        }
    }
    if(!combined) {
        CombinedOneParticleCut combined_cut;
        combined_cut.m_pids = pids;
        combined_cut.m_cuts.push_back(std::move(cut));
        one_part_cuts.push_back(std::move(combined_cut));
    }

    return true;
}

bool achilles::CutCollection::AddCut(const std::set<PID> &pids,
                                     std::unique_ptr<TwoParticleCut> cut) {
    bool combined = false;
    for(auto &combined_cut : two_part_cuts) {
        if(combined_cut.m_pids == pids) {
            combined_cut.m_cuts.push_back(std::move(cut));
            combined = true;
        }
    }
    if(!combined) {
        CombinedTwoParticleCut combined_cut;
        combined_cut.m_pids = pids;
        combined_cut.m_cuts.push_back(std::move(cut));
        two_part_cuts.push_back(std::move(combined_cut));
    }
    return true;
}