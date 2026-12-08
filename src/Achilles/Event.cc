// SPDX-FileCopyrightText: 2018-2026 Achilles Developers
// SPDX-License-Identifier: GPL-3.0-or-later

#include "Achilles/Event.hh"
#include "Achilles/NuclearModel.hh"
#include "Achilles/Nucleus.hh"
#include "Achilles/Particle.hh"

#include <queue>

using achilles::Event;
using achilles::EventVertex;
using achilles::Particle;

Event::Event(const ProcessInfo &pi, std::shared_ptr<Nucleus> nuc, double vwgt)
    : m_processInfo{pi}, m_nuc{nuc}, m_wgt{std::move(vwgt)} {
    spdlog::trace("Event Process: {}", pi);
}

Event::Event(const Event &other) {
    m_processInfo = other.m_processInfo;
    m_nuc = other.m_nuc;
    m_wgt = other.m_wgt;
    hist_particles = other.hist_particles;
    vertices = other.vertices;
    flux = other.flux;
    m_process_id = other.m_process_id;
}

Event &Event::operator=(const Event &other) {
    if(this == &other) return *this;
    m_processInfo = other.m_processInfo;
    m_nuc = other.m_nuc;
    m_wgt = other.m_wgt;
    hist_particles = other.hist_particles;
    vertices = other.vertices;
    flux = other.flux;
    m_process_id = other.m_process_id;

    return *this;
}

void Event::Finalize() {
    // Every residue is created as intermediate; the one still standing at the end is the
    // actual remnant. Promoting it here is what lets a reader pick it out of the chain by
    // status instead of walking the graph for an unconsumed residue.
    if(Particle *rem = Remnant()) rem->Status() = ParticleStatus::residue;

    // The remnant is built up through the history rather than derived here. Cross-check it
    // against global four-momentum balance, which must agree if every vertex conserved.

    // This code was equivalent to just checking global momentum conservation,
    // so I made that more explicit -Hayden
    if(spdlog::get_level() <= spdlog::level::debug) {
        spdlog::debug("Ensuring Four-Momentum Conservation...");
        FourVector diff;
        for(Particle &part : hist_particles) {
            if(part.isInInitialState()) diff -= part.Momentum();
            if(part.isInFinalState()) diff += part.Momentum();
        }
        if(std::abs(diff.E()) > 1e-6 || diff.Vec3().Magnitude() > 1e-6)
            spdlog::debug("Event: Total Four-Momentum not conserved, difference of {}", diff);
    }
}

Particle *Event::Remnant() {
    // Iterate backwards; in general, remnant is
    // likely to be near the end of the list
    Particle *ptr;
    for(size_t i = hist_particles.size() - 1;; i--) {
        ptr = &hist_particles[i];
        if(ptr->isInFinalState() && ptr->ID().IsNucleus()) return ptr;
        if(i == 0) break;
    }
    return nullptr;
}

Particle &Event::fromCascadeID(int id) {
    for(Particle &part : hist_particles)
        if(part.isInFinalState() && part.cascadeID() == id) return part;
    throw std::runtime_error("No particle found with cascade-id " + id);
}

void Event::setProcessInfo(const ProcessInfo &_info) {
    // Switching to the same ProcessInfo, or incompatible ProcessInfos
    if(m_processInfo == _info || !m_processInfo.equalStructureTo(_info)) return;

    size_t primary = Primary()->Index();

    refParticles parts = particlesIn(primary);
    size_t len = std::min(parts.size(), _info.m_incoming.size());
    for(size_t i = 0; i < len; i++) parts[i].get().SetPID(_info.m_incoming[i]);

    parts = particlesOut(primary);
    len = std::min(parts.size(), _info.m_outgoing.size());
    for(size_t i = 0; i < len; i++) parts[i].get().SetPID(_info.m_outgoing[i]);

    static constexpr auto spectator_filter = [](const Particle &part) {
        return part.Status() == ParticleStatus::spectator;
    };

    parts = FilterParticles(spectator_filter);
    len = std::min(parts.size(), _info.m_spectator.size());
    for(size_t i = 0; i < len; i++) parts[i].get().SetPID(_info.m_spectator[i]);

    if(_info.m_dis_hadron_in) {
        particlesIn(uniqueVertex(EventVertex::StatusCode::extract_quark)->Index())[0].get().SetPID(
            *_info.m_dis_hadron_in);
    }

    m_processInfo = _info;
}

void Event::Display() const {
    spdlog::trace("Particles in History:");
    size_t idx = 0;
    for(const Particle &particle : hist_particles) { spdlog::trace("\t{}: {}", ++idx, particle); }
    spdlog::trace("Weight: {}", Weight());
}

achilles::FourVector Event::ExtractQ() const {
    FourVector q = leptonIn().Momentum();
    for(const Particle &lepOut : hist_particles)
        if(lepOut.startVertex() == 0 && lepOut.Info().IsLepton()) q -= lepOut.Momentum();
    return q;
}

void Event::Rotate(const std::array<double, 9> &rot_mat) {
    for(Particle &particle : hist_particles) { particle.Rotate(rot_mat); }
}

size_t Event::addVertex(EventVertex::StatusCode status, const ThreeVector &position) {
    size_t idx = vertices.size();
    vertices.push_back(EventVertex(idx, status, position));
    return idx;
}

void Event::addParticle(const Particle &part, size_t start_vertex, size_t end_vertex) {
    hist_particles.push_back(part);
    hist_particles.back().startVertex() = start_vertex;
    hist_particles.back().endVertex() = end_vertex;
}

std::vector<size_t> Event::ChildVertices(size_t vertexIdx) const {
    std::vector<size_t> result;
    for(const Particle &part : hist_particles) {
        // If the particle starts on the given vertex and ends on another valid vertex,
        // the end is included as a child of the start
        if(part.startVertex() == vertexIdx && part.endVertex() != Particle::OPEN_END)
            result.push_back(part.endVertex());
    }
    return result;
}

std::vector<size_t> Event::ParentVertices(size_t vertexIdx) const {
    std::vector<size_t> result;
    for(const Particle &part : hist_particles) {
        // If the particle ends on the given vertex and starts on another valid vertex,
        // the start is included as a parent of the end
        if(part.endVertex() == vertexIdx && part.startVertex() != Particle::OPEN_END)
            result.push_back(part.startVertex());
    }
    return result;
}

EventVertex *Event::vertex(size_t idx) {
    if(idx < vertices.size()) return &vertices[idx];
    return nullptr;
}
const EventVertex *Event::vertex(size_t idx) const {
    if(idx < vertices.size()) return &vertices[idx];
    return nullptr;
}

EventVertex *Event::uniqueVertex(EventVertex::StatusCode status) {
    EventVertex *result = nullptr;
    for(EventVertex &node : vertices)
        if(node.Status() == status) {
            if(result == nullptr)
                result = &node;
            else
                throw std::runtime_error(
                    fmt::format("EventHistory: Only one {} vertex is allowed!", ToString(status)));
        }
    return result;
}
const EventVertex *Event::uniqueVertex(EventVertex::StatusCode status) const {
    const EventVertex *result = nullptr;
    for(const EventVertex &node : vertices)
        if(node.Status() == status) {
            if(result == nullptr)
                result = &node;
            else
                throw std::runtime_error(
                    fmt::format("EventHistory: Only one {} vertex is allowed!", ToString(status)));
        }
    return result;
}

achilles::refParticles Event::allInitialStateParticles() {
    // Initial State particles list OPEN_END as their start vertex
    return particlesOut(Particle::OPEN_END);
}
achilles::crefParticles Event::allInitialStateParticles() const {
    return particlesOut(Particle::OPEN_END);
}

achilles::refParticles Event::allFinalStateParticles() {
    // Final State particles list OPEN_END as their end vertex
    return particlesIn(Particle::OPEN_END);
}
achilles::crefParticles Event::allFinalStateParticles() const {
    return particlesIn(Particle::OPEN_END);
}

achilles::refParticles Event::PropagatingHadrons() {
    static constexpr auto pred = [](const Particle &part) {
        return part.isInFinalState() && part.IsPropagating();
    };
    return FilterParticles(pred);
}

achilles::refParticles Event::particlesIn(size_t vertex) {
    refParticles result;
    for(Particle &part : hist_particles)
        if(part.endVertex() == vertex) result.push_back(std::reference_wrapper<Particle>(part));
    return result;
}
achilles::crefParticles Event::particlesIn(size_t vertex) const {
    crefParticles result;
    for(const Particle &part : hist_particles)
        if(part.endVertex() == vertex)
            result.push_back(std::reference_wrapper<const Particle>(part));
    return result;
}
achilles::refParticles Event::particlesOut(size_t vertex) {
    refParticles result;
    for(Particle &part : hist_particles)
        if(part.startVertex() == vertex) result.push_back(std::reference_wrapper<Particle>(part));
    return result;
}
achilles::crefParticles Event::particlesOut(size_t vertex) const {
    crefParticles result;
    for(const Particle &part : hist_particles)
        if(part.startVertex() == vertex)
            result.push_back(std::reference_wrapper<const Particle>(part));
    return result;
}

achilles::crefParticles Event::spectators() const {
    crefParticles result;
    for(const Particle &part : hist_particles)
        if(part.Status() == ParticleStatus::spectator)
            result.push_back(std::reference_wrapper<const Particle>(part));
    return result;
}

const Particle &Event::leptonIn() const {
    for(const Particle &p : hist_particles) {
        if(p.endVertex() == 0 && p.ID() == m_processInfo.Beam()) return p;
    }
    throw std::runtime_error("Event::leptonIn(): No initial lepton was found.");
}

achilles::vParticles Event::MakeCopies(const refParticles &refs) {
    vParticles result;
    result.reserve(refs.size());
    for(const Particle &p : refs) result.push_back(p);
    return result;
}
achilles::vParticles Event::MakeCopies(const crefParticles &refs) {
    vParticles result;
    result.reserve(refs.size());
    for(const Particle &p : refs) result.push_back(p);
    return result;
}

void Event::WalkHistory(achilles::HistoryVisitor &visitor) {
    std::vector<size_t> visited;
    std::queue<size_t> to_visit;

    // Start at Primary Interaction
    size_t current = Primary()->Index();
    to_visit.push(current);

    while(!to_visit.empty()) {
        current = to_visit.front();
        to_visit.pop();

        // Ensure it hasn't been visited
        if(std::find(visited.begin(), visited.end(), current) != visited.end()) continue;

        visitor.visit(*this, current);

        for(size_t &child : ChildVertices(current)) to_visit.push(child);

        for(size_t &parent : ParentVertices(current)) to_visit.push(parent);

        visited.push_back(current);
    }
}