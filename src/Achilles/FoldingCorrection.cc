#include "Achilles/FoldingCorrection.hh"
#include "Achilles/Cascade.hh"
#include "Achilles/Constants.hh"
#include "Achilles/Event.hh"
#include "Achilles/EventHistory.hh"
#include "Achilles/Nucleus.hh"
#include "Achilles/Particle.hh"
#include "Achilles/Potential.hh"
#include "Achilles/Random.hh"

#include "spdlog/spdlog.h"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <tuple>

using achilles::FoldingCorrection;

namespace {
constexpr double pbin_width = 50;  // MeV
constexpr std::size_t npbins = 60; // up to 3 GeV
constexpr double tmax = 30, dt = 0.1;
} // namespace

FoldingCorrection::Mode FoldingCorrection::ParseMode(const std::string &name) {
    if(name == "Full") return Mode::Full;
    if(name == "Limited") return Mode::Limited;
    if(name == "Collided") return Mode::Collided;
    throw std::runtime_error("FoldingCorrection: unknown mode " + name +
                             " (expected Full, Limited or Collided)");
}

FoldingCorrection::Method FoldingCorrection::ParseMethod(const std::string &name) {
    if(name == "Table") return Method::Table;
    if(name == "Event") return Method::Event;
    throw std::runtime_error("FoldingCorrection: unknown method " + name +
                             " (expected Table or Event)");
}

FoldingCorrection::PionMode FoldingCorrection::ParsePionMode(const std::string &name) {
    if(name == "Skip") return PionMode::Skip;
    if(name == "Nucleon") return PionMode::Nucleon;
    if(name == "Fold") return PionMode::Fold;
    throw std::runtime_error("FoldingCorrection: unknown pion mode " + name +
                             " (expected Skip, Nucleon or Fold)");
}

FoldingCorrection::FoldingCorrection(Mode mode, double max_delta, std::size_t paths_per_bin,
                                     std::size_t npauli, Method method, double width,
                                     PionMode pions)
    : m_mode{mode}, m_method{method}, m_max_delta{max_delta}, m_width{width}, m_pions{pions},
      m_paths{paths_per_bin}, m_npauli{npauli}, m_radii{0, 0.75, 1.25, 1.75, 2.25, 2.75, 3.5} {
    if(pions == PionMode::Fold && method != Method::Event)
        throw std::runtime_error("FoldingCorrection: pion broadening needs Method Event");
    const auto nt = static_cast<std::size_t>(tmax / dt) + 1;
    for(std::size_t k = 0; k < nt; ++k) m_times.push_back(static_cast<double>(k) * dt);
    m_offsets.push_back(0);
    for(double offset = 0.2; offset < 4000; offset *= 1.04) m_offsets.push_back(offset);
    m_ensembles.resize(2 * m_radii.size() * npbins);
    m_built.assign(2 * npbins, false);
}

std::size_t FoldingCorrection::Stratum(double radius) const {
    std::size_t k = 0;
    while(k + 1 < m_radii.size() && radius >= m_radii[k + 1]) ++k;
    return k;
}

std::size_t FoldingCorrection::Index(bool proton, std::size_t stratum, std::size_t pbin) const {
    return ((proton ? 1 : 0) * m_radii.size() + stratum) * npbins + pbin;
}

void FoldingCorrection::Build(Cascade &cascade, const std::shared_ptr<Nucleus> &nucleus,
                              bool proton, std::size_t pbin) {
    spdlog::debug("FoldingCorrection: building tables for {} momentum bin {}",
                  proton ? "proton" : "neutron", pbin);
    const std::size_t nt = m_times.size();
    for(std::size_t s = 0; s < m_radii.size(); ++s) {
        auto &ens = m_ensembles[Index(proton, s, pbin)];
        ens.survival.assign(nt, 0);
        ens.cumulative.assign(nt, 0); // accumulates <sqrt S> first
    }
    const PID pid = proton ? PID::proton() : PID::neutron();
    for(std::size_t path = 0; path < m_paths; ++path) {
        // The interactions read in-medium quantities from the event's nucleus
        Event event;
        event.CurrentNucleus() = nucleus;
        event.Hadrons() = nucleus->GenerateConfig();
        std::vector<std::size_t> candidates;
        for(std::size_t i = 0; i < event.Hadrons().size(); ++i)
            if(event.Hadrons()[i].ID() == pid) candidates.push_back(i);
        const std::size_t idx = Random::Instance().Pick(candidates);
        auto &part = event.Hadrons()[idx];
        const double p =
            (static_cast<double>(pbin) + Random::Instance().Uniform(0.0, 1.0)) * pbin_width;
        const double cost = Random::Instance().Uniform(-1.0, 1.0),
                     sint = std::sqrt(1 - cost * cost);
        const double phi = Random::Instance().Uniform(0.0, 2 * M_PI), mass = part.Info().Mass();
        part.SetMomentum({std::sqrt(p * p + mass * mass), p * sint * std::cos(phi),
                          p * sint * std::sin(phi), p * cost});
        part.Status() = ParticleStatus::propagating;

        const auto survival = cascade.SurvivalProfile(event, nucleus.get(), idx, m_times, m_npauli);
        auto &ens = m_ensembles[Index(proton, Stratum(part.Position().Magnitude()), pbin)];
        for(std::size_t k = 0; k < nt; ++k) {
            ens.survival[k] += survival[k];
            ens.cumulative[k] += std::sqrt(survival[k]);
        }
        ens.atom += std::sqrt(survival.back());
        ens.transparency += survival.back();
        ens.n += 1;
    }

    // Cumulative of the folding function of <sqrt S> in |offset|:
    // G(D) = A(inf) + (2/pi) int dt (A(t) - A(inf)) sin(D t)/t
    for(std::size_t s = 0; s < m_radii.size(); ++s) {
        auto &ens = m_ensembles[Index(proton, s, pbin)];
        if(ens.n == 0) continue;
        std::vector<double> amplitude(nt);
        for(std::size_t k = 0; k < nt; ++k) {
            ens.survival[k] /= ens.n;
            amplitude[k] = ens.cumulative[k] / ens.n;
        }
        ens.atom /= ens.n;
        ens.transparency /= ens.n;
        ens.cumulative.assign(m_offsets.size(), 0);
        for(std::size_t k = 0; k < m_offsets.size(); ++k) {
            const double omega = m_offsets[k] / Constant::HBARC;
            double g = 0;
            for(std::size_t i = 1; i < nt; ++i) {
                const double t = (static_cast<double>(i) - 0.5) * dt;
                const double a = 0.5 * (amplitude[i - 1] + amplitude[i]) - ens.atom;
                g += (omega > 0 ? std::sin(omega * t) / t : 0.0) * a * dt;
            }
            ens.cumulative[k] =
                std::max(ens.atom + 2 / M_PI * g, k > 0 ? ens.cumulative[k - 1] : 0.0);
        }
    }
}

double FoldingCorrection::Quantile(const Ensemble &ens, double c) const {
    const auto &G = ens.cumulative;
    if(G.empty() || c <= G[0]) return 0;
    const auto it = std::lower_bound(G.begin(), G.end(), c);
    const auto k = static_cast<std::size_t>(it - G.begin());
    if(k >= G.size()) return m_offsets.back();
    const double f = (c - G[k - 1]) / std::max(1e-15, G[k] - G[k - 1]);
    return m_offsets[k - 1] + f * (m_offsets[k] - m_offsets[k - 1]);
}

double FoldingCorrection::Survival(const Ensemble &ens, double t) const {
    const double x = std::min(t, tmax) / dt;
    const auto i = std::min(static_cast<std::size_t>(x), m_times.size() - 2);
    return ens.survival[i] + (x - static_cast<double>(i)) * (ens.survival[i + 1] - ens.survival[i]);
}

double FoldingCorrection::Cumulative(const Ensemble &ens, double delta) const {
    const auto &G = ens.cumulative;
    if(delta >= m_offsets.back()) return G.back();
    const auto it = std::upper_bound(m_offsets.begin(), m_offsets.end(), delta);
    const auto k = static_cast<std::size_t>(it - m_offsets.begin());
    const double f = (delta - m_offsets[k - 1]) / (m_offsets[k] - m_offsets[k - 1]);
    return G[k - 1] + f * (G[k] - G[k - 1]);
}

const FoldingCorrection::Ensemble *FoldingCorrection::Table(Cascade &cascade,
                                                            const std::shared_ptr<Nucleus> &nucleus,
                                                            const Particle &primary) {
    const bool proton = primary.ID() == PID::proton();
    const auto pbin =
        std::min(static_cast<std::size_t>(primary.Momentum().P() / pbin_width), npbins - 1);
    const std::size_t built = (proton ? 1 : 0) * npbins + pbin;
    if(!m_built[built]) {
        Build(cascade, nucleus, proton, pbin);
        m_built[built] = true;
    }
    const auto &ens = m_ensembles[Index(proton, Stratum(primary.Position().Magnitude()), pbin)];
    return ens.n > 0 ? &ens : nullptr;
}

double FoldingCorrection::Delta(const Ensemble &ens, double t1, double delta_max) const {
    // Comonotone coupling: early collisions get the large offsets, escapes the atom
    const double rank =
        t1 >= 0 ? 1 - Survival(ens, t1)
                : (1 - ens.transparency) + Random::Instance().Uniform(0.0, 1.0) * ens.transparency;
    double c = 1 - rank;
    if(c <= ens.atom || delta_max <= 0) return 0;
    if(delta_max < m_offsets.back() && ens.atom < 1)
        c = ens.atom + (c - ens.atom) * (Cumulative(ens, delta_max) - ens.atom) / (1 - ens.atom);
    const double sign = Random::Instance().Uniform(0.0, 1.0) < 0.5 ? -1 : 1;
    return sign * std::min(Quantile(ens, c), delta_max);
}

std::optional<std::size_t> FoldingCorrection::Target(const Event &event) const {
    std::vector<std::size_t> nucleons;
    std::size_t others = 0, pions = 0;
    const auto &hadrons = event.Hadrons();
    for(std::size_t i = 0; i < hadrons.size(); ++i) {
        if(!hadrons[i].IsPropagating()) continue;
        if(hadrons[i].Info().IsNucleon())
            nucleons.push_back(i);
        else if(hadrons[i].Info().IsPion())
            ++pions;
        else
            ++others;
    }
    if(nucleons.size() != 1 || others > 0 || (pions > 0 && m_pions == PionMode::Skip))
        return std::nullopt;
    return nucleons[0];
}

std::pair<double, double>
FoldingCorrection::PathDelta(const std::vector<Cascade::PairFactor> &factors,
                             const Cascade::FirstCollision *hit, std::size_t source,
                             double delta_max) const {
    const std::size_t n = factors.size();
    if(n == 0 || delta_max <= 0) return {0, 1};
    std::vector<double> S(n + 1, 1);
    for(std::size_t k = 0; k < n; ++k) S[k + 1] = S[k] * factors[k].keep;
    const double ainf = std::sqrt(S[n]);
    if(ainf >= 1) return {0, 1};

    // Uniform shared with the cascade outcome: (S_k, S_{k-1}] for a first collision at pair k
    double lo = 0, hi = S[n];
    if(hit) {
        const auto pair = std::find_if(factors.begin(), factors.end(), [&](const auto &f) {
            return f.source == source && f.target == hit->target;
        });
        const auto k = static_cast<std::size_t>(pair - factors.begin());
        if(k < n) {
            lo = S[k + 1];
            hi = S[k];
        } else { // partner off the list (P = 0 there): S at the collision time
            std::size_t m = 0;
            while(m < n && factors[m].time <= hit->time) ++m;
            lo = hi = S[m];
        }
    }
    const double U = lo + Random::Instance().Uniform(0.0, 1.0) * (hi - lo);
    if(U < ainf) return {0, 1};

    // Smoothed steps (closed form): F(D) = sum_j c_j exp(-D^2 s_j^2/2) sin(D t_j)/(pi D)
    struct Term {
        double c, t, s;
    };
    std::vector<Term> terms;
    double smin = std::numeric_limits<double>::infinity(), tlast = 0;
    for(std::size_t j = 0; j < n; ++j) {
        const double w = std::sqrt(S[j]) - std::sqrt(S[j + 1]);
        if(!(w > 0)) continue;
        const double t = std::max(factors[j].time, 1e-3);
        const double s = std::min(factors[j].width, t / 3);
        terms.push_back({w / std::erf(t / (std::sqrt(2.0) * s)), t, s});
        smin = std::min(smin, s);
        tlast = std::max(tlast, t);
    }
    auto F = [&](double delta) { // per MeV
        const double om = delta / Constant::HBARC;
        double f = 0;
        for(const auto &term : terms) {
            const double x = om * term.t;
            const double sinc = std::abs(x) < 1e-6 ? term.t : std::sin(x) / om;
            f += term.c * std::exp(-0.5 * om * om * term.s * term.s) * sinc;
        }
        return f / (M_PI * Constant::HBARC);
    };

    // |F| and F on a uniform grid in |Delta| (both signs), out to the bound or where the
    // smoothing has killed every term
    const double dmax = std::min({delta_max, 4000.0, 7 * Constant::HBARC / smin});
    const double step = std::min(4.0, M_PI * Constant::HBARC / (16 * tlast));
    const auto ngrid = static_cast<std::size_t>(std::ceil(dmax / step)) + 1;
    if(ngrid < 2) return {0, 1};
    std::vector<double> grid(ngrid), values(ngrid), Q(ngrid, 0);
    double integral = 0;
    for(std::size_t i = 0; i < ngrid; ++i) {
        grid[i] = std::min(static_cast<double>(i) * step, dmax);
        values[i] = F(grid[i]);
        if(i == 0) continue;
        const double dd = 2 * (grid[i] - grid[i - 1]);
        Q[i] = Q[i - 1] + 0.5 * (std::abs(values[i - 1]) + std::abs(values[i])) * dd;
        integral += 0.5 * (values[i - 1] + values[i]) * dd;
    }
    const double L = Q.back();
    if(!(L > 0) || !(integral > 0)) return {0, 1};

    // Comonotone within the path: early amplitude decay (U near 1) gets the large |Delta|
    const double target = (U - ainf) / (1 - ainf) * L;
    auto it = std::lower_bound(Q.begin(), Q.end(), target);
    const auto i = std::clamp<std::size_t>(static_cast<std::size_t>(it - Q.begin()), 1, ngrid - 1);
    const double f = (target - Q[i - 1]) / std::max(1e-300, Q[i] - Q[i - 1]);
    const double delta = grid[i - 1] + std::clamp(f, 0.0, 1.0) * (grid[i] - grid[i - 1]);
    const double sign = Random::Instance().Uniform(0.0, 1.0) < 0.5 ? -1 : 1;
    const double weight = (F(delta) < 0 ? -1 : 1) * L / integral;
    return {sign * delta, weight};
}

double FoldingCorrection::Apply(Cascade &cascade, Event &event, const Event &initial,
                                std::size_t idx) {
    const Particle &primary = initial.Hadrons()[idx];
    const auto &nucleus = event.CurrentNucleus();
    if(!nucleus || !primary.Info().IsNucleon()) return 0;
    const double p = primary.Momentum().P();

    // Real part: first moment of the folding function, the potential at the vertex
    double shift = 0;
    if(auto potential = nucleus->GetPotential())
        shift = potential->operator()(p, primary.Position().Magnitude()).rvector;

    // Lines that broaden: the nucleon, and with PionMode Fold the pions of the vertex
    std::vector<std::size_t> sources{idx};
    if(m_pions == PionMode::Fold)
        for(std::size_t i = 0; i < initial.Hadrons().size(); ++i)
            if(initial.Hadrons()[i].IsPropagating() && initial.Hadrons()[i].Info().IsPion())
                sources.push_back(i);

    // The cascade outcome: the earliest first collision among them
    const auto &first = cascade.FirstCollisions();
    const Cascade::FirstCollision *hit = nullptr;
    std::size_t hit_source = idx;
    for(const auto source : sources) {
        const auto it = first.find(source);
        if(it != first.end() && (!hit || it->second.time < hit->time)) {
            hit = &it->second;
            hit_source = source;
        }
    }
    const double t1 = hit ? hit->time : -1;

    double delta_max = m_max_delta;
    if(m_mode != Mode::Full) {
        const auto &leptons = event.Leptons();
        auto with_status = [&](ParticleStatus status) {
            return std::find_if(leptons.begin(), leptons.end(), [&](const Particle &part) {
                return part.Info().IsLepton() && part.Status() == status;
            });
        };
        const auto beam = with_status(ParticleStatus::initial_state);
        const auto out = with_status(ParticleStatus::final_state);
        if(beam == leptons.end() || out == leptons.end()) return 0;
        // Keep 0 < omega + offset < E' - m for both signs of Delta
        const double omega = beam->Momentum().E() - out->Momentum().E();
        const double room = out->Momentum().E() - out->Info().Mass();
        delta_max = std::min(delta_max, std::min(omega + shift, room - shift));
        if(delta_max < 0) return 0;
    }
    if(m_mode == Mode::Collided)
        delta_max = hit ? std::min(delta_max, std::max(0.0, hit->energy_loss)) : 0;

    double delta = 0, weight = 1;
    if(m_method == Method::Event) {
        Event path = initial;
        std::vector<Cascade::PairFactor> factors;
        for(const auto source : sources) {
            const double velocity = initial.Hadrons()[source].Beta().Magnitude();
            if(!(velocity > 0)) continue;
            for(auto factor : cascade.SurvivalFactors(path, nucleus.get(), source, m_npauli)) {
                factor.width = (m_width > 0 ? m_width : factor.width) / velocity; // fm/c
                factors.push_back(factor);
            }
        }
        std::sort(factors.begin(), factors.end(),
                  [](const auto &a, const auto &b) { return a.time < b.time; });
        std::tie(delta, weight) = PathDelta(factors, hit, hit_source, delta_max);
    } else {
        const auto *ens = Table(cascade, nucleus, primary);
        delta = ens ? Delta(*ens, t1, delta_max) : 0;
    }
    const double offset = shift + delta;
    if(!ShiftLepton(event, offset)) return 0;
    event.Weight() *= weight;
    return offset;
}

bool FoldingCorrection::ShiftLepton(Event &event, double offset) {
    auto shift = [&](Particle &lepton) {
        const double energy = lepton.Momentum().E() - offset, mass = lepton.Info().Mass();
        if(energy <= mass) return false;
        const auto dir = lepton.Momentum().Vec3() / lepton.Momentum().P();
        const double pmag = std::sqrt(energy * energy - mass * mass);
        lepton.SetMomentum({energy, pmag * dir[0], pmag * dir[1], pmag * dir[2]});
        return true;
    };
    auto is_outgoing_lepton = [](const Particle &part) {
        return part.Info().IsLepton() && part.Status() == ParticleStatus::final_state;
    };

    auto &leptons = event.Leptons();
    auto lepton = std::find_if(leptons.begin(), leptons.end(), is_outgoing_lepton);
    if(lepton == leptons.end()) return false;
    const Particle original = *lepton;
    if(!shift(*lepton)) return false;

    // The writer reads the history: update the same lepton in the primary vertex
    if(auto *primary = event.History().Primary()) {
        for(auto &part : primary->ParticlesOut()) {
            if(part.ID() == original.ID() && part.Momentum().Approx(original.Momentum(), 1e-8)) {
                part.SetMomentum(lepton->Momentum());
                break;
            }
        }
    }
    return true;
}
