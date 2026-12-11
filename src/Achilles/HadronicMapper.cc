// SPDX-FileCopyrightText: 2018-2026 Achilles Developers
// SPDX-License-Identifier: GPL-3.0-or-later

#include "Achilles/HadronicMapper.hh"
#include "Achilles/Constants.hh"
#include "Achilles/Event.hh"
#include "Achilles/FourVector.hh"
#include "Achilles/ThreeVector.hh"
#include "spdlog/spdlog.h"

using achilles::CoherentMapper;
using achilles::DISNucleusMapper;
using achilles::DISSingleNucleonMapper;
using achilles::HadronicBeamMapper;
using achilles::IntfSpectralMapper;
using achilles::QESpectralMapper;

using achilles::FourVector;
using achilles::ThreeVector;

FourVector HadronicBeamMapper::GenerateHadronMomentum(const FourVector& p_lepIn,
		double ran_mom,double ran_cosT,double ran_phi,double ran_E) {

    double radical = pow(p_lepIn.E(), 2) + 2 * p_lepIn.E()
					* Constant::mN + Constant::mN2 - Smin();
    if(radical <= 0.)
		radical = 0.;
	else
		radical = sqrt(radical);
    double pmin = p_lepIn.E() - radical;
    double pmax = p_lepIn.E() + radical;
    pmin = pmin < 0. ? 0. : pmin;
    pmax = pmax > 800. ? 800. : pmax;
    double dp = pmax - pmin;
    const double mom = dp * ran_mom + pmin;
    double cosT_max =
        (2 * p_lepIn.E() * Constant::mN + Constant::mN2 - mom * mom - Smin())
		/ (2 * p_lepIn.E() * mom);
    cosT_max = cosT_max > 1 ? 1 : cosT_max < -1 ? -1 : cosT_max;
    const double cosT = (cosT_max + 1) * ran_cosT - 1;
    const double sinT = sqrt(1 - cosT * cosT);
    const double phi = dPhi * ran_phi;
    ThreeVector pmom = {mom * sinT * cos(phi), mom * sinT * sin(phi), mom * cosT};

    const double det = pow(p_lepIn.E(), 2) + mom * mom + 2 * pmom * p_lepIn.Vec3() + Smin();
    double emax = Constant::mN + p_lepIn.E() - sqrt(det);
    emax = std::min(emax, Constant::mN - mom);
    emax = emax > 400. ? 400. : emax;
    const double energy = emax * ran_E - 1e-8;

    // if(emax < 0) energy = emax - 1;
    // const double energy = dE*rans[3];

    // double cosT_max = (Constant::mN2 + energy*energy - 2*Constant::mN*energy
    // - mom*mom + 2*point[1].E()*Constant::mN - 2*point[1].E()*energy -
    // Smin())/(2*mom*point[1].P()); cosT_max = cosT_max > 1 ? 1 : cosT_max;
    // const double cosT = (cosT_max + 1) * rans[1] - 1;
    // const double sinT = sqrt(1 - cosT*cosT);

#ifdef ACHILLES_EVENT_DETAILS
    spdlog::trace("  lepIn = {}", p_lepIn);
    spdlog::trace("  dp = {}", dp);
    spdlog::trace("  cosT_max = {}", cosT_max);
    spdlog::trace("  cosT = {}", cosT);
    spdlog::trace("  mom = {}", mom);
    spdlog::trace("  energy = {}", energy);
    spdlog::trace("  emax = {}", emax);
    spdlog::trace("  s = {}", (p_lepIn + p_hadIn).M2());
    spdlog::trace("  s_min = {}", Smin());
#endif

    return {Constant::mN - energy, mom * sinT * cos(phi), mom * sinT * sin(phi), mom * cosT};
}

double HadronicBeamMapper::GenerateHadronWeight(
		const FourVector& p_lepIn, const FourVector& p_hadIn,
		double& ran_mom,double& ran_cosT,double& ran_phi,double& ran_E) {

    double radical = pow(p_lepIn.E(), 2) + 2 * p_lepIn.E() * Constant::mN + Constant::mN2 - Smin();
    if(radical <= 0)
		radical = 0;
	else
		radical = sqrt(radical);
    double pmin = p_lepIn.E() - radical;
    double pmax = p_lepIn.E() + radical;
    pmin = pmin < 0 ? 0 : pmin;
    pmax = pmax > 800 ? 800 : pmax;
    double dp = pmax - pmin;
    ran_mom = (p_hadIn.P() - pmin) / dp;
    double cosT_max = (2 * p_lepIn.E() * Constant::mN + Constant::mN2 - p_hadIn.P2() - Smin()) /
                      (2 * p_lepIn.E() * p_hadIn.P());
    cosT_max = cosT_max > 1 ? 1 : cosT_max < -1 ? -1 : cosT_max;
    double dCos = (cosT_max + 1);
    ran_cosT = (p_hadIn.CosTheta() + 1) / dCos;
    ran_phi = p_hadIn.Phi() / dPhi;

    const double det = pow(p_lepIn.E(), 2) + p_hadIn.P2() + 2 * p_hadIn.Vec3()
			* p_lepIn.Vec3() + Smin();
    double emax = Constant::mN + p_lepIn.E() - sqrt(det);
    emax = std::min(emax, Constant::mN - p_hadIn.P());
    emax = emax > 400 ? 400 : emax;
    const double energy = Constant::mN - p_hadIn.E();
    // if(energy < 0) return std::numeric_limits<double>::infinity();
    const double dE = emax;
    ran_E = (energy + 1e-8) / emax;
    // ran_E = (Constant::mN - hadIn.E())/dE;

    // double cosT_max = (hadIn.M2() +
    // 2*point[1].E()*hadIn.E() -
    // Smin())/(2*hadIn.P()*point[1].P()); cosT_max = cosT_max > 1
    // ? 1 : cosT_max; const double dCos = (cosT_max + 1);
    // rans[1] = (hadIn.CosTheta() + 1) / dCos;

    double wgt = 1.0 / (p_hadIn.P2() * dp * dCos * dPhi * dE);
#ifdef ACHILLES_EVENT_DETAILS
    spdlog::trace("  Weight: {}", wgt);
    spdlog::trace("  dp: {}", dp);
    spdlog::trace("  dCos: {}", dCos);
    spdlog::trace("  dPhi: {}", dPhi);
    spdlog::trace("  dE: {}", dE);
#endif

    return wgt;
}

CoherentMapper::CoherentMapper(const ProcessInfo &info) : HadronicBeamMapper(info) {
    m_mass = ParticleInfo(info.m_incoming[1]).Mass();
}

void CoherentMapper::GeneratePoint(Event &event, const std::vector<double> &) {
    Particle init_nuc = event.CurrentNucleus()->InitParticle();
    Particle interacted(init_nuc.ID(), {m_mass, 0, 0, 0}, {}, ParticleStatus::initial_state);

    size_t targetVertex = event.addVertex(EventVertex::StatusCode::target_split);
    event.addParticle(init_nuc, Particle::OPEN_END, targetVertex);
    event.addParticle(interacted, targetVertex, *event.Primary());

#ifdef ACHILLES_EVENT_DETAILS
    Mapper<Event>::Print(__PRETTY_FUNCTION__, event, {});
#endif
}

double CoherentMapper::GenerateWeight(const Event &, std::vector<double> &) {
    return 1;
}

QESpectralMapper::QESpectralMapper(const ProcessInfo &info) : HadronicBeamMapper(info) {
    SetMasses(info.Masses());
}

void QESpectralMapper::GeneratePoint(Event &event, const std::vector<double> &rans) {
    FourVector p_hadron = GenerateHadronMomentum(event.leptonIn().Momentum(),
			rans[0],rans[1],rans[2],rans[3]);

    Particle init_nuc = event.CurrentNucleus()->InitParticle(true);
    Particle hadron(event.processInfo().m_incoming[1], p_hadron, {}, ParticleStatus::initial_state);

    size_t targetVertex = event.addVertex(EventVertex::StatusCode::target_split);
    event.addParticle(init_nuc, Particle::OPEN_END, targetVertex);
    event.addParticle(hadron, targetVertex, *event.Primary());

#ifdef ACHILLES_EVENT_DETAILS
    Mapper<Event>::Print(__PRETTY_FUNCTION__, event, rans);
#endif
}

double QESpectralMapper::GenerateWeight(const Event &event, std::vector<double> &rans) {
#ifdef ACHILLES_EVENT_DETAILS
    Mapper<Event>::Print(__PRETTY_FUNCTION__, event, rans);
#endif
    crefParticles incoming = event.particlesIn(*event.Primary());

    const FourVector &lepIn = incoming[0].get().Momentum();
    const FourVector &hadIn = incoming[1].get().Momentum();

    return GenerateHadronWeight(lepIn,hadIn,rans[0],rans[1],rans[2],rans[3]);
}

IntfSpectralMapper::IntfSpectralMapper(const ProcessInfo &info) : HadronicBeamMapper(info) {
    SetMasses(info.Masses());
}

void IntfSpectralMapper::GeneratePoint(Event &event, const std::vector<double> &rans) {
    const FourVector &lepIn = event.leptonIn().Momentum();
    // Generate spectator momentum from a flat distribution
    double p2 = dp2 * rans[4];
    double cosT2 = dCos2 * rans[5] - 1.;
    double sinT2 = sqrt(1 - cosT2 * cosT2);
    double phi2 = dPhi * rans[6];

    ThreeVector pmom2 = {p2 * sinT2 * cos(phi2), p2 * sinT2 * sin(phi2), p2 * cosT2};
    double E2 = sqrt(p2 * p2 + Constant::mN2);

    FourVector p_hadron = GenerateHadronMomentum(lepIn, rans[0], rans[2], rans[2], rans[3]);
    FourVector p_spectator = {E2, pmom2[0], pmom2[1], pmom2[2]};

    Particle init_nuc = event.CurrentNucleus()->InitParticle(true);
    Particle hadron(event.processInfo().m_incoming[1], p_hadron, {}, ParticleStatus::initial_state);
    Particle spectator(event.processInfo().m_spectator[0], p_spectator, {},
                       ParticleStatus::spectator);

    size_t targetVertex = event.addVertex(EventVertex::StatusCode::target_split);
    event.addParticle(init_nuc, Particle::OPEN_END, targetVertex);
    event.addParticle(hadron, targetVertex, *event.Primary());
    event.addParticle(spectator, targetVertex, Particle::OPEN_END);

#ifdef ACHILLES_EVENT_DETAILS
    Mapper<Event>::Print(__PRETTY_FUNCTION__, event, rans);
    spdlog::trace("  lepIn = {}", lepIn);
    spdlog::trace("  dp = {}", dp);
    spdlog::trace("  cosT_min = {}", cosT_max);
    spdlog::trace("  cosT_max = {}", cosT_max);
    spdlog::trace("  cosT = {}", cosT);
    spdlog::trace("  mom = {}", mom);
    spdlog::trace("  energy = {}", energy);
    spdlog::trace("  emax = {}", emax);
    spdlog::trace("  s = {}", (lepIn + point[1]).M2());
    spdlog::trace("  s_min = {}", Smin());
#endif
}

double IntfSpectralMapper::GenerateWeight(const Event &event, std::vector<double> &rans) {
    crefParticles targetOut =
        event.particlesOut(*event.uniqueVertex(EventVertex::StatusCode::target_split));

    const FourVector &lepIn = event.leptonIn().Momentum();
    const FourVector &hadIn = targetOut[0].get().Momentum();
    const FourVector &spectator = targetOut[1].get().Momentum();

    double wgt = GenerateHadronWeight(lepIn,hadIn,rans[0],rans[1],rans[2],rans[3]);

    rans[4] = spectator.P() / dp2;
    rans[5] = (spectator.CosTheta() + 1) / dCos2;
    rans[6] = spectator.Phi() / dPhi;

    wgt /= spectator.P2() * dp2 * dCos2 * dPhi;
#ifdef ACHILLES_EVENT_DETAILS
    Mapper<Event>::Print(__PRETTY_FUNCTION__, event, rans);
    spdlog::trace("  Weight: {}", wgt);
    spdlog::trace("  dp: {}", dp);
    spdlog::trace("  dCos: {}", dCos);
    spdlog::trace("  dPhi: {}", dPhi);
    spdlog::trace("  dE: {}", dE);
#endif

    return wgt;
}

FourVector achilles::getQuarkMomentum(const FourVector &pLepton, const FourVector &pHadron,
                                      double x) {
    // ~~ Boost to COM Frame ~~
    ThreeVector com = (pLepton + pHadron).BoostVector();
    FourVector pHadBoosted = pHadron.Boost(com);

    // Rotated hadron momentum is always [E,0,0,pZ=|p|]
    // Instead of rotating I'll just call P() to act as pZ

    // ~~ Lightcone Coords ~~
    // p+_hadron = (Ehad + pZhad)/sqrt(2)
    // p+ = x * p+_hadron
    // pQuark=[(p+ + p-)/sqrt(2),0,0,(p+ - p-)/sqrt(2)] (regular coords)
    // p- = mQuark^2/2p+ = 0 for massless quark
    // => Equark = pZquark (rotated) = p+/sqrt(2) = x*(Ehad+pZhad)/2
    double Eq = x * (pHadBoosted.E() + pHadBoosted.P()) / 2.0;
    // => pQuark (COM frame, rotated) = [Eq,0,0,Eq]

    // ~~ Rotate/Boost Back ~~
    // pQuark (COM frame, unrotated) = [Eq,Eq*(original unit vector)]
    // Want to return in Lab Frame (so boost by -com)
    return FourVector(pHadBoosted.Vec3().Unit() * Eq, Eq).Boost(-com);
}

double achilles::getX(const FourVector &pLepton, const FourVector &pHadron,
                      const FourVector &pQuark) {
    // Reversing the previous function
    ThreeVector com = (pLepton + pHadron).BoostVector();
    FourVector pHadBoosted = pHadron.Boost(com);
    return 2.0 * pQuark.Boost(com).E() / (pHadBoosted.E() + pHadBoosted.P());
}

double achilles::xi_TMC(double x, double M2, double Q2) {
    // Target Mass Correction of x -> xi
    // via https://arxiv.org/pdf/2301.07715 eq 2.3 - 2.4
    return x * 2. / (1. + sqrt(1. + 4. * x * x * M2 / Q2));
}

static double xMin = 1e-10, xMax = 1.0;

DISSingleNucleonMapper::DISSingleNucleonMapper(const ProcessInfo &info) : HadronicBeamMapper(info) {
    SetMasses(info.Masses());
    // Hadron is always stationary in this model
    ParticleInfo pi(*info.m_dis_hadron_in);
    m_nucleon = Particle(pi, {pi.Mass(), 0, 0, 0}, {}, ParticleStatus::target);
}

void DISSingleNucleonMapper::GeneratePoint(Event &event, const std::vector<double> &rans) {
    // Generate initial quark state
    double x = xMin * pow(xMax / xMin, rans[0]);
    FourVector pQuark = getQuarkMomentum(event.leptonIn().Momentum(), m_nucleon.Momentum(), x);
    Particle quark(event.processInfo().m_incoming[1], pQuark, {}, ParticleStatus::initial_state);

    size_t targetVertex = event.addVertex(EventVertex::StatusCode::extract_quark);
    event.addParticle(m_nucleon, Particle::OPEN_END, targetVertex);
    event.addParticle(quark, targetVertex, *event.Primary());
}

double DISSingleNucleonMapper::GenerateWeight(const Event &event, std::vector<double> &rans) {
    crefParticles incoming = event.particlesIn(*event.Primary());
    const FourVector &pQuark = incoming[1].get().Momentum();
    double x = getX(incoming[0].get().Momentum(), m_nucleon.Momentum(), pQuark);
    rans[0] = log(x / xMin) / log(xMax / xMin);
    return 1.0 / (x * log(xMax / xMin));
}

DISNucleusMapper::DISNucleusMapper(const ProcessInfo &info) : HadronicBeamMapper(info) {
    SetMasses(info.Masses());
}

void DISNucleusMapper::GeneratePoint(Event &event, const std::vector<double> &rans) {
    const FourVector &lepIn = event.leptonIn().Momentum();

    FourVector p_hadron = GenerateHadronMomentum(lepIn, rans[0], rans[1], rans[2], rans[3]);
    double x = xMin * pow(xMax / xMin, rans[4]);
    FourVector p_quark = getQuarkMomentum(lepIn, p_hadron, x);

    Particle init_nuc = event.CurrentNucleus()->InitParticle();
    Particle hadron(*event.processInfo().m_dis_hadron_in, p_hadron, {},
                    ParticleStatus::initial_state);
    Particle quark(event.processInfo().m_incoming[1], p_quark, {}, ParticleStatus::initial_state);

    size_t targetVertex = event.addVertex(EventVertex::StatusCode::target_split);
    size_t quarkVertex = event.addVertex(EventVertex::StatusCode::extract_quark, quark.Position());
    event.addParticle(init_nuc, Particle::OPEN_END, targetVertex);
    event.addParticle(hadron, targetVertex, quarkVertex);
    event.addParticle(quark, quarkVertex, *event.Primary());
}

double DISNucleusMapper::GenerateWeight(const Event &event, std::vector<double> &rans) {
    crefParticles incoming = event.particlesIn(*event.Primary());
    crefParticles targetOut =
        event.particlesOut(*event.uniqueVertex(EventVertex::StatusCode::target_split));

    const FourVector &lepIn = incoming[0].get().Momentum();
    const FourVector &quarkIn = incoming[1].get().Momentum();
    const FourVector &hadIn = targetOut[0].get().Momentum();

    double x = getX(lepIn, hadIn, quarkIn);
    double wgt = GenerateHadronWeight(lepIn,hadIn,rans[0],rans[1],rans[2],rans[3]);

    return wgt / (x * log(xMax / xMin));
}