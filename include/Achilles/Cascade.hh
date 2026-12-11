#ifndef CASCADE_HH
#define CASCADE_HH

#include <array>
#include <queue>
#include <vector>

#include "Achilles/DecayHandler.hh"
#include "Achilles/FourVector.hh"
#include "Achilles/InteractionHandler.hh"
#include "Achilles/Interactions.hh"
#include "Achilles/ParticleInfo.hh"
#include "Achilles/SymplecticIntegrator.hh"
#include "Achilles/ThreeVector.hh"

#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wshadow"
#pragma GCC diagnostic pop

namespace achilles {

class Nucleus;
class Particle;
class Event;
class PID;

using Particles = std::vector<Particle>;
using InteractionDistances = std::vector<std::pair<std::size_t, double>>;

/// The Cascade class performs a cascade of the nucleons inside the nucleus. The nucleons that
/// are struck in the hard interaction propagate through the nuclear medium. To determine if an
/// interaction occurs, we calculate the interaction cross-section of Np and Nn, where N is the
/// propagating nucleon.
class Cascade {
    static constexpr int cMaxSteps = 100000;

  public:
    // Probability Enums
    enum ProbabilityType { Gaussian, Pion, Cylinder };
    std::string ToString(const ProbabilityType &type) {
        switch(type) {
        case Gaussian:
            return "Gaussian";
        case Pion:
            return "Pion";
        case Cylinder:
            return "Cylinder";
        }
        return "Unknown";
    }

    // In-Medium Effects Enums
    enum InMedium { None, NonRelativistic, Relativistic };
    std::string ToString(const InMedium &type) {
        switch(type) {
        case None:
            return "None";
        case NonRelativistic:
            return "NonRelativistic";
        case Relativistic:
            return "Relativistic";
        }
        return "Unknown";
    }

    // Algorithms Enums
    enum Algorithm { Base, MFP, Veto };
    std::string ToString(const Algorithm &type) {
        switch(type) {
        case Base:
            return "Base";
        case MFP:
            return "MFP";
        case Veto:
            return "Veto";
        }
        return "Unknown";
    }

    /// @name Constructor and Destructor
    ///@{

    /// Create the Cascade object
    ///@param interactions: The interaction model for pp, pn, and np interactions
    ///@param prob: The interaction probability function to be used
    ///@param dist: The maximum distance step to take when propagating
    /// TODO: Should the ProbabilityType be part of the interaction class or the cascade class?
    Cascade() = default;
    Cascade(InteractionHandler, const ProbabilityType &, Algorithm, const InMedium &,
            bool potential_prob = false, double dist = 0.03);
    Cascade(Cascade &&) = default;
    Cascade &operator=(Cascade &&) = default;

    /// Default destructor
    ~Cascade() = default;
    ///@}

    /// @name Getters
    ///@{

    // TODO: Convert to InteractionHandler
    /// Get the name of the interaction model used
    ///@return std::string: Name of the interaction model
    // std::string InteractionModel() const { return m_interactions->Name(); }

    /// Get the probability model used
    ///@return std::string: Name of the probability model
    std::string ProbabilityModel() const { return m_probability_name; }

    /// Get InMedium setting used
    ///@return std::string: InMedium setting
    std::string InMediumSetting() const {
        std::string name;
        switch(m_medium) {
        case None:
            name = "None";
            break;
        case NonRelativistic:
            name = "NonRelativistic";
            break;
        case Relativistic:
            name = "Relativistic";
            break;
        }
        return name;
    }

    /// Get potential prop option
    ///@return bool: PotentialProp option
    bool UsePotentialProp() const { return m_potential_prop; }

    /// Get step size
    ///@return double: default step size
    double StepSize() const { return distance; }

    /// @name Functions
    ///@{

    /// Give a random particle in the nucleus a kick. The kick is defined by a input
    /// four vector. To determine whether a proton or a neutron is kicked, the cross-section
    /// for protons and neutrons needs to be supplied.
    ///@param particles: The list of particles inside the nucleus
    ///@param energyTransfer: The energy transfered to the nucleon during the kick
    ///@param sigma: An array representing the cross-section for different kicked nucleons
    void Kick(Event &, const FourVector &, const std::array<double, 2> &);

    /// Reset the cascade internal variables for the next cascade
    void Reset();

    /// Helper function to make a specific nucleon as the kicked nucleon
    ///@param idx: The index of the particle that has been kicked
    void SetKicked(const std::size_t &idx) { kickedIdxs.insert(idx); }

    /// Simulate the cascade on an event until all particles either escape,
    /// are recaptured, or are in the background.
    ///@param event: The event to run the cascade evolution on
    ///@param nucleus: The nucleus to use during evolution
    ///@param maxSteps: The maximum steps to take in the cascade
    void Evolve(Event &, Nucleus *, const std::size_t &maxSteps = cMaxSteps);

    /// First accepted collision of an initially propagating particle: time (fm), the energy
    /// (MeV) it lost, E_in - max E_out over outgoing nucleons (pions) for a nucleon (pion), its
    /// kinetic energy if there are none (absorption), and the background partner
    struct FirstCollision {
        double time, energy_loss;
        std::size_t target;
    };
    /// First collisions in the last Veto evolution; particles that left without colliding are
    /// absent
    const std::map<std::size_t, FirstCollision> &FirstCollisions() const {
        return m_first_collision;
    }

    /// No-collision probability S(t) of a propagating particle on its straight line through the
    /// background of the event, with the Veto algorithm's single attempt per pair:
    /// S(t) = prod over pairs with closest approach before t of [1 - P(b^2, sigma) a], where a is
    /// the Pauli-allowed fraction of npauli sampled final states
    std::vector<double> SurvivalProfile(Event &, Nucleus *, std::size_t,
                                        const std::vector<double> &times, std::size_t npauli = 20);

    /// Factors of SurvivalProfile, sorted by time: closest-approach time (fm), background index,
    /// no-collision probability 1 - P a, the longitudinal rms (fm) of the pair's collision
    /// profile, sqrt(sigma / 2 pi) (exact for the Gaussian profile), and the propagating particle
    struct PairFactor {
        double time;
        std::size_t target;
        double keep, width;
        std::size_t source;
    };
    std::vector<PairFactor> SurvivalFactors(Event &, Nucleus *, std::size_t,
                                            std::size_t npauli = 20);

    /// Simulate evolution of a kicked particle until it interacts for the
    /// first time with another particle, accumulating the total distance
    /// traveled by the kicked particle before it interacts.
    ///@param nucleus: The nucleus to evolve according to the mean free path calculation
    ///@param maxSteps: The maximum steps to take in the particle evolution
    void MeanFreePath(Event &, Nucleus *, const std::size_t &maxSteps = cMaxSteps);

    /// Simulate the cascade until all particles either escape, are recaptured, or are in
    /// the background. This is done according to the NuWro algorithm.
    ///@param nucleus: The nucleus to evolve according to the NuWro method of cascade
    ///@param maxSteps: The maximum steps to take in the particle evolution
    void NuWro(Event &, Nucleus *, const std::size_t &maxSteps = cMaxSteps);

    /// Simulate evolution of a kicked particle until it interacts for the
    /// first time with another particle, accumulating the total distance
    /// traveled by the kicked particle before it interacts.
    ///@param nucleus: The nucleus to evolve according to the mean free path calculation
    ///@param maxSteps: The maximum steps to take in the particle evolution
    void MeanFreePath_NuWro(Event &, Nucleus *, const std::size_t &maxSteps = cMaxSteps);
    ///@}
  private:
    // Functions
    std::size_t GetInter(Particles &, const Particle &, double &stepDistance);
    void AdaptiveStep(const Particles &, const double &) noexcept;
    bool BetweenPlanes(const ThreeVector &, const ThreeVector &, const ThreeVector &,
                       double) const noexcept;
    const ThreeVector Project(const ThreeVector &, const ThreeVector &,
                              const ThreeVector &) const noexcept;
    const InteractionDistances AllowedInteractions(Particles &, const std::size_t &) noexcept;
    double GetXSec(Event &, size_t, size_t) const;
    std::size_t Interacted(Event &, size_t, const InteractionDistances &) noexcept;
    void Escaped(Particles &);
    void FinalizeMomentum(Event &, Particles &, size_t, size_t) noexcept;
    bool PauliBlocking(const Particle &) const noexcept;
    bool Absorption(Event &, Particle &, Particle &) noexcept;
    void AddIntegrator(size_t, const Particle &);
    void Propagate(size_t, Particle *);
    void PropagateSpace(size_t, Particle *, double);
    std::set<size_t> InitializeIntegrator(Event &);
    void UpdateKicked(Particles &, std::set<size_t> &);
    void Validate(Event &);
    size_t BaseAlgorithm(size_t, Event &);
    size_t MFPAlgorithm(size_t, Event &);
    void VetoEvolve(Event &);
    double Lifetime(const Particle &) const;
    bool DecayNow(Event &, size_t) const;
    double InMediumCorrection(const Particle &, const Particle &) const;
    void PropagateAll(Particles &, double) const;
    bool HasInteraction(Event &, size_t, size_t) const;
    bool Decay(Event &, size_t) const;

    // Variables
    std::set<std::size_t> kickedIdxs;
    double distance{}, timeStep{}, currentTime{};
    InteractionHandler m_interactions{};
    // TODO: Allow user to define externally which file to use
    DecayHandler m_decays{"data/decays.yml"};
    std::function<double(double, double)> probability;
    std::function<size_t(Cascade *, size_t, Event &)> algorithm;
    Algorithm m_algorithm{Base};
    Nucleus *m_nucleus;
    InMedium m_medium;
    bool m_potential_prop;
    std::map<size_t, SymplecticIntegrator> integrators;
    std::map<size_t, FirstCollision> m_first_collision;
    std::string m_probability_name;

    struct queue_entry {
        double time;
        std::pair<size_t, size_t> idxs;
        bool operator>(const queue_entry &rhs) const { return time > rhs.time; }
    };

    std::priority_queue<queue_entry, std::vector<queue_entry>, std::greater<queue_entry>>
        m_time_steps;
};

} // namespace achilles

namespace YAML {
template <> struct convert<achilles::Cascade> {
    static bool decode(const Node &node, achilles::Cascade &cascade) {
        auto handler = node["Interactions"].as<achilles::InteractionHandler>();
        auto probType = node["Probability"].as<achilles::Cascade::ProbabilityType>();
        auto mediumType = node["InMedium"].as<achilles::Cascade::InMedium>();
        auto potentialProp = node["PotentialProp"].as<bool>();
        auto distance = node["Step"].as<double>();
        auto algorithm = node["Algorithm"].as<achilles::Cascade::Algorithm>();
        cascade = achilles::Cascade(std::move(handler), probType, algorithm, mediumType,
                                    potentialProp, distance);
        return true;
    }
};

template <> struct convert<achilles::Cascade::ProbabilityType> {
    static bool decode(const Node &node, achilles::Cascade::ProbabilityType &type) {
        if(node.as<std::string>() == "Gaussian")
            type = achilles::Cascade::ProbabilityType::Gaussian;
        else if(node.as<std::string>() == "Pion")
            type = achilles::Cascade::ProbabilityType::Pion;
        else if(node.as<std::string>() == "Cylinder")
            type = achilles::Cascade::ProbabilityType::Cylinder;
        else
            return false;
        return true;
    }
};

template <> struct convert<achilles::Cascade::InMedium> {
    static bool decode(const Node &node, achilles::Cascade::InMedium &type) {
        if(node.as<std::string>() == "None")
            type = achilles::Cascade::InMedium::None;
        else if(node.as<std::string>() == "NonRelativistic")
            type = achilles::Cascade::InMedium::NonRelativistic;
        else if(node.as<std::string>() == "Relativistic")
            type = achilles::Cascade::InMedium::Relativistic;
        else
            return false;
        return true;
    }
};

template <> struct convert<achilles::Cascade::Algorithm> {
    static bool decode(const Node &node, achilles::Cascade::Algorithm &type) {
        if(node.as<std::string>() == "Base")
            type = achilles::Cascade::Algorithm::Base;
        else if(node.as<std::string>() == "MFP")
            type = achilles::Cascade::Algorithm::MFP;
        else if(node.as<std::string>() == "Veto")
            type = achilles::Cascade::Algorithm::Veto;
        else
            return false;
        return true;
    }
};
} // namespace YAML

#endif // end of include guard: CASCADE_HH
