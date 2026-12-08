// SPDX-FileCopyrightText: 2018-2026 Achilles Developers
// SPDX-License-Identifier: GPL-3.0-or-later

#ifndef PARTICLE_ID_HH
#define PARTICLE_ID_HH

// The classes in this file are inspired from the implementation found in Sherpa

#include <functional>
#include <map>
#include <memory>
#include <spdlog/spdlog.h>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "fmt/core.h"
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wtautological-compare"
#include "fmt/ranges.h"
#pragma GCC diagnostic pop

#include "fmt/core.h"

#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wsign-conversion"
#include "yaml-cpp/yaml.h"
#pragma GCC diagnostic pop

namespace achilles {
class ParticleInfoEntry;
// class ParticleInfo;
} // namespace achilles

std::ostream &operator<<(std::ostream &, const achilles::ParticleInfoEntry &);
// std::ostream& operator<<(std::ostream&, const achilles::ParticleInfo&);

namespace achilles {
class PID {
  public:
    constexpr PID(const long int &id_ = 0) : id(id_) {}
    // PID(const long int&, bool);
    constexpr long int AsInt() const { return id; }
    constexpr PID Anti() const { return PID{-id}; }
    constexpr bool operator==(const PID &other) const { return id == other.id; }
    constexpr bool operator!=(const PID &other) const { return id != other.id; }
    constexpr bool operator<(const PID &other) const { return id < other.id; }
    constexpr bool operator>(const PID &other) const { return id > other.id; }
    constexpr PID operator-() const { return PID{-id}; }
    constexpr PID Abs() const { return PID{Abs_()}; }
    constexpr operator long int() const { return id; }
    constexpr operator int() const { return static_cast<int>(id); }

    // Names for common particles
    // undefined
    static constexpr PID undefined() { return PID{0}; }
    // Quarks
    static constexpr PID down() { return PID{1}; }
    static constexpr PID up() { return PID{2}; }
    static constexpr PID strange() { return PID{3}; }
    static constexpr PID charm() { return PID{4}; }
    static constexpr PID bottom() { return PID{5}; }
    static constexpr PID top() { return PID{6}; }
    // Leptons
    static constexpr PID electron() { return PID{11}; }
    static constexpr PID nu_electron() { return PID{12}; }
    static constexpr PID muon() { return PID{13}; }
    static constexpr PID nu_muon() { return PID{14}; }
    static constexpr PID tau() { return PID{15}; }
    static constexpr PID nu_tau() { return PID{16}; }
    // Gauge Bosons
    static constexpr PID gluon() { return PID{21}; }
    static constexpr PID photon() { return PID{22}; }
    static constexpr PID Zboson() { return PID{23}; }
    static constexpr PID Wboson() { return PID{24}; }
    static constexpr PID Higgs() { return PID{25}; }
    // Mesons
    static constexpr PID pion0() { return PID{111}; }
    static constexpr PID pionp() { return PID{211}; }
    static constexpr PID eta() { return PID{221}; }
    static constexpr PID kaon0() { return PID{311}; }
    static constexpr PID kaonp() { return PID{321}; }
    // Baryons
    static constexpr PID proton() { return PID{2212}; }
    static constexpr PID neutron() { return PID{2112}; }
    static constexpr PID nstarp() { return PID{202212}; }
    static constexpr PID nstar0() { return PID{202112}; }
    static constexpr PID deltapp() { return PID{2224}; }
    static constexpr PID deltap() { return PID{2214}; }
    static constexpr PID delta0() { return PID{2114}; }
    static constexpr PID deltam() { return PID{1114}; }
    static constexpr PID sigma0() { return PID{3212}; }
    static constexpr PID sigmam() { return PID{3222}; }
    static constexpr PID lambda0() { return PID{3122}; }
    // Dummy hadron
    static constexpr PID dummyHadron() { return PID{2212}; }
    // Common Elements
    static constexpr PID dummyNucleus() { return PID{1000000000}; }
    static constexpr PID hydrogen() { return PID{1000010010}; }
    static constexpr PID free_neutron() { return PID{1000000010}; }
    static constexpr PID carbon() { return PID{1000060120}; }
    static constexpr PID argon() { return PID{1000180400}; }
    // Particle containers
    static constexpr PID lepton() { return PID{90}; }
    static constexpr PID neutrino() { return PID{91}; }
    static constexpr PID fermion() { return PID{92}; }
    static constexpr PID jet() { return PID{93}; }
    static constexpr PID quark() { return PID{94}; }
    static constexpr PID nucleon() { return PID{95}; }
    static constexpr PID pion() { return PID{96}; }
    // TODO: Not registered yet; Lambda and Sigma masses exceed the container mass tolerance
    static constexpr PID hyperon() { return PID{97}; }

    // Nuclear codes are +/- 10LZZZAAAI, see
    // http://pdg.lbl.gov/2019/reviews/rpp2019-rev-monte-carlo-numbering.pdf
    static constexpr PID MakeNucleus(int Z, int A, int L = 0, int I = 0) {
        return PID{1000000000 + 10000000 * L + 10000 * Z + 10 * A + I};
    }
    constexpr int NuclearL() const { return static_cast<int>((Abs_() / 10000000) % 10); }
    constexpr int NuclearZ() const { return static_cast<int>((Abs_() / 10000) % 1000); }
    constexpr int NuclearA() const { return static_cast<int>((Abs_() / 10) % 1000); }
    constexpr int NuclearI() const { return static_cast<int>(Abs_() % 10); }

    constexpr bool IsQuark() const noexcept { return Abs_() < 9; }
    constexpr bool IsLepton() const noexcept { return Abs_() > 10 && Abs_() < 19; }
    constexpr bool IsNeutrino() const noexcept { return IsLepton() && Abs_() % 2 == 0; }
    constexpr bool IsPion() const noexcept {
        return *this == PID::pion0() || Abs() == PID::pionp();
    }
    constexpr bool IsBaryon() const noexcept { return Abs_() % 10000 >= 1000; }
    constexpr bool IsNucleon() const noexcept {
        return Abs() == PID::proton() || Abs() == PID::neutron();
    }
    constexpr bool IsDelta() const noexcept {
        return Abs() == PID::deltapp() || Abs() == PID::deltap() || Abs() == PID::delta0() ||
               Abs() == PID::deltam();
    }
    constexpr bool IsNucleus() const noexcept { return Abs_() > 1000000000; }

    constexpr bool IsBHadron() const noexcept { return IsHadronWithQuark(PID::bottom()); }
    constexpr bool IsCHadron() const noexcept { return IsHadronWithQuark(PID::charm()); }
    constexpr bool IsSHadron() const noexcept { return IsHadronWithQuark(PID::strange()); }

    // Stream Operator
    template <typename OStream> friend OStream &operator<<(OStream &os, const PID &pid) {
        os << pid.id;
        return os;
    }
    template <typename IStream> friend IStream &operator>>(IStream &is, PID &pid) {
        is >> pid.id;
        return is;
    }

    // Ensure id matches the numbering scheme defined at:
    // http://pdg.lbl.gov/2019/reviews/rpp2019-rev-monte-carlo-numbering.pdf
    bool valid_nucleus() const;

  private:
    long int id;

    // Ensure id matches the numbering scheme defined at:
    // http://pdg.lbl.gov/2019/reviews/rpp2019-rev-monte-carlo-numbering.pdf
    // TODO: Implement this function, may not be explicitly needed though
    // bool valid(const long int&);
    constexpr long int Abs_() const noexcept { return id < 0 ? -id : id; }
    constexpr bool IsHadronWithQuark(const PID &quark) const noexcept {
        return IsHadronWithQuark(Abs_(), quark.Abs_());
    }
    static constexpr bool IsHadronWithQuark(long int abs_id, long int quark) noexcept {
        if(abs_id < 100) return false;
        if(abs_id - 100 * abs_id / 100 < 10) return false;
        if((abs_id - 100 * abs_id / 100) / 10 == quark) return true;
        if((abs_id - 1000 * abs_id / 1000) / 100 == quark) return true;
        if((abs_id - 10000 * abs_id / 10000) / 1000 == quark) return true;
        return false;
    }
};

class ParticleInfo;

class ParticleInfoEntry {
  public:
    ParticleInfoEntry() : id(PID::undefined()) {}
    ParticleInfoEntry(PID, double, double, int, int, int, int, int, int, bool, bool, std::string,
                      std::string);

    ParticleInfoEntry(const ParticleInfoEntry &info) = default;
    ParticleInfoEntry(ParticleInfoEntry &&info) = default;

    ~ParticleInfoEntry() = default;
    ParticleInfoEntry &operator=(const ParticleInfoEntry &other) = default;
    ParticleInfoEntry &operator=(ParticleInfoEntry &&other) = default;

    bool operator==(const ParticleInfoEntry &other) const noexcept {
        return id == other.id && mass == other.mass && hmass == other.hmass &&
               width == other.width && icharge == other.icharge && strong == other.strong &&
               spin == other.spin && stable == other.stable && majorana == other.majorana &&
               massive == other.massive && hadron == other.hadron && idname == other.idname &&
               antiname == other.antiname && isospin == other.isospin;
    }
    bool operator!=(const ParticleInfoEntry &other) const noexcept { return !(*this == other); }
    bool IsGroup() const noexcept { return !members.empty(); }
    const std::vector<PID> &Members() const noexcept;
    void ClearMembers() noexcept;
    void AddMember(PID);

    std::string ToString() const noexcept {
        return fmt::format("{:10d} {:20s} {:20s} {:^8d} {: .4e}    {:.4e}", static_cast<int>(id),
                           idname, antiname, stable, mass, width);
    }

    friend class ParticleInfo;
    friend struct YAML::convert<ParticleInfoEntry>;
    friend std::ostream & ::operator<<(std::ostream &, const ParticleInfoEntry &);

  private:
    PID id;
    std::vector<PID> members;
    double mass{}, hmass{}, width{};
    int icharge{}, strong{}, isospin{};
    int spin{}, stable{}, majorana{};
    bool massive{};
    bool hadron{};
    std::string idname, antiname;
    static constexpr double mass_tolerance = 5; // MeV
};

class ParticleInfo {
  private:
    using ParticleDB = std::map<PID, std::shared_ptr<ParticleInfoEntry>>;
    using ContainerRule = std::function<bool(const ParticleInfo &)>;
    static ParticleDB particleDB;
    static std::map<std::string, PID> nameToPID;
    static void BuildDatabase(const std::string &);
    // Find the entry for a PID, synthesizing and caching one for nuclei absent from the
    // database. Throws for any other unknown PID.
    static std::shared_ptr<ParticleInfoEntry> Lookup(PID);
    static std::shared_ptr<ParticleInfoEntry> BuildNucleusEntry(PID);

  public:
    ParticleInfo(std::shared_ptr<ParticleInfoEntry> info_, const bool &anti_ = false)
        : info(std::move(info_)), anti(anti_) {
        InitDatabase("data/Particles.yml");
        if(particleDB.find(info->id) == particleDB.end()) particleDB[info->id] = info;
        if(anti && info->majorana == 0) anti = anti_;
    }

    explicit ParticleInfo(const long int &id) : info(nullptr), anti(false) {
        InitDatabase("data/Particles.yml");
        info = Lookup(static_cast<PID>(std::abs(id)));
        if(id < 0 && info->majorana == 0) anti = true;
    }

    ParticleInfo(PID id, const bool &anti_ = false) : info(nullptr), anti(anti_) {
        InitDatabase("data/Particles.yml");
        if(id < PID::undefined()) {
            id = -id;
            anti = true;
        }
        info = Lookup(id);
        if(anti_ && info->majorana == 0) anti = anti_;
    }

    ParticleInfo(const ParticleInfo &) = default;
    ParticleInfo(ParticleInfo &&) = default;
    ~ParticleInfo() = default;
    ParticleInfo &operator=(const ParticleInfo &other) = default;
    ParticleInfo &operator=(ParticleInfo &&other) = default;

    ParticleInfo Anti() { return ParticleInfo(-IntID()); }

    // Property functions
    std::string Name() const noexcept { return anti ? info->antiname : info->idname; }
    PID ID() const noexcept { return info->id; }
    int IntID() const noexcept {
        return anti ? -static_cast<int>(info->id) : static_cast<int>(info->id);
    }
    bool IsNucleon() const noexcept { return info->id.IsNucleon(); }
    bool IsDelta() const noexcept { return info->id.IsDelta(); }
    bool IsPion() const noexcept { return info->id.IsPion(); }
    bool IsResonance() const noexcept { return IsHadron() && !IsStable(); }
    bool IsBaryon() const noexcept { return info->id.IsBaryon(); }
    bool IsHadron() const noexcept { return info->hadron; }
    bool IsBHadron() const noexcept { return info->id.IsBHadron(); }
    bool IsCHadron() const noexcept { return info->id.IsCHadron(); }
    bool IsSHadron() const noexcept { return info->id.IsSHadron(); }
    bool IsAnti() const noexcept { return anti; }
    bool IsFermion() const noexcept { return IntSpin() % 2 == 1; }
    bool IsBoson() const noexcept { return IntSpin() % 2 == 0; }
    bool IsScalar() const noexcept { return IntSpin() == 0; }
    bool IsVector() const noexcept { return IntSpin() == 2; }
    bool IsTensor() const noexcept { return IntSpin() == 4; }
    bool IsPhoton() const noexcept { return info->id == PID::photon(); }
    bool IsLepton() const noexcept { return info->id.IsLepton(); }
    bool IsQuark() const noexcept { return info->id.IsQuark(); }
    bool IsGluon() const noexcept { return info->id == PID::gluon(); }
    bool IsNeutrino() const noexcept { return info->id.IsNeutrino(); }
    bool IsNucleus() const noexcept { return info->id.IsNucleus(); }

    /// Returns 3 times the particle's elementary charge,
    /// so all quark charges are integers
    int IntCharge() const noexcept {
        int charge(info->icharge);
        return anti ? -charge : charge;
    }
    double Charge() const noexcept { return static_cast<double>(IntCharge()) / 3.0; }
    /// Returns 2 times the particle's spin, so fermion spins are integers
    int IntSpin() const noexcept { return info->spin; }
    double Spin() const noexcept { return static_cast<double>(info->spin) / 2.0; }
    bool SelfAnti() const noexcept { return info->majorana != 0; }
    bool Majorana() const noexcept { return info->majorana == 1; }
    int Stable() const noexcept { return info->stable; }
    bool IsStable() const noexcept;
    bool IsMassive() const noexcept { return info->mass != 0 ? info->massive : false; }
    double Mass() const noexcept { return info->massive ? info->mass : 0.0; }
    double Width() const noexcept { return info->width; }
    double IsoSpin() const noexcept { return info->isospin / 2.0; }
    // Q = Y/2 + I_3, Y = B+S+C => I_3 = Q - (B + S + C)/2
    double IsoSpinZ() const noexcept {
        return Charge() - (IsBaryon() + HasStrange() + HasCharm()) / 2.0;
    }
    size_t NSpins() const noexcept;
    bool HasStrange() const noexcept { return IsSHadron(); }
    bool HasCharm() const noexcept { return IsCHadron(); }

    double GenerateLifeTime() const;
    bool IsGroup() const noexcept { return info->IsGroup(); }
    size_t Size() const noexcept { return info->Members().size(); }
    ParticleInfo operator[](size_t i) const;

    bool Includes(const ParticleInfo &other) const;
    std::vector<ParticleInfo> Decompose() const;

    bool operator==(const ParticleInfo &other) const noexcept {
        return info == other.info && anti == other.anti;
    }
    bool operator!=(const ParticleInfo &other) const noexcept { return !(*this == other); }

    static ParticleDB &Database() { return particleDB; }
    static void InitDatabase(const std::string &filename) {
        if(particleDB.size() == 0) {
            particleDB[PID::undefined()] = std::make_shared<ParticleInfoEntry>(ParticleInfoEntry());
            BuildDatabase(filename);
            RegisterDefaultContainers();
            FinalizeContainers();
        }
    }
    static void RegisterContainer(PID id, std::string name, std::vector<PID> members);
    static void RegisterContainerRule(PID id, std::string name, ContainerRule pred);
    // Register the built-in rule-based containers (jet, quark). Rule-based so BSM /
    // Sherpa-registered states are picked up on re-finalize.
    static void RegisterDefaultContainers();
    static void FinalizeContainers();
    static void PrintDatabase();
    static const std::map<std::string, PID> &NameToPID() { return nameToPID; }

  private:
    std::shared_ptr<ParticleInfoEntry> info;
    static std::map<PID, ContainerRule> rules;
    bool anti;
};

namespace Database {
static constexpr auto Particle = ParticleInfo::Database;
static constexpr auto InitParticle = ParticleInfo::InitDatabase;
static constexpr auto PrintParticle = ParticleInfo::PrintDatabase;
} // namespace Database

} // namespace achilles

namespace YAML {

template <> struct convert<achilles::PID> {
    static bool decode(const Node &node, achilles::PID &pid) {
        if(node.IsScalar()) {
            pid = achilles::PID(node.as<int>());
            return true;
        }
        return false;
    }
};

template <> struct convert<std::set<achilles::PID>> {
    static bool decode(const Node &node, std::set<achilles::PID> &pids) {
        if(node.IsScalar()) {
            pids.insert(node.as<achilles::PID>());
            return true;
        }

        for(const auto &subnode : node) { pids.insert(subnode.as<achilles::PID>()); }
        return true;
    }
};

template <> struct convert<achilles::ParticleInfoEntry> {
    static Node encode(const achilles::ParticleInfoEntry &partInfo) {
        Node node;
        node.push_back(static_cast<int>(partInfo.id));
        node.push_back(partInfo.mass);
        node.push_back(partInfo.width);
        node.push_back(partInfo.icharge);
        node.push_back(partInfo.strong);
        node.push_back(partInfo.isospin);
        node.push_back(partInfo.spin);
        node.push_back(partInfo.stable);
        node.push_back(partInfo.majorana);
        node.push_back(partInfo.massive);
        node.push_back(partInfo.hadron);
        node.push_back(partInfo.idname);
        node.push_back(partInfo.antiname);

        return node;
    }

    static bool decode(const Node &node, achilles::ParticleInfoEntry &partInfo) {
        if(!node.IsSequence() || node.size() != 13) { return false; }

        partInfo.id = static_cast<achilles::PID>(node[0].as<int>());
        partInfo.mass = node[1].as<double>();
        partInfo.width = node[2].as<double>();
        partInfo.icharge = node[3].as<int>();
        partInfo.strong = node[4].as<int>();
        partInfo.isospin = node[5].as<int>();
        partInfo.spin = node[6].as<int>();
        partInfo.stable = node[7].as<int>();
        partInfo.majorana = node[8].as<int>();
        partInfo.massive = node[9].as<bool>();
        partInfo.hadron = node[10].as<bool>();
        partInfo.idname = node[11].as<std::string>();
        partInfo.antiname = node[12].as<std::string>();

        return true;
    }
};

} // namespace YAML

namespace fmt {

template <> struct formatter<achilles::PID> {
    constexpr auto parse(format_parse_context &ctx) -> format_parse_context::iterator {
        return ctx.begin();
    }

    auto format(const achilles::PID &pid, format_context &ctx) const -> format_context::iterator {
        return format_to(ctx.out(), "{}", pid.AsInt());
    }
};

template <> struct formatter<std::vector<achilles::PID>> {
    template <typename ParseContext> constexpr auto parse(ParseContext &ctx) { return ctx.begin(); }

    template <typename FormatContext>
    auto format(const std::vector<achilles::PID> &pids, FormatContext &ctx) {
        return format_to(ctx.out(), "[{}]", join(pids.begin(), pids.end(), ", "));
    }
};

} // namespace fmt

#endif
