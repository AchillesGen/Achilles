#ifndef EVENT_VERTEX_HH
#define EVENT_VERTEX_HH

#include "Achilles/ThreeVector.hh"

namespace achilles {

class EventVertex {
  public:
    enum class StatusCode : int {
        cascade_hit = -23,
        propagation = -22,
        primary = 1,
        target_split = 21,
        beam = 24,
        decay = 25,
        shower = 26,
        escape = 27,
        capture = 28,
        cascade_split = 29,
        extract_quark = 30,
    };

    EventVertex(size_t idx, StatusCode status, const ThreeVector &position = {})
        : m_idx{idx}, m_status{status}, m_position{position} {}
    EventVertex(const EventVertex &) = default;

	operator size_t() const { return m_idx; }
    bool operator==(const EventVertex &other) const noexcept {
        return m_idx == other.m_idx && m_status == other.m_status && m_position == other.m_position;
    }

    // Member Accessors
    size_t Index() const { return m_idx; }
    StatusCode &Status() { return m_status; }
    const StatusCode &Status() const { return m_status; }
    ThreeVector &Position() { return m_position; }
    const ThreeVector &Position() const { return m_position; }

    // Status Tests
    bool IsCascade() const { return m_status == StatusCode::cascade_hit; }
    bool IsPropagation() const { return m_status == StatusCode::propagation; }
    bool IsDecay() const { return m_status == StatusCode::decay; }
    bool IsInternal() const { return IsCascade() || IsPropagation(); }
    bool IsExternal() const { return !IsInternal(); }

  private:
    size_t m_idx{};
    StatusCode m_status;
    ThreeVector m_position{};
};

inline std::string ToString(EventVertex::StatusCode code) {
    using StatusCode = EventVertex::StatusCode;
    switch(code) {
    case StatusCode::propagation:
        return "propagation";
    case StatusCode::cascade_hit:
        return "cascade_hit";
    case StatusCode::primary:
        return "primary";
    case StatusCode::beam:
        return "beam";
    case StatusCode::target_split:
        return "target_split";
    case StatusCode::decay:
        return "decay";
    case StatusCode::shower:
        return "shower";
    case StatusCode::escape:
        return "escape";
    case StatusCode::capture:
        return "capture";
    case StatusCode::cascade_split:
        return "cascade_split";
    case StatusCode::extract_quark:
        return "extract_quark";
    }
    return "UNKOWN";
}

} // namespace achilles

#endif