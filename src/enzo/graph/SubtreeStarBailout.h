/***********************************************************************
/
/  STAR EVENT TIMESTAMP BAILOUT HELPER (PHASE 4A)
/
/  PURPOSE:
/    Scans active star descriptors on a deep AMR level `L` to compute:
/      1. `min_next_star_event_time`: the earliest future death / feedback
/         transition (`BirthTime + LifeTime`) among surviving passive stars.
/      2. `star_accretion_active`: whether any star on level `L` currently
/         requires immediate per-subcycle host intervention (active
/         accretion, scheduled accretion episodes, pending feedback flag,
/         or already-elapsed lifetime).
/    Allows passive star-bearing deep AMR levels `[L_crit, L_max]` to stay
/    host-free across many CFL subcycles until an actual stellar event occurs.
/
************************************************************************/

#ifndef ENZO_GRAPH_SUBTREE_STAR_BAILOUT_H_
#define ENZO_GRAPH_SUBTREE_STAR_BAILOUT_H_

#include <cstddef>
#include <cstdint>

#include "EnzoTypes.h"

namespace enzo::graph {

struct StarEventSummary {
  Coord min_next_event_time = Coord(1.0e20);
  std::int32_t accretion_active = 0;
  std::int32_t active_star_count = 0;
};

struct StarEventDescriptor {
  int level = 0;
  Coord birth_time = Coord(0.0);
  Real lifetime = Real(0.0);
  int feedback_flag = 0;
  int num_accretions = 0;
  Real delta_mass = Real(0.0);
  bool is_active = false;
  bool marked_delete = false;
};

// Pure-POD scanner over an array of star descriptors on level `target_level`.
inline StarEventSummary compute_level_star_bailout(const StarEventDescriptor *stars,
                                                   std::size_t n_stars, int target_level,
                                                   Coord current_time) noexcept {
  StarEventSummary out{};
  if (stars == nullptr || n_stars == 0) {
    return out;
  }
  for (std::size_t i = 0; i < n_stars; ++i) {
    const StarEventDescriptor &s = stars[i];
    if (s.level != target_level || s.marked_delete || !s.is_active) {
      continue;
    }
    ++out.active_star_count;
    if (s.feedback_flag != 0 || s.num_accretions > 0 || s.delta_mass > Real(0.0)) {
      out.accretion_active = 1;
      out.min_next_event_time = current_time;
      continue;
    }
    if (s.lifetime > Real(0.0)) {
      const Coord death_time = s.birth_time + static_cast<Coord>(s.lifetime);
      if (death_time <= current_time) {
        out.min_next_event_time = current_time;
      } else if (death_time < out.min_next_event_time) {
        out.min_next_event_time = death_time;
      }
    }
  }
  return out;
}

// Template overload for Enzo's `Star` linked list (avoids pulling `Star.h` into
// standalone graph modules that do not need full hierarchy headers).
template <typename StarNodeT>
inline StarEventSummary compute_level_star_bailout_from_list(const StarNodeT *head,
                                                             int target_level,
                                                             Coord current_time) noexcept {
  StarEventSummary out{};
  for (const StarNodeT *s = head; s != nullptr; s = s->NextStar) {
    if (s->GetLevelValue() != target_level) {
      continue;
    }
    const int stype = static_cast<int>(s->GetTypeValue());
    if (stype < 0) {
      continue;
    }
    ++out.active_star_count;
    if (s->GetFeedbackFlagValue() != 0 || s->GetNumAccretions() > 0 ||
        s->GetDeltaMassValue() > Real(0.0)) {
      out.accretion_active = 1;
      out.min_next_event_time = current_time;
      continue;
    }
    const Real life = s->GetLifetimeValue();
    if (life > Real(0.0)) {
      const Coord death_time = s->GetBirthTimeValue() + static_cast<Coord>(life);
      if (death_time <= current_time) {
        out.min_next_event_time = current_time;
      } else if (death_time < out.min_next_event_time) {
        out.min_next_event_time = death_time;
      }
    }
  }
  return out;
}

}  // namespace enzo::graph

#endif  // ENZO_GRAPH_SUBTREE_STAR_BAILOUT_H_
