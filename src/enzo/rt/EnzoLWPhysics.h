/***********************************************************************
/
/  SHARED LYMAN-WERNER (H2 / H2II) OPTICALLY-THIN PHYSICS & STEP GATING
/
/  PURPOSE:
/    Centralizes Lyman-Werner near-source dilution-radius conversion
/    (sourced from phys_constants.h) and single-source optically-thin
/    LW substep retention / RestartPhotons post-step gating predicates
/    shared between EvolvePhotons.C and RestartPhotons.C.
/
************************************************************************/

#ifndef ENZO_RT_LW_PHYSICS_H_
#define ENZO_RT_LW_PHYSICS_H_

#include "macros_and_parameters.h"
#include "phys_constants.h"

namespace enzo::rt {

inline double lw_dilution_radius_code(double length_units_cgs) noexcept {
  return one_au_in_pc * pc_cm / length_units_cgs;
}

constexpr bool is_evolve_photons_lw_level(int lvl) noexcept {
  return lvl >= 0 && lvl < MAX_DEPTH_OF_HIERARCHY - 1;
}

constexpr bool can_retain_optically_thin_lw(int optically_thin_h2, int problem_type,
                                            int enabled_active_particles, bool needs_h2ii_field,
                                            bool needs_hm_field) noexcept {
  return (optically_thin_h2 == TRUE && problem_type != 50 && enabled_active_particles == 0 &&
          !needs_h2ii_field && !needs_hm_field);
}

constexpr bool should_eval_optically_thin_lw_substep(int optically_thin_h2,
                                                     bool retain_lw_step) noexcept {
  return (optically_thin_h2 != FALSE) && !retain_lw_step;
}

namespace detail {
inline bool &evolve_photons_lw_completed_all_levels_flag() noexcept {
  static bool flag = false;
  return flag;
}
}  // namespace detail

inline void reset_evolve_photons_lw_step_state() noexcept {
  detail::evolve_photons_lw_completed_all_levels_flag() = false;
}

inline void notify_evolve_photons_lw_completed(bool lw_populated_this_call, int problem_type,
                                               bool has_max_depth_grids) noexcept {
  detail::evolve_photons_lw_completed_all_levels_flag() =
      (lw_populated_this_call && problem_type != 50 && !has_max_depth_grids);
}

// Returns true when RestartPhotons must run the optically thin LW fallback.
// Skips the fallback only if EvolvePhotons already populated all levels at
// `saved_photon_time` within 4 * coord_epsilon code-time tolerance.
inline bool should_run_restart_optically_thin_lw_fallback(int optically_thin_h2, FLOAT photon_time,
                                                          FLOAT saved_photon_time) noexcept {
  if (!optically_thin_h2) {
    return false;
  }
  const bool reached_saved_time =
      (enzo::abs(photon_time - saved_photon_time) <= static_cast<FLOAT>(4.0) * enzo::coord_epsilon);
  return !(detail::evolve_photons_lw_completed_all_levels_flag() && reached_saved_time);
}

}  // namespace enzo::rt

#endif  // ENZO_RT_LW_PHYSICS_H_
