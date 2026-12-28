/***********************************************************************
/
/  DEVICE-RESIDENT MULTI-LEVEL AMR SUBTREE CONTROL BLOCK (~8 KiB POD)
/
/  PURPOSE:
/    Shared pure-POD control state updated on GPU across single-level
/    subcycle graphs (Phase 2) and multi-level stackless Berger-Colella
/    AMR subtree graphs over any runtime-selected contiguous tail
/    `[L_crit(t), L_max]` up to `kMaxGraphHierarchyDepth = 64` (Phase 3).
/
************************************************************************/

#ifndef ENZO_GRAPH_DEVICE_SUBTREE_STATE_H_
#define ENZO_GRAPH_DEVICE_SUBTREE_STATE_H_

#include "CosmologyDevice.h"
#include "EnzoTarget.h"
#include "EnzoTypes.h"
#include "ppm/PpmStageHelpers.h"

namespace enzo::graph {

inline constexpr int kMaxGraphHierarchyDepth = 64;

// Strict bitmask of host bailout conditions checked on GPU every subcycle.
inline constexpr std::uint32_t kBailoutNone = 0u;
inline constexpr std::uint32_t kBailoutDone = 1u << 0;
inline constexpr std::uint32_t kBailoutRT = 1u << 1;
inline constexpr std::uint32_t kBailoutRebuild = 1u << 2;
inline constexpr std::uint32_t kBailoutStarEvent = 1u << 3;
inline constexpr std::uint32_t kBailoutOutput = 1u << 4;
inline constexpr std::uint32_t kBailoutNumeric = 1u << 5;
inline constexpr std::uint32_t kBailoutBurstLimit = 1u << 6;

// Stackless Berger-Colella W-cycle finite-state machine phases.
inline constexpr std::int32_t kPhaseStepDown = 0;
inline constexpr std::int32_t kPhaseStepUp = 1;

// Per-grid lightweight descriptor for device CFL, CopyOld, Comoving, and Accel nodes.
struct LevelGridDeviceDesc {
  Real *baryon_slab = nullptr;
  Real *old_baryon_slab = nullptr;
  const Real *pot_slab = nullptr;
  Real *accel_slab = nullptr;
  std::size_t baryon_stride = 0;
  std::size_t old_baryon_stride = 0;
  std::size_t accel_stride = 0;
  int dims[MAX_DIMENSION] = {1, 1, 1};
  int start[MAX_DIMENSION] = {0, 0, 0};
  int end[MAX_DIMENSION] = {0, 0, 0};
  int pot_dims[MAX_DIMENSION] = {1, 1, 1};
  int pot_offset[MAX_DIMENSION] = {0, 0, 0};
  int rank = 3;
  int nfields = 0;
  Real dx[MAX_DIMENSION] = {Real(1.0), Real(1.0), Real(1.0)};
  enzo::eos::FieldIndexBundle fb{};
  enzo::eos::EOSParams eos_p{};
};

// Conservative 3D fine-to-coarse restriction overlap box (UFG_Proj).
struct UfgRestrictOverlapDesc {
  const Real *fine_baryon = nullptr;
  Real *coarse_baryon = nullptr;
  std::size_t fine_stride = 0;
  std::size_t coarse_stride = 0;
  int fine_dims[MAX_DIMENSION] = {1, 1, 1};
  int coarse_dims[MAX_DIMENSION] = {1, 1, 1};
  int coarse_start[MAX_DIMENSION] = {0, 0, 0};
  int coarse_len[MAX_DIMENSION] = {0, 0, 0};
  int fine_start[MAX_DIMENSION] = {0, 0, 0};
  int refine[MAX_DIMENSION] = {2, 2, 2};
  int nfields = 0;
  int dens_idx = 0;
  int te_idx = 1;
  int ge_idx = -1;
  int vel_idx[MAX_DIMENSION] = {2, 3, 4};
  int dual_energy = 0;
};

struct DeviceSubtreeState {
  // Active runtime level window `[l_crit, l_max]` (generalized, never hardcoded).
  std::int32_t l_crit = 1;
  std::int32_t l_max = 1;
  std::int32_t cur_level = 1;
  std::int32_t phase = kPhaseStepDown;

  std::int32_t subcycle_counter = 0;
  std::int32_t burst_ticks_done = 0;
  std::int32_t max_burst_ticks = 32;
  std::uint32_t bailout_mask = kBailoutNone;
  std::int32_t bailout_level = -1;

  std::int32_t ppm_err = 0;
  std::int32_t mg_unconverged = 0;
  std::int32_t rt_enabled = 0;
  std::int32_t active_step_level = -1;
  std::int32_t active_ufg_level = -1;

  Real courant_safety = Real(0.4);
  Real gamma = Real(5.0 / 3.0);
  int dual_energy = 0;
  int hydro_method = 0;

  Coord photon_time = Coord(1.0e20);
  Coord next_output_time = Coord(1.0e20);
  Coord stop_time = Coord(1.0e20);

  // Per-level clocks, cosmology factors, and subcycle counters.
  Coord time[kMaxGraphHierarchyDepth] = {};
  Coord old_time[kMaxGraphHierarchyDepth] = {};
  Coord dt[kMaxGraphHierarchyDepth] = {};
  Coord dt_so_far[kMaxGraphHierarchyDepth] = {};
  Coord dt_parent[kMaxGraphHierarchyDepth] = {};

  Coord a_cur[kMaxGraphHierarchyDepth] = {};
  Coord dadt_cur[kMaxGraphHierarchyDepth] = {};
  Coord a_half[kMaxGraphHierarchyDepth] = {};
  Coord dadt_half[kMaxGraphHierarchyDepth] = {};

  Real interp_coef_baryon[kMaxGraphHierarchyDepth] = {};
  Real interp_coef_accel[kMaxGraphHierarchyDepth] = {};
  Real rhs_scale_a_inv[kMaxGraphHierarchyDepth] = {};
  Real dt_min_scratch[kMaxGraphHierarchyDepth] = {};

  // Phase 4A: earliest star death/feedback event timestamp per level.
  Coord min_next_star_event_time[kMaxGraphHierarchyDepth] = {};

  std::int32_t level_cycle_count[kMaxGraphHierarchyDepth] = {};
  std::int32_t steps_since_rebuild[kMaxGraphHierarchyDepth] = {};
  std::int32_t rebuild_cycle_skip[kMaxGraphHierarchyDepth] = {};
  std::int32_t ppm_ixyz[kMaxGraphHierarchyDepth] = {};
  std::int32_t grid_count[kMaxGraphHierarchyDepth] = {};
  std::int32_t has_finer[kMaxGraphHierarchyDepth] = {};
  std::int32_t star_candidate_flag[kMaxGraphHierarchyDepth] = {};
  std::int32_t star_accretion_active[kMaxGraphHierarchyDepth] = {};

  // Per-level PPM dynamic control blocks written directly by DeviceClockUpdate!
  enzo::ppm::PpmStepControl ppm_ctrl[kMaxGraphHierarchyDepth] = {};
};

inline void init_subtree_state(DeviceSubtreeState &st, std::int32_t l_crit, std::int32_t l_max,
                               Coord t0, Coord dt_parent, Real courant = Real(0.4),
                               Real gamma = Real(5.0 / 3.0), int dual_energy = 1) noexcept {
  st = DeviceSubtreeState{};
  st.l_crit = l_crit;
  st.l_max = l_max;
  st.cur_level = l_crit;
  st.phase = kPhaseStepDown;
  st.courant_safety = courant;
  st.gamma = gamma;
  st.dual_energy = dual_energy;
  for (int l = 0; l < kMaxGraphHierarchyDepth; ++l) {
    st.time[l] = t0;
    st.old_time[l] = t0;
    st.a_cur[l] = Coord(1.0);
    st.a_half[l] = Coord(1.0);
    st.min_next_star_event_time[l] = Coord(1.0e20);
  }
  if (l_crit >= 0 && l_crit < kMaxGraphHierarchyDepth) {
    st.dt_parent[l_crit] = dt_parent;
  }
}

}  // namespace enzo::graph

#endif  // ENZO_GRAPH_DEVICE_SUBTREE_STATE_H_
