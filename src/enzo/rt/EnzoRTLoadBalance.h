/***********************************************************************
/
/  TWO-TIER ADAPTIVE THIN-PROXY & HOT-PATCH REPLICATION (ATPHR) PLANNER
/  FOR SPARSE-DOMAIN MORAY RADIATIVE TRANSFER
/
/  PURPOSE:
/    1. Stage 0: Seconds-calibrated multi-substep critical-path hysteresis
/       gate comparing K_sub * T_home against K_sub * (T_ATPHR + tau_T2) +
/       tau_T1 (automatically decaying to zero-move Model B on fast steps
/       and uniform late-reionization boxes).
/    2. Stage 1: Tier-1 primary subtree assignment reusing PR 11's level-
/       agnostic enzo::lb::ComputeTopologyAwareAssignment over the multi-level
/       RT Ray-Flux Graph to balance min(T_trans(g), eta_rep * W_target) +
/       T_coupled(g) across H II bubble subtrees.
/    3. Stage 2: Tier-2 near-field super-grid replication (R_g <= 48,
/       sum_{R_g > 1} (R_g - 1) < P / eta_rep = 1.33 P guaranteed) placing
/       replicas onto same-node NVLink GPUs / shared-memory CPU node_comm()
/       ranks first and aligning contiguous 48-cone HEALPix sky wedges.
/    4. Mid-loop breakout re-tiering guard when K_rem >= 3 substeps remain.
/
/    Never include this header from macros_and_parameters.h, Grid.h, or
/    global_data.h.
/
************************************************************************/

#ifndef ENZO_RT_LOAD_BALANCE_H_
#define ENZO_RT_LOAD_BALANCE_H_

#include <array>
#include <cstddef>
#include <cstdint>
#include <vector>

#include "EnzoTypes.h"
#include "lb/EnzoTopology.h"
#include "rt/EnzoRTCostModel.h"

namespace enzo::rt {

inline constexpr int kMaxTier2Replicas = 48;
inline constexpr double kDefaultReplicaThresholdEta = 0.75;
inline constexpr double kDefaultMinHysteresisBenefitSec = 2.0e-3;

struct RTLoadBalanceConfig {
  int mode = 1;               // 0 = Model B (off), 1 = Two-Tier ATPHR, 2 = Tier-1 only (R_g=1)
  int max_replicas = 0;       // 0 = auto min(P, 48)
  int cost_model = 1;         // 0 = deterministic structural, 1 = online RLS/Kalman
  int expected_substeps = 1;  // K_sub >= 1
  double hysteresis = 0.10;   // Relative savings threshold (<= 0 forces active test placement)
  double min_benefit_sec = kDefaultMinHysteresisBenefitSec;
  double observed_overlay_overhead_sec = 0.0;
  double replica_threshold_eta = kDefaultReplicaThresholdEta;
  bool node_shared_memory_available = false;  // Set true only after runtime SHM verification.
};

struct RTGridPlanInput {
  RTGridGeomPOD geom{};
  std::uint64_t hkey = 0;
  int home_proc = 0;
  int parent_flat_id = -1;
  double t_transport_sec = 0.0;
  double t_coupled_sec = 0.0;
  double tier1_setup_bytes = 0.0;
  double tier1_return_bytes = 0.0;
  double tier1_mem_bytes = 0.0;
  double tier2_absorber_bytes = 0.0;
  double tier2_reduce_bytes = 0.0;
  double tier2_mem_bytes = 0.0;
};

struct RTRayFluxEdge {
  int u_flat_id = -1;
  int v_flat_id = -1;
  double ray_comm_bytes = 0.0;
};

struct RTReplicaGroupPlan {
  int grid_flat_id = -1;
  int num_replicas = 1;
  std::vector<int> replica_ranks;  // replica_ranks[0] == primary_proc[grid_flat_id]
  std::array<std::uint8_t, 48> cone_to_replica{};
  std::array<std::uint8_t, 48> subcone_to_replica{};
};

struct RTLoadBalancePlan {
  bool active = false;
  bool hysteresis_gated_off = false;
  bool has_tier1_moves = false;
  bool has_tier2_replicas = false;

  std::vector<int> primary_proc;         // [num_grids], defaults to home_proc[g]
  std::vector<int> replica_group_index;  // [num_grids], -1 when R_g == 1
  std::vector<RTReplicaGroupPlan> replica_groups;

  int active_rt_grids = 0;
  int tier1_moved_grids = 0;
  int tier2_replicated_grids = 0;
  int total_secondary_replicas = 0;

  double t_home_per_step_sec = 0.0;
  double t_plan_compute_per_step_sec = 0.0;
  double t_tier1_comm_total_sec = 0.0;
  double t_tier2_comm_per_step_sec = 0.0;
  double critical_path_imbalance = 1.0;
};

// Computes the full Two-Tier ATPHR assignment & replication plan across an arbitrary hardware
// topology (pure & deterministic given inputs; directly exercisable on synthetic 64+ GPU clusters).
void ComputeATPHRLoadBalancePlan(const RTGridPlanInput *grids, int num_grids,
                                 const RTRayFluxEdge *edges, int num_edges,
                                 const enzo::topo::TopologyInfo &topo,
                                 const enzo::topo::TierCommModel &comm_model,
                                 const double *base_rank_mem_bytes,
                                 const double *base_node_mem_bytes, const RTLoadBalanceConfig &cfg,
                                 RTLoadBalancePlan &out_plan);

// Mid-loop I-front breakout re-tiering predicate: triggers when >= 3 substeps remain in the current
// EvolvePhotons call and observed rank RT wall-clock imbalance exceeds 1 + 2 * max(0.05, hyst).
bool ShouldTriggerBreakoutRetier(const double *rank_rt_step_sec, int num_ranks,
                                 int remaining_substeps, double hysteresis) noexcept;

}  // namespace enzo::rt

#endif  // ENZO_RT_LOAD_BALANCE_H_
