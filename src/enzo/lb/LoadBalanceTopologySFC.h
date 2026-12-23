/***********************************************************************
/
/  TWO-TIER HYBRID PAINTER'S-HILBERT + HIERARCHICAL JONKER-VOLGENANT +
/  CRUX-LITE 1-OPT/2-OPT TOPOLOGY & TREE-AWARE SOLVER (LoadBalancing = 5)
/
/  PURPOSE:
/    Level-agnostic assignment solver combining:
/      - Stage 0: Critical-path & migration-amortized hysteresis gate
/      - Stage 1: Sparse & latency-bound level scoping around parent/subtree
/      - Stage 2: Inter-node Painter's-Partition 63-bit Hilbert SFC +
/                 hierarchical Jonker-Volgenant min-cost domain matching
/                 across Groups -> Switches -> Nodes
/      - Stage 3: Parent/Old/Subtree/NUMA-anchored LPT Knapsack enforcing
/                 MPS- and cgroup/Slurm-safe hybrid cumulative memory caps
/                 + O(N log(N/P) + E) inter/intra-node 3D ChainingMesh
/                 CRUX-lite 2-pass critical-path & communication polish.
/
/    Kept level-agnostic so PR 12's Moray ATPHR multi-level ray-flux graph
/    reuses ComputeTopologyAwareAssignment directly.
/
/    Never include this header from macros_and_parameters.h, Grid.h, or
/    global_data.h.
/
************************************************************************/

#ifndef ENZO_LB_LOAD_BALANCE_TOPOLOGY_SFC_H_
#define ENZO_LB_LOAD_BALANCE_TOPOLOGY_SFC_H_

#include <array>
#include <cstddef>
#include <cstdint>

#include "EnzoTypes.h"
#include "lb/EnzoLoadBalanceConfig.h"
#include "lb/EnzoTopology.h"

namespace enzo::lb {

struct SiblingCommEdge {
  int neighbor_grid = -1;   // Overlapping 3D sibling grid index (from ChainingMesh)
  double comm_bytes = 0.0;  // Exact subcycle ghost-overlap bytes (RK stages + ghosts + grav)
};

struct GridBalanceItem {
  std::uint64_t hkey = 0;         // 63-bit domain-normalized 3D Hilbert key
  double work_sec = 0.0;          // Predicted subcycle compute time T_comp(g) in seconds
  double mem_bytes = 0.0;         // Baryon/MHD/grav slabs + RankParticleStore/Star/AP leaf bytes
  enzo::ParticleID num_particles = 0;  // 64-bit leaf particle count owned by this grid slice
  int current_proc = 0;           // Current owner rank
  int parent_proc = -1;           // Immediate parent (l - 1) owner rank (-1 on level 0)
  int root_subtree_proc = -1;     // Coarse root/static-zoom ancestor rank
  int old_proc = -1;              // Exact max-overlap TempLevelArray[l] owner rank (-1 if new)
  double parent_comm_bytes = 0.0; // Coarse-fine boundary + reflux + projection + potential bytes
  int parent_msg_phases = 0;      // Coalesced parent-child phase count/subcycle when p != parent
  double root_cic_bytes = 0.0;    // Cross-level DepositRankParticlesToLevel bytes when p != root
  double saved_old_bytes = 0.0;   // Exact local overlap bytes V_{old_proc cap g} saved if p == old
  double full_baryon_bytes = 0.0; // Total copy/prolongation bytes when p != old_proc
  int sib_edge_begin = 0;         // CSR start offset in SiblingCommEdge array
  int sib_edge_end = 0;           // CSR end offset in SiblingCommEdge array
};

struct AssignmentTelemetry {
  bool hysteresis_kept_anchored = false;
  int active_target_ranks = 1;
  int grids_moved_vs_old_or_parent = 0;
  int pass1_moves_and_swaps = 0;
  int pass2_moves_and_swaps = 0;
  double max_rank_load_sec = 0.0;
  double mean_active_load_sec = 0.0;
  double critical_path_imbalance = 1.0;
  double total_comm_sec = 0.0;
  double max_rank_cum_mem_bytes = 0.0;
  double rank_mem_cap_bytes = 0.0;
  double max_node_cum_mem_bytes = 0.0;
  double node_mem_cap_bytes = 0.0;
  int same_rank_parents = 0;
  int same_numa_parents = 0;
  int same_node_parents = 0;
  int same_switch_parents = 0;
  int total_with_parent = 0;
  std::array<std::int64_t, enzo::topo::kNumCommTiers> tier_coalesced_msgs{};
  std::array<double, enzo::topo::kNumCommTiers> tier_comm_bytes{};
};

// Capacitated minimax 1D Painter's Partition over contiguous index intervals.
// Writes inclusive end indices `bucket_end_indices[0..n_buckets-1]` (-1 for empty prefix buckets,
// monotonically non-decreasing, ending at `n_items - 1`).
void Partition1DPainters(const double *weights, int n_items, const double *bucket_capacities,
                         int n_buckets, int *bucket_end_indices);

// Exact Jonker-Volgenant shortest-augmenting-path min-cost bipartite assignment
// (`n_rows <= n_cols`, `cost_matrix` row-major `[n_rows * n_cols]`).
void SolveMinCostAssignmentJV(const double *cost_matrix, int n_rows, int n_cols,
                              int *row_to_col_out);

// Full two-tier topology- & tree-aware assignment solver with explicit TierCommModel + telemetry.
void ComputeTopologyAwareAssignment(const GridBalanceItem *items, int num_grids,
                                    const SiblingCommEdge *sib_edges, int num_sib_edges,
                                    int sibling_exchange_phases_per_subcycle,
                                    const enzo::topo::TopologyInfo &topo,
                                    const enzo::topo::TierCommModel &comm_model,
                                    const double *base_rank_mem_bytes,
                                    const double *base_node_mem_bytes,
                                    const double *rank_straggler_debt_sec,
                                    int expected_subcycles_per_rebuild,
                                    const LoadBalanceConfig &cfg, int *out_proc,
                                    AssignmentTelemetry *telemetry_out = nullptr);

// Convenience overload selecting analytical vs. calibrated GlobalTierCommModel() from `cfg`.
void ComputeTopologyAwareAssignment(const GridBalanceItem *items, int num_grids,
                                    const SiblingCommEdge *sib_edges, int num_sib_edges,
                                    int sibling_exchange_phases_per_subcycle,
                                    const enzo::topo::TopologyInfo &topo,
                                    const double *base_rank_mem_bytes,
                                    const double *base_node_mem_bytes,
                                    const double *rank_straggler_debt_sec,
                                    int expected_subcycles_per_rebuild,
                                    const LoadBalanceConfig &cfg, int *out_proc);

}  // namespace enzo::lb

#endif  // ENZO_LB_LOAD_BALANCE_TOPOLOGY_SFC_H_
