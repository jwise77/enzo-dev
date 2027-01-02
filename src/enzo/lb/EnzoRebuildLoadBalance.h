/***********************************************************************
/
/  REBUILD HIERARCHY & STARTUP/RESTART TOPOLOGY LOAD BALANCING ORCHESTRATOR
/  (LoadBalancing = 5)
/
/  PURPOSE:
/    Header-firewalled orchestrator for LoadBalancing = 5 inside
/    RebuildHierarchy and InitialLoadBalanceHierarchy:
/      1. Custom commutative 2-tier MPI_Op reduction (SubgridDynamicReducePOD)
/         resolving multi-rank partial old-grid overlaps cleanly.
/      2. Work- & VRAM-driven proxy bisection of oversized empty subgrid
/         shells before AllocateBaryonSlab / prolongation.
/      3. Single-ChainingMesh sibling graph extraction, centered 2-scale
/         Kalman & contended communication parameter updates, straggler debt
/         tracking, and pre-placement vs. post-copy migration dispatch.
/      4. Pure testable 63-bit Hilbert + topology-mapped recursive zoom-in
/         subtree splitter for InitialLoadBalanceHierarchy.
/
/    Never include this header from macros_and_parameters.h, Grid.h, or
/    global_data.h.
/
************************************************************************/

#ifndef ENZO_LB_REBUILD_LOAD_BALANCE_H_
#define ENZO_LB_REBUILD_LOAD_BALANCE_H_

#include <cstddef>
#include <cstdint>
#include <vector>

#include "EnzoTypes.h"
#include "lb/EnzoLoadBalanceConfig.h"
#include "lb/EnzoTopology.h"

class grid;
struct ChainingMeshStructure;
struct HierarchyEntry;
struct LevelHierarchyEntry;
struct TopGridData;

namespace enzo::particles {
struct SubgridClassifyState;
}  // namespace enzo::particles

namespace enzo::lb {

// Commutative per-subgrid dynamic metadata reduced 2-tier onto ROOT_PROCESSOR.
struct SubgridDynamicReducePOD {
  std::int64_t leaf_particles = 0;
  std::int64_t cic_particles = 0;
  std::int64_t leaf_stars = 0;
  std::int64_t leaf_aps = 0;
  double max_rank_overlap_cells = 0.0;
  int best_old_proc = -1;
  int pad_i32 = 0;
  double total_old_overlap_cells = 0.0;
  double sum_vol_eta = 0.0;
  double sum_vol_inv_var = 0.0;
};

// Pure associative & commutative combiner exposed for deterministic unit testing.
SubgridDynamicReducePOD ReduceSubgridDynamicPair(const SubgridDynamicReducePOD &a,
                                                 const SubgridDynamicReducePOD &b) noexcept;

// Executes 2-tier (node_comm -> node_leader_comm -> ROOT_PROCESSOR) reduction of `count`
// SubgridDynamicReducePOD entries (or MPI_Allreduce when `all_ranks == true`).
void ReduceSubgridDynamicMetadata(const SubgridDynamicReducePOD *local_in,
                                  SubgridDynamicReducePOD *out_buf, int count, bool all_ranks);

// Per-RebuildHierarchy coarse memory cache avoiding repeated O(N_coarse_grids)
// linked-list traversals and duplicate MPI_Allgathers across BisectOversizedProxySubgrids
// and SolveTopologyLoadBalanceLevel on levels 0..base_level-1 (which never mutate during
// a fine-level rebuild).
struct CoarseMemoryCache {
  int base_level = -1;
  bool base_valid = false;
  double base_my_mem = 0.0;
  int last_parent_level = -1;
  std::vector<double> rank_mem;
  std::vector<double> node_mem;
  // Reusable local leaf-star/AP counts and global [leaf, cic, leaf_star, leaf_ap] counts from
  // BisectOversizedProxySubgrids (when 0 splits occur) so SolveTopologyLoadBalanceLevel skips
  // both a redundant CountLocalActiveRecordsInBoxes scan and 4 of 7 MPI_Reduce fields.
  int cached_active_fine_level = -1;
  int cached_active_num_subgrids = 0;
  std::vector<std::int64_t> cached_local_stars;
  std::vector<std::int64_t> cached_local_aps;
  std::vector<std::int64_t> cached_global_counts;
};

// Work- & VRAM-driven proxy bisection of oversized empty subgrid shells on LevelArray[fine_level]
// before field allocation or prolongation. Re-runs ClassifySubgridParticles if any empty
// proxy shell is bisected, returning the number of proxy bisections performed.
int BisectOversizedProxySubgrids(LevelHierarchyEntry *LevelArray[], const TopGridData *MetaData,
                                 int parent_level, int static_flush_min_level,
                                 bool need_subgrid_rebin,
                                 enzo::particles::SubgridClassifyState &classify_state,
                                 CoarseMemoryCache *mem_cache = nullptr);

// Collective once-per-run broadcast of LB=5 / GPU load-balancing environment knobs from
// ROOT_PROCESSOR so all MPI ranks use identical values on replicated ownership decisions.
void InitGpuLbEnvKnobsCollective() noexcept;

// Active-cell threshold below which small deep AMR levels consolidate onto a single GPU.
std::int64_t GpuConsolidateCellThreshold() noexcept;

// Whether LB=5 selectively pulls parent-level sibling islands of a GPU-consolidated deep level
// onto that consolidated owner rank (enabling 100% parent co-location and Host-Free W-cycles).
bool GpuPullDeepParentsEnabled() noexcept;

// Whether small deep GPU levels force a single owner rank (ENZO_LB5_GPU_SINGLE_OWNER_DEEP).
bool GpuSingleOwnerDeepEnabled() noexcept;

// Optional override fraction for deep-parent pulling (ENZO_LB5_GPU_PULL_MAX_FRAC; <= 0 = auto).
double GpuPullMaxFracOverride() noexcept;

// Whether discrete GPUs retain LB=5 transit hold across intermediate rebuild levels
// (ENZO_LB5_GPU_TRANSIT_HOLD; default false on discrete GPUs).
bool GpuTransitHoldEnabled() noexcept;

// Parent-cut RT communication penalty bytes per face cell (ENZO_LB5_RT_PARENT_CUT_BYTES).
double RtParentCutBytesPerFaceCell() noexcept;

// Coarse work share reserved for deep-core brick in InitialLoadBalanceHierarchy
// (ENZO_LB_DEEP_COARSE_SHARE; <= 0 = default).
double DeepCoarseShareOverride() noexcept;

// Grid box metadata for periodic sibling-overlap connected-component snapping on GPU fine levels.
struct SiblingIslandGrid {
  double le[3] = {0.0, 0.0, 0.0};
  double re[3] = {0.0, 0.0, 0.0};
  double pad[3] = {0.0, 0.0, 0.0};
  std::int64_t act = 0;
  int proc = 0;
};

// Snaps small (`comp_act <= max_comp_frac * tot_act`) rank-straddling periodic sibling-overlap
// connected components onto their least-loaded participating rank to eliminate tiny cross-rank
// gravity/sibling seams without overloading heavy ranks. Returns total reassigned grids.
int SnapSmallCutSiblingIslands(std::vector<SiblingIslandGrid> &grids, int num_ranks,
                               const double dom_le[3], const double dom_re[3], double max_comp_frac,
                               int *out_islands = nullptr);

// Minimum fine level eligible for GPU sibling-island snapping (ENZO_LB5_GPU_SIB_ISLAND_MIN_LVL).
int GpuSibIslandMinLevel() noexcept;

// Computes LoadBalancing = 5 processor assignment & inherited stiffness (eta, P) for
// SubgridHierarchyPointer[0..num_subgrids-1] on `fine_level = parent_level + 1` using the
// already-built `chaining_mesh` and `TempLevelArray[fine_level]`.
// If `apply_pre_placement == true`, assigns `SetProcessorNumber(out_proc[sg])` on empty proxy
// shells immediately and bumps `invalidate_level_neighborhood_plans(fine_level)` symmetrically
// when any grid moved relative to its parent/old rank.
int SolveTopologyLoadBalanceLevel(LevelHierarchyEntry *LevelArray[],
                                  LevelHierarchyEntry *OldFineLevel, const TopGridData *MetaData,
                                  HierarchyEntry *const SubgridHierarchyPointer[], int num_subgrids,
                                  int parent_level, ChainingMeshStructure &chaining_mesh,
                                  const enzo::particles::SubgridClassifyState &classify_state,
                                  bool apply_pre_placement, std::vector<int> &out_proc,
                                  bool &out_any_grid_moved, CoarseMemoryCache *mem_cache = nullptr,
                                  LevelHierarchyEntry *OldChildLevel = nullptr);

// Post-copy fallback migration (used when LoadBalancingPrePlaceRebuild == 0, MHD-CT, or
// RandomForcing) transferring populated grids to `target_procs[0..num_subgrids-1]`.
int MigratePostCopyLoadBalancedSubgrids(HierarchyEntry *SubgridHierarchyPointer[], int num_subgrids,
                                        const int *target_procs, int move_particles,
                                        int fine_level);

// Pure testable metadata & solver for InitialLoadBalanceHierarchy.
struct InitialHierarchyGridMeta {
  int raw_task = 0;
  int rank = 3;
  int dims[3] = {1, 1, 1};
  enzo::Coord left_edge[3] = {static_cast<enzo::Coord>(0), static_cast<enzo::Coord>(0),
                              static_cast<enzo::Coord>(0)};
  enzo::Coord right_edge[3] = {static_cast<enzo::Coord>(1), static_cast<enzo::Coord>(1),
                               static_cast<enzo::Coord>(1)};
  double mem_bytes = 1024.0;
  int next_sib = 0;
  int first_child = 0;
  bool has_bounds = false;
  bool present = false;
};

struct InitialHierarchyAssignmentStats {
  int num_present_grids = 0;
  int num_root_grids = 0;
  int parent_child_cuts = 0;
  int parent_child_edges = 0;
  double total_mem_bytes = 0.0;
  double old_imbalance = 1.0;
  double new_imbalance = 1.0;
  double min_rank_mem_bytes = 0.0;
  double max_rank_mem_bytes = 0.0;
  int min_rank_l0 = 0;
  int max_rank_l0 = 0;
};

// `grids_1based` has size `max_gid + 1` (valid GridIDs in `1..max_gid`).
// Writes 0-indexed output `out_proc_0based` of length `max_gid` (`out_proc_0based[gid - 1]`).
// Returns true if a non-trivial redistribution was produced.
bool ComputeInitialHierarchyAssignment(const std::vector<InitialHierarchyGridMeta> &grids_1based,
                                       int max_gid, int max_raw_task, int load_balancing_mode,
                                       int initial_lb_env_mode, bool reset_load_balancing,
                                       const enzo::topo::TopologyInfo &topo,
                                       const enzo::Coord domain_left[3],
                                       const enzo::Coord domain_right[3],
                                       std::vector<int> &out_proc_0based,
                                       InitialHierarchyAssignmentStats *stats_out = nullptr);

}  // namespace enzo::lb

#endif  // ENZO_LB_REBUILD_LOAD_BALANCE_H_
