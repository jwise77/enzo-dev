/***********************************************************************
/
/  OPT-IN HOST-FREE FINE-LEVEL AMR SUBTREE INTEGRATION FOR EVOLVELEVEL
/
/  PURPOSE:
/    Bridges `EvolveLevel.C` to `AdaptiveHostFreeController` and
/    `HostFreeSubtreeEngine` (Phase 3):
/      1. At root-grid cycle boundaries (`level == 0`), evaluates live
/         per-level hierarchy telemetry (`LevelArray[0..l_max]`), live
/         GPU VRAM headroom, SM count, and physics/MPI/boundary blocker
/         bitmasks to select both:
/           - `active_l_crit`: executable host-free tail `[L_crit..L_max]`
/             (active only when all gates AND zero blockers hold)
/           - `rec_l_cut`: hardware-optimal launch+VRAM cutoff ignoring
/             unsupported physics nodes (diagnostic roadmap telemetry)
/      2. At `level == active_l_crit` (when `CheckpointRestart == FALSE`
/         and `UseGpuGraphs` + `ENZO_HOST_FREE_SUBTREE_MODE != 0`),
/         builds/reuses a cached multi-level `HostFreeSubtreeEngine`
/         W-cycle graph over `[l_crit..l_max]`, executes until exact
/         `kBailoutDone` (or safely falls back to standard `EvolveLevel`
/         on any bailout: RT, Rebuild, StarEvent, Output, Numeric, or
/         BurstLimit), and syncs updated grid clocks/counters to host.
/      3. Emits `[OMP_GPU_GRAPH_HF]` profile telemetry under
/         `ENZO_OMP_PROFILE=1` reporting live `active_l_crit`,
/         `rec_l_cut`, per-level active cells / VRAM, and exact active
/         blocker names.
/
************************************************************************/

#ifndef ENZO_GRAPH_EVOLVE_LEVEL_HOST_FREE_H_
#define ENZO_GRAPH_EVOLVE_LEVEL_HOST_FREE_H_

#include <cstdint>
#include <vector>

struct TopGridData;
struct LevelHierarchyEntry;
struct HierarchyEntry;
struct SiblingGridList;
struct fluxes;
class ExternalBoundary;
#ifdef TRANSFER
class ImplicitProblemABC;
#endif

namespace enzo::graph {

// Bitmask of concrete blockers preventing full host-free GPU subtree execution.
inline constexpr std::uint32_t kHfBlockNone = 0u;
inline constexpr std::uint32_t kHfBlockMultiRankMpi = 1u << 0;
inline constexpr std::uint32_t kHfBlockSelfGravity = 1u << 1;
inline constexpr std::uint32_t kHfBlockCooling = 1u << 2;
inline constexpr std::uint32_t kHfBlockParticles = 1u << 3;
inline constexpr std::uint32_t kHfBlockStars = 1u << 4;
inline constexpr std::uint32_t kHfBlockRT = 1u << 5;
inline constexpr std::uint32_t kHfBlockNonPpmHydro = 1u << 6;
inline constexpr std::uint32_t kHfBlockBoundarySync = 1u << 7;
inline constexpr std::uint32_t kHfBlockBackend = 1u << 8;

enum class HfLeafBurstOutcome : int {
  kNotEligible = 0,
  kCompleted = 1,
  kBailoutContinueHost = 2,
  kStarMidStepHandled = 3,
  kNonLeafPreStepDone = 4,
  kWCycleSubtreeStepDone = 5,
};

inline constexpr int kHfSummaryMaxDepth = 32;

struct HostFreeEvalSummary {
  bool evaluated = false;
  int mode = 0;
  int l_max = 0;
  int active_l_crit = -1;
  int rec_l_cut = -1;
  std::uint32_t global_blockers = kHfBlockNone;
  std::uint64_t eval_count = 0;
  std::uint64_t epochs_built = 0;
  std::uint64_t epoch_rebuilds = 0;
  std::uint64_t subflux_patches = 0;
  std::uint64_t ep_reb_rsn[8] = {};
  std::uint64_t subtrees_completed = 0;
  std::uint64_t subtrees_bailed = 0;
  std::uint64_t subcycles_gpu = 0;
  std::uint64_t subcycles_total_all = 0;
  std::uint64_t subcycles_gpu_lvl[kHfSummaryMaxDepth] = {};
  std::uint64_t subcycles_host_lvl[kHfSummaryMaxDepth] = {};
  std::uint64_t leaf_burst_launches = 0;
  std::uint64_t wcycle_launches = 0;
  std::uint64_t wcycle_subcycles_gpu = 0;
  std::uint64_t leaf_rt_bailouts = 0;
  std::uint64_t leaf_star_bailouts = 0;
  std::uint64_t leaf_rej[12] = {};
  std::uint64_t leaf_rej_lvl[kHfSummaryMaxDepth][12] = {};
  std::uint32_t star_rej_mask = 0u;
  std::uint32_t pdf_rej_mask = 0u;
  std::uint32_t last_bailout_mask = 0u;
};

// Re-evaluates `AdaptiveHostFreeController` at `level == 0` using live `LevelArray`
// telemetry, VRAM headroom, SM count, and physics/boundary blocker checks.
void evaluate_host_free_subtree_controller(LevelHierarchyEntry *LevelArray[],
                                           const TopGridData *MetaData) noexcept;

// Attempts to execute the contiguous AMR tail `[level..l_max]` host-free on GPU
// via `HostFreeSubtreeEngine`. Returns true ONLY when the entire parent window
// `dtLevelAbove` completed cleanly with `kBailoutDone` (and zero other bailout
// bits) and host clocks/counters were synchronized; returns false for seamless
// fallback to standard host `EvolveLevel` execution.
bool try_evolve_level_host_free(TopGridData *MetaData, LevelHierarchyEntry *LevelArray[], int level,
                                Real dtLevelAbove);

// Attempts to execute full-physics host-free subcycle(s) on `level` (single-rank) inside
// a single device-driven Tier A CUDA WHILE command graph (`SharedHfGraph`), reusing
// already-warmed per-level VRAM descriptor caches for CFL, PDF, MG, Gravity, SAB,
// PPM, Particles, RateCool, StarFilter, Comoving, SBC, and (for leaf levels) FluxAdd.
// - On leaf levels (`LevelArray[level + 1] == nullptr`): runs a multi-subcycle burst
//   until `kCompleted`, `kBailoutContinueHost` (RT/numeric), or `kStarMidStepHandled`.
// - On non-leaf levels (`LevelArray[level + 1] != nullptr`): populates
//   `SubgridFluxesEstimate` via `CreateFluxes`, executes one full pre-recursion step
//   on GPU, and returns `kNonLeafPreStepDone` so `EvolveLevel` jumps straight to Step 6.
HfLeafBurstOutcome try_evolve_level_full_physics_host_free(
    TopGridData *MetaData, LevelHierarchyEntry *LevelArray[], HierarchyEntry *Grids[],
    const std::vector<int> &hydro_order, int NumberOfGrids, int NumberOfSubgrids[],
    fluxes **SubgridFluxesEstimate[], SiblingGridList SiblingList[], int level, Real dtLevelAbove,
    ExternalBoundary *Exterior, Real *dtThisLevelSoFar, Real *dtThisLevel, int &cycle_io,
    int &output_now_io, bool post_rt_step = false);

// Attempts to execute an entire multi-level AMR W-cycle `[level..l_max]` inside ONE
// device-driven Tier A CUDA WHILE graph (`SharedHfWCycleGraph`), running on-device Step-2
// SBC, full physics steps across all levels, on-device UFG Flux + Proj, and FluxAdd with
// zero host `CreateFluxes`/`CreateSUBlingList`/`UpdateFromFinerGrids`/`FinalizeFluxes` or
// intermediate stream syncs. Returns `kCompleted` when `level` finishes `dtLevelAbove`,
// `kWCycleSubtreeStepDone` when >=1 top-level W-cycle finished (caller checks Rebuild/Output),
// or `kNotEligible` for seamless fallback to single-level HF / standard `EvolveLevel`.
HfLeafBurstOutcome try_evolve_subtree_full_physics_host_free(
    TopGridData *MetaData, LevelHierarchyEntry *LevelArray[], HierarchyEntry *Grids[],
    const std::vector<int> &hydro_order, int NumberOfGrids, int level, Real dtLevelAbove,
    Real *dtThisLevelSoFar, Real *dtThisLevel, int &cycle_io);

// High-level `EvolveLevel.C` entry facade combining W-cycle subtree dispatch,
// single-level full-physics burst/pre-step dispatch, and post-W-cycle
// `RebuildHierarchy` / `OutputFromEvolveLevel` handling.
HfLeafBurstOutcome try_evolve_level_host_free_entry(
    TopGridData *MetaData, LevelHierarchyEntry *LevelArray[], HierarchyEntry *Grids[],
    const std::vector<int> &hydro_order, int NumberOfGrids, int NumberOfSubgrids[],
    fluxes **SubgridFluxesEstimate[], SiblingGridList SiblingList[], int level, Real dtLevelAbove,
    ExternalBoundary *Exterior, Real *dtThisLevelSoFar, Real *dtThisLevel, int &cycle_io,
    int &output_now_io
#ifdef TRANSFER
    ,
    ImplicitProblemABC *ImplicitSolver = nullptr
#endif
);

// Tracks total executed host subcycles across all levels for `[OMP_GPU_GRAPH_HF]` reporting.
void record_host_subcycle_executed(int level) noexcept;

// Lock-free query indicating whether `level` is currently eligible for full-physics host-free
// execution (used by RebuildHierarchy to keep fine-level GPU slabs resident across child rebuilds).
bool is_level_host_free_eligible(int level) noexcept;

// Releases the cached host-free subtree engine epoch & GPU workspaces.
void invalidate_host_free_subtree_cache() noexcept;

// Returns diagnostic summary counters for testing and profiling.
HostFreeEvalSummary get_host_free_eval_summary() noexcept;

}  // namespace enzo::graph

#endif  // ENZO_GRAPH_EVOLVE_LEVEL_HOST_FREE_H_
