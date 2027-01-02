/***********************************************************************
/
/  CACHED PER-LEVEL GPU COMMAND GRAPH EXECUTOR FOR 3D MULTIGRID GRAVITY
/
/  PURPOSE:
/    Caches instantiated GPU command graphs (`GraphExecHandle`) and
/    persistent multigrid pyramid workspaces keyed by exact patch/shell
/    topology so repeated Poisson/Schwarz gravity solves on unchanged
/    AMR levels replay ALL Schwarz iterations + fused RHS scaling +
/    sibling potential boundary shell exchanges in a single GPU graph
/    submission with only a tiny dynamic RHS scaling upload.
/
************************************************************************/

#ifndef ENZO_GRAPH_GRAVITY_LEVEL_GRAPH_CACHE_H_
#define ENZO_GRAPH_GRAVITY_LEVEL_GRAPH_CACHE_H_

#include <cstddef>
#include <cstdint>

#include "PotentialBatchTypes.h"

namespace enzo::grav {
struct MGPersistentCtrl;
struct MGDevicePatchDesc;
struct MGWorkTile;
struct MgMultiRankTrackBind;
struct PotShellTile;
}  // namespace enzo::grav

namespace enzo::graph {

struct MgGraphBatchRequest {
  int num_patches = 0;
  Real *const *d_rhs_in = nullptr;
  Real *const *d_sol_in = nullptr;
  const int (*top_dims)[MAX_DIMENSION] = nullptr;
  const Real *tol_in = nullptr;
  int max_iter = 0;
  int num_pot_iters = 1;
  const enzo::grav::MGRhsScaleDesc *h_rhs_scales = nullptr;
  const enzo::grav::PotDestDesc *h_pot_dests = nullptr;
  int num_pot_dests = 0;
  const enzo::grav::PotOverlapDesc *h_pot_overlaps = nullptr;
  int num_pot_overlaps = 0;
  int max_pot_shell = 0;
  const std::uint8_t *h_patch_has_overlap = nullptr;
  bool skip_final_shell_copy = false;
  int level = -1;
  std::uint64_t level_epoch = 0;
  std::uint64_t rebind_gen = 0;
};

static constexpr int kMgGraphStatLevels = 20;

struct MgGraphCacheStats {
  std::uint64_t hits = 0;
  std::uint64_t misses = 0;
  std::uint64_t launches = 0;
  std::uint64_t direct_launches = 0;
  std::uint64_t graph_builds = 0;
  std::uint64_t heavy_rejects = 0;
  std::uint64_t vram_evictions = 0;
  std::uint64_t gate_skips = 0;
  std::uint64_t lvl_hits[kMgGraphStatLevels] = {};
  std::uint64_t lvl_misses[kMgGraphStatLevels] = {};
  std::uint64_t lvl_launches[kMgGraphStatLevels] = {};
  std::uint64_t lvl_heavy_rej[kMgGraphStatLevels] = {};
  std::uint64_t lvl_gate_skips[kMgGraphStatLevels] = {};
};

// Attempts to execute the batched light-patch 3D multigrid Poisson + Schwarz
// boundary exchange solve via the cached GPU command graph backend.
// Returns true if executed on GPU graph (populating `out_unconverged` and
// optional `out_norms`/`out_means`), or false if GPU graphs are disabled,
// unavailable, or the batch contains heavy patches requiring tiled fine passes.
bool try_execute_mg_graph(const MgGraphBatchRequest &req, int &out_unconverged,
                          Real *out_norms = nullptr, Real *out_means = nullptr);

// Directly launches the persistent cooperative Schwarz multigrid kernel (1024 TPB)
// asynchronously on the active GPU graph stream (`enzo_mg_blob`), bypassing OpenMP
// target offload and inter-stream synchronization barriers on coarse levels (L1..L5).
bool try_launch_mg_persistent_schwarz_direct(enzo::grav::MGPersistentCtrl *d_ctrl, int n_persist,
                                             int outer_launches, int skip_last_shell,
                                             int light_tpb_stride, Real rhs_scale_mult,
                                             bool allow_wavefront, bool do_sync = false);

// Descriptor for native async CUDA execution of hybrid heavy+light multigrid
// solves (e.g. L1 grids > 512K cells) directly on `CudaGraphBackend::stream_`.
struct MgHybridHeavyLaunchDesc {
  void *d_meta_dst = nullptr;
  const void *h_meta_src = nullptr;
  std::size_t meta_bytes = 0;

  enzo::grav::MGPersistentCtrl *d_ctrl = nullptr;
  const enzo::grav::MGDevicePatchDesc *d_descs = nullptr;
  int *d_active = nullptr;
  const int *d_heavy_patches = nullptr;
  const enzo::grav::MGRhsScaleDesc *d_rhs_scales = nullptr;
  const enzo::grav::MGWorkTile *d_heavy_rhs_tiles = nullptr;
  int num_heavy_rhs_tiles = 0;

  const enzo::grav::PotDestDesc *d_pot_dests = nullptr;
  const enzo::grav::PotOverlapDesc *d_pot_overlaps = nullptr;
  const enzo::grav::PotShellTile *d_shell_tiles = nullptr;
  const int *d_dest_to_patch = nullptr;
  int num_shell_tiles = 0;

  int max_heavy_fine_bottom = 0;
  const enzo::grav::MGWorkTile *const *d_relax_tiles = nullptr;
  const int *n_relax_tiles = nullptr;
  const enzo::grav::MGWorkTile *const *d_cell_tiles = nullptr;
  const int *n_cell_tiles = nullptr;
  const enzo::grav::MGWorkTile *const *d_restrict_tiles = nullptr;
  const int *n_restrict_tiles = nullptr;

  int num_light = 0;
  int num_light_shell = 0;
  int num_coop = 0;
  int num_coop_shell = 0;
  int coop_k = 0;
  int coop_wave_cap = 0;
  int num_heavy = 0;
  int num_patches = 0;
  int norm_tpp = 32;
  int max_iter = 0;
  int outer_launches = 1;
  int light_tpb = 1024;
  int heavy_thresh = 524288;
  bool has_pot_shell = false;
  bool track_shell_active = false;
  bool skip_final_shell_copy = false;
  bool any_heavy_has_shell = false;
  const int *h_active_shell = nullptr;
  int (*between_iters_cb)(void *, int) = nullptr;
  void *between_iters_ctx = nullptr;
  enzo::grav::MgMultiRankTrackBind *mr_track = nullptr;
  bool skip_meta_upload = false;
  enzo::grav::MGRhsScaleDesc *d_rhs_scales_patch = nullptr;
  const enzo::grav::MGRhsScaleDesc *h_rhs_scales_patch = nullptr;
  bool reset_heavy_active = false;
  bool allow_light_wf = true;
};

// Shared sizing policy for multi-SM cooperative straggler MG patches used by both
// single-rank graph caches (`GravityLevelGraphCache.C`) and L1-L5 hybrid/multi-rank
// solves (`MultigridSolver.C`).
struct MgCoopSizingInput {
  int num_sms = 0;
  int raw_k = -1;
  bool k_overridden = false;
  int min_cells = 0;
  int max_waves = 1;
  int extra_min_cells = 0;
  bool allow_multi_wave_stepdown = false;
  int num_light = 0;
  int num_light_shell = 0;
  const int *light_patches = nullptr;
  const int *light_shell_patches = nullptr;
  const enzo::grav::MGDevicePatchDesc *descs = nullptr;
};

struct MgCoopSizingResult {
  int coop_k = 0;
  int coop_wave_cap = 0;
  int num_coop = 0;
  int num_coop_shell = 0;
};

// Returns true iff the active backend resolved `enzo_mg_coop_patches`, the GPU is not
// shared across multiple MPI ranks (e.g., MPS), and Layer-1 occupancy guarantees at
// least 1 active block per SM at `tpb`.
bool mg_coop_kernel_available(int tpb = 1024) noexcept;

// Computes cooperative multi-SM straggler parameters from a single shared policy.
MgCoopSizingResult compute_mg_coop_config(const MgCoopSizingInput &in) noexcept;

// Executes the hybrid heavy+light (or multi-rank callback-coupled light/heavy) 3D multigrid
// Schwarz solve natively on `CudaGraphBackend::stream_` (zero OpenMP target offload, zero
// inter-stream sync, on-chip shared-memory reductions, zero-copy convergence flags).
bool try_launch_mg_hybrid_heavy_direct(const MgHybridHeavyLaunchDesc &desc, int &out_unconverged,
                                       bool *out_cb_failed = nullptr);

// Launches `enzo_mg_heavy_pot_shell_track` directly on the active CUDA stream for multi-rank
// local or inbound potential boundary shells, setting per-patch `active = 1` and zero-copy
// change mask `d_shell_flags_zc` only when a boundary cell actually changed.
bool try_launch_mg_pot_shell_track_direct(const enzo::grav::PotDestDesc *d_pot_dests,
                                          const enzo::grav::PotOverlapDesc *d_pot_overlaps,
                                          const enzo::grav::PotShellTile *d_shell_tiles,
                                          const int *d_dest_to_patch,
                                          enzo::grav::MGPersistentCtrl *d_ctrl, int *d_active,
                                          int n_tiles, bool do_avg, int track_token,
                                          int heavy_thresh, int *d_shell_flags_zc);

// Reads and clears the zero-copy mapped multi-rank shell change flag after stream sync.
int read_and_clear_mg_shell_flag() noexcept;

// Releases all cached Multigrid GraphExecHandles and pooled device workspaces.
void invalidate_mg_graph_cache() noexcept;

// Returns diagnostic cache hit/miss/launch counters (and optionally resets them).
MgGraphCacheStats get_mg_graph_cache_stats(bool reset = false) noexcept;

}  // namespace enzo::graph

#endif  // ENZO_GRAPH_GRAVITY_LEVEL_GRAPH_CACHE_H_
