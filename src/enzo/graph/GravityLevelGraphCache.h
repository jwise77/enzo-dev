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

// Releases all cached Multigrid GraphExecHandles and pooled device workspaces.
void invalidate_mg_graph_cache() noexcept;

// Returns diagnostic cache hit/miss/launch counters (and optionally resets them).
MgGraphCacheStats get_mg_graph_cache_stats(bool reset = false) noexcept;

}  // namespace enzo::graph

#endif  // ENZO_GRAPH_GRAVITY_LEVEL_GRAPH_CACHE_H_
