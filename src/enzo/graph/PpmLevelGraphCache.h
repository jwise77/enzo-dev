/***********************************************************************
/
/  CACHED PER-LEVEL GPU COMMAND GRAPH EXECUTOR FOR 3D PPM_DE HYDRO
/
/  PURPOSE:
/    Caches instantiated GPU command graphs (`GraphExecHandle[3]` for
/    cyclic Strang permutations `ixyz = 0, 1, 2`) keyed by exact batch
/    topology so repeated AMR subcycles on unchanged grid layouts replay
/    the entire multi-axis PPM_DE sweep with 1 GPU graph submission and
/    a 16-byte dynamic `PpmStepControl` update (zero StagingPack rebuild,
/    zero Stage 3b host sync).
/
************************************************************************/

#ifndef ENZO_GRAPH_PPM_LEVEL_GRAPH_CACHE_H_
#define ENZO_GRAPH_PPM_LEVEL_GRAPH_CACHE_H_

#include <cstddef>
#include <cstdint>

#include "ppm/PpmStageHelpers.h"

namespace enzo::graph {

struct PpmCopyOldDesc {
  Real *dst = nullptr;
  const Real *src = nullptr;
  std::size_t count = 0;
};

struct PpmGraphBatchRequest {
  const enzo::ppm::PpmSweepParams *base_sp = nullptr;
  const enzo::ppm::PpmGridDesc *h_descs = nullptr;
  int ng = 0;
  const std::size_t *h_cell_offsets = nullptr;  // length ng + 1
  const Real *h_cw_all = nullptr;
  std::size_t cw_count = 0;
  const int *h_colnum_all = nullptr;
  std::size_t colnum_count = 0;
  const enzo::ppm::PpmSubgridFaceDesc *h_subfaces[MAX_DIMENSION] = {nullptr, nullptr, nullptr};
  std::size_t subface_counts[MAX_DIMENSION] = {0, 0, 0};
  std::size_t total_cells = 0;
  int max_rank = 3;
  int max_ncolors = 0;
  bool any_active_dir[MAX_DIMENSION] = {false, false, false};
  bool uniform_level_dt = false;
  Real dt_override = Real(0.0);
  int level = -1;
  std::uint64_t level_epoch = 0;
  std::uint64_t child_epoch = 0;
  std::uint64_t first_grid_id = 0;
  std::uint64_t last_grid_id = 0;
  std::uint64_t grid_ids_hash = 0;
  std::size_t active_cells = 0;
  bool is_chunked = false;
  const PpmCopyOldDesc *h_copy_old = nullptr;
  std::size_t copy_old_count = 0;
};

static constexpr int kPpmGraphStatLevels = 20;

struct PpmGraphCacheStats {
  std::uint64_t hits = 0;
  std::uint64_t misses = 0;
  std::uint64_t launches = 0;
  std::uint64_t direct_launches = 0;
  std::uint64_t graph_builds = 0;
  std::uint64_t fallback_triggers = 0;
  std::uint64_t vram_evictions = 0;
  std::uint64_t gate_skips = 0;
  std::uint64_t lvl_hits[kPpmGraphStatLevels] = {};
  std::uint64_t lvl_misses[kPpmGraphStatLevels] = {};
  std::uint64_t lvl_launches[kPpmGraphStatLevels] = {};
  std::uint64_t lvl_fb[kPpmGraphStatLevels] = {};
  std::uint64_t lvl_gate_skips[kPpmGraphStatLevels] = {};
};

// Returns true if a PPM batch with the given dimensions would pass the runtime
// PPM GPU graph eligibility gates (used to decide whether to defer CopyOld).
bool ppm_graph_eligible(std::size_t active_cells, std::size_t total_cells, int max_ncolors,
                        bool is_chunked) noexcept;

// Attempts to execute the prepared PPM_DE sub-batch via the cached GPU command
// graph backend. Returns true on successful GPU graph execution (populating
// `out_err` from device `PpmStepControl::err_flag`), or false if GPU graphs are
// disabled / unsupported so the caller falls back cleanly to OpenMP target offload.
bool try_execute_ppm_graph(const PpmGraphBatchRequest &req, int ixyz, std::int32_t &out_err);

// Releases all cached PPM GraphExecHandles and pooled device workspaces.
void invalidate_ppm_graph_cache() noexcept;

// Returns diagnostic cache hit/miss/launch counters (and optionally resets them).
PpmGraphCacheStats get_ppm_graph_cache_stats(bool reset = false) noexcept;

}  // namespace enzo::graph

#endif  // ENZO_GRAPH_PPM_LEVEL_GRAPH_CACHE_H_
