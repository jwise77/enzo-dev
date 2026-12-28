/***********************************************************************
/
/  SINGLE-LEVEL SUBCYCLE & UFG GPU COMMAND GRAPH BUILDER (PHASE 2)
/
/  PURPOSE:
/    Appends a complete single-level subcycle step (`CFL -> DeviceClock
/    & Cosmology -> CopyOld -> [Accel] -> [3-axis PPM] -> [Comoving] ->
/    AdvanceClock`) and post-recursion UFG block (`UFG_Restrict ->
/    UfgFinalize`) onto any `GpuGraphBackend` `GraphHandle`.
/    Used standalone for single-level graph execution (Phase 2) and
/    embedded per-level inside `HostFreeSubtreeEngine` (Phase 3).
/
************************************************************************/

#ifndef ENZO_GRAPH_LEVEL_STEP_GRAPH_BUILDER_H_
#define ENZO_GRAPH_LEVEL_STEP_GRAPH_BUILDER_H_

#include <cstddef>
#include <cstdint>

#include "CosmologyDevice.h"
#include "graph/DeviceSubtreeState.h"
#include "graph/GpuGraphBackend.h"
#include "graph/PpmGraphRecorder.h"
#include "ppm/PpmStageHelpers.h"

namespace enzo::graph {

struct LevelClockKernelTable {
  KernelHandle cfl{};
  KernelHandle clock_upd{};
  KernelHandle copy_old{};
  KernelHandle accel{};
  KernelHandle comoving{};
  KernelHandle adv_clock{};
  KernelHandle ufg_restrict{};
  KernelHandle ufg_fin{};
};

// Optional device-staged PPM descriptors bound to a level's DeviceSubtreeState::ppm_ctrl[L].
struct LevelPpmSubgraphInputs {
  bool enabled = false;
  enzo::ppm::PpmSweepParams base_sp{};
  const enzo::ppm::PpmGridDesc *d_descs = nullptr;
  const std::size_t *d_offs = nullptr;
  const Real *d_cw = nullptr;
  const int *d_colnum = nullptr;
  Real *d_ws = nullptr;
  Real *d_col_ws = nullptr;
  const enzo::ppm::PpmSweepParams *d_base_sp = nullptr;
  IndirectGroupCount *d_fb_gc = nullptr;  // length MAX_DIMENSION
  const enzo::ppm::PpmSubgridFaceDesc *d_subfaces[MAX_DIMENSION] = {nullptr, nullptr, nullptr};
  const std::size_t *d_subface_offs[MAX_DIMENSION] = {nullptr, nullptr, nullptr};
  std::size_t total_face_elems[MAX_DIMENSION] = {0, 0, 0};
  int subface_counts[MAX_DIMENSION] = {0, 0, 0};
  const std::int32_t *d_pad1_256[MAX_DIMENSION] = {nullptr, nullptr, nullptr};
  std::int32_t n_pad1_256[MAX_DIMENSION] = {0, 0, 0};
  const std::int32_t *d_iface_128[MAX_DIMENSION] = {nullptr, nullptr, nullptr};
  std::int32_t n_iface_128[MAX_DIMENSION] = {0, 0, 0};
  const std::int32_t *d_iface_256[MAX_DIMENSION] = {nullptr, nullptr, nullptr};
  std::int32_t n_iface_256[MAX_DIMENSION] = {0, 0, 0};
  const std::int32_t *d_s5_128[MAX_DIMENSION] = {nullptr, nullptr, nullptr};
  std::int32_t n_s5_128[MAX_DIMENSION] = {0, 0, 0};
  const std::int32_t *d_s6_256[MAX_DIMENSION] = {nullptr, nullptr, nullptr};
  std::int32_t n_s6_256[MAX_DIMENSION] = {0, 0, 0};
  int ng = 0;
  std::size_t total_cells = 0;
  int max_rank = 3;
  int max_ncolors = 0;
  int color_chunk = 0;
  bool fuse_col_post = true;
  bool can_prune = false;
  bool all_unif_dir[MAX_DIMENSION] = {true, true, true};
  bool any_active_dir[MAX_DIMENSION] = {true, true, true};
  int ixyz = 0;
};

struct LevelStepGraphInputs {
  int level = 1;
  DeviceSubtreeState *d_state = nullptr;
  const enzo::cosmo::CosmologyDeviceTable *d_cosmo = nullptr;
  const LevelGridDeviceDesc *d_grids = nullptr;
  int ng = 0;
  Real *d_wg_scr = nullptr;   // ng * 256 Reals
  Real *d_grid_dt = nullptr;  // ng Reals
  bool enable_copy_old = true;
  bool enable_accel = false;
  bool enable_comoving = false;
  LevelPpmSubgraphInputs ppm{};

  // UFG restriction descriptors (`L+1 -> L`).
  const UfgRestrictOverlapDesc *d_ufg_ovs = nullptr;
  int n_ufg_ov = 0;
};

class LevelStepGraphBuilder {
 public:
  LevelStepGraphBuilder() = default;
  ~LevelStepGraphBuilder() { shutdown(); }
  LevelStepGraphBuilder(const LevelStepGraphBuilder &) = delete;
  LevelStepGraphBuilder &operator=(const LevelStepGraphBuilder &) = delete;

  bool init(GpuGraphBackend *backend, bool load_ppm_module = true);
  void shutdown() noexcept;
  bool is_ready() const noexcept { return ready_; }
  bool ppm_loaded() const noexcept { return ppm_kernels_.loaded; }

  // Read-only kernel accessors so HostFreeSubtreeEngine reuses loaded modules with zero duplication.
  const LevelClockKernelTable &clock_kernels() const noexcept { return clock_kernels_; }
  const PpmGraphKernelTable &ppm_kernels() const noexcept { return ppm_kernels_; }

  // Appends the full single-level step pipeline onto `graph`, chaining after `io_tail`.
  bool append_level_step_nodes(GraphHandle graph, const LevelStepGraphInputs &in,
                               NodeHandle &io_tail) const;

  // Appends the post-recursion UFG projection & rebuild-counter update onto `graph`.
  bool append_level_ufg_nodes(GraphHandle graph, const LevelStepGraphInputs &in,
                              NodeHandle &io_tail) const;

 private:
  GpuGraphBackend *backend_ = nullptr;
  ModuleHandle mod_clock_{};
  LevelClockKernelTable clock_kernels_{};
  PpmGraphKernelTable ppm_kernels_{};
  bool ready_ = false;
};

}  // namespace enzo::graph

#endif  // ENZO_GRAPH_LEVEL_STEP_GRAPH_BUILDER_H_
