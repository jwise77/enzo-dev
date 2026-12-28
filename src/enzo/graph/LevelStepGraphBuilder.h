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
#include "ppm/PpmStageHelpers.h"

namespace enzo::graph {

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

  // Appends the full single-level step pipeline onto `graph`, chaining after `io_tail`.
  bool append_level_step_nodes(GraphHandle graph, const LevelStepGraphInputs &in,
                               NodeHandle &io_tail) const;

  // Appends the post-recursion UFG projection & rebuild-counter update onto `graph`.
  bool append_level_ufg_nodes(GraphHandle graph, const LevelStepGraphInputs &in,
                              NodeHandle &io_tail) const;

 private:
  GpuGraphBackend *backend_ = nullptr;
  ModuleHandle mod_clock_{};
  KernelHandle k_cfl_{};
  KernelHandle k_clock_upd_{};
  KernelHandle k_copy_old_{};
  KernelHandle k_accel_{};
  KernelHandle k_comoving_{};
  KernelHandle k_adv_clock_{};
  KernelHandle k_ufg_restrict_{};
  KernelHandle k_ufg_fin_{};

  ModuleHandle mod_ppm_{};
  KernelHandle k_ppm_init_p_{};
  KernelHandle k_ppm_s1a_{};
  KernelHandle k_ppm_s1b_{};
  KernelHandle k_ppm_s2_unif_clean_{};
  KernelHandle k_ppm_s2_unif_full_{};
  KernelHandle k_ppm_s2_gen_{};
  KernelHandle k_ppm_s3_twoshock_{};
  KernelHandle k_ppm_s3_hllc_{};
  KernelHandle k_ppm_s3_gen_{};
  KernelHandle k_ppm_gate_fb_ind_{};
  KernelHandle k_ppm_s3b_dir_{};
  KernelHandle k_ppm_s3b_pred_{};
  KernelHandle k_ppm_clr_fb_{};
  KernelHandle k_ppm_s4_unif_{};
  KernelHandle k_ppm_s5_{};
  KernelHandle k_ppm_s6_{};
  KernelHandle k_ppm_s7_{};
  bool ppm_loaded_ = false;
  bool ready_ = false;
};

}  // namespace enzo::graph

#endif  // ENZO_GRAPH_LEVEL_STEP_GRAPH_BUILDER_H_
