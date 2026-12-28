/***********************************************************************
/
/  HOST-FREE MULTI-LEVEL AMR SUBTREE ENGINE (PHASE 3)
/
/  PURPOSE:
/    Executes recursive Berger-Colella W-cycle AMR subcycling over any
/    runtime-selected contiguous level window `[l_crit, l_max]` inside
/    ONE cached GPU command graph:
/      - Tier A (NVIDIA CUDA 12.4+): outer `CU_GRAPH_COND_TYPE_WHILE` +
/        depth-2 `CU_GRAPH_COND_TYPE_IF` child graphs per level.
/      - Tier B+ (Intel Level Zero): table-driven hardware indirect
/        K-tick burst graph (inactive levels launch 0 EU workgroups).
/    Exits cleanly to host with exact `bailout_mask` / `bailout_level`
/    on `Done`, `RT`, `Rebuild`, `StarEvent`, `Output`, or `Numeric`,
/    allowing immediate zero-rebuild resumption after RT/Output bailouts.
/
************************************************************************/

#ifndef ENZO_GRAPH_HOST_FREE_SUBTREE_ENGINE_H_
#define ENZO_GRAPH_HOST_FREE_SUBTREE_ENGINE_H_

#include <cstddef>
#include <cstdint>
#include <optional>
#include <vector>

#include "EnzoDeviceStaging.h"
#include "graph/DeviceSubtreeState.h"
#include "graph/GpuGraphBackend.h"
#include "graph/LevelStepGraphBuilder.h"

namespace enzo::graph {

struct SubtreeEpochBuildSpec {
  int l_crit = 1;
  int l_max = 1;
  int burst_ticks = 16;  // Used by Tier B+ / Tier B burst graphs (ignored on Tier A WHILE).
  std::uint64_t topology_epoch = 0;
  // Ordered per-level inputs for `levels[0 .. (l_max - l_crit)]` (`levels[s].level == l_crit + s`).
  std::vector<LevelStepGraphInputs> levels;
};

struct SubtreeRunResult {
  bool ok = false;
  std::uint32_t bailout_mask = kBailoutNone;
  int bailout_level = -1;
  int graph_launches = 0;
  int subcycles_executed = 0;
};

class HostFreeSubtreeEngine {
 public:
  HostFreeSubtreeEngine() = default;
  ~HostFreeSubtreeEngine() { shutdown(); }
  HostFreeSubtreeEngine(const HostFreeSubtreeEngine &) = delete;
  HostFreeSubtreeEngine &operator=(const HostFreeSubtreeEngine &) = delete;

  // Initializes backend kernel modules (`enzo_clock_blob`, `enzo_ppm_blob`, `enzo_sched_blob`).
  bool init(GpuGraphBackend *backend, bool load_ppm = true);

  // Builds and instantiates the multi-level W-cycle graph for `[spec.l_crit, spec.l_max]`.
  bool build_epoch(const SubtreeEpochBuildSpec &spec);

  // Uploads ~8 KiB `io_state`, launches the cached subtree graph until an exact bailout
  // fires (or `max_launches` bursts elapse), downloads ~8 KiB `io_state`, and returns.
  SubtreeRunResult run_until_bailout(DeviceSubtreeState &io_state, int max_launches = 64);

  bool is_epoch_valid(int l_crit, int l_max, std::uint64_t topology_epoch) const noexcept {
    return epoch_ready_ && l_crit_ == l_crit && l_max_ == l_max &&
           topology_epoch_ == topology_epoch;
  }

  void invalidate_epoch() noexcept;
  void shutdown() noexcept;

 private:
  struct IndirectNodeSpec {
    std::int32_t level = 0;
    std::int32_t is_ufg = 0;
    std::uint32_t active_gx = 0;
  };

  GpuGraphBackend *backend_ = nullptr;
  LevelStepGraphBuilder level_builder_;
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
  KernelHandle k_ppm_s2_unif_clean_{};
  KernelHandle k_ppm_s3_twoshock_{};
  KernelHandle k_ppm_s5_{};
  KernelHandle k_ppm_s6_{};
  bool ppm_loaded_ = false;

  ModuleHandle mod_sched_{};
  KernelHandle k_sched_indirect_table_{};
  KernelHandle k_sched_cond_{};
  KernelHandle k_post_step_handoff_{};

  bool initialized_ = false;
  bool epoch_ready_ = false;
  int l_crit_ = -1;
  int l_max_ = -1;
  std::uint64_t topology_epoch_ = 0;

  std::optional<enzo::staging::StagingPack> ctrl_pack_;
  enzo::staging::Slice<DeviceSubtreeState> sl_state_{};
  DeviceSubtreeState *d_state_ = nullptr;
  GraphExecHandle exec_{};
};

}  // namespace enzo::graph

#endif  // ENZO_GRAPH_HOST_FREE_SUBTREE_ENGINE_H_
