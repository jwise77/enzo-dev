/***********************************************************************
/
/  MORAY RADIATIVE TRANSFER WAVEFRONT GPU COMMAND GRAPH (PHASE 4B)
/
/  PURPOSE:
/    Caches and executes a vendor-neutral multi-hop ping-pong GPU Command
/    Graph for Moray adaptive ray tracing (`HI`-only fast path), eliminating
/    per-hop CPU counter downloads and kernel-launch overhead across local
/    wavefront hops:
/      - Tier A (NVIDIA CUDA 12.4+): `CU_GRAPH_COND_TYPE_WHILE` looping
/        ping-pong hops until `n_active == 0` or an exact host bailout
/        fires (`NeedGrid`, `Capacity`, `Err`, `PausedFlush`, `MaxHops`).
/      - Tier B+ (Intel Level Zero): hardware `IndirectGroupCount` K-hop
/        burst graph dynamically sizing workgroups to `ceil_div(n_active, 64)`
/        and skipping remaining burst hops with 0 EU launches after exit.
/
************************************************************************/

#ifndef ENZO_GRAPH_MORAY_WAVEFRONT_GRAPH_H_
#define ENZO_GRAPH_MORAY_WAVEFRONT_GRAPH_H_

#include <cstddef>
#include <cstdint>
#include <optional>

#include "EnzoDeviceStaging.h"
#include "PhotonPackage.h"
#include "graph/DeviceMorayState.h"
#include "graph/GpuGraphBackend.h"

namespace enzo_rt {
struct MorayStepParams;
struct RTDeviceGridCtx;
}  // namespace enzo_rt

namespace enzo::graph {

struct MorayGraphKey {
  const enzo_rt::MorayStepParams *d_prm = nullptr;
  const enzo_rt::RTDeviceGridCtx *d_grid_ctx = nullptr;
  const Real *q0_photons = nullptr;
  const Real *q1_photons = nullptr;
  const Real *remote_photons = nullptr;
  const Real *finished_photons = nullptr;
  std::uint8_t *d_grid_touched = nullptr;
  std::uint8_t *d_need_grid = nullptr;
  unsigned long long *d_grid_ray_segments = nullptr;
  int burst_hops = 16;

  bool operator==(const MorayGraphKey &o) const noexcept {
    return d_prm == o.d_prm && d_grid_ctx == o.d_grid_ctx && q0_photons == o.q0_photons &&
           q1_photons == o.q1_photons && remote_photons == o.remote_photons &&
           finished_photons == o.finished_photons && d_grid_touched == o.d_grid_touched &&
           d_need_grid == o.d_need_grid && d_grid_ray_segments == o.d_grid_ray_segments &&
           burst_hops == o.burst_hops;
  }
};

struct MorayGraphLaunchConfig {
  const enzo_rt::MorayStepParams *d_prm = nullptr;
  const enzo_rt::RTDeviceGridCtx *d_grid_ctx = nullptr;
  PhotonSoAView q0_view{};
  PhotonSoAView q1_view{};
  PhotonSoAView remote_view{};
  PhotonSoAView finished_view{};
  std::uint8_t *d_grid_touched = nullptr;
  std::uint8_t *d_need_grid = nullptr;
  unsigned long long *d_grid_ray_segments = nullptr;
  int burst_hops = 16;
  int cuda_while_blocks = 256;  // Fixed grid-stride block count for Tier A CUDA WHILE
};

struct MorayGraphRunResult {
  bool ok = false;
  std::uint32_t bailout_mask = kMorayBailoutNone;
  int hops_executed = 0;
  int graph_launches = 0;
};

class MorayWavefrontGraph {
 public:
  MorayWavefrontGraph() = default;
  ~MorayWavefrontGraph() { shutdown(); }
  MorayWavefrontGraph(const MorayWavefrontGraph &) = delete;
  MorayWavefrontGraph &operator=(const MorayWavefrontGraph &) = delete;

  bool init(GpuGraphBackend *backend);
  bool is_initialized() const noexcept { return initialized_; }

  // Executes ping-pong HI-only wavefront hops completely on GPU until an exact
  // completion/bailout triggers. Reuses the cached GraphExecHandle across calls
  // whenever slab pointers match.
  MorayGraphRunResult run_hi_only_hops(const MorayGraphLaunchConfig &cfg,
                                       DeviceMorayState &io_state, int max_launches = 16);

  void invalidate() noexcept;
  void shutdown() noexcept;

 private:
  bool ensure_graph_built(const MorayGraphLaunchConfig &cfg);

  GpuGraphBackend *backend_ = nullptr;
  ModuleHandle mod_moray_{};
  KernelHandle k_hop_hi_only_{};
  KernelHandle k_ctrl_indirect_{};
  KernelHandle k_ctrl_cond_{};

  bool initialized_ = false;
  bool graph_ready_ = false;
  MorayGraphKey key_{};

  std::optional<enzo::staging::StagingPack> pack_opt_;
  enzo::staging::Slice<DeviceMorayState> sl_state_{};
  enzo::staging::Slice<PhotonSoAView> sl_views_{};
  enzo::staging::Slice<IndirectGroupCount> sl_gc_{};
  GraphExecHandle exec_{};
};

// Process-global cached Moray wavefront graph (registered with invalidate_all_graph_caches).
MorayWavefrontGraph &global_moray_wavefront_graph() noexcept;

}  // namespace enzo::graph

#endif  // ENZO_GRAPH_MORAY_WAVEFRONT_GRAPH_H_
