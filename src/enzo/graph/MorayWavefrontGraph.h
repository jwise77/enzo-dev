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

inline bool photon_soa_view_equal(const PhotonSoAView &a, const PhotonSoAView &b) noexcept {
  return a.Photons == b.Photons && a.Radius == b.Radius && a.SourcePositionX == b.SourcePositionX &&
         a.SourcePositionY == b.SourcePositionY && a.SourcePositionZ == b.SourcePositionZ &&
         a.ipix == b.ipix && a.level == b.level && a.Type == b.Type && a.Energy == b.Energy &&
         a.CrossSection == b.CrossSection && a.ColumnDensity == b.ColumnDensity &&
         a.SourcePositionDiff == b.SourcePositionDiff &&
         a.EmissionTimeInterval == b.EmissionTimeInterval && a.EmissionTime == b.EmissionTime &&
         a.CurrentTime == b.CurrentTime && a.SuperSourceID == b.SuperSourceID &&
         a.GridFlatID == b.GridFlatID;
}

struct MorayGraphKey {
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
  int cuda_while_blocks = 256;

  bool operator==(const MorayGraphKey &o) const noexcept {
    return d_prm == o.d_prm && d_grid_ctx == o.d_grid_ctx &&
           photon_soa_view_equal(q0_view, o.q0_view) && photon_soa_view_equal(q1_view, o.q1_view) &&
           photon_soa_view_equal(remote_view, o.remote_view) &&
           photon_soa_view_equal(finished_view, o.finished_view) &&
           d_grid_touched == o.d_grid_touched && d_need_grid == o.d_need_grid &&
           d_grid_ray_segments == o.d_grid_ray_segments && burst_hops == o.burst_hops &&
           cuda_while_blocks == o.cuda_while_blocks;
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

struct MorayGraphStats {
  std::uint64_t hits = 0;
  std::uint64_t misses = 0;
  std::uint64_t launches = 0;
  std::uint64_t hops = 0;
  std::uint64_t non_hi_skips = 0;
  std::uint64_t vram_evictions = 0;
};

// Process-global cached Moray wavefront graph (registered with invalidate_all_graph_caches).
MorayWavefrontGraph &global_moray_wavefront_graph() noexcept;

// Returns diagnostic counters for Moray GPU command graph usage.
MorayGraphStats get_moray_graph_stats(bool reset = false) noexcept;
void record_moray_non_hi_skip() noexcept;

}  // namespace enzo::graph

#endif  // ENZO_GRAPH_MORAY_WAVEFRONT_GRAPH_H_
