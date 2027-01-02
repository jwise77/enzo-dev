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

#include <array>
#include <cstddef>
#include <cstdint>
#include <optional>

#include "EnzoDeviceStaging.h"
#include "PhotonPackage.h"
#include "graph/DeviceMorayState.h"
#include "graph/GpuGraphBackend.h"
#include "graph/GraphLaunchHelpers.h"

namespace enzo_rt {
struct MorayStepParams;
struct RTDeviceGridCtx;
}  // namespace enzo_rt

namespace enzo::rt::detail {
struct RTZeroGridJob;
struct RTFinalizeSlimDesc;
}  // namespace enzo::rt::detail

namespace enzo::rt::lw_dev {
struct LWGridDesc;
struct LWGpuGridBox;
struct LETGpuOctreeNode;
struct LWStarDesc;
struct LWGpuRelProxy;
}  // namespace enzo::rt::lw_dev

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

enum class MorayKernelMode : std::uint8_t {
  kHiOnly = 0,
  kIonizingSra = 1,
  kIonizingSraNoSeg = 2,
  kIonizingGeneral = 3,
  kIonizingMraNoSeg = 4,
  kIonizingMra = 5,
};

struct MorayGraphKey {
  const enzo_rt::MorayStepParams *d_prm = nullptr;
  const enzo_rt::RTDeviceGridCtx *d_grid_ctx = nullptr;
  PhotonSoAView q0_view{};
  PhotonSoAView q1_view{};
  PhotonSoAView remote_view{};
  PhotonSoAView finished_view{};
  PhotonSoAView paused_view{};
  std::uint8_t *d_grid_touched = nullptr;
  std::uint8_t *d_need_grid = nullptr;
  unsigned long long *d_grid_ray_segments = nullptr;
  MorayKernelMode mode = MorayKernelMode::kHiOnly;
  int burst_hops = 16;
  int cuda_while_blocks = 256;
  bool in_graph_merge = false;

  bool operator==(const MorayGraphKey &o) const noexcept {
    return d_prm == o.d_prm && d_grid_ctx == o.d_grid_ctx &&
           photon_soa_view_equal(q0_view, o.q0_view) && photon_soa_view_equal(q1_view, o.q1_view) &&
           photon_soa_view_equal(remote_view, o.remote_view) &&
           photon_soa_view_equal(finished_view, o.finished_view) &&
           photon_soa_view_equal(paused_view, o.paused_view) &&
           d_grid_touched == o.d_grid_touched && d_need_grid == o.d_need_grid &&
           d_grid_ray_segments == o.d_grid_ray_segments && mode == o.mode &&
           burst_hops == o.burst_hops && cuda_while_blocks == o.cuda_while_blocks &&
           in_graph_merge == o.in_graph_merge;
  }
};

struct MorayGraphLaunchConfig {
  const enzo_rt::MorayStepParams *d_prm = nullptr;
  const enzo_rt::RTDeviceGridCtx *d_grid_ctx = nullptr;
  PhotonSoAView q0_view{};
  PhotonSoAView q1_view{};
  PhotonSoAView remote_view{};
  PhotonSoAView finished_view{};
  PhotonSoAView paused_view{};
  PhotonSoAView paused_unready_view{};
  std::uint8_t *d_grid_touched = nullptr;
  std::uint8_t *d_need_grid = nullptr;
  unsigned long long *d_grid_ray_segments = nullptr;
  MorayKernelMode mode = MorayKernelMode::kHiOnly;
  int burst_hops = 16;
  int cuda_while_blocks = 0;  // 0 => auto SM-scaled grid-stride block count
  bool in_graph_merge = false;

  // Optional in-graph SuperSource frontier merge scratch pointers (when `in_graph_merge == true`).
  std::int32_t *d_ss_hist = nullptr;
  std::uint8_t *d_ready_mask = nullptr;
  const std::int32_t *d_ss_parent = nullptr;
  const std::uint8_t *d_ss_valid = nullptr;
  std::int32_t *d_head_ray = nullptr;
  std::int32_t *d_touched_slots = nullptr;
  double *d_sum_photons = nullptr;
  double *d_sum_w_edti = nullptr;
  double *d_sum_w_col = nullptr;
  double *d_sum_w_rad = nullptr;
  double *d_sum_w_ct = nullptr;
  double *d_sum_w_et = nullptr;
  std::int32_t *d_merge_counts = nullptr;
};

struct MorayGraphRunResult {
  bool ok = false;
  std::uint32_t bailout_mask = kMorayBailoutNone;
  int hops_executed = 0;
  int merges_executed = 0;
  int graph_launches = 0;
};

class MorayWavefrontGraph {
 public:
  MorayWavefrontGraph() = default;
  ~MorayWavefrontGraph() { shutdown(); }
  MorayWavefrontGraph(const MorayWavefrontGraph &) = delete;
  MorayWavefrontGraph &operator=(const MorayWavefrontGraph &) = delete;

  bool init(GpuGraphBackend *backend);
  bool ensure_ready() noexcept;
  bool is_initialized() const noexcept { return initialized_; }

  // High-level stream-ordered staging & sync helpers for Moray host callers so
  // `Grid_WalkPhotonPackage.C` never reaches into raw `active_backend()` driver calls.
  bool is_cuda_backend() const noexcept;
  bool upload_async(void *d_dst, const void *h_src, std::size_t bytes) noexcept;
  bool memset_zero_async(void *d_dst, std::size_t bytes) noexcept;
  bool sync_stream() noexcept;

  // Executes ping-pong wavefront hops (HI-only or multi-species ionizing)
  // completely on GPU until an exact completion/bailout triggers. Reuses the
  // cached GraphExecHandle across calls whenever slab pointers & mode match.
  MorayGraphRunResult run_wavefront_hops(const MorayGraphLaunchConfig &cfg,
                                         DeviceMorayState &io_state, int max_launches = 16);

  // Compatibility wrapper forwarding HI-only calls to `run_wavefront_hops`.
  MorayGraphRunResult run_hi_only_hops(const MorayGraphLaunchConfig &cfg,
                                       DeviceMorayState &io_state, int max_launches = 16) {
    return run_wavefront_hops(cfg, io_state, max_launches);
  }

  void invalidate() noexcept;
  void shutdown() noexcept;

  // Direct stream-ordered auxiliary paused-ray & SuperSource launchers sharing `mod_moray_`.
  bool try_regrid_paused(const enzo_rt::MorayStepParams *d_prm,
                         const enzo_rt::RTDeviceGridCtx *d_grid_ctx, PhotonSoAView paused_v,
                         std::int32_t n_begin, std::int32_t n_end, std::int32_t *d_counters,
                         bool do_sync = true);
  // Multi-rank adaptive deferred regridding: regrids [n_begin..n_end) in paused_v in place and
  // routes any paused ray landing on a remote rank directly into remote_v (-1 - dst_fid).
  bool try_regrid_paused_mra(const enzo_rt::MorayStepParams *d_prm,
                             const enzo_rt::RTDeviceGridCtx *d_grid_ctx, PhotonSoAView paused_v,
                             std::int32_t n_begin, std::int32_t n_end, PhotonSoAView remote_v,
                             std::int32_t remote_cap, std::int32_t cur_rem_cnt,
                             std::int32_t &out_new_rem_cnt, std::int32_t &out_err);
  bool try_hash_accum_paused(PhotonSoAConstView paused_cv, std::int32_t chunk_beg,
                             std::int32_t chunk_len, std::int32_t hash_mask,
                             std::int32_t *d_head_ray, std::int32_t *d_touched_slots,
                             double *d_sum_photons, double *d_sum_w_edti, double *d_sum_w_col,
                             double *d_sum_w_rad, double *d_sum_w_ct, double *d_sum_w_et,
                             std::int32_t *d_counts, std::int32_t *h_counts_pinned,
                             std::uint8_t *d_ready_mask, const std::uint8_t *h_mask_upload,
                             std::size_t mask_upload_bytes, std::int32_t ss_count,
                             PhotonSoAView unready_v, std::int32_t unready_cap);
  bool try_compact_merged(PhotonSoAConstView paused_cv, PhotonSoAView out_v,
                          std::int32_t out_offset, std::int32_t n_unique,
                          const std::int32_t *d_touched_slots, std::int32_t *d_head_ray,
                          double *d_sum_photons, double *d_sum_w_edti, double *d_sum_w_col,
                          double *d_sum_w_rad, double *d_sum_w_ct, double *d_sum_w_et,
                          const std::int32_t *d_ss_parent, const std::uint8_t *d_ss_valid,
                          std::int32_t ss_count, bool advance_parent_sid, bool do_sync = true);
  // Fused stream-ordered hash accumulation + indirect compaction + single D2H(8B) sync.
  bool try_hash_and_compact_paused(
      PhotonSoAConstView paused_cv, std::int32_t chunk_beg, std::int32_t chunk_len,
      std::int32_t hash_mask, std::int32_t *d_head_ray, std::int32_t *d_touched_slots,
      double *d_sum_photons, double *d_sum_w_edti, double *d_sum_w_col, double *d_sum_w_rad,
      double *d_sum_w_ct, double *d_sum_w_et, std::int32_t *d_counts, std::int32_t *h_counts_pinned,
      std::uint8_t *d_ready_mask, const std::uint8_t *h_mask_upload, std::size_t mask_upload_bytes,
      std::int32_t ss_count, PhotonSoAView unready_v, std::int32_t unready_cap, PhotonSoAView out_v,
      std::int32_t out_offset, const std::int32_t *d_ss_parent, const std::uint8_t *d_ss_valid,
      bool advance_parent_sid);
  // Single-sync on-device frontier merge: ss_hist -> compute_frontier_ready -> hash_accum ->
  // compact_merged_ind -> D2H(8B d_counts), eliminating per-frontier ss_hist D2H & ready_mask H2D.
  bool try_frontier_merge_paused(PhotonSoAConstView paused_cv, std::int32_t n_paused,
                                 std::int32_t hash_mask, std::int32_t *d_head_ray,
                                 std::int32_t *d_touched_slots, double *d_sum_photons,
                                 double *d_sum_w_edti, double *d_sum_w_col, double *d_sum_w_rad,
                                 double *d_sum_w_ct, double *d_sum_w_et, std::int32_t *d_counts,
                                 std::int32_t *h_counts_pinned, std::int32_t *d_ss_hist,
                                 std::uint8_t *d_ready_mask, std::int32_t ss_count,
                                 PhotonSoAView unready_v, std::int32_t unready_cap,
                                 PhotonSoAView out_v, std::int32_t out_offset,
                                 const std::int32_t *d_ss_parent, const std::uint8_t *d_ss_valid,
                                 enzo::Real *d_paused_phot_rw = nullptr);
  bool try_ss_hist(PhotonSoAConstView q_v, std::int32_t n_rays, std::int32_t n_ss,
                   std::int32_t *d_hist, std::int32_t *h_hist_pinned);
  bool try_ss_hist_pair(PhotonSoAConstView act_v, std::int32_t n_act, PhotonSoAConstView pau_v,
                        std::int32_t n_pau, std::int32_t n_ss, std::int32_t *d_hist,
                        std::int32_t *h_hist_pinned);
  bool try_copy_slots(PhotonSoAView dst_v, std::int32_t dst_off, PhotonSoAConstView src_v,
                      std::int32_t count, bool do_sync = true);
  // Direct GPU HEALPix initial ray emission from compact MorayGpuEmitBinPOD descriptors.
  bool try_emit_rays(const MorayGpuEmitBinPOD *h_bins, std::int32_t n_bins, std::int32_t total_rays,
                     PhotonSoAView dst_v, bool do_sync = false);
  // Multi-rank GPU IPC outgoing ray bucketing: count outgoing remote rays per destination MPI rank
  // directly in VRAM, then scatter into per-peer compact PhotonSoAViews inside d_send_buf.
  bool try_count_remote_peers(PhotonSoAConstView src_v, std::int32_t count, const void *d_grid_ctx,
                              std::int32_t total_grids, std::int32_t num_procs,
                              std::int32_t *h_peer_cnts);
  bool try_scatter_remote_peers(PhotonSoAConstView src_v, std::int32_t count,
                                const void *d_grid_ctx, std::int32_t total_grids,
                                std::int32_t num_procs, const PhotonSoAView *h_peer_views,
                                const std::int32_t *h_peer_caps, bool do_sync = false);
  // Direct NVLink GPU IPC unpack: splits incoming compacted PhotonSoA directly in VRAM into
  // active (`cur_v[cur_off..]`) and paused (`pau_v[pau_off..]`, decoding GridFlatID) queues,
  // returning out_cnts[5] = {n_act, n_pau, non_hi, non_ion, any_need_grid}.
  bool try_unpack_ipc_rays(PhotonSoAConstView src_v, std::int32_t count, PhotonSoAView cur_v,
                           std::int32_t cur_off, PhotonSoAView pau_v, std::int32_t pau_off,
                           const void *d_grid_ctx, std::uint8_t *d_need_grid,
                           std::int32_t total_grids, std::int32_t hi_type, std::int32_t heii_type,
                           std::int32_t out_cnts[5], bool do_sync = true);
  // Batched multi-peer NVSwitch unpack: unpacks `num_batches` peer SoAs back-to-back on the
  // active CUDA stream with a single zero and an optional final D2H+sync (`do_sync=false`
  // pipelines directly into the next wavefront launch when no paused/non-ionizing rays exist).
  bool try_unpack_ipc_rays_multi(const PhotonSoAConstView *src_views, const std::int32_t *counts,
                                 int num_batches, PhotonSoAView cur_v, std::int32_t cur_off,
                                 PhotonSoAView pau_v, std::int32_t pau_off, const void *d_grid_ctx,
                                 std::uint8_t *d_need_grid, std::int32_t total_grids,
                                 std::int32_t hi_type, std::int32_t heii_type,
                                 std::int32_t out_cnts[5], bool do_sync = true);
  bool try_zero_rt_vec16(void *d_stage, const void *h_stage, std::size_t h2d_bytes,
                         const enzo::rt::detail::RTZeroGridJob *d_jobs, const std::int32_t *d_toffs,
                         std::int32_t n_jobs, std::int32_t total_tiles, bool do_sync = true);
  bool try_finalize_rt_slim(void *d_stage, const void *h_stage, std::size_t h2d_bytes,
                            const enzo::rt::detail::RTFinalizeSlimDesc *d_descs,
                            const std::int32_t *d_toffs, enzo::Real *d_hi_max,
                            enzo::Real *h_hi_max_pinned, std::size_t hi_max_bytes,
                            std::int32_t n_grids, std::int32_t total_tiles);
  bool try_lw_octree_rel_x4(void *d_stage, const void *h_stage, std::size_t h2d_bytes,
                            const enzo::rt::lw_dev::LWGridDesc *d_grids,
                            const enzo::rt::lw_dev::LWGpuGridBox *d_boxes,
                            const std::int32_t *d_toffs_x4, const std::uint8_t *d_ow,
                            const enzo::rt::lw_dev::LETGpuOctreeNode *d_nodes,
                            const enzo::rt::lw_dev::LWStarDesc *d_unique,
                            enzo::rt::lw_dev::LWGpuRelProxy *d_rel, std::int32_t *d_proxy_cnts,
                            std::int32_t n_grids, std::int32_t total_tiles_x4, std::int32_t mpg_i32,
                            enzo::Coord dw0, enzo::Coord dw1, enzo::Coord dw2, std::uint8_t p0,
                            std::uint8_t p1, std::uint8_t p2, double theta_sq, float dil_r2_f);

 private:
  bool ensure_graph_built(const MorayGraphLaunchConfig &cfg);
  std::array<KernelBinding, 34> kernel_bindings() noexcept;

  GpuGraphBackend *backend_ = nullptr;
  BlobModuleLoader loader_{};
  KernelHandle k_hop_hi_only_{};
  KernelHandle k_hop_ion_sra_{};
  KernelHandle k_hop_ion_sra_noseg_{};
  KernelHandle k_hop_ion_mra_{};
  KernelHandle k_hop_ion_mra_noseg_{};
  KernelHandle k_hop_ion_gen_{};
  KernelHandle k_ctrl_indirect_{};
  KernelHandle k_ctrl_cond_{};
  KernelHandle k_super_init_cond_{};
  KernelHandle k_super_hop_cond_{};
  KernelHandle k_super_merge_cond_{};
  KernelHandle k_regrid_paused_{};
  KernelHandle k_regrid_paused_mra_{};
  KernelHandle k_hash_accum_paused_{};
  KernelHandle k_compact_merged_{};
  KernelHandle k_compact_merged_ind_{};
  KernelHandle k_ss_hist_{};
  KernelHandle k_ss_hist_pair_{};
  KernelHandle k_frontier_ready_{};
  KernelHandle k_regrid_paused_ind_{};
  KernelHandle k_zero_merge_scratch_{};
  KernelHandle k_ss_hist_ind_{};
  KernelHandle k_frontier_ready_ind_{};
  KernelHandle k_hash_accum_paused_ind_{};
  KernelHandle k_compact_merged_ind_state_{};
  KernelHandle k_copy_slots_{};
  KernelHandle k_emit_rays_{};
  KernelHandle k_count_remote_peers_{};
  KernelHandle k_scatter_remote_peers_{};
  KernelHandle k_unpack_ipc_rays_{};
  KernelHandle k_rt_zero_vec16_{};
  KernelHandle k_rt_finalize_slim_{};
  KernelHandle k_lw_octree_walk_{};
  KernelHandle k_lw_eval_rel_x4_{};

  struct CachedExecEntry {
    bool valid = false;
    MorayGraphKey key{};
    GraphExecHandle exec{};
  };
  static constexpr std::size_t kMaxCachedExecs = 4;

  bool initialized_ = false;
  bool graph_ready_ = false;
  bool bind_views_uploaded_ = false;
  MorayGraphKey key_{};

  std::optional<enzo::staging::StagingPack> pack_opt_;
  std::optional<enzo::staging::StagingPack> ipc_unpack_pack_;
  enzo::staging::Slice<std::int32_t> sl_ipc_cnts_{};
  std::optional<enzo::staging::StagingPack> ipc_peer_pack_;
  std::int32_t ipc_peer_cap_ = 0;
  enzo::staging::Slice<std::int32_t> sl_ipc_peer_cnts_{};
  enzo::staging::Slice<std::int32_t> sl_ipc_peer_caps_{};
  enzo::staging::Slice<PhotonSoAView> sl_ipc_peer_views_{};
  std::optional<enzo::staging::StagingPack> emit_pack_;
  std::int32_t emit_bin_cap_ = 0;
  enzo::staging::Slice<MorayGpuEmitBinPOD> sl_emit_bins_{};
  std::uint64_t emit_busy_epoch_ = 0u;
  enzo::staging::Slice<DeviceMorayState> sl_state_{};
  enzo::staging::Slice<DeviceMorayBindings> sl_bind_{};
  enzo::staging::Slice<DeviceMorayViews> sl_views_{};
  enzo::staging::Slice<IndirectGroupCount> sl_gc_{};
  GraphExecHandle exec_{};
  CachedExecEntry cached_execs_[kMaxCachedExecs]{};
  std::size_t next_evict_slot_ = 0;
};

struct MorayGraphStats {
  std::uint64_t hits = 0;
  std::uint64_t misses = 0;
  std::uint64_t launches = 0;
  std::uint64_t hops = 0;
  std::uint64_t in_graph_merges = 0;
  std::uint64_t non_hi_skips = 0;
  std::uint64_t vram_evictions = 0;
  std::uint64_t bail_done = 0;
  std::uint64_t bail_need_grid = 0;
  std::uint64_t bail_cap = 0;
  std::uint64_t bail_paused = 0;
  std::uint64_t bail_max_hops = 0;
  std::uint64_t aux_regrid = 0;
  std::uint64_t aux_hash = 0;
  std::uint64_t aux_compact = 0;
  std::uint64_t aux_sshist = 0;
  std::uint64_t aux_zero_rt = 0;
  std::uint64_t aux_fin_rt = 0;
  std::uint64_t aux_lw_oct = 0;
};

// Process-global cached Moray wavefront graph (registered with invalidate_all_graph_caches).
MorayWavefrontGraph &global_moray_wavefront_graph() noexcept;

// Returns diagnostic counters for Moray GPU command graph usage.
MorayGraphStats get_moray_graph_stats(bool reset = false) noexcept;
void record_moray_non_hi_skip() noexcept;

}  // namespace enzo::graph

#endif  // ENZO_GRAPH_MORAY_WAVEFRONT_GRAPH_H_
