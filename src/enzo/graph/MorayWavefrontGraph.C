/***********************************************************************
/
/  MORAY RADIATIVE TRANSFER WAVEFRONT GPU COMMAND GRAPH IMPLEMENTATION
/
************************************************************************/

#include "graph/MorayWavefrontGraph.h"

#include <algorithm>
#include <array>
#include <atomic>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <mutex>

#include "EnzoDevicePool.h"
#include "EnzoOpenMP.h"
#include "EnzoTarget.h"
#include "graph/GraphCacheUtils.h"
#include "graph/GraphLaunchHelpers.h"

namespace enzo::graph {

namespace {

std::mutex &moray_stats_mutex() noexcept {
  static std::mutex mtx;
  return mtx;
}

#if defined(ENZO_GPU_GRAPHS)
std::mutex &moray_evict_mutex() noexcept {
  static std::mutex mtx;
  return mtx;
}
#endif

MorayGraphStats &moray_stats() noexcept {
  static MorayGraphStats st{};
  return st;
}

void print_moray_graph_profile() noexcept {
  const auto st = get_moray_graph_stats(false);
  if (st.hits > 0 || st.misses > 0 || st.launches > 0 || st.non_hi_skips > 0 ||
      st.vram_evictions > 0) {
    auto *gbe = active_backend();
    const char *bname = (gbe != nullptr) ? gbe->name() : "NONE";
    const int cond = (gbe != nullptr && gbe->supports_conditional_nodes()) ? 1 : 0;
    std::printf(
        "[OMP_GPU_GRAPH] RT  (%s cond=%d): hits=%llu misses=%llu launches=%llu hops=%llu "
        "non_hi_skip=%llu evict=%llu bail(done=%llu need=%llu cap=%llu pau=%llu maxh=%llu) "
        "aux(regrid=%llu hash=%llu cmp=%llu hist=%llu zero=%llu fin=%llu lw=%llu)\n",
        bname, cond, static_cast<unsigned long long>(st.hits),
        static_cast<unsigned long long>(st.misses), static_cast<unsigned long long>(st.launches),
        static_cast<unsigned long long>(st.hops), static_cast<unsigned long long>(st.non_hi_skips),
        static_cast<unsigned long long>(st.vram_evictions),
        static_cast<unsigned long long>(st.bail_done),
        static_cast<unsigned long long>(st.bail_need_grid),
        static_cast<unsigned long long>(st.bail_cap),
        static_cast<unsigned long long>(st.bail_paused),
        static_cast<unsigned long long>(st.bail_max_hops),
        static_cast<unsigned long long>(st.aux_regrid),
        static_cast<unsigned long long>(st.aux_hash),
        static_cast<unsigned long long>(st.aux_compact),
        static_cast<unsigned long long>(st.aux_sshist),
        static_cast<unsigned long long>(st.aux_zero_rt),
        static_cast<unsigned long long>(st.aux_fin_rt),
        static_cast<unsigned long long>(st.aux_lw_oct));
  }
}

struct GlobalMorayHolder {
  MorayWavefrontGraph graph;
  ~GlobalMorayHolder() noexcept { graph.shutdown(); }
};

GlobalMorayHolder &moray_holder() noexcept {
  static GlobalMorayHolder holder;
  return holder;
}

std::atomic<GraphCacheLifecycle *> g_moray_lc{nullptr};

GraphCacheLifecycle &moray_lifecycle() noexcept {
  moray_holder();
  static GraphCacheLifecycle lc;
  g_moray_lc.store(&lc, std::memory_order_release);
  return lc;
}

void invalidate_global_moray_graph() noexcept {
  const auto *lc = g_moray_lc.load(std::memory_order_acquire);
  if (lc != nullptr && lc->is_alive()) {
    moray_holder().graph.shutdown();
  }
}

void ensure_moray_lifecycle_registered() noexcept {
  // Note: MorayWavefrontGraph holds < 2 KiB of VRAM and bakes zero external
  // grid/slab pointers (all pointers are refreshed live into `sl_bind_`/`sl_views_`),
  // so RebuildHierarchy and VRAM pool pressure never need to destroy its exec handle.
  moray_lifecycle().register_once(&invalidate_global_moray_graph, nullptr, nullptr,
                                  &print_moray_graph_profile);
}

}  // namespace

#if defined(ENZO_GPU_GRAPHS)
namespace blobs {
extern const unsigned char enzo_moray_blob[];
extern const std::size_t enzo_moray_blob_size;
extern const unsigned char enzo_sched_blob[];
extern const std::size_t enzo_sched_blob_size;
}  // namespace blobs
#endif

std::array<KernelBinding, 18> MorayWavefrontGraph::kernel_bindings() noexcept {
  return {{
      {"enzo_moray_wavefront_hi_only_hop", &k_hop_hi_only_, false, false},
      {"enzo_moray_wavefront_ionizing_sra_hop", &k_hop_ion_sra_, false, false},
      {"enzo_moray_wavefront_ionizing_sra_noseg_hop", &k_hop_ion_sra_noseg_, false, false},
      {"enzo_moray_wavefront_ionizing_hop", &k_hop_ion_gen_, false, false},
      {"enzo_moray_hop_control_indirect", &k_ctrl_indirect_, false, false},
      {"enzo_moray_regrid_paused", &k_regrid_paused_, false, false},
      {"enzo_moray_hash_accum_paused", &k_hash_accum_paused_, false, false},
      {"enzo_moray_compact_merged", &k_compact_merged_, false, false},
      {"enzo_moray_compact_merged_ind", &k_compact_merged_ind_, false, false},
      {"enzo_moray_ss_hist", &k_ss_hist_, false, false},
      {"enzo_moray_ss_hist_pair", &k_ss_hist_pair_, false, false},
      {"enzo_moray_compute_frontier_ready", &k_frontier_ready_, false, false},
      {"enzo_moray_copy_slots", &k_copy_slots_, false, false},
      {"enzo_rt_zero_vec16", &k_rt_zero_vec16_, false, false},
      {"enzo_rt_finalize_slim", &k_rt_finalize_slim_, false, false},
      {"enzo_lw_octree_walk", &k_lw_octree_walk_, false, false},
      {"enzo_lw_eval_rel_x4", &k_lw_eval_rel_x4_, false, false},
      {"enzo_moray_hop_control_cond", &k_ctrl_cond_, true, true},
  }};
}

bool MorayWavefrontGraph::init([[maybe_unused]] GpuGraphBackend *backend) {
  shutdown();
#if !defined(ENZO_GPU_GRAPHS)
  return false;
#else
  if (backend == nullptr || !backend->is_available() || blobs::enzo_moray_blob_size == 0) {
    return false;
  }
  backend_ = backend;
  const auto bindings = kernel_bindings();
  const bool allow_cond = backend_->supports_conditional_nodes();
  const void *cond_blob = allow_cond ? static_cast<const void *>(blobs::enzo_sched_blob) : nullptr;
  const std::size_t cond_bytes = allow_cond ? blobs::enzo_sched_blob_size : 0u;
  if (!loader_.load(backend_, blobs::enzo_moray_blob, blobs::enzo_moray_blob_size, bindings.data(),
                    bindings.size(), cond_blob, cond_bytes)) {
    backend_ = nullptr;
    return false;
  }
  initialized_ = true;
  return true;
#endif
}

bool MorayWavefrontGraph::ensure_ready() noexcept {
#if !defined(ENZO_GPU_GRAPHS)
  return false;
#else
  if (!graphs_enabled()) {
    return false;
  }
  if (initialized_ && backend_ != nullptr && backend_->is_available()) {
    return true;
  }
  GpuGraphBackend *be = active_backend();
  return (be != nullptr && be->is_available()) && init(be);
#endif
}

bool MorayWavefrontGraph::upload_async([[maybe_unused]] void *d_dst,
                                       [[maybe_unused]] const void *h_src,
                                       [[maybe_unused]] std::size_t bytes) noexcept {
#if !defined(ENZO_GPU_GRAPHS)
  return false;
#else
  if (bytes == 0u) {
    return true;
  }
  if (!async_pipeline_enabled() || d_dst == nullptr || h_src == nullptr) {
    return false;
  }
  if (d_dst == h_src || enzo::target::unified_memory_compiled()) {
    return true;
  }
  GpuGraphBackend *be = (backend_ != nullptr) ? backend_ : active_backend();
  return (be != nullptr && be->is_available()) && be->memcpy_h2d_async(d_dst, h_src, bytes);
#endif
}

bool MorayWavefrontGraph::memset_zero_async([[maybe_unused]] void *d_dst,
                                            [[maybe_unused]] std::size_t bytes) noexcept {
#if !defined(ENZO_GPU_GRAPHS)
  return false;
#else
  if (bytes == 0u) {
    return true;
  }
  if (!async_pipeline_enabled() || d_dst == nullptr) {
    return false;
  }
  if (enzo::target::unified_memory_compiled()) {
    std::memset(d_dst, 0, bytes);
    return true;
  }
  GpuGraphBackend *be = (backend_ != nullptr) ? backend_ : active_backend();
  return (be != nullptr && be->is_available()) && be->memset_d8_async(d_dst, 0u, bytes);
#endif
}

bool MorayWavefrontGraph::sync_stream() noexcept {
#if !defined(ENZO_GPU_GRAPHS)
  return true;
#else
  GpuGraphBackend *be = (backend_ != nullptr) ? backend_ : active_backend();
  if (be == nullptr || !be->is_available()) {
    return true;
  }
  return be->sync();
#endif
}

void MorayWavefrontGraph::invalidate() noexcept {
  if (backend_ != nullptr && exec_) {
    backend_->destroy_exec(exec_);
    exec_ = GraphExecHandle{};
  }
  graph_ready_ = false;
  key_ = MorayGraphKey{};
  pack_opt_.reset();
}

void MorayWavefrontGraph::shutdown() noexcept {
  invalidate();
  const auto bindings = kernel_bindings();
  loader_.unload(backend_, bindings.data(), bindings.size());
  backend_ = nullptr;
  initialized_ = false;
}

bool MorayWavefrontGraph::ensure_graph_built([[maybe_unused]] const MorayGraphLaunchConfig &cfg) {
#if !defined(ENZO_GPU_GRAPHS)
  return false;
#else
  if (!initialized_ || backend_ == nullptr || cfg.d_prm == nullptr || cfg.d_grid_ctx == nullptr) {
    return false;
  }
  const int burst = (cfg.burst_hops > 0) ? cfg.burst_hops : 16;
  const int num_sms = std::max(1, enzo::device_pool::query_device_multiprocessor_count());
  const int default_blocks = (cfg.mode == MorayKernelMode::kIonizingGeneral)
                                 ? (2 * num_sms)
                                 : ((cfg.mode == MorayKernelMode::kIonizingSra ||
                                     cfg.mode == MorayKernelMode::kIonizingSraNoSeg)
                                        ? (10 * num_sms)
                                        : (4 * num_sms));
  const int while_blocks = (cfg.cuda_while_blocks > 0) ? cfg.cuda_while_blocks : default_blocks;
  // Key ONLY on structural graph shape (`mode`, `burst_hops`, `cuda_while_blocks`):
  // all live runtime pointers (`d_prm`, `d_grid_ctx`, `PhotonSoAView[5]`, touched/need/rseg)
  // are refreshed into persistent `pack_opt_` via a single ~1 KiB async H2D before launch,
  // giving ~99% graph cache hit rate across EvolvePhotons calls and RebuildHierarchy epochs!
  MorayGraphKey want{};
  want.mode = cfg.mode;
  want.burst_hops = burst;
  want.cuda_while_blocks = while_blocks;

  if (graph_ready_ && key_ == want && exec_) {
    std::lock_guard<std::mutex> lock(moray_stats_mutex());
    ++moray_stats().hits;
    return true;
  }

  {
    std::lock_guard<std::mutex> lock(moray_stats_mutex());
    ++moray_stats().misses;
  }
  invalidate();

  auto &pk = pack_opt_.emplace();
  sl_state_ = pk.reserve<DeviceMorayState>(1);
  sl_bind_ = pk.reserve<DeviceMorayBindings>(1);
  sl_views_ = pk.reserve<DeviceMorayViews>(1);
  sl_gc_ = pk.reserve<IndirectGroupCount>(1);
  pk.allocate();
  pk.zero_in(sl_state_);
  pk.zero_in(sl_bind_);
  pk.zero_in(sl_views_);
  pk.zero_in(sl_gc_);
  pk.upload(0, enzo::target::FieldGroupIndex::kCount);

  DeviceMorayState *d_state = pk.device_ptr(sl_state_);
  const DeviceMorayBindings *d_bind = pk.device_ptr(sl_bind_);
  const DeviceMorayViews *d_views = pk.device_ptr(sl_views_);
  IndirectGroupCount *d_gc = pk.device_ptr(sl_gc_);

  KernelHandle k_hop = k_hop_hi_only_;
  std::uint32_t hop_blk = 64u;
  if (cfg.mode == MorayKernelMode::kIonizingSra) {
    k_hop = k_hop_ion_sra_;
    hop_blk = 64u;
  } else if (cfg.mode == MorayKernelMode::kIonizingSraNoSeg) {
    k_hop = k_hop_ion_sra_noseg_;
    hop_blk = 64u;
  } else if (cfg.mode == MorayKernelMode::kIonizingGeneral) {
    k_hop = k_hop_ion_gen_;
    hop_blk = 128u;
  }

  GraphHandle graph{};
  if (!backend_->create_graph(graph)) {
    invalidate();
    return false;
  }

  GraphRecorder rec(backend_, graph);
  constexpr Dim3 kOne{1u, 1u, 1u};
  if (backend_->supports_conditional_nodes() && k_ctrl_cond_) {
    // Tier A (NVIDIA CUDA 12.4+): pre-check -> hardware CU_GRAPH_COND_TYPE_WHILE [hop -> ctrl].
    CondHandle while_cond{};
    if (!backend_->create_conditional_handle(graph, 0u, while_cond)) {
      rec.fail();
    }
    const std::uint64_t wh_val = while_cond.value;
    rec.add_kernel(k_ctrl_cond_, kOne, kOne, 0u, d_state, wh_val);
    GraphRecorder body = rec.add_while_node(while_cond);
    const std::uint32_t gblk = static_cast<std::uint32_t>(while_blocks);
    body.add_kernel(k_hop, Dim3{gblk, 1u, 1u}, Dim3{hop_blk, 1u, 1u}, 0u, d_state, d_bind, d_views);
    body.add_kernel(k_ctrl_cond_, kOne, kOne, 0u, d_state, wh_val);
    if (!body.ok()) {
      rec.fail();
    }
  } else if (backend_->supports_indirect_dispatch()) {
    // Tier B+ (Intel Level Zero): K-hop hardware-indirect burst graph!
    const std::int32_t kNormal = 0;
    const std::int32_t kFinalize = 1;
    for (int h = 0; rec.ok() && h < burst; ++h) {
      rec.add_kernel(k_ctrl_indirect_, kOne, kOne, 0u, d_state, d_gc, kNormal);
      rec.add_indirect_kernel(k_hop, d_gc, Dim3{64u, 1u, 1u}, 0u, d_state, d_bind, d_views);
    }
    // Final trailing control tick commits hop `burst - 1` and resets `started = 0`.
    rec.add_kernel(k_ctrl_indirect_, kOne, kOne, 0u, d_state, d_gc, kFinalize);
  } else {
    // Tier B (AMD ROCm/HIP / fixed-grid fallback): predicated K-hop burst graph!
    const std::int32_t kNormal = 0;
    const std::int32_t kFinalize = 1;
    const std::uint32_t gblk = static_cast<std::uint32_t>(while_blocks);
    for (int h = 0; rec.ok() && h < burst; ++h) {
      rec.add_kernel(k_ctrl_indirect_, kOne, kOne, 0u, d_state, d_gc, kNormal);
      rec.add_kernel(k_hop, Dim3{gblk, 1u, 1u}, Dim3{hop_blk, 1u, 1u}, 0u, d_state, d_bind,
                     d_views);
    }
    rec.add_kernel(k_ctrl_indirect_, kOne, kOne, 0u, d_state, d_gc, kFinalize);
  }

  bool ok = rec.ok();
  if (ok) {
    ok = backend_->instantiate(graph, exec_);
  }
  backend_->destroy_graph(graph);
  if (!ok) {
    invalidate();
    return false;
  }

  key_ = want;
  graph_ready_ = true;
  return true;
#endif
}

MorayGraphRunResult MorayWavefrontGraph::run_wavefront_hops(
    [[maybe_unused]] const MorayGraphLaunchConfig &cfg, [[maybe_unused]] DeviceMorayState &io_state,
    [[maybe_unused]] int max_launches) {
  MorayGraphRunResult res{};
#if !defined(ENZO_GPU_GRAPHS)
  return res;
#else
  std::lock_guard<std::mutex> op_lock(moray_evict_mutex());
  if (!ensure_ready() || !ensure_graph_built(cfg) || !pack_opt_.has_value()) {
    return res;
  }
  auto &pk = *pack_opt_;
  const int hops_before = io_state.hop_count;
  io_state.bailout_mask = kMorayBailoutNone;
  io_state.started = 0;

  pk.copy_in_scalar(sl_state_, io_state);
  DeviceMorayBindings h_bind{};
  h_bind.d_prm = cfg.d_prm;
  h_bind.d_grid_ctx = cfg.d_grid_ctx;
  h_bind.d_grid_touched = cfg.d_grid_touched;
  h_bind.d_need_grid = cfg.d_need_grid;
  h_bind.d_grid_ray_segments = cfg.d_grid_ray_segments;
  pk.copy_in_scalar(sl_bind_, h_bind);
  auto to_const_view = [](const PhotonSoAView &v) noexcept -> PhotonSoAConstView {
    return PhotonSoAConstView{v.Photons,
                              v.Radius,
                              v.SourcePositionX,
                              v.SourcePositionY,
                              v.SourcePositionZ,
                              v.ipix,
                              v.level,
                              v.Type,
                              v.Energy,
                              v.CrossSection,
                              v.ColumnDensity,
                              v.SourcePositionDiff,
                              v.EmissionTimeInterval,
                              v.EmissionTime,
                              v.CurrentTime,
                              v.SuperSourceID,
                              v.GridFlatID};
  };
  DeviceMorayViews *h_views = pk.host_ptr(sl_views_);
  h_views->cur_cv[0] = to_const_view(cfg.q0_view);
  h_views->cur_cv[1] = to_const_view(cfg.q1_view);
  h_views->v[0] = cfg.q0_view;
  h_views->v[1] = cfg.q1_view;
  h_views->v[2] = cfg.remote_view;
  h_views->v[3] = cfg.finished_view;
  h_views->v[4] = cfg.paused_view;
  const std::size_t upload_bytes = sl_views_.offset + sl_views_.bytes;
  if (enzo::target::unified_memory_compiled() ||
      !backend_->memcpy_h2d_async(pk.device_base(), pk.host_base(), upload_bytes)) {
    pk.upload(0, enzo::target::FieldGroupIndex::kCount);
  }

  const int lim = (max_launches > 0) ? max_launches : 16;
  DeviceMorayState *const h_state = pk.host_ptr(sl_state_);
  const DeviceMorayState *const d_state = pk.device_ptr(sl_state_);
  for (int li = 0; li < lim; ++li) {
    if (!backend_->launch(exec_)) {
      return res;
    }
    const bool async_d2h = !enzo::target::unified_memory_compiled() &&
                           backend_->memcpy_d2h_async(h_state, d_state, sizeof(DeviceMorayState));
    if (!backend_->sync()) {
      return res;
    }
    ++res.graph_launches;
    io_state = async_d2h ? *h_state
                         : pk.download_scalar(sl_state_, 0, enzo::target::FieldGroupIndex::kCount);
    if (io_state.bailout_mask != kMorayBailoutNone) {
      break;
    }
  }

  if (io_state.bailout_mask == kMorayBailoutNone) {
    io_state.bailout_mask = kMorayBailoutMaxHops;
  }
  res.ok = true;
  res.bailout_mask = io_state.bailout_mask;
  res.hops_executed = io_state.hop_count - hops_before;
  {
    std::lock_guard<std::mutex> lock(moray_stats_mutex());
    auto &st = moray_stats();
    st.launches += static_cast<std::uint64_t>(res.graph_launches);
    st.hops += static_cast<std::uint64_t>(res.hops_executed);
    if ((res.bailout_mask & kMorayBailoutDone) != 0u) {
      ++st.bail_done;
    }
    if ((res.bailout_mask & kMorayBailoutNeedGrid) != 0u) {
      ++st.bail_need_grid;
    }
    if ((res.bailout_mask & kMorayBailoutCapacity) != 0u) {
      ++st.bail_cap;
    }
    if ((res.bailout_mask & kMorayBailoutPausedFlush) != 0u) {
      ++st.bail_paused;
    }
    if ((res.bailout_mask & kMorayBailoutMaxHops) != 0u) {
      ++st.bail_max_hops;
    }
  }
  return res;
#endif
}

bool MorayWavefrontGraph::try_regrid_paused(
    [[maybe_unused]] const enzo_rt::MorayStepParams *d_prm,
    [[maybe_unused]] const enzo_rt::RTDeviceGridCtx *d_grid_ctx,
    [[maybe_unused]] PhotonSoAView paused_v, [[maybe_unused]] std::int32_t n_begin,
    [[maybe_unused]] std::int32_t n_end, [[maybe_unused]] std::int32_t *d_counters,
    [[maybe_unused]] bool do_sync) {
#if !defined(ENZO_GPU_GRAPHS)
  return false;
#else
  const std::int32_t count = n_end - n_begin;
  if (count <= 0) {
    return true;
  }
  if (!ensure_ready()) {
    return false;
  }
  if (!launch_typed(backend_, k_regrid_paused_, make_grid_1d(static_cast<std::size_t>(count), 256u),
                    Dim3{256u, 1u, 1u}, 0u, d_prm, d_grid_ctx, paused_v, n_begin, count,
                    d_counters)) {
    return false;
  }
  if (do_sync && !async_pipeline_enabled() && !backend_->sync()) {
    return false;
  }
  {
    std::lock_guard<std::mutex> lock(moray_stats_mutex());
    ++moray_stats().aux_regrid;
  }
  return true;
#endif
}

bool MorayWavefrontGraph::try_hash_accum_paused(
    [[maybe_unused]] PhotonSoAConstView paused_cv, [[maybe_unused]] std::int32_t chunk_beg,
    [[maybe_unused]] std::int32_t chunk_len, [[maybe_unused]] std::int32_t hash_mask,
    [[maybe_unused]] std::int32_t *d_head_ray, [[maybe_unused]] std::int32_t *d_touched_slots,
    [[maybe_unused]] double *d_sum_photons, [[maybe_unused]] double *d_sum_w_edti,
    [[maybe_unused]] double *d_sum_w_col, [[maybe_unused]] std::int32_t *d_counts,
    [[maybe_unused]] std::int32_t *h_counts_pinned, [[maybe_unused]] std::uint8_t *d_ready_mask,
    [[maybe_unused]] const std::uint8_t *h_mask_upload,
    [[maybe_unused]] std::size_t mask_upload_bytes, [[maybe_unused]] std::int32_t ss_count,
    [[maybe_unused]] PhotonSoAView unready_v, [[maybe_unused]] std::int32_t unready_cap) {
#if !defined(ENZO_GPU_GRAPHS)
  return false;
#else
  if (chunk_len <= 0 || !ensure_ready()) {
    return false;
  }
  if (!stage_h2d_if_needed(backend_, d_ready_mask, h_mask_upload, mask_upload_bytes) ||
      !stage_h2d_if_needed(backend_, d_counts, h_counts_pinned, 2u * sizeof(std::int32_t))) {
    return false;
  }
  const std::uint8_t *d_mask_cptr = d_ready_mask;
  if (!launch_typed(backend_, k_hash_accum_paused_,
                    make_grid_1d(static_cast<std::size_t>(chunk_len), 256u), Dim3{256u, 1u, 1u}, 0u,
                    paused_cv, chunk_beg, chunk_len, hash_mask, d_head_ray, d_touched_slots,
                    d_sum_photons, d_sum_w_edti, d_sum_w_col, d_counts, d_mask_cptr, ss_count,
                    unready_v, unready_cap)) {
    backend_->sync();
    return false;
  }
  if (!stage_d2h_if_needed(backend_, h_counts_pinned, d_counts, 2u * sizeof(std::int32_t))) {
    backend_->sync();
    return false;
  }
  if (!finish_direct_launch(backend_, true)) {
    return false;
  }
  {
    std::lock_guard<std::mutex> lock(moray_stats_mutex());
    ++moray_stats().aux_hash;
  }
  return true;
#endif
}

bool MorayWavefrontGraph::try_compact_merged(
    [[maybe_unused]] PhotonSoAConstView paused_cv, [[maybe_unused]] PhotonSoAView out_v,
    [[maybe_unused]] std::int32_t out_offset, [[maybe_unused]] std::int32_t n_unique,
    [[maybe_unused]] const std::int32_t *d_touched_slots, [[maybe_unused]] std::int32_t *d_head_ray,
    [[maybe_unused]] double *d_sum_photons, [[maybe_unused]] double *d_sum_w_edti,
    [[maybe_unused]] double *d_sum_w_col, [[maybe_unused]] const std::int32_t *d_ss_parent,
    [[maybe_unused]] const std::uint8_t *d_ss_valid, [[maybe_unused]] std::int32_t ss_count,
    [[maybe_unused]] bool advance_parent_sid, [[maybe_unused]] bool do_sync) {
#if !defined(ENZO_GPU_GRAPHS)
  return false;
#else
  if (n_unique <= 0) {
    return true;
  }
  if (!ensure_ready()) {
    return false;
  }
  const std::int32_t adv_flag = advance_parent_sid ? 1 : 0;
  if (!launch_typed(backend_, k_compact_merged_,
                    make_grid_1d(static_cast<std::size_t>(n_unique), 256u), Dim3{256u, 1u, 1u}, 0u,
                    paused_cv, out_v, out_offset, n_unique, d_touched_slots, d_head_ray,
                    d_sum_photons, d_sum_w_edti, d_sum_w_col, d_ss_parent, d_ss_valid, ss_count,
                    adv_flag)) {
    return false;
  }
  if (do_sync && !async_pipeline_enabled() && !backend_->sync()) {
    return false;
  }
  {
    std::lock_guard<std::mutex> lock(moray_stats_mutex());
    ++moray_stats().aux_compact;
  }
  return true;
#endif
}

bool MorayWavefrontGraph::try_hash_and_compact_paused(
    [[maybe_unused]] PhotonSoAConstView paused_cv, [[maybe_unused]] std::int32_t chunk_beg,
    [[maybe_unused]] std::int32_t chunk_len, [[maybe_unused]] std::int32_t hash_mask,
    [[maybe_unused]] std::int32_t *d_head_ray, [[maybe_unused]] std::int32_t *d_touched_slots,
    [[maybe_unused]] double *d_sum_photons, [[maybe_unused]] double *d_sum_w_edti,
    [[maybe_unused]] double *d_sum_w_col, [[maybe_unused]] std::int32_t *d_counts,
    [[maybe_unused]] std::int32_t *h_counts_pinned, [[maybe_unused]] std::uint8_t *d_ready_mask,
    [[maybe_unused]] const std::uint8_t *h_mask_upload,
    [[maybe_unused]] std::size_t mask_upload_bytes, [[maybe_unused]] std::int32_t ss_count,
    [[maybe_unused]] PhotonSoAView unready_v, [[maybe_unused]] std::int32_t unready_cap,
    [[maybe_unused]] PhotonSoAView out_v, [[maybe_unused]] std::int32_t out_offset,
    [[maybe_unused]] const std::int32_t *d_ss_parent,
    [[maybe_unused]] const std::uint8_t *d_ss_valid, [[maybe_unused]] bool advance_parent_sid) {
#if !defined(ENZO_GPU_GRAPHS)
  return false;
#else
  if (chunk_len <= 0 || !ensure_ready() || !k_hash_accum_paused_ || !k_compact_merged_ind_) {
    return false;
  }
  if (!stage_h2d_if_needed(backend_, d_ready_mask, h_mask_upload, mask_upload_bytes) ||
      !stage_h2d_if_needed(backend_, d_counts, h_counts_pinned, 2u * sizeof(std::int32_t))) {
    return false;
  }
  const Dim3 grid_hash = make_grid_1d(static_cast<std::size_t>(chunk_len), 256u);
  const std::uint8_t *d_mask_cptr = d_ready_mask;
  if (!launch_typed(backend_, k_hash_accum_paused_, grid_hash, Dim3{256u, 1u, 1u}, 0u, paused_cv,
                    chunk_beg, chunk_len, hash_mask, d_head_ray, d_touched_slots, d_sum_photons,
                    d_sum_w_edti, d_sum_w_col, d_counts, d_mask_cptr, ss_count, unready_v,
                    unready_cap)) {
    backend_->sync();
    return false;
  }
  const int num_sms = std::max(1, enzo::device_pool::query_device_multiprocessor_count());
  const std::uint32_t gx_cmp =
      std::min<std::uint32_t>(grid_hash.x, static_cast<std::uint32_t>(num_sms) * 4u);
  const std::int32_t adv_flag = advance_parent_sid ? 1 : 0;
  const std::int32_t *d_counts_cptr = d_counts;
  if (!launch_typed(backend_, k_compact_merged_ind_, Dim3{gx_cmp, 1u, 1u}, Dim3{256u, 1u, 1u}, 0u,
                    paused_cv, out_v, out_offset, d_counts_cptr, d_touched_slots, d_head_ray,
                    d_sum_photons, d_sum_w_edti, d_sum_w_col, d_ss_parent, d_ss_valid, ss_count,
                    adv_flag)) {
    backend_->sync();
    return false;
  }
  if (!stage_d2h_if_needed(backend_, h_counts_pinned, d_counts, 2u * sizeof(std::int32_t))) {
    backend_->sync();
    return false;
  }
  if (!finish_direct_launch(backend_, true)) {
    return false;
  }
  {
    std::lock_guard<std::mutex> lock(moray_stats_mutex());
    ++moray_stats().aux_hash;
    ++moray_stats().aux_compact;
  }
  return true;
#endif
}

bool MorayWavefrontGraph::try_frontier_merge_paused(
    [[maybe_unused]] PhotonSoAConstView paused_cv, [[maybe_unused]] std::int32_t n_paused,
    [[maybe_unused]] std::int32_t hash_mask, [[maybe_unused]] std::int32_t *d_head_ray,
    [[maybe_unused]] std::int32_t *d_touched_slots, [[maybe_unused]] double *d_sum_photons,
    [[maybe_unused]] double *d_sum_w_edti, [[maybe_unused]] double *d_sum_w_col,
    [[maybe_unused]] std::int32_t *d_counts, [[maybe_unused]] std::int32_t *h_counts_pinned,
    [[maybe_unused]] std::int32_t *d_ss_hist, [[maybe_unused]] std::uint8_t *d_ready_mask,
    [[maybe_unused]] std::int32_t ss_count, [[maybe_unused]] PhotonSoAView unready_v,
    [[maybe_unused]] std::int32_t unready_cap, [[maybe_unused]] PhotonSoAView out_v,
    [[maybe_unused]] std::int32_t out_offset, [[maybe_unused]] const std::int32_t *d_ss_parent,
    [[maybe_unused]] const std::uint8_t *d_ss_valid) {
#if !defined(ENZO_GPU_GRAPHS)
  return false;
#else
  if (n_paused <= 0 || ss_count <= 0 || d_ss_hist == nullptr || d_ready_mask == nullptr ||
      d_ss_parent == nullptr || d_ss_valid == nullptr || !ensure_ready()) {
    return false;
  }
  if (!k_ss_hist_ || !k_frontier_ready_ || !k_hash_accum_paused_ || !k_compact_merged_ind_) {
    return false;
  }
  const bool discrete = !enzo::target::unified_memory_compiled();
  const std::size_t hbytes = static_cast<std::size_t>(2 * ss_count) * sizeof(std::int32_t);
  if (discrete) {
    if (!backend_->memset_d8_async(d_ss_hist, 0u, hbytes) ||
        !backend_->memset_d8_async(d_counts, 0u, 2u * sizeof(std::int32_t))) {
      return false;
    }
  } else {
    std::memset(d_ss_hist, 0, hbytes);
    d_counts[0] = 0;
    d_counts[1] = 0;
  }
  // 1. Histogram paused SuperSourceIDs into d_ss_hist[0..ss_count-1].
  const std::int32_t *d_ssid = paused_cv.SuperSourceID;
  const Dim3 grid_rays = make_grid_1d(static_cast<std::size_t>(n_paused), 256u);
  constexpr Dim3 kBlk256{256u, 1u, 1u};
  if (!launch_typed(backend_, k_ss_hist_, grid_rays, kBlk256, 0u, d_ssid, n_paused, ss_count,
                    d_ss_hist)) {
    backend_->sync();
    return false;
  }
  // 2. Compute frontier-ready SuperSource mask in VRAM (using d_ss_hist[ss_count..2*ss_count-1]).
  if (!launch_typed(backend_, k_frontier_ready_, Dim3{1u, 1u, 1u}, kBlk256, 0u, d_ss_hist,
                    d_ss_parent, d_ss_valid, d_ready_mask, ss_count)) {
    backend_->sync();
    return false;
  }
  // 3. Hash-accumulate ready paused rays and compact into out_v (indirect count from d_counts[0]).
  const std::int32_t chunk_beg = 0;
  const std::uint8_t *d_mask_cptr = d_ready_mask;
  if (!launch_typed(backend_, k_hash_accum_paused_, grid_rays, kBlk256, 0u, paused_cv, chunk_beg,
                    n_paused, hash_mask, d_head_ray, d_touched_slots, d_sum_photons, d_sum_w_edti,
                    d_sum_w_col, d_counts, d_mask_cptr, ss_count, unready_v, unready_cap)) {
    backend_->sync();
    return false;
  }
  const int num_sms = std::max(1, enzo::device_pool::query_device_multiprocessor_count());
  const std::uint32_t gx_cmp =
      std::min<std::uint32_t>(grid_rays.x, static_cast<std::uint32_t>(num_sms) * 4u);
  const std::int32_t adv_flag = 1;
  const std::int32_t *d_counts_cptr = d_counts;
  if (!launch_typed(backend_, k_compact_merged_ind_, Dim3{gx_cmp, 1u, 1u}, kBlk256, 0u, paused_cv,
                    out_v, out_offset, d_counts_cptr, d_touched_slots, d_head_ray, d_sum_photons,
                    d_sum_w_edti, d_sum_w_col, d_ss_parent, d_ss_valid, ss_count, adv_flag)) {
    backend_->sync();
    return false;
  }
  if (!stage_d2h_if_needed(backend_, h_counts_pinned, d_counts, 2u * sizeof(std::int32_t))) {
    backend_->sync();
    return false;
  }
  if (!finish_direct_launch(backend_, true)) {
    return false;
  }
  if (!discrete && h_counts_pinned != nullptr) {
    h_counts_pinned[0] = d_counts[0];
    h_counts_pinned[1] = d_counts[1];
  }
  {
    std::lock_guard<std::mutex> lock(moray_stats_mutex());
    ++moray_stats().aux_sshist;
    ++moray_stats().aux_hash;
    ++moray_stats().aux_compact;
  }
  return true;
#endif
}

bool MorayWavefrontGraph::try_ss_hist([[maybe_unused]] PhotonSoAConstView q_v,
                                      [[maybe_unused]] std::int32_t n_rays,
                                      [[maybe_unused]] std::int32_t n_ss,
                                      [[maybe_unused]] std::int32_t *d_hist,
                                      [[maybe_unused]] std::int32_t *h_hist_pinned) {
#if !defined(ENZO_GPU_GRAPHS)
  return false;
#else
  if (n_rays <= 0 || n_ss <= 0 || d_hist == nullptr || h_hist_pinned == nullptr ||
      !ensure_ready()) {
    return false;
  }
  const std::size_t hbytes = static_cast<std::size_t>(n_ss) * sizeof(std::int32_t);
  const bool discrete = !enzo::target::unified_memory_compiled();
  if (discrete && !backend_->memset_d8_async(d_hist, 0u, hbytes)) {
    if (!backend_->memcpy_h2d_async(d_hist, h_hist_pinned, hbytes)) {
      return false;
    }
  }
  const std::int32_t *d_ssid = q_v.SuperSourceID;
  if (!launch_typed(backend_, k_ss_hist_, make_grid_1d(static_cast<std::size_t>(n_rays), 256u),
                    Dim3{256u, 1u, 1u}, 0u, d_ssid, n_rays, n_ss, d_hist)) {
    backend_->sync();
    return false;
  }
  if (!stage_d2h_if_needed(backend_, h_hist_pinned, d_hist, hbytes)) {
    backend_->sync();
    return false;
  }
  if (!finish_direct_launch(backend_, true)) {
    return false;
  }
  {
    std::lock_guard<std::mutex> lock(moray_stats_mutex());
    ++moray_stats().aux_sshist;
  }
  return true;
#endif
}

bool MorayWavefrontGraph::try_ss_hist_pair([[maybe_unused]] PhotonSoAConstView act_v,
                                           [[maybe_unused]] std::int32_t n_act,
                                           [[maybe_unused]] PhotonSoAConstView pau_v,
                                           [[maybe_unused]] std::int32_t n_pau,
                                           [[maybe_unused]] std::int32_t n_ss,
                                           [[maybe_unused]] std::int32_t *d_hist,
                                           [[maybe_unused]] std::int32_t *h_hist_pinned) {
#if !defined(ENZO_GPU_GRAPHS)
  return false;
#else
  const std::int32_t total = n_act + n_pau;
  if (total <= 0 || n_ss <= 0 || d_hist == nullptr || h_hist_pinned == nullptr || !ensure_ready()) {
    return false;
  }
  const std::size_t hbytes = static_cast<std::size_t>(2 * n_ss) * sizeof(std::int32_t);
  const bool discrete = !enzo::target::unified_memory_compiled();
  if (discrete && !backend_->memset_d8_async(d_hist, 0u, hbytes)) {
    if (!backend_->memcpy_h2d_async(d_hist, h_hist_pinned, hbytes)) {
      return false;
    }
  }
  const std::int32_t *d_act_sid = act_v.SuperSourceID;
  const std::int32_t *d_pau_sid = pau_v.SuperSourceID;
  if (!launch_typed(backend_, k_ss_hist_pair_, make_grid_1d(static_cast<std::size_t>(total), 256u),
                    Dim3{256u, 1u, 1u}, 0u, d_act_sid, n_act, d_pau_sid, n_ss, total, d_hist)) {
    backend_->sync();
    return false;
  }
  if (!stage_d2h_if_needed(backend_, h_hist_pinned, d_hist, hbytes)) {
    backend_->sync();
    return false;
  }
  if (!finish_direct_launch(backend_, true)) {
    return false;
  }
  {
    std::lock_guard<std::mutex> lock(moray_stats_mutex());
    ++moray_stats().aux_sshist;
  }
  return true;
#endif
}

bool MorayWavefrontGraph::try_copy_slots([[maybe_unused]] PhotonSoAView dst_v,
                                         [[maybe_unused]] std::int32_t dst_off,
                                         [[maybe_unused]] PhotonSoAConstView src_v,
                                         [[maybe_unused]] std::int32_t count,
                                         [[maybe_unused]] bool do_sync) {
#if !defined(ENZO_GPU_GRAPHS)
  return false;
#else
  if (count <= 0) {
    return true;
  }
  if (!ensure_ready()) {
    return false;
  }
  if (!launch_typed(backend_, k_copy_slots_, make_grid_1d(static_cast<std::size_t>(count), 256u),
                    Dim3{256u, 1u, 1u}, 0u, dst_v, dst_off, src_v, count)) {
    return false;
  }
  if (do_sync && !async_pipeline_enabled() && !backend_->sync()) {
    return false;
  }
  return true;
#endif
}

bool MorayWavefrontGraph::try_zero_rt_vec16(
    [[maybe_unused]] void *d_stage, [[maybe_unused]] const void *h_stage,
    [[maybe_unused]] std::size_t h2d_bytes,
    [[maybe_unused]] const enzo::rt::detail::RTZeroGridJob *d_jobs,
    [[maybe_unused]] const std::int32_t *d_toffs, [[maybe_unused]] std::int32_t n_jobs,
    [[maybe_unused]] std::int32_t total_tiles, [[maybe_unused]] bool do_sync) {
#if !defined(ENZO_GPU_GRAPHS)
  return false;
#else
  if (n_jobs <= 0 || total_tiles <= 0) {
    return true;
  }
  if (d_jobs == nullptr || d_toffs == nullptr || !ensure_ready()) {
    return false;
  }
  if (!stage_h2d_if_needed(backend_, d_stage, h_stage, h2d_bytes)) {
    return false;
  }
  if (!launch_typed(backend_, k_rt_zero_vec16_,
                    make_grid_1d(static_cast<std::size_t>(total_tiles), 4u), Dim3{256u, 1u, 1u}, 0u,
                    d_jobs, d_toffs, n_jobs, total_tiles)) {
    return false;
  }
  if (do_sync && !async_pipeline_enabled() && !backend_->sync()) {
    return false;
  }
  {
    std::lock_guard<std::mutex> lock(moray_stats_mutex());
    ++moray_stats().aux_zero_rt;
  }
  return true;
#endif
}

bool MorayWavefrontGraph::try_finalize_rt_slim(
    [[maybe_unused]] void *d_stage, [[maybe_unused]] const void *h_stage,
    [[maybe_unused]] std::size_t h2d_bytes,
    [[maybe_unused]] const enzo::rt::detail::RTFinalizeSlimDesc *d_descs,
    [[maybe_unused]] const std::int32_t *d_toffs, [[maybe_unused]] enzo::Real *d_hi_max,
    [[maybe_unused]] enzo::Real *h_hi_max_pinned, [[maybe_unused]] std::size_t hi_max_bytes,
    [[maybe_unused]] std::int32_t n_grids, [[maybe_unused]] std::int32_t total_tiles) {
#if !defined(ENZO_GPU_GRAPHS)
  return false;
#else
  if (n_grids <= 0 || total_tiles <= 0) {
    return true;
  }
  if (d_descs == nullptr || d_toffs == nullptr || !ensure_ready()) {
    return false;
  }
  if (!stage_h2d_if_needed(backend_, d_stage, h_stage, h2d_bytes)) {
    return false;
  }
  if (!launch_typed(backend_, k_rt_finalize_slim_,
                    make_grid_1d(static_cast<std::size_t>(total_tiles), 4u), Dim3{256u, 1u, 1u}, 0u,
                    d_descs, d_toffs, d_hi_max, n_grids, total_tiles)) {
    backend_->sync();
    return false;
  }
  const bool need_d2h = (hi_max_bytes > 0 && d_hi_max != nullptr && h_hi_max_pinned != nullptr);
  if (need_d2h && !stage_d2h_if_needed(backend_, h_hi_max_pinned, d_hi_max, hi_max_bytes)) {
    backend_->sync();
    return false;
  }
  if (!finish_direct_launch(backend_, need_d2h)) {
    return false;
  }
  {
    std::lock_guard<std::mutex> lock(moray_stats_mutex());
    ++moray_stats().aux_fin_rt;
  }
  return true;
#endif
}

bool MorayWavefrontGraph::try_lw_octree_rel_x4(
    [[maybe_unused]] void *d_stage, [[maybe_unused]] const void *h_stage,
    [[maybe_unused]] std::size_t h2d_bytes,
    [[maybe_unused]] const enzo::rt::lw_dev::LWGridDesc *d_grids,
    [[maybe_unused]] const enzo::rt::lw_dev::LWGpuGridBox *d_boxes,
    [[maybe_unused]] const std::int32_t *d_toffs_x4, [[maybe_unused]] const std::uint8_t *d_ow,
    [[maybe_unused]] const enzo::rt::lw_dev::LETGpuOctreeNode *d_nodes,
    [[maybe_unused]] const enzo::rt::lw_dev::LWStarDesc *d_unique,
    [[maybe_unused]] enzo::rt::lw_dev::LWGpuRelProxy *d_rel,
    [[maybe_unused]] std::int32_t *d_proxy_cnts, [[maybe_unused]] std::int32_t n_grids,
    [[maybe_unused]] std::int32_t total_tiles_x4, [[maybe_unused]] std::int32_t mpg_i32,
    [[maybe_unused]] enzo::Coord dw0, [[maybe_unused]] enzo::Coord dw1,
    [[maybe_unused]] enzo::Coord dw2, [[maybe_unused]] std::uint8_t p0,
    [[maybe_unused]] std::uint8_t p1, [[maybe_unused]] std::uint8_t p2,
    [[maybe_unused]] double theta_sq, [[maybe_unused]] float dil_r2_f) {
#if !defined(ENZO_GPU_GRAPHS)
  return false;
#else
  if (n_grids <= 0 || total_tiles_x4 <= 0 || d_grids == nullptr || d_boxes == nullptr ||
      d_toffs_x4 == nullptr || d_nodes == nullptr || d_unique == nullptr || d_rel == nullptr ||
      d_proxy_cnts == nullptr || !ensure_ready()) {
    return false;
  }
  if (!stage_h2d_if_needed(backend_, d_stage, h_stage, h2d_bytes)) {
    return false;
  }
  constexpr Dim3 kBlk256{256u, 1u, 1u};
  if (!launch_typed(backend_, k_lw_octree_walk_,
                    make_grid_1d(static_cast<std::size_t>(n_grids), 256u), kBlk256, 0u, d_grids,
                    d_boxes, d_nodes, d_unique, d_rel, d_proxy_cnts, n_grids, mpg_i32, dw0, dw1,
                    dw2, p0, p1, p2, theta_sq)) {
    backend_->sync();
    return false;
  }
  const float dw0_f = static_cast<float>(dw0);
  const float dw1_f = static_cast<float>(dw1);
  const float dw2_f = static_cast<float>(dw2);
  if (!launch_typed(backend_, k_lw_eval_rel_x4_,
                    Dim3{static_cast<std::uint32_t>(total_tiles_x4), 1u, 1u}, kBlk256, 0u, d_grids,
                    d_toffs_x4, d_ow, d_rel, d_proxy_cnts, n_grids, total_tiles_x4, mpg_i32,
                    dil_r2_f, dw0_f, dw1_f, dw2_f, p0, p1, p2)) {
    backend_->sync();
    return false;
  }
  if (!finish_direct_launch(backend_, false)) {
    return false;
  }
  {
    std::lock_guard<std::mutex> lock(moray_stats_mutex());
    ++moray_stats().aux_lw_oct;
  }
  return true;
#endif
}

MorayGraphStats get_moray_graph_stats(bool reset) noexcept {
  std::lock_guard<std::mutex> lock(moray_stats_mutex());
  MorayGraphStats out = moray_stats();
  if (reset) {
    moray_stats() = MorayGraphStats{};
  }
  return out;
}

void record_moray_non_hi_skip() noexcept {
  ensure_moray_lifecycle_registered();
  std::lock_guard<std::mutex> lock(moray_stats_mutex());
  ++moray_stats().non_hi_skips;
}

MorayWavefrontGraph &global_moray_wavefront_graph() noexcept {
  ensure_moray_lifecycle_registered();
  return moray_holder().graph;
}

}  // namespace enzo::graph
