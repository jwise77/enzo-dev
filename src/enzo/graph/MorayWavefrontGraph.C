/***********************************************************************
/
/  MORAY RADIATIVE TRANSFER WAVEFRONT GPU COMMAND GRAPH IMPLEMENTATION
/
************************************************************************/

#include "graph/MorayWavefrontGraph.h"

#include <atomic>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <mutex>

#include "EnzoDevicePool.h"
#include "EnzoOpenMP.h"

namespace enzo::graph {

namespace {

std::mutex &moray_stats_mutex() noexcept {
  static std::mutex mtx;
  return mtx;
}

std::mutex &moray_evict_mutex() noexcept {
  static std::mutex mtx;
  return mtx;
}

MorayGraphStats &moray_stats() noexcept {
  static MorayGraphStats st{};
  return st;
}

}  // namespace

#if defined(ENZO_GPU_GRAPHS)
namespace blobs {
extern const unsigned char enzo_moray_blob[];
extern const std::size_t enzo_moray_blob_size;
}  // namespace blobs
#endif

bool MorayWavefrontGraph::init([[maybe_unused]] GpuGraphBackend *backend) {
  shutdown();
#if !defined(ENZO_GPU_GRAPHS)
  return false;
#else
  if (backend == nullptr || !backend->is_available() || blobs::enzo_moray_blob_size == 0) {
    return false;
  }
  backend_ = backend;
  if (!backend_->load_module(blobs::enzo_moray_blob, blobs::enzo_moray_blob_size, mod_moray_)) {
    shutdown();
    return false;
  }
  bool ok = true;
  ok &= backend_->get_kernel(mod_moray_, "enzo_moray_wavefront_hi_only_hop", k_hop_hi_only_);
  ok &= backend_->get_kernel(mod_moray_, "enzo_moray_wavefront_ionizing_sra_hop", k_hop_ion_sra_);
  ok &= backend_->get_kernel(mod_moray_, "enzo_moray_wavefront_ionizing_sra_noseg_hop",
                             k_hop_ion_sra_noseg_);
  ok &= backend_->get_kernel(mod_moray_, "enzo_moray_wavefront_ionizing_hop", k_hop_ion_gen_);
  ok &= backend_->get_kernel(mod_moray_, "enzo_moray_hop_control_indirect", k_ctrl_indirect_);
  if (backend_->supports_conditional_nodes()) {
    backend_->get_kernel(mod_moray_, "enzo_moray_hop_control_cond", k_ctrl_cond_);
  }
  if (!ok) {
    shutdown();
    return false;
  }
  initialized_ = true;
  return true;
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
  if (backend_ != nullptr) {
    if (k_hop_hi_only_) {
      backend_->destroy_kernel(k_hop_hi_only_);
      k_hop_hi_only_ = KernelHandle{};
    }
    if (k_hop_ion_sra_) {
      backend_->destroy_kernel(k_hop_ion_sra_);
      k_hop_ion_sra_ = KernelHandle{};
    }
    if (k_hop_ion_sra_noseg_) {
      backend_->destroy_kernel(k_hop_ion_sra_noseg_);
      k_hop_ion_sra_noseg_ = KernelHandle{};
    }
    if (k_hop_ion_gen_) {
      backend_->destroy_kernel(k_hop_ion_gen_);
      k_hop_ion_gen_ = KernelHandle{};
    }
    if (k_ctrl_indirect_) {
      backend_->destroy_kernel(k_ctrl_indirect_);
      k_ctrl_indirect_ = KernelHandle{};
    }
    if (k_ctrl_cond_) {
      backend_->destroy_kernel(k_ctrl_cond_);
      k_ctrl_cond_ = KernelHandle{};
    }
    if (mod_moray_) {
      backend_->unload_module(mod_moray_);
      mod_moray_ = ModuleHandle{};
    }
  }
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
  const int default_blocks =
      (cfg.mode == MorayKernelMode::kIonizingGeneral) ? (2 * num_sms) : (4 * num_sms);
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
    hop_blk = 128u;
  } else if (cfg.mode == MorayKernelMode::kIonizingSraNoSeg) {
    k_hop = k_hop_ion_sra_noseg_;
    hop_blk = 128u;
  } else if (cfg.mode == MorayKernelMode::kIonizingGeneral) {
    k_hop = k_hop_ion_gen_;
    hop_blk = 128u;
  }

  const KernelArg hop_args[] = {
      KernelArg::from(d_state),
      KernelArg::from(d_bind),
      KernelArg::from(d_views),
  };

  GraphHandle graph{};
  if (!backend_->create_graph(graph)) {
    invalidate();
    return false;
  }

  bool ok = true;
  if (backend_->supports_conditional_nodes() && k_ctrl_cond_) {
    // Tier A (NVIDIA CUDA 12.4+): pre-check -> hardware CU_GRAPH_COND_TYPE_WHILE [hop -> ctrl].
    CondHandle while_cond{};
    ok &= backend_->create_conditional_handle(graph, 0u, while_cond);
    const std::uint64_t wh_val = while_cond.value;
    const KernelArg cargs[] = {KernelArg::from(d_state), KernelArg::from(wh_val)};
    NodeHandle n_init{}, n_while{};
    GraphHandle body{};
    if (ok) {
      ok &= backend_->add_kernel_node(graph, k_ctrl_cond_, Dim3{1, 1, 1}, Dim3{1, 1, 1}, 0, cargs,
                                      2, nullptr, 0, n_init);
    }
    if (ok) {
      ok &= backend_->add_while_node(graph, while_cond, &n_init, 1, n_while, body);
    }
    if (ok) {
      NodeHandle n_hop{}, n_post{};
      const std::uint32_t gblk = static_cast<std::uint32_t>(while_blocks);
      ok &= backend_->add_kernel_node(body, k_hop, Dim3{gblk, 1, 1}, Dim3{hop_blk, 1, 1}, 0,
                                      hop_args, 3, nullptr, 0, n_hop);
      ok &= backend_->add_kernel_node(body, k_ctrl_cond_, Dim3{1, 1, 1}, Dim3{1, 1, 1}, 0, cargs, 2,
                                      &n_hop, 1, n_post);
    }
  } else if (backend_->supports_indirect_dispatch()) {
    // Tier B+ (Intel Level Zero): K-hop hardware-indirect burst graph!
    NodeHandle tail{};
    const std::int32_t kNormal = 0;
    const std::int32_t kFinalize = 1;
    const KernelArg cargs_norm[] = {KernelArg::from(d_state), KernelArg::from(d_gc),
                                    KernelArg::from(kNormal)};
    const KernelArg cargs_fin[] = {KernelArg::from(d_state), KernelArg::from(d_gc),
                                   KernelArg::from(kFinalize)};
    for (int h = 0; ok && h < burst; ++h) {
      NodeHandle n_ctrl{}, n_hop{};
      ok &=
          backend_->add_kernel_node(graph, k_ctrl_indirect_, Dim3{1, 1, 1}, Dim3{1, 1, 1}, 0,
                                    cargs_norm, 3, tail ? &tail : nullptr, tail ? 1u : 0u, n_ctrl);
      ok &= backend_->add_indirect_kernel_node(graph, k_hop, d_gc, Dim3{64, 1, 1}, 0, hop_args, 3,
                                               &n_ctrl, 1, n_hop);
      tail = n_hop;
    }
    // Final trailing control tick commits hop `burst - 1` and resets `started = 0`.
    if (ok) {
      NodeHandle n_fin{};
      ok &= backend_->add_kernel_node(graph, k_ctrl_indirect_, Dim3{1, 1, 1}, Dim3{1, 1, 1}, 0,
                                      cargs_fin, 3, tail ? &tail : nullptr, tail ? 1u : 0u, n_fin);
    }
  } else {
    // Tier B (AMD ROCm/HIP / fixed-grid fallback): predicated K-hop burst graph!
    NodeHandle tail{};
    const std::int32_t kNormal = 0;
    const std::int32_t kFinalize = 1;
    const KernelArg cargs_norm[] = {KernelArg::from(d_state), KernelArg::from(d_gc),
                                    KernelArg::from(kNormal)};
    const KernelArg cargs_fin[] = {KernelArg::from(d_state), KernelArg::from(d_gc),
                                   KernelArg::from(kFinalize)};
    const std::uint32_t gblk = static_cast<std::uint32_t>(while_blocks);
    for (int h = 0; ok && h < burst; ++h) {
      NodeHandle n_ctrl{}, n_hop{};
      ok &=
          backend_->add_kernel_node(graph, k_ctrl_indirect_, Dim3{1, 1, 1}, Dim3{1, 1, 1}, 0,
                                    cargs_norm, 3, tail ? &tail : nullptr, tail ? 1u : 0u, n_ctrl);
      ok &= backend_->add_kernel_node(graph, k_hop, Dim3{gblk, 1, 1}, Dim3{hop_blk, 1, 1}, 0,
                                      hop_args, 3, &n_ctrl, 1, n_hop);
      tail = n_hop;
    }
    if (ok) {
      NodeHandle n_fin{};
      ok &= backend_->add_kernel_node(graph, k_ctrl_indirect_, Dim3{1, 1, 1}, Dim3{1, 1, 1}, 0,
                                      cargs_fin, 3, tail ? &tail : nullptr, tail ? 1u : 0u, n_fin);
    }
  }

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
  if (!ensure_graph_built(cfg) || !pack_opt_.has_value()) {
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
    const bool async_d2h =
        !enzo::target::unified_memory_compiled() &&
        backend_->memcpy_d2h_async(h_state, d_state, sizeof(DeviceMorayState));
    if (!backend_->sync()) {
      return res;
    }
    ++res.graph_launches;
    io_state = async_d2h
                   ? *h_state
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

MorayGraphStats get_moray_graph_stats(bool reset) noexcept {
  std::lock_guard<std::mutex> lock(moray_stats_mutex());
  MorayGraphStats out = moray_stats();
  if (reset) {
    moray_stats() = MorayGraphStats{};
  }
  return out;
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
        "non_hi_skip=%llu evict=%llu bail(done=%llu need=%llu cap=%llu pau=%llu maxh=%llu)\n",
        bname, cond, static_cast<unsigned long long>(st.hits),
        static_cast<unsigned long long>(st.misses), static_cast<unsigned long long>(st.launches),
        static_cast<unsigned long long>(st.hops), static_cast<unsigned long long>(st.non_hi_skips),
        static_cast<unsigned long long>(st.vram_evictions),
        static_cast<unsigned long long>(st.bail_done),
        static_cast<unsigned long long>(st.bail_need_grid),
        static_cast<unsigned long long>(st.bail_cap),
        static_cast<unsigned long long>(st.bail_paused),
        static_cast<unsigned long long>(st.bail_max_hops));
  }
}

void ensure_moray_profile_registered() noexcept {
  [[maybe_unused]] static const bool s_prof_reg = []() {
    enzo_omp::register_profile_reporter(&print_moray_graph_profile);
    return true;
  }();
}

void record_moray_non_hi_skip() noexcept {
  ensure_moray_profile_registered();
  std::lock_guard<std::mutex> lock(moray_stats_mutex());
  ++moray_stats().non_hi_skips;
}

MorayWavefrontGraph &global_moray_wavefront_graph() noexcept {
  static std::atomic<bool> s_alive{false};
  struct GlobalMorayHolder {
    MorayWavefrontGraph graph;
    GlobalMorayHolder() noexcept { s_alive.store(true, std::memory_order_release); }
    ~GlobalMorayHolder() noexcept {
      s_alive.store(false, std::memory_order_release);
      graph.shutdown();
    }
  };
  static GlobalMorayHolder s_holder;
  [[maybe_unused]] static const bool s_registered = []() {
    ensure_moray_profile_registered();
    register_cache_invalidator([]() noexcept {
      if (s_alive.load(std::memory_order_acquire)) {
        s_holder.graph.shutdown();
      }
    });
    // Note: MorayWavefrontGraph holds < 2 KiB of VRAM and bakes zero external
    // grid/slab pointers (all pointers are refreshed live into `sl_bind_`/`sl_views_`),
    // so RebuildHierarchy and VRAM pool pressure never need to destroy its exec handle.
    return true;
  }();
  return s_holder.graph;
}

}  // namespace enzo::graph
