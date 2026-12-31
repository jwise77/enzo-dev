/***********************************************************************
/
/  HOST-FREE MULTI-LEVEL AMR SUBTREE ENGINE IMPLEMENTATION (PHASE 3)
/
************************************************************************/

#include "graph/HostFreeSubtreeEngine.h"

#include <array>
#include <cstddef>
#include <cstdint>
#include <vector>

#include "graph/GraphLaunchHelpers.h"

namespace enzo::graph {

#if defined(ENZO_GPU_GRAPHS)
namespace blobs {
extern const unsigned char enzo_sched_blob[];
extern const std::size_t enzo_sched_blob_size;
}  // namespace blobs
#endif

namespace {

std::array<KernelBinding, 3> make_sched_bindings(KernelHandle &k_ind, KernelHandle &k_handoff,
                                                 KernelHandle &k_cond) noexcept {
  return {{
      {"enzo_subtree_scheduler_indirect_table", &k_ind, false, false},
      {"enzo_subtree_post_step_handoff", &k_handoff, false, false},
      {"enzo_subtree_scheduler_cond", &k_cond, true, false},
  }};
}

#if defined(ENZO_GPU_GRAPHS)

// Validates that a level's PPM configuration is supported by Tier B+ indirect dispatch.
// Unsupported options (flattening, diffusion, steepening, conservative reconstruction,
// non-TwoShock Riemann, fallback, passive colors, subfaces, non-uniform dx) return false
// so callers fall back cleanly instead of silently omitting physics.
inline bool tier_b_plus_ppm_supported(const LevelPpmSubgraphInputs &p, bool ppm_loaded) noexcept {
  if (!p.enabled) {
    return true;
  }
  if (!ppm_loaded || p.total_cells == 0 || p.ng <= 0 || p.max_rank <= 0 ||
      p.max_rank > MAX_DIMENSION || p.d_descs == nullptr || p.d_offs == nullptr ||
      p.d_ws == nullptr || p.d_base_sp == nullptr) {
    return false;
  }
  const auto &bsp = p.base_sp;
  if (bsp.ppm_flattening != 0 || bsp.ppm_diffusion != 0 || bsp.ppm_steepening != 0 ||
      bsp.cons_rec != 0 || bsp.riemann_solver != enzo::ppm::kPpmRiemannTwoShock ||
      bsp.riemann_fallback != 0 || p.max_ncolors > 0) {
    return false;
  }
  for (int d = 0; d < p.max_rank; ++d) {
    if (!p.all_unif_dir[d] || p.subface_counts[d] > 0 || p.total_face_elems[d] > 0) {
      return false;
    }
  }
  return true;
}

#endif  // defined(ENZO_GPU_GRAPHS)

}  // namespace

bool HostFreeSubtreeEngine::init([[maybe_unused]] GpuGraphBackend *backend,
                                 [[maybe_unused]] bool load_ppm) {
  shutdown();
#if !defined(ENZO_GPU_GRAPHS)
  return false;
#else
  if (backend == nullptr || !backend->is_available() || blobs::enzo_sched_blob_size == 0) {
    return false;
  }
  backend_ = backend;
  if (!level_builder_.init(backend_, load_ppm)) {
    shutdown();
    return false;
  }
  const auto bindings =
      make_sched_bindings(k_sched_indirect_table_, k_post_step_handoff_, k_sched_cond_);
  BlobModuleLoader loader;
  if (!loader.load(backend_, blobs::enzo_sched_blob, blobs::enzo_sched_blob_size, bindings.data(),
                   bindings.size())) {
    shutdown();
    return false;
  }
  mod_sched_ = loader.primary_module();
  initialized_ = true;
  return true;
#endif
}

void HostFreeSubtreeEngine::invalidate_epoch() noexcept {
  if (backend_ != nullptr && exec_) {
    backend_->destroy_exec(exec_);
    exec_ = GraphExecHandle{};
  }
  epoch_ready_ = false;
  l_crit_ = -1;
  l_max_ = -1;
  topology_epoch_ = 0;
  d_state_ = nullptr;
  ctrl_pack_.reset();
}

void HostFreeSubtreeEngine::shutdown() noexcept {
  invalidate_epoch();
  if (backend_ != nullptr) {
    const auto bindings =
        make_sched_bindings(k_sched_indirect_table_, k_post_step_handoff_, k_sched_cond_);
    for (const auto &b : bindings) {
      if (*b.slot) {
        backend_->destroy_kernel(*b.slot);
        *b.slot = KernelHandle{};
      }
    }
    if (mod_sched_) {
      backend_->unload_module(mod_sched_);
      mod_sched_ = ModuleHandle{};
    }
  }
  level_builder_.shutdown();
  backend_ = nullptr;
  initialized_ = false;
}

bool HostFreeSubtreeEngine::build_epoch([[maybe_unused]] const SubtreeEpochBuildSpec &spec) {
#if !defined(ENZO_GPU_GRAPHS)
  return false;
#else
  invalidate_epoch();
  if (!initialized_ || backend_ == nullptr || spec.l_crit < 1 || spec.l_max < spec.l_crit ||
      spec.l_max >= kMaxGraphHierarchyDepth) {
    return false;
  }
  const int n_levels = spec.l_max - spec.l_crit + 1;
  if (static_cast<int>(spec.levels.size()) != n_levels) {
    return false;
  }

  // Tier A (NVIDIA CUDA 12.4+): outer CU_GRAPH_COND_TYPE_WHILE + depth-2 IF child graphs.
  if (backend_->supports_conditional_nodes() && k_sched_cond_) {
    GraphHandle root_graph{};
    if (!backend_->create_graph(root_graph)) {
      return false;
    }

    CondHandle while_cond{};
    std::vector<CondHandle> if_step(static_cast<std::size_t>(n_levels));
    std::vector<CondHandle> if_ufg(static_cast<std::size_t>(n_levels));
    std::vector<std::uint64_t> h_step_h(static_cast<std::size_t>(n_levels), 0ULL);
    std::vector<std::uint64_t> h_ufg_h(static_cast<std::size_t>(n_levels), 0ULL);

    bool ok = backend_->create_conditional_handle(root_graph, 1u, while_cond);
    for (int s = 0; ok && s < n_levels; ++s) {
      ok &=
          backend_->create_conditional_handle(root_graph, 0u, if_step[static_cast<std::size_t>(s)]);
      h_step_h[static_cast<std::size_t>(s)] = if_step[static_cast<std::size_t>(s)].value;
      if (s < n_levels - 1) {
        ok &= backend_->create_conditional_handle(root_graph, 0u,
                                                  if_ufg[static_cast<std::size_t>(s)]);
        h_ufg_h[static_cast<std::size_t>(s)] = if_ufg[static_cast<std::size_t>(s)].value;
      }
    }

    auto &cp = ctrl_pack_.emplace();
    sl_state_ = cp.reserve<DeviceSubtreeState>(1);
    const auto sl_sh = cp.reserve(h_step_h);
    const auto sl_uh = cp.reserve(h_ufg_h);
    cp.allocate();
    cp.zero_in(sl_state_);
    cp.copy_in(sl_sh, h_step_h);
    cp.copy_in(sl_uh, h_ufg_h);
    cp.upload(0, enzo::target::FieldGroupIndex::kCount);
    d_state_ = cp.device_ptr(sl_state_);
    const std::uint64_t *d_sh = cp.device_ptr(sl_sh);
    const std::uint64_t *d_uh = cp.device_ptr(sl_uh);

    GraphRecorder root_rec(backend_, root_graph);
    if (!ok) {
      root_rec.fail();
    }
    GraphRecorder while_rec = root_rec.add_while_node(while_cond);
    const std::uint64_t wh_val = while_cond.value;
    const std::int32_t lc32 = spec.l_crit;
    const std::int32_t nl32 = n_levels;
    while_rec.add_kernel(k_sched_cond_, Dim3{1, 1, 1}, Dim3{1, 1, 1}, 0u, d_state_, wh_val, d_sh,
                         d_uh, lc32, nl32);

    for (int s = 0; while_rec.ok() && s < n_levels; ++s) {
      LevelStepGraphInputs lin = spec.levels[static_cast<std::size_t>(s)];
      lin.d_state = d_state_;
      GraphRecorder if_rec = while_rec.add_if_node(if_step[static_cast<std::size_t>(s)]);
      if (if_rec.ok()) {
        NodeHandle b_tail{};
        if (!level_builder_.append_level_step_nodes(if_rec.graph(), lin, b_tail)) {
          if_rec.fail();
        } else {
          if_rec.set_last(b_tail);
          const std::int32_t lvl32 = lin.level;
          if_rec.add_kernel(k_post_step_handoff_, Dim3{1, 1, 1}, Dim3{1, 1, 1}, 0u, d_state_,
                            lvl32);
        }
      }
      if (!if_rec.ok()) {
        while_rec.fail();
        break;
      }

      if (s < n_levels - 1) {
        GraphRecorder uif_rec = while_rec.add_if_node(if_ufg[static_cast<std::size_t>(s)]);
        NodeHandle u_tail{};
        if (!uif_rec.ok() || !level_builder_.append_level_ufg_nodes(uif_rec.graph(), lin, u_tail)) {
          while_rec.fail();
          break;
        }
      }
    }

    ok = root_rec.ok() && while_rec.ok();
    if (ok) {
      ok = backend_->instantiate(root_graph, exec_);
    }
    backend_->destroy_graph(root_graph);
    if (!ok) {
      invalidate_epoch();
      return false;
    }
    l_crit_ = spec.l_crit;
    l_max_ = spec.l_max;
    topology_epoch_ = spec.topology_epoch;
    epoch_ready_ = true;
    return true;
  }

  // Tier B+ (Intel Level Zero): table-driven hardware indirect K-tick burst graph.
  // Tier B backends (AMD ROCm/HIP, pre-12.4 CUDA) return false for clean host fallback.
  if (!backend_->supports_indirect_dispatch()) {
    return false;
  }

  const auto &ck = level_builder_.clock_kernels();
  const auto &pk = level_builder_.ppm_kernels();

  for (int s = 0; s < n_levels; ++s) {
    const auto &lin = spec.levels[static_cast<std::size_t>(s)];
    if (!tier_b_plus_ppm_supported(lin.ppm, pk.loaded)) {
      return false;
    }
  }

  // Pre-build the indirect node specification table across all levels in [l_crit, l_max].
  std::vector<IndirectNodeSpec> h_specs;
  struct LevelSlotRange {
    int cfl_idx = -1;
    int clock_idx = -1;
    int copy_old_idx = -1;
    int accel_idx = -1;
    int ppm_init_idx = -1;
    int ppm_s2_idx[MAX_DIMENSION] = {-1, -1, -1};
    int ppm_s3_idx[MAX_DIMENSION] = {-1, -1, -1};
    int ppm_s5_idx[MAX_DIMENSION] = {-1, -1, -1};
    int ppm_s6_idx[MAX_DIMENSION] = {-1, -1, -1};
    int comoving_idx = -1;
    int adv_idx = -1;
    int handoff_idx = -1;
    int ufg_res_idx = -1;
    int ufg_fin_idx = -1;
  };
  std::vector<LevelSlotRange> ranges(static_cast<std::size_t>(n_levels));
  auto add_spec = [&](int level, int is_ufg, std::uint32_t gx) -> int {
    const int idx = static_cast<int>(h_specs.size());
    h_specs.push_back(IndirectNodeSpec{level, is_ufg, gx});
    return idx;
  };

  for (int s = 0; s < n_levels; ++s) {
    const auto &lin = spec.levels[static_cast<std::size_t>(s)];
    auto &rg = ranges[static_cast<std::size_t>(s)];
    rg.cfl_idx = add_spec(lin.level, 0, static_cast<std::uint32_t>(lin.ng));
    rg.clock_idx = add_spec(lin.level, 0, 1u);
    if (lin.enable_copy_old) {
      rg.copy_old_idx = add_spec(lin.level, 0, static_cast<std::uint32_t>(lin.ng));
    }
    if (lin.enable_accel) {
      rg.accel_idx = add_spec(lin.level, 0, static_cast<std::uint32_t>(lin.ng));
    }
    if (lin.ppm.enabled) {
      rg.ppm_init_idx = add_spec(lin.level, 0, make_grid_1d(lin.ppm.total_cells, 256u).x);
      for (int step = 0; step < lin.ppm.max_rank; ++step) {
        const int dir = (lin.ppm.ixyz + step) % lin.ppm.max_rank;
        if (!lin.ppm.any_active_dir[dir]) {
          continue;
        }
        rg.ppm_s2_idx[step] =
            add_spec(lin.level, 0, static_cast<std::uint32_t>(lin.ppm.n_pad1_256[step]));
        rg.ppm_s3_idx[step] =
            add_spec(lin.level, 0, static_cast<std::uint32_t>(lin.ppm.n_iface_128[step]));
        rg.ppm_s5_idx[step] =
            add_spec(lin.level, 0, static_cast<std::uint32_t>(lin.ppm.n_s5_128[step]));
        if (lin.ppm.base_sp.dual_energy == 1) {
          rg.ppm_s6_idx[step] =
              add_spec(lin.level, 0, static_cast<std::uint32_t>(lin.ppm.n_s6_256[step]));
        }
      }
    }
    if (lin.enable_comoving) {
      rg.comoving_idx = add_spec(lin.level, 0, static_cast<std::uint32_t>(lin.ng));
    }
    rg.adv_idx = add_spec(lin.level, 0, 1u);
    rg.handoff_idx = add_spec(lin.level, 0, 1u);
    if (s < n_levels - 1) {
      if (lin.n_ufg_ov > 0 && lin.d_ufg_ovs != nullptr) {
        rg.ufg_res_idx = add_spec(lin.level, 1, static_cast<std::uint32_t>(lin.n_ufg_ov));
      }
      rg.ufg_fin_idx = add_spec(lin.level, 1, 1u);
    }
  }

  auto &cp = ctrl_pack_.emplace();
  sl_state_ = cp.reserve<DeviceSubtreeState>(1);
  const auto sl_specs = cp.reserve(h_specs);
  const auto sl_gcs = cp.reserve<IndirectGroupCount>(h_specs.size());
  cp.allocate();
  cp.zero_in(sl_state_);
  cp.copy_in(sl_specs, h_specs);
  cp.zero_in(sl_gcs);
  cp.upload(0, enzo::target::FieldGroupIndex::kCount);

  d_state_ = cp.device_ptr(sl_state_);
  const IndirectNodeSpec *d_specs = cp.device_ptr(sl_specs);
  IndirectGroupCount *d_gcs = cp.device_ptr(sl_gcs);

  GraphHandle graph{};
  if (!backend_->create_graph(graph)) {
    invalidate_epoch();
    return false;
  }

  GraphRecorder rec(backend_, graph);
  auto append_ind = [&](KernelHandle k, int spec_idx, Dim3 block, const auto &...args) {
    if (spec_idx < 0 || h_specs[static_cast<std::size_t>(spec_idx)].active_gx == 0u) {
      return;
    }
    rec.add_indirect_kernel(k, d_gcs + spec_idx, block, 0u, args...);
  };

  const int n_ticks = (spec.burst_ticks > 0) ? spec.burst_ticks : 16;
  const std::int32_t n_specs32 = static_cast<std::int32_t>(h_specs.size());
  constexpr Dim3 kOne{1u, 1u, 1u};
  constexpr Dim3 kBlk128{128u, 1u, 1u};
  constexpr Dim3 kBlk256{256u, 1u, 1u};

  for (int tick = 0; rec.ok() && tick < n_ticks; ++tick) {
    // 1. Scheduler tick updates d_gcs[0..n_specs-1] for the single active level/phase.
    rec.add_kernel(k_sched_indirect_table_, kOne, kOne, 0u, d_state_, d_specs, d_gcs, n_specs32);

    // 2. Indirect per-level Step(L) and Ufg(L) nodes (inactive levels skip in hardware).
    for (int s = 0; rec.ok() && s < n_levels; ++s) {
      const auto &lin = spec.levels[static_cast<std::size_t>(s)];
      const auto &rg = ranges[static_cast<std::size_t>(s)];
      const std::int32_t ng32 = lin.ng;
      const std::int32_t lvl32 = lin.level;

      // CFL
      append_ind(ck.cfl, rg.cfl_idx, kBlk256, lin.d_grids, d_state_, lin.d_wg_scr, lin.d_grid_dt,
                 ng32, lvl32);
      // Clock + Cosmology
      append_ind(ck.clock_upd, rg.clock_idx, kOne, d_state_, lin.d_cosmo, lin.d_grid_dt, ng32,
                 lvl32);
      // CopyOld (guarded against kBailoutNumeric)
      append_ind(ck.copy_old, rg.copy_old_idx, kBlk256, lin.d_grids, d_state_, ng32);
      // Accel (guarded against kBailoutNumeric)
      append_ind(ck.accel, rg.accel_idx, kBlk256, lin.d_grids, d_state_, ng32);
      // 3-axis PPM sweep reading d_state_->ppm_ctrl[lvl] directly on device
      if (rec.ok() && rg.ppm_init_idx >= 0) {
        const auto &p = lin.ppm;
        enzo::ppm::PpmStepControl *d_ppm_ctrl = &d_state_->ppm_ctrl[lin.level];
        const std::uint64_t tc_u64 = static_cast<std::uint64_t>(p.total_cells);
        const std::int32_t png32 = p.ng;
        const std::int32_t prob32 = p.base_sp.problem_type;
        const std::int32_t sg32 = p.base_sp.self_gravity;
        append_ind(pk.init_pressure, rg.ppm_init_idx, kBlk256, p.d_descs, p.d_offs, p.d_ws, png32,
                   tc_u64, prob32, sg32);
        for (int step = 0; rec.ok() && step < p.max_rank; ++step) {
          const std::int32_t dir32 = (p.ixyz + step) % p.max_rank;
          if (!p.any_active_dir[dir32]) {
            continue;
          }
          const std::int32_t prune0 = (p.can_prune && step >= 1) ? p.ixyz : -1;
          const std::int32_t prune1 = (p.can_prune && step >= 2) ? ((p.ixyz + 1) % p.max_rank) : -1;
          const std::int32_t last_pr = (p.can_prune && step == p.max_rank - 1) ? 1 : 0;
          const std::int32_t nt2 = p.n_pad1_256[step];
          const std::int32_t nt3 = p.n_iface_128[step];
          const std::int32_t nt5 = p.n_s5_128[step];
          const std::int32_t do_fb = 0;
          const Real *null_col = nullptr;

          append_ind(pk.stage2_unif_clean, rg.ppm_s2_idx[step], kBlk256, p.d_descs,
                     p.d_pad1_256[step], p.d_cw, p.d_ws, p.d_base_sp, png32, nt2, tc_u64, dir32,
                     prune0, prune1);
          append_ind(pk.stage3_twoshock, rg.ppm_s3_idx[step], kBlk128, p.d_descs,
                     p.d_iface_128[step], p.d_cw, p.d_ws, p.d_base_sp, d_ppm_ctrl, png32, nt3,
                     tc_u64, dir32, prune0, prune1, do_fb);
          append_ind(pk.stage5, rg.ppm_s5_idx[step], kBlk128, p.d_descs, p.d_s5_128[step], p.d_cw,
                     p.d_colnum, p.d_ws, null_col, p.d_base_sp, d_ppm_ctrl, png32, nt5, tc_u64,
                     dir32, prune0, prune1, last_pr);
          if (rg.ppm_s6_idx[step] >= 0) {
            const std::int32_t nt6 = p.n_s6_256[step];
            append_ind(pk.stage6, rg.ppm_s6_idx[step], kBlk256, p.d_descs, p.d_s6_256[step], p.d_ws,
                       p.d_base_sp, d_ppm_ctrl, png32, nt6, tc_u64, dir32, prune0, prune1, last_pr);
          }
        }
      }
      // Comoving
      append_ind(ck.comoving, rg.comoving_idx, kBlk256, lin.d_grids, d_state_, ng32, lvl32);
      // AdvanceClock & Post-step handoff
      append_ind(ck.adv_clock, rg.adv_idx, kOne, d_state_, lvl32);
      append_ind(k_post_step_handoff_, rg.handoff_idx, kOne, d_state_, lvl32);

      // UFG(L)
      if (s < n_levels - 1) {
        const std::int32_t nov32 = lin.n_ufg_ov;
        append_ind(ck.ufg_restrict, rg.ufg_res_idx, kBlk256, lin.d_ufg_ovs, nov32);
        append_ind(ck.ufg_fin, rg.ufg_fin_idx, kOne, d_state_, lvl32);
      }
    }
  }

  bool ok = rec.ok();
  if (ok) {
    ok = backend_->instantiate(graph, exec_);
  }
  backend_->destroy_graph(graph);
  if (!ok) {
    invalidate_epoch();
    return false;
  }

  l_crit_ = spec.l_crit;
  l_max_ = spec.l_max;
  topology_epoch_ = spec.topology_epoch;
  epoch_ready_ = true;
  return true;
#endif
}

SubtreeRunResult HostFreeSubtreeEngine::run_until_bailout(
    [[maybe_unused]] DeviceSubtreeState &io_state, [[maybe_unused]] int max_launches) {
  SubtreeRunResult res{};
#if !defined(ENZO_GPU_GRAPHS)
  return res;
#else
  if (!epoch_ready_ || backend_ == nullptr || !exec_ || !ctrl_pack_.has_value()) {
    return res;
  }
  auto &cp = *ctrl_pack_;
  const int subcycles_before = io_state.subcycle_counter;
  io_state.bailout_mask = kBailoutNone;
  io_state.bailout_level = -1;
  io_state.burst_ticks_done = 0;

  cp.copy_in_scalar(sl_state_, io_state);
  cp.upload_slice(sl_state_, 0, enzo::target::FieldGroupIndex::kCount);

  const int lim = (max_launches > 0) ? max_launches : 64;
  for (int launch_i = 0; launch_i < lim; ++launch_i) {
    if (!backend_->launch(exec_) || !backend_->sync()) {
      return res;
    }
    ++res.graph_launches;
    io_state = cp.download_scalar(sl_state_, 0, enzo::target::FieldGroupIndex::kCount);
    if (io_state.bailout_mask != kBailoutNone) {
      break;
    }
  }

  if (io_state.bailout_mask == kBailoutNone) {
    io_state.bailout_mask = kBailoutBurstLimit;
  }
  res.ok = true;
  res.bailout_mask = io_state.bailout_mask;
  res.bailout_level = io_state.bailout_level;
  res.subcycles_executed = io_state.subcycle_counter - subcycles_before;
  return res;
#endif
}

}  // namespace enzo::graph
