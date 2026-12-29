/***********************************************************************
/
/  SHARED 3D PPM_DE GPU COMMAND GRAPH KERNEL TABLE & NODE RECORDER
/
/  PURPOSE:
/    Single-source host module loader (`PpmGraphKernelTable`) and 3-axis
/    PPM_DE GPU command graph recorder (`append_ppm_sweep_nodes`) shared
/    by `PpmLevelGraphCache` (Phase 1A) and `LevelStepGraphBuilder`
/    (Phase 2 / Phase 3), eliminating duplicated graph recording logic
/    and ensuring every PPM physics mode (flattening, diffusion,
/    conservative reconstruction, TwoShock/HLLC/HLL + Stage 3b fallback,
/    single/multi-chunk passive colors, dual-energy sync, and subgrid
/    boundary fluxes) stays strictly consistent across all callers.
/
************************************************************************/

#ifndef ENZO_GRAPH_PPM_GRAPH_RECORDER_H_
#define ENZO_GRAPH_PPM_GRAPH_RECORDER_H_

#include <cstddef>
#include <cstdint>

#include "EnzoTraits.h"
#include "graph/GpuGraphBackend.h"
#include "ppm/PpmStageHelpers.h"

namespace enzo::graph {

#if defined(ENZO_GPU_GRAPHS)
namespace blobs {
extern const unsigned char enzo_ppm_blob[];
extern const std::size_t enzo_ppm_blob_size;
extern const unsigned char enzo_sched_blob[];
extern const std::size_t enzo_sched_blob_size;
}  // namespace blobs
#endif

// Owns the loaded `enzo_ppm_blob` module and all 23 PPM_DE GPU kernel handles.
struct PpmGraphKernelTable {
  GpuGraphBackend *backend = nullptr;
  ModuleHandle mod{};
  ModuleHandle mod_cond{};
  KernelHandle copy_old{};
  KernelHandle init_pressure{};
  KernelHandle stage1a{};
  KernelHandle stage1b{};
  KernelHandle stage2_unif_clean{};
  KernelHandle stage2_unif_full{};
  KernelHandle stage2_general{};
  KernelHandle stage2a_cons{};
  KernelHandle stage2b_cons{};
  KernelHandle stage3_twoshock{};
  KernelHandle stage3_hllc{};
  KernelHandle stage3_general{};
  KernelHandle gate_fb_indirect{};
  KernelHandle gate_fb_cond{};
  KernelHandle stage3b_fb_direct{};
  KernelHandle stage3b_fb_pred{};
  KernelHandle clear_fb_flag{};
  KernelHandle stage4_unif{};
  KernelHandle stage4_unif_upwind{};
  KernelHandle stage4_unif_fb_pred{};
  KernelHandle stage4_general{};
  KernelHandle stage4_mc_update{};
  KernelHandle stage4_mc_subface{};
  KernelHandle stage5{};
  KernelHandle stage6{};
  KernelHandle stage7_subface{};
  // Indirect grid-stride kernels for topology-independent `SharedPpmGraph`.
  KernelHandle prep_step_ind{};
  KernelHandle copy_old_ind{};
  KernelHandle init_pressure_ind{};
  KernelHandle stage2_unif_clean_ind{};
  KernelHandle stage3_hllc_ind{};
  KernelHandle stage3_twoshock_ind{};
  KernelHandle stage4_unif_upwind_ind{};
  KernelHandle gate_fb_cond_ind{};
  KernelHandle stage3b_fb_ind{};
  KernelHandle stage4_unif_ind{};
  KernelHandle stage5_ind{};
  KernelHandle stage6_ind{};
  KernelHandle stage7_subface_ind{};
  bool loaded = false;

  void release() noexcept {
    if (backend == nullptr) {
      return;
    }
    auto dk = [&](KernelHandle &k) {
      if (k) {
        backend->destroy_kernel(k);
        k = KernelHandle{};
      }
    };
    dk(copy_old);
    dk(init_pressure);
    dk(stage1a);
    dk(stage1b);
    dk(stage2_unif_clean);
    dk(stage2_unif_full);
    dk(stage2_general);
    dk(stage2a_cons);
    dk(stage2b_cons);
    dk(stage3_twoshock);
    dk(stage3_hllc);
    dk(stage3_general);
    dk(gate_fb_indirect);
    dk(gate_fb_cond);
    dk(stage3b_fb_direct);
    dk(stage3b_fb_pred);
    dk(clear_fb_flag);
    dk(stage4_unif);
    dk(stage4_unif_upwind);
    dk(stage4_unif_fb_pred);
    dk(stage4_general);
    dk(stage4_mc_update);
    dk(stage4_mc_subface);
    dk(stage5);
    dk(stage6);
    dk(stage7_subface);
    dk(prep_step_ind);
    dk(copy_old_ind);
    dk(init_pressure_ind);
    dk(stage2_unif_clean_ind);
    dk(stage3_hllc_ind);
    dk(stage3_twoshock_ind);
    dk(stage4_unif_upwind_ind);
    dk(gate_fb_cond_ind);
    dk(stage3b_fb_ind);
    dk(stage4_unif_ind);
    dk(stage5_ind);
    dk(stage6_ind);
    dk(stage7_subface_ind);
    if (mod_cond) {
      backend->unload_module(mod_cond);
      mod_cond = ModuleHandle{};
    }
    if (mod) {
      backend->unload_module(mod);
      mod = ModuleHandle{};
    }
    backend = nullptr;
    loaded = false;
  }

  bool ensure_loaded([[maybe_unused]] GpuGraphBackend *be) {
#if !defined(ENZO_GPU_GRAPHS)
    return false;
#else
    if (loaded && backend == be) {
      return true;
    }
    release();
    if (be == nullptr || !be->is_available() || blobs::enzo_ppm_blob_size == 0) {
      return false;
    }
    backend = be;
    if (!be->load_module(blobs::enzo_ppm_blob, blobs::enzo_ppm_blob_size, mod)) {
      release();
      return false;
    }
    bool ok = true;
    ok &= be->get_kernel(mod, "enzo_ppm_copy_old", copy_old);
    ok &= be->get_kernel(mod, "enzo_ppm_init_pressure", init_pressure);
    ok &= be->get_kernel(mod, "enzo_ppm_stage1a", stage1a);
    ok &= be->get_kernel(mod, "enzo_ppm_stage1b", stage1b);
    ok &= be->get_kernel(mod, "enzo_ppm_stage2_unif_clean", stage2_unif_clean);
    ok &= be->get_kernel(mod, "enzo_ppm_stage2_unif_full", stage2_unif_full);
    ok &= be->get_kernel(mod, "enzo_ppm_stage2_general", stage2_general);
    ok &= be->get_kernel(mod, "enzo_ppm_stage2a_cons", stage2a_cons);
    ok &= be->get_kernel(mod, "enzo_ppm_stage2b_cons", stage2b_cons);
    ok &= be->get_kernel(mod, "enzo_ppm_stage3_twoshock", stage3_twoshock);
    ok &= be->get_kernel(mod, "enzo_ppm_stage3_hllc", stage3_hllc);
    ok &= be->get_kernel(mod, "enzo_ppm_stage3_general", stage3_general);
    ok &= be->get_kernel(mod, "enzo_ppm_gate_fallback_indirect", gate_fb_indirect);
    ok &= be->get_kernel(mod, "enzo_ppm_stage3b_fallback_direct", stage3b_fb_direct);
    ok &= be->get_kernel(mod, "enzo_ppm_stage3b_fallback_predicated", stage3b_fb_pred);
    ok &= be->get_kernel(mod, "enzo_ppm_clear_fb_flag", clear_fb_flag);
    ok &= be->get_kernel(mod, "enzo_ppm_stage4_unif", stage4_unif);
    ok &= be->get_kernel(mod, "enzo_ppm_stage4_unif_upwind", stage4_unif_upwind);
    ok &= be->get_kernel(mod, "enzo_ppm_stage4_unif_fb_pred", stage4_unif_fb_pred);
    ok &= be->get_kernel(mod, "enzo_ppm_stage4_general", stage4_general);
    ok &= be->get_kernel(mod, "enzo_ppm_stage4_multichunk_update", stage4_mc_update);
    ok &= be->get_kernel(mod, "enzo_ppm_stage4_multichunk_subface", stage4_mc_subface);
    ok &= be->get_kernel(mod, "enzo_ppm_stage5", stage5);
    ok &= be->get_kernel(mod, "enzo_ppm_stage6", stage6);
    ok &= be->get_kernel(mod, "enzo_ppm_stage7_subface", stage7_subface);
    // Optional indirect shared-graph kernels (all present in rebuilt blobs).
    (void)be->get_kernel(mod, "enzo_ppm_prep_step_ind", prep_step_ind);
    (void)be->get_kernel(mod, "enzo_ppm_copy_old_ind", copy_old_ind);
    (void)be->get_kernel(mod, "enzo_ppm_init_pressure_ind", init_pressure_ind);
    (void)be->get_kernel(mod, "enzo_ppm_stage2_unif_clean_ind", stage2_unif_clean_ind);
    (void)be->get_kernel(mod, "enzo_ppm_stage3_hllc_ind", stage3_hllc_ind);
    (void)be->get_kernel(mod, "enzo_ppm_stage3_twoshock_ind", stage3_twoshock_ind);
    (void)be->get_kernel(mod, "enzo_ppm_stage4_unif_upwind_ind", stage4_unif_upwind_ind);
    (void)be->get_kernel(mod, "enzo_ppm_stage3b_fallback_ind", stage3b_fb_ind);
    (void)be->get_kernel(mod, "enzo_ppm_stage4_unif_ind", stage4_unif_ind);
    (void)be->get_kernel(mod, "enzo_ppm_stage5_ind", stage5_ind);
    (void)be->get_kernel(mod, "enzo_ppm_stage6_ind", stage6_ind);
    (void)be->get_kernel(mod, "enzo_ppm_stage7_subface_ind", stage7_subface_ind);
    if (be->supports_conditional_nodes()) {
      if (!be->get_kernel(mod, "enzo_ppm_gate_fallback_cond", gate_fb_cond) &&
          blobs::enzo_sched_blob_size > 0) {
        if (be->load_module(blobs::enzo_sched_blob, blobs::enzo_sched_blob_size, mod_cond)) {
          be->get_kernel(mod_cond, "enzo_ppm_gate_fallback_cond", gate_fb_cond);
          be->get_kernel(mod_cond, "enzo_ppm_gate_fallback_cond_ind", gate_fb_cond_ind);
        }
      } else {
        (void)be->get_kernel(mod, "enzo_ppm_gate_fallback_cond_ind", gate_fb_cond_ind);
      }
    }
    if (!ok) {
      release();
      return false;
    }
    loaded = true;
    return true;
#endif
  }
};

// Non-owning device bindings for recording a complete 3-axis PPM_DE sweep onto a GraphHandle.
struct PpmGraphSweepBindings {
  enzo::ppm::PpmSweepParams base_sp{};
  const enzo::ppm::PpmGridDesc *d_descs = nullptr;
  const std::size_t *d_offs = nullptr;
  const Real *d_cw = nullptr;
  const int *d_colnum = nullptr;
  Real *d_ws = nullptr;
  Real *d_col_ws = nullptr;
  const enzo::ppm::PpmSweepParams *d_base_sp = nullptr;
  enzo::ppm::PpmStepControl *d_ctrl = nullptr;
  IndirectGroupCount *d_fb_gc = nullptr;  // optional length MAX_DIMENSION for Tier B+ indirect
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
  bool allow_conditional_fallback = true;
};

// Single-source 3-axis PPM_DE sweep emitter supporting both GPU Command Graph node
// recording (`DirectLaunch == false`) and direct stream-ordered `launch_kernel` dispatch
// (`DirectLaunch == true`) without duplicating stage argument packing.
template <bool DirectLaunch>
inline bool emit_ppm_sweep(GpuGraphBackend *be, GraphHandle graph, const PpmGraphKernelTable &kt,
                           const PpmGraphSweepBindings &b, NodeHandle &io_tail) {
  using namespace enzo::ppm;
  if (be == nullptr || !kt.loaded || (!DirectLaunch && !graph) || b.d_descs == nullptr ||
      b.d_offs == nullptr || b.d_ws == nullptr || b.d_base_sp == nullptr || b.d_ctrl == nullptr ||
      b.ng <= 0 || b.total_cells == 0 || b.max_rank <= 0 || b.max_rank > MAX_DIMENSION) {
    return false;
  }
  if (b.max_ncolors > 0 &&
      (b.d_colnum == nullptr || (b.max_ncolors > 4 && b.d_col_ws == nullptr))) {
    return false;
  }

  auto ceil_div_u32 = [](std::uint64_t n, std::uint32_t blk) noexcept -> std::uint32_t {
    return static_cast<std::uint32_t>((n + static_cast<std::uint64_t>(blk) - 1ULL) /
                                      static_cast<std::uint64_t>(blk));
  };
  auto append_kernel = [&](KernelHandle k, Dim3 grid, Dim3 block, const KernelArg *args,
                           std::size_t nargs) -> bool {
    if (grid.x == 0u) {
      return true;
    }
    if constexpr (DirectLaunch) {
      return be->launch_kernel(k, grid, block, 0, args, nargs);
    } else {
      NodeHandle next{};
      if (!be->add_kernel_node(graph, k, grid, block, 0, args, nargs, io_tail ? &io_tail : nullptr,
                               io_tail ? 1u : 0u, next)) {
        return false;
      }
      io_tail = next;
      return true;
    }
  };

  const PpmSweepParams &bsp = b.base_sp;
  const std::int32_t ng32 = b.ng;
  const std::uint64_t tc_u64 = static_cast<std::uint64_t>(b.total_cells);
  const int eff_color_chunk = (b.color_chunk > 0) ? b.color_chunk : b.max_ncolors;
  const bool eff_fuse_col =
      (b.max_ncolors > 0) && b.fuse_col_post && (eff_color_chunk >= b.max_ncolors);
  bool ok = true;

  // Kernel 0: initial 3D thermal pressure evaluation into kWsPres.
  {
    const std::int32_t prob32 = bsp.problem_type;
    const std::int32_t sg32 = bsp.self_gravity;
    const KernelArg args[] = {
        KernelArg::from(b.d_descs), KernelArg::from(b.d_offs), KernelArg::from(b.d_ws),
        KernelArg::from(ng32),      KernelArg::from(tc_u64),   KernelArg::from(prob32),
        KernelArg::from(sg32),
    };
    ok &= append_kernel(kt.init_pressure, Dim3{ceil_div_u32(tc_u64, 256u), 1, 1}, Dim3{256, 1, 1},
                        args, sizeof(args) / sizeof(args[0]));
  }

  for (int step = 0; ok && step < b.max_rank; ++step) {
    const int dir = (b.ixyz + step) % b.max_rank;
    if (!b.any_active_dir[dir]) {
      continue;
    }
    const std::int32_t dir32 = dir;
    const std::int32_t prune0 = (b.can_prune && step >= 1) ? b.ixyz : -1;
    const std::int32_t prune1 = (b.can_prune && step >= 2) ? ((b.ixyz + 1) % b.max_rank) : -1;
    const std::int32_t is_last_pruned = (b.can_prune && step == b.max_rank - 1) ? 1 : 0;

    // Stage 1: CW84 flattening & artificial diffusion.
    if (bsp.ppm_flattening != 0 || bsp.ppm_diffusion != 0) {
      if (bsp.ppm_flattening != 0 || bsp.ppm_diffusion == 2) {
        const KernelArg args[] = {
            KernelArg::from(b.d_descs), KernelArg::from(b.d_offs),    KernelArg::from(b.d_cw),
            KernelArg::from(b.d_ws),    KernelArg::from(b.d_base_sp), KernelArg::from(ng32),
            KernelArg::from(tc_u64),    KernelArg::from(dir32),
        };
        ok &= append_kernel(kt.stage1a, Dim3{ceil_div_u32(tc_u64, 128u), 1, 1}, Dim3{128, 1, 1},
                            args, sizeof(args) / sizeof(args[0]));
      }
      if (ok) {
        const KernelArg args[] = {
            KernelArg::from(b.d_descs), KernelArg::from(b.d_offs),    KernelArg::from(b.d_cw),
            KernelArg::from(b.d_ws),    KernelArg::from(b.d_base_sp), KernelArg::from(b.d_ctrl),
            KernelArg::from(ng32),      KernelArg::from(tc_u64),      KernelArg::from(dir32),
        };
        ok &= append_kernel(kt.stage1b, Dim3{ceil_div_u32(tc_u64, 128u), 1, 1}, Dim3{128, 1, 1},
                            args, sizeof(args) / sizeof(args[0]));
      }
    }

    // Stage 2: Parabolic reconstruction (conservative, uniform fast-path, or general).
    if (ok) {
      if (bsp.cons_rec == 1) {
        const KernelArg args[] = {
            KernelArg::from(b.d_descs), KernelArg::from(b.d_offs),    KernelArg::from(b.d_cw),
            KernelArg::from(b.d_ws),    KernelArg::from(b.d_base_sp), KernelArg::from(b.d_ctrl),
            KernelArg::from(ng32),      KernelArg::from(tc_u64),      KernelArg::from(dir32),
        };
        ok &= append_kernel(kt.stage2a_cons, Dim3{ceil_div_u32(tc_u64, 128u), 1, 1},
                            Dim3{128, 1, 1}, args, sizeof(args) / sizeof(args[0]));
        if (ok) {
          ok &= append_kernel(kt.stage2b_cons, Dim3{ceil_div_u32(tc_u64, 128u), 1, 1},
                              Dim3{128, 1, 1}, args, sizeof(args) / sizeof(args[0]));
        }
      } else if (b.all_unif_dir[dir]) {
        const std::int32_t nt2 = b.n_pad1_256[step];
        if (nt2 > 0 && b.d_pad1_256[step] == nullptr) {
          return false;
        }
        const KernelHandle k2 = (bsp.ppm_steepening == 0 && bsp.ppm_flattening == 0)
                                    ? kt.stage2_unif_clean
                                    : kt.stage2_unif_full;
        const KernelArg args[] = {
            KernelArg::from(b.d_descs),   KernelArg::from(b.d_pad1_256[step]),
            KernelArg::from(b.d_cw),      KernelArg::from(b.d_ws),
            KernelArg::from(b.d_base_sp), KernelArg::from(ng32),
            KernelArg::from(nt2),         KernelArg::from(tc_u64),
            KernelArg::from(dir32),       KernelArg::from(prune0),
            KernelArg::from(prune1),
        };
        ok &= append_kernel(k2, Dim3{static_cast<std::uint32_t>(nt2), 1, 1}, Dim3{256, 1, 1}, args,
                            sizeof(args) / sizeof(args[0]));
      } else {
        const KernelArg args[] = {
            KernelArg::from(b.d_descs), KernelArg::from(b.d_offs),    KernelArg::from(b.d_cw),
            KernelArg::from(b.d_ws),    KernelArg::from(b.d_base_sp), KernelArg::from(b.d_ctrl),
            KernelArg::from(ng32),      KernelArg::from(tc_u64),      KernelArg::from(dir32),
        };
        ok &= append_kernel(kt.stage2_general, Dim3{ceil_div_u32(tc_u64, 128u), 1, 1},
                            Dim3{128, 1, 1}, args, sizeof(args) / sizeof(args[0]));
      }
    }

    // Stage 3a, Stage 3b, & Stage 4: Specialized Riemann solver, zero-host-sync HLL
    // fallback, and passive-colour advection. When TwoShock/HLLC runs with fused dedicated
    // `d_col_ws` on uniform grids under Tier A CUDA IF, launch the low-register 4-blk/SM
    // `stage4_unif_upwind` first and repair both Stage 3b fluxes and 2-sided Stage 4 inside
    // the hardware-skipped `IF (fb_flag != 0)` branch.
    const Real *d_fused_col_f = nullptr;
    const bool riemann_upwind_only =
        (bsp.riemann_solver == kPpmRiemannTwoShock || bsp.riemann_solver == kPpmRiemannHLLC);
    const bool do_fb_dir = (bsp.riemann_fallback != 0 && bsp.riemann_solver != kPpmRiemannHLL);
    const bool use_cond_if = (!DirectLaunch && b.allow_conditional_fallback &&
                              be->supports_conditional_nodes() && kt.gate_fb_cond);
    const bool use_indirect_fb =
        (!DirectLaunch && !use_cond_if && be->supports_indirect_dispatch() && b.d_fb_gc != nullptr);
    const bool use_upwind_before_if =
        (do_fb_dir && riemann_upwind_only && b.max_ncolors > 0 && eff_fuse_col &&
         b.d_col_ws != nullptr && b.all_unif_dir[dir] &&
         (use_cond_if || (!use_indirect_fb && kt.stage4_unif_fb_pred)));

    if (ok) {
      const std::int32_t nt3 = b.n_iface_128[step];
      if (nt3 > 0 && b.d_iface_128[step] == nullptr) {
        return false;
      }
      const std::int32_t do_fb_i32 = do_fb_dir ? 1 : 0;
      const KernelHandle k3 =
          (bsp.riemann_solver == kPpmRiemannTwoShock)
              ? kt.stage3_twoshock
              : ((bsp.riemann_solver == kPpmRiemannHLLC) ? kt.stage3_hllc : kt.stage3_general);
      const KernelArg args3[] = {
          KernelArg::from(b.d_descs),   KernelArg::from(b.d_iface_128[step]),
          KernelArg::from(b.d_cw),      KernelArg::from(b.d_ws),
          KernelArg::from(b.d_base_sp), KernelArg::from(b.d_ctrl),
          KernelArg::from(ng32),        KernelArg::from(nt3),
          KernelArg::from(tc_u64),      KernelArg::from(dir32),
          KernelArg::from(prune0),      KernelArg::from(prune1),
          KernelArg::from(do_fb_i32),
      };
      ok &= append_kernel(k3, Dim3{static_cast<std::uint32_t>(nt3), 1, 1}, Dim3{128, 1, 1}, args3,
                          sizeof(args3) / sizeof(args3[0]));

      if (ok && use_upwind_before_if) {
        const std::int32_t nt4 = b.n_iface_256[step];
        if (nt4 > 0 && b.d_iface_256[step] == nullptr) {
          return false;
        }
        const std::int32_t c0_i32 = 0;
        const std::int32_t nchunk_i32 = b.max_ncolors;
        const KernelArg args4[] = {
            KernelArg::from(b.d_descs),   KernelArg::from(b.d_iface_256[step]),
            KernelArg::from(b.d_cw),      KernelArg::from(b.d_colnum),
            KernelArg::from(b.d_ws),      KernelArg::from(b.d_col_ws),
            KernelArg::from(b.d_base_sp), KernelArg::from(b.d_ctrl),
            KernelArg::from(ng32),        KernelArg::from(nt4),
            KernelArg::from(tc_u64),      KernelArg::from(dir32),
            KernelArg::from(prune0),      KernelArg::from(prune1),
            KernelArg::from(c0_i32),      KernelArg::from(nchunk_i32),
        };
        ok &= append_kernel(kt.stage4_unif_upwind, Dim3{static_cast<std::uint32_t>(nt4), 1, 1},
                            Dim3{256, 1, 1}, args4, sizeof(args4) / sizeof(args4[0]));
        d_fused_col_f = b.d_col_ws;
      }

      if (ok && do_fb_dir && nt3 > 0) {
        const KernelArg args_fb[] = {
            KernelArg::from(b.d_descs),   KernelArg::from(b.d_iface_128[step]),
            KernelArg::from(b.d_cw),      KernelArg::from(b.d_ws),
            KernelArg::from(b.d_base_sp), KernelArg::from(b.d_ctrl),
            KernelArg::from(ng32),        KernelArg::from(nt3),
            KernelArg::from(tc_u64),      KernelArg::from(dir32),
            KernelArg::from(prune0),      KernelArg::from(prune1),
        };
        if (!DirectLaunch && b.allow_conditional_fallback && be->supports_conditional_nodes() &&
            kt.gate_fb_cond) {
          CondHandle cond_fb{};
          ok &= be->create_conditional_handle(graph, 0u, cond_fb);
          if (ok) {
            const std::uint64_t ch_val = cond_fb.value;
            const KernelArg gate_args[] = {KernelArg::from(b.d_ctrl), KernelArg::from(ch_val)};
            ok &= append_kernel(kt.gate_fb_cond, Dim3{1, 1, 1}, Dim3{1, 1, 1}, gate_args, 2);
          }
          if (ok) {
            NodeHandle n_if{};
            GraphHandle body{};
            ok &= be->add_if_node(graph, cond_fb, io_tail ? &io_tail : nullptr, io_tail ? 1u : 0u,
                                  n_if, body);
            if (ok) {
              NodeHandle n_fb{};
              ok &= be->add_kernel_node(body, kt.stage3b_fb_direct,
                                        Dim3{static_cast<std::uint32_t>(nt3), 1, 1},
                                        Dim3{128, 1, 1}, 0, args_fb,
                                        sizeof(args_fb) / sizeof(args_fb[0]), nullptr, 0, n_fb);
              if (ok && use_upwind_before_if) {
                const std::int32_t nt4 = b.n_iface_256[step];
                const std::int32_t c0_i32 = 0;
                const std::int32_t nchunk_i32 = b.max_ncolors;
                const KernelArg args4_fix[] = {
                    KernelArg::from(b.d_descs),   KernelArg::from(b.d_iface_256[step]),
                    KernelArg::from(b.d_cw),      KernelArg::from(b.d_colnum),
                    KernelArg::from(b.d_ws),      KernelArg::from(b.d_col_ws),
                    KernelArg::from(b.d_base_sp), KernelArg::from(b.d_ctrl),
                    KernelArg::from(ng32),        KernelArg::from(nt4),
                    KernelArg::from(tc_u64),      KernelArg::from(dir32),
                    KernelArg::from(prune0),      KernelArg::from(prune1),
                    KernelArg::from(c0_i32),      KernelArg::from(nchunk_i32),
                };
                NodeHandle n_s4fix{};
                ok &= be->add_kernel_node(body, kt.stage4_unif,
                                          Dim3{static_cast<std::uint32_t>(nt4), 1, 1},
                                          Dim3{256, 1, 1}, 0, args4_fix,
                                          sizeof(args4_fix) / sizeof(args4_fix[0]), &n_fb, 1,
                                          n_s4fix);
              }
            }
            io_tail = n_if;
          }
        } else if (!DirectLaunch && be->supports_indirect_dispatch() && b.d_fb_gc != nullptr) {
          IndirectGroupCount *d_gc_step = b.d_fb_gc + step;
          const std::uint32_t nt3_u32 = static_cast<std::uint32_t>(nt3);
          const KernelArg gate_args[] = {KernelArg::from(b.d_ctrl), KernelArg::from(d_gc_step),
                                         KernelArg::from(nt3_u32)};
          ok &= append_kernel(kt.gate_fb_indirect, Dim3{1, 1, 1}, Dim3{1, 1, 1}, gate_args, 3);
          if (ok) {
            NodeHandle n_fb{};
            ok &= be->add_indirect_kernel_node(
                graph, kt.stage3b_fb_direct, d_gc_step, Dim3{128, 1, 1}, 0, args_fb,
                sizeof(args_fb) / sizeof(args_fb[0]), io_tail ? &io_tail : nullptr,
                io_tail ? 1u : 0u, n_fb);
            io_tail = n_fb;
          }
        } else {
          ok &= append_kernel(kt.stage3b_fb_pred, Dim3{static_cast<std::uint32_t>(nt3), 1, 1},
                              Dim3{128, 1, 1}, args_fb, sizeof(args_fb) / sizeof(args_fb[0]));
          if (ok && use_upwind_before_if) {
            const std::int32_t nt4 = b.n_iface_256[step];
            const std::int32_t c0_i32 = 0;
            const std::int32_t nchunk_i32 = b.max_ncolors;
            const KernelArg args4_fix[] = {
                KernelArg::from(b.d_descs),   KernelArg::from(b.d_iface_256[step]),
                KernelArg::from(b.d_cw),      KernelArg::from(b.d_colnum),
                KernelArg::from(b.d_ws),      KernelArg::from(b.d_col_ws),
                KernelArg::from(b.d_base_sp), KernelArg::from(b.d_ctrl),
                KernelArg::from(ng32),        KernelArg::from(nt4),
                KernelArg::from(tc_u64),      KernelArg::from(dir32),
                KernelArg::from(prune0),      KernelArg::from(prune1),
                KernelArg::from(c0_i32),      KernelArg::from(nchunk_i32),
            };
            ok &= append_kernel(kt.stage4_unif_fb_pred, Dim3{static_cast<std::uint32_t>(nt4), 1, 1},
                                Dim3{256, 1, 1}, args4_fix,
                                sizeof(args4_fix) / sizeof(args4_fix[0]));
          }
          if (ok) {
            const KernelArg clr_args[] = {KernelArg::from(b.d_ctrl)};
            ok &= append_kernel(kt.clear_fb_flag, Dim3{1, 1, 1}, Dim3{1, 1, 1}, clr_args, 1);
          }
        }
      }
    }

    // Stage 4: Passive colours (uniform or general, single-chunk fused or multi-chunk).
    if (ok && b.max_ncolors > 0 && !use_upwind_before_if) {
      Real *d_col_f = (b.d_col_ws != nullptr) ? b.d_col_ws : (b.d_ws + kWsP0 * b.total_cells);
      const KernelHandle k4_unif =
          (riemann_upwind_only && !do_fb_dir) ? kt.stage4_unif_upwind : kt.stage4_unif;
      for (int c0 = 0; ok && c0 < b.max_ncolors; c0 += eff_color_chunk) {
        const std::int32_t c0_i32 = c0;
        const std::int32_t nchunk_i32 = enzo::min<int>(eff_color_chunk, b.max_ncolors - c0);
        if (b.all_unif_dir[dir]) {
          const std::int32_t nt4 = b.n_iface_256[step];
          if (nt4 > 0 && b.d_iface_256[step] == nullptr) {
            return false;
          }
          const KernelArg args4[] = {
              KernelArg::from(b.d_descs),   KernelArg::from(b.d_iface_256[step]),
              KernelArg::from(b.d_cw),      KernelArg::from(b.d_colnum),
              KernelArg::from(b.d_ws),      KernelArg::from(d_col_f),
              KernelArg::from(b.d_base_sp), KernelArg::from(b.d_ctrl),
              KernelArg::from(ng32),        KernelArg::from(nt4),
              KernelArg::from(tc_u64),      KernelArg::from(dir32),
              KernelArg::from(prune0),      KernelArg::from(prune1),
              KernelArg::from(c0_i32),      KernelArg::from(nchunk_i32),
          };
          ok &= append_kernel(k4_unif, Dim3{static_cast<std::uint32_t>(nt4), 1, 1},
                              Dim3{256, 1, 1}, args4, sizeof(args4) / sizeof(args4[0]));
        } else {
          const KernelArg args4[] = {
              KernelArg::from(b.d_descs),   KernelArg::from(b.d_offs), KernelArg::from(b.d_cw),
              KernelArg::from(b.d_colnum),  KernelArg::from(b.d_ws),   KernelArg::from(d_col_f),
              KernelArg::from(b.d_base_sp), KernelArg::from(b.d_ctrl), KernelArg::from(ng32),
              KernelArg::from(tc_u64),      KernelArg::from(dir32),    KernelArg::from(c0_i32),
              KernelArg::from(nchunk_i32),
          };
          ok &= append_kernel(kt.stage4_general, Dim3{ceil_div_u32(tc_u64, 128u), 1, 1},
                              Dim3{128, 1, 1}, args4, sizeof(args4) / sizeof(args4[0]));
        }

        if (ok && !eff_fuse_col) {
          const KernelArg args_u[] = {
              KernelArg::from(b.d_descs),   KernelArg::from(b.d_offs),
              KernelArg::from(b.d_colnum),  KernelArg::from(d_col_f),
              KernelArg::from(b.d_base_sp), KernelArg::from(b.d_ctrl),
              KernelArg::from(ng32),        KernelArg::from(tc_u64),
              KernelArg::from(dir32),       KernelArg::from(prune0),
              KernelArg::from(prune1),      KernelArg::from(c0_i32),
              KernelArg::from(nchunk_i32),
          };
          ok &= append_kernel(kt.stage4_mc_update, Dim3{ceil_div_u32(tc_u64, 256u), 1, 1},
                              Dim3{256, 1, 1}, args_u, sizeof(args_u) / sizeof(args_u[0]));
          const std::size_t n_fe = b.total_face_elems[dir];
          const std::int32_t n_sf = b.subface_counts[dir];
          if (ok && n_fe > 0 && n_sf > 0) {
            if (b.d_subfaces[dir] == nullptr || b.d_subface_offs[dir] == nullptr) {
              return false;
            }
            const std::uint64_t n_fe_u64 = static_cast<std::uint64_t>(n_fe);
            const KernelArg args_sf[] = {
                KernelArg::from(b.d_descs),
                KernelArg::from(b.d_colnum),
                KernelArg::from(d_col_f),
                KernelArg::from(b.d_subfaces[dir]),
                KernelArg::from(b.d_subface_offs[dir]),
                KernelArg::from(b.d_ctrl),
                KernelArg::from(n_sf),
                KernelArg::from(n_fe_u64),
                KernelArg::from(tc_u64),
                KernelArg::from(dir32),
                KernelArg::from(c0_i32),
                KernelArg::from(nchunk_i32),
            };
            ok &= append_kernel(kt.stage4_mc_subface, Dim3{ceil_div_u32(n_fe_u64, 256u), 1, 1},
                                Dim3{256, 1, 1}, args_sf, sizeof(args_sf) / sizeof(args_sf[0]));
          }
        }
      }
      if (eff_fuse_col) {
        d_fused_col_f = d_col_f;
      }
    }

    // Stage 5: Conservative Eulerian update + gravity + fused colours.
    if (ok) {
      const std::int32_t nt5 = b.n_s5_128[step];
      if (nt5 > 0 && b.d_s5_128[step] == nullptr) {
        return false;
      }
      const KernelArg args5[] = {
          KernelArg::from(b.d_descs),      KernelArg::from(b.d_s5_128[step]),
          KernelArg::from(b.d_cw),         KernelArg::from(b.d_colnum),
          KernelArg::from(b.d_ws),         KernelArg::from(d_fused_col_f),
          KernelArg::from(b.d_base_sp),    KernelArg::from(b.d_ctrl),
          KernelArg::from(ng32),           KernelArg::from(nt5),
          KernelArg::from(tc_u64),         KernelArg::from(dir32),
          KernelArg::from(prune0),         KernelArg::from(prune1),
          KernelArg::from(is_last_pruned),
      };
      ok &= append_kernel(kt.stage5, Dim3{static_cast<std::uint32_t>(nt5), 1, 1}, Dim3{128, 1, 1},
                          args5, sizeof(args5) / sizeof(args5[0]));
    }

    // Stage 6: Dual-energy synchronization (`pgas2d_dual`).
    if (ok && bsp.dual_energy == 1) {
      const std::int32_t nt6 = b.n_s6_256[step];
      if (nt6 > 0 && b.d_s6_256[step] == nullptr) {
        return false;
      }
      const KernelArg args6[] = {
          KernelArg::from(b.d_descs), KernelArg::from(b.d_s6_256[step]),
          KernelArg::from(b.d_ws),    KernelArg::from(b.d_base_sp),
          KernelArg::from(b.d_ctrl),  KernelArg::from(ng32),
          KernelArg::from(nt6),       KernelArg::from(tc_u64),
          KernelArg::from(dir32),     KernelArg::from(prune0),
          KernelArg::from(prune1),    KernelArg::from(is_last_pruned),
      };
      ok &= append_kernel(kt.stage6, Dim3{static_cast<std::uint32_t>(nt6), 1, 1}, Dim3{256, 1, 1},
                          args6, sizeof(args6) / sizeof(args6[0]));
    }

    // Stage 7: Device subgrid boundary flux recording.
    if (ok && b.total_face_elems[dir] > 0 && b.subface_counts[dir] > 0) {
      if (b.d_subfaces[dir] == nullptr || b.d_subface_offs[dir] == nullptr) {
        return false;
      }
      const std::uint64_t n_fe_u64 = static_cast<std::uint64_t>(b.total_face_elems[dir]);
      const std::int32_t n_sf = b.subface_counts[dir];
      const KernelArg args7[] = {
          KernelArg::from(b.d_descs),
          KernelArg::from(b.d_colnum),
          KernelArg::from(b.d_ws),
          KernelArg::from(d_fused_col_f),
          KernelArg::from(b.d_subfaces[dir]),
          KernelArg::from(b.d_subface_offs[dir]),
          KernelArg::from(b.d_base_sp),
          KernelArg::from(b.d_ctrl),
          KernelArg::from(n_sf),
          KernelArg::from(n_fe_u64),
          KernelArg::from(tc_u64),
          KernelArg::from(dir32),
      };
      ok &= append_kernel(kt.stage7_subface, Dim3{ceil_div_u32(n_fe_u64, 256u), 1, 1},
                          Dim3{256, 1, 1}, args7, sizeof(args7) / sizeof(args7[0]));
    }
  }
  return ok;
}

// Appends the full 3-axis PPM_DE sweep (`init_pressure` + per-axis Stages 1..7) onto `graph`,
// chaining strictly after `io_tail`.
inline bool append_ppm_sweep_nodes(GpuGraphBackend *be, GraphHandle graph,
                                   const PpmGraphKernelTable &kt, const PpmGraphSweepBindings &b,
                                   NodeHandle &io_tail) {
  return emit_ppm_sweep<false>(be, graph, kt, b, io_tail);
}

// Launches the full 3-axis PPM_DE sweep directly on `be`'s driver stream via `launch_kernel`
// (zero `cuGraphCreate`/`cuGraphInstantiateWithFlags` overhead on short-lived topologies).
inline bool execute_ppm_sweep_direct(GpuGraphBackend *be, const PpmGraphKernelTable &kt,
                                     const PpmGraphSweepBindings &b) {
  NodeHandle dummy_tail{};
  return emit_ppm_sweep<true>(be, GraphHandle{}, kt, b, dummy_tail);
}

}  // namespace enzo::graph

#endif  // ENZO_GRAPH_PPM_GRAPH_RECORDER_H_
