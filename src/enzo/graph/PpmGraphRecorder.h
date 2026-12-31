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

#include <array>
#include <cstddef>
#include <cstdint>

#include "EnzoTraits.h"
#include "graph/GpuGraphBackend.h"
#include "graph/GraphLaunchHelpers.h"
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

// Owns the loaded `enzo_ppm_blob` module and all direct + indirect PPM_DE GPU kernel handles.
struct PpmGraphKernelTable {
  GpuGraphBackend *backend = nullptr;
  BlobModuleLoader loader{};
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
  // Indirect grid-stride kernels for topology-independent `SharedPpmGraph` & host-free graphs.
  KernelHandle prep_step_ind{};
  KernelHandle copy_old_ind{};
  KernelHandle init_pressure_ind{};
  KernelHandle stage2_unif_clean_ind{};
  KernelHandle stage3_hllc_ind{};
  KernelHandle stage3_twoshock_ind{};
  KernelHandle stage4_unif_upwind_ind{};
  KernelHandle gate_fb_cond_ind{};
  KernelHandle stage3b_fb_ind{};
  KernelHandle stage3b_fb_pred_ind{};
  KernelHandle stage4_unif_ind{};
  KernelHandle stage4_unif_fb_pred_ind{};
  KernelHandle clear_fb_flag_ind{};
  KernelHandle stage5_ind{};
  KernelHandle stage6_ind{};
  KernelHandle stage7_subface_ind{};
  bool loaded = false;

  std::array<KernelBinding, 42> bindings() noexcept {
    return {{
        {"enzo_ppm_copy_old", &copy_old, false, false},
        {"enzo_ppm_init_pressure", &init_pressure, false, false},
        {"enzo_ppm_stage1a", &stage1a, false, false},
        {"enzo_ppm_stage1b", &stage1b, false, false},
        {"enzo_ppm_stage2_unif_clean", &stage2_unif_clean, false, false},
        {"enzo_ppm_stage2_unif_full", &stage2_unif_full, false, false},
        {"enzo_ppm_stage2_general", &stage2_general, false, false},
        {"enzo_ppm_stage2a_cons", &stage2a_cons, false, false},
        {"enzo_ppm_stage2b_cons", &stage2b_cons, false, false},
        {"enzo_ppm_stage3_twoshock", &stage3_twoshock, false, false},
        {"enzo_ppm_stage3_hllc", &stage3_hllc, false, false},
        {"enzo_ppm_stage3_general", &stage3_general, false, false},
        {"enzo_ppm_gate_fallback_indirect", &gate_fb_indirect, false, false},
        {"enzo_ppm_stage3b_fallback_direct", &stage3b_fb_direct, false, false},
        {"enzo_ppm_stage3b_fallback_predicated", &stage3b_fb_pred, false, false},
        {"enzo_ppm_clear_fb_flag", &clear_fb_flag, false, false},
        {"enzo_ppm_stage4_unif", &stage4_unif, false, false},
        {"enzo_ppm_stage4_unif_upwind", &stage4_unif_upwind, false, false},
        {"enzo_ppm_stage4_unif_fb_pred", &stage4_unif_fb_pred, false, false},
        {"enzo_ppm_stage4_general", &stage4_general, false, false},
        {"enzo_ppm_stage4_multichunk_update", &stage4_mc_update, false, false},
        {"enzo_ppm_stage4_multichunk_subface", &stage4_mc_subface, false, false},
        {"enzo_ppm_stage5", &stage5, false, false},
        {"enzo_ppm_stage6", &stage6, false, false},
        {"enzo_ppm_stage7_subface", &stage7_subface, false, false},
        // Optional indirect shared-graph kernels (all present in rebuilt blobs).
        {"enzo_ppm_prep_step_ind", &prep_step_ind, true, false},
        {"enzo_ppm_copy_old_ind", &copy_old_ind, true, false},
        {"enzo_ppm_init_pressure_ind", &init_pressure_ind, true, false},
        {"enzo_ppm_stage2_unif_clean_ind", &stage2_unif_clean_ind, true, false},
        {"enzo_ppm_stage3_hllc_ind", &stage3_hllc_ind, true, false},
        {"enzo_ppm_stage3_twoshock_ind", &stage3_twoshock_ind, true, false},
        {"enzo_ppm_stage4_unif_upwind_ind", &stage4_unif_upwind_ind, true, false},
        {"enzo_ppm_stage3b_fallback_ind", &stage3b_fb_ind, true, false},
        {"enzo_ppm_stage3b_fallback_pred_ind", &stage3b_fb_pred_ind, true, false},
        {"enzo_ppm_stage4_unif_ind", &stage4_unif_ind, true, false},
        {"enzo_ppm_stage4_unif_fb_pred_ind", &stage4_unif_fb_pred_ind, true, false},
        {"enzo_ppm_clear_fb_flag_ind", &clear_fb_flag_ind, true, false},
        {"enzo_ppm_stage5_ind", &stage5_ind, true, false},
        {"enzo_ppm_stage6_ind", &stage6_ind, true, false},
        {"enzo_ppm_stage7_subface_ind", &stage7_subface_ind, true, false},
        // Conditional fallback gate kernels (may live in enzo_sched_blob under NO_RDC).
        {"enzo_ppm_gate_fallback_cond", &gate_fb_cond, true, true},
        {"enzo_ppm_gate_fallback_cond_ind", &gate_fb_cond_ind, true, true},
    }};
  }

  void release() noexcept {
    if (backend == nullptr) {
      return;
    }
    const auto b = bindings();
    loader.unload(backend, b.data(), b.size());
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
    const auto b = bindings();
    const bool allow_cond = be->supports_conditional_nodes();
    const void *cond_blob =
        allow_cond ? static_cast<const void *>(blobs::enzo_sched_blob) : nullptr;
    const std::size_t cond_bytes = allow_cond ? blobs::enzo_sched_blob_size : 0u;
    if (!loader.load(be, blobs::enzo_ppm_blob, blobs::enzo_ppm_blob_size, b.data(), b.size(),
                     cond_blob, cond_bytes)) {
      backend = nullptr;
      loaded = false;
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

  GraphRecorder rec(be, graph, io_tail);
  auto emit_k = [&](KernelHandle k, Dim3 grid, Dim3 block, const auto &...args) -> bool {
    if (grid.x == 0u) {
      return true;
    }
    if constexpr (DirectLaunch) {
      return launch_typed(be, k, grid, block, 0u, args...);
    } else {
      rec.add_kernel(k, grid, block, 0u, args...);
      return rec.ok();
    }
  };

  const PpmSweepParams &bsp = b.base_sp;
  const std::int32_t ng32 = b.ng;
  const std::uint64_t tc_u64 = static_cast<std::uint64_t>(b.total_cells);
  const int eff_color_chunk = (b.color_chunk > 0) ? b.color_chunk : b.max_ncolors;
  const bool eff_fuse_col =
      (b.max_ncolors > 0) && b.fuse_col_post && (eff_color_chunk >= b.max_ncolors);
  const Dim3 grid_tc_256 = make_grid_1d(b.total_cells, 256u);
  const Dim3 grid_tc_128 = make_grid_1d(b.total_cells, 128u);
  constexpr Dim3 kBlk256{256u, 1u, 1u};
  constexpr Dim3 kBlk128{128u, 1u, 1u};
  constexpr Dim3 kOne{1u, 1u, 1u};
  bool ok = true;

  // Kernel 0: initial 3D thermal pressure evaluation into kWsPres.
  {
    const std::int32_t prob32 = bsp.problem_type;
    const std::int32_t sg32 = bsp.self_gravity;
    ok &= emit_k(kt.init_pressure, grid_tc_256, kBlk256, b.d_descs, b.d_offs, b.d_ws, ng32, tc_u64,
                 prob32, sg32);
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
        ok &= emit_k(kt.stage1a, grid_tc_128, kBlk128, b.d_descs, b.d_offs, b.d_cw, b.d_ws,
                     b.d_base_sp, ng32, tc_u64, dir32);
      }
      if (ok) {
        ok &= emit_k(kt.stage1b, grid_tc_128, kBlk128, b.d_descs, b.d_offs, b.d_cw, b.d_ws,
                     b.d_base_sp, b.d_ctrl, ng32, tc_u64, dir32);
      }
    }

    // Stage 2: Parabolic reconstruction (conservative, uniform fast-path, or general).
    if (ok) {
      if (bsp.cons_rec == 1) {
        ok &= emit_k(kt.stage2a_cons, grid_tc_128, kBlk128, b.d_descs, b.d_offs, b.d_cw, b.d_ws,
                     b.d_base_sp, b.d_ctrl, ng32, tc_u64, dir32);
        if (ok) {
          ok &= emit_k(kt.stage2b_cons, grid_tc_128, kBlk128, b.d_descs, b.d_offs, b.d_cw, b.d_ws,
                       b.d_base_sp, b.d_ctrl, ng32, tc_u64, dir32);
        }
      } else if (b.all_unif_dir[dir]) {
        const std::int32_t nt2 = b.n_pad1_256[step];
        if (nt2 > 0 && b.d_pad1_256[step] == nullptr) {
          return false;
        }
        const KernelHandle k2 = (bsp.ppm_steepening == 0 && bsp.ppm_flattening == 0)
                                    ? kt.stage2_unif_clean
                                    : kt.stage2_unif_full;
        ok &= emit_k(k2, Dim3{static_cast<std::uint32_t>(nt2), 1, 1}, kBlk256, b.d_descs,
                     b.d_pad1_256[step], b.d_cw, b.d_ws, b.d_base_sp, ng32, nt2, tc_u64, dir32,
                     prune0, prune1);
      } else {
        ok &= emit_k(kt.stage2_general, grid_tc_128, kBlk128, b.d_descs, b.d_offs, b.d_cw, b.d_ws,
                     b.d_base_sp, b.d_ctrl, ng32, tc_u64, dir32);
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
      ok &= emit_k(k3, Dim3{static_cast<std::uint32_t>(nt3), 1, 1}, kBlk128, b.d_descs,
                   b.d_iface_128[step], b.d_cw, b.d_ws, b.d_base_sp, b.d_ctrl, ng32, nt3, tc_u64,
                   dir32, prune0, prune1, do_fb_i32);

      if (ok && use_upwind_before_if) {
        const std::int32_t nt4 = b.n_iface_256[step];
        if (nt4 > 0 && b.d_iface_256[step] == nullptr) {
          return false;
        }
        const std::int32_t c0_i32 = 0;
        const std::int32_t nchunk_i32 = b.max_ncolors;
        ok &= emit_k(kt.stage4_unif_upwind, Dim3{static_cast<std::uint32_t>(nt4), 1, 1}, kBlk256,
                     b.d_descs, b.d_iface_256[step], b.d_cw, b.d_colnum, b.d_ws, b.d_col_ws,
                     b.d_base_sp, b.d_ctrl, ng32, nt4, tc_u64, dir32, prune0, prune1, c0_i32,
                     nchunk_i32);
        d_fused_col_f = b.d_col_ws;
      }

      if (ok && do_fb_dir && nt3 > 0) {
        if (!DirectLaunch && b.allow_conditional_fallback && be->supports_conditional_nodes() &&
            kt.gate_fb_cond) {
          CondHandle cond_fb{};
          ok &= be->create_conditional_handle(graph, 0u, cond_fb);
          if (ok) {
            const std::uint64_t ch_val = cond_fb.value;
            ok &= emit_k(kt.gate_fb_cond, kOne, kOne, b.d_ctrl, ch_val);
          }
          if (ok) {
            GraphRecorder body = rec.add_if_node(cond_fb);
            body.add_kernel(kt.stage3b_fb_direct, Dim3{static_cast<std::uint32_t>(nt3), 1, 1},
                            kBlk128, 0u, b.d_descs, b.d_iface_128[step], b.d_cw, b.d_ws,
                            b.d_base_sp, b.d_ctrl, ng32, nt3, tc_u64, dir32, prune0, prune1);
            if (body.ok() && use_upwind_before_if) {
              const std::int32_t nt4 = b.n_iface_256[step];
              const std::int32_t c0_i32 = 0;
              const std::int32_t nchunk_i32 = b.max_ncolors;
              body.add_kernel(kt.stage4_unif, Dim3{static_cast<std::uint32_t>(nt4), 1, 1}, kBlk256,
                              0u, b.d_descs, b.d_iface_256[step], b.d_cw, b.d_colnum, b.d_ws,
                              b.d_col_ws, b.d_base_sp, b.d_ctrl, ng32, nt4, tc_u64, dir32, prune0,
                              prune1, c0_i32, nchunk_i32);
            }
            if (!body.ok()) {
              rec.fail();
            }
            ok &= rec.ok();
          }
        } else if (!DirectLaunch && be->supports_indirect_dispatch() && b.d_fb_gc != nullptr) {
          IndirectGroupCount *d_gc_step = b.d_fb_gc + step;
          const std::uint32_t nt3_u32 = static_cast<std::uint32_t>(nt3);
          ok &= emit_k(kt.gate_fb_indirect, kOne, kOne, b.d_ctrl, d_gc_step, nt3_u32);
          if (ok) {
            rec.add_indirect_kernel(kt.stage3b_fb_direct, d_gc_step, kBlk128, 0u, b.d_descs,
                                    b.d_iface_128[step], b.d_cw, b.d_ws, b.d_base_sp, b.d_ctrl,
                                    ng32, nt3, tc_u64, dir32, prune0, prune1);
            ok &= rec.ok();
          }
        } else {
          ok &= emit_k(kt.stage3b_fb_pred, Dim3{static_cast<std::uint32_t>(nt3), 1, 1}, kBlk128,
                       b.d_descs, b.d_iface_128[step], b.d_cw, b.d_ws, b.d_base_sp, b.d_ctrl, ng32,
                       nt3, tc_u64, dir32, prune0, prune1);
          if (ok && use_upwind_before_if) {
            const std::int32_t nt4 = b.n_iface_256[step];
            const std::int32_t c0_i32 = 0;
            const std::int32_t nchunk_i32 = b.max_ncolors;
            ok &= emit_k(kt.stage4_unif_fb_pred, Dim3{static_cast<std::uint32_t>(nt4), 1, 1},
                         kBlk256, b.d_descs, b.d_iface_256[step], b.d_cw, b.d_colnum, b.d_ws,
                         b.d_col_ws, b.d_base_sp, b.d_ctrl, ng32, nt4, tc_u64, dir32, prune0,
                         prune1, c0_i32, nchunk_i32);
          }
          if (ok) {
            ok &= emit_k(kt.clear_fb_flag, kOne, kOne, b.d_ctrl);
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
          ok &= emit_k(k4_unif, Dim3{static_cast<std::uint32_t>(nt4), 1, 1}, kBlk256, b.d_descs,
                       b.d_iface_256[step], b.d_cw, b.d_colnum, b.d_ws, d_col_f, b.d_base_sp,
                       b.d_ctrl, ng32, nt4, tc_u64, dir32, prune0, prune1, c0_i32, nchunk_i32);
        } else {
          ok &= emit_k(kt.stage4_general, grid_tc_128, kBlk128, b.d_descs, b.d_offs, b.d_cw,
                       b.d_colnum, b.d_ws, d_col_f, b.d_base_sp, b.d_ctrl, ng32, tc_u64, dir32,
                       c0_i32, nchunk_i32);
        }

        if (ok && !eff_fuse_col) {
          ok &= emit_k(kt.stage4_mc_update, grid_tc_256, kBlk256, b.d_descs, b.d_offs, b.d_colnum,
                       d_col_f, b.d_base_sp, b.d_ctrl, ng32, tc_u64, dir32, prune0, prune1, c0_i32,
                       nchunk_i32);
          const std::size_t n_fe = b.total_face_elems[dir];
          const std::int32_t n_sf = b.subface_counts[dir];
          if (ok && n_fe > 0 && n_sf > 0) {
            if (b.d_subfaces[dir] == nullptr || b.d_subface_offs[dir] == nullptr) {
              return false;
            }
            const std::uint64_t n_fe_u64 = static_cast<std::uint64_t>(n_fe);
            ok &= emit_k(kt.stage4_mc_subface, make_grid_1d(n_fe, 256u), kBlk256, b.d_descs,
                         b.d_colnum, d_col_f, b.d_subfaces[dir], b.d_subface_offs[dir], b.d_ctrl,
                         n_sf, n_fe_u64, tc_u64, dir32, c0_i32, nchunk_i32);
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
      ok &= emit_k(kt.stage5, Dim3{static_cast<std::uint32_t>(nt5), 1, 1}, kBlk128, b.d_descs,
                   b.d_s5_128[step], b.d_cw, b.d_colnum, b.d_ws, d_fused_col_f, b.d_base_sp,
                   b.d_ctrl, ng32, nt5, tc_u64, dir32, prune0, prune1, is_last_pruned);
    }

    // Stage 6: Dual-energy synchronization (`pgas2d_dual`).
    if (ok && bsp.dual_energy == 1) {
      const std::int32_t nt6 = b.n_s6_256[step];
      if (nt6 > 0 && b.d_s6_256[step] == nullptr) {
        return false;
      }
      ok &= emit_k(kt.stage6, Dim3{static_cast<std::uint32_t>(nt6), 1, 1}, kBlk256, b.d_descs,
                   b.d_s6_256[step], b.d_ws, b.d_base_sp, b.d_ctrl, ng32, nt6, tc_u64, dir32,
                   prune0, prune1, is_last_pruned);
    }

    // Stage 7: Device subgrid boundary flux recording.
    if (ok && b.total_face_elems[dir] > 0 && b.subface_counts[dir] > 0) {
      if (b.d_subfaces[dir] == nullptr || b.d_subface_offs[dir] == nullptr) {
        return false;
      }
      const std::uint64_t n_fe_u64 = static_cast<std::uint64_t>(b.total_face_elems[dir]);
      const std::int32_t n_sf = b.subface_counts[dir];
      ok &= emit_k(kt.stage7_subface, make_grid_1d(b.total_face_elems[dir], 256u), kBlk256,
                   b.d_descs, b.d_colnum, b.d_ws, d_fused_col_f, b.d_subfaces[dir],
                   b.d_subface_offs[dir], b.d_base_sp, b.d_ctrl, n_sf, n_fe_u64, tc_u64, dir32);
    }
  }
  if constexpr (!DirectLaunch) {
    io_tail = rec.last();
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

// Configuration options for recording a topology-independent 3-axis indirect PPM_DE sweep
// via `PpmGraphLiveBind` (shared between `PpmLevelGraphCache` and `EvolveLevelHostFree`).
struct PpmSharedIndirectSweepOpts {
  int riemann_solver = enzo::ppm::kPpmRiemannHLLC;
  bool run_prep_step = false;
  bool has_copy_old = true;
  bool init_pressure = true;
  bool has_colors = false;
  bool dual_energy = false;
  bool do_fb = false;
  bool has_subfaces = true;
  bool allow_cond_fb = false;
  std::uint32_t g_256 = 1u;
  std::uint32_t g_128 = 1u;
};

// Appends a complete topology-independent 3-axis indirect PPM_DE sweep reading live
// per-step bindings from `d_bind`. Supports both Tier A hardware-IF fallback gating
// (`allow_cond_fb = true`, used by `PpmLevelGraphCache`) and predicated fallback
// (`allow_cond_fb = false`, used inside `EvolveLevelHostFree` WHILE/IF graphs to stay
// within CUDA's depth-2 conditional nesting limit).
inline bool emit_ppm_shared_indirect_sweep(GraphRecorder &rec, const PpmGraphKernelTable &kt,
                                           const enzo::ppm::PpmGraphLiveBind *d_bind,
                                           const PpmSharedIndirectSweepOpts &opts) noexcept {
  if (!rec.ok() || d_bind == nullptr) {
    rec.fail();
    return false;
  }
  const Dim3 grid_256{opts.g_256, 1u, 1u};
  const Dim3 grid_128{opts.g_128, 1u, 1u};
  constexpr Dim3 kBlk256{256u, 1u, 1u};
  constexpr Dim3 kBlk128{128u, 1u, 1u};
  constexpr Dim3 kOne{1u, 1u, 1u};

  if (opts.run_prep_step) {
    rec.add_kernel(kt.prep_step_ind, kOne, kOne, 0u, d_bind);
  }
  if (opts.has_copy_old) {
    rec.add_kernel(kt.copy_old_ind, grid_256, kBlk256, 0u, d_bind);
  }
  if (opts.init_pressure) {
    rec.add_kernel(kt.init_pressure_ind, grid_256, kBlk256, 0u, d_bind);
  }
  const KernelHandle k3 = (opts.riemann_solver == enzo::ppm::kPpmRiemannTwoShock)
                              ? kt.stage3_twoshock_ind
                              : kt.stage3_hllc_ind;
  for (std::int32_t step = 0; rec.ok() && step < 3; ++step) {
    rec.add_kernel(kt.stage2_unif_clean_ind, grid_256, kBlk256, 0u, d_bind, step);
    rec.add_kernel(k3, grid_128, kBlk128, 0u, d_bind, step);
    if (opts.has_colors) {
      rec.add_kernel(kt.stage4_unif_upwind_ind, grid_256, kBlk256, 0u, d_bind, step);
    }
    if (rec.ok() && opts.do_fb) {
      if (opts.allow_cond_fb && rec.backend()->supports_conditional_nodes() &&
          kt.gate_fb_cond_ind) {
        CondHandle cond_fb{};
        if (!rec.backend()->create_conditional_handle(rec.graph(), 0u, cond_fb)) {
          rec.fail();
          return false;
        }
        const std::uint64_t ch_val = cond_fb.value;
        rec.add_kernel(kt.gate_fb_cond_ind, kOne, kOne, 0u, d_bind, ch_val);
        GraphRecorder body = rec.add_if_node(cond_fb);
        body.add_kernel(kt.stage3b_fb_ind, grid_128, kBlk128, 0u, d_bind, step);
        if (opts.has_colors) {
          body.add_kernel(kt.stage4_unif_ind, grid_256, kBlk256, 0u, d_bind, step);
        }
        if (!body.ok()) {
          rec.fail();
        }
      } else {
        rec.add_kernel(kt.stage3b_fb_pred_ind, grid_128, kBlk128, 0u, d_bind, step);
        if (opts.has_colors) {
          rec.add_kernel(kt.stage4_unif_fb_pred_ind, grid_256, kBlk256, 0u, d_bind, step);
        }
        rec.add_kernel(kt.clear_fb_flag_ind, kOne, kOne, 0u, d_bind);
      }
    }
    rec.add_kernel(kt.stage5_ind, grid_128, kBlk128, 0u, d_bind, step);
    if (opts.dual_energy) {
      rec.add_kernel(kt.stage6_ind, grid_256, kBlk256, 0u, d_bind, step);
    }
    if (opts.has_subfaces) {
      rec.add_kernel(kt.stage7_subface_ind, grid_256, kBlk256, 0u, d_bind, step);
    }
  }
  return rec.ok();
}

}  // namespace enzo::graph

#endif  // ENZO_GRAPH_PPM_GRAPH_RECORDER_H_
