/***********************************************************************
/
/  SHARED GPU GRAPH KERNEL WRAPPERS FOR 3D PPM_DE HYDRODYNAMICS
/
/  PURPOSE:
/    Thin vendor-neutral GPU entry points calling single-source helpers
/    from `ppm/PpmStageHelpers.h`. Included by:
/      - `EnzoGraphKernels_PPM.clcpp` (Intel Level Zero SPIR-V)
/      - `EnzoGraphKernels_PPM.cu`    (NVIDIA CUDA / AMD HIP)
/
************************************************************************/

#ifndef ENZO_GRAPH_KERNELS_PPM_IMPL_H_
#define ENZO_GRAPH_KERNELS_PPM_IMPL_H_

#include "graph/EnzoGraphKernelCompat.h"
#include "graph/GraphKernelUtils.h"
#include "ppm/PpmStageHelpers.h"

namespace enzo::ppm::graph_detail {

struct IndirectGroupCountDev {
  std::uint32_t gx;
  std::uint32_t gy;
  std::uint32_t gz;
};
static_assert(sizeof(IndirectGroupCountDev) == 12,
              "IndirectGroupCountDev must be 12 bytes to match IndirectGroupCount");

ENZO_HD inline void decode_tile_item(const std::int32_t *d_toffs, std::int32_t ng, std::int32_t bid,
                                     std::int32_t lid, std::int32_t tile_size, std::int32_t &out_g,
                                     std::int32_t &out_elem) noexcept {
  const std::int32_t g = enzo::graph_kern::warp_find_tile_segment(d_toffs, ng, bid);
  out_g = g;
  out_elem = (bid - d_toffs[g]) * tile_size + lid;
}

}  // namespace enzo::ppm::graph_detail

// Kernel -1: Fused batched device-to-device CopyBaryonFieldToOld / OldAccel (4096-elem tiles).
struct PpmCopyOldDescDev {
  Real *dst;
  const Real *src;
  std::size_t count;
};

ENZO_GRAPH_LAUNCH_BOUNDS(256, 4)
ENZO_GRAPH_GLOBAL void enzo_ppm_copy_old(ENZO_GRAPH_CPTR(PpmCopyOldDescDev) d_descs,
                                         ENZO_GRAPH_CPTR(std::int32_t) d_toffs,
                                         std::int32_t n_descs) {
  const std::int32_t bid = static_cast<std::int32_t>(ENZO_GRAPH_BID_X());
  const std::int32_t lid = static_cast<std::int32_t>(ENZO_GRAPH_LID_X());
  std::int32_t di = 0;
  std::int32_t elem = 0;
  enzo::ppm::graph_detail::decode_tile_item(d_toffs, n_descs, bid, lid, 4096, di, elem);
  const PpmCopyOldDescDev desc = d_descs[di];
  const std::size_t s0 = static_cast<std::size_t>(elem) & ~std::size_t(255u);
  const std::size_t end = (desc.count < s0 + 4096u) ? desc.count : (s0 + 4096u);
  for (std::size_t i = static_cast<std::size_t>(elem); i < end; i += 256u) {
    desc.dst[i] = desc.src[i];
  }
}

// Kernel 0: Initial 3D pressure evaluation into `kWsPres`.
ENZO_GRAPH_LAUNCH_BOUNDS(256, 3)
ENZO_GRAPH_GLOBAL void enzo_ppm_init_pressure(ENZO_GRAPH_CPTR(enzo::ppm::PpmGridDesc) d_descs,
                                              ENZO_GRAPH_CPTR(std::size_t) d_offs,
                                              ENZO_GRAPH_PTR(Real) d_ws, std::int32_t ng,
                                              std::uint64_t total_cells, std::int32_t prob_type,
                                              std::int32_t self_grav) {
  const std::uint64_t idx = static_cast<std::uint64_t>(ENZO_GRAPH_BID_X()) *
                                static_cast<std::uint64_t>(ENZO_GRAPH_BDIM_X()) +
                            static_cast<std::uint64_t>(ENZO_GRAPH_LID_X());
  if (idx >= total_cells) {
    return;
  }
  enzo::ppm::ppm_body_init_pressure(d_descs, d_offs, ng, static_cast<std::size_t>(total_cells),
                                    d_ws, prob_type, self_grav, static_cast<std::size_t>(idx));
}

// Stage 1a: CW84 shock flattening & mode-2 diffusion prepass.
ENZO_GRAPH_GLOBAL void enzo_ppm_stage1a(ENZO_GRAPH_CPTR(enzo::ppm::PpmGridDesc) d_descs,
                                        ENZO_GRAPH_CPTR(std::size_t) d_offs,
                                        ENZO_GRAPH_CPTR(Real) d_cw, ENZO_GRAPH_PTR(Real) d_ws,
                                        ENZO_GRAPH_CPTR(enzo::ppm::PpmSweepParams) d_bsp,
                                        std::int32_t ng, std::uint64_t total_cells,
                                        std::int32_t dir) {
  const std::uint64_t idx = static_cast<std::uint64_t>(ENZO_GRAPH_BID_X()) *
                                static_cast<std::uint64_t>(ENZO_GRAPH_BDIM_X()) +
                            static_cast<std::uint64_t>(ENZO_GRAPH_LID_X());
  if (idx >= total_cells) {
    return;
  }
  enzo::ppm::ppm_body_stage1a(d_descs, d_offs, ng, static_cast<std::size_t>(total_cells), d_cw,
                              d_ws, *d_bsp, dir, static_cast<std::size_t>(idx));
}

// Stage 1b: Finalize upwind flattening weights and interface diffusion coefficients.
ENZO_GRAPH_GLOBAL void enzo_ppm_stage1b(ENZO_GRAPH_CPTR(enzo::ppm::PpmGridDesc) d_descs,
                                        ENZO_GRAPH_CPTR(std::size_t) d_offs,
                                        ENZO_GRAPH_CPTR(Real) d_cw, ENZO_GRAPH_PTR(Real) d_ws,
                                        ENZO_GRAPH_CPTR(enzo::ppm::PpmSweepParams) d_bsp,
                                        ENZO_GRAPH_CPTR(enzo::ppm::PpmStepControl) d_ctrl,
                                        std::int32_t ng, std::uint64_t total_cells,
                                        std::int32_t dir) {
  const std::uint64_t idx = static_cast<std::uint64_t>(ENZO_GRAPH_BID_X()) *
                                static_cast<std::uint64_t>(ENZO_GRAPH_BDIM_X()) +
                            static_cast<std::uint64_t>(ENZO_GRAPH_LID_X());
  if (idx >= total_cells) {
    return;
  }
  enzo::ppm::ppm_body_stage1b(d_descs, d_offs, ng, static_cast<std::size_t>(total_cells), d_cw,
                              d_ws, *d_bsp, d_ctrl, dir, static_cast<std::size_t>(idx));
}

// Stage 2 (uniform clean, no flattening/steepening).
ENZO_GRAPH_LAUNCH_BOUNDS(256, 3)
ENZO_GRAPH_GLOBAL void enzo_ppm_stage2_unif_clean(
    ENZO_GRAPH_CPTR(enzo::ppm::PpmGridDesc) d_descs, ENZO_GRAPH_CPTR(std::int32_t) d_toffs,
    ENZO_GRAPH_CPTR(Real) d_cw, ENZO_GRAPH_PTR(Real) d_ws,
    ENZO_GRAPH_CPTR(enzo::ppm::PpmSweepParams) d_bsp, std::int32_t ng, std::int32_t ntiles,
    std::uint64_t total_cells, std::int32_t dir, std::int32_t prune0, std::int32_t prune1) {
  const std::int32_t bid = ENZO_GRAPH_BID_X();
  if (bid >= ntiles) {
    return;
  }
  std::int32_t g = 0;
  std::int32_t elem = 0;
  enzo::ppm::graph_detail::decode_tile_item(d_toffs, ng, bid, ENZO_GRAPH_LID_X(), 256, g, elem);
  enzo::ppm::ppm_body_stage2_unif_elem<true>(d_descs[g], *d_bsp, d_cw, d_ws,
                                             static_cast<std::size_t>(total_cells), dir, prune0,
                                             prune1, elem);
}

// Stage 2 (uniform full, with flattening/steepening).
ENZO_GRAPH_LAUNCH_BOUNDS(256, 2)
ENZO_GRAPH_GLOBAL void enzo_ppm_stage2_unif_full(
    ENZO_GRAPH_CPTR(enzo::ppm::PpmGridDesc) d_descs, ENZO_GRAPH_CPTR(std::int32_t) d_toffs,
    ENZO_GRAPH_CPTR(Real) d_cw, ENZO_GRAPH_PTR(Real) d_ws,
    ENZO_GRAPH_CPTR(enzo::ppm::PpmSweepParams) d_bsp, std::int32_t ng, std::int32_t ntiles,
    std::uint64_t total_cells, std::int32_t dir, std::int32_t prune0, std::int32_t prune1) {
  const std::int32_t bid = ENZO_GRAPH_BID_X();
  if (bid >= ntiles) {
    return;
  }
  std::int32_t g = 0;
  std::int32_t elem = 0;
  enzo::ppm::graph_detail::decode_tile_item(d_toffs, ng, bid, ENZO_GRAPH_LID_X(), 256, g, elem);
  enzo::ppm::ppm_body_stage2_unif_elem<false>(d_descs[g], *d_bsp, d_cw, d_ws,
                                              static_cast<std::size_t>(total_cells), dir, prune0,
                                              prune1, elem);
}

// Stage 2 (general non-uniform primitive reconstruction).
ENZO_GRAPH_GLOBAL void enzo_ppm_stage2_general(ENZO_GRAPH_CPTR(enzo::ppm::PpmGridDesc) d_descs,
                                               ENZO_GRAPH_CPTR(std::size_t) d_offs,
                                               ENZO_GRAPH_CPTR(Real) d_cw,
                                               ENZO_GRAPH_PTR(Real) d_ws,
                                               ENZO_GRAPH_CPTR(enzo::ppm::PpmSweepParams) d_bsp,
                                               ENZO_GRAPH_CPTR(enzo::ppm::PpmStepControl) d_ctrl,
                                               std::int32_t ng, std::uint64_t total_cells,
                                               std::int32_t dir) {
  const std::uint64_t idx = static_cast<std::uint64_t>(ENZO_GRAPH_BID_X()) *
                                static_cast<std::uint64_t>(ENZO_GRAPH_BDIM_X()) +
                            static_cast<std::uint64_t>(ENZO_GRAPH_LID_X());
  if (idx >= total_cells) {
    return;
  }
  enzo::ppm::ppm_body_stage2_general_cell(d_descs, d_offs, ng,
                                          static_cast<std::size_t>(total_cells), d_cw, d_ws, *d_bsp,
                                          d_ctrl, dir, static_cast<std::size_t>(idx));
}

// Stage 2a/2b (ConservativeReconstruction characteristic slopes + parabolas).
ENZO_GRAPH_GLOBAL void enzo_ppm_stage2a_cons(ENZO_GRAPH_CPTR(enzo::ppm::PpmGridDesc) d_descs,
                                             ENZO_GRAPH_CPTR(std::size_t) d_offs,
                                             ENZO_GRAPH_CPTR(Real) d_cw, ENZO_GRAPH_PTR(Real) d_ws,
                                             ENZO_GRAPH_CPTR(enzo::ppm::PpmSweepParams) d_bsp,
                                             ENZO_GRAPH_CPTR(enzo::ppm::PpmStepControl) d_ctrl,
                                             std::int32_t ng, std::uint64_t total_cells,
                                             std::int32_t dir) {
  const std::uint64_t idx = static_cast<std::uint64_t>(ENZO_GRAPH_BID_X()) *
                                static_cast<std::uint64_t>(ENZO_GRAPH_BDIM_X()) +
                            static_cast<std::uint64_t>(ENZO_GRAPH_LID_X());
  if (idx >= total_cells) {
    return;
  }
  enzo::ppm::ppm_body_stage2a_cons_cell(d_descs, d_offs, ng, static_cast<std::size_t>(total_cells),
                                        d_cw, d_ws, *d_bsp, d_ctrl, dir,
                                        static_cast<std::size_t>(idx));
}

ENZO_GRAPH_GLOBAL void enzo_ppm_stage2b_cons(ENZO_GRAPH_CPTR(enzo::ppm::PpmGridDesc) d_descs,
                                             ENZO_GRAPH_CPTR(std::size_t) d_offs,
                                             ENZO_GRAPH_CPTR(Real) d_cw, ENZO_GRAPH_PTR(Real) d_ws,
                                             ENZO_GRAPH_CPTR(enzo::ppm::PpmSweepParams) d_bsp,
                                             ENZO_GRAPH_CPTR(enzo::ppm::PpmStepControl) d_ctrl,
                                             std::int32_t ng, std::uint64_t total_cells,
                                             std::int32_t dir) {
  const std::uint64_t idx = static_cast<std::uint64_t>(ENZO_GRAPH_BID_X()) *
                                static_cast<std::uint64_t>(ENZO_GRAPH_BDIM_X()) +
                            static_cast<std::uint64_t>(ENZO_GRAPH_LID_X());
  if (idx >= total_cells) {
    return;
  }
  enzo::ppm::ppm_body_stage2b_cons_cell(d_descs, d_offs, ng, static_cast<std::size_t>(total_cells),
                                        d_cw, d_ws, *d_bsp, d_ctrl, dir,
                                        static_cast<std::size_t>(idx));
}

// Stage 3a: Primary Riemann solvers (TwoShock, HLLC, General).
ENZO_GRAPH_LAUNCH_BOUNDS(128, 4)
ENZO_GRAPH_GLOBAL void enzo_ppm_stage3_twoshock(
    ENZO_GRAPH_CPTR(enzo::ppm::PpmGridDesc) d_descs, ENZO_GRAPH_CPTR(std::int32_t) d_toffs,
    ENZO_GRAPH_CPTR(Real) d_cw, ENZO_GRAPH_PTR(Real) d_ws,
    ENZO_GRAPH_CPTR(enzo::ppm::PpmSweepParams) d_bsp,
    ENZO_GRAPH_PTR(enzo::ppm::PpmStepControl) d_ctrl, std::int32_t ng, std::int32_t ntiles,
    std::uint64_t total_cells, std::int32_t dir, std::int32_t prune0, std::int32_t prune1,
    std::int32_t do_fb_stage) {
  const std::int32_t bid = ENZO_GRAPH_BID_X();
  if (bid >= ntiles) {
    return;
  }
  std::int32_t g = 0;
  std::int32_t elem = 0;
  enzo::ppm::graph_detail::decode_tile_item(d_toffs, ng, bid, ENZO_GRAPH_LID_X(), 128, g, elem);
  std::int32_t *fb_ptr = (do_fb_stage != 0) ? &d_ctrl->fb_flag : nullptr;
  enzo::ppm::ppm_body_stage3_elem<enzo::ppm::kPpmRiemannTwoShock>(
      d_descs[g], *d_bsp, d_cw, d_ws, static_cast<std::size_t>(total_cells), dir, prune0, prune1,
      do_fb_stage != 0, fb_ptr, d_ctrl, elem);
}

ENZO_GRAPH_LAUNCH_BOUNDS(128, 4)
ENZO_GRAPH_GLOBAL void enzo_ppm_stage3_hllc(ENZO_GRAPH_CPTR(enzo::ppm::PpmGridDesc) d_descs,
                                            ENZO_GRAPH_CPTR(std::int32_t) d_toffs,
                                            ENZO_GRAPH_CPTR(Real) d_cw, ENZO_GRAPH_PTR(Real) d_ws,
                                            ENZO_GRAPH_CPTR(enzo::ppm::PpmSweepParams) d_bsp,
                                            ENZO_GRAPH_PTR(enzo::ppm::PpmStepControl) d_ctrl,
                                            std::int32_t ng, std::int32_t ntiles,
                                            std::uint64_t total_cells, std::int32_t dir,
                                            std::int32_t prune0, std::int32_t prune1,
                                            std::int32_t do_fb_stage) {
  const std::int32_t bid = ENZO_GRAPH_BID_X();
  if (bid >= ntiles) {
    return;
  }
  std::int32_t g = 0;
  std::int32_t elem = 0;
  enzo::ppm::graph_detail::decode_tile_item(d_toffs, ng, bid, ENZO_GRAPH_LID_X(), 128, g, elem);
  std::int32_t *fb_ptr = (do_fb_stage != 0) ? &d_ctrl->fb_flag : nullptr;
  enzo::ppm::ppm_body_stage3_elem<enzo::ppm::kPpmRiemannHLLC>(
      d_descs[g], *d_bsp, d_cw, d_ws, static_cast<std::size_t>(total_cells), dir, prune0, prune1,
      do_fb_stage != 0, fb_ptr, d_ctrl, elem);
}

ENZO_GRAPH_LAUNCH_BOUNDS(128, 4)
ENZO_GRAPH_GLOBAL void enzo_ppm_stage3_general(
    ENZO_GRAPH_CPTR(enzo::ppm::PpmGridDesc) d_descs, ENZO_GRAPH_CPTR(std::int32_t) d_toffs,
    ENZO_GRAPH_CPTR(Real) d_cw, ENZO_GRAPH_PTR(Real) d_ws,
    ENZO_GRAPH_CPTR(enzo::ppm::PpmSweepParams) d_bsp,
    ENZO_GRAPH_PTR(enzo::ppm::PpmStepControl) d_ctrl, std::int32_t ng, std::int32_t ntiles,
    std::uint64_t total_cells, std::int32_t dir, std::int32_t prune0, std::int32_t prune1,
    std::int32_t do_fb_stage) {
  const std::int32_t bid = ENZO_GRAPH_BID_X();
  if (bid >= ntiles) {
    return;
  }
  std::int32_t g = 0;
  std::int32_t elem = 0;
  enzo::ppm::graph_detail::decode_tile_item(d_toffs, ng, bid, ENZO_GRAPH_LID_X(), 128, g, elem);
  std::int32_t *fb_ptr = (do_fb_stage != 0) ? &d_ctrl->fb_flag : nullptr;
  enzo::ppm::ppm_body_stage3_elem<-1>(d_descs[g], *d_bsp, d_cw, d_ws,
                                      static_cast<std::size_t>(total_cells), dir, prune0, prune1,
                                      do_fb_stage != 0, fb_ptr, d_ctrl, elem);
}

// Stage 3b gating (Tier B+ hardware indirect dispatch on Intel Level Zero).
ENZO_GRAPH_GLOBAL void enzo_ppm_gate_fallback_indirect(
    ENZO_GRAPH_PTR(enzo::ppm::PpmStepControl) d_ctrl,
    ENZO_GRAPH_PTR(enzo::ppm::graph_detail::IndirectGroupCountDev) d_gc, std::uint32_t ntiles) {
  if (ENZO_GRAPH_GID_X() != 0) {
    return;
  }
  const bool active = (d_ctrl->fb_flag != 0);
  if (active) {
    d_ctrl->fb_used = 1;
    if (d_ctrl->d_fb_used_ext != nullptr) {
      *d_ctrl->d_fb_used_ext = 1;
    }
  }
  d_ctrl->fb_flag = 0;
  d_gc->gx = active ? ntiles : 0u;
  d_gc->gy = 1u;
  d_gc->gz = 1u;
}

#if defined(ENZO_GPU_GRAPH_CUDA) && defined(__CUDACC__) && !defined(ENZO_GPU_GRAPH_NO_RDC)
#if defined(CUDART_VERSION) && (CUDART_VERSION >= 12040)
// Stage 3b gating (Tier A CUDA 12.4+ hardware IF conditional node).
ENZO_GRAPH_GLOBAL void enzo_ppm_gate_fallback_cond(enzo::ppm::PpmStepControl *d_ctrl,
                                                   unsigned long long cond_handle) {
  if (ENZO_GRAPH_GID_X() != 0) {
    return;
  }
  const unsigned int active = (d_ctrl->fb_flag != 0) ? 1u : 0u;
  if (active != 0u) {
    d_ctrl->fb_used = 1;
    if (d_ctrl->d_fb_used_ext != nullptr) {
      *d_ctrl->d_fb_used_ext = 1;
    }
  }
  d_ctrl->fb_flag = 0;
  cudaGraphSetConditional(static_cast<cudaGraphConditionalHandle>(cond_handle), active);
}

ENZO_GRAPH_GLOBAL void enzo_ppm_gate_fallback_cond_ind(const enzo::ppm::PpmGraphLiveBind *d_bind,
                                                       unsigned long long cond_handle) {
  if (ENZO_GRAPH_GID_X() != 0) {
    return;
  }
  enzo::ppm::PpmStepControl *const d_ctrl = d_bind->d_ctrl;
  const unsigned int active = (d_ctrl != nullptr && d_ctrl->fb_flag != 0) ? 1u : 0u;
  if (active != 0u) {
    d_ctrl->fb_used = 1;
    if (d_ctrl->d_fb_used_ext != nullptr) {
      *d_ctrl->d_fb_used_ext = 1;
    }
  }
  if (d_ctrl != nullptr) {
    d_ctrl->fb_flag = 0;
  }
  cudaGraphSetConditional(static_cast<cudaGraphConditionalHandle>(cond_handle), active);
}
#endif
#endif

// Stage 3b: Direct HLL fallback (invoked under Tier A IF or Tier B+ indirect dispatch).
ENZO_GRAPH_GLOBAL void enzo_ppm_stage3b_fallback_direct(
    ENZO_GRAPH_CPTR(enzo::ppm::PpmGridDesc) d_descs, ENZO_GRAPH_CPTR(std::int32_t) d_toffs,
    ENZO_GRAPH_CPTR(Real) d_cw, ENZO_GRAPH_PTR(Real) d_ws,
    ENZO_GRAPH_CPTR(enzo::ppm::PpmSweepParams) d_bsp,
    ENZO_GRAPH_CPTR(enzo::ppm::PpmStepControl) d_ctrl, std::int32_t ng, std::int32_t ntiles,
    std::uint64_t total_cells, std::int32_t dir, std::int32_t prune0, std::int32_t prune1) {
  const std::int32_t bid = ENZO_GRAPH_BID_X();
  if (bid >= ntiles) {
    return;
  }
  std::int32_t g = 0;
  std::int32_t elem = 0;
  enzo::ppm::graph_detail::decode_tile_item(d_toffs, ng, bid, ENZO_GRAPH_LID_X(), 128, g, elem);
  enzo::ppm::ppm_body_stage3b_fallback_elem(d_descs[g], *d_bsp, d_cw, d_ws,
                                            static_cast<std::size_t>(total_cells), dir, prune0,
                                            prune1, d_ctrl, elem);
}

// Stage 3b: Predicated HLL fallback (Tier B generic path when IF & indirect are absent).
ENZO_GRAPH_GLOBAL void enzo_ppm_stage3b_fallback_predicated(
    ENZO_GRAPH_CPTR(enzo::ppm::PpmGridDesc) d_descs, ENZO_GRAPH_CPTR(std::int32_t) d_toffs,
    ENZO_GRAPH_CPTR(Real) d_cw, ENZO_GRAPH_PTR(Real) d_ws,
    ENZO_GRAPH_CPTR(enzo::ppm::PpmSweepParams) d_bsp,
    ENZO_GRAPH_CPTR(enzo::ppm::PpmStepControl) d_ctrl, std::int32_t ng, std::int32_t ntiles,
    std::uint64_t total_cells, std::int32_t dir, std::int32_t prune0, std::int32_t prune1) {
  if (d_ctrl->fb_flag == 0) {
    return;
  }
  const std::int32_t bid = ENZO_GRAPH_BID_X();
  if (bid >= ntiles) {
    return;
  }
  std::int32_t g = 0;
  std::int32_t elem = 0;
  enzo::ppm::graph_detail::decode_tile_item(d_toffs, ng, bid, ENZO_GRAPH_LID_X(), 128, g, elem);
  enzo::ppm::ppm_body_stage3b_fallback_elem(d_descs[g], *d_bsp, d_cw, d_ws,
                                            static_cast<std::size_t>(total_cells), dir, prune0,
                                            prune1, d_ctrl, elem);
}

ENZO_GRAPH_GLOBAL void enzo_ppm_clear_fb_flag(ENZO_GRAPH_PTR(enzo::ppm::PpmStepControl) d_ctrl) {
  if (ENZO_GRAPH_GID_X() != 0) {
    return;
  }
  if (d_ctrl->fb_flag != 0) {
    d_ctrl->fb_used = 1;
    if (d_ctrl->d_fb_used_ext != nullptr) {
      *d_ctrl->d_fb_used_ext = 1;
    }
    d_ctrl->fb_flag = 0;
  }
}

// Stage 4: Passive-colour advection (uniform tiled upwind-only fast path, REG<=64 4 blk/SM).
ENZO_GRAPH_LAUNCH_BOUNDS(256, 4)
ENZO_GRAPH_GLOBAL void enzo_ppm_stage4_unif_upwind(
    ENZO_GRAPH_CPTR(enzo::ppm::PpmGridDesc) d_descs, ENZO_GRAPH_CPTR(std::int32_t) d_toffs,
    ENZO_GRAPH_CPTR(Real) d_cw, ENZO_GRAPH_CPTR(std::int32_t) d_colnum, ENZO_GRAPH_CPTR(Real) d_ws,
    ENZO_GRAPH_PTR(Real) d_col_f, ENZO_GRAPH_CPTR(enzo::ppm::PpmSweepParams) d_bsp,
    ENZO_GRAPH_CPTR(enzo::ppm::PpmStepControl) d_ctrl, std::int32_t ng, std::int32_t ntiles,
    std::uint64_t total_cells, std::int32_t dir, std::int32_t prune0, std::int32_t prune1,
    std::int32_t c0, std::int32_t nchunk) {
  const std::int32_t bid = ENZO_GRAPH_BID_X();
  if (bid >= ntiles) {
    return;
  }
  std::int32_t g = 0;
  std::int32_t elem = 0;
  enzo::ppm::graph_detail::decode_tile_item(d_toffs, ng, bid, ENZO_GRAPH_LID_X(), 256, g, elem);
  enzo::ppm::ppm_body_stage4_unif_elem<true>(d_descs[g], *d_bsp, d_cw, d_colnum, d_ws, d_col_f,
                                             static_cast<std::size_t>(total_cells), dir, prune0,
                                             prune1, c0, nchunk, d_ctrl, elem);
}

// Stage 4: Passive-colour advection (uniform tiled general upwind/two-sided, plus non-uniform).
ENZO_GRAPH_LAUNCH_BOUNDS(256, 3)
ENZO_GRAPH_GLOBAL void enzo_ppm_stage4_unif(
    ENZO_GRAPH_CPTR(enzo::ppm::PpmGridDesc) d_descs, ENZO_GRAPH_CPTR(std::int32_t) d_toffs,
    ENZO_GRAPH_CPTR(Real) d_cw, ENZO_GRAPH_CPTR(std::int32_t) d_colnum, ENZO_GRAPH_CPTR(Real) d_ws,
    ENZO_GRAPH_PTR(Real) d_col_f, ENZO_GRAPH_CPTR(enzo::ppm::PpmSweepParams) d_bsp,
    ENZO_GRAPH_CPTR(enzo::ppm::PpmStepControl) d_ctrl, std::int32_t ng, std::int32_t ntiles,
    std::uint64_t total_cells, std::int32_t dir, std::int32_t prune0, std::int32_t prune1,
    std::int32_t c0, std::int32_t nchunk) {
  const std::int32_t bid = ENZO_GRAPH_BID_X();
  if (bid >= ntiles) {
    return;
  }
  std::int32_t g = 0;
  std::int32_t elem = 0;
  enzo::ppm::graph_detail::decode_tile_item(d_toffs, ng, bid, ENZO_GRAPH_LID_X(), 256, g, elem);
  enzo::ppm::ppm_body_stage4_unif_elem<false>(d_descs[g], *d_bsp, d_cw, d_colnum, d_ws, d_col_f,
                                              static_cast<std::size_t>(total_cells), dir, prune0,
                                              prune1, c0, nchunk, d_ctrl, elem);
}

// Predicated Stage 4 repair after Stage 3b fallback on DirectLaunch / Tier B paths:
// early-exits immediately when no Riemann cell triggered HLL fallback (`fb_flag == 0`),
// letting `stage4_unif_upwind` (4 blk/SM, half bandwidth) handle the 99.9%+ normal case.
ENZO_GRAPH_LAUNCH_BOUNDS(256, 3)
ENZO_GRAPH_GLOBAL void enzo_ppm_stage4_unif_fb_pred(
    ENZO_GRAPH_CPTR(enzo::ppm::PpmGridDesc) d_descs, ENZO_GRAPH_CPTR(std::int32_t) d_toffs,
    ENZO_GRAPH_CPTR(Real) d_cw, ENZO_GRAPH_CPTR(std::int32_t) d_colnum, ENZO_GRAPH_CPTR(Real) d_ws,
    ENZO_GRAPH_PTR(Real) d_col_f, ENZO_GRAPH_CPTR(enzo::ppm::PpmSweepParams) d_bsp,
    ENZO_GRAPH_CPTR(enzo::ppm::PpmStepControl) d_ctrl, std::int32_t ng, std::int32_t ntiles,
    std::uint64_t total_cells, std::int32_t dir, std::int32_t prune0, std::int32_t prune1,
    std::int32_t c0, std::int32_t nchunk) {
  if (d_ctrl->fb_flag == 0) {
    return;
  }
  const std::int32_t bid = ENZO_GRAPH_BID_X();
  if (bid >= ntiles) {
    return;
  }
  std::int32_t g = 0;
  std::int32_t elem = 0;
  enzo::ppm::graph_detail::decode_tile_item(d_toffs, ng, bid, ENZO_GRAPH_LID_X(), 256, g, elem);
  enzo::ppm::ppm_body_stage4_unif_elem<false>(d_descs[g], *d_bsp, d_cw, d_colnum, d_ws, d_col_f,
                                              static_cast<std::size_t>(total_cells), dir, prune0,
                                              prune1, c0, nchunk, d_ctrl, elem);
}

ENZO_GRAPH_GLOBAL void enzo_ppm_stage4_general(
    ENZO_GRAPH_CPTR(enzo::ppm::PpmGridDesc) d_descs, ENZO_GRAPH_CPTR(std::size_t) d_offs,
    ENZO_GRAPH_CPTR(Real) d_cw, ENZO_GRAPH_CPTR(std::int32_t) d_colnum, ENZO_GRAPH_CPTR(Real) d_ws,
    ENZO_GRAPH_PTR(Real) d_col_f, ENZO_GRAPH_CPTR(enzo::ppm::PpmSweepParams) d_bsp,
    ENZO_GRAPH_CPTR(enzo::ppm::PpmStepControl) d_ctrl, std::int32_t ng, std::uint64_t total_cells,
    std::int32_t dir, std::int32_t c0, std::int32_t nchunk) {
  const std::uint64_t idx = static_cast<std::uint64_t>(ENZO_GRAPH_BID_X()) *
                                static_cast<std::uint64_t>(ENZO_GRAPH_BDIM_X()) +
                            static_cast<std::uint64_t>(ENZO_GRAPH_LID_X());
  if (idx >= total_cells) {
    return;
  }
  enzo::ppm::ppm_body_stage4_general_cell(
      d_descs, d_offs, ng, static_cast<std::size_t>(total_cells), d_cw, d_colnum, d_ws, d_col_f,
      *d_bsp, d_ctrl, dir, c0, nchunk, static_cast<std::size_t>(idx));
}

ENZO_GRAPH_GLOBAL void enzo_ppm_stage4_multichunk_update(
    ENZO_GRAPH_CPTR(enzo::ppm::PpmGridDesc) d_descs, ENZO_GRAPH_CPTR(std::size_t) d_offs,
    ENZO_GRAPH_CPTR(std::int32_t) d_colnum, ENZO_GRAPH_CPTR(Real) d_col_f,
    ENZO_GRAPH_CPTR(enzo::ppm::PpmSweepParams) d_bsp,
    ENZO_GRAPH_CPTR(enzo::ppm::PpmStepControl) d_ctrl, std::int32_t ng, std::uint64_t total_cells,
    std::int32_t dir, std::int32_t prune0, std::int32_t prune1, std::int32_t c0,
    std::int32_t nchunk) {
  if (d_ctrl != nullptr && d_ctrl->err_flag != 0) {
    return;
  }
  const std::uint64_t idx = static_cast<std::uint64_t>(ENZO_GRAPH_BID_X()) *
                                static_cast<std::uint64_t>(ENZO_GRAPH_BDIM_X()) +
                            static_cast<std::uint64_t>(ENZO_GRAPH_LID_X());
  if (idx >= total_cells) {
    return;
  }
  enzo::ppm::ppm_body_stage4_multichunk_update_cell(
      d_descs, d_offs, ng, static_cast<std::size_t>(total_cells), d_colnum, d_col_f, *d_bsp, dir,
      prune0, prune1, c0, nchunk, static_cast<std::size_t>(idx));
}

ENZO_GRAPH_GLOBAL void enzo_ppm_stage4_multichunk_subface(
    ENZO_GRAPH_CPTR(enzo::ppm::PpmGridDesc) d_descs, ENZO_GRAPH_CPTR(std::int32_t) d_colnum,
    ENZO_GRAPH_CPTR(Real) d_col_f, ENZO_GRAPH_CPTR(enzo::ppm::PpmSubgridFaceDesc) d_sfd,
    ENZO_GRAPH_CPTR(std::size_t) d_sfo, ENZO_GRAPH_CPTR(enzo::ppm::PpmStepControl) d_ctrl,
    std::int32_t n_sf, std::uint64_t n_fe, std::uint64_t total_cells, std::int32_t dir,
    std::int32_t c0, std::int32_t nchunk) {
  if (d_ctrl != nullptr && d_ctrl->err_flag != 0) {
    return;
  }
  const std::uint64_t eidx = static_cast<std::uint64_t>(ENZO_GRAPH_BID_X()) *
                                 static_cast<std::uint64_t>(ENZO_GRAPH_BDIM_X()) +
                             static_cast<std::uint64_t>(ENZO_GRAPH_LID_X());
  if (eidx >= n_fe) {
    return;
  }
  enzo::ppm::ppm_body_stage4_multichunk_subface_elem(d_descs, d_colnum, d_col_f, d_sfd, d_sfo, n_sf,
                                                     static_cast<std::size_t>(total_cells), dir, c0,
                                                     nchunk, static_cast<std::size_t>(eidx));
}

// Stage 5: Conservative Eulerian update + gravity source + fused passive colours.
ENZO_GRAPH_LAUNCH_BOUNDS(128, 6)
ENZO_GRAPH_GLOBAL void enzo_ppm_stage5(
    ENZO_GRAPH_CPTR(enzo::ppm::PpmGridDesc) d_descs, ENZO_GRAPH_CPTR(std::int32_t) d_toffs,
    ENZO_GRAPH_CPTR(Real) d_cw, ENZO_GRAPH_CPTR(std::int32_t) d_colnum, ENZO_GRAPH_PTR(Real) d_ws,
    ENZO_GRAPH_CPTR(Real) d_fused_col_f, ENZO_GRAPH_CPTR(enzo::ppm::PpmSweepParams) d_bsp,
    ENZO_GRAPH_PTR(enzo::ppm::PpmStepControl) d_ctrl, std::int32_t ng, std::int32_t ntiles,
    std::uint64_t total_cells, std::int32_t dir, std::int32_t prune0, std::int32_t prune1,
    std::int32_t is_last_pruned) {
  if (d_ctrl != nullptr && d_ctrl->err_flag != 0) {
    return;
  }
  const std::int32_t bid = ENZO_GRAPH_BID_X();
  if (bid >= ntiles) {
    return;
  }
  std::int32_t g = 0;
  std::int32_t elem = 0;
  enzo::ppm::graph_detail::decode_tile_item(d_toffs, ng, bid, ENZO_GRAPH_LID_X(), 128, g, elem);
  enzo::ppm::ppm_body_stage5_elem(d_descs[g], *d_bsp, d_cw, d_colnum, d_ws, d_fused_col_f,
                                  &d_ctrl->err_flag, d_ctrl, static_cast<std::size_t>(total_cells),
                                  dir, prune0, prune1, is_last_pruned != 0, elem);
}

// Stage 6: Dual-energy synchronization (`pgas2d_dual`).
ENZO_GRAPH_LAUNCH_BOUNDS(256, 4)
ENZO_GRAPH_GLOBAL void enzo_ppm_stage6(
    ENZO_GRAPH_CPTR(enzo::ppm::PpmGridDesc) d_descs, ENZO_GRAPH_CPTR(std::int32_t) d_toffs,
    ENZO_GRAPH_CPTR(Real) d_ws, ENZO_GRAPH_CPTR(enzo::ppm::PpmSweepParams) d_bsp,
    ENZO_GRAPH_CPTR(enzo::ppm::PpmStepControl) d_ctrl, std::int32_t ng, std::int32_t ntiles,
    std::uint64_t total_cells, std::int32_t dir, std::int32_t prune0, std::int32_t prune1,
    std::int32_t is_last_pruned) {
  if (d_ctrl != nullptr && d_ctrl->err_flag != 0) {
    return;
  }
  const std::int32_t bid = ENZO_GRAPH_BID_X();
  if (bid >= ntiles) {
    return;
  }
  std::int32_t g = 0;
  std::int32_t elem = 0;
  enzo::ppm::graph_detail::decode_tile_item(d_toffs, ng, bid, ENZO_GRAPH_LID_X(), 256, g, elem);
  enzo::ppm::ppm_body_stage6_elem(d_descs[g], *d_bsp, d_ws, static_cast<std::size_t>(total_cells),
                                  dir, prune0, prune1, is_last_pruned != 0, elem);
}

// Stage 7: Subgrid boundary flux recording.
ENZO_GRAPH_GLOBAL void enzo_ppm_stage7_subface(
    ENZO_GRAPH_CPTR(enzo::ppm::PpmGridDesc) d_descs, ENZO_GRAPH_CPTR(std::int32_t) d_colnum,
    ENZO_GRAPH_CPTR(Real) d_ws, ENZO_GRAPH_CPTR(Real) d_fused_col_f,
    ENZO_GRAPH_CPTR(enzo::ppm::PpmSubgridFaceDesc) d_sfd, ENZO_GRAPH_CPTR(std::size_t) d_sfo,
    ENZO_GRAPH_CPTR(enzo::ppm::PpmSweepParams) d_bsp,
    ENZO_GRAPH_CPTR(enzo::ppm::PpmStepControl) d_ctrl, std::int32_t n_sf, std::uint64_t n_fe,
    std::uint64_t total_cells, std::int32_t dir) {
  if (d_ctrl != nullptr && d_ctrl->err_flag != 0) {
    return;
  }
  const std::uint64_t eidx = static_cast<std::uint64_t>(ENZO_GRAPH_BID_X()) *
                                 static_cast<std::uint64_t>(ENZO_GRAPH_BDIM_X()) +
                             static_cast<std::uint64_t>(ENZO_GRAPH_LID_X());
  if (eidx >= n_fe) {
    return;
  }
  enzo::ppm::ppm_body_stage7_subface_elem(d_descs, d_colnum, d_ws, d_fused_col_f, d_sfd, d_sfo,
                                          *d_bsp, n_sf, static_cast<std::size_t>(total_cells), dir,
                                          static_cast<std::size_t>(eidx));
}

// =========================================================================
// Indirect grid-stride PPM kernels reading `PpmGraphLiveBind` for topology-
// independent `SharedPpmGraph` replay across all AMR levels & `ixyz` perms.
// =========================================================================

ENZO_GRAPH_GLOBAL void enzo_ppm_prep_step_ind(ENZO_GRAPH_CPTR(enzo::ppm::PpmGraphLiveBind) d_bind) {
  if (ENZO_GRAPH_GID_X() != 0) {
    return;
  }
  const enzo::ppm::PpmGraphLiveBind &b = *d_bind;
  if (b.d_ctrl != nullptr) {
    b.d_ctrl->dt_override = b.dt_override;
    b.d_ctrl->use_dt_override = b.use_dt_override;
    b.d_ctrl->err_flag = 0;
    b.d_ctrl->fb_flag = 0;
    b.d_ctrl->fb_used = 0;
    b.d_ctrl->d_err_ext = b.d_err_ext;
    b.d_ctrl->d_fb_used_ext = b.d_fb_used_ext;
  }
}

ENZO_GRAPH_LAUNCH_BOUNDS(256, 4)
ENZO_GRAPH_GLOBAL void enzo_ppm_copy_old_ind(ENZO_GRAPH_CPTR(enzo::ppm::PpmGraphLiveBind) d_bind) {
  const std::int32_t nt = d_bind->n_copy_old_tiles;
  const std::int32_t n_descs = d_bind->n_copy_old;
  if (nt <= 0 || n_descs <= 0) {
    return;
  }
  const auto *d_descs = static_cast<const PpmCopyOldDescDev *>(d_bind->d_copy_old);
  const std::int32_t *d_toffs = d_bind->d_copy_old_toffs;
  const std::int32_t lid = static_cast<std::int32_t>(ENZO_GRAPH_LID_X());
  const std::int32_t gdim = static_cast<std::int32_t>(ENZO_GRAPH_GDIM_X());
  for (std::int32_t bid = static_cast<std::int32_t>(ENZO_GRAPH_BID_X()); bid < nt; bid += gdim) {
    std::int32_t di = 0;
    std::int32_t elem = 0;
    enzo::ppm::graph_detail::decode_tile_item(d_toffs, n_descs, bid, lid, 4096, di, elem);
    const PpmCopyOldDescDev desc = d_descs[di];
    const std::size_t s0 = static_cast<std::size_t>(elem) & ~std::size_t(255u);
    const std::size_t end = (desc.count < s0 + 4096u) ? desc.count : (s0 + 4096u);
    for (std::size_t i = static_cast<std::size_t>(elem); i < end; i += 256u) {
      desc.dst[i] = desc.src[i];
    }
  }
}

ENZO_GRAPH_LAUNCH_BOUNDS(256, 3)
ENZO_GRAPH_GLOBAL void enzo_ppm_init_pressure_ind(ENZO_GRAPH_CPTR(enzo::ppm::PpmGraphLiveBind)
                                                      d_bind) {
  const std::uint64_t tc = d_bind->total_cells;
  const auto *d_descs = d_bind->d_descs;
  const auto *d_offs = d_bind->d_offs;
  Real *d_ws = d_bind->d_ws;
  const std::int32_t ng = d_bind->ng;
  const std::int32_t prob_type = d_bind->prob_type;
  const std::int32_t self_grav = d_bind->self_grav;
  const std::uint64_t stride = static_cast<std::uint64_t>(ENZO_GRAPH_GDIM_X()) *
                               static_cast<std::uint64_t>(ENZO_GRAPH_BDIM_X());
  for (std::uint64_t idx = static_cast<std::uint64_t>(ENZO_GRAPH_BID_X()) *
                               static_cast<std::uint64_t>(ENZO_GRAPH_BDIM_X()) +
                           static_cast<std::uint64_t>(ENZO_GRAPH_LID_X());
       idx < tc; idx += stride) {
    enzo::ppm::ppm_body_init_pressure(d_descs, d_offs, ng, static_cast<std::size_t>(tc), d_ws,
                                      prob_type, self_grav, static_cast<std::size_t>(idx));
  }
}

ENZO_GRAPH_LAUNCH_BOUNDS(256, 3)
ENZO_GRAPH_GLOBAL void enzo_ppm_stage2_unif_clean_ind(ENZO_GRAPH_CPTR(enzo::ppm::PpmGraphLiveBind)
                                                          d_bind,
                                                      std::int32_t step) {
  const std::int32_t dir = d_bind->step_dir[step];
  const std::int32_t nt = d_bind->n_pad1_256[step];
  if (dir < 0 || nt <= 0) {
    return;
  }
  const auto *d_descs = d_bind->d_descs;
  const std::int32_t *d_toffs = d_bind->d_pad1_256[step];
  const Real *d_cw = d_bind->d_cw;
  Real *d_ws = d_bind->d_ws;
  const enzo::ppm::PpmSweepParams *d_bsp = d_bind->d_base_sp;
  const std::int32_t ng = d_bind->ng;
  const std::size_t tc = static_cast<std::size_t>(d_bind->total_cells);
  const std::int32_t p0 = d_bind->step_prune0[step];
  const std::int32_t p1 = d_bind->step_prune1[step];
  const std::int32_t lid = static_cast<std::int32_t>(ENZO_GRAPH_LID_X());
  const std::int32_t gdim = static_cast<std::int32_t>(ENZO_GRAPH_GDIM_X());
  for (std::int32_t bid = static_cast<std::int32_t>(ENZO_GRAPH_BID_X()); bid < nt; bid += gdim) {
    std::int32_t g = 0;
    std::int32_t elem = 0;
    enzo::ppm::graph_detail::decode_tile_item(d_toffs, ng, bid, lid, 256, g, elem);
    enzo::ppm::ppm_body_stage2_unif_elem<true>(d_descs[g], *d_bsp, d_cw, d_ws, tc, dir, p0, p1,
                                               elem);
  }
}

ENZO_GRAPH_LAUNCH_BOUNDS(128, 4)
ENZO_GRAPH_GLOBAL void enzo_ppm_stage3_hllc_ind(ENZO_GRAPH_CPTR(enzo::ppm::PpmGraphLiveBind) d_bind,
                                                std::int32_t step) {
  const std::int32_t dir = d_bind->step_dir[step];
  const std::int32_t nt = d_bind->n_iface_128[step];
  if (dir < 0 || nt <= 0) {
    return;
  }
  const auto *d_descs = d_bind->d_descs;
  const std::int32_t *d_toffs = d_bind->d_iface_128[step];
  const Real *d_cw = d_bind->d_cw;
  Real *d_ws = d_bind->d_ws;
  const enzo::ppm::PpmSweepParams *d_bsp = d_bind->d_base_sp;
  enzo::ppm::PpmStepControl *d_ctrl = d_bind->d_ctrl;
  const std::int32_t ng = d_bind->ng;
  const std::size_t tc = static_cast<std::size_t>(d_bind->total_cells);
  const std::int32_t p0 = d_bind->step_prune0[step];
  const std::int32_t p1 = d_bind->step_prune1[step];
  const bool do_fb = (d_bind->do_fb != 0);
  std::int32_t *fb_ptr = do_fb ? &d_ctrl->fb_flag : nullptr;
  const std::int32_t lid = static_cast<std::int32_t>(ENZO_GRAPH_LID_X());
  const std::int32_t gdim = static_cast<std::int32_t>(ENZO_GRAPH_GDIM_X());
  for (std::int32_t bid = static_cast<std::int32_t>(ENZO_GRAPH_BID_X()); bid < nt; bid += gdim) {
    std::int32_t g = 0;
    std::int32_t elem = 0;
    enzo::ppm::graph_detail::decode_tile_item(d_toffs, ng, bid, lid, 128, g, elem);
    enzo::ppm::ppm_body_stage3_elem<enzo::ppm::kPpmRiemannHLLC>(
        d_descs[g], *d_bsp, d_cw, d_ws, tc, dir, p0, p1, do_fb, fb_ptr, d_ctrl, elem);
  }
}

ENZO_GRAPH_LAUNCH_BOUNDS(128, 4)
ENZO_GRAPH_GLOBAL void enzo_ppm_stage3_twoshock_ind(ENZO_GRAPH_CPTR(enzo::ppm::PpmGraphLiveBind)
                                                        d_bind,
                                                    std::int32_t step) {
  const std::int32_t dir = d_bind->step_dir[step];
  const std::int32_t nt = d_bind->n_iface_128[step];
  if (dir < 0 || nt <= 0) {
    return;
  }
  const auto *d_descs = d_bind->d_descs;
  const std::int32_t *d_toffs = d_bind->d_iface_128[step];
  const Real *d_cw = d_bind->d_cw;
  Real *d_ws = d_bind->d_ws;
  const enzo::ppm::PpmSweepParams *d_bsp = d_bind->d_base_sp;
  enzo::ppm::PpmStepControl *d_ctrl = d_bind->d_ctrl;
  const std::int32_t ng = d_bind->ng;
  const std::size_t tc = static_cast<std::size_t>(d_bind->total_cells);
  const std::int32_t p0 = d_bind->step_prune0[step];
  const std::int32_t p1 = d_bind->step_prune1[step];
  const bool do_fb = (d_bind->do_fb != 0);
  std::int32_t *fb_ptr = do_fb ? &d_ctrl->fb_flag : nullptr;
  const std::int32_t lid = static_cast<std::int32_t>(ENZO_GRAPH_LID_X());
  const std::int32_t gdim = static_cast<std::int32_t>(ENZO_GRAPH_GDIM_X());
  for (std::int32_t bid = static_cast<std::int32_t>(ENZO_GRAPH_BID_X()); bid < nt; bid += gdim) {
    std::int32_t g = 0;
    std::int32_t elem = 0;
    enzo::ppm::graph_detail::decode_tile_item(d_toffs, ng, bid, lid, 128, g, elem);
    enzo::ppm::ppm_body_stage3_elem<enzo::ppm::kPpmRiemannTwoShock>(
        d_descs[g], *d_bsp, d_cw, d_ws, tc, dir, p0, p1, do_fb, fb_ptr, d_ctrl, elem);
  }
}

ENZO_GRAPH_LAUNCH_BOUNDS(256, 4)
ENZO_GRAPH_GLOBAL void enzo_ppm_stage4_unif_upwind_ind(ENZO_GRAPH_CPTR(enzo::ppm::PpmGraphLiveBind)
                                                           d_bind,
                                                       std::int32_t step) {
  const std::int32_t dir = d_bind->step_dir[step];
  const std::int32_t nt = d_bind->n_iface_256[step];
  const std::int32_t nchunk = d_bind->max_ncolors;
  if (dir < 0 || nt <= 0 || nchunk <= 0) {
    return;
  }
  const auto *d_descs = d_bind->d_descs;
  const std::int32_t *d_toffs = d_bind->d_iface_256[step];
  const Real *d_cw = d_bind->d_cw;
  const int *d_colnum = d_bind->d_colnum;
  const Real *d_ws = d_bind->d_ws;
  Real *d_col_f = d_bind->d_col_ws;
  const enzo::ppm::PpmSweepParams *d_bsp = d_bind->d_base_sp;
  const enzo::ppm::PpmStepControl *d_ctrl = d_bind->d_ctrl;
  const std::int32_t ng = d_bind->ng;
  const std::size_t tc = static_cast<std::size_t>(d_bind->total_cells);
  const std::int32_t p0 = d_bind->step_prune0[step];
  const std::int32_t p1 = d_bind->step_prune1[step];
  const std::int32_t lid = static_cast<std::int32_t>(ENZO_GRAPH_LID_X());
  const std::int32_t gdim = static_cast<std::int32_t>(ENZO_GRAPH_GDIM_X());
  for (std::int32_t bid = static_cast<std::int32_t>(ENZO_GRAPH_BID_X()); bid < nt; bid += gdim) {
    std::int32_t g = 0;
    std::int32_t elem = 0;
    enzo::ppm::graph_detail::decode_tile_item(d_toffs, ng, bid, lid, 256, g, elem);
    enzo::ppm::ppm_body_stage4_unif_elem<true>(d_descs[g], *d_bsp, d_cw, d_colnum, d_ws, d_col_f,
                                               tc, dir, p0, p1, 0, nchunk, d_ctrl, elem);
  }
}

ENZO_GRAPH_GLOBAL void enzo_ppm_stage3b_fallback_ind(ENZO_GRAPH_CPTR(enzo::ppm::PpmGraphLiveBind)
                                                         d_bind,
                                                     std::int32_t step) {
  const std::int32_t dir = d_bind->step_dir[step];
  const std::int32_t nt = d_bind->n_iface_128[step];
  if (dir < 0 || nt <= 0) {
    return;
  }
  const auto *d_descs = d_bind->d_descs;
  const std::int32_t *d_toffs = d_bind->d_iface_128[step];
  const Real *d_cw = d_bind->d_cw;
  Real *d_ws = d_bind->d_ws;
  const enzo::ppm::PpmSweepParams *d_bsp = d_bind->d_base_sp;
  const enzo::ppm::PpmStepControl *d_ctrl = d_bind->d_ctrl;
  const std::int32_t ng = d_bind->ng;
  const std::size_t tc = static_cast<std::size_t>(d_bind->total_cells);
  const std::int32_t p0 = d_bind->step_prune0[step];
  const std::int32_t p1 = d_bind->step_prune1[step];
  const std::int32_t lid = static_cast<std::int32_t>(ENZO_GRAPH_LID_X());
  const std::int32_t gdim = static_cast<std::int32_t>(ENZO_GRAPH_GDIM_X());
  for (std::int32_t bid = static_cast<std::int32_t>(ENZO_GRAPH_BID_X()); bid < nt; bid += gdim) {
    std::int32_t g = 0;
    std::int32_t elem = 0;
    enzo::ppm::graph_detail::decode_tile_item(d_toffs, ng, bid, lid, 128, g, elem);
    enzo::ppm::ppm_body_stage3b_fallback_elem(d_descs[g], *d_bsp, d_cw, d_ws, tc, dir, p0, p1,
                                              d_ctrl, elem);
  }
}

ENZO_GRAPH_LAUNCH_BOUNDS(256, 3)
ENZO_GRAPH_GLOBAL void enzo_ppm_stage4_unif_ind(ENZO_GRAPH_CPTR(enzo::ppm::PpmGraphLiveBind) d_bind,
                                                std::int32_t step) {
  const std::int32_t dir = d_bind->step_dir[step];
  const std::int32_t nt = d_bind->n_iface_256[step];
  const std::int32_t nchunk = d_bind->max_ncolors;
  if (dir < 0 || nt <= 0 || nchunk <= 0) {
    return;
  }
  const auto *d_descs = d_bind->d_descs;
  const std::int32_t *d_toffs = d_bind->d_iface_256[step];
  const Real *d_cw = d_bind->d_cw;
  const int *d_colnum = d_bind->d_colnum;
  const Real *d_ws = d_bind->d_ws;
  Real *d_col_f = d_bind->d_col_ws;
  const enzo::ppm::PpmSweepParams *d_bsp = d_bind->d_base_sp;
  const enzo::ppm::PpmStepControl *d_ctrl = d_bind->d_ctrl;
  const std::int32_t ng = d_bind->ng;
  const std::size_t tc = static_cast<std::size_t>(d_bind->total_cells);
  const std::int32_t p0 = d_bind->step_prune0[step];
  const std::int32_t p1 = d_bind->step_prune1[step];
  const std::int32_t lid = static_cast<std::int32_t>(ENZO_GRAPH_LID_X());
  const std::int32_t gdim = static_cast<std::int32_t>(ENZO_GRAPH_GDIM_X());
  for (std::int32_t bid = static_cast<std::int32_t>(ENZO_GRAPH_BID_X()); bid < nt; bid += gdim) {
    std::int32_t g = 0;
    std::int32_t elem = 0;
    enzo::ppm::graph_detail::decode_tile_item(d_toffs, ng, bid, lid, 256, g, elem);
    enzo::ppm::ppm_body_stage4_unif_elem<false>(d_descs[g], *d_bsp, d_cw, d_colnum, d_ws, d_col_f,
                                                tc, dir, p0, p1, 0, nchunk, d_ctrl, elem);
  }
}

// Predicated indirect Stage 3b/4 fallback & clear kernels for depth-2 host-free
// burst graphs (no depth-3 CUDA IF node needed; skips in 1 load when fb_flag == 0).
ENZO_GRAPH_GLOBAL void enzo_ppm_stage3b_fallback_pred_ind(
    ENZO_GRAPH_CPTR(enzo::ppm::PpmGraphLiveBind) d_bind, std::int32_t step) {
  const enzo::ppm::PpmStepControl *d_ctrl = d_bind->d_ctrl;
  if (d_ctrl == nullptr || d_ctrl->fb_flag == 0) {
    return;
  }
  const std::int32_t dir = d_bind->step_dir[step];
  const std::int32_t nt = d_bind->n_iface_128[step];
  if (dir < 0 || nt <= 0) {
    return;
  }
  const auto *d_descs = d_bind->d_descs;
  const std::int32_t *d_toffs = d_bind->d_iface_128[step];
  const Real *d_cw = d_bind->d_cw;
  Real *d_ws = d_bind->d_ws;
  const enzo::ppm::PpmSweepParams *d_bsp = d_bind->d_base_sp;
  const std::int32_t ng = d_bind->ng;
  const std::size_t tc = static_cast<std::size_t>(d_bind->total_cells);
  const std::int32_t p0 = d_bind->step_prune0[step];
  const std::int32_t p1 = d_bind->step_prune1[step];
  const std::int32_t lid = static_cast<std::int32_t>(ENZO_GRAPH_LID_X());
  const std::int32_t gdim = static_cast<std::int32_t>(ENZO_GRAPH_GDIM_X());
  for (std::int32_t bid = static_cast<std::int32_t>(ENZO_GRAPH_BID_X()); bid < nt; bid += gdim) {
    std::int32_t g = 0;
    std::int32_t elem = 0;
    enzo::ppm::graph_detail::decode_tile_item(d_toffs, ng, bid, lid, 128, g, elem);
    enzo::ppm::ppm_body_stage3b_fallback_elem(d_descs[g], *d_bsp, d_cw, d_ws, tc, dir, p0, p1,
                                              d_ctrl, elem);
  }
}

ENZO_GRAPH_LAUNCH_BOUNDS(256, 3)
ENZO_GRAPH_GLOBAL void enzo_ppm_stage4_unif_fb_pred_ind(ENZO_GRAPH_CPTR(enzo::ppm::PpmGraphLiveBind)
                                                            d_bind,
                                                        std::int32_t step) {
  const enzo::ppm::PpmStepControl *d_ctrl = d_bind->d_ctrl;
  if (d_ctrl == nullptr || d_ctrl->fb_flag == 0) {
    return;
  }
  const std::int32_t dir = d_bind->step_dir[step];
  const std::int32_t nt = d_bind->n_iface_256[step];
  const std::int32_t nchunk = d_bind->max_ncolors;
  if (dir < 0 || nt <= 0 || nchunk <= 0) {
    return;
  }
  const auto *d_descs = d_bind->d_descs;
  const std::int32_t *d_toffs = d_bind->d_iface_256[step];
  const Real *d_cw = d_bind->d_cw;
  const int *d_colnum = d_bind->d_colnum;
  const Real *d_ws = d_bind->d_ws;
  Real *d_col_f = d_bind->d_col_ws;
  const enzo::ppm::PpmSweepParams *d_bsp = d_bind->d_base_sp;
  const std::int32_t ng = d_bind->ng;
  const std::size_t tc = static_cast<std::size_t>(d_bind->total_cells);
  const std::int32_t p0 = d_bind->step_prune0[step];
  const std::int32_t p1 = d_bind->step_prune1[step];
  const std::int32_t lid = static_cast<std::int32_t>(ENZO_GRAPH_LID_X());
  const std::int32_t gdim = static_cast<std::int32_t>(ENZO_GRAPH_GDIM_X());
  for (std::int32_t bid = static_cast<std::int32_t>(ENZO_GRAPH_BID_X()); bid < nt; bid += gdim) {
    std::int32_t g = 0;
    std::int32_t elem = 0;
    enzo::ppm::graph_detail::decode_tile_item(d_toffs, ng, bid, lid, 256, g, elem);
    enzo::ppm::ppm_body_stage4_unif_elem<false>(d_descs[g], *d_bsp, d_cw, d_colnum, d_ws, d_col_f,
                                                tc, dir, p0, p1, 0, nchunk, d_ctrl, elem);
  }
}

ENZO_GRAPH_GLOBAL void enzo_ppm_clear_fb_flag_ind(ENZO_GRAPH_CPTR(enzo::ppm::PpmGraphLiveBind)
                                                      d_bind) {
  if (ENZO_GRAPH_GID_X() != 0) {
    return;
  }
  enzo::ppm::PpmStepControl *const d_ctrl = d_bind->d_ctrl;
  if (d_ctrl != nullptr && d_ctrl->fb_flag != 0) {
    d_ctrl->fb_used = 1;
    if (d_ctrl->d_fb_used_ext != nullptr) {
      *d_ctrl->d_fb_used_ext = 1;
    }
    d_ctrl->fb_flag = 0;
  }
}

ENZO_GRAPH_LAUNCH_BOUNDS(128, 6)
ENZO_GRAPH_GLOBAL void enzo_ppm_stage5_ind(ENZO_GRAPH_CPTR(enzo::ppm::PpmGraphLiveBind) d_bind,
                                           std::int32_t step) {
  enzo::ppm::PpmStepControl *d_ctrl = d_bind->d_ctrl;
  if (d_ctrl != nullptr && d_ctrl->err_flag != 0) {
    return;
  }
  const std::int32_t dir = d_bind->step_dir[step];
  const std::int32_t nt = d_bind->n_s5_128[step];
  if (dir < 0 || nt <= 0) {
    return;
  }
  const auto *d_descs = d_bind->d_descs;
  const std::int32_t *d_toffs = d_bind->d_s5_128[step];
  const Real *d_cw = d_bind->d_cw;
  const int *d_colnum = d_bind->d_colnum;
  Real *d_ws = d_bind->d_ws;
  const Real *d_fused_col_f = (d_bind->max_ncolors > 0) ? d_bind->d_col_ws : nullptr;
  const enzo::ppm::PpmSweepParams *d_bsp = d_bind->d_base_sp;
  const std::int32_t ng = d_bind->ng;
  const std::size_t tc = static_cast<std::size_t>(d_bind->total_cells);
  const std::int32_t p0 = d_bind->step_prune0[step];
  const std::int32_t p1 = d_bind->step_prune1[step];
  const bool is_last = (d_bind->step_is_last_pruned[step] != 0);
  const std::int32_t lid = static_cast<std::int32_t>(ENZO_GRAPH_LID_X());
  const std::int32_t gdim = static_cast<std::int32_t>(ENZO_GRAPH_GDIM_X());
  for (std::int32_t bid = static_cast<std::int32_t>(ENZO_GRAPH_BID_X()); bid < nt; bid += gdim) {
    std::int32_t g = 0;
    std::int32_t elem = 0;
    enzo::ppm::graph_detail::decode_tile_item(d_toffs, ng, bid, lid, 128, g, elem);
    enzo::ppm::ppm_body_stage5_elem(d_descs[g], *d_bsp, d_cw, d_colnum, d_ws, d_fused_col_f,
                                    &d_ctrl->err_flag, d_ctrl, tc, dir, p0, p1, is_last, elem);
  }
}

ENZO_GRAPH_LAUNCH_BOUNDS(256, 4)
ENZO_GRAPH_GLOBAL void enzo_ppm_stage6_ind(ENZO_GRAPH_CPTR(enzo::ppm::PpmGraphLiveBind) d_bind,
                                           std::int32_t step) {
  const enzo::ppm::PpmStepControl *d_ctrl = d_bind->d_ctrl;
  if (d_ctrl != nullptr && d_ctrl->err_flag != 0) {
    return;
  }
  const std::int32_t dir = d_bind->step_dir[step];
  const std::int32_t nt = d_bind->n_s6_256[step];
  if (dir < 0 || nt <= 0) {
    return;
  }
  const auto *d_descs = d_bind->d_descs;
  const std::int32_t *d_toffs = d_bind->d_s6_256[step];
  const Real *d_ws = d_bind->d_ws;
  const enzo::ppm::PpmSweepParams *d_bsp = d_bind->d_base_sp;
  const std::int32_t ng = d_bind->ng;
  const std::size_t tc = static_cast<std::size_t>(d_bind->total_cells);
  const std::int32_t p0 = d_bind->step_prune0[step];
  const std::int32_t p1 = d_bind->step_prune1[step];
  const bool is_last = (d_bind->step_is_last_pruned[step] != 0);
  const std::int32_t lid = static_cast<std::int32_t>(ENZO_GRAPH_LID_X());
  const std::int32_t gdim = static_cast<std::int32_t>(ENZO_GRAPH_GDIM_X());
  for (std::int32_t bid = static_cast<std::int32_t>(ENZO_GRAPH_BID_X()); bid < nt; bid += gdim) {
    std::int32_t g = 0;
    std::int32_t elem = 0;
    enzo::ppm::graph_detail::decode_tile_item(d_toffs, ng, bid, lid, 256, g, elem);
    enzo::ppm::ppm_body_stage6_elem(d_descs[g], *d_bsp, d_ws, tc, dir, p0, p1, is_last, elem);
  }
}

ENZO_GRAPH_LAUNCH_BOUNDS(256, 4)
ENZO_GRAPH_GLOBAL void enzo_ppm_stage7_subface_ind(ENZO_GRAPH_CPTR(enzo::ppm::PpmGraphLiveBind)
                                                       d_bind,
                                                   std::int32_t step) {
  const enzo::ppm::PpmStepControl *d_ctrl = d_bind->d_ctrl;
  if (d_ctrl != nullptr && d_ctrl->err_flag != 0) {
    return;
  }
  const std::int32_t dir = d_bind->step_dir[step];
  const std::int32_t n_sf = d_bind->subface_counts[step];
  const std::uint64_t n_fe = d_bind->total_face_elems[step];
  if (dir < 0 || n_sf <= 0 || n_fe == 0) {
    return;
  }
  const auto *d_descs = d_bind->d_descs;
  const int *d_colnum = d_bind->d_colnum;
  const Real *d_ws = d_bind->d_ws;
  const Real *d_fused_col_f = (d_bind->max_ncolors > 0) ? d_bind->d_col_ws : nullptr;
  const auto *d_sfd = d_bind->d_subfaces[step];
  const std::size_t *d_sfo = d_bind->d_subface_offs[step];
  const enzo::ppm::PpmSweepParams *d_bsp = d_bind->d_base_sp;
  const std::size_t tc = static_cast<std::size_t>(d_bind->total_cells);
  const std::uint64_t stride = static_cast<std::uint64_t>(ENZO_GRAPH_GDIM_X()) *
                               static_cast<std::uint64_t>(ENZO_GRAPH_BDIM_X());
  for (std::uint64_t eidx = static_cast<std::uint64_t>(ENZO_GRAPH_BID_X()) *
                                static_cast<std::uint64_t>(ENZO_GRAPH_BDIM_X()) +
                            static_cast<std::uint64_t>(ENZO_GRAPH_LID_X());
       eidx < n_fe; eidx += stride) {
    enzo::ppm::ppm_body_stage7_subface_elem(d_descs, d_colnum, d_ws, d_fused_col_f, d_sfd, d_sfo,
                                            *d_bsp, n_sf, tc, dir, static_cast<std::size_t>(eidx));
  }
}

#endif  // ENZO_GRAPH_KERNELS_PPM_IMPL_H_
