/***********************************************************************
/
/  SHARED GPU GRAPH KERNEL WRAPPERS FOR AMR PARENT BOUNDARY PROLONGATION
/
/  PURPOSE:
/    Thin vendor-neutral GPU entry points calling single-source helpers
/    from `graph/SbcDeviceKernels.h`.
/    Included by:
/      - `EnzoGraphKernels_SBC.clcpp` (Intel Level Zero SPIR-V)
/      - `EnzoGraphKernels_SBC.cu`    (NVIDIA CUDA / AMD HIP)
/
************************************************************************/

#ifndef ENZO_GRAPH_KERNELS_SBC_IMPL_H_
#define ENZO_GRAPH_KERNELS_SBC_IMPL_H_

#include "EnzoAccelKernels.h"
#include "EnzoHaloCopyBlock.h"
#include "PotentialBatchTypes.h"
#include "graph/CflDeviceKernels.h"
#include "graph/EnzoGraphKernelCompat.h"
#include "graph/HfLevelCacheSnapshots.h"
#include "graph/ParticleStarDeviceKernels.h"
#include "graph/PdfDeviceKernels.h"
#include "graph/RhDeviceKernels.h"
#include "graph/RhSubtreeDeviceKernels.h"
#include "graph/RebinDeviceKernels.h"
#include "graph/SbcDeviceKernels.h"
#include "graph/UfgDeviceKernels.h"
#include "particles/DistributedSphereDeviceKernels.h"

namespace enzo::sbc::graph_detail {

ENZO_HD inline std::int32_t find_sub_idx(const std::int32_t *d_toffs, std::int32_t nb,
                                         std::int32_t tile_id) noexcept {
  std::int32_t lo = 0;
#if defined(ENZO_GPU_GRAPH_CUDA) && defined(__CUDACC__)
  if ((static_cast<std::int32_t>(ENZO_GRAPH_LID_X()) & 31) == 0) {
    std::int32_t hi = nb;
    while (lo + 1 < hi) {
      const std::int32_t mid = lo + ((hi - lo) >> 1);
      if (d_toffs[mid] <= tile_id) {
        lo = mid;
      } else {
        hi = mid;
      }
    }
  }
  lo = __shfl_sync(0xffffffffu, lo, 0);
#else
  std::int32_t hi = nb;
  while (lo + 1 < hi) {
    const std::int32_t mid = lo + ((hi - lo) >> 1);
    if (d_toffs[mid] <= tile_id) {
      lo = mid;
    } else {
      hi = mid;
    }
  }
#endif
  return lo;
}

}  // namespace enzo::sbc::graph_detail

#if defined(ENZO_GPU_GRAPH_CUDA)
__launch_bounds__(128, 8)
#endif
ENZO_GRAPH_GLOBAL void enzo_sbc_prolong_r2_new(ENZO_GRAPH_CPTR(enzo::sbc::InterpSubDesc) d_subs,
                                               ENZO_GRAPH_CPTR(enzo::sbc::InterpFieldMeta) d_metas,
                                               ENZO_GRAPH_CPTR(std::int32_t) d_toffs_f,
                                               ENZO_GRAPH_PTR(std::int32_t) d_err, std::int32_t nb,
                                               std::int32_t ntiles_f, enzo::Real tiny_val,
                                               enzo::Real eps_denom) {
  const std::int32_t tile_id = static_cast<std::int32_t>(ENZO_GRAPH_BID_X());
  if (tile_id >= ntiles_f) {
    return;
  }
  const std::int32_t sub_idx = enzo::sbc::graph_detail::find_sub_idx(d_toffs_f, nb, tile_id);
  const std::int32_t lin =
      (tile_id - d_toffs_f[sub_idx]) * 128 + static_cast<std::int32_t>(ENZO_GRAPH_LID_X());
  enzo::sbc::prolong_r2_soa_field_shell_item<true>(d_subs, d_metas, d_err, tiny_val, eps_denom,
                                                   sub_idx, lin);
}

#if defined(ENZO_GPU_GRAPH_CUDA)
__launch_bounds__(128, 8)
#endif
ENZO_GRAPH_GLOBAL void enzo_sbc_prolong_r2_old(ENZO_GRAPH_CPTR(enzo::sbc::InterpSubDesc) d_subs,
                                               ENZO_GRAPH_CPTR(enzo::sbc::InterpFieldMeta) d_metas,
                                               ENZO_GRAPH_CPTR(std::int32_t) d_toffs_f,
                                               ENZO_GRAPH_PTR(std::int32_t) d_err, std::int32_t nb,
                                               std::int32_t ntiles_f, enzo::Real tiny_val,
                                               enzo::Real eps_denom) {
  const std::int32_t tile_id = static_cast<std::int32_t>(ENZO_GRAPH_BID_X());
  if (tile_id >= ntiles_f) {
    return;
  }
  const std::int32_t sub_idx = enzo::sbc::graph_detail::find_sub_idx(d_toffs_f, nb, tile_id);
  const std::int32_t lin =
      (tile_id - d_toffs_f[sub_idx]) * 128 + static_cast<std::int32_t>(ENZO_GRAPH_LID_X());
  enzo::sbc::prolong_r2_soa_field_shell_item<false, false, true>(d_subs, d_metas, d_err, tiny_val,
                                                                 eps_denom, sub_idx, lin);
}

#if defined(ENZO_GPU_GRAPH_CUDA)
__launch_bounds__(128, 8)
#endif
ENZO_GRAPH_GLOBAL void enzo_sbc_prolong_r2_interp(
    ENZO_GRAPH_CPTR(enzo::sbc::InterpSubDesc) d_subs,
    ENZO_GRAPH_CPTR(enzo::sbc::InterpFieldMeta) d_metas, ENZO_GRAPH_CPTR(std::int32_t) d_toffs_f,
    ENZO_GRAPH_PTR(std::int32_t) d_err, ENZO_GRAPH_CPTR(enzo::Real) d_ov_coefs, std::int32_t nb,
    std::int32_t ntiles_f, enzo::Real tiny_val, enzo::Real eps_denom) {
  const std::int32_t tile_id = static_cast<std::int32_t>(ENZO_GRAPH_BID_X());
  if (tile_id >= ntiles_f) {
    return;
  }
  const std::int32_t sub_idx = enzo::sbc::graph_detail::find_sub_idx(d_toffs_f, nb, tile_id);
  const std::int32_t lin =
      (tile_id - d_toffs_f[sub_idx]) * 128 + static_cast<std::int32_t>(ENZO_GRAPH_LID_X());
  const enzo::Real ov_c1 = d_ov_coefs[0];
  const enzo::Real ov_c2 = d_ov_coefs[1];
  enzo::sbc::prolong_r2_soa_field_shell_item<false, false>(d_subs, d_metas, d_err, tiny_val,
                                                           eps_denom, sub_idx, lin, true, ov_c1,
                                                           ov_c2);
}

#if defined(ENZO_GPU_GRAPH_CUDA)
__launch_bounds__(128, 8)
#endif
ENZO_GRAPH_GLOBAL void enzo_sbc_prolong_r2_interp_scalar(
    ENZO_GRAPH_CPTR(enzo::sbc::InterpSubDesc) d_subs,
    ENZO_GRAPH_CPTR(enzo::sbc::InterpFieldMeta) d_metas, ENZO_GRAPH_CPTR(std::int32_t) d_toffs_f,
    ENZO_GRAPH_PTR(std::int32_t) d_err, std::int32_t nb, std::int32_t ntiles_f,
    std::int32_t use_ov_coef, enzo::Real ov_c1, enzo::Real ov_c2, enzo::Real tiny_val,
    enzo::Real eps_denom) {
  const std::int32_t tile_id = static_cast<std::int32_t>(ENZO_GRAPH_BID_X());
  if (tile_id >= ntiles_f) {
    return;
  }
  const std::int32_t sub_idx = enzo::sbc::graph_detail::find_sub_idx(d_toffs_f, nb, tile_id);
  const std::int32_t lin =
      (tile_id - d_toffs_f[sub_idx]) * 128 + static_cast<std::int32_t>(ENZO_GRAPH_LID_X());
  enzo::sbc::prolong_r2_soa_field_shell_item<false, false>(
      d_subs, d_metas, d_err, tiny_val, eps_denom, sub_idx, lin, use_ov_coef != 0, ov_c1, ov_c2);
}

#if defined(ENZO_GPU_GRAPH_CUDA)
__launch_bounds__(256, 4)
#endif
ENZO_GRAPH_GLOBAL void enzo_sbc_restore_de(ENZO_GRAPH_CPTR(enzo::sbc::InterpSubDesc) d_subs,
                                           ENZO_GRAPH_CPTR(std::int32_t) d_toffs, std::int32_t nb,
                                           std::int32_t ntiles_de) {
  const std::int32_t tile_id = static_cast<std::int32_t>(ENZO_GRAPH_BID_X());
  if (tile_id >= ntiles_de) {
    return;
  }
  const std::int32_t sub_idx = enzo::sbc::graph_detail::find_sub_idx(d_toffs, nb, tile_id);
  const std::int32_t sh =
      (tile_id - d_toffs[sub_idx]) * 256 + static_cast<std::int32_t>(ENZO_GRAPH_LID_X());
  enzo::sbc::sbc_restore_de_shell_item(d_subs, sub_idx, sh);
}

#if defined(ENZO_GPU_GRAPH_CUDA)
__launch_bounds__(256, 4)
#endif
ENZO_GRAPH_GLOBAL void enzo_sbc_sib_d2d(ENZO_GRAPH_CPTR(enzo::amr::HaloCopyBlock) d_blocks,
                                        ENZO_GRAPH_CPTR(std::int32_t) d_toffs, std::int32_t nblk,
                                        std::int32_t total_tiles) {
  const std::int32_t tile_id = static_cast<std::int32_t>(ENZO_GRAPH_BID_X());
  if (tile_id >= total_tiles) {
    return;
  }
  const std::int32_t b = enzo::sbc::graph_detail::find_sub_idx(d_toffs, nblk, tile_id);
  const std::int32_t elem =
      (tile_id - d_toffs[b]) * 256 + static_cast<std::int32_t>(ENZO_GRAPH_LID_X());
  enzo::amr::sib_halo_d2d_item(d_blocks, b, elem);
}

#if defined(ENZO_GPU_GRAPH_CUDA)
__launch_bounds__(256, 4)
#endif
ENZO_GRAPH_GLOBAL void enzo_sbc_sib_pack(ENZO_GRAPH_CPTR(enzo::amr::HaloCopyBlock) d_blocks,
                                         ENZO_GRAPH_CPTR(std::int32_t) d_toffs,
                                         ENZO_GRAPH_PTR(enzo::Real) sbuf, std::int32_t nblk,
                                         std::int32_t total_tiles) {
  const std::int32_t tile_id = static_cast<std::int32_t>(ENZO_GRAPH_BID_X());
  if (tile_id >= total_tiles) {
    return;
  }
  const std::int32_t b = enzo::sbc::graph_detail::find_sub_idx(d_toffs, nblk, tile_id);
  const std::int32_t elem =
      (tile_id - d_toffs[b]) * 256 + static_cast<std::int32_t>(ENZO_GRAPH_LID_X());
  enzo::amr::sib_halo_pack_item(d_blocks, sbuf, b, elem);
}

#if defined(ENZO_GPU_GRAPH_CUDA)
__launch_bounds__(256, 4)
#endif
ENZO_GRAPH_GLOBAL void enzo_sbc_sib_unpack(ENZO_GRAPH_CPTR(enzo::amr::HaloCopyBlock) d_blocks,
                                           ENZO_GRAPH_CPTR(std::int32_t) d_toffs,
                                           ENZO_GRAPH_CPTR(enzo::Real) sbuf, std::int32_t nblk,
                                           std::int32_t total_tiles) {
  const std::int32_t tile_id = static_cast<std::int32_t>(ENZO_GRAPH_BID_X());
  if (tile_id >= total_tiles) {
    return;
  }
  const std::int32_t b = enzo::sbc::graph_detail::find_sub_idx(d_toffs, nblk, tile_id);
  const std::int32_t elem =
      (tile_id - d_toffs[b]) * 256 + static_cast<std::int32_t>(ENZO_GRAPH_LID_X());
  enzo::amr::sib_halo_unpack_item(d_blocks, sbuf, b, elem);
}

#if defined(ENZO_GPU_GRAPH_CUDA)
__launch_bounds__(256, 4)
#endif
ENZO_GRAPH_GLOBAL void enzo_grav_pot_grad(ENZO_GRAPH_CPTR(enzo::accel::GravPotAccelGridDesc) d_pg,
                                          ENZO_GRAPH_CPTR(std::int32_t) d_pt, std::int32_t n_pg,
                                          std::int32_t pt_tiles, enzo::Real a_scale) {
  const std::int32_t tile_id = static_cast<std::int32_t>(ENZO_GRAPH_BID_X());
  if (tile_id >= pt_tiles) {
    return;
  }
  const std::int32_t gidx = enzo::sbc::graph_detail::find_sub_idx(d_pt, n_pg, tile_id);
  const std::int32_t idx =
      (tile_id - d_pt[gidx]) * 256 + static_cast<std::int32_t>(ENZO_GRAPH_LID_X());
  enzo::accel::grav_pot_grad_item(d_pg, gidx, idx, a_scale);
}

#if defined(ENZO_GPU_GRAPH_CUDA)
__launch_bounds__(256, 4)
#endif
ENZO_GRAPH_GLOBAL void enzo_grav_rad_pres(ENZO_GRAPH_CPTR(enzo::accel::GravRadPresGridDesc) d_rg,
                                          ENZO_GRAPH_CPTR(std::int32_t) d_rt, std::int32_t n_rg,
                                          std::int32_t rt_tiles) {
  const std::int32_t tile_id = static_cast<std::int32_t>(ENZO_GRAPH_BID_X());
  if (tile_id >= rt_tiles) {
    return;
  }
  const std::int32_t gidx = enzo::sbc::graph_detail::find_sub_idx(d_rt, n_rg, tile_id);
  const std::int32_t idx =
      (tile_id - d_rt[gidx]) * 256 + static_cast<std::int32_t>(ENZO_GRAPH_LID_X());
  enzo::accel::grav_rad_pres_item(d_rg, gidx, idx);
}

#if defined(ENZO_GPU_GRAPH_CUDA)
__launch_bounds__(256, 4)
#endif
ENZO_GRAPH_GLOBAL void enzo_zero_slabs_batch(ENZO_GRAPH_CPTR(enzo::pdf::ZeroSlabDesc) d_descs,
                                             ENZO_GRAPH_CPTR(std::size_t) d_offs,
                                             std::size_t n_slabs, std::size_t total_items) {
  const std::size_t stride =
      static_cast<std::size_t>(ENZO_GRAPH_GDIM_X()) * static_cast<std::size_t>(ENZO_GRAPH_BDIM_X());
  for (std::size_t w = static_cast<std::size_t>(ENZO_GRAPH_GID_X()); w < total_items; w += stride) {
    enzo::pdf::zero_slabs_batch_item(d_descs, d_offs, n_slabs, w);
  }
}

#if defined(ENZO_GPU_GRAPH_CUDA)
__launch_bounds__(256, 4)
#endif
ENZO_GRAPH_GLOBAL void enzo_pdf_pgm1(ENZO_GRAPH_CPTR(enzo::pdf::Pgm1Desc) d_descs,
                                     ENZO_GRAPH_CPTR(std::int32_t) d_toffs, std::int32_t n_descs,
                                     std::int32_t total_tiles) {
  const std::int32_t tile_id = static_cast<std::int32_t>(ENZO_GRAPH_BID_X());
  if (tile_id >= total_tiles) {
    return;
  }
  const std::int32_t d = enzo::sbc::graph_detail::find_sub_idx(d_toffs, n_descs, tile_id);
  const std::int32_t idx =
      (tile_id - d_toffs[d]) * 256 + static_cast<std::int32_t>(ENZO_GRAPH_LID_X());
  enzo::pdf::pgm1_item(d_descs, d, idx);
}

#if defined(ENZO_GPU_GRAPH_CUDA)
__launch_bounds__(256, 4)
#endif
ENZO_GRAPH_GLOBAL void enzo_pdf_pot_prolong(ENZO_GRAPH_CPTR(enzo::pdf::PotProlongDesc) d_descs,
                                            ENZO_GRAPH_CPTR(std::int32_t) d_toffs,
                                            std::int32_t n_descs, std::int32_t total_tiles) {
  const std::int32_t tile_id = static_cast<std::int32_t>(ENZO_GRAPH_BID_X());
  if (tile_id >= total_tiles) {
    return;
  }
  const std::int32_t d = enzo::sbc::graph_detail::find_sub_idx(d_toffs, n_descs, tile_id);
  const std::int32_t idx =
      (tile_id - d_toffs[d]) * 256 + static_cast<std::int32_t>(ENZO_GRAPH_LID_X());
  enzo::pdf::pot_prolong_item(d_descs, d, idx);
}

#if defined(ENZO_GPU_GRAPH_CUDA)
__launch_bounds__(256, 4)
#endif
ENZO_GRAPH_GLOBAL void enzo_pdf_overlap_copy(ENZO_GRAPH_CPTR(enzo::pdf::GravOverlapBoxDesc) d_ov,
                                             ENZO_GRAPH_CPTR(std::int32_t) d_ot,
                                             std::int32_t n_descs, std::int32_t total_tiles) {
  const std::int32_t tile_id = static_cast<std::int32_t>(ENZO_GRAPH_BID_X());
  if (tile_id >= total_tiles) {
    return;
  }
  const std::int32_t d = enzo::sbc::graph_detail::find_sub_idx(d_ot, n_descs, tile_id);
  const std::int32_t idx =
      (tile_id - d_ot[d]) * 256 + static_cast<std::int32_t>(ENZO_GRAPH_LID_X());
  enzo::pdf::overlap_box_item<true>(d_ov, d, idx);
}

#if defined(ENZO_GPU_GRAPH_CUDA)
__launch_bounds__(256, 4)
#endif
ENZO_GRAPH_GLOBAL void enzo_pdf_overlap_add(ENZO_GRAPH_CPTR(enzo::pdf::GravOverlapBoxDesc) d_ov,
                                            ENZO_GRAPH_CPTR(std::int32_t) d_ot,
                                            std::int32_t n_descs, std::int32_t total_tiles) {
  const std::int32_t tile_id = static_cast<std::int32_t>(ENZO_GRAPH_BID_X());
  if (tile_id >= total_tiles) {
    return;
  }
  const std::int32_t d = enzo::sbc::graph_detail::find_sub_idx(d_ot, n_descs, tile_id);
  const std::int32_t idx =
      (tile_id - d_ot[d]) * 256 + static_cast<std::int32_t>(ENZO_GRAPH_LID_X());
  enzo::pdf::overlap_box_item<false>(d_ov, d, idx);
}

#if defined(ENZO_GPU_GRAPH_CUDA)
__launch_bounds__(256, 4)
#endif
ENZO_GRAPH_GLOBAL void enzo_pdf_baryon_dep(ENZO_GRAPH_CPTR(enzo::pdf::BaryDepDesc) d_bd,
                                           ENZO_GRAPH_CPTR(std::int32_t) d_toffs,
                                           ENZO_GRAPH_CPTR(enzo::pdf::SubCoverBox) d_bx,
                                           std::int32_t n_descs, std::int32_t total_tiles) {
  const std::int32_t tile_id = static_cast<std::int32_t>(ENZO_GRAPH_BID_X());
  if (tile_id >= total_tiles) {
    return;
  }
  const std::int32_t d = enzo::sbc::graph_detail::find_sub_idx(d_toffs, n_descs, tile_id);
  const std::int32_t idx =
      (tile_id - d_toffs[d]) * 256 + static_cast<std::int32_t>(ENZO_GRAPH_LID_X());
  enzo::pdf::baryon_dep_item(d_bd, d_bx, d, idx);
}

#if defined(ENZO_GPU_GRAPH_CUDA)
__launch_bounds__(256, 4)
#endif
ENZO_GRAPH_GLOBAL void enzo_pdf_comov_sub(ENZO_GRAPH_CPTR(enzo::pdf::ComovSubDesc) d_cm,
                                          ENZO_GRAPH_CPTR(std::int32_t) d_ct, std::int32_t n_descs,
                                          std::int32_t total_tiles, enzo::Real avg_dens) {
  const std::int32_t tile_id = static_cast<std::int32_t>(ENZO_GRAPH_BID_X());
  if (tile_id >= total_tiles) {
    return;
  }
  const std::int32_t d = enzo::sbc::graph_detail::find_sub_idx(d_ct, n_descs, tile_id);
  const std::int32_t idx =
      (tile_id - d_ct[d]) * 256 + static_cast<std::int32_t>(ENZO_GRAPH_LID_X());
  enzo::pdf::comov_sub_item(d_cm, d, idx, avg_dens);
}

#if defined(ENZO_GPU_GRAPH_CUDA)
__launch_bounds__(256, 4)
#endif
ENZO_GRAPH_GLOBAL void enzo_ufg_proj_restrict(ENZO_GRAPH_CPTR(enzo::ufg::ProjPairDesc) d_pairs,
                                              ENZO_GRAPH_CPTR(enzo::ufg::ProjFieldMeta) d_metas,
                                              ENZO_GRAPH_CPTR(std::int32_t) d_nbf_offs,
                                              std::int32_t nb, std::int32_t total_nbf_tiles) {
  const std::int32_t tile_id = static_cast<std::int32_t>(ENZO_GRAPH_BID_X());
  if (tile_id >= total_nbf_tiles) {
    return;
  }
  const std::int32_t p = enzo::sbc::graph_detail::find_sub_idx(d_nbf_offs, nb, tile_id);
  const std::int32_t idx =
      (tile_id - d_nbf_offs[p]) * 256 + static_cast<std::int32_t>(ENZO_GRAPH_LID_X());
  enzo::ufg::ufg_proj_restrict_item(d_pairs, d_metas, p, idx);
}

#if defined(ENZO_GPU_GRAPH_CUDA)
__launch_bounds__(256, 4)
#endif
ENZO_GRAPH_GLOBAL void enzo_ufg_proj_post(ENZO_GRAPH_CPTR(enzo::ufg::ProjPairDesc) d_pairs,
                                          ENZO_GRAPH_CPTR(enzo::ufg::ProjFieldMeta) d_metas,
                                          ENZO_GRAPH_CPTR(std::int32_t) d_cell_offs,
                                          std::int32_t nb, std::int32_t total_cell_tiles) {
  const std::int32_t tile_id = static_cast<std::int32_t>(ENZO_GRAPH_BID_X());
  if (tile_id >= total_cell_tiles) {
    return;
  }
  const std::int32_t p = enzo::sbc::graph_detail::find_sub_idx(d_cell_offs, nb, tile_id);
  const std::int32_t rem =
      (tile_id - d_cell_offs[p]) * 256 + static_cast<std::int32_t>(ENZO_GRAPH_LID_X());
  enzo::ufg::ufg_proj_post_item(d_pairs, d_metas, p, rem);
}

#if defined(ENZO_GPU_GRAPH_CUDA)
__launch_bounds__(64, 8)
#endif
ENZO_GRAPH_GLOBAL void enzo_ufg_bf_pass(ENZO_GRAPH_CPTR(enzo::ufg::FluxCorrectMeta) d_meta,
                                        ENZO_GRAPH_CPTR(enzo::ufg::UfgBfTask) d_bft,
                                        ENZO_GRAPH_CPTR(std::int32_t) d_bfo,
                                        std::int32_t n_bf_tasks, std::int32_t total_bf_tiles) {
  const std::int32_t tile_id = static_cast<std::int32_t>(ENZO_GRAPH_BID_X());
  if (tile_id >= total_bf_tiles) {
    return;
  }
  const std::int32_t ti = enzo::sbc::graph_detail::find_sub_idx(d_bfo, n_bf_tasks, tile_id);
  const std::int32_t fpos =
      (tile_id - d_bfo[ti]) * 64 + static_cast<std::int32_t>(ENZO_GRAPH_LID_X());
  enzo::ufg::ufg_bf_pass_item(d_meta, d_bft, ti, fpos);
}

#if defined(ENZO_GPU_GRAPH_CUDA)
__launch_bounds__(64, 8)
#endif
ENZO_GRAPH_GLOBAL void enzo_ufg_cell_wave(ENZO_GRAPH_CPTR(enzo::ufg::FluxCorrectMeta) d_meta,
                                          ENZO_GRAPH_CPTR(enzo::ufg::UfgCellTask) d_ct_b,
                                          ENZO_GRAPH_CPTR(std::int32_t) d_co_b, std::int32_t n_seg,
                                          std::int32_t ntiles,
                                          enzo::ufg::UfgWaveScalarParams sp) {
  const std::int32_t tile_id = static_cast<std::int32_t>(ENZO_GRAPH_BID_X());
  if (tile_id >= ntiles) {
    return;
  }
  const std::int32_t ti = enzo::sbc::graph_detail::find_sub_idx(d_co_b, n_seg, tile_id);
  const std::int32_t fpos =
      (tile_id - d_co_b[ti]) * 64 + static_cast<std::int32_t>(ENZO_GRAPH_LID_X());
  enzo::ufg::ufg_cell_wave_item(d_meta, d_ct_b, ti, fpos, sp);
}

#if defined(ENZO_GPU_GRAPH_CUDA)
__launch_bounds__(256, 4)
#endif
ENZO_GRAPH_GLOBAL void enzo_flux_add(ENZO_GRAPH_CPTR(enzo::pdf::FluxAddDesc) d_descs,
                                     ENZO_GRAPH_CPTR(std::int32_t) d_toffs, std::int32_t ng,
                                     std::int32_t total_tiles) {
  const std::int32_t tile_id = static_cast<std::int32_t>(ENZO_GRAPH_BID_X());
  if (tile_id >= total_tiles) {
    return;
  }
  const std::int32_t seg = enzo::sbc::graph_detail::find_sub_idx(d_toffs, ng, tile_id);
  const std::int32_t local =
      (tile_id - d_toffs[seg]) * 256 + static_cast<std::int32_t>(ENZO_GRAPH_LID_X());
  enzo::pdf::flux_add_item(d_descs, seg, local);
}

#if defined(ENZO_GPU_GRAPH_CUDA)
__launch_bounds__(256, 4)
#endif
ENZO_GRAPH_GLOBAL void enzo_d2d_copy_batch(ENZO_GRAPH_CPTR(enzo::pdf::D2DCopyDesc) d_descs,
                                           ENZO_GRAPH_CPTR(std::int32_t) d_toffs,
                                           std::int32_t n_descs, std::int32_t total_tiles) {
  const std::int32_t tile_id = static_cast<std::int32_t>(ENZO_GRAPH_BID_X());
  if (tile_id >= total_tiles) {
    return;
  }
  const std::int32_t desc_idx = enzo::sbc::graph_detail::find_sub_idx(d_toffs, n_descs, tile_id);
  enzo::pdf::d2d_copy_batch_item(d_descs, desc_idx, tile_id - d_toffs[desc_idx],
                                 static_cast<std::int32_t>(ENZO_GRAPH_LID_X()));
}

#if defined(ENZO_GPU_GRAPH_CUDA)
__launch_bounds__(256, 4)
#endif
ENZO_GRAPH_GLOBAL void enzo_pot_copy_shell(ENZO_GRAPH_CPTR(enzo::grav::PotDestDesc) d_dests,
                                           ENZO_GRAPH_CPTR(enzo::grav::PotOverlapDesc) d_overlaps,
                                           ENZO_GRAPH_CPTR(std::int32_t) d_toffs, std::int32_t nd,
                                           std::int32_t total_tiles, std::int32_t override_do_avg,
                                           std::int32_t do_avg_override) {
  const std::int32_t tile_id = static_cast<std::int32_t>(ENZO_GRAPH_BID_X());
  if (tile_id >= total_tiles) {
    return;
  }
  const std::int32_t d = enzo::sbc::graph_detail::find_sub_idx(d_toffs, nd, tile_id);
  const std::int32_t idx =
      (tile_id - d_toffs[d]) * 256 + static_cast<std::int32_t>(ENZO_GRAPH_LID_X());
  const enzo::grav::PotDestDesc dd = d_dests[d];
  if (idx >= dd.n_shell) {
    return;
  }
  enzo::grav::apply_pot_boundary_shell_cell<false>(dd, d_overlaps, idx, override_do_avg != 0,
                                                   do_avg_override != 0);
}

#if defined(ENZO_GPU_GRAPH_CUDA)
__launch_bounds__(256, 4)
#endif
ENZO_GRAPH_GLOBAL void enzo_pot_pack_faces(ENZO_GRAPH_CPTR(enzo::grav::PotFacePackDesc) d_faces,
                                           ENZO_GRAPH_CPTR(std::int32_t) d_toffs,
                                           ENZO_GRAPH_PTR(enzo::Real) out_buf,
                                           std::int32_t n_faces, std::int32_t total_tiles) {
  const std::int32_t tile_id = static_cast<std::int32_t>(ENZO_GRAPH_BID_X());
  if (tile_id >= total_tiles) {
    return;
  }
  const std::int32_t fi = enzo::sbc::graph_detail::find_sub_idx(d_toffs, n_faces, tile_id);
  const std::int32_t idx =
      (tile_id - d_toffs[fi]) * 256 + static_cast<std::int32_t>(ENZO_GRAPH_LID_X());
  const enzo::grav::PotFacePackDesc fd = d_faces[fi];
  if (fd.d_src == nullptr) {
    return;
  }
  const std::int32_t tot = fd.d0 * fd.d1 * fd.d2;
  if (idx >= tot) {
    return;
  }
  int i = 0;
  int j = 0;
  int k = 0;
  enzo::geo::unflatten_3d_plane(idx, fd.d0, fd.d0 * fd.d1, i, j, k);
  const std::size_t sidx =
      enzo::geo::grid_offset_3d(i + fd.so0, j + fd.so1, k + fd.so2, fd.odim0, fd.odim1);
  out_buf[fd.buf_off + static_cast<std::size_t>(idx)] = fd.d_src[sidx];
}

#if defined(ENZO_GPU_GRAPH_CUDA)
__launch_bounds__(256, 4)
#endif
ENZO_GRAPH_GLOBAL void enzo_sbc_pack_parent_boxes(
    ENZO_GRAPH_CPTR(enzo::sbc::ParentPackDesc) d_descs, ENZO_GRAPH_CPTR(std::int32_t) d_toffs,
    ENZO_GRAPH_PTR(enzo::Real) d_send, std::int32_t n_items, std::int32_t total_tiles) {
  const std::int32_t tile_id = static_cast<std::int32_t>(ENZO_GRAPH_BID_X());
  if (tile_id >= total_tiles) {
    return;
  }
  const std::int32_t item_idx = enzo::sbc::graph_detail::find_sub_idx(d_toffs, n_items, tile_id);
  const std::int32_t lin =
      (tile_id - d_toffs[item_idx]) * 256 + static_cast<std::int32_t>(ENZO_GRAPH_LID_X());
  enzo::sbc::pack_parent_box_item(d_descs, d_send, item_idx, lin);
}

#if defined(ENZO_GPU_GRAPH_CUDA)
__launch_bounds__(256, 4)
#endif
ENZO_GRAPH_GLOBAL void enzo_comoving_fast(ENZO_GRAPH_CPTR(enzo::pdf::ComovingFastGridDesc) d_descs,
                                          ENZO_GRAPH_CPTR(std::int32_t) d_toffs, std::int32_t ng,
                                          std::int32_t total_tiles, std::int32_t idual_l,
                                          std::int32_t icr_l) {
  const std::int32_t tile_id = static_cast<std::int32_t>(ENZO_GRAPH_BID_X());
  if (tile_id >= total_tiles) {
    return;
  }
  const std::int32_t seg = enzo::sbc::graph_detail::find_sub_idx(d_toffs, ng, tile_id);
  const std::int32_t local =
      (tile_id - d_toffs[seg]) * 256 + static_cast<std::int32_t>(ENZO_GRAPH_LID_X());
  enzo::pdf::comoving_fast_item(d_descs, seg, local, idual_l, icr_l);
}

#if defined(ENZO_GPU_GRAPH_CUDA)
__launch_bounds__(256, 2)
#endif
ENZO_GRAPH_GLOBAL void enzo_comoving_full(ENZO_GRAPH_CPTR(enzo::pdf::ComovingGridDesc) d_descs,
                                          ENZO_GRAPH_CPTR(std::int32_t) d_toffs, std::int32_t ng,
                                          std::int32_t total_tiles, enzo::eos::EOSParams ep,
                                          enzo::Real gterm, std::int32_t need_p,
                                          std::int32_t idual_l, std::int32_t imethod_l,
                                          std::int32_t icr_l) {
  const std::int32_t tile_id = static_cast<std::int32_t>(ENZO_GRAPH_BID_X());
  if (tile_id >= total_tiles) {
    return;
  }
  const std::int32_t seg = enzo::sbc::graph_detail::find_sub_idx(d_toffs, ng, tile_id);
  const std::int32_t local =
      (tile_id - d_toffs[seg]) * 256 + static_cast<std::int32_t>(ENZO_GRAPH_LID_X());
  const enzo::pdf::ComovingGridDesc &gd = d_descs[seg];
  if (local >= gd.ncells) {
    return;
  }
  enzo::pdf::apply_comoving_expansion_cell(gd, static_cast<std::size_t>(local), ep, gterm,
                                           need_p != 0, idual_l, imethod_l, icr_l);
}

#if defined(ENZO_GPU_GRAPH_CUDA)
__launch_bounds__(256, 4)
#endif
ENZO_GRAPH_GLOBAL void enzo_comoving_ideal_de(
    ENZO_GRAPH_CPTR(enzo::pdf::ComovingGridDesc) d_descs, ENZO_GRAPH_CPTR(std::int32_t) d_toffs,
    std::int32_t ng, std::int32_t total_tiles, enzo::Real gamma, enzo::Real tiny_val,
    enzo::Real min_support_coeff, enzo::Real temp_units, enzo::Real gterm) {
  const std::int32_t tile_id = static_cast<std::int32_t>(ENZO_GRAPH_BID_X());
  if (tile_id >= total_tiles) {
    return;
  }
  const std::int32_t seg = enzo::sbc::graph_detail::find_sub_idx(d_toffs, ng, tile_id);
  const std::int32_t local =
      (tile_id - d_toffs[seg]) * 256 + static_cast<std::int32_t>(ENZO_GRAPH_LID_X());
  const enzo::pdf::ComovingGridDesc &gd = d_descs[seg];
  if (local >= gd.ncells) {
    return;
  }
  enzo::pdf::apply_comoving_ideal_de_cell<false>(gd, static_cast<std::size_t>(local), gamma,
                                                 tiny_val, min_support_coeff, temp_units, gterm);
}

#if defined(ENZO_GPU_GRAPH_CUDA)
__launch_bounds__(256, 4)
#endif
ENZO_GRAPH_GLOBAL void enzo_comoving_ideal_de_h2(
    ENZO_GRAPH_CPTR(enzo::pdf::ComovingGridDesc) d_descs, ENZO_GRAPH_CPTR(std::int32_t) d_toffs,
    std::int32_t ng, std::int32_t total_tiles, enzo::Real gamma, enzo::Real tiny_val,
    enzo::Real min_support_coeff, enzo::Real temp_units, enzo::Real gterm) {
  const std::int32_t tile_id = static_cast<std::int32_t>(ENZO_GRAPH_BID_X());
  if (tile_id >= total_tiles) {
    return;
  }
  const std::int32_t seg = enzo::sbc::graph_detail::find_sub_idx(d_toffs, ng, tile_id);
  const std::int32_t local =
      (tile_id - d_toffs[seg]) * 256 + static_cast<std::int32_t>(ENZO_GRAPH_LID_X());
  const enzo::pdf::ComovingGridDesc &gd = d_descs[seg];
  if (local >= gd.ncells) {
    return;
  }
  enzo::pdf::apply_comoving_ideal_de_cell<true>(gd, static_cast<std::size_t>(local), gamma,
                                                tiny_val, min_support_coeff, temp_units, gterm);
}

#if defined(ENZO_GPU_GRAPH_CUDA)
namespace enzo::cfl::graph_detail {

__device__ inline void atomic_min_positive_real(enzo::Real *d_out, enzo::Real val) noexcept {
  if (!(val >= enzo::Real(0.0))) {
    return;
  }
  if constexpr (sizeof(enzo::Real) == 4) {
    const unsigned int bits = __float_as_uint(static_cast<float>(val));
    atomicMin(reinterpret_cast<unsigned int *>(d_out), bits);
  } else {
    const unsigned long long bits =
        static_cast<unsigned long long>(__double_as_longlong(static_cast<double>(val)));
    atomicMin(reinterpret_cast<unsigned long long *>(d_out), bits);
  }
}

__device__ inline enzo::Real block_reduce_min_256(enzo::Real val, enzo::Real *smem) noexcept {
  const int tid = static_cast<int>(threadIdx.x);
  smem[tid] = val;
  __syncthreads();
  for (int off = 128; off > 0; off >>= 1) {
    if (tid < off) {
      const enzo::Real other = smem[tid + off];
      if (other < smem[tid]) {
        smem[tid] = other;
      }
    }
    __syncthreads();
  }
  return smem[0];
}

}  // namespace enzo::cfl::graph_detail

__launch_bounds__(256, 4)
ENZO_GRAPH_GLOBAL void enzo_cfl_mesh_min(ENZO_GRAPH_CPTR(enzo::cfl::CflGridDesc) d_descs,
                                         ENZO_GRAPH_CPTR(std::int32_t) d_toffs,
                                         ENZO_GRAPH_PTR(enzo::Real) d_out, std::int32_t n_descs,
                                         std::int32_t total_tiles,
                                         enzo::cfl::CflScalarParams sp) {
  __shared__ enzo::Real smem[256];
  enzo::Real best = sp.huge_v;
  const std::int32_t lid = static_cast<std::int32_t>(ENZO_GRAPH_LID_X());
  const std::int32_t stride = static_cast<std::int32_t>(ENZO_GRAPH_GDIM_X());
  for (std::int32_t tile_id = static_cast<std::int32_t>(ENZO_GRAPH_BID_X());
       tile_id < total_tiles; tile_id += stride) {
    const std::int32_t d = enzo::sbc::graph_detail::find_sub_idx(d_toffs, n_descs, tile_id);
    const std::int32_t lin = (tile_id - d_toffs[d]) * 256 + lid;
    const enzo::Real v = enzo::cfl::eval_cfl_grid_item(d_descs[d], lin, sp);
    if (v < best) {
      best = v;
    }
  }
  const enzo::Real blk_min = enzo::cfl::graph_detail::block_reduce_min_256(best, smem);
  if (lid == 0 && blk_min < sp.huge_v) {
    enzo::cfl::graph_detail::atomic_min_positive_real(d_out, blk_min);
  }
}

__launch_bounds__(256, 4)
ENZO_GRAPH_GLOBAL void enzo_cfl_part_uniform_min(
    ENZO_GRAPH_CPTR(enzo::Real) vx, ENZO_GRAPH_CPTR(enzo::Real) vy,
    ENZO_GRAPH_CPTR(enzo::Real) vz, ENZO_GRAPH_CPTR(int) ptype,
    ENZO_GRAPH_PTR(enzo::Real) d_out, std::int32_t lvl_begin, std::int32_t n_lvl,
    std::int32_t ndim, std::int32_t deleted_type, enzo::Real dc0, enzo::Real dc1, enzo::Real dc2,
    enzo::Real tiny_v, enzo::Real huge_v) {
  __shared__ enzo::Real smem[256];
  enzo::Real best = huge_v;
  const std::int32_t stride =
      static_cast<std::int32_t>(ENZO_GRAPH_GDIM_X() * ENZO_GRAPH_BDIM_X());
  for (std::int32_t i = static_cast<std::int32_t>(ENZO_GRAPH_GID_X()); i < n_lvl; i += stride) {
    const std::int32_t p = lvl_begin + i;
    if (ptype[p] == deleted_type) {
      continue;
    }
    const enzo::Real vy_v = (ndim > 1 && vy != nullptr) ? vy[p] : enzo::Real(0.0);
    const enzo::Real vz_v = (ndim > 2 && vz != nullptr) ? vz[p] : enzo::Real(0.0);
    const enzo::Real v =
        enzo::cfl::eval_particle_cfl_dt(vx[p], vy_v, vz_v, ndim, dc0, dc1, dc2, tiny_v);
    if (v < best) {
      best = v;
    }
  }
  const enzo::Real blk_min = enzo::cfl::graph_detail::block_reduce_min_256(best, smem);
  if (ENZO_GRAPH_LID_X() == 0 && blk_min < huge_v) {
    enzo::cfl::graph_detail::atomic_min_positive_real(d_out, blk_min);
  }
}
#endif

#if defined(ENZO_GPU_GRAPH_CUDA)
__launch_bounds__(256, 4)
#endif
ENZO_GRAPH_GLOBAL void enzo_part_adv_uniform(
    ENZO_GRAPH_PTR(enzo::Coord) px, ENZO_GRAPH_PTR(enzo::Coord) py, ENZO_GRAPH_PTR(enzo::Coord) pz,
    ENZO_GRAPH_PTR(enzo::Real) vx, ENZO_GRAPH_PTR(enzo::Real) vy, ENZO_GRAPH_PTR(enzo::Real) vz,
    ENZO_GRAPH_CPTR(enzo::Real) ax, ENZO_GRAPH_CPTR(enzo::Real) ay, ENZO_GRAPH_CPTR(enzo::Real) az,
    ENZO_GRAPH_CPTR(int) ptype, std::int32_t lvl_begin, std::int32_t n_lvl, std::int32_t ndim,
    std::int32_t deleted_type, std::int32_t has_acc, std::int32_t comov, enzo::Real hdt,
    enzo::Real pcoef, enzo::Coord c1, enzo::Coord c2) {
  const std::int32_t i = static_cast<std::int32_t>(ENZO_GRAPH_GID_X());
  if (i >= n_lvl) {
    return;
  }
  const int p = static_cast<int>(lvl_begin + i);
  if (ptype[p] == deleted_type) {
    return;
  }
  enzo::part_dev::advance_particle_kdk_nd(px, py, pz, vx, vy, vz, ax, ay, az, p, ndim,
                                          has_acc != 0, comov != 0, hdt, pcoef, c1, c2);
}

#if defined(ENZO_GPU_GRAPH_CUDA)
__launch_bounds__(256, 4)
#endif
ENZO_GRAPH_GLOBAL void enzo_part_adv_hetero(
    ENZO_GRAPH_PTR(enzo::Coord) px, ENZO_GRAPH_PTR(enzo::Coord) py, ENZO_GRAPH_PTR(enzo::Coord) pz,
    ENZO_GRAPH_PTR(enzo::Real) vx, ENZO_GRAPH_PTR(enzo::Real) vy, ENZO_GRAPH_PTR(enzo::Real) vz,
    ENZO_GRAPH_CPTR(enzo::Real) ax, ENZO_GRAPH_CPTR(enzo::Real) ay, ENZO_GRAPH_CPTR(enzo::Real) az,
    ENZO_GRAPH_CPTR(int) ptype, ENZO_GRAPH_CPTR(int) pgidx,
    ENZO_GRAPH_CPTR(enzo::part_dev::AdvGridParamPOD) d_gp, std::int32_t lvl_begin,
    std::int32_t n_lvl, std::int32_t g_first, std::int32_t num_lvl_grids, std::int32_t ndim,
    std::int32_t deleted_type) {
  const std::int32_t i = static_cast<std::int32_t>(ENZO_GRAPH_GID_X());
  if (i >= n_lvl) {
    return;
  }
  const int p = static_cast<int>(lvl_begin + i);
  if (ptype[p] == deleted_type) {
    return;
  }
  const int rel = pgidx[p] - g_first;
  if (rel < 0 || rel >= num_lvl_grids) {
    return;
  }
  const enzo::part_dev::AdvGridParamPOD gp = d_gp[rel];
  if (!gp.valid) {
    return;
  }
  enzo::part_dev::advance_particle_kdk_nd(px, py, pz, vx, vy, vz, ax, ay, az, p, ndim,
                                          gp.has_accel != 0, gp.comoving != 0, gp.half_dt,
                                          gp.pos_coef, gp.coef1, gp.coef2);
}

#if defined(ENZO_GPU_GRAPH_CUDA)
__launch_bounds__(256, 4)
#endif
ENZO_GRAPH_GLOBAL void enzo_part_acc_gather(
    ENZO_GRAPH_CPTR(enzo::Coord) px, ENZO_GRAPH_CPTR(enzo::Coord) py,
    ENZO_GRAPH_CPTR(enzo::Coord) pz, ENZO_GRAPH_CPTR(enzo::Real) vx, ENZO_GRAPH_CPTR(enzo::Real) vy,
    ENZO_GRAPH_CPTR(enzo::Real) vz, ENZO_GRAPH_PTR(enzo::Real) pax, ENZO_GRAPH_PTR(enzo::Real) pay,
    ENZO_GRAPH_PTR(enzo::Real) paz, ENZO_GRAPH_CPTR(int) ptype, ENZO_GRAPH_CPTR(int) pgidx,
    ENZO_GRAPH_CPTR(enzo::part_dev::AccGatherGridDescPOD) d_gd, std::int32_t lvl_begin,
    std::int32_t n_lvl, std::int32_t g_first, std::int32_t num_lvl_grids,
    std::int32_t deleted_type) {
  const std::int32_t i = static_cast<std::int32_t>(ENZO_GRAPH_GID_X());
  if (i >= n_lvl) {
    return;
  }
  const int p = static_cast<int>(lvl_begin + i);
  if (ptype[p] == deleted_type) {
    return;
  }
  const int rel = pgidx[p] - g_first;
  if (rel < 0 || rel >= num_lvl_grids) {
    return;
  }
  const enzo::part_dev::AccGatherGridDescPOD gd = d_gd[rel];
  if (!gd.valid) {
    return;
  }
  const enzo::Coord py_v = (py != nullptr) ? py[p] : enzo::Coord(0);
  const enzo::Coord pz_v = (pz != nullptr) ? pz[p] : enzo::Coord(0);
  const enzo::Real vy_v = (vy != nullptr) ? vy[p] : enzo::Real(0);
  const enzo::Real vz_v = (vz != nullptr) ? vz[p] : enzo::Real(0);
  enzo::part_dev::gather_cic_nd_vec(px[p], py_v, pz_v, vx[p], vy_v, vz_v, gd, pax, pay, paz, p);
}

#if defined(ENZO_GPU_GRAPH_CUDA)
__launch_bounds__(256, 4)
#endif
ENZO_GRAPH_GLOBAL void enzo_part_zero_gmfp(ENZO_GRAPH_CPTR(enzo::part_dev::ZeroGmfpDescPOD) d_zd,
                                           ENZO_GRAPH_CPTR(std::int32_t) d_toffs,
                                           std::int32_t n_descs, std::int32_t total_tiles) {
  const std::int32_t tile_id = static_cast<std::int32_t>(ENZO_GRAPH_BID_X());
  if (tile_id >= total_tiles) {
    return;
  }
  const std::int32_t di = enzo::sbc::graph_detail::find_sub_idx(d_toffs, n_descs, tile_id);
  const std::int32_t idx =
      (tile_id - d_toffs[di]) * 256 + static_cast<std::int32_t>(ENZO_GRAPH_LID_X());
  const enzo::part_dev::ZeroGmfpDescPOD zd = d_zd[di];
  if (idx < zd.n_elems) {
    zd.ptr[idx] = enzo::Real(0.0);
  }
}

#if defined(ENZO_GPU_GRAPH_CUDA)
__launch_bounds__(256, 4)
#endif
ENZO_GRAPH_GLOBAL void enzo_part_dep_rank(
    ENZO_GRAPH_CPTR(enzo::Coord) px, ENZO_GRAPH_CPTR(enzo::Coord) py,
    ENZO_GRAPH_CPTR(enzo::Coord) pz, ENZO_GRAPH_CPTR(enzo::Real) vx, ENZO_GRAPH_CPTR(enzo::Real) vy,
    ENZO_GRAPH_CPTR(enzo::Real) vz, ENZO_GRAPH_CPTR(enzo::Real) pm, ENZO_GRAPH_CPTR(int) ptype,
    ENZO_GRAPH_CPTR(int) pgidx, ENZO_GRAPH_CPTR(enzo::part_dev::DepSourceGridDescPOD) d_sd,
    std::int32_t p_begin, std::int32_t n_dep_particles, std::int32_t g_first,
    std::int32_t num_src_grids, std::int32_t deleted_type) {
  const std::int32_t i = static_cast<std::int32_t>(ENZO_GRAPH_GID_X());
  if (i >= n_dep_particles) {
    return;
  }
  const int p = static_cast<int>(p_begin + i);
  if (ptype[p] == deleted_type) {
    return;
  }
  const int rel = pgidx[p] - g_first;
  if (rel < 0 || rel >= num_src_grids) {
    return;
  }
  const enzo::part_dev::DepSourceGridDescPOD sd = d_sd[rel];
  if (sd.d_field == nullptr) {
    return;
  }
  const enzo::Coord py_v = (py != nullptr) ? py[p] : enzo::Coord(0);
  const enzo::Coord pz_v = (pz != nullptr) ? pz[p] : enzo::Coord(0);
  const enzo::Real vx_v = (vx != nullptr) ? vx[p] : enzo::Real(0);
  const enzo::Real vy_v = (vy != nullptr) ? vy[p] : enzo::Real(0);
  const enzo::Real vz_v = (vz != nullptr) ? vz[p] : enzo::Real(0);
  enzo::cic::deposit_particle_nd<true>(px[p], py_v, pz_v, vx_v, vy_v, vz_v, pm[p], sd.dp,
                                       sd.d_field);
}

#if defined(ENZO_GPU_GRAPH_CUDA)
__launch_bounds__(256, 4)
#endif
ENZO_GRAPH_GLOBAL void enzo_star_filter_batch(
    ENZO_GRAPH_CPTR(enzo::part_dev::StarFilterTilePOD) d_tiles, std::int32_t ntiles,
    ENZO_GRAPH_CPTR(enzo::part_dev::StarCandidateBatchGridPOD) d_grids,
    ENZO_GRAPH_CPTR(enzo::part_dev::SubgridBoxPOD) d_subs, ENZO_GRAPH_PTR(std::uint8_t) d_flags,
    enzo::Real rho_thresh_override, std::int32_t check_div_override) {
  const std::int32_t tile_id = static_cast<std::int32_t>(ENZO_GRAPH_BID_X());
  if (tile_id >= ntiles) {
    return;
  }
  const enzo::part_dev::StarFilterTilePOD t = d_tiles[tile_id];
  const std::int32_t c =
      static_cast<std::int32_t>(t.elem_start) + static_cast<std::int32_t>(ENZO_GRAPH_LID_X());
  enzo::part_dev::sf_eval_batch_filter_cell(d_grids, d_subs, d_flags, t.item_idx, c,
                                            rho_thresh_override, check_div_override);
}

#if defined(ENZO_GPU_GRAPH_CUDA)
__launch_bounds__(128, 8)
#endif
ENZO_GRAPH_GLOBAL void enzo_star_gather_states(
    ENZO_GRAPH_CPTR(int) d_slots, std::int32_t num_slots, std::int32_t nattr,
    ENZO_GRAPH_CPTR(enzo::Coord) px, ENZO_GRAPH_CPTR(enzo::Coord) py,
    ENZO_GRAPH_CPTR(enzo::Coord) pz, ENZO_GRAPH_CPTR(enzo::Real) vx, ENZO_GRAPH_CPTR(enzo::Real) vy,
    ENZO_GRAPH_CPTR(enzo::Real) vz, ENZO_GRAPH_CPTR(enzo::Real) d_mass,
    ENZO_GRAPH_CPTR(enzo::Real) a0, ENZO_GRAPH_CPTR(enzo::Real) a1, ENZO_GRAPH_CPTR(enzo::Real) a2,
    ENZO_GRAPH_PTR(enzo::part_dev::SpecialStarStatePOD) d_out) {
  const std::int32_t k = static_cast<std::int32_t>(ENZO_GRAPH_GID_X());
  if (k >= num_slots) {
    return;
  }
  enzo::part_dev::gather_special_star_state_item(d_slots[k], nattr, px, py, pz, vx, vy, vz, d_mass,
                                                 a0, a1, a2, d_out[k]);
}

#if defined(ENZO_GPU_GRAPH_CUDA)
__launch_bounds__(256, 4)
#endif
ENZO_GRAPH_GLOBAL void enzo_rh_copy_zones(ENZO_GRAPH_CPTR(enzo::rh_dev::CopyZoneBoxDesc) d_boxes,
                                          ENZO_GRAPH_CPTR(std::int32_t) d_toffs,
                                          std::int32_t n_boxes, std::int32_t total_tiles) {
  const std::int32_t tile_id = static_cast<std::int32_t>(ENZO_GRAPH_BID_X());
  if (tile_id >= total_tiles) {
    return;
  }
  const std::int32_t box_idx = enzo::sbc::graph_detail::find_sub_idx(d_toffs, n_boxes, tile_id);
  const std::int32_t cell_idx =
      (tile_id - d_toffs[box_idx]) * 256 + static_cast<std::int32_t>(ENZO_GRAPH_LID_X());
  enzo::rh_dev::copy_zone_box_item(d_boxes, box_idx, cell_idx);
}

#if defined(ENZO_GPU_GRAPH_CUDA)
__launch_bounds__(256, 4)
#endif
ENZO_GRAPH_GLOBAL void enzo_rh_pack_xrank(ENZO_GRAPH_CPTR(enzo::rh_dev::XrankPackDesc) d_p,
                                          ENZO_GRAPH_CPTR(std::int32_t) d_toffs,
                                          ENZO_GRAPH_PTR(enzo::Real) out_buf, std::int32_t n_packs,
                                          std::int32_t total_tiles) {
  const std::int32_t tile_id = static_cast<std::int32_t>(ENZO_GRAPH_BID_X());
  if (tile_id >= total_tiles) {
    return;
  }
  const std::int32_t desc_idx = enzo::sbc::graph_detail::find_sub_idx(d_toffs, n_packs, tile_id);
  const std::int32_t elem_idx =
      (tile_id - d_toffs[desc_idx]) * 256 + static_cast<std::int32_t>(ENZO_GRAPH_LID_X());
  enzo::rh_dev::rh_xrank_pack_item(d_p, out_buf, desc_idx, elem_idx);
}

#if defined(ENZO_GPU_GRAPH_CUDA)
__launch_bounds__(256, 4)
#endif
ENZO_GRAPH_GLOBAL void enzo_rh_unpack_xrank(ENZO_GRAPH_CPTR(enzo::rh_dev::XrankUnpackDesc) d_u,
                                            ENZO_GRAPH_CPTR(std::int32_t) d_toffs,
                                            ENZO_GRAPH_CPTR(enzo::Real) in_buf,
                                            std::int32_t n_unpacks, std::int32_t total_tiles) {
  const std::int32_t tile_id = static_cast<std::int32_t>(ENZO_GRAPH_BID_X());
  if (tile_id >= total_tiles) {
    return;
  }
  const std::int32_t desc_idx = enzo::sbc::graph_detail::find_sub_idx(d_toffs, n_unpacks, tile_id);
  const std::int32_t elem_idx =
      (tile_id - d_toffs[desc_idx]) * 256 + static_cast<std::int32_t>(ENZO_GRAPH_LID_X());
  enzo::rh_dev::rh_xrank_unpack_item(d_u, in_buf, desc_idx, elem_idx);
}

#if defined(ENZO_GPU_GRAPH_CUDA)
__launch_bounds__(256, 4)
#endif
ENZO_GRAPH_GLOBAL void enzo_pmff_dep_rank(
    ENZO_GRAPH_CPTR(enzo::Coord) px, ENZO_GRAPH_CPTR(enzo::Coord) py,
    ENZO_GRAPH_CPTR(enzo::Coord) pz, ENZO_GRAPH_CPTR(enzo::Real) pm, ENZO_GRAPH_CPTR(int) ptype,
    ENZO_GRAPH_CPTR(int) pgidx, ENZO_GRAPH_CPTR(enzo::part_dev::PmffRankGridDescPOD) d_descs,
    std::int32_t lvl_begin, std::int32_t n_lvl, std::int32_t g_first,
    std::int32_t num_store_lvl_grids, std::int32_t deleted_type) {
  const std::int32_t i = static_cast<std::int32_t>(ENZO_GRAPH_GID_X());
  if (i >= n_lvl) {
    return;
  }
  enzo::part_dev::pmff_dep_rank_item(i, lvl_begin, g_first, num_store_lvl_grids, deleted_type, px,
                                     py, pz, pm, ptype, pgidx, d_descs);
}

#if defined(ENZO_GPU_GRAPH_CUDA)
__launch_bounds__(256, 4)
#endif
ENZO_GRAPH_GLOBAL void enzo_pmff_thresh_bits(
    ENZO_GRAPH_CPTR(enzo::part_dev::StarFilterTilePOD) d_wt, std::int32_t ntiles,
    ENZO_GRAPH_CPTR(enzo::part_dev::PmffRankGridDescPOD) d_descs, ENZO_GRAPH_PTR(std::int32_t) d_any,
    enzo::Real thresh4) {
  const std::int32_t tile_id = static_cast<std::int32_t>(ENZO_GRAPH_BID_X());
  if (tile_id >= ntiles) {
    return;
  }
  const enzo::part_dev::StarFilterTilePOD t = d_wt[tile_id];
  const std::int32_t widx =
      static_cast<std::int32_t>(t.elem_start) + static_cast<std::int32_t>(ENZO_GRAPH_LID_X());
  enzo::part_dev::pmff_thresh_bits_item(d_descs, d_any, thresh4, t.item_idx, widx);
}

#if defined(ENZO_GPU_GRAPH_CUDA)
__launch_bounds__(256, 4)
#endif
ENZO_GRAPH_GLOBAL void enzo_rh_flag_k1(ENZO_GRAPH_CPTR(enzo::rh_dev::FlagGridDesc) d_grids,
                                       ENZO_GRAPH_CPTR(std::int32_t) d_t1, std::int32_t nloc,
                                       std::int32_t n_t1_tiles,
                                       ENZO_GRAPH_CPTR(std::uint32_t) d_bits,
                                       ENZO_GRAPH_PTR(std::uint8_t) d_act_raw,
                                       enzo::rh_dev::RhFlagK1Params prm) {
  const std::int32_t tile_id = static_cast<std::int32_t>(ENZO_GRAPH_BID_X());
  if (tile_id >= n_t1_tiles) {
    return;
  }
  const std::int32_t grid_idx = enzo::sbc::graph_detail::find_sub_idx(d_t1, nloc, tile_id);
  const std::int32_t aidx =
      (tile_id - d_t1[grid_idx]) * 256 + static_cast<std::int32_t>(ENZO_GRAPH_LID_X());
  enzo::rh_dev::rh_flag_k1_item(d_grids, d_bits, d_act_raw, grid_idx, aidx, prm);
}

#if defined(ENZO_GPU_GRAPH_CUDA)
__launch_bounds__(256, 4)
#endif
ENZO_GRAPH_GLOBAL void enzo_rh_flag_k2(ENZO_GRAPH_CPTR(enzo::rh_dev::FlagGridDesc) d_grids,
                                       ENZO_GRAPH_CPTR(std::int32_t) d_t2, std::int32_t nloc,
                                       std::int32_t n_t2_tiles,
                                       ENZO_GRAPH_CPTR(enzo::rh_dev::StaticBoxDesc) d_stboxes,
                                       ENZO_GRAPH_CPTR(enzo::rh_dev::GpuFlagForbBoxDesc) d_forb,
                                       ENZO_GRAPH_PTR(std::uint8_t) d_act,
                                       ENZO_GRAPH_PTR(int) d_counts,
                                       enzo::rh_dev::RhFlagK2Params prm) {
  const std::int32_t tile_id = static_cast<std::int32_t>(ENZO_GRAPH_BID_X());
  if (tile_id >= n_t2_tiles) {
    return;
  }
  const std::int32_t grid_idx = enzo::sbc::graph_detail::find_sub_idx(d_t2, nloc, tile_id);
  const std::int32_t aidx =
      (tile_id - d_t2[grid_idx]) * 256 + static_cast<std::int32_t>(ENZO_GRAPH_LID_X());
  const int hit_val =
      enzo::rh_dev::rh_flag_k2_eval_cell(d_grids, d_stboxes, d_forb, d_act, grid_idx, aidx, prm);
#if defined(ENZO_GPU_GRAPH_CUDA)
  const unsigned active = __activemask();
  const unsigned hit_mask = __ballot_sync(active, hit_val != 0);
  if (hit_mask != 0u) {
    const unsigned peer_mask = __match_any_sync(active, static_cast<int>(grid_idx));
    const unsigned same_hits = peer_mask & hit_mask;
    const unsigned leader = peer_mask & (~peer_mask + 1u);
    const unsigned lane = static_cast<unsigned>(threadIdx.x & 31);
    if ((1u << lane) == leader && same_hits != 0u) {
      atomicAdd(&d_counts[grid_idx], __popc(same_hits));
    }
  }
#else
  if (hit_val != 0) {
    enzo::device::atomic_fetch_add_i32(&d_counts[grid_idx], 1);
  }
#endif
}

#if defined(ENZO_GPU_GRAPH_CUDA)
__launch_bounds__(64, 8)
#endif
ENZO_GRAPH_GLOBAL void enzo_rh_dilate_x(ENZO_GRAPH_CPTR(enzo::rh_dev::FlagGridDesc) d_gp,
                                        ENZO_GRAPH_CPTR(std::int32_t) d_tx_off, std::int32_t nloc,
                                        std::int32_t n_tx_tiles, std::int32_t b,
                                        ENZO_GRAPH_CPTR(std::uint8_t) d_pad,
                                        ENZO_GRAPH_PTR(std::uint8_t) d_tx) {
  const std::int32_t tile_id = static_cast<std::int32_t>(ENZO_GRAPH_BID_X());
  if (tile_id >= n_tx_tiles) {
    return;
  }
  const std::int32_t grid_idx = enzo::sbc::graph_detail::find_sub_idx(d_tx_off, nloc, tile_id);
  const std::int32_t line_i32 =
      (tile_id - d_tx_off[grid_idx]) * 64 + static_cast<std::int32_t>(ENZO_GRAPH_LID_X());
  enzo::rh_dev::dilate_x_line_item(d_gp, grid_idx, line_i32, b, d_pad, d_tx);
}

#if defined(ENZO_GPU_GRAPH_CUDA)
__launch_bounds__(64, 8)
#endif
ENZO_GRAPH_GLOBAL void enzo_rh_dilate_y(ENZO_GRAPH_CPTR(enzo::rh_dev::FlagGridDesc) d_gp,
                                        ENZO_GRAPH_CPTR(std::int32_t) d_ty_off, std::int32_t nloc,
                                        std::int32_t n_ty_tiles, std::int32_t b,
                                        ENZO_GRAPH_CPTR(std::uint8_t) d_tx,
                                        ENZO_GRAPH_PTR(std::uint8_t) d_ty) {
  const std::int32_t tile_id = static_cast<std::int32_t>(ENZO_GRAPH_BID_X());
  if (tile_id >= n_ty_tiles) {
    return;
  }
  const std::int32_t grid_idx = enzo::sbc::graph_detail::find_sub_idx(d_ty_off, nloc, tile_id);
  const std::int32_t line_i32 =
      (tile_id - d_ty_off[grid_idx]) * 64 + static_cast<std::int32_t>(ENZO_GRAPH_LID_X());
  enzo::rh_dev::dilate_y_line_item(d_gp, grid_idx, line_i32, b, d_tx, d_ty);
}

#if defined(ENZO_GPU_GRAPH_CUDA)
__launch_bounds__(64, 8)
#endif
ENZO_GRAPH_GLOBAL void enzo_rh_dilate_z(ENZO_GRAPH_CPTR(enzo::rh_dev::FlagGridDesc) d_gp,
                                        ENZO_GRAPH_CPTR(std::int32_t) d_tz_off, std::int32_t nloc,
                                        std::int32_t n_tz_tiles, std::int32_t b,
                                        ENZO_GRAPH_CPTR(std::uint8_t) d_ty,
                                        ENZO_GRAPH_PTR(std::uint8_t) d_dilated) {
  const std::int32_t tile_id = static_cast<std::int32_t>(ENZO_GRAPH_BID_X());
  if (tile_id >= n_tz_tiles) {
    return;
  }
  const std::int32_t grid_idx = enzo::sbc::graph_detail::find_sub_idx(d_tz_off, nloc, tile_id);
  const std::int32_t line_i32 =
      (tile_id - d_tz_off[grid_idx]) * 64 + static_cast<std::int32_t>(ENZO_GRAPH_LID_X());
  enzo::rh_dev::dilate_z_line_item(d_gp, grid_idx, line_i32, b, d_ty, d_dilated);
}

#if defined(ENZO_GPU_GRAPH_CUDA)
__launch_bounds__(256, 2)
#endif
ENZO_GRAPH_GLOBAL void enzo_ifv_prolong_k1(
    ENZO_GRAPH_CPTR(enzo::rh_dev::IfvSubDesc) d_subs,
    ENZO_GRAPH_CPTR(enzo::rh_dev::IfvFieldMeta) d_metas,
    ENZO_GRAPH_CPTR(enzo::rh_dev::IfvBatchTilePOD) d_tiles, std::int32_t n_tiles,
    ENZO_GRAPH_PTR(std::int32_t) d_err, enzo::Real tiny_val, enzo::Real eps_denom) {
  const std::int32_t tile_id = static_cast<std::int32_t>(ENZO_GRAPH_BID_X());
  if (tile_id >= n_tiles) {
    return;
  }
  const enzo::rh_dev::IfvBatchTilePOD t = d_tiles[tile_id];
  const std::int64_t local_i64 = t.elem_start + static_cast<std::int64_t>(ENZO_GRAPH_LID_X());
  enzo::rh_dev::ifv_prolong_k1_item(d_subs, d_metas, d_err, t.item_idx, local_i64, tiny_val,
                                    eps_denom);
}

#if defined(ENZO_GPU_GRAPH_CUDA)
__launch_bounds__(256, 4)
#endif
ENZO_GRAPH_GLOBAL void enzo_ifv_prolong_k2(
    ENZO_GRAPH_CPTR(enzo::rh_dev::IfvSubDesc) d_subs,
    ENZO_GRAPH_CPTR(enzo::rh_dev::IfvFieldMeta) d_metas,
    ENZO_GRAPH_CPTR(enzo::rh_dev::IfvBatchTilePOD) d_tiles, std::int32_t n_tiles) {
  const std::int32_t tile_id = static_cast<std::int32_t>(ENZO_GRAPH_BID_X());
  if (tile_id >= n_tiles) {
    return;
  }
  const enzo::rh_dev::IfvBatchTilePOD t = d_tiles[tile_id];
  const std::int64_t cidx_i64 = t.elem_start + static_cast<std::int64_t>(ENZO_GRAPH_LID_X());
  enzo::rh_dev::ifv_prolong_k2_item(d_subs, d_metas, t.item_idx, cidx_i64);
}

#if defined(ENZO_GPU_GRAPH_CUDA)
__launch_bounds__(256, 4)
#endif
ENZO_GRAPH_GLOBAL void enzo_rebin_gather_local(enzo::part_dev::RebinPermuteArgs args) {
  const int dst = ENZO_GRAPH_GID_X();
  enzo::part_dev::rebin_gather_local_item(args, dst);
}

#if defined(ENZO_GPU_GRAPH_CUDA)
__launch_bounds__(256, 4)
#endif
ENZO_GRAPH_GLOBAL void enzo_rebin_writeback(enzo::part_dev::RebinPermuteArgs args) {
  const int i = ENZO_GRAPH_GID_X();
  enzo::part_dev::rebin_writeback_item(args, i);
}

#if defined(ENZO_GPU_GRAPH_CUDA)
__launch_bounds__(256, 4)
#endif
ENZO_GRAPH_GLOBAL void enzo_dse_source_subbricks(
    ENZO_GRAPH_CPTR(enzo::particles::SourceSubBrickTilePOD) d_tiles, std::int32_t num_tiles,
    ENZO_GRAPH_CPTR(enzo::particles::SourceGridDescriptorPOD) d_grids,
    ENZO_GRAPH_CPTR(std::int32_t) d_csr_indices,
    ENZO_GRAPH_CPTR(enzo::particles::SphereSourceProxyPOD) d_proxies,
    ENZO_GRAPH_CPTR(double) d_proxy_yields, std::int64_t total_cells, std::int32_t ndim,
    enzo::Coord dw0, enzo::Coord dw1, enzo::Coord dw2, std::uint8_t p0, std::uint8_t p1,
    std::uint8_t p2, std::int32_t overlap_mode) {
  const std::int64_t tid = static_cast<std::int64_t>(ENZO_GRAPH_GID_X());
  if (tid < total_cells) {
    enzo::particles::dse_detail::dse_eval_tile_cell(
        d_tiles, num_tiles, d_grids, d_csr_indices, d_proxies, d_proxy_yields, tid, ndim, dw0, dw1,
        dw2, p0 != 0U, p1 != 0U, p2 != 0U, overlap_mode);
  }
}

#if defined(ENZO_GPU_GRAPH_CUDA)
__launch_bounds__(256, 4)
#endif
ENZO_GRAPH_GLOBAL void enzo_ufg_pack_flux(ENZO_GRAPH_CPTR(enzo::ufg::UfgFluxPackTask) d_pt,
                                          ENZO_GRAPH_CPTR(std::int32_t) d_po, std::int32_t n_tasks,
                                          std::int32_t total_tiles) {
  const std::int32_t tile_id = static_cast<std::int32_t>(ENZO_GRAPH_BID_X());
  if (tile_id >= total_tiles) {
    return;
  }
  const std::int32_t tidx = enzo::sbc::graph_detail::find_sub_idx(d_po, n_tasks, tile_id);
  const std::int32_t lin =
      (tile_id - d_po[tidx]) * 256 + static_cast<std::int32_t>(ENZO_GRAPH_LID_X());
  enzo::ufg::ufg_pack_flux_item(d_pt, tidx, lin);
}

#if defined(ENZO_GPU_GRAPH_CUDA)
__launch_bounds__(128, 8)
#endif
ENZO_GRAPH_GLOBAL void enzo_dse_radial_shell(
    ENZO_GRAPH_CPTR(enzo::particles::GpuRadialTaskPOD) d_tasks,
    ENZO_GRAPH_CPTR(enzo::particles::RadialCoverBoxPOD) d_covers,
    ENZO_GRAPH_CPTR(std::int32_t) d_toffs,
    ENZO_GRAPH_PTR(enzo::particles::RadialShellHistogram) d_hists, std::int32_t n_tasks,
    std::int32_t total_tiles, std::int32_t ndim, enzo::Coord dw0, enzo::Coord dw1, enzo::Coord dw2,
    std::int32_t p0, std::int32_t p1, std::int32_t p2) {
  const std::int32_t tile_id = static_cast<std::int32_t>(ENZO_GRAPH_BID_X());
  if (tile_id >= total_tiles) {
    return;
  }
  const std::int32_t t_idx = enzo::sbc::graph_detail::find_sub_idx(d_toffs, n_tasks, tile_id);
  const std::int32_t loc =
      (tile_id - d_toffs[t_idx]) * 128 + static_cast<std::int32_t>(ENZO_GRAPH_LID_X());
  enzo::particles::dse_detail::dse_radial_shell_item(d_tasks, d_covers, d_hists, ndim, dw0, dw1,
                                                     dw2, p0, p1, p2, t_idx, loc);
}

#if defined(ENZO_GPU_GRAPH_CUDA)
__launch_bounds__(256, 4)
#endif
ENZO_GRAPH_GLOBAL void enzo_pdf_pack_subboxes(
    ENZO_GRAPH_CPTR(enzo::grav_xrank::SubBoxPackDesc) d_p,
    ENZO_GRAPH_CPTR(enzo::pdf::SubBoxBatchTilePOD) d_t, ENZO_GRAPH_PTR(enzo::Real) d_out,
    std::int32_t n_tiles) {
  const std::int32_t tile_id = static_cast<std::int32_t>(ENZO_GRAPH_BID_X());
  if (tile_id >= n_tiles) {
    return;
  }
  const enzo::pdf::SubBoxBatchTilePOD t = d_t[tile_id];
  const std::int32_t idx =
      static_cast<std::int32_t>(t.elem_start) + static_cast<std::int32_t>(ENZO_GRAPH_LID_X());
  enzo::pdf::pdf_pack_subbox_item(d_p, d_out, t.item_idx, idx);
}

#if defined(ENZO_GPU_GRAPH_CUDA)
__launch_bounds__(256, 4)
#endif
ENZO_GRAPH_GLOBAL void enzo_pdf_add_subboxes_copy(
    ENZO_GRAPH_CPTR(enzo::grav_xrank::SubBoxAddDesc) d_a,
    ENZO_GRAPH_CPTR(enzo::pdf::SubBoxBatchTilePOD) d_t, ENZO_GRAPH_CPTR(enzo::Real) d_in,
    std::int32_t n_tiles) {
  const std::int32_t tile_id = static_cast<std::int32_t>(ENZO_GRAPH_BID_X());
  if (tile_id >= n_tiles) {
    return;
  }
  const enzo::pdf::SubBoxBatchTilePOD t = d_t[tile_id];
  const std::int32_t idx =
      static_cast<std::int32_t>(t.elem_start) + static_cast<std::int32_t>(ENZO_GRAPH_LID_X());
  enzo::pdf::pdf_add_subbox_item<true>(d_a, d_in, t.item_idx, idx);
}

#if defined(ENZO_GPU_GRAPH_CUDA)
__launch_bounds__(256, 4)
#endif
ENZO_GRAPH_GLOBAL void enzo_pdf_add_subboxes_atomic(
    ENZO_GRAPH_CPTR(enzo::grav_xrank::SubBoxAddDesc) d_a,
    ENZO_GRAPH_CPTR(enzo::pdf::SubBoxBatchTilePOD) d_t, ENZO_GRAPH_CPTR(enzo::Real) d_in,
    std::int32_t n_tiles) {
  const std::int32_t tile_id = static_cast<std::int32_t>(ENZO_GRAPH_BID_X());
  if (tile_id >= n_tiles) {
    return;
  }
  const enzo::pdf::SubBoxBatchTilePOD t = d_t[tile_id];
  const std::int32_t idx =
      static_cast<std::int32_t>(t.elem_start) + static_cast<std::int32_t>(ENZO_GRAPH_LID_X());
  enzo::pdf::pdf_add_subbox_item<false>(d_a, d_in, t.item_idx, idx);
}

#if defined(ENZO_GPU_GRAPH_CUDA)
__launch_bounds__(256, 4)
#endif
ENZO_GRAPH_GLOBAL void enzo_part_sparse_scatter(
    ENZO_GRAPH_CPTR(enzo::part_dev::SparseScatterEntryPOD) d_entries, std::int32_t n_entries) {
  const std::int32_t i = static_cast<std::int32_t>(ENZO_GRAPH_GID_X());
  enzo::part_dev::part_sparse_scatter_item(d_entries, n_entries, i);
}

#if defined(ENZO_GPU_GRAPH_CUDA)
__launch_bounds__(128, 4)
#endif
ENZO_GRAPH_GLOBAL void enzo_part_apply_mirror_patches(
    ENZO_GRAPH_CPTR(enzo::part_dev::PendingMirrorPatchPOD) d_patches, std::int32_t num_patches,
    std::int32_t ndim, std::int32_t nattr, ENZO_GRAPH_PTR(enzo::Coord) d_px,
    ENZO_GRAPH_PTR(enzo::Coord) d_py, ENZO_GRAPH_PTR(enzo::Coord) d_pz,
    ENZO_GRAPH_PTR(enzo::Real) d_vx, ENZO_GRAPH_PTR(enzo::Real) d_vy,
    ENZO_GRAPH_PTR(enzo::Real) d_vz, ENZO_GRAPH_PTR(enzo::Real) d_mass, ENZO_GRAPH_PTR(int) d_type,
    ENZO_GRAPH_PTR(enzo::Real) d_a0, ENZO_GRAPH_PTR(enzo::Real) d_a1,
    ENZO_GRAPH_PTR(enzo::Real) d_a2) {
  const std::int32_t i = static_cast<std::int32_t>(ENZO_GRAPH_GID_X());
  if (i >= num_patches) {
    return;
  }
  enzo::part_dev::apply_single_mirror_patch(d_patches[i], ndim, nattr, d_px, d_py, d_pz, d_vx, d_vy,
                                            d_vz, d_mass, d_type, d_a0, d_a1, d_a2);
}

#if defined(ENZO_GPU_GRAPH_CUDA)
__launch_bounds__(256, 4)
#endif
ENZO_GRAPH_GLOBAL void enzo_rt_find_max_rad_level(
    ENZO_GRAPH_CPTR(enzo::pdf::RadCountDescPOD) d_descs, ENZO_GRAPH_CPTR(std::int32_t) d_toffs,
    ENZO_GRAPH_PTR(std::int32_t) d_hit, std::int32_t n_descs, std::int32_t total_tiles) {
  const std::int32_t tile_id = static_cast<std::int32_t>(ENZO_GRAPH_BID_X());
  if (tile_id >= total_tiles) {
    return;
  }
  const std::int32_t gidx = enzo::sbc::graph_detail::find_sub_idx(d_toffs, n_descs, tile_id);
  const std::int32_t cidx =
      (tile_id - d_toffs[gidx]) * 256 + static_cast<std::int32_t>(ENZO_GRAPH_LID_X());
  enzo::pdf::rt_find_max_rad_item(d_descs, d_hit, gidx, cidx);
}

#if defined(ENZO_GPU_GRAPH_CUDA)
__launch_bounds__(256, 4)
#endif
ENZO_GRAPH_GLOBAL void enzo_ufg_proj_unpack(ENZO_GRAPH_CPTR(enzo::ufg::ProjUnpackDesc) d_u,
                                            ENZO_GRAPH_CPTR(enzo::ufg::ProjFieldMeta) d_m,
                                            ENZO_GRAPH_CPTR(std::int32_t) d_o,
                                            std::int32_t n_unpacks, std::int32_t total_tiles) {
  const std::int32_t tile_id = static_cast<std::int32_t>(ENZO_GRAPH_BID_X());
  if (tile_id >= total_tiles) {
    return;
  }
  const std::int32_t idx_u = enzo::sbc::graph_detail::find_sub_idx(d_o, n_unpacks, tile_id);
  const std::int32_t lin =
      (tile_id - d_o[idx_u]) * 256 + static_cast<std::int32_t>(ENZO_GRAPH_LID_X());
  enzo::ufg::ufg_proj_unpack_item(d_u, d_m, idx_u, lin);
}

#if defined(ENZO_GPU_GRAPH_CUDA)
__launch_bounds__(128, 4)
ENZO_GRAPH_GLOBAL void enzo_rh_subtree_complete(
    ENZO_GRAPH_CPTR(std::uint8_t) d_act, ENZO_GRAPH_CPTR(enzo::rh_dev::GpuSubtreeNode) d_roots,
    std::int32_t num_boxes, enzo::rh_dev::GpuSubtreeParams prm,
    ENZO_GRAPH_PTR(enzo::rh_dev::GpuSubtreeNode) d_q_all, ENZO_GRAPH_PTR(int) d_sig_all,
    ENZO_GRAPH_PTR(int) d_d2_all, ENZO_GRAPH_PTR(int) d_out_cnt) {
  const int gtid = static_cast<int>(ENZO_GRAPH_GID_X());
  enzo::rh_dev::gpu_subtree_warp_spmd_body(gtid, static_cast<int>(num_boxes), d_act, d_roots, prm,
                                           d_q_all, d_sig_all, d_d2_all, d_out_cnt);
}

__launch_bounds__(256, 4)
ENZO_GRAPH_GLOBAL void enzo_rh_proto_box_sig(
    ENZO_GRAPH_CPTR(std::uint8_t) d_act, ENZO_GRAPH_CPTR(enzo::rh_dev::GpuProtoBoxDesc) d_boxes,
    ENZO_GRAPH_CPTR(std::int32_t) d_team_offs, std::int32_t num_boxes, std::int32_t total_teams,
    ENZO_GRAPH_PTR(int) d_sigs) {
  const std::int32_t team_id = static_cast<std::int32_t>(ENZO_GRAPH_BID_X());
  if (team_id >= total_teams) {
    return;
  }
  __shared__ int s_sig[enzo::rh_dev::kMaxTeamSigInts];
  const std::int32_t bi = enzo::sbc::graph_detail::find_sub_idx(d_team_offs, num_boxes, team_id);
  const enzo::rh_dev::GpuProtoBoxDesc bd = d_boxes[bi];
  const int local_team = static_cast<int>(team_id - d_team_offs[bi]);
  const int sig_len = bd.dim0 + bd.dim1 + bd.dim2;
  const bool use_shared = (sig_len <= enzo::rh_dev::kMaxTeamSigInts);
  int *const sx = use_shared ? s_sig : (d_sigs + bd.sig_off0);
  int *const sy = use_shared ? (s_sig + bd.dim0) : (d_sigs + bd.sig_off1);
  int *const sz = use_shared ? (s_sig + bd.dim0 + bd.dim1) : (d_sigs + bd.sig_off2);
  const int tid = static_cast<int>(ENZO_GRAPH_LID_X());
  if (use_shared) {
    for (int t = tid; t < sig_len; t += 256) {
      s_sig[t] = 0;
    }
    enzo::device::team_barrier();
  }
  enzo::rh_dev::proto_box_sig_thread_accumulate(tid, 256, d_act, bd, local_team, sx, sy, sz);
  if (use_shared) {
    enzo::device::team_barrier();
    enzo::rh_dev::proto_box_sig_thread_flush(tid, 256, bd, sx, sy, sz, d_sigs);
  }
}
__launch_bounds__(256, 2)
ENZO_GRAPH_GLOBAL void enzo_rebin_classify_warp(enzo::rebin_dev::RebinClassifyArgs a) {
  const int blk = static_cast<int>(ENZO_GRAPH_BID_X());
  const int tid = static_cast<int>(ENZO_GRAPH_LID_X());
  if (blk >= a.n_cls_blocks) {
    return;
  }
  enzo::rebin_dev::classify_warp_team_body(
      blk, tid, a.n_cls_blocks, a.n_suf, a.sb, *a.d_hdr, a.d_grids, a.d_cb, a.d_cbo, a.d_cbi,
      a.d_old, a.d_l0s, a.d_l0m, a.d_co, a.d_cg, a.d_mt, a.d_px, a.d_py, a.d_pz, a.d_og, a.d_ol,
      a.d_dst, a.d_mk, a.d_ms, a.d_sgc, a.do_dev_sg_tally, a.do_dev_stayed, a.sg_beg_dev,
      a.sg_end_dev, a.stayed_off_dev);
}

__launch_bounds__(256, 2)
ENZO_GRAPH_GLOBAL void enzo_rebin_inplace_collapse(enzo::rebin_dev::RebinInplaceCollapseArgs a) {
  const int blk = static_cast<int>(ENZO_GRAPH_BID_X());
  const int tid = static_cast<int>(ENZO_GRAPH_LID_X());
  if (blk >= a.n_cls_blocks) {
    return;
  }
  enzo::rebin_dev::inplace_collapse_warp_team_body(
      blk, tid, a.n_cls_blocks, a.n_suf, a.sb, a.prefix_grids, a.min_level_val, a.num_base_grids,
      *a.d_hdr, a.d_grids, a.d_cb, a.d_cbo, a.d_cbi, a.d_old, a.d_l0s, a.d_l0m, a.d_co, a.d_cg,
      a.d_mt, a.d_px, a.d_py, a.d_pz, a.d_mass, a.d_og, a.d_ol, a.d_sgc, a.do_dev_stayed,
      a.stayed_off_dev);
}

__launch_bounds__(256, 4)
ENZO_GRAPH_GLOBAL void enzo_rebin_hist_fused_1blk(
    std::int32_t beff, std::int32_t n_in, std::int32_t clen, std::int32_t G,
    std::int32_t check_remote, std::int32_t my_proc, ENZO_GRAPH_CPTR(int) d_dst,
    ENZO_GRAPH_CPTR(int) d_gprocs, ENZO_GRAPH_PTR(int) d_bhist, ENZO_GRAPH_PTR(int) d_gcnts,
    ENZO_GRAPH_PTR(int) d_brem) {
  const int tid = static_cast<int>(ENZO_GRAPH_LID_X());
  enzo::rebin_dev::rebin_hist_team_body(0, tid, beff, n_in, clen, G, check_remote, my_proc, d_dst,
                                        d_gprocs, d_bhist, d_brem);
  enzo::device::team_barrier();
  enzo::rebin_dev::rebin_col_scan_team_body(tid, G, beff, d_bhist, d_gcnts);
}

__launch_bounds__(256, 4)
ENZO_GRAPH_GLOBAL void enzo_rebin_hist_warp(
    std::int32_t beff, std::int32_t n_in, std::int32_t clen, std::int32_t G,
    std::int32_t check_remote, std::int32_t my_proc, ENZO_GRAPH_CPTR(int) d_dst,
    ENZO_GRAPH_CPTR(int) d_gprocs, ENZO_GRAPH_PTR(int) d_bhist, ENZO_GRAPH_PTR(int) d_brem) {
  const int blk = static_cast<int>(ENZO_GRAPH_BID_X());
  const int tid = static_cast<int>(ENZO_GRAPH_LID_X());
  enzo::rebin_dev::rebin_hist_team_body(blk, tid, beff, n_in, clen, G, check_remote, my_proc, d_dst,
                                        d_gprocs, d_bhist, d_brem);
}

__launch_bounds__(256, 4)
ENZO_GRAPH_GLOBAL void enzo_rebin_col_scan(std::int32_t G, std::int32_t beff,
                                           ENZO_GRAPH_PTR(int) d_bhist,
                                           ENZO_GRAPH_PTR(int) d_gcnts) {
  const int dl = static_cast<int>(ENZO_GRAPH_GID_X());
  if (dl >= G) {
    return;
  }
  int run = 0;
  for (int b = 0; b < beff; ++b) {
    const std::size_t idx =
        static_cast<std::size_t>(b) * static_cast<std::size_t>(G) + static_cast<std::size_t>(dl);
    const int c = d_bhist[idx];
    d_bhist[idx] = run;
    run += c;
  }
  d_gcnts[dl] = run;
}

__launch_bounds__(256, 4)
ENZO_GRAPH_GLOBAL void enzo_rebin_stage_a_identity(std::int32_t n_in,
                                                   ENZO_GRAPH_PTR(int) d_stage_a) {
  const int s = static_cast<int>(ENZO_GRAPH_GID_X());
  if (s < n_in) {
    d_stage_a[s] = s;
  }
}

__launch_bounds__(256, 4)
ENZO_GRAPH_GLOBAL void enzo_rebin_stage_a_scatter(
    std::int32_t beff, std::int32_t clen, std::int32_t n_in, std::int32_t G,
    std::int32_t check_remote, std::int32_t my_proc, ENZO_GRAPH_CPTR(int) d_dst,
    ENZO_GRAPH_CPTR(int) d_dlbase, ENZO_GRAPH_CPTR(int) d_gprocs, ENZO_GRAPH_PTR(int) d_bhist,
    ENZO_GRAPH_PTR(int) d_stage_a) {
  const int blk = static_cast<int>(ENZO_GRAPH_BID_X());
  const int tid = static_cast<int>(ENZO_GRAPH_LID_X());
  enzo::rebin_dev::stage_a_scatter_team_body(blk, tid, beff, clen, n_in, G, check_remote, my_proc,
                                             d_dst, d_dlbase, d_gprocs, d_bhist, d_stage_a);
}

__launch_bounds__(256, 4)
ENZO_GRAPH_GLOBAL void enzo_rebin_med_radix_sort(
    std::int32_t num_med, ENZO_GRAPH_CPTR(enzo::rebin_dev::MedSortGridDescPOD) d_md,
    ENZO_GRAPH_PTR(int) d_stage_a, ENZO_GRAPH_CPTR(std::uint32_t) d_umk,
    ENZO_GRAPH_PTR(std::uint64_t) d_pa_all, ENZO_GRAPH_PTR(std::uint64_t) d_pb_all,
    ENZO_GRAPH_PTR(int) d_mhist) {
  const int gtid = static_cast<int>(ENZO_GRAPH_GID_X());
  enzo::rebin_dev::med_radix_sort_spmd_body(gtid, num_med, d_md, d_stage_a, d_umk, d_pa_all,
                                            d_pb_all, d_mhist);
}

__launch_bounds__(256, 4)
ENZO_GRAPH_GLOBAL void enzo_rebin_big_pack(
    std::int32_t total_warps, ENZO_GRAPH_CPTR(enzo::rebin_dev::BigSortGridDescPOD) d_bd,
    ENZO_GRAPH_CPTR(int) d_wgrid, ENZO_GRAPH_CPTR(int) d_stage_a,
    ENZO_GRAPH_CPTR(std::uint32_t) d_umk, ENZO_GRAPH_PTR(std::uint64_t) d_pa) {
  const int blk = static_cast<int>(ENZO_GRAPH_BID_X());
  const int tid = static_cast<int>(ENZO_GRAPH_LID_X());
  enzo::rebin_dev::big_batched_pack_team_body(blk, tid, total_warps, d_bd, d_wgrid, d_stage_a,
                                              d_umk, d_pa);
}

__launch_bounds__(256, 4)
ENZO_GRAPH_GLOBAL void enzo_rebin_big_hist(
    std::int32_t total_warps, std::int32_t sh32,
    ENZO_GRAPH_CPTR(enzo::rebin_dev::BigSortGridDescPOD) d_bd, ENZO_GRAPH_CPTR(int) d_wgrid,
    ENZO_GRAPH_CPTR(std::uint64_t) p_src_all, ENZO_GRAPH_PTR(int) d_rhist) {
  const int gtid = static_cast<int>(ENZO_GRAPH_GID_X());
  enzo::rebin_dev::big_batched_hist_spmd_body(gtid, total_warps, sh32, d_bd, d_wgrid, p_src_all,
                                              d_rhist);
}

__launch_bounds__(256, 4)
ENZO_GRAPH_GLOBAL void enzo_rebin_big_scan(
    std::int32_t num_big, std::int32_t shift,
    ENZO_GRAPH_CPTR(enzo::rebin_dev::BigSortGridDescPOD) d_bd, ENZO_GRAPH_PTR(int) d_rhist) {
  const int bi = static_cast<int>(ENZO_GRAPH_BID_X());
  if (bi >= num_big) {
    return;
  }
  __shared__ int s_bkt_tot[1024];
  __shared__ int s_warp_sum[32];
  const enzo::rebin_dev::BigSortGridDescPOD bd = d_bd[bi];
  int *const g_hist = d_rhist + static_cast<std::size_t>(bd.warp_beg) * 1024u;
  const int w_cnt = (shift <= bd.max_shift) ? bd.warp_cnt : 0;
  if (w_cnt <= 0) {
    return;
  }
  const int tid = static_cast<int>(ENZO_GRAPH_LID_X());
  for (int b = tid; b < 1024; b += 256) {
    int run = 0;
    for (int m = 0; m < w_cnt; ++m) {
      const int c = g_hist[m * 1024 + b];
      g_hist[m * 1024 + b] = run;
      run += c;
    }
    s_bkt_tot[b] = run;
  }
  enzo::device::team_barrier();
  enzo::rebin_dev::radix10_exclusive_scan_shared(tid, s_bkt_tot, s_warp_sum);
  for (int b = tid; b < 1024; b += 256) {
    const int gbase = s_bkt_tot[b];
    for (int m = 0; m < w_cnt; ++m) {
      g_hist[m * 1024 + b] += gbase;
    }
  }
}

__launch_bounds__(256, 4)
ENZO_GRAPH_GLOBAL void enzo_rebin_big_scatter(
    std::int32_t total_warps, std::int32_t sh32,
    ENZO_GRAPH_CPTR(enzo::rebin_dev::BigSortGridDescPOD) d_bd, ENZO_GRAPH_CPTR(int) d_wgrid,
    ENZO_GRAPH_CPTR(std::uint64_t) p_src_all, ENZO_GRAPH_PTR(std::uint64_t) p_dst_all,
    ENZO_GRAPH_PTR(int) d_rhist) {
  const int gtid = static_cast<int>(ENZO_GRAPH_GID_X());
  enzo::rebin_dev::big_batched_scatter_spmd_body(gtid, total_warps, sh32, d_bd, d_wgrid, p_src_all,
                                                 p_dst_all, d_rhist);
}

__launch_bounds__(256, 4)
ENZO_GRAPH_GLOBAL void enzo_rebin_big_unpack(
    std::int32_t total_warps, ENZO_GRAPH_CPTR(enzo::rebin_dev::BigSortGridDescPOD) d_bd,
    ENZO_GRAPH_CPTR(int) d_wgrid, ENZO_GRAPH_CPTR(std::uint64_t) d_pa_all,
    ENZO_GRAPH_CPTR(std::uint64_t) d_pb_all, ENZO_GRAPH_PTR(int) d_stage_a) {
  const int blk = static_cast<int>(ENZO_GRAPH_BID_X());
  const int tid = static_cast<int>(ENZO_GRAPH_LID_X());
  enzo::rebin_dev::big_batched_unpack_team_body(blk, tid, total_warps, d_bd, d_wgrid, d_pa_all,
                                                d_pb_all, d_stage_a);
}

// ---------------------------------------------------------------------------
// Host-Free Full-Physics Leaf Burst indirect scalar wrappers (read live a(t)/dt
// directly from HfLeafLiveState so zero H2D updates are needed between substeps)
// ---------------------------------------------------------------------------

__launch_bounds__(256, 4)
ENZO_GRAPH_GLOBAL void enzo_cfl_mesh_min_ind(
    ENZO_GRAPH_CPTR(enzo::cfl::CflGridDesc) d_descs, ENZO_GRAPH_CPTR(std::int32_t) d_toffs,
    ENZO_GRAPH_PTR(enzo::graph::HfLeafLiveState) d_st, std::int32_t n_descs,
    std::int32_t total_tiles, enzo::cfl::CflScalarParams sp) {
  __shared__ enzo::Real smem[256];
  sp.afloat = d_st->a_cur;
  enzo::Real best = sp.huge_v;
  const std::int32_t lid = static_cast<std::int32_t>(ENZO_GRAPH_LID_X());
  const std::int32_t stride = static_cast<std::int32_t>(ENZO_GRAPH_GDIM_X());
  for (std::int32_t tile_id = static_cast<std::int32_t>(ENZO_GRAPH_BID_X());
       tile_id < total_tiles; tile_id += stride) {
    const std::int32_t d = enzo::sbc::graph_detail::find_sub_idx(d_toffs, n_descs, tile_id);
    const std::int32_t lin = (tile_id - d_toffs[d]) * 256 + lid;
    const enzo::Real v = enzo::cfl::eval_cfl_grid_item(d_descs[d], lin, sp);
    if (v < best) {
      best = v;
    }
  }
  const enzo::Real blk_min = enzo::cfl::graph_detail::block_reduce_min_256(best, smem);
  if (lid == 0 && blk_min < sp.huge_v) {
    enzo::cfl::graph_detail::atomic_min_positive_real(&d_st->dt_min_scratch, blk_min);
  }
}

__launch_bounds__(256, 4)
ENZO_GRAPH_GLOBAL void enzo_cfl_part_uniform_min_ind(
    ENZO_GRAPH_CPTR(enzo::Real) vx, ENZO_GRAPH_CPTR(enzo::Real) vy,
    ENZO_GRAPH_CPTR(enzo::Real) vz, ENZO_GRAPH_CPTR(int) ptype,
    ENZO_GRAPH_PTR(enzo::graph::HfLeafLiveState) d_st, std::int32_t lvl_begin, std::int32_t n_lvl,
    std::int32_t ndim, std::int32_t deleted_type) {
  __shared__ enzo::Real smem[256];
  const enzo::Real huge_v = d_st->huge_val;
  const enzo::Real tiny_v = d_st->tiny_val;
  const enzo::Real a_c = d_st->a_cur;
  const enzo::Real dc0 = d_st->dx_part[0] * a_c;
  const enzo::Real dc1 = d_st->dx_part[1] * a_c;
  const enzo::Real dc2 = d_st->dx_part[2] * a_c;
  enzo::Real best = huge_v;
  const std::int32_t stride =
      static_cast<std::int32_t>(ENZO_GRAPH_GDIM_X() * ENZO_GRAPH_BDIM_X());
  for (std::int32_t i = static_cast<std::int32_t>(ENZO_GRAPH_GID_X()); i < n_lvl; i += stride) {
    const std::int32_t p = lvl_begin + i;
    if (ptype[p] == deleted_type) {
      continue;
    }
    const enzo::Real vy_v = (ndim > 1 && vy != nullptr) ? vy[p] : enzo::Real(0.0);
    const enzo::Real vz_v = (ndim > 2 && vz != nullptr) ? vz[p] : enzo::Real(0.0);
    const enzo::Real v =
        enzo::cfl::eval_particle_cfl_dt(vx[p], vy_v, vz_v, ndim, dc0, dc1, dc2, tiny_v);
    if (v < best) {
      best = v;
    }
  }
  const enzo::Real blk_min = enzo::cfl::graph_detail::block_reduce_min_256(best, smem);
  if (ENZO_GRAPH_LID_X() == 0 && blk_min < huge_v) {
    enzo::cfl::graph_detail::atomic_min_positive_real(&d_st->dt_min_scratch,
                                                      blk_min * d_st->part_cfl_safety);
  }
}

__launch_bounds__(256, 4)
ENZO_GRAPH_GLOBAL void enzo_grav_pot_grad_ind(
    ENZO_GRAPH_CPTR(enzo::accel::GravPotAccelGridDesc) d_pg,
    ENZO_GRAPH_CPTR(std::int32_t) d_pt, ENZO_GRAPH_CPTR(enzo::graph::HfLeafLiveState) d_st,
    std::int32_t n_pg, std::int32_t pt_tiles) {
  const std::int32_t tile_id = static_cast<std::int32_t>(ENZO_GRAPH_BID_X());
  if (tile_id >= pt_tiles) {
    return;
  }
  const std::int32_t gidx = enzo::sbc::graph_detail::find_sub_idx(d_pt, n_pg, tile_id);
  const std::int32_t idx =
      (tile_id - d_pt[gidx]) * 256 + static_cast<std::int32_t>(ENZO_GRAPH_LID_X());
  enzo::accel::grav_pot_grad_item(d_pg, gidx, idx, d_st->a_half);
}

__launch_bounds__(256, 4)
ENZO_GRAPH_GLOBAL void enzo_part_adv_uniform_ind(
    ENZO_GRAPH_PTR(enzo::Coord) px, ENZO_GRAPH_PTR(enzo::Coord) py, ENZO_GRAPH_PTR(enzo::Coord) pz,
    ENZO_GRAPH_PTR(enzo::Real) vx, ENZO_GRAPH_PTR(enzo::Real) vy, ENZO_GRAPH_PTR(enzo::Real) vz,
    ENZO_GRAPH_CPTR(enzo::Real) ax, ENZO_GRAPH_CPTR(enzo::Real) ay, ENZO_GRAPH_CPTR(enzo::Real) az,
    ENZO_GRAPH_CPTR(int) ptype, ENZO_GRAPH_CPTR(enzo::graph::HfLeafLiveState) d_st,
    std::int32_t lvl_begin, std::int32_t n_lvl, std::int32_t ndim, std::int32_t deleted_type,
    std::int32_t has_acc, std::int32_t comov) {
  const std::int32_t i = static_cast<std::int32_t>(ENZO_GRAPH_GID_X());
  if (i >= n_lvl) {
    return;
  }
  const int p = static_cast<int>(lvl_begin + i);
  if (ptype[p] == deleted_type) {
    return;
  }
  enzo::part_dev::advance_particle_kdk_nd(px, py, pz, vx, vy, vz, ax, ay, az, p, ndim,
                                          has_acc != 0, comov != 0, d_st->part_half_dt,
                                          d_st->part_pos_coef, d_st->part_c1, d_st->part_c2);
}

__launch_bounds__(256, 4)
ENZO_GRAPH_GLOBAL void enzo_star_filter_batch_ind(
    ENZO_GRAPH_CPTR(enzo::part_dev::StarFilterTilePOD) d_tiles, std::int32_t ntiles,
    ENZO_GRAPH_CPTR(enzo::part_dev::StarCandidateBatchGridPOD) d_grids,
    ENZO_GRAPH_CPTR(enzo::part_dev::SubgridBoxPOD) d_subs, ENZO_GRAPH_PTR(std::uint8_t) d_flags,
    ENZO_GRAPH_CPTR(enzo::graph::HfLeafLiveState) d_st) {
  const std::int32_t tile_id = static_cast<std::int32_t>(ENZO_GRAPH_BID_X());
  if (tile_id >= ntiles) {
    return;
  }
  const enzo::part_dev::StarFilterTilePOD t = d_tiles[tile_id];
  const std::int32_t c =
      static_cast<std::int32_t>(t.elem_start) + static_cast<std::int32_t>(ENZO_GRAPH_LID_X());
  enzo::part_dev::sf_eval_batch_filter_cell(d_grids, d_subs, d_flags, t.item_idx, c,
                                            d_st->star_rho_thresh, d_st->star_check_div);
}

// ---------------------------------------------------------------------------
// Topology-independent SharedHfGraph indirect wrappers reading live pointers
// and tile counts from fixed-address `HfStepBind` (zero cuGraphInstantiate
// rebuilds across RebuildHierarchy epochs and across AMR levels L7..L12).
// ---------------------------------------------------------------------------

__launch_bounds__(256, 4)
ENZO_GRAPH_GLOBAL void enzo_cfl_mesh_hf(ENZO_GRAPH_CPTR(enzo::graph::HfStepBind) b) {
  if (b->d_live->fixed_dt_mode != 0 || b->cfl_total_tiles <= 0 || b->cfl_descs == nullptr) {
    return;
  }
  __shared__ enzo::Real smem[256];
  enzo::cfl::CflScalarParams sp = b->cfl_sp;
  sp.afloat = b->d_live->a_cur;
  enzo::Real best = sp.huge_v;
  const std::int32_t lid = static_cast<std::int32_t>(ENZO_GRAPH_LID_X());
  const std::int32_t gdim = static_cast<std::int32_t>(ENZO_GRAPH_GDIM_X());
  for (std::int32_t tile_id = static_cast<std::int32_t>(ENZO_GRAPH_BID_X());
       tile_id < b->cfl_total_tiles; tile_id += gdim) {
    const std::int32_t d =
        enzo::sbc::graph_detail::find_sub_idx(b->cfl_toffs, b->cfl_n_descs, tile_id);
    const std::int32_t lin = (tile_id - b->cfl_toffs[d]) * 256 + lid;
    const enzo::Real v = enzo::cfl::eval_cfl_grid_item(b->cfl_descs[d], lin, sp);
    if (v < best) {
      best = v;
    }
  }
  const enzo::Real blk_min = enzo::cfl::graph_detail::block_reduce_min_256(best, smem);
  if (lid == 0 && blk_min < sp.huge_v) {
    enzo::cfl::graph_detail::atomic_min_positive_real(&b->d_live->dt_min_scratch, blk_min);
  }
}

__launch_bounds__(256, 4)
ENZO_GRAPH_GLOBAL void enzo_cfl_part_hf(ENZO_GRAPH_CPTR(enzo::graph::HfStepBind) b) {
  if (b->d_live->fixed_dt_mode != 0 || b->part_lvl_cnt <= 0 || b->p_vel[0] == nullptr ||
      b->p_type == nullptr) {
    return;
  }
  __shared__ enzo::Real smem[256];
  const enzo::graph::HfLeafLiveState *st = b->d_live;
  const enzo::Real huge_v = st->huge_val;
  const enzo::Real tiny_v = st->tiny_val;
  const enzo::Real a_c = st->a_cur;
  const enzo::Real dc0 = st->dx_part[0] * a_c;
  const enzo::Real dc1 = st->dx_part[1] * a_c;
  const enzo::Real dc2 = st->dx_part[2] * a_c;
  enzo::Real best = huge_v;
  const std::int32_t stride =
      static_cast<std::int32_t>(ENZO_GRAPH_GDIM_X() * ENZO_GRAPH_BDIM_X());
  for (std::int32_t i = static_cast<std::int32_t>(ENZO_GRAPH_GID_X()); i < b->part_lvl_cnt;
       i += stride) {
    const std::int32_t p = b->part_lvl_beg + i;
    if (b->p_type[p] == b->part_deleted_type) {
      continue;
    }
    const enzo::Real v = enzo::cfl::eval_particle_cfl_dt(b->p_vel[0][p], b->p_vel[1][p],
                                                         b->p_vel[2][p], 3, dc0, dc1, dc2, tiny_v);
    if (v < best) {
      best = v;
    }
  }
  const enzo::Real blk_min = enzo::cfl::graph_detail::block_reduce_min_256(best, smem);
  if (ENZO_GRAPH_LID_X() == 0 && blk_min < huge_v) {
    enzo::cfl::graph_detail::atomic_min_positive_real(&b->d_live->dt_min_scratch,
                                                      blk_min * st->part_cfl_safety);
  }
}

__launch_bounds__(256, 4)
ENZO_GRAPH_GLOBAL void enzo_pdf_zero_gmfp_hf(ENZO_GRAPH_CPTR(enzo::graph::HfStepBind) b) {
  if (b->dep_zero_tiles <= 0 || b->dep_zd == nullptr) {
    return;
  }
  const std::int32_t lid = static_cast<std::int32_t>(ENZO_GRAPH_LID_X());
  const std::int32_t gdim = static_cast<std::int32_t>(ENZO_GRAPH_GDIM_X());
  for (std::int32_t tile_id = static_cast<std::int32_t>(ENZO_GRAPH_BID_X());
       tile_id < b->dep_zero_tiles; tile_id += gdim) {
    const std::int32_t di =
        enzo::sbc::graph_detail::find_sub_idx(b->dep_ztoffs, b->dep_n_zero, tile_id);
    const std::int32_t idx = (tile_id - b->dep_ztoffs[di]) * 256 + lid;
    const enzo::part_dev::ZeroGmfpDescPOD zd = b->dep_zd[di];
    if (idx < zd.n_elems) {
      zd.ptr[idx] = enzo::Real(0.0);
    }
  }
}

__launch_bounds__(256, 4)
ENZO_GRAPH_GLOBAL void enzo_pdf_dep_part_hf(ENZO_GRAPH_CPTR(enzo::graph::HfStepBind) b) {
  if (b->dep_n_particles <= 0 || b->dep_sd == nullptr || b->dep_num_src_grids <= 0) {
    return;
  }
  const std::int32_t stride =
      static_cast<std::int32_t>(ENZO_GRAPH_GDIM_X() * ENZO_GRAPH_BDIM_X());
  for (std::int32_t i = static_cast<std::int32_t>(ENZO_GRAPH_GID_X()); i < b->dep_n_particles;
       i += stride) {
    const int p = static_cast<int>(b->dep_p_begin + i);
    if (b->p_type[p] == b->part_deleted_type) {
      continue;
    }
    const int rel = b->p_gidx[p] - b->dep_g_first;
    if (rel < 0 || rel >= b->dep_num_src_grids) {
      continue;
    }
    const enzo::part_dev::DepSourceGridDescPOD sd = b->dep_sd[rel];
    if (sd.d_field == nullptr) {
      continue;
    }
    enzo::cic::deposit_particle_nd<true>(b->p_pos[0][p], b->p_pos[1][p], b->p_pos[2][p],
                                         b->p_vel[0][p], b->p_vel[1][p], b->p_vel[2][p],
                                         b->p_mass[p], sd.dp, sd.d_field);
  }
}

__launch_bounds__(256, 4)
ENZO_GRAPH_GLOBAL void enzo_pdf_pgm1_hf(ENZO_GRAPH_CPTR(enzo::graph::HfStepBind) b) {
  if (b->pgm1_tiles <= 0 || b->pgm1_descs == nullptr) {
    return;
  }
  const std::int32_t lid = static_cast<std::int32_t>(ENZO_GRAPH_LID_X());
  const std::int32_t gdim = static_cast<std::int32_t>(ENZO_GRAPH_GDIM_X());
  for (std::int32_t tile_id = static_cast<std::int32_t>(ENZO_GRAPH_BID_X());
       tile_id < b->pgm1_tiles; tile_id += gdim) {
    const std::int32_t d =
        enzo::sbc::graph_detail::find_sub_idx(b->pgm1_toffs, b->n_pgm1, tile_id);
    const std::int32_t idx = (tile_id - b->pgm1_toffs[d]) * 256 + lid;
    enzo::pdf::pgm1_item(b->pgm1_descs, d, idx);
  }
}

__launch_bounds__(256, 4)
ENZO_GRAPH_GLOBAL void enzo_pdf_bary_dep_hf(ENZO_GRAPH_CPTR(enzo::graph::HfStepBind) b) {
  if (b->bary_tiles <= 0 || b->bary_bd == nullptr) {
    return;
  }
  const std::int32_t lid = static_cast<std::int32_t>(ENZO_GRAPH_LID_X());
  const std::int32_t gdim = static_cast<std::int32_t>(ENZO_GRAPH_GDIM_X());
  for (std::int32_t tile_id = static_cast<std::int32_t>(ENZO_GRAPH_BID_X());
       tile_id < b->bary_tiles; tile_id += gdim) {
    const std::int32_t d = enzo::sbc::graph_detail::find_sub_idx(b->bary_bt, b->n_bary, tile_id);
    const std::int32_t idx = (tile_id - b->bary_bt[d]) * 256 + lid;
    enzo::pdf::baryon_dep_item(b->bary_bd, b->bary_bx, d, idx);
  }
}

__launch_bounds__(256, 4)
ENZO_GRAPH_GLOBAL void enzo_pdf_ovl_add_hf(ENZO_GRAPH_CPTR(enzo::graph::HfStepBind) b) {
  if (b->ovl_tiles <= 0 || b->ovl_ov == nullptr) {
    return;
  }
  const std::int32_t lid = static_cast<std::int32_t>(ENZO_GRAPH_LID_X());
  const std::int32_t gdim = static_cast<std::int32_t>(ENZO_GRAPH_GDIM_X());
  for (std::int32_t tile_id = static_cast<std::int32_t>(ENZO_GRAPH_BID_X()); tile_id < b->ovl_tiles;
       tile_id += gdim) {
    const std::int32_t d = enzo::sbc::graph_detail::find_sub_idx(b->ovl_ot, b->n_ovl, tile_id);
    const std::int32_t idx = (tile_id - b->ovl_ot[d]) * 256 + lid;
    enzo::pdf::overlap_box_item<false>(b->ovl_ov, d, idx);
  }
}

__launch_bounds__(256, 4)
ENZO_GRAPH_GLOBAL void enzo_pdf_comov_sub_hf(ENZO_GRAPH_CPTR(enzo::graph::HfStepBind) b) {
  if (b->comov_sub_tiles <= 0 || b->comov_cm == nullptr) {
    return;
  }
  const std::int32_t lid = static_cast<std::int32_t>(ENZO_GRAPH_LID_X());
  const std::int32_t gdim = static_cast<std::int32_t>(ENZO_GRAPH_GDIM_X());
  for (std::int32_t tile_id = static_cast<std::int32_t>(ENZO_GRAPH_BID_X());
       tile_id < b->comov_sub_tiles; tile_id += gdim) {
    const std::int32_t d =
        enzo::sbc::graph_detail::find_sub_idx(b->comov_ct, b->n_comov_sub, tile_id);
    const std::int32_t idx = (tile_id - b->comov_ct[d]) * 256 + lid;
    enzo::pdf::comov_sub_item(b->comov_cm, d, idx, b->pdf_avg_dens);
  }
}

__launch_bounds__(256, 4)
ENZO_GRAPH_GLOBAL void enzo_pdf_pot_prolong_hf(ENZO_GRAPH_CPTR(enzo::graph::HfStepBind) b) {
  if (b->pgm2b_tiles <= 0 || b->pgm2b_descs == nullptr) {
    return;
  }
  const std::int32_t lid = static_cast<std::int32_t>(ENZO_GRAPH_LID_X());
  const std::int32_t gdim = static_cast<std::int32_t>(ENZO_GRAPH_GDIM_X());
  for (std::int32_t tile_id = static_cast<std::int32_t>(ENZO_GRAPH_BID_X());
       tile_id < b->pgm2b_tiles; tile_id += gdim) {
    const std::int32_t d =
        enzo::sbc::graph_detail::find_sub_idx(b->pgm2b_toffs, b->n_pgm2b, tile_id);
    const std::int32_t idx = (tile_id - b->pgm2b_toffs[d]) * 256 + lid;
    enzo::pdf::pot_prolong_item(b->pgm2b_descs, d, idx);
  }
}

__launch_bounds__(256, 4)
ENZO_GRAPH_GLOBAL void enzo_pdf_comf_copy_hf(ENZO_GRAPH_CPTR(enzo::graph::HfStepBind) b) {
  if (b->comf_tiles <= 0 || b->comf_boxes == nullptr) {
    return;
  }
  const std::int32_t lid = static_cast<std::int32_t>(ENZO_GRAPH_LID_X());
  const std::int32_t gdim = static_cast<std::int32_t>(ENZO_GRAPH_GDIM_X());
  for (std::int32_t tile_id = static_cast<std::int32_t>(ENZO_GRAPH_BID_X());
       tile_id < b->comf_tiles; tile_id += gdim) {
    const std::int32_t d =
        enzo::sbc::graph_detail::find_sub_idx(b->comf_toffs, b->n_comf, tile_id);
    const std::int32_t idx = (tile_id - b->comf_toffs[d]) * 256 + lid;
    enzo::pdf::overlap_box_item<true>(b->comf_boxes, d, idx);
  }
}

__launch_bounds__(256, 4)
ENZO_GRAPH_GLOBAL void enzo_grav_pot_grad_hf(ENZO_GRAPH_CPTR(enzo::graph::HfStepBind) b) {
  if (b->grav_pt_tiles <= 0 || b->grav_pg == nullptr) {
    return;
  }
  const enzo::Real a_half = b->d_live->a_half;
  const std::int32_t lid = static_cast<std::int32_t>(ENZO_GRAPH_LID_X());
  const std::int32_t gdim = static_cast<std::int32_t>(ENZO_GRAPH_GDIM_X());
  for (std::int32_t tile_id = static_cast<std::int32_t>(ENZO_GRAPH_BID_X());
       tile_id < b->grav_pt_tiles; tile_id += gdim) {
    const std::int32_t gidx =
        enzo::sbc::graph_detail::find_sub_idx(b->grav_pt, b->n_grav_pg, tile_id);
    const std::int32_t idx = (tile_id - b->grav_pt[gidx]) * 256 + lid;
    enzo::accel::grav_pot_grad_item(b->grav_pg, gidx, idx, a_half);
  }
}

__launch_bounds__(256, 4)
ENZO_GRAPH_GLOBAL void enzo_part_acc_gather_hf(ENZO_GRAPH_CPTR(enzo::graph::HfStepBind) b) {
  if (b->part_lvl_cnt <= 0 || b->acc_gather == nullptr || b->part_num_lvl_grids <= 0) {
    return;
  }
  const std::int32_t stride =
      static_cast<std::int32_t>(ENZO_GRAPH_GDIM_X() * ENZO_GRAPH_BDIM_X());
  for (std::int32_t i = static_cast<std::int32_t>(ENZO_GRAPH_GID_X()); i < b->part_lvl_cnt;
       i += stride) {
    const int p = static_cast<int>(b->part_lvl_beg + i);
    if (b->p_type[p] == b->part_deleted_type) {
      continue;
    }
    const int rel = b->p_gidx[p] - b->part_g_first;
    if (rel < 0 || rel >= b->part_num_lvl_grids) {
      continue;
    }
    const enzo::part_dev::AccGatherGridDescPOD gd = b->acc_gather[rel];
    if (!gd.valid) {
      continue;
    }
    enzo::part_dev::gather_cic_nd_vec(b->p_pos[0][p], b->p_pos[1][p], b->p_pos[2][p],
                                      b->p_vel[0][p], b->p_vel[1][p], b->p_vel[2][p], gd,
                                      b->p_acc[0], b->p_acc[1], b->p_acc[2], p);
  }
}

__launch_bounds__(256, 4)
ENZO_GRAPH_GLOBAL void enzo_grav_rad_pres_hf(ENZO_GRAPH_CPTR(enzo::graph::HfStepBind) b) {
  if (b->grav_rt_tiles <= 0 || b->grav_rg == nullptr) {
    return;
  }
  const std::int32_t lid = static_cast<std::int32_t>(ENZO_GRAPH_LID_X());
  const std::int32_t gdim = static_cast<std::int32_t>(ENZO_GRAPH_GDIM_X());
  for (std::int32_t tile_id = static_cast<std::int32_t>(ENZO_GRAPH_BID_X());
       tile_id < b->grav_rt_tiles; tile_id += gdim) {
    const std::int32_t gidx =
        enzo::sbc::graph_detail::find_sub_idx(b->grav_rt, b->n_grav_rg, tile_id);
    const std::int32_t idx = (tile_id - b->grav_rt[gidx]) * 256 + lid;
    enzo::accel::grav_rad_pres_item(b->grav_rg, gidx, idx);
  }
}

__launch_bounds__(128, 8)
ENZO_GRAPH_GLOBAL void enzo_sbc_prolong_hf(ENZO_GRAPH_CPTR(enzo::graph::HfStepBind) b,
                                           std::int32_t is_sab) {
  const std::int32_t ntiles_f = (is_sab != 0) ? b->sab_ntiles_f : b->sbc_ntiles_f;
  const auto *d_subs = (is_sab != 0) ? b->sab_subs : b->sbc_subs;
  if (ntiles_f <= 0 || d_subs == nullptr) {
    return;
  }
  const auto *d_metas = (is_sab != 0) ? b->sab_metas : b->sbc_metas;
  const auto *d_toffs_f = (is_sab != 0) ? b->sab_toffs_f : b->sbc_toffs_f;
  auto *d_err = (is_sab != 0) ? b->sab_err : b->sbc_err;
  const auto *d_ov = (is_sab != 0) ? b->sab_ov_coefs : b->sbc_ov_coefs;
  const std::int32_t nb = (is_sab != 0) ? b->sab_count : b->sbc_count;
  const enzo::Real ov_c1 = d_ov[0];
  const enzo::Real ov_c2 = d_ov[1];
  const std::int32_t lid = static_cast<std::int32_t>(ENZO_GRAPH_LID_X());
  const std::int32_t gdim = static_cast<std::int32_t>(ENZO_GRAPH_GDIM_X());
  for (std::int32_t tile_id = static_cast<std::int32_t>(ENZO_GRAPH_BID_X()); tile_id < ntiles_f;
       tile_id += gdim) {
    const std::int32_t sub_idx = enzo::sbc::graph_detail::find_sub_idx(d_toffs_f, nb, tile_id);
    const std::int32_t lin = (tile_id - d_toffs_f[sub_idx]) * 128 + lid;
    enzo::sbc::prolong_r2_soa_field_shell_item<false, false>(
        d_subs, d_metas, d_err, b->sbc_tiny, b->sbc_eps, sub_idx, lin, true, ov_c1, ov_c2);
  }
}

__launch_bounds__(256, 4)
ENZO_GRAPH_GLOBAL void enzo_sbc_restore_de_hf(ENZO_GRAPH_CPTR(enzo::graph::HfStepBind) b) {
  if (b->sbc_ntiles_de <= 0 || b->sbc_subs == nullptr || b->sbc_toffs == nullptr) {
    return;
  }
  const std::int32_t lid = static_cast<std::int32_t>(ENZO_GRAPH_LID_X());
  const std::int32_t gdim = static_cast<std::int32_t>(ENZO_GRAPH_GDIM_X());
  for (std::int32_t tile_id = static_cast<std::int32_t>(ENZO_GRAPH_BID_X());
       tile_id < b->sbc_ntiles_de; tile_id += gdim) {
    const std::int32_t sub_idx =
        enzo::sbc::graph_detail::find_sub_idx(b->sbc_toffs, b->sbc_count, tile_id);
    const std::int32_t sh = (tile_id - b->sbc_toffs[sub_idx]) * 256 + lid;
    enzo::sbc::sbc_restore_de_shell_item(b->sbc_subs, sub_idx, sh);
  }
}

__launch_bounds__(256, 4)
ENZO_GRAPH_GLOBAL void enzo_sbc_sib_hf(ENZO_GRAPH_CPTR(enzo::graph::HfStepBind) b,
                                       std::int32_t is_sab) {
  const std::int32_t total_tiles = (is_sab != 0) ? b->sab_sib_tiles : b->sbc_sib_tiles;
  const auto *d_blocks = (is_sab != 0) ? b->sab_sib_blocks : b->sbc_sib_blocks;
  if (total_tiles <= 0 || d_blocks == nullptr) {
    return;
  }
  const auto *d_toffs = (is_sab != 0) ? b->sab_sib_toffs : b->sbc_sib_toffs;
  const std::int32_t nblk = (is_sab != 0) ? b->sab_sib_nblk : b->sbc_sib_nblk;
  const std::int32_t lid = static_cast<std::int32_t>(ENZO_GRAPH_LID_X());
  const std::int32_t gdim = static_cast<std::int32_t>(ENZO_GRAPH_GDIM_X());
  for (std::int32_t tile_id = static_cast<std::int32_t>(ENZO_GRAPH_BID_X()); tile_id < total_tiles;
       tile_id += gdim) {
    const std::int32_t bi = enzo::sbc::graph_detail::find_sub_idx(d_toffs, nblk, tile_id);
    const std::int32_t elem = (tile_id - d_toffs[bi]) * 256 + lid;
    enzo::amr::sib_halo_d2d_item(d_blocks, bi, elem);
  }
}

__launch_bounds__(256, 4)
ENZO_GRAPH_GLOBAL void enzo_zero_slabs_hf(ENZO_GRAPH_CPTR(enzo::graph::HfStepBind) b) {
  if (b->sf_zero_total == 0 || b->sf_zero_descs == nullptr) {
    return;
  }
  const std::size_t stride =
      static_cast<std::size_t>(ENZO_GRAPH_GDIM_X()) * static_cast<std::size_t>(ENZO_GRAPH_BDIM_X());
  for (std::size_t w = static_cast<std::size_t>(ENZO_GRAPH_GID_X()); w < b->sf_zero_total;
       w += stride) {
    enzo::pdf::zero_slabs_batch_item(b->sf_zero_descs, b->sf_zero_offs, b->sf_zero_nslabs, w);
  }
}

__launch_bounds__(256, 4)
ENZO_GRAPH_GLOBAL void enzo_part_adv_hf(ENZO_GRAPH_CPTR(enzo::graph::HfStepBind) b) {
  if (b->part_lvl_cnt <= 0 || b->p_pos[0] == nullptr) {
    return;
  }
  const enzo::graph::HfLeafLiveState *st = b->d_live;
  const bool has_acc = (b->part_has_acc != 0);
  const bool comov = (b->part_comov != 0);
  const std::int32_t stride =
      static_cast<std::int32_t>(ENZO_GRAPH_GDIM_X() * ENZO_GRAPH_BDIM_X());
  for (std::int32_t i = static_cast<std::int32_t>(ENZO_GRAPH_GID_X()); i < b->part_lvl_cnt;
       i += stride) {
    const int p = static_cast<int>(b->part_lvl_beg + i);
    if (b->p_type[p] == b->part_deleted_type) {
      continue;
    }
    enzo::part_dev::advance_particle_kdk_nd(b->p_pos[0], b->p_pos[1], b->p_pos[2], b->p_vel[0],
                                            b->p_vel[1], b->p_vel[2], b->p_acc[0], b->p_acc[1],
                                            b->p_acc[2], p, 3, has_acc, comov, st->part_half_dt,
                                            st->part_pos_coef, st->part_c1, st->part_c2);
  }
}

__launch_bounds__(256, 4)
ENZO_GRAPH_GLOBAL void enzo_star_filter_hf(ENZO_GRAPH_CPTR(enzo::graph::HfStepBind) b) {
  if (b->sf_ntiles <= 0 || b->sf_tiles == nullptr) {
    return;
  }
  const enzo::graph::HfLeafLiveState *st = b->d_live;
  const std::int32_t lid = static_cast<std::int32_t>(ENZO_GRAPH_LID_X());
  const std::int32_t gdim = static_cast<std::int32_t>(ENZO_GRAPH_GDIM_X());
  for (std::int32_t tile_id = static_cast<std::int32_t>(ENZO_GRAPH_BID_X()); tile_id < b->sf_ntiles;
       tile_id += gdim) {
    const enzo::part_dev::StarFilterTilePOD t = b->sf_tiles[tile_id];
    const std::int32_t c = static_cast<std::int32_t>(t.elem_start) + lid;
    enzo::part_dev::sf_eval_batch_filter_cell(b->sf_grids, b->sf_subs, b->sf_flags, t.item_idx, c,
                                              st->star_rho_thresh, st->star_check_div);
  }
}

__launch_bounds__(256, 4)
ENZO_GRAPH_GLOBAL void enzo_comoving_h2_hf(ENZO_GRAPH_CPTR(enzo::graph::HfStepBind) b) {
  if (b->comov_tiles <= 0 || b->comov_descs == nullptr) {
    return;
  }
  const std::int32_t lid = static_cast<std::int32_t>(ENZO_GRAPH_LID_X());
  const std::int32_t gdim = static_cast<std::int32_t>(ENZO_GRAPH_GDIM_X());
  for (std::int32_t tile_id = static_cast<std::int32_t>(ENZO_GRAPH_BID_X());
       tile_id < b->comov_tiles; tile_id += gdim) {
    const std::int32_t seg =
        enzo::sbc::graph_detail::find_sub_idx(b->comov_toffs, b->n_comov_descs, tile_id);
    const std::int32_t local = (tile_id - b->comov_toffs[seg]) * 256 + lid;
    const enzo::pdf::ComovingGridDesc &gd = b->comov_descs[seg];
    if (local < gd.ncells) {
      enzo::pdf::apply_comoving_ideal_de_cell<true>(gd, static_cast<std::size_t>(local),
                                                    b->comov_gamma, b->comov_tiny, b->comov_msup,
                                                    b->comov_temp_units, b->comov_gterm);
    }
  }
}

__launch_bounds__(256, 4)
ENZO_GRAPH_GLOBAL void enzo_comoving_h2_hf_step(ENZO_GRAPH_CPTR(enzo::graph::HfStepBind) b) {
  if (b->d_live == nullptr || b->d_live->comov_done_in_step == 0 || b->comov_tiles <= 0 ||
      b->comov_descs == nullptr) {
    return;
  }
  const std::int32_t lid = static_cast<std::int32_t>(ENZO_GRAPH_LID_X());
  const std::int32_t gdim = static_cast<std::int32_t>(ENZO_GRAPH_GDIM_X());
  for (std::int32_t tile_id = static_cast<std::int32_t>(ENZO_GRAPH_BID_X());
       tile_id < b->comov_tiles; tile_id += gdim) {
    const std::int32_t seg =
        enzo::sbc::graph_detail::find_sub_idx(b->comov_toffs, b->n_comov_descs, tile_id);
    const std::int32_t local = (tile_id - b->comov_toffs[seg]) * 256 + lid;
    const enzo::pdf::ComovingGridDesc &gd = b->comov_descs[seg];
    if (local < gd.ncells) {
      enzo::pdf::apply_comoving_ideal_de_cell<true>(gd, static_cast<std::size_t>(local),
                                                    b->comov_gamma, b->comov_tiny, b->comov_msup,
                                                    b->comov_temp_units, b->comov_gterm);
    }
  }
}

__launch_bounds__(256, 4)
ENZO_GRAPH_GLOBAL void enzo_flux_add_hf(ENZO_GRAPH_CPTR(enzo::graph::HfStepBind) b,
                                        std::int32_t is_ufg_phase) {
  if (b->flux_add_tiles <= 0 || b->flux_add_descs == nullptr ||
      b->flux_add_in_ufg != is_ufg_phase) {
    return;
  }
  const std::int32_t lid = static_cast<std::int32_t>(ENZO_GRAPH_LID_X());
  const std::int32_t gdim = static_cast<std::int32_t>(ENZO_GRAPH_GDIM_X());
  for (std::int32_t tile_id = static_cast<std::int32_t>(ENZO_GRAPH_BID_X());
       tile_id < b->flux_add_tiles; tile_id += gdim) {
    const std::int32_t seg =
        enzo::sbc::graph_detail::find_sub_idx(b->flux_add_toffs, b->n_flux_add, tile_id);
    const std::int32_t local = (tile_id - b->flux_add_toffs[seg]) * 256 + lid;
    enzo::pdf::flux_add_item(b->flux_add_descs, seg, local);
  }
}

__launch_bounds__(256, 4)
ENZO_GRAPH_GLOBAL void enzo_zero_bf_hf(ENZO_GRAPH_CPTR(enzo::graph::HfStepBind) b) {
  if (b->bf_zero_total == 0 || b->bf_zero_descs == nullptr) {
    return;
  }
  const std::size_t stride =
      static_cast<std::size_t>(ENZO_GRAPH_GDIM_X()) * static_cast<std::size_t>(ENZO_GRAPH_BDIM_X());
  for (std::size_t w = static_cast<std::size_t>(ENZO_GRAPH_GID_X()); w < b->bf_zero_total;
       w += stride) {
    enzo::pdf::zero_slabs_batch_item(b->bf_zero_descs, b->bf_zero_offs, b->bf_zero_nslabs, w);
  }
}

__launch_bounds__(64, 8)
ENZO_GRAPH_GLOBAL void enzo_ufg_bf_pass_hf(ENZO_GRAPH_CPTR(enzo::graph::HfStepBind) b) {
  if (b->ufg_bf_tiles <= 0 || b->ufg_meta == nullptr || b->ufg_bft == nullptr ||
      b->ufg_bfo == nullptr) {
    return;
  }
  const std::int32_t lid = static_cast<std::int32_t>(ENZO_GRAPH_LID_X());
  const std::int32_t gdim = static_cast<std::int32_t>(ENZO_GRAPH_GDIM_X());
  for (std::int32_t tile_id = static_cast<std::int32_t>(ENZO_GRAPH_BID_X());
       tile_id < b->ufg_bf_tiles; tile_id += gdim) {
    const std::int32_t ti =
        enzo::sbc::graph_detail::find_sub_idx(b->ufg_bfo, b->ufg_n_bf, tile_id);
    const std::int32_t fpos = (tile_id - b->ufg_bfo[ti]) * 64 + lid;
    enzo::ufg::ufg_bf_pass_item(b->ufg_meta, b->ufg_bft, ti, fpos);
  }
}

__launch_bounds__(64, 8)
ENZO_GRAPH_GLOBAL void enzo_ufg_cell_wave_hf(ENZO_GRAPH_CPTR(enzo::graph::HfStepBind) b,
                                             std::int32_t wave_idx) {
  if (wave_idx < 0 || wave_idx >= b->ufg_n_waves || b->ufg_meta == nullptr ||
      b->ufg_ct == nullptr || b->ufg_co == nullptr) {
    return;
  }
  const std::int32_t ntiles = b->ufg_wave_tiles[wave_idx];
  if (ntiles <= 0) {
    return;
  }
  const std::int32_t t_beg = b->ufg_wave_t_beg[wave_idx];
  const std::int32_t n_seg = b->ufg_wave_t_end[wave_idx] - t_beg;
  const enzo::ufg::UfgCellTask *d_ct_b = b->ufg_ct + t_beg;
  const std::int32_t *d_co_b = b->ufg_co + b->ufg_wave_off_beg[wave_idx];
  const std::int32_t lid = static_cast<std::int32_t>(ENZO_GRAPH_LID_X());
  const std::int32_t gdim = static_cast<std::int32_t>(ENZO_GRAPH_GDIM_X());
  for (std::int32_t tile_id = static_cast<std::int32_t>(ENZO_GRAPH_BID_X()); tile_id < ntiles;
       tile_id += gdim) {
    const std::int32_t ti = enzo::sbc::graph_detail::find_sub_idx(d_co_b, n_seg, tile_id);
    const std::int32_t fpos = (tile_id - d_co_b[ti]) * 64 + lid;
    enzo::ufg::ufg_cell_wave_item(b->ufg_meta, d_ct_b, ti, fpos, b->ufg_sp);
  }
}

__launch_bounds__(256, 4)
ENZO_GRAPH_GLOBAL void enzo_ufg_proj_restrict_hf(ENZO_GRAPH_CPTR(enzo::graph::HfStepBind) b) {
  if (b->ufg_proj_nbf_tiles <= 0 || b->ufg_proj_pairs == nullptr) {
    return;
  }
  const std::int32_t lid = static_cast<std::int32_t>(ENZO_GRAPH_LID_X());
  const std::int32_t gdim = static_cast<std::int32_t>(ENZO_GRAPH_GDIM_X());
  for (std::int32_t tile_id = static_cast<std::int32_t>(ENZO_GRAPH_BID_X());
       tile_id < b->ufg_proj_nbf_tiles; tile_id += gdim) {
    const std::int32_t p =
        enzo::sbc::graph_detail::find_sub_idx(b->ufg_proj_nbf_offs, b->ufg_proj_nb, tile_id);
    const std::int32_t idx = (tile_id - b->ufg_proj_nbf_offs[p]) * 256 + lid;
    enzo::ufg::ufg_proj_restrict_item(b->ufg_proj_pairs, b->ufg_proj_metas, p, idx);
  }
}

__launch_bounds__(256, 4)
ENZO_GRAPH_GLOBAL void enzo_ufg_proj_post_hf(ENZO_GRAPH_CPTR(enzo::graph::HfStepBind) b) {
  if (b->ufg_proj_cell_tiles <= 0 || b->ufg_proj_pairs == nullptr) {
    return;
  }
  const std::int32_t lid = static_cast<std::int32_t>(ENZO_GRAPH_LID_X());
  const std::int32_t gdim = static_cast<std::int32_t>(ENZO_GRAPH_GDIM_X());
  for (std::int32_t tile_id = static_cast<std::int32_t>(ENZO_GRAPH_BID_X());
       tile_id < b->ufg_proj_cell_tiles; tile_id += gdim) {
    const std::int32_t p =
        enzo::sbc::graph_detail::find_sub_idx(b->ufg_proj_cell_offs, b->ufg_proj_nb, tile_id);
    const std::int32_t rem = (tile_id - b->ufg_proj_cell_offs[p]) * 256 + lid;
    enzo::ufg::ufg_proj_post_item(b->ufg_proj_pairs, b->ufg_proj_metas, p, rem);
  }
}
#endif

#endif  // ENZO_GRAPH_KERNELS_SBC_IMPL_H_
