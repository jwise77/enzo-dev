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
#include "graph/EnzoGraphKernelCompat.h"
#include "graph/PdfDeviceKernels.h"
#include "graph/SbcDeviceKernels.h"
#include "graph/UfgDeviceKernels.h"

namespace enzo::sbc::graph_detail {

ENZO_HD inline std::int32_t find_sub_idx(const std::int32_t *d_toffs, std::int32_t nb,
                                         std::int32_t tile_id) noexcept {
  std::int32_t lo = 0;
  std::int32_t hi = nb;
  while (lo + 1 < hi) {
    const std::int32_t mid = lo + ((hi - lo) >> 1);
    if (d_toffs[mid] <= tile_id) {
      lo = mid;
    } else {
      hi = mid;
    }
  }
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

#endif  // ENZO_GRAPH_KERNELS_SBC_IMPL_H_
