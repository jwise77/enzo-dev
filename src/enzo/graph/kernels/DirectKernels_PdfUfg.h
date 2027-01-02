/***********************************************************************
/
/  DIRECT GPU KERNELS: PREPARE DENSITY FIELD, UFG, & COMOVING EXPANSION
/
/  PURPOSE:
/    Thin vendor-neutral GPU entry points for batched slab zeroing,
/    PrepareDensityField deposition/prolongation/overlap kernels,
/    UpdateFromFinerGrids restriction & flux-correction waves, D2D copy
/    batches, and comoving Hubble expansion updates.
/
************************************************************************/

#ifndef ENZO_GRAPH_KERNELS_DIRECT_KERNELS_PDF_UFG_H_
#define ENZO_GRAPH_KERNELS_DIRECT_KERNELS_PDF_UFG_H_

#include "graph/EnzoGraphKernelCompat.h"
#include "graph/GraphKernelUtils.h"
#include "graph/PdfDeviceKernels.h"
#include "graph/UfgDeviceKernels.h"

ENZO_GRAPH_LAUNCH_BOUNDS(256, 4)
ENZO_GRAPH_GLOBAL void enzo_zero_slabs_batch(ENZO_GRAPH_CPTR(enzo::pdf::ZeroSlabDesc) d_descs,
                                             ENZO_GRAPH_CPTR(std::size_t) d_offs,
                                             std::size_t n_slabs, std::size_t total_items) {
  const std::size_t stride =
      static_cast<std::size_t>(ENZO_GRAPH_GDIM_X()) * static_cast<std::size_t>(ENZO_GRAPH_BDIM_X());
  for (std::size_t w = static_cast<std::size_t>(ENZO_GRAPH_GID_X()); w < total_items; w += stride) {
    enzo::pdf::zero_slabs_batch_item(d_descs, d_offs, n_slabs, w);
  }
}

ENZO_GRAPH_LAUNCH_BOUNDS(256, 4)
ENZO_GRAPH_GLOBAL void enzo_pdf_pgm1(ENZO_GRAPH_CPTR(enzo::pdf::Pgm1Desc) d_descs,
                                     ENZO_GRAPH_CPTR(std::int32_t) d_toffs, std::int32_t n_descs,
                                     std::int32_t total_tiles) {
  enzo::graph_kern::dispatch_single_tile<256>(
      d_toffs, n_descs, total_tiles,
      [&](std::int32_t d, std::int32_t idx) noexcept { enzo::pdf::pgm1_item(d_descs, d, idx); });
}

ENZO_GRAPH_LAUNCH_BOUNDS(256, 4)
ENZO_GRAPH_GLOBAL void enzo_pdf_pot_prolong(ENZO_GRAPH_CPTR(enzo::pdf::PotProlongDesc) d_descs,
                                            ENZO_GRAPH_CPTR(std::int32_t) d_toffs,
                                            std::int32_t n_descs, std::int32_t total_tiles) {
  enzo::graph_kern::dispatch_single_tile<256>(d_toffs, n_descs, total_tiles,
                                              [&](std::int32_t d, std::int32_t idx) noexcept {
                                                enzo::pdf::pot_prolong_item(d_descs, d, idx);
                                              });
}

ENZO_GRAPH_LAUNCH_BOUNDS(256, 4)
ENZO_GRAPH_GLOBAL void enzo_pdf_overlap_copy(ENZO_GRAPH_CPTR(enzo::pdf::GravOverlapBoxDesc) d_ov,
                                             ENZO_GRAPH_CPTR(std::int32_t) d_ot,
                                             std::int32_t n_descs, std::int32_t total_tiles) {
  enzo::graph_kern::dispatch_single_tile<256>(d_ot, n_descs, total_tiles,
                                              [&](std::int32_t d, std::int32_t idx) noexcept {
                                                enzo::pdf::overlap_box_item<true>(d_ov, d, idx);
                                              });
}

ENZO_GRAPH_LAUNCH_BOUNDS(256, 4)
ENZO_GRAPH_GLOBAL void enzo_pdf_overlap_add(ENZO_GRAPH_CPTR(enzo::pdf::GravOverlapBoxDesc) d_ov,
                                            ENZO_GRAPH_CPTR(std::int32_t) d_ot,
                                            std::int32_t n_descs, std::int32_t total_tiles) {
  enzo::graph_kern::dispatch_single_tile<256>(d_ot, n_descs, total_tiles,
                                              [&](std::int32_t d, std::int32_t idx) noexcept {
                                                enzo::pdf::overlap_box_item<false>(d_ov, d, idx);
                                              });
}

ENZO_GRAPH_LAUNCH_BOUNDS(256, 4)
ENZO_GRAPH_GLOBAL void enzo_pdf_baryon_dep(ENZO_GRAPH_CPTR(enzo::pdf::BaryDepDesc) d_bd,
                                           ENZO_GRAPH_CPTR(std::int32_t) d_toffs,
                                           ENZO_GRAPH_CPTR(enzo::pdf::SubCoverBox) d_bx,
                                           std::int32_t n_descs, std::int32_t total_tiles) {
  enzo::graph_kern::dispatch_single_tile<256>(d_toffs, n_descs, total_tiles,
                                              [&](std::int32_t d, std::int32_t idx) noexcept {
                                                enzo::pdf::baryon_dep_item(d_bd, d_bx, d, idx);
                                              });
}

ENZO_GRAPH_LAUNCH_BOUNDS(256, 4)
ENZO_GRAPH_GLOBAL void enzo_pdf_comov_sub(ENZO_GRAPH_CPTR(enzo::pdf::ComovSubDesc) d_cm,
                                          ENZO_GRAPH_CPTR(std::int32_t) d_ct, std::int32_t n_descs,
                                          std::int32_t total_tiles, enzo::Real avg_dens) {
  enzo::graph_kern::dispatch_single_tile<256>(d_ct, n_descs, total_tiles,
                                              [&](std::int32_t d, std::int32_t idx) noexcept {
                                                enzo::pdf::comov_sub_item(d_cm, d, idx, avg_dens);
                                              });
}

ENZO_GRAPH_LAUNCH_BOUNDS(256, 4)
ENZO_GRAPH_GLOBAL void enzo_ufg_proj_restrict(ENZO_GRAPH_CPTR(enzo::ufg::ProjPairDesc) d_pairs,
                                              ENZO_GRAPH_CPTR(enzo::ufg::ProjFieldMeta) d_metas,
                                              ENZO_GRAPH_CPTR(std::int32_t) d_nbf_offs,
                                              std::int32_t nb, std::int32_t total_nbf_tiles) {
  enzo::graph_kern::dispatch_single_tile<256>(
      d_nbf_offs, nb, total_nbf_tiles, [&](std::int32_t p, std::int32_t idx) noexcept {
        enzo::ufg::ufg_proj_restrict_item(d_pairs, d_metas, p, idx);
      });
}

ENZO_GRAPH_LAUNCH_BOUNDS(256, 4)
ENZO_GRAPH_GLOBAL void enzo_ufg_proj_post(ENZO_GRAPH_CPTR(enzo::ufg::ProjPairDesc) d_pairs,
                                          ENZO_GRAPH_CPTR(enzo::ufg::ProjFieldMeta) d_metas,
                                          ENZO_GRAPH_CPTR(std::int32_t) d_cell_offs,
                                          std::int32_t nb, std::int32_t total_cell_tiles) {
  enzo::graph_kern::dispatch_single_tile<256>(
      d_cell_offs, nb, total_cell_tiles, [&](std::int32_t p, std::int32_t rem) noexcept {
        enzo::ufg::ufg_proj_post_item(d_pairs, d_metas, p, rem);
      });
}

ENZO_GRAPH_LAUNCH_BOUNDS(64, 8)
ENZO_GRAPH_GLOBAL void enzo_ufg_bf_pass(ENZO_GRAPH_CPTR(enzo::ufg::FluxCorrectMeta) d_meta,
                                        ENZO_GRAPH_CPTR(enzo::ufg::UfgBfTask) d_bft,
                                        ENZO_GRAPH_CPTR(std::int32_t) d_bfo,
                                        std::int32_t n_bf_tasks, std::int32_t total_bf_tiles) {
  enzo::graph_kern::dispatch_single_tile<64>(d_bfo, n_bf_tasks, total_bf_tiles,
                                             [&](std::int32_t ti, std::int32_t fpos) noexcept {
                                               enzo::ufg::ufg_bf_pass_item(d_meta, d_bft, ti, fpos);
                                             });
}

ENZO_GRAPH_LAUNCH_BOUNDS(64, 8)
ENZO_GRAPH_GLOBAL void enzo_ufg_cell_wave(ENZO_GRAPH_CPTR(enzo::ufg::FluxCorrectMeta) d_meta,
                                          ENZO_GRAPH_CPTR(enzo::ufg::UfgCellTask) d_ct_b,
                                          ENZO_GRAPH_CPTR(std::int32_t) d_co_b, std::int32_t n_seg,
                                          std::int32_t ntiles, enzo::ufg::UfgWaveScalarParams sp) {
  enzo::graph_kern::dispatch_single_tile<64>(
      d_co_b, n_seg, ntiles, [&](std::int32_t ti, std::int32_t fpos) noexcept {
        enzo::ufg::ufg_cell_wave_item(d_meta, d_ct_b, ti, fpos, sp);
      });
}

ENZO_GRAPH_LAUNCH_BOUNDS(256, 4)
ENZO_GRAPH_GLOBAL void enzo_flux_add(ENZO_GRAPH_CPTR(enzo::pdf::FluxAddDesc) d_descs,
                                     ENZO_GRAPH_CPTR(std::int32_t) d_toffs, std::int32_t ng,
                                     std::int32_t total_tiles) {
  enzo::graph_kern::dispatch_single_tile<256>(d_toffs, ng, total_tiles,
                                              [&](std::int32_t seg, std::int32_t local) noexcept {
                                                enzo::pdf::flux_add_item(d_descs, seg, local);
                                              });
}

ENZO_GRAPH_LAUNCH_BOUNDS(256, 4)
ENZO_GRAPH_GLOBAL void enzo_d2d_copy_batch(ENZO_GRAPH_CPTR(enzo::pdf::D2DCopyDesc) d_descs,
                                           ENZO_GRAPH_CPTR(std::int32_t) d_toffs,
                                           std::int32_t n_descs, std::int32_t total_tiles) {
  const std::int32_t tile_id = static_cast<std::int32_t>(ENZO_GRAPH_BID_X());
  if (tile_id >= total_tiles || d_toffs == nullptr || n_descs <= 0) {
    return;
  }
  const std::int32_t desc_idx = enzo::graph_kern::warp_find_tile_segment(d_toffs, n_descs, tile_id);
  enzo::pdf::d2d_copy_batch_item(d_descs, desc_idx, tile_id - d_toffs[desc_idx],
                                 static_cast<std::int32_t>(ENZO_GRAPH_LID_X()));
}

ENZO_GRAPH_LAUNCH_BOUNDS(256, 4)
ENZO_GRAPH_GLOBAL void enzo_comoving_fast(ENZO_GRAPH_CPTR(enzo::pdf::ComovingFastGridDesc) d_descs,
                                          ENZO_GRAPH_CPTR(std::int32_t) d_toffs, std::int32_t ng,
                                          std::int32_t total_tiles, std::int32_t idual_l,
                                          std::int32_t icr_l) {
  enzo::graph_kern::dispatch_single_tile<256>(
      d_toffs, ng, total_tiles, [&](std::int32_t seg, std::int32_t local) noexcept {
        enzo::pdf::comoving_fast_item(d_descs, seg, local, idual_l, icr_l);
      });
}

ENZO_GRAPH_LAUNCH_BOUNDS(256, 2)
ENZO_GRAPH_GLOBAL void enzo_comoving_full(ENZO_GRAPH_CPTR(enzo::pdf::ComovingGridDesc) d_descs,
                                          ENZO_GRAPH_CPTR(std::int32_t) d_toffs, std::int32_t ng,
                                          std::int32_t total_tiles, enzo::eos::EOSParams ep,
                                          enzo::Real gterm, std::int32_t need_p,
                                          std::int32_t idual_l, std::int32_t imethod_l,
                                          std::int32_t icr_l) {
  enzo::graph_kern::dispatch_single_tile<256>(
      d_toffs, ng, total_tiles, [&](std::int32_t seg, std::int32_t local) noexcept {
        const enzo::pdf::ComovingGridDesc &gd = d_descs[seg];
        if (local >= gd.ncells) {
          return;
        }
        enzo::pdf::apply_comoving_expansion_cell(gd, static_cast<std::size_t>(local), ep, gterm,
                                                 need_p != 0, idual_l, imethod_l, icr_l);
      });
}

ENZO_GRAPH_LAUNCH_BOUNDS(256, 4)
ENZO_GRAPH_GLOBAL void enzo_comoving_ideal_de(ENZO_GRAPH_CPTR(enzo::pdf::ComovingGridDesc) d_descs,
                                              ENZO_GRAPH_CPTR(std::int32_t) d_toffs,
                                              std::int32_t ng, std::int32_t total_tiles,
                                              enzo::Real gamma, enzo::Real tiny_val,
                                              enzo::Real min_support_coeff, enzo::Real temp_units,
                                              enzo::Real gterm) {
  enzo::graph_kern::dispatch_single_tile<256>(
      d_toffs, ng, total_tiles, [&](std::int32_t seg, std::int32_t local) noexcept {
        const enzo::pdf::ComovingGridDesc &gd = d_descs[seg];
        if (local >= gd.ncells) {
          return;
        }
        enzo::pdf::apply_comoving_ideal_de_cell<false>(gd, static_cast<std::size_t>(local), gamma,
                                                       tiny_val, min_support_coeff, temp_units,
                                                       gterm);
      });
}

ENZO_GRAPH_LAUNCH_BOUNDS(256, 4)
ENZO_GRAPH_GLOBAL void enzo_comoving_ideal_de_h2(
    ENZO_GRAPH_CPTR(enzo::pdf::ComovingGridDesc) d_descs, ENZO_GRAPH_CPTR(std::int32_t) d_toffs,
    std::int32_t ng, std::int32_t total_tiles, enzo::Real gamma, enzo::Real tiny_val,
    enzo::Real min_support_coeff, enzo::Real temp_units, enzo::Real gterm) {
  enzo::graph_kern::dispatch_single_tile<256>(
      d_toffs, ng, total_tiles, [&](std::int32_t seg, std::int32_t local) noexcept {
        const enzo::pdf::ComovingGridDesc &gd = d_descs[seg];
        if (local >= gd.ncells) {
          return;
        }
        enzo::pdf::apply_comoving_ideal_de_cell<true>(gd, static_cast<std::size_t>(local), gamma,
                                                      tiny_val, min_support_coeff, temp_units,
                                                      gterm);
      });
}

ENZO_GRAPH_LAUNCH_BOUNDS(256, 4)
ENZO_GRAPH_GLOBAL void enzo_ufg_pack_flux(ENZO_GRAPH_CPTR(enzo::ufg::UfgFluxPackTask) d_pt,
                                          ENZO_GRAPH_CPTR(std::int32_t) d_toffs,
                                          std::int32_t n_tasks, std::int32_t total_tiles) {
  enzo::graph_kern::dispatch_single_tile<256>(d_toffs, n_tasks, total_tiles,
                                              [&](std::int32_t ti, std::int32_t lin) noexcept {
                                                enzo::ufg::ufg_pack_flux_item(d_pt, ti, lin);
                                              });
}

ENZO_GRAPH_LAUNCH_BOUNDS(256, 4)
ENZO_GRAPH_GLOBAL void enzo_ufg_proj_unpack(ENZO_GRAPH_CPTR(enzo::ufg::ProjUnpackDesc) d_u,
                                            ENZO_GRAPH_CPTR(enzo::ufg::ProjFieldMeta) d_m,
                                            ENZO_GRAPH_CPTR(std::int32_t) d_toffs,
                                            std::int32_t n_descs, std::int32_t total_tiles) {
  enzo::graph_kern::dispatch_single_tile<256>(
      d_toffs, n_descs, total_tiles, [&](std::int32_t idx_u, std::int32_t lin) noexcept {
        enzo::ufg::ufg_proj_unpack_item(d_u, d_m, idx_u, lin);
      });
}

ENZO_GRAPH_LAUNCH_BOUNDS(256, 4)
ENZO_GRAPH_GLOBAL void enzo_pdf_pack_subboxes(ENZO_GRAPH_CPTR(enzo::grav_xrank::SubBoxPackDesc) d_p,
                                              ENZO_GRAPH_CPTR(enzo::pdf::SubBoxBatchTilePOD)
                                                  d_tiles,
                                              ENZO_GRAPH_PTR(enzo::Real) d_out,
                                              std::int32_t n_tiles) {
  const std::int32_t tile_id = static_cast<std::int32_t>(ENZO_GRAPH_BID_X());
  if (tile_id >= n_tiles) {
    return;
  }
  const enzo::pdf::SubBoxBatchTilePOD t = d_tiles[tile_id];
  const std::int32_t idx =
      static_cast<std::int32_t>(t.elem_start) + static_cast<std::int32_t>(ENZO_GRAPH_LID_X());
  enzo::pdf::pdf_pack_subbox_item(d_p, d_out, t.item_idx, idx);
}

ENZO_GRAPH_LAUNCH_BOUNDS(256, 4)
ENZO_GRAPH_GLOBAL void enzo_pdf_add_subboxes_copy(ENZO_GRAPH_CPTR(enzo::grav_xrank::SubBoxAddDesc)
                                                      d_a,
                                                  ENZO_GRAPH_CPTR(enzo::pdf::SubBoxBatchTilePOD)
                                                      d_tiles,
                                                  ENZO_GRAPH_CPTR(enzo::Real) d_in,
                                                  std::int32_t n_tiles) {
  const std::int32_t tile_id = static_cast<std::int32_t>(ENZO_GRAPH_BID_X());
  if (tile_id >= n_tiles) {
    return;
  }
  const enzo::pdf::SubBoxBatchTilePOD t = d_tiles[tile_id];
  const std::int32_t idx =
      static_cast<std::int32_t>(t.elem_start) + static_cast<std::int32_t>(ENZO_GRAPH_LID_X());
  enzo::pdf::pdf_add_subbox_item<true>(d_a, d_in, t.item_idx, idx);
}

ENZO_GRAPH_LAUNCH_BOUNDS(256, 4)
ENZO_GRAPH_GLOBAL void enzo_pdf_add_subboxes_atomic(ENZO_GRAPH_CPTR(enzo::grav_xrank::SubBoxAddDesc)
                                                        d_a,
                                                    ENZO_GRAPH_CPTR(enzo::pdf::SubBoxBatchTilePOD)
                                                        d_tiles,
                                                    ENZO_GRAPH_CPTR(enzo::Real) d_in,
                                                    std::int32_t n_tiles) {
  const std::int32_t tile_id = static_cast<std::int32_t>(ENZO_GRAPH_BID_X());
  if (tile_id >= n_tiles) {
    return;
  }
  const enzo::pdf::SubBoxBatchTilePOD t = d_tiles[tile_id];
  const std::int32_t idx =
      static_cast<std::int32_t>(t.elem_start) + static_cast<std::int32_t>(ENZO_GRAPH_LID_X());
  enzo::pdf::pdf_add_subbox_item<false>(d_a, d_in, t.item_idx, idx);
}

ENZO_GRAPH_LAUNCH_BOUNDS(256, 4)
ENZO_GRAPH_GLOBAL void enzo_rt_find_max_rad_level(ENZO_GRAPH_CPTR(enzo::pdf::RadCountDescPOD)
                                                      d_descs,
                                                  ENZO_GRAPH_CPTR(std::int32_t) d_toffs,
                                                  ENZO_GRAPH_PTR(std::int32_t) d_hit,
                                                  std::int32_t n_descs, std::int32_t total_tiles) {
  enzo::graph_kern::dispatch_single_tile<256>(
      d_toffs, n_descs, total_tiles, [&](std::int32_t gidx, std::int32_t cidx) noexcept {
        enzo::pdf::rt_find_max_rad_item(d_descs, d_hit, gidx, cidx);
      });
}

#endif  // ENZO_GRAPH_KERNELS_DIRECT_KERNELS_PDF_UFG_H_
