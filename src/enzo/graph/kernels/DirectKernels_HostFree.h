/***********************************************************************
/
/  DIRECT GPU KERNELS: HOST-FREE LEAF BURST (`_ind`) & SHARED HF (`_hf`)
/
/  PURPOSE:
/    Indirect scalar wrappers (`_ind`) reading live a(t)/dt directly from
/    `HfLeafLiveState`, and topology-independent SharedHfGraph wrappers
/    (`_hf`) reading live pointers and tile counts from fixed-address
/    `HfStepBind` (zero cuGraphInstantiate rebuilds across epochs/levels).
/
************************************************************************/

#ifndef ENZO_GRAPH_KERNELS_DIRECT_KERNELS_HOST_FREE_H_
#define ENZO_GRAPH_KERNELS_DIRECT_KERNELS_HOST_FREE_H_

#include "EnzoAccelKernels.h"
#include "EnzoDeviceIntrinsics.h"
#include "EnzoHaloCopyBlock.h"
#include "graph/CflDeviceKernels.h"
#include "graph/EnzoGraphKernelCompat.h"
#include "graph/GraphKernelUtils.h"
#include "graph/HfLevelCacheSnapshots.h"
#include "graph/ParticleStarDeviceKernels.h"
#include "graph/PdfDeviceKernels.h"
#include "graph/SbcDeviceKernels.h"
#include "graph/UfgDeviceKernels.h"

#if defined(ENZO_GPU_GRAPH_CUDA)

// ---------------------------------------------------------------------------
// Host-Free Full-Physics Leaf Burst indirect scalar wrappers
// ---------------------------------------------------------------------------

ENZO_GRAPH_LAUNCH_BOUNDS(256, 4)
ENZO_GRAPH_GLOBAL void enzo_cfl_mesh_min_ind(ENZO_GRAPH_CPTR(enzo::cfl::CflGridDesc) d_descs,
                                             ENZO_GRAPH_CPTR(std::int32_t) d_toffs,
                                             ENZO_GRAPH_PTR(enzo::graph::HfLeafLiveState) d_st,
                                             std::int32_t n_descs, std::int32_t total_tiles,
                                             enzo::cfl::CflScalarParams sp) {
  ENZO_GRAPH_SHARED enzo::Real smem[256];
  sp.afloat = d_st->a_cur;
  enzo::Real best = sp.huge_v;
  enzo::graph_kern::for_each_grid_stride_tile<256>(
      d_toffs, n_descs, total_tiles, [&](std::int32_t d, std::int32_t lin) noexcept {
        const enzo::Real v = enzo::cfl::eval_cfl_grid_item(d_descs[d], lin, sp);
        if (v < best) {
          best = v;
        }
      });
  const int lid = ENZO_GRAPH_LID_X();
  const enzo::Real blk_min = enzo::device::block_reduce_min<256>(best, smem, lid);
  if (lid == 0 && blk_min < sp.huge_v) {
    enzo::device::atomic_min_positive_real(&d_st->dt_min_scratch, blk_min);
  }
}

ENZO_GRAPH_LAUNCH_BOUNDS(256, 4)
ENZO_GRAPH_GLOBAL void enzo_cfl_part_uniform_min_ind(
    ENZO_GRAPH_CPTR(enzo::Real) vx, ENZO_GRAPH_CPTR(enzo::Real) vy, ENZO_GRAPH_CPTR(enzo::Real) vz,
    ENZO_GRAPH_CPTR(int) ptype, ENZO_GRAPH_PTR(enzo::graph::HfLeafLiveState) d_st,
    std::int32_t lvl_begin, std::int32_t n_lvl, std::int32_t ndim, std::int32_t deleted_type) {
  ENZO_GRAPH_SHARED enzo::Real smem[256];
  const enzo::Real huge_v = d_st->huge_val;
  const enzo::Real tiny_v = d_st->tiny_val;
  const enzo::Real a_c = d_st->a_cur;
  const enzo::Real dc0 = d_st->dx_part[0] * a_c;
  const enzo::Real dc1 = d_st->dx_part[1] * a_c;
  const enzo::Real dc2 = d_st->dx_part[2] * a_c;
  enzo::Real best = huge_v;
  const std::int32_t stride = static_cast<std::int32_t>(ENZO_GRAPH_GDIM_X() * ENZO_GRAPH_BDIM_X());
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
  const int lid = ENZO_GRAPH_LID_X();
  const enzo::Real blk_min = enzo::device::block_reduce_min<256>(best, smem, lid);
  if (lid == 0 && blk_min < huge_v) {
    enzo::device::atomic_min_positive_real(&d_st->dt_min_scratch, blk_min * d_st->part_cfl_safety);
  }
}

ENZO_GRAPH_LAUNCH_BOUNDS(256, 4)
ENZO_GRAPH_GLOBAL void enzo_grav_pot_grad_ind(ENZO_GRAPH_CPTR(enzo::accel::GravPotAccelGridDesc)
                                                  d_pg,
                                              ENZO_GRAPH_CPTR(std::int32_t) d_pt,
                                              ENZO_GRAPH_CPTR(enzo::graph::HfLeafLiveState) d_st,
                                              std::int32_t n_pg, std::int32_t pt_tiles) {
  enzo::graph_kern::dispatch_single_tile<256>(
      d_pt, n_pg, pt_tiles, [&](std::int32_t gidx, std::int32_t idx) noexcept {
        enzo::accel::grav_pot_grad_item(d_pg, gidx, idx, d_st->a_half);
      });
}

ENZO_GRAPH_LAUNCH_BOUNDS(256, 4)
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
  enzo::part_dev::advance_particle_kdk_nd(px, py, pz, vx, vy, vz, ax, ay, az, p, ndim, has_acc != 0,
                                          comov != 0, d_st->part_half_dt, d_st->part_pos_coef,
                                          d_st->part_c1, d_st->part_c2);
}

ENZO_GRAPH_LAUNCH_BOUNDS(256, 4)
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
// Topology-independent SharedHfGraph indirect wrappers reading `HfStepBind`
// ---------------------------------------------------------------------------

ENZO_GRAPH_LAUNCH_BOUNDS(256, 4)
ENZO_GRAPH_GLOBAL void enzo_cfl_mesh_hf(ENZO_GRAPH_CPTR(enzo::graph::HfStepBind) b) {
  if (b->d_live->fixed_dt_mode != 0 || b->cfl_total_tiles <= 0 || b->cfl_descs == nullptr) {
    return;
  }
  ENZO_GRAPH_SHARED enzo::Real smem[256];
  enzo::cfl::CflScalarParams sp = b->cfl_sp;
  sp.afloat = b->d_live->a_cur;
  enzo::Real best = sp.huge_v;
  enzo::graph_kern::for_each_grid_stride_tile<256>(
      b->cfl_toffs, b->cfl_n_descs, b->cfl_total_tiles,
      [&](std::int32_t d, std::int32_t lin) noexcept {
        const enzo::Real v = enzo::cfl::eval_cfl_grid_item(b->cfl_descs[d], lin, sp);
        if (v < best) {
          best = v;
        }
      });
  const int lid = ENZO_GRAPH_LID_X();
  const enzo::Real blk_min = enzo::device::block_reduce_min<256>(best, smem, lid);
  if (lid == 0 && blk_min < sp.huge_v) {
    enzo::device::atomic_min_positive_real(&b->d_live->dt_min_scratch, blk_min);
  }
}

ENZO_GRAPH_LAUNCH_BOUNDS(256, 4)
ENZO_GRAPH_GLOBAL void enzo_cfl_part_hf(ENZO_GRAPH_CPTR(enzo::graph::HfStepBind) b) {
  if (b->d_live->fixed_dt_mode != 0 || b->part_lvl_cnt <= 0 || b->p_vel[0] == nullptr ||
      b->p_type == nullptr) {
    return;
  }
  ENZO_GRAPH_SHARED enzo::Real smem[256];
  const enzo::graph::HfLeafLiveState *st = b->d_live;
  const enzo::Real huge_v = st->huge_val;
  const enzo::Real tiny_v = st->tiny_val;
  const enzo::Real a_c = st->a_cur;
  const enzo::Real dc0 = st->dx_part[0] * a_c;
  const enzo::Real dc1 = st->dx_part[1] * a_c;
  const enzo::Real dc2 = st->dx_part[2] * a_c;
  enzo::Real best = huge_v;
  const std::int32_t stride = static_cast<std::int32_t>(ENZO_GRAPH_GDIM_X() * ENZO_GRAPH_BDIM_X());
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
  const int lid = ENZO_GRAPH_LID_X();
  const enzo::Real blk_min = enzo::device::block_reduce_min<256>(best, smem, lid);
  if (lid == 0 && blk_min < huge_v) {
    enzo::device::atomic_min_positive_real(&b->d_live->dt_min_scratch,
                                           blk_min * st->part_cfl_safety);
  }
}

ENZO_GRAPH_LAUNCH_BOUNDS(256, 4)
ENZO_GRAPH_GLOBAL void enzo_pdf_zero_gmfp_hf(ENZO_GRAPH_CPTR(enzo::graph::HfStepBind) b) {
  if (b->dep_zero_tiles <= 0 || b->dep_zd == nullptr) {
    return;
  }
  enzo::graph_kern::for_each_grid_stride_tile<256>(b->dep_ztoffs, b->dep_n_zero, b->dep_zero_tiles,
                                                   [&](std::int32_t di, std::int32_t idx) noexcept {
                                                     const enzo::part_dev::ZeroGmfpDescPOD zd =
                                                         b->dep_zd[di];
                                                     if (idx < zd.n_elems) {
                                                       zd.ptr[idx] = enzo::Real(0.0);
                                                     }
                                                   });
}

ENZO_GRAPH_LAUNCH_BOUNDS(256, 4)
ENZO_GRAPH_GLOBAL void enzo_pdf_dep_part_hf(ENZO_GRAPH_CPTR(enzo::graph::HfStepBind) b) {
  if (b->dep_n_particles <= 0 || b->dep_sd == nullptr || b->dep_num_src_grids <= 0) {
    return;
  }
  const std::int32_t stride = static_cast<std::int32_t>(ENZO_GRAPH_GDIM_X() * ENZO_GRAPH_BDIM_X());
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

ENZO_GRAPH_LAUNCH_BOUNDS(256, 4)
ENZO_GRAPH_GLOBAL void enzo_pdf_pgm1_hf(ENZO_GRAPH_CPTR(enzo::graph::HfStepBind) b) {
  if (b->pgm1_tiles <= 0 || b->pgm1_descs == nullptr) {
    return;
  }
  enzo::graph_kern::for_each_grid_stride_tile<256>(b->pgm1_toffs, b->n_pgm1, b->pgm1_tiles,
                                                   [&](std::int32_t d, std::int32_t idx) noexcept {
                                                     enzo::pdf::pgm1_item(b->pgm1_descs, d, idx);
                                                   });
}

ENZO_GRAPH_LAUNCH_BOUNDS(256, 4)
ENZO_GRAPH_GLOBAL void enzo_pdf_bary_dep_hf(ENZO_GRAPH_CPTR(enzo::graph::HfStepBind) b) {
  if (b->bary_tiles <= 0 || b->bary_bd == nullptr) {
    return;
  }
  enzo::graph_kern::for_each_grid_stride_tile<256>(
      b->bary_bt, b->n_bary, b->bary_tiles, [&](std::int32_t d, std::int32_t idx) noexcept {
        enzo::pdf::baryon_dep_item(b->bary_bd, b->bary_bx, d, idx);
      });
}

ENZO_GRAPH_LAUNCH_BOUNDS(256, 4)
ENZO_GRAPH_GLOBAL void enzo_pdf_ovl_add_hf(ENZO_GRAPH_CPTR(enzo::graph::HfStepBind) b) {
  if (b->ovl_tiles <= 0 || b->ovl_ov == nullptr) {
    return;
  }
  enzo::graph_kern::for_each_grid_stride_tile<256>(
      b->ovl_ot, b->n_ovl, b->ovl_tiles, [&](std::int32_t d, std::int32_t idx) noexcept {
        enzo::pdf::overlap_box_item<false>(b->ovl_ov, d, idx);
      });
}

ENZO_GRAPH_LAUNCH_BOUNDS(256, 4)
ENZO_GRAPH_GLOBAL void enzo_pdf_comov_sub_hf(ENZO_GRAPH_CPTR(enzo::graph::HfStepBind) b) {
  if (b->comov_sub_tiles <= 0 || b->comov_cm == nullptr) {
    return;
  }
  enzo::graph_kern::for_each_grid_stride_tile<256>(b->comov_ct, b->n_comov_sub, b->comov_sub_tiles,
                                                   [&](std::int32_t d, std::int32_t idx) noexcept {
                                                     enzo::pdf::comov_sub_item(b->comov_cm, d, idx,
                                                                               b->pdf_avg_dens);
                                                   });
}

ENZO_GRAPH_LAUNCH_BOUNDS(256, 4)
ENZO_GRAPH_GLOBAL void enzo_pdf_pot_prolong_hf(ENZO_GRAPH_CPTR(enzo::graph::HfStepBind) b) {
  if (b->pgm2b_tiles <= 0 || b->pgm2b_descs == nullptr) {
    return;
  }
  enzo::graph_kern::for_each_grid_stride_tile<256>(
      b->pgm2b_toffs, b->n_pgm2b, b->pgm2b_tiles, [&](std::int32_t d, std::int32_t idx) noexcept {
        enzo::pdf::pot_prolong_item(b->pgm2b_descs, d, idx);
      });
}

ENZO_GRAPH_LAUNCH_BOUNDS(256, 4)
ENZO_GRAPH_GLOBAL void enzo_pdf_comf_copy_hf(ENZO_GRAPH_CPTR(enzo::graph::HfStepBind) b) {
  if (b->comf_tiles <= 0 || b->comf_boxes == nullptr) {
    return;
  }
  enzo::graph_kern::for_each_grid_stride_tile<256>(
      b->comf_toffs, b->n_comf, b->comf_tiles, [&](std::int32_t d, std::int32_t idx) noexcept {
        enzo::pdf::overlap_box_item<true>(b->comf_boxes, d, idx);
      });
}

ENZO_GRAPH_LAUNCH_BOUNDS(256, 4)
ENZO_GRAPH_GLOBAL void enzo_grav_pot_grad_hf(ENZO_GRAPH_CPTR(enzo::graph::HfStepBind) b) {
  if (b->grav_pt_tiles <= 0 || b->grav_pg == nullptr) {
    return;
  }
  const enzo::Real a_half = b->d_live->a_half;
  enzo::graph_kern::for_each_grid_stride_tile<256>(
      b->grav_pt, b->n_grav_pg, b->grav_pt_tiles,
      [&](std::int32_t gidx, std::int32_t idx) noexcept {
        enzo::accel::grav_pot_grad_item(b->grav_pg, gidx, idx, a_half);
      });
}

ENZO_GRAPH_LAUNCH_BOUNDS(256, 4)
ENZO_GRAPH_GLOBAL void enzo_part_acc_gather_hf(ENZO_GRAPH_CPTR(enzo::graph::HfStepBind) b) {
  if (b->part_lvl_cnt <= 0 || b->acc_gather == nullptr || b->part_num_lvl_grids <= 0) {
    return;
  }
  const std::int32_t stride = static_cast<std::int32_t>(ENZO_GRAPH_GDIM_X() * ENZO_GRAPH_BDIM_X());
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

ENZO_GRAPH_LAUNCH_BOUNDS(256, 4)
ENZO_GRAPH_GLOBAL void enzo_grav_rad_pres_hf(ENZO_GRAPH_CPTR(enzo::graph::HfStepBind) b) {
  if (b->grav_rt_tiles <= 0 || b->grav_rg == nullptr) {
    return;
  }
  enzo::graph_kern::for_each_grid_stride_tile<256>(
      b->grav_rt, b->n_grav_rg, b->grav_rt_tiles,
      [&](std::int32_t gidx, std::int32_t idx) noexcept {
        enzo::accel::grav_rad_pres_item(b->grav_rg, gidx, idx);
      });
}

ENZO_GRAPH_LAUNCH_BOUNDS(128, 8)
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
  enzo::graph_kern::for_each_grid_stride_tile<128>(
      d_toffs_f, nb, ntiles_f, [&](std::int32_t sub_idx, std::int32_t lin) noexcept {
        enzo::sbc::prolong_r2_soa_field_shell_item<false, false>(
            d_subs, d_metas, d_err, b->sbc_tiny, b->sbc_eps, sub_idx, lin, true, ov_c1, ov_c2);
      });
}

ENZO_GRAPH_LAUNCH_BOUNDS(256, 4)
ENZO_GRAPH_GLOBAL void enzo_sbc_restore_de_hf(ENZO_GRAPH_CPTR(enzo::graph::HfStepBind) b) {
  if (b->sbc_ntiles_de <= 0 || b->sbc_subs == nullptr || b->sbc_toffs == nullptr) {
    return;
  }
  enzo::graph_kern::for_each_grid_stride_tile<256>(
      b->sbc_toffs, b->sbc_count, b->sbc_ntiles_de,
      [&](std::int32_t sub_idx, std::int32_t sh) noexcept {
        enzo::sbc::sbc_restore_de_shell_item(b->sbc_subs, sub_idx, sh);
      });
}

ENZO_GRAPH_LAUNCH_BOUNDS(256, 4)
ENZO_GRAPH_GLOBAL void enzo_sbc_sib_hf(ENZO_GRAPH_CPTR(enzo::graph::HfStepBind) b,
                                       std::int32_t is_sab) {
  const std::int32_t total_tiles = (is_sab != 0) ? b->sab_sib_tiles : b->sbc_sib_tiles;
  const auto *d_blocks = (is_sab != 0) ? b->sab_sib_blocks : b->sbc_sib_blocks;
  if (total_tiles <= 0 || d_blocks == nullptr) {
    return;
  }
  const auto *d_toffs = (is_sab != 0) ? b->sab_sib_toffs : b->sbc_sib_toffs;
  const std::int32_t nblk = (is_sab != 0) ? b->sab_sib_nblk : b->sbc_sib_nblk;
  enzo::graph_kern::for_each_grid_stride_tile<256>(
      d_toffs, nblk, total_tiles, [&](std::int32_t bi, std::int32_t elem) noexcept {
        enzo::amr::sib_halo_d2d_item(d_blocks, bi, elem);
      });
}

ENZO_GRAPH_LAUNCH_BOUNDS(256, 4)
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

ENZO_GRAPH_LAUNCH_BOUNDS(256, 4)
ENZO_GRAPH_GLOBAL void enzo_part_adv_hf(ENZO_GRAPH_CPTR(enzo::graph::HfStepBind) b) {
  if (b->part_lvl_cnt <= 0 || b->p_pos[0] == nullptr) {
    return;
  }
  const enzo::graph::HfLeafLiveState *st = b->d_live;
  const bool has_acc = (b->part_has_acc != 0);
  const bool comov = (b->part_comov != 0);
  const std::int32_t stride = static_cast<std::int32_t>(ENZO_GRAPH_GDIM_X() * ENZO_GRAPH_BDIM_X());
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

ENZO_GRAPH_LAUNCH_BOUNDS(256, 4)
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

ENZO_GRAPH_LAUNCH_BOUNDS(256, 4)
ENZO_GRAPH_GLOBAL void enzo_comoving_h2_hf(ENZO_GRAPH_CPTR(enzo::graph::HfStepBind) b) {
  if (b->comov_tiles <= 0 || b->comov_descs == nullptr) {
    return;
  }
  enzo::graph_kern::for_each_grid_stride_tile<256>(
      b->comov_toffs, b->n_comov_descs, b->comov_tiles,
      [&](std::int32_t seg, std::int32_t local) noexcept {
        const enzo::pdf::ComovingGridDesc &gd = b->comov_descs[seg];
        if (local < gd.ncells) {
          enzo::pdf::apply_comoving_ideal_de_cell<true>(
              gd, static_cast<std::size_t>(local), b->comov_gamma, b->comov_tiny, b->comov_msup,
              b->comov_temp_units, b->comov_gterm);
        }
      });
}

ENZO_GRAPH_LAUNCH_BOUNDS(256, 4)
ENZO_GRAPH_GLOBAL void enzo_comoving_h2_hf_step(ENZO_GRAPH_CPTR(enzo::graph::HfStepBind) b) {
  if (b->d_live == nullptr || b->d_live->comov_done_in_step == 0 || b->comov_tiles <= 0 ||
      b->comov_descs == nullptr) {
    return;
  }
  enzo::graph_kern::for_each_grid_stride_tile<256>(
      b->comov_toffs, b->n_comov_descs, b->comov_tiles,
      [&](std::int32_t seg, std::int32_t local) noexcept {
        const enzo::pdf::ComovingGridDesc &gd = b->comov_descs[seg];
        if (local < gd.ncells) {
          enzo::pdf::apply_comoving_ideal_de_cell<true>(
              gd, static_cast<std::size_t>(local), b->comov_gamma, b->comov_tiny, b->comov_msup,
              b->comov_temp_units, b->comov_gterm);
        }
      });
}

ENZO_GRAPH_LAUNCH_BOUNDS(256, 4)
ENZO_GRAPH_GLOBAL void enzo_flux_add_hf(ENZO_GRAPH_CPTR(enzo::graph::HfStepBind) b,
                                        std::int32_t is_ufg_phase) {
  if (b->flux_add_tiles <= 0 || b->flux_add_descs == nullptr ||
      b->flux_add_in_ufg != is_ufg_phase) {
    return;
  }
  enzo::graph_kern::for_each_grid_stride_tile<256>(
      b->flux_add_toffs, b->n_flux_add, b->flux_add_tiles,
      [&](std::int32_t seg, std::int32_t local) noexcept {
        enzo::pdf::flux_add_item(b->flux_add_descs, seg, local);
      });
}

ENZO_GRAPH_LAUNCH_BOUNDS(256, 4)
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

ENZO_GRAPH_LAUNCH_BOUNDS(64, 8)
ENZO_GRAPH_GLOBAL void enzo_ufg_bf_pass_hf(ENZO_GRAPH_CPTR(enzo::graph::HfStepBind) b) {
  if (b->ufg_bf_tiles <= 0 || b->ufg_meta == nullptr || b->ufg_bft == nullptr ||
      b->ufg_bfo == nullptr) {
    return;
  }
  enzo::graph_kern::for_each_grid_stride_tile<64>(
      b->ufg_bfo, b->ufg_n_bf, b->ufg_bf_tiles, [&](std::int32_t ti, std::int32_t fpos) noexcept {
        enzo::ufg::ufg_bf_pass_item(b->ufg_meta, b->ufg_bft, ti, fpos);
      });
}

ENZO_GRAPH_LAUNCH_BOUNDS(64, 8)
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
  enzo::graph_kern::for_each_grid_stride_tile<64>(
      d_co_b, n_seg, ntiles, [&](std::int32_t ti, std::int32_t fpos) noexcept {
        enzo::ufg::ufg_cell_wave_item(b->ufg_meta, d_ct_b, ti, fpos, b->ufg_sp);
      });
}

ENZO_GRAPH_LAUNCH_BOUNDS(256, 4)
ENZO_GRAPH_GLOBAL void enzo_ufg_proj_restrict_hf(ENZO_GRAPH_CPTR(enzo::graph::HfStepBind) b) {
  if (b->ufg_proj_nbf_tiles <= 0 || b->ufg_proj_pairs == nullptr) {
    return;
  }
  enzo::graph_kern::for_each_grid_stride_tile<256>(
      b->ufg_proj_nbf_offs, b->ufg_proj_nb, b->ufg_proj_nbf_tiles,
      [&](std::int32_t p, std::int32_t idx) noexcept {
        enzo::ufg::ufg_proj_restrict_item(b->ufg_proj_pairs, b->ufg_proj_metas, p, idx);
      });
}

ENZO_GRAPH_LAUNCH_BOUNDS(256, 4)
ENZO_GRAPH_GLOBAL void enzo_ufg_proj_post_hf(ENZO_GRAPH_CPTR(enzo::graph::HfStepBind) b) {
  if (b->ufg_proj_cell_tiles <= 0 || b->ufg_proj_pairs == nullptr) {
    return;
  }
  enzo::graph_kern::for_each_grid_stride_tile<256>(
      b->ufg_proj_cell_offs, b->ufg_proj_nb, b->ufg_proj_cell_tiles,
      [&](std::int32_t p, std::int32_t rem) noexcept {
        enzo::ufg::ufg_proj_post_item(b->ufg_proj_pairs, b->ufg_proj_metas, p, rem);
      });
}

#endif  // defined(ENZO_GPU_GRAPH_CUDA)

#endif  // ENZO_GRAPH_KERNELS_DIRECT_KERNELS_HOST_FREE_H_
