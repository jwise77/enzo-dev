/***********************************************************************
/
/  DIRECT GPU KERNELS: SBC PROLONGATION, GRAVITY ACCEL, & CFL REDUCTIONS
/
/  PURPOSE:
/    Thin vendor-neutral GPU entry points for AMR parent boundary
/    prolongation (`SbcDeviceKernels.h`), sibling D2D halo copies,
/    potential-gradient / radiation-pressure accelerations, outer-shell
/    potential copies, and mesh / particle CFL min-reductions.
/
************************************************************************/

#ifndef ENZO_GRAPH_KERNELS_DIRECT_KERNELS_SBC_GRAV_H_
#define ENZO_GRAPH_KERNELS_DIRECT_KERNELS_SBC_GRAV_H_

#include "EnzoAccelKernels.h"
#include "EnzoDeviceIntrinsics.h"
#include "EnzoHaloCopyBlock.h"
#include "PotentialBatchTypes.h"
#include "graph/CflDeviceKernels.h"
#include "graph/EnzoGraphKernelCompat.h"
#include "graph/GraphKernelUtils.h"
#include "graph/SbcDeviceKernels.h"

ENZO_GRAPH_LAUNCH_BOUNDS(128, 8)
ENZO_GRAPH_GLOBAL void enzo_sbc_prolong_r2_new(ENZO_GRAPH_CPTR(enzo::sbc::InterpSubDesc) d_subs,
                                               ENZO_GRAPH_CPTR(enzo::sbc::InterpFieldMeta) d_metas,
                                               ENZO_GRAPH_CPTR(std::int32_t) d_toffs_f,
                                               ENZO_GRAPH_PTR(std::int32_t) d_err, std::int32_t nb,
                                               std::int32_t ntiles_f, enzo::Real tiny_val,
                                               enzo::Real eps_denom) {
  enzo::graph_kern::dispatch_single_tile<128>(
      d_toffs_f, nb, ntiles_f, [&](std::int32_t sub_idx, std::int32_t lin) noexcept {
        enzo::sbc::prolong_r2_soa_field_shell_item<true>(d_subs, d_metas, d_err, tiny_val,
                                                         eps_denom, sub_idx, lin);
      });
}

ENZO_GRAPH_LAUNCH_BOUNDS(128, 8)
ENZO_GRAPH_GLOBAL void enzo_sbc_prolong_r2_old(ENZO_GRAPH_CPTR(enzo::sbc::InterpSubDesc) d_subs,
                                               ENZO_GRAPH_CPTR(enzo::sbc::InterpFieldMeta) d_metas,
                                               ENZO_GRAPH_CPTR(std::int32_t) d_toffs_f,
                                               ENZO_GRAPH_PTR(std::int32_t) d_err, std::int32_t nb,
                                               std::int32_t ntiles_f, enzo::Real tiny_val,
                                               enzo::Real eps_denom) {
  enzo::graph_kern::dispatch_single_tile<128>(
      d_toffs_f, nb, ntiles_f, [&](std::int32_t sub_idx, std::int32_t lin) noexcept {
        enzo::sbc::prolong_r2_soa_field_shell_item<false, false, true>(
            d_subs, d_metas, d_err, tiny_val, eps_denom, sub_idx, lin);
      });
}

ENZO_GRAPH_LAUNCH_BOUNDS(128, 8)
ENZO_GRAPH_GLOBAL void enzo_sbc_prolong_r2_interp(
    ENZO_GRAPH_CPTR(enzo::sbc::InterpSubDesc) d_subs,
    ENZO_GRAPH_CPTR(enzo::sbc::InterpFieldMeta) d_metas, ENZO_GRAPH_CPTR(std::int32_t) d_toffs_f,
    ENZO_GRAPH_PTR(std::int32_t) d_err, ENZO_GRAPH_CPTR(enzo::Real) d_ov_coefs, std::int32_t nb,
    std::int32_t ntiles_f, enzo::Real tiny_val, enzo::Real eps_denom) {
  enzo::graph_kern::dispatch_single_tile<128>(
      d_toffs_f, nb, ntiles_f, [&](std::int32_t sub_idx, std::int32_t lin) noexcept {
        const enzo::Real ov_c1 = d_ov_coefs[0];
        const enzo::Real ov_c2 = d_ov_coefs[1];
        enzo::sbc::prolong_r2_soa_field_shell_item<false, false>(
            d_subs, d_metas, d_err, tiny_val, eps_denom, sub_idx, lin, true, ov_c1, ov_c2);
      });
}

ENZO_GRAPH_LAUNCH_BOUNDS(128, 8)
ENZO_GRAPH_GLOBAL void enzo_sbc_prolong_r2_interp_scalar(
    ENZO_GRAPH_CPTR(enzo::sbc::InterpSubDesc) d_subs,
    ENZO_GRAPH_CPTR(enzo::sbc::InterpFieldMeta) d_metas, ENZO_GRAPH_CPTR(std::int32_t) d_toffs_f,
    ENZO_GRAPH_PTR(std::int32_t) d_err, std::int32_t nb, std::int32_t ntiles_f,
    std::int32_t use_ov_coef, enzo::Real ov_c1, enzo::Real ov_c2, enzo::Real tiny_val,
    enzo::Real eps_denom) {
  enzo::graph_kern::dispatch_single_tile<128>(
      d_toffs_f, nb, ntiles_f, [&](std::int32_t sub_idx, std::int32_t lin) noexcept {
        enzo::sbc::prolong_r2_soa_field_shell_item<false, false>(d_subs, d_metas, d_err, tiny_val,
                                                                 eps_denom, sub_idx, lin,
                                                                 use_ov_coef != 0, ov_c1, ov_c2);
      });
}

ENZO_GRAPH_LAUNCH_BOUNDS(256, 4)
ENZO_GRAPH_GLOBAL void enzo_sbc_restore_de(ENZO_GRAPH_CPTR(enzo::sbc::InterpSubDesc) d_subs,
                                           ENZO_GRAPH_CPTR(std::int32_t) d_toffs, std::int32_t nb,
                                           std::int32_t ntiles_de) {
  enzo::graph_kern::dispatch_single_tile<256>(
      d_toffs, nb, ntiles_de, [&](std::int32_t sub_idx, std::int32_t sh) noexcept {
        enzo::sbc::sbc_restore_de_shell_item(d_subs, sub_idx, sh);
      });
}

ENZO_GRAPH_LAUNCH_BOUNDS(256, 4)
ENZO_GRAPH_GLOBAL void enzo_sbc_sib_d2d(ENZO_GRAPH_CPTR(enzo::amr::HaloCopyBlock) d_blocks,
                                        ENZO_GRAPH_CPTR(std::int32_t) d_toffs, std::int32_t nblk,
                                        std::int32_t total_tiles) {
  enzo::graph_kern::dispatch_single_tile<256>(d_toffs, nblk, total_tiles,
                                              [&](std::int32_t b, std::int32_t elem) noexcept {
                                                enzo::amr::sib_halo_d2d_item(d_blocks, b, elem);
                                              });
}

ENZO_GRAPH_LAUNCH_BOUNDS(256, 4)
ENZO_GRAPH_GLOBAL void enzo_sbc_sib_pack(ENZO_GRAPH_CPTR(enzo::amr::HaloCopyBlock) d_blocks,
                                         ENZO_GRAPH_CPTR(std::int32_t) d_toffs,
                                         ENZO_GRAPH_PTR(enzo::Real) sbuf, std::int32_t nblk,
                                         std::int32_t total_tiles) {
  enzo::graph_kern::dispatch_single_tile<256>(
      d_toffs, nblk, total_tiles, [&](std::int32_t b, std::int32_t elem) noexcept {
        enzo::amr::sib_halo_pack_item(d_blocks, sbuf, b, elem);
      });
}

ENZO_GRAPH_LAUNCH_BOUNDS(256, 4)
ENZO_GRAPH_GLOBAL void enzo_sbc_sib_unpack(ENZO_GRAPH_CPTR(enzo::amr::HaloCopyBlock) d_blocks,
                                           ENZO_GRAPH_CPTR(std::int32_t) d_toffs,
                                           ENZO_GRAPH_CPTR(enzo::Real) sbuf, std::int32_t nblk,
                                           std::int32_t total_tiles) {
  enzo::graph_kern::dispatch_single_tile<256>(
      d_toffs, nblk, total_tiles, [&](std::int32_t b, std::int32_t elem) noexcept {
        enzo::amr::sib_halo_unpack_item(d_blocks, sbuf, b, elem);
      });
}

ENZO_GRAPH_LAUNCH_BOUNDS(256, 4)
ENZO_GRAPH_GLOBAL void enzo_grav_pot_grad(ENZO_GRAPH_CPTR(enzo::accel::GravPotAccelGridDesc) d_pg,
                                          ENZO_GRAPH_CPTR(std::int32_t) d_pt, std::int32_t n_pg,
                                          std::int32_t pt_tiles, enzo::Real a_scale) {
  enzo::graph_kern::dispatch_single_tile<256>(
      d_pt, n_pg, pt_tiles, [&](std::int32_t gidx, std::int32_t idx) noexcept {
        enzo::accel::grav_pot_grad_item(d_pg, gidx, idx, a_scale);
      });
}

ENZO_GRAPH_LAUNCH_BOUNDS(256, 4)
ENZO_GRAPH_GLOBAL void enzo_grav_rad_pres(ENZO_GRAPH_CPTR(enzo::accel::GravRadPresGridDesc) d_rg,
                                          ENZO_GRAPH_CPTR(std::int32_t) d_rt, std::int32_t n_rg,
                                          std::int32_t rt_tiles) {
  enzo::graph_kern::dispatch_single_tile<256>(d_rt, n_rg, rt_tiles,
                                              [&](std::int32_t gidx, std::int32_t idx) noexcept {
                                                enzo::accel::grav_rad_pres_item(d_rg, gidx, idx);
                                              });
}

ENZO_GRAPH_LAUNCH_BOUNDS(256, 4)
ENZO_GRAPH_GLOBAL void enzo_pot_copy_shell(ENZO_GRAPH_CPTR(enzo::grav::PotDestDesc) d_dests,
                                           ENZO_GRAPH_CPTR(enzo::grav::PotOverlapDesc) d_overlaps,
                                           ENZO_GRAPH_CPTR(std::int32_t) d_toffs, std::int32_t nd,
                                           std::int32_t total_tiles, std::int32_t override_do_avg,
                                           std::int32_t do_avg_override) {
  enzo::graph_kern::dispatch_single_tile<256>(
      d_toffs, nd, total_tiles, [&](std::int32_t d, std::int32_t idx) noexcept {
        const enzo::grav::PotDestDesc dd = d_dests[d];
        if (idx >= dd.n_shell) {
          return;
        }
        enzo::grav::apply_pot_boundary_shell_cell<false>(dd, d_overlaps, idx, override_do_avg != 0,
                                                         do_avg_override != 0);
      });
}

#if defined(ENZO_GPU_GRAPH_CUDA)
ENZO_GRAPH_LAUNCH_BOUNDS(256, 4)
ENZO_GRAPH_GLOBAL void enzo_cfl_mesh_min(ENZO_GRAPH_CPTR(enzo::cfl::CflGridDesc) d_descs,
                                         ENZO_GRAPH_CPTR(std::int32_t) d_toffs,
                                         ENZO_GRAPH_PTR(enzo::Real) d_out, std::int32_t n_descs,
                                         std::int32_t total_tiles, enzo::cfl::CflScalarParams sp) {
  ENZO_GRAPH_SHARED enzo::Real smem[256];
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
    enzo::device::atomic_min_positive_real(d_out, blk_min);
  }
}

ENZO_GRAPH_LAUNCH_BOUNDS(256, 4)
ENZO_GRAPH_GLOBAL void enzo_cfl_part_uniform_min(
    ENZO_GRAPH_CPTR(enzo::Real) vx, ENZO_GRAPH_CPTR(enzo::Real) vy, ENZO_GRAPH_CPTR(enzo::Real) vz,
    ENZO_GRAPH_CPTR(int) ptype, ENZO_GRAPH_PTR(enzo::Real) d_out, std::int32_t lvl_begin,
    std::int32_t n_lvl, std::int32_t ndim, std::int32_t deleted_type, enzo::Real dc0,
    enzo::Real dc1, enzo::Real dc2, enzo::Real tiny_v, enzo::Real huge_v) {
  ENZO_GRAPH_SHARED enzo::Real smem[256];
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
    enzo::device::atomic_min_positive_real(d_out, blk_min);
  }
}
#endif

ENZO_GRAPH_LAUNCH_BOUNDS(256, 4)
ENZO_GRAPH_GLOBAL void enzo_pot_pack_faces(ENZO_GRAPH_CPTR(enzo::grav::PotFacePackDesc) d_faces,
                                           ENZO_GRAPH_CPTR(std::int32_t) d_toffs,
                                           ENZO_GRAPH_PTR(enzo::Real) out_buf, std::int32_t n_faces,
                                           std::int32_t total_tiles) {
  enzo::graph_kern::dispatch_single_tile<256>(
      d_toffs, n_faces, total_tiles, [&](std::int32_t fi, std::int32_t idx) noexcept {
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
      });
}

ENZO_GRAPH_LAUNCH_BOUNDS(256, 4)
ENZO_GRAPH_GLOBAL void enzo_sbc_pack_parent_boxes(ENZO_GRAPH_CPTR(enzo::sbc::ParentPackDesc)
                                                      d_descs,
                                                  ENZO_GRAPH_CPTR(std::int32_t) d_toffs,
                                                  ENZO_GRAPH_PTR(enzo::Real) d_send,
                                                  std::int32_t n_items, std::int32_t total_tiles) {
  enzo::graph_kern::dispatch_single_tile<256>(
      d_toffs, n_items, total_tiles, [&](std::int32_t item_idx, std::int32_t lin) noexcept {
        enzo::sbc::pack_parent_box_item(d_descs, d_send, item_idx, lin);
      });
}

#endif  // ENZO_GRAPH_KERNELS_DIRECT_KERNELS_SBC_GRAV_H_
