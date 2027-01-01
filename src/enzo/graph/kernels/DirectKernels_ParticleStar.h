/***********************************************************************
/
/  DIRECT GPU KERNELS: PARTICLES, STAR FILTERING, PMFF, & SPHERE FEEDBACK
/
/  PURPOSE:
/    Thin vendor-neutral GPU entry points for KDK particle advance, CIC
/    acceleration gather, GMFP zeroing, particle mass deposition, PMFF
/    flagging bitmasks, star-formation candidate filtering/gathering,
/    and distributed spherical source feedback sub-bricks.
/
************************************************************************/

#ifndef ENZO_GRAPH_KERNELS_DIRECT_KERNELS_PARTICLE_STAR_H_
#define ENZO_GRAPH_KERNELS_DIRECT_KERNELS_PARTICLE_STAR_H_

#include "graph/EnzoGraphKernelCompat.h"
#include "graph/GraphKernelUtils.h"
#include "graph/ParticleStarDeviceKernels.h"
#include "particles/DistributedSphereDeviceKernels.h"

ENZO_GRAPH_LAUNCH_BOUNDS(256, 4)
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
  enzo::part_dev::advance_particle_kdk_nd(px, py, pz, vx, vy, vz, ax, ay, az, p, ndim, has_acc != 0,
                                          comov != 0, hdt, pcoef, c1, c2);
}

ENZO_GRAPH_LAUNCH_BOUNDS(256, 4)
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

ENZO_GRAPH_LAUNCH_BOUNDS(256, 4)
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

ENZO_GRAPH_LAUNCH_BOUNDS(256, 4)
ENZO_GRAPH_GLOBAL void enzo_part_zero_gmfp(ENZO_GRAPH_CPTR(enzo::part_dev::ZeroGmfpDescPOD) d_zd,
                                           ENZO_GRAPH_CPTR(std::int32_t) d_toffs,
                                           std::int32_t n_descs, std::int32_t total_tiles) {
  enzo::graph_kern::dispatch_single_tile<256>(d_toffs, n_descs, total_tiles,
                                              [&](std::int32_t di, std::int32_t idx) noexcept {
                                                const enzo::part_dev::ZeroGmfpDescPOD zd = d_zd[di];
                                                if (idx < zd.n_elems) {
                                                  zd.ptr[idx] = enzo::Real(0.0);
                                                }
                                              });
}

ENZO_GRAPH_LAUNCH_BOUNDS(256, 4)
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

ENZO_GRAPH_LAUNCH_BOUNDS(256, 4)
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

ENZO_GRAPH_LAUNCH_BOUNDS(128, 8)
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

ENZO_GRAPH_LAUNCH_BOUNDS(256, 4)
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

ENZO_GRAPH_LAUNCH_BOUNDS(256, 4)
ENZO_GRAPH_GLOBAL void enzo_pmff_thresh_bits(
    ENZO_GRAPH_CPTR(enzo::part_dev::StarFilterTilePOD) d_wt, std::int32_t ntiles,
    ENZO_GRAPH_CPTR(enzo::part_dev::PmffRankGridDescPOD) d_descs,
    ENZO_GRAPH_PTR(std::int32_t) d_any, enzo::Real thresh4) {
  const std::int32_t tile_id = static_cast<std::int32_t>(ENZO_GRAPH_BID_X());
  if (tile_id >= ntiles) {
    return;
  }
  const enzo::part_dev::StarFilterTilePOD t = d_wt[tile_id];
  const std::int32_t widx =
      static_cast<std::int32_t>(t.elem_start) + static_cast<std::int32_t>(ENZO_GRAPH_LID_X());
  enzo::part_dev::pmff_thresh_bits_item(d_descs, d_any, thresh4, t.item_idx, widx);
}

ENZO_GRAPH_LAUNCH_BOUNDS(256, 4)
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

ENZO_GRAPH_LAUNCH_BOUNDS(128, 4)
ENZO_GRAPH_GLOBAL void enzo_dse_radial_shell(
    ENZO_GRAPH_CPTR(enzo::particles::GpuRadialTaskPOD) d_tasks,
    ENZO_GRAPH_CPTR(enzo::particles::RadialCoverBoxPOD) d_covers,
    ENZO_GRAPH_CPTR(std::int32_t) d_toffs,
    ENZO_GRAPH_PTR(enzo::particles::RadialShellHistogram) d_hists, std::int32_t n_tasks,
    std::int32_t total_tiles, std::int32_t ndim, enzo::Coord dw0, enzo::Coord dw1, enzo::Coord dw2,
    std::int32_t p0, std::int32_t p1, std::int32_t p2) {
  enzo::graph_kern::dispatch_single_tile<128>(
      d_toffs, n_tasks, total_tiles, [&](std::int32_t t_idx, std::int32_t loc) noexcept {
        enzo::particles::dse_detail::dse_radial_shell_item(d_tasks, d_covers, d_hists, ndim, dw0,
                                                           dw1, dw2, p0, p1, p2, t_idx, loc);
      });
}

ENZO_GRAPH_LAUNCH_BOUNDS(256, 4)
ENZO_GRAPH_GLOBAL void enzo_part_sparse_scatter(
    ENZO_GRAPH_CPTR(enzo::part_dev::SparseScatterEntryPOD) d_entries, std::int32_t n_entries) {
  const std::int32_t i = static_cast<std::int32_t>(ENZO_GRAPH_GID_X());
  enzo::part_dev::part_sparse_scatter_item(d_entries, n_entries, i);
}

ENZO_GRAPH_LAUNCH_BOUNDS(256, 4)
ENZO_GRAPH_GLOBAL void enzo_part_apply_mirror_patches(
    ENZO_GRAPH_CPTR(enzo::part_dev::PendingMirrorPatchPOD) d_patches, std::int32_t n_patches,
    std::int32_t ndim, std::int32_t nattr, ENZO_GRAPH_PTR(enzo::Coord) d_px,
    ENZO_GRAPH_PTR(enzo::Coord) d_py, ENZO_GRAPH_PTR(enzo::Coord) d_pz,
    ENZO_GRAPH_PTR(enzo::Real) d_vx, ENZO_GRAPH_PTR(enzo::Real) d_vy,
    ENZO_GRAPH_PTR(enzo::Real) d_vz, ENZO_GRAPH_PTR(enzo::Real) d_mass, ENZO_GRAPH_PTR(int) d_type,
    ENZO_GRAPH_PTR(enzo::Real) d_a0, ENZO_GRAPH_PTR(enzo::Real) d_a1,
    ENZO_GRAPH_PTR(enzo::Real) d_a2) {
  const std::int32_t i = static_cast<std::int32_t>(ENZO_GRAPH_GID_X());
  if (i >= n_patches) {
    return;
  }
  enzo::part_dev::apply_single_mirror_patch(d_patches[i], ndim, nattr, d_px, d_py, d_pz, d_vx, d_vy,
                                            d_vz, d_mass, d_type, d_a0, d_a1, d_a2);
}

#endif  // ENZO_GRAPH_KERNELS_DIRECT_KERNELS_PARTICLE_STAR_H_
