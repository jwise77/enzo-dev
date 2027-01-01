/***********************************************************************
/
/  SINGLE-SOURCE CPU/GPU PARTICLE & STAR-FILTER KERNEL PRIMITIVES
/
/  PURPOSE:
/    Pure-POD descriptors and single-source device helpers shared
/    verbatim between:
/      - `particles/RankParticleKernels.C` (OpenMP/CPU)
/      - `particles/RankParticleDeviceOps.C` (OpenMP/CPU)
/      - `star/Grid_StarFormationDevice.C` (OpenMP/CPU)
/      - `graph/EnzoGraphKernels_SBC_Impl.h` (CUDA / HIP / Level Zero)
/
************************************************************************/

#ifndef ENZO_GRAPH_PARTICLE_STAR_DEVICE_KERNELS_H_
#define ENZO_GRAPH_PARTICLE_STAR_DEVICE_KERNELS_H_

#if !defined(ENZO_GPU_GRAPH_DEVICE)
#include <cstddef>
#include <cstdint>
#endif

#include "EnzoBoxGeometry.h"
#include "EnzoCICPrimitives.h"
#include "EnzoDeviceIntrinsics.h"
#include "EnzoTarget.h"
#include "EnzoTypes.h"

namespace enzo::part_dev {

struct AdvGridParamPOD {
  Coord coef1;
  Coord coef2;
  Real half_dt;
  Real pos_coef;
  std::uint8_t has_accel;
  std::uint8_t comoving;
  std::uint8_t valid;
  std::uint8_t pad;
};

struct DepSourceGridDescPOD {
  Real *d_field;
  enzo::cic::DepositParams dp;
};

struct PmffRankGridDescPOD {
  Real *d_pmff;
  std::uint32_t *d_bits;
  enzo::cic::DepositParams dp;
  int gsize;
  int nwords;
  int orig_loc_idx;
  int valid;
};

ENZO_HD inline void pmff_dep_rank_item(int i, int lvl_begin, int g_first, int num_store_lvl_grids,
                                       int deleted_type, const Coord *px, const Coord *py,
                                       const Coord *pz, const Real *pm, const int *ptype,
                                       const int *pgidx,
                                       const PmffRankGridDescPOD *d_descs) noexcept {
  const int p = lvl_begin + i;
  if (ptype[p] == deleted_type) {
    return;
  }
  const int rel = pgidx[p] - g_first;
  if (rel < 0 || rel >= num_store_lvl_grids) {
    return;
  }
  const PmffRankGridDescPOD gd = d_descs[rel];
  if (!gd.valid || gd.d_pmff == nullptr) {
    return;
  }
  enzo::cic::deposit_particle_nd<true>(px[p], py[p], pz[p], Real(0.0), Real(0.0), Real(0.0), pm[p],
                                       gd.dp, gd.d_pmff);
}

ENZO_HD inline void pmff_thresh_bits_item(const PmffRankGridDescPOD *d_descs, std::int32_t *d_any,
                                          Real thresh4, std::int32_t rel_idx,
                                          std::int32_t widx_i32) noexcept {
  const PmffRankGridDescPOD gd = d_descs[rel_idx];
  const int widx = static_cast<int>(widx_i32);
  if (gd.valid && widx < gd.nwords) {
    const int c0 = widx << 5;
    const int rem = gd.gsize - c0;
    const int cnt = (rem < 32) ? rem : 32;
    std::uint32_t mask = 0u;
    for (int b = 0; b < cnt; ++b) {
      if (gd.d_pmff[c0 + b] > thresh4) {
        mask |= (1u << b);
      }
    }
    gd.d_bits[widx] = mask;
    if (mask != 0u) {
      d_any[rel_idx] = 1;
    }
  }
}

struct ZeroGmfpDescPOD {
  Real *ptr;
  int n_elems;
};

struct AccGatherGridDescPOD {
  const Real *ax_f;
  const Real *ay_f;
  const Real *az_f;
  Coord le0;
  Coord le1;
  Coord le2;
  Coord inv_dx;
  Real half_coef;
  int dim0;
  int dim1;
  int dim2;
  int rank;
  int valid;
};

struct SpecialStarStatePOD {
  Coord pos[3];
  Real vel[3];
  Real mass;
  Real attr[3];
  int num_attrs;
  int valid;
};

struct SubgridBoxPOD {
  std::int32_t is0 = 0, ie0 = -1;
  std::int32_t is1 = 0, ie1 = -1;
  std::int32_t is2 = 0, ie2 = -1;
};

struct StarCandidateBatchGridPOD {
  const enzo::Real *bslab = nullptr;
  std::size_t fstride = 0;
  std::int32_t dim0 = 0, dim1 = 0, dim2 = 0;
  std::int32_t gs0 = 0, ge0 = 0;
  std::int32_t gs1 = 0, ge1 = 0;
  std::int32_t gs2 = 0, ge2 = 0;
  std::int32_t sub_start = 0, sub_count = 0;
  std::int16_t f_dens = -1;
  std::int16_t f_vx = -1, f_vy = -1, f_vz = -1;
  std::uint8_t check_div = 1;
  std::uint8_t is_zeus = 0;
  enzo::Real rho_thresh = enzo::Real(0);
};

// Binary-compatible POD mirror of `enzo::batch::BatchTile` (verified via static_assert).
struct StarFilterTilePOD {
  std::int32_t item_idx = 0;
  std::int64_t elem_start = 0;
};

// Binary-compatible POD mirror of `rebin_detail::NonDmSlotPOD` (verified via static_assert).
struct RebinNonDmSlotPOD {
  Coord pos[3];
  Real vel[3];
  PINT id;
  int dst;
  int type;
};

struct RebinPermuteArgs {
  const int *d_stage_a;
  const Real *d_ms;
  Coord *d_px;
  Coord *d_py;
  Coord *d_pz;
  PINT *d_id;
  Real *d_vx;
  Real *d_vy;
  Real *d_vz;
  Real *d_m;
  int *d_tp;
  Real *d_a0;
  Real *d_a1;
  Real *d_a2;
  Real *d_a3;
  Real *d_a4;
  Real *d_a5;
  Real *d_a6;
  Coord *t_px;
  Coord *t_py;
  Coord *t_pz;
  PINT *t_id;
  Real *t_vx;
  Real *t_vy;
  Real *t_vz;
  Real *t_m;
  int *t_tp;
  Real *t_a0;
  Real *t_a1;
  Real *t_a2;
  Real *t_a3;
  Real *t_a4;
  Real *t_a5;
  Real *t_a6;
  int *d_ndm_cnt;
  RebinNonDmSlotPOD *d_ndm_inl;
  const int *d_ro;
  const std::int8_t *d_gl;
  int *d_lg_dst;
  std::int8_t *d_lv_dst;
  int n_new;
  int n_old;
  int ndim;
  int nattr;
  int ng_suf;
  int pref_g;
  int dm_type;
  int ndm_cap;
  const char *d_rw_bytes;
  int wire_stride;
  int wire_off_vel;
  int wire_off_attr;
  int wire_off_mass;
  int wire_off_id;
  int wire_off_type;
};

ENZO_BEGIN_DECLARE_TARGET

#if defined(__clang__) || defined(__GNUC__)
#define ENZO_PART_ALWAYS_INLINE [[gnu::always_inline]] ENZO_HD inline
#else
#define ENZO_PART_ALWAYS_INLINE ENZO_HD inline
#endif

// Symplectic kick-drift-kick update across `rank` axes (1..3) in place.
ENZO_PART_ALWAYS_INLINE void advance_particle_kdk_nd(Coord *px, Coord *py, Coord *pz, Real *vx,
                                                     Real *vy, Real *vz, const Real *ax,
                                                     const Real *ay, const Real *az, int p,
                                                     int rank, bool has_accel, bool comoving,
                                                     Real half_dt, Real pos_coef, Coord coef1,
                                                     Coord coef2) noexcept {
  auto step_axis = [&](Coord &pos, Real &vel, Real acc) noexcept {
    if (!has_accel) {
      pos += vel * pos_coef;
      return;
    }
    if (comoving) {
      const Real v_half = static_cast<Real>((coef1 * vel + acc * half_dt) * coef2);
      pos += v_half * pos_coef;
      vel = static_cast<Real>((coef1 * v_half + acc * half_dt) * coef2);
    } else {
      const Real v_half = vel + acc * half_dt;
      pos += v_half * pos_coef;
      vel = v_half + acc * half_dt;
    }
  };

  step_axis(px[p], vx[p], (has_accel && ax != nullptr) ? ax[p] : Real(0));
  if (rank > 1 && py != nullptr && vy != nullptr) {
    step_axis(py[p], vy[p], (has_accel && ay != nullptr) ? ay[p] : Real(0));
  }
  if (rank > 2 && pz != nullptr && vz != nullptr) {
    step_axis(pz[p], vz[p], (has_accel && az != nullptr) ? az[p] : Real(0));
  }
}

// CIC acceleration gather at time-centered position `pos + half_coef * vel`.
ENZO_PART_ALWAYS_INLINE void gather_cic_nd_vec(Coord px, Coord py, Coord pz, Real vx, Real vy,
                                               Real vz, const AccGatherGridDescPOD &gd, Real *pax,
                                               Real *pay, Real *paz, int p) noexcept {
  if (gd.rank == 3) {
    enzo::cic::gather_cic_3d_vec3(px, py, pz, vx, vy, vz, gd.half_coef, gd.le0, gd.le1, gd.le2,
                                  gd.inv_dx, gd.dim0, gd.dim1, gd.dim2, gd.ax_f, gd.ay_f, gd.az_f,
                                  pax[p], pay[p], paz[p]);
    return;
  }

  const Coord half = Coord(0.5001);
  const Coord edge0 = Coord(gd.dim0) - half;
  const Coord xp = enzo::cic::cic_min(
      enzo::cic::cic_max((px + static_cast<Coord>(gd.half_coef * vx) - gd.le0) * gd.inv_dx, half),
      edge0);
  int i1 = 0;
  Real dx = Real(1.0);
  enzo::cic::cic_index_and_weight(xp, Coord(0.5), Coord(1.0), gd.dim0, i1, dx);
  const Real om_dx = Real(1.0) - dx;
  const int i_step = (gd.dim0 > 1) ? 1 : 0;

  if (gd.rank == 1) {
    pax[p] = gd.ax_f[i1] * dx + gd.ax_f[i1 + i_step] * om_dx;
    return;
  }

  const Coord edge1 = Coord(gd.dim1) - half;
  const Coord yp = enzo::cic::cic_min(
      enzo::cic::cic_max((py + static_cast<Coord>(gd.half_coef * vy) - gd.le1) * gd.inv_dx, half),
      edge1);
  int j1 = 0;
  Real dy = Real(1.0);
  enzo::cic::cic_index_and_weight(yp, Coord(0.5), Coord(1.0), gd.dim1, j1, dy);
  const Real om_dy = Real(1.0) - dy;
  const int j_step = (gd.dim1 > 1) ? gd.dim0 : 0;
  const int c00 = j1 * gd.dim0 + i1;
  const int c01 = c00 + j_step;

  pax[p] = (gd.ax_f[c00] * dx + gd.ax_f[c00 + i_step] * om_dx) * dy +
           (gd.ax_f[c01] * dx + gd.ax_f[c01 + i_step] * om_dx) * om_dy;
  if (pay != nullptr && gd.ay_f != nullptr) {
    pay[p] = (gd.ay_f[c00] * dx + gd.ay_f[c00 + i_step] * om_dx) * dy +
             (gd.ay_f[c01] * dx + gd.ay_f[c01 + i_step] * om_dx) * om_dy;
  }
}

ENZO_PART_ALWAYS_INLINE bool sf_cell_in_subgrids(std::int32_t i, std::int32_t j, std::int32_t k,
                                                 const SubgridBoxPOD *subs, std::int32_t sub_start,
                                                 std::int32_t sub_end) noexcept {
  for (std::int32_t s = sub_start; s < sub_end; ++s) {
    const SubgridBoxPOD b = subs[s];
    if (i >= b.is0 && i <= b.ie0 && j >= b.is1 && j <= b.ie1 && k >= b.is2 && k <= b.ie2) {
      return true;
    }
  }
  return false;
}

ENZO_PART_ALWAYS_INLINE void sf_velocity_diffs(const enzo::Real *bslab, std::int64_t fs,
                                               std::int32_t idx, std::int32_t dim0,
                                               std::int32_t dim1, std::int16_t f_vx,
                                               std::int16_t f_vy, std::int16_t f_vz, bool is_zeus,
                                               enzo::Real &dvx, enzo::Real &dvy, enzo::Real &dvz,
                                               enzo::Real &div) noexcept {
  const std::int32_t off_y = dim0;
  const std::int32_t off_z = dim0 * dim1;
  const enzo::Real *f_vx_p = bslab + static_cast<std::int64_t>(f_vx) * fs;
  const enzo::Real *f_vy_p = (f_vy >= 0) ? (bslab + static_cast<std::int64_t>(f_vy) * fs) : f_vx_p;
  const enzo::Real *f_vz_p = (f_vz >= 0) ? (bslab + static_cast<std::int64_t>(f_vz) * fs) : f_vx_p;
  if (is_zeus) {
    dvx = f_vx_p[idx + 1] - f_vx_p[idx];
    dvy = f_vy_p[idx + off_y] - f_vy_p[idx];
    dvz = f_vz_p[idx + off_z] - f_vz_p[idx];
  } else {
    dvx = f_vx_p[idx + 1] - f_vx_p[idx - 1];
    dvy = f_vy_p[idx + off_y] - f_vy_p[idx - off_y];
    dvz = f_vz_p[idx + off_z] - f_vz_p[idx - off_z];
  }
  div = dvx + dvy + dvz;
}

ENZO_PART_ALWAYS_INLINE bool sf_cell_converging(const enzo::Real *bslab, std::int64_t fs,
                                                std::int32_t idx, std::int32_t dim0,
                                                std::int32_t dim1, std::int16_t f_vx,
                                                std::int16_t f_vy, std::int16_t f_vz,
                                                bool is_zeus) noexcept {
  if (f_vx < 0 || f_vy < 0 || f_vz < 0) {
    return true;
  }
  enzo::Real dvx = enzo::Real(0), dvy = enzo::Real(0), dvz = enzo::Real(0), div = enzo::Real(0);
  sf_velocity_diffs(bslab, fs, idx, dim0, dim1, f_vx, f_vy, f_vz, is_zeus, dvx, dvy, dvz, div);
  return div < enzo::Real(0);
}

ENZO_PART_ALWAYS_INLINE void sf_eval_batch_filter_cell(
    const StarCandidateBatchGridPOD *d_grids, const SubgridBoxPOD *d_subs, std::uint8_t *d_flags,
    std::int32_t gi, std::int32_t c, enzo::Real rho_thresh_override = enzo::Real(-1.0),
    std::int32_t check_div_override = -1) noexcept {
  const StarCandidateBatchGridPOD gd = d_grids[gi];
  const std::int32_t nx = gd.ge0 - gd.gs0 + 1;
  const std::int32_t ny = gd.ge1 - gd.gs1 + 1;
  const std::int32_t nz = gd.ge2 - gd.gs2 + 1;
  const std::int32_t nact = nx * ny * nz;
  if (c >= nact) {
    return;
  }
  std::int32_t ii = 0, jj = 0, kk = 0;
  enzo::geo::unflatten_3d_plane(c, nx, nx * ny, ii, jj, kk);
  const std::int32_t i = ii + gd.gs0;
  const std::int32_t j = jj + gd.gs1;
  const std::int32_t k = kk + gd.gs2;

  const std::int64_t fs = static_cast<std::int64_t>(gd.fstride);
  const std::int32_t idx = (k * gd.dim1 + j) * gd.dim0 + i;
  const enzo::Real rho = gd.bslab[static_cast<std::int64_t>(gd.f_dens) * fs + idx];
  const enzo::Real eff_rho_thresh = (check_div_override >= 0) ? rho_thresh_override : gd.rho_thresh;
  const std::int32_t eff_check_div = (check_div_override >= 0) ? check_div_override : gd.check_div;
  if (rho >= eff_rho_thresh &&
      !sf_cell_in_subgrids(i, j, k, d_subs, gd.sub_start, gd.sub_start + gd.sub_count)) {
    const bool pass =
        !eff_check_div || sf_cell_converging(gd.bslab, fs, idx, gd.dim0, gd.dim1, gd.f_vx, gd.f_vy,
                                             gd.f_vz, gd.is_zeus != 0);
    if (pass) {
      d_flags[gi] = 1;
    }
  }
}

ENZO_PART_ALWAYS_INLINE void gather_special_star_state_item(
    int s, int nattr, const Coord *px, const Coord *py, const Coord *pz, const Real *vx,
    const Real *vy, const Real *vz, const Real *d_mass, const Real *a0, const Real *a1,
    const Real *a2, SpecialStarStatePOD &out) noexcept {
  SpecialStarStatePOD r{};
  r.pos[0] = (px != nullptr) ? px[s] : Coord(0);
  r.pos[1] = (py != nullptr) ? py[s] : Coord(0);
  r.pos[2] = (pz != nullptr) ? pz[s] : Coord(0);
  r.vel[0] = (vx != nullptr) ? vx[s] : Real(0);
  r.vel[1] = (vy != nullptr) ? vy[s] : Real(0);
  r.vel[2] = (vz != nullptr) ? vz[s] : Real(0);
  r.mass = (d_mass != nullptr) ? d_mass[s] : Real(0);
  r.attr[0] = (a0 != nullptr) ? a0[s] : Real(0);
  r.attr[1] = (a1 != nullptr) ? a1[s] : Real(0);
  r.attr[2] = (a2 != nullptr) ? a2[s] : Real(0);
  r.num_attrs = nattr;
  r.valid = 1;
  out = r;
}

// Single-source gather pass for particle rebinning: gathers local SoA channels
// (`item < n_old`) and optional cross-rank `ParticleWirePOD` records (`item >= n_old`)
// according to `d_stage_a`, applies mass scaling `d_ms`, and records non-DM slots.
ENZO_PART_ALWAYS_INLINE void rebin_gather_local_item(const RebinPermuteArgs &a, int dst) noexcept {
  if (dst < 0 || dst >= a.n_new) {
    return;
  }
  const int item = a.d_stage_a[dst];
  Coord px_v = Coord(0);
  Coord py_v = Coord(0);
  Coord pz_v = Coord(0);
  PINT id_v = 0;
  Real vx_v = Real(0);
  Real vy_v = Real(0);
  Real vz_v = Real(0);
  int tp_v = a.dm_type;
  if (item < a.n_old || a.d_rw_bytes == nullptr) {
    px_v = a.d_px[item];
    a.t_px[dst] = px_v;
    if (a.ndim > 1 && a.d_py != nullptr) {
      py_v = a.d_py[item];
      a.t_py[dst] = py_v;
    }
    if (a.ndim > 2 && a.d_pz != nullptr) {
      pz_v = a.d_pz[item];
      a.t_pz[dst] = pz_v;
    }
    id_v = a.d_id[item];
    a.t_id[dst] = id_v;
    vx_v = a.d_vx[item];
    a.t_vx[dst] = vx_v;
    if (a.ndim > 1 && a.d_vy != nullptr) {
      vy_v = a.d_vy[item];
      a.t_vy[dst] = vy_v;
    }
    if (a.ndim > 2 && a.d_vz != nullptr) {
      vz_v = a.d_vz[item];
      a.t_vz[dst] = vz_v;
    }
    a.t_m[dst] = a.d_m[item] * a.d_ms[item];
    tp_v = a.d_tp[item];
    a.t_tp[dst] = tp_v;
    if (a.nattr > 0 && a.d_a0 != nullptr) {
      a.t_a0[dst] = a.d_a0[item];
    }
    if (a.nattr > 1 && a.d_a1 != nullptr) {
      a.t_a1[dst] = a.d_a1[item];
    }
    if (a.nattr > 2 && a.d_a2 != nullptr) {
      a.t_a2[dst] = a.d_a2[item];
    }
    if (a.nattr > 3 && a.d_a3 != nullptr) {
      a.t_a3[dst] = a.d_a3[item];
    }
    if (a.nattr > 4 && a.d_a4 != nullptr) {
      a.t_a4[dst] = a.d_a4[item];
    }
    if (a.nattr > 5 && a.d_a5 != nullptr) {
      a.t_a5[dst] = a.d_a5[item];
    }
    if (a.nattr > 6 && a.d_a6 != nullptr) {
      a.t_a6[dst] = a.d_a6[item];
    }
  } else {
    const char *wb = a.d_rw_bytes + static_cast<std::size_t>(item - a.n_old) *
                                        static_cast<std::size_t>(a.wire_stride);
    const Coord *wpos = reinterpret_cast<const Coord *>(wb);
    const Real *wvel = reinterpret_cast<const Real *>(wb + a.wire_off_vel);
    const Real *wattr = reinterpret_cast<const Real *>(wb + a.wire_off_attr);
    const Real wmass = *reinterpret_cast<const Real *>(wb + a.wire_off_mass);
    id_v = *reinterpret_cast<const PINT *>(wb + a.wire_off_id);
    tp_v = *reinterpret_cast<const int *>(wb + a.wire_off_type);
    px_v = wpos[0];
    a.t_px[dst] = px_v;
    if (a.ndim > 1 && a.t_py != nullptr) {
      py_v = wpos[1];
      a.t_py[dst] = py_v;
    }
    if (a.ndim > 2 && a.t_pz != nullptr) {
      pz_v = wpos[2];
      a.t_pz[dst] = pz_v;
    }
    a.t_id[dst] = id_v;
    vx_v = wvel[0];
    a.t_vx[dst] = vx_v;
    if (a.ndim > 1 && a.t_vy != nullptr) {
      vy_v = wvel[1];
      a.t_vy[dst] = vy_v;
    }
    if (a.ndim > 2 && a.t_vz != nullptr) {
      vz_v = wvel[2];
      a.t_vz[dst] = vz_v;
    }
    a.t_m[dst] = wmass;
    a.t_tp[dst] = tp_v;
    if (a.nattr > 0 && a.t_a0 != nullptr) {
      a.t_a0[dst] = wattr[0];
    }
    if (a.nattr > 1 && a.t_a1 != nullptr) {
      a.t_a1[dst] = wattr[1];
    }
    if (a.nattr > 2 && a.t_a2 != nullptr) {
      a.t_a2[dst] = wattr[2];
    }
    if (a.nattr > 3 && a.t_a3 != nullptr) {
      a.t_a3[dst] = wattr[3];
    }
    if (a.nattr > 4 && a.t_a4 != nullptr) {
      a.t_a4[dst] = wattr[4];
    }
    if (a.nattr > 5 && a.t_a5 != nullptr) {
      a.t_a5[dst] = wattr[5];
    }
    if (a.nattr > 6 && a.t_a6 != nullptr) {
      a.t_a6[dst] = wattr[6];
    }
  }
  if (tp_v != a.dm_type) {
    const int slot_out = enzo::device::atomic_fetch_add_i32(a.d_ndm_cnt, 1);
    if (slot_out < a.ndm_cap) {
      RebinNonDmSlotPOD e{};
      e.pos[0] = px_v;
      e.pos[1] = py_v;
      e.pos[2] = pz_v;
      e.vel[0] = vx_v;
      e.vel[1] = vy_v;
      e.vel[2] = vz_v;
      e.id = id_v;
      e.dst = dst;
      e.type = tp_v;
      a.d_ndm_inl[slot_out] = e;
    }
  }
}

// Single-source writeback pass for particle rebinning: copies gathered temp channels
// back to SoA slabs and stamps `(local_grid_idx, level)` via binary search over `d_ro`.
ENZO_PART_ALWAYS_INLINE void rebin_writeback_item(const RebinPermuteArgs &a, int i) noexcept {
  if (i < 0 || i >= a.n_new) {
    return;
  }
  a.d_px[i] = a.t_px[i];
  if (a.ndim > 1 && a.d_py != nullptr) {
    a.d_py[i] = a.t_py[i];
  }
  if (a.ndim > 2 && a.d_pz != nullptr) {
    a.d_pz[i] = a.t_pz[i];
  }
  a.d_id[i] = a.t_id[i];
  a.d_vx[i] = a.t_vx[i];
  if (a.ndim > 1 && a.d_vy != nullptr) {
    a.d_vy[i] = a.t_vy[i];
  }
  if (a.ndim > 2 && a.d_vz != nullptr) {
    a.d_vz[i] = a.t_vz[i];
  }
  a.d_m[i] = a.t_m[i];
  a.d_tp[i] = a.t_tp[i];
  if (a.nattr > 0 && a.d_a0 != nullptr) {
    a.d_a0[i] = a.t_a0[i];
  }
  if (a.nattr > 1 && a.d_a1 != nullptr) {
    a.d_a1[i] = a.t_a1[i];
  }
  if (a.nattr > 2 && a.d_a2 != nullptr) {
    a.d_a2[i] = a.t_a2[i];
  }
  if (a.nattr > 3 && a.d_a3 != nullptr) {
    a.d_a3[i] = a.t_a3[i];
  }
  if (a.nattr > 4 && a.d_a4 != nullptr) {
    a.d_a4[i] = a.t_a4[i];
  }
  if (a.nattr > 5 && a.d_a5 != nullptr) {
    a.d_a5[i] = a.t_a5[i];
  }
  if (a.nattr > 6 && a.d_a6 != nullptr) {
    a.d_a6[i] = a.t_a6[i];
  }
  int lo = 0;
  int hi = a.ng_suf;
  while (lo + 1 < hi) {
    const int mid = lo + ((hi - lo) >> 1);
    if (a.d_ro[mid] <= i) {
      lo = mid;
    } else {
      hi = mid;
    }
  }
  a.d_lg_dst[i] = a.pref_g + lo;
  a.d_lv_dst[i] = a.d_gl[lo];
}

struct PendingMirrorPatchPOD {
  Coord pos[3];
  Real vel[3];
  Real mass;
  Real attr[3];
  int slot;
  int type;
};

struct SparseScatterEntryPOD {
  Real *d_dst;
  Real val;
  int idx;
  int pad;
};

ENZO_PART_ALWAYS_INLINE void apply_single_mirror_patch(const PendingMirrorPatchPOD &p, int ndim,
                                                       int nattr, Coord *d_px, Coord *d_py,
                                                       Coord *d_pz, Real *d_vx, Real *d_vy,
                                                       Real *d_vz, Real *d_mass, int *d_type,
                                                       Real *d_a0, Real *d_a1,
                                                       Real *d_a2) noexcept {
  const int s = p.slot;
  if (s < 0) {
    return;
  }
  if (d_px != nullptr && ndim > 0) {
    d_px[s] = p.pos[0];
  }
  if (d_py != nullptr && ndim > 1) {
    d_py[s] = p.pos[1];
  }
  if (d_pz != nullptr && ndim > 2) {
    d_pz[s] = p.pos[2];
  }
  if (d_vx != nullptr && ndim > 0) {
    d_vx[s] = p.vel[0];
  }
  if (d_vy != nullptr && ndim > 1) {
    d_vy[s] = p.vel[1];
  }
  if (d_vz != nullptr && ndim > 2) {
    d_vz[s] = p.vel[2];
  }
  if (d_mass != nullptr) {
    d_mass[s] = p.mass;
  }
  if (d_type != nullptr) {
    d_type[s] = p.type;
  }
  if (d_a0 != nullptr && nattr > 0) {
    d_a0[s] = p.attr[0];
  }
  if (d_a1 != nullptr && nattr > 1) {
    d_a1[s] = p.attr[1];
  }
  if (d_a2 != nullptr && nattr > 2) {
    d_a2[s] = p.attr[2];
  }
}

ENZO_PART_ALWAYS_INLINE void part_sparse_scatter_item(const SparseScatterEntryPOD *d_entries,
                                                      int n_entries, int i) noexcept {
  if (i < 0 || i >= n_entries) {
    return;
  }
  const SparseScatterEntryPOD e = d_entries[i];
  if (e.d_dst == nullptr) {
    return;
  }
  enzo::cic::add_to_mesh<true>(e.d_dst, e.idx, e.val);
}

#undef ENZO_PART_ALWAYS_INLINE

ENZO_END_DECLARE_TARGET

}  // namespace enzo::part_dev

#endif  // ENZO_GRAPH_PARTICLE_STAR_DEVICE_KERNELS_H_
