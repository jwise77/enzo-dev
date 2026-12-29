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

ENZO_BEGIN_DECLARE_TARGET

#if defined(__clang__) || defined(__GNUC__)
#define ENZO_PART_ALWAYS_INLINE [[gnu::always_inline]] ENZO_HD inline
#else
#define ENZO_PART_ALWAYS_INLINE ENZO_HD inline
#endif

// Symplectic kick-drift-kick update across `rank` axes (1..3) in place.
ENZO_PART_ALWAYS_INLINE void advance_particle_kdk_nd(
    Coord *px, Coord *py, Coord *pz, Real *vx, Real *vy, Real *vz, const Real *ax, const Real *ay,
    const Real *az, int p, int rank, bool has_accel, bool comoving, Real half_dt, Real pos_coef,
    Coord coef1, Coord coef2) noexcept {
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

ENZO_PART_ALWAYS_INLINE void sf_eval_batch_filter_cell(const StarCandidateBatchGridPOD *d_grids,
                                                       const SubgridBoxPOD *d_subs,
                                                       std::uint8_t *d_flags, std::int32_t gi,
                                                       std::int32_t c) noexcept {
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
  if (rho >= gd.rho_thresh &&
      !sf_cell_in_subgrids(i, j, k, d_subs, gd.sub_start, gd.sub_start + gd.sub_count)) {
    const bool pass = !gd.check_div || sf_cell_converging(gd.bslab, fs, idx, gd.dim0, gd.dim1,
                                                          gd.f_vx, gd.f_vy, gd.f_vz,
                                                          gd.is_zeus != 0);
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

#undef ENZO_PART_ALWAYS_INLINE

ENZO_END_DECLARE_TARGET

}  // namespace enzo::part_dev

#endif  // ENZO_GRAPH_PARTICLE_STAR_DEVICE_KERNELS_H_
