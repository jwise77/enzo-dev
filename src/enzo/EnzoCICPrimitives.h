/***********************************************************************
/
/  SINGLE-SOURCE CPU/GPU CLOUD-IN-CELL (CIC) & NGP PARTICLE PRIMITIVES
/
/  PURPOSE:
/    Provides target-offloadable single-source CIC/NGP deposit and
/    trilinear gather kernels shared between CPU thread-privatized
/    deposition and GPU hardware-atomic deposition, matching Enzo's
/    exact cic_deposit.F and fused CIC acceleration conventions.
/
************************************************************************/

#ifndef ENZO_CIC_PRIMITIVES_H_
#define ENZO_CIC_PRIMITIVES_H_

#include "EnzoOpenMP.h"
#include "EnzoPhysConstants.h"
#include "EnzoTarget.h"
#include "EnzoTraits.h"
#include "EnzoTypes.h"
#include "macros_and_parameters.h"

namespace enzo::cic {

struct DepositParams {
  Eint rank = 3;
  Eint dim0 = 1;
  Eint dim1 = 1;
  Eint dim2 = 1;
  FLOAT left0 = FLOAT(0.0);
  FLOAT left1 = FLOAT(0.0);
  FLOAT left2 = FLOAT(0.0);
  FLOAT inv_cellsize = FLOAT(1.0);
  FLOAT refine = FLOAT(1.0);
  FLOAT half = FLOAT(0.5001);
  FLOAT shift = FLOAT(0.5);
  FLOAT edge0 = FLOAT(0.5);
  FLOAT edge1 = FLOAT(0.5);
  FLOAT edge2 = FLOAT(0.5);
  Real drift_coef = Real(0.0);
  Real mass_factor = Real(1.0);
  Real max_particle_mass = Real(0.0);
  bool clamp_mass = false;
  bool use_ngp = false;
};

inline DepositParams make_deposit_params(Eint rank, const Eint dim[3], const FLOAT left[3],
                                         FLOAT cellsize, FLOAT cloudsize, Real drift_coef,
                                         Real mass_factor, bool clamp_mass, Real max_mass,
                                         bool use_ngp) noexcept {
  DepositParams p;
  p.rank = rank;
  p.dim0 = dim[0];
  p.dim1 = (rank > 1) ? dim[1] : 1;
  p.dim2 = (rank > 2) ? dim[2] : 1;
  p.left0 = left[0];
  p.left1 = (rank > 1) ? left[1] : FLOAT(0.0);
  p.left2 = (rank > 2) ? left[2] : FLOAT(0.0);
  p.inv_cellsize = FLOAT(1.0) / cellsize;
  p.refine = cellsize / cloudsize;
  p.half = FLOAT(0.5001) / p.refine;
  p.shift = FLOAT(0.5) / p.refine;
  p.edge0 = FLOAT(p.dim0) - p.half;
  p.edge1 = FLOAT(p.dim1) - p.half;
  p.edge2 = FLOAT(p.dim2) - p.half;
  p.drift_coef = drift_coef;
  p.mass_factor = mass_factor;
  p.max_particle_mass = max_mass;
  p.clamp_mass = clamp_mass;
  p.use_ngp = use_ngp;
  return p;
}

ENZO_BEGIN_DECLARE_TARGET

inline Real scaled_particle_mass(Real raw_mass, const DepositParams &p) noexcept {
  Real m = raw_mass * p.mass_factor;
  if (p.clamp_mass && m > p.max_particle_mass) {
    m = p.max_particle_mass;
  }
  return m;
}

template <bool UseAtomic>
inline void add_to_mesh(Real *field, Eint idx, Real val) noexcept {
  if constexpr (UseAtomic) {
#ifdef _OPENMP
#pragma omp atomic update
#endif
    field[idx] += val;
  } else {
    field[idx] += val;
  }
}

inline void cic_index_and_weight(FLOAT pos, FLOAT shift, FLOAT refine, Eint dim, Eint &out_idx,
                                 Real &out_w) noexcept {
  if (dim < 2) {
    out_idx = 0;
    out_w = Real(1.0);
    return;
  }
  const Eint max_idx = dim - 2;
  const Eint raw_idx = static_cast<Eint>(pos - shift);
  const Eint idx = enzo::min(enzo::max(raw_idx, Eint(0)), max_idx);
  const Real w = enzo::max(
      Real(0.0), enzo::min(static_cast<Real>((FLOAT(idx + 1) + shift - pos) * refine), Real(1.0)));
  out_idx = idx;
  out_w = w;
}

template <bool UseAtomic>
inline void deposit_particle_nd(FLOAT px, FLOAT py, FLOAT pz, Real vx, Real vy, Real vz,
                                Real raw_mass, const DepositParams &p, Real *field) noexcept {
  const Real mass = scaled_particle_mass(raw_mass, p);
  if (mass == Real(0.0)) {
    return;
  }

  const FLOAT x_cur = px + static_cast<FLOAT>(p.drift_coef * vx);
  const FLOAT xpos = enzo::min(enzo::max((x_cur - p.left0) * p.inv_cellsize, p.half), p.edge0);

  if (p.use_ngp) {
    const Eint i0 = enzo::min(enzo::max(static_cast<Eint>(xpos), Eint(0)), p.dim0 - 1);
    if (p.rank == 1) {
      add_to_mesh<UseAtomic>(field, i0, mass);
      return;
    }
    const FLOAT y_cur = py + static_cast<FLOAT>(p.drift_coef * vy);
    const FLOAT ypos = enzo::min(enzo::max((y_cur - p.left1) * p.inv_cellsize, p.half), p.edge1);
    const Eint j0 = enzo::min(enzo::max(static_cast<Eint>(ypos), Eint(0)), p.dim1 - 1);
    if (p.rank == 2) {
      add_to_mesh<UseAtomic>(field, j0 * p.dim0 + i0, mass);
      return;
    }
    const FLOAT z_cur = pz + static_cast<FLOAT>(p.drift_coef * vz);
    const FLOAT zpos = enzo::min(enzo::max((z_cur - p.left2) * p.inv_cellsize, p.half), p.edge2);
    const Eint k0 = enzo::min(enzo::max(static_cast<Eint>(zpos), Eint(0)), p.dim2 - 1);
    add_to_mesh<UseAtomic>(field, (k0 * p.dim1 + j0) * p.dim0 + i0, mass);
    return;
  }

  Eint i1 = 0;
  Real dx = Real(1.0);
  cic_index_and_weight(xpos, p.shift, p.refine, p.dim0, i1, dx);
  const Real om_dx = Real(1.0) - dx;

  if (p.rank == 1) {
    add_to_mesh<UseAtomic>(field, i1, mass * dx);
    if (p.dim0 > 1) {
      add_to_mesh<UseAtomic>(field, i1 + 1, mass * om_dx);
    }
    return;
  }

  const FLOAT y_cur = py + static_cast<FLOAT>(p.drift_coef * vy);
  const FLOAT ypos = enzo::min(enzo::max((y_cur - p.left1) * p.inv_cellsize, p.half), p.edge1);
  Eint j1 = 0;
  Real dy = Real(1.0);
  cic_index_and_weight(ypos, p.shift, p.refine, p.dim1, j1, dy);
  const Real om_dy = Real(1.0) - dy;

  if (p.rank == 2) {
    const Eint c00 = j1 * p.dim0 + i1;
    const Eint c01 = c00 + ((p.dim1 > 1) ? p.dim0 : 0);
    const Eint i_step = (p.dim0 > 1) ? 1 : 0;
    add_to_mesh<UseAtomic>(field, c00, mass * dx * dy);
    add_to_mesh<UseAtomic>(field, c00 + i_step, mass * om_dx * dy);
    add_to_mesh<UseAtomic>(field, c01, mass * dx * om_dy);
    add_to_mesh<UseAtomic>(field, c01 + i_step, mass * om_dx * om_dy);
    return;
  }

  const FLOAT z_cur = pz + static_cast<FLOAT>(p.drift_coef * vz);
  const FLOAT zpos = enzo::min(enzo::max((z_cur - p.left2) * p.inv_cellsize, p.half), p.edge2);
  Eint k1 = 0;
  Real dz = Real(1.0);
  cic_index_and_weight(zpos, p.shift, p.refine, p.dim2, k1, dz);
  const Real om_dz = Real(1.0) - dz;

  const Eint plane = p.dim0 * p.dim1;
  const Eint i_step = (p.dim0 > 1) ? 1 : 0;
  const Eint j_step = (p.dim1 > 1) ? p.dim0 : 0;
  const Eint k_step = (p.dim2 > 1) ? plane : 0;
  const Eint c000 = k1 * plane + j1 * p.dim0 + i1;
  const Eint c010 = c000 + j_step;
  const Eint c100 = c000 + k_step;
  const Eint c110 = c100 + j_step;

  const Real m_dx_dy = mass * dx * dy;
  const Real m_omx_dy = mass * om_dx * dy;
  const Real m_dx_omy = mass * dx * om_dy;
  const Real m_omx_omy = mass * om_dx * om_dy;

  add_to_mesh<UseAtomic>(field, c000, m_dx_dy * dz);
  add_to_mesh<UseAtomic>(field, c000 + i_step, m_omx_dy * dz);
  add_to_mesh<UseAtomic>(field, c010, m_dx_omy * dz);
  add_to_mesh<UseAtomic>(field, c010 + i_step, m_omx_omy * dz);
  add_to_mesh<UseAtomic>(field, c100, m_dx_dy * om_dz);
  add_to_mesh<UseAtomic>(field, c100 + i_step, m_omx_dy * om_dz);
  add_to_mesh<UseAtomic>(field, c110, m_dx_omy * om_dz);
  add_to_mesh<UseAtomic>(field, c110 + i_step, m_omx_omy * om_dz);
}

inline void gather_cic_3d_vec3(FLOAT px, FLOAT py, FLOAT pz, Real vx, Real vy, Real vz,
                               Real half_coef, FLOAT le0, FLOAT le1, FLOAT le2, FLOAT inv_dx,
                               Eint dim0, Eint dim1, Eint dim2, const Real *ax_f, const Real *ay_f,
                               const Real *az_f, Real &out_ax, Real &out_ay,
                               Real &out_az) noexcept {
  const FLOAT half = FLOAT(0.5001);
  const FLOAT edge0 = FLOAT(dim0) - half;
  const FLOAT edge1 = FLOAT(dim1) - half;
  const FLOAT edge2 = FLOAT(dim2) - half;

  FLOAT xp = (px + static_cast<FLOAT>(half_coef * vx) - le0) * inv_dx;
  FLOAT yp = (py + static_cast<FLOAT>(half_coef * vy) - le1) * inv_dx;
  FLOAT zp = (pz + static_cast<FLOAT>(half_coef * vz) - le2) * inv_dx;
  xp = enzo::min(enzo::max(xp, half), edge0);
  yp = enzo::min(enzo::max(yp, half), edge1);
  zp = enzo::min(enzo::max(zp, half), edge2);

  Eint i1 = 0, j1 = 0, k1 = 0;
  Real dx = Real(1.0), dy = Real(1.0), dz = Real(1.0);
  cic_index_and_weight(xp, FLOAT(0.5), FLOAT(1.0), dim0, i1, dx);
  cic_index_and_weight(yp, FLOAT(0.5), FLOAT(1.0), dim1, j1, dy);
  cic_index_and_weight(zp, FLOAT(0.5), FLOAT(1.0), dim2, k1, dz);
  const Real om_dx = Real(1.0) - dx;
  const Real om_dy = Real(1.0) - dy;
  const Real om_dz = Real(1.0) - dz;

  const Real w00 = dy * dz;
  const Real w01 = om_dy * dz;
  const Real w10 = dy * om_dz;
  const Real w11 = om_dy * om_dz;

  const Eint plane = dim0 * dim1;
  const Eint i_step = (dim0 > 1) ? 1 : 0;
  const Eint j_step = (dim1 > 1) ? dim0 : 0;
  const Eint k_step = (dim2 > 1) ? plane : 0;
  const Eint c00 = k1 * plane + j1 * dim0 + i1;
  const Eint c01 = c00 + j_step;
  const Eint c10 = c00 + k_step;
  const Eint c11 = c10 + j_step;

  out_ax = (ax_f[c00] * dx + ax_f[c00 + i_step] * om_dx) * w00 +
           (ax_f[c01] * dx + ax_f[c01 + i_step] * om_dx) * w01 +
           (ax_f[c10] * dx + ax_f[c10 + i_step] * om_dx) * w10 +
           (ax_f[c11] * dx + ax_f[c11 + i_step] * om_dx) * w11;
  out_ay = (ay_f[c00] * dx + ay_f[c00 + i_step] * om_dx) * w00 +
           (ay_f[c01] * dx + ay_f[c01 + i_step] * om_dx) * w01 +
           (ay_f[c10] * dx + ay_f[c10 + i_step] * om_dx) * w10 +
           (ay_f[c11] * dx + ay_f[c11 + i_step] * om_dx) * w11;
  out_az = (az_f[c00] * dx + az_f[c00 + i_step] * om_dx) * w00 +
           (az_f[c01] * dx + az_f[c01 + i_step] * om_dx) * w01 +
           (az_f[c10] * dx + az_f[c10 + i_step] * om_dx) * w10 +
           (az_f[c11] * dx + az_f[c11 + i_step] * om_dx) * w11;
}

ENZO_END_DECLARE_TARGET

inline void deposit_positions_nd(const FLOAT *const pos[3], Eint rank, Eint npositions,
                                 const Real *mass, Real *field, const FLOAT left[3],
                                 const Eint dim[3], FLOAT cellsize, FLOAT cloudsize) noexcept {
  const DepositParams p = make_deposit_params(rank, dim, left, cellsize, cloudsize, Real(0.0),
                                              Real(1.0), false, Real(0.0), false);
  const FLOAT *px = pos[0];
  const FLOAT *py = (rank > 1) ? pos[1] : nullptr;
  const FLOAT *pz = (rank > 2) ? pos[2] : nullptr;
  for (Eint n = 0; n < npositions; ++n) {
    deposit_particle_nd<false>(px[n], py ? py[n] : FLOAT(0.0), pz ? pz[n] : FLOAT(0.0), Real(0.0),
                               Real(0.0), Real(0.0), mass[n], p, field);
  }
}

inline void ngp_deposit_nd(const FLOAT *const pos[3], Eint rank, Eint npositions, const Real *mass,
                           Real *field, const FLOAT left[3], const Eint dim[3],
                           FLOAT cellsize) noexcept {
  const DepositParams p = make_deposit_params(rank, dim, left, cellsize, cellsize, Real(0.0),
                                              Real(1.0), false, Real(0.0), true);
  const FLOAT *px = pos[0];
  const FLOAT *py = (rank > 1) ? pos[1] : nullptr;
  const FLOAT *pz = (rank > 2) ? pos[2] : nullptr;
  for (Eint n = 0; n < npositions; ++n) {
    deposit_particle_nd<false>(px[n], py ? py[n] : FLOAT(0.0), pz ? pz[n] : FLOAT(0.0), Real(0.0),
                               Real(0.0), Real(0.0), mass[n], p, field);
  }
}

inline Eint smooth_deposit_3d(const FLOAT *const pos[3], Eint rank, Eint npositions,
                              const Real *mass, Real *field, const FLOAT left[3], const Eint dim[3],
                              FLOAT cellsize, Real rsmooth) noexcept {
  if (rank != 3 || npositions <= 0) {
    return (rank == 3) ? SUCCESS : FAIL;
  }
  const FLOAT rsmooth_f = static_cast<FLOAT>(rsmooth);
  const FLOAT rsmsqr = rsmooth_f * rsmooth_f;
  const Real ratio = static_cast<Real>(cellsize) / rsmooth;
  const Real coef = static_cast<Real>(3.0 / enzo::phys::pi) * ratio * ratio * ratio;
  const FLOAT inv_rsmooth = FLOAT(1.0) / rsmooth_f;
  const FLOAT *px = pos[0];
  const FLOAT *py = pos[1];
  const FLOAT *pz = pos[2];

  for (Eint k = 0; k < dim[2]; ++k) {
    const FLOAT zpos = left[2] + (FLOAT(k) + FLOAT(0.5)) * cellsize;
    for (Eint j = 0; j < dim[1]; ++j) {
      const FLOAT ypos = left[1] + (FLOAT(j) + FLOAT(0.5)) * cellsize;
      const Eint row = (k * dim[1] + j) * dim[0];
      for (Eint i = 0; i < dim[0]; ++i) {
        const FLOAT xpos = left[0] + (FLOAT(i) + FLOAT(0.5)) * cellsize;
        Real accum = Real(0.0);
        for (Eint n = 0; n < npositions; ++n) {
          const FLOAT dx = px[n] - xpos;
          const FLOAT dy = py[n] - ypos;
          const FLOAT dz = pz[n] - zpos;
          const FLOAT rsqr = dx * dx + dy * dy + dz * dz;
          if (rsqr < rsmsqr) {
            accum +=
                mass[n] * coef * static_cast<Real>(FLOAT(1.0) - enzo::sqrt(rsqr) * inv_rsmooth);
          }
        }
        field[row + i] += accum;
      }
    }
  }
  return SUCCESS;
}

inline void cic_flag_nd(const Eint *irefflag, const FLOAT *const pos[3], Eint rank, Eint npositions,
                        Eint *ffield, const FLOAT left[3], const Eint dim[3], FLOAT cellsize,
                        Eint buffersize) noexcept {
  const FLOAT fact = FLOAT(1.0) / cellsize;
  const FLOAT half = FLOAT(0.5001);
  const FLOAT edge0 = FLOAT(dim[0]) - half;
  const FLOAT edge1 = (rank > 1) ? (FLOAT(dim[1]) - half) : FLOAT(0.5);
  const FLOAT edge2 = (rank > 2) ? (FLOAT(dim[2]) - half) : FLOAT(0.5);
  const FLOAT *px = pos[0];
  const FLOAT *py = (rank > 1) ? pos[1] : nullptr;
  const FLOAT *pz = (rank > 2) ? pos[2] : nullptr;

  for (Eint n = 0; n < npositions; ++n) {
    if (irefflag[n] != 1) {
      continue;
    }
    const FLOAT xpos = enzo::min(enzo::max((px[n] - left[0]) * fact, half), edge0);
    const Eint i1 =
        (dim[0] > 1)
            ? enzo::min(enzo::max(static_cast<Eint>(xpos + FLOAT(0.5)) - 1, Eint(0)), dim[0] - 2)
            : Eint(0);
    if (rank == 1) {
      if (buffersize == 1) {
        ffield[i1] = 1;
        if (dim[0] > 1)
          ffield[i1 + 1] = 1;
      } else {
        const Eint istart = enzo::max(i1 - buffersize + 1, Eint(0));
        const Eint iend = enzo::min(i1 + buffersize, dim[0] - 1);
        for (Eint ii = istart; ii <= iend; ++ii)
          ffield[ii] = 1;
      }
      continue;
    }

    const FLOAT ypos = enzo::min(enzo::max((py[n] - left[1]) * fact, half), edge1);
    const Eint j1 =
        (dim[1] > 1)
            ? enzo::min(enzo::max(static_cast<Eint>(ypos + FLOAT(0.5)) - 1, Eint(0)), dim[1] - 2)
            : Eint(0);
    if (rank == 2) {
      if (buffersize == 1) {
        const Eint i_step = (dim[0] > 1) ? 1 : 0;
        const Eint j_step = (dim[1] > 1) ? dim[0] : 0;
        const Eint c00 = j1 * dim[0] + i1;
        ffield[c00] = 1;
        ffield[c00 + i_step] = 1;
        ffield[c00 + j_step] = 1;
        ffield[c00 + j_step + i_step] = 1;
      } else {
        const Eint istart = enzo::max(i1 - buffersize + 1, Eint(0));
        const Eint iend = enzo::min(i1 + buffersize, dim[0] - 1);
        const Eint jstart = enzo::max(j1 - buffersize + 1, Eint(0));
        const Eint jend = enzo::min(j1 + buffersize, dim[1] - 1);
        for (Eint jj = jstart; jj <= jend; ++jj) {
          for (Eint ii = istart; ii <= iend; ++ii) {
            ffield[jj * dim[0] + ii] = 1;
          }
        }
      }
      continue;
    }

    const FLOAT zpos = enzo::min(enzo::max((pz[n] - left[2]) * fact, half), edge2);
    const Eint k1 =
        (dim[2] > 1)
            ? enzo::min(enzo::max(static_cast<Eint>(zpos + FLOAT(0.5)) - 1, Eint(0)), dim[2] - 2)
            : Eint(0);
    if (buffersize == 1) {
      const Eint plane = dim[0] * dim[1];
      const Eint i_step = (dim[0] > 1) ? 1 : 0;
      const Eint j_step = (dim[1] > 1) ? dim[0] : 0;
      const Eint k_step = (dim[2] > 1) ? plane : 0;
      const Eint c000 = k1 * plane + j1 * dim[0] + i1;
      const Eint c010 = c000 + j_step;
      const Eint c100 = c000 + k_step;
      const Eint c110 = c100 + j_step;
      ffield[c000] = 1;
      ffield[c000 + i_step] = 1;
      ffield[c010] = 1;
      ffield[c010 + i_step] = 1;
      ffield[c100] = 1;
      ffield[c100 + i_step] = 1;
      ffield[c110] = 1;
      ffield[c110 + i_step] = 1;
    } else {
      const Eint istart = enzo::max(i1 - buffersize + 1, Eint(0));
      const Eint iend = enzo::min(i1 + buffersize, dim[0] - 1);
      const Eint jstart = enzo::max(j1 - buffersize + 1, Eint(0));
      const Eint jend = enzo::min(j1 + buffersize, dim[1] - 1);
      const Eint kstart = enzo::max(k1 - buffersize + 1, Eint(0));
      const Eint kend = enzo::min(k1 + buffersize, dim[2] - 1);
      for (Eint kk = kstart; kk <= kend; ++kk) {
        for (Eint jj = jstart; jj <= jend; ++jj) {
          const Eint row = (kk * dim[1] + jj) * dim[0];
          for (Eint ii = istart; ii <= iend; ++ii) {
            ffield[row + ii] = 1;
          }
        }
      }
    }
  }
}

inline void cic_interp_nd(const FLOAT *const pos[3], Eint rank, Eint npositions, Real *sumfield,
                          const Real *field, const FLOAT left[3], const Eint dim[3],
                          FLOAT cellsize) noexcept {
  const FLOAT fact = FLOAT(1.0) / cellsize;
  const FLOAT half = FLOAT(0.5001);
  const FLOAT edge0 = FLOAT(dim[0]) - half;
  const FLOAT edge1 = (rank > 1) ? (FLOAT(dim[1]) - half) : FLOAT(0.5);
  const FLOAT edge2 = (rank > 2) ? (FLOAT(dim[2]) - half) : FLOAT(0.5);
  const FLOAT *px = pos[0];
  const FLOAT *py = (rank > 1) ? pos[1] : nullptr;
  const FLOAT *pz = (rank > 2) ? pos[2] : nullptr;

  if (rank == 1) {
    const Eint i_step = (dim[0] > 1) ? 1 : 0;
    for (Eint n = 0; n < npositions; ++n) {
      const FLOAT xpos = enzo::min(enzo::max((px[n] - left[0]) * fact, half), edge0);
      Eint i1 = 0;
      Real dx = Real(1.0);
      cic_index_and_weight(xpos, FLOAT(0.5), FLOAT(1.0), dim[0], i1, dx);
      sumfield[n] += field[i1] * dx + field[i1 + i_step] * (Real(1.0) - dx);
    }
    return;
  }

  if (rank == 2) {
    const Eint i_step = (dim[0] > 1) ? 1 : 0;
    const Eint j_step = (dim[1] > 1) ? dim[0] : 0;
    for (Eint n = 0; n < npositions; ++n) {
      const FLOAT xpos = enzo::min(enzo::max((px[n] - left[0]) * fact, half), edge0);
      const FLOAT ypos = enzo::min(enzo::max((py[n] - left[1]) * fact, half), edge1);
      Eint i1 = 0, j1 = 0;
      Real dx = Real(1.0), dy = Real(1.0);
      cic_index_and_weight(xpos, FLOAT(0.5), FLOAT(1.0), dim[0], i1, dx);
      cic_index_and_weight(ypos, FLOAT(0.5), FLOAT(1.0), dim[1], j1, dy);
      const Real om_dx = Real(1.0) - dx;
      const Real om_dy = Real(1.0) - dy;
      const Eint c00 = j1 * dim[0] + i1;
      const Eint c01 = c00 + j_step;
      sumfield[n] += (field[c00] * dx + field[c00 + i_step] * om_dx) * dy +
                     (field[c01] * dx + field[c01 + i_step] * om_dx) * om_dy;
    }
    return;
  }

  const Eint plane = dim[0] * dim[1];
  const Eint i_step = (dim[0] > 1) ? 1 : 0;
  const Eint j_step = (dim[1] > 1) ? dim[0] : 0;
  const Eint k_step = (dim[2] > 1) ? plane : 0;
  [[maybe_unused]] const int nthreads = (npositions >= 4096) ? enzo_omp::inner_threads() : 1;
#ifdef _OPENMP
#pragma omp parallel for if (nthreads > 1) num_threads(nthreads) schedule(static)
#endif
  for (Eint n = 0; n < npositions; ++n) {
    const FLOAT xpos = enzo::min(enzo::max((px[n] - left[0]) * fact, half), edge0);
    const FLOAT ypos = enzo::min(enzo::max((py[n] - left[1]) * fact, half), edge1);
    const FLOAT zpos = enzo::min(enzo::max((pz[n] - left[2]) * fact, half), edge2);
    Eint i1 = 0, j1 = 0, k1 = 0;
    Real dx = Real(1.0), dy = Real(1.0), dz = Real(1.0);
    cic_index_and_weight(xpos, FLOAT(0.5), FLOAT(1.0), dim[0], i1, dx);
    cic_index_and_weight(ypos, FLOAT(0.5), FLOAT(1.0), dim[1], j1, dy);
    cic_index_and_weight(zpos, FLOAT(0.5), FLOAT(1.0), dim[2], k1, dz);
    const Real om_dx = Real(1.0) - dx;
    const Real om_dy = Real(1.0) - dy;
    const Real om_dz = Real(1.0) - dz;
    const Real w00 = dy * dz;
    const Real w01 = om_dy * dz;
    const Real w10 = dy * om_dz;
    const Real w11 = om_dy * om_dz;
    const Eint c00 = k1 * plane + j1 * dim[0] + i1;
    const Eint c01 = c00 + j_step;
    const Eint c10 = c00 + k_step;
    const Eint c11 = c10 + j_step;
    sumfield[n] += (field[c00] * dx + field[c00 + i_step] * om_dx) * w00 +
                   (field[c01] * dx + field[c01 + i_step] * om_dx) * w01 +
                   (field[c10] * dx + field[c10 + i_step] * om_dx) * w10 +
                   (field[c11] * dx + field[c11 + i_step] * om_dx) * w11;
  }
}

}  // namespace enzo::cic

#endif  // ENZO_CIC_PRIMITIVES_H_
