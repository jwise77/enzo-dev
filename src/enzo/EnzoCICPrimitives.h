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

  // Exact match to cic_deposit.F (0-based indices i1 = int(xpos - shift)):
  // Fortran 1-based i1_f = int(xpos - shift) + 1 -> 0-based i1 = i1_f - 1.
  // dx = min((Real(i1 + 1) + shift - xpos) * refine, 1.0)
  const Eint i1 = static_cast<Eint>(xpos - p.shift);
  const Real dx =
      enzo::min(static_cast<Real>((FLOAT(i1 + 1) + p.shift - xpos) * p.refine), Real(1.0));
  const Real om_dx = Real(1.0) - dx;

  if (p.rank == 1) {
    add_to_mesh<UseAtomic>(field, i1, mass * dx);
    add_to_mesh<UseAtomic>(field, i1 + 1, mass * om_dx);
    return;
  }

  const FLOAT y_cur = py + static_cast<FLOAT>(p.drift_coef * vy);
  const FLOAT ypos = enzo::min(enzo::max((y_cur - p.left1) * p.inv_cellsize, p.half), p.edge1);
  const Eint j1 = static_cast<Eint>(ypos - p.shift);
  const Real dy =
      enzo::min(static_cast<Real>((FLOAT(j1 + 1) + p.shift - ypos) * p.refine), Real(1.0));
  const Real om_dy = Real(1.0) - dy;

  if (p.rank == 2) {
    const Eint c00 = j1 * p.dim0 + i1;
    const Eint c01 = c00 + p.dim0;
    add_to_mesh<UseAtomic>(field, c00, mass * dx * dy);
    add_to_mesh<UseAtomic>(field, c00 + 1, mass * om_dx * dy);
    add_to_mesh<UseAtomic>(field, c01, mass * dx * om_dy);
    add_to_mesh<UseAtomic>(field, c01 + 1, mass * om_dx * om_dy);
    return;
  }

  const FLOAT z_cur = pz + static_cast<FLOAT>(p.drift_coef * vz);
  const FLOAT zpos = enzo::min(enzo::max((z_cur - p.left2) * p.inv_cellsize, p.half), p.edge2);
  const Eint k1 = static_cast<Eint>(zpos - p.shift);
  const Real dz =
      enzo::min(static_cast<Real>((FLOAT(k1 + 1) + p.shift - zpos) * p.refine), Real(1.0));
  const Real om_dz = Real(1.0) - dz;

  const Eint plane = p.dim0 * p.dim1;
  const Eint c000 = k1 * plane + j1 * p.dim0 + i1;
  const Eint c010 = c000 + p.dim0;
  const Eint c100 = c000 + plane;
  const Eint c110 = c100 + p.dim0;

  const Real m_dx_dy = mass * dx * dy;
  const Real m_omx_dy = mass * om_dx * dy;
  const Real m_dx_omy = mass * dx * om_dy;
  const Real m_omx_omy = mass * om_dx * om_dy;

  add_to_mesh<UseAtomic>(field, c000, m_dx_dy * dz);
  add_to_mesh<UseAtomic>(field, c000 + 1, m_omx_dy * dz);
  add_to_mesh<UseAtomic>(field, c010, m_dx_omy * dz);
  add_to_mesh<UseAtomic>(field, c010 + 1, m_omx_omy * dz);
  add_to_mesh<UseAtomic>(field, c100, m_dx_dy * om_dz);
  add_to_mesh<UseAtomic>(field, c100 + 1, m_omx_dy * om_dz);
  add_to_mesh<UseAtomic>(field, c110, m_dx_omy * om_dz);
  add_to_mesh<UseAtomic>(field, c110 + 1, m_omx_omy * om_dz);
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

  const Eint i1 = static_cast<Eint>(xp + FLOAT(0.5)) - 1;
  const Eint j1 = static_cast<Eint>(yp + FLOAT(0.5)) - 1;
  const Eint k1 = static_cast<Eint>(zp + FLOAT(0.5)) - 1;
  const Real dx = static_cast<Real>(FLOAT(i1 + 1) + FLOAT(0.5) - xp);
  const Real dy = static_cast<Real>(FLOAT(j1 + 1) + FLOAT(0.5) - yp);
  const Real dz = static_cast<Real>(FLOAT(k1 + 1) + FLOAT(0.5) - zp);
  const Real om_dx = Real(1.0) - dx;
  const Real om_dy = Real(1.0) - dy;
  const Real om_dz = Real(1.0) - dz;

  const Real w00 = dy * dz;
  const Real w01 = om_dy * dz;
  const Real w10 = dy * om_dz;
  const Real w11 = om_dy * om_dz;

  const Eint plane = dim0 * dim1;
  const Eint c00 = k1 * plane + j1 * dim0 + i1;
  const Eint c01 = c00 + dim0;
  const Eint c10 = c00 + plane;
  const Eint c11 = c10 + dim0;

  out_ax = (ax_f[c00] * dx + ax_f[c00 + 1] * om_dx) * w00 +
           (ax_f[c01] * dx + ax_f[c01 + 1] * om_dx) * w01 +
           (ax_f[c10] * dx + ax_f[c10 + 1] * om_dx) * w10 +
           (ax_f[c11] * dx + ax_f[c11 + 1] * om_dx) * w11;
  out_ay = (ay_f[c00] * dx + ay_f[c00 + 1] * om_dx) * w00 +
           (ay_f[c01] * dx + ay_f[c01 + 1] * om_dx) * w01 +
           (ay_f[c10] * dx + ay_f[c10 + 1] * om_dx) * w10 +
           (ay_f[c11] * dx + ay_f[c11 + 1] * om_dx) * w11;
  out_az = (az_f[c00] * dx + az_f[c00 + 1] * om_dx) * w00 +
           (az_f[c01] * dx + az_f[c01 + 1] * om_dx) * w01 +
           (az_f[c10] * dx + az_f[c10 + 1] * om_dx) * w10 +
           (az_f[c11] * dx + az_f[c11 + 1] * om_dx) * w11;
}

ENZO_END_DECLARE_TARGET

}  // namespace enzo::cic

#endif  // ENZO_CIC_PRIMITIVES_H_
