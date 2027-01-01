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

#if !defined(ENZO_GPU_GRAPH_DEVICE)
#include "EnzoOpenMP.h"
#include "EnzoPhysConstants.h"
#include "EnzoTraits.h"
#include "macros_and_parameters.h"
#endif
#include "EnzoTarget.h"
#include "EnzoTypes.h"

namespace enzo::cic {

#if !defined(ENZO_GPU_GRAPH_DEVICE)
#define ENZO_CIC_HD ENZO_HD
#else
#define ENZO_CIC_HD ENZO_HD
#endif

struct DepositParams {
  int rank = 3;
  int dim0 = 1;
  int dim1 = 1;
  int dim2 = 1;
  Coord left0 = Coord(0.0);
  Coord left1 = Coord(0.0);
  Coord left2 = Coord(0.0);
  Coord inv_cellsize = Coord(1.0);
  Coord refine = Coord(1.0);
  Coord half = Coord(0.5001);
  Coord shift = Coord(0.5);
  Coord edge0 = Coord(0.5);
  Coord edge1 = Coord(0.5);
  Coord edge2 = Coord(0.5);
  Real drift_coef = Real(0.0);
  Real mass_factor = Real(1.0);
  Real max_particle_mass = Real(0.0);
  bool clamp_mass = false;
  bool use_ngp = false;
};

#if !defined(ENZO_GPU_GRAPH_DEVICE)
// Pack grid geometry (code length cellsize, cloudsize, left[3], dim[3]), velocity
// drift coefficient drift_coef (code time), mass_factor/max_mass scaling, and CIC vs.
// NGP mode into a POD DepositParams struct. Boundary margins half = 0.5001 / refine and
// edge* = dim - half match cic_deposit.F clamping. Host-side setup helper.
inline DepositParams make_deposit_params(int rank, const int dim[3], const FLOAT left[3],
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
#endif

// Target-offloadable CIC/NGP particle deposition and trilinear gather kernels.
ENZO_BEGIN_DECLARE_TARGET

template <typename T>
ENZO_HD inline T cic_min(T a, T b) noexcept {
  return (a < b) ? a : b;
}

template <typename T>
ENZO_HD inline T cic_max(T a, T b) noexcept {
  return (a > b) ? a : b;
}

// Scale raw_mass by p.mass_factor and optionally clamp to p.max_particle_mass when
// p.clamp_mass is true; returns mesh-density contribution in code units (host/device).
ENZO_HD inline Real scaled_particle_mass(Real raw_mass, const DepositParams &p) noexcept {
  Real m = raw_mass * p.mass_factor;
  if (p.clamp_mass && m > p.max_particle_mass) {
    m = p.max_particle_mass;
  }
  return m;
}

// Accumulate val into field[idx] either non-atomically (thread-private CPU tiles) or
// via hardware/OpenMP atomic update (shared GPU/host target buffers when UseAtomic is true).
template <bool UseAtomic>
ENZO_HD inline void add_to_mesh(Real *field, int idx, Real val) noexcept {
  if constexpr (UseAtomic) {
#if defined(ENZO_GPU_GRAPH_CUDA) && defined(__CUDACC__)
    Real *dst = &field[idx];
    if constexpr (sizeof(Real) == 4) {
      const float fv = static_cast<float>(val);
#if defined(__CUDA_ARCH__) && (__CUDA_ARCH__ >= 700)
      asm volatile("red.relaxed.gpu.global.add.f32 [%0], %1;" : : "l"(dst), "f"(fv) : "memory");
#else
      asm volatile("red.global.add.f32 [%0], %1;" : : "l"(dst), "f"(fv) : "memory");
#endif
    } else {
      const double dv = static_cast<double>(val);
#if defined(__CUDA_ARCH__) && (__CUDA_ARCH__ >= 700)
      asm volatile("red.relaxed.gpu.global.add.f64 [%0], %1;" : : "l"(dst), "d"(dv) : "memory");
#elif defined(__CUDA_ARCH__) && (__CUDA_ARCH__ >= 600)
      asm volatile("red.global.add.f64 [%0], %1;" : : "l"(dst), "d"(dv) : "memory");
#else
      atomicAdd(dst, val);
#endif
    }
#elif defined(ENZO_GPU_GRAPH_DEVICE) && (defined(__CUDA_ARCH__) || defined(__HIP_DEVICE_COMPILE__))
    atomicAdd(&field[idx], val);
#elif defined(ENZO_GPU_GRAPH_LEVEL_ZERO) && \
    (defined(__OPENCL_VERSION__) || defined(__OPENCL_CPP_VERSION__))
    if constexpr (sizeof(Real) == 4) {
      auto *ap = reinterpret_cast<volatile global atomic_uint *>(to_global(&field[idx]));
      unsigned int expected = atomic_load_explicit(ap, memory_order_relaxed);
      for (;;) {
        const float next_f = as_float(expected) + static_cast<float>(val);
        const unsigned int desired = as_uint(next_f);
        if (atomic_compare_exchange_weak_explicit(ap, &expected, desired, memory_order_relaxed,
                                                  memory_order_relaxed)) {
          break;
        }
      }
    } else {
      auto *ap = reinterpret_cast<volatile global atomic_ulong *>(to_global(&field[idx]));
      unsigned long expected = atomic_load_explicit(ap, memory_order_relaxed);
      for (;;) {
        const double next_d = as_double(expected) + static_cast<double>(val);
        const unsigned long desired = as_ulong(next_d);
        if (atomic_compare_exchange_weak_explicit(ap, &expected, desired, memory_order_relaxed,
                                                  memory_order_relaxed)) {
          break;
        }
      }
    }
#else
#ifdef _OPENMP
#pragma omp atomic update
#endif
    field[idx] += val;
#endif
  } else {
    field[idx] += val;
  }
}

// Compute 0-based lower-left cell index out_idx in [0, dim-2] and lower-cell CIC
// weight out_w in [0, 1] from grid-normalized position pos, cloud half-shift, and
// cloud-to-cell ratio refine (returns index 0, weight 1 when dim < 2; host/device).
ENZO_HD inline void cic_index_and_weight(Coord pos, Coord shift, Coord refine, int dim,
                                         int &out_idx, Real &out_w) noexcept {
  if (dim < 2) {
    out_idx = 0;
    out_w = Real(1.0);
    return;
  }
  const int max_idx = dim - 2;
  const int raw_idx = static_cast<int>(pos - shift);
  const int idx = cic_min(cic_max(raw_idx, int(0)), max_idx);
  const Real w = cic_max(
      Real(0.0), cic_min(static_cast<Real>((Coord(idx + 1) + shift - pos) * refine), Real(1.0)));
  out_idx = idx;
  out_w = w;
}

// Deposit one particle at code coordinates (px, py, pz) and velocity (vx, vy, vz)
// drifted by p.drift_coef into 1D/2D/3D field using NGP (p.use_ngp) or CIC weights.
// UseAtomic=true uses hardware/OpenMP atomics for shared GPU/host target buffers while
// UseAtomic=false writes directly into thread-private CPU buffers; register-only kernel.
template <bool UseAtomic>
ENZO_HD inline void deposit_particle_nd(Coord px, Coord py, Coord pz, Real vx, Real vy, Real vz,
                                        Real raw_mass, const DepositParams &p,
                                        Real *field) noexcept {
  const Real mass = scaled_particle_mass(raw_mass, p);
  if (mass == Real(0.0)) {
    return;
  }

  const Coord x_cur = px + static_cast<Coord>(p.drift_coef * vx);
  const Coord xpos = cic_min(cic_max((x_cur - p.left0) * p.inv_cellsize, p.half), p.edge0);

  // NGP path clamps drifted coordinates to [p.half, p.edge*] and deposits full mass.
  if (p.use_ngp) {
    const int i0 = cic_min(cic_max(static_cast<int>(xpos), int(0)), p.dim0 - 1);
    if (p.rank == 1) {
      add_to_mesh<UseAtomic>(field, i0, mass);
      return;
    }
    const Coord y_cur = py + static_cast<Coord>(p.drift_coef * vy);
    const Coord ypos = cic_min(cic_max((y_cur - p.left1) * p.inv_cellsize, p.half), p.edge1);
    const int j0 = cic_min(cic_max(static_cast<int>(ypos), int(0)), p.dim1 - 1);
    if (p.rank == 2) {
      add_to_mesh<UseAtomic>(field, j0 * p.dim0 + i0, mass);
      return;
    }
    const Coord z_cur = pz + static_cast<Coord>(p.drift_coef * vz);
    const Coord zpos = cic_min(cic_max((z_cur - p.left2) * p.inv_cellsize, p.half), p.edge2);
    const int k0 = cic_min(cic_max(static_cast<int>(zpos), int(0)), p.dim2 - 1);
    add_to_mesh<UseAtomic>(field, (k0 * p.dim1 + j0) * p.dim0 + i0, mass);
    return;
  }

  // Compute x-axis CIC stencil index/weight and handle 1D or 2D deposition.
  int i1 = 0;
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

  const Coord y_cur = py + static_cast<Coord>(p.drift_coef * vy);
  const Coord ypos = cic_min(cic_max((y_cur - p.left1) * p.inv_cellsize, p.half), p.edge1);
  int j1 = 0;
  Real dy = Real(1.0);
  cic_index_and_weight(ypos, p.shift, p.refine, p.dim1, j1, dy);
  const Real om_dy = Real(1.0) - dy;

  if (p.rank == 2) {
    const int c00 = j1 * p.dim0 + i1;
    const int c01 = c00 + ((p.dim1 > 1) ? p.dim0 : 0);
    const int i_step = (p.dim0 > 1) ? 1 : 0;
    add_to_mesh<UseAtomic>(field, c00, mass * dx * dy);
    add_to_mesh<UseAtomic>(field, c00 + i_step, mass * om_dx * dy);
    add_to_mesh<UseAtomic>(field, c01, mass * dx * om_dy);
    add_to_mesh<UseAtomic>(field, c01 + i_step, mass * om_dx * om_dy);
    return;
  }

  // 3D CIC trilinear deposition; zero strides guard 1-cell axes, factored xy weights
  // keep GPU register footprint minimal (maxLOCAL = 0).
  const Coord z_cur = pz + static_cast<Coord>(p.drift_coef * vz);
  const Coord zpos = cic_min(cic_max((z_cur - p.left2) * p.inv_cellsize, p.half), p.edge2);
  int k1 = 0;
  Real dz = Real(1.0);
  cic_index_and_weight(zpos, p.shift, p.refine, p.dim2, k1, dz);
  const Real om_dz = Real(1.0) - dz;

  const int plane = p.dim0 * p.dim1;
  const int i_step = (p.dim0 > 1) ? 1 : 0;
  const int j_step = (p.dim1 > 1) ? p.dim0 : 0;
  const int k_step = (p.dim2 > 1) ? plane : 0;
  const int c000 = k1 * plane + j1 * p.dim0 + i1;
  const int c010 = c000 + j_step;
  const int c100 = c000 + k_step;
  const int c110 = c100 + j_step;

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

// Trilinearly gather a 3-component vector mesh field (ax_f, ay_f, az_f) at a particle's
// half-step drifted position (px + half_coef*vx, ...). Coordinates and left edges le0..2
// are in code length units with uniform spacing 1/inv_dx; outputs out_ax/out_ay/out_az
// inherit mesh field units. Target-offloadable read-only kernel with register-only state.
ENZO_HD inline void gather_cic_3d_vec3(Coord px, Coord py, Coord pz, Real vx, Real vy, Real vz,
                                       Real half_coef, Coord le0, Coord le1, Coord le2,
                                       Coord inv_dx, int dim0, int dim1, int dim2, const Real *ax_f,
                                       const Real *ay_f, const Real *az_f, Real &out_ax,
                                       Real &out_ay, Real &out_az) noexcept {
  const Coord half = Coord(0.5001);
  const Coord edge0 = Coord(dim0) - half;
  const Coord edge1 = Coord(dim1) - half;
  const Coord edge2 = Coord(dim2) - half;

  Coord xp = (px + static_cast<Coord>(half_coef * vx) - le0) * inv_dx;
  Coord yp = (py + static_cast<Coord>(half_coef * vy) - le1) * inv_dx;
  Coord zp = (pz + static_cast<Coord>(half_coef * vz) - le2) * inv_dx;
  xp = cic_min(cic_max(xp, half), edge0);
  yp = cic_min(cic_max(yp, half), edge1);
  zp = cic_min(cic_max(zp, half), edge2);

  // Compute CIC cell indices/weights and shared yz tensor weights across all 3 components.
  int i1 = 0, j1 = 0, k1 = 0;
  Real dx = Real(1.0), dy = Real(1.0), dz = Real(1.0);
  cic_index_and_weight(xp, Coord(0.5), Coord(1.0), dim0, i1, dx);
  cic_index_and_weight(yp, Coord(0.5), Coord(1.0), dim1, j1, dy);
  cic_index_and_weight(zp, Coord(0.5), Coord(1.0), dim2, k1, dz);
  const Real om_dx = Real(1.0) - dx;
  const Real om_dy = Real(1.0) - dy;
  const Real om_dz = Real(1.0) - dz;

  const Real w00 = dy * dz;
  const Real w01 = om_dy * dz;
  const Real w10 = dy * om_dz;
  const Real w11 = om_dy * om_dz;

  const int plane = dim0 * dim1;
  const int i_step = (dim0 > 1) ? 1 : 0;
  const int j_step = (dim1 > 1) ? dim0 : 0;
  const int k_step = (dim2 > 1) ? plane : 0;
  const int c00 = k1 * plane + j1 * dim0 + i1;
  const int c01 = c00 + j_step;
  const int c10 = c00 + k_step;
  const int c11 = c10 + j_step;

  // Evaluate 8-corner trilinear stencil for each vector component in registers.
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

// Trilinearly gather a scalar mesh field (e.g. PotentialField) at a particle's
// half-step drifted position (px + half_coef*vx, ...). Coordinates and left edges
// le0..2 are in code length units with uniform spacing 1/inv_dx; output inherits
// mesh field units. Target-offloadable read-only kernel with register-only state.
ENZO_HD inline Real gather_cic_3d_scalar(Coord px, Coord py, Coord pz, Real vx, Real vy, Real vz,
                                         Real half_coef, Coord le0, Coord le1, Coord le2,
                                         Coord inv_dx, int dim0, int dim1, int dim2,
                                         const Real *field) noexcept {
  const Coord half = Coord(0.5001);
  const Coord edge0 = Coord(dim0) - half;
  const Coord edge1 = Coord(dim1) - half;
  const Coord edge2 = Coord(dim2) - half;

  Coord xp = (px + static_cast<Coord>(half_coef * vx) - le0) * inv_dx;
  Coord yp = (py + static_cast<Coord>(half_coef * vy) - le1) * inv_dx;
  Coord zp = (pz + static_cast<Coord>(half_coef * vz) - le2) * inv_dx;
  xp = cic_min(cic_max(xp, half), edge0);
  yp = cic_min(cic_max(yp, half), edge1);
  zp = cic_min(cic_max(zp, half), edge2);

  int i1 = 0, j1 = 0, k1 = 0;
  Real dx = Real(1.0), dy = Real(1.0), dz = Real(1.0);
  cic_index_and_weight(xp, Coord(0.5), Coord(1.0), dim0, i1, dx);
  cic_index_and_weight(yp, Coord(0.5), Coord(1.0), dim1, j1, dy);
  cic_index_and_weight(zp, Coord(0.5), Coord(1.0), dim2, k1, dz);
  const Real om_dx = Real(1.0) - dx;
  const Real om_dy = Real(1.0) - dy;
  const Real om_dz = Real(1.0) - dz;

  const Real w00 = dy * dz;
  const Real w01 = om_dy * dz;
  const Real w10 = dy * om_dz;
  const Real w11 = om_dy * om_dz;

  const int plane = dim0 * dim1;
  const int i_step = (dim0 > 1) ? 1 : 0;
  const int j_step = (dim1 > 1) ? dim0 : 0;
  const int k_step = (dim2 > 1) ? plane : 0;
  const int c00 = k1 * plane + j1 * dim0 + i1;
  const int c01 = c00 + j_step;
  const int c10 = c00 + k_step;
  const int c11 = c10 + j_step;

  return (field[c00] * dx + field[c00 + i_step] * om_dx) * w00 +
         (field[c01] * dx + field[c01 + i_step] * om_dx) * w01 +
         (field[c10] * dx + field[c10 + i_step] * om_dx) * w10 +
         (field[c11] * dx + field[c11 + i_step] * om_dx) * w11;
}

// End target-offloadable CIC/NGP particle deposit and gather primitives.
ENZO_END_DECLARE_TARGET

#if !defined(ENZO_GPU_GRAPH_DEVICE)
// Host serial wrapper depositing npositions static particle masses (unit mass_factor,
// cloudsize cloud width, zero velocity drift) into 1D/2D/3D field in code units.
inline void deposit_positions_nd(const FLOAT *const pos[3], int rank, int npositions,
                                 const Real *mass, Real *field, const FLOAT left[3],
                                 const int dim[3], FLOAT cellsize, FLOAT cloudsize) noexcept {
  const DepositParams p = make_deposit_params(rank, dim, left, cellsize, cloudsize, Real(0.0),
                                              Real(1.0), false, Real(0.0), false);
  const FLOAT *px = pos[0];
  const FLOAT *py = (rank > 1) ? pos[1] : nullptr;
  const FLOAT *pz = (rank > 2) ? pos[2] : nullptr;
  for (int n = 0; n < npositions; ++n) {
    deposit_particle_nd<false>(px[n], py ? py[n] : FLOAT(0.0), pz ? pz[n] : FLOAT(0.0), Real(0.0),
                               Real(0.0), Real(0.0), mass[n], p, field);
  }
}

// Host serial wrapper depositing npositions particle masses via Nearest-Grid-Point
// assignment (cloudsize = cellsize, zero drift) into 1D/2D/3D field in code units.
inline void ngp_deposit_nd(const FLOAT *const pos[3], int rank, int npositions, const Real *mass,
                           Real *field, const FLOAT left[3], const int dim[3],
                           FLOAT cellsize) noexcept {
  const DepositParams p = make_deposit_params(rank, dim, left, cellsize, cellsize, Real(0.0),
                                              Real(1.0), false, Real(0.0), true);
  const FLOAT *px = pos[0];
  const FLOAT *py = (rank > 1) ? pos[1] : nullptr;
  const FLOAT *pz = (rank > 2) ? pos[2] : nullptr;
  for (int n = 0; n < npositions; ++n) {
    deposit_particle_nd<false>(px[n], py ? py[n] : FLOAT(0.0), pz ? pz[n] : FLOAT(0.0), Real(0.0),
                               Real(0.0), Real(0.0), mass[n], p, field);
  }
}

// Deposit 3D particle masses onto field using a conical kernel W(r) proportional to
// (cellsize / rsmooth)^3 * (1 - r / rsmooth) within smoothing radius rsmooth (code
// length units). Returns FAIL if rank != 3, SUCCESS otherwise; host-only serial loop.
inline int smooth_deposit_3d(const FLOAT *const pos[3], int rank, int npositions, const Real *mass,
                             Real *field, const FLOAT left[3], const int dim[3], FLOAT cellsize,
                             Real rsmooth) noexcept {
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

  // Accumulate conical kernel weights from all particles inside radius rsmooth per cell.
  for (int k = 0; k < dim[2]; ++k) {
    const FLOAT zpos = left[2] + (FLOAT(k) + FLOAT(0.5)) * cellsize;
    for (int j = 0; j < dim[1]; ++j) {
      const FLOAT ypos = left[1] + (FLOAT(j) + FLOAT(0.5)) * cellsize;
      const int row = (k * dim[1] + j) * dim[0];
      for (int i = 0; i < dim[0]; ++i) {
        const FLOAT xpos = left[0] + (FLOAT(i) + FLOAT(0.5)) * cellsize;
        Real accum = Real(0.0);
        for (int n = 0; n < npositions; ++n) {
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

// Set refinement flags in ffield (= 1) for cells overlapping flagged particles
// (irefflag[n] == 1) in 1D/2D/3D. A buffersize of 1 marks the 2^rank CIC cloud;
// buffersize > 1 marks [idx - buffersize + 1, idx + buffersize] per axis. Inputs pos,
// left, and cellsize are in code length units; host-only serial flagging routine.
inline void cic_flag_nd(const int *irefflag, const FLOAT *const pos[3], int rank, int npositions,
                        int *ffield, const FLOAT left[3], const int dim[3], FLOAT cellsize,
                        int buffersize) noexcept {
  const FLOAT fact = FLOAT(1.0) / cellsize;
  const FLOAT half = FLOAT(0.5001);
  const FLOAT edge0 = FLOAT(dim[0]) - half;
  const FLOAT edge1 = (rank > 1) ? (FLOAT(dim[1]) - half) : FLOAT(0.5);
  const FLOAT edge2 = (rank > 2) ? (FLOAT(dim[2]) - half) : FLOAT(0.5);
  const FLOAT *px = pos[0];
  const FLOAT *py = (rank > 1) ? pos[1] : nullptr;
  const FLOAT *pz = (rank > 2) ? pos[2] : nullptr;

  for (int n = 0; n < npositions; ++n) {
    if (irefflag[n] != 1) {
      continue;
    }
    // Map normalized x coordinate to lower CIC index (int(xpos + 0.5) - 1) and flag 1D.
    const FLOAT xpos = enzo::min(enzo::max((px[n] - left[0]) * fact, half), edge0);
    const int i1 =
        (dim[0] > 1)
            ? enzo::min(enzo::max(static_cast<int>(xpos + FLOAT(0.5)) - 1, int(0)), dim[0] - 2)
            : int(0);
    if (rank == 1) {
      if (buffersize == 1) {
        ffield[i1] = 1;
        if (dim[0] > 1)
          ffield[i1 + 1] = 1;
      } else {
        const int istart = enzo::max(i1 - buffersize + 1, int(0));
        const int iend = enzo::min(i1 + buffersize, dim[0] - 1);
        for (int ii = istart; ii <= iend; ++ii)
          ffield[ii] = 1;
      }
      continue;
    }

    // 2D flagging: mark 4-cell CIC footprint (buffersize == 1) or buffered rectangle.
    const FLOAT ypos = enzo::min(enzo::max((py[n] - left[1]) * fact, half), edge1);
    const int j1 =
        (dim[1] > 1)
            ? enzo::min(enzo::max(static_cast<int>(ypos + FLOAT(0.5)) - 1, int(0)), dim[1] - 2)
            : int(0);
    if (rank == 2) {
      if (buffersize == 1) {
        const int i_step = (dim[0] > 1) ? 1 : 0;
        const int j_step = (dim[1] > 1) ? dim[0] : 0;
        const int c00 = j1 * dim[0] + i1;
        ffield[c00] = 1;
        ffield[c00 + i_step] = 1;
        ffield[c00 + j_step] = 1;
        ffield[c00 + j_step + i_step] = 1;
      } else {
        const int istart = enzo::max(i1 - buffersize + 1, int(0));
        const int iend = enzo::min(i1 + buffersize, dim[0] - 1);
        const int jstart = enzo::max(j1 - buffersize + 1, int(0));
        const int jend = enzo::min(j1 + buffersize, dim[1] - 1);
        for (int jj = jstart; jj <= jend; ++jj) {
          for (int ii = istart; ii <= iend; ++ii) {
            ffield[jj * dim[0] + ii] = 1;
          }
        }
      }
      continue;
    }

    // 3D flagging: mark 8-corner CIC stencil (zero strides on 1-cell axes) or box.
    const FLOAT zpos = enzo::min(enzo::max((pz[n] - left[2]) * fact, half), edge2);
    const int k1 =
        (dim[2] > 1)
            ? enzo::min(enzo::max(static_cast<int>(zpos + FLOAT(0.5)) - 1, int(0)), dim[2] - 2)
            : int(0);
    if (buffersize == 1) {
      const int plane = dim[0] * dim[1];
      const int i_step = (dim[0] > 1) ? 1 : 0;
      const int j_step = (dim[1] > 1) ? dim[0] : 0;
      const int k_step = (dim[2] > 1) ? plane : 0;
      const int c000 = k1 * plane + j1 * dim[0] + i1;
      const int c010 = c000 + j_step;
      const int c100 = c000 + k_step;
      const int c110 = c100 + j_step;
      ffield[c000] = 1;
      ffield[c000 + i_step] = 1;
      ffield[c010] = 1;
      ffield[c010 + i_step] = 1;
      ffield[c100] = 1;
      ffield[c100 + i_step] = 1;
      ffield[c110] = 1;
      ffield[c110 + i_step] = 1;
    } else {
      // Clamp 3D buffer box [i1 - buffersize + 1 .. i1 + buffersize] to grid dimensions.
      const int istart = enzo::max(i1 - buffersize + 1, int(0));
      const int iend = enzo::min(i1 + buffersize, dim[0] - 1);
      const int jstart = enzo::max(j1 - buffersize + 1, int(0));
      const int jend = enzo::min(j1 + buffersize, dim[1] - 1);
      const int kstart = enzo::max(k1 - buffersize + 1, int(0));
      const int kend = enzo::min(k1 + buffersize, dim[2] - 1);
      for (int kk = kstart; kk <= kend; ++kk) {
        for (int jj = jstart; jj <= jend; ++jj) {
          const int row = (kk * dim[1] + jj) * dim[0];
          for (int ii = istart; ii <= iend; ++ii) {
            ffield[row + ii] = 1;
          }
        }
      }
    }
  }
}

// Accumulate CIC-interpolated mesh values from field into sumfield[0..npositions-1] at
// code positions pos within grid [left, left + dim * cellsize]. 1D/2D execute serially
// on host; 3D parallelizes with inner_threads() when npositions >= 4096 (disjoint outputs).
inline void cic_interp_nd(const FLOAT *const pos[3], int rank, int npositions, Real *sumfield,
                          const Real *field, const FLOAT left[3], const int dim[3],
                          FLOAT cellsize) noexcept {
  const FLOAT fact = FLOAT(1.0) / cellsize;
  const FLOAT half = FLOAT(0.5001);
  const FLOAT edge0 = FLOAT(dim[0]) - half;
  const FLOAT edge1 = (rank > 1) ? (FLOAT(dim[1]) - half) : FLOAT(0.5);
  const FLOAT edge2 = (rank > 2) ? (FLOAT(dim[2]) - half) : FLOAT(0.5);
  const FLOAT *px = pos[0];
  const FLOAT *py = (rank > 1) ? pos[1] : nullptr;
  const FLOAT *pz = (rank > 2) ? pos[2] : nullptr;

  // 1D linear and 2D bilinear serial host CIC interpolation paths.
  if (rank == 1) {
    const int i_step = (dim[0] > 1) ? 1 : 0;
    for (int n = 0; n < npositions; ++n) {
      const FLOAT xpos = enzo::min(enzo::max((px[n] - left[0]) * fact, half), edge0);
      int i1 = 0;
      Real dx = Real(1.0);
      cic_index_and_weight(xpos, FLOAT(0.5), FLOAT(1.0), dim[0], i1, dx);
      sumfield[n] += field[i1] * dx + field[i1 + i_step] * (Real(1.0) - dx);
    }
    return;
  }

  if (rank == 2) {
    const int i_step = (dim[0] > 1) ? 1 : 0;
    const int j_step = (dim[1] > 1) ? dim[0] : 0;
    for (int n = 0; n < npositions; ++n) {
      const FLOAT xpos = enzo::min(enzo::max((px[n] - left[0]) * fact, half), edge0);
      const FLOAT ypos = enzo::min(enzo::max((py[n] - left[1]) * fact, half), edge1);
      int i1 = 0, j1 = 0;
      Real dx = Real(1.0), dy = Real(1.0);
      cic_index_and_weight(xpos, FLOAT(0.5), FLOAT(1.0), dim[0], i1, dx);
      cic_index_and_weight(ypos, FLOAT(0.5), FLOAT(1.0), dim[1], j1, dy);
      const Real om_dx = Real(1.0) - dx;
      const Real om_dy = Real(1.0) - dy;
      const int c00 = j1 * dim[0] + i1;
      const int c01 = c00 + j_step;
      sumfield[n] += (field[c00] * dx + field[c00 + i_step] * om_dx) * dy +
                     (field[c01] * dx + field[c01 + i_step] * om_dx) * om_dy;
    }
    return;
  }

  // 3D trilinear CIC interpolation, OpenMP-threaded above 4096 particles across disjoint outputs.
  const int plane = dim[0] * dim[1];
  const int i_step = (dim[0] > 1) ? 1 : 0;
  const int j_step = (dim[1] > 1) ? dim[0] : 0;
  const int k_step = (dim[2] > 1) ? plane : 0;
  [[maybe_unused]] const int nthreads = (npositions >= 4096) ? enzo_omp::inner_threads() : 1;
#ifdef _OPENMP
#pragma omp parallel for if (nthreads > 1) num_threads(nthreads) schedule(static)
#endif
  for (int n = 0; n < npositions; ++n) {
    const FLOAT xpos = enzo::min(enzo::max((px[n] - left[0]) * fact, half), edge0);
    const FLOAT ypos = enzo::min(enzo::max((py[n] - left[1]) * fact, half), edge1);
    const FLOAT zpos = enzo::min(enzo::max((pz[n] - left[2]) * fact, half), edge2);
    int i1 = 0, j1 = 0, k1 = 0;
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
    const int c00 = k1 * plane + j1 * dim[0] + i1;
    const int c01 = c00 + j_step;
    const int c10 = c00 + k_step;
    const int c11 = c10 + j_step;
    sumfield[n] += (field[c00] * dx + field[c00 + i_step] * om_dx) * w00 +
                   (field[c01] * dx + field[c01 + i_step] * om_dx) * w01 +
                   (field[c10] * dx + field[c10 + i_step] * om_dx) * w10 +
                   (field[c11] * dx + field[c11 + i_step] * om_dx) * w11;
  }
}
#endif  // !ENZO_GPU_GRAPH_DEVICE

}  // namespace enzo::cic

#endif  // ENZO_CIC_PRIMITIVES_H_
