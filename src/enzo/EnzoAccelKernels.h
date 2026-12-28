/***********************************************************************
/
/  SINGLE-SOURCE POTENTIAL-GRADIENT & RADIATION-PRESSURE ACCEL KERNELS
/
/  PURPOSE:
/    Shared target-offloadable finite-difference potential-gradient
/    (2nd / 4th / 6th order) and radiation-pressure acceleration helpers
/    used across Grid_ComputeAccelerations, Grid_ComputeAccelerationField,
/    and Grid_AddRadiationPressureAcceleration.
/
************************************************************************/

#ifndef ENZO_ACCEL_KERNELS_H_
#define ENZO_ACCEL_KERNELS_H_

#if !defined(ENZO_GPU_GRAPH_DEVICE)
#include <cstddef>
#endif

#include "EnzoTarget.h"
#if !defined(ENZO_GPU_GRAPH_DEVICE)
#include "macros_and_parameters.h"
#endif

namespace enzo::accel {

// Target-offloadable acceleration kernels compiled for host CPU and OpenMP GPU device.
ENZO_BEGIN_DECLARE_TARGET

// Compute one directional component of -grad(phi) at flat cell offset sidx along stride
// using 2nd-order (scaled by iflag + 1 for asymmetric/boundary stencils), 4th-order
// (GRAVITY_4S), or 6th-order (GRAVITY_6S) differences. Code units; GPU register-only.
ENZO_HD inline Real compute_potential_gradient_axis(const Real *d_pot, std::size_t sidx,
                                                    std::size_t stride, Real dx,
                                                    int iflag = 1) noexcept {
#if defined(GRAVITY_4S) && !defined(GRAVITY_6S)
  const Real f = Real(-1.0) / (dx * Real(12.0));
  return f * (-d_pot[sidx + 2 * stride] + Real(8.0) * d_pot[sidx + stride] -
              Real(8.0) * d_pot[sidx - stride] + d_pot[sidx - 2 * stride]);
#elif defined(GRAVITY_6S)
  const Real f = Real(-1.0) / (dx * Real(60.0));
  return f * (d_pot[sidx + 3 * stride] - Real(9.0) * d_pot[sidx + 2 * stride] +
              Real(45.0) * d_pot[sidx + stride] - Real(45.0) * d_pot[sidx - stride] +
              Real(9.0) * d_pot[sidx - 2 * stride] - d_pot[sidx - 3 * stride]);
#else
  const Real denom_scale = static_cast<Real>(iflag + 1);
  const Real f = Real(-1.0) / (denom_scale * dx);
  return f * (d_pot[sidx + static_cast<std::size_t>(iflag) * stride] - d_pot[sidx - stride]);
#endif
}

// Evaluate 3D gravitational acceleration -grad(phi) at flat cell idx into SoA array
// d_acc (component stride astride) from potential d_pot at sidx (strides 1, sy, sz)
// with cell widths (dx, dy, dz) in code units; host/device safe with no shared state.
ENZO_HD inline void compute_potential_gradient_cell(const Real *d_pot, Real *d_acc,
                                                    std::size_t sidx, std::size_t idx,
                                                    std::size_t astride, std::size_t sy,
                                                    std::size_t sz, Real dx, Real dy, Real dz,
                                                    int iflag = 1) noexcept {
  d_acc[idx] = compute_potential_gradient_axis(d_pot, sidx, std::size_t(1), dx, iflag);
  d_acc[astride + idx] = compute_potential_gradient_axis(d_pot, sidx, sy, dy, iflag);
  d_acc[2 * astride + idx] = compute_potential_gradient_axis(d_pot, sidx, sz, dz, iflag);
}

// Accumulate 3D radiation-pressure acceleration components (fields rp0, rp1, rp2 in
// d_baryon with field stride bstride) into SoA d_acc (stride astride) at cell idx.
ENZO_HD inline void add_radiation_pressure_accel_cell(Real *d_acc, const Real *d_baryon,
                                                      std::size_t idx, std::size_t astride,
                                                      std::size_t bstride, int rp0, int rp1,
                                                      int rp2) noexcept {
  d_acc[idx] += d_baryon[static_cast<std::size_t>(rp0) * bstride + idx];
  d_acc[astride + idx] += d_baryon[static_cast<std::size_t>(rp1) * bstride + idx];
  d_acc[2 * astride + idx] += d_baryon[static_cast<std::size_t>(rp2) * bstride + idx];
}

ENZO_END_DECLARE_TARGET

}  // namespace enzo::accel

#endif  // ENZO_ACCEL_KERNELS_H_
