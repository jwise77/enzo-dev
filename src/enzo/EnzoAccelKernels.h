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

#include <cstddef>

#include "EnzoTarget.h"
#include "macros_and_parameters.h"

namespace enzo::accel {

ENZO_BEGIN_DECLARE_TARGET

inline Real compute_potential_gradient_axis(const Real *d_pot, std::size_t sidx, std::size_t stride,
                                            Real dx, int iflag = 1) noexcept {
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

inline void compute_potential_gradient_cell(const Real *d_pot, Real *d_acc, std::size_t sidx,
                                            std::size_t idx, std::size_t astride, std::size_t sy,
                                            std::size_t sz, Real dx, Real dy, Real dz,
                                            int iflag = 1) noexcept {
  d_acc[idx] = compute_potential_gradient_axis(d_pot, sidx, std::size_t(1), dx, iflag);
  d_acc[astride + idx] = compute_potential_gradient_axis(d_pot, sidx, sy, dy, iflag);
  d_acc[2 * astride + idx] = compute_potential_gradient_axis(d_pot, sidx, sz, dz, iflag);
}

inline void add_radiation_pressure_accel_cell(Real *d_acc, const Real *d_baryon, std::size_t idx,
                                              std::size_t astride, std::size_t bstride, int rp0,
                                              int rp1, int rp2) noexcept {
  d_acc[idx] += d_baryon[static_cast<std::size_t>(rp0) * bstride + idx];
  d_acc[astride + idx] += d_baryon[static_cast<std::size_t>(rp1) * bstride + idx];
  d_acc[2 * astride + idx] += d_baryon[static_cast<std::size_t>(rp2) * bstride + idx];
}

ENZO_END_DECLARE_TARGET

}  // namespace enzo::accel

#endif  // ENZO_ACCEL_KERNELS_H_
