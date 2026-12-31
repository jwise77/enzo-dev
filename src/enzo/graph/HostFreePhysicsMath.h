/***********************************************************************
/
/  SINGLE-SOURCE HOST-FREE TIMESTEP, COSMOLOGY PADE, & KDK MATH HELPERS
/
/  PURPOSE:
/    Shares exact timestep snapping (SetLevelTimeStep 1.05x rule),
/    comoving expansion Pade factors, and KDK particle drift/kick
/    coefficients across `EnzoGraphKernels_Scheduler_Impl.h`,
/    `EnzoGraphKernels_Clock_Impl.h`, and host callers to prevent
/    silent formula drift between CPU and device-driven subcycles.
/
************************************************************************/

#ifndef ENZO_GRAPH_HOST_FREE_PHYSICS_MATH_H_
#define ENZO_GRAPH_HOST_FREE_PHYSICS_MATH_H_

#include "EnzoTarget.h"
#include "EnzoTypes.h"

namespace enzo::graph::hf_math {

ENZO_BEGIN_DECLARE_TARGET

// Applies Enzo's exact SetLevelTimeStep 1.05x snapping rule to avoid tiny trailing
// subcycles at the end of a parent timestep window `[0, dt_parent]`.
// Returns the snapped step size and writes the advanced cumulative time to `out_next_so_far`.
ENZO_HD inline Coord compute_snapped_timestep(Coord dt_cand, Coord dt_so_far, Coord dt_parent,
                                              Coord &out_next_so_far) noexcept {
  if (dt_so_far + dt_cand * Coord(1.05) >= dt_parent) {
    out_next_so_far = dt_parent;
    return dt_parent - dt_so_far;
  }
  out_next_so_far = dt_so_far + dt_cand;
  return dt_cand;
}

// Comoving expansion Pade factors evaluated at midpoint `(a_half, dadt_half)` over `dt`.
struct ComovingPadeFactors {
  Real c_coef = Real(0.0);
  Real efac = Real(1.0);
  Real vfac = Real(1.0);
  Real crfac = Real(1.0);
};

ENZO_HD inline ComovingPadeFactors compute_comoving_pade_factors(Coord a_half, Coord dadt_half,
                                                                 Real dt) noexcept {
  ComovingPadeFactors out{};
  const Real c_coef = static_cast<Real>(static_cast<Coord>(dt) * dadt_half / a_half);
  out.c_coef = c_coef;
  out.efac = (Real(1.0) - c_coef) / (Real(1.0) + c_coef);
  out.vfac = (Real(1.0) - Real(0.5) * c_coef) / (Real(1.0) + Real(0.5) * c_coef);
  out.crfac = (Real(2.0) - c_coef) / (Real(2.0) + c_coef);
  return out;
}

// KDK particle advance coefficients centered at `t + 0.5 * dt`.
struct KdkParticleCoefs {
  Real half_dt = Real(0.0);
  Real pos_coef = Real(0.0);
  Coord c1 = Coord(1.0);
  Coord c2 = Coord(1.0);
};

ENZO_HD inline KdkParticleCoefs compute_kdk_particle_coefs(Coord a_half, Coord dadt_half, Real dt,
                                                           bool comoving) noexcept {
  KdkParticleCoefs out{};
  out.half_dt = Real(0.5) * dt;
  out.pos_coef = static_cast<Real>(static_cast<Coord>(dt) / a_half);
  if (comoving) {
    const Coord pcoef = Coord(0.5) * dadt_half / a_half * static_cast<Coord>(out.half_dt);
    out.c1 = Coord(1.0) - pcoef;
    out.c2 = Coord(1.0) / (Coord(1.0) + pcoef);
  }
  return out;
}

ENZO_END_DECLARE_TARGET

}  // namespace enzo::graph::hf_math

#endif  // ENZO_GRAPH_HOST_FREE_PHYSICS_MATH_H_
