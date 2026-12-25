/***********************************************************************
/
/  SHARED SINGLE-SOURCE HII RATE HELPER FOR RT TIMESTEPPING
/
************************************************************************/

#ifndef ENZO_RT_PHOTON_TIMESTEP_KERNELS_H_
#define ENZO_RT_PHOTON_TIMESTEP_KERNELS_H_

#include "EnzoTarget.h"
#include "EnzoTypes.h"

namespace enzo::rt {

ENZO_BEGIN_DECLARE_TARGET

// Computes comoving d(n_HII_tilde)/dt_code given comoving species densities
// (hi, hii, de), rate coefficients (kr1, kr2) normalized at InitTime (a = 1),
// proper code inverse-time photoionization rate kph_hi (TimeUnits^-1), and
// a3inv = a^-3.
inline Real ComputeComovingHIIdot(Real a3inv, Real kr1, Real kr2, Real hi, Real hii, Real de,
                                  Real kph_hi) noexcept {
  return a3inv * (kr1 * hi * de - kr2 * hii * de) + hi * kph_hi;
}

ENZO_END_DECLARE_TARGET

}  // namespace enzo::rt

#endif  // ENZO_RT_PHOTON_TIMESTEP_KERNELS_H_
