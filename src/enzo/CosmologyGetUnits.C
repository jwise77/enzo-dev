/***********************************************************************
/
/  COMPUTE AND RETURN THE COSMOLOGY UNITS
/
/  written by: Greg Bryan
/  date:       April, 1995
/  modified1:
/
/  PURPOSE:  Returns the cosmology units:
/
/         time:        utim = 1 / sqrt(4 * \pi * G * \rho_0 * (1+zri)^3)
/         density:     urho = \rho_0 * (1+z)^3
/         length:      uxyz = (1 Mpc) * box / h / (1+z)
/         velocity:    uvel = uaye * uxyz / utim  (since u = a * dx/dt)
/    (*)  temperature: utem = m_H * \mu / k * uvel**2
/         a(t):        uaye = 1 / (1 + zri)
/
/           where:
/             box     - size of simulation box in Mpc/h
/             zri     - initial redshift (start of simulation)
/             \rho_0  = 3*\Omega_0*H_0^2/(8*\pi*G)
/             Omega_0 - the fraction of non-relativistic matter at z=0
/
/           Note that two definitions are dependent on redshift (urho
/             and uxyz) so make sure to call this routine immediately
/             before writing.
/
/           * - the utem given below assumes that \mu = 1, so you must
/               multiply the resulting temperature field by \mu.
/
/
/
/  NOTE:
/
************************************************************************/

#include <stdio.h>
#include <math.h>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "CosmologyParameters.h"
#include "phys_constants.h"

/* function prototypes */

int CosmologyGetUnits(Real *DensityUnits, Real *LengthUnits, Real *TemperatureUnits,
                      Real *TimeUnits, Real *VelocityUnits, FLOAT Time) {
  struct CosmoUnitsCacheEntry {
    bool valid = false;
    FLOAT time = FLOAT(0);
    Real omega_m = Real(0);
    Real omega_l = Real(0);
    Real omega_r = Real(0);
    FLOAT init_z = FLOAT(0);
    Real h0 = Real(0);
    FLOAT init_t = FLOAT(0);
    Real box = Real(0);
    Real density = Real(0);
    Real length = Real(0);
    Real temperature = Real(0);
    Real time_u = Real(0);
    Real velocity = Real(0);
  };
  constexpr int kCacheSize = 4;
  thread_local CosmoUnitsCacheEntry cache[kCacheSize];
  thread_local int next_slot = 0;

  if (InitialTimeInCodeUnits != 0) {
    for (int i = 0; i < kCacheSize; ++i) {
      const CosmoUnitsCacheEntry &e = cache[i];
      if (e.valid && e.time == Time && e.omega_m == OmegaMatterNow && e.omega_l == OmegaLambdaNow &&
          e.omega_r == OmegaRadiationNow && e.init_z == InitialRedshift &&
          e.h0 == HubbleConstantNow && e.init_t == InitialTimeInCodeUnits &&
          e.box == ComovingBoxSize) {
        *DensityUnits = e.density;
        *LengthUnits = e.length;
        *TemperatureUnits = e.temperature;
        *TimeUnits = e.time_u;
        *VelocityUnits = e.velocity;
        return SUCCESS;
      }
    }
  }

  /* From the time, compute the current redshift. */

  FLOAT a, dadt;
  if (CosmologyComputeExpansionFactor(Time, &a, &dadt) == FAIL) {
    ENZO_FAIL("Error in ComputeExpansionFactor.\n");
  }

  /* Compute the current redshift (remember a(init) = 1). */

  FLOAT CurrentRedshift = (1 + InitialRedshift) / a - 1;

  /* Determine the units. */

  *DensityUnits = 1.8788e-29 * OmegaMatterNow * enzo::pow(HubbleConstantNow, 2) *
                  enzo::pow(1 + CurrentRedshift, 3);

  *LengthUnits = Mpc_cm * ComovingBoxSize / HubbleConstantNow / (1 + CurrentRedshift);

  *TemperatureUnits =
      1.81723e6 * enzo::pow(ComovingBoxSize, 2) * OmegaMatterNow * (1 + InitialRedshift);

  *TimeUnits = 2.519445e17 / sqrt(OmegaMatterNow) / HubbleConstantNow /
               enzo::pow(1 + InitialRedshift, FLOAT(1.5));

  *VelocityUnits = 1.22475e7 * ComovingBoxSize * sqrt(OmegaMatterNow) * sqrt(1 + InitialRedshift);

  CosmoUnitsCacheEntry &dst = cache[next_slot];
  next_slot = (next_slot + 1) & (kCacheSize - 1);
  dst.valid = true;
  dst.time = Time;
  dst.omega_m = OmegaMatterNow;
  dst.omega_l = OmegaLambdaNow;
  dst.omega_r = OmegaRadiationNow;
  dst.init_z = InitialRedshift;
  dst.h0 = HubbleConstantNow;
  dst.init_t = InitialTimeInCodeUnits;
  dst.box = ComovingBoxSize;
  dst.density = *DensityUnits;
  dst.length = *LengthUnits;
  dst.temperature = *TemperatureUnits;
  dst.time_u = *TimeUnits;
  dst.velocity = *VelocityUnits;

  return SUCCESS;
}
