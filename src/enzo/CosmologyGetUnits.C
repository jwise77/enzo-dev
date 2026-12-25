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
#include "CosmologyCache.h"
#include "CosmologyParameters.h"
#include "phys_constants.h"

/* function prototypes */

int CosmologyGetUnits(Real *DensityUnits, Real *LengthUnits, Real *TemperatureUnits,
                      Real *TimeUnits, Real *VelocityUnits, FLOAT Time) {
  struct CosmoUnitsVal {
    Real density = Real(0);
    Real length = Real(0);
    Real temperature = Real(0);
    Real time_u = Real(0);
    Real velocity = Real(0);
  };
  thread_local enzo::cosmo::ThreadLocalRingCache<enzo::cosmo::CosmoParamKey, CosmoUnitsVal, 4>
      cache;
  const enzo::cosmo::CosmoParamKey key{Time,
                                       OmegaMatterNow,
                                       OmegaLambdaNow,
                                       OmegaRadiationNow,
                                       InitialRedshift,
                                       HubbleConstantNow,
                                       InitialTimeInCodeUnits,
                                       ComovingBoxSize};
  if (InitialTimeInCodeUnits != 0) {
    if (const CosmoUnitsVal *hit = cache.lookup(key)) {
      *DensityUnits = hit->density;
      *LengthUnits = hit->length;
      *TemperatureUnits = hit->temperature;
      *TimeUnits = hit->time_u;
      *VelocityUnits = hit->velocity;
      return SUCCESS;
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

  cache.insert(key, CosmoUnitsVal{*DensityUnits, *LengthUnits, *TemperatureUnits, *TimeUnits,
                                  *VelocityUnits});

  return SUCCESS;
}
