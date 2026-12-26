/***********************************************************************
/
/  COMPUTES THE EXPANSION FACTORS (A & DADT) AT THE REQUESTED TIME
/
/  written by: Greg Bryan
/  date:       April, 1995
/  modified1:
/
/  PURPOSE:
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

// function prototypes

int CosmologyTableComputeExpansionFactor(FLOAT time, FLOAT *a);

// Compute the code-unit expansion factor a (normalized so a(InitialRedshift) = 1) and its
// code-time derivative dadt = da/dt_code at simulation time (code units), using a 4-entry
// thread_local ring cache keyed on time and cosmological parameters. Converts time to t*H0,
// interpolates 1/(1+z) from the cosmology table, and evaluates the Friedmann equation
// (Peebles 1993, eq. 13.3). Thread-safe and rank-local.
int CosmologyComputeExpansionFactor(FLOAT time, FLOAT *a, FLOAT *dadt) {
  /* Error check. */

  if (InitialTimeInCodeUnits == 0) {
    ENZO_FAIL("The cosmology parameters seem to be improperly set.\n");
  }

  struct CosmoExpandVal {
    FLOAT a = FLOAT(0);
    FLOAT dadt = FLOAT(0);
  };
  thread_local enzo::cosmo::ThreadLocalRingCache<enzo::cosmo::CosmoParamKey, CosmoExpandVal, 4>
      cache;
  const enzo::cosmo::CosmoParamKey key{time,
                                       OmegaMatterNow,
                                       OmegaLambdaNow,
                                       OmegaRadiationNow,
                                       InitialRedshift,
                                       HubbleConstantNow,
                                       InitialTimeInCodeUnits,
                                       Real(0)};
  if (const CosmoExpandVal *hit = cache.lookup(key)) {
    *a = hit->a;
    *dadt = hit->dadt;
    return SUCCESS;
  }

  /* Find Omega due to curvature. */

  Real OmegaCurvatureNow = 1 - OmegaMatterNow - OmegaLambdaNow - OmegaRadiationNow;

  /* Convert the time from code units to Time * H0 (c.f. CosmologyGetUnits). */

  Real TimeUnits = 2.52e17 / sqrt(OmegaMatterNow) / HubbleConstantNow /
                   enzo::pow(1 + InitialRedshift, FLOAT(1.5));

  FLOAT TimeHubble0 = time * TimeUnits * (HubbleConstantNow * 3.24e-18);

  /* Interpolate from a(t) table. */

  if (CosmologyTableComputeExpansionFactor(TimeHubble0, a) == FAIL) {
    ENZO_FAIL("Error in CosmologyTableComputeExpansionFactor.\n");
  }
  *a *= (1 + InitialRedshift);  // to convert to code units, divide by [a]

  /* Compute the derivative of the expansion factor (Peebles93, eq. 13.3). */

  FLOAT TempVal = (*a) / (1 + InitialRedshift);
  *dadt = sqrt(2.0 / (3.0 * OmegaMatterNow * (*a)) *
               (OmegaMatterNow + OmegaCurvatureNow * TempVal +
                OmegaLambdaNow * TempVal * TempVal * TempVal + OmegaRadiationNow / TempVal));

  cache.insert(key, CosmoExpandVal{*a, *dadt});

  return SUCCESS;
}
