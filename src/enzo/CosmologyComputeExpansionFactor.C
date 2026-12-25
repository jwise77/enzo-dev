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
#include "CosmologyParameters.h"

// function prototypes

int CosmologyTableComputeExpansionFactor(FLOAT time, FLOAT *a);

int CosmologyComputeExpansionFactor(FLOAT time, FLOAT *a, FLOAT *dadt) {
  /* Error check. */

  if (InitialTimeInCodeUnits == 0) {
    ENZO_FAIL("The cosmology parameters seem to be improperly set.\n");
  }

  /* Small thread-local exact-match cache: batch level loops query identical (time, cosmo params)
     thousands of times per step (e.g. gravity, particle deposit, cooling, accelerations). */
  struct CosmoExpandCacheEntry {
    bool valid = false;
    FLOAT time = FLOAT(0);
    Real omega_m = Real(0);
    Real omega_l = Real(0);
    Real omega_r = Real(0);
    FLOAT init_z = FLOAT(0);
    Real h0 = Real(0);
    FLOAT init_t = FLOAT(0);
    FLOAT a = FLOAT(0);
    FLOAT dadt = FLOAT(0);
  };
  constexpr int kCacheSize = 4;
  thread_local CosmoExpandCacheEntry cache[kCacheSize];
  thread_local int next_slot = 0;

  for (int i = 0; i < kCacheSize; ++i) {
    const CosmoExpandCacheEntry &e = cache[i];
    if (e.valid && e.time == time && e.omega_m == OmegaMatterNow && e.omega_l == OmegaLambdaNow &&
        e.omega_r == OmegaRadiationNow && e.init_z == InitialRedshift &&
        e.h0 == HubbleConstantNow && e.init_t == InitialTimeInCodeUnits) {
      *a = e.a;
      *dadt = e.dadt;
      return SUCCESS;
    }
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

  CosmoExpandCacheEntry &dst = cache[next_slot];
  next_slot = (next_slot + 1) & (kCacheSize - 1);
  dst.valid = true;
  dst.time = time;
  dst.omega_m = OmegaMatterNow;
  dst.omega_l = OmegaLambdaNow;
  dst.omega_r = OmegaRadiationNow;
  dst.init_z = InitialRedshift;
  dst.h0 = HubbleConstantNow;
  dst.init_t = InitialTimeInCodeUnits;
  dst.a = *a;
  dst.dadt = *dadt;

  return SUCCESS;
}
