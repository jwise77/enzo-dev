/***********************************************************************
/
/  WRITES COSMOLOGY PARAMETERS TO AN OUTPUT FILE
/
/  written by: Britton Smith
/  date:       November, 2017
/  modified1:
/
/  PURPOSE: get a(t) from a table
/
/  NOTE:
/
************************************************************************/

#include <string.h>
#include <stdio.h>
#include <math.h>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "CosmologyParameters.h"

FLOAT myageint(FLOAT a) {
  FLOAT a2 = a * a;
  Real OmegaCurvatureNow = 1 - OmegaMatterNow - OmegaLambdaNow - OmegaRadiationNow;
  return enzo::pow(
      ((OmegaMatterNow / a) + (OmegaRadiationNow / a2) + (OmegaLambdaNow * a2) + OmegaCurvatureNow),
      -0.5);
}

// Allocate and populate global CosmologyTableLoga and CosmologyTableLogt arrays of length
// CosmologyTableNumberOfBins. Integrates dimensionless t*H0 across uniform log10(a) bins on
// [CosmologyTableLogaInitial, CosmologyTableLogaFinal] using composite Simpson's rule over the
// Friedmann integrand myageint(a), then stores log10(t*H0). Fails if tables are allocated.
int InitializeCosmologyTable() {
  if ((CosmologyTableLoga != NULL) || (CosmologyTableLogt != NULL)) {
    ENZO_FAIL("Cosmology tables have already been initialized.\n");
  }

  CosmologyTableLoga = new FLOAT[CosmologyTableNumberOfBins];
  CosmologyTableLogt = new FLOAT[CosmologyTableNumberOfBins];

  FLOAT loga_i, dloga, coef, a_1, a_12, a_2, dadt_1, dadt_12, dadt_2;
  loga_i = CosmologyTableLogaInitial;
  dloga = (CosmologyTableLogaFinal - loga_i) / (CosmologyTableNumberOfBins - 1);

  // Use Simpson's Rule to integrate
  a_1 = enzo::pow(10, (loga_i - dloga));
  dadt_1 = myageint(a_1);
  for (int i = 0; i < CosmologyTableNumberOfBins; i++) {
    CosmologyTableLoga[i] = i * dloga + loga_i;
    a_2 = enzo::pow(10, (i * dloga + loga_i));
    a_12 = 0.5 * (a_1 + a_2);
    coef = (a_2 - a_1) / 6.;
    dadt_2 = myageint(a_2);
    dadt_12 = myageint(a_12);

    CosmologyTableLogt[i] = coef * (dadt_1 + 4 * dadt_12 + dadt_2);
    if (i > 0) {
      CosmologyTableLogt[i] += CosmologyTableLogt[i - 1];
    }

    a_1 = a_2;
    dadt_1 = dadt_2;
  }

  for (int i = 0; i < CosmologyTableNumberOfBins; i++) {
    CosmologyTableLogt[i] = log10(CosmologyTableLogt[i]);
  }

  return SUCCESS;
}

// Interpolate dimensionless time t*H0 from the precomputed log10(t*H0) vs. log10(a) table
// for redshift z, clamping the uniform log10(a) bin index to [0, CosmologyTableNumberOfBins-2].
int CosmologyTableComputeTimeFromRedshift(FLOAT z, FLOAT *time) {
  int i;
  FLOAT loga, dloga;

  loga = log10(1. / (1 + z));
  dloga = (CosmologyTableLogaFinal - CosmologyTableLogaInitial) / (CosmologyTableNumberOfBins - 1);

  i = enzo::min(CosmologyTableNumberOfBins - 2,
                enzo::max(0, int((loga - CosmologyTableLogaInitial) / dloga)));
  *time = enzo::pow(10, ((CosmologyTableLogt[i + 1] - CosmologyTableLogt[i]) *
                             (loga - CosmologyTableLoga[i]) / dloga +
                         CosmologyTableLogt[i]));

  return SUCCESS;
}

// Compute physical expansion factor a = 1 / (1 + z) from dimensionless time t*H0 by binary
// searching CosmologyTableLogt (clamped at table bounds) and linearly interpolating log10(a).
int CosmologyTableComputeExpansionFactor(FLOAT time, FLOAT *a) {
  int i = 0;
  int bhigh, bmid;
  FLOAT logt = log10(time);
  FLOAT dloga =
      (CosmologyTableLogaFinal - CosmologyTableLogaInitial) / (CosmologyTableNumberOfBins - 1);

  if (logt <= CosmologyTableLogt[1]) {
    i = 0;
  } else if (logt >= CosmologyTableLogt[CosmologyTableNumberOfBins - 2]) {
    i = CosmologyTableNumberOfBins - 2;
  } else {
    i = 1;
    bhigh = CosmologyTableNumberOfBins - 2;
    while ((bhigh - i) > 1) {
      bmid = int((i + bhigh) / 2);
      if (logt >= CosmologyTableLogt[bmid]) {
        i = bmid;
      } else {
        bhigh = bmid;
      }
    }
  }

  *a = enzo::pow(10, (dloga * (logt - CosmologyTableLogt[i]) /
                          (CosmologyTableLogt[i + 1] - CosmologyTableLogt[i]) +
                      CosmologyTableLoga[i]));

  return SUCCESS;
}
