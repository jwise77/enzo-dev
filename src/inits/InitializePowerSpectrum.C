/***********************************************************************
/
/  INITIALIZE POWER SPECTRUM AND CREATE LOOK-UP TABLE
/
/  written by: Greg Bryan
/  date:       June, 1997
/  modified1:  Robert Harkness
/  date:       November, 2003
/
/  PURPOSE:
/
/  RETURNS: SUCCESS or FAIL
/
************************************************************************/

#include <stdlib.h>
#include <stdio.h>
#include <string.h>
#include <math.h>

#include "macros_and_parameters.h"
#include "global_data.h"
#include "CosmologyParameters.h"
#include "PowerSpectrumParameters.h"

// function prototypes

extern "C" void FORTRAN_NAME(midpnt)(Real (*func)(Real *), Real *a, Real *b, Real *s, int *n);
extern "C" void FORTRAN_NAME(midinf)(Real (*func)(Real *), Real *a, Real *b, Real *s, int *n);
extern "C" void FORTRAN_NAME(qromo)(Real (*func)(Real *), Real *a, Real *b, Real *ss,
                                    void (*choose)(Real (*)(Real *), Real *, Real *, Real *,
                                                   int *));
extern "C" void FORTRAN_NAME(set_common)(Real *lam0_in, Real *omega0_in, Real *zri_in,
                                         Real *hub_in);
extern "C" Real FORTRAN_NAME(calc_growth)(Real *z);
Real ps_tophat(Real *kptnr);
FLOAT EvaluatePowerSpectrum(FLOAT k, int Species);

/* Compute global power-spectrum Normalization at the current global Redshift
 * so the linear density variance smoothed by a spherical top-hat of radius
 * R = 8 / h Mpc matches sigma8. Integrates 4 pi k^2 P(k) W^2(k R) with
 * Normalization = GrowthFactor = 1 via Fortran Romberg quadrature (qromo +
 * midpnt on [0, 2 pi / R] and midinf on [2 pi / R, 1e2 Mpc^-1]), then sets
 * Normalization = sigma8^2 / (s1 + s2). Serial; returns SUCCESS. */
int InitializePowerSpectrum() {
  // Set amplitude based on sigma8

  Real r_zero = Real(0.0), r_huge = Real(1.0e2);
  FLOAT Pi = 3.14159265358979324;
  Real r_s1 = Real(0.0), r_s2 = Real(0.0);
  FLOAT s1, s2, kbreak;

  if (debug)
    enzo::print("Initializing power spectrum\n");

  if (debug)
    enzo::print("Redshift = {:e}\n", Redshift);

  // Set-up for integration

  Normalization = 1.0;
  GrowthFactor = 1.0;
  TophatRadius = 8.0 / HubbleConstantNow;

  // Integrate smoothed density field

  kbreak = 2.0 * Pi / TophatRadius;
  Real r_kbreak = static_cast<Real>(kbreak);

  FORTRAN_NAME(qromo)(&ps_tophat, &r_zero, &r_kbreak, &r_s1, &FORTRAN_NAME(midpnt));
  FORTRAN_NAME(qromo)(&ps_tophat, &r_kbreak, &r_huge, &r_s2, &FORTRAN_NAME(midinf));
  s1 = static_cast<FLOAT>(r_s1);
  s2 = static_cast<FLOAT>(r_s2);

  // Set Normalization by sigma8

  Normalization = sigma8 * sigma8 / (s1 + s2);
  if (debug)
    enzo::print("Found a normalization at 8/h Mpc as {:g} in input power spectrum.\n",
                sqrt(s1 + s2));
  if (debug)
    enzo::print("Set it to input sigma8 at 8/h Mpc of {:g}.\n", sigma8);

  return SUCCESS;
}

// mqk: Pass in the name of the power spectrum output file. This
// allows separate outputs of initial and z=0 power spectra, which
// differ by more than just the growth factor in the CMBFAST case.

int MakePowerSpectrumLookUpTable(char *PowerSpectrumFilename) {
  int i, species;
  FLOAT k, k1, k2, delk;

  if (debug)
    enzo::print("Generating look-up table\n");

  /* Compute the linear growth rate from z=init to 0. */

  // mqk: Allow arbitrary redshift (i.e. not necessarily equal to
  // InitialRedshift).

  Real r_lam0 = static_cast<Real>(OmegaLambdaNow);
  Real r_om0 = static_cast<Real>(OmegaMatterNow);
  Real r_z = static_cast<Real>(Redshift);
  Real r_hub = static_cast<Real>(HubbleConstantNow);
  Real r_zero = Real(0.0);
  FORTRAN_NAME(set_common)(&r_lam0, &r_om0, &r_z, &r_hub);
  GrowthFactor =
      static_cast<FLOAT>(FORTRAN_NAME(calc_growth)(&r_z) / FORTRAN_NAME(calc_growth)(&r_zero));
  if (debug)
    enzo::print("GrowthFactor = {:g}\n", GrowthFactor);

  /* Prepare PS lookup table. */

  k1 = log(kmin);
  k2 = log(kmax);
  delk = (k2 - k1) / (NumberOfkPoints - 1);
  for (species = 0; species < MAX_SPECIES; species++)
    PSLookUpTable[species] = new FLOAT[NumberOfkPoints];

  /* Generate table for the mean mass power spectrum. */

  for (i = 0; i < NumberOfkPoints; i++) {
    k = exp(k1 + i * delk);
    PSLookUpTable[0][i] = EvaluatePowerSpectrum(k, 0);
  }

  /* If using psfunc, then just duplicate the table for the other species. */

  if (PowerSpectrumType < 20)
    for (species = 1; species < 3; species++)
      PSLookUpTable[species] = PSLookUpTable[0];

  /* If using CMBFast, then get the power spectrum for the other species. */

  if (PowerSpectrumType == 20) {
    for (species = 1; species < 3; species++)
      for (i = 0; i < NumberOfkPoints; i++) {
        k = exp(k1 + i * delk);
        PSLookUpTable[species][i] = EvaluatePowerSpectrum(k, species);
      }
  }

  /* Output power spectrum */

  FILE *fptr;
  //  if ((fptr = fopen("PowerSpectrum.out", "w")) == NULL) {
  if ((fptr = fopen(PowerSpectrumFilename, "w")) == NULL) {
    enzo::print(stderr, "Error opening {}\n", PowerSpectrumFilename);
    return FAIL;
  }
  for (i = 0; i < NumberOfkPoints; i += 50) {
    enzo::print(fptr, "{:g} ", exp(k1 + i * delk));
    for (species = 0; species < 3; species++)
      enzo::print(fptr, "{:g} ", PSLookUpTable[species][i]);
    enzo::print(fptr, "\n");
  }
  fclose(fptr);

  return SUCCESS;
}

Real ps_tophat(Real *kpntr) {
  Real psval, x, tophat, k = *kpntr;

  psval = static_cast<Real>(EvaluatePowerSpectrum(static_cast<FLOAT>(k), 0));
  x = static_cast<Real>(TophatRadius) * k;
  tophat = Real(3.0) / (x * x * x) * (sin(x) - x * cos(x));
  return Real(4.0) * Real(3.14159265358979324) * psval * (k * k * tophat * tophat);
}
