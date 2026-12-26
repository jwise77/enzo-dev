/***********************************************************************
/
/  EVALUATE THE POWER SPECTRUM AT THE SPECIFIED K VALUE (IN 1/MPC)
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
#include "EnzoParamIO.h"
#include "global_data.h"
#include "CosmologyParameters.h"
#include "PowerSpectrumParameters.h"

// Function prototypes

extern "C" FLOAT FORTRAN_NAME(psfunc)(FLOAT *k, int *ispectrum, FLOAT *omega0, FLOAT *hub,
                                      FLOAT *omega_nu, FLOAT *omega_lam, FLOAT *psindex,
                                      FLOAT *omegab0, FLOAT *z, FLOAT *gamma, FLOAT *psnorm,
                                      FLOAT *growth_factor, FLOAT *kcutoff);
extern "C" void FORTRAN_NAME(spline)(FLOAT *x, FLOAT *y, int *n, FLOAT *yp1, FLOAT *ypn, FLOAT *y2);
extern "C" void FORTRAN_NAME(splint)(FLOAT *xa, FLOAT *ya, FLOAT *y2a, int *n, FLOAT *x, FLOAT *y);

static int CMBFastAlreadyInput = {0};
static int CMBFastNumberOfPoints[2];
static FLOAT *CMBFastWaveNumber[2];
static FLOAT *CMBFastTransferFunction[2][MAX_SPECIES];
static FLOAT *CMBFastTransferSpline[2][MAX_SPECIES];

// Prototypes for Eisenstein & Hu fitting functions

int TFmdm_set_cosm(FLOAT omega_matter, FLOAT omega_baryon, FLOAT omega_hdm, int degen_hdm,
                   FLOAT omega_lambda, FLOAT hubble, FLOAT redshift);
FLOAT TFmdm_onek_mpc(FLOAT kk);
FLOAT TF98_onek_mpc(FLOAT kk);

/* Evaluate the linear matter power spectrum P(k) (Mpc^3) at comoving
 * wavenumber k (Mpc^-1) for Species (0 = total matter, 1 = CDM, 2 = baryon;
 * species differ only for PowerSpectrumType == 20).
 *
 * Dispatches on global PowerSpectrumType using cosmological globals from
 * CosmologyParameters.h and PowerSpectrumParameters.h:
 *   - Types < 10 (0..9): Fortran psfunc analytical/BBKS spectra (comment
 *     labels this 1-10, though the branch condition is strictly < 10).
 *   - Types 11, 12: Eisenstein & Hu MDM transfer fit (TFmdm_onek_mpc) with
 *     1 or 2 degenerate neutrino species; P(k) = Norm * k^n_s * (D * T)^2.
 *   - Types 13, 14: Warm Dark Matter suppression [1 + (alpha * k)^2]^(-10)
 *     (Bode, Ostriker & Turok 2001) multiplying Eisenstein & Hu (13) or
 *     psfunc type 1 (14).
 *   - Type 15: Eisenstein & Hu (1998) baryon-oscillation fit (TF98_onek_mpc).
 *   - Type 20: CMBFAST tabular transfer functions (PSFileName[0] at z = 0,
 *     PSFileName[1] at z = zinit) converted from k/h to k = (k/h)*h, spline-
 *     interpolated, clamped to T = 1 below k_min, and log-log extrapolated
 *     above k_max; omits GrowthFactor because input tables encode epoch z.
 *
 * Algorithm:
 *   Step 1: Dispatch analytical spectra (< 10) via Fortran psfunc.
 *   Step 2: Evaluate Eisenstein & Hu MDM fits (11, 12).
 *   Step 3: Evaluate WDM-suppressed spectra (13, 14).
 *   Step 4: Evaluate Eisenstein & Hu (1998) BAO fit (15).
 *   Step 5: Lazy-load CMBFAST tables (20), build splines, and interpolate.
 *   Step 6: Abort on unrecognized PowerSpectrumType.
 *
 * Not thread-safe: type 20 caches static spline arrays on first call.
 * Exits with EXIT_FAILURE on unsupported parameters or table read errors. */
FLOAT EvaluatePowerSpectrum(FLOAT k, int Species) {
  int i, j, Table, n1;
  FLOAT psval, dummy, x0, x1, y0, y1;
  FILE *fptr;

  /* Step 1: Types < 10 dispatch to generalized Fortran routine psfunc. */

  if (PowerSpectrumType < 10)
    psval = FORTRAN_NAME(psfunc)(&k, &PowerSpectrumType, &OmegaMatterNow, &HubbleConstantNow,
                                 &OmegaHDMNow, &OmegaLambdaNow, &PrimordialIndex, &OmegaBaryonNow,
                                 &Redshift, &Gamma, &Normalization, &GrowthFactor, &kcutoff);

  /* Step 2: Eisenstein & Hu MDM fitting function (1 or 2 neutrinos). */

  else if (PowerSpectrumType == 11 || PowerSpectrumType == 12) {
    // Error check

    if (kcutoff != 0) {
      enzo::print(stderr, "This power spectrum does not support kcutoff.\n");
      exit(EXIT_FAILURE);
    }

    // Initialize cosmology

    int NumberOfNeutrinoSpecies = PowerSpectrumType - 10;

    if (TFmdm_set_cosm(OmegaMatterNow, OmegaBaryonNow, OmegaHDMNow, NumberOfNeutrinoSpecies,
                       OmegaLambdaNow, HubbleConstantNow, Redshift) != 0) {
      enzo::print(stderr, "Error in TFmdm_set_cosm.\n");
      exit(EXIT_FAILURE);
    }

    // Compute transfer function

    psval = TFmdm_onek_mpc(k);

    // Multiply transfer function by power spectrum

    psval = Normalization * enzo::pow(k, PrimordialIndex) * enzo::pow(GrowthFactor * psval, 2);

  }

  /* Step 3: Warm Dark Matter modifier on Eisenstein & Hu (1 neutrino). */
  else if (PowerSpectrumType == 13) {
    /* Error check. */

    if (kcutoff != 0) {
      enzo::print(stderr, "This power spectrum does not support kcutoff.\n");
      exit(EXIT_FAILURE);
    }

    /* Initialize cosmology. */

    int NumberOfNeutrinoSpecies = 1;
    if (TFmdm_set_cosm(OmegaMatterNow, OmegaBaryonNow, OmegaHDMNow, NumberOfNeutrinoSpecies,
                       OmegaLambdaNow, HubbleConstantNow, Redshift) != 0) {
      enzo::print(stderr, "Error in TFmdm_set_cosm.\n");
      exit(EXIT_FAILURE);
    }

    /* Compute transfer function. */

    psval = TFmdm_onek_mpc(k);

    /* compute fitting parameter for WDM power spectrum */
    float WDMAlpha = 0.05 * enzo::pow((OmegaWDMNow / 0.4), 0.15) *
                     enzo::pow((HubbleConstantNow / 0.65), 1.3) * enzo::pow(WDMPartMass, -1.15) *
                     enzo::pow((1.5 / WDMg_x), 0.29);

    /* Multiply transfer function by power spectrum */
    psval = Normalization * enzo::pow(k, PrimordialIndex) * enzo::pow(GrowthFactor * psval, 2);

    psval *= enzo::pow((1.0 + (WDMAlpha * k) * (WDMAlpha * k)), -10.0);

  }

  /* Step 3b: Warm Dark Matter modifier on psfunc PowerSpectrumType = 1. */

  else if (PowerSpectrumType == 14) {
    int WDMPSType = 1;  // corresponds to power spec. type #1

    psval = FORTRAN_NAME(psfunc)(&k, &WDMPSType, &OmegaMatterNow, &HubbleConstantNow, &OmegaHDMNow,
                                 &OmegaLambdaNow, &PrimordialIndex, &OmegaBaryonNow, &Redshift,
                                 &Gamma, &Normalization, &GrowthFactor, &kcutoff);

    /* compute fitting parameter for WDM power spectrum */
    float WDMAlpha = 0.05 * enzo::pow((OmegaWDMNow / 0.4), 0.15) *
                     enzo::pow((HubbleConstantNow / 0.65), 1.3) * enzo::pow(WDMPartMass, -1.15) *
                     enzo::pow((1.5 / WDMg_x), 0.29);

    psval *= enzo::pow((1.0 + (WDMAlpha * k) * (WDMAlpha * k)), -10.0);

  }

  /* Step 4: Eisenstein & Hu (1998) fitting function with BAO wiggles. */

  else if (PowerSpectrumType == 15) {
    // Error check

    if (kcutoff != 0) {
      enzo::print(stderr, "This power spectrum does not support kcutoff.\n");
      exit(EXIT_FAILURE);
    }

    // Initialize cosmology

    int NumberOfNeutrinoSpecies = 1;

    if (TFmdm_set_cosm(OmegaMatterNow, OmegaBaryonNow, OmegaHDMNow, NumberOfNeutrinoSpecies,
                       OmegaLambdaNow, HubbleConstantNow, Redshift) != 0) {
      enzo::print(stderr, "Error in TFmdm_set_cosm.\n");
      exit(EXIT_FAILURE);
    }

    // Compute transfer function
    psval = TF98_onek_mpc(k);

    // Multiply transfer function by power spectrum

    psval = Normalization * enzo::pow(k, PrimordialIndex) * enzo::pow(GrowthFactor * psval, 2);

  }

  /* Step 5: Load CMBFAST tables once and spline-interpolate T(k). */

  else if (PowerSpectrumType == 20) {
    if (!CMBFastAlreadyInput) {
      char char_dummy[MAX_LINE_LENGTH];

      // Loop over the required two tables, 0 is for z=0, 1 is for z=zinit

      for (i = 0; i < 2; i++) {
        // Open CMBFast transfer function

        if ((fptr = fopen(PSFileName[i], "r")) == NULL) {
          enzo::print(stderr, "Error opening CMBFast[{}]: {}\n", i, PSFileName[i]);
          exit(EXIT_FAILURE);
        }

        // Count lines and allocate space

        CMBFastNumberOfPoints[i] = 0;

        while (enzo::fscan_values(fptr, dummy) == 1) {
          CMBFastNumberOfPoints[i]++;
          if (fgets(char_dummy, MAX_LINE_LENGTH, fptr) == NULL)
            break;
        }

        if (debug)
          enzo::print("CMBFast[{}] NumberOfPoints = {}\n", i, CMBFastNumberOfPoints[i]);

        CMBFastWaveNumber[i] = new FLOAT[CMBFastNumberOfPoints[i]];

        for (j = 0; j < 3; j++) {
          CMBFastTransferFunction[i][j] = new FLOAT[CMBFastNumberOfPoints[i]];
          CMBFastTransferSpline[i][j] = new FLOAT[CMBFastNumberOfPoints[i]];
        }
        rewind(fptr);

        /* Read data: k/h, T(CDM), T(baryon), and compute T(mean) =
	   f_cdm*T(CDM) + f_baryon*T(baryon). */

        j = 0;

        while (enzo::fscan_values(fptr, CMBFastWaveNumber[i][j], CMBFastTransferFunction[i][1][j],
                                  CMBFastTransferFunction[i][2][j]) == 3) {
          CMBFastTransferFunction[i][0][j] =
              (OmegaMatterNow - OmegaBaryonNow) / OmegaMatterNow *
                  CMBFastTransferFunction[i][1][j] +
              (OmegaBaryonNow) / OmegaMatterNow * CMBFastTransferFunction[i][2][j];
          CMBFastWaveNumber[i][j++] *= HubbleConstantNow;
          if (fgets(char_dummy, MAX_LINE_LENGTH, fptr) == NULL)  // get rid of rest of line
            break;
        }

        if (j != CMBFastNumberOfPoints[i]) {
          enzo::print(stderr, "Counting error ({}/{}) in {}\n", j, CMBFastNumberOfPoints[i],
                      PSFileName[i]);
          exit(EXIT_FAILURE);
        }

        // Generate spline table

        FLOAT BigNum = 1e32;

        for (j = 0; j < 3; j++)
          FORTRAN_NAME(spline)(CMBFastWaveNumber[i], CMBFastTransferFunction[i][j],
                               &CMBFastNumberOfPoints[i], &BigNum, &BigNum,
                               CMBFastTransferSpline[i][j]);

        // Close file

        fclose(fptr);

      }  // end loop over i

      CMBFastAlreadyInput = TRUE;

    }  // end: if (!CMBFastAlreadyInput)

    // If the redshift = 0, use table 0, otherwise use table 1

    Table = (Redshift == 0) ? 0 : 1;
    n1 = CMBFastNumberOfPoints[Table];

    /* Do a spline look-up to get transfer function.
       (if k is too low, just use 1, if too high to a log extrapolation). */

    if (k < CMBFastWaveNumber[Table][0])
      psval = 1;
    else if (k > CMBFastWaveNumber[Table][n1 - 1]) {
      x0 = log(CMBFastWaveNumber[Table][n1 - 2]);
      x1 = log(CMBFastWaveNumber[Table][n1 - 1]);
      y0 = log(CMBFastTransferFunction[Table][Species][n1 - 2]);
      y1 = log(CMBFastTransferFunction[Table][Species][n1 - 1]);
      psval = exp(y0 + (log(k) - x0) / (x1 - x0) * (y1 - y0));
    } else
      FORTRAN_NAME(splint)(CMBFastWaveNumber[Table], CMBFastTransferFunction[Table][Species],
                           CMBFastTransferSpline[Table][Species], &CMBFastNumberOfPoints[Table], &k,
                           &psval);

    // Multiply transfer function by power spectrum

    //    printf("%"GSYM" %"GSYM"\n", k, psval);
    // psval = Normalization * POW(k, PrimordialIndex) *
    //  (GrowthFactor*psval)*(GrowthFactor*psval); /*(before 7/5/98)*/
    psval =
        Normalization * enzo::pow(k, PrimordialIndex) * psval * psval;  // post-1998 power spectrum!

  }  // end: if (PowerSpectrumType == 20)

  /* Step 6: Reject unrecognized PowerSpectrumType values. */

  else {
    enzo::print(stderr, "PowerSpectrumType = {} unknown.\n", PowerSpectrumType);
    exit(EXIT_FAILURE);
  }

  return psval;
}
