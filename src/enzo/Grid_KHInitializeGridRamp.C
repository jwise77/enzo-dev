/***********************************************************************
/
/  GRID CLASS (INITIALIZE THE GRID FOR KH PROBLEM)
/
/  written by: Cameron Hummels
/  date:       November, 2013
/
/  PURPOSE: Sets the field variables in the domain. Adds ramp between 
/           the two fluids (in density and x-velocity) so transition is 
/           continuous.  Also perturb y-velocity field sinusoidally to 
/           seed KHI. These simulations converge in behavior with increasing
/           resolution unlike the non-ramp method (i.e. KHInitializeGrid).
/           These ICs are based on the paper by:
/           Robertson, Kravtsov, Gnedin, Abel & Rudd 2010
/           N.B. The paper has a typo in the ICs ramp equation, got original
/           from Brant Robertson for this prescription.
/
/  RETURNS: FAIL or SUCCESS
/
************************************************************************/

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "EnzoProblemInitHelpers.h"
#include "phys_constants.h"

// Initializes smoothly ramped 2D Kelvin-Helmholtz initial conditions (Robertson et al.
// 2010) in code units across y = 0.25 and y = 0.75 with Gaussian transition width
// KHRampWidth and sinusoidal v_y = KHPerturbationAmplitude * sin(4*pi*x). Recomputes
// specific internal energy from KHInnerPressure / KHOuterPressure via P / ((Gamma-1)*rho)
// (ignoring KH*InternalEnergy). Runs on the owning MPI rank (host CPU) on pre-allocated
// fields.
int grid::KHInitializeGridRamp(Real KHInnerDensity, Real KHOuterDensity, Real KHInnerInternalEnergy,
                               Real KHOuterInternalEnergy, Real KHPerturbationAmplitude,
                               Real KHInnerVx, Real KHOuterVx, Real KHInnerPressure,
                               Real KHOuterPressure, Real KHRampWidth) {
  if (ProcessorNumber != MyProcessorNumber)
    return SUCCESS;

  /* Find fields: density, total energy, velocity1-3. */

  enzo::init::GridHydroMHDFieldIndices hf;
  if (enzo::init::IdentifyGridHydroMHDFields(*this, hf) == FAIL) {
    ENZO_FAIL("Error in IdentifyGridHydroMHDFields.\n");
  }

  int i, j, k, n = 0;
  FLOAT x, y, KHRampWidth2, DensityDiff, VelocityDiff;
  KHRampWidth2 = KHRampWidth * KHRampWidth;
  DensityDiff = (KHInnerDensity - KHOuterDensity);
  VelocityDiff = (KHInnerVx - KHOuterVx);
  for (k = 0; k < GridDimension[2]; k++)
    for (j = 0; j < GridDimension[1]; j++)
      for (i = 0; i < GridDimension[0]; i++, n++) {
        /* Define coordinates based on absolute frame */
        x = CellLeftEdge[0][i] + 0.5 * CellWidth[0][i];
        y = CellLeftEdge[1][j] + 0.5 * CellWidth[1][j];

        /* everywhere set the sinusoidal perturbation in v_y */
        const Real vy = KHPerturbationAmplitude * sin(4.0 * pi * x);
        const Real vz = (hf.Vel3Num >= 0) ? BaryonField[hf.Vel3Num][n] : Real(0);

        /* set density and velocity fields in "inner region" */
        if (y > 0.25 && y < 0.75) {
          Real rho = KHInnerDensity;
          Real vx = KHInnerVx;

          /* modify the top half of the inner fluid to account for ramp */
          if (y >= 0.5) {
            rho -= DensityDiff * exp((-0.5 / KHRampWidth2) *
                                     pow(y - 0.75 - sqrt(-2.0 * KHRampWidth2 * log(0.5)), 2));
            vx -= VelocityDiff * exp((-0.5 / KHRampWidth2) *
                                     pow(y - 0.75 - sqrt(-2.0 * KHRampWidth2 * log(0.5)), 2));
          } else {
            /* modify the bottom half of the inner fluid to account for ramp */
            rho -= DensityDiff * exp((-0.5 / KHRampWidth2) *
                                     pow(y - 0.25 + sqrt(-2.0 * KHRampWidth2 * log(0.5)), 2));
            vx -= VelocityDiff * exp((-0.5 / KHRampWidth2) *
                                     pow(y - 0.25 + sqrt(-2.0 * KHRampWidth2 * log(0.5)), 2));
          }

          /* set the energy in the "inner region" to be thermal + kinetic (+ MHD) */
          const Real e_int = KHInnerPressure / ((Gamma - 1.0) * rho);
          enzo::init::WriteCellHydroMHDState(*this, hf, n, rho, e_int, vx, vy, vz);

          /* set density and velocity fields in "outer region" */
        } else {
          Real rho = KHOuterDensity;
          Real vx = KHOuterVx;

          /* modify the top half of the outer fluid to account for ramp */
          if (y >= 0.5) {
            rho += DensityDiff * exp((-0.5 / KHRampWidth2) *
                                     pow(y - 0.75 + sqrt(-2.0 * KHRampWidth2 * log(0.5)), 2));
            vx += VelocityDiff * exp((-0.5 / KHRampWidth2) *
                                     pow(y - 0.75 + sqrt(-2.0 * KHRampWidth2 * log(0.5)), 2));
          } else {
            /* modify the bottom half of the outer fluid to account for ramp */
            rho += DensityDiff * exp((-0.5 / KHRampWidth2) *
                                     pow(y - 0.25 - sqrt(-2.0 * KHRampWidth2 * log(0.5)), 2));
            vx += VelocityDiff * exp((-0.5 / KHRampWidth2) *
                                     pow(y - 0.25 - sqrt(-2.0 * KHRampWidth2 * log(0.5)), 2));
          }

          /* set the energy in the "outer region" to be thermal + kinetic (+ MHD) */
          const Real e_int = KHOuterPressure / ((Gamma - 1.0) * rho);
          enzo::init::WriteCellHydroMHDState(*this, hf, n, rho, e_int, vx, vy, vz);
        }
      }
  return SUCCESS;
}
