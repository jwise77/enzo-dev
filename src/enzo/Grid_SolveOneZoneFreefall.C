/***********************************************************************
/
/  GRID CLASS (SOLVE THE ANALYTICAL SOLUTION FOR FREE-FALL COLLAPSE)
/
/  written by: Britton Smith
/  date:       October, 2010
/  modified1:  
/
/  PURPOSE:
/
/  RETURNS:
/    SUCCESS or FAIL
/
************************************************************************/

#include <stdio.h>
#include <math.h>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "fortran.def"
#include "CosmologyParameters.h"
#include "phys_constants.h"

Eint CosmologyComputeExpansionFactor(FLOAT time, FLOAT *a, FLOAT *dadt);
Eint GetUnits(Real *DensityUnits, Real *LengthUnits, Real *TemperatureUnits, Real *TimeUnits,
              Real *VelocityUnits, FLOAT Time);
Eint FindField(Eint field, Eint farray[], Eint numfields);

Eint grid::SolveOneZoneFreefall() {
  /* Return if this doesn't concern us. */

  if (ProcessorNumber != MyProcessorNumber)
    return SUCCESS;

  if (NumberOfBaryonFields == 0)
    return SUCCESS;

  this->DebugCheck("SolveRadiativeCooling");

  /* Declarations */

  Eint DensNum, GENum, TENum, Vel1Num, Vel2Num, Vel3Num, B1Num, B2Num, B3Num;
  Eint DeNum, HINum, HIINum, HeINum, HeIINum, HeIIINum, HMNum, H2INum, H2IINum, DINum, DIINum,
      HDINum;
  FLOAT a = 1.0, dadt;

  /* Find fields: density, total energy, velocity1-3. */

  if (this->IdentifyPhysicalQuantities(DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum, B1Num,
                                       B2Num, B3Num) == FAIL) {
    ENZO_FAIL("Error in IdentifyPhysicalQuantities.");
  }

  /* Find Multi-species fields. */

  if (MultiSpecies)
    if (IdentifySpeciesFields(DeNum, HINum, HIINum, HeINum, HeIINum, HeIIINum, HMNum, H2INum,
                              H2IINum, DINum, DIINum, HDINum) == FAIL) {
      ENZO_FAIL("Error in grid->IdentifySpeciesFields.");
    }

  /* Compute size of the current grid. */

  Eint i, j, k, t, index, dim, size = 1;
  for (dim = 0; dim < GridRank; dim++) {
    size *= GridDimension[dim];
  }

  /* If using cosmology, compute the expansion factor and get units. */

  Real TemperatureUnits = 1, DensityUnits = 1, LengthUnits = 1, VelocityUnits = 1, TimeUnits = 1;

  if (ComovingCoordinates) {
    if (CosmologyComputeExpansionFactor(Time + 0.5 * dtFixed, &a, &dadt) == FAIL) {
      ENZO_FAIL("Error in CosmologyComputeExpansionFactors.");
    }
  }

  if (GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits, Time) ==
      FAIL) {
    ENZO_FAIL("Error in GetUnits.");
  }

  /* Get gamma field for updating densities and energies. */

  Real *gamma_field = new Real[size];
  if (this->ComputeGammaField(gamma_field) == FAIL) {
    ENZO_FAIL("Error in grid->ComputeGammaField.\n");
  }

  /* Compute pressure field. */
  Real *pressure = new Real[size];
  if (this->ComputePressure(Time, pressure) == FAIL) {
    ENZO_FAIL("Error in grid->ComputePressure.\n");
  }

  /* Compute ratio of pressure gradient force to graviational force.
     Equation 9 of Omukai et al (2005). */

  Real *force_factor = new Real[size];
  if (this->ComputeOneZoneCollapseFactor(force_factor) == FAIL) {
    ENZO_FAIL("Error in ComputeOneZoneCollapseFactor.\n");
  }

  /* Metal cooling codes. */

  Eint MetalNum = 0, SNColourNum = 0;
  Eint MetalFieldPresent = FALSE;

  // First see if there's a metal field (so we can conserve species in
  // the solver)
  MetalNum = FindField(Metallicity, FieldType, NumberOfBaryonFields);
  SNColourNum = FindField(SNColour, FieldType, NumberOfBaryonFields);
  MetalFieldPresent = (MetalNum != -1 || SNColourNum != -1);

  /* Calculate new density and energy. */

  Real NewDensity, DensityRatio;
  Real FreefallTimeConstant = enzo::pow(((32 * GravitationalConstant) / (3 * pi)), 0.5);

  /* Initialize pressure and density history. */
  for (t = 0; t < 3; t++) {
    if (freefall_density[t] == NULL) {
      freefall_density[t] = new Real[size];
      freefall_pressure[t] = new Real[size];
      break;
    }
  }

  for (t = enzo::min(2, t); t > 0; t--) {
    for (i = 0; i < size; i++) {
      freefall_density[t][i] = freefall_density[t - 1][i];
      freefall_pressure[t][i] = freefall_pressure[t - 1][i];
    }
  }

  // move current values into t-1
  for (i = 0; i < size; i++) {
    freefall_density[0][i] = BaryonField[DensNum][i];
    freefall_pressure[0][i] = pressure[i];
  }

  Eint max_rho_index = -1;
  Real max_rho = -1.0;
  for (k = GridStartIndex[2]; k <= GridEndIndex[2]; k++) {      // nothing
    for (j = GridStartIndex[1]; j <= GridEndIndex[1]; j++) {    // metallicity
      for (i = GridStartIndex[0]; i <= GridEndIndex[0]; i++) {  // energy
        index = i + j * GridDimension[0] + k * GridDimension[0] * GridDimension[1];
        if (BaryonField[DensNum][index] > max_rho) {
          max_rho = BaryonField[DensNum][index];
          max_rho_index = index;
        }
      }
    }
  }

  /* Update all cells. */

  for (k = GridStartIndex[2]; k <= GridEndIndex[2]; k++) {      // nothing
    for (j = GridStartIndex[1]; j <= GridEndIndex[1]; j++) {    // metallicity
      for (i = GridStartIndex[0]; i <= GridEndIndex[0]; i++) {  // energy

        index = i + j * GridDimension[0] + k * GridDimension[0] * GridDimension[1];

        /* Modify the equation for free-fall collapse with a factor 
	   taking into account the ratio of pressure gradient force 
	   to gravity following Equation 9 from Omukai et al. (2005). */

        NewDensity = enzo::pow(
            (enzo::pow(BaryonField[DensNum][index], -0.5) -
             (0.5 * FreefallTimeConstant * dtFixed * enzo::pow((1 - force_factor[index]), 0.5))),
            -2.);
        DensityRatio = NewDensity / BaryonField[DensNum][index];

        /* Update enegy. */

        BaryonField[TENum][index] += (Gamma - 1) * BaryonField[TENum][index] *
                                     FreefallTimeConstant *
                                     enzo::pow(BaryonField[DensNum][index], 0.5) * dtFixed;
        if (DualEnergyFormalism) {
          BaryonField[GENum][index] = BaryonField[TENum][index];
        }

        /* Update density. */

        BaryonField[DensNum][index] = NewDensity;

        if (index == max_rho_index) {
          enzo::print(stderr, "One-zone collapse: rho[{}, {}, {}] = {:e} g/cm^3, f = {:f}", i, j, k,
                      (BaryonField[DensNum][index] * DensityUnits), force_factor[index]);
        }

        /* Update species fields. */

        if (MultiSpecies) {
          BaryonField[DeNum][index] *= DensityRatio;
          BaryonField[HINum][index] *= DensityRatio;
          BaryonField[HIINum][index] *= DensityRatio;
          BaryonField[HeINum][index] *= DensityRatio;
          BaryonField[HeIINum][index] *= DensityRatio;
          BaryonField[HeIIINum][index] *= DensityRatio;
          if (MultiSpecies > 1) {
            BaryonField[HMNum][index] *= DensityRatio;
            BaryonField[H2INum][index] *= DensityRatio;
            BaryonField[H2IINum][index] *= DensityRatio;
            if (index == max_rho_index) {
              enzo::print(stderr, ", f_H2 = {:e}",
                          (BaryonField[H2INum][index] / BaryonField[DensNum][index]));
            }
          }
          if (MultiSpecies > 2) {
            BaryonField[DINum][index] *= DensityRatio;
            BaryonField[DIINum][index] *= DensityRatio;
            BaryonField[HDINum][index] *= DensityRatio;
          }
        }

        if (MetalFieldPresent) {
          BaryonField[MetalNum][index] *= DensityRatio;
          if (MultiMetals) {
            BaryonField[MetalNum + 1][index] *= DensityRatio;
            BaryonField[MetalNum + 2][index] *= DensityRatio;
          }
        }

        if (index == max_rho_index) {
          enzo::print(stderr, ".\n");
        }

      }  // i
    }  // j
  }  // k

  delete[] gamma_field;
  delete[] pressure;
  delete[] force_factor;

  return SUCCESS;
}
