/***********************************************************************
/
/  GRID CLASS (FLAG CELLS TO BE REFINED BY OPTICAL DEPTH)
/
/  written by: John H. Wise
/  date:       December, 2005
/  modified1:
/
/  PURPOSE:
/
/  RETURNS:
/    number of flagged cells, or -1 on failure
/
************************************************************************/

#include <stdlib.h>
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
#include "phys_constants.h"

/* function prototypes */

Eint GetUnits(Real *DensityUnits, Real *LengthUnits, Real *TemperatureUnits, Real *TimeUnits,
              Real *VelocityUnits, FLOAT Time);

#define MAX_TAU 1

Eint grid::FlagCellsToBeRefinedByOpticalDepth() {
  /* declarations */

  Eint i, j, k, dim;

  /* error check */

  if (FlaggingField == NULL) {
    ENZO_FAIL("Flagging Field is undefined.\n");
  }

  /* compute size */

  Eint size = 1;
  for (dim = 0; dim < GridRank; dim++)
    size *= GridDimension[dim];

  /* Find Multi-species fields. */

  Eint DeNum, HINum, HIINum, HeINum, HeIINum, HeIIINum, HMNum, H2INum, H2IINum, DINum, DIINum,
      HDINum;
  if (IdentifySpeciesFields(DeNum, HINum, HIINum, HeINum, HeIINum, HeIIINum, HMNum, H2INum, H2IINum,
                            DINum, DIINum, HDINum) == FAIL) {
    ENZO_FAIL("Error in grid->IdentifySpeciesFields.\n");
  }

  /* Find radiative transfer fields. */

  Eint kphHINum, gammaNum, kphHeINum, kphHeIINum, kdissH2INum, kphHMNum, kdissH2IINum;
  IdentifyRadiativeTransferFields(kphHINum, gammaNum, kphHeINum, kphHeIINum, kdissH2INum, kphHMNum,
                                  kdissH2IINum);

  /* Get density units. */

  Real DensityUnits, LengthUnits, VelocityUnits, TimeUnits, TemperatureUnits;

  if (GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits, Time) ==
      FAIL) {
    ENZO_FAIL("Error in GetUnits.\n");
  }

  /* Calculate conversion factor to optical depth */

  Real ConvertToProperNumberDensity = (Real)(double(DensityUnits) / double(mh));
  Real OpticalDepthConversion =
      ConvertToProperNumberDensity * CellWidth[0][0] * sigmaHI * LengthUnits;

  Real tau1;

  /* Loop over grid. */

  Eint NumberOfFlaggedCells_TAU = 0;
  Eint index;
  Real avgTau = 0, avg_kph = 0;
  Real minTau = 1e20, maxTau = -1e20;
  Real minkph = 1e20, maxkph = -1e20;

  //  for (dim = 0; dim < GridRank; dim++) {

  for (k = GridStartIndex[2]; k <= GridEndIndex[2]; k++)
    for (j = GridStartIndex[1]; j <= GridEndIndex[1]; j++) {
      index = (j + k * GridDimension[1]) * GridDimension[0];
      for (i = GridStartIndex[0]; i <= GridEndIndex[0]; i++) {
        tau1 = OpticalDepthConversion * BaryonField[HINum][index + i];
        if (BaryonField[kphHINum][index + i] > tiny_number &&  // inv_dt_sec &&
            //	      max(tau0, MAX(tau1,tau2)) > MAX_TAU) {
            tau1 > MAX_TAU) {
          FlaggingField[index + i]++;
          NumberOfFlaggedCells_TAU++;

          avgTau += tau1;  //tau0 + tau1 + tau2;
          avg_kph += BaryonField[kphHINum][index + i];
          minTau = enzo::min(tau1, minTau);
          maxTau = enzo::max(tau1, maxTau);
          minkph = enzo::min(BaryonField[kphHINum][index + i], minkph);
          maxkph = enzo::max(BaryonField[kphHINum][index + i], maxkph);

          //	    if (dim == 0)
          //	      printf("FlagTau: kph = %" FSYM", idx = %" ISYM"/%" ISYM" %" ISYM"/%" ISYM" %" ISYM"/%" ISYM" (%" ISYM")\n",
          //		     BaryonField[kphHINum][index+i], i, GridDimension[0],
          //		     j, GridDimension[1], k, GridDimension[2], index+i);

          /* Flag boundary cells, but don't flag ghost cells */

          //	    if (k > GridStartIndex[2] && j > GridStartIndex[1] &&
          //		i > GridStartIndex[0])
          //	      FlaggingField[index-offset]++;
          //
          //	    if (k < GridEndIndex[2] && j < GridEndIndex[1] &&
          //		i < GridEndIndex[0])
          //	      FlaggingField[index+offset]++;

        } /* ENDIF flag */
      } /* ENDFOR i */
    } /* ENDFOR j */

  //    offset *= GridDimension[dim];

  //  } /* ENDFOR dimesnions */

  /* Count number of flagged Cells. */

  Eint NumberOfFlaggedCells = 0;
  for (i = 0; i < size; i++)
    if (FlaggingField[i] > 0)
      NumberOfFlaggedCells++;

  if (NumberOfFlaggedCells_TAU) {
    enzo::print(stdout, "FlagCellsOpticalDepth: {}\n", NumberOfFlaggedCells_TAU);
    enzo::print(stdout, "FlagCellsOpticalDepth: avg(kph) = {:g}, avg(tau) = {:g}\n",
                avg_kph / (NumberOfFlaggedCells_TAU), avgTau / NumberOfFlaggedCells_TAU);
    enzo::print(stdout, "FlagCellsOpticalDepth: MIN(kph) = {:g}, MAX(kph) = {:g}\n", minkph,
                maxkph);
    enzo::print(stdout, "FlagCellsOpticalDepth: MIN(tau) = {:g}, MAX(tau) = {:g}\n", minTau,
                maxTau);
  }

  return NumberOfFlaggedCells;
}
