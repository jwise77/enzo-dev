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
#include "EnzoGridContext.h"
#include "phys_constants.h"

/* function prototypes */

#define MAX_TAU 1

// Flags active cells that are both photoionized (kphHI > tiny_number) and optically thick to
// H I ionizing radiation (tau = n_HI * dx * sigmaHI > MAX_TAU). Converts code density to proper
// H I number density (cm^-3) and cell width to proper cm via PhysicsContext units; requires
// baryon fields on host when local and returns total flagged cells across the grid.
int grid::FlagCellsToBeRefinedByOpticalDepth() {
  if (MyProcessorNumber == ProcessorNumber) {
    this->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
  }
  int i, j, k;

  if (FlaggingField == NULL) {
    ENZO_FAIL("Flagging Field is undefined.\n");
  }

  enzo::ctx::PhysicsContextOptions opts;
  opts.include_hydro = false;
  opts.require_species = true;
  opts.include_rt = true;
  opts.include_units = true;
  const auto ctx = this->BuildPhysicsContext(opts);
  const int size = ctx.size;
  const int HINum = ctx.species.HI;
  const int kphHINum = ctx.rt.kphHI;

  /* Calculate conversion factor to optical depth */

  Real ConvertToProperNumberDensity = (Real)(double(ctx.units.DensityUnits) / double(mh));
  Real OpticalDepthConversion =
      ConvertToProperNumberDensity * CellWidth[0][0] * sigmaHI * ctx.units.LengthUnits;

  Real tau1;

  /* Loop over grid. */

  int NumberOfFlaggedCells_TAU = 0;
  int index;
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

  int NumberOfFlaggedCells = 0;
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
