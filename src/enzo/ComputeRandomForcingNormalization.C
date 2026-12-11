/***********************************************************************
/
/  COMPUTE RANDOM FORCING NORMALIZATION
/
/  written by: Alexei Kritsuk
/  date:       January, 2004
/  modified1:
/
/  PURPOSE:
/
************************************************************************/
#ifdef USE_MPI
#include "mpi.h"
#endif /* USE_MPI */

#include <stdlib.h>
#include <stdio.h>
#include <math.h>
#include "ErrorExceptions.h"
#include "performance.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "Hierarchy.h"
#include "TopGridData.h"
#include "LevelHierarchy.h"
#include "CommunicationUtilities.h"

/* ======================================================================= */
/* Function prototypes. */

Eint GenerateGridArray(LevelHierarchyEntry *LevelArray[], Eint level, HierarchyEntry **Grids[]);

/* This routine calculates the normalization for Random Forcing on
   level 0 (since this involves communication). */

Eint ComputeRandomForcingNormalization(LevelHierarchyEntry *LevelArray[], Eint level,
                                       TopGridData *MetaData, Real *norm, Real *pTopGridTimeStep) {
  /* Return if this does not concern us */
  if (!RandomForcing)
    return SUCCESS;

  LCAPERF_START("ComputeRandomForcingNormalization");

  /* If level is above 0 then complain: forcing will only work on level 0
     grid(s). */

  if ((MetaData->CycleNumber <= 0) || (level != 0)) {
    LCAPERF_STOP("ComputeRandomForcingNormalization");
    return SUCCESS;
  }

  /* Create an array (Grids) of all the grids on level 0. */

  HierarchyEntry **Grids;
  Eint NumberOfGrids = GenerateGridArray(LevelArray, level, &Grids);

  /* Loop over level 0 grids and compute sums over each of the grids. */

  Eint grid, GlobNum = 9;
  Real *GlobVal = new Real[GlobNum];
  for (Eint num = 0; num < GlobNum; num++)
    GlobVal[num] = 0.0;
  for (grid = 0; grid < NumberOfGrids; grid++)
    if (Grids[grid]->GridData->PrepareRandomForcingNormalization(GlobVal, GlobNum) == FAIL) {
      ENZO_FAIL("Error in grid->PrepareRandomForcingNormalization.");
    }

  /* Communicate grid-specific sums and compute global sums;
     also communicate min/max Density values. */

  CommunicationAllSumValues(GlobVal, GlobNum - 2);
  Real minDens = CommunicationMinValue(*(GlobVal + GlobNum - 2));
  Real maxDens = CommunicationMaxValue(*(GlobVal + GlobNum - 1));

  /* Compute normalization. */

  Eint numberOfGridZones = 1;
  for (Eint dim = 0; dim < MetaData->TopGridRank; dim++)
    numberOfGridZones *= MetaData->TopGridDims[dim];

  Real dt = LevelArray[level]->GridData->ReturnTimeStep();
  *pTopGridTimeStep = dt;
  if (RandomForcingEdot == 0.0)
    *norm = 0.0;
  else
    *norm = (sqrt(GlobVal[0] * GlobVal[0] +
                  GlobVal[1] * dt * RandomForcingEdot * 2.0 * numberOfGridZones) -
             GlobVal[0]) /
            GlobVal[1];

  if (debug)
    enzo::print("RandomForcingNormalization {:.10g}\n", *norm);
  if (debug)
    enzo::print("RandomForcingGlobals: E_k {:g} M_m {:g} M_v {:g} \n",
                0.5 * GlobVal[4] / numberOfGridZones, sqrt(GlobVal[2] / numberOfGridZones),
                sqrt(GlobVal[3] / numberOfGridZones));

  /* Output results for level 0 grids. */

  if (MetaData->CycleSkipGlobalDataDump != 0)
    if (MyProcessorNumber == ROOT_PROCESSOR &&
        MetaData->CycleNumber % MetaData->CycleSkipGlobalDataDump == 0.0) {
      FILE *Fptr;
      if ((Fptr = fopen("randomForcing.out", "a")) == NULL)
        ERROR_MESSAGE;
      enzo::print(Fptr, "{} {:9.6f} ", MetaData->CycleNumber, MetaData->Time);
      enzo::print(Fptr, " {:9.3g}", GlobVal[0]);
      enzo::print(Fptr, " {:9.3g}", GlobVal[1]);
      enzo::print(Fptr, " {:9.3g}", GlobVal[2]);
      enzo::print(Fptr, " {:9.3g}", GlobVal[3]);
      enzo::print(Fptr, " {:9.3g}", GlobVal[4]);
      enzo::print(Fptr, " {:9.3g}", GlobVal[5]);
      enzo::print(Fptr, " {:9.3g}", GlobVal[6]);
      enzo::print(Fptr, " {:9.3g}", GlobVal[7]);
      enzo::print(Fptr, " {:9.3g}", GlobVal[8]);
      enzo::print(Fptr, " {:9.6f}", 0.50 * GlobVal[4] / numberOfGridZones);  // kinetic energy
      enzo::print(Fptr, " {:9.6f}",
                  sqrt(GlobVal[2] / numberOfGridZones));  // mass weighted rms Mach
      enzo::print(Fptr, " {:9.6f}",
                  sqrt(GlobVal[3] / numberOfGridZones));  // volume weighed rms Mach
      enzo::print(Fptr, " {:9.6f}", sqrt(GlobVal[5] / numberOfGridZones));  // rms Velocity
      enzo::print(Fptr, " {:9.6f}", sqrt(GlobVal[6] / numberOfGridZones));  // Density variance
      enzo::print(Fptr, " {:9.6f} {:10.5f}\n", minDens, maxDens);           // min/max Density
      fclose(Fptr);
    }

  /* clean up. */

  delete[] GlobVal;

  LCAPERF_STOP("ComputeRandomForcingNormalization");
  return SUCCESS;
}
