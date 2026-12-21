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
#include "mpi/EnzoMpiCollectives.h"

/* ======================================================================= */
/* Function prototypes. */

int GenerateGridArray(LevelHierarchyEntry *LevelArray[], int level, HierarchyEntry **Grids[]);

/* This routine calculates the normalization for Random Forcing on
   level 0 (since this involves communication). */

int ComputeRandomForcingNormalization(LevelHierarchyEntry *LevelArray[], int level,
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
  int NumberOfGrids = GenerateGridArray(LevelArray, level, &Grids);

  /* Loop over level 0 grids and compute sums over each of the grids. */

  int grid, GlobNum = 9;
  Real *GlobVal = new Real[GlobNum];
  for (int num = 0; num < GlobNum; num++)
    GlobVal[num] = 0.0;
  for (grid = 0; grid < NumberOfGrids; grid++)
    if (Grids[grid]->GridData->PrepareRandomForcingNormalization(GlobVal, GlobNum) == FAIL) {
      ENZO_FAIL("Error in grid->PrepareRandomForcingNormalization.");
    }

  /* Communicate grid-specific sums and compute global sums;
     also communicate min/max Density values concurrently. */

  Real minDens = *(GlobVal + GlobNum - 2);
  Real maxDens = *(GlobVal + GlobNum - 1);
#ifdef USE_MPI
  {
    enzo::mpi::AsyncReduction<Real> sum_red;
    enzo::mpi::AsyncReduction<Real> extremum_red;
    Real extremum_in[2] = {-minDens, maxDens};
    Real extremum_out[2] = {Real(0), Real(0)};
    sum_red.start_allreduce(GlobVal, GlobVal, GlobNum - 2, MPI_SUM, MPI_COMM_WORLD);
    extremum_red.start_allreduce(extremum_in, extremum_out, 2, MPI_MAX, MPI_COMM_WORLD);
    sum_red.wait();
    extremum_red.wait();
    minDens = -extremum_out[0];
    maxDens = extremum_out[1];
  }
#endif

  /* Compute normalization. */

  int numberOfGridZones = 1;
  for (int dim = 0; dim < MetaData->TopGridRank; dim++)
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
