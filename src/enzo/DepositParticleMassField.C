/***********************************************************************
/
/  DEPOSIT PARTICLES INTO PARTICLEMASSFIELD IN THIS GRID AND ALL SUBGRIDS
/
/  written by: Greg Bryan
/  date:       May, 1995
/  modified1:
/
/  PURPOSE:
/
************************************************************************/

#include "preincludes.h"

#include <stdio.h>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "EnzoOpenMP.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "Hierarchy.h"
#include "TopGridData.h"
#include "LevelHierarchy.h"

/* function prototypes */

/*
 * Recursively deposit particle mass from the subgrid subtree rooted at Grid into
 * DepositGrid->GridData->GravitatingMassFieldParticles at DepositTime [code time]. Prints
 * and returns FAIL without throwing when called inside an active OpenMP parallel region.
 */
int DepositParticleMassFieldChildren(HierarchyEntry *DepositGrid, HierarchyEntry *Grid, FLOAT Time);

/*
 * Initialize and clear GravitatingMassFieldParticles (in COMMUNICATION_POST_RECEIVE or
 * COMMUNICATION_SEND_RECEIVE mode) and deposit particles from Grid and all descendant
 * subgrids at TimeMidStep (defaulting to Time + 0.5*dt when < 0). Safe in OpenMP grid loops:
 * prints and returns FAIL instead of throwing ENZO_FAIL when enzo_omp::in_parallel() is true.
 */
int DepositParticleMassField(HierarchyEntry *Grid, FLOAT TimeMidStep) {
  START_LOAD_TIMER;

  /* Get the time and dt for this grid.  Compute time+1/2 dt. */

  if (TimeMidStep < 0)
    TimeMidStep = Grid->GridData->ReturnTime() + 0.5 * Grid->GridData->ReturnTimeStep();

  /* Initialize the gravitating mass field only if in send-receive mode
     (i.e. this routine is called only once) or if in the first of the
     three communication modes (post-receive). */

  if (CommunicationDirection == COMMUNICATION_POST_RECEIVE ||
      CommunicationDirection == COMMUNICATION_SEND_RECEIVE) {
    /* Initialize the gravitating mass field parameters (if necessary). */

    if (Grid->GridData->InitializeGravitatingMassFieldParticles(RefineBy) == FAIL) {
      if (enzo_omp::in_parallel()) {
        enzo::print(stderr, "Error in grid->InitializeGravitatingMassFieldParticles.\n");
        return FAIL;
      }
      ENZO_FAIL("Error in grid->InitializeGravitatingMassFieldParticles.\n");
    }

    /* Clear the GravitatingMassFieldParticles. */

    if (Grid->GridData->ClearGravitatingMassFieldParticles() == FAIL) {
      if (enzo_omp::in_parallel()) {
        enzo::print(stderr, "Error in grid->ClearGravitatingMassFieldParticles.\n");
        return FAIL;
      }
      ENZO_FAIL("Error in grid->ClearGravitatingMassFieldParticles.\n");
    }

    //  fprintf(stderr, "--DepositParticleMassField (Send) Initialize & Clear\n");

  }  // end: if (CommunicationDirection != COMMUNICATION_SEND)

  /* Deposit particles to GravitatingMassFieldParticles in this grid. */

  //  fprintf(stderr, "--DepositParticleMassField Call DepositParticlePositions\n");

  if (Grid->GridData->DepositParticlePositions(Grid->GridData, TimeMidStep,
                                               GRAVITATING_MASS_FIELD_PARTICLES) == FAIL) {
    if (enzo_omp::in_parallel()) {
      enzo::print(stderr, "Error in grid->DepositParticlePositions.\n");
      return FAIL;
    }
    ENZO_FAIL("Error in grid->DepositParticlePositions.\n");
  }

  END_LOAD_TIMER(Grid->GridData, 0);

  /* Recursively deposit particles in children (at TimeMidStep). */

  if (Grid->NextGridNextLevel != NULL)
    if (DepositParticleMassFieldChildren(Grid, Grid->NextGridNextLevel, TimeMidStep) == FAIL) {
      if (enzo_omp::in_parallel()) {
        enzo::print(stderr, "Error in DepositParticleMassFieldChildren.\n");
        return FAIL;
      }
      ENZO_FAIL("Error in DepositParticleMassFieldChildren.\n");
    }

  return SUCCESS;
}

/*
 * Recursively deposit particle mass from the subgrid subtree rooted at Grid into
 * DepositGrid->GridData->GravitatingMassFieldParticles at DepositTime [code time]. Prints
 * and returns FAIL without throwing when called inside an active OpenMP parallel region.
 */
int DepositParticleMassFieldChildren(HierarchyEntry *DepositGrid, HierarchyEntry *Grid,
                                     FLOAT DepositTime) {
  /* Deposit particles in Grid into DepositGrid at the given time. */

  START_LOAD_TIMER;

  if (Grid->GridData->DepositParticlePositions(DepositGrid->GridData, DepositTime,
                                               GRAVITATING_MASS_FIELD_PARTICLES) == FAIL) {
    if (enzo_omp::in_parallel()) {
      enzo::print(stderr, "Error in grid->DepositParticlePositions.\n");
      return FAIL;
    }
    ENZO_FAIL("Error in grid->DepositParticlePositions.\n");
  }

  END_LOAD_TIMER(DepositGrid->GridData, 0);

  /* Next grid on this level. */

  if (Grid->NextGridThisLevel != NULL)
    if (DepositParticleMassFieldChildren(DepositGrid, Grid->NextGridThisLevel, DepositTime) ==
        FAIL) {
      if (enzo_omp::in_parallel()) {
        enzo::print(stderr, "Error in DepositParticleMassFieldChildren(1).\n");
        return FAIL;
      }
      ENZO_FAIL("Error in DepositParticleMassFieldChildren(1).\n");
    }

  /* Recursively deposit particles in children. */

  if (Grid->NextGridNextLevel != NULL)
    if (DepositParticleMassFieldChildren(DepositGrid, Grid->NextGridNextLevel, DepositTime) ==
        FAIL) {
      if (enzo_omp::in_parallel()) {
        enzo::print(stderr, "Error in DepositParticleMassFieldChildren(2).\n");
        return FAIL;
      }
      ENZO_FAIL("Error in DepositParticleMassFieldChildren(2).\n");
    }

  return SUCCESS;
}
