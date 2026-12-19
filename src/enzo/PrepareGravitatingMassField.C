/***********************************************************************
/
/  PREPARE THE GRAVITATING MASS FIELD
/
/  written by: Greg Bryan
/  date:       January, 1998
/  modified1:
/
/  PURPOSE:
/
************************************************************************/

#ifdef USE_MPI
#include "mpi.h"
#endif /* USE_MPI */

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
#include "FastSiblingLocator.h"
#include "Hierarchy.h"
#include "LevelHierarchy.h"
#include "TopGridData.h"
#include "communication.h"

/* function prototypes */

#ifndef FAST_SIB
Eint CopyOverlappingParticleMassFields(grid *CurrentGrid, TopGridData *MetaData,
                                       LevelHierarchyEntry *LevelArray[], Eint level);
#endif
Eint DepositBaryons(HierarchyEntry *Grid, FLOAT When);

/* EvolveHierarchy function */

Eint PrepareGravitatingMassField1(HierarchyEntry *Grid) {
  /* declarations */

  Eint RefinementFactor = RefineBy;
  grid *CurrentGrid = Grid->GridData;

  START_LOAD_TIMER;

  /* Gravity: initialize and clear the gravitating mass field. */

  if (CommunicationDirection == COMMUNICATION_POST_RECEIVE ||
      CommunicationDirection == COMMUNICATION_SEND_RECEIVE) {
    if (CurrentGrid->InitializeGravitatingMassField(RefinementFactor) == FAIL) {
      if (enzo_omp::in_parallel()) {
        enzo::print(stderr, "Error in grid->InitializeGravitatingMassField.\n");
        return FAIL;
      }
      ENZO_FAIL("Error in grid->InitializeGravitatingMassField.\n");
    }
    CurrentGrid->ClearGravitatingMassField();
  }

  /* Baryons: copy parent density (no interpolation) to regions in
     GravitatingMassField which are beyond the boundary of the current grid. */

  CommunicationReceiveCurrentDependsOn = COMMUNICATION_NO_DEPENDENCE;
  if (Grid->ParentGrid != NULL)
    if (CurrentGrid->CopyParentToGravitatingFieldBoundary(Grid->ParentGrid->GridData) == FAIL) {
      if (enzo_omp::in_parallel()) {
        enzo::print(stderr, "Error in grid->CopyParentToGravitatingFieldBoundary.\n");
        return FAIL;
      }
      ENZO_FAIL("Error in grid->CopyParentToGravitatingFieldBoundary.\n");
    }
  //  if (CommunicationReceiveIndex != CommunicationReceiveIndexLast)
  //    CommunicationReceiveCurrentDependsOn = CommunicationReceiveIndex-1;

  END_LOAD_TIMER(CurrentGrid, 0);
  return SUCCESS;
}

/************************************************************************/

#ifdef FAST_SIB
Eint PrepareGravitatingMassField2a(HierarchyEntry *Grid, Eint grid1, SiblingGridList SiblingList[],
                                   TopGridData *MetaData, Eint level, FLOAT When)
#else
Eint PrepareGravitatingMassField2a(HierarchyEntry *Grid, TopGridData *MetaData,
                                   LevelHierarchyEntry *LevelArray[], Eint level, FLOAT When)
#endif
{

  /* declarations */

  Eint grid2;
  grid *CurrentGrid = Grid->GridData;

  START_LOAD_TIMER;

  /* Baryons: deposit mass into GravitatingMassField. */

  // IF STATEMENT HERE TO MAKE IT SO NO GAS CONTRIBUTES TO GRAVITY
  if (!SelfGravityGasOff) {
    if (DepositBaryons(Grid, When) == FAIL) {
      if (enzo_omp::in_parallel()) {
        enzo::print(stderr, "Error in DepositBaryons\n");
        return FAIL;
      }
      ENZO_FAIL("Error in DepositBaryons\n");
      enzo::print("      Potential calculated for the gas\n");
    }
  }

  /* Particles: go through all the other grids on this level and add all
     their overlapping GravitatingMassFieldParticles to this grid's
     GravitatingMassField.  Handle periodicity properly. */

  //  fprintf(stderr, "  PGMF - CopyOverlappingParticleMassField\n");

#ifdef FAST_SIB
  for (grid2 = 0; grid2 < SiblingList[grid1].NumberOfSiblings; grid2++)
    if (CurrentGrid->CheckForOverlap(
            SiblingList[grid1].GridList[grid2], MetaData->LeftFaceBoundaryCondition,
            MetaData->RightFaceBoundaryCondition, &grid::AddOverlappingParticleMassField) == FAIL) {
      enzo::print(stderr, "Error in grid->AddOverlappingParticleMassFields.\n");
    }
  //  for (grid2 = 0; grid2 < SiblingList[grid1].NumberOfSiblings; grid2++)
  //fprintf(stderr,"grid %" ISYM " %" ISYM "\n", grid1, grid2);

#else
  if (CopyOverlappingParticleMassFields(CurrentGrid, MetaData, LevelArray, level) == FAIL) {
    if (enzo_omp::in_parallel()) {
      enzo::print(stderr, "Error in CopyOverlappingParticleMassFields.\n");
      return FAIL;
    }
    ENZO_FAIL("Error in CopyOverlappingParticleMassFields.\n");
  }
#endif

  /* If we are using comoving coordinates, we must adjust the source term. */

  if (CommunicationDirection == COMMUNICATION_SEND ||
      CommunicationDirection == COMMUNICATION_SEND_RECEIVE) {
    if (ComovingCoordinates)
      if (CurrentGrid->ComovingGravitySourceTerm() == FAIL) {
        if (enzo_omp::in_parallel()) {
          enzo::print(stderr, "Error in grid->ComovingGravitySourceTerm.\n");
          return FAIL;
        }
        ENZO_FAIL("Error in grid->ComovingGravitySourceTerm.\n");
      }

  }  // end: if (CommunicationDirection != COMMUNICATION_SEND)

  END_LOAD_TIMER(CurrentGrid, 0);
  return SUCCESS;
}

/************************************************************************/

Eint PrepareGravitatingMassField2b(HierarchyEntry *Grid, Eint level) {
  /* declarations */

  grid *CurrentGrid = Grid->GridData;
  START_LOAD_TIMER;

  CommunicationReceiveCurrentDependsOn = COMMUNICATION_NO_DEPENDENCE;
  if (level > 0)

    CurrentGrid->PreparePotentialField(Grid->ParentGrid->GridData);

  END_LOAD_TIMER(CurrentGrid, 0);
  return SUCCESS;
}
