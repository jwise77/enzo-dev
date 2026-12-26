/***********************************************************************
/
/  INITIALIZE LOCAL COMPONENTS OF A NEW SIMULATION
/
/  written by: Daniel Reynolds
/  date:       April 2006
/
/  PURPOSE:
/
/  RETURNS: SUCCESS or FAIL
/
************************************************************************/

// This routine intializes the local components of a new simulation

#include <string.h>
#include <stdio.h>

#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "Hierarchy.h"
#include "TopGridData.h"

// Function prototypes

int CosmologySimulationReInitialize(HierarchyEntry *TopGrid, TopGridData &MetaData);

int NestedCosmologySimulationReInitialize(HierarchyEntry *TopGrid, TopGridData &MetaData);

int TurbulenceSimulationReInitialize(HierarchyEntry *TopGrid, TopGridData &MetaData);

int ParallelFDMCollapseReInitialize(HierarchyEntry *TopGrid,
                                    TopGridData &MetaData);  //FDM collapse, ParallelIo

/* Dispatch rank-local post-partitioning re-initialization when starting from
   scratch (restart == 0) with ParallelRootGridIO enabled, reading distributed
   initial conditions onto TopGrid subgrids (ProblemType 30, 60, and 192;
   executed collectively across MPI ranks). */
int InitializeLocal(int restart, HierarchyEntry &TopGrid, TopGridData &MetaData) {
  // Call local problem initializer
  if (debug)
    enzo::print("InitializeLocal: Starting problem initialization.\n");

  // For problem 30 if starting from scratch, using ParallelGridIO,
  // read in data only after partitioning the grid

  if (!restart) {
    if (debug)
      if (ParallelRootGridIO == TRUE && ProblemType == 30) {
        if (PartitionNestedGrids) {
          enzo::print("InitializeLocal: Re-initialize NestedCosmologySimulation\n");
        } else {
          enzo::print("InitializeLocal: Re-initialize CosmologySimulation\n");
        }
      }

    if (ParallelRootGridIO == TRUE && ProblemType == 30) {
      if (PartitionNestedGrids) {
        if (NestedCosmologySimulationReInitialize(&TopGrid, MetaData) == FAIL) {
          ENZO_FAIL("Error in NestedCosmologySimulationReInitialize.\n");
        }
      } else {
        if (CosmologySimulationReInitialize(&TopGrid, MetaData) == FAIL) {
          ENZO_FAIL("Error in CosmologySimulationReInitialize.\n");
        }
      }
    }
  }

  // For problem 60 if starting from scratch, using ParallelGridIO,
  // read in data only after partitioning grid.

  if (!restart) {
    if (ParallelRootGridIO == TRUE && ProblemType == 60)
      if (TurbulenceSimulationReInitialize(&TopGrid, MetaData) == FAIL) {
        ENZO_FAIL("Error in TurbulenceSimulationReInitialize.\n");
      }
  }

  if (!restart) {
    if (ParallelRootGridIO == TRUE && ProblemType == 192)
      if (ParallelFDMCollapseReInitialize(&TopGrid, MetaData) == FAIL) {
        ENZO_FAIL("Error in ParallelFDMCollapseReInitialize.\n");
      }
  }

  // Insert new problem intializer here...

  if (debug)

    enzo::print("InitializeLocal: Finished problem initialization.\n");

  return SUCCESS;
}
