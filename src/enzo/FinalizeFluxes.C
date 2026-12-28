
#ifdef USE_MPI
#include "mpi.h"
#endif /* USE_MPI */

#include <stdlib.h>
#include <stdio.h>
#include <unistd.h>
#include <math.h>

#include "performance.h"
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "Hierarchy.h"
#include "EnzoLevelPipeline.h"
#include "TopGridData.h"
#include "LevelHierarchy.h"
#include "CommunicationUtilities.h"

void DeleteFluxes(fluxes *Fluxes);
/* Accumulates subgrid boundary flux estimates into each local grid's BoundaryFluxes when
   FluxCorrection is active (preferring the batched GPU device path AddToBoundaryFluxesLevelDevice
   with OpenMP cleanup when available, else host Grid::AddToBoundaryFluxes), frees local subgrid
   fluxes via DeleteFluxes, and releases SubgridFluxesEstimate via ReleaseLevelFluxArena or
   manual per-grid deletion. Returns SUCCESS. */
int FinalizeFluxes(HierarchyEntry *Grids[], fluxes **SubgridFluxesEstimate[], int NumberOfGrids,
                   int NumberOfSubgrids[]) {
  int grid1, subgrid;
  const bool batched_add =
      FluxCorrection && enzo::level::LevelPipeline::AddToBoundaryFluxesLevelDevice(
                            Grids, SubgridFluxesEstimate, NumberOfGrids, NumberOfSubgrids);
  if (batched_add) {
    // Device-only flux slabs free cleanly in a single pass without 8-thread pool mutex contention.
    for (int g = 0; g < NumberOfGrids; g++) {
      if (MyProcessorNumber == Grids[g]->GridData->ReturnProcessorNumber()) {
        for (int sg = 0; sg < NumberOfSubgrids[g]; sg++) {
          DeleteFluxes(SubgridFluxesEstimate[g][sg]);
        }
      }
    }
  } else {
    for (grid1 = 0; grid1 < NumberOfGrids; grid1++) {
      // Only process/deallocate fluxes for local grids

      if (MyProcessorNumber == Grids[grid1]->GridData->ReturnProcessorNumber()) {
        if (FluxCorrection)
          if (Grids[grid1]->GridData->AddToBoundaryFluxes(
                  SubgridFluxesEstimate[grid1][NumberOfSubgrids[grid1] - 1]) == FAIL) {
            ENZO_FAIL("Error in grid->AddToBoundaryFluxes.\n");
          }

        for (subgrid = 0; subgrid < NumberOfSubgrids[grid1]; subgrid++) {
          DeleteFluxes(SubgridFluxesEstimate[grid1][subgrid]);
        }
      }
    }
  }

  // Return pooled flux arena when active, otherwise free per-grid flux arrays
  if (ReleaseLevelFluxArena(SubgridFluxesEstimate)) {
    for (grid1 = 0; grid1 < NumberOfGrids; grid1++) {
      SubgridFluxesEstimate[grid1] = NULL;
    }
  } else {
    for (grid1 = 0; grid1 < NumberOfGrids; grid1++) {
      if (MyProcessorNumber == Grids[grid1]->GridData->ReturnProcessorNumber()) {
        for (subgrid = 0; subgrid < NumberOfSubgrids[grid1]; subgrid++) {
          delete SubgridFluxesEstimate[grid1][subgrid];
        }
      }
      delete[] SubgridFluxesEstimate[grid1];
      SubgridFluxesEstimate[grid1] = NULL;
    }
  }
  return SUCCESS;
}
