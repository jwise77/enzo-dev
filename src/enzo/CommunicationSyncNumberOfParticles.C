/***********************************************************************
/
/  COMMUNICATION ROUTINE: SYNCHRONIZE NUMBER OF PARTICLES OVER ALL PROCS
/
/  written by: John Wise
/  date:       May, 2009
/  modified:   
/
/  PURPOSE:
/
************************************************************************/

#ifdef USE_MPI
#include "mpi.h"
#endif /* USE_MPI */

#include <stdio.h>
#include <string.h>
#include <stdlib.h>

#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "TopGridData.h"
#include "Hierarchy.h"
#include "LevelHierarchy.h"
#include "CommunicationUtilities.h"

namespace {

/*
 * Pack per-grid particle, star, active-particle, and per-type active-particle counts into
 * buffer (stride entries per grid) for locally owned grids, zero-filling remote grids so a
 * subsequent MPI_SUM reduction broadcasts owned counts to every rank.
 */
void PackGridParticleCounts(HierarchyEntry *const GridHierarchyPointer[], int NumberOfGrids,
                            int stride, int *buffer) {
  for (int i = 0, idx = 0; i < NumberOfGrids; i++, idx += stride) {
    if (GridHierarchyPointer[i]->GridData->ReturnProcessorNumber() == MyProcessorNumber) {
      buffer[idx] = GridHierarchyPointer[i]->GridData->ReturnNumberOfParticles();
      buffer[idx + 1] = GridHierarchyPointer[i]->GridData->ReturnNumberOfStars();
      buffer[idx + 2] = GridHierarchyPointer[i]->GridData->ReturnNumberOfActiveParticles();
      for (int j = 0; j < MAX_ACTIVE_PARTICLE_TYPES; j++) {
        if (j < EnabledActiveParticlesCount) {
          buffer[idx + 3 + j] =
              GridHierarchyPointer[i]->GridData->ReturnNumberOfActiveParticlesOfThisType(j);
        } else {
          buffer[idx + 3 + j] = 0;
        }
      }
    } else {
      for (int j = 0; j < stride; j++) {
        buffer[idx + j] = 0;
      }
    }
  }
}

/*
 * Unpack globally reduced particle, star, active-particle, and per-type active-particle
 * counts from buffer into each GridData entry across all MPI ranks.
 */
void UnpackGridParticleCounts(HierarchyEntry *const GridHierarchyPointer[], int NumberOfGrids,
                              int stride, const int *buffer) {
  for (int i = 0, idx = 0; i < NumberOfGrids; i++, idx += stride) {
    GridHierarchyPointer[i]->GridData->SetNumberOfParticles(buffer[idx]);
    GridHierarchyPointer[i]->GridData->SetNumberOfStars(buffer[idx + 1]);
    GridHierarchyPointer[i]->GridData->SetNumberOfActiveParticles(buffer[idx + 2]);
    for (int j = 0; j < MAX_ACTIVE_PARTICLE_TYPES; j++) {
      GridHierarchyPointer[i]->GridData->SetActiveParticleTypeCounts(j, buffer[idx + 3 + j]);
    }
  }
}

}  // namespace

/*
 * Synchronize per-grid particle, star, active-particle, and per-type active-particle counts
 * across all MPI ranks for up to two HierarchyEntry arrays via one MPI_SUM all-reduce.
 * Inputs: GridHierarchyPointer1/2 and grid counts; updates GridData count fields on all ranks.
 */
int CommunicationSyncNumberOfParticles(HierarchyEntry *GridHierarchyPointer1[], int NumberOfGrids1,
                                       HierarchyEntry *GridHierarchyPointer2[],
                                       int NumberOfGrids2) {
  const int stride = NUMBER_ENZO_PARTICLE_TYPES + MAX_ACTIVE_PARTICLE_TYPES;
  const int total_grids = NumberOfGrids1 + NumberOfGrids2;
  if (total_grids <= 0) {
    return SUCCESS;
  }
  int *buffer = new int[total_grids * stride];

  if (NumberOfGrids1 > 0) {
    PackGridParticleCounts(GridHierarchyPointer1, NumberOfGrids1, stride, buffer);
  }
  if (NumberOfGrids2 > 0) {
    PackGridParticleCounts(GridHierarchyPointer2, NumberOfGrids2, stride,
                           buffer + NumberOfGrids1 * stride);
  }

#ifdef USE_MPI
  CommunicationAllReduceValues(buffer, total_grids * stride, MPI_SUM);
#endif

  if (NumberOfGrids1 > 0) {
    UnpackGridParticleCounts(GridHierarchyPointer1, NumberOfGrids1, stride, buffer);
  }
  if (NumberOfGrids2 > 0) {
    UnpackGridParticleCounts(GridHierarchyPointer2, NumberOfGrids2, stride,
                             buffer + NumberOfGrids1 * stride);
  }

  delete[] buffer;
  return SUCCESS;
}

int CommunicationSyncNumberOfParticles(HierarchyEntry *GridHierarchyPointer[], int NumberOfGrids) {
  return CommunicationSyncNumberOfParticles(GridHierarchyPointer, NumberOfGrids, NULL, 0);
}

/************************************************************************/

/*
 * Synchronize total particle and star counts across all MPI ranks for a raw grid* array via
 * an MPI_SUM all-reduce, updating NumberOfParticles and NumberOfStars on every rank.
 */
int CommunicationSyncNumberOfParticles(grid *GridPointer[], int NumberOfGrids) {
  int i, idx;
  int *buffer = new int[2 * NumberOfGrids];

  for (i = 0, idx = 0; i < NumberOfGrids; i++, idx += 2) {
    if (GridPointer[i]->ReturnProcessorNumber() == MyProcessorNumber) {
      buffer[idx] = GridPointer[i]->ReturnNumberOfParticles();
      buffer[idx + 1] = GridPointer[i]->ReturnNumberOfStars();
    } else {
      buffer[idx] = 0;
      buffer[idx + 1] = 0;
    }
  }

#ifdef USE_MPI
  CommunicationAllReduceValues(buffer, 2 * NumberOfGrids, MPI_SUM);
#endif

  for (i = 0, idx = 0; i < NumberOfGrids; i++, idx += 2) {
    GridPointer[i]->SetNumberOfParticles(buffer[idx]);
    GridPointer[i]->SetNumberOfStars(buffer[idx + 1]);
  }

  delete[] buffer;

  return SUCCESS;
}
