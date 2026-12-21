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
