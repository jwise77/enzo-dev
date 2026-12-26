/***********************************************************************
/
/  COMMUNICATION ROUTINE: UPDATE STAR PARTICLE COUNT
/
/  written by: Greg Bryan
/  date:       June, 1999
/  modified1:  Robert Harkness
/  date:       March, 2005
/
/  modified2:  Ji-hoon Kim
/  date:       November, 2009
/
/              Now this new routines can correctly assigns indices to new 
/              particles (whether they are star or DM) and keep track 
/              of NumberOfStarParticles and NumberOfOtherParticles.
/              This function has to have the arguments 
/              Total(Star)ParticleCountPrevious, which can be achieved
/              by RecordTotalParticleCount. (check StarParticleInitialize)
/  modified3:  John Wise
/  date:       December, 2011 -- active particles
/
/  PURPOSE:
/    This routines keeps track of the number of new active particles.
/
************************************************************************/

#ifdef USE_MPI
#endif /* USE_MPI */

#include <algorithm>
#include "preincludes.h"
#include "performance.h"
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

#define NO_DEBUG

/*
 * Globally synchronize newly formed active particle counts and per-type active particle
 * counts across all MPI ranks via one MPI_SUM all-reduce. Inputs: Grids[0..NumberOfGrids-1],
 * MetaData, NumberOfNewActiveParticles (per-grid counts); updates global
 * NumberOfActiveParticles, NextActiveParticleID, NextParticleID, and grid IDs/type counts.
 */
int CommunicationUpdateActiveParticleCount(HierarchyEntry *Grids[], TopGridData *MetaData,
                                           int NumberOfGrids, int NumberOfNewActiveParticles[]) {
  LCAPERF_START("UpdateActiveParticleCount");

  int grid, *TotalNewActiveParticleCount = new int[NumberOfGrids];

  /* Coalesce new active particle counts (slot 0) and per-type active particle counts
     (slots 1..stride) into a single MPI_Allreduce per call. */

  int i, j, idx;
  const int stride = EnabledActiveParticlesCount;
  const int row_width = 1 + stride;
  int *buffer = new int[NumberOfGrids * row_width];

  for (grid = 0, idx = 0; grid < NumberOfGrids; grid++, idx += row_width) {
    TotalNewActiveParticleCount[grid] = 0;
    if (Grids[grid]->GridData->ReturnProcessorNumber() == MyProcessorNumber) {
      buffer[idx] = NumberOfNewActiveParticles[grid];
      Grids[grid]->GridData->ReturnNumberOfActiveParticles();
      for (j = 0; j < stride; j++) {
        buffer[idx + 1 + j] = Grids[grid]->GridData->ReturnNumberOfActiveParticlesOfThisType(j);
      }
    } else {
      for (j = 0; j < row_width; j++) {
        buffer[idx + j] = 0;
      }
    }
  }

#ifdef USE_MPI

  /* Get counts from each processor to get total list of new particles. */

#ifdef MPI_INSTRUMENTATION
  starttime = MPI_Wtime();
#endif

  CommunicationAllReduceValues(buffer, NumberOfGrids * row_width, MPI_SUM);

#ifdef MPI_INSTRUMENTATION
  endtime = MPI_Wtime();
  timer[11] += endtime - starttime;
  counter[11]++;
  GlobalCommunication += endtime - starttime;
  CommunicationTime += endtime - starttime;
#endif /* MPI_INSTRUMENTATION */

#endif /* USE_MPI */

  /* Ensure NextActiveParticleID never regresses below NextParticleID or global live count. */
  const PINT min_next_id =
      std::max<PINT>({0, NextParticleID, NextActiveParticleID,
                      NumberOfOtherParticles + static_cast<PINT>(NumberOfStarParticles) +
                          static_cast<PINT>(NumberOfActiveParticles)});
  NextActiveParticleID = min_next_id;
  NextParticleID = std::max<PINT>(NextParticleID, NextActiveParticleID);

  /* Set new particle counts, IDs, and per-type counts for each grid. */

  for (i = 0, idx = 0; i < NumberOfGrids; i++, idx += row_width) {
    TotalNewActiveParticleCount[i] = buffer[idx];
    NumberOfActiveParticles += TotalNewActiveParticleCount[i];

    if (Grids[i]->GridData->ReturnProcessorNumber() == MyProcessorNumber) {
      Grids[i]->GridData->SetNewActiveParticleIndex(NextActiveParticleID);
    } else {
      NextActiveParticleID += TotalNewActiveParticleCount[i];
    }

    for (j = 0; j < stride; j++) {
      Grids[i]->GridData->SetActiveParticleTypeCounts(j, buffer[idx + 1 + j]);
    }
  }
  NextParticleID = std::max<PINT>(NextParticleID, NextActiveParticleID);

  /* Clean up. */

  delete[] TotalNewActiveParticleCount;
  delete[] buffer;

  LCAPERF_STOP("UpdateActiveParticleCount");

  return SUCCESS;
}
