/***********************************************************************
/
/  UNIGRID CUBE ASSEMBLY
/
/  written by: Robert Harkness
/  date:       April 2004
/  modified1:
/
/  PURPOSE:
/
************************************************************************/

#ifdef USE_MPI
#include <mpi.h>
#endif
#include <string.h>
#include <stdio.h>
#include <vector>
#include "EnzoTraits.h"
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

// Write unigrid baryon cubes and 1D particle datasets across one hierarchy level.
// Inputs: `Grid` is the head of the level linked list, `TGdims[3]` sets the 3D global
// HDF5 cube dimensions, `base_name` is the output path prefix, `GridID` increments
// across sibling grids, and `WriteTime` (code time units) selects direct output (< 0)
// or temporal interpolation (>= 0). Collective over MPI_COMM_WORLD for particle counts.
int WriteDataCubes(HierarchyEntry *Grid, int TGdims[], char *base_name, int &GridID,
                   FLOAT WriteTime) {
  if (Grid == NULL) {
    return SUCCESS;
  }

  /* Pre-sum level-wide particle counts across all MPI ranks so 1D particle
     datasets in Grid_WriteCube are created once at the true total level count
     and written at disjoint per-grid offsets (Decision 1). */
  std::vector<HierarchyEntry *> level_grids;
  for (HierarchyEntry *cur = Grid; cur != NULL; cur = cur->NextGridThisLevel) {
    level_grids.push_back(cur);
  }
  const int num_grids = static_cast<int>(level_grids.size());
  std::vector<int> local_counts(static_cast<std::size_t>(num_grids), 0);
  for (int gi = 0; gi < num_grids; ++gi) {
    grid *g = level_grids[static_cast<std::size_t>(gi)]->GridData;
    if (MyProcessorNumber == g->ReturnProcessorNumber()) {
      local_counts[static_cast<std::size_t>(gi)] = g->ReturnNumberOfParticles();
    }
  }
  std::vector<int> global_counts(static_cast<std::size_t>(num_grids), 0);
#ifdef USE_MPI
  MPI_Allreduce(local_counts.data(), global_counts.data(), enzo::mpi_count(num_grids),
                enzo::mpi_type<int>(), MPI_SUM, MPI_COMM_WORLD);
#else
  global_counts = local_counts;
#endif
  int total_level_particles = 0;
  for (int count : global_counts) {
    total_level_particles += count;
  }

  int running_offset = 0;
  for (int gi = 0; gi < num_grids; ++gi) {
    HierarchyEntry *cur = level_grids[static_cast<std::size_t>(gi)];
    /* Write out grid data for this grid (if WriteTime is < 0 then output
       at the grid's time, otherwise interpolate to WriteTime and output). */
    if (WriteTime < 0) {
      if (cur->GridData->WriteCube(base_name, GridID, TGdims, total_level_particles,
                                   running_offset) == FAIL) {
        ENZO_FAIL("Error in grid->WriteCube.\n");
      }
    } else if (cur->GridData->WriteCubeInterpolate(WriteTime, base_name, GridID, TGdims,
                                                   total_level_particles, running_offset) == FAIL) {
      ENZO_FAIL("Error in grid->WriteCubeInterpolate.\n");
    }
    running_offset += global_counts[static_cast<std::size_t>(gi)];
    if (cur->NextGridThisLevel != NULL) {
      GridID++;
    }
  }

  return SUCCESS;
}
