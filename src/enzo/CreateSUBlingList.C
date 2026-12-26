
/*****************************************************************************
 *                                                                           *
 * Copyright 2005 David Collins, Rick Wagner                                 *
 * Copyright 2005 Laboratory for Computational Astrophysics                  *
 * Copyright 2005 Regents of the University of California                    *
 *                                                                           *
 * This software is released under the terms of the "Enzo Public License"    *
 * in the accompanying LICENSE file.                                         *
 *                                                                           *
 *****************************************************************************/
/***********************************************************************
/
/  CREATE SUBLINGLIST
/
/  written by: David Collins, Rick Wagner
/  date:       May, 2005
/  modified1:  February, 2010 by JHW (parallelized)
/
/
/  PURPOSE: Create a list, for each grid, of all grids on the next finer level
/           that share a face ONLY.
/           Note that this configuration does NOT recognize grids that are strict subgrids
/           AT ALL, so if you're running with fewer than 2 processors in each direction
/           AND periodic boundary conditions, there will be grids at the domain edge that may
/           cause conservation errors (since they'll both share a face AND be subgrids.)
/           In that case, the user will need to do some work to a.) get those grids included
/           in this list AND b.) avoid correcting that grid multiple times.  dcc.
/
/
************************************************************************/
#ifdef USE_MPI
#include "mpi.h"
#endif

#include <stdlib.h>
#include <stdio.h>
#include <string.h>
#include <array>
#include <cstdint>
#include <cstring>
#include <vector>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "FastSiblingLocator.h"
#include "Hierarchy.h"
#include "TopGridData.h"
#include "LevelHierarchy.h"
#include "CommunicationUtilities.h"
#include "mpi/EnzoMpiCollectives.h"

int GenerateGridArray(LevelHierarchyEntry *LevelArray[], int level, HierarchyEntry **Grids[]);

namespace {

struct LevelSUBlingCacheEntry {
  bool valid = false;
  int rank = 0;
  std::uint64_t coarse_hash = 0;
  std::uint64_t child_hash = 0;
  boundary_type left_bc[MAX_DIMENSION] = {};
  boundary_type right_bc[MAX_DIMENSION] = {};
  std::vector<grid *> coarse_grids;
  std::vector<grid *> child_grids;
  std::vector<int> pairs;  // [2*i] = CoarseGrid, [2*i+1] = SUBling
};

static std::array<LevelSUBlingCacheEntry, MAX_DEPTH_OF_HIERARCHY> g_subling_cache;

inline std::uint64_t subling_fnv_mix(std::uint64_t h, std::uint64_t v) noexcept {
  h ^= v;
  return h * 1099511628211ull;
}

inline std::uint64_t compute_subling_level_hash(HierarchyEntry **Grids, int N, int top_rank,
                                                bool include_parent_links) noexcept {
  std::uint64_t h = 14695981039346656037ull;
  h = subling_fnv_mix(h, static_cast<std::uint64_t>(N));
  for (int g = 0; g < N; ++g) {
    grid *gd = Grids[g]->GridData;
    int r = top_rank;
    int dims[MAX_DIMENSION] = {1, 1, 1};
    FLOAT le[MAX_DIMENSION] = {};
    FLOAT re[MAX_DIMENSION] = {};
    gd->ReturnGridInfo(&r, dims, le, re);
    for (int d = 0; d < r; ++d) {
      h = subling_fnv_mix(h, static_cast<std::uint64_t>(dims[d]));
      double ld = static_cast<double>(le[d]);
      double rd = static_cast<double>(re[d]);
      std::uint64_t lb = 0, rb = 0;
      std::memcpy(&lb, &ld, sizeof(lb));
      std::memcpy(&rb, &rd, sizeof(rb));
      h = subling_fnv_mix(h, lb);
      h = subling_fnv_mix(h, rb);
    }
    if (include_parent_links) {
      h = subling_fnv_mix(h, reinterpret_cast<std::uintptr_t>(Grids[g]->NextGridNextLevel));
    }
  }
  return h;
}

}  // namespace

int CreateSUBlingList(TopGridData *MetaData, LevelHierarchyEntry *LevelArray[], int level,
                      SiblingGridList SiblingList[], LevelHierarchyEntry ***SUBlingList) {
  int i, grid1, grid2, othergrid_id, count;
  int NumberOfGrids, NumberOfChildGrids, LocalNumberOfSUBlings, TotalNumberOfSUBlings = 0;
  LevelHierarchyEntry *NextEntry, *LastEntry;
  HierarchyEntry *NextGrid, *OtherGrid;
  HierarchyEntry **Grids, **ChildGrids;

  /* Create grid lists for level and level+1 */

  NumberOfGrids = GenerateGridArray(LevelArray, level, &Grids);
  NumberOfChildGrids = GenerateGridArray(LevelArray, level + 1, &ChildGrids);

  if (FluxCorrection == 0) {
    for (grid1 = 0; grid1 < NumberOfGrids; grid1++)
      (*SUBlingList)[grid1] = NULL;
    delete[] Grids;
    delete[] ChildGrids;
    return SUCCESS;
  }

  // Exact pointer + geometry-hash per-level cache: avoids redundant MPI_Allgather/Allgatherv
  // across unchanged subcycles (especially with RebuildHierarchyCycleSkip > 1).
  const bool use_cache = (level >= 0 && level < MAX_DEPTH_OF_HIERARCHY && MetaData != nullptr);
  std::uint64_t chash = 0;
  std::uint64_t khash = 0;
  if (use_cache) {
    chash = compute_subling_level_hash(Grids, NumberOfGrids, MetaData->TopGridRank, true);
    khash = compute_subling_level_hash(ChildGrids, NumberOfChildGrids, MetaData->TopGridRank, false);
    LevelSUBlingCacheEntry &ce = g_subling_cache[static_cast<std::size_t>(level)];
    bool hit = ce.valid && ce.rank == MetaData->TopGridRank && ce.coarse_hash == chash &&
               ce.child_hash == khash && static_cast<int>(ce.coarse_grids.size()) == NumberOfGrids &&
               static_cast<int>(ce.child_grids.size()) == NumberOfChildGrids;
    if (hit) {
      for (int d = 0; d < MetaData->TopGridRank; ++d) {
        if (ce.left_bc[d] != MetaData->LeftFaceBoundaryCondition[d] ||
            ce.right_bc[d] != MetaData->RightFaceBoundaryCondition[d]) {
          hit = false;
          break;
        }
      }
    }
    if (hit) {
      for (grid1 = 0; grid1 < NumberOfGrids; ++grid1) {
        if (ce.coarse_grids[static_cast<std::size_t>(grid1)] != Grids[grid1]->GridData) {
          hit = false;
          break;
        }
      }
    }
    if (hit) {
      for (grid1 = 0; grid1 < NumberOfChildGrids; ++grid1) {
        if (ce.child_grids[static_cast<std::size_t>(grid1)] != ChildGrids[grid1]->GridData) {
          hit = false;
          break;
        }
      }
    }
    if (hit) {
      for (grid1 = 0; grid1 < NumberOfGrids; ++grid1) {
        (*SUBlingList)[grid1] = NULL;
      }
      const int npairs = static_cast<int>(ce.pairs.size() / 2u);
      for (i = 0; i < npairs; ++i) {
        const int CoarseGrid = ce.pairs[static_cast<std::size_t>(2 * i)];
        const int SUBling = ce.pairs[static_cast<std::size_t>(2 * i + 1)];
        if ((*SUBlingList)[CoarseGrid] != NULL) {
          LastEntry = (*SUBlingList)[CoarseGrid]->NextGridThisLevel;
          (*SUBlingList)[CoarseGrid]->NextGridThisLevel = new LevelHierarchyEntry;
          NextEntry = (*SUBlingList)[CoarseGrid]->NextGridThisLevel;
        } else {
          LastEntry = NULL;
          (*SUBlingList)[CoarseGrid] = new LevelHierarchyEntry;
          NextEntry = (*SUBlingList)[CoarseGrid];
        }
        NextEntry->GridHierarchyEntry = ChildGrids[SUBling];
        NextEntry->GridData = ChildGrids[SUBling]->GridData;
        NextEntry->NextGridThisLevel = LastEntry;
      }
      delete[] Grids;
      delete[] ChildGrids;
      return SUCCESS;
    }
  }

  /************************************************************************
     Create a SUBling list of ONLY the subgrid IDs for grids on this 
     processor
  ************************************************************************/

  /* May have more SUBlings, but we can reallocate the memory as
     needed.  Array of coarse and SUBling grid IDs (packed together).
     We use NumberOfSUBlings[] for the displacements. */

  const int SUBlingArrayIncr = 2 * NumberOfChildGrids;
  int SUBlingArraySize = SUBlingArrayIncr;
  int *SUBlingIDs = new int[SUBlingArraySize];

  int *GlobalSUBlingIDs = NULL;  // Complete list after MPI_Allgatherv
  int *NewList = NULL;           // Temporary list when reallocating

  count = 0;
  LocalNumberOfSUBlings = 0;
  for (grid1 = 0; grid1 < NumberOfGrids; grid1++) {
    if (Grids[grid1]->GridData->ReturnProcessorNumber() == MyProcessorNumber) {
      for (grid2 = 0; grid2 < SiblingList[grid1].NumberOfSiblings; grid2++) {
        // Not sure if the sibling list includes itself, so compare pointers
        if (Grids[grid1]->GridData != SiblingList[grid1].GridList[grid2]) {
          othergrid_id = SiblingList[grid1].GridList[grid2]->GetGridID();
          OtherGrid = Grids[othergrid_id];
          if (Grids[grid1]->GridData->CheckForSharedFace(
                  OtherGrid->GridData, MetaData->LeftFaceBoundaryCondition,
                  MetaData->RightFaceBoundaryCondition) == TRUE) {
            NextGrid = OtherGrid->NextGridNextLevel;
            while (NextGrid) {
              if (Grids[grid1]->GridData->CheckForSharedFace(
                      NextGrid->GridData, MetaData->LeftFaceBoundaryCondition,
                      MetaData->RightFaceBoundaryCondition) == TRUE) {
                LocalNumberOfSUBlings++;
                SUBlingIDs[count++] = grid1;
                SUBlingIDs[count++] = NextGrid->GridData->GetGridID();

                // If SUBlingIDs[] has become too large, allocate some
                // more memory
                if (count >= SUBlingArraySize) {
                  SUBlingArraySize += SUBlingArrayIncr;
                  NewList = new int[SUBlingArraySize];
                  memcpy(NewList, SUBlingIDs, count * sizeof(int));
                  delete[] SUBlingIDs;
                  SUBlingIDs = NewList;
                }  // ENDIF gridcount >= SUBlingArraySize

              }  // ENDIF SharedFace(grid/subgrid)
              NextGrid = NextGrid->NextGridThisLevel;
            }  // ENDWHILE NextGrid
          }  // ENDIF SharedFace(othergrid/grid)
        }  // ENDIF othergrid != grid
      }  // ENDFOR grid2
    }  // ENDIF MyProcessorNumber == ProcessorNumber
  }  // ENDFOR grid1

  //  if (debug)
  //    for (i = 0; i < LocalNumberOfSUBlings; i++)
  //      printf("%" ISYM ": %" ISYM " %" ISYM "\n", i, SUBlingIDs[2*i], SUBlingIDs[2*i+1]);

  /* Now we have the SUBlings on this processor, we need to gather the
     remote ones.  The serial version is easy enough -- just copy the
     array. */

  if (NumberOfProcessors == 1) {
    TotalNumberOfSUBlings = LocalNumberOfSUBlings;
    GlobalSUBlingIDs = SUBlingIDs;
  }

  // Parallel
  else {
#ifdef USE_MPI

    /* First gather the number of SUBlings on each processor to all
       processors. */

    int *SharedListCount = new int[NumberOfProcessors];
    int *MPI_SharedListCount = new int[NumberOfProcessors];
    int *MPI_SharedListDisplacements = new int[NumberOfProcessors];
    int SendCount;

    for (grid1 = 0; grid1 < NumberOfGrids; grid1++)
      (*SUBlingList)[grid1] = NULL;

    MPI_Allgather(&LocalNumberOfSUBlings, 1, enzo::mpi_type<int>(), SharedListCount, 1,
                  enzo::mpi_type<int>(), MPI_COMM_WORLD);

    /* Create a global displacement array and get all SUBling IDs across
     processors.  Remember that we're passing 2 integers (coarse grid ID
     and SUBling ID) per entry. */

    TotalNumberOfSUBlings = 0;
    for (i = 0; i < NumberOfProcessors; i++) {
      MPI_SharedListDisplacements[i] = 2 * TotalNumberOfSUBlings;
      TotalNumberOfSUBlings += SharedListCount[i];
      MPI_SharedListCount[i] = 2 * SharedListCount[i];
    }

    GlobalSUBlingIDs = new int[2 * TotalNumberOfSUBlings];
    SendCount = 2 * LocalNumberOfSUBlings;

    MPI_Allgatherv(SUBlingIDs, SendCount, enzo::mpi_type<int>(), GlobalSUBlingIDs,
                   MPI_SharedListCount, MPI_SharedListDisplacements, enzo::mpi_type<int>(),
                   MPI_COMM_WORLD);

    /* Cleanup */

    delete[] SharedListCount;
    delete[] MPI_SharedListCount;
    delete[] MPI_SharedListDisplacements;

#endif /* USE_MPI */
  }  // ENDELSE (NumberOfProcessors == 1)

  if (use_cache) {
    LevelSUBlingCacheEntry &ce = g_subling_cache[static_cast<std::size_t>(level)];
    ce.valid = true;
    ce.rank = MetaData->TopGridRank;
    ce.coarse_hash = chash;
    ce.child_hash = khash;
    for (int d = 0; d < MAX_DIMENSION; ++d) {
      ce.left_bc[d] = MetaData->LeftFaceBoundaryCondition[d];
      ce.right_bc[d] = MetaData->RightFaceBoundaryCondition[d];
    }
    ce.coarse_grids.resize(static_cast<std::size_t>(NumberOfGrids));
    for (grid1 = 0; grid1 < NumberOfGrids; ++grid1) {
      ce.coarse_grids[static_cast<std::size_t>(grid1)] = Grids[grid1]->GridData;
    }
    ce.child_grids.resize(static_cast<std::size_t>(NumberOfChildGrids));
    for (grid1 = 0; grid1 < NumberOfChildGrids; ++grid1) {
      ce.child_grids[static_cast<std::size_t>(grid1)] = ChildGrids[grid1]->GridData;
    }
    ce.pairs.assign(GlobalSUBlingIDs, GlobalSUBlingIDs + 2 * TotalNumberOfSUBlings);
  }

  /*****************************************************************/
  /* Create the SUBlingList now that we have all of the SUBlingIDs */
  /*****************************************************************/

  int CoarseGrid, SUBling;
  //*SUBlingList = new LevelHierarchyEntry*[NumberOfGrids];
  NextEntry = NULL;
  LastEntry = NULL;

  if (NumberOfProcessors == 1) {
    for (grid1 = 0; grid1 < NumberOfGrids; grid1++)
      (*SUBlingList)[grid1] = NULL;
  }

  for (i = 0; i < TotalNumberOfSUBlings; i++) {
    CoarseGrid = GlobalSUBlingIDs[2 * i];
    SUBling = GlobalSUBlingIDs[2 * i + 1];

    // If a SUBling already exists, insert after the head node
    if ((*SUBlingList)[CoarseGrid] != NULL) {
      LastEntry = (*SUBlingList)[CoarseGrid]->NextGridThisLevel;
      (*SUBlingList)[CoarseGrid]->NextGridThisLevel = new LevelHierarchyEntry;
      NextEntry = (*SUBlingList)[CoarseGrid]->NextGridThisLevel;
    }

    // If no SUBling, create the head node
    else {
      LastEntry = NULL;
      (*SUBlingList)[CoarseGrid] = new LevelHierarchyEntry;
      NextEntry = (*SUBlingList)[CoarseGrid];
    }

    NextEntry->GridHierarchyEntry = ChildGrids[SUBling];
    NextEntry->GridData = ChildGrids[SUBling]->GridData;
    NextEntry->NextGridThisLevel = LastEntry;
  }  // ENDFOR grid1

  /* Cleanup */

  if (NumberOfProcessors > 1)
    delete[] GlobalSUBlingIDs;
  delete[] SUBlingIDs;
  delete[] Grids;
  delete[] ChildGrids;

  return SUCCESS;
}
