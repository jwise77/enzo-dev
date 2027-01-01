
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
#ifdef _OPENMP
#include <omp.h>
#endif

#include <stdlib.h>
#include <stdio.h>
#include <string.h>
#include <array>
#include <cstdint>
#include <utility>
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
#include "LevelAdjacencyCache.h"
#include "mpi/EnzoMpiNeighborhood.h"
#include "CommunicationUtilities.h"

int GenerateGridArray(LevelHierarchyEntry *LevelArray[], int level, HierarchyEntry **Grids[]);

namespace {

struct LevelSUBlingCacheEntry {
  bool valid = false;
  int active_borrows = 0;
  int rank = 0;
  int num_coarse = 0;
  LevelHierarchyEntry *coarse_head = nullptr;
  LevelHierarchyEntry *child_head = nullptr;
  std::uint64_t coarse_topo_ep = 0u;
  std::uint64_t child_topo_ep = 0u;
  boundary_type left_bc[MAX_DIMENSION] = {};
  boundary_type right_bc[MAX_DIMENSION] = {};
  std::vector<HierarchyEntry *> coarse_entries;
  std::vector<grid *> coarse_grids;
  std::vector<std::uint64_t> coarse_instance_ids;
  std::vector<HierarchyEntry *> coarse_child_ptrs;
  std::vector<HierarchyEntry *> child_entries;
  std::vector<grid *> child_grids;
  std::vector<std::uint64_t> child_instance_ids;
  std::vector<LevelHierarchyEntry> cached_nodes;
  std::vector<LevelHierarchyEntry *> cached_heads;
};

static std::array<LevelSUBlingCacheEntry, MAX_DEPTH_OF_HIERARCHY> g_subling_cache;
static std::vector<std::pair<LevelHierarchyEntry **, int>> g_borrowed_subling_lists;

// Rebuilds contiguous cached LevelHierarchyEntry nodes and per-coarse-grid head pointers
// from flattened `(coarse_grid, subling)` index pairs in `pairs[0..2*npairs-1]`.
// Caller must guarantee `ce.active_borrows == 0` so no live borrowed view is invalidated.
inline void rebuild_cached_subling_nodes(LevelSUBlingCacheEntry &ce, int num_coarse,
                                         HierarchyEntry **ChildGrids, const int *pairs,
                                         int npairs) {
  ce.cached_heads.assign(static_cast<std::size_t>(num_coarse), nullptr);
  ce.cached_nodes.resize(static_cast<std::size_t>(npairs));
  for (int i = 0; i < npairs; ++i) {
    const int coarse_grid = pairs[2 * i];
    const int subling = pairs[2 * i + 1];
    LevelHierarchyEntry &node = ce.cached_nodes[static_cast<std::size_t>(i)];
    node.GridHierarchyEntry = ChildGrids[subling];
    node.GridData = ChildGrids[subling]->GridData;
    LevelHierarchyEntry *&head = ce.cached_heads[static_cast<std::size_t>(coarse_grid)];
    if (head != nullptr) {
      node.NextGridThisLevel = head->NextGridThisLevel;
      head->NextGridThisLevel = &node;
    } else {
      node.NextGridThisLevel = nullptr;
      head = &node;
    }
  }
}

// Clones cached per-coarse-grid SUBling linked lists into heap-owned LevelHierarchyEntry
// nodes when another caller already holds a borrowed view of `ce.cached_nodes`.
inline void clone_cached_subling_nodes_owned(const LevelSUBlingCacheEntry &ce, int num_coarse,
                                             LevelHierarchyEntry **out_list) {
  for (int cg = 0; cg < num_coarse; ++cg) {
    out_list[cg] = nullptr;
    LevelHierarchyEntry **tail = &out_list[cg];
    for (const LevelHierarchyEntry *src = ce.cached_heads[static_cast<std::size_t>(cg)];
         src != nullptr; src = src->NextGridThisLevel) {
      LevelHierarchyEntry *copy = new LevelHierarchyEntry;
      copy->GridHierarchyEntry = src->GridHierarchyEntry;
      copy->GridData = src->GridData;
      copy->NextGridThisLevel = nullptr;
      *tail = copy;
      tail = &copy->NextGridThisLevel;
    }
  }
}

}  // namespace

// Invalidates all cached per-level SUBling face-sharing tables (collective callers
// should invoke only at globally rank-symmetric teardown points).
void InvalidateCachedSublingLists() noexcept {
  for (auto &ce : g_subling_cache) {
    ce.valid = false;
  }
}

// Invalidates cached SUBling face-sharing tables touching `level` (both as coarse
// level `level` and as fine child level for coarse level `level - 1`).
void InvalidateCachedSublingList(int level) noexcept {
  if (level >= 0 && level < MAX_DEPTH_OF_HIERARCHY) {
    g_subling_cache[static_cast<std::size_t>(level)].valid = false;
  }
  if (level - 1 >= 0 && level - 1 < MAX_DEPTH_OF_HIERARCHY) {
    g_subling_cache[static_cast<std::size_t>(level - 1)].valid = false;
  }
}

// Returns true, decrements the level borrow counter, and unregisters `subling_list`
// if its node pointers alias a cached `LevelSUBlingCacheEntry` (so `DeleteSUBlingList`
// frees only the outer array).
bool ConsumeBorrowedSublingList(LevelHierarchyEntry **subling_list) noexcept {
  for (std::size_t i = 0; i < g_borrowed_subling_lists.size(); ++i) {
    if (g_borrowed_subling_lists[i].first == subling_list) {
      const int lvl = g_borrowed_subling_lists[i].second;
      if (lvl >= 0 && lvl < MAX_DEPTH_OF_HIERARCHY &&
          g_subling_cache[static_cast<std::size_t>(lvl)].active_borrows > 0) {
        g_subling_cache[static_cast<std::size_t>(lvl)].active_borrows -= 1;
      }
      g_borrowed_subling_lists[i] = g_borrowed_subling_lists.back();
      g_borrowed_subling_lists.pop_back();
      return true;
    }
  }
  return false;
}

/*
 * CreateSUBlingList
 *
 * Purpose & pipeline role:
 *   Builds the per-grid SUBlingList on `level`, mapping each coarse grid to a
 *   linked list of all `level + 1` grids (owned by any MPI rank) that share an
 *   external face without being direct children. Used during flux correction to
 *   reconcile coarse-fine fluxes across neighboring subgrids.
 *
 * Face-sharing geometry & periodic boundary caveat:
 *   For each locally owned coarse grid, scans its `SiblingList` neighbors for a
 *   shared face and checks those neighbors' `NextGridNextLevel` children for a
 *   shared face with the coarse grid. Note: strict subgrids that also touch a
 *   periodic domain edge on < 2 processors per axis are not matched by sibling
 *   face checks and would require explicit handling to avoid conservation drift.
 *
 * Algorithm steps:
 *   Step 1: Build flat grid arrays on `level` and `level + 1` (early exit if
 *           `FluxCorrection == 0`).
 *   Step 2: Collect `(coarse_id, subling_id)` pairs for locally owned grids.
 *   Step 3: Gather counts and ID pairs across MPI ranks via `AsyncAllgather` and
 *           `MPI_Allgatherv`, overlapped with `SUBlingList` head initialization.
 *   Step 4: Populate `(*SUBlingList)[CoarseGrid]` linked lists from the global
 *           pairs and free temporary buffers.
 *
 * MPI & memory invariants:
 *   `SUBlingList` is replicated across all ranks; caller must free it with
 *   `DeleteSUBlingList`.
 */
int CreateSUBlingList(TopGridData *MetaData, LevelHierarchyEntry *LevelArray[], int level,
                      SiblingGridList SiblingList[], LevelHierarchyEntry ***SUBlingList) {
  int i, grid1, grid2, othergrid_id, count;
  int NumberOfGrids, NumberOfChildGrids, LocalNumberOfSUBlings, TotalNumberOfSUBlings = 0;
  LevelHierarchyEntry *NextEntry, *LastEntry;
  HierarchyEntry *NextGrid, *OtherGrid;
  HierarchyEntry **Grids, **ChildGrids;

  // O(1) epoch-keyed cache fast-path BEFORE GenerateGridArray: skips two full
  // linked-list traversals, heap allocations, and O(N_coarse + N_child) pointer scans
  // whenever neither level's topology epoch nor list head changed since the last build.
  const bool use_cache = (level >= 0 && level < MAX_DEPTH_OF_HIERARCHY && MetaData != nullptr);
  const std::uint64_t cur_coarse_ep = use_cache ? enzo::mpi::level_topology_epoch(level) : 0u;
  const std::uint64_t cur_child_ep =
      (use_cache && level + 1 < MAX_DEPTH_OF_HIERARCHY) ? enzo::mpi::level_topology_epoch(level + 1)
                                                        : 0u;
  if (FluxCorrection != 0 && use_cache) {
    LevelSUBlingCacheEntry &ce = g_subling_cache[static_cast<std::size_t>(level)];
    bool fast_hit = ce.valid && ce.rank == MetaData->TopGridRank && cur_coarse_ep != 0u &&
                    ce.coarse_topo_ep == cur_coarse_ep && ce.child_topo_ep == cur_child_ep &&
                    ce.coarse_head == LevelArray[level] &&
                    ce.child_head ==
                        ((level + 1 < MAX_DEPTH_OF_HIERARCHY) ? LevelArray[level + 1] : nullptr);
    if (fast_hit) {
      for (int d = 0; d < MetaData->TopGridRank; ++d) {
        if (ce.left_bc[d] != MetaData->LeftFaceBoundaryCondition[d] ||
            ce.right_bc[d] != MetaData->RightFaceBoundaryCondition[d]) {
          fast_hit = false;
          break;
        }
      }
    }
    if (fast_hit && ce.coarse_head != nullptr) {
      if (ce.coarse_grids.empty() || ce.coarse_head->GridData != ce.coarse_grids[0] ||
          ce.coarse_head->GridData->GetGridInstanceID() != ce.coarse_instance_ids[0] ||
          ce.coarse_head->GridHierarchyEntry != ce.coarse_entries[0] ||
          ce.coarse_head->GridHierarchyEntry->NextGridNextLevel != ce.coarse_child_ptrs[0]) {
        fast_hit = false;
      }
    }
    if (fast_hit && ce.child_head != nullptr) {
      if (ce.child_grids.empty() || ce.child_head->GridData != ce.child_grids[0] ||
          ce.child_head->GridData->GetGridInstanceID() != ce.child_instance_ids[0] ||
          ce.child_head->GridHierarchyEntry != ce.child_entries[0]) {
        fast_hit = false;
      }
    }
    if (fast_hit) {
      const int nc = ce.num_coarse;
      if (ce.active_borrows == 0) {
        if (nc > 0) {
          memcpy(*SUBlingList, ce.cached_heads.data(),
                 static_cast<std::size_t>(nc) * sizeof(LevelHierarchyEntry *));
        }
        ce.active_borrows += 1;
        g_borrowed_subling_lists.emplace_back(*SUBlingList, level);
      } else {
        clone_cached_subling_nodes_owned(ce, nc, *SUBlingList);
      }
      return SUCCESS;
    }
  }

  // Step 1: Build flat grid pointer arrays for level and level + 1.

  NumberOfGrids = GenerateGridArray(LevelArray, level, &Grids);
  NumberOfChildGrids = GenerateGridArray(LevelArray, level + 1, &ChildGrids);

  if (FluxCorrection == 0) {
    for (grid1 = 0; grid1 < NumberOfGrids; grid1++)
      (*SUBlingList)[grid1] = NULL;
    delete[] Grids;
    delete[] ChildGrids;
    return SUCCESS;
  }

  // Per-level cache keyed on HierarchyEntry*, grid*, monotonic GridInstanceID_,
  // NextGridNextLevel links, and BCs. Returns a zero-allocation borrowed node view.
  if (use_cache) {
    LevelSUBlingCacheEntry &ce = g_subling_cache[static_cast<std::size_t>(level)];
    bool hit = ce.valid && ce.rank == MetaData->TopGridRank &&
               static_cast<int>(ce.coarse_grids.size()) == NumberOfGrids &&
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
    // Verify coarse-grid pointers, monotonic instance IDs, and child links.
    if (hit) {
      for (grid1 = 0; grid1 < NumberOfGrids; ++grid1) {
        const std::size_t gi = static_cast<std::size_t>(grid1);
        if (ce.coarse_entries[gi] != Grids[grid1] ||
            ce.coarse_grids[gi] != Grids[grid1]->GridData ||
            ce.coarse_instance_ids[gi] != Grids[grid1]->GridData->GetGridInstanceID() ||
            ce.coarse_child_ptrs[gi] != Grids[grid1]->NextGridNextLevel) {
          hit = false;
          break;
        }
      }
    }
    // Verify fine child-grid pointers and monotonic instance IDs.
    if (hit) {
      for (grid1 = 0; grid1 < NumberOfChildGrids; ++grid1) {
        const std::size_t gi = static_cast<std::size_t>(grid1);
        if (ce.child_entries[gi] != ChildGrids[grid1] ||
            ce.child_grids[gi] != ChildGrids[grid1]->GridData ||
            ce.child_instance_ids[gi] != ChildGrids[grid1]->GridData->GetGridInstanceID()) {
          hit = false;
          break;
        }
      }
    }
    if (hit) {
      if (ce.active_borrows == 0) {
        if (NumberOfGrids > 0) {
          memcpy(*SUBlingList, ce.cached_heads.data(),
                 static_cast<std::size_t>(NumberOfGrids) * sizeof(LevelHierarchyEntry *));
        }
        ce.active_borrows += 1;
        g_borrowed_subling_lists.emplace_back(*SUBlingList, level);
      } else {
        clone_cached_subling_nodes_owned(ce, NumberOfGrids, *SUBlingList);
      }
      delete[] Grids;
      delete[] ChildGrids;
      return SUCCESS;
    }
  }

  // Step 2: Collect (coarse_id, subling_id) pairs for locally owned coarse
  // grids into a growable packed buffer (2 ints per pair).

  int *SUBlingIDs = NULL;
  int *GlobalSUBlingIDs = NULL;  // Complete list after MPI_Allgatherv

  count = 0;
  LocalNumberOfSUBlings = 0;
#ifdef _OPENMP
  if (NumberOfGrids >= 64) {
    const int nthreads = omp_get_max_threads();
    std::vector<std::vector<int>> thread_pairs(static_cast<std::size_t>(nthreads));
#pragma omp parallel num_threads(nthreads)
    {
      const int tid = omp_get_thread_num();
      auto &tp = thread_pairs[static_cast<std::size_t>(tid)];
#pragma omp for schedule(static)
      for (int g1 = 0; g1 < NumberOfGrids; g1++) {
        if (Grids[g1]->GridData->ReturnProcessorNumber() == MyProcessorNumber) {
          for (int g2 = 0; g2 < SiblingList[g1].NumberOfSiblings; g2++) {
            if (Grids[g1]->GridData != SiblingList[g1].GridList[g2]) {
              const int og_id = SiblingList[g1].GridList[g2]->GetGridID();
              HierarchyEntry *og = Grids[og_id];
              if (Grids[g1]->GridData->CheckForSharedFace(
                      og->GridData, MetaData->LeftFaceBoundaryCondition,
                      MetaData->RightFaceBoundaryCondition) == TRUE) {
                HierarchyEntry *ng = og->NextGridNextLevel;
                while (ng) {
                  if (Grids[g1]->GridData->CheckForSharedFace(
                          ng->GridData, MetaData->LeftFaceBoundaryCondition,
                          MetaData->RightFaceBoundaryCondition) == TRUE) {
                    tp.push_back(g1);
                    tp.push_back(ng->GridData->GetGridID());
                  }
                  ng = ng->NextGridThisLevel;
                }
              }
            }
          }
        }
      }
    }
    std::size_t total_ints = 0;
    for (const auto &tp : thread_pairs) {
      total_ints += tp.size();
    }
    count = static_cast<int>(total_ints);
    LocalNumberOfSUBlings = count / 2;
    SUBlingIDs = new int[total_ints > 0 ? total_ints : 1u];
    int pos = 0;
    for (const auto &tp : thread_pairs) {
      if (!tp.empty()) {
        memcpy(SUBlingIDs + pos, tp.data(), tp.size() * sizeof(int));
        pos += static_cast<int>(tp.size());
      }
    }
  } else
#endif
  {
    const int SUBlingArrayIncr = (NumberOfChildGrids > 0) ? (2 * NumberOfChildGrids) : 2;
    int SUBlingArraySize = SUBlingArrayIncr;
    SUBlingIDs = new int[SUBlingArraySize];
    int *NewList = NULL;  // Temporary list when reallocating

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
  }

  // Step 3: Gather remote (coarse_id, subling_id) pairs across MPI ranks
  // (in serial, or when every coarse and child grid belongs to the same single
  // owner rank so no cross-rank SUBling pairs can exist, alias the local buffer
  // directly and skip MPI_Allgather / MPI_Allgatherv).
  int sole_owner = -1;
  if (NumberOfProcessors > 1 && NumberOfGrids > 0) {
    const int p0 = Grids[0]->GridData->ReturnProcessorNumber();
    bool all_same = (p0 >= 0 && p0 < NumberOfProcessors);
    for (grid1 = 1; grid1 < NumberOfGrids && all_same; ++grid1) {
      if (Grids[grid1]->GridData->ReturnProcessorNumber() != p0) {
        all_same = false;
      }
    }
    for (grid1 = 0; grid1 < NumberOfChildGrids && all_same; ++grid1) {
      if (ChildGrids[grid1]->GridData->ReturnProcessorNumber() != p0) {
        all_same = false;
      }
    }
    if (all_same) {
      sole_owner = p0;
    }
  }

  if (NumberOfProcessors == 1 || sole_owner >= 0) {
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

    // Blocking MPI_Allgather uses tuned collective schedules instead of libnbc.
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

  if (use_cache && g_subling_cache[static_cast<std::size_t>(level)].active_borrows == 0) {
    LevelSUBlingCacheEntry &ce = g_subling_cache[static_cast<std::size_t>(level)];
    ce.valid = true;
    ce.rank = MetaData->TopGridRank;
    ce.num_coarse = NumberOfGrids;
    ce.coarse_head = LevelArray[level];
    ce.child_head = (level + 1 < MAX_DEPTH_OF_HIERARCHY) ? LevelArray[level + 1] : nullptr;
    ce.coarse_topo_ep = cur_coarse_ep;
    ce.child_topo_ep = cur_child_ep;
    for (int d = 0; d < MAX_DIMENSION; ++d) {
      ce.left_bc[d] = MetaData->LeftFaceBoundaryCondition[d];
      ce.right_bc[d] = MetaData->RightFaceBoundaryCondition[d];
    }
    ce.coarse_entries.resize(static_cast<std::size_t>(NumberOfGrids));
    ce.coarse_grids.resize(static_cast<std::size_t>(NumberOfGrids));
    ce.coarse_instance_ids.resize(static_cast<std::size_t>(NumberOfGrids));
    ce.coarse_child_ptrs.resize(static_cast<std::size_t>(NumberOfGrids));
    for (grid1 = 0; grid1 < NumberOfGrids; ++grid1) {
      const std::size_t gi = static_cast<std::size_t>(grid1);
      ce.coarse_entries[gi] = Grids[grid1];
      ce.coarse_grids[gi] = Grids[grid1]->GridData;
      ce.coarse_instance_ids[gi] = Grids[grid1]->GridData->GetGridInstanceID();
      ce.coarse_child_ptrs[gi] = Grids[grid1]->NextGridNextLevel;
    }
    ce.child_entries.resize(static_cast<std::size_t>(NumberOfChildGrids));
    ce.child_grids.resize(static_cast<std::size_t>(NumberOfChildGrids));
    ce.child_instance_ids.resize(static_cast<std::size_t>(NumberOfChildGrids));
    for (grid1 = 0; grid1 < NumberOfChildGrids; ++grid1) {
      const std::size_t gi = static_cast<std::size_t>(grid1);
      ce.child_entries[gi] = ChildGrids[grid1];
      ce.child_grids[gi] = ChildGrids[grid1]->GridData;
      ce.child_instance_ids[gi] = ChildGrids[grid1]->GridData->GetGridInstanceID();
    }
    rebuild_cached_subling_nodes(ce, NumberOfGrids, ChildGrids, GlobalSUBlingIDs,
                                 TotalNumberOfSUBlings);
    if (NumberOfGrids > 0) {
      memcpy(*SUBlingList, ce.cached_heads.data(),
             static_cast<std::size_t>(NumberOfGrids) * sizeof(LevelHierarchyEntry *));
    }
    ce.active_borrows += 1;
    g_borrowed_subling_lists.emplace_back(*SUBlingList, level);
  } else {
    // Step 4: Uncached fallback populates heap-allocated linked lists.
    int CoarseGrid, SUBling;
    NextEntry = NULL;
    LastEntry = NULL;

    if (NumberOfProcessors == 1 || sole_owner >= 0) {
      for (grid1 = 0; grid1 < NumberOfGrids; grid1++)
        (*SUBlingList)[grid1] = NULL;
    }

    for (i = 0; i < TotalNumberOfSUBlings; i++) {
      CoarseGrid = GlobalSUBlingIDs[2 * i];
      SUBling = GlobalSUBlingIDs[2 * i + 1];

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
  }

  /* Cleanup */

  if (GlobalSUBlingIDs != SUBlingIDs)
    delete[] GlobalSUBlingIDs;
  delete[] SUBlingIDs;
  delete[] Grids;
  delete[] ChildGrids;

  return SUCCESS;
}
