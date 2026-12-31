//
// SetUpSiblingList
// Uses the FastSiblingLocator to set up the list of siblings of grids.
//

#ifdef USE_MPI
#include "mpi.h"
#endif /* USE_MPI */

#include <stdlib.h>
#include <stdio.h>
#include <string.h>
#include <unistd.h>
#include <math.h>
#include <array>
#include <atomic>
#include <cstdint>
#include <vector>

#include "performance.h"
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

int FastSiblingLocatorInitializeStaticChainingMesh(ChainingMeshStructure *Mesh, int Rank,
                                                   int TopGridDims[]);
int FastSiblingLocatorInitialize(ChainingMeshStructure *Mesh, int Rank, int TopGridDims[]);
int FastSiblingLocatorFinalize(ChainingMeshStructure *Mesh);
#ifdef STATIC_SIBLING_LIST
static int StaticSiblingListInitialized = 0;
static std::vector<SiblingGridList> StaticSiblingList;
#endif

namespace {

struct LevelSiblingCacheEntry {
  bool valid = false;
  int active_borrows = 0;
  int rank = 0;
  std::uint64_t topo_ep = 0u;
  boundary_type left_bc[MAX_DIMENSION] = {};
  boundary_type right_bc[MAX_DIMENSION] = {};
  std::vector<HierarchyEntry *> entries;
  std::vector<grid *> grids;
  std::vector<std::uint64_t> instance_ids;
  std::vector<int> proc_nums;
  std::vector<int> offsets;
  std::vector<grid *> flat_sibs;
};

static std::array<LevelSiblingCacheEntry, MAX_DEPTH_OF_HIERARCHY> g_level_sib_cache;
static std::vector<std::pair<SiblingGridList *, int>> g_borrowed_sib_lists;
static std::atomic<std::uint64_t> g_hierarchy_sibling_epoch{1u};
static std::array<std::atomic<std::uint64_t>, MAX_DEPTH_OF_HIERARCHY> g_level_sibling_epoch{};

}  // namespace

std::uint64_t GetHierarchySiblingEpoch() noexcept {
  return g_hierarchy_sibling_epoch.load(std::memory_order_acquire);
}

std::uint64_t GetLevelSiblingEpoch(int level) noexcept {
  if (level >= 0 && level < MAX_DEPTH_OF_HIERARCHY) {
    return g_level_sibling_epoch[static_cast<std::size_t>(level)].load(std::memory_order_acquire) +
           1u;
  }
  return GetHierarchySiblingEpoch();
}

// Invalidates all cached per-level sibling adjacency CSR tables; invoked by
// grid::~grid() for level-0 or uninitialized-level grids.
void InvalidateCachedSiblingLists() noexcept {
  g_hierarchy_sibling_epoch.fetch_add(1u, std::memory_order_acq_rel);
  for (int l = 0; l < MAX_DEPTH_OF_HIERARCHY; ++l) {
    g_level_sibling_epoch[static_cast<std::size_t>(l)].fetch_add(1u, std::memory_order_acq_rel);
  }
  for (auto &ce : g_level_sib_cache) {
    ce.valid = false;
  }
}

// Invalidates cached sibling adjacency CSR table for a single AMR level.
void InvalidateCachedSiblingList(int level) noexcept {
  g_hierarchy_sibling_epoch.fetch_add(1u, std::memory_order_acq_rel);
  if (level >= 0 && level < MAX_DEPTH_OF_HIERARCHY) {
    g_level_sibling_epoch[static_cast<std::size_t>(level)].fetch_add(1u, std::memory_order_acq_rel);
    g_level_sib_cache[static_cast<std::size_t>(level)].valid = false;
  }
}

// Returns true and releases the borrow counter when `sibling_list` aliases a
// cached CSR flat buffer (so caller deletes only `sibling_list`, not per-grid arrays).
bool ConsumeBorrowedSiblingList(SiblingGridList *sibling_list) noexcept {
  for (std::size_t i = 0; i < g_borrowed_sib_lists.size(); ++i) {
    if (g_borrowed_sib_lists[i].first == sibling_list) {
      const int lvl = g_borrowed_sib_lists[i].second;
      if (lvl >= 0 && lvl < MAX_DEPTH_OF_HIERARCHY &&
          g_level_sib_cache[static_cast<std::size_t>(lvl)].active_borrows > 0) {
        g_level_sib_cache[static_cast<std::size_t>(lvl)].active_borrows -= 1;
      }
      g_borrowed_sib_lists[i] = g_borrowed_sib_lists.back();
      g_borrowed_sib_lists.pop_back();
      return true;
    }
  }
  return false;
}

//SetUpSiblingList(Grids, NumberOfGrids,
int CreateSiblingList(HierarchyEntry **Grids, int NumberOfGrids, SiblingGridList *SiblingList,
                      int StaticLevelZero, TopGridData *MetaData, int level) {
  int grid1;

  if (NumberOfGrids == 0)
    return SUCCESS;

  if (NumberOfGrids == 1) {  // only "sibling" is itself.
    SiblingList[0].NumberOfSiblings = 1;
    SiblingList[0].GridList = new grid *[1];
    SiblingList[0].GridList[0] = Grids[0]->GridData;
    return SUCCESS;
  }

#ifdef STATIC_SIBLING_LIST
  if (StaticLevelZero == 1 && level == 0) {
    if (!StaticSiblingListInitialized) {
      if (debug)
        enzo::print(stderr, "INITIALIZE Level 0 StaticSiblingList\n");

      ChainingMeshStructure StaticChainingMesh;

      FastSiblingLocatorInitializeStaticChainingMesh(&StaticChainingMesh, MetaData->TopGridRank,
                                                     MetaData->TopGridDims);

      std::vector<grid *> g_ptrs(static_cast<std::size_t>(NumberOfGrids));
      for (grid1 = 0; grid1 < NumberOfGrids; grid1++)
        g_ptrs[static_cast<std::size_t>(grid1)] = Grids[grid1]->GridData;
      FastSiblingLocatorAddGrids(&StaticChainingMesh, g_ptrs.data(), NumberOfGrids);

      StaticSiblingList.resize(static_cast<std::size_t>(NumberOfGrids));
      for (grid1 = 0; grid1 < NumberOfGrids; grid1++)
        if (Grids[grid1]->GridData->FastSiblingLocatorFindSiblings(
                &StaticChainingMesh, &StaticSiblingList[static_cast<std::size_t>(grid1)],
                MetaData->LeftFaceBoundaryCondition,
                MetaData->RightFaceBoundaryCondition) == FAIL) {
          ENZO_FAIL("Error in grid->FastSiblingLocatorFindSiblings.\n");
        }

      /* Clean up the chaining mesh. */

      FastSiblingLocatorFinalize(&StaticChainingMesh);

      StaticSiblingListInitialized = 1;
    }

  }  // if StaticLevelZero && level == 0
#endif

  ChainingMeshStructure ChainingMesh;

#ifdef STATIC_SIBLING_LIST
  if (StaticLevelZero == 1 && level == 0) {
    for (grid1 = 0; grid1 < NumberOfGrids; grid1++) {
      SiblingList[grid1].NumberOfSiblings =
          StaticSiblingList[static_cast<std::size_t>(grid1)].NumberOfSiblings;
      SiblingList[grid1].GridList = StaticSiblingList[static_cast<std::size_t>(grid1)].GridList;
    }
  }
#endif

  if ((StaticLevelZero == 1 && level != 0) || StaticLevelZero == 0) {
    const bool use_cache = (level >= 0 && level < MAX_DEPTH_OF_HIERARCHY && MetaData != nullptr);
    if (use_cache) {
      LevelSiblingCacheEntry &ce = g_level_sib_cache[static_cast<std::size_t>(level)];
      bool hit = ce.valid && ce.rank == MetaData->TopGridRank &&
                 static_cast<int>(ce.grids.size()) == NumberOfGrids;
      if (hit) {
        for (int d = 0; d < MetaData->TopGridRank; ++d) {
          if (ce.left_bc[d] != MetaData->LeftFaceBoundaryCondition[d] ||
              ce.right_bc[d] != MetaData->RightFaceBoundaryCondition[d]) {
            hit = false;
            break;
          }
        }
      }
      // On single-rank runs, ProcessorNumber never changes without a rebuild, so a matching
      // level_topology_epoch plus first/last grid witness checks validate the cache in O(1).
      const std::uint64_t cur_topo_ep = enzo::mpi::level_topology_epoch(level);
      const bool fast_o1_hit =
          hit && (NumberOfProcessors == 1) && cur_topo_ep != 0u && ce.topo_ep == cur_topo_ep &&
          NumberOfGrids > 0 && ce.entries[0] == Grids[0] && ce.grids[0] == Grids[0]->GridData &&
          ce.instance_ids[0] == Grids[0]->GridData->GetGridInstanceID() &&
          ce.entries[static_cast<std::size_t>(NumberOfGrids - 1)] == Grids[NumberOfGrids - 1] &&
          ce.grids[static_cast<std::size_t>(NumberOfGrids - 1)] ==
              Grids[NumberOfGrids - 1]->GridData &&
          ce.instance_ids[static_cast<std::size_t>(NumberOfGrids - 1)] ==
              Grids[NumberOfGrids - 1]->GridData->GetGridInstanceID();
      // Reuse flattened sibling CSR lists on exact pointer, GridInstanceID, ProcessorNumber, and BC match.
      if (hit && !fast_o1_hit) {
        for (grid1 = 0; grid1 < NumberOfGrids; ++grid1) {
          const std::size_t gi = static_cast<std::size_t>(grid1);
          if (ce.entries[gi] != Grids[grid1] || ce.grids[gi] != Grids[grid1]->GridData ||
              ce.instance_ids[gi] != Grids[grid1]->GridData->GetGridInstanceID() ||
              ce.proc_nums[gi] != Grids[grid1]->GridData->ReturnProcessorNumber()) {
            hit = false;
            break;
          }
        }
      }
      // Reuse flattened sibling CSR lists on exact pointer, GridInstanceID, and BC match.
      // Alias flat_sibs directly with zero per-grid allocations when no other borrow is live.
      if (hit) {
        if (ce.active_borrows == 0) {
          grid **flat_base = ce.flat_sibs.data();
          for (grid1 = 0; grid1 < NumberOfGrids; ++grid1) {
            const int beg = ce.offsets[static_cast<std::size_t>(grid1)];
            const int end = ce.offsets[static_cast<std::size_t>(grid1) + 1u];
            const int nsib = end - beg;
            SiblingList[grid1].NumberOfSiblings = nsib;
            SiblingList[grid1].GridList = (nsib > 0) ? (flat_base + beg) : nullptr;
          }
          ce.active_borrows += 1;
          g_borrowed_sib_lists.emplace_back(SiblingList, level);
        } else {
          for (grid1 = 0; grid1 < NumberOfGrids; ++grid1) {
            const int beg = ce.offsets[static_cast<std::size_t>(grid1)];
            const int end = ce.offsets[static_cast<std::size_t>(grid1) + 1u];
            const int nsib = end - beg;
            SiblingList[grid1].NumberOfSiblings = nsib;
            SiblingList[grid1].GridList = new grid *[nsib];
            if (nsib > 0) {
              memcpy(SiblingList[grid1].GridList,
                     ce.flat_sibs.data() + static_cast<std::size_t>(beg),
                     static_cast<std::size_t>(nsib) * sizeof(grid *));
            }
          }
        }
        return SUCCESS;
      }
    }

    FastSiblingLocatorInitialize(&ChainingMesh, MetaData->TopGridRank, MetaData->TopGridDims);

    /* Add all the grids to the chaining mesh using flat CSR storage. */

    {
      std::vector<grid *> g_ptrs(static_cast<std::size_t>(NumberOfGrids));
      for (grid1 = 0; grid1 < NumberOfGrids; grid1++)
        g_ptrs[static_cast<std::size_t>(grid1)] = Grids[grid1]->GridData;
      FastSiblingLocatorAddGrids(&ChainingMesh, g_ptrs.data(), NumberOfGrids);
    }

    /* For each grid, get a list of possible siblings from the chaining mesh. */

    int sib_failed = FALSE;
#ifdef _OPENMP
#pragma omp parallel for if (NumberOfGrids > 1) schedule(dynamic, 1)
#endif
    for (grid1 = 0; grid1 < NumberOfGrids; grid1++) {
      if (Grids[grid1]->GridData->FastSiblingLocatorFindSiblings(
              &ChainingMesh, &SiblingList[grid1], MetaData->LeftFaceBoundaryCondition,
              MetaData->RightFaceBoundaryCondition) == FAIL) {
#ifdef _OPENMP
#pragma omp atomic write
#endif
        sib_failed = TRUE;
      }
    }
    if (sib_failed) {
      ENZO_FAIL("Error in grid->FastSiblingLocatorFindSiblings.\n");
    }

    /* Clean up the chaining mesh. */

    FastSiblingLocatorFinalize(&ChainingMesh);

    if (use_cache && g_level_sib_cache[static_cast<std::size_t>(level)].active_borrows == 0) {
      LevelSiblingCacheEntry &ce = g_level_sib_cache[static_cast<std::size_t>(level)];
      ce.valid = true;
      ce.rank = MetaData->TopGridRank;
      ce.topo_ep = enzo::mpi::level_topology_epoch(level);
      for (int d = 0; d < MAX_DIMENSION; ++d) {
        ce.left_bc[d] = MetaData->LeftFaceBoundaryCondition[d];
        ce.right_bc[d] = MetaData->RightFaceBoundaryCondition[d];
      }
      ce.entries.resize(static_cast<std::size_t>(NumberOfGrids));
      ce.grids.resize(static_cast<std::size_t>(NumberOfGrids));
      ce.instance_ids.resize(static_cast<std::size_t>(NumberOfGrids));
      ce.proc_nums.resize(static_cast<std::size_t>(NumberOfGrids));
      ce.offsets.resize(static_cast<std::size_t>(NumberOfGrids) + 1u);
      int total_sibs = 0;
      for (grid1 = 0; grid1 < NumberOfGrids; ++grid1) {
        const std::size_t gi = static_cast<std::size_t>(grid1);
        ce.entries[gi] = Grids[grid1];
        ce.grids[gi] = Grids[grid1]->GridData;
        ce.instance_ids[gi] = Grids[grid1]->GridData->GetGridInstanceID();
        ce.proc_nums[gi] = Grids[grid1]->GridData->ReturnProcessorNumber();
        ce.offsets[gi] = total_sibs;
        total_sibs += SiblingList[grid1].NumberOfSiblings;
      }
      ce.offsets[static_cast<std::size_t>(NumberOfGrids)] = total_sibs;
      ce.flat_sibs.resize(static_cast<std::size_t>(total_sibs));
      for (grid1 = 0; grid1 < NumberOfGrids; ++grid1) {
        const int nsib = SiblingList[grid1].NumberOfSiblings;
        if (nsib > 0) {
          memcpy(ce.flat_sibs.data() +
                     static_cast<std::size_t>(ce.offsets[static_cast<std::size_t>(grid1)]),
                 SiblingList[grid1].GridList, static_cast<std::size_t>(nsib) * sizeof(grid *));
        }
      }
    }
  }

  return SUCCESS;
}
