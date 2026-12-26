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
#include <cstdint>
#include <cstring>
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
  int rank = 0;
  std::uint64_t geom_hash = 0;
  boundary_type left_bc[MAX_DIMENSION] = {};
  boundary_type right_bc[MAX_DIMENSION] = {};
  std::vector<grid *> grids;
  std::vector<int> offsets;
  std::vector<grid *> flat_sibs;
};

static std::array<LevelSiblingCacheEntry, MAX_DEPTH_OF_HIERARCHY> g_level_sib_cache;

inline std::uint64_t fnv_mix_u64(std::uint64_t h, std::uint64_t v) noexcept {
  h ^= v;
  return h * 1099511628211ull;
}

inline std::uint64_t compute_level_geom_hash(HierarchyEntry **Grids, int NumberOfGrids,
                                             int top_rank) noexcept {
  std::uint64_t h = 14695981039346656037ull;
  h = fnv_mix_u64(h, static_cast<std::uint64_t>(NumberOfGrids));
  for (int g = 0; g < NumberOfGrids; ++g) {
    grid *gd = Grids[g]->GridData;
    int r = top_rank;
    int dims[MAX_DIMENSION] = {1, 1, 1};
    FLOAT le[MAX_DIMENSION] = {};
    FLOAT re[MAX_DIMENSION] = {};
    gd->ReturnGridInfo(&r, dims, le, re);
    for (int d = 0; d < r; ++d) {
      h = fnv_mix_u64(h, static_cast<std::uint64_t>(dims[d]));
      double ld = static_cast<double>(le[d]);
      double rd = static_cast<double>(re[d]);
      std::uint64_t lb = 0, rb = 0;
      std::memcpy(&lb, &ld, sizeof(lb));
      std::memcpy(&rb, &rd, sizeof(rb));
      h = fnv_mix_u64(h, lb);
      h = fnv_mix_u64(h, rb);
    }
  }
  return h;
}

}  // namespace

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
    std::uint64_t cur_ghash = 0;
    if (use_cache) {
      cur_ghash = compute_level_geom_hash(Grids, NumberOfGrids, MetaData->TopGridRank);
      LevelSiblingCacheEntry &ce = g_level_sib_cache[static_cast<std::size_t>(level)];
      bool hit = ce.valid && ce.rank == MetaData->TopGridRank && ce.geom_hash == cur_ghash &&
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
      if (hit) {
        for (grid1 = 0; grid1 < NumberOfGrids; ++grid1) {
          if (ce.grids[static_cast<std::size_t>(grid1)] != Grids[grid1]->GridData) {
            hit = false;
            break;
          }
        }
      }
      if (hit) {
        for (grid1 = 0; grid1 < NumberOfGrids; ++grid1) {
          const int beg = ce.offsets[static_cast<std::size_t>(grid1)];
          const int end = ce.offsets[static_cast<std::size_t>(grid1) + 1u];
          const int nsib = end - beg;
          SiblingList[grid1].NumberOfSiblings = nsib;
          SiblingList[grid1].GridList = new grid *[nsib];
          if (nsib > 0) {
            std::memcpy(SiblingList[grid1].GridList,
                        ce.flat_sibs.data() + static_cast<std::size_t>(beg),
                        static_cast<std::size_t>(nsib) * sizeof(grid *));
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

    if (use_cache) {
      LevelSiblingCacheEntry &ce = g_level_sib_cache[static_cast<std::size_t>(level)];
      ce.valid = true;
      ce.rank = MetaData->TopGridRank;
      ce.geom_hash = cur_ghash;
      for (int d = 0; d < MAX_DIMENSION; ++d) {
        ce.left_bc[d] = MetaData->LeftFaceBoundaryCondition[d];
        ce.right_bc[d] = MetaData->RightFaceBoundaryCondition[d];
      }
      ce.grids.resize(static_cast<std::size_t>(NumberOfGrids));
      ce.offsets.resize(static_cast<std::size_t>(NumberOfGrids) + 1u);
      int total_sibs = 0;
      for (grid1 = 0; grid1 < NumberOfGrids; ++grid1) {
        ce.grids[static_cast<std::size_t>(grid1)] = Grids[grid1]->GridData;
        ce.offsets[static_cast<std::size_t>(grid1)] = total_sibs;
        total_sibs += SiblingList[grid1].NumberOfSiblings;
      }
      ce.offsets[static_cast<std::size_t>(NumberOfGrids)] = total_sibs;
      ce.flat_sibs.resize(static_cast<std::size_t>(total_sibs));
      for (grid1 = 0; grid1 < NumberOfGrids; ++grid1) {
        const int nsib = SiblingList[grid1].NumberOfSiblings;
        if (nsib > 0) {
          std::memcpy(ce.flat_sibs.data() +
                          static_cast<std::size_t>(ce.offsets[static_cast<std::size_t>(grid1)]),
                      SiblingList[grid1].GridList, static_cast<std::size_t>(nsib) * sizeof(grid *));
        }
      }
    }
  }

  return SUCCESS;
}
