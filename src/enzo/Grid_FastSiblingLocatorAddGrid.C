/***********************************************************************
/
/  GRID CLASS (ADD A GRID INTO THE CHAINING MESH)
/
/  written by: Greg Bryan
/  date:       October, 2004
/  modified1:
/
/  PURPOSE: This routine adds links into the part of the chaining mesh
/     which the grid overlays.
/
/  RETURNS: FAIL or SUCCESS
/
************************************************************************/

#include <stdio.h>
#include <stdlib.h>
#include <cstdint>
#include <cstring>
#include <vector>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "EnzoOpenMP.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "FastSiblingLocator.h"

// Registers this grid in all cells of chaining mesh Mesh overlapped by its GravitatingMassField
// bounding box (code length units), lazily initializing GravitatingMassField if unset. Grids
// extending past non-periodic Mesh bounds are clamped and appended to Mesh->OutsideMesh.
// Host-only; prepends ChainingMeshLink nodes into Mesh->HeadOfChain.
int grid::FastSiblingLocatorAddGrid(ChainingMeshStructure *Mesh) {
  /* declarations */

  int index, i, j, k, i1, j1, k1, dim, istart[] = {0, 0, 0}, iend[] = {0, 0, 0};
  FLOAT Left, Right;
  ChainingMeshLink *new_link;

  /* Initialize gravitating mass field parameters. */

  if (GravitatingMassFieldCellSize == FLOAT_UNDEFINED)
    this->InitializeGravitatingMassField(RefineBy);

  /* Compute start and end indices of. */

  int OutsideMesh = FALSE, InsideMesh = TRUE;
  for (dim = 0; dim < GridRank; dim++) {
    /* Compute Left and Right edge of this grid.
       Use the GravitatingMassFieldLeftEdge and RightEdge because
       it is the largest region (and equal to CellLeft and Right if gravity
       is off). */

    Left = GravitatingMassFieldLeftEdge[dim];
    Right = GravitatingMassFieldLeftEdge[dim] +
            GravitatingMassFieldCellSize * GravitatingMassFieldDimension[dim];

    /* If the boundary conditions are not periodic and this grid extends
       outside the chaining mesh then truncate it at the boundary and
       set the outside mesh flag. */

    if (Left < Mesh->LeftEdge[dim] && Mesh->BoundaryType[dim] != periodic) {
      Left = Mesh->LeftEdge[dim];
      OutsideMesh = TRUE;
    }

    if (Right > Mesh->RightEdge[dim] && Mesh->BoundaryType[dim] != periodic) {
      Right = Mesh->RightEdge[dim];
      OutsideMesh = TRUE;
    }

    /* If the grid is outside the chaining mesh entirely, then skip rest. */

    if (Right < Mesh->LeftEdge[dim] || Left > Mesh->RightEdge[dim]) {
      InsideMesh = FALSE;
      break;
    }

    /* Convert Left and Right into a (floating point) index and add the
       dimension size to it in case the Left or Right are negative
       (we take the mod of this later so it has no effect otherwise). */

    Left = (Left - Mesh->LeftEdge[dim]) / Mesh->CellSize[dim] + Mesh->Dimension[dim];
    Right = (Right - Mesh->LeftEdge[dim]) / Mesh->CellSize[dim] + Mesh->Dimension[dim];

    /* Convert into integer. */

    istart[dim] = enzo::nint(Left);
    iend[dim] = enzo::nint(Right);
  }

  /* If this grid lies inside the chaining mesh, then loop over all
     mesh points that overlap with this grid and add a linked list pointing
     to this grid. */

  if (InsideMesh) {
    if (Mesh->HeadOfChain == NULL && Mesh->MeshSize > 0) {
      Mesh->HeadOfChain = new ChainingMeshLink *[Mesh->MeshSize]();
    }
    for (k = istart[2]; k <= iend[2]; k++) {
      k1 = (GridRank > 2) ? k % Mesh->Dimension[2] : k;
      for (j = istart[1]; j <= iend[1]; j++) {
        j1 = (GridRank > 1) ? j % Mesh->Dimension[1] : j;
        index = (k1 * Mesh->Dimension[1] + j1) * Mesh->Dimension[0];
        for (i = istart[0]; i <= iend[0]; i++) {
          i1 = i % Mesh->Dimension[0];
          new_link = new ChainingMeshLink;
          new_link->NextLink = Mesh->HeadOfChain[index + i1];
          new_link->GridData = this;
          Mesh->HeadOfChain[index + i1] = new_link;
        }
      }
    }
  }

  /* If this grid lies outside the chaining mesh (either partially or
     entirely), then add this grid to that linked list. */

  if (OutsideMesh) {
    new_link = new ChainingMeshLink;
    new_link->NextLink = Mesh->OutsideMesh;
    new_link->GridData = this;
    Mesh->OutsideMesh = new_link;
  }

  return SUCCESS;
}

// Purpose: Batch-builds CSR arrays (ChainOffsets, ChainGrids, OutsideGrids) on Mesh for all
// NumberOfGrids grids on a hierarchy level, replacing per-grid ChainingMeshLink heap allocations
// during sibling locator setup.
//
// Algorithm Steps:
//   Step 1: Compute clamped chaining-mesh index bounds per grid in parallel via OpenMP.
//   Step 2: Tally overlapping grid counts per mesh cell and total out-of-bounds grids.
//   Step 3: Allocate and prefix-sum CSR ChainOffsets, ChainGrids, and OutsideGrids arrays.
//   Step 4: Populate ChainGrids in reverse grid order to preserve legacy LIFO prepend order.
//
// Concurrency & Invariants: Enables OpenMP parallel for when NumberOfGrids >= 32 and
// max_threads() > 1 using thread_local scratch vectors; initializes unset GravitatingMassField
// parameters during Step 1. Host-only.
int FastSiblingLocatorAddGrids(ChainingMeshStructure *Mesh, grid *const *Grids, int NumberOfGrids) {
  if (Mesh == NULL || Grids == NULL || NumberOfGrids <= 0) {
    return SUCCESS;
  }
  // Adaptively shrink freshly initialized 3D CSR chaining meshes on sparse AMR
  // levels so small-grid levels (e.g., 5-720 grids on L6-L12) avoid allocating,
  // zeroing, and prefix-summing a 1 MiB 64^3 table hundreds of times per cycle.
  if (Mesh->HeadOfChain == NULL && Mesh->ChainOffsets == NULL && Mesh->Rank == 3) {
    const int dim_cap = (NumberOfGrids <= 128)
                            ? 4
                            : ((NumberOfGrids <= 1024)
                                   ? 8
                                   : ((NumberOfGrids <= 4096)
                                          ? 16
                                          : ((NumberOfGrids <= 16384) ? 32 : 128)));
    int new_size = 1;
    for (int d = 0; d < 3; ++d) {
      if (Mesh->Dimension[d] > dim_cap) {
        Mesh->Dimension[d] = dim_cap;
        Mesh->CellSize[d] = (Mesh->RightEdge[d] - Mesh->LeftEdge[d]) / Mesh->Dimension[d];
      }
      new_size *= Mesh->Dimension[d];
    }
    Mesh->MeshSize = new_size;
  }
  const int msize = Mesh->MeshSize;
  const int m0 = Mesh->Dimension[0];
  const int m1 = Mesh->Dimension[1];
  const int m2 = Mesh->Dimension[2];
  if (msize <= 0 || m0 <= 0 || m1 <= 0 || m2 <= 0) {
    return SUCCESS;
  }

  struct GridBoxBounds {
    int istart[3] = {0, 0, 0};
    int iend[3] = {0, 0, 0};
    int rank = 3;
    std::uint8_t inside = 0;
    std::uint8_t outside = 0;
  };

  static thread_local std::vector<GridBoxBounds> boxes;
  static thread_local std::vector<int> cell_counts;
  static thread_local std::vector<int> write_pos;
  boxes.resize(static_cast<std::size_t>(NumberOfGrids));
  cell_counts.assign(static_cast<std::size_t>(msize), 0);
  int outside_total = 0;
  GridBoxBounds *const boxes_ptr = boxes.data();

// Step 1: Compute clamped chaining-mesh cell index bounds for each grid in parallel.
#ifdef _OPENMP
  const bool par_build = (NumberOfGrids >= 32 && enzo_omp::max_threads() > 1);
#pragma omp parallel for if (par_build) schedule(dynamic, 16)
#endif
  for (int g = 0; g < NumberOfGrids; ++g) {
    grid *gd = Grids[g];
    if (gd == NULL) {
      continue;
    }
    if (gd->ReturnGravitatingMassFieldCellSize() == FLOAT_UNDEFINED) {
      gd->InitializeGravitatingMassField(RefineBy);
    }
    const int rank = gd->GetGridRank();
    GridBoxBounds b{};
    b.rank = rank;
    int outside = 0;
    int inside = 1;
    for (int dim = 0; dim < rank; ++dim) {
      FLOAT Left = gd->ReturnGravitatingMassFieldLeftEdge(dim);
      FLOAT Right = Left + gd->ReturnGravitatingMassFieldCellSize() *
                               gd->ReturnGravitatingMassFieldDimension(dim);
      if (Left < Mesh->LeftEdge[dim] && Mesh->BoundaryType[dim] != periodic) {
        Left = Mesh->LeftEdge[dim];
        outside = 1;
      }
      if (Right > Mesh->RightEdge[dim] && Mesh->BoundaryType[dim] != periodic) {
        Right = Mesh->RightEdge[dim];
        outside = 1;
      }
      if (Right < Mesh->LeftEdge[dim] || Left > Mesh->RightEdge[dim]) {
        inside = 0;
        break;
      }
      // Offset by Mesh->Dimension[dim] so modulo indexing handles negative periodic wraps.
      Left = (Left - Mesh->LeftEdge[dim]) / Mesh->CellSize[dim] + Mesh->Dimension[dim];
      Right = (Right - Mesh->LeftEdge[dim]) / Mesh->CellSize[dim] + Mesh->Dimension[dim];
      b.istart[dim] = enzo::nint(Left);
      b.iend[dim] = enzo::nint(Right);
    }
    b.inside = static_cast<std::uint8_t>(inside);
    b.outside = static_cast<std::uint8_t>(outside);
    boxes_ptr[g] = b;
  }

  // Step 2: Count overlapping grids per chaining-mesh cell and total outside-mesh grids.
  for (int g = 0; g < NumberOfGrids; ++g) {
    if (Grids[g] == NULL) {
      continue;
    }
    const GridBoxBounds &b = boxes[static_cast<std::size_t>(g)];
    if (b.inside) {
      for (int k = b.istart[2]; k <= b.iend[2]; ++k) {
        const int k1 = (b.rank > 2) ? (k % m2) : k;
        for (int j = b.istart[1]; j <= b.iend[1]; ++j) {
          const int j1 = (b.rank > 1) ? (j % m1) : j;
          const int row = (k1 * m1 + j1) * m0;
          for (int i = b.istart[0]; i <= b.iend[0]; ++i) {
            const int idx = row + (i % m0);
            cell_counts[static_cast<std::size_t>(idx)] += 1;
          }
        }
      }
    }
    if (b.outside) {
      outside_total += 1;
    }
  }

  // Step 3: Prefix-sum counts into CSR ChainOffsets and allocate ChainGrids / OutsideGrids.
  delete[] Mesh->ChainOffsets;
  delete[] Mesh->ChainGrids;
  delete[] Mesh->OutsideGrids;

  Mesh->ChainOffsets = new int[static_cast<std::size_t>(msize) + 1];
  int total_links = 0;
  for (int c = 0; c < msize; ++c) {
    Mesh->ChainOffsets[c] = total_links;
    total_links += cell_counts[static_cast<std::size_t>(c)];
  }
  Mesh->ChainOffsets[msize] = total_links;
  Mesh->ChainGrids = (total_links > 0) ? new grid *[static_cast<std::size_t>(total_links)] : NULL;
  Mesh->OutsideCount = outside_total;
  Mesh->OutsideGrids =
      (outside_total > 0) ? new grid *[static_cast<std::size_t>(outside_total)] : NULL;

  write_pos.assign(Mesh->ChainOffsets, Mesh->ChainOffsets + msize);
  int out_pos = 0;

  // Step 4: Deterministic reverse fill preserves legacy linked-list LIFO prepend order.
  for (int g = NumberOfGrids - 1; g >= 0; --g) {
    grid *gd = Grids[g];
    if (gd == NULL) {
      continue;
    }
    const GridBoxBounds &b = boxes[static_cast<std::size_t>(g)];
    if (b.inside) {
      for (int k = b.istart[2]; k <= b.iend[2]; ++k) {
        const int k1 = (b.rank > 2) ? (k % m2) : k;
        for (int j = b.istart[1]; j <= b.iend[1]; ++j) {
          const int j1 = (b.rank > 1) ? (j % m1) : j;
          const int row = (k1 * m1 + j1) * m0;
          for (int i = b.istart[0]; i <= b.iend[0]; ++i) {
            const int idx = row + (i % m0);
            Mesh->ChainGrids[write_pos[static_cast<std::size_t>(idx)]++] = gd;
          }
        }
      }
    }
    if (b.outside) {
      Mesh->OutsideGrids[out_pos++] = gd;
    }
  }

  return SUCCESS;
}
