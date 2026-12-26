/***********************************************************************
/
/  GRID CLASS (FIND THE LIST OF POSSIBLE SIBLINGS FROM CHAINING MESH)
/
/  written by: Greg Bryan
/  date:       October, 2004
/  modified1:
/
/  PURPOSE: This routine looks up the list of possible siblings from
/     the chaining mesh, ignoring cases for which both grids are not
/     on this processor.
/
/  RETURNS: FAIL or SUCCESS
/
************************************************************************/

#include <stdio.h>
#include <stdlib.h>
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

// Purpose: Queries chaining mesh Mesh for all candidate sibling grids overlapping this grid's
// GravitatingMassField (including periodic domain images under LeftBoundaryCondition and
// RightBoundaryCondition), populating list->GridList and list->NumberOfSiblings.
//
// Search & Filtering: Reads either batch-built CSR buffers (Mesh->ChainOffsets != NULL) or
// legacy ChainingMeshLink chains (Mesh->HeadOfChain), deduplicating candidates and retaining
// only pairs where at least one grid resides on MyProcessorNumber.
//
// Algorithm Steps:
//   Step 1: Compute clamped chaining-mesh index bounds for this grid and set OutsideMesh.
//   Step 2: Scan overlapping mesh cells (CSR or linked list) and test deduplicated candidates.
//   Step 3: Scan OutsideGrids / OutsideMesh if this grid extends past a non-periodic boundary.
//   Step 4: Copy deduplicated sibling pointers into a newly allocated list->GridList.
//
// Memory & Residency: Caller owns list->GridList (delete[]); host-only metadata traversal.
int grid::FastSiblingLocatorFindSiblings(ChainingMeshStructure *Mesh, SiblingGridList *list,
                                         boundary_type LeftBoundaryCondition[],
                                         boundary_type RightBoundaryCondition[]) {
  /* declarations */

  int index, n, i1, j1, k1, i, j, k, dim, istart[] = {0, 0, 0}, iend[] = {0, 0, 0};
  FLOAT Left, Right;
  ChainingMeshLink *current_link;
  std::vector<grid *> TempList;
  TempList.reserve(64);

  /* Initialize gravitating mass field parameters. */

  if (GravitatingMassFieldCellSize == FLOAT_UNDEFINED)
    this->InitializeGravitatingMassField(RefineBy);

  /* Initialize the sibling grid list. */

  list->NumberOfSiblings = 0;
  list->GridList = NULL;

  /* Step 1: Compute start and end chaining-mesh indices for this grid. */

  int OutsideMesh = FALSE, InsideMesh = TRUE, AlreadyPresent;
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

  /* Step 2: Scan overlapping chaining-mesh cells (CSR or linked list) for candidate siblings. */

  if (InsideMesh) {
    const bool use_csr = (Mesh->ChainOffsets != NULL);
    for (k = istart[2]; k <= iend[2]; k++) {
      k1 = (GridRank > 2) ? k % Mesh->Dimension[2] : k;
      for (j = istart[1]; j <= iend[1]; j++) {
        j1 = (GridRank > 1) ? j % Mesh->Dimension[1] : j;
        index = (k1 * Mesh->Dimension[1] + j1) * Mesh->Dimension[0];
        for (i = istart[0]; i <= iend[0]; i++) {
          i1 = i % Mesh->Dimension[0];
          const int cell = index + i1;
          auto consider_grid = [&](grid *cand) {
            AlreadyPresent = FALSE;
            for (n = 0; n < list->NumberOfSiblings; n++)
              if (cand == TempList[n])
                AlreadyPresent = TRUE;
            if (!AlreadyPresent && (this->ProcessorNumber == MyProcessorNumber ||
                                    cand->ProcessorNumber == MyProcessorNumber)) {
              if (this->CheckForPossibleOverlap(cand, LeftBoundaryCondition,
                                                RightBoundaryCondition) == TRUE) {
                TempList.push_back(cand);
                list->NumberOfSiblings++;
              }
            }
          };
          if (use_csr) {
            const int c0 = Mesh->ChainOffsets[cell];
            const int c1 = Mesh->ChainOffsets[cell + 1];
            for (int ci = c0; ci < c1; ++ci) {
              consider_grid(Mesh->ChainGrids[ci]);
            }
          } else if (Mesh->HeadOfChain != NULL) {
            current_link = Mesh->HeadOfChain[cell];
            while (current_link != NULL) {
              consider_grid(current_link->GridData);
              current_link = current_link->NextLink;
            }
          }

        }  // end: loop over i
      }  // end: loop over j
    }  // end: loop over k

  }  // end: if (InsideMesh)

  /* Step 3: Check outside-mesh grids when this grid extends beyond a non-periodic boundary. */

  if (OutsideMesh) {
    if (Mesh->ChainOffsets != NULL) {
      for (int oi = 0; oi < Mesh->OutsideCount; ++oi) {
        grid *cand = Mesh->OutsideGrids[oi];
        if (this->ProcessorNumber == MyProcessorNumber ||
            cand->ProcessorNumber == MyProcessorNumber) {
          if (this->CheckForPossibleOverlap(cand, LeftBoundaryCondition, RightBoundaryCondition) ==
              TRUE) {
            TempList.push_back(cand);
            list->NumberOfSiblings++;
          }
        }
      }
    } else {
      current_link = Mesh->OutsideMesh;
      while (current_link != NULL) {
        if (this->ProcessorNumber == MyProcessorNumber ||
            current_link->GridData->ProcessorNumber == MyProcessorNumber) {
          if (this->CheckForPossibleOverlap(current_link->GridData, LeftBoundaryCondition,
                                            RightBoundaryCondition) == TRUE) {
            TempList.push_back(current_link->GridData);
            list->NumberOfSiblings++;
          }
        }
        current_link = current_link->NextLink;
      }
    }
  }

  /* Step 4: Materialize deduplicated sibling pointers into list->GridList. */

  if (list->NumberOfSiblings > 0) {
    list->GridList = new grid *[list->NumberOfSiblings];

    for (i = 0; i < list->NumberOfSiblings; i++) {
      list->GridList[i] = TempList[i];
    }
  }

  return SUCCESS;
}
