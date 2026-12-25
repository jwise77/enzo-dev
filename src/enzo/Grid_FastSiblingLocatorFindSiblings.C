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

  /* Fast direct-scan path populated by FastSiblingLocatorAddGrids() for small grid counts. */
  if (Mesh->ChainOffsets == NULL && Mesh->HeadOfChain == NULL && Mesh->OutsideGrids != NULL) {
    for (int oi = 0; oi < Mesh->OutsideCount; ++oi) {
      grid *cand = Mesh->OutsideGrids[oi];
      if (this->ProcessorNumber == MyProcessorNumber ||
          cand->ProcessorNumber == MyProcessorNumber) {
        if (this->CheckForPossibleOverlap(cand, LeftBoundaryCondition, RightBoundaryCondition) ==
            TRUE) {
          if (list->NumberOfSiblings > MAX_NUMBER_OF_SUBGRIDS) {
            ENZO_VFAIL("DC3 no of sibs > MAX_NUMBER_OF_SUBGRIDS {}\n", list->NumberOfSiblings)
          }
          TempList.push_back(cand);
          list->NumberOfSiblings++;
        }
      }
    }
    if (list->NumberOfSiblings > 0) {
      list->GridList = new grid *[list->NumberOfSiblings];
      for (i = 0; i < list->NumberOfSiblings; i++) {
        list->GridList[i] = TempList[i];
      }
    }
    return SUCCESS;
  }

  /* Compute start and end indices of. */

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

  /* If this grid lies inside the chaining mesh, then loop over all
     mesh points that overlap with this grid and look up the grids. */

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
            if (list->NumberOfSiblings > MAX_NUMBER_OF_SUBGRIDS) {
              ENZO_VFAIL("DC no of sibs > MAX_NUMBER_OF_SUBGRIDS {}\n", list->NumberOfSiblings)
            }
            for (n = 0; n < list->NumberOfSiblings; n++)
              if (cand == TempList[n])
                AlreadyPresent = TRUE;
            if (!AlreadyPresent && (this->ProcessorNumber == MyProcessorNumber ||
                                    cand->ProcessorNumber == MyProcessorNumber)) {
              if (this->CheckForPossibleOverlap(cand, LeftBoundaryCondition,
                                                RightBoundaryCondition) == TRUE) {
                if (list->NumberOfSiblings > MAX_NUMBER_OF_SUBGRIDS) {
                  ENZO_VFAIL("DC2 no of sibs > MAX_NUMBER_OF_SUBGRIDS {}\n", list->NumberOfSiblings)
                }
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

  /* If this grid lies outside the chaining mesh (either partially or
     entirely), then check outside grids. */

  if (OutsideMesh) {
    if (Mesh->ChainOffsets != NULL) {
      for (int oi = 0; oi < Mesh->OutsideCount; ++oi) {
        grid *cand = Mesh->OutsideGrids[oi];
        if (this->ProcessorNumber == MyProcessorNumber ||
            cand->ProcessorNumber == MyProcessorNumber) {
          if (this->CheckForPossibleOverlap(cand, LeftBoundaryCondition, RightBoundaryCondition) ==
              TRUE) {
            if (list->NumberOfSiblings > MAX_NUMBER_OF_SUBGRIDS) {
              ENZO_VFAIL("DC3 no of sibs > MAX_NUMBER_OF_SUBGRIDS {}\n", list->NumberOfSiblings)
            }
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
            if (list->NumberOfSiblings > MAX_NUMBER_OF_SUBGRIDS) {
              ENZO_VFAIL("DC3 no of sibs > MAX_NUMBER_OF_SUBGRIDS {}\n", list->NumberOfSiblings)
            }
            TempList.push_back(current_link->GridData);
            list->NumberOfSiblings++;
          }
        }
        current_link = current_link->NextLink;
      }
    }
  }

  /* Create an array and copy over list of grids. */

  if (list->NumberOfSiblings > 0) {
    list->GridList = new grid *[list->NumberOfSiblings];

    for (i = 0; i < list->NumberOfSiblings; i++) {
      if (i > MAX_NUMBER_OF_SUBGRIDS) {
        enzo::print(stderr, "DC4 no of sibs > MAX_NUMBER_OF_SUBGRIDS {}\n", i);
      }
      list->GridList[i] = TempList[i];
    }
  }

  return SUCCESS;
}
