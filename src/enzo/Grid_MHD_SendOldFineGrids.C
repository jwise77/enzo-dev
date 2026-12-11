/***********************************************************************
/
/  GRID CLASS (Communicates old fine grids)
/
/  written by: David Collins
/  date:       2004-2013
/  modified1:
/
/  PURPOSE:   The divergence free interpolation of Balsara 2001
/             requires information from magnetic fields at the prior timestep
/             for interpolation. This routine communicates the necessary 
/             information before the call to InterpolateFieldValues.
/
/  RETURNS:
/    SUCCESS or FAIL
/
************************************************************************/

#include "preincludes.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "fortran.def"

Eint grid::MHD_SendOldFineGrids(LevelHierarchyEntry *OldFineLevel, grid *ParentGrid,
                                TopGridData *MetaData) {
  Eint StartIndex[MAX_DIMENSION], EndIndex[MAX_DIMENSION], Offset[MAX_DIMENSION], TempDim[3];
  Eint Refinement[MAX_DIMENSION];
  Eint dim;

  ParentGrid->ComputeRefinementFactors(this, Refinement);

  for (dim = 0; dim < GridRank; dim++) {
    StartIndex[dim] =
        enzo::nint((CellLeftEdge[dim][0] - ParentGrid->CellLeftEdge[dim][0]) / CellWidth[dim][0]);
    EndIndex[dim] =
        enzo::nint((CellLeftEdge[dim][GridDimension[dim] - 1] +
                    CellWidth[dim][GridDimension[dim] - 1] - ParentGrid->CellLeftEdge[dim][0]) /
                   CellWidth[dim][0]) -
        1;

    /* Record the offset between the real StartIndex and the one adjusted
       to conform with the parent. */

    Offset[dim] = StartIndex[dim] - Eint(StartIndex[dim] / Refinement[dim]) * Refinement[dim];

    /* Adjust Start/end index to conform with parental cell edges. */

    StartIndex[dim] = Eint(StartIndex[dim] / Refinement[dim]) * Refinement[dim];
    EndIndex[dim] = (Eint(EndIndex[dim] / Refinement[dim]) + 1) * Refinement[dim] - 1;

    TempDim[dim] = EndIndex[dim] - StartIndex[dim] + 1;
  }

  CommunicationDirection = COMMUNICATION_SEND;

  //Compute Interpolation Derivatives
  if (MHD_CID(OldFineLevel, MetaData, Offset, TempDim, Refinement) == FAIL) {
    enzo::print(stderr, "MHD_CID failed.\n");
    return FAIL;
  }

  return SUCCESS;
}
