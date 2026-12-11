/***********************************************************************
/
/  PROTOSUBGRID CLASS (SHRINK FLAGGING CELL COVERAGE TO MINIMUM POSSIBLE)
/
/  written by: Greg Bryan
/  date:       October, 1995
/  modified1:
/
/  PURPOSE:
/
************************************************************************/

#include <stdio.h>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"

extern "C" void FORTRAN_NAME(copy3dint)(Eint *source, Eint *dest, Eint *sdim1, Eint *sdim2,
                                        Eint *sdim3, Eint *ddim1, Eint *ddim2, Eint *ddim3,
                                        Eint *sstart1, Eint *sstart2, Eint *sstart3, Eint *dstart1,
                                        Eint *dstart2, Eint *dststart3);

Eint ProtoSubgrid::ShrinkToMinimumSize() {
  Eint dim, i, MoveFlag = FALSE, NewGridDim[MAX_DIMENSION], Start[MAX_DIMENSION],
               End[MAX_DIMENSION];
  FLOAT CellWidth;

  /* First, Compute all the signatures. */

  for (dim = 0; dim < GridRank; dim++)
    this->ComputeSignature(dim);

  /* Clear index values. */

  for (dim = 0; dim < MAX_DIMENSION; dim++) {
    Start[dim] = 0;
    End[dim] = 0;
  }

  /* For each dim, find first and last location of a non-zero signature. */

  for (dim = 0; dim < GridRank; dim++) {
    /* Look for the start. */

    i = 0;
    while (i < GridDimension[dim] && Signature[dim][i] == 0)
      i++;
    if (i != 0)
      MoveFlag = TRUE;
    Start[dim] = i + StartIndex[dim];

    if (i == GridDimension[dim]) {
      ENZO_FAIL("No flagged cells in ProtoSubgrid!");
    }

    /* Look for the end. */

    i = GridDimension[dim] - 1;
    while (i >= 0 && Signature[dim][i] == 0)
      i--;
    End[dim] = i + StartIndex[dim];
    if (i != GridDimension[dim] - 1)
      MoveFlag = TRUE;
  }

  /* Move, if necessary. */

  if (MoveFlag) {
    Eint size = 1;
    for (dim = 0; dim < MAX_DIMENSION; dim++) {
      NewGridDim[dim] = End[dim] - Start[dim] + 1;
      size *= NewGridDim[dim];
    }

    /*
    if (debug)
      printf("Shrinking from %" ISYM" %" ISYM" %" ISYM" to %" ISYM" %" ISYM" %" ISYM"\n",
	     GridDimension[0], GridDimension[1], GridDimension[2],
	     NewGridDim[0], NewGridDim[1], NewGridDim[2]); */

    /* Create new buffer and copy selected region of the GridFlaggingField. */

    Eint *TempBuffer = new Eint[size];

    FORTRAN_NAME(copy3dint)(GridFlaggingField, TempBuffer, GridDimension, GridDimension + 1,
                            GridDimension + 2, NewGridDim, NewGridDim + 1, NewGridDim + 2,
                            StartIndex, StartIndex + 1, StartIndex + 2, Start, Start + 1,
                            Start + 2);

    /* Delete old field and put new field in it's place. */

    delete[] GridFlaggingField;
    GridFlaggingField = TempBuffer;

    /* Copy valid parts of the Signatures. */

    for (dim = 0; dim < GridRank; dim++)
      if (StartIndex[dim] != Start[dim])
        for (i = 0; i < NewGridDim[dim]; i++)
          Signature[dim][i] = Signature[dim][i + Start[dim] - StartIndex[dim]];

    /* Set new index information. */

    for (dim = 0; dim < GridRank; dim++) {
      CellWidth = (GridRightEdge[dim] - GridLeftEdge[dim]) / FLOAT(GridDimension[dim]);
      GridDimension[dim] = NewGridDim[dim];
      GridLeftEdge[dim] = GridLeftEdge[dim] + FLOAT(Start[dim] - StartIndex[dim]) * CellWidth;
      GridRightEdge[dim] = GridLeftEdge[dim] + FLOAT(GridDimension[dim]) * CellWidth;
      StartIndex[dim] = Start[dim];
      EndIndex[dim] = End[dim];
    }
  }

  return SUCCESS;
}
