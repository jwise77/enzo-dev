/***********************************************************************
/
/  GRID CLASS (INTERPOLATE RADIATION FIELD FROM PARENT GRID)
/
/  written by: Greg Bryan
/  date:       November, 1994
/  modified1:  July, 2009 by John Wise to only consider radiation
/
/  PURPOSE:
/    This function interpolates boundary values from the parent grid
/    (specified in the argument) to the current grid.  The interpolation
/    used should be monotonic and conservative (and preferably third-
/    order accurate).  The values are also interpolated linearly in time,
/    using the OldBaryonField and BaryonField of the parent.  Make sure
/    that both of these fields have intact boundary values.
/
/  RETURNS: FAIL or SUCCESS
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

/* function prototypes */

extern "C" void FORTRAN_NAME(interpolate)(Eint *rank, Real *pfield, Eint pdim[], Eint pis[],
                                          Eint pie[], Eint r[], Real *field, Eint dim[], Eint is[],
                                          Real *work, interpolation_type *imethod, Eint *posflag,
                                          Eint *ierror);
extern "C" void FORTRAN_NAME(copy3d)(Real *source, Real *dest, Eint *sdim1, Eint *sdim2,
                                     Eint *sdim3, Eint *ddim1, Eint *ddim2, Eint *ddim3,
                                     Eint *sstart1, Eint *sstart2, Eint *sstart3, Eint *dstart1,
                                     Eint *dstart2, Eint *dstart3);
extern "C" void FORTRAN_NAME(mult3d)(Real *source, Real *dest, Eint *sdim1, Eint *sdim2,
                                     Eint *sdim3, Eint *ddim1, Eint *ddim2, Eint *ddim3,
                                     Eint *sstart1, Eint *sstart2, Eint *sstart3, Eint *dstart1,
                                     Eint *dstart2, Eint *dstart3);
extern "C" void FORTRAN_NAME(div3d)(Real *source, Real *dest, Eint *sdim1, Eint *sdim2, Eint *sdim3,
                                    Eint *ddim1, Eint *ddim2, Eint *ddim3, Eint *sstart1,
                                    Eint *sstart2, Eint *sstart3, Eint *dstart1, Eint *dstart2,
                                    Eint *dstart3, Eint *rstart1, Eint *rstart2, Eint *rstart3,
                                    Eint *rend1, Eint *rend2, Eint *rend3);
extern "C" void FORTRAN_NAME(combine3d)(Real *source1, Real *weight1, Real *source2, Real *weight2,
                                        Real *dest, Eint *sdim1, Eint *sdim2, Eint *sdim3,
                                        Eint *ddim1, Eint *ddim2, Eint *ddim3, Eint *sstart1,
                                        Eint *sstart2, Eint *sstart3, Eint *dstart1, Eint *dstart2,
                                        Eint *dstart3, Eint *ivel_flag, Eint *irefine);

/* InterpolateBoundaryFromParent function */

Eint grid::InterpolateRadiationFromParent(grid *ParentGrid, Eint Field) {
  /* Return if this doesn't involve us. */

  if (RadiativeTransferFLD == FALSE)
    return SUCCESS;

  if (ProcessorNumber != MyProcessorNumber && ParentGrid->ProcessorNumber != MyProcessorNumber)
    return SUCCESS;

  if (MyProcessorNumber == ProcessorNumber) {
    this->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
  }
  if (MyProcessorNumber == ParentGrid->ProcessorNumber) {
    ParentGrid->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
  }

  /* declarations */

  Eint StartIndex[MAX_DIMENSION], EndIndex[MAX_DIMENSION];
  Eint ParentStartIndex[MAX_DIMENSION], ParentTempEndIndex[MAX_DIMENSION];
  Eint Refinement[MAX_DIMENSION], Offset[MAX_DIMENSION];
  Eint ZeroVector[MAX_DIMENSION], ParentTempStartIndex[MAX_DIMENSION];
  Eint ParentTempDim[MAX_DIMENSION], TempDim[MAX_DIMENSION];
  Eint ParentDim[MAX_DIMENSION];
  Eint ParentTempSize, WorkSize, TempSize, GridSize, Zero = 0;
  Eint dim, interp_error;
  Real *TemporaryField, *Work, *ParentTemp;

  interp_error = FALSE;

  /* Compute refinement factors and set zero. */

  ParentGrid->ComputeRefinementFactors(this, Refinement);
  for (dim = 0; dim < MAX_DIMENSION; dim++)
    ZeroVector[dim] = 0;

  /* Find field */

  Eint FieldNum;
  if ((FieldNum = FindField(Field, FieldType, NumberOfBaryonFields)) < 0)
    ENZO_FAIL("Cannot find field to interpolate!");

  /* Set up array of flags if we are using SecondOrderB interpolation
     method.  These flags indicate if the quantity must always by > 0.
     For Zeus interpolation, they are overloaded as cell vs. face flags. */

  Eint SecondOrderBFlag;
  SecondOrderBFlag = (InterpolationMethod == SecondOrderB) ? 2 : 0;

  /* Compute the start and end indicies (in this grid units) of this grid
     within it's parent */
  /* StartIndex = cells from left edge of parent active region
     to left edge of grid total region
     + boundary cells of parent grid (current grid units). */
  /*   EndIndex = cells from left  edge of parent active region
       to right edge of grid total region
       + boundary cells of parent grid (current grid units). */
  /* Ee adjust StartIndex and EndIndex to start and end at a parental
     cell edge - this means interpolating a larger region than is
     necessary. */

  ParentTempSize = TempSize = WorkSize = GridSize = 1;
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

    /* Compute values for the ParentTemp fields. */

    ParentStartIndex[dim] = StartIndex[dim] / Refinement[dim];
    ParentTempDim[dim] = (EndIndex[dim] - StartIndex[dim] + 1) / Refinement[dim];
    ParentDim[dim] = ParentGrid->GridDimension[dim];

    /* Set the start and and end indicies to pass to interpolate. */

    ParentTempStartIndex[dim] = Refinement[dim];
    ParentTempEndIndex[dim] = Refinement[dim] * (ParentTempDim[dim] + 1) - 1;

    /* Add an extra cell to each side of the ParentTemp field since the
       interpolator will require it (and error check). */

    ParentStartIndex[dim] -= 1;
    ParentTempDim[dim] += 2;
    if (ParentStartIndex[dim] < 0 ||
        ParentStartIndex[dim] + ParentTempDim[dim] > ParentGrid->GridDimension[dim]) {
      ENZO_VFAIL(
          "Parent grid not big enough for interpolation!  ParentStartIndex[{}] = {}  ParentTempDim "
          "= {}\n",
          dim, ParentStartIndex[dim], ParentTempDim[dim])
    }

    /* Compute the dimensions of the current grid temporary field. */

    TempDim[dim] = EndIndex[dim] - StartIndex[dim] + 1;

    /* Compute size of current grid (in floats) for the temp fields. */

    ParentTempSize *= ParentTempDim[dim];
    TempSize *= TempDim[dim];
    WorkSize *= (TempDim[dim] / Refinement[dim] + 1);
    GridSize *= GridDimension[dim];
  }

  /* Fill out the rest if dim < MAX_DIMENSION. */

  for (dim = GridRank; dim < MAX_DIMENSION; dim++) {
    ParentTempDim[dim] = 1;
    ParentStartIndex[dim] = 0;
    ParentTempEndIndex[dim] = 0;
    ParentDim[dim] = 1;
    TempDim[dim] = 1;
    Offset[dim] = 0;
  }

  /* Copy data from other processor if needed (modify ParentDim and
     ParentStartIndex to reflect the fact that we are only coping part of
     the grid. */

  if (ProcessorNumber != ParentGrid->ProcessorNumber) {
    ParentGrid->CommunicationSendRegion(ParentGrid, ProcessorNumber, FieldNum, NEW_ONLY,
                                        ParentStartIndex, ParentTempDim);
    for (dim = 0; dim < GridRank; dim++) {
      ParentDim[dim] = ParentTempDim[dim];
      ParentStartIndex[dim] = 0;
    }
  }

  /* Return if this is not our concern. */

  if (ProcessorNumber != MyProcessorNumber)
    return SUCCESS;

  /* Allocate temporary space. */

  TemporaryField = new Real[TempSize];
  Work = new Real[WorkSize];
  ParentTemp = new Real[ParentTempSize];

  /* Copy just the required section from the parent fields to the
     temp space. */

  FORTRAN_NAME(copy3d)(ParentGrid->BaryonField[FieldNum], ParentTemp, ParentDim, ParentDim + 1,
                       ParentDim + 2, ParentTempDim, ParentTempDim + 1, ParentTempDim + 2, &Zero,
                       &Zero, &Zero, ParentStartIndex, ParentStartIndex + 1, ParentStartIndex + 2);

  /* Do the interpolation for the emissivity fields. */

  FORTRAN_NAME(interpolate)(&GridRank, ParentTemp, ParentTempDim, ParentTempStartIndex,
                            ParentTempEndIndex, Refinement, TemporaryField, TempDim, ZeroVector,
                            Work, &InterpolationMethod, &SecondOrderBFlag, &interp_error);

  if (interp_error) {
    ENZO_VFAIL(
        "P{}: Error interpolating emissivity.\nParentGrid ID = {}\n\t LeftEdge  = {:f} {:f} "
        "{:f}\n\t RightEdge = {:f} {:f} {:f}\nThisGrid ID = {}\n\t LeftEdge  = {:f} {:f} {:f}\n\t "
        "RightEdge = {:f} {:f} {:f}\n",
        MyProcessorNumber, ParentGrid->ID, ParentGrid->GridLeftEdge[0], ParentGrid->GridLeftEdge[1],
        ParentGrid->GridLeftEdge[2], ParentGrid->GridRightEdge[0], ParentGrid->GridRightEdge[1],
        ParentGrid->GridRightEdge[2], this->ID, this->GridLeftEdge[0], this->GridLeftEdge[1],
        this->GridLeftEdge[2], this->GridRightEdge[0], this->GridRightEdge[1],
        this->GridRightEdge[2])
  }

  /* Copy needed portion of temp field to current grid. */

  if (BaryonField[FieldNum] == NULL) {
    this->EnsureBaryonSlabCapacity(NumberOfBaryonFields, GridSize, NumberOfBaryonFields);
  }

  FORTRAN_NAME(copy3d)(TemporaryField, BaryonField[FieldNum], TempDim, TempDim + 1, TempDim + 2,
                       GridDimension, GridDimension + 1, GridDimension + 2, &Zero, &Zero, &Zero,
                       Offset, Offset + 1, Offset + 2);

  delete[] Work;
  delete[] TemporaryField;
  delete[] ParentTemp;

  /* Clean up if we have transfered data. */

  if (MyProcessorNumber != ParentGrid->ProcessorNumber) {
    ParentGrid->FreeBaryonFieldSlot(FieldNum);
  }

  return SUCCESS;
}
