/***********************************************************************
/
/  GRID CLASS (INTERPOLATE FIELD VALUES FROM PARENT GRID)
/
/  written by: Greg Bryan
/  date:       November, 1994
/  modified1:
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

Eint FindField(Eint f, Eint farray[], Eint n);
extern "C" void FORTRAN_NAME(interpolate)(Eint *rank, Real *pfield, Eint pdim[], Eint pis[],
                                          Eint pie[], Eint r[], Real *field, Eint dim[], Eint is[],
                                          Real *work, interpolation_type *imethod, Eint *posflag,
                                          Eint *ierror);

extern "C" void FORTRAN_NAME(mhd_interpolate)(
    Real *parentx, Real *parenty, Real *parentz, Eint parentdim[], Eint refine[], Real *childx,
    Real *childy, Real *childz, Eint childdim[], Eint childstart[], Eint refinedim[], Real *otherbx,
    Real *otherby, Real *otherbz, Eint otherdim[], Eint otherstart[], Real *DyBx, Real *DzBx,
    Real *DyzBx, Real *DxBy, Real *DzBy, Real *DxzBy, Real *DxBz, Real *DyBz, Real *DxyBz,
    Eint *DBxFlag, Eint *DByFlag, Eint *DBzFlag, FLOAT *cellsizex, FLOAT *cellsizey,
    FLOAT *cellsizez, Eint *face, Eint *step, Eint *counter);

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

Eint MakeFieldConservative(field_type field);

/* InterpolateBoundaryFromParent function */

Eint grid::InterpolateFieldValues(grid *ParentGrid, LevelHierarchyEntry *OldFineLevel,
                                  TopGridData *MetaData) {
  /* set grid time to the parent grid time */

  Time = ParentGrid->Time;

  /* Return if this doesn't involve us. */

  if (ProcessorNumber != MyProcessorNumber && ParentGrid->ProcessorNumber != MyProcessorNumber)
    return SUCCESS;

  /* declarations */

  Eint StartIndex[MAX_DIMENSION], EndIndex[MAX_DIMENSION];
  Eint ParentStartIndex[MAX_DIMENSION], ParentTempEndIndex[MAX_DIMENSION];
  Eint Refinement[MAX_DIMENSION], Offset[MAX_DIMENSION];
  Eint ZeroVector[MAX_DIMENSION], ParentTempStartIndex[MAX_DIMENSION];
  Eint ParentTempDim[MAX_DIMENSION], TempDim[MAX_DIMENSION];
  Eint ParentDim[MAX_DIMENSION];
  Eint ParentTempSize, WorkSize, TempSize, GridSize, One = 1, Zero = 0;
  Eint dim, field, interp_error;
  Real *TemporaryField, *TemporaryDensityField, *Work, *ParentTemp[MAX_NUMBER_OF_BARYON_FIELDS],
      *FieldPointer;
  interpolation_type FieldInterpolationMethod;

  if (NumberOfBaryonFields > 0) {
    interp_error = FALSE;

    /* Compute refinement factors and set zero. */

    ParentGrid->ComputeRefinementFactors(this, Refinement);
    for (dim = 0; dim < MAX_DIMENSION; dim++)
      ZeroVector[dim] = 0;

    /* Find density field */

    Eint densfield;
    if ((densfield = FindField(Density, FieldType, NumberOfBaryonFields)) < 0) {
      ENZO_FAIL("No density field!");
    }

    /* Set up array of flags if we are using SecondOrderB interpolation
       method.  These flags indicate if the quantity must always by > 0.
       For Zeus interpolation, they are overloaded as cell vs. face flags. */

    Eint SecondOrderBFlag[MAX_NUMBER_OF_BARYON_FIELDS];
    if (InterpolationMethod == SecondOrderB)
      for (field = 0; field < NumberOfBaryonFields; field++) {
        if (FieldType[field] == TotalEnergy || FieldType[field] == Pressure ||
            FieldType[field] == InternalEnergy)
          SecondOrderBFlag[field] = 2;  // enforce monotonicity
        else
          SecondOrderBFlag[field] = 2;  // enforce only positivity
        if (FieldType[field] >= Velocity1 && FieldType[field] <= Velocity3)
          SecondOrderBFlag[field] = 2;  //  no positivity for velocity
      }
    if (HydroMethod == Zeus_Hydro) {
      for (field = 0; field < NumberOfBaryonFields; field++) {
        if (FieldType[field] >= Velocity1 && FieldType[field] <= Velocity3) {
          SecondOrderBFlag[field] = FieldType[field] - Velocity1 + 1;
        } else {
          SecondOrderBFlag[field] = 0;
        }
      }
    }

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
            "Parent grid not big enough for interpolation!  ParentStartIndex[{}] = {}  "
            "ParentTempDim = {}\nGridDimension[{}] = {}",
            dim, ParentStartIndex[dim], ParentTempDim[dim], dim, ParentGrid->GridDimension[dim])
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
      ParentGrid->CommunicationSendRegion(ParentGrid, ProcessorNumber, ALL_FIELDS, NEW_ONLY,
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
    TemporaryDensityField = new Real[TempSize];
    Work = new Real[WorkSize];
    for (field = 0; field < NumberOfBaryonFields; field++)
      ParentTemp[field] = new Real[ParentTempSize];

    /* Copy just the required section from the parent fields to the temp
       space. */

    //    if (HydroMethod != Zeus_Hydro)
    for (field = 0; field < NumberOfBaryonFields; field++)
      FORTRAN_NAME(copy3d)(ParentGrid->BaryonField[field], ParentTemp[field], ParentDim,
                           ParentDim + 1, ParentDim + 2, ParentTempDim, ParentTempDim + 1,
                           ParentTempDim + 2, &Zero, &Zero, &Zero, ParentStartIndex,
                           ParentStartIndex + 1, ParentStartIndex + 2);

    /*
    if (HydroMethod == Zeus_Hydro)
      for (field = 0; field < NumberOfBaryonFields; field++) {
	float FloatOne = 1.0, FloatZero = 0.0;
	int VelocityShiftFlag = 0;
	if (FieldType[field] >= Velocity1 && FieldType[field] <= Velocity3)
	  VelocityShiftFlag = FieldType[field] - Velocity1 + 1;
	FORTRAN_NAME(combine3d)(ParentGrid->BaryonField[field], &FloatOne,
			       ParentGrid->BaryonField[field], &FloatZero,
			       ParentTemp[field],
			       ParentDim, ParentDim+1, ParentDim+2,
			       ParentTempDim, ParentTempDim+1, ParentTempDim+2,
			       &Zero, &Zero, &Zero,
			       ParentStartIndex, ParentStartIndex+1,
			       ParentStartIndex+2,
			       &VelocityShiftFlag, Refinement);
      }
*/
    /* Multiply ParentTemp fields by their own density to get conserved
       quantities. */

    if (ConservativeInterpolation)
      for (field = 0; field < NumberOfBaryonFields; field++) {
        if (MakeFieldConservative(FieldType[field])) {
          FORTRAN_NAME(mult3d)(ParentTemp[densfield], ParentTemp[field], &ParentTempSize, &One,
                               &One, &ParentTempSize, &One, &One, &Zero, &Zero, &Zero, &Zero, &Zero,
                               &Zero);
        }
      }

    /* Do the interpolation for the density field. */

    interpolation_type DensInterpolationMethod = InterpolationMethod;
    if (HydroMethod == Zeus_Hydro)
      DensInterpolationMethod = (SecondOrderBFlag[densfield] == 0) ? SecondOrderA : SecondOrderC;

    //    fprintf(stdout, "grid:: InterpolateBoundaryFromParent[3]\n");

    FORTRAN_NAME(interpolate)(&GridRank, ParentTemp[densfield], ParentTempDim, ParentTempStartIndex,
                              ParentTempEndIndex, Refinement, TemporaryDensityField, TempDim,
                              ZeroVector, Work, &DensInterpolationMethod,
                              &SecondOrderBFlag[densfield], &interp_error);
    if (interp_error) {
      enzo::print(
          "P{}: Error interpolating density.\nParentGrid ID = {}\n\t LeftEdge  = {:f} {:f} "
          "{:f}\n\t RightEdge = {:f} {:f} {:f}\nThisGrid ID = {}\n\t LeftEdge  = {:f} {:f} "
          "{:f}\n\t RightEdge = {:f} {:f} {:f}\n",
          MyProcessorNumber, ParentGrid->ID, ParentGrid->GridLeftEdge[0],
          ParentGrid->GridLeftEdge[1], ParentGrid->GridLeftEdge[2], ParentGrid->GridRightEdge[0],
          ParentGrid->GridRightEdge[1], ParentGrid->GridRightEdge[2], this->ID,
          this->GridLeftEdge[0], this->GridLeftEdge[1], this->GridLeftEdge[2],
          this->GridRightEdge[0], this->GridRightEdge[1], this->GridRightEdge[2]);
      ENZO_FAIL("interpolation error");
    }

    /* Loop over all the fields. */

    for (field = 0; field < NumberOfBaryonFields; field++) {
      /* Interpolating from the ParentTemp field to a Temporary field.  This
       is done for the entire current grid, not just it's boundaries.
       (skip density since we did it already) */

      // Set FieldInterpolationMethod to be FirstOrderA for
      // fields that shouldn't be interpolated.'
      FieldInterpolationMethod = InterpolationMethod;
      if (HydroMethod == Zeus_Hydro) {
        FieldInterpolationMethod = (SecondOrderBFlag[field] == 0) ? SecondOrderA : SecondOrderC;
      }
      if (FieldTypeNoInterpolate(FieldType[field]) == TRUE)
        FieldInterpolationMethod = FirstOrderA;

      //      fprintf(stdout, "grid:: InterpolateBoundaryFromParent[4], field = %" ISYM "\n", field);

      if (FieldType[field] != Density && FieldType[field] != DebugField) {
        //      if (FieldType[field] != Density) {
        FORTRAN_NAME(interpolate)(&GridRank, ParentTemp[field], ParentTempDim, ParentTempStartIndex,
                                  ParentTempEndIndex, Refinement, TemporaryField, TempDim,
                                  ZeroVector, Work, &FieldInterpolationMethod,
                                  &SecondOrderBFlag[field], &interp_error);
        if (interp_error) {
          enzo::print(
              "P{}: Error interpolating field {} ({}).\nParentGrid ID = {}\n\t LeftEdge  = {:f} "
              "{:f} {:f}\n\t RightEdge = {:f} {:f} {:f}\nThisGrid ID = {}\n\t LeftEdge  = {:f} "
              "{:f} {:f}\n\t RightEdge = {:f} {:f} {:f}\n",
              MyProcessorNumber, field, DataLabel[field], ParentGrid->ID,
              ParentGrid->GridLeftEdge[0], ParentGrid->GridLeftEdge[1], ParentGrid->GridLeftEdge[2],
              ParentGrid->GridRightEdge[0], ParentGrid->GridRightEdge[1],
              ParentGrid->GridRightEdge[2], this->ID, this->GridLeftEdge[0], this->GridLeftEdge[1],
              this->GridLeftEdge[2], this->GridRightEdge[0], this->GridRightEdge[1],
              this->GridRightEdge[2]);
          ENZO_FAIL("interpolation error");
        }
      }

      /* Divide by density field to convert from conserved to physical
         variables (skipping density). */

      if (ConservativeInterpolation)
        if (MakeFieldConservative(FieldType[field])) {
          FORTRAN_NAME(div3d)(TemporaryDensityField, TemporaryField, &TempSize, &One, &One,
                              &TempSize, &One, &One, &Zero, &Zero, &Zero, &Zero, &Zero, &Zero,
                              &Zero, &Zero, &Zero, &TempSize, &Zero, &Zero);
        }

      /* Set FieldPointer to either the correct field (density or the one we
	 just interpolated to). */

      if (FieldType[field] == Density)
        FieldPointer = TemporaryDensityField;
      else
        FieldPointer = TemporaryField;

      /* Copy needed portion of temp field to current grid. */

      if (BaryonField[field] == NULL)
        BaryonField[field] = new Real[GridSize];
      if (BaryonField[field] == NULL) {
        ENZO_FAIL("malloc error (out of memory?)\n");
      }
      FORTRAN_NAME(copy3d)(FieldPointer, BaryonField[field], TempDim, TempDim + 1, TempDim + 2,
                           GridDimension, GridDimension + 1, GridDimension + 2, &Zero, &Zero, &Zero,
                           Offset, Offset + 1, Offset + 2);

    }  // end loop over fields

    if (UseMHDCT) {
      Eint MHDParentTempDims[3][3], MHDChildTempDims[3][3];

      Real *MHDChildTemp[3], *dummy = new Real;

      Eint MHDParentTempSize[3] = {1, 1, 1}, MHDChildTempSize[3] = {1, 1, 1}, One[3] = {1, 1, 1};
      Eint i;
      Eint DensNum, GENum, TENum, Vel1Num, Vel2Num, Vel3Num;

      *dummy = 1;
      for (field = 0; field < 3; field++) {
        //save these values for use in the prolongation,
        //called from Grid_CopyZonesFromGrid
        MHDParentTempPermanent[field] = ParentTempDim[field];
        MHDRefinementFactors[field] = Refinement[field];
        ParentDx = ParentGrid->CellWidth[0][0];
        ParentDy = ParentGrid->CellWidth[1][0];
        ParentDz = ParentGrid->CellWidth[2][0];

        for (dim = 0; dim < 3; dim++) {
          MHDParentTempDims[field][dim] = ParentTempDim[dim] + MHDAdd[field][dim];
          MHDChildTempDims[field][dim] = TempDim[dim] + MHDAdd[field][dim];
          MHDParentTempSize[field] *= MHDParentTempDims[field][dim];
          MHDChildTempSize[field] *= MHDChildTempDims[field][dim];
        }
        //	fprintf(stderr, "Parent Temp Size %" ISYM " \n ", MHDParentTempSize[field] );

        if (MHDParentTemp[field] != NULL)
          delete MHDParentTemp[field];

        MHDParentTemp[field] = new Real[MHDParentTempSize[field]];
        MHDChildTemp[field] = new Real[MHDChildTempSize[field]];

        if (MagneticField[field] == NULL)
          MagneticField[field] = new Real[MagneticSize[field]];

        for (i = 0; i < MagneticSize[field]; i++)
          MagneticField[field][i] = 1.0;
        for (i = 0; i < MHDParentTempSize[field]; i++)
          MHDParentTemp[field][i] = 1.0;
        for (i = 0; i < MHDChildTempSize[field]; i++)
          MHDChildTemp[field][i] = 1.0;

        FORTRAN_NAME(copy3d)(
            ParentGrid->MagneticField[field], MHDParentTemp[field], ParentGrid->MagneticDims[field],
            ParentGrid->MagneticDims[field] + 1, ParentGrid->MagneticDims[field] + 2,
            MHDParentTempDims[field], MHDParentTempDims[field] + 1, MHDParentTempDims[field] + 2,
            &Zero, &Zero, &Zero, ParentStartIndex, ParentStartIndex + 1, ParentStartIndex + 2);
      }  //field loop

      //Dimensions passed in refer to cell centered quantities.  This is done to
      //minimize variables called.

      //Allocates space for DxyBz, etc, derivatives.  The derivatives are currently not
      //used in this stage, but space should be allocated anyway.  They will be used in
      //the prolongation stuff later.

      MHD_ProlongAllocate(TempDim);
      MHD_DCheck(TempDim, "one");

      //mhd_interpolate used to take derivatives and do the rest of the interpolation
      //at the same time, right here.  I then realized that I needed all derivatives from all
      //old fine grids before the new fine grid is actually filled.
      //So now the code is called twice, with the flag "step" to split this one routine into two.

      //Allocate derivatives on the parent grid.
      Eint Step = 1;
      Eint mhd_interpolate_face = 0;
      FORTRAN_NAME(mhd_interpolate)(
          MHDParentTemp[0], MHDParentTemp[1], MHDParentTemp[2], ParentTempDim, Refinement,
          MHDChildTemp[0], MHDChildTemp[1], MHDChildTemp[2], TempDim, ZeroVector, TempDim, dummy,
          dummy, dummy, One, One, DyBx, DzBx, DyzBx, DxBy, DzBy, DxzBy, DxBz, DyBz, DxyBz, DBxFlag,
          DByFlag, DBzFlag, ParentGrid->CellWidth[0], ParentGrid->CellWidth[1],
          ParentGrid->CellWidth[2], &mhd_interpolate_face, &Step, &Step);

      if (MHD_DCheck(TempDim, "1") == FAIL)
        ENZO_FAIL("Error:  fail at mhd_interpolate, MHD_DCheck");

      //calculate derivatives for the other, old fine grids.
      //This is equivalent to the Prolongation
      //described in Balsara, but here we simply calculate all
      //fine grid derivatives and do a single
      //interpolation.  This avoids any by-hand mucking about with grid
      //ownership of face centered
      //variables, one of the primary concerns of the MHD
      //implementor.

      CommunicationDirection = COMMUNICATION_SEND_RECEIVE;
      if (MHD_CID(OldFineLevel, MetaData, Offset, TempDim, Refinement) == FAIL)
        ENZO_FAIL("Error: MHD_CID failed.");
      if (MHD_DCheck(TempDim, "2") == FAIL)
        ENZO_FAIL("Error: fail at second MHD_DCheck, after MHD_CID");

      CommunicationDirection = COMMUNICATION_SEND_RECEIVE;
      //Now do the actual interpolation with all derivatives found from all old fine grids and
      //the parent grid.

      Step = 2;
      for (field = 0; field < 3; field++)
        for (i = 0; i < MHDParentTempSize[field]; i++) {
          if (MHDParentTemp[field][i] != MHDParentTemp[field][i]) {
            enzo::print(stderr, "MHDParentTemp nan \n");
          }
        }

      for (field = 0; field < 3; field++)
        for (i = 0; i < MHDChildTempSize[field]; i++)
          if (MHDChildTemp[field][i] != MHDChildTemp[field][i])
            enzo::print(stderr, "Error: nan. in MHDCHildTemp\n");

      mhd_interpolate_face = 0;
      FORTRAN_NAME(mhd_interpolate)(
          MHDParentTemp[0], MHDParentTemp[1], MHDParentTemp[2], ParentTempDim, Refinement,
          MHDChildTemp[0], MHDChildTemp[1], MHDChildTemp[2], TempDim, ZeroVector, TempDim, dummy,
          dummy, dummy, One, One, DyBx, DzBx, DyzBx, DxBy, DzBy, DxzBy, DxBz, DyBz, DxyBz, DBxFlag,
          DByFlag, DBzFlag, ParentGrid->CellWidth[0], ParentGrid->CellWidth[1],
          ParentGrid->CellWidth[2], &mhd_interpolate_face, &Step, &Step);

      for (field = 0; field < 3; field++) {
        for (i = 0; i < MHDChildTempSize[field]; i++)
          if (MHDChildTemp[field][i] != MHDChildTemp[field][i])
            enzo::print(stderr, "Nan in MHDChildTemp\n");
      }  //field

      if (MHD_DCheck(TempDim, "I can't believe this thing doesnt work") == FAIL)
        ENZO_FAIL("Failure in MHD_DCheck");

      //free memory allocated for Interpolation Derivatives.
      MHD_ProlongFree();

      for (field = 0; field < 3; field++) {
        FORTRAN_NAME(copy3d)(MHDChildTemp[field], this->MagneticField[field],
                             MHDChildTempDims[field], MHDChildTempDims[field] + 1,
                             MHDChildTempDims[field] + 2, MagneticDims[field],
                             MagneticDims[field] + 1, MagneticDims[field] + 2, &Zero, &Zero, &Zero,
                             Offset, Offset + 1, Offset + 2);

        delete[] MHDParentTemp[field];
        MHDParentTemp[field] = NULL;
        delete[] MHDChildTemp[field];

      }  //field
      if (this->IdentifyPhysicalQuantities(DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum) ==
          FAIL)
        ENZO_FAIL("Error in IdentifyPhysicalQuantities.");

      if (this->CenterMagneticField() == FAIL)
        ENZO_FAIL("error with CenterMagneticField");

    }  // UseMHDCT

    delete[] Work;
    delete[] TemporaryField;
    delete[] TemporaryDensityField;
    for (field = 0; field < NumberOfBaryonFields; field++)
      delete[] ParentTemp[field];

    /* If using the dual energy formalism, then modify the total energy field
       to maintain consistency between the total and internal energy fields.
       This is necessary because the interpolation introduces small
       descrepancies between the two fields which are normally kept in sync. */

    if (DualEnergyFormalism)
      if (this->RestoreEnergyConsistency(ENTIRE_REGION) == FAIL) {
        ENZO_FAIL("Error in grid->RestoreEnergyConsistency.");
      }
    //      if (this->RestoreEnergyConsistency(ONLY_BOUNDARY) == FAIL) {

  }  // end: if (NumberOfBaryonFields > 0)

  this->DebugCheck("InterpolateFieldValues (after)");

  /* Clean up if we have transfered data. */

  if (MyProcessorNumber != ParentGrid->ProcessorNumber)

    ParentGrid->DeleteAllFields();

  return SUCCESS;
}
