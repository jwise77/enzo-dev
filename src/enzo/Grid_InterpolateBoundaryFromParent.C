/***********************************************************************
/
/  GRID CLASS (INTERPOLATE BOUNDARIES FROM PARENT GRID)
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

#ifdef USE_MPI
#include "mpi.h"
#endif /* USE_MPI */

#include <stdio.h>
#include <algorithm>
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
#include "communication.h"

/* function prototypes */

Eint FindField(Eint f, Eint farray[], Eint n);

extern "C" void FORTRAN_NAME(mhd_interpolate)(
    Real *parentx, Real *parenty, Real *parentz, Eint parentdim[], Eint refine[], Real *childx,
    Real *childy, Real *childz, Eint childdim[], Eint childstart[], Eint refinedim[], Real *otherbx,
    Real *otherby, Real *otherbz, Eint otherdim[], Eint otherstart[], Real *DyBx, Real *DzBx,
    Real *DyzBx, Real *DxBy, Real *DzBy, Real *DxzBy, Real *DxBz, Real *DyBz, Real *DxyBz,
    Eint *DBxFlag, Eint *DByFlag, Eint *DBzFlag, FLOAT *cellsizex, FLOAT *cellsizey,
    FLOAT *cellsizez, Eint *face, Eint *step, Eint *counter);

extern "C" void FORTRAN_NAME(interpolate)(Eint *rank, Real *pfield, Eint pdim[], Eint pis[],
                                          Eint pie[], Eint r[], Real *field, Eint dim[], Eint is[],
                                          Real *work, interpolation_type *imethod, Eint *posflag,
                                          Eint *ierror);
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
Eint MakeFieldConservative(field_type field);
Eint grid::InterpolateBoundaryFromParent(grid *ParentGrid) {
  /* Return if this doesn't involve us. */

  if (this->CommunicationMethodShouldExit(ParentGrid))
    return SUCCESS;

  /* declarations */

  Eint StartIndex[MAX_DIMENSION], EndIndex[MAX_DIMENSION];
  Eint ParentStartIndex[MAX_DIMENSION], ParentTempEndIndex[MAX_DIMENSION];
  Eint Refinement[MAX_DIMENSION], Offset[MAX_DIMENSION];
  Eint ZeroVector[MAX_DIMENSION], ParentTempStartIndex[MAX_DIMENSION];
  Eint ParentTempDim[MAX_DIMENSION], TempDim[MAX_DIMENSION];
  Eint ParentDim[MAX_DIMENSION];
  Eint ParentTempSize, WorkSize, TempSize, One = 1, Zero = 0;
  Eint i, j, k, dim, field, fieldindex, tempindex, interp_error;
  Real *TemporaryField, *TemporaryDensityField, *Work, *ParentTemp[MAX_NUMBER_OF_BARYON_FIELDS];

  if (NumberOfBaryonFields > 0) {
    interp_error = FALSE;

    /* Compute refinement factors and set zero. */

    ParentGrid->ComputeRefinementFactors(this, Refinement);
    for (dim = 0; dim < MAX_DIMENSION; dim++)
      ZeroVector[dim] = 0;

    /* Find density field */

    Eint densfield = -1;

    if (AccelerationHack != TRUE) {  //this code is also used to set the acceleration field.
      if ((densfield = FindField(Density, FieldType, NumberOfBaryonFields)) < 0) {
        ENZO_FAIL("No density field!\n");
      }
    }

    /* Set up array of flags if we are using SecondOrderB interpolation
       method.  These flags indicate if the quantity must always by > 0.
       For Zeus interpolation, they are overloaded as cell vs. face flags. */

    // Which interpolation method for AccelerationHack?

    Eint SecondOrderBFlag[MAX_NUMBER_OF_BARYON_FIELDS];

    for (Eint i = 0; i < MAX_NUMBER_OF_BARYON_FIELDS; i++) {
      SecondOrderBFlag[i] = 0;
    }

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
        if ((FieldType[field] >= Velocity1 && FieldType[field] <= Velocity3) ||
            (FieldType[field] >= Acceleration0 && FieldType[field] <= Acceleration2)) {
          SecondOrderBFlag[field] = FieldType[field] - Velocity1 + 1;
        } else {
          SecondOrderBFlag[field] = 0;
        }
      }
    }

    /* Compute coefficient factors for linear interpolation in time.
       Note: interp = coef1*Old + coef2*New. */

    Real coef1 = 0, coef2 = 1;
    if (Time != ParentGrid->Time) {
      if (ParentGrid->Time <= ParentGrid->OldTime) {
        ENZO_FAIL("ParentGrid fields are at the same time or worse.\n");
      }
      coef1 = enzo::max((ParentGrid->Time - Time) / (ParentGrid->Time - ParentGrid->OldTime), 0.0);
      coef2 = (1.0 - coef1);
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

    ParentTempSize = 1;
    TempSize = 1;
    WorkSize = 1;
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
            "ParentTempDim = {}ParentGrid->GridDimension = {}\n",
            dim, ParentStartIndex[dim], ParentTempDim[dim], ParentGrid->GridDimension[dim])
      }

      /* Compute the dimensions of the current grid temporary field. */

      TempDim[dim] = EndIndex[dim] - StartIndex[dim] + 1;

      /* Compute size of current grid (in floats) for the temp fields. */

      ParentTempSize *= ParentTempDim[dim];
      TempSize *= TempDim[dim];
      WorkSize *= (TempDim[dim] / Refinement[dim] + 1);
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

    /* If posting a receive, then record details of call. */

#ifdef USE_MPI
    if (CommunicationDirection == COMMUNICATION_POST_RECEIVE) {
      CommunicationReceiveGridOne[CommunicationReceiveIndex] = this;
      CommunicationReceiveGridTwo[CommunicationReceiveIndex] = ParentGrid;
      CommunicationReceiveCallType[CommunicationReceiveIndex] = 1;
    }
#endif /* USE_MPI */

    /* Copy data from other processor if needed (modify ParentDim and
       ParentStartIndex to reflect the fact that we are only coping part of
       the grid. */

    Real *direct_recv_buf = NULL;
    if (ProcessorNumber != ParentGrid->ProcessorNumber) {
      Eint NewOrOld = (Time == ParentGrid->Time) ? NEW_ONLY : NEW_AND_OLD;
#ifdef USE_MPI
      if (!UseMHDCT && CommunicationDirection == COMMUNICATION_RECEIVE) {
        direct_recv_buf = CommunicationReceiveBuffer[CommunicationReceiveIndex];
        CommunicationReceiveBuffer[CommunicationReceiveIndex] = NULL;
      } else
#endif
      {
        ParentGrid->CommunicationSendRegion(ParentGrid, ProcessorNumber, ALL_FIELDS, NewOrOld,
                                            ParentStartIndex, ParentTempDim);
        if (CommunicationDirection == COMMUNICATION_POST_RECEIVE ||
            CommunicationDirection == COMMUNICATION_SEND)
          return SUCCESS;
      }
      for (dim = 0; dim < GridRank; dim++) {
        ParentDim[dim] = ParentTempDim[dim];
        ParentStartIndex[dim] = 0;
      }
    }

    /* Return if this is not our concern. */

    if (ProcessorNumber != MyProcessorNumber)
      return SUCCESS;

    /* Reusable thread-local scratch space (eliminating tens of thousands of
       per-call heap allocations and zero-fill memsets). */

    thread_local std::vector<Real> ibfp_temp_field;
    thread_local std::vector<Real> ibfp_temp_dens;
    thread_local std::vector<Real> ibfp_work;
    thread_local std::vector<Real> ibfp_parent_temp;
    const std::size_t u_temp = static_cast<std::size_t>(TempSize);
    const std::size_t u_work = static_cast<std::size_t>(WorkSize);
    const std::size_t u_ptemp = static_cast<std::size_t>(ParentTempSize);
    const std::size_t u_all_ptemp = u_ptemp * static_cast<std::size_t>(NumberOfBaryonFields);
    if (ibfp_temp_field.size() < u_temp)
      ibfp_temp_field.resize(u_temp);
    if (ibfp_temp_dens.size() < u_temp)
      ibfp_temp_dens.resize(u_temp);
    if (ibfp_work.size() < u_work)
      ibfp_work.resize(u_work);
    if (ibfp_parent_temp.size() < u_all_ptemp)
      ibfp_parent_temp.resize(u_all_ptemp);
    TemporaryField = ibfp_temp_field.data();
    TemporaryDensityField = ibfp_temp_dens.data();
    Work = ibfp_work.data();
    for (field = 0; field < NumberOfBaryonFields; field++)
      ParentTemp[field] = ibfp_parent_temp.data() + static_cast<std::size_t>(field) * u_ptemp;

    /* Copy just the required section from the parent fields to the temp
       space, doing the linear interpolation in time as we do it. */

    const int inner_nt = enzo_omp::inner_threads();
    const bool parallel_fields = (inner_nt > 1 && NumberOfBaryonFields > 1 && TempSize >= 32768);
    Eint failed_field = -1;
    interpolation_type DensInterpolationMethod = InterpolationMethod;
    if (HydroMethod == Zeus_Hydro && AccelerationHack != TRUE)
      DensInterpolationMethod = (SecondOrderBFlag[densfield] == 0) ? SecondOrderA : SecondOrderC;

#ifdef _OPENMP
#pragma omp parallel if (parallel_fields) num_threads(inner_nt)
#endif
    {
      /* Step 1: combine3d for every field in parallel. */
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
      for (Eint f = 0; f < NumberOfBaryonFields; f++) {
        Eint VelocityShiftFlag = 0;
        Real *ParentNew = (direct_recv_buf != NULL) ? &direct_recv_buf[f * ParentTempSize]
                                                    : ParentGrid->BaryonField[f];
        Real *ParentOld =
            (direct_recv_buf != NULL)
                ? ((Time == ParentGrid->Time)
                       ? ParentNew
                       : &direct_recv_buf[(NumberOfBaryonFields + f) * ParentTempSize])
                : ((Time == ParentGrid->Time) ? ParentGrid->BaryonField[f]
                                              : ParentGrid->OldBaryonField[f]);

        if (ParentOld != NULL && ParentNew != NULL) {
          FORTRAN_NAME(combine3d)(ParentOld, &coef1, ParentNew, &coef2, ParentTemp[f], ParentDim,
                                  ParentDim + 1, ParentDim + 2, ParentTempDim, ParentTempDim + 1,
                                  ParentTempDim + 2, &Zero, &Zero, &Zero, ParentStartIndex,
                                  ParentStartIndex + 1, ParentStartIndex + 2, &VelocityShiftFlag,
                                  Refinement);
        } else {
          std::fill_n(ParentTemp[f], u_ptemp, Real(0));
        }
      }

      /* Step 2: multiply non-density ParentTemp fields by ParentTemp[densfield] in parallel. */
      if (ConservativeInterpolation) {
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
        for (Eint f = 0; f < NumberOfBaryonFields; f++) {
          if (MakeFieldConservative(FieldType[f])) {
            FORTRAN_NAME(mult3d)(ParentTemp[densfield], ParentTemp[f], &ParentTempSize, &One, &One,
                                 &ParentTempSize, &One, &One, &Zero, &Zero, &Zero, &Zero, &Zero,
                                 &Zero);
          }
        }
      }

      /* Step 3: interpolate density field on one thread (must precede div3d on other fields). */
      if (AccelerationHack != TRUE) {
#ifdef _OPENMP
#pragma omp single
#endif
        {
          FORTRAN_NAME(interpolate)(
              &GridRank, ParentTemp[densfield], ParentTempDim, ParentTempStartIndex,
              ParentTempEndIndex, Refinement, TemporaryDensityField, TempDim, ZeroVector, Work,
              &DensInterpolationMethod, &SecondOrderBFlag[densfield], &interp_error);
        }
      }

      if (!interp_error) {
        thread_local std::vector<Real> loc_temp_vec;
        thread_local std::vector<Real> loc_work_vec;
        Real *LocalTempField = TemporaryField;
        Real *LocalWork = Work;
        if (parallel_fields) {
          if (loc_temp_vec.size() < u_temp)
            loc_temp_vec.resize(u_temp);
          if (loc_work_vec.size() < u_work)
            loc_work_vec.resize(u_work);
          LocalTempField = loc_temp_vec.data();
          LocalWork = loc_work_vec.data();
        }

#ifdef _OPENMP
#pragma omp for schedule(dynamic, 1)
#endif
        for (Eint f = 0; f < NumberOfBaryonFields; f++) {
          interpolation_type LocalInterpMethod = InterpolationMethod;
          if (HydroMethod == Zeus_Hydro)
            LocalInterpMethod = (SecondOrderBFlag[f] == 0) ? SecondOrderA : SecondOrderC;
          if (FieldTypeNoInterpolate(FieldType[f]) == TRUE) {
            LocalInterpMethod = FirstOrderA;
            if (FieldType[f] == RaySegments)
              continue;
          }

          Eint local_err = FALSE;
          if (FieldType[f] == DebugField) {
            std::fill_n(LocalTempField, u_temp, Real(0));
          } else if (FieldType[f] != Density) {
            FORTRAN_NAME(interpolate)(&GridRank, ParentTemp[f], ParentTempDim, ParentTempStartIndex,
                                      ParentTempEndIndex, Refinement, LocalTempField, TempDim,
                                      ZeroVector, LocalWork, &LocalInterpMethod,
                                      &SecondOrderBFlag[f], &local_err);
            if (local_err) {
#ifdef _OPENMP
#pragma omp critical(interp_boundary_err)
#endif
              {
                if (failed_field < 0 || f < failed_field)
                  failed_field = f;
              }
              continue;
            }
          }

          if (ConservativeInterpolation)
            if (MakeFieldConservative(FieldType[f]))
              FORTRAN_NAME(div3d)(TemporaryDensityField, LocalTempField, &TempSize, &One, &One,
                                  &TempSize, &One, &One, &Zero, &Zero, &Zero, &Zero, &Zero, &Zero,
                                  &Zero, &Zero, &Zero, &TempSize, &Zero, &Zero);

          Real *LocalFieldPtr = (FieldType[f] == Density) ? TemporaryDensityField : LocalTempField;

          /* Copy needed portion of temp field to current grid. */

          /* a) j/k slices. */

          for (Eint kk = 0; kk < GridDimension[2]; kk++)
            for (Eint jj = 0; jj < GridDimension[1]; jj++) {
              Eint tidx =
                  ((kk + Offset[2]) * TempDim[1] + (jj + Offset[1])) * TempDim[0] + (0 + Offset[0]);
              Eint fidx = (kk * GridDimension[1] + jj) * GridDimension[0];
              for (Eint ii = 0; ii < GridStartIndex[0]; ii++)
                BaryonField[f][fidx + ii] = LocalFieldPtr[tidx + ii];
              for (Eint ii = GridEndIndex[0] + 1; ii < GridDimension[0]; ii++)
                BaryonField[f][fidx + ii] = LocalFieldPtr[tidx + ii];
            }

          /* b) k/i slices. */

          for (Eint jj = 0; jj < GridStartIndex[1]; jj++)
            for (Eint kk = 0; kk < GridDimension[2]; kk++) {
              Eint tidx =
                  ((kk + Offset[2]) * TempDim[1] + (jj + Offset[1])) * TempDim[0] + (0 + Offset[0]);
              Eint fidx = (kk * GridDimension[1] + jj) * GridDimension[0];
              for (Eint ii = 0; ii < GridDimension[0]; ii++, fidx++, tidx++)
                BaryonField[f][fidx] = LocalFieldPtr[tidx];
            }
          for (Eint jj = GridEndIndex[1] + 1; jj < GridDimension[1]; jj++)
            for (Eint kk = 0; kk < GridDimension[2]; kk++) {
              Eint tidx =
                  ((kk + Offset[2]) * TempDim[1] + (jj + Offset[1])) * TempDim[0] + (0 + Offset[0]);
              Eint fidx = (kk * GridDimension[1] + jj) * GridDimension[0];
              for (Eint ii = 0; ii < GridDimension[0]; ii++, fidx++, tidx++)
                BaryonField[f][fidx] = LocalFieldPtr[tidx];
            }

          /* c) i/j slices. */

          for (Eint kk = 0; kk < GridStartIndex[2]; kk++)
            for (Eint jj = 0; jj < GridDimension[1]; jj++) {
              Eint tidx =
                  ((kk + Offset[2]) * TempDim[1] + (jj + Offset[1])) * TempDim[0] + (0 + Offset[0]);
              Eint fidx = (kk * GridDimension[1] + jj) * GridDimension[0];
              for (Eint ii = 0; ii < GridDimension[0]; ii++, fidx++, tidx++)
                BaryonField[f][fidx] = LocalFieldPtr[tidx];
            }
          for (Eint kk = GridEndIndex[2] + 1; kk < GridDimension[2]; kk++)
            for (Eint jj = 0; jj < GridDimension[1]; jj++) {
              Eint tidx =
                  ((kk + Offset[2]) * TempDim[1] + (jj + Offset[1])) * TempDim[0] + (0 + Offset[0]);
              Eint fidx = (kk * GridDimension[1] + jj) * GridDimension[0];
              for (Eint ii = 0; ii < GridDimension[0]; ii++, fidx++, tidx++)
                BaryonField[f][fidx] = LocalFieldPtr[tidx];
            }
        }  // end loop over fields
      }
    }
    delete[] direct_recv_buf;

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
      ENZO_FAIL("");
    }

    if (failed_field >= 0) {
      enzo::print(
          "P{}: Error interpolating field {} ({}).\nParentGrid ID = {}\n\t LeftEdge  = {:f} "
          "{:f} {:f}\n\t RightEdge = {:f} {:f} {:f}\nThisGrid ID = {}\n\t LeftEdge  = {:f} "
          "{:f} {:f}\n\t RightEdge = {:f} {:f} {:f}\n",
          MyProcessorNumber, failed_field, DataLabel[failed_field], ParentGrid->ID,
          ParentGrid->GridLeftEdge[0], ParentGrid->GridLeftEdge[1], ParentGrid->GridLeftEdge[2],
          ParentGrid->GridRightEdge[0], ParentGrid->GridRightEdge[1], ParentGrid->GridRightEdge[2],
          this->ID, this->GridLeftEdge[0], this->GridLeftEdge[1], this->GridLeftEdge[2],
          this->GridRightEdge[0], this->GridRightEdge[1], this->GridRightEdge[2]);
      ENZO_FAIL("");
    }

    /* If using the dual energy formalism, then modify the total energy field
       to maintain consistency between the total and internal energy fields.
       This is necessary because the interpolation introduces small
       descrepancies between the two fields which are normally kept in sync. */

#ifdef SAB
    if (AccelerationHack != TRUE)
#endif
      if (DualEnergyFormalism)
        if (this->RestoreEnergyConsistency(ONLY_BOUNDARY) == FAIL) {
          ENZO_FAIL("Error in grid->RestoreEnergyConsisitency.\n");
        }

    if (UseMHDCT == TRUE) {
      Real *MHDChildTemp[3], *dummy = new Real;
      ;

      Eint MHDParentTempDims[3][3], MHDChildTempDims[3][3], MHDParentDims[3][3];

      Eint MHDParentTempSize[3] = {1, 1, 1}, MHDChildTempSize[3] = {1, 1, 1};

      *dummy = 1;

      //These get saved for the call to CID
      ParentDx = ParentGrid->CellWidth[0][0];
      ParentDy = ParentGrid->CellWidth[1][0];
      ParentDz = ParentGrid->CellWidth[2][0];

      //
      // the field loop
      //

      for (field = 0; field < 3; field++) {
        for (dim = 0; dim < 3; dim++) {
          //Also saved for CID
          MHDParentTempPermanent[dim] = ParentTempDim[dim];
          MHDRefinementFactors[dim] = Refinement[dim];

          //Dimension of parent.  If it's off processor, it's only the dimension of the relevant
          //region.
          MHDParentDims[field][dim] = ParentDim[dim] + MHDAdd[field][dim];

          //Dimension of relevant region.
          MHDParentTempDims[field][dim] = ParentTempDim[dim] + MHDAdd[field][dim];

          MHDChildTempDims[field][dim] = TempDim[dim] + MHDAdd[field][dim];
          MHDParentTempSize[field] *= MHDParentTempDims[field][dim];
          MHDChildTempSize[field] *= MHDChildTempDims[field][dim];
        }

        if (MHDParentTemp[field] != NULL)
          delete MHDParentTemp[field];

        MHDParentTemp[field] = new Real[MHDParentTempSize[field]];
        MHDChildTemp[field] = new Real[MHDChildTempSize[field]];

        for (i = 0; i < MHDParentTempSize[field]; i++)
          MHDParentTemp[field][i] = -10000000.0;

        Real *ParentOld = ParentGrid->OldMagneticField[field];

        if (Time == ParentGrid->Time)
          ParentOld = ParentGrid->MagneticField[field];

        //Linear combination in time of the parent grid.

        FORTRAN_NAME(combine3d)(ParentOld, &coef1, ParentGrid->MagneticField[field], &coef2,
                                MHDParentTemp[field], MHDParentDims[field],
                                MHDParentDims[field] + 1, MHDParentDims[field] + 2,
                                MHDParentTempDims[field], MHDParentTempDims[field] + 1,
                                MHDParentTempDims[field] + 2, &Zero, &Zero, &Zero, ParentStartIndex,
                                ParentStartIndex + 1, ParentStartIndex + 2, &Zero, &Zero);

        if (ParentGrid->ProcessorNumber != ProcessorNumber && 0 == 1)
          enzo::print(stderr, "Parent StartIndex {} {} {} \n", ParentStartIndex[0],
                      ParentStartIndex[1], ParentStartIndex[2]);

        if (ParentGrid->ProcessorNumber != ProcessorNumber && 1 == 0)
          for (k = 0; k < MHDParentTempDims[field][2]; k++)
            for (j = 0; j < MHDParentTempDims[field][1]; j++)
              for (i = 0; i < MHDParentTempDims[field][0]; i++) {
                Eint index =
                    i + MHDParentTempDims[field][0] * (j + MHDParentTempDims[field][1] * k);
                enzo::print(stderr, "MHD: ({},{},{},{}) {:f}*{:f} + {:f}*{:f} = {:f}\n", field, i,
                            j, k, coef1, ParentOld[index], coef2,
                            ParentGrid->MagneticField[field][index], MHDParentTemp[field][index]);
              }  //i,j,k

      }  //  for( field=0;field<3;field++ )

      MHD_ProlongAllocate(TempDim);
      Eint Step = 1;
      Eint mhd_interpolate_face = 0;

      //FILL
      FORTRAN_NAME(mhd_interpolate)(
          MHDParentTemp[0], MHDParentTemp[1], MHDParentTemp[2], ParentTempDim, Refinement,
          MHDChildTemp[0], MHDChildTemp[1], MHDChildTemp[2], TempDim, ZeroVector, TempDim, dummy,
          dummy, dummy, ZeroVector, ZeroVector, DyBx, DzBx, DyzBx, DxBy, DzBy, DxzBy, DxBz, DyBz,
          DxyBz, DBxFlag, DByFlag, DBzFlag, ParentGrid->CellWidth[0], ParentGrid->CellWidth[1],
          ParentGrid->CellWidth[2], &mhd_interpolate_face, &Step, &Step);

      Step = 2;

      FORTRAN_NAME(mhd_interpolate)(
          MHDParentTemp[0], MHDParentTemp[1], MHDParentTemp[2], ParentTempDim, Refinement,
          MHDChildTemp[0], MHDChildTemp[1], MHDChildTemp[2], TempDim, ZeroVector, TempDim, dummy,
          dummy, dummy, ZeroVector, ZeroVector, DyBx, DzBx, DyzBx, DxBy, DzBy, DxzBy, DxBz, DyBz,
          DxyBz, DBxFlag, DByFlag, DBzFlag, ParentGrid->CellWidth[0], ParentGrid->CellWidth[1],
          ParentGrid->CellWidth[2], &mhd_interpolate_face, &Step, &Step);

      for (field = 0; field < 3; field++) {
        for (k = 0; k < MHDChildTempDims[field][2]; k++)
          for (j = 0; j < MHDChildTempDims[field][1]; j++)
            for (i = 0; i < MHDChildTempDims[field][0]; i++) {
              tempindex = ((i) + (j)*MHDChildTempDims[field][0] +
                           (k)*MHDChildTempDims[field][0] * MHDChildTempDims[field][1]);

              //      if(  MHDChildTemp[field][tempindex] !=  MHDChildTemp[field][tempindex] ){
              //
              //	fprintf(stderr,"Error: Bad Child Temp. %" ISYM" (%" ISYM",%" ISYM",%" ISYM")\n",
              //		field,i,j,k);
              //      }

            }  //i,j,k

      }  //  for( field=0;field<3;field++ )

      for (field = 0; field < 3; field++) {
        // i faces
        for (k = 0; k < MagneticDims[field][2]; k++)
          for (j = 0; j < MagneticDims[field][1]; j++) {
            tempindex = ((0 + Offset[0]) + (j + Offset[1]) * MHDChildTempDims[field][0] +
                         (k + Offset[2]) * MHDChildTempDims[field][0] * MHDChildTempDims[field][1]);
            fieldindex = (k * MagneticDims[field][1] + j) * MagneticDims[field][0];
            for (i = 0; i < MHDStartIndex[field][0]; i++) {
              MagneticField[field][fieldindex + i] = MHDChildTemp[field][tempindex + i];

              if (fieldindex >= MagneticSize[field] || tempindex >= MHDChildTempSize[field]) {
                ENZO_FAIL("InterpolateBoundaryFromParent Bounds Check.\n");
              }
            }
            for (i = MHDEndIndex[field][0] + 1; i < MagneticDims[field][0]; i++) {
              MagneticField[field][fieldindex + i] = MHDChildTemp[field][tempindex + i];

              if (fieldindex >= MagneticSize[field] || tempindex >= MHDChildTempSize[field]) {
                ENZO_FAIL("InterpolateBoundaryFromParent Bounds Check.\n");
              }
            }

          }  //i faces

        // Left j face

        for (k = 0; k < MagneticDims[field][2]; k++)
          for (j = 0; j < MHDStartIndex[field][1]; j++)
            for (i = 0; i < MagneticDims[field][0]; i++) {
              tempindex =
                  ((i + Offset[0]) + (j + Offset[1]) * MHDChildTempDims[field][0] +
                   (k + Offset[2]) * MHDChildTempDims[field][0] * MHDChildTempDims[field][1]);
              fieldindex = (k * MagneticDims[field][1] + j) * MagneticDims[field][0] + i;
              MagneticField[field][fieldindex] = MHDChildTemp[field][tempindex];

              if (fieldindex >= MagneticSize[field] || tempindex >= MHDChildTempSize[field]) {
                ENZO_FAIL("InterpolateBoundaryFromParent Bounds Check.\n");
              }

            }  //left j face (i loop)

        // Right j face
        for (k = 0; k < MagneticDims[field][2]; k++)
          for (j = MHDEndIndex[field][1] + 1; j < MagneticDims[field][1]; j++)
            for (i = 0; i < MagneticDims[field][0]; i++) {
              tempindex =
                  ((i + Offset[0]) + (j + Offset[1]) * MHDChildTempDims[field][0] +
                   (k + Offset[2]) * MHDChildTempDims[field][0] * MHDChildTempDims[field][1]);
              fieldindex = (k * MagneticDims[field][1] + j) * MagneticDims[field][0] + i;
              MagneticField[field][fieldindex] = MHDChildTemp[field][tempindex];

              if (fieldindex >= MagneticSize[field] || tempindex >= MHDChildTempSize[field]) {
                ENZO_FAIL("InterpolateBoundaryFromParent Bounds Check.\n");
              }

            }  //right j face (i loop)

        // Left k face

        for (k = 0; k < MHDStartIndex[field][2]; k++)
          for (j = 0; j < MagneticDims[field][1]; j++)
            for (i = 0; i < MagneticDims[field][0]; i++) {
              tempindex =
                  ((i + Offset[0]) + (j + Offset[1]) * MHDChildTempDims[field][0] +
                   (k + Offset[2]) * MHDChildTempDims[field][0] * MHDChildTempDims[field][1]);
              fieldindex = (k * MagneticDims[field][1] + j) * MagneticDims[field][0] + i;
              MagneticField[field][fieldindex] = MHDChildTemp[field][tempindex];

              if (fieldindex >= MagneticSize[field] || tempindex >= MHDChildTempSize[field]) {
                ENZO_FAIL("InterpolateBoundaryFromParent Bounds Check.\n");
              }

            }  // left k face ( i loop)

        // right k face

        for (k = MHDEndIndex[field][2] + 1; k < MagneticDims[field][2]; k++)
          for (j = 0; j < MagneticDims[field][1]; j++)
            for (i = 0; i < MagneticDims[field][0]; i++) {
              tempindex =
                  ((i + Offset[0]) + (j + Offset[1]) * MHDChildTempDims[field][0] +
                   (k + Offset[2]) * MHDChildTempDims[field][0] * MHDChildTempDims[field][1]);
              fieldindex = (k * MagneticDims[field][1] + j) * MagneticDims[field][0] + i;

              MagneticField[field][fieldindex] = MHDChildTemp[field][tempindex];
              if (fieldindex >= MagneticSize[field] || tempindex >= MHDChildTempSize[field]) {
                ENZO_FAIL("InterpolateBoundaryFromParent Bounds Check.\n");
              }
            }  // right k face ( i loop)
      }  //field

      for (field = 0; field < 3; field++) {
        delete MHDParentTemp[field];
        MHDParentTemp[field] = NULL;
        delete MHDChildTemp[field];

        if (ParentGrid->ProcessorNumber != MyProcessorNumber) {
          if (ParentGrid->MagneticField[field] != NULL) {
            delete ParentGrid->MagneticField[field];
            ParentGrid->MagneticField[field] = NULL;
          }
          if (ParentGrid->OldMagneticField[field] != NULL) {
            delete ParentGrid->OldMagneticField[field];
            ParentGrid->OldMagneticField[field] = NULL;
          }
          if (ParentGrid->ElectricField[field] != NULL) {
            delete ParentGrid->ElectricField[field];
            ParentGrid->ElectricField[field] = NULL;
          }
        }  //ParentProc
      }  //field
      this->MHD_ProlongFree();
    }  //UseMHDCT
  }  // end: if (NumberOfBaryonFields > 0)

#ifdef TRANSFER
  if (ParentGrid->ReturnRTFieldsDirty() || ParentGrid->RadiationPresent() ||
      MyProcessorNumber != ParentGrid->ProcessorNumber)
    this->MarkRTFieldsDirty();
  if (ParentGrid->ReturnKdissH2IDirty() || MyProcessorNumber != ParentGrid->ProcessorNumber)
    this->MarkKdissH2IDirty();
#endif

  this->DebugCheck("InterpolateBoundaryFromParent (after)");

  /* Clean up if we have transfered data into ParentGrid. */

  if (MyProcessorNumber != ParentGrid->ProcessorNumber &&
      !(CommunicationDirection == COMMUNICATION_RECEIVE && !UseMHDCT))
    ParentGrid->DeleteAllFields();

  return SUCCESS;
}
