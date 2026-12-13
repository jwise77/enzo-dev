/***********************************************************************
/
/  GRID CLASS (COPY PARENT DENSITY TO THE EXTRA BOUNDARY REGION OF
/              GRAVITATING MASS FIELD)
/
/  written by: Greg Bryan
/  date:       July, 1995
/  modified1:
/
/  PURPOSE:
/    The GravitatingMassField can have boundary points that will not be
/      set by the grid points on this level.  This routine sets those
/      points using a first-order interpolation from the parent grid.
/
/    Note: this must be the first routine called after clearing field.
/
/  RETURNS: FAIL or SUCCESS
/
************************************************************************/

#ifdef USE_MPI
#include "mpi.h"
#endif /* USE_MPI */

#include <stdio.h>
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

extern "C" void FORTRAN_NAME(prolong)(Real *source, Real *dest, Eint *ndim, Eint *sdim1,
                                      Eint *sdim2, Eint *sdim3, Eint *ddim1, Eint *ddim2,
                                      Eint *ddim3, Eint *start1, Eint *start2, Eint *start3,
                                      Eint *refine1, Eint *refine2, Eint *refine3);

/* InterpolateBoundaryFromParent function */

Eint grid::CopyParentToGravitatingFieldBoundary(grid *ParentGrid) {
  //  return SUCCESS;
  /* If this doesn't concern us, return. */

  if (this->CommunicationMethodShouldExit(ParentGrid))
    return SUCCESS;

  /* This routine is only required for subgrids. */

  if (GravityBoundaryType != SubGridIsolated)
    return SUCCESS;

  /* Declarations. */

  Eint ParentOffset[MAX_DIMENSION], ParentStartIndex[MAX_DIMENSION], ParentTempDim[MAX_DIMENSION],
      Refinement[MAX_DIMENSION], ParentDim[MAX_DIMENSION], SubGridExtra[MAX_DIMENSION], dim;
  [[maybe_unused]] Eint size = 1;

  /* Compute refinement factors. */

  ParentGrid->ComputeRefinementFactors(this, Refinement);

  /* Set unused dims to zero. */

  for (dim = GridRank; dim < MAX_DIMENSION; dim++) {
    ParentOffset[dim] = ParentStartIndex[dim] = SubGridExtra[dim] = 0;
    ParentTempDim[dim] = ParentDim[dim] = 1;
  }

  /* Compute the ParentOffset (in grid units) and ParentStartIndex and
     the region dim (in parent units). */

  for (dim = 0; dim < GridRank; dim++) {
    SubGridExtra[dim] = enzo::nint((GridLeftEdge[dim] - GravitatingMassFieldLeftEdge[dim]) /
                                   GravitatingMassFieldCellSize);
    // SubGridExtra[dim] = nint((CellLeftEdge[dim][0] -
    //  			      GravitatingMassFieldLeftEdge[dim])
    //  			     /GravitatingMassFieldCellSize);
    ParentOffset[dim] = enzo::nint(
        (GravitatingMassFieldLeftEdge[dim] - ParentGrid->GravitatingMassFieldLeftEdge[dim]) /
        GravitatingMassFieldCellSize);
    ParentStartIndex[dim] = ParentOffset[dim] / Refinement[dim] - 1;
    ParentTempDim[dim] =
        (ParentOffset[dim] + GravitatingMassFieldDimension[dim] - 1) / Refinement[dim] -
        ParentStartIndex[dim] + 3;
    ParentDim[dim] = ParentGrid->GravitatingMassFieldDimension[dim];
    size *= GravitatingMassFieldDimension[dim];
    if (ParentStartIndex[dim] < 0 || ParentStartIndex[dim] + ParentTempDim[dim] > ParentDim[dim]) {
      ENZO_VFAIL("ParentStartIndex[{}] = {} ParentTempDim = {}({}).\n", dim, ParentStartIndex[dim],
                 ParentTempDim[dim], ParentDim[dim])
    }
  }

  /* If posting a receive, then record details of call. */

#ifdef USE_MPI
  if (CommunicationDirection == COMMUNICATION_POST_RECEIVE) {
    CommunicationReceiveGridOne[CommunicationReceiveIndex] = this;
    CommunicationReceiveGridTwo[CommunicationReceiveIndex] = ParentGrid;
    CommunicationReceiveCallType[CommunicationReceiveIndex] = 4;
  }
#endif /* USE_MPI */

  /* Copy data from other processor if needed (modify ParentDim and
     ParentStartIndex to reflect the fact that we are only coping part of
     the grid. */

  Real *direct_parent_gmf = NULL;
  if (ProcessorNumber != ParentGrid->ProcessorNumber) {
#ifdef USE_MPI
    if (CommunicationDirection == COMMUNICATION_RECEIVE) {
      direct_parent_gmf = CommunicationReceiveBuffer[CommunicationReceiveIndex];
      CommunicationReceiveBuffer[CommunicationReceiveIndex] = NULL;
    } else
#endif
    {
      ParentGrid->CommunicationSendRegion(ParentGrid, ProcessorNumber, GRAVITATING_MASS_FIELD,
                                          NEW_ONLY, ParentStartIndex, ParentTempDim);
      if (CommunicationDirection == COMMUNICATION_POST_RECEIVE ||
          CommunicationDirection == COMMUNICATION_SEND)
        return SUCCESS;
    }
    for (dim = 0; dim < GridRank; dim++) {
      ParentOffset[dim] -= Refinement[dim] * ParentStartIndex[dim];
      ParentDim[dim] = ParentTempDim[dim];
    }
  }

  /* Return if this is not our concern. */

  if (ProcessorNumber != MyProcessorNumber)
    return SUCCESS;

  Real *ParentGMF =
      (direct_parent_gmf != NULL) ? direct_parent_gmf : ParentGrid->GravitatingMassField;

  /* Interpolate (linear interpolation) */

#define NO_INTERPOLATE_LINEAR

#ifdef INTERPOLATE_LINEAR

  FORTRAN_NAME(prolong)(ParentGMF, GravitatingMassField, &GridRank, ParentDim, ParentDim + 1,
                        ParentDim + 2, GravitatingMassFieldDimension,
                        GravitatingMassFieldDimension + 1, GravitatingMassFieldDimension + 2,
                        ParentOffset, ParentOffset + 1, ParentOffset + 2, Refinement,
                        Refinement + 1, Refinement + 2);

#else /* INTERPOLATE_LINEAR */

  /* Interpolate (nearest neighbour) */

  if (ParentGMF == NULL)
    ENZO_FAIL("NO GMF in PARENT");

  /* Fused nearest-neighbor boundary fill, comoving +1.0 offset, and interior zeroing. */
  const Eint gdim0 = GravitatingMassFieldDimension[0];
  const Eint gdim1 = GravitatingMassFieldDimension[1];
  const Eint gdim2 = GravitatingMassFieldDimension[2];
  const Eint pdim0 = ParentDim[0];
  const Eint pdim1 = ParentDim[1];
  const Eint ex0 = SubGridExtra[0];
  const Eint ex1 = SubGridExtra[1];
  const Eint ex2 = SubGridExtra[2];
  const Eint ex0_hi = gdim0 - ex0;
  const Eint ex1_hi = gdim1 - ex1;
  const Eint ex2_hi = gdim2 - ex2;
  const Real comov_off = ComovingCoordinates ? Real(1.0) : Real(0.0);
  [[maybe_unused]] const int inner_nt = enzo_omp::inner_threads();

#ifdef _OPENMP
#pragma omp parallel for collapse(2) if (inner_nt > 1 && size >= 32768) num_threads(inner_nt) \
    schedule(static)
#endif
  for (Eint k = 0; k < gdim2; k++) {
    for (Eint j = 0; j < gdim1; j++) {
      const Eint kparent = enzo::nint((k + ParentOffset[2]) / Refinement[2]);
      const Eint jparent = enzo::nint((j + ParentOffset[1]) / Refinement[1]);
      const Eint parentindex = (kparent * pdim1 + jparent) * pdim0;
      const Eint gbase = (k * gdim1 + j) * gdim0;
      const bool interior_kj = (k >= ex2 && k < ex2_hi && j >= ex1 && j < ex1_hi);
      if (!interior_kj) {
        for (Eint i = 0; i < gdim0; i++) {
          const Eint iparent = enzo::nint((i + ParentOffset[0]) / Refinement[0]);
          GravitatingMassField[gbase + i] = ParentGMF[parentindex + iparent] + comov_off;
        }
      } else {
        for (Eint i = 0; i < ex0; i++) {
          const Eint iparent = enzo::nint((i + ParentOffset[0]) / Refinement[0]);
          GravitatingMassField[gbase + i] = ParentGMF[parentindex + iparent] + comov_off;
        }
        for (Eint i = ex0; i < ex0_hi; i++) {
          GravitatingMassField[gbase + i] = Real(0.0);
        }
        for (Eint i = ex0_hi; i < gdim0; i++) {
          const Eint iparent = enzo::nint((i + ParentOffset[0]) / Refinement[0]);
          GravitatingMassField[gbase + i] = ParentGMF[parentindex + iparent] + comov_off;
        }
      }
    }
  }

#endif /* INTERPOLATE_LINEAR */

  /* Clean up parent. */

  if (direct_parent_gmf != NULL) {
    delete[] direct_parent_gmf;
  } else if (MyProcessorNumber != ParentGrid->ProcessorNumber) {
    delete[] ParentGrid->GravitatingMassField;
    ParentGrid->GravitatingMassField = NULL;
  }

#ifdef INTERPOLATE_LINEAR
  if (ComovingCoordinates)
    for (Eint i = 0; i < size; i++)
      GravitatingMassField[i] += 1.0;

  for (Eint k = SubGridExtra[2]; k < GravitatingMassFieldDimension[2] - SubGridExtra[2]; k++)
    for (Eint j = SubGridExtra[1]; j < GravitatingMassFieldDimension[1] - SubGridExtra[1]; j++) {
      Eint gravityindex =
          (k * GravitatingMassFieldDimension[1] + j) * GravitatingMassFieldDimension[0] +
          SubGridExtra[0];
      for (Eint i = SubGridExtra[0]; i < GravitatingMassFieldDimension[0] - SubGridExtra[0];
           i++, gravityindex++)
        GravitatingMassField[gravityindex] = 0;
    }
#endif

  return SUCCESS;
}
