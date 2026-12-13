/***********************************************************************
/
/  GRID CLASS (PREPARE FIRST GUESS TO GRAVITATIONAL POTENTIAL)
/
/  written by: Greg Bryan
/  date:       January, 1998
/  modified1:
/
/  PURPOSE:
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
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "communication.h"

#define NO_SPLINE

/* function prototypes */

#ifdef SPLINE

extern "C" void FORTRAN_NAME(int_spline)(Real *source, Real *dest, Eint *ndim, Eint *sdim1,
                                         Eint *sdim2, Eint *sdim3, Eint *ddim1, Eint *ddim2,
                                         Eint *ddim3, Eint *start1, Eint *start2, Eint *start3,
                                         Eint *refine1, Eint *refine2, Eint *refine3, Real *temp1,
                                         Real *temp2);
#else  /* SPLINE */

extern "C" void FORTRAN_NAME(prolong)(Real *source, Real *dest, Eint *ndim, Eint *sdim1,
                                      Eint *sdim2, Eint *sdim3, Eint *ddim1, Eint *ddim2,
                                      Eint *ddim3, Eint *start1, Eint *start2, Eint *start3,
                                      Eint *refine1, Eint *refine2, Eint *refine3);
#endif /* SPLINE */

Eint grid::PreparePotentialField(grid *ParentGrid) {
  if (ParentGrid == NULL)
    ENZO_FAIL("Undefined ParentGrid!\n");

  /* Return if this doesn't involve us. */

  if (this->CommunicationMethodShouldExit(ParentGrid))
    return SUCCESS;

  /* Return if potential field already exists. */

  //  if (PotentialField != NULL && NumberOfProcessors == 1)
  //    return SUCCESS;

  /* Allocate space for potential field. */

  Eint dim, size = 1;
  for (dim = 0; dim < GridRank; dim++)
    size *= GravitatingMassFieldDimension[dim];

  // Only done in COMMUNICATION_SEND because
  // CommunicationMethodShouldExit() will exit in other modes when the
  // grids are on the same processor.
  if (MyProcessorNumber == ProcessorNumber &&
      CommunicationDirection != COMMUNICATION_POST_RECEIVE) {
    if (PotentialField != NULL)
      delete[] PotentialField;
    PotentialField = new Real[size];
  }

  /* Declarations. */

  Eint ParentOffset[MAX_DIMENSION], ParentStartIndex[MAX_DIMENSION], ParentTempDim[MAX_DIMENSION],
      Refinement[MAX_DIMENSION], ParentDim[MAX_DIMENSION];

  /* Compute refinement factors. */

  ParentGrid->ComputeRefinementFactors(this, Refinement);

  /* Set unused dims to zero. */

  for (dim = GridRank; dim < MAX_DIMENSION; dim++) {
    ParentOffset[dim] = ParentStartIndex[dim] = 0;
    ParentTempDim[dim] = ParentDim[dim] = 1;
  }

  /* Compute the ParentOffset (in grid units) and ParentStartIndex and
     the region dim (in parent units). */

  for (dim = 0; dim < GridRank; dim++) {
    ParentOffset[dim] = enzo::nint(
        (GravitatingMassFieldLeftEdge[dim] - ParentGrid->GravitatingMassFieldLeftEdge[dim]) /
        GravitatingMassFieldCellSize);
    ParentStartIndex[dim] = ParentOffset[dim] / Refinement[dim] - 1;
    ParentTempDim[dim] =
        (ParentOffset[dim] + GravitatingMassFieldDimension[dim] - 1) / Refinement[dim] -
        ParentStartIndex[dim] + 3;
    ParentDim[dim] = ParentGrid->GravitatingMassFieldDimension[dim];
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
    CommunicationReceiveCallType[CommunicationReceiveIndex] = 7;
  }
#endif /* USE_MPI */

  /* Copy data from other processor if needed (modify ParentDim and
     ParentStartIndex to reflect the fact that we are only coping part of
     the grid. */

  Real *direct_parent_pot = NULL;
  if (ProcessorNumber != ParentGrid->ProcessorNumber) {
#ifdef USE_MPI
    if (CommunicationDirection == COMMUNICATION_RECEIVE) {
      direct_parent_pot = CommunicationReceiveBuffer[CommunicationReceiveIndex];
      CommunicationReceiveBuffer[CommunicationReceiveIndex] = NULL;
    } else
#endif
    {
      ParentGrid->CommunicationSendRegion(ParentGrid, ProcessorNumber, POTENTIAL_FIELD, NEW_ONLY,
                                          ParentStartIndex, ParentTempDim);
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

  Real *ParentPot = (direct_parent_pot != NULL) ? direct_parent_pot : ParentGrid->PotentialField;

  /* Interpolate */

#ifdef SPLINE

  Eint size1 =
      GravitatingMassFieldDimension[0] * (GravitatingMassFieldDimension[1] / Refinement[1] + 2);
  Eint size2 = GravitatingMassFieldDimension[0] * GravitatingMassFieldDimension[1] *
               (GravitatingMassFieldDimension[2] / Refinement[2] + 2);
  Real *Temp1 = new Real[size1];
  Real *Temp2 = new Real[size2];

  FORTRAN_NAME(int_spline)(ParentPot, PotentialField, &GridRank, ParentDim, ParentDim + 1,
                           ParentDim + 2, GravitatingMassFieldDimension,
                           GravitatingMassFieldDimension + 1, GravitatingMassFieldDimension + 2,
                           ParentOffset, ParentOffset + 1, ParentOffset + 2, Refinement,
                           Refinement + 1, Refinement + 2, Temp1, Temp2);

  delete[] Temp1;
  delete[] Temp2;

#else /* SPLINE */

  FORTRAN_NAME(prolong)(ParentPot, PotentialField, &GridRank, ParentDim, ParentDim + 1,
                        ParentDim + 2, GravitatingMassFieldDimension,
                        GravitatingMassFieldDimension + 1, GravitatingMassFieldDimension + 2,
                        ParentOffset, ParentOffset + 1, ParentOffset + 2, Refinement,
                        Refinement + 1, Refinement + 2);

#endif /* SPLINE */

#ifdef POTENTIALDEBUGOUTPUT
  for (Eint i = 0; i < GridDimension[0] + 6; i++) {
    Eint igrid = GRIDINDEX_NOGHOST(i, (6 + GridDimension[0]) / 2, (6 + GridDimension[0]) / 2);
    Eint igrid2 = (18 * (*(ParentDim + 1)) + 18) * (*ParentDim) + i;
    enzo::print("i: {} \tParent {:g}  \t Sub {:g}\n", i, ParentPot[igrid2], PotentialField[igrid]);
  }

  Real maxPot = -1e30, minPot = 1e30;
  for (Eint i = 0; i < size; i++) {
    maxPot = enzo::max(maxPot, PotentialField[i]);
    minPot = enzo::min(minPot, PotentialField[i]);
  }
  if (debug1)
    enzo::print("PreparePotential: Potential minimum: {:g} \t maximum: {:g}\n", minPot, maxPot);
#endif

  /* Clean up parent. */

  if (direct_parent_pot != NULL) {
    delete[] direct_parent_pot;
  } else if (MyProcessorNumber != ParentGrid->ProcessorNumber) {
    delete[] ParentGrid->PotentialField;
    ParentGrid->PotentialField = NULL;
  }

  return SUCCESS;
}
