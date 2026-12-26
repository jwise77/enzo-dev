/***********************************************************************
/
/  GRID CLASS (COPY OVERLAPPING ACTIVE ZONES FROM GRID IN ARGUMENT TO THIS GRID)
/
/  written by: Nathan Goldbaum
/  date:       July 2012 (adapted from Grid_CopyZonesFromGrid.C)
/  modified1:  Stephen Skory, Sept 2012
/
/  PURPOSE:
/
/  RETURNS: FAIL or SUCCESS
/
************************************************************************/

// This routine copies active zones (no ghost zones) which overlap
//   from the grid in the argument to the current grid.  We use only
//   the active region of the OtherGrid, but copy into the entire
//   region (including boundaries) of this grid.
//
// The input argument EdgeOffset is the amount the corner of this grid is
//   considered to have moved for grid comparison and copying purposes.
//   See Grid_CheckForOverlappingZones for more details.

#ifdef USE_MPI
#endif /* USE_MPI */

#include "preincludes.h"
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "communication.h"
#include "mpi/EnzoMpiExchange.h"

extern "C" void FORTRAN_NAME(copy3drel)(Real *source, Real *dest, int *dim1, int *dim2, int *dim3,
                                        int *sdim1, int *sdim2, int *sdim3, int *ddim1, int *ddim2,
                                        int *ddim3, int *sstart1, int *sstart2, int *sstart3,
                                        int *dstart1, int *dstart2, int *dstart3);

int check_overlap(FLOAT a[MAX_DIMENSION], FLOAT b[MAX_DIMENSION], FLOAT s[MAX_DIMENSION],
                  FLOAT t[MAX_DIMENSION], int dims, FLOAT period[MAX_DIMENSION], int *shift,
                  int skipto);

// Copy overlapping active zones from OtherGrid into this grid (including ghost zones).
//
// Role: Used during grid rebuilds and repartitioning to populate BaryonField (ALL_FIELDS) or
// GravitatingMassField across matching-resolution grids without overwriting with source ghosts.
//
// Inputs/Units: EdgeOffset[MAX_DIMENSION] shifts this grid's coordinates in code length units
// to align periodic images; SendField selects ALL_FIELDS or GRAVITATING_MASS_FIELD.
//
// Steps:
//   1. Verify local involvement, matching cell widths (<= 1e-5), host residency, and periodicity.
//   2. Enumerate all periodic overlaps via check_overlap and map index bounds for both grids.
//   3. Stage/execute MPI CommunicationSendRegion when OtherGrid lives on a remote rank.
//   4. Copy the 3D slice via copy3drel on the owning rank and free remote source storage.
//
// Preconditions: Stages host residency (OtherGrid read-only, this read-write) on owning ranks.
// Multiple periodic images can overlap a single grid pair, so remote OtherGrid fields are
// deleted only after the overlap loop terminates.
int grid::CopyActiveZonesFromGrid(grid *OtherGrid, FLOAT EdgeOffset[MAX_DIMENSION], int SendField) {
  // Step 1: Return early if non-local, baryon-empty, or cell widths differ; stage host data.
  if (ProcessorNumber != MyProcessorNumber && OtherGrid->ProcessorNumber != MyProcessorNumber) {
    return SUCCESS;
  }

  if (NumberOfBaryonFields == 0)
    return SUCCESS;

  const FLOAT this_dx = this->GetCellWidth(0, 0);
  const FLOAT other_dx = OtherGrid->GetCellWidth(0, 0);
  if (enzo::abs(this_dx - other_dx) / this_dx > FLOAT(1e-5))
    return SUCCESS;

  if (OtherGrid->ProcessorNumber == MyProcessorNumber)
    OtherGrid->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
  if (ProcessorNumber == MyProcessorNumber)
    this->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);

  /* Compute the left and right edges of this grid (including ghost zones). */

  FLOAT GridLeft[MAX_DIMENSION];
  FLOAT ActiveLeft[MAX_DIMENSION];
  FLOAT ActiveRight[MAX_DIMENSION];
  FLOAT period[MAX_DIMENSION];
  int *shift;

  int adjust;

  shift = new int[MAX_DIMENSION];

  int dim;

  for (dim = 0; dim < GridRank; dim++) {
    period[dim] = DomainRightEdge[dim] - DomainLeftEdge[dim];
    shift[dim] = -1;
  }

  // Step 2: Iterate over all periodic image overlaps until check_overlap returns -1.
  int overlap = 0;
  while (true) {
    for (dim = 0; dim < GridRank; dim++) {
      ActiveLeft[dim] = GridLeftEdge[dim] + EdgeOffset[dim];
      ActiveRight[dim] = GridRightEdge[dim] + EdgeOffset[dim];
      GridLeft[dim] = CellLeftEdge[dim][0] + EdgeOffset[dim];
    }

    overlap = check_overlap(ActiveLeft, ActiveRight, OtherGrid->GridLeftEdge,
                            OtherGrid->GridRightEdge, GridRank, period, shift, overlap);
    if (overlap == -1) {
      break;
    }
    /* If we're here, then there is overlap, and we should fix our edges
         so the math works out. */
    FLOAT shift_temp;
    for (dim = 0; dim < GridRank; dim++) {
      shift_temp = period[dim] * FLOAT(shift[dim]);
      ActiveLeft[dim] = GridLeftEdge[dim] + shift_temp;
      ActiveRight[dim] = GridRightEdge[dim] + shift_temp;
      GridLeft[dim] = CellLeftEdge[dim][0] + shift_temp;
    }

    /* There is some overlap, so copy overlapping region */

    FLOAT Left[MAX_DIMENSION];
    FLOAT Right[MAX_DIMENSION];
    int Start[MAX_DIMENSION], End[MAX_DIMENSION];
    int StartOther[MAX_DIMENSION], Dim[MAX_DIMENSION];
    int OtherDim[MAX_DIMENSION];

    /* compute start and stop indicies of overlapping region for both this
         grid and the Other grid. */

    for (dim = 0; dim < MAX_DIMENSION; dim++) {
      Start[dim] = 0;
      End[dim] = 0;
      StartOther[dim] = 0;
      OtherDim[dim] = 1;
      Dim[dim] = 1;
    }

    for (dim = 0; dim < GridRank; dim++) {
      if (GridDimension[dim] > 1) {
        shift_temp = period[dim] * FLOAT(shift[dim]);
        /* Compute left and right positions in problem space.
         note: include buffer zones of this grid but not the other grid. */

        Left[dim] = enzo::max(ActiveLeft[dim], OtherGrid->GridLeftEdge[dim]);
        Right[dim] = enzo::min(ActiveRight[dim], OtherGrid->GridRightEdge[dim]);

        /* Convert this to index positions in this grid */

        Start[dim] = enzo::nint((Left[dim] - GridLeft[dim]) / CellWidth[dim][0]);
        End[dim] = enzo::nint((Right[dim] - GridLeft[dim]) / CellWidth[dim][0]) - 1;

        if (SendField == GRAVITATING_MASS_FIELD) {
          adjust = (GravitatingMassFieldDimension[dim] - GridDimension[dim]) / 2;
          Start[dim] += adjust;
          End[dim] += adjust;
        }

        if (End[dim] - Start[dim] < 0) {
          delete[] shift;
          return SUCCESS;
        }

        Dim[dim] = End[dim] - Start[dim] + 1;

        /* Compute index positions in the other grid */
        StartOther[dim] =
            enzo::nint((Left[dim] - OtherGrid->CellLeftEdge[dim][0]) / CellWidth[dim][0]);

        if (SendField == GRAVITATING_MASS_FIELD) {
          adjust =
              (OtherGrid->GravitatingMassFieldDimension[dim] - OtherGrid->GridDimension[dim]) / 2;
          StartOther[dim] += adjust;
        }

        /* Copy dimensions into temporary space */

        if (SendField == ALL_FIELDS) {
          OtherDim[dim] = OtherGrid->GridDimension[dim];
        } else if (SendField == GRAVITATING_MASS_FIELD) {
          OtherDim[dim] = OtherGrid->GravitatingMassFieldDimension[dim];
        }
      }  // if GD > 1
    }  // dim
    /* Calculate dimensions */

    // Step 3: Stage asynchronous receive metadata and transfer remote region via MPI.

#ifdef USE_MPI
    // Fix Bug #4: capture SendField strictly inside the POST_RECEIVE guard.
    if (CommunicationDirection == COMMUNICATION_POST_RECEIVE &&
        ProcessorNumber != OtherGrid->ProcessorNumber && MyProcessorNumber == ProcessorNumber) {
      enzo::mpi::stage_grid_edge_offset_receive(
          this, OtherGrid, EdgeOffset, GridRank, 21, /*parallel_safe=*/true, /*g2_readonly=*/false,
          [](grid *s, grid *o, FLOAT eo[MAX_DIMENSION]) {
            return s->CopyActiveZonesFromGrid(o, eo,
                                              enzo::mpi::ExchangeContext::current_receive_arg());
          },
          SendField);
    }
#endif /* USE_MPI */
    /* Copy data from other processor if needed (modify OtherDim and
         StartOther to reflect the fact that we are only copying part of
         the grid. */

    if (traceMPI)
      enzo::print(tracePtr, "CopyZones SendRegion from {} to {}\n", ProcessorNumber,
                  OtherGrid->ProcessorNumber);

    if (ProcessorNumber != OtherGrid->ProcessorNumber) {
      OtherGrid->CommunicationSendRegion(OtherGrid, ProcessorNumber, SendField, NEW_ONLY,
                                         StartOther, Dim);

      if (CommunicationDirection == COMMUNICATION_POST_RECEIVE ||
          CommunicationDirection == COMMUNICATION_SEND) {
        delete[] shift;
        return SUCCESS;
      }

      for (dim = 0; dim < GridRank; dim++) {
        OtherDim[dim] = Dim[dim];
        StartOther[dim] = 0;
      }
    }

    // Step 4: On the owning rank, copy the overlapping 3D slice via copy3drel.

    if (ProcessorNumber != MyProcessorNumber) {
      delete[] shift;
      return SUCCESS;
    }

    if (SendField == ALL_FIELDS) {
      for (int field = 0; field < NumberOfBaryonFields; field++) {
        FORTRAN_NAME(copy3drel)(OtherGrid->BaryonField[field], BaryonField[field], Dim, Dim + 1,
                                Dim + 2, OtherDim, OtherDim + 1, OtherDim + 2, GridDimension,
                                GridDimension + 1, GridDimension + 2, StartOther, StartOther + 1,
                                StartOther + 2, Start, Start + 1, Start + 2);
      }
    } else if (SendField == GRAVITATING_MASS_FIELD) {
      FORTRAN_NAME(copy3drel)(OtherGrid->GravitatingMassField, GravitatingMassField, Dim, Dim + 1,
                              Dim + 2, OtherDim, OtherDim + 1, OtherDim + 2,
                              GravitatingMassFieldDimension, GravitatingMassFieldDimension + 1,
                              GravitatingMassFieldDimension + 2, StartOther, StartOther + 1,
                              StartOther + 2, Start, Start + 1, Start + 2);
    }

    /* Clean up if we have transfered data. */

  }  // end while(true)
  if (MyProcessorNumber != OtherGrid->ProcessorNumber) {
    OtherGrid->DeleteAllFields();
  }

  delete[] shift;

  this->DebugCheck("CopyActiveZonesFromGrid (after)");

  return SUCCESS;
}
