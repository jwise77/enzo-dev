/***********************************************************************
/
/  GRID CLASS (RECEIVES FROM 'FAKE' GRID TO REAL GRID)
/
/  written by: Greg Bryan
/  date:       December, 1997
/  modified1:  Robert Harkness
/  date:       January, 2004
/
/  PURPOSE:
/
/  INPUTS:
/
************************************************************************/

#ifdef USE_MPI
#include "mpi.h"
#endif /* USE_MPI */

#include <stdlib.h>
#include <stdio.h>
#include <math.h>

#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "EnzoHydroConfig.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "communication.h"
#include "CommunicationUtilities.h"
#include "mpi/EnzoMpiExchange.h"

// function prototypes

extern "C" void FORTRAN_NAME(copy3d)(Real *source, Real *dest, int *sdim1, int *sdim2, int *sdim3,
                                     int *ddim1, int *ddim2, int *ddim3, int *sstart1, int *sstart2,
                                     int *sstart3, int *dstart1, int *dstart2, int *dststart3);

#ifdef USE_MPI
#endif /* USE_MPI */

// Transfers a subregion of baryon, interpolated, or MHD-CT face-centered
// magnetic and edge-centered electric fields from FromGrid (FromProcessor)
// into this grid (ProcessorNumber). Supports direct same-rank copies and the
// nonblocking COMMUNICATION_POST_RECEIVE / COMMUNICATION_SEND /
// COMMUNICATION_RECEIVE protocol.
//
// Inputs: SendField selects a single baryon field index (>= 0) or a sentinel
// (ALL_FIELDS, JUST_BARYONS, BARYONS_MAGNETIC, BARYONS_ELECTRIC,
// ELECTRIC_FIELD, MAGNETIC_FIELD, INTERPOLATED_FIELDS); NewOrOld selects
// NEW_ONLY, OLD_ONLY, or NEW_AND_OLD; RegionStart[3] gives the destination
// offset in this grid; RegionDim[3] is the cell extent to copy;
// IncludeBoundary keeps ghost zones on FromGrid when true (otherwise
// FromOffset skips NumberOfGhostZones along active axes).
//
// Algorithm steps (matching inline markers):
//   Step 1: Reject retired cross-rank blocking mode, exit on unrelated ranks,
//           and compute TransferSize including staggered MHD-CT extents.
//   Step 2: Obtain buffer and pack FromGrid slices via copy3d after host sync.
//   Step 3: Send via CommunicationBufferedSend or stage MPI_Irecv on MPI_COMM_WORLD.
//   Step 4: Ensure destination slabs on host, unpack via copy3d, and clean up.
//
// MPI and GPU residency invariants: uses MPI_COMM_WORLD tag 0 with
// enzo::mpi_type<Real>(). Cross-rank blocking COMMUNICATION_SEND_RECEIVE fails
// loudly via ENZO_VFAIL. Calls FromGrid->RequireOnHost(kReadOnly) before
// packing and this->RequireOnHost(kReadWrite) before unpacking. Temporary
// buffer is freed here except in COMMUNICATION_RECEIVE mode, where
// ExchangeContext retains ownership.
int grid::CommunicationReceiveRegion(grid *FromGrid, int FromProcessor, int SendField, int NewOrOld,
                                     int RegionStart[], int RegionDim[], int IncludeBoundary) {
#ifdef USE_MPI
  MPI_Datatype DataType = enzo::mpi_type<Real>();

  int i, index, field, dim, Zero[] = {0, 0, 0};

  if (FromProcessor != ProcessorNumber && NumberOfProcessors > 1 &&
      CommunicationDirection == COMMUNICATION_SEND_RECEIVE) {
    ENZO_VFAIL(
        "grid::CommunicationReceiveRegion (P{} -> P{}): cross-rank blocking "
        "COMMUNICATION_SEND_RECEIVE is retired; use COMMUNICATION_POST_RECEIVE + "
        "COMMUNICATION_SEND + CommunicationReceiveHandler().\n",
        FromProcessor, ProcessorNumber);
  }

  if (CommunicationShouldExit(FromProcessor, ProcessorNumber))
    return SUCCESS;

  //  if (MyProcessorNumber != ProcessorNumber &&
  //      MyProcessorNumber != FromProcessor)
  //    return SUCCESS;

  // Step 1: Reject retired cross-rank blocking mode, exit early on unrelated
  // ranks, and compute buffer TransferSize across requested fields.
  int NumberOfFields, RegionSize, TransferSize;

  int SendAllBaryonFields = FALSE;

  switch (SendField) {
    case ALL_FIELDS:
    case JUST_BARYONS:
    case BARYONS_ELECTRIC:
    case BARYONS_MAGNETIC:
      SendAllBaryonFields = TRUE;
      break;
    default:
      SendAllBaryonFields = FALSE;
      break;
  }

  NumberOfFields = 0;
  if (SendAllBaryonFields == TRUE)
    NumberOfFields = NumberOfBaryonFields;

  //if SendField >= 0 then send only that field.
  if (SendField >= 0)
    NumberOfFields = 1;

  if (NewOrOld == NEW_AND_OLD)
    NumberOfFields *= 2;

  if (SendField == INTERPOLATED_FIELDS) {
    switch (OutputSmoothedDarkMatter) {
      case 1:
        NumberOfFields = 1;
        break;  // density
      case 2:
        NumberOfFields = 5;
        break;  // + rms velocity + 3-velocity
    }
  }
  RegionSize = RegionDim[0] * RegionDim[1] * RegionDim[2];

  TransferSize = RegionSize * NumberOfFields;

  int FromDim[MAX_DIMENSION], FromOffset[MAX_DIMENSION];
  for (dim = 0; dim < MAX_DIMENSION; dim++) {
    FromOffset[dim] =
        (dim < GridRank && IncludeBoundary == FALSE && SendField != INTERPOLATED_FIELDS)
            ? NumberOfGhostZones
            : 0;
    FromDim[dim] = RegionDim[dim] + 2 * FromOffset[dim];
  }

  //MHD if for the Magnetic Field
  //MHDe is for the ElectricField

  int MHDRegionDim[3][3], MHDRegionSize[3] = {1, 1, 1}, MHDFromDim[3][3];
  int MHDeRegionDim[3][3], MHDeRegionSize[3] = {1, 1, 1}, MHDeFromDim[3][3];
  int MHD_SendBFlag[3] = {FALSE, FALSE, FALSE};
  int MHD_SendEFlag[3] = {FALSE, FALSE, FALSE};
  //This is used for determining the proper Electric dimensions.
  int MHD_BoundaryOnly[3] = {FALSE, FALSE, FALSE};

  //This complicated Field Specific Send business is only important in MHD_ProjectFace.
  if (enzo::hydro::is_mhd_ct(HydroMethod)) {
    switch (SendField) {
      case ALL_FIELDS:
        for (dim = 0; dim < 3; dim++) {
          MHD_SendBFlag[dim] = TRUE;
          MHD_SendEFlag[dim] = TRUE;
          MHD_BoundaryOnly[dim] = FALSE;
        }
        break;

      case BARYONS_MAGNETIC:
        for (dim = 0; dim < 3; dim++) {
          MHD_SendBFlag[dim] = TRUE;
          MHD_SendEFlag[dim] = FALSE;
          MHD_BoundaryOnly[dim] = FALSE;
        }
        break;
      case BARYONS_ELECTRIC:
        for (dim = 0; dim < 3; dim++) {
          MHD_SendBFlag[dim] = FALSE;
          MHD_SendEFlag[dim] = TRUE;
          MHD_BoundaryOnly[dim] = FALSE;
        }
        break;

      // JUST_BARYONS omits staggered fields; ELECTRIC_FIELD/MAGNETIC_FIELD
      // restrict transfers to faces flagged by MHD_ProjectThisFace, setting
      // MHD_BoundaryOnly to suppress normal/transverse stencil expansion.
      case JUST_BARYONS:
        for (dim = 0; dim < 3; dim++) {
          MHD_SendBFlag[dim] = FALSE;
          MHD_SendEFlag[dim] = FALSE;
        }
        break;

      case ELECTRIC_FIELD:
        for (dim = 0; dim < 3; dim++) {
          MHD_SendEFlag[dim] = (MHD_ProjectThisFace[dim] == TRUE) ? FALSE : TRUE;
          MHD_BoundaryOnly[dim] = MHD_ProjectThisFace[dim];

        }  //dim
        break;

      case MAGNETIC_FIELD:

        for (dim = 0; dim < 3; dim++) {
          if (MHD_ProjectThisFace[dim] == TRUE) {
            MHD_BoundaryOnly[dim] = TRUE;
            MHD_SendBFlag[dim] = TRUE;
          } else {
            MHD_BoundaryOnly[dim] = FALSE;
            MHD_SendBFlag[dim] = FALSE;
          }

        }  //dim

        break;
      default:
        break;
    }

    // For the cell centered magnetic field:
    TransferSize +=
        ((SendField == ALL_FIELDS) ? 3 * RegionSize : 0) * ((NewOrOld == NEW_AND_OLD) ? 2 : 1);

    //
    // Face Centered Magnetic Field
    //

    for (field = 0; field < 3; field++) {
      if (MHD_SendBFlag[field] == TRUE) {
        //Calculate size of transfer region

        for (dim = 0; dim < 3; dim++) {
          //Only expand MHD region (in standard way) if
          //NOT a face projection.

          MHDRegionDim[field][dim] =
              RegionDim[dim] + ((MHD_BoundaryOnly[dim] == TRUE) ? 0 : ((field == dim) ? 1 : 0));

          MHDRegionSize[field] *= MHDRegionDim[field][dim];
          MHDFromDim[field][dim] = FromDim[dim] + ((field == dim) ? 1 : 0);
        }  //dim

        //increase allocation for Face Centered field

        TransferSize += MHDRegionSize[field] * ((NewOrOld == NEW_AND_OLD) ? 2 : 1);

      }  //SendBFlag
    }  //field

    //
    // Transfer size for electric field
    //

    for (field = 0; field < 3; field++) {
      if (MHD_SendEFlag[field] == TRUE) {
        for (dim = 0; dim < 3; dim++) {
          MHDeRegionDim[field][dim] =
              RegionDim[dim] + ((field == dim) ? 0 : ((MHD_BoundaryOnly[dim] == TRUE) ? 0 : 1));
          MHDeRegionSize[field] *= MHDeRegionDim[field][dim];
          MHDeFromDim[field][dim] = FromDim[dim] + ((field == dim) ? 0 : 1);
        }

        TransferSize += MHDeRegionSize[field];

      }  //Efield
    }  //field

  }  //UseMHDCT

  // Step 2: Acquire staging buffer (reusing ExchangeContext storage during
  // COMMUNICATION_RECEIVE) and pack FromGrid fields on FromProcessor.

  Real *buffer = NULL;
  if (CommunicationDirection == COMMUNICATION_RECEIVE)
    buffer = static_cast<Real *>(enzo::mpi::ExchangeContext::current_receive_buffer());
  else
    buffer = new Real[TransferSize];

  if (MyProcessorNumber == FromProcessor) {
    std::uint32_t from_mask = enzo::target::kNone;
    if (SendField >= 0 || SendAllBaryonFields == TRUE) {
      if (NewOrOld == NEW_AND_OLD || NewOrOld == NEW_ONLY)
        from_mask |= enzo::target::kBaryons;
      if (NewOrOld == NEW_AND_OLD || NewOrOld == OLD_ONLY)
        from_mask |= enzo::target::kOldBaryons;
    }
    if (enzo::hydro::is_mhd_ct(HydroMethod)) {
      if (NewOrOld == NEW_AND_OLD || NewOrOld == NEW_ONLY)
        from_mask |= enzo::target::kMhdCt;
      if (NewOrOld == NEW_AND_OLD || NewOrOld == OLD_ONLY)
        from_mask |= enzo::target::kOldMhdCt;
    }
    if (from_mask != enzo::target::kNone) {
      FromGrid->RequireOnHost(from_mask, enzo::target::AccessMode::kReadOnly);
    }

    // Pack new, old, and interpolated baryon slabs contiguously, using
    // FromOffset to skip FromGrid ghost zones when IncludeBoundary is FALSE.
    index = 0;

    if (NewOrOld == NEW_AND_OLD || NewOrOld == NEW_ONLY)
      for (field = 0; field < FromGrid->NumberOfBaryonFields; field++)
        if (field == SendField || SendField == ALL_FIELDS || SendAllBaryonFields == TRUE) {
          FORTRAN_NAME(copy3d)(FromGrid->BaryonField[field], &buffer[index], FromDim, FromDim + 1,
                               FromDim + 2, RegionDim, RegionDim + 1, RegionDim + 2, Zero, Zero + 1,
                               Zero + 2, FromOffset, FromOffset + 1, FromOffset + 2);
          index += RegionSize;
        }

    if (NewOrOld == NEW_AND_OLD || NewOrOld == OLD_ONLY)
      for (field = 0; field < FromGrid->NumberOfBaryonFields; field++)
        if (field == SendField || SendField == ALL_FIELDS || SendAllBaryonFields == TRUE) {
          FORTRAN_NAME(copy3d)(FromGrid->OldBaryonField[field], &buffer[index], FromDim,
                               FromDim + 1, FromDim + 2, RegionDim, RegionDim + 1, RegionDim + 2,
                               Zero, Zero + 1, Zero + 2, FromOffset, FromOffset + 1,
                               FromOffset + 2);
          index += RegionSize;
        }

    if (SendField == INTERPOLATED_FIELDS) {
      for (field = 0; field < NumberOfFields; field++) {
        FORTRAN_NAME(copy3d)(FromGrid->InterpolatedField[field], &buffer[index], FromDim,
                             FromDim + 1, FromDim + 2, RegionDim, RegionDim + 1, RegionDim + 2,
                             Zero, Zero + 1, Zero + 2, FromOffset, FromOffset + 1, FromOffset + 2);
        index += RegionSize;
      }
    }

    if (enzo::hydro::is_mhd_ct(HydroMethod)) {
      /* send Face B */
      if (NewOrOld == NEW_AND_OLD || NewOrOld == NEW_ONLY)
        for (field = 0; field < 3; field++)
          if (MHD_SendBFlag[field] == TRUE) {
            FORTRAN_NAME(copy3d)(FromGrid->MagneticField[field], &buffer[index], MHDFromDim[field],
                                 MHDFromDim[field] + 1, MHDFromDim[field] + 2, MHDRegionDim[field],
                                 MHDRegionDim[field] + 1, MHDRegionDim[field] + 2, Zero, Zero + 1,
                                 Zero + 2, FromOffset, FromOffset + 1, FromOffset + 2);
            index += MHDRegionSize[field];
          }

      if (NewOrOld == NEW_AND_OLD || NewOrOld == OLD_ONLY)
        for (field = 0; field < 3; field++)
          if (MHD_SendBFlag[field] == TRUE) {
            FORTRAN_NAME(copy3d)(FromGrid->OldMagneticField[field], &buffer[index],
                                 MHDFromDim[field], MHDFromDim[field] + 1, MHDFromDim[field] + 2,
                                 MHDRegionDim[field], MHDRegionDim[field] + 1,
                                 MHDRegionDim[field] + 2, Zero, Zero + 1, Zero + 2, FromOffset,
                                 FromOffset + 1, FromOffset + 2);
            index += MHDRegionSize[field];
          }

      for (field = 0; field < 3; field++)
        if (MHD_SendEFlag[field] == TRUE) {
          FORTRAN_NAME(copy3d)(FromGrid->ElectricField[field], &buffer[index], MHDeFromDim[field],
                               MHDeFromDim[field] + 1, MHDeFromDim[field] + 2, MHDeRegionDim[field],
                               MHDeRegionDim[field] + 1, MHDeRegionDim[field] + 2, Zero, Zero + 1,
                               Zero + 2, FromOffset, FromOffset + 1, FromOffset + 2);
          index += MHDeRegionSize[field];
        }  //field
    }  //UseMHDCT

  }  // ENDIF FromProcessor

  // Step 3: Exchange buffer across distinct MPI ranks (buffered send on
  // FromProcessor, staged MPI_Irecv on ProcessorNumber).

  if (ProcessorNumber != FromProcessor) {
#ifdef MPI_INSTRUMENTATION
    starttime = MPI_Wtime();
#endif /* MPI_INSTRUMENTATION */

    if (MyProcessorNumber == FromProcessor) {
#ifdef MPI_INSTRUMENTATION
      if (traceMPI)
        enzo::print(tracePtr, "CRR RF: Sending {} floats from {} to {}\n", TransferSize,
                    FromProcessor, ProcessorNumber);
#endif
      CommunicationBufferedSend(buffer, TransferSize, DataType, ProcessorNumber, 0, MPI_COMM_WORLD,
                                BUFFER_IN_PLACE);
    }  // ENDIF from processor

    if (MyProcessorNumber == ProcessorNumber) {
      /* Post the receive message without waiting for the message to
	 be received.  When the data arrives, this will be called again
	 in (the real) receive mode. */

      if (CommunicationDirection == COMMUNICATION_POST_RECEIVE) {
        MPI_Request req = MPI_REQUEST_NULL;
        MPI_Irecv(buffer, TransferSize, DataType, FromProcessor, 0, MPI_COMM_WORLD, &req);
        enzo::mpi::ExchangeContext::global().commit_staged_receive(
            req, enzo::mpi::SendRecvSlab::from_typed(buffer), CommunicationReceiveCurrentDependsOn);
      }

    }  // ENDIF grid processor

#ifdef MPI_INSTRUMENTATION
    endtime = MPI_Wtime();
    timer[5] += endtime - starttime;
    counter[5]++;
    timer[6] += double(TransferSize);
    RecvComm += endtime - starttime;
    CommunicationTime += endtime - starttime;
#endif /* MPI_INSTRUMENTATION */

  }  // ENDIF different processors

  // Step 4: On ProcessorNumber during unpack phases, ensure destination slabs
  // exist on host, copy fields out of buffer, and free temporary storage.

  int GridSize = GridDimension[0] * GridDimension[1] * GridDimension[2];
  int ActiveDims[MAX_DIMENSION] = {1, 1, 1}, ActiveSize = 1;
  for (dim = 0; dim < GridRank; dim++) {
    ActiveDims[dim] = GridEndIndex[dim] - GridStartIndex[dim] + 1;
    ActiveSize *= ActiveDims[dim];
  }

  if (MyProcessorNumber == ProcessorNumber &&
      (CommunicationDirection == COMMUNICATION_SEND_RECEIVE ||
       CommunicationDirection == COMMUNICATION_RECEIVE ||
       (CommunicationDirection == COMMUNICATION_SEND && FromProcessor == ProcessorNumber))) {
    std::uint32_t to_mask = enzo::target::kNone;
    if (SendField >= 0 || SendAllBaryonFields == TRUE) {
      if (NewOrOld == NEW_AND_OLD || NewOrOld == NEW_ONLY)
        to_mask |= enzo::target::kBaryons;
      if (NewOrOld == NEW_AND_OLD || NewOrOld == OLD_ONLY)
        to_mask |= enzo::target::kOldBaryons;
    }
    if (enzo::hydro::is_mhd_ct(HydroMethod)) {
      if (NewOrOld == NEW_AND_OLD || NewOrOld == NEW_ONLY)
        to_mask |= enzo::target::kMhdCt;
      if (NewOrOld == NEW_AND_OLD || NewOrOld == OLD_ONLY)
        to_mask |= enzo::target::kOldMhdCt;
    }
    if (to_mask != enzo::target::kNone) {
      this->RequireOnHost(to_mask, enzo::target::AccessMode::kReadWrite);
    }

    // Lazily allocate missing new baryon slabs and unpack requested fields;
    // projection transfers skip FieldTypeNoInterpolate (except RaySegments).
    index = 0;

    if (NewOrOld == NEW_AND_OLD || NewOrOld == NEW_ONLY) {
      bool any_null_new = false;
      for (field = 0; field < NumberOfBaryonFields; field++) {
        if ((field == SendField || SendField == ALL_FIELDS || SendAllBaryonFields == TRUE) &&
            BaryonField[field] == NULL) {
          any_null_new = true;
          break;
        }
      }
      if (any_null_new) {
        this->EnsureBaryonSlabCapacity(NumberOfBaryonFields, GridSize, NumberOfBaryonFields);
      }
      for (field = 0; field < NumberOfBaryonFields; field++)
        if (field == SendField || SendField == ALL_FIELDS || SendAllBaryonFields == TRUE) {
          const bool skip_no_interp_proj =
              (SendField == JUST_BARYONS || SendField == BARYONS_MAGNETIC ||
               SendField == BARYONS_ELECTRIC) &&
              FieldTypeNoInterpolate(FieldType[field]) == TRUE && FieldType[field] != RaySegments &&
              FieldType[field] != PeHeatingRate;
          if (!skip_no_interp_proj) {
            FORTRAN_NAME(copy3d)(&buffer[index], BaryonField[field], RegionDim, RegionDim + 1,
                                 RegionDim + 2, GridDimension, GridDimension + 1, GridDimension + 2,
                                 RegionStart, RegionStart + 1, RegionStart + 2, Zero, Zero + 1,
                                 Zero + 2);
          }

          index += RegionSize;
        }
    }

    // Lazily allocate and zero-fill missing OldBaryonField slots before
    // unpacking so untouched regions do not hold uninitialized memory.
    if (NewOrOld == NEW_AND_OLD || NewOrOld == OLD_ONLY) {
      bool any_null_old = false;
      bool was_null_old[MAX_NUMBER_OF_BARYON_FIELDS] = {false};
      for (field = 0; field < NumberOfBaryonFields; field++) {
        if ((field == SendField || SendField == ALL_FIELDS || SendAllBaryonFields == TRUE) &&
            OldBaryonField[field] == NULL) {
          was_null_old[field] = true;
          any_null_old = true;
        }
      }
      if (any_null_old) {
        this->EnsureOldBaryonSlab(NumberOfBaryonFields, GridSize);
        for (field = 0; field < NumberOfBaryonFields; field++) {
          if (was_null_old[field] && OldBaryonField[field] != NULL) {
            for (i = 0; i < GridSize; i++) {
              OldBaryonField[field][i] = 0;
            }
          }
        }
      }
      for (field = 0; field < NumberOfBaryonFields; field++)
        if (field == SendField || SendField == ALL_FIELDS || SendAllBaryonFields == TRUE) {
          FORTRAN_NAME(copy3d)(&buffer[index], OldBaryonField[field], RegionDim, RegionDim + 1,
                               RegionDim + 2, GridDimension, GridDimension + 1, GridDimension + 2,
                               RegionStart, RegionStart + 1, RegionStart + 2, Zero, Zero + 1,
                               Zero + 2);

          index += RegionSize;
        }
    }

    // Allocate ActiveSize arrays (no ghost zones) for smoothed DM output.
    if (SendField == INTERPOLATED_FIELDS)
      for (field = 0; field < NumberOfFields; field++) {
        if (InterpolatedField[field] == NULL) {
          InterpolatedField[field] = new Real[ActiveSize];
          for (i = 0; i < ActiveSize; i++)
            InterpolatedField[field][i] = 0;
        }
        FORTRAN_NAME(copy3d)(&buffer[index], InterpolatedField[field], RegionDim, RegionDim + 1,
                             RegionDim + 2, ActiveDims, ActiveDims + 1, ActiveDims + 2, RegionStart,
                             RegionStart + 1, RegionStart + 2, Zero, Zero + 1, Zero + 2);

        index += RegionSize;
      }

    if (enzo::hydro::is_mhd_ct(HydroMethod)) {
      /* Ensure slab ownership for any MHDCT arrays being unpacked */
      bool need_mhd_slab = false;
      bool need_old_mhd_slab = false;
      if (NewOrOld == NEW_AND_OLD || NewOrOld == NEW_ONLY) {
        for (field = 0; field < 3; field++) {
          if (MHD_SendBFlag[field] == TRUE && MagneticField[field] == NULL) {
            need_mhd_slab = true;
          }
        }
      }
      for (field = 0; field < 3; field++) {
        if (MHD_SendEFlag[field] == TRUE && ElectricField[field] == NULL) {
          need_mhd_slab = true;
        }
      }
      if (NewOrOld == NEW_AND_OLD || NewOrOld == OLD_ONLY) {
        for (field = 0; field < 3; field++) {
          if (MHD_SendBFlag[field] == TRUE && OldMagneticField[field] == NULL) {
            need_old_mhd_slab = true;
          }
        }
      }
      // Adopt legacy MHD pointers into contiguous slabs (or allocate and zero
      // OldMagneticField) before unpacking staggered face-B and edge-E data.
      if (need_mhd_slab) {
        this->EnsureMHDSlabAdopted();
        if (MHDFieldSlab_ == NULL) {
          this->AllocateMHDSlab(true);
        }
      }
      if (need_old_mhd_slab) {
        this->EnsureOldMHDSlabAdopted();
        if (OldMHDFieldSlab_ == NULL) {
          this->EnsureOldMHDSlab();
          for (field = 0; field < 3; field++) {
            if (OldMagneticField[field] != NULL) {
              for (i = 0; i < MagneticSize[field]; i++) {
                OldMagneticField[field][i] = 0.0;
              }
            }
          }
        }
      }

      /* unpack face B */
      if (NewOrOld == NEW_AND_OLD || NewOrOld == NEW_ONLY)
        for (field = 0; field < 3; field++)
          if (MHD_SendBFlag[field] == TRUE) {
            FORTRAN_NAME(copy3d)(&buffer[index], MagneticField[field], MHDRegionDim[field],
                                 MHDRegionDim[field] + 1, MHDRegionDim[field] + 2,
                                 MagneticDims[field], MagneticDims[field] + 1,
                                 MagneticDims[field] + 2, RegionStart, RegionStart + 1,
                                 RegionStart + 2, Zero, Zero + 1, Zero + 2);
            index += MHDRegionSize[field];
          }  //unpack new bf

      if (NewOrOld == NEW_AND_OLD || NewOrOld == OLD_ONLY)
        for (field = 0; field < 3; field++)
          if (MHD_SendBFlag[field] == TRUE) {
            FORTRAN_NAME(copy3d)(&buffer[index], OldMagneticField[field], MHDRegionDim[field],
                                 MHDRegionDim[field] + 1, MHDRegionDim[field] + 2,
                                 MagneticDims[field], MagneticDims[field] + 1,
                                 MagneticDims[field] + 2, RegionStart, RegionStart + 1,
                                 RegionStart + 2, Zero, Zero + 1, Zero + 2);
            index += MHDRegionSize[field];
          }  //unpack old bf

      for (field = 0; field < 3; field++)
        if (MHD_SendEFlag[field] == TRUE) {
          FORTRAN_NAME(copy3d)(&buffer[index], ElectricField[field], MHDeRegionDim[field],
                               MHDeRegionDim[field] + 1, MHDeRegionDim[field] + 2,
                               ElectricDims[field], ElectricDims[field] + 1,
                               ElectricDims[field] + 2, RegionStart, RegionStart + 1,
                               RegionStart + 2, Zero, Zero + 1, Zero + 2);
          index += MHDeRegionSize[field];
        }

    }  //UseMHDCT

    /* Clean up */

    if (CommunicationDirection != COMMUNICATION_RECEIVE) {
      delete[] buffer;
    }

  }  // ENDIF unpack

#endif /* USE_MPI */

  return SUCCESS;
}
