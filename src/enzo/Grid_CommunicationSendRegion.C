/***********************************************************************
/
/  GRID CLASS (SEND FROM REAL GRID TO 'FAKE' (REPLICATED) GRID)
/
/  written by: Greg Bryan
/  date:       December, 1997
/  modified1:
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

int grid::CommunicationSendRegion(grid *ToGrid, int ToProcessor, int SendField, int NewOrOld,
                                  int RegionStart[], int RegionDim[]) {
#ifdef USE_MPI
  MPI_Datatype DataType = enzo::mpi_type<Real>();

  if (ProcessorNumber != ToProcessor && NumberOfProcessors > 1 &&
      CommunicationDirection == COMMUNICATION_SEND_RECEIVE) {
    ENZO_VFAIL(
        "grid::CommunicationSendRegion (P{} -> P{}): cross-rank blocking "
        "COMMUNICATION_SEND_RECEIVE is retired; use COMMUNICATION_POST_RECEIVE + "
        "COMMUNICATION_SEND + CommunicationReceiveHandler().\n",
        ProcessorNumber, ToProcessor);
  }

  /* Return if not on processor. */

  if (CommunicationShouldExit(ProcessorNumber, ToProcessor))
    return SUCCESS;

  //  if (MyProcessorNumber != ProcessorNumber &&
  //      MyProcessorNumber != ToProcessor)
  //    return SUCCESS;

  int i, index, field, dim, Zero[] = {0, 0, 0};

  // Compute size of region to transfer

  int NumberOfFields =
      ((SendField == ALL_FIELDS) ? NumberOfBaryonFields : 1) * ((NewOrOld == NEW_AND_OLD) ? 2 : 1);

  if (SendField == ACCELERATION_FIELDS)
    NumberOfFields = GridRank * ((NewOrOld == NEW_AND_OLD) ? 2 : 1);

  int RegionSize = RegionDim[0] * RegionDim[1] * RegionDim[2];
  int TransferSize = RegionSize * NumberOfFields;

  // add for the observed performance cost
  if (SendField == ALL_FIELDS && NewOrOld == NEW_ONLY)
    TransferSize += 2 * MAX_COMPUTE_TIMERS;

  /* MHD Dimension stuff */

  int MHDRegionDim[3][3], MHDRegionSize[3] = {1, 1, 1};
  int MHDeRegionDim[3][3], MHDeRegionSize[3] = {1, 1, 1};

  if (enzo::hydro::is_mhd_ct(HydroMethod)) {
    //Account for face centered field.  Note that I don't want to communicate the OldCenteredField
    TransferSize +=
        ((SendField == ALL_FIELDS) ? 3 * RegionSize : 0) * ((NewOrOld == NEW_AND_OLD) ? 2 : 1);

    for (field = 0; field < 3; field++) {
      for (dim = 0; dim < 3; dim++) {
        MHDRegionDim[field][dim] = RegionDim[dim] + MHDAdd[field][dim];
        MHDRegionSize[field] *= MHDRegionDim[field][dim];
        MHDeRegionDim[field][dim] = RegionDim[dim] + ((field == dim) ? 0 : 1);
        MHDeRegionSize[field] *= MHDeRegionDim[field][dim];
      }

      TransferSize += ((SendField == ALL_FIELDS) ? MHDRegionSize[field] : 0) *
                      ((NewOrOld == NEW_AND_OLD) ? 2 : 1);

    }  //field

  }  //if(UseMHDCT)

  // Allocate buffer

  Real *buffer = NULL;
  if (CommunicationDirection == COMMUNICATION_RECEIVE)
    buffer = static_cast<Real *>(enzo::mpi::ExchangeContext::current_receive_buffer());
  else
    buffer = new Real[TransferSize];

  // If this is the from processor, pack fields

  if (MyProcessorNumber == ProcessorNumber) {
    // Ensure requested source slabs are coherent on host before MPI packing.
    std::uint32_t host_mask = enzo::target::kNone;
    if (SendField == ALL_FIELDS || (SendField >= 0 && SendField < NumberOfBaryonFields)) {
      if (NewOrOld == NEW_AND_OLD || NewOrOld == NEW_ONLY)
        host_mask |= enzo::target::kBaryons;
      if (NewOrOld == NEW_AND_OLD || NewOrOld == OLD_ONLY)
        host_mask |= enzo::target::kOldBaryons;
      if (enzo::hydro::is_mhd_ct(HydroMethod) && SendField == ALL_FIELDS) {
        if (NewOrOld == NEW_AND_OLD || NewOrOld == NEW_ONLY)
          host_mask |= enzo::target::kMhdCt;
        if (NewOrOld == NEW_AND_OLD || NewOrOld == OLD_ONLY)
          host_mask |= enzo::target::kOldMhdCt;
      }
    }
    if (SendField == GRAVITATING_MASS_FIELD_PARTICLES)
      host_mask |= enzo::target::kGravMassParticles;
    if (SendField == GRAVITATING_MASS_FIELD)
      host_mask |= enzo::target::kGravMass;
    if (SendField == POTENTIAL_FIELD)
      host_mask |= enzo::target::kPotential;
    if (SendField == ACCELERATION_FIELDS) {
      if (NewOrOld == NEW_AND_OLD || NewOrOld == NEW_ONLY)
        host_mask |= enzo::target::kAccel;
      if (NewOrOld == NEW_AND_OLD || NewOrOld == OLD_ONLY)
        host_mask |= enzo::target::kOldAccel;
    }
    if (host_mask != enzo::target::kNone) {
      this->RequireOnHost(host_mask, enzo::target::AccessMode::kReadOnly);
    }

    index = 0;

    if (NewOrOld == NEW_AND_OLD || NewOrOld == NEW_ONLY) {
      for (field = 0; field < enzo::max(NumberOfBaryonFields, SendField + 1); field++)
        if (field == SendField || SendField == ALL_FIELDS) {
          FORTRAN_NAME(copy3d)(BaryonField[field], &buffer[index], GridDimension, GridDimension + 1,
                               GridDimension + 2, RegionDim, RegionDim + 1, RegionDim + 2, Zero,
                               Zero + 1, Zero + 2, RegionStart, RegionStart + 1, RegionStart + 2);
          index += RegionSize;
        }

      // Send the observed cost for load balancing
      if (NewOrOld == NEW_ONLY && SendField == ALL_FIELDS) {
        for (i = 0; i < MAX_COMPUTE_TIMERS; i++) {
          buffer[index++] = this->ObservedCost[i];
          buffer[index++] = this->EstimatedCost[i];
        }
      }
    }

    if (NewOrOld == NEW_AND_OLD || NewOrOld == OLD_ONLY)
      for (field = 0; field < enzo::max(NumberOfBaryonFields, SendField + 1); field++)
        if (field == SendField || SendField == ALL_FIELDS) {
          FORTRAN_NAME(copy3d)(OldBaryonField[field], &buffer[index], GridDimension,
                               GridDimension + 1, GridDimension + 2, RegionDim, RegionDim + 1,
                               RegionDim + 2, Zero, Zero + 1, Zero + 2, RegionStart,
                               RegionStart + 1, RegionStart + 2);
          index += RegionSize;
        }

    if (enzo::hydro::is_mhd_ct(HydroMethod) && SendField == ALL_FIELDS) {
      if (NewOrOld == NEW_AND_OLD || NewOrOld == NEW_ONLY) {
        for (field = 0; field < 3; field++) {
          FORTRAN_NAME(copy3d)(MagneticField[field], &buffer[index], &MagneticDims[field][0],
                               &MagneticDims[field][1], &MagneticDims[field][2],
                               &MHDRegionDim[field][0], &MHDRegionDim[field][1],
                               &MHDRegionDim[field][2], Zero, Zero + 1, Zero + 2, RegionStart,
                               RegionStart + 1, RegionStart + 2);
          index += MHDRegionSize[field];
        }
      }

      if (NewOrOld == NEW_AND_OLD || NewOrOld == OLD_ONLY) {
        for (field = 0; field < 3; field++) {
          FORTRAN_NAME(copy3d)(OldMagneticField[field], &buffer[index], &MagneticDims[field][0],
                               &MagneticDims[field][1], &MagneticDims[field][2],
                               &MHDRegionDim[field][0], &MHDRegionDim[field][1],
                               &MHDRegionDim[field][2], Zero, Zero + 1, Zero + 2, RegionStart,
                               RegionStart + 1, RegionStart + 2);
          index += MHDRegionSize[field];
        }
      }  //new and old or old only
    }  // if(UseMHDCT && SendField == ALL_FIELDS)

    if (SendField == GRAVITATING_MASS_FIELD_PARTICLES)
      FORTRAN_NAME(copy3d)(
          GravitatingMassFieldParticles, buffer, GravitatingMassFieldParticlesDimension,
          GravitatingMassFieldParticlesDimension + 1, GravitatingMassFieldParticlesDimension + 2,
          RegionDim, RegionDim + 1, RegionDim + 2, Zero, Zero + 1, Zero + 2, RegionStart,
          RegionStart + 1, RegionStart + 2);

    if (SendField == GRAVITATING_MASS_FIELD)
      FORTRAN_NAME(copy3d)(GravitatingMassField, buffer, GravitatingMassFieldDimension,
                           GravitatingMassFieldDimension + 1, GravitatingMassFieldDimension + 2,
                           RegionDim, RegionDim + 1, RegionDim + 2, Zero, Zero + 1, Zero + 2,
                           RegionStart, RegionStart + 1, RegionStart + 2);

    if (SendField == POTENTIAL_FIELD)
      FORTRAN_NAME(copy3d)(PotentialField, buffer, GravitatingMassFieldDimension,
                           GravitatingMassFieldDimension + 1, GravitatingMassFieldDimension + 2,
                           RegionDim, RegionDim + 1, RegionDim + 2, Zero, Zero + 1, Zero + 2,
                           RegionStart, RegionStart + 1, RegionStart + 2);

    if (SendField == ACCELERATION_FIELDS) {
      if (NewOrOld == NEW_AND_OLD || NewOrOld == NEW_ONLY) {
        for (dim = 0; dim < GridRank; dim++) {
          if (AccelerationField[dim] == NULL) {
            ENZO_VFAIL("CommunicationSendRegion: AccelerationField[{}] is NULL.\n", dim)
          }
          FORTRAN_NAME(copy3d)(AccelerationField[dim], &buffer[index], GridDimension,
                               GridDimension + 1, GridDimension + 2, RegionDim, RegionDim + 1,
                               RegionDim + 2, Zero, Zero + 1, Zero + 2, RegionStart,
                               RegionStart + 1, RegionStart + 2);
          index += RegionSize;
        }
      }
      if (NewOrOld == NEW_AND_OLD || NewOrOld == OLD_ONLY) {
        for (dim = 0; dim < GridRank; dim++) {
          Real *old_acc = (OldAccelerationField[dim] != NULL) ? OldAccelerationField[dim]
                                                              : AccelerationField[dim];
          if (old_acc == NULL) {
            ENZO_VFAIL("CommunicationSendRegion: OldAccelerationField[{}] is NULL.\n", dim)
          }
          FORTRAN_NAME(copy3d)(old_acc, &buffer[index], GridDimension, GridDimension + 1,
                               GridDimension + 2, RegionDim, RegionDim + 1, RegionDim + 2, Zero,
                               Zero + 1, Zero + 2, RegionStart, RegionStart + 1, RegionStart + 2);
          index += RegionSize;
        }
      }
    }
  }

  /* Send buffer */

  /* Only send if processor numbers are not identical */

  if (ProcessorNumber != ToProcessor) {
#ifdef MPI_INSTRUMENTATION
    starttime = MPI_Wtime();
#endif

    //    fprintf(stderr, "P(%" ISYM ") communication for %" ISYM " floats from %" ISYM " to %" ISYM " (phase %" ISYM ")\n",
    //    	    MyProcessorNumber, TransferSize, ProcessorNumber,
    //    	    ToProcessor, CommunicationDirection);

    /* Send the data if on send processor, but leave buffer until the data
       has been transfered out. */

    if (MyProcessorNumber == ProcessorNumber) {
#ifdef MPI_INSTRUMENTATION
      if (traceMPI)
        enzo::print(tracePtr, "CSR Sending {} floats from {} to {}\n", TransferSize,
                    MyProcessorNumber, ToProcessor);
#endif
      CommunicationBufferedSend(buffer, TransferSize, DataType, ToProcessor, MPI_SENDREGION_TAG,
                                MPI_COMM_WORLD, BUFFER_IN_PLACE);
    }

    if (MyProcessorNumber == ToProcessor) {
      //      fprintf(stderr, "Waiting for %" ISYM " floats at %" ISYM " from %" ISYM "\n", TransferSize,
      //	      MyProcessorNumber, ProcessorNumber);

      /* Post the receive message without waiting for the message to
	 be received.  When the data arrives, this will be called again
	 in (the real) receive mode. */

      if (CommunicationDirection == COMMUNICATION_POST_RECEIVE) {
        MPI_Request req = MPI_REQUEST_NULL;
        MPI_Irecv(buffer, TransferSize, DataType, ProcessorNumber, MPI_SENDREGION_TAG,
                  MPI_COMM_WORLD, &req);
        enzo::mpi::ExchangeContext::global().commit_staged_receive(
            req, enzo::mpi::SendRecvSlab::from_typed(buffer), CommunicationReceiveCurrentDependsOn);
      }

    }  // ENDIF ToProcessor

#ifdef MPI_INSTRUMENTATION
    endtime = MPI_Wtime();
    timer[5] += endtime - starttime;
    counter[5]++;
    timer[6] += double(TransferSize);
    RecvComm += endtime - starttime;
    CommunicationTime += endtime - starttime;
#endif /* MPI_INSTRUMENTATION */

  }  // ENDIF different processors

  /* If this is the to processor, and we're either in send-receive mode
     or receive mode, then unpack the data. */

  if (MyProcessorNumber == ToProcessor &&
      (CommunicationDirection == COMMUNICATION_SEND_RECEIVE ||
       CommunicationDirection == COMMUNICATION_RECEIVE ||
       (CommunicationDirection == COMMUNICATION_SEND && ProcessorNumber == ToProcessor))) {
    //    if (ToProcessor != ProcessorNumber)
    //      fprintf(stderr, "Received %" ISYM " floats at %" ISYM " from %" ISYM "\n", TransferSize,
    //	      MyProcessorNumber, ProcessorNumber);

    index = 0;

    if (NewOrOld == NEW_AND_OLD || NewOrOld == NEW_ONLY) {
      for (field = 0; field < enzo::max(NumberOfBaryonFields, SendField + 1); field++)
        if (field == SendField || SendField == ALL_FIELDS) {
          ToGrid->FreeBaryonFieldSlot(field);
          ToGrid->BaryonField[field] = new Real[RegionSize];
          FORTRAN_NAME(copy3d)(&buffer[index], ToGrid->BaryonField[field], RegionDim, RegionDim + 1,
                               RegionDim + 2, RegionDim, RegionDim + 1, RegionDim + 2, Zero,
                               Zero + 1, Zero + 2, Zero, Zero + 1, Zero + 2);
          index += RegionSize;
        }

      if (NewOrOld == NEW_ONLY && SendField == ALL_FIELDS) {
        for (i = 0; i < MAX_COMPUTE_TIMERS; i++) {
          ToGrid->ObservedCost[i] = buffer[index++];
          ToGrid->EstimatedCost[i] = buffer[index++];
        }
      }
    }

    if (NewOrOld == NEW_AND_OLD || NewOrOld == OLD_ONLY)
      for (field = 0; field < enzo::max(NumberOfBaryonFields, SendField + 1); field++)
        if (field == SendField || SendField == ALL_FIELDS) {
          ToGrid->FreeOldBaryonFieldSlot(field);
          ToGrid->OldBaryonField[field] = new Real[RegionSize];
          FORTRAN_NAME(copy3d)(&buffer[index], ToGrid->OldBaryonField[field], RegionDim,
                               RegionDim + 1, RegionDim + 2, RegionDim, RegionDim + 1,
                               RegionDim + 2, Zero, Zero + 1, Zero + 2, Zero, Zero + 1, Zero + 2);
          index += RegionSize;
        }

    if (enzo::hydro::is_mhd_ct(HydroMethod) && SendField == ALL_FIELDS) {
      /* send Bf */
      if (NewOrOld == NEW_AND_OLD || NewOrOld == NEW_ONLY) {
        for (field = 0; field < 3; field++) {
          ToGrid->FreeMagneticFieldSlot(field);
          ToGrid->MagneticField[field] = new Real[MHDRegionSize[field]];
          FORTRAN_NAME(copy3d)(&buffer[index], ToGrid->MagneticField[field],
                               &MHDRegionDim[field][0], &MHDRegionDim[field][1],
                               &MHDRegionDim[field][2], &MHDRegionDim[field][0],
                               &MHDRegionDim[field][1], &MHDRegionDim[field][2], Zero, Zero + 1,
                               Zero + 2, Zero, Zero + 1, Zero + 2);
          index += MHDRegionSize[field];
        }
      }

      if (NewOrOld == NEW_AND_OLD || NewOrOld == OLD_ONLY)
        for (field = 0; field < 3; field++) {
          if (OldMagneticField[field] != NULL)
            enzo::print(stderr, "Warning: CommSendRegion: OldMagneticField != NULL");
          ToGrid->FreeOldMagneticFieldSlot(field);
          ToGrid->OldMagneticField[field] = new Real[MHDRegionSize[field]];
          FORTRAN_NAME(copy3d)(&buffer[index], ToGrid->OldMagneticField[field],
                               &MHDRegionDim[field][0], &MHDRegionDim[field][1],
                               &MHDRegionDim[field][2], &MHDRegionDim[field][0],
                               &MHDRegionDim[field][1], &MHDRegionDim[field][2], Zero, Zero + 1,
                               Zero + 2, Zero, Zero + 1, Zero + 2);
          index += MHDRegionSize[field];
        }
    }  // if( UseMHDCT && SendField == ALL_FIELDS )

    if (SendField == GRAVITATING_MASS_FIELD_PARTICLES) {
      ToGrid->ReleaseGravMassParticlesSlab();
      ToGrid->GravitatingMassFieldParticles = new Real[RegionSize];
      FORTRAN_NAME(copy3d)(buffer, ToGrid->GravitatingMassFieldParticles, RegionDim, RegionDim + 1,
                           RegionDim + 2, RegionDim, RegionDim + 1, RegionDim + 2, Zero, Zero + 1,
                           Zero + 2, Zero, Zero + 1, Zero + 2);
    }

    if (SendField == GRAVITATING_MASS_FIELD) {
      ToGrid->ReleaseGravMassSlab();
      ToGrid->GravitatingMassField = new Real[RegionSize];
      FORTRAN_NAME(copy3d)(buffer, ToGrid->GravitatingMassField, RegionDim, RegionDim + 1,
                           RegionDim + 2, RegionDim, RegionDim + 1, RegionDim + 2, Zero, Zero + 1,
                           Zero + 2, Zero, Zero + 1, Zero + 2);
    }

    if (SendField == POTENTIAL_FIELD) {
      ToGrid->ReleasePotentialSlab();
      ToGrid->PotentialField = new Real[RegionSize];
      FORTRAN_NAME(copy3d)(buffer, ToGrid->PotentialField, RegionDim, RegionDim + 1, RegionDim + 2,
                           RegionDim, RegionDim + 1, RegionDim + 2, Zero, Zero + 1, Zero + 2, Zero,
                           Zero + 1, Zero + 2);
    }

    if (SendField == ACCELERATION_FIELDS) {
      if (NewOrOld == NEW_AND_OLD || NewOrOld == NEW_ONLY) {
        ToGrid->ReleaseAccelSlab();
        for (dim = 0; dim < GridRank; dim++) {
          ToGrid->AccelerationField[dim] = new Real[RegionSize];
          FORTRAN_NAME(copy3d)(&buffer[index], ToGrid->AccelerationField[dim], RegionDim,
                               RegionDim + 1, RegionDim + 2, RegionDim, RegionDim + 1,
                               RegionDim + 2, Zero, Zero + 1, Zero + 2, Zero, Zero + 1, Zero + 2);
          index += RegionSize;
        }
      }
      if (NewOrOld == NEW_AND_OLD || NewOrOld == OLD_ONLY) {
        ToGrid->ReleaseOldAccelSlab();
        for (dim = 0; dim < GridRank; dim++) {
          ToGrid->OldAccelerationField[dim] = new Real[RegionSize];
          FORTRAN_NAME(copy3d)(&buffer[index], ToGrid->OldAccelerationField[dim], RegionDim,
                               RegionDim + 1, RegionDim + 2, RegionDim, RegionDim + 1,
                               RegionDim + 2, Zero, Zero + 1, Zero + 2, Zero, Zero + 1, Zero + 2);
          index += RegionSize;
        }
      }
    }

    /* Only delete the buffer if we're in receive mode (in send mode
       it will be deleted by CommunicationBufferedSend and if we're in
       post-receive mode then it will be deleted when we get to
       receive-mode). */

    if (CommunicationDirection != COMMUNICATION_RECEIVE) {
      delete[] buffer;
    }

  }  // ENDIF unpack

#endif /* USE_MPI */

  return SUCCESS;
}
