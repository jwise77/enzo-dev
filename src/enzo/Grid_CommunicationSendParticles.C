/***********************************************************************
/
/  GRID CLASS (SEND PARTICLES FROM REAL GRID TO 'FAKE' (REPLICATED) GRID)
/
/  written by: Greg Bryan
/  date:       December, 1997
/  modified1:  Robert Harkness
/  date:       March, 2004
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
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "communication.h"
#include "CommunicationUtilities.h"
#include "mpi/EnzoMpi.h"
#include "mpi/EnzoMpiExchange.h"

/* function prototypes */

void my_exit(int status);

/* Send particle from this grid to ToGrid on processor ToProcessor, using
   FromNumber particles counting from FromStart.  Place into ToGrid at
   particle number ToStart. If ToStart = -1, then add to end. */

int grid::CommunicationSendParticles(grid *ToGrid, int ToProcessor, int FromStart, int FromNumber,
                                     int ToStart) {
#ifdef USE_MPI
  int i, j, dim, index;

  if (ProcessorNumber != ToProcessor && NumberOfProcessors > 1 &&
      CommunicationDirection == COMMUNICATION_SEND_RECEIVE) {
    ENZO_VFAIL(
        "grid::CommunicationSendParticles (P{} -> P{}): cross-rank blocking "
        "COMMUNICATION_SEND_RECEIVE is retired; use COMMUNICATION_POST_RECEIVE + "
        "COMMUNICATION_SEND + CommunicationReceiveHandler().\n",
        ProcessorNumber, ToProcessor);
  }

  if (CommunicationShouldExit(ProcessorNumber, ToProcessor))
    return SUCCESS;

  //  if (MyProcessorNumber != ProcessorNumber &&
  //      MyProcessorNumber != ToProcessor)
  //    return SUCCESS;

  if (FromNumber == 0)
    return SUCCESS;

  /* Compute size of region to transfer. */

  //  int NumberOfFields = 1+GridRank+NumberOfParticleAttributes;
  //  int RegionSize = FromNumber;
  int TransferSize = FromNumber;

  //  fprintf(stderr, "P(%" ISYM"): sending %" ISYM" from %" ISYM" -> %" ISYM" (%" ISYM" %" ISYM")\n",
  //  	  MyProcessorNumber, FromNumber, ProcessorNumber, ToProcessor,
  //  	  FromStart, ToStart);

  /* Allocate buffer. */

  particle_data *buffer = NULL;
  if (CommunicationDirection == COMMUNICATION_RECEIVE)
    buffer = static_cast<particle_data *>(enzo::mpi::ExchangeContext::current_receive_buffer());
  else
    buffer = new particle_data[TransferSize];

  /* If this is the from processor, pack fields. */

  if (MyProcessorNumber == ProcessorNumber) {
    if (enzo::target::gpu_active()) {
      this->RequireOnHost(enzo::target::kParticles, enzo::target::AccessMode::kReadOnly);
    }
    int FromEnd = FromStart + FromNumber;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) private(index, dim, j)
#endif
    for (i = FromStart; i < FromEnd; i++) {
      index = i - FromStart;
      for (dim = 0; dim < GridRank; dim++) {
        buffer[index].pos[dim] = ParticlePosition[dim][i];
        buffer[index].vel[dim] = ParticleVelocity[dim][i];
      }
      buffer[index].mass = ParticleMass[i];
      buffer[index].id = ParticleNumber[i];
      buffer[index].type = ParticleType[i];
      for (j = 0; j < NumberOfParticleAttributes; j++)
        buffer[index].attribute[j] = ParticleAttribute[j][i];
    }  // ENDFOR particles

  }  // end: if (MyProcessorNumber)

  /* Allocate Number field on destination processor (slab-safe). */

  int NewNumber = FromNumber;
  if (ToStart == -1)
    NewNumber += ToGrid->NumberOfParticles;

  if (MyProcessorNumber == ToProcessor) {
    if (enzo::target::gpu_active() && ToGrid->NumberOfParticles > 0) {
      ToGrid->RequireOnHost(enzo::target::kParticles, enzo::target::AccessMode::kReadWrite);
    }

    if (ToStart == -1) {
      ToGrid->EnsureParticleSlabCapacity(NewNumber, false);
      ToStart = ToGrid->NumberOfParticles;
    } else if (ToGrid->ParticleNumber == NULL) {
      ToGrid->AllocateNewParticles(NewNumber);
      if (ToStart > 0) {
        ENZO_VFAIL("Unallocated Number, yet FromStart = {}\n", FromStart)
      }
    }

  }  // end: if (MyProcessorNumber == ToProcessor)

  ToGrid->NumberOfParticles = enzo::max(NewNumber, ToGrid->NumberOfParticles);
  if (MyProcessorNumber == ToProcessor) {
    ToGrid->MarkNewStarScanDirty();
    ToGrid->MarkStarParticlesDirty();
  }

  /* Send buffer. */

  /* only send if processor numbers are not identical */

  if (ProcessorNumber != ToProcessor) {
    int Count = TransferSize;
    int Source = ProcessorNumber;
    int Dest = ToProcessor;
    const MPI_Datatype ParticleDataType = enzo::mpi::contiguous_type<particle_data>();

#ifdef MPI_INSTRUMENTATION
    starttime = MPI_Wtime();
#endif

    if (MyProcessorNumber == ProcessorNumber)
      CommunicationBufferedSend(buffer, Count, ParticleDataType, Dest, MPI_SENDPART_TAG,
                                MPI_COMM_WORLD, BUFFER_IN_PLACE);

    if (MyProcessorNumber == ToProcessor) {
      if (CommunicationDirection == COMMUNICATION_POST_RECEIVE) {
        MPI_Request req = MPI_REQUEST_NULL;
        MPI_Irecv(buffer, Count, ParticleDataType, Source, MPI_SENDPART_TAG, MPI_COMM_WORLD, &req);
        grid *self = this;
        enzo::mpi::post_grid_receive(
            req, enzo::mpi::SendRecvSlab::from_typed(buffer), self, ToGrid, 14,
            /*parallel_safe=*/false,
            [self, ToGrid, FromStart, FromNumber, ToStart](fluxes **[], int[],
                                                           TopGridData *) -> int {
              return self->CommunicationSendParticles(ToGrid, MyProcessorNumber, FromStart,
                                                      FromNumber, ToStart);
            });
      }

    }  // ENDIF (MyProcessorNumber == ToProcessor)

#ifdef MPI_INSTRUMENTATION
    endtime = MPI_Wtime();
    timer[7] += endtime - starttime;
    counter[7]++;
    RecvComm += endtime - starttime;
    CommunicationTime += endtime - starttime;
#endif /* MPI_INSTRUMENTATION */

  }  // end: if (ProcessorNumber != ToProcessor)

  /* If this is the to processor, unpack fields. */

  if (MyProcessorNumber == ToProcessor &&
      (CommunicationDirection == COMMUNICATION_SEND_RECEIVE ||
       CommunicationDirection == COMMUNICATION_RECEIVE ||
       (CommunicationDirection == COMMUNICATION_SEND && ProcessorNumber == ToProcessor))) {
    int ToEnd = ToStart + FromNumber;

#ifdef _OPENMP
#pragma omp parallel private(dim, j)
    {
#pragma omp for schedule(static) private(index)
#endif
      for (i = ToStart; i < ToEnd; i++) {
        index = i - ToStart;
        ToGrid->ParticleMass[i] = buffer[index].mass;
        ToGrid->ParticleType[i] = buffer[index].type;
        ToGrid->ParticleNumber[i] = buffer[index].id;
      }

      for (dim = 0; dim < GridRank; dim++) {
#ifdef _OPENMP
#pragma omp for schedule(static) private(index)
#endif
        for (i = ToStart; i < ToEnd; i++) {
          index = i - ToStart;
          ToGrid->ParticlePosition[dim][i] = buffer[index].pos[dim];
          ToGrid->ParticleVelocity[dim][i] = buffer[index].vel[dim];
        }
      }

      for (j = 0; j < NumberOfParticleAttributes; j++) {
#ifdef _OPENMP
#pragma omp for schedule(static) private(index)
#endif
        for (i = ToStart; i < ToEnd; i++) {
          index = i - ToStart;
          ToGrid->ParticleAttribute[j][i] = buffer[index].attribute[j];
        }
      }
#ifdef _OPENMP
    }  // END parallel
#endif

    /* Only delete the buffer if we're in receive mode (in send mode
       it will be deleted by CommunicationBufferedSend and if we're in
       post-receive mode then it will be deleted when we get to
       receive-mode). */

    enzo::mpi::delete_if_not_receive(buffer);
    ToGrid->MarkHostDirty(enzo::target::FieldGroupIndex::kParticles);

  }  // end: if (MyProcessorNumber...)

#endif /* USE_MPI */
  return SUCCESS;
}
