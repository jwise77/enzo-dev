/***********************************************************************
/
/  GRID CLASS (SEND STARS FROM REAL GRID TO 'FAKE' (REPLICATED) GRID)
/
/  written by: John Wise
/  date:       March, 2009
/  modified1:
/
/  NOTES:  Adapted from grid::CommunicationSendParticles().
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
#include "Star.h"
#include "communication.h"
#include "CommunicationUtilities.h"
#include "mpi/EnzoMpi.h"
#include "mpi/EnzoMpiExchange.h"

/* function prototypes */

Star *StarBufferToList(StarBuffer *buffer, int n);
void InsertStarAfter(Star *&Node, Star *&NewNode);
void DeleteStarList(Star *&Node);

/* Send particle from this grid to ToGrid on processor ToProcessor, using
   FromNumber particles counting from FromStart.  Place into ToGrid at
   particle number ToStart. If ToStart = -1, then add to end. */

int grid::CommunicationSendStars(grid *ToGrid, int ToProcessor) {
  int TransferSize;
  StarBuffer *buffer = NULL;
  Star *RecvStars = NULL;
  Star *cstar;

  if (CommunicationShouldExit(ProcessorNumber, ToProcessor))
    return SUCCESS;

  if (NumberOfStars == 0)
    return SUCCESS;

  /* Allocate buffer in ToProcessor.  This is automatically done in
     StarListToBuffer in the local processor. */

  TransferSize = this->NumberOfStars;
#ifdef USE_MPI
  if (CommunicationDirection == COMMUNICATION_RECEIVE)
    buffer = static_cast<StarBuffer *>(enzo::mpi::ExchangeContext::current_receive_buffer());
  else
#endif
    buffer = new StarBuffer[TransferSize];

  /* If this is the from processor, pack fields and delete stars. */

  if (MyProcessorNumber == ProcessorNumber) {
    this->Stars->StarListToBuffer(buffer, this->NumberOfStars);
    DeleteStarList(this->Stars);
  }

  /* Send buffer. */

#ifdef USE_MPI

  /* only send if processor numbers are not identical */

  if (ProcessorNumber != ToProcessor) {
    const MPI_Datatype MPI_STAR = enzo::mpi::contiguous_type<StarBuffer>();

    MPI_Status status;
    int Count = TransferSize;
    int Source = ProcessorNumber;
    int Dest = ToProcessor;

#ifdef MPI_INSTRUMENTATION
    starttime = MPI_Wtime();
#endif
    if (MyProcessorNumber == ProcessorNumber)
      CommunicationBufferedSend(buffer, Count, MPI_STAR, Dest, MPI_SENDSTAR_TAG, MPI_COMM_WORLD,
                                BUFFER_IN_PLACE);

    if (MyProcessorNumber == ToProcessor) {
      if (CommunicationDirection == COMMUNICATION_POST_RECEIVE) {
        MPI_Request req = MPI_REQUEST_NULL;
        MPI_Irecv(buffer, Count, MPI_STAR, Source, MPI_SENDSTAR_TAG, MPI_COMM_WORLD, &req);
        grid *self = this;
        enzo::mpi::post_grid_receive(
            req, enzo::mpi::SendRecvSlab::from_typed(buffer), self, ToGrid, 18,
            /*parallel_safe=*/false, [self, ToGrid](fluxes **[], int[], TopGridData *) -> int {
              return self->CommunicationSendStars(ToGrid, MyProcessorNumber);
            });
      }

      if (CommunicationDirection == COMMUNICATION_SEND_RECEIVE)
        MPI_Recv(buffer, Count, MPI_STAR, Source, MPI_SENDSTAR_TAG, MPI_COMM_WORLD, &status);

    }  // ENDIF MyProcessorNumber == ToProcessor

#ifdef MPI_INSTRUMENTATION
    /* Zhiling Lan's instrumented part */
    endtime = MPI_Wtime();
    timer[7] += endtime - starttime;
    counter[7]++;
    timer[8] += double(TransferSize);
    timer[28] += double(TransferSize * TransferSize);
    timer[27] += (endtime - starttime) * (endtime - starttime);
#endif /* MPI_INSTRUMENTATION */

  }  // end: if (ProcessorNumber != ToProcessor)

#endif /* USE_MPI */

  /* If this is the to processor, unpack fields. */

  if (MyProcessorNumber == ToProcessor && (CommunicationDirection == COMMUNICATION_SEND_RECEIVE ||
                                           CommunicationDirection == COMMUNICATION_RECEIVE)) {
    RecvStars = StarBufferToList(buffer, TransferSize);
    InsertStarAfter(ToGrid->Stars, RecvStars);
    ToGrid->MarkStarParticlesDirty();
    for (cstar = ToGrid->Stars; cstar; cstar = cstar->NextStar)
      cstar->CurrentGrid = ToGrid;
    enzo::mpi::delete_if_not_receive(buffer);

  }  // end: if (MyProcessorNumber...)

  return SUCCESS;
}
