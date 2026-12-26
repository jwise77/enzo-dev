/***********************************************************************
/
/  COMMUNICATION ROUTINE: RECEIVE FLUXES FROM ANOTHER PROCESSOR
/
/  written by: Greg Bryan
/  date:       December, 1997
/  modified1:
/
/  PURPOSE:
/
************************************************************************/

#ifdef USE_MPI
#include "mpi.h"
#endif /* USE_MPI */

#include <stdio.h>
#include <string.h>
#include <stdlib.h>

#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "TopGridData.h"
#include "Hierarchy.h"
#include "LevelHierarchy.h"
#include "communication.h"
#include "mpi/EnzoMpiExchange.h"
void my_exit(int status);

/* Receive and unpack Left/Right boundary fluxes from FromProc into Fluxes across
   NumberOfFields and Rank dimensions. Under COMMUNICATION_POST_RECEIVE, stages
   an MPI_Irecv into ExchangeContext; under COMMUNICATION_RECEIVE, unpacks the
   completed slab onto host Fluxes (invalidating device flux validity). Cross-rank
   blocking COMMUNICATION_SEND_RECEIVE is disallowed and aborts via ENZO_VFAIL. */
int CommunicationReceiveFluxes(fluxes *Fluxes, int FromProc, int NumberOfFields, int Rank) {
  /* Count space and allocate buffer. */

  int dim1, dim2, field, i, Sizes[MAX_DIMENSION], TempDim;
#ifdef USE_MPI
  int TotalSize = 0;
#endif
  Real *buffer = NULL;
  for (dim1 = 0; dim1 < Rank; dim1++) {
    int size = 1;
    for (dim2 = 0; dim2 < Rank; dim2++) {
      TempDim = (Fluxes->LeftFluxEndGlobalIndex[dim1][dim2] -
                 Fluxes->LeftFluxStartGlobalIndex[dim1][dim2]) +
                1;
      if (dim2 == dim1)
        TempDim = 1;
      size *= TempDim;
    }
    Sizes[dim1] = size;
#ifdef USE_MPI
    TotalSize += 2 * size;
#endif
  }

#ifdef USE_MPI
  if (FromProc != MyProcessorNumber && NumberOfProcessors > 1 &&
      CommunicationDirection == COMMUNICATION_SEND_RECEIVE) {
    ENZO_VFAIL(
        "CommunicationReceiveFluxes (P{} -> P{}): cross-rank blocking "
        "COMMUNICATION_SEND_RECEIVE is retired; use COMMUNICATION_POST_RECEIVE + "
        "COMMUNICATION_SEND + CommunicationReceiveHandler().\n",
        FromProc, MyProcessorNumber);
  }

  TotalSize *= NumberOfFields;
  if (CommunicationDirection == COMMUNICATION_RECEIVE)
    buffer = static_cast<Real *>(enzo::mpi::ExchangeContext::current_receive_buffer());
  else
    buffer = new Real[TotalSize];

  /* Receive into buffer. */

  MPI_Datatype DataType = enzo::mpi_type<Real>();

#ifdef MPI_INSTRUMENTATION
  starttime = MPI_Wtime();
#endif

  int Count = TotalSize;
  int Source = FromProc;

  /* If in post-receive mode, then register the receive buffer to be filled
     when the data actually arrives. */

  if (CommunicationDirection == COMMUNICATION_POST_RECEIVE) {
    MPI_Request req = MPI_REQUEST_NULL;
    MPI_Irecv(buffer, Count, DataType, Source, MPI_FLUX_TAG, MPI_COMM_WORLD, &req);
    enzo::mpi::ExchangeContext::global().commit_staged_receive(
        req, enzo::mpi::SendRecvSlab::from_typed(buffer), CommunicationReceiveCurrentDependsOn);
    return SUCCESS;
  }

#ifdef MPI_INSTRUMENTATION
  endtime = MPI_Wtime();
  timer[12] += endtime - starttime;
  counter[12]++;
  RecvComm += endtime - starttime;
  CommunicationTime += endtime - starttime;
#endif /* MPI_INSTRUMENTATION */

#endif /* USE_MPI */

  /* Unpack buffer */

  RequireFluxesOnHost(Fluxes, enzo::target::AccessMode::kWriteOverwrite);

  int index = 0;
  for (dim1 = 0; dim1 < Rank; dim1++)
    for (field = 0; field < NumberOfFields; field++) {
      for (i = 0; i < Sizes[dim1]; i++)
        Fluxes->LeftFluxes[field][dim1][i] = buffer[index++];
      for (i = 0; i < Sizes[dim1]; i++)
        Fluxes->RightFluxes[field][dim1][i] = buffer[index++];
    }

  Fluxes->FluxHostValid = true;
  Fluxes->FluxDeviceValid = false;

  if (CommunicationDirection != COMMUNICATION_RECEIVE) {
    delete[] buffer;
  }

  return SUCCESS;
}
