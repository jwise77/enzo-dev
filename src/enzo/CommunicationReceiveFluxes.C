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
void my_exit(Eint status);

Eint CommunicationReceiveFluxes(fluxes *Fluxes, Eint FromProc, Eint NumberOfFields, Eint Rank) {
  /* Count space and allocate buffer. */

  Eint dim1, dim2, field, i, Sizes[MAX_DIMENSION], TempDim;
#ifdef USE_MPI
  Eint TotalSize = 0;
#endif
  Real *buffer = NULL;
  for (dim1 = 0; dim1 < Rank; dim1++) {
    Eint size = 1;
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

  TotalSize *= NumberOfFields;
  if (CommunicationDirection == COMMUNICATION_RECEIVE)
    buffer = CommunicationReceiveBuffer[CommunicationReceiveIndex];
  else
    buffer = new Real[TotalSize];

  /* Receive into buffer. */

  MPI_Status status;
  MPI_Datatype DataType = (sizeof(Real) == 4) ? MPI_FLOAT : MPI_DOUBLE;

#ifdef MPI_INSTRUMENTATION
  starttime = MPI_Wtime();
#endif

  int Count = TotalSize;
  int Source = FromProc;

  /* If in post-receive mode, then register the receive buffer to be filled
     when the data actually arrives. */

  if (CommunicationDirection == COMMUNICATION_POST_RECEIVE) {
    MPI_Irecv(buffer, Count, DataType, Source, MPI_FLUX_TAG, MPI_COMM_WORLD,
              CommunicationReceiveMPI_Request + CommunicationReceiveIndex);
    CommunicationReceiveBuffer[CommunicationReceiveIndex] = buffer;
    CommunicationReceiveDependsOn[CommunicationReceiveIndex] = CommunicationReceiveCurrentDependsOn;
    CommunicationReceiveIndex++;
    return SUCCESS;
  }

  /* If in send-receive mode, then wait for the data to arrive now. */

  if (CommunicationDirection == COMMUNICATION_SEND_RECEIVE)
    if (MPI_Recv(buffer, Count, DataType, Source, MPI_FLUX_TAG, MPI_COMM_WORLD, &status) !=
        MPI_SUCCESS) {
      ENZO_VFAIL("Proc {} MPI_Recv error {}\n", MyProcessorNumber, status.MPI_ERROR)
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

  Eint index = 0;
  for (dim1 = 0; dim1 < Rank; dim1++)
    for (field = 0; field < NumberOfFields; field++) {
      for (i = 0; i < Sizes[dim1]; i++)
        Fluxes->LeftFluxes[field][dim1][i] = buffer[index++];
      for (i = 0; i < Sizes[dim1]; i++)
        Fluxes->RightFluxes[field][dim1][i] = buffer[index++];
    }

  Fluxes->FluxHostValid = true;
  Fluxes->FluxDeviceValid = false;

  delete[] buffer;

  return SUCCESS;
}
