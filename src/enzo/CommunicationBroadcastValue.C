/***********************************************************************
/
/  COMMUNICATION ROUTINE: BROADCAST A VALUE FROM ROOT TO OTHERS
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

#include <cstdint>
#include <stdio.h>
#include <string.h>
#include <stdlib.h>

#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "CommunicationUtilities.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "TopGridData.h"
#include "Hierarchy.h"
#include "LevelHierarchy.h"
void my_exit(int status);

/* Broadcast a single scalar value of type T from BroadcastProcessor to all
   MPI ranks on MPI_COMM_WORLD. No-op when NumberOfProcessors == 1 or built
   without MPI. */
template <typename T>
int CommunicationBroadcastValue(T *Value, int BroadcastProcessor) {
  if (NumberOfProcessors == 1)
    return SUCCESS;

#ifdef USE_MPI
#ifdef MPI_INSTRUMENTATION
  starttime = MPI_Wtime();
#endif

  MPI_Datatype DataType = enzo::mpi_type<T>();
  int Count = 1;
  int Root = enzo::mpi_count(BroadcastProcessor);
  int stat = MPI_Bcast(static_cast<void *>(Value), Count, DataType, Root, MPI_COMM_WORLD);
  if (stat != MPI_SUCCESS) {
    ENZO_FAIL("");
  }

#ifdef MPI_INSTRUMENTATION
  endtime = MPI_Wtime();
  timer[15] += endtime - starttime;
  counter[15]++;
  GlobalCommunication += endtime - starttime;
  CommunicationTime += endtime - starttime;
#endif /* MPI_INSTRUMENTATION */
#endif /* USE_MPI */

  return SUCCESS;
}

/* Broadcast an array of Number values of type T from BroadcastProcessor to
   all MPI ranks on MPI_COMM_WORLD. No-op when NumberOfProcessors == 1 or
   built without MPI. */
template <typename T>
int CommunicationBroadcastValues(T *Values, int Number, int BroadcastProcessor) {
  if (NumberOfProcessors == 1)
    return SUCCESS;

#ifdef USE_MPI
#ifdef MPI_INSTRUMENTATION
  starttime = MPI_Wtime();
#endif

  MPI_Datatype DataType = enzo::mpi_type<T>();
  int Count = enzo::mpi_count(Number);
  int Root = enzo::mpi_count(BroadcastProcessor);
  int stat = MPI_Bcast(static_cast<void *>(Values), Count, DataType, Root, MPI_COMM_WORLD);
  if (stat != MPI_SUCCESS) {
    ENZO_FAIL("");
  }

#ifdef MPI_INSTRUMENTATION
  endtime = MPI_Wtime();
  timer[15] += endtime - starttime;
  counter[15]++;
  GlobalCommunication += endtime - starttime;
  CommunicationTime += endtime - starttime;
#endif /* MPI_INSTRUMENTATION */
#endif /* USE_MPI */

  return SUCCESS;
}

// Explicit instantiations for supported precision configurations
template int CommunicationBroadcastValue<std::int32_t>(std::int32_t *, int);
template int CommunicationBroadcastValue<std::int64_t>(std::int64_t *, int);
template int CommunicationBroadcastValue<float>(float *, int);
template int CommunicationBroadcastValue<double>(double *, int);
template int CommunicationBroadcastValue<long double>(long double *, int);

template int CommunicationBroadcastValues<std::int32_t>(std::int32_t *, int, int);
template int CommunicationBroadcastValues<std::int64_t>(std::int64_t *, int, int);
template int CommunicationBroadcastValues<float>(float *, int, int);
template int CommunicationBroadcastValues<double>(double *, int, int);
template int CommunicationBroadcastValues<long double>(long double *, int, int);
