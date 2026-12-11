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
void my_exit(Eint status);

template <typename T>
Eint CommunicationBroadcastValue(T *Value, Eint BroadcastProcessor)
{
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

template <typename T>
Eint CommunicationBroadcastValues(T *Values, Eint Number, Eint BroadcastProcessor)
{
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
template Eint CommunicationBroadcastValue<std::int32_t>(std::int32_t *, Eint);
template Eint CommunicationBroadcastValue<std::int64_t>(std::int64_t *, Eint);
template Eint CommunicationBroadcastValue<float>(float *, Eint);
template Eint CommunicationBroadcastValue<double>(double *, Eint);
template Eint CommunicationBroadcastValue<long double>(long double *, Eint);

template Eint CommunicationBroadcastValues<std::int32_t>(std::int32_t *, Eint, Eint);
template Eint CommunicationBroadcastValues<std::int64_t>(std::int64_t *, Eint, Eint);
template Eint CommunicationBroadcastValues<float>(float *, Eint, Eint);
template Eint CommunicationBroadcastValues<double>(double *, Eint, Eint);
template Eint CommunicationBroadcastValues<long double>(long double *, Eint, Eint);
