/***********************************************************************
/
/  COMMUNICATION ROUTINES: WRAPPED AND OVERLOADED MPI ROUTINES
/
/  written by: Greg Bryan
/  date:       December, 1997
/  modified1:  June, 2009 by John H. Wise (overloaded routines)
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

#include "EnzoTiming.h"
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

#ifdef MPI_INSTRUMENTATION
#define START_TIMING starttime = MPI_Wtime();
#define END_TIMING                            \
  endtime = MPI_Wtime();                      \
  timer[16] += endtime - starttime;           \
  counter[16]++;                              \
  GlobalCommunication += endtime - starttime; \
  CommunicationTime += endtime - starttime;
#else
#define START_TIMING TIMER_START("Communication");
#define END_TIMING TIMER_STOP("Communication");
#endif

/***********************************************************************
                             MINIMUM VALUE
************************************************************************/

template <typename T>
T CommunicationMinValue(T Value) {
  if (NumberOfProcessors == 1)
    return Value;

  T ReturnValue = Value;
#ifdef USE_MPI
  MPI_Datatype DataType = enzo::mpi_type<T>();
  int Count = 1;

  START_TIMING;
  MPI_Allreduce(&Value, &ReturnValue, Count, DataType, MPI_MIN, MPI_COMM_WORLD);
  END_TIMING;
#endif /* USE_MPI */

  return ReturnValue;
}

/***********************************************************************
                             MAXIMUM VALUE
************************************************************************/

template <typename T>
T CommunicationMaxValue(T Value) {
  if (NumberOfProcessors == 1)
    return Value;

  T ReturnValue = Value;
#ifdef USE_MPI
  MPI_Datatype DataType = enzo::mpi_type<T>();
  int Count = 1;

  START_TIMING;
  MPI_Allreduce(&Value, &ReturnValue, Count, DataType, MPI_MAX, MPI_COMM_WORLD);
  END_TIMING;
#endif /* USE_MPI */

  return ReturnValue;
}

/***********************************************************************
                              SUM VALUES
************************************************************************/

template <typename T>
Eint CommunicationSumValues(T *Values, Eint Number) {
  if (NumberOfProcessors == 1)
    return SUCCESS;

#ifdef USE_MPI
  MPI_Datatype DataType = enzo::mpi_type<T>();
  int Count = enzo::mpi_count(Number);

  T *buffer = new T[Number];
  for (Eint i = 0; i < Number; i++)
    buffer[i] = Values[i];

  START_TIMING;
  MPI_Reduce(buffer, Values, Count, DataType, MPI_SUM, ROOT_PROCESSOR, MPI_COMM_WORLD);
  END_TIMING;

  delete[] buffer;
#endif /* USE_MPI */

  return SUCCESS;
}

/***********************************************************************
                           SUM ALL VALUES
************************************************************************/

template <typename T>
Eint CommunicationAllSumValues(T *Values, Eint Number) {
  if (NumberOfProcessors == 1)
    return SUCCESS;

#ifdef USE_MPI
  MPI_Datatype DataType = enzo::mpi_type<T>();
  int Count = enzo::mpi_count(Number);

  T *buffer = new T[Number];
  for (Eint i = 0; i < Number; i++)
    buffer[i] = Values[i];

  START_TIMING;
  MPI_Allreduce(buffer, Values, Count, DataType, MPI_SUM, MPI_COMM_WORLD);
  END_TIMING;

  delete[] buffer;
#endif /* USE_MPI */

  return SUCCESS;
}

#ifdef USE_MPI
/***********************************************************************
                        GENERAL REDUCE CALL
************************************************************************/

template <typename T>
Eint CommunicationReduceValues(T *Values, Eint Number, MPI_Op ReduceOperation) {
  if (NumberOfProcessors == 1)
    return SUCCESS;

  MPI_Datatype DataType = enzo::mpi_type<T>();
  int Count = enzo::mpi_count(Number);

  T *buffer = new T[Number];
  for (Eint i = 0; i < Number; i++)
    buffer[i] = Values[i];

  START_TIMING;
  MPI_Reduce(buffer, Values, Count, DataType, ReduceOperation, ROOT_PROCESSOR, MPI_COMM_WORLD);
  END_TIMING;

  delete[] buffer;

  return SUCCESS;
}

/***********************************************************************
                        GENERAL ALLREDUCE CALL
************************************************************************/

template <typename T>
Eint CommunicationAllReduceValues(T *Values, Eint Number, MPI_Op ReduceOperation) {
  if (NumberOfProcessors == 1)
    return SUCCESS;

  MPI_Datatype DataType = enzo::mpi_type<T>();
  int Count = enzo::mpi_count(Number);

  T *buffer = new T[Number];
  for (Eint i = 0; i < Number; i++)
    buffer[i] = Values[i];

  START_TIMING;
  MPI_Allreduce(buffer, Values, Count, DataType, ReduceOperation, MPI_COMM_WORLD);
  END_TIMING;

  delete[] buffer;

  return SUCCESS;
}
#endif /* USE_MPI */

// Explicit instantiations for supported precision configurations
template float CommunicationMinValue<float>(float);
template double CommunicationMinValue<double>(double);
template long double CommunicationMinValue<long double>(long double);
template std::int32_t CommunicationMinValue<std::int32_t>(std::int32_t);
template std::int64_t CommunicationMinValue<std::int64_t>(std::int64_t);

template float CommunicationMaxValue<float>(float);
template double CommunicationMaxValue<double>(double);
template long double CommunicationMaxValue<long double>(long double);
template std::int32_t CommunicationMaxValue<std::int32_t>(std::int32_t);
template std::int64_t CommunicationMaxValue<std::int64_t>(std::int64_t);

template Eint CommunicationSumValues<float>(float *, Eint);
template Eint CommunicationSumValues<double>(double *, Eint);
template Eint CommunicationSumValues<long double>(long double *, Eint);
template Eint CommunicationSumValues<std::int32_t>(std::int32_t *, Eint);
template Eint CommunicationSumValues<std::int64_t>(std::int64_t *, Eint);

template Eint CommunicationAllSumValues<float>(float *, Eint);
template Eint CommunicationAllSumValues<double>(double *, Eint);
template Eint CommunicationAllSumValues<long double>(long double *, Eint);
template Eint CommunicationAllSumValues<std::int32_t>(std::int32_t *, Eint);
template Eint CommunicationAllSumValues<std::int64_t>(std::int64_t *, Eint);

#ifdef USE_MPI
template Eint CommunicationReduceValues<float>(float *, Eint, MPI_Op);
template Eint CommunicationReduceValues<double>(double *, Eint, MPI_Op);
template Eint CommunicationReduceValues<long double>(long double *, Eint, MPI_Op);
template Eint CommunicationReduceValues<std::int32_t>(std::int32_t *, Eint, MPI_Op);
template Eint CommunicationReduceValues<std::int64_t>(std::int64_t *, Eint, MPI_Op);

template Eint CommunicationAllReduceValues<float>(float *, Eint, MPI_Op);
template Eint CommunicationAllReduceValues<double>(double *, Eint, MPI_Op);
template Eint CommunicationAllReduceValues<long double>(long double *, Eint, MPI_Op);
template Eint CommunicationAllReduceValues<std::int32_t>(std::int32_t *, Eint, MPI_Op);
template Eint CommunicationAllReduceValues<std::int64_t>(std::int64_t *, Eint, MPI_Op);
#endif /* USE_MPI */

/***********************************************************************
                               BARRIER
************************************************************************/

Eint CommunicationBarrier() {
#ifdef USE_MPI
  MPI_Barrier(MPI_COMM_WORLD);
#endif /* USE_MPI */
  return SUCCESS;
}

/************************************************************************
  Just like grid::CommunicationMethodShouldExit (in Grid.h) but for
  any processor numbers
************************************************************************/

Eint CommunicationShouldExit(Eint FromProc, Eint ToProc) {
  /* Return if neither grid lives on this processor. */

  if (MyProcessorNumber != ToProc && MyProcessorNumber != FromProc)
    return SUCCESS;

  /* If the two grids are on the same processor then return if
       either in post-receive or receive modes to avoid duplicating method
       (i.e. action is only carried out if in send mode (or send-receive)). */

  if (ToProc == FromProc)
    if (CommunicationDirection == COMMUNICATION_POST_RECEIVE ||
        CommunicationDirection == COMMUNICATION_RECEIVE)
      return SUCCESS;

  /* If in send mode then exit if the send grid is not on this processor. */

  if (CommunicationDirection == COMMUNICATION_SEND && MyProcessorNumber != FromProc)
    return SUCCESS;

  /* If in either receive phase then exit if receive grid is not on this 
       processor. */

  if ((CommunicationDirection == COMMUNICATION_RECEIVE ||
       CommunicationDirection == COMMUNICATION_POST_RECEIVE) &&
      MyProcessorNumber != ToProc)
    return SUCCESS;

  return FAIL; /* i.e. method should not exit immediately. */
}
