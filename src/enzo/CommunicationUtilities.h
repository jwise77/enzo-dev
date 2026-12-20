#ifndef COMMUNICATION_UTILITIES_DEFINED__
#define COMMUNICATION_UTILITIES_DEFINED__

#ifdef USE_MPI
#include "mpi.h"
#endif /* USE_MPI */
#include "macros_and_parameters.h"
#include "typedefs.h"

template <typename T>
T CommunicationMinValue(T Value);
template <typename T>
T CommunicationMaxValue(T Value);
template <typename T>
int CommunicationSumValues(T *Values, int Number);
template <typename T>
int CommunicationAllSumValues(T *Values, int Number);

#ifdef USE_MPI
template <typename T>
int CommunicationReduceValues(T *Values, int Number, MPI_Op ReduceOperation);
template <typename T>
int CommunicationAllReduceValues(T *Values, int Number, MPI_Op ReduceOperation);
#endif /* USE_MPI */

template <typename T>
int CommunicationBroadcastValue(T *Value, int BroadcastProcessor);
template <typename T>
int CommunicationBroadcastValues(T *Values, int Number, int BroadcastProcessor);

int CommunicationBarrier();
int CommunicationShouldExit(int FromProc, int ToProc);

#endif
