#ifndef COMMUNICATION_UTILITIES_DEFINED__
#define COMMUNICATION_UTILITIES_DEFINED__

#ifdef USE_MPI
#include "mpi.h"
#endif /* USE_MPI */
#include "macros_and_parameters.h"
#include "typedefs.h"

template <typename T> T CommunicationMinValue(T Value);
template <typename T> T CommunicationMaxValue(T Value);
template <typename T> Eint CommunicationSumValues(T *Values, Eint Number);
template <typename T> Eint CommunicationAllSumValues(T *Values, Eint Number);

#ifdef USE_MPI
template <typename T> Eint CommunicationReduceValues(T *Values, Eint Number,
                                                       MPI_Op ReduceOperation);
template <typename T> Eint CommunicationAllReduceValues(T *Values, Eint Number,
                                                          MPI_Op ReduceOperation);
#endif /* USE_MPI */

template <typename T> Eint CommunicationBroadcastValue(T *Value, Eint BroadcastProcessor);
template <typename T> Eint CommunicationBroadcastValues(T *Values, Eint Number,
                                                          Eint BroadcastProcessor);

Eint CommunicationBarrier();
Eint CommunicationShouldExit(Eint FromProc, Eint ToProc);

#endif
