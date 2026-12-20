/***********************************************************************
/
/  COMMUNICATION SPECIFIC GLOBAL DATA DECLARATIONS
/
/  written by: Greg Bryan
/  date:       August, 2003
/  modified1:  December, 2026 (dynamic MPI-3 ExchangeContext; static
/              150k/200k global arrays permanently removed)
/
/  PURPOSE:
/    Communication mode flags and buffered-send declarations.
/    Per-receive state lives dynamically in enzo::mpi::ExchangeContext
/    (src/enzo/mpi/EnzoMpiExchange.h).
/
/    This file is dual-purposed:
/        1) read with    DEFINE_STORAGE defined for the (single) definition
/        2) read without DEFINE_STORAGE defined for external linkage
/
************************************************************************/
#ifdef EXTERN
#undef EXTERN
#endif
#ifdef DEFINE_STORAGE
#define EXTERN
#else /* DEFINE_STORAGE */
#define EXTERN extern
#endif

#ifdef USE_MPI
#include "mpi.h"
#endif /* USE_MPI */

/* Set the code for the no dependence for the DependsOn element. */

#define COMMUNICATION_NO_DEPENDENCE -1

EXTERN int CommunicationDirection;

/* Most recent receive dependence index (-1 for no dependence). */

EXTERN int CommunicationReceiveCurrentDependsOn;

/* Current receive count (during POST_RECEIVE) or active slot index (during RECEIVE).
   Marked threadprivate under OpenMP so conflict-free completed receives can be
   unpacked and processed concurrently in enzo::mpi::ExchangeContext. */

EXTERN int CommunicationReceiveIndex;
#ifdef _OPENMP
#pragma omp threadprivate(CommunicationReceiveIndex)
#endif

#ifdef USE_MPI

EXTERN MPI_Errhandler CommunicationErrorHandler;

#ifndef ENZO_COMMUNICATION_BUFFERED_SEND_DECLARED_
#define ENZO_COMMUNICATION_BUFFERED_SEND_DECLARED_
#include <type_traits>

int CommunicationBufferedSend(void *buffer, int size, MPI_Datatype Type, int Target, int Tag,
                              MPI_Comm CommWorld, int BufferSize);
int CommunicationBufferedSendWithDeleter(void *buffer, int size, MPI_Datatype Type, int Target,
                                         int Tag, MPI_Comm CommWorld, int BufferSize,
                                         void (*deleter)(void *));

template <typename T, typename = std::enable_if_t<!std::is_void_v<std::remove_cv_t<T>>>>
inline int CommunicationBufferedSend(T *buffer, int size, MPI_Datatype Type, int Target, int Tag,
                                     MPI_Comm CommWorld, int BufferSize) {
  using NonCvT = std::remove_cv_t<T>;
  void (*del)(void *) = [](void *p) { delete[] static_cast<NonCvT *>(p); };
  return CommunicationBufferedSendWithDeleter(static_cast<void *>(const_cast<NonCvT *>(buffer)),
                                              size, Type, Target, Tag, CommWorld, BufferSize, del);
}
#endif /* ENZO_COMMUNICATION_BUFFERED_SEND_DECLARED_ */

#endif /* USE_MPI */
