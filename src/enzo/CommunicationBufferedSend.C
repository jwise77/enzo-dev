/***********************************************************************
/
/  COMMUNICATION ROUTINE: BUFFERED SEND (BACKED BY ExchangeContext)
/
/  written by: Greg Bryan
/  date:       January, 2001
/  modified1:  December, 2026 (dynamic ExchangeContext send arena)
/
************************************************************************/

#ifdef USE_MPI

#include "mpi.h"
#include <cstring>

#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "mpi/EnzoMpiExchange.h"

int CommunicationBufferPurge(void) {
  return enzo::mpi::ExchangeContext::global().purge_sends();
}

int CommunicationBufferedSendCancel(int Tag) {
  return enzo::mpi::ExchangeContext::global().cancel_sends_by_tag(Tag);
}

/* Post a non-blocking MPI send via ExchangeContext::global(). When BufferSize
   is not BUFFER_IN_PLACE, copies BufferSize bytes into an arena-owned host
   SendRecvSlab; for BUFFER_IN_PLACE, transfers ownership of buffer using the
   caller-supplied deleter (or default char array deletion when null). */
int CommunicationBufferedSendWithDeleter(void *buffer, int size, MPI_Datatype Type, int Target,
                                         int Tag, MPI_Comm CommWorld, int BufferSize,
                                         void (*deleter)(void *)) {
  enzo::mpi::SendRecvSlab slab;
  if (BufferSize != BUFFER_IN_PLACE) {
    const std::size_t bytes = (BufferSize > 0) ? static_cast<std::size_t>(BufferSize) : 0;
    slab = enzo::mpi::SendRecvSlab::alloc_host(bytes);
    if (bytes > 0 && buffer != nullptr) {
      std::memcpy(slab.data(), buffer, bytes);
    }
  } else if (deleter != nullptr) {
    slab = enzo::mpi::SendRecvSlab::from_raw(buffer, 0, deleter);
  } else {
    slab = enzo::mpi::SendRecvSlab::from_typed<char>(static_cast<char *>(buffer));
  }
  return enzo::mpi::ExchangeContext::global().post_send(std::move(slab), size, Type, Target, Tag,
                                                        CommWorld);
}

int CommunicationBufferedSend(void *buffer, int size, MPI_Datatype Type, int Target, int Tag,
                              MPI_Comm CommWorld, int BufferSize) {
  return CommunicationBufferedSendWithDeleter(buffer, size, Type, Target, Tag, CommWorld,
                                              BufferSize, nullptr);
}

#else

#include "macros_and_parameters.h"
#include "typedefs.h"

int CommunicationBufferPurge(void) {
  return SUCCESS;
}

int CommunicationBufferedSendCancel([[maybe_unused]] int Tag) {
  return SUCCESS;
}

#endif /* USE_MPI */
