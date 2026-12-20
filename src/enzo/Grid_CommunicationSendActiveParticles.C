/***********************************************************************
/
/  GRID CLASS (SEND ACTIVE PARTICLES FROM REAL GRID TO 'FAKE'
/              (REPLICATED) GRID)
/
/  written by: John Wise
/  date:       March, 2009
/  modified1:  John Wise -- re-purposed for active particles
/  date:       December, 2011
/  modified2:  Stephen Skory -- fixed several big errors
/  date:       Sept, 2012
/  modified3:  December, 2026 (single-message MPI-3 Improbe/Imrecv via
/              ExchangeContext; removes 2-message handshake and tag wrap)
/
************************************************************************/

#include "preincludes.h"
#include <cstring>
#include <vector>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "communication.h"
#include "CommunicationUtilities.h"
#include "ActiveParticle.h"
#include "mpi/EnzoMpiExchange.h"

int grid::CommunicationSendActiveParticles(grid *ToGrid, int ToProcessor, bool DeleteParticles) {
  if (CommunicationShouldExit(ProcessorNumber, ToProcessor))
    return SUCCESS;

  if (NumberOfActiveParticles == 0)
    return SUCCESS;

  /* Serial or local same-processor case */

  if (NumberOfProcessors == 1 || ProcessorNumber == ToProcessor) {
    if (MyProcessorNumber == ProcessorNumber && ToGrid != this &&
        (CommunicationDirection == COMMUNICATION_SEND ||
         CommunicationDirection == COMMUNICATION_SEND_RECEIVE)) {
      ToGrid->AddActiveParticles(this->ActiveParticles, 0, this->ActiveParticles.size());
      if (DeleteParticles == true) {
        this->DeleteActiveParticles();
      }
    }
    return SUCCESS;
  }

#ifdef USE_MPI
  if (EnabledActiveParticlesCount <= 0)
    return SUCCESS;

  /* Single-message layout: [n_type_0, byte_size_0, n_type_1, byte_size_1, ... | payloads...].
     Matched-probe receives (MPI_Improbe/MPI_Imrecv) size each message dynamically with zero
     header round-trip and zero tag wraparound. */
  const int header_ints = 2 * EnabledActiveParticlesCount;
  const std::size_t header_bytes = static_cast<std::size_t>(header_ints) * sizeof(int);
  const int Source = static_cast<int>(ProcessorNumber);
  const int Dest = static_cast<int>(ToProcessor);

  /* POST_RECEIVE: register a matched-probe FIFO receive. */
  if (CommunicationDirection == COMMUNICATION_POST_RECEIVE) {
    if (MyProcessorNumber == ToProcessor) {
      grid *self = this;
      enzo::mpi::ReceiveMeta meta;
      meta.grid_one = self;
      meta.grid_two = ToGrid;
      meta.depends_on = CommunicationReceiveCurrentDependsOn;
      meta.call_type = 22;
      meta.parallel_safe = false;
      meta.callback = [self, ToGrid](fluxes **[], int[], TopGridData *) -> int {
        return self->CommunicationSendActiveParticles(ToGrid, MyProcessorNumber);
      };
      enzo::mpi::ExchangeContext::global().post_mprobe_receive(Source, MPI_SENDAP_TAG,
                                                               MPI_COMM_WORLD, std::move(meta));
    }
    return SUCCESS;
  }

  /* Sender path (COMMUNICATION_SEND or COMMUNICATION_SEND_RECEIVE). */
  if (MyProcessorNumber == ProcessorNumber &&
      (CommunicationDirection == COMMUNICATION_SEND ||
       CommunicationDirection == COMMUNICATION_SEND_RECEIVE)) {
    std::vector<int> type_header(static_cast<std::size_t>(header_ints), 0);
    std::vector<ActiveParticleList<ActiveParticleType>> per_type_lists(
        static_cast<std::size_t>(EnabledActiveParticlesCount));

    std::size_t total_payload_bytes = 0;
    for (int type = 0; type < EnabledActiveParticlesCount; type++) {
      ActiveParticleType_info *ap_info = EnabledActiveParticles[type];
      auto &send_list = per_type_lists[static_cast<std::size_t>(type)];
      for (int i = 0; i < NumberOfActiveParticles; i++) {
        if (ActiveParticles[i]->ReturnType() == type) {
          send_list.copy_and_insert(*ActiveParticles[i]);
          send_list[send_list.size() - 1]->SetGridID(ToGrid->GetGridID());
        }
      }
      const int n_type = send_list.size();
      const int byte_size = (n_type > 0) ? ap_info->ReturnListBufferSize(send_list, n_type) : 0;
      type_header[static_cast<std::size_t>(2 * type)] = n_type;
      type_header[static_cast<std::size_t>(2 * type + 1)] = byte_size;
      if (byte_size > 0) {
        total_payload_bytes += static_cast<std::size_t>(byte_size);
      }
    }

    const std::size_t total_msg_bytes = header_bytes + total_payload_bytes;
    char *msg = new char[total_msg_bytes];
    std::memcpy(msg, type_header.data(), header_bytes);
    std::size_t offset = header_bytes;
    for (int type = 0; type < EnabledActiveParticlesCount; type++) {
      ActiveParticleType_info *ap_info = EnabledActiveParticles[type];
      auto &send_list = per_type_lists[static_cast<std::size_t>(type)];
      const int n_type = send_list.size();
      const int byte_size = type_header[static_cast<std::size_t>(2 * type + 1)];
      if (n_type <= 0 || byte_size <= 0)
        continue;
      ap_info->FillBuffer(send_list, n_type, msg + offset);
      offset += static_cast<std::size_t>(byte_size);
    }

#ifdef MPI_INSTRUMENTATION
    starttime = MPI_Wtime();
#endif
    CommunicationBufferedSend(msg, enzo::mpi_count(total_msg_bytes), MPI_BYTE, Dest, MPI_SENDAP_TAG,
                              MPI_COMM_WORLD, BUFFER_IN_PLACE);
#ifdef MPI_INSTRUMENTATION
    endtime = MPI_Wtime();
    timer[7] += endtime - starttime;
    counter[7]++;
    timer[8] += double(total_msg_bytes);
    timer[28] += double(total_msg_bytes * total_msg_bytes);
    timer[27] += (endtime - starttime) * (endtime - starttime);
#endif

    if (DeleteParticles == true) {
      this->DeleteActiveParticles();
    }
    return SUCCESS;
  }

  /* Receiver path (COMMUNICATION_RECEIVE or COMMUNICATION_SEND_RECEIVE). */
  if (MyProcessorNumber == ToProcessor && (CommunicationDirection == COMMUNICATION_RECEIVE ||
                                           CommunicationDirection == COMMUNICATION_SEND_RECEIVE)) {
    char *msg = nullptr;
    std::size_t msg_bytes = 0;
    bool owns_msg = false;

    if (CommunicationDirection == COMMUNICATION_RECEIVE) {
      msg = static_cast<char *>(enzo::mpi::ExchangeContext::current_receive_buffer());
      msg_bytes = enzo::mpi::ExchangeContext::current_receive_bytes();
    } else {
      MPI_Message mpi_msg = MPI_MESSAGE_NULL;
      MPI_Status status;
      MPI_Mprobe(Source, MPI_SENDAP_TAG, MPI_COMM_WORLD, &mpi_msg, &status);
      int nbytes = 0;
      MPI_Get_count(&status, MPI_BYTE, &nbytes);
      msg_bytes = (nbytes > 0) ? static_cast<std::size_t>(nbytes) : 0;
      msg = (msg_bytes > 0) ? new char[msg_bytes] : nullptr;
      owns_msg = true;
      MPI_Mrecv(msg, nbytes, MPI_BYTE, &mpi_msg, &status);
    }

    if (msg == nullptr || msg_bytes < header_bytes) {
      if (owns_msg) {
        delete[] msg;
      }
      ENZO_FAIL("CommunicationSendActiveParticles: truncated matched-probe message.\n");
    }

    std::vector<int> type_header(static_cast<std::size_t>(header_ints), 0);
    std::memcpy(type_header.data(), msg, header_bytes);

    /* Preserve any active particles already stored on ToGrid (e.g. CombineGrids),
       while resetting replicated metadata counts for MoveGrid (where ActiveParticles is empty). */
    ToGrid->NumberOfActiveParticles = ToGrid->ActiveParticles.size();

    std::size_t offset = header_bytes;
    for (int type = 0; type < EnabledActiveParticlesCount; type++) {
      const int n_type = type_header[static_cast<std::size_t>(2 * type)];
      const int byte_size = type_header[static_cast<std::size_t>(2 * type + 1)];
      if (n_type <= 0 || byte_size <= 0)
        continue;

      ActiveParticleType_info *ap_info = EnabledActiveParticles[type];
      ActiveParticleList<ActiveParticleType> NewParticles;
      ap_info->UnpackBuffer(msg + offset, 0, NewParticles, n_type);
      for (int i = 0; i < n_type; i++) {
        NewParticles[i]->AssignCurrentGrid(ToGrid);
      }
      ToGrid->AddActiveParticles(NewParticles, 0, n_type);
      offset += static_cast<std::size_t>(byte_size);
    }

    if (owns_msg) {
      delete[] msg;
    }
  }

#endif /* USE_MPI */
  return SUCCESS;
}
