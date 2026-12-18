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
/
/  NOTES:  Adapted from grid::CommunicationSendParticles().
/
************************************************************************/

#ifdef USE_MPI
#endif /* USE_MPI */

#include "preincludes.h"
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

#ifdef USE_MPI
Eint CommunicationBufferedSend(void *buffer, Eint size, MPI_Datatype Type, Eint Target, Eint Tag,
                               MPI_Comm CommWorld, Eint BufferSize);
#endif /* USE_MPI */

/* Send active particle from this grid to ToGrid on processor
   ToProcessor, using FromNumber particles counting from FromStart.
*/

Eint grid::CommunicationSendActiveParticles(grid *ToGrid, Eint ToProcessor, bool DeleteParticles) {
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

  /* Header layout: [payload_tag, n_type_0, byte_size_0, n_type_1, byte_size_1, ...].
     All non-empty enabled types are packed into a single contiguous payload message
     tagged with a monotonic per-sender payload_tag so out-of-order receives from the
     same source rank can never collide. */
  const Eint header_len = 1 + 2 * EnabledActiveParticlesCount;
  const int Source = static_cast<int>(ProcessorNumber);
  const int Dest = static_cast<int>(ToProcessor);

  /* POST_RECEIVE: post a single non-blocking receive for the header. */
  if (CommunicationDirection == COMMUNICATION_POST_RECEIVE) {
    if (MyProcessorNumber == ToProcessor) {
      Eint *type_header = new Eint[header_len]();
      MPI_Irecv(type_header, enzo::mpi_count(header_len), enzo::mpi_type<Eint>(), Source,
                MPI_SENDAP_TAG, MPI_COMM_WORLD,
                CommunicationReceiveMPI_Request + CommunicationReceiveIndex);

      CommunicationReceiveGridOne[CommunicationReceiveIndex] = this;
      CommunicationReceiveGridTwo[CommunicationReceiveIndex] = ToGrid;
      CommunicationReceiveCallType[CommunicationReceiveIndex] = 22;
      CommunicationReceiveBuffer[CommunicationReceiveIndex] = reinterpret_cast<Real *>(type_header);
      CommunicationReceiveDependsOn[CommunicationReceiveIndex] =
          CommunicationReceiveCurrentDependsOn;
      CommunicationReceiveIndex++;
    }
    return SUCCESS;
  }

  /* Sender path (COMMUNICATION_SEND or COMMUNICATION_SEND_RECEIVE). */
  if (MyProcessorNumber == ProcessorNumber &&
      (CommunicationDirection == COMMUNICATION_SEND ||
       CommunicationDirection == COMMUNICATION_SEND_RECEIVE)) {
    static Eint payload_seq = 0;
    const Eint payload_tag = MPI_SENDAP_TAG + 1 + (payload_seq % 10000);
    payload_seq = (payload_seq + 1) % 10000;

    Eint *type_header = new Eint[header_len]();
    type_header[0] = payload_tag;
    std::vector<ActiveParticleList<ActiveParticleType>> per_type_lists(
        static_cast<std::size_t>(EnabledActiveParticlesCount));

    Eint total_bytes = 0;
    for (Eint type = 0; type < EnabledActiveParticlesCount; type++) {
      ActiveParticleType_info *ap_info = EnabledActiveParticles[type];
      auto &send_list = per_type_lists[static_cast<std::size_t>(type)];
      for (Eint i = 0; i < NumberOfActiveParticles; i++) {
        if (ActiveParticles[i]->ReturnType() == type) {
          send_list.copy_and_insert(*ActiveParticles[i]);
          send_list[send_list.size() - 1]->SetGridID(ToGrid->GetGridID());
        }
      }
      const Eint n_type = send_list.size();
      const Eint byte_size = (n_type > 0) ? ap_info->ReturnListBufferSize(send_list, n_type) : 0;
      type_header[1 + 2 * type] = n_type;
      type_header[1 + 2 * type + 1] = byte_size;
      total_bytes += byte_size;
    }

    /* Send header (ownership transferred to CommunicationBufferedSend via BUFFER_IN_PLACE). */
    CommunicationBufferedSend(type_header, header_len, enzo::mpi_type<Eint>(), Dest, MPI_SENDAP_TAG,
                              MPI_COMM_WORLD, BUFFER_IN_PLACE);

    /* Pack all non-empty types into one contiguous payload message with unique payload_tag. */
    if (total_bytes > 0) {
      char *buffer = new char[total_bytes];
      Eint offset = 0;
      for (Eint type = 0; type < EnabledActiveParticlesCount; type++) {
        ActiveParticleType_info *ap_info = EnabledActiveParticles[type];
        auto &send_list = per_type_lists[static_cast<std::size_t>(type)];
        const Eint n_type = send_list.size();
        const Eint byte_size = type_header[1 + 2 * type + 1];
        if (n_type <= 0 || byte_size <= 0)
          continue;
        ap_info->FillBuffer(send_list, n_type, buffer + offset);
        offset += byte_size;
      }
#ifdef MPI_INSTRUMENTATION
      starttime = MPI_Wtime();
#endif
      CommunicationBufferedSend(buffer, total_bytes, MPI_PACKED, Dest, payload_tag, MPI_COMM_WORLD,
                                BUFFER_IN_PLACE);
#ifdef MPI_INSTRUMENTATION
      endtime = MPI_Wtime();
      timer[7] += endtime - starttime;
      counter[7]++;
      timer[8] += double(total_bytes);
      timer[28] += double(total_bytes * total_bytes);
      timer[27] += (endtime - starttime) * (endtime - starttime);
#endif
    }

    /* Clean up source active particles once all types have been packed and sent. */
    if (DeleteParticles == true) {
      this->DeleteActiveParticles();
    }
    return SUCCESS;
  }

  /* Receiver path (COMMUNICATION_RECEIVE or COMMUNICATION_SEND_RECEIVE). */
  if (MyProcessorNumber == ToProcessor && (CommunicationDirection == COMMUNICATION_RECEIVE ||
                                           CommunicationDirection == COMMUNICATION_SEND_RECEIVE)) {
    MPI_Status status;
    Eint *type_header = NULL;
    if (CommunicationDirection == COMMUNICATION_RECEIVE) {
      type_header = reinterpret_cast<Eint *>(CommunicationReceiveBuffer[CommunicationReceiveIndex]);
    } else {
      type_header = new Eint[header_len]();
      MPI_Recv(type_header, enzo::mpi_count(header_len), enzo::mpi_type<Eint>(), Source,
               MPI_SENDAP_TAG, MPI_COMM_WORLD, &status);
    }

    const Eint payload_tag = type_header[0];
    Eint total_bytes = 0;
    for (Eint type = 0; type < EnabledActiveParticlesCount; type++) {
      const Eint n_type = type_header[1 + 2 * type];
      const Eint byte_size = type_header[1 + 2 * type + 1];
      if (n_type > 0 && byte_size > 0) {
        total_bytes += byte_size;
      }
    }

    /* Preserve any active particles already stored on ToGrid (e.g. CombineGrids),
       while resetting replicated metadata counts for MoveGrid (where ActiveParticles is empty). */
    ToGrid->NumberOfActiveParticles = ToGrid->ActiveParticles.size();

    if (total_bytes > 0) {
      char *buffer = new char[total_bytes];
      MPI_Recv(buffer, enzo::mpi_count(total_bytes), MPI_PACKED, Source,
               static_cast<int>(payload_tag), MPI_COMM_WORLD, &status);

      Eint offset = 0;
      for (Eint type = 0; type < EnabledActiveParticlesCount; type++) {
        const Eint n_type = type_header[1 + 2 * type];
        const Eint byte_size = type_header[1 + 2 * type + 1];
        if (n_type <= 0 || byte_size <= 0)
          continue;

        ActiveParticleType_info *ap_info = EnabledActiveParticles[type];
        ActiveParticleList<ActiveParticleType> NewParticles;
        ap_info->UnpackBuffer(buffer + offset, 0, NewParticles, n_type);
        for (Eint i = 0; i < n_type; i++) {
          NewParticles[i]->AssignCurrentGrid(ToGrid);
        }
        ToGrid->AddActiveParticles(NewParticles, 0, n_type);
        offset += byte_size;
      }
      delete[] buffer;
    }

    if (CommunicationDirection == COMMUNICATION_RECEIVE) {
      CommunicationReceiveBuffer[CommunicationReceiveIndex] = NULL;
    }
    delete[] type_header;
  }

#endif /* USE_MPI */
  return SUCCESS;
}
