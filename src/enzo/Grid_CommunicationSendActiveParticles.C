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
#ifdef USE_MPI

  if (CommunicationShouldExit(ProcessorNumber, ToProcessor))
    return SUCCESS;

  if (NumberOfActiveParticles == 0)
    return SUCCESS;

  /* Serial or local same-processor case */

  if (NumberOfProcessors == 1 || ProcessorNumber == ToProcessor) {
    if (MyProcessorNumber == ProcessorNumber && ToGrid != this) {
      ToGrid->AddActiveParticles(this->ActiveParticles, 0, this->ActiveParticles.size());
      if (DeleteParticles == true) {
        this->DeleteActiveParticles();
      }
    }
    return SUCCESS;
  }

  if (EnabledActiveParticlesCount <= 0)
    return SUCCESS;

  const Eint header_len = 2 * EnabledActiveParticlesCount;
  const int Source = static_cast<int>(ProcessorNumber);
  const int Dest = static_cast<int>(ToProcessor);

  /* POST_RECEIVE: post a single non-blocking receive for the [count, byte_size] header. */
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
    Eint *type_header = new Eint[header_len]();
    std::vector<ActiveParticleList<ActiveParticleType>> per_type_lists(
        static_cast<std::size_t>(EnabledActiveParticlesCount));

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
      type_header[2 * type] = n_type;
      type_header[2 * type + 1] = byte_size;
    }

    /* Send header (ownership transferred to CommunicationBufferedSend via BUFFER_IN_PLACE). */
    CommunicationBufferedSend(type_header, header_len, enzo::mpi_type<Eint>(), Dest, MPI_SENDAP_TAG,
                              MPI_COMM_WORLD, BUFFER_IN_PLACE);

    /* Send each non-empty type payload with its exact byte length. */
    for (Eint type = 0; type < EnabledActiveParticlesCount; type++) {
      ActiveParticleType_info *ap_info = EnabledActiveParticles[type];
      auto &send_list = per_type_lists[static_cast<std::size_t>(type)];
      const Eint n_type = send_list.size();
      if (n_type <= 0)
        continue;
      const Eint byte_size = ap_info->ReturnListBufferSize(send_list, n_type);
      char *buffer = new char[byte_size];
      ap_info->FillBuffer(send_list, n_type, buffer);
#ifdef MPI_INSTRUMENTATION
      starttime = MPI_Wtime();
#endif
      CommunicationBufferedSend(buffer, byte_size, MPI_PACKED, Dest, MPI_SENDAP_TAG + 1 + type,
                                MPI_COMM_WORLD, BUFFER_IN_PLACE);
#ifdef MPI_INSTRUMENTATION
      endtime = MPI_Wtime();
      timer[7] += endtime - starttime;
      counter[7]++;
      timer[8] += double(byte_size);
      timer[28] += double(byte_size * byte_size);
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

    ToGrid->NumberOfActiveParticles = 0;
    for (Eint type = 0; type < EnabledActiveParticlesCount; type++) {
      const Eint n_type = type_header[2 * type];
      const Eint byte_size = type_header[2 * type + 1];
      if (n_type <= 0 || byte_size <= 0)
        continue;

      ActiveParticleType_info *ap_info = EnabledActiveParticles[type];
      char *buffer = new char[byte_size];
      MPI_Recv(buffer, enzo::mpi_count(byte_size), MPI_PACKED, Source, MPI_SENDAP_TAG + 1 + type,
               MPI_COMM_WORLD, &status);

      ActiveParticleList<ActiveParticleType> NewParticles;
      ap_info->UnpackBuffer(buffer, 0, NewParticles, n_type);
      for (Eint i = 0; i < n_type; i++) {
        NewParticles[i]->AssignCurrentGrid(ToGrid);
      }
      ToGrid->AddActiveParticles(NewParticles, 0, n_type);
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
