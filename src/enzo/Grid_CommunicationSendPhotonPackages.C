#define DEBUG 0
/***********************************************************************
/
/  GRID CLASS (SEND PHOTONS FROM REAL GRID TO 'FAKE' (REPLICATED) GRID)
/
/  written by: John H. Wise
/  date:       November, 2005
/  modified1:  December, 2026 (Contiguous PhotonPackageSoA serialization)
/
************************************************************************/

#ifdef USE_MPI
#include "mpi.h"
#endif /* USE_MPI */

#include <stdlib.h>
#include <stdio.h>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "ExternalBoundary.h"
#include "Fluxes.h"
#include "GridList.h"
#include "Grid.h"
#include "PhotonPackage.h"
#include "communication.h"
#include "CommunicationUtilities.h"
#include "GroupPhotonList.h"

#ifdef USE_MPI
Eint CommunicationBufferedSend(void *buffer, Eint size, MPI_Datatype Type, Eint Target, Eint Tag,
                               MPI_Comm CommWorld, Eint BufferSize);
#endif /* USE_MPI */

namespace {

inline void ValidatePhotonPacketTime(int phase, Eint from_proc, Eint to_proc, Eint idx, Eint total,
                                     FLOAT current_time) {
  if (current_time < FLOAT(0) || current_time > FLOAT(1e10)) {
    ENZO_VFAIL("CTPhotons[{}][P{}->P{}]: ({} of {}) Bad photon time {}\n", phase, from_proc,
               to_proc, idx, total, enzo::full_prec(current_time))
  }
}

}  // namespace

Eint grid::CommunicationSendPhotonPackages(grid *ToGrid, Eint ToProcessor, Eint ToNumber,
                                           Eint FromNumber) {
  if (CommunicationShouldExit(ProcessorNumber, ToProcessor))
    return SUCCESS;

  if (FromNumber == 0)
    return SUCCESS;

  PhotonBuffer *buffer = NULL;
#ifdef USE_MPI
  if (CommunicationDirection == COMMUNICATION_RECEIVE)
    buffer = (PhotonBuffer *)CommunicationReceiveBuffer[CommunicationReceiveIndex];
  else
#endif /* USE_MPI */
    buffer = new PhotonBuffer[FromNumber];

  if (MyProcessorNumber == ProcessorNumber) {
    const PhotonSoAConstView v = PhotonPackages.const_view();
    const Eint n_avail = static_cast<Eint>(PhotonPackages.size());
    const Eint n_pack = enzo::min(n_avail, FromNumber);
    for (Eint idx = 0; idx < n_pack; idx++) {
      buffer[idx].pack_from(v, static_cast<std::size_t>(idx));
      ValidatePhotonPacketTime(0, ProcessorNumber, ToProcessor, idx, NumberOfPhotonPackages,
                               v.CurrentTime[idx]);
    }
    PhotonPackages.clear();
    if (n_avail != FromNumber) {
      enzo::print(stdout,
                  "CommSendPhotons WARNING: Counted {} photon packages, but FromNumber = {}\n",
                  n_avail, FromNumber);
      FromNumber = n_pack;
      enzo::print(stdout, "CommSendPhotons: Correcting FromNumber to {}\n", FromNumber);
    }
  }

#ifdef USE_MPI
  if (ProcessorNumber != ToProcessor) {
    MPI_Status status;
    const MPI_Datatype photon_buffer_type = enzo_rt::MpiPacketType<PhotonBuffer>();
    const int Count = enzo::mpi_count(FromNumber);
    const int Source = static_cast<int>(ProcessorNumber);
    const int Dest = static_cast<int>(ToProcessor);

    if (MyProcessorNumber == ProcessorNumber) {
      CommunicationBufferedSend(buffer, Count, photon_buffer_type, Dest, MPI_PHOTON_TAG,
                                MPI_COMM_WORLD, BUFFER_IN_PLACE);
    }

    if (MyProcessorNumber == ToProcessor) {
      if (CommunicationDirection == COMMUNICATION_POST_RECEIVE) {
        MPI_Irecv(buffer, Count, photon_buffer_type, Source, MPI_PHOTON_TAG, MPI_COMM_WORLD,
                  CommunicationReceiveMPI_Request + CommunicationReceiveIndex);

        CommunicationReceiveGridOne[CommunicationReceiveIndex] = this;
        CommunicationReceiveGridTwo[CommunicationReceiveIndex] = ToGrid;
        CommunicationReceiveCallType[CommunicationReceiveIndex] = 15;
        CommunicationReceiveArgumentInt[0][CommunicationReceiveIndex] = ToNumber;
        CommunicationReceiveArgumentInt[1][CommunicationReceiveIndex] = FromNumber;
        CommunicationReceiveBuffer[CommunicationReceiveIndex] = (Real *)buffer;
        CommunicationReceiveDependsOn[CommunicationReceiveIndex] =
            CommunicationReceiveCurrentDependsOn;
        CommunicationReceiveIndex++;
      }

      if (CommunicationDirection == COMMUNICATION_SEND_RECEIVE) {
        if (MPI_Recv(buffer, Count, photon_buffer_type, Source, MPI_PHOTON_TAG, MPI_COMM_WORLD,
                     &status) != MPI_SUCCESS) {
          char errstr[MPI_MAX_ERROR_STRING];
          std::int32_t errlen;
          MPI_Error_string(status.MPI_ERROR, errstr, &errlen);
          ENZO_VFAIL("MPI Error {}\n", errstr)
        }
      }
    }
  }
#endif /* USE_MPI */

  if (MyProcessorNumber == ToProcessor && (CommunicationDirection == COMMUNICATION_SEND_RECEIVE ||
                                           CommunicationDirection == COMMUNICATION_RECEIVE)) {
    PhotonPackageSoA &dst_soa = ToGrid->ReturnPhotonPackages();
    const std::size_t base_off = dst_soa.size();
    dst_soa.resize_uninit(base_off + static_cast<std::size_t>(FromNumber));
    const PhotonSoAView dv = dst_soa.view();
    const bool keep_ss = (RadiativeTransferSourceClustering != FALSE);
    for (Eint idx = 0; idx < FromNumber; idx++) {
      const std::size_t out = base_off + static_cast<std::size_t>(idx);
      buffer[idx].unpack_to(dv, out, keep_ss, -1);
      ValidatePhotonPacketTime(1, ProcessorNumber, ToProcessor, idx, FromNumber,
                               dv.CurrentTime[out]);
    }
    delete[] buffer;
  }

  return SUCCESS;
}
