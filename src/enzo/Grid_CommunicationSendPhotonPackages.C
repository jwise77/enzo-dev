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
#include "mpi/EnzoMpiExchange.h"
#include "CommunicationUtilities.h"
#include "GroupPhotonList.h"

#ifdef USE_MPI
#endif /* USE_MPI */

namespace {

inline void ValidatePhotonPacketTime(int phase, int from_proc, int to_proc, int idx, int total,
                                     FLOAT current_time) {
  if (current_time < FLOAT(0) || current_time > FLOAT(1e10)) {
    ENZO_VFAIL("CTPhotons[{}][P{}->P{}]: ({} of {}) Bad photon time {}\n", phase, from_proc,
               to_proc, idx, total, enzo::full_prec(current_time))
  }
}

}  // namespace

// Transfers PhotonPackageSoA entries from this grid to ToGrid via contiguous PhotonBuffer
// slabs over MPI_PHOTON_TAG. Uses non-blocking COMMUNICATION_POST_RECEIVE /
// COMMUNICATION_SEND / COMMUNICATION_RECEIVE phases; cross-rank blocking
// COMMUNICATION_SEND_RECEIVE is retired and fails fast. Validates packet CurrentTime in
// [0, 1e10] [code time] on pack and unpack, preserving SuperSourceID only when
// RadiativeTransferSourceClustering is enabled. Host-only MPI exchange.
int grid::CommunicationSendPhotonPackages(grid *ToGrid, int ToProcessor, int ToNumber,
                                          int FromNumber) {
  if (ProcessorNumber != ToProcessor && NumberOfProcessors > 1 &&
      CommunicationDirection == COMMUNICATION_SEND_RECEIVE) {
    ENZO_VFAIL(
        "grid::CommunicationSendPhotonPackages (P{} -> P{}): cross-rank blocking "
        "COMMUNICATION_SEND_RECEIVE is retired; use COMMUNICATION_POST_RECEIVE + "
        "COMMUNICATION_SEND + CommunicationReceiveHandler().\n",
        ProcessorNumber, ToProcessor);
  }

  if (CommunicationShouldExit(ProcessorNumber, ToProcessor))
    return SUCCESS;

  if (FromNumber == 0)
    return SUCCESS;

  // Reuse the exchange slab during RECEIVE; allocate a temporary PhotonBuffer otherwise.
  PhotonBuffer *buffer = NULL;
#ifdef USE_MPI
  if (CommunicationDirection == COMMUNICATION_RECEIVE)
    buffer = static_cast<PhotonBuffer *>(enzo::mpi::ExchangeContext::current_receive_buffer());
  else
#endif /* USE_MPI */
    buffer = new PhotonBuffer[FromNumber];

  // Pack contiguous SoA rows into PhotonBuffer, clear source, and reconcile packet counts.
  if (MyProcessorNumber == ProcessorNumber) {
    const PhotonSoAConstView v = PhotonPackages.const_view();
    const int n_avail = static_cast<int>(PhotonPackages.size());
    const int n_pack = enzo::min(n_avail, FromNumber);
    for (int idx = 0; idx < n_pack; idx++) {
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
  // Send packed slab or register a non-blocking MPI_Irecv callback onto ToGrid.
  if (ProcessorNumber != ToProcessor) {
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
        MPI_Request req = MPI_REQUEST_NULL;
        MPI_Irecv(buffer, Count, photon_buffer_type, Source, MPI_PHOTON_TAG, MPI_COMM_WORLD, &req);
        grid *self = this;
        enzo::mpi::post_grid_receive(
            req, enzo::mpi::SendRecvSlab::from_typed(buffer), self, ToGrid, 15,
            /*parallel_safe=*/false,
            [self, ToGrid, ToNumber, FromNumber](fluxes **[], int[], TopGridData *) -> int {
              return self->CommunicationSendPhotonPackages(ToGrid, MyProcessorNumber, ToNumber,
                                                           FromNumber);
            });
      }
    }
  }
#endif /* USE_MPI */

  if (MyProcessorNumber == ToProcessor &&
      (CommunicationDirection == COMMUNICATION_SEND_RECEIVE ||
       CommunicationDirection == COMMUNICATION_RECEIVE ||
       (CommunicationDirection == COMMUNICATION_SEND && ProcessorNumber == ToProcessor))) {
    PhotonPackageSoA &dst_soa = ToGrid->ReturnPhotonPackages();
    const std::size_t base_off = dst_soa.size();
    dst_soa.resize_uninit(base_off + static_cast<std::size_t>(FromNumber));
    const PhotonSoAView dv = dst_soa.view();
    const bool keep_ss = (RadiativeTransferSourceClustering != FALSE);
    for (int idx = 0; idx < FromNumber; idx++) {
      const std::size_t out = base_off + static_cast<std::size_t>(idx);
      buffer[idx].unpack_to(dv, out, keep_ss, -1);
      ValidatePhotonPacketTime(1, ProcessorNumber, ToProcessor, idx, FromNumber,
                               dv.CurrentTime[out]);
    }
    enzo::mpi::delete_if_not_receive(buffer);
  }

  return SUCCESS;
}
