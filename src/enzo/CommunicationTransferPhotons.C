#define DEBUG 0
/***********************************************************************
/
/  COMMUNICATION ROUTINE: CONTIGUOUS SOA PHOTON EXCHANGE (MPI-3 NBX)
/
/  written by: John H. Wise (original, Nov 2005)
/  modified1:  December, 2026 (Rank-bucketed contiguous MPI SoA)
/  modified2:  December, 2026 (MPI-3 NBX sparse dynamic exchange; eliminates
/              O(P) MPI_Alltoall and 2P request arrays)
/
************************************************************************/
#ifdef USE_MPI
#include "mpi.h"
#endif /* USE_MPI */

#include <algorithm>
#include <stdlib.h>
#include <stdio.h>
#include <string.h>
#include <map>
#include <vector>

#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "PhotonPackage.h"
#include "Hierarchy.h"
#include "TopGridData.h"
#include "LevelHierarchy.h"
#include "GroupPhotonList.h"
#include "mpi/EnzoMpiAsyncRT.h"
#include "mpi/EnzoMpiSparseNBX.h"

// Exchanges off-rank GroupPhotonList packets using sparse MPI-3 NBX dynamic communication
// (MPI_PHOTONGROUP_TAG over MPI_COMM_WORLD), avoiding O(P) MPI_Alltoall metadata arrays.
// Grids and nGrids index hierarchy entries by [level][grid]; outgoing carries remote rays;
// active arrivals append to recv_active_out, paused arrivals append to their target grid's
// paused SoA (recording its flat ID in grids_with_paused_out), and global_moved_out gets
// the global sum of sent packets. Short-circuits when NumberOfProcessors == 1 or no packets
// are sent globally; keep_ss preserves source-clustering data when enabled.
int CommunicationTransferPhotonsSoA(
    [[maybe_unused]] HierarchyEntry **Grids[], [[maybe_unused]] const int *nGrids,
    [[maybe_unused]] const std::vector<RemotePhotonPacket> &outgoing,
    [[maybe_unused]] PhotonPackageSoA &recv_active_out,
    [[maybe_unused]] std::vector<int> &grids_with_paused_out, int &global_moved_out) {
  global_moved_out = 0;

  if (NumberOfProcessors == 1)
    return SUCCESS;

#ifdef USE_MPI
  const int nr = static_cast<int>(NumberOfProcessors);
  const auto peer_sends =
      enzo::mpi::bucket_remote_photons_by_peer(outgoing, static_cast<int>(MyProcessorNumber), nr);
  int local_out = 0;
  for (const auto &kv : peer_sends) {
    local_out += static_cast<int>(kv.second.size());
  }

  int global_out = local_out;
  MPI_Allreduce(&local_out, &global_out, 1, enzo::mpi_type<int>(), MPI_SUM, MPI_COMM_WORLD);
  global_moved_out = global_out;
  if (global_out == 0)
    return SUCCESS;

  // NBX invokes this callback per arrived rank chunk; pre-reserve active SoA with 2x growth
  // to amortize reallocations before unpacking into destination grid slots.
  const bool keep_ss = (RadiativeTransferSourceClustering != FALSE);
  enzo::mpi::SparseExchangeNBX<GroupPhotonList>(
      peer_sends, MPI_PHOTONGROUP_TAG, MPI_COMM_WORLD,
      [&](int /*src*/, const GroupPhotonList *recv_buf, std::size_t count) {
        std::size_t n_active_recv = 0;
        for (std::size_t i = 0; i < count; i++) {
          if (recv_buf[i].PausedPhoton == FALSE)
            n_active_recv++;
        }
        const std::size_t need = recv_active_out.size() + n_active_recv;
        if (need > recv_active_out.capacity()) {
          recv_active_out.reserve(std::max(need, recv_active_out.capacity() * 2u));
        }

        for (std::size_t i = 0; i < count; i++) {
          enzo::mpi::unpack_remote_photon_packet(
              recv_buf[i], Grids, nGrids, MyProcessorNumber, keep_ss, /*warn_invalid=*/true,
              recv_active_out, [&](int fid) { grids_with_paused_out.push_back(fid); });
        }
      });
#endif /* USE_MPI */

  return SUCCESS;
}
#undef DEBUG
