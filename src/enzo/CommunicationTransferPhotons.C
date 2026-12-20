#define DEBUG 0
/***********************************************************************
/
/  COMMUNICATION ROUTINE: CONTIGUOUS SOA PHOTON EXCHANGE
/
/  written by: John H. Wise (original, Nov 2005)
/  modified1:  December, 2026 (Pasta-style rank-bucketed contiguous MPI SoA)
/
/  PURPOSE:
/    Exchanges off-rank photon packets in a single contiguous MPI_Alltoall +
/    MPI_Irecv/MPI_Isend/MPI_Waitall hop and unpacks them directly into the
/    receiving rank's active PhotonPackageSoA queue (or PausedPhotonPackages).
/
************************************************************************/
#ifdef USE_MPI
#include "mpi.h"
#endif /* USE_MPI */

#include <stdlib.h>
#include <stdio.h>
#include <string.h>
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

Eint CommunicationTransferPhotonsSoA(
    [[maybe_unused]] HierarchyEntry **Grids[], [[maybe_unused]] const Eint *nGrids,
    [[maybe_unused]] const std::vector<RemotePhotonPacket> &outgoing,
    [[maybe_unused]] PhotonPackageSoA &recv_active_out,
    [[maybe_unused]] std::vector<Eint> &grids_with_paused_out, Eint &global_moved_out) {
  global_moved_out = 0;

  if (NumberOfProcessors == 1)
    return SUCCESS;

#ifdef USE_MPI
  const MPI_Datatype mpi_photon_list = enzo_rt::MpiPacketType<GroupPhotonList>();

  const int nr = static_cast<int>(NumberOfProcessors);
  const int local_out = enzo::mpi_count(outgoing.size());
  int global_out = local_out;
  MPI_Allreduce(&local_out, &global_out, 1, enzo::mpi_type<int>(), MPI_SUM, MPI_COMM_WORLD);
  global_moved_out = static_cast<Eint>(global_out);
  if (global_out == 0)
    return SUCCESS;

  std::vector<int> send_cnt(static_cast<std::size_t>(nr), 0);
  std::vector<int> recv_cnt(static_cast<std::size_t>(nr), 0);
  for (const RemotePhotonPacket &rp : outgoing) {
    const int dst = static_cast<int>(rp.ToProcessor);
    if (dst >= 0 && dst < nr && dst != static_cast<int>(MyProcessorNumber))
      send_cnt[dst]++;
  }

  MPI_Alltoall(send_cnt.data(), 1, enzo::mpi_type<int>(), recv_cnt.data(), 1, enzo::mpi_type<int>(),
               MPI_COMM_WORLD);

  std::vector<int> send_off(static_cast<std::size_t>(nr) + 1, 0);
  std::vector<int> recv_off(static_cast<std::size_t>(nr) + 1, 0);
  for (int r = 0; r < nr; r++) {
    send_off[r + 1] = send_off[r] + send_cnt[r];
    recv_off[r + 1] = recv_off[r] + recv_cnt[r];
  }

  const int total_send = send_off[nr];
  const int total_recv = recv_off[nr];

  std::vector<GroupPhotonList> send_buf(static_cast<std::size_t>(total_send));
  std::vector<int> send_cur(send_off.begin(), send_off.begin() + nr);
  for (const RemotePhotonPacket &rp : outgoing) {
    const int dst = static_cast<int>(rp.ToProcessor);
    if (dst >= 0 && dst < nr && dst != static_cast<int>(MyProcessorNumber)) {
      send_buf[static_cast<std::size_t>(send_cur[dst]++)] = rp.pkt;
    }
  }

  std::vector<GroupPhotonList> recv_buf(static_cast<std::size_t>(total_recv));
  std::vector<MPI_Request> reqs(static_cast<std::size_t>(2 * nr), MPI_REQUEST_NULL);

  for (int r = 0; r < nr; r++) {
    if (recv_cnt[r] > 0) {
      MPI_Irecv(recv_buf.data() + recv_off[r], recv_cnt[r], mpi_photon_list, r, MPI_PHOTONGROUP_TAG,
                MPI_COMM_WORLD, &reqs[static_cast<std::size_t>(r)]);
    }
    if (send_cnt[r] > 0) {
      MPI_Isend(send_buf.data() + send_off[r], send_cnt[r], mpi_photon_list, r, MPI_PHOTONGROUP_TAG,
                MPI_COMM_WORLD, &reqs[static_cast<std::size_t>(nr + r)]);
    }
  }
  MPI_Waitall(2 * nr, reqs.data(), MPI_STATUSES_IGNORE);

  /* Count non-paused received rays so we can reserve recv_active_out once. */
  std::size_t n_active_recv = 0;
  for (int i = 0; i < total_recv; i++) {
    if (recv_buf[i].PausedPhoton == FALSE)
      n_active_recv++;
  }

  const std::size_t base_off = recv_active_out.size();
  recv_active_out.reserve(base_off + n_active_recv);

  const bool keep_ss = (RadiativeTransferSourceClustering != FALSE);
  for (int i = 0; i < total_recv; i++) {
    const GroupPhotonList &gp = recv_buf[i];
    const Eint lvl = gp.ToLevel;
    const Eint gi = gp.ToGrid;
    if (lvl < 0 || lvl >= MAX_DEPTH_OF_HIERARCHY || gi < 0 || gi >= nGrids[lvl]) {
      enzo::print(
          "P{}: WARNING: CommunicationTransferPhotonsSoA: Bad level/grid = {}/{} (nGrids={}). "
          "SKIPPING!\n",
          MyProcessorNumber, lvl, gi,
          (lvl >= 0 && lvl < MAX_DEPTH_OF_HIERARCHY) ? nGrids[lvl] : Eint(-1));
      continue;
    }
    grid *dst = Grids[lvl][gi]->GridData;
    if (dst->ReturnProcessorNumber() != MyProcessorNumber) {
      enzo::print(
          "P{}: WARNING: CommunicationTransferPhotonsSoA: Grid {}/{} owned by P{}, not P{}. "
          "SKIPPING!\n",
          MyProcessorNumber, lvl, gi, dst->ReturnProcessorNumber(), MyProcessorNumber);
      continue;
    }

    PhotonRaySlot slot;
    if (gp.PausedPhoton == FALSE) {
      gp.buffer.unpack_to(slot, keep_ss, static_cast<std::int32_t>(dst->GetRTGridFlatID()));
      recv_active_out.append(slot);
    } else {
      PhotonPackageSoA &paused = dst->ReturnPausedPhotonPackages();
      if (paused.empty())
        grids_with_paused_out.push_back(dst->GetRTGridFlatID());
      gp.buffer.unpack_to(slot, keep_ss, -1);
      paused.append(slot);
    }
  }
#endif /* USE_MPI */

  return SUCCESS;
}
#undef DEBUG
