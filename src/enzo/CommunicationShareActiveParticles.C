/***********************************************************************
/
/  COMMUNICATION ROUTINE: DISTRIBUTE ACTIVE PARTICLES TO PROCESSORS
/
/  written by: John Wise
/  date:       May, 2009
/  modified1   July, 2009 by John Wise: adapted for stars
/  modified2:  December, 2011 by John Wise: adapted for active particles
/  modified3:  November, 2012 by Nathan Goldbaum: Rewriting to use an Allgatherv
/
/  PURPOSE: Takes a list of active particles moves and sends/receives
/           them to all processors
/
************************************************************************/

#ifdef USE_MPI
#endif /* USE_MPI */

#include "preincludes.h"
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "ActiveParticle.h"
#include "CommunicationUtilities.h"
#include "SortCompareFunctions.h"
#include "mpi/EnzoMpi.h"
#include "mpi/EnzoMpiSparseNBX.h"
#include <cstring>
#include <map>
#include <vector>

void my_exit(int status);

int CommunicationShareActiveParticles(int *NumberToMove,
                                      ActiveParticleList<ActiveParticleType> &SendList,
                                      int &NumberOfReceives,
                                      ActiveParticleList<ActiveParticleType> &SharedList,
                                      HierarchyEntry *const *TargetGrids = NULL,
                                      int NumTargetGrids = 0) {
  int proc;

  int TotalNumberToMove = 0, GlobalNumberToMove;
  for (proc = 0; proc < NumberOfProcessors; proc++)
    TotalNumberToMove += NumberToMove[proc];
  GlobalNumberToMove = TotalNumberToMove;
#ifdef USE_MPI
  CommunicationAllReduceValues(&GlobalNumberToMove, 1, MPI_SUM);
#endif
  if (GlobalNumberToMove == 0) {
    NumberOfReceives = 0;
    return SUCCESS;
  }

  if (NumberOfProcessors > 1) {
#ifdef USE_MPI
    int i, type;
    ActiveParticleType_info *ap_info;

    if (TargetGrids != NULL && NumTargetGrids > 0) {
      /* Fast path: single multi-type SparseExchangeNBX<char> (zero O(P) Allgather/Allgatherv). */
      NumberOfReceives = 0;
      std::map<int, std::vector<char>> peer_send_buffers;

      for (type = 0; type < EnabledActiveParticlesCount; type++) {
        ap_info = EnabledActiveParticles[type];
        ap_info->GetEnabledParticleID();

        std::map<int, ActiveParticleList<ActiveParticleType>> per_peer;
        for (i = 0; i < TotalNumberToMove; i++) {
          if (SendList[i]->ReturnType() != type) {
            continue;
          }
          const int gid = SendList[i]->ReturnGridID();
          if (gid < 0 || gid >= NumTargetGrids || TargetGrids[gid] == NULL) {
            ENZO_VFAIL("CommunicationShareActiveParticles: invalid target grid ID {} (num {}).\n",
                       gid, NumTargetGrids);
          }
          const int dst = TargetGrids[gid]->GridData->ReturnProcessorNumber();
          if (dst == MyProcessorNumber) {
            SharedList.copy_and_insert(*SendList[i]);
            NumberOfReceives++;
          } else {
            per_peer[dst].copy_and_insert(*SendList[i]);
          }
        }

        for (auto &kv : per_peer) {
          const int dst = kv.first;
          ActiveParticleList<ActiveParticleType> &plist = kv.second;
          const std::int32_t count = static_cast<std::int32_t>(plist.size());
          if (count <= 0) {
            continue;
          }
          const std::int64_t byte_len_64 =
              static_cast<std::int64_t>(ap_info->ReturnListBufferSize(plist, count));
          if (byte_len_64 < 0 || byte_len_64 > INT32_MAX) {
            ENZO_VFAIL("CommunicationShareActiveParticles: peer buffer size {} exceeds int32 max",
                       byte_len_64)
          }
          const std::int32_t byte_len = static_cast<std::int32_t>(byte_len_64);
          std::vector<char> &buf = peer_send_buffers[dst];
          const std::size_t off = buf.size();
          const std::int32_t hdr[3] = {static_cast<std::int32_t>(type), count, byte_len};
          buf.resize(off + sizeof(hdr) + static_cast<std::size_t>(byte_len));
          std::memcpy(buf.data() + off, hdr, sizeof(hdr));
          if (byte_len > 0) {
            ap_info->FillBuffer(plist, count, buf.data() + off + sizeof(hdr));
          }
        }
      }

      /* Reassemble per-source-rank byte streams in case a peer payload spans multiple chunks. */
      std::map<int, std::vector<char>> peer_recv_buffers;
      enzo::mpi::SparseExchangeNBX<char>(peer_send_buffers,
                                         enzo::mpi::Tag::kShareActiveParticlesNbx, MPI_COMM_WORLD,
                                         [&](int src_rank, const char *data, std::size_t count) {
                                           auto &dst = peer_recv_buffers[src_rank];
                                           dst.insert(dst.end(), data, data + count);
                                         });

      for (const auto &kv : peer_recv_buffers) {
        const std::vector<char> &buf = kv.second;
        std::size_t pos = 0;
        while (pos + 3 * sizeof(std::int32_t) <= buf.size()) {
          std::int32_t hdr[3] = {0, 0, 0};
          std::memcpy(hdr, buf.data() + pos, sizeof(hdr));
          pos += sizeof(hdr);
          const int rtype = static_cast<int>(hdr[0]);
          const int rcount = static_cast<int>(hdr[1]);
          if (hdr[2] < 0 || rcount < 0 || rtype < 0 || rtype >= EnabledActiveParticlesCount) {
            ENZO_FAIL("CommunicationShareActiveParticles: malformed NBX frame header.\n");
          }
          const std::size_t rbytes = static_cast<std::size_t>(hdr[2]);
          if (rbytes > buf.size() - pos) {
            ENZO_FAIL("CommunicationShareActiveParticles: malformed NBX frame payload.\n");
          }
          if (rcount > 0) {
            EnabledActiveParticles[rtype]->UnpackBuffer(const_cast<char *>(buf.data() + pos),
                                                        NumberOfReceives, SharedList, rcount);
            NumberOfReceives += rcount;
          }
          pos += rbytes;
        }
        if (pos != buf.size()) {
          ENZO_FAIL("CommunicationShareActiveParticles: truncated trailing NBX frame bytes.\n");
        }
      }
    } else {
      /* Fallback path when TargetGrids is omitted: coalesced single MPI_Allgather of [count, bytes]. */
      int NumberOfNewParticles;
      NumberOfReceives = 0;
      for (type = 0; type < EnabledActiveParticlesCount; type++) {
        ap_info = EnabledActiveParticles[type];
        ap_info->GetEnabledParticleID();

        ActiveParticleList<ActiveParticleType> SendOfType;
        for (i = 0; i < TotalNumberToMove; i++) {
          if (SendList[i]->ReturnType() == type) {
            SendOfType.copy_and_insert(*SendList[i]);
          }
        }
        int NumberToSend = SendOfType.size();

        std::int64_t local_buffer_size_64 = 0;
        if (NumberToSend > 0) {
          local_buffer_size_64 =
              static_cast<std::int64_t>(ap_info->ReturnListBufferSize(SendOfType, NumberToSend));
        }
        if (local_buffer_size_64 < 0 || local_buffer_size_64 > INT32_MAX) {
          ENZO_VFAIL(
              "CommunicationShareActiveParticles: local buffer size {} exceeds MPI int32 max",
              local_buffer_size_64)
        }
        std::int32_t local_buffer_size = static_cast<std::int32_t>(local_buffer_size_64);

        std::int32_t local_meta[2] = {static_cast<std::int32_t>(NumberToSend), local_buffer_size};
        std::vector<std::int32_t> all_meta(static_cast<std::size_t>(2 * NumberOfProcessors), 0);
        MPI_Allgather(local_meta, 2, MPI_INT32_T, all_meta.data(), 2, MPI_INT32_T, MPI_COMM_WORLD);

        std::vector<int> nCount(static_cast<std::size_t>(NumberOfProcessors), 0);
        std::vector<std::int32_t> all_buffer_sizes(static_cast<std::size_t>(NumberOfProcessors), 0);
        std::vector<std::int32_t> displace(static_cast<std::size_t>(NumberOfProcessors), 0);
        NumberOfNewParticles = 0;
        std::int64_t total_buffer_size_64 = 0;
        std::int64_t position_64 = 0;
        for (i = 0; i < NumberOfProcessors; i++) {
          nCount[i] = static_cast<int>(all_meta[2 * i]);
          all_buffer_sizes[i] = all_meta[2 * i + 1];
          NumberOfNewParticles += nCount[i];
          total_buffer_size_64 += static_cast<std::int64_t>(all_buffer_sizes[i]);
        }
        if (total_buffer_size_64 > INT32_MAX) {
          ENZO_VFAIL(
              "CommunicationShareActiveParticles: total buffer size {} exceeds MPI int32 max",
              total_buffer_size_64)
        }
        for (i = 1; i < NumberOfProcessors; i++) {
          position_64 += static_cast<std::int64_t>(all_buffer_sizes[i - 1]);
          displace[i] = static_cast<std::int32_t>(position_64);
        }

        std::vector<char> send_buffer(
            static_cast<std::size_t>((local_buffer_size > 0) ? local_buffer_size : 1));
        if (NumberToSend > 0) {
          ap_info->FillBuffer(SendOfType, NumberToSend, send_buffer.data());
        }
        std::vector<char> recv_buffer(
            static_cast<std::size_t>((total_buffer_size_64 > 0) ? total_buffer_size_64 : 1));
        MPI_Allgatherv(send_buffer.data(), local_buffer_size, MPI_PACKED, recv_buffer.data(),
                       all_buffer_sizes.data(), displace.data(), MPI_PACKED, MPI_COMM_WORLD);

        int count = 0;
        for (proc = 0; proc < NumberOfProcessors; proc++) {
          if (nCount[proc] > 0) {
            ap_info->UnpackBuffer(recv_buffer.data() + displace[proc], count, SharedList,
                                  nCount[proc]);
            count += nCount[proc];
          }
        }
        NumberOfReceives += NumberOfNewParticles;
      }
    }
#endif /* USE_MPI */
  }  // ENDIF multi-processor
  else {
    NumberOfReceives = TotalNumberToMove;
    SharedList = SendList;
  }

  SharedList.sort_grid(0, NumberOfReceives);
  return SUCCESS;
}
