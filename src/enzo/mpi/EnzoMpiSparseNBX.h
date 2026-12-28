/***********************************************************************
/
/  MPI-3 NBX SPARSE DYNAMIC EXCHANGE (Hoefler-Siebert-Lumsdaine)
/
/  PURPOSE:
/    Replaces O(P) MPI_Alltoall + MPI_Alltoallv metadata exchanges with:
/      - MPI_Issend to non-empty peers (chunked below INT_MAX)
/      - MPI_Improbe + MPI_Mrecv dynamic receive sizing
/      - MPI_Ibarrier termination detection
/    Honors ENZO_MPI_SPARSE_MODE=nbx|alltoall (default nbx) for A/B tests.
/
************************************************************************/

#ifndef ENZO_MPI_SPARSE_NBX_H_
#define ENZO_MPI_SPARSE_NBX_H_

#ifdef USE_MPI
#include <mpi.h>
#endif

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <map>
#include <memory>
#include <vector>

#include "ErrorExceptions.h"
#include "mpi/EnzoMpi.h"

namespace enzo::mpi {

inline bool sparse_nbx_enabled() noexcept {
  return !env_equals("ENZO_MPI_SPARSE_MODE", "alltoall");
}

#ifdef USE_MPI
// Purpose: Sparse dynamic exchange of per-peer vectors of trivially copyable T,
// replacing O(P) MPI_Alltoall metadata exchanges with Hoefler-Siebert-Lumsdaine
// NBX (or classic Alltoall + chunked P2P when ENZO_MPI_SPARSE_MODE=alltoall or
// force_mode == 0).
//
// Algorithm (NBX path):
//   Step 1: Post chunked synchronous non-blocking sends (MPI_Issend) to non-empty
//     remote peers on an epoch-alternating duplicate communicator and rotated tag.
//   Step 2: Poll incoming chunks with MPI_Improbe / MPI_Mrecv while awaiting
//     MPI_Testsome completion on all local sends to avoid buffer deadlock.
//   Step 3: Enter non-blocking 1-int MPI_Iallreduce (same consensus semantics as
//     MPI_Ibarrier without OpenMPI libnbc Ibarrier latency) while continuing to
//     drain arrivals until global termination proves no epoch-e messages remain.
//
// Invariants: Self-rank entries (dst == rank) are ignored. Chunks are capped at
// `chunk_limit` (default kLargeChunkLimit). `on_receive_chunk(src_rank, data, count)`
// fires in arbitrary MPI_ANY_SOURCE order; callers needing determinism must sort.
template <typename T, typename RecvFn>
void SparseExchangeNBX(const std::map<int, std::vector<T>> &peer_send_buffers, int tag,
                       MPI_Comm comm, RecvFn &&on_receive_chunk,
                       std::size_t chunk_limit = kLargeChunkLimit, int force_mode = -1) {
  int rank = 0;
  int size = 1;
  MPI_Comm_rank(comm, &rank);
  MPI_Comm_size(comm, &size);
  if (size <= 1) {
    return;
  }
  tag = next_nbx_epoch_tag(comm, tag);

  const MPI_Datatype dtype = contiguous_type<T>();
  const std::size_t eff_limit = (chunk_limit > 0) ? chunk_limit : kLargeChunkLimit;
  const bool use_nbx = (force_mode >= 0) ? (force_mode != 0) : sparse_nbx_enabled();

  if (!use_nbx) {
    // Classic Alltoall + chunked P2P fallback for A/B comparison.
    std::vector<std::uint64_t> send_cnt(static_cast<std::size_t>(size), 0);
    std::vector<std::uint64_t> recv_cnt(static_cast<std::size_t>(size), 0);
    for (const auto &kv : peer_send_buffers) {
      if (kv.first >= 0 && kv.first < size && kv.first != rank && !kv.second.empty()) {
        send_cnt[static_cast<std::size_t>(kv.first)] = static_cast<std::uint64_t>(kv.second.size());
      }
    }
    MPI_Alltoall(send_cnt.data(), 1, MPI_UINT64_T, recv_cnt.data(), 1, MPI_UINT64_T, comm);

    std::vector<std::vector<T>> recv_bufs(static_cast<std::size_t>(size));
    std::vector<MPI_Request> reqs;
    for (int r = 0; r < size; ++r) {
      const std::size_t rc = static_cast<std::size_t>(recv_cnt[static_cast<std::size_t>(r)]);
      if (rc > 0) {
        recv_bufs[static_cast<std::size_t>(r)].resize(rc);
        irecv_large(recv_bufs[static_cast<std::size_t>(r)].data(), rc, dtype, r, tag, comm, reqs,
                    eff_limit);
      }
    }
    for (const auto &kv : peer_send_buffers) {
      if (kv.first >= 0 && kv.first < size && kv.first != rank && !kv.second.empty()) {
        isend_large(kv.second.data(), kv.second.size(), dtype, kv.first, tag, comm, reqs,
                    eff_limit);
      }
    }
    if (!reqs.empty()) {
      MPI_Waitall(static_cast<int>(reqs.size()), reqs.data(), MPI_STATUSES_IGNORE);
    }
    for (int r = 0; r < size; ++r) {
      const auto &rb = recv_bufs[static_cast<std::size_t>(r)];
      if (!rb.empty()) {
        on_receive_chunk(r, rb.data(), rb.size());
      }
    }
    return;
  }

  // Step 1: Alternate between two dedicated duplicate communicators per `comm` so an
  // early finisher entering epoch (e + 1) cannot have its Issends stolen by a peer
  // still polling Improbe while waiting for epoch e's Ibarrier.
  const MPI_Comm nbx_comm = next_nbx_epoch_comm(comm);
  std::vector<MPI_Request> send_reqs;
  for (const auto &kv : peer_send_buffers) {
    const int dst = kv.first;
    const auto &vec = kv.second;
    if (dst < 0 || dst >= size || dst == rank || vec.empty()) {
      continue;
    }
    std::size_t off = 0;
    while (off < vec.size()) {
      const std::size_t chunk = (vec.size() - off > eff_limit) ? eff_limit : (vec.size() - off);
      MPI_Request req = MPI_REQUEST_NULL;
      const int rc =
          MPI_Issend(vec.data() + off, enzo::mpi_count(chunk), dtype, dst, tag, nbx_comm, &req);
      if (rc != MPI_SUCCESS) {
        ENZO_FAIL("SparseExchangeNBX: MPI_Issend failed.\n");
      }
      send_reqs.push_back(req);
      off += chunk;
    }
  }

  // Step 2: Drain incoming chunks via MPI_Improbe/MPI_Mrecv while awaiting Issend
  // completion so rendezvous/eager sends cannot deadlock on full MPI buffers.
  std::vector<T> recv_tmp;
  auto poll_incoming = [&]() {
    poll_improbe_mrecv<T>(MPI_ANY_SOURCE, tag, nbx_comm, dtype, recv_tmp, on_receive_chunk);
  };

  std::size_t active_sends = send_reqs.size();
  std::vector<int> done_indices(send_reqs.size());
  while (active_sends > 0) {
    poll_incoming();
    int outcount = 0;
    const int rc = MPI_Testsome(static_cast<int>(send_reqs.size()), send_reqs.data(), &outcount,
                                done_indices.data(), MPI_STATUSES_IGNORE);
    if (rc != MPI_SUCCESS) {
      ENZO_FAIL("SparseExchangeNBX: MPI_Testsome failed.\n");
    }
    if (outcount != MPI_UNDEFINED && outcount > 0) {
      active_sends -= static_cast<std::size_t>(outcount);
    }
  }

  // Step 3: Enter a 1-int MPI_Iallreduce barrier while continuing to drain arrivals;
  // completion proves every rank posted all Issends and no epoch-e messages remain
  // in flight, while avoiding high-latency libnbc MPI_Ibarrier schedules.
  int barrier_in = 0;
  int barrier_out = 0;
  MPI_Request barrier_req = MPI_REQUEST_NULL;
  if (MPI_Iallreduce(&barrier_in, &barrier_out, 1, MPI_INT, MPI_SUM, nbx_comm, &barrier_req) !=
      MPI_SUCCESS) {
    ENZO_FAIL("SparseExchangeNBX: MPI_Iallreduce barrier failed.\n");
  }
  int done = 0;
  while (!done) {
    poll_incoming();
    if (MPI_Test(&barrier_req, &done, MPI_STATUS_IGNORE) != MPI_SUCCESS) {
      ENZO_FAIL("SparseExchangeNBX: MPI_Test on barrier failed.\n");
    }
  }
}

// Purpose: Barrier-free exact-count peer-to-peer exchange when every rank already
// knows both its outbound peer map and its exact expected inbound peer count.
// Uses epoch-alternating duplicate communicators and rotated tags so back-to-back
// exchanges across substeps cannot cross-match, and delivers received messages in
// ascending src_rank order for bitwise MPI determinism.
template <typename T, typename RecvFn>
inline void known_peer_exchange_p2p(const std::map<int, std::vector<T>> &peer_send_buffers,
                                    int expected_recv_peers, int base_tag, MPI_Comm parent_comm,
                                    RecvFn &&on_receive_chunk,
                                    std::size_t chunk_limit = kLargeChunkLimit) {
  int rank = 0;
  int size = 1;
  MPI_Comm_rank(parent_comm, &rank);
  MPI_Comm_size(parent_comm, &size);
  if (size <= 1) {
    return;
  }
  // Obtain both an alternating duplicate communicator and a rotated tag so
  // fast ranks entering epoch e+1 cannot collide with slow ranks in epoch e.
  const MPI_Comm ex_comm = next_nbx_epoch_comm(parent_comm);
  const int ex_tag = next_nbx_epoch_tag(parent_comm, base_tag);
  const MPI_Datatype dtype = contiguous_type<T>();
  const std::size_t eff_limit =
      (chunk_limit > 0 && chunk_limit <= kLargeChunkLimit) ? chunk_limit : kLargeChunkLimit;

  std::vector<MPI_Request> send_reqs;
  send_reqs.reserve(peer_send_buffers.size());
  for (const auto &kv : peer_send_buffers) {
    const int dst = kv.first;
    const auto &vec = kv.second;
    if (dst < 0 || dst >= size || dst == rank || vec.empty()) {
      continue;
    }
    std::size_t off = 0;
    while (off < vec.size()) {
      const std::size_t chunk = (vec.size() - off > eff_limit) ? eff_limit : (vec.size() - off);
      MPI_Request req = MPI_REQUEST_NULL;
      if (MPI_Isend(vec.data() + off, enzo::mpi_count(chunk), dtype, dst, ex_tag, ex_comm, &req) !=
          MPI_SUCCESS) {
        ENZO_FAIL("known_peer_exchange_p2p: MPI_Isend failed.\n");
      }
      send_reqs.push_back(req);
      off += chunk;
    }
    if ((vec.size() % eff_limit) == 0u) {
      MPI_Request zreq = MPI_REQUEST_NULL;
      if (MPI_Isend(vec.data(), 0, dtype, dst, ex_tag, ex_comm, &zreq) != MPI_SUCCESS) {
        ENZO_FAIL("known_peer_exchange_p2p: trailing zero-length MPI_Isend failed.\n");
      }
      send_reqs.push_back(zreq);
    }
  }

  // Probe and receive exactly expected_recv_peers payloads, collecting by
  // source rank so callback delivery is deterministic regardless of arrival order.
  // Use uninitialized storage for single-chunk messages (overwritten immediately by
  // MPI_Mrecv) to avoid redundant zero-fill page-fault storms on large payloads.
  struct RecvSlot {
    int src = -1;
    std::unique_ptr<T[]> raw_buf;
    std::size_t raw_size = 0;
    std::vector<T> multi_buf;
  };
  std::vector<RecvSlot> received;
  received.reserve(static_cast<std::size_t>(std::max(0, expected_recv_peers)));
  for (int r = 0; r < expected_recv_peers; ++r) {
    MPI_Message msg = MPI_MESSAGE_NULL;
    MPI_Status status;
    if (MPI_Mprobe(MPI_ANY_SOURCE, ex_tag, ex_comm, &msg, &status) != MPI_SUCCESS) {
      ENZO_FAIL("known_peer_exchange_p2p: MPI_Mprobe failed.\n");
    }
    int count = 0;
    if (MPI_Get_count(&status, dtype, &count) != MPI_SUCCESS || count == MPI_UNDEFINED ||
        count < 0) {
      ENZO_FAIL("known_peer_exchange_p2p: invalid MPI_Get_count (possible tag collision).\n");
    }
    const int src = status.MPI_SOURCE;
    RecvSlot slot{};
    slot.src = src;
    if (static_cast<std::size_t>(count) < eff_limit) {
      if (count > 0) {
        slot.raw_buf.reset(new T[static_cast<std::size_t>(count)]);
        slot.raw_size = static_cast<std::size_t>(count);
      }
      if (MPI_Mrecv(slot.raw_buf.get(), count, dtype, &msg, MPI_STATUS_IGNORE) != MPI_SUCCESS) {
        ENZO_FAIL("known_peer_exchange_p2p: MPI_Mrecv failed.\n");
      }
    } else {
      slot.multi_buf.resize(static_cast<std::size_t>(count));
      if (MPI_Mrecv(slot.multi_buf.data(), count, dtype, &msg, MPI_STATUS_IGNORE) != MPI_SUCCESS) {
        ENZO_FAIL("known_peer_exchange_p2p: MPI_Mrecv failed.\n");
      }
      // Multi-chunk continuation path when payload exceeds the per-message chunk ceiling.
      while (static_cast<std::size_t>(count) == eff_limit) {
        MPI_Message cmsg = MPI_MESSAGE_NULL;
        MPI_Status cstatus;
        if (MPI_Mprobe(src, ex_tag, ex_comm, &cmsg, &cstatus) != MPI_SUCCESS) {
          ENZO_FAIL("known_peer_exchange_p2p: continuation MPI_Mprobe failed.\n");
        }
        if (MPI_Get_count(&cstatus, dtype, &count) != MPI_SUCCESS || count == MPI_UNDEFINED ||
            count < 0) {
          ENZO_FAIL("known_peer_exchange_p2p: invalid continuation MPI_Get_count.\n");
        }
        const std::size_t prev_sz = slot.multi_buf.size();
        slot.multi_buf.resize(prev_sz + static_cast<std::size_t>(count));
        T *recv_ptr = (count > 0) ? (slot.multi_buf.data() + prev_sz) : nullptr;
        if (MPI_Mrecv(recv_ptr, count, dtype, &cmsg, MPI_STATUS_IGNORE) != MPI_SUCCESS) {
          ENZO_FAIL("known_peer_exchange_p2p: continuation MPI_Mrecv failed.\n");
        }
      }
    }
    received.push_back(std::move(slot));
  }

  // Complete all outbound sends, then deliver received payloads in ascending src rank order.
  if (!send_reqs.empty()) {
    if (MPI_Waitall(static_cast<int>(send_reqs.size()), send_reqs.data(), MPI_STATUSES_IGNORE) !=
        MPI_SUCCESS) {
      ENZO_FAIL("known_peer_exchange_p2p: MPI_Waitall failed.\n");
    }
  }

  std::sort(received.begin(), received.end(),
            [](const RecvSlot &a, const RecvSlot &b) { return a.src < b.src; });
  for (const auto &entry : received) {
    if (entry.raw_size > 0) {
      on_receive_chunk(entry.src, entry.raw_buf.get(), entry.raw_size);
    } else if (!entry.multi_buf.empty()) {
      on_receive_chunk(entry.src, entry.multi_buf.data(), entry.multi_buf.size());
    }
  }
}

// Convenience wrapper around SparseExchangeNBX that appends all received chunks
// into `recv_out`. Because MPI_ANY_SOURCE delivery order is non-deterministic,
// callers requiring reproducible ordering must sort `recv_out` afterward.
template <typename T>
inline void SparseExchangeNBXCollect(const std::map<int, std::vector<T>> &peer_send_buffers,
                                     int tag, MPI_Comm comm, std::vector<T> &recv_out,
                                     std::size_t chunk_limit = kLargeChunkLimit,
                                     int force_mode = -1) {
  SparseExchangeNBX<T>(
      peer_send_buffers, tag, comm,
      [&](int /*src*/, const T *data, std::size_t count) {
        recv_out.insert(recv_out.end(), data, data + count);
      },
      chunk_limit, force_mode);
}

// Single-pass O(N) bucketing by item.proc (preserving self-targeted entries
// locally) + SparseExchangeNBXCollect + final sort. Eliminates caller pre-sort
// bugs where cmp_grid() broke contiguous NumberToMove[proc] slices.
template <typename T, typename Cmp>
inline std::size_t share_items_by_proc(const int *number_to_move, int nprocs, int my_proc,
                                       T *send_list, int &num_recvs, T *&shared_list, int tag,
                                       MPI_Comm comm, Cmp sort_cmp) {
  int total_to_move = 0;
  for (int proc = 0; proc < nprocs; ++proc) {
    total_to_move += number_to_move[proc];
  }

  shared_list = nullptr;
  if (nprocs <= 1) {
    num_recvs = total_to_move;
    shared_list = send_list;
    std::sort(shared_list, shared_list + num_recvs, sort_cmp);
    return static_cast<std::size_t>(num_recvs);
  }

  std::map<int, std::vector<T>> peer_sends;
  std::vector<T> recv_items;
  for (int i = 0; i < total_to_move; ++i) {
    const int dst = send_list[i].proc;
    if (dst == my_proc) {
      recv_items.push_back(send_list[i]);
    } else if (dst >= 0 && dst < nprocs) {
      peer_sends[dst].push_back(send_list[i]);
    }
  }

  SparseExchangeNBXCollect<T>(peer_sends, tag, comm, recv_items);

  num_recvs = static_cast<int>(recv_items.size());
  shared_list = new T[num_recvs];
  if (num_recvs > 0) {
    std::copy(recv_items.begin(), recv_items.end(), shared_list);
  }
  std::sort(shared_list, shared_list + num_recvs, sort_cmp);
  return recv_items.size();
}
#endif  // USE_MPI

}  // namespace enzo::mpi

#endif  // ENZO_MPI_SPARSE_NBX_H_
