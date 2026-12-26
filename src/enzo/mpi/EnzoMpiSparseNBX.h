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
#include <unordered_map>
#include <vector>

#include "ErrorExceptions.h"
#include "mpi/EnzoMpi.h"

namespace enzo::mpi {

inline bool sparse_nbx_enabled() noexcept {
  return !env_equals("ENZO_MPI_SPARSE_MODE", "alltoall");
}

#ifdef USE_MPI
namespace detail {

inline int &nbx_epoch_keyval() noexcept {
  static int kv = MPI_KEYVAL_INVALID;
  return kv;
}

// Finalize callback registered via register_finalize_callback to delete the NBX
// tag-epoch attribute on MPI_COMM_WORLD and free nbx_epoch_keyval(). Guarded by
// MPI_Finalized and resets the keyval to MPI_KEYVAL_INVALID for idempotent teardown.
inline void cleanup_nbx_world_epoch_attr() noexcept {
  int &kv = nbx_epoch_keyval();
  if (kv == MPI_KEYVAL_INVALID) {
    return;
  }
  int finalized = 0;
  MPI_Finalized(&finalized);
  if (!finalized) {
    MPI_Comm_delete_attr(MPI_COMM_WORLD, kv);
    MPI_Comm_free_keyval(&kv);
  }
  kv = MPI_KEYVAL_INVALID;
}

// Rotates per-(comm, base_tag) NBX tags across 4 disjoint windows of stride 4096
// (staying strictly below the MPI-mandated minimum MPI_TAG_UB >= 32767) so a fast
// rank completing epoch e's non-blocking MPI_Ibarrier and entering epoch e+1 can
// never have its epoch-(e+1) MPI_Issend matched by a slower rank's final
// MPI_Improbe poll in epoch e.
inline int next_nbx_epoch_tag(MPI_Comm comm, int base_tag) {
  using TagEpochMap = std::unordered_map<int, std::uint32_t>;
  int &kv = nbx_epoch_keyval();
  if (kv == MPI_KEYVAL_INVALID) {
    auto delete_fn = [](MPI_Comm, int, void *attr_val, void *) -> int {
      delete static_cast<TagEpochMap *>(attr_val);
      return MPI_SUCCESS;
    };
    MPI_Comm_create_keyval(MPI_COMM_NULL_COPY_FN, +delete_fn, &kv, nullptr);
    register_finalize_callback(&cleanup_nbx_world_epoch_attr);
  }
  void *attr_ptr = nullptr;
  int flag = 0;
  MPI_Comm_get_attr(comm, kv, &attr_ptr, &flag);
  TagEpochMap *epoch_map = nullptr;
  if (!flag || attr_ptr == nullptr) {
    epoch_map = new TagEpochMap();
    MPI_Comm_set_attr(comm, kv, epoch_map);
  } else {
    epoch_map = static_cast<TagEpochMap *>(attr_ptr);
  }
  const std::uint32_t ep = (*epoch_map)[base_tag]++;
  constexpr int kEpochTagStride = 4096;
  if (base_tag >= 0 && base_tag < kEpochTagStride) {
    return base_tag + static_cast<int>(ep & 3U) * kEpochTagStride;
  }
  return base_tag;
}

}  // namespace detail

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
//   Step 3: Enter non-blocking MPI_Ibarrier while continuing to drain arrivals until
//     global termination proves no further epoch-e messages remain in flight.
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
  tag = detail::next_nbx_epoch_tag(comm, tag);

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

  // Step 3: Enter MPI_Ibarrier while continuing to drain arrivals; completion proves
  // every rank posted all Issends and no epoch-e messages remain in flight.
  MPI_Request barrier_req = MPI_REQUEST_NULL;
  if (MPI_Ibarrier(nbx_comm, &barrier_req) != MPI_SUCCESS) {
    ENZO_FAIL("SparseExchangeNBX: MPI_Ibarrier failed.\n");
  }
  int done = 0;
  while (!done) {
    poll_incoming();
    if (MPI_Test(&barrier_req, &done, MPI_STATUS_IGNORE) != MPI_SUCCESS) {
      ENZO_FAIL("SparseExchangeNBX: MPI_Test on barrier failed.\n");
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
