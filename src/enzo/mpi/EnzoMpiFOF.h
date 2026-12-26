/***********************************************************************
/
/  SHARED NON-BLOCKING MPI-3 PRIMITIVES FOR INLINE FOF & P-GROUPFINDER
/
/  PURPOSE:
/    Self-contained C++20/MPI-3 header shared between src/enzo/FOF*.C and
/    src/P-GroupFinder/ sources. Depends strictly on <mpi.h> (when USE_MPI is
/    defined), src/include/ headers, and standard C++ headers—with zero
/    dependency on macros_and_parameters.h, ErrorExceptions.h, or enzo_lib.
/    Include this header BEFORE "allvars.h" in P-GroupFinder sources.
/
************************************************************************/

#ifndef ENZO_MPI_FOF_H_
#define ENZO_MPI_FOF_H_

#ifdef USE_MPI
#include <mpi.h>
#endif

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <limits>
#include <utility>
#include <vector>

#include "EnzoFormat.h"
#include "EnzoMpiTags.h"
#include "EnzoTraits.h"
#include "EnzoTypes.h"

namespace enzo::mpi::fof {

inline constexpr std::size_t kMaxChunkElems =
    static_cast<std::size_t>(std::numeric_limits<int>::max() / 2);

inline int compute_slab_index(double pos_x, double box_size, int ntasks) noexcept {
  if (ntasks <= 1 || !(box_size > 0.0) || !std::isfinite(pos_x)) {
    return 0;
  }
  const int raw = static_cast<int>((pos_x / box_size) * static_cast<double>(ntasks));
  return std::clamp(raw, 0, ntasks - 1);
}

#ifdef USE_MPI

[[noreturn]] inline void abort_mpi(MPI_Comm comm, const char *where, int err) noexcept {
  enzo::print(stderr, "enzo::mpi::fof::{}: MPI error {}\n", where, err);
  std::fflush(stderr);
  MPI_Abort(comm, EXIT_FAILURE);
  std::abort();
}

template <typename T>
struct ScopedDatatype {
  static_assert(sizeof(T) <= static_cast<std::size_t>(std::numeric_limits<int>::max()),
                "Element size exceeds 32-bit MPI_Type_contiguous byte count");

  MPI_Datatype type = MPI_DATATYPE_NULL;

  // Commits a contiguous MPI_BYTE datatype matching sizeof(T) on comm,
  // aborting via abort_mpi if MPI_Type_contiguous or MPI_Type_commit fails.
  explicit ScopedDatatype(MPI_Comm comm = MPI_COMM_WORLD) {
    int err = MPI_Type_contiguous(static_cast<int>(sizeof(T)), MPI_BYTE, &type);
    if (err != MPI_SUCCESS) {
      abort_mpi(comm, "ScopedDatatype::MPI_Type_contiguous", err);
    }
    err = MPI_Type_commit(&type);
    if (err != MPI_SUCCESS) {
      abort_mpi(comm, "ScopedDatatype::MPI_Type_commit", err);
    }
  }

  // Frees the committed MPI_Datatype unless MPI_Finalized is already true, then
  // clears type to MPI_DATATYPE_NULL.
  ~ScopedDatatype() noexcept {
    if (type != MPI_DATATYPE_NULL) {
      int finalized = 0;
      MPI_Finalized(&finalized);
      if (!finalized) {
        MPI_Type_free(&type);
      }
      type = MPI_DATATYPE_NULL;
    }
  }

  ScopedDatatype(const ScopedDatatype &) = delete;
  ScopedDatatype &operator=(const ScopedDatatype &) = delete;
};

// Splits transfers exceeding kMaxChunkElems (INT_MAX / 2) into 32-bit-count-safe
// MPI_Isend calls and appends their requests to reqs. Caller must keep buf
// valid until all appended requests complete.
template <typename T>
inline void isend_elems(const T *buf, std::size_t count, MPI_Datatype dtype, int dest, int tag,
                        MPI_Comm comm, std::vector<MPI_Request> &reqs) {
  std::size_t offset = 0;
  while (offset < count) {
    const std::size_t chunk = std::min(count - offset, kMaxChunkElems);
    MPI_Request req = MPI_REQUEST_NULL;
    const int err = MPI_Isend(buf + offset, static_cast<int>(chunk), dtype, dest, tag, comm, &req);
    if (err != MPI_SUCCESS) {
      abort_mpi(comm, "isend_elems", err);
    }
    reqs.push_back(req);
    offset += chunk;
  }
}

// Synchronous MPI_Issend counterpart to isend_elems, chunked at kMaxChunkElems.
// Completion guarantees the peer has posted a matching receive (used by NBX).
template <typename T>
inline void issend_elems(const T *buf, std::size_t count, MPI_Datatype dtype, int dest, int tag,
                         MPI_Comm comm, std::vector<MPI_Request> &reqs) {
  std::size_t offset = 0;
  while (offset < count) {
    const std::size_t chunk = std::min(count - offset, kMaxChunkElems);
    MPI_Request req = MPI_REQUEST_NULL;
    const int err = MPI_Issend(buf + offset, static_cast<int>(chunk), dtype, dest, tag, comm, &req);
    if (err != MPI_SUCCESS) {
      abort_mpi(comm, "issend_elems", err);
    }
    reqs.push_back(req);
    offset += chunk;
  }
}

// Chunked MPI_Irecv counterpart to isend_elems, splitting counts above
// kMaxChunkElems into 32-bit-count-safe requests appended to reqs.
template <typename T>
inline void irecv_elems(T *buf, std::size_t count, MPI_Datatype dtype, int source, int tag,
                        MPI_Comm comm, std::vector<MPI_Request> &reqs) {
  std::size_t offset = 0;
  while (offset < count) {
    const std::size_t chunk = std::min(count - offset, kMaxChunkElems);
    MPI_Request req = MPI_REQUEST_NULL;
    const int err =
        MPI_Irecv(buf + offset, static_cast<int>(chunk), dtype, source, tag, comm, &req);
    if (err != MPI_SUCCESS) {
      abort_mpi(comm, "irecv_elems", err);
    }
    reqs.push_back(req);
    offset += chunk;
  }
}

// Broadcasts count elements of T from root in chunks up to kMaxChunkElems
// using a temporary ScopedDatatype<T>. No-op when ntasks <= 1 or count == 0.
template <typename T>
inline void bcast_elems(T *buf, std::size_t count, int root, MPI_Comm comm) {
  int ntasks = 1;
  MPI_Comm_size(comm, &ntasks);
  if (ntasks <= 1 || count == 0) {
    return;
  }
  ScopedDatatype<T> dtype(comm);
  std::size_t offset = 0;
  while (offset < count) {
    const std::size_t chunk = std::min(count - offset, kMaxChunkElems);
    const int err = MPI_Bcast(buf + offset, static_cast<int>(chunk), dtype.type, root, comm);
    if (err != MPI_SUCCESS) {
      abort_mpi(comm, "bcast_elems", err);
    }
    offset += chunk;
  }
}

// Waits on all requests in reqs, aborting via abort_mpi tagged with where on
// error, and clears reqs. No-op when reqs is empty.
inline void waitall_checked(std::vector<MPI_Request> &reqs, MPI_Comm comm, const char *where) {
  if (reqs.empty()) {
    return;
  }
  const int err = MPI_Waitall(static_cast<int>(reqs.size()), reqs.data(), MPI_STATUSES_IGNORE);
  if (err != MPI_SUCCESS) {
    abort_mpi(comm, where, err);
  }
  reqs.clear();
}

#endif  // USE_MPI

// ---------------------------------------------------------------------------
// 1. Dual-tag non-blocking periodic 1D slab halo exchange.
//    Writes [from_right (0 .. n_from_right - 1),
//            from_left  (n_from_right .. n_from_right + n_from_left - 1)]
//    into recv_buf and returns (n_from_right + n_from_left).
//    Collision-free at NTask == 2 (left_task == right_task) via distinct
//    directional tags kFofRingLeft and kFofRingRight.
// ---------------------------------------------------------------------------
template <typename PartT>
inline std::size_t exchange_slab_halos([[maybe_unused]] const PartT *buf_to_left,
                                       [[maybe_unused]] std::size_t n_to_left,
                                       [[maybe_unused]] const PartT *buf_to_right,
                                       [[maybe_unused]] std::size_t n_to_right,
                                       [[maybe_unused]] PartT *recv_buf, std::size_t n_from_right,
                                       std::size_t n_from_left, [[maybe_unused]] int left_task,
                                       [[maybe_unused]] int right_task, [[maybe_unused]] int ntasks
#ifdef USE_MPI
                                       ,
                                       MPI_Comm comm = MPI_COMM_WORLD
#endif
) {
  const std::size_t total_recv = n_from_right + n_from_left;
  if (ntasks <= 1) {
    if (n_from_right > 0 && buf_to_left != nullptr && recv_buf != nullptr) {
      std::copy_n(buf_to_left, n_from_right, recv_buf);
    }
    if (n_from_left > 0 && buf_to_right != nullptr && recv_buf != nullptr) {
      std::copy_n(buf_to_right, n_from_left, recv_buf + n_from_right);
    }
    return total_recv;
  }

#ifdef USE_MPI
  // Post receives before sends using distinct kFofRingLeft/kFofRingRight tags
  // so NTask == 2 (left_task == right_task) never cross-matches halo halves.
  ScopedDatatype<PartT> part_type(comm);
  std::vector<MPI_Request> reqs;
  reqs.reserve(4);

  if (n_from_right > 0) {
    irecv_elems(recv_buf, n_from_right, part_type.type, right_task, Tag::kFofRingLeft, comm, reqs);
  }
  if (n_from_left > 0) {
    irecv_elems(recv_buf + n_from_right, n_from_left, part_type.type, left_task, Tag::kFofRingRight,
                comm, reqs);
  }
  if (n_to_left > 0) {
    isend_elems(buf_to_left, n_to_left, part_type.type, left_task, Tag::kFofRingLeft, comm, reqs);
  }
  if (n_to_right > 0) {
    isend_elems(buf_to_right, n_to_right, part_type.type, right_task, Tag::kFofRingRight, comm,
                reqs);
  }

  waitall_checked(reqs, comm, "exchange_slab_halos");
#endif
  return total_recv;
}

// ---------------------------------------------------------------------------
// 2. Sparse NBX group-particle gather onto rank `dest`.
//    Only non-destination ranks with nlocal > 0 transmit (via MPI_Issend).
//    Assembles [dest's local particles, then remote source ranks 0 .. ntasks-1
//    (src != dest) in ascending source-rank order] into out_buf on rank `dest`,
//    preserving the exact legacy get_particles ordering (including out_buf[0]
//    recentering origin when dest != 0). Returns total gathered count on `dest`.
// ---------------------------------------------------------------------------
template <typename PartT>
inline int gather_group_particles_nbx(int dest, const PartT *local_buf, int nlocal, PartT *out_buf,
                                      int this_task, int ntasks
#ifdef USE_MPI
                                      ,
                                      MPI_Comm comm = MPI_COMM_WORLD
#endif
) {
  if (ntasks <= 1) {
    if (this_task == dest && nlocal > 0 && local_buf != nullptr && out_buf != nullptr) {
      std::copy_n(local_buf, static_cast<std::size_t>(nlocal), out_buf);
    }
    return (this_task == dest) ? nlocal : 0;
  }

#ifdef USE_MPI
  ScopedDatatype<PartT> part_type(comm);

  if (this_task == dest) {
    std::size_t cursor = 0;
    if (nlocal > 0 && local_buf != nullptr && out_buf != nullptr) {
      std::copy_n(local_buf, static_cast<std::size_t>(nlocal), out_buf);
      cursor = static_cast<std::size_t>(nlocal);
    }

    // Collect MPI_ANY_SOURCE chunks into per-source-rank buckets so final output
    // order stays deterministic regardless of network arrival order.
    std::vector<std::vector<PartT>> buckets(static_cast<std::size_t>(ntasks));
    auto drain_incoming = [&]() {
      int flag = 0;
      do {
        MPI_Message msg = MPI_MESSAGE_NULL;
        MPI_Status status{};
        const int prc =
            MPI_Improbe(MPI_ANY_SOURCE, Tag::kFofGroupParticlesNbx, comm, &flag, &msg, &status);
        if (prc != MPI_SUCCESS) {
          abort_mpi(comm, "gather_group_particles_nbx::MPI_Improbe", prc);
        }
        if (flag) {
          int count = 0;
          MPI_Get_count(&status, part_type.type, &count);
          if (count > 0 && status.MPI_SOURCE >= 0 && status.MPI_SOURCE < ntasks) {
            auto &bucket = buckets[static_cast<std::size_t>(status.MPI_SOURCE)];
            const std::size_t old_sz = bucket.size();
            bucket.resize(old_sz + static_cast<std::size_t>(count));
            const int mrc =
                MPI_Mrecv(bucket.data() + old_sz, count, part_type.type, &msg, MPI_STATUS_IGNORE);
            if (mrc != MPI_SUCCESS) {
              abort_mpi(comm, "gather_group_particles_nbx::MPI_Mrecv", mrc);
            }
          } else {
            const int mrc = MPI_Mrecv(nullptr, 0, part_type.type, &msg, MPI_STATUS_IGNORE);
            if (mrc != MPI_SUCCESS) {
              abort_mpi(comm, "gather_group_particles_nbx::MPI_Mrecv_empty", mrc);
            }
          }
        }
      } while (flag);
    };

    // NBX consensus on dest: poll incoming chunks until MPI_Ibarrier completes,
    // then run one final drain for synchronous sends posted prior to entry.
    MPI_Request ibar_req = MPI_REQUEST_NULL;
    const int brc = MPI_Ibarrier(comm, &ibar_req);
    if (brc != MPI_SUCCESS) {
      abort_mpi(comm, "gather_group_particles_nbx::MPI_Ibarrier_dest", brc);
    }

    int bar_done = 0;
    while (!bar_done) {
      drain_incoming();
      const int trc = MPI_Test(&ibar_req, &bar_done, MPI_STATUS_IGNORE);
      if (trc != MPI_SUCCESS) {
        abort_mpi(comm, "gather_group_particles_nbx::MPI_Test_dest", trc);
      }
    }
    drain_incoming();

    // Flatten buckets in ascending source-rank order (excluding dest) to match
    // legacy get_particles ordering identically.
    for (int src = 0; src < ntasks; ++src) {
      if (src == dest) {
        continue;
      }
      const auto &bucket = buckets[static_cast<std::size_t>(src)];
      if (!bucket.empty() && out_buf != nullptr) {
        std::copy(bucket.begin(), bucket.end(), out_buf + cursor);
        cursor += bucket.size();
      }
    }
    return static_cast<int>(cursor);
  }

  // Non-destination sender: transmit only when non-empty via MPI_Issend, wait
  // until dest matches every chunk, then enter MPI_Ibarrier to signal done.
  std::vector<MPI_Request> send_reqs;
  if (nlocal > 0 && local_buf != nullptr) {
    issend_elems(local_buf, static_cast<std::size_t>(nlocal), part_type.type, dest,
                 Tag::kFofGroupParticlesNbx, comm, send_reqs);
  }

  if (!send_reqs.empty()) {
    int sends_done = 0;
    while (!sends_done) {
      const int trc = MPI_Testall(static_cast<int>(send_reqs.size()), send_reqs.data(), &sends_done,
                                  MPI_STATUSES_IGNORE);
      if (trc != MPI_SUCCESS) {
        abort_mpi(comm, "gather_group_particles_nbx::MPI_Testall_sender", trc);
      }
    }
    send_reqs.clear();
  }

  MPI_Request ibar_req = MPI_REQUEST_NULL;
  const int brc = MPI_Ibarrier(comm, &ibar_req);
  if (brc != MPI_SUCCESS) {
    abort_mpi(comm, "gather_group_particles_nbx::MPI_Ibarrier_sender", brc);
  }
  int bar_done = 0;
  while (!bar_done) {
    const int trc = MPI_Test(&ibar_req, &bar_done, MPI_STATUS_IGNORE);
    if (trc != MPI_SUCCESS) {
      abort_mpi(comm, "gather_group_particles_nbx::MPI_Test_sender", trc);
    }
  }
  return 0;
#else
  return 0;
#endif
}

// ---------------------------------------------------------------------------
// 3. Non-blocking group-catalogue gather onto rank 0 (skipping empty ranks).
// ---------------------------------------------------------------------------
template <typename GrDataT>
inline void gather_catalogue_root(const GrDataT *local_groups, int ngroups,
                                  [[maybe_unused]] const int *ngroups_list, GrDataT *all_groups,
                                  int this_task, int ntasks
#ifdef USE_MPI
                                  ,
                                  MPI_Comm comm = MPI_COMM_WORLD
#endif
) {
  if (this_task == 0 && ngroups > 0 && local_groups != nullptr && all_groups != nullptr) {
    std::copy_n(local_groups, static_cast<std::size_t>(ngroups), all_groups);
  }
  if (ntasks <= 1) {
    return;
  }

#ifdef USE_MPI
  ScopedDatatype<GrDataT> gr_type(comm);
  std::vector<MPI_Request> reqs;
  if (this_task == 0) {
    std::size_t offset = static_cast<std::size_t>(std::max(0, ngroups));
    for (int i = 1; i < ntasks; ++i) {
      const int cnt = (ngroups_list != nullptr) ? ngroups_list[i] : 0;
      if (cnt > 0) {
        irecv_elems(all_groups + offset, static_cast<std::size_t>(cnt), gr_type.type, i,
                    Tag::kFofCatalogueGather, comm, reqs);
        offset += static_cast<std::size_t>(cnt);
      }
    }
  } else if (ngroups > 0 && local_groups != nullptr) {
    isend_elems(local_groups, static_cast<std::size_t>(ngroups), gr_type.type, 0,
                Tag::kFofCatalogueGather, comm, reqs);
  }
  waitall_checked(reqs, comm, "gather_catalogue_root");
#endif
}

// ---------------------------------------------------------------------------
// 4. Non-blocking subfind batch gather onto rank 0.
//    Workers 1 <= this_task < batch_tasks post chunk-safe non-blocking sends
//    for their packed metadata header [nsubs, sublen..., suboffset...] and
//    particle payload immediately, overlapping transfer while rank 0 processes
//    task == 0 and streams task = 1 .. batch_tasks - 1 in deterministic order.
// ---------------------------------------------------------------------------
template <typename PartT, typename OnRootGroupFn>
inline void gather_subfind_batch_root(int batch_tasks, int this_task, int local_nsubs,
                                      int *local_sublen, int *local_suboffset, PartT *local_pbuf,
                                      const int *batch_group_lens, OnRootGroupFn &&on_root_group
#ifdef USE_MPI
                                      ,
                                      MPI_Comm comm = MPI_COMM_WORLD
#endif
) {
  if (batch_tasks <= 0) {
    return;
  }

  if (this_task == 0) {
    on_root_group(0, local_nsubs, local_sublen, local_suboffset, local_pbuf, batch_group_lens[0]);
#ifdef USE_MPI
    if (batch_tasks > 1) {
      ScopedDatatype<PartT> part_type(comm);
      std::vector<int> meta_buf;
      std::vector<int> worker_sublen;
      std::vector<int> worker_suboffset;
      std::vector<PartT> worker_pbuf;
      std::vector<MPI_Request> reqs;

      // Stream workers 1 .. batch_tasks - 1 in deterministic order, pre-posting
      // payload receives while matched-probing each variable-size header.
      for (int task = 1; task < batch_tasks; ++task) {
        const int grp_len = std::max(0, batch_group_lens[task]);
        worker_pbuf.resize(static_cast<std::size_t>(grp_len));
        reqs.clear();

        if (grp_len > 0) {
          irecv_elems(worker_pbuf.data(), static_cast<std::size_t>(grp_len), part_type.type, task,
                      Tag::kFofSubfindPayload, comm, reqs);
        }

        int flag = 0;
        MPI_Message msg = MPI_MESSAGE_NULL;
        MPI_Status status{};
        while (!flag) {
          const int prc = MPI_Improbe(task, Tag::kFofSubfindMeta, comm, &flag, &msg, &status);
          if (prc != MPI_SUCCESS) {
            abort_mpi(comm, "gather_subfind_batch_root::MPI_Improbe", prc);
          }
        }
        int meta_count = 0;
        MPI_Get_count(&status, MPI_INT, &meta_count);
        if (meta_count < 1) {
          abort_mpi(comm, "gather_subfind_batch_root::invalid_meta_count", MPI_ERR_COUNT);
        }
        meta_buf.resize(static_cast<std::size_t>(meta_count));
        MPI_Request meta_req = MPI_REQUEST_NULL;
        const int mrc = MPI_Imrecv(meta_buf.data(), meta_count, MPI_INT, &msg, &meta_req);
        if (mrc != MPI_SUCCESS) {
          abort_mpi(comm, "gather_subfind_batch_root::MPI_Imrecv", mrc);
        }
        reqs.push_back(meta_req);

        // Validate packed header layout [nsubs, sublen..., suboffset...] once
        // payload and metadata both arrive, then forward slices to callback.
        waitall_checked(reqs, comm, "gather_subfind_batch_root::root_waitall");

        const int w_nsubs = std::max(0, meta_buf[0]);
        if (static_cast<std::size_t>(meta_count) < 1u + 2u * static_cast<std::size_t>(w_nsubs)) {
          abort_mpi(comm, "gather_subfind_batch_root::truncated_meta", MPI_ERR_TRUNCATE);
        }
        worker_sublen.assign(meta_buf.begin() + 1, meta_buf.begin() + 1 + w_nsubs);
        worker_suboffset.assign(meta_buf.begin() + 1 + w_nsubs, meta_buf.begin() + 1 + 2 * w_nsubs);

        on_root_group(task, w_nsubs, w_nsubs > 0 ? worker_sublen.data() : nullptr,
                      w_nsubs > 0 ? worker_suboffset.data() : nullptr,
                      grp_len > 0 ? worker_pbuf.data() : nullptr, grp_len);
      }
    }
#endif
    return;
  }

#ifdef USE_MPI
  // Worker rank packs metadata and posts metadata + payload non-blockingly so
  // transfer overlaps with rank 0 processing task 0 and earlier workers.
  if (this_task >= 1 && this_task < batch_tasks) {
    ScopedDatatype<PartT> part_type(comm);
    const int safe_nsubs = std::max(0, local_nsubs);
    std::vector<int> meta_buf(1u + 2u * static_cast<std::size_t>(safe_nsubs), 0);
    meta_buf[0] = safe_nsubs;
    if (safe_nsubs > 0) {
      std::copy_n(local_sublen, static_cast<std::size_t>(safe_nsubs), meta_buf.data() + 1);
      std::copy_n(local_suboffset, static_cast<std::size_t>(safe_nsubs),
                  meta_buf.data() + 1 + safe_nsubs);
    }

    std::vector<MPI_Request> reqs;
    MPI_Request meta_req = MPI_REQUEST_NULL;
    const int mrc = MPI_Isend(meta_buf.data(), static_cast<int>(meta_buf.size()), MPI_INT, 0,
                              Tag::kFofSubfindMeta, comm, &meta_req);
    if (mrc != MPI_SUCCESS) {
      abort_mpi(comm, "gather_subfind_batch_root::MPI_Isend_meta", mrc);
    }
    reqs.push_back(meta_req);

    const int grp_len = std::max(0, batch_group_lens[this_task]);
    if (grp_len > 0 && local_pbuf != nullptr) {
      isend_elems(local_pbuf, static_cast<std::size_t>(grp_len), part_type.type, 0,
                  Tag::kFofSubfindPayload, comm, reqs);
    }

    waitall_checked(reqs, comm, "gather_subfind_batch_root::worker_waitall");
  }
#endif
}

// ---------------------------------------------------------------------------
// 5. Streaming NBX root-to-slabs particle scatter for P-GroupFinder input I/O.
//    - Clamps target slab = std::clamp(int((pos_x / box_size) * ntasks), 0, ntasks - 1)
//      to guard pos_x == box_size boundary particles.
//    - Bounds root's in-flight MPI_Issend memory to a fixed pool of (2 * ntasks)
//      buffers of `slab_buf_size` elements, reaping via MPI_Testsome and
//      blocking via MPI_Waitsome only when all slots are simultaneously active.
//    - Workers drain via MPI_Improbe + MPI_Mrecv and terminate via MPI_Ibarrier.
// ---------------------------------------------------------------------------
template <typename PartT, typename RootProduceFn>
inline int scatter_input_slabs_nbx(PartT *local_dest_zero_based, int max_local_capacity,
                                   [[maybe_unused]] double box_size, int this_task, int ntasks,
                                   [[maybe_unused]] std::size_t slab_buf_size,
                                   RootProduceFn &&produce_on_root
#ifdef USE_MPI
                                   ,
                                   MPI_Comm comm = MPI_COMM_WORLD
#endif
) {
  int nlocal = 0;

  if (ntasks <= 1) {
    if (this_task == 0) {
      auto emit = [&](const PartT &part) {
        if (local_dest_zero_based == nullptr ||
            (max_local_capacity > 0 && nlocal >= max_local_capacity)) {
          enzo::print(stderr,
                      "enzo::mpi::fof::scatter_input_slabs_nbx: local capacity {} exceeded\n",
                      max_local_capacity);
          std::abort();
        }
        local_dest_zero_based[nlocal++] = part;
      };
      produce_on_root(emit);
    }
    return nlocal;
  }

#ifdef USE_MPI
  const std::size_t chunk_cap = std::clamp<std::size_t>(slab_buf_size, 1, kMaxChunkElems);
  ScopedDatatype<PartT> part_type(comm);

  if (this_task == 0) {
    // Allocate a bounded ring pool of 2 * ntasks send buffers to cap peak
    // in-flight memory on root while overlapping slab transfers.
    const std::size_t pool_size = 2u * static_cast<std::size_t>(ntasks);
    std::vector<std::vector<PartT>> slot_buffers(pool_size);
    std::vector<MPI_Request> slot_reqs(pool_size, MPI_REQUEST_NULL);
    std::vector<int> free_slots;
    free_slots.reserve(pool_size);
    for (std::size_t s = 0; s < pool_size; ++s) {
      slot_buffers[s].reserve(chunk_cap);
      free_slots.push_back(static_cast<int>(s));
    }

    std::vector<int> completed_idx(pool_size, 0);
    std::size_t active_reqs = 0;

    // Reap completed sends non-blockingly via MPI_Testsome, blocking in
    // MPI_Waitsome only when all 2 * ntasks pool slots are simultaneously busy.
    auto reap_slots = [&](bool must_free_one) {
      if (active_reqs == 0) {
        return;
      }
      int outcount = 0;
      const int rc = must_free_one
                         ? MPI_Waitsome(static_cast<int>(pool_size), slot_reqs.data(), &outcount,
                                        completed_idx.data(), MPI_STATUSES_IGNORE)
                         : MPI_Testsome(static_cast<int>(pool_size), slot_reqs.data(), &outcount,
                                        completed_idx.data(), MPI_STATUSES_IGNORE);
      if (rc != MPI_SUCCESS) {
        abort_mpi(comm, "scatter_input_slabs_nbx::reap_slots", rc);
      }
      if (outcount != MPI_UNDEFINED && outcount > 0) {
        for (int k = 0; k < outcount; ++k) {
          const int idx = completed_idx[static_cast<std::size_t>(k)];
          slot_buffers[static_cast<std::size_t>(idx)].clear();
          free_slots.push_back(idx);
          --active_reqs;
        }
      }
    };

    std::vector<std::vector<PartT>> staging(static_cast<std::size_t>(ntasks));
    for (int s = 1; s < ntasks; ++s) {
      staging[static_cast<std::size_t>(s)].reserve(chunk_cap);
    }

    auto flush_slab = [&](int slab) {
      auto &vec = staging[static_cast<std::size_t>(slab)];
      if (vec.empty()) {
        return;
      }
      reap_slots(/*must_free_one=*/false);
      while (free_slots.empty()) {
        reap_slots(/*must_free_one=*/true);
      }
      const int slot = free_slots.back();
      free_slots.pop_back();
      auto &slot_buf = slot_buffers[static_cast<std::size_t>(slot)];
      slot_buf.swap(vec);
      vec.clear();
      vec.reserve(chunk_cap);

      const int src =
          MPI_Issend(slot_buf.data(), static_cast<int>(slot_buf.size()), part_type.type, slab,
                     Tag::kFofInputScatterNbx, comm, &slot_reqs[static_cast<std::size_t>(slot)]);
      if (src != MPI_SUCCESS) {
        abort_mpi(comm, "scatter_input_slabs_nbx::MPI_Issend", src);
      }
      ++active_reqs;
    };

    // Route each particle to its clamped X-slab (pos_x == box_size maps to
    // ntasks - 1); slab 0 writes directly, remote slabs flush at chunk_cap.
    auto emit = [&](const PartT &part) {
      const int slab = compute_slab_index(static_cast<double>(part.Pos[0]), box_size, ntasks);
      if (slab == 0) {
        if (local_dest_zero_based == nullptr ||
            (max_local_capacity > 0 && nlocal >= max_local_capacity)) {
          abort_mpi(comm, "scatter_input_slabs_nbx::root_capacity_exceeded", MPI_ERR_TRUNCATE);
        }
        local_dest_zero_based[nlocal++] = part;
      } else {
        auto &vec = staging[static_cast<std::size_t>(slab)];
        vec.push_back(part);
        if (vec.size() >= chunk_cap) {
          flush_slab(slab);
        }
      }
    };

    // Produce all input particles, flush partial slab buffers, drain all
    // in-flight MPI_Issend slots, and enter MPI_Ibarrier to release workers.
    produce_on_root(emit);

    for (int slab = 1; slab < ntasks; ++slab) {
      flush_slab(slab);
    }

    if (active_reqs > 0) {
      const int wrc =
          MPI_Waitall(static_cast<int>(pool_size), slot_reqs.data(), MPI_STATUSES_IGNORE);
      if (wrc != MPI_SUCCESS) {
        abort_mpi(comm, "scatter_input_slabs_nbx::MPI_Waitall", wrc);
      }
    }

    MPI_Request ibar_req = MPI_REQUEST_NULL;
    const int brc = MPI_Ibarrier(comm, &ibar_req);
    if (brc != MPI_SUCCESS) {
      abort_mpi(comm, "scatter_input_slabs_nbx::MPI_Ibarrier_root", brc);
    }
    const int wbar = MPI_Wait(&ibar_req, MPI_STATUS_IGNORE);
    if (wbar != MPI_SUCCESS) {
      abort_mpi(comm, "scatter_input_slabs_nbx::MPI_Wait_barrier_root", wbar);
    }
    return nlocal;
  }

  // Worker rank (this_task > 0): drain incoming chunks via MPI_Improbe + MPI_Mrecv
  // until root completes all MPI_Issend transfers and enters MPI_Ibarrier.
  auto drain_worker = [&]() {
    int flag = 0;
    do {
      MPI_Message msg = MPI_MESSAGE_NULL;
      MPI_Status status{};
      const int prc = MPI_Improbe(0, Tag::kFofInputScatterNbx, comm, &flag, &msg, &status);
      if (prc != MPI_SUCCESS) {
        abort_mpi(comm, "scatter_input_slabs_nbx::MPI_Improbe", prc);
      }
      if (flag) {
        int count = 0;
        MPI_Get_count(&status, part_type.type, &count);
        if (count > 0) {
          // Guard worker destination capacity before MPI_Mrecv; zero-count
          // messages are drained separately to clear the MPI envelope.
          if (local_dest_zero_based == nullptr ||
              (max_local_capacity > 0 && nlocal + count > max_local_capacity)) {
            abort_mpi(comm, "scatter_input_slabs_nbx::worker_capacity_exceeded", MPI_ERR_TRUNCATE);
          }
          const int mrc = MPI_Mrecv(local_dest_zero_based + nlocal, count, part_type.type, &msg,
                                    MPI_STATUS_IGNORE);
          if (mrc != MPI_SUCCESS) {
            abort_mpi(comm, "scatter_input_slabs_nbx::MPI_Mrecv", mrc);
          }
          nlocal += count;
        } else {
          const int mrc = MPI_Mrecv(nullptr, 0, part_type.type, &msg, MPI_STATUS_IGNORE);
          if (mrc != MPI_SUCCESS) {
            abort_mpi(comm, "scatter_input_slabs_nbx::MPI_Mrecv_empty", mrc);
          }
        }
      }
    } while (flag);
  };

  // Poll drain_worker() until root completes its sends and releases MPI_Ibarrier,
  // then run a final drain for chunks matched during barrier teardown.
  MPI_Request ibar_req = MPI_REQUEST_NULL;
  const int brc = MPI_Ibarrier(comm, &ibar_req);
  if (brc != MPI_SUCCESS) {
    abort_mpi(comm, "scatter_input_slabs_nbx::MPI_Ibarrier_worker", brc);
  }
  int bar_done = 0;
  while (!bar_done) {
    drain_worker();
    const int trc = MPI_Test(&ibar_req, &bar_done, MPI_STATUS_IGNORE);
    if (trc != MPI_SUCCESS) {
      abort_mpi(comm, "scatter_input_slabs_nbx::MPI_Test_worker", trc);
    }
  }
  drain_worker();
  return nlocal;
#else
  return nlocal;
#endif
}

}  // namespace enzo::mpi::fof

#endif  // ENZO_MPI_FOF_H_
