/***********************************************************************
/
/  MPI-3 DISTRIBUTED-GRAPH NEIGHBORHOOD COLLECTIVES
/
/  PURPOSE:
/    Caches MPI_Dist_graph_create_adjacent communicators over sorted unique
/    neighbor sets and exposes non-blocking MPI_Ineighbor_alltoallv /
/    MPI_Ineighbor_alltoallw with automatic large-count fallback and an
/    ENZO_MPI_NEIGHBORHOOD=1|0 A/B toggle.
/
************************************************************************/

#ifndef ENZO_MPI_NEIGHBORHOOD_H_
#define ENZO_MPI_NEIGHBORHOOD_H_

#ifdef USE_MPI
#include <mpi.h>
#endif

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <map>
#include <memory>
#include <utility>
#include <vector>

#include "ErrorExceptions.h"
#include "mpi/EnzoMpi.h"

namespace enzo::mpi {

inline bool neighborhood_collectives_enabled() noexcept {
  return env_flag_enabled("ENZO_MPI_NEIGHBORHOOD", true);
}

#ifdef USE_MPI
inline bool spans_fit_i32(const std::vector<std::size_t> &counts,
                          const std::vector<std::size_t> &displs) noexcept {
  for (std::size_t i = 0; i < counts.size(); ++i) {
    if (counts[i] > kLargeChunkLimit || displs[i] > kLargeChunkLimit) {
      return false;
    }
  }
  return true;
}

inline void post_peer_spans_p2p_async(const void *send_ptr, const std::vector<int> &dst_peers,
                                      const std::vector<std::size_t> &send_counts,
                                      const std::vector<std::size_t> &send_displs, void *recv_ptr,
                                      const std::vector<int> &src_peers,
                                      const std::vector<std::size_t> &recv_counts,
                                      const std::vector<std::size_t> &recv_displs,
                                      MPI_Datatype mpi_type, int tag, MPI_Comm comm,
                                      std::vector<MPI_Request> &reqs_out) {
  const std::size_t elem_bytes = type_extent_bytes(mpi_type);
  auto *rbase = static_cast<std::uint8_t *>(recv_ptr);
  const auto *sbase = static_cast<const std::uint8_t *>(send_ptr);
  for (std::size_t i = 0; i < src_peers.size(); ++i) {
    if (recv_counts[i] > 0) {
      irecv_large(rbase + recv_displs[i] * elem_bytes, recv_counts[i], mpi_type, src_peers[i], tag,
                  comm, reqs_out);
    }
  }
  for (std::size_t i = 0; i < dst_peers.size(); ++i) {
    if (send_counts[i] > 0) {
      isend_large(sbase + send_displs[i] * elem_bytes, send_counts[i], mpi_type, dst_peers[i], tag,
                  comm, reqs_out);
    }
  }
}

template <typename SpanT>
inline void unpack_peer_spans(const std::vector<SpanT> &spans, std::vector<int> &peers,
                              std::vector<std::size_t> &counts, std::vector<std::size_t> &displs) {
  peers.clear();
  counts.clear();
  displs.clear();
  peers.reserve(spans.size());
  counts.reserve(spans.size());
  displs.reserve(spans.size());
  for (const SpanT &sp : spans) {
    peers.push_back(sp.peer);
    counts.push_back(sp.count);
    displs.push_back(sp.offset);
  }
}

template <typename SpanT>
inline void post_peer_spans_p2p_async(const void *send_ptr, const std::vector<SpanT> &send_spans,
                                      void *recv_ptr, const std::vector<SpanT> &recv_spans,
                                      MPI_Datatype mpi_type, int tag, MPI_Comm comm,
                                      std::vector<MPI_Request> &reqs_out) {
  std::vector<int> dst_peers, src_peers;
  std::vector<std::size_t> send_counts, send_displs, recv_counts, recv_displs;
  unpack_peer_spans(send_spans, dst_peers, send_counts, send_displs);
  unpack_peer_spans(recv_spans, src_peers, recv_counts, recv_displs);
  post_peer_spans_p2p_async(send_ptr, dst_peers, send_counts, send_displs, recv_ptr, src_peers,
                            recv_counts, recv_displs, mpi_type, tag, comm, reqs_out);
}
#endif  // USE_MPI

class NeighborhoodGraphPlan {
 public:
  NeighborhoodGraphPlan() noexcept = default;
  ~NeighborhoodGraphPlan() noexcept { reset(); }

  NeighborhoodGraphPlan(const NeighborhoodGraphPlan &) = delete;
  NeighborhoodGraphPlan &operator=(const NeighborhoodGraphPlan &) = delete;

  NeighborhoodGraphPlan(NeighborhoodGraphPlan &&other) noexcept
      : src_peers_(std::move(other.src_peers_)),
        dst_peers_(std::move(other.dst_peers_)),
        valid_(std::exchange(other.valid_, false)),
        has_any_edge_(std::exchange(other.has_any_edge_, false))
#ifdef USE_MPI
        ,
        graph_comm_(std::exchange(other.graph_comm_, MPI_COMM_NULL)),
        base_comm_(std::exchange(other.base_comm_, MPI_COMM_NULL))
#endif
  {
  }

  NeighborhoodGraphPlan &operator=(NeighborhoodGraphPlan &&other) noexcept {
    if (this != &other) {
      reset();
      src_peers_ = std::move(other.src_peers_);
      dst_peers_ = std::move(other.dst_peers_);
      valid_ = std::exchange(other.valid_, false);
      has_any_edge_ = std::exchange(other.has_any_edge_, false);
#ifdef USE_MPI
      graph_comm_ = std::exchange(other.graph_comm_, MPI_COMM_NULL);
      base_comm_ = std::exchange(other.base_comm_, MPI_COMM_NULL);
#endif
    }
    return *this;
  }

  void reset() noexcept {
#ifdef USE_MPI
    if (graph_comm_ != MPI_COMM_NULL) {
      int finalized = 0;
      MPI_Finalized(&finalized);
      if (!finalized) {
        MPI_Comm_free(&graph_comm_);
      }
      graph_comm_ = MPI_COMM_NULL;
    }
    base_comm_ = MPI_COMM_NULL;
#endif
    src_peers_.clear();
    dst_peers_.clear();
    valid_ = false;
    has_any_edge_ = false;
  }

  bool valid() const noexcept { return valid_; }
  bool has_any_edge() const noexcept { return has_any_edge_; }
  const std::vector<int> &src_peers() const noexcept { return src_peers_; }
  const std::vector<int> &dst_peers() const noexcept { return dst_peers_; }

#ifdef USE_MPI
  // Must be called collectively on base_comm. Deduplicates and sorts peers.
  void build(const std::vector<int> &src_peers, const std::vector<int> &dst_peers,
             MPI_Comm base_comm = MPI_COMM_WORLD) {
    reset();
    base_comm_ = base_comm;
    src_peers_ = src_peers;
    dst_peers_ = dst_peers;
    std::sort(src_peers_.begin(), src_peers_.end());
    src_peers_.erase(std::unique(src_peers_.begin(), src_peers_.end()), src_peers_.end());
    std::sort(dst_peers_.begin(), dst_peers_.end());
    dst_peers_.erase(std::unique(dst_peers_.begin(), dst_peers_.end()), dst_peers_.end());

    int size = 1;
    MPI_Comm_size(base_comm, &size);
    if (size <= 1) {
      valid_ = true;
      return;
    }

    int loc_has_edge = (!src_peers_.empty() || !dst_peers_.empty()) ? 1 : 0;
    int glob_has_edge = loc_has_edge;
    MPI_Allreduce(&loc_has_edge, &glob_has_edge, 1, MPI_INT, MPI_MAX, base_comm);
    has_any_edge_ = (glob_has_edge != 0);

    int dummy_src = 0;
    int dummy_dst = 0;
    const int indeg = static_cast<int>(src_peers_.size());
    const int outdeg = static_cast<int>(dst_peers_.size());
    const int *src_ptr = (indeg > 0) ? src_peers_.data() : &dummy_src;
    const int *dst_ptr = (outdeg > 0) ? dst_peers_.data() : &dummy_dst;

    const int rc = MPI_Dist_graph_create_adjacent(base_comm, indeg, src_ptr, MPI_UNWEIGHTED, outdeg,
                                                  dst_ptr, MPI_UNWEIGHTED, MPI_INFO_NULL,
                                                  /*reorder=*/0, &graph_comm_);
    if (rc != MPI_SUCCESS) {
      ENZO_FAIL("NeighborhoodGraphPlan::build: MPI_Dist_graph_create_adjacent failed.\n");
    }
    valid_ = true;
  }

  bool matches(const std::vector<int> &src_peers, const std::vector<int> &dst_peers) const {
    return valid_ && src_peers_ == src_peers && dst_peers_ == dst_peers;
  }

  // Starts non-blocking homogeneous neighborhood exchange.
  // Automatically falls back to chunked P2P when ENZO_MPI_NEIGHBORHOOD=0 or any
  // rank's count/displacement exceeds INT_MAX / 2 (agreed collectively).
  void exchange_async(const void *send_ptr, const std::vector<std::size_t> &send_counts,
                      const std::vector<std::size_t> &send_displs, void *recv_ptr,
                      const std::vector<std::size_t> &recv_counts,
                      const std::vector<std::size_t> &recv_displs, MPI_Datatype mpi_type, int tag,
                      std::vector<MPI_Request> &reqs_out) const {
    if (!has_any_edge_) {
      return;
    }

    const std::size_t n_src = src_peers_.size();
    const std::size_t n_dst = dst_peers_.size();
    const bool counts_fit_i32 =
        spans_fit_i32(send_counts, send_displs) && spans_fit_i32(recv_counts, recv_displs);

    const bool use_nb_coll = (graph_comm_ != MPI_COMM_NULL && neighborhood_collectives_enabled());
    int all_fit_i32 = counts_fit_i32 ? 1 : 0;
    if (use_nb_coll) {
      MPI_Allreduce(MPI_IN_PLACE, &all_fit_i32, 1, MPI_INT, MPI_LAND, base_comm_);
    }

    if (use_nb_coll && all_fit_i32 != 0) {
      std::vector<int> sc(n_dst > 0 ? n_dst : 1, 0);
      std::vector<int> sd(n_dst > 0 ? n_dst : 1, 0);
      std::vector<int> rc(n_src > 0 ? n_src : 1, 0);
      std::vector<int> rd(n_src > 0 ? n_src : 1, 0);
      for (std::size_t i = 0; i < n_dst; ++i) {
        sc[i] = static_cast<int>(send_counts[i]);
        sd[i] = static_cast<int>(send_displs[i]);
      }
      for (std::size_t i = 0; i < n_src; ++i) {
        rc[i] = static_cast<int>(recv_counts[i]);
        rd[i] = static_cast<int>(recv_displs[i]);
      }
      char dummy_byte = 0;
      const void *sp = (send_ptr != nullptr) ? send_ptr : &dummy_byte;
      void *rp = (recv_ptr != nullptr) ? recv_ptr : &dummy_byte;
      MPI_Request req = MPI_REQUEST_NULL;
      const int err = MPI_Ineighbor_alltoallv(sp, sc.data(), sd.data(), mpi_type, rp, rc.data(),
                                              rd.data(), mpi_type, graph_comm_, &req);
      if (err != MPI_SUCCESS) {
        ENZO_FAIL("NeighborhoodGraphPlan::exchange_async: MPI_Ineighbor_alltoallv failed.\n");
      }
      reqs_out.push_back(req);
      return;
    }

    post_peer_spans_p2p_async(send_ptr, dst_peers_, send_counts, send_displs, recv_ptr, src_peers_,
                              recv_counts, recv_displs, mpi_type, tag, base_comm_, reqs_out);
  }

  // Starts non-blocking heterogeneous neighborhood exchange (MPI_Ineighbor_alltoallw).
  void exchange_w_async(const void *send_ptr, const std::vector<int> &send_counts,
                        const std::vector<MPI_Aint> &send_byte_displs,
                        const std::vector<MPI_Datatype> &send_types, void *recv_ptr,
                        const std::vector<int> &recv_counts,
                        const std::vector<MPI_Aint> &recv_byte_displs,
                        const std::vector<MPI_Datatype> &recv_types, int tag,
                        std::vector<MPI_Request> &reqs_out) const {
    if (!has_any_edge_) {
      return;
    }
    const std::size_t n_src = src_peers_.size();
    const std::size_t n_dst = dst_peers_.size();
    if (graph_comm_ != MPI_COMM_NULL && neighborhood_collectives_enabled()) {
      MPI_Datatype dummy_t = MPI_BYTE;
      int dummy_i = 0;
      MPI_Aint dummy_d = 0;
      char dummy_byte = 0;
      const void *sp = (send_ptr != nullptr) ? send_ptr : &dummy_byte;
      void *rp = (recv_ptr != nullptr) ? recv_ptr : &dummy_byte;
      MPI_Request req = MPI_REQUEST_NULL;
      const int err = MPI_Ineighbor_alltoallw(
          sp, n_dst > 0 ? send_counts.data() : &dummy_i,
          n_dst > 0 ? send_byte_displs.data() : &dummy_d, n_dst > 0 ? send_types.data() : &dummy_t,
          rp, n_src > 0 ? recv_counts.data() : &dummy_i,
          n_src > 0 ? recv_byte_displs.data() : &dummy_d, n_src > 0 ? recv_types.data() : &dummy_t,
          graph_comm_, &req);
      if (err != MPI_SUCCESS) {
        ENZO_FAIL("NeighborhoodGraphPlan::exchange_w_async: MPI_Ineighbor_alltoallw failed.\n");
      }
      reqs_out.push_back(req);
      return;
    }
    auto *rbase = static_cast<std::uint8_t *>(recv_ptr);
    const auto *sbase = static_cast<const std::uint8_t *>(send_ptr);
    for (std::size_t i = 0; i < n_src; ++i) {
      if (recv_counts[i] > 0) {
        MPI_Request req = MPI_REQUEST_NULL;
        MPI_Irecv(rbase + recv_byte_displs[i], recv_counts[i], recv_types[i], src_peers_[i], tag,
                  base_comm_, &req);
        reqs_out.push_back(req);
      }
    }
    for (std::size_t i = 0; i < n_dst; ++i) {
      if (send_counts[i] > 0) {
        MPI_Request req = MPI_REQUEST_NULL;
        MPI_Isend(sbase + send_byte_displs[i], send_counts[i], send_types[i], dst_peers_[i], tag,
                  base_comm_, &req);
        reqs_out.push_back(req);
      }
    }
  }
#endif  // USE_MPI

 private:
  std::vector<int> src_peers_;
  std::vector<int> dst_peers_;
  bool valid_ = false;
  bool has_any_edge_ = false;
#ifdef USE_MPI
  MPI_Comm graph_comm_ = MPI_COMM_NULL;
  MPI_Comm base_comm_ = MPI_COMM_NULL;
#endif
};

// Centralized slot namespaces for collective-safe level-keyed neighborhood plans.
enum class NeighborhoodSlot : int {
  kSiblingHalo = 0,
  kPotentialFace = 1,
  kCopyOverlappingMass = 2,
};

inline constexpr int neighborhood_slot(NeighborhoodSlot kind, int level) noexcept {
  return static_cast<int>(kind) * 1000 + (level > 0 ? level : 0);
}

// Simple collective-safe cache keyed by integer slot (e.g., level or stage ID).
// Cleared on RebuildHierarchy, load balance, and Topology::finalize().
inline std::map<int, std::unique_ptr<NeighborhoodGraphPlan>> &neighborhood_plan_registry() {
  static std::map<int, std::unique_ptr<NeighborhoodGraphPlan>> reg;
  return reg;
}

inline void invalidate_level_neighborhood_plans() noexcept {
  neighborhood_plan_registry().clear();
}

#ifdef USE_MPI
// Collective-safe lookup/rebuild into neighborhood_plan_registry().
// Always synchronizes rebuild decisions across all ranks in comm so
// MPI_Dist_graph_create_adjacent can never deadlock on asymmetric rank changes.
inline const NeighborhoodGraphPlan *get_or_build_collective_plan(int slot,
                                                                 const std::vector<int> &src_peers,
                                                                 const std::vector<int> &dst_peers,
                                                                 MPI_Comm comm = MPI_COMM_WORLD) {
  auto &reg = neighborhood_plan_registry();
  auto &ptr = reg[slot];
  const int loc_chg = (!ptr || !ptr->matches(src_peers, dst_peers)) ? 1 : 0;
  int any_chg = loc_chg;
  int size = 1;
  MPI_Comm_size(comm, &size);
  if (size > 1) {
    MPI_Allreduce(&loc_chg, &any_chg, 1, MPI_INT, MPI_MAX, comm);
  }
  if (any_chg != 0) {
    if (!ptr) {
      ptr = std::make_unique<NeighborhoodGraphPlan>();
    }
    ptr->build(src_peers, dst_peers, comm);
  }
  return ptr.get();
}

// Performs an MPI_Ineighbor_alltoallv-capable exchange if cached plan matches,
// or falls back to direct chunked P2P safely.
inline void exchange_peer_spans_async(
    const void *send_ptr, const std::vector<int> &dst_peers,
    const std::vector<std::size_t> &send_counts, const std::vector<std::size_t> &send_displs,
    void *recv_ptr, const std::vector<int> &src_peers, const std::vector<std::size_t> &recv_counts,
    const std::vector<std::size_t> &recv_displs, MPI_Datatype mpi_type, int tag,
    const NeighborhoodGraphPlan *plan, std::vector<MPI_Request> &reqs_out,
    MPI_Comm comm = MPI_COMM_WORLD) {
  if (plan != nullptr && plan->matches(src_peers, dst_peers)) {
    plan->exchange_async(send_ptr, send_counts, send_displs, recv_ptr, recv_counts, recv_displs,
                         mpi_type, tag, reqs_out);
    return;
  }
  post_peer_spans_p2p_async(send_ptr, dst_peers, send_counts, send_displs, recv_ptr, src_peers,
                            recv_counts, recv_displs, mpi_type, tag, comm, reqs_out);
}

// Convenience wrapper that unpacks PeerSpan vectors, builds/reuses the collective
// neighborhood graph plan for `slot`, and launches the non-blocking exchange.
template <typename SpanT>
inline void exchange_peer_spans_collective_async(int slot, const void *send_ptr,
                                                 const std::vector<SpanT> &send_spans,
                                                 void *recv_ptr,
                                                 const std::vector<SpanT> &recv_spans,
                                                 MPI_Datatype mpi_type, int tag, MPI_Comm comm,
                                                 std::vector<MPI_Request> &reqs_out) {
  std::vector<int> dst_peers, src_peers;
  std::vector<std::size_t> send_counts, send_displs, recv_counts, recv_displs;
  unpack_peer_spans(send_spans, dst_peers, send_counts, send_displs);
  unpack_peer_spans(recv_spans, src_peers, recv_counts, recv_displs);
  const NeighborhoodGraphPlan *plan =
      get_or_build_collective_plan(slot, src_peers, dst_peers, comm);
  exchange_peer_spans_async(send_ptr, dst_peers, send_counts, send_displs, recv_ptr, src_peers,
                            recv_counts, recv_displs, mpi_type, tag, plan, reqs_out, comm);
}
#endif  // USE_MPI

}  // namespace enzo::mpi

#endif  // ENZO_MPI_NEIGHBORHOOD_H_
