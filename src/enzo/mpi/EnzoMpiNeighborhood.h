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
#include <array>
#include <atomic>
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

inline bool persistent_exchanges_enabled() noexcept {
  return env_flag_enabled("ENZO_MPI_PERSISTENT", true);
}

// -1 = uninitialized (lazy env fallback), 0 = disabled, 1 = enabled.
inline std::atomic<int> &epoch_validation_flag_storage() noexcept {
  static std::atomic<int> flag{-1};
  return flag;
}

inline void set_epoch_validation_enabled(bool enabled) noexcept {
  epoch_validation_flag_storage().store(enabled ? 1 : 0, std::memory_order_release);
}

#ifdef USE_MPI
inline void init_epoch_validation(MPI_Comm comm = MPI_COMM_WORLD) noexcept {
  int val = 0;
  int initialized = 0;
  MPI_Initialized(&initialized);
  if (initialized) {
    int rank = 0;
    MPI_Comm_rank(comm, &rank);
    if (rank == 0) {
      val = env_flag_enabled("ENZO_MPI_EPOCH_VALIDATE", false) ? 1 : 0;
    }
    MPI_Bcast(&val, 1, MPI_INT, 0, comm);
  } else {
    val = env_flag_enabled("ENZO_MPI_EPOCH_VALIDATE", false) ? 1 : 0;
  }
  epoch_validation_flag_storage().store(val, std::memory_order_release);
}
#else
inline void init_epoch_validation() noexcept {
  const int val = env_flag_enabled("ENZO_MPI_EPOCH_VALIDATE", false) ? 1 : 0;
  epoch_validation_flag_storage().store(val, std::memory_order_release);
}
#endif

inline bool epoch_validation_enabled() noexcept {
  const int cur = epoch_validation_flag_storage().load(std::memory_order_acquire);
  if (cur >= 0) {
    return cur != 0;
  }
  return env_flag_enabled("ENZO_MPI_EPOCH_VALIDATE", false);
}

inline std::atomic<std::uint64_t> &neighborhood_collective_check_counter() noexcept {
  static std::atomic<std::uint64_t> cnt{0};
  return cnt;
}

inline std::uint64_t neighborhood_collective_checks() noexcept {
  return neighborhood_collective_check_counter().load(std::memory_order_relaxed);
}

inline void reset_neighborhood_collective_checks() noexcept {
  neighborhood_collective_check_counter().store(0, std::memory_order_relaxed);
}

inline constexpr int kMaxNeighborhoodLevels = 64;

inline std::array<std::uint64_t, kMaxNeighborhoodLevels> &level_topology_epochs() noexcept {
  static std::array<std::uint64_t, kMaxNeighborhoodLevels> epochs = []() noexcept {
    std::array<std::uint64_t, kMaxNeighborhoodLevels> a{};
    a.fill(1u);
    return a;
  }();
  return epochs;
}

inline std::uint64_t level_topology_epoch(int level) noexcept {
  const int lv =
      (level < 0) ? 0 : (level >= kMaxNeighborhoodLevels ? kMaxNeighborhoodLevels - 1 : level);
  return level_topology_epochs()[static_cast<std::size_t>(lv)];
}

inline void bump_level_topology_epoch(int min_level) noexcept {
  auto &epochs = level_topology_epochs();
  const int start = (min_level < 0) ? 0 : min_level;
  for (int l = start; l < kMaxNeighborhoodLevels; ++l) {
    epochs[static_cast<std::size_t>(l)]++;
  }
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
        has_any_edge_(std::exchange(other.has_any_edge_, false)),
        geometric_counts_(std::exchange(other.geometric_counts_, false)),
        slot_id_(std::exchange(other.slot_id_, -1)),
        built_epoch_(std::exchange(other.built_epoch_, 0)),
        hit_count_(std::exchange(other.hit_count_, 0))
#ifdef USE_MPI
        ,
        graph_comm_(std::exchange(other.graph_comm_, MPI_COMM_NULL)),
        base_comm_(std::exchange(other.base_comm_, MPI_COMM_NULL)),
        persistent_reqs_(std::move(other.persistent_reqs_)),
        persistent_send_ptr_(std::exchange(other.persistent_send_ptr_, nullptr)),
        persistent_recv_ptr_(std::exchange(other.persistent_recv_ptr_, nullptr)),
        persistent_send_counts_(std::move(other.persistent_send_counts_)),
        persistent_send_displs_(std::move(other.persistent_send_displs_)),
        persistent_recv_counts_(std::move(other.persistent_recv_counts_)),
        persistent_recv_displs_(std::move(other.persistent_recv_displs_)),
        persistent_type_(std::exchange(other.persistent_type_, MPI_DATATYPE_NULL)),
        persistent_tag_(std::exchange(other.persistent_tag_, 0))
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
      geometric_counts_ = std::exchange(other.geometric_counts_, false);
      slot_id_ = std::exchange(other.slot_id_, -1);
      built_epoch_ = std::exchange(other.built_epoch_, 0);
      hit_count_ = std::exchange(other.hit_count_, 0);
#ifdef USE_MPI
      graph_comm_ = std::exchange(other.graph_comm_, MPI_COMM_NULL);
      base_comm_ = std::exchange(other.base_comm_, MPI_COMM_NULL);
      persistent_reqs_ = std::move(other.persistent_reqs_);
      persistent_send_ptr_ = std::exchange(other.persistent_send_ptr_, nullptr);
      persistent_recv_ptr_ = std::exchange(other.persistent_recv_ptr_, nullptr);
      persistent_send_counts_ = std::move(other.persistent_send_counts_);
      persistent_send_displs_ = std::move(other.persistent_send_displs_);
      persistent_recv_counts_ = std::move(other.persistent_recv_counts_);
      persistent_recv_displs_ = std::move(other.persistent_recv_displs_);
      persistent_type_ = std::exchange(other.persistent_type_, MPI_DATATYPE_NULL);
      persistent_tag_ = std::exchange(other.persistent_tag_, 0);
#endif
    }
    return *this;
  }

  void release_persistent() noexcept {
#ifdef USE_MPI
    if (!persistent_reqs_.empty()) {
      int finalized = 0;
      MPI_Finalized(&finalized);
      if (!finalized) {
        for (MPI_Request &r : persistent_reqs_) {
          if (r != MPI_REQUEST_NULL) {
            MPI_Request_free(&r);
          }
        }
      }
      persistent_reqs_.clear();
    }
    persistent_send_ptr_ = nullptr;
    persistent_recv_ptr_ = nullptr;
    persistent_send_counts_.clear();
    persistent_send_displs_.clear();
    persistent_recv_counts_.clear();
    persistent_recv_displs_.clear();
    persistent_type_ = MPI_DATATYPE_NULL;
    persistent_tag_ = 0;
#endif
  }

  void reset() noexcept {
    release_persistent();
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
    geometric_counts_ = false;
    slot_id_ = -1;
    built_epoch_ = 0;
    hit_count_ = 0;
  }

  bool valid() const noexcept { return valid_; }
  bool has_any_edge() const noexcept { return has_any_edge_; }
  bool geometric_counts() const noexcept { return geometric_counts_; }
  std::uint64_t built_epoch() const noexcept { return built_epoch_; }
  std::uint64_t hit_count() const noexcept { return hit_count_; }
  void record_hit() const noexcept { ++hit_count_; }
  bool has_persistent() const noexcept {
#ifdef USE_MPI
    return !persistent_reqs_.empty();
#else
    return false;
#endif
  }
  const std::vector<int> &src_peers() const noexcept { return src_peers_; }
  const std::vector<int> &dst_peers() const noexcept { return dst_peers_; }

#ifdef USE_MPI
  // Must be called collectively on base_comm. Deduplicates and sorts peers.
  void build(const std::vector<int> &src_peers, const std::vector<int> &dst_peers,
             MPI_Comm base_comm = MPI_COMM_WORLD, std::uint64_t epoch = 0,
             bool geometric_counts = false, int slot_id = -1) {
    reset();
    base_comm_ = base_comm;
    built_epoch_ = epoch;
    geometric_counts_ = geometric_counts;
    slot_id_ = slot_id;
    hit_count_ = 1;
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
  // For geometry-determined slots (geometric_counts_ == true), avoids any per-exchange
  // MPI_Allreduce: uses MPI_Ineighbor_alltoallv_c when ENZO_HAVE_MPI_LARGE_COUNT is
  // detected at CMake time, or MPI_Ineighbor_alltoallv with a loud ENZO_VFAIL if a
  // local span exceeds INT_MAX / 2. For variable-count plans, keeps a collective
  // 1-int MPI_LAND before choosing between MPI_Ineighbor_alltoallv and chunked P2P.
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
    const bool use_nb_coll = (graph_comm_ != MPI_COMM_NULL && neighborhood_collectives_enabled());

    if (use_nb_coll && geometric_counts_) {
      char dummy_byte = 0;
      const void *sp = (send_ptr != nullptr) ? send_ptr : &dummy_byte;
      void *rp = (recv_ptr != nullptr) ? recv_ptr : &dummy_byte;
      MPI_Request req = MPI_REQUEST_NULL;
#if defined(ENZO_HAVE_MPI_LARGE_COUNT)
      std::vector<MPI_Count> sc(n_dst > 0 ? n_dst : 1, 0);
      std::vector<MPI_Aint> sd(n_dst > 0 ? n_dst : 1, 0);
      std::vector<MPI_Count> rc(n_src > 0 ? n_src : 1, 0);
      std::vector<MPI_Aint> rd(n_src > 0 ? n_src : 1, 0);
      for (std::size_t i = 0; i < n_dst; ++i) {
        sc[i] = static_cast<MPI_Count>(send_counts[i]);
        sd[i] = static_cast<MPI_Aint>(send_displs[i]);
      }
      for (std::size_t i = 0; i < n_src; ++i) {
        rc[i] = static_cast<MPI_Count>(recv_counts[i]);
        rd[i] = static_cast<MPI_Aint>(recv_displs[i]);
      }
      const int err = MPI_Ineighbor_alltoallv_c(sp, sc.data(), sd.data(), mpi_type, rp, rc.data(),
                                                rd.data(), mpi_type, graph_comm_, &req);
      if (err != MPI_SUCCESS) {
        ENZO_FAIL("NeighborhoodGraphPlan::exchange_async: MPI_Ineighbor_alltoallv_c failed.\n");
      }
#else
      const bool counts_fit_i32 =
          spans_fit_i32(send_counts, send_displs) && spans_fit_i32(recv_counts, recv_displs);
      if (!counts_fit_i32) {
        ENZO_VFAIL(
            "NeighborhoodGraphPlan::exchange_async: geometric slot {} span exceeds INT_MAX/2 "
            "elements, which requires an MPI library with MPI_Ineighbor_alltoallv_c "
            "(large-count neighborhood collectives).\n",
            slot_id_);
      }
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
      const int err = MPI_Ineighbor_alltoallv(sp, sc.data(), sd.data(), mpi_type, rp, rc.data(),
                                              rd.data(), mpi_type, graph_comm_, &req);
      if (err != MPI_SUCCESS) {
        ENZO_FAIL("NeighborhoodGraphPlan::exchange_async: MPI_Ineighbor_alltoallv failed.\n");
      }
#endif
      reqs_out.push_back(req);
      return;
    }

    const bool counts_fit_i32 =
        spans_fit_i32(send_counts, send_displs) && spans_fit_i32(recv_counts, recv_displs);
    int all_fit_i32 = counts_fit_i32 ? 1 : 0;
    if (use_nb_coll) {
      neighborhood_collective_check_counter().fetch_add(1, std::memory_order_relaxed);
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

  // Selective persistent exchange (MPI-4 Neighbor_alltoallv_init when available,
  // else persistent P2P MPI_Send_init / MPI_Recv_init). Caller retains ownership
  // of send_ptr / recv_ptr until release_persistent() or plan invalidation.
  bool start_persistent(const void *send_ptr, const std::vector<std::size_t> &send_counts,
                        const std::vector<std::size_t> &send_displs, void *recv_ptr,
                        const std::vector<std::size_t> &recv_counts,
                        const std::vector<std::size_t> &recv_displs, MPI_Datatype mpi_type,
                        int tag) const {
    if (!has_any_edge_ || !persistent_exchanges_enabled()) {
      return false;
    }
    const bool matches_sig =
        (!persistent_reqs_.empty() && persistent_send_ptr_ == send_ptr &&
         persistent_recv_ptr_ == recv_ptr && persistent_send_counts_ == send_counts &&
         persistent_send_displs_ == send_displs && persistent_recv_counts_ == recv_counts &&
         persistent_recv_displs_ == recv_displs && persistent_type_ == mpi_type &&
         persistent_tag_ == tag);
    if (!matches_sig) {
      const_cast<NeighborhoodGraphPlan *>(this)->release_persistent();
      const std::size_t n_src = src_peers_.size();
      const std::size_t n_dst = dst_peers_.size();
      const bool counts_fit_i32 =
          spans_fit_i32(send_counts, send_displs) && spans_fit_i32(recv_counts, recv_displs);
      if (!counts_fit_i32) {
        return false;
      }
#if defined(MPI_VERSION) && (MPI_VERSION >= 4)
      if (graph_comm_ != MPI_COMM_NULL && neighborhood_collectives_enabled()) {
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
        static char dummy_byte = 0;
        const void *sp = (send_ptr != nullptr) ? send_ptr : &dummy_byte;
        void *rp = (recv_ptr != nullptr) ? recv_ptr : &dummy_byte;
        MPI_Request req = MPI_REQUEST_NULL;
        const int err =
            MPI_Neighbor_alltoallv_init(sp, sc.data(), sd.data(), mpi_type, rp, rc.data(),
                                        rd.data(), mpi_type, graph_comm_, MPI_INFO_NULL, &req);
        if (err != MPI_SUCCESS) {
          return false;
        }
        persistent_reqs_.push_back(req);
      } else
#endif
      {
        const std::size_t elem_bytes = type_extent_bytes(mpi_type);
        auto *rbase = static_cast<std::uint8_t *>(recv_ptr);
        const auto *sbase = static_cast<const std::uint8_t *>(send_ptr);
        for (std::size_t i = 0; i < n_src; ++i) {
          if (recv_counts[i] > 0) {
            MPI_Request req = MPI_REQUEST_NULL;
            const int err =
                MPI_Recv_init(rbase + recv_displs[i] * elem_bytes, static_cast<int>(recv_counts[i]),
                              mpi_type, src_peers_[i], tag, base_comm_, &req);
            if (err != MPI_SUCCESS) {
              const_cast<NeighborhoodGraphPlan *>(this)->release_persistent();
              return false;
            }
            persistent_reqs_.push_back(req);
          }
        }
        for (std::size_t i = 0; i < n_dst; ++i) {
          if (send_counts[i] > 0) {
            MPI_Request req = MPI_REQUEST_NULL;
            const int err = MPI_Send_init(
                const_cast<std::uint8_t *>(sbase + send_displs[i] * elem_bytes),
                static_cast<int>(send_counts[i]), mpi_type, dst_peers_[i], tag, base_comm_, &req);
            if (err != MPI_SUCCESS) {
              const_cast<NeighborhoodGraphPlan *>(this)->release_persistent();
              return false;
            }
            persistent_reqs_.push_back(req);
          }
        }
      }
      persistent_send_ptr_ = send_ptr;
      persistent_recv_ptr_ = recv_ptr;
      persistent_send_counts_ = send_counts;
      persistent_send_displs_ = send_displs;
      persistent_recv_counts_ = recv_counts;
      persistent_recv_displs_ = recv_displs;
      persistent_type_ = mpi_type;
      persistent_tag_ = tag;
    }
    if (!persistent_reqs_.empty()) {
      const int err =
          MPI_Startall(static_cast<int>(persistent_reqs_.size()), persistent_reqs_.data());
      if (err != MPI_SUCCESS) {
        ENZO_FAIL("NeighborhoodGraphPlan::start_persistent: MPI_Startall failed.\n");
      }
    }
    return true;
  }

  void wait_persistent() const {
    if (!persistent_reqs_.empty()) {
      MPI_Waitall(static_cast<int>(persistent_reqs_.size()), persistent_reqs_.data(),
                  MPI_STATUSES_IGNORE);
    }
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
  bool geometric_counts_ = false;
  int slot_id_ = -1;
  std::uint64_t built_epoch_ = 0;
  mutable std::uint64_t hit_count_ = 0;
#ifdef USE_MPI
  MPI_Comm graph_comm_ = MPI_COMM_NULL;
  MPI_Comm base_comm_ = MPI_COMM_NULL;
  mutable std::vector<MPI_Request> persistent_reqs_;
  mutable const void *persistent_send_ptr_ = nullptr;
  mutable void *persistent_recv_ptr_ = nullptr;
  mutable std::vector<std::size_t> persistent_send_counts_;
  mutable std::vector<std::size_t> persistent_send_displs_;
  mutable std::vector<std::size_t> persistent_recv_counts_;
  mutable std::vector<std::size_t> persistent_recv_displs_;
  mutable MPI_Datatype persistent_type_ = MPI_DATATYPE_NULL;
  mutable int persistent_tag_ = 0;
#endif
};

// Centralized slot namespaces for collective-safe level-keyed neighborhood plans.
enum class NeighborhoodSlot : int {
  kSiblingHaloBaryon = 0,
  kPotentialFace = 1,
  kCopyOverlappingMass = 2,
  kSiblingHaloAccel = 3,
};

inline constexpr bool slot_has_geometric_counts(NeighborhoodSlot slot) noexcept {
  switch (slot) {
    case NeighborhoodSlot::kSiblingHaloBaryon:
    case NeighborhoodSlot::kPotentialFace:
    case NeighborhoodSlot::kCopyOverlappingMass:
    case NeighborhoodSlot::kSiblingHaloAccel:
      return true;
  }
  return false;
}

struct NeighborhoodPlanKey {
  NeighborhoodSlot kind = NeighborhoodSlot::kSiblingHaloBaryon;
  int level = 0;
  int nfields = 0;
  int ghost_zones = 0;
  int scope = 0;

  bool operator<(const NeighborhoodPlanKey &o) const noexcept {
    if (kind != o.kind)
      return static_cast<int>(kind) < static_cast<int>(o.kind);
    if (level != o.level)
      return level < o.level;
    if (nfields != o.nfields)
      return nfields < o.nfields;
    if (ghost_zones != o.ghost_zones)
      return ghost_zones < o.ghost_zones;
    return scope < o.scope;
  }
};

inline constexpr int neighborhood_slot(NeighborhoodSlot kind, int level) noexcept {
  return static_cast<int>(kind) * 1000 + (level > 0 ? level : 0);
}

// Simple collective-safe cache keyed by NeighborhoodPlanKey.
// Scoped invalidation clears only entries with key.level >= min_level.
inline std::map<NeighborhoodPlanKey, std::unique_ptr<NeighborhoodGraphPlan>> &
neighborhood_plan_registry() {
  static std::map<NeighborhoodPlanKey, std::unique_ptr<NeighborhoodGraphPlan>> reg;
  return reg;
}

// Must be called ONLY at rank-symmetric points; every change to processor ownership
// or level membership of grids that take part in neighborhood exchanges must be
// followed by this call across all ranks.
inline void invalidate_level_neighborhood_plans(int min_level = 0) noexcept {
  const int start = (min_level < 0) ? 0 : min_level;
  bump_level_topology_epoch(start);
  auto &reg = neighborhood_plan_registry();
  for (auto it = reg.begin(); it != reg.end();) {
    if (it->first.level >= start) {
      it = reg.erase(it);
    } else {
      ++it;
    }
  }
}

#ifdef USE_MPI
// Collective-safe lookup/rebuild into neighborhood_plan_registry().
// Fast path skips MPI_Allreduce using a predicate derived exclusively from
// rank-symmetric state (plan existence, built_epoch_, level topology epoch, and
// global NeighborhoodPlanKey including scope). Under ENZO_MPI_EPOCH_VALIDATE=1,
// re-enables the Allreduce on every lookup and aborts symmetrically if peer lists
// ever change without a topology epoch bump.
inline const NeighborhoodGraphPlan *get_or_build_collective_plan(const NeighborhoodPlanKey &key,
                                                                 const std::vector<int> &src_peers,
                                                                 const std::vector<int> &dst_peers,
                                                                 MPI_Comm comm = MPI_COMM_WORLD) {
  auto &reg = neighborhood_plan_registry();
  auto &ptr = reg[key];
  const std::uint64_t cur_epoch = level_topology_epoch(key.level);
  const bool validate = epoch_validation_enabled();
  if (!validate && ptr && ptr->built_epoch() == cur_epoch) {
    if (!ptr->matches(src_peers, dst_peers)) {
      ENZO_VFAIL(
          "Neighborhood plan (kind {}, level {}, scope {}) peer list changed without a level "
          "topology epoch bump: a topology change site is missing "
          "invalidate_level_neighborhood_plans(). Rerun with ENZO_MPI_EPOCH_VALIDATE=1.\n",
          static_cast<int>(key.kind), key.level, key.scope);
    }
    ptr->record_hit();
    return ptr.get();
  }
  const int loc_chg = (!ptr || !ptr->matches(src_peers, dst_peers)) ? 1 : 0;
  int any_chg = loc_chg;
  int size = 1;
  MPI_Comm_size(comm, &size);
  if (size > 1) {
    neighborhood_collective_check_counter().fetch_add(1, std::memory_order_relaxed);
    MPI_Allreduce(&loc_chg, &any_chg, 1, MPI_INT, MPI_MAX, comm);
  }
  if (validate && ptr && ptr->built_epoch() == cur_epoch && any_chg != 0) {
    ENZO_VFAIL(
        "ENZO_MPI_EPOCH_VALIDATE: peer lists changed under unchanged epoch (kind {}, level {}, "
        "scope {}).\n",
        static_cast<int>(key.kind), key.level, key.scope);
  }
  if (any_chg != 0 || !ptr) {
    if (!ptr) {
      ptr = std::make_unique<NeighborhoodGraphPlan>();
    }
    ptr->build(src_peers, dst_peers, comm, cur_epoch, slot_has_geometric_counts(key.kind),
               static_cast<int>(key.kind));
  } else {
    ptr->record_hit();
  }
  return ptr.get();
}

// Legacy int-slot helper forwarding to NeighborhoodPlanKey.
inline const NeighborhoodGraphPlan *get_or_build_collective_plan(int slot,
                                                                 const std::vector<int> &src_peers,
                                                                 const std::vector<int> &dst_peers,
                                                                 MPI_Comm comm = MPI_COMM_WORLD) {
  const NeighborhoodPlanKey key{static_cast<NeighborhoodSlot>(slot / 1000), slot % 1000, 0, 0};
  return get_or_build_collective_plan(key, src_peers, dst_peers, comm);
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
// neighborhood graph plan for `key`, and launches the non-blocking exchange.
template <typename SpanT>
inline void exchange_peer_spans_collective_async(
    const NeighborhoodPlanKey &key, const void *send_ptr, const std::vector<SpanT> &send_spans,
    void *recv_ptr, const std::vector<SpanT> &recv_spans, MPI_Datatype mpi_type, int tag,
    MPI_Comm comm, std::vector<MPI_Request> &reqs_out) {
  std::vector<int> dst_peers, src_peers;
  std::vector<std::size_t> send_counts, send_displs, recv_counts, recv_displs;
  unpack_peer_spans(send_spans, dst_peers, send_counts, send_displs);
  unpack_peer_spans(recv_spans, src_peers, recv_counts, recv_displs);
  const NeighborhoodGraphPlan *plan = get_or_build_collective_plan(key, src_peers, dst_peers, comm);
  exchange_peer_spans_async(send_ptr, dst_peers, send_counts, send_displs, recv_ptr, src_peers,
                            recv_counts, recv_displs, mpi_type, tag, plan, reqs_out, comm);
}

// High-level chunked (> INT_MAX safe) P2P super-buffer exchange for host and
// GPU sub-box staging. Posts all non-blocking Irecvs, runs `pack_fn()`, posts
// all Isends, runs `local_fn()` to overlap local work with MPI transit, waits
// for completion, and invokes `unpack_fn()`.
template <typename ElemT, typename SpanT, typename PackFn, typename LocalFn, typename UnpackFn>
inline void exchange_peer_subboxes_p2p(const SendRecvSlabPair<ElemT> &send_slab,
                                       const std::vector<SpanT> &send_spans,
                                       const SendRecvSlabPair<ElemT> &recv_slab,
                                       const std::vector<SpanT> &recv_spans, int tag, MPI_Comm comm,
                                       int level, enzo::target::FieldGroupIndex group,
                                       PackFn &&pack_fn, LocalFn &&local_fn, UnpackFn &&unpack_fn) {
  const MPI_Datatype dtype = enzo::mpi_type<ElemT>();
  std::vector<MPI_Request> reqs;
  std::vector<int> dst_peers, src_peers;
  std::vector<std::size_t> send_counts, send_displs, recv_counts, recv_displs;
  unpack_peer_spans(send_spans, dst_peers, send_counts, send_displs);
  unpack_peer_spans(recv_spans, src_peers, recv_counts, recv_displs);

  const std::size_t elem_bytes = type_extent_bytes(dtype);
  auto *rbase = static_cast<std::uint8_t *>(static_cast<void *>(recv_slab.mpi_ptr()));
  const auto *sbase =
      static_cast<const std::uint8_t *>(static_cast<const void *>(send_slab.mpi_ptr()));
  for (std::size_t i = 0; i < src_peers.size(); ++i) {
    if (recv_counts[i] > 0) {
      irecv_large(rbase + recv_displs[i] * elem_bytes, recv_counts[i], dtype, src_peers[i], tag,
                  comm, reqs);
    }
  }
  if (!send_spans.empty()) {
    pack_fn();
    send_slab.sync_d2h(level, group);
    for (std::size_t i = 0; i < dst_peers.size(); ++i) {
      if (send_counts[i] > 0) {
        isend_large(sbase + send_displs[i] * elem_bytes, send_counts[i], dtype, dst_peers[i], tag,
                    comm, reqs);
      }
    }
  }
  local_fn();
  if (!reqs.empty()) {
    MPI_Waitall(static_cast<int>(reqs.size()), reqs.data(), MPI_STATUSES_IGNORE);
  }
  if (!recv_spans.empty()) {
    recv_slab.sync_h2d(level, group);
    unpack_fn();
  }
}

template <typename SpanT>
inline void exchange_peer_spans_collective_async(int slot, const void *send_ptr,
                                                 const std::vector<SpanT> &send_spans,
                                                 void *recv_ptr,
                                                 const std::vector<SpanT> &recv_spans,
                                                 MPI_Datatype mpi_type, int tag, MPI_Comm comm,
                                                 std::vector<MPI_Request> &reqs_out) {
  const NeighborhoodPlanKey key{static_cast<NeighborhoodSlot>(slot / 1000), slot % 1000, 0, 0};
  exchange_peer_spans_collective_async(key, send_ptr, send_spans, recv_ptr, recv_spans, mpi_type,
                                       tag, comm, reqs_out);
}
#endif  // USE_MPI

}  // namespace enzo::mpi

#endif  // ENZO_MPI_NEIGHBORHOOD_H_
