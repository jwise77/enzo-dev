/***********************************************************************
/
/  FULLY ASYNCHRONOUS NON-BLOCKING MPI-3 RAY-TRACING SESSION
/
/  PURPOSE:
/    Ports nonblocking-rt (7ee5f9632, 1c0fa7ef5) onto PR 3's MPI-3
/    primitives inside EvolvePhotonsSoADDA:
/      - Zero-handshake streaming MPI_Issend chunks (<= 100k packets)
/        in pooled SendRecvSlabs
/      - Non-blocking MPI_Improbe + MPI_Mrecv draining between bursts
/      - MPI_Testsome send reaping
/      - 3-phase asynchronous consensus:
/          kIdle -> kIbarrier -> kIallreduce([work_or_active, local_err])
/          -> post-Iallreduce local state re-verification
/      - Zero blocking MPI_Wait calls anywhere inside ray transport
/      - ENZO_RT_ASYNC_MPI=1|0 toggle (default 1; 0 = bulk-sync NBX)
/
************************************************************************/

#ifndef ENZO_MPI_ASYNC_RT_H_
#define ENZO_MPI_ASYNC_RT_H_

#ifdef USE_MPI
#include <mpi.h>
#endif
#ifdef __linux__
#include <fcntl.h>
#include <sys/mman.h>
#include <unistd.h>
#endif

#include <algorithm>
#include <atomic>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <map>
#include <vector>

#include "ErrorExceptions.h"
#include "GroupPhotonList.h"
#include "mpi/EnzoMpi.h"

class grid;
namespace enzo::rt {
#ifdef TRANSFER
bool IsOverlayLocalTransportGridPtr(const grid *g, int my_proc) noexcept;
#else
inline bool IsOverlayLocalTransportGridPtr(const grid *, int) noexcept {
  return false;
}
#endif
}  // namespace enzo::rt

namespace enzo::mpi {

inline bool rt_async_mpi_enabled() noexcept {
  return env_flag_enabled("ENZO_RT_ASYNC_MPI", true);
}

// Groups outgoing remote photon packets by destination MPI rank in ascending
// rank order, discarding invalid ranks and self-sends (dst == my_rank).
inline std::map<int, std::vector<GroupPhotonList>> bucket_remote_photons_by_peer(
    const std::vector<RemotePhotonPacket> &outgoing, int my_rank, int nranks) {
  std::map<int, std::vector<GroupPhotonList>> by_peer;
  for (const RemotePhotonPacket &rp : outgoing) {
    const int dst = static_cast<int>(rp.ToProcessor);
    if (dst >= 0 && dst < nranks && dst != my_rank) {
      by_peer[dst].push_back(rp.pkt);
    }
  }
  return by_peer;
}

// Unpacks one received GroupPhotonList into active_out (for active rays,
// stamping the destination RT flat grid ID) or into the destination grid's
// paused PhotonPackageSoA (invoking on_paused_grid on empty-to-non-empty
// transition). keep_ss preserves super-source state; non-paused rays may also
// target local overlay-transport replicas on non-owner ranks.
template <typename HierarchyT, typename OnPausedFn>
inline void unpack_remote_photon_packet(const GroupPhotonList &gp, HierarchyT *Grids[],
                                        const int *nGrids, int my_proc, bool keep_ss,
                                        bool warn_invalid, PhotonPackageSoA &active_out,
                                        OnPausedFn &&on_paused_grid) {
  const int lvl = gp.ToLevel;
  const int gi = gp.ToGrid;
  if (lvl < 0 || lvl >= MAX_DEPTH_OF_HIERARCHY || gi < 0 || gi >= nGrids[lvl]) {
    if (warn_invalid) {
      enzo::print(
          "P{}: WARNING: CommunicationTransferPhotonsSoA: Bad level/grid = {}/{} "
          "(nGrids={}). SKIPPING!\n",
          my_proc, lvl, gi, (lvl >= 0 && lvl < MAX_DEPTH_OF_HIERARCHY) ? nGrids[lvl] : int(-1));
    }
    return;
  }
  // Reject packets targeting unowned grids, except active rays allowed on
  // local overlay-transport replicas (short-circuit local owner check first!).
  auto *dst = Grids[lvl][gi]->GridData;
  if (dst->ReturnProcessorNumber() != my_proc &&
      !(gp.PausedPhoton == FALSE && enzo::rt::IsOverlayLocalTransportGridPtr(dst, my_proc))) {
    if (warn_invalid) {
      enzo::print(
          "P{}: WARNING: CommunicationTransferPhotonsSoA: Grid {}/{} owned by P{}, not P{}. "
          "SKIPPING!\n",
          my_proc, lvl, gi, dst->ReturnProcessorNumber(), my_proc);
    }
    return;
  }

  // Active rays receive the destination flat grid ID; paused rays store -1
  // until re-activated on their owning grid.
  PhotonRaySlot slot;
  if (gp.PausedPhoton == FALSE) {
    gp.buffer.unpack_to(slot, keep_ss, static_cast<std::int32_t>(dst->GetRTGridFlatID()));
    active_out.append(slot);
  } else {
    PhotonPackageSoA &paused = dst->ReturnPausedPhotonPackages();
    if (paused.empty()) {
      on_paused_grid(dst->GetRTGridFlatID());
    }
    gp.buffer.unpack_to(slot, keep_ss, -1);
    paused.append(slot);
  }
}

enum class ConsensusStatus {
  kContinue = 0,
  kDone = 1,
  kError = 2,
};

#ifdef USE_MPI
namespace detail {

// C++17-compatible lock-free 64-bit shared-memory atomics for MPI_Win_allocate_shared
// POD slots (compatible with -DENZO_FORCE_FMTLIB=ON C++17 builds where std::atomic_ref
// is unavailable).
inline std::int64_t shm_atomic_load_acquire(const std::int64_t &slot) noexcept {
#if defined(__GNUC__) || defined(__clang__) || defined(__INTEL_LLVM_COMPILER)
  return __atomic_load_n(&slot, __ATOMIC_ACQUIRE);
#elif defined(__cpp_lib_atomic_ref) && __cpp_lib_atomic_ref >= 201806L
  return std::atomic_ref<std::int64_t>(const_cast<std::int64_t &>(slot))
      .load(std::memory_order_acquire);
#else
  const std::int64_t val = *static_cast<const volatile std::int64_t *>(&slot);
  std::atomic_thread_fence(std::memory_order_acquire);
  return val;
#endif
}

inline void shm_atomic_store_relaxed(std::int64_t &slot, std::int64_t val) noexcept {
#if defined(__GNUC__) || defined(__clang__) || defined(__INTEL_LLVM_COMPILER)
  __atomic_store_n(&slot, val, __ATOMIC_RELAXED);
#elif defined(__cpp_lib_atomic_ref) && __cpp_lib_atomic_ref >= 201806L
  std::atomic_ref<std::int64_t>(slot).store(val, std::memory_order_relaxed);
#else
  *static_cast<volatile std::int64_t *>(&slot) = val;
#endif
}

inline void shm_atomic_store_release(std::int64_t &slot, std::int64_t val) noexcept {
#if defined(__GNUC__) || defined(__clang__) || defined(__INTEL_LLVM_COMPILER)
  __atomic_store_n(&slot, val, __ATOMIC_RELEASE);
#elif defined(__cpp_lib_atomic_ref) && __cpp_lib_atomic_ref >= 201806L
  std::atomic_ref<std::int64_t>(slot).store(val, std::memory_order_release);
#else
  std::atomic_thread_fence(std::memory_order_release);
  *static_cast<volatile std::int64_t *>(&slot) = val;
#endif
}

inline std::int64_t shm_atomic_fetch_add_acq_rel(std::int64_t &slot, std::int64_t delta) noexcept {
#if defined(__GNUC__) || defined(__clang__) || defined(__INTEL_LLVM_COMPILER)
  return __atomic_fetch_add(&slot, delta, __ATOMIC_ACQ_REL);
#elif defined(__cpp_lib_atomic_ref) && __cpp_lib_atomic_ref >= 201806L
  return std::atomic_ref<std::int64_t>(slot).fetch_add(delta, std::memory_order_acq_rel);
#else
#error "Unsupported compiler for C++17 64-bit shared-memory atomic fetch_add"
#endif
}

inline std::uint64_t shm_atomic_load_u64_acquire(const std::uint64_t &slot) noexcept {
#if defined(__GNUC__) || defined(__clang__) || defined(__INTEL_LLVM_COMPILER)
  return __atomic_load_n(&slot, __ATOMIC_ACQUIRE);
#else
  const std::uint64_t val = *static_cast<const volatile std::uint64_t *>(&slot);
  std::atomic_thread_fence(std::memory_order_acquire);
  return val;
#endif
}

inline std::uint64_t shm_atomic_fetch_or_u64_release(std::uint64_t &slot,
                                                     std::uint64_t bits) noexcept {
#if defined(__GNUC__) || defined(__clang__) || defined(__INTEL_LLVM_COMPILER)
  return __atomic_fetch_or(&slot, bits, __ATOMIC_RELEASE);
#else
#error "Unsupported compiler for C++17 64-bit shared-memory atomic fetch_or"
#endif
}

inline std::uint64_t shm_atomic_exchange_u64_acq_rel(std::uint64_t &slot,
                                                     std::uint64_t val) noexcept {
#if defined(__GNUC__) || defined(__clang__) || defined(__INTEL_LLVM_COMPILER)
  return __atomic_exchange_n(&slot, val, __ATOMIC_ACQ_REL);
#else
#error "Unsupported compiler for C++17 64-bit shared-memory atomic exchange"
#endif
}

}  // namespace detail

// Process-persistent termination backend reused across PhotonAsyncSession
// instances on MPI_COMM_WORLD so RT substeps avoid recreating communicators
// or MPI_Win_allocate_shared windows on every call. Uses double-buffered
// epoch slots and C++17-compatible lock-free 64-bit shared-memory atomics so
// lagging followers reading epoch e never race with fast ranks entering e + 1.
class AsyncRTTermBackend {
 public:
  struct alignas(64) ShmTermHeader {
    std::int64_t arrive_count[2];
    std::int64_t done_epoch;
    long long global_counts[2][3];
    alignas(64) std::int64_t mpi_overflow_sends;
    alignas(64) std::int64_t mpi_overflow_recvs;
  };
  static_assert(alignof(ShmTermHeader) >= alignof(std::int64_t),
                "ShmTermHeader must align 64-bit atomic fields");

  struct alignas(64) ShmTermSlot {
    long long counts[2][3];
    alignas(64) std::uint64_t rx_nonempty_mask;
  };

  struct alignas(64) ShmSpscRingHdr {
    alignas(64) std::int64_t tail;
    alignas(64) std::int64_t head;
  };
  static_assert(sizeof(ShmSpscRingHdr) == 128, "ShmSpscRingHdr must isolate tail/head cache lines");

  static constexpr int kMaxP2pLeaders = 32;
  static constexpr int kMaxShmRingRanks = 64;

  inline int world_to_node_rank(int world_rank) const noexcept {
    if (world_rank < 0 || world_rank >= static_cast<int>(world_to_node_rank_.size())) {
      return -1;
    }
    return world_to_node_rank_[static_cast<std::size_t>(world_rank)];
  }

  inline ShmSpscRingHdr *shm_ring_hdr(int dst_nr, int src_nr) const noexcept {
    char *base = peer_rx_base_[static_cast<std::size_t>(dst_nr)] +
                 static_cast<std::size_t>(src_nr) * shm_ring_stride_bytes_;
    return reinterpret_cast<ShmSpscRingHdr *>(base);
  }

  inline GroupPhotonList *shm_ring_slots(int dst_nr, int src_nr) const noexcept {
    char *base = peer_rx_base_[static_cast<std::size_t>(dst_nr)] +
                 static_cast<std::size_t>(src_nr) * shm_ring_stride_bytes_ + sizeof(ShmSpscRingHdr);
    return reinterpret_cast<GroupPhotonList *>(base);
  }

  static AsyncRTTermBackend &instance() noexcept {
    static AsyncRTTermBackend backend;
    return backend;
  }

  // Initializes duplicated termination/leader communicators and optional MPI shared-memory
  // intra-node double-snapshot window for Mattern termination detection.
  void ensure_initialized() {
    if (initialized_) {
      return;
    }
    initialized_ = true;
    register_finalize_callback(&AsyncRTTermBackend::finalize_static);

    Topology &topo = Topology::ensure_initialized();
    node_rank_ = topo.node_rank();
    node_size_ = topo.node_size();
    leader_size_ = topo.num_nodes();
    if (topo.world_size() <= 1) {
      return;
    }

    if (MPI_Comm_dup(topo.world(), &term_comm_) != MPI_SUCCESS) {
      term_comm_ = MPI_COMM_NULL;
    }
    if (node_rank_ == 0 && topo.node_leader_comm() != MPI_COMM_NULL) {
      if (MPI_Comm_dup(topo.node_leader_comm(), &leader_comm_) == MPI_SUCCESS) {
        MPI_Comm_rank(leader_comm_, &leader_rank_);
      } else {
        leader_comm_ = MPI_COMM_NULL;
      }
    }
    int leader_comm_ok = (node_rank_ != 0 || leader_comm_ != MPI_COMM_NULL) ? 1 : 0;
    int all_leaders_ok = leader_comm_ok;
    MPI_Allreduce(&leader_comm_ok, &all_leaders_ok, 1, MPI_INT, MPI_MIN, topo.world());
    use_hier_term_ = (all_leaders_ok != 0 && leader_size_ > 1 && topo.world_size() > leader_size_);

    // Allocate the shared-memory intra-node reduction window under
    // MPI_ERRORS_RETURN (when node_comm is MPI_COMM_TYPE_SHARED), falling back
    // to Linux POSIX /dev/shm (shm_open + mmap + immediate shm_unlink after
    // node barrier) when MPI_Win_allocate_shared is unsupported or node_comm
    // was grouped by hostname (e.g. OpenMPI 4.1.x + osc/ucx).
    int local_posix_shm =
#ifdef __linux__
        (access("/dev/shm", R_OK | W_OK | X_OK) == 0) ? 1 : 0;
#else
        0;
#endif
    int node_posix_shm = local_posix_shm;
    if (topo.node_comm() != MPI_COMM_NULL && node_size_ > 1) {
      MPI_Allreduce(&local_posix_shm, &node_posix_shm, 1, MPI_INT, MPI_MIN, topo.node_comm());
    }
    const bool has_posix_shm = (node_posix_shm != 0);
    const bool want_shm = (topo.node_comm_is_shared() || has_posix_shm) && node_size_ > 1 &&
                          (use_hier_term_ || leader_size_ == 1);
    int win_ok = (use_hier_term_ && node_size_ == 1) ? 1 : 0;
    void *base_ptr = nullptr;
    const std::size_t term_total_bytes =
        sizeof(ShmTermHeader) + static_cast<std::size_t>(node_size_) * sizeof(ShmTermSlot);
    // Try MPI_Win_allocate_shared first on shared node_comm before POSIX /dev/shm fallback.
    if (want_shm && topo.node_comm() != MPI_COMM_NULL) {
      if (topo.node_comm_is_shared()) {
        const MPI_Aint alloc_bytes =
            (node_rank_ == 0) ? static_cast<MPI_Aint>(term_total_bytes) : 0;
        MPI_Errhandler prev_eh = MPI_ERRORS_ARE_FATAL;
        MPI_Comm_get_errhandler(topo.node_comm(), &prev_eh);
        MPI_Comm_set_errhandler(topo.node_comm(), MPI_ERRORS_RETURN);
        void *local_ptr = nullptr;
        const int arc = MPI_Win_allocate_shared(alloc_bytes, 1, MPI_INFO_NULL, topo.node_comm(),
                                                &local_ptr, &shm_win_);
        MPI_Comm_set_errhandler(topo.node_comm(), prev_eh);
        if (arc == MPI_SUCCESS && shm_win_ != MPI_WIN_NULL) {
          MPI_Aint qsz = 0;
          int disp = 1;
          if (MPI_Win_shared_query(shm_win_, 0, &qsz, &disp, &base_ptr) == MPI_SUCCESS &&
              base_ptr != nullptr && qsz >= static_cast<MPI_Aint>(term_total_bytes)) {
            if (node_rank_ == 0) {
              std::memset(base_ptr, 0, term_total_bytes);
            }
            if (MPI_Win_lock_all(MPI_MODE_NOCHECK, shm_win_) == MPI_SUCCESS) {
              win_locked_ = true;
              MPI_Win_sync(shm_win_);
              MPI_Barrier(topo.node_comm());
              win_ok = 1;
            }
          }
        }
      }
#ifdef __linux__
      // Fallback: POSIX /dev/shm mmap when MPI_Win_allocate_shared is unavailable or unsupported.
      if (win_ok == 0 && has_posix_shm) {
        if (shm_win_ != MPI_WIN_NULL) {
          if (win_locked_) {
            MPI_Win_unlock_all(shm_win_);
            win_locked_ = false;
          }
          MPI_Win_free(&shm_win_);
          shm_win_ = MPI_WIN_NULL;
        }
        char shm_name[96] = {};
        if (node_rank_ == 0) {
          std::snprintf(shm_name, sizeof(shm_name), "/enzo_rt_term_%ld_%d",
                        static_cast<long>(getpid()), topo.world_rank());
        }
        MPI_Bcast(shm_name, static_cast<int>(sizeof(shm_name)), MPI_CHAR, 0, topo.node_comm());
        int fd = -1;
        void *mapped = MAP_FAILED;
        int create_ok = 0;
        if (node_rank_ == 0) {
          shm_unlink(shm_name);
          fd = shm_open(shm_name, O_CREAT | O_RDWR | O_EXCL, 0600);
          if (fd >= 0 && ftruncate(fd, static_cast<off_t>(term_total_bytes)) == 0) {
            mapped = mmap(nullptr, term_total_bytes, PROT_READ | PROT_WRITE, MAP_SHARED, fd, 0);
            if (mapped != MAP_FAILED) {
              std::memset(mapped, 0, term_total_bytes);
              create_ok = 1;
            }
          }
          if (fd >= 0) {
            close(fd);
          }
        }
        MPI_Bcast(&create_ok, 1, MPI_INT, 0, topo.node_comm());
        // Non-root node ranks open and mmap the shared termination block before rank 0 unlinks it.
        int local_map_ok = (node_rank_ == 0) ? create_ok : 0;
        if (create_ok != 0 && node_rank_ != 0) {
          fd = shm_open(shm_name, O_RDWR, 0600);
          if (fd >= 0) {
            mapped = mmap(nullptr, term_total_bytes, PROT_READ | PROT_WRITE, MAP_SHARED, fd, 0);
            close(fd);
            if (mapped != MAP_FAILED) {
              local_map_ok = 1;
            }
          }
        }
        MPI_Barrier(topo.node_comm());
        if (node_rank_ == 0) {
          shm_unlink(shm_name);
        }
        int node_map_ok = local_map_ok;
        MPI_Allreduce(&local_map_ok, &node_map_ok, 1, MPI_INT, MPI_MIN, topo.node_comm());
        if (node_map_ok != 0 && mapped != MAP_FAILED) {
          base_ptr = mapped;
          term_posix_mmap_ = mapped;
          term_posix_bytes_ = term_total_bytes;
          win_ok = 1;
        } else if (mapped != MAP_FAILED) {
          munmap(mapped, term_total_bytes);
        }
      }
#endif
    }
    // Activate SHM node termination only when every rank on MPI_COMM_WORLD succeeded.
    int all_ok = win_ok;
    MPI_Allreduce(&win_ok, &all_ok, 1, MPI_INT, MPI_MIN, topo.world());
    if (all_ok != 0 && want_shm) {
      shm_hdr_ = static_cast<ShmTermHeader *>(base_ptr);
      shm_slots_ =
          reinterpret_cast<ShmTermSlot *>(static_cast<char *>(base_ptr) + sizeof(ShmTermHeader));
      use_shm_node_term_ = true;
    } else {
      if (shm_win_ != MPI_WIN_NULL) {
        if (win_locked_) {
          MPI_Win_unlock_all(shm_win_);
          win_locked_ = false;
        }
        MPI_Win_free(&shm_win_);
        shm_win_ = MPI_WIN_NULL;
      }
#ifdef __linux__
      if (term_posix_mmap_ != nullptr) {
        munmap(term_posix_mmap_, term_posix_bytes_);
        term_posix_mmap_ = nullptr;
        term_posix_bytes_ = 0;
      }
#endif
    }
    // Enable 1-hop P2P leader consensus on multi-node jobs (including ppn == 1
    // hybrid MPI+OpenMP runs where node_size_ == 1) when leader_comm_ is small.
    use_p2p_leader_ = (all_leaders_ok != 0 && node_rank_ == 0 && leader_size_ > 1 &&
                       leader_size_ <= kMaxP2pLeaders && leader_comm_ != MPI_COMM_NULL);

    // Allocate NUMA-local lock-free SPSC shared-memory photon rings across intra-node
    // peers so same-node ray transfers bypass MPI_Isend/MPI_Improbe/UCX completely.
    const bool want_pkt_ring = use_shm_node_term_ && env_flag_enabled("ENZO_RT_SHM_RING", true) &&
                               node_size_ > 1 && node_size_ <= kMaxShmRingRanks &&
                               topo.node_comm() != MPI_COMM_NULL;
    if (want_pkt_ring) {
      const std::int64_t cap = (node_size_ <= 32) ? 16384 : 4096;
      const std::size_t raw_stride =
          sizeof(ShmSpscRingHdr) + static_cast<std::size_t>(cap) * sizeof(GroupPhotonList);
      const std::size_t stride = (raw_stride + 63u) & ~static_cast<std::size_t>(63u);
      const std::size_t loc_bytes = static_cast<std::size_t>(node_size_) * stride;

      int pkt_ok = 0;
      std::vector<char *> rx_ptrs(static_cast<std::size_t>(node_size_), nullptr);
      if (shm_win_ != MPI_WIN_NULL) {
        MPI_Errhandler prev_eh = MPI_ERRORS_ARE_FATAL;
        MPI_Comm_get_errhandler(topo.node_comm(), &prev_eh);
        MPI_Comm_set_errhandler(topo.node_comm(), MPI_ERRORS_RETURN);
        void *local_rx_ptr = nullptr;
        const int prc = MPI_Win_allocate_shared(static_cast<MPI_Aint>(loc_bytes), 64, MPI_INFO_NULL,
                                                topo.node_comm(), &local_rx_ptr, &shm_pkt_win_);
        MPI_Comm_set_errhandler(topo.node_comm(), prev_eh);
        if (prc == MPI_SUCCESS && shm_pkt_win_ != MPI_WIN_NULL && local_rx_ptr != nullptr) {
          std::memset(local_rx_ptr, 0, loc_bytes);
          bool queries_ok = true;
          for (int p = 0; p < node_size_; ++p) {
            MPI_Aint qsz = 0;
            int disp = 1;
            void *pbase = nullptr;
            if (MPI_Win_shared_query(shm_pkt_win_, p, &qsz, &disp, &pbase) != MPI_SUCCESS ||
                pbase == nullptr || qsz < static_cast<MPI_Aint>(loc_bytes)) {
              queries_ok = false;
              break;
            }
            rx_ptrs[static_cast<std::size_t>(p)] = static_cast<char *>(pbase);
          }
          if (queries_ok && MPI_Win_lock_all(MPI_MODE_NOCHECK, shm_pkt_win_) == MPI_SUCCESS) {
            pkt_win_locked_ = true;
            MPI_Win_sync(shm_pkt_win_);
            MPI_Barrier(topo.node_comm());
            pkt_ok = 1;
          }
        }
      }
#ifdef __linux__
      // Fallback: allocate lock-free SPSC photon rings in POSIX /dev/shm when MPI_Win fails.
      if (pkt_ok == 0 && has_posix_shm) {
        if (shm_pkt_win_ != MPI_WIN_NULL) {
          if (pkt_win_locked_) {
            MPI_Win_unlock_all(shm_pkt_win_);
            pkt_win_locked_ = false;
          }
          MPI_Win_free(&shm_pkt_win_);
          shm_pkt_win_ = MPI_WIN_NULL;
        }
        const std::size_t total_pkt_bytes = static_cast<std::size_t>(node_size_) * loc_bytes;
        char shm_name[96] = {};
        if (node_rank_ == 0) {
          std::snprintf(shm_name, sizeof(shm_name), "/enzo_rt_pkt_%ld_%d",
                        static_cast<long>(getpid()), topo.world_rank());
        }
        MPI_Bcast(shm_name, static_cast<int>(sizeof(shm_name)), MPI_CHAR, 0, topo.node_comm());
        int create_ok = 0;
        void *mapped = MAP_FAILED;
        if (node_rank_ == 0) {
          shm_unlink(shm_name);
          const int fd = shm_open(shm_name, O_CREAT | O_RDWR | O_EXCL, 0600);
          if (fd >= 0 && ftruncate(fd, static_cast<off_t>(total_pkt_bytes)) == 0) {
            mapped = mmap(nullptr, total_pkt_bytes, PROT_READ | PROT_WRITE, MAP_SHARED, fd, 0);
            if (mapped != MAP_FAILED) {
              create_ok = 1;
            }
          }
          if (fd >= 0) {
            close(fd);
          }
        }
        MPI_Bcast(&create_ok, 1, MPI_INT, 0, topo.node_comm());
        // Non-root node ranks open and mmap the shared photon ring before rank 0 unlinks it.
        int local_map_ok = (node_rank_ == 0) ? create_ok : 0;
        if (create_ok != 0 && node_rank_ != 0) {
          const int fd = shm_open(shm_name, O_RDWR, 0600);
          if (fd >= 0) {
            mapped = mmap(nullptr, total_pkt_bytes, PROT_READ | PROT_WRITE, MAP_SHARED, fd, 0);
            close(fd);
            if (mapped != MAP_FAILED) {
              local_map_ok = 1;
            }
          }
        }
        // First-touch each rank's own receive rings so tmpfs pages allocate in its NUMA domain!
        if (local_map_ok != 0 && mapped != MAP_FAILED) {
          char *my_slice =
              static_cast<char *>(mapped) + static_cast<std::size_t>(node_rank_) * loc_bytes;
          std::memset(my_slice, 0, loc_bytes);
        }
        MPI_Barrier(topo.node_comm());
        if (node_rank_ == 0) {
          shm_unlink(shm_name);
        }
        int node_map_ok = local_map_ok;
        MPI_Allreduce(&local_map_ok, &node_map_ok, 1, MPI_INT, MPI_MIN, topo.node_comm());
        if (node_map_ok != 0 && mapped != MAP_FAILED) {
          pkt_posix_mmap_ = mapped;
          pkt_posix_bytes_ = total_pkt_bytes;
          for (int p = 0; p < node_size_; ++p) {
            rx_ptrs[static_cast<std::size_t>(p)] =
                static_cast<char *>(mapped) + static_cast<std::size_t>(p) * loc_bytes;
          }
          pkt_ok = 1;
        } else if (mapped != MAP_FAILED) {
          munmap(mapped, total_pkt_bytes);
        }
      }
#endif
      // Enable the intra-node SPSC photon ring only if every rank on the node succeeded.
      int node_pkt_ok = pkt_ok;
      MPI_Allreduce(&pkt_ok, &node_pkt_ok, 1, MPI_INT, MPI_MIN, topo.node_comm());
      if (node_pkt_ok != 0) {
        shm_ring_cap_ = cap;
        shm_ring_stride_bytes_ = stride;
        peer_rx_base_ = std::move(rx_ptrs);
        world_to_node_rank_.assign(static_cast<std::size_t>(topo.world_size()), -1);
        const auto &ngr = topo.node_global_ranks();
        for (int nr = 0; nr < static_cast<int>(ngr.size()); ++nr) {
          const int wr = ngr[static_cast<std::size_t>(nr)];
          if (wr >= 0 && wr < topo.world_size()) {
            world_to_node_rank_[static_cast<std::size_t>(wr)] = nr;
          }
        }
        use_shm_photon_ring_ = true;
      } else {
        if (shm_pkt_win_ != MPI_WIN_NULL) {
          if (pkt_win_locked_) {
            MPI_Win_unlock_all(shm_pkt_win_);
            pkt_win_locked_ = false;
          }
          MPI_Win_free(&shm_pkt_win_);
          shm_pkt_win_ = MPI_WIN_NULL;
        }
#ifdef __linux__
        if (pkt_posix_mmap_ != nullptr) {
          munmap(pkt_posix_mmap_, pkt_posix_bytes_);
          pkt_posix_mmap_ = nullptr;
          pkt_posix_bytes_ = 0;
        }
#endif
      }
    }
  }

  static void finalize_static() noexcept { instance().finalize(); }

  // Unlocks/frees the shared-memory window and duplicated communicators before MPI_Finalize.
  void finalize() noexcept {
    int finalized = 0;
    MPI_Finalized(&finalized);
    if (!finalized) {
      if (shm_pkt_win_ != MPI_WIN_NULL) {
        if (pkt_win_locked_) {
          MPI_Win_unlock_all(shm_pkt_win_);
          pkt_win_locked_ = false;
        }
        MPI_Win_free(&shm_pkt_win_);
      }
      if (shm_win_ != MPI_WIN_NULL) {
        if (win_locked_) {
          MPI_Win_unlock_all(shm_win_);
          win_locked_ = false;
        }
        MPI_Win_free(&shm_win_);
      }
      if (leader_comm_ != MPI_COMM_NULL) {
        MPI_Comm_free(&leader_comm_);
      }
      if (term_comm_ != MPI_COMM_NULL) {
        MPI_Comm_free(&term_comm_);
      }
    }
    shm_pkt_win_ = MPI_WIN_NULL;
    shm_win_ = MPI_WIN_NULL;
#ifdef __linux__
    // Unmap POSIX /dev/shm fallback regions and clear all host-side tracking state.
    if (pkt_posix_mmap_ != nullptr) {
      munmap(pkt_posix_mmap_, pkt_posix_bytes_);
      pkt_posix_mmap_ = nullptr;
      pkt_posix_bytes_ = 0;
    }
    if (term_posix_mmap_ != nullptr) {
      munmap(term_posix_mmap_, term_posix_bytes_);
      term_posix_mmap_ = nullptr;
      term_posix_bytes_ = 0;
    }
#endif
    leader_comm_ = MPI_COMM_NULL;
    term_comm_ = MPI_COMM_NULL;
    shm_hdr_ = nullptr;
    shm_slots_ = nullptr;
    peer_rx_base_.clear();
    world_to_node_rank_.clear();
    shm_ring_cap_ = 0;
    shm_ring_stride_bytes_ = 0;
    use_hier_term_ = false;
    use_shm_node_term_ = false;
    use_shm_photon_ring_ = false;
    use_p2p_leader_ = false;
    initialized_ = false;
    epoch_ = 0;
  }

  bool initialized_ = false;
  bool win_locked_ = false;
  bool pkt_win_locked_ = false;
  bool use_hier_term_ = false;
  bool use_shm_node_term_ = false;
  bool use_shm_photon_ring_ = false;
  bool use_p2p_leader_ = false;
  int node_rank_ = 0;
  int node_size_ = 1;
  int leader_rank_ = 0;
  int leader_size_ = 1;
  std::int64_t epoch_ = 0;
  std::int64_t shm_ring_cap_ = 0;
  std::size_t shm_ring_stride_bytes_ = 0;
  MPI_Comm term_comm_ = MPI_COMM_NULL;
  MPI_Comm leader_comm_ = MPI_COMM_NULL;
  MPI_Win shm_win_ = MPI_WIN_NULL;
  MPI_Win shm_pkt_win_ = MPI_WIN_NULL;
  void *term_posix_mmap_ = nullptr;
  std::size_t term_posix_bytes_ = 0;
  void *pkt_posix_mmap_ = nullptr;
  std::size_t pkt_posix_bytes_ = 0;
  ShmTermHeader *shm_hdr_ = nullptr;
  ShmTermSlot *shm_slots_ = nullptr;
  std::vector<char *> peer_rx_base_;
  std::vector<int> world_to_node_rank_;
};

class PhotonAsyncSession {
 public:
  static constexpr std::size_t kMaxPacketsPerSend = 100000;

  explicit PhotonAsyncSession(int tag = MPI_PHOTONGROUP_TAG, MPI_Comm comm = MPI_COMM_WORLD)
      : tag_(tag), comm_(comm), pkt_type_(contiguous_type<GroupPhotonList>()) {
    MPI_Comm_rank(comm_, &my_rank_);
    MPI_Comm_size(comm_, &nranks_);
    if (nranks_ > 1 && comm_ == MPI_COMM_WORLD) {
      backend_ = &AsyncRTTermBackend::instance();
      backend_->ensure_initialized();
      if (backend_->use_p2p_leader_) {
        leader_recv_buf_.assign(static_cast<std::size_t>(backend_->leader_size_) * 3u, 0ll);
        leader_recv_reqs_.reserve(static_cast<std::size_t>(backend_->leader_size_ - 1));
        leader_send_reqs_.reserve(static_cast<std::size_t>(backend_->leader_size_ - 1));
      }
      my_shm_epoch_ = backend_->epoch_;
      use_shm_ring_ = (tag_ == MPI_PHOTONGROUP_TAG) && backend_->use_shm_photon_ring_;
    }
    peer_buckets_.resize(static_cast<std::size_t>(std::max(1, nranks_)));
    active_peers_.reserve(static_cast<std::size_t>(std::max(1, nranks_)));
  }

  bool using_shm_ring() const noexcept { return use_shm_ring_; }

  ~PhotonAsyncSession() noexcept { finalize_pending(); }

  PhotonAsyncSession(const PhotonAsyncSession &) = delete;
  PhotonAsyncSession &operator=(const PhotonAsyncSession &) = delete;

  std::size_t active_send_count() const noexcept { return active_sends_.size(); }
  bool in_consensus() const noexcept { return phase_ != ConsensusPhase::kIdle; }

  void reset_for_reuse() noexcept {
    finalize_pending();
    sent_msgs_ = 0;
    recvd_msgs_ = 0;
    prev_clean_ = false;
    prev_clean_sent_ = -1;
    reap_tick_ = 0;
    idle_polls_ = 0;
    if (backend_ != nullptr) {
      my_shm_epoch_ = backend_->epoch_;
    }
  }

  // Polls in-flight MPI_Isend ray chunks with non-blocking MPI_Testsome,
  // returning completed send vectors to free_send_bufs_ (capped at 256 buffers;
  // larger excess buffers shrink_to_fit) and compacting active_sends_ in place.
  void reap_sends() {
    if (active_sends_.empty()) {
      return;
    }
    test_reqs_.resize(active_sends_.size());
    for (std::size_t i = 0; i < active_sends_.size(); ++i) {
      test_reqs_[i] = active_sends_[i].req;
    }
    done_indices_.resize(active_sends_.size());
    int outcount = 0;
    const int rc = MPI_Testsome(static_cast<int>(test_reqs_.size()), test_reqs_.data(), &outcount,
                                done_indices_.data(), MPI_STATUSES_IGNORE);
    if (rc != MPI_SUCCESS) {
      ENZO_FAIL("PhotonAsyncSession::reap_sends: MPI_Testsome failed.\n");
    }
    if (outcount != MPI_UNDEFINED && outcount > 0) {
      for (int j = 0; j < outcount; ++j) {
        const std::size_t idx = static_cast<std::size_t>(done_indices_[j]);
        active_sends_[idx].req = MPI_REQUEST_NULL;
        active_sends_[idx].buf.clear();
        if (free_send_bufs_.size() < 256u) {
          free_send_bufs_.push_back(std::move(active_sends_[idx].buf));
        } else {
          active_sends_[idx].buf.shrink_to_fit();
        }
      }
      std::size_t w = 0;
      for (std::size_t i = 0; i < active_sends_.size(); ++i) {
        if (active_sends_[i].req != MPI_REQUEST_NULL) {
          if (w != i) {
            active_sends_[w] = std::move(active_sends_[i]);
          }
          w++;
        }
      }
      active_sends_.resize(w);
    }
  }

  // Buckets outgoing remote photon packets into peer_buckets_ without flushing yet.
  void enqueue_outgoing(const std::vector<RemotePhotonPacket> &outgoing) {
    if (nranks_ <= 1 || outgoing.empty()) {
      return;
    }
    for (const RemotePhotonPacket &rp : outgoing) {
      const int dst = static_cast<int>(rp.ToProcessor);
      if (dst >= 0 && dst < nranks_ && dst != my_rank_) {
        auto &bkt = peer_buckets_[static_cast<std::size_t>(dst)];
        if (bkt.empty()) {
          active_peers_.push_back(dst);
        }
        bkt.push_back(rp.pkt);
      }
    }
  }

  // Transmits all peer_buckets_ previously populated by enqueue_outgoing().
  void flush_outgoing() {
    if (nranks_ <= 1 || active_peers_.empty()) {
      reap_sends();
      return;
    }
    auto pop_send_buf = [&]() -> std::vector<GroupPhotonList> {
      if (!free_send_bufs_.empty()) {
        std::vector<GroupPhotonList> b = std::move(free_send_bufs_.back());
        free_send_bufs_.pop_back();
        b.clear();
        return b;
      }
      return {};
    };
    const bool any_sent = !active_peers_.empty();
    for (int dst : active_peers_) {
      auto &vec = peer_buckets_[static_cast<std::size_t>(dst)];
      std::size_t off = 0;
      const int dst_nr = use_shm_ring_ ? backend_->world_to_node_rank(dst) : -1;
      if (dst_nr >= 0) {
        // Fast path: push as many packets as fit into peer's lock-free SPSC /dev/shm ring.
        auto *hdr = backend_->shm_ring_hdr(dst_nr, backend_->node_rank_);
        GroupPhotonList *slots = backend_->shm_ring_slots(dst_nr, backend_->node_rank_);
        const std::int64_t cap = backend_->shm_ring_cap_;
        const std::int64_t mask = cap - 1;
        const std::int64_t t = hdr->tail;
        const std::int64_t h = detail::shm_atomic_load_acquire(hdr->head);
        const std::int64_t avail = cap - (t - h);
        const std::size_t n_push =
            (avail > 0) ? std::min<std::size_t>(vec.size(), static_cast<std::size_t>(avail)) : 0u;
        if (n_push > 0) {
          const std::size_t idx0 = static_cast<std::size_t>(t & mask);
          const std::size_t first = std::min(n_push, static_cast<std::size_t>(cap) - idx0);
          std::memcpy(slots + idx0, vec.data(), first * sizeof(GroupPhotonList));
          if (n_push > first) {
            std::memcpy(slots, vec.data() + first, (n_push - first) * sizeof(GroupPhotonList));
          }
          detail::shm_atomic_store_release(hdr->tail, t + static_cast<std::int64_t>(n_push));
          detail::shm_atomic_fetch_or_u64_release(
              backend_->shm_slots_[dst_nr].rx_nonempty_mask,
              std::uint64_t(1) << static_cast<unsigned>(backend_->node_rank_));
          sent_msgs_ += static_cast<long long>(n_push);
          off = n_push;
        }
        if (off == vec.size()) {
          vec.clear();
          continue;
        }
      }
      // Inter-node peers or intra-node ring overflow: transmit via non-blocking MPI_Isend.
      if (off == 0 && vec.size() <= kMaxPacketsPerSend) {
        std::vector<GroupPhotonList> send_buf = pop_send_buf();
        send_buf.swap(vec);
        if (dst_nr >= 0) {
          detail::shm_atomic_fetch_add_acq_rel(backend_->shm_hdr_->mpi_overflow_sends, 1);
        }
        MPI_Request req = MPI_REQUEST_NULL;
        const int rc = MPI_Isend(send_buf.data(), enzo::mpi_count(send_buf.size()), pkt_type_, dst,
                                 tag_, comm_, &req);
        if (rc != MPI_SUCCESS) {
          ENZO_FAIL("PhotonAsyncSession::post_outgoing: MPI_Isend failed.\n");
        }
        sent_msgs_ += 1;
        active_sends_.push_back({std::move(send_buf), req});
      } else {
        while (off < vec.size()) {
          const std::size_t chunk =
              (vec.size() - off > kMaxPacketsPerSend) ? kMaxPacketsPerSend : (vec.size() - off);
          std::vector<GroupPhotonList> send_buf = pop_send_buf();
          send_buf.assign(vec.begin() + static_cast<std::ptrdiff_t>(off),
                          vec.begin() + static_cast<std::ptrdiff_t>(off + chunk));
          if (dst_nr >= 0) {
            detail::shm_atomic_fetch_add_acq_rel(backend_->shm_hdr_->mpi_overflow_sends, 1);
          }
          MPI_Request req = MPI_REQUEST_NULL;
          const int rc =
              MPI_Isend(send_buf.data(), enzo::mpi_count(chunk), pkt_type_, dst, tag_, comm_, &req);
          if (rc != MPI_SUCCESS) {
            ENZO_FAIL("PhotonAsyncSession::post_outgoing: MPI_Isend failed.\n");
          }
          sent_msgs_ += 1;
          active_sends_.push_back({std::move(send_buf), req});
          off += chunk;
        }
        vec.clear();
      }
    }
    active_peers_.clear();
    if (active_sends_.size() > 32u) {
      reap_sends();
    }
    if (any_sent) {
      idle_polls_ = 0;
    }
  }

  // Buckets outgoing remote photon packets by peer rank and transmits each peer
  // via intra-node lock-free SPSC SHM rings or eager non-blocking MPI_Isend.
  void post_outgoing(const std::vector<RemotePhotonPacket> &outgoing) {
    if (nranks_ <= 1 || outgoing.empty()) {
      reap_sends();
      return;
    }
    active_peers_.clear();
    enqueue_outgoing(outgoing);
    flush_outgoing();
  }

  // Drains all currently queued incoming photon chunks from intra-node SPSC
  // shared-memory rings and (when inter-node or overflowed) non-blocking
  // MPI_Improbe + MPI_Mrecv, accounting recvd_msgs_ for Mattern termination.
  template <typename PacketFn>
  std::size_t poll_incoming(PacketFn &&on_packet) {
    if (nranks_ <= 1) {
      return 0;
    }
    std::size_t total_recvd = 0;
    if (use_shm_ring_) {
      const int me = backend_->node_rank_;
      const std::int64_t cap = backend_->shm_ring_cap_;
      const std::int64_t mask = cap - 1;
      std::size_t shm_got = 0;
      auto &rmask = backend_->shm_slots_[me].rx_nonempty_mask;
      if (detail::shm_atomic_load_u64_acquire(rmask) != 0u) {
        std::uint64_t pending = detail::shm_atomic_exchange_u64_acq_rel(rmask, 0u);
        while (pending != 0u) {
          const int s = __builtin_ctzll(pending);
          pending &= (pending - 1u);
          if (s == me || s >= backend_->node_size_) {
            continue;
          }
          auto *hdr = backend_->shm_ring_hdr(me, s);
          const std::int64_t h = hdr->head;
          const std::int64_t t = detail::shm_atomic_load_acquire(hdr->tail);
          if (t > h) {
            const std::size_t n = static_cast<std::size_t>(t - h);
            const GroupPhotonList *slots = backend_->shm_ring_slots(me, s);
            const std::size_t idx0 = static_cast<std::size_t>(h & mask);
            const std::size_t first = std::min(n, static_cast<std::size_t>(cap) - idx0);
            for (std::size_t k = 0; k < first; ++k) {
              on_packet(slots[idx0 + k]);
            }
            for (std::size_t k = 0; k < n - first; ++k) {
              on_packet(slots[k]);
            }
            detail::shm_atomic_store_release(hdr->head, t);
            shm_got += n;
          }
        }
      }
      if (shm_got > 0) {
        idle_polls_ = 0;
        recvd_msgs_ += static_cast<long long>(shm_got);
        total_recvd += shm_got;
      }
    }
    // Probe MPI only for inter-node jobs or when intra-node SHM overflow sends are in flight.
    const bool need_mpi_probe =
        !use_shm_ring_ || (backend_->leader_size_ > 1) ||
        (detail::shm_atomic_load_acquire(backend_->shm_hdr_->mpi_overflow_sends) !=
         detail::shm_atomic_load_acquire(backend_->shm_hdr_->mpi_overflow_recvs));
    if (need_mpi_probe) {
      long long msgs = 0;
      long long same_node_msgs = 0;
      const std::size_t mpi_recvd = poll_improbe_mrecv<GroupPhotonList>(
          MPI_ANY_SOURCE, tag_, comm_, pkt_type_, recv_tmp_,
          [&](int src, const GroupPhotonList *data, std::size_t count) {
            ++msgs;
            if (use_shm_ring_ && backend_->world_to_node_rank(src) >= 0) {
              ++same_node_msgs;
            }
            for (std::size_t i = 0; i < count; ++i) {
              on_packet(data[i]);
            }
          });
      if (same_node_msgs > 0) {
        detail::shm_atomic_fetch_add_acq_rel(backend_->shm_hdr_->mpi_overflow_recvs,
                                             same_node_msgs);
      }
      if (msgs > 0) {
        idle_polls_ = 0;
        recvd_msgs_ += msgs;
        total_recvd += mpi_recvd;
      }
    }
    return total_recvd;
  }

  // Advances Mattern (1987) double-snapshot count-based termination using a
  // persistent 2-level shared-memory node + leader backend on MPI_COMM_WORLD
  // (or MPI_Iallreduce on custom communicators). Two consecutive snapshots with
  // sum(sent) == sum(recvd) and unchanged sum(sent) prove global quiescence
  // without any MPI_Ibarrier.
  template <typename PacketFn>
  ConsensusStatus step_consensus(bool local_has_work, int local_err, PacketFn &&on_packet) {
    if (nranks_ <= 1) {
      if (local_err != 0) {
        return ConsensusStatus::kError;
      }
      return local_has_work ? ConsensusStatus::kContinue : ConsensusStatus::kDone;
    }

    if (!active_sends_.empty() && ((++reap_tick_ & 31u) == 0u || active_sends_.size() > 64u)) {
      reap_sends();
    }
    const std::size_t recvd = poll_incoming(on_packet);
    const bool busy = local_has_work || recvd > 0;
    if (busy) {
      idle_polls_ = 0;
    }

    // Local helper: evaluate clean double-snapshot completion and wait pending sends.
    auto finish_snapshot = [&]() -> ConsensusStatus {
      phase_ = ConsensusPhase::kIdle;
      idle_polls_ = 0;
      if (recv_counts_[2] != 0) {
        return ConsensusStatus::kError;
      }
      const bool clean = (recv_counts_[0] == recv_counts_[1]);
      if (clean && prev_clean_ && recv_counts_[0] == prev_clean_sent_) {
        prev_clean_ = false;
        prev_clean_sent_ = -1;
        for (ActiveSend &s : active_sends_) {
          if (s.req != MPI_REQUEST_NULL) {
            MPI_Wait(&s.req, MPI_STATUS_IGNORE);
          }
          s.buf.clear();
          if (free_send_bufs_.size() < 256u) {
            free_send_bufs_.push_back(std::move(s.buf));
          }
        }
        active_sends_.clear();
        if (!leader_send_reqs_.empty()) {
          MPI_Waitall(static_cast<int>(leader_send_reqs_.size()), leader_send_reqs_.data(),
                      MPI_STATUSES_IGNORE);
          leader_send_reqs_.clear();
        }
        if (backend_ != nullptr) {
          backend_->epoch_ = my_shm_epoch_;
        }
        return ConsensusStatus::kDone;
      }
      prev_clean_ = clean;
      prev_clean_sent_ = recv_counts_[0];
      return ConsensusStatus::kContinue;
    };

    const bool use_shm = (backend_ != nullptr && backend_->use_shm_node_term_);
    const bool use_hier = (backend_ != nullptr && backend_->use_hier_term_);
    const bool use_p2p = (backend_ != nullptr && backend_->use_p2p_leader_);
    const int slot_idx = static_cast<int>(my_shm_epoch_ & 1ll);

    // Local helper: launch inter-node leader count exchange (1-hop P2P or Iallreduce).
    auto launch_leader_exchange = [&]() {
      if (use_p2p) {
        if (!leader_send_reqs_.empty()) {
          MPI_Waitall(static_cast<int>(leader_send_reqs_.size()), leader_send_reqs_.data(),
                      MPI_STATUSES_IGNORE);
          leader_send_reqs_.clear();
        }
        for (int k = 0; k < 3; ++k) {
          leader_send_buf_[k] = node_counts_[k];
        }
        const int etag = Tag::kRtAsyncLeaderTerm + static_cast<int>(my_shm_epoch_ & 1023ll);
        leader_recv_reqs_.clear();
        for (int p = 0; p < backend_->leader_size_; ++p) {
          if (p == backend_->leader_rank_) {
            continue;
          }
          MPI_Request rreq = MPI_REQUEST_NULL;
          if (MPI_Irecv(leader_recv_buf_.data() + static_cast<std::size_t>(p) * 3u, 3,
                        MPI_LONG_LONG, p, etag, backend_->leader_comm_, &rreq) != MPI_SUCCESS) {
            ENZO_FAIL("PhotonAsyncSession: MPI_Irecv on leader_comm failed.\n");
          }
          leader_recv_reqs_.push_back(rreq);
        }
        for (int p = 0; p < backend_->leader_size_; ++p) {
          if (p == backend_->leader_rank_) {
            continue;
          }
          MPI_Request sreq = MPI_REQUEST_NULL;
          if (MPI_Isend(leader_send_buf_, 3, MPI_LONG_LONG, p, etag, backend_->leader_comm_,
                        &sreq) != MPI_SUCCESS) {
            ENZO_FAIL("PhotonAsyncSession: MPI_Isend on leader_comm failed.\n");
          }
          leader_send_reqs_.push_back(sreq);
        }
      } else {
        if (MPI_Iallreduce(node_counts_, recv_counts_, 3, MPI_LONG_LONG, MPI_SUM,
                           backend_->leader_comm_, &reduce_req_) != MPI_SUCCESS) {
          ENZO_FAIL("PhotonAsyncSession: MPI_Iallreduce on leader_comm failed.\n");
        }
      }
      phase_ = ConsensusPhase::kLeaderReduce;
    };

    // Local helper: sum per-rank shared-memory counters on the node leader.
    auto sum_shm_node_slots = [&](int sidx) {
      node_counts_[0] = 0;
      node_counts_[1] = 0;
      node_counts_[2] = 0;
      for (int r = 0; r < backend_->node_size_; ++r) {
        const auto &sl = backend_->shm_slots_[r];
        node_counts_[0] += sl.counts[sidx][0];
        node_counts_[1] += sl.counts[sidx][1];
        node_counts_[2] += sl.counts[sidx][2];
      }
    };

    // Poll in-flight node-level reduction or shared-memory arrival barrier.
    if (phase_ == ConsensusPhase::kNodeReduce) {
      // Enter next Mattern snapshot via SHM arrival counter, hierarchical Ireduce, or Iallreduce.
      if (use_shm) {
        if (backend_->shm_win_ != MPI_WIN_NULL) {
          MPI_Win_sync(backend_->shm_win_);
        }
        if (backend_->node_rank_ == 0) {
          std::int64_t &arrive_slot = backend_->shm_hdr_->arrive_count[slot_idx];
          if (detail::shm_atomic_load_acquire(arrive_slot) ==
              static_cast<std::int64_t>(backend_->node_size_)) {
            sum_shm_node_slots(slot_idx);
            detail::shm_atomic_store_relaxed(arrive_slot, 0);
            if (backend_->leader_size_ <= 1) {
              for (int k = 0; k < 3; ++k) {
                recv_counts_[k] = node_counts_[k];
                backend_->shm_hdr_->global_counts[slot_idx][k] = node_counts_[k];
              }
              detail::shm_atomic_store_release(backend_->shm_hdr_->done_epoch, my_shm_epoch_);
              if (backend_->shm_win_ != MPI_WIN_NULL) {
                MPI_Win_sync(backend_->shm_win_);
              }
              return finish_snapshot();
            }
            launch_leader_exchange();
          }
        } else {
          if (detail::shm_atomic_load_acquire(backend_->shm_hdr_->done_epoch) >= my_shm_epoch_) {
            for (int k = 0; k < 3; ++k) {
              recv_counts_[k] = backend_->shm_hdr_->global_counts[slot_idx][k];
            }
            return finish_snapshot();
          }
        }
        return ConsensusStatus::kContinue;
      }
      // Poll MPI node Ireduce completion and advance leader or node-broadcast phase.
      int done = 0;
      if (MPI_Test(&reduce_req_, &done, MPI_STATUS_IGNORE) != MPI_SUCCESS) {
        ENZO_FAIL("PhotonAsyncSession: MPI_Test on node Ireduce failed.\n");
      }
      if (done) {
        Topology &topo = Topology::ensure_initialized();
        if (backend_->node_rank_ == 0) {
          launch_leader_exchange();
        } else {
          if (MPI_Ibcast(recv_counts_, 3, MPI_LONG_LONG, 0, topo.node_comm(), &reduce_req_) !=
              MPI_SUCCESS) {
            ENZO_FAIL("PhotonAsyncSession: MPI_Ibcast on node_comm failed.\n");
          }
          phase_ = ConsensusPhase::kNodeBcast;
        }
      }
      return ConsensusStatus::kContinue;
    }

    // Poll inter-node leader exchange (P2P Testall or leader Iallreduce).
    if (phase_ == ConsensusPhase::kLeaderReduce) {
      int done = 0;
      if (use_p2p) {
        if (MPI_Testall(static_cast<int>(leader_recv_reqs_.size()), leader_recv_reqs_.data(), &done,
                        MPI_STATUSES_IGNORE) != MPI_SUCCESS) {
          ENZO_FAIL("PhotonAsyncSession: MPI_Testall on leader_comm failed.\n");
        }
        if (done) {
          leader_recv_reqs_.clear();
          for (int k = 0; k < 3; ++k) {
            recv_counts_[k] = node_counts_[k];
          }
          for (int p = 0; p < backend_->leader_size_; ++p) {
            if (p == backend_->leader_rank_) {
              continue;
            }
            const std::size_t off = static_cast<std::size_t>(p) * 3u;
            recv_counts_[0] += leader_recv_buf_[off];
            recv_counts_[1] += leader_recv_buf_[off + 1u];
            recv_counts_[2] += leader_recv_buf_[off + 2u];
          }
        }
      } else {
        if (MPI_Test(&reduce_req_, &done, MPI_STATUS_IGNORE) != MPI_SUCCESS) {
          ENZO_FAIL("PhotonAsyncSession: MPI_Test on leader Iallreduce failed.\n");
        }
      }
      // Broadcast global leader sum back to intra-node peers via SHM or MPI_Ibcast.
      if (done) {
        if (use_shm) {
          for (int k = 0; k < 3; ++k) {
            backend_->shm_hdr_->global_counts[slot_idx][k] = recv_counts_[k];
          }
          detail::shm_atomic_store_release(backend_->shm_hdr_->done_epoch, my_shm_epoch_);
          if (backend_->shm_win_ != MPI_WIN_NULL) {
            MPI_Win_sync(backend_->shm_win_);
          }
          return finish_snapshot();
        }
        if (backend_->node_size_ == 1) {
          return finish_snapshot();
        }
        Topology &topo = Topology::ensure_initialized();
        if (MPI_Ibcast(recv_counts_, 3, MPI_LONG_LONG, 0, topo.node_comm(), &reduce_req_) !=
            MPI_SUCCESS) {
          ENZO_FAIL("PhotonAsyncSession: MPI_Ibcast on node_comm (root) failed.\n");
        }
        phase_ = ConsensusPhase::kNodeBcast;
      }
      return ConsensusStatus::kContinue;
    }

    // Poll final node broadcast or flat Iallreduce completion.
    if (phase_ == ConsensusPhase::kNodeBcast || phase_ == ConsensusPhase::kIallreduce) {
      int done = 0;
      if (MPI_Test(&reduce_req_, &done, MPI_STATUS_IGNORE) != MPI_SUCCESS) {
        ENZO_FAIL("PhotonAsyncSession: MPI_Test on consensus request failed.\n");
      }
      if (done) {
        return finish_snapshot();
      }
      return ConsensusStatus::kContinue;
    }

    // phase_ == ConsensusPhase::kIdle
    if (busy) {
      return ConsensusStatus::kContinue;
    }
    if (!prev_clean_ && ++idle_polls_ < 8u) {
      return ConsensusStatus::kContinue;
    }
    idle_polls_ = 0;
    send_counts_[0] = sent_msgs_;
    send_counts_[1] = recvd_msgs_;
    send_counts_[2] = (local_err != 0) ? 1ll : 0ll;
    recv_counts_[0] = 0;
    recv_counts_[1] = 0;
    recv_counts_[2] = 0;

    // Advance epoch uniformly across all ranks before launching next snapshot.
    if (backend_ != nullptr) {
      ++my_shm_epoch_;
    }

    // Enter next Mattern snapshot via SHM arrival counter, 1-rank-node leader P2P,
    // hierarchical node Ireduce, or flat MPI_Iallreduce.
    if (use_shm) {
      const int next_slot = static_cast<int>(my_shm_epoch_ & 1ll);
      auto &my_sl = backend_->shm_slots_[backend_->node_rank_];
      my_sl.counts[next_slot][0] = send_counts_[0];
      my_sl.counts[next_slot][1] = send_counts_[1];
      my_sl.counts[next_slot][2] = send_counts_[2];
      std::int64_t &arrive_slot = backend_->shm_hdr_->arrive_count[next_slot];
      const std::int64_t arrived = detail::shm_atomic_fetch_add_acq_rel(arrive_slot, 1) + 1;
      if (backend_->shm_win_ != MPI_WIN_NULL) {
        MPI_Win_sync(backend_->shm_win_);
      }
      phase_ = ConsensusPhase::kNodeReduce;
      if (backend_->node_rank_ == 0 && arrived == static_cast<std::int64_t>(backend_->node_size_)) {
        sum_shm_node_slots(next_slot);
        detail::shm_atomic_store_relaxed(arrive_slot, 0);
        if (backend_->leader_size_ <= 1) {
          for (int k = 0; k < 3; ++k) {
            recv_counts_[k] = node_counts_[k];
            backend_->shm_hdr_->global_counts[next_slot][k] = node_counts_[k];
          }
          detail::shm_atomic_store_release(backend_->shm_hdr_->done_epoch, my_shm_epoch_);
          if (backend_->shm_win_ != MPI_WIN_NULL) {
            MPI_Win_sync(backend_->shm_win_);
          }
          return finish_snapshot();
        }
        launch_leader_exchange();
      }
    } else if (use_hier || use_p2p) {
      // Hierarchical MPI_Ireduce on node_comm or direct leader exchange when node_size == 1.
      if (backend_->node_size_ == 1) {
        for (int k = 0; k < 3; ++k) {
          node_counts_[k] = send_counts_[k];
        }
        launch_leader_exchange();
      } else {
        Topology &topo = Topology::ensure_initialized();
        node_counts_[0] = 0;
        node_counts_[1] = 0;
        node_counts_[2] = 0;
        if (MPI_Ireduce(send_counts_, node_counts_, 3, MPI_LONG_LONG, MPI_SUM, 0, topo.node_comm(),
                        &reduce_req_) != MPI_SUCCESS) {
          ENZO_FAIL("PhotonAsyncSession: MPI_Ireduce on node_comm failed.\n");
        }
        phase_ = ConsensusPhase::kNodeReduce;
      }
    } else {
      const MPI_Comm rcomm = (backend_ != nullptr && backend_->term_comm_ != MPI_COMM_NULL)
                                 ? backend_->term_comm_
                                 : comm_;
      if (MPI_Iallreduce(send_counts_, recv_counts_, 3, MPI_LONG_LONG, MPI_SUM, rcomm,
                         &reduce_req_) != MPI_SUCCESS) {
        ENZO_FAIL("PhotonAsyncSession: MPI_Iallreduce failed.\n");
      }
      phase_ = ConsensusPhase::kIallreduce;
    }
    return ConsensusStatus::kContinue;
  }

  // Waits out any remaining active_sends_, reduce_req_, and leader requests,
  // recycling send buffers up to the 256-slot cap and resetting phase_ to
  // kIdle. Skips MPI calls cleanly if MPI_Finalized is already true.
  void finalize_pending() noexcept {
    int finalized = 0;
    MPI_Finalized(&finalized);
    if (finalized) {
      active_sends_.clear();
      return;
    }
    for (ActiveSend &s : active_sends_) {
      if (s.req != MPI_REQUEST_NULL) {
        MPI_Wait(&s.req, MPI_STATUS_IGNORE);
      }
      s.buf.clear();
      if (free_send_bufs_.size() < 256u) {
        free_send_bufs_.push_back(std::move(s.buf));
      }
    }
    active_sends_.clear();
    if (reduce_req_ != MPI_REQUEST_NULL) {
      MPI_Wait(&reduce_req_, MPI_STATUS_IGNORE);
    }
    if (!leader_recv_reqs_.empty()) {
      MPI_Waitall(static_cast<int>(leader_recv_reqs_.size()), leader_recv_reqs_.data(),
                  MPI_STATUSES_IGNORE);
      leader_recv_reqs_.clear();
    }
    if (!leader_send_reqs_.empty()) {
      MPI_Waitall(static_cast<int>(leader_send_reqs_.size()), leader_send_reqs_.data(),
                  MPI_STATUSES_IGNORE);
      leader_send_reqs_.clear();
    }
    if (backend_ != nullptr) {
      backend_->epoch_ = my_shm_epoch_;
    }
    phase_ = ConsensusPhase::kIdle;
  }

 private:
  enum class ConsensusPhase {
    kIdle = 0,
    kIallreduce,
    kNodeReduce,
    kLeaderReduce,
    kNodeBcast,
  };

  struct ActiveSend {
    std::vector<GroupPhotonList> buf;
    MPI_Request req = MPI_REQUEST_NULL;
  };

  int tag_ = MPI_PHOTONGROUP_TAG;
  MPI_Comm comm_ = MPI_COMM_WORLD;
  MPI_Datatype pkt_type_ = MPI_DATATYPE_NULL;
  int my_rank_ = 0;
  int nranks_ = 1;
  AsyncRTTermBackend *backend_ = nullptr;
  bool use_shm_ring_ = false;
  std::int64_t my_shm_epoch_ = 0;
  long long leader_send_buf_[3] = {0, 0, 0};
  std::vector<long long> leader_recv_buf_;
  std::vector<MPI_Request> leader_recv_reqs_;
  std::vector<MPI_Request> leader_send_reqs_;

  std::vector<ActiveSend> active_sends_;
  std::vector<std::vector<GroupPhotonList>> free_send_bufs_;
  std::vector<std::vector<GroupPhotonList>> peer_buckets_;
  std::vector<int> active_peers_;
  std::vector<MPI_Request> test_reqs_;
  std::vector<int> done_indices_;
  std::vector<GroupPhotonList> recv_tmp_;

  ConsensusPhase phase_ = ConsensusPhase::kIdle;
  MPI_Request reduce_req_ = MPI_REQUEST_NULL;
  long long send_counts_[3] = {0, 0, 0};
  long long node_counts_[3] = {0, 0, 0};
  long long recv_counts_[3] = {0, 0, 0};
  long long sent_msgs_ = 0;
  long long recvd_msgs_ = 0;
  long long prev_clean_sent_ = -1;
  bool prev_clean_ = false;
  unsigned int reap_tick_ = 0;
  unsigned int idle_polls_ = 0;
};

// Process-persistent MPI_COMM_WORLD PhotonAsyncSession reused across RT substeps
// (avoiding per-substep send-buffer teardown/reallocation) and finalized cleanly
// before MPI_Finalize via register_finalize_callback.
inline PhotonAsyncSession &persistent_rt_async_session() {
  struct Holder {
    PhotonAsyncSession *ptr = nullptr;
    static void cleanup() noexcept {
      Holder &h = get();
      if (h.ptr != nullptr) {
        h.ptr->finalize_pending();
        delete h.ptr;
        h.ptr = nullptr;
      }
    }
    static Holder &get() noexcept {
      static Holder inst;
      return inst;
    }
  };
  Holder &h = Holder::get();
  if (h.ptr == nullptr) {
    h.ptr = new PhotonAsyncSession(MPI_PHOTONGROUP_TAG, MPI_COMM_WORLD);
    register_finalize_callback(&Holder::cleanup);
  }
  return *h.ptr;
}
#endif  // USE_MPI

}  // namespace enzo::mpi

#endif  // ENZO_MPI_ASYNC_RT_H_
