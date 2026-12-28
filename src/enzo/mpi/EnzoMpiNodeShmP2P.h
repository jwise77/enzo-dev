/***********************************************************************
/
/  SINGLE-NODE LOCK-FREE POSIX /dev/shm POINT-TO-POINT PEER EXCHANGE
/
/  PURPOSE:
/    Provides a persistent, double-buffered, zero-barrier intra-node
/    point-to-point transport over POSIX /dev/shm for coalesced peer-span
/    halo exchanges (HostPotentialExchangeSession, HostMassOverlapExchange,
/    ExchangeAndInterpolateParentBoundariesHost, and SiblingHaloSession).
/
/    Eliminates UCX MPI_Recv_init/MPI_Send_init/MPI_Startall/MPI_Waitall
/    overhead across thousands of fine-level AMR exchanges per cycle while
/    automatically falling back to standard MPI for multi-node jobs,
/    non-Linux platforms, or peer spans larger than the per-pair slot cap.
/
************************************************************************/

#ifndef ENZO_MPI_NODE_SHM_P2P_H_
#define ENZO_MPI_NODE_SHM_P2P_H_

#include <atomic>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <vector>

#ifdef USE_MPI
#include <mpi.h>
#endif

#if defined(__linux__) && defined(USE_MPI)
#include <fcntl.h>
#include <sched.h>
#include <sys/mman.h>
#include <sys/stat.h>
#include <unistd.h>
#endif

#if defined(__x86_64__) || defined(_M_X64)
#include <immintrin.h>
#endif

#include "mpi/EnzoMpi.h"

namespace enzo::mpi {

enum class ShmP2PChannelId : int {
  kPotential = 0,
  kMassOverlap = 1,
  kParentBoundary = 2,
  kSiblingHalo = 3,
  kCount = 4,
};

struct ShmP2PRecvSpan {
  int peer = 0;
  std::size_t elem_offset = 0;
  std::size_t elem_count = 0;
};

class NodeShmP2PChannel {
 public:
  static constexpr int kMaxRanks = 128;
  static constexpr std::size_t kNumSlots = 2;

  explicit NodeShmP2PChannel(int channel_id) noexcept : channel_id_(channel_id) {}

  ~NodeShmP2PChannel() noexcept {
#if defined(__linux__) && defined(USE_MPI)
    if (mapped_ != nullptr && mapped_bytes_ > 0) {
      munmap(mapped_, mapped_bytes_);
      mapped_ = nullptr;
      mapped_bytes_ = 0;
    }
#endif
  }

  NodeShmP2PChannel(const NodeShmP2PChannel &) = delete;
  NodeShmP2PChannel &operator=(const NodeShmP2PChannel &) = delete;

  static NodeShmP2PChannel &get(ShmP2PChannelId id) noexcept {
    static NodeShmP2PChannel ch0(0);
    static NodeShmP2PChannel ch1(1);
    static NodeShmP2PChannel ch2(2);
    static NodeShmP2PChannel ch3(3);
    switch (id) {
      case ShmP2PChannelId::kPotential:
        return ch0;
      case ShmP2PChannelId::kMassOverlap:
        return ch1;
      case ShmP2PChannelId::kParentBoundary:
        return ch2;
      default:
        return ch3;
    }
  }

  // Collective over MPI_COMM_WORLD on first call. Lazily maps one double-buffered
  // POSIX /dev/shm region when running single-node with 2 <= P <= kMaxRanks.
  bool ensure_initialized() noexcept {
    if (init_attempted_) {
      return enabled_;
    }
    init_attempted_ = true;
#if defined(__linux__) && defined(USE_MPI)
    int mpi_init = 0;
    MPI_Initialized(&mpi_init);
    if (!mpi_init) {
      return false;
    }
    const Topology &topo = Topology::ensure_initialized();
    const int P = topo.world_size();
    const int me = topo.world_rank();
    if (P <= 1 || P > kMaxRanks || topo.node_size() != P || topo.node_comm() == MPI_COMM_NULL) {
      return false;
    }

    // Fold per-rank /dev/shm permissions and host-RAM slot sizing into a globally
    // symmetric MPI_Allreduce(MPI_MIN) pre-flight so every rank agrees before MPI_Bcast.
    const bool shm_accessible = (access("/dev/shm", R_OK | W_OK | X_OK) == 0);
    std::size_t host_ram = 0;
    const long pages = sysconf(_SC_PHYS_PAGES);
    const long psize = sysconf(_SC_PAGE_SIZE);
    if (pages > 0 && psize > 0) {
      host_ram = static_cast<std::size_t>(pages) * static_cast<std::size_t>(psize);
    }
    const std::size_t max_budget = (host_ram >= (std::size_t(128) << 30))
                                       ? (std::size_t(1280) << 20)
                                       : (std::size_t(64) << 20);
    const std::size_t pairs = static_cast<std::size_t>(P) * static_cast<std::size_t>(P);
    std::size_t local_sb = std::size_t(256) << 10;
    while (local_sb > (std::size_t(16) << 10) && pairs * kNumSlots * local_sb > max_budget) {
      local_sb >>= 1;
    }
    const int local_preflight_sb = (shm_accessible && pairs * kNumSlots * local_sb <= max_budget)
                                       ? static_cast<int>(local_sb)
                                       : 0;
    int global_sb = 0;
    MPI_Allreduce(&local_preflight_sb, &global_sb, 1, MPI_INT, MPI_MIN, topo.world());
    if (global_sb <= 0) {
      return false;
    }
    const std::size_t sb = static_cast<std::size_t>(global_sb);

    const std::size_t ctrl_bytes = align_up(pairs * sizeof(PeerCtrl), 4096u);
    const std::size_t data_bytes = pairs * kNumSlots * sb;
    const std::size_t total_bytes = ctrl_bytes + data_bytes;

    // Rank 0 creates and sizes the POSIX /dev/shm region, broadcasts its name, and unlinks
    // after every peer maps it so the region cleans up automatically on process exit.
    char shm_name[96] = {};
    if (topo.node_rank() == 0) {
      std::snprintf(shm_name, sizeof(shm_name), "/enzo_p2p_%d_%ld_%d", channel_id_,
                    static_cast<long>(getpid()), me);
    }
    MPI_Bcast(shm_name, static_cast<int>(sizeof(shm_name)), MPI_CHAR, 0, topo.node_comm());

    int create_ok = 0;
    void *mapped = MAP_FAILED;
    if (topo.node_rank() == 0) {
      shm_unlink(shm_name);
      const int fd = shm_open(shm_name, O_CREAT | O_RDWR | O_EXCL, 0600);
      if (fd >= 0 && ftruncate(fd, static_cast<off_t>(total_bytes)) == 0) {
        mapped = mmap(nullptr, total_bytes, PROT_READ | PROT_WRITE, MAP_SHARED, fd, 0);
        if (mapped != MAP_FAILED) {
          // Zero ONLY the compact control header; data slots page-fault lazily on
          // each sender's own NUMA domain on first use.
          std::memset(mapped, 0, ctrl_bytes);
          create_ok = 1;
        }
      }
      if (fd >= 0) {
        close(fd);
      }
    }
    MPI_Bcast(&create_ok, 1, MPI_INT, 0, topo.node_comm());

    // Non-root ranks open and mmap the same /dev/shm region before rank 0 unlinks the name.
    int local_ok = (topo.node_rank() == 0) ? create_ok : 0;
    if (create_ok != 0 && topo.node_rank() != 0) {
      const int fd = shm_open(shm_name, O_RDWR, 0600);
      if (fd >= 0) {
        mapped = mmap(nullptr, total_bytes, PROT_READ | PROT_WRITE, MAP_SHARED, fd, 0);
        close(fd);
        if (mapped != MAP_FAILED) {
          local_ok = 1;
        }
      }
    }
    MPI_Barrier(topo.node_comm());
    if (topo.node_rank() == 0) {
      shm_unlink(shm_name);
    }

    // Verify all ranks mapped successfully before activating the shared-memory channel.
    int all_ok = local_ok;
    MPI_Allreduce(&local_ok, &all_ok, 1, MPI_INT, MPI_MIN, topo.world());
    if (all_ok == 0 || mapped == MAP_FAILED) {
      if (mapped != MAP_FAILED) {
        munmap(mapped, total_bytes);
      }
      return false;
    }

    mapped_ = mapped;
    mapped_bytes_ = total_bytes;
    ctrls_ = reinterpret_cast<PeerCtrl *>(mapped_);
    data_base_ = reinterpret_cast<std::uint8_t *>(mapped_) + ctrl_bytes;
    nranks_ = P;
    my_rank_ = me;
    slot_bytes_ = sb;
    send_seq_.assign(static_cast<std::size_t>(P), 0u);
    recv_seq_.assign(static_cast<std::size_t>(P), 0u);
    enabled_ = true;
    return true;
#else
    return false;
#endif
  }

  bool enabled() const noexcept { return enabled_; }
  std::size_t slot_bytes() const noexcept { return slot_bytes_; }
  bool can_fit_bytes(std::size_t nbytes) const noexcept {
    return enabled_ && nbytes > 0 && nbytes <= slot_bytes_;
  }

  // Copies `nbytes` into the double-buffered SHM slot for `dst_peer` and publishes
  // `ready_seq` with release ordering. Waits only if `dst_peer` is >= 2 exchanges behind.
  void send_bytes(int dst_peer, const void *src_buf, std::size_t nbytes) noexcept {
    const std::uint64_t next_seq = send_seq_[static_cast<std::size_t>(dst_peer)] + 1u;
    PeerCtrl &c = ctrl_at(my_rank_, dst_peer);
    if (next_seq > kNumSlots) {
      const std::uint64_t need_done = next_seq - kNumSlots;
      unsigned spins = 0;
      while (c.done_seq.load(std::memory_order_acquire) < need_done) {
        pause_or_yield(spins);
      }
    }
    std::memcpy(slot_ptr(my_rank_, dst_peer, next_seq), src_buf, nbytes);
    send_seq_[static_cast<std::size_t>(dst_peer)] = next_seq;
    c.ready_seq.store(next_seq, std::memory_order_release);
  }

  // Round-robin waits for all listed peer receives without head-of-line blocking,
  // copies each payload into `dst_base + span.elem_offset`, and releases `done_seq`.
  // Processes spans in chunks of up to `kMaxRanks` so callers with > kMaxRanks spans
  // never overflow the fixed stack arrays.
  template <typename T>
  void wait_and_copy_recvs(const std::vector<ShmP2PRecvSpan> &spans, T *dst_base) noexcept {
    const std::size_t n = spans.size();
    if (n == 0) {
      return;
    }
    for (std::size_t base = 0; base < n; base += static_cast<std::size_t>(kMaxRanks)) {
      const std::size_t chunk =
          std::min<std::size_t>(static_cast<std::size_t>(kMaxRanks), n - base);
      std::uint8_t done_flag[kMaxRanks];
      std::uint64_t want_seq[kMaxRanks];
      for (std::size_t i = 0; i < chunk; ++i) {
        done_flag[i] = 0;
        const int p = spans[base + i].peer;
        const std::uint64_t nxt = recv_seq_[static_cast<std::size_t>(p)] + 1u;
        recv_seq_[static_cast<std::size_t>(p)] = nxt;
        want_seq[i] = nxt;
      }

      // Spin/yield round-robin across ready_seq until every peer in this chunk completes.
      std::size_t remaining = chunk;
      unsigned idle_spins = 0;
      while (remaining > 0) {
        bool progressed = false;
        for (std::size_t i = 0; i < chunk; ++i) {
          if (done_flag[i]) {
            continue;
          }
          const ShmP2PRecvSpan &sp = spans[base + i];
          PeerCtrl &c = ctrl_at(sp.peer, my_rank_);
          if (c.ready_seq.load(std::memory_order_acquire) >= want_seq[i]) {
            const std::size_t nbytes = sp.elem_count * sizeof(T);
            std::memcpy(dst_base + sp.elem_offset, slot_ptr(sp.peer, my_rank_, want_seq[i]),
                        nbytes);
            c.done_seq.store(want_seq[i], std::memory_order_release);
            done_flag[i] = 1;
            --remaining;
            progressed = true;
          }
        }
        if (!progressed && remaining > 0) {
          pause_or_yield(idle_spins);
        } else {
          idle_spins = 0;
        }
      }
    }
  }

 private:
  struct alignas(64) PeerCtrl {
    std::atomic<std::uint64_t> ready_seq;
    std::atomic<std::uint64_t> done_seq;
    std::uint64_t pad[6];
  };

  static constexpr std::size_t align_up(std::size_t n, std::size_t a) noexcept {
    return (n + a - 1u) & ~(a - 1u);
  }

  static inline void pause_or_yield(unsigned &spins) noexcept {
#if defined(__x86_64__) || defined(_M_X64)
    _mm_pause();
#endif
    ++spins;
#ifdef USE_MPI
    // Pump MPI/UCX rendezvous progress frequently once a peer wait exceeds ~64 spins
    // so pending non-blocking MPI_Isends (e.g. DepositBaryons) cannot starve while
    // this rank spins on SHM; keep sched_yield() sparse to avoid CFS wakeup stalls.
    if (spins >= 64u && (spins & 7u) == 0u) {
      int flag = 0;
      MPI_Iprobe(MPI_ANY_SOURCE, MPI_ANY_TAG, MPI_COMM_WORLD, &flag, MPI_STATUS_IGNORE);
    }
#endif
    if ((spins & 16383u) == 0u) {
#if defined(__linux__) && defined(USE_MPI)
      sched_yield();
#endif
    }
  }

  inline PeerCtrl &ctrl_at(int src, int dst) noexcept {
    return ctrls_[static_cast<std::size_t>(src) * static_cast<std::size_t>(nranks_) +
                  static_cast<std::size_t>(dst)];
  }

  inline std::uint8_t *slot_ptr(int src, int dst, std::uint64_t seq) noexcept {
    const std::size_t pair_idx = static_cast<std::size_t>(src) * static_cast<std::size_t>(nranks_) +
                                 static_cast<std::size_t>(dst);
    const std::size_t slot_idx = pair_idx * kNumSlots + static_cast<std::size_t>(seq & 1u);
    return data_base_ + slot_idx * slot_bytes_;
  }

  int channel_id_ = 0;
  bool init_attempted_ = false;
  bool enabled_ = false;
  int nranks_ = 1;
  int my_rank_ = 0;
  std::size_t slot_bytes_ = 0;
  void *mapped_ = nullptr;
  std::size_t mapped_bytes_ = 0;
  PeerCtrl *ctrls_ = nullptr;
  std::uint8_t *data_base_ = nullptr;
  std::vector<std::uint64_t> send_seq_;
  std::vector<std::uint64_t> recv_seq_;
};

}  // namespace enzo::mpi

#endif  // ENZO_MPI_NODE_SHM_P2P_H_
