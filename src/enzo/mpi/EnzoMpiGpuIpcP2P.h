/***********************************************************************
/
/  INTRA-NODE DIRECT GPU-TO-GPU CUDA IPC POINT-TO-POINT PEER TRANSPORT
/
/  PURPOSE:
/    Provides a persistent, double-buffered, zero-MPI-barrier intra-node
/    direct GPU-to-GPU transport over NVLink/NVSwitch/PCIe P2P using CUDA
/    Driver API IPC handles (loaded dynamically via dlopen("libcuda.so.1"),
/    zero libcudart/libcuda link dependency) paired with lock-free POSIX
/    /dev/shm atomic ready_seq/done_seq synchronization.
/
/    Replaces host-staged D2H -> MPI -> H2D bounces (~25 GB/s pinned) with
/    direct device-to-device NVLink copies (~775 GB/s aggregate on 2xH200
/    NV18) across coalesced PeerSpan exchanges (SBC sibling/parent halos,
/    PDF potential/mass overlap, UFG projection/fluxes, RH CopyZones/IFV,
/    LoadBalance grid migration, and particle/photon transfers).
/
/    Hybrid multi-node safe: intra-node peers use direct CUDA IPC while
/    inter-node peers seamlessly fall back to standard MPI.
/
************************************************************************/

#ifndef ENZO_MPI_GPU_IPC_P2P_H_
#define ENZO_MPI_GPU_IPC_P2P_H_

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>

#ifdef USE_MPI
#include <mpi.h>
#endif

#if defined(__linux__) && defined(USE_MPI)
#include <dlfcn.h>
#include <fcntl.h>
#include <sched.h>
#include <sys/mman.h>
#include <sys/stat.h>
#include <unistd.h>
#endif

#if defined(__x86_64__) || defined(_M_X64)
#include <immintrin.h>
#endif

#include "EnzoDevicePool.h"
#include "EnzoTarget.h"
#include "mpi/EnzoMpi.h"

namespace enzo::mpi {

enum class GpuIpcChannelId : int {
  kDefault = 0,
  kSecondary = 1,
  kCount = 2,
};

enum class GpuCommMode : int {
  kIpc = 0,
  kMpiCuda = 1,
  kHost = 2,
  kHybrid = 3,
};

inline bool mpi_runtime_cuda_aware() noexcept {
#if defined(__linux__) && defined(USE_MPI)
  using FnQueryCuda = int (*)();
  void *sym = dlsym(RTLD_DEFAULT, "MPIX_Query_cuda_support");
  if (sym != nullptr) {
    auto fn = reinterpret_cast<FnQueryCuda>(sym);
    return fn() != 0;
  }
#endif
  return false;
}

inline GpuCommMode gpu_comm_mode() noexcept {
  static const GpuCommMode mode = []() noexcept -> GpuCommMode {
    const char *env = std::getenv("ENZO_GPU_COMM_MODE");
    if (env != nullptr && env[0] != '\0') {
      if (std::strcmp(env, "mpi_cuda") == 0 || std::strcmp(env, "cuda_mpi") == 0) {
        return GpuCommMode::kMpiCuda;
      }
      if (std::strcmp(env, "hybrid") == 0) {
        return GpuCommMode::kHybrid;
      }
      if (std::strcmp(env, "host") == 0 || std::strcmp(env, "staged") == 0) {
        return GpuCommMode::kHost;
      }
      if (std::strcmp(env, "ipc") == 0) {
        return GpuCommMode::kIpc;
      }
    }
    if (!env_flag_enabled("ENZO_GPU_IPC_P2P", true)) {
      return GpuCommMode::kHost;
    }
    return mpi_runtime_cuda_aware() ? GpuCommMode::kHybrid : GpuCommMode::kIpc;
  }();
  return mode;
}

struct GpuIpcPeerSpan {
  int peer = 0;
  std::size_t elem_offset = 0;
  std::size_t elem_count = 0;
};

struct GpuIpcStats {
  std::uint64_t send_bytes = 0;
  std::uint64_t recv_bytes = 0;
  std::uint64_t send_calls = 0;
  std::uint64_t recv_calls = 0;
  double send_time_s = 0.0;
  double recv_time_s = 0.0;
  std::size_t slot_bytes = 0;
  int node_size = 1;
  bool enabled = false;
};

class NodeGpuIpcP2P {
 public:
  static constexpr int kMaxNodeRanks = 32;
  static constexpr std::size_t kNumSlots = 2;

  explicit NodeGpuIpcP2P(int channel_id, std::size_t max_slot_bytes) noexcept
      : channel_id_(channel_id), max_slot_bytes_(max_slot_bytes) {}

  static NodeGpuIpcP2P &get(GpuIpcChannelId id = GpuIpcChannelId::kDefault) noexcept {
    static NodeGpuIpcP2P ch0(0, std::size_t(64) << 20);
    static NodeGpuIpcP2P ch1(1, std::size_t(16) << 20);
    return (id == GpuIpcChannelId::kSecondary) ? ch1 : ch0;
  }

  NodeGpuIpcP2P(const NodeGpuIpcP2P &) = delete;
  NodeGpuIpcP2P &operator=(const NodeGpuIpcP2P &) = delete;

  // Must be called collectively across MPI_COMM_WORLD (or topo.node_comm())
  // once MPI and the OpenMP GPU device runtime have been initialized.
  static void init_all_channels_collective() noexcept {
    (void)get(GpuIpcChannelId::kDefault).ensure_initialized(/*collective_allowed=*/true);
    (void)get(GpuIpcChannelId::kSecondary).ensure_initialized(/*collective_allowed=*/true);
  }

  // Collective over topo.node_comm() ONLY when `collective_allowed == true` on
  // the first call. Non-collective callers (the default) never enter node_comm
  // collectives and simply query whether collective initialization succeeded,
  // avoiding rank-divergent deadlocks before EvolveHierarchy or on empty ranks.
  bool ensure_initialized(bool collective_allowed = false) noexcept {
    if (init_attempted_) {
      return enabled_;
    }
    if (!collective_allowed) {
      return false;
    }
    init_attempted_ = true;
#if defined(__linux__) && defined(USE_MPI) && defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
    const GpuCommMode comm_mode = gpu_comm_mode();
    if (comm_mode == GpuCommMode::kHost) {
      return false;
    }
    if (!enzo::target::gpu_active() || enzo::target::unified_memory_compiled()) {
      return false;
    }
    int mpi_init = 0;
    MPI_Initialized(&mpi_init);
    if (!mpi_init) {
      return false;
    }
    const Topology &topo = Topology::ensure_initialized();
    const int P = topo.world_size();
    const int N = topo.node_size();
    const int nr = topo.node_rank();
    if (P <= 1 || N <= 1 || N > kMaxNodeRanks || topo.node_comm() == MPI_COMM_NULL) {
      return false;
    }

    if (comm_mode == GpuCommMode::kMpiCuda) {
      world_to_node_.assign(static_cast<std::size_t>(P), -1);
      const auto &ng = topo.node_global_ranks();
      for (int p = 0; p < N && static_cast<std::size_t>(p) < ng.size(); ++p) {
        const int wr = ng[static_cast<std::size_t>(p)];
        if (wr >= 0 && wr < P) {
          world_to_node_[static_cast<std::size_t>(wr)] = p;
        }
      }
      world_size_ = P;
      node_size_ = N;
      my_node_rank_ = nr;
      slot_bytes_ = 0;
      mpi_cuda_active_ = true;
      enabled_ = true;
      static bool cb_registered = false;
      if (!cb_registered) {
        cb_registered = true;
        register_finalize_callback([]() noexcept {
          NodeGpuIpcP2P::get(GpuIpcChannelId::kDefault).finalize();
          NodeGpuIpcP2P::get(GpuIpcChannelId::kSecondary).finalize();
        });
      }
      return true;
    }

    // Step 1: Dynamically load CUDA Driver API entry points from libcuda.so.1.
    int local_api_ok = load_cuda_driver_api() ? 1 : 0;
    int all_api_ok = 0;
    MPI_Allreduce(&local_api_ok, &all_api_ok, 1, MPI_INT, MPI_MIN, topo.node_comm());
    if (all_api_ok == 0) {
      return false;
    }

    // Step 2: Bind the active device's primary CUDA context (shared with libomptarget).
    int local_ctx_ok = bind_context() ? 1 : 0;
    int all_ctx_ok = 0;
    MPI_Allreduce(&local_ctx_ok, &all_ctx_ok, 1, MPI_INT, MPI_MIN, topo.node_comm());
    if (all_ctx_ok == 0) {
      return false;
    }

    // Step 3: Size per-peer double-buffered slot from free VRAM and node rank count.
    std::size_t free_vram = 0;
    std::size_t total_vram = 0;
    if (fn_mem_get_info_ != nullptr) {
      (void)fn_mem_get_info_(&free_vram, &total_vram);
    }
    const std::size_t peer_cnt = static_cast<std::size_t>(N - 1);
    std::size_t budget =
        (total_vram >= (std::size_t(70) << 30))
            ? ((channel_id_ == 0) ? (std::size_t(512) << 20) : (std::size_t(128) << 20))
            : ((total_vram >= (std::size_t(40) << 30))
                   ? ((channel_id_ == 0) ? (std::size_t(256) << 20) : (std::size_t(64) << 20))
                   : ((total_vram >= (std::size_t(12) << 30))
                          ? ((channel_id_ == 0) ? (std::size_t(64) << 20) : (std::size_t(16) << 20))
                          : (std::size_t(8) << 20)));
    if (channel_id_ == 0) {
      if (const char *env_mb = std::getenv("ENZO_GPU_IPC_SLOT_MB")) {
        const long long mb = std::atoll(env_mb);
        if (mb > 0 && mb <= 256) {
          budget = static_cast<std::size_t>(mb) * peer_cnt * kNumSlots * (std::size_t(1) << 20);
        }
      }
    }
    if (free_vram > 0 && budget > free_vram / 8u) {
      budget = free_vram / 8u;
    }
    std::size_t local_sb = max_slot_bytes_;
    while (local_sb > (std::size_t(1) << 20) && peer_cnt * kNumSlots * local_sb > budget) {
      local_sb >>= 1;
    }
    const bool shm_ok = (access("/dev/shm", R_OK | W_OK | X_OK) == 0);
    const std::uint64_t local_sb_u64 = (shm_ok && peer_cnt * kNumSlots * local_sb <= budget)
                                           ? static_cast<std::uint64_t>(local_sb)
                                           : 0u;
    std::uint64_t node_sb_u64 = 0u;
    MPI_Allreduce(&local_sb_u64, &node_sb_u64, 1, MPI_UINT64_T, MPI_MIN, topo.node_comm());
    if (node_sb_u64 == 0u) {
      return false;
    }
    const std::size_t sb = static_cast<std::size_t>(node_sb_u64);
    const std::size_t pool_bytes = peer_cnt * kNumSlots * sb;

    // Step 4: Create dedicated non-blocking IPC copy stream, handoff events, and device slab.
    CUdeviceptr local_dptr = 0;
    CUstream local_stream = nullptr;
    CUevent local_handoff_ev = nullptr;
    CUevent local_send_done_ev = nullptr;
    CUevent local_recv_done_ev = nullptr;
    CuIpcMemHandle my_handle{};
    int local_alloc_ok = 0;
    if (fn_stream_create_(&local_stream, kCuStreamNonBlocking) == kCudaSuccess &&
        fn_mem_alloc_(&local_dptr, pool_bytes) == kCudaSuccess &&
        fn_ipc_get_mem_handle_(&my_handle, local_dptr) == kCudaSuccess) {
      if (fn_event_create_ != nullptr) {
        (void)fn_event_create_(&local_handoff_ev, kCuEventDisableTiming);
        (void)fn_event_create_(&local_send_done_ev, kCuEventDisableTiming);
        (void)fn_event_create_(&local_recv_done_ev, kCuEventDisableTiming);
      }
      local_alloc_ok = 1;
    }
    auto destroy_local_events = [&]() noexcept {
      if (fn_event_destroy_ != nullptr) {
        if (local_handoff_ev != nullptr) {
          (void)fn_event_destroy_(local_handoff_ev);
        }
        if (local_send_done_ev != nullptr) {
          (void)fn_event_destroy_(local_send_done_ev);
        }
        if (local_recv_done_ev != nullptr) {
          (void)fn_event_destroy_(local_recv_done_ev);
        }
      }
    };
    int all_alloc_ok = 0;
    MPI_Allreduce(&local_alloc_ok, &all_alloc_ok, 1, MPI_INT, MPI_MIN, topo.node_comm());
    if (all_alloc_ok == 0) {
      destroy_local_events();
      if (local_dptr != 0) {
        (void)fn_mem_free_(local_dptr);
      }
      if (local_stream != nullptr) {
        (void)fn_stream_destroy_(local_stream);
      }
      return false;
    }

    // Step 5: Allgather CUipcMemHandles on node_comm and open peer IPC mappings.
    std::vector<CuIpcMemHandle> all_handles(static_cast<std::size_t>(N));
    MPI_Allgather(&my_handle, static_cast<int>(sizeof(CuIpcMemHandle)), MPI_BYTE,
                  all_handles.data(), static_cast<int>(sizeof(CuIpcMemHandle)), MPI_BYTE,
                  topo.node_comm());

    std::vector<CUdeviceptr> peer_bases(static_cast<std::size_t>(N), 0);
    int local_open_ok = 1;
    for (int p = 0; p < N; ++p) {
      if (p == nr) {
        peer_bases[static_cast<std::size_t>(p)] = local_dptr;
        continue;
      }
      CUdeviceptr opened = 0;
      const CUresult rc = fn_ipc_open_mem_handle_(&opened, all_handles[static_cast<std::size_t>(p)],
                                                  kCuIpcMemLazyEnablePeerAccess);
      if (rc != kCudaSuccess || opened == 0) {
        local_open_ok = 0;
        break;
      }
      peer_bases[static_cast<std::size_t>(p)] = opened;
    }
    int all_open_ok = 0;
    MPI_Allreduce(&local_open_ok, &all_open_ok, 1, MPI_INT, MPI_MIN, topo.node_comm());
    if (all_open_ok == 0) {
      for (int p = 0; p < N; ++p) {
        if (p != nr && peer_bases[static_cast<std::size_t>(p)] != 0) {
          (void)fn_ipc_close_mem_handle_(peer_bases[static_cast<std::size_t>(p)]);
        }
      }
      destroy_local_events();
      (void)fn_mem_free_(local_dptr);
      (void)fn_stream_destroy_(local_stream);
      return false;
    }

    // Step 6: Map tiny POSIX /dev/shm atomic control block across node_comm.
    const std::size_t pairs = static_cast<std::size_t>(N) * static_cast<std::size_t>(N);
    const std::size_t ctrl_bytes = align_up(pairs * sizeof(PeerCtrl), 4096u);
    char shm_name[96] = {};
    if (nr == 0) {
      std::snprintf(shm_name, sizeof(shm_name), "/enzo_gpu_ipc_%d_%ld_%d", channel_id_,
                    static_cast<long>(getpid()), topo.world_rank());
    }
    MPI_Bcast(shm_name, static_cast<int>(sizeof(shm_name)), MPI_CHAR, 0, topo.node_comm());

    int create_ok = 0;
    void *mapped = MAP_FAILED;
    if (nr == 0) {
      shm_unlink(shm_name);
      const int fd = shm_open(shm_name, O_CREAT | O_RDWR | O_EXCL, 0600);
      if (fd >= 0 && ftruncate(fd, static_cast<off_t>(ctrl_bytes)) == 0) {
        mapped = mmap(nullptr, ctrl_bytes, PROT_READ | PROT_WRITE, MAP_SHARED, fd, 0);
        if (mapped != MAP_FAILED) {
          std::memset(mapped, 0, ctrl_bytes);
          create_ok = 1;
        }
      }
      if (fd >= 0) {
        close(fd);
      }
    }
    MPI_Bcast(&create_ok, 1, MPI_INT, 0, topo.node_comm());
    int local_shm_ok = (nr == 0) ? create_ok : 0;
    if (create_ok != 0 && nr != 0) {
      const int fd = shm_open(shm_name, O_RDWR, 0600);
      if (fd >= 0) {
        mapped = mmap(nullptr, ctrl_bytes, PROT_READ | PROT_WRITE, MAP_SHARED, fd, 0);
        close(fd);
        if (mapped != MAP_FAILED) {
          local_shm_ok = 1;
        }
      }
    }
    MPI_Barrier(topo.node_comm());
    if (nr == 0) {
      shm_unlink(shm_name);
    }
    int all_shm_ok = 0;
    MPI_Allreduce(&local_shm_ok, &all_shm_ok, 1, MPI_INT, MPI_MIN, topo.node_comm());
    if (all_shm_ok == 0 || mapped == MAP_FAILED) {
      if (mapped != MAP_FAILED) {
        munmap(mapped, ctrl_bytes);
      }
      for (int p = 0; p < N; ++p) {
        if (p != nr && peer_bases[static_cast<std::size_t>(p)] != 0) {
          (void)fn_ipc_close_mem_handle_(peer_bases[static_cast<std::size_t>(p)]);
        }
      }
      destroy_local_events();
      (void)fn_mem_free_(local_dptr);
      (void)fn_stream_destroy_(local_stream);
      return false;
    }

    // Step 7: Build world_rank -> node_rank lookup table for hybrid multi-node routing.
    world_to_node_.assign(static_cast<std::size_t>(P), -1);
    const auto &ng = topo.node_global_ranks();
    for (int p = 0; p < N && static_cast<std::size_t>(p) < ng.size(); ++p) {
      const int wr = ng[static_cast<std::size_t>(p)];
      if (wr >= 0 && wr < P) {
        world_to_node_[static_cast<std::size_t>(wr)] = p;
      }
    }

    world_size_ = P;
    node_size_ = N;
    my_node_rank_ = nr;
    slot_bytes_ = sb;
    my_recv_base_ = local_dptr;
    ipc_stream_ = local_stream;
    handoff_ev_ = local_handoff_ev;
    send_done_ev_ = local_send_done_ev;
    recv_done_ev_ = local_recv_done_ev;
    peer_recv_bases_ = std::move(peer_bases);
    mapped_ = mapped;
    mapped_bytes_ = ctrl_bytes;
    ctrls_ = reinterpret_cast<PeerCtrl *>(mapped_);
    send_seq_.assign(static_cast<std::size_t>(N), 0u);
    recv_seq_.assign(static_cast<std::size_t>(N), 0u);
    enabled_ = true;

    static bool cb_registered = false;
    if (!cb_registered) {
      cb_registered = true;
      register_finalize_callback([]() noexcept {
        NodeGpuIpcP2P::get(GpuIpcChannelId::kDefault).finalize();
        NodeGpuIpcP2P::get(GpuIpcChannelId::kSecondary).finalize();
      });
    }
    return true;
#else
    return false;
#endif
  }

  void finalize() noexcept {
#if defined(__linux__) && defined(USE_MPI) && defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
    if (enabled_) {
      const char *prof = std::getenv("ENZO_OMP_PROFILE");
      if (prof != nullptr && prof[0] != '0' && prof[0] != '\0' &&
          (send_calls_ > 0 || recv_calls_ > 0)) {
        const double s_mib = static_cast<double>(send_bytes_) / (1024.0 * 1024.0);
        const double r_mib = static_cast<double>(recv_bytes_) / (1024.0 * 1024.0);
        const double s_gbps =
            (send_time_s_ > 0.0) ? (static_cast<double>(send_bytes_) / 1e9 / send_time_s_) : 0.0;
        const double r_gbps =
            (recv_time_s_ > 0.0) ? (static_cast<double>(recv_bytes_) / 1e9 / recv_time_s_) : 0.0;
        if (mpi_cuda_active_) {
          std::fprintf(
              stdout,
              "[OMP_GPU_IPC ch=%d P%d] mode=mpi_cuda send=%.1fMiB(%llu calls, %.3fs, %.1fGB/s) "
              "recv=%.1fMiB(%llu calls, %.3fs, %.1fGB/s)\n",
              channel_id_, Topology::instance().world_rank(), s_mib,
              static_cast<unsigned long long>(send_calls_), send_time_s_, s_gbps, r_mib,
              static_cast<unsigned long long>(recv_calls_), recv_time_s_, r_gbps);
        } else {
          std::fprintf(
              stdout,
              "[OMP_GPU_IPC ch=%d P%d] slot=%.0fMiB send=%.1fMiB(%llu calls, %.3fs, %.1fGB/s) "
              "recv=%.1fMiB(%llu calls, %.3fs, %.1fGB/s)\n",
              channel_id_, Topology::instance().world_rank(),
              static_cast<double>(slot_bytes_) / (1024.0 * 1024.0), s_mib,
              static_cast<unsigned long long>(send_calls_), send_time_s_, s_gbps, r_mib,
              static_cast<unsigned long long>(recv_calls_), recv_time_s_, r_gbps);
        }
        std::fflush(stdout);
      }
      if (mpi_cuda_active_) {
        mpi_cuda_active_ = false;
        enabled_ = false;
        return;
      }
      (void)bind_context();
      flush_pending_sends();
      flush_pending_recvs();
      if (ipc_stream_ != nullptr && fn_stream_sync_ != nullptr) {
        (void)fn_stream_sync_(ipc_stream_);
      }
      int mpi_fin = 0;
      MPI_Finalized(&mpi_fin);
      if (!mpi_fin && Topology::instance().node_comm() != MPI_COMM_NULL) {
        MPI_Barrier(Topology::instance().node_comm());
      }
      for (int p = 0; p < node_size_; ++p) {
        if (p != my_node_rank_ && peer_recv_bases_[static_cast<std::size_t>(p)] != 0 &&
            fn_ipc_close_mem_handle_ != nullptr) {
          (void)fn_ipc_close_mem_handle_(peer_recv_bases_[static_cast<std::size_t>(p)]);
          peer_recv_bases_[static_cast<std::size_t>(p)] = 0;
        }
      }
      if (my_recv_base_ != 0 && fn_mem_free_ != nullptr) {
        (void)fn_mem_free_(my_recv_base_);
        my_recv_base_ = 0;
      }
      if (handoff_ev_ != nullptr && fn_event_destroy_ != nullptr) {
        (void)fn_event_destroy_(handoff_ev_);
        handoff_ev_ = nullptr;
      }
      if (send_done_ev_ != nullptr && fn_event_destroy_ != nullptr) {
        (void)fn_event_destroy_(send_done_ev_);
        send_done_ev_ = nullptr;
      }
      if (recv_done_ev_ != nullptr && fn_event_destroy_ != nullptr) {
        (void)fn_event_destroy_(recv_done_ev_);
        recv_done_ev_ = nullptr;
      }
      if (ipc_stream_ != nullptr && fn_stream_destroy_ != nullptr) {
        (void)fn_stream_destroy_(ipc_stream_);
        ipc_stream_ = nullptr;
      }
      if (mapped_ != nullptr && mapped_bytes_ > 0) {
        munmap(mapped_, mapped_bytes_);
        mapped_ = nullptr;
        mapped_bytes_ = 0;
        ctrls_ = nullptr;
      }
      enabled_ = false;
    }
#endif
  }

  bool enabled() const noexcept { return enabled_; }
  bool mpi_cuda_active() const noexcept { return enabled_ && mpi_cuda_active_; }
  std::size_t slot_bytes() const noexcept { return slot_bytes_; }

  void record_external_send(std::uint64_t bytes, std::uint64_t calls, double dt) noexcept {
    send_bytes_ += bytes;
    send_calls_ += calls;
    send_time_s_ += dt;
  }

  void record_external_recv(std::uint64_t bytes, std::uint64_t calls, double dt) noexcept {
    recv_bytes_ += bytes;
    recv_calls_ += calls;
    recv_time_s_ += dt;
  }

  bool is_intra_node_peer(int world_peer) const noexcept {
    if (!enabled_ || world_peer < 0 || world_peer >= world_size_) {
      return false;
    }
    const int p = world_to_node_[static_cast<std::size_t>(world_peer)];
    return p >= 0 && p != my_node_rank_;
  }

  bool can_send_single_shot(int world_peer, std::size_t nbytes) const noexcept {
    return is_intra_node_peer(world_peer) && nbytes > 0 && nbytes <= slot_bytes_;
  }

  // Non-blocking poll for deferred single-shot sends; releases peer ready_seq
  // immediately once send_done_ev_ signals without blocking the CPU.
  void try_poll_pending_sends() noexcept {
#if defined(__linux__) && defined(USE_MPI) && defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
    if (pending_send_count_ == 0 || !enabled_ || send_done_ev_ == nullptr ||
        fn_event_query_ == nullptr) {
      return;
    }
    if (fn_event_query_(send_done_ev_) == kCudaSuccess) {
      for (std::size_t i = 0; i < pending_send_count_; ++i) {
        ctrl_at(my_node_rank_, pending_dst_nrs_[i])
            .ready_seq.store(pending_next_seqs_[i], std::memory_order_release);
      }
      const double dt =
          std::chrono::duration<double>(std::chrono::steady_clock::now() - pending_send_t0_)
              .count();
      send_bytes_ += pending_send_bytes_;
      send_calls_ += pending_send_count_;
      send_time_s_ += dt;
      pending_send_count_ = 0;
      pending_send_bytes_ = 0;
    }
#endif
  }

  // Non-blocking poll for deferred zero-copy receives; releases peer done_seq
  // immediately once recv_done_ev_ has signaled without blocking the CPU.
  void try_poll_pending_recvs() noexcept {
#if defined(__linux__) && defined(USE_MPI) && defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
    if (pending_recv_count_ == 0 || !enabled_ || !pending_recv_event_recorded_ ||
        recv_done_ev_ == nullptr || fn_event_query_ == nullptr) {
      return;
    }
    if (fn_event_query_(recv_done_ev_) == kCudaSuccess) {
      for (std::size_t i = 0; i < pending_recv_count_; ++i) {
        ctrl_at(pending_recv_src_nrs_[i], my_node_rank_)
            .done_seq.store(pending_recv_seqs_[i], std::memory_order_release);
      }
      recv_bytes_ += pending_recv_bytes_;
      recv_calls_ += pending_recv_count_;
      pending_recv_count_ = 0;
      pending_recv_bytes_ = 0;
      pending_recv_event_recorded_ = false;
    }
#endif
  }

  // Releases peer done_seq immediately when the caller has already synchronized
  // the consumer GPU stream (zero CUDA event record or extra sync overhead).
  void complete_recvs_already_synced() noexcept {
#if defined(__linux__) && defined(USE_MPI) && defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
    if (pending_recv_count_ == 0 || !enabled_) {
      return;
    }
    for (std::size_t i = 0; i < pending_recv_count_; ++i) {
      ctrl_at(pending_recv_src_nrs_[i], my_node_rank_)
          .done_seq.store(pending_recv_seqs_[i], std::memory_order_release);
    }
    recv_bytes_ += pending_recv_bytes_;
    recv_calls_ += pending_recv_count_;
    pending_recv_count_ = 0;
    pending_recv_bytes_ = 0;
    pending_recv_event_recorded_ = false;
#endif
  }

  // Completes any deferred zero-copy single-shot receives, releasing peer done_seq
  // once recv_done_ev_ (recorded on the consumer stream) has signaled.
  void flush_pending_recvs() noexcept {
#if defined(__linux__) && defined(USE_MPI) && defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
    if (pending_recv_count_ == 0 || !enabled_) {
      return;
    }
    const auto t0 = std::chrono::steady_clock::now();
    (void)bind_context();
    if (pending_recv_event_recorded_ && recv_done_ev_ != nullptr && fn_event_sync_ != nullptr) {
      (void)fn_event_sync_(recv_done_ev_);
    } else {
      enzo::device_pool::sync_async_stream_if_dirty();
    }
    for (std::size_t i = 0; i < pending_recv_count_; ++i) {
      ctrl_at(pending_recv_src_nrs_[i], my_node_rank_)
          .done_seq.store(pending_recv_seqs_[i], std::memory_order_release);
    }
    const double dt = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    recv_bytes_ += pending_recv_bytes_;
    recv_calls_ += pending_recv_count_;
    recv_time_s_ += dt;
    pending_recv_count_ = 0;
    pending_recv_bytes_ = 0;
    pending_recv_event_recorded_ = false;
#endif
  }

  // Acquires direct pointers into this rank's local NVLink IPC receive slots without
  // an intermediate D2D copy or CPU stream sync. While waiting for peer ready_seq values,
  // concurrently polls pending outbound sends so ready_seq publishes with minimum latency.
  // Caller MUST invoke mark_recvs_consumed_on_active_stream() right after enqueuing the
  // consumer kernel(s) on the active graph stream.
  bool acquire_device_recvs_single([[maybe_unused]] const std::vector<GpuIpcPeerSpan> &spans,
                                   [[maybe_unused]] std::size_t elem_bytes,
                                   [[maybe_unused]] void **out_slot_ptrs) noexcept {
#if defined(__linux__) && defined(USE_MPI) && defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
    const std::size_t n = spans.size();
    if (n == 0 || n > static_cast<std::size_t>(kMaxNodeRanks) || out_slot_ptrs == nullptr ||
        !enabled_ || recv_done_ev_ == nullptr || fn_event_record_ == nullptr ||
        fn_event_sync_ == nullptr) {
      return false;
    }
    // Enforce unique source peers (<= 1 span per peer per call, well within kNumSlots)
    // before mutating recv_seq_; callers fall back to wait_and_copy_device_recvs_single
    // if multiple spans arrive from the same source peer.
    std::uint8_t seen_src[kMaxNodeRanks] = {};
    for (std::size_t i = 0; i < n; ++i) {
      if (spans[i].elem_count * elem_bytes == 0) {
        continue;
      }
      const int src_nr = world_to_node_[static_cast<std::size_t>(spans[i].peer)];
      if (src_nr < 0 || src_nr >= kMaxNodeRanks || seen_src[src_nr] != 0) {
        return false;
      }
      seen_src[src_nr] = 1;
    }
    if (pending_recv_count_ > 0) {
      flush_pending_recvs();
    }
    const auto t0 = std::chrono::steady_clock::now();
    (void)bind_context();
    std::uint8_t ready_flag[kMaxNodeRanks];
    int src_nrs[kMaxNodeRanks];
    std::uint64_t want_seqs[kMaxNodeRanks];
    std::size_t active_n = 0;
    std::uint64_t total_bytes = 0;
    for (std::size_t i = 0; i < n; ++i) {
      out_slot_ptrs[i] = nullptr;
      const std::size_t nbytes = spans[i].elem_count * elem_bytes;
      if (nbytes == 0) {
        continue;
      }
      const int src_nr = world_to_node_[static_cast<std::size_t>(spans[i].peer)];
      const std::uint64_t nxt = recv_seq_[static_cast<std::size_t>(src_nr)] + 1u;
      recv_seq_[static_cast<std::size_t>(src_nr)] = nxt;
      ready_flag[active_n] = 0;
      src_nrs[active_n] = src_nr;
      want_seqs[active_n] = nxt;
      total_bytes += nbytes;
      ++active_n;
    }
    std::size_t remaining = active_n;
    unsigned idle_spins = 0;
    while (remaining > 0) {
      try_poll_pending_sends();
      bool progressed = false;
      std::size_t ai = 0;
      for (std::size_t i = 0; i < n; ++i) {
        const std::size_t nbytes = spans[i].elem_count * elem_bytes;
        if (nbytes == 0) {
          continue;
        }
        if (!ready_flag[ai]) {
          PeerCtrl &c = ctrl_at(src_nrs[ai], my_node_rank_);
          if (c.ready_seq.load(std::memory_order_acquire) >= want_seqs[ai]) {
            out_slot_ptrs[i] = reinterpret_cast<void *>(my_slot_dptr(src_nrs[ai], want_seqs[ai]));
            ready_flag[ai] = 1;
            --remaining;
            progressed = true;
          }
        }
        ++ai;
      }
      if (!progressed && remaining > 0) {
        pause_or_yield(idle_spins);
      } else {
        idle_spins = 0;
      }
    }
    if (pending_send_count_ > 0) {
      flush_pending_sends();
    }
    const double dt_acq =
        std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    recv_time_s_ += dt_acq;
    for (std::size_t ai = 0; ai < active_n; ++ai) {
      pending_recv_src_nrs_[ai] = src_nrs[ai];
      pending_recv_seqs_[ai] = want_seqs[ai];
    }
    pending_recv_count_ = active_n;
    pending_recv_bytes_ = total_bytes;
    pending_recv_event_recorded_ = false;
    return true;
#else
    return false;
#endif
  }

  // Drains and acknowledges incoming single-shot IPC slots without copying payloads
  // (used on collective error teardown to keep send_seq/recv_seq synchronized).
  void discard_device_recvs_single([[maybe_unused]] const std::vector<GpuIpcPeerSpan> &spans,
                                   [[maybe_unused]] std::size_t elem_bytes) noexcept {
#if defined(__linux__) && defined(USE_MPI) && defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
    if (spans.empty() || !enabled_) {
      return;
    }
    if (pending_recv_count_ > 0) {
      flush_pending_recvs();
    }
    for (const GpuIpcPeerSpan &sp : spans) {
      const std::size_t nbytes = sp.elem_count * elem_bytes;
      if (nbytes == 0) {
        continue;
      }
      const int src_nr = world_to_node_[static_cast<std::size_t>(sp.peer)];
      const std::uint64_t nxt = recv_seq_[static_cast<std::size_t>(src_nr)] + 1u;
      recv_seq_[static_cast<std::size_t>(src_nr)] = nxt;
      PeerCtrl &c = ctrl_at(src_nr, my_node_rank_);
      unsigned spins = 0;
      while (c.ready_seq.load(std::memory_order_acquire) < nxt) {
        try_poll_pending_sends();
        pause_or_yield(spins);
      }
      c.done_seq.store(nxt, std::memory_order_release);
    }
    if (pending_send_count_ > 0) {
      flush_pending_sends();
    }
#endif
  }

  // Records recv_done_ev_ on the active GPU graph stream immediately after the consumer
  // kernel(s) reading direct IPC receive slots have been enqueued (zero CPU sync).
  void mark_recvs_consumed_on_active_stream() noexcept {
#if defined(__linux__) && defined(USE_MPI) && defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
    if (pending_recv_count_ == 0 || !enabled_) {
      return;
    }
    (void)bind_context();
    const auto &sops = enzo::device_pool::device_stream_ops();
    void *be_stream = (sops.native_cuda_stream != nullptr) ? sops.native_cuda_stream() : nullptr;
    if (be_stream != nullptr && recv_done_ev_ != nullptr && fn_event_record_ != nullptr &&
        fn_event_record_(recv_done_ev_, static_cast<CUstream>(be_stream)) == kCudaSuccess) {
      pending_recv_event_recorded_ = true;
      return;
    }
    flush_pending_recvs();
#endif
  }

  // Completes any deferred single-shot IPC sends queued with defer_flush=true,
  // releasing peer ready_seq values once the NVLink copy event finishes.
  void flush_pending_sends() noexcept {
#if defined(__linux__) && defined(USE_MPI) && defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
    if (pending_send_count_ == 0 || !enabled_) {
      return;
    }
    (void)bind_context();
    if (send_done_ev_ != nullptr && fn_event_sync_ != nullptr) {
      (void)fn_event_sync_(send_done_ev_);
    } else if (ipc_stream_ != nullptr && fn_stream_sync_ != nullptr) {
      (void)fn_stream_sync_(ipc_stream_);
    }
    for (std::size_t i = 0; i < pending_send_count_; ++i) {
      ctrl_at(my_node_rank_, pending_dst_nrs_[i])
          .ready_seq.store(pending_next_seqs_[i], std::memory_order_release);
    }
    const double dt =
        std::chrono::duration<double>(std::chrono::steady_clock::now() - pending_send_t0_).count();
    send_bytes_ += pending_send_bytes_;
    send_calls_ += pending_send_count_;
    send_time_s_ += dt;
    pending_send_count_ = 0;
    pending_send_bytes_ = 0;
#endif
  }

  // Single-shot async peer send (requires nbytes <= slot_bytes()).
  // Uses GPU-side CUDA event handoff from the active graph stream to ipc_stream_
  // (avoiding a double host stream sync). When defer_flush=true and all spans fit
  // in one batch, returns immediately after enqueuing the NVLink copy so the caller
  // can launch overlapping rank-local GPU kernels before flush_pending_sends().
  void send_device_spans_single([[maybe_unused]] const std::vector<GpuIpcPeerSpan> &spans,
                                [[maybe_unused]] const void *d_send_base,
                                [[maybe_unused]] std::size_t elem_bytes,
                                [[maybe_unused]] bool defer_flush = false) noexcept {
#if defined(__linux__) && defined(USE_MPI) && defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
    if (spans.empty() || d_send_base == nullptr || !enabled_) {
      return;
    }
    if (pending_recv_count_ > 0) {
      try_poll_pending_recvs();
    }
    if (pending_send_count_ > 0) {
      flush_pending_sends();
    }
    const auto t0 = std::chrono::steady_clock::now();
    (void)bind_context();
    const auto &sops = enzo::device_pool::device_stream_ops();
    if (sops.has_dirty_stream != nullptr && sops.has_dirty_stream()) {
      bool event_ordered = false;
      void *be_stream = (sops.native_cuda_stream != nullptr) ? sops.native_cuda_stream() : nullptr;
      if (be_stream != nullptr && handoff_ev_ != nullptr && fn_event_record_ != nullptr &&
          fn_stream_wait_event_ != nullptr) {
        if (fn_event_record_(handoff_ev_, static_cast<CUstream>(be_stream)) == kCudaSuccess &&
            fn_stream_wait_event_(ipc_stream_, handoff_ev_, 0u) == kCudaSuccess) {
          event_ordered = true;
        }
      }
      if (!event_ordered) {
        enzo::device_pool::sync_async_stream_if_dirty();
        (void)bind_context();
      }
    }
    const CUdeviceptr src_base = reinterpret_cast<CUdeviceptr>(d_send_base);
    int dst_nrs[kMaxNodeRanks];
    std::uint64_t next_seqs[kMaxNodeRanks];
    std::uint8_t peer_queued[kMaxNodeRanks] = {};
    std::size_t n_queued = 0;
    std::uint64_t batch_bytes = 0;
    std::uint64_t total_calls = 0;
    auto flush_queued = [&]() {
      if (n_queued == 0) {
        return;
      }
      (void)fn_stream_sync_(ipc_stream_);
      for (std::size_t i = 0; i < n_queued; ++i) {
        ctrl_at(my_node_rank_, dst_nrs[i]).ready_seq.store(next_seqs[i], std::memory_order_release);
        peer_queued[dst_nrs[i]] = 0;
      }
      total_calls += n_queued;
      n_queued = 0;
    };
    for (const GpuIpcPeerSpan &sp : spans) {
      const std::size_t nbytes = sp.elem_count * elem_bytes;
      if (nbytes == 0) {
        continue;
      }
      const int dst_nr = world_to_node_[static_cast<std::size_t>(sp.peer)];
      if (n_queued >= static_cast<std::size_t>(kMaxNodeRanks) ||
          peer_queued[dst_nr] >= static_cast<std::uint8_t>(kNumSlots)) {
        flush_queued();
      }
      const std::uint64_t next_seq = send_seq_[static_cast<std::size_t>(dst_nr)] + 1u;
      PeerCtrl &c = ctrl_at(my_node_rank_, dst_nr);
      if (next_seq > kNumSlots) {
        const std::uint64_t need_done = next_seq - kNumSlots;
        if (peer_queued[dst_nr] > 0 && c.done_seq.load(std::memory_order_acquire) < need_done) {
          flush_queued();
        }
        unsigned spins = 0;
        while (c.done_seq.load(std::memory_order_acquire) < need_done) {
          if (pending_recv_count_ > 0) {
            try_poll_pending_recvs();
          }
          pause_or_yield(spins);
        }
      }
      const CUdeviceptr dst_slot = peer_slot_dptr(my_node_rank_, dst_nr, next_seq);
      const CUdeviceptr src_ptr = src_base + sp.elem_offset * elem_bytes;
      (void)fn_memcpy_d2d_async_(dst_slot, src_ptr, nbytes, ipc_stream_);
      send_seq_[static_cast<std::size_t>(dst_nr)] = next_seq;
      dst_nrs[n_queued] = dst_nr;
      next_seqs[n_queued] = next_seq;
      ++peer_queued[dst_nr];
      ++n_queued;
      batch_bytes += nbytes;
    }
    if (defer_flush && total_calls == 0 && n_queued > 0 && send_done_ev_ != nullptr &&
        fn_event_record_ != nullptr && fn_event_sync_ != nullptr &&
        fn_event_record_(send_done_ev_, ipc_stream_) == kCudaSuccess) {
      for (std::size_t i = 0; i < n_queued; ++i) {
        pending_dst_nrs_[i] = dst_nrs[i];
        pending_next_seqs_[i] = next_seqs[i];
      }
      pending_send_count_ = n_queued;
      pending_send_bytes_ = batch_bytes;
      pending_send_t0_ = t0;
      return;
    }
    flush_queued();
    if (total_calls > 0) {
      const double dt =
          std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
      send_bytes_ += batch_bytes;
      send_calls_ += total_calls;
      send_time_s_ += dt;
    }
#endif
  }

  // Waits for all single-shot intra-node peer receives without head-of-line blocking,
  // copies each payload in local HBM3e from our IPC recv slot into d_recv_base,
  // syncs ipc_stream_, and releases done_seq.
  void wait_and_copy_device_recvs_single([[maybe_unused]] const std::vector<GpuIpcPeerSpan> &spans,
                                         [[maybe_unused]] void *d_recv_base,
                                         [[maybe_unused]] std::size_t elem_bytes) noexcept {
#if defined(__linux__) && defined(USE_MPI) && defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
    const std::size_t n = spans.size();
    if (n == 0 || d_recv_base == nullptr || !enabled_) {
      return;
    }
    if (pending_recv_count_ > 0) {
      flush_pending_recvs();
    }
    const auto t0 = std::chrono::steady_clock::now();
    (void)bind_context();
    const CUdeviceptr dst_base = reinterpret_cast<CUdeviceptr>(d_recv_base);

    std::uint64_t total_bytes = 0;
    std::uint64_t total_calls = 0;
    for (std::size_t base = 0; base < n; base += static_cast<std::size_t>(kMaxNodeRanks)) {
      const std::size_t chunk =
          std::min<std::size_t>(static_cast<std::size_t>(kMaxNodeRanks), n - base);
      std::uint8_t queued_flag[kMaxNodeRanks];
      std::uint8_t flushed_flag[kMaxNodeRanks];
      int src_nrs[kMaxNodeRanks];
      std::uint64_t want_seqs[kMaxNodeRanks];
      std::uint64_t next_q_seq[kMaxNodeRanks];
      std::uint8_t peer_unflushed[kMaxNodeRanks] = {};
      for (int p = 0; p < node_size_; ++p) {
        next_q_seq[p] = recv_seq_[static_cast<std::size_t>(p)] + 1u;
      }
      std::size_t active_n = 0;
      for (std::size_t i = 0; i < chunk; ++i) {
        const std::size_t nbytes = spans[base + i].elem_count * elem_bytes;
        if (nbytes == 0) {
          continue;
        }
        const int src_nr = world_to_node_[static_cast<std::size_t>(spans[base + i].peer)];
        const std::uint64_t nxt = recv_seq_[static_cast<std::size_t>(src_nr)] + 1u;
        recv_seq_[static_cast<std::size_t>(src_nr)] = nxt;
        queued_flag[active_n] = 0;
        flushed_flag[active_n] = 0;
        src_nrs[active_n] = src_nr;
        want_seqs[active_n] = nxt;
        total_bytes += nbytes;
        ++active_n;
      }

      std::size_t unflushed_cnt = 0;
      auto flush_recvs = [&]() {
        if (unflushed_cnt == 0) {
          return;
        }
        (void)fn_stream_sync_(ipc_stream_);
        for (std::size_t ai = 0; ai < active_n; ++ai) {
          if (queued_flag[ai] && !flushed_flag[ai]) {
            ctrl_at(src_nrs[ai], my_node_rank_)
                .done_seq.store(want_seqs[ai], std::memory_order_release);
            flushed_flag[ai] = 1;
            peer_unflushed[src_nrs[ai]] = 0;
          }
        }
        total_calls += unflushed_cnt;
        unflushed_cnt = 0;
      };

      std::size_t remaining = active_n;
      unsigned idle_spins = 0;
      while (remaining > 0) {
        bool progressed = false;
        std::size_t ai = 0;
        for (std::size_t i = 0; i < chunk; ++i) {
          const std::size_t nbytes = spans[base + i].elem_count * elem_bytes;
          if (nbytes == 0) {
            continue;
          }
          if (!queued_flag[ai] && want_seqs[ai] == next_q_seq[src_nrs[ai]]) {
            PeerCtrl &c = ctrl_at(src_nrs[ai], my_node_rank_);
            if (c.ready_seq.load(std::memory_order_acquire) >= want_seqs[ai]) {
              const CUdeviceptr src_slot = my_slot_dptr(src_nrs[ai], want_seqs[ai]);
              const CUdeviceptr dst_ptr = dst_base + spans[base + i].elem_offset * elem_bytes;
              (void)fn_memcpy_d2d_async_(dst_ptr, src_slot, nbytes, ipc_stream_);
              queued_flag[ai] = 1;
              ++next_q_seq[src_nrs[ai]];
              ++peer_unflushed[src_nrs[ai]];
              ++unflushed_cnt;
              --remaining;
              progressed = true;
              if (peer_unflushed[src_nrs[ai]] >= static_cast<std::uint8_t>(kNumSlots)) {
                flush_recvs();
              }
            }
          }
          ++ai;
        }
        if (!progressed && remaining > 0) {
          if (unflushed_cnt > 0) {
            flush_recvs();
          } else {
            pause_or_yield(idle_spins);
          }
        } else {
          idle_spins = 0;
        }
      }

      flush_recvs();
    }
    if (total_calls > 0) {
      const double dt =
          std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
      recv_bytes_ += total_bytes;
      recv_calls_ += total_calls;
      recv_time_s_ += dt;
    }
#endif
  }

  // Deadlock-free arbitrary-size bulk GPU-to-GPU exchange for intra-node spans
  // (handles messages > slot_bytes() via chunked ping-pong streaming over NVLink).
  void exchange_device_spans_bulk([[maybe_unused]] const std::vector<GpuIpcPeerSpan> &send_spans,
                                  [[maybe_unused]] const void *d_send_base,
                                  [[maybe_unused]] const std::vector<GpuIpcPeerSpan> &recv_spans,
                                  [[maybe_unused]] void *d_recv_base,
                                  [[maybe_unused]] std::size_t elem_bytes) noexcept {
#if defined(__linux__) && defined(USE_MPI) && defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
    if ((send_spans.empty() && recv_spans.empty()) || !enabled_) {
      return;
    }
    if (pending_recv_count_ > 0) {
      flush_pending_recvs();
    }
    if (pending_send_count_ > 0) {
      flush_pending_sends();
    }
    const auto t0 = std::chrono::steady_clock::now();
    enzo::device_pool::sync_async_stream_if_dirty();
    if (mpi_cuda_active_ || gpu_comm_mode() == GpuCommMode::kHybrid) {
      std::vector<MPI_Request> reqs;
      reqs.reserve(send_spans.size() + recv_spans.size());
      std::uint64_t total_rb = 0;
      std::uint64_t total_rc = 0;
      std::uint64_t total_sb = 0;
      std::uint64_t total_sc = 0;
      auto *rbuf = static_cast<char *>(d_recv_base);
      const auto *sbuf = static_cast<const char *>(d_send_base);
      for (const auto &sp : recv_spans) {
        const std::size_t nb = sp.elem_count * elem_bytes;
        if (nb > 0 && rbuf != nullptr) {
          irecv_large(rbuf + sp.elem_offset * elem_bytes, nb, MPI_BYTE, sp.peer, Tag::kGpuCommBulk,
                      MPI_COMM_WORLD, reqs);
          total_rb += nb;
          ++total_rc;
        }
      }
      for (const auto &sp : send_spans) {
        const std::size_t nb = sp.elem_count * elem_bytes;
        if (nb > 0 && sbuf != nullptr) {
          isend_large(sbuf + sp.elem_offset * elem_bytes, nb, MPI_BYTE, sp.peer, Tag::kGpuCommBulk,
                      MPI_COMM_WORLD, reqs);
          total_sb += nb;
          ++total_sc;
        }
      }
      if (!reqs.empty()) {
        MPI_Waitall(static_cast<int>(reqs.size()), reqs.data(), MPI_STATUSES_IGNORE);
      }
      const double dt =
          std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
      if (total_sb > 0) {
        send_bytes_ += total_sb;
        send_calls_ += total_sc;
        send_time_s_ += (total_rb > 0) ? (0.5 * dt) : dt;
      }
      if (total_rb > 0) {
        recv_bytes_ += total_rb;
        recv_calls_ += total_rc;
        recv_time_s_ += (total_sb > 0) ? (0.5 * dt) : dt;
      }
      return;
    }
    (void)bind_context();
    struct SendState {
      int dst_nr = 0;
      CUdeviceptr cur_src = 0;
      std::size_t rem_bytes = 0;
    };
    struct RecvState {
      int src_nr = 0;
      CUdeviceptr cur_dst = 0;
      std::size_t rem_bytes = 0;
    };
    std::vector<SendState> ss;
    ss.reserve(send_spans.size());
    std::uint64_t total_sb = 0;
    for (const auto &sp : send_spans) {
      const std::size_t nb = sp.elem_count * elem_bytes;
      if (nb > 0 && d_send_base != nullptr) {
        ss.push_back({world_to_node_[static_cast<std::size_t>(sp.peer)],
                      reinterpret_cast<CUdeviceptr>(d_send_base) + sp.elem_offset * elem_bytes,
                      nb});
        total_sb += nb;
      }
    }
    std::vector<RecvState> rs;
    rs.reserve(recv_spans.size());
    std::uint64_t total_rb = 0;
    for (const auto &sp : recv_spans) {
      const std::size_t nb = sp.elem_count * elem_bytes;
      if (nb > 0 && d_recv_base != nullptr) {
        rs.push_back({world_to_node_[static_cast<std::size_t>(sp.peer)],
                      reinterpret_cast<CUdeviceptr>(d_recv_base) + sp.elem_offset * elem_bytes,
                      nb});
        total_rb += nb;
      }
    }

    std::size_t rem_s = ss.size();
    std::size_t rem_r = rs.size();
    unsigned idle_spins = 0;
    while (rem_s > 0 || rem_r > 0) {
      bool progressed = false;
      for (auto &s : ss) {
        if (s.rem_bytes == 0) {
          continue;
        }
        const std::uint64_t next_seq = send_seq_[static_cast<std::size_t>(s.dst_nr)] + 1u;
        PeerCtrl &c = ctrl_at(my_node_rank_, s.dst_nr);
        if (next_seq <= kNumSlots ||
            c.done_seq.load(std::memory_order_acquire) >= next_seq - kNumSlots) {
          const std::size_t chunk = std::min(s.rem_bytes, slot_bytes_);
          const CUdeviceptr dst_slot = peer_slot_dptr(my_node_rank_, s.dst_nr, next_seq);
          (void)fn_memcpy_d2d_async_(dst_slot, s.cur_src, chunk, ipc_stream_);
          (void)fn_stream_sync_(ipc_stream_);
          send_seq_[static_cast<std::size_t>(s.dst_nr)] = next_seq;
          c.ready_seq.store(next_seq, std::memory_order_release);
          s.cur_src += chunk;
          s.rem_bytes -= chunk;
          if (s.rem_bytes == 0) {
            --rem_s;
          }
          progressed = true;
        }
      }
      for (auto &r : rs) {
        if (r.rem_bytes == 0) {
          continue;
        }
        const std::uint64_t want_seq = recv_seq_[static_cast<std::size_t>(r.src_nr)] + 1u;
        PeerCtrl &c = ctrl_at(r.src_nr, my_node_rank_);
        if (c.ready_seq.load(std::memory_order_acquire) >= want_seq) {
          const std::size_t chunk = std::min(r.rem_bytes, slot_bytes_);
          const CUdeviceptr src_slot = my_slot_dptr(r.src_nr, want_seq);
          (void)fn_memcpy_d2d_async_(r.cur_dst, src_slot, chunk, ipc_stream_);
          (void)fn_stream_sync_(ipc_stream_);
          recv_seq_[static_cast<std::size_t>(r.src_nr)] = want_seq;
          c.done_seq.store(want_seq, std::memory_order_release);
          r.cur_dst += chunk;
          r.rem_bytes -= chunk;
          if (r.rem_bytes == 0) {
            --rem_r;
          }
          progressed = true;
        }
      }
      if (!progressed && (rem_s > 0 || rem_r > 0)) {
        pause_or_yield(idle_spins);
      } else {
        idle_spins = 0;
      }
    }
    const double dt = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    if (total_sb > 0) {
      send_bytes_ += total_sb;
      send_calls_ += ss.size();
      send_time_s_ += (total_rb > 0) ? (0.5 * dt) : dt;
    }
    if (total_rb > 0) {
      recv_bytes_ += total_rb;
      recv_calls_ += rs.size();
      recv_time_s_ += (total_sb > 0) ? (0.5 * dt) : dt;
    }
#endif
  }

  GpuIpcStats stats() const noexcept {
    return {send_bytes_,  recv_bytes_, send_calls_, recv_calls_, send_time_s_,
            recv_time_s_, slot_bytes_, node_size_,  enabled_};
  }

 private:
  ~NodeGpuIpcP2P() noexcept { finalize(); }

  struct alignas(64) PeerCtrl {
    std::atomic<std::uint64_t> ready_seq;
    std::atomic<std::uint64_t> done_seq;
    std::uint64_t pad[6];
  };

  using CUresult = int;
  using CUdevice = int;
  using CUdeviceptr = std::uint64_t;
  using CUcontext = void *;
  using CUstream = void *;
  using CUevent = void *;

  struct CuIpcMemHandle {
    char reserved[64];
  };
  static_assert(sizeof(CuIpcMemHandle) == 64, "CUipcMemHandle must be 64 bytes");

  static constexpr CUresult kCudaSuccess = 0;
  static constexpr unsigned int kCuStreamNonBlocking = 1u;
  static constexpr unsigned int kCuEventDisableTiming = 2u;
  static constexpr unsigned int kCuIpcMemLazyEnablePeerAccess = 1u;

  static constexpr std::size_t align_up(std::size_t n, std::size_t a) noexcept {
    return (n + a - 1u) & ~(a - 1u);
  }

  inline PeerCtrl &ctrl_at(int src_nr, int dst_nr) noexcept {
    return ctrls_[static_cast<std::size_t>(src_nr) * static_cast<std::size_t>(node_size_) +
                  static_cast<std::size_t>(dst_nr)];
  }

  inline std::size_t peer_slot_offset(int src_nr, int dst_nr, std::uint64_t seq) const noexcept {
    const std::size_t p_idx = static_cast<std::size_t>((src_nr < dst_nr) ? src_nr : (src_nr - 1));
    return (p_idx * kNumSlots + static_cast<std::size_t>(seq % kNumSlots)) * slot_bytes_;
  }

  inline CUdeviceptr peer_slot_dptr(int src_nr, int dst_nr, std::uint64_t seq) const noexcept {
    return peer_recv_bases_[static_cast<std::size_t>(dst_nr)] +
           peer_slot_offset(src_nr, dst_nr, seq);
  }

  inline CUdeviceptr my_slot_dptr(int src_nr, std::uint64_t seq) const noexcept {
    return my_recv_base_ + peer_slot_offset(src_nr, my_node_rank_, seq);
  }

  static inline void pause_or_yield(unsigned &spins) noexcept {
#if defined(__x86_64__) || defined(_M_X64)
    _mm_pause();
#endif
    ++spins;
#ifdef USE_MPI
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

#if defined(__linux__) && defined(USE_MPI) && defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
  bool load_cuda_driver_api() noexcept {
    void *h = dlopen("libcuda.so.1", RTLD_LAZY | RTLD_LOCAL);
    if (h == nullptr) {
      h = dlopen("libcuda.so", RTLD_LAZY | RTLD_LOCAL);
    }
    if (h == nullptr) {
      return false;
    }
    fn_ctx_get_current_ = reinterpret_cast<FnCtxGetCurrent>(dlsym(h, "cuCtxGetCurrent"));
    fn_ctx_set_current_ = reinterpret_cast<FnCtxSetCurrent>(dlsym(h, "cuCtxSetCurrent"));
    fn_primary_ctx_retain_ =
        reinterpret_cast<FnPrimaryCtxRetain>(dlsym(h, "cuDevicePrimaryCtxRetain"));
    fn_mem_get_info_ = reinterpret_cast<FnMemGetInfo>(dlsym(h, "cuMemGetInfo_v2"));
    fn_mem_alloc_ = reinterpret_cast<FnMemAlloc>(dlsym(h, "cuMemAlloc_v2"));
    fn_mem_free_ = reinterpret_cast<FnMemFree>(dlsym(h, "cuMemFree_v2"));
    fn_ipc_get_mem_handle_ = reinterpret_cast<FnIpcGetMemHandle>(dlsym(h, "cuIpcGetMemHandle"));
    fn_ipc_open_mem_handle_ =
        reinterpret_cast<FnIpcOpenMemHandle>(dlsym(h, "cuIpcOpenMemHandle_v2"));
    fn_ipc_close_mem_handle_ =
        reinterpret_cast<FnIpcCloseMemHandle>(dlsym(h, "cuIpcCloseMemHandle"));
    fn_stream_create_ = reinterpret_cast<FnStreamCreate>(dlsym(h, "cuStreamCreate"));
    fn_stream_destroy_ = reinterpret_cast<FnStreamDestroy>(dlsym(h, "cuStreamDestroy_v2"));
    fn_stream_sync_ = reinterpret_cast<FnStreamSync>(dlsym(h, "cuStreamSynchronize"));
    fn_memcpy_d2d_async_ = reinterpret_cast<FnMemcpyD2DAsync>(dlsym(h, "cuMemcpyDtoDAsync_v2"));
    fn_event_create_ = reinterpret_cast<FnEventCreate>(dlsym(h, "cuEventCreate"));
    fn_event_destroy_ = reinterpret_cast<FnEventDestroy>(dlsym(h, "cuEventDestroy_v2"));
    if (fn_event_destroy_ == nullptr) {
      fn_event_destroy_ = reinterpret_cast<FnEventDestroy>(dlsym(h, "cuEventDestroy"));
    }
    fn_event_record_ = reinterpret_cast<FnEventRecord>(dlsym(h, "cuEventRecord"));
    fn_event_sync_ = reinterpret_cast<FnEventSync>(dlsym(h, "cuEventSynchronize"));
    fn_event_query_ = reinterpret_cast<FnEventQuery>(dlsym(h, "cuEventQuery"));
    fn_stream_wait_event_ = reinterpret_cast<FnStreamWaitEvent>(dlsym(h, "cuStreamWaitEvent"));
    return fn_ctx_get_current_ != nullptr && fn_ctx_set_current_ != nullptr &&
           fn_primary_ctx_retain_ != nullptr && fn_mem_alloc_ != nullptr &&
           fn_mem_free_ != nullptr && fn_ipc_get_mem_handle_ != nullptr &&
           fn_ipc_open_mem_handle_ != nullptr && fn_ipc_close_mem_handle_ != nullptr &&
           fn_stream_create_ != nullptr && fn_stream_destroy_ != nullptr &&
           fn_stream_sync_ != nullptr && fn_memcpy_d2d_async_ != nullptr;
  }

  bool bind_context() noexcept {
    if (ctx_ == nullptr) {
      CUcontext cur = nullptr;
      if (fn_ctx_get_current_(&cur) == kCudaSuccess && cur != nullptr) {
        ctx_ = cur;
        return true;
      }
      const CUdevice dev = static_cast<CUdevice>(enzo::target::target_device());
      if (fn_primary_ctx_retain_(&cur, dev) != kCudaSuccess || cur == nullptr) {
        return false;
      }
      if (fn_ctx_set_current_(cur) != kCudaSuccess) {
        return false;
      }
      ctx_ = cur;
      return true;
    }
    CUcontext cur = nullptr;
    if (fn_ctx_get_current_(&cur) == kCudaSuccess && cur == ctx_) {
      return true;
    }
    return fn_ctx_set_current_(ctx_) == kCudaSuccess;
  }

  using FnCtxGetCurrent = CUresult (*)(CUcontext *);
  using FnCtxSetCurrent = CUresult (*)(CUcontext);
  using FnPrimaryCtxRetain = CUresult (*)(CUcontext *, CUdevice);
  using FnMemGetInfo = CUresult (*)(std::size_t *, std::size_t *);
  using FnMemAlloc = CUresult (*)(CUdeviceptr *, std::size_t);
  using FnMemFree = CUresult (*)(CUdeviceptr);
  using FnIpcGetMemHandle = CUresult (*)(CuIpcMemHandle *, CUdeviceptr);
  using FnIpcOpenMemHandle = CUresult (*)(CUdeviceptr *, CuIpcMemHandle, unsigned int);
  using FnIpcCloseMemHandle = CUresult (*)(CUdeviceptr);
  using FnStreamCreate = CUresult (*)(CUstream *, unsigned int);
  using FnStreamDestroy = CUresult (*)(CUstream);
  using FnStreamSync = CUresult (*)(CUstream);
  using FnMemcpyD2DAsync = CUresult (*)(CUdeviceptr, CUdeviceptr, std::size_t, CUstream);
  using FnEventCreate = CUresult (*)(CUevent *, unsigned int);
  using FnEventDestroy = CUresult (*)(CUevent);
  using FnEventRecord = CUresult (*)(CUevent, CUstream);
  using FnEventSync = CUresult (*)(CUevent);
  using FnEventQuery = CUresult (*)(CUevent);
  using FnStreamWaitEvent = CUresult (*)(CUstream, CUevent, unsigned int);

  FnCtxGetCurrent fn_ctx_get_current_ = nullptr;
  FnCtxSetCurrent fn_ctx_set_current_ = nullptr;
  FnPrimaryCtxRetain fn_primary_ctx_retain_ = nullptr;
  FnMemGetInfo fn_mem_get_info_ = nullptr;
  FnMemAlloc fn_mem_alloc_ = nullptr;
  FnMemFree fn_mem_free_ = nullptr;
  FnIpcGetMemHandle fn_ipc_get_mem_handle_ = nullptr;
  FnIpcOpenMemHandle fn_ipc_open_mem_handle_ = nullptr;
  FnIpcCloseMemHandle fn_ipc_close_mem_handle_ = nullptr;
  FnStreamCreate fn_stream_create_ = nullptr;
  FnStreamDestroy fn_stream_destroy_ = nullptr;
  FnStreamSync fn_stream_sync_ = nullptr;
  FnMemcpyD2DAsync fn_memcpy_d2d_async_ = nullptr;
  FnEventCreate fn_event_create_ = nullptr;
  FnEventDestroy fn_event_destroy_ = nullptr;
  FnEventRecord fn_event_record_ = nullptr;
  FnEventSync fn_event_sync_ = nullptr;
  FnEventQuery fn_event_query_ = nullptr;
  FnStreamWaitEvent fn_stream_wait_event_ = nullptr;
#endif

  int channel_id_ = 0;
  std::size_t max_slot_bytes_ = std::size_t(64) << 20;
  bool init_attempted_ = false;
  bool enabled_ = false;
  bool mpi_cuda_active_ = false;
  int world_size_ = 1;
  int node_size_ = 1;
  int my_node_rank_ = 0;
  std::size_t slot_bytes_ = 0;
  CUcontext ctx_ = nullptr;
  CUstream ipc_stream_ = nullptr;
  CUevent handoff_ev_ = nullptr;
  CUevent send_done_ev_ = nullptr;
  CUevent recv_done_ev_ = nullptr;
  int pending_dst_nrs_[kMaxNodeRanks] = {};
  std::uint64_t pending_next_seqs_[kMaxNodeRanks] = {};
  std::size_t pending_send_count_ = 0;
  std::uint64_t pending_send_bytes_ = 0;
  std::chrono::steady_clock::time_point pending_send_t0_{};
  int pending_recv_src_nrs_[kMaxNodeRanks] = {};
  std::uint64_t pending_recv_seqs_[kMaxNodeRanks] = {};
  std::size_t pending_recv_count_ = 0;
  std::uint64_t pending_recv_bytes_ = 0;
  std::chrono::steady_clock::time_point pending_recv_t0_{};
  bool pending_recv_event_recorded_ = false;
  CUdeviceptr my_recv_base_ = 0;
  std::vector<CUdeviceptr> peer_recv_bases_;
  std::vector<int> world_to_node_;
  void *mapped_ = nullptr;
  std::size_t mapped_bytes_ = 0;
  PeerCtrl *ctrls_ = nullptr;
  std::vector<std::uint64_t> send_seq_;
  std::vector<std::uint64_t> recv_seq_;
  std::uint64_t send_bytes_ = 0;
  std::uint64_t recv_bytes_ = 0;
  std::uint64_t send_calls_ = 0;
  std::uint64_t recv_calls_ = 0;
  double send_time_s_ = 0.0;
  double recv_time_s_ = 0.0;
};

// ---------------------------------------------------------------------------
// GpuPeerSpanExchange<T>: unified hybrid NVLink IPC + MPI fallback driver
//
// Usage:
//   GpuPeerSpanExchange<Real> xfer(GpuIpcChannelId::kDefault);
//   xfer.prepare(send_spans, recv_spans, recv_slab, mpi_real, tag, comm);
//   ... pack into send_slab.device_ptr() ...
//   xfer.send(send_slab, level, group);
//   ... overlap rank-local GPU work ...
//   xfer.finish_recv(send_slab, recv_slab, level, group);
//   ... unpack from recv_slab.device_ptr() ...
//   xfer.finish_send();
//
// Routing per peer span (100% symmetric between sender and receiver):
//   - Intra-node peer && nbytes <= slot_bytes() : single-shot NVLink IPC (overlapped!)
//   - Intra-node peer && nbytes >  slot_bytes() : deadlock-free bulk NVLink IPC streaming
//   - Inter-node peer or IPC disabled           : standard host-staged MPI fallback
// ---------------------------------------------------------------------------
template <typename T>
class GpuPeerSpanExchange {
 public:
  explicit GpuPeerSpanExchange(GpuIpcChannelId ch_id = GpuIpcChannelId::kDefault) noexcept
      : ch_id_(ch_id) {}

  ~GpuPeerSpanExchange() noexcept { cancel_pending(); }

  GpuPeerSpanExchange(const GpuPeerSpanExchange &) = delete;
  GpuPeerSpanExchange &operator=(const GpuPeerSpanExchange &) = delete;

#ifdef USE_MPI
  // Classifies all send/recv spans into single-shot IPC, bulk IPC, or MPI fallback,
  // and immediately pre-posts any MPI receives. Collective on first call per channel.
  template <typename SendSpanVec, typename RecvSpanVec, typename GetPeerFn, typename GetOffFn,
            typename GetCntFn>
  void prepare_custom(const SendSpanVec &send_spans, const RecvSpanVec &recv_spans,
                      GetPeerFn &&get_peer, GetOffFn &&get_off, GetCntFn &&get_cnt,
                      const SendRecvSlabPair<T> &recv_slab, MPI_Datatype mpi_type, int tag,
                      MPI_Comm comm, bool prefer_mpi_cuda = false) {
    reset_state();
    mpi_type_ = mpi_type;
    tag_ = tag;
    comm_ = comm;

    NodeGpuIpcP2P &ipc = NodeGpuIpcP2P::get(ch_id_);
    const bool ipc_on = ipc.ensure_initialized();
    const bool mpi_cuda_on = ipc.mpi_cuda_active() ||
                             (ipc_on && prefer_mpi_cuda && gpu_comm_mode() == GpuCommMode::kHybrid);
    const std::size_t eb = sizeof(T);
    if (mpi_cuda_on) {
      enzo::device_pool::sync_async_stream_if_dirty();
    }

    for (const auto &rs : recv_spans) {
      const std::size_t cnt = get_cnt(rs);
      if (cnt == 0) {
        continue;
      }
      const int peer = get_peer(rs);
      const std::size_t off = get_off(rs);
      const std::size_t nb = cnt * eb;
      if (mpi_cuda_on && ipc.is_intra_node_peer(peer)) {
        mpi_cuda_recvs_.push_back({peer, off, cnt});
        irecv_large(recv_slab.device_ptr() + off, cnt, mpi_type, peer, tag, comm,
                    mpi_cuda_recv_reqs_);
      } else if (ipc_on && !mpi_cuda_on && ipc.can_send_single_shot(peer, nb)) {
        ipc_single_recvs_.push_back({peer, off, cnt});
      } else if (ipc_on && !mpi_cuda_on && ipc.is_intra_node_peer(peer)) {
        ipc_bulk_recvs_.push_back({peer, off, cnt});
      } else {
        mpi_recvs_.push_back({peer, off, cnt});
        irecv_large(recv_slab.mpi_ptr() + off, cnt, mpi_type, peer, tag, comm, recv_reqs_);
      }
    }

    for (const auto &ss : send_spans) {
      const std::size_t cnt = get_cnt(ss);
      if (cnt == 0) {
        continue;
      }
      const int peer = get_peer(ss);
      const std::size_t off = get_off(ss);
      const std::size_t nb = cnt * eb;
      if (mpi_cuda_on && ipc.is_intra_node_peer(peer)) {
        mpi_cuda_sends_.push_back({peer, off, cnt});
      } else if (ipc_on && !mpi_cuda_on && ipc.can_send_single_shot(peer, nb)) {
        ipc_single_sends_.push_back({peer, off, cnt});
      } else if (ipc_on && !mpi_cuda_on && ipc.is_intra_node_peer(peer)) {
        ipc_bulk_sends_.push_back({peer, off, cnt});
      } else {
        mpi_sends_.push_back({peer, off, cnt});
      }
    }
  }

  // Overload for standard PeerSpan structs with `.peer`, `.offset`, `.count` fields.
  template <typename SpanT>
  void prepare(const std::vector<SpanT> &send_spans, const std::vector<SpanT> &recv_spans,
               const SendRecvSlabPair<T> &recv_slab, MPI_Datatype mpi_type, int tag, MPI_Comm comm,
               bool prefer_mpi_cuda = false) {
    prepare_custom(
        send_spans, recv_spans, [](const SpanT &s) { return s.peer; },
        [](const SpanT &s) { return s.offset; }, [](const SpanT &s) { return s.count; }, recv_slab,
        mpi_type, tag, comm, prefer_mpi_cuda);
  }

  // Dispatches single-shot NVLink IPC sends directly from device memory (zero D2H!)
  // and falls back to D2H + MPI_Isend ONLY when inter-node/fallback MPI spans exist.
  void send(const SendRecvSlabPair<T> &send_slab, int level, enzo::target::FieldGroupIndex group,
            bool defer_ipc_flush = false) {
    if (!mpi_cuda_sends_.empty()) {
      const auto t0 = std::chrono::steady_clock::now();
      enzo::device_pool::sync_async_stream_if_dirty();
      std::uint64_t sb = 0;
      const std::uint64_t sc = mpi_cuda_sends_.size();
      for (const auto &ss : mpi_cuda_sends_) {
        isend_large(send_slab.device_ptr() + ss.elem_offset, ss.elem_count, mpi_type_, ss.peer,
                    tag_, comm_, mpi_cuda_send_reqs_);
        sb += ss.elem_count * sizeof(T);
      }
      mpi_cuda_sends_.clear();
      const double dt =
          std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
      NodeGpuIpcP2P::get(ch_id_).record_external_send(sb, sc, dt);
    }
    if (!ipc_single_sends_.empty()) {
      NodeGpuIpcP2P::get(ch_id_).send_device_spans_single(ipc_single_sends_, send_slab.device_ptr(),
                                                          sizeof(T), defer_ipc_flush);
      ipc_single_sends_.clear();
    }
    if (!mpi_sends_.empty()) {
      send_slab.sync_d2h(level, group);
      for (const auto &ss : mpi_sends_) {
        isend_large(send_slab.mpi_ptr() + ss.elem_offset, ss.elem_count, mpi_type_, ss.peer, tag_,
                    comm_, send_reqs_);
      }
      mpi_sends_.clear();
    }
  }

  // Completes all inbound receives (single-shot NVLink IPC, bulk NVLink IPC streaming,
  // CUDA-aware MPI direct device receives, and any fallback MPI receives + H2D) so
  // `recv_slab.device_ptr()` is ready for GPU unpack.
  void finish_recv(const SendRecvSlabPair<T> &send_slab, const SendRecvSlabPair<T> &recv_slab,
                   int level, enzo::target::FieldGroupIndex group) {
    NodeGpuIpcP2P::get(ch_id_).flush_pending_sends();
    if (!mpi_cuda_recv_reqs_.empty()) {
      const auto t0 = std::chrono::steady_clock::now();
      MPI_Waitall(static_cast<int>(mpi_cuda_recv_reqs_.size()), mpi_cuda_recv_reqs_.data(),
                  MPI_STATUSES_IGNORE);
      mpi_cuda_recv_reqs_.clear();
      std::uint64_t rb = 0;
      const std::uint64_t rc = mpi_cuda_recvs_.size();
      for (const auto &rs : mpi_cuda_recvs_) {
        rb += rs.elem_count * sizeof(T);
      }
      mpi_cuda_recvs_.clear();
      const double dt =
          std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
      NodeGpuIpcP2P::get(ch_id_).record_external_recv(rb, rc, dt);
    }
    if (!ipc_single_recvs_.empty()) {
      NodeGpuIpcP2P::get(ch_id_).wait_and_copy_device_recvs_single(
          ipc_single_recvs_, recv_slab.device_ptr(), sizeof(T));
      ipc_single_recvs_.clear();
    }
    if (!ipc_bulk_sends_.empty() || !ipc_bulk_recvs_.empty()) {
      NodeGpuIpcP2P::get(ch_id_).exchange_device_spans_bulk(ipc_bulk_sends_, send_slab.device_ptr(),
                                                            ipc_bulk_recvs_, recv_slab.device_ptr(),
                                                            sizeof(T));
      ipc_bulk_sends_.clear();
      ipc_bulk_recvs_.clear();
    }
    if (!recv_reqs_.empty()) {
      MPI_Waitall(static_cast<int>(recv_reqs_.size()), recv_reqs_.data(), MPI_STATUSES_IGNORE);
      recv_reqs_.clear();
    }
    if (!mpi_recvs_.empty()) {
      recv_slab.sync_h2d(level, group);
      mpi_recvs_.clear();
    }
  }

  void finish_send() {
    NodeGpuIpcP2P::get(ch_id_).flush_pending_sends();
    if (!mpi_cuda_send_reqs_.empty()) {
      const auto t0 = std::chrono::steady_clock::now();
      MPI_Waitall(static_cast<int>(mpi_cuda_send_reqs_.size()), mpi_cuda_send_reqs_.data(),
                  MPI_STATUSES_IGNORE);
      mpi_cuda_send_reqs_.clear();
      const double dt =
          std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
      NodeGpuIpcP2P::get(ch_id_).record_external_send(0, 0, dt);
    }
    if (!send_reqs_.empty()) {
      MPI_Waitall(static_cast<int>(send_reqs_.size()), send_reqs_.data(), MPI_STATUSES_IGNORE);
      send_reqs_.clear();
    }
  }

  void cancel_pending() noexcept {
    NodeGpuIpcP2P::get(ch_id_).flush_pending_sends();
    auto cancel_vec = [](std::vector<MPI_Request> &v) noexcept {
      if (!v.empty()) {
        for (MPI_Request &r : v) {
          if (r != MPI_REQUEST_NULL) {
            MPI_Cancel(&r);
          }
        }
        MPI_Waitall(static_cast<int>(v.size()), v.data(), MPI_STATUSES_IGNORE);
        v.clear();
      }
    };
    cancel_vec(mpi_cuda_recv_reqs_);
    cancel_vec(mpi_cuda_send_reqs_);
    cancel_vec(recv_reqs_);
    cancel_vec(send_reqs_);
    reset_state();
  }

  bool has_mpi_sends() const noexcept {
    return !mpi_sends_.empty() || !send_reqs_.empty() || !mpi_cuda_sends_.empty() ||
           !mpi_cuda_send_reqs_.empty();
  }
  bool has_mpi_recvs() const noexcept {
    return !mpi_recvs_.empty() || !recv_reqs_.empty() || !mpi_cuda_recvs_.empty() ||
           !mpi_cuda_recv_reqs_.empty();
  }

 private:
  void reset_state() noexcept {
    ipc_single_sends_.clear();
    ipc_single_recvs_.clear();
    ipc_bulk_sends_.clear();
    ipc_bulk_recvs_.clear();
    mpi_cuda_sends_.clear();
    mpi_cuda_recvs_.clear();
    mpi_sends_.clear();
    mpi_recvs_.clear();
  }

  GpuIpcChannelId ch_id_ = GpuIpcChannelId::kDefault;
  MPI_Datatype mpi_type_ = MPI_BYTE;
  int tag_ = 0;
  MPI_Comm comm_ = MPI_COMM_WORLD;
  std::vector<GpuIpcPeerSpan> ipc_single_sends_;
  std::vector<GpuIpcPeerSpan> ipc_single_recvs_;
  std::vector<GpuIpcPeerSpan> ipc_bulk_sends_;
  std::vector<GpuIpcPeerSpan> ipc_bulk_recvs_;
  std::vector<GpuIpcPeerSpan> mpi_cuda_sends_;
  std::vector<GpuIpcPeerSpan> mpi_cuda_recvs_;
  std::vector<GpuIpcPeerSpan> mpi_sends_;
  std::vector<GpuIpcPeerSpan> mpi_recvs_;
  std::vector<MPI_Request> mpi_cuda_recv_reqs_;
  std::vector<MPI_Request> mpi_cuda_send_reqs_;
  std::vector<MPI_Request> recv_reqs_;
  std::vector<MPI_Request> send_reqs_;
#else
  void cancel_pending() noexcept {}

 private:
  GpuIpcChannelId ch_id_ = GpuIpcChannelId::kDefault;
#endif
};

}  // namespace enzo::mpi

#endif  // ENZO_MPI_GPU_IPC_P2P_H_
