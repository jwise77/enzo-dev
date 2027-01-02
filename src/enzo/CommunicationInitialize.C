/***********************************************************************
/
/  COMMUNICATION ROUTINE: INITIALIZE
/
/  written by: Greg Bryan
/  date:       December, 1997
/  modified1:
/
/  PURPOSE:
/
************************************************************************/

#ifdef USE_MPI
#include "mpi.h"
#include <stdlib.h>
#endif /* USE_MPI */
#ifdef _OPENMP
#include <omp.h>
#if defined(__unix__) || defined(__APPLE__)
#include <dlfcn.h>
#endif
#ifdef __GLIBC__
#include <malloc.h>
#endif
#ifndef __APPLE__
#include <sched.h>
#endif
#endif /* _OPENMP */

#include <algorithm>
#include <cctype>
#include <stdio.h>
#include <string>
#include <string.h>
#include <thread>
#include <unistd.h>

#include "ErrorExceptions.h"
#include "EnzoDevicePool.h"
#include "EnzoTarget.h"
#include "lb/EnzoRebuildLoadBalance.h"
#include "mpi/EnzoMpi.h"
#include "mpi/EnzoMpiGpuIpcP2P.h"
#include "mpi/EnzoMpiNeighborhood.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "TopGridData.h"
#include "Hierarchy.h"
#include "LevelHierarchy.h"
#include "communication.h"

/* function prototypes */
void my_exit(int exit_status);

#ifdef USE_MPI
void CommunicationErrorHandlerFn(MPI_Comm *comm, int *err, ...);

#ifdef __linux__
// Guard Linux UCX runs against unbounded /dev/xpmem VMA attachment caching
// (`UCX_RCACHE_MAX_REGIONS=inf`), which leaks tens of thousands of remote
// `rw-s` VMAs across AMR regrids/MPI hops, causing progressive multi-cycle
// slowdowns and multi-minute MPI_Finalize stalls. Opt out via
// ENZO_ALLOW_UCX_XPMEM=1 or by explicitly naming `xpmem` in UCX_TLS.
static bool configure_ucx_xpmem_guard(std::string &applied_tls) noexcept {
  const char *allow = std::getenv("ENZO_ALLOW_UCX_XPMEM");
  if (allow != nullptr && allow[0] != '\0' && allow[0] != '0') {
    return false;
  }
  if (access("/dev/xpmem", F_OK) != 0) {
    return false;
  }
  const char *cur = std::getenv("UCX_TLS");
  if (cur == nullptr || cur[0] == '\0') {
    applied_tls = "^xpmem";
    setenv("UCX_TLS", applied_tls.c_str(), 1);
    return true;
  }
  const std::string tls_str(cur);
  if (tls_str[0] == '^') {
    if (tls_str.find("xpmem") == std::string::npos) {
      applied_tls = tls_str + ",xpmem";
      setenv("UCX_TLS", applied_tls.c_str(), 1);
      return true;
    }
    return false;
  }
  // Split comma-separated tokens; respect explicit `xpmem`, expand generic `sm`/`shm`
  // into `posix,cma` (avoiding XPMEM while keeping fast intra-node POSIX SHM + CMA).
  bool has_explicit_xpmem = false;
  bool replaced_sm = false;
  std::string rebuilt;
  std::size_t pos = 0;
  while (pos <= tls_str.size()) {
    const std::size_t comma = tls_str.find(',', pos);
    const std::string tok =
        (comma == std::string::npos) ? tls_str.substr(pos) : tls_str.substr(pos, comma - pos);
    if (tok == "xpmem") {
      has_explicit_xpmem = true;
      break;
    }
    if (!rebuilt.empty() && !tok.empty()) {
      rebuilt.push_back(',');
    }
    if (tok == "sm" || tok == "shm") {
      rebuilt += "posix,cma";
      replaced_sm = true;
    } else if (tok == "all") {
      applied_tls = "^xpmem";
      setenv("UCX_TLS", applied_tls.c_str(), 1);
      return true;
    } else {
      rebuilt += tok;
    }
    if (comma == std::string::npos) {
      break;
    }
    pos = comma + 1;
  }
  if (!has_explicit_xpmem && replaced_sm && !rebuilt.empty()) {
    applied_tls = rebuilt;
    setenv("UCX_TLS", applied_tls.c_str(), 1);
    return true;
  }
  return false;
}
#endif  // __linux__
#endif

/*
 * CommunicationInitialize
 *
 * Purpose: Initialize MPI, per-node topology, OpenMP target device runtime,
 * and host/GPU thread-pool safeguards at simulation startup, setting global
 * rank, processor-count, and core-count state.
 *
 * Algorithm Steps:
 *   Step 1: Initialize MPI (MPI_THREAD_FUNNELED under OpenMP), attach the MPI
 *           error handler, and discover intra-node rank topology.
 *   Step 2: Initialize the OpenMP target device runtime and warm up the
 *           persistent device memory pool when GPU offload is active.
 *   Step 3: Apply OpenMP thread-count, glibc malloc arena, and passive wait
 *           safeguards for hybrid MPI/OpenMP/GPU runs, and count host cores.
 *   Step 4: Emit UCX single-node advisory if applicable and reset global
 *           communication direction and non-blocking receive counters.
 *
 * MPI / OpenMP / GPU Residency: Must be called collectively once on startup
 * before any Enzo communication, grid allocation, or device-pool call.
 */
int CommunicationInitialize(int *argc, char **argv[]) {
#ifdef USE_MPI

#ifdef __linux__
  std::string guarded_ucx_tls;
  const bool ucx_xpmem_guarded = configure_ucx_xpmem_guard(guarded_ucx_tls);
#endif

  /* Initialize MPI and get info. */

  int mpi_rank;
  MPI_Comm comm = MPI_COMM_WORLD;

#ifdef _OPENMP
  int desired = MPI_THREAD_FUNNELED;
  int provided = 0;
  MPI_Init_thread(argc, argv, desired, &provided);
  MPI_Comm_rank(MPI_COMM_WORLD, &mpi_rank);
  if (desired != provided && mpi_rank == ROOT_PROCESSOR && omp_get_thread_num() == 0) {
    enzo::print(stderr, "desired = {}, provided = {}\n", desired, provided);
    enzo::print(stderr,
                "WARNING: Cannot get proper OpenMP/MPI setting MPI_THREAD_FUNNELED!\n"
                "--> Hybrid MPI/OpenMP mode may fail.\n"
                "--> Set environment variable MPICH_MAX_THREAD_SAFETY to funneled.\n");
  }
#else
  MPI_Init(argc, argv);
  MPI_Comm_rank(MPI_COMM_WORLD, &mpi_rank);
#endif
  /* Step 1: Initialize MPI and node topology; install error handler and
     epoch validation before reading rank/node counts. */
  MPI_Comm_create_errhandler(CommunicationErrorHandlerFn, &CommunicationErrorHandler);
  MPI_Comm_set_errhandler(comm, CommunicationErrorHandler);

  enzo::mpi::Topology::instance().initialize();
  enzo::mpi::init_epoch_validation(MPI_COMM_WORLD);
  MyProcessorNumber = enzo::mpi::Topology::instance().world_rank();
  NumberOfProcessors = enzo::mpi::Topology::instance().world_size();
  const int local_mpi_rank = enzo::mpi::Topology::instance().node_rank();

  if (MyProcessorNumber == ROOT_PROCESSOR) {
    enzo::print("MPI_Init: NumberOfProcessors = {} ({} node(s), {} rank(s)/node)\n",
                NumberOfProcessors, enzo::mpi::Topology::instance().num_nodes(),
                enzo::mpi::Topology::instance().node_size());
#ifdef __linux__
    if (ucx_xpmem_guarded) {
      enzo::print(
          "MPI_Init: Guarded UCX_TLS={} (excluding leaky /dev/xpmem VMA cache; "
          "set ENZO_ALLOW_UCX_XPMEM=1 to disable)\n",
          guarded_ucx_tls);
    }
#endif
  }

#else /* USE_MPI */

  enzo::mpi::Topology::instance().initialize();
  enzo::mpi::init_epoch_validation();
  MyProcessorNumber = 0;
  NumberOfProcessors = 1;
  const int local_mpi_rank = 0;

#endif /* USE_MPI */

  /* Broadcast rank-consistent LB=5 GPU environment knobs from ROOT_PROCESSOR once. */
  enzo::lb::InitGpuLbEnvKnobsCollective();

  /* Step 2: Initialize OpenMP target device runtime and warm up device pool. */
  enzo::target::initialize_device_runtime(local_mpi_rank);
  const bool device_warmed =
      enzo::target::gpu_active() ? enzo::device_pool::warmup_device() : false;
#ifdef USE_MPI
  if (enzo::target::gpu_active() && NumberOfProcessors > 1) {
    const auto &topo = enzo::mpi::Topology::instance();
    const int n_node = topo.node_size();
    if (n_node > 1 && topo.node_comm() != MPI_COMM_NULL) {
      constexpr int kPciLen = 32;
      char my_pci[kPciLen] = {};
      if (!enzo::device_pool::query_device_pci_bus_id(my_pci, kPciLen)) {
        std::snprintf(my_pci, kPciLen, "dev:%d", enzo::target::target_device());
      }
      std::vector<char> all_pci(static_cast<std::size_t>(n_node) * kPciLen, '\0');
      MPI_Allgather(my_pci, kPciLen, MPI_CHAR, all_pci.data(), kPciLen, MPI_CHAR, topo.node_comm());
      int sharing = 0;
      for (int r = 0; r < n_node; ++r) {
        if (std::strncmp(my_pci, all_pci.data() + static_cast<std::size_t>(r) * kPciLen, kPciLen) ==
            0) {
          ++sharing;
        }
      }
      enzo::target::set_ranks_sharing_device(sharing);
    }
    enzo::mpi::NodeGpuIpcP2P::init_all_channels_collective();
  }
#endif
  if (MyProcessorNumber == ROOT_PROCESSOR && enzo::target::offload_compiled()) {
    enzo::print(
        "OpenMP Target: mode={}, gpu_active={}, warmed={}, device={}, num_devices={}, usm={}\n",
        enzo::target::device_mode_name(), enzo::target::gpu_active() ? 1 : 0, device_warmed ? 1 : 0,
        enzo::target::target_device(), enzo::target::num_devices(),
        enzo::target::unified_memory_compiled() ? 1 : 0);
  }

#ifdef _OPENMP
  // Intra-node OpenMP oversubscription check and optional ENZO_OMP_GPU_THREADS=auto guidance.
  if (enzo::target::gpu_active() && std::getenv("OMP_NUM_THREADS") == nullptr) {
    const char *env_gt = std::getenv("ENZO_OMP_GPU_THREADS");
    if (env_gt != nullptr && std::strcmp(env_gt, "auto") == 0) {
      const unsigned hw = std::thread::hardware_concurrency();
      const int n_local = enzo::mpi::Topology::instance().node_size();
      const int budget = (hw > 0 && n_local > 0) ? static_cast<int>(hw) / n_local : 4;
      const int recommended = enzo::max(1, enzo::min(budget, 4));
      omp_set_num_threads(recommended);
      if (MyProcessorNumber == ROOT_PROCESSOR) {
        enzo::print("ENZO_OMP_GPU_THREADS=auto: setting OMP threads/rank to {}\n", recommended);
      }
    }
  }
  {
    const unsigned hw = std::thread::hardware_concurrency();
    const int n_local = enzo::mpi::Topology::instance().node_size();
    const int t_per_rank = omp_get_max_threads();
    if (MyProcessorNumber == ROOT_PROCESSOR && hw > 0 &&
        static_cast<unsigned>(n_local * t_per_rank) > hw) {
      enzo::print(stderr,
                  "WARNING: Intra-node OpenMP oversubscription detected ({} local ranks x {} "
                  "threads = {} > {} hardware threads). Consider reducing OMP_NUM_THREADS.\n",
                  n_local, t_per_rank, n_local * t_per_rank, hw);
    }
  }
#ifdef __GLIBC__
  // Bound glibc malloc arenas in hybrid OpenMP+MPI runs to prevent cross-thread
  // arena retention / RSS drift (override via MALLOC_ARENA_MAX or ENZO_MALLOC_ARENA_MAX;
  // set ENZO_MALLOC_ARENA_MAX=0 to opt out).
  if (omp_get_max_threads() > 1 && std::getenv("MALLOC_ARENA_MAX") == nullptr) {
    const char *env_am = std::getenv("ENZO_MALLOC_ARENA_MAX");
    int arena_max = std::clamp(omp_get_max_threads(), 2, 16);
    if (env_am != nullptr && env_am[0] != '\0') {
      char *end = nullptr;
      const long v = std::strtol(env_am, &end, 10);
      if (end != env_am && v >= 0) {
        arena_max = static_cast<int>(std::min<long>(v, static_cast<long>(INT_MAX)));
      }
    }
    if (arena_max > 0) {
      [[maybe_unused]] const int mallopt_rc = mallopt(M_ARENA_MAX, arena_max);
    }
  }
#endif
  if (enzo::target::gpu_active()) {
    const char *wp = std::getenv("OMP_WAIT_POLICY");
    const char *bt = std::getenv("KMP_BLOCKTIME");
    bool is_passive = false;
    if (wp != nullptr && std::strlen(wp) == 7) {
      is_passive = true;
      const char *kPassive = "PASSIVE";
      for (int i = 0; i < 7; ++i) {
        if (std::toupper(static_cast<unsigned char>(wp[i])) != kPassive[i]) {
          is_passive = false;
          break;
        }
      }
    }
#if defined(__unix__) || defined(__APPLE__)
    /* Automatically disable OpenMP spin-wait when GPU offload is active unless
       the user explicitly configured OMP_WAIT_POLICY or KMP_BLOCKTIME: spinning
       host threads starve CUDA driver callback threads (cuLaunchHostFunc). */
    if (!is_passive && (wp == nullptr || wp[0] == '\0') && (bt == nullptr || bt[0] == '\0')) {
      using SetBlocktimeFn = void (*)(int);
      auto set_bt = reinterpret_cast<SetBlocktimeFn>(dlsym(RTLD_DEFAULT, "kmp_set_blocktime"));
      if (set_bt != nullptr) {
        set_bt(0);
        is_passive = true;
      }
    }
#endif
    if (MyProcessorNumber == ROOT_PROCESSOR && omp_get_max_threads() > 4 && !is_passive) {
      enzo::print(stderr,
                  "ADVISORY: GPU offload active with OMP_NUM_THREADS={} and "
                  "OMP_WAIT_POLICY={} (not PASSIVE). Consider OMP_WAIT_POLICY=PASSIVE "
                  "and 2-4 OpenMP threads per GPU rank to reduce spin-wait and pool-lock "
                  "contention.\n",
                  omp_get_max_threads(), (wp != nullptr && wp[0] != '\0') ? wp : "<unset>");
    }
  }
  /* Step 3: Probe OpenMP core count per rank and optional CPU affinity. */
  int CoresPerProcessor = 1;
#pragma omp parallel default(shared)
  {
#pragma omp single
    {
      CoresPerProcessor = omp_get_num_threads();
      NumberOfCores = CoresPerProcessor * NumberOfProcessors;
      if (MyProcessorNumber == ROOT_PROCESSOR)
        enzo::print("MPI_Init: NumberOfCores = {}\n", NumberOfCores);
    }
#ifndef __APPLE__
    if (debug) {
      int tid = omp_get_thread_num();
      int cid = sched_getcpu();
#pragma omp critical
      enzo::print("Hello from rank: {}, thread: {}, affinity: (core = {})\n", MyProcessorNumber,
                  tid, cid);
    }
#endif
  }
#else
  NumberOfCores = NumberOfProcessors;
#endif

  /* Step 4: Check UCX intra-node transport advisory and reset comm state. */
  if (MyProcessorNumber == ROOT_PROCESSOR && NumberOfProcessors > 1) {
    const int n_local = enzo::mpi::Topology::instance().node_size();
    const bool is_ompi_or_ucx = (std::getenv("OMPI_COMM_WORLD_SIZE") != nullptr ||
                                 std::getenv("UCX_NET_DEVICES") != nullptr);
    if (is_ompi_or_ucx && NumberOfProcessors == n_local && n_local >= 32 &&
        std::getenv("UCX_TLS") == nullptr) {
      enzo::print(stderr,
                  "ADVISORY: Single-node run with {} MPI ranks and UCX_TLS unset. On "
                  "OpenMPI+UCX systems, setting UCX_TLS=self,sm (or self,sm,cma) avoids "
                  "NIC transport overhead.\n",
                  n_local);
    }
  }

  CommunicationTime = 0;

  CommunicationDirection = COMMUNICATION_SEND_RECEIVE;
  CommunicationReceiveIndex = 0;
  CommunicationReceiveCurrentDependsOn = COMMUNICATION_NO_DEPENDENCE;

  return SUCCESS;
}

#ifdef USE_MPI
/* MPI communicator error handler registered on MPI_COMM_WORLD; prints the
   MPI error class and message for non-MPI_ERR_OTHER codes and aborts via
   ENZO_FAIL. */
void CommunicationErrorHandlerFn(MPI_Comm *comm, int *err, ...) {
  char error_string[1024];
  int length, error_class;
  if (*err != MPI_ERR_OTHER) {
    MPI_Error_class(*err, &error_class);
    MPI_Error_string(error_class, error_string, &length);
    enzo::print(stderr, "P{}: {}\n", MyProcessorNumber, error_string);
    MPI_Error_string(*err, error_string, &length);
    enzo::print(stderr, "P{}: {}\n", MyProcessorNumber, error_string);
    ENZO_FAIL("MPI communication error.");
  }  // ENDIF MPI_ERROR
  return;
}
#endif /* USE_MPI */

/* Release device memory pool slabs, cached MPI neighborhood graph plans,
   node topology state, and MPI error handler before calling MPI_Finalize. */
int CommunicationFinalize() {
  enzo::device_pool::shutdown();
  enzo::mpi::invalidate_level_neighborhood_plans();
  enzo::mpi::Topology::instance().finalize();
#ifdef USE_MPI
  MPI_Errhandler_free(&CommunicationErrorHandler);
  MPI_Finalize();
#endif /* USE_MPI */

  return SUCCESS;
}

void CommunicationAbort(int status) {
#ifdef USE_MPI
  MPI_Abort(MPI_COMM_WORLD, status);
#else
  //  my_exit(status);
#endif

  return;
}
