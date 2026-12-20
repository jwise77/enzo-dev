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
#ifdef __GLIBC__
#include <malloc.h>
#endif
#ifndef __APPLE__
#include <sched.h>
#endif
#endif /* _OPENMP */

#include <stdio.h>
#include <string.h>
#include <unistd.h>

#include "ErrorExceptions.h"
#include "EnzoDevicePool.h"
#include "EnzoTarget.h"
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
#endif

int CommunicationInitialize(int *argc, char **argv[]) {
#ifdef USE_MPI

  /* Initialize MPI and get info. */

  int mpi_rank;
  int mpi_size;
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
  MPI_Comm_size(MPI_COMM_WORLD, &mpi_size);
  MPI_Comm_create_errhandler(CommunicationErrorHandlerFn, &CommunicationErrorHandler);
  MPI_Comm_set_errhandler(comm, CommunicationErrorHandler);

  MyProcessorNumber = mpi_rank;
  NumberOfProcessors = mpi_size;

  if (MyProcessorNumber == ROOT_PROCESSOR)
    enzo::print("MPI_Init: NumberOfProcessors = {}\n", NumberOfProcessors);

  int local_mpi_rank = 0;
  {
    MPI_Comm shared_comm = MPI_COMM_NULL;
    if (MPI_Comm_split_type(MPI_COMM_WORLD, MPI_COMM_TYPE_SHARED, mpi_rank, MPI_INFO_NULL,
                            &shared_comm) == MPI_SUCCESS &&
        shared_comm != MPI_COMM_NULL) {
      MPI_Comm_rank(shared_comm, &local_mpi_rank);
      MPI_Comm_free(&shared_comm);
    }
  }

#else /* USE_MPI */

  MyProcessorNumber = 0;
  NumberOfProcessors = 1;
  int local_mpi_rank = 0;

#endif /* USE_MPI */

  enzo::target::initialize_device_runtime(local_mpi_rank);
  const bool device_warmed =
      enzo::target::gpu_active() ? enzo::device_pool::warmup_device() : false;
  if (MyProcessorNumber == ROOT_PROCESSOR && enzo::target::offload_compiled()) {
    enzo::print(
        "OpenMP Target: mode={}, gpu_active={}, warmed={}, device={}, num_devices={}, usm={}\n",
        enzo::target::device_mode_name(), enzo::target::gpu_active() ? 1 : 0, device_warmed ? 1 : 0,
        enzo::target::target_device(), enzo::target::num_devices(),
        enzo::target::unified_memory_compiled() ? 1 : 0);
  }

#ifdef _OPENMP
#ifdef __GLIBC__
  // Bound glibc malloc arenas in hybrid OpenMP+MPI runs to prevent cross-thread
  // arena retention / RSS drift (override via MALLOC_ARENA_MAX or ENZO_MALLOC_ARENA_MAX;
  // set ENZO_MALLOC_ARENA_MAX=0 to opt out).
  if (omp_get_max_threads() > 1 && std::getenv("MALLOC_ARENA_MAX") == nullptr) {
    const char *env_am = std::getenv("ENZO_MALLOC_ARENA_MAX");
    int arena_max = 2;
    if (env_am != nullptr && env_am[0] != '\0') {
      char *end = nullptr;
      const long v = std::strtol(env_am, &end, 10);
      if (end != env_am && v >= 0) {
        arena_max = static_cast<int>(v);
      }
    }
    if (arena_max > 0) {
      (void)mallopt(M_ARENA_MAX, arena_max);
    }
  }
#endif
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

  CommunicationTime = 0;

  CommunicationDirection = COMMUNICATION_SEND_RECEIVE;

  return SUCCESS;
}

#ifdef USE_MPI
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

int CommunicationFinalize() {
  enzo::device_pool::shutdown();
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
