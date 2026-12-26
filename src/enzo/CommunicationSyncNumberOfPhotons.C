/***********************************************************************
/
/  COMMUNICATION ROUTINE: SYNCHRONIZE NUMBER OF PHOTONS OVER ALL PROCS
/
/  written by: John Wise
/  date:       September, 2009
/  modified:   December, 2026 (zero MPI when adaptive timestep already
/              zeroed counts; non-blocking MPI_Iallreduce overlap helper)
/
************************************************************************/

#ifdef USE_MPI
#include "mpi.h"
#endif /* USE_MPI */

#include <vector>

#include "ErrorExceptions.h"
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
#include "mpi/EnzoMpiCollectives.h"

namespace enzo::rt_sync {

struct AsyncPhotonCountSync {
  bool active = false;
  std::vector<int> local_counts;
  std::vector<int> global_counts;
  enzo::mpi::AsyncReduction<int> reduction;
};

}  // namespace enzo::rt_sync

void CommunicationZeroNumberOfPhotons(LevelHierarchyEntry *LevelArray[]) {
  for (int level = 0; level < MAX_DEPTH_OF_HIERARCHY; level++) {
    for (LevelHierarchyEntry *Temp = LevelArray[level]; Temp; Temp = Temp->NextGridThisLevel) {
      Temp->GridData->SetNumberOfPhotonPackages(0);
    }
  }
}

// Starts a non-blocking MPI_Iallreduce (MPI_SUM over MPI_COMM_WORLD) summing per-grid local
// photon counts across levels 0..MAX_DEPTH_OF_HIERARCHY-1 in list traversal order.
// Returns nullptr for single-rank runs or an empty hierarchy; otherwise returns an opaque
// heap-allocated AsyncPhotonCountSync handle owning the send/recv buffers and MPI request.
// Pair with CommunicationFinishSyncNumberOfPhotons before LevelArray topology changes so
// grid indices match; non-MPI builds copy local_counts directly into global_counts.
void *CommunicationBeginSyncNumberOfPhotons(LevelHierarchyEntry *LevelArray[]) {
  if (NumberOfProcessors == 1) {
    return nullptr;
  }
  auto *state = new enzo::rt_sync::AsyncPhotonCountSync();
  int NumberOfGrids = 0;
  for (int level = 0; level < MAX_DEPTH_OF_HIERARCHY; level++) {
    for (LevelHierarchyEntry *Temp = LevelArray[level]; Temp; Temp = Temp->NextGridThisLevel) {
      NumberOfGrids++;
    }
  }
  if (NumberOfGrids <= 0) {
    delete state;
    return nullptr;
  }
  state->local_counts.resize(static_cast<std::size_t>(NumberOfGrids), 0);
  state->global_counts.resize(static_cast<std::size_t>(NumberOfGrids), 0);
  int i = 0;
  for (int level = 0; level < MAX_DEPTH_OF_HIERARCHY; level++) {
    for (LevelHierarchyEntry *Temp = LevelArray[level]; Temp; Temp = Temp->NextGridThisLevel, i++) {
      state->local_counts[static_cast<std::size_t>(i)] = Temp->GridData->CountPhotonNumber();
    }
  }
#ifdef USE_MPI
  state->reduction.start_allreduce(state->local_counts.data(), state->global_counts.data(),
                                   NumberOfGrids, MPI_SUM, MPI_COMM_WORLD);
#else
  state->global_counts = state->local_counts;
#endif
  state->active = true;
  return state;
}

// Completes the reduction started by CommunicationBeginSyncNumberOfPhotons, stores each
// globally summed photon count onto its grid using the same LevelArray traversal order,
// and frees the opaque state object. Returns SUCCESS immediately when handle is nullptr.
int CommunicationFinishSyncNumberOfPhotons(void *handle, LevelHierarchyEntry *LevelArray[]) {
  if (handle == nullptr) {
    return SUCCESS;
  }
  auto *state = static_cast<enzo::rt_sync::AsyncPhotonCountSync *>(handle);
  state->reduction.wait();
  int i = 0;
  for (int level = 0; level < MAX_DEPTH_OF_HIERARCHY; level++) {
    for (LevelHierarchyEntry *Temp = LevelArray[level]; Temp; Temp = Temp->NextGridThisLevel, i++) {
      Temp->GridData->SetNumberOfPhotonPackages(state->global_counts[static_cast<std::size_t>(i)]);
    }
  }
  delete state;
  return SUCCESS;
}

// Synchronizes per-grid photon counts across ranks (blocking begin+finish wrapper).
// Short-circuits on single-rank runs, and zeroes counts locally without MPI when
// RadiativeTransferAdaptiveTimestep is set because adaptive stepping already reset rays.
int CommunicationSyncNumberOfPhotons(LevelHierarchyEntry *LevelArray[]) {
  if (NumberOfProcessors == 1) {
    return SUCCESS;
  }
  if (RadiativeTransferAdaptiveTimestep) {
    CommunicationZeroNumberOfPhotons(LevelArray);
    return SUCCESS;
  }
  void *handle = CommunicationBeginSyncNumberOfPhotons(LevelArray);
  return CommunicationFinishSyncNumberOfPhotons(handle, LevelArray);
}
