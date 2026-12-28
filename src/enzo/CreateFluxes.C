//
// CreateFluxes
// David Collins, June 11 2009
// Generate the subgrid fluxes for the given level using a pooled contiguous
// LevelFluxArena to eliminate per-grid/per-subgrid heap churn across subcycles.
//

#ifdef USE_MPI
#include "mpi.h"
#endif /* USE_MPI */

#include <stdlib.h>
#include <stdio.h>
#include <unistd.h>
#include <math.h>
#include <mutex>
#include <unordered_map>
#include <vector>

#include "performance.h"
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "Hierarchy.h"
#include "TopGridData.h"
#include "LevelHierarchy.h"
#include "CommunicationUtilities.h"

namespace {

struct LevelFluxArena {
  std::vector<fluxes *> ptr_table;
  std::vector<fluxes> flux_objs;
  bool in_use = false;
};

struct FluxArenaPool {
  std::mutex mtx;
  std::vector<LevelFluxArena> arenas;
  std::unordered_map<fluxes ***, std::size_t> active;
};

FluxArenaPool &flux_arena_pool() {
  static FluxArenaPool pool;
  return pool;
}

// Acquire an idle LevelFluxArena slot from FluxArenaPool (growing ptr_table/flux_objs capacity
// if needed) and register key -> slot in pool.active. Thread-safe via pool.mtx; caller must
// later call ReleaseLevelFluxArena(key) before reusing key.
std::size_t acquire_flux_arena(fluxes ***key, std::size_t total_ptrs, std::size_t total_objs) {
  FluxArenaPool &pool = flux_arena_pool();
  std::lock_guard<std::mutex> lock(pool.mtx);
  std::size_t slot = pool.arenas.size();
  for (std::size_t i = 0; i < pool.arenas.size(); ++i) {
    if (!pool.arenas[i].in_use) {
      slot = i;
      break;
    }
  }
  if (slot == pool.arenas.size()) {
    pool.arenas.emplace_back();
  }
  LevelFluxArena &a = pool.arenas[slot];
  a.in_use = true;
  if (a.ptr_table.size() < total_ptrs) {
    a.ptr_table.resize(total_ptrs, NULL);
  }
  if (a.flux_objs.size() < total_objs) {
    a.flux_objs.resize(total_objs);
  }
  pool.active[key] = slot;
  return slot;
}

}  // namespace

// Release the LevelFluxArena bound to SubgridFluxesEstimate back to FluxArenaPool for reuse,
// retaining allocated vector capacity. Returns false if key is NULL or not currently active.
bool ReleaseLevelFluxArena(fluxes ***SubgridFluxesEstimate) {
  if (SubgridFluxesEstimate == NULL) {
    return false;
  }
  FluxArenaPool &pool = flux_arena_pool();
  std::lock_guard<std::mutex> lock(pool.mtx);
  auto it = pool.active.find(SubgridFluxesEstimate);
  if (it == pool.active.end()) {
    return false;
  }
  const std::size_t slot = it->second;
  pool.active.erase(it);
  if (slot < pool.arenas.size()) {
    pool.arenas[slot].in_use = false;
  }
  return true;
}

// Populate SubgridFluxesEstimate and NumberOfSubgrids for all Grids[0..NumberOfGrids-1] on a
// level using a pooled LevelFluxArena (released via ReleaseLevelFluxArena). Counts child
// subgrids plus one external-boundary flux slot per grid in OpenMP, then initializes and sizes
// fluxes descriptors only for grids owned by MyProcessorNumber.
int CreateFluxes(HierarchyEntry *Grids[], fluxes **SubgridFluxesEstimate[], int NumberOfGrids,
                 int NumberOfSubgrids[]) {
  LCAPERF_START("CreateFluxes");  // create subgrid list

  if (NumberOfGrids <= 0) {
    LCAPERF_STOP("CreateFluxes");
    return SUCCESS;
  }

  /* Count subgrids for each grid. */
#ifdef _OPENMP
#pragma omp parallel for if (NumberOfGrids >= 64) schedule(static)
#endif
  for (int grid1 = 0; grid1 < NumberOfGrids; grid1++) {
    HierarchyEntry *NextGrid = Grids[grid1]->NextGridNextLevel;
    int counter = 0;
    while (NextGrid != NULL) {
      NextGrid = NextGrid->NextGridThisLevel;
      counter++;
    }
    NumberOfSubgrids[grid1] = counter + 1;
  }

  /* Prefix sums for contiguous pointer table and local-only fluxes objects. */
  static thread_local std::vector<std::size_t> ptr_off;
  static thread_local std::vector<std::size_t> obj_off;
  ptr_off.resize(static_cast<std::size_t>(NumberOfGrids));
  obj_off.resize(static_cast<std::size_t>(NumberOfGrids));
  std::size_t total_ptrs = 0;
  std::size_t total_objs = 0;
  for (int grid1 = 0; grid1 < NumberOfGrids; grid1++) {
    ptr_off[static_cast<std::size_t>(grid1)] = total_ptrs;
    obj_off[static_cast<std::size_t>(grid1)] = total_objs;
    const std::size_t ns = static_cast<std::size_t>(NumberOfSubgrids[grid1]);
    total_ptrs += ns;
    // Only the owning MPI rank allocates and sizes subgrid and external-boundary fluxes.
    if (MyProcessorNumber == Grids[grid1]->GridData->ReturnProcessorNumber()) {
      total_objs += ns;
    }
  }

  // Acquire contiguous arena slices and bind per-grid flux pointer tables in parallel.
  const std::size_t arena_slot = acquire_flux_arena(SubgridFluxesEstimate, total_ptrs, total_objs);
  LevelFluxArena &arena = flux_arena_pool().arenas[arena_slot];
  fluxes **ptr_base = arena.ptr_table.data();
  fluxes *obj_base = arena.flux_objs.data();
  const std::size_t *const ptr_off_p = ptr_off.data();
  const std::size_t *const obj_off_p = obj_off.data();

#ifdef _OPENMP
#pragma omp parallel for if (NumberOfGrids >= 64) schedule(static)
#endif
  for (int grid1 = 0; grid1 < NumberOfGrids; grid1++) {
    const std::size_t po = ptr_off_p[static_cast<std::size_t>(grid1)];
    const int ns = NumberOfSubgrids[grid1];
    SubgridFluxesEstimate[grid1] = ptr_base + po;
    for (int subgrid = 0; subgrid < ns; subgrid++) {
      SubgridFluxesEstimate[grid1][subgrid] = NULL;
    }

    // Only the owning MPI rank allocates and sizes subgrid and external-boundary fluxes.
    if (MyProcessorNumber == Grids[grid1]->GridData->ReturnProcessorNumber()) {
      int RefinementFactors[MAX_DIMENSION];
      fluxes *dst_objs = obj_base + obj_off_p[static_cast<std::size_t>(grid1)];
      int counter = 0;
      HierarchyEntry *NextGrid = Grids[grid1]->NextGridNextLevel;
      while (NextGrid != NULL) {
        fluxes *f = &dst_objs[counter];
        *f = fluxes{};
        InitializeFluxes(f);
        Grids[grid1]->GridData->ComputeRefinementFactors(NextGrid->GridData, RefinementFactors);
        NextGrid->GridData->ReturnFluxDims(*f, RefinementFactors);
        SubgridFluxesEstimate[grid1][counter++] = f;
        NextGrid = NextGrid->NextGridThisLevel;
      }

      /* Last slot holds the external boundary fluxes of this grid. */
      fluxes *f = &dst_objs[counter];
      *f = fluxes{};
      InitializeFluxes(f);
      Grids[grid1]->GridData->ComputeRefinementFactors(Grids[grid1]->GridData, RefinementFactors);
      Grids[grid1]->GridData->ReturnFluxDims(*f, RefinementFactors);
      SubgridFluxesEstimate[grid1][counter] = f;
    }
  }

  LCAPERF_STOP("CreateFluxes");  // create subgrid list
  return SUCCESS;
}
