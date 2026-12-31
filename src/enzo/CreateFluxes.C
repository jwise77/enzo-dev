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
#include <atomic>
#include <cstdint>
#include <deque>
#include <mutex>
#include <unordered_map>
#include <vector>

#include "performance.h"
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "EnzoDevicePool.h"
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

constexpr std::size_t kMaxTrackedFluxArenas = 64u;

struct ArenaDevRange {
  std::atomic<std::uintptr_t> lo{0};
  std::atomic<std::uintptr_t> hi{0};
};

ArenaDevRange g_flux_arena_ranges[kMaxTrackedFluxArenas];
std::atomic<std::size_t> g_flux_arena_range_count{0};

struct LevelFluxArena {
  std::vector<fluxes *> ptr_table;
  std::vector<fluxes> flux_objs;
  void *dev_slab = nullptr;
  std::size_t dev_slab_cap = 0;
  int dev_slab_id = -1;
  bool in_use = false;
  // Intentionally no custom destructor freeing dev_slab to avoid racing with
  // libomptarget / CUDA runtime teardown at process exit.
};

struct FluxArenaPool {
  std::mutex mtx;
  std::deque<LevelFluxArena> arenas;
  std::unordered_map<fluxes ***, std::size_t> active;
  bool evictor_registered = false;
};

FluxArenaPool &flux_arena_pool() {
  static FluxArenaPool pool;
  return pool;
}

void evict_idle_flux_arena_slabs() noexcept {
  FluxArenaPool &pool = flux_arena_pool();
  std::unique_lock<std::mutex> lock(pool.mtx, std::try_to_lock);
  if (!lock.owns_lock()) {
    return;
  }
  for (std::size_t i = 0; i < pool.arenas.size(); ++i) {
    LevelFluxArena &a = pool.arenas[i];
    if (!a.in_use && a.dev_slab != nullptr) {
      if (i < kMaxTrackedFluxArenas) {
        g_flux_arena_ranges[i].hi.store(0u, std::memory_order_release);
        g_flux_arena_ranges[i].lo.store(0u, std::memory_order_release);
      }
      enzo::device_pool::free_device_slab(a.dev_slab, a.dev_slab_cap);
      a.dev_slab = nullptr;
      a.dev_slab_cap = 0;
      a.dev_slab_id = -1;
    }
  }
}

inline std::size_t align128_flux(std::size_t n) noexcept {
  return (n + std::size_t(127)) & ~std::size_t(127);
}

// Compute face sizes, offsets, and total slab bytes for one fluxes object without allocating.
inline void init_flux_slab_geometry(fluxes *f, int rank, int nbf) noexcept {
  if (rank <= 0 || nbf <= 0) {
    return;
  }
  std::size_t total_elems = 0;
  for (int dim = 0; dim < rank; ++dim) {
    for (int j = rank; j < MAX_DIMENSION; ++j) {
      f->LeftFluxStartGlobalIndex[dim][j] = 0;
      f->LeftFluxEndGlobalIndex[dim][j] = 0;
      f->RightFluxStartGlobalIndex[dim][j] = 0;
      f->RightFluxEndGlobalIndex[dim][j] = 0;
    }
    int fsz = 1;
    for (int j = 0; j < rank; ++j) {
      const int len = static_cast<int>(f->LeftFluxEndGlobalIndex[dim][j] -
                                       f->LeftFluxStartGlobalIndex[dim][j] + 1);
      fsz *= (len > 0) ? len : 0;
    }
    f->FluxFaceSize[dim] = fsz;
    f->FluxDimOffset[dim] = total_elems;
    total_elems += 2u * static_cast<std::size_t>(nbf) * static_cast<std::size_t>(fsz);
  }
  for (int dim = rank; dim < MAX_DIMENSION; ++dim) {
    f->FluxFaceSize[dim] = 0;
    f->FluxDimOffset[dim] = 0;
  }
  f->FluxRank = rank;
  f->FluxNumFields = nbf;
  f->FluxTotalElems = total_elems;
  f->FluxSlabBytes = total_elems * sizeof(Real);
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

// Ensure arena `slot` owns a contiguous GPU device slab of at least `need_bytes`,
// updating its lock-free address range for DeleteFluxes. Returns nullptr if slot exceeds
// tracking capacity or allocation is unavailable.
void *ensure_flux_arena_device_slab(std::size_t slot, std::size_t need_bytes) {
  if (slot >= kMaxTrackedFluxArenas || need_bytes == 0) {
    return nullptr;
  }
  const int cur_dev = enzo::target::target_device();
  FluxArenaPool &pool = flux_arena_pool();
  bool need_reg = false;
  {
    std::lock_guard<std::mutex> lock(pool.mtx);
    if (!pool.evictor_registered) {
      pool.evictor_registered = true;
      need_reg = true;
    }
  }
  if (need_reg) {
    enzo::device_pool::register_vram_cache_evictor(&evict_idle_flux_arena_slabs);
  }
  std::unique_lock<std::mutex> lock(pool.mtx);
  LevelFluxArena &a = pool.arenas[slot];
  if (a.dev_slab == nullptr || a.dev_slab_cap < need_bytes || a.dev_slab_id != cur_dev) {
    // Clear tracked range BEFORE returning old slab to device_pool so recycled pool
    // pointers never alias a stale arena range.
    g_flux_arena_ranges[slot].hi.store(0u, std::memory_order_release);
    g_flux_arena_ranges[slot].lo.store(0u, std::memory_order_release);
    void *old_slab = a.dev_slab;
    const std::size_t old_cap = a.dev_slab_cap;
    a.dev_slab = nullptr;
    a.dev_slab_cap = 0;
    a.dev_slab_id = -1;
    // Release pool.mtx before device_pool free/alloc so re-entrant VRAM cache eviction
    // (evict_idle_flux_arena_slabs) can reclaim other idle arenas without self-deadlock.
    lock.unlock();
    if (old_slab != nullptr) {
      enzo::device_pool::free_device_slab(old_slab, old_cap);
    }
    const std::size_t alloc_bytes = align128_flux(need_bytes + need_bytes / 4u);
    void *dptr = enzo::device_pool::alloc_device_slab(alloc_bytes);
    if (dptr == nullptr) {
      return nullptr;
    }
    lock.lock();
    LevelFluxArena &a_rebound = pool.arenas[slot];
    a_rebound.dev_slab = dptr;
    a_rebound.dev_slab_cap = alloc_bytes;
    a_rebound.dev_slab_id = cur_dev;
    const std::uintptr_t lo = reinterpret_cast<std::uintptr_t>(dptr);
    g_flux_arena_ranges[slot].lo.store(lo, std::memory_order_relaxed);
    g_flux_arena_ranges[slot].hi.store(lo + alloc_bytes, std::memory_order_release);
    std::size_t cur_cnt = g_flux_arena_range_count.load(std::memory_order_relaxed);
    if (slot + 1u > cur_cnt) {
      g_flux_arena_range_count.store(slot + 1u, std::memory_order_release);
    }
    return dptr;
  }
  return a.dev_slab;
}

}  // namespace

// Lock-free check whether `ptr` lies inside any LevelFluxArena contiguous GPU slab.
bool IsLevelFluxArenaDevicePtr(const void *ptr) noexcept {
  if (ptr == nullptr) {
    return false;
  }
  const std::size_t n = g_flux_arena_range_count.load(std::memory_order_acquire);
  if (n == 0u) {
    return false;
  }
  const std::uintptr_t addr = reinterpret_cast<std::uintptr_t>(ptr);
  for (std::size_t i = 0; i < n; ++i) {
    const std::uintptr_t hi = g_flux_arena_ranges[i].hi.load(std::memory_order_acquire);
    if (addr < hi) {
      const std::uintptr_t lo = g_flux_arena_ranges[i].lo.load(std::memory_order_relaxed);
      if (addr >= lo) {
        return true;
      }
    }
  }
  return false;
}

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
  const bool use_gpu_arena =
      (total_objs > 0 && enzo::target::gpu_active() && !enzo::target::unified_memory_compiled());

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
      grid *const g = Grids[grid1]->GridData;
      const int g_rank = use_gpu_arena ? g->GetGridRank() : 0;
      const int g_nbf = use_gpu_arena ? g->ReturnNumberOfBaryonFields() : 0;
      fluxes *dst_objs = obj_base + obj_off_p[static_cast<std::size_t>(grid1)];
      int counter = 0;
      HierarchyEntry *NextGrid = Grids[grid1]->NextGridNextLevel;
      while (NextGrid != NULL) {
        fluxes *f = &dst_objs[counter];
        *f = fluxes{};
        g->ComputeRefinementFactors(NextGrid->GridData, RefinementFactors);
        NextGrid->GridData->ReturnFluxDims(*f, RefinementFactors);
        if (use_gpu_arena) {
          init_flux_slab_geometry(f, g_rank, g_nbf);
        }
        SubgridFluxesEstimate[grid1][counter++] = f;
        NextGrid = NextGrid->NextGridThisLevel;
      }

      /* Last slot holds the external boundary fluxes of this grid. */
      fluxes *f = &dst_objs[counter];
      *f = fluxes{};
      g->ComputeRefinementFactors(g, RefinementFactors);
      g->ReturnFluxDims(*f, RefinementFactors);
      if (use_gpu_arena) {
        init_flux_slab_geometry(f, g_rank, g_nbf);
      }
      SubgridFluxesEstimate[grid1][counter] = f;
    }
  }

  // Back all local fluxes for this level from ONE persistent grow-only GPU device slab
  // with ONE zero_device_slab call (eliminates millions of per-subgrid alloc/memset/free ops).
  if (use_gpu_arena) {
    static thread_local std::vector<std::size_t> dev_off;
    dev_off.resize(total_objs);
    std::size_t total_dev_bytes = 0;
    for (std::size_t i = 0; i < total_objs; ++i) {
      const std::size_t b = obj_base[i].FluxSlabBytes;
      dev_off[i] = total_dev_bytes;
      if (b > 0) {
        total_dev_bytes += align128_flux(b);
      }
    }
    const std::size_t flux_arena_budget =
        enzo::device_pool::vram_cache_budget_bytes(0.05, std::size_t(1024) * 1024u * 1024u);
    char *dev_base = nullptr;
    if (total_dev_bytes > 0 && flux_arena_budget > 0u && total_dev_bytes <= flux_arena_budget) {
      dev_base = static_cast<char *>(ensure_flux_arena_device_slab(arena_slot, total_dev_bytes));
    }
    if (dev_base != nullptr) {
      enzo::device_pool::zero_device_slab(dev_base, total_dev_bytes);
      const std::size_t *const dev_off_p = dev_off.data();
#ifdef _OPENMP
#pragma omp parallel for if (total_objs >= 512) schedule(static)
#endif
      for (std::size_t i = 0; i < total_objs; ++i) {
        fluxes &f = obj_base[i];
        if (f.FluxSlabBytes > 0) {
          f.FluxDeviceSlab = reinterpret_cast<Real *>(dev_base + dev_off_p[i]);
          f.FluxDeviceValid = true;
          f.FluxHostValid = false;
        }
      }
    } else if (total_dev_bytes > 0) {
      for (std::size_t i = 0; i < total_objs; ++i) {
        fluxes &f = obj_base[i];
        f.FluxSlabBytes = 0;
        f.FluxTotalElems = 0;
        f.FluxNumFields = 0;
        f.FluxRank = 0;
        f.FluxFaceSize[0] = f.FluxFaceSize[1] = f.FluxFaceSize[2] = 0;
        f.FluxDimOffset[0] = f.FluxDimOffset[1] = f.FluxDimOffset[2] = 0;
      }
    }
  }

  LCAPERF_STOP("CreateFluxes");  // create subgrid list
  return SUCCESS;
}
