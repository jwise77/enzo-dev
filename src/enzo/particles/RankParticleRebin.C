/***********************************************************************
/
/  UNIFIED HIERARCHICAL SPATIAL PARTICLE RE-BINNER & MPI-3 NBX MIGRATOR
/
/  PURPOSE:
/    Implements HierarchyGridLocatorPOD, single-source CPU/GPU particle
/    classification + 30-bit 3D Morton key generation, single-hop MPI-3
/    SparseExchangeNBX cross-rank migration, deterministic 2-stage
/    counting + 10-bit radix Morton permutation on host or discrete GPU,
/    and batch slice migration for load-balanced grids.
/
************************************************************************/

#ifdef USE_MPI
#include <mpi.h>
#endif

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <map>
#include <mutex>
#include <optional>
#include <unordered_map>
#include <utility>
#include <vector>

#include "ErrorExceptions.h"
#include "EnzoBatchExec.h"
#include "EnzoDevicePool.h"
#include "EnzoDeviceStaging.h"
#include "EnzoOpenMP.h"
#include "EnzoScratchPool.h"
#include "EnzoTarget.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "mctp/MonteCarloTracerTypes.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "Hierarchy.h"
#include "LevelHierarchy.h"
#include "particles/EnzoMorton3D.h"
#include "TopGridData.h"
#include "mpi/EnzoMpi.h"
#include "mpi/EnzoMpiGpuIpcP2P.h"
#include "mpi/EnzoMpiSparseNBX.h"
#include "mctp/RankMCTracerStore.h"
#include "particles/RankActiveParticleTable.h"
#include "particles/RankParticleRebin.h"
#if defined(ENZO_GPU_GRAPHS)
#include "graph/GpuGraphBackend.h"
#include "graph/SbcGraphRuntime.h"
#endif
#include "particles/RankParticleRebinInternal.h"
#include "particles/RankParticleStore.h"
#include "particles/RankStarChemicalTable.h"
#include "particles/RankStarTable.h"

int Enzo_Dims_create(int nnodes, int ndims, int *dims);

namespace enzo::particles {

using rebin_detail::align256_offset;
using rebin_detail::clamp_int;
using rebin_detail::classify_single_particle_kernel;
using rebin_detail::DeviceLocatorHeaderPOD;
using rebin_detail::DeviceParticleChannels;
using rebin_detail::GpuIndexBuffers;
using rebin_detail::GpuRebinLaunchParams;
using rebin_detail::HostNonDmSyncTarget;
using rebin_detail::kInlineNonDmCap;
using rebin_detail::kMaxChainAxis;
using rebin_detail::kMortonSortMinGridParticles;
using rebin_detail::kStayedStripes;
using rebin_detail::lower_bound_starts;
using rebin_detail::NonDmSlotPOD;
using rebin_detail::point_in_grid_box;

namespace {

inline bool is_dev_valid_res(enzo::target::Residency r) noexcept {
  return r == enzo::target::Residency::kDeviceValid || r == enzo::target::Residency::kBothValid;
}

// Stable 3-pass 10-bit counting radix sort on 30-bit Morton keys for a single grid's slice.
// Preserves exact Stage-A arrival order among particles within the same Morton cell.
// When called outside an OpenMP parallel region on a large slice (>= 65536), uses deterministic
// multi-threaded chunked counting + prefix sums + scatter for bit-for-bit identical output.
void sort_grid_indices_by_morton(int *order, int count, const std::uint32_t *keys,
                                 int *scratch_order) noexcept {
  if (count < kMortonSortMinGridParticles) {
    return;
  }
  std::uint32_t or_diff = 0u;
  const std::uint32_t first_k = keys[order[0]];
#ifdef _OPENMP
  const int max_t = enzo_omp::max_threads();
  const bool use_par = (count >= 65536 && max_t > 1 && !omp_in_parallel());
  if (use_par) {
#pragma omp parallel for reduction(| : or_diff) schedule(static)
    for (int i = 1; i < count; ++i) {
      or_diff |= (keys[order[i]] ^ first_k);
    }
  } else {
    for (int i = 1; i < count; ++i) {
      or_diff |= (keys[order[i]] ^ first_k);
    }
  }
#else
  for (int i = 1; i < count; ++i) {
    or_diff |= (keys[order[i]] ^ first_k);
  }
#endif
  if (or_diff == 0u) {
    return;
  }

  int *src = order;
  int *dst = scratch_order;
#ifdef _OPENMP
  if (use_par) {
    /* Pack (30-bit Morton key, 32-bit order index) into sequential uint64_t pairs so
       radix passes 1 & 2 avoid random 64+ MiB DRAM gathers into keys[]. */
    enzo::ScratchScope pair_scratch;
    std::uint64_t *p_src = pair_scratch.alloc<std::uint64_t>(static_cast<std::size_t>(count));
    std::uint64_t *p_dst = pair_scratch.alloc<std::uint64_t>(static_cast<std::size_t>(count));
    std::vector<int> t_hist(static_cast<std::size_t>(max_t) * 1024u, 0);
    bool first_pass = true;
    // Run up to three 10-bit LSB radix passes, skipping groups identical across the slice.
    for (int shift = 0; shift < 30; shift += 10) {
      if (((or_diff >> shift) & 0x3FFu) == 0u) {
        continue;
      }
      int actual_nt = 1;
      if (first_pass) {
#pragma omp parallel num_threads(max_t)
        {
          const int tid = omp_get_thread_num();
          const int nt = omp_get_num_threads();
          if (tid == 0) {
            actual_nt = nt;
          }
          int *lh = t_hist.data() + static_cast<std::size_t>(tid) * 1024u;
          std::memset(lh, 0, 1024u * sizeof(int));
          const int beg = static_cast<int>((static_cast<std::int64_t>(count) * tid) / nt);
          const int end = static_cast<int>((static_cast<std::int64_t>(count) * (tid + 1)) / nt);
          for (int i = beg; i < end; ++i) {
            const int item = order[i];
            const std::uint32_t k = keys[item];
            p_src[i] = (static_cast<std::uint64_t>(k) << 32) | static_cast<std::uint32_t>(item);
            ++lh[(k >> shift) & 0x3FFu];
          }
        }
        first_pass = false;
      } else {
        // Passes 1 and 2 scan packed 64-bit pairs linearly to avoid random gathers into keys[].
#pragma omp parallel num_threads(max_t)
        {
          const int tid = omp_get_thread_num();
          const int nt = omp_get_num_threads();
          if (tid == 0) {
            actual_nt = nt;
          }
          int *lh = t_hist.data() + static_cast<std::size_t>(tid) * 1024u;
          std::memset(lh, 0, 1024u * sizeof(int));
          const int beg = static_cast<int>((static_cast<std::int64_t>(count) * tid) / nt);
          const int end = static_cast<int>((static_cast<std::int64_t>(count) * (tid + 1)) / nt);
          const int sh32 = 32 + shift;
          for (int i = beg; i < end; ++i) {
            ++lh[(p_src[i] >> sh32) & 0x3FFu];
          }
        }
      }
      // Exclusive prefix sum over (bucket, thread) preserves Stage-A order across ties.
      int sum = 0;
      for (int b = 0; b < 1024; ++b) {
        for (int t = 0; t < actual_nt; ++t) {
          int &c = t_hist[static_cast<std::size_t>(t) * 1024u + static_cast<std::size_t>(b)];
          const int prev = c;
          c = sum;
          sum += prev;
        }
      }
      // Scatter packed pairs into deterministic thread-partitioned output bucket ranges.
#pragma omp parallel num_threads(actual_nt)
      {
        const int tid = omp_get_thread_num();
        const int nt = omp_get_num_threads();
        int *lh = t_hist.data() + static_cast<std::size_t>(tid) * 1024u;
        const int beg = static_cast<int>((static_cast<std::int64_t>(count) * tid) / nt);
        const int end = static_cast<int>((static_cast<std::int64_t>(count) * (tid + 1)) / nt);
        const int sh32 = 32 + shift;
        for (int i = beg; i < end; ++i) {
          const std::uint64_t kv = p_src[i];
          const std::uint32_t bucket = static_cast<std::uint32_t>((kv >> sh32) & 0x3FFu);
          p_dst[lh[bucket]++] = kv;
        }
      }
      std::swap(p_src, p_dst);
    }
    // Unpack sorted 32-bit particle indices back into order[] after at least one active pass.
    if (!first_pass) {
#pragma omp parallel for schedule(static)
      for (int i = 0; i < count; ++i) {
        order[i] = static_cast<int>(static_cast<std::uint32_t>(p_src[i]));
      }
    }
    return;
  }
#endif
  // Serial fallback radix loop for small slices or calls nested inside OpenMP regions.
  int hist[1024];
  for (int shift = 0; shift < 30; shift += 10) {
    if (((or_diff >> shift) & 0x3FFu) == 0u) {
      continue;
    }
    std::memset(hist, 0, sizeof(hist));
    for (int i = 0; i < count; ++i) {
      const std::uint32_t bucket = (keys[src[i]] >> shift) & 0x3FFu;
      ++hist[bucket];
    }
    int sum = 0;
    for (int b = 0; b < 1024; ++b) {
      const int c = hist[b];
      hist[b] = sum;
      sum += c;
    }
    // Scatter into dst[] in forward order to maintain stability within equal Morton keys.
    for (int i = 0; i < count; ++i) {
      const int item = src[i];
      const std::uint32_t bucket = (keys[item] >> shift) & 0x3FFu;
      dst[hist[bucket]++] = item;
    }
    std::swap(src, dst);
  }
  if (src != order) {
    std::memcpy(order, src, static_cast<std::size_t>(count) * sizeof(int));
  }
}

// Build the [from][to] particle mass rescaling table for level transitions in [0, MAX_DEPTH).
// Finds one representative grid per level (LevelArray first, then RankParticleStore grids) to
// query ComputeRefinementFactorsFloat, defaulting to RefineBy^ndim across unpopulated levels.
// Chains adjacent single-level ratios in traversal order so multi-level jumps match sequential
// MoveAllParticles / TransferSubgridParticles arithmetic to the last bit. Host-only.
void build_level_mass_scale_table(
    LevelHierarchyEntry *LevelArray[], const std::vector<grid *> &store_grids,
    const std::vector<GridParticleGeomPOD> &store_geom, const int *level_first_grid,
    Real table[MAX_DEPTH_OF_HIERARCHY][MAX_DEPTH_OF_HIERARCHY]) noexcept {
  for (int a = 0; a < MAX_DEPTH_OF_HIERARCHY; ++a) {
    for (int b = 0; b < MAX_DEPTH_OF_HIERARCHY; ++b) {
      table[a][b] = Real(1.0);
    }
  }
  // Select one representative grid per level from LevelArray, falling back to store_grids.
  int ndim = MAX_DIMENSION;
  grid *rep[MAX_DEPTH_OF_HIERARCHY] = {nullptr};
  for (int l = 0; l < MAX_DEPTH_OF_HIERARCHY; ++l) {
    if (LevelArray[l] != nullptr && LevelArray[l]->GridData != nullptr) {
      rep[l] = LevelArray[l]->GridData;
      if (rep[l]->GetGridRank() > 0) {
        ndim = rep[l]->GetGridRank();
      }
    }
  }
  // Fall back to RankParticleStore grids for any level absent from LevelArray.
  if (level_first_grid != nullptr) {
    for (int l = 0; l < MAX_DEPTH_OF_HIERARCHY; ++l) {
      if (rep[l] != nullptr) {
        continue;
      }
      const int gbeg = level_first_grid[l];
      const int gend = level_first_grid[l + 1];
      for (int gi = gbeg; gi < gend && gi < static_cast<int>(store_grids.size()); ++gi) {
        grid *sg = store_grids[static_cast<std::size_t>(gi)];
        if (sg != nullptr) {
          rep[l] = sg;
          if (sg->GetGridRank() > 0) {
            ndim = sg->GetGridRank();
          }
          break;
        }
      }
    }
  } else {
    for (std::size_t gi = 0; gi < store_grids.size() && gi < store_geom.size(); ++gi) {
      grid *sg = store_grids[gi];
      const int sl = store_geom[gi].level;
      if (sg != nullptr && sl >= 0 && sl < MAX_DEPTH_OF_HIERARCHY && rep[sl] == nullptr) {
        rep[sl] = sg;
        if (sg->GetGridRank() > 0) {
          ndim = sg->GetGridRank();
        }
      }
    }
  }
  // Compute per-level down/up volume ratios (defaulting to RefineBy^ndim across gaps).
  const int rby = (RefineBy > 0) ? RefineBy : 2;
  Real default_step_down = Real(1.0);
  for (int d = 0; d < ndim; ++d) {
    default_step_down *= static_cast<Real>(rby);
  }

  // Fast path: check whether all populated adjacent level pairs match default_step_down
  // (true for all uniform-RefineBy simulations) and memcpy a cached table instead of
  // recomputing 2,500 chained products per RebuildHierarchy level.
  bool all_default = true;
  Real step_down[MAX_DEPTH_OF_HIERARCHY - 1];
  Real step_up[MAX_DEPTH_OF_HIERARCHY - 1];
  for (int l = 0; l < MAX_DEPTH_OF_HIERARCHY - 1; ++l) {
    if (rep[l] != nullptr && rep[l + 1] != nullptr) {
      Real ref[MAX_DIMENSION] = {Real(1), Real(1), Real(1)};
      rep[l]->ComputeRefinementFactorsFloat(rep[l + 1], ref);
      Real inc = Real(1.0);
      for (int d = 0; d < ndim; ++d) {
        inc *= ref[d];
      }
      step_down[l] = (inc > Real(0)) ? inc : default_step_down;
      if (step_down[l] != default_step_down) {
        all_default = false;
      }
    } else {
      step_down[l] = default_step_down;
    }
    step_up[l] = Real(1.0) / step_down[l];
  }

  if (all_default) {
    static thread_local Real cached_step = Real(0.0);
    static thread_local Real cached_tbl[MAX_DEPTH_OF_HIERARCHY][MAX_DEPTH_OF_HIERARCHY];
    if (cached_step != default_step_down) {
      const Real inv_step = Real(1.0) / default_step_down;
      for (int from = 0; from < MAX_DEPTH_OF_HIERARCHY; ++from) {
        cached_tbl[from][from] = Real(1.0);
        Real down_acc = Real(1.0);
        for (int to = from + 1; to < MAX_DEPTH_OF_HIERARCHY; ++to) {
          down_acc *= default_step_down;
          cached_tbl[from][to] = down_acc;
        }
        Real up_acc = Real(1.0);
        for (int to = from - 1; to >= 0; --to) {
          up_acc *= inv_step;
          cached_tbl[from][to] = up_acc;
        }
      }
      cached_step = default_step_down;
    }
    std::memcpy(table, cached_tbl, sizeof(cached_tbl));
    return;
  }

  // Chain single-level multipliers in exact traversal order so multi-level jumps
  // match sequential MoveAllParticles / TransferSubgridParticles to the last FP32/FP64 bit.
  for (int from = 0; from < MAX_DEPTH_OF_HIERARCHY; ++from) {
    Real down_acc = Real(1.0);
    for (int to = from + 1; to < MAX_DEPTH_OF_HIERARCHY; ++to) {
      down_acc *= step_down[to - 1];
      table[from][to] = down_acc;
    }
    Real up_acc = Real(1.0);
    for (int to = from - 1; to >= 0; --to) {
      up_acc *= step_up[to];
      table[from][to] = up_acc;
    }
  }
}

struct HostLocatorAux {
  DeviceLocatorHeaderPOD hdr{};
  std::vector<int> l0_starts;
  std::vector<int> l0_grid_map;
  std::vector<int> chain_offsets;
  std::vector<int> chain_grids;
  std::vector<int> child_bin_offsets;
  std::vector<int> child_bin_indices;
  std::vector<OldGridMapPOD> old_map;

  void clear() noexcept {
    hdr = DeviceLocatorHeaderPOD{};
    l0_starts.clear();
    l0_grid_map.clear();
    chain_offsets.clear();
    chain_grids.clear();
    child_bin_offsets.clear();
    child_bin_indices.clear();
    old_map.clear();
  }
};

// Generation-stamped flat open-addressed pointer->int table reused across build_locator calls
// to avoid per-level std::unordered_map node heap churn.
class FlatPtrToIntMap {
 public:
  void reset(std::size_t expected_entries) {
    std::size_t want = 512u;
    const std::size_t min_cap = expected_entries * 2u + 16u;
    while (want < min_cap) {
      want <<= 1u;
    }
    if (keys_.size() < want) {
      keys_.assign(want, nullptr);
      vals_.assign(want, -1);
      gen_.assign(want, 0u);
      cur_gen_ = 1u;
      mask_ = want - 1u;
      return;
    }
    if (++cur_gen_ == 0u) {
      std::fill(gen_.begin(), gen_.end(), 0u);
      cur_gen_ = 1u;
    }
  }

  void insert(const grid *k, int v) noexcept {
    std::size_t idx = hash_ptr(k) & mask_;
    while (gen_[idx] == cur_gen_) {
      if (keys_[idx] == k) {
        vals_[idx] = v;
        return;
      }
      idx = (idx + 1u) & mask_;
    }
    keys_[idx] = k;
    vals_[idx] = v;
    gen_[idx] = cur_gen_;
  }

  int find(const grid *k) const noexcept {
    if (k == nullptr || keys_.empty()) {
      return -1;
    }
    std::size_t idx = hash_ptr(k) & mask_;
    while (gen_[idx] == cur_gen_) {
      if (keys_[idx] == k) {
        return vals_[idx];
      }
      idx = (idx + 1u) & mask_;
    }
    return -1;
  }

 private:
  static std::size_t hash_ptr(const grid *p) noexcept {
    std::uint64_t x = static_cast<std::uint64_t>(reinterpret_cast<std::uintptr_t>(p));
    x ^= x >> 33u;
    x *= 0xff51afd7ed558ccdULL;
    x ^= x >> 33u;
    return static_cast<std::size_t>(x);
  }

  std::vector<const grid *> keys_;
  std::vector<int> vals_;
  std::vector<std::uint32_t> gen_;
  std::uint32_t cur_gen_ = 0u;
  std::size_t mask_ = 0u;
};

// Synchronize per-grid particle, star, and active-particle type counts across all MPI ranks.
// Refreshes ActiveParticleTypeCount[] on owning ranks even in serial builds so .hierarchy
// output stays consistent, then executes one MPI_Allreduce(MPI_SUM) under USE_MPI when
// NumberOfProcessors > 1 to overwrite counts on non-owning remote grid copies.
// If owner_procs is null, reads each grid's live ReturnProcessorNumber(). Host-only collective.
void sync_remote_grid_counts_impl(grid *const *grids, const int *owner_procs, int ng) {
  if (ng <= 0 || grids == nullptr) {
    return;
  }
  const int n_ap_types = (EnabledActiveParticlesCount > 0)
                             ? std::min(EnabledActiveParticlesCount, MAX_ACTIVE_PARTICLE_TYPES)
                             : 0;
  // Refresh ActiveParticleTypeCount[] on owning rank even on single-rank / non-MPI builds so
  // Grid_Group_WriteGrid (.hierarchy) always writes accurate per-type active particle counts.
  if (n_ap_types > 0) {
    for (int i = 0; i < ng; ++i) {
      grid *gp = grids[i];
      if (gp == nullptr) {
        continue;
      }
      const int owner = (owner_procs != nullptr) ? owner_procs[i] : gp->ReturnProcessorNumber();
      if (owner == MyProcessorNumber) {
        for (int t = 0; t < n_ap_types; ++t) {
          gp->SetActiveParticleTypeCounts(t, gp->ReturnNumberOfActiveParticlesOfThisType(t));
        }
        for (int t = n_ap_types; t < MAX_ACTIVE_PARTICLE_TYPES; ++t) {
          gp->SetActiveParticleTypeCounts(t, 0);
        }
      }
    }
  }
#ifdef USE_MPI
  // Pack owned grid counts (particles, stars, and optional active-particle type counts)
  // into a flat stride-aligned vector for a single global MPI_SUM reduction.
  if (NumberOfProcessors <= 1) {
    return;
  }
  const bool sync_aps = (n_ap_types > 0);
  const int stride = 2 + (sync_aps ? (1 + n_ap_types) : 0);
  const std::size_t total_ints = static_cast<std::size_t>(ng) * static_cast<std::size_t>(stride);

  std::vector<int> local_buf(total_ints, 0);
  std::vector<int> global_buf(total_ints, 0);
  for (int i = 0; i < ng; ++i) {
    grid *gp = grids[i];
    if (gp == nullptr) {
      continue;
    }
    const int owner = (owner_procs != nullptr) ? owner_procs[i] : gp->ReturnProcessorNumber();
    if (owner == MyProcessorNumber) {
      std::size_t base = static_cast<std::size_t>(i) * static_cast<std::size_t>(stride);
      local_buf[base++] = gp->ReturnNumberOfParticles();
      local_buf[base++] = gp->ReturnNumberOfStars();
      if (sync_aps) {
        local_buf[base++] = gp->ReturnNumberOfActiveParticles();
        for (int t = 0; t < n_ap_types; ++t) {
          local_buf[base++] = gp->ReturnNumberOfActiveParticlesOfThisType(t);
        }
      }
    }
  }
  // Sum global counts via MPI_Allreduce and overwrite non-owning remote grid metadata.
  MPI_Allreduce(local_buf.data(), global_buf.data(), static_cast<int>(total_ints), MPI_INT, MPI_SUM,
                MPI_COMM_WORLD);
  for (int i = 0; i < ng; ++i) {
    grid *gp = grids[i];
    if (gp == nullptr) {
      continue;
    }
    const int owner = (owner_procs != nullptr) ? owner_procs[i] : gp->ReturnProcessorNumber();
    if (owner != MyProcessorNumber) {
      std::size_t base = static_cast<std::size_t>(i) * static_cast<std::size_t>(stride);
      gp->SetNumberOfParticles(global_buf[base++]);
      gp->SetNumberOfStars(global_buf[base++]);
      if (sync_aps) {
        gp->SetNumberOfActiveParticles(global_buf[base++]);
        for (int t = 0; t < n_ap_types; ++t) {
          gp->SetActiveParticleTypeCounts(t, global_buf[base++]);
        }
        for (int t = n_ap_types; t < MAX_ACTIVE_PARTICLE_TYPES; ++t) {
          gp->SetActiveParticleTypeCounts(t, 0);
        }
      }
    }
  }
#endif
}

}  // namespace

struct AsyncRebinHistState {
  std::optional<enzo::device_pool::ScopedStagingBuffer> cls_stage;
  std::optional<enzo::staging::ScopedDeviceSlab> bhist_slab;
  std::optional<enzo::staging::StagingPack> hpack;
  enzo::staging::Slice<int> s_gcnts{};
  const int *d_saved_gprocs = nullptr;
  int b_eff = 0;
  int chunk_len = 32;
  int G = 0;
  bool active = false;
};

SubgridClassifyState::SubgridClassifyState() = default;

SubgridClassifyState::~SubgridClassifyState() {
  release_device_mass_scale();
}

void SubgridClassifyState::release_device_mass_scale() noexcept {
  if (async_hist != nullptr) {
    if (async_hist->active) {
#if defined(ENZO_GPU_GRAPHS)
      enzo::graph::sync_active_backend_if_dirty();
#endif
      async_hist->active = false;
    }
    async_hist->cls_stage.reset();
    async_hist->bhist_slab.reset();
    async_hist->hpack.reset();
    async_hist->d_saved_gprocs = nullptr;
  }
  if (d_dst_owned != nullptr) {
    enzo::device_pool::free_device_slab(d_dst_owned, d_dst_bytes);
    d_dst_owned = nullptr;
    d_dst_bytes = 0;
  }
  if (d_morton_owned != nullptr) {
    enzo::device_pool::free_device_slab(d_morton_owned, d_morton_bytes);
    d_morton_owned = nullptr;
    d_morton_bytes = 0;
  }
  if (d_mass_scale_owned != nullptr) {
    enzo::device_pool::free_device_slab(d_mass_scale_owned, d_mass_scale_bytes);
    d_mass_scale_owned = nullptr;
    d_mass_scale_bytes = 0;
  }
}

// Query whether per-grid 30-bit Morton sorting is enabled for rebinning.
// ENZO_PARTICLE_MORTON_SORT overrides the runtime ParticleMortonSort parameter; returns false
// under BITWISE_IDENTICALITY builds unless overridden by the environment variable.
bool particle_morton_sort_enabled() noexcept {
  if (const char *env = std::getenv("ENZO_PARTICLE_MORTON_SORT")) {
    if (env[0] != '\0') {
      return std::atoi(env) != 0;
    }
  }
#ifdef BITWISE_IDENTICALITY
  return false;
#else
  return ParticleMortonSort != 0;
#endif
}

// Friend bridge providing direct zero-copy suffix access to RankParticleStore internals.
class RankParticleRebinAccess {
 public:
  static void prepare_store_for_rebin(RankParticleStore &store, LevelHierarchyEntry *LevelArray[],
                                      const TopGridData *meta_data, int min_level) {
    store.sync_standalone_grids_if_any(LevelArray, meta_data, min_level);
    store.flush_pending_device_mirrors();
    store.flush_mutations(min_level, LevelArray);
  }

  static int level_offset(const RankParticleStore &store, int lvl) noexcept {
    return store.level_offsets_[lvl];
  }

  static int level_first_grid(const RankParticleStore &store, int lvl) noexcept {
    return store.level_first_grid_[lvl];
  }

  static const std::vector<grid *> &local_grids(const RankParticleStore &store) noexcept {
    return store.local_grids_;
  }

  static const std::vector<GridParticleGeomPOD> &grid_geom(
      const RankParticleStore &store) noexcept {
    return store.grid_geom_;
  }

  static const std::vector<int> &grid_offsets(const RankParticleStore &store) noexcept {
    return store.grid_offsets_;
  }

  // Decide whether suffix classification should execute on discrete GPU (non-UM builds).
  // Returns true only when gpu_active(), non-unified memory, suffix is non-empty, and at least
  // one suffix level is device-valid; captures host-only special_id_to_slot_ edits before
  // uploading suffix channels, d_local_grid_idx_, and d_level_ to device. Host-only.
  static bool should_classify_on_device(RankParticleStore &store, int min_level) {
    if (!enzo::target::gpu_active() || enzo::target::unified_memory_compiled()) {
      return false;
    }
    const int n_suf = store.num_particles_ - store.level_offsets_[min_level];
    if (n_suf <= 0) {
      return false;
    }
    bool any_dev = false;
    bool any_host_only = false;
    {
      std::lock_guard<std::mutex> lk(store.residency_mtx_);
      for (int l = min_level; l < MAX_DEPTH_OF_HIERARCHY; ++l) {
        if (store.level_offsets_[l + 1] > store.level_offsets_[l]) {
          if (is_dev_valid_res(store.level_residency_[l])) {
            any_dev = true;
          } else if (store.level_residency_[l] == enzo::target::Residency::kHostValid) {
            any_host_only = true;
          }
        }
      }
      if (!any_dev) {
        return false;
      }
      // Before uploading any host-dirty levels >= min_level to device, refresh special_id_to_slot_
      // on host so any direct host ParticleType/ParticleNumber edits are captured.
      if (any_host_only) {
        for (int l = min_level; l < MAX_DEPTH_OF_HIERARCHY; ++l) {
          const int b = store.level_offsets_[l];
          const int e = store.level_offsets_[l + 1];
          if (e > b && store.level_residency_[l] == enzo::target::Residency::kHostValid) {
            for (int p = b; p < e; ++p) {
              const PINT pid = store.h_id_[p];
              const int pt = store.h_type_[p];
              if (pid >= 0 && pid != INT_UNDEFINED && is_special_indexed_particle_type(pt)) {
                store.special_id_to_slot_.upsert(pid, p);
              }
            }
          }
        }
      }
    }
    store.require_on_device(min_level, enzo::target::AccessMode::kReadWrite);
    return true;
  }

  // Build host locator tables (SubgridClassifyState + HostLocatorAux) for suffix rebinning.
  //
  // Spatial Structures & Precedence:
  //   - Flattens active grids on [min_level, max_target_level] into LocatorGridPOD entries in
  //     code coordinates with parent indices and exact chained level-jump mass ratios.
  //   - Parent child-box CSR lists use integer parent cell indices matching
  //     ZeroSolutionUnderSubgrid; parents with > 32 children add a <= 32^3 coarse bin table
  //     (8 cells/bin) populated in descending child order to preserve last-writer precedence.
  //   - Uses an O(1) rectilinear L0 GridMap at min_level == 0 only after verifying an exact
  //     tile bijection and edge alignment, paired with a CSR chaining mesh fallback for
  //     irregular or min_level > 0 layouts.
  //
  // Algorithm Steps:
  //   Step 1: Compute mass-scale table and flatten active grids with parent links.
  //   Step 2: Build parent CSR integer child AABBs and optional > 32-child spatial bins.
  //   Step 3: Populate DeviceLocatorHeaderPOD domain bounds and periodic flags.
  //   Step 4: Attempt L0 rectilinear GridMap construction and verify exact edge bijection.
  //   Step 5: Build base-level CSR spatial chaining mesh over min_level grids.
  //   Step 6: Map old RankParticleStore local_grids_ to exact and min_level locator indices.
  //
  // Residency & Invariants:
  //   - Runs entirely on host; outputs POD vectors ready for single-slab GPU staging.
  static void build_locator(const RankParticleStore &store, LevelHierarchyEntry *LevelArray[],
                            const TopGridData *meta_data, int min_level, int max_target_level,
                            bool do_morton_sort, SubgridClassifyState &state, HostLocatorAux &aux) {
    const int ndim = store.rank_ndim_;
    state.min_level = min_level;
    state.max_level = max_target_level;
    state.suffix_begin = store.level_offsets_[min_level];
    state.suffix_count = store.num_particles_ - state.suffix_begin;
    state.do_morton_sort = do_morton_sort;

    // Step 1: Precompute exact level-jump mass ratios and flatten active grids into pods.
    build_level_mass_scale_table(LevelArray, store.local_grids_, store.grid_geom_,
                                 store.level_first_grid_, state.level_mass_scale);

    state.grids.clear();
    state.grid_ptrs.clear();
    state.grid_entries.clear();
    state.child_boxes.clear();
    for (int l = 0; l <= MAX_DEPTH_OF_HIERARCHY; ++l) {
      state.level_grid_begin[l] = 0;
    }

    std::size_t expected_grids = 0u;
    for (int l = min_level; l <= max_target_level && l < MAX_DEPTH_OF_HIERARCHY; ++l) {
      for (LevelHierarchyEntry *le = LevelArray[l]; le != nullptr; le = le->NextGridThisLevel) {
        ++expected_grids;
      }
    }
    static thread_local FlatPtrToIntMap ptr_to_loc;
    ptr_to_loc.reset(expected_grids);

    for (int l = 0; l < MAX_DEPTH_OF_HIERARCHY; ++l) {
      state.level_grid_begin[l] = static_cast<int>(state.grids.size());
      if (l < min_level || l > max_target_level) {
        continue;
      }
      int gid_seq = 0;
      for (LevelHierarchyEntry *le = LevelArray[l]; le != nullptr;
           le = le->NextGridThisLevel, ++gid_seq) {
        grid *g = le->GridData;
        if (g == nullptr) {
          continue;
        }
        const int loc_idx = static_cast<int>(state.grids.size());
        ptr_to_loc.insert(g, loc_idx);
        state.grid_ptrs.push_back(g);
        state.grid_entries.push_back(le->GridHierarchyEntry);

        // Populate grid bounding boxes, inverse cell widths (code units), and active dims.
        LocatorGridPOD pod{};
        for (int d = 0; d < 3; ++d) {
          if (d < ndim) {
            pod.left_edge[d] = g->GetGridLeftEdge(d);
            pod.right_edge[d] = g->GetGridRightEdge(d);
            const Coord cw = g->GetCellWidthSafe(d);
            pod.inv_cw[d] = (cw > Coord(0)) ? (Coord(1) / cw) : Coord(0);
            pod.inv_dx_real[d] = static_cast<Real>(pod.inv_cw[d]);
            pod.start_index[d] = g->GetGridStartIndex(d);
            pod.end_index[d] = g->GetGridEndIndex(d);
            pod.active_dims[d] = pod.end_index[d] - pod.start_index[d] + 1;
            pod.cell_left0[d] = pod.left_edge[d] - cw * static_cast<Coord>(pod.start_index[d]);
          } else {
            pod.left_edge[d] = Coord(0);
            pod.right_edge[d] = Coord(1);
            pod.cell_left0[d] = Coord(0);
            pod.inv_cw[d] = Coord(0);
            pod.inv_dx_real[d] = Real(0);
            pod.start_index[d] = 0;
            pod.end_index[d] = 0;
            pod.active_dims[d] = 1;
          }
        }
        // Initialize child-bin defaults and resolve parent_loc_idx within [min_level, l).
        pod.child_bin_dims[0] = 1;
        pod.child_bin_dims[1] = 1;
        pod.child_bin_dims[2] = 1;
        pod.child_bin_off = -1;
        pod.level = l;
        pod.global_grid_id = (g->GetGridID() >= 0) ? g->GetGridID() : gid_seq;
        pod.proc = g->ReturnProcessorNumber();
        pod.child_begin = 0;
        pod.child_end = 0;
        pod.parent_loc_idx = -1;
        if (l > min_level && le->GridHierarchyEntry != nullptr &&
            le->GridHierarchyEntry->ParentGrid != nullptr) {
          const int pit = ptr_to_loc.find(le->GridHierarchyEntry->ParentGrid->GridData);
          if (pit >= 0) {
            pod.parent_loc_idx = pit;
          }
        }
        state.grids.push_back(pod);
      }
    }
    state.level_grid_begin[MAX_DEPTH_OF_HIERARCHY] = static_cast<int>(state.grids.size());
    state.num_subgrids =
        (min_level + 1 <= max_target_level)
            ? (state.level_grid_begin[min_level + 2] - state.level_grid_begin[min_level + 1])
            : 0;
    // Detect rank-symmetric single-owner subtrees (e.g. consolidated GPU levels L7-L12):
    // every pre-rebuild grid across [min_level .. Lmax] and every locator grid resides on one rank.
    state.single_owner_proc = -1;
    if (NumberOfProcessors > 1 && !state.grids.empty() && state.grids.size() <= 512u) {
      const int cand = state.grids[0].proc;
      if (cand >= 0 && cand < NumberOfProcessors) {
        bool all_same = true;
        for (const LocatorGridPOD &lg : state.grids) {
          if (lg.proc != cand) {
            all_same = false;
            break;
          }
        }
        for (int l = min_level; all_same && l < MAX_DEPTH_OF_HIERARCHY; ++l) {
          for (LevelHierarchyEntry *le = LevelArray[l]; le != nullptr;
               le = le->NextGridThisLevel) {
            if (le->GridData == nullptr || le->GridData->ReturnProcessorNumber() != cand) {
              all_same = false;
              break;
            }
          }
        }
        if (all_same) {
          state.single_owner_proc = cand;
        }
      }
    }

    // Build CSR integer parent-cell child AABB lists matching ZeroSolutionUnderSubgrid.
    for (int l = min_level; l < max_target_level; ++l) {
      const int pbeg = state.level_grid_begin[l];
      const int pend = state.level_grid_begin[l + 1];
      for (int pi = pbeg; pi < pend; ++pi) {
        LocatorGridPOD &par = state.grids[static_cast<std::size_t>(pi)];
        par.child_begin = static_cast<int>(state.child_boxes.size());
        HierarchyEntry *he = state.grid_entries[static_cast<std::size_t>(pi)];
        if (he != nullptr && he->NextGridNextLevel != nullptr) {
          for (HierarchyEntry *ch_he = he->NextGridNextLevel; ch_he != nullptr;
               ch_he = ch_he->NextGridThisLevel) {
            const int cit = ptr_to_loc.find(ch_he->GridData);
            if (cit < 0) {
              continue;
            }
            // Convert child edge overlap to inclusive parent cell indices.
            const LocatorGridPOD &ch = state.grids[static_cast<std::size_t>(cit)];
            bool overlaps = true;
            LocatorChildBoxPOD cb{};
            cb.child_loc_idx = cit;
            for (int d = 0; d < 3; ++d) {
              if (d < ndim) {
                if (ch.right_edge[d] <= par.left_edge[d] || ch.left_edge[d] >= par.right_edge[d]) {
                  overlaps = false;
                  break;
                }
                const int s_raw = enzo::nint((ch.left_edge[d] - par.left_edge[d]) * par.inv_cw[d]) +
                                  par.start_index[d];
                const int e_raw =
                    enzo::nint((ch.right_edge[d] - par.left_edge[d]) * par.inv_cw[d]) +
                    par.start_index[d] - 1;
                cb.si[d] = std::max(s_raw, par.start_index[d]);
                cb.ei[d] = std::min(e_raw, par.end_index[d]);
                if (cb.si[d] > cb.ei[d]) {
                  overlaps = false;
                  break;
                }
              } else {
                cb.si[d] = 0;
                cb.ei[d] = 0;
              }
            }
            if (overlaps) {
              state.child_boxes.push_back(cb);
            }
          }
        }
        par.child_end = static_cast<int>(state.child_boxes.size());
        // Bin parents with >32 children into an <=32^3 coarse grid (8 cells/bin).
        const int n_ch = par.child_end - par.child_begin;
        if (n_ch > 32) {
          for (int d = 0; d < 3; ++d) {
            if (d < ndim) {
              par.child_bin_dims[d] = clamp_int((par.active_dims[d] + 7) / 8, 1, 32);
            } else {
              par.child_bin_dims[d] = 1;
            }
          }
          const int nb = par.child_bin_dims[0] * par.child_bin_dims[1] * par.child_bin_dims[2];
          if (nb > 1) {
            par.child_bin_off = static_cast<int>(aux.child_bin_offsets.size());
            const int base_idx = static_cast<int>(aux.child_bin_indices.size());
            std::vector<int> counts(static_cast<std::size_t>(nb), 0);
            for (int bi = par.child_end - 1; bi >= par.child_begin; --bi) {
              const LocatorChildBoxPOD &cb = state.child_boxes[static_cast<std::size_t>(bi)];
              int blo[3] = {0, 0, 0};
              int bhi[3] = {0, 0, 0};
              for (int d = 0; d < 3 && d < ndim; ++d) {
                const int ad = (par.active_dims[d] > 0) ? par.active_dims[d] : 1;
                const int clo = clamp_int(cb.si[d] - par.start_index[d], 0, ad - 1);
                const int chi = clamp_int(cb.ei[d] - par.start_index[d], clo, ad - 1);
                blo[d] =
                    clamp_int((clo * par.child_bin_dims[d]) / ad, 0, par.child_bin_dims[d] - 1);
                bhi[d] = clamp_int((chi * par.child_bin_dims[d]) / ad, blo[d],
                                   par.child_bin_dims[d] - 1);
              }
              for (int bz = blo[2]; bz <= bhi[2]; ++bz) {
                for (int by = blo[1]; by <= bhi[1]; ++by) {
                  for (int bx = blo[0]; bx <= bhi[0]; ++bx) {
                    const int b = bx + par.child_bin_dims[0] * (by + par.child_bin_dims[1] * bz);
                    ++counts[static_cast<std::size_t>(b)];
                  }
                }
              }
            }
            // Prefix-sum per-bin child counts into CSR offsets and rewind write cursors.
            aux.child_bin_offsets.resize(static_cast<std::size_t>(par.child_bin_off + nb + 1));
            std::vector<int> cursor(static_cast<std::size_t>(nb));
            int run = base_idx;
            for (int b = 0; b < nb; ++b) {
              aux.child_bin_offsets[static_cast<std::size_t>(par.child_bin_off + b)] = run;
              cursor[static_cast<std::size_t>(b)] = run;
              run += counts[static_cast<std::size_t>(b)];
            }
            aux.child_bin_offsets[static_cast<std::size_t>(par.child_bin_off + nb)] = run;
            aux.child_bin_indices.resize(static_cast<std::size_t>(run));
            // Insert in descending bi order so forward bin scan preserves exact reverse precedence.
            for (int bi = par.child_end - 1; bi >= par.child_begin; --bi) {
              const LocatorChildBoxPOD &cb = state.child_boxes[static_cast<std::size_t>(bi)];
              int blo[3] = {0, 0, 0};
              int bhi[3] = {0, 0, 0};
              for (int d = 0; d < 3 && d < ndim; ++d) {
                const int ad = (par.active_dims[d] > 0) ? par.active_dims[d] : 1;
                const int clo = clamp_int(cb.si[d] - par.start_index[d], 0, ad - 1);
                const int chi = clamp_int(cb.ei[d] - par.start_index[d], clo, ad - 1);
                blo[d] =
                    clamp_int((clo * par.child_bin_dims[d]) / ad, 0, par.child_bin_dims[d] - 1);
                bhi[d] = clamp_int((chi * par.child_bin_dims[d]) / ad, blo[d],
                                   par.child_bin_dims[d] - 1);
              }
              for (int bz = blo[2]; bz <= bhi[2]; ++bz) {
                for (int by = blo[1]; by <= bhi[1]; ++by) {
                  for (int bx = blo[0]; bx <= bhi[0]; ++bx) {
                    const int b = bx + par.child_bin_dims[0] * (by + par.child_bin_dims[1] * bz);
                    aux.child_bin_indices[static_cast<std::size_t>(
                        cursor[static_cast<std::size_t>(b)]++)] = bi;
                  }
                }
              }
            }
          }
        }
      }
    }
    if (aux.child_bin_offsets.empty()) {
      aux.child_bin_offsets.push_back(0);
    }
    if (aux.child_bin_indices.empty()) {
      aux.child_bin_indices.push_back(0);
    }

    // Fill DeviceLocatorHeaderPOD.
    DeviceLocatorHeaderPOD &hdr = aux.hdr;
    hdr = DeviceLocatorHeaderPOD{};
    hdr.ndim = ndim;
    hdr.min_level = min_level;
    hdr.num_grids = static_cast<int>(state.grids.size());
    hdr.base_level_begin = state.level_grid_begin[min_level];
    hdr.base_level_end = state.level_grid_begin[min_level + 1];
    hdr.old_first_grid = store.level_first_grid_[min_level];
    hdr.num_old_grids = store.num_local_grids_ - hdr.old_first_grid;
    hdr.do_morton_sort = do_morton_sort ? 1 : 0;

    for (int d = 0; d < 3; ++d) {
      if (d < ndim) {
        hdr.dom_left[d] = DomainLeftEdge[d];
        hdr.dom_right[d] = DomainRightEdge[d];
        hdr.dom_width[d] = hdr.dom_right[d] - hdr.dom_left[d];
        hdr.inv_dom_width[d] =
            (hdr.dom_width[d] > Coord(0)) ? (Coord(1) / hdr.dom_width[d]) : Coord(0);
        hdr.top_dims[d] = (meta_data != nullptr && meta_data->TopGridDims[d] > 0)
                              ? meta_data->TopGridDims[d]
                              : 16;
        hdr.periodic_axis[d] =
            (meta_data == nullptr || meta_data->ParticleBoundaryType == periodic) ? 1 : 0;
      } else {
        hdr.dom_left[d] = Coord(0);
        hdr.dom_right[d] = Coord(1);
        hdr.dom_width[d] = Coord(0);
        hdr.inv_dom_width[d] = Coord(0);
        hdr.top_dims[d] = 1;
        hdr.periodic_axis[d] = 0;
      }
      hdr.l0_layout[d] = 1;
      hdr.l0_start_off[d] = 0;
      hdr.chain_dims[d] = 1;
    }

    // Attempt O(1) L0 rectilinear GridMap when min_level == 0; validate bijection so irregular
    // synthetic L0 layouts automatically use the chaining mesh fallback.
    const int n_base = hdr.base_level_end - hdr.base_level_begin;
    hdr.use_l0_grid_map = 0;
    aux.l0_starts.clear();
    aux.l0_grid_map.clear();
    if (min_level == 0 && n_base > 1 && meta_data != nullptr) {
      int lay_tmp[MAX_DIMENSION] = {1, 1, 1};
      if (Enzo_Dims_create(n_base, ndim, lay_tmp) != FAIL) {
        int lay[3] = {1, 1, 1};
        for (int d = 0; d < ndim; ++d) {
          lay[ndim - 1 - d] = std::max(1, lay_tmp[d]);
        }
        if (lay[0] * lay[1] * lay[2] == n_base) {
          for (int d = 0; d < 3; ++d) {
            hdr.l0_layout[d] = lay[d];
            hdr.l0_start_off[d] = static_cast<int>(aux.l0_starts.size());
            if (d < ndim) {
              const Real exact_dims =
                  static_cast<Real>(hdr.top_dims[d]) / static_cast<Real>(lay[d]);
              Real exact_cnt = Real(0);
              int disp = 0;
              for (int i = 0; i < lay[d]; ++i) {
                exact_cnt += exact_dims;
                const int this_cnt = (i < lay[d] - 1)
                                         ? (enzo::nint(Real(0.5) * exact_cnt) * 2 - disp)
                                         : (enzo::nint(exact_cnt) - disp);
                aux.l0_starts.push_back(disp);
                disp += this_cnt;
              }
              aux.l0_starts.push_back(hdr.top_dims[d]);
            } else {
              aux.l0_starts.push_back(0);
              aux.l0_starts.push_back(1);
            }
          }
          // Populate flat tile-to-grid map and reject overlaps or mismatched grid edges.
          aux.l0_grid_map.assign(static_cast<std::size_t>(n_base), -1);
          bool bijection_ok = true;
          for (int gi = hdr.base_level_begin; gi < hdr.base_level_end; ++gi) {
            const LocatorGridPOD &lg = state.grids[static_cast<std::size_t>(gi)];
            int gp[3] = {0, 0, 0};
            for (int d = 0; d < ndim; ++d) {
              if (lay[d] > 1) {
                const Coord mid = Coord(0.5) * (lg.left_edge[d] + lg.right_edge[d]);
                const int cidx = static_cast<int>(static_cast<Coord>(hdr.top_dims[d]) *
                                                  (mid - hdr.dom_left[d]) * hdr.inv_dom_width[d]);
                const int *st = aux.l0_starts.data() + hdr.l0_start_off[d];
                gp[d] = clamp_int(lower_bound_starts(st, cidx, lay[d]), 0, lay[d] - 1);
              }
            }
            const int flat = gp[0] + lay[0] * (gp[1] + lay[1] * gp[2]);
            if (flat < 0 || flat >= n_base ||
                aux.l0_grid_map[static_cast<std::size_t>(flat)] != -1) {
              bijection_ok = false;
              break;
            }
            // Verify exact tile edge consistency with StartIndex boundaries.
            for (int d = 0; d < ndim; ++d) {
              const int *st = aux.l0_starts.data() + hdr.l0_start_off[d];
              const Coord exp_l = hdr.dom_left[d] + hdr.dom_width[d] *
                                                        static_cast<Coord>(st[gp[d]]) /
                                                        static_cast<Coord>(hdr.top_dims[d]);
              const Coord exp_r = hdr.dom_left[d] + hdr.dom_width[d] *
                                                        static_cast<Coord>(st[gp[d] + 1]) /
                                                        static_cast<Coord>(hdr.top_dims[d]);
              const Coord tol =
                  Coord(1e-5) * hdr.dom_width[d] / static_cast<Coord>(std::max(1, hdr.top_dims[d]));
              if (std::abs(lg.left_edge[d] - exp_l) > tol ||
                  std::abs(lg.right_edge[d] - exp_r) > tol) {
                bijection_ok = false;
                break;
              }
            }
            if (!bijection_ok) {
              break;
            }
            aux.l0_grid_map[static_cast<std::size_t>(flat)] = gi;
          }
          if (bijection_ok) {
            hdr.use_l0_grid_map = 1;
          }
        }
      }
    }
    if (aux.l0_starts.empty()) {
      aux.l0_starts.push_back(0);
    }
    if (aux.l0_grid_map.empty()) {
      aux.l0_grid_map.push_back(hdr.base_level_begin);
    }

    // Build flat CSR spatial chaining mesh over base_level grids (min_level).
    // Size chaining mesh proportionally to n_base so sparse fine levels avoid 32^3 empty buckets.
    int target_chain_axis = 1;
    if (n_base > 8) {
      const double est = (ndim == 3) ? std::cbrt(static_cast<double>(n_base) * 4.0)
                                     : ((ndim == 2) ? std::sqrt(static_cast<double>(n_base) * 4.0)
                                                    : static_cast<double>(n_base));
      target_chain_axis = clamp_int(static_cast<int>(std::ceil(est)), 2, kMaxChainAxis);
    }
    for (int d = 0; d < 3; ++d) {
      if (d < ndim) {
        hdr.chain_dims[d] = clamp_int(hdr.top_dims[d], 1, target_chain_axis);
      } else {
        hdr.chain_dims[d] = 1;
      }
    }
    const int num_buckets = hdr.chain_dims[0] * hdr.chain_dims[1] * hdr.chain_dims[2];
    // Step 5: Histogram base-level grid AABBs across overlapping chaining-mesh buckets.
    aux.chain_offsets.assign(static_cast<std::size_t>(num_buckets + 1), 0);
    for (int gi = hdr.base_level_begin; gi < hdr.base_level_end; ++gi) {
      const LocatorGridPOD &lg = state.grids[static_cast<std::size_t>(gi)];
      int blo[3] = {0, 0, 0};
      int bhi[3] = {0, 0, 0};
      for (int d = 0; d < 3 && d < ndim; ++d) {
        const int cd = hdr.chain_dims[d];
        if (cd > 1 && hdr.dom_width[d] > Coord(0)) {
          const Coord nl = (lg.left_edge[d] - hdr.dom_left[d]) * hdr.inv_dom_width[d];
          const Coord nr = (lg.right_edge[d] - hdr.dom_left[d]) * hdr.inv_dom_width[d];
          blo[d] = clamp_int(static_cast<int>(std::floor(nl * static_cast<Coord>(cd))), 0, cd - 1);
          bhi[d] = clamp_int(static_cast<int>(std::ceil(nr * static_cast<Coord>(cd))) - 1, blo[d],
                             cd - 1);
        }
      }
      for (int bz = blo[2]; bz <= bhi[2]; ++bz) {
        for (int by = blo[1]; by <= bhi[1]; ++by) {
          for (int bx = blo[0]; bx <= bhi[0]; ++bx) {
            const int b = bx + hdr.chain_dims[0] * (by + hdr.chain_dims[1] * bz);
            ++aux.chain_offsets[static_cast<std::size_t>(b + 1)];
          }
        }
      }
    }
    // Convert bucket histograms to CSR offsets and scatter grid indices into chain_grids.
    for (int b = 0; b < num_buckets; ++b) {
      aux.chain_offsets[static_cast<std::size_t>(b + 1)] +=
          aux.chain_offsets[static_cast<std::size_t>(b)];
    }
    aux.chain_grids.assign(static_cast<std::size_t>(std::max(
                               1, aux.chain_offsets[static_cast<std::size_t>(num_buckets)])),
                           hdr.base_level_begin);
    std::vector<int> bucket_cursor = aux.chain_offsets;
    for (int gi = hdr.base_level_begin; gi < hdr.base_level_end; ++gi) {
      const LocatorGridPOD &lg = state.grids[static_cast<std::size_t>(gi)];
      int blo[3] = {0, 0, 0};
      int bhi[3] = {0, 0, 0};
      for (int d = 0; d < 3 && d < ndim; ++d) {
        const int cd = hdr.chain_dims[d];
        if (cd > 1 && hdr.dom_width[d] > Coord(0)) {
          const Coord nl = (lg.left_edge[d] - hdr.dom_left[d]) * hdr.inv_dom_width[d];
          const Coord nr = (lg.right_edge[d] - hdr.dom_left[d]) * hdr.inv_dom_width[d];
          blo[d] = clamp_int(static_cast<int>(std::floor(nl * static_cast<Coord>(cd))), 0, cd - 1);
          bhi[d] = clamp_int(static_cast<int>(std::ceil(nr * static_cast<Coord>(cd))) - 1, blo[d],
                             cd - 1);
        }
      }
      // Append this base-level grid index to every chaining-mesh bucket its AABB overlaps.
      for (int bz = blo[2]; bz <= bhi[2]; ++bz) {
        for (int by = blo[1]; by <= bhi[1]; ++by) {
          for (int bx = blo[0]; bx <= bhi[0]; ++bx) {
            const int b = bx + hdr.chain_dims[0] * (by + hdr.chain_dims[1] * bz);
            const int pos_out = bucket_cursor[static_cast<std::size_t>(b)]++;
            aux.chain_grids[static_cast<std::size_t>(pos_out)] = gi;
          }
        }
      }
    }

    // Map old RankParticleStore local_grids_[old_first_grid .. num_local_grids_) to locator grids
    // (including old fine grids in TempLevelArray whose ancestor on min_level is in LevelArray).
    aux.old_map.assign(static_cast<std::size_t>(std::max(1, hdr.num_old_grids)),
                       OldGridMapPOD{-1, -1, min_level});
    for (int rel = 0; rel < hdr.num_old_grids; ++rel) {
      const int gidx = hdr.old_first_grid + rel;
      grid *old_g = store.local_grids_[static_cast<std::size_t>(gidx)];
      const int old_l = store.grid_geom_[static_cast<std::size_t>(gidx)].level;
      OldGridMapPOD entry{-1, -1, old_l};
      if (old_g != nullptr) {
        const int eit = ptr_to_loc.find(old_g);
        if (eit >= 0) {
          entry.exact_loc_idx = eit;
          int anc = eit;
          while (anc >= 0 && state.grids[static_cast<std::size_t>(anc)].level > min_level) {
            anc = state.grids[static_cast<std::size_t>(anc)].parent_loc_idx;
          }
          if (anc >= hdr.base_level_begin && anc < hdr.base_level_end) {
            entry.min_level_loc_idx = anc;
          }
        } else {
          // Old subgrid from TempLevelArray: find its containing base-level ancestor by center
          // AABB.
          const GridParticleGeomPOD &og = store.grid_geom_[static_cast<std::size_t>(gidx)];
          Coord mid[3] = {Coord(0), Coord(0), Coord(0)};
          for (int d = 0; d < 3 && d < ndim; ++d) {
            mid[d] = Coord(0.5) * (og.left_edge[d] + og.right_edge[d]);
          }
          int bc[3] = {0, 0, 0};
          for (int d = 0; d < 3 && d < ndim; ++d) {
            const int cd = hdr.chain_dims[d];
            if (cd > 1 && hdr.dom_width[d] > Coord(0)) {
              const Coord norm = (mid[d] - hdr.dom_left[d]) * hdr.inv_dom_width[d];
              bc[d] = clamp_int(static_cast<int>(norm * static_cast<Coord>(cd)), 0, cd - 1);
            }
          }
          const int b = bc[0] + hdr.chain_dims[0] * (bc[1] + hdr.chain_dims[1] * bc[2]);
          for (int ci = aux.chain_offsets[static_cast<std::size_t>(b)];
               ci < aux.chain_offsets[static_cast<std::size_t>(b + 1)]; ++ci) {
            const int cand = aux.chain_grids[static_cast<std::size_t>(ci)];
            if (point_in_grid_box(mid, state.grids[static_cast<std::size_t>(cand)], hdr.dom_right,
                                  ndim)) {
              entry.min_level_loc_idx = cand;
              break;
            }
          }
        }
      }
      aux.old_map[static_cast<std::size_t>(rel)] = entry;
    }
  }

  // Execute particle classification across suffix [suffix_begin, num_particles_) using locator
  // tables from build_locator, storing destination indices, mass scales, and Morton keys.
  //
  // Physics & Tally Definitions:
  //   - Invokes classify_single_particle_kernel identically on GPU or CPU so periodic wrapping,
  //     precedence rules, level-jump mass ratios, and 30-bit Morton keys stay single-source.
  //   - Splits subgrid tallies on LevelArray[min_level + 1] between leaf entrants
  //     (pre_rebuild_level <= min_level + 1) and deep-halo transit particles
  //     (pre_rebuild_level > min_level + 1, excluding MaximumRefinementLevel).
  //
  // Algorithm Steps:
  //   Step 1: Stage locator PODs and mass table in one 256B-aligned slab on discrete GPU.
  //   Step 2: Launch target classification kernel and copy compact outputs back D2H.
  //   Step 3: Execute parallel host fallback (or UM) path when discrete GPU is inactive.
  //   Step 4: Tally leaf vs. deep-halo transit counts per subgrid on min_level + 1.
  //
  // Residency & Invariants:
  //   - On discrete single-rank GPU runs, keeps mass_scale in state.d_mass_scale_owned to avoid
  //     an extra D2H/H2D round-trip; periodic wraps bump level_kinematics_epoch_ and set
  //     level_residency_ on modified suffix levels.
  static void execute_classification(RankParticleStore &store, SubgridClassifyState &state,
                                     const HostLocatorAux &aux, bool need_stayed_count = true) {
    const int n_suf = state.suffix_count;
    const int sb = state.suffix_begin;
    state.release_device_mass_scale();
    state.did_inplace_collapse = false;
    state.inplace_base_grid_counts.clear();
    state.stayed_cnt_precomputed = -1;
    state.subgrid_local_particle_counts.assign(static_cast<std::size_t>(state.num_subgrids), 0);
    state.subgrid_local_cic_particle_counts.assign(static_cast<std::size_t>(state.num_subgrids), 0);

    if (n_suf <= 0 || state.grids.empty()) {
      state.dst_loc_idx.clear();
      state.mass_scale.clear();
      state.stayed_in_grid.clear();
      state.morton_key.clear();
      state.ran_on_device = false;
      state.valid = true;
      return;
    }

    const LocatorChildBoxPOD dummy_cb{};
    const LocatorChildBoxPOD *h_cb_ptr =
        state.child_boxes.empty() ? &dummy_cb : state.child_boxes.data();
    const Real *h_mass_tbl = &state.level_mass_scale[0][0];
    bool tallied_subgrid_counts_on_device = false;

#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
    // Step 1: On discrete GPU, stage locator PODs and mass table in one 256B-aligned slab.
    const bool have_pre_lvl_cls = (static_cast<int>(store.pre_rebuild_level_.size()) >= sb + n_suf);
    if (should_classify_on_device(store, state.min_level)) {
      state.ran_on_device = true;
      const bool keep_all_on_device =
          (!enzo::target::unified_memory_compiled() && !have_pre_lvl_cls);
      // Keep mass_scale device-resident on discrete GPUs for both 1-rank and multi-rank fallbacks
      // so outbound wire packing multiplies d_m * d_ms_dev without bouncing mass_scale over PCIe.
      const bool keep_ms_on_device = keep_all_on_device || !enzo::target::unified_memory_compiled();
      if (keep_all_on_device) {
        state.dst_loc_idx.clear();
        state.morton_key.clear();
      } else {
        state.dst_loc_idx.resize(static_cast<std::size_t>(n_suf));
        if (state.do_morton_sort) {
          state.morton_key.resize(static_cast<std::size_t>(n_suf));
        } else {
          state.morton_key.clear();
        }
      }
      if (keep_ms_on_device) {
        state.mass_scale.clear();
      } else {
        state.mass_scale.resize(static_cast<std::size_t>(n_suf));
      }
      state.stayed_in_grid.clear();

      const std::size_t n_cb = std::max<std::size_t>(1, state.child_boxes.size());
      const std::size_t mass_tbl_elems =
          static_cast<std::size_t>(MAX_DEPTH_OF_HIERARCHY) * MAX_DEPTH_OF_HIERARCHY;
      const bool do_inplace_collapse =
          (keep_all_on_device && state.defer_channel_permute && !state.do_morton_sort &&
           state.max_level == state.min_level &&
           (NumberOfProcessors == 1 || state.single_owner_proc >= 0));
      const int num_base_grids = static_cast<int>(state.grids.size());
      const bool do_async_fuse_hist =
          (state.async_fuse_hist && keep_all_on_device && !do_inplace_collapse &&
           (NumberOfProcessors == 1 || state.single_owner_proc >= 0) &&
           !enzo::target::unified_memory_compiled() && num_base_grids > 0
#if defined(ENZO_GPU_GRAPHS)
           && enzo::graph::graphs_enabled() && enzo::graph::async_pipeline_enabled()
#else
           && false
#endif
          );
      const int do_dev_sg_tally =
          (!do_async_fuse_hist && keep_all_on_device && state.num_subgrids > 0) ? 1 : 0;
      const int do_dev_stayed =
          (!do_async_fuse_hist && (need_stayed_count || !keep_all_on_device)) ? 1 : 0;
      const int tally_grid_slots =
          do_inplace_collapse ? num_base_grids : (do_dev_sg_tally != 0 ? state.num_subgrids : 0);
      const std::size_t sg_cnt_elems = static_cast<std::size_t>(
          std::max(1, tally_grid_slots + (do_dev_stayed != 0 ? kStayedStripes : 0)));

      // Compute 256-byte-aligned sub-slab offsets inside the single H2D staging buffer.
      std::size_t cur_off = 0;
      const std::size_t off_hdr = cur_off;
      cur_off = align256_offset(cur_off + sizeof(DeviceLocatorHeaderPOD));
      const std::size_t off_grids = cur_off;
      cur_off = align256_offset(cur_off + state.grids.size() * sizeof(LocatorGridPOD));
      const std::size_t off_cb = cur_off;
      cur_off = align256_offset(cur_off + n_cb * sizeof(LocatorChildBoxPOD));
      const std::size_t off_old = cur_off;
      cur_off = align256_offset(cur_off + aux.old_map.size() * sizeof(OldGridMapPOD));
      const std::size_t off_l0s = cur_off;
      cur_off = align256_offset(cur_off + aux.l0_starts.size() * sizeof(int));
      const std::size_t off_l0m = cur_off;
      cur_off = align256_offset(cur_off + aux.l0_grid_map.size() * sizeof(int));
      const std::size_t off_co = cur_off;
      cur_off = align256_offset(cur_off + aux.chain_offsets.size() * sizeof(int));
      const std::size_t off_cg = cur_off;
      cur_off = align256_offset(cur_off + aux.chain_grids.size() * sizeof(int));
      const std::size_t off_cbo = cur_off;
      cur_off = align256_offset(cur_off + aux.child_bin_offsets.size() * sizeof(int));
      const std::size_t off_cbi = cur_off;
      cur_off = align256_offset(cur_off + aux.child_bin_indices.size() * sizeof(int));
      const std::size_t off_mt = cur_off;
      cur_off = align256_offset(cur_off + mass_tbl_elems * sizeof(Real));
      const std::size_t off_sgc = cur_off;
      cur_off = align256_offset(cur_off + sg_cnt_elems * sizeof(int));
      const std::size_t stage_in_bytes = cur_off;

      // Pack locator metadata and tables into host staging memory and upload once to device.
      // When async_fuse_hist is active, hold the staging buffer inside state.async_hist so
      // it stays pinned & valid until CommitClassifiedParticles syncs the stream.
      std::optional<enzo::device_pool::ScopedStagingBuffer> local_stage_in;
      enzo::device_pool::ScopedStagingBuffer *stage_in_ptr = nullptr;
      if (do_async_fuse_hist) {
        if (state.async_hist == nullptr) {
          state.async_hist = std::make_unique<AsyncRebinHistState>();
        }
        state.async_hist->cls_stage.emplace(stage_in_bytes);
        stage_in_ptr = &(*state.async_hist->cls_stage);
      } else {
        local_stage_in.emplace(stage_in_bytes);
        stage_in_ptr = &(*local_stage_in);
      }
      enzo::device_pool::ScopedStagingBuffer &stage_in = *stage_in_ptr;
      auto *h_in = static_cast<std::uint8_t *>(stage_in.host());
      std::memcpy(h_in + off_hdr, &aux.hdr, sizeof(DeviceLocatorHeaderPOD));
      if (!state.grids.empty()) {
        std::memcpy(h_in + off_grids, state.grids.data(),
                    state.grids.size() * sizeof(LocatorGridPOD));
      }
      if (n_cb > 0 && h_cb_ptr != nullptr) {
        std::memcpy(h_in + off_cb, h_cb_ptr, n_cb * sizeof(LocatorChildBoxPOD));
      }
      if (!aux.old_map.empty()) {
        std::memcpy(h_in + off_old, aux.old_map.data(), aux.old_map.size() * sizeof(OldGridMapPOD));
      }
      if (!aux.l0_starts.empty()) {
        std::memcpy(h_in + off_l0s, aux.l0_starts.data(), aux.l0_starts.size() * sizeof(int));
      }
      if (!aux.l0_grid_map.empty()) {
        std::memcpy(h_in + off_l0m, aux.l0_grid_map.data(), aux.l0_grid_map.size() * sizeof(int));
      }
      if (!aux.chain_offsets.empty()) {
        std::memcpy(h_in + off_co, aux.chain_offsets.data(),
                    aux.chain_offsets.size() * sizeof(int));
      }
      if (!aux.chain_grids.empty()) {
        std::memcpy(h_in + off_cg, aux.chain_grids.data(), aux.chain_grids.size() * sizeof(int));
      }
      if (!aux.child_bin_offsets.empty()) {
        std::memcpy(h_in + off_cbo, aux.child_bin_offsets.data(),
                    aux.child_bin_offsets.size() * sizeof(int));
      }
      if (!aux.child_bin_indices.empty()) {
        std::memcpy(h_in + off_cbi, aux.child_bin_indices.data(),
                    aux.child_bin_indices.size() * sizeof(int));
      }
      std::memcpy(h_in + off_mt, h_mass_tbl, mass_tbl_elems * sizeof(Real));
      std::memset(h_in + off_sgc, 0, sg_cnt_elems * sizeof(int));

      // Bind typed device pointers into the uploaded locator slab.
      auto *d_in_mut = static_cast<std::uint8_t *>(stage_in.device());
      const auto *d_in = static_cast<const std::uint8_t *>(d_in_mut);
      const auto *d_hdr = reinterpret_cast<const DeviceLocatorHeaderPOD *>(d_in + off_hdr);
      const auto *d_grids = reinterpret_cast<const LocatorGridPOD *>(d_in + off_grids);
      const auto *d_cb = reinterpret_cast<const LocatorChildBoxPOD *>(d_in + off_cb);
      const auto *d_old = reinterpret_cast<const OldGridMapPOD *>(d_in + off_old);
      const auto *d_l0s = reinterpret_cast<const int *>(d_in + off_l0s);
      const auto *d_l0m = reinterpret_cast<const int *>(d_in + off_l0m);
      const auto *d_co = reinterpret_cast<const int *>(d_in + off_co);
      const auto *d_cg = reinterpret_cast<const int *>(d_in + off_cg);
      const auto *d_cbo = reinterpret_cast<const int *>(d_in + off_cbo);
      const auto *d_cbi = reinterpret_cast<const int *>(d_in + off_cbi);
      const auto *d_mt = reinterpret_cast<const Real *>(d_in + off_mt);
      auto *d_sgc = reinterpret_cast<int *>(d_in_mut + off_sgc);

      // Allocate device output slab (keeping mass_scale on GPU for single-rank runs).
      const std::size_t nsz = static_cast<std::size_t>(n_suf);
      std::size_t out_cur = 0;
      std::size_t off_dst = 0;
      if (!keep_all_on_device) {
        off_dst = out_cur;
        out_cur = align256_offset(out_cur + nsz * sizeof(int));
      }
      std::size_t off_ms = 0;
      if (!keep_ms_on_device) {
        off_ms = out_cur;
        out_cur = align256_offset(out_cur + nsz * sizeof(Real));
      }
      const std::size_t off_mk = out_cur;
      if (!keep_all_on_device) {
        out_cur =
            align256_offset(out_cur + (state.do_morton_sort ? nsz : 1u) * sizeof(std::uint32_t));
      }

      // Step 2: Launch target classification kernel over the suffix and reduce stay count.
      enzo::staging::ScopedDeviceSlab d_out_slab(out_cur);
      auto *d_out_raw = d_out_slab.as<std::uint8_t>();
      int *d_dst = nullptr;
      std::uint32_t *d_mk = nullptr;
      Real *d_ms = nullptr;
      if (do_inplace_collapse) {
        state.did_inplace_collapse = true;
      } else if (keep_all_on_device) {
        state.d_dst_bytes = nsz * sizeof(int);
        state.d_dst_owned = enzo::device_pool::alloc_device_slab(state.d_dst_bytes);
        d_dst = static_cast<int *>(state.d_dst_owned);
        if (state.do_morton_sort) {
          state.d_morton_bytes = nsz * sizeof(std::uint32_t);
          state.d_morton_owned = enzo::device_pool::alloc_device_slab(state.d_morton_bytes);
          d_mk = static_cast<std::uint32_t *>(state.d_morton_owned);
        }
      } else {
        d_dst = reinterpret_cast<int *>(d_out_raw + off_dst);
        d_mk = reinterpret_cast<std::uint32_t *>(d_out_raw + off_mk);
      }
      if (!do_inplace_collapse) {
        if (keep_ms_on_device) {
          state.d_mass_scale_bytes = nsz * sizeof(Real);
          state.d_mass_scale_owned = enzo::device_pool::alloc_device_slab(state.d_mass_scale_bytes);
          d_ms = static_cast<Real *>(state.d_mass_scale_owned);
        } else {
          d_ms = reinterpret_cast<Real *>(d_out_raw + off_ms);
        }
      }

      // Dispatch warp-aggregated in-place collapse or standard classification kernel.
      const int sg_beg_dev =
          (state.num_subgrids > 0) ? state.level_grid_begin[state.min_level + 1] : 0;
      const int sg_end_dev = sg_beg_dev + state.num_subgrids;
      const int stayed_off_dev = tally_grid_slots;
      const int n_cls_blocks = std::clamp((n_suf + 255) / 256, 1, 1024);
      const std::size_t keep_dl_elems =
          keep_all_on_device
              ? static_cast<std::size_t>(tally_grid_slots +
                                         (do_dev_stayed != 0 ? kStayedStripes : 0))
              : 0u;
      bool did_direct_cls = false;
#if defined(ENZO_GPU_GRAPHS)
      if (!enzo::target::unified_memory_compiled() && enzo::graph::graphs_enabled()) {
        void *const h_dl_ptr = (keep_dl_elems > 0u) ? static_cast<void *>(h_in + off_sgc) : nullptr;
        const void *const d_dl_ptr = (keep_dl_elems > 0u) ? static_cast<const void *>(d_sgc) : nullptr;
        const std::size_t dl_b = keep_dl_elems * sizeof(int);
        if (do_inplace_collapse) {
          enzo::rebin_dev::RebinInplaceCollapseArgs cargs{};
          cargs.d_hdr = d_hdr;
          cargs.d_grids = d_grids;
          cargs.d_cb = d_cb;
          cargs.d_cbo = d_cbo;
          cargs.d_cbi = d_cbi;
          cargs.d_old = d_old;
          cargs.d_l0s = d_l0s;
          cargs.d_l0m = d_l0m;
          cargs.d_co = d_co;
          cargs.d_cg = d_cg;
          cargs.d_mt = d_mt;
          cargs.d_px = store.d_pos_[0];
          cargs.d_py = store.d_pos_[1];
          cargs.d_pz = store.d_pos_[2];
          cargs.d_mass = store.d_mass_;
          cargs.d_og = store.d_local_grid_idx_;
          cargs.d_ol = store.d_level_;
          cargs.d_sgc = d_sgc;
          cargs.n_cls_blocks = n_cls_blocks;
          cargs.n_suf = n_suf;
          cargs.sb = sb;
          cargs.prefix_grids = store.level_first_grid_[state.min_level];
          cargs.min_level_val = state.min_level;
          cargs.num_base_grids = num_base_grids;
          cargs.do_dev_stayed = do_dev_stayed;
          cargs.stayed_off_dev = stayed_off_dev;
          did_direct_cls = enzo::sbc::runtime::try_launch_rebin_inplace_collapse_direct(
              d_in_mut, h_in, stage_in_bytes, cargs, h_dl_ptr, d_dl_ptr, dl_b);
        } else {
          enzo::rebin_dev::RebinClassifyArgs cargs{};
          cargs.d_hdr = d_hdr;
          cargs.d_grids = d_grids;
          cargs.d_cb = d_cb;
          cargs.d_cbo = d_cbo;
          cargs.d_cbi = d_cbi;
          cargs.d_old = d_old;
          cargs.d_l0s = d_l0s;
          cargs.d_l0m = d_l0m;
          cargs.d_co = d_co;
          cargs.d_cg = d_cg;
          cargs.d_mt = d_mt;
          cargs.d_px = store.d_pos_[0];
          cargs.d_py = store.d_pos_[1];
          cargs.d_pz = store.d_pos_[2];
          cargs.d_og = store.d_local_grid_idx_;
          cargs.d_ol = store.d_level_;
          cargs.d_dst = d_dst;
          cargs.d_mk = d_mk;
          cargs.d_ms = d_ms;
          cargs.d_sgc = d_sgc;
          cargs.n_cls_blocks = n_cls_blocks;
          cargs.n_suf = n_suf;
          cargs.sb = sb;
          cargs.do_dev_sg_tally = do_dev_sg_tally;
          cargs.do_dev_stayed = do_dev_stayed;
          cargs.sg_beg_dev = sg_beg_dev;
          cargs.sg_end_dev = sg_end_dev;
          cargs.stayed_off_dev = stayed_off_dev;
          did_direct_cls = enzo::sbc::runtime::try_launch_rebin_classify_direct(
              d_in_mut, h_in, stage_in_bytes, cargs, h_dl_ptr, d_dl_ptr, dl_b,
              /*do_sync=*/!do_async_fuse_hist);
          if (did_direct_cls && do_async_fuse_hist) {
            // Immediately chain warp-histogram + col-scan + pinned async D2H(gcnts) on the same
            // stream with ZERO host sync so GPU execution overlaps FastSiblingLocator, IFV, and
            // CopyZones host preparation.
            auto &ah = *state.async_hist;
            ah.G = num_base_grids;
            if (num_base_grids == 1) {
              ah.b_eff = 1;
              ah.chunk_len = n_suf;
              ah.active = true;
            } else {
              const int max_warps_cap =
                  std::clamp(static_cast<int>((4ull * 1024ull * 1024ull) /
                                              (static_cast<std::size_t>(num_base_grids) *
                                               sizeof(int))),
                             16, 512);
              const int max_warps = std::clamp((n_suf + 255) / 256, 1, max_warps_cap);
              ah.chunk_len =
                  std::max(32, (((n_suf + max_warps - 1) / max_warps) + 31) & ~31);
              ah.b_eff = (n_suf + ah.chunk_len - 1) / ah.chunk_len;
              const std::size_t bhist_bytes = static_cast<std::size_t>(ah.b_eff) *
                                              static_cast<std::size_t>(num_base_grids) *
                                              sizeof(int);
              ah.bhist_slab.emplace(bhist_bytes);
              ah.hpack.emplace();
              auto &hpack = *ah.hpack;
              const auto s_gprocs = hpack.reserve<int>(1u);
              ah.s_gcnts = hpack.reserve<int>(static_cast<std::size_t>(num_base_grids));
              const auto s_brem = hpack.reserve<int>(1u);
              hpack.allocate();
              ah.d_saved_gprocs = hpack.device_ptr(s_gprocs);
              const bool hist_ok = enzo::sbc::runtime::try_launch_rebin_histogram_direct(
                  hpack.device_ptr(s_gprocs), nullptr, 0u, ah.b_eff, n_suf, ah.chunk_len,
                  num_base_grids, /*check_remote=*/0, MyProcessorNumber, d_dst,
                  ah.d_saved_gprocs, ah.bhist_slab->as<int>(), hpack.device_ptr(ah.s_gcnts),
                  hpack.device_ptr(s_brem), hpack.host_ptr(ah.s_gcnts), nullptr,
                  /*do_sync=*/false);
              if (hist_ok) {
                ah.active = true;
              } else {
                enzo::graph::sync_active_backend_if_dirty();
                ah.bhist_slab.reset();
                ah.hpack.reset();
                ah.cls_stage.reset();
              }
            }
          }
        }
      }
#endif
      if (!did_direct_cls) {
        stage_in.upload(stage_in_bytes, state.min_level, enzo::target::FieldGroupIndex::kCount);
        if (do_inplace_collapse) {
          rebin_detail::launch_inplace_collapse_warp_device(
              n_cls_blocks, n_suf, sb, store.level_first_grid_[state.min_level], state.min_level,
              num_base_grids, d_hdr, d_grids, d_cb, d_cbo, d_cbi, d_old, d_l0s, d_l0m, d_co, d_cg,
              d_mt, store.d_pos_[0], store.d_pos_[1], store.d_pos_[2], store.d_mass_,
              store.d_local_grid_idx_, store.d_level_, d_sgc, do_dev_stayed, stayed_off_dev);
        } else {
          rebin_detail::launch_classify_warp_device(
              n_cls_blocks, n_suf, sb, d_hdr, d_grids, d_cb, d_cbo, d_cbi, d_old, d_l0s, d_l0m,
              d_co, d_cg, d_mt, store.d_pos_[0], store.d_pos_[1], store.d_pos_[2],
              store.d_local_grid_idx_, store.d_level_, d_dst, d_mk, d_ms, d_sgc, do_dev_sg_tally,
              do_dev_stayed, sg_beg_dev, sg_end_dev, stayed_off_dev);
        }
      }

      // Copy compact classification outputs D2H; leave particle channel arrays on GPU.
      if (keep_all_on_device) {
        const std::size_t dl_elems = keep_dl_elems;
        if (dl_elems > 0) {
          if (!did_direct_cls) {
            stage_in.download_slice(off_sgc, dl_elems * sizeof(int), state.min_level,
                                    enzo::target::FieldGroupIndex::kCount);
          }
          const auto *h_sgc = reinterpret_cast<const int *>(h_in + off_sgc);
          if (do_inplace_collapse && num_base_grids > 0) {
            state.inplace_base_grid_counts.assign(h_sgc, h_sgc + num_base_grids);
          } else if (do_dev_sg_tally != 0) {
            std::memcpy(state.subgrid_local_particle_counts.data(), h_sgc,
                        static_cast<std::size_t>(state.num_subgrids) * sizeof(int));
          }
          int st_sum = 0;
          if (do_dev_stayed != 0) {
            for (int k = 0; k < kStayedStripes; ++k) {
              st_sum += h_sgc[stayed_off_dev + k];
            }
          }
          state.stayed_cnt_precomputed = st_sum;
        } else {
          state.stayed_cnt_precomputed = 0;
        }
        tallied_subgrid_counts_on_device = true;
      } else {
        // Fallback path: download striped stay counter plus full dst/mass_scale/morton arrays.
        int st_sum = 0;
        if (do_dev_stayed != 0) {
          stage_in.download_slice(off_sgc + static_cast<std::size_t>(stayed_off_dev) * sizeof(int),
                                  static_cast<std::size_t>(kStayedStripes) * sizeof(int),
                                  state.min_level, enzo::target::FieldGroupIndex::kCount);
          const auto *h_st = reinterpret_cast<const int *>(h_in + off_sgc) + stayed_off_dev;
          for (int k = 0; k < kStayedStripes; ++k) {
            st_sum += h_st[k];
          }
        }
        state.stayed_cnt_precomputed = st_sum;
        const auto grp = enzo::target::FieldGroupIndex::kParticles;
        enzo::device_pool::memcpy_d2h(state.dst_loc_idx.data(), d_dst, nsz * sizeof(int),
                                      state.min_level, grp);
        if (!keep_ms_on_device) {
          enzo::device_pool::memcpy_d2h(state.mass_scale.data(), d_ms, nsz * sizeof(Real),
                                        state.min_level, grp);
        }
        if (state.do_morton_sort) {
          enzo::device_pool::memcpy_d2h(state.morton_key.data(), d_mk, nsz * sizeof(std::uint32_t),
                                        state.min_level, grp);
        }
      }
      // Periodic wrap (and in-place collapse) may have updated device arrays.
      {
        std::lock_guard<std::mutex> lk(store.residency_mtx_);
        for (int l = state.min_level; l < MAX_DEPTH_OF_HIERARCHY; ++l) {
          if (store.level_offsets_[l + 1] > store.level_offsets_[l]) {
            store.level_residency_[l] = enzo::target::Residency::kDeviceValid;
            ++store.level_kinematics_epoch_[l];
          }
        }
      }
    } else
#endif
    // Step 3: Host fallback (or UM) path runs the identical single-particle kernel on CPU.
    {
      state.ran_on_device = false;
      state.dst_loc_idx.assign(static_cast<std::size_t>(n_suf), -1);
      state.mass_scale.assign(static_cast<std::size_t>(n_suf), Real(1.0));
      state.stayed_in_grid.assign(static_cast<std::size_t>(n_suf), 0);
      if (state.do_morton_sort) {
        state.morton_key.assign(static_cast<std::size_t>(n_suf), 0u);
      } else {
        state.morton_key.clear();
      }
      store.require_on_host(state.min_level, enzo::target::AccessMode::kReadWrite);
      std::uint32_t dummy_mk = 0u;
      std::uint32_t *mk_ptr = state.do_morton_sort ? state.morton_key.data() : &dummy_mk;
      Coord *px = store.h_pos_[0];
      Coord *py = store.h_pos_[1];
      Coord *pz = store.h_pos_[2];
      const int *og = store.h_local_grid_idx_;
      const std::int8_t *ol = store.h_level_;
      int *dst_arr = state.dst_loc_idx.data();
      Real *ms_arr = state.mass_scale.data();
      std::uint8_t *st_arr = state.stayed_in_grid.data();
      const LocatorGridPOD *g_arr = state.grids.data();
      const OldGridMapPOD *om_arr = aux.old_map.data();
      const int *l0s_arr = aux.l0_starts.data();
      const int *l0m_arr = aux.l0_grid_map.data();
      const int *co_arr = aux.chain_offsets.data();
      const int *cg_arr = aux.chain_grids.data();
      const int *cbo_arr = aux.child_bin_offsets.data();
      const int *cbi_arr = aux.child_bin_indices.data();
      const DeviceLocatorHeaderPOD hdr = aux.hdr;

      // Classify suffix in parallel on host and update residency/epochs for periodic wraps.
      int host_stayed_cnt = 0;
#ifdef _OPENMP
      const int max_t = enzo_omp::max_threads();
#pragma omp parallel for if (n_suf >= 2048 && max_t > 1) reduction(+ : host_stayed_cnt) \
    schedule(static)
#endif
      for (int s = 0; s < n_suf; ++s) {
        host_stayed_cnt += classify_single_particle_kernel(
            s, sb, hdr, g_arr, h_cb_ptr, cbo_arr, cbi_arr, om_arr, l0s_arr, l0m_arr, co_arr, cg_arr,
            h_mass_tbl, px, py, pz, og, ol, dst_arr, mk_ptr, ms_arr, st_arr);
      }
      state.stayed_cnt_precomputed = host_stayed_cnt;

      {
        std::lock_guard<std::mutex> lk(store.residency_mtx_);
        for (int l = state.min_level; l < MAX_DEPTH_OF_HIERARCHY; ++l) {
          if (store.level_offsets_[l + 1] > store.level_offsets_[l]) {
            store.level_residency_[l] = enzo::target::unified_memory_compiled()
                                            ? enzo::target::Residency::kBothValid
                                            : enzo::target::Residency::kHostValid;
            ++store.level_kinematics_epoch_[l];
          }
        }
      }
    }

    // Tally subgrid_local_particle_counts (pre_rebuild_level <= min_level + 1 leaf particles) and
    // subgrid_local_cic_particle_counts (pre_rebuild_level > min_level + 1 deep-halo transit
    // particles) for LevelArray[min_level + 1].
    if (state.num_subgrids > 0 && !tallied_subgrid_counts_on_device) {
      const int sg_beg = state.level_grid_begin[state.min_level + 1];
      const int sg_end = sg_beg + state.num_subgrids;
      const int target_sub_lvl = state.min_level + 1;
      const bool have_pre_lvl = (static_cast<int>(store.pre_rebuild_level_.size()) >= sb + n_suf);
      const int *dst_arr = state.dst_loc_idx.data();
      const std::int8_t *pre_arr = have_pre_lvl ? store.pre_rebuild_level_.data() : nullptr;
      // Step 4: Tally leaf vs. deep-halo transit counts per subgrid via thread-local arrays.
#ifdef _OPENMP
      const int tally_nt = enzo_omp::max_threads();
      if (n_suf >= 16384 && tally_nt > 1 && !omp_in_parallel()) {
        std::vector<int> tl_leaf(static_cast<std::size_t>(tally_nt) * state.num_subgrids, 0);
        std::vector<int> tl_cic(static_cast<std::size_t>(tally_nt) * state.num_subgrids, 0);
        int actual_nt = 1;
#pragma omp parallel num_threads(tally_nt)
        {
          const int tid = omp_get_thread_num();
          const int nt = omp_get_num_threads();
          if (tid == 0) {
            actual_nt = nt;
          }
          int *my_leaf = tl_leaf.data() + static_cast<std::size_t>(tid) * state.num_subgrids;
          int *my_cic = tl_cic.data() + static_cast<std::size_t>(tid) * state.num_subgrids;
          const int beg = static_cast<int>((static_cast<std::int64_t>(n_suf) * tid) / nt);
          const int end = static_cast<int>((static_cast<std::int64_t>(n_suf) * (tid + 1)) / nt);
          for (int s = beg; s < end; ++s) {
            const int dl = dst_arr[s];
            if (dl >= sg_beg && dl < sg_end) {
              const int sg_rel = dl - sg_beg;
              const int pre_l = have_pre_lvl ? static_cast<int>(pre_arr[sb + s]) : target_sub_lvl;
              if (pre_l > target_sub_lvl && target_sub_lvl < MaximumRefinementLevel) {
                ++my_cic[sg_rel];
              } else {
                ++my_leaf[sg_rel];
              }
            }
          }
        }
        // Reduce per-thread subgrid tallies back into state output vectors.
        for (int t = 0; t < actual_nt; ++t) {
          const int *my_leaf = tl_leaf.data() + static_cast<std::size_t>(t) * state.num_subgrids;
          const int *my_cic = tl_cic.data() + static_cast<std::size_t>(t) * state.num_subgrids;
          for (int g = 0; g < state.num_subgrids; ++g) {
            state.subgrid_local_particle_counts[static_cast<std::size_t>(g)] += my_leaf[g];
            state.subgrid_local_cic_particle_counts[static_cast<std::size_t>(g)] += my_cic[g];
          }
        }
      } else
#endif
      {
        for (int s = 0; s < n_suf; ++s) {
          const int dl = dst_arr[s];
          if (dl >= sg_beg && dl < sg_end) {
            const int sg_rel = dl - sg_beg;
            const int pre_l = have_pre_lvl ? static_cast<int>(pre_arr[sb + s]) : target_sub_lvl;
            if (pre_l > target_sub_lvl && target_sub_lvl < MaximumRefinementLevel) {
              ++state.subgrid_local_cic_particle_counts[static_cast<std::size_t>(sg_rel)];
            } else {
              ++state.subgrid_local_particle_counts[static_cast<std::size_t>(sg_rel)];
            }
          }
        }
      }
    }
    state.valid = true;
  }

  // Holds transient state shared across the decomposed phases of commit_classified.
  struct CommitCtx {
    int ndim = 3;
    int nattr = 0;
    int min_lvl = 0;
    int max_lvl = 0;
    int sb = 0;
    int n_old = 0;
    int num_loc_grids_table = 0;
    bool keep_local_on_static = false;
    bool hold_deep_transit = false;
    bool have_pre_lvl = false;
    bool single_owner_commit = false;
    bool use_gpu_inplace_collapse = false;
    bool use_gpu_index_pipeline = false;
    bool did_particle_nbx = false;
    bool did_special_nbx = false;
    bool gpu_synced_host_special_kinematics = false;

    int stayed_cnt = 0;
    int remote_send_cnt = 0;
    int held_transit_cnt = 0;
    int gpu_chunk_len = 32;
    int gpu_b_eff = 1;
    const int *d_saved_gprocs = nullptr;

    std::vector<int> loc_grid_counts;
    std::vector<int> saved_tl_counts;
    int saved_tl_nt = 0;
    std::vector<int> h_gpu_grid_procs;
    std::vector<int> h_gpu_block_rem;
    std::optional<enzo::staging::ScopedDeviceSlab> gpu_bhist_slab;
    std::optional<enzo::staging::StagingPack> gpu_hpack;

    std::vector<ParticleWirePOD> recv_wire;
    enzo::mpi::SendRecvSlab gpu_recv_wire_slab;
    std::vector<int> gpu_recv_dst_loc_idx;
    std::vector<std::pair<PINT, int>> outgoing_special_to_proc;

    bool should_hold_locally(const RankParticleStore &store, const SubgridClassifyState &state,
                             int s, int dl) const noexcept {
      if (keep_local_on_static) {
        return true;
      }
      if (!hold_deep_transit || !have_pre_lvl || dl < 0 || dl >= num_loc_grids_table) {
        return false;
      }
      const int pre_l =
          static_cast<int>(store.pre_rebuild_level_[static_cast<std::size_t>(sb + s)]);
      const int dst_l = state.grids[static_cast<std::size_t>(dl)].level;
      if (max_lvl == min_lvl) {
        return (pre_l > min_lvl && min_lvl < MaximumRefinementLevel);
      }
      return (dst_l > min_lvl && pre_l > dst_l && dst_l < MaximumRefinementLevel);
    }
  };

  // Clears or tombstones special_id_to_slot_ entries belonging to [sb, +inf).
  // Caller must hold store.residency_mtx_.
  static void clear_special_slots_from_suffix_locked(RankParticleStore &store, int sb) noexcept {
    if (sb == 0) {
      store.special_id_to_slot_.clear();
    } else if (store.special_id_to_slot_.live_count > 0) {
      for (std::size_t i = 0; i < store.special_id_to_slot_.keys.size(); ++i) {
        if (store.special_id_to_slot_.is_live_at(i) && store.special_id_to_slot_.slots[i] >= sb) {
          store.special_id_to_slot_.tombstone_at(i);
        }
      }
    }
  }

  // Tallies per-destination-grid local counts and remote-send counts using either
  // the GPU warp-aggregated histogram kernel or the OpenMP host fallback.
  static void count_and_build_gpu_rebin_histogram(const RankParticleStore &store,
                                                  SubgridClassifyState &state, CommitCtx &ctx) {
    const int n_old = ctx.n_old;
    const int G = ctx.num_loc_grids_table;
    ctx.stayed_cnt = (state.stayed_cnt_precomputed >= 0) ? state.stayed_cnt_precomputed : 0;
    const bool need_sum_stayed = (state.stayed_cnt_precomputed < 0);
    ctx.remote_send_cnt = 0;
    ctx.held_transit_cnt = 0;
    ctx.loc_grid_counts.assign(static_cast<std::size_t>(G), 0);

#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
    if (ctx.use_gpu_index_pipeline) {
      // Zero-permute in-place collapse already tallied base-grid counts during classification.
      if (ctx.use_gpu_inplace_collapse) {
        if (static_cast<int>(state.inplace_base_grid_counts.size()) == G) {
          ctx.loc_grid_counts = state.inplace_base_grid_counts;
        }
        return;
      }
      // Consume async-fused classify -> histogram -> pinned D2H(gcnts) queued during
      // ClassifySubgridParticles with a single stream sync (already overlapped with host RH work).
      if (state.async_hist != nullptr && state.async_hist->active) {
#if defined(ENZO_GPU_GRAPHS)
        enzo::graph::sync_active_backend_if_dirty();
#endif
        auto &ah = *state.async_hist;
        ah.active = false;
        ah.cls_stage.reset();
        if (ah.G == G && (NumberOfProcessors == 1 || ctx.single_owner_commit)) {
          ctx.gpu_chunk_len = ah.chunk_len;
          ctx.gpu_b_eff = ah.b_eff;
          if (G == 1) {
            ctx.loc_grid_counts[0] = n_old;
          } else if (ah.hpack.has_value()) {
            std::memcpy(ctx.loc_grid_counts.data(), ah.hpack->host_ptr(ah.s_gcnts),
                        static_cast<std::size_t>(G) * sizeof(int));
            ctx.d_saved_gprocs = ah.d_saved_gprocs;
            ctx.gpu_bhist_slab = std::move(ah.bhist_slab);
            ah.bhist_slab.reset();
          }
          return;
        }
        ah.bhist_slab.reset();
        ah.hpack.reset();
      }
      if (n_old <= 0 || G <= 0) {
        return;
      }
      const int check_remote = (!ctx.keep_local_on_static && !ctx.single_owner_commit) ? 1 : 0;
      if (G == 1 && check_remote == 0) {
        ctx.loc_grid_counts[0] = n_old;
        ctx.gpu_chunk_len = n_old;
        ctx.gpu_b_eff = 1;
        return;
      }
      // Cap per-warp histogram footprint to <= 4 MiB while keeping 32-particle warp chunks.
      const int max_warps_cap =
          std::clamp(static_cast<int>((4ull * 1024ull * 1024ull) /
                                      (static_cast<std::size_t>(G) * sizeof(int))),
                     16, 512);
      const int max_warps = std::clamp((n_old + 255) / 256, 1, max_warps_cap);
      ctx.gpu_chunk_len = std::max(32, (((n_old + max_warps - 1) / max_warps) + 31) & ~31);
      ctx.gpu_b_eff = (n_old + ctx.gpu_chunk_len - 1) / ctx.gpu_chunk_len;

      ctx.h_gpu_grid_procs.resize(static_cast<std::size_t>(G));
      for (int gi = 0; gi < G; ++gi) {
        ctx.h_gpu_grid_procs[static_cast<std::size_t>(gi)] =
            state.grids[static_cast<std::size_t>(gi)].proc;
      }
      ctx.h_gpu_block_rem.assign(static_cast<std::size_t>(ctx.gpu_b_eff), 0);

      // Allocate persistent bhist slab (reused by Stage-A scatter) and upload grid proc table.
      const std::size_t bhist_bytes =
          static_cast<std::size_t>(ctx.gpu_b_eff) * static_cast<std::size_t>(G) * sizeof(int);
      ctx.gpu_bhist_slab.emplace(bhist_bytes);
      auto *d_bhist = ctx.gpu_bhist_slab->as<int>();

      ctx.gpu_hpack.emplace();
      auto &hpack = *ctx.gpu_hpack;
      const auto s_gprocs = hpack.reserve(ctx.h_gpu_grid_procs);
      const auto s_gcnts = hpack.reserve<int>(static_cast<std::size_t>(G));
      const auto s_brem = hpack.reserve<int>(static_cast<std::size_t>(ctx.gpu_b_eff));
      hpack.allocate();
      int *d_gprocs_mut = hpack.device_ptr(s_gprocs);
      const int *d_gprocs = d_gprocs_mut;
      ctx.d_saved_gprocs = d_gprocs;
      int *d_gcnts = hpack.device_ptr(s_gcnts);
      int *d_brem = hpack.device_ptr(s_brem);
      bool did_direct_hist = false;
#if defined(ENZO_GPU_GRAPHS)
      if (!enzo::target::unified_memory_compiled() && enzo::graph::graphs_enabled()) {
        std::size_t gp_bytes = 0u;
        const void *h_gp = nullptr;
        if (check_remote != 0) {
          hpack.copy_in(s_gprocs, ctx.h_gpu_grid_procs);
          h_gp = hpack.host_ptr(s_gprocs);
          gp_bytes = ctx.h_gpu_grid_procs.size() * sizeof(int);
        }
        did_direct_hist = enzo::sbc::runtime::try_launch_rebin_histogram_direct(
            d_gprocs_mut, h_gp, gp_bytes, ctx.gpu_b_eff, n_old, ctx.gpu_chunk_len, G, check_remote,
            MyProcessorNumber, static_cast<const int *>(state.d_dst_owned), d_gprocs, d_bhist,
            d_gcnts, d_brem, ctx.loc_grid_counts.data(),
            (check_remote != 0) ? ctx.h_gpu_block_rem.data() : nullptr);
      }
#endif
      if (!did_direct_hist) {
        hpack.copy_in(s_gprocs, ctx.h_gpu_grid_procs);
        hpack.zero_in(s_gcnts);
        hpack.zero_in(s_brem);
        hpack.upload(ctx.min_lvl, enzo::target::FieldGroupIndex::kCount);
        rebin_detail::launch_gpu_rebin_histogram(
            ctx.gpu_b_eff, n_old, ctx.gpu_chunk_len, G, check_remote, MyProcessorNumber,
            ctx.min_lvl, static_cast<const int *>(state.d_dst_owned), d_gprocs, d_bhist, d_gcnts,
            d_brem);
        hpack.download_into(s_gcnts, ctx.loc_grid_counts.data(), static_cast<std::size_t>(G),
                            ctx.min_lvl, enzo::target::FieldGroupIndex::kCount);
      }
      if (check_remote != 0) {
        if (!did_direct_hist) {
          hpack.download_into(s_brem, ctx.h_gpu_block_rem.data(),
                              static_cast<std::size_t>(ctx.gpu_b_eff), ctx.min_lvl,
                              enzo::target::FieldGroupIndex::kCount);
        }
        for (int b = 0; b < ctx.gpu_b_eff; ++b) {
          ctx.remote_send_cnt += ctx.h_gpu_block_rem[static_cast<std::size_t>(b)];
        }
      }
      return;
    }
#endif

    // Host fallback: tally per-grid local counts, held transit particles, and off-rank sends.
    const int *dst_arr = state.dst_loc_idx.data();
    const std::uint8_t *st_arr =
        state.stayed_in_grid.empty() ? nullptr : state.stayed_in_grid.data();
    int stayed_cnt = ctx.stayed_cnt;
    int remote_send_cnt = 0;
    int held_transit_cnt = 0;
#ifdef _OPENMP
    const int cnt_nt = enzo_omp::max_threads();
    if (n_old >= 16384 && G > 0 && cnt_nt > 1 && !omp_in_parallel()) {
      ctx.saved_tl_counts.assign(static_cast<std::size_t>(cnt_nt) * static_cast<std::size_t>(G), 0);
      int actual_nt = 1;
#pragma omp parallel num_threads(cnt_nt) \
    reduction(+ : stayed_cnt, remote_send_cnt, held_transit_cnt)
      {
        const int tid = omp_get_thread_num();
        const int nt = omp_get_num_threads();
        if (tid == 0) {
          actual_nt = nt;
        }
        int *my_cnt = ctx.saved_tl_counts.data() +
                      static_cast<std::size_t>(tid) * static_cast<std::size_t>(G);
        const int beg = static_cast<int>((static_cast<std::int64_t>(n_old) * tid) / nt);
        const int end = static_cast<int>((static_cast<std::int64_t>(n_old) * (tid + 1)) / nt);
        for (int s = beg; s < end; ++s) {
          if (need_sum_stayed && st_arr != nullptr) {
            stayed_cnt += static_cast<int>(st_arr[s]);
          }
          const int dl = dst_arr[s];
          // Distinguish owned local grids, held deep-transit particles, and off-rank sends.
          if (dl >= 0 && dl < G) {
            if (NumberOfProcessors > 1 &&
                state.grids[static_cast<std::size_t>(dl)].proc != MyProcessorNumber) {
              if (ctx.should_hold_locally(store, state, s, dl)) {
                if (!ctx.keep_local_on_static) {
                  ++held_transit_cnt;
                }
                ++my_cnt[dl];
              } else {
                ++remote_send_cnt;
              }
            } else {
              ++my_cnt[dl];
            }
          }
        }
      }
      // Reduce per-thread histograms into loc_grid_counts; serial fallback for small suffixes.
      ctx.saved_tl_nt = actual_nt;
      for (int t = 0; t < actual_nt; ++t) {
        const int *my_cnt =
            ctx.saved_tl_counts.data() + static_cast<std::size_t>(t) * static_cast<std::size_t>(G);
        for (int g = 0; g < G; ++g) {
          ctx.loc_grid_counts[static_cast<std::size_t>(g)] += my_cnt[g];
        }
      }
    } else
#endif
    {
      for (int s = 0; s < n_old; ++s) {
        if (need_sum_stayed && st_arr != nullptr) {
          stayed_cnt += static_cast<int>(st_arr[s]);
        }
        const int dl = dst_arr[s];
        if (dl >= 0 && dl < G) {
          if (NumberOfProcessors > 1 &&
              state.grids[static_cast<std::size_t>(dl)].proc != MyProcessorNumber) {
            if (ctx.should_hold_locally(store, state, s, dl)) {
              if (!ctx.keep_local_on_static) {
                ++held_transit_cnt;
              }
              ++ctx.loc_grid_counts[static_cast<std::size_t>(dl)];
            } else {
              ++remote_send_cnt;
            }
          } else {
            ++ctx.loc_grid_counts[static_cast<std::size_t>(dl)];
          }
        }
      }
    }
    ctx.stayed_cnt = stayed_cnt;
    ctx.remote_send_cnt = remote_send_cnt;
    ctx.held_transit_cnt = held_transit_cnt;
  }

  // Packs off-rank particles on device (or host fallback) and exchanges them in
  // one deterministic SparseExchangeNBX hop ordered by ascending source rank.
  static void exchange_remote_particles_nbx([[maybe_unused]] const RankParticleStore &store,
                                            [[maybe_unused]] const SubgridClassifyState &state,
                                            [[maybe_unused]] CommitCtx &ctx) {
#ifdef USE_MPI
    if (ctx.keep_local_on_static || ctx.single_owner_commit) {
      return;
    }
    ctx.did_particle_nbx = true;
    ctx.did_special_nbx = true;
    const int ndim = ctx.ndim;
    const int nattr = ctx.nattr;
    const int sb = ctx.sb;
    const int n_old = ctx.n_old;
    const int G = ctx.num_loc_grids_table;

#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
    // Fast direct GPU-to-GPU ParticleWirePOD exchange over NVLink/NVSwitch IPC / CUDA-aware MPI
    // for P >= 2 GPUs: eliminates full ParticleWirePOD D2H, host peer-map bucketing, CPU
    // SparseExchangeNBX, and H2D re-upload when all ranks execute the GPU index pipeline.
    if (NumberOfProcessors >= 2 && enzo::target::gpu_active() &&
        !enzo::target::unified_memory_compiled()) {
      auto &gipc = enzo::mpi::NodeGpuIpcP2P::get(enzo::mpi::GpuIpcChannelId::kDefault);
      static const bool kEnableGpuDirectWire = []() {
        const char *e = std::getenv("ENZO_REBIN_GPU_DIRECT_WIRE");
        return (e == nullptr || e[0] == '\0' || e[0] != '0');
      }();
      const bool ipc_ready = gipc.ensure_initialized();
      bool peers_ok = ipc_ready;
      if (peers_ok && !gipc.mpi_cuda_active()) {
        for (int p = 0; p < NumberOfProcessors; ++p) {
          if (p != MyProcessorNumber && !gipc.is_intra_node_peer(p)) {
            peers_ok = false;
            break;
          }
        }
      }
      const bool loc_gpu_direct = (kEnableGpuDirectWire && ctx.use_gpu_index_pipeline && peers_ok);
      int loc_n_rem = 0;
      std::vector<int> h_rem_offs;
      if (loc_gpu_direct && ctx.remote_send_cnt > 0) {
        h_rem_offs.assign(static_cast<std::size_t>(ctx.gpu_b_eff) + 1u, 0);
        for (int b = 0; b < ctx.gpu_b_eff; ++b) {
          h_rem_offs[static_cast<std::size_t>(b) + 1u] =
              h_rem_offs[static_cast<std::size_t>(b)] +
              ctx.h_gpu_block_rem[static_cast<std::size_t>(b)];
        }
        loc_n_rem = h_rem_offs.back();
      }
      if (NumberOfProcessors == 2) {
        const int peer = 1 - MyProcessorNumber;
        int send_hdr[2] = {loc_gpu_direct ? 1 : 0, loc_n_rem};
        int recv_hdr[2] = {0, 0};
        MPI_Sendrecv(send_hdr, 2, MPI_INT, peer, enzo::mpi::Tag::kParticleRebinNbx, recv_hdr, 2,
                     MPI_INT, peer, enzo::mpi::Tag::kParticleRebinNbx, MPI_COMM_WORLD,
                     MPI_STATUS_IGNORE);
        if (send_hdr[0] != 0 && recv_hdr[0] != 0) {
          const int n_rem = loc_n_rem;
          const int n_recv = recv_hdr[1];
          if (n_rem == 0 && n_recv == 0) {
            ctx.did_particle_nbx = false;
            ctx.did_special_nbx = false;
            return;
          }
          enzo::mpi::SendRecvSlabPair<ParticleWirePOD> send_slab(
              static_cast<std::size_t>(n_rem), /*on_dev=*/true, /*device_only=*/true);
          if (n_rem > 0) {
            constexpr int kMaxSpecIds = 4096;
            std::vector<int> h_grid_lvls(static_cast<std::size_t>(G));
            for (int gi = 0; gi < G; ++gi) {
              h_grid_lvls[static_cast<std::size_t>(gi)] =
                  state.grids[static_cast<std::size_t>(gi)].level;
            }
            enzo::staging::StagingPack rpack;
            const auto s_roffs = rpack.reserve(h_rem_offs);
            const auto s_gprocs = rpack.reserve(ctx.h_gpu_grid_procs);
            const auto s_glvls = rpack.reserve(h_grid_lvls);
            const auto s_scnt = rpack.reserve<int>(1u);
            const auto s_sids = rpack.reserve<PINT>(static_cast<std::size_t>(kMaxSpecIds));
            rpack.allocate();
            rpack.copy_in(s_roffs, h_rem_offs);
            rpack.copy_in(s_gprocs, ctx.h_gpu_grid_procs);
            rpack.copy_in(s_glvls, h_grid_lvls);
            const int zero_cnt = 0;
            rpack.copy_in(s_scnt, &zero_cnt, 1u);
            rpack.upload(ctx.min_lvl, enzo::target::FieldGroupIndex::kCount);

            DeviceParticleChannels ch;
            for (int d = 0; d < 3; ++d) {
              ch.pos[d] =
                  (d < ndim && store.d_pos_[d] != nullptr) ? (store.d_pos_[d] + sb) : nullptr;
              ch.vel[d] =
                  (d < ndim && store.d_vel_[d] != nullptr) ? (store.d_vel_[d] + sb) : nullptr;
            }
            ch.mass = store.d_mass_ + sb;
            ch.id = store.d_id_ + sb;
            ch.type = store.d_type_ + sb;
            for (int a = 0; a < nattr; ++a) {
              ch.attr[a] = (store.d_attr_[a] != nullptr) ? (store.d_attr_[a] + sb) : nullptr;
            }
            rebin_detail::launch_gpu_pack_remote_wire(
                ctx.gpu_b_eff, ctx.gpu_chunk_len, n_old, G, MyProcessorNumber, NumberOfProcessors,
                ndim, nattr, state.do_morton_sort ? 1 : 0, ctx.min_lvl, rpack.device_ptr(s_roffs),
                rpack.device_ptr(s_gprocs), rpack.device_ptr(s_glvls), nullptr,
                send_slab.device_ptr(), static_cast<const int *>(state.d_dst_owned),
                static_cast<const Real *>(state.d_mass_scale_owned),
                state.do_morton_sort ? static_cast<const std::uint32_t *>(state.d_morton_owned)
                                     : nullptr,
                ch, rpack.device_ptr(s_scnt), rpack.device_ptr(s_sids), kMaxSpecIds);

            int spec_cnt = 0;
            rpack.download_into(s_scnt, &spec_cnt, 1u, ctx.min_lvl,
                                enzo::target::FieldGroupIndex::kCount);
            if (spec_cnt > 0 && spec_cnt <= kMaxSpecIds) {
              std::vector<PINT> h_sids(static_cast<std::size_t>(spec_cnt));
              rpack.download_into(s_sids, h_sids.data(), static_cast<std::size_t>(spec_cnt),
                                  ctx.min_lvl, enzo::target::FieldGroupIndex::kCount);
              ctx.outgoing_special_to_proc.reserve(ctx.outgoing_special_to_proc.size() +
                                                   static_cast<std::size_t>(spec_cnt));
              for (int si = 0; si < spec_cnt; ++si) {
                ctx.outgoing_special_to_proc.emplace_back(h_sids[static_cast<std::size_t>(si)],
                                                          peer);
              }
            } else if (spec_cnt > kMaxSpecIds) {
              std::vector<ParticleWirePOD> h_tmp(static_cast<std::size_t>(n_rem));
              enzo::device_pool::memcpy_d2h(h_tmp.data(), send_slab.device_ptr(),
                                            static_cast<std::size_t>(n_rem) *
                                                sizeof(ParticleWirePOD),
                                            ctx.min_lvl, enzo::target::FieldGroupIndex::kParticles);
              for (const ParticleWirePOD &w : h_tmp) {
                if (w.id >= 0 && w.id != INT_UNDEFINED &&
                    is_special_indexed_particle_type(w.type)) {
                  ctx.outgoing_special_to_proc.emplace_back(w.id, peer);
                }
              }
            }
          }
          if (n_recv > 0) {
            ctx.gpu_recv_wire_slab = enzo::mpi::SendRecvSlab::alloc_device(
                static_cast<std::size_t>(n_recv) * sizeof(ParticleWirePOD));
          }
          std::vector<enzo::mpi::GpuIpcPeerSpan> send_spans;
          std::vector<enzo::mpi::GpuIpcPeerSpan> recv_spans;
          if (n_rem > 0) {
            send_spans.push_back({peer, 0u, static_cast<std::size_t>(n_rem)});
          }
          if (n_recv > 0) {
            recv_spans.push_back({peer, 0u, static_cast<std::size_t>(n_recv)});
          }
          gipc.exchange_device_spans_bulk(send_spans, send_slab.device_ptr(), recv_spans,
                                          ctx.gpu_recv_wire_slab.data(), sizeof(ParticleWirePOD));
          if (n_recv > 0) {
            ctx.gpu_recv_dst_loc_idx.resize(static_cast<std::size_t>(n_recv));
            enzo::device_pool::ScopedStagingBuffer dst_stage(static_cast<std::size_t>(n_recv) *
                                                             sizeof(int));
            rebin_detail::launch_gpu_extract_wire_dst_idx(
                n_recv, ctx.gpu_recv_wire_slab.as<const ParticleWirePOD>(),
                reinterpret_cast<int *>(dst_stage.device()));
            dst_stage.download(static_cast<std::size_t>(n_recv) * sizeof(int), ctx.min_lvl,
                               enzo::target::FieldGroupIndex::kCount);
            std::memcpy(ctx.gpu_recv_dst_loc_idx.data(), dst_stage.host(),
                        static_cast<std::size_t>(n_recv) * sizeof(int));
          }
          return;
        }
      } else {
        // General P >= 3 direct GPU-to-GPU ParticleWirePOD exchange: fold loc_n_rem into the
        // single compatibility Allreduce so zero-migration commits return immediately with
        // did_special_nbx = false (skipping MPI_Alltoall and downstream star/chem MPI barriers).
        int loc_chk[2] = {loc_gpu_direct ? 0 : 1, loc_n_rem};
        int glb_chk[2] = {0, 0};
        MPI_Allreduce(loc_chk, glb_chk, 2, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
        if (glb_chk[0] == 0) {
          if (glb_chk[1] == 0) {
            ctx.did_particle_nbx = false;
            ctx.did_special_nbx = false;
            return;
          }
          const int P = NumberOfProcessors;
          const int n_rem = loc_n_rem;
          std::vector<int> peer_send_cnt(static_cast<std::size_t>(P), 0);
          std::vector<int> peer_recv_cnt(static_cast<std::size_t>(P), 0);
          enzo::mpi::SendRecvSlabPair<ParticleWirePOD> unsorted_slab(
              static_cast<std::size_t>(n_rem), /*on_dev=*/true, /*device_only=*/true);
          enzo::mpi::SendRecvSlabPair<ParticleWirePOD> sorted_slab;
          const ParticleWirePOD *d_send_wire = unsorted_slab.device_ptr();
          std::vector<int> peer_send_off(static_cast<std::size_t>(P) + 1u, 0);
          if (n_rem > 0) {
            constexpr int kMaxSpecIds = 4096;
            std::vector<int> h_grid_lvls(static_cast<std::size_t>(G));
            for (int gi = 0; gi < G; ++gi) {
              h_grid_lvls[static_cast<std::size_t>(gi)] =
                  state.grids[static_cast<std::size_t>(gi)].level;
            }
            enzo::staging::StagingPack rpack;
            const auto s_roffs = rpack.reserve(h_rem_offs);
            const auto s_gprocs = rpack.reserve(ctx.h_gpu_grid_procs);
            const auto s_glvls = rpack.reserve(h_grid_lvls);
            const auto s_rprocs = rpack.reserve<int>(static_cast<std::size_t>(n_rem));
            const auto s_pcnts = rpack.reserve<int>(static_cast<std::size_t>(P));
            const auto s_scnt = rpack.reserve<int>(1u);
            const auto s_sids = rpack.reserve<PINT>(static_cast<std::size_t>(kMaxSpecIds));
            const auto s_sprocs = rpack.reserve<int>(static_cast<std::size_t>(kMaxSpecIds));
            rpack.allocate();
            rpack.copy_in(s_roffs, h_rem_offs);
            rpack.copy_in(s_gprocs, ctx.h_gpu_grid_procs);
            rpack.copy_in(s_glvls, h_grid_lvls);
            rpack.copy_in(s_pcnts, peer_send_cnt);
            const int zero_cnt = 0;
            rpack.copy_in(s_scnt, &zero_cnt, 1u);
            rpack.upload(ctx.min_lvl, enzo::target::FieldGroupIndex::kCount);

            DeviceParticleChannels ch;
            for (int d = 0; d < 3; ++d) {
              ch.pos[d] =
                  (d < ndim && store.d_pos_[d] != nullptr) ? (store.d_pos_[d] + sb) : nullptr;
              ch.vel[d] =
                  (d < ndim && store.d_vel_[d] != nullptr) ? (store.d_vel_[d] + sb) : nullptr;
            }
            ch.mass = store.d_mass_ + sb;
            ch.id = store.d_id_ + sb;
            ch.type = store.d_type_ + sb;
            for (int a = 0; a < nattr; ++a) {
              ch.attr[a] = (store.d_attr_[a] != nullptr) ? (store.d_attr_[a] + sb) : nullptr;
            }
            rebin_detail::launch_gpu_pack_remote_wire(
                ctx.gpu_b_eff, ctx.gpu_chunk_len, n_old, G, MyProcessorNumber, P, ndim, nattr,
                state.do_morton_sort ? 1 : 0, ctx.min_lvl, rpack.device_ptr(s_roffs),
                rpack.device_ptr(s_gprocs), rpack.device_ptr(s_glvls), rpack.device_ptr(s_rprocs),
                unsorted_slab.device_ptr(), static_cast<const int *>(state.d_dst_owned),
                static_cast<const Real *>(state.d_mass_scale_owned),
                state.do_morton_sort ? static_cast<const std::uint32_t *>(state.d_morton_owned)
                                     : nullptr,
                ch, rpack.device_ptr(s_scnt), rpack.device_ptr(s_sids), kMaxSpecIds,
                rpack.device_ptr(s_sprocs));

            rebin_detail::launch_gpu_count_wire_peers(n_rem, P, rpack.device_ptr(s_rprocs),
                                                      rpack.device_ptr(s_pcnts));

            int spec_cnt = 0;
            rpack.download_into(s_pcnts, peer_send_cnt.data(), static_cast<std::size_t>(P),
                                ctx.min_lvl, enzo::target::FieldGroupIndex::kCount);
            rpack.download_into(s_scnt, &spec_cnt, 1u, ctx.min_lvl,
                                enzo::target::FieldGroupIndex::kCount);
            peer_send_cnt[static_cast<std::size_t>(MyProcessorNumber)] = 0;
            if (spec_cnt > 0 && spec_cnt <= kMaxSpecIds) {
              std::vector<PINT> h_sids(static_cast<std::size_t>(spec_cnt));
              std::vector<int> h_sprocs(static_cast<std::size_t>(spec_cnt));
              rpack.download_into(s_sids, h_sids.data(), static_cast<std::size_t>(spec_cnt),
                                  ctx.min_lvl, enzo::target::FieldGroupIndex::kCount);
              rpack.download_into(s_sprocs, h_sprocs.data(), static_cast<std::size_t>(spec_cnt),
                                  ctx.min_lvl, enzo::target::FieldGroupIndex::kCount);
              ctx.outgoing_special_to_proc.reserve(ctx.outgoing_special_to_proc.size() +
                                                   static_cast<std::size_t>(spec_cnt));
              for (int si = 0; si < spec_cnt; ++si) {
                ctx.outgoing_special_to_proc.emplace_back(h_sids[static_cast<std::size_t>(si)],
                                                          h_sprocs[static_cast<std::size_t>(si)]);
              }
            } else if (spec_cnt > kMaxSpecIds) {
              std::vector<ParticleWirePOD> h_tmp(static_cast<std::size_t>(n_rem));
              std::vector<int> h_rp(static_cast<std::size_t>(n_rem));
              enzo::device_pool::memcpy_d2h(h_tmp.data(), unsorted_slab.device_ptr(),
                                            static_cast<std::size_t>(n_rem) *
                                                sizeof(ParticleWirePOD),
                                            ctx.min_lvl, enzo::target::FieldGroupIndex::kParticles);
              rpack.download_into(s_rprocs, h_rp.data(), static_cast<std::size_t>(n_rem),
                                  ctx.min_lvl, enzo::target::FieldGroupIndex::kCount);
              for (int r = 0; r < n_rem; ++r) {
                const ParticleWirePOD &w = h_tmp[static_cast<std::size_t>(r)];
                if (w.id >= 0 && w.id != INT_UNDEFINED &&
                    is_special_indexed_particle_type(w.type)) {
                  ctx.outgoing_special_to_proc.emplace_back(w.id, h_rp[static_cast<std::size_t>(r)]);
                }
              }
            }

            int non_empty_peers = 0;
            for (int p = 0; p < P; ++p) {
              peer_send_off[static_cast<std::size_t>(p) + 1u] =
                  peer_send_off[static_cast<std::size_t>(p)] +
                  peer_send_cnt[static_cast<std::size_t>(p)];
              if (peer_send_cnt[static_cast<std::size_t>(p)] > 0) {
                ++non_empty_peers;
              }
            }
            if (non_empty_peers > 1) {
              sorted_slab = enzo::mpi::SendRecvSlabPair<ParticleWirePOD>(
                  static_cast<std::size_t>(n_rem), /*on_dev=*/true, /*device_only=*/true);
              rpack.copy_in(s_pcnts, peer_send_off.data(), static_cast<std::size_t>(P));
              rpack.upload_slice(s_pcnts, ctx.min_lvl, enzo::target::FieldGroupIndex::kCount);
              rebin_detail::launch_gpu_bucket_wire_by_peer(
                  n_rem, P, rpack.device_ptr(s_rprocs), unsorted_slab.device_ptr(),
                  sorted_slab.device_ptr(), rpack.device_ptr(s_pcnts));
              d_send_wire = sorted_slab.device_ptr();
            }
          }

          // Fold special/star-migration flag into the peer count Alltoall so pure DM/passive
          // migrations skip RankStarTable and RankStarChemicalTable MPI collectives completely.
          const int my_has_special = ctx.outgoing_special_to_proc.empty() ? 0 : 1;
          std::vector<int> send_meta2(static_cast<std::size_t>(P) * 2u, 0);
          std::vector<int> recv_meta2(static_cast<std::size_t>(P) * 2u, 0);
          for (int p = 0; p < P; ++p) {
            send_meta2[static_cast<std::size_t>(p) * 2u + 0u] =
                peer_send_cnt[static_cast<std::size_t>(p)];
            send_meta2[static_cast<std::size_t>(p) * 2u + 1u] = my_has_special;
          }
          MPI_Alltoall(send_meta2.data(), 2, MPI_INT, recv_meta2.data(), 2, MPI_INT,
                       MPI_COMM_WORLD);
          int any_special_global = my_has_special;
          std::vector<int> peer_recv_off(static_cast<std::size_t>(P) + 1u, 0);
          for (int p = 0; p < P; ++p) {
            if (recv_meta2[static_cast<std::size_t>(p) * 2u + 1u] != 0) {
              any_special_global = 1;
            }
            peer_recv_cnt[static_cast<std::size_t>(p)] =
                (p == MyProcessorNumber) ? 0 : recv_meta2[static_cast<std::size_t>(p) * 2u + 0u];
            peer_recv_off[static_cast<std::size_t>(p) + 1u] =
                peer_recv_off[static_cast<std::size_t>(p)] +
                peer_recv_cnt[static_cast<std::size_t>(p)];
          }
          ctx.did_special_nbx = (any_special_global != 0);
          const int total_recv = peer_recv_off[static_cast<std::size_t>(P)];
          if (n_rem == 0 && total_recv == 0) {
            return;
          }
          if (total_recv > 0) {
            ctx.gpu_recv_wire_slab = enzo::mpi::SendRecvSlab::alloc_device(
                static_cast<std::size_t>(total_recv) * sizeof(ParticleWirePOD));
          }
          std::vector<enzo::mpi::GpuIpcPeerSpan> send_spans;
          std::vector<enzo::mpi::GpuIpcPeerSpan> recv_spans;
          for (int p = 0; p < P; ++p) {
            if (p == MyProcessorNumber) {
              continue;
            }
            if (peer_send_cnt[static_cast<std::size_t>(p)] > 0) {
              send_spans.push_back(
                  {p, static_cast<std::size_t>(peer_send_off[static_cast<std::size_t>(p)]),
                   static_cast<std::size_t>(peer_send_cnt[static_cast<std::size_t>(p)])});
            }
            if (peer_recv_cnt[static_cast<std::size_t>(p)] > 0) {
              recv_spans.push_back(
                  {p, static_cast<std::size_t>(peer_recv_off[static_cast<std::size_t>(p)]),
                   static_cast<std::size_t>(peer_recv_cnt[static_cast<std::size_t>(p)])});
            }
          }
          gipc.exchange_device_spans_bulk(send_spans, d_send_wire, recv_spans,
                                          ctx.gpu_recv_wire_slab.data(), sizeof(ParticleWirePOD));
          if (total_recv > 0) {
            ctx.gpu_recv_dst_loc_idx.resize(static_cast<std::size_t>(total_recv));
            enzo::device_pool::ScopedStagingBuffer dst_stage(
                static_cast<std::size_t>(total_recv) * sizeof(int));
            rebin_detail::launch_gpu_extract_wire_dst_idx(
                total_recv, ctx.gpu_recv_wire_slab.as<const ParticleWirePOD>(),
                reinterpret_cast<int *>(dst_stage.device()));
            dst_stage.download(static_cast<std::size_t>(total_recv) * sizeof(int), ctx.min_lvl,
                               enzo::target::FieldGroupIndex::kCount);
            std::memcpy(ctx.gpu_recv_dst_loc_idx.data(), dst_stage.host(),
                        static_cast<std::size_t>(total_recv) * sizeof(int));
          }
          return;
        }
      }
    }
#endif

    std::map<int, std::vector<ParticleWirePOD>> peer_sends;
    if (ctx.remote_send_cnt > 0) {
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
      // Path A (GPU index pipeline): pack outbound wire records directly on device by warp chunk.
      if (ctx.use_gpu_index_pipeline) {
        std::vector<int> h_rem_offs(static_cast<std::size_t>(ctx.gpu_b_eff) + 1u, 0);
        for (int b = 0; b < ctx.gpu_b_eff; ++b) {
          h_rem_offs[static_cast<std::size_t>(b) + 1u] =
              h_rem_offs[static_cast<std::size_t>(b)] +
              ctx.h_gpu_block_rem[static_cast<std::size_t>(b)];
        }
        const int n_rem = h_rem_offs.back();
        if (n_rem > 0) {
          std::vector<int> h_grid_lvls(static_cast<std::size_t>(G));
          for (int gi = 0; gi < G; ++gi) {
            h_grid_lvls[static_cast<std::size_t>(gi)] =
                state.grids[static_cast<std::size_t>(gi)].level;
          }
          enzo::staging::StagingPack rpack;
          const auto s_roffs = rpack.reserve(h_rem_offs);
          const auto s_gprocs = rpack.reserve(ctx.h_gpu_grid_procs);
          const auto s_glvls = rpack.reserve(h_grid_lvls);
          const auto s_rprocs = rpack.reserve<int>(static_cast<std::size_t>(n_rem));
          rpack.allocate();
          rpack.copy_in(s_roffs, h_rem_offs);
          rpack.copy_in(s_gprocs, ctx.h_gpu_grid_procs);
          rpack.copy_in(s_glvls, h_grid_lvls);
          rpack.upload(ctx.min_lvl, enzo::target::FieldGroupIndex::kCount);

          // Bind suffix-shifted device SoA channels and pack outbound wire slab on GPU.
          enzo::mpi::SendRecvSlabPair<ParticleWirePOD> send_slab(static_cast<std::size_t>(n_rem),
                                                                 true);
          DeviceParticleChannels ch;
          for (int d = 0; d < 3; ++d) {
            ch.pos[d] = (d < ndim && store.d_pos_[d] != nullptr) ? (store.d_pos_[d] + sb) : nullptr;
            ch.vel[d] = (d < ndim && store.d_vel_[d] != nullptr) ? (store.d_vel_[d] + sb) : nullptr;
          }
          ch.mass = store.d_mass_ + sb;
          ch.id = store.d_id_ + sb;
          ch.type = store.d_type_ + sb;
          for (int a = 0; a < nattr; ++a) {
            ch.attr[a] = (store.d_attr_[a] != nullptr) ? (store.d_attr_[a] + sb) : nullptr;
          }
          rebin_detail::launch_gpu_pack_remote_wire(
              ctx.gpu_b_eff, ctx.gpu_chunk_len, n_old, G, MyProcessorNumber, NumberOfProcessors,
              ndim, nattr, state.do_morton_sort ? 1 : 0, ctx.min_lvl, rpack.device_ptr(s_roffs),
              rpack.device_ptr(s_gprocs), rpack.device_ptr(s_glvls), rpack.device_ptr(s_rprocs),
              send_slab.device_ptr(), static_cast<const int *>(state.d_dst_owned),
              static_cast<const Real *>(state.d_mass_scale_owned),
              state.do_morton_sort ? static_cast<const std::uint32_t *>(state.d_morton_owned)
                                   : nullptr,
              ch);

          // Download packed wire structs and bucket them by destination MPI rank.
          send_slab.sync_d2h(ctx.min_lvl, enzo::target::FieldGroupIndex::kParticles);
          std::vector<int> h_rem_procs(static_cast<std::size_t>(n_rem), 0);
          rpack.download_into(s_rprocs, h_rem_procs.data(), static_cast<std::size_t>(n_rem),
                              ctx.min_lvl, enzo::target::FieldGroupIndex::kCount);
          const ParticleWirePOD *h_wire =
              (send_slab.host_ptr() != nullptr) ? send_slab.host_ptr() : send_slab.device_ptr();
          for (int r = 0; r < n_rem; ++r) {
            peer_sends[h_rem_procs[static_cast<std::size_t>(r)]].push_back(h_wire[r]);
          }
        }
      } else
#endif
        // Path B (device fallback): gather off-rank slot list on host and pack wire on GPU.
        if (state.ran_on_device && !enzo::target::unified_memory_compiled()) {
          std::vector<int> h_rem_slots;
          std::vector<int> h_rem_procs;
          h_rem_slots.reserve(static_cast<std::size_t>(ctx.remote_send_cnt));
          h_rem_procs.reserve(static_cast<std::size_t>(ctx.remote_send_cnt));
          for (int s = 0; s < n_old; ++s) {
            const int dl = state.dst_loc_idx[static_cast<std::size_t>(s)];
            if (dl < 0 || dl >= G || ctx.should_hold_locally(store, state, s, dl)) {
              continue;
            }
            const int dst_p = state.grids[static_cast<std::size_t>(dl)].proc;
            if (dst_p != MyProcessorNumber && dst_p >= 0 && dst_p < NumberOfProcessors) {
              h_rem_slots.push_back(s);
              h_rem_procs.push_back(dst_p);
            }
          }
          const int n_rem = static_cast<int>(h_rem_slots.size());
          if (n_rem > 0) {
            const std::size_t idx_bytes = static_cast<std::size_t>(n_rem) * sizeof(int);
            enzo::device_pool::ScopedStagingBuffer idx_stage(idx_bytes);
            std::memcpy(idx_stage.host(), h_rem_slots.data(), idx_bytes);
            idx_stage.upload(idx_bytes, ctx.min_lvl, enzo::target::FieldGroupIndex::kParticles);
            const auto *d_rem_slots = reinterpret_cast<const int *>(idx_stage.device());

            enzo::mpi::SendRecvSlabPair<ParticleWirePOD> send_slab(static_cast<std::size_t>(n_rem),
                                                                   true);
            ParticleWirePOD *d_wire = send_slab.device_ptr();
            DeviceParticleChannels pack_ch{};
            for (int d = 0; d < 3; ++d) {
              pack_ch.pos[d] = store.d_pos_[d];
              pack_ch.vel[d] = store.d_vel_[d];
            }
            pack_ch.mass = store.d_mass_;
            pack_ch.id = store.d_id_;
            pack_ch.type = store.d_type_;
            for (int a = 0; a < MAX_NUMBER_OF_PARTICLE_ATTRIBUTES; ++a) {
              pack_ch.attr[a] = store.d_attr_[a];
            }
            rebin_detail::launch_gpu_pack_remote_wire_by_slots(
                n_rem, ndim, nattr, sb, d_rem_slots, d_wire,
                static_cast<const Real *>(state.d_mass_scale_owned), pack_ch);
            // Download device-packed channels and attach host-side routing metadata.
            send_slab.sync_d2h(ctx.min_lvl, enzo::target::FieldGroupIndex::kParticles);
            const ParticleWirePOD *h_wire =
                (send_slab.host_ptr() != nullptr) ? send_slab.host_ptr() : send_slab.device_ptr();
            const bool host_scale_mass = (state.d_mass_scale_owned == nullptr);
            for (int r = 0; r < n_rem; ++r) {
              const int s = h_rem_slots[static_cast<std::size_t>(r)];
              ParticleWirePOD w = h_wire[r];
              if (host_scale_mass) {
                w.mass *= state.mass_scale[static_cast<std::size_t>(s)];
              }
              w.dst_loc_idx = state.dst_loc_idx[static_cast<std::size_t>(s)];
              w.morton_key =
                  state.do_morton_sort ? state.morton_key[static_cast<std::size_t>(s)] : 0u;
              w.pre_rebuild_level =
                  ctx.have_pre_lvl ? static_cast<std::int32_t>(
                                         store.pre_rebuild_level_[static_cast<std::size_t>(sb + s)])
                                   : state.grids[static_cast<std::size_t>(w.dst_loc_idx)].level;
              peer_sends[h_rem_procs[static_cast<std::size_t>(r)]].push_back(w);
            }
          }
        } else {
          // Path C (host / unified-memory fallback): pack off-rank particles directly on host.
          for (int s = 0; s < n_old; ++s) {
            const int dl = state.dst_loc_idx[static_cast<std::size_t>(s)];
            if (dl < 0 || dl >= G || ctx.should_hold_locally(store, state, s, dl)) {
              continue;
            }
            const int dst_p = state.grids[static_cast<std::size_t>(dl)].proc;
            if (dst_p == MyProcessorNumber || dst_p < 0 || dst_p >= NumberOfProcessors) {
              continue;
            }
            const int p = sb + s;
            ParticleWirePOD w{};
            for (int d = 0; d < 3 && d < ndim; ++d) {
              w.pos[d] = store.h_pos_[d][p];
              w.vel[d] = store.h_vel_[d][p];
            }
            for (int a = 0; a < nattr; ++a) {
              w.attr[a] = store.h_attr_[a][p];
            }
            w.mass = store.h_mass_[p] * state.mass_scale[static_cast<std::size_t>(s)];
            w.id = store.h_id_[p];
            w.type = store.h_type_[p];
            w.dst_loc_idx = dl;
            w.morton_key =
                state.do_morton_sort ? state.morton_key[static_cast<std::size_t>(s)] : 0u;
            w.pre_rebuild_level = ctx.have_pre_lvl
                                      ? static_cast<std::int32_t>(store.pre_rebuild_level_[p])
                                      : state.grids[static_cast<std::size_t>(dl)].level;
            peer_sends[dst_p].push_back(w);
          }
        }
    }

    // Track outgoing special particles and flatten receives in ascending src_rank order.
    for (const auto &kv : peer_sends) {
      const int dst_proc = kv.first;
      for (const ParticleWirePOD &w : kv.second) {
        if (w.id >= 0 && w.id != INT_UNDEFINED && is_special_indexed_particle_type(w.type)) {
          ctx.outgoing_special_to_proc.emplace_back(w.id, dst_proc);
        }
      }
    }
    std::map<int, std::vector<ParticleWirePOD>> recv_by_src;
    enzo::mpi::SparseExchangeNBX<ParticleWirePOD>(
        peer_sends, enzo::mpi::Tag::kParticleRebinNbx, MPI_COMM_WORLD,
        [&](int src_rank, const ParticleWirePOD *data, std::size_t count) {
          auto &vec = recv_by_src[src_rank];
          vec.insert(vec.end(), data, data + count);
        });
    std::size_t total_recv = 0;
    for (const auto &kv : recv_by_src) {
      total_recv += kv.second.size();
    }
    ctx.recv_wire.reserve(total_recv);
    for (const auto &kv : recv_by_src) {
      ctx.recv_wire.insert(ctx.recv_wire.end(), kv.second.begin(), kv.second.end());
    }
#endif  // USE_MPI
  }

  // Runs the pure-SPMD GPU index pipeline (in-place collapse, identity fast path,
  // or Stage-A + Morton radix sort + fused gather permute + sparse non-DM sync).
  static void run_gpu_index_pipeline_commit(RankParticleStore &store, SubgridClassifyState &state,
                                            CommitCtx &ctx, int prefix_grids,
                                            int suffix_store_grids, int n_new_suffix, int n_recv,
                                            const std::vector<int> &loc_only_grid_counts,
                                            const std::vector<int> &loc_to_new_store_grid,
                                            const std::vector<GridParticleGeomPOD> &suffix_geom,
                                            const std::vector<int> &suffix_max_adim,
                                            const std::vector<int> &suffix_offsets) {
    const int sb = ctx.sb;
    const int n_old = ctx.n_old;
    const int ndim = ctx.ndim;
    const int nattr = ctx.nattr;

    if (ctx.use_gpu_inplace_collapse) {
      ctx.gpu_bhist_slab.reset();
      ctx.gpu_hpack.reset();
      state.release_device_mass_scale();
      return;
    }

    // Empty suffix: release temporary GPU slabs and prune suffix entries from host tables.
    if (n_new_suffix <= 0 || suffix_store_grids <= 0) {
      ctx.gpu_bhist_slab.reset();
      ctx.gpu_hpack.reset();
      state.release_device_mass_scale();
      std::lock_guard<std::mutex> lk(store.residency_mtx_);
      if (store.host_non_dm_slots_valid_) {
        std::size_t keep = 0;
        for (std::size_t i = 0; i < store.host_non_dm_slots_.size(); ++i) {
          if (store.host_non_dm_slots_[i] < sb) {
            store.host_non_dm_slots_[keep++] = store.host_non_dm_slots_[i];
          }
        }
        store.host_non_dm_slots_.resize(keep);
      }
      clear_special_slots_from_suffix_locked(store, sb);
      return;
    }

    // Identity single-grid fast path (no permute/sort): scale mass and stamp uniform grid/level.
    const bool is_identity_single_grid =
        (suffix_store_grids == 1 && n_recv == 0 && n_new_suffix == n_old &&
         ctx.single_owner_commit && !state.do_morton_sort);
    if (is_identity_single_grid) {
      ctx.gpu_bhist_slab.reset();
      ctx.gpu_hpack.reset();
      if (state.d_dst_owned != nullptr) {
        enzo::device_pool::free_device_slab(state.d_dst_owned, state.d_dst_bytes);
        state.d_dst_owned = nullptr;
        state.d_dst_bytes = 0;
      }
      if (state.d_morton_owned != nullptr) {
        enzo::device_pool::free_device_slab(state.d_morton_owned, state.d_morton_bytes);
        state.d_morton_owned = nullptr;
        state.d_morton_bytes = 0;
      }
      DeviceParticleChannels id_ch{};
      id_ch.mass = store.d_mass_;
      id_ch.local_grid_idx = store.d_local_grid_idx_;
      id_ch.level = store.d_level_;
      rebin_detail::launch_gpu_identity_single_grid_update(
          n_new_suffix, sb, prefix_grids, static_cast<std::int8_t>(suffix_geom[0].level),
          static_cast<const Real *>(state.d_mass_scale_owned), id_ch);
      state.release_device_mass_scale();
      // Keep host grid/level metadata valid for live special particles read by RankStarTable.
      {
        std::lock_guard<std::mutex> lk(store.residency_mtx_);
        if (store.special_id_to_slot_.live_count > 0) {
          const int sg_val_h = prefix_grids;
          const std::int8_t gl_val_h = static_cast<std::int8_t>(suffix_geom[0].level);
          for (std::size_t i = 0; i < store.special_id_to_slot_.keys.size(); ++i) {
            if (!store.special_id_to_slot_.is_live_at(i)) {
              continue;
            }
            const int slot = store.special_id_to_slot_.slots[i];
            if (slot >= sb && slot < sb + n_new_suffix) {
              store.h_local_grid_idx_[slot] = sg_val_h;
              store.h_level_[slot] = gl_val_h;
            }
          }
        }
      }
      return;
    }

    // Step 1: Build compact suffix-relative destination offsets and recv-slot placement tables.
    const bool single_grid_no_recv =
        (suffix_store_grids == 1 && n_recv == 0 && n_new_suffix == n_old &&
         ctx.single_owner_commit);
    const int G = ctx.num_loc_grids_table;
    std::vector<int> h_dl_base_off;
    if (!single_grid_no_recv && n_old > 0 && G > 0 && ctx.gpu_bhist_slab.has_value()) {
      h_dl_base_off.assign(static_cast<std::size_t>(G), -1);
      for (int dl = 0; dl < G; ++dl) {
        const int sg_idx = loc_to_new_store_grid[static_cast<std::size_t>(dl)];
        if (sg_idx >= prefix_grids) {
          h_dl_base_off[static_cast<std::size_t>(dl)] =
              suffix_offsets[static_cast<std::size_t>(sg_idx - prefix_grids)] - sb;
        }
      }
    }

    std::vector<int> h_rel_offs(static_cast<std::size_t>(suffix_store_grids) + 1u);
    std::vector<std::int8_t> h_grid_lvls(static_cast<std::size_t>(suffix_store_grids));
    for (int rg = 0; rg < suffix_store_grids; ++rg) {
      h_rel_offs[static_cast<std::size_t>(rg)] = suffix_offsets[static_cast<std::size_t>(rg)] - sb;
      h_grid_lvls[static_cast<std::size_t>(rg)] =
          static_cast<std::int8_t>(suffix_geom[static_cast<std::size_t>(rg)].level);
    }
    h_rel_offs[static_cast<std::size_t>(suffix_store_grids)] = n_new_suffix;

    // Place incoming NBX particles immediately after each destination grid's local particles.
    std::vector<int> h_recv_pos;
    if (n_recv > 0) {
      std::vector<int> recv_cursor(static_cast<std::size_t>(suffix_store_grids), 0);
      for (int dl = 0; dl < G; ++dl) {
        const int sg_idx = loc_to_new_store_grid[static_cast<std::size_t>(dl)];
        if (sg_idx >= prefix_grids) {
          const int rg = sg_idx - prefix_grids;
          recv_cursor[static_cast<std::size_t>(rg)] =
              h_rel_offs[static_cast<std::size_t>(rg)] +
              loc_only_grid_counts[static_cast<std::size_t>(dl)];
        }
      }
      h_recv_pos.resize(static_cast<std::size_t>(n_recv));
      const bool direct_gpu_recv = static_cast<bool>(ctx.gpu_recv_wire_slab);
      for (int r = 0; r < n_recv; ++r) {
        const int dl = direct_gpu_recv ? ctx.gpu_recv_dst_loc_idx[static_cast<std::size_t>(r)]
                                       : ctx.recv_wire[static_cast<std::size_t>(r)].dst_loc_idx;
        if (dl < 0 || dl >= G) {
          ENZO_VFAIL("RankParticleRebin: invalid received dst_loc_idx ({} / {}).\n", dl, G);
        }
        const int sg_idx = loc_to_new_store_grid[static_cast<std::size_t>(dl)];
        if (sg_idx < prefix_grids) {
          ENZO_VFAIL("RankParticleRebin: received particle targets unowned grid {}.\n", dl);
        }
        h_recv_pos[static_cast<std::size_t>(r)] =
            recv_cursor[static_cast<std::size_t>(sg_idx - prefix_grids)]++;
      }
    }

    // Step 2: Populate launch parameter, device-channel, and sparse host non-DM descriptors.
    GpuRebinLaunchParams prm;
    prm.min_level = ctx.min_lvl;
    prm.sb = sb;
    prm.n_old = n_old;
    prm.n_recv = n_recv;
    prm.n_new_suffix = n_new_suffix;
    prm.ndim = ndim;
    prm.nattr = nattr;
    prm.prefix_grids = prefix_grids;
    prm.suffix_store_grids = suffix_store_grids;
    prm.num_loc_grids_table = G;
    prm.check_remote = (!ctx.keep_local_on_static && !ctx.single_owner_commit) ? 1 : 0;
    prm.my_proc = MyProcessorNumber;
    prm.chunk_len = ctx.gpu_chunk_len;
    prm.b_eff = ctx.gpu_b_eff;
    prm.do_morton_sort = state.do_morton_sort;
    prm.single_grid_no_recv = single_grid_no_recv;

    GpuIndexBuffers idx_bufs;
    idx_bufs.d_dst = static_cast<const int *>(state.d_dst_owned);
    idx_bufs.d_morton = static_cast<const std::uint32_t *>(state.d_morton_owned);
    idx_bufs.d_mass_scale = static_cast<const Real *>(state.d_mass_scale_owned);
    idx_bufs.d_gprocs = ctx.d_saved_gprocs;
    idx_bufs.d_bhist = ctx.gpu_bhist_slab.has_value() ? ctx.gpu_bhist_slab->as<int>() : nullptr;

    DeviceParticleChannels ch;
    for (int d = 0; d < 3; ++d) {
      ch.pos[d] = store.d_pos_[d];
      ch.vel[d] = store.d_vel_[d];
    }
    ch.mass = store.d_mass_;
    ch.id = store.d_id_;
    ch.type = store.d_type_;
    for (int a = 0; a < nattr; ++a) {
      ch.attr[a] = store.d_attr_[a];
    }
    ch.local_grid_idx = store.d_local_grid_idx_;
    ch.level = store.d_level_;

    // Bind host channel pointers used when sparse non-DM records fit within kInlineNonDmCap.
    HostNonDmSyncTarget target;
    for (int d = 0; d < 3; ++d) {
      target.h_pos[d] = store.h_pos_[d];
      target.h_vel[d] = store.h_vel_[d];
    }
    target.h_id = store.h_id_;
    target.h_type = store.h_type_;
    target.h_local_grid_idx = store.h_local_grid_idx_;
    target.h_level = store.h_level_;
    target.capacity = store.capacity_;
    target.host_non_dm_slots = &store.host_non_dm_slots_;
    target.host_non_dm_slots_valid = &store.host_non_dm_slots_valid_;

    // Dispatch Stage-A scatter, Stage-B Morton radix sort, and fused channel gather on GPU.
    bool did_full_id_type_d2h = false;
    int non_dm_cnt = 0;
    static thread_local std::vector<NonDmSlotPOD> non_dm_inline;
    non_dm_inline.resize(static_cast<std::size_t>(kInlineNonDmCap));
    const bool inline_ok = rebin_detail::run_gpu_index_permute_and_non_dm(
        prm, idx_bufs, ch, h_dl_base_off, h_rel_offs, h_grid_lvls, suffix_max_adim, h_recv_pos,
        ctx.recv_wire, target, did_full_id_type_d2h, non_dm_cnt, non_dm_inline.data(),
        ctx.gpu_recv_wire_slab.as<const ParticleWirePOD>());

    // Release temporary classification and histogram device slabs before updating host tables.
    ctx.gpu_recv_wire_slab.reset();
    ctx.gpu_recv_dst_loc_idx.clear();
    ctx.gpu_bhist_slab.reset();
    ctx.gpu_hpack.reset();
    if (state.d_dst_owned != nullptr) {
      enzo::device_pool::free_device_slab(state.d_dst_owned, state.d_dst_bytes);
      state.d_dst_owned = nullptr;
      state.d_dst_bytes = 0;
    }
    if (state.d_morton_owned != nullptr) {
      enzo::device_pool::free_device_slab(state.d_morton_owned, state.d_morton_bytes);
      state.d_morton_owned = nullptr;
      state.d_morton_bytes = 0;
    }
    state.release_device_mass_scale();

    // Refresh special_id_to_slot_ from compact inline non-DM entries or fallback ID/type D2H.
    if (inline_ok) {
      {
        std::lock_guard<std::mutex> lk(store.residency_mtx_);
        clear_special_slots_from_suffix_locked(store, sb);
        for (int c = 0; c < non_dm_cnt; ++c) {
          const NonDmSlotPOD &e = non_dm_inline[c];
          if (e.id >= 0 && e.id != INT_UNDEFINED && is_special_indexed_particle_type(e.type)) {
            store.special_id_to_slot_.upsert(e.id, sb + e.dst);
          }
        }
      }
      ctx.gpu_synced_host_special_kinematics = true;
    } else if (did_full_id_type_d2h) {
      std::lock_guard<std::mutex> lk(store.residency_mtx_);
      store.host_non_dm_slots_.clear();
      store.host_non_dm_slots_valid_ = false;
      clear_special_slots_from_suffix_locked(store, sb);
      store.rebuild_special_table_from_range(sb, sb + n_new_suffix);
      for (std::size_t i = 0; i < store.special_id_to_slot_.keys.size(); ++i) {
        if (!store.special_id_to_slot_.is_live_at(i)) {
          continue;
        }
        const int slot = store.special_id_to_slot_.slots[i];
        if (slot >= sb && slot < sb + n_new_suffix) {
          const int rg = static_cast<int>(enzo::batch::upper_bound_segment(
              h_rel_offs.data(), static_cast<std::size_t>(suffix_store_grids), slot - sb));
          store.h_local_grid_idx_[slot] = prefix_grids + rg;
          store.h_level_[slot] = h_grid_lvls[static_cast<std::size_t>(rg)];
        }
      }
    }
    // Step 3: Record final suffix bounds and grow host/device channel capacities.
  }

  // Builds deterministic Stage-A arrival-order and Stage-B Morton permutation
  // tables on host for the CPU and GPU fallback paths (reusing saved_tl_counts).
  static void build_host_fallback_perm_tables(
      const RankParticleStore &store, const SubgridClassifyState &state, CommitCtx &ctx,
      int prefix_grids, int suffix_store_grids, int n_new_suffix, int n_recv,
      const std::vector<int> &loc_to_new_store_grid,
      const std::vector<GridParticleGeomPOD> &suffix_geom, const std::vector<int> &suffix_offsets,
      enzo::ScratchScope &perm_scratch, int *&local_perm_dst, int *&recv_perm_dst,
      int *&new_rel_gidx_for_slot, std::int8_t *&new_lvl_for_slot, int *&stage_a_order) {
    const int sb = ctx.sb;
    const int n_old = ctx.n_old;
    const int num_loc_grids_table = ctx.num_loc_grids_table;
#ifdef _OPENMP
    auto &saved_tl_counts = ctx.saved_tl_counts;
    const int saved_tl_nt = ctx.saved_tl_nt;
#endif
    const auto &recv_wire = ctx.recv_wire;
    auto should_hold_particle_locally = [&](int s, int dl) noexcept -> bool {
      return ctx.should_hold_locally(store, state, s, dl);
    };
    const int *dst_arr = state.dst_loc_idx.data();
    local_perm_dst = perm_scratch.alloc<int>(static_cast<std::size_t>(std::max(1, n_old)));
    recv_perm_dst = perm_scratch.alloc<int>(static_cast<std::size_t>(std::max(1, n_recv)));
    new_rel_gidx_for_slot =
        perm_scratch.alloc<int>(static_cast<std::size_t>(std::max(1, n_new_suffix)));
    new_lvl_for_slot =
        perm_scratch.alloc<std::int8_t>(static_cast<std::size_t>(std::max(1, n_new_suffix)));

#ifdef _OPENMP
    const int init_nt = enzo_omp::max_threads();
#pragma omp parallel for if (n_old >= 32768 && init_nt > 1) schedule(static)
#endif
    for (int s = 0; s < n_old; ++s) {
      local_perm_dst[s] = -1;
    }

    // Step 2: Stage A per-grid grouping into contiguous suffix CSR ranges.
    stage_a_order = nullptr;
    if (n_new_suffix > 0 && suffix_store_grids > 0) {
      int *grid_write_cursor =
          perm_scratch.alloc<int>(static_cast<std::size_t>(suffix_store_grids));
      for (int rg = 0; rg < suffix_store_grids; ++rg) {
        grid_write_cursor[rg] = suffix_offsets[static_cast<std::size_t>(rg)] - sb;
      }

      stage_a_order = perm_scratch.alloc<int>(static_cast<std::size_t>(n_new_suffix));
      if (suffix_store_grids == 1 && n_recv == 0 && n_new_suffix == n_old &&
          NumberOfProcessors == 1) {
        // Single-grid collapse fast path (e.g. L0 root collection): all n_old particles map
        // directly to grid 0 in identity Stage-A order without recounting or scattering dst_arr.
#ifdef _OPENMP
        const int fill_nt = enzo_omp::max_threads();
#pragma omp parallel for if (n_old >= 32768 && fill_nt > 1) schedule(static)
#endif
        for (int s = 0; s < n_old; ++s) {
          stage_a_order[s] = s;
        }
        grid_write_cursor[0] += n_old;
      } else
#ifdef _OPENMP
          if (n_old >= 32768 && enzo_omp::max_threads() > 1 && !omp_in_parallel() &&
              static_cast<std::size_t>(enzo_omp::max_threads()) *
                      static_cast<std::size_t>(suffix_store_grids) <=
                  4ull * 1024ull * 1024ull) {
        const int scat_nt = enzo_omp::max_threads();
        const int *loc_to_new_ptr = loc_to_new_store_grid.data();
        std::vector<int> tl_cnt;
        int actual_nt = 1;
        // Reuse Stage 1 per-thread counts when single-rank 1:1 grid mapping holds.
        if (saved_tl_nt > 0 &&
            static_cast<int>(saved_tl_counts.size()) >= saved_tl_nt * num_loc_grids_table) {
          // Reuse the per-thread histogram already built for loc_grid_counts (saves 67 MiB scan!).
          actual_nt = saved_tl_nt;
          tl_cnt.resize(static_cast<std::size_t>(actual_nt) *
                        static_cast<std::size_t>(suffix_store_grids));
          for (int dl = 0; dl < num_loc_grids_table; ++dl) {
            const int sg_idx = loc_to_new_ptr[dl];
            if (sg_idx < prefix_grids) {
              continue;
            }
            const int rg = sg_idx - prefix_grids;
            int cur = grid_write_cursor[rg];
            for (int t = 0; t < actual_nt; ++t) {
              const int n_rg = saved_tl_counts[static_cast<std::size_t>(t) *
                                                   static_cast<std::size_t>(num_loc_grids_table) +
                                               static_cast<std::size_t>(dl)];
              tl_cnt[static_cast<std::size_t>(t) * static_cast<std::size_t>(suffix_store_grids) +
                     static_cast<std::size_t>(rg)] = cur;
              cur += n_rg;
            }
            grid_write_cursor[rg] = cur;
          }
        } else {
          // Multi-rank or filtered fallback: build per-thread destination counts in one pass.
          tl_cnt.assign(
              static_cast<std::size_t>(scat_nt) * static_cast<std::size_t>(suffix_store_grids), 0);
#pragma omp parallel num_threads(scat_nt)
          {
            const int tid = omp_get_thread_num();
            const int nt = omp_get_num_threads();
            if (tid == 0) {
              actual_nt = nt;
            }
            int *my_cnt = tl_cnt.data() + static_cast<std::size_t>(tid) *
                                              static_cast<std::size_t>(suffix_store_grids);
            const int beg = static_cast<int>((static_cast<std::int64_t>(n_old) * tid) / nt);
            const int end = static_cast<int>((static_cast<std::int64_t>(n_old) * (tid + 1)) / nt);
            for (int s = beg; s < end; ++s) {
              const int dl = dst_arr[s];
              if (dl < 0 || dl >= num_loc_grids_table) {
                continue;
              }
              if (NumberOfProcessors > 1 &&
                  state.grids[static_cast<std::size_t>(dl)].proc != MyProcessorNumber &&
                  !should_hold_particle_locally(s, dl)) {
                continue;
              }
              const int sg_idx = loc_to_new_ptr[dl];
              if (sg_idx < prefix_grids) {
                continue;
              }
              ++my_cnt[sg_idx - prefix_grids];
            }
          }
          // Prefix-sum thread histograms into disjoint per-thread output write cursors.
          for (int rg = 0; rg < suffix_store_grids; ++rg) {
            int cur = grid_write_cursor[rg];
            for (int t = 0; t < actual_nt; ++t) {
              int &c = tl_cnt[static_cast<std::size_t>(t) *
                                  static_cast<std::size_t>(suffix_store_grids) +
                              static_cast<std::size_t>(rg)];
              const int n_rg = c;
              c = cur;
              cur += n_rg;
            }
            grid_write_cursor[rg] = cur;
          }
        }
        // Deterministic Stage-A scatter places each thread's local indices in order.
#pragma omp parallel num_threads(actual_nt)
        {
          const int tid = omp_get_thread_num();
          const int nt = omp_get_num_threads();
          int *my_cur = tl_cnt.data() + static_cast<std::size_t>(tid) *
                                            static_cast<std::size_t>(suffix_store_grids);
          const int beg = static_cast<int>((static_cast<std::int64_t>(n_old) * tid) / nt);
          const int end = static_cast<int>((static_cast<std::int64_t>(n_old) * (tid + 1)) / nt);
          for (int s = beg; s < end; ++s) {
            const int dl = dst_arr[s];
            if (dl < 0 || dl >= num_loc_grids_table) {
              continue;
            }
            if (NumberOfProcessors > 1 &&
                state.grids[static_cast<std::size_t>(dl)].proc != MyProcessorNumber &&
                !should_hold_particle_locally(s, dl)) {
              continue;
            }
            const int sg_idx = loc_to_new_ptr[dl];
            if (sg_idx < prefix_grids) {
              continue;
            }
            stage_a_order[my_cur[sg_idx - prefix_grids]++] = s;
          }
        }
      } else
#endif
      {
        // Serial Stage-A scatter for small suffixes or when histogram memory exceeds cap.
        for (int s = 0; s < n_old; ++s) {
          const int dl = dst_arr[s];
          if (dl < 0 || dl >= num_loc_grids_table) {
            continue;
          }
          if (NumberOfProcessors > 1 &&
              state.grids[static_cast<std::size_t>(dl)].proc != MyProcessorNumber &&
              !should_hold_particle_locally(s, dl)) {
            continue;
          }
          const int sg_idx = loc_to_new_store_grid[static_cast<std::size_t>(dl)];
          if (sg_idx < prefix_grids) {
            continue;
          }
          const int pos_in_suf = grid_write_cursor[sg_idx - prefix_grids]++;
          stage_a_order[pos_in_suf] = s;
        }
      }
      // Append NBX-received particles (item IDs >= n_old) in ascending src_rank order.
      for (int r = 0; r < n_recv; ++r) {
        const int dl = recv_wire[static_cast<std::size_t>(r)].dst_loc_idx;
        if (dl < 0 || dl >= num_loc_grids_table) {
          ENZO_VFAIL("RankParticleRebin: invalid received dst_loc_idx ({} / {}).\n", dl,
                     num_loc_grids_table);
        }
        const int sg_idx = loc_to_new_store_grid[static_cast<std::size_t>(dl)];
        if (sg_idx < prefix_grids) {
          ENZO_VFAIL("RankParticleRebin: received particle targets unowned grid {}.\n", dl);
        }
        const int pos_in_suf = grid_write_cursor[sg_idx - prefix_grids]++;
        stage_a_order[pos_in_suf] = n_old + r;
      }

      // Stage B: Optional per-grid 30-bit Morton radix sort for grids with >= 64 particles.
      if (state.do_morton_sort) {
        const std::uint32_t *unified_keys_ptr = nullptr;
        if (n_recv == 0 && !state.morton_key.empty()) {
          unified_keys_ptr = state.morton_key.data();
        } else {
          std::uint32_t *unified_keys =
              perm_scratch.alloc<std::uint32_t>(static_cast<std::size_t>(n_old + n_recv));
          if (n_old > 0 && !state.morton_key.empty()) {
            std::memcpy(unified_keys, state.morton_key.data(),
                        static_cast<std::size_t>(n_old) * sizeof(std::uint32_t));
          }
          for (int r = 0; r < n_recv; ++r) {
            unified_keys[n_old + r] = recv_wire[static_cast<std::size_t>(r)].morton_key;
          }
          unified_keys_ptr = unified_keys;
        }

        int max_grid_cnt = 1;
        for (int rg = 0; rg < suffix_store_grids; ++rg) {
          const int gcnt = suffix_offsets[static_cast<std::size_t>(rg + 1)] -
                           suffix_offsets[static_cast<std::size_t>(rg)];
          if (gcnt > max_grid_cnt) {
            max_grid_cnt = gcnt;
          }
        }
        if (max_grid_cnt >= kMortonSortMinGridParticles) {
          // Pass 1 (outside OpenMP parallel): large grids (>= 65536 particles, e.g. L0 root grid
          // with ~10M particles) run 8-thread parallel packed uint64_t radix sort instead of
          // being trapped on 1 CPU core inside an outer parallel-over-grids region!
          for (int rg = 0; rg < suffix_store_grids; ++rg) {
            const int gbeg = suffix_offsets[static_cast<std::size_t>(rg)] - sb;
            const int gend = suffix_offsets[static_cast<std::size_t>(rg + 1)] - sb;
            const int gcnt = gend - gbeg;
            if (gcnt >= 65536) {
              enzo::ScratchScope sort_scratch;
              int *rad_scratch = sort_scratch.alloc<int>(static_cast<std::size_t>(gcnt));
              sort_grid_indices_by_morton(stage_a_order + gbeg, gcnt, unified_keys_ptr,
                                          rad_scratch);
            }
          }
          // Pass 2: small/medium grids [64, 65536) run in parallel across grids.
#ifdef _OPENMP
          const int sort_max_t = enzo_omp::max_threads();
          const bool par_over_grids =
              (suffix_store_grids > 2 && n_new_suffix >= 4096 && sort_max_t > 1);
#pragma omp parallel for if (par_over_grids) schedule(dynamic, 1)
#endif
          for (int rg = 0; rg < suffix_store_grids; ++rg) {
            const int gbeg = suffix_offsets[static_cast<std::size_t>(rg)] - sb;
            const int gend = suffix_offsets[static_cast<std::size_t>(rg + 1)] - sb;
            const int gcnt = gend - gbeg;
            if (gcnt >= kMortonSortMinGridParticles && gcnt < 65536) {
              enzo::ScratchScope sort_scratch;
              int *rad_scratch = sort_scratch.alloc<int>(static_cast<std::size_t>(gcnt));
              sort_grid_indices_by_morton(stage_a_order + gbeg, gcnt, unified_keys_ptr,
                                          rad_scratch);
            }
          }
        }
      }

      // Invert stage_a_order -> local_perm_dst / recv_perm_dst & fill grid/level metadata.
      // Split large grids (>= 65536) into inner-parallel loops so a multi-million-particle root
      // grid never stalls 1 core while the other threads wait at the grid-parallel barrier.
#ifdef _OPENMP
      const int inv_max_t = enzo_omp::max_threads();
      for (int rg = 0; rg < suffix_store_grids; ++rg) {
        const int gbeg = suffix_offsets[static_cast<std::size_t>(rg)] - sb;
        const int gend = suffix_offsets[static_cast<std::size_t>(rg + 1)] - sb;
        if ((gend - gbeg) < 65536) {
          continue;
        }
        const int store_gidx = prefix_grids + rg;
        const std::int8_t glvl =
            static_cast<std::int8_t>(suffix_geom[static_cast<std::size_t>(rg)].level);
#pragma omp parallel for if (inv_max_t > 1) schedule(static)
        for (int dst = gbeg; dst < gend; ++dst) {
          const int item = stage_a_order[dst];
          if (item < n_old) {
            local_perm_dst[item] = dst;
          } else {
            recv_perm_dst[item - n_old] = dst;
          }
          new_rel_gidx_for_slot[dst] = store_gidx;
          new_lvl_for_slot[dst] = glvl;
        }
      }
      // Invert Stage-A order for smaller grids (< 65536) in parallel across grids.
#pragma omp parallel for if (suffix_store_grids > 2 && n_new_suffix >= 4096 && inv_max_t > 1) \
    schedule(dynamic, 1)
      for (int rg = 0; rg < suffix_store_grids; ++rg) {
        const int gbeg = suffix_offsets[static_cast<std::size_t>(rg)] - sb;
        const int gend = suffix_offsets[static_cast<std::size_t>(rg + 1)] - sb;
        if ((gend - gbeg) >= 65536) {
          continue;
        }
        const int store_gidx = prefix_grids + rg;
        const std::int8_t glvl =
            static_cast<std::int8_t>(suffix_geom[static_cast<std::size_t>(rg)].level);
        for (int dst = gbeg; dst < gend; ++dst) {
          const int item = stage_a_order[dst];
          if (item < n_old) {
            local_perm_dst[item] = dst;
          } else {
            recv_perm_dst[item - n_old] = dst;
          }
          new_rel_gidx_for_slot[dst] = store_gidx;
          new_lvl_for_slot[dst] = glvl;
        }
      }
#else
      // Serial inversion fallback when OpenMP is disabled.
      for (int rg = 0; rg < suffix_store_grids; ++rg) {
        const int store_gidx = prefix_grids + rg;
        const std::int8_t glvl =
            static_cast<std::int8_t>(suffix_geom[static_cast<std::size_t>(rg)].level);
        const int gbeg = suffix_offsets[static_cast<std::size_t>(rg)] - sb;
        const int gend = suffix_offsets[static_cast<std::size_t>(rg + 1)] - sb;
        for (int dst = gbeg; dst < gend; ++dst) {
          const int item = stage_a_order[dst];
          if (item < n_old) {
            local_perm_dst[item] = dst;
          } else {
            recv_perm_dst[item - n_old] = dst;
          }
          new_rel_gidx_for_slot[dst] = store_gidx;
          new_lvl_for_slot[dst] = glvl;
        }
      }
#endif
    }
  }

  // Applies the host-built suffix permutation on discrete GPU (VRAM-adaptive
  // fused multi-channel kernels or per-channel fallback) or OpenMP host buffers.
  static void apply_host_fallback_channel_permute(
      RankParticleStore &store, SubgridClassifyState &state, const CommitCtx &ctx, int prefix_grids,
      int suffix_store_grids, int n_new_suffix, int n_recv,
      const std::vector<GridParticleGeomPOD> &suffix_geom, const std::vector<int> &suffix_offsets,
      enzo::ScratchScope &perm_scratch, const int *local_perm_dst, const int *recv_perm_dst,
      const int *new_rel_gidx_for_slot, const std::int8_t *new_lvl_for_slot,
      const int *stage_a_order) {
    const int ndim = ctx.ndim;
    const int nattr = ctx.nattr;
    const int min_lvl = ctx.min_lvl;
    const int sb = ctx.sb;
    const int n_old = ctx.n_old;
    const auto &recv_wire = ctx.recv_wire;
    // Execute suffix-only ping-pong permutation on GPU (zero host bounce) or OpenMP host.
    if (state.ran_on_device && !enzo::target::unified_memory_compiled()) {
      if (n_new_suffix > 0) {
        const std::size_t n_new_sz = static_cast<std::size_t>(n_new_suffix);
        const std::size_t n_old_sz = static_cast<std::size_t>(std::max(1, n_old));
        const auto grp = enzo::target::FieldGroupIndex::kParticles;

        const bool use_dev_ms = (state.d_mass_scale_owned != nullptr);
        const std::size_t n_recv_sz = static_cast<std::size_t>(std::max(1, n_recv));
        const std::size_t off_lp = 0;
        std::size_t pcur = align256_offset(off_lp + n_old_sz * sizeof(int));
        const std::size_t off_ms = pcur;
        if (!use_dev_ms) {
          pcur = align256_offset(pcur + n_old_sz * sizeof(Real));
        }
        const std::size_t off_rp = pcur;
        pcur = align256_offset(pcur + n_recv_sz * sizeof(int));
        const std::size_t off_rw = pcur;
        const std::size_t perm_bytes =
            align256_offset(off_rw + n_recv_sz * sizeof(ParticleWirePOD));
        enzo::device_pool::ScopedStagingBuffer perm_stage(perm_bytes);
        auto *hp = static_cast<std::uint8_t *>(perm_stage.host());
        if (n_old > 0 && local_perm_dst != nullptr) {
          std::memcpy(hp + off_lp, local_perm_dst, static_cast<std::size_t>(n_old) * sizeof(int));
          if (!use_dev_ms && !state.mass_scale.empty()) {
            std::memcpy(hp + off_ms, state.mass_scale.data(),
                        static_cast<std::size_t>(n_old) * sizeof(Real));
          }
        }
        if (n_recv > 0 && recv_perm_dst != nullptr && !recv_wire.empty()) {
          const ParticleWirePOD *rw_src = recv_wire.data();
          if (rw_src != nullptr) {
            std::memcpy(hp + off_rp, recv_perm_dst, static_cast<std::size_t>(n_recv) * sizeof(int));
            std::memcpy(hp + off_rw, rw_src,
                        static_cast<std::size_t>(n_recv) * sizeof(ParticleWirePOD));
          }
        }
        perm_stage.upload(perm_bytes, min_lvl, grp);

        // Bind device staging slices and SoA channel pointers for scatter permutation.
        const auto *dp = static_cast<const std::uint8_t *>(perm_stage.device());
        const auto *d_lp = reinterpret_cast<const int *>(dp + off_lp);
        const auto *d_ms = use_dev_ms ? static_cast<const Real *>(state.d_mass_scale_owned)
                                      : reinterpret_cast<const Real *>(dp + off_ms);
        const auto *d_rp = reinterpret_cast<const int *>(dp + off_rp);
        const auto *d_rw = reinterpret_cast<const ParticleWirePOD *>(dp + off_rw);

        DeviceParticleChannels scatter_ch{};
        for (int d = 0; d < 3; ++d) {
          scatter_ch.pos[d] = store.d_pos_[d];
          scatter_ch.vel[d] = store.d_vel_[d];
        }
        scatter_ch.mass = store.d_mass_;
        scatter_ch.id = store.d_id_;
        scatter_ch.type = store.d_type_;
        for (int a = 0; a < MAX_NUMBER_OF_PARTICLE_ATTRIBUTES; ++a) {
          scatter_ch.attr[a] = store.d_attr_[a];
        }
        scatter_ch.local_grid_idx = store.d_local_grid_idx_;
        scatter_ch.level = store.d_level_;

        rebin_detail::run_gpu_scatter_permute_channels(sb, n_old, n_recv, n_new_suffix, ndim, nattr,
                                                       d_lp, d_ms, d_rp, d_rw, scatter_ch);

        // Update host/device local_grid_idx, level, and compact host id/type metadata for suffix.
        // Permute h_id_ and h_type_ on host directly (no GPU kernel mutates IDs/types) to avoid
        // a 192+ MiB D2H round-trip across PCIe!
        if (stage_a_order != nullptr && store.h_id_ != nullptr && store.h_type_ != nullptr) {
          PINT *tmp_id = perm_scratch.alloc<PINT>(n_new_sz);
          int *tmp_type = perm_scratch.alloc<int>(n_new_sz);
          const PINT *src_id = store.h_id_ + sb;
          const int *src_type = store.h_type_ + sb;
          const ParticleWirePOD *rw_ptr = recv_wire.empty() ? nullptr : recv_wire.data();
#ifdef _OPENMP
          const int perm_nt = enzo_omp::max_threads();
#pragma omp parallel for if (n_new_suffix >= 4096 && perm_nt > 1) schedule(static)
#endif
          for (int dst = 0; dst < n_new_suffix; ++dst) {
            const int item = stage_a_order[dst];
            if (item < n_old) {
              tmp_id[dst] = src_id[item];
              tmp_type[dst] = src_type[item];
            } else {
              const ParticleWirePOD &w = rw_ptr[item - n_old];
              tmp_id[dst] = w.id;
              tmp_type[dst] = w.type;
            }
          }
#ifdef _OPENMP
#pragma omp parallel for if (n_new_suffix >= 16384 && perm_nt > 1) schedule(static)
#endif
          for (int dst = 0; dst < n_new_suffix; ++dst) {
            store.h_id_[sb + dst] = tmp_id[dst];
            store.h_type_[sb + dst] = tmp_type[dst];
            store.h_local_grid_idx_[sb + dst] = new_rel_gidx_for_slot[dst];
            store.h_level_[sb + dst] = new_lvl_for_slot[dst];
          }
        } else {
          enzo::device_pool::memcpy_d2h(store.h_id_ + sb, store.d_id_ + sb, n_new_sz * sizeof(PINT),
                                        min_lvl, grp);
          enzo::device_pool::memcpy_d2h(store.h_type_ + sb, store.d_type_ + sb,
                                        n_new_sz * sizeof(int), min_lvl, grp);
          std::memcpy(store.h_local_grid_idx_ + sb, new_rel_gidx_for_slot, n_new_sz * sizeof(int));
          std::memcpy(store.h_level_ + sb, new_lvl_for_slot, n_new_sz * sizeof(std::int8_t));
        }

        // Fill device local_grid_idx/level via GPU binary search (or H2D copy for small suffix).
        bool filled_meta_on_gpu = false;
        if (n_new_suffix >= 16384 && suffix_store_grids > 0) {
          std::vector<int> h_rel_offs(static_cast<std::size_t>(suffix_store_grids) + 1u);
          std::vector<std::int8_t> h_grid_lvls(static_cast<std::size_t>(suffix_store_grids));
          for (int rg = 0; rg < suffix_store_grids; ++rg) {
            h_rel_offs[static_cast<std::size_t>(rg)] =
                suffix_offsets[static_cast<std::size_t>(rg)] - sb;
            h_grid_lvls[static_cast<std::size_t>(rg)] =
                static_cast<std::int8_t>(suffix_geom[static_cast<std::size_t>(rg)].level);
          }
          h_rel_offs[static_cast<std::size_t>(suffix_store_grids)] = n_new_suffix;
          filled_meta_on_gpu = rebin_detail::launch_gpu_fill_grid_level_meta(
              sb, n_new_suffix, prefix_grids, suffix_store_grids, min_lvl, h_rel_offs, h_grid_lvls,
              scatter_ch);
        }
        if (!filled_meta_on_gpu) {
          enzo::device_pool::ScopedBatchH2D meta_h2d;
          enzo::device_pool::memcpy_h2d(store.d_local_grid_idx_ + sb, store.h_local_grid_idx_ + sb,
                                        n_new_sz * sizeof(int), min_lvl, grp);
          enzo::device_pool::memcpy_h2d(store.d_level_ + sb, store.h_level_ + sb,
                                        n_new_sz * sizeof(std::int8_t), min_lvl, grp);
        }
        state.release_device_mass_scale();
      } else {
        state.release_device_mass_scale();
      }

      // Incrementally remap special_id_to_slot_ on host without D2H-bouncing d_id_/d_type_!
      {
        std::lock_guard<std::mutex> lk(store.residency_mtx_);
        if (store.special_id_to_slot_.live_count > 0) {
          std::vector<std::pair<PINT, int>> remapped;
          remapped.reserve(store.special_id_to_slot_.live_count);
          for (std::size_t i = 0; i < store.special_id_to_slot_.keys.size(); ++i) {
            if (!store.special_id_to_slot_.is_live_at(i)) {
              continue;
            }
            const PINT k = store.special_id_to_slot_.keys[i];
            const int old_slot = store.special_id_to_slot_.slots[i];
            if (old_slot >= sb) {
              store.special_id_to_slot_.tombstone_at(i);
              const int s = old_slot - sb;
              if (s >= 0 && s < n_old && local_perm_dst[s] >= 0) {
                remapped.emplace_back(k, sb + local_perm_dst[s]);
              }
            }
          }
          for (const auto &kv : remapped) {
            store.special_id_to_slot_.upsert(kv.first, kv.second);
          }
        }
        for (int r = 0; r < n_recv; ++r) {
          const ParticleWirePOD &w = recv_wire[static_cast<std::size_t>(r)];
          if (w.id >= 0 && w.id != INT_UNDEFINED && is_special_indexed_particle_type(w.type)) {
            store.special_id_to_slot_.upsert(w.id, sb + recv_perm_dst[r]);
          }
        }
      }
    } else {
      // Host suffix-only ping-pong permutation via ScratchScope (touches ZERO prefix bytes).
      if (n_new_suffix > 0) {
        const std::size_t n_new_sz = static_cast<std::size_t>(n_new_suffix);
        Coord *tmp_pos[3] = {nullptr, nullptr, nullptr};
        Real *tmp_vel[3] = {nullptr, nullptr, nullptr};
        for (int d = 0; d < ndim; ++d) {
          tmp_pos[d] = perm_scratch.alloc<Coord>(n_new_sz);
          tmp_vel[d] = perm_scratch.alloc<Real>(n_new_sz);
        }
        Real *tmp_mass = perm_scratch.alloc<Real>(n_new_sz);
        PINT *tmp_id = perm_scratch.alloc<PINT>(n_new_sz);
        int *tmp_type = perm_scratch.alloc<int>(n_new_sz);
        Real *tmp_attr[MAX_NUMBER_OF_PARTICLE_ATTRIBUTES] = {nullptr};
        for (int a = 0; a < nattr; ++a) {
          tmp_attr[a] = perm_scratch.alloc<Real>(n_new_sz);
        }

        // Gather-scatter local suffix particles into scratch buffers with mass scaling.
#ifdef _OPENMP
        const int max_t = enzo_omp::max_threads();
#pragma omp parallel for if (n_old >= 4096 && max_t > 1) schedule(static)
#endif
        for (int s = 0; s < n_old; ++s) {
          const int dst = local_perm_dst[s];
          if (dst < 0) {
            continue;
          }
          const int p = sb + s;
          for (int d = 0; d < ndim; ++d) {
            tmp_pos[d][dst] = store.h_pos_[d][p];
            tmp_vel[d][dst] = store.h_vel_[d][p];
          }
          tmp_mass[dst] = store.h_mass_[p] * state.mass_scale[static_cast<std::size_t>(s)];
          tmp_id[dst] = store.h_id_[p];
          tmp_type[dst] = store.h_type_[p];
          for (int a = 0; a < nattr; ++a) {
            tmp_attr[a][dst] = store.h_attr_[a][p];
          }
        }

        // Scatter NBX-received wire particles into their Stage-B destination slots.
        for (int r = 0; r < n_recv; ++r) {
          const int dst = recv_perm_dst[r];
          const ParticleWirePOD &w = recv_wire[static_cast<std::size_t>(r)];
          for (int d = 0; d < ndim; ++d) {
            tmp_pos[d][dst] = w.pos[d];
            tmp_vel[d][dst] = w.vel[d];
          }
          tmp_mass[dst] = w.mass;
          tmp_id[dst] = w.id;
          tmp_type[dst] = w.type;
          for (int a = 0; a < nattr; ++a) {
            tmp_attr[a][dst] = w.attr[a];
          }
        }

        // Issue parallel per-channel memcpy into [sb, sb + n_new_suffix); prefix untouched.
        struct CopyDesc {
          void *dst;
          const void *src;
          std::size_t bytes;
        };
        CopyDesc copies[2 * MAX_DIMENSION + 5 + MAX_NUMBER_OF_PARTICLE_ATTRIBUTES];
        int n_copies = 0;
        for (int d = 0; d < ndim; ++d) {
          copies[n_copies++] = {store.h_pos_[d] + sb, tmp_pos[d], n_new_sz * sizeof(Coord)};
          copies[n_copies++] = {store.h_vel_[d] + sb, tmp_vel[d], n_new_sz * sizeof(Real)};
        }
        copies[n_copies++] = {store.h_mass_ + sb, tmp_mass, n_new_sz * sizeof(Real)};
        copies[n_copies++] = {store.h_id_ + sb, tmp_id, n_new_sz * sizeof(PINT)};
        copies[n_copies++] = {store.h_type_ + sb, tmp_type, n_new_sz * sizeof(int)};
        for (int a = 0; a < nattr; ++a) {
          copies[n_copies++] = {store.h_attr_[a] + sb, tmp_attr[a], n_new_sz * sizeof(Real)};
        }
        copies[n_copies++] = {store.h_local_grid_idx_ + sb, new_rel_gidx_for_slot,
                              n_new_sz * sizeof(int)};
        copies[n_copies++] = {store.h_level_ + sb, new_lvl_for_slot,
                              n_new_sz * sizeof(std::int8_t)};
#ifdef _OPENMP
#pragma omp parallel for if (n_new_sz >= 8192 && max_t > 1) schedule(static)
#endif
        for (int ci = 0; ci < n_copies; ++ci) {
          std::memcpy(copies[ci].dst, copies[ci].src, copies[ci].bytes);
        }
      }
    }
  }

  // Commits classified particles to RankParticleStore, exchanges off-rank halos
  // via SparseExchangeNBX, and updates star/active-particle tables and CSR views.
  static int commit_classified(RankParticleStore &store, LevelHierarchyEntry *LevelArray[],
                               SubgridClassifyState &state, bool keep_local_on_static,
                               [[maybe_unused]] bool sync_remote_counts, RebinStats *stats_out,
                               bool hold_deep_transit = false, bool defer_star_migrate = false,
                               bool *host_special_kinematics_synced_out = nullptr) {
    if (!state.valid) {
      return FAIL;
    }
    CommitCtx ctx;
    ctx.ndim = store.rank_ndim_;
    ctx.nattr = store.num_attrs_;
    ctx.min_lvl = state.min_level;
    ctx.max_lvl = state.max_level;
    ctx.sb = state.suffix_begin;
    ctx.n_old = state.suffix_count;
    ctx.num_loc_grids_table = static_cast<int>(state.grids.size());
    ctx.keep_local_on_static = keep_local_on_static;
    ctx.hold_deep_transit = hold_deep_transit;
    const int ndim = ctx.ndim;
    const int min_lvl = ctx.min_lvl;
    const int max_lvl = ctx.max_lvl;
    const int sb = ctx.sb;
    const int n_old = ctx.n_old;
    const int num_loc_grids_table = ctx.num_loc_grids_table;

    // Verify suffix layout stability and ensure device residency if host mutated after classify.
    if (store.level_offsets_[min_lvl] != sb || (store.num_particles_ - sb) != n_old) {
      ENZO_VFAIL(
          "RankParticleRebin: store particle layout mutated between "
          "ClassifySubgridParticles (sb={}, n={}) and CommitClassifiedParticles "
          "(sb={}, n={}).\n",
          sb, n_old, store.level_offsets_[min_lvl],
          store.num_particles_ - store.level_offsets_[min_lvl]);
    }
    if (state.ran_on_device && !enzo::target::unified_memory_compiled() && n_old > 0) {
      bool need_reupload = false;
      {
        std::lock_guard<std::mutex> lk(store.residency_mtx_);
        for (int l = min_lvl; l < MAX_DEPTH_OF_HIERARCHY; ++l) {
          if (store.level_offsets_[l + 1] > store.level_offsets_[l] &&
              !is_dev_valid_res(store.level_residency_[l])) {
            need_reupload = true;
            break;
          }
        }
      }
      if (need_reupload) {
        store.require_on_device(min_lvl, enzo::target::AccessMode::kReadWrite);
      }
    }

    // Refresh target ProcessorNumber from live grid* pointers in case LoadBalancing reassigned
    // subgrids between ClassifySubgridParticles and CommitClassifiedParticles.
    for (int gi = 0; gi < num_loc_grids_table; ++gi) {
      grid *g = state.grid_ptrs[static_cast<std::size_t>(gi)];
      if (g != nullptr) {
        state.grids[static_cast<std::size_t>(gi)].proc = g->ReturnProcessorNumber();
        if (g->GetGridID() >= 0) {
          state.grids[static_cast<std::size_t>(gi)].global_grid_id = g->GetGridID();
        }
      }
    }

    bool single_owner_commit = (NumberOfProcessors <= 1);
    if (!single_owner_commit && state.single_owner_proc >= 0 && num_loc_grids_table > 0) {
      single_owner_commit = true;
      for (int gi = 0; gi < num_loc_grids_table; ++gi) {
        if (state.grids[static_cast<std::size_t>(gi)].proc != state.single_owner_proc) {
          single_owner_commit = false;
          break;
        }
      }
    }
    ctx.single_owner_commit = single_owner_commit;
    ctx.have_pre_lvl = (static_cast<int>(store.pre_rebuild_level_.size()) >= sb + n_old);
    ctx.use_gpu_inplace_collapse =
        (state.ran_on_device && !enzo::target::unified_memory_compiled() &&
         state.did_inplace_collapse && !ctx.have_pre_lvl && ctx.single_owner_commit);
    ctx.use_gpu_index_pipeline =
        (state.ran_on_device && !enzo::target::unified_memory_compiled() &&
         (state.d_dst_owned != nullptr || ctx.use_gpu_inplace_collapse) && !ctx.have_pre_lvl);

    count_and_build_gpu_rebin_histogram(store, state, ctx);
    exchange_remote_particles_nbx(store, state, ctx);

    const bool have_pre_lvl = ctx.have_pre_lvl;
    const bool use_gpu_inplace_collapse = ctx.use_gpu_inplace_collapse;
    const bool use_gpu_index_pipeline = ctx.use_gpu_index_pipeline;
    const bool did_special_nbx = ctx.did_special_nbx;
    const int stayed_cnt = ctx.stayed_cnt;
    const int remote_send_cnt = ctx.remote_send_cnt;
    const int held_transit_cnt = ctx.held_transit_cnt;
    auto &loc_grid_counts = ctx.loc_grid_counts;
    auto &recv_wire = ctx.recv_wire;
    auto &outgoing_special_to_proc = ctx.outgoing_special_to_proc;

    const bool direct_gpu_recv = static_cast<bool>(ctx.gpu_recv_wire_slab);
    const int n_recv = direct_gpu_recv ? static_cast<int>(ctx.gpu_recv_dst_loc_idx.size())
                                       : static_cast<int>(recv_wire.size());
    std::vector<int> loc_only_grid_counts;
    if (use_gpu_index_pipeline && n_recv > 0) {
      loc_only_grid_counts = loc_grid_counts;
    }

    // Determine which grids on levels >= min_lvl become active RankParticleStore slices on this
    // rank:
    //   - Normal mode (!keep_local_on_static): all grids with ProcessorNumber == MyProcessorNumber
    //     on levels >= min_lvl, while all remote grids are unbound & zeroed.
    //   - Static-subgrid staging mode (keep_local_on_static): all grids with ProcessorNumber ==
    //     MyProcessorNumber PLUS any remote proxy grid holding > 0 local particles on this rank
    //     (so DepositParticleMassFlaggingField(AllLocal=false) reads zero-copy CSR slices without
    //     centralizing zoom-in particles onto Rank 0!).
    for (int r = 0; r < n_recv; ++r) {
      const int dl = direct_gpu_recv ? ctx.gpu_recv_dst_loc_idx[static_cast<std::size_t>(r)]
                                     : recv_wire[static_cast<std::size_t>(r)].dst_loc_idx;
      if (dl >= 0 && dl < num_loc_grids_table) {
        ++loc_grid_counts[static_cast<std::size_t>(dl)];
      }
    }

    const int prefix_grids = store.level_first_grid_[min_lvl];
    // Unbind any previously bound suffix grids that are remote and won't stay bound.
    for (int g = prefix_grids; g < store.num_local_grids_; ++g) {
      grid *old_gp = store.local_grids_[static_cast<std::size_t>(g)];
      if (old_gp != nullptr && old_gp->IsStoreBackedParticleSlice()) {
        old_gp->UnbindParticleStoreSlice();
      }
    }

    std::vector<int> loc_to_new_store_grid(static_cast<std::size_t>(num_loc_grids_table), -1);
    std::vector<grid *> suffix_grids;
    std::vector<GridParticleGeomPOD> suffix_geom;
    std::vector<int> suffix_max_adim;
    std::vector<int> suffix_offsets;
    suffix_grids.reserve(static_cast<std::size_t>(std::max(16, num_loc_grids_table)));
    suffix_geom.reserve(static_cast<std::size_t>(std::max(16, num_loc_grids_table)));
    suffix_max_adim.reserve(static_cast<std::size_t>(std::max(16, num_loc_grids_table)));
    suffix_offsets.reserve(static_cast<std::size_t>(std::max(16, num_loc_grids_table) + 1));
    suffix_offsets.push_back(sb);

    int new_level_first_grid[MAX_DEPTH_OF_HIERARCHY + 1];
    int new_level_offsets[MAX_DEPTH_OF_HIERARCHY + 1];
    for (int l = 0; l < min_lvl; ++l) {
      new_level_first_grid[l] = store.level_first_grid_[l];
      new_level_offsets[l] = store.level_offsets_[l];
    }

    int particle_cursor = sb;
    for (int l = min_lvl; l < MAX_DEPTH_OF_HIERARCHY; ++l) {
      new_level_first_grid[l] = prefix_grids + static_cast<int>(suffix_grids.size());
      new_level_offsets[l] = particle_cursor;
      if (l > max_lvl) {
        // Ensure any remote grids on untouched empty finer levels have 0 particles.
        for (LevelHierarchyEntry *le = LevelArray[l]; le != nullptr; le = le->NextGridThisLevel) {
          if (le->GridData != nullptr &&
              le->GridData->ReturnProcessorNumber() != MyProcessorNumber) {
            if (le->GridData->IsStoreBackedParticleSlice()) {
              le->GridData->UnbindParticleStoreSlice();
            }
            le->GridData->SetNumberOfParticles(0);
          }
        }
        continue;
      }
      const int lbeg = state.level_grid_begin[l];
      const int lend = state.level_grid_begin[l + 1];
      // Build owned suffix grid geometry, ancestor-index links, and CSR particle offsets.
      for (int li = lbeg; li < lend; ++li) {
        grid *gp = state.grid_ptrs[static_cast<std::size_t>(li)];
        const LocatorGridPOD &lg = state.grids[static_cast<std::size_t>(li)];
        const int cnt = loc_grid_counts[static_cast<std::size_t>(li)];
        const bool is_owner = (lg.proc == MyProcessorNumber);
        if (is_owner || ((keep_local_on_static || hold_deep_transit) && cnt > 0)) {
          const int sidx = prefix_grids + static_cast<int>(suffix_grids.size());
          loc_to_new_store_grid[static_cast<std::size_t>(li)] = sidx;
          suffix_grids.push_back(gp);

          GridParticleGeomPOD geom{};
          for (int d = 0; d < 3; ++d) {
            if (d < ndim) {
              geom.left_edge[d] = lg.left_edge[d];
              geom.right_edge[d] = lg.right_edge[d];
              geom.inv_dx[d] = lg.inv_dx_real[d];
              geom.dims[d] = gp->GetGridDimension(d);
              geom.start_index[d] = lg.start_index[d];
            } else {
              geom.left_edge[d] = Coord(0);
              geom.right_edge[d] = Coord(0);
              geom.inv_dx[d] = Real(0);
              geom.dims[d] = 1;
              geom.start_index[d] = 0;
            }
          }
          geom.global_grid_id = lg.global_grid_id;
          geom.level = l;
          geom.field_slab_offset = 0;
          for (int al = 0; al < MAX_DEPTH_OF_HIERARCHY; ++al) {
            geom.ancestor_local_idx[al] = -1;
          }
          geom.ancestor_local_idx[l] = sidx;
          // Walk ParentGrid links to populate ancestor store indices across prefix and suffix.
          HierarchyEntry *he = state.grid_entries[static_cast<std::size_t>(li)];
          if (he != nullptr) {
            HierarchyEntry *anc = he->ParentGrid;
            int anc_li = lg.parent_loc_idx;
            for (int al = l - 1; al >= 0 && anc != nullptr; --al, anc = anc->ParentGrid) {
              if (al >= min_lvl) {
                if (anc_li >= 0 && anc_li < num_loc_grids_table) {
                  geom.ancestor_local_idx[al] =
                      loc_to_new_store_grid[static_cast<std::size_t>(anc_li)];
                  anc_li = state.grids[static_cast<std::size_t>(anc_li)].parent_loc_idx;
                }
              } else if (anc->GridData != nullptr) {
                grid *ag = anc->GridData;
                const int pidx = ag->GetParticleStoreLocalGridIdx();
                if (pidx >= 0 && pidx < prefix_grids &&
                    store.local_grids_[static_cast<std::size_t>(pidx)] == ag) {
                  geom.ancestor_local_idx[al] = pidx;
                } else {
                  const int abeg = store.level_first_grid_[al];
                  const int aend = std::min(prefix_grids, store.level_first_grid_[al + 1]);
                  for (int g = abeg; g < aend; ++g) {
                    if (store.local_grids_[static_cast<std::size_t>(g)] == ag) {
                      geom.ancestor_local_idx[al] = g;
                      break;
                    }
                  }
                }
              }
            }
          }
          // Record geometry, max active dimension (for Morton bit-depth), and suffix CSR offset.
          suffix_geom.push_back(geom);
          int max_ad = 1;
          for (int d = 0; d < 3 && d < ndim; ++d) {
            max_ad = std::max(max_ad, lg.active_dims[d]);
          }
          suffix_max_adim.push_back(max_ad);

          particle_cursor += cnt;
          suffix_offsets.push_back(particle_cursor);
        } else if (gp != nullptr) {
          if (gp->IsStoreBackedParticleSlice()) {
            gp->UnbindParticleStoreSlice();
          }
          gp->SetNumberOfParticles(0);
        }
      }
    }
    // Finalize new level CSR bounds, reserve host/device capacity, and execute suffix permute.
    const int suffix_store_grids = static_cast<int>(suffix_grids.size());
    const int new_total_grids = prefix_grids + suffix_store_grids;
    new_level_first_grid[MAX_DEPTH_OF_HIERARCHY] = new_total_grids;
    new_level_offsets[MAX_DEPTH_OF_HIERARCHY] = particle_cursor;

    const int n_new_suffix = particle_cursor - sb;
    const int new_total_particles = particle_cursor;

    store.ensure_host_capacity(std::max(new_total_particles, 1));
    if (state.ran_on_device) {
      store.ensure_device_capacity();
    }

    enzo::ScratchScope perm_scratch;
    int *local_perm_dst = nullptr;
    int *recv_perm_dst = nullptr;
    int *new_rel_gidx_for_slot = nullptr;
    std::int8_t *new_lvl_for_slot = nullptr;
    if (use_gpu_index_pipeline) {
      run_gpu_index_pipeline_commit(store, state, ctx, prefix_grids, suffix_store_grids,
                                    n_new_suffix, n_recv, loc_only_grid_counts,
                                    loc_to_new_store_grid, suffix_geom, suffix_max_adim,
                                    suffix_offsets);
    } else {
      int *stage_a_order = nullptr;
      build_host_fallback_perm_tables(store, state, ctx, prefix_grids, suffix_store_grids,
                                      n_new_suffix, n_recv, loc_to_new_store_grid, suffix_geom,
                                      suffix_offsets, perm_scratch, local_perm_dst, recv_perm_dst,
                                      new_rel_gidx_for_slot, new_lvl_for_slot, stage_a_order);
      apply_host_fallback_channel_permute(store, state, ctx, prefix_grids, suffix_store_grids,
                                          n_new_suffix, n_recv, suffix_geom, suffix_offsets,
                                          perm_scratch, local_perm_dst, recv_perm_dst,
                                          new_rel_gidx_for_slot, new_lvl_for_slot, stage_a_order);
    }  // end host-index / fallback permutation branch

    // Permute host pre_rebuild_level_ snapshot in lockstep with suffix permutation,
    // touching only [sb, new_total_particles) in-place instead of reallocating/copying prefix.
    if (!store.pre_rebuild_level_.empty() && !use_gpu_index_pipeline) {
      std::int8_t *tmp_pre =
          (n_new_suffix > 0)
              ? perm_scratch.alloc<std::int8_t>(static_cast<std::size_t>(n_new_suffix))
              : nullptr;
      if (tmp_pre != nullptr) {
        std::memset(tmp_pre, 0, static_cast<std::size_t>(n_new_suffix));
        for (int s = 0; s < n_old; ++s) {
          const int dst = local_perm_dst[s];
          if (dst >= 0 && dst < n_new_suffix) {
            const std::int8_t pl = have_pre_lvl
                                       ? store.pre_rebuild_level_[static_cast<std::size_t>(sb + s)]
                                       : new_lvl_for_slot[dst];
            tmp_pre[dst] = pl;
          }
        }
        for (int r = 0; r < n_recv; ++r) {
          const int dst = recv_perm_dst[r];
          if (dst >= 0 && dst < n_new_suffix) {
            tmp_pre[dst] =
                static_cast<std::int8_t>(recv_wire[static_cast<std::size_t>(r)].pre_rebuild_level);
          }
        }
      }
      store.pre_rebuild_level_.resize(static_cast<std::size_t>(new_total_particles), 0);
      if (tmp_pre != nullptr && n_new_suffix > 0) {
        std::memcpy(store.pre_rebuild_level_.data() + sb, tmp_pre,
                    static_cast<std::size_t>(n_new_suffix));
      }
    }

    // Commit updated CSR tables & residency states on RankParticleStore (suffix-only in-place).
    {
      std::lock_guard<std::mutex> lk(store.residency_mtx_);
      bool topo_changed = (new_total_grids != store.num_local_grids_);
      for (int l = min_lvl; !topo_changed && l <= MAX_DEPTH_OF_HIERARCHY; ++l) {
        if (store.level_first_grid_[l] != new_level_first_grid[l]) {
          topo_changed = true;
        }
      }
      if (!topo_changed) {
        const std::size_t n_suf = suffix_grids.size();
        for (std::size_t k = 0; k < n_suf; ++k) {
          if (store.local_grids_[static_cast<std::size_t>(prefix_grids) + k] != suffix_grids[k]) {
            topo_changed = true;
            break;
          }
        }
      }
      store.local_grids_.resize(static_cast<std::size_t>(prefix_grids));
      store.local_grids_.insert(store.local_grids_.end(), suffix_grids.begin(), suffix_grids.end());
      store.grid_geom_.resize(static_cast<std::size_t>(prefix_grids));
      store.grid_geom_.insert(store.grid_geom_.end(), suffix_geom.begin(), suffix_geom.end());
      store.grid_offsets_.resize(static_cast<std::size_t>(prefix_grids + 1));
      store.grid_offsets_[static_cast<std::size_t>(prefix_grids)] = sb;
      store.grid_offsets_.insert(store.grid_offsets_.end(), suffix_offsets.begin() + 1,
                                 suffix_offsets.end());
      store.num_particles_ = new_total_particles;
      store.num_local_grids_ = new_total_grids;
      for (int l = min_lvl; l <= MAX_DEPTH_OF_HIERARCHY; ++l) {
        store.level_first_grid_[l] = new_level_first_grid[l];
        store.level_offsets_[l] = new_level_offsets[l];
      }
      // Refresh suffix level residency, invalidate accelerations, and bump epoch counters.
      for (int l = min_lvl; l < MAX_DEPTH_OF_HIERARCHY; ++l) {
        store.accel_residency_[l] = enzo::target::Residency::kUnallocated;
        const int lcnt = store.level_offsets_[l + 1] - store.level_offsets_[l];
        if (lcnt <= 0) {
          store.level_residency_[l] = enzo::target::Residency::kUnallocated;
          store.host_grid_meta_dirty_[l] = false;
          store.host_grid_idx_unpermuted_[l] = false;
        } else if (enzo::target::unified_memory_compiled()) {
          store.level_residency_[l] = enzo::target::Residency::kBothValid;
          store.host_grid_meta_dirty_[l] = false;
          store.host_grid_idx_unpermuted_[l] = false;
        } else if (state.ran_on_device) {
          store.level_residency_[l] = enzo::target::Residency::kDeviceValid;
          store.host_grid_meta_dirty_[l] = use_gpu_index_pipeline;
          store.host_grid_idx_unpermuted_[l] = (use_gpu_inplace_collapse && suffix_store_grids > 1);
        } else {
          store.level_residency_[l] = enzo::target::Residency::kHostValid;
          store.host_grid_meta_dirty_[l] = false;
          store.host_grid_idx_unpermuted_[l] = false;
        }
        ++store.level_kinematics_epoch_[l];
      }
      ++store.grid_layout_epoch_;
      if (topo_changed) {
        ++store.grid_topology_epoch_;
      }

      // Rebuild special_id_to_slot_ on host/UM (device path remaps it in Stage 4).
      if (!state.ran_on_device || enzo::target::unified_memory_compiled()) {
        if (min_lvl == 0) {
          store.special_id_to_slot_.clear();
          store.rebuild_special_table_from_range(0, store.num_particles_);
        } else {
          for (std::size_t i = 0; i < store.special_id_to_slot_.keys.size(); ++i) {
            if (store.special_id_to_slot_.is_live_at(i) &&
                store.special_id_to_slot_.slots[i] >= sb) {
              store.special_id_to_slot_.tombstone_at(i);
            }
          }
          store.rebuild_special_table_from_range(sb, store.num_particles_);
        }
      }

      for (int g = prefix_grids; g < store.num_local_grids_; ++g) {
        grid *gp = store.local_grids_[static_cast<std::size_t>(g)];
        if (gp != nullptr) {
          gp->SetStoreGridLevel(store.grid_geom_[static_cast<std::size_t>(g)].level);
          store.bind_single_grid_view(g);
        }
      }
    }

    // Step 4: Migrate coupled tables, optionally sync remote counts, and record stats.
    if (host_special_kinematics_synced_out != nullptr) {
      *host_special_kinematics_synced_out =
          use_gpu_inplace_collapse || ctx.gpu_synced_host_special_kinematics;
    }
    if (!use_gpu_inplace_collapse) {
      if (!defer_star_migrate) {
        RankStarTable::instance().migrate_with_particles(LevelArray, min_lvl,
                                                         outgoing_special_to_proc, did_special_nbx,
                                                         ctx.gpu_synced_host_special_kinematics);
        RankStarChemicalTable::instance().migrate_with_particles(outgoing_special_to_proc,
                                                                 did_special_nbx);
      }
      RankActiveParticleTable::instance().rebin_and_migrate(
          LevelArray, state, keep_local_on_static,
          !keep_local_on_static && !ctx.single_owner_commit);
    }

    if (!keep_local_on_static && sync_remote_counts && num_loc_grids_table > 0) {
      sync_remote_grid_counts_impl(state.grid_ptrs.data(), nullptr, num_loc_grids_table);
    }

    if (stats_out != nullptr) {
      stats_out->suffix_particles_in = n_old;
      stats_out->suffix_particles_out = n_new_suffix;
      stats_out->stayed_in_grid = stayed_cnt;
      stats_out->sent_remote = remote_send_cnt;
      stats_out->received_remote = n_recv;
      stats_out->held_deep_transit = held_transit_cnt;
      stats_out->relocated_local = std::max(0, (n_old - remote_send_cnt) - stayed_cnt);
      stats_out->ran_on_device = state.ran_on_device;
      stats_out->morton_sorted = state.do_morton_sort;
    }

    state.valid = false;
    return SUCCESS;
  }

  // Migrate store-backed particle slices on one AMR level after load balancing reassigns
  // GridHierarchyPointer[i] ownership to NewProcessorNumber[i].
  //
  // Conservation & Coupling:
  //   - Preserves particle positions, velocities, masses, 64-bit IDs, types, and attributes
  //     verbatim (no level change, so no mass rescaling).
  //   - Delegates standalone-slab runs (pre-RankParticleStore startup) directly to
  //     RankActiveParticleTable and RankMCTracerStore.
  //
  // Algorithm Steps:
  //   Step 1: Detect whether any grid on this level is store-backed and agree on target_lvl.
  //   Step 2: Flush device mirrors/mutations to host and exchange departing slices via NBX.
  //   Step 3: Tally post-move counts, build spliced CSR metadata, and copy/unpack target_lvl.
  //   Step 4: Shift finer-level tail channels and grid indices by (delta_p, delta_g).
  //   Step 5: Swap spliced CSR metadata, bump epochs, rebuild special ID map, and rebind views.
  //   Step 6: Migrate star, chemical, active-particle, and tracer tables; sync remote counts.
  //
  // MPI & Residency Invariants:
  //   - Uses MPI_Allreduce(MPI_MAX) to agree on target_lvl and one MPI-3 SparseExchangeNBX hop.
  //   - Leaves levels >= target_lvl host-valid (or both-valid under UM) and bumps epochs.
  static int migrate_load_balanced_slices(RankParticleStore &store,
                                          HierarchyEntry *const GridHierarchyPointer[],
                                          const int *NewProcessorNumber, int NumberOfGrids) {
    if (NumberOfProcessors <= 1 || NumberOfGrids <= 0 || GridHierarchyPointer == nullptr ||
        NewProcessorNumber == nullptr) {
      return SUCCESS;
    }
    if (!store.is_initialized()) {
      if (EnabledActiveParticlesCount > 0) {
        if (RankActiveParticleTable::instance().migrate_load_balanced_slices(
                GridHierarchyPointer, NewProcessorNumber, NumberOfGrids) == FAIL) {
          return FAIL;
        }
      }
      if (MCTracerParams.Enabled) {
        return enzo::mctp::RankMCTracerStore::instance().migrate_load_balanced_slices(
            GridHierarchyPointer, NewProcessorNumber, NumberOfGrids);
      }
      return SUCCESS;
    }

    // Check whether any grid on this level is store-backed and determine its AMR level.
    int target_lvl = -1;
    bool any_move = false;
    for (int i = 0; i < NumberOfGrids; ++i) {
      grid *g = (GridHierarchyPointer[i] != nullptr) ? GridHierarchyPointer[i]->GridData : nullptr;
      if (g == nullptr) {
        continue;
      }
      if (g->ReturnProcessorNumber() != NewProcessorNumber[i]) {
        any_move = true;
      }
      if (g->IsStoreBackedParticleSlice()) {
        target_lvl = g->GetStoreGridLevel();
      }
    }
    if (!any_move) {
      return SUCCESS;
    }

#ifdef USE_MPI
    int global_target_lvl = target_lvl;
    MPI_Allreduce(&target_lvl, &global_target_lvl, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
    target_lvl = global_target_lvl;
#endif
    if (target_lvl < 0 || target_lvl >= MAX_DEPTH_OF_HIERARCHY) {
      // Standalone slabs only (e.g. pre-RankParticleStore startup); migrate ActiveParticles via NBX
      // while CommunicationMoveGrid handles standalone regular particle slabs.
      if (EnabledActiveParticlesCount > 0) {
        if (RankActiveParticleTable::instance().migrate_load_balanced_slices(
                GridHierarchyPointer, NewProcessorNumber, NumberOfGrids) == FAIL) {
          return FAIL;
        }
      }
      if (MCTracerParams.Enabled) {
        if (enzo::mctp::RankMCTracerStore::instance().migrate_load_balanced_slices(
                GridHierarchyPointer, NewProcessorNumber, NumberOfGrids) == FAIL) {
          return FAIL;
        }
      }
      return SUCCESS;
    }

    // Step 2: Flush pending device mirrors/mutations and stage target_lvl on host for NBX.
    store.flush_pending_device_mirrors();
    store.flush_mutations(target_lvl);
    store.require_level_on_host(target_lvl, enzo::target::AccessMode::kReadWrite);

    const int ndim = store.rank_ndim_;
    const int nattr = store.num_attrs_;

    std::vector<std::pair<PINT, int>> lb_outgoing_special;
#ifdef USE_MPI
    std::map<int, std::vector<ParticleWirePOD>> peer_sends;
    for (int i = 0; i < NumberOfGrids; ++i) {
      grid *g = (GridHierarchyPointer[i] != nullptr) ? GridHierarchyPointer[i]->GridData : nullptr;
      if (g == nullptr) {
        continue;
      }
      const int old_p = g->ReturnProcessorNumber();
      const int new_p = NewProcessorNumber[i];
      if (old_p == MyProcessorNumber && new_p != MyProcessorNumber &&
          g->IsStoreBackedParticleSlice()) {
        const int b = g->GetParticleSliceBegin();
        // Serialize owned particles leaving this rank into per-destination wire buffers.
        const int cnt = g->ReturnNumberOfParticles();
        if (cnt > 0 && new_p >= 0 && new_p < NumberOfProcessors) {
          auto &vec = peer_sends[new_p];
          const std::size_t need = vec.size() + static_cast<std::size_t>(cnt);
          if (need > vec.capacity()) {
            vec.reserve(std::max(need, vec.capacity() * 2u));
          }
          for (int k = 0; k < cnt; ++k) {
            const int slot = b + k;
            ParticleWirePOD w{};
            for (int d = 0; d < 3 && d < ndim; ++d) {
              w.pos[d] = store.h_pos_[d][slot];
              w.vel[d] = store.h_vel_[d][slot];
            }
            for (int a = 0; a < nattr; ++a) {
              w.attr[a] = store.h_attr_[a][slot];
            }
            w.mass = store.h_mass_[slot];
            w.id = store.h_id_[slot];
            w.type = store.h_type_[slot];
            w.dst_loc_idx = i;
            w.morton_key = 0u;
            vec.push_back(w);
          }
        }
      }
    }

    // Record outgoing special-indexed IDs and run one MPI-3 NBX exchange keyed by grid index.
    for (const auto &kv : peer_sends) {
      const int dst_proc = kv.first;
      for (const ParticleWirePOD &w : kv.second) {
        if (w.id >= 0 && w.id != INT_UNDEFINED && is_special_indexed_particle_type(w.type)) {
          lb_outgoing_special.emplace_back(w.id, dst_proc);
        }
      }
    }
    std::map<int, std::vector<ParticleWirePOD>> recv_by_grid;
    enzo::mpi::SparseExchangeNBX<ParticleWirePOD>(
        peer_sends, enzo::mpi::Tag::kParticleLoadBalanceNbx, MPI_COMM_WORLD,
        [&](int /*src_rank*/, const ParticleWirePOD *data, std::size_t count) {
          for (std::size_t c = 0; c < count; ++c) {
            recv_by_grid[data[c].dst_loc_idx].push_back(data[c]);
          }
        });
#else
    std::map<int, std::vector<ParticleWirePOD>> recv_by_grid;
#endif

    // Splice level `target_lvl` (and shift finer levels `> target_lvl` if total particle count on
    // `target_lvl` changed) in ONE batch commit!
    const int lvl_p_beg = store.level_offsets_[target_lvl];
    const int lvl_p_end = store.level_offsets_[target_lvl + 1];
    const int tail_p_cnt = store.num_particles_ - lvl_p_end;
    const int lvl_g_beg = store.level_first_grid_[target_lvl];
    const int lvl_g_end = store.level_first_grid_[target_lvl + 1];
    const int tail_g_cnt = store.num_local_grids_ - lvl_g_end;

    if (tail_p_cnt > 0) {
      store.require_on_host(target_lvl + 1, enzo::target::AccessMode::kReadWrite);
    }

    // Step 3: Tally post-migration particle and grid counts for target_lvl.
    int new_lvl_p_cnt = 0;
    int new_lvl_g_cnt = 0;
    for (int i = 0; i < NumberOfGrids; ++i) {
      grid *g = (GridHierarchyPointer[i] != nullptr) ? GridHierarchyPointer[i]->GridData : nullptr;
      if (g == nullptr) {
        continue;
      }
      if (NewProcessorNumber[i] == MyProcessorNumber) {
        ++new_lvl_g_cnt;
        if (g->ReturnProcessorNumber() == MyProcessorNumber && g->IsStoreBackedParticleSlice()) {
          new_lvl_p_cnt += g->ReturnNumberOfParticles();
        } else {
          auto rit = recv_by_grid.find(i);
          if (rit != recv_by_grid.end()) {
            new_lvl_p_cnt += static_cast<int>(rit->second.size());
          }
        }
      }
    }

    const int new_total_p = lvl_p_beg + new_lvl_p_cnt + tail_p_cnt;
    const int new_total_g = lvl_g_beg + new_lvl_g_cnt + tail_g_cnt;

    // Allocate target_lvl scratch buffers and copy immutable coarser-level CSR prefix.
    enzo::ScratchScope lb_scratch;
    const std::size_t n_lvl_sz = static_cast<std::size_t>(std::max(1, new_lvl_p_cnt));
    Coord *tmp_pos[3] = {nullptr, nullptr, nullptr};
    Real *tmp_vel[3] = {nullptr, nullptr, nullptr};
    for (int d = 0; d < ndim; ++d) {
      tmp_pos[d] = lb_scratch.alloc<Coord>(n_lvl_sz);
      tmp_vel[d] = lb_scratch.alloc<Real>(n_lvl_sz);
    }
    Real *tmp_mass = lb_scratch.alloc<Real>(n_lvl_sz);
    PINT *tmp_id = lb_scratch.alloc<PINT>(n_lvl_sz);
    int *tmp_type = lb_scratch.alloc<int>(n_lvl_sz);
    Real *tmp_attr[MAX_NUMBER_OF_PARTICLE_ATTRIBUTES] = {nullptr};
    for (int a = 0; a < nattr; ++a) {
      tmp_attr[a] = lb_scratch.alloc<Real>(n_lvl_sz);
    }
    int *tmp_gidx = lb_scratch.alloc<int>(n_lvl_sz);
    std::int8_t *tmp_lvl = lb_scratch.alloc<std::int8_t>(n_lvl_sz);

    std::vector<grid *> spliced_grids;
    std::vector<GridParticleGeomPOD> spliced_geom;
    std::vector<int> spliced_offsets;
    spliced_grids.reserve(static_cast<std::size_t>(new_total_g));
    spliced_geom.reserve(static_cast<std::size_t>(new_total_g));
    spliced_offsets.reserve(static_cast<std::size_t>(new_total_g + 1));

    for (int g = 0; g < lvl_g_beg; ++g) {
      spliced_grids.push_back(store.local_grids_[static_cast<std::size_t>(g)]);
      spliced_geom.push_back(store.grid_geom_[static_cast<std::size_t>(g)]);
      spliced_offsets.push_back(store.grid_offsets_[static_cast<std::size_t>(g)]);
    }
    spliced_offsets.push_back(lvl_p_beg);

    // Index coarser grids by pointer to populate ancestor_local_idx[] for spliced slices.
    std::unordered_map<const grid *, int> ptr_to_sidx;
    for (int g = 0; g < lvl_g_beg; ++g) {
      if (spliced_grids[static_cast<std::size_t>(g)] != nullptr) {
        ptr_to_sidx.emplace(spliced_grids[static_cast<std::size_t>(g)], g);
      }
    }

    int out_p = 0;
    for (int i = 0; i < NumberOfGrids; ++i) {
      grid *g = (GridHierarchyPointer[i] != nullptr) ? GridHierarchyPointer[i]->GridData : nullptr;
      if (g == nullptr) {
        continue;
      }
      const int old_p = g->ReturnProcessorNumber();
      const int new_p = NewProcessorNumber[i];
      if (new_p == MyProcessorNumber) {
        const int sidx = static_cast<int>(spliced_grids.size());
        spliced_grids.push_back(g);
        ptr_to_sidx.emplace(g, sidx);

        // Build GridParticleGeomPOD and parent-level ancestor links for each owned grid.
        GridParticleGeomPOD geom{};
        for (int d = 0; d < 3; ++d) {
          if (d < ndim) {
            geom.left_edge[d] = g->GetGridLeftEdge(d);
            geom.right_edge[d] = g->GetGridRightEdge(d);
            const Coord cw = g->GetCellWidthSafe(d);
            geom.inv_dx[d] = (cw > Coord(0)) ? static_cast<Real>(Coord(1) / cw) : Real(0);
            geom.dims[d] = g->GetGridDimension(d);
            geom.start_index[d] = g->GetGridStartIndex(d);
          } else {
            geom.dims[d] = 1;
          }
        }
        geom.global_grid_id = (g->GetGridID() >= 0) ? g->GetGridID() : i;
        geom.level = target_lvl;
        for (int al = 0; al < MAX_DEPTH_OF_HIERARCHY; ++al) {
          geom.ancestor_local_idx[al] = -1;
        }
        geom.ancestor_local_idx[target_lvl] = sidx;
        HierarchyEntry *anc = GridHierarchyPointer[i]->ParentGrid;
        for (int al = target_lvl - 1; al >= 0 && anc != nullptr; --al, anc = anc->ParentGrid) {
          auto ait = ptr_to_sidx.find(anc->GridData);
          if (ait != ptr_to_sidx.end()) {
            geom.ancestor_local_idx[al] = ait->second;
          }
        }
        spliced_geom.push_back(geom);

        // Copy retained local grid slices directly into contiguous scratch offsets.
        if (old_p == MyProcessorNumber && g->IsStoreBackedParticleSlice()) {
          const int b = g->GetParticleSliceBegin();
          const int cnt = g->ReturnNumberOfParticles();
          if (cnt > 0) {
            const std::size_t csz = static_cast<std::size_t>(cnt);
            for (int d = 0; d < ndim; ++d) {
              std::memcpy(tmp_pos[d] + out_p, store.h_pos_[d] + b, csz * sizeof(Coord));
              std::memcpy(tmp_vel[d] + out_p, store.h_vel_[d] + b, csz * sizeof(Real));
            }
            std::memcpy(tmp_mass + out_p, store.h_mass_ + b, csz * sizeof(Real));
            std::memcpy(tmp_id + out_p, store.h_id_ + b, csz * sizeof(PINT));
            std::memcpy(tmp_type + out_p, store.h_type_ + b, csz * sizeof(int));
            for (int a = 0; a < nattr; ++a) {
              std::memcpy(tmp_attr[a] + out_p, store.h_attr_[a] + b, csz * sizeof(Real));
            }
            for (int k = 0; k < cnt; ++k) {
              tmp_gidx[out_p + k] = sidx;
              tmp_lvl[out_p + k] = static_cast<std::int8_t>(target_lvl);
            }
            out_p += cnt;
          }
        } else {
          // Unpack NBX-received particles destined for newly owned grids on target_lvl.
          auto rit = recv_by_grid.find(i);
          if (rit != recv_by_grid.end()) {
            for (const ParticleWirePOD &w : rit->second) {
              for (int d = 0; d < ndim; ++d) {
                tmp_pos[d][out_p] = w.pos[d];
                tmp_vel[d][out_p] = w.vel[d];
              }
              tmp_mass[out_p] = w.mass;
              tmp_id[out_p] = w.id;
              tmp_type[out_p] = w.type;
              for (int a = 0; a < nattr; ++a) {
                tmp_attr[a][out_p] = w.attr[a];
              }
              tmp_gidx[out_p] = sidx;
              tmp_lvl[out_p] = static_cast<std::int8_t>(target_lvl);
              ++out_p;
            }
          }
        }
        // Close this grid's CSR offset; unbind and zero departed grids on else branch.
        spliced_offsets.push_back(lvl_p_beg + out_p);
      } else if (old_p == MyProcessorNumber && g->IsStoreBackedParticleSlice()) {
        g->UnbindParticleStoreSlice();
        g->SetNumberOfParticles(0);
      }
    }

    const int delta_p = (lvl_p_beg + out_p) - lvl_p_end;
    const int delta_g = (lvl_g_beg + new_lvl_g_cnt) - lvl_g_end;

    for (int g = lvl_g_end; g < store.num_local_grids_; ++g) {
      grid *tg = store.local_grids_[static_cast<std::size_t>(g)];
      const int sidx = static_cast<int>(spliced_grids.size());
      spliced_grids.push_back(tg);
      ptr_to_sidx.emplace(tg, sidx);
      GridParticleGeomPOD geom = store.grid_geom_[static_cast<std::size_t>(g)];
      geom.ancestor_local_idx[geom.level] = sidx;
      geom.ancestor_local_idx[target_lvl] = -1;
      // Re-resolve target_lvl ancestor in case it moved onto or off this rank.
      for (int i = 0; i < NumberOfGrids; ++i) {
        grid *cand =
            (GridHierarchyPointer[i] != nullptr) ? GridHierarchyPointer[i]->GridData : nullptr;
        if (cand != nullptr && NewProcessorNumber[i] == MyProcessorNumber) {
          bool covers = true;
          for (int d = 0; d < ndim; ++d) {
            if (geom.left_edge[d] < cand->GetGridLeftEdge(d) ||
                geom.right_edge[d] > cand->GetGridRightEdge(d)) {
              covers = false;
              break;
            }
          }
          if (covers) {
            auto ait = ptr_to_sidx.find(cand);
            if (ait != ptr_to_sidx.end()) {
              geom.ancestor_local_idx[target_lvl] = ait->second;
            }
            break;
          }
        }
      }
      spliced_geom.push_back(geom);
      spliced_offsets.push_back(store.grid_offsets_[static_cast<std::size_t>(g + 1)] + delta_p);
    }

    store.ensure_host_capacity(std::max(new_total_p, 1));

    // Shift finer tail [lvl_p_end, num_particles_) if delta_p != 0 (using memmove for overlap).
    if (tail_p_cnt > 0 && delta_p != 0) {
      const std::size_t tsz = static_cast<std::size_t>(tail_p_cnt);
      const int new_tail_beg = lvl_p_beg + out_p;
      for (int d = 0; d < ndim; ++d) {
        std::memmove(store.h_pos_[d] + new_tail_beg, store.h_pos_[d] + lvl_p_end,
                     tsz * sizeof(Coord));
        std::memmove(store.h_vel_[d] + new_tail_beg, store.h_vel_[d] + lvl_p_end,
                     tsz * sizeof(Real));
      }
      std::memmove(store.h_mass_ + new_tail_beg, store.h_mass_ + lvl_p_end, tsz * sizeof(Real));
      std::memmove(store.h_id_ + new_tail_beg, store.h_id_ + lvl_p_end, tsz * sizeof(PINT));
      std::memmove(store.h_type_ + new_tail_beg, store.h_type_ + lvl_p_end, tsz * sizeof(int));
      for (int a = 0; a < nattr; ++a) {
        std::memmove(store.h_attr_[a] + new_tail_beg, store.h_attr_[a] + lvl_p_end,
                     tsz * sizeof(Real));
      }
      std::memmove(store.h_local_grid_idx_ + new_tail_beg, store.h_local_grid_idx_ + lvl_p_end,
                   tsz * sizeof(int));
      std::memmove(store.h_level_ + new_tail_beg, store.h_level_ + lvl_p_end,
                   tsz * sizeof(std::int8_t));
    }
    if (tail_p_cnt > 0 && delta_g != 0) {
      const int new_tail_beg = lvl_p_beg + out_p;
      for (int k = 0; k < tail_p_cnt; ++k) {
        store.h_local_grid_idx_[new_tail_beg + k] += delta_g;
      }
    }

    // Copy spliced target_lvl particles into [lvl_p_beg, lvl_p_beg + out_p).
    if (out_p > 0) {
      const std::size_t osz = static_cast<std::size_t>(out_p);
      for (int d = 0; d < ndim; ++d) {
        std::memcpy(store.h_pos_[d] + lvl_p_beg, tmp_pos[d], osz * sizeof(Coord));
        std::memcpy(store.h_vel_[d] + lvl_p_beg, tmp_vel[d], osz * sizeof(Real));
      }
      std::memcpy(store.h_mass_ + lvl_p_beg, tmp_mass, osz * sizeof(Real));
      std::memcpy(store.h_id_ + lvl_p_beg, tmp_id, osz * sizeof(PINT));
      std::memcpy(store.h_type_ + lvl_p_beg, tmp_type, osz * sizeof(int));
      for (int a = 0; a < nattr; ++a) {
        std::memcpy(store.h_attr_[a] + lvl_p_beg, tmp_attr[a], osz * sizeof(Real));
      }
      std::memcpy(store.h_local_grid_idx_ + lvl_p_beg, tmp_gidx, osz * sizeof(int));
      std::memcpy(store.h_level_ + lvl_p_beg, tmp_lvl, osz * sizeof(std::int8_t));
    }

    // Step 5: Swap spliced CSR metadata, bump epochs, and rebuild special ID index map.
    {
      std::lock_guard<std::mutex> lk(store.residency_mtx_);
      store.local_grids_ = std::move(spliced_grids);
      store.grid_geom_ = std::move(spliced_geom);
      store.grid_offsets_ = std::move(spliced_offsets);
      store.num_particles_ = new_total_p;
      store.num_local_grids_ = new_total_g;
      for (int l = target_lvl + 1; l <= MAX_DEPTH_OF_HIERARCHY; ++l) {
        store.level_offsets_[l] += delta_p;
        store.level_first_grid_[l] += delta_g;
      }
      for (int l = target_lvl; l < MAX_DEPTH_OF_HIERARCHY; ++l) {
        const int lcnt = store.level_offsets_[l + 1] - store.level_offsets_[l];
        store.level_residency_[l] = (lcnt <= 0) ? enzo::target::Residency::kUnallocated
                                                : (enzo::target::unified_memory_compiled()
                                                       ? enzo::target::Residency::kBothValid
                                                       : enzo::target::Residency::kHostValid);
        ++store.level_kinematics_epoch_[l];
      }
      ++store.grid_layout_epoch_;
      ++store.grid_topology_epoch_;

      // Tombstone stale special slots >= lvl_p_beg, re-index, and rebind slice views.
      for (std::size_t i = 0; i < store.special_id_to_slot_.keys.size(); ++i) {
        if (store.special_id_to_slot_.is_live_at(i) &&
            store.special_id_to_slot_.slots[i] >= lvl_p_beg) {
          store.special_id_to_slot_.tombstone_at(i);
        }
      }
      store.rebuild_special_table_from_range(lvl_p_beg, store.num_particles_);

      for (int g = lvl_g_beg; g < store.num_local_grids_; ++g) {
        grid *gp = store.local_grids_[static_cast<std::size_t>(g)];
        if (gp != nullptr) {
          gp->SetStoreGridLevel(store.grid_geom_[static_cast<std::size_t>(g)].level);
          store.bind_single_grid_view(g);
        }
      }
    }

    // Stamp updated grid ProcessorNumber on moved grids temporarily so RankStarTable knows
    // the post-move local grid set, then restore if caller updates ProcessorNumber afterward.
    std::vector<int> saved_procs(static_cast<std::size_t>(NumberOfGrids), 0);
    for (int i = 0; i < NumberOfGrids; ++i) {
      grid *gp = (GridHierarchyPointer[i] != nullptr) ? GridHierarchyPointer[i]->GridData : nullptr;
      if (gp != nullptr) {
        saved_procs[static_cast<std::size_t>(i)] = gp->ReturnProcessorNumber();
        gp->SetProcessorNumber(NewProcessorNumber[i]);
      }
    }
    RankStarTable::instance().migrate_with_particles(nullptr, target_lvl, lb_outgoing_special,
                                                     NumberOfProcessors > 1);
    RankStarChemicalTable::instance().migrate_with_particles(lb_outgoing_special,
                                                             NumberOfProcessors > 1);
    for (int i = 0; i < NumberOfGrids; ++i) {
      grid *gp = (GridHierarchyPointer[i] != nullptr) ? GridHierarchyPointer[i]->GridData : nullptr;
      if (gp != nullptr) {
        gp->SetProcessorNumber(saved_procs[static_cast<std::size_t>(i)]);
      }
    }

    RankActiveParticleTable::instance().migrate_load_balanced_slices(
        GridHierarchyPointer, NewProcessorNumber, NumberOfGrids);
    if (MCTracerParams.Enabled) {
      if (enzo::mctp::RankMCTracerStore::instance().migrate_load_balanced_slices(
              GridHierarchyPointer, NewProcessorNumber, NumberOfGrids) == FAIL) {
        return FAIL;
      }
    }

    if (NumberOfGrids > 0) {
      std::vector<grid *> lb_grids(static_cast<std::size_t>(NumberOfGrids), nullptr);
      for (int i = 0; i < NumberOfGrids; ++i) {
        lb_grids[static_cast<std::size_t>(i)] =
            (GridHierarchyPointer[i] != nullptr) ? GridHierarchyPointer[i]->GridData : nullptr;
      }
      sync_remote_grid_counts_impl(lb_grids.data(), NewProcessorNumber, NumberOfGrids);
    }
    return SUCCESS;
  }
};

// Classify suffix particles on [parent_level, parent_level + 1] without mutating store CSR
// layout. Prepares RankParticleStore, resolves Morton-sort policy (force_morton_sort < 0 uses
// particle_morton_sort_enabled()), builds locator tables, and records destinations and tallies
// in state for a subsequent CommitClassifiedParticles call. Host coordinator; may run on GPU.
int ClassifySubgridParticles(LevelHierarchyEntry *LevelArray[], const TopGridData *MetaData,
                             int parent_level, SubgridClassifyState &state, int force_morton_sort,
                             int static_flush_min_level, bool async_fuse_hist) {
  if (LevelArray == nullptr || parent_level < 0 || parent_level >= MAX_DEPTH_OF_HIERARCHY) {
    return FAIL;
  }
  auto &store = RankParticleStore::instance();
  RankParticleRebinAccess::prepare_store_for_rebin(store, LevelArray, MetaData, parent_level);

  const bool do_morton =
      (force_morton_sort >= 0) ? (force_morton_sort != 0) : particle_morton_sort_enabled();
  const int max_target =
      (parent_level + 1 < MAX_DEPTH_OF_HIERARCHY && LevelArray[parent_level + 1] != nullptr)
          ? (parent_level + 1)
          : parent_level;

  state.static_flush_min_level = static_flush_min_level;
  state.defer_channel_permute = false;
  state.async_fuse_hist = async_fuse_hist;
  static thread_local HostLocatorAux aux;
  aux.clear();
  RankParticleRebinAccess::build_locator(store, LevelArray, MetaData, parent_level, max_target,
                                         do_morton, state, aux);
  RankParticleRebinAccess::execute_classification(store, state, aux, !async_fuse_hist);
  return SUCCESS;
}

// Commit a prior ClassifySubgridParticles result into RankParticleStore for parent_level.
// Optionally retains deep-transit or static-subgrid particles locally (hold_deep_transit /
// keep_local_on_static) and syncs remote grid counts. If flushing static subgrids to a coarser
// level across MPI ranks, runs a follow-up full-hierarchy rebin from static_flush_min_level.
int CommitClassifiedParticles(LevelHierarchyEntry *LevelArray[], const TopGridData *MetaData,
                              int parent_level, SubgridClassifyState &state,
                              bool keep_local_on_static, RebinStats *stats_out,
                              bool sync_remote_counts, bool hold_deep_transit,
                              bool defer_star_migrate,
                              bool *host_special_kinematics_synced_out) {
  if (!state.valid || state.min_level != parent_level) {
    return FAIL;
  }
  auto &store = RankParticleStore::instance();
  const bool need_static_flush =
      (!keep_local_on_static && state.static_flush_min_level >= 0 &&
       state.static_flush_min_level < parent_level && NumberOfProcessors > 1);
  if (RankParticleRebinAccess::commit_classified(
          store, LevelArray, state, keep_local_on_static,
          sync_remote_counts && !need_static_flush, stats_out, hold_deep_transit,
          defer_star_migrate && !need_static_flush,
          host_special_kinematics_synced_out) == FAIL) {
    return FAIL;
  }
  if (need_static_flush) {
    RebinOptions flush_opts;
    flush_opts.mode = RebinMode::kFullHierarchy;
    flush_opts.keep_local_on_static = false;
    flush_opts.hold_deep_transit = hold_deep_transit;
    flush_opts.sync_remote_counts = sync_remote_counts;
    flush_opts.force_morton_sort = state.do_morton_sort ? 1 : 0;
    return RebinAndMigrateRankParticles(LevelArray, MetaData, state.static_flush_min_level,
                                        flush_opts, nullptr);
  }
  return SUCCESS;
}

void FinalizeDeferredStarTableMigration(LevelHierarchyEntry *LevelArray[], int min_level,
                                        bool host_special_kinematics_synced) {
  const std::vector<std::pair<PINT, int>> empty_outgoing;
  RankStarTable::instance().migrate_with_particles(LevelArray, min_level, empty_outgoing,
                                                   /*do_mpi_exchange=*/false,
                                                   host_special_kinematics_synced);
  RankStarChemicalTable::instance().migrate_with_particles(empty_outgoing,
                                                           /*do_mpi_exchange=*/false);
}

// One-shot classify-and-commit rebin + MPI-3 NBX migration over [min_level, max_target].
// Flushes store mutations, selects max_target from opts.mode (kParentToSubgrids stops at
// min_level + 1; kFullHierarchy walks contiguous populated levels), builds locator tables,
// classifies particles (host or GPU), and commits the updated suffix CSR layout and tables.
int RebinAndMigrateRankParticles(LevelHierarchyEntry *LevelArray[], const TopGridData *MetaData,
                                 int min_level, const RebinOptions &opts, RebinStats *stats_out) {
  if (LevelArray == nullptr || min_level < 0 || min_level >= MAX_DEPTH_OF_HIERARCHY) {
    return FAIL;
  }
  auto &store = RankParticleStore::instance();
  RankParticleRebinAccess::prepare_store_for_rebin(store, LevelArray, MetaData, min_level);

  const bool do_morton = (opts.force_morton_sort >= 0) ? (opts.force_morton_sort != 0)
                                                       : particle_morton_sort_enabled();
  int max_target = min_level;
  if (opts.mode == RebinMode::kParentToSubgrids) {
    if (min_level + 1 < MAX_DEPTH_OF_HIERARCHY && LevelArray[min_level + 1] != nullptr) {
      max_target = min_level + 1;
    }
  } else {
    for (int l = min_level; l < MAX_DEPTH_OF_HIERARCHY; ++l) {
      if (LevelArray[l] != nullptr) {
        max_target = l;
      } else {
        break;
      }
    }
  }

  SubgridClassifyState state;
  state.defer_channel_permute = opts.defer_channel_permute;
  state.async_fuse_hist = false;
  static thread_local HostLocatorAux aux;
  aux.clear();
  RankParticleRebinAccess::build_locator(store, LevelArray, MetaData, min_level, max_target,
                                         do_morton, state, aux);
  RankParticleRebinAccess::execute_classification(store, state, aux, stats_out != nullptr);
  return RankParticleRebinAccess::commit_classified(
      store, LevelArray, state, opts.keep_local_on_static, opts.sync_remote_counts, stats_out,
      opts.hold_deep_transit);
}

// Collect all grid pointers on levels >= min_level and broadcast authoritative particle, star,
// and active-particle type counts from owning ranks via sync_remote_grid_counts_impl.
// No-op when NumberOfProcessors <= 1 and no active particle types are enabled. MPI collective.
int SyncRemoteGridParticleCounts(LevelHierarchyEntry *LevelArray[], int min_level) {
  if (LevelArray == nullptr) {
    return SUCCESS;
  }
  const int clamped_min =
      (min_level < 0) ? 0 : ((min_level >= MAX_DEPTH_OF_HIERARCHY) ? 0 : min_level);
  if (NumberOfProcessors <= 1 && EnabledActiveParticlesCount <= 0) {
    return SUCCESS;
  }
  std::vector<grid *> grids;
  grids.reserve(256);
  for (int l = clamped_min; l < MAX_DEPTH_OF_HIERARCHY; ++l) {
    for (LevelHierarchyEntry *le = LevelArray[l]; le != nullptr; le = le->NextGridThisLevel) {
      if (le->GridData != nullptr) {
        grids.push_back(le->GridData);
      }
    }
  }
  if (!grids.empty()) {
    sync_remote_grid_counts_impl(grids.data(), nullptr, static_cast<int>(grids.size()));
  }
  return SUCCESS;
}

int MigrateLoadBalancedGridSlices(HierarchyEntry *const GridHierarchyPointer[],
                                  const int *NewProcessorNumber, int NumberOfGrids) {
  return RankParticleRebinAccess::migrate_load_balanced_slices(
      RankParticleStore::instance(), GridHierarchyPointer, NewProcessorNumber, NumberOfGrids);
}

}  // namespace enzo::particles
