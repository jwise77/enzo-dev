/***********************************************************************
/
/  PER-MPI-RANK STRUCTURE-OF-ARRAYS MONTE CARLO TRACER PARTICLE STORE
/
/  PURPOSE:
/    Implements RankMCTracerStore: SoA per-grid tracer storage, pooled
/    host/device directional mass-flux slabs, collective 64-bit UniqueID
/    allocation, leaf-cell initialization (fixed-N and mass-weighted
/    packet modes), AMR RebuildHierarchy stashing and mass-weighted
/    prolongation, SparseExchangeNBX load-balance / partition / combine
/    transfers, and thermodynamic history tracking.
/
************************************************************************/

#include "preincludes.h"

#ifdef USE_MPI
#include <mpi.h>
#endif

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <map>
#include <utility>
#include <vector>

#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "mctp/MonteCarloTracerTypes.h"
#include "EnzoDevicePool.h"
#include "EnzoFormat.h"
#include "EnzoMpiTags.h"
#include "EnzoOpenMP.h"
#include "EnzoScratchPool.h"
#include "EnzoTraits.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "Hierarchy.h"
#include "LevelHierarchy.h"
#include "TopGridData.h"
#include "mctp/RankMCTracerStore.h"
#include "mpi/EnzoMpiSparseNBX.h"
#include "particles/HierarchyAABBIndex.h"

int GetUnits(Real *DensityUnits, Real *LengthUnits, Real *TemperatureUnits, Real *TimeUnits,
             Real *VelocityUnits, FLOAT Time);

namespace enzo::mctp {

namespace {

struct GridBoxGeom {
  int rank = 3;
  int dims[3] = {1, 1, 1};
  int start[3] = {0, 0, 0};
  int end[3] = {0, 0, 0};
  int active[3] = {1, 1, 1};
  Coord left[3] = {Coord(0), Coord(0), Coord(0)};
  Coord right[3] = {Coord(1), Coord(1), Coord(1)};
  Coord dx[3] = {Coord(1), Coord(1), Coord(1)};
  int total_size = 1;
};

// Extracts grid rank, padded dims (including ghost zones), active [start, end]
// index bounds, code-unit edges and cell widths, and padded total_size into a
// GridBoxGeom. Inactive trailing axes (d >= rank) collapse to unit extent [0, 1].
GridBoxGeom extract_grid_geom(grid *g) {
  GridBoxGeom gm{};
  int dims_raw[MAX_DIMENSION] = {1, 1, 1};
  Coord left_raw[MAX_DIMENSION] = {Coord(0), Coord(0), Coord(0)};
  Coord right_raw[MAX_DIMENSION] = {Coord(1), Coord(1), Coord(1)};
  g->ReturnGridInfo(&gm.rank, dims_raw, left_raw, right_raw);
  gm.total_size = 1;
  for (int d = 0; d < 3; ++d) {
    if (d < gm.rank) {
      gm.dims[d] = dims_raw[d];
      gm.start[d] = g->GetGridStartIndex(d);
      gm.end[d] = g->GetGridEndIndex(d);
      gm.active[d] = gm.end[d] - gm.start[d] + 1;
      gm.left[d] = left_raw[d];
      gm.right[d] = right_raw[d];
      gm.dx[d] = (gm.active[d] > 0)
                     ? ((gm.right[d] - gm.left[d]) / static_cast<Coord>(gm.active[d]))
                     : Coord(1);
    } else {
      gm.dims[d] = 1;
      gm.start[d] = 0;
      gm.end[d] = 0;
      gm.active[d] = 1;
      gm.left[d] = Coord(0);
      gm.right[d] = Coord(1);
      gm.dx[d] = Coord(1);
    }
    gm.total_size *= gm.dims[d];
  }
  return gm;
}

inline int cell_linear_index(const GridBoxGeom &gm, int i, int j, int k) noexcept {
  return (k * gm.dims[1] + j) * gm.dims[0] + i;
}

// Computes the code-coordinate cell center for padded 0-based indices (i, j, k).
// Trailing inactive axes (d >= gm.rank) are set to 0.
inline void cell_center_from_ijk(const GridBoxGeom &gm, int i, int j, int k,
                                 Coord out_pos[3]) noexcept {
  const int ijk[3] = {i, j, k};
  for (int d = 0; d < 3; ++d) {
    if (d < gm.rank) {
      out_pos[d] = gm.left[d] +
                   (static_cast<Coord>(ijk[d] - gm.start[d]) + static_cast<Coord>(0.5)) * gm.dx[d];
    } else {
      out_pos[d] = Coord(0);
    }
  }
}

// Inverse of cell_linear_index: unpacks an x-fastest padded linear cell index
// into (i, j, k). Caller must ensure 0 <= cell < gm.total_size.
inline void unpack_linear_cell(const GridBoxGeom &gm, int cell, int &i, int &j, int &k) noexcept {
  const int nx = gm.dims[0];
  const int ny = gm.dims[1];
  const int q = cell / nx;
  i = cell - q * nx;
  k = q / ny;
  j = q - k * ny;
}

// Maps a code-coordinate position pos to a padded linear active-cell index,
// clamping out-of-range coordinates into [0, gm.active[d] - 1] on active axes.
inline int resolve_active_cell_from_pos(const GridBoxGeom &gm, const Coord pos[3]) noexcept {
  int ijk[3] = {0, 0, 0};
  for (int d = 0; d < gm.rank && d < 3; ++d) {
    const double rel = static_cast<double>((pos[d] - gm.left[d]) / gm.dx[d]);
    int ai = static_cast<int>(std::floor(rel));
    if (ai < 0) {
      ai = 0;
    } else if (ai >= gm.active[d]) {
      ai = gm.active[d] - 1;
    }
    ijk[d] = gm.start[d] + ai;
  }
  return cell_linear_index(gm, ijk[0], ijk[1], ijk[2]);
}

// Marks active cells of `gm` on `level` covered by any subgrid on `level + 1`.
void build_under_subgrid_mask(const GridBoxGeom &gm, int level,
                              const enzo::particles::HierarchyAABBIndex &aabb,
                              std::uint8_t *under_mask) {
  std::memset(under_mask, 0, static_cast<std::size_t>(gm.total_size));
  if (level + 1 > aabb.max_populated_level() || aabb.num_grids_on_level(level + 1) <= 0) {
    return;
  }
  const auto &sub_leaves = aabb.level_leaves(level + 1);
  for (const auto &sub : sub_leaves) {
    bool overlaps = true;
    int lo[3] = {0, 0, 0};
    int hi[3] = {0, 0, 0};
    for (int d = 0; d < gm.rank && d < 3; ++d) {
      // Shrink overlap checks by 1e-5*dx so abutting subgrid faces do not mask
      // adjacent parent cells; round subgrid edges with nint to active indices.
      const Coord eps = static_cast<Coord>(1.0e-5) * gm.dx[d];
      if (sub.right_edge[d] <= gm.left[d] + eps || sub.left_edge[d] >= gm.right[d] - eps) {
        overlaps = false;
        break;
      }
      int s_ai = enzo::nint<int>((sub.left_edge[d] - gm.left[d]) / gm.dx[d]);
      int e_ai = enzo::nint<int>((sub.right_edge[d] - gm.left[d]) / gm.dx[d]) - 1;
      s_ai = std::max(0, s_ai);
      e_ai = std::min(gm.active[d] - 1, e_ai);
      if (s_ai > e_ai) {
        overlaps = false;
        break;
      }
      lo[d] = gm.start[d] + s_ai;
      hi[d] = gm.start[d] + e_ai;
    }
    if (!overlaps) {
      continue;
    }
    // Write 1 into padded linear slots covered by this level+1 subgrid.
    for (int k = lo[2]; k <= hi[2]; ++k) {
      for (int j = lo[1]; j <= hi[1]; ++j) {
        const int row = (k * gm.dims[1] + j) * gm.dims[0];
        for (int i = lo[0]; i <= hi[0]; ++i) {
          under_mask[row + i] = 1u;
        }
      }
    }
  }
}

// Returns the leaf index in aabb.level_leaves(level) covering code-coordinate pos,
// or -1 if uncovered; reuses cand_scratch to avoid per-query heap allocations.
// Prefers strict half-open [left, right) bounds (allowing exact DomainRightEdge
// matches), falling back to cand_scratch.front() on tolerance-only hits.
int find_covering_leaf_on_level(const enzo::particles::HierarchyAABBIndex &aabb, int level,
                                const Coord pos[3], std::vector<int> &cand_scratch) {
  cand_scratch.clear();
  if (level < 0 || level >= MAX_DEPTH_OF_HIERARCHY || aabb.num_grids_on_level(level) <= 0) {
    return -1;
  }
  const Coord tiny_r = static_cast<Coord>(1.0e-6) * aabb.level_cell_width(level);
  aabb.query_overlapping_grids(level, pos, tiny_r, /*include_ghost_reach=*/false, cand_scratch);
  if (cand_scratch.empty()) {
    return -1;
  }
  const auto &leaves = aabb.level_leaves(level);
  const int ndim = aabb.rank_ndim();
  for (int li : cand_scratch) {
    const auto &lf = leaves[static_cast<std::size_t>(li)];
    bool inside = true;
    for (int d = 0; d < ndim && d < 3; ++d) {
      if (pos[d] < lf.left_edge[d] || pos[d] >= lf.right_edge[d]) {
        // Handle exact DomainRightEdge boundary snap.
        if (!(pos[d] == DomainRightEdge[d] && lf.right_edge[d] == DomainRightEdge[d])) {
          inside = false;
          break;
        }
      }
    }
    if (inside) {
      return li;
    }
  }
  return cand_scratch.front();
}

}  // namespace

// Reserves capacity for cap tracers across all SoA vectors and active attribute
// arrays [0, clamp(num_attrs, 0, kMaxMCTracerAttrs)). Host-only; does not alter
// vector sizes or pooled directional mass-flux slabs.
void GridMCTracerBucket::reserve(std::size_t cap, int num_attrs) {
  unique_id.reserve(cap);
  group_id.reserve(cap);
  carrier_id.reserve(cap);
  for (int d = 0; d < 3; ++d) {
    pos[d].reserve(cap);
    initial_pos[d].reserve(cap);
  }
  creation_time.reserve(cap);
  mass.reserve(cap);
  const int na = std::clamp(num_attrs, 0, kMaxMCTracerAttrs);
  for (int a = 0; a < na; ++a) {
    attr[a].reserve(cap);
  }
  exchange_count.reserve(cap);
  cell_idx.reserve(cap);
  old_level.reserve(cap);
  carrier_type.reserve(cap);
  flags.reserve(cap);
}

// Clears all tracer SoA vectors (all kMaxMCTracerAttrs attribute slots) while
// preserving allocated capacity and leaving pooled mass-flux slabs intact.
void GridMCTracerBucket::clear_tracers() noexcept {
  unique_id.clear();
  group_id.clear();
  carrier_id.clear();
  for (int d = 0; d < 3; ++d) {
    pos[d].clear();
    initial_pos[d].clear();
  }
  creation_time.clear();
  mass.clear();
  for (int a = 0; a < kMaxMCTracerAttrs; ++a) {
    attr[a].clear();
  }
  exchange_count.clear();
  cell_idx.clear();
  old_level.clear();
  carrier_type.clear();
  flags.clear();
}

// Appends wire record w to the bucket's SoA arrays, copying num_attrs clamped to
// [0, kMaxMCTracerAttrs] and storing w.dst_cell_idx in cell_idx.
void GridMCTracerBucket::append_wire(const MCTracerWirePOD &w, int num_attrs) {
  unique_id.push_back(w.unique_id);
  group_id.push_back(w.group_id);
  carrier_id.push_back(w.carrier_id);
  for (int d = 0; d < 3; ++d) {
    pos[d].push_back(w.pos[d]);
    initial_pos[d].push_back(w.initial_pos[d]);
  }
  creation_time.push_back(w.creation_time);
  mass.push_back(w.mass);
  const int na = std::clamp(num_attrs, 0, kMaxMCTracerAttrs);
  for (int a = 0; a < na; ++a) {
    attr[a].push_back(w.attr[a]);
  }
  exchange_count.push_back(w.exchange_count);
  cell_idx.push_back(w.dst_cell_idx);
  old_level.push_back(w.old_level);
  carrier_type.push_back(w.carrier_type);
  flags.push_back(w.flags);
}

// Packs tracer slot idx into an MCTracerWirePOD for stashing or MPI transfer.
// Zero-fills missing attribute slots (idx >= attr[a].size()), leaves
// dst_grid_order_idx = -1, and seeds dst_level from old_level.
MCTracerWirePOD GridMCTracerBucket::extract_wire(std::size_t idx, int num_attrs) const noexcept {
  MCTracerWirePOD w{};
  w.unique_id = unique_id[idx];
  w.group_id = group_id[idx];
  w.carrier_id = carrier_id[idx];
  for (int d = 0; d < 3; ++d) {
    w.pos[d] = pos[d][idx];
    w.initial_pos[d] = initial_pos[d][idx];
  }
  w.creation_time = creation_time[idx];
  w.mass = mass[idx];
  const int na = std::clamp(num_attrs, 0, kMaxMCTracerAttrs);
  for (int a = 0; a < na; ++a) {
    w.attr[a] = (idx < attr[a].size()) ? attr[a][idx] : static_cast<Real>(0);
  }
  w.exchange_count = exchange_count[idx];
  w.dst_grid_order_idx = -1;
  w.dst_level = static_cast<std::int32_t>(old_level[idx]);
  w.dst_cell_idx = cell_idx[idx];
  w.old_level = old_level[idx];
  w.carrier_type = carrier_type[idx];
  w.flags = flags[idx];
  return w;
}

// Deletes tracer slot idx in O(1) by swapping the last entry into idx and popping
// every SoA vector. Breaks slot ordering, so in-place callers must only increment
// idx when no erasure occurred; attr slots guard against shorter vectors.
void GridMCTracerBucket::erase_swap(std::size_t idx, int num_attrs) noexcept {
  const std::size_t last = unique_id.size() - 1;
  if (idx < last) {
    unique_id[idx] = unique_id[last];
    group_id[idx] = group_id[last];
    carrier_id[idx] = carrier_id[last];
    for (int d = 0; d < 3; ++d) {
      pos[d][idx] = pos[d][last];
      initial_pos[d][idx] = initial_pos[d][last];
    }
    creation_time[idx] = creation_time[last];
    mass[idx] = mass[last];
    const int na = std::clamp(num_attrs, 0, kMaxMCTracerAttrs);
    for (int a = 0; a < na; ++a) {
      if (last < attr[a].size()) {
        attr[a][idx] = attr[a][last];
      }
    }
    exchange_count[idx] = exchange_count[last];
    cell_idx[idx] = cell_idx[last];
    old_level[idx] = old_level[last];
    carrier_type[idx] = carrier_type[last];
    flags[idx] = flags[last];
  }
  // Pop the tail element across all core and active attribute SoA columns.
  unique_id.pop_back();
  group_id.pop_back();
  carrier_id.pop_back();
  for (int d = 0; d < 3; ++d) {
    pos[d].pop_back();
    initial_pos[d].pop_back();
  }
  creation_time.pop_back();
  mass.pop_back();
  const int na = std::clamp(num_attrs, 0, kMaxMCTracerAttrs);
  for (int a = 0; a < na; ++a) {
    if (!attr[a].empty()) {
      attr[a].pop_back();
    }
  }
  exchange_count.pop_back();
  cell_idx.pop_back();
  old_level.pop_back();
  carrier_type.pop_back();
  flags.pop_back();
}

// Returns pooled host and device directional mass-flux slabs (sized flux_slab_bytes)
// to enzo::device_pool and resets pointers, validity flags, and slab dimensions.
// Idempotent when slabs are already null.
void GridMCTracerBucket::release_flux_slabs() noexcept {
  for (int d = 0; d < 3; ++d) {
    if (h_mass_flux[d] != nullptr) {
      enzo::device_pool::free_host_slab(h_mass_flux[d], flux_slab_bytes);
      h_mass_flux[d] = nullptr;
    }
    if (d_mass_flux[d] != nullptr) {
      enzo::device_pool::free_device_slab(d_mass_flux[d], flux_slab_bytes);
      d_mass_flux[d] = nullptr;
    }
    flux_device_valid[d] = false;
    flux_host_valid[d] = false;
  }
  flux_slab_bytes = 0;
  flux_grid_size = 0;
}

RankMCTracerStore &RankMCTracerStore::instance() noexcept {
  static RankMCTracerStore inst;
  return inst;
}

// Releases pooled mass-flux slabs for all tracked grids, empties the bucket map
// under buckets_mtx_, drops rebuild/restart staging vectors, and resets ID,
// escaped-count, and seeded/loaded flags to their initial state.
void RankMCTracerStore::clear() noexcept {
  {
    std::lock_guard<std::mutex> lk(buckets_mtx_);
    for (auto &kv : buckets_) {
      kv.second.release_flux_slabs();
    }
    buckets_.clear();
  }
  stashed_for_rebuild_.clear();
  restart_sources_.clear();
  next_unique_id_ = 1;
  escaped_count_ = 0;
  seeded_or_loaded_ = false;
}

void RankMCTracerStore::initialize(int ndim, int num_attrs) noexcept {
  rank_ndim_ = std::clamp(ndim, 1, 3);
  num_attrs_ = std::clamp(num_attrs, 0, kMaxMCTracerAttrs);
}

bool RankMCTracerStore::is_active() const noexcept {
  return MCTracerParams.Enabled != FALSE;
}

// Collectively reserves local_count contiguous, globally disjoint 64-bit PINT IDs
// across MPI_COMM_WORLD via MPI_Exscan and MPI_Allreduce. Returns this rank's base
// ID and advances next_unique_id_ identically on every rank.
PINT RankMCTracerStore::allocate_unique_ids_collective(PINT local_count) {
  const std::int64_t loc = (local_count > 0) ? static_cast<std::int64_t>(local_count) : 0;
  std::int64_t prefix = 0;
  std::int64_t total = loc;
#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    MPI_Exscan(&loc, &prefix, 1, MPI_INT64_T, MPI_SUM, MPI_COMM_WORLD);
    if (MyProcessorNumber == 0) {
      prefix = 0;
    }
    MPI_Allreduce(&loc, &total, 1, MPI_INT64_T, MPI_SUM, MPI_COMM_WORLD);
  }
#endif
  const PINT base = next_unique_id_ + static_cast<PINT>(prefix);
  next_unique_id_ += static_cast<PINT>(total);
  return base;
}

// Scans all locally owned buckets in LevelArray for the maximum unique_id, reduces
// globally with MPI_Allreduce(MPI_MAX), and advances next_unique_id_ to at least
// glob_max + 1. Collective across MPI_COMM_WORLD when NumberOfProcessors > 1.
void RankMCTracerStore::ensure_next_id_above_hierarchy(LevelHierarchyEntry *LevelArray[]) {
  std::int64_t loc_max = static_cast<std::int64_t>(next_unique_id_) - 1;
  for (int lvl = 0; lvl < MAX_DEPTH_OF_HIERARCHY; ++lvl) {
    for (LevelHierarchyEntry *tmp = LevelArray[lvl]; tmp != nullptr; tmp = tmp->NextGridThisLevel) {
      const GridMCTracerBucket *b = find_bucket(tmp->GridData);
      if (b == nullptr) {
        continue;
      }
      for (PINT uid : b->unique_id) {
        if (static_cast<std::int64_t>(uid) > loc_max) {
          loc_max = static_cast<std::int64_t>(uid);
        }
      }
    }
  }
  std::int64_t glob_max = loc_max;
#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    MPI_Allreduce(&loc_max, &glob_max, 1, MPI_INT64_T, MPI_MAX, MPI_COMM_WORLD);
  }
#endif
  if (glob_max + 1 > static_cast<std::int64_t>(next_unique_id_)) {
    next_unique_id_ = static_cast<PINT>(glob_max + 1);
  }
}

// Finalizes tracer state after restart load: syncs seeded_or_loaded_ via MPI_MAX,
// advances next_unique_id_ past loaded IDs, syncs remote per-grid tracer counts,
// and seeds initial tracers if none were loaded and AddToRestart is enabled.
int RankMCTracerStore::finalize_restart_load(LevelHierarchyEntry *LevelArray[],
                                             TopGridData &MetaData) {
  if (!is_active()) {
    return SUCCESS;
  }
  initialize(MetaData.TopGridRank, MCTracerParams.effective_num_attributes());
  int loc_loaded = seeded_or_loaded_ ? 1 : 0;
  int glob_loaded = loc_loaded;
#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    MPI_Allreduce(&loc_loaded, &glob_loaded, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
  }
#endif
  seeded_or_loaded_ = (glob_loaded != 0);
  ensure_next_id_above_hierarchy(LevelArray);
  if (sync_remote_grid_counts(LevelArray, 0) == FAIL) {
    return FAIL;
  }
  if (!seeded_or_loaded_ && MCTracerParams.AddToRestart != FALSE) {
    return seed_initial_tracers(LevelArray, MetaData);
  }
  return SUCCESS;
}

// Thread-safe mutable lookup of g's bucket under buckets_mtx_; returns nullptr if
// absent. Returned pointer remains valid until detach_destroyed_grid(g) or clear().
GridMCTracerBucket *RankMCTracerStore::find_bucket(const grid *g) noexcept {
  if (g == nullptr) {
    return nullptr;
  }
  std::lock_guard<std::mutex> lk(buckets_mtx_);
  auto it = buckets_.find(g);
  return (it != buckets_.end()) ? &it->second : nullptr;
}

// Thread-safe read-only lookup of g's bucket under buckets_mtx_; returns nullptr
// if absent. Returned pointer remains valid until detach_destroyed_grid(g) or clear().
const GridMCTracerBucket *RankMCTracerStore::find_bucket(const grid *g) const noexcept {
  if (g == nullptr) {
    return nullptr;
  }
  std::lock_guard<std::mutex> lk(buckets_mtx_);
  auto it = buckets_.find(g);
  return (it != buckets_.end()) ? &it->second : nullptr;
}

GridMCTracerBucket &RankMCTracerStore::get_or_create_bucket(grid *g) {
  std::lock_guard<std::mutex> lk(buckets_mtx_);
  return buckets_[g];
}

// Frees pooled mass-flux slabs for destroyed grid g and erases its bucket entry
// under buckets_mtx_. No-op when g is null or untracked.
void RankMCTracerStore::detach_destroyed_grid(const grid *g) noexcept {
  if (g == nullptr) {
    return;
  }
  std::lock_guard<std::mutex> lk(buckets_mtx_);
  if (buckets_.empty()) {
    return;
  }
  auto it = buckets_.find(g);
  if (it != buckets_.end()) {
    it->second.release_flux_slabs();
    buckets_.erase(it);
  }
}

// Acquires (or reallocates on size change) a device_pool-aligned host mass-flux
// slab of g->GetGridSize() Real values for local grid g and axis dir (0..2).
// Performs NUMA-aware zeroing when zero_init is true; otherwise copies D2H if only
// the device slab is valid. Marks host valid and device invalid; returns nullptr
// when inactive, out of range, or non-local.
Real *RankMCTracerStore::prepare_grid_mass_flux_host(grid *g, int dir, bool zero_init) {
  if (!is_active() || g == nullptr || dir < 0 || dir >= 3 ||
      g->ReturnProcessorNumber() != MyProcessorNumber) {
    return nullptr;
  }
  const int gsz = g->GetGridSize();
  if (gsz <= 0) {
    return nullptr;
  }
  GridMCTracerBucket &b = get_or_create_bucket(g);
  const std::size_t need_bytes =
      enzo::target::align_up_bytes(static_cast<std::size_t>(gsz) * sizeof(Real));
  if (b.flux_grid_size != gsz || b.flux_slab_bytes != need_bytes) {
    b.release_flux_slabs();
    b.flux_grid_size = gsz;
    b.flux_slab_bytes = need_bytes;
  }
  if (b.h_mass_flux[dir] == nullptr) {
    b.h_mass_flux[dir] = static_cast<Real *>(enzo::device_pool::alloc_host_slab(need_bytes));
  }
  if (zero_init) {
    enzo::device_pool::zero_host_slab_numa(b.h_mass_flux[dir], static_cast<std::size_t>(gsz));
  } else if (!b.flux_host_valid[dir] && b.flux_device_valid[dir] && b.d_mass_flux[dir] != nullptr) {
    enzo::device_pool::memcpy_d2h(b.h_mass_flux[dir], b.d_mass_flux[dir], b.flux_slab_bytes);
  }
  b.flux_host_valid[dir] = true;
  b.flux_device_valid[dir] = false;
  return b.h_mass_flux[dir];
}

// Device-resident counterpart of prepare_grid_mass_flux_host for local grid g and
// axis dir (0..2); falls back to host allocation when !enzo::target::gpu_active().
// Zeroes on device when zero_init is true, or copies H2D if only host is valid;
// marks device valid and host invalid. Returns nullptr if inactive or non-local.
Real *RankMCTracerStore::prepare_grid_mass_flux_device(grid *g, int dir, bool zero_init) {
  if (!is_active() || g == nullptr || dir < 0 || dir >= 3 ||
      g->ReturnProcessorNumber() != MyProcessorNumber) {
    return nullptr;
  }
  if (!enzo::target::gpu_active()) {
    return prepare_grid_mass_flux_host(g, dir, zero_init);
  }
  const int gsz = g->GetGridSize();
  if (gsz <= 0) {
    return nullptr;
  }
  GridMCTracerBucket &b = get_or_create_bucket(g);
  const std::size_t need_bytes =
      enzo::target::align_up_bytes(static_cast<std::size_t>(gsz) * sizeof(Real));
  if (b.flux_grid_size != gsz || b.flux_slab_bytes != need_bytes) {
    b.release_flux_slabs();
    b.flux_grid_size = gsz;
    b.flux_slab_bytes = need_bytes;
  }
  if (b.d_mass_flux[dir] == nullptr) {
    b.d_mass_flux[dir] = static_cast<Real *>(enzo::device_pool::alloc_device_slab(need_bytes));
  }
  if (zero_init && b.d_mass_flux[dir] != nullptr) {
    enzo::device_pool::zero_device_slab(b.d_mass_flux[dir], need_bytes);
  } else if (!zero_init && !b.flux_device_valid[dir] && b.flux_host_valid[dir] &&
             b.h_mass_flux[dir] != nullptr && b.d_mass_flux[dir] != nullptr) {
    enzo::device_pool::memcpy_h2d(b.d_mass_flux[dir], b.h_mass_flux[dir], b.flux_slab_bytes);
  }
  b.flux_device_valid[dir] = true;
  b.flux_host_valid[dir] = false;
  return b.d_mass_flux[dir];
}

// Returns a read-only host pointer to g's axis-dir mass-flux slab, allocating the
// host buffer and copying D2H (kFluxes) if only the device mirror is valid. Leaves
// flux_device_valid[dir] unchanged; returns nullptr if inactive or unallocated.
const Real *RankMCTracerStore::require_grid_mass_flux_on_host(grid *g, int dir) {
  if (!is_active() || g == nullptr || dir < 0 || dir >= 3) {
    return nullptr;
  }
  GridMCTracerBucket *b = find_bucket(g);
  if (b == nullptr || b->flux_grid_size <= 0) {
    return nullptr;
  }
  if (b->flux_host_valid[dir] && b->h_mass_flux[dir] != nullptr) {
    return b->h_mass_flux[dir];
  }
  if (b->flux_device_valid[dir] && b->d_mass_flux[dir] != nullptr) {
    if (b->h_mass_flux[dir] == nullptr) {
      b->h_mass_flux[dir] =
          static_cast<Real *>(enzo::device_pool::alloc_host_slab(b->flux_slab_bytes));
    }
    enzo::device_pool::memcpy_d2h(b->h_mass_flux[dir], b->d_mass_flux[dir],
                                  static_cast<std::size_t>(b->flux_grid_size) * sizeof(Real),
                                  /*level=*/0, enzo::target::FieldGroupIndex::kFluxes);
    b->flux_host_valid[dir] = true;
    return b->h_mass_flux[dir];
  }
  return b->h_mass_flux[dir];
}

// Returns a read-only device pointer to g's axis-dir mass-flux slab (or host when
// GPU offload is inactive). Allocates the device slab and copies H2D (kFluxes) if
// only host is valid, preserving flux_host_valid[dir]. Returns nullptr if absent.
const Real *RankMCTracerStore::require_grid_mass_flux_on_device(grid *g, int dir) {
  if (!is_active() || g == nullptr || dir < 0 || dir >= 3) {
    return nullptr;
  }
  if (!enzo::target::gpu_active()) {
    return require_grid_mass_flux_on_host(g, dir);
  }
  GridMCTracerBucket *b = find_bucket(g);
  if (b == nullptr || b->flux_grid_size <= 0) {
    return nullptr;
  }
  if (b->flux_device_valid[dir] && b->d_mass_flux[dir] != nullptr) {
    return b->d_mass_flux[dir];
  }
  if (b->flux_host_valid[dir] && b->h_mass_flux[dir] != nullptr) {
    if (b->d_mass_flux[dir] == nullptr) {
      b->d_mass_flux[dir] =
          static_cast<Real *>(enzo::device_pool::alloc_device_slab(b->flux_slab_bytes));
    }
    enzo::device_pool::memcpy_h2d(b->d_mass_flux[dir], b->h_mass_flux[dir],
                                  static_cast<std::size_t>(b->flux_grid_size) * sizeof(Real),
                                  /*level=*/0, enzo::target::FieldGroupIndex::kFluxes);
    b->flux_device_valid[dir] = true;
    return b->d_mass_flux[dir];
  }
  return b->d_mass_flux[dir];
}

// Marks all allocated host directional mass-flux slabs for g as authoritative and
// invalidates their device mirrors after host-side flux writes.
void RankMCTracerStore::mark_grid_mass_flux_host_dirty(grid *g) noexcept {
  if (GridMCTracerBucket *b = find_bucket(g)) {
    for (int d = 0; d < 3; ++d) {
      b->flux_host_valid[d] = (b->h_mass_flux[d] != nullptr);
      b->flux_device_valid[d] = false;
    }
  }
}

// Marks all allocated device directional mass-flux slabs for g as authoritative and
// invalidates their host mirrors after device-side flux writes.
void RankMCTracerStore::mark_grid_mass_flux_device_dirty(grid *g) noexcept {
  if (GridMCTracerBucket *b = find_bucket(g)) {
    for (int d = 0; d < 3; ++d) {
      b->flux_device_valid[d] = (b->d_mass_flux[d] != nullptr);
      b->flux_host_valid[d] = false;
    }
  }
}

void RankMCTracerStore::release_grid_mass_flux(grid *g) noexcept {
  if (GridMCTracerBucket *b = find_bucket(g)) {
    b->release_flux_slabs();
  }
}

// Thread-safely sums tracer counts across all buckets stored on this MPI rank.
// Includes all entries in buckets_ without filtering by LevelArray or MPI sync.
PINT RankMCTracerStore::local_tracer_count() const noexcept {
  std::lock_guard<std::mutex> lk(buckets_mtx_);
  PINT tot = 0;
  for (const auto &kv : buckets_) {
    tot += static_cast<PINT>(kv.second.size());
  }
  return tot;
}

// Sums tracers on locally owned grids present in LevelArray and reduces globally
// via MPI_Allreduce(MPI_SUM). Collective across MPI_COMM_WORLD; ignores any
// orphaned buckets not attached to LevelArray.
PINT RankMCTracerStore::global_tracer_count(LevelHierarchyEntry *LevelArray[]) const {
  std::int64_t loc = 0;
  for (int lvl = 0; lvl < MAX_DEPTH_OF_HIERARCHY; ++lvl) {
    for (LevelHierarchyEntry *tmp = LevelArray[lvl]; tmp != nullptr; tmp = tmp->NextGridThisLevel) {
      grid *g = tmp->GridData;
      if (g != nullptr && g->ReturnProcessorNumber() == MyProcessorNumber) {
        const GridMCTracerBucket *b = find_bucket(g);
        if (b != nullptr) {
          loc += static_cast<std::int64_t>(b->size());
        }
      }
    }
  }
  std::int64_t glob = loc;
#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    MPI_Allreduce(&loc, &glob, 1, MPI_INT64_T, MPI_SUM, MPI_COMM_WORLD);
  }
#endif
  return static_cast<PINT>(glob);
}

// Collectively publishes each grid's owner tracer count into
// SetNumberOfMonteCarloTracers across all ranks for levels >= min_level.
// Relies on non-owners contributing 0 to MPI_Allreduce(MPI_IN_PLACE, ..., MPI_SUM).
int RankMCTracerStore::sync_remote_grid_counts(LevelHierarchyEntry *LevelArray[], int min_level) {
  if (!is_active()) {
    return SUCCESS;
  }
  std::vector<grid *> all_grids;
  for (int lvl = std::max(0, min_level); lvl < MAX_DEPTH_OF_HIERARCHY; ++lvl) {
    for (LevelHierarchyEntry *tmp = LevelArray[lvl]; tmp != nullptr; tmp = tmp->NextGridThisLevel) {
      if (tmp->GridData != nullptr) {
        all_grids.push_back(tmp->GridData);
      }
    }
  }
  if (all_grids.empty()) {
    return SUCCESS;
  }
  std::vector<int> counts(all_grids.size(), 0);
  for (std::size_t idx = 0; idx < all_grids.size(); ++idx) {
    grid *g = all_grids[idx];
    if (g->ReturnProcessorNumber() == MyProcessorNumber) {
      const GridMCTracerBucket *b = find_bucket(g);
      const int cnt = (b != nullptr) ? static_cast<int>(b->size()) : 0;
      g->SetNumberOfMonteCarloTracers(cnt);
      counts[idx] = cnt;
    }
  }
#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    MPI_Allreduce(MPI_IN_PLACE, counts.data(), static_cast<int>(counts.size()), MPI_INT, MPI_SUM,
                  MPI_COMM_WORLD);
  }
#endif
  for (std::size_t idx = 0; idx < all_grids.size(); ++idx) {
    all_grids[idx]->SetNumberOfMonteCarloTracers(counts[idx]);
  }
  return SUCCESS;
}

// Purpose & pipeline role:
//   Populates initial Monte Carlo gas-cell tracers across AMR leaf cells at
//   simulation startup or when AddToRestart is enabled after a restart without
//   stored tracers, then initializes thermodynamic history and syncs grid counts.
//
// Physics, discretization & references:
//   Implements fixed ParticlesPerCell seeding (equal tracer mass cell_mass / N)
//   and mass-weighted packet seeding (TargetPacketMass or global_box_mass /
//   TargetTotalCount) following Genel et al. (2013, arXiv:1305.2195). In mass
//   mode, fractional expectations mu = cell_mass / packet_mass use deterministic
//   Bernoulli rounding via mctp_mix64 on global integer cell coordinates and
//   mctp_uniform01(kMCStreamSeed) so counts are independent of MPI layout.
//   Densities, cell volumes, packet_mass, and tracer masses are in code units;
//   creation box bounds default to DomainLeftEdge/DomainRightEdge in code units.
//
// Algorithm steps:
//   Step 1: Accumulate code-unit leaf-cell gas mass inside [box_lo, box_hi] and
//     reduce via MPI_Allreduce(MPI_SUM) to determine packet_mass.
//   Step 2: Revisit unmasked leaf cells inside [box_lo, box_hi], compute n_create
//     and per-tracer code mass, and stage PendingSeedCell entries.
//   Step 3: Reserve globally disjoint 64-bit unique_ids collectively and append
//     initialized kGasCell records into each owning grid bucket.
//   Step 4: Compute initial thermodynamic history on populated levels, set
//     seeded_or_loaded_, and synchronize remote grid counts.
//
// Residency & conservation invariants:
//   Host-only; calls RequireOnHost(kBaryons, kReadOnly) and uses ScratchScope for
//   per-grid under_mask arrays. Collective across MPI_COMM_WORLD (mass reduction,
//   ID reservation, and count sync). Fixed mode conserves exact cell gas mass;
//   mass mode conserves mass in expectation at uniform packet_mass.
int RankMCTracerStore::seed_initial_tracers(LevelHierarchyEntry *LevelArray[],
                                            TopGridData &MetaData) {
  if (!is_active()) {
    return SUCCESS;
  }
  initialize(MetaData.TopGridRank, MCTracerParams.effective_num_attributes());

  const bool mass_mode = (MCTracerParams.TargetPacketMass > static_cast<Real>(0) ||
                          MCTracerParams.TargetTotalCount > 0);
  if (!mass_mode && MCTracerParams.ParticlesPerCell <= 0) {
    return sync_remote_grid_counts(LevelArray, 0);
  }

  auto &aabb = enzo::particles::HierarchyAABBIndex::instance();
  aabb.ensure_built(LevelArray, 0, MAX_DEPTH_OF_HIERARCHY - 1);

  // Resolve creation sub-box bounds in code length units (default: full domain).
  Coord box_lo[3] = {Coord(0), Coord(0), Coord(0)};
  Coord box_hi[3] = {Coord(1), Coord(1), Coord(1)};
  for (int d = 0; d < rank_ndim_; ++d) {
    box_lo[d] = (MCTracerParams.CreationLeftEdge[d] != FLOAT_UNDEFINED)
                    ? MCTracerParams.CreationLeftEdge[d]
                    : DomainLeftEdge[d];
    box_hi[d] = (MCTracerParams.CreationRightEdge[d] != FLOAT_UNDEFINED)
                    ? MCTracerParams.CreationRightEdge[d]
                    : DomainRightEdge[d];
  }

  // Step 1: Sum code-unit gas mass on unmasked leaf cells inside the creation box.
  double local_box_mass = 0.0;
  for (int lvl = 0; lvl < MAX_DEPTH_OF_HIERARCHY; ++lvl) {
    for (LevelHierarchyEntry *tmp = LevelArray[lvl]; tmp != nullptr; tmp = tmp->NextGridThisLevel) {
      grid *g = tmp->GridData;
      if (g == nullptr || g->ReturnProcessorNumber() != MyProcessorNumber ||
          g->ReturnNumberOfBaryonFields() == 0) {
        continue;
      }
      // Prepare read-only host baryons, scratch temperature (K), CGS units, and Mach.
      g->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
      int DensNum = 0, GENum = 0, Vel1Num = 0, Vel2Num = 0, Vel3Num = 0, TENum = 0;
      if (g->IdentifyPhysicalQuantities(DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum) == FAIL) {
        return FAIL;
      }
      const Real *dens = g->AccessBaryonField(DensNum);
      if (dens == nullptr) {
        continue;
      }
      const GridBoxGeom gm = extract_grid_geom(g);
      enzo::ScratchScope mask_scratch;
      std::uint8_t *under =
          mask_scratch.alloc<std::uint8_t>(static_cast<std::size_t>(gm.total_size));
      build_under_subgrid_mask(gm, lvl, aabb, under);

      // Code-unit cell volume; accumulate only unmasked leaves inside [box_lo, box_hi].
      double cell_vol = 1.0;
      for (int d = 0; d < gm.rank; ++d) {
        cell_vol *= static_cast<double>(gm.dx[d]);
      }

      for (int k = gm.start[2]; k <= gm.end[2]; ++k) {
        for (int j = gm.start[1]; j <= gm.end[1]; ++j) {
          for (int i = gm.start[0]; i <= gm.end[0]; ++i) {
            const int cidx = cell_linear_index(gm, i, j, k);
            if (under[cidx] != 0u) {
              continue;
            }
            Coord cpos[3];
            cell_center_from_ijk(gm, i, j, k, cpos);
            bool in_box = true;
            for (int d = 0; d < gm.rank; ++d) {
              if (cpos[d] < box_lo[d] || cpos[d] > box_hi[d]) {
                in_box = false;
                break;
              }
            }
            if (in_box) {
              local_box_mass += static_cast<double>(dens[cidx]) * cell_vol;
            }
          }
        }
      }
    }
  }

  // Reduce total creation-box mass across ranks and derive code-unit packet_mass.
  double global_box_mass = local_box_mass;
#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    MPI_Allreduce(&local_box_mass, &global_box_mass, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
  }
#endif

  double packet_mass = 0.0;
  if (MCTracerParams.TargetPacketMass > static_cast<Real>(0)) {
    packet_mass = static_cast<double>(MCTracerParams.TargetPacketMass);
  } else if (MCTracerParams.TargetTotalCount > 0 && global_box_mass > 0.0) {
    packet_mass = global_box_mass / static_cast<double>(MCTracerParams.TargetTotalCount);
  }

  // Step 2: Seed unmasked leaf cells with rank-independent Bernoulli rounding.
  struct PendingSeedCell {
    grid *g;
    int lvl;
    int cidx;
    int count;
    Coord pos[3];
    Real per_tracer_mass;
  };
  std::vector<PendingSeedCell> seed_cells;
  PINT local_new_total = 0;
  const std::uint64_t seed64 = static_cast<std::uint64_t>(MCTracerParams.RandomSeed);

  for (int lvl = 0; lvl < MAX_DEPTH_OF_HIERARCHY; ++lvl) {
    for (LevelHierarchyEntry *tmp = LevelArray[lvl]; tmp != nullptr; tmp = tmp->NextGridThisLevel) {
      grid *g = tmp->GridData;
      if (g == nullptr || g->ReturnProcessorNumber() != MyProcessorNumber ||
          g->ReturnNumberOfBaryonFields() == 0) {
        continue;
      }
      int DensNum = 0, GENum = 0, Vel1Num = 0, Vel2Num = 0, Vel3Num = 0, TENum = 0;
      g->IdentifyPhysicalQuantities(DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum);
      const Real *dens = g->AccessBaryonField(DensNum);
      if (dens == nullptr) {
        continue;
      }
      const GridBoxGeom gm = extract_grid_geom(g);
      enzo::ScratchScope mask_scratch;
      std::uint8_t *under =
          mask_scratch.alloc<std::uint8_t>(static_cast<std::size_t>(gm.total_size));
      build_under_subgrid_mask(gm, lvl, aabb, under);

      // g_off maps grid origin onto global integer cell coords for layout-invariant keys.
      double cell_vol = 1.0;
      std::int64_t g_off[3] = {0, 0, 0};
      for (int d = 0; d < gm.rank; ++d) {
        cell_vol *= static_cast<double>(gm.dx[d]);
        g_off[d] = enzo::nint<std::int64_t>((gm.left[d] - DomainLeftEdge[d]) / gm.dx[d]);
      }

      for (int k = gm.start[2]; k <= gm.end[2]; ++k) {
        for (int j = gm.start[1]; j <= gm.end[1]; ++j) {
          for (int i = gm.start[0]; i <= gm.end[0]; ++i) {
            const int cidx = cell_linear_index(gm, i, j, k);
            if (under[cidx] != 0u) {
              continue;
            }
            Coord cpos[3];
            cell_center_from_ijk(gm, i, j, k, cpos);
            bool in_box = true;
            for (int d = 0; d < gm.rank; ++d) {
              if (cpos[d] < box_lo[d] || cpos[d] > box_hi[d]) {
                in_box = false;
                break;
              }
            }
            if (!in_box) {
              continue;
            }

            const double cell_mass = static_cast<double>(dens[cidx]) * cell_vol;
            int n_create = 0;
            Real tr_mass = static_cast<Real>(0);
            // Mass mode: Bernoulli-round cell_mass / packet_mass with mctp_mix64 key.
            // Fixed mode: split cell_mass evenly across ParticlesPerCell tracers.
            if (mass_mode) {
              if (packet_mass <= 0.0 || cell_mass <= 0.0) {
                continue;
              }
              const double mu = cell_mass / packet_mass;
              const int n_floor = static_cast<int>(std::floor(mu));
              const double frac = mu - static_cast<double>(n_floor);
              const std::uint64_t gx = static_cast<std::uint64_t>(g_off[0] + (i - gm.start[0]));
              const std::uint64_t gy = static_cast<std::uint64_t>(g_off[1] + (j - gm.start[1]));
              const std::uint64_t gz = static_cast<std::uint64_t>(g_off[2] + (k - gm.start[2]));
              const PINT cell_key = static_cast<PINT>(
                  mctp_mix64(gx ^ (gy * 0x9e3779b97f4a7c15ULL) ^ (gz * 0xbf58476d1ce4e5b9ULL)));
              const double u =
                  static_cast<double>(mctp_uniform01(seed64, cell_key, 0, lvl, kMCStreamSeed));
              n_create = n_floor + ((u < frac) ? 1 : 0);
              tr_mass = static_cast<Real>(packet_mass);
            } else {
              n_create = MCTracerParams.ParticlesPerCell;
              tr_mass = static_cast<Real>(cell_mass /
                                          static_cast<double>(MCTracerParams.ParticlesPerCell));
            }
            // Queue cell creation request with code-unit center and tracer mass.
            if (n_create > 0) {
              PendingSeedCell sc{};
              sc.g = g;
              sc.lvl = lvl;
              sc.cidx = cidx;
              sc.count = n_create;
              for (int d = 0; d < 3; ++d) {
                sc.pos[d] = cpos[d];
              }
              sc.per_tracer_mass = tr_mass;
              seed_cells.push_back(sc);
              local_new_total += static_cast<PINT>(n_create);
            }
          }
        }
      }
    }
  }

  // Step 3: Reserve globally disjoint 64-bit IDs and append kGasCell records.
  PINT next_uid = allocate_unique_ids_collective(local_new_total);
  for (const auto &sc : seed_cells) {
    GridMCTracerBucket &b = get_or_create_bucket(sc.g);
    b.reserve(b.size() + static_cast<std::size_t>(sc.count), num_attrs_);
    const Coord gtime = sc.g->ReturnTime();
    for (int n = 0; n < sc.count; ++n) {
      MCTracerWirePOD w{};
      w.unique_id = next_uid++;
      w.group_id = 0;
      w.carrier_id = -1;
      for (int d = 0; d < 3; ++d) {
        w.pos[d] = sc.pos[d];
        w.initial_pos[d] = sc.pos[d];
      }
      w.creation_time = gtime;
      w.mass = sc.per_tracer_mass;
      for (int a = 0; a < kMaxMCTracerAttrs; ++a) {
        w.attr[a] = static_cast<Real>(0);
      }
      w.exchange_count = 0;
      w.dst_grid_order_idx = -1;
      w.dst_level = sc.lvl;
      w.dst_cell_idx = sc.cidx;
      w.old_level = static_cast<std::int16_t>(sc.lvl);
      w.carrier_type = static_cast<std::uint8_t>(MCTracerCarrierType::kGasCell);
      w.flags = kMCFlagNone;
      b.append_wire(w, num_attrs_);
    }
  }

  // Step 4: Initialize history attributes, flag seeded state, and sync counts.
  for (int lvl = 0; lvl < MAX_DEPTH_OF_HIERARCHY; ++lvl) {
    if (LevelArray[lvl] != nullptr) {
      if (update_level_thermodynamic_history(LevelArray, lvl) == FAIL) {
        return FAIL;
      }
    }
  }

  seeded_or_loaded_ = true;
  if (sync_remote_grid_counts(LevelArray, 0) == FAIL) {
    return FAIL;
  }
  const PINT glob_total = global_tracer_count(LevelArray);
  if (MyProcessorNumber == ROOT_PROCESSOR && debug) {
    enzo::print("RankMCTracerStore: seeded {} Monte Carlo tracer particles across leaf cells.\n",
                glob_total);
  }
  return SUCCESS;
}

// Extracts all locally owned tracers on levels >= collapse_level into
// stashed_for_rebuild_, clears their grid buckets, and zeroes grid tracer counts
// on every visited grid. Coarse kGasCell tracers (old_level <= lvl) with valid
// dst_cell_idx have w.pos snapped to the cell center and old_level set to lvl so
// subsequent prolongation uses the exact parent cell center.
void RankMCTracerStore::stash_levels_for_rebuild(LevelHierarchyEntry *LevelArray[],
                                                 int collapse_level) {
  if (!is_active()) {
    return;
  }
  for (int lvl = std::max(0, collapse_level); lvl < MAX_DEPTH_OF_HIERARCHY; ++lvl) {
    for (LevelHierarchyEntry *tmp = LevelArray[lvl]; tmp != nullptr; tmp = tmp->NextGridThisLevel) {
      grid *g = tmp->GridData;
      if (g == nullptr) {
        continue;
      }
      if (g->ReturnProcessorNumber() == MyProcessorNumber) {
        GridMCTracerBucket *b = find_bucket(g);
        if (b != nullptr && !b->empty()) {
          const GridBoxGeom gm = extract_grid_geom(g);
          const std::size_t n = b->size();
          stashed_for_rebuild_.reserve(stashed_for_rebuild_.size() + n);
          for (std::size_t idx = 0; idx < n; ++idx) {
            MCTracerWirePOD w = b->extract_wire(idx, num_attrs_);
            if (w.carrier_type == static_cast<std::uint8_t>(MCTracerCarrierType::kGasCell) &&
                w.old_level <= static_cast<std::int16_t>(lvl) && w.dst_cell_idx >= 0 &&
                w.dst_cell_idx < gm.total_size) {
              int ci = 0, cj = 0, ck = 0;
              unpack_linear_cell(gm, w.dst_cell_idx, ci, cj, ck);
              cell_center_from_ijk(gm, ci, cj, ck, w.pos);
              w.old_level = static_cast<std::int16_t>(lvl);
            }
            stashed_for_rebuild_.push_back(w);
          }
          b->clear_tracers();
        }
      }
      g->SetNumberOfMonteCarloTracers(0);
    }
  }
}

// Purpose & pipeline role:
//   Routes tracers from parent_level and stashed_for_rebuild_ onto newly created
//   child_level = parent_level + 1 grids during AMR RebuildHierarchy or static
//   hierarchy redistribution.
//
// Physics, discretization & references:
//   Coarse kGasCell tracers (old_level <= parent_level, tagged kMCFlagNeedsProlong)
//   are placed within the child r^D block (r = RefineBy, capped at 64 entries)
//   covering the parent cell center with probability proportional to positive
//   child baryon density in code units (fallback weight 1 if missing/non-positive),
//   matching Genel et al. (2013, arXiv:1305.2195). Draws use counter-based
//   mctp_uniform01(seed64, unique_id, cur_cycle, child_level, kMCStreamProlong)
//   for determinism independent of MPI arrival order. Finer tracers (old_level >
//   child_level) retain their exact pos and old_level to prevent spatial diffusion.
//
// Algorithm steps:
//   Step 1: Rebuild AABB index for parent/child levels and extract/erase-swap
//     local parent_level tracers covered by any child leaf (snapping coarse gas
//     query positions to parent cell centers).
//   Step 2: Scan stashed_for_rebuild_ and route covered tracers into local or peer
//     child queues via erase-swap.
//   Step 3: Exchange cross-rank arrivals with SparseExchangeNBXCollect
//     (tag kShareMCTracersNbx, arrival order).
//   Step 4: Sort local_arrivals by dst_grid_order_idx so each child grid prepares
//     child_dens once on host, prolong coarse gas tracers by density weight or map
//     fine tracers deterministically, and append to child buckets.
//
// Residency & conservation invariants:
//   Host-only; prepares child kBaryons read-only only when any arrival carries
//   kMCFlagNeedsProlong. Collective when NumberOfProcessors > 1 (AABB build and
//   NBX exchange). Strictly conserves tracer count across routing and transfer;
//   grid tracer counts are synced later by flush_stashed_to_leaf_levels.
int RankMCTracerStore::prolong_and_commit_subgrids(LevelHierarchyEntry *LevelArray[],
                                                   const TopGridData *MetaData, int parent_level) {
  if (!is_active() || parent_level < 0 || parent_level + 1 >= MAX_DEPTH_OF_HIERARCHY) {
    return SUCCESS;
  }
  const int child_level = parent_level + 1;
  if (LevelArray[child_level] == nullptr) {
    return SUCCESS;
  }

  auto &aabb = enzo::particles::HierarchyAABBIndex::instance();
  aabb.invalidate_level(parent_level);
  aabb.invalidate_level(child_level);
  aabb.ensure_built(LevelArray, parent_level, child_level);
  if (aabb.num_grids_on_level(child_level) <= 0) {
    return SUCCESS;
  }

  const auto &child_leaves = aabb.level_leaves(child_level);
  std::map<int, std::vector<MCTracerWirePOD>> peer_sends;
  std::vector<MCTracerWirePOD> local_arrivals;
  std::vector<int> cand_scratch;

  // Route a tracer to child leaf child_li (local queue or peer_sends) and mark
  // kMCFlagNeedsProlong only when descending from a coarser leaf resolution.
  auto route_to_child = [&](MCTracerWirePOD &w, int child_li, bool from_coarse_leaf) {
    const auto &clf = child_leaves[static_cast<std::size_t>(child_li)];
    w.dst_level = child_level;
    w.dst_grid_order_idx = clf.level_order_idx;
    w.dst_cell_idx = -1;
    if (from_coarse_leaf) {
      w.flags = static_cast<std::uint8_t>(w.flags | kMCFlagNeedsProlong);
    } else {
      w.flags = static_cast<std::uint8_t>(w.flags & ~kMCFlagNeedsProlong);
    }
    if (clf.owner_proc == MyProcessorNumber) {
      local_arrivals.push_back(w);
    } else {
      peer_sends[clf.owner_proc].push_back(w);
    }
  };

  // Step 1: Extract tracers currently residing on local parent_level grids.
  for (LevelHierarchyEntry *tmp = LevelArray[parent_level]; tmp != nullptr;
       tmp = tmp->NextGridThisLevel) {
    grid *pg = tmp->GridData;
    if (pg == nullptr || pg->ReturnProcessorNumber() != MyProcessorNumber) {
      continue;
    }
    GridMCTracerBucket *pb = find_bucket(pg);
    if (pb == nullptr || pb->empty()) {
      continue;
    }
    const GridBoxGeom pgm = extract_grid_geom(pg);
    std::size_t idx = 0;
    while (idx < pb->size()) {
      Coord qpos[3] = {pb->pos[0][idx], pb->pos[1][idx], pb->pos[2][idx]};
      const bool was_coarse_leaf = (pb->old_level[idx] <= static_cast<std::int16_t>(parent_level));
      if (was_coarse_leaf &&
          pb->carrier_type[idx] == static_cast<std::uint8_t>(MCTracerCarrierType::kGasCell) &&
          pb->cell_idx[idx] >= 0 && pb->cell_idx[idx] < pgm.total_size) {
        int ci = 0, cj = 0, ck = 0;
        unpack_linear_cell(pgm, pb->cell_idx[idx], ci, cj, ck);
        cell_center_from_ijk(pgm, ci, cj, ck, qpos);
      }
      const int child_li = find_covering_leaf_on_level(aabb, child_level, qpos, cand_scratch);
      if (child_li >= 0) {
        MCTracerWirePOD w = pb->extract_wire(idx, num_attrs_);
        for (int d = 0; d < 3; ++d) {
          w.pos[d] = qpos[d];
        }
        route_to_child(w, child_li, was_coarse_leaf && w.carrier_type == 0u);
        pb->erase_swap(idx, num_attrs_);
      } else {
        ++idx;
      }
    }
  }

  // Step 2: Route covered stashed tracers (from old levels >= base_level + 1).
  std::size_t sidx = 0;
  while (sidx < stashed_for_rebuild_.size()) {
    MCTracerWirePOD &sw = stashed_for_rebuild_[sidx];
    const int child_li = find_covering_leaf_on_level(aabb, child_level, sw.pos, cand_scratch);
    if (child_li >= 0) {
      MCTracerWirePOD w = sw;
      const bool needs_prolong =
          (w.old_level <= static_cast<std::int16_t>(parent_level) &&
           w.carrier_type == static_cast<std::uint8_t>(MCTracerCarrierType::kGasCell));
      route_to_child(w, child_li, needs_prolong);
      stashed_for_rebuild_[sidx] = stashed_for_rebuild_.back();
      stashed_for_rebuild_.pop_back();
    } else {
      ++sidx;
    }
  }

// Step 3: Exchange remote child arrivals via NBX (appended in arrival order).
#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    enzo::mpi::SparseExchangeNBXCollect<MCTracerWirePOD>(
        peer_sends, enzo::mpi::Tag::kShareMCTracersNbx, MPI_COMM_WORLD, local_arrivals);
  }
#endif

  if (local_arrivals.empty()) {
    return SUCCESS;
  }

  // Step 4: Build order_idx -> grid* map and commit sorted child arrivals.
  std::vector<grid *> child_order_grids;
  for (LevelHierarchyEntry *tmp = LevelArray[child_level]; tmp != nullptr;
       tmp = tmp->NextGridThisLevel) {
    child_order_grids.push_back(tmp->GridData);
  }

  const int ref_by = (RefineBy > 1) ? RefineBy : 2;
  const std::uint64_t seed64 = static_cast<std::uint64_t>(MCTracerParams.RandomSeed);
  const int cur_cycle = (MetaData != nullptr) ? MetaData->CycleNumber : 0;

  // Sort arrivals by destination grid so each child grid's density field is prepared once.
  std::sort(local_arrivals.begin(), local_arrivals.end(),
            [](const MCTracerWirePOD &a, const MCTracerWirePOD &b) {
              return a.dst_grid_order_idx < b.dst_grid_order_idx;
            });

  std::size_t begin = 0;
  while (begin < local_arrivals.size()) {
    const int g_ord = local_arrivals[begin].dst_grid_order_idx;
    std::size_t end = begin + 1;
    while (end < local_arrivals.size() && local_arrivals[end].dst_grid_order_idx == g_ord) {
      ++end;
    }
    if (g_ord < 0 || g_ord >= static_cast<int>(child_order_grids.size())) {
      ENZO_VFAIL("RankMCTracerStore::prolong_and_commit_subgrids: invalid child grid order {}.\n",
                 g_ord);
    }
    grid *cg = child_order_grids[static_cast<std::size_t>(g_ord)];
    const GridBoxGeom cgm = extract_grid_geom(cg);
    GridMCTracerBucket &cb = get_or_create_bucket(cg);
    cb.reserve(cb.size() + (end - begin), num_attrs_);

    // Touch host baryons only if at least one arrival on cg needs prolongation.
    bool any_prolong = false;
    for (std::size_t k = begin; k < end; ++k) {
      if ((local_arrivals[k].flags & kMCFlagNeedsProlong) != 0u) {
        any_prolong = true;
        break;
      }
    }
    const Real *child_dens = nullptr;
    if (any_prolong && cg->ReturnNumberOfBaryonFields() > 0) {
      cg->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
      int DensNum = 0, GENum = 0, Vel1Num = 0, Vel2Num = 0, Vel3Num = 0, TENum = 0;
      cg->IdentifyPhysicalQuantities(DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum);
      child_dens = cg->AccessBaryonField(DensNum);
    }

    const int rx = (cgm.rank >= 1) ? ref_by : 1;
    const int ry = (cgm.rank >= 2) ? ref_by : 1;
    const int rz = (cgm.rank >= 3) ? ref_by : 1;

    for (std::size_t k = begin; k < end; ++k) {
      MCTracerWirePOD w = local_arrivals[k];
      if ((w.flags & kMCFlagNeedsProlong) != 0u &&
          w.carrier_type == static_cast<std::uint8_t>(MCTracerCarrierType::kGasCell)) {
        // w.pos is the coarse parent cell center; locate the r^D child block [base_ijk, +r).
        int base_ijk[3] = {cgm.start[0], cgm.start[1], cgm.start[2]};
        const int r_arr[3] = {rx, ry, rz};
        for (int d = 0; d < cgm.rank && d < 3; ++d) {
          const Coord parent_dx = cgm.dx[d] * static_cast<Coord>(r_arr[d]);
          const Coord parent_left = w.pos[d] - static_cast<Coord>(0.5) * parent_dx;
          int ai = enzo::nint<int>((parent_left - cgm.left[d]) / cgm.dx[d]);
          ai = std::clamp(ai, 0, std::max(0, cgm.active[d] - r_arr[d]));
          base_ijk[d] = cgm.start[d] + ai;
        }

        // Gather up to 64 child cells in the r^D block (covers RefineBy <= 4 in 3D);
        // fall back to unit weight when child density is missing or non-positive.
        int sub_cells[64];
        Real sub_weights[64];
        int n_sub = 0;
        Real w_sum = static_cast<Real>(0);
        for (int oz = 0; oz < rz; ++oz) {
          for (int oy = 0; oy < ry; ++oy) {
            for (int ox = 0; ox < rx; ++ox) {
              if (n_sub >= 64) {
                break;
              }
              const int ci = std::min(cgm.end[0], base_ijk[0] + ox);
              const int cj = std::min(cgm.end[1], base_ijk[1] + oy);
              const int ck = std::min(cgm.end[2], base_ijk[2] + oz);
              const int cidx = cell_linear_index(cgm, ci, cj, ck);
              const Real rho = (child_dens != nullptr && child_dens[cidx] > static_cast<Real>(0))
                                   ? child_dens[cidx]
                                   : static_cast<Real>(1);
              sub_cells[n_sub] = cidx;
              sub_weights[n_sub] = rho;
              w_sum += rho;
              ++n_sub;
            }
          }
        }

        // Deterministic density-weighted draw keyed by unique_id (order-independent).
        int chosen_cell = (n_sub > 0) ? sub_cells[0] : resolve_active_cell_from_pos(cgm, w.pos);
        if (n_sub > 1 && w_sum > static_cast<Real>(0)) {
          const Real target =
              mctp_uniform01(seed64, w.unique_id, cur_cycle, child_level, kMCStreamProlong) * w_sum;
          Real accum = static_cast<Real>(0);
          chosen_cell = sub_cells[n_sub - 1];
          for (int s = 0; s < n_sub; ++s) {
            accum += sub_weights[s];
            if (target < accum) {
              chosen_cell = sub_cells[s];
              break;
            }
          }
        }
        w.dst_cell_idx = chosen_cell;
        int fi = 0, fj = 0, fk = 0;
        unpack_linear_cell(cgm, chosen_cell, fi, fj, fk);
        cell_center_from_ijk(cgm, fi, fj, fk, w.pos);
        w.old_level = static_cast<std::int16_t>(child_level);
        w.flags = static_cast<std::uint8_t>(w.flags & ~kMCFlagNeedsProlong);
      } else if (w.carrier_type == static_cast<std::uint8_t>(MCTracerCarrierType::kGasCell)) {
        // Already at >= child_level resolution: map deterministically without overwriting fine pos
        // when w.old_level > child_level so deeper child levels place it without diffusion.
        w.dst_cell_idx = resolve_active_cell_from_pos(cgm, w.pos);
        if (w.old_level <= static_cast<std::int16_t>(child_level)) {
          int fi = 0, fj = 0, fk = 0;
          unpack_linear_cell(cgm, w.dst_cell_idx, fi, fj, fk);
          cell_center_from_ijk(cgm, fi, fj, fk, w.pos);
          w.old_level = static_cast<std::int16_t>(child_level);
        }
      }
      cb.append_wire(w, num_attrs_);
    }

    begin = end;
  }

  return SUCCESS;
}

// Purpose & pipeline role:
//   Flushes all remaining entries in stashed_for_rebuild_ onto their deepest
//   surviving leaf grids in [base_level, max_lvl] after AMR rebuild or static
//   redistribution, normalizes derefined tracers, and syncs remote grid counts.
//
// Physics & discretization:
//   Searches levels top-down (max_lvl down to base_level) so derefined tracers
//   land on the finest grid covering code-unit pos. Gas-cell tracers are snapped
//   to the resolved active cell center with old_level updated to the host level,
//   preventing stale fine-level coordinates from persisting after derefinement.
//
// Algorithm steps:
//   Step 1: Ensure AABB index spans [base_level, MAX_DEPTH_OF_HIERARCHY - 1] and
//     route each stashed tracer to its deepest covering leaf (ENZO_VFAIL if
//     outside the hierarchy), then clear stashed_for_rebuild_.
//   Step 2: Exchange cross-rank routed tracers via SparseExchangeNBXCollect
//     (tag kShareMCTracersNbx).
//   Step 3: Build per-level order_idx -> grid* tables and append local_arrivals
//     to destination buckets, snapping kGasCell tracers to active cell centers.
//   Step 4: Sweep local grids on [base_level, max_lvl] to snap derefined tracers
//     whose old_level != lvl, then call sync_remote_grid_counts.
//
// Residency & conservation invariants:
//   Host-only; collective across MPI_COMM_WORLD (NBX exchange and count sync).
//   Strictly conserves tracer count across stash flush and derefinement; throws
//   ENZO_VFAIL rather than silently dropping out-of-domain tracers.
int RankMCTracerStore::flush_stashed_to_leaf_levels(LevelHierarchyEntry *LevelArray[],
                                                    const TopGridData * /*MetaData*/,
                                                    int base_level) {
  if (!is_active()) {
    return SUCCESS;
  }
  auto &aabb = enzo::particles::HierarchyAABBIndex::instance();
  aabb.ensure_built(LevelArray, std::max(0, base_level), MAX_DEPTH_OF_HIERARCHY - 1);
  const int max_lvl = std::max(base_level, aabb.max_populated_level());

  std::map<int, std::vector<MCTracerWirePOD>> peer_sends;
  std::vector<MCTracerWirePOD> local_arrivals;
  std::vector<int> cand_scratch;

  // Step 1: Route each stashed tracer to its deepest covering leaf level.
  for (MCTracerWirePOD &w : stashed_for_rebuild_) {
    int chosen_lvl = -1;
    int chosen_li = -1;
    for (int lvl = max_lvl; lvl >= std::max(0, base_level); --lvl) {
      const int li = find_covering_leaf_on_level(aabb, lvl, w.pos, cand_scratch);
      if (li >= 0) {
        chosen_lvl = lvl;
        chosen_li = li;
        break;
      }
    }
    if (chosen_lvl < 0 || chosen_li < 0) {
      ENZO_VFAIL(
          "RankMCTracerStore::flush_stashed_to_leaf_levels: tracer {} outside hierarchy at "
          "({}, {}, {}).\n",
          w.unique_id, enzo::full_prec(w.pos[0]), enzo::full_prec(w.pos[1]),
          enzo::full_prec(w.pos[2]));
    }
    const auto &lf = aabb.level_leaves(chosen_lvl)[static_cast<std::size_t>(chosen_li)];
    w.dst_level = chosen_lvl;
    w.dst_grid_order_idx = lf.level_order_idx;
    w.dst_cell_idx = -1;
    w.old_level = static_cast<std::int16_t>(chosen_lvl);
    w.flags = static_cast<std::uint8_t>(w.flags & ~kMCFlagNeedsProlong);
    if (lf.owner_proc == MyProcessorNumber) {
      local_arrivals.push_back(w);
    } else {
      peer_sends[lf.owner_proc].push_back(w);
    }
  }
  stashed_for_rebuild_.clear();

// Step 2: Exchange remote stashed tracers via SparseExchangeNBXCollect.
#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    enzo::mpi::SparseExchangeNBXCollect<MCTracerWirePOD>(
        peer_sends, enzo::mpi::Tag::kShareMCTracersNbx, MPI_COMM_WORLD, local_arrivals);
  }
#endif

  // Step 3: Index destination grids by level order and insert local arrivals.
  if (!local_arrivals.empty()) {
    std::vector<grid *> level_grids[MAX_DEPTH_OF_HIERARCHY];
    for (int lvl = std::max(0, base_level); lvl <= max_lvl; ++lvl) {
      for (LevelHierarchyEntry *tmp = LevelArray[lvl]; tmp != nullptr;
           tmp = tmp->NextGridThisLevel) {
        level_grids[lvl].push_back(tmp->GridData);
      }
    }
    for (MCTracerWirePOD &w : local_arrivals) {
      grid *dg = level_grids[w.dst_level][static_cast<std::size_t>(w.dst_grid_order_idx)];
      const GridBoxGeom dgm = extract_grid_geom(dg);
      if (w.carrier_type == static_cast<std::uint8_t>(MCTracerCarrierType::kGasCell)) {
        w.dst_cell_idx = resolve_active_cell_from_pos(dgm, w.pos);
        int fi = 0, fj = 0, fk = 0;
        unpack_linear_cell(dgm, w.dst_cell_idx, fi, fj, fk);
        cell_center_from_ijk(dgm, fi, fj, fk, w.pos);
      }
      w.old_level = static_cast<std::int16_t>(w.dst_level);
      get_or_create_bucket(dg).append_wire(w, num_attrs_);
    }
  }

  // Step 4: Normalize derefined tracers landed on intermediate levels (old_level != lvl).
  for (int lvl = std::max(0, base_level); lvl <= max_lvl; ++lvl) {
    for (LevelHierarchyEntry *tmp = LevelArray[lvl]; tmp != nullptr; tmp = tmp->NextGridThisLevel) {
      grid *g = tmp->GridData;
      if (g == nullptr || g->ReturnProcessorNumber() != MyProcessorNumber) {
        continue;
      }
      GridMCTracerBucket *b = find_bucket(g);
      if (b == nullptr || b->empty()) {
        continue;
      }
      const GridBoxGeom gm = extract_grid_geom(g);
      const std::size_t n = b->size();
      for (std::size_t idx = 0; idx < n; ++idx) {
        // Keep valid cell_idx; resolve from pos only if out of bounds, then snap center.
        if (b->old_level[idx] != static_cast<std::int16_t>(lvl)) {
          b->old_level[idx] = static_cast<std::int16_t>(lvl);
          if (b->carrier_type[idx] == static_cast<std::uint8_t>(MCTracerCarrierType::kGasCell)) {
            const Coord qpos[3] = {b->pos[0][idx], b->pos[1][idx], b->pos[2][idx]};
            const int cidx = (b->cell_idx[idx] >= 0 && b->cell_idx[idx] < gm.total_size)
                                 ? b->cell_idx[idx]
                                 : resolve_active_cell_from_pos(gm, qpos);
            b->cell_idx[idx] = cidx;
            int fi = 0, fj = 0, fk = 0;
            unpack_linear_cell(gm, cidx, fi, fj, fk);
            Coord cpos[3];
            cell_center_from_ijk(gm, fi, fj, fk, cpos);
            for (int d = 0; d < 3; ++d) {
              b->pos[d][idx] = cpos[d];
            }
          }
        }
      }
    }
  }

  return sync_remote_grid_counts(LevelArray, base_level);
}

// Re-bins tracers across an unchanged hierarchy from base_level upward by reusing
// stash_levels_for_rebuild, per-level prolong_and_commit_subgrids, and
// flush_stashed_to_leaf_levels. Collective across MPI_COMM_WORLD.
int RankMCTracerStore::redistribute_static_hierarchy(LevelHierarchyEntry *LevelArray[],
                                                     const TopGridData *MetaData, int base_level) {
  if (!is_active()) {
    return SUCCESS;
  }
  stash_levels_for_rebuild(LevelArray, base_level);
  for (int lvl = std::max(0, base_level); lvl < MAX_DEPTH_OF_HIERARCHY - 1; ++lvl) {
    if (LevelArray[lvl] == nullptr || LevelArray[lvl + 1] == nullptr) {
      break;
    }
    if (prolong_and_commit_subgrids(LevelArray, MetaData, lvl) == FAIL) {
      return FAIL;
    }
  }
  return flush_stashed_to_leaf_levels(LevelArray, MetaData, base_level);
}

// Splits tracers owned by OldGrid across SubGrids[0..NumberOfSubgrids), clears
// OldGrid, and broadcasts resulting per-subgrid counts from OldGrid's owning rank
// via MPI_Bcast. Collective across MPI_COMM_WORLD when NumberOfProcessors > 1.
int RankMCTracerStore::partition_grid_to_subgrids(grid *OldGrid, grid *const *SubGrids,
                                                  int NumberOfSubgrids) {
  if (!is_active() || OldGrid == nullptr || SubGrids == nullptr || NumberOfSubgrids <= 0) {
    return SUCCESS;
  }
  if (MyProcessorNumber == OldGrid->ReturnProcessorNumber()) {
    GridMCTracerBucket *ob = find_bucket(OldGrid);
    if (ob != nullptr && !ob->empty()) {
      const GridBoxGeom ogm = extract_grid_geom(OldGrid);
      std::vector<GridBoxGeom> sgms(static_cast<std::size_t>(NumberOfSubgrids));
      for (int sg = 0; sg < NumberOfSubgrids; ++sg) {
        if (SubGrids[sg] != nullptr) {
          sgms[static_cast<std::size_t>(sg)] = extract_grid_geom(SubGrids[sg]);
        }
      }
      // Refresh kGasCell positions to OldGrid cell centers and assign each tracer
      // to the first subgrid whose PointInGrid test succeeds.
      const std::size_t n = ob->size();
      for (std::size_t k = 0; k < n; ++k) {
        MCTracerWirePOD w = ob->extract_wire(k, num_attrs_);
        if (w.carrier_type == static_cast<std::uint8_t>(MCTracerCarrierType::kGasCell) &&
            w.dst_cell_idx >= 0 && w.dst_cell_idx < ogm.total_size) {
          int ci = 0, cj = 0, ck = 0;
          unpack_linear_cell(ogm, w.dst_cell_idx, ci, cj, ck);
          cell_center_from_ijk(ogm, ci, cj, ck, w.pos);
        }
        for (int sg = 0; sg < NumberOfSubgrids; ++sg) {
          grid *dst_g = SubGrids[sg];
          if (dst_g != nullptr && dst_g->PointInGrid(w.pos)) {
            const GridBoxGeom &dgm = sgms[static_cast<std::size_t>(sg)];
            if (w.carrier_type == static_cast<std::uint8_t>(MCTracerCarrierType::kGasCell)) {
              w.dst_cell_idx = resolve_active_cell_from_pos(dgm, w.pos);
            }
            get_or_create_bucket(dst_g).append_wire(w, num_attrs_);
            break;
          }
        }
      }
      ob->clear_tracers();
      OldGrid->SetNumberOfMonteCarloTracers(0);
    }
  }
  // Broadcast per-subgrid tracer counts from OldGrid's owner so metadata stays synced.
  std::vector<int> sub_counts(static_cast<std::size_t>(NumberOfSubgrids), 0);
  if (MyProcessorNumber == OldGrid->ReturnProcessorNumber()) {
    for (int sg = 0; sg < NumberOfSubgrids; ++sg) {
      const GridMCTracerBucket *sb = find_bucket(SubGrids[sg]);
      sub_counts[static_cast<std::size_t>(sg)] = (sb != nullptr) ? static_cast<int>(sb->size()) : 0;
    }
  }
#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    MPI_Bcast(sub_counts.data(), NumberOfSubgrids, MPI_INT, OldGrid->ReturnProcessorNumber(),
              MPI_COMM_WORLD);
  }
#endif
  for (int sg = 0; sg < NumberOfSubgrids; ++sg) {
    if (SubGrids[sg] != nullptr) {
      SubGrids[sg]->SetNumberOfMonteCarloTracers(sub_counts[static_cast<std::size_t>(sg)]);
    }
  }
  return SUCCESS;
}

// Collectively migrates tracer buckets for Grids[0..NumberOfGrids) whose owner
// changes to NewProcessorNumber[i] via SparseExchangeNBXCollect (tag
// kShareMCTracersNbx), then syncs all grid counts via MPI_Allreduce(MPI_SUM).
// No-op if inactive, serial, or no grid changes owner.
int RankMCTracerStore::migrate_standalone_grids(grid *const *Grids, const int *NewProcessorNumber,
                                                int NumberOfGrids) {
  if (!is_active() || NumberOfProcessors <= 1 || NumberOfGrids <= 0 || Grids == nullptr ||
      NewProcessorNumber == nullptr) {
    return SUCCESS;
  }

  bool any_move = false;
  for (int i = 0; i < NumberOfGrids; ++i) {
    if (Grids[i] != nullptr && Grids[i]->ReturnProcessorNumber() != NewProcessorNumber[i]) {
      any_move = true;
      break;
    }
  }
  if (!any_move) {
    return SUCCESS;
  }

  // Pack outgoing local buckets tagged with Grids array index, then detach locally.
  std::map<int, std::vector<MCTracerWirePOD>> peer_sends;
  for (int i = 0; i < NumberOfGrids; ++i) {
    grid *g = Grids[i];
    if (g == nullptr) {
      continue;
    }
    const int old_proc = g->ReturnProcessorNumber();
    const int new_proc = NewProcessorNumber[i];
    if (old_proc == MyProcessorNumber && new_proc != MyProcessorNumber) {
      GridMCTracerBucket *b = find_bucket(g);
      if (b != nullptr && !b->empty()) {
        auto &vec = peer_sends[new_proc];
        const std::size_t n = b->size();
        vec.reserve(vec.size() + n);
        for (std::size_t k = 0; k < n; ++k) {
          MCTracerWirePOD w = b->extract_wire(k, num_attrs_);
          w.dst_grid_order_idx = i;
          vec.push_back(w);
        }
      }
      detach_destroyed_grid(g);
    }
  }

  // Receive remote tracers via NBX and resolve dst_cell_idx for kGasCell entries.
  std::vector<MCTracerWirePOD> arrived;
#ifdef USE_MPI
  enzo::mpi::SparseExchangeNBXCollect<MCTracerWirePOD>(
      peer_sends, enzo::mpi::Tag::kShareMCTracersNbx, MPI_COMM_WORLD, arrived);
#endif

  for (const MCTracerWirePOD &w : arrived) {
    if (w.dst_grid_order_idx >= 0 && w.dst_grid_order_idx < NumberOfGrids &&
        Grids[w.dst_grid_order_idx] != nullptr) {
      grid *dg = Grids[w.dst_grid_order_idx];
      GridMCTracerBucket &db = get_or_create_bucket(dg);
      MCTracerWirePOD wc = w;
      if (wc.dst_cell_idx < 0 &&
          wc.carrier_type == static_cast<std::uint8_t>(MCTracerCarrierType::kGasCell)) {
        const GridBoxGeom dgm = extract_grid_geom(dg);
        wc.dst_cell_idx = resolve_active_cell_from_pos(dgm, wc.pos);
      }
      db.append_wire(wc, num_attrs_);
    }
  }

  // Sync grid tracer counts globally (non-owners contribute 0 to MPI_SUM).
  std::vector<int> counts(static_cast<std::size_t>(NumberOfGrids), 0);
  for (int i = 0; i < NumberOfGrids; ++i) {
    grid *g = Grids[i];
    if (g != nullptr && NewProcessorNumber[i] == MyProcessorNumber) {
      const GridMCTracerBucket *b = find_bucket(g);
      counts[static_cast<std::size_t>(i)] = (b != nullptr) ? static_cast<int>(b->size()) : 0;
    }
  }
#ifdef USE_MPI
  MPI_Allreduce(MPI_IN_PLACE, counts.data(), NumberOfGrids, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
#endif
  for (int i = 0; i < NumberOfGrids; ++i) {
    if (Grids[i] != nullptr) {
      Grids[i]->SetNumberOfMonteCarloTracers(counts[static_cast<std::size_t>(i)]);
    }
  }
  return SUCCESS;
}

// Extracts grid* pointers from GridHierarchyPointer[0..NumberOfGrids) and
// forwards load-balanced slice migration to migrate_standalone_grids.
// Collective across MPI_COMM_WORLD when NumberOfProcessors > 1.
int RankMCTracerStore::migrate_load_balanced_slices(HierarchyEntry *const GridHierarchyPointer[],
                                                    const int *NewProcessorNumber,
                                                    int NumberOfGrids) {
  if (!is_active() || NumberOfProcessors <= 1 || NumberOfGrids <= 0 ||
      GridHierarchyPointer == nullptr || NewProcessorNumber == nullptr) {
    return SUCCESS;
  }
  std::vector<grid *> grids(static_cast<std::size_t>(NumberOfGrids), nullptr);
  for (int i = 0; i < NumberOfGrids; ++i) {
    grids[static_cast<std::size_t>(i)] =
        (GridHierarchyPointer[i] != nullptr) ? GridHierarchyPointer[i]->GridData : nullptr;
  }
  return migrate_standalone_grids(grids.data(), NewProcessorNumber, NumberOfGrids);
}

// Collectively gathers tracers from OldGrids[0..NumberOfOldGrids) into NewGrid on
// NewProc via SparseExchangeNBXCollect (tag kSendMCTracers), clears and repopulates
// NewGrid on NewProc, and broadcasts the final count via MPI_Bcast. Leaves old-grid
// buckets untouched until those grids are destroyed.
int RankMCTracerStore::gather_grids_to_target(grid *const *OldGrids, int NumberOfOldGrids,
                                              grid *NewGrid, int NewProc) {
  if (!is_active() || NumberOfOldGrids <= 0 || OldGrids == nullptr || NewGrid == nullptr) {
    return SUCCESS;
  }

  // Refresh local kGasCell positions to old cell centers and stage for NewProc.
  std::map<int, std::vector<MCTracerWirePOD>> peer_sends;
  std::vector<MCTracerWirePOD> arrived;
  for (int i = 0; i < NumberOfOldGrids; ++i) {
    grid *og = OldGrids[i];
    if (og == nullptr || og->ReturnProcessorNumber() != MyProcessorNumber) {
      continue;
    }
    const GridMCTracerBucket *ob = find_bucket(og);
    if (ob == nullptr || ob->empty()) {
      continue;
    }
    const GridBoxGeom ogm = extract_grid_geom(og);
    const std::size_t n = ob->size();
    for (std::size_t k = 0; k < n; ++k) {
      MCTracerWirePOD w = ob->extract_wire(k, num_attrs_);
      if (w.carrier_type == static_cast<std::uint8_t>(MCTracerCarrierType::kGasCell) &&
          w.dst_cell_idx >= 0 && w.dst_cell_idx < ogm.total_size) {
        int ci = 0, cj = 0, ck = 0;
        unpack_linear_cell(ogm, w.dst_cell_idx, ci, cj, ck);
        cell_center_from_ijk(ogm, ci, cj, ck, w.pos);
      }
      if (NewProc == MyProcessorNumber) {
        arrived.push_back(w);
      } else {
        peer_sends[NewProc].push_back(w);
      }
    }
  }

// Exchange remote old-grid tracers to NewProc via SparseExchangeNBXCollect.
#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    enzo::mpi::SparseExchangeNBXCollect<MCTracerWirePOD>(peer_sends, enzo::mpi::Tag::kSendMCTracers,
                                                         MPI_COMM_WORLD, arrived);
  }
#endif

  // Rebuild NewGrid's bucket on NewProc with resolved cell indices; broadcast count.
  int total_gathered = static_cast<int>(arrived.size());
  if (MyProcessorNumber == NewProc) {
    GridMCTracerBucket &nb = get_or_create_bucket(NewGrid);
    nb.clear_tracers();
    nb.reserve(arrived.size(), num_attrs_);
    const GridBoxGeom ngm = extract_grid_geom(NewGrid);
    for (MCTracerWirePOD &w : arrived) {
      if (w.carrier_type == static_cast<std::uint8_t>(MCTracerCarrierType::kGasCell)) {
        w.dst_cell_idx = resolve_active_cell_from_pos(ngm, w.pos);
      }
      nb.append_wire(w, num_attrs_);
    }
  } else {
    total_gathered = 0;
  }
#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    MPI_Bcast(&total_gathered, 1, MPI_INT, NewProc, MPI_COMM_WORLD);
  }
#endif
  NewGrid->SetNumberOfMonteCarloTracers(total_gathered);
  return SUCCESS;
}

// Records disk_grid_id and procfilename for grid g in restart_sources_ to support
// deferred /RankMCTracers restart loading. No-op if either pointer is null.
void RankMCTracerStore::remember_grid_input_source(grid *g, int disk_grid_id,
                                                   const char *procfilename) {
  if (g == nullptr || procfilename == nullptr) {
    return;
  }
  RestartGridSource src{};
  src.grid_ptr = g;
  src.disk_grid_id = disk_grid_id;
  src.proc_filename = procfilename;
  restart_sources_.push_back(std::move(src));
}

// Updates peak thermodynamic history attributes for locally owned kGasCell tracers
// on level when RecordHistory > 0 and num_attrs_ > 0. Stores peak temperature (K),
// peak density (g cm^-3, using DensityUnits with 1.0 fallback if non-positive), and
// when RecordHistory >= 2 also peak-temperature code time and dimensionless Mach
// number (when ShockMethod > 0). Host-only; reads kBaryons read-only.
int RankMCTracerStore::update_level_thermodynamic_history(LevelHierarchyEntry *LevelArray[],
                                                          int level) {
  if (!is_active() || MCTracerParams.RecordHistory <= 0 || num_attrs_ <= 0) {
    return SUCCESS;
  }

  for (LevelHierarchyEntry *tmp = LevelArray[level]; tmp != nullptr; tmp = tmp->NextGridThisLevel) {
    grid *g = tmp->GridData;
    if (g == nullptr || g->ReturnProcessorNumber() != MyProcessorNumber ||
        g->ReturnNumberOfBaryonFields() == 0) {
      continue;
    }
    GridMCTracerBucket *b = find_bucket(g);
    if (b == nullptr || b->empty()) {
      continue;
    }

    // Prepare read-only host baryons, scratch temperature (K), CGS units, and Mach.
    g->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
    int DensNum = 0, GENum = 0, Vel1Num = 0, Vel2Num = 0, Vel3Num = 0, TENum = 0;
    if (g->IdentifyPhysicalQuantities(DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum) == FAIL) {
      return FAIL;
    }
    const Real *dens = g->AccessBaryonField(DensNum);
    if (dens == nullptr) {
      continue;
    }

    const int gsz = g->GetGridSize();
    enzo::ScratchScope temp_scratch;
    Real *temp_field = temp_scratch.alloc<Real>(static_cast<std::size_t>(gsz));
    if (g->ComputeTemperatureField(temp_field) == FAIL) {
      return FAIL;
    }

    Real DensityUnits = 1, LengthUnits = 1, TemperatureUnits = 1, TimeUnits = 1, VelocityUnits = 1;
    if (GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits,
                 g->ReturnTime()) == FAIL) {
      return FAIL;
    }

    const Real *mach_field = nullptr;
    if (MCTracerParams.RecordHistory >= 2 && num_attrs_ >= 3 && ShockMethod > 0) {
      int MachNum = -1, PSTempNum = -1, PSDenNum = -1;
      if (g->IdentifyShockSpeciesFields(MachNum, PSTempNum, PSDenNum) == SUCCESS && MachNum >= 0) {
        mach_field = g->AccessBaryonField(MachNum);
      }
    }

    // Update monotonic peaks (K, g cm^-3, Mach) and last peak-temperature code time.
    const Real eff_dens_units =
        (DensityUnits > static_cast<Real>(0)) ? DensityUnits : static_cast<Real>(1);
    const Real cur_time_r = static_cast<Real>(g->ReturnTime());
    const std::size_t n = b->size();
    for (std::size_t idx = 0; idx < n; ++idx) {
      if (b->carrier_type[idx] != static_cast<std::uint8_t>(MCTracerCarrierType::kGasCell)) {
        continue;
      }
      const int c = b->cell_idx[idx];
      if (c < 0 || c >= gsz) {
        continue;
      }
      const Real t_cell = temp_field[c];
      const Real rho_cgs = dens[c] * eff_dens_units;
      if (num_attrs_ > kMCAttrMaxTemperature && t_cell > b->attr[kMCAttrMaxTemperature][idx]) {
        b->attr[kMCAttrMaxTemperature][idx] = t_cell;
        if (MCTracerParams.RecordHistory >= 2 && num_attrs_ > kMCAttrLastMaxTempTime) {
          b->attr[kMCAttrLastMaxTempTime][idx] = cur_time_r;
        }
      }
      if (num_attrs_ > kMCAttrMaxDensity && rho_cgs > b->attr[kMCAttrMaxDensity][idx]) {
        b->attr[kMCAttrMaxDensity][idx] = rho_cgs;
      }
      if (MCTracerParams.RecordHistory >= 2 && num_attrs_ > kMCAttrMaxMach &&
          mach_field != nullptr && mach_field[c] > b->attr[kMCAttrMaxMach][idx]) {
        b->attr[kMCAttrMaxMach][idx] = mach_field[c];
      }
    }
  }

  return SUCCESS;
}

}  // namespace enzo::mctp
