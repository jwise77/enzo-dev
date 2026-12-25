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
#include <unordered_set>
#include <utility>
#include <vector>

#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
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
#include "ActiveParticle.h"
#include "mctp/RankMCTracerStore.h"
#include "mpi/EnzoMpi.h"
#include "mpi/EnzoMpiSparseNBX.h"
#include "particles/HierarchyAABBIndex.h"
#include "particles/RankActiveParticleTable.h"
#include "particles/RankParticleStore.h"
#include "particles/RankStarTable.h"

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

inline void unpack_linear_cell(const GridBoxGeom &gm, int cell, int &i, int &j, int &k) noexcept {
  const int nx = gm.dims[0];
  const int ny = gm.dims[1];
  const int q = cell / nx;
  i = cell - q * nx;
  k = q / ny;
  j = q - k * ny;
}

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
  accretion_count.reserve(cap);
  ejection_count.reserve(cap);
  cell_idx.reserve(cap);
  old_level.reserve(cap);
  carrier_type.reserve(cap);
  flags.reserve(cap);
}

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
  accretion_count.clear();
  ejection_count.clear();
  cell_idx.clear();
  old_level.clear();
  carrier_type.clear();
  flags.clear();
}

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
  accretion_count.push_back(w.accretion_count);
  ejection_count.push_back(w.ejection_count);
  cell_idx.push_back(w.dst_cell_idx);
  old_level.push_back(w.old_level);
  carrier_type.push_back(w.carrier_type);
  flags.push_back(w.flags);
}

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
  w.accretion_count = (idx < accretion_count.size()) ? accretion_count[idx] : 0;
  w.ejection_count = (idx < ejection_count.size()) ? ejection_count[idx] : 0;
  w.dst_grid_order_idx = -1;
  w.dst_level = static_cast<std::int32_t>(old_level[idx]);
  w.dst_cell_idx = cell_idx[idx];
  w.old_level = old_level[idx];
  w.carrier_type = carrier_type[idx];
  w.flags = flags[idx];
  return w;
}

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
    if (last < accretion_count.size()) {
      accretion_count[idx] = accretion_count[last];
    }
    if (last < ejection_count.size()) {
      ejection_count[idx] = ejection_count[last];
    }
    cell_idx[idx] = cell_idx[last];
    old_level[idx] = old_level[last];
    carrier_type[idx] = carrier_type[last];
    flags[idx] = flags[last];
  }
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
  if (!accretion_count.empty()) {
    accretion_count.pop_back();
  }
  if (!ejection_count.empty()) {
    ejection_count.pop_back();
  }
  cell_idx.pop_back();
  old_level.pop_back();
  carrier_type.pop_back();
  flags.pop_back();
}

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

void RankMCTracerStore::clear() noexcept {
  {
    std::lock_guard<std::mutex> lk(buckets_mtx_);
    for (auto &kv : buckets_) {
      kv.second.release_flux_slabs();
    }
    buckets_.clear();
  }
  stashed_for_rebuild_.clear();
  stashed_carriers_for_rebuild_.clear();
  restart_sources_.clear();
  next_unique_id_ = 1;
  escaped_count_ = 0;
  seeded_or_loaded_ = false;
  any_carrier_tracers_ever_ = false;
  in_rebuild_stash_ = false;
}

void RankMCTracerStore::initialize(int ndim, int num_attrs) noexcept {
  rank_ndim_ = std::clamp(ndim, 1, 3);
  num_attrs_ = std::clamp(num_attrs, 0, kMaxMCTracerAttrs);
}

bool RankMCTracerStore::is_active() const noexcept {
  return MCTracerParams.Enabled != FALSE;
}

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
  if (reconcile_carrier_locations(LevelArray) == FAIL) {
    return FAIL;
  }
  if (sync_remote_grid_counts(LevelArray, 0) == FAIL) {
    return FAIL;
  }
  if (!seeded_or_loaded_ && MCTracerParams.AddToRestart != FALSE) {
    return seed_initial_tracers(LevelArray, MetaData);
  }
  return SUCCESS;
}

GridMCTracerBucket *RankMCTracerStore::find_bucket(const grid *g) noexcept {
  if (g == nullptr) {
    return nullptr;
  }
  std::lock_guard<std::mutex> lk(buckets_mtx_);
  auto it = buckets_.find(g);
  return (it != buckets_.end()) ? &it->second : nullptr;
}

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

void RankMCTracerStore::mark_grid_mass_flux_host_dirty(grid *g) noexcept {
  if (GridMCTracerBucket *b = find_bucket(g)) {
    for (int d = 0; d < 3; ++d) {
      b->flux_host_valid[d] = (b->h_mass_flux[d] != nullptr);
      b->flux_device_valid[d] = false;
    }
  }
}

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

PINT RankMCTracerStore::local_tracer_count() const noexcept {
  std::lock_guard<std::mutex> lk(buckets_mtx_);
  PINT tot = 0;
  for (const auto &kv : buckets_) {
    tot += static_cast<PINT>(kv.second.size());
  }
  return tot;
}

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

void RankMCTracerStore::local_counts_by_carrier(PINT &gas_out, PINT &star_out,
                                                PINT &ap_out) const noexcept {
  std::lock_guard<std::mutex> lk(buckets_mtx_);
  gas_out = 0;
  star_out = 0;
  ap_out = 0;
  for (const auto &kv : buckets_) {
    const auto &b = kv.second;
    const std::size_t n = b.size();
    for (std::size_t i = 0; i < n; ++i) {
      const auto ct = static_cast<MCTracerCarrierType>(b.carrier_type[i]);
      if (ct == MCTracerCarrierType::kStarParticle) {
        ++star_out;
      } else if (ct == MCTracerCarrierType::kActiveParticle) {
        ++ap_out;
      } else {
        ++gas_out;
      }
    }
  }
}

void RankMCTracerStore::global_counts_by_carrier(LevelHierarchyEntry *LevelArray[], PINT &gas_out,
                                                 PINT &star_out, PINT &ap_out) const {
  std::int64_t loc[3] = {0, 0, 0};
  for (int lvl = 0; lvl < MAX_DEPTH_OF_HIERARCHY; ++lvl) {
    for (LevelHierarchyEntry *tmp = LevelArray[lvl]; tmp != nullptr; tmp = tmp->NextGridThisLevel) {
      grid *g = tmp->GridData;
      if (g != nullptr && g->ReturnProcessorNumber() == MyProcessorNumber) {
        const GridMCTracerBucket *b = find_bucket(g);
        if (b != nullptr) {
          const std::size_t n = b->size();
          for (std::size_t i = 0; i < n; ++i) {
            const auto ct = static_cast<MCTracerCarrierType>(b->carrier_type[i]);
            if (ct == MCTracerCarrierType::kStarParticle) {
              ++loc[1];
            } else if (ct == MCTracerCarrierType::kActiveParticle) {
              ++loc[2];
            } else {
              ++loc[0];
            }
          }
        }
      }
    }
  }
  std::int64_t glob[3] = {loc[0], loc[1], loc[2]};
#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    MPI_Allreduce(loc, glob, 3, MPI_INT64_T, MPI_SUM, MPI_COMM_WORLD);
  }
#endif
  gas_out = static_cast<PINT>(glob[0]);
  star_out = static_cast<PINT>(glob[1]);
  ap_out = static_cast<PINT>(glob[2]);
}

int RankMCTracerStore::resolve_active_cell_index(grid *g, const Coord pos[3]) const {
  if (g == nullptr) {
    return -1;
  }
  const GridBoxGeom gm = extract_grid_geom(g);
  return resolve_active_cell_from_pos(gm, pos);
}

void RankMCTracerStore::resolve_cell_center(grid *g, int cell_idx, Coord out_pos[3]) const {
  out_pos[0] = Coord(0);
  out_pos[1] = Coord(0);
  out_pos[2] = Coord(0);
  if (g == nullptr || cell_idx < 0) {
    return;
  }
  const GridBoxGeom gm = extract_grid_geom(g);
  if (cell_idx >= gm.total_size) {
    return;
  }
  int ci = 0, cj = 0, ck = 0;
  unpack_linear_cell(gm, cell_idx, ci, cj, ck);
  cell_center_from_ijk(gm, ci, cj, ck, out_pos);
}

namespace {

struct CarrierLookupKey {
  std::uint8_t carrier_type = 0u;
  PINT carrier_id = -1;

  bool operator==(const CarrierLookupKey &o) const noexcept {
    return carrier_type == o.carrier_type && carrier_id == o.carrier_id;
  }
};

struct CarrierLookupKeyHash {
  std::size_t operator()(const CarrierLookupKey &k) const noexcept {
    const std::uint64_t u = static_cast<std::uint64_t>(k.carrier_id);
    return static_cast<std::size_t>(
        mctp_mix64(u ^ (static_cast<std::uint64_t>(k.carrier_type) * 0x9e3779b97f4a7c15ULL)));
  }
};

struct LocalCarrierLocation {
  grid *grid_ptr = nullptr;
  int level = 0;
  int level_order_idx = 0;
  Coord pos[3] = {Coord(0), Coord(0), Coord(0)};
};

struct CarrierQueryWirePOD {
  PINT carrier_id;
  std::int32_t carrier_type;
  std::int32_t pad32;
};

struct CarrierOwnerReplyPOD {
  PINT carrier_id;
  Coord pos[3];
  std::int32_t carrier_type;
  std::int32_t owner_rank;
  std::int32_t dst_level;
  std::int32_t dst_grid_order_idx;
};

void populate_local_carrier_directory(
    LevelHierarchyEntry *LevelArray[], int min_level,
    const std::unordered_set<CarrierLookupKey, CarrierLookupKeyHash> &wanted,
    std::unordered_map<CarrierLookupKey, LocalCarrierLocation, CarrierLookupKeyHash> &out_map) {
  out_map.clear();
  if (LevelArray == nullptr || wanted.empty()) {
    return;
  }

  bool want_any_star = false;
  bool want_any_ap = false;
  for (const auto &k : wanted) {
    if (k.carrier_type == static_cast<std::uint8_t>(MCTracerCarrierType::kStarParticle)) {
      want_any_star = true;
    } else if (k.carrier_type == static_cast<std::uint8_t>(MCTracerCarrierType::kActiveParticle)) {
      want_any_ap = true;
    }
  }

  auto &pstore = enzo::particles::RankParticleStore::instance();
  const bool store_ok = pstore.is_initialized();

  for (int lvl = std::max(0, min_level); lvl < MAX_DEPTH_OF_HIERARCHY; ++lvl) {
    int ord = 0;
    bool ensured_level_host = false;
    for (LevelHierarchyEntry *tmp = LevelArray[lvl]; tmp != nullptr;
         tmp = tmp->NextGridThisLevel, ++ord) {
      grid *g = tmp->GridData;
      if (g == nullptr || g->ReturnProcessorNumber() != MyProcessorNumber) {
        continue;
      }

      if (want_any_ap && g->ReturnNumberOfActiveParticles() > 0) {
        auto &ap_list = g->ReturnActiveParticles();
        const int nap = ap_list.size();
        for (int i = 0; i < nap; ++i) {
          ActiveParticleType *ap = ap_list[i];
          if (ap == nullptr) {
            continue;
          }
          const PINT pid = ap->ReturnID();
          const CarrierLookupKey key{
              static_cast<std::uint8_t>(MCTracerCarrierType::kActiveParticle), pid};
          if (pid >= 0 && wanted.find(key) != wanted.end()) {
            LocalCarrierLocation loc{};
            loc.grid_ptr = g;
            loc.level = lvl;
            loc.level_order_idx = ord;
            const FLOAT *p = ap->ReturnPosition();
            for (int d = 0; d < 3; ++d) {
              loc.pos[d] = p[d];
            }
            out_map[key] = loc;
          }
        }
      }

      if (want_any_star && g->ReturnNumberOfParticles() > 0) {
        const int np = g->ReturnNumberOfParticles();
        if (store_ok && g->IsStoreBackedParticleSlice()) {
          const auto hv = pstore.host_view();
          const int sb = g->GetParticleSliceBegin();
          if (hv.id != nullptr && hv.type != nullptr && sb >= 0 &&
              sb + np <= pstore.num_particles()) {
            for (int i = 0; i < np; ++i) {
              const int slot = sb + i;
              if (hv.type[slot] == enzo::particles::kDeletedParticleType) {
                continue;
              }
              const PINT pid = hv.id[slot];
              const CarrierLookupKey key{
                  static_cast<std::uint8_t>(MCTracerCarrierType::kStarParticle), pid};
              if (pid >= 0 && wanted.find(key) != wanted.end()) {
                if (!ensured_level_host &&
                    pstore.level_residency(lvl) == enzo::target::Residency::kDeviceValid) {
                  pstore.require_level_on_host(lvl, enzo::target::AccessMode::kReadOnly);
                  ensured_level_host = true;
                }
                const auto hv_pos = pstore.host_view();
                LocalCarrierLocation loc{};
                loc.grid_ptr = g;
                loc.level = lvl;
                loc.level_order_idx = ord;
                for (int d = 0; d < hv_pos.rank_ndim && d < 3; ++d) {
                  loc.pos[d] = hv_pos.pos[d][slot];
                }
                out_map[key] = loc;
              }
            }
          }
        } else {
          g->RequireOnHost(enzo::target::kParticles, enzo::target::AccessMode::kReadOnly);
          const int grank = std::clamp(g->GetGridRank(), 1, 3);
          for (int i = 0; i < np; ++i) {
            if (g->GetParticleTypeAt(i) == enzo::particles::kDeletedParticleType) {
              continue;
            }
            const PINT pid = g->GetParticleNumberAt(i);
            const CarrierLookupKey key{
                static_cast<std::uint8_t>(MCTracerCarrierType::kStarParticle), pid};
            if (pid >= 0 && wanted.find(key) != wanted.end()) {
              LocalCarrierLocation loc{};
              loc.grid_ptr = g;
              loc.level = lvl;
              loc.level_order_idx = ord;
              for (int d = 0; d < grank; ++d) {
                loc.pos[d] = g->GetParticlePositionAt(d, i);
              }
              out_map[key] = loc;
            }
          }
        }
      }
    }
  }
}

}  // namespace

void RankMCTracerStore::sync_local_carrier_positions(LevelHierarchyEntry *LevelArray[],
                                                     int min_level) {
  if (!is_active() || !any_carrier_tracers_ever_ || LevelArray == nullptr) {
    return;
  }
  std::unordered_set<CarrierLookupKey, CarrierLookupKeyHash> wanted;
  for (int lvl = std::max(0, min_level); lvl < MAX_DEPTH_OF_HIERARCHY; ++lvl) {
    for (LevelHierarchyEntry *tmp = LevelArray[lvl]; tmp != nullptr; tmp = tmp->NextGridThisLevel) {
      grid *g = tmp->GridData;
      if (g == nullptr || g->ReturnProcessorNumber() != MyProcessorNumber) {
        continue;
      }
      const GridMCTracerBucket *b = find_bucket(g);
      if (b == nullptr || b->empty()) {
        continue;
      }
      const std::size_t n = b->size();
      for (std::size_t i = 0; i < n; ++i) {
        if (b->carrier_type[i] != static_cast<std::uint8_t>(MCTracerCarrierType::kGasCell) &&
            b->carrier_id[i] >= 0) {
          wanted.insert(CarrierLookupKey{b->carrier_type[i], b->carrier_id[i]});
        }
      }
    }
  }
  if (wanted.empty()) {
    return;
  }

  std::unordered_map<CarrierLookupKey, LocalCarrierLocation, CarrierLookupKeyHash> dir;
  populate_local_carrier_directory(LevelArray, min_level, wanted, dir);
  if (dir.empty()) {
    return;
  }

  for (int lvl = std::max(0, min_level); lvl < MAX_DEPTH_OF_HIERARCHY; ++lvl) {
    for (LevelHierarchyEntry *tmp = LevelArray[lvl]; tmp != nullptr; tmp = tmp->NextGridThisLevel) {
      grid *g = tmp->GridData;
      if (g == nullptr || g->ReturnProcessorNumber() != MyProcessorNumber) {
        continue;
      }
      GridMCTracerBucket *b = find_bucket(g);
      if (b == nullptr || b->empty()) {
        continue;
      }
      const std::size_t n = b->size();
      for (std::size_t i = 0; i < n; ++i) {
        if (b->carrier_type[i] != static_cast<std::uint8_t>(MCTracerCarrierType::kGasCell)) {
          auto it = dir.find(CarrierLookupKey{b->carrier_type[i], b->carrier_id[i]});
          if (it != dir.end()) {
            for (int d = 0; d < 3; ++d) {
              b->pos[d][i] = it->second.pos[d];
            }
          }
        }
      }
    }
  }
}

int RankMCTracerStore::reconcile_carrier_locations(LevelHierarchyEntry *LevelArray[]) {
  if (!is_active() || LevelArray == nullptr) {
    return SUCCESS;
  }

  int loc_has = (!stashed_carriers_for_rebuild_.empty() || any_carrier_tracers_ever_) ? 1 : 0;
  int glb_has = loc_has;
#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    MPI_Allreduce(&loc_has, &glb_has, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
  }
#endif
  if (glb_has == 0) {
    return SUCCESS;
  }
  any_carrier_tracers_ever_ = true;

  std::vector<MCTracerWirePOD> local_carrier_wires;
  local_carrier_wires.swap(stashed_carriers_for_rebuild_);

  std::unordered_set<CarrierLookupKey, CarrierLookupKeyHash> wanted;
  for (const auto &w : local_carrier_wires) {
    if (w.carrier_id >= 0) {
      wanted.insert(CarrierLookupKey{w.carrier_type, w.carrier_id});
    }
  }

  std::vector<grid *> level_grids[MAX_DEPTH_OF_HIERARCHY];
  for (int lvl = 0; lvl < MAX_DEPTH_OF_HIERARCHY; ++lvl) {
    for (LevelHierarchyEntry *tmp = LevelArray[lvl]; tmp != nullptr; tmp = tmp->NextGridThisLevel) {
      grid *g = tmp->GridData;
      level_grids[lvl].push_back(g);
      if (g == nullptr || g->ReturnProcessorNumber() != MyProcessorNumber) {
        continue;
      }
      GridMCTracerBucket *b = find_bucket(g);
      if (b == nullptr || b->empty()) {
        continue;
      }
      std::size_t idx = 0;
      while (idx < b->size()) {
        if (b->carrier_type[idx] != static_cast<std::uint8_t>(MCTracerCarrierType::kGasCell)) {
          MCTracerWirePOD w = b->extract_wire(idx, num_attrs_);
          if (w.carrier_id >= 0) {
            wanted.insert(CarrierLookupKey{w.carrier_type, w.carrier_id});
          }
          local_carrier_wires.push_back(w);
          b->erase_swap(idx, num_attrs_);
        } else {
          ++idx;
        }
      }
    }
  }

  std::unordered_map<CarrierLookupKey, LocalCarrierLocation, CarrierLookupKeyHash> local_dir;
  populate_local_carrier_directory(LevelArray, 0, wanted, local_dir);

  std::vector<MCTracerWirePOD> unmatched;
  std::unordered_set<CarrierLookupKey, CarrierLookupKeyHash> missing_set;
  for (MCTracerWirePOD &w : local_carrier_wires) {
    const CarrierLookupKey key{w.carrier_type, w.carrier_id};
    auto it = local_dir.find(key);
    if (it != local_dir.end() && it->second.grid_ptr != nullptr) {
      for (int d = 0; d < 3; ++d) {
        w.pos[d] = it->second.pos[d];
      }
      w.dst_level = it->second.level;
      w.old_level = static_cast<std::int16_t>(it->second.level);
      w.dst_cell_idx = -1;
      get_or_create_bucket(it->second.grid_ptr).append_wire(w, num_attrs_);
    } else {
      unmatched.push_back(w);
      if (w.carrier_id >= 0) {
        missing_set.insert(key);
      }
    }
  }

  int loc_nmiss = static_cast<int>(missing_set.size());
  int glb_nmiss = loc_nmiss;
#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    MPI_Allreduce(&loc_nmiss, &glb_nmiss, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
  }
#endif

  std::unordered_map<CarrierLookupKey, CarrierOwnerReplyPOD, CarrierLookupKeyHash> remote_owners;
#ifdef USE_MPI
  if (glb_nmiss > 0 && NumberOfProcessors > 1) {
    std::vector<CarrierQueryWirePOD> loc_queries;
    loc_queries.reserve(missing_set.size());
    for (const auto &k : missing_set) {
      loc_queries.push_back(
          CarrierQueryWirePOD{k.carrier_id, static_cast<std::int32_t>(k.carrier_type), 0});
    }
    std::vector<int> qcounts(static_cast<std::size_t>(NumberOfProcessors), 0);
    MPI_Allgather(&loc_nmiss, 1, MPI_INT, qcounts.data(), 1, MPI_INT, MPI_COMM_WORLD);
    std::vector<int> qdispls(static_cast<std::size_t>(NumberOfProcessors), 0);
    for (int r = 1; r < NumberOfProcessors; ++r) {
      qdispls[static_cast<std::size_t>(r)] =
          qdispls[static_cast<std::size_t>(r - 1)] + qcounts[static_cast<std::size_t>(r - 1)];
    }
    std::vector<CarrierQueryWirePOD> all_queries(static_cast<std::size_t>(glb_nmiss));
    const MPI_Datatype q_dt = enzo::mpi::contiguous_type<CarrierQueryWirePOD>();
    MPI_Allgatherv(loc_nmiss > 0 ? loc_queries.data() : nullptr, loc_nmiss, q_dt,
                   all_queries.data(), qcounts.data(), qdispls.data(), q_dt, MPI_COMM_WORLD);

    std::unordered_set<CarrierLookupKey, CarrierLookupKeyHash> all_wanted;
    all_wanted.reserve(all_queries.size() * 2);
    for (const auto &q : all_queries) {
      all_wanted.insert(CarrierLookupKey{static_cast<std::uint8_t>(q.carrier_type), q.carrier_id});
    }

    std::unordered_map<CarrierLookupKey, LocalCarrierLocation, CarrierLookupKeyHash> my_owned;
    populate_local_carrier_directory(LevelArray, 0, all_wanted, my_owned);

    std::vector<CarrierOwnerReplyPOD> loc_replies;
    loc_replies.reserve(my_owned.size());
    for (const auto &kv : my_owned) {
      CarrierOwnerReplyPOD rep{};
      rep.carrier_id = kv.first.carrier_id;
      for (int d = 0; d < 3; ++d) {
        rep.pos[d] = kv.second.pos[d];
      }
      rep.carrier_type = static_cast<std::int32_t>(kv.first.carrier_type);
      rep.owner_rank = MyProcessorNumber;
      rep.dst_level = kv.second.level;
      rep.dst_grid_order_idx = kv.second.level_order_idx;
      loc_replies.push_back(rep);
    }

    const int loc_nrep = static_cast<int>(loc_replies.size());
    std::vector<int> rcounts(static_cast<std::size_t>(NumberOfProcessors), 0);
    MPI_Allgather(&loc_nrep, 1, MPI_INT, rcounts.data(), 1, MPI_INT, MPI_COMM_WORLD);
    int tot_rep = 0;
    std::vector<int> rdispls(static_cast<std::size_t>(NumberOfProcessors), 0);
    for (int r = 0; r < NumberOfProcessors; ++r) {
      rdispls[static_cast<std::size_t>(r)] = tot_rep;
      tot_rep += rcounts[static_cast<std::size_t>(r)];
    }
    if (tot_rep > 0) {
      std::vector<CarrierOwnerReplyPOD> all_replies(static_cast<std::size_t>(tot_rep));
      const MPI_Datatype r_dt = enzo::mpi::contiguous_type<CarrierOwnerReplyPOD>();
      MPI_Allgatherv(loc_nrep > 0 ? loc_replies.data() : nullptr, loc_nrep, r_dt,
                     all_replies.data(), rcounts.data(), rdispls.data(), r_dt, MPI_COMM_WORLD);
      for (const auto &rep : all_replies) {
        remote_owners[CarrierLookupKey{static_cast<std::uint8_t>(rep.carrier_type),
                                       rep.carrier_id}] = rep;
      }
    }
  }
#endif

  std::map<int, std::vector<MCTracerWirePOD>> peer_sends;
  std::vector<MCTracerWirePOD> arrived;
  std::vector<int> cand_scratch;
  bool built_aabb = false;

  for (MCTracerWirePOD &w : unmatched) {
    const CarrierLookupKey key{w.carrier_type, w.carrier_id};
    auto rit = remote_owners.find(key);
    if (rit != remote_owners.end()) {
      for (int d = 0; d < 3; ++d) {
        w.pos[d] = rit->second.pos[d];
      }
      w.dst_level = rit->second.dst_level;
      w.dst_grid_order_idx = rit->second.dst_grid_order_idx;
      w.old_level = static_cast<std::int16_t>(rit->second.dst_level);
      w.dst_cell_idx = -1;
      if (rit->second.owner_rank == MyProcessorNumber) {
        arrived.push_back(w);
      } else {
        peer_sends[rit->second.owner_rank].push_back(w);
      }
      continue;
    }

    // Safety fallback: carrier exited the domain or was destroyed externally; preserve tracer!
    bool outside_nonperiodic = false;
    for (int d = 0; d < rank_ndim_ && d < 3; ++d) {
      if (!IsDomainPeriodicAxis(d) &&
          (w.pos[d] < DomainLeftEdge[d] || w.pos[d] >= DomainRightEdge[d])) {
        outside_nonperiodic = true;
        break;
      }
      if (IsDomainPeriodicAxis(d)) {
        const Coord dw = DomainRightEdge[d] - DomainLeftEdge[d];
        if (dw > Coord(0)) {
          while (w.pos[d] < DomainLeftEdge[d]) {
            w.pos[d] += dw;
          }
          while (w.pos[d] >= DomainRightEdge[d]) {
            w.pos[d] -= dw;
          }
        }
      } else {
        w.pos[d] = std::clamp(w.pos[d], DomainLeftEdge[d],
                              DomainRightEdge[d] - static_cast<Coord>(1.0e-6) *
                                                       (DomainRightEdge[d] - DomainLeftEdge[d]));
      }
    }
    if (outside_nonperiodic) {
      add_escaped(1);
      continue;
    }

    auto &aabb = enzo::particles::HierarchyAABBIndex::instance();
    if (!built_aabb) {
      aabb.ensure_built(LevelArray, 0, MAX_DEPTH_OF_HIERARCHY - 1);
      built_aabb = true;
    }
    const int max_lvl = std::max(0, aabb.max_populated_level());
    int chosen_lvl = -1;
    int chosen_li = -1;
    for (int lvl = max_lvl; lvl >= 0; --lvl) {
      const int li = find_covering_leaf_on_level(aabb, lvl, w.pos, cand_scratch);
      if (li >= 0) {
        chosen_lvl = lvl;
        chosen_li = li;
        break;
      }
    }
    if (chosen_lvl >= 0 && chosen_li >= 0) {
      const auto &lf = aabb.level_leaves(chosen_lvl)[static_cast<std::size_t>(chosen_li)];
      w.carrier_type = static_cast<std::uint8_t>(MCTracerCarrierType::kGasCell);
      w.carrier_id = -1;
      w.ejection_count += 1;
      w.dst_level = chosen_lvl;
      w.dst_grid_order_idx = lf.level_order_idx;
      w.old_level = static_cast<std::int16_t>(chosen_lvl);
      w.dst_cell_idx = -1;
      if (lf.owner_proc == MyProcessorNumber) {
        arrived.push_back(w);
      } else {
        peer_sends[lf.owner_proc].push_back(w);
      }
    } else {
      add_escaped(1);
    }
  }

#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    int loc_send = peer_sends.empty() ? 0 : 1;
    int glb_send = loc_send;
    MPI_Allreduce(&loc_send, &glb_send, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
    if (glb_send != 0) {
      enzo::mpi::SparseExchangeNBXCollect<MCTracerWirePOD>(
          peer_sends, enzo::mpi::Tag::kMCTracerCarrierMigrateNbx, MPI_COMM_WORLD, arrived);
    }
  }
#endif

  for (MCTracerWirePOD &w : arrived) {
    if (w.dst_level >= 0 && w.dst_level < MAX_DEPTH_OF_HIERARCHY && w.dst_grid_order_idx >= 0 &&
        w.dst_grid_order_idx < static_cast<int>(level_grids[w.dst_level].size())) {
      grid *dg = level_grids[w.dst_level][static_cast<std::size_t>(w.dst_grid_order_idx)];
      if (dg != nullptr && dg->ReturnProcessorNumber() == MyProcessorNumber) {
        if (w.carrier_type == static_cast<std::uint8_t>(MCTracerCarrierType::kGasCell)) {
          const GridBoxGeom dgm = extract_grid_geom(dg);
          w.dst_cell_idx = resolve_active_cell_from_pos(dgm, w.pos);
          int fi = 0, fj = 0, fk = 0;
          unpack_linear_cell(dgm, w.dst_cell_idx, fi, fj, fk);
          cell_center_from_ijk(dgm, fi, fj, fk, w.pos);
        } else {
          w.dst_cell_idx = -1;
        }
        get_or_create_bucket(dg).append_wire(w, num_attrs_);
      }
    }
  }

  return sync_remote_grid_counts(LevelArray, 0);
}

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

  // Pass 1: Compute total gas mass on leaf cells inside creation box when mass_mode is active.
  double local_box_mass = 0.0;
  for (int lvl = 0; lvl < MAX_DEPTH_OF_HIERARCHY; ++lvl) {
    for (LevelHierarchyEntry *tmp = LevelArray[lvl]; tmp != nullptr; tmp = tmp->NextGridThisLevel) {
      grid *g = tmp->GridData;
      if (g == nullptr || g->ReturnProcessorNumber() != MyProcessorNumber ||
          g->ReturnNumberOfBaryonFields() == 0) {
        continue;
      }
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

  // Pass 2: Seed tracers on leaf cells with deterministic rank-independent Bernoulli rounding.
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

void RankMCTracerStore::stash_levels_for_rebuild(LevelHierarchyEntry *LevelArray[],
                                                 int collapse_level) {
  if (!is_active()) {
    return;
  }
  in_rebuild_stash_ = true;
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
            if (w.carrier_type != static_cast<std::uint8_t>(MCTracerCarrierType::kGasCell)) {
              stashed_carriers_for_rebuild_.push_back(w);
              continue;
            }
            if (w.old_level <= static_cast<std::int16_t>(lvl) && w.dst_cell_idx >= 0 &&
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

  // 1. Check tracers currently on local parent_level grids.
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
      if (pb->carrier_type[idx] != static_cast<std::uint8_t>(MCTracerCarrierType::kGasCell)) {
        ++idx;
        continue;
      }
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

  // 2. Check stashed fine tracers (from old levels >= base_level + 1).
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

#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    enzo::mpi::SparseExchangeNBXCollect<MCTracerWirePOD>(
        peer_sends, enzo::mpi::Tag::kShareMCTracersNbx, MPI_COMM_WORLD, local_arrivals);
  }
#endif

  if (local_arrivals.empty()) {
    return SUCCESS;
  }

  // Build order_idx -> grid* lookup on child_level.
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

int RankMCTracerStore::flush_stashed_to_leaf_levels(LevelHierarchyEntry *LevelArray[],
                                                    const TopGridData * /*MetaData*/,
                                                    int base_level) {
  if (!is_active()) {
    return SUCCESS;
  }
  in_rebuild_stash_ = false;
  auto &aabb = enzo::particles::HierarchyAABBIndex::instance();
  aabb.ensure_built(LevelArray, std::max(0, base_level), MAX_DEPTH_OF_HIERARCHY - 1);
  const int max_lvl = std::max(base_level, aabb.max_populated_level());

  std::map<int, std::vector<MCTracerWirePOD>> peer_sends;
  std::vector<MCTracerWirePOD> local_arrivals;
  std::vector<int> cand_scratch;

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

#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    enzo::mpi::SparseExchangeNBXCollect<MCTracerWirePOD>(
        peer_sends, enzo::mpi::Tag::kShareMCTracersNbx, MPI_COMM_WORLD, local_arrivals);
  }
#endif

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

  // Finalize derefined tracers that landed on intermediate levels with old_level > current_level.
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

  if (reconcile_carrier_locations(LevelArray) == FAIL) {
    return FAIL;
  }

  return sync_remote_grid_counts(LevelArray, base_level);
}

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
      if (wc.carrier_type == static_cast<std::uint8_t>(MCTracerCarrierType::kGasCell)) {
        if (wc.dst_cell_idx < 0) {
          const GridBoxGeom dgm = extract_grid_geom(dg);
          wc.dst_cell_idx = resolve_active_cell_from_pos(dgm, wc.pos);
        }
      } else {
        wc.dst_cell_idx = -1;
        note_carrier_tracers_present();
      }
      db.append_wire(wc, num_attrs_);
    }
  }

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

int RankMCTracerStore::gather_grids_to_target(grid *const *OldGrids, int NumberOfOldGrids,
                                              grid *NewGrid, int NewProc) {
  if (!is_active() || NumberOfOldGrids <= 0 || OldGrids == nullptr || NewGrid == nullptr) {
    return SUCCESS;
  }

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

#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    enzo::mpi::SparseExchangeNBXCollect<MCTracerWirePOD>(peer_sends, enzo::mpi::Tag::kSendMCTracers,
                                                         MPI_COMM_WORLD, arrived);
  }
#endif

  int total_gathered = static_cast<int>(arrived.size());
  if (MyProcessorNumber == NewProc) {
    GridMCTracerBucket &nb = get_or_create_bucket(NewGrid);
    nb.clear_tracers();
    nb.reserve(arrived.size(), num_attrs_);
    const GridBoxGeom ngm = extract_grid_geom(NewGrid);
    for (MCTracerWirePOD &w : arrived) {
      if (w.carrier_type == static_cast<std::uint8_t>(MCTracerCarrierType::kGasCell)) {
        w.dst_cell_idx = resolve_active_cell_from_pos(ngm, w.pos);
      } else {
        w.dst_cell_idx = -1;
        note_carrier_tracers_present();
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
