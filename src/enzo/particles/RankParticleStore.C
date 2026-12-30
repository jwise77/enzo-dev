/***********************************************************************
/
/  PER-MPI-RANK LEVEL-PARTITIONED PARTICLE STRUCTURE-OF-ARRAYS STORE
/
/  PURPOSE:
/    Host implementation of RankParticleStore: CSR level/grid particle
/    storage, device residency synchronization, mid-step append and
/    tombstone compaction, monotonic 64-bit particle ID initialization,
/    O(1) special-particle lookup/mirroring, single-file-per-output
/    deleted-particle HDF5 archive, and opt-in /RankParticles HDF5 I/O.
/
************************************************************************/

#ifdef USE_MPI
#include <mpi.h>
#endif

#include <hdf5.h>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <limits>
#include <memory>
#include <mutex>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

#include "particles/RankParticleStore.h"
#include "particles/SpecialParticleSidecar.h"

#include "EnzoOpenMP.h"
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
#include "Grid_WriteGridCommon.h"
#include "LevelHierarchy.h"
#include "CosmologyParameters.h"
#ifdef TRANSFER
#include "RadiationSource.h"
#endif
#include "ActiveParticle.h"
#include "StarParticleData.h"
#include "EnzoDevicePool.h"
#include "EnzoFormat.h"
#include "EnzoParticleSlabLayout.h"
#include "EnzoScratchPool.h"
#include "EnzoTraits.h"
#if defined(ENZO_GPU_GRAPHS)
#include "graph/GpuGraphBackend.h"
#endif
#include "h5utilities.h"
#include "mpi/EnzoMpi.h"

int GetUnits(Real *DensityUnits, Real *LengthUnits, Real *TemperatureUnits, Real *TimeUnits,
             Real *VelocityUnits, FLOAT Time);
int CosmologyComputeExpansionFactor(FLOAT time, FLOAT *a, FLOAT *dadt);
void AddLevel(LevelHierarchyEntry *Array[], HierarchyEntry *Grid, int level);

namespace enzo::particles {

namespace {

// Async direct-CUDA prefetch state for special-star SoA gathers (guarded by
// RankParticleStore::residency_mtx_). Uses a pooled ScopedStagingBuffer whose
// destructor stamps busy_epoch automatically when released back to EnzoDevicePool.
struct StarGatherPrefetchState {
  bool valid = false;
  std::uint64_t layout_epoch = 0u;
  std::uint64_t launch_sync_epoch = 0u;
  std::size_t idx_aligned = 0u;
  std::vector<int> dev_slots;
  std::uint8_t lvl_mask[MAX_DEPTH_OF_HIERARCHY] = {};
  std::uint64_t kin_epochs[MAX_DEPTH_OF_HIERARCHY] = {};
  std::unique_ptr<enzo::device_pool::ScopedStagingBuffer> stg;

  void clear() noexcept {
    valid = false;
    dev_slots.clear();
    stg.reset();
  }
};

StarGatherPrefetchState &star_gather_prefetch() noexcept {
  static StarGatherPrefetchState st;
  return st;
}

}  // namespace

namespace {

static_assert(sizeof(hid_t) <= sizeof(std::int64_t), "hid_t must fit in std::int64_t");

constexpr const char *kParticlePosLabels[3] = {"particle_position_x", "particle_position_y",
                                               "particle_position_z"};
constexpr const char *kParticleVelLabels[3] = {"particle_velocity_x", "particle_velocity_y",
                                               "particle_velocity_z"};
#ifdef WINDS
constexpr const char *kParticleAttrLabels[MAX_NUMBER_OF_PARTICLE_ATTRIBUTES] = {
    "creation_time",  "dynamical_time", "metallicity_fraction", "particle_jet_x",
    "particle_jet_y", "particle_jet_z", "typeia_fraction"};
#else
constexpr const char *kParticleAttrLabels[MAX_NUMBER_OF_PARTICLE_ATTRIBUTES] = {
    "creation_time", "dynamical_time", "metallicity_fraction", "typeia_fraction"};
#endif

// SplitMix64 finalizer mixing non-negative 64-bit particle IDs across power-of-two slots
// in SpecialSlotTable so monotonic sequential IDs avoid primary clustering.
inline std::uint64_t mix_pint_hash(PINT key) noexcept {
  std::uint64_t x = static_cast<std::uint64_t>(key);
  x ^= x >> 30;
  x *= 0xbf58476d1ce4e5b9ULL;
  x ^= x >> 27;
  x *= 0x94d049bb133111ebULL;
  x ^= x >> 31;
  return x;
}

// Computes the next buffer capacity (>= needed) using a 1.15x geometric growth floor
// plus additive slack (+65536 when needed >= 65536, else max(+256, 512)), clamped to
// INT_MAX - 128 so 32-bit signed local particle indices never overflow.
inline int compute_next_capacity(int current_cap, int needed) noexcept {
  if (needed <= current_cap) {
    return current_cap;
  }
  const std::int64_t cur64 = static_cast<std::int64_t>(current_cap);
  const std::int64_t need64 = static_cast<std::int64_t>(needed);
  const std::int64_t grown = std::max<std::int64_t>(
      need64,
      std::max<std::int64_t>((cur64 * 23) / 20, (need64 >= 65536)
                                                    ? (need64 + 65536)
                                                    : std::max<std::int64_t>(need64 + 256, 512)));
  constexpr std::int64_t kMaxInt = static_cast<std::int64_t>(std::numeric_limits<int>::max() - 128);
  return static_cast<int>(std::min<std::int64_t>(grown, kMaxInt));
}

inline bool is_host_valid_state(enzo::target::Residency r) noexcept {
  return r == enzo::target::Residency::kHostValid || r == enzo::target::Residency::kBothValid;
}

inline bool is_device_valid_state(enzo::target::Residency r) noexcept {
  return r == enzo::target::Residency::kDeviceValid || r == enzo::target::Residency::kBothValid;
}

int write_1d_hdf5_dataset(hid_t loc_id, const char *name, hid_t file_type, hid_t mem_type,
                          hsize_t count, const void *data) {
  return enzo::h5::write_dataset_1d(loc_id, name, file_type, mem_type, count, data) ? SUCCESS
                                                                                    : FAIL;
}

// Reads a contiguous 1D HDF5 hyperslab [src_offset, src_offset + count) into dst using
// memory datatype mem_type. Suppresses HDF5 error stacks during dataset probing and
// returns SUCCESS when count == 0 or the read succeeds, FAIL otherwise.
int read_1d_hdf5_hyperslab(hid_t group_id, const char *name, hid_t mem_type, hsize_t src_offset,
                           hsize_t count, void *dst) {
  if (count == 0) {
    return SUCCESS;
  }
  hid_t dset_id = -1;
  H5E_BEGIN_TRY {
    dset_id = H5Dopen(group_id, name);
  }
  H5E_END_TRY
  if (dset_id < 0) {
    return FAIL;
  }
  const hid_t fspace = H5Dget_space(dset_id);
  if (fspace < 0) {
    H5Dclose(dset_id);
    return FAIL;
  }
  if (H5Sselect_hyperslab(fspace, H5S_SELECT_SET, &src_offset, nullptr, &count, nullptr) < 0) {
    H5Sclose(fspace);
    H5Dclose(dset_id);
    return FAIL;
  }
  const hid_t mspace = H5Screate_simple(1, &count, nullptr);
  if (mspace < 0) {
    H5Sclose(fspace);
    H5Dclose(dset_id);
    return FAIL;
  }
  const herr_t status = H5Dread(dset_id, mem_type, mspace, fspace, H5P_DEFAULT, dst);
  H5Sclose(mspace);
  H5Sclose(fspace);
  H5Dclose(dset_id);
  return (status < 0) ? FAIL : SUCCESS;
}

// Walks a HierarchyEntry tree in global pre-order (siblings before children) and appends
// (entry, 1-based GridID) pairs to out, matching .hierarchy file numbering.
void collect_hierarchy_preorder(HierarchyEntry *node, int &gid_counter,
                                std::vector<std::pair<HierarchyEntry *, int>> &out) {
  if (node == nullptr) {
    return;
  }
  const int my_gid = gid_counter++;
  out.emplace_back(node, my_gid);
  if (node->NextGridThisLevel != nullptr) {
    collect_hierarchy_preorder(node->NextGridThisLevel, gid_counter, out);
  }
  if (node->NextGridNextLevel != nullptr) {
    collect_hierarchy_preorder(node->NextGridNextLevel, gid_counter, out);
  }
}

// Resolves a recorded .cpuSSSS HDF5 path for restart reads. Uses recorded_filename when
// directly readable; otherwise probes its basename inside sample_hierarchy_dir_prefix so
// relocated restart directories still locate sibling CPU files.
std::string resolve_sibling_cpu_path(const char *sample_hierarchy_dir_prefix,
                                     const std::string &recorded_filename) {
  if (recorded_filename.empty()) {
    return recorded_filename;
  }
  std::FILE *probe = std::fopen(recorded_filename.c_str(), "rb");
  if (probe != nullptr) {
    std::fclose(probe);
    return recorded_filename;
  }
  if (sample_hierarchy_dir_prefix != nullptr && sample_hierarchy_dir_prefix[0] != '\0') {
    const std::string base = (recorded_filename.rfind('/') != std::string::npos)
                                 ? recorded_filename.substr(recorded_filename.rfind('/') + 1)
                                 : recorded_filename;
    const std::string candidate = std::string(sample_hierarchy_dir_prefix) + "/" + base;
    probe = std::fopen(candidate.c_str(), "rb");
    if (probe != nullptr) {
      std::fclose(probe);
      return candidate;
    }
  }
  return recorded_filename;
}

}  // namespace

// ============================================================================
// SpecialSlotTable
// ============================================================================

void RankParticleStore::SpecialSlotTable::clear() noexcept {
  keys.clear();
  slots.clear();
  live_count = 0;
  used_count = 0;
}

// Pre-sizes the open-addressed table to the next power of two >= 2 * expected (min 64)
// so insertions stay below the 0.7 load-factor rehash threshold.
void RankParticleStore::SpecialSlotTable::reserve(std::size_t expected) {
  std::size_t target = 64;
  while (target < expected * 2) {
    target <<= 1;
  }
  if (target > keys.size()) {
    rehash(target);
  }
}

// Reallocates the linear-probing table to a power-of-two capacity >= new_cap (min 64)
// and reinserts live entries, discarding accumulated tombstone slots.
void RankParticleStore::SpecialSlotTable::rehash(std::size_t new_cap) {
  std::size_t cap = 64;
  while (cap < new_cap) {
    cap <<= 1;
  }
  std::vector<PINT> old_keys = std::move(keys);
  std::vector<int> old_slots = std::move(slots);
  keys.assign(cap, kEmptyKey);
  slots.assign(cap, -1);
  live_count = 0;
  used_count = 0;
  for (std::size_t i = 0; i < old_keys.size(); ++i) {
    const PINT k = old_keys[i];
    if (k != kEmptyKey && k != kTombstoneKey) {
      upsert(k, old_slots[i]);
    }
  }
}

// Looks up a non-negative particle ID key by open-addressed linear probing.
// Returns the global store slot index on hit, or -1 if absent or sentinel.
int RankParticleStore::SpecialSlotTable::find(PINT key) const noexcept {
  if (keys.empty() || key == kEmptyKey || key == kTombstoneKey || key < 0) {
    return -1;
  }
  const std::size_t mask = keys.size() - 1;
  std::size_t idx = static_cast<std::size_t>(mix_pint_hash(key)) & mask;
  for (std::size_t step = 0; step < keys.size(); ++step) {
    const PINT cur = keys[idx];
    if (cur == key) {
      return slots[idx];
    }
    if (cur == kEmptyKey) {
      return -1;
    }
    idx = (idx + 1) & mask;
  }
  return -1;
}

// Inserts or updates (key -> slot) in the open-addressed table, ignoring negative and
// sentinel keys. Rehashes when used slots (live + tombstones) reach 70% capacity, and
// reuses the first tombstone along the probe chain when inserting a new key.
void RankParticleStore::SpecialSlotTable::upsert(PINT key, int slot) {
  if (key == kEmptyKey || key == kTombstoneKey || key < 0) {
    return;
  }
  if (keys.empty() || (used_count + 1) * 10 >= keys.size() * 7) {
    rehash(std::max<std::size_t>(64, (live_count + 1) * 4));
  }
  const std::size_t mask = keys.size() - 1;
  std::size_t idx = static_cast<std::size_t>(mix_pint_hash(key)) & mask;
  std::size_t first_tomb = keys.size();
  for (std::size_t step = 0; step < keys.size(); ++step) {
    const PINT cur = keys[idx];
    if (cur == key) {
      slots[idx] = slot;
      return;
    }
    if (cur == kTombstoneKey && first_tomb == keys.size()) {
      first_tomb = idx;
    } else if (cur == kEmptyKey) {
      if (first_tomb != keys.size()) {
        keys[first_tomb] = key;
        slots[first_tomb] = slot;
      } else {
        keys[idx] = key;
        slots[idx] = slot;
        ++used_count;
      }
      ++live_count;
      return;
    }
    idx = (idx + 1) & mask;
  }
  rehash(keys.size() * 2);
  upsert(key, slot);
}

// Marks key as kTombstoneKey to preserve linear-probing chains for later lookups.
// Returns true if a live entry was erased and decrements live_count; false otherwise.
bool RankParticleStore::SpecialSlotTable::erase(PINT key) noexcept {
  if (keys.empty() || key == kEmptyKey || key == kTombstoneKey || key < 0) {
    return false;
  }
  const std::size_t mask = keys.size() - 1;
  std::size_t idx = static_cast<std::size_t>(mix_pint_hash(key)) & mask;
  for (std::size_t step = 0; step < keys.size(); ++step) {
    const PINT cur = keys[idx];
    if (cur == key) {
      keys[idx] = kTombstoneKey;
      slots[idx] = -1;
      if (live_count > 0) {
        --live_count;
      }
      return true;
    }
    if (cur == kEmptyKey) {
      return false;
    }
    idx = (idx + 1) & mask;
  }
  return false;
}

// ============================================================================
// Lifecycle & Buffer Management
// ============================================================================

RankParticleStore &RankParticleStore::instance() noexcept {
  static RankParticleStore store;
  return store;
}

// Initializes store rank dimensionality (clamped to [1, MAX_DIMENSION]) and attribute
// channel count (clamped to [0, MAX_NUMBER_OF_PARTICLE_ATTRIBUTES]). Clears buffers if
// reconfigured before any particles are ingested; initializes CSR offsets on first call.
void RankParticleStore::initialize(int ndim, int num_attrs) {
  const int clamped_ndim =
      (ndim <= 0) ? MAX_DIMENSION : ((ndim > MAX_DIMENSION) ? MAX_DIMENSION : ndim);
  const int clamped_attrs = (num_attrs < 0) ? 0
                                            : ((num_attrs > MAX_NUMBER_OF_PARTICLE_ATTRIBUTES)
                                                   ? MAX_NUMBER_OF_PARTICLE_ATTRIBUTES
                                                   : num_attrs);
  if (initialized_) {
    if (clamped_ndim == rank_ndim_ && clamped_attrs == num_attrs_) {
      return;
    }
    // Reconfigure dimensionality / attribute channels if changed prior to particle ingestion.
    if (num_particles_ == 0) {
      free_all_buffers();
    }
  }
  rank_ndim_ = clamped_ndim;
  num_attrs_ = clamped_attrs;
  if (!initialized_) {
    for (int l = 0; l < MAX_DEPTH_OF_HIERARCHY; ++l) {
      level_residency_[l] = enzo::target::Residency::kUnallocated;
      accel_residency_[l] = enzo::target::Residency::kUnallocated;
      level_offsets_[l] = 0;
      level_first_grid_[l] = 0;
    }
    level_offsets_[MAX_DEPTH_OF_HIERARCHY] = 0;
    level_first_grid_[MAX_DEPTH_OF_HIERARCHY] = 0;
    grid_offsets_.assign(1, 0);
    initialized_ = true;
  }
}

// Tears down the singleton store under residency_mtx_: unbinds all store-backed grid
// slices, clears metadata/staging/ledger containers, frees host and device pools, and
// resets residency states and epochs so a subsequent initialize() starts cleanly.
void RankParticleStore::shutdown() noexcept {
  std::lock_guard<std::mutex> lock(residency_mtx_);
  for (grid *g : local_grids_) {
    if (g != nullptr && g->IsStoreBackedParticleSlice()) {
      g->UnbindParticleStoreSlice();
    }
  }
  local_grids_.clear();
  grid_geom_.clear();
  grid_offsets_.clear();
  append_buffer_.clear();
  pending_device_mirrors_.clear();
  pending_mirror_slot_idx_.clear();
  deleted_ledger_.clear();
  grid_deletion_deltas_.clear();
  grid_input_sources_.clear();
  pre_rebuild_level_.clear();
  pre_rebuild_special_level_.clear();
  special_id_to_slot_.clear();
  // Release all pool-backed SoA slabs before resetting counters and residency epochs.
  free_all_buffers();
  num_particles_ = 0;
  num_local_grids_ = 0;
  accel_num_comp_ = 0;
  has_device_appends_ = false;
  host_non_dm_slots_.clear();
  host_non_dm_slots_valid_ = false;
  for (int l = 0; l < MAX_DEPTH_OF_HIERARCHY; ++l) {
    host_grid_meta_dirty_[l] = false;
    host_grid_idx_unpermuted_[l] = false;
  }
  has_tombstones_ = false;
  lowest_mutated_level_ = MAX_DEPTH_OF_HIERARCHY;
  has_prev_deleted_output_time_ = false;
  prev_deleted_output_time_ = Coord(0);
  for (int l = 0; l < MAX_DEPTH_OF_HIERARCHY; ++l) {
    level_residency_[l] = enzo::target::Residency::kUnallocated;
    accel_residency_[l] = enzo::target::Residency::kUnallocated;
    ++level_kinematics_epoch_[l];
    ++level_layout_epoch_[l];
    level_offsets_[l] = 0;
    level_first_grid_[l] = 0;
  }
  ++grid_layout_epoch_;
  ++grid_topology_epoch_;
  level_offsets_[MAX_DEPTH_OF_HIERARCHY] = 0;
  level_first_grid_[MAX_DEPTH_OF_HIERARCHY] = 0;
  initialized_ = false;
}

// ============================================================================
// free_all_buffers
//
// Purpose:
//   Releases every host and discrete-device Structure-of-Arrays (SoA) slab
//   owned by RankParticleStore back to enzo::device_pool and zeros all byte
//   sizes, capacities, and append-buffer descriptors.
//
// Ownership & Unified-Memory Invariant:
//   In unified-memory builds d_* pointers alias h_* pointers, so only the
//   host slab is returned to the pool while d_* is cleared to nullptr to
//   prevent double-free. Must be called with residency_mtx_ held (or during
//   single-threaded teardown when no grid slices remain bound).
//
// Algorithm Steps:
//   Step 1: Free position and velocity slabs across all 3 axis channels.
//   Step 2: Free acceleration/potential slabs across up to 4 components.
//   Step 3: Free mass, 64-bit ID, and integer type slabs.
//   Step 4: Free particle attributes, grid-index, and int8 level slabs.
//   Step 5: Free staged device/host append buffer and reset capacity state.
// ============================================================================
void RankParticleStore::free_all_buffers() noexcept {
  star_gather_prefetch().clear();
  // Step 1: Release 3D coordinate positions and velocities (device freed only if discrete).
  for (int d = 0; d < 3; ++d) {
    if (h_pos_[d] != nullptr) {
      enzo::device_pool::free_host_slab(h_pos_[d], h_coord_bytes_);
      h_pos_[d] = nullptr;
    }
    if (h_vel_[d] != nullptr) {
      enzo::device_pool::free_host_slab(h_vel_[d], h_real_bytes_);
      h_vel_[d] = nullptr;
    }
    if (d_pos_[d] != nullptr && !enzo::target::unified_memory_compiled()) {
      enzo::device_pool::free_device_slab(d_pos_[d], d_coord_bytes_);
    }
    d_pos_[d] = nullptr;
    if (d_vel_[d] != nullptr && !enzo::target::unified_memory_compiled()) {
      enzo::device_pool::free_device_slab(d_vel_[d], d_real_bytes_);
    }
    d_vel_[d] = nullptr;
  }
  // Step 2: Release acceleration components (and optional potential in component 3).
  for (int c = 0; c < 4; ++c) {
    if (h_acc_[c] != nullptr) {
      enzo::device_pool::free_host_slab(h_acc_[c], h_acc_bytes_);
      h_acc_[c] = nullptr;
    }
    if (d_acc_[c] != nullptr && !enzo::target::unified_memory_compiled()) {
      enzo::device_pool::free_device_slab(d_acc_[c], d_acc_bytes_);
    }
    d_acc_[c] = nullptr;
  }
  // Step 3: Release particle mass, 64-bit global ID, and integer particle-type slabs.
  if (h_mass_ != nullptr) {
    enzo::device_pool::free_host_slab(h_mass_, h_real_bytes_);
    h_mass_ = nullptr;
  }
  if (d_mass_ != nullptr && !enzo::target::unified_memory_compiled()) {
    enzo::device_pool::free_device_slab(d_mass_, d_real_bytes_);
  }
  d_mass_ = nullptr;

  if (h_id_ != nullptr) {
    enzo::device_pool::free_host_slab(h_id_, h_pint_bytes_);
    h_id_ = nullptr;
  }
  if (d_id_ != nullptr && !enzo::target::unified_memory_compiled()) {
    enzo::device_pool::free_device_slab(d_id_, d_pint_bytes_);
  }
  d_id_ = nullptr;

  if (h_type_ != nullptr) {
    enzo::device_pool::free_host_slab(h_type_, h_int_bytes_);
    h_type_ = nullptr;
  }
  if (d_type_ != nullptr && !enzo::target::unified_memory_compiled()) {
    enzo::device_pool::free_device_slab(d_type_, d_int_bytes_);
  }
  d_type_ = nullptr;

  // Step 4: Release particle attribute channels and host-authoritative CSR routing slabs.
  for (int a = 0; a < MAX_NUMBER_OF_PARTICLE_ATTRIBUTES; ++a) {
    if (h_attr_[a] != nullptr) {
      enzo::device_pool::free_host_slab(h_attr_[a], h_real_bytes_);
      h_attr_[a] = nullptr;
    }
    if (d_attr_[a] != nullptr && !enzo::target::unified_memory_compiled()) {
      enzo::device_pool::free_device_slab(d_attr_[a], d_real_bytes_);
    }
    d_attr_[a] = nullptr;
  }

  if (h_local_grid_idx_ != nullptr) {
    enzo::device_pool::free_host_slab(h_local_grid_idx_, h_int_bytes_);
    h_local_grid_idx_ = nullptr;
  }
  if (d_local_grid_idx_ != nullptr && !enzo::target::unified_memory_compiled()) {
    enzo::device_pool::free_device_slab(d_local_grid_idx_, d_int_bytes_);
  }
  d_local_grid_idx_ = nullptr;

  if (h_level_ != nullptr) {
    enzo::device_pool::free_host_slab(h_level_, h_i8_bytes_);
    h_level_ = nullptr;
  }
  if (d_level_ != nullptr && !enzo::target::unified_memory_compiled()) {
    enzo::device_pool::free_device_slab(d_level_, d_i8_bytes_);
  }
  d_level_ = nullptr;

  // Step 5: Release device/host append record ring and counter matching allocation domain.
  if (d_append_records_ != nullptr) {
    if (d_append_is_device_slab_) {
      enzo::device_pool::free_device_slab(d_append_records_, d_append_records_bytes_);
    } else {
      enzo::device_pool::free_host_slab(d_append_records_, d_append_records_bytes_);
    }
    d_append_records_ = nullptr;
  }
  if (d_append_count_ != nullptr) {
    const std::size_t cnt_bytes = enzo::target::align_up_bytes(sizeof(std::int32_t));
    if (d_append_is_device_slab_) {
      enzo::device_pool::free_device_slab(d_append_count_, cnt_bytes);
    } else {
      enzo::device_pool::free_host_slab(d_append_count_, cnt_bytes);
    }
    d_append_count_ = nullptr;
  }
  // Zero append descriptors and tracked host/device capacity byte counters.
  d_append_records_bytes_ = 0;
  d_append_capacity_ = 0;
  d_append_is_device_slab_ = false;
  has_device_appends_ = false;
  host_non_dm_slots_.clear();
  host_non_dm_slots_valid_ = false;
  for (int l = 0; l < MAX_DEPTH_OF_HIERARCHY; ++l) {
    host_grid_meta_dirty_[l] = false;
    host_grid_idx_unpermuted_[l] = false;
  }

  capacity_ = 0;
  dev_capacity_ = 0;
  accel_capacity_ = 0;
  dev_accel_capacity_ = 0;
  accel_num_comp_ = 0;
  h_coord_bytes_ = 0;
  h_real_bytes_ = 0;
  h_pint_bytes_ = 0;
  h_int_bytes_ = 0;
  h_i8_bytes_ = 0;
  h_acc_bytes_ = 0;
  d_coord_bytes_ = 0;
  d_real_bytes_ = 0;
  d_pint_bytes_ = 0;
  d_int_bytes_ = 0;
  d_i8_bytes_ = 0;
  d_acc_bytes_ = 0;
}

// Grows the host attribute pointer set when NumberOfParticleAttributes increases after
// allocation, NUMA-zeroing each new channel and rebinding local grid slice views.
// Caller must hold residency_mtx_ or be in a single-threaded lifecycle phase.
void RankParticleStore::sync_num_attrs_host() {
  if (NumberOfParticleAttributes > num_attrs_ &&
      NumberOfParticleAttributes <= MAX_NUMBER_OF_PARTICLE_ATTRIBUTES) {
    const int old_attrs = num_attrs_;
    num_attrs_ = NumberOfParticleAttributes;
    if (capacity_ > 0 && h_real_bytes_ > 0) {
      for (int a = old_attrs; a < num_attrs_; ++a) {
        if (h_attr_[a] == nullptr) {
          h_attr_[a] = static_cast<Real *>(enzo::device_pool::alloc_host_slab(h_real_bytes_));
          enzo::device_pool::zero_host_slab_numa(h_attr_[a], static_cast<std::size_t>(capacity_));
          if (enzo::target::unified_memory_compiled()) {
            d_attr_[a] = h_attr_[a];
          }
        }
      }
      for (int g = 0; g < num_local_grids_; ++g) {
        bind_single_grid_view(g);
      }
    }
  }
}

void RankParticleStore::ensure_host_capacity(int needed) {
  std::lock_guard<std::mutex> lock(residency_mtx_);
  ensure_host_capacity_locked(needed);
}

// Ensures host SoA slabs (plus already-allocated acceleration channels) can hold at
// least needed particles while preserving [0, num_particles_). Aliases d_* pointers on
// unified-memory builds and rebinds local grid slice views (including active accel
// bindings) so no grid retains dangling pointers after reallocation.
// Caller must hold residency_mtx_.
void RankParticleStore::ensure_host_capacity_locked(int needed) {
  sync_num_attrs_host();
  if (needed <= capacity_) {
    return;
  }

  const int new_cap = compute_next_capacity(capacity_, needed);
  const std::size_t cap_sz = static_cast<std::size_t>(new_cap);
  const std::size_t new_coord_bytes = enzo::target::align_up_bytes(cap_sz * sizeof(Coord));
  const std::size_t new_real_bytes = enzo::target::align_up_bytes(cap_sz * sizeof(Real));
  const std::size_t new_pint_bytes = enzo::target::align_up_bytes(cap_sz * sizeof(PINT));
  const std::size_t new_int_bytes = enzo::target::align_up_bytes(cap_sz * sizeof(int));
  const std::size_t new_i8_bytes = enzo::target::align_up_bytes(cap_sz * sizeof(std::int8_t));

  const std::size_t copy_n = static_cast<std::size_t>(num_particles_);

  // Copy-on-grow helper allocating a 128B-aligned host slab and freeing the old one.
  auto grow_channel = [&](auto *&ptr, std::size_t old_bytes, std::size_t new_bytes) {
    using ElemT = std::remove_pointer_t<std::remove_reference_t<decltype(ptr)>>;
    auto *new_ptr = static_cast<ElemT *>(enzo::device_pool::alloc_host_slab(new_bytes));
    if (ptr != nullptr && copy_n > 0) {
      std::memcpy(new_ptr, ptr, copy_n * sizeof(ElemT));
    }
    if (ptr != nullptr) {
      enzo::device_pool::free_host_slab(ptr, old_bytes);
    }
    ptr = new_ptr;
  };

  for (int d = 0; d < rank_ndim_; ++d) {
    grow_channel(h_pos_[d], h_coord_bytes_, new_coord_bytes);
    grow_channel(h_vel_[d], h_real_bytes_, new_real_bytes);
  }
  grow_channel(h_mass_, h_real_bytes_, new_real_bytes);
  grow_channel(h_id_, h_pint_bytes_, new_pint_bytes);
  grow_channel(h_type_, h_int_bytes_, new_int_bytes);
  for (int a = 0; a < num_attrs_; ++a) {
    grow_channel(h_attr_[a], h_real_bytes_, new_real_bytes);
  }
  grow_channel(h_local_grid_idx_, h_int_bytes_, new_int_bytes);
  grow_channel(h_level_, h_i8_bytes_, new_i8_bytes);

  // Grow optional acceleration/potential channels in lockstep when already active.
  if (accel_capacity_ > 0 && accel_num_comp_ > 0) {
    for (int c = 0; c < accel_num_comp_; ++c) {
      grow_channel(h_acc_[c], h_acc_bytes_, new_real_bytes);
    }
    accel_capacity_ = new_cap;
    h_acc_bytes_ = new_real_bytes;
  }

  capacity_ = new_cap;
  h_coord_bytes_ = new_coord_bytes;
  h_real_bytes_ = new_real_bytes;
  h_pint_bytes_ = new_pint_bytes;
  h_int_bytes_ = new_int_bytes;
  h_i8_bytes_ = new_i8_bytes;

  // On unified-memory builds keep device aliases synchronized with the new host slabs.
  if (enzo::target::unified_memory_compiled()) {
    for (int d = 0; d < rank_ndim_; ++d) {
      d_pos_[d] = h_pos_[d];
      d_vel_[d] = h_vel_[d];
    }
    d_mass_ = h_mass_;
    d_id_ = h_id_;
    d_type_ = h_type_;
    for (int a = 0; a < num_attrs_; ++a) {
      d_attr_[a] = h_attr_[a];
    }
    d_local_grid_idx_ = h_local_grid_idx_;
    d_level_ = h_level_;
    dev_capacity_ = capacity_;
    if (accel_capacity_ > 0 && accel_num_comp_ > 0) {
      for (int c = 0; c < accel_num_comp_; ++c) {
        d_acc_[c] = h_acc_[c];
      }
      dev_accel_capacity_ = accel_capacity_;
    }
  }

  // Rebind any already-registered local grid views so no pointer dangles after reallocation,
  // preserving existing store-backed ParticleAcceleration slice bindings on untouched levels.
  for (int g = 0; g < num_local_grids_; ++g) {
    grid *gp = local_grids_[static_cast<std::size_t>(g)];
    const bool keep_acc = (gp != nullptr && gp->IsStoreBackedParticleAccelSlice() &&
                           accel_capacity_ > 0 && accel_num_comp_ > 0);
    const int prev_ncomp = keep_acc ? std::min(gp->GetParticleAccelNumComponents(),
                                               std::min(accel_num_comp_, MAX_DIMENSION + 1))
                                    : 0;
    bind_single_grid_view(g);
    if (keep_acc && prev_ncomp > 0) {
      const int sb = gp->GetParticleSliceBegin();
      Real *ptrs[MAX_DIMENSION + 1] = {nullptr};
      for (int c = 0; c < prev_ncomp; ++c) {
        ptrs[c] = (h_acc_[c] != nullptr) ? (h_acc_[c] + sb) : nullptr;
      }
      gp->BindStoreParticleAccelSlice(prev_ncomp, ptrs);
    }
  }
}

void RankParticleStore::ensure_device_capacity() {
  std::lock_guard<std::mutex> lock(residency_mtx_);
  ensure_device_capacity_locked();
}

// ============================================================================
// ensure_device_capacity_locked
//
// Purpose:
//   Grows discrete-device SoA slabs to match host capacity_ (or aliases h_*
//   on unified-memory builds) while preserving all currently device-valid
//   particle and acceleration levels via device-to-device copies.
//
// Memory & Residency Invariant:
//   Copies only up to the highest level_offsets_[l + 1] belonging to a
//   kDeviceValid / kBothValid level, avoiding wasted D2D traffic over dead
//   tail capacity or host-only levels. Releases unused device acceleration
//   slabs lazily when no level holds device-valid accelerations.
//   Caller must hold residency_mtx_.
//
// Algorithm Steps:
//   Step 1: Handle inactive-GPU, unified-memory, and already-sized fast paths.
//   Step 2: Compute highest device-valid particle index and grow core slabs.
//   Step 3: Grow or lazily free device acceleration/potential slabs.
//   Step 4: Commit updated device capacity and aligned slab byte counts.
// ============================================================================
void RankParticleStore::ensure_device_capacity_locked() {
  // Step 1: Sync attribute count and handle non-discrete or already-allocated paths.
  sync_num_attrs_host();
  if (!enzo::target::gpu_active() || capacity_ <= 0) {
    return;
  }
  if (enzo::target::unified_memory_compiled()) {
    for (int d = 0; d < rank_ndim_; ++d) {
      d_pos_[d] = h_pos_[d];
      d_vel_[d] = h_vel_[d];
    }
    d_mass_ = h_mass_;
    d_id_ = h_id_;
    d_type_ = h_type_;
    for (int a = 0; a < num_attrs_; ++a) {
      d_attr_[a] = h_attr_[a];
    }
    d_local_grid_idx_ = h_local_grid_idx_;
    d_level_ = h_level_;
    dev_capacity_ = capacity_;
    return;
  }

  // Ensure any newly enabled attribute channels exist and are zero-initialized on device.
  if (dev_capacity_ >= capacity_) {
    for (int a = 0; a < num_attrs_; ++a) {
      if (d_attr_[a] == nullptr && d_real_bytes_ > 0) {
        d_attr_[a] = static_cast<Real *>(enzo::device_pool::alloc_device_slab(d_real_bytes_));
        enzo::device_pool::zero_device_slab(d_attr_[a], d_real_bytes_);
      }
    }
    return;
  }

  // Step 2: Reallocate core SoA device slabs, preserving only device-valid level ranges.
  const std::size_t cap_sz = static_cast<std::size_t>(capacity_);
  const std::size_t new_coord_bytes = enzo::target::align_up_bytes(cap_sz * sizeof(Coord));
  const std::size_t new_real_bytes = enzo::target::align_up_bytes(cap_sz * sizeof(Real));
  const std::size_t new_pint_bytes = enzo::target::align_up_bytes(cap_sz * sizeof(PINT));
  const std::size_t new_int_bytes = enzo::target::align_up_bytes(cap_sz * sizeof(int));
  const std::size_t new_i8_bytes = enzo::target::align_up_bytes(cap_sz * sizeof(std::int8_t));

  // Compute highest index belonging to any currently device-valid level.
  int preserve_end = 0;
  for (int l = 0; l < MAX_DEPTH_OF_HIERARCHY; ++l) {
    if (is_device_valid_state(level_residency_[l])) {
      preserve_end = std::max(preserve_end, level_offsets_[l + 1]);
    }
  }
  const std::size_t copy_n =
      static_cast<std::size_t>(std::min(preserve_end, std::min(dev_capacity_, num_particles_)));

  auto grow_dev_channel = [&](auto *&dptr, std::size_t old_bytes, std::size_t new_bytes) {
    using ElemT = std::remove_pointer_t<std::remove_reference_t<decltype(dptr)>>;
    auto *new_d = static_cast<ElemT *>(enzo::device_pool::alloc_device_slab(new_bytes));
    if (dptr != nullptr && copy_n > 0) {
      enzo::device_pool::memcpy_d2d(new_d, dptr, copy_n * sizeof(ElemT));
    } else if (dptr == nullptr && new_bytes > 0) {
      enzo::device_pool::zero_device_slab(new_d, new_bytes);
    }
    if (dptr != nullptr) {
      enzo::device_pool::free_device_slab(dptr, old_bytes);
    }
    dptr = new_d;
  };

  // Grow coordinate, kinematic, identity, attribute, and CSR-routing slabs via D2D copy.
  for (int d = 0; d < rank_ndim_; ++d) {
    grow_dev_channel(d_pos_[d], d_coord_bytes_, new_coord_bytes);
    grow_dev_channel(d_vel_[d], d_real_bytes_, new_real_bytes);
  }
  grow_dev_channel(d_mass_, d_real_bytes_, new_real_bytes);
  grow_dev_channel(d_id_, d_pint_bytes_, new_pint_bytes);
  grow_dev_channel(d_type_, d_int_bytes_, new_int_bytes);
  for (int a = 0; a < num_attrs_; ++a) {
    grow_dev_channel(d_attr_[a], d_real_bytes_, new_real_bytes);
  }
  grow_dev_channel(d_local_grid_idx_, d_int_bytes_, new_int_bytes);
  grow_dev_channel(d_level_, d_i8_bytes_, new_i8_bytes);

  // Step 3: Preserve device-valid acceleration slabs or free idle ones lazily.
  if (dev_accel_capacity_ > 0 && accel_num_comp_ > 0) {
    int preserve_acc_end = 0;
    bool any_acc_dev_valid = false;
    for (int l = 0; l < MAX_DEPTH_OF_HIERARCHY; ++l) {
      if (is_device_valid_state(accel_residency_[l])) {
        any_acc_dev_valid = true;
        preserve_acc_end = std::max(preserve_acc_end, level_offsets_[l + 1]);
      }
    }
    if (any_acc_dev_valid) {
      const std::size_t copy_acc_n = static_cast<std::size_t>(
          std::min(preserve_acc_end, std::min(dev_accel_capacity_, num_particles_)));
      for (int c = 0; c < accel_num_comp_; ++c) {
        auto *new_d = static_cast<Real *>(enzo::device_pool::alloc_device_slab(new_real_bytes));
        if (d_acc_[c] != nullptr && copy_acc_n > 0) {
          enzo::device_pool::memcpy_d2d(new_d, d_acc_[c], copy_acc_n * sizeof(Real));
        } else if (new_real_bytes > 0) {
          enzo::device_pool::zero_device_slab(new_d, new_real_bytes);
        }
        if (d_acc_[c] != nullptr) {
          enzo::device_pool::free_device_slab(d_acc_[c], d_acc_bytes_);
        }
        d_acc_[c] = new_d;
      }
      dev_accel_capacity_ = capacity_;
      d_acc_bytes_ = new_real_bytes;
    } else {
      // Lazily release unused device acceleration slabs until ensure_accel_capacity(..., true).
      for (int c = 0; c < 4; ++c) {
        if (d_acc_[c] != nullptr) {
          enzo::device_pool::free_device_slab(d_acc_[c], d_acc_bytes_);
          d_acc_[c] = nullptr;
        }
      }
      dev_accel_capacity_ = 0;
      d_acc_bytes_ = 0;
    }
  }

  // Step 4: Publish new discrete-device capacity and per-type aligned byte sizes.
  dev_capacity_ = capacity_;
  d_coord_bytes_ = new_coord_bytes;
  d_real_bytes_ = new_real_bytes;
  d_pint_bytes_ = new_pint_bytes;
  d_int_bytes_ = new_int_bytes;
  d_i8_bytes_ = new_i8_bytes;
}

void RankParticleStore::ensure_accel_capacity(bool include_pot, bool need_device) {
  std::lock_guard<std::mutex> lock(residency_mtx_);
  ensure_accel_capacity_locked(include_pot, need_device);
}

// Allocates or grows host (and optionally discrete-device when need_device is true)
// particle acceleration slabs (rank_ndim_ components, plus potential when include_pot
// is true) in code acceleration / specific-energy units. Zero-fills new tail entries
// and rebinds store-backed grid acceleration slices after host reallocation.
// Caller must hold residency_mtx_.
void RankParticleStore::ensure_accel_capacity_locked(bool include_pot, bool need_device) {
  const int want_comp = std::min(4, std::max(1, rank_ndim_) + (include_pot ? 1 : 0));
  const int target_cap = std::max(capacity_, std::max(num_particles_, 1));
  if (target_cap > capacity_) {
    ensure_host_capacity_locked(target_cap);
  }
  const int cap = std::max(capacity_, 1);
  const std::size_t want_bytes =
      enzo::target::align_up_bytes(static_cast<std::size_t>(cap) * sizeof(Real));
  const std::size_t copy_n =
      static_cast<std::size_t>(std::min(num_particles_, std::max(accel_capacity_, 0)));

  // Allocate or grow host acceleration slabs, zeroing newly appended capacity slots.
  bool host_reallocated = false;
  if (accel_capacity_ < cap || want_comp > accel_num_comp_) {
    for (int c = 0; c < want_comp; ++c) {
      if (h_acc_[c] == nullptr || accel_capacity_ < cap) {
        auto *new_h = static_cast<Real *>(enzo::device_pool::alloc_host_slab(want_bytes));
        if (h_acc_[c] != nullptr && copy_n > 0) {
          std::memcpy(new_h, h_acc_[c], copy_n * sizeof(Real));
          if (static_cast<std::size_t>(cap) > copy_n) {
            std::memset(new_h + copy_n, 0, (static_cast<std::size_t>(cap) - copy_n) * sizeof(Real));
          }
        } else {
          enzo::device_pool::zero_host_slab_numa(new_h, static_cast<std::size_t>(cap));
        }
        if (h_acc_[c] != nullptr) {
          enzo::device_pool::free_host_slab(h_acc_[c], h_acc_bytes_);
        }
        host_reallocated = true;
        h_acc_[c] = new_h;
      }
    }
    accel_capacity_ = cap;
    h_acc_bytes_ = want_bytes;
    accel_num_comp_ = std::max(accel_num_comp_, want_comp);
  }

  // Mirror host pointers on unified memory, or grow device slabs for device-valid levels.
  if (enzo::target::unified_memory_compiled()) {
    for (int c = 0; c < accel_num_comp_; ++c) {
      d_acc_[c] = h_acc_[c];
    }
    dev_accel_capacity_ = accel_capacity_;
    d_acc_bytes_ = h_acc_bytes_;
  } else if (need_device && enzo::target::gpu_active()) {
    if (dev_accel_capacity_ < cap ||
        (accel_num_comp_ > 0 && d_acc_[accel_num_comp_ - 1] == nullptr)) {
      int preserve_end = 0;
      for (int l = 0; l < MAX_DEPTH_OF_HIERARCHY; ++l) {
        if (is_device_valid_state(accel_residency_[l])) {
          preserve_end = std::max(preserve_end, level_offsets_[l + 1]);
        }
      }
      const std::size_t copy_dev_n = static_cast<std::size_t>(
          std::min(preserve_end, std::min(dev_accel_capacity_, num_particles_)));
      for (int c = 0; c < accel_num_comp_; ++c) {
        if (d_acc_[c] == nullptr || dev_accel_capacity_ < cap) {
          auto *new_d = static_cast<Real *>(enzo::device_pool::alloc_device_slab(want_bytes));
          if (d_acc_[c] != nullptr && copy_dev_n > 0) {
            enzo::device_pool::memcpy_d2d(new_d, d_acc_[c], copy_dev_n * sizeof(Real));
          } else if (want_bytes > 0) {
            enzo::device_pool::zero_device_slab(new_d, want_bytes);
          }
          if (d_acc_[c] != nullptr) {
            enzo::device_pool::free_device_slab(d_acc_[c], d_acc_bytes_);
          }
          d_acc_[c] = new_d;
        }
      }
      dev_accel_capacity_ = cap;
      d_acc_bytes_ = want_bytes;
    }
  }

  // Refresh grid ParticleAcceleration slice pointers if any host slab moved.
  if (host_reallocated) {
    for (int gi = 0; gi < num_local_grids_; ++gi) {
      grid *gp = local_grids_[static_cast<std::size_t>(gi)];
      if (gp != nullptr && gp->IsStoreBackedParticleAccelSlice()) {
        const int sb = gp->GetParticleSliceBegin();
        const int nc = std::min(gp->GetParticleAccelNumComponents(),
                                std::min(accel_num_comp_, MAX_DIMENSION + 1));
        if (nc <= 0) {
          continue;
        }
        Real *ptrs[MAX_DIMENSION + 1] = {nullptr};
        for (int c = 0; c < nc; ++c) {
          ptrs[c] = (h_acc_[c] != nullptr) ? (h_acc_[c] + sb) : nullptr;
        }
        gp->BindStoreParticleAccelSlice(nc, ptrs);
      }
    }
  }
}

// Binds a store-backed grid's ParticleAcceleration slice (rank_ndim_ axes plus optional
// potential when include_pot is true) directly into the rank SoA acceleration slabs.
// Optionally zeros [slice_begin, slice_begin + count) on each valid host/device domain
// and promotes kUnallocated levels. Acquires residency_mtx_.
void RankParticleStore::bind_grid_accel_slice(grid *g, int count, bool include_pot,
                                              bool zero_init) {
  if (g == nullptr || !g->IsStoreBackedParticleSlice() || count <= 0) {
    return;
  }
  std::lock_guard<std::mutex> lock(residency_mtx_);
  const int gidx = g->GetParticleStoreLocalGridIdx();
  const int sb = g->GetParticleSliceBegin();
  if (gidx < 0 || gidx >= num_local_grids_ || sb < 0 || sb + count > num_particles_) {
    return;
  }
  const int lvl = std::max(
      0, std::min(MAX_DEPTH_OF_HIERARCHY - 1, grid_geom_[static_cast<std::size_t>(gidx)].level));
  const bool dev_valid = is_device_valid_state(accel_residency_[lvl]);
  ensure_accel_capacity_locked(include_pot, dev_valid && enzo::target::gpu_active());

  // Zero valid host and discrete-device slices when caller requests fresh accumulators.
  const int ncomp = std::min(accel_num_comp_, std::max(1, rank_ndim_) + (include_pot ? 1 : 0));
  if (zero_init) {
    const std::size_t bytes = static_cast<std::size_t>(count) * sizeof(Real);
    if (accel_residency_[lvl] == enzo::target::Residency::kUnallocated ||
        is_host_valid_state(accel_residency_[lvl])) {
      for (int c = 0; c < ncomp; ++c) {
        if (h_acc_[c] != nullptr) {
          std::memset(h_acc_[c] + sb, 0, bytes);
        }
      }
    }
    if (dev_valid && enzo::target::gpu_active() && !enzo::target::unified_memory_compiled()) {
      for (int c = 0; c < ncomp; ++c) {
        if (d_acc_[c] != nullptr) {
          enzo::device_pool::zero_device_slab(d_acc_[c] + sb, bytes);
        }
      }
    }
  }
  if (accel_residency_[lvl] == enzo::target::Residency::kUnallocated) {
    accel_residency_[lvl] = enzo::target::unified_memory_compiled()
                                ? enzo::target::Residency::kBothValid
                                : enzo::target::Residency::kHostValid;
  }

  Real *ptrs[MAX_DIMENSION + 1] = {nullptr};
  for (int c = 0; c < ncomp; ++c) {
    ptrs[c] = (h_acc_[c] != nullptr) ? (h_acc_[c] + sb) : nullptr;
  }
  g->BindStoreParticleAccelSlice(ncomp, ptrs);
}

enzo::target::Residency RankParticleStore::accel_level_residency(int level) const noexcept {
  std::lock_guard<std::mutex> lock(residency_mtx_);
  if (level < 0 || level >= MAX_DEPTH_OF_HIERARCHY) {
    return enzo::target::Residency::kUnallocated;
  }
  return accel_residency_[level];
}

// Marks a non-empty level's acceleration slab host-dirty (kBothValid on unified memory,
// kHostValid on discrete GPUs). Acquires residency_mtx_.
void RankParticleStore::mark_accel_level_host_dirty(int level) noexcept {
  std::lock_guard<std::mutex> lock(residency_mtx_);
  if (level < 0 || level >= MAX_DEPTH_OF_HIERARCHY ||
      level_offsets_[level + 1] <= level_offsets_[level]) {
    return;
  }
  accel_residency_[level] = enzo::target::unified_memory_compiled()
                                ? enzo::target::Residency::kBothValid
                                : enzo::target::Residency::kHostValid;
}

// Marks a non-empty level's acceleration slab device-dirty (kBothValid on unified
// memory, kDeviceValid on discrete GPUs). Acquires residency_mtx_.
void RankParticleStore::mark_accel_level_device_dirty(int level) noexcept {
  std::lock_guard<std::mutex> lock(residency_mtx_);
  if (level < 0 || level >= MAX_DEPTH_OF_HIERARCHY ||
      level_offsets_[level + 1] <= level_offsets_[level]) {
    return;
  }
  accel_residency_[level] = enzo::target::unified_memory_compiled()
                                ? enzo::target::Residency::kBothValid
                                : enzo::target::Residency::kDeviceValid;
}

void RankParticleStore::require_accel_level_on_device(int level, enzo::target::AccessMode mode) {
  std::lock_guard<std::mutex> lock(residency_mtx_);
  require_accel_level_on_device_locked(level, mode);
}

// Ensures level's acceleration/potential slice is valid on device for access mode
// (skipping H2D on kWriteOverwrite or kUnallocated). Promotes residency to kBothValid
// for read-only H2D syncs or kDeviceValid for mutating modes. Caller holds residency_mtx_.
void RankParticleStore::require_accel_level_on_device_locked(int level,
                                                             enzo::target::AccessMode mode) {
  if (!initialized_ || level < 0 || level >= MAX_DEPTH_OF_HIERARCHY) {
    return;
  }
  const int begin = level_offsets_[level];
  const int end = level_offsets_[level + 1];
  const int count = end - begin;
  if (count <= 0) {
    return;
  }
  ensure_accel_capacity_locked(accel_num_comp_ > rank_ndim_, enzo::target::gpu_active());
  if (!enzo::target::gpu_active()) {
    if (accel_residency_[level] == enzo::target::Residency::kUnallocated) {
      accel_residency_[level] = enzo::target::Residency::kHostValid;
    }
    return;
  }
  if (enzo::target::unified_memory_compiled()) {
    accel_residency_[level] = enzo::target::Residency::kBothValid;
    return;
  }
  // Handle overwrite/unallocated transitions without unnecessary H2D bandwidth.
  if (mode == enzo::target::AccessMode::kWriteOverwrite ||
      accel_residency_[level] == enzo::target::Residency::kUnallocated) {
    accel_residency_[level] = enzo::target::Residency::kDeviceValid;
    return;
  }
  if (!is_device_valid_state(accel_residency_[level])) {
    const std::size_t bytes = static_cast<std::size_t>(count) * sizeof(Real);
    const auto grp = enzo::target::FieldGroupIndex::kParticleAccel;
    for (int c = 0; c < accel_num_comp_; ++c) {
      if (d_acc_[c] != nullptr && h_acc_[c] != nullptr) {
        enzo::device_pool::memcpy_h2d(d_acc_[c] + begin, h_acc_[c] + begin, bytes, level, grp);
      }
    }
    accel_residency_[level] = (mode == enzo::target::AccessMode::kReadOnly)
                                  ? enzo::target::Residency::kBothValid
                                  : enzo::target::Residency::kDeviceValid;
  } else if (mode == enzo::target::AccessMode::kReadWrite) {
    accel_residency_[level] = enzo::target::Residency::kDeviceValid;
  }
}

void RankParticleStore::require_accel_level_on_host(int level, enzo::target::AccessMode mode) {
  std::lock_guard<std::mutex> lock(residency_mtx_);
  require_accel_level_on_host_locked(level, mode);
}

// Ensures level's acceleration/potential slice is valid on host for access mode,
// copying device-to-host only when device is authoritative and host is stale. Promotes
// residency to kBothValid (read-only) or kHostValid (write). Caller holds residency_mtx_.
void RankParticleStore::require_accel_level_on_host_locked(int level,
                                                           enzo::target::AccessMode mode) {
  if (!initialized_ || level < 0 || level >= MAX_DEPTH_OF_HIERARCHY) {
    return;
  }
  const int begin = level_offsets_[level];
  const int end = level_offsets_[level + 1];
  const int count = end - begin;
  if (count <= 0) {
    return;
  }
  ensure_accel_capacity_locked(accel_num_comp_ > rank_ndim_, false);
  if (!enzo::target::gpu_active() || enzo::target::unified_memory_compiled()) {
    if (!enzo::target::unified_memory_compiled() && mode != enzo::target::AccessMode::kReadOnly) {
      accel_residency_[level] = enzo::target::Residency::kHostValid;
    }
    return;
  }
  // Perform D2H copy when device holds the only valid acceleration state for this level.
  if (mode == enzo::target::AccessMode::kWriteOverwrite ||
      accel_residency_[level] == enzo::target::Residency::kUnallocated) {
    accel_residency_[level] = enzo::target::Residency::kHostValid;
    return;
  }
  if (!is_host_valid_state(accel_residency_[level]) &&
      is_device_valid_state(accel_residency_[level])) {
    const std::size_t bytes = static_cast<std::size_t>(count) * sizeof(Real);
    const auto grp = enzo::target::FieldGroupIndex::kParticleAccel;
    for (int c = 0; c < accel_num_comp_; ++c) {
      if (h_acc_[c] != nullptr && d_acc_[c] != nullptr) {
        enzo::device_pool::memcpy_d2h(h_acc_[c] + begin, d_acc_[c] + begin, bytes, level, grp);
      }
    }
    accel_residency_[level] = (mode == enzo::target::AccessMode::kReadOnly)
                                  ? enzo::target::Residency::kBothValid
                                  : enzo::target::Residency::kHostValid;
  } else if (mode == enzo::target::AccessMode::kReadWrite) {
    accel_residency_[level] = enzo::target::Residency::kHostValid;
  }
}

// ============================================================================
// Hierarchy Ingestion, Slice Binding, & Legacy Migration Materialization
// ============================================================================

// Binds one local grid's non-owning host SoA slice views (positions, velocities, mass,
// ID, type, attributes) to [grid_offsets_[idx], grid_offsets_[idx + 1]). Does not modify
// device residency or allocation ownership.
void RankParticleStore::bind_single_grid_view(int local_grid_idx) noexcept {
  if (local_grid_idx < 0 || local_grid_idx >= num_local_grids_) {
    return;
  }
  grid *g = local_grids_[static_cast<std::size_t>(local_grid_idx)];
  if (g == nullptr) {
    return;
  }
  const int begin = grid_offsets_[static_cast<std::size_t>(local_grid_idx)];
  const int end = grid_offsets_[static_cast<std::size_t>(local_grid_idx + 1)];
  const int count = end - begin;
  const int glvl = grid_geom_[static_cast<std::size_t>(local_grid_idx)].level;
  const bool unpermuted =
      (glvl >= 0 && glvl < MAX_DEPTH_OF_HIERARCHY && host_grid_idx_unpermuted_[glvl]);

  if (unpermuted) {
    // Keep store-backed slice identity (`local_grid_idx`, `count`) intact while
    // leaving per-grid host pointers null so interleaved channels cannot be
    // dereferenced as contiguous per-grid ranges before permutation completes.
    g->BindParticleStoreSlice(local_grid_idx, begin, count, rank_ndim_, num_attrs_, nullptr,
                              nullptr, nullptr, nullptr, nullptr, nullptr);
    return;
  }

  Coord *pos_slice[MAX_DIMENSION] = {nullptr, nullptr, nullptr};
  Real *vel_slice[MAX_DIMENSION] = {nullptr, nullptr, nullptr};
  for (int d = 0; d < rank_ndim_; ++d) {
    pos_slice[d] = (h_pos_[d] != nullptr) ? (h_pos_[d] + begin) : nullptr;
    vel_slice[d] = (h_vel_[d] != nullptr) ? (h_vel_[d] + begin) : nullptr;
  }
  Real *mass_slice = (h_mass_ != nullptr) ? (h_mass_ + begin) : nullptr;
  PINT *id_slice = (h_id_ != nullptr) ? (h_id_ + begin) : nullptr;
  int *type_slice = (h_type_ != nullptr) ? (h_type_ + begin) : nullptr;
  Real *attr_slice[MAX_NUMBER_OF_PARTICLE_ATTRIBUTES] = {nullptr};
  for (int a = 0; a < num_attrs_; ++a) {
    attr_slice[a] = (h_attr_[a] != nullptr) ? (h_attr_[a] + begin) : nullptr;
  }
  g->BindParticleStoreSlice(local_grid_idx, begin, count, rank_ndim_, num_attrs_, pos_slice,
                            vel_slice, mass_slice, id_slice, type_slice, attr_slice);
}

void RankParticleStore::bind_all_local_grid_views(LevelHierarchyEntry * /*LevelArray*/[]) {
  for (int g = 0; g < num_local_grids_; ++g) {
    bind_single_grid_view(g);
  }
}

// Detaches a destroyed grid object from the store: tombstones its CSR particle range
// (kDeletedParticleType, FLOAT_UNDEFINED mass), removes pending device mirrors and
// special-ID entries, marks lowest_mutated_level_, and nulls the local_grids_ slot.
// Syncs compact id/type/mass deltas when the level is discrete-device-only.
// Lock order: acquires mutation_mtx_ then residency_mtx_.
void RankParticleStore::detach_destroyed_grid(grid *g) noexcept {
  if (g == nullptr) {
    return;
  }
  std::lock_guard<std::mutex> mut_lock(mutation_mtx_);
  std::lock_guard<std::mutex> res_lock(residency_mtx_);
  const int idx = g->GetParticleStoreLocalGridIdx();
  if (idx >= 0 && idx < static_cast<int>(local_grids_.size()) &&
      local_grids_[static_cast<std::size_t>(idx)] == g) {
    if (idx + 1 < static_cast<int>(grid_offsets_.size())) {
      const int b = grid_offsets_[static_cast<std::size_t>(idx)];
      const int e = grid_offsets_[static_cast<std::size_t>(idx + 1)];
      const int lvl = (idx < static_cast<int>(grid_geom_.size()))
                          ? std::max(0, grid_geom_[static_cast<std::size_t>(idx)].level)
                          : 0;
      const bool dev_only_slice = (e > b) && !is_host_valid_state(level_residency_[lvl]) &&
                                  is_device_valid_state(level_residency_[lvl]) &&
                                  enzo::target::gpu_active() &&
                                  !enzo::target::unified_memory_compiled();
      if (dev_only_slice) {
        if (!pending_device_mirrors_.empty()) {
          flush_pending_device_mirrors_locked();
        }
        // Pull compact IDs for special-table eviction, then tombstone host metadata.
        const std::size_t n_slice = static_cast<std::size_t>(e - b);
        const auto grp = enzo::target::FieldGroupIndex::kParticles;
        if (h_id_ != nullptr && d_id_ != nullptr) {
          enzo::device_pool::memcpy_d2h(h_id_ + b, d_id_ + b, n_slice * sizeof(PINT), lvl, grp);
        }
        for (int s = b; s < e; ++s) {
          auto pit = pending_mirror_slot_idx_.find(s);
          if (pit != pending_mirror_slot_idx_.end()) {
            if (pit->second < pending_device_mirrors_.size()) {
              pending_device_mirrors_[pit->second].slot = -1;
            }
            pending_mirror_slot_idx_.erase(pit);
          }
          if (h_id_ != nullptr) {
            const PINT pid = h_id_[s];
            if (pid >= 0 && pid != INT_UNDEFINED) {
              special_id_to_slot_.erase(pid);
            }
          }
          if (h_type_ != nullptr) {
            h_type_[s] = kDeletedParticleType;
          }
          if (h_mass_ != nullptr) {
            h_mass_[s] = FLOAT_UNDEFINED;
          }
        }
        // Propagate tombstone type/mass sentinels back to the discrete-device slab.
        if (h_type_ != nullptr && d_type_ != nullptr) {
          enzo::device_pool::memcpy_h2d(d_type_ + b, h_type_ + b, n_slice * sizeof(int), lvl, grp);
        }
        if (h_mass_ != nullptr && d_mass_ != nullptr) {
          enzo::device_pool::memcpy_h2d(d_mass_ + b, h_mass_ + b, n_slice * sizeof(Real), lvl, grp);
        }
      } else {
        // Host-resident path: cancel pending mirrors, erase special IDs, and tombstone.
        if (e > b && !is_host_valid_state(level_residency_[lvl])) {
          require_level_on_host_locked(lvl, enzo::target::AccessMode::kReadWrite);
        }
        for (int s = b; s < e; ++s) {
          auto pit = pending_mirror_slot_idx_.find(s);
          if (pit != pending_mirror_slot_idx_.end()) {
            if (pit->second < pending_device_mirrors_.size()) {
              pending_device_mirrors_[pit->second].slot = -1;
            }
            pending_mirror_slot_idx_.erase(pit);
          }
          if (h_id_ != nullptr) {
            const PINT pid = h_id_[s];
            if (pid >= 0 && pid != INT_UNDEFINED) {
              special_id_to_slot_.erase(pid);
            }
          }
          if (h_type_ != nullptr) {
            h_type_[s] = kDeletedParticleType;
          }
          if (h_mass_ != nullptr) {
            h_mass_[s] = FLOAT_UNDEFINED;
          }
        }
      }
      // Record tombstones so the next flush_mutations compacts the grid's empty range.
      if (e > b) {
        has_tombstones_ = true;
        const int lvl = (idx < static_cast<int>(grid_geom_.size()))
                            ? grid_geom_[static_cast<std::size_t>(idx)].level
                            : 0;
        lowest_mutated_level_ = std::min(lowest_mutated_level_, std::max(0, lvl));
      }
    }
    local_grids_[static_cast<std::size_t>(idx)] = nullptr;
  }
  grid_deletion_deltas_.erase(g);
  grid_input_sources_.erase(g);
}

// Scans host-authoritative [begin_slot, end_slot) and upserts all valid special-indexed
// particle IDs into special_id_to_slot_. Clears the table first when covering the full
// store [0, num_particles_).
void RankParticleStore::rebuild_special_table_from_range(int begin_slot, int end_slot) {
  const bool full_rebuild = (begin_slot <= 0 && end_slot >= num_particles_);
  if (full_rebuild) {
    special_id_to_slot_.clear();
    host_non_dm_slots_.clear();
    host_non_dm_slots_valid_ = true;
  } else {
    host_non_dm_slots_.clear();
    host_non_dm_slots_valid_ = false;
  }
  if (h_id_ == nullptr || h_type_ == nullptr) {
    host_non_dm_slots_valid_ = false;
    return;
  }
  const int lo = std::max(0, begin_slot);
  const int hi = std::min(num_particles_, end_slot);
  for (int s = lo; s < hi; ++s) {
    const int pt = h_type_[s];
    const PINT pid = h_id_[s];
    if (pid >= 0 && pid != INT_UNDEFINED && is_special_indexed_particle_type(pt)) {
      special_id_to_slot_.upsert(pid, s);
    }
    if (host_non_dm_slots_valid_ && pt != PARTICLE_TYPE_DARK_MATTER) {
      if (host_non_dm_slots_.size() < 8192u) {
        host_non_dm_slots_.push_back(s);
      } else {
        host_non_dm_slots_.clear();
        host_non_dm_slots_valid_ = false;
      }
    }
  }
}

// Materializes host `h_local_grid_idx_` and `h_level_` for `level` lazily.
// When `host_grid_idx_unpermuted_[level]` is set (zero-permute in-place collapse
// across multiple base grids), downloads authoritative `d_local_grid_idx_` from
// the device rather than synthesizing monotonic `grid_offsets_` ranges.
void RankParticleStore::sync_host_grid_meta_level_locked(int level) noexcept {
  if (level < 0 || level >= MAX_DEPTH_OF_HIERARCHY || !host_grid_meta_dirty_[level]) {
    return;
  }
  if (h_local_grid_idx_ != nullptr && h_level_ != nullptr) {
    const int begin = level_offsets_[level];
    const int end = level_offsets_[level + 1];
    const int count = end - begin;
    const std::int8_t lv = static_cast<std::int8_t>(level);
    if (host_grid_idx_unpermuted_[level]) {
      if (count > 0 && enzo::target::gpu_active() && !enzo::target::unified_memory_compiled() &&
          d_local_grid_idx_ != nullptr) {
        enzo::device_pool::memcpy_d2h(h_local_grid_idx_ + begin, d_local_grid_idx_ + begin,
                                      static_cast<std::size_t>(count) * sizeof(int), level,
                                      enzo::target::FieldGroupIndex::kParticles);
      }
      if (count > 0) {
        std::memset(h_level_ + begin, static_cast<unsigned char>(lv),
                    static_cast<std::size_t>(count));
      }
    } else {
      const int gbeg = std::max(0, level_first_grid_[level]);
      const int gend = std::min(num_local_grids_, level_first_grid_[level + 1]);
      for (int g = gbeg; g < gend; ++g) {
        const int pb = grid_offsets_[static_cast<std::size_t>(g)];
        const int pe = grid_offsets_[static_cast<std::size_t>(g + 1)];
        if (pe > pb) {
          std::fill(h_local_grid_idx_ + pb, h_local_grid_idx_ + pe, g);
          std::memset(h_level_ + pb, static_cast<unsigned char>(lv),
                      static_cast<std::size_t>(pe - pb));
        }
      }
    }
  }
  host_grid_meta_dirty_[level] = false;
}

// ============================================================================
// unbind_to_standalone_slabs
//
// Purpose:
//   Materializes store-backed local grids at levels >= min_level back into
//   independent per-grid standalone slabs and truncates the store CSR suffix,
//   enabling legacy migration, rebuild, or re-ingestion routines to mutate
//   grids without aliasing store buffers.
//
// Residency & Lock Invariant:
//   Flushes staged mutations and pending device mirrors first. Discrete
//   kDeviceValid levels copy directly D2D into new per-grid device slabs
//   (AdoptNewDeviceParticleSlab) with zero D2H bounce; host-valid levels copy
//   into AllocateNewParticles host arrays. Acquires mutation_mtx_ when pruning
//   suffix appends and increments grid_layout_epoch_.
//
// Algorithm Steps:
//   Step 1: Flush pending mutations and device mirrors across [clamped_min, max].
//   Step 2: Unbind and copy each owned grid slice (D2D slab or host slab).
//   Step 3: Reset suffix level residency, offsets, and kinematics epochs.
//   Step 4: Prune special-ID entries and staged appends belonging to the suffix.
//   Step 5: Truncate CSR grid arrays to the preserved [0, clamped_min) prefix.
// ============================================================================
void RankParticleStore::unbind_to_standalone_slabs(LevelHierarchyEntry *LevelArray[],
                                                   int min_level) {
  // Step 1: Flush staged appends, tombstones, and pending mirrors before unbinding.
  if (!initialized_ || LevelArray == nullptr) {
    return;
  }
  const int clamped_min = std::max(0, std::min(min_level, MAX_DEPTH_OF_HIERARCHY - 1));
  if (!append_buffer_.empty() || has_tombstones_) {
    flush_mutations(clamped_min, LevelArray);
  }
  flush_pending_device_mirrors();

  const int prefix_particles = level_offsets_[clamped_min];
  const int prefix_grids = level_first_grid_[clamped_min];

  // Step 2: Materialize each owned store-backed grid into a standalone D2D or host slab.
  for (int lvl = clamped_min; lvl < MAX_DEPTH_OF_HIERARCHY; ++lvl) {
    if (host_grid_idx_unpermuted_[lvl]) {
      ENZO_VFAIL(
          "RankParticleStore::unbind_to_standalone_slabs: level {} particle channels are "
          "unpermuted (deferred_top_permute active); permute before unbinding.\n",
          lvl);
    }
    const enzo::target::Residency res = level_residency(lvl);
    const bool dev_only = enzo::target::gpu_active() && !enzo::target::unified_memory_compiled() &&
                          res == enzo::target::Residency::kDeviceValid;

    for (LevelHierarchyEntry *le = LevelArray[lvl]; le != nullptr; le = le->NextGridThisLevel) {
      grid *g = le->GridData;
      if (g == nullptr || g->ReturnProcessorNumber() != MyProcessorNumber ||
          !g->IsStoreBackedParticleSlice()) {
        continue;
      }
      const int begin = g->GetParticleSliceBegin();
      const int cnt = g->ReturnNumberOfParticles();
      const int gidx = g->GetParticleStoreLocalGridIdx();
      if (gidx >= 0 && gidx < static_cast<int>(local_grids_.size())) {
        local_grids_[static_cast<std::size_t>(gidx)] = nullptr;
      }
      g->UnbindParticleStoreSlice();

      if (cnt <= 0) {
        g->SetNumberOfParticles(0);
        continue;
      }

      // Allocate a 128B-aligned standalone device slab to avoid D2H+H2D migration traffic.
      if (dev_only) {
        const int ndim = std::min(rank_ndim_, MAX_DIMENSION);
        const int nattrs = std::min(num_attrs_, MAX_NUMBER_OF_PARTICLE_ATTRIBUTES);
        const enzo::slab::ParticleSlabLayout lay =
            enzo::slab::ParticleSlabLayout::compute(cnt, ndim, nattrs);
        auto *d_new =
            static_cast<std::uint8_t *>(enzo::device_pool::alloc_device_slab(lay.total_bytes));
        const std::size_t nsz = static_cast<std::size_t>(cnt);
        for (int d = 0; d < ndim; ++d) {
          enzo::device_pool::memcpy_d2d(d_new + lay.pos_off[d], d_pos_[d] + begin,
                                        nsz * sizeof(Coord));
          enzo::device_pool::memcpy_d2d(d_new + lay.vel_off[d], d_vel_[d] + begin,
                                        nsz * sizeof(Real));
        }
        enzo::device_pool::memcpy_d2d(d_new + lay.mass_off, d_mass_ + begin, nsz * sizeof(Real));
        enzo::device_pool::memcpy_d2d(d_new + lay.num_off, d_id_ + begin, nsz * sizeof(PINT));
        enzo::device_pool::memcpy_d2d(d_new + lay.type_off, d_type_ + begin, nsz * sizeof(int));
        for (int a = 0; a < nattrs; ++a) {
          enzo::device_pool::memcpy_d2d(d_new + lay.attr_off[a], d_attr_[a] + begin,
                                        nsz * sizeof(Real));
        }
        g->AdoptNewDeviceParticleSlab(cnt, d_new, lay.total_bytes);
      } else {
        // Host-valid path: allocate standalone per-grid arrays and copy CSR slices.
        g->AllocateNewParticles(cnt);
        g->SetNumberOfParticles(cnt);
        const int ndim = std::min(rank_ndim_, MAX_DIMENSION);
        const int nattrs = std::min(num_attrs_, MAX_NUMBER_OF_PARTICLE_ATTRIBUTES);
        const std::size_t nsz = static_cast<std::size_t>(cnt);
        for (int d = 0; d < ndim; ++d) {
          std::memcpy(g->GetParticlePositionHost(d), h_pos_[d] + begin, nsz * sizeof(Coord));
          std::memcpy(g->GetParticleVelocityHost(d), h_vel_[d] + begin, nsz * sizeof(Real));
        }
        std::memcpy(g->GetParticleMassHost(), h_mass_ + begin, nsz * sizeof(Real));
        std::memcpy(g->GetParticleNumberHost(), h_id_ + begin, nsz * sizeof(PINT));
        std::memcpy(g->GetParticleTypeHost(), h_type_ + begin, nsz * sizeof(int));
        for (int a = 0; a < nattrs; ++a) {
          if (g->GetParticleAttributeHost(a) != nullptr && h_attr_[a] != nullptr) {
            std::memcpy(g->GetParticleAttributeHost(a), h_attr_[a] + begin, nsz * sizeof(Real));
          }
        }
      }
    }

    // Step 3: Clear suffix level residency and collapse offsets onto the kept prefix.
    level_residency_[lvl] = enzo::target::Residency::kUnallocated;
    accel_residency_[lvl] = enzo::target::Residency::kUnallocated;
    host_grid_meta_dirty_[lvl] = false;
    host_grid_idx_unpermuted_[lvl] = false;
    ++level_kinematics_epoch_[lvl];
    ++level_layout_epoch_[lvl];
    level_offsets_[lvl + 1] = prefix_particles;
    level_first_grid_[lvl + 1] = prefix_grids;
  }
  host_non_dm_slots_.clear();
  host_non_dm_slots_valid_ = false;
  ++grid_layout_epoch_;
  ++grid_topology_epoch_;

  // Prune special-ID hash table entries and staged mutations belonging to unbound suffix slots.
  if (clamped_min == 0) {
    special_id_to_slot_.clear();
    {
      std::lock_guard<std::mutex> mut_lk(mutation_mtx_);
      append_buffer_.clear();
      has_device_appends_ = false;
      host_non_dm_slots_.clear();
      host_non_dm_slots_valid_ = false;
      for (int l = 0; l < MAX_DEPTH_OF_HIERARCHY; ++l) {
        host_grid_meta_dirty_[l] = false;
        host_grid_idx_unpermuted_[l] = false;
      }
      has_tombstones_ = false;
      lowest_mutated_level_ = MAX_DEPTH_OF_HIERARCHY;
    }
    pending_device_mirrors_.clear();
    pending_mirror_slot_idx_.clear();
  } else {
    {
      std::lock_guard<std::mutex> mut_lk(mutation_mtx_);
      append_buffer_.erase(std::remove_if(append_buffer_.begin(), append_buffer_.end(),
                                          [clamped_min](const StagedParticle &sp) {
                                            return sp.level >= clamped_min;
                                          }),
                           append_buffer_.end());
      if (lowest_mutated_level_ >= clamped_min) {
        has_tombstones_ = false;
        lowest_mutated_level_ = MAX_DEPTH_OF_HIERARCHY;
        for (const StagedParticle &sp : append_buffer_) {
          lowest_mutated_level_ = std::min(lowest_mutated_level_, std::max(0, sp.level));
        }
      }
    }
    // Tombstone special-ID table entries whose slots fell inside the truncated suffix.
    for (std::size_t i = 0; i < special_id_to_slot_.keys.size(); ++i) {
      const PINT k = special_id_to_slot_.keys[i];
      if (k != SpecialSlotTable::kEmptyKey && k != SpecialSlotTable::kTombstoneKey &&
          special_id_to_slot_.slots[i] >= prefix_particles) {
        special_id_to_slot_.keys[i] = SpecialSlotTable::kTombstoneKey;
        special_id_to_slot_.slots[i] = -1;
        if (special_id_to_slot_.live_count > 0) {
          --special_id_to_slot_.live_count;
        }
      }
    }
  }

  // Step 5: Shrink store CSR metadata back to prefix_grids and prefix_particles.
  num_particles_ = prefix_particles;
  num_local_grids_ = prefix_grids;
  local_grids_.resize(static_cast<std::size_t>(prefix_grids));
  grid_geom_.resize(static_cast<std::size_t>(prefix_grids));
  grid_offsets_.resize(static_cast<std::size_t>(prefix_grids + 1));
  grid_offsets_[static_cast<std::size_t>(prefix_grids)] = prefix_particles;
}

// ============================================================================
// ingest_hierarchy
//
// Purpose:
//   Ingests all local (MyProcessorNumber) grids at levels >= min_level from
//   LevelArray into contiguous level-major CSR SoA slabs, releases each grid's
//   old standalone slab, and binds non-owning slice views back to the grids.
//
// Residency & Data-Layout Invariant:
//   Host CSR arrays h_id_, h_type_, h_local_grid_idx_, and h_level_ stay
//   authoritative on host even when a level is ingested entirely on discrete
//   GPU via D2D copy, keeping special_id_to_slot_ complete without pulling
//   positions/velocities/masses back to host. Preserves prefix grids and
//   particles strictly below clamped_min. Checks 32-bit local slot overflow
//   (INT_MAX - 128). Grid geometry stores code units and inv_dx = 1 / dx.
//
// Algorithm Steps:
//   Step 1: Initialize store lazily and exit early on exact full-hierarchy match.
//   Step 2: Unbind any already-bound suffix grids to ensure idempotent re-ingest.
//   Step 3: Count suffix totals, grow host capacity, and seed ancestor lookup map.
//   Step 4: Clear or prune staged mutations and special-ID entries for the suffix.
//   Step 5: Ingest each level (D2D when all non-empty grids are device-only, else host).
//   Step 6: Commit CSR totals, rebuild special-ID table, and bind suffix grid views.
// ============================================================================
void RankParticleStore::ingest_hierarchy(LevelHierarchyEntry *LevelArray[], int min_level) {
  // Step 1: Lazily initialize rank dimensionality and attribute channels on first ingest.
  if (LevelArray == nullptr) {
    return;
  }
  int inferred_rank = rank_ndim_;
  if (!initialized_) {
    for (int l = 0; l < MAX_DEPTH_OF_HIERARCHY; ++l) {
      if (LevelArray[l] != nullptr && LevelArray[l]->GridData != nullptr) {
        inferred_rank = LevelArray[l]->GridData->GetGridRank();
        break;
      }
    }
    initialize(inferred_rank, NumberOfParticleAttributes);
  }

  const int clamped_min = std::max(0, std::min(min_level, MAX_DEPTH_OF_HIERARCHY - 1));
  // Fast exit when all owned local grids across the full hierarchy are already bound to this
  // store in matching order and particle counts (e.g. immediately after /RankParticles restart).
  if (clamped_min == 0 && initialized_ && append_buffer_.empty() && !has_tombstones_ &&
      NumberOfParticleAttributes == num_attrs_) {
    int check_idx = 0;
    bool exact_match = true;
    for (int lvl = 0; lvl < MAX_DEPTH_OF_HIERARCHY && exact_match; ++lvl) {
      for (LevelHierarchyEntry *le = LevelArray[lvl]; le != nullptr; le = le->NextGridThisLevel) {
        grid *g = le->GridData;
        if (g == nullptr || g->ReturnProcessorNumber() != MyProcessorNumber) {
          continue;
        }
        if (check_idx >= num_local_grids_ ||
            local_grids_[static_cast<std::size_t>(check_idx)] != g ||
            !g->IsStoreBackedParticleSlice() || g->GetParticleStoreLocalGridIdx() != check_idx ||
            std::max(0, g->ReturnNumberOfParticles()) !=
                (grid_offsets_[static_cast<std::size_t>(check_idx + 1)] -
                 grid_offsets_[static_cast<std::size_t>(check_idx)])) {
          exact_match = false;
          break;
        }
        ++check_idx;
      }
    }
    if (exact_match && check_idx == num_local_grids_) {
      for (int gi = 0; gi < num_local_grids_; ++gi) {
        grid *gp = local_grids_[static_cast<std::size_t>(gi)];
        if (gp != nullptr) {
          grid_geom_[static_cast<std::size_t>(gi)].global_grid_id = gp->GetGridID();
        }
      }
      return;
    }
  }

  // If any grids at >= clamped_min are already bound to this store, materialize them first
  // so re-ingesting at clamped_min is idempotent and never reads from aliased slices.
  bool any_already_bound = false;
  for (int lvl = clamped_min; lvl < MAX_DEPTH_OF_HIERARCHY && !any_already_bound; ++lvl) {
    for (LevelHierarchyEntry *le = LevelArray[lvl]; le != nullptr; le = le->NextGridThisLevel) {
      if (le->GridData != nullptr && le->GridData->ReturnProcessorNumber() == MyProcessorNumber &&
          le->GridData->IsStoreBackedParticleSlice()) {
        any_already_bound = true;
        break;
      }
    }
  }
  if (any_already_bound) {
    unbind_to_standalone_slabs(LevelArray, clamped_min);
  }

  const int prefix_particles = level_offsets_[clamped_min];
  const int prefix_grids = level_first_grid_[clamped_min];

  // Count total suffix local grids and particles to size capacity once without intermediate copies.
  int suffix_grids = 0;
  std::int64_t suffix_particles64 = 0;
  for (int lvl = clamped_min; lvl < MAX_DEPTH_OF_HIERARCHY; ++lvl) {
    for (LevelHierarchyEntry *le = LevelArray[lvl]; le != nullptr; le = le->NextGridThisLevel) {
      grid *g = le->GridData;
      if (g != nullptr && g->ReturnProcessorNumber() == MyProcessorNumber) {
        ++suffix_grids;
        suffix_particles64 += std::max(0, g->ReturnNumberOfParticles());
      }
    }
  }
  const std::int64_t total_particles64 =
      static_cast<std::int64_t>(prefix_particles) + suffix_particles64;
  if (total_particles64 > static_cast<std::int64_t>(std::numeric_limits<int>::max() - 128)) {
    ENZO_VFAIL("RankParticleStore: rank particle count ({}) exceeds 32-bit local index limit.\n",
               total_particles64);
  }
  const int total_particles = static_cast<int>(total_particles64);
  const int total_grids = prefix_grids + suffix_grids;

  ensure_host_capacity(std::max(total_particles, 1));

  // Build map from HierarchyEntry* -> local_grid_idx for O(1) ancestor_local_idx lookup.
  std::unordered_map<const grid *, int> grid_ptr_to_local_idx;
  grid_ptr_to_local_idx.reserve(static_cast<std::size_t>(std::max(total_grids, 16)));
  local_grids_.resize(static_cast<std::size_t>(prefix_grids));
  grid_geom_.resize(static_cast<std::size_t>(prefix_grids));
  grid_offsets_.resize(static_cast<std::size_t>(prefix_grids + 1));
  grid_offsets_[static_cast<std::size_t>(prefix_grids)] = prefix_particles;
  for (int g = 0; g < prefix_grids; ++g) {
    if (local_grids_[static_cast<std::size_t>(g)] != nullptr) {
      grid_ptr_to_local_idx.emplace(local_grids_[static_cast<std::size_t>(g)], g);
    }
  }

  local_grids_.reserve(static_cast<std::size_t>(total_grids));
  grid_geom_.reserve(static_cast<std::size_t>(total_grids));
  grid_offsets_.reserve(static_cast<std::size_t>(total_grids + 1));

  // Step 4: Drop staged appends/mutations belonging to the suffix being re-ingested.
  if (clamped_min == 0) {
    special_id_to_slot_.clear();
    {
      std::lock_guard<std::mutex> mut_lk(mutation_mtx_);
      append_buffer_.clear();
      has_device_appends_ = false;
      host_non_dm_slots_.clear();
      host_non_dm_slots_valid_ = false;
      for (int l = 0; l < MAX_DEPTH_OF_HIERARCHY; ++l) {
        host_grid_meta_dirty_[l] = false;
        host_grid_idx_unpermuted_[l] = false;
      }
      has_tombstones_ = false;
      lowest_mutated_level_ = MAX_DEPTH_OF_HIERARCHY;
    }
    pending_device_mirrors_.clear();
    pending_mirror_slot_idx_.clear();
  } else {
    std::lock_guard<std::mutex> mut_lk(mutation_mtx_);
    append_buffer_.erase(
        std::remove_if(append_buffer_.begin(), append_buffer_.end(),
                       [clamped_min](const StagedParticle &sp) { return sp.level >= clamped_min; }),
        append_buffer_.end());
    if (lowest_mutated_level_ >= clamped_min) {
      has_tombstones_ = false;
      lowest_mutated_level_ = MAX_DEPTH_OF_HIERARCHY;
      for (const StagedParticle &sp : append_buffer_) {
        lowest_mutated_level_ = std::min(lowest_mutated_level_, std::max(0, sp.level));
      }
    }
  }

  // Step 5: Pack each suffix level contiguously in CSR order into host or device slabs.
  int particle_cursor = prefix_particles;
  int grid_cursor = prefix_grids;

  for (int lvl = clamped_min; lvl < MAX_DEPTH_OF_HIERARCHY; ++lvl) {
    level_offsets_[lvl] = particle_cursor;
    level_first_grid_[lvl] = grid_cursor;

    // Determine whether all non-empty local grids on this level are discrete-device-only.
    bool any_nonempty = false;
    bool all_dev_only = enzo::target::gpu_active() && !enzo::target::unified_memory_compiled();
    for (LevelHierarchyEntry *le = LevelArray[lvl]; le != nullptr; le = le->NextGridThisLevel) {
      grid *g = le->GridData;
      if (g == nullptr || g->ReturnProcessorNumber() != MyProcessorNumber) {
        continue;
      }
      const int cnt = g->ReturnNumberOfParticles();
      if (cnt <= 0) {
        continue;
      }
      any_nonempty = true;
      const auto &ds = g->GetDeviceState();
      const bool g_dev_only = ds.is_device_valid(enzo::target::FieldGroupIndex::kParticles) &&
                              !ds.is_host_valid(enzo::target::FieldGroupIndex::kParticles) &&
                              g->GetDeviceParticlePosition(0) != nullptr;
      if (!g_dev_only) {
        all_dev_only = false;
      }
    }

    const bool ingest_on_device = any_nonempty && all_dev_only;
    if (ingest_on_device) {
      ensure_device_capacity();
    }

    // Append each owned grid's geometry metadata, parent-ancestor chain, and particle SoA.
    for (LevelHierarchyEntry *le = LevelArray[lvl]; le != nullptr; le = le->NextGridThisLevel) {
      grid *g = le->GridData;
      if (g == nullptr || g->ReturnProcessorNumber() != MyProcessorNumber) {
        continue;
      }
      const int local_idx = grid_cursor++;
      const int cnt = std::max(0, g->ReturnNumberOfParticles());
      const int begin = particle_cursor;

      local_grids_.push_back(g);
      grid_ptr_to_local_idx.emplace(g, local_idx);

      // Record code-unit box bounds, inv_dx = 1/dx, and active-region grid indices.
      GridParticleGeomPOD geom{};
      for (int d = 0; d < 3; ++d) {
        if (d < rank_ndim_) {
          geom.left_edge[d] = g->GetGridLeftEdge(d);
          geom.right_edge[d] = g->GetGridRightEdge(d);
          const Coord cw = g->GetCellWidthSafe(d);
          geom.inv_dx[d] = (cw > Coord(0)) ? static_cast<Real>(Coord(1) / cw) : Real(0);
          geom.dims[d] = g->GetGridDimension(d);
          geom.start_index[d] = g->GetGridStartIndex(d);
        } else {
          geom.left_edge[d] = Coord(0);
          geom.right_edge[d] = Coord(0);
          geom.inv_dx[d] = Real(0);
          geom.dims[d] = 1;
          geom.start_index[d] = 0;
        }
      }
      geom.global_grid_id = g->GetGridID();
      geom.level = lvl;
      geom.field_slab_offset = 0;
      for (int al = 0; al < MAX_DEPTH_OF_HIERARCHY; ++al) {
        geom.ancestor_local_idx[al] = -1;
      }
      geom.ancestor_local_idx[lvl] = local_idx;
      if (le->GridHierarchyEntry != nullptr) {
        HierarchyEntry *anc = le->GridHierarchyEntry->ParentGrid;
        for (int al = lvl - 1; al >= 0 && anc != nullptr; --al, anc = anc->ParentGrid) {
          auto it = grid_ptr_to_local_idx.find(anc->GridData);
          if (it != grid_ptr_to_local_idx.end()) {
            geom.ancestor_local_idx[al] = it->second;
          }
        }
      }
      grid_geom_.push_back(geom);

      // Copy particle channels via D2D when the whole level is discrete-device-only.
      if (cnt > 0) {
        const std::size_t nsz = static_cast<std::size_t>(cnt);
        if (ingest_on_device) {
          for (int d = 0; d < rank_ndim_; ++d) {
            enzo::device_pool::memcpy_d2d(d_pos_[d] + begin, g->GetDeviceParticlePosition(d),
                                          nsz * sizeof(Coord));
            enzo::device_pool::memcpy_d2d(d_vel_[d] + begin, g->GetDeviceParticleVelocity(d),
                                          nsz * sizeof(Real));
          }
          enzo::device_pool::memcpy_d2d(d_mass_ + begin, g->GetDeviceParticleMass(),
                                        nsz * sizeof(Real));
          enzo::device_pool::memcpy_d2d(d_id_ + begin, g->GetDeviceParticleNumber(),
                                        nsz * sizeof(PINT));
          enzo::device_pool::memcpy_d2d(d_type_ + begin, g->GetDeviceParticleType(),
                                        nsz * sizeof(int));
          for (int a = 0; a < num_attrs_; ++a) {
            const Real *d_src_attr = g->GetDeviceParticleAttribute(a);
            if (d_src_attr != nullptr) {
              enzo::device_pool::memcpy_d2d(d_attr_[a] + begin, d_src_attr, nsz * sizeof(Real));
            } else {
              enzo::device_pool::zero_device_slab(d_attr_[a] + begin, nsz * sizeof(Real));
            }
          }
        } else {
          // Host ingest path: pull grid host-valid and copy position/velocity/mass slabs.
          g->RequireOnHost(enzo::target::kParticles, enzo::target::AccessMode::kReadOnly);
          for (int d = 0; d < rank_ndim_; ++d) {
            if (g->GetParticlePositionHost(d) != nullptr) {
              std::memcpy(h_pos_[d] + begin, g->GetParticlePositionHost(d), nsz * sizeof(Coord));
            } else {
              std::memset(h_pos_[d] + begin, 0, nsz * sizeof(Coord));
            }
            if (g->GetParticleVelocityHost(d) != nullptr) {
              std::memcpy(h_vel_[d] + begin, g->GetParticleVelocityHost(d), nsz * sizeof(Real));
            } else {
              std::memset(h_vel_[d] + begin, 0, nsz * sizeof(Real));
            }
          }
          if (g->GetParticleMassHost() != nullptr) {
            std::memcpy(h_mass_ + begin, g->GetParticleMassHost(), nsz * sizeof(Real));
          } else {
            std::memset(h_mass_ + begin, 0, nsz * sizeof(Real));
          }
          // Copy identity, type, and attribute channels, defaulting missing pointers.
          if (g->GetParticleNumberHost() != nullptr) {
            std::memcpy(h_id_ + begin, g->GetParticleNumberHost(), nsz * sizeof(PINT));
          } else {
            for (int i = 0; i < cnt; ++i) {
              h_id_[begin + i] = INT_UNDEFINED;
            }
          }
          if (g->GetParticleTypeHost() != nullptr) {
            std::memcpy(h_type_ + begin, g->GetParticleTypeHost(), nsz * sizeof(int));
          } else {
            std::memset(h_type_ + begin, 0, nsz * sizeof(int));
          }
          for (int a = 0; a < num_attrs_; ++a) {
            if (g->GetParticleAttributeHost(a) != nullptr) {
              std::memcpy(h_attr_[a] + begin, g->GetParticleAttributeHost(a), nsz * sizeof(Real));
            } else {
              std::memset(h_attr_[a] + begin, 0, nsz * sizeof(Real));
            }
          }
        }
        for (int i = 0; i < cnt; ++i) {
          h_local_grid_idx_[begin + i] = local_idx;
          h_level_[begin + i] = static_cast<std::int8_t>(lvl);
        }
      }

      // Free the grid's old standalone particle slab before binding non-owning store slice views.
      g->ReleaseParticleSlab();
      g->SetStoreGridLevel(lvl);
      particle_cursor += cnt;
      grid_offsets_.push_back(particle_cursor);
    }

    // Update level residency and upload CSR routing metadata for device-ingested levels.
    const int lvl_count = particle_cursor - level_offsets_[lvl];
    accel_residency_[lvl] = enzo::target::Residency::kUnallocated;
    host_grid_meta_dirty_[lvl] = false;
    host_grid_idx_unpermuted_[lvl] = false;
    if (lvl_count <= 0) {
      level_residency_[lvl] = enzo::target::Residency::kUnallocated;
    } else if (enzo::target::unified_memory_compiled()) {
      level_residency_[lvl] = enzo::target::Residency::kBothValid;
    } else if (ingest_on_device) {
      const int lvl_begin = level_offsets_[lvl];
      const std::size_t nsz = static_cast<std::size_t>(lvl_count);
      const auto grp = enzo::target::FieldGroupIndex::kParticles;
      // Coalesce per-level host id/type metadata sync into two bulk D2H transfers instead of
      // two per-grid synchronous D2H calls across thousands of AMR grids.
      enzo::device_pool::memcpy_d2h(h_id_ + lvl_begin, d_id_ + lvl_begin, nsz * sizeof(PINT), lvl,
                                    grp);
      enzo::device_pool::memcpy_d2h(h_type_ + lvl_begin, d_type_ + lvl_begin, nsz * sizeof(int),
                                    lvl, grp);
      enzo::device_pool::memcpy_h2d(d_local_grid_idx_ + lvl_begin, h_local_grid_idx_ + lvl_begin,
                                    nsz * sizeof(int), lvl, grp);
      enzo::device_pool::memcpy_h2d(d_level_ + lvl_begin, h_level_ + lvl_begin,
                                    nsz * sizeof(std::int8_t), lvl, grp);
      level_residency_[lvl] = enzo::target::Residency::kDeviceValid;
    } else {
      level_residency_[lvl] = enzo::target::Residency::kHostValid;
    }
    ++level_kinematics_epoch_[lvl];
    ++level_layout_epoch_[lvl];
  }

  // Step 6: Commit CSR totals, rebuild special-ID index, and bind suffix grid views.
  level_offsets_[MAX_DEPTH_OF_HIERARCHY] = particle_cursor;
  level_first_grid_[MAX_DEPTH_OF_HIERARCHY] = grid_cursor;
  num_particles_ = particle_cursor;
  num_local_grids_ = grid_cursor;
  ++grid_layout_epoch_;
  ++grid_topology_epoch_;

  rebuild_special_table_from_range(prefix_particles, num_particles_);
  for (int g = prefix_grids; g < num_local_grids_; ++g) {
    bind_single_grid_view(g);
  }
}

// Scans LevelArray from min_level upward for local grids holding standalone particle
// slabs created outside the store (e.g. problem init, FOF_Finalize, or unit tests) and
// re-ingests from that suffix; also clears stale particle counts on remote proxy grids.
void RankParticleStore::sync_standalone_grids_if_any(LevelHierarchyEntry *LevelArray[],
                                                     const TopGridData *meta_data, int min_level) {
  if (LevelArray == nullptr) {
    return;
  }
  const int ndim =
      (meta_data != nullptr && meta_data->TopGridRank > 0) ? meta_data->TopGridRank : MAX_DIMENSION;
  if (!initialized_) {
    initialize(ndim, NumberOfParticleAttributes);
    ingest_hierarchy(LevelArray, 0);
    return;
  }
  sync_num_attrs_host();
  const int clamped_min =
      (min_level < 0) ? 0 : ((min_level >= MAX_DEPTH_OF_HIERARCHY) ? 0 : min_level);
  const int scan_min = (num_local_grids_ == 0) ? 0 : clamped_min;
  bool need_reingest = false;
  for (int lvl = scan_min; lvl < MAX_DEPTH_OF_HIERARCHY && !need_reingest; ++lvl) {
    for (LevelHierarchyEntry *le = LevelArray[lvl]; le != nullptr; le = le->NextGridThisLevel) {
      grid *g = le->GridData;
      if (g == nullptr) {
        continue;
      }
      const bool is_local = (g->ReturnProcessorNumber() == MyProcessorNumber);
      const bool is_bound = g->IsStoreBackedParticleSlice();
      const bool has_standalone_slab =
          (g->GetParticleMassHost() != nullptr || g->GetDeviceParticlePosition(0) != nullptr);
      if (is_local && !is_bound && g->ReturnNumberOfParticles() > 0 && has_standalone_slab) {
        // Standalone local particle slab created outside RankParticleStore (e.g. problem init,
        // FOF_Finalize, or unit test).
        need_reingest = true;
        break;
      }
      if (!is_local && !is_bound && g->ReturnNumberOfParticles() > 0 && !has_standalone_slab) {
        // Clear stale synced remote count before rebinning.
        g->SetNumberOfParticles(0);
      }
    }
  }
  if (need_reingest) {
    ingest_hierarchy(LevelArray, scan_min);
  }
}

// Refreshes cached global_grid_id values in grid_geom_ from each bound local grid
// pointer after hierarchy numbering changes (e.g. rebuild or checkpoint load).
void RankParticleStore::refresh_grid_global_ids() noexcept {
  for (int g = 0; g < num_local_grids_; ++g) {
    grid *gp = local_grids_[static_cast<std::size_t>(g)];
    if (gp != nullptr && static_cast<std::size_t>(g) < grid_geom_.size()) {
      grid_geom_[static_cast<std::size_t>(g)].global_grid_id = gp->GetGridID();
    }
  }
}

// ============================================================================
// Monotonic 64-Bit NextParticleID & Per-Grid Deletion Deltas
// ============================================================================

// Computes a globally consistent monotonic NextParticleID via MPI_Allreduce(MPI_MAX)
// over all live standard particles (using host-authoritative h_id_/h_type_ when active)
// and active particles, then floors by existing counters and meta_data->NumberOfParticles.
void RankParticleStore::ensure_next_particle_id_initialized(LevelHierarchyEntry *LevelArray[],
                                                            const TopGridData *meta_data) {
  PINT local_max_id = -1;
  if (initialized_ && num_particles_ > 0 && h_id_ != nullptr && h_type_ != nullptr) {
    // h_id_ and h_type_ are always maintained authoritative on host; no full-level D2H needed.
    for (int i = 0; i < num_particles_; ++i) {
      if (h_type_[i] != kDeletedParticleType && h_id_[i] != INT_UNDEFINED &&
          h_id_[i] > local_max_id) {
        local_max_id = h_id_[i];
      }
    }
  } else if (LevelArray != nullptr) {
    for (int l = 0; l < MAX_DEPTH_OF_HIERARCHY; ++l) {
      for (LevelHierarchyEntry *le = LevelArray[l]; le != nullptr; le = le->NextGridThisLevel) {
        grid *g = le->GridData;
        if (g == nullptr || g->ReturnProcessorNumber() != MyProcessorNumber ||
            g->ReturnNumberOfParticles() <= 0) {
          continue;
        }
        g->RequireOnHost(enzo::target::kParticles, enzo::target::AccessMode::kReadOnly);
        const PINT *ids = g->GetParticleNumberHost();
        const int np = g->ReturnNumberOfParticles();
        if (ids != nullptr) {
          for (int i = 0; i < np; ++i) {
            if (ids[i] != INT_UNDEFINED && ids[i] > local_max_id) {
              local_max_id = ids[i];
            }
          }
        }
      }
    }
  }

  // Include active particles if enabled.
  if (LevelArray != nullptr && EnabledActiveParticlesCount > 0) {
    for (int l = 0; l < MAX_DEPTH_OF_HIERARCHY; ++l) {
      for (LevelHierarchyEntry *le = LevelArray[l]; le != nullptr; le = le->NextGridThisLevel) {
        grid *g = le->GridData;
        if (g == nullptr || g->ReturnProcessorNumber() != MyProcessorNumber) {
          continue;
        }
        const int nap = g->ReturnNumberOfActiveParticles();
        ActiveParticleList<ActiveParticleType> &ap_list = g->ReturnActiveParticles();
        for (int i = 0; i < nap; ++i) {
          if (ap_list[i] != nullptr && ap_list[i]->ReturnID() != INT_UNDEFINED &&
              ap_list[i]->ReturnID() > local_max_id) {
            local_max_id = ap_list[i]->ReturnID();
          }
        }
      }
    }
  }

  PINT global_max_id = local_max_id;
#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    MPI_Allreduce(&local_max_id, &global_max_id, 1, enzo::mpi_type<PINT>(), MPI_MAX,
                  MPI_COMM_WORLD);
  }
#endif

  const PINT cur_next = (NextParticleID == INT_UNDEFINED) ? PINT(0) : NextParticleID;
  const PINT cur_ap = (NextActiveParticleID == INT_UNDEFINED) ? PINT(0) : NextActiveParticleID;
  const PINT live_sum =
      std::max<PINT>(0, NumberOfStarParticles) + std::max<PINT>(0, NumberOfOtherParticles);
  const PINT meta_np = (meta_data != nullptr && meta_data->NumberOfParticles > 0)
                           ? meta_data->NumberOfParticles
                           : PINT(0);
  const PINT max_plus_one = (global_max_id >= 0) ? (global_max_id + 1) : PINT(0);

  NextParticleID = std::max({cur_next, live_sum, cur_ap, meta_np, max_plus_one});
}

// Accumulates per-grid deleted star or non-star particle counts so global particle
// counters remain consistent until consume_grid_deletion_deltas drains them.
void RankParticleStore::record_grid_deletion_delta(const grid *g, int ptype, int count) {
  if (g == nullptr || count <= 0) {
    return;
  }
  GridDeletionDelta &delta = grid_deletion_deltas_[g];
  if (is_star_counter_particle_type(ptype)) {
    delta.del_star += count;
  } else {
    delta.del_other += count;
  }
}

// Retrieves and erases accumulated star and non-star deletion deltas for grid g.
// Outputs zero for both counters when g is null or has no pending deletions.
void RankParticleStore::consume_grid_deletion_deltas(const grid *g, int &del_star_out,
                                                     int &del_other_out) noexcept {
  del_star_out = 0;
  del_other_out = 0;
  if (g == nullptr || grid_deletion_deltas_.empty()) {
    return;
  }
  auto it = grid_deletion_deltas_.find(g);
  if (it != grid_deletion_deltas_.end()) {
    del_star_out = it->second.del_star;
    del_other_out = it->second.del_other;
    grid_deletion_deltas_.erase(it);
  }
}

void RankParticleStore::clear_all_deletion_deltas() noexcept {
  grid_deletion_deltas_.clear();
}

// ============================================================================
// Residency & Views
// ============================================================================

enzo::target::Residency RankParticleStore::level_residency(int level) const noexcept {
  std::lock_guard<std::mutex> lock(residency_mtx_);
  if (level < 0 || level >= MAX_DEPTH_OF_HIERARCHY) {
    return enzo::target::Residency::kUnallocated;
  }
  return level_residency_[level];
}

// Marks a non-empty level's particle SoA host-dirty (kBothValid on unified memory,
// kHostValid on discrete GPUs) and bumps level_kinematics_epoch_. Acquires residency_mtx_.
void RankParticleStore::mark_level_host_dirty(int level) noexcept {
  std::lock_guard<std::mutex> lock(residency_mtx_);
  if (level < 0 || level >= MAX_DEPTH_OF_HIERARCHY) {
    return;
  }
  if (level_offsets_[level + 1] <= level_offsets_[level]) {
    return;
  }
  level_residency_[level] = enzo::target::unified_memory_compiled()
                                ? enzo::target::Residency::kBothValid
                                : enzo::target::Residency::kHostValid;
  ++level_kinematics_epoch_[level];
  star_gather_prefetch().clear();
}

// Marks a non-empty level's particle SoA device-dirty (kBothValid on unified memory,
// kDeviceValid on discrete GPUs) and bumps level_kinematics_epoch_. Acquires residency_mtx_.
void RankParticleStore::mark_level_device_dirty(int level) noexcept {
  std::lock_guard<std::mutex> lock(residency_mtx_);
  if (level < 0 || level >= MAX_DEPTH_OF_HIERARCHY) {
    return;
  }
  if (level_offsets_[level + 1] <= level_offsets_[level]) {
    return;
  }
  level_residency_[level] = enzo::target::unified_memory_compiled()
                                ? enzo::target::Residency::kBothValid
                                : enzo::target::Residency::kDeviceValid;
  ++level_kinematics_epoch_[level];
}

void RankParticleStore::require_level_on_device(int level, enzo::target::AccessMode mode) {
  std::lock_guard<std::mutex> lock(residency_mtx_);
  require_level_on_device_locked(level, mode);
}

// Ensures level's particle SoA is valid on device for access mode, flushing pending
// special-particle mirror patches first. Batches discrete H2D transfers via
// ScopedBatchH2D and bumps level_kinematics_epoch_ on mutating transitions.
// Caller must hold residency_mtx_.
void RankParticleStore::require_level_on_device_locked(int level, enzo::target::AccessMode mode) {
  if (!initialized_ || level < 0 || level >= MAX_DEPTH_OF_HIERARCHY) {
    return;
  }
  if (!pending_device_mirrors_.empty()) {
    flush_pending_device_mirrors_locked();
  }
  sync_host_grid_meta_level_locked(level);
  const int begin = level_offsets_[level];
  const int end = level_offsets_[level + 1];
  const int count = end - begin;
  if (count <= 0) {
    return;
  }

  if (!enzo::target::gpu_active()) {
    if (level_residency_[level] == enzo::target::Residency::kUnallocated) {
      level_residency_[level] = enzo::target::Residency::kHostValid;
    }
    return;
  }

  ensure_device_capacity_locked();
  if (enzo::target::unified_memory_compiled()) {
    level_residency_[level] = enzo::target::Residency::kBothValid;
    return;
  }

  // Skip H2D transfer on overwrite; otherwise batch core SoA and routing slabs H2D.
  if (mode == enzo::target::AccessMode::kWriteOverwrite) {
    level_residency_[level] = enzo::target::Residency::kDeviceValid;
    ++level_kinematics_epoch_[level];
    return;
  }

  if (!is_device_valid_state(level_residency_[level])) {
    const std::size_t nsz = static_cast<std::size_t>(count);
    const auto grp = enzo::target::FieldGroupIndex::kParticles;
    enzo::device_pool::ScopedBatchH2D batch_h2d;
    for (int d = 0; d < rank_ndim_; ++d) {
      enzo::device_pool::memcpy_h2d(d_pos_[d] + begin, h_pos_[d] + begin, nsz * sizeof(Coord),
                                    level, grp);
      enzo::device_pool::memcpy_h2d(d_vel_[d] + begin, h_vel_[d] + begin, nsz * sizeof(Real), level,
                                    grp);
    }
    // Transfer mass, identity, attributes, and CSR routing tags inside the same batch.
    enzo::device_pool::memcpy_h2d(d_mass_ + begin, h_mass_ + begin, nsz * sizeof(Real), level, grp);
    enzo::device_pool::memcpy_h2d(d_id_ + begin, h_id_ + begin, nsz * sizeof(PINT), level, grp);
    enzo::device_pool::memcpy_h2d(d_type_ + begin, h_type_ + begin, nsz * sizeof(int), level, grp);
    for (int a = 0; a < num_attrs_; ++a) {
      enzo::device_pool::memcpy_h2d(d_attr_[a] + begin, h_attr_[a] + begin, nsz * sizeof(Real),
                                    level, grp);
    }
    enzo::device_pool::memcpy_h2d(d_local_grid_idx_ + begin, h_local_grid_idx_ + begin,
                                  nsz * sizeof(int), level, grp);
    enzo::device_pool::memcpy_h2d(d_level_ + begin, h_level_ + begin, nsz * sizeof(std::int8_t),
                                  level, grp);
    batch_h2d.flush();
    level_residency_[level] = (mode == enzo::target::AccessMode::kReadOnly)
                                  ? enzo::target::Residency::kBothValid
                                  : enzo::target::Residency::kDeviceValid;
    if (mode != enzo::target::AccessMode::kReadOnly) {
      ++level_kinematics_epoch_[level];
    }
  } else if (mode == enzo::target::AccessMode::kReadWrite) {
    level_residency_[level] = enzo::target::Residency::kDeviceValid;
    ++level_kinematics_epoch_[level];
  }
}

void RankParticleStore::require_level_on_host(int level, enzo::target::AccessMode mode) {
  std::lock_guard<std::mutex> lock(residency_mtx_);
  require_level_on_host_locked(level, mode);
}

// Ensures level's particle SoA is valid on host for access mode, flushing pending
// special-particle mirror patches first. Copies only particle payload channels D2H
// (h_local_grid_idx_ and h_level_ stay host-authoritative). Caller holds residency_mtx_.
void RankParticleStore::require_level_on_host_locked(int level, enzo::target::AccessMode mode) {
  if (!initialized_ || level < 0 || level >= MAX_DEPTH_OF_HIERARCHY) {
    return;
  }
  if (!pending_device_mirrors_.empty()) {
    flush_pending_device_mirrors_locked();
  }
  sync_host_grid_meta_level_locked(level);
  const int begin = level_offsets_[level];
  const int end = level_offsets_[level + 1];
  const int count = end - begin;
  if (count <= 0) {
    return;
  }
  if (mode != enzo::target::AccessMode::kReadOnly ||
      (!is_host_valid_state(level_residency_[level]) &&
       is_device_valid_state(level_residency_[level]))) {
    host_non_dm_slots_.clear();
    host_non_dm_slots_valid_ = false;
  }

  if (!enzo::target::gpu_active() || enzo::target::unified_memory_compiled()) {
    if (!enzo::target::unified_memory_compiled() && mode != enzo::target::AccessMode::kReadOnly) {
      level_residency_[level] = enzo::target::Residency::kHostValid;
    }
    return;
  }

  // Skip D2H on overwrite; pull payload channels when discrete device is authoritative.
  if (mode == enzo::target::AccessMode::kWriteOverwrite) {
    level_residency_[level] = enzo::target::Residency::kHostValid;
    ++level_kinematics_epoch_[level];
    star_gather_prefetch().clear();
    return;
  }

  if (!is_host_valid_state(level_residency_[level]) &&
      is_device_valid_state(level_residency_[level])) {
    const std::size_t nsz = static_cast<std::size_t>(count);
    const auto grp = enzo::target::FieldGroupIndex::kParticles;
    for (int d = 0; d < rank_ndim_; ++d) {
      enzo::device_pool::memcpy_d2h(h_pos_[d] + begin, d_pos_[d] + begin, nsz * sizeof(Coord),
                                    level, grp);
      enzo::device_pool::memcpy_d2h(h_vel_[d] + begin, d_vel_[d] + begin, nsz * sizeof(Real), level,
                                    grp);
    }
    enzo::device_pool::memcpy_d2h(h_mass_ + begin, d_mass_ + begin, nsz * sizeof(Real), level, grp);
    enzo::device_pool::memcpy_d2h(h_id_ + begin, d_id_ + begin, nsz * sizeof(PINT), level, grp);
    enzo::device_pool::memcpy_d2h(h_type_ + begin, d_type_ + begin, nsz * sizeof(int), level, grp);
    for (int a = 0; a < num_attrs_; ++a) {
      enzo::device_pool::memcpy_d2h(h_attr_[a] + begin, d_attr_[a] + begin, nsz * sizeof(Real),
                                    level, grp);
    }
    level_residency_[level] = (mode == enzo::target::AccessMode::kReadOnly)
                                  ? enzo::target::Residency::kBothValid
                                  : enzo::target::Residency::kHostValid;
    if (mode != enzo::target::AccessMode::kReadOnly) {
      ++level_kinematics_epoch_[level];
    }
  } else if (mode == enzo::target::AccessMode::kReadWrite) {
    level_residency_[level] = enzo::target::Residency::kHostValid;
    ++level_kinematics_epoch_[level];
  }
}

void RankParticleStore::require_on_device(int min_level, enzo::target::AccessMode mode) {
  std::lock_guard<std::mutex> lock(residency_mtx_);
  const int lo = std::max(0, min_level);
  for (int l = lo; l < MAX_DEPTH_OF_HIERARCHY; ++l) {
    require_level_on_device_locked(l, mode);
  }
}

void RankParticleStore::require_on_host(int min_level, enzo::target::AccessMode mode) {
  std::lock_guard<std::mutex> lock(residency_mtx_);
  const int lo = std::max(0, min_level);
  for (int l = lo; l < MAX_DEPTH_OF_HIERARCHY; ++l) {
    require_level_on_host_locked(l, mode);
  }
}

// Returns a non-owning RankParticleSoAView populated with host slab pointers and current
// CSR offset metadata (level_offsets_, grid_offsets_). Caller must ensure host validity
// via require_level_on_host before dereferencing payload channels.
RankParticleSoAView RankParticleStore::host_view() noexcept {
  RankParticleSoAView v{};
  for (int d = 0; d < 3; ++d) {
    v.pos[d] = h_pos_[d];
    v.vel[d] = h_vel_[d];
  }
  for (int c = 0; c < 4; ++c) {
    v.acc[c] = h_acc_[c];
  }
  v.mass = h_mass_;
  v.id = h_id_;
  v.type = h_type_;
  for (int a = 0; a < MAX_NUMBER_OF_PARTICLE_ATTRIBUTES; ++a) {
    v.attr[a] = h_attr_[a];
  }
  v.local_grid_idx = h_local_grid_idx_;
  v.level = h_level_;
  v.level_offsets = level_offsets_;
  v.grid_offsets = grid_offsets_.empty() ? nullptr : grid_offsets_.data();
  v.num_particles = num_particles_;
  v.num_local_grids = num_local_grids_;
  v.rank_ndim = rank_ndim_;
  v.num_attrs = num_attrs_;
  return v;
}

// Returns a non-owning RankParticleSoAView populated with discrete-device slab pointers
// (falling back to host_view() when GPU offload is inactive or unified memory is used).
// CSR offset pointers remain host-accessible metadata for launch configuration.
RankParticleSoAView RankParticleStore::device_view() noexcept {
  if (!enzo::target::gpu_active() || enzo::target::unified_memory_compiled()) {
    return host_view();
  }
  RankParticleSoAView v{};
  for (int d = 0; d < 3; ++d) {
    v.pos[d] = d_pos_[d];
    v.vel[d] = d_vel_[d];
  }
  for (int c = 0; c < 4; ++c) {
    v.acc[c] = d_acc_[c];
  }
  v.mass = d_mass_;
  v.id = d_id_;
  v.type = d_type_;
  for (int a = 0; a < MAX_NUMBER_OF_PARTICLE_ATTRIBUTES; ++a) {
    v.attr[a] = d_attr_[a];
  }
  v.local_grid_idx = d_local_grid_idx_;
  v.level = d_level_;
  v.level_offsets = level_offsets_;
  v.grid_offsets = grid_offsets_.empty() ? nullptr : grid_offsets_.data();
  v.num_particles = num_particles_;
  v.num_local_grids = num_local_grids_;
  v.rank_ndim = rank_ndim_;
  v.num_attrs = num_attrs_;
  return v;
}

// ============================================================================
// Mid-Step Mutations & Tombstone Deletion
// ============================================================================

// Stages a single host-created particle (code units) for local_grid_idx inside
// append_buffer_, updating lowest_mutated_level_ and flagging the grid for ID
// indexing if id == INT_UNDEFINED. Thread-safe under mutation_mtx_; returns staged index.
int RankParticleStore::append_host_particle(int /*level*/, int local_grid_idx, const Coord pos[3],
                                            const Real vel[3], Real mass, PINT id, int type,
                                            const Real *attrs) {
  std::lock_guard<std::mutex> lock(mutation_mtx_);
  if (local_grid_idx < 0 || local_grid_idx >= num_local_grids_) {
    ENZO_VFAIL("RankParticleStore::append_host_particle: invalid local_grid_idx {} (max {}).\n",
               local_grid_idx, num_local_grids_);
  }
  sync_num_attrs_host();
  const int grid_lvl = grid_geom_[static_cast<std::size_t>(local_grid_idx)].level;
  StagedParticle sp{};
  for (int d = 0; d < 3; ++d) {
    sp.pos[d] = (pos != nullptr && d < rank_ndim_) ? pos[d] : Coord(0);
    sp.vel[d] = (vel != nullptr && d < rank_ndim_) ? vel[d] : Real(0);
  }
  for (int a = 0; a < MAX_NUMBER_OF_PARTICLE_ATTRIBUTES; ++a) {
    sp.attr[a] = (attrs != nullptr && a < num_attrs_) ? attrs[a] : Real(0);
  }
  sp.mass = mass;
  sp.id = id;
  sp.type = type;
  sp.level = grid_lvl;
  sp.local_grid_idx = local_grid_idx;
  const int staged_idx = static_cast<int>(append_buffer_.size());
  append_buffer_.push_back(sp);
  lowest_mutated_level_ = std::min(lowest_mutated_level_, std::max(0, grid_lvl));

  grid *g = local_grids_[static_cast<std::size_t>(local_grid_idx)];
  if (g != nullptr && id == INT_UNDEFINED) {
    g->MarkHasNewParticlesForIndex();
  }
  return staged_idx;
}

// Allocates or grows the device (or host fallback) append record buffer and atomic
// counter so GPU/host kernels can append at least min_extra_slots particles mid-step.
// Preserves any already-staged device records across reallocations or domain switches.
// Must run outside OpenMP parallel regions; locks mutation_mtx_ then residency_mtx_.
void RankParticleStore::prepare_device_append_buffer(int level, int min_extra_slots,
                                                     DeviceAppendRecordPOD *&d_records_out,
                                                     std::int32_t *&d_count_out,
                                                     int &capacity_out) {
  if (enzo_omp::in_parallel()) {
    ENZO_FAIL(
        "RankParticleStore::prepare_device_append_buffer cannot be called concurrently inside an "
        "OpenMP parallel region.\n");
  }
  std::lock_guard<std::mutex> mut_lock(mutation_mtx_);
  std::lock_guard<std::mutex> res_lock(residency_mtx_);
  sync_num_attrs_host();
  const bool want_dev_slab = enzo::target::gpu_active() && !enzo::target::unified_memory_compiled();
  const auto grp = enzo::target::FieldGroupIndex::kParticles;
  const int clamped_lvl = std::max(0, std::min(level, MAX_DEPTH_OF_HIERARCHY - 1));

  std::int32_t cur_count = 0;
  if (has_device_appends_ && d_append_count_ != nullptr) {
    if (d_append_is_device_slab_) {
      enzo::device_pool::memcpy_d2h(&cur_count, d_append_count_, sizeof(std::int32_t), clamped_lvl,
                                    grp);
    } else {
      cur_count = *d_append_count_;
    }
    if (cur_count < 0) {
      cur_count = 0;
    }
  }

  // Grow or migrate the record/count slabs whenever capacity or allocation domain changes.
  const int needed = std::max(cur_count + std::max(min_extra_slots, 1), 256);
  const std::size_t cnt_bytes = enzo::target::align_up_bytes(sizeof(std::int32_t));

  if (d_append_records_ == nullptr || d_append_count_ == nullptr || d_append_capacity_ < needed ||
      d_append_is_device_slab_ != want_dev_slab) {
    const int new_cap = compute_next_capacity(
        (d_append_is_device_slab_ == want_dev_slab) ? d_append_capacity_ : 0, needed);
    const std::size_t new_rec_bytes = enzo::target::align_up_bytes(
        static_cast<std::size_t>(new_cap) * sizeof(DeviceAppendRecordPOD));

    DeviceAppendRecordPOD *new_recs = want_dev_slab
                                          ? static_cast<DeviceAppendRecordPOD *>(
                                                enzo::device_pool::alloc_device_slab(new_rec_bytes))
                                          : static_cast<DeviceAppendRecordPOD *>(
                                                enzo::device_pool::alloc_host_slab(new_rec_bytes));
    std::int32_t *new_cnt = d_append_count_;
    if (new_cnt == nullptr || d_append_is_device_slab_ != want_dev_slab) {
      new_cnt = want_dev_slab
                    ? static_cast<std::int32_t *>(enzo::device_pool::alloc_device_slab(cnt_bytes))
                    : static_cast<std::int32_t *>(enzo::device_pool::alloc_host_slab(cnt_bytes));
    }

    // Preserve previously appended records across reallocation or host/device migration.
    if (cur_count > 0 && d_append_records_ != nullptr) {
      const std::size_t copy_bytes =
          static_cast<std::size_t>(cur_count) * sizeof(DeviceAppendRecordPOD);
      if (d_append_is_device_slab_ && want_dev_slab) {
        enzo::device_pool::memcpy_d2d(new_recs, d_append_records_, copy_bytes);
      } else if (d_append_is_device_slab_ && !want_dev_slab) {
        enzo::device_pool::memcpy_d2h(new_recs, d_append_records_, copy_bytes, clamped_lvl, grp);
      } else if (!d_append_is_device_slab_ && want_dev_slab) {
        enzo::device_pool::memcpy_h2d(new_recs, d_append_records_, copy_bytes, clamped_lvl, grp);
      } else {
        std::memcpy(new_recs, d_append_records_, copy_bytes);
      }
    }

    // Release old append record and counter slabs from their original allocation domain.
    if (d_append_records_ != nullptr) {
      if (d_append_is_device_slab_) {
        enzo::device_pool::free_device_slab(d_append_records_, d_append_records_bytes_);
      } else {
        enzo::device_pool::free_host_slab(d_append_records_, d_append_records_bytes_);
      }
    }
    if (d_append_count_ != nullptr && d_append_count_ != new_cnt) {
      if (d_append_is_device_slab_) {
        enzo::device_pool::free_device_slab(d_append_count_, cnt_bytes);
      } else {
        enzo::device_pool::free_host_slab(d_append_count_, cnt_bytes);
      }
    }

    d_append_records_ = new_recs;
    d_append_count_ = new_cnt;
    d_append_records_bytes_ = new_rec_bytes;
    d_append_capacity_ = new_cap;
    d_append_is_device_slab_ = want_dev_slab;

    if (want_dev_slab) {
      enzo::device_pool::memcpy_h2d(d_append_count_, &cur_count, sizeof(std::int32_t), clamped_lvl,
                                    grp);
    } else {
      *d_append_count_ = cur_count;
    }
  } else if (!has_device_appends_) {
    const std::int32_t zero_cnt = 0;
    if (d_append_is_device_slab_) {
      enzo::device_pool::memcpy_h2d(d_append_count_, &zero_cnt, sizeof(std::int32_t), clamped_lvl,
                                    grp);
    } else {
      *d_append_count_ = 0;
    }
  }

  // Arm the staged-append flag and return raw slab pointers for kernel launch.
  has_device_appends_ = true;
  lowest_mutated_level_ = std::min(lowest_mutated_level_, clamped_lvl);
  d_records_out = d_append_records_;
  d_count_out = d_append_count_;
  capacity_out = d_append_capacity_;
}

// Copies newly assigned 64-bit particle IDs in [slice_begin, slice_begin + count) from
// host-authoritative h_id_ to d_id_ when level is valid on a discrete GPU.
// Acquires residency_mtx_.
void RankParticleStore::sync_assigned_ids_to_device(int level, int slice_begin, int count) {
  std::lock_guard<std::mutex> lock(residency_mtx_);
  if (!initialized_ || level < 0 || level >= MAX_DEPTH_OF_HIERARCHY || count <= 0 ||
      slice_begin < 0 || slice_begin + count > num_particles_) {
    return;
  }
  if (enzo::target::gpu_active() && !enzo::target::unified_memory_compiled() &&
      is_device_valid_state(level_residency_[level]) && d_id_ != nullptr && h_id_ != nullptr) {
    enzo::device_pool::memcpy_h2d(d_id_ + slice_begin, h_id_ + slice_begin,
                                  static_cast<std::size_t>(count) * sizeof(PINT), level,
                                  enzo::target::FieldGroupIndex::kParticles);
  }
}

void RankParticleStore::record_deleted_particle(const DeletedParticleRecordPOD &ledger_entry) {
  std::lock_guard<std::mutex> lock(mutation_mtx_);
  deleted_ledger_.push_back(ledger_entry);
}

// Tombstones global_slot on host (kDeletedParticleType, FLOAT_UNDEFINED mass), erases
// any special-ID table entry, optionally records a grid deletion delta for indexed
// particles, and appends ledger_entry if provided. Caller must hold mutation_mtx_ and
// ensure global_slot's level is host-valid.
void RankParticleStore::mark_deleted_slot_locked(int global_slot,
                                                 const DeletedParticleRecordPOD *ledger_entry,
                                                 bool track_count_delta) {
  if (global_slot < 0 || global_slot >= num_particles_) {
    return;
  }
  const int old_type = h_type_[global_slot];
  if (old_type == kDeletedParticleType) {
    return;
  }
  const int lvl = static_cast<int>(h_level_[global_slot]);
  const PINT old_id = h_id_[global_slot];
  if (old_id >= 0 && old_id != INT_UNDEFINED) {
    special_id_to_slot_.erase(old_id);
  }
  const int gidx = h_local_grid_idx_[global_slot];
  if (track_count_delta && gidx >= 0 && gidx < num_local_grids_) {
    grid *g = local_grids_[static_cast<std::size_t>(gidx)];
    // Only record deletion delta for already-indexed particles; unindexed staged births
    // have not yet contributed to global NumberOfStarParticles / NumberOfOtherParticles.
    if (old_id >= 0 && old_id != INT_UNDEFINED) {
      record_grid_deletion_delta(g, old_type, 1);
    }
  }
  h_type_[global_slot] = kDeletedParticleType;
  h_mass_[global_slot] = FLOAT_UNDEFINED;
  host_non_dm_slots_.clear();
  host_non_dm_slots_valid_ = false;
  has_tombstones_ = true;
  lowest_mutated_level_ = std::min(lowest_mutated_level_, std::max(0, lvl));

  if (ledger_entry != nullptr) {
    deleted_ledger_.push_back(*ledger_entry);
  }
}

// Ensures global_slot's level is host-valid, acquires mutation_mtx_, and delegates
// tombstone marking, optional deletion-delta tracking, and ledger logging to
// mark_deleted_slot_locked().
void RankParticleStore::mark_deleted_slot(int global_slot,
                                          const DeletedParticleRecordPOD *ledger_entry,
                                          bool track_count_delta) {
  if (global_slot < 0 || global_slot >= num_particles_) {
    return;
  }
  const int lvl = static_cast<int>(h_level_[global_slot]);
  require_level_on_host(lvl, enzo::target::AccessMode::kReadWrite);

  std::lock_guard<std::mutex> lock(mutation_mtx_);
  mark_deleted_slot_locked(global_slot, ledger_entry, track_count_delta);
}

// Looks up identifier in special_id_to_slot_ (falling back to a read-only host scan
// over all non-empty levels if absent) and tombstones the matching slot with
// ledger_entry. Returns true if found and deleted, false otherwise.
bool RankParticleStore::delete_special_particle_by_id(PINT identifier,
                                                      const DeletedParticleRecordPOD &ledger_entry,
                                                      bool track_count_delta) {
  int slot = find_special_slot(identifier);
  if (slot < 0 && h_id_ != nullptr) {
    // Fallback linear scan in case a DM/tracer or newly converted particle was targeted.
    for (int l = 0; l < MAX_DEPTH_OF_HIERARCHY; ++l) {
      if (level_offsets_[l + 1] > level_offsets_[l]) {
        require_level_on_host(l, enzo::target::AccessMode::kReadOnly);
      }
    }
    for (int i = 0; i < num_particles_; ++i) {
      if (h_type_[i] != kDeletedParticleType && h_id_[i] == identifier) {
        slot = i;
        break;
      }
    }
  }
  if (slot < 0) {
    return false;
  }
  mark_deleted_slot(slot, &ledger_entry, track_count_delta);
  return true;
}

// ============================================================================
// flush_mutations
//
// Purpose:
//   Commits all staged host and device particle appends plus tombstone
//   deletions at levels >= min_level into contiguous level-major CSR SoA
//   slabs, invalidates suffix acceleration residency, refreshes the O(1)
//   special-ID hash table, and rebinds non-owning grid slice views.
//
// Residency & Lock Invariant:
//   Flushes pending device mirror patches first, then holds mutation_mtx_
//   and acquires residency_mtx_ only around metadata/residency commits. When
//   a discrete GPU suffix has appends, zero tombstones, and at least one
//   kDeviceValid level, splices entirely on device via
//   SpliceAppendsIntoDeviceStore and mirrors only compact metadata (id, type,
//   local_grid_idx, level) on host with zero D2H bounce of particle payloads.
//   Host compaction detects legacy FLOAT_UNDEFINED or negative mass markers.
//
// Algorithm Steps:
//   Step 1: Drain staged device append records and reset device append count.
//   Step 2: Scan host-valid suffix levels for legacy in-place deletion markers.
//   Step 3: Exit early if clean; otherwise invalidate suffix accel residency.
//   Step 4: Execute zero-D2H-bounce discrete GPU splice when eligible.
//   Step 5: Otherwise merge device appends into host buffer and bin per grid.
//   Step 6: Run in-place host compaction when zero appends are present.
//   Step 7: Otherwise splice surviving + appended particles via scratch pool.
//   Step 8: Refresh special-ID index, rebind suffix views, and clear flags.
// ============================================================================
void RankParticleStore::flush_mutations(int min_level, LevelHierarchyEntry * /*LevelArray*/[]) {
  // Step 1: Flush deferred mirror patches and drain device-side append counter/records.
  if (!initialized_) {
    return;
  }
  flush_pending_device_mirrors();
  std::unique_lock<std::mutex> mut_lock(mutation_mtx_);

  enzo::ScratchScope scratch;
  std::int32_t dev_app_n = 0;
  DeviceAppendRecordPOD *dev_recs = nullptr;
  if (has_device_appends_ && d_append_count_ != nullptr && d_append_records_ != nullptr) {
    const auto grp = enzo::target::FieldGroupIndex::kParticles;
    const int dlvl = std::max(0, std::min(min_level, MAX_DEPTH_OF_HIERARCHY - 1));
    if (d_append_is_device_slab_) {
      enzo::device_pool::memcpy_d2h(&dev_app_n, d_append_count_, sizeof(std::int32_t), dlvl, grp);
    } else {
      dev_app_n = *d_append_count_;
    }
    if (dev_app_n > d_append_capacity_) {
      ENZO_VFAIL("RankParticleStore::flush_mutations: device append overflow ({} > capacity {}).\n",
                 dev_app_n, d_append_capacity_);
    }
    const std::int32_t zero_cnt = 0;
    if (d_append_is_device_slab_) {
      enzo::device_pool::memcpy_h2d(d_append_count_, &zero_cnt, sizeof(std::int32_t), dlvl, grp);
    } else {
      *d_append_count_ = 0;
    }
    has_device_appends_ = false;
    // Copy staged device append records into pooled scratch and flag grids needing IDs.
    if (dev_app_n > 0) {
      dev_recs = scratch.alloc<DeviceAppendRecordPOD>(static_cast<std::size_t>(dev_app_n));
      const std::size_t rec_bytes =
          static_cast<std::size_t>(dev_app_n) * sizeof(DeviceAppendRecordPOD);
      if (d_append_is_device_slab_) {
        enzo::device_pool::memcpy_d2h(dev_recs, d_append_records_, rec_bytes, dlvl, grp);
      } else {
        std::memcpy(dev_recs, d_append_records_, rec_bytes);
      }
      for (std::int32_t i = 0; i < dev_app_n; ++i) {
        const DeviceAppendRecordPOD &rec = dev_recs[i];
        lowest_mutated_level_ = std::min(lowest_mutated_level_, std::max(0, rec.level));
        if (rec.local_grid_idx >= 0 && rec.local_grid_idx < num_local_grids_) {
          grid *g = local_grids_[static_cast<std::size_t>(rec.local_grid_idx)];
          if (g != nullptr && rec.id == INT_UNDEFINED) {
            g->MarkHasNewParticlesForIndex();
          }
        }
      }
    }
  } else {
    has_device_appends_ = false;
  }

  // Also scan levels >= min_level on host-valid levels for legacy in-place FLOAT_UNDEFINED markers
  // (e.g. sink_maker / RemoveMergedParticles marking ParticleMass[i] = FLOAT_UNDEFINED).
  const int eff_min = std::max(0, std::min(min_level, lowest_mutated_level_));
  if (eff_min < MAX_DEPTH_OF_HIERARCHY && h_mass_ != nullptr && h_type_ != nullptr) {
    for (int l = eff_min; l < MAX_DEPTH_OF_HIERARCHY; ++l) {
      if (!is_host_valid_state(level_residency(l))) {
        continue;
      }
      const int b = level_offsets_[l];
      const int e = level_offsets_[l + 1];
      for (int s = b; s < e; ++s) {
        if (h_type_[s] != kDeletedParticleType &&
            (h_mass_[s] == FLOAT_UNDEFINED || h_mass_[s] < Real(0))) {
          mark_deleted_slot_locked(s, nullptr, false);
        }
      }
    }
  }

  // Step 3: Exit if no mutations remain; otherwise drop stale suffix accel residency.
  if (append_buffer_.empty() && dev_app_n <= 0 && !has_tombstones_) {
    lowest_mutated_level_ = MAX_DEPTH_OF_HIERARCHY;
    return;
  }
  {
    std::lock_guard<std::mutex> rlock(residency_mtx_);
    star_gather_prefetch().clear();
  }

  const int flush_lvl = std::max(0, std::min(min_level, lowest_mutated_level_));
  const int first_grid = level_first_grid_[flush_lvl];
  const int prefix_particles = level_offsets_[flush_lvl];
  const int suffix_grid_count = num_local_grids_ - first_grid;
  if (suffix_grid_count <= 0) {
    append_buffer_.clear();
    has_tombstones_ = false;
    lowest_mutated_level_ = MAX_DEPTH_OF_HIERARCHY;
    return;
  }

  {
    std::lock_guard<std::mutex> res_lock(residency_mtx_);
    for (int l = flush_lvl; l < MAX_DEPTH_OF_HIERARCHY; ++l) {
      accel_residency_[l] = enzo::target::Residency::kUnallocated;
    }
  }

  // Zero-D2H-bounce discrete GPU splice path when suffix has appends, zero tombstones, and at
  // least one suffix level is currently discrete-device-resident (avoiding D2H+H2D of pos/vel/mass).
  bool any_dev_only_suffix = false;
  if (enzo::target::gpu_active() && !enzo::target::unified_memory_compiled() && !has_tombstones_ &&
      (dev_app_n > 0 || !append_buffer_.empty())) {
    for (int l = flush_lvl; l < MAX_DEPTH_OF_HIERARCHY; ++l) {
      if (level_offsets_[l + 1] > level_offsets_[l] &&
          level_residency(l) == enzo::target::Residency::kDeviceValid) {
        any_dev_only_suffix = true;
        break;
      }
    }
  }

  // Step 4: Discrete GPU append-only splice (avoids D2H+H2D bounce of pos/vel/mass/attr).
  if (any_dev_only_suffix) {
    require_on_device(flush_lvl, enzo::target::AccessMode::kReadWrite);
    const std::size_t sg_sz = static_cast<std::size_t>(suffix_grid_count);
    int *append_counts = scratch.alloc_zeroed<int>(sg_sz);
    for (const StagedParticle &sp : append_buffer_) {
      if (sp.local_grid_idx >= first_grid && sp.local_grid_idx < num_local_grids_ &&
          local_grids_[static_cast<std::size_t>(sp.local_grid_idx)] != nullptr) {
        ++append_counts[static_cast<std::size_t>(sp.local_grid_idx - first_grid)];
      }
    }
    for (std::int32_t i = 0; i < dev_app_n; ++i) {
      const int gidx = dev_recs[i].local_grid_idx;
      if (gidx >= first_grid && gidx < num_local_grids_ &&
          local_grids_[static_cast<std::size_t>(gidx)] != nullptr) {
        ++append_counts[static_cast<std::size_t>(gidx - first_grid)];
      }
    }

    // Build prefix sums of appended records per suffix grid and pack in grid order.
    int *append_heads = scratch.alloc_zeroed<int>(sg_sz + 1);
    int *append_cursors = scratch.alloc<int>(sg_sz + 1);
    append_cursors[0] = 0;
    for (int i = 0; i < suffix_grid_count; ++i) {
      append_heads[i + 1] = append_heads[i] + append_counts[i];
      append_cursors[i + 1] = append_heads[i + 1];
    }
    const int total_appends = append_heads[suffix_grid_count];
    auto *ordered_apps =
        scratch.alloc<DeviceAppendRecordPOD>(static_cast<std::size_t>(std::max(total_appends, 1)));

    // Pack host-staged particles into grid-ordered DeviceAppendRecordPOD slots.
    for (const StagedParticle &sp : append_buffer_) {
      if (sp.local_grid_idx >= first_grid && sp.local_grid_idx < num_local_grids_ &&
          local_grids_[static_cast<std::size_t>(sp.local_grid_idx)] != nullptr) {
        const int rel = sp.local_grid_idx - first_grid;
        DeviceAppendRecordPOD &dst = ordered_apps[append_cursors[rel]++];
        for (int d = 0; d < 3; ++d) {
          dst.pos[d] = sp.pos[d];
          dst.vel[d] = sp.vel[d];
        }
        for (int a = 0; a < MAX_NUMBER_OF_PARTICLE_ATTRIBUTES; ++a) {
          dst.attr[a] = sp.attr[a];
        }
        dst.mass = sp.mass;
        dst.id = sp.id;
        dst.type = sp.type;
        dst.level = sp.level;
        dst.local_grid_idx = sp.local_grid_idx;
      }
    }
    for (std::int32_t i = 0; i < dev_app_n; ++i) {
      const DeviceAppendRecordPOD &rec = dev_recs[i];
      if (rec.local_grid_idx >= first_grid && rec.local_grid_idx < num_local_grids_ &&
          local_grids_[static_cast<std::size_t>(rec.local_grid_idx)] != nullptr) {
        const int rel = rec.local_grid_idx - first_grid;
        ordered_apps[append_cursors[rel]++] = rec;
      }
    }

    // Compute old/new CSR slice descriptors per suffix grid for the splice kernel.
    const int old_suffix_count = num_particles_ - prefix_particles;
    auto *ranges = scratch.alloc<DeviceSpliceGridRangePOD>(sg_sz);
    int *new_suffix_offsets = scratch.alloc<int>(sg_sz + 1);
    int new_suffix_total = 0;
    for (int rel = 0; rel < suffix_grid_count; ++rel) {
      const int g = first_grid + rel;
      const int old_b = grid_offsets_[static_cast<std::size_t>(g)];
      const int old_cnt = (local_grids_[static_cast<std::size_t>(g)] != nullptr)
                              ? (grid_offsets_[static_cast<std::size_t>(g + 1)] - old_b)
                              : 0;
      const int new_b = prefix_particles + new_suffix_total;
      new_suffix_offsets[rel] = new_b;
      ranges[rel].old_begin = old_b;
      ranges[rel].old_count = old_cnt;
      ranges[rel].new_begin = new_b;
      ranges[rel].app_begin = append_heads[rel];
      ranges[rel].app_count = append_counts[rel];
      new_suffix_total += old_cnt + append_counts[rel];
    }
    new_suffix_offsets[suffix_grid_count] = prefix_particles + new_suffix_total;
    const int new_total = prefix_particles + new_suffix_total;

    ensure_host_capacity(std::max(new_total, 1));
    ensure_device_capacity();

    // Launch device splice and mirror only compact metadata arrays on host (zero D2H).
    if (new_suffix_total > 0) {
      SpliceAppendsIntoDeviceStore(
          prefix_particles, old_suffix_count, new_suffix_total, rank_ndim_, num_attrs_, ranges,
          suffix_grid_count, ordered_apps, total_appends, d_pos_[0],
          (rank_ndim_ > 1) ? d_pos_[1] : nullptr, (rank_ndim_ > 2) ? d_pos_[2] : nullptr, d_vel_[0],
          (rank_ndim_ > 1) ? d_vel_[1] : nullptr, (rank_ndim_ > 2) ? d_vel_[2] : nullptr, d_mass_,
          d_id_, d_type_, d_attr_);

      // Keep compact host metadata channels (id, type, local_grid_idx, level) mirrored with 0 D2H.
      const std::size_t suf_sz = static_cast<std::size_t>(new_suffix_total);
      PINT *tmp_id = scratch.alloc<PINT>(suf_sz);
      int *tmp_type = scratch.alloc<int>(suf_sz);
      int *tmp_gidx = scratch.alloc<int>(suf_sz);
      std::int8_t *tmp_lvl = scratch.alloc<std::int8_t>(suf_sz);
      for (int rel = 0; rel < suffix_grid_count; ++rel) {
        const int g = first_grid + rel;
        const std::int8_t glvl =
            static_cast<std::int8_t>(grid_geom_[static_cast<std::size_t>(g)].level);
        const DeviceSpliceGridRangePOD &rg = ranges[rel];
        const int dst0 = rg.new_begin - prefix_particles;
        if (rg.old_count > 0) {
          std::memcpy(tmp_id + dst0, h_id_ + rg.old_begin,
                      static_cast<std::size_t>(rg.old_count) * sizeof(PINT));
          std::memcpy(tmp_type + dst0, h_type_ + rg.old_begin,
                      static_cast<std::size_t>(rg.old_count) * sizeof(int));
        }
        for (int k = 0; k < rg.old_count; ++k) {
          tmp_gidx[dst0 + k] = g;
          tmp_lvl[dst0 + k] = glvl;
        }
        const int app0 = dst0 + rg.old_count;
        for (int k = 0; k < rg.app_count; ++k) {
          const DeviceAppendRecordPOD &ap = ordered_apps[rg.app_begin + k];
          tmp_id[app0 + k] = ap.id;
          tmp_type[app0 + k] = ap.type;
          tmp_gidx[app0 + k] = g;
          tmp_lvl[app0 + k] = glvl;
        }
      }
      // Copy compacted host metadata back into CSR slabs and sync routing tags H2D.
      std::memcpy(h_id_ + prefix_particles, tmp_id, suf_sz * sizeof(PINT));
      std::memcpy(h_type_ + prefix_particles, tmp_type, suf_sz * sizeof(int));
      std::memcpy(h_local_grid_idx_ + prefix_particles, tmp_gidx, suf_sz * sizeof(int));
      std::memcpy(h_level_ + prefix_particles, tmp_lvl, suf_sz * sizeof(std::int8_t));
      const auto grp = enzo::target::FieldGroupIndex::kParticles;
      enzo::device_pool::memcpy_h2d(d_local_grid_idx_ + prefix_particles,
                                    h_local_grid_idx_ + prefix_particles, suf_sz * sizeof(int),
                                    flush_lvl, grp);
      enzo::device_pool::memcpy_h2d(d_level_ + prefix_particles, h_level_ + prefix_particles,
                                    suf_sz * sizeof(std::int8_t), flush_lvl, grp);
    }

    // Commit updated CSR offsets and mark non-empty suffix levels kDeviceValid.
    {
      std::lock_guard<std::mutex> res_lock(residency_mtx_);
      for (int rel = 0; rel <= suffix_grid_count; ++rel) {
        grid_offsets_[static_cast<std::size_t>(first_grid + rel)] = new_suffix_offsets[rel];
      }
      for (int lvl = flush_lvl; lvl < MAX_DEPTH_OF_HIERARCHY; ++lvl) {
        const int g_begin = level_first_grid_[lvl];
        const int g_end = level_first_grid_[lvl + 1];
        level_offsets_[lvl] = grid_offsets_[static_cast<std::size_t>(g_begin)];
        const int lvl_end = grid_offsets_[static_cast<std::size_t>(g_end)];
        level_residency_[lvl] = (lvl_end > level_offsets_[lvl])
                                    ? enzo::target::Residency::kDeviceValid
                                    : enzo::target::Residency::kUnallocated;
        host_grid_meta_dirty_[lvl] = false;
        host_grid_idx_unpermuted_[lvl] = false;
        ++level_kinematics_epoch_[lvl];
      }
      host_non_dm_slots_.clear();
      host_non_dm_slots_valid_ = false;
      level_offsets_[MAX_DEPTH_OF_HIERARCHY] = new_total;
      num_particles_ = new_total;
    }

    // Rebuild special-ID entries for spliced suffix slots and rebind grid slice views.
    if (flush_lvl == 0) {
      special_id_to_slot_.clear();
      rebuild_special_table_from_range(0, num_particles_);
    } else {
      for (std::size_t i = 0; i < special_id_to_slot_.keys.size(); ++i) {
        const PINT k = special_id_to_slot_.keys[i];
        if (k != SpecialSlotTable::kEmptyKey && k != SpecialSlotTable::kTombstoneKey &&
            special_id_to_slot_.slots[i] >= prefix_particles) {
          special_id_to_slot_.keys[i] = SpecialSlotTable::kTombstoneKey;
          special_id_to_slot_.slots[i] = -1;
          if (special_id_to_slot_.live_count > 0) {
            --special_id_to_slot_.live_count;
          }
        }
      }
      rebuild_special_table_from_range(prefix_particles, num_particles_);
    }
    for (int g = first_grid; g < num_local_grids_; ++g) {
      bind_single_grid_view(g);
    }
    append_buffer_.clear();
    has_tombstones_ = false;
    lowest_mutated_level_ = MAX_DEPTH_OF_HIERARCHY;
    return;
  }

  // Merge any drained device appends into append_buffer_ for host compaction.
  for (std::int32_t i = 0; i < dev_app_n; ++i) {
    const DeviceAppendRecordPOD &rec = dev_recs[i];
    StagedParticle sp{};
    for (int d = 0; d < 3; ++d) {
      sp.pos[d] = rec.pos[d];
      sp.vel[d] = rec.vel[d];
    }
    for (int a = 0; a < MAX_NUMBER_OF_PARTICLE_ATTRIBUTES; ++a) {
      sp.attr[a] = rec.attr[a];
    }
    sp.mass = rec.mass;
    sp.id = rec.id;
    sp.type = rec.type;
    sp.level = rec.level;
    sp.local_grid_idx = rec.local_grid_idx;
    append_buffer_.push_back(sp);
  }

  // Pull suffix levels host-valid and build per-grid index ordering for staged appends.
  require_on_host(flush_lvl, enzo::target::AccessMode::kReadWrite);

  const std::size_t sg_sz = static_cast<std::size_t>(suffix_grid_count);
  int *append_counts = scratch.alloc_zeroed<int>(sg_sz);
  for (const StagedParticle &sp : append_buffer_) {
    if (sp.local_grid_idx >= first_grid && sp.local_grid_idx < num_local_grids_ &&
        local_grids_[static_cast<std::size_t>(sp.local_grid_idx)] != nullptr) {
      ++append_counts[static_cast<std::size_t>(sp.local_grid_idx - first_grid)];
    }
  }
  int *append_heads = scratch.alloc_zeroed<int>(sg_sz + 1);
  int *append_cursors = scratch.alloc<int>(sg_sz + 1);
  append_cursors[0] = 0;
  for (int i = 0; i < suffix_grid_count; ++i) {
    append_heads[i + 1] = append_heads[i] + append_counts[i];
    append_cursors[i + 1] = append_heads[i + 1];
  }
  const int total_appends = append_heads[suffix_grid_count];
  int *append_order = scratch.alloc<int>(static_cast<std::size_t>(std::max(total_appends, 1)));
  for (std::size_t idx = 0; idx < append_buffer_.size(); ++idx) {
    const int gidx = append_buffer_[idx].local_grid_idx;
    if (gidx >= first_grid && gidx < num_local_grids_ &&
        local_grids_[static_cast<std::size_t>(gidx)] != nullptr) {
      const int rel = gidx - first_grid;
      append_order[append_cursors[rel]++] = static_cast<int>(idx);
    }
  }

  // Count surviving + appended particles per suffix grid (detached grids survive 0 particles).
  int new_suffix_total = 0;
  for (int g = first_grid; g < num_local_grids_; ++g) {
    const int rel = g - first_grid;
    int survive = 0;
    if (local_grids_[static_cast<std::size_t>(g)] != nullptr) {
      const int b = grid_offsets_[static_cast<std::size_t>(g)];
      const int e = grid_offsets_[static_cast<std::size_t>(g + 1)];
      for (int s = b; s < e; ++s) {
        if (h_type_[s] != kDeletedParticleType && h_mass_[s] != FLOAT_UNDEFINED &&
            h_mass_[s] >= Real(0)) {
          ++survive;
        }
      }
    }
    new_suffix_total += survive + append_counts[rel];
  }

  // Fast in-place compaction if total suffix size did not grow AND zero appends exist.
  if (total_appends == 0) {
    std::lock_guard<std::mutex> res_lock(residency_mtx_);
    int dst = prefix_particles;
    for (int lvl = flush_lvl; lvl < MAX_DEPTH_OF_HIERARCHY; ++lvl) {
      const int g_begin = level_first_grid_[lvl];
      const int g_end = level_first_grid_[lvl + 1];
      level_offsets_[lvl] = dst;
      for (int g = g_begin; g < g_end; ++g) {
        const int old_b = grid_offsets_[static_cast<std::size_t>(g)];
        const int old_e = grid_offsets_[static_cast<std::size_t>(g + 1)];
        grid_offsets_[static_cast<std::size_t>(g)] = dst;
        if (local_grids_[static_cast<std::size_t>(g)] == nullptr) {
          continue;
        }
        // Shift surviving particles left within CSR order, dropping tombstones.
        for (int s = old_b; s < old_e; ++s) {
          if (h_type_[s] == kDeletedParticleType || h_mass_[s] == FLOAT_UNDEFINED ||
              h_mass_[s] < Real(0)) {
            continue;
          }
          if (dst != s) {
            for (int d = 0; d < rank_ndim_; ++d) {
              h_pos_[d][dst] = h_pos_[d][s];
              h_vel_[d][dst] = h_vel_[d][s];
            }
            h_mass_[dst] = h_mass_[s];
            h_id_[dst] = h_id_[s];
            h_type_[dst] = h_type_[s];
            for (int a = 0; a < num_attrs_; ++a) {
              h_attr_[a][dst] = h_attr_[a][s];
            }
            h_local_grid_idx_[dst] = g;
            h_level_[dst] = static_cast<std::int8_t>(lvl);
          }
          ++dst;
        }
      }
      level_residency_[lvl] =
          (dst > level_offsets_[lvl])
              ? (enzo::target::unified_memory_compiled() ? enzo::target::Residency::kBothValid
                                                         : enzo::target::Residency::kHostValid)
              : enzo::target::Residency::kUnallocated;
      ++level_kinematics_epoch_[lvl];
    }
    level_offsets_[MAX_DEPTH_OF_HIERARCHY] = dst;
    grid_offsets_[static_cast<std::size_t>(num_local_grids_)] = dst;
    num_particles_ = dst;
  } else {
    // General splice + compaction using pooled scratch buffers.
    const int new_total = prefix_particles + new_suffix_total;
    ensure_host_capacity(std::max(new_total, 1));

    const std::size_t suf_sz = static_cast<std::size_t>(std::max(new_suffix_total, 1));
    Coord *tmp_pos[3] = {nullptr, nullptr, nullptr};
    Real *tmp_vel[3] = {nullptr, nullptr, nullptr};
    for (int d = 0; d < rank_ndim_; ++d) {
      tmp_pos[d] = scratch.alloc<Coord>(suf_sz);
      tmp_vel[d] = scratch.alloc<Real>(suf_sz);
    }
    Real *tmp_mass = scratch.alloc<Real>(suf_sz);
    PINT *tmp_id = scratch.alloc<PINT>(suf_sz);
    int *tmp_type = scratch.alloc<int>(suf_sz);
    Real *tmp_attr[MAX_NUMBER_OF_PARTICLE_ATTRIBUTES] = {nullptr};
    for (int a = 0; a < num_attrs_; ++a) {
      tmp_attr[a] = scratch.alloc<Real>(suf_sz);
    }
    int *tmp_gidx = scratch.alloc<int>(suf_sz);
    std::int8_t *tmp_lvl = scratch.alloc<std::int8_t>(suf_sz);
    int *new_suffix_offsets = scratch.alloc<int>(sg_sz + 1);

    // Gather surviving particles followed by grid-ordered appends into scratch SoA.
    int *new_level_offsets = scratch.alloc<int>(MAX_DEPTH_OF_HIERARCHY + 1);
    enzo::target::Residency new_level_res[MAX_DEPTH_OF_HIERARCHY] = {};
    int out = 0;
    for (int lvl = flush_lvl; lvl < MAX_DEPTH_OF_HIERARCHY; ++lvl) {
      const int g_begin = level_first_grid_[lvl];
      const int g_end = level_first_grid_[lvl + 1];
      new_level_offsets[lvl] = prefix_particles + out;
      for (int g = g_begin; g < g_end; ++g) {
        const int rel = g - first_grid;
        new_suffix_offsets[rel] = prefix_particles + out;
        if (local_grids_[static_cast<std::size_t>(g)] == nullptr) {
          continue;
        }
        const int old_b = grid_offsets_[static_cast<std::size_t>(g)];
        const int old_e = grid_offsets_[static_cast<std::size_t>(g + 1)];
        // Copy surviving slots before appending new particles staged for this grid.
        for (int s = old_b; s < old_e; ++s) {
          if (h_type_[s] == kDeletedParticleType || h_mass_[s] == FLOAT_UNDEFINED ||
              h_mass_[s] < Real(0)) {
            continue;
          }
          const std::size_t o = static_cast<std::size_t>(out++);
          for (int d = 0; d < rank_ndim_; ++d) {
            tmp_pos[d][o] = h_pos_[d][s];
            tmp_vel[d][o] = h_vel_[d][s];
          }
          tmp_mass[o] = h_mass_[s];
          tmp_id[o] = h_id_[s];
          tmp_type[o] = h_type_[s];
          for (int a = 0; a < num_attrs_; ++a) {
            tmp_attr[a][o] = h_attr_[a][s];
          }
          tmp_gidx[o] = g;
          tmp_lvl[o] = static_cast<std::int8_t>(lvl);
        }
        // Append new particles staged for this grid directly after its surviving slots.
        const int app_b = append_heads[rel];
        const int app_e = append_heads[rel + 1];
        for (int ai = app_b; ai < app_e; ++ai) {
          const StagedParticle &sp = append_buffer_[static_cast<std::size_t>(append_order[ai])];
          const std::size_t o = static_cast<std::size_t>(out++);
          for (int d = 0; d < rank_ndim_; ++d) {
            tmp_pos[d][o] = sp.pos[d];
            tmp_vel[d][o] = sp.vel[d];
          }
          tmp_mass[o] = sp.mass;
          tmp_id[o] = sp.id;
          tmp_type[o] = sp.type;
          for (int a = 0; a < num_attrs_; ++a) {
            tmp_attr[a][o] = sp.attr[a];
          }
          tmp_gidx[o] = g;
          tmp_lvl[o] = static_cast<std::int8_t>(lvl);
        }
      }
      new_level_res[lvl] =
          ((prefix_particles + out) > new_level_offsets[lvl])
              ? (enzo::target::unified_memory_compiled() ? enzo::target::Residency::kBothValid
                                                         : enzo::target::Residency::kHostValid)
              : enzo::target::Residency::kUnallocated;
    }
    new_suffix_offsets[suffix_grid_count] = prefix_particles + out;
    new_level_offsets[MAX_DEPTH_OF_HIERARCHY] = prefix_particles + out;

    // Copy compacted suffix back into store slabs and commit CSR offsets under lock.
    {
      std::lock_guard<std::mutex> res_lock(residency_mtx_);
      if (out > 0) {
        const std::size_t ncopy = static_cast<std::size_t>(out);
        for (int d = 0; d < rank_ndim_; ++d) {
          std::memcpy(h_pos_[d] + prefix_particles, tmp_pos[d], ncopy * sizeof(Coord));
          std::memcpy(h_vel_[d] + prefix_particles, tmp_vel[d], ncopy * sizeof(Real));
        }
        std::memcpy(h_mass_ + prefix_particles, tmp_mass, ncopy * sizeof(Real));
        std::memcpy(h_id_ + prefix_particles, tmp_id, ncopy * sizeof(PINT));
        std::memcpy(h_type_ + prefix_particles, tmp_type, ncopy * sizeof(int));
        for (int a = 0; a < num_attrs_; ++a) {
          std::memcpy(h_attr_[a] + prefix_particles, tmp_attr[a], ncopy * sizeof(Real));
        }
        std::memcpy(h_local_grid_idx_ + prefix_particles, tmp_gidx, ncopy * sizeof(int));
        std::memcpy(h_level_ + prefix_particles, tmp_lvl, ncopy * sizeof(std::int8_t));
      }

      // Publish updated grid/level CSR boundaries and host-valid residency metadata.
      for (int rel = 0; rel <= suffix_grid_count; ++rel) {
        grid_offsets_[static_cast<std::size_t>(first_grid + rel)] = new_suffix_offsets[rel];
      }
      for (int lvl = flush_lvl; lvl < MAX_DEPTH_OF_HIERARCHY; ++lvl) {
        level_offsets_[lvl] = new_level_offsets[lvl];
        level_residency_[lvl] = new_level_res[lvl];
        ++level_kinematics_epoch_[lvl];
      }
      level_offsets_[MAX_DEPTH_OF_HIERARCHY] = new_level_offsets[MAX_DEPTH_OF_HIERARCHY];
      num_particles_ = prefix_particles + out;
    }
  }

  // Refresh special-ID hash table entries for [prefix_particles, num_particles_).
  if (flush_lvl == 0) {
    special_id_to_slot_.clear();
    rebuild_special_table_from_range(0, num_particles_);
  } else {
    for (std::size_t i = 0; i < special_id_to_slot_.keys.size(); ++i) {
      const PINT k = special_id_to_slot_.keys[i];
      if (k != SpecialSlotTable::kEmptyKey && k != SpecialSlotTable::kTombstoneKey &&
          special_id_to_slot_.slots[i] >= prefix_particles) {
        special_id_to_slot_.keys[i] = SpecialSlotTable::kTombstoneKey;
        special_id_to_slot_.slots[i] = -1;
        if (special_id_to_slot_.live_count > 0) {
          --special_id_to_slot_.live_count;
        }
      }
    }
    rebuild_special_table_from_range(prefix_particles, num_particles_);
  }

  for (int g = first_grid; g < num_local_grids_; ++g) {
    bind_single_grid_view(g);
  }

  append_buffer_.clear();
  has_tombstones_ = false;
  lowest_mutated_level_ = MAX_DEPTH_OF_HIERARCHY;
}

// ============================================================================
// Special-Particle O(1) Lookup, Kinematics Read, & Mirroring
// ============================================================================

int RankParticleStore::find_special_slot(PINT identifier) const noexcept {
  return special_id_to_slot_.find(identifier);
}

// Registers identifier -> global_slot in special_id_to_slot_ if ptype is indexed as
// special; otherwise erases any stale entry for identifier.
void RankParticleStore::register_special_slot(PINT identifier, int global_slot, int ptype) {
  if (identifier < 0 || identifier == INT_UNDEFINED || global_slot < 0 ||
      global_slot >= num_particles_) {
    return;
  }
  if (is_special_indexed_particle_type(ptype)) {
    special_id_to_slot_.upsert(identifier, global_slot);
  } else {
    special_id_to_slot_.erase(identifier);
  }
}

void RankParticleStore::unregister_special_id(PINT identifier) noexcept {
  special_id_to_slot_.erase(identifier);
}

// Scans a single local grid's host-authoritative ID/type slice and upserts all valid
// special-indexed particle IDs into special_id_to_slot_.
void RankParticleStore::refresh_special_slots_for_grid(int local_grid_idx) {
  if (local_grid_idx < 0 || local_grid_idx >= num_local_grids_ || h_id_ == nullptr ||
      h_type_ == nullptr) {
    return;
  }
  const int b = grid_offsets_[static_cast<std::size_t>(local_grid_idx)];
  const int e = grid_offsets_[static_cast<std::size_t>(local_grid_idx + 1)];
  for (int s = b; s < e; ++s) {
    const PINT pid = h_id_[s];
    if (pid >= 0 && pid != INT_UNDEFINED && is_special_indexed_particle_type(h_type_[s])) {
      special_id_to_slot_.upsert(pid, s);
    }
  }
}

// Reads a special particle's position (code length) and velocity (code velocity) by ID,
// using hint_grid on hash miss. On discrete device-only levels performs a single-slot
// D2H point read (after flushing pending mirrors) to avoid pulling full DM slabs.
// Acquires residency_mtx_; returns false if identifier is not located.
bool RankParticleStore::read_special_kinematics(PINT identifier, grid *hint_grid, Coord pos_out[3],
                                                Real vel_out[3]) {
  std::lock_guard<std::mutex> lock(residency_mtx_);
  if (!initialized_) {
    return false;
  }
  int slot = find_special_slot(identifier);
  if (slot < 0 && hint_grid != nullptr && hint_grid->IsStoreBackedParticleSlice()) {
    const int gidx = hint_grid->GetParticleStoreLocalGridIdx();
    if (gidx >= 0 && gidx < num_local_grids_) {
      const int lvl = grid_geom_[static_cast<std::size_t>(gidx)].level;
      require_level_on_host_locked(lvl, enzo::target::AccessMode::kReadOnly);
      const int b = grid_offsets_[static_cast<std::size_t>(gidx)];
      const int e = grid_offsets_[static_cast<std::size_t>(gidx + 1)];
      for (int s = b; s < e; ++s) {
        if (h_type_[s] != kDeletedParticleType && h_id_[s] == identifier) {
          slot = s;
          if (is_special_indexed_particle_type(h_type_[s])) {
            special_id_to_slot_.upsert(identifier, s);
          }
          break;
        }
      }
    }
  }
  if (slot < 0 || slot >= num_particles_) {
    return false;
  }
  const int lvl = static_cast<int>(h_level_[slot]);
  if (!is_host_valid_state(level_residency_[lvl]) && is_device_valid_state(level_residency_[lvl]) &&
      enzo::target::gpu_active() && !enzo::target::unified_memory_compiled()) {
    // Point-read just this single special particle's kinematics (48 B) rather than pulling
    // millions of dark-matter particles back to host.
    if (!pending_device_mirrors_.empty()) {
      flush_pending_device_mirrors_locked();
    }
    const auto grp = enzo::target::FieldGroupIndex::kParticles;
    for (int d = 0; d < 3; ++d) {
      if (d < rank_ndim_) {
        enzo::device_pool::memcpy_d2h(&h_pos_[d][slot], d_pos_[d] + slot, sizeof(Coord), lvl, grp);
        enzo::device_pool::memcpy_d2h(&h_vel_[d][slot], d_vel_[d] + slot, sizeof(Real), lvl, grp);
        pos_out[d] = h_pos_[d][slot];
        vel_out[d] = h_vel_[d][slot];
      } else {
        pos_out[d] = Coord(0);
        vel_out[d] = Real(0);
      }
    }
    return true;
  }

  for (int d = 0; d < 3; ++d) {
    pos_out[d] = (d < rank_ndim_) ? h_pos_[d][slot] : Coord(0);
    vel_out[d] = (d < rank_ndim_) ? h_vel_[d][slot] : Real(0);
  }
  return true;
}

// Reads kinematics, code mass, and up to 3 leading attributes for a known store slot.
// Performs point D2H reads (flushing pending mirrors first) when the level is
// discrete-device-only; otherwise reads directly from host slabs. Locks residency_mtx_.
bool RankParticleStore::read_special_star_state(int slot, Coord pos_out[3], Real vel_out[3],
                                                Real &mass_out, Real attrs_out[3],
                                                int &num_attrs_out) {
  std::lock_guard<std::mutex> lock(residency_mtx_);
  if (!initialized_ || slot < 0 || slot >= num_particles_) {
    return false;
  }
  const int lvl = static_cast<int>(h_level_[slot]);
  num_attrs_out = num_attrs_;
  const int n_attr_read = (num_attrs_ < 3) ? num_attrs_ : 3;
  if (!is_host_valid_state(level_residency_[lvl]) && is_device_valid_state(level_residency_[lvl]) &&
      enzo::target::gpu_active() && !enzo::target::unified_memory_compiled()) {
    if (!pending_device_mirrors_.empty()) {
      flush_pending_device_mirrors_locked();
    }
    const auto grp = enzo::target::FieldGroupIndex::kParticles;
    for (int d = 0; d < 3; ++d) {
      if (d < rank_ndim_) {
        enzo::device_pool::memcpy_d2h(&h_pos_[d][slot], d_pos_[d] + slot, sizeof(Coord), lvl, grp);
        enzo::device_pool::memcpy_d2h(&h_vel_[d][slot], d_vel_[d] + slot, sizeof(Real), lvl, grp);
        pos_out[d] = h_pos_[d][slot];
        vel_out[d] = h_vel_[d][slot];
      } else {
        pos_out[d] = Coord(0);
        vel_out[d] = Real(0);
      }
    }
    enzo::device_pool::memcpy_d2h(&h_mass_[slot], d_mass_ + slot, sizeof(Real), lvl, grp);
    mass_out = h_mass_[slot];
    for (int a = 0; a < n_attr_read; ++a) {
      enzo::device_pool::memcpy_d2h(&h_attr_[a][slot], d_attr_[a] + slot, sizeof(Real), lvl, grp);
      attrs_out[a] = h_attr_[a][slot];
    }
    return true;
  }
  // Host-valid path: copy kinematics, mass, and leading attributes directly from slabs.
  for (int d = 0; d < 3; ++d) {
    pos_out[d] = (d < rank_ndim_) ? h_pos_[d][slot] : Coord(0);
    vel_out[d] = (d < rank_ndim_) ? h_vel_[d][slot] : Real(0);
  }
  mass_out = h_mass_[slot];
  for (int a = 0; a < n_attr_read; ++a) {
    attrs_out[a] = h_attr_[a][slot];
  }
  return true;
}

// Batched read of SpecialStarStatePOD records (code positions, velocities, mass, and up
// to 3 attributes) for count store slots. Serves host-valid slots immediately and gathers
// all discrete-device-only slots in one GatherSpecialStarStatesDevice call, caching the
// gathered values back into host shadow slots. Acquires residency_mtx_.
void RankParticleStore::read_special_star_states_batch(const int *slots, int count,
                                                       SpecialStarStatePOD *out) {
  if (slots == nullptr || out == nullptr || count <= 0) {
    return;
  }
  std::lock_guard<std::mutex> lock(residency_mtx_);
  if (!initialized_) {
    for (int i = 0; i < count; ++i) {
      out[i] = SpecialStarStatePOD{};
    }
    return;
  }
  const int n_attr_read = (num_attrs_ < 3) ? num_attrs_ : 3;
  const bool discrete_gpu = enzo::target::gpu_active() && !enzo::target::unified_memory_compiled();

  // Partition requested slots into host-served entries vs. a single batched GPU gather.
  std::vector<int> dev_idx;
  std::vector<int> dev_slots;
  int max_dev_lvl = 0;
  for (int i = 0; i < count; ++i) {
    SpecialStarStatePOD rec{};
    rec.num_attrs = num_attrs_;
    const int s = slots[i];
    if (s < 0 || s >= num_particles_) {
      out[i] = rec;
      continue;
    }
    const int lvl = static_cast<int>(h_level_[s]);
    if (discrete_gpu && !is_host_valid_state(level_residency_[lvl]) &&
        is_device_valid_state(level_residency_[lvl])) {
      dev_idx.push_back(i);
      dev_slots.push_back(s);
      if (lvl > max_dev_lvl) {
        max_dev_lvl = lvl;
      }
      out[i] = rec;
    } else {
      for (int d = 0; d < 3; ++d) {
        rec.pos[d] = (d < rank_ndim_) ? h_pos_[d][s] : Coord(0);
        rec.vel[d] = (d < rank_ndim_) ? h_vel_[d][s] : Real(0);
      }
      rec.mass = h_mass_[s];
      for (int a = 0; a < n_attr_read; ++a) {
        rec.attr[a] = h_attr_[a][s];
      }
      rec.valid = 1;
      out[i] = rec;
    }
  }

  // Flush pending mirrors and execute one batched gather kernel for device-only slots.
  const int n_dev = static_cast<int>(dev_slots.size());
  if (n_dev <= 0) {
    return;
  }
  if (!pending_device_mirrors_.empty()) {
    star_gather_prefetch().clear();
    flush_pending_device_mirrors_locked();
  }
#if defined(ENZO_GPU_GRAPHS)
  {
    auto &pf = star_gather_prefetch();
    bool pf_hit = pf.valid && pf.stg != nullptr && pf.layout_epoch == grid_layout_epoch_ &&
                  pf.dev_slots == dev_slots;
    if (pf_hit) {
      for (int l = 0; l < MAX_DEPTH_OF_HIERARCHY; ++l) {
        if (pf.lvl_mask[l] != 0u && pf.kin_epochs[l] != level_kinematics_epoch_[l]) {
          pf_hit = false;
          break;
        }
      }
    }
    if (pf_hit) {
      if (enzo::graph::current_sync_epoch() == pf.launch_sync_epoch) {
        enzo::graph::sync_active_backend_if_dirty();
      }
      const auto *pf_out =
          reinterpret_cast<const SpecialStarStatePOD *>(pf.stg->host() + pf.idx_aligned);
      for (int k = 0; k < n_dev; ++k) {
        const int idx = dev_idx[static_cast<std::size_t>(k)];
        const int s = dev_slots[static_cast<std::size_t>(k)];
        const SpecialStarStatePOD &r = pf_out[k];
        for (int d = 0; d < rank_ndim_; ++d) {
          h_pos_[d][s] = r.pos[d];
          h_vel_[d][s] = r.vel[d];
        }
        h_mass_[s] = r.mass;
        for (int a = 0; a < n_attr_read; ++a) {
          h_attr_[a][s] = r.attr[a];
        }
        out[idx] = r;
      }
      pf.clear();
      return;
    }
    if (pf.valid) {
      pf.clear();
    }
  }
#endif
  std::vector<SpecialStarStatePOD> dev_out(static_cast<std::size_t>(n_dev));
  GatherSpecialStarStatesDevice(
      dev_slots.data(), n_dev, max_dev_lvl, rank_ndim_, num_attrs_,
      (rank_ndim_ > 0) ? d_pos_[0] : nullptr, (rank_ndim_ > 1) ? d_pos_[1] : nullptr,
      (rank_ndim_ > 2) ? d_pos_[2] : nullptr, (rank_ndim_ > 0) ? d_vel_[0] : nullptr,
      (rank_ndim_ > 1) ? d_vel_[1] : nullptr, (rank_ndim_ > 2) ? d_vel_[2] : nullptr, d_mass_,
      (num_attrs_ > 0) ? d_attr_[0] : nullptr, (num_attrs_ > 1) ? d_attr_[1] : nullptr,
      (num_attrs_ > 2) ? d_attr_[2] : nullptr, dev_out.data());
  for (int k = 0; k < n_dev; ++k) {
    const int idx = dev_idx[static_cast<std::size_t>(k)];
    const int s = dev_slots[static_cast<std::size_t>(k)];
    const SpecialStarStatePOD &r = dev_out[static_cast<std::size_t>(k)];
    for (int d = 0; d < rank_ndim_; ++d) {
      h_pos_[d][s] = r.pos[d];
      h_vel_[d][s] = r.vel[d];
    }
    h_mass_[s] = r.mass;
    for (int a = 0; a < n_attr_read; ++a) {
      h_attr_[a][s] = r.attr[a];
    }
    out[idx] = r;
  }
}

void RankParticleStore::prefetch_special_star_states_async(const int *slots, int count) {
#if defined(ENZO_GPU_GRAPHS)
  if (slots == nullptr || count <= 0 || !enzo::target::gpu_active() ||
      enzo::target::unified_memory_compiled() || !enzo::graph::graphs_enabled()) {
    return;
  }
  std::lock_guard<std::mutex> lock(residency_mtx_);
  auto &pf = star_gather_prefetch();
  pf.clear();
  if (!initialized_ || !pending_device_mirrors_.empty()) {
    return;
  }
  pf.dev_slots.reserve(static_cast<std::size_t>(count));
  std::memset(pf.lvl_mask, 0, sizeof(pf.lvl_mask));
  for (int i = 0; i < count; ++i) {
    const int s = slots[i];
    if (s < 0 || s >= num_particles_) {
      continue;
    }
    const int lvl = static_cast<int>(h_level_[s]);
    if (lvl >= 0 && lvl < MAX_DEPTH_OF_HIERARCHY && !is_host_valid_state(level_residency_[lvl]) &&
        is_device_valid_state(level_residency_[lvl])) {
      pf.dev_slots.push_back(s);
      pf.lvl_mask[lvl] = 1u;
      pf.kin_epochs[lvl] = level_kinematics_epoch_[lvl];
    }
  }
  const int n_dev = static_cast<int>(pf.dev_slots.size());
  if (n_dev <= 0) {
    return;
  }
  const std::size_t idx_bytes = static_cast<std::size_t>(n_dev) * sizeof(int);
  const std::size_t idx_aligned = (idx_bytes + 63u) & ~static_cast<std::size_t>(63u);
  const std::size_t out_bytes = static_cast<std::size_t>(n_dev) * sizeof(SpecialStarStatePOD);
  pf.stg = std::make_unique<enzo::device_pool::ScopedStagingBuffer>(idx_aligned + out_bytes);
  if (!LaunchGatherSpecialStarStatesAsync(
          pf.dev_slots.data(), n_dev, rank_ndim_, num_attrs_,
          (rank_ndim_ > 0) ? d_pos_[0] : nullptr, (rank_ndim_ > 1) ? d_pos_[1] : nullptr,
          (rank_ndim_ > 2) ? d_pos_[2] : nullptr, (rank_ndim_ > 0) ? d_vel_[0] : nullptr,
          (rank_ndim_ > 1) ? d_vel_[1] : nullptr, (rank_ndim_ > 2) ? d_vel_[2] : nullptr, d_mass_,
          (num_attrs_ > 0) ? d_attr_[0] : nullptr, (num_attrs_ > 1) ? d_attr_[1] : nullptr,
          (num_attrs_ > 2) ? d_attr_[2] : nullptr, pf.stg->device(), pf.stg->host(), idx_aligned)) {
    pf.clear();
    return;
  }
  pf.layout_epoch = grid_layout_epoch_;
  pf.launch_sync_epoch = enzo::graph::current_sync_epoch();
  pf.idx_aligned = idx_aligned;
  pf.valid = true;
#else
  (void)slots;
  (void)count;
#endif
}

// ============================================================================
// mirror_update_special
//
// Purpose:
//   Synchronizes host-side special-particle mutations (positions, velocities,
//   code mass, particle type, and up to 3 attributes) back into the particle's
//   CSR store slot and queues a coalesced device patch when the owning level
//   resides on a discrete GPU.
//
// Coherency & Race-Free Invariant:
//   Skips memory traffic completely when the host shadow already matches the
//   incoming state. On discrete-device-only levels, fetches any omitted fields
//   (nullptr args) via point D2H reads before overwriting the patch so partial
//   updates never zero untouched channels. Pending patches are coalesced
//   in-place per slot via pending_mirror_slot_idx_ so concurrent GPU threads
//   never race on the same slot during flush. Acquires residency_mtx_.
//
// Algorithm Steps:
//   Step 1: Locate slot via special_id_to_slot_ (or read-only hint_grid scan).
//   Step 2: Short-circuit no-op updates or pull omitted fields from device.
//   Step 3: Update host shadow slot values and refresh special-ID index entry.
//   Step 4: Queue or coalesce a PendingMirrorPatchPOD when discrete-resident.
// ============================================================================
bool RankParticleStore::mirror_update_special(PINT identifier, grid *hint_grid, const Coord pos[3],
                                              const Real vel[3], Real code_mass, int ptype,
                                              const Real attrs[3]) {
  // Step 1: Resolve target slot in O(1), falling back to hint_grid scan on hash miss.
  std::lock_guard<std::mutex> lock(residency_mtx_);
  if (!initialized_) {
    return false;
  }
  star_gather_prefetch().clear();
  int slot = find_special_slot(identifier);
  if (slot < 0 && hint_grid != nullptr && hint_grid->IsStoreBackedParticleSlice()) {
    const int gidx = hint_grid->GetParticleStoreLocalGridIdx();
    if (gidx >= 0 && gidx < num_local_grids_) {
      const int lvl = grid_geom_[static_cast<std::size_t>(gidx)].level;
      require_level_on_host_locked(lvl, enzo::target::AccessMode::kReadOnly);
      const int b = grid_offsets_[static_cast<std::size_t>(gidx)];
      const int e = grid_offsets_[static_cast<std::size_t>(gidx + 1)];
      for (int s = b; s < e; ++s) {
        if (h_type_[s] != kDeletedParticleType && h_id_[s] == identifier) {
          slot = s;
          break;
        }
      }
    }
  }
  if (slot < 0 || slot >= num_particles_) {
    return false;
  }

  const int lvl = static_cast<int>(h_level_[slot]);
  const enzo::target::Residency res = level_residency_[lvl];
  const int na = std::min(3, num_attrs_);

  // Check cached host values when host is valid to skip no-op mirrors with zero memory traffic.
  if (is_host_valid_state(res)) {
    bool changed = (h_mass_[slot] != code_mass) || (h_type_[slot] != ptype);
    for (int a = 0; a < na && !changed; ++a) {
      if (attrs != nullptr && h_attr_[a][slot] != attrs[a]) {
        changed = true;
      }
    }
    for (int d = 0; d < rank_ndim_ && !changed; ++d) {
      if ((pos != nullptr && h_pos_[d][slot] != pos[d]) ||
          (vel != nullptr && h_vel_[d][slot] != vel[d])) {
        changed = true;
      }
    }
    if (!changed) {
      register_special_slot(identifier, slot, ptype);
      return true;
    }
  } else if (is_device_valid_state(res) && enzo::target::gpu_active() &&
             !enzo::target::unified_memory_compiled() &&
             (pos == nullptr || vel == nullptr || (attrs == nullptr && na > 0))) {
    // Preserve un-overridden fields when device-only and caller omitted pos/vel/attrs.
    flush_pending_device_mirrors_locked();
    const auto grp = enzo::target::FieldGroupIndex::kParticles;
    for (int d = 0; d < rank_ndim_; ++d) {
      if (pos == nullptr) {
        enzo::device_pool::memcpy_d2h(&h_pos_[d][slot], d_pos_[d] + slot, sizeof(Coord), lvl, grp);
      }
      if (vel == nullptr) {
        enzo::device_pool::memcpy_d2h(&h_vel_[d][slot], d_vel_[d] + slot, sizeof(Real), lvl, grp);
      }
    }
    if (attrs == nullptr) {
      for (int a = 0; a < na; ++a) {
        enzo::device_pool::memcpy_d2h(&h_attr_[a][slot], d_attr_[a] + slot, sizeof(Real), lvl, grp);
      }
    }
  }

  // Update host shadow slot unconditionally.
  for (int d = 0; d < rank_ndim_; ++d) {
    if (pos != nullptr) {
      h_pos_[d][slot] = pos[d];
    }
    if (vel != nullptr) {
      h_vel_[d][slot] = vel[d];
    }
  }
  h_mass_[slot] = code_mass;
  h_type_[slot] = ptype;
  if (host_non_dm_slots_valid_ && ptype != PARTICLE_TYPE_DARK_MATTER) {
    if (std::find(host_non_dm_slots_.begin(), host_non_dm_slots_.end(), slot) ==
        host_non_dm_slots_.end()) {
      if (host_non_dm_slots_.size() < 8192u) {
        host_non_dm_slots_.push_back(slot);
      } else {
        host_non_dm_slots_.clear();
        host_non_dm_slots_valid_ = false;
      }
    }
  }
  for (int a = 0; a < na; ++a) {
    if (attrs != nullptr) {
      h_attr_[a][slot] = attrs[a];
    }
  }
  register_special_slot(identifier, slot, ptype);

  // If this level is currently device-resident on a discrete GPU, queue a compact 64-byte patch
  // (coalesced in-place per slot so no two GPU threads race on the same slot).
  if (enzo::target::gpu_active() && !enzo::target::unified_memory_compiled() &&
      is_device_valid_state(res)) {
    PendingMirrorPatchPOD patch{};
    patch.slot = slot;
    patch.type = ptype;
    patch.mass = code_mass;
    for (int d = 0; d < 3; ++d) {
      patch.pos[d] = (d < rank_ndim_) ? h_pos_[d][slot] : Coord(0);
      patch.vel[d] = (d < rank_ndim_) ? h_vel_[d][slot] : Real(0);
    }
    for (int a = 0; a < 3; ++a) {
      patch.attr[a] = (a < na) ? h_attr_[a][slot] : Real(0);
    }
    auto it = pending_mirror_slot_idx_.find(slot);
    if (it != pending_mirror_slot_idx_.end()) {
      pending_device_mirrors_[it->second] = patch;
    } else {
      pending_mirror_slot_idx_.emplace(slot, pending_device_mirrors_.size());
      pending_device_mirrors_.push_back(patch);
    }
  }
  return true;
}

void RankParticleStore::flush_pending_device_mirrors() {
  std::lock_guard<std::mutex> lock(residency_mtx_);
  flush_pending_device_mirrors_locked();
}

// Applies all coalesced PendingMirrorPatchPOD entries to discrete-device SoA slabs via
// ApplyPendingMirrorPatchesDevice and clears the pending queue and slot lookup map.
// Caller must hold residency_mtx_.
void RankParticleStore::flush_pending_device_mirrors_locked() {
  if (pending_device_mirrors_.empty()) {
    pending_mirror_slot_idx_.clear();
    return;
  }
  if (enzo::target::gpu_active() && !enzo::target::unified_memory_compiled() && dev_capacity_ > 0) {
    ApplyPendingMirrorPatchesDevice(
        pending_device_mirrors_.data(), static_cast<int>(pending_device_mirrors_.size()),
        rank_ndim_, num_attrs_, d_pos_[0], (rank_ndim_ > 1) ? d_pos_[1] : nullptr,
        (rank_ndim_ > 2) ? d_pos_[2] : nullptr, d_vel_[0], (rank_ndim_ > 1) ? d_vel_[1] : nullptr,
        (rank_ndim_ > 2) ? d_vel_[2] : nullptr, d_mass_, d_type_,
        (num_attrs_ > 0) ? d_attr_[0] : nullptr, (num_attrs_ > 1) ? d_attr_[1] : nullptr,
        (num_attrs_ > 2) ? d_attr_[2] : nullptr);
  }
  pending_device_mirrors_.clear();
  pending_mirror_slot_idx_.clear();
}

// ============================================================================
// Single-File-Per-Output Deleted-Particle HDF5 Archive (<name>.deleted_particles)
// ============================================================================

int RankParticleStore::write_and_clear_deleted_particles(const char *output_basename,
                                                         const TopGridData &meta_data) {
  // Step 1: Reduce global record count across MPI ranks and update output-time bracket.
  if (output_basename == nullptr || output_basename[0] == '\0') {
    return SUCCESS;
  }

  const std::int64_t local_n64 = static_cast<std::int64_t>(deleted_ledger_.size());
  std::int64_t global_n64 = local_n64;
#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    MPI_Allreduce(&local_n64, &global_n64, 1, enzo::mpi_type<std::int64_t>(), MPI_SUM,
                  MPI_COMM_WORLD);
  }
#endif
  if (local_n64 > static_cast<std::int64_t>(std::numeric_limits<int>::max()) ||
      global_n64 > static_cast<std::int64_t>(std::numeric_limits<int>::max())) {
    ENZO_VFAIL(
        "RankParticleStore: deleted-particle count ({}) exceeds single-output MPI_Gatherv limit.\n",
        global_n64);
  }
  const int global_n = static_cast<int>(global_n64);

  const Coord prev_out_time = has_prev_deleted_output_time_ ? prev_deleted_output_time_ : Coord(0);
  prev_deleted_output_time_ = meta_data.Time;
  has_prev_deleted_output_time_ = true;

  if (global_n <= 0) {
    deleted_ledger_.clear();
    return SUCCESS;
  }

  // Step 2: Gather records to ROOT_PROCESSOR and clear local ledgers unconditionally.
  std::vector<DeletedParticleRecordPOD> gathered;
  GatherPodRecordsToRoot(deleted_ledger_, global_n64, gathered);
  deleted_ledger_.clear();

  int root_ok = 1;
  if (MyProcessorNumber == ROOT_PROCESSOR) {
    std::sort(gathered.begin(), gathered.end(),
              [](const DeletedParticleRecordPOD &a, const DeletedParticleRecordPOD &b) {
                if (a.death_time != b.death_time) {
                  return a.death_time < b.death_time;
                }
                return a.id < b.id;
              });

    // Step 3: Open archive, evaluate CGS unit conversions, and write metadata attributes.
    const std::string filename = std::string(output_basename) + ".deleted_particles";
    const hid_t fid = H5Fcreate(filename.c_str(), H5F_ACC_TRUNC, H5P_DEFAULT, H5P_DEFAULT);
    if (fid < 0) {
      root_ok = 0;
    } else {
      Real dens_u = 1.0, len_u = 1.0, temp_u = 1.0, time_u = 1.0, vel_u = 1.0;
      GetUnits(&dens_u, &len_u, &temp_u, &time_u, &vel_u, meta_data.Time);
      FLOAT redshift = FLOAT(0), a = FLOAT(1), dadt = FLOAT(0);
      if (ComovingCoordinates) {
        CosmologyComputeExpansionFactor(meta_data.Time, &a, &dadt);
        redshift = (FLOAT(1) + InitialRedshift) / a - FLOAT(1);
      }

      const PINT n_del64 = static_cast<PINT>(gathered.size());
      const Coord cur_time = meta_data.Time;
      // Note: h5utilities functions return 0 on success and non-zero (1) on HDF5 error.
      if (writeScalarAttribute(fid, enzo::hdf5_mem_type<PINT>(), "NumberOfDeletedParticles",
                               &n_del64) != 0 ||
          writeScalarAttribute(fid, enzo::hdf5_mem_type<Coord>(), "PreviousOutputTime",
                               &prev_out_time) != 0 ||
          writeScalarAttribute(fid, enzo::hdf5_mem_type<Coord>(), "CurrentTime", &cur_time) != 0 ||
          writeScalarAttribute(fid, enzo::hdf5_mem_type<Coord>(), "Redshift", &redshift) != 0 ||
          writeScalarAttribute(fid, enzo::hdf5_mem_type<Real>(), "DensityUnits", &dens_u) != 0 ||
          writeScalarAttribute(fid, enzo::hdf5_mem_type<Real>(), "LengthUnits", &len_u) != 0 ||
          writeScalarAttribute(fid, enzo::hdf5_mem_type<Real>(), "TimeUnits", &time_u) != 0 ||
          writeScalarAttribute(fid, enzo::hdf5_mem_type<Real>(), "VelocityUnits", &vel_u) != 0 ||
          writeStringAttribute(
              fid, "ReasonLegend",
              "1=MergedPreBirth,2=SuppressedBinaryCandidate,3=MergedMBH,4=MergedSink,"
              "5=PairInstabilitySN,6=SmartStarDeath,7=ParticleSplitParent,8=ExplicitRemoval,"
              "9=TypeIaSN") != 0 ||
          writeStringAttribute(fid, "ParticleTypeLegend",
                               "Standard particles record PARTICLE_TYPE_*; ActiveParticles record "
                               "-(1000 + enabled_active_particle_id)") != 0) {
        root_ok = 0;
      }

      // Step 4: Transpose AoS records into per-field SoA vectors for HDF5 dataset writes.
      const std::size_t n = gathered.size();
      const hsize_t hn = static_cast<hsize_t>(n);
      std::vector<PINT> col_id(n), col_merged(n);
      std::vector<std::int32_t> col_type(n), col_lvl(n), col_cyc(n);
      std::vector<std::uint8_t> col_reason(n);
      std::vector<Coord> col_birth(n), col_death(n), col_px(n), col_py(n), col_pz(n);
      std::vector<Real> col_msun(n), col_pmass(n), col_life(n), col_met(n), col_vx(n), col_vy(n),
          col_vz(n);

      for (std::size_t i = 0; i < n; ++i) {
        const DeletedParticleRecordPOD &r = gathered[i];
        col_id[i] = r.id;
        col_merged[i] = r.merged_into_id;
        col_type[i] = r.particle_type;
        col_reason[i] = r.reason;
        col_birth[i] = r.birth_time;
        col_death[i] = r.death_time;
        col_msun[i] = r.stellar_mass_msun;
        col_pmass[i] = r.particle_mass;
        col_life[i] = r.lifetime;
        col_met[i] = r.metallicity;
        col_px[i] = r.pos[0];
        col_py[i] = r.pos[1];
        col_pz[i] = r.pos[2];
        col_vx[i] = r.vel[0];
        col_vy[i] = r.vel[1];
        col_vz[i] = r.vel[2];
        col_lvl[i] = r.death_level;
        col_cyc[i] = r.death_cycle;
      }

      // Step 5: Write all archive columns and close the file handle on ROOT_PROCESSOR.
      if (write_1d_hdf5_dataset(fid, "particle_index", enzo::hdf5_file_type<PINT>(),
                                enzo::hdf5_mem_type<PINT>(), hn, col_id.data()) == FAIL ||
          write_1d_hdf5_dataset(fid, "merged_into_id", enzo::hdf5_file_type<PINT>(),
                                enzo::hdf5_mem_type<PINT>(), hn, col_merged.data()) == FAIL ||
          write_1d_hdf5_dataset(fid, "particle_type", enzo::hdf5_file_type<std::int32_t>(),
                                enzo::hdf5_mem_type<std::int32_t>(), hn, col_type.data()) == FAIL ||
          write_1d_hdf5_dataset(fid, "deletion_reason", H5T_STD_U8LE, H5T_NATIVE_UINT8, hn,
                                col_reason.data()) == FAIL ||
          write_1d_hdf5_dataset(fid, "birth_time", enzo::hdf5_file_type<Coord>(),
                                enzo::hdf5_mem_type<Coord>(), hn, col_birth.data()) == FAIL ||
          write_1d_hdf5_dataset(fid, "death_time", enzo::hdf5_file_type<Coord>(),
                                enzo::hdf5_mem_type<Coord>(), hn, col_death.data()) == FAIL ||
          write_1d_hdf5_dataset(fid, "stellar_mass_msun", enzo::hdf5_file_type<Real>(),
                                enzo::hdf5_mem_type<Real>(), hn, col_msun.data()) == FAIL ||
          write_1d_hdf5_dataset(fid, "particle_mass", enzo::hdf5_file_type<Real>(),
                                enzo::hdf5_mem_type<Real>(), hn, col_pmass.data()) == FAIL ||
          write_1d_hdf5_dataset(fid, "lifetime", enzo::hdf5_file_type<Real>(),
                                enzo::hdf5_mem_type<Real>(), hn, col_life.data()) == FAIL ||
          write_1d_hdf5_dataset(fid, "metallicity", enzo::hdf5_file_type<Real>(),
                                enzo::hdf5_mem_type<Real>(), hn, col_met.data()) == FAIL ||
          // Write code-unit particle kinematics and death-site metadata columns.
          write_1d_hdf5_dataset(fid, "particle_position_x", enzo::hdf5_file_type<Coord>(),
                                enzo::hdf5_mem_type<Coord>(), hn, col_px.data()) == FAIL ||
          write_1d_hdf5_dataset(fid, "particle_position_y", enzo::hdf5_file_type<Coord>(),
                                enzo::hdf5_mem_type<Coord>(), hn, col_py.data()) == FAIL ||
          write_1d_hdf5_dataset(fid, "particle_position_z", enzo::hdf5_file_type<Coord>(),
                                enzo::hdf5_mem_type<Coord>(), hn, col_pz.data()) == FAIL ||
          write_1d_hdf5_dataset(fid, "particle_velocity_x", enzo::hdf5_file_type<Real>(),
                                enzo::hdf5_mem_type<Real>(), hn, col_vx.data()) == FAIL ||
          write_1d_hdf5_dataset(fid, "particle_velocity_y", enzo::hdf5_file_type<Real>(),
                                enzo::hdf5_mem_type<Real>(), hn, col_vy.data()) == FAIL ||
          write_1d_hdf5_dataset(fid, "particle_velocity_z", enzo::hdf5_file_type<Real>(),
                                enzo::hdf5_mem_type<Real>(), hn, col_vz.data()) == FAIL ||
          write_1d_hdf5_dataset(fid, "death_level", enzo::hdf5_file_type<std::int32_t>(),
                                enzo::hdf5_mem_type<std::int32_t>(), hn, col_lvl.data()) == FAIL ||
          write_1d_hdf5_dataset(fid, "death_cycle", enzo::hdf5_file_type<std::int32_t>(),
                                enzo::hdf5_mem_type<std::int32_t>(), hn, col_cyc.data()) == FAIL) {
        root_ok = 0;
      }
      H5Fclose(fid);
    }
  }

// Step 6: Broadcast ROOT_PROCESSOR I/O status so every rank exits consistently.
#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    MPI_Bcast(&root_ok, 1, MPI_INT, ROOT_PROCESSOR, MPI_COMM_WORLD);
  }
#endif
  if (root_ok == 0) {
    ENZO_VFAIL("RankParticleStore: failed writing {}.deleted_particles.\n", output_basename);
  }
  return SUCCESS;
}

// ============================================================================
// Opt-In ParticleIOFormat = 1 (/RankParticles Contiguous Write & M->N Read)
// ============================================================================

void RankParticleStore::remember_grid_input_source(const grid *g, int global_grid_id,
                                                   const char *data_filename) {
  if (g == nullptr || data_filename == nullptr || data_filename[0] == '\0') {
    return;
  }
  grid_input_sources_[g] = GridInputSource{global_grid_id, std::string(data_filename)};
}

void RankParticleStore::clear_grid_input_sources() noexcept {
  grid_input_sources_.clear();
}

// ============================================================================
// write_rank_particles_hdf5
//
// Purpose:
//   Writes all particles owned by MyProcessorNumber as a contiguous
//   /RankParticles HDF5 group (ParticleIOFormat = 1) inside the rank's output
//   file, indexed by global 1-based pre-order GridID and CSR offsets.
//
// Periodicity & Layout Invariant:
//   Uses pre-order traversal matching .hierarchy GridID numbering even when
//   TempTopGrid combines unpartitioned root grids on ROOT_PROCESSOR. Wraps
//   periodic particle coordinates only when CheckpointRestart == FALSE so
//   checkpoint restarts keep unwrapped positions. Writes zero-copy directly
//   from store slabs when slices match contiguous ownership; otherwise packs
//   into pooled scratch buffers.
//
// Algorithm Steps:
//   Step 1: Collect hierarchy pre-order (entry, GridID) pairs.
//   Step 2: Ensure owned grids are host-valid, sort particles, and build CSR.
//   Step 3: Create /RankParticles group, write header attributes and offsets.
//   Step 4: Write particle arrays zero-copy directly from RankParticleStore.
//   Step 5: Otherwise pack standalone/TempTopGrid arrays via scratch and write.
// ============================================================================
int RankParticleStore::write_rank_particles_hdf5(std::int64_t hdf5_file_id,
                                                 HierarchyEntry *top_grid) {
  // Step 1: Collect global pre-order GridID sequence matching .hierarchy output order.
  const hid_t file_id = static_cast<hid_t>(hdf5_file_id);
  if (file_id < 0 || top_grid == nullptr) {
    return FAIL;
  }

  // Note: TempTopGrid may combine unpartitioned top-level data on ROOT_PROCESSOR when
  // ParallelRootGridIO == FALSE; collect all local grids in global pre-order GridID traversal
  // so /RankParticles matches the exact hierarchy GridID numbering written to .hierarchy.
  std::vector<std::pair<HierarchyEntry *, int>> all_entries;
  int gid_counter = 1;
  collect_hierarchy_preorder(top_grid, gid_counter, all_entries);

  std::vector<int> global_ids;
  std::vector<int> offsets;
  std::vector<grid *> owned_grids;
  offsets.push_back(0);

  bool can_write_direct_from_store = initialized_;
  int total_np = 0;
  int rank_dim = initialized_ ? rank_ndim_ : MAX_DIMENSION;
  const int nattr = NumberOfParticleAttributes;

  // Step 2: Sync owned grids to host, sort particles per output policy, and build offsets.
  for (const auto &[entry, gid] : all_entries) {
    grid *g = entry->GridData;
    if (g == nullptr) {
      continue;
    }
    rank_dim = g->GetGridRank();
    if (g->ReturnProcessorNumber() != MyProcessorNumber) {
      continue;
    }
    g->RequireOnHost(enzo::target::kParticles, enzo::target::AccessMode::kReadWrite);
    const int np = std::max(0, g->ReturnNumberOfParticles());
    if (np > 0) {
      if (OutputParticleTypeGrouping) {
        g->SortParticlesByType();
      } else {
        g->SortParticlesByNumber();
      }
    }
    if (!g->IsStoreBackedParticleSlice() || g->GetParticleSliceBegin() != total_np) {
      can_write_direct_from_store = false;
    }
    global_ids.push_back(gid);
    owned_grids.push_back(g);
    total_np += np;
    offsets.push_back(total_np);
  }

  // Step 3: Create /RankParticles group and write scalar attributes plus GridID table.
  const hid_t grp = H5Gcreate(file_id, "RankParticles", 0);
  if (grp < 0) {
    return FAIL;
  }

  const int n_local_grids = static_cast<int>(owned_grids.size());
  if (writeScalarAttribute(grp, enzo::hdf5_mem_type<int>(), "NumParticles", &total_np) != 0 ||
      writeScalarAttribute(grp, enzo::hdf5_mem_type<int>(), "NumLocalGrids", &n_local_grids) != 0 ||
      writeScalarAttribute(grp, enzo::hdf5_mem_type<int>(), "GridRank", &rank_dim) != 0 ||
      writeScalarAttribute(grp, enzo::hdf5_mem_type<int>(), "NumParticleAttributes", &nattr) != 0 ||
      writeScalarAttribute(grp, enzo::hdf5_mem_type<int>(), "ParticleTypeInFile",
                           &ParticleTypeInFile) != 0) {
    H5Gclose(grp);
    return FAIL;
  }

  const hsize_t hg = static_cast<hsize_t>(n_local_grids);
  const hsize_t hgo = static_cast<hsize_t>(offsets.size());
  const hsize_t hnp = static_cast<hsize_t>(total_np);

  int rc = SUCCESS;
  if (write_1d_hdf5_dataset(grp, "grid_global_id", enzo::hdf5_file_type<int>(),
                            enzo::hdf5_mem_type<int>(), hg,
                            global_ids.empty() ? nullptr : global_ids.data()) == FAIL ||
      write_1d_hdf5_dataset(grp, "grid_particle_offsets", enzo::hdf5_file_type<int>(),
                            enzo::hdf5_mem_type<int>(), hgo, offsets.data()) == FAIL) {
    H5Gclose(grp);
    return FAIL;
  }

  // Step 4: Fast zero-copy write directly from contiguous RankParticleStore host slabs.
  if (can_write_direct_from_store && total_np == num_particles_) {
    enzo::ScratchScope pos_scratch;
    for (int d = 0; d < rank_dim && rc == SUCCESS; ++d) {
      const bool wrap_dim = (CheckpointRestart == FALSE) && IsDomainPeriodicAxis(d);
      const Coord *pos_out = enzo::io::PreparePeriodicParticlePositionsForOutput(
          h_pos_[d], total_np, wrap_dim, DomainLeftEdge[d], DomainRightEdge[d], pos_scratch);
      rc = write_1d_hdf5_dataset(grp, kParticlePosLabels[d], enzo::hdf5_file_type<Coord>(),
                                 enzo::hdf5_mem_type<Coord>(), hnp, pos_out);
    }
    for (int d = 0; d < rank_dim && rc == SUCCESS; ++d) {
      rc = write_1d_hdf5_dataset(grp, kParticleVelLabels[d], enzo::hdf5_file_type<Real>(),
                                 enzo::hdf5_mem_type<Real>(), hnp, h_vel_[d]);
    }
    if (rc == SUCCESS) {
      rc = write_1d_hdf5_dataset(grp, "particle_mass", enzo::hdf5_file_type<Real>(),
                                 enzo::hdf5_mem_type<Real>(), hnp, h_mass_);
    }
    if (rc == SUCCESS) {
      rc = write_1d_hdf5_dataset(grp, "particle_index", enzo::hdf5_file_type<PINT>(),
                                 enzo::hdf5_mem_type<PINT>(), hnp, h_id_);
    }
    if (rc == SUCCESS && ParticleTypeInFile == TRUE) {
      rc = write_1d_hdf5_dataset(grp, "particle_type", enzo::hdf5_file_type<int>(),
                                 enzo::hdf5_mem_type<int>(), hnp, h_type_);
    }
    for (int a = 0; a < nattr && rc == SUCCESS; ++a) {
      rc = write_1d_hdf5_dataset(grp, kParticleAttrLabels[a], enzo::hdf5_file_type<Real>(),
                                 enzo::hdf5_mem_type<Real>(), hnp, h_attr_[a]);
    }
  } else {
    // Fallback pack when TempTopGrid assembled a combined root grid outside RankParticleStore.
    enzo::ScratchScope scratch;
    const std::size_t sz = static_cast<std::size_t>(std::max(total_np, 1));
    Coord *cbuf = scratch.alloc<Coord>(sz);
    Real *rbuf = scratch.alloc<Real>(sz);
    PINT *pbuf = scratch.alloc<PINT>(sz);
    int *ibuf = scratch.alloc<int>(sz);

    auto pack_and_write = [&](auto *buf, const char *dset_name, hid_t ftype, hid_t mtype,
                              auto getter) -> int {
      using ElemT = std::remove_pointer_t<decltype(buf)>;
      std::size_t off = 0;
      for (grid *g : owned_grids) {
        const int np = g->ReturnNumberOfParticles();
        if (np > 0) {
          const ElemT *src = getter(g);
          const std::size_t bytes = static_cast<std::size_t>(np) * sizeof(ElemT);
          if (src != nullptr) {
            std::memcpy(buf + off, src, bytes);
          } else {
            std::memset(buf + off, 0, bytes);
          }
          off += static_cast<std::size_t>(np);
        }
      }
      return write_1d_hdf5_dataset(grp, dset_name, ftype, mtype, hnp,
                                   (total_np > 0) ? buf : nullptr);
    };

    // Pack and write positions (wrapping periodic axes unless checkpointing).
    for (int d = 0; d < rank_dim && rc == SUCCESS; ++d) {
      std::size_t off = 0;
      const bool wrap_dim = (CheckpointRestart == FALSE) && IsDomainPeriodicAxis(d);
      for (grid *g : owned_grids) {
        const int np = g->ReturnNumberOfParticles();
        if (np > 0) {
          const Coord *src = g->GetParticlePositionHost(d);
          if (src != nullptr) {
            if (wrap_dim) {
              for (int i = 0; i < np; ++i) {
                cbuf[off + static_cast<std::size_t>(i)] = enzo::io::WrapPeriodicParticleCoord(
                    src[i], DomainLeftEdge[d], DomainRightEdge[d]);
              }
            } else {
              std::memcpy(cbuf + off, src, static_cast<std::size_t>(np) * sizeof(Coord));
            }
          } else {
            std::memset(cbuf + off, 0, static_cast<std::size_t>(np) * sizeof(Coord));
          }
          off += static_cast<std::size_t>(np);
        }
      }
      rc =
          write_1d_hdf5_dataset(grp, kParticlePosLabels[d], enzo::hdf5_file_type<Coord>(),
                                enzo::hdf5_mem_type<Coord>(), hnp, (total_np > 0) ? cbuf : nullptr);
    }
    // Pack and write velocity, mass, 64-bit ID, optional type, and attribute channels.
    for (int d = 0; d < rank_dim && rc == SUCCESS; ++d) {
      rc = pack_and_write(rbuf, kParticleVelLabels[d], enzo::hdf5_file_type<Real>(),
                          enzo::hdf5_mem_type<Real>(),
                          [d](grid *g) { return g->GetParticleVelocityHost(d); });
    }
    if (rc == SUCCESS) {
      rc = pack_and_write(rbuf, "particle_mass", enzo::hdf5_file_type<Real>(),
                          enzo::hdf5_mem_type<Real>(),
                          [](grid *g) { return g->GetParticleMassHost(); });
    }
    if (rc == SUCCESS) {
      rc = pack_and_write(pbuf, "particle_index", enzo::hdf5_file_type<PINT>(),
                          enzo::hdf5_mem_type<PINT>(),
                          [](grid *g) { return g->GetParticleNumberHost(); });
    }
    if (rc == SUCCESS && ParticleTypeInFile == TRUE) {
      rc = pack_and_write(ibuf, "particle_type", enzo::hdf5_file_type<int>(),
                          enzo::hdf5_mem_type<int>(),
                          [](grid *g) { return g->GetParticleTypeHost(); });
    }
    for (int a = 0; a < nattr && rc == SUCCESS; ++a) {
      rc = pack_and_write(rbuf, kParticleAttrLabels[a], enzo::hdf5_file_type<Real>(),
                          enzo::hdf5_mem_type<Real>(),
                          [a](grid *g) { return g->GetParticleAttributeHost(a); });
    }
  }

  H5Gclose(grp);
  return rc;
}

// ============================================================================
// read_rank_particles_hdf5_if_present
//
// Purpose:
//   Restores local (MyProcessorNumber) particle data directly into contiguous
//   RankParticleStore CSR slabs from /RankParticles HDF5 groups recorded during
//   hierarchy parsing, supporting arbitrary M->N MPI rank restarts.
//
// I/O & Residency Invariant:
//   Pre-allocates host CSR slabs once from .hierarchy particle counts, then
//   coalesces adjacent source offsets per .cpuSSSS file via
//   CoalesceRankParticleHyperslabSpans to minimize HDF5 hyperslab calls.
//   Contiguous destination runs read zero-copy directly into h_* slabs;
//   non-contiguous runs scatter from pooled scratch buffers. Relocated restart
//   directories are resolved via resolve_sibling_cpu_path.
//
// Algorithm Steps:
//   Step 1: Build temporary LevelArray and size exact host CSR capacity once.
//   Step 2: Populate grid geometry, ancestor chains, and per-file read targets.
//   Step 3: Open each source .cpuSSSS /RankParticles group and validate offsets.
//   Step 4: Map target GridIDs to source slices and coalesce hyperslab spans.
//   Step 5: Probe optional particle_type and attribute datasets in the file.
//   Step 6: Read coalesced spans (zero-copy or scratch scatter) into host slabs.
//   Step 7: Clear sources, rebuild special-ID index, and bind local grid views.
//   Step 8: Infer particle types via grid->ReturnParticleType when omitted.
// ============================================================================
int RankParticleStore::read_rank_particles_hdf5_if_present(HierarchyEntry *top_grid,
                                                           TopGridData &meta_data,
                                                           const char *restart_name) {
  // Step 1: Parse restart directory prefix and build temporary LevelArray.
  if (top_grid == nullptr || grid_input_sources_.empty()) {
    return SUCCESS;
  }

  std::string restart_dir_prefix;
  if (restart_name != nullptr && restart_name[0] != '\0') {
    const std::string rstr(restart_name);
    const std::size_t slash_pos = rstr.rfind('/');
    if (slash_pos != std::string::npos) {
      restart_dir_prefix = rstr.substr(0, slash_pos);
    }
  }

  // Build temporary LevelArray to size exact CSR slices in level-major order.
  LevelHierarchyEntry *temp_levels[MAX_DEPTH_OF_HIERARCHY];
  for (int l = 0; l < MAX_DEPTH_OF_HIERARCHY; ++l) {
    temp_levels[l] = nullptr;
  }
  AddLevel(temp_levels, top_grid, 0);

  auto free_temp_levels = [&]() {
    for (int l = 0; l < MAX_DEPTH_OF_HIERARCHY; ++l) {
      while (temp_levels[l] != nullptr) {
        LevelHierarchyEntry *next = temp_levels[l]->NextGridThisLevel;
        delete temp_levels[l];
        temp_levels[l] = next;
      }
    }
  };

  initialize(meta_data.TopGridRank, NumberOfParticleAttributes);

  // Group deferred local grids by their source .cpuSSSS filename.
  struct LocalReadTarget {
    grid *g;
    int local_grid_idx;
    int global_grid_id;
    int dst_begin;
    int count;
  };
  std::unordered_map<std::string, std::vector<LocalReadTarget>> by_file;

  // Pre-allocate RankParticleStore CSR slices directly from hierarchy NumberOfParticles counts!
  local_grids_.clear();
  grid_geom_.clear();
  grid_offsets_.clear();
  special_id_to_slot_.clear();

  std::int64_t total_np64 = 0;
  int total_local_grids = 0;
  for (int l = 0; l < MAX_DEPTH_OF_HIERARCHY; ++l) {
    for (LevelHierarchyEntry *le = temp_levels[l]; le != nullptr; le = le->NextGridThisLevel) {
      grid *g = le->GridData;
      if (g != nullptr && g->ReturnProcessorNumber() == MyProcessorNumber) {
        ++total_local_grids;
        total_np64 += std::max(0, g->ReturnNumberOfParticles());
      }
    }
  }
  if (total_np64 > static_cast<std::int64_t>(std::numeric_limits<int>::max() - 128)) {
    free_temp_levels();
    ENZO_VFAIL("RankParticleStore: restart rank particle count ({}) exceeds 32-bit index limit.\n",
               total_np64);
  }
  ensure_host_capacity(static_cast<int>(std::max<std::int64_t>(total_np64, 1)));

  std::unordered_map<const grid *, int> ptr_to_local;
  ptr_to_local.reserve(static_cast<std::size_t>(std::max(total_local_grids, 16)));
  grid_offsets_.push_back(0);
  int p_cursor = 0;
  int g_cursor = 0;

  // Step 2: Assign CSR slices, cache code-unit box geometry, and group reads by file.
  for (int l = 0; l < MAX_DEPTH_OF_HIERARCHY; ++l) {
    level_offsets_[l] = p_cursor;
    level_first_grid_[l] = g_cursor;
    for (LevelHierarchyEntry *le = temp_levels[l]; le != nullptr; le = le->NextGridThisLevel) {
      grid *g = le->GridData;
      if (g == nullptr || g->ReturnProcessorNumber() != MyProcessorNumber) {
        continue;
      }
      const int lidx = g_cursor++;
      const int cnt = std::max(0, g->ReturnNumberOfParticles());
      const int begin = p_cursor;
      local_grids_.push_back(g);
      ptr_to_local.emplace(g, lidx);

      // Cache code-unit box bounds, inv_dx = 1/dx, and local parent-ancestor indices.
      GridParticleGeomPOD geom{};
      for (int d = 0; d < 3; ++d) {
        if (d < rank_ndim_) {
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
      geom.global_grid_id = g->GetGridID();
      geom.level = l;
      for (int al = 0; al < MAX_DEPTH_OF_HIERARCHY; ++al) {
        geom.ancestor_local_idx[al] = -1;
      }
      geom.ancestor_local_idx[l] = lidx;
      if (le->GridHierarchyEntry != nullptr) {
        HierarchyEntry *anc = le->GridHierarchyEntry->ParentGrid;
        for (int al = l - 1; al >= 0 && anc != nullptr; --al, anc = anc->ParentGrid) {
          auto ait = ptr_to_local.find(anc->GridData);
          if (ait != ptr_to_local.end()) {
            geom.ancestor_local_idx[al] = ait->second;
          }
        }
      }
      grid_geom_.push_back(geom);

      for (int i = 0; i < cnt; ++i) {
        h_local_grid_idx_[begin + i] = lidx;
        h_level_[begin + i] = static_cast<std::int8_t>(l);
      }

      // Queue deferred /RankParticles read, or adopt any legacy per-grid HDF5 slab.
      auto sit = grid_input_sources_.find(g);
      if (cnt > 0 && sit != grid_input_sources_.end()) {
        by_file[sit->second.filename].push_back(
            LocalReadTarget{g, lidx, sit->second.global_grid_id, begin, cnt});
      } else if (cnt > 0) {
        // Already read via legacy per-grid HDF5 dataset: copy into store slice and release slab.
        const int ndim = std::min(rank_ndim_, MAX_DIMENSION);
        const int nattrs = std::min(num_attrs_, MAX_NUMBER_OF_PARTICLE_ATTRIBUTES);
        const std::size_t nsz = static_cast<std::size_t>(cnt);
        for (int d = 0; d < ndim; ++d) {
          std::memcpy(h_pos_[d] + begin, g->GetParticlePositionHost(d), nsz * sizeof(Coord));
          std::memcpy(h_vel_[d] + begin, g->GetParticleVelocityHost(d), nsz * sizeof(Real));
        }
        std::memcpy(h_mass_ + begin, g->GetParticleMassHost(), nsz * sizeof(Real));
        std::memcpy(h_id_ + begin, g->GetParticleNumberHost(), nsz * sizeof(PINT));
        std::memcpy(h_type_ + begin, g->GetParticleTypeHost(), nsz * sizeof(int));
        for (int a = 0; a < nattrs; ++a) {
          if (g->GetParticleAttributeHost(a) != nullptr) {
            std::memcpy(h_attr_[a] + begin, g->GetParticleAttributeHost(a), nsz * sizeof(Real));
          } else {
            std::memset(h_attr_[a] + begin, 0, nsz * sizeof(Real));
          }
        }
        g->ReleaseParticleSlab();
      }

      g->SetStoreGridLevel(l);
      p_cursor += cnt;
      grid_offsets_.push_back(p_cursor);
    }
    level_residency_[l] =
        (p_cursor > level_offsets_[l])
            ? (enzo::target::unified_memory_compiled() ? enzo::target::Residency::kBothValid
                                                       : enzo::target::Residency::kHostValid)
            : enzo::target::Residency::kUnallocated;
    ++level_kinematics_epoch_[l];
    ++level_layout_epoch_[l];
  }
  level_offsets_[MAX_DEPTH_OF_HIERARCHY] = p_cursor;
  level_first_grid_[MAX_DEPTH_OF_HIERARCHY] = g_cursor;
  num_particles_ = p_cursor;
  num_local_grids_ = g_cursor;
  ++grid_layout_epoch_;
  ++grid_topology_epoch_;

  // Read coalesced hyperslabs from each distinct source .cpuSSSS /RankParticles group.
  const char *dir_prefix_ptr = restart_dir_prefix.empty() ? nullptr : restart_dir_prefix.c_str();
  for (auto &[fname, targets] : by_file) {
    const std::string resolved = resolve_sibling_cpu_path(dir_prefix_ptr, fname);
    const hid_t fid = H5Fopen(resolved.c_str(), H5F_ACC_RDONLY, H5P_DEFAULT);
    if (fid < 0) {
      free_temp_levels();
      ENZO_VFAIL("RankParticleStore: failed opening {} for /RankParticles read.\n", resolved);
    }
    hid_t grp = -1;
    H5E_BEGIN_TRY {
      grp = H5Gopen(fid, "RankParticles");
    }
    H5E_END_TRY
    if (grp < 0) {
      H5Fclose(fid);
      free_temp_levels();
      ENZO_VFAIL("RankParticleStore: missing /RankParticles group in {}.\n", resolved);
    }

    // Validate /RankParticles header attributes and monotonic CSR offset array.
    int file_ngrids = -1;
    int file_np = -1;
    if (readAttribute(grp, enzo::hdf5_mem_type<int>(), "NumLocalGrids", &file_ngrids, false) != 0 ||
        readAttribute(grp, enzo::hdf5_mem_type<int>(), "NumParticles", &file_np, false) != 0 ||
        file_ngrids < 0 || file_np < 0) {
      H5Gclose(grp);
      H5Fclose(fid);
      free_temp_levels();
      ENZO_VFAIL("RankParticleStore: invalid /RankParticles header attributes in {}.\n", resolved);
    }

    std::vector<int> file_gids(static_cast<std::size_t>(std::max(file_ngrids, 0)));
    std::vector<int> file_offs(static_cast<std::size_t>(std::max(file_ngrids + 1, 1)), 0);
    if (file_ngrids > 0) {
      if (read_1d_hdf5_hyperslab(grp, "grid_global_id", enzo::hdf5_mem_type<int>(), 0,
                                 static_cast<hsize_t>(file_ngrids), file_gids.data()) == FAIL ||
          read_1d_hdf5_hyperslab(grp, "grid_particle_offsets", enzo::hdf5_mem_type<int>(), 0,
                                 static_cast<hsize_t>(file_ngrids + 1), file_offs.data()) == FAIL) {
        H5Gclose(grp);
        H5Fclose(fid);
        free_temp_levels();
        ENZO_VFAIL("RankParticleStore: failed reading grid offset table from {}.\n", resolved);
      }
      bool offs_valid =
          (file_offs[0] == 0 && file_offs[static_cast<std::size_t>(file_ngrids)] == file_np);
      for (int i = 0; i < file_ngrids && offs_valid; ++i) {
        if (file_offs[static_cast<std::size_t>(i)] < 0 ||
            file_offs[static_cast<std::size_t>(i)] > file_offs[static_cast<std::size_t>(i + 1)]) {
          offs_valid = false;
        }
      }
      if (!offs_valid) {
        H5Gclose(grp);
        H5Fclose(fid);
        free_temp_levels();
        ENZO_VFAIL("RankParticleStore: corrupt grid_particle_offsets in {}.\n", resolved);
      }
    }

    // Step 4: Index file GridIDs and build coalesced contiguous hyperslab read spans.
    std::unordered_map<int, std::pair<int, int>> gid_to_slice;
    gid_to_slice.reserve(static_cast<std::size_t>(std::max(file_ngrids, 8)));
    for (int i = 0; i < file_ngrids; ++i) {
      gid_to_slice.emplace(file_gids[static_cast<std::size_t>(i)],
                           std::make_pair(file_offs[static_cast<std::size_t>(i)],
                                          file_offs[static_cast<std::size_t>(i + 1)] -
                                              file_offs[static_cast<std::size_t>(i)]));
    }

    struct CoalescedSpan {
      hsize_t src_off;
      int dst_off;
      hsize_t count;
    };
    std::vector<RankParticleReadSlice> raw_slices;
    raw_slices.reserve(targets.size());
    for (const LocalReadTarget &t : targets) {
      auto it = gid_to_slice.find(t.global_grid_id);
      if (it == gid_to_slice.end() || it->second.second != t.count) {
        H5Gclose(grp);
        H5Fclose(fid);
        free_temp_levels();
        ENZO_VFAIL("RankParticleStore: GridID {} particle count mismatch in {}.\n",
                   t.global_grid_id, resolved);
      }
      raw_slices.push_back(RankParticleReadSlice{static_cast<std::uint64_t>(it->second.first),
                                                 t.dst_begin, static_cast<std::uint64_t>(t.count)});
    }

    // Merge adjacent source offsets into maximal HDF5 hyperslab read requests.
    const std::vector<CoalescedRankParticleHyperslab> spans =
        CoalesceRankParticleHyperslabSpans(raw_slices);

    // Step 5: Probe optional particle_type and attribute datasets once per source file.
    hid_t type_probe = -1;
    H5E_BEGIN_TRY {
      type_probe = H5Dopen(grp, "particle_type");
    }
    H5E_END_TRY
    const bool has_type_dset = (type_probe >= 0);
    if (has_type_dset) {
      H5Dclose(type_probe);
    }

    bool has_attr_dset[MAX_NUMBER_OF_PARTICLE_ATTRIBUTES] = {false};
    if (!AddParticleAttributes) {
      for (int a = 0; a < num_attrs_; ++a) {
        hid_t aprobe = -1;
        H5E_BEGIN_TRY {
          aprobe = H5Dopen(grp, kParticleAttrLabels[a]);
        }
        H5E_END_TRY
        if (aprobe >= 0) {
          has_attr_dset[a] = true;
          H5Dclose(aprobe);
        }
      }
    }

    // Helper reading one span zero-copy (contiguous dst) or via pooled scratch scatter.
    auto read_coalesced_channel = [&](const char *dset_name, hid_t mem_type, void *dst_base,
                                      std::size_t elem_bytes,
                                      const CoalescedRankParticleHyperslab &sp) -> int {
      if (sp.total_count == 0) {
        return SUCCESS;
      }
      if (sp.contiguous_dst) {
        return read_1d_hdf5_hyperslab(
            grp, dset_name, mem_type, static_cast<hsize_t>(sp.src_off),
            static_cast<hsize_t>(sp.total_count),
            static_cast<std::uint8_t *>(dst_base) +
                static_cast<std::size_t>(sp.contiguous_dst_off) * elem_bytes);
      }
      enzo::ScratchScope scratch;
      auto *tmp =
          scratch.alloc<std::uint8_t>(static_cast<std::size_t>(sp.total_count) * elem_bytes);
      if (read_1d_hdf5_hyperslab(grp, dset_name, mem_type, static_cast<hsize_t>(sp.src_off),
                                 static_cast<hsize_t>(sp.total_count), tmp) == FAIL) {
        return FAIL;
      }
      for (const RankParticleReadSlice &sub : sp.sub_slices) {
        const std::size_t rel_off = static_cast<std::size_t>(sub.src_off - sp.src_off) * elem_bytes;
        std::memcpy(static_cast<std::uint8_t *>(dst_base) +
                        static_cast<std::size_t>(sub.dst_off) * elem_bytes,
                    tmp + rel_off, static_cast<std::size_t>(sub.count) * elem_bytes);
      }
      return SUCCESS;
    };

    // Step 6: Execute coalesced hyperslab reads across kinematics, mass, ID, and attrs.
    for (const CoalescedRankParticleHyperslab &sp : spans) {
      for (int d = 0; d < rank_ndim_; ++d) {
        if (read_coalesced_channel(kParticlePosLabels[d], enzo::hdf5_mem_type<Coord>(), h_pos_[d],
                                   sizeof(Coord), sp) == FAIL ||
            read_coalesced_channel(kParticleVelLabels[d], enzo::hdf5_mem_type<Real>(), h_vel_[d],
                                   sizeof(Real), sp) == FAIL) {
          H5Gclose(grp);
          H5Fclose(fid);
          free_temp_levels();
          ENZO_VFAIL("RankParticleStore: failed reading kinematics from {}.\n", resolved);
        }
      }
      if (read_coalesced_channel("particle_mass", enzo::hdf5_mem_type<Real>(), h_mass_,
                                 sizeof(Real), sp) == FAIL ||
          read_coalesced_channel("particle_index", enzo::hdf5_mem_type<PINT>(), h_id_, sizeof(PINT),
                                 sp) == FAIL) {
        H5Gclose(grp);
        H5Fclose(fid);
        free_temp_levels();
        ENZO_VFAIL("RankParticleStore: failed reading mass/index from {}.\n", resolved);
      }
      // Read particle_type when present in file; otherwise default to dark matter.
      if (ParticleTypeInFile == TRUE && has_type_dset) {
        if (read_coalesced_channel("particle_type", enzo::hdf5_mem_type<int>(), h_type_,
                                   sizeof(int), sp) == FAIL) {
          H5Gclose(grp);
          H5Fclose(fid);
          free_temp_levels();
          ENZO_VFAIL("RankParticleStore: failed reading particle_type from {}.\n", resolved);
        }
      } else {
        for (const RankParticleReadSlice &sub : sp.sub_slices) {
          for (std::uint64_t i = 0; i < sub.count; ++i) {
            h_type_[sub.dst_off + static_cast<int>(i)] = PARTICLE_TYPE_DARK_MATTER;
          }
        }
      }
      // Read existing attribute datasets or zero-fill newly enabled attribute channels.
      for (int a = 0; a < num_attrs_; ++a) {
        if (!AddParticleAttributes && has_attr_dset[a]) {
          if (read_coalesced_channel(kParticleAttrLabels[a], enzo::hdf5_mem_type<Real>(),
                                     h_attr_[a], sizeof(Real), sp) == FAIL) {
            H5Gclose(grp);
            H5Fclose(fid);
            free_temp_levels();
            ENZO_VFAIL("RankParticleStore: failed reading attribute {} from {}.\n",
                       kParticleAttrLabels[a], resolved);
          }
        } else {
          for (const RankParticleReadSlice &sub : sp.sub_slices) {
            std::memset(h_attr_[a] + sub.dst_off, 0,
                        static_cast<std::size_t>(sub.count) * sizeof(Real));
          }
        }
      }
    }

    H5Gclose(grp);
    H5Fclose(fid);
  }

  // Step 7: Clear input source map, rebuild special-ID index, and bind grid views.
  grid_input_sources_.clear();
  rebuild_special_table_from_range(0, num_particles_);
  for (int g = 0; g < num_local_grids_; ++g) {
    bind_single_grid_view(g);
  }

  // Fallback type inference when ParticleTypeInFile == FALSE (uses bound grid->ReturnParticleType).
  if (ParticleTypeInFile != TRUE) {
    for (int g = 0; g < num_local_grids_; ++g) {
      grid *gp = local_grids_[static_cast<std::size_t>(g)];
      if (gp == nullptr) {
        continue;
      }
      const int b = grid_offsets_[static_cast<std::size_t>(g)];
      const int cnt = gp->ReturnNumberOfParticles();
      for (int i = 0; i < cnt; ++i) {
        h_type_[b + i] = gp->ReturnParticleType(i);
      }
    }
    rebuild_special_table_from_range(0, num_particles_);
  }

  for (int l = 0; l < MAX_DEPTH_OF_HIERARCHY; ++l) {
    host_grid_meta_dirty_[l] = false;
    host_grid_idx_unpermuted_[l] = false;
  }
  free_temp_levels();
  return SUCCESS;
}

// Snapshots host-authoritative h_level_ into pre_rebuild_level_ prior to hierarchy
// rebuild so level-migration diagnostics avoid pulling full particle slabs D2H.
// Acquires residency_mtx_.
void RankParticleStore::snapshot_pre_rebuild_levels() {
  std::lock_guard<std::mutex> lock(residency_mtx_);
  if (!initialized_ || num_particles_ <= 0 || h_level_ == nullptr) {
    pre_rebuild_level_.clear();
    return;
  }
  for (int l = 0; l < MAX_DEPTH_OF_HIERARCHY; ++l) {
    sync_host_grid_meta_level_locked(l);
  }
  // h_level_ is always maintained authoritative on host; never D2H-bounce full particle levels.
  pre_rebuild_level_.assign(h_level_, h_level_ + num_particles_);
}

// Snapshots only special (star/non-DM) particle leaf levels keyed by global PINT ID so
// LB=5 retains exact pre-rebuild star attribution across MPI migrations without populating
// the full per-particle pre_rebuild_level_ vector (which disables the pure-GPU rebin pipeline).
void RankParticleStore::snapshot_pre_rebuild_special_levels() {
  struct SpecialLvlRec {
    PINT id;
    std::int32_t level;
    std::int32_t pad;
  };
  std::vector<SpecialLvlRec> local_recs;
  {
    std::lock_guard<std::mutex> lock(residency_mtx_);
    pre_rebuild_level_.clear();
    pre_rebuild_special_level_.clear();
    if (initialized_ && num_particles_ > 0 && special_id_to_slot_.live_count > 0) {
      local_recs.reserve(special_id_to_slot_.live_count);
      for (std::size_t i = 0; i < special_id_to_slot_.keys.size(); ++i) {
        if (!special_id_to_slot_.is_live_at(i)) {
          continue;
        }
        const int slot = special_id_to_slot_.slots[i];
        int lvl = -1;
        for (int l = 0; l < MAX_DEPTH_OF_HIERARCHY; ++l) {
          if (slot >= level_offsets_[l] && slot < level_offsets_[l + 1]) {
            lvl = l;
            break;
          }
        }
        if (lvl >= 0) {
          local_recs.push_back(SpecialLvlRec{special_id_to_slot_.keys[i], lvl, 0});
        }
      }
    }
  }
#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    const int n_loc = static_cast<int>(local_recs.size());
    std::vector<int> counts(static_cast<std::size_t>(NumberOfProcessors), 0);
    MPI_Allgather(&n_loc, 1, MPI_INT, counts.data(), 1, MPI_INT, MPI_COMM_WORLD);
    std::vector<int> byte_counts(static_cast<std::size_t>(NumberOfProcessors), 0);
    std::vector<int> byte_displs(static_cast<std::size_t>(NumberOfProcessors), 0);
    int total_recs = 0;
    for (int r = 0; r < NumberOfProcessors; ++r) {
      byte_counts[static_cast<std::size_t>(r)] =
          counts[static_cast<std::size_t>(r)] * static_cast<int>(sizeof(SpecialLvlRec));
      byte_displs[static_cast<std::size_t>(r)] =
          total_recs * static_cast<int>(sizeof(SpecialLvlRec));
      total_recs += counts[static_cast<std::size_t>(r)];
    }
    if (total_recs > 0) {
      std::vector<SpecialLvlRec> all_recs(static_cast<std::size_t>(total_recs));
      MPI_Allgatherv(local_recs.data(), n_loc * static_cast<int>(sizeof(SpecialLvlRec)), MPI_BYTE,
                     all_recs.data(), byte_counts.data(), byte_displs.data(), MPI_BYTE,
                     MPI_COMM_WORLD);
      std::lock_guard<std::mutex> lock(residency_mtx_);
      pre_rebuild_special_level_.reserve(all_recs.size());
      for (const SpecialLvlRec &r : all_recs) {
        pre_rebuild_special_level_[r.id] = static_cast<std::int8_t>(r.level);
      }
    }
    return;
  }
#endif
  if (!local_recs.empty()) {
    std::lock_guard<std::mutex> lock(residency_mtx_);
    pre_rebuild_special_level_.reserve(local_recs.size());
    for (const SpecialLvlRec &r : local_recs) {
      pre_rebuild_special_level_[r.id] = static_cast<std::int8_t>(r.level);
    }
  }
}

void RankParticleStore::clear_pre_rebuild_levels() noexcept {
  pre_rebuild_level_.clear();
  pre_rebuild_special_level_.clear();
}

// Returns true if any non-empty local_grids_ slot at levels >= min_level points to a
// grid now owned by a remote MPI rank (proxy slice requiring cleanup/rebinning).
bool RankParticleStore::has_any_remote_proxy_slices(int min_level) const noexcept {
  if (!initialized_ || num_local_grids_ <= 0) {
    return false;
  }
  const int start_l = std::clamp(min_level, 0, MAX_DEPTH_OF_HIERARCHY);
  const int first_g = level_first_grid_[start_l];
  for (int g = first_g; g < num_local_grids_; ++g) {
    grid *gp = local_grids_[static_cast<std::size_t>(g)];
    if (gp != nullptr && gp->ReturnProcessorNumber() != MyProcessorNumber &&
        grid_offsets_[static_cast<std::size_t>(g + 1)] >
            grid_offsets_[static_cast<std::size_t>(g)]) {
      return true;
    }
  }
  return false;
}

// Sorts non-empty HDF5 source slices by (src_off, dst_off) and merges adjacent source
// offsets into CoalescedRankParticleHyperslab spans. Marks contiguous_dst true when
// destination offsets also advance monotonically without gaps for zero-copy reads.
std::vector<CoalescedRankParticleHyperslab> CoalesceRankParticleHyperslabSpans(
    const std::vector<RankParticleReadSlice> &raw_slices) {
  std::vector<RankParticleReadSlice> sorted;
  sorted.reserve(raw_slices.size());
  for (const RankParticleReadSlice &s : raw_slices) {
    if (s.count > 0) {
      sorted.push_back(s);
    }
  }
  std::sort(sorted.begin(), sorted.end(),
            [](const RankParticleReadSlice &a, const RankParticleReadSlice &b) {
              if (a.src_off != b.src_off) {
                return a.src_off < b.src_off;
              }
              return a.dst_off < b.dst_off;
            });

  // Merge adjacent source ranges and track whether destination slots stay contiguous.
  std::vector<CoalescedRankParticleHyperslab> out;
  out.reserve(sorted.size());
  for (const RankParticleReadSlice &s : sorted) {
    if (!out.empty() && out.back().src_off + out.back().total_count == s.src_off) {
      CoalescedRankParticleHyperslab &cur = out.back();
      const RankParticleReadSlice &prev_sub = cur.sub_slices.back();
      if (cur.contiguous_dst && prev_sub.dst_off + static_cast<int>(prev_sub.count) == s.dst_off) {
        cur.sub_slices.back().count += s.count;
      } else {
        cur.contiguous_dst = false;
        cur.sub_slices.push_back(s);
      }
      cur.total_count += s.count;
    } else {
      CoalescedRankParticleHyperslab sp;
      sp.src_off = s.src_off;
      sp.total_count = s.count;
      sp.contiguous_dst = true;
      sp.contiguous_dst_off = s.dst_off;
      sp.sub_slices.push_back(s);
      out.push_back(std::move(sp));
    }
  }
  return out;
}

}  // namespace enzo::particles
