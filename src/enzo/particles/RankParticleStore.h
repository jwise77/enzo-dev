/***********************************************************************
/
/  PER-MPI-RANK LEVEL-PARTITIONED PARTICLE STRUCTURE-OF-ARRAYS STORE
/
/  PURPOSE:
/    Replaces fragmented per-grid particle slabs with a single rank-wide,
/    (level, local_grid_idx) CSR-segmented Structure-of-Arrays container
/    backed by EnzoDevicePool host/device channel buffers, monotonic
/    64-bit particle IDs, O(1) special-particle mirroring, tombstone
/    deletion with per-output HDF5 graveyard logging, and opt-in
/    rank-contiguous /RankParticles HDF5 checkpoint I/O.
/
************************************************************************/

#ifndef ENZO_PARTICLES_RANK_PARTICLE_STORE_H_
#define ENZO_PARTICLES_RANK_PARTICLE_STORE_H_

#include <cstddef>
#include <cstdint>
#include <limits>
#include <mutex>
#include <string>
#include <unordered_map>
#include <vector>

#include "EnzoTarget.h"
#include "graph/ParticleStarDeviceKernels.h"
#include "macros_and_parameters.h"

class grid;
struct HierarchyEntry;
struct LevelHierarchyEntry;
struct TopGridData;

namespace enzo::particles {

inline constexpr int kDeletedParticleType = std::numeric_limits<int>::min();

enum class ParticleDeletionReason : std::uint8_t {
  kMergedPreBirth = 1,
  kSuppressedBinaryCandidate = 2,
  kMergedMBH = 3,
  kMergedSink = 4,
  kPairInstabilitySN = 5,
  kSmartStarDeath = 6,
  kParticleSplitParent = 7,
  kExplicitRemoval = 8,
  kTypeIaSN = 9,
};

struct DeletedParticleRecordPOD {
  PINT id;                     // 64-bit particle_index
  PINT merged_into_id;         // surviving target PINT for merges; -1 otherwise
  Coord pos[3];                // position at deletion [code units]
  Coord birth_time;            // creation_time [code units]
  Coord death_time;            // exact deletion time [code units]
  Real vel[3];                 // velocity at deletion [code units]
  Real stellar_mass_msun;      // physical stellar mass [Msun] BEFORE death/explosion
  Real particle_mass;          // code mass / density-equivalent mass at deletion
  Real lifetime;               // dynamical_time / stellar lifetime [code units]
  Real metallicity;            // metal mass fraction Z
  std::int32_t particle_type;  // signed Enzo particle_type / active particle type
  std::int32_t death_level;    // AMR level at deletion
  std::int32_t death_cycle;    // TopGrid CycleNumber
  std::uint8_t reason;         // ParticleDeletionReason
  std::uint8_t pad[3];
};

ENZO_BEGIN_DECLARE_TARGET
struct PendingMirrorPatchPOD {
  Coord pos[3];
  Real vel[3];
  Real mass;
  Real attr[3];
  int slot;
  int type;
};

struct DeviceAppendRecordPOD {
  Coord pos[3];
  Real vel[3];
  Real attr[MAX_NUMBER_OF_PARTICLE_ATTRIBUTES];
  Real mass;
  PINT id;
  int type;
  int level;
  int local_grid_idx;
};

struct DeviceSpliceGridRangePOD {
  int old_begin;
  int old_count;
  int new_begin;
  int app_begin;
  int app_count;
};
ENZO_END_DECLARE_TARGET

struct GridParticleGeomPOD {
  Coord left_edge[3];
  Coord right_edge[3];
  Real inv_dx[3];
  int dims[3];
  int start_index[3];
  int global_grid_id;
  int level;
  int ancestor_local_idx[MAX_DEPTH_OF_HIERARCHY];  // -1 if ancestor is remote
  std::size_t field_slab_offset;
};

struct RankParticleSoAView {
  Coord *pos[3];
  Real *vel[3];
  Real *acc[4];
  Real *mass;
  PINT *id;
  int *type;
  Real *attr[MAX_NUMBER_OF_PARTICLE_ATTRIBUTES];
  int *local_grid_idx;
  std::int8_t *level;
  const int *level_offsets;  // length MAX_DEPTH_OF_HIERARCHY + 1
  const int *grid_offsets;   // length num_local_grids + 1
  int num_particles;
  int num_local_grids;
  int rank_ndim;
  int num_attrs;
};

using SpecialStarStatePOD = enzo::part_dev::SpecialStarStatePOD;

// Device scatter, gather & append-splice kernel entry points implemented in RankParticleDeviceOps.C.
void ApplyPendingMirrorPatchesDevice(const PendingMirrorPatchPOD *h_patches, int num_patches,
                                     int ndim, int nattr, Coord *d_px, Coord *d_py, Coord *d_pz,
                                     Real *d_vx, Real *d_vy, Real *d_vz, Real *d_mass, int *d_type,
                                     Real *d_a0, Real *d_a1, Real *d_a2);

void GatherSpecialStarStatesDevice(const int *h_slots, int num_slots, int level, int ndim,
                                   int nattr, const Coord *d_px, const Coord *d_py,
                                   const Coord *d_pz, const Real *d_vx, const Real *d_vy,
                                   const Real *d_vz, const Real *d_mass, const Real *d_a0,
                                   const Real *d_a1, const Real *d_a2, SpecialStarStatePOD *h_out);

bool LaunchGatherSpecialStarStatesAsync(const int *h_slots, int num_slots, int ndim, int nattr,
                                        const Coord *d_px, const Coord *d_py, const Coord *d_pz,
                                        const Real *d_vx, const Real *d_vy, const Real *d_vz,
                                        const Real *d_mass, const Real *d_a0, const Real *d_a1,
                                        const Real *d_a2, void *d_stage, void *h_stage,
                                        std::size_t idx_aligned);

void SpliceAppendsIntoDeviceStore(int prefix_particles, int old_suffix_count, int new_suffix_count,
                                  int ndim, int nattr, const DeviceSpliceGridRangePOD *h_ranges,
                                  int num_ranges, const DeviceAppendRecordPOD *h_ordered_appends,
                                  int num_appends, Coord *d_px, Coord *d_py, Coord *d_pz,
                                  Real *d_vx, Real *d_vy, Real *d_vz, Real *d_mass, PINT *d_id,
                                  int *d_type, Real *const *d_attrs);

inline bool is_special_indexed_particle_type(int ptype) noexcept {
  return ptype != kDeletedParticleType && ptype != PARTICLE_TYPE_DARK_MATTER &&
         ptype != PARTICLE_TYPE_TRACER;
}

// Returns true when ptype is counted in the per-grid star counter (ordinary stars and types
// >= PARTICLE_TYPE_MUST_REFINE, excluding MBHs). Tombstones are rejected before negation to
// avoid signed INT_MIN overflow on kDeletedParticleType; negative non-tombstone types fold
// to their positive magnitude.
inline bool is_star_counter_particle_type(int ptype) noexcept {
  if (ptype == kDeletedParticleType) {
    return false;
  }
  const int abstype = (ptype < 0) ? -ptype : ptype;
  return abstype == PARTICLE_TYPE_STAR ||
         (abstype >= PARTICLE_TYPE_MUST_REFINE && abstype != PARTICLE_TYPE_MBH);
}

class RankParticleRebinAccess;
class RankParticleKernelsAccess;

class RankParticleStore {
 public:
  friend class RankParticleRebinAccess;
  friend class RankParticleKernelsAccess;
  static RankParticleStore &instance() noexcept;

  void initialize(int ndim, int num_attrs);
  void shutdown() noexcept;

  bool is_initialized() const noexcept { return initialized_; }
  int rank_ndim() const noexcept { return rank_ndim_; }
  int num_attrs() const noexcept { return num_attrs_; }
  int capacity() const noexcept { return capacity_; }
  int num_particles() const noexcept { return num_particles_; }
  int num_local_grids() const noexcept { return num_local_grids_; }

  // Hierarchy ingestion, standalone materialization (bridge for legacy migration), and rebinding.
  void ingest_hierarchy(LevelHierarchyEntry *LevelArray[], int min_level = 0);
  void sync_standalone_grids_if_any(LevelHierarchyEntry *LevelArray[], const TopGridData *meta_data,
                                    int min_level = 0);
  void refresh_grid_global_ids() noexcept;
  void unbind_to_standalone_slabs(LevelHierarchyEntry *LevelArray[], int min_level = 0);
  void bind_all_local_grid_views(LevelHierarchyEntry *LevelArray[] = nullptr);
  void detach_destroyed_grid(grid *g) noexcept;

  // Monotonic 64-bit NextParticleID & independent per-grid deletion delta accounting.
  void ensure_next_particle_id_initialized(LevelHierarchyEntry *LevelArray[],
                                           const TopGridData *meta_data);
  void record_grid_deletion_delta(const grid *g, int ptype, int count = 1);
  void consume_grid_deletion_deltas(const grid *g, int &del_star_out, int &del_other_out) noexcept;
  void clear_all_deletion_deltas() noexcept;

  // Residency & partial-level H2D/D2H synchronization.
  void require_level_on_device(int level, enzo::target::AccessMode mode);
  void require_level_on_host(int level, enzo::target::AccessMode mode);
  void require_on_device(int min_level, enzo::target::AccessMode mode);
  void require_on_host(int min_level, enzo::target::AccessMode mode);
  void mark_level_host_dirty(int level) noexcept;
  void mark_level_device_dirty(int level) noexcept;
  enzo::target::Residency level_residency(int level) const noexcept;

  // Store-backed ParticleAcceleration SoA channels & per-level residency.
  void ensure_accel_capacity(bool include_pot, bool need_device);
  void bind_grid_accel_slice(grid *g, int count, bool include_pot, bool zero_init);
  void require_accel_level_on_device(int level, enzo::target::AccessMode mode);
  void require_accel_level_on_host(int level, enzo::target::AccessMode mode);
  void mark_accel_level_host_dirty(int level) noexcept;
  void mark_accel_level_device_dirty(int level) noexcept;
  enzo::target::Residency accel_level_residency(int level) const noexcept;

  RankParticleSoAView host_view() noexcept;
  RankParticleSoAView device_view() noexcept;
  const GridParticleGeomPOD *host_grid_geom() const noexcept { return grid_geom_.data(); }
  const std::vector<grid *> &local_grids() const noexcept { return local_grids_; }
  int level_first_grid(int level) const noexcept {
    if (level < 0)
      return 0;
    if (level > MAX_DEPTH_OF_HIERARCHY)
      return num_local_grids_;
    return level_first_grid_[level];
  }
  std::uint64_t grid_layout_epoch() const noexcept { return grid_layout_epoch_; }
  std::uint64_t grid_topology_epoch() const noexcept { return grid_topology_epoch_; }
  std::uint64_t level_layout_epoch(int level) const noexcept {
    return (level >= 0 && level < MAX_DEPTH_OF_HIERARCHY) ? level_layout_epoch_[level]
                                                          : grid_layout_epoch_;
  }
  std::uint64_t level_kinematics_epoch(int level) const noexcept {
    if (level < 0 || level >= MAX_DEPTH_OF_HIERARCHY)
      return 0u;
    return level_kinematics_epoch_[level];
  }

  // Mid-step mutations (tracks births & tombstone deletions independently).
  int append_host_particle(int level, int local_grid_idx, const Coord pos[3], const Real vel[3],
                           Real mass, PINT id, int type, const Real *attrs);
  void prepare_device_append_buffer(int level, int min_extra_slots,
                                    DeviceAppendRecordPOD *&d_records_out,
                                    std::int32_t *&d_count_out, int &capacity_out);
  void sync_assigned_ids_to_device(int level, int slice_begin, int count);
  void mark_deleted_slot(int global_slot, const DeletedParticleRecordPOD *ledger_entry = nullptr,
                         bool track_count_delta = true);
  bool delete_special_particle_by_id(PINT identifier, const DeletedParticleRecordPOD &ledger_entry,
                                     bool track_count_delta = true);
  void record_deleted_particle(const DeletedParticleRecordPOD &ledger_entry);
  void flush_mutations(int min_level, LevelHierarchyEntry *LevelArray[] = nullptr);

  // Special-particle O(1) slot hash table & device-aware MirrorToParticle / kinematics lookup.
  int find_special_slot(PINT identifier) const noexcept;
  void register_special_slot(PINT identifier, int global_slot, int ptype);
  void unregister_special_id(PINT identifier) noexcept;
  void refresh_special_slots_for_grid(int local_grid_idx);
  using SpecialStarStatePOD = enzo::particles::SpecialStarStatePOD;
  bool read_special_kinematics(PINT identifier, grid *hint_grid, Coord pos_out[3], Real vel_out[3]);
  bool read_special_star_state(int slot, Coord pos_out[3], Real vel_out[3], Real &mass_out,
                               Real attrs_out[3], int &num_attrs_out);
  void read_special_star_states_batch(const int *slots, int count, SpecialStarStatePOD *out);
  void prefetch_special_star_states_async(const int *slots, int count);
  bool mirror_update_special(PINT identifier, grid *hint_grid, const Coord pos[3],
                             const Real vel[3], Real code_mass, int ptype, const Real attrs[3]);
  void flush_pending_device_mirrors();
  std::size_t pending_device_mirror_count() const noexcept {
    std::lock_guard<std::mutex> lock(residency_mtx_);
    return pending_device_mirrors_.size();
  }
  std::size_t pending_deleted_ledger_count() const noexcept { return deleted_ledger_.size(); }
  const std::vector<DeletedParticleRecordPOD> &pending_deleted_ledger() const noexcept {
    return deleted_ledger_;
  }
  void clear_deleted_ledger() noexcept { deleted_ledger_.clear(); }

  // Single-file-per-output deleted-particle HDF5 archive (<output_basename>.deleted_particles).
  int write_and_clear_deleted_particles(const char *output_basename, const TopGridData &meta_data);

  // Opt-in ParticleIOFormat = 1 (/RankParticles contiguous HDF5 write & M -> N restart read).
  int write_rank_particles_hdf5(std::int64_t hdf5_file_id, HierarchyEntry *top_grid);
  void remember_grid_input_source(const grid *g, int global_grid_id, const char *data_filename);
  void clear_grid_input_sources() noexcept;
  int read_rank_particles_hdf5_if_present(HierarchyEntry *top_grid, TopGridData &meta_data,
                                          const char *restart_name = nullptr);

  // Staged RebuildHierarchy pre-rebuild level snapshot & transit-hold helpers.
  void snapshot_pre_rebuild_levels();
  void snapshot_pre_rebuild_special_levels();
  void clear_pre_rebuild_levels() noexcept;
  bool has_pre_rebuild_levels() const noexcept { return !pre_rebuild_level_.empty(); }
  bool has_pre_rebuild_special_levels() const noexcept {
    return !pre_rebuild_special_level_.empty();
  }
  int pre_rebuild_level_for_slot(int slot) const noexcept {
    return (slot >= 0 && slot < static_cast<int>(pre_rebuild_level_.size()))
               ? static_cast<int>(pre_rebuild_level_[static_cast<std::size_t>(slot)])
               : -1;
  }
  int pre_rebuild_level_for_id(PINT id) const noexcept {
    if (!pre_rebuild_special_level_.empty()) {
      const auto it = pre_rebuild_special_level_.find(id);
      if (it != pre_rebuild_special_level_.end()) {
        return static_cast<int>(it->second);
      }
    }
    if (!pre_rebuild_level_.empty()) {
      return pre_rebuild_level_for_slot(find_special_slot(id));
    }
    return -1;
  }
  bool has_any_remote_proxy_slices(int min_level = 0) const noexcept;

 private:
  RankParticleStore() = default;
  ~RankParticleStore() noexcept { shutdown(); }

  RankParticleStore(const RankParticleStore &) = delete;
  RankParticleStore &operator=(const RankParticleStore &) = delete;

  struct StagedParticle {
    Coord pos[3];
    Real vel[3];
    Real attr[MAX_NUMBER_OF_PARTICLE_ATTRIBUTES];
    Real mass;
    PINT id;
    int type;
    int level;
    int local_grid_idx;
  };

  struct GridDeletionDelta {
    int del_star = 0;
    int del_other = 0;
  };

  struct GridInputSource {
    int global_grid_id = -1;
    std::string filename;
  };

  // Flat power-of-two open-addressed hash table mapping PINT -> global slot in RankParticleStore.
  struct SpecialSlotTable {
    static constexpr PINT kEmptyKey = std::numeric_limits<PINT>::min();
    static constexpr PINT kTombstoneKey = std::numeric_limits<PINT>::min() + 1;

    std::vector<PINT> keys;
    std::vector<int> slots;
    std::size_t live_count = 0;
    std::size_t used_count = 0;

    void clear() noexcept;
    void reserve(std::size_t expected);
    int find(PINT key) const noexcept;
    void upsert(PINT key, int slot);
    bool erase(PINT key) noexcept;

    bool is_live_at(std::size_t idx) const noexcept {
      const PINT k = keys[idx];
      return k != kEmptyKey && k != kTombstoneKey;
    }

    void tombstone_at(std::size_t idx) noexcept {
      keys[idx] = kTombstoneKey;
      slots[idx] = -1;
      if (live_count > 0) {
        --live_count;
      }
    }

   private:
    void rehash(std::size_t new_cap);
  };

  void sync_num_attrs_host();
  void ensure_host_capacity(int needed);
  void ensure_host_capacity_locked(int needed);
  void ensure_device_capacity();
  void ensure_device_capacity_locked();
  void ensure_accel_capacity_locked(bool include_pot, bool need_device);
  void mark_deleted_slot_locked(int global_slot, const DeletedParticleRecordPOD *ledger_entry,
                                bool track_count_delta);
  void require_level_on_device_locked(int level, enzo::target::AccessMode mode);
  void require_level_on_host_locked(int level, enzo::target::AccessMode mode);
  void require_accel_level_on_device_locked(int level, enzo::target::AccessMode mode);
  void require_accel_level_on_host_locked(int level, enzo::target::AccessMode mode);
  void flush_pending_device_mirrors_locked();
  void sync_host_grid_meta_level_locked(int level) noexcept;
  void free_all_buffers() noexcept;
  void rebuild_special_table_from_range(int begin_slot, int end_slot);
  void bind_single_grid_view(int local_grid_idx) noexcept;

  bool initialized_ = false;
  int rank_ndim_ = MAX_DIMENSION;
  int num_attrs_ = 0;
  int capacity_ = 0;
  int dev_capacity_ = 0;
  int accel_capacity_ = 0;
  int dev_accel_capacity_ = 0;
  int accel_num_comp_ = 0;
  int num_particles_ = 0;
  int num_local_grids_ = 0;
  Coord prev_deleted_output_time_ = Coord(0);
  bool has_prev_deleted_output_time_ = false;

  // Host SoA channel slabs (each 128/256B aligned via EnzoDevicePool).
  Coord *h_pos_[3] = {nullptr, nullptr, nullptr};
  Real *h_vel_[3] = {nullptr, nullptr, nullptr};
  Real *h_acc_[4] = {nullptr, nullptr, nullptr, nullptr};
  Real *h_mass_ = nullptr;
  PINT *h_id_ = nullptr;
  int *h_type_ = nullptr;
  Real *h_attr_[MAX_NUMBER_OF_PARTICLE_ATTRIBUTES] = {nullptr};
  int *h_local_grid_idx_ = nullptr;
  std::int8_t *h_level_ = nullptr;

  std::size_t h_coord_bytes_ = 0;
  std::size_t h_real_bytes_ = 0;
  std::size_t h_pint_bytes_ = 0;
  std::size_t h_int_bytes_ = 0;
  std::size_t h_i8_bytes_ = 0;
  std::size_t h_acc_bytes_ = 0;

  // Discrete GPU SoA channel mirrors.
  Coord *d_pos_[3] = {nullptr, nullptr, nullptr};
  Real *d_vel_[3] = {nullptr, nullptr, nullptr};
  Real *d_acc_[4] = {nullptr, nullptr, nullptr, nullptr};
  Real *d_mass_ = nullptr;
  PINT *d_id_ = nullptr;
  int *d_type_ = nullptr;
  Real *d_attr_[MAX_NUMBER_OF_PARTICLE_ATTRIBUTES] = {nullptr};
  int *d_local_grid_idx_ = nullptr;
  std::int8_t *d_level_ = nullptr;

  std::size_t d_coord_bytes_ = 0;
  std::size_t d_real_bytes_ = 0;
  std::size_t d_pint_bytes_ = 0;
  std::size_t d_int_bytes_ = 0;
  std::size_t d_i8_bytes_ = 0;
  std::size_t d_acc_bytes_ = 0;

  enzo::target::Residency level_residency_[MAX_DEPTH_OF_HIERARCHY] = {};
  enzo::target::Residency accel_residency_[MAX_DEPTH_OF_HIERARCHY] = {};
  std::uint64_t level_kinematics_epoch_[MAX_DEPTH_OF_HIERARCHY] = {};
  std::uint64_t grid_layout_epoch_ = 0u;
  std::uint64_t grid_topology_epoch_ = 0u;
  std::uint64_t level_layout_epoch_[MAX_DEPTH_OF_HIERARCHY] = {};
  int level_offsets_[MAX_DEPTH_OF_HIERARCHY + 1] = {};
  int level_first_grid_[MAX_DEPTH_OF_HIERARCHY + 1] = {};
  std::vector<int> grid_offsets_;
  std::vector<grid *> local_grids_;
  std::vector<GridParticleGeomPOD> grid_geom_;
  std::vector<int> host_non_dm_slots_;
  bool host_non_dm_slots_valid_ = false;
  bool host_grid_meta_dirty_[MAX_DEPTH_OF_HIERARCHY] = {};
  bool host_grid_idx_unpermuted_[MAX_DEPTH_OF_HIERARCHY] = {};

  // Mutations, special-ID hash table, pending GPU mirrors, and deleted-particle graveyard.
  // Lock hierarchy: mutation_mtx_ -> residency_mtx_ (never acquire mutation_mtx_ while holding
  // residency_mtx_).
  mutable std::mutex residency_mtx_;
  mutable std::mutex mutation_mtx_;
  std::vector<StagedParticle> append_buffer_;
  DeviceAppendRecordPOD *d_append_records_ = nullptr;
  std::int32_t *d_append_count_ = nullptr;
  std::size_t d_append_records_bytes_ = 0;
  int d_append_capacity_ = 0;
  bool d_append_is_device_slab_ = false;
  bool has_device_appends_ = false;
  bool has_tombstones_ = false;
  int lowest_mutated_level_ = MAX_DEPTH_OF_HIERARCHY;
  SpecialSlotTable special_id_to_slot_;
  std::vector<PendingMirrorPatchPOD> pending_device_mirrors_;
  std::unordered_map<int, std::size_t> pending_mirror_slot_idx_;
  std::vector<DeletedParticleRecordPOD> deleted_ledger_;
  std::unordered_map<const grid *, GridDeletionDelta> grid_deletion_deltas_;
  std::unordered_map<const grid *, GridInputSource> grid_input_sources_;
  std::vector<std::int8_t> pre_rebuild_level_;
  std::unordered_map<PINT, std::int8_t> pre_rebuild_special_level_;
};

// Pure helper coalescing adjacent [src_off, src_off + count) /RankParticles file intervals into
// minimal sequential HDF5 hyperslab reads (even when memory destination slices are non-adjacent).
struct RankParticleReadSlice {
  std::uint64_t src_off = 0;
  int dst_off = 0;
  std::uint64_t count = 0;
};

struct CoalescedRankParticleHyperslab {
  std::uint64_t src_off = 0;
  std::uint64_t total_count = 0;
  bool contiguous_dst = true;
  int contiguous_dst_off = 0;
  std::vector<RankParticleReadSlice> sub_slices;
};

std::vector<CoalescedRankParticleHyperslab> CoalesceRankParticleHyperslabSpans(
    const std::vector<RankParticleReadSlice> &raw_slices);

}  // namespace enzo::particles

#endif  // ENZO_PARTICLES_RANK_PARTICLE_STORE_H_
