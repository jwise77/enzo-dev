/***********************************************************************
/
/  PER-MPI-RANK ACTIVE-ONLY STAR TABLE (RankStarTable)
/
/  PURPOSE:
/    Replaces per-grid `Star *grid::Stars` linked lists, 1.7 KB `StarBuffer`
/    structs, and legacy 8-file Star migration routines with a rank-local,
/    (level, local_grid_idx) CSR-partitioned table storing ONLY active stars
/    (unborn candidates, forming/accreting stars/sinks/MBHs, and stars within
/    their feedback or radiation horizon).
/
/    - Uses `Real` stellar masses (`mass_msun`, `final_mass_msun`,
/      `delta_mass_msun`, `not_ejected_mass_msun`) and 64-bit `PINT id`.
/    - Embeds 2 inline accretion slots (`accr_time_inline[2]`,
/      `accr_rate_inline[2]`) plus a rare rank-level overflow vector for
/      schedules with >2 future samples (~152 B FP32 / ~212 B FP64 vs
/      1,736 B legacy `StarBuffer`).
/    - Migrates across grids and MPI ranks in lockstep with `RankParticleStore`
/      via O(1) `special_id_to_slot` lookup and 1-hop `SparseExchangeNBX`.
/    - Supports passive endpoint demotion (retiring expired remnants while
/      retaining their gravitating particle in `RankParticleStore`) and
/      immediate true deletion (recording pre-explosion `mass_msun` into
/      `<output>.deleted_particles` with zero zombie particles).
/
************************************************************************/

#ifndef ENZO_PARTICLES_RANK_STAR_TABLE_H_
#define ENZO_PARTICLES_RANK_STAR_TABLE_H_

#include <cstddef>
#include <cstdint>
#include <unordered_map>
#include <utility>
#include <vector>

#include "macros_and_parameters.h"
#include "particles/RankParticleStore.h"
#include "particles/SpecialParticleSidecar.h"

class Star;
class grid;
struct HierarchyEntry;
struct LevelHierarchyEntry;
struct TopGridData;

namespace enzo::particles {

struct StarAccretionSamplePOD {
  Coord time;
  Real rate;
};

struct StarAccretionOverflowWirePOD {
  PINT star_id;
  std::int32_t sample_index;
  std::int32_t total_samples;
  Coord time;
  Real rate;
};

struct StarRecordPOD {
  Coord pos[3];
  Coord birth_time;
  Coord accr_time_inline[2];
  Real vel[3];
  Real delta_vel[3];
  Real accreted_angmom[3];
  Real accr_rate_inline[2];
  Real last_accretion_rate;
  Real mass_msun;
  Real final_mass_msun;
  Real delta_mass_msun;
  Real not_ejected_mass_msun;
  Real lifetime;
  Real metallicity;
  Real delta_z;
  PINT id;
  std::int32_t type;
  std::int32_t feedback_flag;
  std::int32_t level;
  std::int32_t grid_id;
  std::int32_t local_grid_idx;
  std::int32_t naccretions;
  std::int32_t accr_overflow_offset;  // -1 when naccretions <= 2
  std::uint8_t added_emissivity;
  std::uint8_t dirty_to_particle;
  std::uint8_t pad[2];
  std::int32_t indiv_sidecar_idx;  // -1 when not an active individual star (0 B added!)
};

struct StarRecordPODSizeCheckRef {
  Coord pos[3];
  Coord birth_time;
  Coord accr_time_inline[2];
  Real vel[3];
  Real delta_vel[3];
  Real accreted_angmom[3];
  Real accr_rate_inline[2];
  Real last_accretion_rate;
  Real mass_msun;
  Real final_mass_msun;
  Real delta_mass_msun;
  Real not_ejected_mass_msun;
  Real lifetime;
  Real metallicity;
  Real delta_z;
  PINT id;
  std::int32_t type;
  std::int32_t feedback_flag;
  std::int32_t level;
  std::int32_t grid_id;
  std::int32_t local_grid_idx;
  std::int32_t naccretions;
  std::int32_t accr_overflow_offset;
  std::uint8_t added_emissivity;
  std::uint8_t dirty_to_particle;
  std::uint8_t pad[6];
};
static_assert(sizeof(StarRecordPOD) == sizeof(StarRecordPODSizeCheckRef),
              "StarRecordPOD must incur 0 bytes of growth from indiv_sidecar_idx!");

struct IndividualStarSidecarPOD {
  PINT star_id = -1;
  Real birth_mass_msun = static_cast<Real>(0);
  Real wind_mass_ejected_msun = static_cast<Real>(0);
  Real sn_mass_ejected_msun = static_cast<Real>(0);
  Real secondary_birth_mass_msun = static_cast<Real>(0);
  Real remnant_mass1_msun = static_cast<Real>(0);
  Real remnant_mass2_msun = static_cast<Real>(0);
  double teff_k = 0.0;
  double radius_cm = 0.0;
  double surface_gravity_cgs = 0.0;
  double luminosity_lsun = 0.0;
  double agb_start_s = 0.0;
  std::int8_t snia_channel = -1;
  std::uint8_t pop3_flag = 0;
  std::uint8_t properties_valid = 0;
  std::uint8_t binary_stage = 0;            // enzo::star::PopIIIBinaryStage
  std::uint8_t primary_remnant_kind = 0;    // enzo::star::PopIIIRemnantKind
  std::uint8_t secondary_remnant_kind = 0;  // enzo::star::PopIIIRemnantKind
  std::uint8_t origin_individual_star = 0;  // 1 if IndividualStarPopIII, 0 if classic PopIII
  std::uint8_t pad = 0;

  StarProgenitorMetaPOD progenitor_meta() const noexcept {
    return StarProgenitorMetaPOD{birth_mass_msun, snia_channel, pop3_flag, {0, 0}};
  }
  void set_progenitor_meta(const StarProgenitorMetaPOD &m) noexcept {
    birth_mass_msun = m.birth_mass_msun;
    snia_channel = m.snia_channel;
    pop3_flag = m.pop3_flag;
  }
};

struct StarRemovalAction {
  PINT id = -1;
  PINT merged_into_id = -1;
  Coord death_time = static_cast<Coord>(0);
  Real pre_death_mass_msun = static_cast<Real>(0);
  std::int32_t original_type = 0;
  ParticleDeletionReason reason = ParticleDeletionReason::kExplicitRemoval;
  bool delete_backing_particle =
      false;  // false = passive demotion; true = true delete (or disable)
};

struct MBHIORecordPOD {
  PINT id;
  double time;
  Real mass_msun;
  Real angmom[3];
  Real not_ejected_mass_msun;
};

class RankStarTable {
 public:
  static RankStarTable &instance() noexcept;

  void clear() noexcept;

  int num_local_stars() const noexcept { return static_cast<int>(records_.size()); }
  bool empty() const noexcept { return records_.empty(); }
  bool initial_discovery_done() const noexcept { return initial_discovery_done_; }
  int num_local_grids() const noexcept { return num_local_grids_; }

  const std::vector<StarRecordPOD> &records() const noexcept { return records_; }
  std::vector<StarRecordPOD> &mutable_records() noexcept {
    invalidate_fast_summary();
    return records_;
  }
  const StarAccretionSamplePOD *overflow_samples_data() const noexcept {
    return overflow_samples_.empty() ? nullptr : overflow_samples_.data();
  }
  const IndividualStarSidecarPOD *indiv_sidecars_data() const noexcept {
    return indiv_sidecars_.empty() ? nullptr : indiv_sidecars_.data();
  }
  // Returns the non-owning individual-star sidecar for record_idx, or nullptr if out of bounds
  // or if the star carries no sidecar (indiv_sidecar_idx < 0).
  const IndividualStarSidecarPOD *indiv_sidecar_for_record(int record_idx) const noexcept {
    if (record_idx < 0 || record_idx >= static_cast<int>(records_.size())) {
      return nullptr;
    }
    const int sidx = records_[static_cast<std::size_t>(record_idx)].indiv_sidecar_idx;
    return (sidx >= 0 && sidx < static_cast<int>(indiv_sidecars_.size()))
               ? &indiv_sidecars_[static_cast<std::size_t>(sidx)]
               : nullptr;
  }
  const int *level_offsets() const noexcept { return level_offsets_; }
  const std::vector<int> &grid_offsets() const noexcept { return grid_offsets_; }

  int level_begin(int level) const noexcept {
    return (level >= 0 && level < MAX_DEPTH_OF_HIERARCHY) ? level_offsets_[level] : 0;
  }
  int level_end(int level) const noexcept {
    return (level >= 0 && level < MAX_DEPTH_OF_HIERARCHY) ? level_offsets_[level + 1] : 0;
  }
  int grid_begin(int local_grid_idx) const noexcept {
    return (local_grid_idx >= 0 && local_grid_idx < num_local_grids_)
               ? grid_offsets_[static_cast<std::size_t>(local_grid_idx)]
               : 0;
  }
  int grid_end(int local_grid_idx) const noexcept {
    return (local_grid_idx >= 0 && local_grid_idx < num_local_grids_)
               ? grid_offsets_[static_cast<std::size_t>(local_grid_idx + 1)]
               : 0;
  }

  grid *local_grid(int local_grid_idx) const noexcept {
    return (local_grid_idx >= 0 && local_grid_idx < static_cast<int>(local_grids_.size()))
               ? local_grids_[static_cast<std::size_t>(local_grid_idx)]
               : nullptr;
  }

  // O(1) lookup by 64-bit PINT identifier (-1 if absent on this rank).
  int find_index_by_id(PINT id) const noexcept;

  // Conversion helpers between StarRecordPOD (+ overflow table) and Star object.
  void record_to_star(int record_idx, Star &out_star) const;
  void star_to_record(const Star &in_star, int record_idx, bool mark_dirty = true);
  StarRecordPOD make_record_from_star(
      const Star &in_star, int local_grid_idx,
      std::vector<StarAccretionSamplePOD> *overflow_out = nullptr,
      std::vector<IndividualStarSidecarPOD> *indiv_out = nullptr) const;
  void populate_star_from_record_pod(const StarRecordPOD &rec,
                                     const StarAccretionSamplePOD *overflow_base, grid *cur_grid,
                                     Star &out_star,
                                     const IndividualStarSidecarPOD *indiv_base = nullptr) const;

  // Insert or update a single active star record (rebuilding CSR offsets if needed).
  int upsert_from_star(const Star &in_star, int local_grid_idx = -1);
  void rebuild_csr_partition(LevelHierarchyEntry *LevelArray[] = nullptr);

  // Checkpoint-restart active-star reconstruction across all local grids.
  int rebuild_from_restart(LevelHierarchyEntry *LevelArray[]);

  // Runtime synchronization with RankParticleStore:
  //   1. Refreshes kinematics (pos, vel, and NormalStar mass) of existing active records
  //   2. Scans NewStarScanDirty local grids (with GPU candidate pre-filter when active)
  //      and enrolls newly created star candidates in O(1) per special particle.
  int discover_and_sync_local(LevelHierarchyEntry *LevelArray[], int min_level = 0);
  void prefetch_local_kinematics_async(int min_level = 0);

  // Enrolls active/new stars on a single grid (used by grid::FindAllStarParticles /
  // grid::FindNewStarParticles / grid::UpdateStarParticles direct callers and unit tests).
  int enroll_grid_restart_stars(grid *g, int level);
  int enroll_grid_new_stars(grid *g, int level, bool *out_has_unassigned_ids = nullptr);
  int sync_grid_existing_stars(grid *g, int level);

  // Mirrors all dirty active records back into RankParticleStore via O(1) mirror_update_special
  // (preserving NormalStar ParticleAttribute[1] = t_dyn without 12x overwrite).
  void mirror_dirty_to_particle_store(bool force_all = false);

  // Migrates active StarRecordPODs across grids and MPI ranks in lockstep with
  // RankParticleStore re-binning or load-balance slice moves.
  void migrate_with_particles(LevelHierarchyEntry *LevelArray[], int min_level,
                              const std::vector<std::pair<PINT, int>> &outgoing_special_to_proc,
                              bool do_mpi_exchange, bool host_special_kinematics_synced = false);

  // Batch retirement (passive demotion) and true deletion (or legacy tiny_number disabling when
  // StarParticleTrueDeletion == FALSE). Executes at most 1 24-byte MPI_Allreduce across all
  // ranks when any particle is truly deleted.
  int apply_removals_collective(const std::vector<StarRemovalAction> &local_removals,
                                LevelHierarchyEntry *LevelArray[], TopGridData *MetaData,
                                int min_level);

  // Collects active MBH records globally onto ROOT_PROCESSOR sorted by PINT id for MBHParticleIO.
  void gather_mbh_io_records_root(double code_time, std::vector<MBHIORecordPOD> &out_root) const;

  // Monotonic NextParticleID watermark for zero-collective MergeNew / PopIII IMF skip when no
  // new particles have been born anywhere in the hierarchy since the previous check.
  PINT last_merge_checked_next_id() const noexcept { return last_merge_checked_next_id_; }
  void set_last_merge_checked_next_id(PINT v) noexcept { last_merge_checked_next_id_ = v; }

  // Globally synchronized count of active MBH stars updated inside
  // RefreshGlobalStarCountAndMinLifetime (zero extra MPI collectives).
  std::int64_t global_mbh_count() const noexcept { return global_mbh_count_; }
  void set_global_mbh_count(std::int64_t v) noexcept { global_mbh_count_ = v; }

  // Rank-symmetric flag indicating whether G_TotalNumberOfStars,
  // minStarLifetime, or global_mbh_count may have changed since the last
  // RefreshGlobalStarCountAndMinLifetime collective.
  bool global_summary_dirty() const noexcept { return global_summary_dirty_; }
  void set_global_summary_dirty(bool v) noexcept { global_summary_dirty_ = v; }

  // Local-rank sticky flag set when a local star's type, lifetime, or >1e-9 Msun
  // active-mass predicate changes; folded into apply_removals_collective's existing
  // MPI_Allreduce (zero extra collectives) to update global_summary_dirty_ symmetrically.
  void mark_local_summary_mutated() noexcept { local_summary_mutated_ = true; }
  bool consume_local_summary_mutated() noexcept {
    const bool v = local_summary_mutated_;
    local_summary_mutated_ = false;
    return v;
  }

  // O(1) cached summary predicates over `records_` for idle subcycles (lazily rebuilt on
  // demand and automatically invalidated on every table mutation or `mutable_records()`).
  struct FastSummary {
    bool valid = false;
    bool all_classic_pod = false;
    bool any_feedback_non_normal = false;
    bool any_accrete_any_level = false;
    bool any_accrete_finest = false;
    bool any_blackhole = false;
    bool any_finalize_step6 = false;
    bool any_dirty_to_particle = false;
    std::uint64_t normal_star_level_mask = 0u;
    Coord init_flag_valid_lo = static_cast<Coord>(0);
    Coord init_flag_valid_hi = static_cast<Coord>(-1);
    Coord min_death_time = static_cast<Coord>(0);
  };

  void invalidate_fast_summary() noexcept { fast_summary_.valid = false; }
  const FastSummary &ensure_fast_summary() const;
  bool can_skip_init_flag_scan(Coord time_now, Real inv_myr_code) const;
  void record_clean_init_flag_scan(Coord time_now, Real inv_myr_code) const;

 private:
  RankStarTable() = default;

  void collect_local_grids(LevelHierarchyEntry *LevelArray[]);
  int find_local_grid_index(const grid *g) const noexcept;
  void set_record_accretion_schedule(StarRecordPOD &rec, int count, const Coord *times,
                                     const Real *rates);
  void compact_overflow_pool();
  void compact_indiv_sidecars();

  int num_local_grids_ = 0;
  int level_offsets_[MAX_DEPTH_OF_HIERARCHY + 1] = {};
  std::vector<int> grid_offsets_;
  std::vector<grid *> local_grids_;
  std::unordered_map<const grid *, int> grid_to_local_idx_;

  std::vector<StarRecordPOD> records_;
  std::vector<StarAccretionSamplePOD> overflow_samples_;
  std::vector<IndividualStarSidecarPOD> indiv_sidecars_;
  std::unordered_map<PINT, int> id_to_idx_;
  PINT last_merge_checked_next_id_ = -1;
  std::int64_t global_mbh_count_ = 0;
  std::uint64_t last_grid_layout_epoch_ = 0u;
  std::uint64_t last_synced_level_epoch_[MAX_DEPTH_OF_HIERARCHY] = {};
  std::uint64_t last_clean_new_star_gen_[MAX_DEPTH_OF_HIERARCHY] = {};
  std::uint64_t last_clean_mutation_gen_[MAX_DEPTH_OF_HIERARCHY] = {};
  std::uint64_t last_clean_star_dirty_gen_[MAX_DEPTH_OF_HIERARCHY] = {};
  bool level_has_unborn_scan_pending_[MAX_DEPTH_OF_HIERARCHY] = {};
  bool initial_discovery_done_ = false;
  bool global_summary_dirty_ = true;
  bool local_summary_mutated_ = false;
  bool csr_partition_valid_ = false;
  mutable FastSummary fast_summary_{};
};

}  // namespace enzo::particles

namespace enzo::stars {

void InvalidateStarCache() noexcept;
std::uint64_t StarCacheEpoch() noexcept;
int RefreshGlobalStarCountAndMinLifetime(LevelHierarchyEntry *LevelArray[], bool sync_local = true);

}  // namespace enzo::stars

#endif  // ENZO_PARTICLES_RANK_STAR_TABLE_H_
