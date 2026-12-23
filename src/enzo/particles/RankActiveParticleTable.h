/***********************************************************************
/
/  PER-MPI-RANK TYPED ACTIVE PARTICLE TABLE (RankActiveParticleTable)
/
/  PURPOSE:
/    Replaces global `ActiveParticleFindAll`, `ActiveParticle_DisableParticle`,
/    `AssignActiveParticlesToGrids`, and the 8 legacy per-grid ActiveParticle
/    transfer files (`CommunicationCollectParticles`, `CommunicationShareActiveParticles`,
/    `CommunicationTransferActiveParticles`, `Grid_CollectActiveParticles`,
/    `Grid_CommunicationTransferActiveParticles`, `Grid_MoveSubgridActiveParticles`,
/    `Grid_TransferSubgridActiveParticles`) with:
/      1. Per-enabled-type contiguous rank-local tables segmented by
/         (level, local_grid_idx) CSR offsets + O(1) PINT lookup.
/      2. Lockstep hierarchical re-binning and single-hop `SparseExchangeNBX`
/         migration using `RankParticleRebin`'s `SubgridClassifyState`
/         (`HierarchyGridLocatorPOD` + `level_mass_scale`) and load-balance
/         slice moves (`migrate_load_balanced_slices`).
/      3. Monotonic 64-bit `NextActiveParticleID` / `NextParticleID` tracking
/         and true deletion (`DeletedParticleRecordPOD` into `.deleted_particles`).
/      4. Distributed AMR refinement-zone deposition and linear-time spatial-hash
/         + 1-hop NBX Double-FOF merging via `DistributedSphereEngine`.
/
************************************************************************/

#ifndef ENZO_PARTICLES_RANK_ACTIVE_PARTICLE_TABLE_H_
#define ENZO_PARTICLES_RANK_ACTIVE_PARTICLE_TABLE_H_

#include <cstddef>
#include <cstdint>
#include <functional>
#include <unordered_map>
#include <utility>
#include <vector>

#include "macros_and_parameters.h"
#include "particles/RankParticleStore.h"

class ActiveParticleType;
class grid;
struct HierarchyEntry;
struct LevelHierarchyEntry;
struct TopGridData;

namespace enzo::particles {

struct SubgridClassifyState;

struct ActiveParticleRemovalAction {
  PINT id = -1;
  PINT merged_into_id = -1;
  Coord death_time = static_cast<Coord>(0);
  Real pre_death_mass_msun = static_cast<Real>(0);
  Real pre_death_code_mass = static_cast<Real>(0);
  std::int32_t enabled_type_id = 0;
  ParticleDeletionReason reason = ParticleDeletionReason::kExplicitRemoval;
};

struct APRefinementZonePOD {
  Coord pos[3];
  Real radius;
};

class RankActiveParticleTable {
 public:
  static RankActiveParticleTable &instance() noexcept;

  void clear() noexcept;

  std::uint64_t epoch() const noexcept { return epoch_; }
  void invalidate_epoch() noexcept { ++epoch_; }

  // Rebuilds per-type (level, local_grid_idx) CSR tables from rank-local grids in LevelArray.
  int sync_from_hierarchy(LevelHierarchyEntry *LevelArray[], int min_level = 0);

  int num_local_grids() const noexcept { return num_local_grids_; }
  grid *local_grid(int local_grid_idx) const noexcept {
    return (local_grid_idx >= 0 && local_grid_idx < static_cast<int>(local_grids_.size()))
               ? local_grids_[static_cast<std::size_t>(local_grid_idx)]
               : nullptr;
  }

  int num_local_total() const noexcept { return total_local_count_; }
  int num_local(int enabled_type_id) const noexcept {
    return (enabled_type_id >= 0 && enabled_type_id < MAX_ACTIVE_PARTICLE_TYPES)
               ? static_cast<int>(entries_[enabled_type_id].size())
               : 0;
  }

  const std::vector<ActiveParticleType *> &entries(int enabled_type_id) const noexcept {
    static const std::vector<ActiveParticleType *> kEmpty;
    return (enabled_type_id >= 0 && enabled_type_id < MAX_ACTIVE_PARTICLE_TYPES)
               ? entries_[enabled_type_id]
               : kEmpty;
  }

  int level_begin(int enabled_type_id, int level) const noexcept {
    return (enabled_type_id >= 0 && enabled_type_id < MAX_ACTIVE_PARTICLE_TYPES && level >= 0 &&
            level < MAX_DEPTH_OF_HIERARCHY)
               ? level_offsets_[enabled_type_id][level]
               : 0;
  }
  int level_end(int enabled_type_id, int level) const noexcept {
    return (enabled_type_id >= 0 && enabled_type_id < MAX_ACTIVE_PARTICLE_TYPES && level >= 0 &&
            level < MAX_DEPTH_OF_HIERARCHY)
               ? level_offsets_[enabled_type_id][level + 1]
               : 0;
  }
  int grid_begin(int enabled_type_id, int local_grid_idx) const noexcept {
    return (enabled_type_id >= 0 && enabled_type_id < MAX_ACTIVE_PARTICLE_TYPES &&
            local_grid_idx >= 0 && local_grid_idx < num_local_grids_)
               ? grid_offsets_[enabled_type_id][static_cast<std::size_t>(local_grid_idx)]
               : 0;
  }
  int grid_end(int enabled_type_id, int local_grid_idx) const noexcept {
    return (enabled_type_id >= 0 && enabled_type_id < MAX_ACTIVE_PARTICLE_TYPES &&
            local_grid_idx >= 0 && local_grid_idx < num_local_grids_)
               ? grid_offsets_[enabled_type_id][static_cast<std::size_t>(local_grid_idx + 1)]
               : 0;
  }

  // O(1) lookup by 64-bit PINT Identifier (nullptr if not present on this rank).
  ActiveParticleType *find_by_id(PINT id, int *out_type_id = nullptr,
                                 int *out_local_grid_idx = nullptr) const noexcept;

  // Collective global count of a specific enabled_type_id (or all types when enabled_type_id < 0).
  int global_count(LevelHierarchyEntry *LevelArray[], int enabled_type_id = -1);

  // Detaches active particles on local grids at levels >= collapse_level before RebuildHierarchy
  // sets LevelArray[collapse_level + 1 ..] = NULL so rebin_and_migrate preserves & rescales them.
  void stash_levels_for_rebuild(LevelHierarchyEntry *LevelArray[], int collapse_level);

  // Snapshots pre-rebuild level per active particle ID (and propagates across NBX rank transfers)
  // so LoadBalancing = 5 attributes active sources exclusively to their true leaf level.
  void snapshot_pre_rebuild_levels(LevelHierarchyEntry *LevelArray[], int min_level = 0);
  void clear_pre_rebuild_levels() noexcept { pre_rebuild_ap_levels_.clear(); }
  int pre_rebuild_level_for_id(PINT id) const noexcept {
    auto it = pre_rebuild_ap_levels_.find(id);
    return (it != pre_rebuild_ap_levels_.end()) ? it->second : -1;
  }

  // Hierarchical re-binning + mass-scaling + single-hop SparseExchangeNBX migration using
  // RankParticleRebin's SubgridClassifyState.
  int rebin_and_migrate(LevelHierarchyEntry *LevelArray[], const SubgridClassifyState &state,
                        bool keep_local_on_static, bool do_mpi_exchange);

  // Whole-grid slice migration during CommunicationLoadBalanceGrids / LoadBalanceHilbertCurve.
  int migrate_load_balanced_slices(HierarchyEntry *const GridHierarchyPointer[],
                                   const int *NewProcessorNumber, int NumberOfGrids);

  // Standalone grid array migration during startup CommunicationPartitionGrid.
  int migrate_standalone_grids(grid *const *Grids, const int *NewProcessorNumber,
                               int NumberOfGrids);

  // Non-destructive gather of ActiveParticles across `OldGrids` onto `NewGrid` (`NewProc`)
  // for non-parallel root-grid output (`CommunicationCombineGrids`).
  int gather_grids_to_target(grid *const *OldGrids, int NumberOfOldGrids, grid *NewGrid,
                             int NewProc);

  // Re-routes any local active particles on `level` whose position moved outside their current
  // grid (e.g. after COM merging) to their covering grid on `level` via 1-hop SparseExchangeNBX.
  int relocate_moved_on_level(LevelHierarchyEntry *LevelArray[], int level, int enabled_type_id);

  // True physical deletion + DeletedParticleRecordPOD graveyard logging into RankParticleStore.
  int apply_removals_collective(const std::vector<ActiveParticleRemovalAction> &local_removals,
                                LevelHierarchyEntry *LevelArray[], int min_level = 0);

  // Distributed AMR must-refine zone deposition via HierarchyAABBIndex + 1-way SparseExchangeNBX.
  int deposit_refinement_zones(LevelHierarchyEntry *LevelArray[], int level,
                               const std::vector<APRefinementZonePOD> &local_zones);

  // Distributed 2-pass spatial-hash + 1-hop NBX FOF merging via DistributedSphereEngine.
  int double_fof_merge(
      LevelHierarchyEntry *LevelArray[], int level, int enabled_type_id, Real linking_length,
      const std::function<void(ActiveParticleType *, ActiveParticleType *)> &merge_pair);

 private:
  RankActiveParticleTable() = default;

  struct EntryLoc {
    int type_id = -1;
    int index_in_type = -1;
    int local_grid_idx = -1;
  };

  struct StashedParticle {
    ActiveParticleType *ptr = nullptr;
    int old_level = 0;
  };

  int run_single_fof_pass(
      LevelHierarchyEntry *LevelArray[], int level, int enabled_type_id, Real linking_length,
      const std::function<void(ActiveParticleType *, ActiveParticleType *)> &merge_pair);

  std::uint64_t epoch_ = 1;
  int num_local_grids_ = 0;
  int total_local_count_ = 0;
  std::vector<grid *> local_grids_;
  std::vector<int> local_grid_levels_;
  std::unordered_map<const grid *, int> grid_to_local_idx_;

  std::vector<ActiveParticleType *> entries_[MAX_ACTIVE_PARTICLE_TYPES];
  int level_offsets_[MAX_ACTIVE_PARTICLE_TYPES][MAX_DEPTH_OF_HIERARCHY + 1] = {};
  std::vector<int> grid_offsets_[MAX_ACTIVE_PARTICLE_TYPES];
  std::unordered_map<PINT, EntryLoc> id_to_loc_;

  // Holds cloned active particles detached before finer-level HierarchyEntry teardown or
  // retained locally during static-nested keep_local_on_static startup.
  std::vector<StashedParticle> stashed_for_rebin_;
  std::unordered_map<PINT, int> pre_rebuild_ap_levels_;
};

}  // namespace enzo::particles

#endif  // ENZO_PARTICLES_RANK_ACTIVE_PARTICLE_TABLE_H_
