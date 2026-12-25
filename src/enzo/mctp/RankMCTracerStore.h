/***********************************************************************
/
/  PER-MPI-RANK STRUCTURE-OF-ARRAYS MONTE CARLO TRACER PARTICLE STORE
/
/  PURPOSE:
/    Manages rank-local per-grid Structure-of-Arrays Monte Carlo tracer
/    particle buckets, pooled host/device directional mass-flux slabs,
/    coarse-to-fine subcycled remaining-mass buffers, globally unique
/    monotonic 64-bit IDs, AMR hierarchy rebuild stashing/prolongation,
/    and SparseExchangeNBX cross-rank grid/load-balance migrations.
/
************************************************************************/

#ifndef ENZO_MCTP_RANK_MC_TRACER_STORE_H_
#define ENZO_MCTP_RANK_MC_TRACER_STORE_H_

#include <cstddef>
#include <cstdint>
#include <mutex>
#include <string>
#include <unordered_map>
#include <vector>

#include "EnzoTarget.h"
#include "mctp/MonteCarloTracerTypes.h"

class grid;
struct HierarchyEntry;
struct LevelHierarchyEntry;
struct TopGridData;
class ExternalBoundary;

namespace enzo::mctp {

struct GridMCTracerBucket {
  std::vector<PINT> unique_id;
  std::vector<PINT> group_id;
  std::vector<PINT> carrier_id;
  std::vector<Coord> pos[3];
  std::vector<Coord> initial_pos[3];
  std::vector<Coord> creation_time;
  std::vector<Real> mass;
  std::vector<Real> attr[kMaxMCTracerAttrs];
  std::vector<std::int32_t> exchange_count;
  std::vector<std::int32_t> accretion_count;
  std::vector<std::int32_t> ejection_count;
  std::vector<std::int32_t> cell_idx;
  std::vector<std::int16_t> old_level;
  std::vector<std::uint8_t> carrier_type;
  std::vector<std::uint8_t> flags;

  // Pooled host/device directional density-flux slabs (size = grid padded cell count).
  Real *h_mass_flux[3] = {nullptr, nullptr, nullptr};
  Real *d_mass_flux[3] = {nullptr, nullptr, nullptr};
  std::size_t flux_slab_bytes = 0;
  int flux_grid_size = 0;
  bool flux_device_valid[3] = {false, false, false};
  bool flux_host_valid[3] = {false, false, false};

  // Active during recursive EvolveLevel(level + 1) subcycling: tracks remaining coarse cell mass.
  std::vector<Real> coarse_remaining_mass;

  std::size_t size() const noexcept { return unique_id.size(); }
  bool empty() const noexcept { return unique_id.empty(); }

  void reserve(std::size_t cap, int num_attrs);
  void clear_tracers() noexcept;
  void append_wire(const MCTracerWirePOD &w, int num_attrs);
  MCTracerWirePOD extract_wire(std::size_t idx, int num_attrs) const noexcept;
  void erase_swap(std::size_t idx, int num_attrs) noexcept;
  void release_flux_slabs() noexcept;
};

class RankMCTracerStore {
 public:
  static RankMCTracerStore &instance() noexcept;

  void clear() noexcept;
  void initialize(int ndim, int num_attrs) noexcept;

  bool is_active() const noexcept;
  bool has_seeded_or_loaded() const noexcept { return seeded_or_loaded_; }
  int rank_ndim() const noexcept { return rank_ndim_; }
  int num_attrs() const noexcept { return num_attrs_; }
  PINT next_unique_id() const noexcept { return next_unique_id_; }
  PINT escaped_count() const noexcept { return escaped_count_; }
  void add_escaped(PINT delta) noexcept { escaped_count_ += delta; }

  PINT allocate_unique_ids_collective(PINT local_count);
  void ensure_next_id_above_hierarchy(LevelHierarchyEntry *LevelArray[]);

  GridMCTracerBucket *find_bucket(const grid *g) noexcept;
  const GridMCTracerBucket *find_bucket(const grid *g) const noexcept;
  GridMCTracerBucket &get_or_create_bucket(grid *g);
  void detach_destroyed_grid(const grid *g) noexcept;

  // Directional mass-flux slab management for hydro solvers (0 B when MC tracers disabled).
  Real *prepare_grid_mass_flux_host(grid *g, int dir, bool zero_init);
  Real *prepare_grid_mass_flux_device(grid *g, int dir, bool zero_init);
  const Real *require_grid_mass_flux_on_host(grid *g, int dir);
  const Real *require_grid_mass_flux_on_device(grid *g, int dir);
  void mark_grid_mass_flux_host_dirty(grid *g) noexcept;
  void mark_grid_mass_flux_device_dirty(grid *g) noexcept;
  void release_grid_mass_flux(grid *g) noexcept;

  // Seeding at startup or AddToRestart across AMR leaf cells, plus restart finalization.
  int seed_initial_tracers(LevelHierarchyEntry *LevelArray[], TopGridData &MetaData);
  int finalize_restart_load(LevelHierarchyEntry *LevelArray[], TopGridData &MetaData);

  // Collective counts and grid metadata sync.
  PINT local_tracer_count() const noexcept;
  PINT global_tracer_count(LevelHierarchyEntry *LevelArray[]) const;
  void local_counts_by_carrier(PINT &gas_out, PINT &star_out, PINT &ap_out) const noexcept;
  void global_counts_by_carrier(LevelHierarchyEntry *LevelArray[], PINT &gas_out, PINT &star_out,
                                PINT &ap_out) const;
  int sync_remote_grid_counts(LevelHierarchyEntry *LevelArray[], int min_level = 0);

  // Carrier co-location tracking and geometry helpers for star / ActiveParticle baryon cycling.
  void note_carrier_tracers_present() noexcept { any_carrier_tracers_ever_ = true; }
  bool has_carrier_tracers_ever() const noexcept { return any_carrier_tracers_ever_; }
  bool is_in_rebuild_stash() const noexcept { return in_rebuild_stash_; }
  int resolve_active_cell_index(grid *g, const Coord pos[3]) const;
  void resolve_cell_center(grid *g, int cell_idx, Coord out_pos[3]) const;
  void sync_local_carrier_positions(LevelHierarchyEntry *LevelArray[], int min_level = 0);
  int reconcile_carrier_locations(LevelHierarchyEntry *LevelArray[]);

  // AMR RebuildHierarchy stash, mass-weighted prolongation, and derefinement flush.
  void stash_levels_for_rebuild(LevelHierarchyEntry *LevelArray[], int collapse_level);
  int prolong_and_commit_subgrids(LevelHierarchyEntry *LevelArray[], const TopGridData *MetaData,
                                  int parent_level);
  int flush_stashed_to_leaf_levels(LevelHierarchyEntry *LevelArray[], const TopGridData *MetaData,
                                   int base_level);
  int redistribute_static_hierarchy(LevelHierarchyEntry *LevelArray[], const TopGridData *MetaData,
                                    int base_level);

  // Grid load-balancing, startup partitioning, and non-parallel combine-grids support.
  int partition_grid_to_subgrids(grid *OldGrid, grid *const *SubGrids, int NumberOfSubgrids);
  int migrate_load_balanced_slices(HierarchyEntry *const GridHierarchyPointer[],
                                   const int *NewProcessorNumber, int NumberOfGrids);
  int migrate_standalone_grids(grid *const *Grids, const int *NewProcessorNumber,
                               int NumberOfGrids);
  int gather_grids_to_target(grid *const *OldGrids, int NumberOfOldGrids, grid *NewGrid,
                             int NewProc);

  // Deferred /RankMCTracers restart source tracking.
  void remember_grid_input_source(grid *g, int disk_grid_id, const char *procfilename);
  void clear_input_sources() noexcept { restart_sources_.clear(); }

  // HDF5 I/O entry points (implemented in MCTracerIO.C).
  int write_grid_hdf5(grid *g, std::int64_t group_id) const;
  int read_grid_hdf5(grid *g, int disk_grid_id, std::int64_t group_id, const char *procfilename,
                     bool read_data);
  int write_rank_mctp_hdf5(std::int64_t file_id, HierarchyEntry *TopGrid) const;
  int read_rank_mctp_hdf5_if_present(HierarchyEntry *TopGrid, TopGridData &MetaData);

  // Thermodynamic history attribute update on leaf cells of `level`.
  int update_level_thermodynamic_history(LevelHierarchyEntry *LevelArray[], int level);

 private:
  RankMCTracerStore() = default;

  struct RestartGridSource {
    grid *grid_ptr = nullptr;
    int disk_grid_id = -1;
    std::string proc_filename;
  };

  int rank_ndim_ = 3;
  int num_attrs_ = 0;
  PINT next_unique_id_ = 1;
  PINT escaped_count_ = 0;
  bool seeded_or_loaded_ = false;
  bool any_carrier_tracers_ever_ = false;
  bool in_rebuild_stash_ = false;

  mutable std::mutex buckets_mtx_;
  std::unordered_map<const grid *, GridMCTracerBucket> buckets_;
  std::vector<MCTracerWirePOD> stashed_for_rebuild_;
  std::vector<MCTracerWirePOD> stashed_carriers_for_rebuild_;
  std::vector<RestartGridSource> restart_sources_;
};

// Level-wide advection and end-of-level finalization (implemented in MCTracerAdvect.C).
int AdvectLevelMCTracers(LevelHierarchyEntry *LevelArray[], TopGridData *MetaData,
                         ExternalBoundary *Exterior, int level, int cycle);
int FinalizeLevelMCTracers(LevelHierarchyEntry *LevelArray[], int level);

}  // namespace enzo::mctp

#endif  // ENZO_MCTP_RANK_MC_TRACER_STORE_H_
