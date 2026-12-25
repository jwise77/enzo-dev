/***********************************************************************
/
/  UNIFIED HIERARCHICAL SPATIAL PARTICLE RE-BINNER & MPI-3 NBX MIGRATOR
/
/  PURPOSE:
/    Replaces legacy four-phase per-grid particle migration (MoveAllParticles,
/    CommunicationCollectParticles, CommunicationTransferParticlesOpt, and
/    CommunicationTransferSubgridParticles) with:
/      1. Compact flat HierarchyGridLocatorPOD (L0 rectilinear GridMap +
/         chaining-mesh sibling lookup + CSR integer parent-cell child AABBs)
/      2. Single-pass GPU (#pragma omp target teams distribute parallel for)
/         and OpenMP CPU classification over [level_offsets_[min_level], N)
/         leaving coarse prefix [0, level_offsets_[min_level]) untouched
/      3. Single-hop MPI-3 SparseExchangeNBX for <1% cross-rank particles
/         (honoring static-nested keep_local_on_static staging)
/      4. Deterministic 2-stage counting + optional 30-bit 3D Morton radix
/         permutation directly on GPU or host SoA channels
/      5. Split-phase ClassifySubgridParticles / CommitClassifiedParticles
/         pre-placement hooks preventing load-balance particle double-hops
/
************************************************************************/

#ifndef ENZO_PARTICLES_RANK_PARTICLE_REBIN_H_
#define ENZO_PARTICLES_RANK_PARTICLE_REBIN_H_

#include <cstddef>
#include <cstdint>
#include <vector>

#include "EnzoTarget.h"
#include "macros_and_parameters.h"

class grid;
struct HierarchyEntry;
struct LevelHierarchyEntry;
struct TopGridData;

namespace enzo::particles {

bool particle_morton_sort_enabled() noexcept;

enum class RebinMode : std::uint8_t {
  kFullHierarchy = 0,
  kParentToSubgrids = 1,
};

struct RebinOptions {
  RebinMode mode = RebinMode::kFullHierarchy;
  bool keep_local_on_static = false;
  bool hold_deep_transit = false;
  bool sync_remote_counts = true;
  bool defer_channel_permute = false;
  int force_morton_sort = -1;  // -1: auto, 0: arrival order, 1: 30-bit Morton sort
};

struct RebinStats {
  int suffix_particles_in = 0;
  int suffix_particles_out = 0;
  int stayed_in_grid = 0;
  int relocated_local = 0;
  int sent_remote = 0;
  int received_remote = 0;
  int held_deep_transit = 0;
  bool ran_on_device = false;
  bool morton_sorted = false;
};

ENZO_BEGIN_DECLARE_TARGET

struct LocatorGridPOD {
  Coord left_edge[3];
  Coord right_edge[3];
  Coord cell_left0[3];
  Coord inv_cw[3];
  Real inv_dx_real[3];
  int start_index[3];
  int end_index[3];
  int active_dims[3];
  int child_bin_dims[3];
  int child_bin_off;  // -1 if direct linear child scan; >= 0 offset into child_bin_offsets
  int level;
  int global_grid_id;
  int proc;
  int child_begin;
  int child_end;
  int parent_loc_idx;
};

struct LocatorChildBoxPOD {
  int si[3];
  int ei[3];
  int child_loc_idx;
};

struct OldGridMapPOD {
  int min_level_loc_idx;
  int exact_loc_idx;
  int old_level;
};

struct ParticleWirePOD {
  Coord pos[3];
  Real vel[3];
  Real attr[MAX_NUMBER_OF_PARTICLE_ATTRIBUTES];
  Real mass;
  PINT id;
  int type;
  int dst_loc_idx;
  std::uint32_t morton_key;
  std::int32_t pre_rebuild_level;
};

ENZO_END_DECLARE_TARGET

struct SubgridClassifyState {
  int min_level = 0;
  int max_level = 0;
  int static_flush_min_level = -1;
  int suffix_begin = 0;
  int suffix_count = 0;
  int num_subgrids = 0;
  bool do_morton_sort = false;
  bool defer_channel_permute = false;
  bool did_inplace_collapse = false;
  bool ran_on_device = false;
  bool valid = false;

  int level_grid_begin[MAX_DEPTH_OF_HIERARCHY + 1] = {};
  Real level_mass_scale[MAX_DEPTH_OF_HIERARCHY][MAX_DEPTH_OF_HIERARCHY] = {};

  std::vector<LocatorGridPOD> grids;
  std::vector<grid *> grid_ptrs;
  std::vector<HierarchyEntry *> grid_entries;
  std::vector<LocatorChildBoxPOD> child_boxes;

  // Per-particle classification outputs for [suffix_begin, suffix_begin + suffix_count).
  std::vector<int> dst_loc_idx;
  std::vector<std::uint32_t> morton_key;
  std::vector<Real> mass_scale;
  std::vector<std::uint8_t> stayed_in_grid;
  int stayed_cnt_precomputed = -1;
  void *d_dst_owned = nullptr;
  std::size_t d_dst_bytes = 0;
  void *d_morton_owned = nullptr;
  std::size_t d_morton_bytes = 0;
  void *d_mass_scale_owned = nullptr;
  std::size_t d_mass_scale_bytes = 0;

  SubgridClassifyState() = default;
  ~SubgridClassifyState();
  SubgridClassifyState(const SubgridClassifyState &) = delete;
  SubgridClassifyState &operator=(const SubgridClassifyState &) = delete;
  SubgridClassifyState(SubgridClassifyState &&) = delete;
  SubgridClassifyState &operator=(SubgridClassifyState &&) = delete;
  void release_device_mass_scale() noexcept;

  // Local particle count landing in each new subgrid on LevelArray[min_level + 1]:
  //   - subgrid_local_particle_counts: leaf particles (pre_rebuild_level <= min_level + 1,
  //     or all entrants when pre_rebuild_level snapshot is inactive).
  //   - subgrid_local_cic_particle_counts: deep-descendant transit particles
  //     (pre_rebuild_level > min_level + 1) billed strictly to cross-level CIC bytes/work (RT-1).
  std::vector<int> subgrid_local_particle_counts;
  std::vector<int> subgrid_local_cic_particle_counts;
  std::vector<int> inplace_base_grid_counts;
};

// Single-pass hierarchical spatial re-binner + single-hop SparseExchangeNBX migrator.
int RebinAndMigrateRankParticles(LevelHierarchyEntry *LevelArray[], const TopGridData *MetaData,
                                 int min_level, const RebinOptions &opts = {},
                                 RebinStats *stats_out = nullptr);

// Split-phase subgrid classification & post-LoadBalancing single-hop commit.
int ClassifySubgridParticles(LevelHierarchyEntry *LevelArray[], const TopGridData *MetaData,
                             int parent_level, SubgridClassifyState &state,
                             int force_morton_sort = -1, int static_flush_min_level = -1);

int CommitClassifiedParticles(LevelHierarchyEntry *LevelArray[], const TopGridData *MetaData,
                              int parent_level, SubgridClassifyState &state,
                              bool keep_local_on_static = false, RebinStats *stats_out = nullptr,
                              bool sync_remote_counts = true, bool hold_deep_transit = false);

// Single coalesced 1-int/grid MPI_Allreduce synchronizing metadata NumberOfParticles on
// non-owning ranks for levels >= min_level (called once at the end of RebuildHierarchy).
int SyncRemoteGridParticleCounts(LevelHierarchyEntry *LevelArray[], int min_level = 0);

// Whole-grid contiguous slice migration for standalone CommunicationLoadBalanceGrids /
// LoadBalanceHilbertCurve calls on store-backed levels.
int MigrateLoadBalancedGridSlices(HierarchyEntry *const GridHierarchyPointer[],
                                  const int *NewProcessorNumber, int NumberOfGrids);

}  // namespace enzo::particles

#endif  // ENZO_PARTICLES_RANK_PARTICLE_REBIN_H_
