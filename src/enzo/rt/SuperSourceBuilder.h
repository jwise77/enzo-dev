/***********************************************************************
/
/  FLAT MORTON/LBVH SUPERSOURCE TREE BUILDER, RAMPED SUB-CELL BIRTH
/  COALESCING, & TWO-TIER DISTRIBUTED CLUSTERING CACHE
/  (PR 12: perf/moray-rt-load-balancing)
/
/  PURPOSE:
/    1. Single-source instantaneous source ramping (ComputeSourceRampPercent)
/       and ramped sub-cell birth coalescing (CoalesceSubCellSources) grouping
/       co-located sources (Delta r <= 0.5 * dx_finest) with matching SED and
/       beam orientation before Shine() and tree construction.
/    2. Flat pointer-free Morton/LBVH SuperSourceTable construction (< 0.5 ms
/       on 10^5 sources, zero qsort or per-node heap allocations) enforcing a
/       cell-scale merge-sphere floor r_merge >= max(alpha * R_clust, 1.5 * dx)
/       and collapsing sub-resolution child splits directly into their parent
/       to eliminate multi-pause cell-0 thrashing.
/    3. Substep caching of SuperSourceTable + persistent GPU d_ss_slab across
/       all K_sub substeps inside EvolvePhotons, O(N_grids + N_s) cached
/       ReassignSuperSources, and Two-Tier PR 10E distributed assembly.
/
/    Never include this header from macros_and_parameters.h, Grid.h, or
/    global_data.h.
/
************************************************************************/

#ifndef ENZO_RT_SUPER_SOURCE_BUILDER_H_
#define ENZO_RT_SUPER_SOURCE_BUILDER_H_

#include <array>
#include <cstddef>
#include <cstdint>
#include <vector>

#include "EnzoTarget.h"
#include "EnzoTypes.h"
#include "RadiativeTransferRayTables.h"

class grid;
struct HierarchyEntry;
struct LevelHierarchyEntry;
struct RadiationSourceEntry;
struct SuperSourceEntry;

namespace enzo::graph {
struct MorayGpuEmitBinPOD;
}

namespace enzo::rt {

// Target-region helper mapping 3D ray directions to base-48 HEALPix nest cone indices.
ENZO_BEGIN_DECLARE_TARGET

inline constexpr int kHealpixBaseCones = 48;
inline constexpr int kMaxInlineEmitterBins = 16;

// Maps ray direction (vx, vy, vz) (arbitrary positive length; non-positive returns 0) to its
// level-1 HEALPix NEST cone index in [0, kHealpixBaseCones - 1]. Pure host/device inline helper
// with no heap allocations.
inline int HealpixBaseCone48(double vx, double vy, double vz) noexcept {
  const double len2 = vx * vx + vy * vy + vz * vz;
  if (!(len2 > 0.0)) {
    return 0;
  }
  const std::int64_t pix = enzo_rt::Vec2PixNest64Inline(2, vx, vy, vz);
  if (pix < 0) {
    return 0;
  }
  if (pix >= kHealpixBaseCones) {
    return kHealpixBaseCones - 1;
  }
  return static_cast<int>(pix);
}

ENZO_END_DECLARE_TARGET

// Single-source instantaneous luminosity ramp factor shared by CoalesceSubCellSources and Shine().
double ComputeSourceRampPercent(int src_type, int episodic_type_code, enzo::Coord photon_time,
                                enzo::Real dt_photon, enzo::Real creation_time,
                                enzo::Real ramp_time) noexcept;

struct RawEmitterInput {
  enzo::Coord pos[3] = {static_cast<enzo::Coord>(0), static_cast<enzo::Coord>(0),
                        static_cast<enzo::Coord>(0)};
  enzo::Real orientation[3] = {static_cast<enzo::Real>(0), static_cast<enzo::Real>(0),
                               static_cast<enzo::Real>(1)};
  double base_luminosity = 0.0;
  double eff_luminosity = 0.0;
  enzo::Real lw_luminosity = static_cast<enzo::Real>(0);
  enzo::Real host_dx = static_cast<enzo::Real>(1);
  int host_level = -1;
  int host_grid_id = -1;
  int host_flat_id = -1;
  int owner_rank = 0;
  int src_type = 0;
  int energy_bins = 0;
  std::array<enzo::Real, kMaxInlineEmitterBins> energy{};
  std::array<enzo::Real, kMaxInlineEmitterBins> sed{};
  RadiationSourceEntry *raw_rs = nullptr;
};

// Builds a normalized RawEmitterInput from a legacy RadiationSourceEntry with consistent
// instantaneous source ramping applied to both `eff_luminosity` and `lw_luminosity`.
RawEmitterInput BuildRawEmitterFromRadiationSource(RadiationSourceEntry *rs, grid *host_grid,
                                                   enzo::Coord photon_time, enzo::Real dt_photon,
                                                   int owner_rank);

// Fixed-size MPI-serializable coalesced emitter POD (supports up to 16 SED energy bins inline,
// covering 100% of Enzo Pop II / Pop III / SmartStar / X-ray / multi-group SEDs).
struct CoalescedEmitter {
  enzo::Coord pos[3] = {static_cast<enzo::Coord>(0), static_cast<enzo::Coord>(0),
                        static_cast<enzo::Coord>(0)};
  enzo::Real orientation[3] = {static_cast<enzo::Real>(0), static_cast<enzo::Real>(0),
                               static_cast<enzo::Real>(1)};
  double eff_luminosity = 0.0;
  enzo::Real lw_luminosity = static_cast<enzo::Real>(0);
  enzo::Real host_dx = static_cast<enzo::Real>(1);
  std::int32_t host_level = -1;
  std::int32_t host_grid_id = -1;
  std::int32_t host_flat_id = -1;
  std::int32_t owner_rank = 0;
  std::int32_t src_type = 0;
  std::int32_t energy_bins = 0;
  std::int32_t super_source_id = -1;
  std::int32_t merged_member_count = 1;
  std::array<enzo::Real, kMaxInlineEmitterBins> energy{};
  std::array<enzo::Real, kMaxInlineEmitterBins> sed{};
};

struct SuperSourceLeafInput {
  enzo::Coord pos[3] = {static_cast<enzo::Coord>(0), static_cast<enzo::Coord>(0),
                        static_cast<enzo::Coord>(0)};
  double eff_luminosity = 0.0;
  enzo::Real lw_luminosity = static_cast<enzo::Real>(0);
  enzo::Real host_dx = static_cast<enzo::Real>(1);
  std::int32_t owner_rank = 0;
  std::int32_t local_emitter_idx = -1;
  std::int32_t host_flat_id = -1;
  std::int32_t is_replicated = 0;
};

// Groups sub-cell co-located sources (same finest host cell & centroid distance <= 0.5 * host_dx)
// with matching energy bins and beam orientation, weighting positions and SEDs by instantaneous
// ramped luminosity L_eff(t).
void CoalesceSubCellSources(const std::vector<RawEmitterInput> &raw_sources, int beamed_type_code,
                            bool enable_subcell_coalescing,
                            std::vector<CoalescedEmitter> &out_emitters);

// Builds a flat topological SuperSourceTable (`0 <= ParentID[sid] < sid`) + optional contiguous
// `SuperSourceEntry` arena in O(N) via 63-bit Morton radix sort + bottom-up reduction.
// Enforces cell-scale merge floor `r_merge >= max(alpha_merge * R_raw, 1.5 * min_host_dx)` when
// `enable_cell_floor == true` and collapses sub-resolution child splits directly into their parent.
// Writes each input leaf's finest assigned `SuperSourceID` into `out_leaf_super_source_id`.
void BuildFlatSuperSourceTable(const SuperSourceLeafInput *leaves, int num_leaves,
                               const enzo::Coord domain_left[3], const enzo::Coord domain_right[3],
                               enzo::Real merge_radius_factor, bool enable_cell_floor, int my_rank,
                               enzo_rt::SuperSourceTable &out_table,
                               std::vector<std::int32_t> &out_leaf_super_source_id,
                               std::vector<SuperSourceEntry> *out_entry_arena = nullptr);

// Shared span-based HEALPix ray emitter used by both `grid::Shine` (arbitrary bin counts) and
// `ShineCoalescedEmitter` (coalesced inline bins + optional parallax-aware 48-cone sharding).
int EmitPhotonRaysFromSpectrum(grid *host_grid, const enzo::Coord src_pos[3], int src_type,
                               const enzo::Real orientation[3], double eff_luminosity,
                               int energy_bins, const enzo::Real *energy, const enzo::Real *sed,
                               enzo::Real fallback_dx, std::int32_t ss_id,
                               const enzo_rt::SuperSourceTable *ss_table, int num_replicas = 1,
                               int my_replica_slot = 0,
                               const std::uint8_t *cone_to_replica = nullptr);

// Emits HEALPix rays for a CoalescedEmitter onto `host_grid->ReturnPhotonPackages()`.
// When `num_replicas > 1`, emits ONLY rays whose post-parallax leaf merge-sphere base-48 cone
// (when `emitter.super_source_id >= 0`) or initial direction base-48 cone maps to
// `cone_to_replica[cone48] == my_replica_slot`!
int ShineCoalescedEmitter(grid *host_grid, const CoalescedEmitter &emitter,
                          const enzo_rt::SuperSourceTable *ss_table, int num_replicas = 1,
                          int my_replica_slot = 0, const std::uint8_t *cone_to_replica = nullptr);

// Converts an isotropic coalesced emitter (src_type != Beamed, SourceRadius == 0, non-sharded)
// into compact `MorayGpuEmitBinPOD` descriptors for direct GPU HEALPix emission in VRAM.
int AppendCoalescedEmitterGpuBins(int host_flat_id, const CoalescedEmitter &emitter,
                                  const enzo_rt::SuperSourceTable *ss_table,
                                  std::vector<enzo::graph::MorayGpuEmitBinPOD> &out_bins,
                                  std::int64_t &io_total_rays);

// Persistent substep-cached SuperSourceTable & GPU device view manager.
class SuperSourceManager {
 public:
  static SuperSourceManager &instance() noexcept;

  void Clear() noexcept;

  bool OwnsTreePointer(const SuperSourceEntry *ptr) const noexcept;

  // Builds (or reuses cached) flat SuperSourceTable across substeps of EvolvePhotons, binds
  // `super_source_id` on `local_emitters` (and `RS->SuperSource` when `raw_rs != nullptr`),
  // updates `SourceClusteringTree` / `OldSourceClusteringTree`, and runs O(N_grids + N_s)
  // ReassignSuperSources when carry-over photons exist.
  int EnsureBuiltForSubstep(std::vector<CoalescedEmitter> &local_emitters,
                            const std::vector<RawEmitterInput> *raw_inputs,
                            const std::uint8_t *grid_is_replicated, int total_flat_grids,
                            LevelHierarchyEntry *LevelArray[], bool force_rebuild,
                            bool emitters_are_rank_partitioned = true);

  // Legacy entrypoint bridge called by CreateSourceClusteringTree(0, NULL, LevelArray).
  int BuildFromGlobalRadiationSources(LevelHierarchyEntry *LevelArray[]);

  // Finds finest SuperSourceID in `table` enclosing `(pos, radius)`.
  static std::int32_t FindLeafIDInTable(const enzo_rt::SuperSourceTable &table,
                                        const enzo::Coord pos[3], enzo::Coord radius,
                                        enzo::Real merge_radius_factor,
                                        const enzo::Coord domain_left[3],
                                        const enzo::Coord domain_right[3],
                                        bool periodic_bc) noexcept;

  // Cached GPU device view of the current SuperSourceTable (0 H2D bytes on substeps 2..K_sub!).
  enzo_rt::SuperSourceDeviceView EnsureDeviceView();
  void ReleaseDeviceView() noexcept;

  const enzo_rt::SuperSourceTable &current_table() const noexcept { return current_table_; }
  const enzo_rt::SuperSourceTable &previous_table() const noexcept { return prev_table_; }
  std::uint64_t generation() const noexcept { return generation_; }
  bool valid() const noexcept { return valid_; }

 private:
  SuperSourceManager() = default;

  struct CachedEmitterBinding {
    std::int32_t host_flat_id = -1;
    enzo::Coord pos[3] = {static_cast<enzo::Coord>(0), static_cast<enzo::Coord>(0),
                          static_cast<enzo::Coord>(0)};
    double eff_luminosity = 0.0;
    double lw_luminosity = 0.0;
    enzo::Real host_dx = static_cast<enzo::Real>(0);
    int owner_rank = -1;
    std::uint8_t is_replicated = 0;
    std::int32_t super_source_id = -1;
  };

  int ReassignCarryoverPhotons(LevelHierarchyEntry *LevelArray[]);

  enzo_rt::SuperSourceTable current_table_;
  enzo_rt::SuperSourceTable prev_table_;
  std::vector<SuperSourceEntry> current_arena_;
  std::vector<SuperSourceEntry> prev_arena_;
  std::vector<CachedEmitterBinding> cached_bindings_;
  bool cached_enable_floor_ = false;
  enzo::Real cached_merge_radius_ = static_cast<enzo::Real>(0);

  void *d_ss_slab_ = nullptr;
  void *h_ss_slab_ = nullptr;
  std::size_t d_ss_bytes_ = 0;
  std::size_t d_ss_cap_ = 0;
  std::uint64_t d_ss_busy_epoch_ = 0;
  std::uint64_t d_cached_gen_ = 0;
  int d_cached_dev_ = -1;
  enzo_rt::SuperSourceDeviceView d_view_{};

  std::uint64_t generation_ = 0;
  bool valid_ = false;
};

}  // namespace enzo::rt

#endif  // ENZO_RT_SUPER_SOURCE_BUILDER_H_
