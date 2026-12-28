/***********************************************************************
/
/  EPOCH-CACHED PER-LEVEL FLAT LINEAR BVH (LBVH) & ZERO-MPI CONTAINMENT
/
/  PURPOSE:
/    Maintains a 30-bit Morton-sorted flat array-backed bounding-volume
/    hierarchy per AMR level, rebuilt only when level_topology_epoch(L)
/    or level grid geometry changes. Provides:
/      1. O(log N_grids + k) periodic-aware sphere-grid and AABB-grid
/         intersection queries (active or ghost-padded reach).
/      2. Zero-MPI SphereContained(level, pos, radius): exact octant/plane-
/         splitting AABB union coverage by default, plus an opt-in legacy
/         8-corner parity mode (ENZO_STAR_LEGACY_SPHERE_CORNERS=1 or
/         StarOverlapMode == 1).
/      3. Remote-rank ball intersection lookup for 1-hop SparseExchangeNBX
/         spatial-hash candidate merging.
/
************************************************************************/

#ifndef ENZO_PARTICLES_HIERARCHY_AABB_INDEX_H_
#define ENZO_PARTICLES_HIERARCHY_AABB_INDEX_H_

#include <cstddef>
#include <cstdint>
#include <vector>

#include "macros_and_parameters.h"

class grid;
struct LevelHierarchyEntry;

namespace enzo::particles {

struct HierarchyGridLeafPOD {
  Coord left_edge[3];
  Coord right_edge[3];
  Coord ghost_left[3];
  Coord ghost_right[3];
  Coord dx[3];
  int dims[3];
  int start_index[3];
  int end_index[3];
  int global_grid_id;
  int level_order_idx;
  int owner_proc;
  int local_grid_idx;  // >= 0 if owner_proc == MyProcessorNumber, else -1
  std::uint32_t morton_key;
  grid *grid_ptr;
  LevelHierarchyEntry *lhe_ptr;
};

struct FlatBVHNodePOD {
  Coord bmin[3];
  Coord bmax[3];
  Coord gmin[3];
  Coord gmax[3];
  int left_child;   // >= 0 internal child node index; < 0 encoded leaf ~(leaf_idx)
  int right_child;  // >= 0 internal child node index; -1 for single-leaf root
};

class HierarchyAABBIndex {
 public:
  static HierarchyAABBIndex &instance() noexcept;

  // Ensures levels [min_level, max_level] are built and fresh against LevelArray.
  void ensure_built(LevelHierarchyEntry *const LevelArray[], int min_level = 0,
                    int max_level = MAX_DEPTH_OF_HIERARCHY - 1);

  void invalidate_all() noexcept;
  void invalidate_level(int level) noexcept;

  int rank_ndim() const noexcept { return ndim_; }
  int max_populated_level() const noexcept { return max_populated_level_; }
  int num_grids_on_level(int level) const noexcept;
  Coord level_cell_width(int level) const noexcept;
  const std::vector<HierarchyGridLeafPOD> &level_leaves(int level) const noexcept;

  // Appends indices into level_leaves(level) for all grids overlapping the
  // periodic-aware sphere (pos, radius). When include_ghost_reach is true, tests
  // against ghost_left/ghost_right (GridLeftEdge - ngh*dx .. GridRightEdge + ngh*dx).
  void query_overlapping_grids(int level, const Coord pos[3], Coord radius,
                               bool include_ghost_reach, std::vector<int> &leaf_indices_out) const;

  // Zero-MPI containment test for cube [pos - margin_factor*radius, pos + margin_factor*radius]
  // against the union of active grid AABBs on `level`.
  // force_legacy_corners: -1 = auto (exact union unless ENZO_STAR_LEGACY_SPHERE_CORNERS=1 or
  // StarOverlapMode == 1), 0 = exact AABB union subtraction, 1 = legacy 2^ndim corner check.
  bool sphere_contained(int level, const Coord pos[3], Real radius,
                        Real margin_factor = static_cast<Real>(1.21),
                        int force_legacy_corners = -1) const;

  // Collects sorted unique remote MPI ranks (owner_proc != MyProcessorNumber) owning at least
  // one grid across [min_level, max_level] within `radius` of `pos` (periodic-aware).
  void query_remote_ranks_in_ball(int min_level, int max_level, const Coord pos[3], Coord radius,
                                  bool include_ghost_reach,
                                  std::vector<int> &remote_ranks_out) const;

  // Returns true if point `pt` lies inside the active interior of any grid on `level`.
  bool point_in_any_grid(int level, const Coord pt[3]) const noexcept;

 private:
  struct LevelTree {
    std::uint64_t built_topology_epoch = 0;
    std::uint64_t built_store_epoch = 0;
    std::uint64_t geometry_fingerprint = 0;
    LevelHierarchyEntry *built_head = nullptr;
    grid *built_head_grid = nullptr;
    std::uint64_t built_head_instance_id = 0;
    grid *built_local_grid = nullptr;
    std::uint64_t built_local_instance_id = 0;
    bool built_has_no_local_grids = false;
    int num_grids = 0;
    Coord dx0 = static_cast<Coord>(0);
    bool valid = false;
    std::vector<HierarchyGridLeafPOD> leaves;
    std::vector<FlatBVHNodePOD> nodes;
  };

  void rebuild_level(int level, LevelHierarchyEntry *head);
  int build_bvh_recursive(LevelTree &tree, int begin, int end);

  int ndim_ = 3;
  int max_populated_level_ = -1;
  Coord domain_left_[3] = {static_cast<Coord>(0), static_cast<Coord>(0), static_cast<Coord>(0)};
  Coord domain_right_[3] = {static_cast<Coord>(1), static_cast<Coord>(1), static_cast<Coord>(1)};
  Coord domain_width_[3] = {static_cast<Coord>(1), static_cast<Coord>(1), static_cast<Coord>(1)};
  bool periodic_[3] = {false, false, false};
  LevelTree levels_[MAX_DEPTH_OF_HIERARCHY];
};

bool legacy_sphere_corners_enabled() noexcept;

}  // namespace enzo::particles

#endif  // ENZO_PARTICLES_HIERARCHY_AABB_INDEX_H_
