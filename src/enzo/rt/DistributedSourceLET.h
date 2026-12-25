/***********************************************************************
/
/  DISTRIBUTED BARNES-HUT LOCALLY ESSENTIAL TREE FOR OPTICALLY THIN LW / IR
/
/  PURPOSE:
/    Replaces global `Star *AllStars` O(N_cells * N_stars_global) 1/r^2
/    summation across `Grid_AddH2DissociationFromSources.C` with a
/    Distributed Locally Essential Tree (LET):
/      1. Each rank builds a flat octree over its local LW/IR-emitting
/         `RankStarTable` + `RankActiveParticleTable` / `GlobalRadiationSources`
/         entries (monopole rates kdr2_lw, kdr2_hm, kdr2_h2ii, luminosity-
/         weighted COM, and strict quadrupole-bounded effective multipole
/         diameter s_node = 4.5 * R_max guaranteeing <1% max error at
/         theta_LW = 0.25 and exact point-to-point parity at theta_LW = 0.0).
/      2. Ranks exchange compact depth <= 2 top-tree summaries (<= 73 nodes/rank,
/         aggregating intra-node onto `Topology::node_leader_comm()` when
/         NumberOfProcessors > 256) and fetch refined subtrees / near-field
/         point proxies via 1-round `SparseExchangeNBX` wherever
/         s_node > theta_LW * d_min(com, rank_local_grids).
/      3. Evaluates per-grid CSR `LETSourceProxyPOD` lists directly for both
/         GPU `grid::AddH2DissociationBatch` and CPU `grid::AddH2Dissociation`.
/
************************************************************************/

#ifndef ENZO_RT_DISTRIBUTED_SOURCE_LET_H_
#define ENZO_RT_DISTRIBUTED_SOURCE_LET_H_

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <vector>

#include "EnzoTarget.h"
#include "macros_and_parameters.h"

class grid;
struct LevelHierarchyEntry;

namespace enzo::rt {

inline Real ResolveLWOpeningAngleFromEnv(Real fallback) noexcept {
  const char *env_lw = std::getenv("ENZO_LW_OPENING_ANGLE");
  if (env_lw == nullptr || env_lw[0] == '\0') {
    return fallback;
  }
  char *endptr = nullptr;
  const double parsed = std::strtod(env_lw, &endptr);
  if (endptr == env_lw || !std::isfinite(parsed) || parsed < 0.0) {
    return fallback;
  }
  return static_cast<Real>(parsed);
}

ENZO_BEGIN_DECLARE_TARGET

struct LETSourceProxyPOD {
  Coord px;
  Coord py;
  Coord pz;
  double kdr2_lw;
  double kdr2_hm;
  double kdr2_h2ii;
  double fuv_flux_r2;
};

ENZO_END_DECLARE_TARGET

struct LETLocalOctreeNode {
  Coord com[3] = {static_cast<Coord>(0), static_cast<Coord>(0), static_cast<Coord>(0)};
  Coord com_lw[3] = {static_cast<Coord>(0), static_cast<Coord>(0), static_cast<Coord>(0)};
  Coord com_hm[3] = {static_cast<Coord>(0), static_cast<Coord>(0), static_cast<Coord>(0)};
  Coord com_h2ii[3] = {static_cast<Coord>(0), static_cast<Coord>(0), static_cast<Coord>(0)};
  Coord com_fuv[3] = {static_cast<Coord>(0), static_cast<Coord>(0), static_cast<Coord>(0)};
  Coord box_center[3] = {static_cast<Coord>(0), static_cast<Coord>(0), static_cast<Coord>(0)};
  Coord box_half[3] = {static_cast<Coord>(0), static_cast<Coord>(0), static_cast<Coord>(0)};
  Real eff_size = static_cast<Real>(0);  // 4.5 * max_{c,p} ||x_p - com_c||_2 (0 for 1 point source)
  double kdr2_lw = 0.0;
  double kdr2_hm = 0.0;
  double kdr2_h2ii = 0.0;
  double fuv_flux_r2 = 0.0;
  std::int32_t children[8] = {-1, -1, -1, -1, -1, -1, -1, -1};
  std::int32_t leaf_begin = 0;
  std::int32_t leaf_count = 0;
  std::int32_t depth = 0;
  bool is_leaf = true;
};

struct LETRemoteNode {
  Coord com[3] = {static_cast<Coord>(0), static_cast<Coord>(0), static_cast<Coord>(0)};
  Coord com_lw[3] = {static_cast<Coord>(0), static_cast<Coord>(0), static_cast<Coord>(0)};
  Coord com_hm[3] = {static_cast<Coord>(0), static_cast<Coord>(0), static_cast<Coord>(0)};
  Coord com_h2ii[3] = {static_cast<Coord>(0), static_cast<Coord>(0), static_cast<Coord>(0)};
  Coord com_fuv[3] = {static_cast<Coord>(0), static_cast<Coord>(0), static_cast<Coord>(0)};
  Real eff_size = static_cast<Real>(0);
  double kdr2_lw = 0.0;
  double kdr2_hm = 0.0;
  double kdr2_h2ii = 0.0;
  double fuv_flux_r2 = 0.0;
  PINT sort_id = -1;
  std::int32_t src_rank = 0;
  std::int32_t src_ord = 0;
};

class DistributedSourceLET {
 public:
  static DistributedSourceLET &instance() noexcept;

  void clear() noexcept;
  void invalidate() noexcept { clear(); }

  // Builds or reuses the rank's Locally Essential Tree for the current PhotonTime,
  // opening angle theta_LW, and local evaluation grid set.
  // Collective across MPI_COMM_WORLD when `collective_exchange == true`.
  int ensure_built(grid *const *local_eval_grids, int num_local_eval_grids, FLOAT eval_photon_time,
                   Real theta_lw_override = static_cast<Real>(-1.0),
                   bool collective_exchange = true);

  // Convenience collective builder scanning local grids in LevelArray.
  int ensure_built_for_hierarchy(LevelHierarchyEntry *LevelArray[], FLOAT eval_photon_time,
                                 Real theta_lw_override = static_cast<Real>(-1.0));

  std::uint64_t generation() const noexcept { return generation_; }
  int global_source_count() const noexcept { return global_source_count_; }
  int local_source_count() const noexcept { return static_cast<int>(local_leaves_.size()); }
  bool has_ir_or_h2ii() const noexcept { return global_has_ir_or_h2ii_; }
  bool has_fuv() const noexcept { return global_has_fuv_; }
  Real active_opening_angle() const noexcept { return theta_lw_; }

  // Allows low-rank MPI tests to directly exercise the >256-rank hierarchical
  // `Topology::node_leader_comm()` summary gather/broadcast path.
  void set_hierarchical_summary_min_ranks_for_testing(int min_ranks) noexcept {
    hierarchical_summary_min_ranks_ = min_ranks;
    clear();
  }

  // Appends the Locally Essential proxies (local + remote unified Barnes-Hut octree)
  // for `target_grid` to `out_proxies` and returns the number of proxies appended.
  int collect_for_grid(grid *target_grid, std::vector<LETSourceProxyPOD> &out_proxies) const;

  // Appends the Locally Essential proxies for an arbitrary 3D evaluation bounding box
  // `[bleft, bright]` (e.g., a sub-grid spatial brick of a large grid) to `out_proxies`
  // and returns the number of proxies appended. Thread-safe once `ensure_built` returns.
  int collect_for_box(const Coord bleft[3], const Coord bright[3],
                      std::vector<LETSourceProxyPOD> &out_proxies) const;

 private:
  DistributedSourceLET() = default;

  struct TargetBox3D {
    Coord lo[3] = {static_cast<Coord>(0), static_cast<Coord>(0), static_cast<Coord>(0)};
    Coord hi[3] = {static_cast<Coord>(0), static_cast<Coord>(0), static_cast<Coord>(0)};
  };

  struct LocalPointLeaf {
    Coord pos[3];
    double kdr2_lw;
    double kdr2_hm;
    double kdr2_h2ii;
    double fuv_flux_r2;
    PINT sort_id;
    std::int32_t local_ord;
  };

  void gather_local_luminous_sources(FLOAT eval_photon_time);
  std::int32_t build_octree_recursive(std::vector<int> &indices, std::vector<int> &scratch,
                                      int begin, int end, const Coord box_c[3],
                                      const Coord box_h[3], int depth);
  std::int32_t build_combined_octree_recursive(std::vector<int> &indices, std::vector<int> &scratch,
                                               int begin, int end, const Coord box_c[3],
                                               const Coord box_h[3], int depth);
  void emit_remote_node_proxies(const LETRemoteNode &rn,
                                std::vector<LETSourceProxyPOD> &out_proxies) const;
  void emit_octree_node_proxies(const LETLocalOctreeNode &nd,
                                std::vector<LETSourceProxyPOD> &out_proxies) const;

  std::uint64_t generation_ = 0;
  std::uint64_t cached_star_epoch_ = 0;
  std::uint64_t cached_ap_epoch_ = 0;
  FLOAT cached_photon_time_ = static_cast<FLOAT>(-1.0e30);
  Real theta_lw_ = static_cast<Real>(-1.0);
  bool valid_ = false;
  int global_source_count_ = 0;
  bool global_has_ir_or_h2ii_ = false;
  bool global_has_fuv_ = false;
  std::uint64_t cached_ot_mode_sig_ = 0;
  int hierarchical_summary_min_ranks_ = 257;
  int cached_num_target_boxes_ = -1;
  TargetBox3D cached_target_boxes_[4] = {};

  Coord dom_w_[3] = {static_cast<Coord>(1), static_cast<Coord>(1), static_cast<Coord>(1)};
  bool per_[3] = {false, false, false};

  std::vector<LocalPointLeaf> local_leaves_;
  std::vector<int> leaf_perm_;
  std::vector<LETLocalOctreeNode> local_nodes_;
  std::vector<LETRemoteNode> remote_essential_nodes_;
  std::vector<LETRemoteNode> combined_items_;
  std::vector<int> combined_perm_;
  std::vector<LETLocalOctreeNode> combined_nodes_;
};

}  // namespace enzo::rt

#endif  // ENZO_RT_DISTRIBUTED_SOURCE_LET_H_
