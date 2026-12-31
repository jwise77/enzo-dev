/***********************************************************************
/
/  EPOCH-CACHED PER-LEVEL FLAT LINEAR BVH (LBVH) & ZERO-MPI CONTAINMENT
/
************************************************************************/

#include "particles/HierarchyAABBIndex.h"
#include "particles/EnzoMorton3D.h"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <cstring>

#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "Hierarchy.h"
#include "LevelHierarchy.h"
#include "StarParticleData.h"
#include "mpi/EnzoMpiNeighborhood.h"
#include "particles/RankParticleStore.h"

namespace enzo::particles {

namespace {

// Quantizes a grid centroid `c` (code length units) within [dleft, dleft + dwidth] into
// 10-bit coordinates [0, 1023] per active axis and returns the MSB-first 30-bit Morton key
// (X-Y-Z priority for Karras LBVH splits). Non-positive widths and NaNs clamp to 0; upper-bound
// values clamp to 0.9999999 so multiplication by 1024 stays within [0, 1023].
std::uint32_t morton3d_from_centroid(const Coord c[3], const Coord dleft[3], const Coord dwidth[3],
                                     int ndim) noexcept {
  std::uint32_t q[3] = {0U, 0U, 0U};
  for (int d = 0; d < ndim && d < 3; ++d) {
    double frac = 0.0;
    if (dwidth[d] > static_cast<Coord>(0)) {
      frac = static_cast<double>((c[d] - dleft[d]) / dwidth[d]);
    }
    if (!(frac >= 0.0)) {
      frac = 0.0;
    } else if (frac >= 1.0) {
      frac = 0.9999999;
    }
    const int qi = static_cast<int>(frac * 1024.0);
    q[d] = static_cast<std::uint32_t>((qi < 0) ? 0 : ((qi > 1023) ? 1023 : qi));
  }
  return encode_morton30_xyz_msb(q[0], q[1], q[2]);
}

std::uint64_t fnv1a_mix_u64(std::uint64_t h, std::uint64_t v) noexcept {
  h ^= v;
  h *= 1099511628211ULL;
  return h;
}

// Computes a 64-bit FNV-1a fingerprint over one AMR level's linked list to detect topology
// relinking, owner/ID shifts, particle-store rebinding, or grid-edge movement without MPI.
// Writes the live-grid count to `count_out` and the first live grid's rank to `ndim_out`
// (left unchanged if the level has no live grids). Host-only, read-only traversal.
std::uint64_t compute_level_fingerprint(LevelHierarchyEntry *head, int &count_out,
                                        int &ndim_out) noexcept {
  // FNV-1a 64-bit offset basis; mix link pointers before the null-grid guard so empty wrapper
  // node changes also alter the fingerprint.
  std::uint64_t h = 14695981039346656037ULL;
  int cnt = 0;
  int rank_found = 0;
  for (LevelHierarchyEntry *cur = head; cur != nullptr; cur = cur->NextGridThisLevel) {
    h = fnv1a_mix_u64(h, reinterpret_cast<std::uintptr_t>(cur));
    h = fnv1a_mix_u64(h, reinterpret_cast<std::uintptr_t>(cur->GridHierarchyEntry));
    h = fnv1a_mix_u64(
        h, reinterpret_cast<std::uintptr_t>((cur->GridHierarchyEntry != nullptr)
                                                ? cur->GridHierarchyEntry->NextGridNextLevel
                                                : nullptr));
    grid *g = cur->GridData;
    if (g == nullptr) {
      continue;
    }
    int grank = 3;
    int gdims[MAX_DIMENSION] = {1, 1, 1};
    Coord gl[MAX_DIMENSION] = {0, 0, 0};
    Coord gr[MAX_DIMENSION] = {0, 0, 0};
    g->ReturnGridInfo(&grank, gdims, gl, gr);
    if (cnt == 0) {
      rank_found = grank;
    }
    // Mix live-grid links, owner rank, global grid ID, and particle-store slice slot (-1 when
    // not store-backed) so in-place slot rebinding invalidates cached `local_grid_idx` leaves.
    h = fnv1a_mix_u64(h, reinterpret_cast<std::uintptr_t>(cur));
    h = fnv1a_mix_u64(h, reinterpret_cast<std::uintptr_t>(cur->GridHierarchyEntry));
    h = fnv1a_mix_u64(
        h, reinterpret_cast<std::uintptr_t>((cur->GridHierarchyEntry != nullptr)
                                                ? cur->GridHierarchyEntry->NextGridNextLevel
                                                : nullptr));
    h = fnv1a_mix_u64(h, reinterpret_cast<std::uintptr_t>(g));
    h = fnv1a_mix_u64(
        h, static_cast<std::uint64_t>(static_cast<std::uint32_t>(g->ReturnProcessorNumber())));
    h = fnv1a_mix_u64(h, static_cast<std::uint64_t>(static_cast<std::uint32_t>(g->GetGridID())));
    const int store_slice_idx =
        g->IsStoreBackedParticleSlice() ? g->GetParticleStoreLocalGridIdx() : -1;
    h = fnv1a_mix_u64(h, static_cast<std::uint64_t>(static_cast<std::uint32_t>(store_slice_idx)));
    // Widen grid edges (code length units) to IEEE-754 double and hash raw bit patterns so
    // exact boundary moves are detected identically across Coord precisions.
    for (int d = 0; d < grank && d < 3; ++d) {
      std::uint64_t bits_l = 0;
      std::uint64_t bits_r = 0;
      const double dl = static_cast<double>(gl[d]);
      const double dr = static_cast<double>(gr[d]);
      std::memcpy(&bits_l, &dl, sizeof(double));
      std::memcpy(&bits_r, &dr, sizeof(double));
      h = fnv1a_mix_u64(h, bits_l);
      h = fnv1a_mix_u64(h, bits_r);
    }
    ++cnt;
  }
  count_out = cnt;
  if (rank_found > 0) {
    ndim_out = rank_found;
  }
  return h;
}

struct QueryBox3D {
  Coord lo[3];
  Coord hi[3];
};

// Returns true if two `ndim`-dimensional AABBs (code length units) intersect; touching faces
// (`==`) count as overlapping.
bool boxes_overlap(const Coord a_lo[3], const Coord a_hi[3], const Coord b_lo[3],
                   const Coord b_hi[3], int ndim) noexcept {
  for (int d = 0; d < ndim; ++d) {
    if (a_hi[d] < b_lo[d] || a_lo[d] > b_hi[d]) {
      return false;
    }
  }
  return true;
}

// Returns true if `b` spans strictly more than `eps` (code length units) along every active
// axis `0..ndim-1`, culling degenerate slivers produced by AABB subtraction.
bool box_has_positive_volume(const QueryBox3D &b, int ndim, Coord eps) noexcept {
  for (int d = 0; d < ndim; ++d) {
    if (b.hi[d] - b.lo[d] <= eps) {
      return false;
    }
  }
  return true;
}

// Subtracts grid AABB [g_lo, g_hi] from query sub-box `in`, appending up to 2*ndim
// remaining uncovered sub-boxes into `out`.
void subtract_aabb_from_box(const QueryBox3D &in, const Coord g_lo[3], const Coord g_hi[3],
                            int ndim, Coord eps, std::vector<QueryBox3D> &out) {
  for (int d = 0; d < ndim; ++d) {
    if (g_hi[d] <= in.lo[d] + eps || g_lo[d] >= in.hi[d] - eps) {
      out.push_back(in);
      return;
    }
  }
  QueryBox3D rem = in;
  for (int d = 0; d < ndim; ++d) {
    if (g_lo[d] > rem.lo[d] + eps) {
      QueryBox3D left_piece = rem;
      left_piece.hi[d] = g_lo[d];
      if (box_has_positive_volume(left_piece, ndim, eps)) {
        out.push_back(left_piece);
      }
      rem.lo[d] = g_lo[d];
    }
    if (g_hi[d] < rem.hi[d] - eps) {
      QueryBox3D right_piece = rem;
      right_piece.lo[d] = g_hi[d];
      if (box_has_positive_volume(right_piece, ndim, eps)) {
        out.push_back(right_piece);
      }
      rem.hi[d] = g_hi[d];
    }
  }
}

}  // namespace

// Returns whether legacy 2^ndim corner-only containment parity mode is enabled. A non-empty
// ENZO_STAR_LEGACY_SPHERE_CORNERS env var overrides `StarOverlapMode == 1` (nonzero enables).
bool legacy_sphere_corners_enabled() noexcept {
  if (const char *env = std::getenv("ENZO_STAR_LEGACY_SPHERE_CORNERS")) {
    if (env[0] != '\0') {
      return std::atoi(env) != 0;
    }
  }
  return StarOverlapMode == 1;
}

HierarchyAABBIndex &HierarchyAABBIndex::instance() noexcept {
  static HierarchyAABBIndex idx;
  return idx;
}

void HierarchyAABBIndex::invalidate_all() noexcept {
  for (int l = 0; l < MAX_DEPTH_OF_HIERARCHY; ++l) {
    levels_[l].valid = false;
  }
  max_populated_level_ = -1;
}

void HierarchyAABBIndex::invalidate_level(int level) noexcept {
  if (level >= 0 && level < MAX_DEPTH_OF_HIERARCHY) {
    levels_[level].valid = false;
  }
}

int HierarchyAABBIndex::num_grids_on_level(int level) const noexcept {
  if (level < 0 || level >= MAX_DEPTH_OF_HIERARCHY || !levels_[level].valid) {
    return 0;
  }
  return levels_[level].num_grids;
}

Coord HierarchyAABBIndex::level_cell_width(int level) const noexcept {
  if (level < 0 || level >= MAX_DEPTH_OF_HIERARCHY || !levels_[level].valid) {
    return static_cast<Coord>(0);
  }
  return levels_[level].dx0;
}

// Returns the Morton-sorted leaf vector for `level`, or a static empty vector when `level` is
// out of bounds or invalidated. Caller must run `ensure_built` for the current epoch first.
const std::vector<HierarchyGridLeafPOD> &HierarchyAABBIndex::level_leaves(
    int level) const noexcept {
  static const std::vector<HierarchyGridLeafPOD> kEmpty;
  if (level < 0 || level >= MAX_DEPTH_OF_HIERARCHY || !levels_[level].valid) {
    return kEmpty;
  }
  return levels_[level].leaves;
}

// Synchronizes cached per-level LBVHs over [min_level, max_level] (clamped to hierarchy bounds)
// against `LevelArray` using DomainLeftEdge/DomainRightEdge (code length) and periodicity.
// Invalidates all levels if domain bounds or periodicity change, clears empty levels across the
// full hierarchy depth, rebuilds any level whose topology epoch, grid count, or geometry
// fingerprint changed, and updates `max_populated_level_`. Zero MPI, host-only, mutates cache.
void HierarchyAABBIndex::ensure_built(LevelHierarchyEntry *const LevelArray[], int min_level,
                                      int max_level) {
  const int l0 = std::max(0, min_level);
  const int l1 = std::min(MAX_DEPTH_OF_HIERARCHY - 1, max_level);

  int detected_ndim = 0;
  for (int l = 0; l < MAX_DEPTH_OF_HIERARCHY; ++l) {
    if (LevelArray[l] != nullptr && LevelArray[l]->GridData != nullptr) {
      int gr = 3;
      int gd[MAX_DIMENSION] = {1, 1, 1};
      Coord gl[MAX_DIMENSION] = {0, 0, 0};
      Coord grt[MAX_DIMENSION] = {0, 0, 0};
      LevelArray[l]->GridData->ReturnGridInfo(&gr, gd, gl, grt);
      detected_ndim = gr;
      break;
    }
  }
  if (detected_ndim > 0) {
    ndim_ = detected_ndim;
  }

  // Refresh cached domain extents and periodicity (code length units); invalidate all levels if
  // any axis shifted because Morton keys and periodic shifts depend on global box geometry.
  bool domain_changed = false;
  for (int d = 0; d < 3; ++d) {
    const Coord dl = (d < ndim_) ? DomainLeftEdge[d] : static_cast<Coord>(0);
    const Coord dr = (d < ndim_) ? DomainRightEdge[d] : static_cast<Coord>(1);
    const Coord dw = (dr > dl) ? (dr - dl) : static_cast<Coord>(1);
    const bool per = (d < ndim_) && IsDomainPeriodicAxis(d);
    if (dl != domain_left_[d] || dr != domain_right_[d] || per != periodic_[d]) {
      domain_changed = true;
    }
    domain_left_[d] = dl;
    domain_right_[d] = dr;
    domain_width_[d] = dw;
    periodic_[d] = per;
  }
  if (domain_changed) {
    invalidate_all();
  }

  // Invalidate any empty/derefined levels across the entire hierarchy depth so dangling grid_ptr
  // leaves can never survive partial-range ensure_built calls, and refresh [l0, l1] trees.
  const auto &pstore = RankParticleStore::instance();
  const bool pstore_init = pstore.is_initialized();
  for (int l = 0; l < MAX_DEPTH_OF_HIERARCHY; ++l) {
    if (LevelArray[l] == nullptr) {
      if (levels_[l].valid) {
        rebuild_level(l, nullptr);
      }
      continue;
    }
    if (l >= l0 && l <= l1) {
      LevelHierarchyEntry *head = LevelArray[l];
      const std::uint64_t topo_ep = enzo::mpi::level_topology_epoch(l);
      const std::uint64_t lvl_store_ep = pstore_init ? (pstore.level_layout_epoch(l) + 1u) : 0u;
      LevelTree &tree = levels_[l];
      // O(1) per-level epoch fast-path when RankParticleStore manages this hierarchy and neither
      // topology epoch, per-level store layout epoch, nor level head identity changed (grid
      // destruction invalidates `tree.valid` directly in grid::~grid()). Uses a locally-owned
      // witness grid so all N MPI ranks hit O(1) while rejecting synthetic non-store LevelArrays.
      const std::uint64_t head_inst_id =
          (head->GridData != nullptr) ? head->GridData->GetGridInstanceID() : 0u;
      bool level_in_store = false;
      const bool epochs_match =
          (lvl_store_ep > 0u && tree.valid && tree.built_topology_epoch == topo_ep &&
           tree.built_store_epoch == lvl_store_ep && tree.built_head == head &&
           tree.built_head_grid == head->GridData && tree.built_head_instance_id == head_inst_id);
      if (epochs_match) {
        if (tree.built_local_grid != nullptr) {
          level_in_store =
              (tree.built_local_grid->GetParticleStoreLocalGridIdx() >= 0 &&
               tree.built_local_grid->GetGridInstanceID() == tree.built_local_instance_id);
        } else if (tree.built_has_no_local_grids) {
          level_in_store = (!pstore.local_grids().empty() && levels_[0].valid &&
                            levels_[0].built_local_grid != nullptr &&
                            levels_[0].built_local_grid->GetParticleStoreLocalGridIdx() >= 0 &&
                            levels_[0].built_local_grid->GetGridInstanceID() ==
                                levels_[0].built_local_instance_id);
        }
      }
      if (level_in_store) {
        continue;
      }
      // Fast-path miss: compute full geometry fingerprint and rebuild LBVH if changed.
      int count = 0;
      int lvl_ndim = ndim_;
      const std::uint64_t fp = compute_level_fingerprint(head, count, lvl_ndim);
      if (!tree.valid || tree.built_topology_epoch != topo_ep || tree.num_grids != count ||
          tree.geometry_fingerprint != fp) {
        rebuild_level(l, head);
        tree.built_topology_epoch = topo_ep;
        tree.geometry_fingerprint = fp;
      }
      const bool built_store_ok =
          (lvl_store_ep > 0u &&
           ((tree.built_local_grid != nullptr &&
             tree.built_local_grid->GetParticleStoreLocalGridIdx() >= 0) ||
            (tree.built_has_no_local_grids && !pstore.local_grids().empty() && levels_[0].valid &&
             levels_[0].built_local_grid != nullptr &&
             levels_[0].built_local_grid->GetParticleStoreLocalGridIdx() >= 0)));
      tree.built_store_epoch = built_store_ok ? lvl_store_ep : 0u;
      tree.built_head = head;
      tree.built_head_grid = head->GridData;
      tree.built_head_instance_id = head_inst_id;
    }
  }

  max_populated_level_ = -1;
  for (int l = MAX_DEPTH_OF_HIERARCHY - 1; l >= 0; --l) {
    if (LevelArray[l] != nullptr) {
      max_populated_level_ = l;
      break;
    }
  }
}

// Rebuilds the flat LBVH on `level` from linked list `head` (code length units). Extracts
// active and ghost-padded AABBs per live grid, assigns 30-bit MSB-first Morton keys, sorts with
// `level_order_idx` tie-breaking for determinism, and constructs a contiguous node array.
// Host-only, zero-MPI; stored raw grid and LevelHierarchyEntry pointers remain valid only until
// the next regrid or derefinement invalidates this level.
void HierarchyAABBIndex::rebuild_level(int level, LevelHierarchyEntry *head) {
  LevelTree &tree = levels_[level];
  tree.leaves.clear();
  tree.nodes.clear();
  tree.num_grids = 0;
  tree.dx0 = static_cast<Coord>(0);
  tree.built_local_grid = nullptr;
  tree.built_local_instance_id = 0;
  tree.built_has_no_local_grids = false;
  tree.valid = true;

  if (head == nullptr) {
    return;
  }

  // Extract one leaf record per non-null grid; `local_counter` tracks dense local-grid fallback
  // numbering for grids not backed by the unified particle store.
  int local_counter = 0;
  int order_idx = 0;
  for (LevelHierarchyEntry *cur = head; cur != nullptr; cur = cur->NextGridThisLevel, ++order_idx) {
    grid *g = cur->GridData;
    if (g == nullptr) {
      continue;
    }
    int grank = ndim_;
    int gdims[MAX_DIMENSION] = {1, 1, 1};
    Coord gl[MAX_DIMENSION] = {0, 0, 0};
    Coord gr[MAX_DIMENSION] = {0, 0, 0};
    g->ReturnGridInfo(&grank, gdims, gl, gr);

    // Derive cell width from active span (falling back to GetCellWidthSafe if `act <= 0`) and
    // pad ghost AABBs symmetrically by `gsi * cw` around active grid edges.
    HierarchyGridLeafPOD leaf{};
    Coord centroid[3] = {static_cast<Coord>(0), static_cast<Coord>(0), static_cast<Coord>(0)};
    for (int d = 0; d < 3; ++d) {
      if (d < grank) {
        const int gsi = g->GetGridStartIndex(d);
        const int gei = g->GetGridEndIndex(d);
        const int act = gei - gsi + 1;
        const Coord cw = (act > 0) ? ((gr[d] - gl[d]) / static_cast<Coord>(act))
                                   : static_cast<Coord>(g->GetCellWidthSafe(d));
        const Coord ghost_pad = static_cast<Coord>(gsi) * cw;
        leaf.left_edge[d] = gl[d];
        leaf.right_edge[d] = gr[d];
        leaf.ghost_left[d] = gl[d] - ghost_pad;
        leaf.ghost_right[d] = gr[d] + ghost_pad;
        leaf.dx[d] = cw;
        leaf.dims[d] = gdims[d];
        leaf.start_index[d] = gsi;
        leaf.end_index[d] = gei;
        centroid[d] = static_cast<Coord>(0.5) * (gl[d] + gr[d]);
      } else {
        leaf.left_edge[d] = static_cast<Coord>(0);
        leaf.right_edge[d] = static_cast<Coord>(0);
        leaf.ghost_left[d] = static_cast<Coord>(0);
        leaf.ghost_right[d] = static_cast<Coord>(0);
        leaf.dx[d] = static_cast<Coord>(1);
        leaf.dims[d] = 1;
        leaf.start_index[d] = 0;
        leaf.end_index[d] = 0;
      }
    }
    // Cache the first grid's x-axis width as the level length scale (`dx0`) for containment
    // tolerances; store-backed slices report their store slot as `local_grid_idx` (-1 remote).
    if (order_idx == 0) {
      tree.dx0 = leaf.dx[0];
    }
    leaf.global_grid_id = g->GetGridID();
    leaf.level_order_idx = order_idx;
    leaf.owner_proc = g->ReturnProcessorNumber();
    if (leaf.owner_proc == MyProcessorNumber) {
      if (tree.built_local_grid == nullptr) {
        tree.built_local_grid = g;
        tree.built_local_instance_id = g->GetGridInstanceID();
      }
      leaf.local_grid_idx =
          g->IsStoreBackedParticleSlice() ? g->GetParticleStoreLocalGridIdx() : local_counter;
      ++local_counter;
    } else {
      leaf.local_grid_idx = -1;
    }
    leaf.morton_key = morton3d_from_centroid(centroid, domain_left_, domain_width_, grank);
    leaf.grid_ptr = g;
    leaf.lhe_ptr = cur;
    tree.leaves.push_back(leaf);
  }

  tree.built_has_no_local_grids = (tree.built_local_grid == nullptr);
  tree.num_grids = static_cast<int>(tree.leaves.size());
  if (tree.num_grids == 0) {
    return;
  }

  // Sort leaves by ascending 30-bit MSB-first Morton key with `level_order_idx` tie-breaking so
  // coincident centroids stay deterministically ordered.
  std::sort(tree.leaves.begin(), tree.leaves.end(),
            [](const HierarchyGridLeafPOD &a, const HierarchyGridLeafPOD &b) {
              if (a.morton_key != b.morton_key) {
                return a.morton_key < b.morton_key;
              }
              return a.level_order_idx < b.level_order_idx;
            });

  // Preallocate `2 * num_grids` flat BVH nodes (covers all `2*N - 1` binary nodes without
  // reallocation). A single-leaf root uses `~0` for leaf 0 and `-1` as the right sentinel.
  tree.nodes.reserve(static_cast<std::size_t>(2 * tree.num_grids));
  if (tree.num_grids == 1) {
    FlatBVHNodePOD root{};
    for (int d = 0; d < 3; ++d) {
      root.bmin[d] = tree.leaves[0].left_edge[d];
      root.bmax[d] = tree.leaves[0].right_edge[d];
      root.gmin[d] = tree.leaves[0].ghost_left[d];
      root.gmax[d] = tree.leaves[0].ghost_right[d];
    }
    root.left_child = ~0;
    root.right_child = -1;
    tree.nodes.push_back(root);
  } else {
    build_bvh_recursive(tree, 0, tree.num_grids);
  }
}

// Recursively builds a Karras-style binary LBVH node over Morton-sorted leaves `[begin, end)`
// (caller ensures `end - begin >= 2` and reserves `2 * num_grids` nodes). Splits at the highest
// differing bit between first and last 30-bit Morton keys, falling back to midpoint when keys
// tie. Child indices >= 0 index `tree.nodes`; negative values encode leaves via `~leaf_idx`.
// Propagates active (`bmin`/`bmax`) and ghost-padded (`gmin`/`gmax`) AABBs (code length units).
// Host-only, zero-MPI; returns the created internal node index in `tree.nodes`.
int HierarchyAABBIndex::build_bvh_recursive(LevelTree &tree, int begin, int end) {
  const int node_idx = static_cast<int>(tree.nodes.size());
  tree.nodes.push_back(FlatBVHNodePOD{});

  const int span = end - begin;
  int left_c = -1;
  int right_c = -1;
  Coord bmin[3] = {static_cast<Coord>(0), static_cast<Coord>(0), static_cast<Coord>(0)};
  Coord bmax[3] = {static_cast<Coord>(0), static_cast<Coord>(0), static_cast<Coord>(0)};
  Coord gmin[3] = {static_cast<Coord>(0), static_cast<Coord>(0), static_cast<Coord>(0)};
  Coord gmax[3] = {static_cast<Coord>(0), static_cast<Coord>(0), static_cast<Coord>(0)};

  // Helpers to seed and union active and ghost-padded bounds across leaves and child nodes.
  auto init_from_leaf = [&](int li) {
    const auto &lf = tree.leaves[static_cast<std::size_t>(li)];
    for (int d = 0; d < 3; ++d) {
      bmin[d] = lf.left_edge[d];
      bmax[d] = lf.right_edge[d];
      gmin[d] = lf.ghost_left[d];
      gmax[d] = lf.ghost_right[d];
    }
  };
  auto merge_leaf = [&](int li) {
    const auto &lf = tree.leaves[static_cast<std::size_t>(li)];
    for (int d = 0; d < 3; ++d) {
      bmin[d] = std::min(bmin[d], lf.left_edge[d]);
      bmax[d] = std::max(bmax[d], lf.right_edge[d]);
      gmin[d] = std::min(gmin[d], lf.ghost_left[d]);
      gmax[d] = std::max(gmax[d], lf.ghost_right[d]);
    }
  };
  auto merge_node = [&](int ni, bool first) {
    const auto &nd = tree.nodes[static_cast<std::size_t>(ni)];
    for (int d = 0; d < 3; ++d) {
      bmin[d] = first ? nd.bmin[d] : std::min(bmin[d], nd.bmin[d]);
      bmax[d] = first ? nd.bmax[d] : std::max(bmax[d], nd.bmax[d]);
      gmin[d] = first ? nd.gmin[d] : std::min(gmin[d], nd.gmin[d]);
      gmax[d] = first ? nd.gmax[d] : std::max(gmax[d], nd.gmax[d]);
    }
  };

  // Base case: link two adjacent sorted leaves directly via bitwise-complement indices.
  if (span == 2) {
    left_c = ~begin;
    right_c = ~(begin + 1);
    init_from_leaf(begin);
    merge_leaf(begin + 1);
  } else {
    // Split at highest differing Morton bit in [begin, end), falling back to midpoint.
    int mid = begin + span / 2;
    const std::uint32_t k_first = tree.leaves[static_cast<std::size_t>(begin)].morton_key;
    const std::uint32_t k_last = tree.leaves[static_cast<std::size_t>(end - 1)].morton_key;
    if (k_first != k_last) {
      const std::uint32_t diff = k_first ^ k_last;
      int bit = 31;
      while (bit > 0 && ((diff >> static_cast<unsigned>(bit)) & 1U) == 0U) {
        --bit;
      }
      int lo = begin;
      int hi = end - 1;
      while (lo + 1 < hi) {
        const int m = lo + (hi - lo) / 2;
        const std::uint32_t km = tree.leaves[static_cast<std::size_t>(m)].morton_key;
        if (((km ^ k_first) >> static_cast<unsigned>(bit)) == 0U) {
          lo = m;
        } else {
          hi = m;
        }
      }
      mid = lo + 1;
    }

    // Encode singleton ranges directly as `~leaf_idx`; recurse only for spans >= 2.
    if (mid - begin == 1) {
      left_c = ~begin;
    } else {
      left_c = build_bvh_recursive(tree, begin, mid);
    }
    if (end - mid == 1) {
      right_c = ~mid;
    } else {
      right_c = build_bvh_recursive(tree, mid, end);
    }

    // Merge child AABBs bottom-up, seeding from the left child before folding in the right.
    if (left_c < 0) {
      init_from_leaf(~left_c);
    } else {
      merge_node(left_c, true);
    }
    if (right_c < 0) {
      merge_leaf(~right_c);
    } else {
      merge_node(right_c, false);
    }
  }

  // Re-index `node_idx` after recursion so writes remain valid even if `nodes` reallocated.
  FlatBVHNodePOD &dst = tree.nodes[static_cast<std::size_t>(node_idx)];
  for (int d = 0; d < 3; ++d) {
    dst.bmin[d] = bmin[d];
    dst.bmax[d] = bmax[d];
    dst.gmin[d] = gmin[d];
    dst.gmax[d] = gmax[d];
  }
  dst.left_child = left_c;
  dst.right_child = right_c;
  return node_idx;
}

// Clears `leaf_indices_out` and populates indices into `level_leaves(level)` for all grids
// overlapping the periodic-aware AABB [pos - radius, pos + radius] (code length units). Uses
// ghost-padded bounds when `include_ghost_reach` is true, else active edges. Deduplicates only
// when periodic wrapping tests multiple image shifts. Read-only, zero-MPI, host thread-safe.
void HierarchyAABBIndex::query_overlapping_grids(int level, const Coord pos[3], Coord radius,
                                                 bool include_ghost_reach,
                                                 std::vector<int> &leaf_indices_out) const {
  leaf_indices_out.clear();
  if (level < 0 || level >= MAX_DEPTH_OF_HIERARCHY || !levels_[level].valid ||
      levels_[level].num_grids == 0) {
    return;
  }
  const LevelTree &tree = levels_[level];

  // Build up to 3^ndim periodic image query AABBs (usually 1 for interior spheres).
  int smin[3] = {0, 0, 0};
  int smax[3] = {0, 0, 0};
  for (int d = 0; d < ndim_; ++d) {
    if (periodic_[d]) {
      if (pos[d] - radius < domain_left_[d]) {
        smax[d] = 1;
      }
      if (pos[d] + radius > domain_right_[d]) {
        smin[d] = -1;
      }
    }
  }

  // Fixed-depth DFS stack avoids heap allocations in hot lookup loops; `sp < 128` guards depth.
  int stack[128];
  const bool multi_shift = (smin[0] != smax[0]) || (smin[1] != smax[1]) || (smin[2] != smax[2]);

  for (int sx = smin[0]; sx <= smax[0]; ++sx) {
    for (int sy = smin[1]; sy <= smax[1]; ++sy) {
      for (int sz = smin[2]; sz <= smax[2]; ++sz) {
        const int shifts[3] = {sx, sy, sz};
        Coord qlo[3] = {static_cast<Coord>(0), static_cast<Coord>(0), static_cast<Coord>(0)};
        Coord qhi[3] = {static_cast<Coord>(0), static_cast<Coord>(0), static_cast<Coord>(0)};
        for (int d = 0; d < ndim_; ++d) {
          const Coord c = pos[d] + static_cast<Coord>(shifts[d]) * domain_width_[d];
          qlo[d] = c - radius;
          qhi[d] = c + radius;
        }

        // Iterative LBVH DFS against active (`bmin`/`bmax`) or ghost (`gmin`/`gmax`) bounds;
        // skips sentinel `right_child == -1` on single-leaf root nodes.
        int sp = 0;
        stack[sp++] = 0;
        while (sp > 0) {
          const int ni = stack[--sp];
          const FlatBVHNodePOD &nd = tree.nodes[static_cast<std::size_t>(ni)];
          const Coord *nlo = include_ghost_reach ? nd.gmin : nd.bmin;
          const Coord *nhi = include_ghost_reach ? nd.gmax : nd.bmax;
          if (!boxes_overlap(qlo, qhi, nlo, nhi, ndim_)) {
            continue;
          }
          const int children[2] = {nd.left_child, nd.right_child};
          for (int ci = 0; ci < 2; ++ci) {
            const int c = children[ci];
            if (c == -1 && ci == 1 && tree.num_grids == 1) {
              continue;
            }
            if (c < 0) {
              const int li = ~c;
              const auto &lf = tree.leaves[static_cast<std::size_t>(li)];
              const Coord *llo = include_ghost_reach ? lf.ghost_left : lf.left_edge;
              const Coord *lhi = include_ghost_reach ? lf.ghost_right : lf.right_edge;
              if (boxes_overlap(qlo, qhi, llo, lhi, ndim_)) {
                leaf_indices_out.push_back(li);
              }
            } else if (sp < 128) {
              stack[sp++] = c;
            }
          }
        }
      }
    }
  }

  // Deduplicate leaves matched by multiple periodic image shifts (skipped for single shift).
  if (multi_shift && leaf_indices_out.size() > 1) {
    std::sort(leaf_indices_out.begin(), leaf_indices_out.end());
    leaf_indices_out.erase(std::unique(leaf_indices_out.begin(), leaf_indices_out.end()),
                           leaf_indices_out.end());
  }
}

// Returns true if point `pt` (code length units, active axes `0..ndim_-1`) lies inside or on
// the face of any grid's active AABB on `level`. Does not apply periodic wrapping; callers must
// wrap `pt` into the primary domain beforehand. Fixed 128-entry iterative DFS skips single-leaf
// sentinel `right_child == -1`. Read-only, zero-MPI, host thread-safe after `ensure_built`.
bool HierarchyAABBIndex::point_in_any_grid(int level, const Coord pt[3]) const noexcept {
  if (level < 0 || level >= MAX_DEPTH_OF_HIERARCHY || !levels_[level].valid ||
      levels_[level].num_grids == 0) {
    return false;
  }
  const LevelTree &tree = levels_[level];
  int stack[128];
  int sp = 0;
  stack[sp++] = 0;
  while (sp > 0) {
    const int ni = stack[--sp];
    const FlatBVHNodePOD &nd = tree.nodes[static_cast<std::size_t>(ni)];
    if (!boxes_overlap(pt, pt, nd.bmin, nd.bmax, ndim_)) {
      continue;
    }
    const int children[2] = {nd.left_child, nd.right_child};
    for (int ci = 0; ci < 2; ++ci) {
      const int c = children[ci];
      if (c == -1 && ci == 1 && tree.num_grids == 1) {
        continue;
      }
      if (c < 0) {
        const auto &lf = tree.leaves[static_cast<std::size_t>(~c)];
        if (boxes_overlap(pt, pt, lf.left_edge, lf.right_edge, ndim_)) {
          return true;
        }
      } else if (sp < 128) {
        stack[sp++] = c;
      }
    }
  }
  return false;
}

// Purpose:
//   Zero-MPI test checking whether the query cube [pos - reach, pos + reach] (with
//   `reach = Coord(margin_factor) * Coord(radius)`, code length units) is completely covered by
//   active grid AABBs (no ghost zones) on `level`, avoiding collective MPI containment queries
//   in star/feedback placement and stencil checks.
//
// Method & Modes:
//   By default (when `force_legacy_corners == 0`, or `-1` with legacy parity disabled), tests
//   exact union coverage over axis-aligned active grid boxes by iterative orthogonal box
//   subtraction (`subtract_aabb_from_box`). Unlike corner-only sampling, this catches interior
//   gaps or narrow uncovered holes. Legacy parity mode (`force_legacy_corners > 0`, or `-1`
//   with `ENZO_STAR_LEGACY_SPHERE_CORNERS` or `StarOverlapMode == 1`) tests only the 2^ndim
//   periodically wrapped cube corners via `point_in_any_grid`.
//
// Algorithm Steps:
//   Step 1: Validate level availability, compute `reach`, and dispatch legacy 2^ndim corner
//           parity mode when enabled.
//   Step 2: Reject non-periodic domain escapes (within `coord_epsilon * domain_width`), clamp
//           boundary roundoff, and split periodic seam crossings into wrapped query sub-boxes.
//   Step 3: Collect candidate leaves overlapping the query cube with zero ghost reach and set
//           sliver tolerance `eps = 16 * coord_epsilon * max(dx0, 1e-12)`.
//   Step 4: Fast-path single-grid containment, then iteratively subtract each candidate active
//           AABB from the remaining uncovered sub-boxes.
//
// Concurrency & Invariants:
//   Read-only, zero-MPI, host-only, and thread-safe on a built `HierarchyAABBIndex` snapshot.
//   Returns false conservatively if any positive-volume sub-box remains uncovered.
bool HierarchyAABBIndex::sphere_contained(int level, const Coord pos[3], Real radius,
                                          Real margin_factor, int force_legacy_corners) const {
  if (level < 0 || level >= MAX_DEPTH_OF_HIERARCHY || !levels_[level].valid ||
      levels_[level].num_grids == 0) {
    return false;
  }
  const Coord reach = static_cast<Coord>(margin_factor) * static_cast<Coord>(radius);

  // Step 1: Dispatch legacy 2^ndim wrapped corner-only parity check when enabled.
  const bool use_corners =
      (force_legacy_corners >= 0) ? (force_legacy_corners != 0) : legacy_sphere_corners_enabled();
  if (use_corners) {
    const int ncorners = (1 << ndim_);
    for (int ic = 0; ic < ncorners; ++ic) {
      Coord corner[3] = {static_cast<Coord>(0), static_cast<Coord>(0), static_cast<Coord>(0)};
      for (int d = 0; d < ndim_; ++d) {
        const Coord dir = ((ic >> d) & 1) ? static_cast<Coord>(1) : static_cast<Coord>(-1);
        Coord val = pos[d] + dir * reach;
        if (periodic_[d]) {
          if (val < domain_left_[d]) {
            val += domain_width_[d];
          } else if (val >= domain_right_[d]) {
            val -= domain_width_[d];
          }
        }
        corner[d] = val;
      }
      if (!point_in_any_grid(level, corner)) {
        return false;
      }
    }
    return true;
  }

  // Step 2: Exact zero-MPI AABB union subtraction coverage test.
  // First check non-periodic domain escape and split periodic seam crossings into wrapped boxes.
  std::vector<QueryBox3D> boxes;
  boxes.reserve(8);
  QueryBox3D seed{};
  for (int d = 0; d < 3; ++d) {
    seed.lo[d] = (d < ndim_) ? (pos[d] - reach) : static_cast<Coord>(0);
    seed.hi[d] = (d < ndim_) ? (pos[d] + reach) : static_cast<Coord>(0);
    if (d < ndim_ && !periodic_[d]) {
      if (seed.lo[d] < domain_left_[d] - enzo::coord_epsilon * domain_width_[d] ||
          seed.hi[d] > domain_right_[d] + enzo::coord_epsilon * domain_width_[d]) {
        return false;
      }
      seed.lo[d] = std::max(seed.lo[d], domain_left_[d]);
      seed.hi[d] = std::min(seed.hi[d], domain_right_[d]);
    }
  }
  boxes.push_back(seed);

  for (int d = 0; d < ndim_; ++d) {
    if (!periodic_[d]) {
      continue;
    }
    // If reach >= 0.5 * domain_width, clamp to full periodic domain [domain_left, domain_right].
    std::vector<QueryBox3D> split;
    split.reserve(boxes.size() * 2);
    for (const QueryBox3D &b : boxes) {
      if (b.hi[d] - b.lo[d] >= domain_width_[d]) {
        QueryBox3D full = b;
        full.lo[d] = domain_left_[d];
        full.hi[d] = domain_right_[d];
        split.push_back(full);
      } else if (b.lo[d] < domain_left_[d]) {
        QueryBox3D b_wrap = b;
        b_wrap.lo[d] = b.lo[d] + domain_width_[d];
        b_wrap.hi[d] = domain_right_[d];
        split.push_back(b_wrap);
        if (b.hi[d] > domain_left_[d]) {
          QueryBox3D b_in = b;
          b_in.lo[d] = domain_left_[d];
          split.push_back(b_in);
        }
      } else if (b.hi[d] > domain_right_[d]) {
        if (b.lo[d] < domain_right_[d]) {
          QueryBox3D b_in = b;
          b_in.hi[d] = domain_right_[d];
          split.push_back(b_in);
        }
        QueryBox3D b_wrap = b;
        b_wrap.lo[d] = domain_left_[d];
        b_wrap.hi[d] = b.hi[d] - domain_width_[d];
        split.push_back(b_wrap);
      } else {
        split.push_back(b);
      }
    }
    boxes.swap(split);
  }

  // Step 3: Set sliver tolerance from `dx0` and gather overlapping active-grid candidates.
  const LevelTree &tree = levels_[level];
  const Coord eps =
      static_cast<Coord>(16) * enzo::coord_epsilon * std::max(tree.dx0, static_cast<Coord>(1e-12));

  std::vector<int> candidates;
  query_overlapping_grids(level, pos, reach, /*include_ghost_reach=*/false, candidates);
  if (candidates.empty()) {
    return false;
  }

  // Step 4: Fast path (>90% of queries): single wrapped box inside one candidate grid.
  if (boxes.size() == 1) {
    const QueryBox3D &q = boxes[0];
    for (int li : candidates) {
      const auto &lf = tree.leaves[static_cast<std::size_t>(li)];
      bool all_in = true;
      for (int d = 0; d < ndim_; ++d) {
        if (q.lo[d] < lf.left_edge[d] - eps || q.hi[d] > lf.right_edge[d] + eps) {
          all_in = false;
          break;
        }
      }
      if (all_in) {
        return true;
      }
    }
  }

  std::vector<QueryBox3D> next_boxes;
  for (int li : candidates) {
    if (boxes.empty()) {
      return true;
    }
    const auto &lf = tree.leaves[static_cast<std::size_t>(li)];
    next_boxes.clear();
    for (const QueryBox3D &b : boxes) {
      subtract_aabb_from_box(b, lf.left_edge, lf.right_edge, ndim_, eps, next_boxes);
    }
    boxes.swap(next_boxes);
  }
  return boxes.empty();
}

// Clears `remote_ranks_out` and collects sorted, unique remote MPI ranks (excluding
// `MyProcessorNumber`) owning at least one valid grid in [min_level, max_level] intersecting
// periodic-aware [pos - radius, pos + radius] (code length units; ghost-padded if
// `include_ghost_reach`). No-op on 1 rank. Read-only, zero-MPI, host thread-safe after build.
void HierarchyAABBIndex::query_remote_ranks_in_ball(int min_level, int max_level,
                                                    const Coord pos[3], Coord radius,
                                                    bool include_ghost_reach,
                                                    std::vector<int> &remote_ranks_out) const {
  remote_ranks_out.clear();
  if (NumberOfProcessors <= 1) {
    return;
  }
  const int l0 = std::max(0, min_level);
  const int l1 = std::min(MAX_DEPTH_OF_HIERARCHY - 1, max_level);
  std::vector<int> leaves;
  for (int l = l0; l <= l1; ++l) {
    if (!levels_[l].valid || levels_[l].num_grids == 0) {
      continue;
    }
    query_overlapping_grids(l, pos, radius, include_ghost_reach, leaves);
    const auto &lvl_leaves = levels_[l].leaves;
    for (int li : leaves) {
      const int proc = lvl_leaves[static_cast<std::size_t>(li)].owner_proc;
      if (proc >= 0 && proc < NumberOfProcessors && proc != MyProcessorNumber) {
        remote_ranks_out.push_back(proc);
      }
    }
  }
  if (remote_ranks_out.size() > 1) {
    std::sort(remote_ranks_out.begin(), remote_ranks_out.end());
    remote_ranks_out.erase(std::unique(remote_ranks_out.begin(), remote_ranks_out.end()),
                           remote_ranks_out.end());
  }
}

}  // namespace enzo::particles
