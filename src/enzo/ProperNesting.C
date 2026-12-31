/***********************************************************************
/
/  AMR PROPER NESTING & CROSS-SIBLING FLAGGING HALO PLANNER
/
/  PURPOSE:
/    Implements exact int64-lattice box subtraction, p-order-coupled
/    proper-nesting margin and staircase buffer calculations, deterministic
/    cross-sibling flagging halo schedules/MPI exchange, separable O(N)
/    3D dilation, post-Berger-Rigoutsos non-convex notch clipping, and
/    nested cosmology initial-grid / static-region padding validation.
/
************************************************************************/

#ifdef USE_MPI
#include "mpi.h"
#endif

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <string>
#include <tuple>
#include <vector>

#include "ErrorExceptions.h"
#include "EnzoFormat.h"
#include "EnzoHydroConfig.h"
#include "EnzoMpiTags.h"
#include "EnzoScratchPool.h"
#include "HPRefinementParameters.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "Hierarchy.h"
#include "TopGridData.h"
#include "ProperNesting.h"

namespace enzo::amr {

namespace {

// Computes base^exp in int64_t, clamping on overflow to avoid signed UB.
std::int64_t ipow_i64_clamped(std::int64_t base, int exp) noexcept {
  if (exp <= 0) {
    return 1;
  }
  if (base <= 1) {
    return base;
  }
  constexpr std::int64_t kMaxSafe = (std::int64_t(1) << 60);
  std::int64_t res = 1;
  for (int i = 0; i < exp; ++i) {
    if (res > kMaxSafe / base) {
      return kMaxSafe;
    }
    res *= base;
  }
  return res;
}

// Returns true iff local box a is completely contained inside local box b.
inline bool local_box_contained(const LocalBox3D &a, const LocalBox3D &b) noexcept {
  return a.lo[0] >= b.lo[0] && a.hi[0] <= b.hi[0] && a.lo[1] >= b.lo[1] && a.hi[1] <= b.hi[1] &&
         a.lo[2] >= b.lo[2] && a.hi[2] <= b.hi[2];
}

// Returns true iff local boxes a and b intersect on all 3 axes.
inline bool local_boxes_intersect(const LocalBox3D &a, const LocalBox3D &b) noexcept {
  return a.lo[0] <= b.hi[0] && a.hi[0] >= b.lo[0] && a.lo[1] <= b.hi[1] && a.hi[1] >= b.lo[1] &&
         a.lo[2] <= b.hi[2] && a.hi[2] >= b.lo[2];
}

// Expands box a by pad cells on active axes (d < rank).
inline IntBox3D expand_box_3d(const IntBox3D &a, std::int64_t pad, int rank) noexcept {
  IntBox3D out = a;
  for (int d = 0; d < rank; ++d) {
    out.lo[d] -= pad;
    out.hi[d] += pad;
  }
  return out;
}

// Intersects boxes a and b, returning false if empty.
inline bool intersect_box_3d(const IntBox3D &a, const IntBox3D &b, IntBox3D &out) noexcept {
  for (int d = 0; d < 3; ++d) {
    out.lo[d] = std::max(a.lo[d], b.lo[d]);
    out.hi[d] = std::min(a.hi[d], b.hi[d]);
    if (out.lo[d] > out.hi[d]) {
      return false;
    }
  }
  return true;
}

// Converts a global box into a LocalBox3D relative to dst_origin.
inline LocalBox3D to_local_box(const IntBox3D &gbox, const IntBox3D &dst_box) noexcept {
  LocalBox3D lb;
  for (int d = 0; d < 3; ++d) {
    lb.lo[d] = static_cast<int>(gbox.lo[d] - dst_box.lo[d]);
    lb.hi[d] = static_cast<int>(gbox.hi[d] - dst_box.lo[d]);
  }
  return lb;
}

// Deterministic ordering key shared by sender and receiver so byte offsets match
// across MPI ranks with zero handshake messages.
inline auto halo_sort_key(const FlagHaloCopyDesc &c) noexcept {
  return std::make_tuple(c.dst_idx, c.src_idx, c.shift[2], c.shift[1], c.shift[0], c.piece_ord);
}

// Projects physical edges [left, right] onto inclusive int64 cell bounds on a level
// lattice of dom_cells[d] spanning [DomainLeftEdge, DomainRightEdge].
IntBox3D edges_to_lattice_box(const FLOAT left[MAX_DIMENSION], const FLOAT right[MAX_DIMENSION],
                              int rank, const std::int64_t dom_cells[3]) noexcept {
  IntBox3D box;
  for (int d = 0; d < rank; ++d) {
    const FLOAT span = DomainRightEdge[d] - DomainLeftEdge[d];
    const FLOAT scale = (span > FLOAT(0)) ? (static_cast<FLOAT>(dom_cells[d]) / span) : FLOAT(1);
    box.lo[d] = enzo::nint<std::int64_t>((left[d] - DomainLeftEdge[d]) * scale);
    box.hi[d] = enzo::nint<std::int64_t>((right[d] - DomainLeftEdge[d]) * scale) - 1;
  }
  return box;
}

// Flat CSR spatial hash indexing level-l grid boxes for O(1) sibling candidate queries.
struct LatticeCsrHash {
  int rank = 0;
  int nbins[3] = {1, 1, 1};
  std::int64_t dom_cells[3] = {1, 1, 1};
  std::vector<int> offsets;
  std::vector<int> grid_ids;

  int map_bin(std::int64_t c, int d) const noexcept {
    if (d >= rank || nbins[d] <= 1 || dom_cells[d] <= 0) {
      return 0;
    }
    const std::int64_t cc = std::clamp<std::int64_t>(c, 0, dom_cells[d] - 1);
    return static_cast<int>((cc * nbins[d]) / dom_cells[d]);
  }

  // Populates CSR bin offsets and flattened grid index arrays across all boxes.
  void build(int in_rank, const std::int64_t in_dom[3], const int top_dims[],
             const std::vector<IntBox3D> &boxes) {
    rank = in_rank;
    int total_bins = 1;
    for (int d = 0; d < 3; ++d) {
      dom_cells[d] = (d < rank) ? in_dom[d] : 1;
      nbins[d] = (d < rank) ? std::clamp<int>(top_dims[d] / 4, 1, 64) : 1;
      total_bins *= nbins[d];
    }
    offsets.assign(static_cast<std::size_t>(total_bins) + 1u, 0);
    const int ngrids = static_cast<int>(boxes.size());
    // Pass 1: count overlapping boxes per spatial hash bin.
    for (int gi = 0; gi < ngrids; ++gi) {
      const IntBox3D &bx = boxes[static_cast<std::size_t>(gi)];
      const int b0_lo = map_bin(bx.lo[0], 0), b0_hi = map_bin(bx.hi[0], 0);
      const int b1_lo = map_bin(bx.lo[1], 1), b1_hi = map_bin(bx.hi[1], 1);
      const int b2_lo = map_bin(bx.lo[2], 2), b2_hi = map_bin(bx.hi[2], 2);
      for (int k = b2_lo; k <= b2_hi; ++k) {
        for (int j = b1_lo; j <= b1_hi; ++j) {
          for (int i = b0_lo; i <= b0_hi; ++i) {
            const int cell = (k * nbins[1] + j) * nbins[0] + i;
            offsets[static_cast<std::size_t>(cell) + 1u] += 1;
          }
        }
      }
    }
    // Prefix sum to obtain CSR bin ranges.
    for (int c = 0; c < total_bins; ++c) {
      offsets[static_cast<std::size_t>(c) + 1u] += offsets[static_cast<std::size_t>(c)];
    }
    grid_ids.assign(static_cast<std::size_t>(offsets.back()), 0);
    std::vector<int> cursor = offsets;
    // Pass 2: scatter grid IDs into each overlapping bin.
    for (int gi = 0; gi < ngrids; ++gi) {
      const IntBox3D &bx = boxes[static_cast<std::size_t>(gi)];
      const int b0_lo = map_bin(bx.lo[0], 0), b0_hi = map_bin(bx.hi[0], 0);
      const int b1_lo = map_bin(bx.lo[1], 1), b1_hi = map_bin(bx.hi[1], 1);
      const int b2_lo = map_bin(bx.lo[2], 2), b2_hi = map_bin(bx.hi[2], 2);
      for (int k = b2_lo; k <= b2_hi; ++k) {
        for (int j = b1_lo; j <= b1_hi; ++j) {
          for (int i = b0_lo; i <= b0_hi; ++i) {
            const int cell = (k * nbins[1] + j) * nbins[0] + i;
            grid_ids[static_cast<std::size_t>(cursor[static_cast<std::size_t>(cell)]++)] = gi;
          }
        }
      }
    }
  }

  // Queries deduplicated grid IDs overlapping query_box (wrapping periodic axes via shifts).
  void query(const IntBox3D &query_box, const bool periodic_axis[3], std::vector<int> &seen_stamp,
             int stamp, std::vector<int> &out_ids) const {
    out_ids.clear();
    int nseg[3] = {1, 1, 1};
    int lo_b[3][2] = {{0, 0}, {0, 0}, {0, 0}};
    int hi_b[3][2] = {{0, 0}, {0, 0}, {0, 0}};
    // Wrap query bin ranges across periodic domain edges or clamp on non-periodic axes.
    for (int d = 0; d < rank; ++d) {
      if (nbins[d] <= 1) {
        continue;
      }
      if (periodic_axis[d] && (query_box.lo[d] < 0 || query_box.hi[d] >= dom_cells[d])) {
        if (query_box.hi[d] - query_box.lo[d] + 1 >= dom_cells[d]) {
          lo_b[d][0] = 0;
          hi_b[d][0] = nbins[d] - 1;
        } else {
          // Wrap endpoints into [0, dom_cells[d]-1]; split wrapped range into up to 2 bin spans.
          const std::int64_t wl = ((query_box.lo[d] % dom_cells[d]) + dom_cells[d]) % dom_cells[d];
          const std::int64_t wh = ((query_box.hi[d] % dom_cells[d]) + dom_cells[d]) % dom_cells[d];
          const int b_wl = map_bin(wl, d);
          const int b_wh = map_bin(wh, d);
          if (wl <= wh || b_wl <= b_wh + 1) {
            lo_b[d][0] = (wl <= wh) ? b_wl : 0;
            hi_b[d][0] = (wl <= wh) ? b_wh : (nbins[d] - 1);
          } else {
            nseg[d] = 2;
            lo_b[d][0] = 0;
            hi_b[d][0] = b_wh;
            lo_b[d][1] = b_wl;
            hi_b[d][1] = nbins[d] - 1;
          }
        }
      } else {
        lo_b[d][0] = map_bin(query_box.lo[d], d);
        hi_b[d][0] = map_bin(query_box.hi[d], d);
      }
    }
    for (int s2 = 0; s2 < nseg[2]; ++s2) {
      for (int k = lo_b[2][s2]; k <= hi_b[2][s2]; ++k) {
        for (int s1 = 0; s1 < nseg[1]; ++s1) {
          for (int j = lo_b[1][s1]; j <= hi_b[1][s1]; ++j) {
            for (int s0 = 0; s0 < nseg[0]; ++s0) {
              for (int i = lo_b[0][s0]; i <= hi_b[0][s0]; ++i) {
                const int cell = (k * nbins[1] + j) * nbins[0] + i;
                const int c0 = offsets[static_cast<std::size_t>(cell)];
                const int c1 = offsets[static_cast<std::size_t>(cell) + 1u];
                for (int ci = c0; ci < c1; ++ci) {
                  const int gid = grid_ids[static_cast<std::size_t>(ci)];
                  if (seen_stamp[static_cast<std::size_t>(gid)] != stamp) {
                    seen_stamp[static_cast<std::size_t>(gid)] = stamp;
                    out_ids.push_back(gid);
                  }
                }
              }
            }
          }
        }
      }
    }
  }
};

// Enumerates the periodic shifts in {-dom_cells[d], 0, +dom_cells[d]} along active periodic
// axes and invokes fn(shift) for each shift vector.
template <typename Fn>
void for_each_periodic_shift(int rank, const bool periodic_axis[3], const std::int64_t dom_cells[3],
                             Fn &&fn) {
  const int nz_s = (rank > 2 && periodic_axis[2]) ? 1 : 0;
  const int ny_s = (rank > 1 && periodic_axis[1]) ? 1 : 0;
  const int nx_s = (rank > 0 && periodic_axis[0]) ? 1 : 0;
  for (int sz = -nz_s; sz <= nz_s; ++sz) {
    for (int sy = -ny_s; sy <= ny_s; ++sy) {
      for (int sx = -nx_s; sx <= nx_s; ++sx) {
        const std::int64_t shift[3] = {sx * dom_cells[0], sy * dom_cells[1], sz * dom_cells[2]};
        fn(shift);
      }
    }
  }
}

// Removes redundant forbidden boxes strictly contained in another box of the same grid.
void prune_contained_local_boxes(std::vector<LocalBox3D> &boxes) {
  if (boxes.size() <= 1u) {
    return;
  }
  std::vector<LocalBox3D> kept;
  kept.reserve(boxes.size());
  for (std::size_t i = 0; i < boxes.size(); ++i) {
    bool covered = false;
    for (std::size_t j = 0; j < boxes.size(); ++j) {
      if (i == j) {
        continue;
      }
      if (local_box_contained(boxes[i], boxes[j])) {
        const bool identical =
            (boxes[i].lo[0] == boxes[j].lo[0] && boxes[i].hi[0] == boxes[j].hi[0] &&
             boxes[i].lo[1] == boxes[j].lo[1] && boxes[i].hi[1] == boxes[j].hi[1] &&
             boxes[i].lo[2] == boxes[j].lo[2] && boxes[i].hi[2] == boxes[j].hi[2]);
        if (!identical || j < i) {
          covered = true;
          break;
        }
      }
    }
    if (!covered) {
      kept.push_back(boxes[i]);
    }
  }
  boxes.swap(kept);
}

// 1D sliding-window dilation of binary flags along a contiguous line of length len with radius b.
inline void dilate_line_1d(const std::uint8_t *in, std::uint8_t *out, int len, int b) noexcept {
  const int hi_init = std::min(len - 1, b);
  int win_sum = 0;
  for (int j = 0; j <= hi_init; ++j) {
    win_sum += (in[j] != 0) ? 1 : 0;
  }
  for (int i = 0; i < len; ++i) {
    out[i] = (win_sum != 0) ? std::uint8_t(1) : std::uint8_t(0);
    const int rem = i - b;
    if (rem >= 0) {
      win_sum -= (in[rem] != 0) ? 1 : 0;
    }
    const int add = i + b + 1;
    if (add < len) {
      win_sum += (in[add] != 0) ? 1 : 0;
    }
  }
}

// Formats remediation guidance for nested cosmology / static-region proper-nesting failures.
void report_nested_padding_failure(const char *kind, int obj_idx, int target_level,
                                   int parent_level, int axis, bool is_right_face,
                                   std::int64_t actual_pad, int req_pad, FLOAT parent_dx,
                                   int refine_by) {
  const double actual_len = static_cast<double>(actual_pad) * static_cast<double>(parent_dx);
  const double req_len = static_cast<double>(req_pad) * static_cast<double>(parent_dx);
  const int req_fine_pad = req_pad * refine_by;
  ENZO_VFAIL(
      "{} {} (level {}) lacks sufficient proper-nesting padding on axis {} ({} face) "
      "inside level {} coverage: found {} level-{} cells ({:.6g} code units), "
      "but {} level-{} cells ({:.6g} code units; {} level-{} cells) are required for the "
      "active solver p-order and prolongation stencil.\n"
      "How to proceed:\n"
      "  (1) Regenerate the nested initial conditions with more boundary padding "
      "(>= {} level-{} cells, i.e. >= {} level-{} cells inside exposed level-{} edges).\n"
      "  (2) Decrease the spatial p-order (lower HPMaxOrder, switch ReconstructionMethod "
      "to a lower-order scheme such as PLM, or use a narrower InterpolationMethod such as "
      "SecondOrderA or FirstOrderA; or set ProperNestingBufferZones explicitly).\n",
      kind, obj_idx, target_level, axis, is_right_face ? "right" : "left", parent_level, actual_pad,
      parent_level, actual_len, req_pad, parent_level, req_len, req_fine_pad, target_level, req_pad,
      parent_level, req_fine_pad, target_level, parent_level);
}

// Checks one level-target_level box (projected to parent_level lattice) against cover_boxes.
void check_box_nesting_or_fail(const char *kind, int obj_idx, int target_level, int parent_level,
                               const IntBox3D &child_proj, const std::vector<IntBox3D> &cover_boxes,
                               int rank, int req_pad, const std::int64_t dom_cells[3],
                               const bool periodic_axis[3], const FLOAT parent_dx[3]) {
  const IntBox3D expanded = expand_box_3d(child_proj, req_pad, rank);
  std::vector<IntBox3D> uncovered;
  uncovered.reserve(16);
  SubtractBox3D(expanded, child_proj, uncovered);

  // Clamp uncovered slabs to [0, dom_cells[d]-1] on non-periodic physical boundaries.
  for (int d = 0; d < rank; ++d) {
    if (!periodic_axis[d]) {
      std::vector<IntBox3D> clamped;
      clamped.reserve(uncovered.size());
      for (IntBox3D u : uncovered) {
        u.lo[d] = std::max<std::int64_t>(u.lo[d], 0);
        u.hi[d] = std::min<std::int64_t>(u.hi[d], dom_cells[d] - 1);
        if (u.lo[d] <= u.hi[d]) {
          clamped.push_back(u);
        }
      }
      uncovered.swap(clamped);
    }
  }

  for (const IntBox3D &cb : cover_boxes) {
    if (uncovered.empty()) {
      return;
    }
    for_each_periodic_shift(rank, periodic_axis, dom_cells, [&](const std::int64_t shift[3]) {
      if (uncovered.empty()) {
        return;
      }
      IntBox3D shifted;
      for (int d = 0; d < 3; ++d) {
        shifted.lo[d] = cb.lo[d] + shift[d];
        shifted.hi[d] = cb.hi[d] + shift[d];
      }
      SubtractBoxesFromList(uncovered, shifted);
    });
  }

  if (uncovered.empty()) {
    return;
  }

  // Locate the worst (smallest actual_pad) uncovered axis/face for a clear diagnostic.
  int best_axis = 0;
  bool best_right = false;
  std::int64_t best_pad = req_pad;
  for (const IntBox3D &u : uncovered) {
    for (int d = 0; d < rank; ++d) {
      if (u.hi[d] < child_proj.lo[d]) {
        const std::int64_t dist = child_proj.lo[d] - u.hi[d] - 1;
        if (dist < best_pad) {
          best_pad = dist;
          best_axis = d;
          best_right = false;
        }
      }
      if (u.lo[d] > child_proj.hi[d]) {
        const std::int64_t dist = u.lo[d] - child_proj.hi[d] - 1;
        if (dist < best_pad) {
          best_pad = dist;
          best_axis = d;
          best_right = true;
        }
      }
    }
  }
  report_nested_padding_failure(kind, obj_idx, target_level, parent_level, best_axis, best_right,
                                std::max<std::int64_t>(0, best_pad), req_pad, parent_dx[best_axis],
                                std::max(1, RefineBy));
}

}  // namespace

// Subtracts inclusive integer box b from a, appending up to 6 disjoint non-empty
// remainder boxes covering (a \ b) to out.
void SubtractBox3D(const IntBox3D &a, const IntBox3D &b, std::vector<IntBox3D> &out) {
  IntBox3D ix;
  if (!intersect_box_3d(a, b, ix)) {
    out.push_back(a);
    return;
  }
  IntBox3D rem = a;
  for (int d = 0; d < 3; ++d) {
    if (rem.lo[d] < ix.lo[d]) {
      IntBox3D piece = rem;
      piece.hi[d] = ix.lo[d] - 1;
      out.push_back(piece);
      rem.lo[d] = ix.lo[d];
    }
    if (rem.hi[d] > ix.hi[d]) {
      IntBox3D piece = rem;
      piece.lo[d] = ix.hi[d] + 1;
      out.push_back(piece);
      rem.hi[d] = ix.hi[d];
    }
  }
}

// Replaces pieces with the union of (p \ cut) over all p in pieces.
void SubtractBoxesFromList(std::vector<IntBox3D> &pieces, const IntBox3D &cut) {
  if (pieces.empty()) {
    return;
  }
  std::vector<IntBox3D> next;
  next.reserve(pieces.size() + 6u);
  for (const IntBox3D &p : pieces) {
    SubtractBox3D(p, cut, next);
  }
  pieces.swap(next);
}

// Returns the effective proper-nesting margin in parent level-l active cells,
// coupling automatic mode (-1) to the solver's actual reconstruction ghost width
// and prolongation stencil half-width.
int EffectiveProperNestingMarginForBaryonPresence(bool has_baryons) noexcept {
  if (ProperNestingBufferZones == 0) {
    return 0;
  }
  if (ProperNestingBufferZones > 0) {
    return ProperNestingBufferZones;
  }
  if (!has_baryons || !enzo::hydro::is_active(HydroMethod)) {
    return 1;
  }

  const int r = std::max(1, RefineBy);
  const int max_ng = std::max(1, NumberOfGhostZones);
  int g_req = max_ng;
  if (HPParams.enabled != 0) {
    const int active_ct =
        enzo::hydro::is_rk_uct_mhd(HydroMethod, MHD_CT_Method) ? MHD_CT_Method : CT_None;
    g_req = enzo::hp::required_active_ghosts(HPParams.max_order, HPParams, active_ct);
  } else if (enzo::hydro::is_rk(HydroMethod) ||
             enzo::hydro::is_rk_uct_mhd(HydroMethod, MHD_CT_Method)) {
    g_req =
        enzo::hp::required_ghosts_for_recon(ReconstructionMethod, HPParams.use_transverse_laplacian,
                                            HPParams.use_fofc, HPParams.use_ppm_flattening);
    if (enzo::hydro::is_rk_uct_mhd(HydroMethod, MHD_CT_Method) && MHD_CT_Method == CT_FourthOrder) {
      g_req = std::max(g_req, (HPParams.use_fofc != 0) ? 5 : 4);
    }
  }
  g_req = std::clamp(g_req, 1, max_ng);

  int n_slope = 1;
  if (InterpolationMethod == FirstOrderA) {
    n_slope = 0;
  } else if (InterpolationMethod == FourthOrderPPM5 || InterpolationMethod == FifthOrderWENOZ ||
             (HPParams.enabled != 0 && HPParams.use_high_order_prolong != 0 &&
              HPParams.max_order >= enzo::hp::kOrderHigh)) {
    n_slope = 2;
  }
  return std::max(1, (g_req + r - 1) / r + n_slope);
}

int EffectiveProperNestingMargin() noexcept {
  return EffectiveProperNestingMarginForBaryonPresence(true);
}

// Returns the flagging buffer dilation width on level, enforcing the integer
// geometric-series staircase floor ceil(N_nest * sum_{m=1..K} r^{-m}) when
// proper nesting is active so compact cores are not choked off below L_max.
int EffectiveFlaggingBufferZones(int level, bool has_baryons) noexcept {
  const int base_buf = std::max(0, NumberOfBufferZones);
  const int n_nest = EffectiveProperNestingMarginForBaryonPresence(has_baryons);
  if (n_nest <= 0 || MaximumRefinementLevel <= 1 || level >= MaximumRefinementLevel - 1) {
    return base_buf;
  }
  const int r = std::max(2, RefineBy);
  int k = std::min(20, MaximumRefinementLevel - 1 - level);
  if (k <= 0) {
    return base_buf;
  }

  std::int64_t num = 0;
  std::int64_t den = 1;
  if (r == 2) {
    den = std::int64_t(1) << k;
    num = static_cast<std::int64_t>(n_nest) * (den - 1);
  } else {
    constexpr std::int64_t kPowCap = (std::int64_t(1) << 52);
    while (k > 1 && ipow_i64_clamped(r, k) >= kPowCap) {
      --k;
    }
    den = ipow_i64_clamped(r, k);
    num = static_cast<std::int64_t>(n_nest) * ((den - 1) / (r - 1));
  }
  const int stair_buf = static_cast<int>((num + den - 1) / den);
  return std::max(base_buf, stair_buf);
}

// Constructs the deterministic int64-lattice sibling flagging halo schedule and
// per-local-grid forbidden proper-nesting boxes for Grids[0..count-1] on level.
// Performs zero MPI calls because Grids[] metadata is replicated across ranks.
void BuildLevelFlaggingAndNestingPlan(HierarchyEntry *const Grids[], int count, int level,
                                      const TopGridData *MetaData,
                                      LevelFlaggingAndNestingPlan &plan) {
  plan.rank = 0;
  plan.level = level;
  plan.b_eff = 0;
  plan.n_nest = 0;
  plan.total_grids = count;
  for (int d = 0; d < 3; ++d) {
    plan.dom_cells[d] = 1;
    plan.is_periodic[d] = false;
  }
  plan.local_grid_indices.clear();
  plan.global_to_local.clear();
  plan.local_act_dims.clear();
  for (auto &fv : plan.local_forbidden) {
    if (!fv.empty()) {
      fv.clear();
    }
  }
  plan.local_copies.clear();
  plan.remote_sends.clear();
  plan.remote_recvs.clear();
  plan.send_spans.clear();
  plan.recv_spans.clear();
  plan.total_send_bytes = 0;
  plan.total_recv_bytes = 0;
  if (count <= 0 || Grids == nullptr || MetaData == nullptr) {
    plan.local_forbidden.clear();
    return;
  }

  // Step 1: Resolve rank, periodic axes, effective buffer/nesting widths, and lattice dims.
  bool has_baryons = false;
  for (int gi = 0; gi < count; ++gi) {
    if (Grids[gi] != nullptr && Grids[gi]->GridData != nullptr &&
        Grids[gi]->GridData->ReturnNumberOfBaryonFields() > 0) {
      has_baryons = true;
      break;
    }
  }
  plan.rank = std::clamp(MetaData->TopGridRank, 1, MAX_DIMENSION);
  plan.b_eff = EffectiveFlaggingBufferZones(level, has_baryons);
  plan.n_nest = (level >= 1) ? EffectiveProperNestingMarginForBaryonPresence(has_baryons) : 0;
  for (int d = 0; d < plan.rank; ++d) {
    plan.dom_cells[d] = static_cast<std::int64_t>(MetaData->TopGridDims[d]) *
                        ipow_i64_clamped(std::max(1, RefineBy), level);
    plan.is_periodic[d] = (MetaData->LeftFaceBoundaryCondition[d] == periodic &&
                           MetaData->RightFaceBoundaryCondition[d] == periodic);
  }

  // Fast path: when ProperNestingBufferZones == 0 (legacy compatibility mode) or neither
  // buffer dilation nor proper-nesting margins are active, skip lattice projection, spatial
  // hashing, and cross-sibling halo construction entirely.
  plan.global_to_local.assign(static_cast<std::size_t>(count), -1);
  plan.local_grid_indices.reserve(static_cast<std::size_t>(count));
  plan.local_act_dims.reserve(static_cast<std::size_t>(count));
  if (ProperNestingBufferZones == 0 || (plan.b_eff <= 0 && plan.n_nest <= 0)) {
    for (int gi = 0; gi < count; ++gi) {
      grid *g = Grids[gi]->GridData;
      if (g->ReturnProcessorNumber() == MyProcessorNumber) {
        const int loc = static_cast<int>(plan.local_grid_indices.size());
        plan.global_to_local[static_cast<std::size_t>(gi)] = loc;
        plan.local_grid_indices.push_back(gi);
        LocalBox3D dims{{1, 1, 1}, {1, 1, 1}};
        for (int d = 0; d < plan.rank; ++d) {
          const int nx = g->GetGridEndIndex(d) - g->GetGridStartIndex(d) + 1;
          dims.lo[d] = nx;
          dims.hi[d] = nx;
        }
        plan.local_act_dims.push_back(dims);
      }
    }
    plan.local_forbidden.resize(plan.local_grid_indices.size());
    return;
  }

  // Step 2: Project all level-l grids onto the exact int64 lattice and record local ordinals.
  static thread_local std::vector<IntBox3D> boxes;
  static thread_local std::vector<int> owners;
  boxes.resize(static_cast<std::size_t>(count));
  owners.assign(static_cast<std::size_t>(count), 0);

  for (int gi = 0; gi < count; ++gi) {
    grid *g = Grids[gi]->GridData;
    IntBox3D bx;
    LocalBox3D ad{{1, 1, 1}, {1, 1, 1}};
    for (int d = 0; d < plan.rank; ++d) {
      const FLOAT span = DomainRightEdge[d] - DomainLeftEdge[d];
      const FLOAT scale =
          (span > FLOAT(0)) ? (static_cast<FLOAT>(plan.dom_cells[d]) / span) : FLOAT(1);
      const int nx = g->GetGridEndIndex(d) - g->GetGridStartIndex(d) + 1;
      bx.lo[d] = enzo::nint<std::int64_t>((g->GetGridLeftEdge(d) - DomainLeftEdge[d]) * scale);
      bx.hi[d] = bx.lo[d] + nx - 1;
      ad.lo[d] = 0;
      ad.hi[d] = nx - 1;
    }
    boxes[static_cast<std::size_t>(gi)] = bx;
    const int proc = g->ReturnProcessorNumber();
    owners[static_cast<std::size_t>(gi)] = proc;
    if (proc == MyProcessorNumber) {
      const int loc = static_cast<int>(plan.local_grid_indices.size());
      plan.global_to_local[static_cast<std::size_t>(gi)] = loc;
      plan.local_grid_indices.push_back(gi);
      LocalBox3D dims{{1, 1, 1}, {1, 1, 1}};
      for (int d = 0; d < plan.rank; ++d) {
        dims.lo[d] = ad.hi[d] - ad.lo[d] + 1;
        dims.hi[d] = dims.lo[d];
      }
      plan.local_act_dims.push_back(dims);
    }
  }

  plan.local_forbidden.resize(plan.local_grid_indices.size());
  if (plan.local_grid_indices.empty()) {
    return;
  }

  // Step 3: Index all level-l boxes in a flat CSR spatial hash.
  LatticeCsrHash hash;
  hash.build(plan.rank, plan.dom_cells, MetaData->TopGridDims, boxes);

  const int nranks = std::max(1, NumberOfProcessors);
  std::vector<std::vector<FlagHaloCopyDesc>> send_by_peer(static_cast<std::size_t>(nranks));
  std::vector<std::vector<FlagHaloCopyDesc>> recv_by_peer(static_cast<std::size_t>(nranks));
  std::vector<int> seen_stamp(static_cast<std::size_t>(count), 0);
  std::vector<int> candidates;
  candidates.reserve(64);
  std::vector<IntBox3D> slices;
  slices.reserve(6);
  std::vector<IntBox3D> uncovered;
  uncovered.reserve(16);
  int stamp = 0;

  // Step 4: Populate deterministic cross-sibling halo copies (including self-periodic wrap)
  // and proper-nesting forbidden boxes strictly from O(G_loc) local-grid queries.
  const std::int64_t query_pad = std::max(plan.b_eff, plan.n_nest);
  const int nloc = static_cast<int>(plan.local_grid_indices.size());
  for (int loc_ord = 0; loc_ord < nloc; ++loc_ord) {
    const int g_idx = plan.local_grid_indices[static_cast<std::size_t>(loc_ord)];
    const IntBox3D &g_box = boxes[static_cast<std::size_t>(g_idx)];
    const IntBox3D qbox = expand_box_3d(g_box, query_pad, plan.rank);
    hash.query(qbox, plan.is_periodic, seen_stamp, ++stamp, candidates);

    if (plan.n_nest > 0) {
      const IntBox3D nest_exp = expand_box_3d(g_box, plan.n_nest, plan.rank);
      uncovered.clear();
      SubtractBox3D(nest_exp, g_box, uncovered);
      for (int d = 0; d < plan.rank; ++d) {
        if (!plan.is_periodic[d]) {
          std::vector<IntBox3D> clamped;
          clamped.reserve(uncovered.size());
          for (IntBox3D u : uncovered) {
            u.lo[d] = std::max<std::int64_t>(u.lo[d], 0);
            u.hi[d] = std::min<std::int64_t>(u.hi[d], plan.dom_cells[d] - 1);
            if (u.lo[d] <= u.hi[d]) {
              clamped.push_back(u);
            }
          }
          uncovered.swap(clamped);
        }
      }
    } else {
      uncovered.clear();
    }

    const IntBox3D halo_exp_local =
        (plan.b_eff > 0) ? expand_box_3d(g_box, plan.b_eff, plan.rank) : g_box;

    // Process each candidate neighbor symmetrically: inbound (nbr -> g_idx) and
    // outbound remote sends (g_idx -> nbr) so Step 4 scales as O(G_loc).
    for (int nbr_idx : candidates) {
      const int nbr_proc = owners[static_cast<std::size_t>(nbr_idx)];
      const int nbr_loc = plan.global_to_local[static_cast<std::size_t>(nbr_idx)];
      const IntBox3D &nbr_box = boxes[static_cast<std::size_t>(nbr_idx)];

      // Inbound to local g_idx (uncovered nesting subtraction + local_copies / remote_recvs).
      for_each_periodic_shift(
          plan.rank, plan.is_periodic, plan.dom_cells, [&](const std::int64_t shift[3]) {
            const bool zero_shift = (shift[0] == 0 && shift[1] == 0 && shift[2] == 0);
            if (nbr_idx == g_idx && zero_shift) {
              return;
            }
            IntBox3D shifted;
            for (int d = 0; d < 3; ++d) {
              shifted.lo[d] = nbr_box.lo[d] + shift[d];
              shifted.hi[d] = nbr_box.hi[d] + shift[d];
            }

            if (!uncovered.empty()) {
              SubtractBoxesFromList(uncovered, shifted);
            }

            if (plan.b_eff <= 0) {
              return;
            }
            IntBox3D ix;
            if (!intersect_box_3d(halo_exp_local, shifted, ix)) {
              return;
            }
            slices.clear();
            SubtractBox3D(ix, g_box, slices);
            for (std::size_t p_ord = 0; p_ord < slices.size(); ++p_ord) {
              const IntBox3D &sl = slices[p_ord];
              FlagHaloCopyDesc desc{};
              desc.dst_idx = g_idx;
              desc.src_idx = nbr_idx;
              desc.dst_local_ord = loc_ord;
              desc.src_local_ord = nbr_loc;
              desc.shift[0] = shift[0];
              desc.shift[1] = shift[1];
              desc.shift[2] = shift[2];
              desc.piece_ord = static_cast<int>(p_ord);
              std::size_t cnt = 1;
              for (int d = 0; d < 3; ++d) {
                desc.src_lo[d] = static_cast<int>(sl.lo[d] - shifted.lo[d]);
                desc.dst_pad_lo[d] =
                    (d < plan.rank) ? static_cast<int>(sl.lo[d] - g_box.lo[d] + plan.b_eff) : 0;
                desc.ext[d] = static_cast<int>(sl.hi[d] - sl.lo[d] + 1);
                cnt *= static_cast<std::size_t>(desc.ext[d]);
              }
              desc.count = cnt;
              if (nbr_proc == MyProcessorNumber) {
                plan.local_copies.push_back(desc);
              } else {
                recv_by_peer[static_cast<std::size_t>(nbr_proc)].push_back(desc);
              }
            }
          });

      // Outbound from local g_idx to remote nbr_idx (matches receiver's inbound descriptor).
      if (plan.b_eff > 0 && NumberOfProcessors > 1 && nbr_proc != MyProcessorNumber) {
        const IntBox3D halo_exp_dst = expand_box_3d(nbr_box, plan.b_eff, plan.rank);
        for_each_periodic_shift(
            plan.rank, plan.is_periodic, plan.dom_cells, [&](const std::int64_t shift[3]) {
              IntBox3D shifted_src;
              for (int d = 0; d < 3; ++d) {
                shifted_src.lo[d] = g_box.lo[d] + shift[d];
                shifted_src.hi[d] = g_box.hi[d] + shift[d];
              }
              IntBox3D ix;
              if (!intersect_box_3d(halo_exp_dst, shifted_src, ix)) {
                return;
              }
              slices.clear();
              SubtractBox3D(ix, nbr_box, slices);
              for (std::size_t p_ord = 0; p_ord < slices.size(); ++p_ord) {
                const IntBox3D &sl = slices[p_ord];
                FlagHaloCopyDesc desc{};
                desc.dst_idx = nbr_idx;
                desc.src_idx = g_idx;
                desc.dst_local_ord = -1;
                desc.src_local_ord = loc_ord;
                desc.shift[0] = shift[0];
                desc.shift[1] = shift[1];
                desc.shift[2] = shift[2];
                desc.piece_ord = static_cast<int>(p_ord);
                std::size_t cnt = 1;
                for (int d = 0; d < 3; ++d) {
                  desc.src_lo[d] = static_cast<int>(sl.lo[d] - shifted_src.lo[d]);
                  desc.dst_pad_lo[d] =
                      (d < plan.rank) ? static_cast<int>(sl.lo[d] - nbr_box.lo[d] + plan.b_eff) : 0;
                  desc.ext[d] = static_cast<int>(sl.hi[d] - sl.lo[d] + 1);
                  cnt *= static_cast<std::size_t>(desc.ext[d]);
                }
                desc.count = cnt;
                send_by_peer[static_cast<std::size_t>(nbr_proc)].push_back(desc);
              }
            });
      }
    }

    // Dilate surviving uncovered halo slabs inward by n_nest to obtain local forbidden boxes.
    if (plan.n_nest > 0 && !uncovered.empty()) {
      auto &forb = plan.local_forbidden[static_cast<std::size_t>(loc_ord)];
      for (const IntBox3D &u : uncovered) {
        const IntBox3D u_exp = expand_box_3d(u, plan.n_nest, plan.rank);
        IntBox3D f_glob;
        if (intersect_box_3d(u_exp, g_box, f_glob)) {
          forb.push_back(to_local_box(f_glob, g_box));
        }
      }
      prune_contained_local_boxes(forb);
    }
  }

  // Step 5: Sort remote peer buckets in identical deterministic order and assign flat offsets.
  for (int peer = 0; peer < nranks; ++peer) {
    auto &sv = send_by_peer[static_cast<std::size_t>(peer)];
    if (!sv.empty()) {
      std::sort(sv.begin(), sv.end(), [](const FlagHaloCopyDesc &a, const FlagHaloCopyDesc &b) {
        return halo_sort_key(a) < halo_sort_key(b);
      });
      const std::size_t peer_off = plan.total_send_bytes;
      for (FlagHaloCopyDesc &d : sv) {
        d.buf_offset = plan.total_send_bytes;
        plan.total_send_bytes += d.count;
        plan.remote_sends.push_back(d);
      }
      plan.send_spans.push_back({peer, peer_off, plan.total_send_bytes - peer_off});
    }
    auto &rv = recv_by_peer[static_cast<std::size_t>(peer)];
    if (!rv.empty()) {
      std::sort(rv.begin(), rv.end(), [](const FlagHaloCopyDesc &a, const FlagHaloCopyDesc &b) {
        return halo_sort_key(a) < halo_sort_key(b);
      });
      const std::size_t peer_off = plan.total_recv_bytes;
      for (FlagHaloCopyDesc &d : rv) {
        d.buf_offset = plan.total_recv_bytes;
        plan.total_recv_bytes += d.count;
        plan.remote_recvs.push_back(d);
      }
      plan.recv_spans.push_back({peer, peer_off, plan.total_recv_bytes - peer_off});
    }
  }
}

// Packs outbound cross-sibling active border strips from host active_raw buffers into send_buf.
void PackLocalOutboundFlagHalosHost(const LevelFlaggingAndNestingPlan &plan,
                                    const std::vector<std::vector<std::uint8_t>> &active_raw,
                                    std::vector<std::uint8_t> &send_buf) {
  send_buf.resize(plan.total_send_bytes);
  for (const FlagHaloCopyDesc &desc : plan.remote_sends) {
    const int sx = plan.local_act_dims[static_cast<std::size_t>(desc.src_local_ord)].lo[0];
    const int sy = plan.local_act_dims[static_cast<std::size_t>(desc.src_local_ord)].lo[1];
    const std::uint8_t *src = active_raw[static_cast<std::size_t>(desc.src_local_ord)].data();
    std::uint8_t *dst = send_buf.data() + desc.buf_offset;
    std::size_t out_off = 0;
    for (int k = 0; k < desc.ext[2]; ++k) {
      const std::size_t z_off =
          static_cast<std::size_t>(desc.src_lo[2] + k) * static_cast<std::size_t>(sy * sx);
      for (int j = 0; j < desc.ext[1]; ++j) {
        const std::size_t row_off =
            z_off + static_cast<std::size_t>(desc.src_lo[1] + j) * static_cast<std::size_t>(sx) +
            static_cast<std::size_t>(desc.src_lo[0]);
        std::memcpy(dst + out_off, src + row_off, static_cast<std::size_t>(desc.ext[0]));
        out_off += static_cast<std::size_t>(desc.ext[0]);
      }
    }
  }
}

// Exchanges packed 1-byte cross-sibling flagging halo strips across MPI ranks.
int ExchangeLevelFlaggingHalos([[maybe_unused]] const LevelFlaggingAndNestingPlan &plan,
                               [[maybe_unused]] const std::uint8_t *send_buf,
                               [[maybe_unused]] std::uint8_t *recv_buf) {
#ifdef USE_MPI
  if (NumberOfProcessors <= 1 || !plan.has_any_remote_halos()) {
    return SUCCESS;
  }
  std::vector<MPI_Request> reqs;
  reqs.reserve(plan.recv_spans.size() + plan.send_spans.size());
  constexpr int kTag = enzo::mpi::Tag::kFlaggingHalo;
  for (const FlagHaloPeerSpan &rs : plan.recv_spans) {
    MPI_Request req = MPI_REQUEST_NULL;
    MPI_Irecv(recv_buf + rs.offset, static_cast<int>(rs.count), MPI_BYTE, rs.peer, kTag,
              MPI_COMM_WORLD, &req);
    reqs.push_back(req);
  }
  for (const FlagHaloPeerSpan &ss : plan.send_spans) {
    MPI_Request req = MPI_REQUEST_NULL;
    MPI_Isend(send_buf + ss.offset, static_cast<int>(ss.count), MPI_BYTE, ss.peer, kTag,
              MPI_COMM_WORLD, &req);
    reqs.push_back(req);
  }
  if (!reqs.empty()) {
    MPI_Waitall(static_cast<int>(reqs.size()), reqs.data(), MPI_STATUSES_IGNORE);
  }
#endif
  return SUCCESS;
}

// Runs separable O(N) dilation by plan.b_eff (with cross-sibling halos), applies
// RefineRegion masking, ORs StaticRefineRegion boxes, and clears forbidden nesting zones.
int DilateAndMaskActiveFlagsHost(const LevelFlaggingAndNestingPlan &plan, int loc_ord, grid *g,
                                 const std::vector<std::vector<std::uint8_t>> &raw,
                                 const std::uint8_t *remote_recv_buf, bool do_static, int level,
                                 std::uint8_t *out_final, const std::uint8_t *legacy_padded_raw) {
  const int rank = plan.rank;
  const int b = plan.b_eff;
  const int nx = plan.local_act_dims[static_cast<std::size_t>(loc_ord)].lo[0];
  const int ny = plan.local_act_dims[static_cast<std::size_t>(loc_ord)].lo[1];
  const int nz = plan.local_act_dims[static_cast<std::size_t>(loc_ord)].lo[2];
  const std::size_t nact =
      static_cast<std::size_t>(nx) * static_cast<std::size_t>(ny) * static_cast<std::size_t>(nz);

  // Step 1: Dilate raw flags into out_final (direct copy if b == 0, else separable 3-axis sweep).
  if (b <= 0) {
    std::memcpy(out_final, raw[static_cast<std::size_t>(loc_ord)].data(), nact);
  } else {
    const int bx = (rank > 0) ? b : 0;
    const int by = (rank > 1) ? b : 0;
    const int bz = (rank > 2) ? b : 0;
    const int px = nx + 2 * bx;
    const int py = ny + 2 * by;
    const int pz = nz + 2 * bz;
    const std::size_t p_plane = static_cast<std::size_t>(px * py);
    const std::size_t p_size = p_plane * static_cast<std::size_t>(pz);

    enzo::ScratchScope sc;
    std::uint8_t *pad = nullptr;
    if (legacy_padded_raw != nullptr) {
      // Legacy mode (ProperNestingBufferZones == 0): pad is pre-seeded from g->FlaggingField
      // including ghost-zone flags (e.g., Methods 2/4 mass flags) matching Grid::FlagBufferZones.
      pad = sc.alloc<std::uint8_t>(p_size);
      std::memcpy(pad, legacy_padded_raw, p_size);
    } else {
      pad = sc.alloc_zeroed<std::uint8_t>(p_size);
      const std::uint8_t *self_raw = raw[static_cast<std::size_t>(loc_ord)].data();
      for (int k = 0; k < nz; ++k) {
        const std::size_t src_z = static_cast<std::size_t>(k * ny * nx);
        const std::size_t dst_z = static_cast<std::size_t>(k + bz) * p_plane;
        for (int j = 0; j < ny; ++j) {
          std::memcpy(pad + dst_z + static_cast<std::size_t>((j + by) * px + bx),
                      self_raw + src_z + static_cast<std::size_t>(j * nx),
                      static_cast<std::size_t>(nx));
        }
      }

      // Scatter same-rank sibling halo strips into pad.
      for (const FlagHaloCopyDesc &desc : plan.local_copies) {
        if (desc.dst_local_ord != loc_ord) {
          continue;
        }
        const int sx = plan.local_act_dims[static_cast<std::size_t>(desc.src_local_ord)].lo[0];
        const int sy = plan.local_act_dims[static_cast<std::size_t>(desc.src_local_ord)].lo[1];
        const std::uint8_t *src = raw[static_cast<std::size_t>(desc.src_local_ord)].data();
        for (int k = 0; k < desc.ext[2]; ++k) {
          const std::size_t sz_off = static_cast<std::size_t>((desc.src_lo[2] + k) * sy * sx);
          const std::size_t dz_off = static_cast<std::size_t>(desc.dst_pad_lo[2] + k) * p_plane;
          for (int j = 0; j < desc.ext[1]; ++j) {
            std::memcpy(
                pad + dz_off +
                    static_cast<std::size_t>((desc.dst_pad_lo[1] + j) * px + desc.dst_pad_lo[0]),
                src + sz_off + static_cast<std::size_t>((desc.src_lo[1] + j) * sx + desc.src_lo[0]),
                static_cast<std::size_t>(desc.ext[0]));
          }
        }
      }

      // Scatter received remote MPI sibling halo strips into pad.
      if (remote_recv_buf != nullptr) {
        for (const FlagHaloCopyDesc &desc : plan.remote_recvs) {
          if (desc.dst_local_ord != loc_ord) {
            continue;
          }
          const std::uint8_t *src = remote_recv_buf + desc.buf_offset;
          std::size_t in_off = 0;
          for (int k = 0; k < desc.ext[2]; ++k) {
            const std::size_t dz_off = static_cast<std::size_t>(desc.dst_pad_lo[2] + k) * p_plane;
            for (int j = 0; j < desc.ext[1]; ++j) {
              std::memcpy(
                  pad + dz_off +
                      static_cast<std::size_t>((desc.dst_pad_lo[1] + j) * px + desc.dst_pad_lo[0]),
                  src + in_off, static_cast<std::size_t>(desc.ext[0]));
              in_off += static_cast<std::size_t>(desc.ext[0]);
            }
          }
        }
      }
    }

    // Separable sliding-window sweeps: X -> Y -> Z (O(N) independent of b).
    std::uint8_t *tmp_x = sc.alloc<std::uint8_t>(static_cast<std::size_t>(nx * py * pz));
    std::uint8_t *line_in =
        sc.alloc<std::uint8_t>(static_cast<std::size_t>(std::max({px, py, pz})));
    std::uint8_t *line_out =
        sc.alloc<std::uint8_t>(static_cast<std::size_t>(std::max({px, py, pz})));
    for (int k = 0; k < pz; ++k) {
      const std::size_t pz_off = static_cast<std::size_t>(k) * p_plane;
      const std::size_t xz_off = static_cast<std::size_t>(k * py * nx);
      for (int j = 0; j < py; ++j) {
        dilate_line_1d(pad + pz_off + static_cast<std::size_t>(j * px), line_out, px, bx);
        std::memcpy(tmp_x + xz_off + static_cast<std::size_t>(j * nx), line_out + bx,
                    static_cast<std::size_t>(nx));
      }
    }

    std::uint8_t *tmp_y = sc.alloc<std::uint8_t>(static_cast<std::size_t>(nx * ny * pz));
    if (by > 0) {
      for (int k = 0; k < pz; ++k) {
        const std::size_t xz_off = static_cast<std::size_t>(k * py * nx);
        const std::size_t yz_off = static_cast<std::size_t>(k * ny * nx);
        for (int i = 0; i < nx; ++i) {
          for (int j = 0; j < py; ++j) {
            line_in[j] = tmp_x[xz_off + static_cast<std::size_t>(j * nx + i)];
          }
          dilate_line_1d(line_in, line_out, py, by);
          for (int j = 0; j < ny; ++j) {
            tmp_y[yz_off + static_cast<std::size_t>(j * nx + i)] = line_out[j + by];
          }
        }
      }
    } else {
      std::memcpy(tmp_y, tmp_x, static_cast<std::size_t>(nx * ny * pz));
    }

    if (bz > 0) {
      const std::size_t xy_plane = static_cast<std::size_t>(nx * ny);
      for (int j = 0; j < ny; ++j) {
        for (int i = 0; i < nx; ++i) {
          const std::size_t ij = static_cast<std::size_t>(j * nx + i);
          for (int k = 0; k < pz; ++k) {
            line_in[k] = tmp_y[static_cast<std::size_t>(k) * xy_plane + ij];
          }
          dilate_line_1d(line_in, line_out, pz, bz);
          for (int k = 0; k < nz; ++k) {
            out_final[static_cast<std::size_t>(k) * xy_plane + ij] = line_out[k + bz];
          }
        }
      }
    } else {
      std::memcpy(out_final, tmp_y, nact);
    }
  }

  // Step 2: Zero dilated flags whose active cell center lies outside RefineRegion.
  const int gs0 = g->GetGridStartIndex(0);
  const int gs1 = g->GetGridStartIndex(1);
  const int gs2 = g->GetGridStartIndex(2);
  for (int k = 0; k < nz; ++k) {
    const bool z_in =
        (rank < 3) || (g->GetCellLeftEdge(2, gs2 + k) + FLOAT(0.5) * g->GetCellWidth(2, gs2 + k) >=
                           RefineRegionLeftEdge[2] &&
                       g->GetCellLeftEdge(2, gs2 + k) + FLOAT(0.5) * g->GetCellWidth(2, gs2 + k) <=
                           RefineRegionRightEdge[2]);
    for (int j = 0; j < ny; ++j) {
      const bool yz_in =
          z_in && ((rank < 2) ||
                   (g->GetCellLeftEdge(1, gs1 + j) + FLOAT(0.5) * g->GetCellWidth(1, gs1 + j) >=
                        RefineRegionLeftEdge[1] &&
                    g->GetCellLeftEdge(1, gs1 + j) + FLOAT(0.5) * g->GetCellWidth(1, gs1 + j) <=
                        RefineRegionRightEdge[1]));
      std::uint8_t *row = out_final + static_cast<std::size_t>((k * ny + j) * nx);
      if (!yz_in) {
        std::memset(row, 0, static_cast<std::size_t>(nx));
        continue;
      }
      for (int i = 0; i < nx; ++i) {
        const FLOAT cx = g->GetCellLeftEdge(0, gs0 + i) + FLOAT(0.5) * g->GetCellWidth(0, gs0 + i);
        if (cx < RefineRegionLeftEdge[0] || cx > RefineRegionRightEdge[0]) {
          row[i] = 0;
        }
      }
    }
  }

  // Step 3: OR in StaticRefineRegion boxes active on this level.
  if (do_static) {
    for (int reg = 0; reg < MAX_STATIC_REGIONS; ++reg) {
      if (StaticRefineRegionLevel[reg] < level) {
        continue;
      }
      FLOAT left[MAX_DIMENSION] = {FLOAT(0), FLOAT(0), FLOAT(0)};
      FLOAT right[MAX_DIMENSION] = {FLOAT(0), FLOAT(0), FLOAT(0)};
      bool overlap = true;
      for (int d = 0; d < rank; ++d) {
        left[d] = std::max(StaticRefineRegionLeftEdge[reg][d], g->GetGridLeftEdge(d));
        right[d] = std::min(StaticRefineRegionRightEdge[reg][d], g->GetGridRightEdge(d));
        if (left[d] >= right[d]) {
          overlap = false;
          break;
        }
      }
      if (!overlap) {
        continue;
      }
      int lo[3] = {0, 0, 0};
      int hi[3] = {0, 0, 0};
      const int adims[3] = {nx, ny, nz};
      for (int d = 0; d < rank; ++d) {
        const int gs = g->GetGridStartIndex(d);
        const FLOAT cle0 = g->GetCellLeftEdge(d, 0);
        const FLOAT cw0 = g->GetCellWidth(d, 0);
        lo[d] = std::max(0, enzo::nint((left[d] - cle0) / cw0) - gs);
        hi[d] = std::min(adims[d] - 1, enzo::nint((right[d] - cle0) / cw0) - 1 - gs);
      }
      for (int k = lo[2]; k <= hi[2]; ++k) {
        for (int j = lo[1]; j <= hi[1]; ++j) {
          std::uint8_t *row = out_final + static_cast<std::size_t>((k * ny + j) * nx);
          for (int i = lo[0]; i <= hi[0]; ++i) {
            row[i] = 1;
          }
        }
      }
    }
  }

  // Step 4: Clear all proper-nesting forbidden boxes inside this grid's active region.
  const auto &forb = plan.local_forbidden[static_cast<std::size_t>(loc_ord)];
  for (const LocalBox3D &fb : forb) {
    for (int k = fb.lo[2]; k <= fb.hi[2]; ++k) {
      for (int j = fb.lo[1]; j <= fb.hi[1]; ++j) {
        std::uint8_t *row = out_final + static_cast<std::size_t>((k * ny + j) * nx);
        for (int i = fb.lo[0]; i <= fb.hi[0]; ++i) {
          row[i] = 0;
        }
      }
    }
  }

  // Step 5: Tally final active flagged cell count.
  int flagged_count = 0;
  for (std::size_t idx = 0; idx < nact; ++idx) {
    flagged_count += (out_final[idx] != 0) ? 1 : 0;
  }
  return flagged_count;
}

// Post-filters candidate Berger-Rigoutsos child sub-boxes against non-convex forbidden
// notches, splitting intersecting boxes via SubtractBox3D and tightening each piece.
void ClipSubgridBoxesAgainstForbiddenRegions(const std::vector<LocalBox3D> &forbidden,
                                             const std::uint8_t *active_flags,
                                             const int act_dims[3], int rank,
                                             std::vector<LocalBox3D> &boxes) {
  if (forbidden.empty() || boxes.empty()) {
    return;
  }
  bool any_hit = false;
  for (const LocalBox3D &b : boxes) {
    for (const LocalBox3D &f : forbidden) {
      if (local_boxes_intersect(b, f)) {
        any_hit = true;
        break;
      }
    }
    if (any_hit) {
      break;
    }
  }
  if (!any_hit) {
    return;
  }

  const int nx = act_dims[0];
  const int ny = act_dims[1];
  std::vector<LocalBox3D> out_boxes;
  out_boxes.reserve(boxes.size() * 2u);
  std::vector<IntBox3D> pieces;
  pieces.reserve(16);

  for (const LocalBox3D &b : boxes) {
    bool hits_b = false;
    for (const LocalBox3D &f : forbidden) {
      if (local_boxes_intersect(b, f)) {
        hits_b = true;
        break;
      }
    }
    if (!hits_b) {
      out_boxes.push_back(b);
      continue;
    }
    pieces.clear();
    IntBox3D ib;
    for (int d = 0; d < 3; ++d) {
      ib.lo[d] = b.lo[d];
      ib.hi[d] = b.hi[d];
    }
    pieces.push_back(ib);
    for (const LocalBox3D &f : forbidden) {
      if (!local_boxes_intersect(b, f)) {
        continue;
      }
      IntBox3D fb;
      for (int d = 0; d < 3; ++d) {
        fb.lo[d] = f.lo[d];
        fb.hi[d] = f.hi[d];
      }
      SubtractBoxesFromList(pieces, fb);
      if (pieces.empty()) {
        break;
      }
    }
    // Shrink every surviving piece to the tightest bounding box of active_flags != 0.
    for (const IntBox3D &p : pieces) {
      int tlo[3] = {static_cast<int>(p.hi[0]), static_cast<int>(p.hi[1]),
                    static_cast<int>(p.hi[2])};
      int thi[3] = {static_cast<int>(p.lo[0]), static_cast<int>(p.lo[1]),
                    static_cast<int>(p.lo[2])};
      bool found = false;
      const int k0 = static_cast<int>(p.lo[2]), k1 = static_cast<int>(p.hi[2]);
      const int j0 = static_cast<int>(p.lo[1]), j1 = static_cast<int>(p.hi[1]);
      const int i0 = static_cast<int>(p.lo[0]), i1 = static_cast<int>(p.hi[0]);
      for (int k = k0; k <= k1; ++k) {
        for (int j = j0; j <= j1; ++j) {
          const std::uint8_t *row = active_flags + static_cast<std::size_t>((k * ny + j) * nx);
          for (int i = i0; i <= i1; ++i) {
            if (row[i] != 0) {
              found = true;
              if (i < tlo[0])
                tlo[0] = i;
              if (i > thi[0])
                thi[0] = i;
              if (j < tlo[1])
                tlo[1] = j;
              if (j > thi[1])
                thi[1] = j;
              if (k < tlo[2])
                tlo[2] = k;
              if (k > thi[2])
                thi[2] = k;
            }
          }
        }
      }
      if (found) {
        LocalBox3D nb;
        for (int d = 0; d < 3; ++d) {
          nb.lo[d] = (d < rank) ? tlo[d] : 0;
          nb.hi[d] = (d < rank) ? thi[d] : 0;
        }
        out_boxes.push_back(nb);
      }
    }
  }

  std::sort(out_boxes.begin(), out_boxes.end(), [](const LocalBox3D &a, const LocalBox3D &b) {
    return std::tie(a.lo[0], a.lo[1], a.lo[2], a.hi[0], a.hi[1], a.hi[2]) <
           std::tie(b.lo[0], b.lo[1], b.lo[2], b.hi[0], b.hi[1], b.hi[2]);
  });
  boxes.swap(out_boxes);
}

// Validates that nested cosmology initial grids (when num_initial_grids > 2) and
// any multi-level StaticRefineRegion boxes satisfy the p-order-coupled proper-nesting
// margin before IC data files are loaded.
int ValidateNestedCosmologyProperNesting(int num_initial_grids, const int grid_levels[],
                                         const FLOAT grid_left[][MAX_DIMENSION],
                                         const FLOAT grid_right[][MAX_DIMENSION],
                                         const TopGridData &MetaData, bool has_baryons) {
  const int n_nest = EffectiveProperNestingMarginForBaryonPresence(has_baryons);
  if (n_nest <= 0) {
    return SUCCESS;
  }
  const int rank = std::clamp(MetaData.TopGridRank, 1, MAX_DIMENSION);
  const int r = std::max(1, RefineBy);
  bool periodic_axis[3] = {false, false, false};
  for (int d = 0; d < rank; ++d) {
    periodic_axis[d] = (MetaData.LeftFaceBoundaryCondition[d] == periodic &&
                        MetaData.RightFaceBoundaryCondition[d] == periodic);
  }

  // Check 1: Validate initial nested grids at level L >= 2 against union of level-(L-1) grids.
  if (num_initial_grids > 2) {
    for (int g = 1; g < num_initial_grids; ++g) {
      const int target_lvl = grid_levels[g];
      if (target_lvl < 2) {
        continue;
      }
      const int parent_lvl = target_lvl - 1;
      std::int64_t dom_cells[3] = {1, 1, 1};
      FLOAT parent_dx[3] = {FLOAT(1), FLOAT(1), FLOAT(1)};
      for (int d = 0; d < rank; ++d) {
        dom_cells[d] =
            static_cast<std::int64_t>(MetaData.TopGridDims[d]) * ipow_i64_clamped(r, parent_lvl);
        parent_dx[d] = (DomainRightEdge[d] - DomainLeftEdge[d]) / static_cast<FLOAT>(dom_cells[d]);
      }

      std::vector<IntBox3D> cover;
      cover.reserve(static_cast<std::size_t>(num_initial_grids));
      for (int p = 0; p < num_initial_grids; ++p) {
        if (grid_levels[p] == parent_lvl) {
          cover.push_back(edges_to_lattice_box(grid_left[p], grid_right[p], rank, dom_cells));
        }
      }
      const IntBox3D child_proj =
          edges_to_lattice_box(grid_left[g], grid_right[g], rank, dom_cells);
      check_box_nesting_or_fail("Initial grid", g, target_lvl, parent_lvl, child_proj, cover, rank,
                                n_nest, dom_cells, periodic_axis, parent_dx);
    }
  }

  // Check 2: Validate explicit multi-level StaticRefineRegion boxes (StaticRefineRegionLevel >= 1).
  for (int reg = 0; reg < MAX_STATIC_REGIONS; ++reg) {
    if (StaticRefineRegionLevel[reg] < 1) {
      continue;
    }
    bool valid_reg = true;
    for (int d = 0; d < rank; ++d) {
      if (StaticRefineRegionLeftEdge[reg][d] >= StaticRefineRegionRightEdge[reg][d]) {
        valid_reg = false;
        break;
      }
    }
    if (!valid_reg) {
      continue;
    }
    const int target_lvl = StaticRefineRegionLevel[reg] + 1;
    const int parent_lvl = target_lvl - 1;
    std::int64_t dom_coarse[3] = {1, 1, 1};
    std::int64_t dom_cells[3] = {1, 1, 1};
    FLOAT parent_dx[3] = {FLOAT(1), FLOAT(1), FLOAT(1)};
    for (int d = 0; d < rank; ++d) {
      dom_coarse[d] =
          static_cast<std::int64_t>(MetaData.TopGridDims[d]) * ipow_i64_clamped(r, parent_lvl - 1);
      dom_cells[d] = dom_coarse[d] * r;
      parent_dx[d] = (DomainRightEdge[d] - DomainLeftEdge[d]) / static_cast<FLOAT>(dom_cells[d]);
    }
    std::vector<IntBox3D> cover;
    for (int p = 0; p < num_initial_grids; ++p) {
      if (grid_levels[p] >= parent_lvl) {
        cover.push_back(edges_to_lattice_box(grid_left[p], grid_right[p], rank, dom_cells));
      }
    }
    // Snap covering static regions on parent_lvl - 1 (which sets runtime level-parent_lvl bounds)
    // and scale by RefineBy so non-grid-aligned coordinates never overestimate coverage.
    for (int sr = 0; sr < MAX_STATIC_REGIONS; ++sr) {
      if (StaticRefineRegionLevel[sr] < parent_lvl - 1) {
        continue;
      }
      bool valid_sr = true;
      for (int d = 0; d < rank; ++d) {
        if (StaticRefineRegionLeftEdge[sr][d] >= StaticRefineRegionRightEdge[sr][d]) {
          valid_sr = false;
          break;
        }
      }
      if (!valid_sr) {
        continue;
      }
      const IntBox3D coarse_cb = edges_to_lattice_box(
          StaticRefineRegionLeftEdge[sr], StaticRefineRegionRightEdge[sr], rank, dom_coarse);
      IntBox3D cb;
      bool non_empty = true;
      for (int d = 0; d < rank; ++d) {
        if (coarse_cb.lo[d] > coarse_cb.hi[d]) {
          non_empty = false;
          break;
        }
        cb.lo[d] = coarse_cb.lo[d] * r;
        cb.hi[d] = (coarse_cb.hi[d] + 1) * r - 1;
      }
      if (non_empty) {
        cover.push_back(cb);
      }
    }
    const IntBox3D child_proj = edges_to_lattice_box(
        StaticRefineRegionLeftEdge[reg], StaticRefineRegionRightEdge[reg], rank, dom_cells);
    bool child_non_empty = true;
    for (int d = 0; d < rank; ++d) {
      if (child_proj.lo[d] > child_proj.hi[d]) {
        child_non_empty = false;
        break;
      }
    }
    if (!child_non_empty) {
      continue;
    }
    check_box_nesting_or_fail("StaticRefineRegion", reg, target_lvl, parent_lvl, child_proj, cover,
                              rank, n_nest, dom_cells, periodic_axis, parent_dx);
  }

  return SUCCESS;
}

}  // namespace enzo::amr
