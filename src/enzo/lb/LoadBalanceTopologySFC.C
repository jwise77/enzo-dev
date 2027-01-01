/***********************************************************************
/
/  TWO-TIER HYBRID PAINTER'S-HILBERT + HIERARCHICAL JONKER-VOLGENANT +
/  CRUX-LITE 1-OPT/2-OPT TOPOLOGY & TREE-AWARE SOLVER (LoadBalancing = 5)
/
************************************************************************/

#include "lb/LoadBalanceTopologySFC.h"

#include "EnzoTarget.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <numeric>
#include <unordered_map>
#include <utility>
#include <vector>

namespace enzo::lb {

// ============================================================================
// 1. Capacitated Minimax 1D Painter's Partition
// ============================================================================

void Partition1DPainters(const double *weights, int n_items, const double *bucket_capacities,
                         int n_buckets, int *bucket_end_indices) {
  if (bucket_end_indices == nullptr || n_buckets <= 0) {
    return;
  }
  if (n_items <= 0 || weights == nullptr) {
    for (int b = 0; b < n_buckets; ++b) {
      bucket_end_indices[b] = -1;
    }
    return;
  }
  if (n_buckets == 1) {
    bucket_end_indices[0] = n_items - 1;
    return;
  }

  std::vector<double> w(static_cast<std::size_t>(n_items), 0.0);
  double total_w = 0.0;
  for (int i = 0; i < n_items; ++i) {
    w[static_cast<std::size_t>(i)] =
        (std::isfinite(weights[i]) && weights[i] > 0.0) ? weights[i] : 0.0;
    total_w += w[static_cast<std::size_t>(i)];
  }

  // Sanitize bucket capacities; default to uniform weights if none are positive.
  std::vector<double> cap(static_cast<std::size_t>(n_buckets), 1.0);
  double total_cap = 0.0;
  double min_pos_cap = std::numeric_limits<double>::infinity();
  for (int b = 0; b < n_buckets; ++b) {
    const double cb = (bucket_capacities != nullptr && std::isfinite(bucket_capacities[b]) &&
                       bucket_capacities[b] > 0.0)
                          ? bucket_capacities[b]
                          : 0.0;
    cap[static_cast<std::size_t>(b)] = cb;
    total_cap += cb;
    if (cb > 0.0 && cb < min_pos_cap) {
      min_pos_cap = cb;
    }
  }
  if (!(total_cap > 0.0)) {
    std::fill(cap.begin(), cap.end(), 1.0);
    total_cap = static_cast<double>(n_buckets);
    min_pos_cap = 1.0;
  }

  if (total_w <= 0.0) {
    // Spread items evenly by count proportional to bucket capacity.
    double cum_cap = 0.0;
    int prev_end = -1;
    for (int b = 0; b < n_buckets - 1; ++b) {
      cum_cap += cap[static_cast<std::size_t>(b)];
      const int target_end =
          static_cast<int>(std::llround((cum_cap / total_cap) * static_cast<double>(n_items))) - 1;
      prev_end = std::clamp(target_end, prev_end, n_items - 1);
      bucket_end_indices[b] = prev_end;
    }
    bucket_end_indices[n_buckets - 1] = n_items - 1;
    return;
  }

  // Prefix sums of weights and suffix sums of capacities for O(1) feasibility lookahead.
  std::vector<double> pref_w(static_cast<std::size_t>(n_items) + 1u, 0.0);
  for (int i = 0; i < n_items; ++i) {
    pref_w[static_cast<std::size_t>(i) + 1u] =
        pref_w[static_cast<std::size_t>(i)] + w[static_cast<std::size_t>(i)];
  }

  // Test whether all items fit into n_buckets at max load-per-capacity ratio `tau`.
  // Note: if a single indivisible item w[i] exceeds tau * cap[b], a bucket is allowed to hold
  // that single item alone only when w[i] <= tau * cap[b]; thus binary search lower-bounds tau
  // so every single item has at least one feasible sequence of buckets.
  auto feasible = [&](double tau) -> bool {
    int idx = 0;
    for (int b = 0; b < n_buckets && idx < n_items; ++b) {
      const double lim = tau * cap[static_cast<std::size_t>(b)];
      if (!(lim > 0.0)) {
        continue;
      }
      if (w[static_cast<std::size_t>(idx)] > lim) {
        continue;
      }
      // Binary search furthest end_idx >= idx such that pref_w[end_idx + 1] - pref_w[idx] <= lim.
      const double target_pref = pref_w[static_cast<std::size_t>(idx)] + lim * (1.0 + 1.0e-14);
      auto it = std::upper_bound(pref_w.begin() + idx + 1, pref_w.end(), target_pref);
      const int next_idx = static_cast<int>(it - pref_w.begin()) - 1;
      idx = std::max(idx + 1, next_idx);
    }
    return (idx >= n_items);
  };

  double lo = total_w / total_cap;
  double hi = total_w / min_pos_cap;
  if (hi < lo) {
    hi = lo;
  }
  for (int iter = 0; iter < 60; ++iter) {
    const double mid = 0.5 * (lo + hi);
    if (feasible(mid)) {
      hi = mid;
    } else {
      lo = mid;
    }
  }
  const double tau_star = hi * (1.0 + 1.0e-11);

  // Suffix feasibility DP / minimum starting index `min_start[b]` that can fit into buckets
  // [b .. n_buckets - 1] under `tau_star`, computed in O(n_buckets * log(n_items)) backwards!
  // This allows forward reconstruction to target the remaining average ratio `rem_w / rem_cap`
  // while guaranteeing suffix feasibility <= tau_star (preventing 1 giant item from causing
  // greedy over-packing of earlier buckets).
  std::vector<int> min_start(static_cast<std::size_t>(n_buckets) + 1u, n_items);
  min_start[static_cast<std::size_t>(n_buckets)] = n_items;
  for (int b = n_buckets - 1; b >= 0; --b) {
    const int req_end = min_start[static_cast<std::size_t>(b) + 1u];
    const double lim = tau_star * cap[static_cast<std::size_t>(b)];
    if (req_end <= 0 || !(lim > 0.0)) {
      min_start[static_cast<std::size_t>(b)] = req_end;
      continue;
    }
    const double min_pref = pref_w[static_cast<std::size_t>(req_end)] - lim * (1.0 + 1.0e-13);
    auto it = std::lower_bound(pref_w.begin(), pref_w.begin() + req_end + 1, min_pref);
    int s = static_cast<int>(it - pref_w.begin());
    // Double check due to floating-point rounding.
    while (s < req_end && (pref_w[static_cast<std::size_t>(req_end)] -
                           pref_w[static_cast<std::size_t>(s)]) > lim * (1.0 + 1.0e-12)) {
      ++s;
    }
    min_start[static_cast<std::size_t>(b)] = s;
  }

  std::vector<double> suf_cap(static_cast<std::size_t>(n_buckets) + 1u, 0.0);
  for (int b = n_buckets - 1; b >= 0; --b) {
    suf_cap[static_cast<std::size_t>(b)] =
        suf_cap[static_cast<std::size_t>(b) + 1u] + cap[static_cast<std::size_t>(b)];
  }

  int cur = 0;
  for (int b = 0; b < n_buckets - 1; ++b) {
    const double cb = cap[static_cast<std::size_t>(b)];
    if (cur >= n_items || !(cb > 0.0)) {
      bucket_end_indices[b] = cur - 1;
      continue;
    }
    const double lim = tau_star * cb * (1.0 + 1.0e-12);
    // Max exclusive end `hi_next` allowed in bucket b under tau_star.
    const double max_pref = pref_w[static_cast<std::size_t>(cur)] + lim;
    auto it_hi = std::upper_bound(pref_w.begin() + cur, pref_w.end(), max_pref);
    int hi_next = std::max(cur, static_cast<int>(it_hi - pref_w.begin()) - 1);
    const int lo_next =
        std::min(hi_next, std::max(cur, min_start[static_cast<std::size_t>(b) + 1u]));

    // Target ideal weight for bucket b from remaining suffix average.
    const double rem_w = total_w - pref_w[static_cast<std::size_t>(cur)];
    const double rem_c = suf_cap[static_cast<std::size_t>(b)];
    const double ideal_w = (rem_c > 0.0) ? (rem_w * (cb / rem_c)) : rem_w;
    const double ideal_pref = pref_w[static_cast<std::size_t>(cur)] + ideal_w;

    auto it_id =
        std::lower_bound(pref_w.begin() + lo_next, pref_w.begin() + hi_next + 1, ideal_pref);
    int cand1 = std::clamp(static_cast<int>(it_id - pref_w.begin()), lo_next, hi_next);
    int cand0 = std::max(lo_next, cand1 - 1);

    const double err0 =
        std::abs((pref_w[static_cast<std::size_t>(cand0)] - pref_w[static_cast<std::size_t>(cur)]) -
                 ideal_w);
    const double err1 =
        std::abs((pref_w[static_cast<std::size_t>(cand1)] - pref_w[static_cast<std::size_t>(cur)]) -
                 ideal_w);
    cur = (err0 <= err1) ? cand0 : cand1;
    bucket_end_indices[b] = cur - 1;
  }
  bucket_end_indices[n_buckets - 1] = n_items - 1;
}

// ============================================================================
// 2. Rectangular Jonker-Volgenant Min-Cost Bipartite Matching
// ============================================================================

void SolveMinCostAssignmentJV(const double *cost_matrix, int n_rows, int n_cols,
                              int *row_to_col_out) {
  if (row_to_col_out == nullptr || n_rows <= 0) {
    return;
  }
  if (n_cols <= 0 || cost_matrix == nullptr) {
    for (int i = 0; i < n_rows; ++i) {
      row_to_col_out[i] = 0;
    }
    return;
  }

  // If n_rows > n_cols (unusual fallback), transpose / pad virtual columns so every row gets a
  // valid assignment in [0, n_cols).
  if (n_rows > n_cols) {
    for (int r0 = 0; r0 < n_rows; r0 += n_cols) {
      const int sub_r = std::min(n_cols, n_rows - r0);
      SolveMinCostAssignmentJV(cost_matrix + static_cast<std::size_t>(r0) * n_cols, sub_r, n_cols,
                               row_to_col_out + r0);
    }
    return;
  }

  // 1-indexed potentials u[0..n_rows], v[0..n_cols], column match p[0..n_cols], way[0..n_cols].
  double min_c = 0.0;
  for (int i = 0; i < n_rows; ++i) {
    for (int j = 0; j < n_cols; ++j) {
      const double c = cost_matrix[static_cast<std::size_t>(i) * n_cols + j];
      if (std::isfinite(c) && c < min_c) {
        min_c = c;
      }
    }
  }
  const double shift = (min_c < 0.0) ? (-min_c) : 0.0;
  constexpr double kInf = 1.0e100;

  std::vector<double> u(static_cast<std::size_t>(n_rows + 1), 0.0);
  std::vector<double> v(static_cast<std::size_t>(n_cols + 1), 0.0);
  std::vector<int> p(static_cast<std::size_t>(n_cols + 1), 0);
  std::vector<int> way(static_cast<std::size_t>(n_cols + 1), 0);
  std::vector<double> minv(static_cast<std::size_t>(n_cols + 1), kInf);
  std::vector<std::uint8_t> used(static_cast<std::size_t>(n_cols + 1), 0);

  // Augment shortest alternating path for 1-indexed row i using dual potentials (u, v).
  for (int i = 1; i <= n_rows; ++i) {
    p[0] = i;
    int j0 = 0;
    std::fill(minv.begin(), minv.end(), kInf);
    std::fill(used.begin(), used.end(), 0);

    do {
      used[static_cast<std::size_t>(j0)] = 1;
      const int i0 = p[static_cast<std::size_t>(j0)];
      double delta = kInf;
      int j1 = -1;
      const double *row_ptr =
          cost_matrix + static_cast<std::size_t>(i0 - 1) * static_cast<std::size_t>(n_cols);

      for (int j = 1; j <= n_cols; ++j) {
        if (used[static_cast<std::size_t>(j)] != 0) {
          continue;
        }
        double raw = row_ptr[j - 1];
        if (!std::isfinite(raw)) {
          raw = 1.0e50;
        }
        const double cur =
            (raw + shift) - u[static_cast<std::size_t>(i0)] - v[static_cast<std::size_t>(j)];
        if (cur < minv[static_cast<std::size_t>(j)]) {
          minv[static_cast<std::size_t>(j)] = cur;
          way[static_cast<std::size_t>(j)] = j0;
        }
        if (minv[static_cast<std::size_t>(j)] < delta || j1 < 0) {
          delta = minv[static_cast<std::size_t>(j)];
          j1 = j;
        }
      }

      if (j1 < 0) {
        break;
      }
      if (!std::isfinite(delta)) {
        delta = 0.0;
      }

      // Update row/column dual potentials and reduce slack along unmatched columns.
      for (int j = 0; j <= n_cols; ++j) {
        if (used[static_cast<std::size_t>(j)] != 0) {
          u[static_cast<std::size_t>(p[static_cast<std::size_t>(j)])] += delta;
          v[static_cast<std::size_t>(j)] -= delta;
        } else {
          minv[static_cast<std::size_t>(j)] -= delta;
        }
      }
      j0 = j1;
    } while (p[static_cast<std::size_t>(j0)] != 0);

    // Flip matching along the recorded predecessor chain back to sentinel column 0.
    while (j0 != 0) {
      const int j1 = way[static_cast<std::size_t>(j0)];
      p[static_cast<std::size_t>(j0)] = p[static_cast<std::size_t>(j1)];
      j0 = j1;
    }
  }

  for (int i = 0; i < n_rows; ++i) {
    row_to_col_out[i] = -1;
  }
  for (int j = 1; j <= n_cols; ++j) {
    const int row1 = p[static_cast<std::size_t>(j)];
    if (row1 >= 1 && row1 <= n_rows) {
      row_to_col_out[row1 - 1] = j - 1;
    }
  }
  // Defensive fallback if degenerate Inf inputs left any row unmatched.
  std::vector<std::uint8_t> col_taken(static_cast<std::size_t>(n_cols), 0);
  for (int i = 0; i < n_rows; ++i) {
    if (row_to_col_out[i] >= 0 && row_to_col_out[i] < n_cols) {
      col_taken[static_cast<std::size_t>(row_to_col_out[i])] = 1;
    }
  }
  int free_c = 0;
  for (int i = 0; i < n_rows; ++i) {
    if (row_to_col_out[i] < 0) {
      while (free_c < n_cols && col_taken[static_cast<std::size_t>(free_c)] != 0) {
        ++free_c;
      }
      row_to_col_out[i] = (free_c < n_cols) ? free_c : (i % n_cols);
      if (free_c < n_cols) {
        col_taken[static_cast<std::size_t>(free_c)] = 1;
      }
    }
  }
}

// ============================================================================
// 3. Peer-Coalesced Critical-Path Evaluator & Incremental State
// ============================================================================

namespace {

struct IncrementalPartitionState {
  const GridBalanceItem *items = nullptr;
  int num_grids = 0;
  const SiblingCommEdge *sib_edges = nullptr;
  int num_sib_edges = 0;
  // Optional symmetrized edge list populated only when input sibling edges are asymmetric,
  // guaranteeing that move_grid(g, new_p) followed by move_grid(g, old_p) is strictly involutive.
  std::vector<SiblingCommEdge> sym_edges_owned;
  std::vector<int> sym_begin_owned;
  std::vector<int> sym_end_owned;
  int edge_begin(int g) const noexcept {
    return sym_begin_owned.empty() ? std::max(0, items[g].sib_edge_begin)
                                   : sym_begin_owned[static_cast<std::size_t>(g)];
  }
  int edge_end(int g) const noexcept {
    return sym_end_owned.empty() ? std::min(num_sib_edges, items[g].sib_edge_end)
                                 : sym_end_owned[static_cast<std::size_t>(g)];
  }
  int sib_msg_phases = 1;
  const enzo::topo::TopologyInfo *topo = nullptr;
  const enzo::topo::TierCommModel *comm = nullptr;
  double inv_k_reb = 1.0;
  double rank_cap = std::numeric_limits<double>::infinity();
  double node_cap = std::numeric_limits<double>::infinity();

  std::vector<int> proc;              // length num_grids
  std::vector<int> rank_grid_count;   // length P (number of grids currently placed on rank p)
  std::vector<double> debt_sec;       // length P (pre-multiplied by kStragglerDebtWeight)
  std::vector<double> rank_comp_sec;  // length P
  std::vector<double> rank_sib_byte_sec;
  std::vector<double> rank_sib_lat_sec;
  std::vector<double> rank_par_byte_sec;
  std::vector<double> rank_par_lat_sec;
  std::vector<double> rank_mig_sec;
  std::vector<double> rank_mem;
  std::vector<double> node_mem;

  struct PeerPhaseHist {
    std::array<std::pair<int, int>, 6> inline_bins{};
    int n_inline = 0;
    std::vector<std::pair<int, int>> overflow_bins;  // Rare fallback for > 6 distinct phase masks

    bool empty() const noexcept { return n_inline == 0 && overflow_bins.empty(); }

    void clear() noexcept {
      n_inline = 0;
      overflow_bins.clear();
    }

    // Return maximum active message phase count across all bins (0 when empty).
    int max_phases() const noexcept {
      int m = 0;
      for (int i = 0; i < n_inline; ++i) {
        if (inline_bins[static_cast<std::size_t>(i)].second > 0 &&
            inline_bins[static_cast<std::size_t>(i)].first > m) {
          m = inline_bins[static_cast<std::size_t>(i)].first;
        }
      }
      for (const auto &kv : overflow_bins) {
        if (kv.second > 0 && kv.first > m) {
          m = kv.first;
        }
      }
      return m;
    }

    // Adjust count for `phases` by `delta`, prune empty bins, and return new max.
    int update(int phases, int delta) {
      for (int i = 0; i < n_inline; ++i) {
        if (inline_bins[static_cast<std::size_t>(i)].first == phases) {
          const int nv = std::max(0, inline_bins[static_cast<std::size_t>(i)].second + delta);
          if (nv == 0) {
            inline_bins[static_cast<std::size_t>(i)] =
                inline_bins[static_cast<std::size_t>(n_inline - 1)];
            --n_inline;
          } else {
            inline_bins[static_cast<std::size_t>(i)].second = nv;
          }
          return max_phases();
        }
      }
      for (auto it = overflow_bins.begin(); it != overflow_bins.end(); ++it) {
        if (it->first == phases) {
          it->second = std::max(0, it->second + delta);
          if (it->second == 0) {
            overflow_bins.erase(it);
          }
          return max_phases();
        }
      }
      if (delta > 0) {
        if (n_inline < 6) {
          inline_bins[static_cast<std::size_t>(n_inline++)] = {phases, delta};
        } else {
          overflow_bins.emplace_back(phases, delta);
        }
      }
      return max_phases();
    }
  };

  struct FlatPeerScratch {
    std::vector<int> sib_counts;
    std::vector<int> mig_counts;
    std::vector<int> par_max_phase;
    std::vector<PeerPhaseHist> par_hists;
    std::vector<std::size_t> touched_sib;
    std::vector<std::size_t> touched_mig;
    std::vector<std::size_t> touched_par;

    // Initializes scratch arrays on first use or resets only previously touched peer slots.
    void prepare(std::size_t pp) {
      if (sib_counts.size() < pp) {
        sib_counts.assign(pp, 0);
        mig_counts.assign(pp, 0);
        par_max_phase.assign(pp, 0);
        par_hists.assign(pp, PeerPhaseHist{});
        touched_sib.clear();
        touched_mig.clear();
        touched_par.clear();
        return;
      }
      for (std::size_t idx : touched_sib) {
        sib_counts[idx] = 0;
      }
      for (std::size_t idx : touched_mig) {
        mig_counts[idx] = 0;
      }
      for (std::size_t idx : touched_par) {
        par_max_phase[idx] = 0;
        par_hists[idx].clear();
      }
      touched_sib.clear();
      touched_mig.clear();
      touched_par.clear();
    }
  };

  static FlatPeerScratch &flat_peer_scratch(int slot) noexcept {
    static thread_local FlatPeerScratch s_ws[2];
    return s_ws[slot & 1];
  }

  // Sparse peer active-edge & involutive parent-phase counters (< 2 MB even at P = 16,384 ranks),
  // backed by reusable thread_local flat P x P tables with O(touched) clearing when P <= 512.
  static constexpr int kFlatPeerLimit = 512;
  bool use_flat_peers = false;
  int flat_stride = 0;
  int *flat_sib_counts = nullptr;
  int *flat_mig_counts = nullptr;
  int *flat_par_max_phase = nullptr;
  PeerPhaseHist *flat_par_hists = nullptr;
  std::vector<std::size_t> *flat_touched_sib = nullptr;
  std::vector<std::size_t> *flat_touched_mig = nullptr;
  std::vector<std::size_t> *flat_touched_par = nullptr;
  std::vector<std::unordered_map<int, int>> sib_peer_counts;
  std::vector<std::unordered_map<int, PeerPhaseHist>> par_peer_hists;
  std::vector<std::unordered_map<int, int>> mig_peer_counts;

  double total_steady_comm_sec = 0.0;  // sum_p (T_sib,p + T_par,p)

  int tier(int u, int v) const noexcept { return enzo::topo::RankPairTierDistance(*topo, u, v); }

  double rank_steady_comm(int p) const noexcept {
    const std::size_t pi = static_cast<std::size_t>(p);
    return rank_sib_byte_sec[pi] + rank_sib_lat_sec[pi] + rank_par_byte_sec[pi] +
           rank_par_lat_sec[pi];
  }

  double rank_load(int p) const noexcept {
    const std::size_t pi = static_cast<std::size_t>(p);
    return rank_comp_sec[pi] + kCommOverlapFactor * rank_steady_comm(p) +
           inv_k_reb * rank_mig_sec[pi];
  }

  double rank_eff_crit(int p) const noexcept {
    return rank_load(p) + debt_sec[static_cast<std::size_t>(p)];
  }

  // Critical path evaluated over occupied ranks (`rank_grid_count[p] > 0`) so out-of-zoom / empty
  // ranks carrying coarse straggler debt never mask fine-level stragglers or collapse Pass 2.
  double max_critical_path(int *argmax_out = nullptr) const noexcept {
    double hi = -std::numeric_limits<double>::infinity();
    int best_p = 0;
    bool found_occupied = false;
    for (int p = 0; p < topo->num_ranks; ++p) {
      if (num_grids > 0 && rank_grid_count[static_cast<std::size_t>(p)] <= 0) {
        continue;
      }
      found_occupied = true;
      const double v = rank_eff_crit(p);
      if (v > hi) {
        hi = v;
        best_p = p;
      }
    }
    if (!found_occupied) {
      for (int p = 0; p < topo->num_ranks; ++p) {
        const double v = rank_eff_crit(p);
        if (v > hi) {
          hi = v;
          best_p = p;
        }
      }
    }
    if (argmax_out != nullptr) {
      *argmax_out = best_p;
    }
    return hi;
  }

  // Maximum raw rank_load(p) (excluding straggler debt) across occupied ranks.
  double max_raw_rank_load() const noexcept {
    double hi = 0.0;
    for (int p = 0; p < topo->num_ranks; ++p) {
      if (num_grids > 0 && rank_grid_count[static_cast<std::size_t>(p)] <= 0) {
        continue;
      }
      hi = std::max(hi, rank_load(p));
    }
    return hi;
  }

  double objective() const noexcept {
    return max_critical_path() + kNetworkTrafficWeight * total_steady_comm_sec;
  }

  // Return true iff every rank and node stays within its memory cap (1e-9 tolerance).
  bool all_caps_satisfied() const noexcept {
    for (int p = 0; p < topo->num_ranks; ++p) {
      if (rank_mem[static_cast<std::size_t>(p)] > rank_cap * (1.0 + 1.0e-9)) {
        return false;
      }
    }
    for (int n = 0; n < topo->num_nodes; ++n) {
      if (node_mem[static_cast<std::size_t>(n)] > node_cap * (1.0 + 1.0e-9)) {
        return false;
      }
    }
    return true;
  }

  // Update directed active sibling edge count from rank p to q (no-op if p == q).
  // Uses flat P x P storage when use_flat_peers is true, else sparse hash maps; adjusts
  // rank_sib_lat_sec[p] and total_steady_comm_sec when count crosses zero.
  void adjust_sib_peer(int p, int q, int delta_edges) {
    if (p == q || p < 0 || q < 0) {
      return;
    }
    int old_cnt = 0;
    int new_cnt = 0;
    if (use_flat_peers) {
      const std::size_t idx = static_cast<std::size_t>(p) * static_cast<std::size_t>(flat_stride) +
                              static_cast<std::size_t>(q);
      int &slot = flat_sib_counts[idx];
      old_cnt = slot;
      new_cnt = std::max(0, old_cnt + delta_edges);
      if (old_cnt == 0 && new_cnt > 0) {
        flat_touched_sib->push_back(idx);
      }
      slot = new_cnt;
    } else {
      auto &mp = sib_peer_counts[static_cast<std::size_t>(p)];
      auto it = mp.find(q);
      old_cnt = (it != mp.end()) ? it->second : 0;
      new_cnt = std::max(0, old_cnt + delta_edges);
      if (new_cnt == 0) {
        if (it != mp.end()) {
          mp.erase(it);
        }
      } else if (it != mp.end()) {
        it->second = new_cnt;
      } else {
        mp.emplace(q, new_cnt);
      }
    }
    if ((old_cnt > 0) != (new_cnt > 0)) {
      const double lat = static_cast<double>(sib_msg_phases) * comm->alpha(tier(p, q));
      const double sign = (new_cnt > 0) ? 1.0 : -1.0;
      rank_sib_lat_sec[static_cast<std::size_t>(p)] =
          std::max(0.0, rank_sib_lat_sec[static_cast<std::size_t>(p)] + sign * lat);
      total_steady_comm_sec = std::max(0.0, total_steady_comm_sec + sign * lat);
    }
  }

  // Update involutive parent/root-subtree message-phase histogram between p and par_p.
  // Tracks max active phases per peer pair; adds/subtracts only the max-phase latency
  // delta (seconds) on rank_par_lat_sec[p] and total_steady_comm_sec.
  void adjust_par_peer(int p, int par_p, int phases, int delta) {
    if (p == par_p || p < 0 || par_p < 0 || phases <= 0) {
      return;
    }
    const std::size_t pi = static_cast<std::size_t>(p);
    int old_ph = 0;
    int new_ph = 0;
    if (use_flat_peers) {
      const std::size_t idx = static_cast<std::size_t>(p) * static_cast<std::size_t>(flat_stride) +
                              static_cast<std::size_t>(par_p);
      old_ph = flat_par_max_phase[idx];
      if (old_ph == 0 && delta <= 0) {
        return;
      }
      if (old_ph == 0 && delta > 0) {
        flat_touched_par->push_back(idx);
      }
      new_ph = flat_par_hists[idx].update(phases, delta);
      flat_par_max_phase[idx] = new_ph;
    } else {
      // Sparse peer map path for P > kFlatPeerLimit; erase empty histograms to cap RAM.
      auto &mp = par_peer_hists[pi];
      auto it = mp.find(par_p);
      old_ph = (it != mp.end()) ? it->second.max_phases() : 0;
      if (it == mp.end()) {
        if (delta <= 0) {
          return;
        }
        PeerPhaseHist h;
        new_ph = h.update(phases, delta);
        mp.emplace(par_p, std::move(h));
      } else {
        new_ph = it->second.update(phases, delta);
        if (it->second.empty()) {
          mp.erase(it);
        }
      }
    }
    // Apply only the delta in max active message phases to coalesced peer latency.
    if (new_ph != old_ph) {
      const double dlat = static_cast<double>(new_ph - old_ph) * comm->alpha(tier(p, par_p));
      rank_par_lat_sec[pi] = std::max(0.0, rank_par_lat_sec[pi] + dlat);
      total_steady_comm_sec = std::max(0.0, total_steady_comm_sec + dlat);
    }
  }

  // Update active migration-source peer count from destination p to old_p (no-op if
  // p == old_p); adds or subtracts one tier latency alpha (seconds) on rank_mig_sec[p]
  // when the peer count transitions between 0 and >0.
  void adjust_mig_peer(int p, int old_p, int delta) {
    if (p == old_p || p < 0 || old_p < 0) {
      return;
    }
    const std::size_t pi = static_cast<std::size_t>(p);
    int old_cnt = 0;
    int new_cnt = 0;
    if (use_flat_peers) {
      const std::size_t idx = static_cast<std::size_t>(p) * static_cast<std::size_t>(flat_stride) +
                              static_cast<std::size_t>(old_p);
      int &slot = flat_mig_counts[idx];
      old_cnt = slot;
      new_cnt = std::max(0, old_cnt + delta);
      if (old_cnt == 0 && new_cnt > 0) {
        flat_touched_mig->push_back(idx);
      }
      slot = new_cnt;
    } else {
      auto &mp = mig_peer_counts[pi];
      old_cnt = mp[old_p];
      new_cnt = std::max(0, old_cnt + delta);
      if (new_cnt == 0) {
        mp.erase(old_p);
      } else {
        mp[old_p] = new_cnt;
      }
    }
    if ((old_cnt > 0) != (new_cnt > 0)) {
      const double lat = comm->alpha(tier(p, old_p));
      const double sign = (new_cnt > 0) ? 1.0 : -1.0;
      rank_mig_sec[pi] = std::max(0.0, rank_mig_sec[pi] + sign * lat);
    }
  }

  // Cross-rank parent and root-subtree CIC bandwidth time (s) for placing `it` on `p`.
  double grid_non_sib_par_bytes_sec(const GridBalanceItem &it, int p) const noexcept {
    double s = 0.0;
    if (it.parent_proc >= 0 && it.parent_proc != p && it.parent_comm_bytes > 0.0) {
      s += it.parent_comm_bytes * comm->gamma(tier(p, it.parent_proc));
    }
    if (it.root_subtree_proc >= 0 && it.root_subtree_proc != p && it.root_cic_bytes > 0.0) {
      s += it.root_cic_bytes * comm->gamma(tier(p, it.root_subtree_proc));
    }
    return s;
  }

  // One-time migration bandwidth time (s) for saved old-owner and remaining bytes.
  double grid_mig_bytes_sec(const GridBalanceItem &it, int p) const noexcept {
    double m = 0.0;
    const double saved = std::max(0.0, std::min(it.saved_old_bytes, it.full_baryon_bytes));
    const double rem = std::max(0.0, it.full_baryon_bytes - saved);
    if (it.old_proc >= 0 && it.old_proc != p && saved > 0.0) {
      m += saved * comm->gamma(tier(p, it.old_proc));
    }
    if (rem > 0.0) {
      const int src = (it.parent_proc >= 0) ? it.parent_proc : it.current_proc;
      if (src >= 0 && src != p) {
        m += rem * comm->gamma(tier(p, src));
      }
    }
    return m;
  }

  // ==========================================================================
  // Initialize Incremental Partition State From an Initial Assignment
  //
  // PURPOSE:
  //   Bind read-only grid, sibling CSR, topology, and tier-cost inputs and compute all
  //   per-rank/per-node load, memory, and coalesced peer-latency accumulators matching
  //   `init_proc` in O(G + E + P^2) (flat peers) or O(G + E) (sparse peers).
  //
  // SYMMETRY & DEBT INVARIANTS:
  //   Verifies 3D sibling CSR symmetry and averages asymmetric (u -> v)/(v -> u) byte
  //   weights into an owned undirected CSR copy so `move_grid(g, q)` followed by
  //   `move_grid(g, p)` is strictly involutive. Clamps per-rank straggler debt (s) to
  //   +/- 2x mean occupied rank compute work.
  //
  // ALGORITHM STEPS:
  //   Step 1: Bind caller descriptors and clear owned symmetrized CSR buffers.
  //   Step 2: Validate sibling CSR symmetry (2a) and build undirected copy if needed (2b).
  //   Step 3: Store topology/comm refs, rebuild amortization, caps, and clamped debt.
  //   Step 4: Zero rank/node accumulators and seed base memory bytes from other levels.
  //   Step 5: Allocate flat (P <= 256) or sparse per-rank peer-latency tracking tables.
  //   Step 6: Accumulate per-grid compute, memory, parent/CIC, migration, and sibling
  //           costs under `init_proc`.
  // ==========================================================================
  void init(const GridBalanceItem *in_items, int n_grids, const SiblingCommEdge *in_edges,
            int n_edges, int sib_phases, const enzo::topo::TopologyInfo &in_topo,
            const enzo::topo::TierCommModel &in_comm, const double *base_rank_mem,
            const double *base_node_mem, const double *debt_in, int k_reb, double r_cap,
            double n_cap, const int *init_proc, int scratch_slot = 0) {
    // Step 1: Bind input grid descriptors and clear owned symmetrized CSR buffers.
    items = in_items;
    num_grids = n_grids;
    sib_edges = in_edges;
    num_sib_edges = n_edges;
    sym_edges_owned.clear();
    sym_begin_owned.clear();
    sym_end_owned.clear();

    // Step 2: Verify 3D sibling CSR symmetry, building a symmetrized undirected CSR copy
    //         so single-grid moves (`move_grid(g, q)` then `move_grid(g, p)`) invert cleanly.
    if (in_edges != nullptr && n_edges > 0 && n_grids > 0) {
      bool is_symmetric = true;
      auto pack_key = [](int a, int b) noexcept -> std::uint64_t {
        return (static_cast<std::uint64_t>(static_cast<std::uint32_t>(a)) << 32) |
               static_cast<std::uint32_t>(b);
      };

      // Step 2a: Accumulate directed (u -> v) byte weights and check bidirectional equality.
      std::unordered_map<std::uint64_t, double> edge_w;
      edge_w.reserve(static_cast<std::size_t>(n_edges) * 2u);
      for (int g = 0; g < n_grids; ++g) {
        const int eb = std::max(0, in_items[g].sib_edge_begin);
        const int ee = std::min(n_edges, in_items[g].sib_edge_end);
        for (int e = eb; e < ee; ++e) {
          const int v = in_edges[e].neighbor_grid;
          if (v < 0 || v >= n_grids || v == g) {
            continue;
          }
          edge_w[pack_key(g, v)] += std::max(0.0, in_edges[e].comm_bytes);
        }
      }
      for (const auto &kv : edge_w) {
        const int u = static_cast<int>(kv.first >> 32);
        const int v = static_cast<int>(kv.first & 0xFFFFFFFFu);
        auto it_rev = edge_w.find(pack_key(v, u));
        if (it_rev == edge_w.end() || std::abs(it_rev->second - kv.second) > 1.0e-12 * kv.second) {
          is_symmetric = false;
          break;
        }
      }

      // Step 2b: Construct symmetric undirected CSR averaging (u -> v) and (v -> u) bytes.
      if (!is_symmetric) {
        std::unordered_map<std::uint64_t, double> sym_map;
        sym_map.reserve(edge_w.size());
        for (const auto &kv : edge_w) {
          const int u = static_cast<int>(kv.first >> 32);
          const int v = static_cast<int>(kv.first & 0xFFFFFFFFu);
          if (u < v) {
            auto it_rev = edge_w.find(pack_key(v, u));
            const double w_rev = (it_rev != edge_w.end()) ? it_rev->second : 0.0;
            const double w_avg = 0.5 * (kv.second + w_rev);
            if (w_avg > 0.0) {
              sym_map[pack_key(u, v)] = w_avg;
              sym_map[pack_key(v, u)] = w_avg;
            }
          } else if (edge_w.find(pack_key(v, u)) == edge_w.end()) {
            const double w_avg = 0.5 * kv.second;
            if (w_avg > 0.0) {
              sym_map[pack_key(u, v)] = w_avg;
              sym_map[pack_key(v, u)] = w_avg;
            }
          }
        }
        // Build CSR row offsets (sym_begin_owned/sym_end_owned) and scatter undirected edges.
        std::vector<int> counts(static_cast<std::size_t>(n_grids), 0);
        for (const auto &kv : sym_map) {
          counts[static_cast<std::size_t>(kv.first >> 32)]++;
        }
        sym_begin_owned.assign(static_cast<std::size_t>(n_grids), 0);
        sym_end_owned.assign(static_cast<std::size_t>(n_grids), 0);
        int off = 0;
        for (int g = 0; g < n_grids; ++g) {
          sym_begin_owned[static_cast<std::size_t>(g)] = off;
          off += counts[static_cast<std::size_t>(g)];
          sym_end_owned[static_cast<std::size_t>(g)] = sym_begin_owned[static_cast<std::size_t>(g)];
        }
        sym_edges_owned.resize(static_cast<std::size_t>(off));
        for (const auto &kv : sym_map) {
          const int u = static_cast<int>(kv.first >> 32);
          const int v = static_cast<int>(kv.first & 0xFFFFFFFFu);
          const int pos = sym_end_owned[static_cast<std::size_t>(u)]++;
          sym_edges_owned[static_cast<std::size_t>(pos)] = SiblingCommEdge{v, kv.second};
        }
        sib_edges = sym_edges_owned.data();
        num_sib_edges = static_cast<int>(sym_edges_owned.size());
      }
    }

    // Step 3: Configure topology/comm refs, rebuild amortization, memory caps, and clamped
    //         per-rank straggler debt (bounded to +-2x mean occupied rank compute work).
    sib_msg_phases = std::max(1, sib_phases);
    topo = &in_topo;
    comm = &in_comm;
    inv_k_reb = 1.0 / static_cast<double>(std::max(1, k_reb));
    rank_cap = r_cap;
    node_cap = n_cap;

    const int P = in_topo.num_ranks;
    const int N = in_topo.num_nodes;
    proc.assign(init_proc, init_proc + n_grids);
    rank_grid_count.assign(static_cast<std::size_t>(P), 0);
    double sum_work = 0.0;
    for (int g = 0; g < n_grids; ++g) {
      sum_work += std::max(0.0, items[g].work_sec);
    }
    const double mean_occ_work = sum_work / static_cast<double>(std::max(1, std::min(P, n_grids)));
    const double max_debt_mag = std::max(1.0e-15, 2.0 * mean_occ_work);

    debt_sec.assign(static_cast<std::size_t>(P), 0.0);
    if (debt_in != nullptr) {
      for (int p = 0; p < P; ++p) {
        if (std::isfinite(debt_in[p])) {
          debt_sec[static_cast<std::size_t>(p)] =
              std::clamp(kStragglerDebtWeight * debt_in[p], -max_debt_mag, max_debt_mag);
        }
      }
    }

    // Step 4: Zero per-rank compute/comm/migration accumulators and seed baseline rank and
    //         node memory footprints from coarser AMR levels.
    rank_comp_sec.assign(static_cast<std::size_t>(P), 0.0);
    rank_sib_byte_sec.assign(static_cast<std::size_t>(P), 0.0);
    rank_sib_lat_sec.assign(static_cast<std::size_t>(P), 0.0);
    rank_par_byte_sec.assign(static_cast<std::size_t>(P), 0.0);
    rank_par_lat_sec.assign(static_cast<std::size_t>(P), 0.0);
    rank_mig_sec.assign(static_cast<std::size_t>(P), 0.0);
    rank_mem.assign(static_cast<std::size_t>(P), 0.0);
    node_mem.assign(static_cast<std::size_t>(N), 0.0);

    for (int p = 0; p < P; ++p) {
      if (base_rank_mem != nullptr && std::isfinite(base_rank_mem[p]) && base_rank_mem[p] > 0.0) {
        rank_mem[static_cast<std::size_t>(p)] = base_rank_mem[p];
      }
    }
    for (int n = 0; n < N; ++n) {
      if (base_node_mem != nullptr && std::isfinite(base_node_mem[n]) && base_node_mem[n] > 0.0) {
        node_mem[static_cast<std::size_t>(n)] = base_node_mem[n];
      } else if (base_rank_mem != nullptr) {
        double s = 0.0;
        for (int ri = in_topo.node_rank_offsets[static_cast<std::size_t>(n)];
             ri < in_topo.node_rank_offsets[static_cast<std::size_t>(n) + 1u]; ++ri) {
          const int r = in_topo.node_ranks[static_cast<std::size_t>(ri)];
          s += rank_mem[static_cast<std::size_t>(r)];
        }
        node_mem[static_cast<std::size_t>(n)] = s;
      }
    }

    // Step 5: Initialize coalesced peer-pair latency tracking tables (reusable flat P x P
    //         arrays for P <= 512, or sparse per-rank hash maps for larger rank counts).
    use_flat_peers = (P <= kFlatPeerLimit);
    flat_stride = P;
    if (use_flat_peers) {
      const std::size_t pp = static_cast<std::size_t>(P) * static_cast<std::size_t>(P);
      FlatPeerScratch &scratch = flat_peer_scratch(scratch_slot);
      scratch.prepare(pp);
      flat_sib_counts = scratch.sib_counts.data();
      flat_mig_counts = scratch.mig_counts.data();
      flat_par_max_phase = scratch.par_max_phase.data();
      flat_par_hists = scratch.par_hists.data();
      flat_touched_sib = &scratch.touched_sib;
      flat_touched_mig = &scratch.touched_mig;
      flat_touched_par = &scratch.touched_par;
      sib_peer_counts.clear();
      par_peer_hists.clear();
      mig_peer_counts.clear();
    } else {
      flat_sib_counts = nullptr;
      flat_mig_counts = nullptr;
      flat_par_max_phase = nullptr;
      flat_par_hists = nullptr;
      flat_touched_sib = nullptr;
      flat_touched_mig = nullptr;
      flat_touched_par = nullptr;
      sib_peer_counts.assign(static_cast<std::size_t>(P), {});
      par_peer_hists.assign(static_cast<std::size_t>(P), {});
      mig_peer_counts.assign(static_cast<std::size_t>(P), {});
    }
    total_steady_comm_sec = 0.0;

    // Step 6: Accumulate initial per-grid compute, memory, parent/subtree transfer, migration,
    //         and cross-rank 3D sibling communication costs under `init_proc`.
    for (int g = 0; g < n_grids; ++g) {
      const GridBalanceItem &it = items[g];
      const int p = proc[static_cast<std::size_t>(g)];
      const std::size_t pi = static_cast<std::size_t>(p);
      const int nid = in_topo.ranks[pi].node_id;

      ++rank_grid_count[pi];
      rank_comp_sec[pi] += std::max(0.0, it.work_sec);
      rank_mem[pi] += std::max(0.0, it.mem_bytes);
      node_mem[static_cast<std::size_t>(nid)] += std::max(0.0, it.mem_bytes);

      const double pb = grid_non_sib_par_bytes_sec(it, p);
      rank_par_byte_sec[pi] += pb;
      total_steady_comm_sec += pb;

      if (it.parent_proc >= 0 && it.parent_proc != p && it.parent_msg_phases > 0) {
        adjust_par_peer(p, it.parent_proc, it.parent_msg_phases, +1);
      }
      if (it.root_subtree_proc >= 0 && it.root_subtree_proc != p &&
          it.root_subtree_proc != it.parent_proc && it.root_cic_bytes > 0.0) {
        adjust_par_peer(p, it.root_subtree_proc, 1, +1);
      }

      rank_mig_sec[pi] += grid_mig_bytes_sec(it, p);
      if (it.old_proc >= 0 && it.old_proc != p && it.saved_old_bytes > 0.0) {
        adjust_mig_peer(p, it.old_proc, +1);
      }

      // Accumulate cross-rank sibling bandwidth costs and peer-coalesced latency counters.
      const int eb = edge_begin(g);
      const int ee = edge_end(g);
      for (int e = eb; e < ee; ++e) {
        const int v = sib_edges[e].neighbor_grid;
        if (v < 0 || v >= n_grids || v == g) {
          continue;
        }
        const int pv = proc[static_cast<std::size_t>(v)];
        if (pv != p) {
          const double sb = std::max(0.0, sib_edges[e].comm_bytes) * comm->gamma(tier(p, pv));
          rank_sib_byte_sec[pi] += sb;
          total_steady_comm_sec += sb;
          adjust_sib_peer(p, pv, +1);
        }
      }
    }
  }

  // Applies an in-place single-grid move `g: old_p -> new_p` in O(deg(g)) time.
  // Reversible cleanly by calling `move_grid(g, old_p)` if rejected!
  void move_grid(int g, int new_p) {
    const int old_p = proc[static_cast<std::size_t>(g)];
    if (old_p == new_p) {
      return;
    }
    const GridBalanceItem &it = items[g];
    const std::size_t opi = static_cast<std::size_t>(old_p);
    const std::size_t npi = static_cast<std::size_t>(new_p);
    const int old_n = topo->ranks[opi].node_id;
    const int new_n = topo->ranks[npi].node_id;

    // 1. Compute, grid count & memory.
    rank_grid_count[opi] = std::max(0, rank_grid_count[opi] - 1);
    ++rank_grid_count[npi];
    const double w = std::max(0.0, it.work_sec);
    const double m = std::max(0.0, it.mem_bytes);
    rank_comp_sec[opi] = std::max(0.0, rank_comp_sec[opi] - w);
    rank_comp_sec[npi] += w;
    rank_mem[opi] = std::max(0.0, rank_mem[opi] - m);
    rank_mem[npi] += m;
    if (old_n != new_n) {
      node_mem[static_cast<std::size_t>(old_n)] =
          std::max(0.0, node_mem[static_cast<std::size_t>(old_n)] - m);
      node_mem[static_cast<std::size_t>(new_n)] += m;
    }

    // 2. Parent / root-subtree communication.
    const double old_pb = grid_non_sib_par_bytes_sec(it, old_p);
    const double new_pb = grid_non_sib_par_bytes_sec(it, new_p);
    rank_par_byte_sec[opi] = std::max(0.0, rank_par_byte_sec[opi] - old_pb);
    rank_par_byte_sec[npi] += new_pb;
    total_steady_comm_sec = std::max(0.0, total_steady_comm_sec + (new_pb - old_pb));

    if (it.parent_proc >= 0 && it.parent_msg_phases > 0) {
      if (it.parent_proc != old_p) {
        adjust_par_peer(old_p, it.parent_proc, it.parent_msg_phases, -1);
      }
      if (it.parent_proc != new_p) {
        adjust_par_peer(new_p, it.parent_proc, it.parent_msg_phases, +1);
      }
    }
    if (it.root_subtree_proc >= 0 && it.root_subtree_proc != it.parent_proc &&
        it.root_cic_bytes > 0.0) {
      if (it.root_subtree_proc != old_p) {
        adjust_par_peer(old_p, it.root_subtree_proc, 1, -1);
      }
      if (it.root_subtree_proc != new_p) {
        adjust_par_peer(new_p, it.root_subtree_proc, 1, +1);
      }
    }

    // 3. Migration cost.
    const double old_mb = grid_mig_bytes_sec(it, old_p);
    const double new_mb = grid_mig_bytes_sec(it, new_p);
    rank_mig_sec[opi] = std::max(0.0, rank_mig_sec[opi] - old_mb);
    rank_mig_sec[npi] += new_mb;
    if (it.old_proc >= 0 && it.saved_old_bytes > 0.0) {
      if (it.old_proc != old_p) {
        adjust_mig_peer(old_p, it.old_proc, -1);
      }
      if (it.old_proc != new_p) {
        adjust_mig_peer(new_p, it.old_proc, +1);
      }
    }

    // 4. Symmetric 3D sibling edges (updates both endpoint g and neighbor v!).
    const int eb = edge_begin(g);
    const int ee = edge_end(g);
    for (int e = eb; e < ee; ++e) {
      const int v = sib_edges[e].neighbor_grid;
      if (v < 0 || v >= num_grids || v == g) {
        continue;
      }
      const int pv = proc[static_cast<std::size_t>(v)];
      const std::size_t pvi = static_cast<std::size_t>(pv);
      const double b = std::max(0.0, sib_edges[e].comm_bytes);

      if (pv != old_p) {
        const double sb_old = b * comm->gamma(tier(old_p, pv));
        rank_sib_byte_sec[opi] = std::max(0.0, rank_sib_byte_sec[opi] - sb_old);
        rank_sib_byte_sec[pvi] = std::max(0.0, rank_sib_byte_sec[pvi] - sb_old);
        total_steady_comm_sec = std::max(0.0, total_steady_comm_sec - 2.0 * sb_old);
        adjust_sib_peer(old_p, pv, -1);
        adjust_sib_peer(pv, old_p, -1);
      }
      if (pv != new_p) {
        const double sb_new = b * comm->gamma(tier(new_p, pv));
        rank_sib_byte_sec[npi] += sb_new;
        rank_sib_byte_sec[pvi] += sb_new;
        total_steady_comm_sec += 2.0 * sb_new;
        adjust_sib_peer(new_p, pv, +1);
        adjust_sib_peer(pv, new_p, +1);
      }
    }

    proc[static_cast<std::size_t>(g)] = new_p;
  }
};

// Compute cumulative per-rank and per-node memory caps (bytes) combining baseline
// allocations, level grid bytes, physical VRAM/RAM limits, and relative headroom config.
// Enforces physical min_vram/min_node_ram when mean cumulative footprint is below 95% of
// usable capacity; falls back to relative headroom when intentionally oversubscribed (e.g.
// EnzoDevicePool eviction), guaranteeing room for the lightest rank/node plus largest grid.
void compute_hybrid_memory_caps(const GridBalanceItem *items, int num_grids,
                                const enzo::topo::TopologyInfo &topo,
                                const double *base_rank_mem_bytes,
                                const double *base_node_mem_bytes, const LoadBalanceConfig &cfg,
                                double &rank_cap_out, double &node_cap_out) noexcept {
  const int P = topo.num_ranks;
  const int N = topo.num_nodes;
  double total_base_rank_mem = 0.0;
  if (base_rank_mem_bytes != nullptr) {
    for (int p = 0; p < P; ++p) {
      if (std::isfinite(base_rank_mem_bytes[p]) && base_rank_mem_bytes[p] > 0.0) {
        total_base_rank_mem += base_rank_mem_bytes[p];
      }
    }
  }
  double total_level_mem = 0.0;
  double max_single_item_mem = 0.0;
  for (int g = 0; g < num_grids; ++g) {
    const double m = std::max(0.0, items[g].mem_bytes);
    total_level_mem += m;
    if (m > max_single_item_mem) {
      max_single_item_mem = m;
    }
  }

  double min_vram = std::numeric_limits<double>::infinity();
  for (int p = 0; p < P; ++p) {
    const double vp = topo.per_rank_vram_usable_bytes[static_cast<std::size_t>(p)];
    if (vp > 0.0 && vp < min_vram) {
      min_vram = vp;
    }
  }
  double min_node_ram = std::numeric_limits<double>::infinity();
  for (int n = 0; n < N; ++n) {
    const double rn = topo.per_node_ram_usable_bytes[static_cast<std::size_t>(n)];
    if (rn > 0.0 && rn < min_node_ram) {
      min_node_ram = rn;
    }
  }

  // Small absolute floor (min(64 MiB, 25% of per-rank VRAM or 10% of per-rank node RAM)) so tiny
  // latency-bound fine-level patch sets (e.g. a few 16^3 patches = <1 MiB) are never artificially
  // shattered across nodes by `1.10 * (tiny_bytes / P)`, while GB-scale levels and tight VRAM caps
  // remain strictly bounded.
  constexpr double kDefaultSmallRankFloor = 64.0 * 1024.0 * 1024.0;
  double small_rank_floor = kDefaultSmallRankFloor;
  if (std::isfinite(min_vram) && min_vram > 0.0) {
    small_rank_floor = std::min(small_rank_floor, 0.25 * min_vram);
  } else if (std::isfinite(min_node_ram) && min_node_ram > 0.0) {
    const double ranks_per_node =
        static_cast<double>(std::max(1, (P + std::max(1, N) - 1) / std::max(1, N)));
    small_rank_floor = std::min(small_rank_floor, 0.10 * (min_node_ram / ranks_per_node));
  }

  const double mean_cum_rank = (total_base_rank_mem + total_level_mem) / static_cast<double>(P);
  // Pigeonhole-feasible relative headroom: discrete grid packing requires at least one rank to
  // hold up to `mean_cum_rank + max_single_item_mem`; physical min_vram still clamps below!
  const double rel_rank_cap =
      std::max({std::max(1.0, cfg.rank_memory_headroom) * std::max(1024.0, mean_cum_rank),
                mean_cum_rank + max_single_item_mem * 1.001, small_rank_floor});

  // Hybrid physical/relative VRAM cap: enforce hard VRAM ceiling when aggregate memory
  // fits in physical VRAM (< 0.95 * vram_usable); smoothly fall back to relative headroom when
  // intentionally oversubscribed (e.g., 2 GB workstation GTX 1050 with EnzoDevicePool eviction).
  // On discrete GPUs with ample physical VRAM headroom (e.g. 4x/8x H100/H200 where
  // mean_cum_rank << min_vram), allow up to 0.85 * min_vram so tight relative headroom does not
  // reject anchored 100% parent-colocated subtrees and trigger cross-rank shattering.
  if (std::isfinite(min_vram) && min_vram > 0.0 && mean_cum_rank < 0.95 * min_vram) {
    const double phys_safe_cap = (topo.gpu_active && !enzo::target::unified_memory_compiled())
                                     ? std::max(rel_rank_cap, 0.85 * min_vram)
                                     : rel_rank_cap;
    rank_cap_out = std::min(phys_safe_cap, min_vram);
  } else {
    rank_cap_out = rel_rank_cap;
  }

  double total_base_node_mem = 0.0;
  if (base_node_mem_bytes != nullptr) {
    for (int n = 0; n < N; ++n) {
      if (std::isfinite(base_node_mem_bytes[n]) && base_node_mem_bytes[n] > 0.0) {
        total_base_node_mem += base_node_mem_bytes[n];
      }
    }
  } else {
    total_base_node_mem = total_base_rank_mem;
  }
  const double ranks_per_node_est =
      static_cast<double>(std::max(1, (P + std::max(1, N) - 1) / std::max(1, N)));
  const double mean_cum_node = (total_base_node_mem + total_level_mem) / static_cast<double>(N);
  const double rel_node_cap = std::max(
      {std::max(1.0, cfg.node_memory_headroom) * std::max(1024.0, mean_cum_node),
       mean_cum_node + max_single_item_mem * 1.001, small_rank_floor * ranks_per_node_est});

  if (std::isfinite(min_node_ram) && min_node_ram > 0.0 && mean_cum_node < 0.95 * min_node_ram) {
    node_cap_out = std::min(rel_node_cap, min_node_ram);
  } else {
    node_cap_out = rel_node_cap;
  }

  // Ensure caps can always accommodate at least the lightest existing rank/node + max single grid.
  double min_base_r = (base_rank_mem_bytes != nullptr && P > 0) ? base_rank_mem_bytes[0] : 0.0;
  for (int p = 1; p < P && base_rank_mem_bytes != nullptr; ++p) {
    min_base_r = std::min(min_base_r, std::max(0.0, base_rank_mem_bytes[p]));
  }
  rank_cap_out = std::max(rank_cap_out, min_base_r + max_single_item_mem * 1.001);

  double min_base_n = (base_node_mem_bytes != nullptr && N > 0) ? base_node_mem_bytes[0] : 0.0;
  for (int n = 1; n < N && base_node_mem_bytes != nullptr; ++n) {
    min_base_n = std::min(min_base_n, std::max(0.0, base_node_mem_bytes[n]));
  }
  node_cap_out = std::max(node_cap_out, min_base_n + max_single_item_mem * 1.001);
}

// Select canonical anchor rank: old_proc, parent_proc, root_subtree_proc, or current_proc.
int choose_anchored_proc(const GridBalanceItem &it, int P) noexcept {
  if (it.old_proc >= 0 && it.old_proc < P) {
    return it.old_proc;
  }
  if (it.parent_proc >= 0 && it.parent_proc < P) {
    return it.parent_proc;
  }
  if (it.root_subtree_proc >= 0 && it.root_subtree_proc < P) {
    return it.root_subtree_proc;
  }
  return std::clamp(it.current_proc, 0, std::max(0, P - 1));
}

// ============================================================================
// Populate AssignmentTelemetry Snapshot From Final Partition State
//
// PURPOSE:
//   Summarize load balance, cumulative memory peaks, coalesced message counts, and parent
//   locality fractions from a finalized IncrementalPartitionState into `tel` for solver
//   diagnostics without modifying partition state.
//
// METRICS & ALGORITHM STEPS:
//   Step 1: Aggregate active rank load statistics (max, mean, imbalance ratio) and peak
//           cumulative rank and node memory bytes.
//   Step 2: Tally coalesced cross-rank sibling and parent message phases per hardware tier
//           from flat P x P or sparse peer-tracking tables.
//   Step 3: Count moves relative to choose_anchored_proc, parent tier co-location counts
//           (rank/NUMA/node/switch), and cross-rank parent + sibling comm bytes per tier.
//
// INVARIANTS:
//   Read-only over `st`. Sibling comm bytes sum each directed CSR edge stored in `st`
//   whenever its endpoints reside on distinct ranks.
// ============================================================================
void populate_telemetry(const IncrementalPartitionState &st, int active_M, bool kept_hysteresis,
                        int pass1_cnt, int pass2_cnt, AssignmentTelemetry &tel) {
  tel = AssignmentTelemetry{};
  tel.hysteresis_kept_anchored = kept_hysteresis;
  tel.active_target_ranks = active_M;
  tel.pass1_moves_and_swaps = pass1_cnt;
  tel.pass2_moves_and_swaps = pass2_cnt;
  tel.rank_mem_cap_bytes = st.rank_cap;
  tel.node_mem_cap_bytes = st.node_cap;
  tel.total_comm_sec = st.total_steady_comm_sec;

  // Step 1: Aggregate active rank load statistics and peak cumulative rank/node memory bytes.
  const int P = st.topo->num_ranks;
  double sum_load = 0.0;
  double max_load = 0.0;
  for (int p = 0; p < P; ++p) {
    const double lp = st.rank_load(p);
    sum_load += lp;
    if (lp > max_load) {
      max_load = lp;
    }
    if (st.rank_mem[static_cast<std::size_t>(p)] > tel.max_rank_cum_mem_bytes) {
      tel.max_rank_cum_mem_bytes = st.rank_mem[static_cast<std::size_t>(p)];
    }
  }
  for (int n = 0; n < st.topo->num_nodes; ++n) {
    if (st.node_mem[static_cast<std::size_t>(n)] > tel.max_node_cum_mem_bytes) {
      tel.max_node_cum_mem_bytes = st.node_mem[static_cast<std::size_t>(n)];
    }
  }
  tel.max_rank_load_sec = max_load;
  tel.mean_active_load_sec = (active_M > 0) ? (sum_load / static_cast<double>(active_M)) : sum_load;
  tel.critical_path_imbalance =
      (tel.mean_active_load_sec > 0.0) ? (max_load / tel.mean_active_load_sec) : 1.0;

  // Step 2: Tally coalesced cross-rank sibling and parent message phases per hardware tier.
  for (int p = 0; p < P; ++p) {
    if (st.use_flat_peers) {
      const std::size_t row = static_cast<std::size_t>(p * st.flat_stride);
      for (int q = 0; q < P; ++q) {
        if (st.flat_sib_counts[row + static_cast<std::size_t>(q)] > 0) {
          const int d = st.tier(p, q);
          tel.tier_coalesced_msgs[static_cast<std::size_t>(d)] += st.sib_msg_phases;
        }
        const int mph = st.flat_par_max_phase[row + static_cast<std::size_t>(q)];
        if (mph > 0) {
          const int d = st.tier(p, q);
          tel.tier_coalesced_msgs[static_cast<std::size_t>(d)] += mph;
        }
      }
    } else {
      for (const auto &kv : st.sib_peer_counts[static_cast<std::size_t>(p)]) {
        if (kv.second > 0) {
          const int d = st.tier(p, kv.first);
          tel.tier_coalesced_msgs[static_cast<std::size_t>(d)] += st.sib_msg_phases;
        }
      }
      for (const auto &kv : st.par_peer_hists[static_cast<std::size_t>(p)]) {
        const int mph = kv.second.max_phases();
        if (mph > 0) {
          const int d = st.tier(p, kv.first);
          tel.tier_coalesced_msgs[static_cast<std::size_t>(d)] += mph;
        }
      }
    }
  }

  // Step 3: Count anchor moves, parent tier locality fractions, and cross-rank byte totals.
  for (int g = 0; g < st.num_grids; ++g) {
    const GridBalanceItem &it = st.items[g];
    const int p = st.proc[static_cast<std::size_t>(g)];
    const int ref_p = choose_anchored_proc(it, P);
    if (p != ref_p) {
      ++tel.grids_moved_vs_old_or_parent;
    }
    if (it.parent_proc >= 0 && it.parent_proc < P) {
      ++tel.total_with_parent;
      const int d = st.tier(p, it.parent_proc);
      if (d == 0) {
        ++tel.same_rank_parents;
      }
      if (d <= 1) {
        ++tel.same_numa_parents;
      }
      if (d <= 2) {
        ++tel.same_node_parents;
      }
      if (d <= 3) {
        ++tel.same_switch_parents;
      }
      if (d > 0 && it.parent_comm_bytes > 0.0) {
        tel.tier_comm_bytes[static_cast<std::size_t>(d)] += it.parent_comm_bytes;
      }
    }
    // Accumulate cross-rank 3D sibling boundary bytes by hardware tier distance.
    const int eb = st.edge_begin(g);
    const int ee = st.edge_end(g);
    for (int e = eb; e < ee; ++e) {
      const int v = st.sib_edges[e].neighbor_grid;
      if (v >= 0 && v < st.num_grids && v != g) {
        const int pv = st.proc[static_cast<std::size_t>(v)];
        if (pv != p) {
          const int d = st.tier(p, pv);
          tel.tier_comm_bytes[static_cast<std::size_t>(d)] +=
              std::max(0.0, st.sib_edges[e].comm_bytes);
        }
      }
    }
  }
}

// Shared solver workspace threading non-owning caller inputs, derived memory/cost limits,
// Hilbert-ordered patch arrays, active rank/domain masks, and incremental CSR-backed partition
// state across all stages of ComputeTopologyAwareAssignment without per-stage copies.
struct TopologyAssignWorkspace {
  // Non-owning caller inputs (lifetime spans ComputeTopologyAwareAssignment).
  const GridBalanceItem *items = nullptr;
  int num_grids = 0;
  const SiblingCommEdge *sib_edges = nullptr;
  int num_sib_edges = 0;
  int sibling_exchange_phases_per_subcycle = 0;
  const enzo::topo::TopologyInfo *topo = nullptr;
  const enzo::topo::TierCommModel *comm_model = nullptr;
  const double *base_rank_mem_bytes = nullptr;
  const double *base_node_mem_bytes = nullptr;
  const double *rank_straggler_debt_sec = nullptr;
  int expected_subcycles_per_rebuild = 1;
  const LoadBalanceConfig *cfg = nullptr;
  int *out_proc = nullptr;
  AssignmentTelemetry *telemetry_out = nullptr;

  // Stage 0: hybrid memory caps, anchored baseline, and level summary statistics.
  int P = 1;
  double rank_cap = 0.0;
  double node_cap = 0.0;
  double inv_k_reb = 1.0;
  std::vector<int> anchored_proc;
  double total_work_sec = 0.0;
  double total_lvl_mem = 0.0;
  double mean_sib_bytes_per_grid = 0.0;
  double mean_par_bytes_per_grid = 0.0;
  double mean_comp_all = 0.0;
  int max_par_msg_phases = 0;
  IncrementalPartitionState anch_state;

  // Stage 1: active rank scoping around parent, subtree, and previous-owner anchors.
  bool has_any_anchor = false;
  int best_M = 1;
  std::vector<double> rank_room;
  std::vector<int> cand_ranks;
  std::vector<std::uint8_t> rank_active;

  // Stage 2: 63-bit Hilbert-ordered arrays, active NUMA/node summaries, and node spans.
  std::vector<int> h_order;
  std::vector<double> sorted_work;
  std::vector<double> sorted_mem;
  std::vector<int> numa_active_ranks;
  std::vector<double> numa_rem_mem;
  std::vector<double> numa_mean_debt;
  std::vector<int> node_active_ranks;
  std::vector<double> node_rem_mem;
  std::vector<double> node_mean_debt;
  std::vector<std::pair<int, int>> node_hilbert_spans;

  // Stage 3A: initial NUMA-tiered, anchor-aware LPT assignment.
  std::vector<int> init_assign;

  // Stage 3B: CSR-backed incremental state and scratch buffers for CRUX-lite polishing.
  IncrementalPartitionState state;
  std::vector<std::vector<std::pair<double, int>>> rank_sorted;
  std::vector<int> cands;
  // Set when a discrete-GPU launch-bound level prefers M_active=1 parent-rank concentration.
  bool gpu_launch_bound_conc = false;
  int anch_shed_moves = 0;
};

// Offloads excess grids from overloaded ranks onto lightest or affinity-best
// cap-feasible ranks in ws.anch_state, preserving locality across rebuilds.
// Uses symmetrized anch_state.edge_begin/edge_end/sib_edges throughout.
void RunStage0AnchoredShedding(TopologyAssignWorkspace &ws, double eff_tol_mult,
                               double anch_mean_load, double &cur_anch_crit, int &anch_occupied) {
  const GridBalanceItem *items = ws.items;
  const int num_grids = ws.num_grids;
  const int P = ws.P;
  const enzo::topo::TopologyInfo &topo = *ws.topo;
  auto &anch_state = ws.anch_state;

  std::vector<std::vector<int>> anch_rgrids(static_cast<std::size_t>(P));
  for (int g = 0; g < num_grids; ++g) {
    anch_rgrids[static_cast<std::size_t>(anch_state.proc[static_cast<std::size_t>(g)])].push_back(
        g);
  }
  for (int r = 0; r < P; ++r) {
    auto &vg = anch_rgrids[static_cast<std::size_t>(r)];
    if (vg.size() > 1) {
      std::sort(vg.begin(), vg.end(),
                [&](int a, int b) { return items[a].work_sec > items[b].work_sec; });
    }
  }
  std::vector<std::uint8_t> anch_exhausted(static_cast<std::size_t>(P), 0);
  std::vector<int> shed_cands;
  shed_cands.reserve(32);
  const int max_shed = std::min(num_grids / 4, 2 * P);
  // Identify the most overloaded rank above eff_tol_mult and top 3 lightest peers.
  for (int step = 0; step < max_shed; ++step) {
    int p_hi = -1;
    double hi_crit = eff_tol_mult * anch_mean_load;
    int light_ranks[3] = {-1, -1, -1};
    double light_vals[3] = {1.0e300, 1.0e300, 1.0e300};
    for (int r = 0; r < P; ++r) {
      const double rc = anch_state.rank_eff_crit(r);
      if (anch_exhausted[static_cast<std::size_t>(r)] == 0 &&
          anch_rgrids[static_cast<std::size_t>(r)].size() >= 2 && rc > hi_crit) {
        hi_crit = rc;
        p_hi = r;
      }
      if (rc < light_vals[2]) {
        int pos = 2;
        while (pos > 0 && rc < light_vals[pos - 1]) {
          light_vals[pos] = light_vals[pos - 1];
          light_ranks[pos] = light_ranks[pos - 1];
          --pos;
        }
        light_vals[pos] = rc;
        light_ranks[pos] = r;
      }
    }
    if (p_hi < 0) {
      break;
    }
    // Select up to 3 lightest peer ranks and top candidate grids on p_hi.
    const auto &rg = anch_rgrids[static_cast<std::size_t>(p_hi)];
    const int hi_node = topo.ranks[static_cast<std::size_t>(p_hi)].node_id;
    int best_g = -1;
    int best_dst = -1;
    double best_pair_crit = hi_crit * (1.0 - 1.0e-4);
    double best_comm_tie = 1.0e300;
    const int max_try_g = std::min<int>(10, static_cast<int>(rg.size()));
    for (int gi = 0; gi < max_try_g; ++gi) {
      const int g = rg[static_cast<std::size_t>(gi)];
      const GridBalanceItem &it = items[g];
      const double mg = std::max(0.0, it.mem_bytes);
      shed_cands.clear();
      for (int li = 0; li < 3; ++li) {
        if (light_ranks[li] >= 0 && light_ranks[li] != p_hi) {
          shed_cands.push_back(light_ranks[li]);
        }
      }
      if (it.parent_proc >= 0 && it.parent_proc < P && it.parent_proc != p_hi) {
        shed_cands.push_back(it.parent_proc);
      }
      const int eb = anch_state.edge_begin(g);
      const int ee = anch_state.edge_end(g);
      int sib_added = 0;
      for (int e = eb; e < ee && sib_added < 4; ++e) {
        const int v = anch_state.sib_edges[e].neighbor_grid;
        if (v >= 0 && v < num_grids) {
          const int vp = anch_state.proc[static_cast<std::size_t>(v)];
          if (vp != p_hi) {
            shed_cands.push_back(vp);
            ++sib_added;
          }
        }
      }
      // Deduplicate candidate destination ranks before evaluating memory caps and trial moves.
      std::sort(shed_cands.begin(), shed_cands.end());
      shed_cands.erase(std::unique(shed_cands.begin(), shed_cands.end()), shed_cands.end());

      for (int dst : shed_cands) {
        if (anch_state.rank_mem[static_cast<std::size_t>(dst)] + mg > ws.rank_cap) {
          continue;
        }
        const int dst_node = topo.ranks[static_cast<std::size_t>(dst)].node_id;
        if (dst_node != hi_node &&
            anch_state.node_mem[static_cast<std::size_t>(dst_node)] + mg > ws.node_cap) {
          continue;
        }
        anch_state.move_grid(g, dst);
        const double pair_crit =
            std::max(anch_state.rank_eff_crit(p_hi), anch_state.rank_eff_crit(dst));
        const double comm_t = anch_state.total_steady_comm_sec;
        if (pair_crit < best_pair_crit - 1.0e-12 ||
            (std::abs(pair_crit - best_pair_crit) <= 1.0e-12 && comm_t < best_comm_tie)) {
          best_pair_crit = pair_crit;
          best_comm_tie = comm_t;
          best_g = g;
          best_dst = dst;
        }
        anch_state.move_grid(g, p_hi);
      }
    }
    if (best_g < 0 || best_dst < 0) {
      anch_exhausted[static_cast<std::size_t>(p_hi)] = 1;
      continue;
    }
    // Commit best overload-relieving move and update rank grid lists.
    anch_state.move_grid(best_g, best_dst);
    auto &src_v = anch_rgrids[static_cast<std::size_t>(p_hi)];
    auto it_rm = std::find(src_v.begin(), src_v.end(), best_g);
    if (it_rm != src_v.end()) {
      src_v.erase(it_rm);
    }
    anch_rgrids[static_cast<std::size_t>(best_dst)].push_back(best_g);
    ++ws.anch_shed_moves;
  }
  cur_anch_crit = anch_state.max_critical_path();
  anch_occupied = 0;
  for (int p = 0; p < P; ++p) {
    if (anch_state.rank_grid_count[static_cast<std::size_t>(p)] > 0) {
      ++anch_occupied;
    }
  }
}

// Parameter bundle for one top-down Hilbert Painter's Partition + Jonker-Volgenant bipartite
// assignment pass over Hilbert-sorted slice `[h_beg, h_end)` and active domains `dom_ids`.
struct DomainTierSplitSpec {
  int h_beg;
  int h_end;
  const std::vector<int> &dom_ids;
  const std::vector<int> &all_dom_rank_counts;
  const std::vector<double> &all_dom_mem_caps;
  const std::vector<double> &all_dom_mean_debt;
  int domain_tier;  // 0 = Group, 1 = Switch, 2 = Node, 3 = NUMA
  std::vector<std::pair<int, int>> &spans_by_dom;
};

// ============================================================================
// Stage 1: Active Rank Scoping Around Parent / Subtree / Previous-Owner Anchors
//
// PURPOSE:
//   Select the active target subset M_active <= min(P, num_grids) closest in hardware tier
//   distance to existing parent, root-subtree, and previous-owner anchors so sparse or
//   latency-bound fine levels stay co-located instead of paying cross-switch latency that
//   exceeds the compute time saved.
//
// ALGORITHM STEPS:
//   Step 1: Accumulate per-rank anchor affinity weights (parent=1.0, root_subtree=0.5,
//           old_proc=0.25) and compute per-rank memory headroom above base_rank_mem_bytes.
//   Step 2: Order candidate ranks by weighted tier proximity to active anchors, breaking ties
//           by lower straggler debt and topology-canonical rank order (or canonical order when
//           no anchors exist).
//   Step 3: Sweep m = 1..min(P, num_grids), enforcing cumulative memory feasibility while
//           minimizing compute/rank + overlapped sibling/parent alpha-gamma communication cost;
//           unanchored levels expand to all min(P, num_grids) ranks.
//
// INVARIANTS:
//   Precondition: ws.P >= 2, ws.num_grids >= 1, and Stage 0 populated ws.anch_state and totals.
//   Postcondition: 1 <= ws.best_M <= min(P, num_grids), ws.cand_ranks is a permutation of [0, P),
//                  and ws.rank_active marks exactly the first ws.best_M entries of ws.cand_ranks.
//   Fully deterministic under identical inputs and topology ordering.
// ============================================================================
void ScopeActiveRanksAroundAnchors(TopologyAssignWorkspace &ws) {
  const GridBalanceItem *items = ws.items;
  const int num_grids = ws.num_grids;
  const int P = ws.P;
  const enzo::topo::TopologyInfo &topo = *ws.topo;
  const enzo::topo::TierCommModel &comm_model = *ws.comm_model;
  const double *base_rank_mem_bytes = ws.base_rank_mem_bytes;
  const double rank_cap = ws.rank_cap;
  const IncrementalPartitionState &anch_state = ws.anch_state;
  const double total_work_sec = ws.total_work_sec;
  const double total_lvl_mem = ws.total_lvl_mem;
  const double mean_sib_bytes_per_grid = ws.mean_sib_bytes_per_grid;
  const double mean_par_bytes_per_grid = ws.mean_par_bytes_per_grid;
  const int max_par_msg_phases = ws.max_par_msg_phases;
  const int sibling_exchange_phases_per_subcycle = ws.sibling_exchange_phases_per_subcycle;

  // Step 1: Collect weighted anchor affinities (parent > root subtree > old owner) and rank
  // memory headroom above already-committed lower/higher-level allocations.
  std::vector<double> anchor_affinity(static_cast<std::size_t>(P), 0.0);
  bool has_any_anchor = false;
  for (int g = 0; g < num_grids; ++g) {
    const double wg = std::max(1.0e-12, items[g].work_sec);
    if (items[g].parent_proc >= 0 && items[g].parent_proc < P) {
      anchor_affinity[static_cast<std::size_t>(items[g].parent_proc)] += wg;
      has_any_anchor = true;
    } else if (items[g].root_subtree_proc >= 0 && items[g].root_subtree_proc < P) {
      anchor_affinity[static_cast<std::size_t>(items[g].root_subtree_proc)] += 0.5 * wg;
      has_any_anchor = true;
    } else if (items[g].old_proc >= 0 && items[g].old_proc < P) {
      anchor_affinity[static_cast<std::size_t>(items[g].old_proc)] += 0.25 * wg;
      has_any_anchor = true;
    }
  }

  ws.rank_room.assign(static_cast<std::size_t>(P), 0.0);
  for (int p = 0; p < P; ++p) {
    const double b = (base_rank_mem_bytes != nullptr) ? std::max(0.0, base_rank_mem_bytes[p]) : 0.0;
    ws.rank_room[static_cast<std::size_t>(p)] = std::max(1024.0, rank_cap - b);
  }

  // Step 2: Order candidate ranks by weighted hardware-tier proximity to nonzero anchors,
  // breaking ties by lower straggler debt and canonical topology rank order.
  ws.cand_ranks.resize(static_cast<std::size_t>(P));
  std::iota(ws.cand_ranks.begin(), ws.cand_ranks.end(), 0);
  if (has_any_anchor) {
    std::vector<int> nonzero_anchors;
    for (int p = 0; p < P; ++p) {
      if (anchor_affinity[static_cast<std::size_t>(p)] > 0.0) {
        nonzero_anchors.push_back(p);
      }
    }
    std::vector<double> prox_cost(static_cast<std::size_t>(P), 0.0);
    for (int p = 0; p < P; ++p) {
      double cost = 0.0;
      for (int a : nonzero_anchors) {
        const int d = enzo::topo::RankPairTierDistance(topo, p, a);
        cost += anchor_affinity[static_cast<std::size_t>(a)] *
                enzo::topo::kCruxTierDistanceWeights[static_cast<std::size_t>(d)];
      }
      prox_cost[static_cast<std::size_t>(p)] = cost;
    }
    std::sort(ws.cand_ranks.begin(), ws.cand_ranks.end(), [&](int a, int b) {
      const double ca = prox_cost[static_cast<std::size_t>(a)];
      const double cb = prox_cost[static_cast<std::size_t>(b)];
      if (std::abs(ca - cb) > 1.0e-15 * std::max(1.0, std::max(ca, cb))) {
        return ca < cb;
      }
      const double da = anch_state.debt_sec[static_cast<std::size_t>(a)];
      const double db = anch_state.debt_sec[static_cast<std::size_t>(b)];
      if (std::abs(da - db) > 1.0e-15) {
        return da < db;
      }
      return topo.mpi_to_topo_index[static_cast<std::size_t>(a)] <
             topo.mpi_to_topo_index[static_cast<std::size_t>(b)];
    });
  } else {
    ws.cand_ranks = topo.topo_to_mpi_rank;
  }

  // Step 3: Sweep active subset size m = 1..max_M under cumulative rank memory feasibility,
  // balancing compute/rank against overlapped sibling and parent alpha-gamma latency/bandwidth.
  const int max_M = std::min(P, num_grids);
  int best_M = 1;
  double cum_room = ws.rank_room[static_cast<std::size_t>(ws.cand_ranks[0])];
  double cum_alpha = 0.0;
  double cum_gamma = 0.0;
  auto eval_scoped_cost = [&](int m, double eff_alpha, double eff_gamma) -> double {
    const double comp_per_rank = total_work_sec / static_cast<double>(m);
    if (m <= 1 || (eff_alpha <= 0.0 && eff_gamma <= 0.0)) {
      return comp_per_rank;
    }
    const double sib_msgs =
        (mean_sib_bytes_per_grid > 0.0)
            ? (static_cast<double>(std::max(1, sibling_exchange_phases_per_subcycle)) *
               std::min<double>(6.0, static_cast<double>(m - 1)))
            : 0.0;
    const double par_msgs =
        (has_any_anchor && max_par_msg_phases > 0) ? static_cast<double>(max_par_msg_phases) : 0.0;
    const double grids_per_rank =
        std::max(1.0, static_cast<double>(num_grids) / static_cast<double>(m));
    const double est_bytes =
        (mean_sib_bytes_per_grid + (has_any_anchor ? mean_par_bytes_per_grid : 0.0)) *
        grids_per_rank;
    const double est_comm =
        kCommOverlapFactor * ((sib_msgs + par_msgs) * eff_alpha + est_bytes * eff_gamma);
    return comp_per_rank + est_comm;
  };

  // Evaluate cumulative memory feasibility and minimum estimated cost across m = 1..max_M.
  double best_scope_cost = (cum_room >= total_lvl_mem) ? eval_scoped_cost(1, 0.0, 0.0)
                                                       : std::numeric_limits<double>::infinity();
  if (ws.gpu_launch_bound_conc && has_any_anchor && cum_room >= total_lvl_mem) {
    best_M = 1;
  } else {
    for (int m = 2; m <= max_M; ++m) {
      const int r_new = ws.cand_ranks[static_cast<std::size_t>(m - 1)];
      cum_room += ws.rank_room[static_cast<std::size_t>(r_new)];
      const int d_new = enzo::topo::RankPairTierDistance(topo, ws.cand_ranks[0], r_new);
      cum_alpha += comm_model.alpha(d_new);
      cum_gamma += comm_model.gamma(d_new);
      if (cum_room < total_lvl_mem && m < max_M) {
        best_M = m;
        continue;
      }
      // Average tier alpha/gamma across active ranks to avoid cliffs at minority switches.
      const double inv_m = 1.0 / static_cast<double>(m - 1);
      const double c = eval_scoped_cost(m, cum_alpha * inv_m, cum_gamma * inv_m);
      if (c < best_scope_cost * (1.0 - 1.0e-4) || !std::isfinite(best_scope_cost)) {
        best_scope_cost = c;
        best_M = m;
      }
    }
    if (!has_any_anchor) {
      best_M = max_M;
    }
  }

  ws.has_any_anchor = has_any_anchor;
  ws.best_M = best_M;
  ws.rank_active.assign(static_cast<std::size_t>(P), 0);
  for (int i = 0; i < best_M; ++i) {
    ws.rank_active[static_cast<std::size_t>(ws.cand_ranks[static_cast<std::size_t>(i)])] = 1;
  }
}

// ============================================================================
// Shared Helper: Single-Tier Painter's Partition + Jonker-Volgenant Matching
//
// PURPOSE:
//   Partition Hilbert-sorted slice `[spec.h_beg, spec.h_end)` into capacity-weighted contiguous
//   chunks and assign them to `spec.dom_ids` (Group, Switch, Node, or NUMA tier) via exact
//   Jonker-Volgenant min-cost bipartite matching. Shared by Stages 2 and 3A.
//
// COST MODEL & ALGORITHM STEPS:
//   Step 1: Short-circuit empty slices and single-domain targets.
//   Step 2: Run capacitated minimax 1D Painter's Partition weighted by active rank counts per
//           domain and collect non-empty chunk spans.
//   Step 3: Score each (chunk, domain) pair with memory-overflow penalties (1e12 + 1e3*excess),
//           overlapped parent/root-CIC/amortized-old-owner alpha-gamma penalties, rank-count
//           deficit penalties, supermodular straggler-debt anti-stacking, and a 1e-11 s Hilbert
//           canonical tie-breaker.
//   Step 4: Solve SolveMinCostAssignmentJV and record inclusive-exclusive spans in spans_by_dom.
//
// INVARIANTS:
//   Exact parity across Group/Switch/Node/NUMA tiers; zero per-cell overhead (cold level split).
//   Every index multiplication uses std::size_t to prevent 32-bit overflow on large tiers.
// ============================================================================
void RunDomainTierSplit(TopologyAssignWorkspace &ws, const DomainTierSplitSpec &spec) {
  const GridBalanceItem *items = ws.items;
  const int P = ws.P;
  const enzo::topo::TopologyInfo &topo = *ws.topo;
  const enzo::topo::TierCommModel &comm_model = *ws.comm_model;
  const double inv_k_reb = ws.inv_k_reb;
  const double mean_comp_all = ws.mean_comp_all;
  const std::vector<int> &h_order = ws.h_order;
  const std::vector<double> &sorted_work = ws.sorted_work;
  const std::vector<double> &sorted_mem = ws.sorted_mem;

  // Step 1: Handle empty Hilbert spans and trivial single-domain targets immediately.
  const int n_sub = spec.h_end - spec.h_beg;
  const int n_dom = static_cast<int>(spec.dom_ids.size());
  if (n_sub <= 0 || n_dom <= 0) {
    return;
  }
  if (n_dom == 1) {
    spec.spans_by_dom[static_cast<std::size_t>(spec.dom_ids[0])] = {spec.h_beg, spec.h_end};
    return;
  }

  // Step 2: Partition the Hilbert slice into contiguous work-balanced chunks scaled by each
  // domain's active rank count, skipping empty prefix buckets.
  std::vector<double> caps(static_cast<std::size_t>(n_dom), 1.0);
  bool hetero_caps = false;
  for (int k = 0; k < n_dom; ++k) {
    const int did = spec.dom_ids[static_cast<std::size_t>(k)];
    caps[static_cast<std::size_t>(k)] =
        static_cast<double>(std::max(1, spec.all_dom_rank_counts[static_cast<std::size_t>(did)]));
    if (k > 0 && caps[static_cast<std::size_t>(k)] != caps[0]) {
      hetero_caps = true;
    }
  }

  std::vector<int> end_idx(static_cast<std::size_t>(n_dom), -1);
  Partition1DPainters(sorted_work.data() + spec.h_beg, n_sub, caps.data(), n_dom, end_idx.data());

  struct ChunkSpan {
    int beg;
    int end;
    double orig_cap;
  };
  std::vector<ChunkSpan> chunks;
  chunks.reserve(static_cast<std::size_t>(n_dom));
  int prev = 0;
  for (int k = 0; k < n_dom; ++k) {
    const int e = end_idx[static_cast<std::size_t>(k)];
    if (e >= prev) {
      chunks.push_back({spec.h_beg + prev, spec.h_beg + e + 1, caps[static_cast<std::size_t>(k)]});
      prev = e + 1;
    }
  }
  const int n_chunks = static_cast<int>(chunks.size());
  if (n_chunks == 0) {
    return;
  }

  // Helper computing the cross-domain affinity and memory-headroom penalty (in calibrated
  // seconds) when Hilbert slice `[beg, end)` is assigned to domain `(spec.domain_tier, dom_id)`.
  auto eval_domain_cost = [&](int beg, int end, int dom_id, double dom_mem_cap) -> double {
    double chunk_m = 0.0;
    for (int idx = beg; idx < end; ++idx) {
      chunk_m += sorted_mem[static_cast<std::size_t>(idx)];
    }
    double penalty = 0.0;
    if (chunk_m > dom_mem_cap) {
      // Softly penalized huge infeasibility proportional to excess bytes so JV always picks a
      // cap-feasible domain whenever one exists, or minimal-overflow domain otherwise.
      penalty += 1.0e12 + 1.0e3 * (chunk_m - dom_mem_cap);
    }
    for (int idx = beg; idx < end; ++idx) {
      const GridBalanceItem &it = items[h_order[static_cast<std::size_t>(idx)]];
      auto tier_to_domain = [&](int ref_rank) -> int {
        if (ref_rank < 0 || ref_rank >= P) {
          return 0;
        }
        const enzo::topo::RankLocation &loc = topo.ranks[static_cast<std::size_t>(ref_rank)];
        if (spec.domain_tier == 0) {  // Group tier
          return (loc.group_id == dom_id) ? 0 : 5;
        }
        if (spec.domain_tier == 1) {  // Switch tier
          if (loc.switch_id == dom_id) {
            return 0;
          }
          return (loc.group_id == topo.switch_to_group[static_cast<std::size_t>(dom_id)]) ? 4 : 5;
        }
        if (spec.domain_tier == 3) {  // NUMA tier
          if (loc.numa_id == dom_id) {
            return 0;
          }
          const int nid = topo.numa_to_node[static_cast<std::size_t>(dom_id)];
          if (loc.node_id == nid) {
            return 2;
          }
          if (loc.switch_id == topo.node_to_switch[static_cast<std::size_t>(nid)]) {
            return 3;
          }
          return (loc.group_id == topo.node_to_group[static_cast<std::size_t>(nid)]) ? 4 : 5;
        }
        // Node tier (domain_tier == 2)
        if (loc.node_id == dom_id) {
          return 0;
        }
        if (loc.switch_id == topo.node_to_switch[static_cast<std::size_t>(dom_id)]) {
          return 3;
        }
        return (loc.group_id == topo.node_to_group[static_cast<std::size_t>(dom_id)]) ? 4 : 5;
      };

      if (it.parent_proc >= 0) {
        const int d = tier_to_domain(it.parent_proc);
        if (d > 0) {
          penalty += kCommOverlapFactor *
                     (static_cast<double>(std::max(1, it.parent_msg_phases)) * comm_model.alpha(d) +
                      it.parent_comm_bytes * comm_model.gamma(d));
        }
      }
      if (it.root_subtree_proc >= 0 && it.root_cic_bytes > 0.0) {
        const int d = tier_to_domain(it.root_subtree_proc);
        if (d > 0) {
          penalty += kCommOverlapFactor * it.root_cic_bytes * comm_model.gamma(d);
        }
      }
      if (it.old_proc >= 0 && it.saved_old_bytes > 0.0) {
        const int d = tier_to_domain(it.old_proc);
        if (d > 0) {
          penalty += inv_k_reb * (comm_model.alpha(d) + it.saved_old_bytes * comm_model.gamma(d));
        }
      }
    }
    return penalty;
  };

  // For small heterogeneous-capacity domain sets, evaluate exact domain-order
  // permutations with capacity-matched Painter's partitions so communication
  // affinity never assigns a heavy slice onto a smaller switch/group domain.
  if (hetero_caps && n_dom <= 4) {
    std::vector<int> perm(static_cast<std::size_t>(n_dom));
    std::iota(perm.begin(), perm.end(), 0);
    std::vector<double> perm_caps(static_cast<std::size_t>(n_dom), 1.0);
    std::vector<int> perm_ends(static_cast<std::size_t>(n_dom), -1);
    double best_cost = std::numeric_limits<double>::infinity();
    std::vector<int> best_perm = perm;
    std::vector<int> best_ends(static_cast<std::size_t>(n_dom), -1);

    do {
      for (int k = 0; k < n_dom; ++k) {
        perm_caps[static_cast<std::size_t>(k)] = caps[static_cast<std::size_t>(perm[k])];
      }
      Partition1DPainters(sorted_work.data() + spec.h_beg, n_sub, perm_caps.data(), n_dom,
                          perm_ends.data());
      double tot_c = 0.0;
      // Write winning permutation spans back into spec.spans_by_dom.
      int pprev = 0;
      for (int k = 0; k < n_dom; ++k) {
        const int e = perm_ends[static_cast<std::size_t>(k)];
        const int dj = perm[static_cast<std::size_t>(k)];
        const int did = spec.dom_ids[static_cast<std::size_t>(dj)];
        if (e >= pprev) {
          const int cbeg = spec.h_beg + pprev;
          const int cend = spec.h_beg + e + 1;
          tot_c += eval_domain_cost(cbeg, cend, did,
                                    spec.all_dom_mem_caps[static_cast<std::size_t>(did)]);
          const double dom_debt = spec.all_dom_mean_debt[static_cast<std::size_t>(did)];
          if (dom_debt != 0.0) {
            double cw = 0.0;
            for (int idx = cbeg; idx < cend; ++idx) {
              cw += sorted_work[static_cast<std::size_t>(idx)];
            }
            tot_c += (2.0 * (cw / perm_caps[static_cast<std::size_t>(k)]) * dom_debt) /
                     std::max(1.0e-12, mean_comp_all);
          }
          pprev = e + 1;
        }
        tot_c += 1.0e-11 * static_cast<double>(std::abs(k - dj));
      }
      if (tot_c < best_cost) {
        best_cost = tot_c;
        best_perm = perm;
        best_ends = perm_ends;
      }
    } while (std::next_permutation(perm.begin(), perm.end()));

    // Write winning permutation spans back into spec.spans_by_dom.
    int pprev = 0;
    for (int k = 0; k < n_dom; ++k) {
      const int e = best_ends[static_cast<std::size_t>(k)];
      if (e >= pprev) {
        const int did =
            spec.dom_ids[static_cast<std::size_t>(best_perm[static_cast<std::size_t>(k)])];
        spec.spans_by_dom[static_cast<std::size_t>(did)] = {spec.h_beg + pprev, spec.h_beg + e + 1};
        pprev = e + 1;
      }
    }
    return;
  }

  // Step 3: Populate row-major [n_chunks x n_dom] assignment cost matrix with capacity-mismatch
  // and straggler-debt cross-terms plus canonical Hilbert tie-breaking.
  std::vector<double> cost_mat(static_cast<std::size_t>(n_chunks) * static_cast<std::size_t>(n_dom),
                               0.0);
  for (int ci = 0; ci < n_chunks; ++ci) {
    const double chunk_w = [&]() {
      double sw = 0.0;
      for (int idx = chunks[static_cast<std::size_t>(ci)].beg;
           idx < chunks[static_cast<std::size_t>(ci)].end; ++idx) {
        sw += sorted_work[static_cast<std::size_t>(idx)];
      }
      return sw;
    }();
    for (int dj = 0; dj < n_dom; ++dj) {
      const int did = spec.dom_ids[static_cast<std::size_t>(dj)];
      const double d_cap = caps[static_cast<std::size_t>(dj)];
      double c = eval_domain_cost(chunks[static_cast<std::size_t>(ci)].beg,
                                  chunks[static_cast<std::size_t>(ci)].end, did,
                                  spec.all_dom_mem_caps[static_cast<std::size_t>(did)]);
      // Strongly penalize capacity-mismatched assignments so communication affinity
      // cannot overload a smaller switch or node domain.
      const double chunk_per_rank = chunk_w / d_cap;
      const double orig_cap = chunks[static_cast<std::size_t>(ci)].orig_cap;
      if (d_cap < orig_cap) {
        c += 1.0e6 * (chunk_per_rank - (chunk_w / orig_cap));
      }
      // Supermodular cross-term pairing heavier Painter's chunks with lower-straggler-debt
      // domains so uneven patch counts anti-stack across Nodes, Switches, and Groups.
      const double dom_debt = spec.all_dom_mean_debt[static_cast<std::size_t>(did)];
      if (dom_debt != 0.0) {
        c += (2.0 * chunk_per_rank * dom_debt) / std::max(1.0e-12, mean_comp_all);
      }
      // Gentle canonical Hilbert-order tie-breaker (1e-11 s) when no parent/old affinity exists.
      c += 1.0e-11 * static_cast<double>(std::abs(ci - dj));
      cost_mat[static_cast<std::size_t>(ci) * static_cast<std::size_t>(n_dom) +
               static_cast<std::size_t>(dj)] = c;
    }
  }

  // Step 4: Match chunks to domains optimally and re-partition if capacities changed.
  std::vector<int> match(static_cast<std::size_t>(n_chunks), 0);
  SolveMinCostAssignmentJV(cost_mat.data(), n_chunks, n_dom, match.data());
  bool cap_mismatched = false;
  for (int ci = 0; ci < n_chunks; ++ci) {
    if (caps[static_cast<std::size_t>(match[static_cast<std::size_t>(ci)])] !=
        chunks[static_cast<std::size_t>(ci)].orig_cap) {
      cap_mismatched = true;
      break;
    }
  }
  if (cap_mismatched) {
    std::vector<double> matched_caps(static_cast<std::size_t>(n_chunks), 1.0);
    for (int ci = 0; ci < n_chunks; ++ci) {
      matched_caps[static_cast<std::size_t>(ci)] =
          caps[static_cast<std::size_t>(match[static_cast<std::size_t>(ci)])];
    }
    std::vector<int> re_ends(static_cast<std::size_t>(n_chunks), -1);
    Partition1DPainters(sorted_work.data() + spec.h_beg, n_sub, matched_caps.data(), n_chunks,
                        re_ends.data());
    int rprev = 0;
    for (int ci = 0; ci < n_chunks; ++ci) {
      const int e = re_ends[static_cast<std::size_t>(ci)];
      if (e >= rprev) {
        const int dj = match[static_cast<std::size_t>(ci)];
        const int did = spec.dom_ids[static_cast<std::size_t>(dj)];
        spec.spans_by_dom[static_cast<std::size_t>(did)] = {spec.h_beg + rprev, spec.h_beg + e + 1};
        rprev = e + 1;
      }
    }
  } else {
    for (int ci = 0; ci < n_chunks; ++ci) {
      const int dj = match[static_cast<std::size_t>(ci)];
      const int did = spec.dom_ids[static_cast<std::size_t>(dj)];
      spec.spans_by_dom[static_cast<std::size_t>(did)] = {chunks[static_cast<std::size_t>(ci)].beg,
                                                          chunks[static_cast<std::size_t>(ci)].end};
    }
  }
}

// ============================================================================
// Stage 2: Inter-Node 63-Bit Hilbert Painter's SFC + Hierarchical JV Matching
//
// PURPOSE:
//   Order all grids along their 63-bit Hilbert space-filling curve and recursively assign
//   contiguous curve slices top-down across Groups -> Switches -> Nodes via RunDomainTierSplit,
//   respecting hybrid per-node memory caps and straggler debt (< 0.5 ms at 4k-8k nodes).
//
// ALGORITHM STEPS:
//   Step 1: Sort grids by (hkey, grid_index) and gather contiguous work/memory arrays.
//   Step 2: Aggregate active rank counts, remaining memory headroom, and mean straggler debt
//           bottom-up across NUMA domains, Nodes, Switches, and Groups.
//   Step 3: Recursively call RunDomainTierSplit across Groups -> Switches -> Nodes to populate
//           ws.node_hilbert_spans for every node.
//
// INVARIANTS:
//   NUMA domain summaries remain stored in ws for Stage 3A unanchored NUMA partitioning.
//   Every active grid appears in exactly one node's Hilbert interval `[nb, ne)`.
// ============================================================================
void AssignInterNodeHilbertPainterJV(TopologyAssignWorkspace &ws) {
  const GridBalanceItem *items = ws.items;
  const int num_grids = ws.num_grids;
  const int P = ws.P;
  const enzo::topo::TopologyInfo &topo = *ws.topo;
  const double *base_node_mem_bytes = ws.base_node_mem_bytes;
  const double node_cap = ws.node_cap;
  const IncrementalPartitionState &anch_state = ws.anch_state;
  const std::vector<std::uint8_t> &rank_active = ws.rank_active;
  const std::vector<double> &rank_room = ws.rank_room;

  // Step 1: Sort grids by 63-bit Hilbert key (deterministic grid-index tie-break) and extract
  // contiguous work/memory arrays matching that curve order.
  ws.h_order.resize(static_cast<std::size_t>(num_grids));
  std::iota(ws.h_order.begin(), ws.h_order.end(), 0);
  std::sort(ws.h_order.begin(), ws.h_order.end(), [&](int a, int b) {
    if (items[a].hkey != items[b].hkey) {
      return items[a].hkey < items[b].hkey;
    }
    return a < b;
  });

  ws.sorted_work.assign(static_cast<std::size_t>(num_grids), 0.0);
  ws.sorted_mem.assign(static_cast<std::size_t>(num_grids), 0.0);
  for (int i = 0; i < num_grids; ++i) {
    const int g = ws.h_order[static_cast<std::size_t>(i)];
    ws.sorted_work[static_cast<std::size_t>(i)] = std::max(1.0e-15, items[g].work_sec);
    ws.sorted_mem[static_cast<std::size_t>(i)] = std::max(0.0, items[g].mem_bytes);
  }

  // Step 2: Aggregate active rank counts, remaining memory capacities, and mean straggler debt
  // per NUMA domain, Node, Switch, and Group.
  ws.numa_active_ranks.assign(static_cast<std::size_t>(topo.num_numas), 0);
  ws.numa_rem_mem.assign(static_cast<std::size_t>(topo.num_numas), 0.0);
  ws.numa_mean_debt.assign(static_cast<std::size_t>(topo.num_numas), 0.0);
  for (int nu = 0; nu < topo.num_numas; ++nu) {
    int act = 0;
    double r_room_sum = 0.0;
    double d_sum = 0.0;
    if (nu + 1 < static_cast<int>(topo.numa_rank_offsets.size())) {
      for (int ri = topo.numa_rank_offsets[static_cast<std::size_t>(nu)];
           ri < topo.numa_rank_offsets[static_cast<std::size_t>(nu) + 1u]; ++ri) {
        const int r = topo.numa_ranks[static_cast<std::size_t>(ri)];
        if (r >= 0 && r < P && rank_active[static_cast<std::size_t>(r)] != 0) {
          ++act;
          r_room_sum += rank_room[static_cast<std::size_t>(r)];
          d_sum += anch_state.debt_sec[static_cast<std::size_t>(r)];
        }
      }
    }
    ws.numa_active_ranks[static_cast<std::size_t>(nu)] = act;
    ws.numa_rem_mem[static_cast<std::size_t>(nu)] = (act > 0) ? std::max(1024.0, r_room_sum) : 0.0;
    ws.numa_mean_debt[static_cast<std::size_t>(nu)] =
        (act > 0) ? (d_sum / static_cast<double>(act)) : 0.0;
  }

  // Roll up NUMA/rank room and debt into per-node active totals (capped by node_cap).
  ws.node_active_ranks.assign(static_cast<std::size_t>(topo.num_nodes), 0);
  ws.node_rem_mem.assign(static_cast<std::size_t>(topo.num_nodes), 0.0);
  ws.node_mean_debt.assign(static_cast<std::size_t>(topo.num_nodes), 0.0);
  std::vector<double> node_debt_sum(static_cast<std::size_t>(topo.num_nodes), 0.0);
  for (int n = 0; n < topo.num_nodes; ++n) {
    int act = 0;
    double r_room_sum = 0.0;
    double d_sum = 0.0;
    for (int ri = topo.node_rank_offsets[static_cast<std::size_t>(n)];
         ri < topo.node_rank_offsets[static_cast<std::size_t>(n) + 1u]; ++ri) {
      const int r = topo.node_ranks[static_cast<std::size_t>(ri)];
      if (rank_active[static_cast<std::size_t>(r)] != 0) {
        ++act;
        r_room_sum += rank_room[static_cast<std::size_t>(r)];
        d_sum += anch_state.debt_sec[static_cast<std::size_t>(r)];
      }
    }
    ws.node_active_ranks[static_cast<std::size_t>(n)] = act;
    node_debt_sum[static_cast<std::size_t>(n)] = d_sum;
    ws.node_mean_debt[static_cast<std::size_t>(n)] =
        (act > 0) ? (d_sum / static_cast<double>(act)) : 0.0;
    const double base_n =
        (base_node_mem_bytes != nullptr) ? std::max(0.0, base_node_mem_bytes[n]) : 0.0;
    // Bound each node's headroom by the tighter of summed rank caps and shared node cgroup cap.
    ws.node_rem_mem[static_cast<std::size_t>(n)] =
        (act > 0) ? std::min(r_room_sum, std::max(1024.0, node_cap - base_n)) : 0.0;
  }

  std::vector<int> sw_active_ranks(static_cast<std::size_t>(topo.num_switches), 0);
  std::vector<double> sw_rem_mem(static_cast<std::size_t>(topo.num_switches), 0.0);
  std::vector<double> sw_debt_sum(static_cast<std::size_t>(topo.num_switches), 0.0);
  std::vector<double> sw_mean_debt(static_cast<std::size_t>(topo.num_switches), 0.0);
  for (int s = 0; s < topo.num_switches; ++s) {
    for (int ni = topo.switch_node_offsets[static_cast<std::size_t>(s)];
         ni < topo.switch_node_offsets[static_cast<std::size_t>(s) + 1u]; ++ni) {
      const int n = topo.switch_nodes[static_cast<std::size_t>(ni)];
      sw_active_ranks[static_cast<std::size_t>(s)] +=
          ws.node_active_ranks[static_cast<std::size_t>(n)];
      sw_rem_mem[static_cast<std::size_t>(s)] += ws.node_rem_mem[static_cast<std::size_t>(n)];
      sw_debt_sum[static_cast<std::size_t>(s)] += node_debt_sum[static_cast<std::size_t>(n)];
    }
    if (sw_active_ranks[static_cast<std::size_t>(s)] > 0) {
      sw_mean_debt[static_cast<std::size_t>(s)] =
          sw_debt_sum[static_cast<std::size_t>(s)] /
          static_cast<double>(sw_active_ranks[static_cast<std::size_t>(s)]);
    }
  }

  // Roll up switch totals into group-level active counts, capacities, and mean debt.
  std::vector<int> grp_active_ranks(static_cast<std::size_t>(topo.num_groups), 0);
  std::vector<double> grp_rem_mem(static_cast<std::size_t>(topo.num_groups), 0.0);
  std::vector<double> grp_mean_debt(static_cast<std::size_t>(topo.num_groups), 0.0);
  std::vector<int> active_groups;
  for (int g = 0; g < topo.num_groups; ++g) {
    double g_dsum = 0.0;
    for (int si = topo.group_switch_offsets[static_cast<std::size_t>(g)];
         si < topo.group_switch_offsets[static_cast<std::size_t>(g) + 1u]; ++si) {
      const int s = topo.group_switches[static_cast<std::size_t>(si)];
      grp_active_ranks[static_cast<std::size_t>(g)] += sw_active_ranks[static_cast<std::size_t>(s)];
      grp_rem_mem[static_cast<std::size_t>(g)] += sw_rem_mem[static_cast<std::size_t>(s)];
      g_dsum += sw_debt_sum[static_cast<std::size_t>(s)];
    }
    if (grp_active_ranks[static_cast<std::size_t>(g)] > 0) {
      grp_mean_debt[static_cast<std::size_t>(g)] =
          g_dsum / static_cast<double>(grp_active_ranks[static_cast<std::size_t>(g)]);
      active_groups.push_back(g);
    }
  }

  // Step 3: Top-down hierarchical Painter's Partition + Jonker-Volgenant matching across
  // Groups (tier 0) -> Switches (tier 1) -> Nodes (tier 2).
  ws.node_hilbert_spans.assign(static_cast<std::size_t>(topo.num_nodes), {0, 0});
  std::vector<std::pair<int, int>> grp_spans(static_cast<std::size_t>(topo.num_groups), {0, 0});
  std::vector<std::pair<int, int>> sw_spans(static_cast<std::size_t>(topo.num_switches), {0, 0});
  RunDomainTierSplit(ws, {0, num_grids, active_groups, grp_active_ranks, grp_rem_mem, grp_mean_debt,
                          /*domain_tier=*/0, grp_spans});

  for (int gid : active_groups) {
    const auto [gb, ge] = grp_spans[static_cast<std::size_t>(gid)];
    if (ge <= gb) {
      continue;
    }
    std::vector<int> act_sw;
    for (int si = topo.group_switch_offsets[static_cast<std::size_t>(gid)];
         si < topo.group_switch_offsets[static_cast<std::size_t>(gid) + 1u]; ++si) {
      const int sid = topo.group_switches[static_cast<std::size_t>(si)];
      if (sw_active_ranks[static_cast<std::size_t>(sid)] > 0) {
        act_sw.push_back(sid);
      }
    }
    RunDomainTierSplit(ws, {gb, ge, act_sw, sw_active_ranks, sw_rem_mem, sw_mean_debt,
                            /*domain_tier=*/1, sw_spans});

    for (int sid : act_sw) {
      const auto [sb, se] = sw_spans[static_cast<std::size_t>(sid)];
      if (se <= sb) {
        continue;
      }
      std::vector<int> act_nodes;
      for (int ni = topo.switch_node_offsets[static_cast<std::size_t>(sid)];
           ni < topo.switch_node_offsets[static_cast<std::size_t>(sid) + 1u]; ++ni) {
        const int nid = topo.switch_nodes[static_cast<std::size_t>(ni)];
        if (ws.node_active_ranks[static_cast<std::size_t>(nid)] > 0) {
          act_nodes.push_back(nid);
        }
      }
      RunDomainTierSplit(ws, {sb, se, act_nodes, ws.node_active_ranks, ws.node_rem_mem,
                              ws.node_mean_debt, /*domain_tier=*/2, ws.node_hilbert_spans});
    }
  }
}

// ============================================================================
// Stage 3A: Intra-Node (NUMA-Tiered) Anchor-Aware LPT Knapsack
//
// PURPOSE:
//   Map each node's Hilbert slice onto active ranks within that node, preserving NUMA/GPU-domain
//   3D locality on unanchored levels and preferring parent/old/root-subtree co-location on
//   anchored AMR levels while honoring rank_cap and target load limits.
//
// ALGORITHM STEPS:
//   Step 1: Seed per-rank load with straggler debt and per-rank memory with base_rank_mem_bytes.
//   Step 2: For each node with a non-empty Hilbert span, gather active node ranks and optionally
//           sub-partition unanchored multi-NUMA slices via RunDomainTierSplit (tier 3).
//   Step 3: Process each bucket's grids in descending (work_sec, -hkey, -id) LPT order: try
//           parent -> old -> root_subtree anchors if load- and memory-feasible, else lightest
//           cap-feasible rank with a 0.08 NUMA affinity bonus, falling back to node-wide and
//           active-global cap-feasible ranks if the local domain saturates rank_cap.
//
// INVARIANTS:
//   Produces a complete assignment ws.init_assign[0..num_grids-1] in [0, P).
//   Tie-breaking is fully deterministic across MPI ranks and OpenMP configurations.
// ============================================================================
void AssignIntraNodeNumaAnchoredLPT(TopologyAssignWorkspace &ws) {
  const GridBalanceItem *items = ws.items;
  const int num_grids = ws.num_grids;
  const int P = ws.P;
  const enzo::topo::TopologyInfo &topo = *ws.topo;
  const LoadBalanceConfig &cfg = *ws.cfg;
  const double *base_rank_mem_bytes = ws.base_rank_mem_bytes;
  const double rank_cap = ws.rank_cap;
  const double total_work_sec = ws.total_work_sec;
  const double mean_comp_all = ws.mean_comp_all;
  const IncrementalPartitionState &anch_state = ws.anch_state;
  const bool has_any_anchor = ws.has_any_anchor;
  const int best_M = ws.best_M;
  const std::vector<int> &cand_ranks = ws.cand_ranks;
  const std::vector<std::uint8_t> &rank_active = ws.rank_active;
  const std::vector<int> &h_order = ws.h_order;
  const std::vector<int> &numa_active_ranks = ws.numa_active_ranks;
  const std::vector<double> &numa_rem_mem = ws.numa_rem_mem;
  const std::vector<double> &numa_mean_debt = ws.numa_mean_debt;
  const std::vector<std::pair<int, int>> &node_hilbert_spans = ws.node_hilbert_spans;

  // Step 1: Seed per-rank load accumulators with straggler debt and memory with base allocations.
  std::vector<std::pair<int, int>> numa_hilbert_spans(static_cast<std::size_t>(topo.num_numas),
                                                      {0, 0});
  ws.init_assign.assign(static_cast<std::size_t>(num_grids), 0);
  std::vector<double> lpt_load(static_cast<std::size_t>(P), 0.0);
  std::vector<double> lpt_mem(static_cast<std::size_t>(P), 0.0);
  for (int p = 0; p < P; ++p) {
    lpt_load[static_cast<std::size_t>(p)] = anch_state.debt_sec[static_cast<std::size_t>(p)];
    if (base_rank_mem_bytes != nullptr && std::isfinite(base_rank_mem_bytes[p]) &&
        base_rank_mem_bytes[p] > 0.0) {
      lpt_mem[static_cast<std::size_t>(p)] = base_rank_mem_bytes[p];
    }
  }

  const double target_node_rank_load = (best_M > 0)
                                           ? ((total_work_sec / static_cast<double>(best_M)) *
                                              (1.0 + std::max(0.02, cfg.imbalance_tolerance)))
                                           : total_work_sec;

  // Step 2: Walk each active node and build NUMA sub-buckets (for unanchored multi-NUMA levels)
  // or a single node-wide bucket (preserving parent/old co-location on anchored AMR levels).
  for (int nid = 0; nid < topo.num_nodes; ++nid) {
    const auto [nb, ne] = node_hilbert_spans[static_cast<std::size_t>(nid)];
    if (ne <= nb) {
      continue;
    }
    std::vector<int> loc_node_ranks;
    for (int ri = topo.node_rank_offsets[static_cast<std::size_t>(nid)];
         ri < topo.node_rank_offsets[static_cast<std::size_t>(nid) + 1u]; ++ri) {
      const int r = topo.node_ranks[static_cast<std::size_t>(ri)];
      if (rank_active[static_cast<std::size_t>(r)] != 0) {
        loc_node_ranks.push_back(r);
      }
    }
    if (loc_node_ranks.empty()) {
      loc_node_ranks.push_back(topo.node_ranks[static_cast<std::size_t>(
          topo.node_rank_offsets[static_cast<std::size_t>(nid)])]);
    }

    std::vector<int> act_numas;
    if (nid + 1 < static_cast<int>(topo.node_numa_offsets.size())) {
      for (int nui = topo.node_numa_offsets[static_cast<std::size_t>(nid)];
           nui < topo.node_numa_offsets[static_cast<std::size_t>(nid) + 1u]; ++nui) {
        const int nu = topo.node_numas[static_cast<std::size_t>(nui)];
        if (nu >= 0 && nu < topo.num_numas && numa_active_ranks[static_cast<std::size_t>(nu)] > 0) {
          act_numas.push_back(nu);
        }
      }
    }

    // Partition unanchored levels across a node's active NUMA domains via Hilbert Painter's + JV
    // so multi-NUMA nodes (e.g., 6-NUMA Granite Rapids) preserve 3D spatial locality per NUMA
    // without overriding parent/old rank co-location on anchored AMR levels.
    struct SubDomainBucket {
      int beg = 0;
      int end = 0;
      int target_numa = -1;
      std::vector<int> ranks;
    };
    std::vector<SubDomainBucket> buckets;
    if (!has_any_anchor && act_numas.size() > 1u &&
        (ne - nb) >= static_cast<int>(act_numas.size())) {
      RunDomainTierSplit(ws, {nb, ne, act_numas, numa_active_ranks, numa_rem_mem, numa_mean_debt,
                              /*domain_tier=*/3, numa_hilbert_spans});
      buckets.reserve(act_numas.size());
      for (int nu : act_numas) {
        const auto [ub, ue] = numa_hilbert_spans[static_cast<std::size_t>(nu)];
        if (ue <= ub) {
          continue;
        }
        SubDomainBucket b{};
        b.beg = ub;
        b.end = ue;
        b.target_numa = nu;
        for (int ri = topo.numa_rank_offsets[static_cast<std::size_t>(nu)];
             ri < topo.numa_rank_offsets[static_cast<std::size_t>(nu) + 1u]; ++ri) {
          const int r = topo.numa_ranks[static_cast<std::size_t>(ri)];
          if (rank_active[static_cast<std::size_t>(r)] != 0) {
            b.ranks.push_back(r);
          }
        }
        if (b.ranks.empty()) {
          b.ranks = loc_node_ranks;
        }
        buckets.push_back(std::move(b));
      }
    } else {
      buckets.push_back({nb, ne, -1, loc_node_ranks});
    }

    // Step 3: Assign each bucket's grids in descending work_sec LPT order (Hilbert tie-break).
    for (const SubDomainBucket &bkt : buckets) {
      const std::vector<int> &loc_ranks = bkt.ranks;
      std::vector<int> dom_grids;
      dom_grids.reserve(static_cast<std::size_t>(bkt.end - bkt.beg));
      for (int idx = bkt.beg; idx < bkt.end; ++idx) {
        dom_grids.push_back(h_order[static_cast<std::size_t>(idx)]);
      }
      std::sort(dom_grids.begin(), dom_grids.end(), [&](int a, int b) {
        if (items[a].work_sec != items[b].work_sec) {
          return items[a].work_sec > items[b].work_sec;
        }
        if (items[a].hkey != items[b].hkey) {
          return items[a].hkey < items[b].hkey;
        }
        return a < b;
      });

      for (int g : dom_grids) {
        const GridBalanceItem &it = items[g];
        const double wg = std::max(0.0, it.work_sec);
        const double mg = std::max(0.0, it.mem_bytes);

        auto on_this_dom_and_fits = [&](int cand_p) -> bool {
          if (cand_p < 0 || cand_p >= P || rank_active[static_cast<std::size_t>(cand_p)] == 0) {
            return false;
          }
          if (topo.ranks[static_cast<std::size_t>(cand_p)].node_id != nid) {
            return false;
          }
          if (bkt.target_numa >= 0 &&
              topo.ranks[static_cast<std::size_t>(cand_p)].numa_id != bkt.target_numa) {
            return false;
          }
          if (lpt_mem[static_cast<std::size_t>(cand_p)] + mg > rank_cap) {
            return false;
          }
          return (lpt_load[static_cast<std::size_t>(cand_p)] + wg <= target_node_rank_load);
        };

        int chosen = -1;
        // Priority: parent_proc (d=0) -> old_proc -> root_subtree_proc -> lightest cap-feasible
        // rank in this NUMA domain -> lightest cap-feasible rank on this node.
        // Priority: old_proc (when saved bytes exist) -> parent_proc -> root_subtree_proc.
        if (it.saved_old_bytes > 0.0 && on_this_dom_and_fits(it.old_proc)) {
          chosen = it.old_proc;
        } else if (on_this_dom_and_fits(it.parent_proc)) {
          chosen = it.parent_proc;
        } else if (on_this_dom_and_fits(it.old_proc)) {
          chosen = it.old_proc;
        } else if (on_this_dom_and_fits(it.root_subtree_proc)) {
          chosen = it.root_subtree_proc;
        }

        if (chosen < 0) {
          int pref_numa = bkt.target_numa;
          if (pref_numa < 0) {
            if (it.parent_proc >= 0 && it.parent_proc < P &&
                topo.ranks[static_cast<std::size_t>(it.parent_proc)].node_id == nid) {
              pref_numa = topo.ranks[static_cast<std::size_t>(it.parent_proc)].numa_id;
            } else if (it.old_proc >= 0 && it.old_proc < P &&
                       topo.ranks[static_cast<std::size_t>(it.old_proc)].node_id == nid) {
              pref_numa = topo.ranks[static_cast<std::size_t>(it.old_proc)].numa_id;
            }
          }
          double best_score = std::numeric_limits<double>::infinity();
          for (int r : loc_ranks) {
            if (lpt_mem[static_cast<std::size_t>(r)] + mg > rank_cap) {
              continue;
            }
            double sc = lpt_load[static_cast<std::size_t>(r)];
            if (pref_numa >= 0 && topo.ranks[static_cast<std::size_t>(r)].numa_id == pref_numa) {
              sc -= 0.08 * std::max(wg, mean_comp_all);
            }
            if (sc < best_score) {
              best_score = sc;
              chosen = r;
            }
          }
        }

        // Memory-cap saturation fallbacks: NUMA -> local node -> least-memory rank on node ->
        // global active cap-feasible rank minimizing load.
        if (chosen < 0 && bkt.target_numa >= 0) {
          double best_score = std::numeric_limits<double>::infinity();
          for (int r : loc_node_ranks) {
            if (lpt_mem[static_cast<std::size_t>(r)] + mg > rank_cap) {
              continue;
            }
            if (lpt_load[static_cast<std::size_t>(r)] < best_score) {
              best_score = lpt_load[static_cast<std::size_t>(r)];
              chosen = r;
            }
          }
        }

        if (chosen < 0) {
          // No rank on this node fits rank_cap: pick the least-memory rank first
          // (ties broken by load) to minimize memory-cap overshoot on the node.
          std::pair<double, double> best_ml{std::numeric_limits<double>::infinity(),
                                            std::numeric_limits<double>::infinity()};
          for (int r : loc_node_ranks) {
            const std::pair<double, double> cur_ml{lpt_mem[static_cast<std::size_t>(r)],
                                                   lpt_load[static_cast<std::size_t>(r)]};
            if (cur_ml < best_ml) {
              best_ml = cur_ml;
              chosen = r;
            }
          }
          if (lpt_mem[static_cast<std::size_t>(chosen)] + mg > rank_cap) {
            // Global fallback over cap-feasible ranks: pick least-work rank first
            // (ties broken by memory) since memory capacity is already satisfied.
            std::pair<double, double> best_glob_ml{std::numeric_limits<double>::infinity(),
                                                   std::numeric_limits<double>::infinity()};
            for (int i = 0; i < best_M; ++i) {
              const int r = cand_ranks[static_cast<std::size_t>(i)];
              if (lpt_mem[static_cast<std::size_t>(r)] + mg <= rank_cap) {
                const std::pair<double, double> cur_ml{lpt_load[static_cast<std::size_t>(r)],
                                                       lpt_mem[static_cast<std::size_t>(r)]};
                if (cur_ml < best_glob_ml) {
                  best_glob_ml = cur_ml;
                  chosen = r;
                }
              }
            }
          }
        }

        ws.init_assign[static_cast<std::size_t>(g)] = chosen;
        lpt_load[static_cast<std::size_t>(chosen)] += wg;
        lpt_mem[static_cast<std::size_t>(chosen)] += mg;
      }
    }
  }
}

// ============================================================================
// Stage 3B: CRUX-Lite 1-Opt / 2-Opt Polish & Final Output / Telemetry
//
// PURPOSE:
//   Refine Stage 3A's initial assignment in O(N log(N/P) + E) time using involutive incremental
//   moves/swaps, enforce the final Stage-0 migration-amortized churn guard, write ws.out_proc,
//   and populate optional AssignmentTelemetry diagnostics.
//
// ALGORITHM STEPS:
//   Step 1: Initialize ws.state from ws.init_assign and build weight-sorted per-rank grid lists
//           for O(log(N/P)) 2-opt partner lookup.
//   Step 2: Pass 1 (critical-path straggler reduction): up to 3-4 sweeps moving/swapping grids
//           from the highest effective critical-path rank p_hi onto affinity neighbors or the
//           top-4 lightest active ranks.
//   Step 3: Pass 2 (load-preserving communication polish): sweep cross-rank boundary grids over
//           affinity-linked peers only, keeping critical path and raw rank load under ceiling.
//   Step 4: Apply the final Stage-0 migration-churn guard (>= 3% objective gain required when
//           > 25% of grids move against a cap-feasible baseline), copy final owners, and write
//           diagnostics.
//
// INVARIANTS:
//   Every speculative move/swap in ws.state is strictly reverted when not accepted.
//   Memory caps (rank_cap, node_cap) are enforced on every accepted move and swap.
// ============================================================================
void PolishAssignmentCruxLite(TopologyAssignWorkspace &ws) {
  const GridBalanceItem *items = ws.items;
  const int num_grids = ws.num_grids;
  const int P = ws.P;
  const enzo::topo::TopologyInfo &topo = *ws.topo;
  const LoadBalanceConfig &cfg = *ws.cfg;
  const double rank_cap = ws.rank_cap;
  const double node_cap = ws.node_cap;
  const int best_M = ws.best_M;
  const std::vector<int> &cand_ranks = ws.cand_ranks;
  const std::vector<std::uint8_t> &rank_active = ws.rank_active;
  const IncrementalPartitionState &anch_state = ws.anch_state;
  const std::vector<int> &anchored_proc = ws.anchored_proc;
  IncrementalPartitionState &state = ws.state;
  std::vector<std::vector<std::pair<double, int>>> &rank_sorted = ws.rank_sorted;
  std::vector<int> &cands = ws.cands;

  // Step 1: Initialize incremental CSR-backed partition state and per-rank weight-sorted lists
  // for O(log(N/P)) 2-opt swap partner lookup.
  state.init(items, num_grids, ws.sib_edges, ws.num_sib_edges,
             ws.sibling_exchange_phases_per_subcycle, topo, *ws.comm_model, ws.base_rank_mem_bytes,
             ws.base_node_mem_bytes, ws.rank_straggler_debt_sec, ws.expected_subcycles_per_rebuild,
             rank_cap, node_cap, ws.init_assign.data(), /*scratch_slot=*/1);

  rank_sorted.assign(static_cast<std::size_t>(P), {});
  for (int g = 0; g < num_grids; ++g) {
    const int p = state.proc[static_cast<std::size_t>(g)];
    rank_sorted[static_cast<std::size_t>(p)].emplace_back(items[g].work_sec, g);
  }
  for (int p = 0; p < P; ++p) {
    std::sort(rank_sorted[static_cast<std::size_t>(p)].begin(),
              rank_sorted[static_cast<std::size_t>(p)].end());
  }

  auto sorted_remove = [&](int p, int g) {
    auto &vec = rank_sorted[static_cast<std::size_t>(p)];
    const std::pair<double, int> key{items[g].work_sec, g};
    auto it = std::lower_bound(vec.begin(), vec.end(), key);
    if (it != vec.end() && *it == key) {
      vec.erase(it);
    }
  };
  auto sorted_insert = [&](int p, int g) {
    auto &vec = rank_sorted[static_cast<std::size_t>(p)];
    const std::pair<double, int> key{items[g].work_sec, g};
    auto it = std::lower_bound(vec.begin(), vec.end(), key);
    vec.insert(it, key);
  };

  // Gather active affinity-linked ranks (plus local-node peers when !affinity_only).
  auto build_candidate_ranks = [&](int g, std::vector<int> &out_cands, bool affinity_only = false) {
    out_cands.clear();
    const GridBalanceItem &it = items[g];
    const int cur_p = state.proc[static_cast<std::size_t>(g)];
    auto push_cand = [&](int q) {
      if (q >= 0 && q < P && q != cur_p && rank_active[static_cast<std::size_t>(q)] != 0) {
        out_cands.push_back(q);
      }
    };
    push_cand(it.parent_proc);
    push_cand(it.old_proc);
    push_cand(it.root_subtree_proc);
    const int eb = state.edge_begin(g);
    const int ee = state.edge_end(g);
    for (int e = eb; e < ee; ++e) {
      const int v = state.sib_edges[e].neighbor_grid;
      if (v >= 0 && v < num_grids) {
        push_cand(state.proc[static_cast<std::size_t>(v)]);
      }
    }
    if (!affinity_only) {
      const int cur_node = topo.ranks[static_cast<std::size_t>(cur_p)].node_id;
      for (int ri = topo.node_rank_offsets[static_cast<std::size_t>(cur_node)];
           ri < topo.node_rank_offsets[static_cast<std::size_t>(cur_node) + 1u]; ++ri) {
        push_cand(topo.node_ranks[static_cast<std::size_t>(ri)]);
      }
    }
    if (out_cands.size() > 1) {
      std::sort(out_cands.begin(), out_cands.end());
      out_cands.erase(std::unique(out_cands.begin(), out_cands.end()), out_cands.end());
    }
  };

  // Check rank and cross-node memory caps before applying a 1-opt move of g to dst_p.
  auto move_respects_caps = [&](int g, int dst_p) -> bool {
    const int src_p = state.proc[static_cast<std::size_t>(g)];
    const double mg = std::max(0.0, items[g].mem_bytes);
    if (state.rank_mem[static_cast<std::size_t>(dst_p)] + mg > rank_cap) {
      return false;
    }
    const int src_n = topo.ranks[static_cast<std::size_t>(src_p)].node_id;
    const int dst_n = topo.ranks[static_cast<std::size_t>(dst_p)].node_id;
    if (src_n != dst_n && state.node_mem[static_cast<std::size_t>(dst_n)] + mg > node_cap) {
      return false;
    }
    return true;
  };

  // Symmetric rank and cross-node memory-cap check for exchanging g1 and g2.
  auto swap_respects_caps = [&](int g1, int g2) -> bool {
    const int p1 = state.proc[static_cast<std::size_t>(g1)];
    const int p2 = state.proc[static_cast<std::size_t>(g2)];
    const double m1 = std::max(0.0, items[g1].mem_bytes);
    const double m2 = std::max(0.0, items[g2].mem_bytes);
    if (state.rank_mem[static_cast<std::size_t>(p1)] - m1 + m2 > rank_cap ||
        state.rank_mem[static_cast<std::size_t>(p2)] - m2 + m1 > rank_cap) {
      return false;
    }
    const int n1 = topo.ranks[static_cast<std::size_t>(p1)].node_id;
    const int n2 = topo.ranks[static_cast<std::size_t>(p2)].node_id;
    if (n1 != n2) {
      if (state.node_mem[static_cast<std::size_t>(n1)] - m1 + m2 > node_cap ||
          state.node_mem[static_cast<std::size_t>(n2)] - m2 + m1 > node_cap) {
        return false;
      }
    }
    return true;
  };

  int pass1_changes = 0;
  int pass2_changes = 0;
  cands.clear();
  cands.reserve(64);

  // Step 2: Pass 1 -- Critical-Path Straggler Reduction (up to 3-4 sweeps, bounded candidates).
  const int max_pass1_sweeps = (num_grids > 1000) ? 3 : 4;
  for (int sweep = 0; sweep < max_pass1_sweeps; ++sweep) {
    bool improved_sweep = false;
    int p_hi = 0;
    double cur_crit = state.max_critical_path(&p_hi);
    const double sweep_start_crit = cur_crit;
    double cur_obj = cur_crit + kNetworkTrafficWeight * state.total_steady_comm_sec;

    // Copy straggler's current grid list (from heaviest to lightest).
    std::vector<int> hi_grids;
    const auto &hi_vec = rank_sorted[static_cast<std::size_t>(p_hi)];
    hi_grids.reserve(hi_vec.size());
    for (auto it = hi_vec.rbegin(); it != hi_vec.rend(); ++it) {
      hi_grids.push_back(it->second);
    }

    // Track top-4 lightest active ranks and second-heaviest critical path for O(deg) checks.
    auto eval_crit_after_move = [&](int g1, int g2, int p_a, int p_b, int p2_rank,
                                    double p2_val) -> double {
      bool p2_touched = (p2_rank == p_a || p2_rank == p_b);
      double hi = p2_val;
      auto check_r = [&](int r) {
        if (r == p2_rank) {
          p2_touched = true;
        }
        if (state.rank_grid_count[static_cast<std::size_t>(r)] > 0) {
          hi = std::max(hi, state.rank_eff_crit(r));
        }
      };
      check_r(p_a);
      check_r(p_b);
      for (int e = state.edge_begin(g1); e < state.edge_end(g1); ++e) {
        const int v = state.sib_edges[e].neighbor_grid;
        if (v >= 0 && v < num_grids) {
          check_r(state.proc[static_cast<std::size_t>(v)]);
        }
      }
      if (g2 >= 0) {
        for (int e = state.edge_begin(g2); e < state.edge_end(g2); ++e) {
          const int v = state.sib_edges[e].neighbor_grid;
          if (v >= 0 && v < num_grids) {
            check_r(state.proc[static_cast<std::size_t>(v)]);
          }
        }
      }
      return p2_touched ? state.max_critical_path() : hi;
    };

    std::vector<int> lightest_ranks;
    lightest_ranks.reserve(4);
    for (int g1 : hi_grids) {
      if (state.proc[static_cast<std::size_t>(g1)] != p_hi) {
        continue;
      }
      build_candidate_ranks(g1, cands, /*affinity_only=*/(num_grids > 256));
      lightest_ranks.clear();
      int p2_rank = -1;
      double p2_val = -std::numeric_limits<double>::infinity();
      for (int i = 0; i < best_M; ++i) {
        const int r = cand_ranks[static_cast<std::size_t>(i)];
        if (r == p_hi) {
          continue;
        }
        const double er = state.rank_eff_crit(r);
        if (state.rank_grid_count[static_cast<std::size_t>(r)] > 0 && er > p2_val) {
          p2_val = er;
          p2_rank = r;
        }
        if (lightest_ranks.size() < 4u) {
          lightest_ranks.push_back(r);
        } else {
          int worst_idx = 0;
          double worst_e = state.rank_eff_crit(lightest_ranks[0]);
          for (int k = 1; k < 4; ++k) {
            const double ek = state.rank_eff_crit(lightest_ranks[static_cast<std::size_t>(k)]);
            if (ek > worst_e) {
              worst_e = ek;
              worst_idx = k;
            }
          }
          if (er < worst_e) {
            lightest_ranks[static_cast<std::size_t>(worst_idx)] = r;
          }
        }
      }
      for (int lr : lightest_ranks) {
        if (std::find(cands.begin(), cands.end(), lr) == cands.end()) {
          cands.push_back(lr);
        }
      }

      // Evaluate 1-opt moves and weight-windowed 2-opt swaps against each candidate rank.
      int best_dst = -1;
      int best_swap_g2 = -1;
      double best_obj = cur_obj * (1.0 - 1.0e-7);
      double best_crit = cur_crit;

      for (int q : cands) {
        if (state.rank_eff_crit(q) >= state.rank_eff_crit(p_hi)) {
          continue;
        }
        if (move_respects_caps(g1, q)) {
          state.move_grid(g1, q);
          const double new_crit = eval_crit_after_move(g1, -1, p_hi, q, p2_rank, p2_val);
          const double new_obj = new_crit + kNetworkTrafficWeight * state.total_steady_comm_sec;
          if (new_crit <= best_crit * (1.0 + 1.0e-12) && new_obj < best_obj) {
            best_obj = new_obj;
            best_crit = new_crit;
            best_dst = q;
            best_swap_g2 = -1;
          }
          state.move_grid(g1, p_hi);
        }

        // 2-opt weight-windowed swap via std::lower_bound in O(log(N/P)).
        const auto &q_vec = rank_sorted[static_cast<std::size_t>(q)];
        if (!q_vec.empty()) {
          const double gap = state.rank_eff_crit(p_hi) - state.rank_eff_crit(q);
          const double target_w2 = std::max(0.0, items[g1].work_sec - 0.5 * gap);
          auto it_lb = std::lower_bound(q_vec.begin(), q_vec.end(), std::make_pair(target_w2, -1));
          const int center = static_cast<int>(it_lb - q_vec.begin());
          const int k_lo = std::max(0, center - 3);
          const int k_hi = std::min(static_cast<int>(q_vec.size()) - 1, center + 2);
          for (int k = k_lo; k <= k_hi; ++k) {
            const int g2 = q_vec[static_cast<std::size_t>(k)].second;
            if (items[g2].work_sec >= items[g1].work_sec || !swap_respects_caps(g1, g2)) {
              continue;
            }
            state.move_grid(g1, q);
            state.move_grid(g2, p_hi);
            const double new_crit = eval_crit_after_move(g1, g2, p_hi, q, p2_rank, p2_val);
            const double new_obj = new_crit + kNetworkTrafficWeight * state.total_steady_comm_sec;
            if (new_crit <= best_crit * (1.0 + 1.0e-12) && new_obj < best_obj) {
              best_obj = new_obj;
              best_crit = new_crit;
              best_dst = q;
              best_swap_g2 = g2;
            }
            state.move_grid(g2, q);
            state.move_grid(g1, p_hi);
          }
        }
      }

      // Commit the best improving 1-opt move or 2-opt swap and refresh sorted rank lists.
      if (best_dst >= 0) {
        sorted_remove(p_hi, g1);
        state.move_grid(g1, best_dst);
        sorted_insert(best_dst, g1);
        if (best_swap_g2 >= 0) {
          sorted_remove(best_dst, best_swap_g2);
          state.move_grid(best_swap_g2, p_hi);
          sorted_insert(p_hi, best_swap_g2);
        }
        ++pass1_changes;
        improved_sweep = true;
        cur_crit = state.max_critical_path(&p_hi);
        cur_obj = cur_crit + kNetworkTrafficWeight * state.total_steady_comm_sec;
      }
    }
    if (!improved_sweep || cur_crit > 0.995 * sweep_start_crit) {
      break;
    }
  }

  // Step 3: Pass 2 -- Load-Preserving Inter/Intra-Node Topology Communication Polish.
  {
    double mean_L = 0.0;
    for (int i = 0; i < best_M; ++i) {
      mean_L += state.rank_load(cand_ranks[static_cast<std::size_t>(i)]);
    }
    mean_L /= static_cast<double>(std::max(1, best_M));
    const double crit_ceiling = std::max(state.max_critical_path() * (1.0 + 1.0e-9),
                                         (1.0 + std::max(0.0, cfg.imbalance_tolerance)) * mean_L);
    const double raw_load_ceiling =
        std::max(state.max_raw_rank_load() * (1.0 + 1.0e-9),
                 (1.0 + std::max(0.0, cfg.imbalance_tolerance)) * mean_L);

    auto check_ceilings_after_move = [&](int g1, int g2, int p_a, int p_b, double c_ceil,
                                         double r_ceil) -> bool {
      auto ok_r = [&](int r) -> bool {
        if (state.rank_grid_count[static_cast<std::size_t>(r)] <= 0) {
          return true;
        }
        return (state.rank_eff_crit(r) <= c_ceil && state.rank_load(r) <= r_ceil);
      };
      if (!ok_r(p_a) || !ok_r(p_b)) {
        return false;
      }
      for (int e = state.edge_begin(g1); e < state.edge_end(g1); ++e) {
        const int v = state.sib_edges[e].neighbor_grid;
        if (v >= 0 && v < num_grids && !ok_r(state.proc[static_cast<std::size_t>(v)])) {
          return false;
        }
      }
      if (g2 >= 0) {
        for (int e = state.edge_begin(g2); e < state.edge_end(g2); ++e) {
          const int v = state.sib_edges[e].neighbor_grid;
          if (v >= 0 && v < num_grids && !ok_r(state.proc[static_cast<std::size_t>(v)])) {
            return false;
          }
        }
      }
      return true;
    };

    const int max_pass2_sweeps = 1;
    const bool allow_pass2_2opt = (topo.num_nodes > 1 && num_grids <= 128);
    for (int sweep = 0; sweep < max_pass2_sweeps; ++sweep) {
      bool improved_comm = false;
      for (int g1 = 0; g1 < num_grids; ++g1) {
        const int p1 = state.proc[static_cast<std::size_t>(g1)];
        const GridBalanceItem &it1 = items[g1];

        // Only inspect grids that actually have a cross-rank sibling, parent, or old-grid edge.
        bool is_boundary =
            (it1.parent_proc >= 0 && it1.parent_proc != p1) ||
            (it1.old_proc >= 0 && it1.old_proc != p1 && it1.saved_old_bytes > 0.0) ||
            (it1.root_subtree_proc >= 0 && it1.root_subtree_proc != p1 && it1.root_cic_bytes > 0.0);
        if (!is_boundary) {
          const int eb = state.edge_begin(g1);
          const int ee = state.edge_end(g1);
          for (int e = eb; e < ee; ++e) {
            const int v = state.sib_edges[e].neighbor_grid;
            if (v >= 0 && v < num_grids && state.proc[static_cast<std::size_t>(v)] != p1) {
              is_boundary = true;
              break;
            }
          }
        }
        if (!is_boundary) {
          continue;
        }

        // Only evaluate communication-linked ranks (unrelated ranks cannot reduce steady comm).
        build_candidate_ranks(g1, cands, /*affinity_only=*/true);
        double best_comm = state.total_steady_comm_sec * (1.0 - 1.0e-6);
        int best_dst = -1;
        int best_swap_g2 = -1;

        const double w1 = std::max(0.0, it1.work_sec);
        for (int q : cands) {
          if (state.rank_comp_sec[static_cast<std::size_t>(q)] + w1 <= raw_load_ceiling &&
              move_respects_caps(g1, q)) {
            state.move_grid(g1, q);
            if (state.total_steady_comm_sec < best_comm &&
                check_ceilings_after_move(g1, -1, p1, q, crit_ceiling, raw_load_ceiling)) {
              best_comm = state.total_steady_comm_sec;
              best_dst = q;
              best_swap_g2 = -1;
            }
            state.move_grid(g1, p1);
          }

          if (!allow_pass2_2opt) {
            continue;
          }
          // Equal-weight O(log(N/P)) 2-opt swap across inter-node / intra-node boundary seam.
          const auto &q_vec = rank_sorted[static_cast<std::size_t>(q)];
          if (!q_vec.empty()) {
            auto it_lb = std::lower_bound(q_vec.begin(), q_vec.end(), std::make_pair(w1, -1));
            const int center = static_cast<int>(it_lb - q_vec.begin());
            const int k_lo = std::max(0, center - 1);
            const int k_hi = std::min(static_cast<int>(q_vec.size()) - 1, center);
            for (int k = k_lo; k <= k_hi; ++k) {
              const int g2 = q_vec[static_cast<std::size_t>(k)].second;
              if (!swap_respects_caps(g1, g2)) {
                continue;
              }
              const double w2 = std::max(0.0, items[g2].work_sec);
              if (state.rank_comp_sec[static_cast<std::size_t>(q)] - w2 + w1 > raw_load_ceiling ||
                  state.rank_comp_sec[static_cast<std::size_t>(p1)] - w1 + w2 > raw_load_ceiling) {
                continue;
              }
              state.move_grid(g1, q);
              state.move_grid(g2, p1);
              if (state.total_steady_comm_sec < best_comm &&
                  check_ceilings_after_move(g1, g2, p1, q, crit_ceiling, raw_load_ceiling)) {
                best_comm = state.total_steady_comm_sec;
                best_dst = q;
                best_swap_g2 = g2;
              }
              state.move_grid(g2, q);
              state.move_grid(g1, p1);
            }
          }
        }

        // Commit the best communication-reducing boundary move or swap and refresh lists.
        if (best_dst >= 0) {
          sorted_remove(p1, g1);
          state.move_grid(g1, best_dst);
          sorted_insert(best_dst, g1);
          if (best_swap_g2 >= 0) {
            sorted_remove(best_dst, best_swap_g2);
            state.move_grid(best_swap_g2, p1);
            sorted_insert(p1, best_swap_g2);
          }
          ++pass2_changes;
          improved_comm = true;
        }
      }
      if (!improved_comm) {
        break;
      }
    }
  }

  // Step 4: Smooth Stage-0 migration-amortized churn guard scaling required gain
  // with extra grids moved beyond (optionally shed-refined) anch_state.
  if (anch_state.all_caps_satisfied()) {
    int sfc_moved_cnt = 0;
    int anch_moved_cnt = 0;
    for (int g = 0; g < num_grids; ++g) {
      if (state.proc[static_cast<std::size_t>(g)] != anchored_proc[static_cast<std::size_t>(g)]) {
        ++sfc_moved_cnt;
      }
      if (anch_state.proc[static_cast<std::size_t>(g)] !=
          anchored_proc[static_cast<std::size_t>(g)]) {
        ++anch_moved_cnt;
      }
    }
    const double extra_moved_frac =
        std::max(0, sfc_moved_cnt - anch_moved_cnt) / static_cast<double>(std::max(1, num_grids));
    const double req_gain_mult = (extra_moved_frac > 0.15) ? (1.0 - 0.08 * extra_moved_frac) : 1.0;
    if (state.objective() >= req_gain_mult * anch_state.objective()) {
      std::copy(anch_state.proc.begin(), anch_state.proc.end(), ws.out_proc);
      if (ws.telemetry_out != nullptr) {
        int anch_occ = 0;
        for (int p = 0; p < P; ++p) {
          if (anch_state.rank_grid_count[static_cast<std::size_t>(p)] > 0) {
            ++anch_occ;
          }
        }
        populate_telemetry(anch_state, std::max(1, anch_occ), /*kept_hysteresis=*/true,
                           ws.anch_shed_moves, 0, *ws.telemetry_out);
      }
      return;
    }
  }

  std::copy(state.proc.begin(), state.proc.end(), ws.out_proc);
  if (ws.telemetry_out != nullptr) {
    populate_telemetry(state, best_M, /*kept_hysteresis=*/false, pass1_changes, pass2_changes,
                       *ws.telemetry_out);
  }
}

}  // namespace

// ============================================================================
// 4. Full Two-Tier Hybrid Assignment Solver
//
// PURPOSE:
//   Level-agnostic two-tier topology- and tree-aware assignment driver (LoadBalancing = 5)
//   mapping `num_grids` weighted patch descriptors onto `topo.num_ranks` MPI ranks while
//   honoring per-rank and per-node cumulative memory limits and minimizing critical-path time
//   plus overlapped alpha-gamma communication cost.
//
// ALGORITHM STEPS:
//   Step 0: Handle degenerate/single-rank fast paths, compute hybrid memory caps, evaluate the
//           anchored baseline, and exit early if occupancy, memory, and imbalance pass hysteresis.
//   Step 1: ScopeActiveRanksAroundAnchors -- choose active rank subset around anchors.
//   Step 2: AssignInterNodeHilbertPainterJV -- 63-bit Hilbert Painter's + JV across Groups,
//           Switches, and Nodes.
//   Step 3A: AssignIntraNodeNumaAnchoredLPT -- NUMA-tiered, anchor-aware LPT knapsack per node.
//   Step 3B: PolishAssignmentCruxLite -- 1-opt/2-opt critical-path and communication polish,
//            final migration-churn gate, output write, and optional telemetry population.
//
// INVARIANTS:
//   Deterministic tie-breaking across all stages; zero side effects outside out_proc and
//   telemetry_out. Safe for any num_grids >= 0 and topo.num_ranks >= 1.
// ============================================================================
void ComputeTopologyAwareAssignment(
    const GridBalanceItem *items, int num_grids, const SiblingCommEdge *sib_edges,
    int num_sib_edges, int sibling_exchange_phases_per_subcycle,
    const enzo::topo::TopologyInfo &topo, const enzo::topo::TierCommModel &comm_model,
    const double *base_rank_mem_bytes, const double *base_node_mem_bytes,
    const double *rank_straggler_debt_sec, int expected_subcycles_per_rebuild,
    const LoadBalanceConfig &cfg, int *out_proc, AssignmentTelemetry *telemetry_out) {
  // Step 0: Guard null/empty inputs and single-rank fast path.
  if (out_proc == nullptr || num_grids <= 0 || items == nullptr) {
    return;
  }
  const int P = std::max(1, topo.num_ranks);
  if (P == 1) {
    for (int g = 0; g < num_grids; ++g) {
      out_proc[g] = 0;
    }
    if (telemetry_out != nullptr) {
      *telemetry_out = AssignmentTelemetry{};
      telemetry_out->active_target_ranks = 1;
    }
    return;
  }

  TopologyAssignWorkspace ws;
  ws.items = items;
  ws.num_grids = num_grids;
  ws.sib_edges = sib_edges;
  ws.num_sib_edges = num_sib_edges;
  ws.sibling_exchange_phases_per_subcycle = sibling_exchange_phases_per_subcycle;
  ws.topo = &topo;
  ws.comm_model = &comm_model;
  ws.base_rank_mem_bytes = base_rank_mem_bytes;
  ws.base_node_mem_bytes = base_node_mem_bytes;
  ws.rank_straggler_debt_sec = rank_straggler_debt_sec;
  ws.expected_subcycles_per_rebuild = expected_subcycles_per_rebuild;
  ws.cfg = &cfg;
  ws.out_proc = out_proc;
  ws.telemetry_out = telemetry_out;
  ws.P = P;
  ws.inv_k_reb = 1.0 / static_cast<double>(std::max(1, expected_subcycles_per_rebuild));

  compute_hybrid_memory_caps(items, num_grids, topo, base_rank_mem_bytes, base_node_mem_bytes, cfg,
                             ws.rank_cap, ws.node_cap);

  // Build anchored baseline and evaluate Stage-0 critical-path / migration-amortized gate.
  ws.anchored_proc.assign(static_cast<std::size_t>(num_grids), 0);
  double max_single_work = 0.0;
  for (int g = 0; g < num_grids; ++g) {
    ws.anchored_proc[static_cast<std::size_t>(g)] = choose_anchored_proc(items[g], P);
    const double wg = std::max(0.0, items[g].work_sec);
    ws.total_work_sec += wg;
    max_single_work = std::max(max_single_work, wg);
    ws.total_lvl_mem += std::max(0.0, items[g].mem_bytes);
    ws.mean_par_bytes_per_grid +=
        std::max(0.0, items[g].parent_comm_bytes) + std::max(0.0, items[g].root_cic_bytes);
    ws.max_par_msg_phases = std::max(ws.max_par_msg_phases, items[g].parent_msg_phases);
  }
  ws.mean_par_bytes_per_grid /= static_cast<double>(std::max(1, num_grids));
  ws.mean_comp_all = ws.total_work_sec / static_cast<double>(P);

  ws.anch_state.init(items, num_grids, sib_edges, num_sib_edges,
                     sibling_exchange_phases_per_subcycle, topo, comm_model, base_rank_mem_bytes,
                     base_node_mem_bytes, rank_straggler_debt_sec, expected_subcycles_per_rebuild,
                     ws.rank_cap, ws.node_cap, ws.anchored_proc.data());

  for (int g = 0; g < num_grids; ++g) {
    const int eb = ws.anch_state.edge_begin(g);
    const int ee = ws.anch_state.edge_end(g);
    for (int e = eb; e < ee; ++e) {
      ws.mean_sib_bytes_per_grid += std::max(0.0, ws.anch_state.sib_edges[e].comm_bytes);
    }
  }
  ws.mean_sib_bytes_per_grid /= static_cast<double>(std::max(1, num_grids));

  // Test Stage-0 occupancy, memory-cap, and imbalance hysteresis before full re-solve.
  const double anch_crit = ws.anch_state.max_critical_path();
  double anch_mean_load = 0.0;
  int anch_occupied = 0;
  for (int p = 0; p < P; ++p) {
    anch_mean_load += ws.anch_state.rank_load(p);
    if (ws.anch_state.rank_grid_count[static_cast<std::size_t>(p)] > 0) {
      ++anch_occupied;
    }
  }
  const int target_min_occ = std::max(1, std::min(P, num_grids));
  anch_mean_load /= static_cast<double>(target_min_occ);

  const double discrete_floor =
      (anch_mean_load > 0.0) ? (1.05 * (max_single_work / anch_mean_load)) : 1.0;
  const double eff_tol_mult =
      std::max(1.0 + std::max(0.0, cfg.imbalance_tolerance), discrete_floor);
  const int req_occ = (num_grids < 4 * P) ? std::max(1, (target_min_occ * 3) / 4) : target_min_occ;

  // On discrete GPUs, launch-bound fine AMR levels with <=1024 small grids (<=2 GiB total,
  // <=50 ms total level compute) suffer severe cross-rank PCIe/MPI latency and lose persistent
  // single-launch Schwarz multigrid when reshuffled away from their parent ranks; scoping to
  // M_active=1 lets the migration-amortized anchor gate preserve 100% parent-child co-location
  // (zero cross-rank cuts) on disjoint subtrees while letting compute-heavy or USM levels scale.
  constexpr double kMaxGpuConcMemBytes = 2048.0 * 1024.0 * 1024.0;
  constexpr double kMaxGpuLaunchBoundWorkSec = 0.050;
  ws.gpu_launch_bound_conc =
      (topo.gpu_active && !enzo::target::unified_memory_compiled() && P > 1 && num_grids <= 1024 &&
       ws.total_lvl_mem <= kMaxGpuConcMemBytes && ws.total_work_sec <= kMaxGpuLaunchBoundWorkSec);
  const bool gpu_prefers_concentrate =
      (topo.gpu_active && anch_occupied > 1 &&
       (ws.gpu_launch_bound_conc || ws.total_work_sec < anch_crit));
  double cur_anch_crit = anch_crit;
  if (!gpu_prefers_concentrate && anch_occupied >= req_occ && ws.anch_state.all_caps_satisfied() &&
      anch_mean_load > 0.0 && cur_anch_crit > eff_tol_mult * anch_mean_load && num_grids >= 4 &&
      num_grids <= 2048) {
    RunStage0AnchoredShedding(ws, eff_tol_mult, anch_mean_load, cur_anch_crit, anch_occupied);
  }
  if (!gpu_prefers_concentrate && anch_occupied >= req_occ && ws.anch_state.all_caps_satisfied() &&
      anch_mean_load > 0.0 && cur_anch_crit <= eff_tol_mult * anch_mean_load) {
    std::copy(ws.anch_state.proc.begin(), ws.anch_state.proc.end(), out_proc);
    if (telemetry_out != nullptr) {
      populate_telemetry(ws.anch_state, anch_occupied, /*kept_hysteresis=*/true, ws.anch_shed_moves,
                         0, *telemetry_out);
    }
    return;
  }

  // Step 1: Active rank scoping around anchors.
  ScopeActiveRanksAroundAnchors(ws);

  // Step 2: Inter-node 63-bit Hilbert Painter's Partition + hierarchical JV matching.
  AssignInterNodeHilbertPainterJV(ws);

  // Step 3A: Intra-node NUMA-tiered anchor-aware LPT knapsack.
  AssignIntraNodeNumaAnchoredLPT(ws);

  // Step 3B: CRUX-lite 1-opt/2-opt polish, final churn guard, output write, and telemetry.
  PolishAssignmentCruxLite(ws);
}

// Convenience overload selecting analytical or global TierCommModel from cfg without telemetry.
void ComputeTopologyAwareAssignment(
    const GridBalanceItem *items, int num_grids, const SiblingCommEdge *sib_edges,
    int num_sib_edges, int sibling_exchange_phases_per_subcycle,
    const enzo::topo::TopologyInfo &topo, const double *base_rank_mem_bytes,
    const double *base_node_mem_bytes, const double *rank_straggler_debt_sec,
    int expected_subcycles_per_rebuild, const LoadBalanceConfig &cfg, int *out_proc) {
  const enzo::topo::TierCommModel comm = (EffectiveLoadBalanceCostModel(cfg) == 0)
                                             ? enzo::topo::MakeAnalyticalTierCommModel()
                                             : enzo::topo::GlobalTierCommModel();
  ComputeTopologyAwareAssignment(items, num_grids, sib_edges, num_sib_edges,
                                 sibling_exchange_phases_per_subcycle, topo, comm,
                                 base_rank_mem_bytes, base_node_mem_bytes, rank_straggler_debt_sec,
                                 expected_subcycles_per_rebuild, cfg, out_proc, nullptr);
}

}  // namespace enzo::lb
