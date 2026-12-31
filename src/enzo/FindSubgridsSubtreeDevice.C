/***********************************************************************
/
/  BATCHED GPU WAVE-BFS & 1-WARP SUBTREE BERGER-RIGOUTSOS SPLITTING
/
/  PURPOSE:
/    Computes ProtoSubgrid axis signatures and recursive Berger-Rigoutsos
/    subgrid partitions directly from device-resident active-cell masks
/    with zero flagging-mask D2H transfer, then constructs child
/    HierarchyEntry and grid objects in parallel on the host.
/
************************************************************************/

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <optional>
#include <vector>

#include "ErrorExceptions.h"
#include "fortran.def"
#include "macros_and_parameters.h"
#include "EnzoBatchExec.h"
#include "EnzoDeviceIntrinsics.h"
#include "EnzoDevicePool.h"
#if defined(ENZO_GPU_GRAPHS)
#include "graph/GpuGraphBackend.h"
#endif
#include "EnzoDeviceStaging.h"
#include "EnzoOpenMP.h"
#include "EnzoTarget.h"
#include "FindSubgridsDeviceInternal.h"
#include "ProperNesting.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "Hierarchy.h"

namespace enzo::amr::subgrid_detail {
namespace {

ENZO_BEGIN_DECLARE_TARGET

// Accumulates axis-projected flagged counts for one team's row slice of a
// ProtoSubgrid box, using warp butterfly reductions on NVPTX to minimize
// shared-memory atomic traffic on Y/Z signature arrays.
inline void proto_box_sig_thread_accumulate(int tid, int nthr, const std::uint8_t *d_act,
                                            const GpuProtoBoxDesc &bd, int local_team, int *sx,
                                            int *sy, int *sz) noexcept {
  // Partition the box's (dim1 * dim2) X-rows evenly across bd.num_teams teams.
  const int n_rows = bd.dim1 * bd.dim2;
  const int row_beg =
      static_cast<int>((static_cast<std::int64_t>(n_rows) * local_team) / bd.num_teams);
  const int row_end =
      static_cast<int>((static_cast<std::int64_t>(n_rows) * (local_team + 1)) / bd.num_teams);
  const std::uint8_t *const act_base = d_act + bd.act_off + static_cast<std::size_t>(bd.lo0);
#if defined(__NVPTX__)
  // NVPTX path: assign one warp per X-row for coalesced 1-byte loads and fold
  // the row count via warp_reduce_sum_i32 so only lane 0 updates sy[dy]/sz[dz].
  const int warp_id = tid >> 5;
  const int lane = tid & 31;
  const int num_warps = nthr >> 5;
  for (int row = row_beg + warp_id; row < row_end; row += num_warps) {
    const int dz = row / bd.dim1;
    const int dy = row - dz * bd.dim1;
    const std::uint8_t *const row_ptr =
        act_base + static_cast<std::size_t>(bd.lo2 + dz) * static_cast<std::size_t>(bd.p_aplane) +
        static_cast<std::size_t>(bd.lo1 + dy) * static_cast<std::size_t>(bd.p_nx);
    int row_sum = 0;
    for (int dx = lane; dx < bd.dim0; dx += 32) {
      if (row_ptr[dx] != 0) {
        row_sum += 1;
#ifdef _OPENMP
#pragma omp atomic update
#endif
        sx[dx] += 1;
      }
    }
    row_sum = enzo::device::warp_reduce_sum_i32(row_sum);
    if (lane == 0 && row_sum > 0) {
#ifdef _OPENMP
#pragma omp atomic update
#endif
      sy[dy] += row_sum;
#ifdef _OPENMP
#pragma omp atomic update
#endif
      sz[dz] += row_sum;
    }
  }
#else
  // Host/non-NVPTX fallback: stride individual threads across the team's rows.
  for (int row = row_beg + tid; row < row_end; row += nthr) {
    const int dz = row / bd.dim1;
    const int dy = row - dz * bd.dim1;
    const std::uint8_t *const row_ptr =
        act_base + static_cast<std::size_t>(bd.lo2 + dz) * static_cast<std::size_t>(bd.p_aplane) +
        static_cast<std::size_t>(bd.lo1 + dy) * static_cast<std::size_t>(bd.p_nx);
    int row_sum = 0;
    for (int dx = 0; dx < bd.dim0; ++dx) {
      if (row_ptr[dx] != 0) {
        row_sum += 1;
#ifdef _OPENMP
#pragma omp atomic update
#endif
        sx[dx] += 1;
      }
    }
    if (row_sum > 0) {
#ifdef _OPENMP
#pragma omp atomic update
#endif
      sy[dy] += row_sum;
#ifdef _OPENMP
#pragma omp atomic update
#endif
      sz[dz] += row_sum;
    }
  }
#endif
}

// Writes per-team shared-memory signatures into global `d_sigs` (atomic when multi-team).
inline void proto_box_sig_thread_flush(int tid, int nthr, const GpuProtoBoxDesc &bd, const int *sx,
                                       const int *sy, const int *sz, int *d_sigs) noexcept {
  if (bd.num_teams == 1) {
    for (int t = tid; t < bd.dim0; t += nthr) {
      d_sigs[bd.sig_off0 + t] = sx[t];
    }
    for (int t = tid; t < bd.dim1; t += nthr) {
      d_sigs[bd.sig_off1 + t] = sy[t];
    }
    for (int t = tid; t < bd.dim2; t += nthr) {
      d_sigs[bd.sig_off2 + t] = sz[t];
    }
  } else {
    // Multi-team box: accumulate non-zero shared entries atomically into global d_sigs.
    for (int t = tid; t < bd.dim0; t += nthr) {
      const int v = sx[t];
      if (v != 0) {
#ifdef _OPENMP
#pragma omp atomic update
#endif
        d_sigs[bd.sig_off0 + t] += v;
      }
    }
    for (int t = tid; t < bd.dim1; t += nthr) {
      const int v = sy[t];
      if (v != 0) {
#ifdef _OPENMP
#pragma omp atomic update
#endif
        d_sigs[bd.sig_off1 + t] += v;
      }
    }
    for (int t = tid; t < bd.dim2; t += nthr) {
      const int v = sz[t];
      if (v != 0) {
#ifdef _OPENMP
#pragma omp atomic update
#endif
        d_sigs[bd.sig_off2 + t] += v;
      }
    }
  }
}

// Shared ShrinkToMinimumSize + AcceptableSubgrid test for any box node carrying
// `dim[3]`, `lo[3]`, `start_idx[3]`, `end_idx[3]`, `left[3]`, `right[3]`.
// Returns: 1 = acceptable leaf, 0 = needs split, -1 = empty/invalid.
template <typename NodeT>
inline int shrink_and_check_acceptable(NodeT &u, const int *sig_ptr[3],
                                       const GpuSubtreeParams &prm) noexcept {
  // Trim leading and trailing zero-signature planes along all three axes.
  bool move_flag = false;
  int start_new[3] = {0, 0, 0};
  int end_new[3] = {0, 0, 0};
  int first_nz[3] = {0, 0, 0};
  for (int d = 0; d < 3; ++d) {
    const int *sd = sig_ptr[d];
    int i0 = 0;
    while (i0 < u.dim[d] && sd[i0] == 0) {
      ++i0;
    }
    if (i0 == u.dim[d]) {
      return -1;
    }
    int i1 = u.dim[d] - 1;
    while (i1 >= 0 && sd[i1] == 0) {
      --i1;
    }
    if (i0 != 0 || i1 != u.dim[d] - 1) {
      move_flag = true;
    }
    first_nz[d] = i0;
    start_new[d] = i0 + u.start_idx[d];
    end_new[d] = i1 + u.start_idx[d];
  }
  // Apply trimmed bounds, advancing physical edges, mask offsets, and signature pointers.
  if (move_flag) {
    for (int d = 0; d < 3; ++d) {
      const int new_dim = end_new[d] - start_new[d] + 1;
      const FLOAT cw = (u.right[d] - u.left[d]) / static_cast<FLOAT>(u.dim[d]);
      u.dim[d] = new_dim;
      u.left[d] = u.left[d] + static_cast<FLOAT>(start_new[d] - u.start_idx[d]) * cw;
      u.right[d] = u.left[d] + static_cast<FLOAT>(u.dim[d]) * cw;
      sig_ptr[d] += first_nz[d];
      u.lo[d] += first_nz[d];
      u.start_idx[d] = start_new[d];
      u.end_idx[d] = end_new[d];
    }
  }

  // Evaluate flagging efficiency and enforce direction, min-edge, and max-size limits.
  int num_flagged = 0;
  for (int i = 0; i < u.dim[0]; ++i) {
    num_flagged += sig_ptr[0][i];
  }
  int size = 1;
  bool too_wide = false;
  for (int d = 0; d < 3; ++d) {
    size *= u.dim[d];
    if (u.dim[d] >= prm.half_max_dir) {
      too_wide = true;
    }
  }
  if (too_wide) {
    return 0;
  }
  const Real efficiency = static_cast<Real>(num_flagged) / static_cast<Real>(size);
  if (static_cast<Real>(size) <= prm.min_edge_cubed) {
    return 1;
  }
  if (size > prm.max_subgrid_size && prm.enforce_max_size != 0) {
    return 0;
  }
  return (efficiency > prm.min_efficiency) ? 1 : 0;
}

template <typename NodeT>
inline NodeT make_split_child(const NodeT &src, int sdim, int gstart, int gend) noexcept {
  NodeT ch = src;
  const FLOAT cw = (src.right[sdim] - src.left[sdim]) / static_cast<FLOAT>(src.dim[sdim]);
  ch.dim[sdim] = gend - gstart + 1;
  ch.left[sdim] = src.left[sdim] + static_cast<FLOAT>(gstart - src.start_idx[sdim]) * cw;
  ch.right[sdim] = ch.left[sdim] + static_cast<FLOAT>(ch.dim[sdim]) * cw;
  ch.lo[sdim] = src.lo[sdim] + (gstart - src.start_idx[sdim]);
  ch.start_idx[sdim] = gstart;
  ch.end_idx[sdim] = gend;
  return ch;
}

// Purpose & algorithm (Berger & Rigoutsos 1991 signature splitting):
//   Selects the split axis and child index intervals for an unacceptable box `u`
//   from its 1D axis signatures `sig_ptr[0..2]`, matching Enzo's serial
//   ProtoSubgrid::FindGridsByZeroSignature / FindGridsBySecondDerivative rules.
//
// Decision steps:
//   Step 1: Sort the three axes by descending box length.
//   Step 2: Scan axes in sorted order for zero-signature holes (disjoint runs);
//           if any axis has > 1 run, split into all runs along that axis.
//   Step 3: If aspect ratio dim_long / dim_short > critical_grid_ratio, bisect
//           at the longest-axis midpoint; otherwise find the strongest discrete
//           second-derivative (d2[i] = s[i-1] - 2*s[i] + s[i+1]) zero-crossing
//           inflection on the longest axis (breaking ties toward center), falling
//           back to longest-axis bisection when either child is too narrow.
//
// Returns 1 on split chosen, or 0 if caller-supplied scratch capacity overflows.
template <typename NodeT>
inline int compute_br_split_decision(const NodeT &u, const int *sig_ptr[3],
                                     const GpuSubtreeParams &prm, int *d2_scratch, int d2_capacity,
                                     int &split_dim_out, int *zr_s_out, int *zr_e_out, int max_zr,
                                     int &n_zr_out) noexcept {
  // Step 1: Sort the three coordinate axes in descending order of box length.
  int temp_dim[3] = {u.dim[0], u.dim[1], u.dim[2]};
  int order[3] = {0, 1, 2};
  for (int pass = 0; pass < 2; ++pass) {
    for (int d = 0; d < 2; ++d) {
      if (temp_dim[d] < temp_dim[d + 1]) {
        const int td = temp_dim[d];
        temp_dim[d] = temp_dim[d + 1];
        temp_dim[d + 1] = td;
        const int to = order[d];
        order[d] = order[d + 1];
        order[d + 1] = to;
      }
    }
  }

  // Step 2: Check for zero-signature holes (disjoint non-zero runs) longest axis first.
  for (int oi = 0; oi < 3; ++oi) {
    const int dim = order[oi];
    const int *sd = sig_ptr[dim];
    const int dlen = u.dim[dim];
    int n_zr = 0;
    int idx = 0;
    while (idx < dlen) {
      if (sd[idx] != 0) {
        const int r_start = u.start_idx[dim] + idx;
        while (idx < dlen && sd[idx] != 0) {
          ++idx;
        }
        if (n_zr < max_zr) {
          zr_s_out[n_zr] = r_start;
          zr_e_out[n_zr] = u.start_idx[dim] + idx - 1;
        }
        ++n_zr;
      }
      ++idx;
    }
    if (n_zr > 1) {
      if (n_zr > max_zr) {
        return 0;
      }
      split_dim_out = dim;
      n_zr_out = n_zr;
      return 1;
    }
  }

  // Step 3: No zero-signature holes; choose between aspect-ratio bisection and
  // discrete second-derivative inflection cutting on the longest axis.
  const int dim_long = order[0];
  const int dim_short = order[2];
  int strongest_dim = -1;
  int s0 = 0, e0 = 0, s1 = 0, e1 = 0;

  if (static_cast<Real>(u.dim[dim_long]) / static_cast<Real>(u.dim[dim_short]) >
      prm.critical_grid_ratio) {
    strongest_dim = dim_long;
    const int center = (u.dim[dim_long] - 1) / 2;
    s0 = u.start_idx[dim_long];
    e0 = u.start_idx[dim_long] + center;
    s1 = enzo::min(e0 + 1, u.end_idx[dim_long]);
    e1 = u.end_idx[dim_long];
  } else {
    const int dim = order[0];
    if (u.dim[dim] > d2_capacity) {
      return 0;
    }
    int zc_strength = 0;
    const int center = (u.dim[dim] - 1) / 2;
    int zc_pos = center;
    s0 = u.start_idx[dim];
    e1 = u.end_idx[dim];
    if (u.dim[dim] < 4) {
      e0 = s0 + center;
      s1 = enzo::min(e0 + 1, e1);
    } else {
      // Compute discrete Laplacian d2[i] = s[i-1] - 2*s[i] + s[i+1] and select
      // the strongest sign change |a - b| (ties broken closest to midpoint).
      const int *sd = sig_ptr[dim];
      for (int i = 1; i < u.dim[dim] - 1; ++i) {
        d2_scratch[i] = sd[i - 1] - 2 * sd[i] + sd[i + 1];
      }
      for (int i = 1; i < u.dim[dim] - 2; ++i) {
        const int a = d2_scratch[i];
        const int b = d2_scratch[i + 1];
        if (static_cast<std::int64_t>(a) * static_cast<std::int64_t>(b) <= 0) {
          const int strength = enzo::abs(a - b);
          if (strength > zc_strength ||
              (strength == zc_strength && enzo::abs(center - i) < enzo::abs(center - zc_pos))) {
            zc_strength = strength;
            zc_pos = i;
          }
        }
      }
      e0 = s0 + zc_pos;
      s1 = s0 + zc_pos + 1;
    }
    // Accept inflection cut only when both halves exceed min_subgrid_edge;
    // otherwise fall back to longest-axis midpoint bisection.
    const int min_new_w = enzo::min(e0 - s0, e1 - s1);
    if (zc_strength > -1 && min_new_w > prm.min_subgrid_edge) {
      strongest_dim = dim;
    }
    if (strongest_dim < 0 &&
        static_cast<Real>(u.dim[dim_long]) / static_cast<Real>(u.dim[dim_short]) > Real(0.0)) {
      strongest_dim = dim_long;
      const int c2 = (u.dim[dim_long] - 1) / 2;
      s0 = u.start_idx[dim_long];
      e0 = s0 + c2;
      s1 = enzo::min(e0 + 1, u.end_idx[dim_long]);
      e1 = u.end_idx[dim_long];
    }
  }

  if (strongest_dim < 0 || max_zr < 2) {
    return 0;
  }
  split_dim_out = strongest_dim;
  zr_s_out[0] = s0;
  zr_e_out[0] = e0;
  zr_s_out[1] = s1;
  zr_e_out[1] = e1;
  n_zr_out = 2;
  return 1;
}

// Executes one Berger-Rigoutsos split step inside a 1-warp device subtree queue.
inline int gpu_subtree_split_step(GpuSubtreeNode *q_base, int qi, int &q_size, int &overflow,
                                  const int *s_sig, int *d2_scratch,
                                  const GpuSubtreeParams &prm) noexcept {
  GpuSubtreeNode u = q_base[qi];
  const int *sig_ptr[3] = {s_sig, s_sig + u.dim[0], s_sig + u.dim[0] + u.dim[1]};
  const int status = shrink_and_check_acceptable(u, sig_ptr, prm);
  if (status < 0) {
    overflow = 1;
    return 1;
  }
  if (status > 0) {
    q_base[qi] = u;
    return 1;
  }

  int zr_s[96];
  int zr_e[96];
  int split_dim = -1;
  int n_zr = 0;
  if (!compute_br_split_decision(u, sig_ptr, prm, d2_scratch, kMaxGpuSubtreeAxisDim, split_dim,
                                 zr_s, zr_e, 96, n_zr)) {
    overflow = 1;
    return 1;
  }
  if (q_size + (n_zr - 1) > kMaxGpuSubtreeNodes) {
    overflow = 1;
    return 1;
  }
  for (int j = 1; j < n_zr; ++j) {
    q_base[q_size++] = make_split_child(u, split_dim, zr_s[j], zr_e[j]);
  }
  q_base[qi] = make_split_child(u, split_dim, zr_s[0], zr_e[0]);
  return 0;
}

// Purpose & execution model:
//   Completes the full Berger-Rigoutsos recursion for small ProtoSubgrid boxes
//   in a single device kernel with zero intermediate host round-trips.
//
// Low-level GPU layout & invariants:
//   - On NVPTX, each 128-thread team hosts 4 independent warps (1 warp per box
//     `bi = gtid >> 5`). Each box owns fixed slices in `d_q_all` (up to
//     kMaxGpuSubtreeNodes = 16 leaves), `d_sig_all` (128 ints), and `d_d2_all`.
//   - All 32 lanes cooperatively project 1-byte active masks along X using
//     `warp_ballot_nz` + `__builtin_popcount` for Y/Z counts with zero atomics.
//   - Lane 0 runs `gpu_subtree_split_step` and broadcasts `(q_sz, ovf, done)`
//     via `warp_shfl_idx_i32`. If queue/iteration/signature limits overflow,
//     writes `d_out_cnt[bi] = -1` so the host replays that box via wave-BFS.
//   - Non-NVPTX builds execute 4 boxes per 128-thread block on `tid == 0`.
inline void gpu_subtree_warp_spmd_body(int gtid, int num_boxes, const std::uint8_t *d_act,
                                       const GpuSubtreeNode *d_roots, GpuSubtreeParams prm,
                                       GpuSubtreeNode *d_q_all, int *d_sig_all, int *d_d2_all,
                                       int *d_out_cnt) noexcept {
#if defined(__NVPTX__)
  // Map one warp to box `bi` and bind its fixed queue, signature, and d2 slices.
  const int bi = gtid >> 5;
  const int lane = enzo::device::warp_lane_id();
  if (bi >= num_boxes) {
    return;
  }
  GpuSubtreeNode *const q_base =
      d_q_all + static_cast<std::size_t>(bi) * static_cast<std::size_t>(kMaxGpuSubtreeNodes);
  int *const my_sig =
      d_sig_all + static_cast<std::size_t>(bi) * static_cast<std::size_t>(kMaxGpuSubtreeSigInts);
  int *const d2_scratch =
      d_d2_all + static_cast<std::size_t>(bi) * static_cast<std::size_t>(kMaxGpuSubtreeAxisDim);
  if (lane == 0) {
    q_base[0] = d_roots[bi];
  }
  enzo::device::warp_sync();

  int q_sz = 1;
  int ovf = 0;
  int iter_guard = 0;
  for (int qi = 0; qi < q_sz && ovf == 0; ++qi) {
    for (;;) {
      if (++iter_guard > 128) {
        ovf = 1;
        break;
      }
      const GpuSubtreeNode cur = q_base[qi];
      const int dim0 = cur.dim[0];
      const int dim1 = cur.dim[1];
      const int dim2 = cur.dim[2];
      const int sig_len = dim0 + dim1 + dim2;
      if (sig_len > kMaxGpuSubtreeSigInts) {
        ovf = 1;
        break;
      }
      // Zero per-box axis signatures cooperatively across all 32 lanes, then
      // scan 32-cell X chunks using warp_ballot_nz popcounts for Y/Z totals.
      for (int t = lane; t < sig_len; t += 32) {
        my_sig[t] = 0;
      }
      enzo::device::warp_sync();

      int *const sx = my_sig;
      int *const sy = my_sig + dim0;
      int *const sz = my_sig + dim0 + dim1;
      const std::uint8_t *const act_base =
          d_act + cur.act_off + static_cast<std::size_t>(cur.lo[0]);
      // Scan 32-cell X chunks using warp_ballot_nz popcounts for Y/Z totals.
      for (int dz = 0; dz < dim2; ++dz) {
        int z_acc = 0;
        const std::size_t z_off =
            static_cast<std::size_t>(cur.lo[2] + dz) * static_cast<std::size_t>(cur.p_aplane);
        for (int dy = 0; dy < dim1; ++dy) {
          const std::uint8_t *const row_ptr =
              act_base + z_off +
              static_cast<std::size_t>(cur.lo[1] + dy) * static_cast<std::size_t>(cur.p_nx);
          int y_acc = 0;
          for (int base = 0; base < dim0; base += 32) {
            const int dx = base + lane;
            const int f = (dx < dim0 && row_ptr[dx] != 0) ? 1 : 0;
            if (f != 0) {
              sx[dx] += 1;
            }
            const std::uint32_t mask = enzo::device::warp_ballot_nz(0xFFFFFFFFu, f);
            y_acc += __builtin_popcount(mask);
          }
          if (lane == 0 && y_acc > 0) {
            sy[dy] = y_acc;
          }
          z_acc += y_acc;
        }
        if (lane == 0 && z_acc > 0) {
          sz[dz] = z_acc;
        }
      }
      enzo::device::warp_sync();

      // Run Berger-Rigoutsos accept/split on lane 0 and broadcast queue state
      // to all lanes so control flow stays warp-uniform.
      int done = 0;
      if (lane == 0) {
        done = gpu_subtree_split_step(q_base, qi, q_sz, ovf, my_sig, d2_scratch, prm);
      }
      q_sz = enzo::device::warp_shfl_idx_i32(0xFFFFFFFFu, q_sz, 0);
      ovf = enzo::device::warp_shfl_idx_i32(0xFFFFFFFFu, ovf, 0);
      done = enzo::device::warp_shfl_idx_i32(0xFFFFFFFFu, done, 0);
      enzo::device::warp_sync();
      if (done != 0 || ovf != 0) {
        break;
      }
    }
  }
  if (lane == 0) {
    d_out_cnt[bi] = (ovf != 0) ? -1 : q_sz;
  }
#else
  // Host/non-NVPTX fallback: thread 0 of each 128-thread block completes up to 4 boxes.
  const int blk = gtid >> 7;
  const int tid = gtid & 127;
  if (tid != 0) {
    return;
  }
  for (int lw = 0; lw < 4; ++lw) {
    const int bi = blk * 4 + lw;
    if (bi >= num_boxes) {
      continue;
    }
    GpuSubtreeNode *const q_base =
        d_q_all + static_cast<std::size_t>(bi) * static_cast<std::size_t>(kMaxGpuSubtreeNodes);
    int *const my_sig =
        d_sig_all + static_cast<std::size_t>(bi) * static_cast<std::size_t>(kMaxGpuSubtreeSigInts);
    int *const d2_scratch =
        d_d2_all + static_cast<std::size_t>(bi) * static_cast<std::size_t>(kMaxGpuSubtreeAxisDim);
    q_base[0] = d_roots[bi];
    int q_sz = 1;
    int ovf = 0;
    int iter_guard = 0;
    for (int qi = 0; qi < q_sz && ovf == 0; ++qi) {
      for (;;) {
        if (++iter_guard > 128) {
          ovf = 1;
          break;
        }
        const GpuSubtreeNode cur = q_base[qi];
        const int sig_len = cur.dim[0] + cur.dim[1] + cur.dim[2];
        for (int t = 0; t < sig_len; ++t) {
          my_sig[t] = 0;
        }
        // Compute axis signatures via the shared scalar accumulator, then split.
        GpuProtoBoxDesc bd{};
        bd.act_off = cur.act_off;
        bd.p_nx = cur.p_nx;
        bd.p_aplane = cur.p_aplane;
        bd.lo0 = cur.lo[0];
        bd.lo1 = cur.lo[1];
        bd.lo2 = cur.lo[2];
        bd.dim0 = cur.dim[0];
        bd.dim1 = cur.dim[1];
        bd.dim2 = cur.dim[2];
        bd.num_teams = 1;
        proto_box_sig_thread_accumulate(0, 1, d_act, bd, 0, my_sig, my_sig + bd.dim0,
                                        my_sig + bd.dim0 + bd.dim1);
        if (gpu_subtree_split_step(q_base, qi, q_sz, ovf, my_sig, d2_scratch, prm) != 0) {
          break;
        }
      }
    }
    d_out_cnt[bi] = (ovf != 0) ? -1 : q_sz;
  }
#endif
}

ENZO_END_DECLARE_TARGET

// Launches 1-warp-per-box GPU subtree completion for small ProtoSubgrid nodes
// so shallow Berger-Rigoutsos subtrees finish in a single kernel with zero
// intermediate host round-trips.
void complete_proto_subtrees_device(const std::uint8_t *d_act, const GpuSubtreeNode *d_roots,
                                    int num_boxes, GpuSubtreeParams prm, GpuSubtreeNode *d_q_all,
                                    int *d_sig_all, int *d_d2_all, int *d_out_cnt) {
  if (num_boxes <= 0) {
    return;
  }
  const int n_blocks = (num_boxes + 3) / 4;
  const int n_thr = n_blocks * 128;
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
  if (enzo::target::gpu_active()) {
#if defined(ENZO_GPU_GRAPHS)
    enzo::graph::sync_active_backend_if_dirty();
#endif
    const int dev = enzo::target::target_device();
#pragma omp target teams distribute parallel for num_teams(n_blocks) thread_limit(128) device(dev) \
    is_device_ptr(d_act, d_roots, d_q_all, d_sig_all, d_d2_all, d_out_cnt)                         \
    firstprivate(n_thr, num_boxes, prm)
    for (int gtid = 0; gtid < n_thr; ++gtid) {
      gpu_subtree_warp_spmd_body(gtid, num_boxes, d_act, d_roots, prm, d_q_all, d_sig_all, d_d2_all,
                                 d_out_cnt);
    }
    return;
  }
#endif
  for (int gtid = 0; gtid < n_thr; ++gtid) {
    gpu_subtree_warp_spmd_body(gtid, num_boxes, d_act, d_roots, prm, d_q_all, d_sig_all, d_d2_all,
                               d_out_cnt);
  }
}

// Launches multi-team axis signature projection using shared-memory staging
// and `enzo::batch::upper_bound_segment` to map teams to boxes.
void compute_proto_box_signatures_device(const std::uint8_t *d_act, const GpuProtoBoxDesc *d_boxes,
                                         const std::int32_t *d_team_offs, int num_boxes,
                                         int total_teams, int *d_sigs) {
  if (num_boxes <= 0 || total_teams <= 0) {
    return;
  }
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
  if (enzo::target::gpu_active()) {
#if defined(ENZO_GPU_GRAPHS)
    enzo::graph::sync_active_backend_if_dirty();
#endif
    const int dev = enzo::target::target_device();
#pragma omp target teams distribute num_teams(total_teams) thread_limit(256) device(dev) \
    is_device_ptr(d_act, d_boxes, d_team_offs, d_sigs) firstprivate(num_boxes, total_teams)
    for (int team_id = 0; team_id < total_teams; ++team_id) {
      // Map team_id to box index via upper_bound_segment; stage into team-local
      // s_sig when the combined 3-axis length fits within kMaxTeamSigInts (1536).
      int s_sig[kMaxTeamSigInts];
      const std::size_t bi = enzo::batch::upper_bound_segment(
          d_team_offs, static_cast<std::size_t>(num_boxes), static_cast<std::int32_t>(team_id));
      const GpuProtoBoxDesc bd = d_boxes[bi];
      const int local_team = team_id - d_team_offs[bi];
      const int sig_len = bd.dim0 + bd.dim1 + bd.dim2;
      const bool use_shared = (sig_len <= kMaxTeamSigInts);
      int *const sx = use_shared ? s_sig : (d_sigs + bd.sig_off0);
      int *const sy = use_shared ? (s_sig + bd.dim0) : (d_sigs + bd.sig_off1);
      int *const sz = use_shared ? (s_sig + bd.dim0 + bd.dim1) : (d_sigs + bd.sig_off2);
#pragma omp parallel num_threads(256)
      {
        // Zero team-local signature buffer, accumulate assigned Y-Z rows, and flush.
        const int tid = omp_get_thread_num();
        if (use_shared) {
          for (int t = tid; t < sig_len; t += 256) {
            s_sig[t] = 0;
          }
#pragma omp barrier
        }
        proto_box_sig_thread_accumulate(tid, 256, d_act, bd, local_team, sx, sy, sz);
        if (use_shared) {
#pragma omp barrier
          proto_box_sig_thread_flush(tid, 256, bd, sx, sy, sz, d_sigs);
        }
      }
    }
    return;
  }
#endif

  // Host/CPU fallback: compute exact 3-axis signatures serially per box.
  for (int bi = 0; bi < num_boxes; ++bi) {
    const GpuProtoBoxDesc &bd = d_boxes[bi];
    int *sx = d_sigs + bd.sig_off0;
    int *sy = d_sigs + bd.sig_off1;
    int *sz = d_sigs + bd.sig_off2;
    std::memset(sx, 0, static_cast<std::size_t>(bd.dim0) * sizeof(int));
    std::memset(sy, 0, static_cast<std::size_t>(bd.dim1) * sizeof(int));
    std::memset(sz, 0, static_cast<std::size_t>(bd.dim2) * sizeof(int));
    for (int dz = 0; dz < bd.dim2; ++dz) {
      int z_sum = 0;
      for (int dy = 0; dy < bd.dim1; ++dy) {
        const std::uint8_t *row_ptr =
            d_act + bd.act_off +
            static_cast<std::size_t>(bd.lo2 + dz) * static_cast<std::size_t>(bd.p_aplane) +
            static_cast<std::size_t>(bd.lo1 + dy) * static_cast<std::size_t>(bd.p_nx) +
            static_cast<std::size_t>(bd.lo0);
        int y_sum = 0;
        for (int dx = 0; dx < bd.dim0; ++dx) {
          const int v = (row_ptr[dx] != 0) ? 1 : 0;
          sx[dx] += v;
          y_sum += v;
        }
        sy[dy] += y_sum;
        z_sum += y_sum;
      }
      sz[dz] += z_sum;
    }
  }
}

// Emits leaf subgrids in exact serial ProtoSubgrid queue order, post-clips any
// leaf intersecting a non-convex proper-nesting forbidden notch, and constructs
// child HierarchyEntry + grid objects in parallel on the host.
void create_subgrids_from_tree(std::vector<HostSplitNode> &nodes, const std::vector<int> &child_ids,
                               const std::vector<int> &flagged_idx,
                               const std::vector<HierarchyEntry *> &local_entries,
                               const std::uint8_t *d_act, const std::vector<FlagGridDesc> &h_grids,
                               const enzo::amr::LevelFlaggingAndNestingPlan &plan, int level) {
  // Step 1: Linearize tree leaves in exact serial ProtoSubgrid in-place queue
  // order (child 0 replaces slot qi; children 1..n-1 append to tail).
  const int nflag = static_cast<int>(flagged_idx.size());
  std::vector<int> flat_leaf_nodes;
  flat_leaf_nodes.reserve(nodes.size());
  std::vector<int> parent_leaf_offs(static_cast<std::size_t>(nflag) + 1u, 0);
  std::vector<int> serial_q;
  serial_q.reserve(256);

  for (int k = 0; k < nflag; ++k) {
    serial_q.assign(1u, k);
    for (std::size_t qi = 0; qi < serial_q.size(); ++qi) {
      int cur = serial_q[qi];
      while (nodes[static_cast<std::size_t>(cur)].num_children > 0) {
        const HostSplitNode &cn = nodes[static_cast<std::size_t>(cur)];
        for (int j = 1; j < cn.num_children; ++j) {
          serial_q.push_back(child_ids[static_cast<std::size_t>(cn.first_child + j)]);
        }
        cur = child_ids[static_cast<std::size_t>(cn.first_child)];
        serial_q[qi] = cur;
      }
      flat_leaf_nodes.push_back(cur);
    }

    // Post-clip leaves against forbidden notches (downloads 1-byte mask only on hit).
    const int gi = flagged_idx[static_cast<std::size_t>(k)];
    const int k_beg = parent_leaf_offs[static_cast<std::size_t>(k)];
    const int k_end = static_cast<int>(flat_leaf_nodes.size());
    const auto &forb = plan.local_forbidden[static_cast<std::size_t>(gi)];
    if (!forb.empty() && k_end > k_beg) {
      bool any_hit = false;
      std::vector<enzo::amr::LocalBox3D> boxes;
      boxes.reserve(static_cast<std::size_t>(k_end - k_beg));
      for (int li = k_beg; li < k_end; ++li) {
        const HostSplitNode &ln =
            nodes[static_cast<std::size_t>(flat_leaf_nodes[static_cast<std::size_t>(li)])];
        enzo::amr::LocalBox3D bx;
        for (int d = 0; d < 3; ++d) {
          bx.lo[d] = ln.lo[d];
          bx.hi[d] = ln.lo[d] + ln.dim[d] - 1;
        }
        boxes.push_back(bx);
        if (!any_hit) {
          for (const auto &fb : forb) {
            if (bx.lo[0] <= fb.hi[0] && bx.hi[0] >= fb.lo[0] && bx.lo[1] <= fb.hi[1] &&
                bx.hi[1] >= fb.lo[1] && bx.lo[2] <= fb.hi[2] && bx.hi[2] >= fb.lo[2]) {
              any_hit = true;
              break;
            }
          }
        }
      }
      if (any_hit) {
        // Download 1-byte mask only when a leaf hits a forbidden notch, then clip.
        const FlagGridDesc &gd = h_grids[static_cast<std::size_t>(gi)];
        const int adims[3] = {gd.nx, gd.ny, gd.nz};
        std::vector<std::uint8_t> h_mask(static_cast<std::size_t>(gd.nact), 0);
        if (enzo::target::unified_memory_compiled()) {
          std::memcpy(h_mask.data(), d_act + gd.act_off, static_cast<std::size_t>(gd.nact));
        } else {
          enzo::device_pool::memcpy_d2h(h_mask.data(), d_act + gd.act_off,
                                        static_cast<std::size_t>(gd.nact), level,
                                        enzo::target::FieldGroupIndex::kCount);
        }
        enzo::amr::ClipSubgridBoxesAgainstForbiddenRegions(forb, h_mask.data(), adims, plan.rank,
                                                           boxes);
        // Replace parent's leaf range with the clipped/split active-relative boxes.
        grid *pg = local_entries[static_cast<std::size_t>(gi)]->GridData;
        flat_leaf_nodes.resize(static_cast<std::size_t>(k_beg));
        for (const auto &bx : boxes) {
          HostSplitNode nn{};
          nn.parent_k = k;
          for (int d = 0; d < 3; ++d) {
            nn.lo[d] = bx.lo[d];
            nn.dim[d] = bx.hi[d] - bx.lo[d] + 1;
            nn.start_idx[d] = pg->GetGridStartIndex(d) + bx.lo[d];
            nn.end_idx[d] = pg->GetGridStartIndex(d) + bx.hi[d];
            const FLOAT ple = pg->GetGridLeftEdge(d);
            const FLOAT pre = pg->GetGridRightEdge(d);
            const FLOAT cw = (pre - ple) / static_cast<FLOAT>(adims[d]);
            nn.left[d] = (bx.lo[d] == 0) ? ple : (ple + static_cast<FLOAT>(bx.lo[d]) * cw);
            nn.right[d] =
                (bx.hi[d] == adims[d] - 1) ? pre : (ple + static_cast<FLOAT>(bx.hi[d] + 1) * cw);
          }
          const int nid = static_cast<int>(nodes.size());
          nodes.push_back(nn);
          flat_leaf_nodes.push_back(nid);
        }
      }
    }
    parent_leaf_offs[static_cast<std::size_t>(k) + 1u] = static_cast<int>(flat_leaf_nodes.size());
  }

  // Step 2: Construct child HierarchyEntry and grid objects in parallel on host
  // (guarding C++ exceptions across the OpenMP region).
  const int total_subgrids = static_cast<int>(flat_leaf_nodes.size());
  if (total_subgrids <= 0) {
    return;
  }
  std::vector<HierarchyEntry *> created_entries(static_cast<std::size_t>(total_subgrids), nullptr);
  enzo_omp::ParallelExceptionGuard exc_guard;
#ifdef _OPENMP
#pragma omp parallel for if (total_subgrids >= 16) schedule(static)
#endif
  for (int si = 0; si < total_subgrids; ++si) {
    exc_guard.run([&]() -> int {
      const HostSplitNode &leaf =
          nodes[static_cast<std::size_t>(flat_leaf_nodes[static_cast<std::size_t>(si)])];
      const int gi = flagged_idx[static_cast<std::size_t>(leaf.parent_k)];
      HierarchyEntry *ParentHE = local_entries[static_cast<std::size_t>(gi)];
      grid *ParentGrid = ParentHE->GridData;
      const int rank = ParentGrid->GetGridRank();

      int refined_dims[MAX_DIMENSION] = {1, 1, 1};
      FLOAT left_edge[MAX_DIMENSION] = {FLOAT(0), FLOAT(0), FLOAT(0)};
      FLOAT right_edge[MAX_DIMENSION] = {FLOAT(0), FLOAT(0), FLOAT(0)};
      for (int d = 0; d < 3; ++d) {
        refined_dims[d] = (d < rank) ? (leaf.dim[d] * RefineBy + 2 * NumberOfGhostZones) : 1;
        left_edge[d] = leaf.left[d];
        right_edge[d] = leaf.right[d];
      }

      // Allocate and prepare child grid inheriting parent hydro/solver parameters.
      HierarchyEntry *ThisGrid = new HierarchyEntry;
      ThisGrid->NextGridNextLevel = NULL;
      ThisGrid->NextGridThisLevel = NULL;
      ThisGrid->ParentGrid = ParentHE;
      ThisGrid->GridData = new grid;
      ThisGrid->GridData->InheritProperties(ParentGrid);
      ThisGrid->GridData->PrepareGrid(rank, refined_dims, left_edge, right_edge, 0);
      ThisGrid->GridData->SetProcessorNumber(MyProcessorNumber);
      created_entries[static_cast<std::size_t>(si)] = ThisGrid;
      return SUCCESS;
    });
  }
  exc_guard.check_or_rethrow();

  // Step 3: Wire NextGridNextLevel and sibling NextGridThisLevel chains per parent.
  for (int k = 0; k < nflag; ++k) {
    const int sbeg = parent_leaf_offs[static_cast<std::size_t>(k)];
    const int send = parent_leaf_offs[static_cast<std::size_t>(k) + 1u];
    if (send <= sbeg) {
      continue;
    }
    const int gi = flagged_idx[static_cast<std::size_t>(k)];
    HierarchyEntry *ParentHE = local_entries[static_cast<std::size_t>(gi)];
    ParentHE->NextGridNextLevel = created_entries[static_cast<std::size_t>(sbeg)];
    for (int si = sbeg; si + 1 < send; ++si) {
      created_entries[static_cast<std::size_t>(si)]->NextGridThisLevel =
          created_entries[static_cast<std::size_t>(si + 1)];
    }
  }
}

HostSplitNode to_host_leaf(const GpuSubtreeNode &gn) noexcept {
  HostSplitNode hn{};
  hn.parent_k = gn.parent_k;
  for (int d = 0; d < 3; ++d) {
    hn.lo[d] = gn.lo[d];
    hn.dim[d] = gn.dim[d];
    hn.start_idx[d] = gn.start_idx[d];
    hn.end_idx[d] = gn.end_idx[d];
    hn.left[d] = gn.left[d];
    hn.right[d] = gn.right[d];
  }
  return hn;
}

}  // namespace

// Purpose & pipeline role:
//   Drives device-resident Berger-Rigoutsos subgrid partitioning across all
//   flagged local grids on `level`, keeping 1-byte active masks in GPU memory
//   (zero mask D2H) and returning constructed child grids linked to each parent.
//
// Two-tier GPU dispatch & memory layout:
//   - 1-warp subtree fast path: when every frontier box is compact (nb <= 2048,
//     dim[d] <= 64, sum(dim) <= 128, vol <= 8192), `complete_proto_subtrees_device`
//     finishes full subtrees in one launch using 128B-aligned StagingBuffers.
//     Any box overflowing kMaxGpuSubtreeNodes (-1 count) re-enters the next wave
//     with the fast path paused for one wave to avoid infinite retry loops.
//   - Multi-team wave-BFS path: large/coarse boxes launch multi-team signature
//     projections (`ceil(vol / 16384)` teams capped at 256 per box), download
//     only 1D axis signatures, and apply shrink/accept/split on host.
//
// Algorithm steps (matching inline markers):
//   Step 1: Seed one root HostSplitNode per flagged parent grid.
//   Step 2: Iterate BFS waves (1-warp subtree fast path or multi-team wave-BFS)
//           until the frontier empties.
//   Step 3: Materialize child HierarchyEntry + grid objects in exact serial order.
//
// Residency & invariants:
//   Local rank only (no MPI collectives). `d_act` must remain valid on device
//   for the duration of Step 2; `wave_in_buf` and `wave_sig_buf` grow
//   geometrically via EnzoDevicePool to avoid per-wave allocations.
void run_wave_bfs_and_create_subgrids(const std::uint8_t *d_act,
                                      const std::vector<FlagGridDesc> &h_grids,
                                      const std::vector<int> &flagged_idx,
                                      const std::vector<HierarchyEntry *> &local_entries,
                                      const enzo::amr::LevelFlaggingAndNestingPlan &plan,
                                      int level) {
  const int nflag = static_cast<int>(flagged_idx.size());
  if (nflag <= 0) {
    return;
  }

  // Step 1: Seed one root HostSplitNode per flagged grid.
  std::vector<HostSplitNode> nodes;
  nodes.reserve(static_cast<std::size_t>(nflag) * 8u);
  std::vector<int> child_ids;
  child_ids.reserve(static_cast<std::size_t>(nflag) * 8u);
  std::vector<int> frontier(static_cast<std::size_t>(nflag));

  for (int k = 0; k < nflag; ++k) {
    const int gi = flagged_idx[static_cast<std::size_t>(k)];
    grid *g = local_entries[static_cast<std::size_t>(gi)]->GridData;
    HostSplitNode root{};
    root.parent_k = k;
    for (int d = 0; d < 3; ++d) {
      root.lo[d] = 0;
      root.start_idx[d] = g->GetGridStartIndex(d);
      root.end_idx[d] = g->GetGridEndIndex(d);
      root.dim[d] = root.end_idx[d] - root.start_idx[d] + 1;
      root.left[d] = g->GetGridLeftEdge(d);
      root.right[d] = g->GetGridRightEdge(d);
    }
    nodes.push_back(root);
    frontier[static_cast<std::size_t>(k)] = k;
  }

  // Pack Berger-Rigoutsos stopping parameters and preallocate reusable host
  // frontier vectors and persistent 128B-aligned device staging buffers.
  GpuSubtreeParams prm{};
  prm.min_edge_cubed = enzo::pow(Real(MinimumSubgridEdge), 3);
  prm.min_efficiency = MinimumEfficiency;
  prm.critical_grid_ratio = CriticalGridRatio;
  prm.half_max_dir = static_cast<int>(0.5 * MAX_ANY_SINGLE_DIRECTION);
  prm.max_subgrid_size = MaximumSubgridSize;
  prm.num_procs = NumberOfProcessors;
  prm.enforce_max_size = (NumberOfProcessors > 1 || enzo::target::gpu_active()) ? 1 : 0;
  prm.min_subgrid_edge = MinimumSubgridEdge;

  std::vector<GpuProtoBoxDesc> h_boxes;
  std::vector<std::int32_t> h_team_offs;
  std::vector<GpuSubtreeNode> h_sub_roots;
  std::vector<int> next_frontier;
  std::vector<int> d2_buf(512, 0);
  std::vector<int> zr_s(512, 0);
  std::vector<int> zr_e(512, 0);

  std::optional<enzo::device_pool::ScopedStagingBuffer> wave_in_buf;
  std::size_t wave_in_cap = 0;
  std::optional<enzo::device_pool::ScopedStagingBuffer> wave_sig_buf;
  std::size_t wave_sig_cap = 0;
  bool allow_gpu_subtree = true;

  // Step 2: Advance BFS frontier via 1-warp subtree completion or multi-team wave signatures.
  while (!frontier.empty()) {
    const int nb = static_cast<int>(frontier.size());
    bool all_fit_gpu_subtree = allow_gpu_subtree && (nb <= 2048);
    for (int bi = 0; bi < nb && all_fit_gpu_subtree; ++bi) {
      const HostSplitNode &u =
          nodes[static_cast<std::size_t>(frontier[static_cast<std::size_t>(bi)])];
      const int sig_sum = u.dim[0] + u.dim[1] + u.dim[2];
      const std::int64_t vol = static_cast<std::int64_t>(u.dim[0]) *
                               static_cast<std::int64_t>(u.dim[1]) *
                               static_cast<std::int64_t>(u.dim[2]);
      if (sig_sum > kMaxGpuSubtreeSigInts || u.dim[0] > kMaxGpuSubtreeAxisDim ||
          u.dim[1] > kMaxGpuSubtreeAxisDim || u.dim[2] > kMaxGpuSubtreeAxisDim || vol > 8192) {
        all_fit_gpu_subtree = false;
      }
    }

    if (all_fit_gpu_subtree) {
      // Fast path: pack all compact frontier boxes and upload via wave_in_buf.
      h_sub_roots.resize(static_cast<std::size_t>(nb));
      for (int bi = 0; bi < nb; ++bi) {
        const HostSplitNode &u =
            nodes[static_cast<std::size_t>(frontier[static_cast<std::size_t>(bi)])];
        const FlagGridDesc &gd =
            h_grids[static_cast<std::size_t>(flagged_idx[static_cast<std::size_t>(u.parent_k)])];
        GpuSubtreeNode &rn = h_sub_roots[static_cast<std::size_t>(bi)];
        rn.act_off = gd.act_off;
        rn.p_nx = gd.nx;
        rn.p_aplane = gd.aplane;
        rn.parent_k = u.parent_k;
        for (int d = 0; d < 3; ++d) {
          rn.lo[d] = u.lo[d];
          rn.dim[d] = u.dim[d];
          rn.start_idx[d] = u.start_idx[d];
          rn.end_idx[d] = u.end_idx[d];
          rn.left[d] = u.left[d];
          rn.right[d] = u.right[d];
        }
      }
      const std::size_t roots_bytes =
          enzo::staging::align128(static_cast<std::size_t>(nb) * sizeof(GpuSubtreeNode));
      if (roots_bytes > wave_in_cap) {
        wave_in_cap = std::max(roots_bytes, wave_in_cap * 2u);
        wave_in_buf.emplace(wave_in_cap);
      }
      std::memcpy(wave_in_buf->host(), h_sub_roots.data(),
                  static_cast<std::size_t>(nb) * sizeof(GpuSubtreeNode));
      wave_in_buf->upload(roots_bytes, level, enzo::target::FieldGroupIndex::kCount);

      // Lay out 128B-aligned output/scratch slices (out_cnt + q_all downloaded;
      // sig_all + d2_all device-only) and launch 1-warp subtree completion.
      const std::size_t off_q = enzo::staging::align128(static_cast<std::size_t>(nb) * sizeof(int));
      const std::size_t dl_bytes = off_q + static_cast<std::size_t>(nb) *
                                               static_cast<std::size_t>(kMaxGpuSubtreeNodes) *
                                               sizeof(GpuSubtreeNode);
      const std::size_t off_sig = enzo::staging::align128(dl_bytes);
      const std::size_t off_d2 = enzo::staging::align128(
          off_sig + static_cast<std::size_t>(nb) * static_cast<std::size_t>(kMaxGpuSubtreeSigInts) *
                        sizeof(int));
      const std::size_t tot_out_bytes = enzo::staging::align128(
          off_d2 + static_cast<std::size_t>(nb) * static_cast<std::size_t>(kMaxGpuSubtreeAxisDim) *
                       sizeof(int));
      if (tot_out_bytes > wave_sig_cap) {
        wave_sig_cap = std::max(tot_out_bytes, wave_sig_cap * 2u);
        wave_sig_buf.emplace(wave_sig_cap);
      }

      const auto *d_roots = reinterpret_cast<const GpuSubtreeNode *>(
          enzo::target::unified_memory_compiled() ? wave_in_buf->host() : wave_in_buf->device());
      std::uint8_t *d_out_base =
          enzo::target::unified_memory_compiled() ? wave_sig_buf->host() : wave_sig_buf->device();
      complete_proto_subtrees_device(
          d_act, d_roots, nb, prm, reinterpret_cast<GpuSubtreeNode *>(d_out_base + off_q),
          reinterpret_cast<int *>(d_out_base + off_sig),
          reinterpret_cast<int *>(d_out_base + off_d2), reinterpret_cast<int *>(d_out_base));
      wave_sig_buf->download_slice(0, dl_bytes, level, enzo::target::FieldGroupIndex::kCount);

      // Commit completed leaf sets into the split tree; requeue overflowed boxes
      // (lcnt < 0) and pause the subtree fast path for one wave so they split on host.
      const auto *h_out_cnt = reinterpret_cast<const int *>(wave_sig_buf->host());
      const auto *h_q_all = reinterpret_cast<const GpuSubtreeNode *>(wave_sig_buf->host() + off_q);
      next_frontier.clear();
      for (int bi = 0; bi < nb; ++bi) {
        const int nid = frontier[static_cast<std::size_t>(bi)];
        const int lcnt = h_out_cnt[bi];
        if (lcnt < 0) {
          next_frontier.push_back(nid);
          continue;
        }
        const GpuSubtreeNode *q_leaves =
            h_q_all + static_cast<std::size_t>(bi) * static_cast<std::size_t>(kMaxGpuSubtreeNodes);
        if (lcnt == 1) {
          nodes[static_cast<std::size_t>(nid)] = to_host_leaf(q_leaves[0]);
        } else {
          HostSplitNode &un = nodes[static_cast<std::size_t>(nid)];
          un.first_child = static_cast<int>(child_ids.size());
          un.num_children = lcnt;
          for (int li = 0; li < lcnt; ++li) {
            const int cid = static_cast<int>(nodes.size());
            nodes.push_back(to_host_leaf(q_leaves[li]));
            child_ids.push_back(cid);
          }
        }
      }
      if (next_frontier.empty()) {
        break;
      }
      allow_gpu_subtree = false;
      frontier.swap(next_frontier);
      continue;
    }
    allow_gpu_subtree = true;

    // Multi-team wave-BFS path: build per-box descriptors, assign ~1 team per
    // 16,384 cells (capped at 256 teams), and track whether d_sigs needs zeroing.
    h_boxes.resize(static_cast<std::size_t>(nb));
    h_team_offs.resize(static_cast<std::size_t>(nb) + 1u);
    h_team_offs[0] = 0;

    int total_sig_ints = 0;
    bool need_zero_sigs = false;
    for (int bi = 0; bi < nb; ++bi) {
      const HostSplitNode &u =
          nodes[static_cast<std::size_t>(frontier[static_cast<std::size_t>(bi)])];
      const FlagGridDesc &gd =
          h_grids[static_cast<std::size_t>(flagged_idx[static_cast<std::size_t>(u.parent_k)])];
      GpuProtoBoxDesc &bd = h_boxes[static_cast<std::size_t>(bi)];
      bd.act_off = gd.act_off;
      bd.p_nx = gd.nx;
      bd.p_aplane = gd.aplane;
      bd.lo0 = u.lo[0];
      bd.lo1 = u.lo[1];
      bd.lo2 = u.lo[2];
      bd.dim0 = u.dim[0];
      bd.dim1 = u.dim[1];
      bd.dim2 = u.dim[2];
      bd.sig_off0 = total_sig_ints;
      total_sig_ints += bd.dim0;
      bd.sig_off1 = total_sig_ints;
      total_sig_ints += bd.dim1;
      bd.sig_off2 = total_sig_ints;
      total_sig_ints += bd.dim2;

      // Size team count (~1 per 16,384 cells, capped at 256) and track signature zeroing.
      const int n_rows = bd.dim1 * bd.dim2;
      const std::int64_t vol =
          static_cast<std::int64_t>(bd.dim0) * static_cast<std::int64_t>(n_rows);
      int nt = 1;
      if (vol > 16384 && n_rows > 1) {
        const int want = static_cast<int>((vol + 16383) / 16384);
        nt = std::min(n_rows, std::min(want, 256));
      }
      bd.num_teams = nt;
      if (nt > 1 || (bd.dim0 + bd.dim1 + bd.dim2) > kMaxTeamSigInts) {
        need_zero_sigs = true;
      }
      h_team_offs[static_cast<std::size_t>(bi) + 1u] =
          h_team_offs[static_cast<std::size_t>(bi)] + nt;
    }

    // Stage box descriptors + team prefix offsets in wave_in_buf, zero d_sigs
    // when multi-team/large boxes use atomic adds, project on GPU, and download 1D sigs.
    const int total_teams = h_team_offs.back();
    const std::size_t bytes_boxes = static_cast<std::size_t>(nb) * sizeof(GpuProtoBoxDesc);
    const std::size_t off_toffs = enzo::staging::align128(bytes_boxes);
    const std::size_t bytes_toffs = (static_cast<std::size_t>(nb) + 1u) * sizeof(std::int32_t);
    const std::size_t in_bytes = enzo::staging::align128(off_toffs + bytes_toffs);
    if (in_bytes > wave_in_cap) {
      wave_in_cap = std::max(in_bytes, wave_in_cap * 2u);
      wave_in_buf.emplace(wave_in_cap);
    }
    std::memcpy(wave_in_buf->host(), h_boxes.data(), bytes_boxes);
    std::memcpy(wave_in_buf->host() + off_toffs, h_team_offs.data(), bytes_toffs);
    wave_in_buf->upload(in_bytes, level, enzo::target::FieldGroupIndex::kCount);

    const std::size_t sig_bytes =
        static_cast<std::size_t>(std::max(1, total_sig_ints)) * sizeof(int);
    const std::size_t aligned_sig_bytes = enzo::staging::align128(sig_bytes);
    if (aligned_sig_bytes > wave_sig_cap) {
      wave_sig_cap = std::max(aligned_sig_bytes, wave_sig_cap * 2u);
      wave_sig_buf.emplace(wave_sig_cap);
    }
    std::uint8_t *d_in_base =
        enzo::target::unified_memory_compiled() ? wave_in_buf->host() : wave_in_buf->device();
    int *d_sigs = reinterpret_cast<int *>(
        enzo::target::unified_memory_compiled() ? wave_sig_buf->host() : wave_sig_buf->device());
    if (need_zero_sigs) {
      if (enzo::target::unified_memory_compiled()) {
        std::memset(d_sigs, 0, sig_bytes);
      } else {
        enzo::device_pool::zero_device_slab(d_sigs, sig_bytes);
      }
    }
    compute_proto_box_signatures_device(
        d_act, reinterpret_cast<const GpuProtoBoxDesc *>(d_in_base),
        reinterpret_cast<const std::int32_t *>(d_in_base + off_toffs), nb, total_teams, d_sigs);
    wave_sig_buf->download_slice(0, sig_bytes, level, enzo::target::FieldGroupIndex::kCount);
    const int *h_sigs = reinterpret_cast<const int *>(wave_sig_buf->host());

    // Apply Berger-Rigoutsos shrink/accept/split on host from downloaded 1D
    // signatures and enqueue child boxes into next_frontier.
    next_frontier.clear();
    for (int bi = 0; bi < nb; ++bi) {
      const int nid = frontier[static_cast<std::size_t>(bi)];
      HostSplitNode u = nodes[static_cast<std::size_t>(nid)];
      const GpuProtoBoxDesc &bd = h_boxes[static_cast<std::size_t>(bi)];
      const int *sig_ptr[3] = {h_sigs + bd.sig_off0, h_sigs + bd.sig_off1, h_sigs + bd.sig_off2};
      const int status = shrink_and_check_acceptable(u, sig_ptr, prm);
      if (status < 0) {
        ENZO_FAIL("No flagged cells in ProtoSubgrid!");
      }
      if (status > 0) {
        nodes[static_cast<std::size_t>(nid)] = u;
        continue;
      }

      const int max_dim = std::max({u.dim[0], u.dim[1], u.dim[2]});
      if (static_cast<int>(d2_buf.size()) < max_dim) {
        d2_buf.resize(static_cast<std::size_t>(max_dim));
      }
      if (static_cast<int>(zr_s.size()) < max_dim) {
        zr_s.resize(static_cast<std::size_t>(max_dim));
        zr_e.resize(static_cast<std::size_t>(max_dim));
      }
      // Compute zero-crossing / inflection split and push resulting child nodes.
      int split_dim = -1;
      int n_zr = 0;
      if (!compute_br_split_decision(u, sig_ptr, prm, d2_buf.data(), max_dim, split_dim,
                                     zr_s.data(), zr_e.data(), max_dim, n_zr)) {
        ENZO_FAIL("Error in IdentifyNewSubgridsBySignature.");
      }
      u.first_child = static_cast<int>(child_ids.size());
      u.num_children = n_zr;
      nodes[static_cast<std::size_t>(nid)] = u;
      for (int j = 0; j < n_zr; ++j) {
        HostSplitNode ch = make_split_child(u, split_dim, zr_s[j], zr_e[j]);
        ch.first_child = -1;
        ch.num_children = 0;
        const int cid = static_cast<int>(nodes.size());
        nodes.push_back(ch);
        child_ids.push_back(cid);
        next_frontier.push_back(cid);
      }
    }
    frontier.swap(next_frontier);
  }

  // Step 3: Materialize child HierarchyEntry + grid objects in parallel.
  create_subgrids_from_tree(nodes, child_ids, flagged_idx, local_entries, d_act, h_grids, plan,
                            level);
}

}  // namespace enzo::amr::subgrid_detail
