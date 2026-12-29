/***********************************************************************
/
/  SINGLE-SOURCE CPU/GPU WAVE-BFS & 1-WARP SUBTREE BERGER-RIGOUTSOS KERNELS
/
/  PURPOSE:
/    Pure-POD descriptors and single-source device helpers shared
/    verbatim between:
/      - `FindSubgridsSubtreeDevice.C` (OpenMP offload / CPU fallback)
/      - `graph/EnzoGraphKernels_SBC_Impl.h` (direct async CUDA kernels)
/
************************************************************************/

#ifndef ENZO_GRAPH_RH_SUBTREE_DEVICE_KERNELS_H_
#define ENZO_GRAPH_RH_SUBTREE_DEVICE_KERNELS_H_

#if !defined(ENZO_GPU_GRAPH_DEVICE)
#include <cstddef>
#include <cstdint>
#endif

#include "EnzoDeviceIntrinsics.h"
#include "EnzoTarget.h"
#include "EnzoTypes.h"

namespace enzo::rh_dev {

ENZO_BEGIN_DECLARE_TARGET

inline constexpr int kMaxTeamSigInts = 1536;
inline constexpr int kMaxGpuSubtreeSigInts = 128;
inline constexpr int kMaxGpuSubtreeAxisDim = 64;
inline constexpr int kMaxGpuSubtreeNodes = 16;

struct GpuProtoBoxDesc {
  std::size_t act_off = 0;
  int p_nx = 1;
  int p_aplane = 1;
  int lo0 = 0, lo1 = 0, lo2 = 0;
  int dim0 = 1, dim1 = 1, dim2 = 1;
  int sig_off0 = 0, sig_off1 = 0, sig_off2 = 0;
  int num_teams = 1;
};

struct GpuSubtreeNode {
  std::size_t act_off = 0;
  int p_nx = 1;
  int p_aplane = 1;
  int parent_k = 0;
  int lo[3] = {0, 0, 0};
  int dim[3] = {1, 1, 1};
  int start_idx[3] = {0, 0, 0};
  int end_idx[3] = {0, 0, 0};
  Coord left[3] = {Coord(0), Coord(0), Coord(0)};
  Coord right[3] = {Coord(0), Coord(0), Coord(0)};
};

struct GpuSubtreeParams {
  Real min_edge_cubed = Real(1);
  Real min_efficiency = Real(0.2);
  Real critical_grid_ratio = Real(3.0);
  int half_max_dir = 1024;
  int max_subgrid_size = 2000;
  int num_procs = 1;
  int min_subgrid_edge = 4;
};

ENZO_HD inline int rh_min_i32(int a, int b) noexcept {
  return (a < b) ? a : b;
}

ENZO_HD inline int rh_abs_i32(int x) noexcept {
  return (x < 0) ? -x : x;
}

ENZO_HD inline int rh_popcount_u32(std::uint32_t mask) noexcept {
#if defined(__CUDA_ARCH__)
  return static_cast<int>(__popc(mask));
#elif defined(__GNUC__) || defined(__clang__)
  return __builtin_popcount(mask);
#else
  int c = 0;
  while (mask != 0u) {
    mask &= (mask - 1u);
    ++c;
  }
  return c;
#endif
}

// Accumulates axis-projected flagged counts for one team's row slice of a
// ProtoSubgrid box, using warp butterfly reductions on NVPTX to minimize
// shared-memory atomic traffic on Y/Z signature arrays.
ENZO_HD inline void proto_box_sig_thread_accumulate(int tid, int nthr, const std::uint8_t *d_act,
                                                    const GpuProtoBoxDesc &bd, int local_team,
                                                    int *sx, int *sy, int *sz) noexcept {
  const int n_rows = bd.dim1 * bd.dim2;
  const int row_beg =
      static_cast<int>((static_cast<std::int64_t>(n_rows) * local_team) / bd.num_teams);
  const int row_end =
      static_cast<int>((static_cast<std::int64_t>(n_rows) * (local_team + 1)) / bd.num_teams);
  const std::uint8_t *const act_base = d_act + bd.act_off + static_cast<std::size_t>(bd.lo0);
#if defined(__NVPTX__) || defined(__CUDA_ARCH__)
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
        enzo::device::atomic_fetch_add_i32(&sx[dx], 1);
      }
    }
    row_sum = enzo::device::warp_reduce_sum_i32(row_sum);
    if (lane == 0 && row_sum > 0) {
      enzo::device::atomic_fetch_add_i32(&sy[dy], row_sum);
      enzo::device::atomic_fetch_add_i32(&sz[dz], row_sum);
    }
  }
#else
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
        enzo::device::atomic_fetch_add_i32(&sx[dx], 1);
      }
    }
    if (row_sum > 0) {
      enzo::device::atomic_fetch_add_i32(&sy[dy], row_sum);
      enzo::device::atomic_fetch_add_i32(&sz[dz], row_sum);
    }
  }
#endif
}

// Writes per-team shared-memory signatures into global `d_sigs` (atomic when multi-team).
ENZO_HD inline void proto_box_sig_thread_flush(int tid, int nthr, const GpuProtoBoxDesc &bd,
                                               const int *sx, const int *sy, const int *sz,
                                               int *d_sigs) noexcept {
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
    for (int t = tid; t < bd.dim0; t += nthr) {
      const int v = sx[t];
      if (v != 0) {
        enzo::device::atomic_fetch_add_i32(&d_sigs[bd.sig_off0 + t], v);
      }
    }
    for (int t = tid; t < bd.dim1; t += nthr) {
      const int v = sy[t];
      if (v != 0) {
        enzo::device::atomic_fetch_add_i32(&d_sigs[bd.sig_off1 + t], v);
      }
    }
    for (int t = tid; t < bd.dim2; t += nthr) {
      const int v = sz[t];
      if (v != 0) {
        enzo::device::atomic_fetch_add_i32(&d_sigs[bd.sig_off2 + t], v);
      }
    }
  }
}

// Shared ShrinkToMinimumSize + AcceptableSubgrid test for any box node carrying
// `dim[3]`, `lo[3]`, `start_idx[3]`, `end_idx[3]`, `left[3]`, `right[3]`.
// Returns: 1 = acceptable leaf, 0 = needs split, -1 = empty/invalid.
template <typename NodeT>
ENZO_HD inline int shrink_and_check_acceptable(NodeT &u, const int *sig_ptr[3],
                                               const GpuSubtreeParams &prm) noexcept {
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
  if (move_flag) {
    for (int d = 0; d < 3; ++d) {
      const int new_dim = end_new[d] - start_new[d] + 1;
      const Coord cw = (u.right[d] - u.left[d]) / static_cast<Coord>(u.dim[d]);
      u.dim[d] = new_dim;
      u.left[d] = u.left[d] + static_cast<Coord>(start_new[d] - u.start_idx[d]) * cw;
      u.right[d] = u.left[d] + static_cast<Coord>(u.dim[d]) * cw;
      sig_ptr[d] += first_nz[d];
      u.lo[d] += first_nz[d];
      u.start_idx[d] = start_new[d];
      u.end_idx[d] = end_new[d];
    }
  }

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
  if (size > prm.max_subgrid_size && prm.num_procs > 1) {
    return 0;
  }
  return (efficiency > prm.min_efficiency) ? 1 : 0;
}

template <typename NodeT>
ENZO_HD inline NodeT make_split_child(const NodeT &src, int sdim, int gstart, int gend) noexcept {
  NodeT ch = src;
  const Coord cw = (src.right[sdim] - src.left[sdim]) / static_cast<Coord>(src.dim[sdim]);
  ch.dim[sdim] = gend - gstart + 1;
  ch.left[sdim] = src.left[sdim] + static_cast<Coord>(gstart - src.start_idx[sdim]) * cw;
  ch.right[sdim] = ch.left[sdim] + static_cast<Coord>(ch.dim[sdim]) * cw;
  ch.lo[sdim] = src.lo[sdim] + (gstart - src.start_idx[sdim]);
  ch.start_idx[sdim] = gstart;
  ch.end_idx[sdim] = gend;
  return ch;
}

// Berger & Rigoutsos (1991) signature splitting decision matching Enzo's serial rules.
template <typename NodeT>
ENZO_HD inline int compute_br_split_decision(const NodeT &u, const int *sig_ptr[3],
                                             const GpuSubtreeParams &prm, int *d2_scratch,
                                             int d2_capacity, int &split_dim_out, int *zr_s_out,
                                             int *zr_e_out, int max_zr, int &n_zr_out) noexcept {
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
    s1 = rh_min_i32(e0 + 1, u.end_idx[dim_long]);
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
      s1 = rh_min_i32(e0 + 1, e1);
    } else {
      const int *sd = sig_ptr[dim];
      for (int i = 1; i < u.dim[dim] - 1; ++i) {
        d2_scratch[i] = sd[i - 1] - 2 * sd[i] + sd[i + 1];
      }
      for (int i = 1; i < u.dim[dim] - 2; ++i) {
        const int a = d2_scratch[i];
        const int b = d2_scratch[i + 1];
        if (static_cast<std::int64_t>(a) * static_cast<std::int64_t>(b) <= 0) {
          const int strength = rh_abs_i32(a - b);
          if (strength > zc_strength ||
              (strength == zc_strength && rh_abs_i32(center - i) < rh_abs_i32(center - zc_pos))) {
            zc_strength = strength;
            zc_pos = i;
          }
        }
      }
      e0 = s0 + zc_pos;
      s1 = s0 + zc_pos + 1;
    }
    const int min_new_w = rh_min_i32(e0 - s0, e1 - s1);
    if (zc_strength > -1 && min_new_w > prm.min_subgrid_edge) {
      strongest_dim = dim;
    }
    if (strongest_dim < 0 &&
        static_cast<Real>(u.dim[dim_long]) / static_cast<Real>(u.dim[dim_short]) > Real(0.0)) {
      strongest_dim = dim_long;
      const int c2 = (u.dim[dim_long] - 1) / 2;
      s0 = u.start_idx[dim_long];
      e0 = s0 + c2;
      s1 = rh_min_i32(e0 + 1, u.end_idx[dim_long]);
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

ENZO_HD inline int gpu_subtree_split_step(GpuSubtreeNode *q_base, int qi, int &q_size,
                                          int &overflow, const int *s_sig, int *d2_scratch,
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

ENZO_HD inline void gpu_subtree_warp_spmd_body(int gtid, int num_boxes, const std::uint8_t *d_act,
                                               const GpuSubtreeNode *d_roots, GpuSubtreeParams prm,
                                               GpuSubtreeNode *d_q_all, int *d_sig_all,
                                               int *d_d2_all, int *d_out_cnt) noexcept {
#if defined(__NVPTX__) || defined(__CUDA_ARCH__)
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
      for (int t = lane; t < sig_len; t += 32) {
        my_sig[t] = 0;
      }
      enzo::device::warp_sync();

      int *const sx = my_sig;
      int *const sy = my_sig + dim0;
      int *const sz = my_sig + dim0 + dim1;
      const std::uint8_t *const act_base =
          d_act + cur.act_off + static_cast<std::size_t>(cur.lo[0]);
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
            y_acc += rh_popcount_u32(mask);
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

}  // namespace enzo::rh_dev

#endif  // ENZO_GRAPH_RH_SUBTREE_DEVICE_KERNELS_H_
