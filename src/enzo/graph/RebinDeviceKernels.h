/***********************************************************************
/
/  SINGLE-SOURCE CPU/GPU PARTICLE REBINNING & MORTON RADIX SORT KERNELS
/
/  PURPOSE:
/    Pure-POD descriptors and single-source device helpers shared
/    verbatim between:
/      - `particles/RankParticleRebin.h` / `RankParticleRebinInternal.h`
/      - `particles/RankParticleRebinDevice.C` (OpenMP offload fallback)
/      - `graph/EnzoGraphKernels_SBC_Impl.h` (direct async CUDA kernels)
/
************************************************************************/

#ifndef ENZO_GRAPH_REBIN_DEVICE_KERNELS_H_
#define ENZO_GRAPH_REBIN_DEVICE_KERNELS_H_

#if !defined(ENZO_GPU_GRAPH_DEVICE)
#include <cmath>
#include <cstddef>
#include <cstdint>
#endif

#include "EnzoDeviceIntrinsics.h"
#include "EnzoTarget.h"
#include "EnzoTypes.h"
#include "particles/EnzoMorton3D.h"

namespace enzo::rebin_dev {

ENZO_BEGIN_DECLARE_TARGET

inline constexpr int kMaxHierarchyDepth = 50;
inline constexpr int kStayedStripes = 64;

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
  int child_bin_off;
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

struct DeviceLocatorHeaderPOD {
  Coord dom_left[3];
  Coord dom_right[3];
  Coord dom_width[3];
  Coord inv_dom_width[3];
  int top_dims[3];
  int l0_layout[3];
  int l0_start_off[3];
  int chain_dims[3];
  int periodic_axis[3];
  int ndim;
  int min_level;
  int num_grids;
  int base_level_begin;
  int base_level_end;
  int old_first_grid;
  int num_old_grids;
  int use_l0_grid_map;
  int do_morton_sort;
};

struct MedSortGridDescPOD {
  int gbeg;
  int gcnt;
  int pair_off;
};

struct BigSortGridDescPOD {
  int gbeg;
  int gcnt;
  int pair_off;
  int warp_beg;
  int warp_cnt;
  int chunk_m;
  int max_shift;
};

struct RebinClassifyArgs {
  const DeviceLocatorHeaderPOD *d_hdr;
  const LocatorGridPOD *d_grids;
  const LocatorChildBoxPOD *d_cb;
  const int *d_cbo;
  const int *d_cbi;
  const OldGridMapPOD *d_old;
  const int *d_l0s;
  const int *d_l0m;
  const int *d_co;
  const int *d_cg;
  const Real *d_mt;
  Coord *d_px;
  Coord *d_py;
  Coord *d_pz;
  const int *d_og;
  const std::int8_t *d_ol;
  int *d_dst;
  std::uint32_t *d_mk;
  Real *d_ms;
  int *d_sgc;
  int n_cls_blocks;
  int n_suf;
  int sb;
  int do_dev_sg_tally;
  int do_dev_stayed;
  int sg_beg_dev;
  int sg_end_dev;
  int stayed_off_dev;
};

struct RebinInplaceCollapseArgs {
  const DeviceLocatorHeaderPOD *d_hdr;
  const LocatorGridPOD *d_grids;
  const LocatorChildBoxPOD *d_cb;
  const int *d_cbo;
  const int *d_cbi;
  const OldGridMapPOD *d_old;
  const int *d_l0s;
  const int *d_l0m;
  const int *d_co;
  const int *d_cg;
  const Real *d_mt;
  Coord *d_px;
  Coord *d_py;
  Coord *d_pz;
  Real *d_mass;
  int *d_og;
  std::int8_t *d_ol;
  int *d_sgc;
  int n_cls_blocks;
  int n_suf;
  int sb;
  int prefix_grids;
  int min_level_val;
  int num_base_grids;
  int do_dev_stayed;
  int stayed_off_dev;
};

ENZO_HD inline int rebin_popc(std::uint32_t mask) noexcept {
  return enzo::device::popcount_u32(mask);
}

ENZO_HD inline int rebin_ctz(std::uint32_t mask) noexcept {
  return enzo::device::ctz_u32(mask);
}

ENZO_HD inline Coord rebin_floor(Coord x) noexcept {
  return std::floor(x);
}

ENZO_HD inline Coord rebin_max_coord() noexcept {
  if constexpr (sizeof(Coord) == 4) {
    return Coord(3.4028234e38f);
  } else {
    return Coord(1.7976931348623157e308);
  }
}

ENZO_HD inline int clamp_int(int v, int lo, int hi) noexcept {
  return (v < lo) ? lo : ((v > hi) ? hi : v);
}

ENZO_HD inline int lower_bound_starts(const int *starts, int val, int layout_n) noexcept {
  if (layout_n <= 1) {
    return 0;
  }
  int lo = 0;
  int hi = layout_n - 1;
  while (lo < hi) {
    const int mid = (lo + hi + 1) / 2;
    if (starts[mid] <= val) {
      lo = mid;
    } else {
      hi = mid - 1;
    }
  }
  return lo;
}

ENZO_HD inline std::uint32_t compute_grid_morton30(const Coord pos[3], const LocatorGridPOD &g,
                                                   int ndim) noexcept {
  std::uint32_t ic[3] = {0u, 0u, 0u};
  for (int d = 0; d < 3 && d < ndim; ++d) {
    const int adim = (g.active_dims[d] > 0) ? g.active_dims[d] : 1;
    const Real rel = static_cast<Real>(pos[d] - g.left_edge[d]) * g.inv_dx_real[d];
    int idx = 0;
    if (adim <= 1024) {
      idx = clamp_int(static_cast<int>(rel), 0, adim - 1);
    } else {
      const Real scaled = (rel * Real(1024.0)) / static_cast<Real>(adim);
      idx = clamp_int(static_cast<int>(scaled), 0, 1023);
    }
    ic[d] = static_cast<std::uint32_t>(idx);
  }
  return enzo::particles::encode_morton30_xyz_lsb(ic[0], ic[1], ic[2]);
}

ENZO_HD inline bool point_in_grid_box(const Coord pos[3], const LocatorGridPOD &g,
                                      const Coord dom_right[3], int ndim) noexcept {
  for (int d = 0; d < 3 && d < ndim; ++d) {
    if (pos[d] < g.left_edge[d] || pos[d] > g.right_edge[d]) {
      return false;
    }
    if (pos[d] == g.right_edge[d] && g.right_edge[d] < dom_right[d]) {
      return false;
    }
  }
  return true;
}

ENZO_HD inline int find_covering_child(const Coord pos[3], const LocatorGridPOD &par,
                                       const LocatorChildBoxPOD *child_boxes,
                                       const int *child_bin_offsets, const int *child_bin_indices,
                                       int ndim) noexcept {
  if (par.child_end <= par.child_begin) {
    return -1;
  }
  int cell_idx[3] = {0, 0, 0};
  for (int d = 0; d < 3 && d < ndim; ++d) {
    const int raw = static_cast<int>((pos[d] - par.cell_left0[d]) * par.inv_cw[d]);
    cell_idx[d] = clamp_int(raw, par.start_index[d], par.end_index[d]);
  }
  if (par.child_bin_off >= 0 && child_bin_offsets != nullptr && child_bin_indices != nullptr) {
    int bc[3] = {0, 0, 0};
    for (int d = 0; d < 3 && d < ndim; ++d) {
      const int c_rel = cell_idx[d] - par.start_index[d];
      const int ad = (par.active_dims[d] > 0) ? par.active_dims[d] : 1;
      bc[d] = clamp_int((c_rel * par.child_bin_dims[d]) / ad, 0, par.child_bin_dims[d] - 1);
    }
    const int bin = bc[0] + par.child_bin_dims[0] * (bc[1] + par.child_bin_dims[1] * bc[2]);
    const int kb = child_bin_offsets[par.child_bin_off + bin];
    const int ke = child_bin_offsets[par.child_bin_off + bin + 1];
    for (int k = kb; k < ke; ++k) {
      const LocatorChildBoxPOD &cb = child_boxes[child_bin_indices[k]];
      bool inside = true;
      for (int d = 0; d < 3 && d < ndim; ++d) {
        if (cell_idx[d] < cb.si[d] || cell_idx[d] > cb.ei[d]) {
          inside = false;
          break;
        }
      }
      if (inside) {
        return cb.child_loc_idx;
      }
    }
    return -1;
  }
  for (int bi = par.child_end - 1; bi >= par.child_begin; --bi) {
    const LocatorChildBoxPOD &cb = child_boxes[bi];
    bool inside = true;
    for (int d = 0; d < 3 && d < ndim; ++d) {
      if (cell_idx[d] < cb.si[d] || cell_idx[d] > cb.ei[d]) {
        inside = false;
        break;
      }
    }
    if (inside) {
      return cb.child_loc_idx;
    }
  }
  return -1;
}

[[gnu::always_inline]] ENZO_HD inline int classify_single_particle_scalar(
    int s, int suffix_begin, const DeviceLocatorHeaderPOD &hdr, const LocatorGridPOD *grids,
    const LocatorChildBoxPOD *child_boxes, const int *child_bin_offsets,
    const int *child_bin_indices, const OldGridMapPOD *old_map, const int *l0_starts,
    const int *l0_grid_map, const int *chain_offsets, const int *chain_grids,
    const Real *level_mass_table, Coord *px, Coord *py, Coord *pz, const int *old_gidx_arr,
    const std::int8_t *old_lvl_arr, int &dst_loc_out, Real &mscale_out,
    std::uint32_t *morton_scalar_out) noexcept {
  const int p = suffix_begin + s;
  const int ndim = hdr.ndim;

  Coord raw_pos[3] = {px[p], (ndim > 1 && py != nullptr) ? py[p] : Coord(0),
                      (ndim > 2 && pz != nullptr) ? pz[p] : Coord(0)};
  Coord pos[3] = {raw_pos[0], raw_pos[1], raw_pos[2]};
  bool did_wrap = false;
  for (int d = 0; d < 3 && d < ndim; ++d) {
    if (hdr.periodic_axis[d] == 0) {
      continue;
    }
    const Coord dl = hdr.dom_left[d];
    const Coord dr = hdr.dom_right[d];
    const Coord dw = hdr.dom_width[d];
    if (dw > Coord(0)) {
      if (pos[d] > dr) {
        pos[d] -= dw;
        if (pos[d] > dr) {
          pos[d] -= dw * rebin_floor((pos[d] - dl) * hdr.inv_dom_width[d]);
        }
        did_wrap = true;
      } else if (pos[d] < dl) {
        pos[d] += dw;
        if (pos[d] < dl) {
          pos[d] -= dw * rebin_floor((pos[d] - dl) * hdr.inv_dom_width[d]);
        }
        did_wrap = true;
      }
    }
  }

  const int old_gidx = old_gidx_arr[p];
  const int rel_old = old_gidx - hdr.old_first_grid;
  int exact_cur = -1;
  int anc_min_loc = -1;
  int old_lvl = static_cast<int>(old_lvl_arr[p]);
  if (rel_old >= 0 && rel_old < hdr.num_old_grids) {
    exact_cur = old_map[rel_old].exact_loc_idx;
    anc_min_loc = old_map[rel_old].min_level_loc_idx;
    if (old_map[rel_old].old_level >= 0) {
      old_lvl = old_map[rel_old].old_level;
    }
  }

  int dst_loc = -1;
  std::uint8_t stayed = 0;
  bool commit_wrapped_pos = (hdr.min_level == 0);

  if (exact_cur >= 0 && exact_cur < hdr.num_grids) {
    const LocatorGridPOD &cg = grids[exact_cur];
    if (point_in_grid_box(pos, cg, hdr.dom_right, ndim)) {
      commit_wrapped_pos = true;
      const int ch =
          find_covering_child(pos, cg, child_boxes, child_bin_offsets, child_bin_indices, ndim);
      if (ch < 0) {
        dst_loc = exact_cur;
        stayed = 1;
      } else {
        int cur = ch;
        while (true) {
          const int next_ch = find_covering_child(pos, grids[cur], child_boxes, child_bin_offsets,
                                                  child_bin_indices, ndim);
          if (next_ch < 0) {
            break;
          }
          cur = next_ch;
        }
        dst_loc = cur;
      }
    }
  }

  if (dst_loc < 0) {
    int base_loc = -1;
    bool in_base_box = false;
    if (anc_min_loc >= hdr.base_level_begin && anc_min_loc < hdr.base_level_end &&
        point_in_grid_box(pos, grids[anc_min_loc], hdr.dom_right, ndim)) {
      base_loc = anc_min_loc;
      in_base_box = true;
    } else if (hdr.use_l0_grid_map != 0 && hdr.min_level == 0) {
      int gp[3] = {0, 0, 0};
      for (int d = 0; d < 3 && d < ndim; ++d) {
        const int lay = hdr.l0_layout[d];
        if (lay > 1) {
          const int cidx = static_cast<int>(static_cast<Coord>(hdr.top_dims[d]) *
                                            (pos[d] - hdr.dom_left[d]) * hdr.inv_dom_width[d]);
          const int *st = l0_starts + hdr.l0_start_off[d];
          gp[d] = clamp_int(lower_bound_starts(st, cidx, lay), 0, lay - 1);
        }
      }
      const int flat = gp[0] + hdr.l0_layout[0] * (gp[1] + hdr.l0_layout[1] * gp[2]);
      base_loc = l0_grid_map[flat];
      in_base_box = (base_loc >= 0 && base_loc < hdr.num_grids) &&
                    point_in_grid_box(pos, grids[base_loc], hdr.dom_right, ndim);
    } else {
      int bc[3] = {0, 0, 0};
      for (int d = 0; d < 3 && d < ndim; ++d) {
        const int cd = hdr.chain_dims[d];
        if (cd > 1) {
          const Coord norm = (pos[d] - hdr.dom_left[d]) * hdr.inv_dom_width[d];
          bc[d] = clamp_int(static_cast<int>(norm * static_cast<Coord>(cd)), 0, cd - 1);
        }
      }
      const int bucket = bc[0] + hdr.chain_dims[0] * (bc[1] + hdr.chain_dims[1] * bc[2]);
      for (int ci = chain_offsets[bucket]; ci < chain_offsets[bucket + 1]; ++ci) {
        const int cand = chain_grids[ci];
        if (point_in_grid_box(pos, grids[cand], hdr.dom_right, ndim)) {
          base_loc = cand;
          in_base_box = true;
          break;
        }
      }
      if (base_loc < 0) {
        if (anc_min_loc >= hdr.base_level_begin && anc_min_loc < hdr.base_level_end) {
          base_loc = anc_min_loc;
        } else {
          const Coord *ref_p = (hdr.min_level > 0) ? raw_pos : pos;
          Coord best_d2 = rebin_max_coord();
          base_loc = hdr.base_level_begin;
          for (int cand = hdr.base_level_begin; cand < hdr.base_level_end; ++cand) {
            Coord d2 = Coord(0);
            for (int d = 0; d < 3 && d < ndim; ++d) {
              const Coord mid = Coord(0.5) * (grids[cand].left_edge[d] + grids[cand].right_edge[d]);
              const Coord diff = ref_p[d] - mid;
              d2 += diff * diff;
            }
            if (d2 < best_d2) {
              best_d2 = d2;
              base_loc = cand;
            }
          }
        }
      }
    }

    int cur = base_loc;
    if (in_base_box) {
      commit_wrapped_pos = true;
      while (cur >= 0) {
        const int next_ch = find_covering_child(pos, grids[cur], child_boxes, child_bin_offsets,
                                                child_bin_indices, ndim);
        if (next_ch < 0) {
          break;
        }
        cur = next_ch;
      }
    }
    dst_loc = cur;
    if (dst_loc == exact_cur) {
      stayed = 1;
    }
  }

  const Coord *eff_pos = raw_pos;
  if (did_wrap && commit_wrapped_pos) {
    px[p] = pos[0];
    if (ndim > 1 && py != nullptr) {
      py[p] = pos[1];
    }
    if (ndim > 2 && pz != nullptr) {
      pz[p] = pos[2];
    }
    eff_pos = pos;
  } else if (!did_wrap) {
    eff_pos = pos;
  }

  dst_loc_out = dst_loc;
  const int new_lvl = (dst_loc >= 0 && dst_loc < hdr.num_grids) ? grids[dst_loc].level : old_lvl;
  Real mscale = Real(1.0);
  if (old_lvl != new_lvl && old_lvl >= 0 && old_lvl < kMaxHierarchyDepth && new_lvl >= 0 &&
      new_lvl < kMaxHierarchyDepth) {
    mscale = level_mass_table[old_lvl * kMaxHierarchyDepth + new_lvl];
  }
  mscale_out = mscale;

  if (hdr.do_morton_sort != 0 && morton_scalar_out != nullptr && dst_loc >= 0 &&
      dst_loc < hdr.num_grids) {
    *morton_scalar_out = compute_grid_morton30(eff_pos, grids[dst_loc], ndim);
  }
  return static_cast<int>(stayed);
}

[[gnu::always_inline]] ENZO_HD inline int classify_single_particle_kernel(
    int s, int suffix_begin, const DeviceLocatorHeaderPOD &hdr, const LocatorGridPOD *grids,
    const LocatorChildBoxPOD *child_boxes, const int *child_bin_offsets,
    const int *child_bin_indices, const OldGridMapPOD *old_map, const int *l0_starts,
    const int *l0_grid_map, const int *chain_offsets, const int *chain_grids,
    const Real *level_mass_table, Coord *px, Coord *py, Coord *pz, const int *old_gidx_arr,
    const std::int8_t *old_lvl_arr, int *out_dst_loc, std::uint32_t *out_morton,
    Real *out_mass_scale, std::uint8_t *out_stayed) noexcept {
  int dl = -1;
  Real ms = Real(1.0);
  std::uint32_t *mk_ptr = (out_morton != nullptr) ? (out_morton + s) : nullptr;
  const int st = classify_single_particle_scalar(
      s, suffix_begin, hdr, grids, child_boxes, child_bin_offsets, child_bin_indices, old_map,
      l0_starts, l0_grid_map, chain_offsets, chain_grids, level_mass_table, px, py, pz,
      old_gidx_arr, old_lvl_arr, dl, ms, mk_ptr);
  out_dst_loc[s] = dl;
  out_mass_scale[s] = ms;
  if (out_stayed != nullptr) {
    out_stayed[s] = static_cast<std::uint8_t>(st);
  }
  return st;
}

#if defined(__NVPTX__) || defined(__CUDA_ARCH__)
[[gnu::always_inline]] ENZO_HD inline void radix10_exclusive_scan_warp(int lane,
                                                                       int *my_hist) noexcept {
  const int base = lane << 5;
  int sum32 = 0;
  for (int j = 0; j < 32; ++j) {
    const int c = my_hist[base + j];
    my_hist[base + j] = sum32;
    sum32 += c;
  }
  int pref = sum32;
  for (int d = 1; d < 32; d <<= 1) {
    const int n = enzo::device::warp_shfl_up_i32(0xFFFFFFFFu, pref, d);
    if (lane >= d) {
      pref += n;
    }
  }
  const int add = pref - sum32;
  if (add != 0) {
    for (int j = 0; j < 32; ++j) {
      my_hist[base + j] += add;
    }
  }
  enzo::device::warp_sync();
}
#endif

[[gnu::always_inline]] ENZO_HD inline void radix10_exclusive_scan_shared(int tid, int *s_hist,
                                                                         int *s_warp_sum) noexcept {
  if (tid < 32) {
    int sum32 = 0;
    const int base = tid << 5;
    for (int j = 0; j < 32; ++j) {
      const int c = s_hist[base + j];
      s_hist[base + j] = sum32;
      sum32 += c;
    }
    s_warp_sum[tid] = sum32;
  }
  enzo::device::team_barrier();
  if (tid == 0) {
    int acc = 0;
    for (int w = 0; w < 32; ++w) {
      const int c = s_warp_sum[w];
      s_warp_sum[w] = acc;
      acc += c;
    }
  }
  enzo::device::team_barrier();
  if (tid < 32) {
    const int base = tid << 5;
    const int add = s_warp_sum[tid];
    for (int j = 0; j < 32; ++j) {
      s_hist[base + j] += add;
    }
  }
  enzo::device::team_barrier();
}

// Team-per-grid exclusive column scan over warps and 1024 radix bins using shared
// scratch buffers `s_bkt_tot[1024]` and `s_warp_sum[32]`. Shared verbatim between
// OpenMP offload (`RankParticleRebinDevice.C`) and direct CUDA (`enzo_rebin_big_scan`).
[[gnu::always_inline]] ENZO_HD inline void rebin_big_scan_team_body(int bi, int tid, int num_big,
                                                                    int shift,
                                                                    const BigSortGridDescPOD *d_bd,
                                                                    int *d_rhist, int *s_bkt_tot,
                                                                    int *s_warp_sum) noexcept {
  if (bi >= num_big) {
    return;
  }
  const BigSortGridDescPOD bd = d_bd[bi];
  const int w_cnt = (shift <= bd.max_shift) ? bd.warp_cnt : 0;
  if (w_cnt <= 0) {
    return;
  }
  int *const g_hist = d_rhist + static_cast<std::size_t>(bd.warp_beg) * 1024u;
  for (int b = tid; b < 1024; b += 256) {
    int run = 0;
    for (int m = 0; m < w_cnt; ++m) {
      const int c = g_hist[m * 1024 + b];
      g_hist[m * 1024 + b] = run;
      run += c;
    }
    s_bkt_tot[b] = run;
  }
  enzo::device::team_barrier();
  radix10_exclusive_scan_shared(tid, s_bkt_tot, s_warp_sum);
  for (int b = tid; b < 1024; b += 256) {
    const int gbase = s_bkt_tot[b];
    for (int m = 0; m < w_cnt; ++m) {
      g_hist[m * 1024 + b] += gbase;
    }
  }
}

[[gnu::always_inline]] ENZO_HD inline void classify_warp_team_body(
    int blk, int tid, int n_cls_blocks, int n_suf, int sb, const DeviceLocatorHeaderPOD &hdr,
    const LocatorGridPOD *d_grids, const LocatorChildBoxPOD *d_cb, const int *d_cbo,
    const int *d_cbi, const OldGridMapPOD *d_old, const int *d_l0s, const int *d_l0m,
    const int *d_co, const int *d_cg, const Real *d_mt, Coord *d_px, Coord *d_py, Coord *d_pz,
    const int *d_og, const std::int8_t *d_ol, int *d_dst, std::uint32_t *d_mk, Real *d_ms,
    int *d_sgc, int do_dev_sg_tally, int do_dev_stayed, int sg_beg_dev, int sg_end_dev,
    int stayed_off_dev) noexcept {
#if defined(__NVPTX__) || defined(__CUDA_ARCH__)
  const int lane = enzo::device::warp_lane_id();
  const int warp_glob = blk * 8 + (tid >> 5);
  const int num_warps = n_cls_blocks * 8;
  int stayed_acc = 0;
  for (int wtile = warp_glob; wtile * 32 < n_suf; wtile += num_warps) {
    const int s = wtile * 32 + lane;
    int st = 0;
    int sg_rel = -1 - lane;
    if (s < n_suf) {
      st = classify_single_particle_kernel(s, sb, hdr, d_grids, d_cb, d_cbo, d_cbi, d_old, d_l0s,
                                           d_l0m, d_co, d_cg, d_mt, d_px, d_py, d_pz, d_og, d_ol,
                                           d_dst, d_mk, d_ms, nullptr);
      if (do_dev_sg_tally != 0) {
        const int dl = d_dst[s];
        if (dl >= sg_beg_dev && dl < sg_end_dev) {
          sg_rel = dl - sg_beg_dev;
        }
      }
    }
    if (do_dev_sg_tally != 0) {
      const std::uint32_t peers = enzo::device::warp_match_any_i32(0xFFFFFFFFu, sg_rel);
      if (sg_rel >= 0 && rebin_popc(peers & ((1u << lane) - 1u)) == 0) {
        enzo::device::atomic_fetch_add_i32(&d_sgc[sg_rel], rebin_popc(peers));
      }
    }
    if (do_dev_stayed != 0) {
      const std::uint32_t smask = enzo::device::warp_ballot_nz(0xFFFFFFFFu, st);
      if (lane == 0 && smask != 0u) {
        stayed_acc += rebin_popc(smask);
      }
    }
  }
  if (do_dev_stayed != 0 && lane == 0 && stayed_acc > 0) {
    enzo::device::atomic_fetch_add_i32(&d_sgc[stayed_off_dev + (warp_glob & (kStayedStripes - 1))],
                                       stayed_acc);
  }
#else
  if (tid != 0) {
    return;
  }
  const int beg = static_cast<int>((static_cast<std::int64_t>(n_suf) * blk) / n_cls_blocks);
  const int end = static_cast<int>((static_cast<std::int64_t>(n_suf) * (blk + 1)) / n_cls_blocks);
  int stayed_acc = 0;
  for (int s = beg; s < end; ++s) {
    stayed_acc += classify_single_particle_kernel(s, sb, hdr, d_grids, d_cb, d_cbo, d_cbi, d_old,
                                                  d_l0s, d_l0m, d_co, d_cg, d_mt, d_px, d_py, d_pz,
                                                  d_og, d_ol, d_dst, d_mk, d_ms, nullptr);
    if (do_dev_sg_tally != 0) {
      const int dl = d_dst[s];
      if (dl >= sg_beg_dev && dl < sg_end_dev) {
        enzo::device::atomic_fetch_add_i32(&d_sgc[dl - sg_beg_dev], 1);
      }
    }
  }
  if (do_dev_stayed != 0 && stayed_acc > 0) {
    enzo::device::atomic_fetch_add_i32(&d_sgc[stayed_off_dev + (blk & (kStayedStripes - 1))],
                                       stayed_acc);
  }
#endif
}

[[gnu::always_inline]] ENZO_HD inline void inplace_collapse_warp_team_body(
    int blk, int tid, int n_cls_blocks, int n_suf, int sb, int prefix_grids, int min_level_val,
    int num_base_grids, const DeviceLocatorHeaderPOD &hdr, const LocatorGridPOD *d_grids,
    const LocatorChildBoxPOD *d_cb, const int *d_cbo, const int *d_cbi, const OldGridMapPOD *d_old,
    const int *d_l0s, const int *d_l0m, const int *d_co, const int *d_cg, const Real *d_mt,
    Coord *d_px, Coord *d_py, Coord *d_pz, Real *d_mass, int *d_og, std::int8_t *d_ol, int *d_sgc,
    int do_dev_stayed, int stayed_off_dev) noexcept {
#if defined(__NVPTX__) || defined(__CUDA_ARCH__)
  const int lane = enzo::device::warp_lane_id();
  const int warp_glob = blk * 8 + (tid >> 5);
  const int num_warps = n_cls_blocks * 8;
  int stayed_acc = 0;
  for (int wtile = warp_glob; wtile * 32 < n_suf; wtile += num_warps) {
    const int s = wtile * 32 + lane;
    int st = 0;
    int dl_match = -1 - lane;
    if (s < n_suf) {
      int dl = -1;
      Real mscale = Real(1);
      st = classify_single_particle_scalar(s, sb, hdr, d_grids, d_cb, d_cbo, d_cbi, d_old, d_l0s,
                                           d_l0m, d_co, d_cg, d_mt, d_px, d_py, d_pz, d_og, d_ol,
                                           dl, mscale, nullptr);
      const int p = sb + s;
      d_mass[p] *= mscale;
      if (dl >= 0 && dl < num_base_grids) {
        d_og[p] = prefix_grids + dl;
        d_ol[p] = static_cast<std::int8_t>(min_level_val);
        dl_match = dl;
      }
    }
    const std::uint32_t peers = enzo::device::warp_match_any_i32(0xFFFFFFFFu, dl_match);
    if (dl_match >= 0 && rebin_popc(peers & ((1u << lane) - 1u)) == 0) {
      enzo::device::atomic_fetch_add_i32(&d_sgc[dl_match], rebin_popc(peers));
    }
    if (do_dev_stayed != 0) {
      const std::uint32_t smask = enzo::device::warp_ballot_nz(0xFFFFFFFFu, st);
      if (lane == 0 && smask != 0u) {
        stayed_acc += rebin_popc(smask);
      }
    }
  }
  if (do_dev_stayed != 0 && lane == 0 && stayed_acc > 0) {
    enzo::device::atomic_fetch_add_i32(&d_sgc[stayed_off_dev + (warp_glob & (kStayedStripes - 1))],
                                       stayed_acc);
  }
#else
  if (tid != 0) {
    return;
  }
  const int beg = static_cast<int>((static_cast<std::int64_t>(n_suf) * blk) / n_cls_blocks);
  const int end = static_cast<int>((static_cast<std::int64_t>(n_suf) * (blk + 1)) / n_cls_blocks);
  int stayed_acc = 0;
  for (int s = beg; s < end; ++s) {
    int dl = -1;
    Real mscale = Real(1);
    stayed_acc += classify_single_particle_scalar(s, sb, hdr, d_grids, d_cb, d_cbo, d_cbi, d_old,
                                                  d_l0s, d_l0m, d_co, d_cg, d_mt, d_px, d_py, d_pz,
                                                  d_og, d_ol, dl, mscale, nullptr);
    const int p = sb + s;
    d_mass[p] *= mscale;
    if (dl >= 0 && dl < num_base_grids) {
      d_og[p] = prefix_grids + dl;
      d_ol[p] = static_cast<std::int8_t>(min_level_val);
      enzo::device::atomic_fetch_add_i32(&d_sgc[dl], 1);
    }
  }
  if (do_dev_stayed != 0 && stayed_acc > 0) {
    enzo::device::atomic_fetch_add_i32(&d_sgc[stayed_off_dev + (blk & (kStayedStripes - 1))],
                                       stayed_acc);
  }
#endif
}

[[gnu::always_inline]] ENZO_HD inline void rebin_hist_team_body(
    int blk, int tid, int beff, int n_in, int clen, int G, int check_remote, int my_proc,
    const int *d_dst, const int *d_gprocs, int *d_bhist, int *d_brem) noexcept {
#if defined(__NVPTX__) || defined(__CUDA_ARCH__)
  const int w = blk * 8 + (tid >> 5);
  const int lane = enzo::device::warp_lane_id();
  if (w >= beff) {
    return;
  }
  const int beg_w = w * clen;
  const int end_w = ((beg_w + clen) < n_in) ? (beg_w + clen) : n_in;
  int *const row_hist = d_bhist + static_cast<std::size_t>(w) * static_cast<std::size_t>(G);
  for (int g = lane; g < G; g += 32) {
    row_hist[g] = 0;
  }
  if (check_remote != 0 && lane == 0) {
    d_brem[w] = 0;
  }
  enzo::device::warp_sync();
  int rem_acc = 0;
  for (int base = beg_w; base < end_w; base += 32) {
    const int s = base + lane;
    int loc_dl = -1 - lane;
    int is_rem = 0;
    if (s < end_w) {
      const int dl = d_dst[s];
      if (dl >= 0 && dl < G) {
        if (check_remote != 0 && d_gprocs[dl] != my_proc) {
          is_rem = 1;
        } else {
          loc_dl = dl;
        }
      }
    }
    const std::uint32_t peers = enzo::device::warp_match_any_i32(0xFFFFFFFFu, loc_dl);
    if (loc_dl >= 0 && rebin_popc(peers & ((1u << lane) - 1u)) == 0) {
      row_hist[loc_dl] += rebin_popc(peers);
    }
    if (check_remote != 0) {
      const std::uint32_t rmask = enzo::device::warp_ballot_nz(0xFFFFFFFFu, is_rem);
      if (lane == 0 && rmask != 0u) {
        rem_acc += rebin_popc(rmask);
      }
    }
    enzo::device::warp_sync();
  }
  if (check_remote != 0 && lane == 0 && rem_acc > 0) {
    d_brem[w] = rem_acc;
  }
#else
  if (tid != 0) {
    return;
  }
  for (int lw = 0; lw < 8; ++lw) {
    const int w = blk * 8 + lw;
    if (w >= beff) {
      continue;
    }
    const int beg_w = w * clen;
    const int end_w = ((beg_w + clen) < n_in) ? (beg_w + clen) : n_in;
    int *const row_hist = d_bhist + static_cast<std::size_t>(w) * static_cast<std::size_t>(G);
    for (int g = 0; g < G; ++g) {
      row_hist[g] = 0;
    }
    if (check_remote != 0) {
      d_brem[w] = 0;
    }
    int rem_acc = 0;
    for (int s = beg_w; s < end_w; ++s) {
      const int dl = d_dst[s];
      if (dl >= 0 && dl < G) {
        if (check_remote != 0 && d_gprocs[dl] != my_proc) {
          ++rem_acc;
        } else {
          ++row_hist[dl];
        }
      }
    }
    if (check_remote != 0 && rem_acc > 0) {
      d_brem[w] = rem_acc;
    }
  }
#endif
}

[[gnu::always_inline]] ENZO_HD inline void rebin_col_scan_team_body(int tid, int G, int beff,
                                                                    int *d_bhist,
                                                                    int *d_gcnts) noexcept {
#if defined(__NVPTX__) || defined(__CUDA_ARCH__)
  for (int dl = tid; dl < G; dl += 256) {
    int run = 0;
    for (int b = 0; b < beff; ++b) {
      const std::size_t idx =
          static_cast<std::size_t>(b) * static_cast<std::size_t>(G) + static_cast<std::size_t>(dl);
      const int c = d_bhist[idx];
      d_bhist[idx] = run;
      run += c;
    }
    d_gcnts[dl] = run;
  }
#else
  if (tid != 0) {
    return;
  }
  for (int dl = 0; dl < G; ++dl) {
    int run = 0;
    for (int b = 0; b < beff; ++b) {
      const std::size_t idx =
          static_cast<std::size_t>(b) * static_cast<std::size_t>(G) + static_cast<std::size_t>(dl);
      const int c = d_bhist[idx];
      d_bhist[idx] = run;
      run += c;
    }
    d_gcnts[dl] = run;
  }
#endif
}

[[gnu::always_inline]] ENZO_HD inline void stage_a_scatter_team_body(
    int blk, int tid, int beff, int clen, int n_in, int G, int check_remote, int my_proc,
    const int *d_dst, const int *d_dlbase, const int *d_gprocs, int *d_bhist,
    int *d_stage_a) noexcept {
#if defined(__NVPTX__) || defined(__CUDA_ARCH__)
  const int w = blk * 8 + (tid >> 5);
  const int lane = enzo::device::warp_lane_id();
  if (w >= beff) {
    return;
  }
  const int beg_w = w * clen;
  const int end_w = ((beg_w + clen) < n_in) ? (beg_w + clen) : n_in;
  int *const row_hist = d_bhist + static_cast<std::size_t>(w) * static_cast<std::size_t>(G);
  for (int base = beg_w; base < end_w; base += 32) {
    const int s = base + lane;
    int my_dl = -1 - lane;
    if (s < end_w) {
      const int raw_dl = d_dst[s];
      if (raw_dl >= 0 && raw_dl < G &&
          !(check_remote != 0 && d_gprocs != nullptr && d_gprocs[raw_dl] != my_proc) &&
          d_dlbase[raw_dl] >= 0) {
        my_dl = raw_dl;
      }
    }
    const std::uint32_t peers = enzo::device::warp_match_any_i32(0xFFFFFFFFu, my_dl);
    const int rank_w = rebin_popc(peers & ((1u << lane) - 1u));
    const int leader = rebin_ctz(peers);
    int base_pos = 0;
    if (my_dl >= 0 && rank_w == 0) {
      const int cur = row_hist[my_dl];
      row_hist[my_dl] = cur + rebin_popc(peers);
      base_pos = d_dlbase[my_dl] + cur;
    }
    base_pos = enzo::device::warp_shfl_idx_i32(0xFFFFFFFFu, base_pos, leader);
    if (my_dl >= 0) {
      d_stage_a[base_pos + rank_w] = s;
    }
    enzo::device::warp_sync();
  }
#else
  if (tid != 0) {
    return;
  }
  for (int lw = 0; lw < 8; ++lw) {
    const int w = blk * 8 + lw;
    if (w >= beff) {
      continue;
    }
    const int beg_w = w * clen;
    const int end_w = ((beg_w + clen) < n_in) ? (beg_w + clen) : n_in;
    int *const row_hist = d_bhist + static_cast<std::size_t>(w) * static_cast<std::size_t>(G);
    for (int s = beg_w; s < end_w; ++s) {
      const int raw_dl = d_dst[s];
      if (raw_dl >= 0 && raw_dl < G &&
          !(check_remote != 0 && d_gprocs != nullptr && d_gprocs[raw_dl] != my_proc) &&
          d_dlbase[raw_dl] >= 0) {
        d_stage_a[d_dlbase[raw_dl] + (row_hist[raw_dl]++)] = s;
      }
    }
  }
#endif
}

[[gnu::always_inline]] ENZO_HD inline void med_radix_sort_spmd_body(
    int gtid, int num_med, const MedSortGridDescPOD *d_md, int *d_stage_a,
    const std::uint32_t *d_umk, std::uint64_t *d_pa_all, std::uint64_t *d_pb_all,
    int *d_mhist) noexcept {
#if defined(__NVPTX__) || defined(__CUDA_ARCH__)
  const int mi = gtid >> 5;
  const int lane = enzo::device::warp_lane_id();
  if (mi >= num_med) {
    return;
  }
  int *const my_hist = d_mhist + static_cast<std::size_t>(mi) * 1024u;
  const MedSortGridDescPOD md = d_md[mi];
  const int gbeg = md.gbeg;
  const int gcnt = md.gcnt;
  std::uint64_t *const p_buf_a = d_pa_all + static_cast<std::size_t>(md.pair_off);
  std::uint64_t *const p_buf_b = d_pb_all + static_cast<std::size_t>(md.pair_off);
  const std::uint32_t first_k = d_umk[d_stage_a[gbeg]];

  std::uint32_t local_or = 0u;
  for (int i = lane; i < gcnt; i += 32) {
    const int item = d_stage_a[gbeg + i];
    const std::uint32_t k = d_umk[item];
    local_or |= (k ^ first_k);
    p_buf_a[i] = (static_cast<std::uint64_t>(k) << 32) | static_cast<std::uint32_t>(item);
  }
  const std::uint32_t or_diff = enzo::device::warp_reduce_or_u32(local_or);
  if (or_diff == 0u) {
    return;
  }
  int pass_idx = 0;
  for (int shift = 0; shift < 30; shift += 10) {
    if (((or_diff >> shift) & 0x3FFu) == 0u) {
      continue;
    }
    const std::uint64_t *p_src = (pass_idx & 1) ? p_buf_b : p_buf_a;
    std::uint64_t *p_dst = (pass_idx & 1) ? p_buf_a : p_buf_b;
    for (int b = lane; b < 1024; b += 32) {
      my_hist[b] = 0;
    }
    enzo::device::warp_sync();

    const int sh32 = 32 + shift;
    for (int base = 0; base < gcnt; base += 32) {
      const int i = base + lane;
      const int bkt = (i < gcnt) ? static_cast<int>((p_src[i] >> sh32) & 0x3FFu) : (-1 - lane);
      const std::uint32_t peers = enzo::device::warp_match_any_i32(0xFFFFFFFFu, bkt);
      if (bkt >= 0 && rebin_popc(peers & ((1u << lane) - 1u)) == 0) {
        my_hist[bkt] += rebin_popc(peers);
      }
      enzo::device::warp_sync();
    }
    radix10_exclusive_scan_warp(lane, my_hist);
    for (int base = 0; base < gcnt; base += 32) {
      const int i = base + lane;
      std::uint64_t kv = 0u;
      int bkt = -1 - lane;
      if (i < gcnt) {
        kv = p_src[i];
        bkt = static_cast<int>((kv >> sh32) & 0x3FFu);
      }
      const std::uint32_t peers = enzo::device::warp_match_any_i32(0xFFFFFFFFu, bkt);
      const int rank_w = rebin_popc(peers & ((1u << lane) - 1u));
      const int leader = rebin_ctz(peers);
      int base_pos = 0;
      if (bkt >= 0 && rank_w == 0) {
        base_pos = my_hist[bkt];
        my_hist[bkt] = base_pos + rebin_popc(peers);
      }
      base_pos = enzo::device::warp_shfl_idx_i32(0xFFFFFFFFu, base_pos, leader);
      if (bkt >= 0) {
        p_dst[base_pos + rank_w] = kv;
      }
      enzo::device::warp_sync();
    }
    ++pass_idx;
  }
  const std::uint64_t *p_fin = (pass_idx & 1) ? p_buf_b : p_buf_a;
  for (int i = lane; i < gcnt; i += 32) {
    d_stage_a[gbeg + i] = static_cast<int>(static_cast<std::uint32_t>(p_fin[i]));
  }
#else
  const int blk = gtid >> 8;
  const int tid = gtid & 255;
  if (tid != 0) {
    return;
  }
  for (int lw = 0; lw < 8; ++lw) {
    const int mi = blk * 8 + lw;
    if (mi >= num_med) {
      continue;
    }
    int *const hist = d_mhist + static_cast<std::size_t>(mi) * 1024u;
    const MedSortGridDescPOD md = d_md[mi];
    const int gbeg = md.gbeg;
    const int gcnt = md.gcnt;
    std::uint64_t *const p_buf_a = d_pa_all + static_cast<std::size_t>(md.pair_off);
    std::uint64_t *const p_buf_b = d_pb_all + static_cast<std::size_t>(md.pair_off);
    const std::uint32_t first_k = d_umk[d_stage_a[gbeg]];
    std::uint32_t or_diff = 0u;
    for (int i = 0; i < gcnt; ++i) {
      const int item = d_stage_a[gbeg + i];
      const std::uint32_t k = d_umk[item];
      or_diff |= (k ^ first_k);
      p_buf_a[i] = (static_cast<std::uint64_t>(k) << 32) | static_cast<std::uint32_t>(item);
    }
    if (or_diff == 0u) {
      continue;
    }
    int pass_idx = 0;
    for (int shift = 0; shift < 30; shift += 10) {
      if (((or_diff >> shift) & 0x3FFu) == 0u) {
        continue;
      }
      const std::uint64_t *p_src = (pass_idx & 1) ? p_buf_b : p_buf_a;
      std::uint64_t *p_dst = (pass_idx & 1) ? p_buf_a : p_buf_b;
      for (int b = 0; b < 1024; ++b) {
        hist[b] = 0;
      }
      const int sh32 = 32 + shift;
      for (int i = 0; i < gcnt; ++i) {
        ++hist[static_cast<int>((p_src[i] >> sh32) & 0x3FFu)];
      }
      int run = 0;
      for (int b = 0; b < 1024; ++b) {
        const int c = hist[b];
        hist[b] = run;
        run += c;
      }
      for (int i = 0; i < gcnt; ++i) {
        const std::uint64_t kv = p_src[i];
        p_dst[hist[static_cast<int>((kv >> sh32) & 0x3FFu)]++] = kv;
      }
      ++pass_idx;
    }
    const std::uint64_t *p_fin = (pass_idx & 1) ? p_buf_b : p_buf_a;
    for (int i = 0; i < gcnt; ++i) {
      d_stage_a[gbeg + i] = static_cast<int>(static_cast<std::uint32_t>(p_fin[i]));
    }
  }
#endif
}

[[gnu::always_inline]] ENZO_HD inline void big_batched_pack_team_body(
    int blk, int tid, int total_warps, const BigSortGridDescPOD *d_bd, const int *d_wgrid,
    const int *d_stage_a, const std::uint32_t *d_umk, std::uint64_t *d_pa) noexcept {
#if defined(__NVPTX__) || defined(__CUDA_ARCH__)
  const int w = blk * 8 + (tid >> 5);
  const int lane = enzo::device::warp_lane_id();
  if (w >= total_warps) {
    return;
  }
  const BigSortGridDescPOD bd = d_bd[d_wgrid[w]];
  const int beg_m = (w - bd.warp_beg) * bd.chunk_m;
  const int end_m = ((beg_m + bd.chunk_m) < bd.gcnt) ? (beg_m + bd.chunk_m) : bd.gcnt;
  std::uint64_t *const pa = d_pa + static_cast<std::size_t>(bd.pair_off);
  for (int i = beg_m + lane; i < end_m; i += 32) {
    const int item = d_stage_a[bd.gbeg + i];
    pa[i] = (static_cast<std::uint64_t>(d_umk[item]) << 32) | static_cast<std::uint32_t>(item);
  }
#else
  if (tid != 0) {
    return;
  }
  for (int lw = 0; lw < 8; ++lw) {
    const int w = blk * 8 + lw;
    if (w >= total_warps) {
      continue;
    }
    const BigSortGridDescPOD bd = d_bd[d_wgrid[w]];
    const int beg_m = (w - bd.warp_beg) * bd.chunk_m;
    const int end_m = ((beg_m + bd.chunk_m) < bd.gcnt) ? (beg_m + bd.chunk_m) : bd.gcnt;
    std::uint64_t *const pa = d_pa + static_cast<std::size_t>(bd.pair_off);
    for (int i = beg_m; i < end_m; ++i) {
      const int item = d_stage_a[bd.gbeg + i];
      pa[i] = (static_cast<std::uint64_t>(d_umk[item]) << 32) | static_cast<std::uint32_t>(item);
    }
  }
#endif
}

[[gnu::always_inline]] ENZO_HD inline void big_batched_hist_spmd_body(
    int gtid, int total_warps, int sh32, const BigSortGridDescPOD *d_bd, const int *d_wgrid,
    const std::uint64_t *p_src_all, int *d_rhist) noexcept {
  const int shift = sh32 - 32;
#if defined(__NVPTX__) || defined(__CUDA_ARCH__)
  const int w = gtid >> 5;
  const int lane = enzo::device::warp_lane_id();
  if (w >= total_warps) {
    return;
  }
  const BigSortGridDescPOD bd = d_bd[d_wgrid[w]];
  if (shift > bd.max_shift) {
    return;
  }
  const int beg_m = (w - bd.warp_beg) * bd.chunk_m;
  const int end_m = ((beg_m + bd.chunk_m) < bd.gcnt) ? (beg_m + bd.chunk_m) : bd.gcnt;
  const std::uint64_t *const p_src = p_src_all + static_cast<std::size_t>(bd.pair_off);
  int *const row_hist = d_rhist + static_cast<std::size_t>(w) * 1024u;
  for (int b = lane; b < 1024; b += 32) {
    row_hist[b] = 0;
  }
  enzo::device::warp_sync();
  for (int base = beg_m; base < end_m; base += 32) {
    const int i = base + lane;
    const int bkt = (i < end_m) ? static_cast<int>((p_src[i] >> sh32) & 0x3FFu) : (-1 - lane);
    const std::uint32_t peers = enzo::device::warp_match_any_i32(0xFFFFFFFFu, bkt);
    if (bkt >= 0 && rebin_popc(peers & ((1u << lane) - 1u)) == 0) {
      row_hist[bkt] += rebin_popc(peers);
    }
    enzo::device::warp_sync();
  }
#else
  const int blk = gtid >> 8;
  const int tid = gtid & 255;
  if (tid != 0) {
    return;
  }
  for (int lw = 0; lw < 8; ++lw) {
    const int w = blk * 8 + lw;
    if (w >= total_warps) {
      continue;
    }
    const BigSortGridDescPOD bd = d_bd[d_wgrid[w]];
    if (shift > bd.max_shift) {
      continue;
    }
    const int beg_m = (w - bd.warp_beg) * bd.chunk_m;
    const int end_m = ((beg_m + bd.chunk_m) < bd.gcnt) ? (beg_m + bd.chunk_m) : bd.gcnt;
    const std::uint64_t *const p_src = p_src_all + static_cast<std::size_t>(bd.pair_off);
    int *const row_hist = d_rhist + static_cast<std::size_t>(w) * 1024u;
    for (int b = 0; b < 1024; ++b) {
      row_hist[b] = 0;
    }
    for (int i = beg_m; i < end_m; ++i) {
      ++row_hist[static_cast<int>((p_src[i] >> sh32) & 0x3FFu)];
    }
  }
#endif
}

[[gnu::always_inline]] ENZO_HD inline void big_batched_scatter_spmd_body(
    int gtid, int total_warps, int sh32, const BigSortGridDescPOD *d_bd, const int *d_wgrid,
    const std::uint64_t *p_src_all, std::uint64_t *p_dst_all, int *d_rhist) noexcept {
  const int shift = sh32 - 32;
#if defined(__NVPTX__) || defined(__CUDA_ARCH__)
  const int w = gtid >> 5;
  const int lane = enzo::device::warp_lane_id();
  if (w >= total_warps) {
    return;
  }
  const BigSortGridDescPOD bd = d_bd[d_wgrid[w]];
  if (shift > bd.max_shift) {
    return;
  }
  const int beg_m = (w - bd.warp_beg) * bd.chunk_m;
  const int end_m = ((beg_m + bd.chunk_m) < bd.gcnt) ? (beg_m + bd.chunk_m) : bd.gcnt;
  const std::uint64_t *const p_src = p_src_all + static_cast<std::size_t>(bd.pair_off);
  std::uint64_t *const p_dst = p_dst_all + static_cast<std::size_t>(bd.pair_off);
  int *const row_hist = d_rhist + static_cast<std::size_t>(w) * 1024u;
  for (int base = beg_m; base < end_m; base += 32) {
    const int i = base + lane;
    std::uint64_t kv = 0u;
    int bkt = -1 - lane;
    if (i < end_m) {
      kv = p_src[i];
      bkt = static_cast<int>((kv >> sh32) & 0x3FFu);
    }
    const std::uint32_t peers = enzo::device::warp_match_any_i32(0xFFFFFFFFu, bkt);
    const int rank_w = rebin_popc(peers & ((1u << lane) - 1u));
    const int leader = rebin_ctz(peers);
    int base_pos = 0;
    if (bkt >= 0 && rank_w == 0) {
      base_pos = row_hist[bkt];
      row_hist[bkt] = base_pos + rebin_popc(peers);
    }
    base_pos = enzo::device::warp_shfl_idx_i32(0xFFFFFFFFu, base_pos, leader);
    if (bkt >= 0) {
      p_dst[base_pos + rank_w] = kv;
    }
    enzo::device::warp_sync();
  }
#else
  const int blk = gtid >> 8;
  const int tid = gtid & 255;
  if (tid != 0) {
    return;
  }
  for (int lw = 0; lw < 8; ++lw) {
    const int w = blk * 8 + lw;
    if (w >= total_warps) {
      continue;
    }
    const BigSortGridDescPOD bd = d_bd[d_wgrid[w]];
    if (shift > bd.max_shift) {
      continue;
    }
    const int beg_m = (w - bd.warp_beg) * bd.chunk_m;
    const int end_m = ((beg_m + bd.chunk_m) < bd.gcnt) ? (beg_m + bd.chunk_m) : bd.gcnt;
    const std::uint64_t *const p_src = p_src_all + static_cast<std::size_t>(bd.pair_off);
    std::uint64_t *const p_dst = p_dst_all + static_cast<std::size_t>(bd.pair_off);
    int *const row_hist = d_rhist + static_cast<std::size_t>(w) * 1024u;
    for (int i = beg_m; i < end_m; ++i) {
      const std::uint64_t kv = p_src[i];
      p_dst[row_hist[static_cast<int>((kv >> sh32) & 0x3FFu)]++] = kv;
    }
  }
#endif
}

[[gnu::always_inline]] ENZO_HD inline void big_batched_unpack_team_body(
    int blk, int tid, int total_warps, const BigSortGridDescPOD *d_bd, const int *d_wgrid,
    const std::uint64_t *d_pa_all, const std::uint64_t *d_pb_all, int *d_stage_a) noexcept {
#if defined(__NVPTX__) || defined(__CUDA_ARCH__)
  const int w = blk * 8 + (tid >> 5);
  const int lane = enzo::device::warp_lane_id();
  if (w >= total_warps) {
    return;
  }
  const BigSortGridDescPOD bd = d_bd[d_wgrid[w]];
  const int beg_m = (w - bd.warp_beg) * bd.chunk_m;
  const int end_m = ((beg_m + bd.chunk_m) < bd.gcnt) ? (beg_m + bd.chunk_m) : bd.gcnt;
  const std::uint64_t *const p_fin =
      ((bd.max_shift == 10) ? d_pa_all : d_pb_all) + static_cast<std::size_t>(bd.pair_off);
  for (int i = beg_m + lane; i < end_m; i += 32) {
    d_stage_a[bd.gbeg + i] = static_cast<int>(static_cast<std::uint32_t>(p_fin[i]));
  }
#else
  if (tid != 0) {
    return;
  }
  for (int lw = 0; lw < 8; ++lw) {
    const int w = blk * 8 + lw;
    if (w >= total_warps) {
      continue;
    }
    const BigSortGridDescPOD bd = d_bd[d_wgrid[w]];
    const int beg_m = (w - bd.warp_beg) * bd.chunk_m;
    const int end_m = ((beg_m + bd.chunk_m) < bd.gcnt) ? (beg_m + bd.chunk_m) : bd.gcnt;
    const std::uint64_t *const p_fin =
        ((bd.max_shift == 10) ? d_pa_all : d_pb_all) + static_cast<std::size_t>(bd.pair_off);
    for (int i = beg_m; i < end_m; ++i) {
      d_stage_a[bd.gbeg + i] = static_cast<int>(static_cast<std::uint32_t>(p_fin[i]));
    }
  }
#endif
}

// Single-source cross-rank ParticleWirePOD peer counting, bucketing, and dst_idx extraction.
// Shared verbatim between `RankParticleRebinDevice.C` (OpenMP fallback) and `enzo_sbc_blob`.
[[gnu::always_inline]] ENZO_HD inline void rebin_count_wire_peer_item(int r, int n_rem, int n_procs,
                                                                      const int *d_rprocs,
                                                                      int *d_peer_cnts) noexcept {
  if (r < 0 || r >= n_rem) {
    return;
  }
  const int p = d_rprocs[r];
  if (p >= 0 && p < n_procs) {
    (void)enzo::device::atomic_fetch_add_i32(&d_peer_cnts[p], 1);
  }
}

// Deterministic tile-histogram + per-peer exclusive scan + stable tile-scatter helpers
// preserving ascending source particle index `r = 0..n_rem-1` within every peer bucket
// (matching CPU NBX wire ordering with zero atomics).
[[gnu::always_inline]] ENZO_HD inline void rebin_bucket_wire_tile_count_item(
    int t, int num_tiles, int tile_len, int n_rem, int n_procs, const int *d_rprocs,
    int *d_tile_offs) noexcept {
  if (t < 0 || t >= num_tiles) {
    return;
  }
  const int row = t * n_procs;
  for (int p = 0; p < n_procs; ++p) {
    d_tile_offs[row + p] = 0;
  }
  const int beg = t * tile_len;
  const int end = ((beg + tile_len) < n_rem) ? (beg + tile_len) : n_rem;
  for (int r = beg; r < end; ++r) {
    const int p = d_rprocs[r];
    if (p >= 0 && p < n_procs) {
      ++d_tile_offs[row + p];
    }
  }
}

[[gnu::always_inline]] ENZO_HD inline void rebin_bucket_wire_peer_scan_item(
    int p, int num_tiles, int n_procs, const int *d_peer_base, int *d_tile_offs) noexcept {
  if (p < 0 || p >= n_procs) {
    return;
  }
  int acc = d_peer_base[p];
  for (int t = 0; t < num_tiles; ++t) {
    const int idx = t * n_procs + p;
    const int cnt = d_tile_offs[idx];
    d_tile_offs[idx] = acc;
    acc += cnt;
  }
}

[[gnu::always_inline]] ENZO_HD inline void rebin_bucket_wire_tile_scatter_item(
    int t, int num_tiles, int tile_len, int n_rem, int n_procs, const int *d_rprocs,
    const char *d_src_bytes, char *d_dst_bytes, int wire_bytes, int *d_tile_offs) noexcept {
  if (t < 0 || t >= num_tiles) {
    return;
  }
  const int row = t * n_procs;
  const int beg = t * tile_len;
  const int end = ((beg + tile_len) < n_rem) ? (beg + tile_len) : n_rem;
  const std::size_t stride = static_cast<std::size_t>(wire_bytes);
  for (int r = beg; r < end; ++r) {
    const int p = d_rprocs[r];
    if (p >= 0 && p < n_procs) {
      const int pos = d_tile_offs[row + p]++;
      const char *src = d_src_bytes + static_cast<std::size_t>(r) * stride;
      char *dst = d_dst_bytes + static_cast<std::size_t>(pos) * stride;
      for (std::size_t b = 0; b < stride; ++b) {
        dst[b] = src[b];
      }
    }
  }
}

[[gnu::always_inline]] ENZO_HD inline void rebin_extract_wire_dst_idx_item(
    int r, int n_recv, const char *d_wire_bytes, int wire_stride, int off_dst_idx,
    int *d_dst_out) noexcept {
  if (r < 0 || r >= n_recv) {
    return;
  }
  const char *w =
      d_wire_bytes + static_cast<std::size_t>(r) * static_cast<std::size_t>(wire_stride);
  d_dst_out[r] = *reinterpret_cast<const int *>(w + off_dst_idx);
}

ENZO_END_DECLARE_TARGET

}  // namespace enzo::rebin_dev

#endif  // ENZO_GRAPH_REBIN_DEVICE_KERNELS_H_
