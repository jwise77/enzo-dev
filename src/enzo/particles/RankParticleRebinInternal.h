/***********************************************************************
/
/  INTERNAL SHARED TYPES & HELPERS FOR PARTICLE REBINNING (CPU & GPU)
/
/  PURPOSE:
/    Single-source POD descriptors, locator/classification inline kernels,
/    VRAM-adaptive scratch sizing, and declarations for pure-SPMD GPU
/    particle rebinning launchers implemented in RankParticleRebinDevice.C.
/
************************************************************************/

#ifndef ENZO_PARTICLES_RANK_PARTICLE_REBIN_INTERNAL_H_
#define ENZO_PARTICLES_RANK_PARTICLE_REBIN_INTERNAL_H_

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <vector>

#include "EnzoDevicePool.h"
#include "EnzoTarget.h"
#include "macros_and_parameters.h"
#include "particles/EnzoMorton3D.h"
#include "particles/RankParticleRebin.h"

namespace enzo::particles::rebin_detail {

ENZO_BEGIN_DECLARE_TARGET
inline constexpr int kMortonSortMinGridParticles = 64;
inline constexpr int kMaxChainAxis = 32;
inline constexpr int kInlineNonDmCap = 8192;
inline constexpr int kInlineNonDmFastDownload = 64;
inline constexpr int kSmallSortMaxParticles = 16384;
inline constexpr int kMinTotalBigSortWarps = 2048;
inline constexpr int kStayedStripes = 64;
ENZO_END_DECLARE_TARGET

inline std::size_t align256_offset(std::size_t bytes) noexcept {
  return (bytes + 255u) & ~std::size_t(255u);
}

// Computes the VRAM-adaptive temporary slab cap for fused multi-channel GPU
// particle permutations (up to 1152 MiB on >= 8 GiB GPUs, else <= 640 MiB and
// at most half of currently free device memory, floored at 64 MiB).
inline std::size_t max_fused_temp_bytes() noexcept {
  constexpr std::size_t kMiB = 1024ull * 1024ull;
  constexpr std::size_t kGiB = 1024ull * kMiB;
  std::size_t free_bytes = 0;
  std::size_t total_bytes = 0;
  if (!enzo::device_pool::query_vram_info_cached(0, &free_bytes, &total_bytes) ||
      total_bytes == 0) {
    return 512ull * kMiB;
  }
  if (total_bytes >= 8ull * kGiB) {
    return 1152ull * kMiB;
  }
  const std::size_t half_free = (free_bytes > 0) ? (free_bytes / 2u) : (256ull * kMiB);
  return std::max<std::size_t>(64ull * kMiB, std::min<std::size_t>(640ull * kMiB, half_free));
}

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

struct NonDmSlotPOD {
  Coord pos[3];
  Real vel[3];
  PINT id;
  int dst;
  int type;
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

struct DeviceParticleChannels {
  Coord *pos[3] = {nullptr, nullptr, nullptr};
  Real *vel[3] = {nullptr, nullptr, nullptr};
  Real *mass = nullptr;
  PINT *id = nullptr;
  int *type = nullptr;
  Real *attr[MAX_NUMBER_OF_PARTICLE_ATTRIBUTES] = {nullptr};
  int *local_grid_idx = nullptr;
  std::int8_t *level = nullptr;
};

struct HostNonDmSyncTarget {
  Coord *h_pos[3] = {nullptr, nullptr, nullptr};
  Real *h_vel[3] = {nullptr, nullptr, nullptr};
  PINT *h_id = nullptr;
  int *h_type = nullptr;
  int *h_local_grid_idx = nullptr;
  std::int8_t *h_level = nullptr;
  int capacity = 0;
  std::vector<int> *host_non_dm_slots = nullptr;
  bool *host_non_dm_slots_valid = nullptr;
};

struct GpuRebinLaunchParams {
  int min_level = 0;
  int sb = 0;
  int n_old = 0;
  int n_recv = 0;
  int n_new_suffix = 0;
  int ndim = 3;
  int nattr = 0;
  int prefix_grids = 0;
  int suffix_store_grids = 0;
  int num_loc_grids_table = 0;
  int check_remote = 0;
  int my_proc = 0;
  int chunk_len = 32;
  int b_eff = 1;
  bool do_morton_sort = false;
  bool single_grid_no_recv = false;
};

struct GpuIndexBuffers {
  const int *d_dst = nullptr;
  const std::uint32_t *d_morton = nullptr;
  const Real *d_mass_scale = nullptr;
  const int *d_gprocs = nullptr;
  int *d_bhist = nullptr;
};

ENZO_BEGIN_DECLARE_TARGET

inline int clamp_int(int v, int lo, int hi) noexcept {
  return (v < lo) ? lo : ((v > hi) ? hi : v);
}

// Binary-search upper-bound index i in [0, layout_n) such that starts[i] <= val.
inline int lower_bound_starts(const int *starts, int val, int layout_n) noexcept {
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

// Compute a 30-bit XYZ LSB-interleaved Morton key inside grid g (code coordinates).
inline std::uint32_t compute_grid_morton30(const Coord pos[3], const LocatorGridPOD &g,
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

// Test whether code-coordinate position pos lies inside grid g's half-open bounding box
// (closed on the upper domain boundary dom_right).
inline bool point_in_grid_box(const Coord pos[3], const LocatorGridPOD &g, const Coord dom_right[3],
                              int ndim) noexcept {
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

// Locate the child grid index covering pos (code coordinates) inside parent grid par.
// Uses the optional uniform spatial child-bin CSR acceleration grid when present; otherwise
// scans child_boxes in reverse order to match legacy Enzo last-match semantics. Returns -1
// when no child grid covers pos. Callable on both host and GPU target offload regions.
inline int find_covering_child(const Coord pos[3], const LocatorGridPOD &par,
                               const LocatorChildBoxPOD *child_boxes, const int *child_bin_offsets,
                               const int *child_bin_indices, int ndim) noexcept {
  if (par.child_end <= par.child_begin) {
    return -1;
  }
  // Map continuous code position to clamped parent integer cell coordinates.
  int cell_idx[3] = {0, 0, 0};
  for (int d = 0; d < 3 && d < ndim; ++d) {
    const int raw = static_cast<int>((pos[d] - par.cell_left0[d]) * par.inv_cw[d]);
    cell_idx[d] = clamp_int(raw, par.start_index[d], par.end_index[d]);
  }
  // Fast path: probe the spatial child-bin CSR bucket covering cell_idx.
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
  // Fallback for parents without child bins: reverse linear scan over child boxes.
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

// ============================================================================
// classify_single_particle_scalar
//
// Purpose:
//   Single-source host/device particle locator classifying suffix particle
//   `p = suffix_begin + s` into its finest covering locator grid, wrapping
//   periodic code coordinates when inside the destination hierarchy box,
//   computing the exact AMR level-crossing mass-density ratio, and optionally
//   emitting a 30-bit grid-local Morton key.
//
// Algorithm Steps:
//   Step 1: Load code-unit coordinates and apply periodic domain wrapping.
//   Step 2: Look up prior grid and min_level ancestor via `old_map`.
//   Step 3: Fast-path exact-grid stay check and recursive child CSR descent.
//   Step 4: Base-level lookup via ancestor, L0 grid map, spatial chain, or
//           nearest base-grid center fallback, followed by child descent.
//   Step 5: Commit wrapped coordinates when resolved inside a grid.
//   Step 6: Emit destination locator index, level-jump mass scale, and
//           optional 30-bit Morton key; returns 1 if particle stayed in grid.
//
// Residency & Register Invariant:
//   Executed identically in host OpenMP loops and GPU `ENZO_BEGIN_DECLARE_TARGET`
//   kernels using scalar outputs (`dst_loc_out`, `mscale_out`) to avoid
//   intermediate global writes during zero-permute in-place collapse.
// ============================================================================
inline int classify_single_particle_scalar(
    int s, int suffix_begin, const DeviceLocatorHeaderPOD &hdr, const LocatorGridPOD *grids,
    const LocatorChildBoxPOD *child_boxes, const int *child_bin_offsets,
    const int *child_bin_indices, const OldGridMapPOD *old_map, const int *l0_starts,
    const int *l0_grid_map, const int *chain_offsets, const int *chain_grids,
    const Real *level_mass_table, Coord *px, Coord *py, Coord *pz, const int *old_gidx_arr,
    const std::int8_t *old_lvl_arr, int &dst_loc_out, Real &mscale_out,
    std::uint32_t *morton_scalar_out) noexcept {
  const int p = suffix_begin + s;
  const int ndim = hdr.ndim;

  // Step 1: Load code-coordinate position and apply periodic wrapping along active axes.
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
          pos[d] -= dw * std::floor((pos[d] - dl) * hdr.inv_dom_width[d]);
        }
        did_wrap = true;
      } else if (pos[d] < dl) {
        pos[d] += dw;
        if (pos[d] < dl) {
          pos[d] -= dw * std::floor((pos[d] - dl) * hdr.inv_dom_width[d]);
        }
        did_wrap = true;
      }
    }
  }

  // Step 2: Resolve prior locator grid and min_level ancestor from old_map.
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

  // Step 3: Fast path when particle remains inside its prior exact grid (stay or descend).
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

  // Step 4: Cross-grid lookup at min_level (ancestor -> L0 map -> spatial chain -> nearest).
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
      // Probe uniform spatial hash buckets over base-level grids.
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
      // Out-of-box fallback: retain min_level ancestor or pick nearest base-grid center.
      if (base_loc < 0) {
        if (anc_min_loc >= hdr.base_level_begin && anc_min_loc < hdr.base_level_end) {
          base_loc = anc_min_loc;
        } else {
          const Coord *ref_p = (hdr.min_level > 0) ? raw_pos : pos;
          Coord best_d2 = std::numeric_limits<Coord>::max();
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

    // Descend CSR child boxes when the position lies inside the chosen base grid box.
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

  // Step 5: Commit wrapped coordinates when resolved inside a grid, keeping raw_pos otherwise.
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

  // Step 6: Output destination grid, exact level-jump mass ratio, and optional Morton key.
  dst_loc_out = dst_loc;
  const int new_lvl = (dst_loc >= 0 && dst_loc < hdr.num_grids) ? grids[dst_loc].level : old_lvl;
  Real mscale = Real(1.0);
  if (old_lvl != new_lvl && old_lvl >= 0 && old_lvl < MAX_DEPTH_OF_HIERARCHY && new_lvl >= 0 &&
      new_lvl < MAX_DEPTH_OF_HIERARCHY) {
    mscale = level_mass_table[old_lvl * MAX_DEPTH_OF_HIERARCHY + new_lvl];
  }
  mscale_out = mscale;

  if (hdr.do_morton_sort != 0 && morton_scalar_out != nullptr && dst_loc >= 0 &&
      dst_loc < hdr.num_grids) {
    *morton_scalar_out = compute_grid_morton30(eff_pos, grids[dst_loc], ndim);
  }
  return static_cast<int>(stayed);
}

// Array-writing wrapper around classify_single_particle_scalar that stores dst_loc,
// level-jump mass scale, optional 30-bit Morton key, and optional stay flag for slot s.
inline int classify_single_particle_kernel(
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

ENZO_END_DECLARE_TARGET

// Pure-SPMD GPU launchers implemented in particles/RankParticleRebinDevice.C.
void launch_classify_warp_device(int n_cls_blocks, int n_suf, int sb,
                                 const DeviceLocatorHeaderPOD *d_hdr, const LocatorGridPOD *d_grids,
                                 const LocatorChildBoxPOD *d_cb, const int *d_cbo, const int *d_cbi,
                                 const OldGridMapPOD *d_old, const int *d_l0s, const int *d_l0m,
                                 const int *d_co, const int *d_cg, const Real *d_mt, Coord *d_px,
                                 Coord *d_py, Coord *d_pz, const int *d_og, const std::int8_t *d_ol,
                                 int *d_dst, std::uint32_t *d_mk, Real *d_ms, int *d_sgc,
                                 int do_dev_sg_tally, int do_dev_stayed, int sg_beg_dev,
                                 int sg_end_dev, int stayed_off_dev);

void launch_inplace_collapse_warp_device(
    int n_cls_blocks, int n_suf, int sb, int prefix_grids, int min_level_val, int num_base_grids,
    const DeviceLocatorHeaderPOD *d_hdr, const LocatorGridPOD *d_grids,
    const LocatorChildBoxPOD *d_cb, const int *d_cbo, const int *d_cbi, const OldGridMapPOD *d_old,
    const int *d_l0s, const int *d_l0m, const int *d_co, const int *d_cg, const Real *d_mt,
    Coord *d_px, Coord *d_py, Coord *d_pz, Real *d_mass, int *d_og, std::int8_t *d_ol, int *d_sgc,
    int do_dev_stayed, int stayed_off_dev);

void launch_gpu_rebin_histogram(int beff, int n_in, int clen, int G, int check_remote, int my_proc,
                                int level, const int *d_dst, const int *d_gprocs, int *d_bhist,
                                int *d_gcnts, int *d_brem);

void launch_gpu_pack_remote_wire(int beff, int clen, int n_in, int G, int my_proc, int n_procs,
                                 int ndim, int nattr, int do_mk, int level, const int *d_roffs,
                                 const int *d_gprocs, const int *d_glvls, int *d_rprocs,
                                 ParticleWirePOD *d_wire, const int *d_dst, const Real *d_ms,
                                 const std::uint32_t *d_mk, const DeviceParticleChannels &ch);

void launch_gpu_pack_remote_wire_by_slots(int n_rem, int ndim, int nattr, int sb,
                                          const int *d_rem_slots, ParticleWirePOD *d_wire,
                                          const Real *d_ms_dev, const DeviceParticleChannels &ch);

void launch_gpu_identity_single_grid_update(int n_in, int sb, int sg_val, std::int8_t gl_val,
                                            const Real *d_ms, const DeviceParticleChannels &ch);

void run_gpu_scatter_permute_channels(int sb, int n_old, int n_recv, int n_new_suffix, int ndim,
                                      int nattr, const int *d_lp, const Real *d_ms, const int *d_rp,
                                      const ParticleWirePOD *d_rw,
                                      const DeviceParticleChannels &ch);

bool launch_gpu_fill_grid_level_meta(int sb, int n_new_suffix, int prefix_grids,
                                     int suffix_store_grids, int min_lvl,
                                     const std::vector<int> &h_rel_offs,
                                     const std::vector<std::int8_t> &h_grid_lvls,
                                     const DeviceParticleChannels &ch);

// Runs Stage A scatter, 2-tier Morton radix sort, fused gather permute, and
// sparse non-DM host metadata extraction. Returns true if host non-DM
// kinematics were synced without full-slab D2H.
bool run_gpu_index_permute_and_non_dm(
    const GpuRebinLaunchParams &prm, const GpuIndexBuffers &idx_bufs,
    const DeviceParticleChannels &ch, const std::vector<int> &h_dl_base_off,
    const std::vector<int> &h_rel_offs, const std::vector<std::int8_t> &h_grid_lvls,
    const std::vector<int> &suffix_max_adim, const std::vector<int> &h_recv_pos,
    const std::vector<ParticleWirePOD> &recv_wire, const HostNonDmSyncTarget &non_dm_target,
    bool &did_full_id_type_d2h_out, int &non_dm_cnt_out, NonDmSlotPOD *non_dm_inline_out);

}  // namespace enzo::particles::rebin_detail

#endif  // ENZO_PARTICLES_RANK_PARTICLE_REBIN_INTERNAL_H_
