/***********************************************************************
/
/  PURE-SPMD GPU PARTICLE REBINNING, HISTOGRAM, & MORTON RADIX SORT
/
/  PURPOSE:
/    Implements warp-aggregated particle classification, zero-permute
/    in-place collapse, block-histogram counting, Stage-A arrival-order
/    scatter, 2-tier 10-bit stable Morton radix sort (1-warp medium +
/    multi-warp large), and VRAM-adaptive fused gather permutation using
/    EnzoDeviceIntrinsics.h (Pascal SM 6.1-safe warp_match_any_i32) and
/    EnzoBatchExec.h (upper_bound_segment).
/
************************************************************************/

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <optional>
#include <utility>
#include <vector>

#include "EnzoBatchExec.h"
#include "EnzoDeviceIntrinsics.h"
#include "EnzoDevicePool.h"
#if defined(ENZO_GPU_GRAPHS)
#include "graph/GpuGraphBackend.h"
#endif
#include "EnzoDeviceStaging.h"
#include "EnzoOpenMP.h"
#include "EnzoTarget.h"
#if defined(ENZO_GPU_GRAPHS)
#include "graph/SbcGraphRuntime.h"
#endif
#include "particles/RankParticleRebinInternal.h"

namespace enzo::particles::rebin_detail {
namespace {

ENZO_BEGIN_DECLARE_TARGET

template <int kIdx>
inline Real wire_attr_get([[maybe_unused]] const ParticleWirePOD &w) noexcept {
  if constexpr (kIdx < MAX_NUMBER_OF_PARTICLE_ATTRIBUTES) {
    return w.attr[kIdx];
  } else {
    return Real(0);
  }
}

template <int kIdx>
inline void wire_attr_set([[maybe_unused]] ParticleWirePOD &w, [[maybe_unused]] Real v) noexcept {
  if constexpr (kIdx < MAX_NUMBER_OF_PARTICLE_ATTRIBUTES) {
    w.attr[kIdx] = v;
  }
}

#if defined(__NVPTX__)
// Single-warp exclusive scan over a 1024-bin histogram owned by one 32-lane warp.
inline void radix10_exclusive_scan_warp(int lane, int *my_hist) noexcept {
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

// Team-wide exclusive scan over a 1024-bin shared-memory histogram.
inline void radix10_exclusive_scan_shared(int tid, int *s_hist, int *s_warp_sum) noexcept {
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
#ifdef _OPENMP
#pragma omp barrier
#endif
  if (tid == 0) {
    int acc = 0;
    for (int w = 0; w < 32; ++w) {
      const int c = s_warp_sum[w];
      s_warp_sum[w] = acc;
      acc += c;
    }
  }
#ifdef _OPENMP
#pragma omp barrier
#endif
  if (tid < 32) {
    const int base = tid << 5;
    const int add = s_warp_sum[tid];
    for (int j = 0; j < 32; ++j) {
      s_hist[base + j] += add;
    }
  }
#ifdef _OPENMP
#pragma omp barrier
#endif
}

// Appends a non-DM particle to the compact inline metadata array on device.
inline void record_non_dm_particle_device(int dst, int tp, PINT id, Coord px, Coord py, Coord pz,
                                          Real vx, Real vy, Real vz, int *d_non_dm_cnt,
                                          NonDmSlotPOD *d_non_dm_inline) noexcept {
  if (tp == PARTICLE_TYPE_DARK_MATTER) {
    return;
  }
  int slot_out = 0;
#ifdef _OPENMP
#pragma omp atomic capture
#endif
  slot_out = (*d_non_dm_cnt)++;
  if (slot_out < kInlineNonDmCap) {
    NonDmSlotPOD e{};
    e.pos[0] = px;
    e.pos[1] = py;
    e.pos[2] = pz;
    e.vel[0] = vx;
    e.vel[1] = vy;
    e.vel[2] = vz;
    e.id = id;
    e.dst = dst;
    e.type = tp;
    d_non_dm_inline[slot_out] = e;
  }
}

// Warp-aggregated classification kernel updating destination indices, mass
// scales, Morton keys, optional subgrid tallies, and striped stay counts.
inline void classify_warp_team_body(int blk, int tid, int n_cls_blocks, int n_suf, int sb,
                                    const DeviceLocatorHeaderPOD &hdr,
                                    const LocatorGridPOD *d_grids, const LocatorChildBoxPOD *d_cb,
                                    const int *d_cbo, const int *d_cbi, const OldGridMapPOD *d_old,
                                    const int *d_l0s, const int *d_l0m, const int *d_co,
                                    const int *d_cg, const Real *d_mt, Coord *d_px, Coord *d_py,
                                    Coord *d_pz, const int *d_og, const std::int8_t *d_ol,
                                    int *d_dst, std::uint32_t *d_mk, Real *d_ms, int *d_sgc,
                                    int do_dev_sg_tally, int do_dev_stayed, int sg_beg_dev,
                                    int sg_end_dev, int stayed_off_dev) noexcept {
#if defined(__NVPTX__)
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
      // Aggregate matching subgrid destinations per warp so one lane issues a single atomic.
      const std::uint32_t peers = enzo::device::warp_match_any_i32(0xFFFFFFFFu, sg_rel);
      if (sg_rel >= 0 && __builtin_popcount(peers & ((1u << lane) - 1u)) == 0) {
#ifdef _OPENMP
#pragma omp atomic update
#endif
        d_sgc[sg_rel] += __builtin_popcount(peers);
      }
    }
    if (do_dev_stayed != 0) {
      const std::uint32_t smask = enzo::device::warp_ballot_nz(0xFFFFFFFFu, st);
      if (lane == 0 && smask != 0u) {
        stayed_acc += __builtin_popcount(smask);
      }
    }
  }
  if (do_dev_stayed != 0 && lane == 0 && stayed_acc > 0) {
#ifdef _OPENMP
#pragma omp atomic update
#endif
    d_sgc[stayed_off_dev + (warp_glob & (kStayedStripes - 1))] += stayed_acc;
  }
#else
  // Non-NVPTX host-target fallback: lane 0 of each team classifies its contiguous block slice.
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
#ifdef _OPENMP
#pragma omp atomic update
#endif
        d_sgc[dl - sg_beg_dev] += 1;
      }
    }
  }
  if (do_dev_stayed != 0 && stayed_acc > 0) {
#ifdef _OPENMP
#pragma omp atomic update
#endif
    d_sgc[stayed_off_dev + (blk & (kStayedStripes - 1))] += stayed_acc;
  }
#endif
}

// Warp-aggregated zero-permute in-place collapse updating mass, grid index,
// and level directly in device SoA buffers without allocating temp slabs.
inline void inplace_collapse_warp_team_body(
    int blk, int tid, int n_cls_blocks, int n_suf, int sb, int prefix_grids, int min_level_val,
    int num_base_grids, const DeviceLocatorHeaderPOD &hdr, const LocatorGridPOD *d_grids,
    const LocatorChildBoxPOD *d_cb, const int *d_cbo, const int *d_cbi, const OldGridMapPOD *d_old,
    const int *d_l0s, const int *d_l0m, const int *d_co, const int *d_cg, const Real *d_mt,
    Coord *d_px, Coord *d_py, Coord *d_pz, Real *d_mass, int *d_og, std::int8_t *d_ol, int *d_sgc,
    int do_dev_stayed, int stayed_off_dev) noexcept {
#if defined(__NVPTX__)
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
    // Aggregate matching base-grid destinations per warp and ballot stay flags into stripes.
    const std::uint32_t peers = enzo::device::warp_match_any_i32(0xFFFFFFFFu, dl_match);
    if (dl_match >= 0 && __builtin_popcount(peers & ((1u << lane) - 1u)) == 0) {
#ifdef _OPENMP
#pragma omp atomic update
#endif
      d_sgc[dl_match] += __builtin_popcount(peers);
    }
    if (do_dev_stayed != 0) {
      const std::uint32_t smask = enzo::device::warp_ballot_nz(0xFFFFFFFFu, st);
      if (lane == 0 && smask != 0u) {
        stayed_acc += __builtin_popcount(smask);
      }
    }
  }
  if (do_dev_stayed != 0 && lane == 0 && stayed_acc > 0) {
#ifdef _OPENMP
#pragma omp atomic update
#endif
    d_sgc[stayed_off_dev + (warp_glob & (kStayedStripes - 1))] += stayed_acc;
  }
#else
  // Non-NVPTX fallback: one thread per team updates mass, grid index, and level in-place.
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
#ifdef _OPENMP
#pragma omp atomic update
#endif
      d_sgc[dl] += 1;
    }
  }
  if (do_dev_stayed != 0 && stayed_acc > 0) {
#ifdef _OPENMP
#pragma omp atomic update
#endif
    d_sgc[stayed_off_dev + (blk & (kStayedStripes - 1))] += stayed_acc;
  }
#endif
}

// Per-warp local destination-grid histogram builder with remote-send counts.
inline void rebin_hist_team_body(int blk, int tid, int beff, int n_in, int clen, int G,
                                 int check_remote, int my_proc, const int *d_dst,
                                 const int *d_gprocs, int *d_bhist, int *d_brem) noexcept {
#if defined(__NVPTX__)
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
    // Match identical local destinations across lanes to update row_hist without atomics.
    const std::uint32_t peers = enzo::device::warp_match_any_i32(0xFFFFFFFFu, loc_dl);
    if (loc_dl >= 0 && __builtin_popcount(peers & ((1u << lane) - 1u)) == 0) {
      row_hist[loc_dl] += __builtin_popcount(peers);
    }
    if (check_remote != 0) {
      const std::uint32_t rmask = enzo::device::warp_ballot_nz(0xFFFFFFFFu, is_rem);
      if (lane == 0 && rmask != 0u) {
        rem_acc += __builtin_popcount(rmask);
      }
    }
    enzo::device::warp_sync();
  }
  if (check_remote != 0 && lane == 0 && rem_acc > 0) {
    d_brem[w] = rem_acc;
  }
#else
  // Non-NVPTX fallback: accumulate per-chunk histograms sequentially over up to 8 warps.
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

// Exclusive column prefix scan converting per-warp histograms into scatter offsets.
inline void rebin_col_scan_team_body(int tid, int G, int beff, int *d_bhist,
                                     int *d_gcnts) noexcept {
#if defined(__NVPTX__)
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

// Deterministic arrival-order Stage-A scatter using warp_match_any_i32.
inline void stage_a_scatter_team_body(int blk, int tid, int beff, int clen, int n_in, int G,
                                      int check_remote, int my_proc, const int *d_dst,
                                      const int *d_dlbase, const int *d_gprocs, int *d_bhist,
                                      int *d_stage_a) noexcept {
#if defined(__NVPTX__)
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
    // Compute each lane's intra-warp rank within its destination grid and advance cursor once.
    const std::uint32_t peers = enzo::device::warp_match_any_i32(0xFFFFFFFFu, my_dl);
    const int rank_w = __builtin_popcount(peers & ((1u << lane) - 1u));
    const int leader = __builtin_ctz(peers);
    int base_pos = 0;
    if (my_dl >= 0 && rank_w == 0) {
      const int cur = row_hist[my_dl];
      row_hist[my_dl] = cur + __builtin_popcount(peers);
      base_pos = d_dlbase[my_dl] + cur;
    }
    base_pos = enzo::device::warp_shfl_idx_i32(0xFFFFFFFFu, base_pos, leader);
    if (my_dl >= 0) {
      d_stage_a[base_pos + rank_w] = s;
    }
    enzo::device::warp_sync();
  }
#else
  // Non-NVPTX fallback: deterministic sequential scatter using the scanned row_hist cursors.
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

// ============================================================================
// med_radix_sort_spmd_body
//
// Purpose:
//   Single-warp stable LSD 10-bit radix sort over 30-bit grid-local Morton keys
//   for medium grids ([64, 16384) particles). Packs `(key << 32) | item` into
//   64-bit ping-pong buffers and skips any 10-bit digit whose bits are uniform.
//
// Low-Level Optimization Invariants:
//   Each warp owns a private 1024-entry histogram slice (`d_mhist`) and uses
//   `warp_match_any_i32` (Pascal SM 6.1-safe) + `radix10_exclusive_scan_warp`
//   to achieve conflict-free, deterministic arrival-order-preserving scatters.
// ============================================================================
inline void med_radix_sort_spmd_body(int gtid, int num_med, const MedSortGridDescPOD *d_md,
                                     int *d_stage_a, const std::uint32_t *d_umk,
                                     std::uint64_t *d_pa_all, std::uint64_t *d_pb_all,
                                     int *d_mhist) noexcept {
#if defined(__NVPTX__)
  const int mi = gtid >> 5;
  const int lane = enzo::device::warp_lane_id();
  if (mi >= num_med) {
    return;
  }
  // Step 1: Pack (morton_key, item_id) pairs and detect non-constant 10-bit key digits.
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
  // Step 2: Run up to three 10-bit LSD passes (histogram -> warp scan -> stable scatter).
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
      if (bkt >= 0 && __builtin_popcount(peers & ((1u << lane) - 1u)) == 0) {
        my_hist[bkt] += __builtin_popcount(peers);
      }
      enzo::device::warp_sync();
    }
    // Convert 1024-bin counts to exclusive offsets, then scatter stably preserving lane order.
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
      const int rank_w = __builtin_popcount(peers & ((1u << lane) - 1u));
      const int leader = __builtin_ctz(peers);
      int base_pos = 0;
      if (bkt >= 0 && rank_w == 0) {
        base_pos = my_hist[bkt];
        my_hist[bkt] = base_pos + __builtin_popcount(peers);
      }
      base_pos = enzo::device::warp_shfl_idx_i32(0xFFFFFFFFu, base_pos, leader);
      if (bkt >= 0) {
        p_dst[base_pos + rank_w] = kv;
      }
      enzo::device::warp_sync();
    }
    ++pass_idx;
  }
  // Step 3: Unpack sorted lower-32-bit item indices back into d_stage_a.
  const std::uint64_t *p_fin = (pass_idx & 1) ? p_buf_b : p_buf_a;
  for (int i = lane; i < gcnt; i += 32) {
    d_stage_a[gbeg + i] = static_cast<int>(static_cast<std::uint32_t>(p_fin[i]));
  }
#else
  // Non-NVPTX fallback: sequentially execute the identical 10-bit LSD passes per medium grid.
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
    // Apply only active 10-bit radix passes and write final sorted item IDs back to d_stage_a.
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

// Packs `(morton_key, item_id)` 64-bit pairs for multi-warp large-grid sorting.
inline void big_batched_pack_team_body(int blk, int tid, int total_warps,
                                       const BigSortGridDescPOD *d_bd, const int *d_wgrid,
                                       const int *d_stage_a, const std::uint32_t *d_umk,
                                       std::uint64_t *d_pa) noexcept {
#if defined(__NVPTX__)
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

// Per-warp 10-bit radix histogram pass for multi-warp large-grid sorting.
inline void big_batched_hist_spmd_body(int gtid, int total_warps, int sh32,
                                       const BigSortGridDescPOD *d_bd, const int *d_wgrid,
                                       const std::uint64_t *p_src_all, int *d_rhist) noexcept {
  const int shift = sh32 - 32;
#if defined(__NVPTX__)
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
    if (bkt >= 0 && __builtin_popcount(peers & ((1u << lane) - 1u)) == 0) {
      row_hist[bkt] += __builtin_popcount(peers);
    }
    enzo::device::warp_sync();
  }
#else
  // Non-NVPTX fallback: sequentially accumulate 1024-bin digit histograms per warp slice.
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

// Per-warp 10-bit stable radix scatter pass for multi-warp large-grid sorting.
inline void big_batched_scatter_spmd_body(int gtid, int total_warps, int sh32,
                                          const BigSortGridDescPOD *d_bd, const int *d_wgrid,
                                          const std::uint64_t *p_src_all, std::uint64_t *p_dst_all,
                                          int *d_rhist) noexcept {
  const int shift = sh32 - 32;
#if defined(__NVPTX__)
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
    const int rank_w = __builtin_popcount(peers & ((1u << lane) - 1u));
    const int leader = __builtin_ctz(peers);
    int base_pos = 0;
    if (bkt >= 0 && rank_w == 0) {
      base_pos = row_hist[bkt];
      row_hist[bkt] = base_pos + __builtin_popcount(peers);
    }
    base_pos = enzo::device::warp_shfl_idx_i32(0xFFFFFFFFu, base_pos, leader);
    if (bkt >= 0) {
      p_dst[base_pos + rank_w] = kv;
    }
    enzo::device::warp_sync();
  }
#else
  // Non-NVPTX fallback: sequentially scatter 64-bit pairs into scanned per-warp bucket offsets.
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

// Writes sorted item IDs back into `d_stage_a` after multi-warp radix passes.
inline void big_batched_unpack_team_body(int blk, int tid, int total_warps,
                                         const BigSortGridDescPOD *d_bd, const int *d_wgrid,
                                         const std::uint64_t *d_pa_all,
                                         const std::uint64_t *d_pb_all, int *d_stage_a) noexcept {
#if defined(__NVPTX__)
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

ENZO_END_DECLARE_TARGET

template <int kIdx>
inline Real *attr_channel_at([[maybe_unused]] const DeviceParticleChannels &ch,
                             [[maybe_unused]] int sb, [[maybe_unused]] int nattr) noexcept {
  if constexpr (kIdx < MAX_NUMBER_OF_PARTICLE_ATTRIBUTES) {
    return (nattr > kIdx && ch.attr[kIdx] != nullptr) ? (ch.attr[kIdx] + sb) : nullptr;
  } else {
    return nullptr;
  }
}

#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)

struct MortonSortPlan {
  std::vector<MedSortGridDescPOD> med_grids;
  std::vector<BigSortGridDescPOD> big_grids;
  std::vector<int> big_warp_grid;
  int total_med_pairs = 0;
  int total_big_pairs = 0;
  int total_big_warps = 0;
  int global_max_big_shift = 0;
};

// Partitions per-grid slices into medium (1-warp) and big (multi-warp) radix sort tiers.
MortonSortPlan build_morton_sort_plan(const GpuRebinLaunchParams &prm,
                                      const std::vector<int> &h_rel_offs,
                                      const std::vector<int> &suffix_max_adim) {
  MortonSortPlan plan;
  struct RawBigEntry {
    int gbeg;
    int gcnt;
    int max_shift;
  };
  std::vector<RawBigEntry> raw_big;
  for (int rg = 0; rg < prm.suffix_store_grids; ++rg) {
    const int gbeg = h_rel_offs[static_cast<std::size_t>(rg)];
    const int gcnt = h_rel_offs[static_cast<std::size_t>(rg + 1)] - gbeg;
    if (gcnt >= kSmallSortMaxParticles) {
      const int mad = suffix_max_adim[static_cast<std::size_t>(rg)];
      const int msh = (mad <= 8) ? 0 : ((mad <= 64) ? 10 : 20);
      raw_big.push_back(RawBigEntry{gbeg, gcnt, msh});
      plan.total_big_pairs += gcnt;
      plan.global_max_big_shift = std::max(plan.global_max_big_shift, msh);
    } else if (gcnt >= kMortonSortMinGridParticles) {
      plan.med_grids.push_back(MedSortGridDescPOD{gbeg, gcnt, plan.total_med_pairs});
      plan.total_med_pairs += gcnt;
    }
  }
  // Assign warp budgets across large grids proportional to particle count, floored at 2 warps.
  if (!raw_big.empty()) {
    const int n_big = static_cast<int>(raw_big.size());
    plan.big_grids.reserve(static_cast<std::size_t>(n_big));
    const int max_big_warps = std::max(kMinTotalBigSortWarps, n_big * 4);
    const int extra_budget = std::max(0, max_big_warps - n_big * 2);
    int pair_cur = 0;
    for (int bi = 0; bi < n_big; ++bi) {
      const int gbeg = raw_big[static_cast<std::size_t>(bi)].gbeg;
      const int gcnt = raw_big[static_cast<std::size_t>(bi)].gcnt;
      const int msh = raw_big[static_cast<std::size_t>(bi)].max_shift;
      int w_allow = std::clamp((gcnt + 2047) / 2048, 2, 128);
      if ((plan.total_big_warps + w_allow + 2 * (n_big - 1 - bi)) > max_big_warps) {
        const int prop = 2 + static_cast<int>((static_cast<std::int64_t>(gcnt) * extra_budget) /
                                              std::max<std::int64_t>(1, plan.total_big_pairs));
        const int max_rem =
            std::max(2, max_big_warps - plan.total_big_warps - 2 * (n_big - 1 - bi));
        w_allow = std::clamp(prop, 2, std::min(128, max_rem));
      }
      const int chunk_m = std::max(32, (((gcnt + w_allow - 1) / w_allow) + 31) & ~31);
      const int w_cnt = (gcnt + chunk_m - 1) / chunk_m;
      plan.big_grids.push_back(
          BigSortGridDescPOD{gbeg, gcnt, pair_cur, plan.total_big_warps, w_cnt, chunk_m, msh});
      for (int w = 0; w < w_cnt; ++w) {
        plan.big_warp_grid.push_back(bi);
      }
      pair_cur += gcnt;
      plan.total_big_warps += w_cnt;
    }
  }
  return plan;
}

// ============================================================================
// run_gpu_stage_b_morton_sort
//
// Purpose:
//   Executes batched 2-tier 10-bit LSD Morton radix sort on GPU for all suffix
//   grids scheduled in `plan`: single-warp medium grids [64, 16384) and
//   multi-warp large grids >= 16384 particles, mutating `d_stage_a` in place.
//
// Algorithm Steps:
//   Step 1: Concatenate received wire Morton keys onto local keys when n_recv > 0.
//   Step 2: Dispatch 1-warp-per-grid medium radix sort (`med_radix_sort_spmd_body`).
//   Step 3: For large grids, pack 64-bit pairs, iterate 10-bit histogram /
//           shared-memory column scan / stable scatter passes, and unpack IDs.
// ============================================================================
void run_gpu_stage_b_morton_sort([[maybe_unused]] const GpuRebinLaunchParams &prm,
                                 [[maybe_unused]] const MortonSortPlan &plan,
                                 [[maybe_unused]] const std::uint32_t *d_morton_local,
                                 [[maybe_unused]] const ParticleWirePOD *d_rw,
                                 [[maybe_unused]] const MedSortGridDescPOD *d_md,
                                 [[maybe_unused]] const BigSortGridDescPOD *d_bd,
                                 [[maybe_unused]] const int *d_bwg,
                                 [[maybe_unused]] int *d_stage_a) {
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
#if defined(ENZO_GPU_GRAPHS)
  enzo::graph::sync_active_backend_if_dirty();
#endif
  const int dev = enzo::target::target_device();
  // Step 1: Build unified Morton key array covering both local [0, n_old) and recv items.
  std::optional<enzo::staging::ScopedDeviceSlab> unified_mk_slab;
  const std::uint32_t *d_umk = d_morton_local;
  if (prm.n_recv > 0) {
    unified_mk_slab.emplace(static_cast<std::size_t>(prm.n_old + prm.n_recv) *
                            sizeof(std::uint32_t));
    auto *d_umk_mut = unified_mk_slab->as<std::uint32_t>();
    if (prm.n_old > 0 && d_morton_local != nullptr) {
      enzo::device_pool::memcpy_d2d(d_umk_mut, d_morton_local,
                                    static_cast<std::size_t>(prm.n_old) * sizeof(std::uint32_t));
    }
#if defined(ENZO_GPU_GRAPHS)
    enzo::graph::sync_active_backend_if_dirty();
#endif
    const int nr_in = prm.n_recv;
    const int n_old_in = prm.n_old;
#pragma omp target teams distribute parallel for thread_limit(256) device(dev) \
    is_device_ptr(d_umk_mut, d_rw) firstprivate(nr_in, n_old_in)
    for (int r = 0; r < nr_in; ++r) {
      d_umk_mut[n_old_in + r] = d_rw[r].morton_key;
    }
    d_umk = d_umk_mut;
  }

  // Step 2: Launch single-warp stable radix sort across all medium grids in one kernel.
  if (!plan.med_grids.empty()) {
    const int num_med = static_cast<int>(plan.med_grids.size());
    const int n_med_blocks = (num_med + 7) / 8;
    const int n_med_thr = n_med_blocks * 256;
    enzo::staging::ScopedDeviceSlab med_pairs_slab(static_cast<std::size_t>(plan.total_med_pairs) *
                                                   2u * sizeof(std::uint64_t));
    enzo::staging::ScopedDeviceSlab med_hist_slab(static_cast<std::size_t>(num_med) * 1024u *
                                                  sizeof(int));
    auto *d_pa_all = med_pairs_slab.as<std::uint64_t>();
    auto *d_pb_all = d_pa_all + static_cast<std::size_t>(plan.total_med_pairs);
    auto *d_mhist = med_hist_slab.as<int>();

#pragma omp target teams distribute parallel for num_teams(n_med_blocks) thread_limit(256) \
    device(dev) is_device_ptr(d_md, d_stage_a, d_umk, d_pa_all, d_pb_all, d_mhist)         \
    firstprivate(n_med_thr, num_med)
    for (int gtid = 0; gtid < n_med_thr; ++gtid) {
      med_radix_sort_spmd_body(gtid, num_med, d_md, d_stage_a, d_umk, d_pa_all, d_pb_all, d_mhist);
    }
  }

  // Step 3: Multi-warp batched radix sort for large grids (>= kSmallSortMaxParticles).
  if (!plan.big_grids.empty() && plan.total_big_warps > 0 && plan.total_big_pairs > 0) {
    const int num_big = static_cast<int>(plan.big_grids.size());
    const int total_big_warps = plan.total_big_warps;
    const int n_bw_blocks = (total_big_warps + 7) / 8;
    const int n_bw_thr = n_bw_blocks * 256;
    enzo::staging::ScopedDeviceSlab big_pairs_slab(static_cast<std::size_t>(plan.total_big_pairs) *
                                                   2u * sizeof(std::uint64_t));
    enzo::staging::ScopedDeviceSlab rad_hist_slab(static_cast<std::size_t>(total_big_warps) *
                                                  1024u * sizeof(int));
    auto *d_pa = big_pairs_slab.as<std::uint64_t>();
    auto *d_pb = d_pa + static_cast<std::size_t>(plan.total_big_pairs);
    auto *d_rhist = rad_hist_slab.as<int>();

#pragma omp target teams distribute parallel for num_teams(n_bw_blocks) thread_limit(256) \
    device(dev) is_device_ptr(d_bd, d_bwg, d_stage_a, d_umk, d_pa)                        \
    firstprivate(n_bw_thr, total_big_warps)
    for (int gtid = 0; gtid < n_bw_thr; ++gtid) {
      big_batched_pack_team_body(gtid >> 8, gtid & 255, total_big_warps, d_bd, d_bwg, d_stage_a,
                                 d_umk, d_pa);
    }

    // Iterate 10-bit LSD passes: warp histograms, per-grid shared-memory prefix scan, scatter.
    std::uint64_t *p_src = d_pa;
    std::uint64_t *p_dst = d_pb;
    for (int shift = 0; shift <= plan.global_max_big_shift; shift += 10) {
      const int sh32 = 32 + shift;
#pragma omp target teams distribute parallel for num_teams(n_bw_blocks) thread_limit(256) \
    device(dev) is_device_ptr(d_bd, d_bwg, p_src, d_rhist)                                \
    firstprivate(n_bw_thr, total_big_warps, sh32)
      for (int gtid = 0; gtid < n_bw_thr; ++gtid) {
        big_batched_hist_spmd_body(gtid, total_big_warps, sh32, d_bd, d_bwg, p_src, d_rhist);
      }

      // Team-per-grid exclusive scan over warps and 1024 radix bins in shared memory.
#pragma omp target teams distribute num_teams(num_big) thread_limit(256) device(dev) \
    is_device_ptr(d_bd, d_rhist) firstprivate(num_big, shift)
      for (int bi = 0; bi < num_big; ++bi) {
        int s_bkt_tot[1024];
        int s_warp_sum[32];
        const BigSortGridDescPOD bd = d_bd[bi];
        int *const g_hist = d_rhist + static_cast<std::size_t>(bd.warp_beg) * 1024u;
        const int w_cnt = (shift <= bd.max_shift) ? bd.warp_cnt : 0;
#pragma omp parallel num_threads(256)
        {
          if (w_cnt > 0) {
            const int tid = omp_get_thread_num();
            for (int b = tid; b < 1024; b += 256) {
              int run = 0;
              for (int m = 0; m < w_cnt; ++m) {
                const int c = g_hist[m * 1024 + b];
                g_hist[m * 1024 + b] = run;
                run += c;
              }
              s_bkt_tot[b] = run;
            }
#pragma omp barrier
            radix10_exclusive_scan_shared(tid, s_bkt_tot, s_warp_sum);
            for (int b = tid; b < 1024; b += 256) {
              const int gbase = s_bkt_tot[b];
              for (int m = 0; m < w_cnt; ++m) {
                g_hist[m * 1024 + b] += gbase;
              }
            }
          }
        }
      }

      // Scatter 64-bit pairs stably into ping-pong buffer using the scanned per-warp offsets.
#pragma omp target teams distribute parallel for num_teams(n_bw_blocks) thread_limit(256) \
    device(dev) is_device_ptr(d_bd, d_bwg, p_src, p_dst, d_rhist)                         \
    firstprivate(n_bw_thr, total_big_warps, sh32)
      for (int gtid = 0; gtid < n_bw_thr; ++gtid) {
        big_batched_scatter_spmd_body(gtid, total_big_warps, sh32, d_bd, d_bwg, p_src, p_dst,
                                      d_rhist);
      }
      std::swap(p_src, p_dst);
    }

    // Unpack final sorted lower-32-bit item IDs back into d_stage_a.
#pragma omp target teams distribute parallel for num_teams(n_bw_blocks) thread_limit(256) \
    device(dev) is_device_ptr(d_bd, d_bwg, d_pa, d_pb, d_stage_a)                         \
    firstprivate(n_bw_thr, total_big_warps)
    for (int gtid = 0; gtid < n_bw_thr; ++gtid) {
      big_batched_unpack_team_body(gtid >> 8, gtid & 255, total_big_warps, d_bd, d_bwg, d_pa, d_pb,
                                   d_stage_a);
    }
  }
#endif
}

// ============================================================================
// run_gpu_gather_permute_channels
//
// Purpose:
//   Gather-permutes all device SoA particle channels (`pos`, `vel`, `mass`,
//   `id`, `type`, and up to 7 particle attributes) according to `d_stage_a`,
//   applies level-crossing mass scaling (`d_ms`) for local items, merges NBX
//   received wire records (`d_rw`), captures sparse non-DM particle metadata
//   into `d_ndm_inl`, and writes `d_local_grid_idx` / `d_level` via binary
//   search over `d_ro`.
//
// VRAM & Alignment Invariant:
//   Uses a single 256-byte-aligned `ScopedDeviceSlab` (2 kernel launches)
//   when `g1_bytes + g2_bytes <= max_fused_temp_bytes()`, falling back to two
//   chunks (`{pos, id}` then `{vel, mass, type, attr}`, 4 launches) on smaller
//   GPUs to stay safely within available device VRAM.
// ============================================================================
bool run_gpu_gather_permute_channels(
    [[maybe_unused]] const GpuRebinLaunchParams &prm,
    [[maybe_unused]] const DeviceParticleChannels &ch, [[maybe_unused]] const int *d_stage_a,
    [[maybe_unused]] const Real *d_ms, [[maybe_unused]] const ParticleWirePOD *d_rw,
    [[maybe_unused]] const int *d_ro, [[maybe_unused]] const std::int8_t *d_gl,
    [[maybe_unused]] int *d_ndm_cnt, [[maybe_unused]] NonDmSlotPOD *d_ndm_inl,
    [[maybe_unused]] void *h_dl_dst = nullptr, [[maybe_unused]] const void *d_dl_src = nullptr,
    [[maybe_unused]] std::size_t dl_bytes = 0u) {
  static_assert(MAX_NUMBER_OF_PARTICLE_ATTRIBUTES <= 7,
                "Extend fused attribute pointers if MAX_NUMBER_OF_PARTICLE_ATTRIBUTES > 7");
  bool downloaded_fast_dl = false;
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
  // Step 1: Offset SoA device channel pointers to suffix start `sb` and size slab groups.
  const int dev = enzo::target::target_device();
  const int sb = prm.sb;
  const int ndim = prm.ndim;
  const int nattr = prm.nattr;
  const int n_old_in = prm.n_old;
  const int n_new_in = prm.n_new_suffix;
  const int ng_suf = prm.suffix_store_grids;
  const int pref_g = prm.prefix_grids;
  const std::size_t n_new_sz = static_cast<std::size_t>(n_new_in);

  Coord *d_px = ch.pos[0] + sb;
  Coord *d_py = (ndim > 1 && ch.pos[1] != nullptr) ? (ch.pos[1] + sb) : nullptr;
  Coord *d_pz = (ndim > 2 && ch.pos[2] != nullptr) ? (ch.pos[2] + sb) : nullptr;
  Real *d_vx = ch.vel[0] + sb;
  Real *d_vy = (ndim > 1 && ch.vel[1] != nullptr) ? (ch.vel[1] + sb) : nullptr;
  Real *d_vz = (ndim > 2 && ch.vel[2] != nullptr) ? (ch.vel[2] + sb) : nullptr;
  Real *d_m = ch.mass + sb;
  PINT *d_id = ch.id + sb;
  int *d_tp = ch.type + sb;
  Real *d_a0 = attr_channel_at<0>(ch, sb, nattr);
  Real *d_a1 = attr_channel_at<1>(ch, sb, nattr);
  Real *d_a2 = attr_channel_at<2>(ch, sb, nattr);
  Real *d_a3 = attr_channel_at<3>(ch, sb, nattr);
  Real *d_a4 = attr_channel_at<4>(ch, sb, nattr);
  Real *d_a5 = attr_channel_at<5>(ch, sb, nattr);
  Real *d_a6 = attr_channel_at<6>(ch, sb, nattr);
  int *d_lg_dst = ch.local_grid_idx + sb;
  std::int8_t *d_lv_dst = ch.level + sb;

  // Compute 256-byte-aligned scratch strides for group 1 (pos/id) and group 2 (vel/mass/type/attr).
  const std::size_t max_temp = max_fused_temp_bytes();
  const std::size_t coord_stride = align256_offset(n_new_sz * sizeof(Coord));
  const std::size_t real_stride = align256_offset(n_new_sz * sizeof(Real));
  const std::size_t pint_stride = align256_offset(n_new_sz * sizeof(PINT));
  const std::size_t int_stride = align256_offset(n_new_sz * sizeof(int));
  const std::size_t g1_bytes = static_cast<std::size_t>(ndim) * coord_stride + pint_stride;
  const std::size_t g2_bytes =
      static_cast<std::size_t>(ndim + 1 + nattr) * real_stride + int_stride;

  // Step 2: Single-slab fast path (2 launches: fused gather-all + fused writeback/meta).
  if (g1_bytes + g2_bytes <= max_temp) {
    enzo::staging::ScopedDeviceSlab d_all(g1_bytes + g2_bytes);
    auto *base = d_all.as<std::uint8_t>();
    std::size_t off = 0;
    auto *t_px = reinterpret_cast<Coord *>(base + off);
    off += coord_stride;
    auto *t_py = (ndim > 1) ? reinterpret_cast<Coord *>(base + off) : nullptr;
    if (ndim > 1)
      off += coord_stride;
    auto *t_pz = (ndim > 2) ? reinterpret_cast<Coord *>(base + off) : nullptr;
    if (ndim > 2)
      off += coord_stride;
    auto *t_id = reinterpret_cast<PINT *>(base + off);
    off += pint_stride;
    auto *t_vx = reinterpret_cast<Real *>(base + off);
    off += real_stride;
    auto *t_vy = (ndim > 1) ? reinterpret_cast<Real *>(base + off) : nullptr;
    if (ndim > 1)
      off += real_stride;
    auto *t_vz = (ndim > 2) ? reinterpret_cast<Real *>(base + off) : nullptr;
    if (ndim > 2)
      off += real_stride;
    auto *t_m = reinterpret_cast<Real *>(base + off);
    off += real_stride;
    auto *t_tp = reinterpret_cast<int *>(base + off);
    off += int_stride;
    auto *t_a0 = (nattr > 0) ? reinterpret_cast<Real *>(base + off) : nullptr;
    if (nattr > 0)
      off += real_stride;
    auto *t_a1 = (nattr > 1) ? reinterpret_cast<Real *>(base + off) : nullptr;
    if (nattr > 1)
      off += real_stride;
    auto *t_a2 = (nattr > 2) ? reinterpret_cast<Real *>(base + off) : nullptr;
    if (nattr > 2)
      off += real_stride;
    auto *t_a3 = (nattr > 3) ? reinterpret_cast<Real *>(base + off) : nullptr;
    if (nattr > 3)
      off += real_stride;
    auto *t_a4 = (nattr > 4) ? reinterpret_cast<Real *>(base + off) : nullptr;
    if (nattr > 4)
      off += real_stride;
    auto *t_a5 = (nattr > 5) ? reinterpret_cast<Real *>(base + off) : nullptr;
    if (nattr > 5)
      off += real_stride;
    auto *t_a6 = (nattr > 6) ? reinterpret_cast<Real *>(base + off) : nullptr;

#if defined(ENZO_GPU_GRAPHS)
    static_assert(sizeof(NonDmSlotPOD) == sizeof(enzo::part_dev::RebinNonDmSlotPOD),
                  "NonDmSlotPOD must match RebinNonDmSlotPOD");
    if (d_rw == nullptr && n_new_in == n_old_in && enzo::graph::graphs_enabled()) {
      enzo::part_dev::RebinPermuteArgs pargs{};
      pargs.d_stage_a = d_stage_a;
      pargs.d_ms = d_ms;
      pargs.d_px = d_px;
      pargs.d_py = d_py;
      pargs.d_pz = d_pz;
      pargs.d_id = d_id;
      pargs.d_vx = d_vx;
      pargs.d_vy = d_vy;
      pargs.d_vz = d_vz;
      pargs.d_m = d_m;
      pargs.d_tp = d_tp;
      pargs.d_a0 = d_a0;
      pargs.d_a1 = d_a1;
      pargs.d_a2 = d_a2;
      pargs.d_a3 = d_a3;
      pargs.d_a4 = d_a4;
      pargs.d_a5 = d_a5;
      pargs.d_a6 = d_a6;
      pargs.t_px = t_px;
      pargs.t_py = t_py;
      pargs.t_pz = t_pz;
      pargs.t_id = t_id;
      pargs.t_vx = t_vx;
      pargs.t_vy = t_vy;
      pargs.t_vz = t_vz;
      pargs.t_m = t_m;
      pargs.t_tp = t_tp;
      pargs.t_a0 = t_a0;
      pargs.t_a1 = t_a1;
      pargs.t_a2 = t_a2;
      pargs.t_a3 = t_a3;
      pargs.t_a4 = t_a4;
      pargs.t_a5 = t_a5;
      pargs.t_a6 = t_a6;
      pargs.d_ndm_cnt = d_ndm_cnt;
      pargs.d_ndm_inl = reinterpret_cast<enzo::part_dev::RebinNonDmSlotPOD *>(d_ndm_inl);
      pargs.d_ro = d_ro;
      pargs.d_gl = d_gl;
      pargs.d_lg_dst = d_lg_dst;
      pargs.d_lv_dst = d_lv_dst;
      pargs.n_new = n_new_in;
      pargs.ndim = ndim;
      pargs.nattr = nattr;
      pargs.ng_suf = ng_suf;
      pargs.pref_g = pref_g;
      pargs.dm_type = PARTICLE_TYPE_DARK_MATTER;
      pargs.ndm_cap = kInlineNonDmCap;
      if (enzo::sbc::runtime::try_launch_rebin_permute_direct(pargs, h_dl_dst, d_dl_src,
                                                              dl_bytes)) {
        return (dl_bytes > 0u && h_dl_dst != nullptr && d_dl_src != nullptr);
      }
    }
#endif

    // Launch 1: Gather local (item < n_old_in) and received wire items into aligned temp slab.
#pragma omp target teams distribute parallel for thread_limit(256) device(dev)                    \
    is_device_ptr(d_stage_a, d_ms, d_rw, d_px, d_py, d_pz, d_id, d_vx, d_vy, d_vz, d_m, d_tp,     \
                      d_a0, d_a1, d_a2, d_a3, d_a4, d_a5, d_a6, t_px, t_py, t_pz, t_id, t_vx,     \
                      t_vy, t_vz, t_m, t_tp, t_a0, t_a1, t_a2, t_a3, t_a4, t_a5, t_a6, d_ndm_cnt, \
                      d_ndm_inl) firstprivate(n_new_in, n_old_in, ndim, nattr)
    for (int dst = 0; dst < n_new_in; ++dst) {
      const int item = d_stage_a[dst];
      PINT id_v = 0;
      int tp_v = PARTICLE_TYPE_DARK_MATTER;
      Coord px_v = Coord(0), py_v = Coord(0), pz_v = Coord(0);
      Real vx_v = Real(0), vy_v = Real(0), vz_v = Real(0);
      if (item < n_old_in) {
        px_v = d_px[item];
        t_px[dst] = px_v;
        if (ndim > 1 && d_py != nullptr)
          t_py[dst] = (py_v = d_py[item]);
        if (ndim > 2 && d_pz != nullptr)
          t_pz[dst] = (pz_v = d_pz[item]);
        t_id[dst] = (id_v = d_id[item]);
        t_vx[dst] = (vx_v = d_vx[item]);
        if (ndim > 1 && d_vy != nullptr)
          t_vy[dst] = (vy_v = d_vy[item]);
        if (ndim > 2 && d_vz != nullptr)
          t_vz[dst] = (vz_v = d_vz[item]);
        t_m[dst] = d_m[item] * d_ms[item];
        t_tp[dst] = (tp_v = d_tp[item]);
        if (nattr > 0 && d_a0 != nullptr)
          t_a0[dst] = d_a0[item];
        if (nattr > 1 && d_a1 != nullptr)
          t_a1[dst] = d_a1[item];
        if (nattr > 2 && d_a2 != nullptr)
          t_a2[dst] = d_a2[item];
        if (nattr > 3 && d_a3 != nullptr)
          t_a3[dst] = d_a3[item];
        if (nattr > 4 && d_a4 != nullptr)
          t_a4[dst] = d_a4[item];
        if (nattr > 5 && d_a5 != nullptr)
          t_a5[dst] = d_a5[item];
        if (nattr > 6 && d_a6 != nullptr)
          t_a6[dst] = d_a6[item];
      } else {
        // Unpack NBX-received wire record (mass already scaled at source rank).
        const ParticleWirePOD &w = d_rw[item - n_old_in];
        t_px[dst] = (px_v = w.pos[0]);
        if (ndim > 1 && t_py != nullptr)
          t_py[dst] = (py_v = w.pos[1]);
        if (ndim > 2 && t_pz != nullptr)
          t_pz[dst] = (pz_v = w.pos[2]);
        t_id[dst] = (id_v = w.id);
        t_vx[dst] = (vx_v = w.vel[0]);
        if (ndim > 1 && t_vy != nullptr)
          t_vy[dst] = (vy_v = w.vel[1]);
        if (ndim > 2 && t_vz != nullptr)
          t_vz[dst] = (vz_v = w.vel[2]);
        t_m[dst] = w.mass;
        t_tp[dst] = (tp_v = w.type);
        if (nattr > 0 && t_a0 != nullptr)
          t_a0[dst] = wire_attr_get<0>(w);
        if (nattr > 1 && t_a1 != nullptr)
          t_a1[dst] = wire_attr_get<1>(w);
        if (nattr > 2 && t_a2 != nullptr)
          t_a2[dst] = wire_attr_get<2>(w);
        if (nattr > 3 && t_a3 != nullptr)
          t_a3[dst] = wire_attr_get<3>(w);
        if (nattr > 4 && t_a4 != nullptr)
          t_a4[dst] = wire_attr_get<4>(w);
        if (nattr > 5 && t_a5 != nullptr)
          t_a5[dst] = wire_attr_get<5>(w);
        if (nattr > 6 && t_a6 != nullptr)
          t_a6[dst] = wire_attr_get<6>(w);
      }
      record_non_dm_particle_device(dst, tp_v, id_v, px_v, py_v, pz_v, vx_v, vy_v, vz_v, d_ndm_cnt,
                                    d_ndm_inl);
    }

    // Launch 2: Copy permuted channels back into SoA slabs and populate grid/level metadata.
#pragma omp target teams distribute parallel for thread_limit(256) device(dev)                     \
    is_device_ptr(d_px, d_py, d_pz, d_id, d_vx, d_vy, d_vz, d_m, d_tp, d_a0, d_a1, d_a2, d_a3,     \
                      d_a4, d_a5, d_a6, t_px, t_py, t_pz, t_id, t_vx, t_vy, t_vz, t_m, t_tp, t_a0, \
                      t_a1, t_a2, t_a3, t_a4, t_a5, t_a6, d_ro, d_gl, d_lg_dst, d_lv_dst)          \
    firstprivate(n_new_in, ndim, nattr, ng_suf, pref_g)
    for (int i = 0; i < n_new_in; ++i) {
      d_px[i] = t_px[i];
      if (ndim > 1 && d_py != nullptr)
        d_py[i] = t_py[i];
      if (ndim > 2 && d_pz != nullptr)
        d_pz[i] = t_pz[i];
      d_id[i] = t_id[i];
      d_vx[i] = t_vx[i];
      if (ndim > 1 && d_vy != nullptr)
        d_vy[i] = t_vy[i];
      if (ndim > 2 && d_vz != nullptr)
        d_vz[i] = t_vz[i];
      d_m[i] = t_m[i];
      d_tp[i] = t_tp[i];
      if (nattr > 0 && d_a0 != nullptr)
        d_a0[i] = t_a0[i];
      if (nattr > 1 && d_a1 != nullptr)
        d_a1[i] = t_a1[i];
      if (nattr > 2 && d_a2 != nullptr)
        d_a2[i] = t_a2[i];
      if (nattr > 3 && d_a3 != nullptr)
        d_a3[i] = t_a3[i];
      if (nattr > 4 && d_a4 != nullptr)
        d_a4[i] = t_a4[i];
      if (nattr > 5 && d_a5 != nullptr)
        d_a5[i] = t_a5[i];
      if (nattr > 6 && d_a6 != nullptr)
        d_a6[i] = t_a6[i];
      const int rg = static_cast<int>(
          enzo::batch::upper_bound_segment(d_ro, static_cast<std::size_t>(ng_suf), i));
      d_lg_dst[i] = pref_g + rg;
      d_lv_dst[i] = d_gl[rg];
    }
    return downloaded_fast_dl;
  }

  // Step 3: Two-chunk fallback bounding scratch memory below `max_fused_temp_bytes()`.
  enzo::staging::ScopedDeviceSlab d_chunk(std::max(g1_bytes, g2_bytes));
  auto *base = d_chunk.as<std::uint8_t>();
  {
    // Chunk 1: Gather and write back positions and particle IDs first so Chunk 2 can read them.
    std::size_t off = 0;
    auto *t_px = reinterpret_cast<Coord *>(base + off);
    off += coord_stride;
    auto *t_py = (ndim > 1) ? reinterpret_cast<Coord *>(base + off) : nullptr;
    if (ndim > 1)
      off += coord_stride;
    auto *t_pz = (ndim > 2) ? reinterpret_cast<Coord *>(base + off) : nullptr;
    if (ndim > 2)
      off += coord_stride;
    auto *t_id = reinterpret_cast<PINT *>(base + off);

#pragma omp target teams distribute parallel for thread_limit(256) device(dev)     \
    is_device_ptr(d_stage_a, d_rw, d_px, d_py, d_pz, d_id, t_px, t_py, t_pz, t_id) \
    firstprivate(n_new_in, n_old_in, ndim)
    for (int dst = 0; dst < n_new_in; ++dst) {
      const int item = d_stage_a[dst];
      if (item < n_old_in) {
        t_px[dst] = d_px[item];
        if (ndim > 1 && d_py != nullptr)
          t_py[dst] = d_py[item];
        if (ndim > 2 && d_pz != nullptr)
          t_pz[dst] = d_pz[item];
        t_id[dst] = d_id[item];
      } else {
        const ParticleWirePOD &w = d_rw[item - n_old_in];
        t_px[dst] = w.pos[0];
        if (ndim > 1 && t_py != nullptr)
          t_py[dst] = w.pos[1];
        if (ndim > 2 && t_pz != nullptr)
          t_pz[dst] = w.pos[2];
        t_id[dst] = w.id;
      }
    }
#pragma omp target teams distribute parallel for thread_limit(256) device(dev) \
    is_device_ptr(d_px, d_py, d_pz, d_id, t_px, t_py, t_pz, t_id) firstprivate(n_new_in, ndim)
    for (int i = 0; i < n_new_in; ++i) {
      d_px[i] = t_px[i];
      if (ndim > 1 && d_py != nullptr)
        d_py[i] = t_py[i];
      if (ndim > 2 && d_pz != nullptr)
        d_pz[i] = t_pz[i];
      d_id[i] = t_id[i];
    }
  }
  {
    // Chunk 2: Gather velocities, scaled mass, type, and attributes; record non-DM metadata.
    std::size_t off2 = 0;
    auto *t_vx = reinterpret_cast<Real *>(base + off2);
    off2 += real_stride;
    auto *t_vy = (ndim > 1) ? reinterpret_cast<Real *>(base + off2) : nullptr;
    if (ndim > 1)
      off2 += real_stride;
    auto *t_vz = (ndim > 2) ? reinterpret_cast<Real *>(base + off2) : nullptr;
    if (ndim > 2)
      off2 += real_stride;
    auto *t_m = reinterpret_cast<Real *>(base + off2);
    off2 += real_stride;
    auto *t_tp = reinterpret_cast<int *>(base + off2);
    off2 += int_stride;
    auto *t_a0 = (nattr > 0) ? reinterpret_cast<Real *>(base + off2) : nullptr;
    if (nattr > 0)
      off2 += real_stride;
    auto *t_a1 = (nattr > 1) ? reinterpret_cast<Real *>(base + off2) : nullptr;
    if (nattr > 1)
      off2 += real_stride;
    auto *t_a2 = (nattr > 2) ? reinterpret_cast<Real *>(base + off2) : nullptr;
    if (nattr > 2)
      off2 += real_stride;
    auto *t_a3 = (nattr > 3) ? reinterpret_cast<Real *>(base + off2) : nullptr;
    if (nattr > 3)
      off2 += real_stride;
    auto *t_a4 = (nattr > 4) ? reinterpret_cast<Real *>(base + off2) : nullptr;
    if (nattr > 4)
      off2 += real_stride;
    auto *t_a5 = (nattr > 5) ? reinterpret_cast<Real *>(base + off2) : nullptr;
    if (nattr > 5)
      off2 += real_stride;
    auto *t_a6 = (nattr > 6) ? reinterpret_cast<Real *>(base + off2) : nullptr;

    // Launch Chunk 2 gather kernel; reads permuted pos/id written by Chunk 1 for non-DM records.
#pragma omp target teams distribute parallel for thread_limit(256) device(dev) is_device_ptr(   \
        d_stage_a, d_ms, d_rw, d_px, d_py, d_pz, d_id, d_vx, d_vy, d_vz, d_m, d_tp, d_a0, d_a1, \
            d_a2, d_a3, d_a4, d_a5, d_a6, t_vx, t_vy, t_vz, t_m, t_tp, t_a0, t_a1, t_a2, t_a3,  \
            t_a4, t_a5, t_a6, d_ndm_cnt, d_ndm_inl) firstprivate(n_new_in, n_old_in, ndim, nattr)
    for (int dst = 0; dst < n_new_in; ++dst) {
      const int item = d_stage_a[dst];
      int tp_v = PARTICLE_TYPE_DARK_MATTER;
      Real vx_v = Real(0), vy_v = Real(0), vz_v = Real(0);
      if (item < n_old_in) {
        t_vx[dst] = (vx_v = d_vx[item]);
        if (ndim > 1 && d_vy != nullptr)
          t_vy[dst] = (vy_v = d_vy[item]);
        if (ndim > 2 && d_vz != nullptr)
          t_vz[dst] = (vz_v = d_vz[item]);
        t_m[dst] = d_m[item] * d_ms[item];
        t_tp[dst] = (tp_v = d_tp[item]);
        if (nattr > 0 && d_a0 != nullptr)
          t_a0[dst] = d_a0[item];
        if (nattr > 1 && d_a1 != nullptr)
          t_a1[dst] = d_a1[item];
        if (nattr > 2 && d_a2 != nullptr)
          t_a2[dst] = d_a2[item];
        if (nattr > 3 && d_a3 != nullptr)
          t_a3[dst] = d_a3[item];
        if (nattr > 4 && d_a4 != nullptr)
          t_a4[dst] = d_a4[item];
        if (nattr > 5 && d_a5 != nullptr)
          t_a5[dst] = d_a5[item];
        if (nattr > 6 && d_a6 != nullptr)
          t_a6[dst] = d_a6[item];
      } else {
        // Unpack velocity, mass, type, and attributes for received remote wire particles.
        const ParticleWirePOD &w = d_rw[item - n_old_in];
        t_vx[dst] = (vx_v = w.vel[0]);
        if (ndim > 1 && t_vy != nullptr)
          t_vy[dst] = (vy_v = w.vel[1]);
        if (ndim > 2 && t_vz != nullptr)
          t_vz[dst] = (vz_v = w.vel[2]);
        t_m[dst] = w.mass;
        t_tp[dst] = (tp_v = w.type);
        if (nattr > 0 && t_a0 != nullptr)
          t_a0[dst] = wire_attr_get<0>(w);
        if (nattr > 1 && t_a1 != nullptr)
          t_a1[dst] = wire_attr_get<1>(w);
        if (nattr > 2 && t_a2 != nullptr)
          t_a2[dst] = wire_attr_get<2>(w);
        if (nattr > 3 && t_a3 != nullptr)
          t_a3[dst] = wire_attr_get<3>(w);
        if (nattr > 4 && t_a4 != nullptr)
          t_a4[dst] = wire_attr_get<4>(w);
        if (nattr > 5 && t_a5 != nullptr)
          t_a5[dst] = wire_attr_get<5>(w);
        if (nattr > 6 && t_a6 != nullptr)
          t_a6[dst] = wire_attr_get<6>(w);
      }
      if (tp_v != PARTICLE_TYPE_DARK_MATTER) {
        record_non_dm_particle_device(dst, tp_v, d_id[dst], d_px[dst],
                                      (ndim > 1 && d_py != nullptr) ? d_py[dst] : Coord(0),
                                      (ndim > 2 && d_pz != nullptr) ? d_pz[dst] : Coord(0), vx_v,
                                      vy_v, vz_v, d_ndm_cnt, d_ndm_inl);
      }
    }
    // Write Chunk 2 channels back into device SoA buffers and populate grid/level metadata.
#pragma omp target teams distribute parallel for thread_limit(256) device(dev)                     \
    is_device_ptr(d_vx, d_vy, d_vz, d_m, d_tp, d_a0, d_a1, d_a2, d_a3, d_a4, d_a5, d_a6, t_vx,     \
                      t_vy, t_vz, t_m, t_tp, t_a0, t_a1, t_a2, t_a3, t_a4, t_a5, t_a6, d_ro, d_gl, \
                      d_lg_dst, d_lv_dst) firstprivate(n_new_in, ndim, nattr, ng_suf, pref_g)
    for (int i = 0; i < n_new_in; ++i) {
      d_vx[i] = t_vx[i];
      if (ndim > 1 && d_vy != nullptr)
        d_vy[i] = t_vy[i];
      if (ndim > 2 && d_vz != nullptr)
        d_vz[i] = t_vz[i];
      d_m[i] = t_m[i];
      d_tp[i] = t_tp[i];
      if (nattr > 0 && d_a0 != nullptr)
        d_a0[i] = t_a0[i];
      if (nattr > 1 && d_a1 != nullptr)
        d_a1[i] = t_a1[i];
      if (nattr > 2 && d_a2 != nullptr)
        d_a2[i] = t_a2[i];
      if (nattr > 3 && d_a3 != nullptr)
        d_a3[i] = t_a3[i];
      if (nattr > 4 && d_a4 != nullptr)
        d_a4[i] = t_a4[i];
      if (nattr > 5 && d_a5 != nullptr)
        d_a5[i] = t_a5[i];
      if (nattr > 6 && d_a6 != nullptr)
        d_a6[i] = t_a6[i];
      const int rg = static_cast<int>(
          enzo::batch::upper_bound_segment(d_ro, static_cast<std::size_t>(ng_suf), i));
      d_lg_dst[i] = pref_g + rg;
      d_lv_dst[i] = d_gl[rg];
    }
  }
#endif
  return downloaded_fast_dl;
}

// Updates sparse host non-DM metadata from inline device output without
// bouncing dark-matter channels. Preserves `< sb` entries when `sb > 0`.
void apply_inline_non_dm_to_host(const GpuRebinLaunchParams &prm,
                                 const std::vector<int> &h_rel_offs,
                                 const std::vector<std::int8_t> &h_grid_lvls, int non_dm_cnt,
                                 const NonDmSlotPOD *inl_ptr, const HostNonDmSyncTarget &tgt) {
  const int sb = prm.sb;
  int *h_tp = tgt.h_type + sb;
  PINT *h_id = tgt.h_id + sb;
  auto &slots = *tgt.host_non_dm_slots;
  bool &valid = *tgt.host_non_dm_slots_valid;

  // Clear stale suffix non-DM type markers on host (sparsely via tracked slots when valid).
  if (prm.n_new_suffix < 65536) {
    std::fill(h_tp, h_tp + prm.n_new_suffix, PARTICLE_TYPE_DARK_MATTER);
    if (valid) {
      std::size_t keep = 0;
      for (std::size_t i = 0; i < slots.size(); ++i) {
        if (slots[i] < sb) {
          slots[keep++] = slots[i];
        }
      }
      slots.resize(keep);
    }
  } else if (valid) {
    std::size_t keep = 0;
    for (std::size_t i = 0; i < slots.size(); ++i) {
      const int old_s = slots[i];
      if (old_s < sb) {
        slots[keep++] = old_s;
      } else if (old_s >= 0 && old_s < tgt.capacity) {
        tgt.h_type[old_s] = PARTICLE_TYPE_DARK_MATTER;
      }
    }
    slots.resize(keep);
    if (prm.n_new_suffix > prm.n_old) {
      std::fill(h_tp + prm.n_old, h_tp + prm.n_new_suffix, PARTICLE_TYPE_DARK_MATTER);
    }
  } else {
    const int fill_nt = enzo_omp::max_threads();
#ifdef _OPENMP
#pragma omp parallel for if (fill_nt > 1) schedule(static)
#endif
    for (int dst = 0; dst < prm.n_new_suffix; ++dst) {
      h_tp[dst] = PARTICLE_TYPE_DARK_MATTER;
    }
    if (sb == 0) {
      slots.clear();
      valid = true;
    }
  }

  // Stamp freshly permuted non-DM particle IDs, types, grid/level metadata, and kinematics.
  for (int c = 0; c < non_dm_cnt; ++c) {
    const NonDmSlotPOD &e = inl_ptr[c];
    const int abs_slot = sb + e.dst;
    h_tp[e.dst] = e.type;
    h_id[e.dst] = e.id;
    const int rg = static_cast<int>(enzo::batch::upper_bound_segment(
        h_rel_offs.data(), static_cast<std::size_t>(prm.suffix_store_grids), e.dst));
    tgt.h_local_grid_idx[abs_slot] = prm.prefix_grids + rg;
    tgt.h_level[abs_slot] = h_grid_lvls[static_cast<std::size_t>(rg)];
    for (int d = 0; d < prm.ndim && d < 3; ++d) {
      tgt.h_pos[d][abs_slot] = e.pos[d];
      tgt.h_vel[d][abs_slot] = e.vel[d];
    }
    if (valid) {
      if (slots.size() < static_cast<std::size_t>(kInlineNonDmCap)) {
        slots.push_back(abs_slot);
      } else {
        slots.clear();
        valid = false;
      }
    }
  }
}

#endif  // defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)

}  // namespace

// Launches the warp-aggregated GPU particle classification kernel over `[sb, sb + n_suf)`.
void launch_classify_warp_device(
    [[maybe_unused]] int n_cls_blocks, [[maybe_unused]] int n_suf, [[maybe_unused]] int sb,
    [[maybe_unused]] const DeviceLocatorHeaderPOD *d_hdr,
    [[maybe_unused]] const LocatorGridPOD *d_grids, [[maybe_unused]] const LocatorChildBoxPOD *d_cb,
    [[maybe_unused]] const int *d_cbo, [[maybe_unused]] const int *d_cbi,
    [[maybe_unused]] const OldGridMapPOD *d_old, [[maybe_unused]] const int *d_l0s,
    [[maybe_unused]] const int *d_l0m, [[maybe_unused]] const int *d_co,
    [[maybe_unused]] const int *d_cg, [[maybe_unused]] const Real *d_mt,
    [[maybe_unused]] Coord *d_px, [[maybe_unused]] Coord *d_py, [[maybe_unused]] Coord *d_pz,
    [[maybe_unused]] const int *d_og, [[maybe_unused]] const std::int8_t *d_ol,
    [[maybe_unused]] int *d_dst, [[maybe_unused]] std::uint32_t *d_mk, [[maybe_unused]] Real *d_ms,
    [[maybe_unused]] int *d_sgc, [[maybe_unused]] int do_dev_sg_tally,
    [[maybe_unused]] int do_dev_stayed, [[maybe_unused]] int sg_beg_dev,
    [[maybe_unused]] int sg_end_dev, [[maybe_unused]] int stayed_off_dev) {
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
#if defined(ENZO_GPU_GRAPHS)
  enzo::graph::sync_active_backend_if_dirty();
#endif
  const int dev = enzo::target::target_device();
  const int n_cls_thr = n_cls_blocks * 256;
#pragma omp target teams distribute parallel for num_teams(n_cls_blocks) thread_limit(256)         \
    device(dev) is_device_ptr(d_hdr, d_grids, d_cb, d_cbo, d_cbi, d_old, d_l0s, d_l0m, d_co, d_cg, \
                                  d_mt, d_px, d_py, d_pz, d_og, d_ol, d_dst, d_mk, d_ms, d_sgc)    \
    firstprivate(n_cls_blocks, n_cls_thr, n_suf, sb, do_dev_sg_tally, do_dev_stayed, sg_beg_dev,   \
                     sg_end_dev, stayed_off_dev)
  for (int gtid = 0; gtid < n_cls_thr; ++gtid) {
    classify_warp_team_body(gtid >> 8, gtid & 255, n_cls_blocks, n_suf, sb, *d_hdr, d_grids, d_cb,
                            d_cbo, d_cbi, d_old, d_l0s, d_l0m, d_co, d_cg, d_mt, d_px, d_py, d_pz,
                            d_og, d_ol, d_dst, d_mk, d_ms, d_sgc, do_dev_sg_tally, do_dev_stayed,
                            sg_beg_dev, sg_end_dev, stayed_off_dev);
  }
#endif
}

// Launches zero-permute in-place collapse on GPU updating mass, grid index, and level.
void launch_inplace_collapse_warp_device(
    [[maybe_unused]] int n_cls_blocks, [[maybe_unused]] int n_suf, [[maybe_unused]] int sb,
    [[maybe_unused]] int prefix_grids, [[maybe_unused]] int min_level_val,
    [[maybe_unused]] int num_base_grids, [[maybe_unused]] const DeviceLocatorHeaderPOD *d_hdr,
    [[maybe_unused]] const LocatorGridPOD *d_grids, [[maybe_unused]] const LocatorChildBoxPOD *d_cb,
    [[maybe_unused]] const int *d_cbo, [[maybe_unused]] const int *d_cbi,
    [[maybe_unused]] const OldGridMapPOD *d_old, [[maybe_unused]] const int *d_l0s,
    [[maybe_unused]] const int *d_l0m, [[maybe_unused]] const int *d_co,
    [[maybe_unused]] const int *d_cg, [[maybe_unused]] const Real *d_mt,
    [[maybe_unused]] Coord *d_px, [[maybe_unused]] Coord *d_py, [[maybe_unused]] Coord *d_pz,
    [[maybe_unused]] Real *d_mass, [[maybe_unused]] int *d_og, [[maybe_unused]] std::int8_t *d_ol,
    [[maybe_unused]] int *d_sgc, [[maybe_unused]] int do_dev_stayed,
    [[maybe_unused]] int stayed_off_dev) {
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
#if defined(ENZO_GPU_GRAPHS)
  enzo::graph::sync_active_backend_if_dirty();
#endif
  const int dev = enzo::target::target_device();
  const int n_cls_thr = n_cls_blocks * 256;
#pragma omp target teams distribute parallel for num_teams(n_cls_blocks) thread_limit(256)         \
    device(dev) is_device_ptr(d_hdr, d_grids, d_cb, d_cbo, d_cbi, d_old, d_l0s, d_l0m, d_co, d_cg, \
                                  d_mt, d_px, d_py, d_pz, d_mass, d_og, d_ol, d_sgc)               \
    firstprivate(n_cls_blocks, n_cls_thr, n_suf, sb, prefix_grids, min_level_val, num_base_grids,  \
                     do_dev_stayed, stayed_off_dev)
  for (int gtid = 0; gtid < n_cls_thr; ++gtid) {
    inplace_collapse_warp_team_body(gtid >> 8, gtid & 255, n_cls_blocks, n_suf, sb, prefix_grids,
                                    min_level_val, num_base_grids, *d_hdr, d_grids, d_cb, d_cbo,
                                    d_cbi, d_old, d_l0s, d_l0m, d_co, d_cg, d_mt, d_px, d_py, d_pz,
                                    d_mass, d_og, d_ol, d_sgc, do_dev_stayed, stayed_off_dev);
  }
#endif
}

// Builds per-warp destination histograms on GPU and computes exclusive column offsets.
void launch_gpu_rebin_histogram([[maybe_unused]] int beff, [[maybe_unused]] int n_in,
                                [[maybe_unused]] int clen, [[maybe_unused]] int G,
                                [[maybe_unused]] int check_remote, [[maybe_unused]] int my_proc,
                                [[maybe_unused]] int /*level*/, [[maybe_unused]] const int *d_dst,
                                [[maybe_unused]] const int *d_gprocs, [[maybe_unused]] int *d_bhist,
                                [[maybe_unused]] int *d_gcnts, [[maybe_unused]] int *d_brem) {
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
#if defined(ENZO_GPU_GRAPHS)
  enzo::graph::sync_active_backend_if_dirty();
#endif
  const int dev = enzo::target::target_device();
  const int n_hist_blocks = (beff + 7) / 8;
  if (n_hist_blocks == 1) {
#pragma omp target teams distribute num_teams(1) thread_limit(256) device(dev) \
    is_device_ptr(d_dst, d_gprocs, d_bhist, d_brem, d_gcnts)                   \
    firstprivate(beff, n_in, clen, G, check_remote, my_proc)
    for (int blk = 0; blk < 1; ++blk) {
#pragma omp parallel num_threads(256)
      {
        const int tid = omp_get_thread_num();
        rebin_hist_team_body(blk, tid, beff, n_in, clen, G, check_remote, my_proc, d_dst, d_gprocs,
                             d_bhist, d_brem);
#pragma omp barrier
        rebin_col_scan_team_body(tid, G, beff, d_bhist, d_gcnts);
      }
    }
    return;
  }
  // Multi-block path: separate warp-histogram pass followed by column prefix scan.
  const int n_hist_thr = n_hist_blocks * 256;
#pragma omp target teams distribute parallel for num_teams(n_hist_blocks) thread_limit(256) \
    device(dev) is_device_ptr(d_dst, d_gprocs, d_bhist, d_brem)                             \
    firstprivate(n_hist_thr, beff, n_in, clen, G, check_remote, my_proc)
  for (int gtid = 0; gtid < n_hist_thr; ++gtid) {
    rebin_hist_team_body(gtid >> 8, gtid & 255, beff, n_in, clen, G, check_remote, my_proc, d_dst,
                         d_gprocs, d_bhist, d_brem);
  }
#pragma omp target teams distribute parallel for thread_limit(256) device(dev) \
    is_device_ptr(d_bhist, d_gcnts) firstprivate(G, beff)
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

// Packs outbound cross-rank particles directly into a device `ParticleWirePOD` slab.
void launch_gpu_pack_remote_wire(
    [[maybe_unused]] int beff, [[maybe_unused]] int clen, [[maybe_unused]] int n_in,
    [[maybe_unused]] int G, [[maybe_unused]] int my_proc, [[maybe_unused]] int n_procs,
    [[maybe_unused]] int ndim, [[maybe_unused]] int nattr, [[maybe_unused]] int do_mk,
    [[maybe_unused]] int /*level*/, [[maybe_unused]] const int *d_roffs,
    [[maybe_unused]] const int *d_gprocs, [[maybe_unused]] const int *d_glvls,
    [[maybe_unused]] int *d_rprocs, [[maybe_unused]] ParticleWirePOD *d_wire,
    [[maybe_unused]] const int *d_dst, [[maybe_unused]] const Real *d_ms,
    [[maybe_unused]] const std::uint32_t *d_mk, [[maybe_unused]] const DeviceParticleChannels &ch) {
  static_assert(MAX_NUMBER_OF_PARTICLE_ATTRIBUTES <= 7,
                "Extend device attribute pointers if MAX_NUMBER_OF_PARTICLE_ATTRIBUTES > 7");
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
  const int dev = enzo::target::target_device();
  const Coord *d_px = ch.pos[0];
  const Coord *d_py = (ndim > 1) ? ch.pos[1] : nullptr;
  const Coord *d_pz = (ndim > 2) ? ch.pos[2] : nullptr;
  const Real *d_vx = ch.vel[0];
  const Real *d_vy = (ndim > 1) ? ch.vel[1] : nullptr;
  const Real *d_vz = (ndim > 2) ? ch.vel[2] : nullptr;
  const Real *d_m = ch.mass;
  const PINT *d_id = ch.id;
  const int *d_tp = ch.type;
  const Real *d_a0 = attr_channel_at<0>(ch, 0, nattr);
  const Real *d_a1 = attr_channel_at<1>(ch, 0, nattr);
  const Real *d_a2 = attr_channel_at<2>(ch, 0, nattr);
  const Real *d_a3 = attr_channel_at<3>(ch, 0, nattr);
  const Real *d_a4 = attr_channel_at<4>(ch, 0, nattr);
  const Real *d_a5 = attr_channel_at<5>(ch, 0, nattr);
  const Real *d_a6 = attr_channel_at<6>(ch, 0, nattr);

  // Scan each warp chunk sequentially into its pre-scanned remote offset range [out_idx, out_lim).
#pragma omp target teams distribute parallel for thread_limit(64) device(dev) is_device_ptr(     \
        d_roffs, d_gprocs, d_glvls, d_rprocs, d_wire, d_dst, d_ms, d_mk, d_px, d_py, d_pz, d_vx, \
            d_vy, d_vz, d_m, d_id, d_tp, d_a0, d_a1, d_a2, d_a3, d_a4, d_a5, d_a6)               \
    firstprivate(beff, clen, n_in, G, my_proc, n_procs, ndim, nattr, do_mk)
  for (int b = 0; b < beff; ++b) {
    int out_idx = d_roffs[b];
    const int out_lim = d_roffs[b + 1];
    if (out_idx >= out_lim) {
      continue;
    }
    const int beg = b * clen;
    const int end = ((beg + clen) < n_in) ? (beg + clen) : n_in;
    for (int s = beg; s < end; ++s) {
      const int dl = d_dst[s];
      if (dl < 0 || dl >= G) {
        continue;
      }
      const int dst_p = d_gprocs[dl];
      if (dst_p != my_proc && dst_p >= 0 && dst_p < n_procs) {
        // Pack position, velocity, level-scaled mass, ID, type, attributes, and routing tags.
        ParticleWirePOD w{};
        w.pos[0] = d_px[s];
        w.pos[1] = (ndim > 1 && d_py != nullptr) ? d_py[s] : Coord(0);
        w.pos[2] = (ndim > 2 && d_pz != nullptr) ? d_pz[s] : Coord(0);
        w.vel[0] = d_vx[s];
        w.vel[1] = (ndim > 1 && d_vy != nullptr) ? d_vy[s] : Real(0);
        w.vel[2] = (ndim > 2 && d_vz != nullptr) ? d_vz[s] : Real(0);
        w.mass = (d_ms != nullptr) ? (d_m[s] * d_ms[s]) : d_m[s];
        w.id = d_id[s];
        w.type = d_tp[s];
        if (nattr > 0 && d_a0 != nullptr)
          wire_attr_set<0>(w, d_a0[s]);
        if (nattr > 1 && d_a1 != nullptr)
          wire_attr_set<1>(w, d_a1[s]);
        if (nattr > 2 && d_a2 != nullptr)
          wire_attr_set<2>(w, d_a2[s]);
        if (nattr > 3 && d_a3 != nullptr)
          wire_attr_set<3>(w, d_a3[s]);
        if (nattr > 4 && d_a4 != nullptr)
          wire_attr_set<4>(w, d_a4[s]);
        if (nattr > 5 && d_a5 != nullptr)
          wire_attr_set<5>(w, d_a5[s]);
        if (nattr > 6 && d_a6 != nullptr)
          wire_attr_set<6>(w, d_a6[s]);
        w.dst_loc_idx = dl;
        w.morton_key = (do_mk != 0 && d_mk != nullptr) ? d_mk[s] : 0u;
        w.pre_rebuild_level = static_cast<std::int32_t>(d_glvls[dl]);
        d_wire[out_idx] = w;
        d_rprocs[out_idx] = dst_p;
        ++out_idx;
      }
    }
  }
#endif
}

// Orchestrates Stage-A scatter, 2-tier Morton radix sort, fused gather permute,
// and compact non-DM host metadata synchronization for the GPU index pipeline.
bool run_gpu_index_permute_and_non_dm(
    [[maybe_unused]] const GpuRebinLaunchParams &prm,
    [[maybe_unused]] const GpuIndexBuffers &idx_bufs,
    [[maybe_unused]] const DeviceParticleChannels &ch,
    [[maybe_unused]] const std::vector<int> &h_dl_base_off,
    [[maybe_unused]] const std::vector<int> &h_rel_offs,
    [[maybe_unused]] const std::vector<std::int8_t> &h_grid_lvls,
    [[maybe_unused]] const std::vector<int> &suffix_max_adim,
    [[maybe_unused]] const std::vector<int> &h_recv_pos,
    [[maybe_unused]] const std::vector<ParticleWirePOD> &recv_wire,
    [[maybe_unused]] const HostNonDmSyncTarget &non_dm_target,
    [[maybe_unused]] bool &did_full_id_type_d2h_out, [[maybe_unused]] int &non_dm_cnt_out,
    [[maybe_unused]] NonDmSlotPOD *non_dm_inline_out) {
  did_full_id_type_d2h_out = false;
  non_dm_cnt_out = 0;
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
#if defined(ENZO_GPU_GRAPHS)
  enzo::graph::sync_active_backend_if_dirty();
#endif
  const int dev = enzo::target::target_device();
  const std::size_t n_new_sz = static_cast<std::size_t>(prm.n_new_suffix);
  enzo::staging::ScopedDeviceSlab d_order_slab(n_new_sz * sizeof(int));
  int *d_stage_a = d_order_slab.as<int>();

  const bool need_stage_a_scatter = (!prm.single_grid_no_recv && prm.n_old > 0 &&
                                     prm.num_loc_grids_table > 0 && idx_bufs.d_bhist != nullptr);

  MortonSortPlan sort_plan;
  if (prm.do_morton_sort && (idx_bufs.d_morton != nullptr || prm.n_recv > 0)) {
    sort_plan = build_morton_sort_plan(prm, h_rel_offs, suffix_max_adim);
  }

  // Step 1: Upload only input descriptors + 4B non-DM counter; place the 458 KiB
  // output-only non-DM inline slot array at the tail so it costs 0 bytes H2D.
  std::size_t ccur = 0;
  const std::size_t off_dlbase = ccur;
  if (need_stage_a_scatter) {
    ccur = align256_offset(ccur + h_dl_base_off.size() * sizeof(int));
  }
  const std::size_t off_med = ccur;
  if (!sort_plan.med_grids.empty()) {
    ccur = align256_offset(ccur + sort_plan.med_grids.size() * sizeof(MedSortGridDescPOD));
  }
  const std::size_t off_big = ccur;
  if (!sort_plan.big_grids.empty()) {
    ccur = align256_offset(ccur + sort_plan.big_grids.size() * sizeof(BigSortGridDescPOD));
  }
  const std::size_t off_bwg = ccur;
  if (!sort_plan.big_warp_grid.empty()) {
    ccur = align256_offset(ccur + sort_plan.big_warp_grid.size() * sizeof(int));
  }
  const std::size_t off_ro = ccur;
  ccur = align256_offset(ccur + h_rel_offs.size() * sizeof(int));
  const std::size_t off_gl = ccur;
  ccur = align256_offset(ccur + h_grid_lvls.size() * sizeof(std::int8_t));
  const std::size_t off_ndm_cnt = ccur;
  ccur = align256_offset(ccur + sizeof(int));
  const std::size_t off_ndm_inl = ccur;
  const std::size_t upload_bytes = off_ndm_inl;
  ccur = align256_offset(ccur + static_cast<std::size_t>(kInlineNonDmCap) * sizeof(NonDmSlotPOD));

  // Populate pinned host staging buffer and upload only input tables + zeroed counter.
  enzo::device_pool::ScopedStagingBuffer cstage(ccur);
  auto *hc = static_cast<std::uint8_t *>(cstage.host());
  if (need_stage_a_scatter) {
    std::memcpy(hc + off_dlbase, h_dl_base_off.data(), h_dl_base_off.size() * sizeof(int));
  }
  if (!sort_plan.med_grids.empty()) {
    std::memcpy(hc + off_med, sort_plan.med_grids.data(),
                sort_plan.med_grids.size() * sizeof(MedSortGridDescPOD));
  }
  if (!sort_plan.big_grids.empty()) {
    std::memcpy(hc + off_big, sort_plan.big_grids.data(),
                sort_plan.big_grids.size() * sizeof(BigSortGridDescPOD));
  }
  if (!sort_plan.big_warp_grid.empty()) {
    std::memcpy(hc + off_bwg, sort_plan.big_warp_grid.data(),
                sort_plan.big_warp_grid.size() * sizeof(int));
  }
  std::memcpy(hc + off_ro, h_rel_offs.data(), h_rel_offs.size() * sizeof(int));
  std::memcpy(hc + off_gl, h_grid_lvls.data(), h_grid_lvls.size() * sizeof(std::int8_t));
  std::memset(hc + off_ndm_cnt, 0, sizeof(int));
  cstage.upload(upload_bytes, prm.min_level, enzo::target::FieldGroupIndex::kCount);

  auto *dc_mut = static_cast<std::uint8_t *>(cstage.device());
  const auto *dc = static_cast<const std::uint8_t *>(dc_mut);
  int *d_ndm_cnt = reinterpret_cast<int *>(dc_mut + off_ndm_cnt);
  NonDmSlotPOD *d_ndm_inl = reinterpret_cast<NonDmSlotPOD *>(dc_mut + off_ndm_inl);
  const int *d_dlbase = reinterpret_cast<const int *>(dc + off_dlbase);
  const MedSortGridDescPOD *d_md = reinterpret_cast<const MedSortGridDescPOD *>(dc + off_med);
  const BigSortGridDescPOD *d_bd = reinterpret_cast<const BigSortGridDescPOD *>(dc + off_big);
  const int *d_bwg = reinterpret_cast<const int *>(dc + off_bwg);
  const int *d_ro = reinterpret_cast<const int *>(dc + off_ro);
  const std::int8_t *d_gl = reinterpret_cast<const std::int8_t *>(dc + off_gl);

  // Step 2: Upload received wire particles (when any) and place into Stage-A slots.
  std::optional<enzo::device_pool::ScopedStagingBuffer> recv_stage;
  const ParticleWirePOD *d_rw = nullptr;
  if (prm.n_recv > 0) {
    const std::size_t off_rw = align256_offset(static_cast<std::size_t>(prm.n_recv) * sizeof(int));
    const std::size_t rbytes =
        align256_offset(off_rw + static_cast<std::size_t>(prm.n_recv) * sizeof(ParticleWirePOD));
    recv_stage.emplace(rbytes);
    auto *hr = static_cast<std::uint8_t *>(recv_stage->host());
    std::memcpy(hr, h_recv_pos.data(), static_cast<std::size_t>(prm.n_recv) * sizeof(int));
    std::memcpy(hr + off_rw, recv_wire.data(),
                static_cast<std::size_t>(prm.n_recv) * sizeof(ParticleWirePOD));
    recv_stage->upload(rbytes, prm.min_level, enzo::target::FieldGroupIndex::kParticles);
#if defined(ENZO_GPU_GRAPHS)
    enzo::graph::sync_active_backend_if_dirty();
#endif
    const auto *dr = static_cast<const std::uint8_t *>(recv_stage->device());
    const int *d_rpos = reinterpret_cast<const int *>(dr);
    d_rw = reinterpret_cast<const ParticleWirePOD *>(dr + off_rw);
    const int nr_in = prm.n_recv;
    const int n_old_in = prm.n_old;
#pragma omp target teams distribute parallel for thread_limit(256) device(dev) \
    is_device_ptr(d_stage_a, d_rpos) firstprivate(nr_in, n_old_in)
    for (int r = 0; r < nr_in; ++r) {
      d_stage_a[d_rpos[r]] = n_old_in + r;
    }
  }

  // Step 3: Stage-A warp-matched deterministic arrival-order scatter.
#if defined(ENZO_GPU_GRAPHS)
  enzo::graph::sync_active_backend_if_dirty();
#endif
  if (prm.single_grid_no_recv) {
    const int n_in = prm.n_old;
#pragma omp target teams distribute parallel for thread_limit(256) device(dev) \
    is_device_ptr(d_stage_a) firstprivate(n_in)
    for (int s = 0; s < n_in; ++s) {
      d_stage_a[s] = s;
    }
  } else if (need_stage_a_scatter) {
    const int n_sa_blocks = (prm.b_eff + 7) / 8;
    const int n_sa_thr = n_sa_blocks * 256;
    const int beff = prm.b_eff;
    const int clen = prm.chunk_len;
    const int n_in = prm.n_old;
    const int G = prm.num_loc_grids_table;
    const int check_remote = prm.check_remote;
    const int my_proc = prm.my_proc;
    const int *d_dst = idx_bufs.d_dst;
    const int *d_gprocs = idx_bufs.d_gprocs;
    int *d_bhist = idx_bufs.d_bhist;
#pragma omp target teams distribute parallel for num_teams(n_sa_blocks) thread_limit(256) \
    device(dev) is_device_ptr(d_dst, d_dlbase, d_gprocs, d_bhist, d_stage_a)              \
    firstprivate(n_sa_thr, beff, clen, n_in, G, check_remote, my_proc)
    for (int gtid = 0; gtid < n_sa_thr; ++gtid) {
      stage_a_scatter_team_body(gtid >> 8, gtid & 255, beff, clen, n_in, G, check_remote, my_proc,
                                d_dst, d_dlbase, d_gprocs, d_bhist, d_stage_a);
    }
  }

  // Step 4: Stage-B 2-tier Morton radix sort, then fused multi-channel gather permute.
  if (!sort_plan.med_grids.empty() || !sort_plan.big_grids.empty()) {
    run_gpu_stage_b_morton_sort(prm, sort_plan, idx_bufs.d_morton, d_rw, d_md, d_bd, d_bwg,
                                d_stage_a);
  }
  // Step 5: Two-tier inline non-DM download: fetch count + first kInlineNonDmFastDownload slots
  // asynchronously at the tail of direct gather->writeback when active (0 extra syncs!).
  const std::size_t fast_dl_bytes =
      align256_offset((off_ndm_inl - off_ndm_cnt) +
                      static_cast<std::size_t>(kInlineNonDmFastDownload) * sizeof(NonDmSlotPOD));
  const bool fast_dl_done = run_gpu_gather_permute_channels(
      prm, ch, d_stage_a, idx_bufs.d_mass_scale, d_rw, d_ro, d_gl, d_ndm_cnt, d_ndm_inl,
      hc + off_ndm_cnt, dc_mut + off_ndm_cnt, fast_dl_bytes);
  if (!fast_dl_done) {
    cstage.download_slice(off_ndm_cnt, fast_dl_bytes, prm.min_level,
                          enzo::target::FieldGroupIndex::kCount);
  }
  const int non_dm_cnt = *reinterpret_cast<const int *>(hc + off_ndm_cnt);
  non_dm_cnt_out = non_dm_cnt;
  if (non_dm_cnt <= kInlineNonDmCap) {
    if (non_dm_cnt > kInlineNonDmFastDownload) {
      const std::size_t tail_off =
          off_ndm_inl + static_cast<std::size_t>(kInlineNonDmFastDownload) * sizeof(NonDmSlotPOD);
      const std::size_t tail_bytes =
          static_cast<std::size_t>(non_dm_cnt - kInlineNonDmFastDownload) * sizeof(NonDmSlotPOD);
      cstage.download_slice(tail_off, tail_bytes, prm.min_level,
                            enzo::target::FieldGroupIndex::kCount);
    }
    const auto *inl_ptr = reinterpret_cast<const NonDmSlotPOD *>(hc + off_ndm_inl);
    std::memcpy(non_dm_inline_out, inl_ptr,
                static_cast<std::size_t>(std::max(0, non_dm_cnt)) * sizeof(NonDmSlotPOD));
    apply_inline_non_dm_to_host(prm, h_rel_offs, h_grid_lvls, non_dm_cnt, inl_ptr, non_dm_target);
    return true;
  }

  const auto grp = enzo::target::FieldGroupIndex::kParticles;
  enzo::device_pool::memcpy_d2h(non_dm_target.h_id + prm.sb, ch.id + prm.sb,
                                n_new_sz * sizeof(PINT), prm.min_level, grp);
  enzo::device_pool::memcpy_d2h(non_dm_target.h_type + prm.sb, ch.type + prm.sb,
                                n_new_sz * sizeof(int), prm.min_level, grp);
  did_full_id_type_d2h_out = true;
#endif
  return false;
}

namespace {

// Scatter n_old local suffix entries of one SoA channel from d_src_base into d_tmp
// using per-particle destination offsets d_perm_dst (negative entries are skipped).
template <typename T>
void permute_local_channel_device(T *d_tmp, const T *d_src_base, const int *d_perm_dst,
                                  int n_old) noexcept {
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
  if (enzo::target::gpu_active()) {
    if (enzo::target::unified_memory_compiled()) {
#pragma omp target teams distribute parallel for thread_limit(256)
      for (int s = 0; s < n_old; ++s) {
        const int dst = d_perm_dst[s];
        if (dst >= 0) {
          d_tmp[dst] = d_src_base[s];
        }
      }
      return;
    }
#pragma omp target teams distribute parallel for thread_limit(256) \
    is_device_ptr(d_tmp, d_src_base, d_perm_dst)
    for (int s = 0; s < n_old; ++s) {
      const int dst = d_perm_dst[s];
      if (dst >= 0) {
        d_tmp[dst] = d_src_base[s];
      }
    }
    return;
  }
#endif
  for (int s = 0; s < n_old; ++s) {
    const int dst = d_perm_dst[s];
    if (dst >= 0) {
      d_tmp[dst] = d_src_base[s];
    }
  }
}

// Scatter n_old local particle masses from d_src_base into d_tmp via d_perm_dst while
// multiplying each particle's mass density by its exact AMR level-crossing ratio d_scale.
void permute_scaled_mass_device(Real *d_tmp, const Real *d_src_base, const Real *d_scale,
                                const int *d_perm_dst, int n_old) noexcept {
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
  if (enzo::target::gpu_active()) {
    if (enzo::target::unified_memory_compiled()) {
#pragma omp target teams distribute parallel for thread_limit(256)
      for (int s = 0; s < n_old; ++s) {
        const int dst = d_perm_dst[s];
        if (dst >= 0) {
          d_tmp[dst] = d_src_base[s] * d_scale[s];
        }
      }
      return;
    }
#pragma omp target teams distribute parallel for thread_limit(256) \
    is_device_ptr(d_tmp, d_src_base, d_scale, d_perm_dst)
    for (int s = 0; s < n_old; ++s) {
      const int dst = d_perm_dst[s];
      if (dst >= 0) {
        d_tmp[dst] = d_src_base[s] * d_scale[s];
      }
    }
    return;
  }
#endif
  for (int s = 0; s < n_old; ++s) {
    const int dst = d_perm_dst[s];
    if (dst >= 0) {
      d_tmp[dst] = d_src_base[s] * d_scale[s];
    }
  }
}

}  // namespace

// Packs `n_rem` off-rank particles indexed by suffix-relative slot list `d_rem_slots`
// directly from device SoA channels into `d_wire`, optionally applying device mass scaling.
void launch_gpu_pack_remote_wire_by_slots(int n_rem, int ndim, int nattr, int sb,
                                          const int *d_rem_slots, ParticleWirePOD *d_wire,
                                          const Real *d_ms_dev, const DeviceParticleChannels &ch) {
  static_assert(MAX_NUMBER_OF_PARTICLE_ATTRIBUTES <= 7,
                "Extend device attribute pointers if MAX_NUMBER_OF_PARTICLE_ATTRIBUTES > 7");
  if (n_rem <= 0) {
    return;
  }
  // Offset all device SoA pointers by suffix start `sb` before launching the gather kernel.
  const Coord *d_px = ch.pos[0] + sb;
  const Coord *d_py = (ndim > 1 && ch.pos[1] != nullptr) ? (ch.pos[1] + sb) : nullptr;
  const Coord *d_pz = (ndim > 2 && ch.pos[2] != nullptr) ? (ch.pos[2] + sb) : nullptr;
  const Real *d_vx = ch.vel[0] + sb;
  const Real *d_vy = (ndim > 1 && ch.vel[1] != nullptr) ? (ch.vel[1] + sb) : nullptr;
  const Real *d_vz = (ndim > 2 && ch.vel[2] != nullptr) ? (ch.vel[2] + sb) : nullptr;
  const Real *d_m = ch.mass + sb;
  const PINT *d_id = ch.id + sb;
  const int *d_tp = ch.type + sb;
  const Real *d_a0 = attr_channel_at<0>(ch, sb, nattr);
  const Real *d_a1 = attr_channel_at<1>(ch, sb, nattr);
  const Real *d_a2 = attr_channel_at<2>(ch, sb, nattr);
  const Real *d_a3 = attr_channel_at<3>(ch, sb, nattr);
  const Real *d_a4 = attr_channel_at<4>(ch, sb, nattr);
  const Real *d_a5 = attr_channel_at<5>(ch, sb, nattr);
  const Real *d_a6 = attr_channel_at<6>(ch, sb, nattr);

  // Gather each off-rank slot into a contiguous ParticleWirePOD output record on GPU.
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
#pragma omp target teams distribute parallel for is_device_ptr(                                   \
        d_rem_slots, d_wire, d_px, d_py, d_pz, d_vx, d_vy, d_vz, d_m, d_ms_dev, d_id, d_tp, d_a0, \
            d_a1, d_a2, d_a3, d_a4, d_a5, d_a6)
#endif
  for (int r = 0; r < n_rem; ++r) {
    const int s = d_rem_slots[r];
    ParticleWirePOD w{};
    w.pos[0] = d_px[s];
    w.pos[1] = (ndim > 1 && d_py != nullptr) ? d_py[s] : Coord(0);
    w.pos[2] = (ndim > 2 && d_pz != nullptr) ? d_pz[s] : Coord(0);
    w.vel[0] = d_vx[s];
    w.vel[1] = (ndim > 1 && d_vy != nullptr) ? d_vy[s] : Real(0);
    w.vel[2] = (ndim > 2 && d_vz != nullptr) ? d_vz[s] : Real(0);
    w.mass = (d_ms_dev != nullptr) ? (d_m[s] * d_ms_dev[s]) : d_m[s];
    w.id = d_id[s];
    w.type = d_tp[s];
    if (nattr > 0 && d_a0 != nullptr) {
      wire_attr_set<0>(w, d_a0[s]);
    }
    if (nattr > 1 && d_a1 != nullptr) {
      wire_attr_set<1>(w, d_a1[s]);
    }
    if (nattr > 2 && d_a2 != nullptr) {
      wire_attr_set<2>(w, d_a2[s]);
    }
    if (nattr > 3 && d_a3 != nullptr) {
      wire_attr_set<3>(w, d_a3[s]);
    }
    if (nattr > 4 && d_a4 != nullptr) {
      wire_attr_set<4>(w, d_a4[s]);
    }
    if (nattr > 5 && d_a5 != nullptr) {
      wire_attr_set<5>(w, d_a5[s]);
    }
    if (nattr > 6 && d_a6 != nullptr) {
      wire_attr_set<6>(w, d_a6[s]);
    }
    d_wire[r] = w;
  }
}

// Single-grid identity fast path: scales device particle masses in-place and stamps uniform
// grid index `sg_val` and level `gl_val` across `[sb, sb + n_in)` without permuting channels.
void launch_gpu_identity_single_grid_update([[maybe_unused]] int n_in, [[maybe_unused]] int sb,
                                            [[maybe_unused]] int sg_val,
                                            [[maybe_unused]] std::int8_t gl_val,
                                            [[maybe_unused]] const Real *d_ms,
                                            [[maybe_unused]] const DeviceParticleChannels &ch) {
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
  if (n_in <= 0) {
    return;
  }
  Real *d_m = ch.mass + sb;
  int *d_lg_dst = ch.local_grid_idx + sb;
  std::int8_t *d_lv_dst = ch.level + sb;
  const int dev = enzo::target::target_device();
#pragma omp target teams distribute parallel for thread_limit(256) device(dev) \
    is_device_ptr(d_m, d_ms, d_lg_dst, d_lv_dst) firstprivate(n_in, sg_val, gl_val)
  for (int i = 0; i < n_in; ++i) {
    d_m[i] *= d_ms[i];
    d_lg_dst[i] = sg_val;
    d_lv_dst[i] = gl_val;
  }
#endif
}

// ============================================================================
// run_gpu_scatter_permute_channels
//
// Purpose:
//   Applies host-computed scatter permutation maps (`d_lp` for local suffix
//   particles and `d_rp` / `d_rw` for NBX-received wire particles) across all
//   device SoA particle channels (`pos`, `vel`, `mass`, `id`, `type`, and
//   attributes) while applying level-crossing mass scaling (`d_ms`).
//
// Algorithm Steps & VRAM Adaptivity:
//   Step 1: Single-slab fused scatter + copy-back when `g1_bytes + g2_bytes`
//           fits inside `max_fused_temp_bytes()`.
//   Step 2: Two-chunk fused scatter + copy-back (`{pos, id}` then
//           `{vel, mass, type, attr}`) when each group individually fits.
//   Step 3: Per-channel single-slab fallback via `permute_local_channel_device`
//           and `permute_scaled_mass_device` when VRAM cap is exceeded or
//           GPU offload is inactive.
// ============================================================================
void run_gpu_scatter_permute_channels(int sb, int n_old, int n_recv, int n_new_suffix, int ndim,
                                      int nattr, const int *d_lp, const Real *d_ms, const int *d_rp,
                                      const ParticleWirePOD *d_rw,
                                      const DeviceParticleChannels &ch) {
  static_assert(MAX_NUMBER_OF_PARTICLE_ATTRIBUTES <= 7,
                "Extend fused attribute pointers if MAX_NUMBER_OF_PARTICLE_ATTRIBUTES > 7");
  if (n_new_suffix <= 0) {
    return;
  }
  const std::size_t n_new_sz = static_cast<std::size_t>(n_new_suffix);
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
  // Size 256B-aligned temporary slab groups against the VRAM-adaptive cap.
  const std::size_t max_temp = max_fused_temp_bytes();
  const std::size_t coord_stride = align256_offset(n_new_sz * sizeof(Coord));
  const std::size_t real_stride = align256_offset(n_new_sz * sizeof(Real));
  const std::size_t pint_stride = align256_offset(n_new_sz * sizeof(PINT));
  const std::size_t int_stride = align256_offset(n_new_sz * sizeof(int));
  const std::size_t g1_bytes = static_cast<std::size_t>(ndim) * coord_stride + pint_stride;
  const std::size_t g2_bytes =
      static_cast<std::size_t>(ndim + 1 + nattr) * real_stride + int_stride;
  if ((n_old > 0 || n_recv > 0) && enzo::target::gpu_active() && g1_bytes <= max_temp &&
      g2_bytes <= max_temp) {
    Coord *d_px = ch.pos[0] + sb;
    Coord *d_py = (ndim > 1 && ch.pos[1] != nullptr) ? (ch.pos[1] + sb) : nullptr;
    Coord *d_pz = (ndim > 2 && ch.pos[2] != nullptr) ? (ch.pos[2] + sb) : nullptr;
    Real *d_vx = ch.vel[0] + sb;
    Real *d_vy = (ndim > 1 && ch.vel[1] != nullptr) ? (ch.vel[1] + sb) : nullptr;
    Real *d_vz = (ndim > 2 && ch.vel[2] != nullptr) ? (ch.vel[2] + sb) : nullptr;
    Real *d_m = ch.mass + sb;
    PINT *d_id = ch.id + sb;
    int *d_tp = ch.type + sb;
    Real *d_a0 = attr_channel_at<0>(ch, sb, nattr);
    Real *d_a1 = attr_channel_at<1>(ch, sb, nattr);
    Real *d_a2 = attr_channel_at<2>(ch, sb, nattr);
    Real *d_a3 = attr_channel_at<3>(ch, sb, nattr);
    Real *d_a4 = attr_channel_at<4>(ch, sb, nattr);
    Real *d_a5 = attr_channel_at<5>(ch, sb, nattr);
    Real *d_a6 = attr_channel_at<6>(ch, sb, nattr);

    // Step 1: Single-slab fused scatter across all channels when total scratch fits in cap.
    if (g1_bytes + g2_bytes <= max_temp) {
      enzo::staging::ScopedDeviceSlab d_all(g1_bytes + g2_bytes);
      auto *base = d_all.as<std::uint8_t>();
      std::size_t off = 0;
      auto *t_px = reinterpret_cast<Coord *>(base + off);
      off += coord_stride;
      auto *t_py = (ndim > 1) ? reinterpret_cast<Coord *>(base + off) : nullptr;
      if (ndim > 1)
        off += coord_stride;
      auto *t_pz = (ndim > 2) ? reinterpret_cast<Coord *>(base + off) : nullptr;
      if (ndim > 2)
        off += coord_stride;
      auto *t_id = reinterpret_cast<PINT *>(base + off);
      off += pint_stride;
      auto *t_vx = reinterpret_cast<Real *>(base + off);
      off += real_stride;
      auto *t_vy = (ndim > 1) ? reinterpret_cast<Real *>(base + off) : nullptr;
      if (ndim > 1)
        off += real_stride;
      auto *t_vz = (ndim > 2) ? reinterpret_cast<Real *>(base + off) : nullptr;
      if (ndim > 2)
        off += real_stride;
      auto *t_m = reinterpret_cast<Real *>(base + off);
      off += real_stride;
      auto *t_tp = reinterpret_cast<int *>(base + off);
      off += int_stride;
      auto *t_a0 = (nattr > 0) ? reinterpret_cast<Real *>(base + off) : nullptr;
      if (nattr > 0)
        off += real_stride;
      auto *t_a1 = (nattr > 1) ? reinterpret_cast<Real *>(base + off) : nullptr;
      if (nattr > 1)
        off += real_stride;
      auto *t_a2 = (nattr > 2) ? reinterpret_cast<Real *>(base + off) : nullptr;
      if (nattr > 2)
        off += real_stride;
      auto *t_a3 = (nattr > 3) ? reinterpret_cast<Real *>(base + off) : nullptr;
      if (nattr > 3)
        off += real_stride;
      auto *t_a4 = (nattr > 4) ? reinterpret_cast<Real *>(base + off) : nullptr;
      if (nattr > 4)
        off += real_stride;
      auto *t_a5 = (nattr > 5) ? reinterpret_cast<Real *>(base + off) : nullptr;
      if (nattr > 5)
        off += real_stride;
      auto *t_a6 = (nattr > 6) ? reinterpret_cast<Real *>(base + off) : nullptr;

      // Scatter local particles into temporary slab while applying level-crossing mass scaling.
      if (n_old > 0) {
#pragma omp target teams distribute parallel for thread_limit(256)                                 \
    is_device_ptr(d_lp, d_ms, d_px, d_py, d_pz, d_id, d_vx, d_vy, d_vz, d_m, d_tp, d_a0, d_a1,     \
                      d_a2, d_a3, d_a4, d_a5, d_a6, t_px, t_py, t_pz, t_id, t_vx, t_vy, t_vz, t_m, \
                      t_tp, t_a0, t_a1, t_a2, t_a3, t_a4, t_a5, t_a6)
        for (int s = 0; s < n_old; ++s) {
          const int dst = d_lp[s];
          if (dst >= 0) {
            t_px[dst] = d_px[s];
            if (ndim > 1 && d_py != nullptr)
              t_py[dst] = d_py[s];
            if (ndim > 2 && d_pz != nullptr)
              t_pz[dst] = d_pz[s];
            t_id[dst] = d_id[s];
            t_vx[dst] = d_vx[s];
            if (ndim > 1 && d_vy != nullptr)
              t_vy[dst] = d_vy[s];
            if (ndim > 2 && d_vz != nullptr)
              t_vz[dst] = d_vz[s];
            t_m[dst] = d_m[s] * d_ms[s];
            t_tp[dst] = d_tp[s];
            if (nattr > 0 && d_a0 != nullptr)
              t_a0[dst] = d_a0[s];
            if (nattr > 1 && d_a1 != nullptr)
              t_a1[dst] = d_a1[s];
            if (nattr > 2 && d_a2 != nullptr)
              t_a2[dst] = d_a2[s];
            if (nattr > 3 && d_a3 != nullptr)
              t_a3[dst] = d_a3[s];
            if (nattr > 4 && d_a4 != nullptr)
              t_a4[dst] = d_a4[s];
            if (nattr > 5 && d_a5 != nullptr)
              t_a5[dst] = d_a5[s];
            if (nattr > 6 && d_a6 != nullptr)
              t_a6[dst] = d_a6[s];
          }
        }
      }
      // Scatter NBX-received wire particles into their assigned suffix destination slots.
      if (n_recv > 0) {
#pragma omp target teams distribute parallel for thread_limit(256)                             \
    is_device_ptr(d_rp, d_rw, t_px, t_py, t_pz, t_id, t_vx, t_vy, t_vz, t_m, t_tp, t_a0, t_a1, \
                      t_a2, t_a3, t_a4, t_a5, t_a6)
        for (int r = 0; r < n_recv; ++r) {
          const int dst = d_rp[r];
          const ParticleWirePOD w = d_rw[r];
          t_px[dst] = w.pos[0];
          if (ndim > 1 && t_py != nullptr)
            t_py[dst] = w.pos[1];
          if (ndim > 2 && t_pz != nullptr)
            t_pz[dst] = w.pos[2];
          t_id[dst] = w.id;
          t_vx[dst] = w.vel[0];
          if (ndim > 1 && t_vy != nullptr)
            t_vy[dst] = w.vel[1];
          if (ndim > 2 && t_vz != nullptr)
            t_vz[dst] = w.vel[2];
          t_m[dst] = w.mass;
          t_tp[dst] = w.type;
          if (nattr > 0 && t_a0 != nullptr)
            t_a0[dst] = wire_attr_get<0>(w);
          if (nattr > 1 && t_a1 != nullptr)
            t_a1[dst] = wire_attr_get<1>(w);
          if (nattr > 2 && t_a2 != nullptr)
            t_a2[dst] = wire_attr_get<2>(w);
          if (nattr > 3 && t_a3 != nullptr)
            t_a3[dst] = wire_attr_get<3>(w);
          if (nattr > 4 && t_a4 != nullptr)
            t_a4[dst] = wire_attr_get<4>(w);
          if (nattr > 5 && t_a5 != nullptr)
            t_a5[dst] = wire_attr_get<5>(w);
          if (nattr > 6 && t_a6 != nullptr)
            t_a6[dst] = wire_attr_get<6>(w);
        }
      }
      // Copy all permuted channels from the temporary slab back into device SoA buffers.
#pragma omp target teams distribute parallel for thread_limit(256)                                 \
    is_device_ptr(d_px, d_py, d_pz, d_id, d_vx, d_vy, d_vz, d_m, d_tp, d_a0, d_a1, d_a2, d_a3,     \
                      d_a4, d_a5, d_a6, t_px, t_py, t_pz, t_id, t_vx, t_vy, t_vz, t_m, t_tp, t_a0, \
                      t_a1, t_a2, t_a3, t_a4, t_a5, t_a6)
      for (int i = 0; i < n_new_suffix; ++i) {
        d_px[i] = t_px[i];
        if (ndim > 1 && d_py != nullptr)
          d_py[i] = t_py[i];
        if (ndim > 2 && d_pz != nullptr)
          d_pz[i] = t_pz[i];
        d_id[i] = t_id[i];
        d_vx[i] = t_vx[i];
        if (ndim > 1 && d_vy != nullptr)
          d_vy[i] = t_vy[i];
        if (ndim > 2 && d_vz != nullptr)
          d_vz[i] = t_vz[i];
        d_m[i] = t_m[i];
        d_tp[i] = t_tp[i];
        if (nattr > 0 && d_a0 != nullptr)
          d_a0[i] = t_a0[i];
        if (nattr > 1 && d_a1 != nullptr)
          d_a1[i] = t_a1[i];
        if (nattr > 2 && d_a2 != nullptr)
          d_a2[i] = t_a2[i];
        if (nattr > 3 && d_a3 != nullptr)
          d_a3[i] = t_a3[i];
        if (nattr > 4 && d_a4 != nullptr)
          d_a4[i] = t_a4[i];
        if (nattr > 5 && d_a5 != nullptr)
          d_a5[i] = t_a5[i];
        if (nattr > 6 && d_a6 != nullptr)
          d_a6[i] = t_a6[i];
      }
      return;
    }

    // Step 2: Two-chunk 4-launch fused permutation bounded by max_fused_temp_bytes.
    enzo::staging::ScopedDeviceSlab d_chunk(std::max(g1_bytes, g2_bytes));
    auto *base = d_chunk.as<std::uint8_t>();
    {
      // Chunk 1: Permute positions and particle IDs.
      std::size_t off = 0;
      auto *t_px = reinterpret_cast<Coord *>(base + off);
      off += coord_stride;
      auto *t_py = (ndim > 1) ? reinterpret_cast<Coord *>(base + off) : nullptr;
      if (ndim > 1)
        off += coord_stride;
      auto *t_pz = (ndim > 2) ? reinterpret_cast<Coord *>(base + off) : nullptr;
      if (ndim > 2)
        off += coord_stride;
      auto *t_id = reinterpret_cast<PINT *>(base + off);
      if (n_old > 0) {
#pragma omp target teams distribute parallel for thread_limit(256) \
    is_device_ptr(d_lp, d_px, d_py, d_pz, d_id, t_px, t_py, t_pz, t_id)
        for (int s = 0; s < n_old; ++s) {
          const int dst = d_lp[s];
          if (dst >= 0) {
            t_px[dst] = d_px[s];
            if (ndim > 1 && d_py != nullptr)
              t_py[dst] = d_py[s];
            if (ndim > 2 && d_pz != nullptr)
              t_pz[dst] = d_pz[s];
            t_id[dst] = d_id[s];
          }
        }
      }
      if (n_recv > 0) {
#pragma omp target teams distribute parallel for thread_limit(256) \
    is_device_ptr(d_rp, d_rw, t_px, t_py, t_pz, t_id)
        for (int r = 0; r < n_recv; ++r) {
          const int dst = d_rp[r];
          const ParticleWirePOD w = d_rw[r];
          t_px[dst] = w.pos[0];
          if (ndim > 1 && t_py != nullptr)
            t_py[dst] = w.pos[1];
          if (ndim > 2 && t_pz != nullptr)
            t_pz[dst] = w.pos[2];
          t_id[dst] = w.id;
        }
      }
      // Copy Chunk 1 (positions + IDs) back into device SoA buffers.
#pragma omp target teams distribute parallel for thread_limit(256) \
    is_device_ptr(d_px, d_py, d_pz, d_id, t_px, t_py, t_pz, t_id)
      for (int i = 0; i < n_new_suffix; ++i) {
        d_px[i] = t_px[i];
        if (ndim > 1 && d_py != nullptr)
          d_py[i] = t_py[i];
        if (ndim > 2 && d_pz != nullptr)
          d_pz[i] = t_pz[i];
        d_id[i] = t_id[i];
      }
    }
    {
      // Chunk 2: Permute velocities, level-scaled mass, type, and attributes.
      std::size_t off = 0;
      auto *t_vx = reinterpret_cast<Real *>(base + off);
      off += real_stride;
      auto *t_vy = (ndim > 1) ? reinterpret_cast<Real *>(base + off) : nullptr;
      if (ndim > 1)
        off += real_stride;
      auto *t_vz = (ndim > 2) ? reinterpret_cast<Real *>(base + off) : nullptr;
      if (ndim > 2)
        off += real_stride;
      auto *t_m = reinterpret_cast<Real *>(base + off);
      off += real_stride;
      auto *t_tp = reinterpret_cast<int *>(base + off);
      off += int_stride;
      auto *t_a0 = (nattr > 0) ? reinterpret_cast<Real *>(base + off) : nullptr;
      if (nattr > 0)
        off += real_stride;
      auto *t_a1 = (nattr > 1) ? reinterpret_cast<Real *>(base + off) : nullptr;
      if (nattr > 1)
        off += real_stride;
      auto *t_a2 = (nattr > 2) ? reinterpret_cast<Real *>(base + off) : nullptr;
      if (nattr > 2)
        off += real_stride;
      auto *t_a3 = (nattr > 3) ? reinterpret_cast<Real *>(base + off) : nullptr;
      if (nattr > 3)
        off += real_stride;
      auto *t_a4 = (nattr > 4) ? reinterpret_cast<Real *>(base + off) : nullptr;
      if (nattr > 4)
        off += real_stride;
      auto *t_a5 = (nattr > 5) ? reinterpret_cast<Real *>(base + off) : nullptr;
      if (nattr > 5)
        off += real_stride;
      auto *t_a6 = (nattr > 6) ? reinterpret_cast<Real *>(base + off) : nullptr;
      // Scatter local velocity, level-scaled mass, type, and attribute channels into Chunk 2.
      if (n_old > 0) {
#pragma omp target teams distribute parallel for thread_limit(256)                             \
    is_device_ptr(d_lp, d_ms, d_vx, d_vy, d_vz, d_m, d_tp, d_a0, d_a1, d_a2, d_a3, d_a4, d_a5, \
                      d_a6, t_vx, t_vy, t_vz, t_m, t_tp, t_a0, t_a1, t_a2, t_a3, t_a4, t_a5, t_a6)
        for (int s = 0; s < n_old; ++s) {
          const int dst = d_lp[s];
          if (dst >= 0) {
            t_vx[dst] = d_vx[s];
            if (ndim > 1 && d_vy != nullptr)
              t_vy[dst] = d_vy[s];
            if (ndim > 2 && d_vz != nullptr)
              t_vz[dst] = d_vz[s];
            t_m[dst] = d_m[s] * d_ms[s];
            t_tp[dst] = d_tp[s];
            if (nattr > 0 && d_a0 != nullptr)
              t_a0[dst] = d_a0[s];
            if (nattr > 1 && d_a1 != nullptr)
              t_a1[dst] = d_a1[s];
            if (nattr > 2 && d_a2 != nullptr)
              t_a2[dst] = d_a2[s];
            if (nattr > 3 && d_a3 != nullptr)
              t_a3[dst] = d_a3[s];
            if (nattr > 4 && d_a4 != nullptr)
              t_a4[dst] = d_a4[s];
            if (nattr > 5 && d_a5 != nullptr)
              t_a5[dst] = d_a5[s];
            if (nattr > 6 && d_a6 != nullptr)
              t_a6[dst] = d_a6[s];
          }
        }
      }
      // Scatter NBX-received wire velocities, masses, types, and attributes into Chunk 2.
      if (n_recv > 0) {
#pragma omp target teams distribute parallel for thread_limit(256) is_device_ptr( \
        d_rp, d_rw, t_vx, t_vy, t_vz, t_m, t_tp, t_a0, t_a1, t_a2, t_a3, t_a4, t_a5, t_a6)
        for (int r = 0; r < n_recv; ++r) {
          const int dst = d_rp[r];
          const ParticleWirePOD w = d_rw[r];
          t_vx[dst] = w.vel[0];
          if (ndim > 1 && t_vy != nullptr)
            t_vy[dst] = w.vel[1];
          if (ndim > 2 && t_vz != nullptr)
            t_vz[dst] = w.vel[2];
          t_m[dst] = w.mass;
          t_tp[dst] = w.type;
          if (nattr > 0 && t_a0 != nullptr)
            t_a0[dst] = wire_attr_get<0>(w);
          if (nattr > 1 && t_a1 != nullptr)
            t_a1[dst] = wire_attr_get<1>(w);
          if (nattr > 2 && t_a2 != nullptr)
            t_a2[dst] = wire_attr_get<2>(w);
          if (nattr > 3 && t_a3 != nullptr)
            t_a3[dst] = wire_attr_get<3>(w);
          if (nattr > 4 && t_a4 != nullptr)
            t_a4[dst] = wire_attr_get<4>(w);
          if (nattr > 5 && t_a5 != nullptr)
            t_a5[dst] = wire_attr_get<5>(w);
          if (nattr > 6 && t_a6 != nullptr)
            t_a6[dst] = wire_attr_get<6>(w);
        }
      }
      // Copy Chunk 2 back into device SoA buffers.
#pragma omp target teams distribute parallel for thread_limit(256)                             \
    is_device_ptr(d_vx, d_vy, d_vz, d_m, d_tp, d_a0, d_a1, d_a2, d_a3, d_a4, d_a5, d_a6, t_vx, \
                      t_vy, t_vz, t_m, t_tp, t_a0, t_a1, t_a2, t_a3, t_a4, t_a5, t_a6)
      for (int i = 0; i < n_new_suffix; ++i) {
        d_vx[i] = t_vx[i];
        if (ndim > 1 && d_vy != nullptr)
          d_vy[i] = t_vy[i];
        if (ndim > 2 && d_vz != nullptr)
          d_vz[i] = t_vz[i];
        d_m[i] = t_m[i];
        d_tp[i] = t_tp[i];
        if (nattr > 0 && d_a0 != nullptr)
          d_a0[i] = t_a0[i];
        if (nattr > 1 && d_a1 != nullptr)
          d_a1[i] = t_a1[i];
        if (nattr > 2 && d_a2 != nullptr)
          d_a2[i] = t_a2[i];
        if (nattr > 3 && d_a3 != nullptr)
          d_a3[i] = t_a3[i];
        if (nattr > 4 && d_a4 != nullptr)
          d_a4[i] = t_a4[i];
        if (nattr > 5 && d_a5 != nullptr)
          d_a5[i] = t_a5[i];
        if (nattr > 6 && d_a6 != nullptr)
          d_a6[i] = t_a6[i];
      }
    }
    return;
  }
#endif

  // Step 3: Per-channel fallback when VRAM cap is exceeded or offload is disabled.
  const std::size_t max_chan_bytes =
      n_new_sz * std::max({sizeof(Coord), sizeof(Real), sizeof(PINT), sizeof(int)});
  enzo::staging::ScopedDeviceSlab d_tmp_slab(max_chan_bytes);
  void *d_tmp_raw = d_tmp_slab.raw();

  for (int d = 0; d < ndim; ++d) {
    {
      auto *d_tmp = static_cast<Coord *>(d_tmp_raw);
      if (n_old > 0) {
        permute_local_channel_device<Coord>(d_tmp, ch.pos[d] + sb, d_lp, n_old);
      }
      if (n_recv > 0) {
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
#pragma omp target teams distribute parallel for thread_limit(256) is_device_ptr(d_tmp, d_rp, d_rw)
#endif
        for (int r = 0; r < n_recv; ++r) {
          d_tmp[d_rp[r]] = d_rw[r].pos[d];
        }
      }
      enzo::device_pool::memcpy_d2d(ch.pos[d] + sb, d_tmp, n_new_sz * sizeof(Coord));
#if defined(ENZO_GPU_GRAPHS)
      enzo::graph::sync_active_backend_if_dirty();
#endif
    }
    {
      auto *d_tmp = static_cast<Real *>(d_tmp_raw);
      if (n_old > 0) {
        permute_local_channel_device<Real>(d_tmp, ch.vel[d] + sb, d_lp, n_old);
      }
      if (n_recv > 0) {
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
#pragma omp target teams distribute parallel for thread_limit(256) is_device_ptr(d_tmp, d_rp, d_rw)
#endif
        for (int r = 0; r < n_recv; ++r) {
          d_tmp[d_rp[r]] = d_rw[r].vel[d];
        }
      }
      enzo::device_pool::memcpy_d2d(ch.vel[d] + sb, d_tmp, n_new_sz * sizeof(Real));
#if defined(ENZO_GPU_GRAPHS)
      enzo::graph::sync_active_backend_if_dirty();
#endif
    }
  }
  // Permute mass (with level-crossing scaling), particle ID, type, and auxiliary attributes.
  {
    auto *d_tmp = static_cast<Real *>(d_tmp_raw);
    if (n_old > 0) {
      permute_scaled_mass_device(d_tmp, ch.mass + sb, d_ms, d_lp, n_old);
    }
    if (n_recv > 0) {
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
#pragma omp target teams distribute parallel for thread_limit(256) is_device_ptr(d_tmp, d_rp, d_rw)
#endif
      for (int r = 0; r < n_recv; ++r) {
        d_tmp[d_rp[r]] = d_rw[r].mass;
      }
    }
    enzo::device_pool::memcpy_d2d(ch.mass + sb, d_tmp, n_new_sz * sizeof(Real));
#if defined(ENZO_GPU_GRAPHS)
    enzo::graph::sync_active_backend_if_dirty();
#endif
  }
  {
    auto *d_tmp = static_cast<PINT *>(d_tmp_raw);
    if (n_old > 0) {
      permute_local_channel_device<PINT>(d_tmp, ch.id + sb, d_lp, n_old);
    }
    if (n_recv > 0) {
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
#pragma omp target teams distribute parallel for thread_limit(256) is_device_ptr(d_tmp, d_rp, d_rw)
#endif
      for (int r = 0; r < n_recv; ++r) {
        d_tmp[d_rp[r]] = d_rw[r].id;
      }
    }
    enzo::device_pool::memcpy_d2d(ch.id + sb, d_tmp, n_new_sz * sizeof(PINT));
#if defined(ENZO_GPU_GRAPHS)
    enzo::graph::sync_active_backend_if_dirty();
#endif
  }
  // Permute particle type and optional per-particle floating-point attribute channels.
  {
    auto *d_tmp = static_cast<int *>(d_tmp_raw);
    if (n_old > 0) {
      permute_local_channel_device<int>(d_tmp, ch.type + sb, d_lp, n_old);
    }
    if (n_recv > 0) {
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
#pragma omp target teams distribute parallel for thread_limit(256) is_device_ptr(d_tmp, d_rp, d_rw)
#endif
      for (int r = 0; r < n_recv; ++r) {
        d_tmp[d_rp[r]] = d_rw[r].type;
      }
    }
    enzo::device_pool::memcpy_d2d(ch.type + sb, d_tmp, n_new_sz * sizeof(int));
#if defined(ENZO_GPU_GRAPHS)
    enzo::graph::sync_active_backend_if_dirty();
#endif
  }
  for (int a = 0; a < nattr; ++a) {
    auto *d_tmp = static_cast<Real *>(d_tmp_raw);
    if (n_old > 0) {
      permute_local_channel_device<Real>(d_tmp, ch.attr[a] + sb, d_lp, n_old);
    }
    if (n_recv > 0) {
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
#pragma omp target teams distribute parallel for thread_limit(256) is_device_ptr(d_tmp, d_rp, d_rw)
#endif
      for (int r = 0; r < n_recv; ++r) {
        d_tmp[d_rp[r]] = d_rw[r].attr[a];
      }
    }
    enzo::device_pool::memcpy_d2d(ch.attr[a] + sb, d_tmp, n_new_sz * sizeof(Real));
#if defined(ENZO_GPU_GRAPHS)
    enzo::graph::sync_active_backend_if_dirty();
#endif
  }
}

// Populates device `local_grid_idx` and `level` arrays across `[sb, sb + n_new_suffix)` on GPU
// by binary-searching suffix CSR offsets `h_rel_offs`, avoiding bulk host-to-device metadata H2D.
// Returns true when executed on device; returns false when below threshold or offload is disabled.
bool launch_gpu_fill_grid_level_meta([[maybe_unused]] int sb, [[maybe_unused]] int n_new_suffix,
                                     [[maybe_unused]] int prefix_grids,
                                     [[maybe_unused]] int suffix_store_grids,
                                     [[maybe_unused]] int min_lvl,
                                     [[maybe_unused]] const std::vector<int> &h_rel_offs,
                                     [[maybe_unused]] const std::vector<std::int8_t> &h_grid_lvls,
                                     [[maybe_unused]] const DeviceParticleChannels &ch) {
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
  if (n_new_suffix >= 16384 && suffix_store_grids > 0) {
    enzo::staging::StagingPack fpack;
    const auto s_ro = fpack.reserve(h_rel_offs);
    const auto s_gl = fpack.reserve(h_grid_lvls);
    fpack.allocate();
    fpack.copy_in(s_ro, h_rel_offs);
    fpack.copy_in(s_gl, h_grid_lvls);
    fpack.upload(min_lvl, enzo::target::FieldGroupIndex::kParticles);
#if defined(ENZO_GPU_GRAPHS)
    enzo::graph::sync_active_backend_if_dirty();
#endif
    const int *d_ro = fpack.device_ptr(s_ro);
    const std::int8_t *d_gl = fpack.device_ptr(s_gl);
    int *d_lg_dst = ch.local_grid_idx + sb;
    std::int8_t *d_lv_dst = ch.level + sb;
    const int ng_suf = suffix_store_grids;
    const int pref_g = prefix_grids;
    const int n_fill = n_new_suffix;
    const int dev = enzo::target::target_device();
#pragma omp target teams distribute parallel for thread_limit(256) device(dev) \
    is_device_ptr(d_ro, d_gl, d_lg_dst, d_lv_dst) firstprivate(ng_suf, pref_g, n_fill)
    for (int dst = 0; dst < n_fill; ++dst) {
      int lo = 0;
      int hi = ng_suf;
      while (lo + 1 < hi) {
        const int mid = lo + ((hi - lo) >> 1);
        if (d_ro[mid] <= dst) {
          lo = mid;
        } else {
          hi = mid;
        }
      }
      d_lg_dst[dst] = pref_g + lo;
      d_lv_dst[dst] = d_gl[lo];
    }
    return true;
  }
#endif
  return false;
}

}  // namespace enzo::particles::rebin_detail
