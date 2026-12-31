/***********************************************************************
/
/  SINGLE-SOURCE LYMAN-WERNER OCTREE GPU DEVICE KERNELS
/
/  PURPOSE:
/    Shared POD descriptors and single-source device functions for the
/    Barnes-Hut LET GPU octree walk (Pass 1) and 4-cell X-pencil
/    Montgomery-inverted FP32 relative-proxy LW flux evaluation (Pass 2),
/    reused identically by both `Grid_AddH2DissociationFromSources.C`
/    (OpenMP target / host fallback) and `EnzoGraphKernels_Moray_Impl.h`
/    (direct CUDA/HIP/Level Zero stream-ordered blob dispatch).
/
************************************************************************/

#ifndef ENZO_RT_LW_DEVICE_KERNELS_H_
#define ENZO_RT_LW_DEVICE_KERNELS_H_

#if !defined(ENZO_GPU_GRAPH_DEVICE)
#include <cmath>
#include <cstddef>
#include <cstdint>
#endif

#include "EnzoBoxGeometry.h"
#include "EnzoDeviceIntrinsics.h"
#include "EnzoTarget.h"
#include "EnzoTypes.h"

namespace enzo::rt::lw_dev {

ENZO_BEGIN_DECLARE_TARGET

inline constexpr int kLwOctreeDfsStackCap = 128;

struct LWStarDesc {
  FLOAT px;
  FLOAT py;
  FLOAT pz;
  double kdr2;
};

struct LWGridDesc {
  Real *d_kdiss;
  FLOAT c0;
  FLOAT c1;
  FLOAT c2;
  FLOAT cw0;
  FLOAT cw1;
  FLOAT cw2;
  int gs0;
  int gs1;
  int gs2;
  int nx;
  int ny;
  int nz;
  int gd0;
  int gd1;
  int overwrite;
  int star_offset;
  int star_count;
};

struct LWGpuGridBox {
  FLOAT lo0;
  FLOAT lo1;
  FLOAT lo2;
  FLOAT hi0;
  FLOAT hi1;
  FLOAT hi2;
};

struct LETGpuOctreeNode {
  FLOAT px;
  FLOAT py;
  FLOAT pz;
  double eff_size_sq;
  std::int32_t children[8];
  std::int32_t leaf_begin;
  std::int32_t leaf_count;
  std::int32_t is_leaf;
  std::int32_t proxy_idx;
};

struct alignas(16) LWGpuRelProxy {
  float rx;
  float ry;
  float rz;
  float kdr2;
};

// Computes exact periodic minimum-image squared distance from point (px,py,pz)
// to axis-aligned box [lo, hi] in code coordinates.
ENZO_HD inline double min_periodic_dist_sq_pt_box_dev(FLOAT px, FLOAT py, FLOAT pz, FLOAT lo0,
                                                      FLOAT lo1, FLOAT lo2, FLOAT hi0, FLOAT hi1,
                                                      FLOAT hi2, FLOAT dw0, FLOAT dw1, FLOAT dw2,
                                                      bool p0, bool p1, bool p2) noexcept {
  double r2 = 0.0;
  if (lo0 <= hi0) {
    FLOAT dist = FLOAT(0.0);
    if (px < lo0) {
      dist = lo0 - px;
    } else if (px > hi0) {
      dist = px - hi0;
    }
    if (p0 && dist > FLOAT(0.0) && dw0 > FLOAT(0.0)) {
      const FLOAT alt = (px < lo0) ? ((px + dw0 > hi0) ? (px + dw0 - hi0) : FLOAT(0.0))
                                   : ((lo0 > px - dw0) ? (lo0 - (px - dw0)) : FLOAT(0.0));
      if (alt < dist) {
        dist = alt;
      }
    }
    const double dd = static_cast<double>(dist);
    r2 += dd * dd;
  }
  if (lo1 <= hi1) {
    FLOAT dist = FLOAT(0.0);
    if (py < lo1) {
      dist = lo1 - py;
    } else if (py > hi1) {
      dist = py - hi1;
    }
    if (p1 && dist > FLOAT(0.0) && dw1 > FLOAT(0.0)) {
      const FLOAT alt = (py < lo1) ? ((py + dw1 > hi1) ? (py + dw1 - hi1) : FLOAT(0.0))
                                   : ((lo1 > py - dw1) ? (lo1 - (py - dw1)) : FLOAT(0.0));
      if (alt < dist) {
        dist = alt;
      }
    }
    const double dd = static_cast<double>(dist);
    r2 += dd * dd;
  }
  if (lo2 <= hi2) {
    FLOAT dist = FLOAT(0.0);
    if (pz < lo2) {
      dist = lo2 - pz;
    } else if (pz > hi2) {
      dist = pz - hi2;
    }
    if (p2 && dist > FLOAT(0.0) && dw2 > FLOAT(0.0)) {
      const FLOAT alt = (pz < lo2) ? ((pz + dw2 > hi2) ? (pz + dw2 - hi2) : FLOAT(0.0))
                                   : ((lo2 > pz - dw2) ? (lo2 - (pz - dw2)) : FLOAT(0.0));
      if (alt < dist) {
        dist = alt;
      }
    }
    const double dd = static_cast<double>(dist);
    r2 += dd * dd;
  }
  return r2;
}

// Pass 1 single-grid Barnes-Hut octree DFS walk emitting FP64-centered FP32
// relative proxies into `d_rel[gi * mpg_i32 + ...]` and signed count (negative
// iff any proxy requires per-cell periodic wrapping in Pass 2).
ENZO_HD inline void lw_octree_walk_rel_item(
    std::int32_t gi, const LWGridDesc *d_grids, const LWGpuGridBox *d_boxes,
    const LETGpuOctreeNode *d_nodes, const LWStarDesc *d_unique, LWGpuRelProxy *d_rel,
    std::int32_t *d_proxy_cnts, std::int32_t mpg_i32, FLOAT dw0, FLOAT dw1, FLOAT dw2,
    std::uint8_t p0_u8, std::uint8_t p1_u8, std::uint8_t p2_u8, double theta_sq) noexcept {
  const bool p0 = (p0_u8 != 0u);
  const bool p1 = (p1_u8 != 0u);
  const bool p2 = (p2_u8 != 0u);
  const LWGpuGridBox bx = d_boxes[gi];
  const LWGridDesc gd = d_grids[gi];
  LWGpuRelProxy *out_rel = d_rel + static_cast<std::size_t>(gi) * static_cast<std::size_t>(mpg_i32);
  const double hx = 0.5 * static_cast<double>(gd.nx - 1) * static_cast<double>(gd.cw0);
  const double hy = 0.5 * static_cast<double>(gd.ny - 1) * static_cast<double>(gd.cw1);
  const double hz = 0.5 * static_cast<double>(gd.nz - 1) * static_cast<double>(gd.cw2);
  const double gcx = static_cast<double>(gd.c0) + hx;
  const double gcy = static_cast<double>(gd.c1) + hy;
  const double gcz = static_cast<double>(gd.c2) + hz;
  const double dw0_d = static_cast<double>(dw0);
  const double dw1_d = static_cast<double>(dw1);
  const double dw2_d = static_cast<double>(dw2);
  const double hdw0 = 0.5 * dw0_d;
  const double hdw1 = 0.5 * dw1_d;
  const double hdw2 = 0.5 * dw2_d;
  bool needs_wrap = false;
  std::int32_t cnt = 0;
  auto emit_proxy = [&](const LWStarDesc &st) noexcept {
    if (!(st.kdr2 > 0.0) || cnt >= mpg_i32) {
      return;
    }
    const double rx = enzo::geo::signed_min_image(static_cast<double>(st.px) - gcx, dw0_d, p0);
    const double ry = enzo::geo::signed_min_image(static_cast<double>(st.py) - gcy, dw1_d, p1);
    const double rz = enzo::geo::signed_min_image(static_cast<double>(st.pz) - gcz, dw2_d, p2);
    if ((p0 && fabs(rx) + hx >= hdw0) || (p1 && fabs(ry) + hy >= hdw1) ||
        (p2 && fabs(rz) + hz >= hdw2)) {
      needs_wrap = true;
    }
    out_rel[cnt++] = LWGpuRelProxy{static_cast<float>(rx), static_cast<float>(ry),
                                   static_cast<float>(rz), static_cast<float>(st.kdr2)};
  };
  std::int32_t stk[kLwOctreeDfsStackCap];
  int sp = 0;
  stk[sp++] = 0;
  while (sp > 0) {
    const std::int32_t nidx = stk[--sp];
    const LETGpuOctreeNode nd = d_nodes[nidx];
    bool open_it = false;
    if (nd.leaf_count > 1 && nd.eff_size_sq > 0.0) {
      const double min_d2 =
          min_periodic_dist_sq_pt_box_dev(nd.px, nd.py, nd.pz, bx.lo0, bx.lo1, bx.lo2, bx.hi0,
                                          bx.hi1, bx.hi2, dw0, dw1, dw2, p0, p1, p2);
      open_it = (min_d2 <= 0.0) || (nd.eff_size_sq > theta_sq * min_d2);
    }
    if (!open_it) {
      emit_proxy(d_unique[nd.proxy_idx]);
      continue;
    }
    if (nd.is_leaf != 0) {
      const std::int32_t i_end = nd.leaf_begin + nd.leaf_count;
      for (std::int32_t li = nd.leaf_begin; li < i_end; ++li) {
        emit_proxy(d_unique[li]);
      }
      continue;
    }
    for (int c = 7; c >= 0; --c) {
      if (nd.children[c] >= 0 && sp < kLwOctreeDfsStackCap) {
        stk[sp++] = nd.children[c];
      }
    }
  }
  d_proxy_cnts[gi] = needs_wrap ? -cnt : cnt;
}

// Computes softened 1/c0 and 1/c1 using 2-element Montgomery batch inversion
// routed through `enzo::device::batch_rcp_pair_f32`.
ENZO_HD inline void lw_rcp_pair_fp32(float c0, float c1, float &i0, float &i1) noexcept {
  enzo::device::batch_rcp_pair_f32(c0, c1, i0, i1);
}

// Computes softened 1/c0..1/c3 using 4-element batch reciprocal routed through
// `enzo::device::batch_rcp_quad_f32`.
ENZO_HD inline void lw_rcp_quad_fp32(float c0, float c1, float c2, float c3, float &i0, float &i1,
                                     float &i2, float &i3) noexcept {
  enzo::device::batch_rcp_quad_f32(c0, c1, c2, c3, i0, i1, i2, i3);
}

// Accumulates one proxy into 4 X-pencil cells using the quad-Montgomery
// reciprocal (1 SFU MUFU.RCP per 4 cells) while keeping `i0..i3 = 1/c0..1/c3`
// scaled before multiplying by `pr.kdr2` to avoid intermediate FP32 overflow
// or FTZ underflow.
ENZO_HD inline void lw_accum_x4_quad_montgomery_step(const LWGpuRelProxy &pr, float x0, float y_rel,
                                                     float z_rel, float cw0_f, float dil_l,
                                                     float &acc0, float &acc1, float &acc2,
                                                     float &acc3) noexcept {
  const float dy = y_rel - pr.ry;
  const float dz = z_rel - pr.rz;
  const float yz2 = fmaf(dy, dy, dz * dz);
  const float dx0 = x0 - pr.rx;
  const float dx1 = dx0 + cw0_f;
  const float dx2 = dx1 + cw0_f;
  const float dx3 = dx2 + cw0_f;
  const float c0 = fmaxf(fmaf(dx0, dx0, yz2), dil_l);
  const float c1 = fmaxf(fmaf(dx1, dx1, yz2), dil_l);
  const float c2 = fmaxf(fmaf(dx2, dx2, yz2), dil_l);
  const float c3 = fmaxf(fmaf(dx3, dx3, yz2), dil_l);
  const float p01 = c0 * c1;
  const float p23 = c2 * c3;
  const float p0123 = p01 * p23;
  if (p0123 >= 1.0e-30f && p0123 <= 1.0e30f) {
    const float inv4 = enzo::device::rcp_approx_f32(p0123);
    const float inv01 = p23 * inv4;
    const float inv23 = p01 * inv4;
    const float i0 = c1 * inv01;
    const float i1 = c0 * inv01;
    const float i2 = c3 * inv23;
    const float i3 = c2 * inv23;
    acc0 = fmaf(pr.kdr2, i0, acc0);
    acc1 = fmaf(pr.kdr2, i1, acc1);
    acc2 = fmaf(pr.kdr2, i2, acc2);
    acc3 = fmaf(pr.kdr2, i3, acc3);
  } else {
    float i0, i1, i2, i3;
    lw_rcp_quad_fp32(c0, c1, c2, c3, i0, i1, i2, i3);
    acc0 = fmaf(pr.kdr2, i0, acc0);
    acc1 = fmaf(pr.kdr2, i1, acc1);
    acc2 = fmaf(pr.kdr2, i2, acc2);
    acc3 = fmaf(pr.kdr2, i3, acc3);
  }
}

// Accumulates a chunk of `chunk_cnt` wrap-free relative proxies into 4 adjacent
// X-pencil cells sharing (y_rel, z_rel) and cell spacing cw0_f.
ENZO_HD inline void lw_accum_x4_chunk_nowrap(const LWGpuRelProxy *rps, std::int32_t chunk_cnt,
                                             float x0, float y_rel, float z_rel, float cw0_f,
                                             float dil_l, float &acc0, float &acc1, float &acc2,
                                             float &acc3,
                                             [[maybe_unused]] bool safe_mont2 = false) noexcept {
  if (dil_l >= 1.0e-30f) {
#if defined(ENZO_GPU_GRAPH_CUDA) && defined(__CUDACC__)
    // Quad-Montgomery reciprocal (1 SFU MUFU.RCP per 4 cells instead of 4, cutting SFU pressure
    // by 4x on Hopper's 8:1 FP32:SFU pipeline) with overflow/underflow fallback for star-core
    // cells where p0123 < 1e-30f.
    for (std::int32_t j = 0; j < chunk_cnt; ++j) {
      lw_accum_x4_quad_montgomery_step(rps[j], x0, y_rel, z_rel, cw0_f, dil_l, acc0, acc1, acc2,
                                       acc3);
    }
    return;
#endif
    for (std::int32_t j = 0; j < chunk_cnt; ++j) {
      const LWGpuRelProxy pr = rps[j];
      const float dy = y_rel - pr.ry;
      const float dz = z_rel - pr.rz;
      const float yz2 = fmaf(dy, dy, dz * dz);
      const float dx0 = x0 - pr.rx;
      const float dx1 = dx0 + cw0_f;
      const float dx2 = dx1 + cw0_f;
      const float dx3 = dx2 + cw0_f;
      const float r20 = fmaf(dx0, dx0, yz2);
      const float r21 = fmaf(dx1, dx1, yz2);
      const float r22 = fmaf(dx2, dx2, yz2);
      const float r23 = fmaf(dx3, dx3, yz2);
      const float c0 = (r20 < dil_l) ? dil_l : r20;
      const float c1 = (r21 < dil_l) ? dil_l : r21;
      const float c2 = (r22 < dil_l) ? dil_l : r22;
      const float c3 = (r23 < dil_l) ? dil_l : r23;
      float i0, i1, i2, i3;
      lw_rcp_quad_fp32(c0, c1, c2, c3, i0, i1, i2, i3);
      acc0 = fmaf(pr.kdr2, i0, acc0);
      acc1 = fmaf(pr.kdr2, i1, acc1);
      acc2 = fmaf(pr.kdr2, i2, acc2);
      acc3 = fmaf(pr.kdr2, i3, acc3);
    }
  } else if (dil_l > 0.0f) {
    for (std::int32_t j = 0; j < chunk_cnt; ++j) {
      const LWGpuRelProxy pr = rps[j];
      const float dy = y_rel - pr.ry;
      const float dz = z_rel - pr.rz;
      const float yz2 = dy * dy + dz * dz;
      const float dx0 = x0 - pr.rx;
      const float dx1 = dx0 + cw0_f;
      const float dx2 = dx1 + cw0_f;
      const float dx3 = dx2 + cw0_f;
      const float r20 = dx0 * dx0 + yz2;
      const float r21 = dx1 * dx1 + yz2;
      const float r22 = dx2 * dx2 + yz2;
      const float r23 = dx3 * dx3 + yz2;
      acc0 += pr.kdr2 / ((r20 < dil_l) ? dil_l : r20);
      acc1 += pr.kdr2 / ((r21 < dil_l) ? dil_l : r21);
      acc2 += pr.kdr2 / ((r22 < dil_l) ? dil_l : r22);
      acc3 += pr.kdr2 / ((r23 < dil_l) ? dil_l : r23);
    }
  } else {
    for (std::int32_t j = 0; j < chunk_cnt; ++j) {
      const LWGpuRelProxy pr = rps[j];
      const float dy = y_rel - pr.ry;
      const float dz = z_rel - pr.rz;
      const float yz2 = dy * dy + dz * dz;
      const float dx0 = x0 - pr.rx;
      const float dx1 = dx0 + cw0_f;
      const float dx2 = dx1 + cw0_f;
      const float dx3 = dx2 + cw0_f;
      const float r20 = dx0 * dx0 + yz2;
      const float r21 = dx1 * dx1 + yz2;
      const float r22 = dx2 * dx2 + yz2;
      const float r23 = dx3 * dx3 + yz2;
      if (r20 > 0.0f) {
        acc0 += pr.kdr2 / r20;
      }
      if (r21 > 0.0f) {
        acc1 += pr.kdr2 / r21;
      }
      if (r22 > 0.0f) {
        acc2 += pr.kdr2 / r22;
      }
      if (r23 > 0.0f) {
        acc3 += pr.kdr2 / r23;
      }
    }
  }
}

// Accumulates a chunk of `chunk_cnt` periodic-wrap relative proxies into 4
// adjacent X-pencil cells sharing (y_rel, z_rel).
ENZO_HD inline void lw_accum_x4_chunk_wrap(const LWGpuRelProxy *rps, std::int32_t chunk_cnt,
                                           float x0, float y_rel, float z_rel, float cw0_f,
                                           float dil_l, float dw0_f, float dw1_f, float dw2_f,
                                           bool p0, bool p1, bool p2, float &acc0, float &acc1,
                                           float &acc2, float &acc3) noexcept {
  for (std::int32_t j = 0; j < chunk_cnt; ++j) {
    const LWGpuRelProxy pr = rps[j];
    float fy = fabsf(y_rel - pr.ry);
    float fz = fabsf(z_rel - pr.rz);
    if (p1) {
      const float aw = dw1_f - fy;
      fy = (aw < fy) ? aw : fy;
    }
    if (p2) {
      const float aw = dw2_f - fz;
      fz = (aw < fz) ? aw : fz;
    }
    const float yz2 = fmaf(fy, fy, fz * fz);
    const float dx_base = x0 - pr.rx;
    float fx0 = fabsf(dx_base);
    float fx1 = fabsf(dx_base + cw0_f);
    float fx2 = fabsf(dx_base + 2.0f * cw0_f);
    float fx3 = fabsf(dx_base + 3.0f * cw0_f);
    if (p0) {
      const float aw0 = dw0_f - fx0;
      const float aw1 = dw0_f - fx1;
      const float aw2 = dw0_f - fx2;
      const float aw3 = dw0_f - fx3;
      fx0 = (aw0 < fx0) ? aw0 : fx0;
      fx1 = (aw1 < fx1) ? aw1 : fx1;
      fx2 = (aw2 < fx2) ? aw2 : fx2;
      fx3 = (aw3 < fx3) ? aw3 : fx3;
    }
    const float r20 = fmaf(fx0, fx0, yz2);
    const float r21 = fmaf(fx1, fx1, yz2);
    const float r22 = fmaf(fx2, fx2, yz2);
    const float r23 = fmaf(fx3, fx3, yz2);
    const float c0 = (r20 < dil_l) ? dil_l : r20;
    const float c1 = (r21 < dil_l) ? dil_l : r21;
    const float c2 = (r22 < dil_l) ? dil_l : r22;
    const float c3 = (r23 < dil_l) ? dil_l : r23;
    if (dil_l >= 1.0e-30f) {
      float i0, i1, i2, i3;
      lw_rcp_quad_fp32(c0, c1, c2, c3, i0, i1, i2, i3);
      acc0 = fmaf(pr.kdr2, i0, acc0);
      acc1 = fmaf(pr.kdr2, i1, acc1);
      acc2 = fmaf(pr.kdr2, i2, acc2);
      acc3 = fmaf(pr.kdr2, i3, acc3);
    } else {
      if (c0 > 0.0f) {
        acc0 += pr.kdr2 / c0;
      }
      if (c1 > 0.0f) {
        acc1 += pr.kdr2 / c1;
      }
      if (c2 > 0.0f) {
        acc2 += pr.kdr2 / c2;
      }
      if (c3 > 0.0f) {
        acc3 += pr.kdr2 / c3;
      }
    }
  }
}

// Single-source per-cell FP32 relative-proxy LW flux evaluation (shared by
// `Grid_AddH2DissociationFromSources.C` OpenMP offload / CPU fallback) using
// 4-way `batch_rcp_quad_f32` and `fast_rcp_f32` from `EnzoDeviceIntrinsics.h`.
ENZO_HD inline void lw_eval_rel_cell_item(std::int32_t grid_idx, std::int32_t aidx_i32,
                                          const LWGridDesc *d_grids, const std::uint8_t *d_ow,
                                          const LWGpuRelProxy *d_rel,
                                          const std::int32_t *d_proxy_cnts, std::int32_t mpg_i32,
                                          float dil_r2_f, float dw0_f, float dw1_f, float dw2_f,
                                          bool p0, bool p1, bool p2) noexcept {
  const LWGridDesc gd = d_grids[grid_idx];
  const int aidx = static_cast<int>(aidx_i32);
  const int nact = gd.nx * gd.ny * gd.nz;
  if (aidx < 0 || aidx >= nact) {
    return;
  }
  int ii = 0, jj = 0, kk = 0;
  enzo::geo::unflatten_3d_plane(aidx, gd.nx, gd.nx * gd.ny, ii, jj, kk);
  const std::size_t cell =
      enzo::geo::grid_offset_3d(ii + gd.gs0, jj + gd.gs1, kk + gd.gs2, gd.gd0, gd.gd1);
  const bool do_ow = (d_ow != nullptr) ? (d_ow[grid_idx] != 0u) : (gd.overwrite != 0);
  const std::int32_t raw_cnt = d_proxy_cnts[grid_idx];
  if (raw_cnt == 0) {
    if (do_ow) {
      gd.d_kdiss[cell] = Real(0.0);
    }
    return;
  }
  const float x_rel =
      (static_cast<float>(ii) - 0.5f * static_cast<float>(gd.nx - 1)) * static_cast<float>(gd.cw0);
  const float y_rel =
      (static_cast<float>(jj) - 0.5f * static_cast<float>(gd.ny - 1)) * static_cast<float>(gd.cw1);
  const float z_rel =
      (static_cast<float>(kk) - 0.5f * static_cast<float>(gd.nz - 1)) * static_cast<float>(gd.cw2);
  float acc = do_ow ? 0.0f : static_cast<float>(gd.d_kdiss[cell]);
  const LWGpuRelProxy *rps =
      d_rel + static_cast<std::size_t>(grid_idx) * static_cast<std::size_t>(mpg_i32);
  const float dil_l = dil_r2_f;
  if (raw_cnt > 0) {
    const std::int32_t cnt = raw_cnt;
    if (dil_l >= 1.0e-30f) {
      float acc0 = acc, acc1 = 0.0f, acc2 = 0.0f, acc3 = 0.0f;
      std::int32_t k = 0;
      for (; k + 3 < cnt; k += 4) {
        const LWGpuRelProxy p0_v = rps[k];
        const LWGpuRelProxy p1_v = rps[k + 1];
        const LWGpuRelProxy p2_v = rps[k + 2];
        const LWGpuRelProxy p3_v = rps[k + 3];
        const float dx0 = x_rel - p0_v.rx, dy0 = y_rel - p0_v.ry, dz0 = z_rel - p0_v.rz;
        const float dx1 = x_rel - p1_v.rx, dy1 = y_rel - p1_v.ry, dz1 = z_rel - p1_v.rz;
        const float dx2 = x_rel - p2_v.rx, dy2 = y_rel - p2_v.ry, dz2 = z_rel - p2_v.rz;
        const float dx3 = x_rel - p3_v.rx, dy3 = y_rel - p3_v.ry, dz3 = z_rel - p3_v.rz;
        const float r20 = fmaf(dx0, dx0, fmaf(dy0, dy0, dz0 * dz0));
        const float r21 = fmaf(dx1, dx1, fmaf(dy1, dy1, dz1 * dz1));
        const float r22 = fmaf(dx2, dx2, fmaf(dy2, dy2, dz2 * dz2));
        const float r23 = fmaf(dx3, dx3, fmaf(dy3, dy3, dz3 * dz3));
        const float c0 = (r20 < dil_l) ? dil_l : r20;
        const float c1 = (r21 < dil_l) ? dil_l : r21;
        const float c2 = (r22 < dil_l) ? dil_l : r22;
        const float c3 = (r23 < dil_l) ? dil_l : r23;
        float i0 = 0.0f, i1 = 0.0f, i2 = 0.0f, i3 = 0.0f;
        enzo::device::batch_rcp_quad_f32(c0, c1, c2, c3, i0, i1, i2, i3);
        acc0 = fmaf(p0_v.kdr2, i0, acc0);
        acc1 = fmaf(p1_v.kdr2, i1, acc1);
        acc2 = fmaf(p2_v.kdr2, i2, acc2);
        acc3 = fmaf(p3_v.kdr2, i3, acc3);
      }
      acc = (acc0 + acc1) + (acc2 + acc3);
      for (; k < cnt; ++k) {
        const LWGpuRelProxy pr = rps[k];
        const float dx = x_rel - pr.rx;
        const float dy = y_rel - pr.ry;
        const float dz = z_rel - pr.rz;
        const float r2 = fmaf(dx, dx, fmaf(dy, dy, dz * dz));
        const float r2c = (r2 < dil_l) ? dil_l : r2;
        acc = fmaf(pr.kdr2, enzo::device::fast_rcp_f32(r2c), acc);
      }
    } else if (dil_l > 0.0f) {
      for (std::int32_t k = 0; k < cnt; ++k) {
        const LWGpuRelProxy pr = rps[k];
        const float dx = x_rel - pr.rx;
        const float dy = y_rel - pr.ry;
        const float dz = z_rel - pr.rz;
        const float r2 = dx * dx + dy * dy + dz * dz;
        const float r2c = (r2 < dil_l) ? dil_l : r2;
        acc += pr.kdr2 / r2c;
      }
    } else {
      for (std::int32_t k = 0; k < cnt; ++k) {
        const LWGpuRelProxy pr = rps[k];
        const float dx = x_rel - pr.rx;
        const float dy = y_rel - pr.ry;
        const float dz = z_rel - pr.rz;
        const float r2 = dx * dx + dy * dy + dz * dz;
        if (r2 > 0.0f) {
          acc += pr.kdr2 / r2;
        }
      }
    }
  } else {
    const std::int32_t cnt = -raw_cnt;
    for (std::int32_t k = 0; k < cnt; ++k) {
      const LWGpuRelProxy pr = rps[k];
      float fx = fabsf(x_rel - pr.rx);
      float fy = fabsf(y_rel - pr.ry);
      float fz = fabsf(z_rel - pr.rz);
      if (p0) {
        const float aw = dw0_f - fx;
        fx = (aw < fx) ? aw : fx;
      }
      if (p1) {
        const float aw = dw1_f - fy;
        fy = (aw < fy) ? aw : fy;
      }
      if (p2) {
        const float aw = dw2_f - fz;
        fz = (aw < fz) ? aw : fz;
      }
      const float r2 = fx * fx + fy * fy + fz * fz;
      const float r2c = (r2 < dil_l) ? dil_l : r2;
      if (r2c >= 1.0e-30f) {
        acc = fmaf(pr.kdr2, enzo::device::fast_rcp_f32(r2c), acc);
      } else if (r2c > 0.0f) {
        acc += pr.kdr2 / r2c;
      }
    }
  }
  gd.d_kdiss[cell] = static_cast<Real>(acc);
}

ENZO_END_DECLARE_TARGET

}  // namespace enzo::rt::lw_dev

#endif  // ENZO_RT_LW_DEVICE_KERNELS_H_
