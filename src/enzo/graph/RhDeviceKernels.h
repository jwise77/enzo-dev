/***********************************************************************
/
/  SINGLE-SOURCE CPU/GPU REBUILD-HIERARCHY KERNEL PRIMITIVES
/
/  PURPOSE:
/    Pure-POD descriptors and single-source device helpers shared
/    verbatim between:
/      - `Grid_CopyZonesFromGrid.C` (`CopyZonesFromOldGridsBatchDevice`)
/      - `FindSubgridsDevice.C` (`run_gpu_separable_dilation_3d`)
/      - `graph/EnzoGraphKernels_SBC_Impl.h` (CUDA / HIP / Level Zero)
/
************************************************************************/

#ifndef ENZO_GRAPH_RH_DEVICE_KERNELS_H_
#define ENZO_GRAPH_RH_DEVICE_KERNELS_H_

#if !defined(ENZO_GPU_GRAPH_DEVICE)
#include <cstddef>
#include <cstdint>
#endif

#include "EnzoBoxGeometry.h"
#include "EnzoEOS.h"
#include "EnzoProlongationKernels.h"
#include "EnzoTarget.h"
#include "EnzoTypes.h"

namespace enzo::rh_dev {

struct CopyZoneBoxDesc {
  const Real *src_slab;
  Real *dst_slab;
  std::size_t src_stride;
  std::size_t dst_stride;
  int sdim0, sdim1;
  int ddim0, ddim1;
  int s0, s1, s2;
  int ds0, ds1, ds2;
  int d0, d1, d2;
  int plane, box;
  int nbf, total;
};

struct XrankPackDesc {
  const Real *src_slab = nullptr;
  std::size_t src_stride = 0;
  int sdim0 = 1, sdim1 = 1;
  int s0 = 0, s1 = 0, s2 = 0;
  int d0 = 1, d1 = 1, d2 = 1;
  int plane = 1, box = 0, nbf = 0;
  std::size_t buf_off = 0;
};

struct XrankUnpackDesc {
  Real *dst_slab = nullptr;
  std::size_t dst_stride = 0;
  int ddim0 = 1, ddim1 = 1;
  int ds0 = 0, ds1 = 0, ds2 = 0;
  int d0 = 1, d1 = 1, d2 = 1;
  int plane = 1, box = 0, nbf = 0;
  std::size_t buf_off = 0;
};

struct StaticBoxDesc {
  int lo[3] = {0, 0, 0};
  int hi[3] = {0, 0, 0};
};

struct GpuFlagForbBoxDesc {
  int lo[3] = {0, 0, 0};
  int hi[3] = {0, 0, 0};
};

struct RhFlagK1Params {
  Real thresh2 = Real(0.0);
  Real gamma_v = Real(5.0 / 3.0);
  Real gamma_m1 = Real(2.0 / 3.0);
  Real mu_val = Real(0.6);
  Real tiny_v = Real(1e-20);
  Real cold_T = Real(0.0);
  Coord min_jeans_T = Coord(1.0);
  int nbuf = 0;
  int dual_e = 0;
  int ms = 0;
  int do_m2 = 0;
  int do_m6 = 0;
  int do_m4_or = 0;
  int do_m4_and = 0;
  int leg_ghost = 0;
};

struct RhFlagK2Params {
  Coord rr_l0 = Coord(0.0), rr_l1 = Coord(0.0), rr_l2 = Coord(0.0);
  Coord rr_r0 = Coord(1.0), rr_r1 = Coord(1.0), rr_r2 = Coord(1.0);
};

struct FlagGridDesc {
  const Real *d_baryon = nullptr;
  std::size_t bstride = 0;
  std::size_t raw_off = 0;
  std::size_t act_off = 0;
  std::int64_t pmff_word_off = -1;
  int gd0 = 1, gd1 = 1, gd2 = 1;
  int gplane = 1;
  int gs0 = 0, gs1 = 0, gs2 = 0;
  int nx = 1, ny = 1, nz = 1;
  int aplane = 1, nact = 1;
  int r0_lo = 0, r1_lo = 0, r2_lo = 0;
  int rx = 1, rplane = 1, rsize = 1;
  int static_off = 0, n_static = 0;
  int forb_off = 0, n_forb = 0;
  std::size_t pad_off = 0;
  std::size_t tx_off = 0;
  std::size_t ty_off = 0;
  std::uint8_t has_inbound_halo = 0;
  std::uint8_t skip_k1 = 0;
  std::uint8_t pad[2] = {0, 0};
  Real cell_vol = Real(1.0);
  Real temp_units = Real(1.0);
  Coord dx2 = Coord(0.0);
  Coord jl_sq = Coord(0.0);
  Coord cle0 = Coord(0.0), cle1 = Coord(0.0), cle2 = Coord(0.0);
  Coord cw0 = Coord(1.0), cw1 = Coord(1.0), cw2 = Coord(1.0);
  std::int16_t dens_f = -1, ge_f = -1, te_f = -1;
  std::int16_t v1_f = -1, v2_f = -1, v3_f = -1;
  std::int16_t de_f = -1, hi_f = -1, hii_f = -1;
  std::int16_t hei_f = -1, heii_f = -1, heiii_f = -1;
  std::int16_t hm_f = -1, h2i_f = -1, h2ii_f = -1;
  std::int16_t metal_f = -1;
};

ENZO_BEGIN_DECLARE_TARGET

#if defined(__clang__) || defined(__GNUC__)
#define ENZO_RH_ALWAYS_INLINE [[gnu::always_inline]] ENZO_HD inline
#else
#define ENZO_RH_ALWAYS_INLINE ENZO_HD inline
#endif

ENZO_RH_ALWAYS_INLINE void copy_zone_box_item(const CopyZoneBoxDesc *d_boxes, std::int32_t box_idx,
                                              std::int32_t cell_idx_i32) noexcept {
  const CopyZoneBoxDesc bd = d_boxes[box_idx];
  const int cell_idx = static_cast<int>(cell_idx_i32);
  if (cell_idx >= bd.box) {
    return;
  }
  int i = 0, j = 0, k = 0;
  enzo::geo::unflatten_3d_plane(cell_idx, bd.d0, bd.plane, i, j, k);
  const std::size_t si0 =
      enzo::geo::grid_offset_3d(i + bd.s0, j + bd.s1, k + bd.s2, bd.sdim0, bd.sdim1);
  const std::size_t di0 =
      enzo::geo::grid_offset_3d(i + bd.ds0, j + bd.ds1, k + bd.ds2, bd.ddim0, bd.ddim1);
  for (int f = 0; f < bd.nbf; ++f) {
    bd.dst_slab[static_cast<std::size_t>(f) * bd.dst_stride + di0] =
        bd.src_slab[static_cast<std::size_t>(f) * bd.src_stride + si0];
  }
}

ENZO_RH_ALWAYS_INLINE void rh_xrank_pack_item(const XrankPackDesc *d_p, Real *out_buf,
                                              std::int32_t desc_idx,
                                              std::int32_t elem_i32) noexcept {
  const XrankPackDesc pd = d_p[desc_idx];
  const std::uint32_t box = static_cast<std::uint32_t>(pd.box);
  const std::uint32_t total = box * static_cast<std::uint32_t>(pd.nbf);
  const std::uint32_t elem = static_cast<std::uint32_t>(elem_i32);
  if (elem >= total || pd.src_slab == nullptr) {
    return;
  }
  const std::uint32_t f = elem / box;
  const std::uint32_t cell_idx = elem - f * box;
  std::uint32_t i = 0, j = 0, k = 0;
  enzo::geo::unflatten_3d_plane(cell_idx, static_cast<std::uint32_t>(pd.d0),
                                static_cast<std::uint32_t>(pd.plane), i, j, k);
  const std::size_t si0 =
      enzo::geo::grid_offset_3d(static_cast<int>(i) + pd.s0, static_cast<int>(j) + pd.s1,
                                static_cast<int>(k) + pd.s2, pd.sdim0, pd.sdim1);
  out_buf[pd.buf_off + static_cast<std::size_t>(elem)] =
      pd.src_slab[static_cast<std::size_t>(f) * pd.src_stride + si0];
}

ENZO_RH_ALWAYS_INLINE void rh_xrank_unpack_item(const XrankUnpackDesc *d_u, const Real *in_buf,
                                                std::int32_t desc_idx,
                                                std::int32_t elem_i32) noexcept {
  const XrankUnpackDesc ud = d_u[desc_idx];
  const std::uint32_t box = static_cast<std::uint32_t>(ud.box);
  const std::uint32_t total = box * static_cast<std::uint32_t>(ud.nbf);
  const std::uint32_t elem = static_cast<std::uint32_t>(elem_i32);
  if (elem >= total || ud.dst_slab == nullptr) {
    return;
  }
  const std::uint32_t f = elem / box;
  const std::uint32_t cell_idx = elem - f * box;
  std::uint32_t i = 0, j = 0, k = 0;
  enzo::geo::unflatten_3d_plane(cell_idx, static_cast<std::uint32_t>(ud.d0),
                                static_cast<std::uint32_t>(ud.plane), i, j, k);
  const std::size_t di0 =
      enzo::geo::grid_offset_3d(static_cast<int>(i) + ud.ds0, static_cast<int>(j) + ud.ds1,
                                static_cast<int>(k) + ud.ds2, ud.ddim0, ud.ddim1);
  ud.dst_slab[static_cast<std::size_t>(f) * ud.dst_stride + di0] =
      in_buf[ud.buf_off + static_cast<std::size_t>(elem)];
}

ENZO_RH_ALWAYS_INLINE void dilate_strided_1d(const std::uint8_t *in, std::ptrdiff_t in_stride,
                                             int in_len, std::uint8_t *out,
                                             std::ptrdiff_t out_stride, int b) noexcept {
  const int out_len = in_len - 2 * b;
  const int hi_init = (2 * b < in_len - 1) ? (2 * b) : (in_len - 1);
  int win_sum = 0;
  for (int j = 0; j <= hi_init; ++j) {
    win_sum += (in[static_cast<std::ptrdiff_t>(j) * in_stride] != 0) ? 1 : 0;
  }
  for (int i = 0; i < out_len; ++i) {
    out[static_cast<std::ptrdiff_t>(i) * out_stride] =
        (win_sum != 0) ? std::uint8_t(1) : std::uint8_t(0);
    win_sum -= (in[static_cast<std::ptrdiff_t>(i) * in_stride] != 0) ? 1 : 0;
    const int add = i + 2 * b + 1;
    if (add < in_len) {
      win_sum += (in[static_cast<std::ptrdiff_t>(add) * in_stride] != 0) ? 1 : 0;
    }
  }
}

ENZO_RH_ALWAYS_INLINE void dilate_x_line_item(const FlagGridDesc *d_gp, std::int32_t grid_idx,
                                              std::int32_t line_i32, int b,
                                              const std::uint8_t *d_pad,
                                              std::uint8_t *d_tx) noexcept {
  const FlagGridDesc &gd = d_gp[grid_idx];
  const int px = gd.nx + 2 * b;
  const int py = gd.ny + 2 * b;
  const int pz = gd.nz + 2 * b;
  const int nlines = py * pz;
  if (line_i32 >= nlines) {
    return;
  }
  const int k = static_cast<int>(line_i32) / py;
  const int j = static_cast<int>(line_i32) - k * py;
  const std::uint8_t *in_ptr = d_pad + gd.pad_off + static_cast<std::size_t>((k * py + j) * px);
  std::uint8_t *out_ptr = d_tx + gd.tx_off + static_cast<std::size_t>((k * py + j) * gd.nx);
  dilate_strided_1d(in_ptr, 1, px, out_ptr, 1, b);
}

ENZO_RH_ALWAYS_INLINE void dilate_y_line_item(const FlagGridDesc *d_gp, std::int32_t grid_idx,
                                              std::int32_t line_i32, int b,
                                              const std::uint8_t *d_tx,
                                              std::uint8_t *d_ty) noexcept {
  const FlagGridDesc &gd = d_gp[grid_idx];
  const int py = gd.ny + 2 * b;
  const int pz = gd.nz + 2 * b;
  const int nlines = gd.nx * pz;
  if (line_i32 >= nlines) {
    return;
  }
  const int k = static_cast<int>(line_i32) / gd.nx;
  const int i = static_cast<int>(line_i32) - k * gd.nx;
  const std::uint8_t *in_ptr = d_tx + gd.tx_off + static_cast<std::size_t>(k * py * gd.nx + i);
  std::uint8_t *out_ptr = d_ty + gd.ty_off + static_cast<std::size_t>(k * gd.ny * gd.nx + i);
  dilate_strided_1d(in_ptr, gd.nx, py, out_ptr, gd.nx, b);
}

ENZO_RH_ALWAYS_INLINE void dilate_z_line_item(const FlagGridDesc *d_gp, std::int32_t grid_idx,
                                              std::int32_t line_i32, int b,
                                              const std::uint8_t *d_ty,
                                              std::uint8_t *d_dilated) noexcept {
  const FlagGridDesc &gd = d_gp[grid_idx];
  const int pz = gd.nz + 2 * b;
  if (line_i32 >= gd.aplane) {
    return;
  }
  const std::uint8_t *in_ptr = d_ty + gd.ty_off + static_cast<std::size_t>(line_i32);
  std::uint8_t *out_ptr = d_dilated + gd.act_off + static_cast<std::size_t>(line_i32);
  dilate_strided_1d(in_ptr, gd.aplane, pz, out_ptr, gd.aplane, b);
}

ENZO_RH_ALWAYS_INLINE bool rh_bitmask_test(const std::uint32_t *words,
                                           std::size_t bit_idx) noexcept {
  return ((words[bit_idx >> 5] >> (bit_idx & std::size_t(31u))) & std::uint32_t(1u)) != 0u;
}

ENZO_RH_ALWAYS_INLINE void rh_flag_k1_item(const FlagGridDesc *d_grids, const std::uint32_t *d_bits,
                                           std::uint8_t *d_act_raw, std::int32_t grid_idx,
                                           std::int32_t aidx_i32,
                                           const RhFlagK1Params &p) noexcept {
  const FlagGridDesc &gd = d_grids[grid_idx];
  const int aidx = static_cast<int>(aidx_i32);
  int gx = 0, gy = 0, gz = 0;
  std::uint8_t *dst_cell = nullptr;
  if (p.leg_ghost != 0) {
    const int px = gd.nx + 2 * p.nbuf;
    const int py = gd.ny + 2 * p.nbuf;
    const int pz = gd.nz + 2 * p.nbuf;
    const int pplane = px * py;
    const int npad = pplane * pz;
    if (aidx >= npad) {
      return;
    }
    const int pk = aidx / pplane;
    const int prem = aidx - pk * pplane;
    const int pj = prem / px;
    const int pi = prem - pj * px;
    dst_cell = d_act_raw + gd.pad_off + static_cast<std::size_t>(aidx);
    gx = gd.gs0 + (pi - p.nbuf);
    gy = gd.gs1 + (pj - p.nbuf);
    gz = gd.gs2 + (pk - p.nbuf);
    if (gx < 0 || gx >= gd.gd0 || gy < 0 || gy >= gd.gd1 || gz < 0 || gz >= gd.gd2) {
      *dst_cell = 0;
      return;
    }
  } else {
    if (aidx >= gd.nact) {
      return;
    }
    const int kk = aidx / gd.aplane;
    const int rem = aidx - kk * gd.aplane;
    const int jj = rem / gd.nx;
    const int ii = rem - jj * gd.nx;
    dst_cell = d_act_raw + gd.act_off + static_cast<std::size_t>(aidx);
    gx = gd.gs0 + ii;
    gy = gd.gs1 + jj;
    gz = gd.gs2 + kk;
  }
  const int idx = gz * gd.gplane + gy * gd.gd0 + gx;
  const std::size_t ui = static_cast<std::size_t>(idx);
  const std::size_t bs = gd.bstride;

  if (p.do_m4_and) {
    if (!rh_bitmask_test(d_bits + gd.pmff_word_off, ui)) {
      *dst_cell = 0;
      return;
    }
  }

  bool flagged = false;
  Real rho = Real(0.0);
  if (p.do_m2 || p.do_m6) {
    rho = gd.d_baryon[static_cast<std::size_t>(gd.dens_f) * bs + ui];
  }
  if (p.do_m2 && (rho * gd.cell_vol > p.thresh2)) {
    flagged = true;
  }
  if (!flagged && p.do_m4_or && gd.pmff_word_off >= 0) {
    if (rh_bitmask_test(d_bits + gd.pmff_word_off, ui)) {
      flagged = true;
    }
  }
  if (!flagged && p.do_m6 && rho > Real(0.0) &&
      gd.dx2 > gd.jl_sq * p.min_jeans_T / static_cast<Coord>(rho)) {
    Real temp_val = p.cold_T;
    if (p.cold_T <= Real(0.0)) {
      Real ge = Real(0.0);
      if (p.dual_e) {
        ge = gd.d_baryon[static_cast<std::size_t>(gd.ge_f) * bs + ui];
      } else {
        const Real te = gd.d_baryon[static_cast<std::size_t>(gd.te_f) * bs + ui];
        const Real vx = gd.d_baryon[static_cast<std::size_t>(gd.v1_f) * bs + ui];
        const Real vy = gd.d_baryon[static_cast<std::size_t>(gd.v2_f) * bs + ui];
        const Real vz = gd.d_baryon[static_cast<std::size_t>(gd.v3_f) * bs + ui];
        ge = te - Real(0.5) * (vx * vx + vy * vy + vz * vz);
      }
      Real pres = p.gamma_m1 * rho * ge;
      if (pres < p.tiny_v) {
        pres = p.tiny_v;
      }
      if (p.ms == 0) {
        const Real rho_safe = (rho > p.tiny_v) ? rho : p.tiny_v;
        const Real t_raw = gd.temp_units * pres * p.mu_val / rho_safe;
        temp_val = (t_raw > Real(1.0)) ? t_raw : Real(1.0);
      } else {
        const Real he_sum = gd.d_baryon[static_cast<std::size_t>(gd.hei_f) * bs + ui] +
                            gd.d_baryon[static_cast<std::size_t>(gd.heii_f) * bs + ui] +
                            gd.d_baryon[static_cast<std::size_t>(gd.heiii_f) * bs + ui];
        const Real hi_sum = gd.d_baryon[static_cast<std::size_t>(gd.hi_f) * bs + ui] +
                            gd.d_baryon[static_cast<std::size_t>(gd.hii_f) * bs + ui] +
                            gd.d_baryon[static_cast<std::size_t>(gd.de_f) * bs + ui];
        const Real nd_base = Real(0.25) * he_sum + hi_sum;
        Real nH2 = Real(0.0);
        if (p.ms > 1) {
          nH2 = Real(0.5) * (gd.d_baryon[static_cast<std::size_t>(gd.h2i_f) * bs + ui] +
                             gd.d_baryon[static_cast<std::size_t>(gd.h2ii_f) * bs + ui]);
          const Real nd_safe = (nd_base == Real(0.0)) ? p.tiny_v : nd_base;
          const Real t_r = gd.temp_units * pres / (nd_safe + nH2);
          const Real t_approx = (t_r > Real(1.0)) ? t_r : Real(1.0);
          const Real gamma1 = enzo::eos::compute_h2_gamma_eff(t_approx, nd_safe, nH2, p.gamma_v);
          pres *= (gamma1 - Real(1.0)) / p.gamma_m1;
        }
        Real nd_tot = nd_base;
        if (p.ms > 1) {
          nd_tot += gd.d_baryon[static_cast<std::size_t>(gd.hm_f) * bs + ui] + nH2;
        }
        if (gd.metal_f >= 0) {
          nd_tot += gd.d_baryon[static_cast<std::size_t>(gd.metal_f) * bs + ui] *
                    (Real(1.0) / Real(16.0));
        }
        const Real nd_clamped = (nd_tot > p.tiny_v) ? nd_tot : p.tiny_v;
        const Real t_r2 = pres * gd.temp_units / nd_clamped;
        temp_val = (t_r2 > Real(1.0)) ? t_r2 : Real(1.0);
      }
      if (p.cold_T > temp_val) {
        temp_val = p.cold_T;
      }
    }
    if (gd.dx2 > gd.jl_sq * temp_val / rho) {
      flagged = true;
    }
  }
  *dst_cell = flagged ? std::uint8_t(1) : std::uint8_t(0);
}

ENZO_RH_ALWAYS_INLINE int rh_flag_k2_eval_cell(const FlagGridDesc *d_grids,
                                               const StaticBoxDesc *d_stboxes,
                                               const GpuFlagForbBoxDesc *d_forb,
                                               std::uint8_t *d_act, std::int32_t grid_idx,
                                               std::int32_t aidx_i32,
                                               const RhFlagK2Params &p) noexcept {
  const FlagGridDesc &gd = d_grids[grid_idx];
  const int aidx = static_cast<int>(aidx_i32);
  if (aidx >= gd.nact) {
    return 0;
  }
  const int kk = aidx / gd.aplane;
  const int rem = aidx - kk * gd.aplane;
  const int jj = rem / gd.nx;
  const int ii = rem - jj * gd.nx;
  const int gi_x = gd.gs0 + ii;
  const int gi_y = gd.gs1 + jj;
  const int gi_z = gd.gs2 + kk;

  std::uint8_t out_f = d_act[gd.act_off + static_cast<std::size_t>(aidx)];
  if (out_f != 0) {
    const Coord cx = gd.cle0 + (static_cast<Coord>(gi_x) + Coord(0.5)) * gd.cw0;
    const Coord cy = gd.cle1 + (static_cast<Coord>(gi_y) + Coord(0.5)) * gd.cw1;
    const Coord cz = gd.cle2 + (static_cast<Coord>(gi_z) + Coord(0.5)) * gd.cw2;
    if (cx < p.rr_l0 || cx > p.rr_r0 || cy < p.rr_l1 || cy > p.rr_r1 || cz < p.rr_l2 ||
        cz > p.rr_r2) {
      out_f = 0;
    }
  }

  if (!out_f && gd.n_static > 0) {
    const StaticBoxDesc *st = d_stboxes + gd.static_off;
    for (int sr = 0; sr < gd.n_static; ++sr) {
      if (gi_x >= st[sr].lo[0] && gi_x <= st[sr].hi[0] && gi_y >= st[sr].lo[1] &&
          gi_y <= st[sr].hi[1] && gi_z >= st[sr].lo[2] && gi_z <= st[sr].hi[2]) {
        out_f = 1;
        break;
      }
    }
  }

  if (out_f != 0 && gd.n_forb > 0) {
    const GpuFlagForbBoxDesc *fb = d_forb + gd.forb_off;
    for (int fi = 0; fi < gd.n_forb; ++fi) {
      if (ii >= fb[fi].lo[0] && ii <= fb[fi].hi[0] && jj >= fb[fi].lo[1] &&
          jj <= fb[fi].hi[1] && kk >= fb[fi].lo[2] && kk <= fb[fi].hi[2]) {
        out_f = 0;
        break;
      }
    }
  }

  d_act[gd.act_off + static_cast<std::size_t>(aidx)] = out_f;
  return (out_f != 0) ? 1 : 0;
}

enum IfvMethodCode : std::uint8_t {
  kIfvDebugZero = 0,
  kIfvSecondOrderA = 1,
  kIfvCIC = 2,
  kIfvNGP = 3,
};

struct IfvFieldMeta {
  std::uint8_t is_conservative = 0;
  std::uint8_t method = 0;
  std::uint8_t posflag = 0;
  std::uint8_t pad = 0;
};

struct IfvSubDesc {
  Real *d_child = nullptr;
  const Real *d_parent = nullptr;
  std::size_t child_stride = 0;
  std::size_t parent_stride = 0;
  int gd0 = 1, gd1 = 1, gd2 = 1;
  int gplane = 1, gsize = 1;
  int pd0 = 1, pd1 = 1;
  int ps0 = 0, ps1 = 0, ps2 = 0;
  int cdim0 = 1, cdim1 = 1, cdim2 = 1;
  int cplane = 1, ncoarse = 1;
  int r0 = 1, r1 = 1, r2 = 1;
  int off0 = 0, off1 = 0, off2 = 0;
  int nbf = 0;
  int meta_off = 0;
  int dens_f = -1;
  int conservative_interp = 0;
  int dual_energy = 0;
  int use_mhd = 0;
  int ge_f = -1, te_f = -1;
  int v1_f = -1, v2_f = -1, v3_f = -1;
  int b1_f = -1, b2_f = -1, b3_f = -1;
};

struct IfvBatchTilePOD {
  std::int32_t item_idx = 0;
  std::int64_t elem_start = 0;
};

ENZO_RH_ALWAYS_INLINE void ifv_prolong_k1_item(const IfvSubDesc *subs_ptr,
                                               const IfvFieldMeta *metas_ptr,
                                               std::int32_t *err_ptr, std::int32_t sub_idx,
                                               std::int64_t local_i64, Real tiny_val,
                                               Real eps_denom) noexcept {
  const IfvSubDesc sd = subs_ptr[sub_idx];
  const std::int64_t max_local =
      static_cast<std::int64_t>(sd.nbf) * static_cast<std::int64_t>(sd.ncoarse);
  if (local_i64 < 0 || local_i64 >= max_local) {
    return;
  }
  const int local = static_cast<int>(local_i64);
  const int f = local / sd.ncoarse;
  const IfvFieldMeta fm = metas_ptr[sd.meta_off + f];
  const int idx = local - f * sd.ncoarse;
  int i = 0, j = 0, k = 0;
  enzo::geo::unflatten_3d_plane(idx, sd.cdim0, sd.cplane, i, j, k);

  const int ci_lo = i * sd.r0 - sd.off0;
  const int cj_lo = j * sd.r1 - sd.off1;
  const int ck_lo = k * sd.r2 - sd.off2;
  if (ci_lo + sd.r0 - 1 < 0 || ci_lo >= sd.gd0 || cj_lo + sd.r1 - 1 < 0 || cj_lo >= sd.gd1 ||
      ck_lo + sd.r2 - 1 < 0 || ck_lo >= sd.gd2) {
    return;
  }

  Real *dst_f = sd.d_child + static_cast<std::size_t>(f) * sd.child_stride;
  const std::size_t gplane = static_cast<std::size_t>(sd.gplane);
  const std::size_t gd0_s = static_cast<std::size_t>(sd.gd0);

  if (fm.method == kIfvDebugZero) {
    for (int k1 = 0; k1 < sd.r2; ++k1) {
      const int ck = ck_lo + k1;
      if (ck < 0 || ck >= sd.gd2)
        continue;
      for (int j1 = 0; j1 < sd.r1; ++j1) {
        const int cj = cj_lo + j1;
        if (cj < 0 || cj >= sd.gd1)
          continue;
        const std::size_t row =
            static_cast<std::size_t>(ck) * gplane + static_cast<std::size_t>(cj) * gd0_s;
        for (int i1 = 0; i1 < sd.r0; ++i1) {
          const int ci = ci_lo + i1;
          if (ci < 0 || ci >= sd.gd0)
            continue;
          dst_f[row + static_cast<std::size_t>(ci)] = Real(0.0);
        }
      }
    }
    return;
  }

  const Real *pf = sd.d_parent + static_cast<std::size_t>(f) * sd.parent_stride;
  const Real *prho = (fm.is_conservative && sd.dens_f >= 0)
                         ? (sd.d_parent + static_cast<std::size_t>(sd.dens_f) * sd.parent_stride)
                         : nullptr;
  const std::size_t p0 = static_cast<std::size_t>(sd.pd0);
  const std::size_t pplane = p0 * static_cast<std::size_t>(sd.pd1);
  auto load_p = [=](int px, int py, int pz) noexcept -> Real {
    const std::size_t pidx = static_cast<std::size_t>(pz) * pplane +
                             static_cast<std::size_t>(py) * p0 + static_cast<std::size_t>(px);
    const Real v = pf[pidx];
    return (prho != nullptr) ? (v * prho[pidx]) : v;
  };

  const int pi = sd.ps0 + 1 + i;
  const int pj = sd.ps1 + 1 + j;
  const int pk = sd.ps2 + 1 + k;

  if (fm.method == kIfvSecondOrderA) {
    Real fbar = Real(0.0), fx = Real(0.0), fy = Real(0.0), fz = Real(0.0);
    enzo::prolong::compute_second_order_a_slopes_3d(load_p, pi, pj, pk, tiny_val, eps_denom,
                                                    err_ptr, fbar, fx, fy, fz);
    if (prho != nullptr) {
      auto load_rho = [=](int px, int py, int pz) noexcept -> Real {
        return prho[static_cast<std::size_t>(pz) * pplane + static_cast<std::size_t>(py) * p0 +
                    static_cast<std::size_t>(px)];
      };
      auto load_q = [=](int px, int py, int pz) noexcept -> Real {
        return pf[static_cast<std::size_t>(pz) * pplane + static_cast<std::size_t>(py) * p0 +
                  static_cast<std::size_t>(px)];
      };
      Real rho_bar = Real(0.0), rhox = Real(0.0), rhoy = Real(0.0), rhoz = Real(0.0);
      enzo::prolong::compute_second_order_a_slopes_3d(load_rho, pi, pj, pk, tiny_val, eps_denom,
                                                      err_ptr, rho_bar, rhox, rhoy, rhoz);
      Real q_bar = Real(0.0), q_min = Real(0.0), q_max = Real(0.0);
      enzo::prolong::compute_specific_stencil_bounds_3d(load_q, pi, pj, pk, 3, q_bar, q_min, q_max);
      enzo::prolong::limit_conservative_second_order_a_slopes_3d(
          rho_bar, rhox, rhoy, rhoz, q_bar, q_min, q_max, sd.r0, sd.r1, sd.r2, fx, fy, fz);
    }
    const Real inv_r0 = Real(1.0) / static_cast<Real>(sd.r0);
    const Real inv_r1 = Real(1.0) / static_cast<Real>(sd.r1);
    const Real inv_r2 = Real(1.0) / static_cast<Real>(sd.r2);
    for (int k1 = 0; k1 < sd.r2; ++k1) {
      const int ck = ck_lo + k1;
      if (ck < 0 || ck >= sd.gd2)
        continue;
      const Real wz =
          (static_cast<Real>(k1) + Real(0.5) - Real(0.5) * static_cast<Real>(sd.r2)) * inv_r2 * fz;
      for (int j1 = 0; j1 < sd.r1; ++j1) {
        const int cj = cj_lo + j1;
        if (cj < 0 || cj >= sd.gd1)
          continue;
        const Real wy =
            (static_cast<Real>(j1) + Real(0.5) - Real(0.5) * static_cast<Real>(sd.r1)) * inv_r1 *
            fy;
        const std::size_t row =
            static_cast<std::size_t>(ck) * gplane + static_cast<std::size_t>(cj) * gd0_s;
        for (int i1 = 0; i1 < sd.r0; ++i1) {
          const int ci = ci_lo + i1;
          if (ci < 0 || ci >= sd.gd0)
            continue;
          const Real wx =
              (static_cast<Real>(i1) + Real(0.5) - Real(0.5) * static_cast<Real>(sd.r0)) * inv_r0 *
              fx;
          dst_f[row + static_cast<std::size_t>(ci)] = fbar + wx + wy + wz;
        }
      }
    }
  } else if (fm.method == kIfvCIC) {
    const Real xshift = (fm.posflag == 1) ? Real(1.0) : Real(0.5);
    const Real yshift = (fm.posflag == 2) ? Real(1.0) : Real(0.5);
    const Real zshift = (fm.posflag == 3) ? Real(1.0) : Real(0.5);
    for (int k1 = 0; k1 < sd.r2; ++k1) {
      const int ck = ck_lo + k1;
      if (ck < 0 || ck >= sd.gd2)
        continue;
      const int kf = k * sd.r2 + k1;
      const Real zpos =
          (static_cast<Real>(sd.r2 + 1 + kf) - zshift) / static_cast<Real>(sd.r2) + Real(1.0);
      const int kp1 = static_cast<int>(zpos - (Real(1.0) - zshift));
      const Real dz = static_cast<Real>(kp1) - zpos + Real(2.0) - zshift;
      const int kp = sd.ps2 + kp1 - 1;
      for (int j1 = 0; j1 < sd.r1; ++j1) {
        const int cj = cj_lo + j1;
        if (cj < 0 || cj >= sd.gd1)
          continue;
        const int jf = j * sd.r1 + j1;
        const Real ypos =
            (static_cast<Real>(sd.r1 + 1 + jf) - yshift) / static_cast<Real>(sd.r1) + Real(1.0);
        const int jp1 = static_cast<int>(ypos - (Real(1.0) - yshift));
        const Real dy = static_cast<Real>(jp1) - ypos + Real(2.0) - yshift;
        const int jp = sd.ps1 + jp1 - 1;
        const std::size_t row =
            static_cast<std::size_t>(ck) * gplane + static_cast<std::size_t>(cj) * gd0_s;
        for (int i1 = 0; i1 < sd.r0; ++i1) {
          const int ci = ci_lo + i1;
          if (ci < 0 || ci >= sd.gd0)
            continue;
          const int if_ = i * sd.r0 + i1;
          const Real xpos =
              (static_cast<Real>(sd.r0 + 1 + if_) - xshift) / static_cast<Real>(sd.r0) + Real(1.0);
          const int ip1 = static_cast<int>(xpos - (Real(1.0) - xshift));
          const Real dx = static_cast<Real>(ip1) - xpos + Real(2.0) - xshift;
          const int ip = sd.ps0 + ip1 - 1;
          dst_f[row + static_cast<std::size_t>(ci)] =
              enzo::prolong::eval_trilinear_3d(load_p, ip, jp, kp, dx, dy, dz);
        }
      }
    }
  } else {
    const Real pval = load_p(pi, pj, pk);
    for (int k1 = 0; k1 < sd.r2; ++k1) {
      const int ck = ck_lo + k1;
      if (ck < 0 || ck >= sd.gd2)
        continue;
      for (int j1 = 0; j1 < sd.r1; ++j1) {
        const int cj = cj_lo + j1;
        if (cj < 0 || cj >= sd.gd1)
          continue;
        const std::size_t row =
            static_cast<std::size_t>(ck) * gplane + static_cast<std::size_t>(cj) * gd0_s;
        for (int i1 = 0; i1 < sd.r0; ++i1) {
          const int ci = ci_lo + i1;
          if (ci < 0 || ci >= sd.gd0)
            continue;
          dst_f[row + static_cast<std::size_t>(ci)] = pval;
        }
      }
    }
  }
}

ENZO_RH_ALWAYS_INLINE void ifv_prolong_k2_item(const IfvSubDesc *subs_ptr,
                                               const IfvFieldMeta *metas_ptr, std::int32_t sub_idx,
                                               std::int64_t cidx_i64) noexcept {
  const IfvSubDesc sd = subs_ptr[sub_idx];
  if (cidx_i64 < 0 || cidx_i64 >= static_cast<std::int64_t>(sd.gsize)) {
    return;
  }
  const std::size_t cs = sd.child_stride;
  const std::size_t cu = static_cast<std::size_t>(cidx_i64);
  if (sd.conservative_interp && sd.dens_f >= 0) {
    const Real rho_c = sd.d_child[static_cast<std::size_t>(sd.dens_f) * cs + cu];
    if (rho_c > Real(0.0)) {
      for (int f = 0; f < sd.nbf; ++f) {
        if (metas_ptr[sd.meta_off + f].is_conservative) {
          sd.d_child[static_cast<std::size_t>(f) * cs + cu] /= rho_c;
        }
      }
    }
  }
  if (sd.dual_energy) {
    enzo::prolong::restore_def_total_energy_cell(sd.d_child, cs, cu, sd.dens_f, sd.ge_f, sd.te_f,
                                                 sd.v1_f, sd.v2_f, sd.v3_f, sd.b1_f, sd.b2_f,
                                                 sd.b3_f, sd.use_mhd != 0);
  }
}

#undef ENZO_RH_ALWAYS_INLINE

ENZO_END_DECLARE_TARGET

}  // namespace enzo::rh_dev

#endif  // ENZO_GRAPH_RH_DEVICE_KERNELS_H_
