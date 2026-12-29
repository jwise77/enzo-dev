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
