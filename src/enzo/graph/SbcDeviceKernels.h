/***********************************************************************
/
/  SINGLE-SOURCE CPU/GPU AMR PARENT-BOUNDARY PROLONGATION KERNELS
/
/  PURPOSE:
/    Pure-value descriptors and r=2 SecondOrderA/NGP prolongation plus
/    DualEnergy restoration helpers shared verbatim between:
/      - OpenMP target offload & CPU (`Grid_InterpolateBoundaryFromParent.C`)
/      - NVIDIA CUDA / AMD HIP / Intel Level Zero GPU graphs
/        (`EnzoGraphKernels_SBC_Impl.h`)
/
************************************************************************/

#ifndef ENZO_GRAPH_SBC_DEVICE_KERNELS_H_
#define ENZO_GRAPH_SBC_DEVICE_KERNELS_H_

#include "EnzoHollowShell3D.h"
#include "EnzoProlongationKernels.h"
#include "EnzoTarget.h"
#include "EnzoTypes.h"

namespace enzo::sbc {

enum InterpMethodCode : std::uint8_t {
  kMethodSkip = 0,
  kMethodDebugZero = 1,
  kMethodSecondOrderA = 2,
  kMethodCIC = 3,
  kMethodNGP = 4,
};

struct InterpFieldMeta {
  std::uint8_t valid_ptr = 0;
  std::uint8_t is_conservative = 0;
  std::uint8_t method = 0;
  std::uint8_t posflag = 0;
  std::uint8_t is_pos_field = 0;
};

struct InterpSubDesc {
  Real *d_child = nullptr;
  const Real *d_pnew = nullptr;
  const Real *d_pold = nullptr;
  const Real *d_ps0 = nullptr;
  const Real *d_ps1 = nullptr;
  Real *d_ptemp = nullptr;
  Real *d_work = nullptr;
  int child_stride = 0;
  int pnew_stride = 0;
  int pold_stride = 0;
  int ps_stride = 0;
  int gd0 = 1;
  int gd1 = 1;
  int gd2 = 1;
  int gplane = 1;
  int gs0 = 0;
  int gs1 = 0;
  int gs2 = 0;
  int ge0 = 0;
  int ge1 = 0;
  int ge2 = 0;
  int pd0 = 1;
  int pd1 = 1;
  int ps0 = 0;
  int ps1 = 0;
  int ps2 = 0;
  int ptd0 = 1;
  int ptd1 = 1;
  int ptd2 = 1;
  int ptplane = 1;
  int ptsz = 1;
  int cdim0 = 1;
  int cdim1 = 1;
  int cdim2 = 1;
  int cplane = 1;
  int ncoarse = 1;
  int w0 = 2;
  int w1 = 2;
  int w2 = 2;
  int wplane = 4;
  int ncorners = 8;
  int psc0 = 1;
  int psc1 = 1;
  int psc2 = 1;
  int pts_i0 = 1;
  int pts_i1 = 1;
  int pts_i2 = 1;
  int r0 = 1;
  int r1 = 1;
  int r2 = 1;
  int off0 = 0;
  int off1 = 0;
  int off2 = 0;
  int nbf = 0;
  int meta_off = 0;
  int dens_f = -1;
  int conservative_interp = 0;
  int dual_energy = 0;
  int use_mhd_rk = 0;
  int ge_f = -1;
  int te_f = -1;
  int v1_f = -1;
  int v2_f = -1;
  int v3_f = -1;
  int b1_f = -1;
  int b2_f = -1;
  int b3_f = -1;
  int n_shell = 0;
  int hole_i0 = 1;
  int hole_i1 = 0;
  int hole_j0 = 1;
  int hole_j1 = 0;
  int hole_k0 = 1;
  int hole_k1 = 0;
  int n_coarse_shell = 1;
  Real coef1 = Real(0.0);
  Real coef2 = Real(1.0);
};

ENZO_BEGIN_DECLARE_TARGET

#if defined(__clang__) || defined(__GNUC__)
#define ENZO_SBC_ALWAYS_INLINE [[gnu::always_inline]] ENZO_HD inline
#else
#define ENZO_SBC_ALWAYS_INLINE ENZO_HD inline
#endif

ENZO_SBC_ALWAYS_INLINE Real interp_load_parent_3d(const Real *pold_f, const Real *pnew_f,
                                                  const Real *ps0_f, const Real *ps1_f, Real coef1,
                                                  Real coef2, bool is_pos_field, std::size_t pd0_s,
                                                  std::size_t pplane_s, int px, int py,
                                                  int pz) noexcept {
  const std::size_t pidx = static_cast<std::size_t>(pz) * pplane_s +
                           static_cast<std::size_t>(py) * pd0_s + static_cast<std::size_t>(px);
  const bool has_slopes = (ps0_f != nullptr && ps1_f != nullptr);
  return enzo::prolong::eval_temporal_parent_cell(
      pold_f[pidx], pnew_f[pidx], has_slopes ? ps0_f[pidx] : Real(0.0),
      has_slopes ? ps1_f[pidx] : Real(0.0), has_slopes, coef1, coef2, is_pos_field);
}

ENZO_SBC_ALWAYS_INLINE void decode_coarse_shell_3d(const InterpSubDesc &sd, int sh, int &i, int &j,
                                                   int &k) noexcept {
  const enzo::shell3d::HollowShell3D shell = enzo::shell3d::HollowShell3D::make_with_hole(
      sd.cdim0, sd.cdim1, sd.cdim2, sd.hole_i0, sd.hole_i1, sd.hole_j0, sd.hole_j1, sd.hole_k0,
      sd.hole_k1);
  shell.decode(sh, i, j, k);
}

struct InterpTemporalParentLoader {
  const Real *pold_f;
  const Real *pnew_f;
  const Real *ps0_f;
  const Real *ps1_f;
  Real coef1;
  Real coef2;
  bool is_pos_field;
  std::size_t pd0_s;
  std::size_t pplane_s;

  ENZO_SBC_ALWAYS_INLINE Real operator()(int px, int py, int pz) const noexcept {
    return interp_load_parent_3d(pold_f, pnew_f, ps0_f, ps1_f, coef1, coef2, is_pos_field, pd0_s,
                                 pplane_s, px, py, pz);
  }
};

struct InterpLinearParentLoader {
  const Real *pold_f;
  const Real *pnew_f;
  Real coef1;
  Real coef2;
  std::size_t pd0_s;
  std::size_t pplane_s;

  ENZO_SBC_ALWAYS_INLINE Real operator()(int px, int py, int pz) const noexcept {
    const std::size_t pidx = static_cast<std::size_t>(pz) * pplane_s +
                             static_cast<std::size_t>(py) * pd0_s + static_cast<std::size_t>(px);
    return coef1 * pold_f[pidx] + coef2 * pnew_f[pidx];
  }
};

struct InterpField3DLoader {
  const Real *data;
  std::size_t d0_s;
  std::size_t plane_s;

  ENZO_SBC_ALWAYS_INLINE Real operator()(int x, int y, int z) const noexcept {
    return data[static_cast<std::size_t>(z) * plane_s + static_cast<std::size_t>(y) * d0_s +
                static_cast<std::size_t>(x)];
  }
};

ENZO_SBC_ALWAYS_INLINE void write_r2_soa_ghost_2x2x2(Real *dst_f, std::size_t gd0_s,
                                                     std::size_t gplane, int gd0, int gd1, int gd2,
                                                     int gs0, int gs1, int gs2, int ge0, int ge1,
                                                     int ge2, int ci_lo, int cj_lo, int ck_lo,
                                                     Real fbar, Real fx, Real fy,
                                                     Real fz) noexcept {
  const Real qx = Real(0.25) * fx;
  const Real qy = Real(0.25) * fy;
  const Real qz = Real(0.25) * fz;
  for (int k1 = 0; k1 < 2; ++k1) {
    const int ck = ck_lo + k1;
    if (ck < 0 || ck >= gd2)
      continue;
    const bool k_in = (ck >= gs2 && ck <= ge2);
    const Real wz = (k1 == 0) ? -qz : qz;
    const std::size_t k_off = static_cast<std::size_t>(ck) * gplane;
    for (int j1 = 0; j1 < 2; ++j1) {
      const int cj = cj_lo + j1;
      if (cj < 0 || cj >= gd1)
        continue;
      const bool kj_in = k_in && (cj >= gs1 && cj <= ge1);
      const Real wy = (j1 == 0) ? -qy : qy;
      const std::size_t row = k_off + static_cast<std::size_t>(cj) * gd0_s;
      for (int i1 = 0; i1 < 2; ++i1) {
        const int ci = ci_lo + i1;
        if (ci < 0 || ci >= gd0)
          continue;
        if (kj_in && ci >= gs0 && ci <= ge0)
          continue;
        const Real wx = (i1 == 0) ? -qx : qx;
        dst_f[row + static_cast<std::size_t>(ci)] = fbar + wx + wy + wz;
      }
    }
  }
}

// Single-source device `(field, shell)` kernel for r=2 SecondOrderA/NGP prolongation.
template <bool OnlyNew, bool AllowSlopes = true, bool OnlyOld = false>
ENZO_SBC_ALWAYS_INLINE void prolong_r2_soa_field_shell_item(
    const InterpSubDesc *d_subs, const InterpFieldMeta *d_metas, std::int32_t *d_err, Real tiny_val,
    Real eps_denom, std::int32_t sub_idx, std::int32_t lin, bool use_ov_coef = false,
    Real ov_c1 = Real(0.0), Real ov_c2 = Real(1.0)) noexcept {
  const InterpSubDesc sd = d_subs[sub_idx];
  const int nsh = sd.n_coarse_shell;
  if (lin >= sd.nbf * nsh) {
    return;
  }
  const int f = lin / nsh;
  const std::uint8_t method = d_metas[sd.meta_off + f].method;
  if (method == kMethodSkip) {
    return;
  }
  const int sh = lin - f * nsh;
  int i = 0, j = 0, k = 0;
  decode_coarse_shell_3d(sd, sh, i, j, k);
  const int ci_lo = (i << 1) - sd.off0;
  const int cj_lo = (j << 1) - sd.off1;
  const int ck_lo = (k << 1) - sd.off2;
  if (ci_lo + 1 < 0 || ci_lo >= sd.gd0 || cj_lo + 1 < 0 || cj_lo >= sd.gd1 || ck_lo + 1 < 0 ||
      ck_lo >= sd.gd2) {
    return;
  }

  const std::size_t pd0_s = static_cast<std::size_t>(sd.pd0);
  const std::size_t pplane_s = pd0_s * static_cast<std::size_t>(sd.pd1);
  const Real *pnew_f =
      sd.d_pnew + static_cast<std::size_t>(f) * static_cast<std::size_t>(sd.pnew_stride);
  Real *dst_f =
      sd.d_child + static_cast<std::size_t>(f) * static_cast<std::size_t>(sd.child_stride);
  const std::size_t gplane = static_cast<std::size_t>(sd.gplane);
  const std::size_t gd0_s = static_cast<std::size_t>(sd.gd0);

  const bool has_slopes =
      (!OnlyNew && AllowSlopes && sd.d_ps0 != nullptr && sd.d_ps1 != nullptr && sd.ps_stride > 0);
  const Real *ps0_f =
      has_slopes ? (sd.d_ps0 + static_cast<std::size_t>(f) * static_cast<std::size_t>(sd.ps_stride))
                 : nullptr;
  const Real *ps1_f =
      has_slopes ? (sd.d_ps1 + static_cast<std::size_t>(f) * static_cast<std::size_t>(sd.ps_stride))
                 : nullptr;
  const bool is_pos = (d_metas[sd.meta_off + f].is_pos_field != 0);
  const Real eff_c1 = use_ov_coef ? ov_c1 : sd.coef1;
  const Real eff_c2 = use_ov_coef ? ov_c2 : sd.coef2;

  if (method == kMethodNGP) {
    const Real *pold_f =
        OnlyNew
            ? pnew_f
            : (sd.d_pold + static_cast<std::size_t>(f) * static_cast<std::size_t>(sd.pold_stride));
    const bool use_only_new = OnlyNew || (!OnlyOld && eff_c1 == Real(0.0) && eff_c2 == Real(1.0));
    const bool use_only_old = OnlyOld || (!OnlyNew && eff_c2 == Real(0.0) && eff_c1 == Real(1.0));
    for (int k1 = 0; k1 < 2; ++k1) {
      const int ck = ck_lo + k1;
      if (ck < 0 || ck >= sd.gd2) {
        continue;
      }
      const bool k_in = (ck >= sd.gs2 && ck <= sd.ge2);
      const int kp = sd.ps2 + (sd.pts_i2 + (k << 1) + k1) / 2;
      const std::size_t k_off = static_cast<std::size_t>(ck) * gplane;
      for (int j1 = 0; j1 < 2; ++j1) {
        const int cj = cj_lo + j1;
        if (cj < 0 || cj >= sd.gd1) {
          continue;
        }
        const bool kj_in = k_in && (cj >= sd.gs1 && cj <= sd.ge1);
        const int jp = sd.ps1 + (sd.pts_i1 + (j << 1) + j1) / 2;
        const std::size_t row = k_off + static_cast<std::size_t>(cj) * gd0_s;
        for (int i1 = 0; i1 < 2; ++i1) {
          const int ci = ci_lo + i1;
          if (ci < 0 || ci >= sd.gd0 || (kj_in && ci >= sd.gs0 && ci <= sd.ge0)) {
            continue;
          }
          const int ip = sd.ps0 + (sd.pts_i0 + (i << 1) + i1) / 2;
          const std::size_t pidx = static_cast<std::size_t>(kp) * pplane_s +
                                   static_cast<std::size_t>(jp) * pd0_s +
                                   static_cast<std::size_t>(ip);
          Real val = Real(0.0);
          if (use_only_new) {
            val = pnew_f[pidx];
          } else if (use_only_old) {
            val = pold_f[pidx];
          } else if constexpr (!AllowSlopes) {
            val = eff_c1 * pold_f[pidx] + eff_c2 * pnew_f[pidx];
          } else {
            val = interp_load_parent_3d(pold_f, pnew_f, ps0_f, ps1_f, eff_c1, eff_c2, is_pos,
                                        pd0_s, pplane_s, ip, jp, kp);
          }
          dst_f[row + static_cast<std::size_t>(ci)] = val;
        }
      }
    }
    return;
  }

  Real fbar = Real(0.0), fx = Real(0.0), fy = Real(0.0), fz = Real(0.0);
  if constexpr (OnlyNew) {
    const InterpField3DLoader single_p{pnew_f, pd0_s, pplane_s};
    enzo::prolong::compute_second_order_a_slopes_3d(single_p, sd.ps0 + sd.psc0 + i,
                                                    sd.ps1 + sd.psc1 + j, sd.ps2 + sd.psc2 + k,
                                                    tiny_val, eps_denom, d_err, fbar, fx, fy, fz);
  } else if constexpr (OnlyOld) {
    const Real *pold_f =
        sd.d_pold + static_cast<std::size_t>(f) * static_cast<std::size_t>(sd.pold_stride);
    const InterpField3DLoader single_p{pold_f, pd0_s, pplane_s};
    enzo::prolong::compute_second_order_a_slopes_3d(single_p, sd.ps0 + sd.psc0 + i,
                                                    sd.ps1 + sd.psc1 + j, sd.ps2 + sd.psc2 + k,
                                                    tiny_val, eps_denom, d_err, fbar, fx, fy, fz);
  } else if constexpr (!AllowSlopes) {
    const Real *pold_f =
        sd.d_pold + static_cast<std::size_t>(f) * static_cast<std::size_t>(sd.pold_stride);
    const InterpLinearParentLoader load_p{pold_f, pnew_f, eff_c1, eff_c2, pd0_s, pplane_s};
    enzo::prolong::compute_second_order_a_slopes_3d(load_p, sd.ps0 + sd.psc0 + i,
                                                    sd.ps1 + sd.psc1 + j, sd.ps2 + sd.psc2 + k,
                                                    tiny_val, eps_denom, d_err, fbar, fx, fy, fz);
  } else {
    const Real *pold_f =
        sd.d_pold + static_cast<std::size_t>(f) * static_cast<std::size_t>(sd.pold_stride);
    const InterpTemporalParentLoader load_p{pold_f, pnew_f, ps0_f, ps1_f,   eff_c1,
                                            eff_c2, is_pos, pd0_s, pplane_s};
    enzo::prolong::compute_second_order_a_slopes_3d(load_p, sd.ps0 + sd.psc0 + i,
                                                    sd.ps1 + sd.psc1 + j, sd.ps2 + sd.psc2 + k,
                                                    tiny_val, eps_denom, d_err, fbar, fx, fy, fz);
  }

  write_r2_soa_ghost_2x2x2(dst_f, gd0_s, gplane, sd.gd0, sd.gd1, sd.gd2, sd.gs0, sd.gs1, sd.gs2,
                           sd.ge0, sd.ge1, sd.ge2, ci_lo, cj_lo, ck_lo, fbar, fx, fy, fz);
}

// Single-source DualEnergy TotalEnergy restoration across 2x2x2 child ghost cells.
ENZO_SBC_ALWAYS_INLINE void sbc_restore_de_shell_item(const InterpSubDesc *d_subs,
                                                      std::int32_t sub_idx,
                                                      std::int32_t sh_i32) noexcept {
  const InterpSubDesc sd = d_subs[sub_idx];
  if (!sd.dual_energy || sh_i32 >= sd.n_coarse_shell) {
    return;
  }
  int i = 0, j = 0, k = 0;
  decode_coarse_shell_3d(sd, static_cast<int>(sh_i32), i, j, k);
  const int ci_lo = (i << 1) - sd.off0;
  const int cj_lo = (j << 1) - sd.off1;
  const int ck_lo = (k << 1) - sd.off2;
  if (ci_lo + 1 < 0 || ci_lo >= sd.gd0 || cj_lo + 1 < 0 || cj_lo >= sd.gd1 || ck_lo + 1 < 0 ||
      ck_lo >= sd.gd2) {
    return;
  }
  const std::size_t gplane = static_cast<std::size_t>(sd.gplane);
  const std::size_t gd0_s = static_cast<std::size_t>(sd.gd0);
  const std::size_t cstr = static_cast<std::size_t>(sd.child_stride);
  for (int k1 = 0; k1 < 2; ++k1) {
    const int ck = ck_lo + k1;
    if (ck < 0 || ck >= sd.gd2) {
      continue;
    }
    const bool k_in = (ck >= sd.gs2 && ck <= sd.ge2);
    const std::size_t k_off = static_cast<std::size_t>(ck) * gplane;
    for (int j1 = 0; j1 < 2; ++j1) {
      const int cj = cj_lo + j1;
      if (cj < 0 || cj >= sd.gd1) {
        continue;
      }
      const bool kj_in = k_in && (cj >= sd.gs1 && cj <= sd.ge1);
      const std::size_t row = k_off + static_cast<std::size_t>(cj) * gd0_s;
      for (int i1 = 0; i1 < 2; ++i1) {
        const int ci = ci_lo + i1;
        if (ci < 0 || ci >= sd.gd0) {
          continue;
        }
        if (kj_in && ci >= sd.gs0 && ci <= sd.ge0) {
          continue;
        }
        const std::size_t cidx = row + static_cast<std::size_t>(ci);
        enzo::prolong::restore_def_total_energy_cell(sd.d_child, cstr, cidx, sd.dens_f, sd.ge_f,
                                                     sd.te_f, sd.v1_f, sd.v2_f, sd.v3_f, -1, -1, -1,
                                                     false);
      }
    }
  }
}

struct ParentPackDesc {
  const Real *d_pnew = nullptr;
  const Real *d_pold = nullptr;
  const Real *d_ps0 = nullptr;
  const Real *d_ps1 = nullptr;
  int pnew_stride = 0;
  int pold_stride = 0;
  int ps_stride = 0;
  int pd0 = 1, pd1 = 1;
  int ps0 = 0, ps1 = 0, ps2 = 0;
  int ptd0 = 1, ptd1 = 1, ptd2 = 1;
  int ptplane = 1;
  int ptsz = 1;
  int nbf = 0;
  Real coef1 = Real(0.0);
  Real coef2 = Real(1.0);
  std::uint64_t pos_field_mask0 = 0u;
  std::uint64_t pos_field_mask1 = 0u;
  std::size_t buf_offset = 0;
};

ENZO_SBC_ALWAYS_INLINE void pack_parent_box_item(const ParentPackDesc *d_descs,
                                                 Real *d_send, std::int32_t item_idx,
                                                 std::int32_t lin) noexcept {
  const ParentPackDesc pd = d_descs[item_idx];
  const int ptsz = pd.ptsz;
  if (lin >= pd.nbf * ptsz) {
    return;
  }
  const int f = lin / ptsz;
  const int cell = lin - f * ptsz;
  const int k = cell / pd.ptplane;
  const int rem = cell - k * pd.ptplane;
  const int j = rem / pd.ptd0;
  const int i = rem - j * pd.ptd0;
  Real val = Real(0.0);
  if (pd.d_pnew != nullptr) {
    const std::size_t p_idx =
        enzo::geo::grid_offset_3d(pd.ps0 + i, pd.ps1 + j, pd.ps2 + k, pd.pd0, pd.pd1);
    const Real vnew =
        pd.d_pnew[static_cast<std::size_t>(f) * static_cast<std::size_t>(pd.pnew_stride) + p_idx];
    if (pd.coef1 == Real(0.0)) {
      val = vnew;
    } else {
      const Real vold =
          pd.d_pold[static_cast<std::size_t>(f) * static_cast<std::size_t>(pd.pold_stride) + p_idx];
      const bool has_sl = (pd.d_ps0 != nullptr && pd.d_ps1 != nullptr && pd.ps_stride > 0);
      const Real s0 =
          has_sl ? pd.d_ps0[static_cast<std::size_t>(f) * static_cast<std::size_t>(pd.ps_stride) +
                            p_idx]
                 : Real(0.0);
      const Real s1 =
          has_sl ? pd.d_ps1[static_cast<std::size_t>(f) * static_cast<std::size_t>(pd.ps_stride) +
                            p_idx]
                 : Real(0.0);
      const bool is_pos =
          (f < 64)
              ? (((pd.pos_field_mask0 >> static_cast<unsigned>(f)) & std::uint64_t(1)) != 0u)
              : ((f < 128) && (((pd.pos_field_mask1 >> static_cast<unsigned>(f - 64)) &
                                std::uint64_t(1)) != 0u));
      val = enzo::prolong::eval_temporal_parent_cell(vold, vnew, s0, s1, has_sl, pd.coef1, pd.coef2,
                                                     is_pos);
    }
  }
  d_send[pd.buf_offset + static_cast<std::size_t>(lin)] = val;
}

#undef ENZO_SBC_ALWAYS_INLINE

ENZO_END_DECLARE_TARGET

}  // namespace enzo::sbc

#endif  // ENZO_GRAPH_SBC_DEVICE_KERNELS_H_
