/***********************************************************************
/
/  HOST CPU STRIDE-1 ROW RECONSTRUCTION FOR RK2/SSPRK3 HYDRO & MHD
/
/  PURPOSE:
/    Compiles the 28 host-only compile-time specializations of
/    reconstruct_row_cpu<Recon, UseChar, IsMHD> in a separate host-only
/    translation unit (excluded from GPU OpenMP offload targets) for
/    parallel compilation alongside Grid_SolveRK2_Batch.C.
/
************************************************************************/

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <type_traits>

#include "macros_and_parameters.h"
#include "typedefs.h"
#include "rk/RkKernels.h"
#include "rk/RkTypes.h"

namespace enzo::rk::detail {

// Reconstructs left/right face states (ql_out, qr_out) for one stride-1 rolling row of
// `n_cells` cells across ZERO, PLM, PPM, WENO3, WENO5, PPM5, and MP5 in code units.
//
// Physics & discretization: supports primitive reconstruction and Stone et al. (2008)
// closed-form 5-wave HD / 7+2-wave Dedner GLM-MHD characteristic projection, CW84 contact
// steepening and shock flattening, monotonicity/bound enforcement, and density/pressure
// (or specific-energy) floor clamping.
//
// Algorithm steps:
//   Step 1: Handle ZERO piecewise-constant shortcut without limiter overhead.
//   Step 2: Run primitive-space PLM/PPM/WENO3/WENO5/PPM5/MP5 and floor rho/p.
//   Step 3: Project HD transverse shear waves and PLM 3-wave characteristic slopes.
//   Step 4: Run high-order coupled 3-wave HD with hypersonic primitive pre-scan.
//   Step 5: Run Dedner MHD 7+2-wave characteristic projection and optional CR scalar.
//
// Host/OpenMP invariants: consumes thread-local unit-stride row pointers; detects absent
// transverse velocity aliasing against `zero_row`; pre-scans for cold hypersonic stencils
// (p < 1e-3 * rho * v^2) so typical rows execute branch-free AVX2 loops.
template <int Recon, bool UseChar, bool IsMHD>
void reconstruct_row_cpu(int n_cells, int nc, const Real *const pm2[kMaxRkCoreEq],
                         const Real *const pm1[kMaxRkCoreEq], const Real *const p0[kMaxRkCoreEq],
                         const Real *const pp1[kMaxRkCoreEq], const Real *const pp2[kMaxRkCoreEq],
                         const Real *flat_row, const Real *steep_row,
                         Real *const ql_out[kMaxRkCoreEq], Real *const qr_out[kMaxRkCoreEq],
                         const RkStageParams &sp, std::uint8_t *shock_cell_out = nullptr,
                         const Real *gm2 = nullptr, const Real *gm1 = nullptr,
                         const Real *g0 = nullptr, const Real *gp1 = nullptr,
                         const Real *gp2 = nullptr, Real h_phys = Real(0.0)) noexcept {
  const Real small_rho = sp.small_rho;
  const bool uses_p = prim_uses_pressure(sp);
  const Real p_floor =
      uses_p ? effective_p_floor(sp) : (sp.emin > Real(0.0) ? sp.emin : Real(1.0e-30));
  const Real theta = sp.theta_limiter;
  const bool wb_active =
      (g0 != nullptr) && (gm1 != nullptr) && (gp1 != nullptr) && (h_phys > Real(0.0)) && uses_p;
  auto load_dp3 = [&](int i, Real dp5[5], Real &peq_r, Real &peq_l) noexcept {
    const Real r5[5] = {pm1[0][i], pm1[0][i], p0[0][i], pp1[0][i], pp1[0][i]};
    const Real p5[5] = {pm1[1][i], pm1[1][i], enzo::max(p0[1][i], p_floor), pp1[1][i], pp1[1][i]};
    const Real g5[5] = {gm1[i], gm1[i], g0[i], gp1[i], gp1[i]};
    hp::build_hydrostatic_dp_stencil(r5, p5, g5, h_phys, dp5, peq_r, peq_l);
  };
  auto load_dp5 = [&](int i, Real dp5[5], Real &peq_r, Real &peq_l) noexcept {
    const Real r5[5] = {pm2[0][i], pm1[0][i], p0[0][i], pp1[0][i], pp2[0][i]};
    const Real p5[5] = {pm2[1][i], pm1[1][i], enzo::max(p0[1][i], p_floor), pp1[1][i], pp2[1][i]};
    const Real g5[5] = {gm2[i], gm1[i], g0[i], gp1[i], gp2[i]};
    hp::build_hydrostatic_dp_stencil(r5, p5, g5, h_phys, dp5, peq_r, peq_l);
  };

  // Apply cell-local primitive PLM fallback on shocked cells for Recon > PLM.
  auto apply_cell_shock_fallback = [&]() noexcept {
    if constexpr (Recon == PPM || Recon == WENO3 || Recon == WENO5 || Recon == PPM5 ||
                  Recon == MP5) {
      if (sp.cell_shock_fallback == 0) {
        if (shock_cell_out != nullptr) {
          std::memset(shock_cell_out, 0, static_cast<std::size_t>(n_cells));
        }
        return;
      }
      const Real *rm2 = pm2[0], *rm1 = pm1[0], *r0 = p0[0], *rp1 = pp1[0], *rp2 = pp2[0];
      const Real *p_m2 = pm2[1], *p_m1 = pm1[1], *p_0 = p0[1], *p_p1 = pp1[1], *p_p2 = pp2[1];
      const Real *vxm1 = pm1[2], *vxp1 = pp1[2];
      const Real thresh = sp.cell_shock_threshold;
      for (int i = 0; i < n_cells; ++i) {
        const bool shk = hp::cell_shock_plm_triggered(rm2[i], rm1[i], r0[i], rp1[i], rp2[i],
                                                      p_m2[i], p_m1[i], p_0[i], p_p1[i], p_p2[i],
                                                      vxm1[i], vxp1[i], small_rho, p_floor, thresh);
        if (shock_cell_out != nullptr) {
          shock_cell_out[i] = shk ? std::uint8_t(1) : std::uint8_t(0);
        }
        if (shk) {
          for (int f = 0; f < nc; ++f) {
            Real ql = Real(0.0), qr = Real(0.0);
            if (wb_active && f == 1) {
              Real dp5[5] = {};
              Real peq_r = Real(0.0), peq_l = Real(0.0);
              load_dp3(i, dp5, peq_r, peq_l);
              hp::plm_cell(dp5[1], Real(0.0), dp5[3], theta, ql, qr);
              ql += peq_r;
              qr += peq_l;
            } else {
              hp::plm_cell(pm1[f][i], p0[f][i], pp1[f][i], theta, ql, qr);
            }
            ql_out[f][i] = ql;
            qr_out[f][i] = qr;
          }
          // Clamp reconstructed MHD density, pressure, and optional CR energy density floors.
          ql_out[0][i] = enzo::max(ql_out[0][i], small_rho);
          qr_out[0][i] = enzo::max(qr_out[0][i], small_rho);
          ql_out[1][i] = enzo::max(ql_out[1][i], p_floor);
          qr_out[1][i] = enzo::max(qr_out[1][i], p_floor);
          if (sp.eq.cr_model && nc > 9) {
            ql_out[9][i] = enzo::max(ql_out[9][i], sp.cr_dens_floor);
            qr_out[9][i] = enzo::max(qr_out[9][i], sp.cr_dens_floor);
          }
        }
      }
    } else if (shock_cell_out != nullptr) {
      std::memset(shock_cell_out, 0, static_cast<std::size_t>(n_cells));
    }
  };

  // Step 1: First-order ZERO piecewise-constant states (no slope limiting or floors needed).
  if constexpr (Recon == ZERO) {
    for (int f = 0; f < nc; ++f) {
      const Real *src = p0[f];
      Real *ql = ql_out[f];
      Real *qr = qr_out[f];
      for (int i = 0; i < n_cells; ++i) {
        const Real v = src[i];
        ql[i] = v;
        qr[i] = v;
      }
    }
    return;
  }

  // Step 2: Primitive-space reconstruction across PLM, PPM, WENO3, WENO5, PPM5, and MP5.
  if constexpr (!UseChar) {
    if constexpr (Recon == PLM) {
      for (int f = 0; f < nc; ++f) {
        if (wb_active && f == 1) {
          continue;
        }
        const Real *sm1 = pm1[f];
        const Real *s0 = p0[f];
        const Real *sp1 = pp1[f];
        Real *ql = ql_out[f];
        Real *qr = qr_out[f];
        for (int i = 0; i < n_cells; ++i) {
          hp::plm_cell(sm1[i], s0[i], sp1[i], theta, ql[i], qr[i]);
        }
      }
    } else if constexpr (Recon == PPM) {
      for (int f = 0; f < nc; ++f) {
        if (wb_active && f == 1) {
          continue;
        }
        const Real *sm2 = pm2[f];
        const Real *sm1 = pm1[f];
        const Real *s0 = p0[f];
        const Real *sp1 = pp1[f];
        const Real *sp2 = pp2[f];
        Real *ql = ql_out[f];
        Real *qr = qr_out[f];
        const bool do_st = (f == 0 && steep_row != nullptr);
        for (int i = 0; i < n_cells; ++i) {
          const Real fl = (flat_row != nullptr) ? flat_row[i] : Real(0.0);
          const Real st = do_st ? steep_row[i] : Real(0.0);
          hp::ppm_cell(sm2[i], sm1[i], s0[i], sp1[i], sp2[i], fl, st, ql[i], qr[i]);
        }
      }
      // WENO3 primitive reconstruction blends reconstructed faces toward cell average by fl.
    } else if constexpr (Recon == WENO3) {
      for (int f = 0; f < nc; ++f) {
        if (wb_active && f == 1) {
          continue;
        }
        const Real *sm2 = pm2[f];
        const Real *sm1 = pm1[f];
        const Real *s0 = p0[f];
        const Real *sp1 = pp1[f];
        const Real *sp2 = pp2[f];
        Real *ql = ql_out[f];
        Real *qr = qr_out[f];
        for (int i = 0; i < n_cells; ++i) {
          hp::weno3_cell(sm2[i], sm1[i], s0[i], sp1[i], sp2[i], ql[i], qr[i]);
          if (flat_row != nullptr && flat_row[i] > Real(0.0)) {
            const Real fl = flat_row[i];
            ql[i] = fl * s0[i] + (Real(1.0) - fl) * ql[i];
            qr[i] = fl * s0[i] + (Real(1.0) - fl) * qr[i];
          }
        }
      }
      // WENO-Z5 primitive reconstruction with optional CW84 shock flattening.
    } else if constexpr (Recon == WENO5) {
      for (int f = 0; f < nc; ++f) {
        if (wb_active && f == 1) {
          continue;
        }
        const Real *sm2 = pm2[f];
        const Real *sm1 = pm1[f];
        const Real *s0 = p0[f];
        const Real *sp1 = pp1[f];
        const Real *sp2 = pp2[f];
        Real *ql = ql_out[f];
        Real *qr = qr_out[f];
        for (int i = 0; i < n_cells; ++i) {
          hp::wenoz5_cell(sm2[i], sm1[i], s0[i], sp1[i], sp2[i], ql[i], qr[i]);
          if (flat_row != nullptr && flat_row[i] > Real(0.0)) {
            const Real fl = flat_row[i];
            ql[i] = fl * s0[i] + (Real(1.0) - fl) * ql[i];
            qr[i] = fl * s0[i] + (Real(1.0) - fl) * qr[i];
          }
        }
      }
    } else if constexpr (Recon == PPM5) {
      for (int f = 0; f < nc; ++f) {
        if (wb_active && f == 1) {
          continue;
        }
        const Real *sm2 = pm2[f];
        const Real *sm1 = pm1[f];
        const Real *s0 = p0[f];
        const Real *sp1 = pp1[f];
        const Real *sp2 = pp2[f];
        Real *ql = ql_out[f];
        Real *qr = qr_out[f];
        for (int i = 0; i < n_cells; ++i) {
          const Real fl = (flat_row != nullptr) ? flat_row[i] : Real(0.0);
          hp::ppm5_cell(sm2[i], sm1[i], s0[i], sp1[i], sp2[i], fl, ql[i], qr[i]);
        }
      }
      // Apply MP5 monotonicity-preserving bounds and flattening to characteristic MHD deltas.
    } else if constexpr (Recon == MP5) {
      // MP5 monotonic 5th-order primitive reconstruction with optional CW84 flattening.
      for (int f = 0; f < nc; ++f) {
        if (wb_active && f == 1) {
          continue;
        }
        const Real *sm2 = pm2[f];
        const Real *sm1 = pm1[f];
        const Real *s0 = p0[f];
        const Real *sp1 = pp1[f];
        const Real *sp2 = pp2[f];
        Real *ql = ql_out[f];
        Real *qr = qr_out[f];
        for (int i = 0; i < n_cells; ++i) {
          const Real fl = (flat_row != nullptr) ? flat_row[i] : Real(0.0);
          hp::mp5_cell(sm2[i], sm1[i], s0[i], sp1[i], sp2[i], fl, ql[i], qr[i]);
        }
      }
    }
    // Enforce density and pressure (or specific-energy) positivity floors on face states.
    if (wb_active) {
      Real *ql1 = ql_out[1], *qr1 = qr_out[1];
      for (int i = 0; i < n_cells; ++i) {
        const Real fl = (flat_row != nullptr) ? flat_row[i] : Real(0.0);
        Real dp5[5] = {};
        Real peq_r = Real(0.0), peq_l = Real(0.0);
        if constexpr (Recon == PLM) {
          load_dp3(i, dp5, peq_r, peq_l);
          Real qp = Real(0.0), qm = Real(0.0);
          hp::plm_cell(dp5[1], Real(0.0), dp5[3], theta, qp, qm);
          ql1[i] = peq_r + qp;
          qr1[i] = peq_l + qm;
        } else {
          load_dp5(i, dp5, peq_r, peq_l);
          Real qp = Real(0.0), qm = Real(0.0);
          hp::reconstruct_scalar_hp(Recon, dp5[0], dp5[1], Real(0.0), dp5[3], dp5[4], fl, qp, qm,
                                    theta, Real(0.0));
          ql1[i] = peq_r + qp;
          qr1[i] = peq_l + qm;
        }
      }
    }
    Real *ql0 = ql_out[0], *qr0 = qr_out[0];
    Real *ql1 = ql_out[1], *qr1 = qr_out[1];
    for (int i = 0; i < n_cells; ++i) {
      ql0[i] = enzo::max(ql0[i], small_rho);
      qr0[i] = enzo::max(qr0[i], small_rho);
      ql1[i] = enzo::max(ql1[i], p_floor);
      qr1[i] = enzo::max(qr1[i], p_floor);
    }
    apply_cell_shock_fallback();
    return;
  }

  // Step 3: Characteristic-projected path (Stone et al. 2008 5-wave HD / 7+2-wave MHD).
  if constexpr (!IsMHD) {
    const Real gamma = sp.gamma;
    const Real *r0 = p0[0], *p_0 = p0[1], *vx0 = p0[2], *vy0 = p0[3], *vz0 = p0[4];
    const Real *rm1 = pm1[0], *p_m1 = pm1[1], *vxm1 = pm1[2], *vym1 = pm1[3], *vzm1 = pm1[4];
    const Real *rp1 = pp1[0], *p_p1 = pp1[1], *vxp1 = pp1[2], *vyp1 = pp1[3], *vzp1 = pp1[4];
    Real *ql0 = ql_out[0], *ql1 = ql_out[1], *ql2 = ql_out[2], *ql3 = ql_out[3], *ql4 = ql_out[4];
    Real *qr0 = qr_out[0], *qr1 = qr_out[1], *qr2 = qr_out[2], *qr3 = qr_out[3], *qr4 = qr_out[4];
    const bool has_vy = (vy0 != vym1);
    const bool has_vz = (vz0 != vzm1);

    /* Transverse shear waves (w2 = vt1, w3 = vt2) are decoupled primitive scalars. */
    auto reconstruct_shear = [&](const Real *sm2, const Real *sm1, const Real *s0, const Real *sp1,
                                 const Real *sp2, bool active, Real *ql, Real *qr) noexcept {
      if (!active) {
        std::memset(ql, 0, static_cast<std::size_t>(n_cells) * sizeof(Real));
        std::memset(qr, 0, static_cast<std::size_t>(n_cells) * sizeof(Real));
        return;
      }
      if constexpr (Recon == PLM) {
        for (int i = 0; i < n_cells; ++i) {
          const Real half_dq = hp::plm_enforce_prim_monotonicity(
              sm1[i], s0[i], sp1[i],
              Real(0.5) * hp::plm_slope_limited(sm1[i], s0[i], sp1[i], theta));
          ql[i] = s0[i] + half_dq;
          qr[i] = s0[i] - half_dq;
        }
      } else if constexpr (Recon == PPM) {
        for (int i = 0; i < n_cells; ++i) {
          Real qp = Real(0.0), qm = Real(0.0);
          hp::ppm_cell(sm2[i], sm1[i], s0[i], sp1[i], sp2[i], Real(0.0), Real(0.0), qp, qm);
          hp::ppm_enforce_prim_monotonicity(sm2[i], sm1[i], s0[i], sp1[i], sp2[i], qp, qm);
          if (flat_row != nullptr && flat_row[i] > Real(0.0)) {
            const Real fl = flat_row[i];
            qp = fl * s0[i] + (Real(1.0) - fl) * qp;
            qm = fl * s0[i] + (Real(1.0) - fl) * qm;
          }
          ql[i] = qp;
          qr[i] = qm;
        }
        // WENO3/WENO5/PPM5/MP5 shear limiting with primitive-bound enforcement and flattening.
      } else if constexpr (Recon == WENO3) {
        for (int i = 0; i < n_cells; ++i) {
          Real qp = Real(0.0), qm = Real(0.0);
          hp::weno3_cell(sm2[i], sm1[i], s0[i], sp1[i], sp2[i], qp, qm);
          hp::weno_enforce_prim_bounds(sm2[i], sm1[i], s0[i], sp1[i], sp2[i], qp, qm);
          if (flat_row != nullptr && flat_row[i] > Real(0.0)) {
            const Real fl = flat_row[i];
            qp = fl * s0[i] + (Real(1.0) - fl) * qp;
            qm = fl * s0[i] + (Real(1.0) - fl) * qm;
          }
          ql[i] = qp;
          qr[i] = qm;
        }
      } else if constexpr (Recon == WENO5) {
        for (int i = 0; i < n_cells; ++i) {
          Real qp = Real(0.0), qm = Real(0.0);
          hp::wenoz5_cell(sm2[i], sm1[i], s0[i], sp1[i], sp2[i], qp, qm);
          hp::weno_enforce_prim_bounds(sm2[i], sm1[i], s0[i], sp1[i], sp2[i], qp, qm);
          if (flat_row != nullptr && flat_row[i] > Real(0.0)) {
            const Real fl = flat_row[i];
            qp = fl * s0[i] + (Real(1.0) - fl) * qp;
            qm = fl * s0[i] + (Real(1.0) - fl) * qm;
          }
          ql[i] = qp;
          qr[i] = qm;
        }
      } else if constexpr (Recon == PPM5) {
        // PPM5 shear parabola clamped to primitive extrema before shock flattening.
        for (int i = 0; i < n_cells; ++i) {
          Real qp = Real(0.0), qm = Real(0.0);
          hp::ppm5_cell(sm2[i], sm1[i], s0[i], sp1[i], sp2[i], Real(0.0), qp, qm);
          hp::ppm_enforce_prim_monotonicity(sm2[i], sm1[i], s0[i], sp1[i], sp2[i], qp, qm);
          if (flat_row != nullptr && flat_row[i] > Real(0.0)) {
            const Real fl = flat_row[i];
            qp = fl * s0[i] + (Real(1.0) - fl) * qp;
            qm = fl * s0[i] + (Real(1.0) - fl) * qm;
          }
          ql[i] = qp;
          qr[i] = qm;
        }
        // Apply MP5 monotonicity-preserving bounds and flattening to characteristic MHD deltas.
      } else if constexpr (Recon == MP5) {
        for (int i = 0; i < n_cells; ++i) {
          Real qp = Real(0.0), qm = Real(0.0);
          const Real fl = (flat_row != nullptr) ? flat_row[i] : Real(0.0);
          hp::mp5_cell(sm2[i], sm1[i], s0[i], sp1[i], sp2[i], fl, qp, qm);
          ql[i] = qp;
          qr[i] = qm;
        }
      }
    };
    reconstruct_shear(pm2[3], vym1, vy0, vyp1, pp2[3], has_vy, ql3, qr3);
    reconstruct_shear(pm2[4], vzm1, vz0, vzp1, pp2[4], has_vz, ql4, qr4);

    // HD PLM characteristic projection for coupled acoustic (w0, w4) and entropy (w1) waves.
    if constexpr (Recon == PLM) {
      for (int i = 0; i < n_cells; ++i) {
        const Real rho = enzo::max(r0[i], small_rho);
        const Real p = enzo::max(p_0[i], p_floor);
        const Real cs2 = enzo::max(gamma * p / rho, Real(1.0e-30));
        const Real cs = enzo::sqrt(cs2);
        const Real inv_cs = Real(1.0) / cs;
        const Real inv_cs2 = inv_cs * inv_cs;
        const Real rho_over_cs = rho * inv_cs;
        const Real cs_over_rho = cs / rho;

        Real dp5[5] = {};
        Real peq_r = p, peq_l = p;
        if (wb_active) {
          load_dp3(i, dp5, peq_r, peq_l);
        }
        const Real dr_l = r0[i] - rm1[i], dr_r = rp1[i] - r0[i];
        const Real dp_l = wb_active ? -dp5[1] : (p_0[i] - p_m1[i]);
        const Real dp_r = wb_active ? dp5[3] : (p_p1[i] - p_0[i]);
        const Real du_l = vx0[i] - vxm1[i], du_r = vxp1[i] - vx0[i];

        const Real pt_l = dp_l * inv_cs2, vt_l = du_l * rho_over_cs;
        const Real pt_r = dp_r * inv_cs2, vt_r = du_r * rho_over_cs;

        const Real w0 = hp::plm_slope_limited(-Real(0.5) * (pt_l - vt_l), Real(0.0),
                                              Real(0.5) * (pt_r - vt_r), theta);
        const Real w1 = hp::plm_slope_limited(-(dr_l - pt_l), Real(0.0), dr_r - pt_r, theta);
        const Real w4 = hp::plm_slope_limited(-Real(0.5) * (pt_l + vt_l), Real(0.0),
                                              Real(0.5) * (pt_r + vt_r), theta);

        // Back-project limited wave slopes to primitive space and enforce monotonicity.
        const Real half_dr =
            hp::plm_enforce_prim_monotonicity(rm1[i], r0[i], rp1[i], Real(0.5) * (w0 + w1 + w4));
        const Real half_du = hp::plm_enforce_prim_monotonicity(vxm1[i], vx0[i], vxp1[i],
                                                               Real(0.5) * cs_over_rho * (w4 - w0));
        const Real half_dp = wb_active ? hp::plm_enforce_prim_monotonicity(
                                             dp5[1], Real(0.0), dp5[3], Real(0.5) * cs2 * (w0 + w4))
                                       : hp::plm_enforce_prim_monotonicity(
                                             p_m1[i], p, p_p1[i], Real(0.5) * cs2 * (w0 + w4));

        ql0[i] = enzo::max(r0[i] + half_dr, small_rho);
        qr0[i] = enzo::max(r0[i] - half_dr, small_rho);
        ql1[i] = enzo::max(peq_r + half_dp, p_floor);
        qr1[i] = enzo::max(peq_l - half_dp, p_floor);
        ql2[i] = vx0[i] + half_du;
        qr2[i] = vx0[i] - half_du;
      }
      return;
    }

    const Real *rm2 = pm2[0], *p_m2 = pm2[1], *vxm2 = pm2[2];
    const Real *rp2 = pp2[0], *p_p2 = pp2[1], *vxp2 = pp2[2];
    const bool has_steep_hd = (Recon == PPM && steep_row != nullptr);
    // Step 4: Pre-scan for cold hypersonic stencils (WENO3/WENO5) so normal rows stay
    // branch-free and AVX2-vectorizable across coupled 3-wave characteristic projection.
    bool row_has_hypersonic = false;
    if constexpr (Recon == WENO3 || Recon == WENO5) {
      for (int i = 0; i < n_cells; ++i) {
        const Real rho_chk = enzo::max(r0[i], small_rho);
        const Real p_chk = enzo::max(p_0[i], p_floor);
        const Real v2_c = vx0[i] * vx0[i] + vy0[i] * vy0[i] + vz0[i] * vz0[i];
        if (p_chk < Real(1.0e-3) * rho_chk * v2_c) {
          row_has_hypersonic = true;
          break;
        }
      }
    }
    auto run_coupled3 = [&](auto flat_tag, auto steep_tag, auto hyp_tag) noexcept {
      constexpr bool kHasFlat = decltype(flat_tag)::value;
      constexpr bool kHasSteep = decltype(steep_tag)::value;
      constexpr bool kCheckHyp = decltype(hyp_tag)::value;
      for (int i = 0; i < n_cells; ++i) {
        const Real rho_c = r0[i];
        const Real rho = enzo::max(rho_c, small_rho);
        const Real p_c = enzo::max(p_0[i], p_floor);
        const Real vx_c = vx0[i];
        Real qp0 = rho_c, qm0 = rho_c;
        Real qp1 = p_c, qm1 = p_c;
        Real qp2 = vx_c, qm2 = vx_c;
        Real dp5[5] = {};
        Real peq_r = p_c, peq_l = p_c;
        if (wb_active) {
          load_dp5(i, dp5, peq_r, peq_l);
        }
        bool use_prim_hypersonic = false;
        if constexpr (kCheckHyp && (Recon == WENO3 || Recon == WENO5)) {
          const Real p_st_max =
              enzo::max(enzo::max(p_m2[i], p_m1[i]), enzo::max(p_c, enzo::max(p_p1[i], p_p2[i])));
          const Real v2_c = vx_c * vx_c + vy0[i] * vy0[i] + vz0[i] * vz0[i];
          use_prim_hypersonic = (p_st_max < Real(1.0e-3) * rho * v2_c);
        }
        // Fall back to primitive WENO when stencil pressure is negligible relative to rho*v^2.
        if constexpr (kCheckHyp && (Recon == WENO3 || Recon == WENO5)) {
          if (use_prim_hypersonic) {
            if constexpr (Recon == WENO3) {
              hp::weno3_cell(rm2[i], rm1[i], rho_c, rp1[i], rp2[i], qp0, qm0);
              if (wb_active) {
                hp::weno3_cell(dp5[0], dp5[1], Real(0.0), dp5[3], dp5[4], qp1, qm1);
              } else {
                hp::weno3_cell(p_m2[i], p_m1[i], p_c, p_p1[i], p_p2[i], qp1, qm1);
              }
              hp::weno3_cell(vxm2[i], vxm1[i], vx_c, vxp1[i], vxp2[i], qp2, qm2);
            } else if constexpr (Recon == WENO5) {
              hp::wenoz5_cell(rm2[i], rm1[i], rho_c, rp1[i], rp2[i], qp0, qm0);
              if (wb_active) {
                hp::wenoz5_cell(dp5[0], dp5[1], Real(0.0), dp5[3], dp5[4], qp1, qm1);
              } else {
                hp::wenoz5_cell(p_m2[i], p_m1[i], p_c, p_p1[i], p_p2[i], qp1, qm1);
              }
              hp::wenoz5_cell(vxm2[i], vxm1[i], vx_c, vxp1[i], vxp2[i], qp2, qm2);
            }
          }
        }
        if (!use_prim_hypersonic) {
          // Project 5-point primitive differences into acoustic/entropy waves around cell i.
          const Real inv_rho = Real(1.0) / rho;
          const Real cs2 = enzo::max(gamma * p_c * inv_rho, Real(1.0e-30));
          const Real cs = enzo::sqrt(cs2);
          const Real inv_cs = Real(1.0) / cs;
          const Real inv_cs2 = inv_cs * inv_cs;
          const Real rho_over_cs = rho * inv_cs;
          const Real cs_over_rho = cs * inv_rho;

          const Real drm2 = rm2[i] - rho_c, drm1 = rm1[i] - rho_c;
          const Real drp1 = rp1[i] - rho_c, drp2 = rp2[i] - rho_c;
          const Real ptm2 = (wb_active ? dp5[0] : (p_m2[i] - p_c)) * inv_cs2;
          const Real ptm1 = (wb_active ? dp5[1] : (p_m1[i] - p_c)) * inv_cs2;
          const Real ptp1 = (wb_active ? dp5[3] : (p_p1[i] - p_c)) * inv_cs2;
          const Real ptp2 = (wb_active ? dp5[4] : (p_p2[i] - p_c)) * inv_cs2;
          const Real vtm2 = (vxm2[i] - vx_c) * rho_over_cs, vtm1 = (vxm1[i] - vx_c) * rho_over_cs;
          const Real vtp1 = (vxp1[i] - vx_c) * rho_over_cs, vtp2 = (vxp2[i] - vx_c) * rho_over_cs;

          const Real w0_m2 = Real(0.5) * (ptm2 - vtm2), w0_m1 = Real(0.5) * (ptm1 - vtm1);
          const Real w0_p1 = Real(0.5) * (ptp1 - vtp1), w0_p2 = Real(0.5) * (ptp2 - vtp2);
          const Real w1_m2 = drm2 - ptm2, w1_m1 = drm1 - ptm1;
          const Real w1_p1 = drp1 - ptp1, w1_p2 = drp2 - ptp2;
          const Real w4_m2 = Real(0.5) * (ptm2 + vtm2), w4_m1 = Real(0.5) * (ptm1 + vtm1);
          const Real w4_p1 = Real(0.5) * (ptp1 + vtp1), w4_p2 = Real(0.5) * (ptp2 + vtp2);

          // Reconstruct characteristic increments (w0, w1, w4) with selected high-order scheme.
          Real w0p = Real(0.0), w0m = Real(0.0);
          Real w1p = Real(0.0), w1m = Real(0.0);
          Real w4p = Real(0.0), w4m = Real(0.0);
          if constexpr (Recon == PPM) {
            hp::ppm_cell(w0_m2, w0_m1, Real(0.0), w0_p1, w0_p2, Real(0.0), Real(0.0), w0p, w0m);
            hp::ppm_cell(w1_m2, w1_m1, Real(0.0), w1_p1, w1_p2, Real(0.0), Real(0.0), w1p, w1m);
            hp::ppm_cell(w4_m2, w4_m1, Real(0.0), w4_p1, w4_p2, Real(0.0), Real(0.0), w4p, w4m);
          } else if constexpr (Recon == WENO3) {
            hp::weno3_cell(w0_m2, w0_m1, Real(0.0), w0_p1, w0_p2, w0p, w0m);
            hp::weno3_cell(w1_m2, w1_m1, Real(0.0), w1_p1, w1_p2, w1p, w1m);
            hp::weno3_cell(w4_m2, w4_m1, Real(0.0), w4_p1, w4_p2, w4p, w4m);
          } else if constexpr (Recon == WENO5) {
            hp::wenoz5_cell(w0_m2, w0_m1, Real(0.0), w0_p1, w0_p2, w0p, w0m);
            hp::wenoz5_cell(w1_m2, w1_m1, Real(0.0), w1_p1, w1_p2, w1p, w1m);
            hp::wenoz5_cell(w4_m2, w4_m1, Real(0.0), w4_p1, w4_p2, w4p, w4m);
          } else if constexpr (Recon == PPM5) {
            hp::ppm5_cell(w0_m2, w0_m1, Real(0.0), w0_p1, w0_p2, Real(0.0), w0p, w0m);
            hp::ppm5_cell(w1_m2, w1_m1, Real(0.0), w1_p1, w1_p2, Real(0.0), w1p, w1m);
            hp::ppm5_cell(w4_m2, w4_m1, Real(0.0), w4_p1, w4_p2, Real(0.0), w4p, w4m);
            // Apply MP5 monotonicity-preserving bounds and flattening to characteristic MHD deltas.
          } else if constexpr (Recon == MP5) {
            hp::mp5_cell(w0_m2, w0_m1, Real(0.0), w0_p1, w0_p2, Real(0.0), w0p, w0m);
            hp::mp5_cell(w1_m2, w1_m1, Real(0.0), w1_p1, w1_p2, Real(0.0), w1p, w1m);
            hp::mp5_cell(w4_m2, w4_m1, Real(0.0), w4_p1, w4_p2, Real(0.0), w4p, w4m);
          } else {
            hp::reconstruct_scalar_hp(Recon, w0_m2, w0_m1, Real(0.0), w0_p1, w0_p2, Real(0.0), w0p,
                                      w0m, theta, Real(0.0));
            hp::reconstruct_scalar_hp(Recon, w1_m2, w1_m1, Real(0.0), w1_p1, w1_p2, Real(0.0), w1p,
                                      w1m, theta, Real(0.0));
            hp::reconstruct_scalar_hp(Recon, w4_m2, w4_m1, Real(0.0), w4_p1, w4_p2, Real(0.0), w4p,
                                      w4m, theta, Real(0.0));
          }
          qp0 = rho_c + (w0p + w1p + w4p);
          qm0 = rho_c + (w0m + w1m + w4m);
          qp1 = (wb_active ? Real(0.0) : p_c) + cs2 * (w0p + w4p);
          qm1 = (wb_active ? Real(0.0) : p_c) + cs2 * (w0m + w4m);
          qp2 = vx_c + cs_over_rho * (w4p - w0p);
          qm2 = vx_c + cs_over_rho * (w4m - w0m);
        }
        // Apply CW84 contact steepening, primitive bounds/monotonicity, and shock flattening.
        if constexpr (kHasSteep) {
          const Real st =
              hp::ppm_steepen_eta(rm2[i], rm1[i], rho_c, rp1[i], rp2[i], p_m1[i], p_p1[i], gamma);
          if (st > Real(0.0)) {
            hp::ppm_apply_contact_steepening(rm2[i], rm1[i], rho_c, rp1[i], rp2[i], st, qp0, qm0);
          }
        }
        // Bound reconstructed primitive/dp deltas and apply optional CW84 shock flattening.
        const Real p_bnd_m2 = wb_active ? dp5[0] : p_m2[i];
        const Real p_bnd_m1 = wb_active ? dp5[1] : p_m1[i];
        const Real p_bnd_0 = wb_active ? Real(0.0) : p_c;
        const Real p_bnd_p1 = wb_active ? dp5[3] : p_p1[i];
        const Real p_bnd_p2 = wb_active ? dp5[4] : p_p2[i];
        if constexpr (Recon == WENO3 || Recon == WENO5) {
          hp::weno_enforce_prim_bounds(rm2[i], rm1[i], rho_c, rp1[i], rp2[i], qp0, qm0);
          hp::weno_enforce_prim_bounds(p_bnd_m2, p_bnd_m1, p_bnd_0, p_bnd_p1, p_bnd_p2, qp1, qm1);
          hp::weno_enforce_prim_bounds(vxm2[i], vxm1[i], vx_c, vxp1[i], vxp2[i], qp2, qm2);
          // Apply MP5 monotonicity-preserving bounds and flattening to characteristic MHD deltas.
        } else if constexpr (Recon == MP5) {
          hp::mp5_enforce_prim_bounds(rm2[i], rm1[i], rho_c, rp1[i], rp2[i], qp0, qm0);
          hp::mp5_enforce_prim_bounds(p_bnd_m2, p_bnd_m1, p_bnd_0, p_bnd_p1, p_bnd_p2, qp1, qm1);
          hp::mp5_enforce_prim_bounds(vxm2[i], vxm1[i], vx_c, vxp1[i], vxp2[i], qp2, qm2);
        } else {
          hp::ppm_enforce_prim_monotonicity(rm2[i], rm1[i], rho_c, rp1[i], rp2[i], qp0, qm0);
          hp::ppm_enforce_prim_monotonicity(p_bnd_m2, p_bnd_m1, p_bnd_0, p_bnd_p1, p_bnd_p2, qp1,
                                            qm1);
          hp::ppm_enforce_prim_monotonicity(vxm2[i], vxm1[i], vx_c, vxp1[i], vxp2[i], qp2, qm2);
        }
        if constexpr (kHasFlat) {
          const Real fl = flat_row[i];
          if (fl > Real(0.0)) {
            const Real omf = Real(1.0) - fl;
            qp0 = fl * rho_c + omf * qp0;
            qm0 = fl * rho_c + omf * qm0;
            qp1 = fl * p_bnd_0 + omf * qp1;
            qm1 = fl * p_bnd_0 + omf * qm1;
            qp2 = fl * vx_c + omf * qp2;
            qm2 = fl * vx_c + omf * qm2;
          }
        }
        if (wb_active) {
          qp1 += peq_r;
          qm1 += peq_l;
        }
        ql0[i] = enzo::max(qp0, small_rho);
        qr0[i] = enzo::max(qm0, small_rho);
        ql1[i] = enzo::max(qp1, p_floor);
        qr1[i] = enzo::max(qm1, p_floor);
        ql2[i] = qp2;
        qr2[i] = qm2;
      }
    };
    // Dispatch compile-time specialization over (flat, steep, hypersonic) row traits.
    auto dispatch_fs = [&](auto hyp_tag) noexcept {
      if (flat_row == nullptr) {
        if (has_steep_hd) {
          run_coupled3(std::false_type{}, std::true_type{}, hyp_tag);
        } else {
          run_coupled3(std::false_type{}, std::false_type{}, hyp_tag);
        }
      } else {
        if (has_steep_hd) {
          run_coupled3(std::true_type{}, std::true_type{}, hyp_tag);
        } else {
          run_coupled3(std::true_type{}, std::false_type{}, hyp_tag);
        }
      }
    };
    if (row_has_hypersonic) {
      dispatch_fs(std::true_type{});
    } else {
      dispatch_fs(std::false_type{});
    }
    apply_cell_shock_fallback();
    return;
  }

  // Step 5: Dedner MHD 7+2-wave characteristic projection (7 MHD + 2 GLM Bn/Phi waves).
  const Real gamma = sp.gamma;
  for (int i = 0; i < n_cells; ++i) {
    const Real rho_c = p0[0][i];
    const Real rho = enzo::max(rho_c, small_rho);
    const Real p_c = enzo::max(p0[1][i], p_floor);
    const Real fl = (flat_row != nullptr) ? flat_row[i] : Real(0.0);
    const Real st = (steep_row != nullptr) ? steep_row[i] : Real(0.0);
    const auto eig = hp::make_mhd_eigen7(rho, p_c, p0[5][i], p0[6][i], p0[7][i], gamma);
    Real dp5[5] = {};
    Real peq_r = p_c, peq_l = p_c;
    if (wb_active) {
      if constexpr (Recon == PLM) {
        load_dp3(i, dp5, peq_r, peq_l);
      } else {
        load_dp5(i, dp5, peq_r, peq_l);
      }
    }

    // Project 5-cell primitive (or hydrostatic dp) deltas onto 7 MHD + 2 GLM waves.
    const Real *src_s[5][kMaxRkCoreEq] = {};
    for (int f = 0; f < nc; ++f) {
      src_s[0][f] = pm2[f];
      src_s[1][f] = pm1[f];
      src_s[2][f] = p0[f];
      src_s[3][f] = pp1[f];
      src_s[4][f] = pp2[f];
    }
    Real w_st[5][7] = {};
    Real wm_st[5] = {};
    Real wp_st[5] = {};
    for (int m = 0; m < 5; ++m) {
      if (m == 2) {
        continue;
      }
      if constexpr (Recon == PLM) {
        if (m == 0 || m == 4) {
          continue;
        }
      }
      const Real dp_m = wb_active ? dp5[m] : (src_s[m][1][i] - p_c);
      const Real dW[7] = {src_s[m][0][i] - rho_c,
                          src_s[m][2][i] - p0[2][i],
                          src_s[m][3][i] - p0[3][i],
                          src_s[m][4][i] - p0[4][i],
                          dp_m,
                          src_s[m][6][i] - p0[6][i],
                          src_s[m][7][i] - p0[7][i]};
      hp::mhd_prim_to_char7(dW, eig, w_st[m]);
      hp::glm_prim_to_char2(src_s[m][5][i] - p0[5][i], src_s[m][8][i] - p0[8][i], sp.c_h, wm_st[m],
                            wp_st[m]);
    }
    // Reconstruct 7 MHD + 2 GLM wave families, then transform increments back to primitives.
    Real w_plus[7], w_minus[7];
    for (int c = 0; c < 7; ++c) {
      hp::reconstruct_scalar_hp(Recon, w_st[0][c], w_st[1][c], Real(0.0), w_st[3][c], w_st[4][c],
                                Real(0.0), w_plus[c], w_minus[c], theta, Real(0.0));
    }
    Real wm_p = Real(0.0), wm_m = Real(0.0), wp_p = Real(0.0), wp_m = Real(0.0);
    hp::reconstruct_scalar_hp(Recon, wm_st[0], wm_st[1], Real(0.0), wm_st[3], wm_st[4], Real(0.0),
                              wm_p, wm_m, theta);
    hp::reconstruct_scalar_hp(Recon, wp_st[0], wp_st[1], Real(0.0), wp_st[3], wp_st[4], Real(0.0),
                              wp_p, wp_m, theta);
    Real dWp[7], dWm[7];
    hp::mhd_char7_to_prim(w_plus, eig, dWp);
    hp::mhd_char7_to_prim(w_minus, eig, dWm);
    Real dBn_p = Real(0.0), dPhi_p = Real(0.0), dBn_m = Real(0.0), dPhi_m = Real(0.0);
    hp::glm_char2_to_prim(wm_p, wp_p, sp.c_h, dBn_p, dPhi_p);
    hp::glm_char2_to_prim(wm_m, wp_m, sp.c_h, dBn_m, dPhi_m);

    // Enforce reconstruction-specific monotonicity/bounds, floors, and optional CR scalar.
    const Real dp_all[9] = {dWp[0], dWp[4], dWp[1], dWp[2], dWp[3], dBn_p, dWp[5], dWp[6], dPhi_p};
    const Real dm_all[9] = {dWm[0], dWm[4], dWm[1], dWm[2], dWm[3], dBn_m, dWm[5], dWm[6], dPhi_m};
    if constexpr (Recon == PLM) {
      for (int f = 0; f < 9; ++f) {
        if (wb_active && f == 1) {
          const Real hdq = hp::plm_enforce_prim_monotonicity(dp5[1], Real(0.0), dp5[3], dp_all[1]);
          ql_out[1][i] = peq_r + hdq;
          qr_out[1][i] = peq_l - hdq;
        } else {
          const Real q_c = (f == 1) ? p_c : p0[f][i];
          const Real hdq = hp::plm_enforce_prim_monotonicity(pm1[f][i], q_c, pp1[f][i], dp_all[f]);
          ql_out[f][i] = q_c + hdq;
          qr_out[f][i] = q_c - hdq;
        }
      }
      // Apply WENO3/WENO5 bounds and flattening to characteristic MHD deltas.
    } else if constexpr (Recon == WENO3 || Recon == WENO5) {
      for (int f = 0; f < 9; ++f) {
        if (wb_active && f == 1) {
          Real qp = dp_all[1];
          Real qm = dm_all[1];
          hp::weno_enforce_prim_bounds(dp5[0], dp5[1], Real(0.0), dp5[3], dp5[4], qp, qm);
          if (fl > Real(0.0)) {
            qp *= (Real(1.0) - fl);
            qm *= (Real(1.0) - fl);
          }
          ql_out[1][i] = peq_r + qp;
          qr_out[1][i] = peq_l + qm;
        } else {
          const Real q_c = (f == 1) ? p_c : p0[f][i];
          Real qp = q_c + dp_all[f];
          Real qm = q_c + dm_all[f];
          hp::weno_enforce_prim_bounds(pm2[f][i], pm1[f][i], q_c, pp1[f][i], pp2[f][i], qp, qm);
          if (fl > Real(0.0)) {
            qp = fl * q_c + (Real(1.0) - fl) * qp;
            qm = fl * q_c + (Real(1.0) - fl) * qm;
          }
          ql_out[f][i] = qp;
          qr_out[f][i] = qm;
        }
      }
      // Apply MP5 monotonicity-preserving bounds and flattening to characteristic MHD deltas.
    } else if constexpr (Recon == MP5) {
      for (int f = 0; f < 9; ++f) {
        if (wb_active && f == 1) {
          Real qp = dp_all[1];
          Real qm = dm_all[1];
          hp::mp5_enforce_prim_bounds(dp5[0], dp5[1], Real(0.0), dp5[3], dp5[4], qp, qm);
          if (fl > Real(0.0)) {
            qp *= (Real(1.0) - fl);
            qm *= (Real(1.0) - fl);
          }
          ql_out[1][i] = peq_r + qp;
          qr_out[1][i] = peq_l + qm;
        } else {
          const Real q_c = (f == 1) ? p_c : p0[f][i];
          Real qp = q_c + dp_all[f];
          Real qm = q_c + dm_all[f];
          hp::mp5_enforce_prim_bounds(pm2[f][i], pm1[f][i], q_c, pp1[f][i], pp2[f][i], qp, qm);
          if (fl > Real(0.0)) {
            qp = fl * q_c + (Real(1.0) - fl) * qp;
            qm = fl * q_c + (Real(1.0) - fl) * qm;
          }
          ql_out[f][i] = qp;
          qr_out[f][i] = qm;
        }
      }
      // Enforce PPM/PPM5 monotonicity bounds and flattening on characteristic MHD deltas.
    } else {
      for (int f = 0; f < 9; ++f) {
        if (wb_active && f == 1) {
          Real qp = dp_all[1];
          Real qm = dm_all[1];
          hp::ppm_enforce_prim_monotonicity(dp5[0], dp5[1], Real(0.0), dp5[3], dp5[4], qp, qm);
          if (fl > Real(0.0)) {
            qp *= (Real(1.0) - fl);
            qm *= (Real(1.0) - fl);
          }
          ql_out[1][i] = peq_r + qp;
          qr_out[1][i] = peq_l + qm;
        } else {
          const Real q_c = (f == 1) ? p_c : p0[f][i];
          Real qp = q_c + dp_all[f];
          Real qm = q_c + dm_all[f];
          if (f == 0 && st > Real(0.0)) {
            hp::ppm_apply_contact_steepening(pm2[0][i], pm1[0][i], q_c, pp1[0][i], pp2[0][i], st,
                                             qp, qm);
          }
          hp::ppm_enforce_prim_monotonicity(pm2[f][i], pm1[f][i], q_c, pp1[f][i], pp2[f][i], qp,
                                            qm);
          if (fl > Real(0.0)) {
            qp = fl * q_c + (Real(1.0) - fl) * qp;
            qm = fl * q_c + (Real(1.0) - fl) * qm;
          }
          ql_out[f][i] = qp;
          qr_out[f][i] = qm;
        }
      }
    }
    // Clamp reconstructed MHD density, pressure, and optional CR energy density floors.
    ql_out[0][i] = enzo::max(ql_out[0][i], small_rho);
    qr_out[0][i] = enzo::max(qr_out[0][i], small_rho);
    ql_out[1][i] = enzo::max(ql_out[1][i], p_floor);
    qr_out[1][i] = enzo::max(qr_out[1][i], p_floor);
    if (sp.eq.cr_model) {
      Real cr_p = Real(0.0), cr_m = Real(0.0);
      hp::reconstruct_scalar_hp(Recon, pm2[9][i], pm1[9][i], p0[9][i], pp1[9][i], pp2[9][i], fl,
                                cr_p, cr_m, theta);
      ql_out[9][i] = enzo::max(cr_p, sp.cr_dens_floor);
      qr_out[9][i] = enzo::max(cr_m, sp.cr_dens_floor);
    }
  }
  apply_cell_shock_fallback();
}

// Dispatches runtime `(recon, do_char, is_mhd)` to the matching compile-time
// `reconstruct_row_cpu<Recon, UseChar, IsMHD>` specialization so inner loops remain free of
// reconstruction-method branches. Unknown `recon` values fall back to ZERO.
void dispatch_reconstruct_row_cpu(
    int recon, bool do_char, bool is_mhd, int n_cells, int nc, const Real *const pm2[kMaxRkCoreEq],
    const Real *const pm1[kMaxRkCoreEq], const Real *const p0[kMaxRkCoreEq],
    const Real *const pp1[kMaxRkCoreEq], const Real *const pp2[kMaxRkCoreEq], const Real *flat_row,
    const Real *steep_row, Real *const ql_out[kMaxRkCoreEq], Real *const qr_out[kMaxRkCoreEq],
    const RkStageParams &sp, std::uint8_t *shock_cell_out, const Real *gm2, const Real *gm1,
    const Real *g0, const Real *gp1, const Real *gp2, Real h_phys) noexcept {
  auto run_for_recon = [&](auto recon_tag) noexcept {
    constexpr int R = decltype(recon_tag)::value;
    if (!is_mhd) {
      if (do_char) {
        reconstruct_row_cpu<R, true, false>(n_cells, nc, pm2, pm1, p0, pp1, pp2, flat_row,
                                            steep_row, ql_out, qr_out, sp, shock_cell_out, gm2, gm1,
                                            g0, gp1, gp2, h_phys);
      } else {
        reconstruct_row_cpu<R, false, false>(n_cells, nc, pm2, pm1, p0, pp1, pp2, flat_row,
                                             steep_row, ql_out, qr_out, sp, shock_cell_out, gm2,
                                             gm1, g0, gp1, gp2, h_phys);
      }
    } else {
      if (do_char) {
        reconstruct_row_cpu<R, true, true>(n_cells, nc, pm2, pm1, p0, pp1, pp2, flat_row, steep_row,
                                           ql_out, qr_out, sp, shock_cell_out, gm2, gm1, g0, gp1,
                                           gp2, h_phys);
      } else {
        reconstruct_row_cpu<R, false, true>(n_cells, nc, pm2, pm1, p0, pp1, pp2, flat_row,
                                            steep_row, ql_out, qr_out, sp, shock_cell_out, gm2, gm1,
                                            g0, gp1, gp2, h_phys);
      }
    }
  };
  // Route runtime reconstruction enum through integral_constant tags for full inlining.
  switch (recon) {
    case PLM:
      run_for_recon(std::integral_constant<int, PLM>{});
      break;
    case PPM:
      run_for_recon(std::integral_constant<int, PPM>{});
      break;
    case WENO3:
      run_for_recon(std::integral_constant<int, WENO3>{});
      break;
    case WENO5:
      run_for_recon(std::integral_constant<int, WENO5>{});
      break;
    case PPM5:
      run_for_recon(std::integral_constant<int, PPM5>{});
      break;
    case MP5:
      run_for_recon(std::integral_constant<int, MP5>{});
      break;
    default:
      run_for_recon(std::integral_constant<int, ZERO>{});
      break;
  }
}

}  // namespace enzo::rk::detail
