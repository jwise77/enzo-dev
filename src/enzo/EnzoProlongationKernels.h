/***********************************************************************
/
/  SHARED TARGET-OFFLOADABLE AMR PROLONGATION KERNELS (LAYER 3)
/
/  PURPOSE:
/    Single-source target-offloadable inline implementations of Enzo's
/    SecondOrderA monotonic 8-corner slope-limited prolongation, CIC
/    trilinear prolongation, potential prolongation, and DualEnergy
/    total-energy restoration. Shared by InterpolateBoundaryFromParent,
/    InterpolateFieldValues, and PrepareGravitatingMassField / ProlongPotential.
/
************************************************************************/

#ifndef ENZO_PROLONGATION_KERNELS_H_
#define ENZO_PROLONGATION_KERNELS_H_

#include <cstddef>
#include <cstdint>

#include "EnzoEOS.h"
#include "EnzoExec.h"
#include "EnzoTarget.h"
#include "EnzoTypes.h"
#include "macros_and_parameters.h"

namespace enzo::prolong {

// Shared prolongation method classification used by both
// Grid_InterpolateBoundaryFromParent and Grid_InterpolateFieldValues.
enum class ProlongMethod : std::uint8_t {
  Skip = 0,
  DebugZero = 1,
  SecondOrderA = 2,
  CIC = 3,
  NGP = 4,
};

struct ProlongFieldMeta {
  std::uint8_t valid_ptr = 1;
  std::uint8_t is_conservative = 0;
  std::uint8_t method = static_cast<std::uint8_t>(ProlongMethod::Skip);
  std::uint8_t posflag = 0;
};

inline ProlongMethod classify_prolong_method(bool is_debug, bool no_interp, bool is_ray_segments,
                                             bool is_zeus, int interp_method,
                                             int sob_flag) noexcept {
  if (is_debug) {
    return ProlongMethod::DebugZero;
  }
  if (no_interp) {
    return is_ray_segments ? ProlongMethod::Skip : ProlongMethod::NGP;
  }
  const int lm = is_zeus ? ((sob_flag == 0) ? SecondOrderA : SecondOrderC) : interp_method;
  if (lm == SecondOrderA || (lm == SecondOrderB && sob_flag == 2)) {
    return ProlongMethod::SecondOrderA;
  }
  if (lm == SecondOrderC) {
    return ProlongMethod::CIC;
  }
  return ProlongMethod::NGP;
}

ENZO_BEGIN_DECLARE_TARGET

// Computes the monotonic SecondOrderA 3D slopes (fx, fy, fz) from the 8 cell
// corner averages (w000..w111) and cell-centered mean `fbar`. Latches error
// code 1 (NaN input) or 2 (NaN slope sum) into `d_err` if non-null.
inline void compute_second_order_a_slopes_from_corners(Real fbar, Real w000, Real w100, Real w010,
                                                       Real w110, Real w001, Real w101, Real w011,
                                                       Real w111, Real tiny_val, Real eps_denom,
                                                       std::int32_t *d_err, Real &fx, Real &fy,
                                                       Real &fz) noexcept {
  if (fbar != fbar) {
    enzo::exec::latch_device_error(d_err, 1);
  }

  Real delf0 = enzo::min(enzo::abs(fbar - w000), enzo::abs(fbar - w111)) *
               ((fbar - w000 >= Real(0.0)) ? Real(1.0) : Real(-1.0));
  if ((w111 - fbar) * (fbar - w000) <= Real(0.0)) {
    delf0 = Real(0.0);
  }

  Real delf1 = enzo::min(enzo::abs(fbar - w100), enzo::abs(fbar - w011)) *
               ((fbar - w100 >= Real(0.0)) ? Real(1.0) : Real(-1.0));
  if ((w011 - fbar) * (fbar - w100) <= Real(0.0)) {
    delf1 = Real(0.0);
  }

  Real delf2 = enzo::min(enzo::abs(fbar - w010), enzo::abs(fbar - w101)) *
               ((fbar - w010 >= Real(0.0)) ? Real(1.0) : Real(-1.0));
  if ((w101 - fbar) * (fbar - w010) <= Real(0.0)) {
    delf2 = Real(0.0);
  }

  Real delf3 = enzo::min(enzo::abs(fbar - w001), enzo::abs(fbar - w110)) *
               ((fbar - w001 >= Real(0.0)) ? Real(1.0) : Real(-1.0));
  if ((w110 - fbar) * (fbar - w001) <= Real(0.0)) {
    delf3 = Real(0.0);
  }

  Real sprime = Real(1.0);
  if (delf0 == Real(0.0)) {
    const Real dsum = delf1 + delf2 + delf3;
    delf0 = Real(1.0e-5) * ((dsum >= Real(0.0)) ? tiny_val : -tiny_val);
    sprime = Real(1.0);
  } else {
    const Real sr = (delf1 + delf2 + delf3) / delf0;
    sprime = enzo::min(enzo::max(sr, Real(0.0)), Real(1.0));
  }

  Real chi1 = (delf1 / delf0 > Real(0.0)) ? Real(0.0) : Real(1.0);
  Real chi2 = (delf2 / delf0 > Real(0.0)) ? Real(0.0) : Real(1.0);
  Real chi3 = (delf3 / delf0 > Real(0.0)) ? Real(0.0) : Real(1.0);

  chi1 = (Real(1.0) - sprime) * chi1 + sprime * (Real(1.0) - chi1);
  chi2 = (Real(1.0) - sprime) * chi2 + sprime * (Real(1.0) - chi2);
  chi3 = (Real(1.0) - sprime) * chi3 + sprime * (Real(1.0) - chi3);

  if (sprime != Real(0.0) && sprime != Real(1.0)) {
    chi1 = Real(0.0);
    chi2 = Real(0.0);
    chi3 = Real(0.0);
  }

  Real frac = -((-delf0 * sprime) + (Real(1.0) - chi1) * delf1 + (Real(1.0) - chi2) * delf2 +
                (Real(1.0) - chi3) * delf3) /
              (chi1 * delf1 + chi2 * delf2 + chi3 * delf3 + eps_denom);
  frac = enzo::min(frac, Real(1.0));
  if (chi1 + chi2 + chi3 == Real(0.0)) {
    frac = Real(0.0);
  }
  frac = enzo::max(frac, Real(0.0));

  const Real delf1new = frac * chi1 * delf1 + (Real(1.0) - chi1) * delf1;
  const Real delf2new = frac * chi2 * delf2 + (Real(1.0) - chi2) * delf2;
  const Real delf3new = frac * chi3 * delf3 + (Real(1.0) - chi3) * delf3;
  const Real sum_d = delf1new + delf2new + delf3new;
  if (sum_d != sum_d) {
    enzo::exec::latch_device_error(d_err, 2);
  }

  fx = delf2new + delf3new;
  fy = delf1new + delf3new;
  fz = delf1new + delf2new;
}

// Computes the 8 cell-corner averages and monotonic SecondOrderA slopes from a
// 3x3x3 parent stencil loaded via `loader(px, py, pz)`.
template <typename ParentLoaderT>
inline void compute_second_order_a_slopes_3d(ParentLoaderT &&load_p, int pi, int pj, int pk,
                                             Real tiny_val, Real eps_denom, std::int32_t *d_err,
                                             Real &fbar, Real &fx, Real &fy, Real &fz) noexcept {
  const Real p000 = load_p(pi - 1, pj - 1, pk - 1);
  const Real p100 = load_p(pi, pj - 1, pk - 1);
  const Real p200 = load_p(pi + 1, pj - 1, pk - 1);
  const Real p010 = load_p(pi - 1, pj, pk - 1);
  const Real p110 = load_p(pi, pj, pk - 1);
  const Real p210 = load_p(pi + 1, pj, pk - 1);
  const Real p020 = load_p(pi - 1, pj + 1, pk - 1);
  const Real p120 = load_p(pi, pj + 1, pk - 1);
  const Real p220 = load_p(pi + 1, pj + 1, pk - 1);

  const Real p001 = load_p(pi - 1, pj - 1, pk);
  const Real p101 = load_p(pi, pj - 1, pk);
  const Real p201 = load_p(pi + 1, pj - 1, pk);
  const Real p011 = load_p(pi - 1, pj, pk);
  fbar = load_p(pi, pj, pk);
  const Real p211 = load_p(pi + 1, pj, pk);
  const Real p021 = load_p(pi - 1, pj + 1, pk);
  const Real p121 = load_p(pi, pj + 1, pk);
  const Real p221 = load_p(pi + 1, pj + 1, pk);

  const Real p002 = load_p(pi - 1, pj - 1, pk + 1);
  const Real p102 = load_p(pi, pj - 1, pk + 1);
  const Real p202 = load_p(pi + 1, pj - 1, pk + 1);
  const Real p012 = load_p(pi - 1, pj, pk + 1);
  const Real p112 = load_p(pi, pj, pk + 1);
  const Real p212 = load_p(pi + 1, pj, pk + 1);
  const Real p022 = load_p(pi - 1, pj + 1, pk + 1);
  const Real p122 = load_p(pi, pj + 1, pk + 1);
  const Real p222 = load_p(pi + 1, pj + 1, pk + 1);

  const Real w000 = Real(0.125) * (p000 + p001 + p010 + p011 + p100 + p101 + p110 + fbar);
  const Real w100 = Real(0.125) * (p100 + p101 + p110 + fbar + p200 + p201 + p210 + p211);
  const Real w010 = Real(0.125) * (p010 + p011 + p020 + p021 + p110 + fbar + p120 + p121);
  const Real w110 = Real(0.125) * (p110 + fbar + p120 + p121 + p210 + p211 + p220 + p221);
  const Real w001 = Real(0.125) * (p001 + p002 + p011 + p012 + p101 + p102 + fbar + p112);
  const Real w101 = Real(0.125) * (p101 + p102 + fbar + p112 + p201 + p202 + p211 + p212);
  const Real w011 = Real(0.125) * (p011 + p012 + p021 + p022 + fbar + p112 + p121 + p122);
  const Real w111 = Real(0.125) * (fbar + p112 + p121 + p122 + p211 + p212 + p221 + p222);

  compute_second_order_a_slopes_from_corners(fbar, w000, w100, w010, w110, w001, w101, w011, w111,
                                             tiny_val, eps_denom, d_err, fx, fy, fz);
}

// Evaluates trilinear interpolation on the 2x2x2 cube `[ip..ip+1] x [jp..jp+1] x [kp..kp+1]`.
template <typename ParentLoaderT>
inline Real eval_trilinear_3d(ParentLoaderT &&load_p, int ip, int jp, int kp, Real dx, Real dy,
                              Real dz) noexcept {
  const Real omx = Real(1.0) - dx;
  const Real omy = Real(1.0) - dy;
  const Real omz = Real(1.0) - dz;
  return dx * dy * dz * load_p(ip, jp, kp) + omx * dy * dz * load_p(ip + 1, jp, kp) +
         dx * omy * dz * load_p(ip, jp + 1, kp) + omx * omy * dz * load_p(ip + 1, jp + 1, kp) +
         dx * dy * omz * load_p(ip, jp, kp + 1) + omx * dy * omz * load_p(ip + 1, jp, kp + 1) +
         dx * omy * omz * load_p(ip, jp + 1, kp + 1) +
         omx * omy * omz * load_p(ip + 1, jp + 1, kp + 1);
}

// Computes trilinear potential prolongation value at child 1-based coordinates
// `(i, j, k)` from a 3D source array `src` with dimensions `(sdim0, sdim1, sdim2)`.
inline Real prolong_potential_cell_3d(const Real *src, int sdim0, int sdim1, int sdim2,
                                      std::size_t sstride, int start0, int start1, int start2,
                                      Real fact0, Real fact1, Real fact2, int i, int j, int k,
                                      Real half = Real(0.5001)) noexcept {
  const Real edge0 = static_cast<Real>(sdim0) - half;
  const Real edge1 = static_cast<Real>(sdim1) - half;
  const Real edge2 = static_cast<Real>(sdim2) - half;

  const Real z =
      enzo::min(enzo::max((static_cast<Real>(k + start2) - Real(0.5)) * fact2, half), edge2);
  const int k1 = static_cast<int>(z + Real(0.5)) - 1;
  const Real dz = static_cast<Real>(k1 + 1) + Real(0.5) - z;
  const Real om_dz = Real(1.0) - dz;

  const Real y =
      enzo::min(enzo::max((static_cast<Real>(j + start1) - Real(0.5)) * fact1, half), edge1);
  const int j1 = static_cast<int>(y + Real(0.5)) - 1;
  const Real dy = static_cast<Real>(j1 + 1) + Real(0.5) - y;
  const Real om_dy = Real(1.0) - dy;

  const Real x =
      enzo::min(enzo::max((static_cast<Real>(i + start0) - Real(0.5)) * fact0, half), edge0);
  const int i1 = static_cast<int>(x + Real(0.5)) - 1;
  const Real dx = static_cast<Real>(i1 + 1) + Real(0.5) - x;
  const Real om_dx = Real(1.0) - dx;

  const Real w00 = dy * dz;
  const Real w01 = om_dy * dz;
  const Real w10 = dy * om_dz;
  const Real w11 = om_dy * om_dz;
  const std::size_t s00 = static_cast<std::size_t>(k1) * sstride +
                          static_cast<std::size_t>(j1) * static_cast<std::size_t>(sdim0) +
                          static_cast<std::size_t>(i1);
  const std::size_t s01 = s00 + static_cast<std::size_t>(sdim0);
  const std::size_t s10 = s00 + sstride;
  const std::size_t s11 = s10 + static_cast<std::size_t>(sdim0);
  return (src[s00] * dx + src[s00 + 1] * om_dx) * w00 +
         (src[s01] * dx + src[s01 + 1] * om_dx) * w01 +
         (src[s10] * dx + src[s10 + 1] * om_dx) * w10 +
         (src[s11] * dx + src[s11 + 1] * om_dx) * w11;
}

// Reconstructs TotalEnergy from GasEnergy + KE (+ ME for MHD_RK) in a single
// slab cell `cell_idx` under DualEnergyFormalism.
inline void restore_def_total_energy_cell(Real *slab, std::size_t stride, std::size_t cell_idx,
                                          int dens_f, int ge_f, int te_f, int v1_f, int v2_f,
                                          int v3_f, int b1_f, int b2_f, int b3_f,
                                          bool use_mhd_rk) noexcept {
  const Real rho = slab[static_cast<std::size_t>(dens_f) * stride + cell_idx];
  const Real ge = slab[static_cast<std::size_t>(ge_f) * stride + cell_idx];
  const Real vx = slab[static_cast<std::size_t>(v1_f) * stride + cell_idx];
  const Real vy = slab[static_cast<std::size_t>(v2_f) * stride + cell_idx];
  const Real vz = slab[static_cast<std::size_t>(v3_f) * stride + cell_idx];
  const Real bx = use_mhd_rk ? slab[static_cast<std::size_t>(b1_f) * stride + cell_idx] : Real(0.0);
  const Real by = use_mhd_rk ? slab[static_cast<std::size_t>(b2_f) * stride + cell_idx] : Real(0.0);
  const Real bz = use_mhd_rk ? slab[static_cast<std::size_t>(b3_f) * stride + cell_idx] : Real(0.0);
  slab[static_cast<std::size_t>(te_f) * stride + cell_idx] =
      enzo::eos::restore_total_energy(ge, rho, vx, vy, vz, bx, by, bz, 3, use_mhd_rk);
}

ENZO_END_DECLARE_TARGET

}  // namespace enzo::prolong

#endif  // ENZO_PROLONGATION_KERNELS_H_
