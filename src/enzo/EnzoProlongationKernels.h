/***********************************************************************
/
/  SHARED TARGET-OFFLOADABLE AMR PROLONGATION KERNELS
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

#if !defined(ENZO_GPU_GRAPH_DEVICE)
#include <cstddef>
#include <cstdint>
#include <limits>

#include "EnzoExec.h"
#include "macros_and_parameters.h"
#else
#include "EnzoGraphDeviceStd.h"
#endif

#include "EnzoEOS.h"
#include "EnzoTarget.h"
#include "EnzoTypes.h"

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

#if !defined(ENZO_GPU_GRAPH_DEVICE)
// Classifies a baryon field's prolongation scheme from debug/field flags and
// hydro method (`SecondOrderB` with `sob_flag == 2` maps to `SecondOrderA`;
// ZEUS switches between `SecondOrderA` and `SecondOrderC` via `sob_flag`).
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
#endif

// Begin target-offloadable scalar-only prolongation kernels (maxLOCAL = 0).
ENZO_BEGIN_DECLARE_TARGET

#if defined(__clang__) || defined(__GNUC__)
#define ENZO_PROLONG_ALWAYS_INLINE [[gnu::always_inline]] ENZO_HD inline
#else
#define ENZO_PROLONG_ALWAYS_INLINE ENZO_HD inline
#endif

// Branchless value-returning core of monotonic SecondOrderA 3D slope limiting
// from the 8 cell-corner averages (w000..w111) and cell-centered mean `fbar`.
// Returns 0 on success, 1 on NaN `fbar`, or 2 on NaN slope sum.
ENZO_PROLONG_ALWAYS_INLINE int compute_second_order_a_slopes_from_corners_val(Real fbar, Real w000,
                                                                              Real w100, Real w010,
                                                                              Real w110, Real w001,
                                                                              Real w101, Real w011,
                                                                              Real w111,
                                                                              Real tiny_val,
                                                                              Real eps_denom,
                                                                              Real &fx, Real &fy,
                                                                              Real &fz) noexcept {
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

  // Clamp `sprime` in [0, 1] so the main-diagonal difference `delf0` matches the
  // three opposing diagonal sums; use a signed `1e-5 * tiny_val` floor if zero.
  // FP32 multiplies by reciprocal for AVX-512 throughput; FP64 uses exact divisions
  // to preserve strict bitwise answer parity.
  const Real dsum = delf1 + delf2 + delf3;
  const bool d0_zero = (delf0 == Real(0.0));
  const Real delf0_safe =
      d0_zero ? (Real(1.0e-5) * ((dsum >= Real(0.0)) ? tiny_val : -tiny_val)) : delf0;
  Real sprime = Real(1.0);
  Real chi1 = Real(1.0);
  Real chi2 = Real(1.0);
  Real chi3 = Real(1.0);
  if constexpr (sizeof(Real) == 4) {
    const Real inv_delf0 = Real(1.0) / delf0_safe;
    sprime = d0_zero ? Real(1.0) : enzo::min(enzo::max(dsum * inv_delf0, Real(0.0)), Real(1.0));
    chi1 = (delf1 * inv_delf0 > Real(0.0)) ? Real(0.0) : Real(1.0);
    chi2 = (delf2 * inv_delf0 > Real(0.0)) ? Real(0.0) : Real(1.0);
    chi3 = (delf3 * inv_delf0 > Real(0.0)) ? Real(0.0) : Real(1.0);
  } else {
    sprime = d0_zero ? Real(1.0) : enzo::min(enzo::max(dsum / delf0_safe, Real(0.0)), Real(1.0));
    chi1 = (delf1 / delf0_safe > Real(0.0)) ? Real(0.0) : Real(1.0);
    chi2 = (delf2 / delf0_safe > Real(0.0)) ? Real(0.0) : Real(1.0);
    chi3 = (delf3 / delf0_safe > Real(0.0)) ? Real(0.0) : Real(1.0);
  }

  chi1 = (Real(1.0) - sprime) * chi1 + sprime * (Real(1.0) - chi1);
  chi2 = (Real(1.0) - sprime) * chi2 + sprime * (Real(1.0) - chi2);
  chi3 = (Real(1.0) - sprime) * chi3 + sprime * (Real(1.0) - chi3);

  const bool mid_sprime = (sprime != Real(0.0) && sprime != Real(1.0));
  if (mid_sprime) {
    chi1 = Real(0.0);
    chi2 = Real(0.0);
    chi3 = Real(0.0);
  }

  // Scale sign-consistent opposing diagonals by `frac` in [0, 1] to preserve
  // monotonicity and zero-mean balance, then sum pairs into (fx, fy, fz).
  Real frac = -((-delf0_safe * sprime) + (Real(1.0) - chi1) * delf1 + (Real(1.0) - chi2) * delf2 +
                (Real(1.0) - chi3) * delf3) /
              (chi1 * delf1 + chi2 * delf2 + chi3 * delf3 + eps_denom);
  frac = enzo::min(frac, Real(1.0));
  frac = (chi1 + chi2 + chi3 == Real(0.0)) ? Real(0.0) : frac;
  frac = enzo::max(frac, Real(0.0));

  const Real delf1new = frac * chi1 * delf1 + (Real(1.0) - chi1) * delf1;
  const Real delf2new = frac * chi2 * delf2 + (Real(1.0) - chi2) * delf2;
  const Real delf3new = frac * chi3 * delf3 + (Real(1.0) - chi3) * delf3;
  const Real sum_d = delf1new + delf2new + delf3new;

  fx = delf2new + delf3new;
  fy = delf1new + delf3new;
  fz = delf1new + delf2new;
  return (fbar != fbar) ? 1 : ((sum_d != sum_d) ? 2 : 0);
}

// Computes monotonic SecondOrderA 3D slopes (fx, fy, fz) from the 8 cell-corner
// averages (w000..w111) and cell-centered mean `fbar` using scalar registers
// only (`maxLOCAL = 0`). Inputs/outputs are in field units (specific or conserved
// depending on caller). Latches device error 1 (NaN `fbar`) or 2 (NaN slope sum)
// into `d_err` if non-null. Safe for host and target-offloaded execution.
ENZO_PROLONG_ALWAYS_INLINE void compute_second_order_a_slopes_from_corners(
    Real fbar, Real w000, Real w100, Real w010, Real w110, Real w001, Real w101, Real w011,
    Real w111, Real tiny_val, Real eps_denom, std::int32_t *d_err, Real &fx, Real &fy,
    Real &fz) noexcept {
  const int err = compute_second_order_a_slopes_from_corners_val(
      fbar, w000, w100, w010, w110, w001, w101, w011, w111, tiny_val, eps_denom, fx, fy, fz);
  if (err != 0) {
#if defined(ENZO_GPU_GRAPH_DEVICE)
    if (d_err != nullptr) {
#if defined(ENZO_GRAPH_OPENCL_CPP)
      atomic_store_explicit(reinterpret_cast<volatile atomic_int *>(d_err), err,
                            memory_order_relaxed);
#elif defined(__CUDA_ARCH__) || defined(__HIP_DEVICE_COMPILE__)
      atomicExch(d_err, err);
#else
      *d_err = err;
#endif
    }
#else
    enzo::exec::latch_device_error(d_err, err);
#endif
  }
}

// Computes the 8 cell-corner averages and monotonic SecondOrderA slopes from a
// 3x3x3 parent stencil loaded via `loader(px, py, pz)`.
template <typename ParentLoaderT>
ENZO_PROLONG_ALWAYS_INLINE void compute_second_order_a_slopes_3d(
    ParentLoaderT &&load_p, int pi, int pj, int pk, Real tiny_val, Real eps_denom,
    std::int32_t *d_err, Real &fbar, Real &fx, Real &fy, Real &fz) noexcept {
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

  // Form the 8 corner averages (w000..w111) from overlapping 2x2x2 blocks of the
  // 3x3x3 parent stencil around `fbar`, then evaluate monotonic slopes.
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
ENZO_PROLONG_ALWAYS_INLINE Real eval_trilinear_3d(ParentLoaderT &&load_p, int ip, int jp, int kp,
                                                  Real dx, Real dy, Real dz) noexcept {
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
ENZO_PROLONG_ALWAYS_INLINE Real prolong_potential_cell_3d(const Real *src, int sdim0, int sdim1,
                                                          int sdim2, std::size_t sstride,
                                                          int start0, int start1, int start2,
                                                          Real fact0, Real fact1, Real fact2, int i,
                                                          int j, int k,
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
ENZO_PROLONG_ALWAYS_INLINE void restore_def_total_energy_cell(Real *slab, std::size_t stride,
                                                              std::size_t cell_idx, int dens_f,
                                                              int ge_f, int te_f, int v1_f,
                                                              int v2_f, int v3_f, int b1_f,
                                                              int b2_f, int b3_f,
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

// Computes the center value `q_bar` and [q_min, q_max] range of an intensive
// (specific) parent quantity over the 3^rank stencil centered at `(pi, pj, pk)`.
template <typename SpecificLoaderT>
ENZO_PROLONG_ALWAYS_INLINE void compute_specific_stencil_bounds_3d(SpecificLoaderT &&load_q, int pi,
                                                                   int pj, int pk, int rank,
                                                                   Real &q_bar, Real &q_min,
                                                                   Real &q_max) noexcept {
  q_bar = load_q(pi, pj, pk);
  q_min = q_bar;
  q_max = q_bar;
  const int dj_max = (rank >= 2) ? 1 : 0;
  const int dk_max = (rank >= 3) ? 1 : 0;
  for (int dk = -dk_max; dk <= dk_max; ++dk) {
    for (int dj = -dj_max; dj <= dj_max; ++dj) {
      for (int di = -1; di <= 1; ++di) {
        const Real q = load_q(pi + di, pj + dj, pk + dk);
        if (q < q_min) {
          q_min = q;
        }
        if (q > q_max) {
          q_max = q;
        }
      }
    }
  }
}

// Zhang-Shu bound-preserving slope limiter for conservative SecondOrderA
// prolongation of Q = rho * q. Scales only the subgrid specific-gradient slope
// (Q_d - q_bar * rho_d) by theta in [0, 1] so that q_c = Q_c / rho_c remains
// within the 3^rank parent stencil bounds [q_min, q_max] at all child cells
// while preserving exact parent conservation (<Q_c> = rho_bar * q_bar).
ENZO_PROLONG_ALWAYS_INLINE void limit_conservative_second_order_a_slopes_3d(
    Real rho_bar, Real rho_x, Real rho_y, Real rho_z, Real q_bar, Real q_min, Real q_max, int r0,
    int r1, int r2, Real &Qx, Real &Qy, Real &Qz) noexcept {
  if (!(rho_bar > Real(0.0))) {
    Qx = Real(0.0);
    Qy = Real(0.0);
    Qz = Real(0.0);
    return;
  }

  const Real ax =
      (r0 > 1) ? (Real(0.5) * static_cast<Real>(r0 - 1) / static_cast<Real>(r0)) : Real(0.0);
  const Real ay =
      (r1 > 1) ? (Real(0.5) * static_cast<Real>(r1 - 1) / static_cast<Real>(r1)) : Real(0.0);
  const Real az =
      (r2 > 1) ? (Real(0.5) * static_cast<Real>(r2 - 1) / static_cast<Real>(r2)) : Real(0.0);

  // Isolate the specific-gradient slopes `dQ = Q_d - q_bar * rho_d` and set
  // roundoff tolerance `tol` plus allowed deviations from parent cell `q_bar`.
  const Real dQx = Qx - q_bar * rho_x;
  const Real dQy = Qy - q_bar * rho_y;
  const Real dQz = Qz - q_bar * rho_z;

  const Real scale = enzo::max(enzo::max(enzo::abs(q_bar), Real(1.0)),
                               enzo::max(enzo::abs(q_min), enzo::abs(q_max)));
  const Real eps_r =
      (sizeof(Real) == 4) ? static_cast<Real>(1.1920928955078125e-7)
                          : static_cast<Real>(2.2204460492503131e-16);
  const Real tol = Real(16.0) * eps_r * scale;
  const Real hi_allow = enzo::max(Real(0.0), q_max - q_bar);
  const Real lo_allow = enzo::min(Real(0.0), q_min - q_bar);

  // Check density positivity and specific bounds at all 8 farthest child corners;
  // scaling only `dQ` by `theta` in [0, 1] preserves <Q_c> = rho_bar * q_bar.
  Real theta = Real(1.0);
  for (int corner = 0; corner < 8; ++corner) {
    const Real ox = (corner & 1) ? ax : -ax;
    const Real oy = (corner & 2) ? ay : -ay;
    const Real oz = (corner & 4) ? az : -az;
    const Real rho_c = rho_bar + ox * rho_x + oy * rho_y + oz * rho_z;
    if (!(rho_c > Real(0.0))) {
      theta = Real(0.0);
      break;
    }
    const Real dq_c = (ox * dQx + oy * dQy + oz * dQz) / rho_c;
    if (dq_c > hi_allow + tol) {
      theta = enzo::min(theta, hi_allow / dq_c);
    } else if (dq_c < lo_allow - tol) {
      theta = enzo::min(theta, lo_allow / dq_c);
    }
  }

  if (theta < Real(1.0)) {
    theta = enzo::max(Real(0.0), theta);
    Qx = q_bar * rho_x + theta * dQx;
    Qy = q_bar * rho_y + theta * dQy;
    Qz = q_bar * rho_z + theta * dQz;
  }
}

#if !defined(ENZO_GPU_GRAPH_DEVICE)

// Positive-internal-energy quadratic scaling factor gamma in [0, 1] for a child
// cell under ConservativeInterpolation with DualEnergyFormalism == 0:
//   e_int(gamma) = [E_bar + gamma*(E_c - E_bar)] - 0.5*|v_bar + gamma*(v_c - v_bar)|^2 - e_mag_c
// Returns 1.0 when e_int(1) >= e_floor, or the exact root in [0, 1) when
// e_int(0) > e_floor > e_int(1).
inline Real non_def_child_energy_positivity_gamma(Real E_bar, Real vx_bar, Real vy_bar, Real vz_bar,
                                                  Real E_c, Real vx_c, Real vy_c, Real vz_c,
                                                  Real e_mag_c, Real e_floor) noexcept {
  const Real ke_c = Real(0.5) * (vx_c * vx_c + vy_c * vy_c + vz_c * vz_c);
  if (E_c - ke_c - e_mag_c >= e_floor) {
    return Real(1.0);
  }
  const Real ke_bar = Real(0.5) * (vx_bar * vx_bar + vy_bar * vy_bar + vz_bar * vz_bar);
  const Real c0 = E_bar - ke_bar - e_mag_c;
  if (!(c0 > e_floor)) {
    return Real(0.0);
  }
  const Real dE = E_c - E_bar;
  const Real dvx = vx_c - vx_bar;
  const Real dvy = vy_c - vy_bar;
  const Real dvz = vz_c - vz_bar;
  const Real A = Real(0.5) * (dvx * dvx + dvy * dvy + dvz * dvz);
  const Real B = dE - (vx_bar * dvx + vy_bar * dvy + vz_bar * dvz);
  const Real C = c0 - e_floor;
  const Real disc = enzo::max(Real(0.0), B * B + Real(4.0) * A * C);
  const Real denom = std::sqrt(disc) - B;
  if (!(denom > Real(0.0))) {
    return Real(0.0);
  }
  return enzo::min(Real(1.0), enzo::max(Real(0.0), (Real(2.0) * C) / denom));
}

// End target-offloadable prolongation kernels region.
ENZO_END_DECLARE_TARGET

// Host-only coarse-block Zhang-Shu bound-preserving limiter applied right after
// `div3d` converts a conservatively prolonged child buffer `child_q` (dimensions
// `temp_dim`) from conserved Q = rho * q back to specific values q.
//
// Works across 1D/2D/3D and all prolongation orders (SecondOrderA/B/C, PPM5,
// WENOZ). Rescaling each child block toward its parent mean `q_bar` by a uniform
// `theta` in [0, 1] enforces `q_c in [q_min, q_max]` over the 3^rank parent
// stencil while preserving exact conservation:
//   sum_{c in P} rho_c * q_c = N_c * rho_bar * q_bar.
// Requires non-null host pointers and positive `parent_density` in active blocks.
inline void limit_conservative_prolonged_specific_grid(int rank, const Real *parent_conserved,
                                                       const Real *parent_density,
                                                       const int parent_dim[3],
                                                       const int parent_temp_start_index[3],
                                                       const int refinement[3], Real *child_q,
                                                       const int temp_dim[3]) noexcept {
  if (rank < 1 || rank > 3 || parent_conserved == nullptr || parent_density == nullptr ||
      child_q == nullptr) {
    return;
  }

  const int r0 = (rank >= 1 && refinement[0] > 0) ? refinement[0] : 1;
  const int r1 = (rank >= 2 && refinement[1] > 0) ? refinement[1] : 1;
  const int r2 = (rank >= 3 && refinement[2] > 0) ? refinement[2] : 1;
  const int pad0 = (rank >= 1) ? (parent_temp_start_index[0] / r0) : 0;
  const int pad1 = (rank >= 2) ? (parent_temp_start_index[1] / r1) : 0;
  const int pad2 = (rank >= 3) ? (parent_temp_start_index[2] / r2) : 0;
  const int cdim0 = (rank >= 1) ? (temp_dim[0] / r0) : 1;
  const int cdim1 = (rank >= 2) ? (temp_dim[1] / r1) : 1;
  const int cdim2 = (rank >= 3) ? (temp_dim[2] / r2) : 1;

  const std::size_t pd0 = static_cast<std::size_t>(parent_dim[0]);
  const std::size_t pplane = pd0 * static_cast<std::size_t>((rank >= 2) ? parent_dim[1] : 1);
  const std::size_t td0 = static_cast<std::size_t>(temp_dim[0]);
  const std::size_t tplane = td0 * static_cast<std::size_t>((rank >= 2) ? temp_dim[1] : 1);

  // Precompute max valid parent indices and a clamped host loader returning
  // specific value `parent_conserved / parent_density` (0 where density <= 0).
  const int pmax0 = parent_dim[0] - 1;
  const int pmax1 = ((rank >= 2) ? parent_dim[1] : 1) - 1;
  const int pmax2 = ((rank >= 3) ? parent_dim[2] : 1) - 1;

  auto load_q_clamped = [&](int px, int py, int pz) -> Real {
    const int cx = enzo::min(enzo::max(px, 0), pmax0);
    const int cy = enzo::min(enzo::max(py, 0), pmax1);
    const int cz = enzo::min(enzo::max(pz, 0), pmax2);
    const std::size_t idx = static_cast<std::size_t>(cz) * pplane +
                            static_cast<std::size_t>(cy) * pd0 + static_cast<std::size_t>(cx);
    const Real rho = parent_density[idx];
    return (rho > Real(0.0)) ? (parent_conserved[idx] / rho) : Real(0.0);
  };

  for (int k = 0; k < cdim2; ++k) {
    const int pk = pad2 + k;
    for (int j = 0; j < cdim1; ++j) {
      const int pj = pad1 + j;
      for (int i = 0; i < cdim0; ++i) {
        const int pi = pad0 + i;
        const std::size_t p_center = static_cast<std::size_t>(pk) * pplane +
                                     static_cast<std::size_t>(pj) * pd0 +
                                     static_cast<std::size_t>(pi);
        if (!(parent_density[p_center] > Real(0.0))) {
          continue;
        }

        // Gather 3^rank stencil bounds [q_min, q_max] around parent mean `q_bar`
        // with roundoff margin `tol = 16 * eps * scale`.
        Real q_bar = Real(0.0), q_min = Real(0.0), q_max = Real(0.0);
        compute_specific_stencil_bounds_3d(load_q_clamped, pi, pj, pk, rank, q_bar, q_min, q_max);

        const Real scale = enzo::max(enzo::max(enzo::abs(q_bar), Real(1.0)),
                                     enzo::max(enzo::abs(q_min), enzo::abs(q_max)));
        const Real eps_r = (sizeof(Real) == 4) ? static_cast<Real>(1.1920928955078125e-7)
                                               : static_cast<Real>(2.2204460492503131e-16);
        const Real tol = Real(16.0) * eps_r * scale;
        const Real hi_allow = enzo::max(Real(0.0), q_max - q_bar);
        const Real lo_allow = enzo::min(Real(0.0), q_min - q_bar);

        // Pass 1: find the largest `theta` in [0, 1] keeping every child in the
        // refined r0 x r1 x r2 block within `[q_min - tol, q_max + tol]`.
        Real theta = Real(1.0);
        const int ck0 = k * r2;
        const int cj0 = j * r1;
        const int ci0 = i * r0;
        for (int k1 = 0; k1 < r2; ++k1) {
          const std::size_t k_off = static_cast<std::size_t>(ck0 + k1) * tplane;
          for (int j1 = 0; j1 < r1; ++j1) {
            const std::size_t row = k_off + static_cast<std::size_t>(cj0 + j1) * td0;
            for (int i1 = 0; i1 < r0; ++i1) {
              const Real dq = child_q[row + static_cast<std::size_t>(ci0 + i1)] - q_bar;
              if (dq > hi_allow + tol) {
                theta = enzo::min(theta, hi_allow / dq);
              } else if (dq < lo_allow - tol) {
                theta = enzo::min(theta, lo_allow / dq);
              }
            }
          }
        }

        // Pass 2: contract child deviations uniformly toward `q_bar` only when
        // limiting triggered so mass-weighted sums stay conserved.
        if (theta < Real(1.0)) {
          theta = enzo::max(Real(0.0), theta);
          for (int k1 = 0; k1 < r2; ++k1) {
            const std::size_t k_off = static_cast<std::size_t>(ck0 + k1) * tplane;
            for (int j1 = 0; j1 < r1; ++j1) {
              const std::size_t row = k_off + static_cast<std::size_t>(cj0 + j1) * td0;
              for (int i1 = 0; i1 < r0; ++i1) {
                Real &qc = child_q[row + static_cast<std::size_t>(ci0 + i1)];
                qc = q_bar + theta * (qc - q_bar);
              }
            }
          }
        }
      }
    }
  }
}

// Host-side vectorized single-y Z-pair builder for sliding-Y SecondOrderA prolongation:
// loads only 3 parent Z-rows `(y, z-1..z+1)` per y-step instead of 9, cutting parent
// loads and temporal blends 3x across consecutive y rows while preserving exact sums.
template <typename ParentLoaderT>
#if defined(__clang__) && (defined(__x86_64__) || defined(_M_X64))
__attribute__((min_vector_width(512)))
#endif
inline void build_second_order_a_zpair_row(const ParentLoaderT &load_p, int x0, int y, int z,
                                           int len, enzo::RestrictPtr<Real> a0_out,
                                           enzo::RestrictPtr<Real> a1_out,
                                           enzo::RestrictPtr<Real> mid_out) noexcept {
  const int z0 = z - 1;
  const int z1 = z;
  const int z2 = z + 1;
  for (int t = 0; t < len; ++t) {
    const int px = x0 + t;
    const Real p0 = load_p(px, y, z0);
    const Real p1 = load_p(px, y, z1);
    const Real p2 = load_p(px, y, z2);
    a0_out[t] = p0 + p1;
    a1_out[t] = p1 + p2;
    mid_out[t] = p1;
  }
}

// Host-side vectorized 2x2 (y,z) row-sum builder for SecondOrderA prolongation:
// reads each parent cell in the 3x3 y-z stencil once along x (3x fewer loads &
// temporal blends than per-cell 3x3x3 stencil loads).
template <typename ParentLoaderT>
#if defined(__clang__) && (defined(__x86_64__) || defined(_M_X64))
__attribute__((min_vector_width(512)))
#endif
inline void build_second_order_a_yz_sums_row(const ParentLoaderT &load_p, int x0, int y, int z,
                                             int len, enzo::RestrictPtr<Real> s00,
                                             enzo::RestrictPtr<Real> s10,
                                             enzo::RestrictPtr<Real> s01,
                                             enzo::RestrictPtr<Real> s11,
                                             enzo::RestrictPtr<Real> mid) noexcept {
  const int y0 = y - 1;
  const int y1 = y;
  const int y2 = y + 1;
  const int z0 = z - 1;
  const int z1 = z;
  const int z2 = z + 1;
  for (int t = 0; t < len; ++t) {
    const int px = x0 + t;
    const Real p00 = load_p(px, y0, z0);
    const Real p10 = load_p(px, y1, z0);
    const Real p20 = load_p(px, y2, z0);
    const Real p01 = load_p(px, y0, z1);
    const Real p11 = load_p(px, y1, z1);
    const Real p21 = load_p(px, y2, z1);
    const Real p02 = load_p(px, y0, z2);
    const Real p12 = load_p(px, y1, z2);
    const Real p22 = load_p(px, y2, z2);
    const Real a00 = p00 + p01;
    const Real a10 = p10 + p11;
    const Real a20 = p20 + p21;
    const Real a01 = p01 + p02;
    const Real a11 = p11 + p12;
    const Real a21 = p21 + p22;
    s00[t] = a00 + a10;
    s10[t] = a10 + a20;
    s01[t] = a01 + a11;
    s11[t] = a11 + a21;
    mid[t] = p11;
  }
}

// Host-side SIMD evaluation of r=2 SecondOrderA quarter-slopes `(fbar, qx, qy, qz)`
// across a contiguous x-segment of `n` coarse cells from precomputed 2x2 y-z row sums.
#if defined(__clang__) && (defined(__x86_64__) || defined(_M_X64))
__attribute__((min_vector_width(512)))
#endif
inline int compute_second_order_a_r2_quarter_slopes_row(
    int n, enzo::RestrictPtr<const Real> s00, enzo::RestrictPtr<const Real> s10,
    enzo::RestrictPtr<const Real> s01, enzo::RestrictPtr<const Real> s11,
    enzo::RestrictPtr<const Real> mid, Real tiny_val, Real eps_denom,
    enzo::RestrictPtr<Real> fbar_out, enzo::RestrictPtr<Real> qx_out,
    enzo::RestrictPtr<Real> qy_out, enzo::RestrictPtr<Real> qz_out) noexcept {
  int any_err = 0;
  for (int t = 0; t < n; ++t) {
    const Real fbar = mid[t + 1];
    const Real w000 = Real(0.125) * (s00[t] + s00[t + 1]);
    const Real w100 = Real(0.125) * (s00[t + 1] + s00[t + 2]);
    const Real w010 = Real(0.125) * (s10[t] + s10[t + 1]);
    const Real w110 = Real(0.125) * (s10[t + 1] + s10[t + 2]);
    const Real w001 = Real(0.125) * (s01[t] + s01[t + 1]);
    const Real w101 = Real(0.125) * (s01[t + 1] + s01[t + 2]);
    const Real w011 = Real(0.125) * (s11[t] + s11[t + 1]);
    const Real w111 = Real(0.125) * (s11[t + 1] + s11[t + 2]);
    Real fx = Real(0.0), fy = Real(0.0), fz = Real(0.0);
    const int err = compute_second_order_a_slopes_from_corners_val(
        fbar, w000, w100, w010, w110, w001, w101, w011, w111, tiny_val, eps_denom, fx, fy, fz);
    any_err |= err;
    fbar_out[t] = fbar;
    qx_out[t] = Real(0.25) * fx;
    qy_out[t] = Real(0.25) * fy;
    qz_out[t] = Real(0.25) * fz;
  }
  return any_err;
}

// Host-side SIMD store of `2*n` contiguous child cells along x for one (j1, k1)
// sub-row of an r=2 SecondOrderA prolongation segment.
#if defined(__clang__) && (defined(__x86_64__) || defined(_M_X64))
__attribute__((min_vector_width(512)))
#endif
inline void write_r2_soa_row_fast_host(int n, enzo::RestrictPtr<Real> out,
                                       enzo::RestrictPtr<const Real> fbar_b,
                                       enzo::RestrictPtr<const Real> qx_b,
                                       enzo::RestrictPtr<const Real> qy_b,
                                       enzo::RestrictPtr<const Real> qz_b, Real sy,
                                       Real sz) noexcept {
  for (int u = 0; u < n; ++u) {
    const Real base = fbar_b[u] + sy * qy_b[u] + sz * qz_b[u];
    const Real qx = qx_b[u];
    out[2 * u] = base - qx;
    out[2 * u + 1] = base + qx;
  }
}

// Host-side 3D r=2 SecondOrderA full-grid prolongation directly from `load_p`
// into child field `dst_f` (`gd0 x gd1 x gd2`, coarse range `cdim0 x cdim1 x cdim2`).
template <typename ParentLoaderT>
#if defined(__clang__) && (defined(__x86_64__) || defined(_M_X64))
__attribute__((min_vector_width(512)))
#endif
inline void prolong_r2_soa_full_host_3d(const ParentLoaderT &load_p, enzo::RestrictPtr<Real> dst_f,
                                        int gd0, int gd1, int gd2, int base_i, int base_j,
                                        int base_k, int cdim0, int cdim1, int cdim2, int off0,
                                        int off1, int off2, Real tiny_val, Real eps_denom,
                                        std::int32_t &err_out) noexcept {
  const std::size_t gd0_s = static_cast<std::size_t>(gd0);
  const std::size_t gplane = gd0_s * static_cast<std::size_t>(gd1);
  constexpr int kChunk = 128;
  alignas(64) Real s00[kChunk + 2], s10[kChunk + 2], s01[kChunk + 2], s11[kChunk + 2];
  alignas(64) Real mid[kChunk + 2];
  alignas(64) Real fbar_b[kChunk], qx_b[kChunk], qy_b[kChunk], qz_b[kChunk];

  // Clamp coarse x-range [i_min, i_max) to cells that project into [0, gd0).
  int i_min = 0;
  while (i_min < cdim0 && i_min * 2 - off0 + 1 < 0) {
    ++i_min;
  }
  int i_max = cdim0;
  while (i_max > i_min && (i_max - 1) * 2 - off0 >= gd0) {
    --i_max;
  }
  if (i_min >= i_max) {
    return;
  }

  for (int k = 0; k < cdim2; ++k) {
    const int ck_lo = k * 2 - off2;
    if (ck_lo + 1 < 0 || ck_lo >= gd2) {
      continue;
    }
    for (int j = 0; j < cdim1; ++j) {
      const int cj_lo = j * 2 - off1;
      if (cj_lo + 1 < 0 || cj_lo >= gd1) {
        continue;
      }
      for (int c_lo = i_min; c_lo < i_max; c_lo += kChunk) {
        const int n = enzo::min(kChunk, i_max - c_lo);
        build_second_order_a_yz_sums_row(load_p, base_i + c_lo - 1, base_j + j, base_k + k, n + 2,
                                         s00, s10, s01, s11, mid);
        const int err = compute_second_order_a_r2_quarter_slopes_row(
            n, s00, s10, s01, s11, mid, tiny_val, eps_denom, fbar_b, qx_b, qy_b, qz_b);
        if (err != 0 && err_out == 0) {
          err_out = err;
        }
        // Compute limited quarter-cell slopes on 128-cell cache-resident x-chunks, then
        // scatter all 4 (j1, k1) child rows using SIMD interior writes plus boundary peels.
        const int t_fast_lo = (c_lo * 2 - off0 < 0) ? 1 : 0;
        const int t_fast_hi = ((c_lo + n - 1) * 2 - off0 + 1 >= gd0) ? (n - 1) : n;
        for (int k1 = 0; k1 < 2; ++k1) {
          const int ck = ck_lo + k1;
          if (ck < 0 || ck >= gd2) {
            continue;
          }
          const Real sz = (k1 == 0) ? Real(-1.0) : Real(1.0);
          const std::size_t k_off = static_cast<std::size_t>(ck) * gplane;
          for (int j1 = 0; j1 < 2; ++j1) {
            const int cj = cj_lo + j1;
            if (cj < 0 || cj >= gd1) {
              continue;
            }
            const Real sy = (j1 == 0) ? Real(-1.0) : Real(1.0);
            Real *dst_row = dst_f + k_off + static_cast<std::size_t>(cj) * gd0_s;
            if (t_fast_lo > 0) {
              const int ci1 = c_lo * 2 - off0 + 1;
              if (ci1 >= 0 && ci1 < gd0) {
                dst_row[ci1] = fbar_b[0] + sy * qy_b[0] + sz * qz_b[0] + qx_b[0];
              }
            }
            if (t_fast_hi > t_fast_lo) {
              write_r2_soa_row_fast_host(
                  t_fast_hi - t_fast_lo, dst_row + (c_lo + t_fast_lo) * 2 - off0,
                  fbar_b + t_fast_lo, qx_b + t_fast_lo, qy_b + t_fast_lo, qz_b + t_fast_lo, sy, sz);
            }
            if (t_fast_hi < n && t_fast_hi >= t_fast_lo) {
              const int t = n - 1;
              const int ci0 = (c_lo + t) * 2 - off0;
              if (ci0 >= 0 && ci0 < gd0) {
                dst_row[ci0] = fbar_b[t] + sy * qy_b[t] + sz * qz_b[t] - qx_b[t];
              }
            }
          }
        }
      }
    }
  }
}

ENZO_BEGIN_DECLARE_TARGET

// Returns true for non-negative density/energy/species/color baryon field types that require
// strict positivity protection during cubic Hermite AMR subcycle temporal interpolation.
inline constexpr bool is_positive_baryon_field_type(int ft) noexcept {
  if ((ft >= ChemicalTracerBase && ft <= ChemicalTracerMax) || enzo::chem::is_element_density(ft) ||
      enzo::chem::is_coupled_dust_density(ft)) {
    return true;
  }
  switch (ft) {
    case Density:
    case TotalEnergy:
    case InternalEnergy:
    case CRDensity:
    case ElectronDensity:
    case HIDensity:
    case HIIDensity:
    case HeIDensity:
    case HeIIDensity:
    case HeIIIDensity:
    case HMDensity:
    case H2IDensity:
    case H2IIDensity:
    case DIDensity:
    case DIIDensity:
    case HDIDensity:
    case Metallicity:
    case SNColour:
    case MetalSNIaDensity:
    case MetalSNIIDensity:
    case FDMDensity:
    case ExtraType0:
    case ExtraType1:
      return true;
    default:
      return false;
  }
}
#endif

// Evaluates coarse-grid parent cell value at subcycle fraction theta = coef2 = 1 - coef1 using
// continuous RK dense-output cubic Hermite interpolation with smoothness-aware Fritsch-Carlson
// (1980) monotonicity limiting. Preserves true O(dt_c^4) accuracy through smooth temporal extrema
// while preventing undershoots/overshoots across stiff post-step cooling/SN jumps and shocks.
// Falls back bit-identically to linear `coef1 * q_old + coef2 * q_new` when !has_slopes.
ENZO_PROLONG_ALWAYS_INLINE Real eval_temporal_parent_cell(Real q_old, Real q_new, Real s0, Real s1,
                                                          bool has_slopes, Real coef1, Real coef2,
                                                          bool is_pos_field) noexcept {
  const Real q_lin = coef1 * q_old + coef2 * q_new;
  if (!has_slopes || coef1 <= Real(0.0) || coef2 <= Real(0.0) || !enzo::is_finite_bits(s0) ||
      !enzo::is_finite_bits(s1) || !enzo::is_finite_bits(q_old) || !enzo::is_finite_bits(q_new)) {
    return q_lin;
  }
  const Real th = coef2;
  const Real th2 = th * th;
  const Real th3 = th2 * th;
  const Real h00 = Real(1.0) - Real(3.0) * th2 + Real(2.0) * th3;
  const Real h01 = Real(3.0) * th2 - Real(2.0) * th3;
  const Real h10 = th - Real(2.0) * th2 + th3;
  const Real h11 = -th2 + th3;
  const Real q_h = h00 * q_old + h01 * q_new + h10 * s0 + h11 * s1;

  // Apply smoothness-aware discontinuity/operator-split detector and positivity guard.
  const Real delta = q_new - q_old;
  const Real s_avg = Real(0.5) * (s0 + s1);
  const Real s_abs = Real(0.5) * (enzo::abs(s0) + enzo::abs(s1));
  const Real denom = enzo::max(enzo::abs(delta) + s_abs, Real(1.0e-30));
  const Real sigma = enzo::abs(delta - s_avg) / denom;

  const bool pos_viol =
      is_pos_field && (q_old > Real(0.0)) && (q_new > Real(0.0)) &&
      (!enzo::is_finite_bits(q_h) || q_h <= Real(0.0) || q_h < Real(0.5) * enzo::min(q_old, q_new));
  if (!enzo::is_finite_bits(q_h) || sigma > Real(0.5) || pos_viol) {
    if (delta == Real(0.0)) {
      return q_old;
    }
    Real m0 = (s0 * delta > Real(0.0)) ? s0 : Real(0.0);
    Real m1 = (s1 * delta > Real(0.0)) ? s1 : Real(0.0);
    const Real alpha = m0 / delta;
    const Real beta = m1 / delta;
    const Real r2 = alpha * alpha + beta * beta;
    if (r2 > Real(9.0)) {
      const Real tau = Real(3.0) / enzo::sqrt(r2);
      m0 *= tau;
      m1 *= tau;
    }
    const Real q_mon = h00 * q_old + h01 * q_new + h10 * m0 + h11 * m1;
    const Real q_lo = enzo::min(q_old, q_new);
    const Real q_hi = enzo::max(q_old, q_new);
    if (!enzo::is_finite_bits(q_mon)) {
      return q_lin;
    }
    return enzo::min(q_hi, enzo::max(q_lo, q_mon));
  }
  return q_h;
}

ENZO_END_DECLARE_TARGET

#undef ENZO_PROLONG_ALWAYS_INLINE

}  // namespace enzo::prolong

#endif  // ENZO_PROLONGATION_KERNELS_H_
