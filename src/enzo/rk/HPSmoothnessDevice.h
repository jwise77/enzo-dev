/***********************************************************************
/
/  SINGLE-SOURCE CPU/GPU hp-REFINEMENT SMOOTHNESS & QUANTILE SENSOR
/
/  PURPOSE:
/    Shared pure-value descriptors and target-safe per-cell sensor
/    kernels for Grid::ComputeHPSmoothnessAndOrder (host) and
/    rk/Grid_ComputeHPSmoothness_Device.C (OpenMP target offload).
/    Reduces s_cell = max_{axis < rank} s_axis once per active cell,
/    accumulates a 256-bin histogram with exact per-bin maxima (routing
/    non-finite or negative values to bin 255 with value 1.0), and
/    evaluates 5th-vs-2nd-order truncation error on unshocked cells.
/
************************************************************************/

#ifndef ENZO_RK_HP_SMOOTHNESS_DEVICE_H_
#define ENZO_RK_HP_SMOOTHNESS_DEVICE_H_

#include <cstddef>
#include <cstdint>

#include "EnzoDeviceIntrinsics.h"
#include "EnzoTarget.h"
#include "EnzoTraits.h"
#include "HPRefinementParameters.h"
#include "macros_and_parameters.h"
#include "rk/RkReconstructHP.h"
#include "typedefs.h"

namespace enzo::hp {

ENZO_BEGIN_DECLARE_TARGET

inline constexpr int kSmoothHistBins = 256;

ENZO_END_DECLARE_TARGET

struct SmoothnessSensorDesc {
  int rank = 3;
  int dims[3] = {1, 1, 1};
  int start[3] = {0, 0, 0};
  int end[3] = {0, 0, 0};
  const Real *rho = nullptr;
  const Real *te = nullptr;
  const Real *ge = nullptr;
  const Real *vel[3] = {nullptr, nullptr, nullptr};
  const Real *b[3] = {nullptr, nullptr, nullptr};
  const Real *hii = nullptr;
  int is_mhd = 0;
  int high_recon = WENO5;
  Real gm1 = Real(0.0);
  Real rho_floor = Real(1.0e-20);
  Real p_floor = Real(1.0e-20);
  Real t_floor = Real(1.0e-20);
  Real shock_threshold = Real(0.45);
};

ENZO_BEGIN_DECLARE_TARGET

// Compute left-biased 2nd-order van Leer PLM face state at i+1/2.
inline Real smooth_plm_left_vanleer(Real qm1, Real q0, Real qp1) noexcept {
  const Real dl = q0 - qm1;
  const Real dr = qp1 - q0;
  if (dl * dr <= Real(0.0)) {
    return q0;
  }
  const Real slope = Real(2.0) * dl * dr / (dl + dr);
  return q0 + Real(0.5) * slope;
}

// Compute clamped 3D slab index shifted by off along coordinate axis.
inline std::size_t smooth_idx_off(const SmoothnessSensorDesc &d, int i, int j, int k, int axis,
                                  int off) noexcept {
  int cc[3] = {i, j, k};
  int p = cc[axis] + off;
  const int hi = d.dims[axis] - 1;
  if (p < 0) {
    p = 0;
  }
  if (p > hi) {
    p = hi;
  }
  cc[axis] = p;
  const std::size_t s1 = static_cast<std::size_t>(d.dims[0]);
  const std::size_t s2 = s1 * static_cast<std::size_t>(d.dims[1]);
  return static_cast<std::size_t>(cc[0]) + static_cast<std::size_t>(cc[1]) * s1 +
         static_cast<std::size_t>(cc[2]) * s2;
}

// Evaluate floored effective total pressure P_eff = P_gas + B^2/2 at slab index c.
// Sets non_finite = true when any raw primitive, energy, or magnetic input is non-finite.
inline Real smooth_peff_at(const SmoothnessSensorDesc &d, std::size_t c,
                           bool &non_finite) noexcept {
  const Real rho_raw = d.rho[c];
  const Real vx = d.vel[0][c];
  const Real vy = (d.vel[1] != nullptr) ? d.vel[1][c] : Real(0.0);
  const Real vz = (d.vel[2] != nullptr) ? d.vel[2][c] : Real(0.0);
  if (!enzo::is_finite_bits(rho_raw) || !enzo::is_finite_bits(vx) || !enzo::is_finite_bits(vy) ||
      !enzo::is_finite_bits(vz)) {
    non_finite = true;
    return d.p_floor;
  }
  const Real rho = enzo::max(rho_raw, d.rho_floor);
  Real me = Real(0.0);
  if (d.is_mhd != 0) {
    const Real bx = d.b[0][c];
    const Real by = d.b[1][c];
    const Real bz = d.b[2][c];
    if (!enzo::is_finite_bits(bx) || !enzo::is_finite_bits(by) || !enzo::is_finite_bits(bz)) {
      non_finite = true;
      return d.p_floor;
    }
    me = Real(0.5) * (bx * bx + by * by + bz * bz);
  }
  // Compute thermal gas pressure from dual-energy internal energy, total energy, or isothermal floor.
  Real p_gas = Real(0.0);
  if (d.ge != nullptr && d.gm1 > Real(0.0)) {
    const Real ge_raw = d.ge[c];
    if (!enzo::is_finite_bits(ge_raw) || (d.te != nullptr && !enzo::is_finite_bits(d.te[c]))) {
      non_finite = true;
      return d.p_floor;
    }
    p_gas = d.gm1 * rho * enzo::max(ge_raw, Real(0.0));
  } else if (d.gm1 > Real(0.0)) {
    const Real te_raw = d.te[c];
    if (!enzo::is_finite_bits(te_raw)) {
      non_finite = true;
      return d.p_floor;
    }
    const Real ke = Real(0.5) * (vx * vx + vy * vy + vz * vz);
    p_gas = d.gm1 * enzo::max(rho * (te_raw - ke) - me, Real(0.0));
  } else {
    p_gas = rho * d.t_floor;
  }
  const Real p_tot = p_gas + me;
  if (!enzo::is_finite_bits(p_tot)) {
    non_finite = true;
    return d.p_floor;
  }
  return enzo::max(p_tot, d.p_floor);
}

// Compare high-order (WENO5-Z/PPM5) vs. 2nd-order van Leer PLM left state on a 5-pt stencil.
inline Real smooth_check_trunc(const SmoothnessSensorDesc &d, const Real *arr, int i, int j, int k,
                               int axis, Real q_ref) noexcept {
  if (arr == nullptr) {
    return Real(0.0);
  }
  const Real qm2 = arr[smooth_idx_off(d, i, j, k, axis, -2)];
  const Real qm1 = arr[smooth_idx_off(d, i, j, k, axis, -1)];
  const Real q0 = arr[smooth_idx_off(d, i, j, k, axis, 0)];
  const Real qp1 = arr[smooth_idx_off(d, i, j, k, axis, 1)];
  const Real qp2 = arr[smooth_idx_off(d, i, j, k, axis, 2)];
  Real q5_l = q0;
  Real q5_r = q0;
  enzo::rk::hp::reconstruct_scalar_hp(d.high_recon, qm2, qm1, q0, qp1, qp2, Real(0.0), q5_l, q5_r);
  const Real q2_l = smooth_plm_left_vanleer(qm1, q0, qp1);
  const Real denom = enzo::max(enzo::abs(q0), q_ref);
  if (!(denom > Real(0.0))) {
    return Real(0.0);
  }
  return enzo::abs(q5_l - q2_l) / denom;
}

// Route s_cell into [0, kSmoothHistBins - 1]; non-finite or negative values go to bin 255 as 1.0.
// Canonicalizes -0.0 to +0.0 to keep unsigned bit-order atomic maxes exact.
inline int smooth_bin_and_clamp(Real s_cell, Real &val_out) noexcept {
  if (!enzo::device::is_finite_bits(s_cell) || !(s_cell >= Real(0.0))) {
    val_out = Real(1.0);
    return kSmoothHistBins - 1;
  }
  val_out = (s_cell > Real(0.0)) ? enzo::min(s_cell, Real(1.0)) : Real(0.0);
  int b = static_cast<int>(val_out * static_cast<Real>(kSmoothHistBins));
  if (b < 0) {
    b = 0;
  }
  if (b >= kSmoothHistBins) {
    b = kSmoothHistBins - 1;
  }
  return b;
}

// Evaluate per-cell max_axis smoothness s_cell_out and truncation error e_cell_out (computed
// across all active axes when s_cell_out < shock_threshold). Immune to -fopenmp-target-fast.
inline void eval_smooth_cell(const SmoothnessSensorDesc &d, int i, int j, int k, Real &s_cell_out,
                             Real &e_cell_out) noexcept {
  const std::size_t s1 = static_cast<std::size_t>(d.dims[0]);
  const std::size_t s2 = s1 * static_cast<std::size_t>(d.dims[1]);
  const std::size_t c = static_cast<std::size_t>(i) + static_cast<std::size_t>(j) * s1 +
                        static_cast<std::size_t>(k) * s2;

  Real s_cell = Real(0.0);
  for (int axis = 0; axis < d.rank; ++axis) {
    const std::size_t cm2 = smooth_idx_off(d, i, j, k, axis, -2);
    const std::size_t cm1 = smooth_idx_off(d, i, j, k, axis, -1);
    const std::size_t cp1 = smooth_idx_off(d, i, j, k, axis, 1);
    const std::size_t cp2 = smooth_idx_off(d, i, j, k, axis, 2);

    bool axis_non_finite = false;
    const Real l_rho =
        lohner_indicator_5pt(d.rho[cm2], d.rho[cm1], d.rho[c], d.rho[cp1], d.rho[cp2], d.rho_floor);
    const Real pm2 = smooth_peff_at(d, cm2, axis_non_finite);
    const Real pm1 = smooth_peff_at(d, cm1, axis_non_finite);
    const Real p0 = smooth_peff_at(d, c, axis_non_finite);
    const Real pp1 = smooth_peff_at(d, cp1, axis_non_finite);
    const Real pp2 = smooth_peff_at(d, cp2, axis_non_finite);
    const Real l_p = lohner_indicator_5pt(pm2, pm1, p0, pp1, pp2, d.p_floor);

    // Combine Lohner density/pressure, CW84 shock, and ionization-front indicators per axis.
    const Real *va = d.vel[axis];
    Real cw_shock = Real(0.0);
    if (va != nullptr) {
      cw_shock = patch_shock_indicator(pm2, pm1, pp1, pp2, va[cm1], va[cp1]);
    }
    Real ion_jump = Real(0.0);
    if (d.hii != nullptr) {
      if (!enzo::is_finite_bits(d.hii[cm1]) || !enzo::is_finite_bits(d.hii[c]) ||
          !enzo::is_finite_bits(d.hii[cp1])) {
        axis_non_finite = true;
      } else {
        const Real x_l = d.hii[cm1] / enzo::max(d.rho[cm1], d.rho_floor);
        const Real x_r = d.hii[cp1] / enzo::max(d.rho[cp1], d.rho_floor);
        if (!enzo::is_finite_bits(x_l) || !enzo::is_finite_bits(x_r) ||
            enzo::abs(x_r - x_l) > Real(0.3)) {
          ion_jump = Real(1.0);
        }
      }
    }
    Real s_axis = axis_non_finite ? Real(1.0)
                                  : enzo::max(enzo::max(l_rho, l_p), enzo::max(cw_shock, ion_jump));
    if (!enzo::device::is_finite_bits(s_axis) || !(s_axis >= Real(0.0))) {
      s_axis = Real(1.0);
    }
    if (s_axis > s_cell) {
      s_cell = s_axis;
    }
  }
  s_cell_out = s_cell;

  // Evaluate truncation error on all non-shocked cells (independent of running patch max).
  Real e_cell = Real(0.0);
  if (enzo::device::is_finite_bits(s_cell) && s_cell < d.shock_threshold) {
    for (int axis = 0; axis < d.rank; ++axis) {
      Real e_ax = smooth_check_trunc(d, d.rho, i, j, k, axis, d.rho_floor);
      e_ax = enzo::max(e_ax, smooth_check_trunc(d, d.vel[0], i, j, k, axis, Real(1.0e-3)));
      e_ax = enzo::max(e_ax, smooth_check_trunc(d, d.vel[1], i, j, k, axis, Real(1.0e-3)));
      e_ax = enzo::max(e_ax, smooth_check_trunc(d, d.vel[2], i, j, k, axis, Real(1.0e-3)));
      e_ax = enzo::max(e_ax, smooth_check_trunc(d, d.te, i, j, k, axis, Real(1.0e-3)));
      if (d.is_mhd != 0) {
        e_ax = enzo::max(e_ax, smooth_check_trunc(d, d.b[0], i, j, k, axis, Real(1.0e-6)));
        e_ax = enzo::max(e_ax, smooth_check_trunc(d, d.b[1], i, j, k, axis, Real(1.0e-6)));
        e_ax = enzo::max(e_ax, smooth_check_trunc(d, d.b[2], i, j, k, axis, Real(1.0e-6)));
      }
      if (enzo::device::is_finite_bits(e_ax) && e_ax > e_cell) {
        e_cell = e_ax;
      }
    }
  }
  e_cell_out = e_cell;
}

ENZO_END_DECLARE_TARGET

// Extract exact bin-max smoothness quantile S_q from the 256-bin histogram over [0, 1].
// Returns s_max when smooth_quantile >= 1.0 or the allowed tail count is < 1.
inline Real extract_smooth_quantile(const std::uint64_t hist[kSmoothHistBins],
                                    const Real bin_max[kSmoothHistBins], std::int64_t n_active,
                                    Real s_max, Real smooth_quantile) noexcept {
  if (n_active <= 0 || smooth_quantile >= Real(1.0)) {
    return s_max;
  }
  const std::int64_t tail_allow = static_cast<std::int64_t>(
      (1.0 - static_cast<double>(smooth_quantile)) * static_cast<double>(n_active));
  if (tail_allow < 1) {
    return s_max;
  }
  std::int64_t tail_seen = 0;
  for (int b = kSmoothHistBins - 1; b >= 0; --b) {
    const std::uint64_t cnt = hist[b];
    if (cnt == 0u) {
      continue;
    }
    tail_seen += static_cast<std::int64_t>(cnt);
    if (tail_seen > tail_allow) {
      return bin_max[b];
    }
  }
  return Real(0.0);
}

// Execute smoothness + 256-bin histogram/bin_max + truncation-error reduction on device when
// kBaryons is already device-resident (isolated inside Grid_ComputeHPSmoothness_Device.C).
bool compute_patch_smoothness_device(const SmoothnessSensorDesc &desc, Real &s_max_out,
                                     Real &e_max_out, std::uint64_t hist_out[kSmoothHistBins],
                                     Real bin_max_out[kSmoothHistBins]);

}  // namespace enzo::hp

#endif  // ENZO_RK_HP_SMOOTHNESS_DEVICE_H_
