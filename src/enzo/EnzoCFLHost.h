/***********************************************************************
/
/  SINGLE-SOURCE HOST CFL TIMESTEP KERNEL (calc_dt REPLACEMENT)
/
/  PURPOSE:
/    C++ host implementation matching calc_dt.F (1D/2D/3D Godunov /
/    directional CFL and ZEUS artificial viscosity timestep) in native
/    Coord / Real precision, eliminating f2c shims and enum-pointer ABI
/    mismatches across CONFIG_PFLOAT_4/8/16.
/
************************************************************************/

#ifndef ENZO_CFL_HOST_H_
#define ENZO_CFL_HOST_H_

#include <cmath>
#include <cstddef>

#include "EnzoFormat.h"
#include "EnzoTraits.h"
#include "EnzoTypes.h"
#include "macros_and_parameters.h"

namespace enzo::hydro {

// Level-scoped cache of time-dependent cosmology/unit scalars shared across all
// local grids during a single SetLevelTimeStep evaluation. Populated on the
// master thread before the OpenMP grid loop and read-only inside worker threads.
struct LevelTimeStepCache {
  bool valid = false;
  Coord time = Coord(0.0);
  Real density_units = Real(1.0);
  Real length_units = Real(1.0);
  Real temperature_units = Real(1.0);
  Real time_units = Real(1.0);
  Real velocity_units = Real(1.0);
  Coord a = Coord(1.0);
  Coord dadt = Coord(0.0);
  bool has_dt_expansion = false;
  Real dt_expansion = static_cast<Real>(huge_number);
};

inline LevelTimeStepCache &active_level_timestep_cache() noexcept {
  static LevelTimeStepCache cache;
  return cache;
}

class ScopedLevelTimeStepCache {
 public:
  explicit ScopedLevelTimeStepCache(const LevelTimeStepCache &val) noexcept
      : prev_(active_level_timestep_cache()) {
    active_level_timestep_cache() = val;
  }
  ~ScopedLevelTimeStepCache() noexcept { active_level_timestep_cache() = prev_; }
  ScopedLevelTimeStepCache(const ScopedLevelTimeStepCache &) = delete;
  ScopedLevelTimeStepCache &operator=(const ScopedLevelTimeStepCache &) = delete;

 private:
  LevelTimeStepCache prev_;
};

// Purpose:
//   Compute the maximum hydro CFL timestep dt and ZEUS artificial-viscosity timestep
//   dtviscous over a single 1D/2D/3D grid patch in code time units, matching calc_dt.F
//   in native Coord/Real precision without Fortran-to-C pointer or precision shims.
//
// Governing Physics & Discretization:
//   Local sound speed is cs = max(sqrt(gamma * p / d), tiny_number), clamped to
//   tiny_number for pressure-free runs (ipfree == 1). Cell spacings dx, dy, dz (code
//   length) are scaled by cosmological expansion factor aye to match gas-minus-grid
//   velocities (u - vgx, v - vgy, w - vgz). Unsplit hydro (ihydro == 0) sums directional
//   wave-crossing rates harmonically; split/RK/ZEUS hydro takes the axiswise minimum.
//   ZEUS (ihydro == 2) adds a forward-difference viscous compression limit scaled by
//   4 * c2 (Stone & Norman 1992).
//
// Algorithm Steps:
//   Step 1: Initialize dt, dtviscous, scale factor aye_c, and ZEUS viscosity factor.
//   Step 2: Sweep 1D active range [i1..i2] for CFL and optional ZEUS viscous limit.
//   Step 3: Sweep 2D active box [i1..i2, j1..j2] for unsplit/split CFL and ZEUS terms.
//   Step 4: Sweep 3D active volume [i1..i2, j1..j2, k1..k2] with NaN check and ZEUS.
//
// Residency & Invariants:
//   Pure host CPU read-only reduction over grid-local arrays (d, p, u, v, w) and 1D
//   coordinate spacings (dx, dy, dz) with +1 forward-neighbor access when ihydro == 2;
//   thread-safe, no MPI/OpenMP side effects, and invariant across 32/64/128-bit Coord.
inline void calc_dt_host(int rank, int idim, int jdim, int kdim, int i1, int i2, int j1, int j2,
                         int k1, int k2, int ihydro, Real c2, const Coord *dx, const Coord *dy,
                         const Coord *dz, Real vgx, Real vgy, Real vgz, Real gamma, int ipfree,
                         Real aye, const Real *d, const Real *p, const Real *u, const Real *v,
                         const Real *w, Real &dt, Real &dtviscous) noexcept {
  // Step 1: Initialize timestep bounds and cosmological/viscosity scale factors.
  const Real tiny_v = static_cast<Real>(tiny_number);
  const Coord aye_c = static_cast<Coord>(aye);
  const Real visc_coef = static_cast<Real>(4.0) * c2;
  dt = static_cast<Real>(huge_number);
  dtviscous = static_cast<Real>(huge_number);

  // Step 2: 1D CFL wave-crossing sweep and optional ZEUS viscous compression limit.
  if (rank == 1) {
    for (int i = i1; i <= i2; ++i) {
      Real cs = enzo::max(enzo::sqrt(gamma * p[i] / d[i]), tiny_v);
      if (ipfree == 1) {
        cs = tiny_v;
      }
      const Real dt1 =
          static_cast<Real>((dx[i] * aye_c) / static_cast<Coord>(cs + enzo::abs(u[i] - vgx)));
      dt = enzo::min(dt, dt1);
    }
    if (ihydro == 2) {
      for (int i = i1; i <= i2; ++i) {
        const Real dv = enzo::max(-u[i + 1] + u[i], tiny_v);
        const Real dt_v = static_cast<Real>((dx[i] * aye_c) / static_cast<Coord>(visc_coef * dv));
        dtviscous = enzo::min(dtviscous, dt_v);
      }
    }
    return;
  }

  // Step 3: 2D CFL sweep (harmonic rate for ihydro == 0, axiswise min otherwise).
  if (rank == 2) {
    if (v == nullptr || dy == nullptr)
      return;
    const std::size_t stride_j = static_cast<std::size_t>(idim);
    for (int j = j1; j <= j2; ++j) {
      const std::size_t row = static_cast<std::size_t>(j) * stride_j;
      for (int i = i1; i <= i2; ++i) {
        const std::size_t idx = row + static_cast<std::size_t>(i);
        Real cs = enzo::max(enzo::sqrt(gamma * p[idx] / d[idx]), tiny_v);
        if (ipfree == 1) {
          cs = tiny_v;
        }
        if (ihydro == 0) {
          const Coord rate = static_cast<Coord>(cs + enzo::abs(u[idx] - vgx)) / dx[i] +
                             static_cast<Coord>(cs + enzo::abs(v[idx] - vgy)) / dy[j];
          dt = enzo::min(dt, static_cast<Real>(aye_c / rate));
        } else {
          const Real dt_x =
              static_cast<Real>((dx[i] * aye_c) / static_cast<Coord>(cs + enzo::abs(u[idx] - vgx)));
          const Real dt_y =
              static_cast<Real>((dy[j] * aye_c) / static_cast<Coord>(cs + enzo::abs(v[idx] - vgy)));
          dt = enzo::min(dt, enzo::min(dt_x, dt_y));
        }
      }
      // ZEUS 2D forward-difference velocity compression viscous timestep (4 * c2 * dv).
      if (ihydro == 2) {
        for (int i = i1; i <= i2; ++i) {
          const std::size_t idx = row + static_cast<std::size_t>(i);
          const Real dux = enzo::max(-u[idx + 1] + u[idx], tiny_v);
          const Real dvy = enzo::max(-v[idx + stride_j] + v[idx], tiny_v);
          const Real dtx = static_cast<Real>((dx[i] * aye_c) / static_cast<Coord>(visc_coef * dux));
          const Real dty = static_cast<Real>((dy[j] * aye_c) / static_cast<Coord>(visc_coef * dvy));
          dtviscous = enzo::min(dtviscous, enzo::min(dtx, dty));
        }
      }
    }
    return;
  }

  // Step 4: 3D CFL sweep with NaN diagnostics and optional ZEUS viscous limit.
  if (rank == 3) {
    if (v == nullptr || w == nullptr || dy == nullptr || dz == nullptr)
      return;
    const std::size_t stride_j = static_cast<std::size_t>(idim);
    const std::size_t plane = stride_j * static_cast<std::size_t>(jdim);
    // Vectorizable uniform-mesh fast path for unsplit PPM hydro (ihydro == 0, ipfree == 0).
    // Uses reciprocal multiplies only when cell widths are exact powers of 2 so crossing
    // rates remain bit-identical to `(cs + |v|) / dx + ...` in the general path.
    if (ihydro == 0 && ipfree == 0 && i1 <= i2 && j1 <= j2 && k1 <= k2 && dx[i1] == dx[i2] &&
        dy[j1] == dy[j2] && dz[k1] == dz[k2]) {
      const Coord dx0 = dx[i1];
      const Coord dy0 = dy[j1];
      const Coord dz0 = dz[k1];
      int ex = 0, ey = 0, ez = 0;
      const bool pow2_d = (dx0 > Coord(0.0) && std::frexp(dx0, &ex) == Coord(0.5)) &&
                          (dy0 > Coord(0.0) && std::frexp(dy0, &ey) == Coord(0.5)) &&
                          (dz0 > Coord(0.0) && std::frexp(dz0, &ez) == Coord(0.5));
      const Coord inv_dx = Coord(1.0) / dx0;
      const Coord inv_dy = Coord(1.0) / dy0;
      const Coord inv_dz = Coord(1.0) / dz0;
      Coord max_rate = Coord(0.0);
      int any_nan = 0;
      for (int k = k1; k <= k2; ++k) {
        const std::size_t slice = static_cast<std::size_t>(k) * plane;
        for (int j = j1; j <= j2; ++j) {
          const std::size_t row = slice + static_cast<std::size_t>(j) * stride_j;
          const Real *dp = d + row;
          const Real *pp = p + row;
          const Real *up = u + row;
          const Real *vp = v + row;
          const Real *wp = w + row;
          if (pow2_d) {
            for (int i = i1; i <= i2; ++i) {
              const Real di = dp[i];
              const Real pi = pp[i];
              any_nan |= static_cast<int>((di != di) || (pi != pi));
              const Real cs = enzo::max(enzo::sqrt(gamma * pi / di), tiny_v);
              const Coord rate = static_cast<Coord>(cs + enzo::abs(up[i] - vgx)) * inv_dx +
                                 static_cast<Coord>(cs + enzo::abs(vp[i] - vgy)) * inv_dy +
                                 static_cast<Coord>(cs + enzo::abs(wp[i] - vgz)) * inv_dz;
              if (rate > max_rate) {
                max_rate = rate;
              }
            }
          } else {
            for (int i = i1; i <= i2; ++i) {
              const Real di = dp[i];
              const Real pi = pp[i];
              any_nan |= static_cast<int>((di != di) || (pi != pi));
              const Real cs = enzo::max(enzo::sqrt(gamma * pi / di), tiny_v);
              const Coord rate = static_cast<Coord>(cs + enzo::abs(up[i] - vgx)) / dx0 +
                                 static_cast<Coord>(cs + enzo::abs(vp[i] - vgy)) / dy0 +
                                 static_cast<Coord>(cs + enzo::abs(wp[i] - vgz)) / dz0;
              if (rate > max_rate) {
                max_rate = rate;
              }
            }
          }
        }
      }
      // Cold diagnostic path: emit per-cell NaN report matching legacy Fortran calc_dt output.
      if (any_nan) {
        for (int k = k1; k <= k2; ++k) {
          const std::size_t slice = static_cast<std::size_t>(k) * plane;
          for (int j = j1; j <= j2; ++j) {
            const std::size_t row = slice + static_cast<std::size_t>(j) * stride_j;
            for (int i = i1; i <= i2; ++i) {
              const std::size_t idx = row + static_cast<std::size_t>(i);
              if (d[idx] != d[idx] || p[idx] != p[idx]) {
                enzo::print(stdout, "calc_dt {} {} {} {} {}\n", d[idx], p[idx], i + 1, j + 1,
                            k + 1);
              }
            }
          }
        }
      }
      if (max_rate > Coord(0.0)) {
        dt = enzo::min(dt, static_cast<Real>(aye_c / max_rate));
      }
      return;
    }
    // General path for non-uniform grids, split hydro schemes, or pressure-free runs.
    for (int k = k1; k <= k2; ++k) {
      const std::size_t slice = static_cast<std::size_t>(k) * plane;
      for (int j = j1; j <= j2; ++j) {
        const std::size_t row = slice + static_cast<std::size_t>(j) * stride_j;
        for (int i = i1; i <= i2; ++i) {
          const std::size_t idx = row + static_cast<std::size_t>(i);
          if (d[idx] != d[idx] || p[idx] != p[idx]) {
            enzo::print(stdout, "calc_dt {} {} {} {} {}\n", d[idx], p[idx], i + 1, j + 1, k + 1);
          }
          Real cs = enzo::max(enzo::sqrt(gamma * p[idx] / d[idx]), tiny_v);
          if (ipfree == 1) {
            cs = tiny_v;
          }
          // Unsplit hydro (ihydro == 0) combines all three crossing rates; others take min.
          Real dt1;
          if (ihydro == 0) {
            const Coord rate = static_cast<Coord>(cs + enzo::abs(u[idx] - vgx)) / dx[i] +
                               static_cast<Coord>(cs + enzo::abs(v[idx] - vgy)) / dy[j] +
                               static_cast<Coord>(cs + enzo::abs(w[idx] - vgz)) / dz[k];
            dt1 = static_cast<Real>(aye_c / rate);
          } else {
            const Real dt_x = static_cast<Real>((dx[i] * aye_c) /
                                                static_cast<Coord>(cs + enzo::abs(u[idx] - vgx)));
            const Real dt_y = static_cast<Real>((dy[j] * aye_c) /
                                                static_cast<Coord>(cs + enzo::abs(v[idx] - vgy)));
            const Real dt_z = static_cast<Real>((dz[k] * aye_c) /
                                                static_cast<Coord>(cs + enzo::abs(w[idx] - vgz)));
            dt1 = enzo::min(dt_x, enzo::min(dt_y, dt_z));
          }
          dt = enzo::min(dt, dt1);
        }
        // ZEUS 3D forward-difference velocity compression viscous timestep (4 * c2 * dv).
        if (ihydro == 2) {
          for (int i = i1; i <= i2; ++i) {
            const std::size_t idx = row + static_cast<std::size_t>(i);
            const Real dux = enzo::max(-u[idx + 1] + u[idx], tiny_v);
            const Real dvy = enzo::max(-v[idx + stride_j] + v[idx], tiny_v);
            const Real dwz = enzo::max(-w[idx + plane] + w[idx], tiny_v);
            const Real dtx =
                static_cast<Real>((dx[i] * aye_c) / static_cast<Coord>(visc_coef * dux));
            const Real dty =
                static_cast<Real>((dy[j] * aye_c) / static_cast<Coord>(visc_coef * dvy));
            const Real dtz =
                static_cast<Real>((dz[k] * aye_c) / static_cast<Coord>(visc_coef * dwz));
            dtviscous = enzo::min(dtviscous, enzo::min(dtx, enzo::min(dty, dtz)));
          }
        }
      }
    }
  }
}

}  // namespace enzo::hydro

#endif  // ENZO_CFL_HOST_H_
