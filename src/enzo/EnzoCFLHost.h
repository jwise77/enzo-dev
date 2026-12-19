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

#include <cstddef>

#include "EnzoFormat.h"
#include "EnzoTraits.h"
#include "EnzoTypes.h"
#include "macros_and_parameters.h"

namespace enzo::hydro {

inline void calc_dt_host(Eint rank, Eint idim, Eint jdim, Eint kdim, Eint i1, Eint i2, Eint j1,
                         Eint j2, Eint k1, Eint k2, Eint ihydro, Real c2, const Coord *dx,
                         const Coord *dy, const Coord *dz, Real vgx, Real vgy, Real vgz, Real gamma,
                         Eint ipfree, Real aye, const Real *d, const Real *p, const Real *u,
                         const Real *v, const Real *w, Real &dt, Real &dtviscous) noexcept {
  const Real tiny_v = static_cast<Real>(tiny_number);
  const Coord aye_c = static_cast<Coord>(aye);
  const Real visc_coef = static_cast<Real>(4.0) * c2;
  dt = static_cast<Real>(huge_number);
  dtviscous = static_cast<Real>(huge_number);

  if (rank == 1) {
    for (Eint i = i1; i <= i2; ++i) {
      Real cs = enzo::max(enzo::sqrt(gamma * p[i] / d[i]), tiny_v);
      if (ipfree == 1) {
        cs = tiny_v;
      }
      const Real dt1 =
          static_cast<Real>((dx[i] * aye_c) / static_cast<Coord>(cs + enzo::abs(u[i] - vgx)));
      dt = enzo::min(dt, dt1);
    }
    if (ihydro == 2) {
      for (Eint i = i1; i <= i2; ++i) {
        const Real dv = enzo::max(-u[i + 1] + u[i], tiny_v);
        const Real dt_v = static_cast<Real>((dx[i] * aye_c) / static_cast<Coord>(visc_coef * dv));
        dtviscous = enzo::min(dtviscous, dt_v);
      }
    }
    return;
  }

  if (rank == 2) {
    if (v == nullptr || dy == nullptr)
      return;
    const std::size_t stride_j = static_cast<std::size_t>(idim);
    for (Eint j = j1; j <= j2; ++j) {
      const std::size_t row = static_cast<std::size_t>(j) * stride_j;
      for (Eint i = i1; i <= i2; ++i) {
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
      if (ihydro == 2) {
        for (Eint i = i1; i <= i2; ++i) {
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

  if (rank == 3) {
    if (v == nullptr || w == nullptr || dy == nullptr || dz == nullptr)
      return;
    const std::size_t stride_j = static_cast<std::size_t>(idim);
    const std::size_t plane = stride_j * static_cast<std::size_t>(jdim);
    for (Eint k = k1; k <= k2; ++k) {
      const std::size_t slice = static_cast<std::size_t>(k) * plane;
      for (Eint j = j1; j <= j2; ++j) {
        const std::size_t row = slice + static_cast<std::size_t>(j) * stride_j;
        for (Eint i = i1; i <= i2; ++i) {
          const std::size_t idx = row + static_cast<std::size_t>(i);
          if (d[idx] != d[idx] || p[idx] != p[idx]) {
            enzo::print(stdout, "calc_dt {} {} {} {} {}\n", d[idx], p[idx], i + 1, j + 1, k + 1);
          }
          Real cs = enzo::max(enzo::sqrt(gamma * p[idx] / d[idx]), tiny_v);
          if (ipfree == 1) {
            cs = tiny_v;
          }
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
        if (ihydro == 2) {
          for (Eint i = i1; i <= i2; ++i) {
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
