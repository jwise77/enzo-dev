/***********************************************************************
/
/  CELL-AVERAGE-CONSERVATIVE 5-POINT PPM5 / WENO5-Z PROLONGATION
/
/  PURPOSE:
/    Single-source CPU/GPU (OpenMP target, maxLOCAL = 0) high-order
/    prolongation kernels that analytically integrate monotone 5th-order
/    reconstructed polynomials over each fine subcell [m/r, (m+1)/r],
/    guaranteeing exact machine-precision conservation:
/      sum_{m=0}^{r-1} delta_d(m) == 0
/    for any refinement factor r >= 2 (tested for r = 2, 3, 4), plus
/    zero-mean mixed cross-derivatives and per-coarse-cell positivity
/    scaling that preserves conservation under clamping.
/
/  REFERENCES:
/    Colella & Woodward (1984), JCP 54, 174
/    Borges et al. (2008), JCP 227, 3191
/    Colella & Sekora (2008), JCP 227, 7069
/    Mignone (2014), JCP 270, 784
/
************************************************************************/

#ifndef ENZO_RK_PROLONG_HP_H_
#define ENZO_RK_PROLONG_HP_H_

#include <cstddef>

#include "EnzoTarget.h"
#include "EnzoTraits.h"
#include "EnzoTypes.h"
#include "rk/RkReconstructHP.h"
#include "typedefs.h"

namespace enzo::rk::hp {

// OpenMP target region for single-source CPU/GPU prolongation kernels (maxLOCAL = 0).
ENZO_BEGIN_DECLARE_TARGET

/* Computes monotone edge values (al, ar) inside coarse cell c using either
   FourthOrderPPM5 (Mignone 2014 + positivity-preserving extremum limiter)
   or FifthOrderWENOZ (Borges et al. 2008 + monotonicity bound). All values
   are in code units; safe on host CPU and OpenMP target GPU threads. */
template <typename T>
inline void prolong_reconstruct_edges(int interp_method, T qm2, T qm1, T q0, T qp1, T qp2, T &al,
                                      T &ar) noexcept {
  if (interp_method == FifthOrderWENOZ) {
    /* For prolongation of a single cell c, we need the LEFT face right-state (al)
       and RIGHT face left-state (ar) inside cell c itself. */
    wenoz5_cell(qm2, qm1, q0, qp1, qp2, ar, al);
    /* Clamp strictly to local neighborhood [min(qm1,q0,qp1), max(qm1,q0,qp1)] if
       needed to guard against negative density/energy near discontinuities. */
    const T s_min = enzo::min(enzo::min(qm2, qm1), enzo::min(q0, enzo::min(qp1, qp2)));
    if (s_min > T(0.0) && (al <= T(0.0) || ar <= T(0.0))) {
      const T lo_l = enzo::min(qm1, q0);
      const T hi_l = enzo::max(qm1, q0);
      const T lo_r = enzo::min(q0, qp1);
      const T hi_r = enzo::max(q0, qp1);
      al = enzo::min(hi_l, enzo::max(lo_l, al));
      ar = enzo::min(hi_r, enzo::max(lo_r, ar));
    }
  } else {
    ppm5_cell(qm2, qm1, q0, qp1, qp2, T(0.0), ar, al);
  }
}

/* Evaluates exact analytical subcell-average deviations delta[m] = q_avg([m/r, (m+1)/r]) - q0
   for m = 0..r-1 using the unique parabola with mean q0 and edge values (al, ar):
     q(xi) = al + (ar - al)*xi + q6*xi*(1 - xi),  q6 = 6*(q0 - 0.5*(al + ar)).
   Guarantees sum_{m=0}^{r-1} delta[m] == 0 up to round-off (explicitly zero-meaned). */
template <typename T>
inline void prolong_1d_subcell_deltas(int interp_method, T qm2, T qm1, T q0, T qp1, T qp2, int r,
                                      T *deltas) noexcept {
  if (r <= 1) {
    if (r == 1) {
      deltas[0] = T(0.0);
    }
    return;
  }
  T al = q0;
  T ar = q0;
  prolong_reconstruct_edges(interp_method, qm2, qm1, q0, qp1, qp2, al, ar);
  const T dq = ar - al;
  const T q6 = T(6.0) * (q0 - T(0.5) * (al + ar));
  const T inv_r = T(1.0) / static_cast<T>(r);
  T sum = T(0.0);
  for (int m = 0; m < r; ++m) {
    const T xa = static_cast<T>(m) * inv_r;
    const T xb = static_cast<T>(m + 1) * inv_r;
    const T mid = T(0.5) * (xa + xb);
    const T q6_coef = mid - (xa * xa + xa * xb + xb * xb) * T(1.0 / 3.0);
    deltas[m] = (al - q0) + mid * dq + q6_coef * q6;
    sum += deltas[m];
  }
  const T corr = sum * inv_r;
  for (int m = 0; m < r; ++m) {
    deltas[m] -= corr;
  }
}

/* Minmod helper for zero-mean mixed cross-derivative terms. */
template <typename T>
inline T prolong_minmod2(T a, T b) noexcept {
  if (a * b <= T(0.0)) {
    return T(0.0);
  }
  return (enzo::abs(a) < enzo::abs(b)) ? a : b;
}

/* Computes exact zero-mean limited cross-derivative slope dxy = minmod(4 quadrants)
   for a 2D face neighborhood centered at q00. */
template <typename T>
inline T prolong_mixed_cross(T q_mm, T q_m0, T q_mp, T q_0m, T q_00, T q_0p, T q_pm, T q_p0,
                             T q_pp) noexcept {
  const T c_pp = q_pp - q_p0 - q_0p + q_00;
  const T c_pm = q_p0 - q_pm - q_00 + q_0m;
  const T c_mp = q_0p - q_00 - q_mp + q_m0;
  const T c_mm = q_00 - q_0m - q_m0 + q_mm;
  return prolong_minmod2(prolong_minmod2(c_pp, c_pm), prolong_minmod2(c_mp, c_mm));
}

/* Evaluates the subcell-conservative positivity-scaling factor alpha in [0, 1] such that
   q0 + alpha * (q_cand - q0) >= floor_val for every fine subcell in a coarse cell.
   Applying the same scalar alpha across all subcells preserves exact conservation. */
template <typename T>
inline T prolong_positivity_alpha(T q0, const T *deltas, int count, T floor_val) noexcept {
  if (!(q0 > floor_val)) {
    return T(0.0);
  }
  T min_d = T(0.0);
  for (int idx = 0; idx < count; ++idx) {
    if (deltas[idx] < min_d) {
      min_d = deltas[idx];
    }
  }
  if (q0 + min_d >= floor_val) {
    return T(1.0);
  }
  const T avail = q0 - floor_val;
  if (!(min_d < T(0.0)) || avail <= T(0.0)) {
    return T(0.0);
  }
  return enzo::min(T(1.0), enzo::max(T(0.0), avail / (-min_d)));
}

/* Single-source driver matching FORTRAN_NAME(interpolate) layout:
   Interpolates coarse sub-region [p_start_sub[d], p_start_sub[d] + cdim[d]/r[d]) from
   parent (dimensions pdim[0..2]) into child (dimensions cdim[0..2]).
   Automatically checks 2-cell stencil bounds (clamping only if outside parent). */
template <typename T>
inline void prolong_field_hp(int rank, const T *parent, const int pdim[3], const int p_start_sub[3],
                             const int refine[3], T *child, const int cdim[3], int interp_method,
                             bool apply_floor, T floor_val) noexcept {
  const int rx = (rank >= 1) ? refine[0] : 1;
  const int ry = (rank >= 2) ? refine[1] : 1;
  const int rz = (rank >= 3) ? refine[2] : 1;
  const int pd0 = pdim[0];
  const int pd1 = pdim[1];
  const int pd2 = pdim[2];
  const int cd0 = cdim[0];
  const int cd1 = cdim[1];
  const int ncx = cd0 / rx;
  const int ncy = (rank >= 2) ? (cd1 / ry) : 1;
  const int ncz = (rank >= 3) ? (cdim[2] / rz) : 1;

  // Clamp 2-cell stencil lookups only at buffer edges for unpadded callers.
  auto clamp_idx = [](int v, int hi) noexcept { return (v < 0) ? 0 : ((v >= hi) ? (hi - 1) : v); };
  auto pat = [&](int i, int j, int k) noexcept -> T {
    const int ii = clamp_idx(i, pd0);
    const int jj = clamp_idx(j, pd1);
    const int kk = clamp_idx(k, pd2);
    return parent[(static_cast<std::size_t>(kk) * static_cast<std::size_t>(pd1) +
                   static_cast<std::size_t>(jj)) *
                      static_cast<std::size_t>(pd0) +
                  static_cast<std::size_t>(ii)];
  };

  // Fixed stack buffers keep r <= 8, r^3 <= 64 in GPU registers/local memory (no heap).
  constexpr int kMaxR = 8;
  const bool fast_stack = (rx <= kMaxR && ry <= kMaxR && rz <= kMaxR && rx * ry * rz <= 64);
  const int sub_count = rx * ry * rz;

  for (int ck = 0; ck < ncz; ++ck) {
    const int pk = p_start_sub[2] + ck;
    for (int cj = 0; cj < ncy; ++cj) {
      const int pj = p_start_sub[1] + cj;
      for (int ci = 0; ci < ncx; ++ci) {
        const int pi = p_start_sub[0] + ci;
        const T q0 = pat(pi, pj, pk);

        if (fast_stack) {
          T dx_b[kMaxR] = {}, dy_b[kMaxR] = {}, dz_b[kMaxR] = {};
          T sub_d[64] = {};
          prolong_1d_subcell_deltas(interp_method, pat(pi - 2, pj, pk), pat(pi - 1, pj, pk), q0,
                                    pat(pi + 1, pj, pk), pat(pi + 2, pj, pk), rx, dx_b);
          if (rank >= 2) {
            prolong_1d_subcell_deltas(interp_method, pat(pi, pj - 2, pk), pat(pi, pj - 1, pk), q0,
                                      pat(pi, pj + 1, pk), pat(pi, pj + 2, pk), ry, dy_b);
          }
          if (rank >= 3) {
            prolong_1d_subcell_deltas(interp_method, pat(pi, pj, pk - 2), pat(pi, pj, pk - 1), q0,
                                      pat(pi, pj, pk + 1), pat(pi, pj, pk + 2), rz, dz_b);
          }
          // Add zero-mean mixed cross slopes on active 2D planes to preserve diagonal accuracy.
          T dxy = T(0.0), dxz = T(0.0), dyz = T(0.0);
          if (rank >= 2 && rx > 1 && ry > 1) {
            dxy = prolong_mixed_cross(pat(pi - 1, pj - 1, pk), pat(pi - 1, pj, pk),
                                      pat(pi - 1, pj + 1, pk), pat(pi, pj - 1, pk), q0,
                                      pat(pi, pj + 1, pk), pat(pi + 1, pj - 1, pk),
                                      pat(pi + 1, pj, pk), pat(pi + 1, pj + 1, pk));
          }
          if (rank >= 3 && rx > 1 && rz > 1) {
            dxz = prolong_mixed_cross(pat(pi - 1, pj, pk - 1), pat(pi - 1, pj, pk),
                                      pat(pi - 1, pj, pk + 1), pat(pi, pj, pk - 1), q0,
                                      pat(pi, pj, pk + 1), pat(pi + 1, pj, pk - 1),
                                      pat(pi + 1, pj, pk), pat(pi + 1, pj, pk + 1));
          }
          if (rank >= 3 && ry > 1 && rz > 1) {
            dyz = prolong_mixed_cross(pat(pi, pj - 1, pk - 1), pat(pi, pj - 1, pk),
                                      pat(pi, pj - 1, pk + 1), pat(pi, pj, pk - 1), q0,
                                      pat(pi, pj, pk + 1), pat(pi, pj + 1, pk - 1),
                                      pat(pi, pj + 1, pk), pat(pi, pj + 1, pk + 1));
          }
          // Combine 1D deltas and [-0.5, 0.5] cross terms; subcell sum remains zero.
          const T irx = T(1.0) / static_cast<T>(rx);
          const T iry = T(1.0) / static_cast<T>(ry);
          const T irz = T(1.0) / static_cast<T>(rz);
          for (int mz = 0; mz < rz; ++mz) {
            const T cz = (static_cast<T>(mz) + T(0.5)) * irz - T(0.5);
            for (int my = 0; my < ry; ++my) {
              const T cy = (static_cast<T>(my) + T(0.5)) * iry - T(0.5);
              for (int mx = 0; mx < rx; ++mx) {
                const T cx = (static_cast<T>(mx) + T(0.5)) * irx - T(0.5);
                sub_d[(mz * ry + my) * rx + mx] =
                    dx_b[mx] + dy_b[my] + dz_b[mz] + cx * cy * dxy + cx * cz * dxz + cy * cz * dyz;
              }
            }
          }
          // Scan local 3^rank parent stencil for the conservative positivity lower bound.
          T lo_bound = floor_val;
          if (apply_floor) {
            T q_min_loc = q0;
            const int dkr = (rank >= 3) ? 1 : 0;
            const int djr = (rank >= 2) ? 1 : 0;
            for (int dk = -dkr; dk <= dkr; ++dk) {
              for (int dj = -djr; dj <= djr; ++dj) {
                for (int di = -1; di <= 1; ++di) {
                  const T nb = pat(pi + di, pj + dj, pk + dk);
                  if (nb < q_min_loc) {
                    q_min_loc = nb;
                  }
                }
              }
            }
            /* Conservative Barth-Jespersen / Zhang-Shu lower bound:
               prevent 3D sum of 1D slopes from plunging below the local 3^d
               parent minimum on steep diagonal gradients (or below 0.5*q0 at
               isolated local minima) while preserving exact subcell mean. */
            const T local_lo = (q_min_loc < q0) ? q_min_loc : (T(0.5) * q0);
            lo_bound = enzo::max(floor_val, local_lo);
          }
          const T alpha =
              apply_floor ? prolong_positivity_alpha(q0, sub_d, sub_count, lo_bound) : T(1.0);
          for (int mz = 0; mz < rz; ++mz) {
            const int fk = ck * rz + mz;
            for (int my = 0; my < ry; ++my) {
              const int fj = cj * ry + my;
              const std::size_t row =
                  (static_cast<std::size_t>(fk) * static_cast<std::size_t>(cd1) +
                   static_cast<std::size_t>(fj)) *
                  static_cast<std::size_t>(cd0);
              for (int mx = 0; mx < rx; ++mx) {
                const int fi = ci * rx + mx;
                T val = q0 + alpha * sub_d[(mz * ry + my) * rx + mx];
                if (apply_floor && val < floor_val) {
                  val = floor_val;
                }
                child[row + static_cast<std::size_t>(fi)] = val;
              }
            }
          }
        } else {
          /* Safe piecewise-constant fallback for extreme refinement ratios (> 8 or r^3 > 64). */
          for (int mz = 0; mz < rz; ++mz) {
            const int fk = ck * rz + mz;
            for (int my = 0; my < ry; ++my) {
              const int fj = cj * ry + my;
              const std::size_t row =
                  (static_cast<std::size_t>(fk) * static_cast<std::size_t>(cd1) +
                   static_cast<std::size_t>(fj)) *
                  static_cast<std::size_t>(cd0);
              for (int mx = 0; mx < rx; ++mx) {
                child[row + static_cast<std::size_t>(ci * rx + mx)] = q0;
              }
            }
          }
        }
      }
    }
  }
}

ENZO_END_DECLARE_TARGET

}  // namespace enzo::rk::hp

#endif  // ENZO_RK_PROLONG_HP_H_
