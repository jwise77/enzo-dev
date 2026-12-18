#ifdef CONFIG_PFLOAT_16
/* calc_dt.f -- translated by f2c (version 20030320).
   You must link the resulting object file with the libraries:
	-lf2c -lm   (in that order)
*/

#include <cmath>
#include <stdio.h>

#define ENZO_PYTHON_IMPORTED
#include "macros_and_parameters.h"
#undef ENZO_PYTHON_IMPORTED

/* ======================================================================= */
/* ////////////////////////  SUBROUTINE CALC_DT  \\\\\\\\\\\\\\\\\\\\\\\\c */

/* Subroutine */
extern "C" Eint calc_dt_c(Eint *rank, Eint *idim, Eint *jdim, Eint *kdim, Eint *i1, Eint *i2,
                          Eint *j1, Eint *j2, Eint *k1, Eint *k2, Eint *ihydro, Real *c2, FLOAT *dx,
                          FLOAT *dy, FLOAT *dz, Real *vgx, Real *vgy, Real *vgz, Real *gamma,
                          Eint *ipfree, Real *aye, Real *d__, Real *p, Real *u, Real *v, Real *w,
                          Real *dt, Real *dtviscous) {
  /* System generated locals */
  Eint d_dim1, d_dim2, d_offset, p_dim1, p_dim2, p_offset, u_dim1, u_dim2, u_offset, v_dim1, v_dim2,
      v_offset, w_dim1, w_dim2, w_offset, i__1, i__2, i__3;
  Real r__1, r__2, r__3, r__4, r__5;

  /* Local variables */
  Eint i__, j, k;
  Real cs, dt1;
  const Real tiny_v = Real(1.0e-20);
  const Real huge_v = Real(1.0e20);
  const Real four_v = Real(4.0);

  /*  COMPUTES TIME STEP FOR NEXT CYCLE */

  /*     written by: Greg Bryan */
  /*     date:       February, 1996 */
  /*     modified1: */

  /*  PURPOSE:  Computes the new timestep using the Courant condition. */
  /*            (For rank < 3, the unused fields and cell widths may be */
  /*             null) */

  /*  INPUTS: */
  /*    rank    - rank of fields */
  /*    i,j,dim - declared dimensions of fields */
  /*    i,j,k1  - start index of active region in fields (0 based) */
  /*    i,j,k2  - end index of active region in fields (0 based) */
  /*    ihydro  - Hydro method (2 - Zeus), used for viscosity computation */
  /*    C2      - coefficient of quadratic artificial viscosity */
  /*    dx,y,z  - cell widths along each dimension */
  /*    vgx,y,z - grid bulk velocity */
  /*    gamma   - ratio of specific heats */
  /*    ipfree  - pressure free flag (1 = on, 0 = off) */
  /*    aye     - expansion factor (or 1 if not using comoving coordinates) */
  /*    d,p     - density and pressure fields */
  /*    u,v,w   - velocity fields (x,y,z) */
  /*    dtviscous - viscous time for stability (if used) */

  /*  OUTPUTS: */
  /*    dt      - minimum allowed dt (without Courant safety factor) */

  /*  LOCALS: */

  /* ----------------------------------------------------------------------- */

  /*     Arguments */

  /*     Locals */

  /* \\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\/////////////////////////////////// */
  /* ======================================================================= */

  /*     Set initial timestep to a large number */

  /* Parameter adjustments */
  --dx;
  --dy;
  w_dim1 = *idim;
  w_dim2 = *jdim;
  w_offset = 1 + w_dim1 * (1 + w_dim2);
  w -= w_offset;
  v_dim1 = *idim;
  v_dim2 = *jdim;
  v_offset = 1 + v_dim1 * (1 + v_dim2);
  v -= v_offset;
  u_dim1 = *idim;
  u_dim2 = *jdim;
  u_offset = 1 + u_dim1 * (1 + u_dim2);
  u -= u_offset;
  p_dim1 = *idim;
  p_dim2 = *jdim;
  p_offset = 1 + p_dim1 * (1 + p_dim2);
  p -= p_offset;
  d_dim1 = *idim;
  d_dim2 = *jdim;
  d_offset = 1 + d_dim1 * (1 + d_dim2);
  d__ -= d_offset;
  --dz;

  /* Function Body */
  *dt = huge_v;

  /*     one-dimensional version */

  if (*rank == 1) {
    i__1 = *i2 + 1;
    for (i__ = *i1 + 1; i__ <= i__1; ++i__) {
      /* Computing max */
      r__1 = static_cast<Real>(
          std::sqrt(*gamma * p[i__ + (p_dim2 + 1) * p_dim1] / d__[i__ + (d_dim2 + 1) * d_dim1]));
      cs = enzo::max(r__1, tiny_v);
      if (*ipfree == 1) {
        cs = tiny_v;
      }
      /* Computing min */
      r__2 = *dt;
      r__3 = static_cast<Real>(dx[i__] * *aye /
                               (cs + enzo::abs(u[i__ + (u_dim2 + 1) * u_dim1] - *vgx)));
      *dt = enzo::min(r__2, r__3);
    }
    if (*ihydro == 2) {
      i__1 = *i2 + 1;
      for (i__ = *i1 + 1; i__ <= i__1; ++i__) {
        /* Computing min */
        /* Computing max */
        r__3 = -u[i__ + 1 + (u_dim2 + 1) * u_dim1] + u[i__ + (u_dim2 + 1) * u_dim1];
        r__1 = *dtviscous;
        r__2 = static_cast<Real>(dx[i__] * *aye / (*c2 * four_v * enzo::max(r__3, tiny_v)));
        *dtviscous = enzo::min(r__1, r__2);
      }
    }
  }

  /*     two-dimensional version */

  if (*rank == 2) {
    i__1 = *j2 + 1;
    for (j = *j1 + 1; j <= i__1; ++j) {
      i__2 = *i2 + 1;
      for (i__ = *i1 + 1; i__ <= i__2; ++i__) {
        /* Computing max */
        r__1 = static_cast<Real>(
            std::sqrt(*gamma * p[i__ + (j + p_dim2) * p_dim1] / d__[i__ + (j + d_dim2) * d_dim1]));
        cs = enzo::max(r__1, tiny_v);
        if (*ipfree == 1) {
          cs = tiny_v;
        }
        if (*ihydro == 0) {
          /* Godunov's formula (matches calc_dt.F) */
          dt1 = static_cast<Real>(
              *aye / ((cs + enzo::abs(u[i__ + (j + u_dim2) * u_dim1] - *vgx)) / dx[i__] +
                      (cs + enzo::abs(v[i__ + (j + v_dim2) * v_dim1] - *vgy)) / dy[j]));
          *dt = enzo::min(*dt, dt1);
        } else {
          /* Computing min */
          r__3 = *dt;
          r__4 = static_cast<Real>(dx[i__] * *aye /
                                   (cs + enzo::abs(u[i__ + (j + u_dim2) * u_dim1] - *vgx)));
          r__3 = enzo::min(r__3, r__4);
          r__4 = static_cast<Real>(dy[j] * *aye /
                                   (cs + enzo::abs(v[i__ + (j + v_dim2) * v_dim1] - *vgy)));
          *dt = enzo::min(r__3, r__4);
        }
      }

      if (*ihydro == 2) {
        i__2 = *i2 + 1;
        for (i__ = *i1 + 1; i__ <= i__2; ++i__) {
          /* Computing min */
          /* Computing max */
          r__3 = -u[i__ + 1 + (j + u_dim2) * u_dim1] + u[i__ + (j + u_dim2) * u_dim1];
          /* Computing max */
          r__4 = -v[i__ + (j + 1 + v_dim2) * v_dim1] + v[i__ + (j + v_dim2) * v_dim1];
          r__1 = *dtviscous;
          r__2 = static_cast<Real>(dx[i__] * *aye / (*c2 * four_v * enzo::max(r__3, tiny_v)));
          r__1 = enzo::min(r__1, r__2);
          r__2 = static_cast<Real>(dy[j] * *aye / (*c2 * four_v * enzo::max(r__4, tiny_v)));
          *dtviscous = enzo::min(r__1, r__2);
        }
      }
    }
  }

  /*     three-dimensional version */

  if (*rank == 3) {
    i__1 = *k2 + 1;
    for (k = *k1 + 1; k <= i__1; ++k) {
      i__2 = *j2 + 1;
      for (j = *j1 + 1; j <= i__2; ++j) {
        i__3 = *i2 + 1;
        for (i__ = *i1 + 1; i__ <= i__3; ++i__) {
          if (d__[i__ + (j + k * d_dim2) * d_dim1] != d__[i__ + (j + k * d_dim2) * d_dim1] ||
              p[i__ + (j + k * p_dim2) * p_dim1] != p[i__ + (j + k * p_dim2) * p_dim1]) {
            enzo::print(stdout, "calc_dt d,p,i,j,k= {:g} {:g} {} {} {} ",
                        d__[i__ + (j + k * d_dim2) * d_dim1], p[i__ + (j + k * d_dim2) * d_dim1],
                        i__, j, k);
          }
          /* Computing max */
          r__1 = static_cast<Real>(std::sqrt(*gamma * p[i__ + (j + k * p_dim2) * p_dim1] /
                                             d__[i__ + (j + k * d_dim2) * d_dim1]));
          cs = enzo::max(r__1, tiny_v);
          if (*ipfree == 1) {
            cs = tiny_v;
          }
          if (*ihydro == 0) {
            /* Godunov's formula (matches calc_dt.F) */
            dt1 = static_cast<Real>(
                *aye / ((cs + enzo::abs(u[i__ + (j + k * u_dim2) * u_dim1] - *vgx)) / dx[i__] +
                        (cs + enzo::abs(v[i__ + (j + k * v_dim2) * v_dim1] - *vgy)) / dy[j] +
                        (cs + enzo::abs(w[i__ + (j + k * w_dim2) * w_dim1] - *vgz)) / dz[k]));
          } else {
            /* Computing min */
            r__4 = static_cast<Real>(dx[i__] * *aye /
                                     (cs + enzo::abs(u[i__ + (j + k * u_dim2) * u_dim1] - *vgx)));
            r__5 = static_cast<Real>(dy[j] * *aye /
                                     (cs + enzo::abs(v[i__ + (j + k * v_dim2) * v_dim1] - *vgy)));
            r__4 = enzo::min(r__4, r__5);
            r__5 = static_cast<Real>(dz[k] * *aye /
                                     (cs + enzo::abs(w[i__ + (j + k * w_dim2) * w_dim1] - *vgz)));
            dt1 = enzo::min(r__4, r__5);
          }
          *dt = enzo::min(*dt, dt1);
        }

        if (*ihydro == 2) {
          i__3 = *i2 + 1;
          for (i__ = *i1 + 1; i__ <= i__3; ++i__) {
            /* Computing min */
            /* Computing max */
            r__3 = -u[i__ + 1 + (j + k * u_dim2) * u_dim1] + u[i__ + (j + k * u_dim2) * u_dim1];
            /* Computing max */
            r__4 = -v[i__ + (j + 1 + k * v_dim2) * v_dim1] + v[i__ + (j + k * v_dim2) * v_dim1];
            /* Computing max */
            r__5 = -w[i__ + (j + (k + 1) * w_dim2) * w_dim1] + w[i__ + (j + k * w_dim2) * w_dim1];
            r__1 = static_cast<Real>(dx[i__] * *aye / (*c2 * four_v * enzo::max(r__3, tiny_v)));
            r__2 = static_cast<Real>(dy[j] * *aye / (*c2 * four_v * enzo::max(r__4, tiny_v)));
            r__1 = enzo::min(r__1, r__2);
            r__2 = static_cast<Real>(dz[k] * *aye / (*c2 * four_v * enzo::max(r__5, tiny_v)));
            dt1 = enzo::min(r__1, r__2);
            *dtviscous = enzo::min(*dtviscous, dt1);
          }
        }
      }
    }
  }

  return 0;
} /* calc_dt__ */

#endif
