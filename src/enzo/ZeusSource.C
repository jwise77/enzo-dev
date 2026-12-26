/***********************************************************************
c
c  SOURCE TERMS FOR ZEUS HYDRO (CARTESIAN ONLY)
c
c  written by: Greg Bryan (implemented from Stone & Norman, ApJS 80, 753)
c  date:       February, 1997
c  modified1: 
c
c  PURPOSE:
c     Adds the source substeps
c
c  EXTERNALS:
c
c  INPUTS:
c     d       - density field (includes boundary zones)
c     dx,y,z  - zone width arrays for each dimension
c     e       - total specific energy field
c     ge      - gas energy (used when idual = 1)
c     gr_x,y,zacc - gravitational acceleration fields
c     gravity - flag indicating whether or not to use gravity field (1 = yes)
c     i,j,kn  - dimensions of field arrays
c     igamfield - indicates if gamma should be a field
c     ipresfree - pressure-free flag (0 = off, 1 = on, i.e. p=0)
c     rank    - dimension of problem (not currently used)
c     u       - x-velocity field
c     v       - y-velocity field
c     w       - z-velocity field
c     C1,C2   - Linear and quadratic artifificla viscosity parameters
c     minsupecoef - coefficient for minimum pressure support
c
************************************************************************/

#include <cstddef>
#include <stdio.h>
#include <math.h>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "fortran.def"
#include "EnzoScratchPool.h"

#define IDX(a, b, c) (((c) * jn + (b)) * in + (a))

// Purpose: Execute the operator-split source substeps of the Stone & Norman (1992,
//   ApJS 80, 753) Cartesian ZEUS hydrodynamics solver on a single grid, updating
//   pressure, staggered velocities, internal energy, and optional cosmic-ray energy.
//
// Physics & discretization: Evaluates ideal-gas thermal pressure (plus optional
//   cosmic-ray pressure `(CRgamma - 1) * cr`) with minimum pressure support
//   `minsupecoef * d` and floor `pmin`; accelerates staggered face velocities via
//   central pressure gradients and gravity; applies subcycled (`nstep = 5`) linear
//   (`C1`) and quadratic (`C2`, active only in compression `dv < 0`) von Neumann-
//   Richtmyer artificial viscosity along each axis; and integrates `pdV` compression
//   work on `e` and `cr` using the Crank-Nicolson factor `(1 - alpha)/(1 + alpha)`.
//
// Inputs/outputs:
//   d, e, p, cr          - density, specific thermal energy, pressure, and CR energy
//                          density fields (code units).
//   u, v, w              - staggered face-centered velocity components (code units).
//   in, jn, kn, rank     - padded grid dimensions and dimensionality (1..3).
//   igamfield, gamma     - per-cell gamma toggle (1 = array, else scalar `gamma[0]`).
//   is..ke               - active zone bounds (0-based).
//   C1, C2               - linear and quadratic artificial viscosity coefficients.
//   ipresfree, pmin      - pressure-free toggle (1 = zero pressure) and pressure floor.
//   dt, dx, dy, dz       - hydro timestep and cell widths (code units).
//   gravity, gr_*acc     - gravity toggle (1 = active) and acceleration fields.
//   bottom               - unused; retained for caller interface symmetry.
//   minsupecoef          - minimum Jeans/pressure support energy-to-density factor.
//   CRModel, CRgamma     - cosmic-ray physics flag and adiabatic index.
//   Returns SUCCESS (aborts via ENZO_FAIL on non-positive energy or density).
//
// Algorithm steps:
//   Step 1: Compute thermal (+ optional CR) pressure `p` over the full grid.
//   Step 2: Accelerate staggered velocities with pressure gradients and gravity.
//   Step 3: Apply 5-substep directional artificial viscosity along x, y, and z.
//   Step 4: Integrate semi-implicit `div(v)` compression work on `e` and `cr`.
//
// Residency/MPI: Rank-local serial execution on host memory; allocates 1D pencil
//   scratch buffers `q` and `div` inside `enzo::ScratchScope`.
int ZeusSource(Real *d, Real *e, Real *u, Real *v, Real *w, Real *p, Real *cr, int in, int jn,
               int kn, int rank, int igamfield, int is, int ie, int js, int je, int ks, int ke,
               Real C1, Real C2, int ipresfree, Real *gamma, Real dt, Real pmin, Real dx[],
               Real dy[], Real dz[], int gravity, Real *gr_xacc, Real *gr_yacc, Real *gr_zacc,
               int bottom, Real minsupecoef, int CRModel, Real CRgamma) {
  /* Local declarations */

  int i, j, k, jep1, kep1, jsm2, ksm2, n, nstep;
  Real alpha, deltav, e1, gamma1, dt1, CRalpha;
  const int max_dim = enzo::max(in, enzo::max(jn, kn));
  enzo::ScratchScope scratch;
  Real *q = scratch.alloc<Real>(static_cast<std::size_t>(max_dim));
  Real *div = scratch.alloc<Real>(static_cast<std::size_t>(in));

  /* ======================================================================= */

  /* Compute varients on start indexes */

  jep1 = enzo::min(je + 1, jn - 1);
  kep1 = enzo::min(ke + 1, kn - 1);
  jsm2 = enzo::max(js - 2, 0);
  ksm2 = enzo::max(ks - 2, 0);

  gamma1 = gamma[0];  // if gamma is a scalar

  // Step 1: Compute gas pressure (plus optional CR pressure) over all zones.

  for (k = 0; k < kn; k++) {
    for (j = 0; j < jn; j++) {
      if (ipresfree == 1) {
        /* Pressurefree - set pressure field to zero */

        for (i = 0; i < in; i++)
          p[IDX(i, j, k)] = 0;

      } else if (igamfield == 1) {
        /* Compute pressure with variable gamma */

        for (i = 0; i < in; i++) {
          e1 = e[IDX(i, j, k)];
          e1 = enzo::max(e[IDX(i, j, k)], minsupecoef * d[IDX(i, j, k)]);
          p[IDX(i, j, k)] = enzo::max((gamma[IDX(i, j, k)] - 1.0) * d[IDX(i, j, k)] * e1, pmin);
        }
      } else {
        /* Compute pressure with constant gamma */

        for (i = 0; i < in; i++) {
          e1 = e[IDX(i, j, k)];
          e1 = enzo::max(e[IDX(i, j, k)], minsupecoef * d[IDX(i, j, k)]);
          p[IDX(i, j, k)] = enzo::max((gamma1 - 1.0) * d[IDX(i, j, k)] * e1, pmin);

          if (e[IDX(i, j, k)] <= 0.0 || d[IDX(i, j, k)] <= 0.0) {
            enzo::print("{}\n", IDX(i, j, k));
            enzo::print(stderr, "zeus_source1: e,d={:g},{:g} i,j,k={},{},{}\n", e[IDX(i, j, k)],
                        d[IDX(i, j, k)], i, j, k);
            ENZO_FAIL("Negative energy or density!\n");
          }
        }
      }

      // If Cosmic Rays present, add pressure contribution
      if (CRModel && ipresfree != 1)
        for (i = 0; i < in; i++)
          p[IDX(i, j, k)] += enzo::max((CRgamma - 1.0) * cr[IDX(i, j, k)], 0.0);

    }  // end loop over j
  }  // end loop over k

  // Step 2: Advance staggered velocities with pressure gradients and gravity.

  for (k = ksm2; k < kn; k++) {
    for (j = jsm2; j < jn; j++) {
      /* Update velocities with compression term
	 (limit increase to preventy pressure driven instability) */

      for (i = is - 2; i <= ie + 3; i++) {
        deltav = dt * (p[IDX(i - 1, j, k)] - p[IDX(i, j, k)]) /
                 (dx[i] * 0.5 * (d[IDX(i - 1, j, k)] + d[IDX(i, j, k)]));
        u[IDX(i, j, k)] = u[IDX(i, j, k)] + deltav;
      }

      if (rank > 1) {
        for (i = is - 2; i <= ie + 3; i++) {
          deltav = dt * (p[IDX(i, j - 1, k)] - p[IDX(i, j, k)]) /
                   (dy[j] * 0.5 * (d[IDX(i, j - 1, k)] + d[IDX(i, j, k)]));
          v[IDX(i, j, k)] = v[IDX(i, j, k)] + deltav;
        }
      }
      if (rank > 2) {
        for (i = is - 2; i <= ie + 3; i++) {
          deltav = dt * (p[IDX(i, j, k - 1)] - p[IDX(i, j, k)]) /
                   (dz[k] * 0.5 * (d[IDX(i, j, k - 1)] + d[IDX(i, j, k)]));
          w[IDX(i, j, k)] = w[IDX(i, j, k)] + deltav;
        }
      }

      /* Update velocities with acceleration */

      if (gravity == 1) {
        for (i = is - 2; i <= ie + 3; i++)
          u[IDX(i, j, k)] = u[IDX(i, j, k)] + dt * gr_xacc[IDX(i, j, k)];

        if (rank > 1)
          for (i = is - 2; i <= ie + 3; i++)
            v[IDX(i, j, k)] = v[IDX(i, j, k)] + dt * gr_yacc[IDX(i, j, k)];

        if (rank > 2)
          for (i = is - 2; i <= ie + 3; i++)
            w[IDX(i, j, k)] = w[IDX(i, j, k)] + dt * gr_zacc[IDX(i, j, k)];
      }
    }  // end: loop over j
  }  // end: loop over k

  // Step 3: Apply subcycled (5-step) directional artificial viscosity along x, y, z.

  auto apply_art_visc_line = [&](int base, int stride, int s_start, int s_end, Real *vel,
                                 const Real *ds) {
    /* a) Quadratic viscosity */
    for (int s = s_start - 2; s <= s_end + 2; ++s) {
      const int idx = base + s * stride;
      const Real dv = vel[idx + stride] - vel[idx];
      if (dv < 0.0) {
        q[s] = C2 * d[idx] * pow(dv, 2.0);
      } else {
        q[s] = 0.0;
      }
    }

    /* b) Linear viscosity */
    if (C1 != 0.0) {
      if (igamfield == 1) {
        for (int s = s_start - 2; s <= s_end + 2; ++s) {
          const int idx = base + s * stride;
          q[s] = q[s] +
                 C1 * d[idx] * (vel[idx + stride] - vel[idx]) * sqrt(gamma[idx] * p[idx] / d[idx]);
        }
      } else {
        for (int s = s_start - 2; s <= s_end + 2; ++s) {
          const int idx = base + s * stride;
          q[s] =
              q[s] + C1 * d[idx] * (vel[idx + stride] - vel[idx]) * sqrt(gamma1 * p[idx] / d[idx]);
        }
      }
    }

    q[s_start - 3] = q[s_start - 2];
    q[s_end + 3] = q[s_end + 2];

    /* Update energy and velocity along this line */
    for (int s = s_start - 2; s <= s_end + 2; ++s) {
      const int idx = base + s * stride;
      e[idx] = e[idx] + dt1 * q[s] / d[idx] * (vel[idx] - vel[idx + stride]) / ds[s];
    }
    for (int s = s_start - 2; s <= s_end + 3; ++s) {
      const int idx = base + s * stride;
      vel[idx] = vel[idx] + dt1 * (q[s - 1] - q[s]) / (ds[s] * 0.5 * (d[idx] + d[idx - stride]));
    }
  };

  nstep = 5;
  dt1 = dt / Real(nstep);

  for (n = 0; n < nstep; n++) {
    for (k = ksm2; k < kn; k++) {
      for (j = jsm2; j < jn; j++) {
        apply_art_visc_line(IDX(0, j, k), 1, is, ie, u, dx);
      }
    }

    if (rank > 1) {
      for (k = ksm2; k < kn; k++) {
        for (i = is - 2; i < in; i++) {
          apply_art_visc_line(IDX(i, 0, k), in, js, je, v, dy);
        }
      }
    }

    if (rank > 2) {
      for (j = jsm2; j < jn; j++) {
        for (i = is - 2; i < in; i++) {
          apply_art_visc_line(IDX(i, j, 0), in * jn, ks, ke, w, dz);
        }
      }
    }
  }  // end: loop over nstep (end of artificial viscosity)

  // Step 4: Integrate semi-implicit `div(v)` compression work on `e` and `cr`.

  for (k = ksm2; k <= kep1; k++) {
    for (j = jsm2; j <= jep1; j++) {
      /*  Compute the divergence (should use old u,v,w?) */

      for (i = is - 2; i <= ie + 1; i++)
        div[i] = (u[IDX(i + 1, j, k)] - u[IDX(i, j, k)]) / dx[i];

      if (rank > 1) {
        for (i = is - 2; i <= ie + 1; i++)
          div[i] = div[i] + (v[IDX(i, j + 1, k)] - v[IDX(i, j, k)]) / dy[j];
      }

      if (rank > 2) {
        for (i = is - 2; i <= ie + 1; i++)
          div[i] = div[i] + (w[IDX(i, j, k + 1)] - w[IDX(i, j, k)]) / dz[k];
      }

      /*  Update energy */

      for (i = is - 2; i <= ie + 1; i++) {
        if (igamfield == 1)
          alpha = 0.5 * dt * (gamma[IDX(i, j, k)] - 1.0) * div[i];
        else
          alpha = 0.5 * dt * (gamma1 - 1.0) * div[i];

        e[IDX(i, j, k)] = e[IDX(i, j, k)] * (1.0 - alpha) / (1.0 + alpha);

        if (e[IDX(i, j, k)] <= 0.0 || d[IDX(i, j, k)] <= 0.0) {
          enzo::print(stderr, "zeus_div error: e,alpha,div={:g},{:g},{:g}   i,j,k={},{},{}\n",
                      e[IDX(i, j, k)], alpha, div[i], i, j, k);
          enzo::print(stderr, "{:g} {:g} dt={:g} dx={:g}\n", d[IDX(i, j, k)], p[IDX(i, j, k)], dt,
                      dx[i]);
          enzo::print(stderr, "p1={:g},{:g},{:g}\n", p[IDX(i + 1, j, k)], p[IDX(i, j + 1, k)],
                      p[IDX(i, j, k + 1)]);
          enzo::print(stderr, "p2={:g},{:g},{:g}\n", p[IDX(i - 1, j, k)], p[IDX(i, j - 1, k)],
                      p[IDX(i, j, k - 1)]);
          enzo::print(stderr, "d={:g},{:g},{:g}\n", d[IDX(i - 1, j, k)], d[IDX(i, j - 1, k)],
                      d[IDX(i, j, k - 1)]);
          enzo::print(stderr, "u={:g},{:g},{:g}\n", u[IDX(i - 1, j, k)], u[IDX(i, j, k)],
                      u[IDX(i + 1, j, k)]);
          enzo::print(stderr, "v={:g},{:g},{:g}\n", v[IDX(i, j - 1, k)], v[IDX(i, j, k)],
                      v[IDX(i, j + 1, k)]);
          enzo::print(stderr, "w={:g},{:g},{:g}\n", w[IDX(i, j, k - 1)], w[IDX(i, j, k)],
                      w[IDX(i, j, k + 1)]);
          enzo::print(stderr, "grav_x={:g},{:g},{:g}\n", gr_xacc[IDX(i - 1, j, k)],
                      gr_xacc[IDX(i, j, k)], gr_xacc[IDX(i + 1, j, k)]);
          enzo::print(stderr, "grav_y={:g},{:g},{:g}\n", gr_yacc[IDX(i, j - 1, k)],
                      gr_yacc[IDX(i, j, k)], gr_yacc[IDX(i, j + 1, k)]);
          enzo::print(stderr, "grav_z={:g},{:g},{:g}\n", gr_zacc[IDX(i, j, k - 1)],
                      gr_zacc[IDX(i, j, k)], gr_zacc[IDX(i, j, k + 1)]);
          for (n = is; n <= ie; n++)
            enzo::print(stderr, "d,e,u,v,w={:g},{:g},{:g},{:g},{:g}\n", d[IDX(n, j, k)],
                        e[IDX(n, j, k)], u[IDX(n, j, k)], v[IDX(n, j, k)], w[IDX(n, j, k)]);
          ENZO_FAIL("Negative energy or density!\n");
        }

        /* CR Energy Density updated*/
        if (CRModel) {
          CRalpha = 0.5 * dt * (CRgamma - 1.0) * div[i];
          cr[IDX(i, j, k)] = cr[IDX(i, j, k)] * (1.0 - CRalpha) / (1.0 + CRalpha);
        }  // end CR if

      }  // end: loop over i

    }  // end: loop over j
  }  // end: loop over k

  return SUCCESS;
}
