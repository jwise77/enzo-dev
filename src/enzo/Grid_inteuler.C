//=======================================================================
//  SUBROUTINE INTEULER
//
//  COMPUTES LEFT AND RIGHT EULERIAN INTERFACE VALUES FOR RIEMANN SOLVER
//
//  written by: Jim Stone
//  date:       January, 1991
//  modified1:  June, 1993 by Greg Bryan (changed to Eulerian)
//  modified2:  July, 1994 by Greg Bryan (changed to slicewise)
//  modified3:  April, 1995 by GB (added gravity)
//  modified4:  January, 2010 by JHW (translated to C++)
//
//  PURPOSE:  Uses piecewise parabolic interpolation to compute left-
//    and right interface values to be fed into Riemann solver during
//    one-dimensional sweeps.  This version computes the Eulerian corrections
//    to the left and right states described in section three of Colella &
//    Woodward (1984), JCP.  The routine works on one two-dimensional
//    slice at a time.
//
//-----------------------------------------------------------------------

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <vector>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "fortran.def"

void intvarC(Real *qslice, int in, int is, int ie, int j, int isteep, Real *steepen, int iflatten,
             Real *flatten, Real *c1, Real *c2, Real *c3, Real *c4, Real *c5, Real *c6, Real *char1,
             Real *char2, Real *c0, Real *dq, Real *ql, Real *qr, Real *q6, Real *qla, Real *qra,
             Real *ql0, Real *qr0);

// Purpose: Compute slicewise Eulerian PPM left and right time-averaged
//   interface states along sweep direction idim for the Riemann solver over
//   dtFixed (Colella & Woodward 1984, JCP 54, 174).
//
// Physics & discretization: Reconstructs cell-edge parabolas via intvarC
//   (CW84 eq. 1.6) with optional density contact steepening (eqs. 1.14-1.17,
//   3.2) and flattening. Averages along characteristic domains of dependence
//   u +/- c_s (eq. 3.5), applies linearized Riemann-invariant corrections
//   betalp/m/0 and betarp/m/0 (eqs. 3.6-3.7) including optional gravity,
//   upwinds transverse velocities/gas energy/colors, and reverts to uncorrected
//   states under DualEnergyFormalism in hypersonic or tiny-CFL zones.
//
// Inputs/outputs:
//   idim               - sweep axis (0, 1, or 2); jdim = (idim + 1) % 3.
//   dslice..wslice     - input 2D slice primitive states in code units.
//   grslice            - gravitational acceleration along idim (code units).
//   dxi, flatten       - 1D cell widths (code units) and dimensionless flattener.
//   dls/drs..colls/rs  - output left/right interface states at i - 1/2.
//   ncolors, colslice  - passive color count and input 2D color slices.
//   Returns SUCCESS (or FAIL on internal workspace mismatch).
//
// Algorithm steps:
//   Step 1: Partition thread_local scratch (71*NN + 4*NC reals) into 1D arrays.
//   Step 2: Precompute non-uniform interpolation weights c1..c6 (CW84 eq. 1.6).
//   Step 3: Per sweep line j, compute steepening weights and characteristic CFLs.
//   Step 4: Reconstruct initial left/right states with intvarC for all fields.
//   Step 5: Compute characteristic averages and Riemann-invariant corrections.
//   Step 6: Upwind advected fields, apply dual-energy fallback and state floors.
//
// Residency/OpenMP: Host-only, MPI-free pure slice kernel. Safe under OpenMP
//   across disjoint slices via persistent thread_local workspace reuse.
int grid::inteuler(int idim, Real *dslice, Real *pslice, int gravity, Real *grslice, Real *geslice,
                   Real *uslice, Real *vslice, Real *wslice, Real *dxi, Real *flatten, Real *dls,
                   Real *drs, Real *pls, Real *prs, Real *gels, Real *gers, Real *uls, Real *urs,
                   Real *vls, Real *vrs, Real *wls, Real *wrs, int ncolors, Real *colslice,
                   Real *colls, Real *colrs) {
  const std::size_t NN = static_cast<std::size_t>(GridDimension[idim]);
  const std::size_t NC = NN * static_cast<std::size_t>(enzo::max<int>(ncolors, 1));
  const Real ft = Real(4.0) / Real(3.0);

  // Step 1: Partition contiguous zero-initialized thread-local workspace
  // (71 1D arrays + 4 color arrays), reused across slices to avoid heap contention.
  const std::size_t ws_size = 71 * NN + 4 * NC;
  thread_local std::vector<Real> workspace;
  if (workspace.size() < ws_size) {
    workspace.resize(ws_size);
  }
  std::fill_n(workspace.data(), ws_size, Real(0.0));
  Real *wp = workspace.data();
  auto alloc1d = [&]() -> Real * {
    Real *p = wp;
    wp += NN;
    return p;
  };
  auto alloc_col = [&]() -> Real * {
    Real *p = wp;
    wp += NC;
    return p;
  };

  // Interpolation coefficients, inverse cell widths, and parabolic p/u slopes.
  Real *steepen = alloc1d();
  Real *tmp1 = alloc1d();
  Real *tmp2 = alloc1d();
  Real *tmp3 = alloc1d();
  Real *tmp4 = alloc1d();
  Real *c1 = alloc1d();
  Real *c2 = alloc1d();
  Real *c3 = alloc1d();
  Real *c4 = alloc1d();
  Real *c5 = alloc1d();
  Real *c6 = alloc1d();
  Real *dxinv = alloc1d();
  Real *dp = alloc1d();
  Real *pl = alloc1d();
  Real *pr = alloc1d();
  Real *p6 = alloc1d();
  Real *du = alloc1d();
  Real *ul = alloc1d();
  Real *ur = alloc1d();
  Real *u6 = alloc1d();
  Real *dla = alloc1d();
  Real *dra = alloc1d();
  Real *pla = alloc1d();
  Real *pra = alloc1d();
  Real *ula = alloc1d();
  Real *ura = alloc1d();
  Real *vla = alloc1d();
  Real *vra = alloc1d();
  Real *wla = alloc1d();
  Real *wra = alloc1d();
  // Characteristic-averaged trial states (m/p/0 subscripts) for d, p, u, v, w.
  Real *plm = alloc1d();
  Real *prm = alloc1d();
  Real *ulm = alloc1d();
  Real *urm = alloc1d();
  Real *dl0 = alloc1d();
  Real *dr0 = alloc1d();
  Real *pl0 = alloc1d();
  Real *pr0 = alloc1d();
  Real *plp = alloc1d();
  Real *prp = alloc1d();
  Real *ulp = alloc1d();
  Real *urp = alloc1d();
  Real *ul0 = alloc1d();
  Real *ur0 = alloc1d();
  Real *vl0 = alloc1d();
  Real *vr0 = alloc1d();
  Real *wl0 = alloc1d();
  Real *wr0 = alloc1d();
  // Characteristic speeds, steepening curvature terms, and left/right beta weights.
  Real *cs = alloc1d();
  Real *d2d = alloc1d();
  Real *dxb = alloc1d();
  Real *cm = alloc1d();
  Real *c0 = alloc1d();
  Real *cp = alloc1d();
  Real *char1 = alloc1d();
  Real *char2 = alloc1d();
  Real *betalp = alloc1d();
  Real *betalm = alloc1d();
  Real *betal0 = alloc1d();
  Real *cla = alloc1d();
  // Right-side beta weights, dual-energy gas energy states, and color states.
  Real *betarp = alloc1d();
  Real *betarm = alloc1d();
  Real *betar0 = alloc1d();
  Real *cra = alloc1d();
  Real *gela = alloc1d();
  Real *gera = alloc1d();
  Real *gel0 = alloc1d();
  Real *ger0 = alloc1d();
  Real *clainv = alloc1d();
  Real *crainv = alloc1d();
  Real *dx2i = alloc1d();
  Real *colla = alloc_col();
  Real *colra = alloc_col();
  Real *coll0 = alloc_col();
  Real *colr0 = alloc_col();
  if (static_cast<std::size_t>(wp - workspace.data()) != ws_size) {
    enzo::print(stderr, "Internal workspace size mismatch in grid::inteuler.\n");
    return FAIL;
  }

  int i, j, ic, index, cindex, scindex;
  Real qa, qb, qc, qd, s1, s2;

  /* Shorthand for data bounds and dimensions */
  const int jdim = (idim + 1) % 3;
  const int in = GridDimension[idim];
  const int jn = GridDimension[jdim];
  const int is = GridStartIndex[idim];
  const int ie = GridEndIndex[idim];
  const int js = 0;
  const int je = GridDimension[jdim] - 1;

  // Step 2: Compute interpolation weights from CW84 eq. 1.6.
  for (i = is - 2; i <= ie + 2; i++) {
    qa = dxi[i] / (dxi[i - 1] + dxi[i] + dxi[i + 1]);
    c1[i] = qa * (Real(2.0) * dxi[i - 1] + dxi[i]) / (dxi[i + 1] + dxi[i]);
    c2[i] = qa * (Real(2.0) * dxi[i + 1] + dxi[i]) / (dxi[i - 1] + dxi[i]);
    dxinv[i] = Real(1.0) / dxi[i];
  }

  for (i = is - 1; i <= ie + 2; i++) {
    qa = dxi[i - 2] + dxi[i - 1] + dxi[i] + dxi[i + 1];
    qb = dxi[i - 1] / (dxi[i - 1] + dxi[i]);
    qc = (dxi[i - 2] + dxi[i - 1]) / (Real(2.0) * dxi[i - 1] + dxi[i]);
    qd = (dxi[i + 1] + dxi[i]) / (Real(2.0) * dxi[i] + dxi[i - 1]);
    qb = qb + Real(2.0) * dxi[i] * qb / qa * (qc - qd);
    c3[i] = Real(1.0) - qb;
    c4[i] = qb;
    c5[i] = dxi[i] / qa * qd;
    c6[i] = -dxi[i - 1] / qa * qc;
    dx2i[i] = Real(0.5) * dxinv[i];
  }

  // Loop over sweep lines (in this slice)
  for (j = js; j <= je; j++) {
    // Step 3: Compute steepening weights (eqs. 1.14-1.17, 3.2) and characteristic CFLs.
    if (PPMSteepeningParameter) {
      for (i = is - 2, index = in * j + is - 2; i <= ie + 2; i++, index++) {
        qa = dxi[i - 1] + dxi[i] + dxi[i + 1];
        d2d[i] = (dslice[index + 1] - dslice[index]) / (dxi[i + 1] + dxi[i]);
        d2d[i] = (d2d[i] - (dslice[index] - dslice[index - 1]) / (dxi[i] + dxi[i - 1])) / qa;
        dxb[i] = Real(0.5) * (dxi[i] + dxi[i + 1]);
      }
      for (i = is - 1, index = in * j + is - 1; i <= ie + 1; i++, index++) {
        qc = enzo::abs(dslice[index + 1] - dslice[index - 1]) -
             Real(0.01) * enzo::min(enzo::abs(dslice[index + 1]), enzo::abs(dslice[index - 1]));
        const Real dxb_im1_3 = dxb[i - 1] * dxb[i - 1] * dxb[i - 1];
        const Real dxb_i_3 = dxb[i] * dxb[i] * dxb[i];
        s1 = (d2d[i - 1] - d2d[i + 1]) * (dxb_im1_3 + dxb_i_3) /
             ((dxb[i] + dxb[i - 1]) * (dslice[index + 1] - dslice[index - 1] + tiny_number));
        if (d2d[i + 1] * d2d[i - 1] > Real(0.0))
          s1 = Real(0.0);
        if (qc <= Real(0.0))
          s1 = Real(0.0);
        s2 = enzo::max(Real(0.0), enzo::min(Real(20.0) * (s1 - Real(0.05)), Real(1.0)));
        qa = enzo::abs(dslice[index + 1] - dslice[index - 1]) /
             enzo::min(dslice[index + 1], dslice[index - 1]);
        qb = enzo::abs(pslice[index + 1] - pslice[index - 1]) /
             enzo::min(pslice[index + 1], pslice[index - 1]);
        steepen[i] = (Real(0.1) * Gamma * qa >= qb) ? s2 : Real(0.0);
      }
    }

    // Precompute left and right characteristic distances
    for (i = 0, index = in * j; i < in; i++, index++) {
      cs[i] = std::sqrt(Gamma * pslice[index] / dslice[index]);
      if (PressureFree)
        cs[i] = tiny_number;
      char1[i] = enzo::max(Real(0.0), dtFixed * (uslice[index] + cs[i])) * dx2i[i];
      char2[i] = enzo::max(Real(0.0), -dtFixed * (uslice[index] - cs[i])) * dx2i[i];
    }

    for (i = is - 2, index = in * j + is - 2; i <= ie + 2; i++, index++) {
      cm[i] = dtFixed * (uslice[index] - cs[i]) * (Real(0.5) * dxinv[i]);
      c0[i] = dtFixed * uslice[index] * (Real(0.5) * dxinv[i]);
      cp[i] = dtFixed * (uslice[index] + cs[i]) * (Real(0.5) * dxinv[i]);
    }

    // Step 4: Reconstruct initial left/right states (steepening applies to density only).
    intvarC(dslice, in, is, ie, j, PPMSteepeningParameter, steepen, PPMFlatteningParameter, flatten,
            c1, c2, c3, c4, c5, c6, char1, char2, c0, tmp1, tmp2, tmp3, tmp4, dla, dra, dl0, dr0);

    intvarC(pslice, in, is, ie, j, 0, steepen, PPMFlatteningParameter, flatten, c1, c2, c3, c4, c5,
            c6, char1, char2, c0, dp, pl, pr, p6, pla, pra, pl0, pr0);

    intvarC(uslice, in, is, ie, j, 0, steepen, PPMFlatteningParameter, flatten, c1, c2, c3, c4, c5,
            c6, char1, char2, c0, du, ul, ur, u6, ula, ura, ul0, ur0);

    intvarC(vslice, in, is, ie, j, 0, steepen, PPMFlatteningParameter, flatten, c1, c2, c3, c4, c5,
            c6, char1, char2, c0, tmp1, tmp2, tmp3, tmp4, vla, vra, vl0, vr0);

    intvarC(wslice, in, is, ie, j, 0, steepen, PPMFlatteningParameter, flatten, c1, c2, c3, c4, c5,
            c6, char1, char2, c0, tmp1, tmp2, tmp3, tmp4, wla, wra, wl0, wr0);

    if (DualEnergyFormalism) {
      intvarC(geslice, in, is, ie, j, 0, steepen, PPMFlatteningParameter, flatten, c1, c2, c3, c4,
              c5, c6, char1, char2, c0, tmp1, tmp2, tmp3, tmp4, gela, gera, gel0, ger0);
    }

    for (ic = 0, index = 0, cindex = 0; ic < ncolors; ic++, index += in * jn, cindex += in) {
      intvarC(colslice + index, in, is, ie, j, 0, steepen, PPMFlatteningParameter, flatten, c1, c2,
              c3, c4, c5, c6, char1, char2, c0, tmp1, tmp2, tmp3, tmp4, colla + cindex,
              colra + cindex, coll0 + cindex, colr0 + cindex);
    }

    // Step 5: Compute characteristic-averaged states (eq. 3.5) and corrections (eq. 3.7).
    for (i = is; i <= ie + 1; i++) {
      plm[i] = pr[i - 1] - cm[i - 1] * (dp[i - 1] - (Real(1.0) - ft * cm[i - 1]) * p6[i - 1]);
      prm[i] = pl[i] - cm[i] * (dp[i] + (Real(1.0) + ft * cm[i]) * p6[i]);
      plp[i] = pr[i - 1] - cp[i - 1] * (dp[i - 1] - (Real(1.0) - ft * cp[i - 1]) * p6[i - 1]);
      prp[i] = pl[i] - cp[i] * (dp[i] + (Real(1.0) + ft * cp[i]) * p6[i]);
    }

    for (i = is; i <= ie + 1; i++) {
      ulm[i] = ur[i - 1] - cm[i - 1] * (du[i - 1] - (Real(1.0) - ft * cm[i - 1]) * u6[i - 1]);
      urm[i] = ul[i] - cm[i] * (du[i] + (Real(1.0) + ft * cm[i]) * u6[i]);
      ulp[i] = ur[i - 1] - cp[i - 1] * (du[i - 1] - (Real(1.0) - ft * cp[i - 1]) * u6[i - 1]);
      urp[i] = ul[i] - cp[i] * (du[i] + (Real(1.0) + ft * cp[i]) * u6[i]);
    }

    // Compute correction terms (3.7)
    for (i = is; i <= ie + 1; i++) {
      cla[i] = std::sqrt(enzo::max(Gamma * pla[i] * dla[i], Real(0.0)));
      clainv[i] = Real(1.0) / cla[i];
      cra[i] = std::sqrt(enzo::max(Gamma * pra[i] * dra[i], Real(0.0)));
      crainv[i] = Real(1.0) / cra[i];
    }

    // a) left side
    for (i = is; i <= ie + 1; i++) {
      betalp[i] = (ula[i] - ulp[i]) + (pla[i] - plp[i]) * clainv[i];
      betalm[i] = (ula[i] - ulm[i]) - (pla[i] - plm[i]) * clainv[i];
      betal0[i] =
          (pla[i] - pl0[i]) * clainv[i] * clainv[i] + Real(1.0) / dla[i] - Real(1.0) / dl0[i];
    }

    if (gravity) {
      for (i = is, index = j * in + is; i <= ie + 1; i++, index++) {
        betalp[i] -= Real(0.25) * dtFixed * (grslice[index - 1] + grslice[index]);
        betalm[i] -= Real(0.25) * dtFixed * (grslice[index - 1] + grslice[index]);
      }
    }

    for (i = is; i <= ie + 1; i++) {
      betalp[i] = -betalp[i] * (Real(0.5) * clainv[i]);
      betalm[i] = +betalm[i] * (Real(0.5) * clainv[i]);
    }

    for (i = is; i <= ie + 1; i++) {
      if (cp[i - 1] <= Real(0.0))
        betalp[i] = Real(0.0);
      if (cm[i - 1] <= Real(0.0))
        betalm[i] = Real(0.0);
      if (c0[i - 1] <= Real(0.0))
        betal0[i] = Real(0.0);
    }

    // b) right side
    for (i = is; i <= ie + 1; i++) {
      betarp[i] = (ura[i] - urp[i]) + (pra[i] - prp[i]) * crainv[i];
      betarm[i] = (ura[i] - urm[i]) - (pra[i] - prm[i]) * crainv[i];
      betar0[i] =
          (pra[i] - pr0[i]) * crainv[i] * crainv[i] + Real(1.0) / dra[i] - Real(1.0) / dr0[i];
    }

    if (gravity) {
      for (i = is, index = j * in + is; i <= ie + 1; i++, index++) {
        betarp[i] -= Real(0.25) * dtFixed * (grslice[index - 1] + grslice[index]);
        betarm[i] -= Real(0.25) * dtFixed * (grslice[index - 1] + grslice[index]);
      }
    }

    for (i = is; i <= ie + 1; i++) {
      betarp[i] = -betarp[i] * (Real(0.5) * crainv[i]);
      betarm[i] = +betarm[i] * (Real(0.5) * crainv[i]);
    }

    for (i = is; i <= ie + 1; i++) {
      if (cp[i] >= Real(0.0))
        betarp[i] = Real(0.0);
      if (cm[i] >= Real(0.0))
        betarm[i] = Real(0.0);
      if (c0[i] >= Real(0.0))
        betar0[i] = Real(0.0);
    }

    // Combine to create corrected left/right states (eq. 3.6)
    for (i = is, index = j * in + is; i <= ie + 1; i++, index++) {
      pls[index] = pla[i] + (betalp[i] + betalm[i]) * cla[i] * cla[i];
      prs[index] = pra[i] + (betarp[i] + betarm[i]) * cra[i] * cra[i];

      uls[index] = ula[i] + (betalp[i] - betalm[i]) * cla[i];
      urs[index] = ura[i] + (betarp[i] - betarm[i]) * cra[i];

      dls[index] = Real(1.0) / (Real(1.0) / dla[i] - (betal0[i] + betalp[i] + betalm[i]));
      drs[index] = Real(1.0) / (Real(1.0) / dra[i] - (betar0[i] + betarp[i] + betarm[i]));
    }

    // Step 6: Upwind transverse/gas-energy/color states (density-weighted for colors).
    for (i = is, index = j * in + is; i <= ie + 1; i++, index++) {
      if (uslice[index - 1] <= Real(0.0)) {
        vls[index] = vla[i];
        wls[index] = wla[i];
        gels[index] = gela[i];
      } else {
        vls[index] = vl0[i];
        wls[index] = wl0[i];
        gels[index] = gel0[i];
      }

      if (uslice[index] >= Real(0.0)) {
        vrs[index] = vra[i];
        wrs[index] = wra[i];
        gers[index] = gera[i];
      } else {
        vrs[index] = vr0[i];
        wrs[index] = wr0[i];
        gers[index] = ger0[i];
      }
    }

    for (ic = 0; ic < ncolors; ic++) {
      cindex = (jn * ic + j) * in + is;
      index = j * in + is;
      scindex = ic * in + is;
      for (i = is; i <= ie + 1; i++, scindex++, cindex++, index++) {
        if (uslice[index - 1] <= Real(0.0))
          colls[cindex] = colla[scindex] * dls[index] / dla[i];
        else
          colls[cindex] = coll0[scindex] * dls[index] / dl0[i];

        if (uslice[index] >= Real(0.0))
          colrs[cindex] = colra[scindex] * drs[index] / dra[i];
        else
          colrs[cindex] = colr0[scindex] * drs[index] / dr0[i];
      }
    }

    // Dual energy formalism: discard corrections in strongly hypersonic regions
    if (DualEnergyFormalism) {
      for (i = is, index = j * in + is; i <= ie + 1; i++, index++) {
        if (Gamma * pla[i] / dla[i] < DualEnergyFormalismEta2 * ula[i] * ula[i] ||
            enzo::max(enzo::max(enzo::abs(cm[i - 1]), enzo::abs(c0[i - 1])), enzo::abs(cp[i - 1])) <
                Real(1e-3) ||
            dls[index] / dla[i] > Real(5.0)) {
          for (ic = 0; ic < ncolors; ic++) {
            cindex = (jn * ic + j) * in + i;
            colls[cindex] *= dla[i] / dls[index];
          }
          pls[index] = pla[i];
          uls[index] = ula[i];
          dls[index] = dla[i];
        }

        if (Gamma * pra[i] / dra[i] < DualEnergyFormalismEta2 * ura[i] * ura[i] ||
            enzo::max(enzo::max(enzo::abs(cm[i]), enzo::abs(c0[i])), enzo::abs(cp[i])) <
                Real(1e-3) ||
            drs[index] / dra[i] > Real(5.0)) {
          for (ic = 0; ic < ncolors; ic++) {
            cindex = (jn * ic + j) * in + i;
            colrs[cindex] *= dra[i] / drs[index];
          }
          prs[index] = pra[i];
          urs[index] = ura[i];
          drs[index] = dra[i];
        }
      }
    }

    // Enforce minimum values
    const Real kColorFloor = Real(1e-35);
    for (i = is, index = j * in + is; i <= ie + 1; i++, index++) {
      pls[index] = enzo::max(pls[index], tiny_number);
      prs[index] = enzo::max(prs[index], tiny_number);
      dls[index] = enzo::max(dls[index], tiny_number);
      drs[index] = enzo::max(drs[index], tiny_number);
    }
    for (ic = 0; ic < ncolors; ic++) {
      cindex = (jn * ic + j) * in + is;
      for (i = is; i <= ie + 1; i++, cindex++) {
        colls[cindex] = enzo::max(colls[cindex], kColorFloor);
        colrs[cindex] = enzo::max(colrs[cindex], kColorFloor);
      }
    }

    // Reset density to pre-corrected state for pressure-free conditions
    if (PressureFree) {
      for (i = is, index = j * in + is; i <= ie + 1; i++, index++) {
        dls[index] = dla[i];
        drs[index] = dra[i];
      }
    }
  }  // ENDFOR j

  return SUCCESS;
}
