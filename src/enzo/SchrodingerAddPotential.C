/***********************************************************************
c
c  written by: Xinyu Li
c  date:       May, 2017
c
c  PURPOSE:
c     Unitary potential-kick operator for the Schrodinger-Poisson FDM solver.
c
************************************************************************/

#include <stdio.h>
#include <math.h>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "fortran.def"

#define IDX(a, b, c) (((c) * jn + (b)) * in + (a))
#define GIDX(a, b, c) (((c) * gjn + (b)) * gin + (a))

/*
 * Advances the fuzzy dark matter (FDM) wavefunction (repsi, impsi) in place by
 * applying the unitary potential kick exp(-i * p * dt / hmcoef) across the
 * in x jn x kn grid (code units; |psi|^2 = FDM density). Potential p (code
 * velocity^2, size gin x gjn x gkn) is sampled at offset (start1, start2,
 * start3); rank is unused and host residency is required.
 */
int SchrodingerAddPotential(Real *repsi, Real *impsi, int in, int jn, int kn, int rank, int gin,
                            int gjn, int gkn, Real dt, double hmcoef, Real *p, int start1,
                            int start2, int start3) {
  /* Local declarations */

  int i, j, k;

  /* ======================================================================= */

  Real auxre, auxim;

  for (k = 0; k < kn; k++) {
    for (j = 0; j < jn; j++) {
      for (i = 0; i < in; i++) {
        auxre =
            cos(p[GIDX(i + start1, j + start2, k + start3)] / hmcoef * dt) * repsi[IDX(i, j, k)] +
            sin(p[GIDX(i + start1, j + start2, k + start3)] / hmcoef * dt) * impsi[IDX(i, j, k)];

        auxim =
            cos(p[GIDX(i + start1, j + start2, k + start3)] / hmcoef * dt) * impsi[IDX(i, j, k)] -
            sin(p[GIDX(i + start1, j + start2, k + start3)] / hmcoef * dt) * repsi[IDX(i, j, k)];

        repsi[IDX(i, j, k)] = auxre;
        impsi[IDX(i, j, k)] = auxim;

      }  // end loop over i
    }  // end loop over j
  }  // end loop over k

  return SUCCESS;
}
