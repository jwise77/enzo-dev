/***********************************************************************
/
/  PLM RECONSTRUCTION
/
/  written by: Peng Wang
/  date:       May, 2007
/  modified1:
/
/
************************************************************************/

#include <stdlib.h>
#include <stdio.h>
#include <unistd.h>
#include <math.h>

#include "macros_and_parameters.h"
#include "EnzoScratchPool.h"
#include "typedefs.h"
#include "global_data.h"
#include "ReconstructionRoutines.h"
#include "fortran.def"

inline Real plm_l(Real vm1, Real v, Real vp1) {
  Real dv_l, dv_r, dv_m, dv;

  dv_l = (v - vm1) * Theta_Limiter;
  dv_r = (vp1 - v) * Theta_Limiter;
  dv_m = 0.5 * (vp1 - vm1);

  dv = minmod(dv_l, dv_r, dv_m);

  return v + 0.5 * dv;
}

inline Real plm_r(Real vm1, Real v, Real vp1) {
  Real dv_l, dv_r, dv_m, dv;

  dv_l = (v - vm1) * Theta_Limiter;
  dv_r = (vp1 - v) * Theta_Limiter;
  dv_m = 0.5 * (vp1 - vm1);

  dv = minmod(dv_l, dv_r, dv_m);

  return v - 0.5 * dv;
}

inline Real plm_point(Real vm1, Real v, Real vp1) {
  Real dv_l, dv_r, dv_m, dv;

  dv_l = (v - vm1) * Theta_Limiter;
  dv_r = (vp1 - v) * Theta_Limiter;
  dv_m = 0.5 * (vp1 - vm1);

  dv = minmod(dv_l, dv_r, dv_m);

  return v + 0.5 * dv;
}

Eint plm(Real **prim, Real **priml, Real **primr, Eint ActiveSize, Eint Neq) {
  Eint iprim;

  const Eint offset = NumberOfGhostZones - 1;

  for (Eint field = 0; field < Neq; field++) {
    iprim = offset;
    for (Eint i = 0; i < ActiveSize + 1; i++, iprim++) {
      priml[field][i] =
          plm_point(prim[field][iprim - 1], prim[field][iprim], prim[field][iprim + 1]);
      primr[field][i] =
          plm_point(prim[field][iprim + 2], prim[field][iprim + 1], prim[field][iprim]);
    }
  }
  for (Eint i = 0; i < ActiveSize + 1; i++) {
    priml[0][i] = enzo::max(priml[0][i], SmallRho);
    //priml[1][i] = max(priml[1][i], SmallEint);
    primr[0][i] = enzo::max(primr[0][i], SmallRho);
    //primr[1][i] = max(primr[1][i], SmallEint);
  }

  return SUCCESS;
}

Eint plm_species(Real **prim, Eint is, Real **species, Real *flux0, Eint ActiveSize)
/* is : starting index of species field in prim */
{
  Eint iprim;
  const Eint offset = NumberOfGhostZones - 1;
  enzo::ScratchScope scratch;
  Real *sum = scratch.alloc_zeroed<Real>(static_cast<std::size_t>(ActiveSize + 1));

  for (Eint field = 0; field < NSpecies; field++) {
    iprim = offset;
    for (Eint n = 0; n < ActiveSize + 1; n++, iprim++) {
      if (flux0[n] >= 0) {
        species[field][n] = plm_l(prim[field + is][iprim - 1], prim[field + is][iprim],
                                  prim[field + is][iprim + 1]);
      } else {
        species[field][n] = plm_r(prim[field + is][iprim], prim[field + is][iprim + 1],
                                  prim[field + is][iprim + 2]);
      }
    }
  }  // ENDFOR field

  /* renormalize species field */

  if (NoMultiSpeciesButColors != TRUE) {
    for (Eint n = 0; n < ActiveSize + 1; n++)
      sum[n] = 0.0f;
    for (Eint field = 0; field < NSpecies; field++) {
      for (Eint n = 0; n < ActiveSize + 1; n++)
        sum[n] += species[field][n];
    }

    for (Eint field = 0; field < NSpecies; field++) {
      for (Eint n = 0; n < ActiveSize + 1; n++) {
        if (sum[n] > Real(0.0)) {
          species[field][n] /= sum[n];
        }
      }
    }
  }

  return SUCCESS;
}

Eint plm_color(Real **prim, Eint is, Real **color, Real *flux0, Eint ActiveSize)
/* is : starting index of *species* field in prim */
{
  Eint iprim;
  const Eint offset = NumberOfGhostZones - 1;
  for (Eint field = is + NSpecies; field < is + NSpecies + NColor; field++) {
    iprim = offset;
    for (Eint n = 0; n < ActiveSize + 1; n++, iprim++) {
      if (flux0[n] >= 0) {
        color[field - is - NSpecies][n] =
            plm_l(prim[field][iprim - 1], prim[field][iprim], prim[field][iprim + 1]);
      } else {
        color[field - is - NSpecies][n] =
            plm_r(prim[field][iprim], prim[field][iprim + 1], prim[field][iprim + 2]);
      }
    }
  }

  return SUCCESS;
}
