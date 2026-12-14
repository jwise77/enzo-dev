/***********************************************************************
/
/  HLL-PPM SOLVER
/
/  written by: Tom Abel
/  date:       July, 2009
/  modified1:
/
/
************************************************************************/

#include <stdlib.h>
#include <stdio.h>
#include <unistd.h>
#include <math.h>

#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "EOS.h"
#include "ReconstructionRoutines.h"

Eint ppm(Real **prim, Real **priml, Real **primr, Eint ActiveSize, Eint Neq);
Eint plm(Real **prim, Real **priml, Real **primr, Eint ActiveSize, Eint Neq);
Eint plm_species(Real **prim, Eint is, Real **species, Real *flux0, Eint ActiveSize);
Eint plm_color(Real **prim, Eint is, Real **color, Real *flux0, Eint ActiveSize);
Eint hll(Real **FluxLine, Real **priml, Real **primr, Eint ActiveSize);

Eint HLL_PPM(Real **prim, Real **priml, Real **primr, Real **species, Real **colors,
             Real **FluxLine, Eint ActiveSize, char direc, Eint ij, Eint ik) {
  // compute priml and primr with ppm
  //   plm(prim, priml, primr, ActiveSize, NEQ_HYDRO);
  //   for (int i=0; i<ActiveSize+2; i++) fprintf(stderr, "plm %" ISYM" :  %" GSYM" : %" GSYM" %" GSYM"\n",
  // 					   i, prim[iden][i+NumberOfGhostZones],
  // 					   priml[iden][i], primr[iden][i]);

  Eint idual = (DualEnergyFormalism) ? 1 : 0;
  Eint neq_prim = NEQ_HYDRO - idual;
  if (ppm(prim, priml, primr, ActiveSize, neq_prim) == FAIL) {
    return FAIL;
  }

  for (Eint field = 0; field < neq_prim; field++)
    for (Eint i = 0; i < ActiveSize + 1; i++) {
      priml[field][i] = priml[field][i + 1];
      primr[field][i] = primr[field][i + 1];
    }

  //   for (int i=0; i<ActiveSize+2; i++) fprintf(stderr, "ppm %" ISYM" :  %" GSYM" : %" GSYM" %" GSYM"\n",
  // 					   i, prim[iden][i+NumberOfGhostZones],
  // 					   priml[iden][i], primr[iden][i]);

  // Compute FluxLine
  if (hll(FluxLine, priml, primr, ActiveSize) == FAIL) {
    return FAIL;
  }

  if (NSpecies > 0) {
    plm_species(prim, neq_prim, species, FluxLine[iD], ActiveSize);
    for (Eint field = NEQ_HYDRO; field < NEQ_HYDRO + NSpecies; field++) {
      for (Eint i = 0; i < ActiveSize + 1; i++) {
        FluxLine[field][i] = FluxLine[iD][i] * species[field - NEQ_HYDRO][i];
      }
    }
  }

  if (NColor > 0) {
    plm_color(prim, neq_prim, colors, FluxLine[iD], ActiveSize);
    for (Eint field = NEQ_HYDRO + NSpecies; field < NEQ_HYDRO + NSpecies + NColor; field++) {
      for (Eint i = 0; i < ActiveSize + 1; i++) {
        FluxLine[field][i] = FluxLine[iD][i] * colors[field - NEQ_HYDRO - NSpecies][i];
      }
    }
  }

  return SUCCESS;
}
