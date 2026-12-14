/***********************************************************************
/
/  HLL-PLM MHD SOLVER
/
/  written by: Peng Wang
/  date:       June, 2007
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
Eint plm_species(Real **prim, Eint is, Real **species, Real *flux0, Eint ActiveSize);
Eint plm_color(Real **prim, Eint is, Real **color, Real *flux0, Eint ActiveSize);
Eint hll_mhd(Real **FluxLine, Real **priml, Real **primr, Real **prim, Eint ActiveSize);

Eint HLL_PPM_MHD(Real **prim, Real **priml, Real **primr, Real **species, Real **colors,
                 Real **FluxLine, Eint ActiveSize, char direc, Eint jj, Eint kk) {
  Eint idual = (DualEnergyFormalism) ? 1 : 0;
  Eint neq_prim = NEQ_MHD - idual;
  // compute priml and primr
  if (ppm(prim, priml, primr, ActiveSize, neq_prim) == FAIL) {
    return FAIL;
  }

  for (Eint field = 0; field < neq_prim; field++)
    for (Eint i = 0; i < ActiveSize + 1; i++) {
      priml[field][i] = priml[field][i + 1];
      primr[field][i] = primr[field][i + 1];
    }

  // compute FluxLine
  if (hll_mhd(FluxLine, priml, primr, prim, ActiveSize) == FAIL) {
    return FAIL;
  }

  if (NSpecies > 0) {
    plm_species(prim, neq_prim, species, FluxLine[iD], ActiveSize);
    for (Eint field = NEQ_MHD; field < NEQ_MHD + NSpecies; field++) {
      for (Eint i = 0; i < ActiveSize + 1; i++) {
        FluxLine[field][i] = FluxLine[iD][i] * species[field - NEQ_MHD][i];
      }
    }
  }

  if (NColor > 0) {
    plm_color(prim, neq_prim, colors, FluxLine[iD], ActiveSize);
    for (Eint field = NEQ_MHD + NSpecies; field < NEQ_MHD + NSpecies + NColor; field++) {
      for (Eint i = 0; i < ActiveSize + 1; i++) {
        FluxLine[field][i] = FluxLine[iD][i] * colors[field - NEQ_MHD - NSpecies][i];
      }
    }
  }

  return SUCCESS;
}
