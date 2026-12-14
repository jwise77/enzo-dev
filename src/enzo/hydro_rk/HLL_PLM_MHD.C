/***********************************************************************
/
/  HLL-PLM MHD SOLVER
/
/  written by: Peng Wang
/  date:       June, 2007
/  modified1:  Tom Abel 10/2009 
/              added ConservativeReconstruction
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
#include "../hydro_rk/ReconstructionRoutines.h"

Eint plm(Real **prim, Real **priml, Real **primr, Eint ActiveSize, Eint Neq);
Eint cons_plm(Real **prim, Real **priml, Real **primr, Eint ActiveSize, Eint Neq, char direc);
inline void plm_point(Real &vm1, Real &v, Real &vp1, Real &vl_plm);
Eint plm_species(Real **prim, Eint is, Real **species, Real *flux0, Eint ActiveSize);
Eint plm_color(Real **prim, Eint is, Real **color, Real *flux0, Eint ActiveSize);
Eint hll_mhd(Real **FluxLine, Real **priml, Real **primr, Real **prim, Eint ActiveSize);

Eint HLL_PLM_MHD(Real **prim, Real **priml, Real **primr, Real **species, Real **colors,
                 Real **FluxLine, Eint ActiveSize, char direc, Eint jj, Eint kk) {
  Eint idual = (DualEnergyFormalism) ? 1 : 0;
  Eint neq_prim = NEQ_MHD - idual;
  // compute priml and primr
  if (ConservativeReconstruction == 1)
    cons_plm(prim, priml, primr, ActiveSize, neq_prim, direc);
  else
    plm(prim, priml, primr, ActiveSize, neq_prim);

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
