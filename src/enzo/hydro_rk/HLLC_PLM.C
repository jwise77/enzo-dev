/***********************************************************************
/
/  HLLC-PLM SOLVER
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

int plm(Real **prim, Real **priml, Real **primr, int ActiveSize, int Neq);
int plm_species(Real **prim, int is, Real **species, Real *flux0, int ActiveSize);
int plm_color(Real **prim, int is, Real **color, Real *flux0, int ActiveSize);
int hllc(Real **FluxLine, Real **priml, Real **primr, int ActiveSize);

int HLLC_PLM(Real **prim, Real **priml, Real **primr,
	     Real **species, Real **colors,  Real **FluxLine, int ActiveSize,
	     char direc, int ij, int ik)
{

  // compute priml and primr
  if (plm(prim, priml, primr, ActiveSize, 5) == FAIL) {
    return FAIL;
  }

  // compute FluxLine
  if (hllc(FluxLine, priml, primr, ActiveSize)==FAIL) {
    return FAIL;
  }

  if (NSpecies > 0) {
    plm_species(prim, 5, species, FluxLine[iD], ActiveSize);
    for (int field = NEQ_HYDRO; field < NEQ_HYDRO+NSpecies; field++) {
      for (int i = 0; i < ActiveSize+1; i++) {
	FluxLine[field][i] = FluxLine[iD][i]*species[field-NEQ_HYDRO][i];
      }
    }
  }

  if (NColor > 0) {
    plm_color(prim, 5, colors, FluxLine[iD], ActiveSize);
    for (int field = NEQ_HYDRO+NSpecies; field < NEQ_HYDRO+NSpecies+NColor; field++) {
      for (int i = 0; i < ActiveSize+1; i++) {
	FluxLine[field][i] = FluxLine[iD][i]*colors[field-NEQ_HYDRO-NSpecies][i];
      }
    }
  }
  
  return SUCCESS;
}
