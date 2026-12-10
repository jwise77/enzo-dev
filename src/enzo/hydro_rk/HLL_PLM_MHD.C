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

int plm(Real **prim, Real **priml, Real **primr, int ActiveSize, int Neq);
int cons_plm(Real **prim, Real **priml, Real **primr, int ActiveSize, int Neq, char direc);
inline void plm_point(Real &vm1, Real &v, Real &vp1, Real &vl_plm);
int plm_species(Real **prim, int is, Real **species, Real *flux0, int ActiveSize);
int plm_color(Real **prim, int is, Real **color, Real *flux0, int ActiveSize);
int hll_mhd(Real **FluxLine, Real **priml, Real **primr, Real **prim, int ActiveSize);

int HLL_PLM_MHD(Real **prim, Real **priml, Real **primr,
		Real **species, Real **colors,  Real **FluxLine, int ActiveSize,
		char direc, int jj, int kk)
{

  // compute priml and primr
  if (ConservativeReconstruction == 1)
    cons_plm(prim, priml, primr, ActiveSize, 9, direc);
  else
    plm(prim, priml, primr, ActiveSize, 9);

  // compute FluxLine
  if (hll_mhd(FluxLine, priml, primr, prim, ActiveSize)==FAIL) {
    return FAIL;
  }

  if (NSpecies > 0) {
    plm_species(prim, 9, species, FluxLine[iD], ActiveSize);
    for (int field = NEQ_MHD; field < NEQ_MHD+NSpecies; field++) {
      for (int i = 0; i < ActiveSize+1; i++) {
	FluxLine[field][i] = FluxLine[iD][i]*species[field-NEQ_MHD][i];
      }
    }
  }

  if (NColor > 0) {
    plm_color(prim, 9, colors, FluxLine[iD], ActiveSize);
    for (int field = NEQ_MHD+NSpecies; field < NEQ_MHD+NSpecies+NColor; field++) {
      for (int i = 0; i < ActiveSize+1; i++) {
	FluxLine[field][i] = FluxLine[iD][i]*colors[field-NEQ_MHD-NSpecies][i];
      }
    }
  }
  
  return SUCCESS;
}
