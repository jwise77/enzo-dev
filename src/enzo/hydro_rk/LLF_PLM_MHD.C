/***********************************************************************
/
/  LLF-PLM MHD SOLVER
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
#include "../hydro_rk/ReconstructionRoutines.h"

int plm(Real **prim, Real **priml, Real **primr, int ActiveSize, int Neq);
int plm_species(Real **prim, int is, Real **species, Real *flux0, int ActiveSize);
int plm_color(Real **prim, int is, Real **color, Real *flux0, int ActiveSize);
#ifdef ECUDA
void cuda_plm(Real **prim, Real **priml, Real **primr, int ActiveSize, int Neq, Real Theta_Limiter);
int cuda_plm_species(Real **prim, int is, Real **species, Real *flux0, int ActiveSize, Real Theta_Limiter, int NSpecies);
int cuda_plm_color(Real **prim, int is, Real **color, Real *flux0, int ActiveSize, Real Theta_Limiter, int NColor);
#endif
int llf_mhd(Real **FluxLine, Real **priml, Real **primr, Real **prim, int ActiveSize);

int LLF_PLM_MHD(Real **prim, Real **priml, Real **primr,
		Real **species, Real **colors,  Real **FluxLine, int ActiveSize,
		char direc, int jj, int kk)
{
  // compute priml and primr
int idual = (DualEnergyFormalism) ? 1 : 0;
#ifdef ECUDA
  if (UseCUDA) {
    cuda_plm(prim, priml, primr, ActiveSize, 9, Theta_Limiter);
    } else   
#endif
  if (plm(prim, priml, primr, ActiveSize, NEQ_MHD-idual) == FAIL) {
    return FAIL;
  }

  // compute FluxLine
  if (llf_mhd(FluxLine, priml, primr, prim, ActiveSize)==FAIL) {
    return FAIL;
  }

  if (NSpecies > 0) {
    plm_species(prim, NEQ_MHD-idual, species, FluxLine[iD], ActiveSize);
    for (int field = NEQ_MHD; field < NEQ_MHD+NSpecies; field++) {
      for (int i = 0; i < ActiveSize+1; i++) {
	FluxLine[field][i] = FluxLine[iD][i]*species[field-NEQ_MHD][i];
      }
    }
  }

  if (NColor > 0) {
    plm_color(prim, NEQ_MHD-idual, colors, FluxLine[iD], ActiveSize);
    for (int field = NEQ_MHD+NSpecies; field < NEQ_MHD+NSpecies+NColor; field++) {
      for (int i = 0; i < ActiveSize+1; i++) {
	FluxLine[field][i] = FluxLine[iD][i]*colors[field-NEQ_MHD-NSpecies][i];
      }
    }
  }
  
  return SUCCESS;
}
