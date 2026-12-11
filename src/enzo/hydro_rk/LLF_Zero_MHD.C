/***********************************************************************
/
/  LLF WITH ZERO ORDER RECONSTRUCTION
/
/  written by: Peng Wang
/  date:       May, 2007
/  modified1: J. S. Oishi (for MHD)
/  date:       Apr, 2011 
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

Eint llf_mhd(Real **FluxLine, Real **priml, Real **primr, Real **prim, Eint ActiveSize);
Eint LLF_Zero_MHD(Real **prim, Real **priml, Real **primr,
	    Real **species, Real **colors,  Real **FluxLine, Eint ActiveSize,
	    char direc, Eint ij, Eint ik)
{

  // compute priml and primr                                                                                
  Eint iprim;
  Eint idual = (DualEnergyFormalism) ? 1 : 0;
  for (Eint field = 0; field < NEQ_MHD-idual; field++) {
    for (Eint i = 0; i < ActiveSize+1; i++) {
      //      printf("NEQ_MHD = %" ISYM "; NumberOfGhostZones =  %" ISYM "; ActiveSize = %" ISYM " \n", NEQ_MHD, NumberOfGhostZones, ActiveSize);  
      iprim = i + NumberOfGhostZones - 1;
      priml[field][i] = prim[field][iprim];
      primr[field][i] = prim[field][iprim+1];
    }
  }

  // compute FluxLine
  if (llf_mhd(FluxLine, priml, primr, prim, ActiveSize)==FAIL) {
    return FAIL;
  }

  Real sum;
  if (NSpecies > 0) {
    for (Eint i = 0; i < ActiveSize+1; i++) {
      iprim = i+NumberOfGhostZones-1;
      for (Eint field = 0; field < NSpecies; field++) {
        if (FluxLine[iD][i] >= 0) {
          species[field][i] = prim[field+NEQ_MHD-idual][iprim  ];
        } else {
          species[field][i] = prim[field+NEQ_MHD-idual][iprim+1];
        }
      }
      sum = 0;
      for (Eint field = 0; field < NSpecies; field++) {
        sum += species[field][i];
      }
      for (Eint field = 0; field < NSpecies; field++) {
        species[field][i] /= sum;
      }
      for (Eint field = 0; field < NSpecies; field++) {
        FluxLine[field+NEQ_MHD][i] = FluxLine[iD][i]*species[field][i];
      }
    }
  }

  if (NColor > 0) {
    for (Eint i = 0; i < ActiveSize+1; i++) {
      iprim = i+NumberOfGhostZones-1;
      for (Eint field = 0; field < NColor; field++) {
        if (FluxLine[iD][i] >= 0) {
          colors[field][i] = prim[field+NEQ_MHD+NSpecies-idual][iprim  ];
        } else {
          colors[field][i] = prim[field+NEQ_MHD+NSpecies-idual][iprim+1];
        }
      }
      for (Eint field = 0; field < NColor; field++) {
        FluxLine[field+NEQ_MHD+NSpecies][i] = FluxLine[iD][i]*colors[field][i];
      }
    }
  }
  
  return SUCCESS;
}
