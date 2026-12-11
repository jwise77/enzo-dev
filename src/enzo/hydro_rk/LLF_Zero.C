/***********************************************************************
/
/  LLF WITH ZERO ORDER RECONSTRUCTION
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

Eint llf(Real **FluxLine, Real **priml, Real **primr, Eint ActiveSize);

Eint LLF_Zero(Real **prim, Real **priml, Real **primr,
	    Real **species, Real **colors,  Real **FluxLine, Eint ActiveSize,
	    char direc, Eint ij, Eint ik)
{

  // compute priml and primr                                                                                
  Eint iprim;
  for (Eint field = 0; field < 5; field++) {
    for (Eint i = 0; i < ActiveSize+1; i++) {
      iprim = i + NumberOfGhostZones - 1;
      priml[field][i] = prim[field][iprim];
      primr[field][i] = prim[field][iprim+1];
    }
  }

  // compute FluxLine
  if (llf(FluxLine, priml, primr, ActiveSize)==FAIL) {
    return FAIL;
  }

  Real sum;
  if (NSpecies > 0) {
    for (Eint i = 0; i < ActiveSize+1; i++) {
      iprim = i+NumberOfGhostZones-1;
      for (Eint field = 0; field < NSpecies; field++) {
        if (FluxLine[iD][i] >= 0) {
          species[field][i] = prim[field+5][iprim  ];
        } else {
          species[field][i] = prim[field+5][iprim+1];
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
        FluxLine[field+NEQ_HYDRO][i] = FluxLine[iD][i]*species[field][i];
      }
    }
  }

  if (NColor > 0) {
    for (Eint i = 0; i < ActiveSize+1; i++) {
      iprim = i+NumberOfGhostZones-1;
      for (Eint field = 0; field < NColor; field++) {
        if (FluxLine[iD][i] >= 0) {
          colors[field][i] = prim[field+5+NSpecies][iprim  ];
        } else {
          colors[field][i] = prim[field+5+NSpecies][iprim+1];
        }
      }
      for (Eint field = 0; field < NColor; field++) {
        FluxLine[field+NEQ_HYDRO+NSpecies][i] = FluxLine[iD][i]*colors[field][i];
      }
    }
  }
  
  return SUCCESS;
}
