/***********************************************************************
/
/  HLLD WITH ZERO ORDER RECONSTRUCTION
/
/  written by: J. S. Oishi
/  date:       Apr, 2011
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

Eint hlld_mhd(Real **FluxLine, Real **priml, Real **primr, Real **prim, Eint ActiveSize);
Eint HLLD_Zero_MHD(Real **prim, Real **priml, Real **primr, Real **species, Real **colors,
                   Real **FluxLine, Eint ActiveSize, char direc, Eint ij, Eint ik) {
  // compute priml and primr
  Eint iprim;
  Eint idual = (DualEnergyFormalism) ? 1 : 0;
  Eint neq_prim = NEQ_MHD - idual;
  for (Eint field = 0; field < neq_prim; field++) {
    for (Eint i = 0; i < ActiveSize + 1; i++) {
      iprim = i + NumberOfGhostZones - 1;
      priml[field][i] = prim[field][iprim];
      primr[field][i] = prim[field][iprim + 1];
    }
  }

  // compute FluxLine
  if (hlld_mhd(FluxLine, priml, primr, prim, ActiveSize) == FAIL) {
    return FAIL;
  }

  Real sum;
  if (NSpecies > 0) {
    for (Eint i = 0; i < ActiveSize + 1; i++) {
      iprim = i + NumberOfGhostZones - 1;
      for (Eint field = 0; field < NSpecies; field++) {
        if (FluxLine[iD][i] >= 0) {
          species[field][i] = prim[field + neq_prim][iprim];
        } else {
          species[field][i] = prim[field + neq_prim][iprim + 1];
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
        FluxLine[field + NEQ_MHD][i] = FluxLine[iD][i] * species[field][i];
      }
    }
  }

  if (NColor > 0) {
    for (Eint i = 0; i < ActiveSize + 1; i++) {
      iprim = i + NumberOfGhostZones - 1;
      for (Eint field = 0; field < NColor; field++) {
        if (FluxLine[iD][i] >= 0) {
          colors[field][i] = prim[field + neq_prim + NSpecies][iprim];
        } else {
          colors[field][i] = prim[field + neq_prim + NSpecies][iprim + 1];
        }
      }
      for (Eint field = 0; field < NColor; field++) {
        FluxLine[field + NEQ_MHD + NSpecies][i] = FluxLine[iD][i] * colors[field][i];
      }
    }
  }

  return SUCCESS;
}
