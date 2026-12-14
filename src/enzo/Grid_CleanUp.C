/***********************************************************************
/
/  GRID CLASS (BEFORE REBUILDING, REMOVED UNNEEDED ARRAYS)
/
/  written by: Greg Bryan
/  date:       June, 1995
/  modified1:
/
/  PURPOSE:
/
************************************************************************/

#include <stdio.h>
#include <stdlib.h>

#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"

/* function prototypes */

void grid::CleanUp() {
  this->ReleaseParticleAccelSlab();

  this->ReleaseOldBaryonSlab();

  this->ReleaseGravMassSlab();
  this->ReleaseGravMassParticlesSlab();

#ifdef SAB
  this->ReleaseOldAccelSlab();
#endif

  if (UseMHDCT) {
    this->ReleaseOldMHDSlab();
  }
}
