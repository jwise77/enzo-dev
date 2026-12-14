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
#ifdef SAB
  Eint i;
#endif

  this->ReleaseParticleAccelSlab();

  this->ReleaseOldBaryonSlab();

  this->ReleaseGravMassSlab();
  this->ReleaseGravMassParticlesSlab();

#ifdef SAB
  for (i = 0; i < MAX_DIMENSION; i++)
    if (OldAccelerationField[i] != NULL) {
      delete[] OldAccelerationField[i];
      OldAccelerationField[i] = NULL;
    }
#endif

  if (UseMHDCT) {
    this->ReleaseOldMHDSlab();
  }
}
