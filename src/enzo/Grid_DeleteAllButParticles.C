/***********************************************************************
/
/  GRID CLASS (REMOVE ALL FIELDS BUT LEAVE THE PARTICLES ALONE)
/
/  written by: Greg Bryan
/  date:       April, 1996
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

void grid::DeleteAllButParticles() {
#ifdef SAB
  Eint i;
#endif

  //  this->DeleteParticles();

  this->ReleaseParticleAccelSlab();
  this->ReleaseAccelSlab();

  this->ReleaseBaryonSlab();
  this->ReleaseOldBaryonSlab();

#ifdef SAB
  for (i = 0; i < MAX_DIMENSION; i++)
    if (OldAccelerationField[i] != NULL) {
      delete[] OldAccelerationField[i];
      OldAccelerationField[i] = NULL;
    }
#endif

  this->ReleaseMHDSlab();
  this->ReleaseOldMHDSlab();

  this->ReleasePotentialSlab();
  this->ReleaseGravMassSlab();
  this->ReleaseGravMassParticlesSlab();
}
