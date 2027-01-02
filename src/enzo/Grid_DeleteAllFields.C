/***********************************************************************
/
/  GRID CLASS (REMOVE ALL FIELDS)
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

void grid::DeleteAllFields() {
  this->DeleteParticles();
  this->DeleteActiveParticles();

  this->ReleaseParticleAccelSlab();
  this->ReleaseAccelSlab();

  this->ReleaseBaryonSlab();
  this->ReleaseOldBaryonSlab();
  this->ReleaseRk4Accumulator();
  this->ReleaseBorisRhoA();
  this->ReleaseDenseOutputSlopes();

  this->ReleaseOldAccelSlab();

  this->ReleaseMHDSlab();
  this->ReleaseOldMHDSlab();

  this->ReleasePotentialSlab();
  this->ReleaseGravMassSlab();
  this->ReleaseGravMassParticlesSlab();
}
