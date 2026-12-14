/************************************************************************
/
/   CALCULATE PHOTO-IONIZATION CROSS-SECTION
/
/   written by: John Wise
/   date: July, 2007
/   modified1:
/
/   PURPOSE: For a given type of photon and energy, calculate the
/            appropriate cross-section.  Uses fits from Verner et al. 
/            (1996).
/
/   INPUTS:  type: photon type
/            energy: photon energy in eV
/
/   RETURNS: cross-section in cm^2
/
/
************************************************************************/
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "ExternalBoundary.h"
#include "Fluxes.h"
#include "GridList.h"
#include "Grid.h"
#include "CosmologyParameters.h"
#include "RadiativeTransferRayTables.h"

FLOAT FindCrossSection(Eint type, Real energy) {
  return enzo_rt::FindCrossSectionInline(type, energy);
}
