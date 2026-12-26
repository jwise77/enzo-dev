/***********************************************************************
/
/  GRID CLASS (INITIALIZE CONTAINERS FOR COUNTING DOMAIN BOUNDARY MASS FLUX)
/
/  written by: Andrew Emerick
/  date:       2018-ish
/
/  PURPOSE:
/           Sets up the container that keeps track of how much mass
/           in each of the mass-density fields move across the external
/           boundary
/
/  RETURNS: FAIL or SUCCESS
/
************************************************************************/

#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"

// Populates `BoundaryMassFluxFieldNumbers` once on the owning MPI rank when
// `StoreDomainBoundaryMassFlux` is enabled, recording `DensNum` followed by all passive
// mass-scalar baryon field indices (excluding `ElectronDensity`).
int grid::PrepareBoundaryMassFluxFieldNumbers() {
  if (ProcessorNumber != MyProcessorNumber)
    return SUCCESS;

  if (!StoreDomainBoundaryMassFlux)
    return SUCCESS;

  if (BoundaryMassFluxFieldNumbers[0] >= 0)
    return SUCCESS;

  int DensNum, GENum, TENum, Vel1Num, Vel2Num, Vel3Num, B1Num, B2Num, B3Num;
  this->DebugCheck("PrepareBoundaryMassFluxFieldNumbers");
  if (this->IdentifyPhysicalQuantities(DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum, B1Num,
                                       B2Num, B3Num) == FAIL) {
    ENZO_FAIL("Error in IdentifyPhysicalQuantities.");
  }

  int count = 0;
  BoundaryMassFluxFieldNumbers[count++] = DensNum;

  for (int f = 0; f < NumberOfBaryonFields; ++f) {
    const field_type ft = FieldType[f];
    if (ft == ElectronDensity) {
      continue;
    }
    if (enzo::chem::is_passive_mass_scalar(ft) && count < MAX_NUMBER_OF_BARYON_FIELDS) {
      BoundaryMassFluxFieldNumbers[count++] = f;
    }
  }

  return SUCCESS;
}
