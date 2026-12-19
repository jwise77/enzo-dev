/***********************************************************************
/
/  GRID CLASS (SECOND STEP OF RUNGE-KUTTA INTEGRATION)
/
/  written by: Peng Wang
/  date:       May, 2007
/  modified1:  Unified via HydroMHDRK2Common.h
/
************************************************************************/

#include <math.h>
#include <stdio.h>

#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "TopGridData.h"
#include "Grid.h"
#include "HydroMHDRK2Common.h"

double ReturnWallTime();
Eint HydroTimeUpdate_CUDA(Real **Prim, Eint GridDimension[], Eint GridStartIndex[],
                          Eint GridEndIndex[], Eint GridRank, Real dtdx, Real dt);

Eint grid::RungeKutta2_2ndStep(fluxes *SubgridFluxes[], Eint NumberOfSubgrids, Eint level,
                               ExternalBoundary * /*Exterior*/) {
  if (ProcessorNumber != MyProcessorNumber || NumberOfBaryonFields == 0) {
    return SUCCESS;
  }

  this->RequireOnHost(enzo::target::kBaryons | enzo::target::kOldBaryons | enzo::target::kAccel,
                      enzo::target::AccessMode::kReadWrite);

  Real *Prim[MAX_NUMBER_OF_BARYON_FIELDS];
  Real *OldPrim[MAX_NUMBER_OF_BARYON_FIELDS];
  this->ReturnHydroRKPointers(Prim, false);
  this->ReturnOldHydroRKPointers(OldPrim, false);

  return enzo::rk::RunRK2StageCPU<false, true>(
      this, BaryonField, FieldType, NumberOfBaryonFields, GridRank, GridDimension, dtFixed,
      SubgridFluxes, NumberOfSubgrids, level, Prim, "Grid_RungeKutta2_2ndStep");
}
