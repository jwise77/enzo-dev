/***********************************************************************
/
/  GRID CLASS (FIRST STEP OF RUNGE-KUTTA INTEGRATION)
/
/  written by: Peng Wang
/  date:       May, 2007
/  modified1:  Unified via EnzoHydroStageCommon.h & HydroMHDRK2Common.h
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
#include "EnzoHydroStageCommon.h"
#include "HydroMHDRK2Common.h"

double ReturnWallTime();
int HydroTimeUpdate_CUDA(Real **Prim, int GridDimension[], int GridStartIndex[], int GridEndIndex[],
                         int GridRank, Real dtdx, Real dt);

int grid::RungeKutta2_1stStep(fluxes *SubgridFluxes[], int NumberOfSubgrids, int level,
                              ExternalBoundary * /*Exterior*/) {
  if (ProcessorNumber != MyProcessorNumber || NumberOfBaryonFields == 0) {
    return SUCCESS;
  }

  if (NumberOfBaryonFields == 0) {
    return SUCCESS;
  }

  this->RequireOnHost(enzo::target::kBaryons | enzo::target::kOldBaryons | enzo::target::kAccel,
                      enzo::target::AccessMode::kReadWrite);

  this->SubgridFluxStorage = SubgridFluxes;
  this->NumberOfSubgrids = NumberOfSubgrids;
  enzo::hydro::AllocateAndZeroSubgridFluxes(SubgridFluxes, NumberOfSubgrids, GridRank,
                                            NumberOfBaryonFields);

  Real *Prim[MAX_NUMBER_OF_BARYON_FIELDS];
  this->ReturnHydroRKPointers(Prim, false);

  return enzo::rk::RunRK2StageCPU<false, false>(
      this, BaryonField, FieldType, NumberOfBaryonFields, GridRank, GridDimension, dtFixed,
      SubgridFluxes, NumberOfSubgrids, level, Prim, "Grid_RungeKutta2_1stStep");
}
