/***********************************************************************
/
/  GRID CLASS (MHD RUNGE-KUTTA FIRST STEP)
/
/  written by: Peng Wang
/  date:       June, 2007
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
#include "EnzoTiming.h"
#include "EnzoHydroStageCommon.h"
#include "HydroMHDRK2Common.h"

Eint grid::MHDRK2_1stStep(fluxes *SubgridFluxes[], Eint NumberOfSubgrids, Eint level,
#ifdef ECUDA
                          ExternalBoundary *Exterior
#else
                          ExternalBoundary * /*Exterior*/
#endif
) {
  if (ProcessorNumber != MyProcessorNumber || NumberOfBaryonFields == 0) {
    return SUCCESS;
  }

  this->RequireOnHost(enzo::target::kBaryons | enzo::target::kOldBaryons | enzo::target::kAccel,
                      enzo::target::AccessMode::kReadWrite);

  TIMER_START("MHDRK2");
#ifdef ECUDA
  if (UseCUDA) {
    this->CudaMHDRK2_1stStep(SubgridFluxes, NumberOfSubgrids, level, Exterior);
    TIMER_STOP("MHDRK2");
    return SUCCESS;
  }
#endif

  this->SubgridFluxStorage = SubgridFluxes;
  this->NumberOfSubgrids = NumberOfSubgrids;
  enzo::hydro::AllocateAndZeroSubgridFluxes(SubgridFluxes, NumberOfSubgrids, GridRank,
                                            NumberOfBaryonFields);

  Real *Prim[MAX_NUMBER_OF_BARYON_FIELDS];
  this->ReturnHydroRKPointers(Prim, false);

  const Eint ret = enzo::rk::RunRK2StageCPU<true, false>(
      this, BaryonField, FieldType, NumberOfBaryonFields, GridRank, GridDimension, dtFixed,
      SubgridFluxes, NumberOfSubgrids, level, Prim, "Grid_MHDRK2_1stStep");
  TIMER_STOP("MHDRK2");
  return ret;
}
