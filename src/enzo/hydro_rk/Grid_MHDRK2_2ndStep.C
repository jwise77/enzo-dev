/***********************************************************************
/
/  GRID CLASS (MHD RUNGE-KUTTA SECOND STEP)
/
/  written by: Peng Wang
/  date:       June, 2007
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
#include "EnzoTiming.h"
#include "HydroMHDRK2Common.h"

Eint grid::MHDRK2_2ndStep(fluxes *SubgridFluxes[], Eint NumberOfSubgrids, Eint level,
#ifdef ECUDA
                          ExternalBoundary *Exterior
#else
                          ExternalBoundary * /*Exterior*/
#endif
) {
  if (ProcessorNumber != MyProcessorNumber || NumberOfBaryonFields == 0) {
    return SUCCESS;
  }

  if (NumberOfBaryonFields == 0) {
    return SUCCESS;
  }

  this->RequireOnHost(enzo::target::kBaryons | enzo::target::kOldBaryons | enzo::target::kAccel,
                      enzo::target::AccessMode::kReadWrite);
  TIMER_START("MHDRK2");
#ifdef ECUDA
  if (UseCUDA) {
    this->CudaMHDRK2_2ndStep(SubgridFluxes, NumberOfSubgrids, level, Exterior);
    TIMER_STOP("MHDRK2");
    return SUCCESS;
  }
#endif

  Real *Prim[MAX_NUMBER_OF_BARYON_FIELDS];
  this->ReturnHydroRKPointers(Prim, false);

  if (StellarWindFeedback) {
    this->ReduceWindBoundary();
  }

  const Eint ret = enzo::rk::RunRK2StageCPU<true, true>(
      this, BaryonField, FieldType, NumberOfBaryonFields, GridRank, GridDimension, dtFixed,
      SubgridFluxes, NumberOfSubgrids, level, Prim, "Grid_MHDRK2_2ndStep");
  TIMER_STOP("MHDRK2");
  return ret;
}
