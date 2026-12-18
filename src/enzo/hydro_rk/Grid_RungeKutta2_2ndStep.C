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

#ifdef ECUDA
  if (UseCUDA == 1) {
    FLOAT dtdx = dtFixed / CellWidth[0][0];
    double time3 = ReturnWallTime();
    if (HydroTimeUpdate_CUDA(Prim, GridDimension, GridStartIndex, GridEndIndex, GridRank, dtdx,
                             dtFixed) == FAIL) {
      enzo::print("RK2: MHDTimeUpdate_CUDA failed.\n");
      return FAIL;
    }

    double time2 = ReturnWallTime();

    for (Eint field = ivx; field <= ietot; field++) {
      for (Eint k = GridStartIndex[2]; k <= GridEndIndex[2]; k++) {
        for (Eint j = GridStartIndex[1]; j <= GridEndIndex[1]; j++) {
          for (Eint i = GridStartIndex[0]; i <= GridEndIndex[0]; i++) {
            Eint igrid = i + (j + k * GridDimension[1]) * GridDimension[0];
            Prim[field][igrid] *= Prim[iden][igrid];
            OldPrim[field][igrid] *= OldPrim[iden][igrid];
          }
        }
      }
    }

    for (Eint field = 0; field < NEQ_HYDRO; field++) {
      for (Eint k = GridStartIndex[2]; k <= GridEndIndex[2]; k++) {
        for (Eint j = GridStartIndex[1]; j <= GridEndIndex[1]; j++) {
          for (Eint i = GridStartIndex[0]; i <= GridEndIndex[0]; i++) {
            Eint igrid = i + (j + k * GridDimension[1]) * GridDimension[0];
            Prim[field][igrid] = 0.5 * (OldPrim[field][igrid] + Prim[field][igrid]);
          }
        }
      }
    }

    for (Eint field = ivx; field <= ietot; field++) {
      for (Eint k = GridStartIndex[2]; k <= GridEndIndex[2]; k++) {
        for (Eint j = GridStartIndex[1]; j <= GridEndIndex[1]; j++) {
          for (Eint i = GridStartIndex[0]; i <= GridEndIndex[0]; i++) {
            Eint igrid = i + (j + k * GridDimension[1]) * GridDimension[0];
            Prim[field][igrid] /= Prim[iden][igrid];
            OldPrim[field][igrid] /= OldPrim[iden][igrid];
          }
        }
      }
    }

    return SUCCESS;
  }  // if UseCUDA == 1
#endif /* ECUDA */

  return enzo::rk::RunRK2StageCPU<false, true>(
      this, BaryonField, FieldType, NumberOfBaryonFields, GridRank, GridDimension, dtFixed,
      SubgridFluxes, NumberOfSubgrids, level, Prim, "Grid_RungeKutta2_2ndStep");
}
