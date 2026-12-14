#ifndef ENZO_ENZO_HYDRO_STAGE_COMMON_H_
#define ENZO_ENZO_HYDRO_STAGE_COMMON_H_

#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "TopGridData.h"
#include "Grid.h"
#include "EnzoScratchPool.h"

namespace enzo {
namespace hydro {

// Allocates (if NULL) and zeros all SubgridFluxes face buffers for one grid and
// initializes unused dimensions and trailing field slots consistently across
// both Euler (Grid_SolveHydroEquations) and RK2 (RungeKutta2 / MHDRK2) solvers.
inline void AllocateAndZeroSubgridFluxes(fluxes *SubgridFluxes[], Eint NumberOfSubgrids,
                                         Eint GridRank, Eint NumberOfBaryonFields) {
  for (Eint subgrid = 0; subgrid < NumberOfSubgrids; ++subgrid) {
    for (Eint dim = 0; dim < GridRank; ++dim) {
      Eint flux_size = 1;
      for (Eint j = 0; j < GridRank; ++j) {
        flux_size *= SubgridFluxes[subgrid]->LeftFluxEndGlobalIndex[dim][j] -
                     SubgridFluxes[subgrid]->LeftFluxStartGlobalIndex[dim][j] + 1;
      }

      for (Eint j = GridRank; j < 3; ++j) {
        SubgridFluxes[subgrid]->LeftFluxStartGlobalIndex[dim][j] = 0;
        SubgridFluxes[subgrid]->LeftFluxEndGlobalIndex[dim][j] = 0;
        SubgridFluxes[subgrid]->RightFluxStartGlobalIndex[dim][j] = 0;
        SubgridFluxes[subgrid]->RightFluxEndGlobalIndex[dim][j] = 0;
      }

      for (Eint field = 0; field < NumberOfBaryonFields; ++field) {
        if (SubgridFluxes[subgrid]->LeftFluxes[field][dim] == NULL) {
          SubgridFluxes[subgrid]->LeftFluxes[field][dim] = new Real[flux_size];
        }
        if (SubgridFluxes[subgrid]->RightFluxes[field][dim] == NULL) {
          SubgridFluxes[subgrid]->RightFluxes[field][dim] = new Real[flux_size];
        }
        for (Eint n = 0; n < flux_size; ++n) {
          SubgridFluxes[subgrid]->LeftFluxes[field][dim][n] = 0.0;
          SubgridFluxes[subgrid]->RightFluxes[field][dim][n] = 0.0;
        }
      }

      for (Eint field = NumberOfBaryonFields; field < MAX_NUMBER_OF_BARYON_FIELDS; ++field) {
        SubgridFluxes[subgrid]->LeftFluxes[field][dim] = NULL;
        SubgridFluxes[subgrid]->RightFluxes[field][dim] = NULL;
      }
    }

    for (Eint dim = GridRank; dim < 3; ++dim) {
      for (Eint field = 0; field < MAX_NUMBER_OF_BARYON_FIELDS; ++field) {
        SubgridFluxes[subgrid]->LeftFluxes[field][dim] = NULL;
        SubgridFluxes[subgrid]->RightFluxes[field][dim] = NULL;
      }
    }
  }
}

// Updates CurrentMaximumDensity and CurrentMaximumMetalEnrichedDensity after a
// completed hydro step (shared by Euler SolveHydroEquations and RK2 2nd steps).
inline void UpdateMaxDensityDiagnostics(grid *this_grid, Real *BaryonField[], Eint FieldType[],
                                        Eint NumberOfBaryonFields, Eint size,
                                        enzo::ScratchScope &scratch) {
  if (OutputOnDensity != 1 && StopFirstTimeAtDensity <= 0.0 &&
      StopFirstTimeAtMetalEnrichedDensity <= 0.0) {
    return;
  }

  const Eint DensNum = FindField(Density, FieldType, NumberOfBaryonFields);
  Real *MetalPointer = NULL;

  if (StopFirstTimeAtMetalEnrichedDensity > 0.0) {
    enzo::ctx::ColourFieldIndices colours;
    colours.Metal = FindField(Metallicity, FieldType, NumberOfBaryonFields);
    colours.SNColour = FindField(SNColour, FieldType, NumberOfBaryonFields);
    Eint MetalFieldPresent = FALSE;
    MetalPointer = this_grid->ResolveTotalMetalField(size, colours, scratch, MetalFieldPresent);
    if (MetalFieldPresent == FALSE) {
      ENZO_FAIL("StopFirstTimeAtMetalEnrichedDensity is set, but no metal field is present.\n");
    }
  }

  for (Eint i = 0; i < size; ++i) {
    CurrentMaximumDensity = enzo::max(BaryonField[DensNum][i], CurrentMaximumDensity);
    if (StopFirstTimeAtMetalEnrichedDensity > 0.0 &&
        (MetalPointer[i] / BaryonField[DensNum][i]) > EnrichedMetalFraction) {
      CurrentMaximumMetalEnrichedDensity =
          enzo::max(BaryonField[DensNum][i], CurrentMaximumMetalEnrichedDensity);
    }
  }
}

}  // namespace hydro
}  // namespace enzo

#endif  // ENZO_ENZO_HYDRO_STAGE_COMMON_H_
