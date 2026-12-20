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
#include "EnzoGridContext.h"
#include "EnzoScratchPool.h"

namespace enzo {
namespace hydro {

// Allocates (if NULL) and zeros all SubgridFluxes face buffers for one grid via
// pooled contiguous flux slabs (host or device-resident) and initializes unused
// dimensions consistently across Euler (Grid_SolveHydroEquations) and RK2 solvers.
inline void AllocateAndZeroSubgridFluxes(fluxes *SubgridFluxes[], Eint NumberOfSubgrids,
                                         Eint GridRank, Eint NumberOfBaryonFields,
                                         bool prefer_device = false) {
  for (Eint subgrid = 0; subgrid < NumberOfSubgrids; ++subgrid) {
    for (Eint dim = 0; dim < GridRank; ++dim) {
      for (Eint j = GridRank; j < 3; ++j) {
        SubgridFluxes[subgrid]->LeftFluxStartGlobalIndex[dim][j] = 0;
        SubgridFluxes[subgrid]->LeftFluxEndGlobalIndex[dim][j] = 0;
        SubgridFluxes[subgrid]->RightFluxStartGlobalIndex[dim][j] = 0;
        SubgridFluxes[subgrid]->RightFluxEndGlobalIndex[dim][j] = 0;
      }
    }

    AllocateFluxesSlab(SubgridFluxes[subgrid], GridRank, NumberOfBaryonFields, true, prefer_device);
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

  this_grid->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);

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
