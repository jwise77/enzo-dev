/***********************************************************************
/
/  GRID CLASS (SAVE SUBGRID BOUNDARY FLUXES — HYDRO & MHD RK)
/
/  written by: Peng Wang
/  date:       May, 2007
/  modified1:  Unified Hydro and MHD subgrid flux accumulation
/
************************************************************************/

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <unistd.h>

#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "TopGridData.h"
#include "Grid.h"

namespace {

Eint SaveRKSubgridFluxesImpl(Eint ProcessorNumber, Eint GridRank, const Eint GridDimension[],
                             const FLOAT GridLeftEdge[], FLOAT *const CellWidth[], FLOAT Time,
                             Real dtFixed, fluxes *SubgridFluxes[], Eint NumberOfSubgrids,
                             Real *Flux3D[], Eint flux, Real fluxcoef, Eint neq) {
  if (ProcessorNumber != MyProcessorNumber) {
    return SUCCESS;
  }

  Eint Start[MAX_DIMENSION], End[MAX_DIMENSION], Dim[MAX_DIMENSION], Activesize[MAX_DIMENSION];

  Activesize[0] = GridDimension[0] - 2 * NumberOfGhostZones;
  Activesize[1] = GridDimension[1] > 1 ? GridDimension[1] - 2 * NumberOfGhostZones : 1;
  Activesize[2] = GridDimension[2] > 1 ? GridDimension[2] - 2 * NumberOfGhostZones : 1;

  FLOAT a = 1, dadt;
  if (ComovingCoordinates) {
    if (CosmologyComputeExpansionFactor(Time + 0.5 * dtFixed, &a, &dadt) == FAIL) {
      enzo::print(stderr, "Error in CosmologyComputeExpansionFactors.\n");
      return FAIL;
    }
  }

  for (Eint subgrid = 0; subgrid < NumberOfSubgrids; ++subgrid) {
    for (Eint dim = 0; dim < MAX_DIMENSION; ++dim) {
      Start[dim] = 0;
      End[dim] = 0;
    }

    for (Eint dim = 0; dim < GridRank; ++dim) {
      Start[dim] =
          SubgridFluxes[subgrid]->LeftFluxStartGlobalIndex[flux][dim] -
          enzo::nint<std::int64_t>((GridLeftEdge[dim] - DomainLeftEdge[dim]) / CellWidth[dim][0]);
      End[dim] =
          SubgridFluxes[subgrid]->LeftFluxEndGlobalIndex[flux][dim] -
          enzo::nint<std::int64_t>((GridLeftEdge[dim] - DomainLeftEdge[dim]) / CellWidth[dim][0]);
      End[flux] = Start[flux];
    }

    for (Eint dim = 0; dim < MAX_DIMENSION; ++dim) {
      Dim[dim] = End[dim] - Start[dim] + 1;
    }

    Eint Offset = SubgridFluxes[subgrid]->RightFluxStartGlobalIndex[flux][flux] -
                  SubgridFluxes[subgrid]->LeftFluxStartGlobalIndex[flux][flux] + 1;
    for (Eint dim = 0; dim < flux; ++dim) {
      Offset *= (Activesize[dim] + 1);
    }

    const FLOAT dtdx = dtFixed / (a * CellWidth[flux][0]);
    for (Eint field = 0; field < neq; ++field) {
      for (Eint k = Start[2]; k <= End[2]; ++k) {
        for (Eint j = Start[1]; j <= End[1]; ++j) {
          for (Eint i = Start[0]; i <= End[0]; ++i) {
            const Eint iflux =
                (k - Start[2]) * Dim[1] * Dim[0] + (j - Start[1]) * Dim[0] + (i - Start[0]);
            const Eint igridflux =
                i + j * (Activesize[0] + 1) + k * (Activesize[0] + 1) * (Activesize[1] + 1);
            SubgridFluxes[subgrid]->LeftFluxes[field][flux][iflux] +=
                fluxcoef * Flux3D[field][igridflux] * dtdx;
            SubgridFluxes[subgrid]->RightFluxes[field][flux][iflux] +=
                fluxcoef * Flux3D[field][igridflux + Offset] * dtdx;
          }
        }
      }
    }
  }

  return SUCCESS;
}

}  // namespace

Eint grid::SaveSubgridFluxes(fluxes *SubgridFluxes[], Eint NumberOfSubgrids, Real *Flux3D[],
                             Eint flux, Real fluxcoef, Real /*dt*/) {
  return SaveRKSubgridFluxesImpl(ProcessorNumber, GridRank, GridDimension, GridLeftEdge, CellWidth,
                                 Time, dtFixed, SubgridFluxes, NumberOfSubgrids, Flux3D, flux,
                                 fluxcoef, NEQ_HYDRO);
}

Eint grid::SaveMHDSubgridFluxes(fluxes *SubgridFluxes[], Eint NumberOfSubgrids, Real *Flux3D[],
                                Eint flux, Real fluxcoef, Real /*dt*/) {
  return SaveRKSubgridFluxesImpl(ProcessorNumber, GridRank, GridDimension, GridLeftEdge, CellWidth,
                                 Time, dtFixed, SubgridFluxes, NumberOfSubgrids, Flux3D, flux,
                                 fluxcoef, NEQ_MHD);
}
