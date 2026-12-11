/***********************************************************************
/
/  GRID CLASS (COLLECT SUMMARY INFORMATION)
/
/  written by: Greg Bryan
/  date:       September, 1996
/  modified1:
/
/  PURPOSE:
/
************************************************************************/

#include <stdio.h>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"

Eint grid::CollectGridInformation(Eint &GridMemory, Real &GridVolume, Eint &CellsActive,
                                  Real &AxialRatio, Eint &CellsTotal, Eint &Particles) {
  GridMemory = NumberOfBaryonFields * sizeof(Real);
  GridVolume = 1;
  CellsTotal = 1;
  CellsActive = 1;
  Eint MaxDim = 1, MinDim = GridDimension[0];

  for (Eint dim = 0; dim < GridRank; dim++) {
    Eint DimActive = GridEndIndex[dim] - GridStartIndex[dim] + 1;
    GridMemory *= GridDimension[dim];
    GridVolume *=
        (GridRightEdge[dim] - GridLeftEdge[dim]) / (DomainRightEdge[dim] - DomainLeftEdge[dim]);
    CellsActive *= DimActive;
    CellsTotal *= GridDimension[dim];
    MaxDim = enzo::max(MaxDim, DimActive);
    MinDim = enzo::min(MinDim, DimActive);
  }

  Particles = NumberOfParticles;

  GridMemory =
      GridMemory + NumberOfParticles * (sizeof(Real) * (GridRank + 2 + NumberOfParticleAttributes) +
                                        sizeof(FLOAT) * GridRank);

  AxialRatio = Real(MaxDim) / Real(MinDim);

  return SUCCESS;
}
