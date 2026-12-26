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

// Computes per-grid memory footprint (bytes for baryon slabs and particles),
// dimensionless domain volume fraction, active/total cell counts, maximum-to-minimum
// active-axis aspect ratio, and particle count for load-balancing diagnostics.
// Safe to call on any MPI rank from grid metadata without field/particle residency.
int grid::CollectGridInformation(int &GridMemory, Real &GridVolume, int &CellsActive,
                                 Real &AxialRatio, int &CellsTotal, int &Particles) {
  GridMemory = NumberOfBaryonFields * sizeof(Real);
  GridVolume = 1;
  CellsTotal = 1;
  CellsActive = 1;
  int MaxDim = 1, MinDim = GridDimension[0];

  for (int dim = 0; dim < GridRank; dim++) {
    int DimActive = GridEndIndex[dim] - GridStartIndex[dim] + 1;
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
