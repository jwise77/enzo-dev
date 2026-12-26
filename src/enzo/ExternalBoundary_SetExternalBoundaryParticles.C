/***********************************************************************
/
/  EXTERNAL BOUNDARY CLASS (HANDLE PARTICLE EXTERNAL BOUNDARY CONDITIONS)
/
/  written by: Greg Bryan
/  date:       June, 1995
/  modified1:
/
/  PURPOSE:
/
/  RETURNS: SUCCESS or FAIL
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
#include "Grid_WriteGridCommon.h"

// Enforces external boundary conditions on particle `Position` arrays (size
// `NumberOfParticles` across `FieldRank` dimensions; `Velocity` is unused for periodic
// wrapping). Validates `FieldRank == BoundaryRank` and `ParticleBoundaryType == periodic`,
// wrapping out-of-range coordinates into `[DomainLeftEdge, DomainRightEdge)` along periodic
// axes in serial runs (`NumberOfProcessors == 1`) on host.
int ExternalBoundary::SetExternalBoundaryParticles(int FieldRank, int NumberOfParticles,
                                                   FLOAT *Position[], Real *Velocity[]) {
  /* declarations */

  int dim, i;

  /* Error check: grid ranks. */

  if (FieldRank != BoundaryRank) {
    ENZO_VFAIL("FieldRank({}) != BoundaryRank({}).\n", FieldRank, BoundaryRank)
  }

  /* Error check: allowed boundary types. */

  if (ParticleBoundaryType != periodic) {
    ENZO_FAIL("only periodic particle boundary conditions supported.\n");
  }

  /* PERIODIC BOUNDARY: wrap particles in each dimension. */

  if (ParticleBoundaryType == periodic && NumberOfProcessors == 1) {
    for (dim = 0; dim < FieldRank; dim++) {
      if (!IsDomainPeriodicAxis(dim))
        continue;
      const Coord left = DomainLeftEdge[dim];
      const Coord right = DomainRightEdge[dim];
      for (i = 0; i < NumberOfParticles; i++) {
        if (Position[dim][i] < left || Position[dim][i] >= right) {
          Position[dim][i] = enzo::io::WrapPeriodicParticleCoord(Position[dim][i], left, right);
        }
      }
    }
  }

  return SUCCESS;
}
