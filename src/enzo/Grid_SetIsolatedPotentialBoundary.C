/***********************************************************************
/
/  SET THE POTENTIAL FIELD BOUNDARY CONDITIONS OF AN ISOLATED GRID
/
/  written by: Greg Bryan
/  date:       April, 2005
/  modified1:
/
/  PURPOSE:  THIS ROUTINE SETS THE POTENTIAL GHOST ZONES BY ASSUMING ZERO
/            GRADIENT.  This is not perfect for the isolated topgrid potential
/            but if the grid is isolated, nothing should be outside so it
/            should be ok.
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

#define GINDEX(i1, i2, i3) \
  (((i3) * GravitatingMassFieldDimension[1] + (i2)) * GravitatingMassFieldDimension[0] + (i1))

// Fills PotentialField ghost zones (code potential units) in place via zero-gradient
// extrapolation for isolated level-zero gravity boundaries. When external_only is false
// (called before CopyPotentialField), extrapolates all six grid faces from the active slab
// [GravStart, GravEnd]. When external_only is true (called after CopyPotentialField on
// multi-grid level zero), extrapolates only outer domain faces across the full valid
// sibling-updated span so corner/edge ghost tubes overhanging sibling ghost slabs match
// single-rank execution. Serial CPU only; needs local MPI owner and host kReadWrite kPotential.
int grid::SetIsolatedPotentialBoundary(bool external_only) {
  if (MyProcessorNumber != ProcessorNumber)
    return SUCCESS;

  this->RequireOnHost(enzo::target::kPotential, enzo::target::AccessMode::kReadWrite);
  if (PotentialField == NULL || GravitatingMassFieldCellSize == FLOAT_UNDEFINED) {
    ENZO_FAIL("Potential NULL or gravity unitialized.\n");
  }

  /* Set start index and dimension of active part of potential field. */

  int dim, i, j, k;
  int GravStart[] = {0, 0, 0};
  int GravEnd[] = {GravitatingMassFieldDimension[0] - 1, GravitatingMassFieldDimension[1] - 1,
                   GravitatingMassFieldDimension[2] - 1};
  bool ext_left[MAX_DIMENSION] = {false, false, false};
  bool ext_right[MAX_DIMENSION] = {false, false, false};
  int valid_lo[MAX_DIMENSION] = {0, 0, 0};
  int valid_hi[MAX_DIMENSION] = {GravitatingMassFieldDimension[0] - 1,
                                 GravitatingMassFieldDimension[1] - 1,
                                 GravitatingMassFieldDimension[2] - 1};
  for (dim = 0; dim < GridRank; dim++) {
    const FLOAT gm_dx = (CellWidth[dim] != NULL) ? CellWidth[dim][0] : GravitatingMassFieldCellSize;
    GravStart[dim] = enzo::nint((GridLeftEdge[dim] - GravitatingMassFieldLeftEdge[dim]) / gm_dx);
    GravEnd[dim] = enzo::nint((GridRightEdge[dim] - GravitatingMassFieldLeftEdge[dim]) / gm_dx) - 1;
    if (external_only) {
      ext_left[dim] = (GridLeftEdge[dim] <= DomainLeftEdge[dim] + FLOAT(0.5) * gm_dx);
      ext_right[dim] = (GridRightEdge[dim] >= DomainRightEdge[dim] - FLOAT(0.5) * gm_dx);
      valid_lo[dim] = ext_left[dim] ? GravStart[dim] : 0;
      valid_hi[dim] = ext_right[dim] ? GravEnd[dim] : (GravitatingMassFieldDimension[dim] - 1);
    } else {
      ext_left[dim] = true;
      ext_right[dim] = true;
      valid_lo[dim] = GravStart[dim];
      valid_hi[dim] = GravEnd[dim];
    }
  }

  /* First, copy potential values along boundaries into i-direction. */

  if (ext_left[0] || ext_right[0]) {
    for (k = valid_lo[2]; k <= valid_hi[2]; k++)
      for (j = valid_lo[1]; j <= valid_hi[1]; j++) {
        if (ext_left[0]) {
          for (i = 0; i < GravStart[0]; i++)
            PotentialField[GINDEX(i, j, k)] = PotentialField[GINDEX(GravStart[0], j, k)];
        }
        if (ext_right[0]) {
          for (i = GravEnd[0] + 1; i < GravitatingMassFieldDimension[0]; i++)
            PotentialField[GINDEX(i, j, k)] = PotentialField[GINDEX(GravEnd[0], j, k)];
        }
      }
  }

  /* Next copy along the j-direction. */

  if (ext_left[1] || ext_right[1]) {
    for (k = valid_lo[2]; k <= valid_hi[2]; k++)
      for (i = 0; i < GravitatingMassFieldDimension[0]; i++) {
        if (ext_left[1]) {
          for (j = 0; j < GravStart[1]; j++)
            PotentialField[GINDEX(i, j, k)] = PotentialField[GINDEX(i, GravStart[1], k)];
        }
        if (ext_right[1]) {
          for (j = GravEnd[1] + 1; j < GravitatingMassFieldDimension[1]; j++)
            PotentialField[GINDEX(i, j, k)] = PotentialField[GINDEX(i, GravEnd[1], k)];
        }
      }
  }

  /* Finally copy along the k-direction. */

  if (ext_left[2] || ext_right[2]) {
    for (j = 0; j < GravitatingMassFieldDimension[1]; j++)
      for (i = 0; i < GravitatingMassFieldDimension[0]; i++) {
        if (ext_left[2]) {
          for (k = 0; k < GravStart[2]; k++)
            PotentialField[GINDEX(i, j, k)] = PotentialField[GINDEX(i, j, GravStart[2])];
        }
        if (ext_right[2]) {
          for (k = GravEnd[2] + 1; k < GravitatingMassFieldDimension[2]; k++)
            PotentialField[GINDEX(i, j, k)] = PotentialField[GINDEX(i, j, GravEnd[2])];
        }
      }
  }

  return SUCCESS;
}
