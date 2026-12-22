/***********************************************************************
/
/  GRID CLASS (INTERPOLATE POSITIONS FROM THE ACCELERATION FIELD)
/
/  written by: Greg Bryan
/  date:       March, 1995
/  modified1:
/
/  PURPOSE:
/
/  NOTE:
/
************************************************************************/

#include <stdio.h>
#include <math.h>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "EnzoCICPrimitives.h"

/* function prototypes */

int grid::InterpolatePositions(FLOAT *Position[], int dim, Real *Field, int Number,
                               FLOAT LeftEdgeOffset, bool allow_replicated_source) {
  if (Number == 0 || (!allow_replicated_source && MyProcessorNumber != ProcessorNumber))
    return SUCCESS;

  if (dim < 0 || dim > GridRank) {
    ENZO_VFAIL("Invalid dimension {} in InterpolatePositions.\n", dim)
  }
  if (MyProcessorNumber == ProcessorNumber) {
    const std::uint32_t mask = (dim == GridRank) ? enzo::target::kPotential : enzo::target::kAccel;
    this->RequireOnHost(mask, enzo::target::AccessMode::kReadOnly);
  }

  /* Set the pointer to the AccelerationField or the PotentialField. */

  Real *InterpolationField = (dim == GridRank) ? PotentialField : AccelerationField[dim];

  /* Error check. */

  if (InterpolationField == NULL) {
    ENZO_VFAIL("AccelerationField[{}] absent.\n", dim)
  }

  if (GravitatingMassFieldCellSize <= 0) {
    ENZO_FAIL("GravitatingMassFieldCellSize undefined.\n");
  }

  /* Set the left edge and dimensions of the field. */

  FLOAT LeftEdge[MAX_DIMENSION];
  int InterpDim[MAX_DIMENSION];
  for (int i = 0; i < MAX_DIMENSION; i++) {
    if (i < GridRank) {
      if (dim == GridRank) {
        LeftEdge[i] = GravitatingMassFieldLeftEdge[i];
        InterpDim[i] = GravitatingMassFieldDimension[i];
      } else {
        LeftEdge[i] = CellLeftEdge[i][0] + ((i == dim) ? LeftEdgeOffset : FLOAT(0.0));
        InterpDim[i] = GridDimension[i];
      }
    } else {
      LeftEdge[i] = FLOAT(0.0);
      InterpDim[i] = 1;
    }
  }

  /* Interpolate from field. */

  const FLOAT *pos_ptrs[3] = {Position[0], (GridRank > 1) ? Position[1] : nullptr,
                              (GridRank > 2) ? Position[2] : nullptr};
  enzo::cic::cic_interp_nd(pos_ptrs, GridRank, Number, Field, InterpolationField, LeftEdge,
                           InterpDim, GravitatingMassFieldCellSize);

  return SUCCESS;
}
