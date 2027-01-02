/***********************************************************************
/
/  PREPARES THE GREENS FUNCTION IN REAL SPACE
/
/  written by: Greg Bryan
/  date:       March, 2001
/  modified1:
/
/  PURPOSE:
/
************************************************************************/

//  Compute derived quantites
//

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
#include "region.h"
#include "TopGridData.h"
#include "phys_constants.h"

// Constructs the real-space isolated gravitational Green's function on a
// doubled periodic FFT domain (2 * TopGridDims, padded +2 along x for R2C
// transforms) for MPI slab proc. Populates GreensFunction->StartIndex, RegionDim,
// Processor, and DomainDim on all ranks; only proc == MyProcessorNumber
// allocates and fills GreensFunction->Data (softened at r >= 0.38 * dx in code
// gravitational units, caller owns delete[]).
int PrepareIsolatedGreensFunction(region *GreensFunction, int proc, int DomainDim[],
                                  TopGridData *MetaData) {
  /* Declarations. */

  int i, j, k, dim, GridRank = MetaData->TopGridRank;
  Real x, DomainCellSize;

  /* Create DomainDim and double it. */

  for (dim = 0; dim < GridRank; dim++)
    DomainDim[dim] = MetaData->TopGridDims[dim] * 2;
  for (dim = GridRank; dim < MAX_DIMENSION; dim++)
    DomainDim[dim] = 1;

  /* Add two to the x-direction as required by the real-to-complex FFT. */

  DomainDim[0] += 2;

  /* Compute the domain cell size. */

  DomainCellSize = 1.0 / Real(DomainDim[0]);

  /* Create a slab of size DomainDim[0]/nproc * DomainDim[1] * DomainDim[2]. */

  x = Real(proc) / Real(NumberOfProcessors);
  GreensFunction->StartIndex[0] = enzo::nint(x / (2.0 * DomainCellSize)) * 2;
  x += 1.0 / Real(NumberOfProcessors);
  GreensFunction->RegionDim[0] =
      enzo::nint(x / (2.0 * DomainCellSize)) * 2 - GreensFunction->StartIndex[0];
  for (dim = 1; dim < MAX_DIMENSION; dim++) {
    GreensFunction->StartIndex[dim] = 0;
    GreensFunction->RegionDim[dim] = DomainDim[dim];
  }

  GreensFunction->Processor = proc;
  GreensFunction->Data = NULL;

  /* Return if this is not our processor. */

  //  fprintf(stderr, "%" ISYM" %" ISYM" %" ISYM" %" ISYM" %" ISYM"\n", proc, MyProcessorNumber, GreensFunction->RegionDim[0], GreensFunction->RegionDim[1], GreensFunction->RegionDim[2]);
  if (proc != MyProcessorNumber)
    return SUCCESS;

  /* Compute size and allocate field with size of GravitatingMassField. */

  int size = 1;
  for (dim = 0; dim < GridRank; dim++)
    size *= GreensFunction->RegionDim[dim];

  GreensFunction->Data = new Real[size];

  /* Compute the real cell widths. */

  Real RealCellWidth[MAX_DIMENSION], RealCellVolume = 1.0;
  for (dim = 0; dim < MAX_DIMENSION; dim++) {
    RealCellWidth[dim] =
        (DomainRightEdge[dim] - DomainLeftEdge[dim]) / Real(MetaData->TopGridDims[dim]);
    if (dim < GridRank)
      RealCellVolume *= RealCellWidth[dim];
  }

  /* Set the constant to be used. */

  Real GravConst_factor = 0.0;
  if (GridRank == 3)
    GravConst_factor = -GravitationalConstant * RealCellVolume / (4.0 * pi);
  if (GridRank == 2)
    GravConst_factor = GravitationalConstant * RealCellVolume / (2.0 * pi);
  if (GridRank == 1)
    GravConst_factor = GravitationalConstant * RealCellVolume / 2.0;

  /* Set Greens' function. */

  int n = 0, i1, j1, k1;
  Real xpos, ypos, zpos, r;
  for (k = 0; k < GreensFunction->RegionDim[2]; k++) {
    k1 = k + GreensFunction->StartIndex[2];
    if (k1 >= MetaData->TopGridDims[2])
      k1 = k1 - 2 * MetaData->TopGridDims[2];
    zpos = (GridRank > 2) ? ((Real(k1)) * RealCellWidth[2]) : 0;
    for (j = 0; j < GreensFunction->RegionDim[1]; j++) {
      j1 = j + GreensFunction->StartIndex[1];
      if (j1 >= MetaData->TopGridDims[1])
        j1 = j1 - 2 * MetaData->TopGridDims[1];
      ypos = (GridRank > 1) ? ((Real(j1)) * RealCellWidth[1]) : 0;
      for (i = 0; i < GreensFunction->RegionDim[0]; i++, n++) {
        i1 = i + GreensFunction->StartIndex[0];
        if (i1 >= MetaData->TopGridDims[0])
          i1 = i1 - 2 * MetaData->TopGridDims[0];
        xpos = (Real(i1)) * RealCellWidth[0];
        r = sqrt(xpos * xpos + ypos * ypos + zpos * zpos);
        r = enzo::max(r, 0.38 * RealCellWidth[0]);
        //	r *= GravitatingMassFieldCellSize;
        if (GridRank == 3)
          GreensFunction->Data[n] = GravConst_factor / r;
        if (GridRank == 2)
          GreensFunction->Data[n] = GravConst_factor * log(r);
        if (GridRank == 1)
          GreensFunction->Data[n] = GravConst_factor * r;
      }
    }
  }

  return SUCCESS;
}
