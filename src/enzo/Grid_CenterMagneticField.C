/***********************************************************************
/
/  GRID CLASS ()
/
/  written by: David Collins
/  date:       2005?
/  modified1:
/
/  PURPOSE:    Averages the face centered magnetic field to the cell centered one.
/
/  RETURNS:
/    SUCCESS or FAIL
/
************************************************************************/

#include "preincludes.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"

// Average face-centered constrained-transport MagneticField[0..2] (code units) onto
// cell-centered BaryonField[B1Num..B3Num] across all GridDimension zones. When GridRank < 3
// (or < 2), flat axes use zero face offset to copy directly; Start and End default to
// GridStartIndex/GridEndIndex when NULL. Requires CT MHD active and host ownership
// (synchronizes kMhdCt | kBaryons to host in read-write mode).
int grid::CenterMagneticField(int *Start, int *End) {
  //Only if CT is on.
  if (MHD_CT_Method == CT_None)
    return SUCCESS;

  //Setting default start & end indicies.  If there's a slicker way to do this, I'm all ears, but I think
  // default setting in C++ must be a static variable.

  if (Start == NULL)
    Start = this->GridStartIndex;
  if (End == NULL)
    End = this->GridEndIndex;

  //If this processor (MyProcessorNumber) doesn't have the data belonging to this grid (ProcessorNumber)
  //leave quietly.
  if (ProcessorNumber != MyProcessorNumber)
    return SUCCESS;

  this->RequireOnHost(enzo::target::kMhdCt | enzo::target::kBaryons,
                      enzo::target::AccessMode::kReadWrite);

  //
  // Ensure that the centering method is appropriate:
  //  For non-CT runs, it needs to be OFF (because you evolve CenteredB
  //  For GridRank < 3, use directy copy on the flat dimensions, simple averaging on non-flat.

  int DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum, B1Num, B2Num, B3Num;
  this->IdentifyPhysicalQuantities(DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum, B1Num, B2Num,
                                   B3Num);

  int BiIndex[3] = {B1Num, B2Num, B3Num};
  int i, j, k, dim, indexC, indexB1, indexB2;
  int Offset[3] = {1, MagneticDims[1][0], MagneticDims[2][1] * MagneticDims[2][0]};

  if (GridRank < 3)
    Offset[2] = 0;
  if (GridRank < 2)
    Offset[1] = 0;

  const bool use_4th = (MHD_CT_Method == CT_FourthOrder);
  const int c_lim[3] = {MagneticDims[0][0] - 1, MagneticDims[1][1] - 1, MagneticDims[2][2] - 1};
  for (k = 0; k <= GridDimension[2] - 1; k++)
    for (j = 0; j <= GridDimension[1] - 1; j++)
      for (i = 0; i <= GridDimension[0] - 1; i++) {
        const int coord[3] = {i, j, k};
        for (dim = 0; dim < 3; dim++) {
          indexC = i + GridDimension[0] * (j + GridDimension[1] * k);
          indexB1 = i + MagneticDims[dim][0] * (j + MagneticDims[dim][1] * k);
          indexB2 = indexB1 + Offset[dim];
          if (use_4th && dim < GridRank && coord[dim] >= 1 && coord[dim] + 2 <= c_lim[dim]) {
            BaryonField[BiIndex[dim]][indexC] =
                (-MagneticField[dim][indexB1 - Offset[dim]] +
                 Real(13.0) * (MagneticField[dim][indexB1] + MagneticField[dim][indexB2]) -
                 MagneticField[dim][indexB2 + Offset[dim]]) *
                Real(1.0 / 24.0);
          } else {
            BaryonField[BiIndex[dim]][indexC] =
                0.5 * (MagneticField[dim][indexB1] + MagneticField[dim][indexB2]);
          }
        }
      }
  return SUCCESS;
}
