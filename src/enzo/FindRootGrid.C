/***********************************************************************
/
/  GIVEN A POSITION, FIND THE ROOT GRID
/
/  written by: John Wise
/  date:       November, 2005
/  modified1:
/
/ PURPOSE: 
/
************************************************************************/

#include <stdlib.h>
#include <stdio.h>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "Hierarchy.h"
#include "TopGridData.h"
#include "LevelHierarchy.h"

Eint FindRootGrid(Eint &dummy, grid **Grids0, Eint nGrids0, FLOAT rx, FLOAT ry, FLOAT rz, FLOAT ux,
                  FLOAT uy, FLOAT uz) {
  if (rx < DomainLeftEdge[0] || rx > DomainRightEdge[0] || ry < DomainLeftEdge[1] ||
      ry > DomainRightEdge[1] || rz < DomainLeftEdge[2] || rz > DomainRightEdge[2]) {
    dummy = INT_UNDEFINED;
    return SUCCESS;
  }

  if (NumberOfProcessors == 1) {
    dummy = 0;
    return SUCCESS;
  }

  Eint Rank, Dims[MAX_DIMENSION], i;
  FLOAT Left[MAX_DIMENSION], Right[MAX_DIMENSION], Bump[MAX_DIMENSION];
  FLOAT BumpPos[MAX_DIMENSION];

  Bump[0] = enzo::coord_epsilon * enzo::sign(ux);
  Bump[1] = enzo::coord_epsilon * enzo::sign(uy);
  Bump[2] = enzo::coord_epsilon * enzo::sign(uz);

  // Make sure that bumped position is always within the domain

  BumpPos[0] = enzo::max(enzo::min(rx + Bump[0], DomainRightEdge[0] - enzo::coord_epsilon),
                         enzo::coord_epsilon);
  BumpPos[1] = enzo::max(enzo::min(ry + Bump[1], DomainRightEdge[1] - enzo::coord_epsilon),
                         enzo::coord_epsilon);
  BumpPos[2] = enzo::max(enzo::min(rz + Bump[2], DomainRightEdge[2] - enzo::coord_epsilon),
                         enzo::coord_epsilon);

  for (i = 0; i < nGrids0; i++) {
    Grids0[i]->ReturnGridInfo(&Rank, Dims, Left, Right);

    if (BumpPos[0] > Left[0] && BumpPos[0] <= Right[0] && BumpPos[1] > Left[1] &&
        BumpPos[1] <= Right[1] && BumpPos[2] > Left[2] && BumpPos[2] <= Right[2]) {
      dummy = i;
      return SUCCESS;
    }
  }

  dummy = nGrids0 - 1;
  ENZO_VFAIL("FindRootGrid: Couldn't find root grid.\nx y z = {:f} {:f} {:f}\n", BumpPos[0],
             BumpPos[1], BumpPos[2])
}
