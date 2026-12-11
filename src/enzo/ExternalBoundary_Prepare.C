/***********************************************************************
/
/  EXTERNAL BOUNDARY CLASS (PREPARE OBJECT FROM FRIENDLY GRID TOPGRID)
/
/  written by: Greg Bryan
/  date:       November, 1994
/  modified1:
/
/  PURPOSE:
/
************************************************************************/

#include <stdio.h>
#include <stdlib.h>

#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"

// Set the parameters of the external boundary from a grid passed in the
// argument line.  This routine must be a friend of class grid.
//

/* function prototypes */

void WriteListOfInts(FILE *fptr, Eint N, Eint nums[]);

Eint ExternalBoundary::Prepare(grid *TopGrid) {
  BoundaryRank = TopGrid->GridRank;
  NumberOfBaryonFields = TopGrid->NumberOfBaryonFields;
  if (ParallelRootGridIO == TRUE)
    TopGrid->NumberOfBaryonFields = 0; /* bad kludge! */

  if (debug) {
    enzo::print("ExtBndry: BoundaryRank = {}\n", BoundaryRank);
    enzo::print("ExtBndry: GridDimension = ");
    WriteListOfInts(stdout, BoundaryRank, TopGrid->GridDimension);
    enzo::print("ExtBndry: NumberOfBaryonFields = {}\n", NumberOfBaryonFields);
  }

  Eint size = 1;
  for (Eint i = 0; i < BoundaryRank; i++)
    size = size * TopGrid->GridDimension[i];

  for (Eint dim = 0; dim < BoundaryRank; dim++) {
    BoundaryDimension[dim] = TopGrid->GridDimension[dim];
    if (BoundaryDimension[dim] != 1)
      for (Eint field = 0; field < NumberOfBaryonFields; field++) {
        BoundaryFieldType[field] = TopGrid->FieldType[field];
        BoundaryType[field][dim][0] = NULL;
        BoundaryType[field][dim][1] = NULL;
        BoundaryValue[field][dim][0] = NULL;
        BoundaryValue[field][dim][1] = NULL;
      }
  }

  if (UseMHDCT) {
    for (Eint field = 0; field < 3; field++)
      for (Eint dim = 0; dim < 3; dim++) {
        MagneticBoundaryDims[field][dim] = TopGrid->GridDimension[dim];

        if (field == dim)
          MagneticBoundaryDims[field][dim]++;
      }

    for (Eint dim = 0; dim < 3; dim++)
      for (Eint field = 0; field < 3; field++) {
        MagneticBoundaryValue[field][dim][0] = NULL;
        MagneticBoundaryValue[field][dim][1] = NULL;
      }
  }

  return SUCCESS;
}
