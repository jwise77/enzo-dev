/***********************************************************************
/
/  GRID CLASS (ALLOCATE SPACE FOR GRIDS -- DIMS, ETC MUST BE SET)
/
/  written by: Greg Bryan
/  date:       July, 1995
/  modified1:
/
/  PURPOSE:
/
************************************************************************/

//
//  Allocate room for the grids.
//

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

void grid::AllocateGrids() {
  /* Compute grid size. */

  Eint size = 1, i, field;
  for (Eint dim = 0; dim < GridRank; dim++)
    size *= GridDimension[dim];

  /* Allocate room and clear it. */

  for (field = 0; field < NumberOfBaryonFields; field++) {
    BaryonField[field] = new Real[size];
    for (i = 0; i < size; i++)
      BaryonField[field][i] = 0.0;
  }

  if (UseMHDCT) {
    for (field = 0; field < 3; field++) {
      MagneticField[field] = new Real[MagneticSize[field]];
      ElectricField[field] = new Real[ElectricSize[field]];
      AvgElectricField[field] = new Real[ElectricSize[field]];

      for (i = 0; i < ElectricSize[field]; i++)
        ElectricField[field][i] = 0.0;
      for (i = 0; i < MagneticSize[field]; i++)
        MagneticField[field][i] = 0.0;

      MHDParentTemp[field] = NULL;
    }

  }  // if(UseMHDCT)
}
