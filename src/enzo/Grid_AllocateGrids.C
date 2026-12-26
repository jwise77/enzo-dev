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
#include "EnzoHydroConfig.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"

// Allocate the grid's 128-byte-aligned contiguous baryon slab (and the staggered
// face-centered MHD CT magnetic slab when UseMHDCT is active), zero-initialized,
// after GridRank, GridDimension, and NumberOfBaryonFields have been configured.
void grid::AllocateGrids() {
  /* Compute grid size. */

  int size = 1;
  for (int dim = 0; dim < GridRank; dim++)
    size *= GridDimension[dim];

  /* Allocate contiguous 128-byte-padded baryon slab and zero-initialize it. */

  this->AllocateBaryonSlab(NumberOfBaryonFields, size, true);

  if (enzo::hydro::is_mhd_ct(HydroMethod)) {
    this->AllocateMHDSlab(true);
    for (int field = 0; field < 3; field++) {
      MHDParentTemp[field] = NULL;
    }

  }  // if(UseMHDCT)
}
