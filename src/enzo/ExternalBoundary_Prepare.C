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
#include "EnzoHydroConfig.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"

/* function prototypes */

void WriteListOfInts(FILE *fptr, int N, int nums[]);

// Initialize ExternalBoundary dimensions, field types, and null face-array pointers
// from TopGrid (requires friend access to class grid). When ParallelRootGridIO is TRUE,
// zeroes TopGrid->NumberOfBaryonFields after copying for the legacy root-grid handoff;
// under CT MHD, sets staggered MagneticBoundaryDims (+1 on each component's normal axis)
// and nulls MagneticBoundaryValue. Host-only metadata setup; no allocation or MPI.
int ExternalBoundary::Prepare(grid *TopGrid) {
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

  int size = 1;
  for (int i = 0; i < BoundaryRank; i++)
    size = size * TopGrid->GridDimension[i];

  for (int dim = 0; dim < BoundaryRank; dim++) {
    BoundaryDimension[dim] = TopGrid->GridDimension[dim];
    if (BoundaryDimension[dim] != 1)
      for (int field = 0; field < NumberOfBaryonFields; field++) {
        BoundaryFieldType[field] = TopGrid->FieldType[field];
        BoundaryType[field][dim][0] = NULL;
        BoundaryType[field][dim][1] = NULL;
        BoundaryValue[field][dim][0] = NULL;
        BoundaryValue[field][dim][1] = NULL;
      }
  }

  if (enzo::hydro::is_mhd_ct(HydroMethod)) {
    for (int field = 0; field < 3; field++)
      for (int dim = 0; dim < 3; dim++) {
        MagneticBoundaryDims[field][dim] = TopGrid->GridDimension[dim];

        if (field == dim)
          MagneticBoundaryDims[field][dim]++;
      }

    for (int dim = 0; dim < 3; dim++)
      for (int field = 0; field < 3; field++) {
        MagneticBoundaryValue[field][dim][0] = NULL;
        MagneticBoundaryValue[field][dim][1] = NULL;
      }
  }

  return SUCCESS;
}
