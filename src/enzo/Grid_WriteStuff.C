/***********************************************************************
/
/  GRID CLASS (WRITE OUT GRID HIERARCHY INFORMATION)
/
/  written by: Robert Harkness
/  date:       July, 2003
/
/  PURPOSE:
/
************************************************************************/

#include <string.h>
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
void my_exit(int status);

// function prototypes

void WriteListOfFloats(FILE *fptr, int N, FLOAT floats[]);
void WriteListOfInts(FILE *fptr, int N, int nums[]);

// Serializes grid hierarchy metadata (dimensions, edges, full-precision Time, baryon field
// types/filenames, PPM parameters, particle count/filename, and GravityBoundaryType) to the
// open hierarchy file fptr. Pads GridDimension/Start/End for inactive axes [GridRank..2] on
// all ranks; only ROOT_PROCESSOR writes text output (using this->name; base_name and grid_id
// are unused signature parameters).
int grid::WriteStuff(FILE *fptr, char *base_name, int grid_id) {
  int dim;

  /* make sure quantities defined at least for 3d */

  for (dim = GridRank; dim < 3; dim++) {
    GridDimension[dim] = 1;
    GridStartIndex[dim] = 0;
    GridEndIndex[dim] = 0;
  }

  /* 1) Save general grid class data */

  if (MyProcessorNumber == ROOT_PROCESSOR) {
    enzo::print(fptr, "GridRank          = {}\n", GridRank);

    enzo::print(fptr, "GridDimension     = ");
    WriteListOfInts(fptr, GridRank, GridDimension);

    enzo::print(fptr, "GridStartIndex    = ");
    WriteListOfInts(fptr, GridRank, GridStartIndex);

    enzo::print(fptr, "GridEndIndex      = ");
    WriteListOfInts(fptr, GridRank, GridEndIndex);

    enzo::print(fptr, "GridLeftEdge      = ");
    WriteListOfFloats(fptr, GridRank, GridLeftEdge);

    enzo::print(fptr, "GridRightEdge     = ");
    WriteListOfFloats(fptr, GridRank, GridRightEdge);

    enzo::print(fptr, "Time              = {}\n", enzo::full_prec(Time));

    enzo::print(fptr, "SubgridsAreStatic = {}\n", SubgridsAreStatic);

    enzo::print(fptr, "NumberOfBaryonFields = {}\n", NumberOfBaryonFields);
  }

  if (NumberOfBaryonFields > 0) {
    if (MyProcessorNumber == ROOT_PROCESSOR) {
      enzo::print(fptr, "FieldType = ");

      WriteListOfInts(fptr, NumberOfBaryonFields, FieldType);

      enzo::print(fptr, "BaryonFileName = {}\n", name);

      enzo::print(fptr, "CourantSafetyNumber    = {:f}\n", CourantSafetyNumber);
      enzo::print(fptr, "PPMFlatteningParameter = {}\n", PPMFlatteningParameter);
      enzo::print(fptr, "PPMDiffusionParameter  = {}\n", PPMDiffusionParameter);
      enzo::print(fptr, "PPMSteepeningParameter = {}\n", PPMSteepeningParameter);
    }

  }  // end: if (NumberOfBaryonFields > 0)

  /* 3) Save particle quantities. */

  if (MyProcessorNumber == ROOT_PROCESSOR)
    enzo::print(fptr, "NumberOfParticles   = {}\n", NumberOfParticles);

  if (NumberOfParticles > 0) {
    if (MyProcessorNumber == ROOT_PROCESSOR)
      enzo::print(fptr, "ParticleFileName = {}\n", name);  // must be same as above

  }  // end: if (NumberOfParticles > 0)

  /* 4) Save Gravity info. */

  if (MyProcessorNumber == ROOT_PROCESSOR)
    if (SelfGravity)
      enzo::print(fptr, "GravityBoundaryType = {}\n", GravityBoundaryType);

  return SUCCESS;
}
