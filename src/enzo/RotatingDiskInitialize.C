/***********************************************************************
/
/  Rotating Disk Test Problem
/
/  written by:  Elizabeth Tasker
/  date:        May 2012
/  modified1:  
/
/  PURPOSE: sets up a simple galaxy disk in an NFW profile
/
/  RETURNS: SUCCESS or FAIL
/
************************************************************************/
#ifdef USE_MPI
#include "mpi.h"
#endif /* USE_MPI */
#include <string.h>
#include <stdio.h>
#include <math.h>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "EnzoParamIO.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "LevelHierarchy.h"
#include "Hierarchy.h"
#include "TopGridData.h"
#include "EnzoProblemInitHelpers.h"
#include "phys_constants.h"

void WriteListOfFloats(FILE *fptr, int N, FLOAT floats[]);

// Initializes an exponential galaxy disk embedded in an NFW dark-matter halo. Parses
// disk/halo parameters (ScaleRadius, ScaleHeight, OuterRadius [pc]; CentralDensity
// [Msun/pc^3]; TotalDMMass [Msun]; Temperature [K]; dimensionless DMConcentration and
// RefineAtStart), populates TopGrid and optional AMR levels via RefineHierarchyAtStart,
// registers the hydro schema, writes parameters on rank 0, and broadcasts the resulting
// PointSourceGravity* halo globals from ROOT_PROCESSOR to all MPI ranks.
int RotatingDiskInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid,
                           TopGridData &MetaData) {
  /* local declarations */

  char line[MAX_LINE_LENGTH];
  int ret;

  Real RotatingDiskScaleRadius = 2265.0;   // [pc]
  Real RotatingDiskScaleHeight = 100.0;    // [pc]
  Real RotatingDiskOuterRadius = 12e3;     // [pc]
  Real RotatingDiskCentralDensity = 0.67;  // [Msun/pc3]
  Real RotatingDiskTemperature = 1e4;      // [K]
  Real RotatingDiskTotalDMMass = 1e11;     // [Msun]
  Real RotatingDiskDMConcentration = 10.0;
  int RotatingDiskRefineAtStart = 1;

  /* read input from file */

  while (fgets(line, MAX_LINE_LENGTH, fptr) != NULL) {
    ret = 0;

    ret += enzo::read_param(line, "RotatingDiskScaleRadius", RotatingDiskScaleRadius);
    ret += enzo::read_param(line, "RotatingDiskScaleHeight", RotatingDiskScaleHeight);
    ret += enzo::read_param(line, "RotatingDiskOuterRadius", RotatingDiskOuterRadius);
    ret += enzo::read_param(line, "RotatingDiskCentralDensity", RotatingDiskCentralDensity);
    ret += enzo::read_param(line, "RotatingDiskDMConcentration", RotatingDiskDMConcentration);
    ret += enzo::read_param(line, "RotatingDiskTotalDMMass", RotatingDiskTotalDMMass);
    ret += enzo::read_param(line, "RotatingDiskTemperature", RotatingDiskTemperature);
    ret += enzo::read_param(line, "RotatingDiskRefineAtStart", RotatingDiskRefineAtStart);

    /* if the line is suspicious, issue a warning */
    if (ret == 0 && strstr(line, "=") && strstr(line, "RotatingDisk") && line[0] != '#')
      enzo::print(stderr, "warning: the following parameter line was not interpreted:\n{}\n", line);

  }  // end input from parameter file

  // Initialize the top (root) grid with a uniform gas
  if (TopGrid.GridData->RotatingDiskInitializeGrid(
          RotatingDiskScaleRadius, RotatingDiskScaleHeight, RotatingDiskTemperature,
          RotatingDiskDMConcentration, RotatingDiskTotalDMMass, RotatingDiskCentralDensity,
          RotatingDiskOuterRadius) == FAIL) {
    ENZO_FAIL("Error in root grid initialise.");
  }

  // Set up initial AMR levels

  if (RotatingDiskRefineAtStart) {
    if (enzo::init::RefineHierarchyAtStart(
            MetaData, TopGrid, [&](grid *subgrid, int /*child_level*/) {
              if (subgrid->RotatingDiskInitializeGrid(
                      RotatingDiskScaleRadius, RotatingDiskScaleHeight, RotatingDiskTemperature,
                      RotatingDiskDMConcentration, RotatingDiskTotalDMMass,
                      RotatingDiskCentralDensity, RotatingDiskOuterRadius) == FAIL) {
                ENZO_FAIL("Error in RotatingDiskInitializeGrid [subgrid]");
              }
              return SUCCESS;
            }) == FAIL) {
      ENZO_FAIL("Error in RefineHierarchyAtStart.");
    }
  }  // end: if (RotatingDiskRefineAtStart)

  /* set up field names and units */

  enzo::init::RegisterGlobalFieldSchema(
      enzo::init::BuildBasicHydroFieldSchema(MetaData.TopGridRank, DualEnergyFormalism != 0),
      false);

  /* Write parameters to parameter output file */

  if (MyProcessorNumber == ROOT_PROCESSOR) {
    enzo::print(Outfptr, "RotatingDiskRefineAtStart      = {}\n", RotatingDiskRefineAtStart);
    enzo::print(Outfptr, "RotatingDiskScaleRadius        = {:f}\n", RotatingDiskScaleRadius);
    enzo::print(Outfptr, "RotatingDiskScaleHeight        = {:f}\n", RotatingDiskScaleHeight);
    enzo::print(Outfptr, "RotatingDiskCentralDensity     = {:f}\n", RotatingDiskCentralDensity);
    enzo::print(Outfptr, "RotatingDiskDMConcentration    = {:f}\n", RotatingDiskDMConcentration);
    enzo::print(Outfptr, "RotatingDiskTotalDMMass        = {:f}\n", RotatingDiskTotalDMMass);
    enzo::print(Outfptr, "RotatingDiskTemperature        = {:f}\n", RotatingDiskTemperature);
    enzo::print(Outfptr, "RotatingDiskOuterRadius        = {:f}\n", RotatingDiskOuterRadius);
  }

#ifdef USE_MPI

  /* In Grid_RotatingDiskInitializeGrid.C, we set the values of these two global variables,
     PointSourceGravityConstant and PointSourceGravityCoreRadius. When running in parallel, these
     values need to be shares with all processors. */

  MPI_Barrier(MPI_COMM_WORLD);
  MPI_Datatype DataType = enzo::mpi_type<Real>();
  MPI_Bcast(&PointSourceGravityConstant, 1, DataType, ROOT_PROCESSOR, MPI_COMM_WORLD);
  MPI_Bcast(&PointSourceGravityCoreRadius, 1, DataType, ROOT_PROCESSOR, MPI_COMM_WORLD);
  MPI_Bcast(&PointSourceGravityPosition, 1, DataType, ROOT_PROCESSOR, MPI_COMM_WORLD);

#endif

  return SUCCESS;
}
