/***********************************************************************
/
/  INITIALIZE A GRAVITY TEST
/
/  written by: Greg Bryan
/  date:       September, 1995
/  modified1:
/
/  PURPOSE:
/    Set up a spherical mass distribution to test the gravity solver.
/
/  RETURNS: SUCCESS or FAIL
/
************************************************************************/

// This routine intializes a new simulation based on the parameter file.
//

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
#include "Hierarchy.h"
#include "LevelHierarchy.h"
#include "TopGridData.h"
#include "EnzoProblemInitHelpers.h"
#define DEFINE_STORAGE
#include "TestGravitySphereGlobalData.h"
#undef DEFINE_STORAGE

void WriteListOfFloats(FILE *fptr, int N, FLOAT floats[]);

// Problem initializer for the spherical mass distribution gravity test (TestGravitySphere).
//
// Physics & discretization: Sets up a sphere of radius TestGravitySphereRadius centered at
// TestGravitySphereCenter (default domain midpoint) with interior density
// TestGravitySphereInteriorDensity, exterior density TestGravitySphereExteriorDensity, and
// radial profile selector TestGravitySphereType in dimensionless code units; sets default
// refinement mass thresholds via SetDefaultMinMassForRefinement.
//
// Algorithm steps:
//   Step 1: Verify self-gravity, set defaults, and parse TestGravitySphere* parameters.
//   Step 2: Populate TopGrid, compute refinement mass, and build AMR or level-1 subgrid.
//   Step 3: Register hydro/potential field schema and echo parameters on root.
//
// MPI / OpenMP / GPU: Executed redundantly on all MPI ranks so TestGravitySphereGlobalData,
// initial AMR grids, and field schemas stay rank-consistent; only ROOT_PROCESSOR logs output.
int TestGravitySphereInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid,
                                TopGridData &MetaData) {
  /* declarations */

  char line[MAX_LINE_LENGTH];
  int dim, ret;
  int NumberOfSubgridZones[MAX_DIMENSION] = {0}, SubgridDims[MAX_DIMENSION];
  FLOAT LeftEdge[MAX_DIMENSION], RightEdge[MAX_DIMENSION];

  // Step 1: Verify self-gravity is active, set defaults, and parse sphere parameters.

  if (!SelfGravity)
    enzo::print(stderr, "TestGravitySphere: gravity is off!?!");

  /* set default parameters */

  TestGravitySphereInteriorDensity = 1.0;          // density inside sphere
  TestGravitySphereExteriorDensity = tiny_number;  // outside sphere
  TestGravitySphereRadius = 0.1;
  TestGravitySphereType = 0;                  // uniform density
  FLOAT TestGravitySphereSubgridLeft = 0.0;   // start of subgrid
  FLOAT TestGravitySphereSubgridRight = 0.0;  // end of subgrid
  int TestGravitySphereUseBaryons = TRUE;
  int TestGravitySphereRefineAtStart = FALSE;
  FLOAT TestGravitySphereCenter[MAX_DIMENSION];
  for (dim = 0; dim < MAX_DIMENSION; dim++)
    TestGravitySphereCenter[dim] = 0.5 * (DomainLeftEdge[dim] + DomainRightEdge[dim]);

  /* read input from file */

  while (fgets(line, MAX_LINE_LENGTH, fptr) != NULL) {
    ret = 0;

    /* read parameters */

    ret += enzo::read_param(line, "TestGravitySphereInteriorDensity",
                            TestGravitySphereInteriorDensity);
    ret += enzo::read_param(line, "TestGravitySphereExteriorDensity",
                            TestGravitySphereExteriorDensity);
    ret += enzo::read_param(line, "TestGravitySphereRadius", TestGravitySphereRadius);
    ret += enzo::read_param(line, "TestGravitySphereType", TestGravitySphereType);
    ret += enzo::read_param(line, "TestGravitySphereSubgridLeft", TestGravitySphereSubgridLeft);
    ret += enzo::read_param(line, "TestGravitySphereSubgridRight", TestGravitySphereSubgridRight);
    ret += enzo::read_param(line, "TestGravitySphereUseBaryons", TestGravitySphereUseBaryons);
    ret += enzo::read_param(line, "TestGravitySphereRefineAtStart", TestGravitySphereRefineAtStart);
    ret += enzo::read_param_array(line, "TestGravitySphereCenter", TestGravitySphereCenter, 3);

    /* if the line is suspicious, issue a warning */

    if (ret == 0 && strstr(line, "=") && strstr(line, "TestGravitySphere") && line[0] != '#')
      enzo::print(stderr, "warning: the following parameter line was not interpreted:\n{}\n", line);

  }  // end input from parameter file

  // Step 2: Populate TopGrid, compute refinement mass, and build optional AMR/subgrid.

  if (TopGrid.GridData->TestGravitySphereInitializeGrid(
          TestGravitySphereInteriorDensity, TestGravitySphereExteriorDensity,
          TestGravitySphereRadius, TestGravitySphereType, TestGravitySphereUseBaryons,
          TestGravitySphereCenter) == FAIL) {
    ENZO_FAIL("Error in TestGravitySphereInitializeGrid.");
  }

  /* Convert minimum initial overdensity for refinement to mass
     (unless MinimumMass itself was actually set). */

  enzo::init::SetDefaultMinMassForRefinement(MetaData);

  /* If requested, refine the grid to the desired level. */

  if (TestGravitySphereRefineAtStart) {
    if (enzo::init::RefineHierarchyAtStart(
            MetaData, TopGrid, [&](grid *subgrid, int /*child_level*/) {
              if (subgrid->TestGravitySphereInitializeGrid(
                      TestGravitySphereInteriorDensity, TestGravitySphereExteriorDensity,
                      TestGravitySphereRadius, TestGravitySphereType, TestGravitySphereUseBaryons,
                      TestGravitySphereCenter) == FAIL) {
                ENZO_FAIL("Error in TestGravitySphereInitializeGrid.");
              }
              return SUCCESS;
            }) == FAIL) {
      ENZO_FAIL("Error in RefineHierarchyAtStart.");
    }
  }  // end: if (TestGravitySphereRefineAtStart)

  /* If requested, create a subgrid */

  for (dim = 0; dim < MetaData.TopGridRank; dim++)
    NumberOfSubgridZones[dim] =
        enzo::nint(
            (TestGravitySphereSubgridRight - TestGravitySphereSubgridLeft) /
            ((DomainRightEdge[dim] - DomainLeftEdge[dim]) / FLOAT(MetaData.TopGridDims[dim]))) *
        RefineBy;

  if (NumberOfSubgridZones[0] > 0) {
    /* Error check */

    if (TestGravitySphereRefineAtStart) {
      ENZO_FAIL("Cannot RefineAtStart AND create subgrid.");
    }

    /* create a new HierarchyEntry, attach to the top grid and fill it out */

    HierarchyEntry *Subgrid = new HierarchyEntry;
    TopGrid.NextGridNextLevel = Subgrid;
    Subgrid->NextGridNextLevel = NULL;
    Subgrid->NextGridThisLevel = NULL;
    Subgrid->ParentGrid = &TopGrid;

    /* compute the dimensions and left/right edges for the subgrid */

    for (dim = 0; dim < MetaData.TopGridRank; dim++) {
      SubgridDims[dim] = NumberOfSubgridZones[dim] + 2 * NumberOfGhostZones;
      LeftEdge[dim] = TestGravitySphereSubgridLeft;
      RightEdge[dim] = TestGravitySphereSubgridRight;
    }

    /* create a new subgrid and initialize it */

    Subgrid->GridData = new grid;
    Subgrid->GridData->InheritProperties(TopGrid.GridData);
    Subgrid->GridData->PrepareGrid(MetaData.TopGridRank, SubgridDims, LeftEdge, RightEdge, 0);
    if (Subgrid->GridData->TestGravitySphereInitializeGrid(
            TestGravitySphereInteriorDensity, TestGravitySphereExteriorDensity,
            TestGravitySphereRadius, TestGravitySphereType, TestGravitySphereUseBaryons,
            TestGravitySphereCenter) == FAIL) {
      ENZO_FAIL("Error in TestGravitySphereInitializeGrid.");
    }
  }

  // Step 3: Register hydro/potential field schema and echo parameters on root.

  enzo::init::RegisterGlobalFieldSchema(
      enzo::init::BuildBasicHydroFieldSchema(MetaData.TopGridRank, DualEnergyFormalism != 0,
                                             WritePotential != 0, "Grav_Potential"),
      false);

  /* Write parameters to parameter output file */

  if (MyProcessorNumber == ROOT_PROCESSOR) {
    enzo::print(Outfptr, "TestGravitySphereInteriorDensity   = {:f}\n",
                TestGravitySphereInteriorDensity);
    enzo::print(Outfptr, "TestGravitySphereExteriorDensity   = {:f}\n",
                TestGravitySphereExteriorDensity);
    enzo::print(Outfptr, "TestGravitySphereRadius            = {:f}\n", TestGravitySphereRadius);
    enzo::print(Outfptr, "TestGravitySphereType              = {}\n", TestGravitySphereType);
    enzo::print(Outfptr, "TestGravitySphereSubgridLeft       = {}\n",
                enzo::full_prec(TestGravitySphereSubgridLeft));
    enzo::print(Outfptr, "TestGravitySphereSubgridRight      = {}\n",
                enzo::full_prec(TestGravitySphereSubgridRight));
    enzo::print(Outfptr, "TestGravitySphereUseBaryons        = {}\n", TestGravitySphereUseBaryons);
    enzo::print(Outfptr, "TestGravitySphereRefineAtStart     = {}\n",
                TestGravitySphereRefineAtStart);
    enzo::print(Outfptr, "TestGravitySphereCenter            = ");
    WriteListOfFloats(Outfptr, MetaData.TopGridRank, TestGravitySphereCenter);
  }

  return SUCCESS;
}
