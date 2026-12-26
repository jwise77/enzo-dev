/***********************************************************************
/
/  INITIALIZE A GRAVITY TEST
/
/  written by: Greg Bryan
/  date:       April, 1995
/  modified1:
/
/  PURPOSE:
/    We set up a system in which there is one grid point with mass in order
/     to see the resulting acceleration field.  If finer grids are specified,
/     the mass is one grid on the subgrid as well.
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
#include "TopGridData.h"
#include "EnzoProblemInitHelpers.h"

// Problem initializer for the point-mass gravity solver test (TestGravity). Places a
// central mass (TestGravityDensity in code units, or TestGravityNumberOfParticles particles)
// on TopGrid and an optional static level-1 subgrid [TestGravitySubgridLeft,
// TestGravitySubgridRight]^rank with density scaled by RefineBy^TopGridRank, then registers
// basic hydro labels. Executed redundantly on all MPI ranks (root-only Outfptr); CPU-only.
int TestGravityInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid,
                          TopGridData &MetaData) {
  /* declarations */

  char line[MAX_LINE_LENGTH];
  int dim, ret;
  int NumberOfSubgridZones[MAX_DIMENSION] = {0}, SubgridDims[MAX_DIMENSION];
  FLOAT LeftEdge[MAX_DIMENSION], RightEdge[MAX_DIMENSION];

  /* Error check. */

  if (!SelfGravity)
    enzo::print(stderr, "TestGravity: gravity is off!?!");

  /* set default parameters */

  Real TestGravityDensity = 1.0;         // density of central peak
  FLOAT TestGravitySubgridLeft = 0.0;    // start of subgrid
  FLOAT TestGravitySubgridRight = 0.0;   // end of subgrid
  int TestGravityNumberOfParticles = 0;  // number of test particles
  int TestGravityUseBaryons = FALSE;

  /* read input from file */

  while (fgets(line, MAX_LINE_LENGTH, fptr) != NULL) {
    ret = 0;

    /* read parameters */

    ret += enzo::read_param(line, "TestGravityDensity", TestGravityDensity);
    ret += enzo::read_param(line, "TestGravitySubgridLeft", TestGravitySubgridLeft);
    ret += enzo::read_param(line, "TestGravitySubgridRight", TestGravitySubgridRight);
    ret += enzo::read_param(line, "TestGravityNumberOfParticles", TestGravityNumberOfParticles);
    ret += enzo::read_param(line, "TestGravityUseBaryons", TestGravityUseBaryons);

    /* if the line is suspicious, issue a warning */

    if (ret == 0 && strstr(line, "=") && strstr(line, "TestGravity") && line[0] != '#')
      enzo::print(stderr, "warning: the following parameter line was not interpreted:\n{}\n", line);

  }  // end input from parameter file

  /* set up grid */

  if (TopGrid.GridData->TestGravityInitializeGrid(TestGravityDensity, TestGravityNumberOfParticles,
                                                  TestGravityUseBaryons) == FAIL) {
    ENZO_FAIL("Error in TestGravityInitializeGrid.\n");
  }

  /* If requested, create a subgrid */

  for (dim = 0; dim < MetaData.TopGridRank; dim++)
    NumberOfSubgridZones[dim] = enzo::nint((TestGravitySubgridRight - TestGravitySubgridLeft) /
                                           ((DomainRightEdge[dim] - DomainLeftEdge[dim]) /
                                            FLOAT(MetaData.TopGridDims[dim]))) *
                                RefineBy;

  if (NumberOfSubgridZones[0] > 0) {
    /* create a new HierarchyEntry, attach to the top grid and fill it out */

    HierarchyEntry *Subgrid = new HierarchyEntry;
    TopGrid.NextGridNextLevel = Subgrid;
    Subgrid->NextGridNextLevel = NULL;
    Subgrid->NextGridThisLevel = NULL;
    Subgrid->ParentGrid = &TopGrid;

    /* compute the dimensions and left/right edges for the subgrid */

    for (dim = 0; dim < MetaData.TopGridRank; dim++) {
      SubgridDims[dim] = NumberOfSubgridZones[dim] + 2 * NumberOfGhostZones;
      LeftEdge[dim] = TestGravitySubgridLeft;
      RightEdge[dim] = TestGravitySubgridRight;
    }

    /* create a new subgrid and initialize it */

    Subgrid->GridData = new grid;
    Subgrid->GridData->InheritProperties(TopGrid.GridData);
    Subgrid->GridData->PrepareGrid(MetaData.TopGridRank, SubgridDims, LeftEdge, RightEdge, 0);
    if (Subgrid->GridData->TestGravityInitializeGrid(
            TestGravityDensity * enzo::pow(Real(RefineBy), MetaData.TopGridRank), 0,
            TestGravityUseBaryons) == FAIL) {
      ENZO_FAIL("Error in TestGravityInitializeGrid.\n");
    }

    /* Generate a static refine region. */

    StaticRefineRegionLevel[0] = 0;
    for (dim = 0; dim < MetaData.TopGridRank; dim++) {
      StaticRefineRegionLeftEdge[0][dim] = TestGravitySubgridLeft;
      StaticRefineRegionRightEdge[0][dim] = TestGravitySubgridRight;
    }
  }

  /* set up field names and units */

  enzo::init::RegisterGlobalFieldSchema(
      enzo::init::BuildBasicHydroFieldSchema(MetaData.TopGridRank, DualEnergyFormalism != 0),
      false);

  /* Write parameters to parameter output file */

  if (MyProcessorNumber == ROOT_PROCESSOR) {
    enzo::print(Outfptr, "TestGravityDensity           = {:f}\n", TestGravityDensity);
    enzo::print(Outfptr, "TestGravitySubgridLeft       = {}\n",
                enzo::full_prec(TestGravitySubgridLeft));
    enzo::print(Outfptr, "TestGravitySubgridRight      = {}\n",
                enzo::full_prec(TestGravitySubgridRight));
    enzo::print(Outfptr, "TestGravityNumberOfParticles = {}\n", TestGravityNumberOfParticles);
    enzo::print(Outfptr, "TestGravityUseBaryons        = {}\n\n", TestGravityUseBaryons);
  }

  return SUCCESS;
}
