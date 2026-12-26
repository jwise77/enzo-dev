/***********************************************************************
/
/  INITIALIZE A SHOCK IN A BOX
/
/  written by: Greg Bryan
/  date:       November, 1994
/  modified1:
/
/  PURPOSE:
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

// Problem initializer for the planar 1D Rankine-Hugoniot shock tube / nearly stationary
// shock-in-a-box test (ShockInABox).
//
// Physics & discretization: Initializes an ideal-gas discontinuity (adiabatic index Gamma,
// default Mach number m = 2) with pre-shock state 0 (d1, p1, v1) and post-shock state 1
// (d2, p2, v2) satisfying the Rankine-Hugoniot jump relations, shifted by
// shockspeed = 0.9 * c1 * m into a slowly drifting frame in dimensionless code units.
//
// Algorithm steps:
//   Step 1: Compute default Rankine-Hugoniot states and parse ShockInABox* parameters.
//   Step 2: Validate axis 0 and initialize TopGrid plus an optional level-1 static subgrid.
//   Step 3: Register field schema, set inflow/outflow/reflecting BCs, and log on root.
//
// MPI / OpenMP / GPU: Executed redundantly on all MPI ranks for identical grids, subgrid,
// field schema, and Exterior BCs; only ROOT_PROCESSOR writes to Outfptr. CPU-only setup.
int ShockInABoxInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid, TopGridData &MetaData,
                          ExternalBoundary &Exterior) {
  /* declarations */

  char line[MAX_LINE_LENGTH];
  int dim, ret, NumberOfSubgridZones[MAX_DIMENSION] = {0}, SubgridDims[MAX_DIMENSION],
                ShockInABoxDirection;
  Real ShockInABoxDensity[2], ShockInABoxPressure[2], ShockInABoxVelocity[2];
  FLOAT LeftEdge[MAX_DIMENSION], RightEdge[MAX_DIMENSION];

  // Step 1: Compute default Rankine-Hugoniot states (code units) and parse parameters.

  FLOAT ShockInABoxBoundary = 0.5;  //

  Real d1 = 1, v1 = 0, m = 2, p1 = 1, d2, p2, v2, c1, shockspeed = 0;

  d2 = d1 * ((Gamma + 1) * m * m) / ((Gamma - 1) * m * m + 2);
  p2 = p1 * (2.0 * Gamma * m * m - (Gamma - 1)) / (Gamma + 1);
  c1 = sqrt(Gamma * p1 / d1);
  v2 = m * c1 * (1 - d1 / d2);

  shockspeed = 0.9 * c1 * m;

  ShockInABoxDirection = 0;
  ShockInABoxDensity[0] = d1;
  ShockInABoxVelocity[0] = shockspeed - v1;
  ShockInABoxPressure[0] = p1;

  ShockInABoxDensity[1] = d2;
  ShockInABoxPressure[1] = p2;
  ShockInABoxVelocity[1] = shockspeed - v2;

  FLOAT ShockInABoxSubgridLeft = 0.0;
  FLOAT ShockInABoxSubgridRight = 0.0;

  /* read input from file */

  while (fgets(line, MAX_LINE_LENGTH, fptr) != NULL) {
    ret = 0;

    /* read parameters */

    ret += enzo::read_param(line, "ShockInABoxBoundary", ShockInABoxBoundary);

    ret += enzo::read_param(line, "ShockInABoxLeftDensity", ShockInABoxDensity[0]);
    ret += enzo::read_param(line, "ShockInABoxLeftPressure", ShockInABoxPressure[0]);
    ret += enzo::read_param(line, "ShockInABoxLeftVelocity", ShockInABoxVelocity[0]);

    ret += enzo::read_param(line, "ShockInABoxRightDensity", ShockInABoxDensity[1]);
    ret += enzo::read_param(line, "ShockInABoxRightPressure", ShockInABoxPressure[1]);
    ret += enzo::read_param(line, "ShockInABoxRightVelocity", ShockInABoxVelocity[1]);

    ret += enzo::read_param(line, "ShockInABoxSubgridLeft", ShockInABoxSubgridLeft);
    ret += enzo::read_param(line, "ShockInABoxSubgridRight", ShockInABoxSubgridRight);

    /* if the line is suspicious, issue a warning */

    if (ret == 0 && strstr(line, "=") && strstr(line, "ShockInABox"))
      enzo::print(stderr,
                  "ShockInABox warning: the following parameter line was not interpreted:\n{}\n",
                  line);
  }

  // Step 2: Populate TopGrid and optional level-1 static subgrid along axis 0.

  if (ShockInABoxDirection != 0)
    ENZO_FAIL("Only ShockInABoxDirection=0 supported at the moment!");

  if (TopGrid.GridData->HydroShockTubesInitializeGrid(
          ShockInABoxBoundary, ShockInABoxDensity[0], ShockInABoxDensity[1], ShockInABoxVelocity[0],
          ShockInABoxVelocity[1], 0.0, 0.0, 0.0, 0.0, ShockInABoxPressure[0],
          ShockInABoxPressure[1]) == FAIL) {
    ENZO_FAIL("Error in HydroShockTubesInitializeGrid (called from ShockInABoxInitialize).\n");
  }

  /* If requested, create a subgrid */

  for (dim = 0; dim < MetaData.TopGridRank; dim++)
    NumberOfSubgridZones[dim] = enzo::nint((ShockInABoxSubgridRight - ShockInABoxSubgridLeft) /
                                           ((DomainRightEdge[dim] - DomainLeftEdge[dim]) /
                                            Real(MetaData.TopGridDims[dim]))) *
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
      LeftEdge[dim] = ShockInABoxSubgridLeft;
      RightEdge[dim] = ShockInABoxSubgridRight;
    }

    /* create a new subgrid and initialize it */

    Subgrid->GridData = new grid;
    Subgrid->GridData->InheritProperties(TopGrid.GridData);
    Subgrid->GridData->PrepareGrid(MetaData.TopGridRank, SubgridDims, LeftEdge, RightEdge, 0);
    if (Subgrid->GridData->HydroShockTubesInitializeGrid(
            ShockInABoxBoundary, ShockInABoxDensity[0], ShockInABoxDensity[1],
            ShockInABoxVelocity[0], ShockInABoxVelocity[1], 0.0, 0.0, 0.0, 0.0,
            ShockInABoxPressure[0], ShockInABoxPressure[1]) == FAIL) {
      ENZO_FAIL("Error in HydroShockTubesInitializeGrid (called from ShockInABoxInitialize).\n");
    }
  }

  // Step 3: Register field schema, configure Exterior boundaries, and echo parameters.
  const enzo::init::FieldSchema schema =
      enzo::init::BuildHydroShockTubesFieldSchema(TopGrid.GridData->GetGridRank());
  enzo::init::RegisterGlobalFieldSchema(schema, false);
  const int labelCounter = schema.count();
  const int DensNum = schema.find_or_zero(Density);
  const int Vel1Num = schema.find_or_zero(Velocity1);
  const int TENum = schema.find_or_zero(TotalEnergy);

  /* Initialize the exterior. */

  Exterior.Prepare(TopGrid.GridData);

  Real InflowValue[MAX_NUMBER_OF_BARYON_FIELDS], Dummy[MAX_NUMBER_OF_BARYON_FIELDS];
  for (int j = 0; j < labelCounter; j++) {
    InflowValue[j] = 0.0;
    Dummy[j] = 0.0;
  }
  InflowValue[DensNum] = ShockInABoxDensity[0];
  InflowValue[Vel1Num] = ShockInABoxVelocity[0];
  // Zeus_Hydro (HydroMethod == 2) stores specific internal energy only in TotalEnergy.
  if (HydroMethod == 2)
    InflowValue[TENum] = ShockInABoxPressure[0] / (Gamma - 1.0) / ShockInABoxDensity[0];
  else
    InflowValue[TENum] = ShockInABoxPressure[0] / (Gamma - 1.0) / ShockInABoxDensity[0] +
                         0.5 * enzo::pow(ShockInABoxVelocity[0], 2);

  if (Exterior.InitializeExternalBoundaryFace(0, inflow, outflow, InflowValue, Dummy) == FAIL) {
    ENZO_FAIL("Error in InitializeExternalBoundaryFace.\n");
  }

  if (MetaData.TopGridRank > 1)
    Exterior.InitializeExternalBoundaryFace(1, reflecting, reflecting, Dummy, Dummy);
  if (MetaData.TopGridRank > 2)
    Exterior.InitializeExternalBoundaryFace(2, reflecting, reflecting, Dummy, Dummy);

  /* Write parameters to parameter output file */

  if (MyProcessorNumber == ROOT_PROCESSOR) {
    enzo::print(Outfptr, "ShockInABoxDirection     = {}\n", ShockInABoxDirection);
    enzo::print(Outfptr, "ShockInABoxBoundary      = {}\n\n", enzo::full_prec(ShockInABoxBoundary));

    enzo::print(Outfptr, "ShockInABoxLeftDensity   = {:e}\n", ShockInABoxDensity[0]);
    enzo::print(Outfptr, "ShockInABoxLeftPressure  = {:e}\n", ShockInABoxPressure[0]);
    enzo::print(Outfptr, "ShockInABoxLeftVelocity  = {:e}\n\n", ShockInABoxVelocity[0]);

    enzo::print(Outfptr, "ShockInABoxRightDensity  = {:e}\n", ShockInABoxDensity[1]);
    enzo::print(Outfptr, "ShockInABoxRightPressure = {:e}\n", ShockInABoxPressure[1]);
    enzo::print(Outfptr, "ShockInABoxRightVelocity = {:e}\n\n", ShockInABoxVelocity[1]);
  }

  return SUCCESS;
}
