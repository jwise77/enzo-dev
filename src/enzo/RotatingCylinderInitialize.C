/***********************************************************************
/
/  Rotating Cylinder Test Problem
/
/  written by: Brian O'Shea
/  date:       February 2008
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

// Initializes the 3D rotating cylinder test problem across the root grid and optional
// static nested subgrids.
//
// Reads geometry, dimensionless spin (RotatingCylinderLambda), density contrast
// (RotatingCylinderOverdensity), radius/center (code length units), background
// density/energy (code units), and metallicity options; fills the root grid and static
// subgrids [RotatingCylinderSubgridLeft, RotatingCylinderSubgridRight] with uniform gas;
// initializes the rotating cylinder on the finest level and projects coarsening upward via
// ProjectSolutionToParentGrid; and registers uniform hydro field labels.
//
// Algorithm:
//   Step 1: Verify 3D rank and parse RotatingCylinder* / TestProblem* parameters.
//   Step 2: Initialize the root grid to uniform ambient density and total energy.
//   Step 3: Construct nested static subgrids and populate the rotating cylinder on finest.
//   Step 4: Project the solution upward through all refinement levels to TopGrid.
//   Step 5: Register uniform hydro field labels and write parameters on ROOT_PROCESSOR.
//
// Collective across all MPI ranks; parameter warnings and Outfptr output occur on rank 0.
int RotatingCylinderInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid,
                               TopGridData &MetaData) {
  if (debug) {
    enzo::print("Entering RotatingCylinderInitialize\n");
    fflush(stdout);
  }

  /* parameter declarations */

  FLOAT RotatingCylinderSubgridLeft[MAX_DIMENSION], RotatingCylinderSubgridRight[MAX_DIMENSION];
  FLOAT LeftEdge[MAX_DIMENSION], RightEdge[MAX_DIMENSION];
  FLOAT RotatingCylinderCenterPosition[MAX_DIMENSION];

  /* local declarations */

  char line[MAX_LINE_LENGTH];
  int i, dim, ret, NumberOfSubgridZones[MAX_DIMENSION], SubgridDims[MAX_DIMENSION];

  // Step 1: Verify 3D rank and set default center, ambient state, and subgrid bounds.

  if (MetaData.TopGridRank != 3) {
    ENZO_VFAIL("Cannot do RotatingCylinder in {} dimension(s)\n", MetaData.TopGridRank)
  }

  for (i = 0; i < MAX_DIMENSION; i++)
    RotatingCylinderCenterPosition[i] = 0.5;  // right in the middle of the box

  Real RotatingCylinderVelocity[3] = {0.0, 0.0, 0.0};  // gas initally at rest
  Real RotatingCylinderBField[3] = {0.0, 0.0, 0.0};    // gas initally at rest
  FLOAT RotatingCylinderRadius = 0.3;
  Real RotatingCylinderLambda = 0.05;
  Real RotatingCylinderOverdensity = 20.0;
  Real RotatingCylinderDensity = 1.0;
  Real RotatingCylinderTotalEnergy = 1.0;

  /* set no subgrids by default. */

  RotatingCylinderSubgridLeft[0] = RotatingCylinderSubgridLeft[1] = RotatingCylinderSubgridLeft[2] =
      0.0;  // start of subgrid(s)

  RotatingCylinderSubgridRight[0] = RotatingCylinderSubgridRight[1] =
      RotatingCylinderSubgridRight[2] = 0.0;  // end of subgrid(s)

  // Parse RotatingCylinder* and TestProblem* metallicity parameters from fptr.

  while (fgets(line, MAX_LINE_LENGTH, fptr) != NULL) {
    ret = 0;

    ret += enzo::read_param(line, "RotatingCylinderOverdensity", RotatingCylinderOverdensity);
    ret +=
        enzo::read_param_array(line, "RotatingCylinderSubgridLeft", RotatingCylinderSubgridLeft, 3);
    ret += enzo::read_param_array(line, "RotatingCylinderSubgridRight",
                                  RotatingCylinderSubgridRight, 3);
    ret += enzo::read_param(line, "RotatingCylinderLambda", RotatingCylinderLambda);

    ret += enzo::read_param(line, "RotatingCylinderTotalEnergy", RotatingCylinderTotalEnergy);

    ret += enzo::read_param(line, "RotatingCylinderRadius", RotatingCylinderRadius);
    ret += enzo::read_param_array(line, "RotatingCylinderCenterPosition",
                                  RotatingCylinderCenterPosition, 3);

    ret += enzo::read_param(line, "TestProblemUseMetallicityField",
                            TestProblemData.UseMetallicityField);
    ret += enzo::read_param(line, "TestProblemInitialMetallicityFraction",
                            TestProblemData.MetallicityField_Fraction);

    /* if the line is suspicious, issue a warning */

    if (ret == 0 && strstr(line, "=") &&
        (strstr(line, "RotatingCylinder") || strstr(line, "TestProblem")) && line[0] != '#' &&
        MyProcessorNumber == ROOT_PROCESSOR)
      enzo::print(stderr, "*** warning: the following parameter line was not interpreted:\n{}\n",
                  line);

  }  // end input from parameter file

  // Step 2: Initialize TopGrid to uniform background gas before subgrid refinement.
  if (TopGrid.GridData->InitializeUniformGrid(RotatingCylinderDensity, RotatingCylinderTotalEnergy,
                                              RotatingCylinderTotalEnergy, RotatingCylinderVelocity,
                                              RotatingCylinderBField) == FAIL) {
    ENZO_FAIL("Error in InitializeUniformGrid.");
  }

  // Step 3: Allocate nested static subgrids and initialize cylinder on the finest level.

  HierarchyEntry **Subgrid;
  if (MaximumRefinementLevel > 0)
    Subgrid = new HierarchyEntry *[MaximumRefinementLevel];

  /* Create new HierarchyEntries. */

  int lev;
  for (lev = 0; lev < MaximumRefinementLevel; lev++)
    Subgrid[lev] = new HierarchyEntry;

  for (lev = 0; lev < MaximumRefinementLevel; lev++) {
    for (dim = 0; dim < MetaData.TopGridRank; dim++)
      NumberOfSubgridZones[dim] =
          enzo::nint(
              (RotatingCylinderSubgridRight[dim] - RotatingCylinderSubgridLeft[dim]) /
              ((DomainRightEdge[dim] - DomainLeftEdge[dim]) / Real(MetaData.TopGridDims[dim]))) *
          int(enzo::pow(RefineBy, lev + 1));

    if (debug)
      enzo::print("RotatingCylinder:: Level[{}]: NumberOfSubgridZones[0] = {}\n", lev + 1,
                  NumberOfSubgridZones[0]);

    if (NumberOfSubgridZones[0] > 0) {
      /* fill them out */

      if (lev == 0)
        TopGrid.NextGridNextLevel = Subgrid[0];
      Subgrid[lev]->NextGridThisLevel = NULL;
      if (lev == MaximumRefinementLevel - 1)
        Subgrid[lev]->NextGridNextLevel = NULL;
      else
        Subgrid[lev]->NextGridNextLevel = Subgrid[lev + 1];
      if (lev == 0)
        Subgrid[lev]->ParentGrid = &TopGrid;
      else
        Subgrid[lev]->ParentGrid = Subgrid[lev - 1];

      /* compute the dimensions and left/right edges for the subgrid */

      for (dim = 0; dim < MetaData.TopGridRank; dim++) {
        SubgridDims[dim] = NumberOfSubgridZones[dim] + 2 * NumberOfGhostZones;
        LeftEdge[dim] = RotatingCylinderSubgridLeft[dim];
        RightEdge[dim] = RotatingCylinderSubgridRight[dim];
      }

      /* create a new subgrid and initialize it */

      Subgrid[lev]->GridData = new grid;
      Subgrid[lev]->GridData->InheritProperties(TopGrid.GridData);
      Subgrid[lev]->GridData->PrepareGrid(MetaData.TopGridRank, SubgridDims, LeftEdge, RightEdge,
                                          0);
      if (Subgrid[lev]->GridData->InitializeUniformGrid(
              RotatingCylinderDensity, RotatingCylinderTotalEnergy, RotatingCylinderTotalEnergy,
              RotatingCylinderVelocity, RotatingCylinderBField) == FAIL) {
        ENZO_FAIL("Error in InitializeUniformGrid (subgrid).");
      }

      // Initialize the rotating cylinder profile on the finest static subgrid.

      if (lev == MaximumRefinementLevel - 1)
        if (Subgrid[lev]->GridData->RotatingCylinderInitializeGrid(
                RotatingCylinderRadius, RotatingCylinderCenterPosition, RotatingCylinderLambda,
                RotatingCylinderOverdensity) == FAIL) {
          ENZO_FAIL("Error in RotatingCylinderInitialize[Sub]Grid.");
        }

    } else {
      enzo::print("RotatingCylinder: single grid start-up.\n");
    }
  }

  // Step 4: Project the initialized solution upward from finest subgrid to TopGrid.

  for (lev = MaximumRefinementLevel - 1; lev > 0; lev--)
    if (Subgrid[lev]->GridData->ProjectSolutionToParentGrid(*(Subgrid[lev - 1]->GridData)) ==
        FAIL) {
      ENZO_FAIL("Error in ProjectSolutionToParentGrid.");
    }

  /* set up the root grid */

  if (MaximumRefinementLevel > 0) {
    if (Subgrid[0]->GridData->ProjectSolutionToParentGrid(*(TopGrid.GridData)) == FAIL) {
      ENZO_FAIL("Error in ProjectSolutionToParentGrid.");
    }
  } else if (TopGrid.GridData->RotatingCylinderInitializeGrid(
                 RotatingCylinderRadius, RotatingCylinderCenterPosition, RotatingCylinderLambda,
                 RotatingCylinderOverdensity) == FAIL) {
    ENZO_FAIL("Error in RotatingCylinderInitializeGrid.");
  }

  // Step 5: Register uniform hydro field labels and write parameters on ROOT_PROCESSOR.

  enzo::init::RegisterUniformGridDataLabels(MetaData.TopGridRank);

  /* Write parameters to parameter output file */

  if (MyProcessorNumber == ROOT_PROCESSOR) {
    enzo::print(Outfptr, "RotatingCylinderOverdensity         = {:f}\n",
                RotatingCylinderOverdensity);
    enzo::print(Outfptr, "RotatingCylinderLambda         = {:f}\n", RotatingCylinderLambda);
    enzo::print(Outfptr, "RotatingCylinderTotalEnergy         = {:f}\n",
                RotatingCylinderTotalEnergy);
    enzo::print(Outfptr, "RotatingCylinderRadius         = {:f}\n", RotatingCylinderRadius);
    enzo::print(Outfptr, "RotatingCylinderCenterPosition = {:f} {:f} {:f}\n",
                RotatingCylinderCenterPosition[0], RotatingCylinderCenterPosition[1],
                RotatingCylinderCenterPosition[2]);
    enzo::print(Outfptr, "TestProblemUseMetallicityField  = {}\n",
                TestProblemData.UseMetallicityField);
    enzo::print(Outfptr, "TestProblemInitialMetallicityFraction  = {:f}\n",
                TestProblemData.MetallicityField_Fraction);

  }  //   if (MyProcessorNumber == ROOT_PROCESSOR)

  if (debug) {
    enzo::print("Exiting RotatingCylinderInitialize\n");
    fflush(stdout);
  }

  return SUCCESS;
}
