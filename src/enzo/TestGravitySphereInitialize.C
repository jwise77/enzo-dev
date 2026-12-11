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
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "Hierarchy.h"
#include "LevelHierarchy.h"
#include "TopGridData.h"
#define DEFINE_STORAGE
#include "TestGravitySphereGlobalData.h"
#undef DEFINE_STORAGE
 
 
void AddLevel(LevelHierarchyEntry *Array[], HierarchyEntry *Grid, Eint level);
Eint RebuildHierarchy(TopGridData *MetaData,
		     LevelHierarchyEntry *LevelArray[], Eint level);
void WriteListOfFloats(FILE *fptr, Eint N, FLOAT floats[]);
 
Eint TestGravitySphereInitialize(FILE *fptr, FILE *Outfptr,
				HierarchyEntry &TopGrid, TopGridData &MetaData)
{
  const char *DensName = "Density";
  const char *TEName   = "TotalEnergy";
  const char *GEName   = "GasEnergy";
  const char *Vel1Name = "x-velocity";
  const char *Vel2Name = "y-velocity";
  const char *Vel3Name = "z-velocity";
  const char *GPotName  = "Grav_Potential";
 
  /* declarations */
 
  char  line[MAX_LINE_LENGTH];
  Eint   dim, ret, level;
  Eint   NumberOfSubgridZones[MAX_DIMENSION] = {0}, SubgridDims[MAX_DIMENSION];
  FLOAT LeftEdge[MAX_DIMENSION], RightEdge[MAX_DIMENSION];
 
  /* Error check. */
 
  if (!SelfGravity)
    enzo::print(stderr, "TestGravitySphere: gravity is off!?!");
 
  /* set default parameters */
 
        TestGravitySphereInteriorDensity   = 1.0;  // density inside sphere
        TestGravitySphereExteriorDensity   = tiny_number;  // outside sphere
        TestGravitySphereRadius            = 0.1;
        TestGravitySphereType              = 0;    // uniform density
  FLOAT TestGravitySphereSubgridLeft       = 0.0;  // start of subgrid
  FLOAT TestGravitySphereSubgridRight      = 0.0;  // end of subgrid
  Eint   TestGravitySphereUseBaryons        = TRUE;
  Eint   TestGravitySphereRefineAtStart     = FALSE;
  FLOAT TestGravitySphereCenter[MAX_DIMENSION];
  for (dim = 0; dim < MAX_DIMENSION; dim++)
    TestGravitySphereCenter[dim] = 0.5*(DomainLeftEdge[dim] +
					DomainRightEdge[dim]);
 
  /* read input from file */
 
  while (fgets(line, MAX_LINE_LENGTH, fptr) != NULL) {
 
    ret = 0;
 
    /* read parameters */
 
    ret += enzo::read_param(line, "TestGravitySphereInteriorDensity", TestGravitySphereInteriorDensity);
    ret += enzo::read_param(line, "TestGravitySphereExteriorDensity", TestGravitySphereExteriorDensity);
    ret += enzo::read_param(line, "TestGravitySphereRadius", TestGravitySphereRadius);
    ret += enzo::read_param(line, "TestGravitySphereType", TestGravitySphereType);
    ret += enzo::read_param(line, "TestGravitySphereSubgridLeft", TestGravitySphereSubgridLeft);
    ret += enzo::read_param(line, "TestGravitySphereSubgridRight", TestGravitySphereSubgridRight);
    ret += enzo::read_param(line, "TestGravitySphereUseBaryons", TestGravitySphereUseBaryons);
    ret += enzo::read_param(line, "TestGravitySphereRefineAtStart", TestGravitySphereRefineAtStart);
    ret += enzo::read_param_array(line, "TestGravitySphereCenter", TestGravitySphereCenter, 3);
 
    /* if the line is suspicious, issue a warning */
 
    if (ret == 0 && strstr(line, "=") && strstr(line, "TestGravitySphere")
	&& line[0] != '#')
      enzo::print(stderr, "warning: the following parameter line was not interpreted:\n{}\n", line);
 
  } // end input from parameter file
 
  /* set up grid */
 
  if (TopGrid.GridData->TestGravitySphereInitializeGrid(
                                          TestGravitySphereInteriorDensity,
                                          TestGravitySphereExteriorDensity,
					  TestGravitySphereRadius,
					  TestGravitySphereType,
					  TestGravitySphereUseBaryons,
					  TestGravitySphereCenter
						  ) == FAIL){
    ENZO_FAIL("Error in TestGravitySphereInitializeGrid.");
  }
 
  /* Convert minimum initial overdensity for refinement to mass
     (unless MinimumMass itself was actually set). */
 
  if (MinimumMassForRefinement[0] == FLOAT_UNDEFINED) {
    MinimumMassForRefinement[0] = MinimumOverDensityForRefinement[0];
    for (Eint dim = 0; dim < MetaData.TopGridRank; dim++)
      MinimumMassForRefinement[0] *=(DomainRightEdge[dim]-DomainLeftEdge[dim])/
	Real(MetaData.TopGridDims[dim]);
  }
 
  /* If requested, refine the grid to the desired level. */
 
  if (TestGravitySphereRefineAtStart) {
 
    /* Declare, initialize and fill out the LevelArray. */
 
    LevelHierarchyEntry *LevelArray[MAX_DEPTH_OF_HIERARCHY];
    for (level = 0; level < MAX_DEPTH_OF_HIERARCHY; level++)
      LevelArray[level] = NULL;
    AddLevel(LevelArray, &TopGrid, 0);
 
    /* Add levels to the maximum depth or until no new levels are created,
       and re-initialize the level after it is created. */
 
    for (level = 0; level < MaximumRefinementLevel; level++) {
      if (RebuildHierarchy(&MetaData, LevelArray, level) == FAIL) {
	ENZO_FAIL("Error in RebuildHierarchy.");
      }
      if (LevelArray[level+1] == NULL)
	break;
      LevelHierarchyEntry *Temp = LevelArray[level+1];
      while (Temp != NULL) {
	if (Temp->GridData->TestGravitySphereInitializeGrid(
                                          TestGravitySphereInteriorDensity,
                                          TestGravitySphereExteriorDensity,
					  TestGravitySphereRadius,
					  TestGravitySphereType,
					  TestGravitySphereUseBaryons,
					  TestGravitySphereCenter
							        ) == FAIL) {
	  ENZO_FAIL("Error in TestGravitySphereInitializeGrid.");
	}
	Temp = Temp->NextGridThisLevel;
      }
    } // end: loop over levels
 
    /* Loop back from the bottom, restoring the consistency amoung levels. */
 
    for (level = MaximumRefinementLevel; level > 0; level--) {
      LevelHierarchyEntry *Temp = LevelArray[level];
      while (Temp != NULL) {
	if (Temp->GridData->ProjectSolutionToParentGrid(
		 *Temp->GridHierarchyEntry->ParentGrid->GridData) == FAIL) {
	  ENZO_FAIL("Error in grid->ProjectSolutionToParentGrid.");
	}
	Temp = Temp->NextGridThisLevel;
      }
    }
 
  } // end: if (TestGravitySphereRefineAtStart)
 
  /* If requested, create a subgrid */
 
  for (dim = 0; dim < MetaData.TopGridRank; dim++)
    NumberOfSubgridZones[dim] =
      enzo::nint((TestGravitySphereSubgridRight - TestGravitySphereSubgridLeft)/
	   ((DomainRightEdge[dim] - DomainLeftEdge[dim] )/
	    FLOAT(MetaData.TopGridDims[dim])))
	*RefineBy;
 
  if (NumberOfSubgridZones[0] > 0) {
 
    /* Error check */
 
    if (TestGravitySphereRefineAtStart) {
      ENZO_FAIL("Cannot RefineAtStart AND create subgrid.");
    }
 
    /* create a new HierarchyEntry, attach to the top grid and fill it out */
 
    HierarchyEntry *Subgrid    = new HierarchyEntry;
    TopGrid.NextGridNextLevel  = Subgrid;
    Subgrid->NextGridNextLevel = NULL;
    Subgrid->NextGridThisLevel = NULL;
    Subgrid->ParentGrid        = &TopGrid;
 
    /* compute the dimensions and left/right edges for the subgrid */
 
    for (dim = 0; dim < MetaData.TopGridRank; dim++) {
      SubgridDims[dim] = NumberOfSubgridZones[dim] + 2*NumberOfGhostZones;
      LeftEdge[dim]    = TestGravitySphereSubgridLeft;
      RightEdge[dim]   = TestGravitySphereSubgridRight;
    }
 
    /* create a new subgrid and initialize it */
 
    Subgrid->GridData = new grid;
    Subgrid->GridData->InheritProperties(TopGrid.GridData);
    Subgrid->GridData->PrepareGrid(MetaData.TopGridRank, SubgridDims,
				   LeftEdge, RightEdge, 0);
    if (Subgrid->GridData->TestGravitySphereInitializeGrid(
                                          TestGravitySphereInteriorDensity,
                                          TestGravitySphereExteriorDensity,
					  TestGravitySphereRadius,
					  TestGravitySphereType,
					  TestGravitySphereUseBaryons,
					  TestGravitySphereCenter)
	== FAIL) {
      ENZO_FAIL("Error in TestGravitySphereInitializeGrid.");
    }			
  }
 
  /* set up field names and units */
 
  Eint count = 0;
  DataLabel[count++] = DensName;
  DataLabel[count++] = TEName;
  if (DualEnergyFormalism)
    DataLabel[count++] = GEName;
  DataLabel[count++] = Vel1Name;
  DataLabel[count++] = Vel2Name;
  DataLabel[count++] = Vel3Name;
 
  if (WritePotential){
    DataLabel[count++] = GPotName;
  }

  for (Eint j = 0; j<count; j++){
    DataUnits[j] = NULL;
  }

  /* Write parameters to parameter output file */
 
  if (MyProcessorNumber == ROOT_PROCESSOR) {
    enzo::print(Outfptr, "TestGravitySphereInteriorDensity   = {:f}\n", TestGravitySphereInteriorDensity);
    enzo::print(Outfptr, "TestGravitySphereExteriorDensity   = {:f}\n", TestGravitySphereExteriorDensity);
    enzo::print(Outfptr, "TestGravitySphereRadius            = {:f}\n", TestGravitySphereRadius);
    enzo::print(Outfptr, "TestGravitySphereType              = {}\n", TestGravitySphereType);
    enzo::print(Outfptr, "TestGravitySphereSubgridLeft       = {}\n", enzo::full_prec(TestGravitySphereSubgridLeft));
    enzo::print(Outfptr, "TestGravitySphereSubgridRight      = {}\n", enzo::full_prec(TestGravitySphereSubgridRight));
    enzo::print(Outfptr, "TestGravitySphereUseBaryons        = {}\n", TestGravitySphereUseBaryons);
    enzo::print(Outfptr, "TestGravitySphereRefineAtStart     = {}\n", TestGravitySphereRefineAtStart);
    enzo::print(Outfptr, "TestGravitySphereCenter            = ");
    WriteListOfFloats(Outfptr, MetaData.TopGridRank, TestGravitySphereCenter);
  }
 
  return SUCCESS;
 
}
