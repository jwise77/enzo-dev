/***********************************************************************
/
/  INITIALIZE A Cool Core Cluster 
/
/  written by: Yuan Li and Greg Bryan
/  date:       Dec 2011 
/  modified1:
/
/  PURPOSE:
/
/  RETURNS: SUCCESS or FAIL
/
************************************************************************/

// This routine intializes a new simulation based on the parameter file.
//

#include "preincludes.h"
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

void WriteListOfFloats(FILE *fptr, Eint N, Real floats[]);
void WriteListOfFloats(FILE *fptr, Eint N, FLOAT floats[]);
void AddLevel(LevelHierarchyEntry *Array[], HierarchyEntry *Grid, Eint level);
Eint RebuildHierarchy(TopGridData *MetaData, LevelHierarchyEntry *LevelArray[], Eint level);
Eint CommunicationPartitionGrid(HierarchyEntry *Grid, Eint gridnum);

Eint ClusterInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid, TopGridData &MetaData,
                       ExternalBoundary &Exterior) {
  const char *DensName = "Density";
  const char *TEName = "TotalEnergy";
  const char *GEName = "GasEnergy";
  const char *Vel1Name = "x-velocity";
  const char *Vel2Name = "y-velocity";
  const char *Vel3Name = "z-velocity";
  const char *ColourName = "colour";

  /* declarations */

  char line[MAX_LINE_LENGTH];
  Eint dim, ret, level, sphere, i;

  /* set default parameters */

  Eint ClusterNumberOfSpheres = 1;
  Eint ClusterRefineAtStart = TRUE;
  Eint ClusterUseParticles = FALSE;
  Eint ClusterUseColour = FALSE;
  Real ClusterInitialTemperature = 1000;
  Real ClusterInitialSpinParameter = 0.05;
  Eint ClusterSphereType[MAX_SPHERES];
  Real ClusterSphereDensity[MAX_SPHERES], ClusterSphereTemperature[MAX_SPHERES],
      ClusterSphereVelocity[MAX_SPHERES][MAX_DIMENSION], ClusterUniformVelocity[MAX_DIMENSION];
  FLOAT ClusterSphereRadius[MAX_SPHERES], ClusterSphereCoreRadius[MAX_SPHERES],
      ClusterSpherePosition[MAX_SPHERES][MAX_DIMENSION];

  for (sphere = 0; sphere < MAX_SPHERES; sphere++) {
    ClusterSphereRadius[sphere] = 1.0;
    ClusterSphereCoreRadius[sphere] = 0.1;
    ClusterSphereDensity[sphere] = 1.0;
    ClusterSphereTemperature[sphere] = 1.0;
    for (dim = 0; dim < MAX_DIMENSION; dim++) {
      ClusterSpherePosition[sphere][dim] = 0.5 * (DomainLeftEdge[dim] + DomainRightEdge[dim]);
      ClusterSphereVelocity[sphere][dim] = 0;
    }
    ClusterSphereType[sphere] = 0;
  }
  for (dim = 0; dim < MAX_DIMENSION; dim++)
    ClusterUniformVelocity[dim] = 0;

  /* read input from file */

  while (fgets(line, MAX_LINE_LENGTH, fptr) != NULL) {
    ret = 0;

    /* read parameters */

    ret += enzo::read_param(line, "ClusterNumberOfSpheres", ClusterNumberOfSpheres);
    ret += enzo::read_param(line, "ClusterRefineAtStart", ClusterRefineAtStart);
    ret += enzo::read_param(line, "ClusterUseParticles", ClusterUseParticles);
    ret += enzo::read_param(line, "ClusterUseColour", ClusterUseColour);
    ret += enzo::read_param(line, "ClusterInitialTemperature", ClusterInitialTemperature);
    ret += enzo::read_param(line, "ClusterInitialSpinParameter", ClusterInitialSpinParameter);
    ret += enzo::read_param_array(line, "ClusterUniformVelocity", ClusterUniformVelocity, 3);
    ret += enzo::read_param_indexed(line, "ClusterSphereType", ClusterSphereType);
    ret += enzo::read_param_indexed(line, "ClusterSphereRadius", ClusterSphereRadius);
    ret += enzo::read_param_indexed(line, "ClusterSphereCoreRadius", ClusterSphereCoreRadius);
    ret += enzo::read_param_indexed(line, "ClusterSphereDensity", ClusterSphereDensity);
    ret += enzo::read_param_indexed(line, "ClusterSphereTemperature", ClusterSphereTemperature);
    ret += enzo::read_param_indexed_array(line, "ClusterSpherePosition", ClusterSpherePosition);
    ret += enzo::read_param_indexed_array(line, "ClusterSphereVelocity", ClusterSphereVelocity);

    /* if the line is suspicious, issue a warning */

    if (ret == 0 && strstr(line, "=") && strstr(line, "Cluster") && line[0] != '#')
      enzo::print(stderr, "warning: the following parameter line was not interpreted:\n{}\n", line);

  }  // end input from parameter file

  /* set up grid */

  if (TopGrid.GridData->ClusterInitializeGrid(
          ClusterNumberOfSpheres, ClusterSphereRadius, ClusterSphereCoreRadius,
          ClusterSphereDensity, ClusterSphereTemperature, ClusterSpherePosition,
          ClusterSphereVelocity, ClusterSphereType, ClusterUseParticles, ClusterUniformVelocity,
          ClusterUseColour, ClusterInitialTemperature, ClusterInitialSpinParameter, 0) == FAIL) {
    enzo::print(stderr, "Error in ClusterInitializeGrid.\n");
    return FAIL;
  }

  /* Convert minimum initial overdensity for refinement to mass
     (unless MinimumMass itself was actually set). */

  if (MinimumMassForRefinement[0] == FLOAT_UNDEFINED) {
    MinimumMassForRefinement[0] = MinimumOverDensityForRefinement[0];
    for (Eint dim = 0; dim < MetaData.TopGridRank; dim++)
      MinimumMassForRefinement[0] *=
          (DomainRightEdge[dim] - DomainLeftEdge[dim]) / Real(MetaData.TopGridDims[dim]);
  }

  Exterior.Prepare(TopGrid.GridData);

  Real Dummy[MAX_DIMENSION];
  for (dim = 0; dim < MetaData.TopGridRank; dim++)
    if (Exterior.InitializeExternalBoundaryFace(dim, MetaData.LeftFaceBoundaryCondition[dim],
                                                MetaData.RightFaceBoundaryCondition[dim], Dummy,
                                                Dummy) == FAIL) {
      enzo::print(stderr, "Error in InitializeExternalBoundaryFace.\n");
      return FAIL;
    }

  /* Initialize particle boundary conditions. */

  Exterior.InitializeExternalBoundaryParticles(MetaData.ParticleBoundaryType);

  CommunicationPartitionGrid(&TopGrid, 0);

  /* If requested, refine the grid to the desired level. */

  if (ClusterRefineAtStart) {
    /* Declare, initialize and fill out the LevelArray. */

    LevelHierarchyEntry *LevelArray[MAX_DEPTH_OF_HIERARCHY];
    for (level = 0; level < MAX_DEPTH_OF_HIERARCHY; level++)
      LevelArray[level] = NULL;
    AddLevel(LevelArray, &TopGrid, 0);

    /* Add levels to the maximum depth or until no new levels are created,
       and re-initialize the level after it is created. */

    for (level = 0; level < MaximumRefinementLevel; level++) {
      if (RebuildHierarchy(&MetaData, LevelArray, level) == FAIL) {
        enzo::print(stderr, "Error in RebuildHierarchy.\n");
        return FAIL;
      }
      if (LevelArray[level + 1] == NULL)
        break;
      LevelHierarchyEntry *Temp = LevelArray[level + 1];
      while (Temp != NULL) {
        if (Temp->GridData->ClusterInitializeGrid(
                ClusterNumberOfSpheres, ClusterSphereRadius, ClusterSphereCoreRadius,
                ClusterSphereDensity, ClusterSphereTemperature, ClusterSpherePosition,
                ClusterSphereVelocity, ClusterSphereType, ClusterUseParticles,
                ClusterUniformVelocity, ClusterUseColour, ClusterInitialTemperature,
                ClusterInitialSpinParameter, level + 1) == FAIL) {
          enzo::print(stderr, "Error in ClusterInitializeGrid.\n");
          return FAIL;
        }
        Temp = Temp->NextGridThisLevel;
      }
    }  // end: loop over levels

    /* Loop back from the bottom, restoring the consistency among levels. */

    for (level = MaximumRefinementLevel; level > 0; level--) {
      LevelHierarchyEntry *Temp = LevelArray[level];
      while (Temp != NULL) {
        if (Temp->GridData->ProjectSolutionToParentGrid(
                *Temp->GridHierarchyEntry->ParentGrid->GridData) == FAIL) {
          //                                 *LevelArray[level-1]->GridData) == FAIL) {
          enzo::print(stderr, "Error in grid->ProjectSolutionToParentGrid.\n");
          return FAIL;
        }
        Temp = Temp->NextGridThisLevel;
      }
    }

  }  // end: if (ClusterRefineAtStart)

  /* set up field names and units */

  Eint count = 0;
  DataLabel[count++] = DensName;
  DataLabel[count++] = TEName;
  if (DualEnergyFormalism)
    DataLabel[count++] = GEName;
  DataLabel[count++] = Vel1Name;
  if (MetaData.TopGridRank > 1)
    DataLabel[count++] = Vel2Name;
  if (MetaData.TopGridRank > 2)
    DataLabel[count++] = Vel3Name;
  if (MultiSpecies) {
    DataLabel[count++] = "Electron_Density";
    DataLabel[count++] = "HI_Density";
    DataLabel[count++] = "HII_Density";
    DataLabel[count++] = "HeI_Density";
    DataLabel[count++] = "HeII_Density";
    DataLabel[count++] = "HeIII_Density";
    if (MultiSpecies > 1) {
      DataLabel[count++] = "HM_Density";
      DataLabel[count++] = "H2I_Density";
      DataLabel[count++] = "H2II_Density";
    }
    if (MultiSpecies > 2) {
      DataLabel[count++] = "DI_Density";
      DataLabel[count++] = "DII_Density";
      DataLabel[count++] = "HDI_Density";
    }
  }
  if (ClusterUseColour)
    DataLabel[count++] = ColourName;

  for (i = 0; i < count; i++)
    DataUnits[i] = NULL;

  /* Write parameters to parameter output file */

  if (MyProcessorNumber == ROOT_PROCESSOR) {
    enzo::print(Outfptr, "ClusterNumberOfSpheres    = {}\n", ClusterNumberOfSpheres);
    enzo::print(Outfptr, "ClusterRefineAtStart      = {}\n", ClusterRefineAtStart);
    enzo::print(Outfptr, "ClusterUseParticles       = {}\n", ClusterUseParticles);
    enzo::print(Outfptr, "ClusterUseColour          = {}\n", ClusterUseColour);
    enzo::print(Outfptr, "ClusterInitialTemperature = {}\n",
                enzo::full_prec(ClusterInitialTemperature));
    enzo::print(fptr, "ClusterInitialSpinParameter   = {:f}\n", ClusterInitialSpinParameter);
    enzo::print(Outfptr, "ClusterUniformVelocity    = {} {} {}\n",
                enzo::full_prec(ClusterUniformVelocity[0]),
                enzo::full_prec(ClusterUniformVelocity[1]),
                enzo::full_prec(ClusterUniformVelocity[2]));
    for (sphere = 0; sphere < ClusterNumberOfSpheres; sphere++) {
      enzo::print(Outfptr, "ClusterSphereType[{}] = {}\n", sphere, ClusterSphereType[sphere]);
      enzo::print(Outfptr, "ClusterSphereRadius[{}] = {}\n", sphere,
                  enzo::full_prec(ClusterSphereRadius[sphere]));
      enzo::print(Outfptr, "ClusterSphereCoreRadius[{}] = {}\n", sphere,
                  enzo::full_prec(ClusterSphereCoreRadius[sphere]));
      enzo::print(Outfptr, "ClusterSphereDensity[{}] = {}\n", sphere,
                  enzo::full_prec(ClusterSphereDensity[sphere]));
      enzo::print(Outfptr, "ClusterSphereTemperature[{}] = {}\n", sphere,
                  enzo::full_prec(ClusterSphereTemperature[sphere]));
      enzo::print(Outfptr, "ClusterSpherePosition[{}] = ", sphere);
      WriteListOfFloats(Outfptr, MetaData.TopGridRank, ClusterSpherePosition[sphere]);
      enzo::print(Outfptr, "ClusterSphereVelocity[{}] = ", sphere);
      WriteListOfFloats(Outfptr, MetaData.TopGridRank, ClusterSphereVelocity[sphere]);
    }
  }

  return SUCCESS;
}
