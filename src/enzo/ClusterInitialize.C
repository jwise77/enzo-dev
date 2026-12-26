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

void WriteListOfFloats(FILE *fptr, int N, Real floats[]);
void WriteListOfFloats(FILE *fptr, int N, FLOAT floats[]);
int CommunicationPartitionGrid(HierarchyEntry *Grid, int gridnum);

/*
 * Purpose: Initializes a cool-core galaxy cluster simulation composed of up to
 * MAX_SPHERES gas/DM spheres embedded in an ambient medium, configures external
 * boundary faces and particle BCs, partitions TopGrid across MPI ranks, and
 * optionally refines the initial AMR hierarchy.
 *
 * Physics & Units: Supports sphere types, core radii, densities, temperatures,
 * bulk/orbital velocities, optional tracer colour fields, and spin parameter
 * ClusterInitialSpinParameter via ClusterInitializeGrid().
 *
 * Algorithm Steps:
 *   Step 1: Initialize default sphere/medium parameters and parse fptr inputs.
 *   Step 2: Populate TopGrid and set default minimum mass for refinement.
 *   Step 3: Initialize external boundary faces, particle BCs, and partition grid.
 *   Step 4: Refine initial hierarchy if ClusterRefineAtStart is enabled.
 *   Step 5: Register sphere-collapse field schema and write parameters on root rank.
 *
 * Residency & Invariants: CPU-only setup across all MPI ranks; TopGrid is
 * partitioned via CommunicationPartitionGrid before RefineHierarchyAtStart, and
 * Outfptr parameter output runs on ROOT_PROCESSOR only.
 */
int ClusterInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid, TopGridData &MetaData,
                      ExternalBoundary &Exterior) {
  char line[MAX_LINE_LENGTH];
  int dim, ret, sphere;

  // Step 1: Initialize default sphere and background parameters, then parse fptr.

  int ClusterNumberOfSpheres = 1;
  int ClusterRefineAtStart = TRUE;
  int ClusterUseParticles = FALSE;
  int ClusterUseColour = FALSE;
  Real ClusterInitialTemperature = 1000;
  Real ClusterInitialSpinParameter = 0.05;
  int ClusterSphereType[MAX_SPHERES];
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

  // Parse cluster sphere and medium parameters from input file.
  while (fgets(line, MAX_LINE_LENGTH, fptr) != NULL) {
    ret = 0;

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

  // Step 2: Populate TopGrid via ClusterInitializeGrid and set refinement mass defaults.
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

  enzo::init::SetDefaultMinMassForRefinement(MetaData);

  // Step 3: Initialize external boundary faces, particle BCs, and partition TopGrid.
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

  // Step 4: Refine initial AMR hierarchy around cluster cores if requested.
  if (ClusterRefineAtStart) {
    if (enzo::init::RefineHierarchyAtStart(MetaData, TopGrid, [&](grid *subgrid, int child_level) {
          if (subgrid->ClusterInitializeGrid(
                  ClusterNumberOfSpheres, ClusterSphereRadius, ClusterSphereCoreRadius,
                  ClusterSphereDensity, ClusterSphereTemperature, ClusterSpherePosition,
                  ClusterSphereVelocity, ClusterSphereType, ClusterUseParticles,
                  ClusterUniformVelocity, ClusterUseColour, ClusterInitialTemperature,
                  ClusterInitialSpinParameter, child_level) == FAIL) {
            enzo::print(stderr, "Error in ClusterInitializeGrid.\n");
            return FAIL;
          }
          return SUCCESS;
        }) == FAIL) {
      return FAIL;
    }
  }  // end: if (ClusterRefineAtStart)

  // Step 5: Register global sphere-collapse schema and write parameters on root rank.
  enzo::init::RegisterGlobalFieldSchema(
      enzo::init::BuildSphereCollapseFieldSchema(MetaData.TopGridRank, false, ClusterUseColour != 0,
                                                 "colour"),
      false);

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
