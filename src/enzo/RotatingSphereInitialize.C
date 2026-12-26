/***********************************************************************
/
/   Rotating Sphere Test Problem
/
/   written by: Greg Meece, Brian O'Shea
/   date:          July 2013
/   modified1:   March 2014 to clean up the code.
/
/   PURPOSE: Sets up a rotating sphere of gas in an NFW potential.
/                Originally written to simulate Pop III Star Formation.
/                For details, see Meece (2014) in ApJ.
/
/   RETURNS: SUCCESS or FAIL
/
************************************************************************/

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

// Initializes the 3D rotating gas sphere in an NFW dark-matter potential (Meece 2014,
// ApJ) across the root grid and optional initial AMR hierarchy.
//
// Configures a broken power-law core/envelope density profile (CoreRadius, CentralDensity,
// CoreDensityExponent, OuterDensityExponent), NFW halo (NFWMass, NFWConcentration at
// Redshift), angular momentum (SpinParameter, AngularMomentumExponent), optional
// turbulence (UseTurbulence, TurbulenceRMS), and chemistry via TestProblemData.MultiSpecies,
// then runs RefineHierarchyAtStart and registers uniform hydro field labels.
//
// Algorithm:
//   Step 1: Verify 3D rank and set default sphere, NFW halo, and turbulence parameters.
//   Step 2: Parse RotatingSphere* and TestProblem* chemistry parameters from fptr.
//   Step 3: Initialize TopGrid to a uniform background and apply RotatingSphereInitializeGrid.
//   Step 4: Optionally build initial AMR subgrids via RefineHierarchyAtStart.
//   Step 5: Register uniform hydro field labels.
//
// Collective across all MPI ranks; unrecognized parameter warnings print on ROOT_PROCESSOR.
int RotatingSphereInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid,
                             TopGridData &MetaData) {
  if (debug) {
    enzo::print("Entering RotatingSphereInitialize\n");
    fflush(stdout);
  }

  // Step 1: Verify 3D rank and set default sphere, NFW halo, and turbulence parameters.
  if (MetaData.TopGridRank != 3) {
    ENZO_VFAIL("Cannot do RotatingSphere in {} dimension(s)\n", MetaData.TopGridRank)
  }

  /* parameter declarations */

  FLOAT RotatingSphereSubgridLeft[MAX_DIMENSION], RotatingSphereSubgridRight[MAX_DIMENSION];

  Real RotatingSphereNFWMass;
  Real RotatingSphereNFWConcentration;
  Real RotatingSphereCoreRadius;
  Real RotatingSphereCentralDensity;
  Real RotatingSphereCoreDensityExponent;
  Real RotatingSphereOuterDensityExponent;
  Real RotatingSphereExternalTemperature;
  Real RotatingSphereSpinParameter;
  Real RotatingSphereAngularMomentumExponent;
  int RotatingSphereUseTurbulence;
  Real RotatingSphereTurbulenceRMS;
  Real RotatingSphereRedshift;

  // Local variable declarations
  char line[MAX_LINE_LENGTH];
  int ret;

  // Initialize parameters to default values
  RotatingSphereNFWMass = 1.0e7;
  RotatingSphereNFWConcentration = 2;
  RotatingSphereCoreRadius = 16.0;
  RotatingSphereCentralDensity = 1.0;
  RotatingSphereCoreDensityExponent = 0.1;
  RotatingSphereOuterDensityExponent = 2.5;
  RotatingSphereExternalTemperature = 200.0;
  RotatingSphereSpinParameter = 0.05;
  RotatingSphereAngularMomentumExponent = 0.9;
  RotatingSphereUseTurbulence = 1;
  RotatingSphereTurbulenceRMS = 0.01;
  RotatingSphereRedshift = 20.0;

  // Set no subgrids by default.
  RotatingSphereSubgridLeft[0] = RotatingSphereSubgridLeft[1] = RotatingSphereSubgridLeft[2] =
      0.0;  // start of subgrid(s)

  RotatingSphereSubgridRight[0] = RotatingSphereSubgridRight[1] = RotatingSphereSubgridRight[2] =
      0.0;  // end of subgrid(s)

  // Step 2: Parse RotatingSphere* and TestProblem* chemistry parameters from fptr.
  while (fgets(line, MAX_LINE_LENGTH, fptr) != NULL) {
    ret = 0;

    ret += enzo::read_param(line, "RotatingSphereNFWMass", RotatingSphereNFWMass);
    ret += enzo::read_param(line, "RotatingSphereNFWConcentration", RotatingSphereNFWConcentration);
    ret += enzo::read_param(line, "RotatingSphereCoreRadius", RotatingSphereCoreRadius);
    ret += enzo::read_param(line, "RotatingSphereCentralDensity", RotatingSphereCentralDensity);
    ret += enzo::read_param(line, "RotatingSphereCoreDensityExponent",
                            RotatingSphereCoreDensityExponent);
    ret += enzo::read_param(line, "RotatingSphereOuterDensityExponent",
                            RotatingSphereOuterDensityExponent);
    ret += enzo::read_param(line, "RotatingSphereExternalTemperature",
                            RotatingSphereExternalTemperature);
    ret += enzo::read_param(line, "RotatingSphereSpinParameter", RotatingSphereSpinParameter);
    ret += enzo::read_param(line, "RotatingSphereAngularMomentumExponent",
                            RotatingSphereAngularMomentumExponent);
    ret += enzo::read_param(line, "RotatingSphereUseTurbulence", RotatingSphereUseTurbulence);
    ret += enzo::read_param(line, "RotatingSphereTurbulenceRMS", RotatingSphereTurbulenceRMS);
    ret += enzo::read_param(line, "RotatingSphereRedshift", RotatingSphereRedshift);
    ret += enzo::init::ReadTestProblemChemistryParam(line);

    // Issue a warning if the line is suspicious
    if (ret == 0 && strstr(line, "=") &&
        (strstr(line, "RotatingSphere") || strstr(line, "TestProblem")) && line[0] != '#' &&
        MyProcessorNumber == ROOT_PROCESSOR)
      enzo::print(stderr, "*** warning: the following parameter line was not interpreted:\n{}\n",
                  line);
  }  // end input from parameter file

  TestProblemData.MultiSpecies =
      MultiSpecies;  // set this from global data (kind of a hack, but necessary)

  // Step 3: Initialize TopGrid to a uniform background and apply RotatingSphereInitializeGrid.
  Real uniform_velocity[3] = {0.0, 0.0, 0.0};
  Real uniform_density = 1.0;
  Real uniform_total_energy = 1.0;
  Real uniform_B_field[3] = {0.0, 0.0, 0.0};

  if (TopGrid.GridData->InitializeUniformGrid(uniform_density, uniform_total_energy,
                                              uniform_total_energy, uniform_velocity,
                                              uniform_B_field) == FAIL) {
    ENZO_FAIL("Error in InitializeUniformGrid.");
  }

  /* Create as many subgrids as there are refinement levels
       needed to resolve the initial explosion region upon the start-up. */

  //   HierarchyEntry ** Subgrid;
  //   if (MaximumRefinementLevel > 0)
  //      Subgrid    = new HierarchyEntry*[MaximumRefinementLevel];
  //
  //   /* Create new HierarchyEntries. */
  //
  //   int lev;
  //   for (lev = 0; lev < MaximumRefinementLevel; lev++)
  //      Subgrid[lev] = new HierarchyEntry;
  //
  //   for (lev = 0; lev < MaximumRefinementLevel; lev++) {
  //
  //      for (dim = 0; dim < MetaData.TopGridRank; dim++)
  //         NumberOfSubgridZones[dim] =
  //   nint((RotatingSphereSubgridRight[dim] - RotatingSphereSubgridLeft[dim])/
  //          ((DomainRightEdge[dim] - DomainLeftEdge[dim] )/
  //            float(MetaData.TopGridDims[dim])))
  //            *int(POW(RefineBy, lev + 1));
  //
  //      if (debug)
  //         printf("RotatingSphere:: Level[%" ISYM"]: NumberOfSubgridZones[0] = %" ISYM"\n", lev+1,
  //          NumberOfSubgridZones[0]);
  //
  //      if (NumberOfSubgridZones[0] > 0) {
  //
  //         /* fill them out */
  //
  //         if (lev == 0)
  //   TopGrid.NextGridNextLevel   = Subgrid[0];
  //         Subgrid[lev]->NextGridThisLevel = NULL;
  //         if (lev == MaximumRefinementLevel-1)
  //   Subgrid[lev]->NextGridNextLevel = NULL;
  //         else
  //   Subgrid[lev]->NextGridNextLevel = Subgrid[lev+1];
  //         if (lev == 0)
  //   Subgrid[lev]->ParentGrid            = &TopGrid;
  //         else
  //   Subgrid[lev]->ParentGrid            = Subgrid[lev-1];
  //
  //         /* compute the dimensions and left/right edges for the subgrid */
  //
  //         for (dim = 0; dim < MetaData.TopGridRank; dim++) {
  //   SubgridDims[dim] = NumberOfSubgridZones[dim] + 2*NumberOfGhostZones;
  //   LeftEdge[dim]      = RotatingSphereSubgridLeft[dim];
  //   RightEdge[dim]    = RotatingSphereSubgridRight[dim];
  //         }
  //
  //         /* create a new subgrid and initialize it */
  //
  //         Subgrid[lev]->GridData = new grid;
  //         Subgrid[lev]->GridData->InheritProperties(TopGrid.GridData);
  //         Subgrid[lev]->GridData->PrepareGrid(MetaData.TopGridRank, SubgridDims,
  //                   LeftEdge, RightEdge, 0);
  //         if (Subgrid[lev]->GridData->InitializeUniformGrid(uniform_density,
  //                      uniform_total_energy,
  //                      uniform_total_energy,
  //                      uniform_velocity,
  //                      uniform_B_field) == FAIL) {
  //      ENZO_FAIL("Error in InitializeUniformGrid (subgrid).");
  //         }
  //
  //         /* set up the initial explosion area on the finest resolution subgrid */
  //
  //         if (lev == MaximumRefinementLevel - 1)
  //   if (Subgrid[lev]->GridData->RotatingSphereInitializeGrid(RotatingSphereNFWMass,
  //                               RotatingSphereNFWConcentration,
  //                               RotatingSphereCoreRadius,
  //                               RotatingSphereCentralDensity,
  //                               RotatingSphereCoreDensityExponent,
  //                               RotatingSphereOuterDensityExponent,
  //                               RotatingSphereExternalTemperature,
  //                               RotatingSphereSpinParameter,
  //                               RotatingSphereAngularMomentumExponent,
  //                               RotatingSphereUseTurbulence,
  //                               RotatingSphereTurbulenceRMS,
  //                               RotatingSphereRedshift)
  //         == FAIL) {
  //            ENZO_FAIL("Error in RotatingSphereInitialize[Sub]Grid.");
  //   }
  //
  //      }
  //      else{
  //         printf("RotatingSphere: single grid start-up.\n");
  //      }
  //   }
  //
  //
  //   /* set up subgrids from level 1 to max refinement level -1 */
  //
  //   for (lev = MaximumRefinementLevel - 1; lev > 0; lev--)
  //      if (Subgrid[lev]->GridData->ProjectSolutionToParentGrid(
  //                      *(Subgrid[lev-1]->GridData))
  //   == FAIL) {
  //                  ENZO_FAIL("Error in ProjectSolutionToParentGrid.");
  //      }
  //
  //   /* set up the root grid */
  //
  //   if (MaximumRefinementLevel > 0) {
  //      if (Subgrid[0]->GridData->ProjectSolutionToParentGrid(*(TopGrid.GridData))
  //   == FAIL) {
  //                  ENZO_FAIL("Error in ProjectSolutionToParentGrid.");
  //      }
  //   }
  //   else
  if (TopGrid.GridData->RotatingSphereInitializeGrid(
          RotatingSphereNFWMass, RotatingSphereNFWConcentration, RotatingSphereCoreRadius,
          RotatingSphereCentralDensity, RotatingSphereCoreDensityExponent,
          RotatingSphereOuterDensityExponent, RotatingSphereExternalTemperature,
          RotatingSphereSpinParameter, RotatingSphereAngularMomentumExponent,
          RotatingSphereUseTurbulence, RotatingSphereTurbulenceRMS,
          RotatingSphereRedshift) == FAIL) {
    ENZO_FAIL("Error in RotatingSphereInitializeGrid.");
  }

  // Step 4: Optionally build initial AMR subgrids via RefineHierarchyAtStart.
  int RotatingSphereRefineAtStart = 1;

  if (RotatingSphereRefineAtStart) {
    if (enzo::init::RefineHierarchyAtStart(
            MetaData, TopGrid, [&](grid *subgrid, int /*child_level*/) {
              subgrid->RotatingSphereInitializeGrid(
                  RotatingSphereNFWMass, RotatingSphereNFWConcentration, RotatingSphereCoreRadius,
                  RotatingSphereCentralDensity, RotatingSphereCoreDensityExponent,
                  RotatingSphereOuterDensityExponent, RotatingSphereExternalTemperature,
                  RotatingSphereSpinParameter, RotatingSphereAngularMomentumExponent,
                  RotatingSphereUseTurbulence, RotatingSphereTurbulenceRMS, RotatingSphereRedshift);
              return SUCCESS;
            }) == FAIL) {
      return FAIL;
    }
  }  // end: if (RotatingSphereRefineAtStart)

  // Step 5: Register uniform hydro field labels.

  enzo::init::RegisterUniformGridDataLabels(MetaData.TopGridRank);

  if (debug) {
    enzo::print("Exiting RotatingSphereInitialize\n");
    fflush(stdout);
  }

  return SUCCESS;
}
