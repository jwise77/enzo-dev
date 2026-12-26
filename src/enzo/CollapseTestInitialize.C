/***********************************************************************
/
/  INITIALIZE A COLLAPSE TEST
/
/  written by: Greg Bryan
/  date:       May, 1998
/  modified1:
/
/  PURPOSE:
/    Set up a number of spherical objects
/
/  RETURNS: SUCCESS or FAIL
/
************************************************************************/

// This routine intializes a new simulation based on the parameter file.
//

#include <stdlib.h>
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
#include "phys_constants.h"

void WriteListOfFloats(FILE *fptr, int N, Real floats[]);
void WriteListOfFloats(FILE *fptr, int N, FLOAT floats[]);
void AddLevel(LevelHierarchyEntry *Array[], HierarchyEntry *Grid, int level);

static Real CollapseTestInitialFractionHII = 1.2e-5;
static Real CollapseTestInitialFractionHeII = 1.0e-14;
static Real CollapseTestInitialFractionHeIII = 1.0e-17;
static Real CollapseTestInitialFractionHM = 2.0e-9;
static Real CollapseTestInitialFractionH2I = 2.0e-20;
static Real CollapseTestInitialFractionH2II = 3.0e-14;

// Purpose & pipeline role:
//   Initialize a multi-sphere (or disk/stellar-wind) collapse simulation by reading
//   CollapseTest* parameters, populating the top grid and optional starting AMR subgrids,
//   configuring optional x-face inflow wind boundaries, registering the baryon field schema,
//   and echoing active parameters to Outfptr on ROOT_PROCESSOR.
//
// Units & key conventions:
//   Sphere radii, core radii, and positions are in code length units; densities are in code
//   density units; temperatures are in K; CollapseTestWindVelocity is read in cm/s and
//   converted with VelocityUnits; FracKeplerianRot is dimensionless.
//
// Algorithm steps:
//   Step 1: Set default parameters and parse CollapseTest* entries from fptr.
//   Step 2: Populate the top grid and convert unset overdensity thresholds to cell masses.
//   Step 3: Build initial AMR subgrids manually around spheres (MaxInitialLevel > 0) or via
//     RefineHierarchyAtStart, then project manual hierarchies back to parents.
//   Step 4: Configure optional x-face inflow wind boundaries (periodic on transverse faces).
//   Step 5: Register the sphere-collapse baryon field schema.
//   Step 6: Write active configuration parameters to Outfptr on ROOT_PROCESSOR.
//
// MPI / ownership invariants:
//   All ranks read fptr and construct identical hierarchy metadata; cell allocation inside
//   CollapseTestInitializeGrid runs only on each grid's owning rank. Only ROOT_PROCESSOR
//   writes Outfptr. Manual Subgrid arrays allocated in Step 3 transfer ownership to TopGrid.
int CollapseTestInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid,
                           TopGridData &MetaData, ExternalBoundary &Exterior) {
  /* declarations */

  char line[MAX_LINE_LENGTH];
  int dim, ret, sphere;

  // Step 1: Set default parameters and parse CollapseTest* entries from fptr.

  int CollapseTestNumberOfSpheres = 1;
  int CollapseTestRefineAtStart = TRUE;
  int CollapseTestUseParticles = FALSE;
  Real CollapseTestParticleMeanDensity = FLOAT_UNDEFINED;
  int CollapseTestUseColour = FALSE;
  int CollapseTestUseMetals = FALSE;
  int CollapseTestWind = FALSE;
  Real CollapseTestInitialTemperature = 1000;
  Real CollapseTestInitialDensity = 1.0;
  int CollapseTestTurbulenceType = 0;
  Real CollapseTestSphereDensity[MAX_SPHERES], CollapseTestSphereTemperature[MAX_SPHERES],
      CollapseTestSphereVelocity[MAX_SPHERES][MAX_DIMENSION],
      CollapseTestUniformVelocity[MAX_DIMENSION], CollapseTestFracKeplerianRot[MAX_SPHERES],
      CollapseTestSphereTurbulence[MAX_SPHERES], CollapseTestSphereDispersion[MAX_SPHERES],
      CollapseTestSphereCutOff[MAX_SPHERES], CollapseTestSphereAng1[MAX_SPHERES],
      CollapseTestSphereAng2[MAX_SPHERES], CollapseTestSphereMetallicity[MAX_SPHERES],
      CollapseTestSphereSmoothRadius[MAX_SPHERES], CollapseTestSphereHIIFraction[MAX_SPHERES],
      CollapseTestSphereHeIIFraction[MAX_SPHERES], CollapseTestSphereHeIIIFraction[MAX_SPHERES],
      CollapseTestSphereH2IFraction[MAX_SPHERES], CollapseTestWindVelocity[MAX_DIMENSION];
  int CollapseTestSphereNumShells[MAX_SPHERES], CollapseTestSphereInitialLevel[MAX_SPHERES],
      CollapseTestSphereType[MAX_SPHERES], CollapseTestSphereConstantPressure[MAX_SPHERES],
      CollapseTestSphereSmoothSurface[MAX_SPHERES];
  FLOAT CollapseTestSphereRadius[MAX_SPHERES], CollapseTestSphereCoreRadius[MAX_SPHERES],
      CollapseTestSpherePosition[MAX_SPHERES][MAX_DIMENSION];

  // Default per-sphere geometry (domain-centered, FLOAT code lengths), zero bulk/wind
  // velocities, tiny_number metallicity floor, and primordial baseline species fractions.
  for (sphere = 0; sphere < MAX_SPHERES; sphere++) {
    CollapseTestSphereRadius[sphere] = 1.0;
    CollapseTestSphereCoreRadius[sphere] = 0.1;
    CollapseTestSphereDensity[sphere] = 1.0;
    CollapseTestSphereTemperature[sphere] = 1.0;
    CollapseTestFracKeplerianRot[sphere] = 0.0;
    CollapseTestSphereTurbulence[sphere] = 0.0;
    CollapseTestSphereDispersion[sphere] = 0.0;
    CollapseTestSphereCutOff[sphere] = 6.5;
    CollapseTestSphereAng1[sphere] = 0;
    CollapseTestSphereAng2[sphere] = 0;
    CollapseTestSphereNumShells[sphere] = 1;
    CollapseTestSphereSmoothRadius[sphere] = 1.2;
    CollapseTestSphereMetallicity[sphere] = tiny_number;
    CollapseTestSphereInitialLevel[sphere] = 0;
    CollapseTestSphereHIIFraction[sphere] = CollapseTestInitialFractionHII;
    CollapseTestSphereHeIIFraction[sphere] = CollapseTestInitialFractionHeII;
    CollapseTestSphereHeIIIFraction[sphere] = CollapseTestInitialFractionHeIII;
    CollapseTestSphereH2IFraction[sphere] = CollapseTestInitialFractionH2I;

    for (dim = 0; dim < MAX_DIMENSION; dim++) {
      CollapseTestSpherePosition[sphere][dim] = 0.5 * (DomainLeftEdge[dim] + DomainRightEdge[dim]);
      CollapseTestSphereVelocity[sphere][dim] = 0;
    }
    CollapseTestSphereType[sphere] = 0;
    CollapseTestSphereConstantPressure[sphere] = FALSE;
    CollapseTestSphereSmoothSurface[sphere] = FALSE;
  }
  for (dim = 0; dim < MAX_DIMENSION; dim++) {
    CollapseTestUniformVelocity[dim] = 0;
    CollapseTestWindVelocity[dim] = 0;
  }

  /* read input from file */

  while (fgets(line, MAX_LINE_LENGTH, fptr) != NULL) {
    ret = 0;

    /* read parameters */

    ret += enzo::read_param(line, "CollapseTestNumberOfSpheres", CollapseTestNumberOfSpheres);
    ret += enzo::read_param(line, "CollapseTestRefineAtStart", CollapseTestRefineAtStart);
    ret += enzo::read_param(line, "CollapseTestUseParticles", CollapseTestUseParticles);
    ret +=
        enzo::read_param(line, "CollapseTestParticleMeanDensity", CollapseTestParticleMeanDensity);
    ret += enzo::read_param(line, "CollapseTestUseColour", CollapseTestUseColour);
    ret += enzo::read_param(line, "CollapseTestUseMetals", CollapseTestUseMetals);
    ret += enzo::read_param(line, "CollapseTestWind", CollapseTestWind);
    ret += enzo::read_param(line, "CollapseTestInitialTemperature", CollapseTestInitialTemperature);
    ret += enzo::read_param(line, "CollapseTestInitialDensity", CollapseTestInitialDensity);
    ret += enzo::read_param(line, "CollapseTestTurbulenceType", CollapseTestTurbulenceType);
    ret +=
        enzo::read_param_array(line, "CollapseTestUniformVelocity", CollapseTestUniformVelocity, 3);
    ret += enzo::read_param_indexed(line, "CollapseTestSphereType", CollapseTestSphereType);
    ret += enzo::read_param_indexed(line, "CollapseTestSphereRadius", CollapseTestSphereRadius);
    ret += enzo::read_param_indexed(line, "CollapseTestSphereCoreRadius",
                                    CollapseTestSphereCoreRadius);
    ret += enzo::read_param_indexed(line, "CollapseTestSphereDensity", CollapseTestSphereDensity);
    ret += enzo::read_param_indexed(line, "CollapseTestSphereTemperature",
                                    CollapseTestSphereTemperature);
    ret += enzo::read_param_indexed(line, "CollapseTestSphereMetallicity",
                                    CollapseTestSphereMetallicity);
    ret += enzo::read_param_indexed_array(line, "CollapseTestSpherePosition",
                                          CollapseTestSpherePosition);
    ret += enzo::read_param_indexed_array(line, "CollapseTestSphereVelocity",
                                          CollapseTestSphereVelocity);
    ret += enzo::read_param_indexed(line, "CollapseTestFracKeplerianRot",
                                    CollapseTestFracKeplerianRot);
    ret += enzo::read_param_indexed(line, "CollapseTestSphereTurbulence",
                                    CollapseTestSphereTurbulence);
    ret += enzo::read_param_indexed(line, "CollapseTestSphereDispersion",
                                    CollapseTestSphereDispersion);
    ret += enzo::read_param_indexed(line, "CollapseTestSphereCutOff", CollapseTestSphereCutOff);
    // Orientation angles tilt the rotation axis across NumShells; InitialLevel selects
    // manual nested subgrids; ConstantPressure/SmoothSurface control ambient matching,
    // followed by per-sphere and background initial chemical fractions and wind velocity.
    ret += enzo::read_param_indexed(line, "CollapseTestSphereAng1", CollapseTestSphereAng1);
    ret += enzo::read_param_indexed(line, "CollapseTestSphereAng2", CollapseTestSphereAng2);
    ret +=
        enzo::read_param_indexed(line, "CollapseTestSphereNumShells", CollapseTestSphereNumShells);
    ret += enzo::read_param_indexed(line, "CollapseTestSphereInitialLevel",
                                    CollapseTestSphereInitialLevel);
    ret += enzo::read_param_indexed(line, "CollapseTestSphereConstantPressure",
                                    CollapseTestSphereConstantPressure);
    ret += enzo::read_param_indexed(line, "CollapseTestSphereSmoothSurface",
                                    CollapseTestSphereSmoothSurface);
    ret += enzo::read_param_indexed(line, "CollapseTestSphereSmoothRadius",
                                    CollapseTestSphereSmoothRadius);
    ret += enzo::read_param_indexed(line, "CollapseTestSphereHIIFraction",
                                    CollapseTestSphereHIIFraction);
    ret += enzo::read_param_indexed(line, "CollapseTestSphereHeIIFraction",
                                    CollapseTestSphereHeIIFraction);
    ret += enzo::read_param_indexed(line, "CollapseTestSphereHeIIIFraction",
                                    CollapseTestSphereHeIIIFraction);
    ret += enzo::read_param_indexed(line, "CollapseTestSphereH2IFraction",
                                    CollapseTestSphereH2IFraction);

    ret += enzo::read_param(line, "CollapseTestInitialFractionHII", CollapseTestInitialFractionHII);
    ret +=
        enzo::read_param(line, "CollapseTestInitialFractionHeII", CollapseTestInitialFractionHeII);
    ret += enzo::read_param(line, "CollapseTestInitialFractionHeIII",
                            CollapseTestInitialFractionHeIII);
    ret += enzo::read_param(line, "CollapseTestInitialFractionHM", CollapseTestInitialFractionHM);
    ret += enzo::read_param(line, "CollapseTestInitialFractionH2I", CollapseTestInitialFractionH2I);
    ret +=
        enzo::read_param(line, "CollapseTestInitialFractionH2II", CollapseTestInitialFractionH2II);

    ret += enzo::read_param_array(line, "CollapseTestWindVelocity", CollapseTestWindVelocity, 3);

    /* if the line is suspicious, issue a warning */

    if (ret == 0 && strstr(line, "=") && strstr(line, "CollapseTest") && line[0] != '#')
      enzo::print(stderr, "warning: the following parameter line was not interpreted:\n{}\n", line);

  }  // end input from parameter file

  // Step 2: Populate the top grid and convert unset overdensity thresholds to cell masses.

  if (TopGrid.GridData->CollapseTestInitializeGrid(
          CollapseTestNumberOfSpheres, CollapseTestSphereRadius, CollapseTestSphereCoreRadius,
          CollapseTestSphereDensity, CollapseTestSphereTemperature, CollapseTestSphereMetallicity,
          CollapseTestSpherePosition, CollapseTestSphereVelocity, CollapseTestFracKeplerianRot,
          CollapseTestTurbulenceType, CollapseTestSphereTurbulence, CollapseTestSphereDispersion,
          CollapseTestSphereCutOff, CollapseTestSphereAng1, CollapseTestSphereAng2,
          CollapseTestSphereNumShells, CollapseTestSphereType, CollapseTestSphereConstantPressure,
          CollapseTestSphereSmoothSurface, CollapseTestSphereSmoothRadius,
          CollapseTestSphereHIIFraction, CollapseTestSphereHeIIFraction,
          CollapseTestSphereHeIIIFraction, CollapseTestSphereH2IFraction, CollapseTestUseParticles,
          CollapseTestParticleMeanDensity, CollapseTestUniformVelocity, CollapseTestUseColour,
          CollapseTestUseMetals, CollapseTestInitialTemperature, CollapseTestInitialDensity, 0,
          CollapseTestInitialFractionHII, CollapseTestInitialFractionHeII,
          CollapseTestInitialFractionHeIII, CollapseTestInitialFractionHM,
          CollapseTestInitialFractionH2I, CollapseTestInitialFractionH2II) == FAIL) {
    ENZO_FAIL("Error in CollapseTestInitializeGrid.");
  }

  /* Convert minimum initial overdensity for refinement to mass
     (unless MinimumMass itself was actually set). */
  for (int count = 0; count < MAX_FLAGGING_METHODS; count++)
    if (MinimumMassForRefinement[count] == FLOAT_UNDEFINED) {
      MinimumMassForRefinement[count] = MinimumOverDensityForRefinement[count];
      for (dim = 0; dim < MetaData.TopGridRank; dim++)
        MinimumMassForRefinement[count] *=
            (DomainRightEdge[dim] - DomainLeftEdge[dim]) / Real(MetaData.TopGridDims[dim]);
    }

  // Step 3: Build initial AMR hierarchy (manual nested subgrids when any sphere sets
  // CollapseTestSphereInitialLevel > 0; otherwise automatic RefineHierarchyAtStart).

  int MaxInitialLevel = 0;
  for (sphere = 0; sphere < CollapseTestNumberOfSpheres; sphere++)
    MaxInitialLevel = enzo::max(MaxInitialLevel, CollapseTestSphereInitialLevel[sphere]);

  if (CollapseTestRefineAtStart) {
    /* If the user specified an initial refinement level for a sphere,
       then manually create the hierarchy first. */

    if (MaxInitialLevel > 0) {
      int lev, max_level;
      Real dx;
      HierarchyEntry **Subgrid;
      int NumberOfSubgridDims[MAX_DIMENSION];
      FLOAT ThisLeftEdge[MAX_DIMENSION], ThisRightEdge[MAX_DIMENSION];

      for (sphere = 0; sphere < CollapseTestNumberOfSpheres; sphere++) {
        max_level = CollapseTestSphereInitialLevel[sphere];
        if (max_level > 0) {
          Subgrid = new HierarchyEntry *[max_level];
          for (lev = 0; lev < max_level; lev++)
            Subgrid[lev] = new HierarchyEntry;

          for (lev = 0; lev < max_level; lev++) {
            for (dim = 0; dim < MetaData.TopGridRank; dim++) {
              dx = 1.0 / Real(MetaData.TopGridDims[dim]) / enzo::pow(RefineBy, lev);
              ThisLeftEdge[dim] = CollapseTestSpherePosition[sphere][dim] -
                                  0.5 * CollapseTestSphereRadius[sphere] -
                                  2 * dx;  // plus some buffer
              ThisLeftEdge[dim] = enzo::nint(ThisLeftEdge[dim] / dx) * dx;
              ThisRightEdge[dim] = CollapseTestSpherePosition[sphere][dim] +
                                   0.5 * CollapseTestSphereRadius[sphere] + 2 * dx;
              ThisRightEdge[dim] = enzo::nint(ThisRightEdge[dim] / dx) * dx;
              NumberOfSubgridDims[dim] =
                  enzo::nint((ThisRightEdge[dim] - ThisLeftEdge[dim]) /
                             (DomainRightEdge[dim] - DomainLeftEdge[dim]) / dx);
            }  // ENDFOR dims

            if (debug)
              enzo::print("CollapseTest:: Level[{}]: NumberOfSubgridZones[0] = {}\n", lev + 1,
                          NumberOfSubgridDims[0]);

            if (NumberOfSubgridDims[0] > 0) {
              // Insert into AMR hierarchy
              if (lev == 0) {
                Subgrid[lev]->NextGridThisLevel = TopGrid.NextGridNextLevel;
                TopGrid.NextGridNextLevel = Subgrid[lev];
                Subgrid[lev]->ParentGrid = &TopGrid;
              } else {
                Subgrid[lev]->NextGridThisLevel = NULL;
                Subgrid[lev]->ParentGrid = Subgrid[lev - 1];
              }
              if (lev == max_level - 1)
                Subgrid[lev]->NextGridNextLevel = NULL;
              else
                Subgrid[lev]->NextGridNextLevel = Subgrid[lev + 1];

              // Create grid
              for (dim = 0; dim < MetaData.TopGridRank; dim++)
                NumberOfSubgridDims[dim] += 2 * NumberOfGhostZones;
              Subgrid[lev]->GridData = new grid;
              Subgrid[lev]->GridData->InheritProperties(TopGrid.GridData);
              Subgrid[lev]->GridData->PrepareGrid(MetaData.TopGridRank, NumberOfSubgridDims,
                                                  ThisLeftEdge, ThisRightEdge, 0);

              if (Subgrid[lev]->GridData->CollapseTestInitializeGrid(
                      CollapseTestNumberOfSpheres, CollapseTestSphereRadius,
                      CollapseTestSphereCoreRadius, CollapseTestSphereDensity,
                      CollapseTestSphereTemperature, CollapseTestSphereMetallicity,
                      CollapseTestSpherePosition, CollapseTestSphereVelocity,
                      CollapseTestFracKeplerianRot, CollapseTestTurbulenceType,
                      CollapseTestSphereTurbulence, CollapseTestSphereDispersion,
                      CollapseTestSphereCutOff, CollapseTestSphereAng1, CollapseTestSphereAng2,
                      CollapseTestSphereNumShells, CollapseTestSphereType,
                      CollapseTestSphereConstantPressure, CollapseTestSphereSmoothSurface,
                      CollapseTestSphereSmoothRadius, CollapseTestSphereHIIFraction,
                      CollapseTestSphereHeIIFraction, CollapseTestSphereHeIIIFraction,
                      CollapseTestSphereH2IFraction, CollapseTestUseParticles,
                      CollapseTestParticleMeanDensity, CollapseTestUniformVelocity,
                      CollapseTestUseColour, CollapseTestUseMetals, CollapseTestInitialTemperature,
                      CollapseTestInitialDensity, lev - 1, CollapseTestInitialFractionHII,
                      CollapseTestInitialFractionHeII, CollapseTestInitialFractionHeIII,
                      CollapseTestInitialFractionHM, CollapseTestInitialFractionH2I,
                      CollapseTestInitialFractionH2II) == FAIL) {
                ENZO_FAIL("Error in CollapseTestInitializeGrid.");
              }

            }  // ENDIF zones exist
          }  // ENDFOR levels
        }  // ENDIF max_level > 0
      }  // ENDFOR spheres
    }  // ENDIF MaxInitialLevel > 0

    if (MaxInitialLevel == 0) {
      if (enzo::init::RefineHierarchyAtStart(
              MetaData, TopGrid, [&](grid *subgrid, int child_level) {
                if (subgrid->CollapseTestInitializeGrid(
                        CollapseTestNumberOfSpheres, CollapseTestSphereRadius,
                        CollapseTestSphereCoreRadius, CollapseTestSphereDensity,
                        CollapseTestSphereTemperature, CollapseTestSphereMetallicity,
                        CollapseTestSpherePosition, CollapseTestSphereVelocity,
                        CollapseTestFracKeplerianRot, CollapseTestTurbulenceType,
                        CollapseTestSphereTurbulence, CollapseTestSphereDispersion,
                        CollapseTestSphereCutOff, CollapseTestSphereAng1, CollapseTestSphereAng2,
                        CollapseTestSphereNumShells, CollapseTestSphereType,
                        CollapseTestSphereConstantPressure, CollapseTestSphereSmoothSurface,
                        CollapseTestSphereSmoothRadius, CollapseTestSphereHIIFraction,
                        CollapseTestSphereHeIIFraction, CollapseTestSphereHeIIIFraction,
                        CollapseTestSphereH2IFraction, CollapseTestUseParticles,
                        CollapseTestParticleMeanDensity, CollapseTestUniformVelocity,
                        CollapseTestUseColour, CollapseTestUseMetals,
                        CollapseTestInitialTemperature, CollapseTestInitialDensity, child_level,
                        CollapseTestInitialFractionHII, CollapseTestInitialFractionHeII,
                        CollapseTestInitialFractionHeIII, CollapseTestInitialFractionHM,
                        CollapseTestInitialFractionH2I, CollapseTestInitialFractionH2II) == FAIL) {
                  ENZO_FAIL("Error in CollapseTestInitializeGrid.");
                }
                return SUCCESS;
              }) == FAIL) {
        ENZO_FAIL("Error in RefineHierarchyAtStart.");
      }
    } else {
      LevelHierarchyEntry *LevelArray[MAX_DEPTH_OF_HIERARCHY];
      enzo::init::ClearLevelArray(LevelArray);
      AddLevel(LevelArray, &TopGrid, 0);
      if (enzo::init::ProjectHierarchyToParents(LevelArray, MaximumRefinementLevel) == FAIL) {
        ENZO_FAIL("Error in grid->ProjectSolutionToParentGrid.");
      }
    }

  }  // end: if (CollapseTestRefineAtStart)

  // Step 4: Configure optional x-face inflow/outflow wind (periodic on transverse faces).
  // Converts K to code specific energy using ionized primordial Mu = 0.6; HydroMethod != 2
  // (non-Zeus) adds kinetic energy to form TotalEnergy.

  if (CollapseTestWind) {
    Exterior.Prepare(TopGrid.GridData);

    const int MAX_BNDRY_VARS = 6;
    Mu = 0.6;
    Real InflowValue[MAX_BNDRY_VARS], Dummy[MAX_BNDRY_VARS];
    Real DensityUnits, LengthUnits, TemperatureUnits, TimeUnits, VelocityUnits;
    double MassUnits;
    if (GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits,
                 &MassUnits, MetaData.Time) == FAIL) {
      enzo::print(stderr, "Error in GetUnits.\n");
      return FAIL;
    }
    Real EnergyUnits;
    Real TempToEnergyConversion;
    EnergyUnits = enzo::pow(LengthUnits, 2.0) / enzo::pow(TimeUnits, 2.0);
    TempToEnergyConversion = kboltz / ((Gamma - 1.0) * Mu * mh);
    TempToEnergyConversion /=
        EnergyUnits;  // this times temperature gives you energy units in ENZO UNITS (K -> Enzo)

    InflowValue[0] = CollapseTestInitialDensity;
    InflowValue[1] = CollapseTestInitialTemperature * TempToEnergyConversion;
    if (HydroMethod != 2) {
      InflowValue[1] =
          InflowValue[1] + 0.5 * (enzo::pow(CollapseTestWindVelocity[0] / VelocityUnits, 2) +
                                  enzo::pow(CollapseTestWindVelocity[1] / VelocityUnits, 2) +
                                  enzo::pow(CollapseTestWindVelocity[2] / VelocityUnits, 2));
    }
    InflowValue[2] = CollapseTestWindVelocity[0] / VelocityUnits;
    InflowValue[3] = CollapseTestWindVelocity[1] / VelocityUnits;
    InflowValue[4] = CollapseTestWindVelocity[2] / VelocityUnits;
    if (CollapseTestUseMetals)
      InflowValue[5] = 1.0e-10;  ///need to be changed to the wind metallicity

    if (Exterior.InitializeExternalBoundaryFace(0, inflow, outflow, InflowValue, Dummy) == FAIL) {
      enzo::print(stderr, "Error in InitializeExternalBoundaryFace.\n");
      return FAIL;
    }
    if (MetaData.TopGridRank > 1)
      Exterior.InitializeExternalBoundaryFace(1, periodic, periodic, Dummy, Dummy);
    if (MetaData.TopGridRank > 2)
      Exterior.InitializeExternalBoundaryFace(2, periodic, periodic, Dummy, Dummy);
  }

  // Step 5: Register the global sphere-collapse baryon field schema.

  enzo::init::RegisterGlobalFieldSchema(
      enzo::init::BuildSphereCollapseFieldSchema(MetaData.TopGridRank, CollapseTestUseMetals != 0,
                                                 CollapseTestUseColour != 0, "SN_Colour"),
      false);

  // Step 6: Write active parameters to Outfptr on ROOT_PROCESSOR (full_prec for coords).

  if (MyProcessorNumber == ROOT_PROCESSOR) {
    enzo::print(Outfptr, "CollapseTestNumberOfSpheres    = {}\n", CollapseTestNumberOfSpheres);
    enzo::print(Outfptr, "CollapseTestRefineAtStart      = {}\n", CollapseTestRefineAtStart);
    enzo::print(Outfptr, "CollapseTestUseParticles       = {}\n", CollapseTestUseParticles);
    enzo::print(Outfptr, "CollapseTestUseColour          = {}\n", CollapseTestUseColour);
    enzo::print(Outfptr, "CollapseTestUseMetals          = {}\n", CollapseTestUseMetals);
    enzo::print(Outfptr, "CollapseTestWind               = {}\n", CollapseTestWind);
    enzo::print(Outfptr, "CollapseTestInitialTemperature = {:f}\n", CollapseTestInitialTemperature);
    enzo::print(Outfptr, "CollapseTestInitialDensity     = {:f}\n", CollapseTestInitialDensity);
    enzo::print(Outfptr, "CollapseTestTurbulenceType     = {}\n", CollapseTestTurbulenceType);
    enzo::print(Outfptr, "CollapseTestUniformVelocity    = {:f} {:f} {:f}\n",
                CollapseTestUniformVelocity[0], CollapseTestUniformVelocity[1],
                CollapseTestUniformVelocity[2]);
    enzo::print(Outfptr, "CollapseTestWindVelocity    = {:f} {:f} {:f}\n",
                CollapseTestWindVelocity[0], CollapseTestWindVelocity[1],
                CollapseTestWindVelocity[2]);
    // Per-sphere geometry, thermodynamics, metallicity, position, and velocity.
    for (sphere = 0; sphere < CollapseTestNumberOfSpheres; sphere++) {
      enzo::print(Outfptr, "CollapseTestSphereType[{}] = {}\n", sphere,
                  CollapseTestSphereType[sphere]);
      enzo::print(Outfptr, "CollapseTestSphereRadius[{}] = {}\n", sphere,
                  enzo::full_prec(CollapseTestSphereRadius[sphere]));
      enzo::print(Outfptr, "CollapseTestSphereCoreRadius[{}] = {}\n", sphere,
                  enzo::full_prec(CollapseTestSphereCoreRadius[sphere]));
      enzo::print(Outfptr, "CollapseTestSphereDensity[{}] = {:f}\n", sphere,
                  CollapseTestSphereDensity[sphere]);
      enzo::print(Outfptr, "CollapseTestSphereTemperature[{}] = {:f}\n", sphere,
                  CollapseTestSphereTemperature[sphere]);
      enzo::print(Outfptr, "CollapseTestSphereMetallicity[{}] = {:f}\n", sphere,
                  CollapseTestSphereMetallicity[sphere]);
      enzo::print(Outfptr, "CollapseTestSpherePosition[{}] = ", sphere);
      WriteListOfFloats(Outfptr, MetaData.TopGridRank, CollapseTestSpherePosition[sphere]);
      enzo::print(Outfptr, "CollapseTestSphereVelocity[{}] = ", sphere);
      WriteListOfFloats(Outfptr, MetaData.TopGridRank, CollapseTestSphereVelocity[sphere]);
      // Rotation, turbulence, axis orientation, surface smoothing, and species fractions.
      enzo::print(Outfptr, "CollapseTestFracKeplerianRot[{}] = {}\n", sphere,
                  enzo::full_prec(CollapseTestFracKeplerianRot[sphere]));
      enzo::print(Outfptr, "CollapseTestSphereTurbulence[{}] = {}\n", sphere,
                  enzo::full_prec(CollapseTestSphereTurbulence[sphere]));
      enzo::print(Outfptr, "CollapseTestSphereCutOff[{}] = {}\n", sphere,
                  enzo::full_prec(CollapseTestSphereCutOff[sphere]));
      enzo::print(Outfptr, "CollapseTestSphereAng1[{}] = {}\n", sphere,
                  enzo::full_prec(CollapseTestSphereAng1[sphere]));
      enzo::print(Outfptr, "CollapseTestSphereAng2[{}] = {}\n", sphere,
                  enzo::full_prec(CollapseTestSphereAng2[sphere]));
      enzo::print(Outfptr, "CollapseTestSphereNumShells[{}] = {}\n", sphere,
                  CollapseTestSphereNumShells[sphere]);
      enzo::print(Outfptr, "CollapseTestSphereConstantPressure[{}] = {}\n", sphere,
                  CollapseTestSphereConstantPressure[sphere]);
      enzo::print(Outfptr, "CollapseTestSphereSmoothSurface[{}] = {}\n", sphere,
                  CollapseTestSphereSmoothSurface[sphere]);
      enzo::print(Outfptr, "CollapseTestSphereSmoothRadius[{}] = {}\n", sphere,
                  enzo::full_prec(CollapseTestSphereSmoothRadius[sphere]));
      enzo::print(Outfptr, "CollapseTestSphereHIIFraction[{}] = {}\n", sphere,
                  enzo::full_prec(CollapseTestSphereHIIFraction[sphere]));
      enzo::print(Outfptr, "CollapseTestSphereHeIIFraction[{}] = {}\n", sphere,
                  enzo::full_prec(CollapseTestSphereHeIIFraction[sphere]));
      enzo::print(Outfptr, "CollapseTestSphereHeIIIFraction[{}] = {}\n", sphere,
                  enzo::full_prec(CollapseTestSphereHeIIIFraction[sphere]));
      enzo::print(Outfptr, "CollapseTestSphereH2IFraction[{}] = {}\n", sphere,
                  enzo::full_prec(CollapseTestSphereH2IFraction[sphere]));
    }
  }

  return SUCCESS;
}
