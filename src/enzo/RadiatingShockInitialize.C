/***********************************************************************
/
/  INITIALIZE RADIATING SEDOV BLAST WAVE
/
/  written by: Brian O'Shea
/  date:       August 2007
/  modified1:  
/
/  PURPOSE:
/
/   REFERENCE: Self-similar solution: L.I. Sedov (1946);
/              see also: Sedov (1959), Similarity and Dimensional Methods
/              in Mechanics, pp. 210, 219, 228;
/              see also: Landau & Lifshitz, Fluid Dynamics, Sect. 99
/              "The Propagation of Strong Shock Waves" (1959).
/              Experiments, terrestrial/numerical: Taylor (1941, 1949).
/
/   Two dimensional parameters: explosion energy E and ambient density rho_1
/   Two independent variables: radius r, time t
/   One dimensionless combination: r*(rho_1/E/t^2)^(1/5)
/
/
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
#define DEFINE_STORAGE
#include "RadiatingShockGlobalData.h"
#undef DEFINE_STORAGE
#include "phys_constants.h"

// Initialize a 2D cylindrical or 3D spherical radiating Sedov blast-wave simulation.
//
// Role: Problem-setup entry point invoked during startup to read parameters, initialize the
// ambient uniform grid and optional nested static subgrids, imprint the explosion on the finest
// level, restrict it upward to parent grids, and log resolved parameters.
//
// Governing physics & references:
//   Self-similar strong-shock solution of Sedov (1946; 1959, pp. 210, 219, 228), Landau &
//   Lifshitz (1959, Sect. 99), and Taylor (1941, 1949), parameterized by explosion energy E,
//   ambient density rho_1, and similarity variable r * (rho_1 / (E * t^2))^(1/5). For uniform
//   thermal injection inside radius dr = RadiatingShockSpreadOverNumZones * dx_finest, the
//   inner energy matches E across pi*dr^2 (2D) or (4/3)*pi*dr^3 (3D), checked against the
//   strong-shock condition p_2/p_1 >> (Gamma + 1)/(Gamma - 1). When initializing with kinetic
//   energy and no analytic Sedov table, a linear sawtooth profile rho(r) = rho_0 * (r/dr) and
//   v(r) = v_0 * (r/dr) partitions f_KE * E into radial kinetic energy.
//
// Units & inputs/outputs:
//   Reads parameters from fptr and writes resolved parameters to Outfptr. Lengths, positions,
//   and dr are in code length; densities and pressures are in code units at t = 0 via GetUnits.
//   RadiatingShockEnergy enters in FOE (1e51 erg): it is converted to code energy units
//   (DensityUnits * LengthUnits^5 * TimeUnits^-2) for thermal/sawtooth setups, or left in FOE
//   for analytic Sedov mode where Grid::RadiatingShockInitializeGrid converts to erg. Mass
//   injection parameters enter in solar masses. Updates global RadiatingShockTotalEnergy,
//   RadiatingShockInnerTotalEnergy, and TestProblemData. Returns SUCCESS or calls ENZO_FAIL.
//
// Algorithm steps:
//   Step 1: Validate dimensionality (2D/3D) and set default blast/subgrid/chemistry values.
//   Step 2: Parse radiating-shock and TestProblem* parameters from fptr.
//   Step 3: Compute dr, unit conversions, optional mass injection, energies, and p_2/p_1 check.
//   Step 4: Compute linear-sawtooth kinetic-energy profile normalizations.
//   Step 5: Set periodic boundaries, build nested static subgrids, and project to root grid.
//   Step 6: Register uniform-grid baryon field labels and units.
//   Step 7: Write resolved blast and chemistry parameters to Outfptr on ROOT_PROCESSOR.
//
// Residency & parallelism:
//   CPU-only startup routine (no OpenMP/GPU kernels). Every MPI rank parses fptr, allocates the
//   hierarchy, and initializes local grid data; warnings and Outfptr logging execute only on
//   MyProcessorNumber == ROOT_PROCESSOR.
int RadiatingShockInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid,
                             TopGridData &MetaData) {
  /* parameter declarations */

  FLOAT RadiatingShockSubgridLeft, RadiatingShockSubgridRight;
  FLOAT LeftEdge[MAX_DIMENSION], RightEdge[MAX_DIMENSION];
  FLOAT RadiatingShockCenterPosition[MAX_DIMENSION];
  Real ZeroBField[3] = {0.0, 0.0, 0.0};

  /* local declarations */

  char line[MAX_LINE_LENGTH];
  int i, dim, ret, NumberOfSubgridZones[MAX_DIMENSION], SubgridDims[MAX_DIMENSION];

  // Step 1: Validate dimensionality (2D/3D) and set default blast/subgrid/chemistry values.

  if (MetaData.TopGridRank < 2 || MetaData.TopGridRank > 3) {
    ENZO_VFAIL("Cannot do RadiatingShock in {} dimension(s)\n", MetaData.TopGridRank)
  }

  /* There are many parameters:  geometry (cylindrical or spherical symmetry),
                                 gamma,
				 E,
				 rho_1.
     Set their default values */

  int RadiatingShockRandomSeedInitialize = 0;

  for (i = 0; i < MAX_DIMENSION; i++)
    RadiatingShockCenterPosition[i] = 0.5;  // right in the middle of the box

  Real RadiatingShockVelocity[3] = {0.0, 0.0, 0.0};  // gas initally at rest
  Real RadiatingShockPressure = 1e-5;
  Real RadiatingShockInnerDensity = 1.0;
  Real RadiatingShockOuterDensity = 1.0;
  Real RadiatingShockEnergy = 1.0;
  int RadiatingShockUseDensityFluctuations = 0;
  int RadiatingShockRandomSeed = 123456789;
  Real RadiatingShockDensityFluctuationLevel = 0.1;
  int RadiatingShockInitializeWithKE = 0;
  int RadiatingShockUseSedovProfile = 0;
  FLOAT RadiatingShockSedovBlastRadius = 0.05;
  Real RadiatingShockKineticEnergyFraction = 0.0;

  FLOAT RadiatingShockSpreadOverNumZones = 3.5;
  Real dx = (DomainRightEdge[0] - DomainLeftEdge[0]) / MetaData.TopGridDims[0];

  /* set no subgrids by default. */

  RadiatingShockSubgridLeft = 0.0;   // start of subgrid(s)
  RadiatingShockSubgridRight = 0.0;  // end of subgrid(s)

  TestProblemData.MultiSpecies =
      MultiSpecies;  // set this from global data (kind of a hack, but necessary)
  TestProblemData.GloverChemistryModel =
      GloverChemistryModel;  // set this from global data (kind of a hack, but necessary)

  // Step 2: Parse radiating-shock and TestProblem* parameters from fptr.

  while (fgets(line, MAX_LINE_LENGTH, fptr) != NULL) {
    ret = 0;

    /* read parameters specifically for radiating shock problem*/

    ret += enzo::read_param(line, "RadiatingShockInnerDensity",
                            RadiatingShockInnerDensity);  // density inside heated region
    ret += enzo::read_param(line, "RadiatingShockOuterDensity",
                            RadiatingShockOuterDensity);  // ambient density
    ret += enzo::read_param(line, "RadiatingShockPressure",
                            RadiatingShockPressure);  // ambient pressure
    ret += enzo::read_param(line, "RadiatingShockEnergy",
                            RadiatingShockEnergy);  // supernova explosion energy
    ret += enzo::read_param(line, "RadiatingShockSubgridLeft", RadiatingShockSubgridLeft);
    ret += enzo::read_param(line, "RadiatingShockSubgridRight", RadiatingShockSubgridRight);
    ret += enzo::read_param(line, "RadiatingShockUseDensityFluctuations",
                            RadiatingShockUseDensityFluctuations);
    ret += enzo::read_param(line, "RadiatingShockRandomSeed", RadiatingShockRandomSeed);
    ret += enzo::read_param(line, "RadiatingShockDensityFluctuationLevel",
                            RadiatingShockDensityFluctuationLevel);
    ret += enzo::read_param(line, "RadiatingShockInitializeWithKE", RadiatingShockInitializeWithKE);
    ret += enzo::read_param(line, "RadiatingShockUseSedovProfile", RadiatingShockUseSedovProfile);
    ret += enzo::read_param(line, "RadiatingShockSedovBlastRadius", RadiatingShockSedovBlastRadius);
    ret += enzo::read_param(line, "RadiatingShockUseSedovProfile", RadiatingShockUseSedovProfile);

    ret += enzo::read_param(line, "RadiatingShockKineticEnergyFraction",
                            RadiatingShockKineticEnergyFraction);

    ret += enzo::read_param_array(line, "RadiatingShockCenterPosition",
                                  RadiatingShockCenterPosition, 3);

    ret += enzo::read_param(line, "RadiatingShockSpreadOverNumZones",
                            RadiatingShockSpreadOverNumZones);

    /* read in more general test parameters to set species, turn on color fields, etc. */
    ret += enzo::init::ReadTestProblemChemistryParam(line, true, true);

    ret += enzo::read_param(line, "TestProblemUseMassInjection", TestProblemData.UseMassInjection);
    ret += enzo::read_param(line, "TestProblemInitialHydrogenMass",
                            TestProblemData.InitialHydrogenMass);
    ret += enzo::read_param(line, "TestProblemInitialDeuteriumMass",
                            TestProblemData.InitialDeuteriumMass);
    ret +=
        enzo::read_param(line, "TestProblemInitialHeliumMass", TestProblemData.InitialHeliumMass);
    ret += enzo::read_param(line, "TestProblemInitialMetalMass", TestProblemData.InitialMetalMass);

    /* if the line is suspicious, issue a warning */

    if (ret == 0 && strstr(line, "=") &&
        (strstr(line, "RadiatingShock") || strstr(line, "TestProblem")) && line[0] != '#' &&
        MyProcessorNumber == ROOT_PROCESSOR)
      enzo::print(stderr, "*** warning: the following parameter line was not interpreted:\n{}\n",
                  line);

  }  // end input from parameter file

  // Step 3: Compute dr, unit conversions, optional mass injection, energies, and p_2/p_1 check.
  FLOAT dr = RadiatingShockSpreadOverNumZones * dx * enzo::pow(RefineBy, -MaximumRefinementLevel);

  /* compute p_2 as a function of explosion energy E, initial explosion
     radius dr, and gamma.
 
     2D:  p_2 = (gamma-1)*E/(pi*r^2)*rho_in
     3D:  p_2 = (gamma-1)*E/(4/3*pi*r^3)*rho_in
          rho_2 = 1 = rho_1
 
     If p_2 (inner) is too high, the code crashes in euler.src (dnu<0) after
     a few time steps.
     In 2D it is stable for RadiatingShockEnergy <= 0.025 (tested with uniform grid 200^2).
  */

  Real DensityUnits = 1, LengthUnits = 1, TemperatureUnits = 1, TimeUnits = 1, VelocityUnits = 1;
  double MassUnits = 1;

  if (GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits,
               &MassUnits, 0.0) == FAIL) {
    ENZO_FAIL("Error in GetUnits.");
  }

  double RadiatingShockEnergyDouble;

  // calculate some values if we aren't using the Sedov profile.  If we are, this is all
  // calculated inside Grid::RadiatingShockInitialize
  if (!RadiatingShockUseSedovProfile) {
    // Convert FOE (1e51 erg) input to CGS erg.
    RadiatingShockEnergyDouble = double(RadiatingShockEnergy) * 1.0e+51;

    // Convert erg to code energy units (DensityUnits * LengthUnits^5 * TimeUnits^-2).
    RadiatingShockEnergyDouble /= (double(DensityUnits) * enzo::pow(double(LengthUnits), 5.0) *
                                   enzo::pow(double(TimeUnits), -2.0));

    RadiatingShockEnergy = Real(RadiatingShockEnergyDouble);

  } else {
    enzo::print("using sedov profile: using RadiatingShockEnergy alone!\n");
  }

  if (debug)
    enzo::print("RadiatingShockInitialize:  RadiatingShockEnergy is {:e} in code units\n",
                RadiatingShockEnergy);

  Real numberInjectionCells = 0;
  double InjectionMass2Density_scaleFactor;

  // If injecting a mass of gas into the center,
  // effective number of cells is simply area/volume of circle/sphere
  // with r = RadiatingShockSpreadOverNumZones.
  if (TestProblemData.UseMassInjection) {
    // Make sure total mass is not zero.
    if ((TestProblemData.InitialHydrogenMass <= 0.0) &&
        (TestProblemData.InitialHeliumMass <= 0.0)) {
      ENZO_FAIL(
          "Hydrogen and helium mass cannot both be zero.  That would be zero mass in the "
          "center.\n");
    }

    // 2D
    if (MetaData.TopGridRank == 2) {
      numberInjectionCells = pi * pow(RadiatingShockSpreadOverNumZones, 2);
    }
    // 3D
    else {
      numberInjectionCells = (4. / 3.) * pi * pow(RadiatingShockSpreadOverNumZones, 3);
    }

    // Convert solar masses to code density using dx_finest^3 in both 2D and 3D (unit cell depth
    // in 2D); deuterium mass is excluded from total injected density and metal fraction.
    InjectionMass2Density_scaleFactor =
        SolarMass / (MassUnits * numberInjectionCells *
                     pow((dx * enzo::pow(RefineBy, -MaximumRefinementLevel)), 3));

    // ignore D mass
    RadiatingShockInnerDensity =
        (TestProblemData.InitialHydrogenMass + TestProblemData.InitialHeliumMass) *
        Real(InjectionMass2Density_scaleFactor);
    enzo::print(stderr, "Setting inner density to {:e}.\n", RadiatingShockInnerDensity);

    // Adjust H mass fraction
    TestProblemData.InnerHydrogenFractionByMass =
        TestProblemData.InitialHydrogenMass /
        (TestProblemData.InitialHydrogenMass + TestProblemData.InitialHeliumMass);
    enzo::print(stderr, "Inner H mass fraction is {:.2f}.\n",
                TestProblemData.InnerHydrogenFractionByMass);

    // Adjust D/H ratio
    TestProblemData.InnerDeuteriumToHydrogenRatio =
        TestProblemData.InitialDeuteriumMass / TestProblemData.InitialHydrogenMass;
    enzo::print(stderr, "Inner D/H ratio is {:.2e}.\n",
                TestProblemData.InnerDeuteriumToHydrogenRatio);

    // Set metal fraction
    TestProblemData.MetallicityField_Fraction =
        TestProblemData.InitialMetalMass /
        (TestProblemData.InitialHydrogenMass + TestProblemData.InitialHeliumMass);
    enzo::print(stderr, "Inner metal fraction is {:.2e}.\n",
                TestProblemData.MetallicityField_Fraction);
  } else {
    TestProblemData.InnerHydrogenFractionByMass = TestProblemData.HydrogenFractionByMass;
    TestProblemData.InnerDeuteriumToHydrogenRatio = TestProblemData.DeuteriumToHydrogenRatio;
  }

  // Inner pressure uses 3 / (D + 1) / pi (= 1/pi in 2D, 3/(4*pi) in 3D). The rho_in factor
  // cancels out when dividing by (Gamma - 1) * rho_in to form RadiatingShockInnerTotalEnergy.
  Real RadiatingShockInnerPressure = 3.0 * (Gamma - 1.0) * RadiatingShockEnergy *
                                     RadiatingShockInnerDensity / (MetaData.TopGridRank + 1.0) /
                                     enzo::pow(dr, MetaData.TopGridRank) / pi;

  /* Check the self-similarity condition: p2/p1 >> (gamma+1)/(gamma-1). */

  Real pjump = RadiatingShockInnerPressure / RadiatingShockPressure;
  if (pjump < 10. * (Gamma + 1) / (Gamma - 1))
    enzo::print("SBI: WARNING! No self-similarity. Pressure jump {:f}.\n", pjump);

  /* Compute energies */

  // ambient gas internal energy
  RadiatingShockTotalEnergy = RadiatingShockPressure / ((Gamma - 1.0) * RadiatingShockOuterDensity);

  if (debug)
    enzo::print("ambient gas energy should be {:e}\n", RadiatingShockTotalEnergy);

  // heated gas internal energy
  RadiatingShockInnerTotalEnergy =
      RadiatingShockInnerPressure / ((Gamma - 1.0) * RadiatingShockInnerDensity);

  // Step 4: Compute linear-sawtooth kinetic-energy profile normalizations (rho, v ~ r/dr)
  // for non-Sedov KE mode: 2D gives M_0 = (2*pi/3)*rho_0*dr^2 and E_kin = (3/10)*M_0*v_0^2;
  // 3D gives M_0 = pi*rho_0*dr^3 (with 4/3 ~= 1.3333) and E_kin = (1/3)*M_0*v_0^2.
  Real RadiatingShockRhoZero, RadiatingShockVelocityZero, MassZero;

  RadiatingShockRhoZero = RadiatingShockVelocityZero = MassZero = 0.0;

  /* we calculate all of this stuff when not using a Sedov blast profile.  If we ARE using
     Sedov values, ignore it because it doesn't matter. */
  if (RadiatingShockInitializeWithKE && !RadiatingShockUseSedovProfile) {
    if (MetaData.TopGridRank == 2) {  // cylindrical supernova (2D)

      MassZero = pi * enzo::pow(dr, 2.0) *
                 RadiatingShockInnerDensity;  // Mzero in code units (actually mass per unit length)

      RadiatingShockRhoZero =
          MassZero / (2.0 * pi / 3.0 * enzo::pow(dr, 2.0));  // this is really density

      // units actually work out to velocity (assuming input energy is really energy per unit length)
      RadiatingShockVelocityZero = enzo::pow(
          10.0 / 3.0 * (RadiatingShockEnergy * RadiatingShockKineticEnergyFraction) / MassZero,
          0.5);

    } else {  // spherical supernova (3D)

      MassZero =
          1.3333 * pi * enzo::pow(dr, 3.0) * RadiatingShockInnerDensity;  // Mzero in code units

      RadiatingShockRhoZero = MassZero / pi / enzo::pow(dr, 3.0);

      enzo::print(stderr, "SBI: RadiatingShockKineticEnergyFraction is {:e}\n",
                  RadiatingShockKineticEnergyFraction);

      RadiatingShockVelocityZero = enzo::pow(
          3.0 * (RadiatingShockEnergy * RadiatingShockKineticEnergyFraction) / MassZero, 0.5);
    }
  }

  // Step 5: Set periodic boundaries, build nested static subgrids, and project to root grid.

  for (dim = 0; dim < MetaData.TopGridRank; dim++) {
    MetaData.LeftFaceBoundaryCondition[dim] = periodic;
    MetaData.RightFaceBoundaryCondition[dim] = periodic;
  }

  /* set up uniform top grid before setting up explosion */

  if (TopGrid.GridData->InitializeUniformGrid(RadiatingShockOuterDensity, RadiatingShockTotalEnergy,
                                              RadiatingShockTotalEnergy, RadiatingShockVelocity,
                                              ZeroBField) == FAIL) {
    ENZO_FAIL("Error in InitializeUniformGrid.");
  }

  /* Create as many subgrids as there are refinement levels
     needed to resolve the initial explosion region upon the start-up. */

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
              (RadiatingShockSubgridRight - RadiatingShockSubgridLeft) /
              ((DomainRightEdge[dim] - DomainLeftEdge[dim]) / Real(MetaData.TopGridDims[dim]))) *
          int(enzo::pow(RefineBy, lev + 1));

    if (debug)
      enzo::print("RadiatingShock:: Level[{}]: NumberOfSubgridZones[0] = {}\n", lev + 1,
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
        LeftEdge[dim] = RadiatingShockSubgridLeft;
        RightEdge[dim] = RadiatingShockSubgridRight;
      }

      /* create a new subgrid and initialize it */

      Subgrid[lev]->GridData = new grid;
      Subgrid[lev]->GridData->InheritProperties(TopGrid.GridData);
      Subgrid[lev]->GridData->PrepareGrid(MetaData.TopGridRank, SubgridDims, LeftEdge, RightEdge,
                                          0);
      if (Subgrid[lev]->GridData->InitializeUniformGrid(
              RadiatingShockOuterDensity, RadiatingShockTotalEnergy, RadiatingShockTotalEnergy,
              RadiatingShockVelocity, ZeroBField) == FAIL) {
        ENZO_FAIL("Error in InitializeUniformGrid (subgrid).");
      }

      /* set up the initial explosion area on the finest resolution subgrid */

      if (lev == MaximumRefinementLevel - 1)
        if (Subgrid[lev]->GridData->RadiatingShockInitializeGrid(
                dr, RadiatingShockInnerDensity, RadiatingShockInnerTotalEnergy,
                RadiatingShockUseDensityFluctuations, RadiatingShockRandomSeed,
                RadiatingShockDensityFluctuationLevel, RadiatingShockInitializeWithKE,
                RadiatingShockUseSedovProfile, RadiatingShockSedovBlastRadius, RadiatingShockEnergy,
                RadiatingShockPressure, RadiatingShockKineticEnergyFraction, RadiatingShockRhoZero,
                RadiatingShockVelocityZero, RadiatingShockRandomSeedInitialize,
                RadiatingShockCenterPosition) == FAIL) {
          ENZO_FAIL("Error in RadiatingShockInitialize[Sub]Grid.");
        }

      RadiatingShockRandomSeedInitialize =
          1;  // random number generator is now seeded - don't do it for topgrid
    } else {
      enzo::print("RadiatingShock: single grid start-up.\n");
    }
  }

  /* set up subgrids from level 1 to max refinement level -1 */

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
  } else if (TopGrid.GridData->RadiatingShockInitializeGrid(
                 dr, RadiatingShockInnerDensity, RadiatingShockInnerTotalEnergy,
                 RadiatingShockUseDensityFluctuations, RadiatingShockRandomSeed,
                 RadiatingShockDensityFluctuationLevel, RadiatingShockInitializeWithKE,
                 RadiatingShockUseSedovProfile, RadiatingShockSedovBlastRadius,
                 RadiatingShockEnergy, RadiatingShockPressure, RadiatingShockKineticEnergyFraction,
                 RadiatingShockRhoZero, RadiatingShockVelocityZero,
                 RadiatingShockRandomSeedInitialize, RadiatingShockCenterPosition) == FAIL) {
    ENZO_FAIL("Error in RadiatingShockInitializeGrid.");
  }

  // Step 6: Register uniform-grid baryon field labels and units.

  enzo::init::RegisterUniformGridDataLabels(MetaData.TopGridRank);

  // Step 7: Write resolved blast and chemistry parameters to Outfptr on ROOT_PROCESSOR.

  if (MyProcessorNumber == ROOT_PROCESSOR) {
    enzo::print(Outfptr, "RadiatingShockInnerDensity         = {:f}\n", RadiatingShockInnerDensity);
    enzo::print(Outfptr, "RadiatingShockOuterDensity         = {:f}\n", RadiatingShockOuterDensity);
    enzo::print(Outfptr, "RadiatingShockPressure        = {:f}\n", RadiatingShockPressure);
    enzo::print(Outfptr, "RadiatingShockEnergy          = {:f}\n", RadiatingShockEnergy);
    enzo::print(Outfptr, "RadiatingShockInnerPressure   = {:f}\n", RadiatingShockInnerPressure);

    enzo::print(Outfptr, "RadiatingShockUseDensityFluctuations   = {}\n",
                RadiatingShockUseDensityFluctuations);
    enzo::print(Outfptr, "RadiatingShockRandomSeed   = {}\n", RadiatingShockRandomSeed);
    enzo::print(Outfptr, "RadiatingShockDensityFluctuationLevel   = {:f}\n",
                RadiatingShockDensityFluctuationLevel);
    enzo::print(Outfptr, "RadiatingShockInitializeWithKE = {}\n", RadiatingShockInitializeWithKE);
    enzo::print(Outfptr, "RadiatingShockUseSedovProfile = {}\n", RadiatingShockUseSedovProfile);

    enzo::print(Outfptr, "RadiatingShockSedovBlastRadius = {:f}\n", RadiatingShockSedovBlastRadius);

    enzo::print(Outfptr, "RadiatingShockKineticEnergyFraction = {:f}\n",
                RadiatingShockKineticEnergyFraction);

    enzo::print(Outfptr, "RadiatingShockCenterPosition = {:f} {:f} {:f}\n",
                RadiatingShockCenterPosition[0], RadiatingShockCenterPosition[1],
                RadiatingShockCenterPosition[2]);

    enzo::print(Outfptr, "RadiatingShockSpreadOverNumZones  = {:f}\n",
                RadiatingShockSpreadOverNumZones);

    // Bulk H mass fraction and D/H mass ratio.
    enzo::print(Outfptr, "TestProblemHydrogenFractionByMass = {:f}\n",
                TestProblemData.HydrogenFractionByMass);
    enzo::print(Outfptr, "TestProblemDeuteriumToHydrogenRatio = {:f}\n",
                TestProblemData.DeuteriumToHydrogenRatio);

    // Inner heated-region H, He, and D species fractions.
    enzo::print(Outfptr, "TestProblemInitialHIFractionInner  = {:f}\n",
                TestProblemData.HI_Fraction_Inner);
    enzo::print(Outfptr, "TestProblemInitialHIIFractionInner  = {:f}\n",
                TestProblemData.HII_Fraction_Inner);
    enzo::print(Outfptr, "TestProblemInitialHeIFractionInner  = {:f}\n",
                TestProblemData.HeI_Fraction_Inner);
    enzo::print(Outfptr, "TestProblemInitialHeIIFractionInner  = {:f}\n",
                TestProblemData.HeII_Fraction_Inner);
    enzo::print(Outfptr, "TestProblemInitialHeIIIFractionInner  = {:f}\n",
                TestProblemData.HeIII_Fraction_Inner);
    enzo::print(Outfptr, "TestProblemInitialHMFractionInner  = {:f}\n",
                TestProblemData.HM_Fraction_Inner);
    enzo::print(Outfptr, "TestProblemInitialH2IFractionInner  = {:f}\n",
                TestProblemData.H2I_Fraction_Inner);
    enzo::print(Outfptr, "TestProblemInitialH2IIFractionInner  = {:f}\n",
                TestProblemData.H2II_Fraction_Inner);

    enzo::print(Outfptr, "TestProblemInitialDIFractionInner  = {:f}\n",
                TestProblemData.DI_Fraction_Inner);
    enzo::print(Outfptr, "TestProblemInitialDIIFractionInner  = {:f}\n",
                TestProblemData.DII_Fraction_Inner);
    enzo::print(Outfptr, "TestProblemInitialHDIFractionInner  = {:f}\n",
                TestProblemData.HDI_Fraction_Inner);

    // Inner-region C, O, Si, and molecular species fractions for Glover chemistry.
    enzo::print(Outfptr, "TestProblemInitialCOIFractionInner  = {:f}\n",
                TestProblemData.COI_Fraction_Inner);
    enzo::print(Outfptr, "TestProblemInitialCIFractionInner  = {:f}\n",
                TestProblemData.CI_Fraction_Inner);
    enzo::print(Outfptr, "TestProblemInitialCIIFractionInner  = {:f}\n",
                TestProblemData.CII_Fraction_Inner);
    enzo::print(Outfptr, "TestProblemInitialOIFractionInner  = {:f}\n",
                TestProblemData.OI_Fraction_Inner);
    enzo::print(Outfptr, "TestProblemInitialOIIFractionInner  = {:f}\n",
                TestProblemData.OII_Fraction_Inner);
    enzo::print(Outfptr, "TestProblemInitialSiIFractionInner  = {:f}\n",
                TestProblemData.SiI_Fraction_Inner);
    enzo::print(Outfptr, "TestProblemInitialSiIIFractionInner  = {:f}\n",
                TestProblemData.SiII_Fraction_Inner);
    enzo::print(Outfptr, "TestProblemInitialSiIIIFractionInner  = {:f}\n",
                TestProblemData.SiIII_Fraction_Inner);
    enzo::print(Outfptr, "TestProblemInitialCHIFractionInner  = {:f}\n",
                TestProblemData.CHI_Fraction_Inner);
    enzo::print(Outfptr, "TestProblemInitialCH2IFractionInner  = {:f}\n",
                TestProblemData.CH2I_Fraction_Inner);
    enzo::print(Outfptr, "TestProblemInitialCH3IIFractionInner  = {:f}\n",
                TestProblemData.CH3II_Fraction_Inner);
    enzo::print(Outfptr, "TestProblemInitialC2IFractionInner  = {:f}\n",
                TestProblemData.C2I_Fraction_Inner);
    enzo::print(Outfptr, "TestProblemInitialHCOIIFractionInner  = {:f}\n",
                TestProblemData.HCOII_Fraction_Inner);
    enzo::print(Outfptr, "TestProblemInitialOHIFractionInner  = {:f}\n",
                TestProblemData.OHI_Fraction_Inner);
    enzo::print(Outfptr, "TestProblemInitialH2OIFractionInner  = {:f}\n",
                TestProblemData.H2OI_Fraction_Inner);
    enzo::print(Outfptr, "TestProblemInitialO2IFractionInner  = {:f}\n",
                TestProblemData.O2I_Fraction_Inner);

    // Ambient-medium H, He, and D species fractions.
    enzo::print(Outfptr, "TestProblemInitialHIFraction  = {:f}\n", TestProblemData.HI_Fraction);
    enzo::print(Outfptr, "TestProblemInitialHIIFraction  = {:f}\n", TestProblemData.HII_Fraction);
    enzo::print(Outfptr, "TestProblemInitialHeIFraction  = {:f}\n", TestProblemData.HeI_Fraction);
    enzo::print(Outfptr, "TestProblemInitialHeIIFraction  = {:f}\n", TestProblemData.HeII_Fraction);
    enzo::print(Outfptr, "TestProblemInitialHeIIIFraction  = {:f}\n",
                TestProblemData.HeIII_Fraction);
    enzo::print(Outfptr, "TestProblemInitialHMFraction  = {:f}\n", TestProblemData.HM_Fraction);
    enzo::print(Outfptr, "TestProblemInitialH2IFraction  = {:f}\n", TestProblemData.H2I_Fraction);
    enzo::print(Outfptr, "TestProblemInitialH2IIFraction  = {:f}\n", TestProblemData.H2II_Fraction);

    enzo::print(Outfptr, "TestProblemInitialDIFraction  = {:f}\n", TestProblemData.DI_Fraction);
    enzo::print(Outfptr, "TestProblemInitialDIIFraction  = {:f}\n", TestProblemData.DII_Fraction);
    enzo::print(Outfptr, "TestProblemInitialHDIFraction  = {:f}\n", TestProblemData.HDI_Fraction);

    // Ambient-medium C, O, Si, and molecular species fractions for Glover chemistry.
    enzo::print(Outfptr, "TestProblemInitialCOIFraction  = {:f}\n", TestProblemData.COI_Fraction);
    enzo::print(Outfptr, "TestProblemInitialCIFraction  = {:f}\n", TestProblemData.CI_Fraction);
    enzo::print(Outfptr, "TestProblemInitialCIIFraction  = {:f}\n", TestProblemData.CII_Fraction);
    enzo::print(Outfptr, "TestProblemInitialOIFraction  = {:f}\n", TestProblemData.OI_Fraction);
    enzo::print(Outfptr, "TestProblemInitialOIIFraction  = {:f}\n", TestProblemData.OII_Fraction);
    enzo::print(Outfptr, "TestProblemInitialSiIFraction  = {:f}\n", TestProblemData.SiI_Fraction);
    enzo::print(Outfptr, "TestProblemInitialSiIIFraction  = {:f}\n", TestProblemData.SiII_Fraction);
    enzo::print(Outfptr, "TestProblemInitialSiIIIFraction  = {:f}\n",
                TestProblemData.SiIII_Fraction);
    enzo::print(Outfptr, "TestProblemInitialCHIFraction  = {:f}\n", TestProblemData.CHI_Fraction);
    enzo::print(Outfptr, "TestProblemInitialCH2IFraction  = {:f}\n", TestProblemData.CH2I_Fraction);
    enzo::print(Outfptr, "TestProblemInitialCH3IIFraction  = {:f}\n",
                TestProblemData.CH3II_Fraction);
    enzo::print(Outfptr, "TestProblemInitialC2IFraction  = {:f}\n", TestProblemData.C2I_Fraction);
    enzo::print(Outfptr, "TestProblemInitialHCOIIFraction  = {:f}\n",
                TestProblemData.HCOII_Fraction);
    enzo::print(Outfptr, "TestProblemInitialOHIFraction  = {:f}\n", TestProblemData.OHI_Fraction);
    enzo::print(Outfptr, "TestProblemInitialH2OIFraction  = {:f}\n", TestProblemData.H2OI_Fraction);
    enzo::print(Outfptr, "TestProblemInitialO2IFraction  = {:f}\n", TestProblemData.O2I_Fraction);

    // Metallicity, mass-injection masses (solar masses), and multi-metal tracer fractions.
    enzo::print(Outfptr, "TestProblemUseMetallicityField  = {}\n",
                TestProblemData.UseMetallicityField);
    enzo::print(Outfptr, "TestProblemInitialMetallicityFraction  = {:f}\n",
                TestProblemData.MetallicityField_Fraction);

    enzo::print(Outfptr, "TestProblemUseMassInjection  = {}\n", TestProblemData.UseMassInjection);
    enzo::print(Outfptr, "TestProblemInitialHydrogenMass  = {:e}\n",
                TestProblemData.InitialHydrogenMass);
    enzo::print(Outfptr, "TestProblemInitialDeuteriumMass  = {:e}\n",
                TestProblemData.InitialDeuteriumMass);
    enzo::print(Outfptr, "TestProblemInitialHeliumMass  = {:e}\n",
                TestProblemData.InitialHeliumMass);
    enzo::print(Outfptr, "TestProblemInitialMetalMass  = {:e}\n", TestProblemData.InitialMetalMass);

    enzo::print(Outfptr, "TestProblemMultiMetals  = {}\n", TestProblemData.MultiMetals);
    enzo::print(Outfptr, "TestProblemInitialMultiMetalsField1Fraction  = {:f}\n",
                TestProblemData.MultiMetalsField1_Fraction);
    enzo::print(Outfptr, "TestProblemInitialMultiMetalsField2Fraction  = {:f}\n",
                TestProblemData.MultiMetalsField2_Fraction);

  }  //   if (MyProcessorNumber == ROOT_PROCESSOR)

  return SUCCESS;
}
