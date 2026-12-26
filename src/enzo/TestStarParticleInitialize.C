/***********************************************************************
/
/  INITIALIZE A STAR PARTICLE TEST
/
/  written by: Greg Bryan
/  date:       June, 2012
/  modified1:
/
/  PURPOSE:
/    Initialize a star particle test in a uniform medium.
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
#include "ActiveParticle.h"
#include "EnzoProblemInitHelpers.h"
#include "phys_constants.h"

// Initializes the star-particle test problem in a uniform background medium on the
// host CPU. Parses TestStarParticle* parameters from fptr (converting positive
// TestStarParticleTemperature from K to code specific energy via GetUnits at t = 0),
// enables the SmartStar active particle type when requested, sets up the uniform
// grid and initial star/active particle via TestStarParticleInitializeGrid (possibly
// updating Initialdt), registers uniform-grid field labels, and logs parameters on
// ROOT_PROCESSOR. All MPI ranks execute the read and grid setup.
int TestStarParticleInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid,
                               TopGridData &MetaData, Real *Initialdt) {
  /* declarations */

  char line[MAX_LINE_LENGTH];
  int ret;

  /* Error check. */

  /* set default parameters */

  Real TestStarParticleDensity = 1.0;
  Real TestStarParticleEnergy = 1.0;
  Real TestStarParticleTemperature = FLOAT_UNDEFINED;
  Real TestStarParticleVelocity[3] = {0.0, 0.0, 0.0};
  FLOAT TestStarParticleStarVelocity[3] = {0.0, 0.0, 0.0};
  FLOAT TestStarParticleStarPosition[3] = {0.5, 0.5, 0.5};
  Real TestStarParticleBField[3] = {0.0, 0.0, 0.0};
  Real TestStarParticleStarMass = 100.0;
  int TestStarParticleUseSmartStar = 0;
  Real TestStarParticleSmartStarAge = 0.0;  // Myr
  int TestStarParticleIsothermalSphere = 0;
  int TestProblemUseMetallicityField = 1;
  Real TestProblemInitialMetallicityFraction = 2e-3;  // 0.1 Zsun

  TestProblemData.MultiSpecies = MultiSpecies;
  TestProblemData.UseMetallicityField = TestProblemUseMetallicityField;
  TestProblemData.MetallicityField_Fraction = TestProblemInitialMetallicityFraction;

  /* read input from file */

  while (fgets(line, MAX_LINE_LENGTH, fptr) != NULL) {
    ret = 0;

    /* read parameters */

    ret += enzo::read_param(line, "TestStarParticleDensity", TestStarParticleDensity);
    ret += enzo::read_param(line, "TestStarParticleEnergy", TestStarParticleEnergy);
    ret += enzo::read_param(line, "TestStarParticleTemperature", TestStarParticleTemperature);
    ret += enzo::read_param(line, "TestStarParticleStarMass", TestStarParticleStarMass);
    ret += enzo::read_param_array(line, "TestStarParticleStarVelocity",
                                  TestStarParticleStarVelocity, 3);
    ret += enzo::read_param_array(line, "TestStarParticleStarPosition",
                                  TestStarParticleStarPosition, 3);
    ret += enzo::read_param(line, "TestStarParticleUseSmartStar", TestStarParticleUseSmartStar);
    ret += enzo::read_param(line, "TestStarParticleSmartStarAge", TestStarParticleSmartStarAge);
    ret += enzo::read_param(line, "TestStarParticleIsothermalSphere",
                            TestStarParticleIsothermalSphere);
    ret += enzo::init::ReadTestProblemChemistryParam(line);

    /* if the line is suspicious, issue a warning */

    if (ret == 0 && strstr(line, "=") && strstr(line, "TestStarParticle") && line[0] != '#')
      enzo::print(stderr, "warning: the following parameter line was not interpreted:\n{}\n", line);

  }  // end input from parameter file

  Real TemperatureUnits = 1, DensityUnits = 1, LengthUnits = 1, VelocityUnits = 1, TimeUnits = 1;
  GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits, 0.0);

  if (TestStarParticleUseSmartStar) {
    bool already_enabled = false;
    for (int ap_idx = 0; ap_idx < EnabledActiveParticlesCount; ap_idx++) {
      if (EnabledActiveParticles[ap_idx]->GetEnabledParticleName() == "SmartStar") {
        already_enabled = true;
        break;
      }
    }
    if (!already_enabled) {
      char ss_name[] = "SmartStar";
      if (MyProcessorNumber == ROOT_PROCESSOR) {
        enzo::print(stdout, "Enabling active particle type {}\n", ss_name);
      }
      EnableActiveParticleType(ss_name);
    }
    ActiveParticleDensityThreshold = huge_number;  // effectively turn off formation
  }

  if (TestStarParticleTemperature > Real(0.0)) {
    TestStarParticleEnergy = TestStarParticleTemperature / TemperatureUnits / ((Gamma - 1.0) * Mu);
  }

  /* set up uniform grid as of before explosion */

  if (TopGrid.GridData->InitializeUniformGrid(TestStarParticleDensity, TestStarParticleEnergy,
                                              TestStarParticleEnergy, TestStarParticleVelocity,
                                              TestStarParticleBField) == FAIL)
    ENZO_FAIL("Error in InitializeUniformGrid.");

  if (TopGrid.GridData->TestStarParticleInitializeGrid(
          TestStarParticleStarMass, Initialdt, TestStarParticleStarVelocity,
          TestStarParticleStarPosition, TestStarParticleIsothermalSphere,
          TestStarParticleUseSmartStar, TestStarParticleSmartStarAge) == FAIL)
    ENZO_FAIL("Error in TestStarParticleInitializeGrid.\n");

  /* set up field names and units */

  enzo::init::RegisterUniformGridDataLabels(MetaData.TopGridRank);

  /* Write parameters to parameter output file */

  if (MyProcessorNumber == ROOT_PROCESSOR) {
    enzo::print(Outfptr, "TestStarParticleDensity = {:f}\n", TestStarParticleDensity);
    enzo::print(Outfptr, "TestStarParticleEnergy = {:f}\n", TestStarParticleEnergy);
    enzo::print(Outfptr, "TestStarParticleTemperature = {:f}\n", TestStarParticleTemperature);
    enzo::print(Outfptr, "MetallicityField_Fraction = {:f}\n",
                TestProblemData.MetallicityField_Fraction);
    enzo::print(Outfptr, "TestStarParticleUseSmartStar = {}\n", TestStarParticleUseSmartStar);
    enzo::print(Outfptr, "TestStarParticleSmartStarAge = {:f}\n", TestStarParticleSmartStarAge);
    enzo::print(Outfptr, "TestStarParticleIsothermalSphere = {}\n",
                TestStarParticleIsothermalSphere);
  }

  enzo::print(stderr, "TestStarParticleDensity = {:f}\n", TestStarParticleDensity);
  enzo::print(stderr, "TestStarParticleEnergy = {:f}\n", TestStarParticleEnergy);
  enzo::print(stderr, "TestStarParticleTemperature = {:f}\n", TestStarParticleTemperature);
  enzo::print(stderr, "TestStarParticleUseSmartStar = {}\n", TestStarParticleUseSmartStar);
  enzo::print(stderr, "TestStarParticleSmartStarAge = {:f}\n", TestStarParticleSmartStarAge);
  enzo::print(stderr, "MetallicityField_Fraction = {:f}\n",
              TestProblemData.MetallicityField_Fraction);

  return SUCCESS;
}
