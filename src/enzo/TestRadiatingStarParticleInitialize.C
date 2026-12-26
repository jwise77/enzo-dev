/***********************************************************************
/
/  INITIALIZE A RADIATING STAR PARTICLE TEST
/
/  written by: Greg Bryan
/  date:       June, 2012
/  modified1: Danielle Skinner
/  date:      July, 2022
/
/  PURPOSE:
/    Initialize a radiating Pop III star particle test in a uniform medium. 
/    Based on the Single Star Particle Test and Photon Test.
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

// Problem initializer for a single radiating Pop III star particle (TestStarParticleStarMass
// in solar masses) embedded in a uniform medium (TestStarParticleDensity and
// TestStarParticleEnergy in code units) with metallicity TestProblemData.MetallicityField_Fraction.
// Parses parameters from fptr, initializes TopGrid (returning Initialdt), and registers the
// photon-test baryon/metal schema. Executed redundantly on all MPI ranks; CPU-only setup.
int TestRadiatingStarParticleInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid,
                                        TopGridData &MetaData, Real *Initialdt) {
  /* declarations */

  char line[MAX_LINE_LENGTH];
  char *dummy = new char[MAX_LINE_LENGTH];
  int ret;
  dummy[0] = 0;

  /* Error check. */

  /* set default parameters */

  Real TestStarParticleDensity = 1.0;
  Real TestStarParticleEnergy = 1.0;
  Real TestStarParticleVelocity[3] = {0.0, 0.0, 0.0};
  FLOAT TestStarParticleStarVelocity[3] = {0.0, 0.0, 0.0};
  FLOAT TestStarParticleStarPosition[3] = {0.5, 0.5, 0.5};
  Real TestStarParticleStarMass = 100.0;
  int TestProblemUseMetallicityField = 1;
  Real TestProblemInitialMetallicityFraction = 2e-3;  // 0.1 Zsun

  TestProblemData.MultiSpecies = MultiSpecies;
  TestProblemData.UseMetallicityField = TestProblemUseMetallicityField;
  TestProblemData.MetallicityField_Fraction = TestProblemInitialMetallicityFraction;

  /* read input from file */

  rewind(fptr);
  while (fgets(line, MAX_LINE_LENGTH, fptr) != NULL) {
    ret = 0;

    /* read parameters */

    ret += enzo::read_param(line, "TestStarParticleDensity", TestStarParticleDensity);
    ret += enzo::read_param(line, "TestStarParticleEnergy", TestStarParticleEnergy);
    ret += enzo::read_param(line, "TestStarParticleStarMass", TestStarParticleStarMass);
    ret += enzo::read_param_array(line, "TestStarParticleStarVelocity",
                                  TestStarParticleStarVelocity, 3);
    ret += enzo::read_param_array(line, "TestStarParticleStarPosition",
                                  TestStarParticleStarPosition, 3);

    ret += enzo::read_param(line, "TestProblemUseMetallicityField",
                            TestProblemData.UseMetallicityField);
    ret += enzo::read_param(line, "TestProblemInitialMetallicityFraction",
                            TestProblemData.MetallicityField_Fraction);

    /* if the line is suspicious, issue a warning */

    if (ret == 0 && strstr(line, "=") && strstr(line, "TestStarParticle") && line[0] != '#')
      enzo::print(stderr, "warning: the following parameter line was not interpreted:\n{}\n", line);

  }  // end input from parameter file

  /* set up uniform grid as of before explosion */

  if (TopGrid.GridData->TestRadiatingStarParticleInitializeGrid(
          TestStarParticleStarMass, Initialdt, TestStarParticleStarVelocity,
          TestStarParticleStarPosition, TestStarParticleDensity, TestStarParticleEnergy,
          TestStarParticleVelocity) == FAIL)
    ENZO_FAIL("Error in TestRadiatingStarParticleInitializeGrid.\n");

  /* set up field names and units */

  enzo::init::RegisterGlobalFieldSchema(
      enzo::init::BuildPhotonTestFieldSchema(
          MetaData.TopGridRank, TestProblemData.UseMetallicityField != 0, "Metal_Density"),
      false);

  /* Write parameters to parameter output file */

  if (MyProcessorNumber == ROOT_PROCESSOR) {
    enzo::print(Outfptr, "TestStarParticleDensity = {:f}\n", TestStarParticleDensity);
    enzo::print(Outfptr, "TestStarParticleEnergy = {:f}\n", TestStarParticleEnergy);
    enzo::print(Outfptr, "MetallicityField_Fraction = {:f}\n",
                TestProblemData.MetallicityField_Fraction);
  }

  enzo::print(stderr, "TestStarParticleDensity = {:f}\n", TestStarParticleDensity);
  enzo::print(stderr, "TestStarParticleEnergy = {:f}\n", TestStarParticleEnergy);
  enzo::print(stderr, "MetallicityField_Fraction = {:f}\n",
              TestProblemData.MetallicityField_Fraction);

  return SUCCESS;
}
