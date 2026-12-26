/***********************************************************************
/
/  INITIALIZE ONE-ZONE FREE-FALL TEST PROBLEM
/
/  written by: Britton Smith
/  date:       JANUARY 2009
/  modified1:  
/
/  PURPOSE: Test chemistry and cooling in free-fall collapse.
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

/*
 * Initialize the one-zone free-fall collapse chemistry and cooling test in code units.
 * Disables AMR (MaximumRefinementLevel = 0), reads density, energy/metallicity bounds, and
 * TestProblemData chemistry parameters from fptr, sets periodic boundaries and free-fall
 * timescale constant, populates TopGrid, registers cooling-test fields, and logs to Outfptr.
 */
int OneZoneFreefallTestInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid,
                                  TopGridData &MetaData) {
  enzo::print(stderr, "Initializing one-zone free-fall test.\n");

  /* local declarations */

  char line[MAX_LINE_LENGTH];
  int dim, ret;

  MaximumRefinementLevel = 0;

  Real OneZoneFreefallTestInitialDensity = 1.0;
  Real OneZoneFreefallTestMinimumEnergy = 10.0;
  Real OneZoneFreefallTestMaximumEnergy = 1000.0;
  Real OneZoneFreefallTestMinimumMetallicity = 1e-6;
  Real OneZoneFreefallTestMaximumMetallicity = 1e-2;
  TestProblemData.OneZoneFreefallTimestepFraction = 1e-3;
  TestProblemData.OneZoneFreefallUseEffectiveGamma = FALSE;

  //   /* set no subgrids by default. */

  TestProblemData.MultiSpecies =
      MultiSpecies;  // set this from global data (kind of a hack, but necessary)
  TestProblemData.MultiMetals = MultiMetals;

  /* read input from file */

  int comment_count = 0;

  while ((fgets(line, MAX_LINE_LENGTH, fptr) != NULL) && (comment_count < 2)) {
    ret = 0;

    /* read parameters specifically for constant density problem */

    /* read in more general test parameters to set species, turn on color fields, etc. */
    ret += enzo::read_param(line, "OneZoneFreefallTestInitialDensity",
                            OneZoneFreefallTestInitialDensity);
    ret += enzo::read_param(line, "OneZoneFreefallTestMinimumEnergy",
                            OneZoneFreefallTestMinimumEnergy);
    ret += enzo::read_param(line, "OneZoneFreefallTestMaximumEnergy",
                            OneZoneFreefallTestMaximumEnergy);
    ret += enzo::read_param(line, "OneZoneFreefallTestMinimumMetallicity",
                            OneZoneFreefallTestMinimumMetallicity);
    ret += enzo::read_param(line, "OneZoneFreefallTestMaximumMetallicity",
                            OneZoneFreefallTestMaximumMetallicity);
    ret += enzo::read_param(line, "OneZoneFreefallTimestepFraction",
                            TestProblemData.OneZoneFreefallTimestepFraction);
    ret += enzo::read_param(line, "OneZoneFreefallUseEffectiveGamma",
                            TestProblemData.OneZoneFreefallUseEffectiveGamma);

    ret += enzo::init::ReadTestProblemChemistryParam(line);

    if (strstr(line, "\"\"\""))
      comment_count++;

    /* if the line is suspicious, issue a warning */

    if (ret == 0 && strstr(line, "=") &&
        (strstr(line, "CoolingDensity") || strstr(line, "TestProblem")) && line[0] != '#' &&
        MyProcessorNumber == ROOT_PROCESSOR)
      enzo::print(stderr, "*** warning: the following parameter line was not interpreted:\n{}\n",
                  line);

  }  // end input from parameter file

  /* Set constant for analytical free-fall collapse. */
  TestProblemData.OneZoneFreefallConstant = pow(OneZoneFreefallTestInitialDensity, -0.5);

  Real DensityUnits = 1, LengthUnits = 1, TemperatureUnits = 1, TimeUnits = 1, VelocityUnits = 1;

  if (GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits, 0.0) ==
      FAIL) {
    ENZO_FAIL("Error in GetUnits.\n");
  }

  /* set the periodic boundaries */

  for (dim = 0; dim < MetaData.TopGridRank; dim++) {
    MetaData.LeftFaceBoundaryCondition[dim] = periodic;
    MetaData.RightFaceBoundaryCondition[dim] = periodic;
  }

  //  /* set up grid */

  if (TopGrid.GridData->OneZoneFreefallTestInitializeGrid(
          OneZoneFreefallTestInitialDensity, OneZoneFreefallTestMinimumEnergy,
          OneZoneFreefallTestMaximumEnergy, OneZoneFreefallTestMinimumMetallicity,
          OneZoneFreefallTestMaximumMetallicity) == FAIL) {
    ENZO_FAIL("Error in OneZoneFreefallTestInitializeGrid.");
  }

  /* set up field names and units */

  enzo::init::RegisterGlobalFieldSchema(
      enzo::init::BuildCoolingTestFieldSchema(MetaData.TopGridRank), false);

  /* Write parameters to parameter output file */

  if (MyProcessorNumber == ROOT_PROCESSOR) {
    enzo::print(Outfptr, "OneZoneFreefallTestInitialDensity = {:f}\n",
                OneZoneFreefallTestInitialDensity);
    enzo::print(Outfptr, "OneZoneFreefallTestMinimumEnergy = {:f}\n",
                OneZoneFreefallTestMinimumEnergy);
    enzo::print(Outfptr, "OneZoneFreefallTestMaximumEnergy = {:f}\n",
                OneZoneFreefallTestMaximumEnergy);
    enzo::print(Outfptr, "OneZoneFreefallTestMinimumMetallicity = {:f}\n",
                OneZoneFreefallTestMinimumMetallicity);
    enzo::print(Outfptr, "OneZoneFreefallTestMaximumMetallicity = {:f}\n",
                OneZoneFreefallTestMaximumMetallicity);
    enzo::print(Outfptr, "OneZoneFreefallTimestepFraction = {:f}\n",
                TestProblemData.OneZoneFreefallTimestepFraction);
    enzo::print(Outfptr, "OneZoneFreefallUseEffectiveGamma = {:f}\n",
                TestProblemData.OneZoneFreefallUseEffectiveGamma);

    enzo::print(Outfptr, "TestProblemHydrogenFractionByMass = {:f}\n",
                TestProblemData.HydrogenFractionByMass);
    enzo::print(Outfptr, "TestProblemDeuteriumToHydrogenRatio = {:f}\n",
                TestProblemData.DeuteriumToHydrogenRatio);
    enzo::print(Outfptr, "TestProblemInitialHIFraction  = {:f}\n", TestProblemData.HI_Fraction);
    enzo::print(Outfptr, "TestProblemInitialHIIFraction  = {:f}\n", TestProblemData.HII_Fraction);
    enzo::print(Outfptr, "TestProblemInitialHeIFraction  = {:f}\n", TestProblemData.HeI_Fraction);
    enzo::print(Outfptr, "TestProblemInitialHeIIFraction  = {:f}\n", TestProblemData.HeII_Fraction);
    enzo::print(Outfptr, "TestProblemInitialHeIIIIFraction  = {:f}\n",
                TestProblemData.HeIII_Fraction);
    enzo::print(Outfptr, "TestProblemInitialHMFraction  = {:f}\n", TestProblemData.HM_Fraction);
    enzo::print(Outfptr, "TestProblemInitialH2IFraction  = {:f}\n", TestProblemData.H2I_Fraction);
    enzo::print(Outfptr, "TestProblemInitialH2IIFraction  = {:f}\n", TestProblemData.H2II_Fraction);
    enzo::print(Outfptr, "TestProblemInitialDIFraction  = {:f}\n", TestProblemData.DI_Fraction);
    enzo::print(Outfptr, "TestProblemInitialDIIFraction  = {:f}\n", TestProblemData.DII_Fraction);
    enzo::print(Outfptr, "TestProblemInitialHDIFraction  = {:f}\n", TestProblemData.HDI_Fraction);
    enzo::print(Outfptr, "TestProblemUseMetallicityField  = {}\n",
                TestProblemData.UseMetallicityField);

  }  //   if (MyProcessorNumber == ROOT_PROCESSOR)

  return SUCCESS;
}
