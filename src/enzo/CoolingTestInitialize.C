/***********************************************************************
/
/  INITIALIZE COOLING TEST PROBLEM
/
/  written by: Britton Smith
/  date:       JANUARY 2009
/  modified1:  
/
/  PURPOSE: Test cooling methods without hydrodynamics.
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

// Initializes the single-grid radiative cooling test without hydrodynamics.
// Reads CoolingTest* and TestProblem* parameters from fptr, enforces Mu = 0.6 and
// TestProblemData.UseMetallicityField = 1, sets periodic boundaries on MetaData,
// populates TopGrid via CoolingTestInitializeGrid(), registers the cooling-test
// field schema, and writes initialized parameters to Outfptr on ROOT_PROCESSOR.
int CoolingTestInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid,
                          TopGridData &MetaData) {
  enzo::print(stderr, "Initializing cooling test.\n");

  /* local declarations */

  char line[MAX_LINE_LENGTH];
  int dim, ret;

  MaximumRefinementLevel = 0;

  // Disable AMR refinement for this single-grid cooling test.

  TestProblemData.MultiSpecies =
      MultiSpecies;  // set this from global data (kind of a hack, but necessary)

  /* read input from file */

  int comment_count = 0;

  while ((fgets(line, MAX_LINE_LENGTH, fptr) != NULL) && (comment_count < 2)) {
    ret = 0;

    // Read cooling-test bounds and general chemistry/species test parameters.
    ret += enzo::read_param(line, "CoolingTestMinimumHNumberDensity",
                            TestProblemData.MinimumHNumberDensity);
    ret += enzo::read_param(line, "CoolingTestMaximumHNumberDensity",
                            TestProblemData.MaximumHNumberDensity);
    ret +=
        enzo::read_param(line, "CoolingTestMinimumMetallicity", TestProblemData.MinimumMetallicity);
    ret +=
        enzo::read_param(line, "CoolingTestMaximumMetallicity", TestProblemData.MaximumMetallicity);
    ret +=
        enzo::read_param(line, "CoolingTestMinimumTemperature", TestProblemData.MinimumTemperature);
    ret +=
        enzo::read_param(line, "CoolingTestMaximumTemperature", TestProblemData.MaximumTemperature);

    ret += enzo::read_param(line, "CoolingTestResetEnergies", TestProblemData.ResetEnergies);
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

  /* error checking */
  if (Mu != Real(0.6)) {
    if (MyProcessorNumber == ROOT_PROCESSOR)
      enzo::print(
          stderr,
          "warning: mu = 0.6 assumed in initialization; setting Mu = 0.6 for consistency.\n");
    Mu = 0.6;
  }

  // Use metallicity field.
  TestProblemData.UseMetallicityField = 1;

  Real DensityUnits = 1, LengthUnits = 1, TemperatureUnits = 1, TimeUnits = 1, VelocityUnits = 1;

  if (GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits, 0.0) ==
      FAIL) {
    enzo::print(stderr, "Error in GetUnits.\n");
    return FAIL;
  }

  /* set the periodic boundaries */

  for (dim = 0; dim < MetaData.TopGridRank; dim++) {
    MetaData.LeftFaceBoundaryCondition[dim] = periodic;
    MetaData.RightFaceBoundaryCondition[dim] = periodic;
  }

  // Populate the root grid with density, temperature, metallicity, and species.

  if (TopGrid.GridData->CoolingTestInitializeGrid() == FAIL) {
    enzo::print(stderr, "Error in InitializeCoolingTestGrid.\n");
    return FAIL;
  }

  /* set up field names and units */

  enzo::init::RegisterGlobalFieldSchema(
      enzo::init::BuildCoolingTestFieldSchema(MetaData.TopGridRank), false);

  /* Write parameters to parameter output file */

  if (MyProcessorNumber == ROOT_PROCESSOR) {
    enzo::print(Outfptr, "CoolingTestMinimumHNumberDensity = {:f}",
                TestProblemData.MinimumHNumberDensity);
    enzo::print(Outfptr, "CoolingTestMaximumHNumberDensity = {:f}",
                TestProblemData.MaximumHNumberDensity);
    enzo::print(Outfptr, "CoolingTestMinimumMetallicity = {:f}",
                TestProblemData.MinimumMetallicity);
    enzo::print(Outfptr, "CoolingTestMaximumMetallicity = {:f}",
                TestProblemData.MaximumMetallicity);
    enzo::print(Outfptr, "CoolingTestMinimumTemperature = {:f}",
                TestProblemData.MinimumTemperature);
    enzo::print(Outfptr, "CoolingTestMaximumTemperature = {:f}",
                TestProblemData.MaximumTemperature);

    enzo::print(Outfptr, "CoolingTestResetEnergies = {}", TestProblemData.ResetEnergies);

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

    enzo::print(Outfptr, "TestProblemUseMetallicityField  = {}\n",
                TestProblemData.UseMetallicityField);

  }  //   if (MyProcessorNumber == ROOT_PROCESSOR)

  return SUCCESS;
}
