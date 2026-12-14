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
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "Hierarchy.h"
#include "TopGridData.h"

Eint OneZoneFreefallTestInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid,
                                   TopGridData &MetaData) {
  enzo::print(stderr, "Initializing one-zone free-fall test.\n");

  const char *DensName = "Density";
  const char *TEName = "TotalEnergy";
  const char *GEName = "GasEnergy";
  const char *Vel1Name = "x-velocity";
  const char *Vel2Name = "y-velocity";
  const char *Vel3Name = "z-velocity";
  const char *ElectronName = "Electron_Density";
  const char *HIName = "HI_Density";
  const char *HIIName = "HII_Density";
  const char *HeIName = "HeI_Density";
  const char *HeIIName = "HeII_Density";
  const char *HeIIIName = "HeIII_Density";
  const char *HMName = "HM_Density";
  const char *H2IName = "H2I_Density";
  const char *H2IIName = "H2II_Density";
  const char *DIName = "DI_Density";
  const char *DIIName = "DII_Density";
  const char *HDIName = "HDI_Density";
  const char *MetalName = "Metal_Density";
  const char *ExtraNames[2] = {"Z_Field1", "Z_Field2"};

  /* parameter declarations */

  /* local declarations */

  char line[MAX_LINE_LENGTH];
  Eint i, j, dim, ret;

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

  Eint comment_count = 0;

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

    ret += enzo::read_param(line, "TestProblemHydrogenFractionByMass",
                            TestProblemData.HydrogenFractionByMass);
    ret += enzo::read_param(line, "TestProblemDeuteriumToHydrogenRatio",
                            TestProblemData.DeuteriumToHydrogenRatio);
    ret += enzo::read_param(line, "TestProblemInitialHIFraction", TestProblemData.HI_Fraction);
    ret += enzo::read_param(line, "TestProblemInitialHIIFraction", TestProblemData.HII_Fraction);
    ret += enzo::read_param(line, "TestProblemInitialHeIFraction", TestProblemData.HeI_Fraction);
    ret += enzo::read_param(line, "TestProblemInitialHeIIFraction", TestProblemData.HeII_Fraction);
    ret +=
        enzo::read_param(line, "TestProblemInitialHeIIIFraction", TestProblemData.HeIII_Fraction);
    ret +=
        enzo::read_param(line, "TestProblemInitialHeIIIIFraction", TestProblemData.HeIII_Fraction);
    ret += enzo::read_param(line, "TestProblemInitialHMFraction", TestProblemData.HM_Fraction);
    ret += enzo::read_param(line, "TestProblemInitialH2IFraction", TestProblemData.H2I_Fraction);
    ret += enzo::read_param(line, "TestProblemInitialH2IIFraction", TestProblemData.H2II_Fraction);
    ret += enzo::read_param(line, "TestProblemInitialDIFraction", TestProblemData.DI_Fraction);
    ret += enzo::read_param(line, "TestProblemInitialDIIFraction", TestProblemData.DII_Fraction);
    ret += enzo::read_param(line, "TestProblemInitialHDIFraction", TestProblemData.HDI_Fraction);
    ret += enzo::read_param(line, "TestProblemUseMetallicityField",
                            TestProblemData.UseMetallicityField);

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

  /* set up field names and units -- NOTE: these absolutely MUST be in 
     the same order that they are in Grid_InitializeUniformGrids.C, or 
     else you'll find out that data gets written into incorrectly-named
     fields.  Just FYI. */

  i = 0;
  DataLabel[i++] = DensName;
  DataLabel[i++] = TEName;
  if (DualEnergyFormalism)
    DataLabel[i++] = GEName;
  DataLabel[i++] = Vel1Name;

  if (MetaData.TopGridRank > 1)
    DataLabel[i++] = Vel2Name;

  if (MetaData.TopGridRank > 2)
    DataLabel[i++] = Vel3Name;

  if (TestProblemData.MultiSpecies) {
    DataLabel[i++] = ElectronName;
    DataLabel[i++] = HIName;
    DataLabel[i++] = HIIName;
    DataLabel[i++] = HeIName;
    DataLabel[i++] = HeIIName;
    DataLabel[i++] = HeIIIName;
    if (TestProblemData.MultiSpecies > 1) {
      DataLabel[i++] = HMName;
      DataLabel[i++] = H2IName;
      DataLabel[i++] = H2IIName;
    }
    if (TestProblemData.MultiSpecies > 2) {
      DataLabel[i++] = DIName;
      DataLabel[i++] = DIIName;
      DataLabel[i++] = HDIName;
    }
  }

  if (TestProblemData.UseMetallicityField) {
    DataLabel[i++] = MetalName;

    if (TestProblemData.MultiMetals) {
      DataLabel[i++] = ExtraNames[0];
      DataLabel[i++] = ExtraNames[1];
    }
  }

  for (j = 0; j < i; j++)
    DataUnits[j] = NULL;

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
