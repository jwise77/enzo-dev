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
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "Hierarchy.h"
#include "TopGridData.h"

Eint TestStarParticleInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid,
                                TopGridData &MetaData, Real *Initialdt) {
  const char *DensName = "Density";
  const char *TEName = "TotalEnergy";
  const char *GEName = "GasEnergy";
  const char *Vel1Name = "x-velocity";
  const char *Vel2Name = "y-velocity";
  const char *Vel3Name = "z-velocity";
  const char *MetalName = "Metal_Density";
  const char *ElectronName = "Electron_Density";
  const char *HIName = "HI_Density";
  const char *HIIName = "HII_Density";
  const char *HeIName = "HeI_Density";
  const char *HeIIName = "HeII_Density";
  const char *HeIIIName = "HeIII_Density";

  /* declarations */

  char line[MAX_LINE_LENGTH];
  Eint ret;

  /* Error check. */

  /* set default parameters */

  Real TestStarParticleDensity = 1.0;
  Real TestStarParticleEnergy = 1.0;
  Real TestStarParticleVelocity[3] = {0.0, 0.0, 0.0};
  FLOAT TestStarParticleStarVelocity[3] = {0.0, 0.0, 0.0};
  FLOAT TestStarParticleStarPosition[3] = {0.5, 0.5, 0.5};
  Real TestStarParticleBField[3] = {0.0, 0.0, 0.0};
  Real TestStarParticleStarMass = 100.0;
  Eint TestProblemUseMetallicityField = 1;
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
    ret += enzo::read_param(line, "TestStarParticleStarMass", TestStarParticleStarMass);
    ret += enzo::read_param_array(line, "TestStarParticleStarVelocity",
                                  TestStarParticleStarVelocity, 3);
    ret += enzo::read_param_array(line, "TestStarParticleStarPosition",
                                  TestStarParticleStarPosition, 3);

    ret += enzo::read_param(line, "TestProblemUseMetallicityField",
                            TestProblemData.UseMetallicityField);
    ret += enzo::read_param(line, "TestProblemInitialMetallicityFraction",
                            TestProblemData.MetallicityField_Fraction);

    ret += enzo::read_param(line, "TestProblemInitialHIFraction", TestProblemData.HI_Fraction);
    ret += enzo::read_param(line, "TestProblemInitialHIIFraction", TestProblemData.HII_Fraction);
    ret += enzo::read_param(line, "TestProblemInitialHeIFraction", TestProblemData.HeI_Fraction);
    ret += enzo::read_param(line, "TestProblemInitialHeIIFraction", TestProblemData.HeII_Fraction);
    ret +=
        enzo::read_param(line, "TestProblemInitialHeIIIFraction", TestProblemData.HeIII_Fraction);
    ret +=
        enzo::read_param(line, "TestProblemInitialHeIIIIFraction", TestProblemData.HeIII_Fraction);
    ret += enzo::read_param(line, "TestProblemHydrogenFractionByMass",
                            TestProblemData.HydrogenFractionByMass);

    /* if the line is suspicious, issue a warning */

    if (ret == 0 && strstr(line, "=") && strstr(line, "TestStarParticle") && line[0] != '#')
      enzo::print(stderr, "warning: the following parameter line was not interpreted:\n{}\n", line);

  }  // end input from parameter file

  /* set up uniform grid as of before explosion */

  if (TopGrid.GridData->InitializeUniformGrid(TestStarParticleDensity, TestStarParticleEnergy,
                                              TestStarParticleEnergy, TestStarParticleVelocity,
                                              TestStarParticleBField) == FAIL)
    ENZO_FAIL("Error in InitializeUniformGrid.");

  if (TopGrid.GridData->TestStarParticleInitializeGrid(TestStarParticleStarMass, Initialdt,
                                                       TestStarParticleStarVelocity,
                                                       TestStarParticleStarPosition) == FAIL)
    ENZO_FAIL("Error in TestStarParticleInitializeGrid.\n");

  /* set up field names and units */

  Eint count = 0;
  DataLabel[count++] = DensName;
  DataLabel[count++] = TEName;
  if (DualEnergyFormalism)
    DataLabel[count++] = GEName;
  DataLabel[count++] = Vel1Name;
  if (MetaData.TopGridRank > 1 || HydroMethod > 2)
    DataLabel[count++] = Vel2Name;
  if (MetaData.TopGridRank > 2 || HydroMethod > 2)
    DataLabel[count++] = Vel3Name;
  if (UseMHD) {
    DataLabel[count++] = "Bx";
    DataLabel[count++] = "By";
    DataLabel[count++] = "Bz";
    if (HydroMethod == MHD_RK)
      DataLabel[count++] = "Phi";
    if (UsePoissonDivergenceCleaning)
      DataLabel[count++] = "Phip";
  }
  if (CRModel)
    DataLabel[count++] = "CREnergyDensity";
  if (WritePotential)
    DataLabel[count++] = "Grav_Potential";
  if (TestProblemData.MultiSpecies) {
    DataLabel[count++] = ElectronName;
    DataLabel[count++] = HIName;
    DataLabel[count++] = HIIName;
    DataLabel[count++] = HeIName;
    DataLabel[count++] = HeIIName;
    DataLabel[count++] = HeIIIName;
    if (TestProblemData.MultiSpecies > 1) {
      DataLabel[count++] = "HM_Density";
      DataLabel[count++] = "H2I_Density";
      DataLabel[count++] = "H2II_Density";
    }
    if (TestProblemData.MultiSpecies > 2) {
      DataLabel[count++] = "DI_Density";
      DataLabel[count++] = "DII_Density";
      DataLabel[count++] = "HDI_Density";
    }
  }
  if (TestProblemData.UseMetallicityField) {
    DataLabel[count++] = MetalName;
    if (StarMakerTypeIaSNe)
      DataLabel[count++] = "MetalSNIa_Density";
    if (StarMakerTypeIISNeMetalField)
      DataLabel[count++] = "MetalSNII_Density";
    if (TestProblemData.MultiMetals) {
      DataLabel[count++] = "ExtraField1";
      DataLabel[count++] = "ExtraField2";
    }
  }

  Eint j;
  for (j = 0; j < count; j++)
    DataUnits[j] = NULL;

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
