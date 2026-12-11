////////////////////////////////////////////////////////////////////////////////
//
//  Conduction Test Problem
//
//  written by: David A. Ventimiglia, Brian O'Shea
//  date:       June 2009
//  modified:
//
//  PURPOSE:
//
//  RETURNS: SUCCESS or FAIL
//
////////////////////////////////////////////////////////////////////////////////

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
#include "phys_constants.h"

Eint GetUnits(Real *DensityUnits, Real *LengthUnits, Real *TemperatureUnits, Real *TimeUnits,
              Real *VelocityUnits, double *MassUnits, FLOAT Time);

// Problem Initializer
Eint ConductionCloudInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid,
                               TopGridData &MetaData) {
  if (debug) {
    enzo::print("Entering ConductionCloudInitialize\n");
    fflush(stdout);
  }

  char line[MAX_LINE_LENGTH];
  Eint i, j, ret;

  Real ConductionCloudDensity = 1.0;
  Real ConductionCloudTemperature = 1.0;
  Real ConductionCloudTotalEnergy = 1.0;
  Real ConductionCloudVelocity[3] = {0.0, 0.0, 0.0};
  Real ConductionCloudInitialUniformBField[3] = {0.0, 0.0, 0.0};  // in Gauss

  for (Eint i = 0; i < MetaData.TopGridRank; i++) {
    ConductionCloudVelocity[i] = 0.0;
  }

  Real ConductionCloudPulseHeight = 0.0;
  FLOAT ConductionCloudPulseWidth = 0.0;
  Eint ConductionCloudPulseType = 0;

  TestProblemData.MultiSpecies =
      MultiSpecies;  // set this from global data (kind of a hack, but necessary)

  // Read parameters
  while (fgets(line, MAX_LINE_LENGTH, fptr) != NULL) {
    ret = 0;
    ret += enzo::read_param(line, "ConductionCloudPulseHeight", ConductionCloudPulseHeight);
    ret += enzo::read_param(line, "ConductionCloudTotalEnergy", ConductionCloudTotalEnergy);
    ret += enzo::read_param(line, "ConductionCloudTemperature", ConductionCloudTemperature);
    ret += enzo::read_param(line, "ConductionCloudDensity", ConductionCloudDensity);
    ret += enzo::read_param(line, "ConductionCloudPulseWidth", ConductionCloudPulseWidth);
    ret += enzo::read_param(line, "ConductionCloudPulseType", ConductionCloudPulseType);

    ret += enzo::read_param(line, "TestProblemUseMetallicityField",
                            TestProblemData.UseMetallicityField);
    ret += enzo::read_param(line, "TestProblemInitialMetallicityFraction",
                            TestProblemData.MetallicityField_Fraction);

    /* read in more general test parameters to set species, turn on color fields, etc. */
    ret += enzo::read_param(line, "TestProblemHydrogenFractionByMass",
                            TestProblemData.HydrogenFractionByMass);
    ret += enzo::read_param(line, "TestProblemDeuteriumToHydrogenRatio",
                            TestProblemData.DeuteriumToHydrogenRatio);

    ret += enzo::read_param(line, "TestProblemInitialHIFractionInner",
                            TestProblemData.HI_Fraction_Inner);
    ret += enzo::read_param(line, "TestProblemInitialHIIFractionInner",
                            TestProblemData.HII_Fraction_Inner);
    ret += enzo::read_param(line, "TestProblemInitialHeIFractionInner",
                            TestProblemData.HeI_Fraction_Inner);
    ret += enzo::read_param(line, "TestProblemInitialHeIIFractionInner",
                            TestProblemData.HeII_Fraction_Inner);
    ret += enzo::read_param(line, "TestProblemInitialHeIIIFractionInner",
                            TestProblemData.HeIII_Fraction_Inner);
    ret += enzo::read_param(line, "TestProblemInitialHMFractionInner",
                            TestProblemData.HM_Fraction_Inner);
    ret += enzo::read_param(line, "TestProblemInitialH2IFractionInner",
                            TestProblemData.H2I_Fraction_Inner);
    ret += enzo::read_param(line, "TestProblemInitialH2IIFractionInner",
                            TestProblemData.H2II_Fraction_Inner);

    ret += enzo::read_param(line, "TestProblemInitialDIFractionInner",
                            TestProblemData.DI_Fraction_Inner);
    ret += enzo::read_param(line, "TestProblemInitialDIIFractionInner",
                            TestProblemData.DII_Fraction_Inner);
    ret += enzo::read_param(line, "TestProblemInitialHDIFractionInner",
                            TestProblemData.HDI_Fraction_Inner);

    ret += enzo::read_param(line, "TestProblemInitialHIFraction", TestProblemData.HI_Fraction);
    ret += enzo::read_param(line, "TestProblemInitialHIIFraction", TestProblemData.HII_Fraction);
    ret += enzo::read_param(line, "TestProblemInitialHeIFraction", TestProblemData.HeI_Fraction);
    ret += enzo::read_param(line, "TestProblemInitialHeIIFraction", TestProblemData.HeII_Fraction);
    ret +=
        enzo::read_param(line, "TestProblemInitialHeIIIFraction", TestProblemData.HeIII_Fraction);
    ret += enzo::read_param(line, "TestProblemInitialHMFraction", TestProblemData.HM_Fraction);
    ret += enzo::read_param(line, "TestProblemInitialH2IFraction", TestProblemData.H2I_Fraction);
    ret += enzo::read_param(line, "TestProblemInitialH2IIFraction", TestProblemData.H2II_Fraction);

    ret += enzo::read_param(line, "TestProblemInitialDIFraction", TestProblemData.DI_Fraction);
    ret += enzo::read_param(line, "TestProblemInitialDIIFraction", TestProblemData.DII_Fraction);
    ret += enzo::read_param(line, "TestProblemInitialHDIFraction", TestProblemData.HDI_Fraction);

    ret += enzo::read_param(line, "TestProblemUseMetallicityField",
                            TestProblemData.UseMetallicityField);
    ret += enzo::read_param(line, "TestProblemInitialMetallicityFraction",
                            TestProblemData.MetallicityField_Fraction);

    ret += enzo::read_param(line, "TestProblemMultiMetals", TestProblemData.MultiMetals);
    ret += enzo::read_param(line, "TestProblemInitialMultiMetalsField1Fraction",
                            TestProblemData.MultiMetalsField1_Fraction);
    ret += enzo::read_param(line, "TestProblemInitialMultiMetalsField2Fraction",
                            TestProblemData.MultiMetalsField2_Fraction);

    if (ret == 0 && strstr(line, "=") && strstr(line, "ConductionCloud") && line[0] != '#' &&
        MyProcessorNumber == ROOT_PROCESSOR) {
      enzo::print(stderr, "*** warning: the following parameter line was not interpreted:\n{}\n",
                  line);
    }
  }

  Real DensityUnits = 1.0, LengthUnits = 1.0, TemperatureUnits = 1.0, TimeUnits = 1.0,
       VelocityUnits = 1.0;
  double MassUnits = 1.0;

  if (GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits,
               &MassUnits, 0.0) == FAIL) {
    enzo::print(stderr, "Error in GetUnits.\n");
    return FAIL;
  }

  Real mu = 0.6;

  if (ConductionCloudTemperature > 1.0) {
    ConductionCloudTotalEnergy = (kboltz * ConductionCloudTemperature) / ((Gamma - 1.0) * mu * mh);
    ConductionCloudTotalEnergy /= (VelocityUnits * VelocityUnits);
    enzo::print("ConductionCloudTotalEnergy is {:e} and ConductionCloudTemperature is {:e}\n\n",
                ConductionCloudTotalEnergy, ConductionCloudTemperature);
    fflush(stdout);
  }

  // Create a uniform grid
  if (TopGrid.GridData->InitializeUniformGrid(ConductionCloudDensity, ConductionCloudTotalEnergy,
                                              ConductionCloudTotalEnergy, ConductionCloudVelocity,
                                              ConductionCloudInitialUniformBField) == FAIL) {
    ENZO_FAIL("Error in InitializeUniformGrid.");
  }

  // Then perturb it
  if (TopGrid.GridData->ConductionCloudInitialize(ConductionCloudPulseHeight,
                                                  ConductionCloudPulseWidth,
                                                  ConductionCloudPulseType) == FAIL) {
    ENZO_FAIL("Error in ConductionCloudInitialize.");
  }

  // set up field names and units
  i = 0;
  DataLabel[i++] = "Density";
  DataLabel[i++] = "TotalEnergy";
  if (DualEnergyFormalism) {
    DataLabel[i++] = "GasEnergy";
  }
  if (MetaData.TopGridRank > 0) {
    DataLabel[i++] = "x-velocity";
  }
  if (MetaData.TopGridRank > 1) {
    DataLabel[i++] = "y-velocity";
  }
  if (MetaData.TopGridRank > 2) {
    DataLabel[i++] = "z-velocity";
  }

  if (TestProblemData.MultiSpecies) {
    DataLabel[i++] = "Electron_Density";
    DataLabel[i++] = "HI_Density";
    DataLabel[i++] = "HII_Density";
    DataLabel[i++] = "HeI_Density";
    DataLabel[i++] = "HeII_Density";
    DataLabel[i++] = "HeIII_Density";
    if (TestProblemData.MultiSpecies > 1) {
      DataLabel[i++] = "HM_Density";
      DataLabel[i++] = "H2I_Density";
      DataLabel[i++] = "H2II_Density";
    }
    if (TestProblemData.MultiSpecies > 2) {
      DataLabel[i++] = "DI_Density";
      DataLabel[i++] = "DII_Density";
      DataLabel[i++] = "HDI_Density";
    }
  }

  if (TestProblemData.UseMetallicityField)
    DataLabel[i++] = "Metal_Density";

  for (j = 0; j < i; j++)
    DataUnits[j] = NULL;

  /* Write parameters to parameter output file */

  if (MyProcessorNumber == ROOT_PROCESSOR) {
    enzo::print(Outfptr, "ConductionCloudPulseHeight = {:f}\n", ConductionCloudPulseHeight);
    enzo::print(Outfptr, "ConductionCloudPulseWidth = {:f}\n", ConductionCloudPulseWidth);
    enzo::print(Outfptr, "ConductionCloudPulseType = {}\n", ConductionCloudPulseType);

    enzo::print(Outfptr, "TestProblemUseMetallicityField  = {}\n",
                TestProblemData.UseMetallicityField);
    enzo::print(Outfptr, "TestProblemInitialMetallicityFraction  = {:f}\n",
                TestProblemData.MetallicityField_Fraction);

    enzo::print(Outfptr, "TestProblemHydrogenFractionByMass = {:f}\n",
                TestProblemData.HydrogenFractionByMass);
    enzo::print(Outfptr, "TestProblemDeuteriumToHydrogenRatio = {:f}\n",
                TestProblemData.DeuteriumToHydrogenRatio);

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

    enzo::print(Outfptr, "TestProblemUseMetallicityField  = {}\n",
                TestProblemData.UseMetallicityField);
    enzo::print(Outfptr, "TestProblemInitialMetallicityFraction  = {:f}\n",
                TestProblemData.MetallicityField_Fraction);

    enzo::print(Outfptr, "TestProblemMultiMetals  = {}\n", TestProblemData.MultiMetals);
    enzo::print(Outfptr, "TestProblemInitialMultiMetalsField1Fraction  = {:f}\n",
                TestProblemData.MultiMetalsField1_Fraction);
    enzo::print(Outfptr, "TestProblemInitialMultiMetalsField2Fraction  = {:f}\n",
                TestProblemData.MultiMetalsField2_Fraction);
  }

  if (debug) {
    enzo::print("Exiting ConductionCloudInitialize\n");
    fflush(stdout);
  }

  return SUCCESS;
}
