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
#include "phys_constants.h"

/*
 * Purpose: Initializes a thermal-conduction cloud test problem (`ConductionCloud`)
 * consisting of a uniform magnetized medium perturbed by a parameterized pulse
 * (ConductionCloudPulseHeight, ConductionCloudPulseWidth, ConductionCloudPulseType)
 * and MultiSpecies/metallicity fractions.
 *
 * Physics & Units: When ConductionCloudTemperature > 1 K, computes specific
 * internal energy from k_B * T / ((Gamma - 1) * mu * m_H) with mu = 0.6 and normalizes
 * by VelocityUnits^2 from GetUnits().
 *
 * Algorithm Steps:
 *   Step 1: Parse ConductionCloud* and TestProblem* chemistry parameters from fptr.
 *   Step 2: Resolve code units and convert temperature to specific energy if > 1 K.
 *   Step 3: Initialize uniform background grid and apply conduction pulse perturbation.
 *   Step 4: Register uniform-grid data labels and write parameters on ROOT_PROCESSOR.
 *
 * Residency & Invariants: CPU-only initialization across all MPI ranks; Outfptr
 * parameter dump executes on ROOT_PROCESSOR only.
 */
int ConductionCloudInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid,
                              TopGridData &MetaData) {
  if (debug) {
    enzo::print("Entering ConductionCloudInitialize\n");
    fflush(stdout);
  }

  char line[MAX_LINE_LENGTH];
  int ret;

  Real ConductionCloudDensity = 1.0;
  Real ConductionCloudTemperature = 1.0;
  Real ConductionCloudTotalEnergy = 1.0;
  Real ConductionCloudVelocity[3] = {0.0, 0.0, 0.0};
  Real ConductionCloudInitialUniformBField[3] = {0.0, 0.0, 0.0};  // in Gauss

  for (int i = 0; i < MetaData.TopGridRank; i++) {
    ConductionCloudVelocity[i] = 0.0;
  }

  Real ConductionCloudPulseHeight = 0.0;
  FLOAT ConductionCloudPulseWidth = 0.0;
  int ConductionCloudPulseType = 0;

  TestProblemData.MultiSpecies =
      MultiSpecies;  // set this from global data (kind of a hack, but necessary)

  // Step 1: Parse conduction-pulse and MultiSpecies test-problem parameters.
  while (fgets(line, MAX_LINE_LENGTH, fptr) != NULL) {
    ret = 0;
    ret += enzo::read_param(line, "ConductionCloudPulseHeight", ConductionCloudPulseHeight);
    ret += enzo::read_param(line, "ConductionCloudTotalEnergy", ConductionCloudTotalEnergy);
    ret += enzo::read_param(line, "ConductionCloudTemperature", ConductionCloudTemperature);
    ret += enzo::read_param(line, "ConductionCloudDensity", ConductionCloudDensity);
    ret += enzo::read_param(line, "ConductionCloudPulseWidth", ConductionCloudPulseWidth);
    ret += enzo::read_param(line, "ConductionCloudPulseType", ConductionCloudPulseType);
    ret += enzo::init::ReadTestProblemChemistryParam(line, true);

    if (ret == 0 && strstr(line, "=") && strstr(line, "ConductionCloud") && line[0] != '#' &&
        MyProcessorNumber == ROOT_PROCESSOR) {
      enzo::print(stderr, "*** warning: the following parameter line was not interpreted:\n{}\n",
                  line);
    }
  }

  // Step 2: Resolve code units and convert temperature (K) to specific energy if > 1 K.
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

  // Step 3: Populate uniform background grid and superpose conduction pulse perturbation.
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

  // Step 4: Register uniform-grid field labels and write parameters on ROOT_PROCESSOR.
  enzo::init::RegisterUniformGridDataLabels(MetaData.TopGridRank);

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

    // Write inner cloud-core MultiSpecies mass fractions.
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

    // Write ambient outer-medium MultiSpecies and metal field fractions.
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
