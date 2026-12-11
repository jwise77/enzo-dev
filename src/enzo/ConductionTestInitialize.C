////////////////////////////////////////////////////////////////////////////////
//
//  Conduction Test Problem
//
//  written by: David A. Ventimiglia, Brian O'Shea
//  date:       June 2009
//  modified:   February 2011 by BWO
//
//  PURPOSE: Initializes a temperature pulse in a uniform medium.  Depending
//     on which version of the problem type is chosen, the hydro solver will be
//     turned on or off.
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
Eint MHDCTSetupFieldLabels();
Eint ConductionTestInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid,
                              TopGridData &MetaData) {
  if (debug) {
    enzo::print("Entering ConductionTestInitialize\n");
    fflush(stdout);
  }

  char line[MAX_LINE_LENGTH];
  Eint i, j, ret;

  Real ConductionTestDensity = 1.0;
  Real ConductionTestTemperature = 1.0;
  Real ConductionTestTotalEnergy = 1.0;
  Real ConductionTestGasEnergy = 1.0;
  Real ConductionTestVelocity[3] = {0.0, 0.0, 0.0};
  FLOAT ConductionTestPulseCenter[3] = {0.5, 0.5, 0.5};
  Real ConductionTestInitialUniformBField[3] = {0.0, 0.0, 0.0};  // in Gauss

  for (Eint i = 0; i < MetaData.TopGridRank; i++) {
    ConductionTestVelocity[i] = 0.0;
  }

  Real ConductionTestPulseHeight = 0.0;
  FLOAT ConductionTestPulseWidth = 0.0;
  Eint ConductionTestPulseType = 0, ConductionTestFieldGeometry = 0;

  // Read parameters
  while (fgets(line, MAX_LINE_LENGTH, fptr) != NULL) {
    ret = 0;
    ret += enzo::read_param(line, "ConductionTestPulseHeight", ConductionTestPulseHeight);
    ret += enzo::read_param(line, "ConductionTestTotalEnergy", ConductionTestTotalEnergy);
    ret += enzo::read_param(line, "ConductionTestTemperature", ConductionTestTemperature);
    ret += enzo::read_param(line, "ConductionTestDensity", ConductionTestDensity);
    ret += enzo::read_param(line, "ConductionTestPulseWidth", ConductionTestPulseWidth);
    ret += enzo::read_param_array(line, "ConductionTestPulseCenter", ConductionTestPulseCenter, 3);
    ret += enzo::read_param(line, "ConductionTestPulseType", ConductionTestPulseType);
    ret += enzo::read_param(line, "ConductionTestFieldGeometry", ConductionTestFieldGeometry);
    ret +=
        enzo::read_param(line, "ConductionTestPulseBFieldX", ConductionTestInitialUniformBField[0]);
    ret +=
        enzo::read_param(line, "ConductionTestPulseBFieldY", ConductionTestInitialUniformBField[1]);
    ret +=
        enzo::read_param(line, "ConductionTestPulseBFieldZ", ConductionTestInitialUniformBField[2]);
    ret += enzo::read_param(line, "TestProblemUseMetallicityField",
                            TestProblemData.UseMetallicityField);
    ret += enzo::read_param(line, "TestProblemInitialMetallicityFraction",
                            TestProblemData.MetallicityField_Fraction);

    if (ret == 0 && strstr(line, "=") && strstr(line, "ConductionTest") && line[0] != '#' &&
        MyProcessorNumber == ROOT_PROCESSOR) {
      enzo::print(stderr, "*** warning: the following parameter line was not interpreted:\n{}\n",
                  line);
    }
  }

  Real BFieldVal = 0.0;

  if (ConductionTestFieldGeometry >= 1) {
    BFieldVal = fabs(ConductionTestInitialUniformBField[0]);

    ConductionTestInitialUniformBField[0] = ConductionTestInitialUniformBField[1] =
        ConductionTestInitialUniformBField[2] = 0.0;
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

  // User can set
  if (ConductionTestTemperature > 1.0) {
    ConductionTestTotalEnergy = (kboltz * ConductionTestTemperature) / ((Gamma - 1.0) * mu * mh);
    ConductionTestTotalEnergy /= (VelocityUnits * VelocityUnits);
    ConductionTestGasEnergy = ConductionTestTotalEnergy;
    enzo::print("ConductionTestTotalEnergy is {:e} and ConductionTestTemperature is {:e}\n\n",
                ConductionTestTotalEnergy, ConductionTestTemperature);
    fflush(stdout);
  }

  if (HydroMethod == MHD_RK) {
    Real MagneticUnits = sqrt(DensityUnits * 4.0 * pi) * VelocityUnits;
    ConductionTestInitialUniformBField[0] /= MagneticUnits;
    ConductionTestInitialUniformBField[1] /= MagneticUnits;
    ConductionTestInitialUniformBField[2] /= MagneticUnits;

    ConductionTestTotalEnergy +=
        0.5 *
        (ConductionTestInitialUniformBField[0] * ConductionTestInitialUniformBField[0] +
         ConductionTestInitialUniformBField[1] * ConductionTestInitialUniformBField[1] +
         ConductionTestInitialUniformBField[2] * ConductionTestInitialUniformBField[2]) /
        ConductionTestDensity;
  }

  // Create a uniform grid
  if (TopGrid.GridData->InitializeUniformGrid(ConductionTestDensity, ConductionTestTotalEnergy,
                                              ConductionTestGasEnergy, ConductionTestVelocity,
                                              ConductionTestInitialUniformBField) == FAIL) {
    ENZO_FAIL("Error in InitializeUniformGrid.");
  }

  // Then perturb it
  if (TopGrid.GridData->ConductionTestInitialize(
          ConductionTestPulseHeight, ConductionTestPulseWidth, ConductionTestPulseType,
          ConductionTestPulseCenter, ConductionTestFieldGeometry, BFieldVal) == FAIL) {
    ENZO_FAIL("Error in ConductionTestInitialize.");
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
  if (MetaData.TopGridRank > 1 || HydroMethod > 2) {
    DataLabel[i++] = "y-velocity";
  }
  if (MetaData.TopGridRank > 2 || HydroMethod > 2) {
    DataLabel[i++] = "z-velocity";
  }
  if (UseMHD) {
    DataLabel[i++] = "Bx";
    DataLabel[i++] = "By";
    DataLabel[i++] = "Bz";
  }
  if (HydroMethod == MHD_RK) {
    DataLabel[i++] = "Phi";
    if (UsePoissonDivergenceCleaning) {
      DataLabel[i++] = "Phip";
    }
  }
  MHDCTSetupFieldLabels();

  if (TestProblemData.UseMetallicityField)
    DataLabel[i++] = "Metal_Density";

  for (j = 0; j < i; j++)
    DataUnits[j] = NULL;

  /* Write parameters to parameter output file */

  if (MyProcessorNumber == ROOT_PROCESSOR) {
    enzo::print(Outfptr, "ConductionTestPulseHeight = {:f}\n", ConductionTestPulseHeight);
    enzo::print(Outfptr, "ConductionTestPulseWidth = {:f}\n", ConductionTestPulseWidth);
    enzo::print(Outfptr, "ConductionTestPulseType = {}\n", ConductionTestPulseType);

    enzo::print(Outfptr, "TestProblemUseMetallicityField  = {}\n",
                TestProblemData.UseMetallicityField);
    enzo::print(Outfptr, "TestProblemInitialMetallicityFraction  = {:f}\n",
                TestProblemData.MetallicityField_Fraction);
  }

  if (debug) {
    enzo::print("Exiting ConductionTestInitialize\n");
    fflush(stdout);
  }

  return SUCCESS;
}
