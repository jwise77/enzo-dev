////////////////////////////////////////////////////////////////////////////////
//
//  Conduction Test Problem
//
//  written by: David A. Ventimiglia, Brian O'Shea
//  date:       June 2009
//  modified:  February 10, 2011 by BWO
//
//  PURPOSE: This initializes a bubble with user-controlled entropy in an
//     ambient medium that is initially in hydrostatic equilibrium
//     (with density, temperature profile controlled by the user).  The
//     bubble then does its thing based on its entropy relative to the
//     ambient medium.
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
Eint ConductionBubbleInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid,
                                TopGridData &MetaData) {
  if (debug) {
    enzo::print("Entering ConductionBubbleInitialize\n");
    fflush(stdout);
  }

  char line[MAX_LINE_LENGTH];
  Eint i, j, ret;

  Real ConductionBubbleDensity = 1.0;
  Real ConductionBubbleTotalEnergy = 1.0;
  Real ConductionBubbleGasEnergy = 1.0;
  Real ConductionBubbleVelocity[3] = {0.0, 0.0, 0.0};
  Real ConductionBubbleInitialUniformBField[3] = {0.0, 0.0, 0.0};  // in Gauss

  FLOAT ConductionBubbleRadiusOfBubble = 0.1;         // units of box size
  Eint ConductionBubblePulseType = 1;                 // pulse type
  Real ConductionBubbleDeltaEntropy = 0.1;            // multiple of entropy
  Real ConductionBubbleMidpointEntropy = 20.0;        // entropy in kev*cm^2
  Real ConductionBubbleEntropyGradient = 1.0;         // kev*cm^2 / kpc
  Real ConductionBubbleMidpointTemperature = 5.0e+7;  // Kelvin
  FLOAT ConductionBubbleCenter[MAX_DIMENSION] = {0.5, 0.5, 0.5};

  // Read parameters

  while (fgets(line, MAX_LINE_LENGTH, fptr) != NULL) {
    ret = 0;
    ret += enzo::read_param(line, "ConductionBubbleRadiusOfBubble", ConductionBubbleRadiusOfBubble);
    ret += enzo::read_param(line, "ConductionBubblePulseType", ConductionBubblePulseType);
    ret += enzo::read_param(line, "ConductionBubbleDeltaEntropy", ConductionBubbleDeltaEntropy);
    ret +=
        enzo::read_param(line, "ConductionBubbleMidpointEntropy", ConductionBubbleMidpointEntropy);
    ret +=
        enzo::read_param(line, "ConductionBubbleEntropyGradient", ConductionBubbleEntropyGradient);
    ret += enzo::read_param(line, "ConductionBubbleMidpointTemperature",
                            ConductionBubbleMidpointTemperature);
    ret += enzo::read_param_array(line, "ConductionBubbleCenter", ConductionBubbleCenter, 3);
    ret += enzo::read_param(line, "TestProblemUseMetallicityField",
                            TestProblemData.UseMetallicityField);
    ret += enzo::read_param(line, "TestProblemInitialMetallicityFraction",
                            TestProblemData.MetallicityField_Fraction);
    ret += enzo::read_param_array(line, "ConductionBubbleBField",
                                  ConductionBubbleInitialUniformBField, 3);

    if (ret == 0 && strstr(line, "=") && strstr(line, "ConductionBubble") && line[0] != '#' &&
        MyProcessorNumber == ROOT_PROCESSOR) {
      enzo::print(stderr, "*** warning: the following parameter line was not interpreted:\n{}\n",
                  line);
    }
  }

  /* error checking */
  if (Mu != 0.6) {
    if (MyProcessorNumber == ROOT_PROCESSOR)
      enzo::print(
          stderr,
          "warning: mu = 0.6 assumed in initialization; setting Mu = 0.6 for consistency.\n");
    Mu = 0.6;
  }

  ConductionBubbleGasEnergy = ConductionBubbleTotalEnergy;

  Real DensityUnits = 1.0, LengthUnits = 1.0, TemperatureUnits = 1.0, TimeUnits = 1.0,
       VelocityUnits = 1.0;
  double MassUnits = 1.0;

  if (GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits,
               &MassUnits, 0.0) == FAIL) {
    enzo::print(stderr, "Error in GetUnits.\n");
    return FAIL;
  }

  /* if we're using MHD, we assume the user inputs values of the B-field.
     Convert to internal units, and add the magnetic field energy to the 
     total energy (that's not done automatically, since we don't know for sure
     what the user is going to do). */
  if (HydroMethod == MHD_RK) {
    Real MagneticUnits = sqrt(DensityUnits * 4.0 * pi) * VelocityUnits;
    ConductionBubbleInitialUniformBField[0] /= MagneticUnits;
    ConductionBubbleInitialUniformBField[1] /= MagneticUnits;
    ConductionBubbleInitialUniformBField[2] /= MagneticUnits;

    ConductionBubbleTotalEnergy +=
        0.5 *
        (ConductionBubbleInitialUniformBField[0] * ConductionBubbleInitialUniformBField[0] +
         ConductionBubbleInitialUniformBField[1] * ConductionBubbleInitialUniformBField[1] +
         ConductionBubbleInitialUniformBField[2] * ConductionBubbleInitialUniformBField[2]) /
        ConductionBubbleDensity;
  }

  // Create a uniform grid
  if (TopGrid.GridData->InitializeUniformGrid(ConductionBubbleDensity, ConductionBubbleTotalEnergy,
                                              ConductionBubbleGasEnergy, ConductionBubbleVelocity,
                                              ConductionBubbleInitialUniformBField) == FAIL) {
    ENZO_FAIL("Error in InitializeUniformGrid.");
  }

  // Then perturb it
  if (TopGrid.GridData->ConductionBubbleInitialize(
          ConductionBubbleRadiusOfBubble, ConductionBubblePulseType, ConductionBubbleDeltaEntropy,
          ConductionBubbleMidpointEntropy, ConductionBubbleEntropyGradient,
          ConductionBubbleMidpointTemperature, ConductionBubbleCenter) == FAIL) {
    ENZO_FAIL("Error in ConductionBubbleInitialize.");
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
  if (HydroMethod == MHD_RK) {
    DataLabel[i++] = "Bx";
    DataLabel[i++] = "By";
    DataLabel[i++] = "Bz";
    DataLabel[i++] = "Phi";
    if (UsePoissonDivergenceCleaning) {
      DataLabel[i++] = "Phip";
    }
  }

  if (TestProblemData.UseMetallicityField)
    DataLabel[i++] = "Metal_Density";

  for (j = 0; j < i; j++)
    DataUnits[j] = NULL;

  /* Write parameters to parameter output file */

  if (MyProcessorNumber == ROOT_PROCESSOR) {
    enzo::print(Outfptr, "ConductionBubbleRadiusOfBubble = {:f}\n", ConductionBubbleRadiusOfBubble);
    enzo::print(Outfptr, "ConductionBubblePulseType = {}\n", ConductionBubblePulseType);
    enzo::print(Outfptr, "ConductionBubbleDeltaEntropy = {:f}\n", ConductionBubbleDeltaEntropy);
    enzo::print(Outfptr, "ConductionBubbleMidpointEntropy = {:f}\n",
                ConductionBubbleMidpointEntropy);
    enzo::print(Outfptr, "ConductionBubbleEntropyGradient = {:f}\n",
                ConductionBubbleEntropyGradient);
    enzo::print(Outfptr, "ConductionBubbleMidpointTemperature = {:f}\n",
                ConductionBubbleMidpointTemperature);
    enzo::print(Outfptr, "ConductionBubbleCenter = {:f} {:f} {:f}\n", ConductionBubbleCenter[0],
                ConductionBubbleCenter[1], ConductionBubbleCenter[2]);
    enzo::print(Outfptr, "TestProblemUseMetallicityField  = {}\n",
                TestProblemData.UseMetallicityField);
    enzo::print(Outfptr, "TestProblemInitialMetallicityFraction  = {:f}\n",
                TestProblemData.MetallicityField_Fraction);
    enzo::print(Outfptr, "ConductionBubbleBField = {:f} {:f} {:f}\n",
                ConductionBubbleInitialUniformBField[0], ConductionBubbleInitialUniformBField[1],
                ConductionBubbleInitialUniformBField[2]);
  }

  if (debug) {
    enzo::print("Exiting ConductionBubbleInitialize\n");
    fflush(stdout);
  }

  return SUCCESS;
}
