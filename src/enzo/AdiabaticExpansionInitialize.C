/***********************************************************************
/
/  INITIALIZE AN ADIABATIC EXPANSION TEST
/
/  written by: Greg Bryan
/  date:       April, 1995
/  modified1:
/
/  PURPOSE:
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
#include "CosmologyParameters.h"
#include "phys_constants.h"

/* Set the mean molecular mass as in Grid_ComputeTemperatureField.C */

#define DEFAULT_MU 0.6

/* function prototypes */

void WriteListOfFloats(FILE *fptr, Eint N, Real floats[]);

Eint GetUnits(Real *DensityUnits, Real *LengthUnits, Real *TemperatureUnits, Real *TimeUnits,
              Real *VelocityUnits, FLOAT Time);

Eint CosmologyComputeTimeFromRedshift(FLOAT Redshift, FLOAT *TimeCodeUnits);

Eint AdiabaticExpansionInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid) {
  const char *DensName = "Density";
  const char *TEName = "TotalEnergy";
  const char *GEName = "GasEnergy";
  const char *Vel1Name = "x-velocity";
  const char *Vel2Name = "y-velocity";
  const char *Vel3Name = "z-velocity";
  const char *BxName = "Bx";
  const char *ByName = "By";
  const char *BzName = "Bz";
  const char *PhiName = "Phi";
  const char *Phi_pName = "Phip";
  const char *CRName = "CREnergyDensity";
  const char *GPotName = "Grav_Potential";

  /* declarations */

  char line[MAX_LINE_LENGTH];
  Eint ret;

  /* Error check. */

  if (!ComovingCoordinates) {
    ENZO_FAIL("ComovingCoordinates must be TRUE!");
  }

  /* set default parameters */

  Real AdiabaticExpansionOmegaBaryonNow = 1.0;                 // standard
  Real AdiabaticExpansionOmegaCDMNow = 0.0;                    // no dark matter
  Real AdiabaticExpansionInitialTemperature = 200;             // degrees K
  Real AdiabaticExpansionInitialUniformBField[MAX_DIMENSION];  // in Gauss
  Real AdiabaticExpansionInitialVelocity = 100;                // km/s
  Real AdiabaticExpansionInitialCR = 1.8e-15;                  // ergs/cm^3

  Real InitialVels[MAX_DIMENSION];  // Initialize arrays
  for (Eint dim = 0; dim < MAX_DIMENSION; dim++) {
    AdiabaticExpansionInitialUniformBField[dim] = 0.0;
    InitialVels[dim] = 0.0;
  }

  /* read input from file */

  while (fgets(line, MAX_LINE_LENGTH, fptr) != NULL) {
    ret = 0;

    /* read parameters */

    ret += enzo::read_param(line, "AdiabaticExpansionOmegaBaryonNow",
                            AdiabaticExpansionOmegaBaryonNow);
    ret += enzo::read_param(line, "AdiabaticExpansionOmegaCDMNow", AdiabaticExpansionOmegaCDMNow);
    ret += enzo::read_param(line, "AdiabaticExpansionInitialTemperature",
                            AdiabaticExpansionInitialTemperature);
    ret += enzo::read_param_array(line, "AdiabaticExpansionInitialUniformBField",
                                  AdiabaticExpansionInitialUniformBField, 3);
    ret += enzo::read_param(line, "AdiabaticExpansionInitialVelocity",
                            AdiabaticExpansionInitialVelocity);
    ret += enzo::read_param(line, "AdiabaticExpansionInitialCR", AdiabaticExpansionInitialCR);

    /* if the line is suspicious, issue a warning */

    if (ret == 0 && strstr(line, "=") && strstr(line, "AdiabaticExpansion"))
      enzo::print(stderr, "warning: the following parameter line was not interpreted:\n{}\n", line);
  }

  /* error checking */
  if (Mu != DEFAULT_MU) {
    if (MyProcessorNumber == ROOT_PROCESSOR)
      enzo::print(
          stderr,
          "warning: mu = {:f} assumed in initialization; setting Mu = {:f} for consistency.\n", Mu,
          DEFAULT_MU);
    Mu = DEFAULT_MU;
  }

  /* Get the units so we can convert temperature later. */

  Real DensityUnits = 1, LengthUnits = 1, TemperatureUnits = 1, TimeUnits = 1, VelocityUnits = 1,
       PressureUnits = 1., MagneticUnits = 1., CRUnits = 1;

  if (GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits,
               InitialTimeInCodeUnits) == FAIL) {
    ENZO_FAIL("Error in GetUnits.");
  }
  PressureUnits = DensityUnits * (LengthUnits / TimeUnits) * (LengthUnits / TimeUnits);
  MagneticUnits = sqrt(PressureUnits * 4.0 * pi);
  CRUnits = DensityUnits * (LengthUnits / TimeUnits) * (LengthUnits / TimeUnits);

  for (Eint dim = 0; dim < MAX_DIMENSION; dim++)
    AdiabaticExpansionInitialUniformBField[dim] /= MagneticUnits;

  AdiabaticExpansionInitialCR /= CRUnits;

  /* Put inputs in a form that will be understood by InitializeUniformGrid. */

  Real InitialTotalEnergy, InitialGasEnergy;
  InitialGasEnergy = AdiabaticExpansionInitialTemperature / TemperatureUnits / (Gamma - 1.0);
  if (MultiSpecies == FALSE)
    InitialGasEnergy /= DEFAULT_MU;
  InitialTotalEnergy = InitialGasEnergy;
  InitialVels[0] = AdiabaticExpansionInitialVelocity / VelocityUnits * 1.0e5;
  InitialTotalEnergy += 0.5 * enzo::pow(InitialVels[0], 2);
  for (Eint dim = 0; dim < MAX_DIMENSION; dim++) {
    InitialTotalEnergy += 0.5 * AdiabaticExpansionInitialUniformBField[dim] *
                          AdiabaticExpansionInitialUniformBField[dim];
  }
  for (Eint dim = 1; dim < MAX_DIMENSION; dim++)
    InitialVels[dim] = 0.0;

  /* set up grid */

  if (TopGrid.GridData->InitializeUniformGrid(
          AdiabaticExpansionOmegaBaryonNow, InitialTotalEnergy, InitialGasEnergy, InitialVels,
          AdiabaticExpansionInitialUniformBField, AdiabaticExpansionInitialCR) == FAIL) {
    ENZO_FAIL("Error in InitializeUniformGrid.");
  }

  /* set up field names and units */

  Eint i = 0;
  DataLabel[i++] = DensName;
  DataLabel[i++] = TEName;
  if (DualEnergyFormalism)
    DataLabel[i++] = GEName;
  DataLabel[i++] = Vel1Name;
  DataLabel[i++] = Vel2Name;
  DataLabel[i++] = Vel3Name;
  if (UseMHD) {
    DataLabel[i++] = BxName;
    DataLabel[i++] = ByName;
    DataLabel[i++] = BzName;
  }
  if (HydroMethod == MHD_RK) {
    DataLabel[i++] = PhiName;
  }
  if (UsePoissonDivergenceCleaning) {
    DataLabel[i++] = Phi_pName;
  }
  if (CRModel)
    DataLabel[i++] = CRName;
  if (WritePotential)
    DataLabel[i++] = GPotName;

  DataUnits[0] = NULL;
  DataUnits[1] = NULL;
  DataUnits[2] = NULL;
  DataUnits[3] = NULL;
  DataUnits[4] = NULL;
  if (UseMHDCT) {
    MHDLabel[0] = "BxF";
    MHDLabel[1] = "ByF";
    MHDLabel[2] = "BzF";

    MHDeLabel[0] = "Ex";
    MHDeLabel[1] = "Ey";
    MHDeLabel[2] = "Ez";

    MHDUnits[0] = "None";
    MHDUnits[1] = "None";
    MHDUnits[2] = "None";

    MHDeUnits[0] = "None";
    MHDeUnits[1] = "None";
    MHDeUnits[2] = "None";
  }

  /* Write parameters to parameter output file */

  if (MyProcessorNumber == ROOT_PROCESSOR) {
    enzo::print(Outfptr, "AdiabaticExpansionOmegaBaryonNow     = {:f}\n",
                AdiabaticExpansionOmegaBaryonNow);
    enzo::print(Outfptr, "AdiabaticExpansionOmegaCDMNow        = {:f}\n",
                AdiabaticExpansionOmegaCDMNow);
    enzo::print(Outfptr, "AdiabaticExpansionInitialTemperature = {:f}\n",
                AdiabaticExpansionInitialTemperature);
    enzo::print(Outfptr, "AdiabaticExpansionInitialUniformBField = ");
    WriteListOfFloats(Outfptr, 3, AdiabaticExpansionInitialUniformBField);

    enzo::print(Outfptr, "AdiabaticExpansionInitialVelocity    = {:f}\n\n",
                AdiabaticExpansionInitialVelocity);
    enzo::print(Outfptr, "AdiabaticExpansionInitialCR          = {:f}\n\n",
                AdiabaticExpansionInitialCR);
  }

  return SUCCESS;
}
