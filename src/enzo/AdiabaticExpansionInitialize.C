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
#include "EnzoParamIO.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "Hierarchy.h"
#include "TopGridData.h"
#include "CosmologyParameters.h"
#include "EnzoProblemInitHelpers.h"
#include "phys_constants.h"

/* Set the mean molecular mass as in Grid_ComputeTemperatureField.C */

#define DEFAULT_MU 0.6

/* function prototypes */

void WriteListOfFloats(FILE *fptr, int N, Real floats[]);

int CosmologyComputeTimeFromRedshift(FLOAT Redshift, FLOAT *TimeCodeUnits);

/*
 * Purpose: Initializes a uniform comoving cosmological adiabatic-expansion test
 * (Hubble flow with optional uniform B-field, bulk x-velocity, and cosmic-ray
 * energy density) on TopGrid and writes the parsed parameters to Outfptr.
 * Units & Preconditions: Requires ComovingCoordinates; forces Mu = 0.6 and
 * converts T (K), v (km/s), B (G), and CR energy (erg/cm^3) at InitialTime.
 * Residency: CPU-only setup across all MPI ranks (Outfptr written on root).
 */
int AdiabaticExpansionInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid) {
  /* declarations */

  char line[MAX_LINE_LENGTH];
  int ret;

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
  for (int dim = 0; dim < MAX_DIMENSION; dim++) {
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
  if (Mu != Real(DEFAULT_MU)) {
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

  for (int dim = 0; dim < MAX_DIMENSION; dim++)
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
  for (int dim = 0; dim < MAX_DIMENSION; dim++) {
    InitialTotalEnergy += 0.5 * AdiabaticExpansionInitialUniformBField[dim] *
                          AdiabaticExpansionInitialUniformBField[dim];
  }
  for (int dim = 1; dim < MAX_DIMENSION; dim++)
    InitialVels[dim] = 0.0;

  /* set up grid */

  if (TopGrid.GridData->InitializeUniformGrid(
          AdiabaticExpansionOmegaBaryonNow, InitialTotalEnergy, InitialGasEnergy, InitialVels,
          AdiabaticExpansionInitialUniformBField, AdiabaticExpansionInitialCR) == FAIL) {
    ENZO_FAIL("Error in InitializeUniformGrid.");
  }

  /* set up field names and units */

  enzo::init::RegisterUniformGridDataLabels(TopGrid.GridData->GetGridRank());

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
