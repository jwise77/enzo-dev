/***********************************************************************
/
/  INITIALIZE RADIATION-HYDRODYNAMICS TEST -- IONIZATION TEST
/
/  written by: Daniel Reynolds
/  date:       July 2007
/
/  PURPOSE:
/
/  RETURNS: SUCCESS or FAIL
/
************************************************************************/

// This routine intializes a new simulation based on the parameter file.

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
#include "EnzoTableBroadcast.h"
#include "phys_constants.h"

/* default constants */
#define DEFAULT_MU 0.6  // mean molecular mass
#define MIN_TEMP 1.0    // minimum temperature [K]

// function prototypes
int InitializeRateData(FLOAT Time);

int RHIonizationTestInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid,
                               TopGridData &MetaData, int local) {
#ifdef TRANSFER
  if (MyProcessorNumber == ROOT_PROCESSOR)
    enzo::print(stdout, "Entering RHIonizationTestInitialize routine\n");

  // local declarations
  char line[MAX_LINE_LENGTH];

  // Setup and parameters:
  //  1. ambient density (should be very small) - free parameter
  //  2. ambient gas velocity - free parameter
  //  3. ambient gas temperature
  //  4. ambient radiation energy
  //  5. Hydrogen mass fraction
  //  6. initial fraction HII
  //  7. initial fraction HeII
  //  8. initial fraction HeIII
  //  9. Number of chemical species
  // 10. mesh spacing
  Real RadHydroX0Velocity = 0.0;
  Real RadHydroX1Velocity = 0.0;
  Real RadHydroX2Velocity = 0.0;
  Real RadHydroDensity = 10.0;
  Real RadHydroTemperature = 1.0;
  Real RadHydroIEnergy = -1.0;
  Real RadHydroRadiationEnergy = 10.0;
  Real RadHydroHydrogenMassFraction = 1.0;
  Real RadHydroInitialFractionHII = 0.0;
  Real RadHydroInitialFractionHeII = 0.0;
  Real RadHydroInitialFractionHeIII = 0.0;
  int RadHydroChemistry = 1;

  // overwrite input from RadHydroParamFile file, if it exists
  if (MetaData.RadHydroParameterFname != NULL) {
    std::string param_text;
    if (enzo::read_text_file_rank0_bcast(MetaData.RadHydroParameterFname, param_text)) {
      enzo::MemoryLineReader reader(param_text);
      while (reader.getline(line, MAX_LINE_LENGTH)) {
        // read relevant problem parameters
        enzo::read_param_multi(line, "RadHydroVelocity", RadHydroX0Velocity, RadHydroX1Velocity,
                               RadHydroX2Velocity);
        enzo::read_param(line, "RadHydroChemistry", RadHydroChemistry);
        enzo::read_param(line, "RadHydroDensity", RadHydroDensity);
        enzo::read_param(line, "RadHydroTemperature", RadHydroTemperature);
        enzo::read_param(line, "RadHydroIEnergy", RadHydroIEnergy);
        enzo::read_param(line, "RadHydroRadiationEnergy", RadHydroRadiationEnergy);
        if (RadHydroChemistry > 0) {
          enzo::read_param(line, "RadHydroInitialFractionHII", RadHydroInitialFractionHII);
          enzo::read_param(line, "RadHydroHFraction", RadHydroHydrogenMassFraction);
        }
        if ((RadHydroChemistry == 3) || (MultiSpecies == 1)) {
          enzo::read_param(line, "RadHydroInitialFractionHeII", RadHydroInitialFractionHeII);
          enzo::read_param(line, "RadHydroInitialFractionHeIII", RadHydroInitialFractionHeIII);
        }
      }  // end input from parameter file
    }
  }

  /* error checking */
  if (Mu != Real(DEFAULT_MU)) {
    if (MyProcessorNumber == ROOT_PROCESSOR)
      enzo::print(
          stderr,
          "warning: mu ={:f} assumed in initialization; setting Mu = {:f} for consistency.\n", Mu,
          DEFAULT_MU);
    Mu = DEFAULT_MU;
  }

  // set up CoolData object if not already set up
  if (CoolData.ceHI == NULL)
    if (InitializeRateData(MetaData.Time) == FAIL) {
      enzo::print(stderr, "Error in InitializeRateData.\n");
      return FAIL;
    }

  // if temperature specified and not internal energy, perform conversion here
  if (RadHydroIEnergy == -1.0) {
    if (RadHydroTemperature == -1.0) {
      enzo::print(stderr, "Initialize error: either temperature or IEnergy required!\n");
      return FAIL;
    } else {
      RadHydroTemperature = enzo::max(RadHydroTemperature, MIN_TEMP);  // enforce minimum
      Real nH, HI, HII, nHe, HeI, HeII, HeIII, ne, num_dens, mu;
      if (RadHydroChemistry == 0)
        mu = DEFAULT_MU;
      else if (RadHydroChemistry == 1) {
        nH = RadHydroDensity * RadHydroHydrogenMassFraction;
        HI = nH * (1.0 - RadHydroInitialFractionHII);
        HII = nH * RadHydroInitialFractionHII;
        ne = HII;
        num_dens = HI + HII + ne;
        mu = RadHydroDensity / num_dens;
      } else if (RadHydroChemistry == 3) {
        nH = RadHydroDensity * RadHydroHydrogenMassFraction;
        nHe = RadHydroDensity * (1.0 - RadHydroHydrogenMassFraction);
        HI = nH * (1.0 - RadHydroInitialFractionHII);
        HII = nH * RadHydroInitialFractionHII;
        HeII = nHe * RadHydroInitialFractionHeII;
        HeIII = nHe * RadHydroInitialFractionHeIII;
        HeI = nHe - HeII - HeIII;
        ne = HII + HeII / 4.0 + HeIII / 2.0;
        num_dens = 0.25 * (HeI + HeII + HeIII) + HI + HII + ne;
        mu = RadHydroDensity / num_dens;
      } else {
        enzo::print(stderr, "Initialize error: NChem != {{0,1,3}}\n");
        return FAIL;
      }
      // compute the internal energy
      RadHydroIEnergy = kboltz * RadHydroTemperature / mu / mh / (Gamma - 1.0);
    }
  }

  // set up the grid(s) on this level
  HierarchyEntry *Temp = &TopGrid;
  while (Temp != NULL) {
    if (Temp->GridData->RHIonizationTestInitializeGrid(
            RadHydroChemistry, RadHydroDensity, RadHydroX0Velocity, RadHydroX1Velocity,
            RadHydroX2Velocity, RadHydroIEnergy, RadHydroRadiationEnergy,
            RadHydroHydrogenMassFraction, RadHydroInitialFractionHII, RadHydroInitialFractionHeII,
            RadHydroInitialFractionHeIII, local) == FAIL) {
      enzo::print(stderr, "Error in RHIonizationTestInitializeGrid.\n");
      return FAIL;
    }
    Temp = Temp->NextGridThisLevel;
  }

  // set up field names and units
  enzo::init::RegisterGlobalFieldSchema(
      enzo::init::BuildRadHydroFLDFieldSchema(RadHydroChemistry > 0,
                                              (RadHydroChemistry == 3) || (MultiSpecies > 0),
                                              RadiativeCooling != 0, false),
      false);

  return SUCCESS;

#else

  enzo::print(stderr, "Error: TRANSFER must be enabled for this test!\n");
  return FAIL;

#endif
}
