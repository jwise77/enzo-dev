/***********************************************************************
/
/  INITIALIZE RADIATION-HYDRODYNAMICS TEST -- CLUMP IONIZATION TEST
/
/  written by: Daniel Reynolds
/  date:       December 2007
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

// Purpose: Initialize the 3D radiation-hydrodynamics clump ionization test
//   (dense cold clump in a warm ambient medium) when TRANSFER is enabled.
//
// Physics & Discretization: Reads clump/ambient number densities (cm^-3),
//   temperatures (K), radiation energy density (erg/cm^3), velocities (cm/s),
//   species fractions, and normalized clump geometry from RadHydroParameterFname.
//   Enforces T >= MIN_TEMP, computes mean molecular weight mu for {0, 1, 3}
//   chemical species, and converts temperatures to specific internal energy
//   (erg/g) via kboltz * T / (mu * mh * (Gamma - 1)).
//
// Algorithm:
//   Step 1: Parse test parameters on rank 0 and broadcast to all MPI ranks.
//   Step 2: Validate Mu consistency, initialize CoolData rates, and convert
//           temperatures to specific internal energy in CGS units.
//   Step 3: Initialize baryon/radiation fields on all level-0 grids and
//           register the global FLD field schema.
//
// Residency & Invariants: Collective over MPI ranks via rank-0 file broadcast;
//   ParallelRootGridIO passes local to gate allocation on owned root grids.
int RHIonizationClumpInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid,
                                TopGridData &MetaData, int local) {
#ifdef TRANSFER
  if (MyProcessorNumber == ROOT_PROCESSOR)
    enzo::print("Entering RHIonizationClumpInitialize routine\n");

  // local declarations
  char line[MAX_LINE_LENGTH];

  // Setup and parameters:
  //  1. ambient density (should be very small) - free parameter
  //  2. ambient gas velocity - free parameter
  //  3. ambient gas temperature
  //  4. ambient radiation energy
  //  5. Hydrogen mass fraction
  //  6. initial fraction HII
  //  7. Number of chemical species
  //  8. mesh spacing
  Real RadHydroX0Velocity = 0.0;
  Real RadHydroX1Velocity = 0.0;
  Real RadHydroX2Velocity = 0.0;
  Real RadHydroNumDensityIn = 0.04;
  Real RadHydroNumDensityOut = 0.0002;
  Real RadHydroTemperatureIn = 40.0;       // K
  Real RadHydroTemperatureOut = 8000.0;    // K
  Real RadHydroRadiationEnergy = 1.0e-20;  // erg/cm^3
  Real RadHydroHydrogenMassFraction = 1.0;
  Real RadHydroInitialFractionHII = 0.0;
  Real RadHydroInitialFractionHeII = 0.0;
  Real RadHydroInitialFractionHeIII = 0.0;
  int RadHydroChemistry = 1;
  Real ClumpCenterX = 5.0;  // normalized units
  Real ClumpCenterY = 3.3;
  Real ClumpCenterZ = 3.3;
  Real ClumpRadius = 0.8;

  // Step 1: Parse RadHydroParameterFname on rank 0 and broadcast to all ranks.
  if (MetaData.RadHydroParameterFname != NULL) {
    std::string param_text;
    if (enzo::read_text_file_rank0_bcast(MetaData.RadHydroParameterFname, param_text)) {
      enzo::MemoryLineReader reader(param_text);
      while (reader.getline(line, MAX_LINE_LENGTH)) {
        // read relevant problem parameters
        enzo::read_param_multi(line, "RadHydroVelocity", RadHydroX0Velocity, RadHydroX1Velocity,
                               RadHydroX2Velocity);
        enzo::read_param(line, "RadHydroChemistry", RadHydroChemistry);
        enzo::read_param(line, "RadHydroNumDensityIn", RadHydroNumDensityIn);
        enzo::read_param(line, "RadHydroNumDensityOut", RadHydroNumDensityOut);
        enzo::read_param(line, "RadHydroTemperatureIn", RadHydroTemperatureIn);
        enzo::read_param(line, "RadHydroTemperatureOut", RadHydroTemperatureOut);
        enzo::read_param(line, "RadHydroRadiationEnergy", RadHydroRadiationEnergy);
        enzo::read_param(line, "RadHydroInitialFractionHII", RadHydroInitialFractionHII);
        enzo::read_param(line, "RadHydroHFraction", RadHydroHydrogenMassFraction);
        if ((RadHydroChemistry == 3) || (MultiSpecies == 1)) {
          enzo::read_param(line, "RadHydroInitialFractionHeII", RadHydroInitialFractionHeII);
          enzo::read_param(line, "RadHydroInitialFractionHeIII", RadHydroInitialFractionHeIII);
        }

        enzo::read_param_multi(line, "ClumpCenter", ClumpCenterX, ClumpCenterY, ClumpCenterZ);
        enzo::read_param(line, "ClumpRadius", ClumpRadius);
      }  // end input from parameter file
    }
  }

  // Step 2: Validate Mu, initialize CoolData rates, and compute CGS internal energy.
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
  RadHydroTemperatureIn = enzo::max(RadHydroTemperatureIn, MIN_TEMP);    // enforce minimum
  RadHydroTemperatureOut = enzo::max(RadHydroTemperatureOut, MIN_TEMP);  // enforce minimum
  Real nH, HI, HII, nHe, HeI, HeII, HeIII, ne, num_dens, mu;
  if (RadHydroChemistry == 0)
    mu = DEFAULT_MU;
  else if (RadHydroChemistry == 1) {
    HI = 1.0 - RadHydroInitialFractionHII;
    HII = RadHydroInitialFractionHII;
    ne = HII;
    num_dens = HI + HII + ne;
    mu = 1.0 / num_dens;
  } else if (RadHydroChemistry == 3) {
    nH = RadHydroHydrogenMassFraction;
    nHe = (1.0 - RadHydroHydrogenMassFraction);
    HI = nH * (1.0 - RadHydroInitialFractionHII);
    HII = nH * RadHydroInitialFractionHII;
    HeII = nHe * RadHydroInitialFractionHeII;
    HeIII = nHe * RadHydroInitialFractionHeIII;
    HeI = nHe - HeII - HeIII;
    ne = HII + HeII / 4.0 + HeIII / 2.0;
    num_dens = 0.25 * (HeI + HeII + HeIII) + HI + HII + ne;
    mu = 1.0 / num_dens;
  } else {
    enzo::print(stderr, "Initialize error: NChem != {{0,1,3}}\n");
    return FAIL;
  }
  // compute the internal energy
  Real RadHydroIEnergyIn = kboltz * RadHydroTemperatureIn / mu / mh / (Gamma - 1.0);
  Real RadHydroIEnergyOut = kboltz * RadHydroTemperatureOut / mu / mh / (Gamma - 1.0);

  // Step 3: Populate level-0 grid fields and register the global FLD schema.
  HierarchyEntry *Temp = &TopGrid;
  while (Temp != NULL) {
    if (Temp->GridData->RHIonizationClumpInitializeGrid(
            RadHydroChemistry, RadHydroNumDensityIn, RadHydroNumDensityOut, RadHydroX0Velocity,
            RadHydroX1Velocity, RadHydroX2Velocity, RadHydroIEnergyIn, RadHydroIEnergyOut,
            RadHydroRadiationEnergy, RadHydroHydrogenMassFraction, RadHydroInitialFractionHII,
            RadHydroInitialFractionHeII, RadHydroInitialFractionHeIII, ClumpCenterX, ClumpCenterY,
            ClumpCenterZ, ClumpRadius, local) == FAIL) {
      enzo::print(stderr, "Error in RHIonizationClumpInitializeGrid.\n");
      return FAIL;
    }
    Temp = Temp->NextGridThisLevel;
  }

  // set up field names and units
  enzo::init::RegisterGlobalFieldSchema(
      enzo::init::BuildRadHydroFLDFieldSchema(true, (RadHydroChemistry == 3) || (MultiSpecies > 0),
                                              RadiativeCooling != 0, false),
      false);

  return SUCCESS;

#else

  enzo::print(stderr, "Error: TRANSFER must be enabled for this test!\n");
  return FAIL;

#endif
}
