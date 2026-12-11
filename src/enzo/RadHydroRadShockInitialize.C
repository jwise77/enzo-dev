/***********************************************************************
/
/  INITIALIZE RADIATION-HYDRODYNAMICS TEST -- Grey Radiating Shock Test
/
/  written by: Daniel Reynolds and John Hayes
/  date:       July, 2007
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
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "Hierarchy.h"
#include "TopGridData.h"
#include "phys_constants.h"

#define DEF_MU 0.5  // fully ionized hydrogen gas

// function prototypes
Eint InitializeRateData(FLOAT Time);

Eint RadHydroRadShockInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid,
                                TopGridData &MetaData, Eint local) {
#ifdef TRANSFER
  if (MyProcessorNumber == ROOT_PROCESSOR)
    enzo::print(stdout, "Entering RadHydroRadShockInitialize routine\n");

  const char *DensName = "Density";
  const char *TEName = "TotalEnergy";
  const char *IEName = "Internal_Energy";
  const char *Vel0Name = "x-velocity";
  const char *Vel1Name = "y-velocity";
  const char *Vel2Name = "z-velocity";
  const char *RadName = "Grey_Radiation_Energy";

  // local declarations

  // Setup and parameters:
  //  1. ambient density (g/cc)
  //  2. ambient gas temperature (K or eV, depending CGSType)
  //  3. ambient rad temperature (K or eV, depending CGSType)
  //  4. imposed fluid velocity  (cm/sec)
  //  5. coordinate along which to propagate shock {0,1,2}
  //  6. Problem Type (1 = astrophysical setup parameters;
  //                   2=  "lab" setup parameters, after Lowrie)

  Real DensityConstant = 1.0;
  Real GasTempConstant = 1.0;
  Real RadTempConstant = 1.0;
  Real VelocityConstant = 1.0;
  Eint ShockDir = 0;
  Eint CGSType = 1;

  // overwrite parameters from RadHydroParamFile file, if it exists
  char line[MAX_LINE_LENGTH];
  if (MetaData.RadHydroParameterFname != NULL) {
    FILE *RHfptr;
    if ((RHfptr = fopen(MetaData.RadHydroParameterFname, "r")) != NULL) {
      while (fgets(line, MAX_LINE_LENGTH, RHfptr) != NULL) {
        // read relevant problem parameters
        enzo::read_param(line, "DensityConstant", DensityConstant);
        enzo::read_param(line, "GasTempConstant", GasTempConstant);
        enzo::read_param(line, "RadTempConstant", RadTempConstant);
        enzo::read_param(line, "VelocityConstant", VelocityConstant);
        enzo::read_param(line, "ShockDir", ShockDir);
        enzo::read_param(line, "CGSType", CGSType);
      }  // end input from parameter file
      fclose(RHfptr);
    }
  }

  /* error checking */
  if (Mu != DEF_MU) {
    if (MyProcessorNumber == ROOT_PROCESSOR)
      enzo::print(
          stderr,
          "warning: mu ={:f} assumed in initialization; setting Mu = {:f} for consistency.\n", Mu,
          DEF_MU);
    Mu = DEF_MU;
  }

  // set up CoolData object if not already set up
  if (CoolData.ceHI == NULL)
    if (InitializeRateData(MetaData.Time) == FAIL) {
      enzo::print(stderr, "Error in InitializeRateData.\n");
      return FAIL;
    }

  // set some physical constants
  Real rc_lab = 137.20172;  // radiation constant [erg/cc/eV^4]
  Real rc_ast = 7.56e-15;   // radiation constant [erg/cc/K^4]
  Real Cv = 2.218056e+12;   // specific heat [erg/g/eV]  (From Lowrie setup)

  // Compute total gas energy (erg/gm) and radiation energy
  // density (erg/cc) from input temperatures
  Real gas_pressure = 0.0;
  if (CGSType == 1)
    gas_pressure = DensityConstant * kboltz * GasTempConstant / DEF_MU / mh;
  if (CGSType == 2)
    gas_pressure = (Gamma - 1.0) * Cv * DensityConstant * GasTempConstant;

  Real TEConstant =
      gas_pressure / (Gamma - 1.0) / DensityConstant + 0.5 * VelocityConstant * VelocityConstant;

  Real rc = 0.0;
  if (CGSType == 1)
    rc = rc_ast;
  if (CGSType == 2)
    rc = rc_lab;

  Real REConstant = rc * enzo::pow(RadTempConstant, 4.0);

  // set up the grid(s) on this level
  HierarchyEntry *Temp = &TopGrid;
  while (Temp != NULL) {
    if (Temp->GridData->RadHydroRadShockInitializeGrid(DensityConstant, TEConstant, REConstant,
                                                       VelocityConstant, ShockDir, local) == FAIL) {
      enzo::print(stderr, "Error in RadHydroRadShockInitializeGrid.\n");
      return FAIL;
    }
    Temp = Temp->NextGridThisLevel;
  }

  // set up field names and units
  Eint BaryonField = 0;
  DataLabel[BaryonField++] = DensName;
  DataLabel[BaryonField++] = TEName;
  if (DualEnergyFormalism)
    DataLabel[BaryonField++] = IEName;
  DataLabel[BaryonField++] = Vel0Name;
  DataLabel[BaryonField++] = Vel1Name;
  DataLabel[BaryonField++] = Vel2Name;
  DataLabel[BaryonField++] = RadName;

  for (Eint i = 0; i < BaryonField; i++)
    DataUnits[i] = NULL;

  return SUCCESS;

#else

  enzo::print(stderr, "Error: TRANSFER must be enabled for this test!\n");
  return FAIL;

#endif
}
