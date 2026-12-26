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

#define DEF_MU 0.5  // fully ionized hydrogen gas

// function prototypes
int InitializeRateData(FLOAT Time);

// Initialize the grey radiating shock test (TRANSFER required). Broadcasts
// density (g/cm^3), gas/radiation temperatures (K if CGSType==1, eV if 2),
// velocity (cm/s), ShockDir, and CGSType from RadHydroParameterFname across
// MPI ranks, converts to CGS total specific energy (erg/g) and radiation
// energy density (erg/cm^3) with Mu = 0.5, populates owned level-0 grids
// (gated by local), and registers the global FLD field schema.
int RadHydroRadShockInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid,
                               TopGridData &MetaData, int local) {
#ifdef TRANSFER
  if (MyProcessorNumber == ROOT_PROCESSOR)
    enzo::print(stdout, "Entering RadHydroRadShockInitialize routine\n");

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
  int ShockDir = 0;
  int CGSType = 1;

  // overwrite parameters from RadHydroParamFile file, if it exists
  char line[MAX_LINE_LENGTH];
  if (MetaData.RadHydroParameterFname != NULL) {
    std::string param_text;
    if (enzo::read_text_file_rank0_bcast(MetaData.RadHydroParameterFname, param_text)) {
      enzo::MemoryLineReader reader(param_text);
      while (reader.getline(line, MAX_LINE_LENGTH)) {
        // read relevant problem parameters
        enzo::read_param(line, "DensityConstant", DensityConstant);
        enzo::read_param(line, "GasTempConstant", GasTempConstant);
        enzo::read_param(line, "RadTempConstant", RadTempConstant);
        enzo::read_param(line, "VelocityConstant", VelocityConstant);
        enzo::read_param(line, "ShockDir", ShockDir);
        enzo::read_param(line, "CGSType", CGSType);
      }  // end input from parameter file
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
  enzo::init::RegisterGlobalFieldSchema(
      enzo::init::BuildRadHydroFLDFieldSchema(false, false, false, false), false);

  return SUCCESS;

#else

  enzo::print(stderr, "Error: TRANSFER must be enabled for this test!\n");
  return FAIL;

#endif
}
