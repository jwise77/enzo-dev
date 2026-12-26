/***********************************************************************
/
/  INITIALIZE FREE-STREAMING RADIATION TEST -- INITIALLY ZERO FIELD 
/  WITH MULTIPLE RANDOMLY-LOCATED SOURCES IN EACH SUBDOMAIN
/
/  written by: Daniel Reynolds
/  date:       June 2009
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

/* default constants */
#define DEFAULT_MU 0.6  // mean molecular mass
#define MIN_TEMP 1.0    // minimum temperature [K]

// function prototypes
int InitializeRateData(FLOAT Time);

// Initializes the free-streaming multi-source radiation test (requires TRANSFER).
// Reads optional FSProb* parameters from MetaData.RadHydroParameterFname via rank-0
// broadcast, enforces Mu = 0.6, populates all grids on TopGrid's level with uniform gas
// and radiation fields via FSMultiSourceInitializeGrid (local selects rank-local grids),
// and registers the FLD radiation-hydrodynamics field schema. Returns FAIL without TRANSFER.
int FSMultiSourceInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid,
                            TopGridData &MetaData, int local) {
#ifdef TRANSFER
  if (MyProcessorNumber == ROOT_PROCESSOR)
    enzo::print(stdout, "Entering FSMultiSourceInitialize routine\n");

  // local declarations
  char line[MAX_LINE_LENGTH];

  // Setup and parameters:
  Real Density = 10.0;
  Real X0Velocity = 0.0;
  Real X1Velocity = 0.0;
  Real X2Velocity = 0.0;
  Real TEnergy = 1.0;
  Real RadiationEnergy = 10.0;

  // overwrite input from RadHydroParamFile file, if it exists
  if (MetaData.RadHydroParameterFname != NULL) {
    std::string param_text;
    if (enzo::read_text_file_rank0_bcast(MetaData.RadHydroParameterFname, param_text)) {
      enzo::MemoryLineReader reader(param_text);
      while (reader.getline(line, MAX_LINE_LENGTH)) {
        // read relevant problem parameters
        enzo::read_param_multi(line, "FSProbVelocity", X0Velocity, X1Velocity, X2Velocity);
        enzo::read_param(line, "FSProbDensity", Density);
        enzo::read_param(line, "FSProbTEnergy", TEnergy);
        enzo::read_param(line, "FSProbRadiationEnergy", RadiationEnergy);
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

  // set up the grid(s) on this level
  if (debug)
    enzo::print("FSMultiSourceInitialize: calling grid initializer\n");
  HierarchyEntry *Temp = &TopGrid;
  while (Temp != NULL) {
    if (Temp->GridData->FSMultiSourceInitializeGrid(Density, X0Velocity, X1Velocity, X2Velocity,
                                                    TEnergy, RadiationEnergy, local) == FAIL) {
      enzo::print(stderr, "Error in Grid_FSMultiSourceInitializeGrid.\n");
      return FAIL;
    }
    Temp = Temp->NextGridThisLevel;
  }

  // set up field names and units
  enzo::init::RegisterGlobalFieldSchema(
      enzo::init::BuildRadHydroFLDFieldSchema(false, false, false, false, "Internal_Energy",
                                              "FS_Radiation", false),
      false);

  return SUCCESS;

#else

  enzo::print(stderr, "Error: TRANSFER must be enabled for this test!\n");
  return FAIL;

#endif
}
