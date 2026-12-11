/***********************************************************************
/
/  INITIALIZE RADIATION-HYDRODYNAMICS TEST -- EVOLVE A CONSTANT FIELD
/
/  written by: Daniel Reynolds
/  date:       November, 2006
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

// function prototypes
Eint InitializeRateData(FLOAT Time);

Eint RadHydroStreamTestInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid,
                                  TopGridData &MetaData, Eint local) {
#ifdef TRANSFER

  if (debug)
    enzo::print(stdout, "Entering RadHydroStreamTestInitialize routine\n");

  const char *DensName = "Density";
  const char *TEName = "TotalEnergy";
  const char *IEName = "Internal_Energy";
  const char *Vel0Name = "x-velocity";
  const char *Vel1Name = "y-velocity";
  const char *Vel2Name = "z-velocity";
  const char *RadName = "Grey_Radiation_Energy";

  // local declarations

  enzo::print("Setting up problem with rank = {}\n", MetaData.TopGridRank);

  // Setup and parameters:
  //  1. ambient density (should be very small) - free parameter
  //  2. ambient radiation energy
  //  3. initial time step size
  //  4. dimension for streaming test problem {0,1,2}
  //  5. direction for streaming radiation {0:l->r, 1:r->l}
  Real RadHydroDensity = 1.0;
  Real RadHydroRadEnergy = 1.0e-10;
  Eint RadStreamDim = 0;
  Eint RadStreamDir = 0;

  // overwrite parameters from RadHydroParamFile file, if it exists
  char line[MAX_LINE_LENGTH];
  if (MetaData.RadHydroParameterFname != NULL) {
    FILE *RHfptr;
    if ((RHfptr = fopen(MetaData.RadHydroParameterFname, "r")) != NULL) {
      while (fgets(line, MAX_LINE_LENGTH, RHfptr) != NULL) {
        // read relevant problem parameters
        enzo::read_param(line, "RadHydroDensity", RadHydroDensity);
        enzo::read_param(line, "RadHydroRadEnergy", RadHydroRadEnergy);
        enzo::read_param(line, "RadStreamDim", RadStreamDim);
        enzo::read_param(line, "RadStreamDir", RadStreamDir);
      }  // end input from parameter file
      fclose(RHfptr);
    }
  }

  // ensure molecular weight is consistent
  if (Mu != 0.6) {
    if (MyProcessorNumber == ROOT_PROCESSOR)
      enzo::print(
          stderr,
          "warning: mu = 0.6 assumed in initialization; setting mu = 0.6 for consistency.\n");
    Mu = 0.6;
  }

  // ensure that streaming dimension is active for this rank
  if (RadStreamDim >= MetaData.TopGridRank) {
    enzo::print(stderr, "RadStreamDim = {} illegal for rank = {}!\n", RadStreamDim,
                MetaData.TopGridRank);
    return FAIL;
  }

  // set up CoolData object if not already set up
  if (CoolData.ceHI == NULL)
    if (InitializeRateData(MetaData.Time) == FAIL) {
      enzo::print(stderr, "Error in InitializeRateData.\n");
      return FAIL;
    }

  // set up the grid(s) on this level
  HierarchyEntry *Temp = &TopGrid;
  while (Temp != NULL) {
    if (Temp->GridData->RadHydroStreamTestInitializeGrid(
            RadHydroDensity, RadHydroRadEnergy, RadStreamDim, RadStreamDir, local) == FAIL) {
      enzo::print(stderr, "Error in RadHydroStreamTestInitializeGrid.\n");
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
