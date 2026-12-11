/***********************************************************************
/
/  INITIALIZE RADIATION-HYDRODYNAMICS TEST -- Grey Su-Olson Marshak Wave
/
/  written by: Daniel Reynolds and John Hayes
/  date:       June, 2007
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

Eint RadHydroGreyMarshakWaveInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid,
                                       TopGridData &MetaData, Eint local) {
#ifdef TRANSFER
  if (MyProcessorNumber == ROOT_PROCESSOR)
    enzo::print(stdout, "Entering RadHydroGreyMarshakWaveInitialize routine\n");

  const char *DensName = "Density";
  const char *TEName = "TotalEnergy";
  const char *IEName = "Internal_Energy";
  const char *Vel0Name = "x-velocity";
  const char *Vel1Name = "y-velocity";
  const char *Vel2Name = "z-velocity";
  const char *RadName = "Grey_Radiation_Energy";

  // Setup and parameters:
  //  1. ambient density (should be very small) - free parameter
  //  2. ambient radiation energy
  //  3. initial time step size
  //  4. propagation coordinate for marshak problem {0,1,2}
  Real RadHydroDensity = 1.0;
  Real RadHydroGasEnergy = 1.0;
  Real RadHydroRadEnergy = 1.0;
  Eint GreyMarshDir = 0;

  // overwrite parameters from RadHydroParamFile file, if it exists
  char line[MAX_LINE_LENGTH];
  if (MetaData.RadHydroParameterFname != NULL) {
    FILE *RHfptr;
    if ((RHfptr = fopen(MetaData.RadHydroParameterFname, "r")) != NULL) {
      while (fgets(line, MAX_LINE_LENGTH, RHfptr) != NULL) {
        // read relevant problem parameters
        enzo::read_param(line, "RadHydroDensity", RadHydroDensity);
        enzo::read_param(line, "RadHydroGasEnergy", RadHydroGasEnergy);
        enzo::read_param(line, "RadHydroRadEnergy", RadHydroRadEnergy);
        enzo::read_param(line, "GreyMarshDir", GreyMarshDir);
      }  // end input from parameter file
      fclose(RHfptr);
    }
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
    if (Temp->GridData->RadHydroGreyMarshakWaveInitializeGrid(
            RadHydroDensity, RadHydroGasEnergy, RadHydroRadEnergy, GreyMarshDir, local) == FAIL) {
      enzo::print(stderr, "Error in RadHydroGreyMarshakWaveInitializeGrid.\n");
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
