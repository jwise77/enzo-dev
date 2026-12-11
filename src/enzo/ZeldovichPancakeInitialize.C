
/***********************************************************************
/
/  INITIALIZE A ZELDOVICH PANCAKE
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

void WriteListOfFloats(FILE *fptr, Eint N, Real floats[]);

Eint GetUnits(Real *DensityUnits, Real *LengthUnits, Real *TemperatureUnits, Real *TimeUnits,
              Real *VelocityUnits, FLOAT Time);

Eint MHDCTSetupFieldLabels();
Eint ZeldovichPancakeInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid,
                                TopGridData &MetaData) {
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

  /* declarations */

  char line[MAX_LINE_LENGTH];
  Eint ret;

  /* Error check. */

  if (!ComovingCoordinates) {
    ENZO_FAIL("ComovingCoordinates must be TRUE!\n");
  }

  if (!SelfGravity)
    enzo::print(stderr, "ZeldovichPancake: gravity is off!?!\n");
  if (CellFlaggingMethod[0] < 2)
    enzo::print(stderr, "ZeldovichPancake: check CellFlaggingMethod.\n");

  /* set default parameters */

  Eint ZeldovichPancakeDirection = 0;                        // along the x-axis
  Real ZeldovichPancakeCentralOffset = 0.0;                  // no offset
  Real ZeldovichPancakeOmegaBaryonNow = 1.0;                 // standard
  Real ZeldovichPancakeOmegaCDMNow = 0.0;                    // no dark matter
  Real ZeldovichPancakeCollapseRedshift = 1.0;               // free parameter
  Real ZeldovichPancakeInitialTemperature = 100;             // whatever
  Real ZeldovichPancakeInitialGasVelocity = 0.0;             // km/s
  Real ZeldovichPancakeInitialUniformBField[MAX_DIMENSION];  // in Gauss

  for (Eint dim = 0; dim < MAX_DIMENSION; dim++) {
    ZeldovichPancakeInitialUniformBField[dim] = 0.0;
  }

  /* read input from file */

  while (fgets(line, MAX_LINE_LENGTH, fptr) != NULL) {
    ret = 0;

    /* read parameters */

    ret += enzo::read_param(line, "ZeldovichPancakeDirection", ZeldovichPancakeDirection);
    ret += enzo::read_param(line, "ZeldovichPancakeCentralOffset", ZeldovichPancakeCentralOffset);
    ret += enzo::read_param(line, "ZeldovichPancakeOmegaBaryonNow", ZeldovichPancakeOmegaBaryonNow);
    ret += enzo::read_param(line, "ZeldovichPancakeOmegaCDMNow", ZeldovichPancakeOmegaCDMNow);
    ret += enzo::read_param(line, "ZeldovichPancakeCollapseRedshift",
                            ZeldovichPancakeCollapseRedshift);
    ret += enzo::read_param(line, "ZeldovichPancakeInitialTemperature",
                            ZeldovichPancakeInitialTemperature);
    ret += enzo::read_param(line, "ZeldovichPancakeInitialGasVelocity",
                            ZeldovichPancakeInitialGasVelocity);
    ret += enzo::read_param_array(line, "ZeldovichPancakeInitialUniformBField",
                                  ZeldovichPancakeInitialUniformBField, 3);

    /* if the line is suspicious, issue a warning */

    if (ret == 0 && strstr(line, "=") && strstr(line, "ZeldovichPancake"))
      enzo::print(stderr, "warning: the following parameter line was not interpreted:\n{}\n", line);
  }

  /* Convert from Gauss */
  Real DensityUnits = 1, LengthUnits = 1, TemperatureUnits = 1, TimeUnits = 1, VelocityUnits = 1,
       PressureUnits = 1., MagneticUnits = 1.;

  if (GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits,
               InitialTimeInCodeUnits) == FAIL) {
    ENZO_FAIL("Error in GetUnits.");
  }
  PressureUnits = DensityUnits * (LengthUnits / TimeUnits) * (LengthUnits / TimeUnits);
  MagneticUnits = sqrt(PressureUnits * 4.0 * pi);

  for (Eint dim = 0; dim < MAX_DIMENSION; dim++)
    ZeldovichPancakeInitialUniformBField[dim] /= MagneticUnits;

  /* set up grid */

  if (TopGrid.GridData->ZeldovichPancakeInitializeGrid(
          ZeldovichPancakeDirection, ZeldovichPancakeCentralOffset, ZeldovichPancakeOmegaBaryonNow,
          ZeldovichPancakeOmegaCDMNow, ZeldovichPancakeCollapseRedshift,
          ZeldovichPancakeInitialTemperature, ZeldovichPancakeInitialGasVelocity,
          ZeldovichPancakeInitialUniformBField) == FAIL) {
    ENZO_FAIL("Error in ZeldovichPancakeInitializeGrid.\n");
  }

  /* set up field names and units */

  Eint i = 0;
  DataLabel[i++] = DensName;
  DataLabel[i++] = Vel1Name;
  if (MaxVelocityIndex > 1)
    DataLabel[i++] = Vel2Name;
  if (MaxVelocityIndex > 2)
    DataLabel[i++] = Vel3Name;
  DataLabel[i++] = TEName;
  if (DualEnergyFormalism)
    DataLabel[i++] = GEName;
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

  for (Eint count = 0; count < i; count++)
    DataUnits[count] = NULL;
  MHDCTSetupFieldLabels();

  /* Write parameters to parameter output file */

  if (MyProcessorNumber == ROOT_PROCESSOR) {
    enzo::print(Outfptr, "ZeldovichPancakeDirection          = {}\n", ZeldovichPancakeDirection);
    enzo::print(Outfptr, "ZeldovichPancakeCentralOffset      = {:f}\n",
                ZeldovichPancakeCentralOffset);
    enzo::print(Outfptr, "ZeldovichPancakeOmegaBaryonNow     = {:f}\n",
                ZeldovichPancakeOmegaBaryonNow);
    enzo::print(Outfptr, "ZeldovichPancakeOmegaCDMNow        = {:f}\n",
                ZeldovichPancakeOmegaCDMNow);
    enzo::print(Outfptr, "ZeldovichPancakeCollapseRedshift   = {:f}\n",
                ZeldovichPancakeCollapseRedshift);
    enzo::print(Outfptr, "ZeldovichPancakeInitialTemperature = {:f}\n",
                ZeldovichPancakeInitialTemperature);
    enzo::print(Outfptr, "ZeldovichPancakeInitialGasVelocity = {:f}\n",
                ZeldovichPancakeInitialGasVelocity);

    for (Eint dim = 0; dim < MAX_DIMENSION; dim++)
      ZeldovichPancakeInitialUniformBField[dim] *= MagneticUnits;
    enzo::print(Outfptr, "ZeldovichPancakeInitialUniformBField = ");
    WriteListOfFloats(Outfptr, 3, ZeldovichPancakeInitialUniformBField);
  }

  return SUCCESS;
}
