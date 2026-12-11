#include <math.h>
#include <string.h>
#include <stdio.h>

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

Eint MHDLoopInit(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid, TopGridData &MetaData,
                 ExternalBoundary &Exterior) {
  Real Density = 25.0 / (36 * pi);
  Real Pressure = 5.0 / (12 * pi);
  Real Vx = 0.0, Vy = 0.0, Vz = 0.0;
  Real B0 = 1e-3;
  FLOAT R0 = 0.3;
  FLOAT Center[3];
  Eint CurrentAxis = 2;
  for (Eint dim = 0; dim < 3; dim++)
    Center[dim] = 0.5 * (DomainLeftEdge[dim] + DomainRightEdge[dim]);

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
  Eint i = 0;

  DataLabel[i++] = DensName;
  if (EquationOfState == 0) {
    DataLabel[i++] = TEName;
  }
  DataLabel[i++] = Vel1Name;
  DataLabel[i++] = Vel2Name;
  DataLabel[i++] = Vel3Name;
  if (UseMHD) {
    DataLabel[i++] = BxName;
    DataLabel[i++] = ByName;
    DataLabel[i++] = BzName;
    DataLabel[i++] = PhiName;
  }
  if (DualEnergyFormalism)
    DataLabel[i++] = GEName;

  for (Eint j = 0; j < i; j++)
    DataUnits[j] = NULL;

  MHDLabel[0] = "BxF";
  MHDLabel[1] = "ByF";
  MHDLabel[2] = "BzF";

  MHDeLabel[0] = "Ex";
  MHDeLabel[1] = "Ey";
  MHDeLabel[2] = "Ez";

  MHDUnits[0] = "FourPiGauss";
  MHDUnits[1] = "FourPiGauss";
  MHDUnits[2] = "FourPiGauss";

  MHDeUnits[0] = "FourPiGauss";
  MHDeUnits[1] = "FourPiGauss";
  MHDeUnits[2] = "FourPiGauss";

  MHDUnits[0] = "None";
  MHDUnits[1] = "None";
  MHDUnits[2] = "None";

  MHDeUnits[0] = "None";
  MHDeUnits[1] = "None";
  MHDeUnits[2] = "None";

  char line[MAX_LINE_LENGTH];

  while (fgets(line, MAX_LINE_LENGTH, fptr) != NULL) {
    enzo::read_param(line, "MHDLoopDensity", Density);
    enzo::read_param(line, "MHDLoopPressure", Pressure);
    enzo::read_param(line, "MHDLoopVx", Vx);
    enzo::read_param(line, "MHDLoopVy", Vy);
    enzo::read_param(line, "MHDLoopVz", Vz);
    enzo::read_param(line, "MHDLoopB0", B0);
    enzo::read_param(line, "MHDLoopR0", R0);
    enzo::read_param(line, "MHDLoopCurrentAxis", CurrentAxis);
    enzo::read_param_array(line, "MHDLoopCenter", Center, 3);
  }
  if (TopGrid.GridData->MHDLoopInitGrid(Density, Pressure, Vx, Vy, Vz, B0, R0, Center,
                                        CurrentAxis) == FAIL) {
    ENZO_FAIL("Error in MHDLoopInitGrid\n");
  }

  return SUCCESS;
}
