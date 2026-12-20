#include <math.h>
#include <string.h>
#include <stdio.h>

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

  enzo::init::RegisterGlobalFieldSchema(enzo::init::BuildMHDBlastLoopFieldSchema(false, false));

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
