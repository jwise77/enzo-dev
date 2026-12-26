//
/***********************************************************************
/
/  GRID CLASS ()
/
/  written by: David Collins
/  date:       2005?
/  modified1:
/
/  PURPOSE: The Orszag Tang Vortex.
/           ICs from Ryu, Dongsu; Miniati, Francesco; Jones, T. W.; Frank, Adam, 1998 
/
/  RETURNS:
/    SUCCESS or FAIL
/
************************************************************************/

#include "preincludes.h"
#include "macros_and_parameters.h"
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

// Problem initializer for the Orszag-Tang MHD vortex benchmark (Ryu et al. 1998
// adiabatic defaults, or Mignone 2007 isothermal state when MHD_Li && EOSType==3).
// Sets code-unit Density, Pressure, V0, and B0, registers field labels, and
// calls MHDOrszagTangInitGrid on host. Fails if DualEnergyFormalism is enabled.
int MHDOrszagTangInit(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid, TopGridData &MetaData,
                      ExternalBoundary &Exterior) {
  Real Density = 25.0 / (36 * pi);
  Real Pressure = 5.0 / (12 * pi);
  Real V0 = 1.0;
  Real B0 = 1 / sqrt(4 * pi);
  //The Isothermal initial conditions come from Mignone, JCP, 2007
  if ((HydroMethod == MHD_Li && EOSType == 3)) {
    Density = 1;
    V0 = IsothermalSoundSpeed;
    B0 = IsothermalSoundSpeed * sqrt(3. / 5.);
  }

  if (DualEnergyFormalism) {
    enzo::print(stderr, "MHDORszagTangInit: Dual Energy Formailism not completely installed.\n");
    return FAIL;
  }
  enzo::init::RegisterGlobalFieldSchema(enzo::init::BuildMHDOrszagTangFieldSchema());

  if (TopGrid.GridData->MHDOrszagTangInitGrid(Density, Pressure, V0, B0) == FAIL) {
    enzo::print(stderr, " Error in Orszag Tang\n");
    return FAIL;
  }

  return SUCCESS;
}
