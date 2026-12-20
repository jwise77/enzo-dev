/***********************************************************************
/
/  GRID CLASS (SET THE ENERGY TO PROVIDE MINIMAL PRESSURE SUPPORT)
/
/  written by: Greg Bryan
/  date:       November, 1998
/  modified1:
/
/  PURPOSE:
/
/  NOTE:
/
************************************************************************/

#include <stdio.h>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "EnzoGridContext.h"
#include "CosmologyParameters.h"
#include "EnzoEOS.h"
#include "phys_constants.h"

/* function prototypes */

Eint grid::SetMinimumSupport(Real &MinimumSupportEnergyCoefficient) {
  if (NumberOfBaryonFields > 0) {
    const auto units = this->BuildUnitContext();

    /* Calculate scaling factor for minimum pressure */

    MinimumSupportEnergyCoefficient =
        enzo::eos::minimum_support_energy_coeff(GravitationalConstant, Gamma, units.afloat(),
                                                MinimumPressureSupportParameter, CellWidth[0][0]);

  }  // end: if (NumberOfBaryonFields > 0)

  return SUCCESS;
}
