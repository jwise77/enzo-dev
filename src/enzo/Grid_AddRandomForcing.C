/***********************************************************************
/
/  GRID CLASS (ADD RANDOM FORCING FIELDS TO VELOCITIES)
/
/  written by: Alexei Kritsuk
/  date:       January, 2004
/  modified1:
/
/  PURPOSE:
/
/  RETURNS:
/    SUCCESS or FAIL
/
************************************************************************/

#include <stdio.h>
#include "ErrorExceptions.h"
#include "performance.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "EnzoHydroConfig.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"

// Apply random or stochastic turbulence forcing increments to velocity and
// total energy (except Zeus_Hydro and isothermal MHD_Li with EOSType == 3) on
// the owning grid. Scales RandomForcingField by (*norm) * dtFixed / dtTopGrid
// or DrivingField by dtFixed * DrivingEfficiency; toggles MHD_Li total energy
// between conserved and specific frames around the kick.
int grid::AddRandomForcing(Real *norm, Real dtTopGrid) {
  if (ProcessorNumber != MyProcessorNumber)
    return SUCCESS;

  int i, dim;
  Real *ForcingField[MAX_DIMENSION] = {NULL};
  Real levelNorm = (*norm) * dtFixed / dtTopGrid;

  // use original RandomForcing field
  if (RandomForcing) {
    this->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
    for (dim = 0; dim < GridRank; dim++)
      ForcingField[dim] = RandomForcingField[dim];

    if (dtTopGrid == 0.0)
      ERROR_MESSAGE;
    levelNorm = (*norm) * dtFixed / dtTopGrid;

    // use StochasticForcing across non-RK active hydro/MHD solvers
    // (RK2 solvers apply DrivingField inside src/enzo/rk/RkKernels.h)
  } else if (UseDrivingField && enzo::hydro::is_active(HydroMethod) &&
             !enzo::hydro::is_rk(HydroMethod)) {
    this->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
    int Drive1Num, Drive2Num, Drive3Num;
    if (this->IdentifyDrivingFields(Drive1Num, Drive2Num, Drive3Num) == FAIL) {
      enzo::print("grid::AddRandomForcing: canot identify driving fields.\n");
      return FAIL;
    }

    for (dim = 0; dim < GridRank; dim++)
      ForcingField[dim] = BaryonField[Drive1Num + dim];

    // Apply DrivingEfficiency consistently with RK solvers.
    levelNorm = dtFixed * DrivingEfficiency;

    /* Return if this doesn't concern us. */
  } else
    return SUCCESS;

  /* Find fields: density, total energy, velocity1-3. */

  int DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum;

  LCAPERF_START("grid_AddRandomForcing");

  if (this->IdentifyPhysicalQuantities(DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum) == FAIL) {
    ENZO_FAIL("GARF: Error in IdentifyPhysicalQuantities.\n");
  }

  /* error check. */

  if (ForcingField[0] == NULL)
    ERROR_MESSAGE;

  if (ForcingField[0][0] == 0.0)
    ERROR_MESSAGE;
  //fprintf(stderr, "TopGridTimeStep: %g\n", dtTopGrid);

  /* compute the field size */

  int size = 1;
  for (dim = 0; dim < GridRank; dim++)
    size *= GridDimension[dim];

  /* update total energy first. */

  if (levelNorm <= 0.0)
    WARNING_MESSAGE;

  if (HydroMethod == MHD_Li)
    MHDCT_ConvertEnergyToSpecificC();  //See docs or Grid_MHDCTEnergyToggle.C for if/when this is done

  /* do not do the update if using ZEUS */

  if (HydroMethod != Zeus_Hydro && !(HydroMethod == MHD_Li && EOSType == 3))
    for (i = 0; i < size; i++)
      for (dim = 0; dim < GridRank; dim++) {
        BaryonField[TENum][i] +=
            BaryonField[Vel1Num + dim][i] * ForcingField[dim][i] * levelNorm +
            0.5 * ForcingField[dim][i] * levelNorm * ForcingField[dim][i] * levelNorm;
      }

  /* add velocity perturbation to velocity fields. */

  for (dim = 0; dim < GridRank; dim++)
    for (i = 0; i < size; i++)
      BaryonField[Vel1Num + dim][i] += ForcingField[dim][i] * levelNorm;

  if (HydroMethod == MHD_Li)
    MHDCT_ConvertEnergyToConservedC();  //See docs or Grid_MHDCTEnergyToggle.C for if/when this is done

  LCAPERF_STOP("grid_AddRandomForcing");
  return SUCCESS;
}
