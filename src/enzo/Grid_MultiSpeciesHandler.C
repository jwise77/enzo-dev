/***********************************************************************
/
/  GRID CLASS (HANDLE CALLING AND SOLVING COOLING/CHEMISTRY)
/
/  written by: Matthew Turk
/  date:       June, 2009
/  modified1:
/
/  PURPOSE: Move logic for chemistry/cooling module selection here
/
/  RETURNS:
/    SUCCESS or FAIL
/
************************************************************************/

#include "preincludes.h"
#include "performance.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"

void EnzoSetGrackleRTIntermediateStep(int step);

// Dispatches chemistry and radiative cooling for this grid when MultiSpecies or
// RadiativeCooling is enabled and GadgetEquilibriumCooling is off. Routes to
// GrackleWrapper (USE_GRACKLE with grackle_data->use_grackle), coupled
// SolveRateAndCoolEquations, or split SolveRateEquations / SolveRadiativeCooling,
// then resets energies for ProblemType == 62. Ownership/residency checks occur in callees.
int grid::MultiSpeciesHandler(Real dt_factor, Real time_offset_frac) {
  if ((!MultiSpecies) && (!RadiativeCooling))
    return SUCCESS;
  if (GadgetEquilibriumCooling != 0)
    return SUCCESS;

  LCAPERF_START("grid_MultiSpeciesHandler");

#ifdef USE_GRACKLE
  if (grackle_data->use_grackle == TRUE) {
    EnzoSetGrackleRTIntermediateStep(FALSE);
    if (this->GrackleWrapper(dt_factor, time_offset_frac) == FAIL) {
      ENZO_FAIL("Error in GrackleWrapper.\n");
    }
    return SUCCESS;
  }
#endif

  if (MultiSpecies && RadiativeCooling) {
    int RTCoupledSolverIntermediateStep = FALSE;
    this->SolveRateAndCoolEquations(RTCoupledSolverIntermediateStep, dt_factor, time_offset_frac);
  } else {
    if (MultiSpecies)
      this->SolveRateEquations(dt_factor, time_offset_frac);
    if (RadiativeCooling)
      this->SolveRadiativeCooling(dt_factor, time_offset_frac);
  }

  if (ProblemType == 62)
    this->CoolingTestResetEnergies();

  LCAPERF_STOP("grid_MultiSpeciesHandler");
  return SUCCESS;
}
