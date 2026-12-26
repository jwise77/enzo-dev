/***********************************************************************
/
/  SEARCH FOR NEW PARTICLES THAT EXCEED THE MINIMUM STAR MASS AND 
/  ACTIVATE THEM
/
/  written by: John Wise
/  date:       March, 2009
/  modified1:
/
************************************************************************/
#include <stdlib.h>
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
#include "Star.h"
#include "Hierarchy.h"
#include "TopGridData.h"
#include "LevelHierarchy.h"
#include "EnzoSubgridKernels.h"

/* Promote an unborn (type < 0) Star particle to active (type >= 0) once its accumulated
   Mass [Msun] meets the type-specific formation threshold (snapping values within
   kStarMassThresholdSnapTol of StarClusterMinimumMass or FinalMass).
   Inputs: Time and Timestep in code time units; updates type, Mass, and BirthTime
   (shifted slightly before Time to avoid floating-point comparison ties). */
void Star::ActivateNewStar(FLOAT Time, Real Timestep) {
  int StarType;
  if (this->IsUnborn()) {  // unborn
    const Real snap_tol = enzo::subgrid::kStarMassThresholdSnapTol;
    StarType = enzo::abs(type);
    switch (StarType) {
      case SimpleSource:
        type = StarType;
        break;
      case PopII:
        if (Mass >= StarClusterMinimumMass * (static_cast<Real>(1) - snap_tol)) {
          if (Mass < StarClusterMinimumMass) {
            Mass = StarClusterMinimumMass;
          }
          type = StarType;
          if (StarClusterUnresolvedModel)
            BirthTime = Time - Timestep;
          else
            // slightly before to avoid round-off errors in comparisons
            BirthTime = (1 - 1e-6) * Time;
        }
        break;
      case PopIII:
        if (Mass >= this->FinalMass * (static_cast<Real>(1) - snap_tol)) {
          if (Mass < this->FinalMass) {
            Mass = this->FinalMass;
          }
          type = StarType;
          BirthTime = (1 - 1e-6) * Time;
        }
        break;
      case PopIII_CF:
      case IndividualStar:
      case IndividualStarWD:
      case IndividualStarRemnant:
      case IndividualStarPopIII:
      case IndividualStarUnresolved:
      case NSBinary:
        type = static_cast<star_type>(StarType);
        break;
      case BlackHole:
        // nothing to do
        break;
      case MBH:  // probably you wouldn't need this activation routine anyway (see mbh_maker)
        type = StarType;
        break;
    }  // ENDSWITCH type
  }  // ENDIF FORMATION

  return;
}
