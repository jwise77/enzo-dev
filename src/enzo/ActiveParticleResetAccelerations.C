/***********************************************************************
/
/  ACTIVE PARTICLE RESET ACCELERATION
/
/  written by: John Regan
/  date:       June, 2016
/  modified1:  
/
/  PURPOSE: This allows active particles to remain fixed in comoving space
/
************************************************************************/

#ifdef USE_MPI
#endif
#include "preincludes.h"
#include "ErrorExceptions.h"
#include "performance.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "Hierarchy.h"
#include "TopGridData.h"
#include "LevelHierarchy.h"
#include "CommunicationUtilities.h"
#include "ActiveParticle.h"

#define DEBUG 0

/*
 * Reset the acceleration for the given active particle
 * What is passed in is a 1 D arrays referring to a single direction 
 * for all active particles. We then loop over all active particles 
 * and call the API hook. 
 */
Eint ActiveParticleResetAccelerations(Real *ActiveParticleAcceleration,
                                      Eint NumberOfActiveParticles,
                                      ActiveParticleList<ActiveParticleType> &ActiveParticles) {
  if (NumberOfActiveParticles <= 0 || ActiveParticleAcceleration == NULL) {
    return SUCCESS;
  }

  /* Call reset acceleration routine for each active particle's type. */

  for (Eint p = 0; p < NumberOfActiveParticles; p++) {
    const Eint ap_id = ActiveParticles[p]->GetEnabledParticleID();
    if (ap_id >= 0 && ap_id < EnabledActiveParticlesCount &&
        EnabledActiveParticles[ap_id] != NULL) {
      EnabledActiveParticles[ap_id]->ResetAcceleration(&ActiveParticleAcceleration[p]);
    }
  }

  return SUCCESS;
}
