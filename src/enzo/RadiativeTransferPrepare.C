/***********************************************************************
/
/  PREPARE THE RADIATIVE TRANSFER MODULE
/
************************************************************************/

#include <cmath>
#include <cstdio>
#include <cstdlib>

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
#include "LevelHierarchy.h"
#include "StarParticleData.h"
#include "particles/RankStarTable.h"

int RadiativeTransferComputeTimestep(LevelHierarchyEntry *LevelArray[], TopGridData *MetaData,
                                     Real dtLevelAbove, int level);
int StarParticleRadTransfer(LevelHierarchyEntry *LevelArray[], int level);
int RestartPhotons(TopGridData *MetaData, LevelHierarchyEntry *LevelArray[], int level);

// Prepare the ray-tracing radiative transfer module before EvolvePhotons:
// on the finest level advancing past PhotonTime, recompute dtPhoton (code
// time), refresh global star counts/lifetimes, and emit star photon packages
// (except ProblemType 50). On the first step after restart, call
// RestartPhotons and refresh dtPhoton. Collective across MPI ranks on level.
int RadiativeTransferPrepare(LevelHierarchyEntry *LevelArray[], int level, TopGridData *MetaData,
                             Real dtLevelAbove) {
  if (!RadiativeTransfer) {
    return SUCCESS;
  }

  const FLOAT GridTime = LevelArray[level]->GridData->ReturnTime();
  const FLOAT dt = LevelArray[level]->GridData->ReturnTimeStep();

  /* Only prepare if we're on the finest level and entering EvolvePhotons */
  if (GridTime + dt > PhotonTime && LevelArray[level + 1] == NULL) {
    RadiativeTransferComputeTimestep(LevelArray, MetaData, dtLevelAbove, level);
    if (ProblemType != 50) {
      enzo::stars::RefreshGlobalStarCountAndMinLifetime(LevelArray);
      if (G_TotalNumberOfStars > 0 || StarParticleCreation || StarParticleFeedback) {
        StarParticleRadTransfer(LevelArray, level);
      }
    }
  }

  /* On first timestep after restart, step back one light-crossing time to rebuild radiation fields. */
  if (MetaData->FirstTimestepAfterRestart == TRUE) {
    if (RestartPhotons(MetaData, LevelArray, level) == FAIL) {
      ENZO_FAIL("Error in RestartPhotons.\n");
    }
    RadiativeTransferComputeTimestep(LevelArray, MetaData, dtLevelAbove, level);
  }

  return SUCCESS;
}
