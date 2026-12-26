/***********************************************************************
/
/  ACTIVE PARTICLE INITIALIZATION
/
/  written by: John Wise
/  date:       March, 2009
/  modified1:  November, 2011 (JHW) -- Converted to active particles.
/
/  PURPOSE: Prepare the active particles before going through the main
/  EvolveLevel grid loop.
/
************************************************************************/

#include <algorithm>
#include "preincludes.h"
#include "performance.h"
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "RadiationSource.h"
#include "Hierarchy.h"
#include "TopGridData.h"
#include "LevelHierarchy.h"
#include "ActiveParticle.h"
#include "particles/RankActiveParticleTable.h"

#define NO_DEBUG

PINT FindTotalNumberOfParticles(LevelHierarchyEntry *LevelArray[]);

#ifdef TRANSFER
void DeleteGlobalRadiationSources(void);
#endif

// Pre-level active-particle driver executed before the EvolveLevel grid loop on ThisLevel.
// Recomputes global particle counts, syncs RankActiveParticleTable, advances global particle
// ID counters past existing counts to avoid collisions, resets GlobalRadiationSources and sets
// CallEvolvePhotons under TRANSFER when RadiativeTransfer is enabled, and invokes every
// enabled plugin's BeforeEvolveLevel hook. Host-only; collective count query.
int ActiveParticleInitialize(HierarchyEntry *Grids[], TopGridData *MetaData, int NumberOfGrids,
                             LevelHierarchyEntry *LevelArray[], int ThisLevel) {
  int i;

  /* Return if this does not concern us */
  if (EnabledActiveParticlesCount == 0)
    return SUCCESS;

  LCAPERF_START("ActiveParticleInitialize");

  int *TotalActiveParticleCount = new int[NumberOfGrids]();

  MetaData->NumberOfParticles = FindTotalNumberOfParticles(LevelArray);
  NumberOfOtherParticles = MetaData->NumberOfParticles;  // - NumberOfActiveParticles;

  enzo::particles::RankActiveParticleTable::instance().sync_from_hierarchy(LevelArray);

  const PINT min_next_id =
      std::max<PINT>({0, NextParticleID, NextActiveParticleID,
                      NumberOfOtherParticles + static_cast<PINT>(NumberOfStarParticles) +
                          static_cast<PINT>(NumberOfActiveParticles)});
  NextActiveParticleID = min_next_id;
  NextParticleID = std::max<PINT>(NextParticleID, NextActiveParticleID);

  bool CallEvolvePhotons = false;

#ifdef TRANSFER
  /* If radiation sources exist, delete them */
  if (RadiativeTransfer == TRUE) {
    DeleteGlobalRadiationSources();

    GlobalRadiationSources = new RadiationSourceEntry;
    GlobalRadiationSources->NextSource = NULL;
    GlobalRadiationSources->PreviousSource = NULL;

    /* Determine whether EvolvePhotons will be called this timestep */

    FLOAT GridTime = LevelArray[ThisLevel]->GridData->ReturnTime();
    Real dt = LevelArray[ThisLevel]->GridData->ReturnTimeStep();
    if ((GridTime + dt > PhotonTime && LevelArray[ThisLevel + 1] == NULL) ||
        MetaData->FirstTimestepAfterRestart)
      CallEvolvePhotons = true;
  }
#endif /* TRANSFER */

  /* Call initialization routines for each active particle type */

  int ActiveParticleID;

  for (i = 0; i < EnabledActiveParticlesCount; i++) {
    ActiveParticleType_info *ActiveParticleTypeToEvaluate = EnabledActiveParticles[i];
    ActiveParticleID = ActiveParticleTypeToEvaluate->GetEnabledParticleID();

    ActiveParticleTypeToEvaluate->BeforeEvolveLevel(Grids, MetaData, NumberOfGrids, LevelArray,
                                                    ThisLevel, CallEvolvePhotons,
                                                    TotalActiveParticleCount, ActiveParticleID);
  }

  delete[] TotalActiveParticleCount;

  LCAPERF_STOP("ActiveParticleInitialize");
  return SUCCESS;
}
