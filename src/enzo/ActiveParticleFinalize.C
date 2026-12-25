/***********************************************************************
/
/  ACTIVE PARTICLE INITIALIZATION
/
/  written by: John Wise
/  date:       March, 2009
/  modified1:  November, 2011 (JHW) -- converting to active particles
/
/  PURPOSE: Contains all routines to finalize the active particles.
/
************************************************************************/
#ifdef USE_MPI
#endif
#include <algorithm>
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
#include "mctp/MCTracerBaryonCycle.h"
#include "particles/RankActiveParticleTable.h"
#include "particles/RankParticleStore.h"

#define NO_DEBUG

/* prototypes */

int CommunicationUpdateActiveParticleCount(HierarchyEntry *Grids[], TopGridData *MetaData,
                                           int NumberOfGrids,
                                           int TotalActiveParticleCountPrevious[]);

int ActiveParticleFinalize(HierarchyEntry *Grids[], TopGridData *MetaData, int NumberOfGrids,
                           LevelHierarchyEntry *LevelArray[], int level,
                           int NumberOfNewActiveParticles[]) {
  int i;

  if (EnabledActiveParticlesCount == 0)
    return SUCCESS;

  LCAPERF_START("ActiveParticleFinalize");

  /* Update the active particle counters and refresh rank-local active particle CSR tables. */

  CommunicationUpdateActiveParticleCount(Grids, MetaData, NumberOfGrids,
                                         NumberOfNewActiveParticles);
  enzo::particles::RankActiveParticleTable::instance().sync_from_hierarchy(LevelArray);
  if (enzo::mctp::IsBaryonCycleActive()) {
    const int cyc = LevelCycleCount[std::clamp(level, 0, MAX_DEPTH_OF_HIERARCHY - 1)];
    if (enzo::mctp::FlushPendingLevelActiveParticleEvents(LevelArray, level, cyc) == FAIL) {
      return FAIL;
    }
  }

  /* Call finalization routines for each active particle type  */

  int ActiveParticleID;

  for (i = 0; i < EnabledActiveParticlesCount; i++) {
    ActiveParticleType_info *ActiveParticleTypeToEvaluate = EnabledActiveParticles[i];
    ActiveParticleID = ActiveParticleTypeToEvaluate->GetEnabledParticleID();

    ActiveParticleTypeToEvaluate->AfterEvolveLevel(Grids, MetaData, NumberOfGrids, LevelArray,
                                                   level, NumberOfNewActiveParticles,
                                                   ActiveParticleID);
  }

  enzo::particles::RankActiveParticleTable::instance().sync_from_hierarchy(LevelArray);
  enzo::particles::RankParticleStore::instance().flush_pending_device_mirrors();
  LCAPERF_STOP("ActiveParticleFinalize");
  return SUCCESS;
}
