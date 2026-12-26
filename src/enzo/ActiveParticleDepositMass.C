/***********************************************************************
/
/  ACTIVE PARTICLE DEPOSIT MASS
/
/  written by: Stephen Skory
/  date:       October, 2012
/  modified1:  
/
/  PURPOSE: This allows active particles to deposit mass into the temporary
/           buffers for computing the gravitational potential.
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
#include "particles/RankActiveParticleTable.h"

// Syncs the rank-local active-particle CSR table from LevelArray and dispatches each enabled
// plugin's DepositMass hook on `level` to populate temporary gravitating mass buffers. Returns
// immediately if no active-particle types are enabled. Host-only.
int ActiveParticleDepositMass(HierarchyEntry *Grids[], TopGridData *MetaData, int NumberOfGrids,
                              LevelHierarchyEntry *LevelArray[], int level) {
  int i;

  if (EnabledActiveParticlesCount == 0)
    return SUCCESS;

  LCAPERF_START("ActiveParticleFinalize");

  enzo::particles::RankActiveParticleTable::instance().sync_from_hierarchy(LevelArray);

  /* Call mass deposit routines for each active particle type  */

  int ActiveParticleID;

  for (i = 0; i < EnabledActiveParticlesCount; i++) {
    ActiveParticleType_info *ActiveParticleTypeToEvaluate = EnabledActiveParticles[i];
    ActiveParticleID = ActiveParticleTypeToEvaluate->GetEnabledParticleID();

    ActiveParticleTypeToEvaluate->DepositMass(Grids, MetaData, NumberOfGrids, LevelArray, level,
                                              ActiveParticleID);
  }

  LCAPERF_STOP("ActiveParticleFinalize");
  return SUCCESS;
}
