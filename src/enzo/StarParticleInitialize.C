/***********************************************************************
/
/  STAR PARTICLE INITIALIZATION (RankStarTable + DistributedSphereEngine)
/
************************************************************************/

#include <stdio.h>
#include <stdlib.h>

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
#include "StarParticleData.h"
#include "EnzoChemicalRegistry.h"
#include "Star.h"
#include "particles/RankParticleRebin.h"
#include "particles/RankStarChemicalTable.h"
#include "particles/RankStarTable.h"
#include "star/IndividualStarParams.h"
#include "star/IndividualStarTables.h"
#include "star/PopIIINSMPhysics.h"
#include "star/StellarYieldTables.h"

int StarParticlePopIII_IMFInitialize(void);
int StarParticleMergeNew(LevelHierarchyEntry *LevelArray[]);
int StarParticleMergeMBH(LevelHierarchyEntry *LevelArray[], TopGridData *MetaData = nullptr);
PINT FindTotalNumberOfParticles(LevelHierarchyEntry *LevelArray[]);
void RecordTotalStarParticleCount(HierarchyEntry *Grids[], int NumberOfGrids,
                                  int TotalStarParticleCountPrevious[]);

// Level-step entry point invoked before hydro/star evolution on ThisLevel to synchronize
// star-particle tables, run global pre-step merges, and refresh stellar feedback flags.
//
// Architecture & invariants: Ensures Pop III IMF, individual-star evolutionary/radiation
// tables, stellar yield HDF5 tables, and RankStarChemicalTable schemas are loaded, then
// rebuilds (on restart) or discovers/syncs RankStarTable StarRecordPOD entries and refreshes
// G_TotalNumberOfStars and global minimum stellar lifetime. Pre-step StarParticleMergeNew
// collectives are skipped with zero MPI traffic when rank-symmetric NextParticleID is
// unchanged, followed by StarParticleMergeMBH when > 1 MBH exists.
//
// Algorithm steps:
//   Step 1: Refresh global particle counts and initialize star, yield, and chemistry tables.
//   Step 2: Rebuild or sync RankStarTable and refresh global star count and min lifetime.
//   Step 3: Run collective pre-step star and MBH merges when needed.
//   Step 4: Snapshot pre-hydro particle counts and mirror dirty feedback flags locally.
//
// MPI / OpenMP / GPU: Collective across all MPI ranks; RankStarTable feedback updates are
// purely local and mirrored in O(1) before invalidating the star cache. CPU-only driver.
int StarParticleInitialize(HierarchyEntry *Grids[], TopGridData *MetaData, int NumberOfGrids,
                           LevelHierarchyEntry *LevelArray[], int ThisLevel,
                           int TotalStarParticleCountPrevious[]) {
  if (!(StarParticleCreation || StarParticleFeedback)) {
    return SUCCESS;
  }

  LCAPERF_START("StarParticleInitialize");

  // Step 1: Refresh global particle counts and initialize star/yield/chemistry tables.
  // On subcycled levels (ThisLevel > 0) without ActiveParticles, global particle counts are
  // maintained synchronously by StarParticleFinalize/Merge/Death, so avoid a redundant
  // per-subcycle MPI_Allreduce when counts are already self-consistent.
  const bool can_reuse_particle_count =
      (ThisLevel > 0 && !MetaData->FirstTimestepAfterRestart && NumberOfActiveParticles == 0 &&
       MetaData->NumberOfParticles > 0 && NumberOfStarParticles >= 0 &&
       NumberOfOtherParticles >= 0 &&
       MetaData->NumberOfParticles == NumberOfStarParticles + NumberOfOtherParticles);
  if (!can_reuse_particle_count) {
    MetaData->NumberOfParticles = FindTotalNumberOfParticles(LevelArray);
    NumberOfOtherParticles = MetaData->NumberOfParticles - NumberOfStarParticles;
  }

  if (PopIIIInitialMassFunction && !STARMAKE_METHOD(INDIVIDUAL_STAR)) {
    StarParticlePopIII_IMFInitialize();
  }

  if (STARMAKE_METHOD(INDIVIDUAL_STAR) || STARFEED_METHOD(INDIVIDUAL_STAR)) {
    const auto &iprm = enzo::star::GlobalIndividualStarParams();
    const bool need_rad =
        ((RadiativeTransfer != 0 && iprm.blackbody_only == 0) || iprm.fuv_heating != 0 ||
         iprm.lw_radiation != 0 || iprm.ir_radiation != 0);
    if (enzo::star::EnsureIndividualStarTablesInitialized(need_rad) == FAIL) {
      ENZO_FAIL("Error in EnsureIndividualStarTablesInitialized.");
    }
    if (enzo::chem::GlobalConfig().follow_stellar_yields != 0 || MultiMetals == 2) {
      if (enzo::star::StellarYieldTableSet::instance().ensure_loaded() == FAIL) {
        ENZO_FAIL("Error loading IndividualStarYields.h5.");
      }
    }
    enzo::particles::RankStarChemicalTable::instance().ensure_schema(enzo::chem::GlobalConfig());
  } else if (enzo::star::GlobalPopIIINSMParams().enabled != 0) {
    if (enzo::chem::GlobalConfig().follow_stellar_yields != 0 && MultiMetals == 2) {
      if (enzo::star::StellarYieldTableSet::instance().ensure_loaded() == FAIL) {
        ENZO_FAIL("Error loading IndividualStarYields.h5.");
      }
    }
    enzo::particles::RankStarChemicalTable::instance().ensure_schema(enzo::chem::GlobalConfig());
  }

  // Step 2: Sync RankStarTable and refresh global star count and minimum lifetime.
  auto &table = enzo::particles::RankStarTable::instance();
  const FLOAT TimeNow = LevelArray[ThisLevel]->GridData->ReturnTime();

  /* Reconstruct active StarRecordPODs across all local grids on checkpoint restart. */
  if (MetaData->FirstTimestepAfterRestart) {
    enzo::stars::InvalidateStarCache();
    if (table.rebuild_from_restart(LevelArray) == FAIL) {
      ENZO_FAIL("Error in RankStarTable::rebuild_from_restart.");
    }
  } else {
    if (table.discover_and_sync_local(LevelArray, ThisLevel) == FAIL) {
      ENZO_FAIL("Error in RankStarTable::discover_and_sync_local.");
    }
  }

  if (MetaData->FirstTimestepAfterRestart || ThisLevel == 0 || table.global_summary_dirty()) {
    if (enzo::stars::RefreshGlobalStarCountAndMinLifetime(LevelArray, /*sync_local=*/false) ==
        FAIL) {
      ENZO_FAIL("Error in RefreshGlobalStarCountAndMinLifetime.");
    }
  }
  if (MetaData->FirstTimestepAfterRestart) {
    enzo::particles::SyncRemoteGridParticleCounts(LevelArray, 0);
  }

  // Step 3: Run rank-collective pre-step star and MBH merges when needed.
  bool ran_prestep_merges = false;
  if (MetaData->FirstTimestepAfterRestart == FALSE && G_TotalNumberOfStars > 0) {
    // NextParticleID is updated only at rank-symmetric points and is identical on all MPI ranks:
    // skip MergeNew with 0 collectives when no new particles were born since last check.
    if (NextParticleID != table.last_merge_checked_next_id()) {
      if (StarParticleMergeNew(LevelArray) == FAIL) {
        ENZO_FAIL("Error in StarParticleMergeNew.");
      }
      table.set_last_merge_checked_next_id(NextParticleID);
      ran_prestep_merges = true;
    }

    if ((STARMAKE_METHOD(MBH_PARTICLE) || MBHCombineRadius > static_cast<Real>(0)) &&
        table.global_mbh_count() > 1) {
      if (StarParticleMergeMBH(LevelArray, MetaData) == FAIL) {
        ENZO_FAIL("Error in StarParticleMergeMBH.\n");
      }
      ran_prestep_merges = true;
    }
    MetaData->NumberOfParticles = NumberOfStarParticles + NumberOfOtherParticles;
  } else if (MetaData->FirstTimestepAfterRestart == FALSE) {
    table.set_last_merge_checked_next_id(NextParticleID);
  }

  if (ran_prestep_merges) {
    if (enzo::stars::RefreshGlobalStarCountAndMinLifetime(LevelArray, /*sync_local=*/false) ==
        FAIL) {
      ENZO_FAIL("Error in RefreshGlobalStarCountAndMinLifetime after merges.");
    }
  }

  // Step 4: Record pre-hydro particle/star counts on ThisLevel AFTER pre-step
  // merges/deletions so CommunicationUpdateStarParticleCount in StarParticleFinalize tracks
  // mid-step births cleanly.
  RecordTotalStarParticleCount(Grids, NumberOfGrids, TotalStarParticleCountPrevious);

  /* Update feedback flags locally on RankStarTable and mirror any changed state in O(1). */
  bool local_flag_changed = false;
  const int nloc = table.num_local_stars();
  for (int i = 0; i < nloc; ++i) {
    Star s;
    table.record_to_star(i, s);
    const int prev_flag = s.ReturnFeedbackFlag();
    s.SetFeedbackFlag(TimeNow);
    if (s.ReturnFeedbackFlag() != prev_flag || MetaData->FirstTimestepAfterRestart) {
      table.star_to_record(s, i, /*mark_dirty=*/true);
      local_flag_changed = true;
    }
  }
  if (local_flag_changed) {
    table.mirror_dirty_to_particle_store();
    enzo::stars::InvalidateStarCache();
  }

  LCAPERF_STOP("StarParticleInitialize");
  return SUCCESS;
}
