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
#include "StarTypeDescriptors.h"
#include "EnzoChemicalRegistry.h"
#include "phys_constants.h"
#include "Star.h"
#include "particles/RankParticleRebin.h"
#include "particles/RankStarChemicalTable.h"
#include "particles/RankStarTable.h"
#include "star/IndividualStarParams.h"
#include "star/IndividualStarTables.h"
#include "star/PopIIINSMPhysics.h"
#include "star/StellarYieldTables.h"

int GetUnits(Real *DensityUnits, Real *LengthUnits, Real *TemperatureUnits, Real *TimeUnits,
             Real *VelocityUnits, FLOAT Time);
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

  /* Update feedback flags locally on RankStarTable and mirror any changed state in O(1).
     Fast-exit in O(1) when TimeNow falls inside the cached classic-POD no-transition window,
     otherwise hoist GetUnits once for TimeNow and fast-path classic POD star types. */
  bool local_flag_changed = false;
  const int nloc = table.num_local_stars();
  const bool first_restart = (MetaData->FirstTimestepAfterRestart != FALSE);
  if (nloc > 0 &&
      (first_restart || !table.can_skip_init_flag_scan(TimeNow, static_cast<Real>(0)))) {
    Real du = 1, lu = 1, tu = 1, time_u = 1, vu = 1;
    GetUnits(&du, &lu, &tu, &time_u, &vu, TimeNow);
    const Real inv_myr_code = time_u / static_cast<Real>(Myr_s);
    const auto &recs = table.records();
    for (int i = 0; i < nloc; ++i) {
      const auto &rec = recs[static_cast<std::size_t>(i)];
      const int abs_t = enzo::abs(static_cast<int>(rec.type));
      if (!first_restart && rec.indiv_sidecar_idx < 0 &&
          (abs_t == PopII || abs_t == PopIII || abs_t == BlackHole || abs_t == SimpleSource ||
           abs_t == PopIII_CF)) {
        int new_flag = rec.feedback_flag;
        if (abs_t == PopII) {
          if (rec.type > 0) {
            const Real age_myr = static_cast<Real>(TimeNow - rec.birth_time) * inv_myr_code;
            new_flag = ((age_myr > enzo::star::kStarClusterSNeStartMyr &&
                         age_myr < enzo::star::kStarClusterSNeEndMyr) ||
                        StarClusterUnresolvedModel)
                           ? CONT_SUPERNOVA
                           : NO_FEEDBACK;
          } else {
            new_flag = FORMATION;
          }
        } else if (abs_t == PopIII) {
          if (rec.feedback_flag != DEATH && rec.feedback_flag != INDIVIDUAL_STAR_SN_COMPLETE) {
            if (rec.type < 0) {
              new_flag = FORMATION;
            } else if (TimeNow >
                       static_cast<FLOAT>(rec.birth_time) + static_cast<FLOAT>(rec.lifetime)) {
              new_flag = enzo::star::WillPopIIIExplode(static_cast<double>(rec.mass_msun),
                                                       PopIIISupernovaExplosions == TRUE)
                             ? SUPERNOVA
                             : NO_FEEDBACK;
            } else {
              new_flag = NO_FEEDBACK;
            }
          }
        } else if (abs_t == BlackHole) {
          new_flag = NO_FEEDBACK;
        } else if (abs_t == SimpleSource) {
          new_flag = (rec.type < 0) ? FORMATION : NO_FEEDBACK;
        } else if (abs_t == PopIII_CF) {
          new_flag = (rec.type < 0) ? COLOR_FIELD : NO_FEEDBACK;
        }
        if (new_flag != rec.feedback_flag) {
          auto &mrec = table.mutable_records()[static_cast<std::size_t>(i)];
          mrec.feedback_flag = new_flag;
          mrec.dirty_to_particle = 1U;
          local_flag_changed = true;
        }
        continue;
      }
      Star s;
      table.record_to_star(i, s);
      const int prev_flag = s.ReturnFeedbackFlag();
      s.SetFeedbackFlag(TimeNow);
      if (s.ReturnFeedbackFlag() != prev_flag || first_restart) {
        table.star_to_record(s, i, /*mark_dirty=*/true);
        local_flag_changed = true;
      }
    }
    if (!local_flag_changed && !first_restart) {
      table.record_clean_init_flag_scan(TimeNow, inv_myr_code);
    }
  }
  if (local_flag_changed) {
    table.mirror_dirty_to_particle_store();
    enzo::stars::InvalidateStarCache();
  }

  LCAPERF_STOP("StarParticleInitialize");
  return SUCCESS;
}
