/***********************************************************************
/
/  STAR PARTICLE ENDPOINT DEMOTION & TRUE DELETION (RankStarTable)
/
************************************************************************/

#include <vector>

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
#include "Star.h"
#include "particles/RankStarTable.h"

#define NO_DEATH 0
#define KILL_STAR 1
#define KILL_ALL 2

/*
 * Evaluates stellar endpoint transitions (Star::HitEndpoint) for all rank-local
 * stars in RankStarTable at their level TimeNow (code time), sets *output_now
 * when PopIIIOutputOnFeedback triggers, and executes collective passive demotion
 * (KILL_STAR) or true deletion (KILL_ALL, preserving pre-explosion mass in Msun).
 * Collective across all MPI ranks; remaps local_added_feedback to post-removal order.
 */
int StarParticleDeath(LevelHierarchyEntry *LevelArray[], TopGridData *MetaData, int level,
                      std::vector<std::uint8_t> &local_added_feedback, int *output_now) {
  if (G_TotalNumberOfStars <= 0) {
    return SUCCESS;
  }

  LCAPERF_START("StarParticleDeath");

  auto &table = enzo::particles::RankStarTable::instance();
  const int nloc = table.num_local_stars();
  std::vector<enzo::particles::StarRemovalAction> removals;
  std::vector<std::pair<PINT, std::uint8_t>> surviving_feedback_flags;
  surviving_feedback_flags.reserve(static_cast<std::size_t>(nloc));

  for (int i = 0; i < nloc; ++i) {
    Star s;
    table.record_to_star(i, s);
    const int s_lvl = s.ReturnLevel();
    const FLOAT TimeNow =
        (s_lvl >= 0 && s_lvl < MAX_DEPTH_OF_HIERARCHY && LevelArray[s_lvl] != NULL)
            ? LevelArray[s_lvl]->GridData->ReturnTime()
            : LevelArray[level]->GridData->ReturnTime();
    const int orig_type = static_cast<int>(s.ReturnType());
    const Real pre_mass_msun = s.ReturnMass();
    const Real orig_life = s.ReturnLifetime();
    const FLOAT orig_bt = s.ReturnBirthTime();
    const int orig_fb = s.ReturnFeedbackFlag();
    const std::uint8_t orig_bs = s.GetBinaryStageValue();
    const int death = s.HitEndpoint(TimeNow);

    const bool had_fb = (i < static_cast<int>(local_added_feedback.size()) &&
                         local_added_feedback[static_cast<std::size_t>(i)] != 0U);
    if (had_fb && PopIIIOutputOnFeedback && output_now != nullptr) {
      if ((orig_type == PopIII && PopIIIOutputOnFeedback == TRUE) ||
          (orig_type == IndividualStarPopIII && PopIIIOutputOnFeedback == 2) ||
          (orig_type == NSBinary &&
           ((PopIIIOutputOnFeedback == TRUE && s.GetOriginIndividualStarValue() == 0U) ||
            (PopIIIOutputOnFeedback == 2 && s.GetOriginIndividualStarValue() != 0U)))) {
        *output_now = TRUE;
      }
    }

    if (death == KILL_STAR) {
      // Passive demotion (or StarParticleTrueDeletion == 0 legacy zombie retention):
      // write final particle attributes/type and remove from RankStarTable.
      table.star_to_record(s, i, /*mark_dirty=*/true);
      enzo::particles::StarRemovalAction act{};
      act.id = s.GetIDValue();
      act.merged_into_id = -1;
      act.death_time = TimeNow;
      act.pre_death_mass_msun = pre_mass_msun;
      act.original_type = orig_type;
      act.reason = enzo::particles::ParticleDeletionReason::kExplicitRemoval;
      act.delete_backing_particle = false;
      removals.push_back(act);
    } else if (death == KILL_ALL) {
      // Remnant-less Pop III PISN or WD Type Ia SN true deletion: preserve exact pre-explosion
      // mass_msun in <output>.deleted_particles and physically delete from RankParticleStore.
      table.star_to_record(s, i, /*mark_dirty=*/false);
      enzo::particles::StarRemovalAction act{};
      act.id = s.GetIDValue();
      act.merged_into_id = -1;
      act.death_time = TimeNow;
      act.pre_death_mass_msun = (s.ReturnMass() > pre_mass_msun) ? s.ReturnMass() : pre_mass_msun;
      act.original_type = orig_type;
      act.reason = static_cast<enzo::particles::ParticleDeletionReason>(s.ReturnDeletionReason());
      act.delete_backing_particle = true;
      removals.push_back(act);
    } else {
      // Surviving active star (may have transitioned PopIII -> BlackHole or advanced binary stage
      // / NSBinary inside HitEndpoint).
      const bool summary_changed = (static_cast<int>(s.ReturnType()) != orig_type) ||
                                   (s.ReturnLifetime() != orig_life) ||
                                   ((pre_mass_msun > static_cast<Real>(1.0e-9)) !=
                                    (s.ReturnMass() > static_cast<Real>(1.0e-9)));
      if (summary_changed) {
        table.mark_local_summary_mutated();
      }
      const bool dirty = (static_cast<int>(s.ReturnType()) != orig_type) ||
                         (s.ReturnLifetime() != orig_life) || (s.ReturnBirthTime() != orig_bt) ||
                         (s.ReturnMass() != pre_mass_msun) || (s.ReturnFeedbackFlag() != orig_fb) ||
                         (s.GetBinaryStageValue() != orig_bs);
      table.star_to_record(s, i, /*mark_dirty=*/dirty);
      const std::uint8_t fb_bit = (i < static_cast<int>(local_added_feedback.size()))
                                      ? local_added_feedback[static_cast<std::size_t>(i)]
                                      : 0U;
      surviving_feedback_flags.emplace_back(s.GetIDValue(), fb_bit);
    }
  }

  if (table.apply_removals_collective(removals, LevelArray, MetaData, 0) == FAIL) {
    LCAPERF_STOP("StarParticleDeath");
    return FAIL;
  }

  // Re-align local_added_feedback with the post-removal CSR-sorted RankStarTable records.
  const int new_nloc = table.num_local_stars();
  local_added_feedback.assign(static_cast<std::size_t>(new_nloc), 0U);
  for (const auto &kv : surviving_feedback_flags) {
    const int new_idx = table.find_index_by_id(kv.first);
    if (new_idx >= 0 && new_idx < new_nloc) {
      local_added_feedback[static_cast<std::size_t>(new_idx)] = kv.second;
    }
  }

  LCAPERF_STOP("StarParticleDeath");
  return SUCCESS;
}

/*
 * Convenience overload forwarding to StarParticleDeath without output_now.
 */
int StarParticleDeath(LevelHierarchyEntry *LevelArray[], TopGridData *MetaData, int level,
                      std::vector<std::uint8_t> &local_added_feedback) {
  return StarParticleDeath(LevelArray, MetaData, level, local_added_feedback, nullptr);
}

int StarParticleDeath(LevelHierarchyEntry *LevelArray[], TopGridData *MetaData) {
  std::vector<std::uint8_t> dummy_feedback;
  return StarParticleDeath(LevelArray, MetaData, 0, dummy_feedback, nullptr);
}
