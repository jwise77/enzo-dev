/***********************************************************************
/
/  STAR PARTICLE FINALIZATION (RankStarTable + DistributedSphereEngine)
/
************************************************************************/

#ifdef USE_MPI
#include "mpi.h"
#endif

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <unordered_map>
#include <vector>

#include "EnzoDebugFlag.h"
#include "EnzoTiming.h"
#include "ErrorExceptions.h"
#include "performance.h"
#include "macros_and_parameters.h"
#include "lb/EnzoCostModel.h"
#include "lb/EnzoLBTimer.h"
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
#include "CommunicationUtilities.h"
#include "particles/DistributedSphereEngine.h"
#include "particles/RankParticleRebin.h"
#include "particles/RankParticleStore.h"
#include "particles/RankStarTable.h"
#include "phys_constants.h"
#include "star/PopIIINSMPhysics.h"

int CommunicationUpdateStarParticleCount(HierarchyEntry *Grids[], TopGridData *MetaData,
                                         int NumberOfGrids, int TotalStarParticleCountPrevious[]);
int CommunicationUpdateStarParticleCountFused(HierarchyEntry *Grids[], TopGridData *MetaData,
                                              int NumberOfGrids,
                                              int TotalStarParticleCountPrevious[],
                                              const int extra_flags_in[4], int extra_flags_out[4]);
void StarParticleCheckLocalFeedbackOnLevel(TopGridData *MetaData, LevelHierarchyEntry *LevelArray[],
                                           int level, bool &out_need_fb, bool &out_need_shells,
                                           bool &out_need_summary_risk);
int StarParticleAddFeedback(TopGridData *MetaData, LevelHierarchyEntry *LevelArray[], int level,
                            std::vector<std::uint8_t> &local_added_feedback_out,
                            const int *prefused_fb_flags = nullptr);
int StarParticleAccretion(TopGridData *MetaData, LevelHierarchyEntry *LevelArray[], int level);
int StarParticleSubtractAccretedMass(TopGridData *MetaData, LevelHierarchyEntry *LevelArray[],
                                     int level);
int StarParticleDeath(LevelHierarchyEntry *LevelArray[], TopGridData *MetaData, int level,
                      std::vector<std::uint8_t> &local_added_feedback, int *output_now);
int GetUnits(Real *DensityUnits, Real *LengthUnits, Real *TemperatureUnits, Real *TimeUnits,
             Real *VelocityUnits, double *MassUnits, FLOAT Time);

namespace {

// Distributed spatial-hash sink merger on MaximumRefinementLevel replacing
// CommunicationMergeStarParticle.C (O(N_local) linear time, 0 global Allgatherv,
// works identically on 1 rank and multi-rank MPI).
int MergeSinkParticlesMaxLevel(LevelHierarchyEntry *LevelArray[], TopGridData *MetaData,
                               int level) {
  auto &store = enzo::particles::RankParticleStore::instance();
  if (!store.is_initialized()) {
    return SUCCESS;
  }
  store.flush_pending_device_mirrors();
  store.flush_mutations(level, LevelArray);
  store.require_level_on_host(level, enzo::target::AccessMode::kReadOnly);

  const FLOAT TimeNow = LevelArray[level]->GridData->ReturnTime();
  Real dens_u = 1, len_u = 1, temp_u = 1, time_u = 1, vel_u = 1;
  double mass_u = 1.0;
  GetUnits(&dens_u, &len_u, &temp_u, &time_u, &vel_u, &mass_u, TimeNow);
  if (UsePhysicalUnit) {
    mass_u = static_cast<double>(dens_u) * std::pow(static_cast<double>(len_u), 3.0) / SolarMass;
  }
  const double dx_lvl = static_cast<double>(LevelArray[level]->GridData->GetCellWidthSafe(0));
  const double cell_vol = std::pow(dx_lvl, static_cast<double>(MetaData->TopGridRank));
  // ParticleMass in RankParticleStore is stored in density-equivalent units (m_code / cell_vol).
  const Real merge_mass_dens =
      (cell_vol > 0.0 && mass_u > 0.0)
          ? static_cast<Real>((static_cast<double>(SinkMergeMass) / mass_u) / cell_vol)
          : SinkMergeMass;

  const auto hv = store.host_view();
  const int p_begin = hv.level_offsets[level];
  const int p_end = hv.level_offsets[level + 1];

  // Gather sink-capable particles on MaximumRefinementLevel into MergeCandidatePOD entries.
  std::vector<enzo::particles::MergeCandidatePOD> cands;
  std::unordered_map<PINT, int> id_to_slot;
  for (int slot = p_begin; slot < p_end; ++slot) {
    const int pt = hv.type[slot];
    const bool is_sink_type = (pt == PARTICLE_TYPE_MUST_REFINE || pt == PARTICLE_TYPE_STAR ||
                               pt == PARTICLE_TYPE_SIMPLE_SOURCE);
    if (!is_sink_type) {
      continue;
    }
    enzo::particles::MergeCandidatePOD c{};
    c.id = hv.id[slot];
    for (int d = 0; d < hv.rank_ndim && d < 3; ++d) {
      c.pos[d] = hv.pos[d][slot];
      c.vel[d] = hv.vel[d][slot];
    }
    c.mass = hv.mass[slot];
    c.metallicity =
        (hv.num_attrs >= 3 && hv.attr[2] != nullptr) ? hv.attr[2][slot] : static_cast<Real>(0);
    c.search_radius = SinkMergeDistance;
    c.type = pt;
    c.level = level;
    c.home_rank = MyProcessorNumber;
    cands.push_back(c);
    id_to_slot[c.id] = slot;
  }

  // Cluster nearby sinks via distributed spatial-hash FOF and small-to-big merge rules.
  enzo::particles::MergeRuleParams mparams{};
  mparams.kind = enzo::particles::MergeRuleKind::kSinkSmallToBigAndFof;
  mparams.base_merge_radius = SinkMergeDistance;
  mparams.sink_merge_mass_threshold = merge_mass_dens;
  mparams.min_level = level;
  mparams.max_level = level;
  mparams.periodic_wrap = (StarOverlapMode == 0);

  std::vector<enzo::particles::MergedSurvivorUpdate> survivors;
  std::vector<enzo::particles::MergedLoserOutcome> losers;
  if (enzo::particles::MergeClusteredCandidates(LevelArray, cands, mparams, survivors, losers) ==
      FAIL) {
    return FAIL;
  }

  bool local_changed = false;
  if (!survivors.empty() || !losers.empty()) {
    store.require_level_on_host(level, enzo::target::AccessMode::kReadWrite);
  }
  // Write merged center-of-mass kinematics, total mass, and metallicity back to survivors.
  for (const auto &upd : survivors) {
    const auto it = id_to_slot.find(upd.winner_id);
    if (it != id_to_slot.end()) {
      const int slot = it->second;
      for (int d = 0; d < hv.rank_ndim && d < 3; ++d) {
        hv.pos[d][slot] = upd.pos[d];
        hv.vel[d][slot] = upd.vel[d];
      }
      hv.mass[slot] = upd.mass;
      if (hv.num_attrs >= 3 && hv.attr[2] != nullptr) {
        hv.attr[2][slot] = upd.metallicity;
      }
      local_changed = true;
    }
  }

  std::int64_t loc_del[3] = {0, 0, 0};  // [del_star, del_other, del_total]
  for (const auto &l : losers) {
    const auto it = id_to_slot.find(l.loser_id);
    if (it == id_to_slot.end()) {
      continue;
    }
    const int slot = it->second;
    const int orig_pt = hv.type[slot];
    const double pmass = static_cast<double>(hv.mass[slot]);
    const Real msun = static_cast<Real>(pmass * cell_vol * mass_u);

    enzo::particles::DeletedParticleRecordPOD ledger{};
    ledger.id = l.loser_id;
    ledger.merged_into_id = l.winner_id;
    for (int d = 0; d < hv.rank_ndim && d < 3; ++d) {
      ledger.pos[d] = hv.pos[d][slot];
      ledger.vel[d] = hv.vel[d][slot];
    }
    ledger.birth_time = (hv.num_attrs >= 1 && hv.attr[0] != nullptr)
                            ? static_cast<Coord>(hv.attr[0][slot])
                            : static_cast<Coord>(0);
    ledger.death_time = TimeNow;
    ledger.stellar_mass_msun = msun;
    ledger.particle_mass = hv.mass[slot];
    ledger.lifetime =
        (hv.num_attrs >= 2 && hv.attr[1] != nullptr) ? hv.attr[1][slot] : static_cast<Real>(0);
    ledger.metallicity =
        (hv.num_attrs >= 3 && hv.attr[2] != nullptr) ? hv.attr[2][slot] : static_cast<Real>(0);
    ledger.particle_type = orig_pt;
    ledger.death_level = level;
    ledger.death_cycle = static_cast<std::int32_t>(LevelCycleCount[0]);
    ledger.reason = static_cast<std::uint8_t>(enzo::particles::ParticleDeletionReason::kMergedSink);

    if (StarParticleTrueDeletion == TRUE) {
      store.mark_deleted_slot(slot, &ledger, /*track_count_delta=*/false);
      if (enzo::particles::is_star_counter_particle_type(orig_pt)) {
        loc_del[0] += 1;
      } else {
        loc_del[1] += 1;
      }
      loc_del[2] += 1;
    } else {
      hv.type[slot] = PARTICLE_TYPE_DARK_MATTER;
      hv.mass[slot] = static_cast<Real>(tiny_number);
      store.unregister_special_id(l.loser_id);
      if (enzo::particles::is_star_counter_particle_type(orig_pt)) {
        loc_del[0] += 1;
        loc_del[1] -= 1;
      }
    }
    local_changed = true;
  }

  if (local_changed) {
    store.mark_level_host_dirty(level);
    store.flush_mutations(level, LevelArray);
  }

  int loc_any = local_changed ? 1 : 0;
  int glb_any = loc_any;
#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    MPI_Allreduce(&loc_any, &glb_any, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
  }
#endif
  // Sum deleted-particle counters globally and migrate COM-shifted winners across grids.
  if (glb_any != 0) {
    std::int64_t glb_del[3] = {loc_del[0], loc_del[1], loc_del[2]};
#ifdef USE_MPI
    if (NumberOfProcessors > 1) {
      MPI_Allreduce(loc_del, glb_del, 3, MPI_INT64_T, MPI_SUM, MPI_COMM_WORLD);
    }
#endif
    NumberOfStarParticles -= static_cast<PINT>(glb_del[0]);
    NumberOfOtherParticles -= static_cast<PINT>(glb_del[1]);
    NumberOfDeletedParticles += static_cast<int>(glb_del[2]);
    if (MetaData != nullptr) {
      MetaData->NumberOfParticles = NumberOfStarParticles + NumberOfOtherParticles;
    }

    // Also remove any merged losers from RankStarTable if enrolled, and re-bin COM-shifted winners.
    auto &table = enzo::particles::RankStarTable::instance();
    table.set_global_summary_dirty(true);
    // Write merged center-of-mass kinematics, total mass, and metallicity back to survivors.
    for (const auto &upd : survivors) {
      const int idx = table.find_index_by_id(upd.winner_id);
      if (idx >= 0) {
        auto &rec = table.mutable_records()[static_cast<std::size_t>(idx)];
        for (int d = 0; d < 3; ++d) {
          rec.pos[d] = upd.pos[d];
          rec.vel[d] = upd.vel[d];
        }
        rec.mass_msun = static_cast<Real>(static_cast<double>(upd.mass) * cell_vol * mass_u);
      }
    }

    enzo::particles::RebinOptions ropts{};
    ropts.mode = enzo::particles::RebinMode::kFullHierarchy;
    ropts.keep_local_on_static = false;
    ropts.sync_remote_counts = true;
    if (enzo::particles::RebinAndMigrateRankParticles(LevelArray, MetaData, level, ropts) == FAIL) {
      return FAIL;
    }
    enzo::stars::InvalidateStarCache();
  }
  return SUCCESS;
}

}  // namespace

/*
 * StarParticleFinalize
 *
 * Purpose & pipeline role:
 *   Top-level end-of-timestep star-particle coordinator invoked per AMR level
 *   after hydro and star formation, keeping RankParticleStore, RankStarTable,
 *   stellar feedback, accretion, endpoints, and sink merges synchronized.
 *
 * Governing physics & invariants:
 *   Coordinates birth ID assignment, local active-star discovery, spherical
 *   feedback deposition, Bondi/prescribed accretion paired with mesh mass
 *   subtraction, endpoint demotion/deletion, new-star activation, and sink
 *   merging. TimeNow and Timestep are in code time; stellar masses in
 *   RankStarTable are in Msun while RankParticleStore uses density-equivalent
 *   code mass. Mutating RankStarTable entries invalidates the local star cache
 *   epoch for DistributedSourceLET.
 *
 * Algorithm steps:
 *   Step 1: Flush deferred RankParticleStore mutations, synchronize global
 *     star counts and monotonic 64-bit particle IDs, and refresh RankStarTable.
 *   Step 2: Apply multi-grid spherical feedback and formation shell checks.
 *   Step 3: Compute local and Bondi-calibrated accretion rates and angular
 *     momentum.
 *   Step 4: Subtract accreted gas mass from cells and multi-grid MBH spheres.
 *   Step 5: Retire expired stars/remnants and truly delete PISN/SNIa endpoints.
 *   Step 6: Activate newborn/auto-activating stars, reset accretion deltas,
 *     mirror dirty records, and merge sinks on MaximumRefinementLevel.
 *
 * MPI / residency invariants:
 *   Collective across all MPI ranks at `level`; flushes host/GPU device mirrors
 *   and reduces OutputNow and BigStarFormationDone globally.
 */
int StarParticleFinalize(HierarchyEntry *Grids[], TopGridData *MetaData, int NumberOfGrids,
                         LevelHierarchyEntry *LevelArray[], int level,
                         int TotalStarParticleCountPrevious[], int &OutputNow) {
  if (!StarParticleCreation && !StarParticleFeedback) {
    return SUCCESS;
  }

  auto &store = enzo::particles::RankParticleStore::instance();
  auto &table = enzo::particles::RankStarTable::instance();

  const FLOAT TimeNow = LevelArray[level]->GridData->ReturnTime();
  const Real Timestep = LevelArray[level]->GridData->ReturnTimeStep();

  if (STARMAKE_METHOD(SINK_PARTICLE) && level == MaximumRefinementLevel) {
    BigStarFormationDone = CommunicationMaxValue(BigStarFormationDone);
  }

  LCAPERF_START("StarParticleFinalize");

  // Step 1: Flush deferred host/GPU-native births and tombstones on this level before
  // counting, assigning monotonic 64-bit particle IDs, and refreshing RankStarTable.
  store.flush_mutations(level, LevelArray);

  const PINT prev_nsp = NumberOfStarParticles;
  const PINT prev_nop = NumberOfOtherParticles;
  const PINT prev_next_id = NextParticleID;

  // Fused single-MPI_Allreduce fast path: when NumberOfProcessors > 1 and stars already exist,
  // sync existing local star kinematics and fold read-only feedback/death eligibility into
  // CommunicationUpdateStarParticleCount's existing MPI_Allreduce so idle subcycles (zero births,
  // zero contained feedback spheres, zero deaths) pay 1 collective instead of 4.
  const bool can_fuse_collectives =
      (NumberOfProcessors > 1 && G_TotalNumberOfStars > 0 &&
       !(MBHFeedback == 1 && MBHFeedbackThermalRadius < 0) &&
       !(MBHAccretion > 0 && MBHAccretingMassRatio == BONDI_ACCRETION_CORRECT_NUMERICAL) &&
       !(MBHAccretion > 0 && MBHAccretionRadius != static_cast<Real>(0)) &&
       !(STARMAKE_METHOD(SINK_PARTICLE) && level == MaximumRefinementLevel) &&
       !PopIIIOutputOnFeedback);

  bool skip_fb_fused = false;
  bool skip_death_fused = false;
  bool discovered_pre_fuse = false;
  bool has_prefused_fb = false;
  int prefused_fb_flags[3] = {0, 0, 0};
  if (can_fuse_collectives) {
    if (table.discover_and_sync_local(LevelArray, level) == FAIL) {
      ENZO_FAIL("Error in RankStarTable::discover_and_sync_local.");
    }
    discovered_pre_fuse = true;
    bool loc_need_fb = false;
    bool loc_need_shells = false;
    bool loc_need_sum_risk = false;
    StarParticleCheckLocalFeedbackOnLevel(MetaData, LevelArray, level, loc_need_fb, loc_need_shells,
                                          loc_need_sum_risk);
    FLOAT max_lvl_time = TimeNow;
    for (int l = 0; l < MAX_DEPTH_OF_HIERARCHY; ++l) {
      if (LevelArray[l] != NULL) {
        const FLOAT lt = LevelArray[l]->GridData->ReturnTime();
        if (lt > max_lvl_time) {
          max_lvl_time = lt;
        }
      }
    }
    const auto &fs = table.ensure_fast_summary();
    const bool had_sum_mut = table.consume_local_summary_mutated();
    if (had_sum_mut) {
      table.mark_local_summary_mutated();
    }
    const bool loc_need_death = (max_lvl_time > fs.min_death_time) || had_sum_mut;
    const int loc_extra[4] = {loc_need_fb ? 1 : 0, loc_need_death ? 1 : 0,
                              loc_need_shells ? 1 : 0, loc_need_sum_risk ? 1 : 0};
    int glb_extra[4] = {loc_extra[0], loc_extra[1], loc_extra[2], loc_extra[3]};
    {
      enzo::lb::ScopedCallbackTimer lb_star_bar_timer(LoadBalancing == 5, [&](double dt) noexcept {
        enzo::lb::RecordSubcycleStarBarrierSec(level, dt);
      });
      CommunicationUpdateStarParticleCountFused(Grids, MetaData, NumberOfGrids,
                                                TotalStarParticleCountPrevious, loc_extra,
                                                glb_extra);
    }
    const bool any_count_changed = (NumberOfStarParticles != prev_nsp ||
                                    NumberOfOtherParticles != prev_nop ||
                                    NextParticleID != prev_next_id);
    if (!any_count_changed) {
      skip_fb_fused = (glb_extra[0] == 0);
      skip_death_fused = (glb_extra[0] == 0 && glb_extra[1] == 0);
      has_prefused_fb = true;
      prefused_fb_flags[0] = (glb_extra[0] != 0) ? 1 : 0;
      prefused_fb_flags[1] = (glb_extra[2] != 0) ? 1 : 0;
      prefused_fb_flags[2] = (glb_extra[3] != 0) ? 1 : 0;
    }
  } else {
    enzo::lb::ScopedCallbackTimer lb_star_bar_timer(LoadBalancing == 5, [&](double dt) noexcept {
      enzo::lb::RecordSubcycleStarBarrierSec(level, dt);
    });
    CommunicationUpdateStarParticleCount(Grids, MetaData, NumberOfGrids,
                                         TotalStarParticleCountPrevious);
  }

  const bool counts_changed = (NumberOfStarParticles != prev_nsp ||
                               NumberOfOtherParticles != prev_nop ||
                               NextParticleID != prev_next_id);
  if (counts_changed) {
    enzo::stars::InvalidateStarCache();
  }

  /* Refresh kinematics of existing local active stars and enroll any stars born during
     this level's hydro / StarParticleHandler step. */
  if (!discovered_pre_fuse || counts_changed) {
    if (table.discover_and_sync_local(LevelArray, level) == FAIL) {
      ENZO_FAIL("Error in RankStarTable::discover_and_sync_local.");
    }
  }
  /* Refresh global star count/min-lifetime only when particles were born or deleted
     during this level's step; StarParticleInitialize already synchronized them at step start. */
  if (counts_changed) {
    enzo::stars::RefreshGlobalStarCountAndMinLifetime(LevelArray, /*sync_local=*/false);
  }

  OutputNow = FALSE;
  if (G_TotalNumberOfStars == 0) {
    if (STARMAKE_METHOD(SINK_PARTICLE) && level == MaximumRefinementLevel) {
      if (MergeSinkParticlesMaxLevel(LevelArray, MetaData, level) == FAIL) {
        return FAIL;
      }
    }
    store.flush_pending_device_mirrors();
    LCAPERF_STOP("StarParticleFinalize");
    return SUCCESS;
  }

  // Step 2: Multi-grid spherical feedback & formation shell calibration.
  std::vector<std::uint8_t> local_added_feedback;
  if (skip_fb_fused) {
    LastSupernovaTime = TimeNow;
  } else {
    if (StarParticleAddFeedback(MetaData, LevelArray, level, local_added_feedback,
                                has_prefused_fb ? prefused_fb_flags : nullptr) == FAIL) {
      return FAIL;
    }
  }

  // Step 3: Local accretion rates, numerical Bondi calibration, and angular momentum accretion.
  if (StarParticleAccretion(MetaData, LevelArray, level) == FAIL) {
    return FAIL;
  }

  /* Diagnostic sink mass total when debug_all_ranks() is enabled */
  if (STARMAKE_METHOD(SINK_PARTICLE) && level == MaximumRefinementLevel &&
      enzo::debug_all_ranks()) {
    Real TotalMass = static_cast<Real>(0.0);
    for (int l = 0; l <= MaximumRefinementLevel; l++) {
      for (LevelHierarchyEntry *Temp = LevelArray[l]; Temp != NULL;
           Temp = Temp->NextGridThisLevel) {
        TotalMass += Temp->GridData->ReturnTotalSinkMass();
      }
    }
#ifdef USE_MPI
    CommunicationReduceValues(&TotalMass, 1, MPI_SUM);
#endif
    if (debug) {
      enzo::print(stdout, "SinkParticle: Time = {}, TotalMass = {:g}\n", enzo::full_prec(TimeNow),
                  TotalMass);
    }
  }

  // Step 4: Subtract accreted gas mass from cells / multi-grid MBH spheres.
  if (StarParticleSubtractAccretedMass(MetaData, LevelArray, level) == FAIL) {
    return FAIL;
  }

  // Step 5: Retire expired remnants (passive demotion) & truly delete PISN/SNIa endpoints.
  if (!skip_death_fused) {
    if (StarParticleDeath(LevelArray, MetaData, level, local_added_feedback, &OutputNow) == FAIL) {
      return FAIL;
    }
  }

  // Step 6: Activate newly formed stars that reached threshold mass, mirror dirty records
  // in O(1), and merge sinks on MaximumRefinementLevel.
  const int nloc_surv = table.num_local_stars();
  bool local_changed = false;
  if (!local_added_feedback.empty() || table.ensure_fast_summary().any_finalize_step6) {
    const auto &surv_recs = table.records();
    for (int i = 0; i < nloc_surv; ++i) {
      const auto &rec = surv_recs[static_cast<std::size_t>(i)];
      const bool added_fb = (i < static_cast<int>(local_added_feedback.size()) &&
                             local_added_feedback[static_cast<std::size_t>(i)] != 0U);
      const int abs_t = enzo::abs(static_cast<int>(rec.type));
      const bool unborn_auto_activate =
          (rec.type < 0) &&
          (abs_t == IndividualStar || abs_t == IndividualStarPopIII || abs_t == IndividualStarWD ||
           abs_t == IndividualStarRemnant || abs_t == IndividualStarUnresolved ||
           abs_t == PARTICLE_TYPE_NEUTRON_STAR_BINARY);
      const bool has_delta_mass = (rec.delta_mass_msun != static_cast<Real>(0));
      const bool already_dirty = (rec.dirty_to_particle != 0U);
      if (!added_fb && !unborn_auto_activate && !has_delta_mass && !already_dirty) {
        continue;
      }
      Star s;
      table.record_to_star(i, s);
      bool touched = false;
      if (added_fb || unborn_auto_activate) {
        s.ActivateNewStar(TimeNow, Timestep);
        if (added_fb) {
          if (s.ReturnType() == PopIII && PopIIIOutputOnFeedback == TRUE) {
            OutputNow = TRUE;
          }
          if (s.ReturnType() == IndividualStarRemnant && PopIIIOutputOnFeedback == 2) {
            OutputNow = TRUE;
          }
          if ((s.ReturnType() == NSBinary ||
               (s.ReturnType() == BlackHole &&
                s.GetBinaryStageValue() ==
                    static_cast<std::uint8_t>(enzo::star::PopIIIBinaryStage::kMergedOrDead))) &&
              ((PopIIIOutputOnFeedback == TRUE && s.GetOriginIndividualStarValue() == 0U) ||
               (PopIIIOutputOnFeedback == 2 && s.GetOriginIndividualStarValue() != 0U))) {
            OutputNow = TRUE;
          }
        }
        touched = true;
        local_changed = true;
      }
      if (has_delta_mass) {
        s.ResetAccretion();
        touched = true;
      }
      if (touched || already_dirty) {
        table.star_to_record(s, i, /*mark_dirty=*/true);
        local_changed = true;
      }
    }
  }

  table.mirror_dirty_to_particle_store();

  if (PopIIIOutputOnFeedback) {
    OutputNow = CommunicationMaxValue(OutputNow);
  }

  /* 6. Distributed spatial-hash sink merging on MaximumRefinementLevel */
  if (STARMAKE_METHOD(SINK_PARTICLE) && level == MaximumRefinementLevel) {
    if (MergeSinkParticlesMaxLevel(LevelArray, MetaData, level) == FAIL) {
      return FAIL;
    }
  }

  /* DistributedSourceLET::ensure_built already performs a global MPI_MIN cache-hit check
     on StarCacheEpoch(), so invalidating locally avoids a redundant MPI_Allreduce barrier. */
  if (local_changed) {
    enzo::stars::InvalidateStarCache();
  }

  // Mark summary dirty on strictly rank-symmetric predicates that can alter
  // global star count, minStarLifetime, or global_mbh_count outside the exact
  // birth/activation/death/mass-depletion hooks already tracked above.
  if (STARMAKE_METHOD(INDIVIDUAL_STAR) || STARMAKE_METHOD(SINK_PARTICLE) ||
      enzo::star::GlobalPopIIINSMParams().enabled != 0 || MBHAccretion > 0) {
    table.set_global_summary_dirty(true);
  }
  store.flush_pending_device_mirrors();

  LCAPERF_STOP("StarParticleFinalize");
  return SUCCESS;
}
