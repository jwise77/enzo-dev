/***********************************************************************
/
/  MERGES BOUND MBH PAIRS VIA DistributedSphereEngine
/
************************************************************************/

#ifdef USE_MPI
#include "mpi.h"
#endif /* USE_MPI */

#include <cmath>
#include <vector>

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
#include "Star.h"
#include "particles/DistributedSphereEngine.h"
#include "particles/HierarchyAABBIndex.h"
#include "particles/RankParticleRebin.h"
#include "particles/RankStarTable.h"
#include "phys_constants.h"

int GetUnits(Real *DensityUnits, Real *LengthUnits, Real *TemperatureUnits, Real *TimeUnits,
             Real *VelocityUnits, FLOAT Time);

/*
 * StarParticleMergeMBH
 *
 * Purpose & pipeline role:
 *   Merges gravitationally bound massive black hole (MBH) pairs across the
 *   entire AMR hierarchy via DistributedSphereEngine, replacing legacy global
 *   allgathers with rank-local spatial hashing and 1-hop NBX halo exchange.
 *
 * Governing physics & equations:
 *   Converts MBHCombineRadius [pc] to code length (r_mbh = MBHCombineRadius *
 *   pc_cm / LengthUnits) and applies the kMbhBoundPair criterion using
 *   grav_vcirc_prefactor = G * Msun / (LengthUnits * VelocityUnits^2) so pair
 *   binding energy and separation are evaluated consistently in code units and
 *   Msun.
 *
 * Algorithm steps:
 *   Step 1: Find TimeNow on the finest populated level, obtain CGS units, and
 *     pack local MBH records from RankStarTable into MergeCandidatePOD entries.
 *   Step 2: Cluster and merge bound MBH pairs via MergeClusteredCandidates.
 *   Step 3: Apply COM kinematics, summed mass (Msun), and angular momentum to
 *     surviving MBH records and mirror dirty fields to RankParticleStore.
 *   Step 4: Collectively remove merged losers and re-bin rank particles if any
 *     surviving MBH shifted across grid boundaries.
 *
 * MPI / conservation invariants:
 *   Collective across all MPI ranks (MergeClusteredCandidates,
 *   apply_removals_collective, MPI_Allreduce on local_moved, and
 *   RebinAndMigrateRankParticles); conserves mass, momentum, and accreted
 *   angular momentum.
 */
int StarParticleMergeMBH(LevelHierarchyEntry *LevelArray[], TopGridData *MetaData) {
  auto &table = enzo::particles::RankStarTable::instance();

  // Step 1: Locate finest populated level for TimeNow, fetch units, and pack MBH candidates.

  FLOAT TimeNow = static_cast<FLOAT>(0.0);
  int finest_level = 0;
  for (int l = MAX_DEPTH_OF_HIERARCHY - 1; l >= 0; --l) {
    if (LevelArray[l] != NULL && LevelArray[l]->GridData != NULL) {
      TimeNow = LevelArray[l]->GridData->ReturnTime();
      finest_level = l;
      break;
    }
  }

  Real DensityUnits = 1, LengthUnits = 1, TemperatureUnits = 1, TimeUnits = 1, VelocityUnits = 1;
  GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits, TimeNow);

  const Real r_mbh = MBHCombineRadius * static_cast<Real>(pc_cm) / LengthUnits;
  std::vector<enzo::particles::MergeCandidatePOD> cands;
  for (const auto &r : table.records()) {
    if (r.type != MBH) {
      continue;
    }
    enzo::particles::MergeCandidatePOD c{};
    c.id = r.id;
    for (int d = 0; d < 3; ++d) {
      c.pos[d] = r.pos[d];
      c.vel[d] = r.vel[d];
      c.accreted_angmom[d] = r.accreted_angmom[d];
    }
    c.mass = r.mass_msun;
    c.metallicity = r.metallicity;
    c.delta_mass = r.delta_mass_msun;
    c.last_accretion_rate = r.last_accretion_rate;
    c.not_ejected_mass = r.not_ejected_mass_msun;
    c.search_radius = r_mbh;
    c.type = r.type;
    c.level = r.level;
    c.home_rank = MyProcessorNumber;
    c.is_unborn = 0U;
    cands.push_back(c);
  }

  // Step 2: Cluster bound MBH pairs within r_mbh using circular-velocity prefactor.
  enzo::particles::MergeRuleParams params{};
  params.kind = enzo::particles::MergeRuleKind::kMbhBoundPair;
  params.base_merge_radius = r_mbh;
  params.grav_vcirc_prefactor = (GravConst * SolarMass) / (static_cast<double>(LengthUnits) *
                                                           static_cast<double>(VelocityUnits) *
                                                           static_cast<double>(VelocityUnits));
  params.min_level = 0;
  params.max_level = finest_level;
  params.periodic_wrap = (StarOverlapMode == 0);

  std::vector<enzo::particles::MergedSurvivorUpdate> survivors;
  std::vector<enzo::particles::MergedLoserOutcome> losers;
  if (enzo::particles::MergeClusteredCandidates(LevelArray, cands, params, survivors, losers) ==
      FAIL) {
    return FAIL;
  }

  // Step 3: Update surviving MBH records in RankStarTable and mirror dirty fields to store.
  bool any_winner_moved = false;
  for (const auto &upd : survivors) {
    const int idx = table.find_index_by_id(upd.winner_id);
    if (idx >= 0) {
      auto &rec = table.mutable_records()[static_cast<std::size_t>(idx)];
      for (int d = 0; d < 3; ++d) {
        if (rec.pos[d] != upd.pos[d]) {
          any_winner_moved = true;
        }
        rec.pos[d] = upd.pos[d];
        rec.vel[d] = upd.vel[d];
        rec.accreted_angmom[d] = upd.accreted_angmom[d];
      }
      rec.mass_msun = upd.mass;
      rec.metallicity = upd.metallicity;
      rec.delta_mass_msun = upd.delta_mass;
      rec.last_accretion_rate = upd.last_accretion_rate;
      rec.not_ejected_mass_msun = upd.not_ejected_mass;
      rec.dirty_to_particle = 1U;
    }
  }
  if (!survivors.empty()) {
    table.mirror_dirty_to_particle_store();
  }

  // Step 4: Collectively remove merged losers and re-bin hierarchy if any winner moved.
  std::vector<enzo::particles::StarRemovalAction> removals;
  removals.reserve(losers.size());
  for (const auto &l : losers) {
    const int idx = table.find_index_by_id(l.loser_id);
    if (idx >= 0) {
      const auto &rec = table.records()[static_cast<std::size_t>(idx)];
      enzo::print("Merging stars {} and {}\n", l.winner_id, l.loser_id);
      enzo::particles::StarRemovalAction act{};
      act.id = l.loser_id;
      act.merged_into_id = l.winner_id;
      act.death_time = TimeNow;
      act.pre_death_mass_msun = rec.mass_msun;
      act.original_type = rec.type;
      act.reason = enzo::particles::ParticleDeletionReason::kMergedMBH;
      act.delete_backing_particle = true;
      removals.push_back(act);
    }
  }

  if (table.apply_removals_collective(removals, LevelArray, MetaData, 0) == FAIL) {
    return FAIL;
  }

  // Globally check whether any surviving MBH COM moved across grid boundaries before re-binning.
  int local_moved = any_winner_moved ? 1 : 0;
  int global_moved = local_moved;
#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    MPI_Allreduce(&local_moved, &global_moved, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
  }
#endif
  if (global_moved != 0 && enzo::particles::RankParticleStore::instance().is_initialized()) {
    TopGridData tmp_meta{};
    const TopGridData *meta_ptr = MetaData;
    if (meta_ptr == nullptr) {
      auto &aabb = enzo::particles::HierarchyAABBIndex::instance();
      aabb.ensure_built(LevelArray, 0, MAX_DEPTH_OF_HIERARCHY - 1);
      tmp_meta.TopGridRank = aabb.rank_ndim();
      grid *root_g = (LevelArray[0] != NULL) ? LevelArray[0]->GridData : NULL;
      for (int d = 0; d < 3; ++d) {
        const Coord dx0 = (root_g != NULL && d < tmp_meta.TopGridRank) ? root_g->GetCellWidth(d, 0)
                                                                       : aabb.level_cell_width(0);
        tmp_meta.TopGridDims[d] = (dx0 > static_cast<Coord>(0))
                                      ? static_cast<int>(std::llround(static_cast<double>(
                                            (DomainRightEdge[d] - DomainLeftEdge[d]) / dx0)))
                                      : 1;
        tmp_meta.LeftFaceBoundaryCondition[d] = DomainLeftBoundaryCondition[d];
        tmp_meta.RightFaceBoundaryCondition[d] = DomainRightBoundaryCondition[d];
      }
      meta_ptr = &tmp_meta;
    }
    enzo::particles::RebinOptions ropts{};
    ropts.mode = enzo::particles::RebinMode::kFullHierarchy;
    ropts.keep_local_on_static = false;
    ropts.sync_remote_counts = true;
    if (enzo::particles::RebinAndMigrateRankParticles(LevelArray, meta_ptr, 0, ropts) == FAIL) {
      return FAIL;
    }
  }
  return SUCCESS;
}
