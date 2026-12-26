/***********************************************************************
/
/  MERGES CLUSTERED NEW STAR CANDIDATES VIA DistributedSphereEngine
/
/  PURPOSE:
/    Replaces the legacy O(N^2) global AllStars nested loop and per-loser
/    MPI_Allreduce disabling with linear-time rank-local spatial hashing +
/    1-hop SparseExchangeNBX halo + deterministic min-PINT Union-Find and
/    true deletion (StarParticleTrueDeletion = 1 default).
/
************************************************************************/

#ifdef USE_MPI
#include "mpi.h"
#endif /* USE_MPI */

#include <algorithm>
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
#include "StarTypeDescriptors.h"
#include "mpi/EnzoMpi.h"
#include "particles/DistributedSphereEngine.h"
#include "particles/HierarchyAABBIndex.h"
#include "particles/RankParticleRebin.h"
#include "particles/RankStarChemicalTable.h"
#include "particles/RankStarTable.h"
#include "phys_constants.h"
#include "star/PopIIINSMPhysics.h"

int GetUnits(Real *DensityUnits, Real *LengthUnits, Real *TemperatureUnits, Real *TimeUnits,
             Real *VelocityUnits, FLOAT Time);

/*
 * StarParticleMergeNew
 *
 * Purpose & pipeline role:
 *   Merges clustered pre-birth star candidates, suppresses close Pop III
 *   binaries during protostellar ramping, assigns deterministic IMF masses,
 *   and initializes Pop III binary companions in RankStarTable.
 *
 * Governing physics & invariants:
 *   Converts StarClusterCombineRadius [pc] to code length (r_combine =
 *   StarClusterCombineRadius * pc_cm / LengthUnits) and merges matching
 *   negative-type candidates within max(r_combine, dx_level) via
 *   DistributedSphereEngine. Suppresses unborn -PopIII candidates within
 *   max(r_combine, dx) of ramping Pop III stars (age < 10 kyr). Pop III IMF
 *   sampling runs in ascending PINT order across all ranks so mt_random()
 *   remains synchronized; binary companions are drawn statelessly per PINT.
 *
 * Algorithm steps:
 *   Step 1: Cluster and merge unborn negative-type candidates (excluding
 *     individual-star family and NSBinary) and remove merged losers.
 *   Step 2: Suppress unborn -PopIII binary candidates near ramping Pop III
 *     protostars.
 *   Step 3: Re-bin RankParticleStore across the AMR hierarchy if any merged
 *     survivor COM moved across grid boundaries.
 *   Step 4: Gather unborn -PopIII IDs globally, sort ascending by PINT, and
 *     assign IMF final_mass_msun (Msun) and lifetime (code time).
 *   Step 5: Statelessly assign Pop III binary companions and PopIIIBinaryStage
 *     metadata when GlobalPopIIINSMParams().enabled != 0.
 *
 * MPI / residency invariants:
 *   Collective across all MPI ranks (MergeClusteredCandidates,
 *   apply_removals_collective, MPI_Allgatherv for IMF IDs, and
 *   RebinAndMigrateRankParticles); invalidates local star cache on mutation.
 */
int StarParticleMergeNew(LevelHierarchyEntry *LevelArray[]) {
  auto &table = enzo::particles::RankStarTable::instance();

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

  const Real r_combine = StarClusterCombineRadius * static_cast<Real>(pc_cm) / LengthUnits;
  bool any_modified = false;
  bool any_winner_moved = false;

  // Step 1: Merge unborn negative-type candidates of matching type within max(r_combine, dx_level).
  {
    std::vector<enzo::particles::MergeCandidatePOD> cands;
    for (const auto &r : table.records()) {
      if (r.type >= 0 || enzo::star::IsIndividualStarFamilyType(r.type) ||
          enzo::abs(r.type) == PARTICLE_TYPE_NEUTRON_STAR_BINARY) {
        continue;
      }
      const Real dx =
          static_cast<Real>(TopGridDx[0] * enzo::pow(static_cast<Coord>(RefineBy), -r.level));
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
      c.search_radius = std::max(r_combine, dx);
      c.type = r.type;
      c.level = r.level;
      c.home_rank = MyProcessorNumber;
      c.is_unborn = 1U;
      cands.push_back(c);
    }

    // Cluster same-type unborn candidates via distributed spatial-hash Union-Find.
    enzo::particles::MergeRuleParams mparams{};
    mparams.kind = enzo::particles::MergeRuleKind::kUnbornSameType;
    mparams.base_merge_radius = r_combine;
    mparams.min_level = 0;
    mparams.max_level = finest_level;
    mparams.periodic_wrap = (StarOverlapMode == 0);

    std::vector<enzo::particles::MergedSurvivorUpdate> survivors;
    std::vector<enzo::particles::MergedLoserOutcome> losers;
    if (enzo::particles::MergeClusteredCandidates(LevelArray, cands, mparams, survivors, losers) ==
        FAIL) {
      return FAIL;
    }

    // Apply merged COM position, velocity, mass, and metallicity updates to winners.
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
        any_modified = true;
      }
    }
    if (!survivors.empty()) {
      table.mirror_dirty_to_particle_store();
    }

    // Mark merged pre-birth losers for collective true deletion in RankParticleStore.
    std::vector<enzo::particles::StarRemovalAction> removals;
    removals.reserve(losers.size());
    for (const auto &l : losers) {
      const int idx = table.find_index_by_id(l.loser_id);
      if (idx >= 0) {
        const auto &rec = table.records()[static_cast<std::size_t>(idx)];
        enzo::particles::StarRemovalAction act{};
        act.id = l.loser_id;
        act.merged_into_id = l.winner_id;
        act.death_time = TimeNow;
        act.pre_death_mass_msun = rec.mass_msun;
        act.original_type = rec.type;
        act.reason = enzo::particles::ParticleDeletionReason::kMergedPreBirth;
        act.delete_backing_particle = true;
        removals.push_back(act);
        any_modified = true;
      }
    }
    if (table.apply_removals_collective(removals, LevelArray, nullptr, 0) == FAIL) {
      return FAIL;
    }
  }

  // Step 2: NO_POP3_BINARIES: Suppress unborn -PopIII candidates within max(r_combine, dx)
  //         of a ramping Pop III protostar (age < 10 kyr).
  {
    const Real pop3_ramp_time = static_cast<Real>(0.01) * static_cast<Real>(Myr_s) / TimeUnits;
    std::vector<enzo::particles::MergeCandidatePOD> pop3_cands;
    for (const auto &r : table.records()) {
      if (enzo::abs(r.type) != PopIII) {
        continue;
      }
      const bool unborn = (r.type < 0);
      const bool ramping = (TimeNow < r.birth_time + static_cast<Coord>(pop3_ramp_time)) || unborn;
      if (!ramping) {
        continue;
      }
      const Real dx =
          static_cast<Real>(TopGridDx[0] * enzo::pow(static_cast<Coord>(RefineBy), -r.level));
      enzo::particles::MergeCandidatePOD c{};
      c.id = r.id;
      for (int d = 0; d < 3; ++d) {
        c.pos[d] = r.pos[d];
        c.vel[d] = r.vel[d];
      }
      c.mass = r.mass_msun;
      c.search_radius = std::max(r_combine, dx);
      c.type = r.type;
      c.level = r.level;
      c.home_rank = MyProcessorNumber;
      c.is_unborn = unborn ? 1U : 0U;
      pop3_cands.push_back(c);
    }

    // Identify suppressed -PopIII candidates via distributed binary-suppression clustering.
    enzo::particles::MergeRuleParams bparams{};
    bparams.kind = enzo::particles::MergeRuleKind::kPop3BinarySuppression;
    bparams.base_merge_radius = r_combine;
    bparams.min_level = 0;
    bparams.max_level = finest_level;
    bparams.periodic_wrap = (StarOverlapMode == 0);

    std::vector<enzo::particles::MergedSurvivorUpdate> unused_surv;
    std::vector<enzo::particles::MergedLoserOutcome> suppressed;
    if (enzo::particles::MergeClusteredCandidates(LevelArray, pop3_cands, bparams, unused_surv,
                                                  suppressed) == FAIL) {
      return FAIL;
    }

    // Delete suppressed -PopIII binary candidates collectively across all ranks.
    std::vector<enzo::particles::StarRemovalAction> removals;
    removals.reserve(suppressed.size());
    for (const auto &l : suppressed) {
      const int idx = table.find_index_by_id(l.loser_id);
      if (idx >= 0) {
        const auto &rec = table.records()[static_cast<std::size_t>(idx)];
        enzo::particles::StarRemovalAction act{};
        act.id = l.loser_id;
        act.merged_into_id = l.winner_id;
        act.death_time = TimeNow;
        act.pre_death_mass_msun = rec.mass_msun;
        act.original_type = rec.type;
        act.reason = enzo::particles::ParticleDeletionReason::kSuppressedBinaryCandidate;
        act.delete_backing_particle = true;
        removals.push_back(act);
        any_modified = true;
      }
    }
    if (table.apply_removals_collective(removals, LevelArray, nullptr, 0) == FAIL) {
      return FAIL;
    }
  }

  // Step 3: If a merged COM shifted across grid boundaries, re-bin once so winner particle
  //         and record stay on their exact covering grid.
  int local_moved = any_winner_moved ? 1 : 0;
  int global_moved = local_moved;
#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    MPI_Allreduce(&local_moved, &global_moved, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
  }
#endif
  if (global_moved != 0 && enzo::particles::RankParticleStore::instance().is_initialized()) {
    auto &aabb = enzo::particles::HierarchyAABBIndex::instance();
    aabb.ensure_built(LevelArray, 0, MAX_DEPTH_OF_HIERARCHY - 1);
    TopGridData tmp_meta{};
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
    enzo::particles::RebinOptions ropts{};
    ropts.mode = enzo::particles::RebinMode::kFullHierarchy;
    ropts.keep_local_on_static = false;
    ropts.sync_remote_counts = true;
    enzo::particles::RebinAndMigrateRankParticles(LevelArray, &tmp_meta, 0, ropts);
  }

  // Step 4: Pop III IMF mass assignment in deterministic ascending-PINT order across all
  //         ranks (keeping mt_random() state and PopIIIInitialMassFunctionCalls synced).
  if (PopIIIInitialMassFunction == TRUE) {
    std::vector<PINT> local_imf_ids;
    const auto &chem_tbl_imf = enzo::particles::RankStarChemicalTable::instance();
    for (const auto &r : table.records()) {
      if (r.type == -PopIII && r.feedback_flag == NO_FEEDBACK) {
        if (r.indiv_sidecar_idx >= 0 || chem_tbl_imf.find_header(r.id) != nullptr) {
          continue;
        }
        local_imf_ids.push_back(r.id);
      }
    }
    // Gather unborn -PopIII IDs globally across MPI ranks so all ranks draw in identical order.
    std::vector<PINT> all_imf_ids;
#ifdef USE_MPI
    if (NumberOfProcessors > 1) {
      int loc_n = static_cast<int>(local_imf_ids.size());
      int glb_n = loc_n;
      MPI_Allreduce(&loc_n, &glb_n, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
      if (glb_n > 0) {
        std::vector<int> counts(static_cast<std::size_t>(NumberOfProcessors), 0);
        MPI_Allgather(&loc_n, 1, MPI_INT, counts.data(), 1, MPI_INT, MPI_COMM_WORLD);
        std::vector<int> displs(static_cast<std::size_t>(NumberOfProcessors), 0);
        for (int r = 1; r < NumberOfProcessors; ++r) {
          displs[static_cast<std::size_t>(r)] =
              displs[static_cast<std::size_t>(r - 1)] + counts[static_cast<std::size_t>(r - 1)];
        }
        all_imf_ids.resize(static_cast<std::size_t>(glb_n));
        MPI_Allgatherv(loc_n > 0 ? local_imf_ids.data() : nullptr, loc_n, enzo::mpi_type<PINT>(),
                       all_imf_ids.data(), counts.data(), displs.data(), enzo::mpi_type<PINT>(),
                       MPI_COMM_WORLD);
      }
    } else
#endif
    {
      all_imf_ids = std::move(local_imf_ids);
    }

    // Sort IDs ascending and draw IMF final mass (Msun) and lifetime (code time) uniformly.
    if (!all_imf_ids.empty()) {
      std::sort(all_imf_ids.begin(), all_imf_ids.end());
      for (PINT pid : all_imf_ids) {
        Star draw_star;
        draw_star.AssignFinalMassFromIMF(TimeUnits);
        const int idx = table.find_index_by_id(pid);
        if (idx >= 0) {
          auto &rec = table.mutable_records()[static_cast<std::size_t>(idx)];
          rec.final_mass_msun = draw_star.ReturnFinalMass();
          rec.lifetime = draw_star.ReturnLifetime();
          rec.dirty_to_particle = 1U;
        }
      }
      table.mirror_dirty_to_particle_store();
      any_modified = true;
    }
  }

  // Step 5: Stateless Pop III binary companion assignment for unborn classic -PopIII stars
  //         (works for both PopIIIInitialMassFunction == TRUE and FALSE; restart-idempotent).
  const auto &nsm_params = enzo::star::GlobalPopIIINSMParams();
  if (nsm_params.enabled != 0) {
    auto &chem_tbl = enzo::particles::RankStarChemicalTable::instance();
    const double min_comp = std::max(0.1, static_cast<double>(PopIIILowerMassCutoff));
    bool any_binary_assigned = false;
    const int nloc = table.num_local_stars();
    for (int idx = 0; idx < nloc; ++idx) {
      const auto &r = table.records()[static_cast<std::size_t>(idx)];
      if (r.type != -PopIII || r.feedback_flag != NO_FEEDBACK) {
        continue;
      }
      if (r.indiv_sidecar_idx >= 0 || chem_tbl.find_header(r.id) != nullptr) {
        continue;
      }
      const double m1 = static_cast<double>(
          (r.final_mass_msun > static_cast<Real>(0)) ? r.final_mass_msun : PopIIIStarMass);
      double m2 = 0.0;
      if (!enzo::star::DrawPopIIIBinaryCompanion(r.id, /*key_b=*/0, /*cycle=*/0, m1, min_comp,
                                                 nsm_params, m2)) {
        continue;
      }
      Star s;
      table.record_to_star(idx, s);
      s.AssignFinalMass(static_cast<Real>(m1 + m2));
      s.SetBirthMass(static_cast<Real>(m1));
      s.SetSecondaryBirthMass(static_cast<Real>(m2));
      s.SetBinaryStage(static_cast<std::uint8_t>(enzo::star::PopIIIBinaryStage::kBothAlive));
      s.SetPrimaryRemnantKind(static_cast<std::uint8_t>(enzo::star::PopIIIRemnantKind::kNone));
      s.SetSecondaryRemnantKind(static_cast<std::uint8_t>(enzo::star::PopIIIRemnantKind::kNone));
      s.SetOriginIndividualStar(0U);
      s.SetPopIIIFlag(1U);
      s.SetLifetime(static_cast<Real>(enzo::star::ComputePopIIILifetimeSeconds(m1) /
                                      static_cast<double>(TimeUnits)));
      table.star_to_record(s, idx, /*mark_dirty=*/true);
      any_binary_assigned = true;
    }
    if (any_binary_assigned) {
      table.mirror_dirty_to_particle_store();
      any_modified = true;
    }
  }

  if (any_modified) {
    enzo::stars::InvalidateStarCache();
  }
  return SUCCESS;
}
