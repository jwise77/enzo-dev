/***********************************************************************
/
/  SUBTRACT ACCRETED MASS FROM CELLS / SPHERES (DistributedSphereEngine)
/
************************************************************************/

#include <cmath>
#include <vector>

#include "ErrorExceptions.h"
#include "performance.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#ifdef TRANSFER
#include "rt/RTLoadBalanceOverlay.h"
#endif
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
#include "particles/RankStarTable.h"
#include "phys_constants.h"

int CalculateSubtractionParametersBatch(
    LevelHierarchyEntry *LevelArray[], int level, Real root_cell_width, Real dt_for_star,
    const std::vector<PINT> &ids, const std::vector<Coord> &pos_xyz,
    const std::vector<Real> &masses_msun, const std::vector<Real> &last_accr_rates,
    const std::vector<int> &star_levels, std::vector<Real> &radii_out,
    std::vector<double> &subtractions_out, std::vector<double> &accreted_masses_out);

int StarParticleSubtractAccretedMass(TopGridData *MetaData, LevelHierarchyEntry *LevelArray[],
                                     int level) {
  if (G_TotalNumberOfStars <= 0) {
    return SUCCESS;
  }

  LCAPERF_START("StarParticleSubtractAccretedMass");
#ifdef TRANSFER
  if (enzo::rt::RTLoadBalanceOverlay::instance().is_active()) {
    int loc_need_flush = (MBHAccretion > 0 && MBHAccretionRadius != static_cast<Real>(0)) ? 1 : 0;
    if (loc_need_flush == 0) {
      const auto &tbl_chk = enzo::particles::RankStarTable::instance();
      const int max_t1_lvl = enzo::rt::RTLoadBalanceOverlay::instance().max_tier1_moved_level();
      for (const auto &rec : tbl_chk.records()) {
        if (rec.type == BlackHole && rec.level <= max_t1_lvl) {
          loc_need_flush = 1;
          break;
        }
      }
    }
    int glb_need_flush = loc_need_flush;
#ifdef USE_MPI
    if (NumberOfProcessors > 1) {
      MPI_Allreduce(&loc_need_flush, &glb_need_flush, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
    }
#endif
    if (glb_need_flush != 0) {
      if (enzo::rt::RTLoadBalanceOverlay::instance().FlushPersistentOverlayIfActive(0, 4) == FAIL) {
        ENZO_FAIL(
            "Error flushing persistent RTLoadBalanceOverlay in StarParticleSubtractAccretedMass.\n");
      }
    }
  }
#endif

  auto &table = enzo::particles::RankStarTable::instance();
  const int nloc = table.num_local_stars();
  const FLOAT Time = LevelArray[level]->GridData->ReturnTime();
  LastSupernovaTime = Time;
  const Real RootCellWidth = static_cast<Real>(1.0) / static_cast<Real>(MetaData->TopGridDims[0]);
  const Real dtForThisStar = LevelArray[level]->GridData->ReturnTimeStep();

  std::vector<int> mbh_slots;
  std::vector<PINT> mbh_ids;
  std::vector<Coord> mbh_pos;
  std::vector<Real> mbh_masses;
  std::vector<Real> mbh_rates;
  std::vector<int> mbh_levels;

  // 1. Local single-cell BlackHole drain (0 MPI) + collect local MBH multi-grid sink candidates.
  for (int i = 0; i < nloc; ++i) {
    const auto &rec = table.records()[static_cast<std::size_t>(i)];
    if (rec.type == BlackHole) {
      Star s;
      table.record_to_star(i, s);
      if (s.SubtractAccretedMassFromCell() == FAIL) {
        ENZO_FAIL("Error in star::SubtractAccretedMassFromCell.\n");
      }
      table.star_to_record(s, i, /*mark_dirty=*/true);
    } else if (rec.type == MBH && MBHAccretion > 0 && MBHAccretionRadius != static_cast<Real>(0)) {
      mbh_slots.push_back(i);
      mbh_ids.push_back(rec.id);
      for (int d = 0; d < 3; ++d) {
        mbh_pos.push_back(rec.pos[d]);
      }
      mbh_masses.push_back(rec.mass_msun);
      mbh_rates.push_back(rec.last_accretion_rate);
      mbh_levels.push_back(rec.level);
    }
  }

  // 2. Distributed multi-grid MBH spherical mass subtraction (gated on globally identical params).
  if (MBHAccretion > 0 && MBHAccretionRadius != static_cast<Real>(0)) {
    std::vector<Real> radii;
    std::vector<double> subtractions;
    std::vector<double> requested_msun;
    if (CalculateSubtractionParametersBatch(LevelArray, level, RootCellWidth, dtForThisStar,
                                            mbh_ids, mbh_pos, mbh_masses, mbh_rates, mbh_levels,
                                            radii, subtractions, requested_msun) == FAIL) {
      LCAPERF_STOP("StarParticleSubtractAccretedMass");
      return FAIL;
    }

    auto &aabb = enzo::particles::HierarchyAABBIndex::instance();
    aabb.ensure_built(LevelArray, level, MAX_DEPTH_OF_HIERARCHY - 1);

    std::vector<enzo::particles::SphereSinkRequest> sink_reqs;
    std::vector<std::size_t> sink_owner;
    for (std::size_t k = 0; k < mbh_slots.size(); ++k) {
      const Real rad = radii[k];
      if (rad <= static_cast<Real>(tiny_number) || rad >= RootCellWidth / static_cast<Real>(2)) {
        continue;
      }
      const Coord pos[3] = {mbh_pos[3 * k], mbh_pos[3 * k + 1], mbh_pos[3 * k + 2]};
      if (!aabb.sphere_contained(level, pos, rad)) {
        continue;
      }
      if (LevelArray[level + 1] != NULL && aabb.sphere_contained(level + 1, pos, rad)) {
        continue;
      }

      enzo::particles::SphereSinkRequest sr{};
      sr.sink_id = mbh_ids[k];
      for (int d = 0; d < 3; ++d) {
        sr.pos[d] = pos[d];
      }
      sr.radius = rad;
      sr.drain_fraction = static_cast<Real>(subtractions[k]);
      sr.max_cell_fraction = static_cast<Real>(0.10);  // matches max(1 - Subtraction, 0.9)
      sr.min_level = level;
      sr.max_level = MAX_DEPTH_OF_HIERARCHY - 1;
      sr.include_ghost_zones = true;
      sr.skip_under_subgrid_for_accounting = true;
      sr.profile = enzo::particles::SinkDrainProfile::kFractionalOfCellMass;
      sr.kinematics = enzo::particles::SinkDrainKinematics::kLegacyMbhZeroMomentumBoost;
      sink_reqs.push_back(sr);
      sink_owner.push_back(k);
    }

    std::vector<enzo::particles::SphereSinkResult> sink_results;
    if (enzo::particles::ExecuteMultiGridSinks(LevelArray, level, sink_reqs, sink_results) ==
        FAIL) {
      LCAPERF_STOP("StarParticleSubtractAccretedMass");
      return FAIL;
    }

    // Reconcile any clamped mass shortfall (w_c < 1 or max_cell_fraction cap) under conserved
    // StarOverlapMode == 0 so star gain and mesh drain match to machine precision.
    if (StarOverlapMode == 0) {
      for (std::size_t si = 0; si < sink_reqs.size(); ++si) {
        const auto &res = sink_results[si];
        if (!res.any_cell_clamped) {
          continue;
        }
        const std::size_t k = sink_owner[si];
        const double req_dm = requested_msun[k];
        if (req_dm > res.drained_mass_msun) {
          const int rec_idx = mbh_slots[k];
          auto &rec = table.mutable_records()[static_cast<std::size_t>(rec_idx)];
          const double prev_mass = static_cast<double>(rec.mass_msun);
          const double new_mass = std::max(0.0, prev_mass - (req_dm - res.drained_mass_msun));
          if (new_mass > 0.0 && prev_mass > 0.0) {
            const Real v_fix = static_cast<Real>(prev_mass / new_mass);
            for (int d = 0; d < 3; ++d) {
              rec.vel[d] *= v_fix;
            }
          }
          rec.mass_msun = static_cast<Real>(new_mass);
          rec.dirty_to_particle = 1U;
        }
      }
    }
  }

  LCAPERF_STOP("StarParticleSubtractAccretedMass");
  return SUCCESS;
}
