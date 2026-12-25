/***********************************************************************
/
/  ADDS ACCRETED MASS & ANGULAR MOMENTUM TO LOCAL RankStarTable RECORDS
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

int RecalibrateAccretingMassBatch(LevelHierarchyEntry *LevelArray[], int level,
                                  const std::vector<PINT> &ids, const std::vector<Coord> &pos_xyz,
                                  std::vector<Real> &bondi_radii,
                                  const std::vector<Real> &densities,
                                  std::vector<Real> &ratios_out);

int StarParticleAccretion([[maybe_unused]] TopGridData *MetaData, LevelHierarchyEntry *LevelArray[],
                          int level) {
  if (G_TotalNumberOfStars <= 0) {
    return SUCCESS;
  }

  LCAPERF_START("StarParticleAccretion");

  auto &table = enzo::particles::RankStarTable::instance();
  const int nloc = table.num_local_stars();
  const bool is_finest = (LevelArray[level + 1] == NULL);

  std::vector<Star> active_stars(static_cast<std::size_t>(nloc));
  std::vector<std::uint8_t> run_mask(static_cast<std::size_t>(nloc), 0U);
  std::vector<Real> bondi_r(static_cast<std::size_t>(nloc), static_cast<Real>(0));
  std::vector<Real> peak_rho(static_cast<std::size_t>(nloc), static_cast<Real>(0));

  std::vector<int> recal_slots;
  std::vector<PINT> recal_ids;
  std::vector<Coord> recal_pos;
  std::vector<Real> recal_br;
  std::vector<Real> recal_rho;

  for (int i = 0; i < nloc; ++i) {
    Star &s = active_stars[static_cast<std::size_t>(i)];
    table.record_to_star(i, s);
    if (s.ReturnFeedbackFlag() != FORMATION && !is_finest) {
      continue;
    }
    run_mask[static_cast<std::size_t>(i)] = 1U;
    if (s.CalculateMassAccretion(bondi_r[static_cast<std::size_t>(i)],
                                 peak_rho[static_cast<std::size_t>(i)]) == FAIL) {
      ENZO_FAIL("Error in star::CalculateMassAccretion.\n");
    }
    if (MBHAccretion > 0 && MBHAccretingMassRatio == BONDI_ACCRETION_CORRECT_NUMERICAL &&
        s.ReturnType() == MBH && bondi_r[static_cast<std::size_t>(i)] > static_cast<Real>(0) &&
        peak_rho[static_cast<std::size_t>(i)] > static_cast<Real>(0)) {
      recal_slots.push_back(i);
      recal_ids.push_back(s.GetIDValue());
      const Coord *p = s.GetPositionPtr();
      for (int d = 0; d < 3; ++d) {
        recal_pos.push_back(p[d]);
      }
      recal_br.push_back(bondi_r[static_cast<std::size_t>(i)]);
      recal_rho.push_back(peak_rho[static_cast<std::size_t>(i)]);
    }
  }

  // Batched NBX shell gather for numerical Bondi calibration (gated on globally identical params).
  if (MBHAccretion > 0 && MBHAccretingMassRatio == BONDI_ACCRETION_CORRECT_NUMERICAL && is_finest) {
    std::vector<Real> ratios;
    if (RecalibrateAccretingMassBatch(LevelArray, level, recal_ids, recal_pos, recal_br, recal_rho,
                                      ratios) == FAIL) {
      LCAPERF_STOP("StarParticleAccretion");
      return FAIL;
    }
    for (std::size_t k = 0; k < recal_slots.size(); ++k) {
      Star &s = active_stars[static_cast<std::size_t>(recal_slots[k])];
      Real r_val = ratios[k];
      enzo::print(stdout, "BondiRadius = {:g}, RecalibrateAccretingMassRatio = {:g}\n", recal_br[k],
                  r_val);
      if (recal_br[k] > static_cast<Real>(0)) {
        s.MultiplyAccretionRate(r_val);
      }
    }
  }

  for (int i = 0; i < nloc; ++i) {
    if (run_mask[static_cast<std::size_t>(i)] == 0U) {
      continue;
    }
    Star &s = active_stars[static_cast<std::size_t>(i)];
    const auto &prev = table.records()[static_cast<std::size_t>(i)];
    if (s.Accrete() == FAIL) {
      ENZO_FAIL("Error in star::Accrete.\n");
    }
    if (s.AccreteAngularMomentum() == FAIL) {
      ENZO_FAIL("Error in star::AccreteAngularMomentum.\n");
    }
    std::vector<enzo::particles::StarAccretionSamplePOD> next_ov;
    const auto next = table.make_record_from_star(s, prev.local_grid_idx, &next_ov);
    bool changed =
        (next.birth_time != prev.birth_time) ||
        (next.last_accretion_rate != prev.last_accretion_rate) ||
        (next.mass_msun != prev.mass_msun) || (next.final_mass_msun != prev.final_mass_msun) ||
        (next.delta_mass_msun != prev.delta_mass_msun) ||
        (next.not_ejected_mass_msun != prev.not_ejected_mass_msun) ||
        (next.lifetime != prev.lifetime) || (next.metallicity != prev.metallicity) ||
        (next.delta_z != prev.delta_z) || (next.type != prev.type) ||
        (next.feedback_flag != prev.feedback_flag) ||
        (next.added_emissivity != prev.added_emissivity) || (next.naccretions != prev.naccretions);
    for (int d = 0; !changed && d < 3; ++d) {
      changed = (next.pos[d] != prev.pos[d]) || (next.vel[d] != prev.vel[d]) ||
                (next.delta_vel[d] != prev.delta_vel[d]) ||
                (next.accreted_angmom[d] != prev.accreted_angmom[d]);
    }
    if (!changed) {
      if (next.naccretions <= 2) {
        for (int k = 0; k < next.naccretions; ++k) {
          if (next.accr_time_inline[k] != prev.accr_time_inline[k] ||
              next.accr_rate_inline[k] != prev.accr_rate_inline[k]) {
            changed = true;
            break;
          }
        }
      } else {
        const auto *ov_base = table.overflow_samples_data();
        if (ov_base == nullptr || prev.accr_overflow_offset < 0 ||
            static_cast<int>(next_ov.size()) != next.naccretions) {
          changed = true;
        } else {
          for (int k = 0; k < next.naccretions; ++k) {
            const auto &ps = ov_base[prev.accr_overflow_offset + k];
            const auto &ns = next_ov[static_cast<std::size_t>(k)];
            if (ns.time != ps.time || ns.rate != ps.rate) {
              changed = true;
              break;
            }
          }
        }
      }
    }
    if (changed) {
      table.star_to_record(s, i, /*mark_dirty=*/true);
    }
  }

  LCAPERF_STOP("StarParticleAccretion");
  return SUCCESS;
}
