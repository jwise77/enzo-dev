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
#ifdef TRANSFER
    if (enzo::rt::RTLoadBalanceOverlay::instance().FlushPersistentOverlayIfActive(0) == FAIL) {
      ENZO_FAIL("Error flushing persistent RTLoadBalanceOverlay in StarParticleAccretion.\n");
    }
#endif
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
    const bool changed = (s.GetMassValue() != prev.mass_msun) ||
                         (s.GetDeltaMassValue() != prev.delta_mass_msun) ||
                         (s.GetNumAccretions() != prev.naccretions) ||
                         (s.GetLastAccretionRateValue() != prev.last_accretion_rate) ||
                         (s.GetMetallicityValue() != prev.metallicity);
    if (changed) {
      table.star_to_record(s, i, /*mark_dirty=*/true);
    }
  }

  LCAPERF_STOP("StarParticleAccretion");
  return SUCCESS;
}
