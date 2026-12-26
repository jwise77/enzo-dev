/***********************************************************************
/
/  GRID CLASS (COUNT STARS AND MIN LIFETIME)
/
/  written by: John Wise
/  date:       August, 2009
/  modified1:
/
/  PURPOSE:
/
************************************************************************/
#include <stdlib.h>
#include <stdio.h>
#include <math.h>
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
#include "StarTypeDescriptors.h"
#include "particles/RankParticleStore.h"

/* Count active star candidates into Number and update minLife with the minimum
 * positive effective lifetime (ActiveStarLifetimeFactor * attr[1], code time
 * units) across runtime (pt < 0) and restart (pt >= 0) star particles.
 * No-op on non-owning ranks; uses RankParticleStore batch star-state reads for
 * <= 4096 candidates before falling back to RequireOnHost particle arrays. */
int grid::ReturnStarStatistics(int &Number, Real &minLife) {
  if (MyProcessorNumber != ProcessorNumber) {
    return SUCCESS;
  }

  const bool rad_fb = (StarParticleRadiativeFeedback == TRUE);
  const bool mag_sn = (UseMagneticSupernovaFeedback != 0);
  auto accumulate_star_candidate = [&](int pt, Coord birth_t, Real attr_life) noexcept {
    const bool is_active = (pt < 0) ? enzo::star::IsRuntimeNewStarCandidate(
                                          pt, this->Time, birth_t, attr_life, rad_fb, mag_sn)
                                    : enzo::star::IsRestartActiveStarCandidate(
                                          pt, this->Time, birth_t, attr_life, rad_fb, mag_sn);
    if (is_active) {
      const Real active_life =
          enzo::star::ActiveStarLifetimeFactor(std::abs(pt), mag_sn) * attr_life;
      if (active_life > static_cast<Real>(0)) {
        minLife = enzo::min(minLife, active_life);
      }
      Number++;
    }
  };
  auto is_non_star_type = [](int pt) noexcept -> bool {
    return pt == enzo::particles::kDeletedParticleType || pt == PARTICLE_TYPE_DARK_MATTER ||
           pt == PARTICLE_TYPE_TRACER || pt == PARTICLE_TYPE_MUST_REFINE;
  };

  // Fast path: scan store-backed particle types first and batch-read star attributes
  // only for <= 4096 candidate slots to avoid full particle-array host migration.
  if (NumberOfParticles > 0) {
    auto &store = enzo::particles::RankParticleStore::instance();
    if (this->IsStoreBackedParticleSlice() && store.is_initialized()) {
      const auto hv = store.host_view();
      const int slice_b = this->GetParticleSliceBegin();
      if (hv.type != nullptr && slice_b >= 0 &&
          slice_b + NumberOfParticles <= store.num_particles()) {
        const int *type_p = hv.type + slice_b;
        std::vector<int> cand_idx;
        for (int i = 0; i < NumberOfParticles; ++i) {
          if (!is_non_star_type(type_p[i])) {
            cand_idx.push_back(i);
          }
        }
        if (cand_idx.empty()) {
          return SUCCESS;
        }
        // Gather global store slots and batch-read birth time and lifetime attributes.
        if (cand_idx.size() <= 4096u) {
          const int ncand = static_cast<int>(cand_idx.size());
          std::vector<int> cand_slots(static_cast<std::size_t>(ncand));
          for (int c = 0; c < ncand; ++c) {
            cand_slots[static_cast<std::size_t>(c)] =
                slice_b + cand_idx[static_cast<std::size_t>(c)];
          }
          std::vector<enzo::particles::RankParticleStore::SpecialStarStatePOD> states(
              static_cast<std::size_t>(ncand));
          store.read_special_star_states_batch(cand_slots.data(), ncand, states.data());
          for (int c = 0; c < ncand; ++c) {
            const int i = cand_idx[static_cast<std::size_t>(c)];
            const auto &st = states[static_cast<std::size_t>(c)];
            if (!st.valid) {
              continue;
            }
            const Coord birth_t =
                (st.num_attrs > 0) ? static_cast<Coord>(st.attr[0]) : static_cast<Coord>(0);
            const Real attr_life = (st.num_attrs > 1) ? st.attr[1] : static_cast<Real>(0);
            accumulate_star_candidate(type_p[i], birth_t, attr_life);
          }
          return SUCCESS;
        }
      }
    }
    this->RequireOnHost(enzo::target::kParticles, enzo::target::AccessMode::kReadOnly);
  }

  // Host fallback: classify remaining particles using legacy ParticleType/Attribute arrays
  // (attr[0] = birth time, attr[1] = dynamical lifetime in code time units).
  for (int i = 0; i < NumberOfParticles; i++) {
    const int pt = ParticleType[i];
    if (is_non_star_type(pt)) {
      continue;
    }
    const Coord birth_t = (NumberOfParticleAttributes > 0 && ParticleAttribute[0] != NULL)
                              ? static_cast<Coord>(ParticleAttribute[0][i])
                              : static_cast<Coord>(0);
    const Real attr_life = (NumberOfParticleAttributes > 1 && ParticleAttribute[1] != NULL)
                               ? ParticleAttribute[1][i]
                               : static_cast<Real>(0);
    accumulate_star_candidate(pt, birth_t, attr_life);
  }

  return SUCCESS;
}
