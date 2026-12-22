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

int grid::ReturnStarStatistics(int &Number, Real &minLife) {
  if (MyProcessorNumber != ProcessorNumber) {
    return SUCCESS;
  }

  if (NumberOfParticles > 0) {
    this->RequireOnHost(enzo::target::kParticles, enzo::target::AccessMode::kReadOnly);
  }

  const bool rad_fb = (StarParticleRadiativeFeedback == TRUE);
  const bool mag_sn = (UseMagneticSupernovaFeedback != 0);

  for (int i = 0; i < NumberOfParticles; i++) {
    const int pt = ParticleType[i];
    if (pt == enzo::particles::kDeletedParticleType || pt == PARTICLE_TYPE_DARK_MATTER ||
        pt == PARTICLE_TYPE_TRACER || pt == PARTICLE_TYPE_MUST_REFINE) {
      continue;
    }
    const Coord birth_t = (NumberOfParticleAttributes > 0 && ParticleAttribute[0] != NULL)
                              ? static_cast<Coord>(ParticleAttribute[0][i])
                              : static_cast<Coord>(0);
    const Real attr_life = (NumberOfParticleAttributes > 1 && ParticleAttribute[1] != NULL)
                               ? ParticleAttribute[1][i]
                               : static_cast<Real>(0);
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
  }

  return SUCCESS;
}
