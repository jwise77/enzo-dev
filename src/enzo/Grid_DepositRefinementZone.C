/*********************************************************************
/
/  GRID CLASS (FLAG CELLS TO BE REFINED IN THE REFINEMENT
/             ZONE OF AN ACTIVE PARTICLE)
/
/  written by: Nathan Goldbaum
/  date:       January, 2012
/  modified1:  Stephen Skory, Sept 2012, name change.
/
************************************************************************/

#include "preincludes.h"
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "particles/RankParticleKernels.h"

int grid::DepositRefinementZone(int level, FLOAT *ParticlePosition, FLOAT RefinementRadius) {
  if (MyProcessorNumber != ProcessorNumber || ParticlePosition == nullptr) {
    return SUCCESS;
  }
  enzo::particles::RefinementZonePOD zone{};
  for (int d = 0; d < GridRank && d < 3; ++d) {
    zone.pos[d] = ParticlePosition[d];
  }
  zone.radius = RefinementRadius;
  zone.shape = static_cast<std::uint8_t>(enzo::particles::RefinementZoneShape::kSphereL2);
  zone.include_ghost_reach = 1U;
  return enzo::particles::DepositLocalGridRefinementZoneHost(*this, level, zone, INT_UNDEFINED,
                                                             INT_UNDEFINED, /*additive=*/true,
                                                             /*allocate_pmff_if_missing=*/false);
}
