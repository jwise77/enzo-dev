/***********************************************************************
/
/  REFLECTS CHANGES IN ACTIVE STAR TABLE RECORDS IN NORMAL PARTICLES
/
************************************************************************/
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "particles/RankStarTable.h"

int grid::MirrorStarParticles(void) {
  if (MyProcessorNumber != ProcessorNumber) {
    return SUCCESS;
  }
  enzo::particles::RankStarTable::instance().mirror_dirty_to_particle_store(/*force_all=*/true);
  return SUCCESS;
}
