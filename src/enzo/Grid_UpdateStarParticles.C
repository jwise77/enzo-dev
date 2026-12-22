/***********************************************************************
/
/  SYNCHRONIZES EXISTING ACTIVE STAR RECORDS ON THIS GRID FROM PARTICLES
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

int grid::UpdateStarParticles(int level) {
  return enzo::particles::RankStarTable::instance().sync_grid_existing_stars(this, level);
}
