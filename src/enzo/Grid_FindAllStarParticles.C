/***********************************************************************
/
/  CREATES ACTIVE STAR RECORDS FROM EXISTING RESTART PARTICLES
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

int grid::FindAllStarParticles(int level) {
  return enzo::particles::RankStarTable::instance().enroll_grid_restart_stars(this, level);
}
