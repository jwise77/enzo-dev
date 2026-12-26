/***********************************************************************
/
/  GRID CLASS (DEBUG ACTIVE PARTICLE DATA)
/
/  written by: John Wise
/  date:       Februrary, 2012
/  modified1:  
/
/  PURPOSE:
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
#include "Hierarchy.h"
#include "TopGridData.h"
#include "fortran.def"
#include "CosmologyParameters.h"

#include "ActiveParticle.h"

/* Verify on the owning MPI rank that ActiveParticles.size() matches
   NumberOfActiveParticles and that every active particle position lies within
   [GridLeftEdge, GridRightEdge] (code length units) at AMR level; aborts via
   ENZO_FAIL on count mismatch or out-of-bounds particle. */
int grid::DebugActiveParticles(int level) {
  if (ProcessorNumber != MyProcessorNumber || NumberOfActiveParticles == 0)
    return SUCCESS;

  int i, inside;
  FLOAT *pos;

  /* Check if the active particles are within the grid */

  if (ActiveParticles.size() != NumberOfActiveParticles) {
    enzo::print("Active particle count mismatch!");
    enzo::print("NumberOfActiveParticles = {}\n", NumberOfActiveParticles);
    enzo::print("ActiveParticles.size() = {}\n", ActiveParticles.size());
    ENZO_FAIL("")
  }

  for (i = 0; i < ActiveParticles.size(); i++) {
    pos = ActiveParticles[i]->ReturnPosition();
    inside = this->PointInGrid(pos);
    if (inside == FALSE) {
      enzo::print("Active particle outside grid!  level {}, grid {}\n", level, this->ID);
      enzo::print("\t pos       = {} {} {}\n", enzo::full_prec(pos[0]), enzo::full_prec(pos[1]),
                  enzo::full_prec(pos[2]));
      enzo::print("\t left edge = {} {} {}\n", enzo::full_prec(GridLeftEdge[0]),
                  enzo::full_prec(GridLeftEdge[1]), enzo::full_prec(GridLeftEdge[2]));
      enzo::print("\t right edge = {} {} {}\n", enzo::full_prec(GridRightEdge[0]),
                  enzo::full_prec(GridRightEdge[1]), enzo::full_prec(GridRightEdge[2]));
      ENZO_FAIL("");
    }
  }

  return SUCCESS;
}
