/***********************************************************************
/
/  GRID CLASS (ADD ACTIVE PARTICLE DATA TO GRID)
/
/  written by: John Wise
/  date:       December, 2011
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

// Appends active particles in `[start, end)` from `NewParticles` into this grid's
// `ActiveParticles` list on host, assigning `GridID` and `CurrentGrid` and incrementing
// `NumberOfActiveParticles` by `end - start`. No-op if `NewParticles` is empty.
int grid::AddActiveParticles(ActiveParticleList<ActiveParticleType> &NewParticles, int start,
                             int end) {
  if (NewParticles.size() == 0)
    return SUCCESS;

  this->NumberOfActiveParticles += (end - start);
  for (int i = start; i < end; i++) {
    NewParticles[i]->SetGridID(this->ID);
    NewParticles[i]->AssignCurrentGrid(this);
    this->ActiveParticles.copy_and_insert(*NewParticles[i]);
  }

// Optional debug-only check verifying particle containment within grid edges and mass total.
#define NO_DEBUG_APs
#ifdef DEBUG_APs
  int dim, inside;
  FLOAT *pos;
  Real TotalMass = 0;

  if (NumberOfActiveParticles != this->ActiveParticles.size()) {
    enzo::print("Active particle count mismatch!\n");
    enzo::print("NumberOfActiveParticles = {}\n", NumberOfActiveParticles);
    enzo::print("ActiveParticles.size() = {}\n", ActiveParticles.size());
    ENZO_FAIL("")
  }

  for (int i = start; i < end; i++) {
    pos = NewParticles[i]->ReturnPosition();
    TotalMass += NewParticles[i]->ReturnMass();
    inside = this->PointInGrid(pos);
    if (inside == FALSE) {
      enzo::print(stderr, "pos[0]: {:f}, pos[1]: {:f}, pos[2]: {:f}\n", pos[0], pos[1], pos[2]);
      enzo::print(stderr, "mass: {:f}\n", NewParticles[i]->ReturnMass());
      enzo::print(stderr, "GridLeftEdge[0]: {:f}, GridLeftEdge[1]: {:f}, GridLeftEdge[2]: {:f}\n",
                  GridLeftEdge[0], GridLeftEdge[1], GridLeftEdge[2]);
      enzo::print(stderr,
                  "GridRightEdge[0]: {:f}, GridRightEdge[1]: {:f}, GridRightEdge[2]: {:f}\n",
                  GridRightEdge[0], GridRightEdge[1], GridRightEdge[2]);
      ENZO_FAIL("ActiveParticle outside!\n");
    }
  }
  enzo::print(stdout, "AddActiveParticles: Total Mass added to grid = {:f}\n", TotalMass);
#endif /* DEBUG */

  return SUCCESS;
}
