#define DEBUG 0
/***********************************************************************
/
/  GRID CLASS (CHECKS IF PHOTON NEEDS WRAPPING AROUND PERIODIC BOUNDARY)
/
/  written by: John Wise
/  date:       May, 2010
/  modified1:  December, 2026 (PhotonRaySlot SoA refactor)
/
/  RETURNS: TRUE  = photon belongs here (possibly after periodic wrap)
/           FALSE = photon left isolated domain and should be deleted
/
************************************************************************/
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "ExternalBoundary.h"
#include "Fluxes.h"
#include "GridList.h"
#include "Grid.h"
#include "PhotonPackage.h"
#include "RadiativeTransferRayTables.h"

// Test whether ray tip r lies inside [DomainLeftEdge, DomainRightEdge], wrapping or deleting.
//
// Inputs/Outputs:
//   r, s, and ray.source_pos (code length), g (grid-local indices including ghost zones), and
//   DomainWidth (code length); updates cindex, MoveToGrid (via SubgridMarker), and DeleteMe.
// Returns TRUE if the ray remains in the domain (possibly wrapped), else FALSE if deleted.
// Preconditions: host-resident grid with valid SubgridMarker when periodic wrapping applies.
int grid::PhotonPeriodicBoundary(int &cindex, FLOAT *r, int *g, FLOAT *s, PhotonRaySlot &ray,
                                 grid *&MoveToGrid, const Real *DomainWidth, int &DeleteMe) {
  if (enzo_rt::PointInsideDomain(r, DomainLeftEdge, DomainRightEdge))
    return TRUE;

  if (!RadiativeTransferPeriodicBoundary) {
    ray.Photons = Real(-1.0);
    MoveToGrid = NULL;
    DeleteMe = TRUE;
    return FALSE;
  }

  for (int dim = 0; dim < MAX_DIMENSION; dim++) {
    const FLOAT delta = enzo_rt::PeriodicDomainWrapDelta(r[dim], DomainLeftEdge[dim],
                                                         DomainRightEdge[dim], DomainWidth[dim]);
    if (delta != FLOAT(0)) {
      ray.source_pos(dim) += delta;
      r[dim] += delta;
      s[dim] += delta;
      const int ncells = GridEndIndex[dim] - GridStartIndex[dim] + 1;
      g[dim] += (delta > FLOAT(0)) ? ncells : -ncells;
    }
  }

  cindex = GRIDINDEX_NOGHOST(g[0], g[1], g[2]);
  MoveToGrid = SubgridMarker[cindex];

  return TRUE;
}
