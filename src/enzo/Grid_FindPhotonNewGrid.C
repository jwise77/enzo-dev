#define DEBUG 0
/***********************************************************************
/
/  GRID CLASS (CHECKS IF PHOTON HAS LEFT THE GRID)
/
/  written by: John Wise
/  date:       October, 2009
/  modified1:  December, 2026 (PhotonRaySlot + boundary-only probe)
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

namespace {

// Handles a photon position r outside the global domain [DomainLeftEdge,
// DomainRightEdge] (code lengths). Shifts ray.source_pos by the periodic wrap
// delta when RadiativeTransferPeriodicBoundary is active; otherwise clears
// MoveToGrid, sets DeleteMe = TRUE, and returns false. Host-only helper.
inline bool ApplyOutsideDomainBoundary(const FLOAT r[3], const Real *DomainWidth,
                                       PhotonRaySlot &ray, grid *&MoveToGrid, int &DeleteMe) {
  if (RadiativeTransferPeriodicBoundary) {
    for (int d = 0; d < 3; d++) {
      ray.source_pos(d) += enzo_rt::PeriodicDomainWrapDelta(r[d], DomainLeftEdge[d],
                                                            DomainRightEdge[d], DomainWidth[d]);
    }
    return true;
  }
  MoveToGrid = NULL;
  DeleteMe = TRUE;
  return false;
}

}  // namespace

// Probes slightly beyond a photon's grid exit point along unit direction u to
// identify the destination neighbor grid and AMR level delta. Inputs r,
// DomainWidth, and ray coordinates are in code length units; g receives cell
// indices, MoveToGrid receives the target patch (or NULL), DeltaLevel receives
// the level offset (+1 subgrid, 0 sibling, -1 parent/coarser), and DeleteMe is
// set when the ray leaves a non-periodic domain. Relies on SubgridMarker for
// host-side neighbor lookup and wraps ray.source_pos for periodic boundaries.
int grid::FindPhotonNewGrid(int cindex, FLOAT *r, const FLOAT *u, int *g, PhotonRaySlot &ray,
                            grid *&MoveToGrid, int &DeltaLevel, const Real *DomainWidth,
                            int &DeleteMe, grid *ParentGrid) {
  /* Apply a boundary-only nudge along the ray direction so the ray
     lands cleanly inside the neighbor patch without accumulating interior drift. */
  const FLOAT dx0 = static_cast<FLOAT>(CellWidth[0][0]);
  const FLOAT eps_probe = enzo::max(enzo::coord_epsilon, enzo_rt::ProbeFrac() * dx0);
  const FLOAT s0[3] = {ray.SourcePositionX, ray.SourcePositionY, ray.SourcePositionZ};
  const FLOAT inv_dx[3] = {FLOAT(1.0) / CellWidth[0][0], FLOAT(1.0) / CellWidth[1][0],
                           FLOAT(1.0) / CellWidth[2][0]};

  ray.Radius += eps_probe;
  for (int dim = 0; dim < MAX_DIMENSION; dim++)
    r[dim] = s0[dim] + ray.Radius * u[dim];

  const bool in_ghost =
      enzo_rt::LocateGridCell(r, GridLeftEdge, inv_dx, GridStartIndex, GridDimension, g);
  const bool InsideDomain = enzo_rt::PointInsideDomain(r, DomainLeftEdge, DomainRightEdge);

  if (!in_ghost) {
    if (!InsideDomain && !ApplyOutsideDomainBoundary(r, DomainWidth, ray, MoveToGrid, DeleteMe)) {
      return SUCCESS;
    }
    MoveToGrid = ParentGrid;
    DeltaLevel = -1;
    if (MoveToGrid == NULL)
      DeleteMe = TRUE;
    return SUCCESS;
  }

  cindex = GRIDINDEX_NOGHOST(g[0], g[1], g[2]);
  const int RayInsideGrid = this->PointInGridNB(r);
  MoveToGrid = SubgridMarker[cindex];

  if (RayInsideGrid) {
    DeltaLevel = +1;
    return SUCCESS;
  }

  if (ParentGrid == NULL) {
    /* Root grid */
    DeltaLevel = 0;
  } else {
    /* Subgrid */
    if (MoveToGrid == ParentGrid) {
      DeltaLevel = -1;
    } else if (MoveToGrid != NULL) {
      int Refinement = enzo::nint(MoveToGrid->CellWidth[0][0] / CellWidth[0][0]);
      DeltaLevel = 0;
      while (Refinement > 1) {
        Refinement /= RefineBy;
        DeltaLevel--;
      }
    } else if (RadiativeTransferPeriodicBoundary == FALSE) {
      DeleteMe = TRUE;
    }
  }

  if (!InsideDomain) {
    ApplyOutsideDomainBoundary(r, DomainWidth, ray, MoveToGrid, DeleteMe);
  }

  return SUCCESS;
}
