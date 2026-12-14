#define DEBUG 0
/***********************************************************************
/
/  GRID CLASS (CHECKS IF PHOTON HAS LEFT THE GRID)
/
/  written by: John Wise
/  date:       October, 2009
/  modified1:  December, 2026 (PhotonRaySlot + Pasta boundary-only probe)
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

Eint grid::FindPhotonNewGrid(Eint cindex, FLOAT *r, const FLOAT *u, Eint *g, PhotonRaySlot &ray,
                             grid *&MoveToGrid, Eint &DeltaLevel, const Real *DomainWidth,
                             Eint &DeleteMe, grid *ParentGrid) {
  Eint Refinement;
  Eint dim, RayInsideGrid;
  bool InsideDomain;

  /* Apply Pasta-style boundary-only nudge along the ray direction so the ray
     lands cleanly inside the neighbor patch without accumulating interior drift. */
  const FLOAT dx0 = static_cast<FLOAT>(CellWidth[0][0]);
  const FLOAT eps_probe = enzo::max(enzo::coord_epsilon, enzo_rt::ProbeFrac() * dx0);
  const FLOAT s0[3] = {ray.SourcePositionX, ray.SourcePositionY, ray.SourcePositionZ};

  ray.Radius += eps_probe;
  bool out_of_ghost = false;
  for (dim = 0; dim < MAX_DIMENSION; dim++) {
    r[dim] = s0[dim] + ray.Radius * u[dim];
    g[dim] = GridStartIndex[dim] +
             static_cast<Eint>(std::floor((r[dim] - GridLeftEdge[dim]) / CellWidth[dim][0]));
    if (g[dim] < 0 || g[dim] >= GridDimension[dim])
      out_of_ghost = true;
  }

  for (dim = 0, InsideDomain = true; dim < MAX_DIMENSION; dim++)
    InsideDomain &= (r[dim] >= DomainLeftEdge[dim] && r[dim] <= DomainRightEdge[dim]);

  if (out_of_ghost) {
    if (!InsideDomain) {
      if (RadiativeTransferPeriodicBoundary) {
        if (r[0] < DomainLeftEdge[0])
          ray.SourcePositionX += DomainWidth[0];
        else if (r[0] > DomainRightEdge[0])
          ray.SourcePositionX -= DomainWidth[0];
        if (r[1] < DomainLeftEdge[1])
          ray.SourcePositionY += DomainWidth[1];
        else if (r[1] > DomainRightEdge[1])
          ray.SourcePositionY -= DomainWidth[1];
        if (r[2] < DomainLeftEdge[2])
          ray.SourcePositionZ += DomainWidth[2];
        else if (r[2] > DomainRightEdge[2])
          ray.SourcePositionZ -= DomainWidth[2];
      } else {
        MoveToGrid = NULL;
        DeleteMe = TRUE;
        return SUCCESS;
      }
    }
    MoveToGrid = ParentGrid;
    DeltaLevel = -1;
    if (MoveToGrid == NULL)
      DeleteMe = TRUE;
    return SUCCESS;
  }

  cindex = GRIDINDEX_NOGHOST(g[0], g[1], g[2]);
  RayInsideGrid = this->PointInGridNB(r);
  MoveToGrid = SubgridMarker[cindex];

  /***** Root grids *****/

  if (ParentGrid == NULL) {
    if (RayInsideGrid) {
      DeltaLevel = +1;
    } else {
      DeltaLevel = 0;
      if (!InsideDomain) {
        if (RadiativeTransferPeriodicBoundary) {
          if (r[0] < DomainLeftEdge[0])
            ray.SourcePositionX += DomainWidth[0];
          else if (r[0] > DomainRightEdge[0])
            ray.SourcePositionX -= DomainWidth[0];
          if (r[1] < DomainLeftEdge[1])
            ray.SourcePositionY += DomainWidth[1];
          else if (r[1] > DomainRightEdge[1])
            ray.SourcePositionY -= DomainWidth[1];
          if (r[2] < DomainLeftEdge[2])
            ray.SourcePositionZ += DomainWidth[2];
          else if (r[2] > DomainRightEdge[2])
            ray.SourcePositionZ -= DomainWidth[2];
        } else {
          MoveToGrid = NULL;
          DeleteMe = TRUE;
        }
      }
    }
  }

  /***** Subgrids *****/

  else {
    if (RayInsideGrid) {
      DeltaLevel = +1;
    } else {
      if (MoveToGrid == ParentGrid) {
        DeltaLevel = -1;
      } else if (MoveToGrid != NULL) {
        Refinement = enzo::nint(MoveToGrid->CellWidth[0][0] / CellWidth[0][0]);
        DeltaLevel = 0;
        while (Refinement > 1) {
          Refinement /= RefineBy;
          DeltaLevel--;
        }
      } else if (RadiativeTransferPeriodicBoundary == FALSE) {
        DeleteMe = TRUE;
      }

      if (!InsideDomain) {
        if (RadiativeTransferPeriodicBoundary) {
          if (r[0] < DomainLeftEdge[0])
            ray.SourcePositionX += DomainWidth[0];
          else if (r[0] > DomainRightEdge[0])
            ray.SourcePositionX -= DomainWidth[0];
          if (r[1] < DomainLeftEdge[1])
            ray.SourcePositionY += DomainWidth[1];
          else if (r[1] > DomainRightEdge[1])
            ray.SourcePositionY -= DomainWidth[1];
          if (r[2] < DomainLeftEdge[2])
            ray.SourcePositionZ += DomainWidth[2];
          else if (r[2] > DomainRightEdge[2])
            ray.SourcePositionZ -= DomainWidth[2];
        } else {
          MoveToGrid = NULL;
          DeleteMe = TRUE;
        }
      }
    }
  }

  return SUCCESS;
}
