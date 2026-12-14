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

Eint grid::PhotonPeriodicBoundary(Eint &cindex, FLOAT *r, Eint *g, FLOAT *s, PhotonRaySlot &ray,
                                  grid *&MoveToGrid, const Real *DomainWidth, Eint &DeleteMe) {
  bool InsideDomain = true;
  for (Eint dim = 0; dim < MAX_DIMENSION; dim++)
    InsideDomain &= (r[dim] >= DomainLeftEdge[dim] && r[dim] <= DomainRightEdge[dim]);

  if (InsideDomain)
    return TRUE;

  if (!RadiativeTransferPeriodicBoundary) {
    ray.Photons = Real(-1.0);
    MoveToGrid = NULL;
    DeleteMe = TRUE;
    return FALSE;
  }

  if (r[0] < DomainLeftEdge[0]) {
    ray.SourcePositionX += DomainWidth[0];
    r[0] += DomainWidth[0];
    s[0] += DomainWidth[0];
    g[0] += GridEndIndex[0] - GridStartIndex[0] + 1;
  } else if (r[0] > DomainRightEdge[0]) {
    ray.SourcePositionX -= DomainWidth[0];
    r[0] -= DomainWidth[0];
    s[0] -= DomainWidth[0];
    g[0] -= GridEndIndex[0] - GridStartIndex[0] + 1;
  }

  if (r[1] < DomainLeftEdge[1]) {
    ray.SourcePositionY += DomainWidth[1];
    r[1] += DomainWidth[1];
    s[1] += DomainWidth[1];
    g[1] += GridEndIndex[1] - GridStartIndex[1] + 1;
  } else if (r[1] > DomainRightEdge[1]) {
    ray.SourcePositionY -= DomainWidth[1];
    r[1] -= DomainWidth[1];
    s[1] -= DomainWidth[1];
    g[1] -= GridEndIndex[1] - GridStartIndex[1] + 1;
  }

  if (r[2] < DomainLeftEdge[2]) {
    ray.SourcePositionZ += DomainWidth[2];
    r[2] += DomainWidth[2];
    s[2] += DomainWidth[2];
    g[2] += GridEndIndex[2] - GridStartIndex[2] + 1;
  } else if (r[2] > DomainRightEdge[2]) {
    ray.SourcePositionZ -= DomainWidth[2];
    r[2] -= DomainWidth[2];
    s[2] -= DomainWidth[2];
    g[2] -= GridEndIndex[2] - GridStartIndex[2] + 1;
  }

  cindex = GRIDINDEX_NOGHOST(g[0], g[1], g[2]);
  MoveToGrid = SubgridMarker[cindex];

  return TRUE;
}
