#define DEBUG 0
/***********************************************************************
/
/  GRID CLASS (RE-GRID PAUSED PHOTON PACKAGE AND MOVE TO OTHER GRID
/              IF NECESSARY)
/
/  written by: John Wise
/  date:       May, 2011
/  modified1:  December, 2026 (SoA PhotonRaySlot + flat SuperSourceTable)
/
************************************************************************/
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <algorithm>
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
#include "RadiativeTransferHealpixRoutines64.h"

Eint grid::RegridPausedPhotonPackage(PhotonRaySlot &ray, const enzo_rt::SuperSourceTable &ss_table,
                                     grid *ParentGrid, grid **MoveToGrid, Eint &DeltaLevel,
                                     Eint &DeleteMe, const Real *DomainWidth,
                                     const Real LightSpeed) {
  if (!ss_table.Valid(ray.SuperSourceID)) {
    return FAIL;
  }

  const std::int32_t sid = ray.SuperSourceID;
  const Real dx_inv = Real(1.0) / this->CellWidth[0][0];
  const Real dx2_inv = dx_inv * dx_inv;
  const double ln2_inv = 1.0 / std::log(2.0);

  const enzo_rt::HealpixRayTable &ray_table = enzo_rt::HealpixRayTable::Instance();
  enzo_rt::RayDirData orig_rd;
  ray_table.GetRayDir(ray.level, ray.ipix, orig_rd);

  const FLOAT ss_pos[3] = {ss_table.PosX[sid], ss_table.PosY[sid], ss_table.PosZ[sid]};
  double vec[3];
  vec[0] = (ray.SourcePositionX + ray.Radius * orig_rd.dir_vec[0]) - ss_pos[0];
  vec[1] = (ray.SourcePositionY + ray.Radius * orig_rd.dir_vec[1]) - ss_pos[1];
  vec[2] = (ray.SourcePositionZ + ray.Radius * orig_rd.dir_vec[2]) - ss_pos[2];

  ray.SourcePositionX = ss_pos[0];
  ray.SourcePositionY = ss_pos[1];
  ray.SourcePositionZ = ss_pos[2];
  ray.SourcePositionDiff = Real(0.0);

  const FLOAT length2 = vec[0] * vec[0] + vec[1] * vec[1] + vec[2] * vec[2];
  const FLOAT length = std::sqrt(length2);
  const double length_inv = (length > FLOAT(0.0)) ? (1.0 / static_cast<double>(length)) : 0.0;
  vec[0] *= length_inv;
  vec[1] *= length_inv;
  vec[2] *= length_inv;

  ray.Radius = length;
  Eint new_lvl = static_cast<Eint>(
      0.5 * ln2_inv * std::log((3.0 / pi) * static_cast<double>(length * length * dx2_inv)));
  new_lvl = enzo::min(enzo::max(new_lvl, Eint(0)), static_cast<Eint>(enzo_rt::kMaxHealpixLevel));
  ray.level = static_cast<std::int32_t>(new_lvl);

  ray.CurrentTime = PhotonTime + length / LightSpeed;

  int64_t new_ipix = 0;
  vec2pix_nest64(static_cast<int64_t>(enzo_rt::HealpixNside(ray.level)), vec, &new_ipix);
  ray.ipix = static_cast<std::int64_t>(new_ipix);

  enzo_rt::RayDirData new_rd;
  ray_table.GetRayDir(ray.level, ray.ipix, new_rd);

  FLOAT new_pos[3] = {ray.SourcePositionX + new_rd.u[0] * ray.Radius,
                      ray.SourcePositionY + new_rd.u[1] * ray.Radius,
                      ray.SourcePositionZ + new_rd.u[2] * ray.Radius};
  const FLOAT inv_dx_vec[3] = {dx_inv, dx_inv, dx_inv};
  Eint int_pos[3];
  if (!enzo_rt::LocateGridCell(new_pos, this->GridLeftEdge, inv_dx_vec, GridStartIndex,
                               GridDimension, int_pos)) {
    if (RadiativeTransferPeriodicBoundary == TRUE) {
      bool wrapped = false;
      for (Eint dim = 0; dim < GridRank; dim++) {
        const FLOAT width = DomainRightEdge[dim] - DomainLeftEdge[dim];
        const FLOAT delta = enzo_rt::PeriodicDomainWrapDelta(new_pos[dim], DomainLeftEdge[dim],
                                                             DomainRightEdge[dim], width);
        if (delta != FLOAT(0.0)) {
          new_pos[dim] += delta;
          if (dim == 0)
            ray.SourcePositionX += delta;
          else if (dim == 1)
            ray.SourcePositionY += delta;
          else
            ray.SourcePositionZ += delta;
          wrapped = true;
        }
      }
      if (wrapped && enzo_rt::LocateGridCell(new_pos, this->GridLeftEdge, inv_dx_vec,
                                             GridStartIndex, GridDimension, int_pos)) {
        DeltaLevel = 0;
        *MoveToGrid = this;
        return SUCCESS;
      }
    }
    DeltaLevel = -1;
    *MoveToGrid = ParentGrid;
    if (ParentGrid == NULL)
      DeleteMe = TRUE;
    return SUCCESS;
  }

  const Eint index = GRIDINDEX_NOGHOST(int_pos[0], int_pos[1], int_pos[2]);
  if (SubgridMarker[index] != this) {
    this->FindPhotonNewGrid(index, new_pos, new_rd.u, int_pos, ray, *MoveToGrid, DeltaLevel,
                            DomainWidth, DeleteMe, ParentGrid);
  }

  return SUCCESS;
}
