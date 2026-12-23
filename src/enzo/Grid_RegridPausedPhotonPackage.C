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

namespace {

inline void EvalCanonicalPausedPixel(const enzo_rt::HealpixRayTable &ray_table,
                                     const FLOAT ss_pos[3], FLOAT length, double length2,
                                     const double vec[3], Real dx_val, std::int32_t &out_lvl,
                                     std::int64_t &out_ipix, enzo_rt::RayDirData &out_rd,
                                     FLOAT out_pos[3]) noexcept {
  const double ln2_inv = 1.0 / std::log(2.0);
  int new_lvl = 0;
  if (length2 > 0.0 && dx_val > Real(0)) {
    const double dx2_inv = 1.0 / (static_cast<double>(dx_val) * static_cast<double>(dx_val));
    new_lvl = static_cast<int>(0.5 * ln2_inv * std::log((3.0 / pi) * length2 * dx2_inv));
    new_lvl = enzo::min(enzo::max(new_lvl, 0), static_cast<int>(enzo_rt::kMaxHealpixLevel));
  }
  out_lvl = static_cast<std::int32_t>(new_lvl);
  out_ipix = enzo_rt::Vec2PixNest64Inline(enzo_rt::HealpixNside(out_lvl), vec[0], vec[1], vec[2]);
  ray_table.GetRayDir(out_lvl, out_ipix, out_rd);
  out_pos[0] = ss_pos[0] + out_rd.u[0] * length;
  out_pos[1] = ss_pos[1] + out_rd.u[1] * length;
  out_pos[2] = ss_pos[2] + out_rd.u[2] * length;
}

}  // namespace

int grid::RegridPausedPhotonPackage(PhotonRaySlot &ray, const enzo_rt::SuperSourceTable &ss_table,
                                    grid *ParentGrid, grid **MoveToGrid, int &DeltaLevel,
                                    int &DeleteMe, const Real *DomainWidth, const Real LightSpeed) {
  if (!ss_table.Valid(ray.SuperSourceID)) {
    return FAIL;
  }

  *MoveToGrid = this;
  DeltaLevel = 0;
  DeleteMe = FALSE;

  auto resolve_grid_dx0 = [](const grid *gp) noexcept -> Real {
    if (gp == NULL) {
      return Real(0);
    }
    if (gp->CellWidth[0] != NULL && gp->CellWidth[0][0] > Real(0)) {
      return static_cast<Real>(gp->CellWidth[0][0]);
    }
    const int nx = enzo::max(1, gp->GridEndIndex[0] - gp->GridStartIndex[0] + 1);
    return static_cast<Real>((gp->GridRightEdge[0] - gp->GridLeftEdge[0]) / static_cast<FLOAT>(nx));
  };

  const std::int32_t sid = ray.SuperSourceID;
  const Real cur_dx0 = resolve_grid_dx0(this);
  const Real dx_inv = (cur_dx0 > Real(0)) ? (Real(1.0) / cur_dx0) : Real(1.0);

  const enzo_rt::HealpixRayTable &ray_table = enzo_rt::HealpixRayTable::Instance();
  enzo_rt::RayDirData orig_rd;
  ray_table.GetRayDir(ray.level, ray.ipix, orig_rd);

  FLOAT ss_pos[3] = {ss_table.PosX[sid], ss_table.PosY[sid], ss_table.PosZ[sid]};
  double vec[3];
  vec[0] = static_cast<double>(ray.SourcePositionX + ray.Radius * orig_rd.dir_vec[0]) -
           static_cast<double>(ss_pos[0]);
  vec[1] = static_cast<double>(ray.SourcePositionY + ray.Radius * orig_rd.dir_vec[1]) -
           static_cast<double>(ss_pos[1]);
  vec[2] = static_cast<double>(ray.SourcePositionZ + ray.Radius * orig_rd.dir_vec[2]) -
           static_cast<double>(ss_pos[2]);

  const double length2 = vec[0] * vec[0] + vec[1] * vec[1] + vec[2] * vec[2];
  const double length_d = std::sqrt(length2);
  const double length_inv = (length_d > 0.0) ? (1.0 / length_d) : 0.0;
  vec[0] *= length_inv;
  vec[1] *= length_inv;
  vec[2] *= length_inv;

  const FLOAT length = static_cast<FLOAT>(length_d);
  ray.Radius = length;
  ray.CurrentTime = PhotonTime + length / LightSpeed;
  ray.SourcePositionDiff = Real(0.0);

  std::int32_t lvl0 = 0;
  std::int64_t ipix0 = 0;
  enzo_rt::RayDirData new_rd;
  FLOAT new_pos[3];
  EvalCanonicalPausedPixel(ray_table, ss_pos, length, length2, vec, cur_dx0, lvl0, ipix0, new_rd,
                           new_pos);

  if (!enzo_rt::PointInsideDomain(new_pos, DomainLeftEdge, DomainRightEdge)) {
    if (RadiativeTransferPeriodicBoundary != TRUE) {
      *MoveToGrid = NULL;
      DeleteMe = TRUE;
      return SUCCESS;
    }
    for (int dim = 0; dim < GridRank; dim++) {
      const FLOAT delta = enzo_rt::PeriodicDomainWrapDelta(new_pos[dim], DomainLeftEdge[dim],
                                                           DomainRightEdge[dim], DomainWidth[dim]);
      new_pos[dim] += delta;
      ss_pos[dim] += delta;
    }
  }

  ray.SourcePositionX = ss_pos[0];
  ray.SourcePositionY = ss_pos[1];
  ray.SourcePositionZ = ss_pos[2];
  ray.level = lvl0;
  ray.ipix = ipix0;

  const FLOAT inv_dx_vec[3] = {static_cast<FLOAT>(dx_inv), static_cast<FLOAT>(dx_inv),
                               static_cast<FLOAT>(dx_inv)};
  int int_pos[3] = {0, 0, 0};
  const bool in_ghost = enzo_rt::LocateGridCell(new_pos, this->GridLeftEdge, inv_dx_vec,
                                                GridStartIndex, GridDimension, int_pos);
  const bool in_act =
      in_ghost && (int_pos[0] >= GridStartIndex[0] && int_pos[0] <= GridEndIndex[0] &&
                   int_pos[1] >= GridStartIndex[1] && int_pos[1] <= GridEndIndex[1] &&
                   int_pos[2] >= GridStartIndex[2] && int_pos[2] <= GridEndIndex[2]);

  grid *dst_grid = NULL;
  if (in_ghost && SubgridMarker != NULL) {
    const int index = GRIDINDEX_NOGHOST(int_pos[0], int_pos[1], int_pos[2]);
    grid *mf = SubgridMarker[index];
    if (in_act) {
      if (mf != NULL) {
        dst_grid = mf;
      } else if (ParentGrid != NULL) {
        dst_grid = ParentGrid;
      } else {
        *MoveToGrid = NULL;
        DeleteMe = TRUE;
        return SUCCESS;
      }
    } else {
      // Ghost-zone direct SubgridMarker lookup: routes sibling crossings in O(1) without
      // demoting to ParentGrid or mutating Radius!
      if (mf != NULL && (mf != this || ParentGrid == NULL)) {
        dst_grid = mf;
      } else if (ParentGrid != NULL) {
        dst_grid = ParentGrid;
      } else {
        *MoveToGrid = NULL;
        DeleteMe = TRUE;
        return SUCCESS;
      }
    }
  } else {
    if (ParentGrid != NULL) {
      dst_grid = ParentGrid;
    } else if (RadiativeTransferPeriodicBoundary == TRUE && SubgridMarker != NULL) {
      dst_grid = this;
    } else {
      *MoveToGrid = NULL;
      DeleteMe = TRUE;
      return SUCCESS;
    }
  }

  // Canonicalize `(ray.level, ray.ipix)` using the destination grid's cell width `dst_dx0` so
  // rays hitting a PauseRadius sphere from opposite sides of a coarse-fine seam share identical
  // merge keys.
  if (dst_grid != NULL && dst_grid != this) {
    const Real dst_dx0 = resolve_grid_dx0(dst_grid);
    if (dst_dx0 > Real(0) && enzo::abs(dst_dx0 - cur_dx0) > Real(1.0e-6) * cur_dx0) {
      std::int32_t cand_lvl = 0;
      std::int64_t cand_ipix = 0;
      enzo_rt::RayDirData cand_rd;
      FLOAT cand_pos[3];
      EvalCanonicalPausedPixel(ray_table, ss_pos, length, length2, vec, dst_dx0, cand_lvl,
                               cand_ipix, cand_rd, cand_pos);
      bool revert_to_cur = false;
      if (dst_dx0 > cur_dx0 && SubgridMarker != NULL) {
        int c_pos[3] = {0, 0, 0};
        if (enzo_rt::LocateGridCell(cand_pos, this->GridLeftEdge, inv_dx_vec, GridStartIndex,
                                    GridDimension, c_pos) &&
            c_pos[0] >= GridStartIndex[0] && c_pos[0] <= GridEndIndex[0] &&
            c_pos[1] >= GridStartIndex[1] && c_pos[1] <= GridEndIndex[1] &&
            c_pos[2] >= GridStartIndex[2] && c_pos[2] <= GridEndIndex[2]) {
          const int cidx = GRIDINDEX_NOGHOST(c_pos[0], c_pos[1], c_pos[2]);
          if (SubgridMarker[cidx] == this) {
            revert_to_cur = true;
          }
        }
      }
      if (revert_to_cur) {
        dst_grid = this;
      } else {
        ray.level = cand_lvl;
        ray.ipix = cand_ipix;
      }
    }
  }

  *MoveToGrid = dst_grid;
  if (dst_grid == NULL) {
    DeleteMe = TRUE;
    return SUCCESS;
  }
  if (dst_grid == this) {
    DeltaLevel = 0;
  } else {
    const Real dst_dx0 = resolve_grid_dx0(dst_grid);
    if (dst_dx0 < cur_dx0 * Real(0.99)) {
      DeltaLevel = +1;
    } else if (dst_dx0 > cur_dx0 * Real(1.01)) {
      DeltaLevel = -1;
    } else {
      DeltaLevel = 0;
    }
  }

  return SUCCESS;
}
