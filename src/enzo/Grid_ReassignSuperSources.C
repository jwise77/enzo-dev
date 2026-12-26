#include <stdlib.h>
#include <stdio.h>
#include <math.h>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "PhotonPackage.h"
#include "RadiativeTransferRayTables.h"
#include "Hierarchy.h"
#include "TopGridData.h"
#include "LevelHierarchy.h"
#include "rt/SuperSourceBuilder.h"

int FindSuperSourceByPosition(const FLOAT SourcePosition[MAX_DIMENSION], FLOAT Radius,
                              std::int32_t &OutLeafID);

// Refresh SuperSourceID on active PhotonPackages after rebuilding the source-clustering tree.
//
// Inputs/Outputs:
//   Reads OldSourceClusteringTree/SourceClusteringTree (reusing SuperSourceManager cached
//   tables when pointer-owned) and PhotonPackages SoA positions/radii (code length); updates
//   SuperSourceID in place via FindSuperSourceByPosition when displaced or missing.
// Preconditions: owner rank only (MyProcessorNumber == ProcessorNumber), host-resident SoA.
int grid::ReassignSuperSources(void) {
  if (MyProcessorNumber != ProcessorNumber)
    return SUCCESS;

  if (PhotonPackages.empty())
    return SUCCESS;

  // Reuse SuperSourceManager's cached flat tables when tree pointers match; else build locally.
  enzo_rt::SuperSourceTable local_old_tbl;
  enzo_rt::SuperSourceTable local_new_tbl;
  auto &ss_mgr = enzo::rt::SuperSourceManager::instance();
  const enzo_rt::SuperSourceTable *old_ptr = nullptr;
  const enzo_rt::SuperSourceTable *new_ptr = nullptr;
  if (OldSourceClusteringTree != NULL && ss_mgr.OwnsTreePointer(OldSourceClusteringTree)) {
    old_ptr = &ss_mgr.previous_table();
  } else {
    local_old_tbl.Build(OldSourceClusteringTree);
    old_ptr = &local_old_tbl;
  }
  if (SourceClusteringTree != NULL && ss_mgr.valid() &&
      ss_mgr.OwnsTreePointer(SourceClusteringTree)) {
    new_ptr = &ss_mgr.current_table();
  } else {
    local_new_tbl.Build(SourceClusteringTree);
    new_ptr = &local_new_tbl;
  }
  const enzo_rt::SuperSourceTable &old_tbl = *old_ptr;
  const enzo_rt::SuperSourceTable &new_tbl = *new_ptr;

  PhotonSoAView v = PhotonPackages.view();
  const std::size_t n = PhotonPackages.size();

  // Compare old vs. new super-source positions with optional periodic minimum-image wrapping.
  for (std::size_t i = 0; i < n; i++) {
    const std::int32_t old_id = v.SuperSourceID[i];
    if (old_id < 0)
      continue;

    bool outside = false;
    bool found_new = new_tbl.Valid(old_id);
    if (found_new && old_tbl.Valid(old_id)) {
      FLOAT dx0 = new_tbl.PosX[old_id] - old_tbl.PosX[old_id];
      FLOAT dx1 = new_tbl.PosY[old_id] - old_tbl.PosY[old_id];
      FLOAT dx2 = new_tbl.PosZ[old_id] - old_tbl.PosZ[old_id];
      if (RadiativeTransferPeriodicBoundary) {
        auto wrap = [](FLOAT d, int dim) -> FLOAT {
          const FLOAT width = DomainRightEdge[dim] - DomainLeftEdge[dim];
          if (d > FLOAT(0.5) * width)
            return d - width;
          if (d < FLOAT(-0.5) * width)
            return d + width;
          return d;
        };
        dx0 = wrap(dx0, 0);
        dx1 = wrap(dx1, 1);
        dx2 = wrap(dx2, 2);
      }
      const Real r2 = static_cast<Real>(dx0 * dx0 + dx1 * dx1 + dx2 * dx2);
      const Real cr = new_tbl.ClusteringRadius[old_id];
      outside = (r2 > cr * cr);
    }

    // Re-locate leaf super-source by ray origin and radius if displaced outside or missing.
    if (outside || !found_new) {
      FLOAT spos[MAX_DIMENSION] = {v.SourcePositionX[i], v.SourcePositionY[i],
                                   v.SourcePositionZ[i]};
      std::int32_t new_id = -1;
      if (FindSuperSourceByPosition(spos, v.Radius[i], new_id) == FAIL) {
        ENZO_FAIL("Error in FindSuperSourceByPosition.\n");
      }
      v.SuperSourceID[i] = new_id;
    }
  }

  return SUCCESS;
}
