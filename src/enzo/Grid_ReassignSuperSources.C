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

Eint FindSuperSourceByPosition(const FLOAT SourcePosition[MAX_DIMENSION], FLOAT Radius,
                               std::int32_t &OutLeafID);

Eint grid::ReassignSuperSources(void) {
  if (MyProcessorNumber != ProcessorNumber)
    return SUCCESS;

  if (PhotonPackages.empty())
    return SUCCESS;

  enzo_rt::SuperSourceTable old_tbl;
  enzo_rt::SuperSourceTable new_tbl;
  old_tbl.Build(OldSourceClusteringTree);
  new_tbl.Build(SourceClusteringTree);

  PhotonSoAView v = PhotonPackages.view();
  const std::size_t n = PhotonPackages.size();

  for (std::size_t i = 0; i < n; i++) {
    const std::int32_t old_id = v.SuperSourceID[i];
    if (old_id < 0)
      continue;

    bool outside = false;
    bool found_new = new_tbl.Valid(old_id);
    if (found_new && old_tbl.Valid(old_id)) {
      const Real dx0 = static_cast<Real>(new_tbl.PosX[old_id] - old_tbl.PosX[old_id]);
      const Real dx1 = static_cast<Real>(new_tbl.PosY[old_id] - old_tbl.PosY[old_id]);
      const Real dx2 = static_cast<Real>(new_tbl.PosZ[old_id] - old_tbl.PosZ[old_id]);
      const Real r2 = dx0 * dx0 + dx1 * dx1 + dx2 * dx2;
      const Real cr = new_tbl.ClusteringRadius[old_id];
      outside = (r2 > cr * cr);
    }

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
