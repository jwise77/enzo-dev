#define DEBUG 0
/***********************************************************************
/
/  GRID CLASS (MERGE PAUSED PHOTON PACKAGES AND PUT BACK INTO MAIN SOA)
/
/  written by: John Wise
/  date:       September, 2008
/  modified1:  December, 2026 (Index-sorted in-place PhotonPackageSoA merge)
/
************************************************************************/
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <vector>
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
#include "rt/PausedRayMerger.h"
#include "rt/SuperSourceBuilder.h"

int grid::MergePausedPhotonPackages(const enzo_rt::SuperSourceTable *ss_table_in) {
  const std::size_t nphotons = PausedPhotonPackages.size();
  if (nphotons == 0)
    return 0;

  enzo_rt::SuperSourceTable local_ss;
  const enzo_rt::SuperSourceTable *ss_tbl = ss_table_in;
  if (ss_tbl == nullptr) {
    auto &ss_mgr = enzo::rt::SuperSourceManager::instance();
    if (SourceClusteringTree != NULL && ss_mgr.valid() &&
        ss_mgr.OwnsTreePointer(SourceClusteringTree)) {
      ss_tbl = &ss_mgr.current_table();
    } else {
      local_ss.Build(SourceClusteringTree);
      ss_tbl = &local_ss;
    }
  }

  thread_local enzo::rt::FlatMergeHashTable tls_merger;
  const int merges = tls_merger.MergePausedSoA(PausedPhotonPackages, PhotonPackages, *ss_tbl,
                                               /*clear_grid_flat_id=*/true);
  NumberOfPhotonPackages = static_cast<int>(PhotonPackages.size() + FinishedPhotonPackages.size());
  return merges;
}
