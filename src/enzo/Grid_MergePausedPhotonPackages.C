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
#include <algorithm>
#include <numeric>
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

Eint grid::MergePausedPhotonPackages(const enzo_rt::SuperSourceTable *ss_table_in) {
  const std::size_t nphotons = PausedPhotonPackages.size();
  if (nphotons == 0)
    return 0;

  enzo_rt::SuperSourceTable local_ss;
  const enzo_rt::SuperSourceTable *ss_tbl = ss_table_in;
  if (ss_tbl == nullptr) {
    local_ss.Build(SourceClusteringTree);
    ss_tbl = &local_ss;
  }

  const PhotonSoAConstView pv = PausedPhotonPackages.const_view();
  std::vector<std::int32_t> perm(nphotons);
  std::iota(perm.begin(), perm.end(), std::int32_t(0));

  std::sort(perm.begin(), perm.end(), [&](std::int32_t a, std::int32_t b) {
    if (pv.SuperSourceID[a] != pv.SuperSourceID[b])
      return pv.SuperSourceID[a] < pv.SuperSourceID[b];
    if (pv.level[a] != pv.level[b])
      return pv.level[a] < pv.level[b];
    if (pv.ipix[a] != pv.ipix[b])
      return pv.ipix[a] < pv.ipix[b];
    return pv.Type[a] < pv.Type[b];
  });

  Eint merges = 0;
  PhotonRaySlot cur;
  bool has_cur = false;
  std::int32_t prev_ss = -2;
  std::int32_t prev_lvl = -1;
  std::int64_t prev_ipix = -1;
  std::int32_t prev_type = -1;

  for (std::size_t i = 0; i < nphotons; i++) {
    const std::size_t idx = static_cast<std::size_t>(perm[i]);
    const std::int32_t ssid = pv.SuperSourceID[idx];
    const std::int32_t lvl = pv.level[idx];
    const std::int64_t pix = pv.ipix[idx];
    const std::int32_t typ = pv.Type[idx];

    const bool match = has_cur && (ssid == prev_ss) && (lvl == prev_lvl) && (pix == prev_ipix) &&
                       (typ == prev_type);

    if (match) {
      const Real weight = pv.Photons[idx];
      cur.Photons += weight;
      cur.EmissionTimeInterval += pv.EmissionTimeInterval[idx] * weight;
      cur.ColumnDensity += pv.ColumnDensity[idx] * weight;
    } else {
      if (has_cur) {
        if (cur.Photons > Real(0.0)) {
          cur.EmissionTimeInterval /= cur.Photons;
          cur.ColumnDensity /= cur.Photons;
        }
        PhotonPackages.append(cur);
      }

      cur.load(pv, idx);
      const Real weight = cur.Photons;
      cur.EmissionTimeInterval *= weight;
      cur.ColumnDensity *= weight;
      cur.SourcePositionDiff = Real(0.0);
      cur.SuperSourceID = ss_tbl->Valid(ssid) ? ss_tbl->ParentID[ssid] : -1;
      cur.GridFlatID = -1;

      prev_ss = ssid;
      prev_lvl = lvl;
      prev_ipix = pix;
      prev_type = typ;
      has_cur = true;
      merges++;
    }
  }

  if (has_cur) {
    if (cur.Photons > Real(0.0)) {
      cur.EmissionTimeInterval /= cur.Photons;
      cur.ColumnDensity /= cur.Photons;
    }
    PhotonPackages.append(cur);
  }

  PausedPhotonPackages.clear();
  NumberOfPhotonPackages = static_cast<Eint>(PhotonPackages.size() + FinishedPhotonPackages.size());

  return merges;
}
