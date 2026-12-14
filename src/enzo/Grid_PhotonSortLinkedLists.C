/***********************************************************************
/
/  GRID CLASS (SORT PHOTON SOA BUFFERS)
/
/  written by: Stephen Skory
/  date:       June, 2011
/  modified1:  December, 2026 (Index-permuted PhotonPackageSoA sort)
/
************************************************************************/

#include <stdlib.h>
#include <stdio.h>
#include <algorithm>
#include <numeric>
#include <vector>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "PhotonPackage.h"

namespace {

void SortPhotonSoAInPlace(PhotonPackageSoA &soa) {
  const std::size_t n = soa.size();
  if (n <= 1)
    return;

  const PhotonSoAConstView v = soa.const_view();
  std::vector<std::int32_t> perm(n);
  std::iota(perm.begin(), perm.end(), std::int32_t(0));
  std::sort(perm.begin(), perm.end(), [&](std::int32_t a, std::int32_t b) {
    if (v.SuperSourceID[a] != v.SuperSourceID[b])
      return v.SuperSourceID[a] < v.SuperSourceID[b];
    if (v.level[a] != v.level[b])
      return v.level[a] < v.level[b];
    if (v.ipix[a] != v.ipix[b])
      return v.ipix[a] < v.ipix[b];
    return v.Type[a] < v.Type[b];
  });

  PhotonPackageSoA sorted;
  sorted.resize_uninit(n);
  PhotonSoAView dst = sorted.view();
  for (std::size_t i = 0; i < n; i++) {
    PhotonRaySlot slot;
    slot.load(v, static_cast<std::size_t>(perm[i]));
    slot.store(dst, i);
  }
  soa.swap(sorted);
}

}  // namespace

Eint grid::PhotonSortLinkedLists(void) {
  if (MyProcessorNumber != ProcessorNumber)
    return SUCCESS;

  SortPhotonSoAInPlace(PhotonPackages);
  SortPhotonSoAInPlace(FinishedPhotonPackages);
  SortPhotonSoAInPlace(PausedPhotonPackages);

  return SUCCESS;
}
