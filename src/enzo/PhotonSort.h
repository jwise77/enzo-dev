/***********************************************************************
/
/  PHOTON SORT PERMUTATION DECLARATION
/
/  PURPOSE: Isolated declaration of BuildPhotonSortPermutation so
/           PhotonPackage.h avoids pulling <vector>, <algorithm>, <numeric>.
/
************************************************************************/

#ifndef ENZO_PHOTON_SORT_H_
#define ENZO_PHOTON_SORT_H_

#include <cstddef>
#include <cstdint>
#include <vector>

#include "PhotonPackage.h"

namespace enzo_rt {

void BuildPhotonSortPermutation(const PhotonSoAConstView &v, std::size_t n,
                                std::vector<std::int32_t> &perm);

}  // namespace enzo_rt

#endif  // ENZO_PHOTON_SORT_H_
