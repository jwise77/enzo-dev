/***********************************************************************
/
/  PHOTON PACKAGE ROUTINES (SOA IMPLEMENTATION)
/
/  written by: John Wise
/  date:       February, 2010
/  modified1:  December, 2026 (Pointer-free PhotonPackageSoA refactor)
/
/  PURPOSE: Out-of-line PhotonPackageSoA, sorting, lifecycle, and
/           diagnostic helpers for grid photon SoAs.
/
************************************************************************/
#include <algorithm>
#include <cstdlib>
#include <cstring>
#include <new>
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
#include "PhotonSort.h"

#include "PhotonPackageFields.def"

namespace {

constexpr std::size_t kPhotonSoAAlign = 64;

// Allocate `count` elements of T aligned to kPhotonSoAAlign (64 bytes) via
// posix_memalign. Returns nullptr when count == 0; throws std::bad_alloc on
// allocation failure.
template <typename T>
T *alloc_aligned(std::size_t count) {
  if (count == 0)
    return nullptr;
  void *ptr = nullptr;
  const std::size_t bytes = count * sizeof(T);
  if (posix_memalign(&ptr, kPhotonSoAAlign, bytes) != 0 || ptr == nullptr) {
    throw std::bad_alloc();
  }
  return static_cast<T *>(ptr);
}

// Reallocate a 64B-aligned buffer to `new_cap` elements, copying the first
// `old_size` live entries via memcpy, freeing the old allocation, and
// updating `ptr` in place.
template <typename T>
void realloc_aligned(T *&ptr, std::size_t old_size, std::size_t new_cap) {
  T *new_ptr = alloc_aligned<T>(new_cap);
  if (old_size > 0 && ptr != nullptr) {
    std::memcpy(new_ptr, ptr, old_size * sizeof(T));
  }
  std::free(ptr);
  ptr = new_ptr;
}

template <typename T>
void free_aligned(T *&ptr) noexcept {
  std::free(ptr);
  ptr = nullptr;
}

}  // namespace

PhotonPackageSoA::~PhotonPackageSoA() noexcept {
  free_arrays();
}

void PhotonPackageSoA::free_arrays() noexcept {
#define ENZO_PHOTON_FREE_FIELD(Type, Name, Default) free_aligned(Name);
  ENZO_PHOTON_SOA_FIELDS(ENZO_PHOTON_FREE_FIELD)
#undef ENZO_PHOTON_FREE_FIELD
  size_ = 0;
  capacity_ = 0;
}

// Ensure capacity for at least `min_cap` rays across every SoA array, growing
// geometrically (~1.5x + 16) and rounding up to a multiple of 8 elements so
// each array remains 64B-aligned with uniform capacity.
void PhotonPackageSoA::reserve(std::size_t min_cap) {
  if (min_cap <= capacity_)
    return;
  std::size_t new_cap = std::max(min_cap, capacity_ + (capacity_ >> 1) + 16);
  new_cap = (new_cap + 7u) & ~std::size_t(7u);
#define ENZO_PHOTON_REALLOC_FIELD(Type, Name, Default) realloc_aligned(Name, size_, new_cap);
  ENZO_PHOTON_SOA_FIELDS(ENZO_PHOTON_REALLOC_FIELD)
#undef ENZO_PHOTON_REALLOC_FIELD
  capacity_ = new_cap;
}

// Bulk-copy all `size_` live payload fields (excluding GridFlatID) into `dst`
// starting at offset `dst_off`. Caller guarantees `dst` has enough capacity.
void PhotonPackageSoA::copy_payload_into(const PhotonSoAView &dst,
                                         std::size_t dst_off) const noexcept {
  const std::size_t n = size_;
#define ENZO_PHOTON_COPY_PAYLOAD(Type, Name, Default) \
  std::memcpy(dst.Name + dst_off, Name, n * sizeof(Type));
  ENZO_PHOTON_SOA_PAYLOAD_FIELDS(ENZO_PHOTON_COPY_PAYLOAD)
#undef ENZO_PHOTON_COPY_PAYLOAD
}

// Reserve capacity and append every live ray from `src` onto `*this`,
// copying both payload fields and `src.GridFlatID` verbatim.
void PhotonPackageSoA::append_all(const PhotonPackageSoA &src) {
  const std::size_t n = src.size_;
  if (n == 0)
    return;
  const std::size_t dst_off = size_;
  reserve(dst_off + n);
  src.copy_payload_into(view(), dst_off);
  std::memcpy(GridFlatID + dst_off, src.GridFlatID, n * sizeof(std::int32_t));
  size_ = dst_off + n;
}

// Copy all live payload fields into `dst` at `dst_off` and fill the matching
// GridFlatID slice with `grid_flat_id`. Caller guarantees `dst` capacity.
void PhotonPackageSoA::copy_into_at(const PhotonSoAView &dst, std::size_t dst_off,
                                    std::int32_t grid_flat_id) const noexcept {
  const std::size_t n = size_;
  if (n == 0)
    return;
  copy_payload_into(dst, dst_off);
  std::fill_n(dst.GridFlatID + dst_off, n, grid_flat_id);
}

#undef ENZO_PHOTON_SOA_FIELDS
#undef ENZO_PHOTON_SOA_PAYLOAD_FIELDS

namespace enzo_rt {

void BuildPhotonSortPermutation(const PhotonSoAConstView &v, std::size_t n,
                                std::vector<std::int32_t> &perm) {
  perm.resize(n);
  std::iota(perm.begin(), perm.end(), std::int32_t(0));
  std::sort(perm.begin(), perm.end(),
            [&](std::int32_t a, std::int32_t b) { return PhotonOrderLess(v, a, b); });
}

// Reorder `soa` in place according to enzo_rt::PhotonOrderLess by sorting an
// index permutation, gathering into a temporary PhotonPackageSoA, and
// swapping buffers. Host-only; no-op when size <= 1.
void SortPhotonSoAInPlace(PhotonPackageSoA &soa) {
  const std::size_t n = soa.size();
  if (n <= 1)
    return;

  const PhotonSoAConstView v = soa.const_view();
  std::vector<std::int32_t> perm;
  BuildPhotonSortPermutation(v, n, perm);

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

}  // namespace enzo_rt

// Return total ray segments traced on this grid: sums BaryonField[RaySegNum]
// over the active interior (GridStartIndex..GridEndIndex) when RaySegNum >= 0,
// or returns RTRaySegmentsLastStep when RaySegNum < 0. Ensures host read-only
// baryon residency; returns 0 on non-owning MPI ranks.
Real grid::ReturnTotalNumberOfRaySegments(int RaySegNum) {
  if (MyProcessorNumber != ProcessorNumber) {
    return Real(0.0);
  }
  if (RaySegNum < 0) {
    return static_cast<Real>(RTRaySegmentsLastStep);
  }
  this->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
  Real result = 0.0;
  int i, j, k, index;
  for (k = GridStartIndex[2]; k <= GridEndIndex[2]; k++)
    for (j = GridStartIndex[1]; j <= GridEndIndex[1]; j++) {
      index = (k * GridDimension[1] + j) * GridDimension[0] + GridStartIndex[0];
      for (i = GridStartIndex[0]; i <= GridEndIndex[0]; i++, index++)
        result += BaryonField[RaySegNum][index];
    }  // loop over grid
  return result;
}

// Return the maximum HI photoionization rate kphHI (in code units) over the
// full GridDimension extent (including ghost zones) and output in `ncells`
// the count of cells with kphHI > 0. Calls RequireOnHost for read-only baryon
// access; returns 0 on non-owning MPI ranks or if RT field lookup fails.
Real grid::Max_kph(int &ncells) {
  if (MyProcessorNumber != ProcessorNumber)
    return 0;

  this->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);

  int i, dim, size = 1;
  Real max_kph = 0;

  ncells = 0;

  int kphHINum, gammaNum, kphHeINum, kphHeIINum, kdissH2INum, kphHMNum, kdissH2IINum;
  if (IdentifyRadiativeTransferFields(kphHINum, gammaNum, kphHeINum, kphHeIINum, kdissH2INum,
                                      kphHMNum, kdissH2IINum) == FAIL) {
    enzo::print(stdout, "Error in grid->IdentifyRadiativeTransferFields.\n");
    return 0;
  }

  for (dim = 0; dim < GridRank; dim++)
    size *= GridDimension[dim];
  for (i = 0; i < size; i++) {
    if (BaryonField[kphHINum][i] > 0)
      ncells++;
    max_kph = enzo::max(max_kph, BaryonField[kphHINum][i]);
  }

  return max_kph;
}

// Return the minimum strictly positive HI photoionization rate kphHI (code
// units) over the full GridDimension extent (including ghost zones) and write
// the count of positive cells to `ncells`. Returns 1e20 if no cell has
// kphHI > 0, or 0 on non-owning MPI ranks or RT field lookup failure. Expects
// BaryonField to already reside on host (does not call RequireOnHost).
Real grid::Min_kph(int &ncells) {
  if (MyProcessorNumber != ProcessorNumber)
    return 0;

  int i, dim, size = 1;
  Real min_kph = 1e20;

  ncells = 0;

  int kphHINum, gammaNum, kphHeINum, kphHeIINum, kdissH2INum, kphHMNum, kdissH2IINum;
  if (IdentifyRadiativeTransferFields(kphHINum, gammaNum, kphHeINum, kphHeIINum, kdissH2INum,
                                      kphHMNum, kdissH2IINum) == FAIL) {
    enzo::print(stdout, "Error in grid->IdentifyRadiativeTransferFields.\n");
    return 0;
  }

  for (dim = 0; dim < GridRank; dim++)
    size *= GridDimension[dim];
  for (i = 0; i < size; i++) {
    if (BaryonField[kphHINum][i] > 0) {
      ncells++;
      min_kph = enzo::min(min_kph, BaryonField[kphHINum][i]);
    }
  }

  return min_kph;
}

// Append all rays from FinishedPhotonPackages back into PhotonPackages, clear
// FinishedPhotonPackages, and sync NumberOfPhotonPackages to the new size.
int grid::MoveFinishedPhotonsBack(void) {
  if (!FinishedPhotonPackages.empty()) {
    PhotonPackages.append_all(FinishedPhotonPackages);
    FinishedPhotonPackages.clear();
  }
  NumberOfPhotonPackages = static_cast<int>(PhotonPackages.size());
  return SUCCESS;
}

int grid::CountPhotonNumber(void) {
  if (MyProcessorNumber != ProcessorNumber)
    return 0;
  return static_cast<int>(PhotonPackages.size());
}

// Verify on the owning MPI rank that active plus finished SoA ray counts equal
// NumberOfPhotonPackages. Prints diagnostic counts and returns FAIL on
// mismatch; returns SUCCESS immediately on non-owning ranks.
int grid::ErrorCheckPhotonNumber(int level) {
  if (MyProcessorNumber != ProcessorNumber)
    return SUCCESS;
  const int count = static_cast<int>(PhotonPackages.size());
  const int fcount = static_cast<int>(FinishedPhotonPackages.size());
  if (count + fcount != NumberOfPhotonPackages) {
    enzo::print("level {}, grid {} ({:p})\n", level, this->ID, static_cast<const void *>(this));
    enzo::print("-> Mismatch between photon count ({}, {}) and NumberOfPhotonPackages ({})\n",
                count, fcount, NumberOfPhotonPackages);
    return FAIL;
  }
  return SUCCESS;
}
