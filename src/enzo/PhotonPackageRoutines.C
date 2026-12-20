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

#define ENZO_PHOTON_SOA_PAYLOAD_FIELDS(X)              \
  X(enzo::Real, Photons, enzo::Real(0))                \
  X(enzo::Coord, Radius, enzo::Coord(0))               \
  X(enzo::Coord, SourcePositionX, enzo::Coord(0))      \
  X(enzo::Coord, SourcePositionY, enzo::Coord(0))      \
  X(enzo::Coord, SourcePositionZ, enzo::Coord(0))      \
  X(std::int64_t, ipix, 0)                             \
  X(std::int32_t, level, 0)                            \
  X(std::int32_t, Type, 0)                             \
  X(enzo::Real, Energy, enzo::Real(0))                 \
  X(double, CrossSection, 0.0)                         \
  X(enzo::Real, ColumnDensity, enzo::Real(0))          \
  X(enzo::Real, SourcePositionDiff, enzo::Real(0))     \
  X(enzo::Coord, EmissionTimeInterval, enzo::Coord(0)) \
  X(enzo::Coord, EmissionTime, enzo::Coord(0))         \
  X(enzo::Coord, CurrentTime, enzo::Coord(0))          \
  X(std::int32_t, SuperSourceID, -1)

#define ENZO_PHOTON_SOA_FIELDS(X)   \
  ENZO_PHOTON_SOA_PAYLOAD_FIELDS(X) \
  X(std::int32_t, GridFlatID, -1)

namespace {

constexpr std::size_t kPhotonSoAAlign = 64;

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

void PhotonPackageSoA::copy_payload_into(const PhotonSoAView &dst,
                                         std::size_t dst_off) const noexcept {
  const std::size_t n = size_;
#define ENZO_PHOTON_COPY_PAYLOAD(Type, Name, Default) \
  std::memcpy(dst.Name + dst_off, Name, n * sizeof(Type));
  ENZO_PHOTON_SOA_PAYLOAD_FIELDS(ENZO_PHOTON_COPY_PAYLOAD)
#undef ENZO_PHOTON_COPY_PAYLOAD
}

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

Real grid::ReturnTotalNumberOfRaySegments(Eint RaySegNum) {
  if (RaySegNum < 0 || MyProcessorNumber != ProcessorNumber) {
    return Real(0.0);
  }
  this->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
  Real result = 0.0;
  Eint i, j, k, index;
  for (k = GridStartIndex[2]; k <= GridEndIndex[2]; k++)
    for (j = GridStartIndex[1]; j <= GridEndIndex[1]; j++) {
      index = (k * GridDimension[1] + j) * GridDimension[0] + GridStartIndex[0];
      for (i = GridStartIndex[0]; i <= GridEndIndex[0]; i++, index++)
        result += BaryonField[RaySegNum][index];
    }  // loop over grid
  return result;
}

Real grid::Max_kph(Eint &ncells) {
  if (MyProcessorNumber != ProcessorNumber)
    return 0;

  this->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);

  Eint i, dim, size = 1;
  Real max_kph = 0;

  ncells = 0;

  Eint kphHINum, gammaNum, kphHeINum, kphHeIINum, kdissH2INum, kphHMNum, kdissH2IINum;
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

Real grid::Min_kph(Eint &ncells) {
  if (MyProcessorNumber != ProcessorNumber)
    return 0;

  Eint i, dim, size = 1;
  Real min_kph = 1e20;

  ncells = 0;

  Eint kphHINum, gammaNum, kphHeINum, kphHeIINum, kdissH2INum, kphHMNum, kdissH2IINum;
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

Eint grid::MoveFinishedPhotonsBack(void) {
  if (!FinishedPhotonPackages.empty()) {
    PhotonPackages.append_all(FinishedPhotonPackages);
    FinishedPhotonPackages.clear();
  }
  NumberOfPhotonPackages = static_cast<Eint>(PhotonPackages.size());
  return SUCCESS;
}

Eint grid::CountPhotonNumber(void) {
  if (MyProcessorNumber != ProcessorNumber)
    return 0;
  return static_cast<Eint>(PhotonPackages.size());
}

Eint grid::ErrorCheckPhotonNumber(Eint level) {
  if (MyProcessorNumber != ProcessorNumber)
    return SUCCESS;
  const Eint count = static_cast<Eint>(PhotonPackages.size());
  const Eint fcount = static_cast<Eint>(FinishedPhotonPackages.size());
  if (count + fcount != NumberOfPhotonPackages) {
    enzo::print("level {}, grid {} ({:p})\n", level, this->ID, static_cast<const void *>(this));
    enzo::print("-> Mismatch between photon count ({}, {}) and NumberOfPhotonPackages ({})\n",
                count, fcount, NumberOfPhotonPackages);
    return FAIL;
  }
  return SUCCESS;
}
