/***********************************************************************
/
/  PHOTON PACKAGE STRUCTURE OF ARRAYS (GPU- AND OPENMP-READY)
/
/  written by: Tom Abel & Greg Bryan (original linked list, Aug 2003)
/  modified1:  February, 2010 by JHW (MemoryPool)
/  modified2:  December, 2026 (Pointer-free 64B-aligned SoA + DDA)
/
/  PURPOSE: Contiguous, cache-aligned, pointer-free Structure of Arrays
/           for Moray adaptive ray tracing. Every array contains plain
/           numeric scalars (SuperSourceEntry* replaced by int32 LeafID)
/           for SIMD/OpenMP vectorization, contiguous MPI serialization,
/           and direct GPU device view mapping.
/
************************************************************************/
#ifndef __PHOTONPACKAGE_H
#define __PHOTONPACKAGE_H

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <new>
#include <numeric>
#include <vector>

#include "EnzoTypes.h"
#include "EnzoTarget.h"

#if defined(__GNUC__) || defined(__clang__)
#define ENZO_PHOTON_INLINE __attribute__((always_inline)) inline
#else
#define ENZO_PHOTON_INLINE inline
#endif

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

ENZO_BEGIN_DECLARE_TARGET

struct PhotonSoAView {
#define ENZO_PHOTON_VIEW_FIELD(Type, Name, Default) Type *__restrict__ Name = nullptr;
  ENZO_PHOTON_SOA_FIELDS(ENZO_PHOTON_VIEW_FIELD)
#undef ENZO_PHOTON_VIEW_FIELD
};

struct PhotonSoAConstView {
#define ENZO_PHOTON_CVIEW_FIELD(Type, Name, Default) const Type *__restrict__ Name = nullptr;
  ENZO_PHOTON_SOA_FIELDS(ENZO_PHOTON_CVIEW_FIELD)
#undef ENZO_PHOTON_CVIEW_FIELD
};

struct PhotonRaySlot {
#define ENZO_PHOTON_SLOT_FIELD(Type, Name, Default) Type Name = Default;
  ENZO_PHOTON_SOA_FIELDS(ENZO_PHOTON_SLOT_FIELD)
#undef ENZO_PHOTON_SLOT_FIELD

  ENZO_PHOTON_INLINE enzo::Coord &source_pos(int dim) noexcept {
    return (dim == 0) ? SourcePositionX : ((dim == 1) ? SourcePositionY : SourcePositionZ);
  }

  ENZO_PHOTON_INLINE enzo::Coord source_pos(int dim) const noexcept {
    return (dim == 0) ? SourcePositionX : ((dim == 1) ? SourcePositionY : SourcePositionZ);
  }

  ENZO_PHOTON_INLINE void load(const PhotonSoAConstView &v, std::size_t idx) noexcept {
#define ENZO_PHOTON_LOAD_FIELD(Type, Name, Default) Name = v.Name[idx];
    ENZO_PHOTON_SOA_FIELDS(ENZO_PHOTON_LOAD_FIELD)
#undef ENZO_PHOTON_LOAD_FIELD
  }

  ENZO_PHOTON_INLINE void store(const PhotonSoAView &v, std::size_t idx) const noexcept {
#define ENZO_PHOTON_STORE_FIELD(Type, Name, Default) v.Name[idx] = Name;
    ENZO_PHOTON_SOA_FIELDS(ENZO_PHOTON_STORE_FIELD)
#undef ENZO_PHOTON_STORE_FIELD
  }
};

ENZO_END_DECLARE_TARGET

namespace enzo_rt_detail {

inline constexpr std::size_t kPhotonSoAAlign = 64;

template <typename T>
inline T *alloc_aligned(std::size_t count) {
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
inline void realloc_aligned(T *&ptr, std::size_t old_size, std::size_t new_cap) {
  T *new_ptr = alloc_aligned<T>(new_cap);
  if (old_size > 0 && ptr != nullptr) {
    std::memcpy(new_ptr, ptr, old_size * sizeof(T));
  }
  std::free(ptr);
  ptr = new_ptr;
}

template <typename T>
inline void free_aligned(T *&ptr) noexcept {
  std::free(ptr);
  ptr = nullptr;
}

}  // namespace enzo_rt_detail

class PhotonPackageSoA {
 public:
#define ENZO_PHOTON_SOA_MEMBER(Type, Name, Default) Type *Name = nullptr;
  ENZO_PHOTON_SOA_FIELDS(ENZO_PHOTON_SOA_MEMBER)
#undef ENZO_PHOTON_SOA_MEMBER

  PhotonPackageSoA() noexcept = default;
  ~PhotonPackageSoA() noexcept { free_arrays(); }

  PhotonPackageSoA(const PhotonPackageSoA &) = delete;
  PhotonPackageSoA &operator=(const PhotonPackageSoA &) = delete;

  PhotonPackageSoA(PhotonPackageSoA &&other) noexcept { move_from(other); }
  PhotonPackageSoA &operator=(PhotonPackageSoA &&other) noexcept {
    if (this != &other) {
      free_arrays();
      move_from(other);
    }
    return *this;
  }

  inline std::size_t size() const noexcept { return size_; }
  inline std::size_t capacity() const noexcept { return capacity_; }
  inline bool empty() const noexcept { return size_ == 0; }

  inline void clear() noexcept { size_ = 0; }

  void free_arrays() noexcept {
#define ENZO_PHOTON_FREE_FIELD(Type, Name, Default) enzo_rt_detail::free_aligned(Name);
    ENZO_PHOTON_SOA_FIELDS(ENZO_PHOTON_FREE_FIELD)
#undef ENZO_PHOTON_FREE_FIELD
    size_ = 0;
    capacity_ = 0;
  }

  void reserve(std::size_t min_cap) {
    if (min_cap <= capacity_)
      return;
    std::size_t new_cap = std::max(min_cap, capacity_ + (capacity_ >> 1) + 16);
    new_cap = (new_cap + 7u) & ~std::size_t(7u);
#define ENZO_PHOTON_REALLOC_FIELD(Type, Name, Default) \
  enzo_rt_detail::realloc_aligned(Name, size_, new_cap);
    ENZO_PHOTON_SOA_FIELDS(ENZO_PHOTON_REALLOC_FIELD)
#undef ENZO_PHOTON_REALLOC_FIELD
    capacity_ = new_cap;
  }

  inline void resize_uninit(std::size_t new_size) {
    if (new_size > capacity_)
      reserve(new_size);
    size_ = new_size;
  }

  inline void set_size_unchecked(std::size_t new_size) noexcept { size_ = new_size; }

  inline std::size_t append(const PhotonRaySlot &slot) {
    if (size_ == capacity_)
      reserve(size_ + 1);
    const std::size_t idx = size_++;
    slot.store(view(), idx);
    return idx;
  }

  void append_all(const PhotonPackageSoA &src) {
    const std::size_t n = src.size_;
    if (n == 0)
      return;
    const std::size_t dst_off = size_;
    reserve(dst_off + n);
    src.copy_payload_into(view(), dst_off);
    std::memcpy(GridFlatID + dst_off, src.GridFlatID, n * sizeof(std::int32_t));
    size_ = dst_off + n;
  }

  void copy_into_at(const PhotonSoAView &dst, std::size_t dst_off,
                    std::int32_t grid_flat_id) const noexcept {
    const std::size_t n = size_;
    if (n == 0)
      return;
    copy_payload_into(dst, dst_off);
    std::fill_n(dst.GridFlatID + dst_off, n, grid_flat_id);
  }

  inline void swap_remove(std::size_t idx) noexcept {
    if (idx >= size_)
      return;
    const std::size_t last = --size_;
    if (idx < last) {
#define ENZO_PHOTON_SREM_FIELD(Type, Name, Default) Name[idx] = Name[last];
      ENZO_PHOTON_SOA_FIELDS(ENZO_PHOTON_SREM_FIELD)
#undef ENZO_PHOTON_SREM_FIELD
    }
  }

  inline void swap(PhotonPackageSoA &other) noexcept {
#define ENZO_PHOTON_SWAP_FIELD(Type, Name, Default) std::swap(Name, other.Name);
    ENZO_PHOTON_SOA_FIELDS(ENZO_PHOTON_SWAP_FIELD)
#undef ENZO_PHOTON_SWAP_FIELD
    std::swap(size_, other.size_);
    std::swap(capacity_, other.capacity_);
  }

  inline PhotonSoAView view() noexcept {
    PhotonSoAView v;
#define ENZO_PHOTON_SET_VIEW(Type, Name, Default) v.Name = Name;
    ENZO_PHOTON_SOA_FIELDS(ENZO_PHOTON_SET_VIEW)
#undef ENZO_PHOTON_SET_VIEW
    return v;
  }

  inline PhotonSoAConstView const_view() const noexcept {
    PhotonSoAConstView v;
#define ENZO_PHOTON_SET_CVIEW(Type, Name, Default) v.Name = Name;
    ENZO_PHOTON_SOA_FIELDS(ENZO_PHOTON_SET_CVIEW)
#undef ENZO_PHOTON_SET_CVIEW
    return v;
  }

  inline PhotonRaySlot load_slot(std::size_t idx) const noexcept {
    PhotonRaySlot slot;
    slot.load(const_view(), idx);
    return slot;
  }

 private:
  std::size_t size_ = 0;
  std::size_t capacity_ = 0;

  void copy_payload_into(const PhotonSoAView &dst, std::size_t dst_off) const noexcept {
    const std::size_t n = size_;
#define ENZO_PHOTON_COPY_PAYLOAD(Type, Name, Default) \
  std::memcpy(dst.Name + dst_off, Name, n * sizeof(Type));
    ENZO_PHOTON_SOA_PAYLOAD_FIELDS(ENZO_PHOTON_COPY_PAYLOAD)
#undef ENZO_PHOTON_COPY_PAYLOAD
  }

  void move_from(PhotonPackageSoA &other) noexcept {
#define ENZO_PHOTON_MOVE_FIELD(Type, Name, Default) \
  Name = other.Name;                                \
  other.Name = nullptr;
    ENZO_PHOTON_SOA_FIELDS(ENZO_PHOTON_MOVE_FIELD)
#undef ENZO_PHOTON_MOVE_FIELD
    size_ = other.size_;
    capacity_ = other.capacity_;
    other.size_ = 0;
    other.capacity_ = 0;
  }
};

#undef ENZO_PHOTON_SOA_FIELDS
#undef ENZO_PHOTON_SOA_PAYLOAD_FIELDS
#undef ENZO_PHOTON_INLINE

namespace enzo_rt {

// Canonical ray ordering shared by source-clustering merges, per-grid sorting,
// and BITWISE_IDENTICALITY wavefront determinism. Primary keys
// (GridFlatID, SuperSourceID, level, ipix, Type) group merge candidates
// contiguously; secondary keys break ties deterministically across ranks/threads.
inline bool PhotonOrderLess(const PhotonSoAConstView &v, std::int32_t a, std::int32_t b) noexcept {
  if (v.GridFlatID[a] != v.GridFlatID[b])
    return v.GridFlatID[a] < v.GridFlatID[b];
  if (v.SuperSourceID[a] != v.SuperSourceID[b])
    return v.SuperSourceID[a] < v.SuperSourceID[b];
  if (v.level[a] != v.level[b])
    return v.level[a] < v.level[b];
  if (v.ipix[a] != v.ipix[b])
    return v.ipix[a] < v.ipix[b];
  if (v.Type[a] != v.Type[b])
    return v.Type[a] < v.Type[b];
  if (v.SourcePositionX[a] != v.SourcePositionX[b])
    return v.SourcePositionX[a] < v.SourcePositionX[b];
  if (v.SourcePositionY[a] != v.SourcePositionY[b])
    return v.SourcePositionY[a] < v.SourcePositionY[b];
  if (v.SourcePositionZ[a] != v.SourcePositionZ[b])
    return v.SourcePositionZ[a] < v.SourcePositionZ[b];
  if (v.Radius[a] != v.Radius[b])
    return v.Radius[a] < v.Radius[b];
  return v.Photons[a] < v.Photons[b];
}

inline void BuildPhotonSortPermutation(const PhotonSoAConstView &v, std::size_t n,
                                       std::vector<std::int32_t> &perm) {
  perm.resize(n);
  std::iota(perm.begin(), perm.end(), std::int32_t(0));
  std::sort(perm.begin(), perm.end(),
            [&](std::int32_t a, std::int32_t b) { return PhotonOrderLess(v, a, b); });
}

inline void SortPhotonSoAInPlace(PhotonPackageSoA &soa) {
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

#endif /* __PHOTONPACKAGE_H */
