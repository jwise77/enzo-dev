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

#include "EnzoTypes.h"

struct PhotonSoAView {
  enzo::Real *__restrict__ Photons = nullptr;
  enzo::Coord *__restrict__ Radius = nullptr;
  enzo::Coord *__restrict__ SourcePositionX = nullptr;
  enzo::Coord *__restrict__ SourcePositionY = nullptr;
  enzo::Coord *__restrict__ SourcePositionZ = nullptr;
  std::int64_t *__restrict__ ipix = nullptr;
  std::int32_t *__restrict__ level = nullptr;
  std::int32_t *__restrict__ Type = nullptr;
  enzo::Real *__restrict__ Energy = nullptr;
  double *__restrict__ CrossSection = nullptr;
  enzo::Real *__restrict__ ColumnDensity = nullptr;
  enzo::Real *__restrict__ SourcePositionDiff = nullptr;
  enzo::Coord *__restrict__ EmissionTimeInterval = nullptr;
  enzo::Coord *__restrict__ EmissionTime = nullptr;
  enzo::Coord *__restrict__ CurrentTime = nullptr;
  std::int32_t *__restrict__ SuperSourceID = nullptr;
  std::int32_t *__restrict__ GridFlatID = nullptr;
};

struct PhotonSoAConstView {
  const enzo::Real *__restrict__ Photons = nullptr;
  const enzo::Coord *__restrict__ Radius = nullptr;
  const enzo::Coord *__restrict__ SourcePositionX = nullptr;
  const enzo::Coord *__restrict__ SourcePositionY = nullptr;
  const enzo::Coord *__restrict__ SourcePositionZ = nullptr;
  const std::int64_t *__restrict__ ipix = nullptr;
  const std::int32_t *__restrict__ level = nullptr;
  const std::int32_t *__restrict__ Type = nullptr;
  const enzo::Real *__restrict__ Energy = nullptr;
  const double *__restrict__ CrossSection = nullptr;
  const enzo::Real *__restrict__ ColumnDensity = nullptr;
  const enzo::Real *__restrict__ SourcePositionDiff = nullptr;
  const enzo::Coord *__restrict__ EmissionTimeInterval = nullptr;
  const enzo::Coord *__restrict__ EmissionTime = nullptr;
  const enzo::Coord *__restrict__ CurrentTime = nullptr;
  const std::int32_t *__restrict__ SuperSourceID = nullptr;
  const std::int32_t *__restrict__ GridFlatID = nullptr;
};

struct PhotonRaySlot {
  enzo::Real Photons = enzo::Real(0);
  enzo::Coord Radius = enzo::Coord(0);
  enzo::Coord SourcePositionX = enzo::Coord(0);
  enzo::Coord SourcePositionY = enzo::Coord(0);
  enzo::Coord SourcePositionZ = enzo::Coord(0);
  std::int64_t ipix = 0;
  std::int32_t level = 0;
  std::int32_t Type = 0;
  enzo::Real Energy = enzo::Real(0);
  double CrossSection = 0.0;
  enzo::Real ColumnDensity = enzo::Real(0);
  enzo::Real SourcePositionDiff = enzo::Real(0);
  enzo::Coord EmissionTimeInterval = enzo::Coord(0);
  enzo::Coord EmissionTime = enzo::Coord(0);
  enzo::Coord CurrentTime = enzo::Coord(0);
  std::int32_t SuperSourceID = -1;
  std::int32_t GridFlatID = -1;

  inline void load(const PhotonSoAConstView &v, std::size_t idx) noexcept {
    Photons = v.Photons[idx];
    Radius = v.Radius[idx];
    SourcePositionX = v.SourcePositionX[idx];
    SourcePositionY = v.SourcePositionY[idx];
    SourcePositionZ = v.SourcePositionZ[idx];
    ipix = v.ipix[idx];
    level = v.level[idx];
    Type = v.Type[idx];
    Energy = v.Energy[idx];
    CrossSection = v.CrossSection[idx];
    ColumnDensity = v.ColumnDensity[idx];
    SourcePositionDiff = v.SourcePositionDiff[idx];
    EmissionTimeInterval = v.EmissionTimeInterval[idx];
    EmissionTime = v.EmissionTime[idx];
    CurrentTime = v.CurrentTime[idx];
    SuperSourceID = v.SuperSourceID[idx];
    GridFlatID = v.GridFlatID[idx];
  }

  inline void store(const PhotonSoAView &v, std::size_t idx) const noexcept {
    v.Photons[idx] = Photons;
    v.Radius[idx] = Radius;
    v.SourcePositionX[idx] = SourcePositionX;
    v.SourcePositionY[idx] = SourcePositionY;
    v.SourcePositionZ[idx] = SourcePositionZ;
    v.ipix[idx] = ipix;
    v.level[idx] = level;
    v.Type[idx] = Type;
    v.Energy[idx] = Energy;
    v.CrossSection[idx] = CrossSection;
    v.ColumnDensity[idx] = ColumnDensity;
    v.SourcePositionDiff[idx] = SourcePositionDiff;
    v.EmissionTimeInterval[idx] = EmissionTimeInterval;
    v.EmissionTime[idx] = EmissionTime;
    v.CurrentTime[idx] = CurrentTime;
    v.SuperSourceID[idx] = SuperSourceID;
    v.GridFlatID[idx] = GridFlatID;
  }
};

void PrintPhotonRayInfo(const PhotonRaySlot &ray);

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
  enzo::Real *Photons = nullptr;
  enzo::Coord *Radius = nullptr;
  enzo::Coord *SourcePositionX = nullptr;
  enzo::Coord *SourcePositionY = nullptr;
  enzo::Coord *SourcePositionZ = nullptr;
  std::int64_t *ipix = nullptr;
  std::int32_t *level = nullptr;
  std::int32_t *Type = nullptr;
  enzo::Real *Energy = nullptr;
  double *CrossSection = nullptr;
  enzo::Real *ColumnDensity = nullptr;
  enzo::Real *SourcePositionDiff = nullptr;
  enzo::Coord *EmissionTimeInterval = nullptr;
  enzo::Coord *EmissionTime = nullptr;
  enzo::Coord *CurrentTime = nullptr;
  std::int32_t *SuperSourceID = nullptr;
  std::int32_t *GridFlatID = nullptr;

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
    enzo_rt_detail::free_aligned(Photons);
    enzo_rt_detail::free_aligned(Radius);
    enzo_rt_detail::free_aligned(SourcePositionX);
    enzo_rt_detail::free_aligned(SourcePositionY);
    enzo_rt_detail::free_aligned(SourcePositionZ);
    enzo_rt_detail::free_aligned(ipix);
    enzo_rt_detail::free_aligned(level);
    enzo_rt_detail::free_aligned(Type);
    enzo_rt_detail::free_aligned(Energy);
    enzo_rt_detail::free_aligned(CrossSection);
    enzo_rt_detail::free_aligned(ColumnDensity);
    enzo_rt_detail::free_aligned(SourcePositionDiff);
    enzo_rt_detail::free_aligned(EmissionTimeInterval);
    enzo_rt_detail::free_aligned(EmissionTime);
    enzo_rt_detail::free_aligned(CurrentTime);
    enzo_rt_detail::free_aligned(SuperSourceID);
    enzo_rt_detail::free_aligned(GridFlatID);
    size_ = 0;
    capacity_ = 0;
  }

  void reserve(std::size_t min_cap) {
    if (min_cap <= capacity_)
      return;
    std::size_t new_cap = std::max(min_cap, capacity_ + (capacity_ >> 1) + 16);
    new_cap = (new_cap + 7u) & ~std::size_t(7u);
    enzo_rt_detail::realloc_aligned(Photons, size_, new_cap);
    enzo_rt_detail::realloc_aligned(Radius, size_, new_cap);
    enzo_rt_detail::realloc_aligned(SourcePositionX, size_, new_cap);
    enzo_rt_detail::realloc_aligned(SourcePositionY, size_, new_cap);
    enzo_rt_detail::realloc_aligned(SourcePositionZ, size_, new_cap);
    enzo_rt_detail::realloc_aligned(ipix, size_, new_cap);
    enzo_rt_detail::realloc_aligned(level, size_, new_cap);
    enzo_rt_detail::realloc_aligned(Type, size_, new_cap);
    enzo_rt_detail::realloc_aligned(Energy, size_, new_cap);
    enzo_rt_detail::realloc_aligned(CrossSection, size_, new_cap);
    enzo_rt_detail::realloc_aligned(ColumnDensity, size_, new_cap);
    enzo_rt_detail::realloc_aligned(SourcePositionDiff, size_, new_cap);
    enzo_rt_detail::realloc_aligned(EmissionTimeInterval, size_, new_cap);
    enzo_rt_detail::realloc_aligned(EmissionTime, size_, new_cap);
    enzo_rt_detail::realloc_aligned(CurrentTime, size_, new_cap);
    enzo_rt_detail::realloc_aligned(SuperSourceID, size_, new_cap);
    enzo_rt_detail::realloc_aligned(GridFlatID, size_, new_cap);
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
    std::memcpy(Photons + dst_off, src.Photons, n * sizeof(enzo::Real));
    std::memcpy(Radius + dst_off, src.Radius, n * sizeof(enzo::Coord));
    std::memcpy(SourcePositionX + dst_off, src.SourcePositionX, n * sizeof(enzo::Coord));
    std::memcpy(SourcePositionY + dst_off, src.SourcePositionY, n * sizeof(enzo::Coord));
    std::memcpy(SourcePositionZ + dst_off, src.SourcePositionZ, n * sizeof(enzo::Coord));
    std::memcpy(ipix + dst_off, src.ipix, n * sizeof(std::int64_t));
    std::memcpy(level + dst_off, src.level, n * sizeof(std::int32_t));
    std::memcpy(Type + dst_off, src.Type, n * sizeof(std::int32_t));
    std::memcpy(Energy + dst_off, src.Energy, n * sizeof(enzo::Real));
    std::memcpy(CrossSection + dst_off, src.CrossSection, n * sizeof(double));
    std::memcpy(ColumnDensity + dst_off, src.ColumnDensity, n * sizeof(enzo::Real));
    std::memcpy(SourcePositionDiff + dst_off, src.SourcePositionDiff, n * sizeof(enzo::Real));
    std::memcpy(EmissionTimeInterval + dst_off, src.EmissionTimeInterval, n * sizeof(enzo::Coord));
    std::memcpy(EmissionTime + dst_off, src.EmissionTime, n * sizeof(enzo::Coord));
    std::memcpy(CurrentTime + dst_off, src.CurrentTime, n * sizeof(enzo::Coord));
    std::memcpy(SuperSourceID + dst_off, src.SuperSourceID, n * sizeof(std::int32_t));
    std::memcpy(GridFlatID + dst_off, src.GridFlatID, n * sizeof(std::int32_t));
    size_ = dst_off + n;
  }

  void copy_into_at(const PhotonSoAView &dst, std::size_t dst_off,
                    std::int32_t grid_flat_id) const noexcept {
    const std::size_t n = size_;
    if (n == 0)
      return;
    std::memcpy(dst.Photons + dst_off, Photons, n * sizeof(enzo::Real));
    std::memcpy(dst.Radius + dst_off, Radius, n * sizeof(enzo::Coord));
    std::memcpy(dst.SourcePositionX + dst_off, SourcePositionX, n * sizeof(enzo::Coord));
    std::memcpy(dst.SourcePositionY + dst_off, SourcePositionY, n * sizeof(enzo::Coord));
    std::memcpy(dst.SourcePositionZ + dst_off, SourcePositionZ, n * sizeof(enzo::Coord));
    std::memcpy(dst.ipix + dst_off, ipix, n * sizeof(std::int64_t));
    std::memcpy(dst.level + dst_off, level, n * sizeof(std::int32_t));
    std::memcpy(dst.Type + dst_off, Type, n * sizeof(std::int32_t));
    std::memcpy(dst.Energy + dst_off, Energy, n * sizeof(enzo::Real));
    std::memcpy(dst.CrossSection + dst_off, CrossSection, n * sizeof(double));
    std::memcpy(dst.ColumnDensity + dst_off, ColumnDensity, n * sizeof(enzo::Real));
    std::memcpy(dst.SourcePositionDiff + dst_off, SourcePositionDiff, n * sizeof(enzo::Real));
    std::memcpy(dst.EmissionTimeInterval + dst_off, EmissionTimeInterval, n * sizeof(enzo::Coord));
    std::memcpy(dst.EmissionTime + dst_off, EmissionTime, n * sizeof(enzo::Coord));
    std::memcpy(dst.CurrentTime + dst_off, CurrentTime, n * sizeof(enzo::Coord));
    std::memcpy(dst.SuperSourceID + dst_off, SuperSourceID, n * sizeof(std::int32_t));
    std::int32_t *gids = dst.GridFlatID + dst_off;
    for (std::size_t i = 0; i < n; i++)
      gids[i] = grid_flat_id;
  }

  inline void swap_remove(std::size_t idx) noexcept {
    if (idx >= size_)
      return;
    const std::size_t last = --size_;
    if (idx < last) {
      Photons[idx] = Photons[last];
      Radius[idx] = Radius[last];
      SourcePositionX[idx] = SourcePositionX[last];
      SourcePositionY[idx] = SourcePositionY[last];
      SourcePositionZ[idx] = SourcePositionZ[last];
      ipix[idx] = ipix[last];
      level[idx] = level[last];
      Type[idx] = Type[last];
      Energy[idx] = Energy[last];
      CrossSection[idx] = CrossSection[last];
      ColumnDensity[idx] = ColumnDensity[last];
      SourcePositionDiff[idx] = SourcePositionDiff[last];
      EmissionTimeInterval[idx] = EmissionTimeInterval[last];
      EmissionTime[idx] = EmissionTime[last];
      CurrentTime[idx] = CurrentTime[last];
      SuperSourceID[idx] = SuperSourceID[last];
      GridFlatID[idx] = GridFlatID[last];
    }
  }

  inline void swap(PhotonPackageSoA &other) noexcept {
    std::swap(Photons, other.Photons);
    std::swap(Radius, other.Radius);
    std::swap(SourcePositionX, other.SourcePositionX);
    std::swap(SourcePositionY, other.SourcePositionY);
    std::swap(SourcePositionZ, other.SourcePositionZ);
    std::swap(ipix, other.ipix);
    std::swap(level, other.level);
    std::swap(Type, other.Type);
    std::swap(Energy, other.Energy);
    std::swap(CrossSection, other.CrossSection);
    std::swap(ColumnDensity, other.ColumnDensity);
    std::swap(SourcePositionDiff, other.SourcePositionDiff);
    std::swap(EmissionTimeInterval, other.EmissionTimeInterval);
    std::swap(EmissionTime, other.EmissionTime);
    std::swap(CurrentTime, other.CurrentTime);
    std::swap(SuperSourceID, other.SuperSourceID);
    std::swap(GridFlatID, other.GridFlatID);
    std::swap(size_, other.size_);
    std::swap(capacity_, other.capacity_);
  }

  inline PhotonSoAView view() noexcept {
    return PhotonSoAView{Photons,
                         Radius,
                         SourcePositionX,
                         SourcePositionY,
                         SourcePositionZ,
                         ipix,
                         level,
                         Type,
                         Energy,
                         CrossSection,
                         ColumnDensity,
                         SourcePositionDiff,
                         EmissionTimeInterval,
                         EmissionTime,
                         CurrentTime,
                         SuperSourceID,
                         GridFlatID};
  }

  inline PhotonSoAConstView const_view() const noexcept {
    return PhotonSoAConstView{Photons,
                              Radius,
                              SourcePositionX,
                              SourcePositionY,
                              SourcePositionZ,
                              ipix,
                              level,
                              Type,
                              Energy,
                              CrossSection,
                              ColumnDensity,
                              SourcePositionDiff,
                              EmissionTimeInterval,
                              EmissionTime,
                              CurrentTime,
                              SuperSourceID,
                              GridFlatID};
  }

  inline PhotonRaySlot load_slot(std::size_t idx) const noexcept {
    PhotonRaySlot slot;
    slot.load(const_view(), idx);
    return slot;
  }

  void print_info(std::size_t idx) const {
    if (idx < size_) {
      PrintPhotonRayInfo(load_slot(idx));
    }
  }

 private:
  std::size_t size_ = 0;
  std::size_t capacity_ = 0;

  void move_from(PhotonPackageSoA &other) noexcept {
    Photons = other.Photons;
    Radius = other.Radius;
    SourcePositionX = other.SourcePositionX;
    SourcePositionY = other.SourcePositionY;
    SourcePositionZ = other.SourcePositionZ;
    ipix = other.ipix;
    level = other.level;
    Type = other.Type;
    Energy = other.Energy;
    CrossSection = other.CrossSection;
    ColumnDensity = other.ColumnDensity;
    SourcePositionDiff = other.SourcePositionDiff;
    EmissionTimeInterval = other.EmissionTimeInterval;
    EmissionTime = other.EmissionTime;
    CurrentTime = other.CurrentTime;
    SuperSourceID = other.SuperSourceID;
    GridFlatID = other.GridFlatID;
    size_ = other.size_;
    capacity_ = other.capacity_;

    other.Photons = nullptr;
    other.Radius = nullptr;
    other.SourcePositionX = nullptr;
    other.SourcePositionY = nullptr;
    other.SourcePositionZ = nullptr;
    other.ipix = nullptr;
    other.level = nullptr;
    other.Type = nullptr;
    other.Energy = nullptr;
    other.CrossSection = nullptr;
    other.ColumnDensity = nullptr;
    other.SourcePositionDiff = nullptr;
    other.EmissionTimeInterval = nullptr;
    other.EmissionTime = nullptr;
    other.CurrentTime = nullptr;
    other.SuperSourceID = nullptr;
    other.GridFlatID = nullptr;
    other.size_ = 0;
    other.capacity_ = 0;
  }
};

#endif /* __PHOTONPACKAGE_H */
