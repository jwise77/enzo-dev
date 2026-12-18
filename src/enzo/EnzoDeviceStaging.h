/***********************************************************************
/
/  UNIFIED DEVICE STAGING PACK & PERSISTENT DEVICE BUFFER (LAYER 1)
/
/  PURPOSE:
/    Eliminates duplicate 128-byte offset alignment arithmetic, manual
/    ScopedStagingBuffer sub-slicing, unified-memory (USM) branching,
/    and file-local persistent device cache structs across Enzo's GPU
/    offload kernels.
/
************************************************************************/

#ifndef ENZO_DEVICE_STAGING_H_
#define ENZO_DEVICE_STAGING_H_

#include <cstddef>
#include <cstdint>
#include <cstring>
#include <optional>
#include <type_traits>
#include <vector>

#include "EnzoDevicePool.h"
#include "EnzoTarget.h"
#include "macros_and_parameters.h"

namespace enzo::staging {

ENZO_BEGIN_DECLARE_TARGET
constexpr std::size_t align128(std::size_t bytes) noexcept {
  return enzo::target::align_up_bytes(bytes);
}
ENZO_END_DECLARE_TARGET

template <typename T>
struct Slice {
  std::size_t offset = 0;
  std::size_t bytes = 0;
  std::size_t count = 0;

  constexpr bool empty() const noexcept { return bytes == 0; }
};

// Packs multiple typed metadata/descriptor arrays into a single 128-byte
// aligned ScopedStagingBuffer (1 pooled host+device checkout, 1 H2D upload).
// Handles unified_memory_compiled() transparently without caller branching.
class StagingPack {
 public:
  StagingPack() = default;

  StagingPack(const StagingPack &) = delete;
  StagingPack &operator=(const StagingPack &) = delete;
  StagingPack(StagingPack &&) = delete;
  StagingPack &operator=(StagingPack &&) = delete;

  template <typename T>
  Slice<T> reserve(std::size_t count) noexcept {
    static_assert(std::is_trivially_copyable_v<T>, "StagingPack slices must be trivially copyable");
    if (count == 0) {
      return Slice<T>{0, 0, 0};
    }
    const std::size_t off = total_bytes_;
    const std::size_t sz = count * sizeof(T);
    total_bytes_ = align128(off + sz);
    return Slice<T>{off, sz, count};
  }

  template <typename T>
  Slice<T> reserve(const std::vector<T> &vec) noexcept {
    return reserve<T>(vec.size());
  }

  Slice<std::uint8_t> reserve_bytes(std::size_t bytes) noexcept {
    if (bytes == 0) {
      return Slice<std::uint8_t>{0, 0, 0};
    }
    const std::size_t off = total_bytes_;
    total_bytes_ = align128(off + bytes);
    return Slice<std::uint8_t>{off, bytes, bytes};
  }

  std::size_t total_bytes() const noexcept { return total_bytes_; }

  void allocate() {
    if (total_bytes_ > 0 && !stage_.has_value()) {
      stage_.emplace(total_bytes_);
    }
  }

  std::uint8_t *host_base() const noexcept { return stage_.has_value() ? stage_->host() : nullptr; }

  std::uint8_t *device_base() const noexcept {
    if (!stage_.has_value()) {
      return nullptr;
    }
    return enzo::target::unified_memory_compiled() ? stage_->host() : stage_->device();
  }

  template <typename T>
  T *host_ptr(const Slice<T> &s) const noexcept {
    if (s.bytes == 0 || !stage_.has_value()) {
      return nullptr;
    }
    return reinterpret_cast<T *>(stage_->host() + s.offset);
  }

  template <typename T>
  T *device_ptr(const Slice<T> &s) const noexcept {
    if (s.bytes == 0 || !stage_.has_value()) {
      return nullptr;
    }
    std::uint8_t *base =
        enzo::target::unified_memory_compiled() ? stage_->host() : stage_->device();
    return reinterpret_cast<T *>(base + s.offset);
  }

  template <typename T>
  void copy_in(const Slice<T> &s, const T *src, std::size_t count) const noexcept {
    if (count == 0 || src == nullptr || s.bytes == 0 || !stage_.has_value()) {
      return;
    }
    std::memcpy(stage_->host() + s.offset, src, count * sizeof(T));
  }

  template <typename T>
  void copy_in(const Slice<T> &s, const std::vector<T> &src) const noexcept {
    copy_in(s, src.data(), src.size());
  }

  template <typename T>
  void copy_in_scalar(const Slice<T> &s, const T &val) const noexcept {
    copy_in(s, &val, 1);
  }

  template <typename T>
  void zero_in(const Slice<T> &s) const noexcept {
    if (s.bytes == 0 || !stage_.has_value()) {
      return;
    }
    std::memset(stage_->host() + s.offset, 0, s.bytes);
  }

  void upload(Eint level = 0,
              enzo::target::FieldGroupIndex group = enzo::target::FieldGroupIndex::kCount) const {
    if (total_bytes_ == 0 || !stage_.has_value()) {
      return;
    }
    stage_->upload(total_bytes_, level, group);
  }

  template <typename T>
  void upload_slice(
      const Slice<T> &s, Eint level = 0,
      enzo::target::FieldGroupIndex group = enzo::target::FieldGroupIndex::kCount) const {
    if (s.bytes == 0 || !stage_.has_value()) {
      return;
    }
    stage_->upload_slice(s.offset, s.bytes, level, group);
  }

  template <typename T>
  void download_slice(
      const Slice<T> &s, Eint level = 0,
      enzo::target::FieldGroupIndex group = enzo::target::FieldGroupIndex::kCount) const {
    if (s.bytes == 0 || !stage_.has_value()) {
      return;
    }
    stage_->download_slice(s.offset, s.bytes, level, group);
  }

  template <typename T>
  void download_into(
      const Slice<T> &s, T *dst, std::size_t count, Eint level = 0,
      enzo::target::FieldGroupIndex group = enzo::target::FieldGroupIndex::kCount) const {
    if (count == 0 || dst == nullptr || s.bytes == 0 || !stage_.has_value()) {
      return;
    }
    const std::size_t nbytes = count * sizeof(T);
    stage_->download_slice(s.offset, nbytes, level, group);
    std::memcpy(dst, stage_->host() + s.offset, nbytes);
  }

  template <typename T>
  T download_scalar(
      const Slice<T> &s, Eint level = 0,
      enzo::target::FieldGroupIndex group = enzo::target::FieldGroupIndex::kCount) const {
    T val{};
    download_into(s, &val, 1, level, group);
    return val;
  }

 private:
  std::size_t total_bytes_ = 0;
  std::optional<enzo::device_pool::ScopedStagingBuffer> stage_;
};

// Monotonically growing pooled device buffer for static/level-persistent caches
// (PMFF level metadata, SubgridMarker device slabs, HEALPix ray tables, Moray
// ping-pong queues). Intentionally uses a trivial destructor so static instances
// never call omp_target_free() after libomptarget teardown at process exit.
class PersistentDeviceBuffer {
 public:
  PersistentDeviceBuffer() = default;
  ~PersistentDeviceBuffer() = default;

  PersistentDeviceBuffer(const PersistentDeviceBuffer &) = delete;
  PersistentDeviceBuffer &operator=(const PersistentDeviceBuffer &) = delete;

  void *ensure_bytes(std::size_t bytes) {
    if (bytes == 0) {
      return d_ptr_;
    }
    const std::size_t aligned = align128(bytes);
    if (d_ptr_ != nullptr && capacity_ >= aligned) {
      return d_ptr_;
    }
    if (d_ptr_ != nullptr) {
      if (enzo::target::unified_memory_compiled()) {
        enzo::device_pool::free_host_slab(d_ptr_, capacity_);
      } else {
        enzo::device_pool::free_device_slab(d_ptr_, capacity_);
      }
      d_ptr_ = nullptr;
      capacity_ = 0;
    }
    if (enzo::target::unified_memory_compiled()) {
      d_ptr_ = enzo::device_pool::alloc_host_slab(aligned);
    } else {
      d_ptr_ = enzo::device_pool::alloc_device_slab(aligned);
    }
    capacity_ = (d_ptr_ != nullptr) ? aligned : 0;
    return d_ptr_;
  }

  void upload(const void *h_src, std::size_t bytes, Eint level = 0,
              enzo::target::FieldGroupIndex group = enzo::target::FieldGroupIndex::kCount) {
    if (bytes == 0 || h_src == nullptr) {
      return;
    }
    void *dst = ensure_bytes(bytes);
    if (dst == nullptr) {
      return;
    }
    if (enzo::target::unified_memory_compiled()) {
      std::memcpy(dst, h_src, bytes);
    } else {
      enzo::device_pool::memcpy_h2d(dst, h_src, bytes, level, group);
    }
  }

  void zero(std::size_t bytes) {
    if (bytes == 0) {
      return;
    }
    void *dst = ensure_bytes(bytes);
    if (dst == nullptr) {
      return;
    }
    if (enzo::target::unified_memory_compiled()) {
      std::memset(dst, 0, bytes);
    } else {
      enzo::device_pool::zero_device_slab(dst, bytes);
    }
  }

  void release() noexcept {
    if (d_ptr_ != nullptr) {
      if (enzo::target::unified_memory_compiled()) {
        enzo::device_pool::free_host_slab(d_ptr_, capacity_);
      } else {
        enzo::device_pool::free_device_slab(d_ptr_, capacity_);
      }
      d_ptr_ = nullptr;
      capacity_ = 0;
    }
  }

  void *raw() const noexcept { return d_ptr_; }

  template <typename T>
  T *as() const noexcept {
    return static_cast<T *>(d_ptr_);
  }

  std::size_t capacity() const noexcept { return capacity_; }
  bool empty() const noexcept { return d_ptr_ == nullptr || capacity_ == 0; }

 private:
  void *d_ptr_ = nullptr;
  std::size_t capacity_ = 0;
};

}  // namespace enzo::staging

#endif  // ENZO_DEVICE_STAGING_H_
