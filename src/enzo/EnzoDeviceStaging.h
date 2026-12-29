/***********************************************************************
/
/  UNIFIED DEVICE STAGING, RAII DEVICE SLABS, & 3D SUB-BOX TRANSFERS
/
/  PURPOSE:
/    Eliminates duplicate 128-byte offset alignment arithmetic, manual
/    ScopedStagingBuffer sub-slicing, unified-memory (USM) branching,
/    file-local persistent/RAII device slab wrappers, alignment-safe POD
/    wire serialization, and 3D interior sub-box <-> padded grid slab
/    H2D/D2H copy/accumulate kernels across Enzo's GPU offload modules.
/
************************************************************************/

#ifndef ENZO_DEVICE_STAGING_H_
#define ENZO_DEVICE_STAGING_H_

#include <cstddef>
#include <cstdint>
#include <cstring>
#include <limits>
#ifdef _OPENMP
#include <omp.h>
#endif
#include <optional>
#include <tuple>
#include <type_traits>
#include <utility>
#include <vector>

#include "EnzoDevicePool.h"
#include "EnzoExec.h"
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

  // Reserves count trivially copyable elements at the current cursor and advances total_bytes_
  // to the next 128-byte boundary for aligned device slab access.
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

  // Reserves an untyped byte range and pads total_bytes_ up to a 128-byte boundary.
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

  // Returns the typed device address for slice s, routing to host memory under unified memory.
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

  void upload(int level = 0,
              enzo::target::FieldGroupIndex group = enzo::target::FieldGroupIndex::kCount) const {
    if (total_bytes_ == 0 || !stage_.has_value()) {
      return;
    }
    stage_->upload(total_bytes_, level, group);
  }

  // Uploads the staged host payload to an external persistent device slab `d_dst`,
  // keeping the transfer stream-ordered and asynchronous on the active graph backend
  // while the StagingPoolSlot busy_epoch protects `host_base()` until stream completion.
  void upload_to(void *d_dst, int level = 0,
                 enzo::target::FieldGroupIndex group = enzo::target::FieldGroupIndex::kCount) const {
    if (total_bytes_ == 0 || d_dst == nullptr || !stage_.has_value()) {
      return;
    }
    stage_->upload_to(d_dst, total_bytes_, level, group);
  }

  // Reserves, allocates, copies in, and uploads multiple host std::vector<T>
  // buffers in a single coalesced H2D transfer, returning their Slice<T> tuple.
  template <typename... Ts>
  std::tuple<Slice<Ts>...> upload_all(int level, enzo::target::FieldGroupIndex group,
                                      const std::vector<Ts> &...vecs) {
    std::tuple<Slice<Ts>...> slices{reserve(vecs)...};
    allocate();
    copy_all_impl(slices, std::index_sequence_for<Ts...>{}, vecs...);
    upload(level, group);
    return slices;
  }

  // Copies only slice s from the staged host buffer to device at offset s.offset.
  template <typename T>
  void upload_slice(
      const Slice<T> &s, int level = 0,
      enzo::target::FieldGroupIndex group = enzo::target::FieldGroupIndex::kCount) const {
    if (s.bytes == 0 || !stage_.has_value()) {
      return;
    }
    stage_->upload_slice(s.offset, s.bytes, level, group);
  }

  // Copies only slice s from device back into the staged host buffer at offset s.offset.
  template <typename T>
  void download_slice(
      const Slice<T> &s, int level = 0,
      enzo::target::FieldGroupIndex group = enzo::target::FieldGroupIndex::kCount) const {
    if (s.bytes == 0 || !stage_.has_value()) {
      return;
    }
    stage_->download_slice(s.offset, s.bytes, level, group);
  }

  // Downloads count elements of slice s from device and copies them into caller buffer dst.
  template <typename T>
  void download_into(
      const Slice<T> &s, T *dst, std::size_t count, int level = 0,
      enzo::target::FieldGroupIndex group = enzo::target::FieldGroupIndex::kCount) const {
    if (count == 0 || dst == nullptr || s.bytes == 0 || !stage_.has_value()) {
      return;
    }
    const std::size_t nbytes = count * sizeof(T);
    stage_->download_slice(s.offset, nbytes, level, group);
    std::memcpy(dst, stage_->host() + s.offset, nbytes);
  }

  // Downloads a single element from slice s (device-to-host) and returns it by value.
  template <typename T>
  T download_scalar(
      const Slice<T> &s, int level = 0,
      enzo::target::FieldGroupIndex group = enzo::target::FieldGroupIndex::kCount) const {
    T val{};
    download_into(s, &val, 1, level, group);
    return val;
  }

 private:
  template <typename TupleT, std::size_t... Is, typename... Ts>
  void copy_all_impl(const TupleT &slices, std::index_sequence<Is...>,
                     const std::vector<Ts> &...vecs) const noexcept {
    (copy_in(std::get<Is>(slices), vecs), ...);
  }

  std::size_t total_bytes_ = 0;
  std::optional<enzo::device_pool::ScopedStagingBuffer> stage_;
};

// Typed RAII wrapper around ScopedStagingBuffer for single-buffer H2D uploads
// and D2H downloads (handling unaligned byte sources and USM transparently).
template <typename T>
class ScopedTypedStage {
  static_assert(std::is_trivially_copyable_v<T>,
                "ScopedTypedStage elements must be trivially copyable");

 public:
  ScopedTypedStage() = default;

  explicit ScopedTypedStage(std::size_t count) : count_(count), bytes_(count * sizeof(T)) {
    if (bytes_ > 0) {
      stage_.emplace(bytes_);
    }
  }

  ScopedTypedStage(const ScopedTypedStage &) = delete;
  ScopedTypedStage &operator=(const ScopedTypedStage &) = delete;
  ScopedTypedStage(ScopedTypedStage &&) = delete;
  ScopedTypedStage &operator=(ScopedTypedStage &&) = delete;

  static ScopedTypedStage upload_from(
      const void *h_src_bytes, std::size_t count, int level = 0,
      enzo::target::FieldGroupIndex group = enzo::target::FieldGroupIndex::kCount) {
    return ScopedTypedStage(h_src_bytes, count, level, group);
  }

  // Downloads up to count elements (clamped to the staged allocation size) into h_dst_bytes.
  void download_to(
      void *h_dst_bytes, std::size_t count, int level = 0,
      enzo::target::FieldGroupIndex group = enzo::target::FieldGroupIndex::kCount) const {
    if (count == 0 || h_dst_bytes == nullptr || !stage_.has_value()) {
      return;
    }
    const std::size_t nbytes = (count * sizeof(T) <= bytes_) ? (count * sizeof(T)) : bytes_;
    stage_->download(nbytes, level, group);
    std::memcpy(h_dst_bytes, stage_->host(), nbytes);
  }

  T *host_ptr() const noexcept {
    return (bytes_ > 0 && stage_.has_value()) ? reinterpret_cast<T *>(stage_->host()) : nullptr;
  }

  // Returns the typed device base pointer, aliasing host_ptr() under unified memory.
  T *device_ptr() const noexcept {
    if (bytes_ == 0 || !stage_.has_value()) {
      return nullptr;
    }
    std::uint8_t *base =
        enzo::target::unified_memory_compiled() ? stage_->host() : stage_->device();
    return reinterpret_cast<T *>(base);
  }

  std::size_t count() const noexcept { return count_; }
  std::size_t bytes() const noexcept { return bytes_; }

 private:
  // Allocates count staging elements, copies h_src_bytes into the host buffer, and uploads.
  ScopedTypedStage(const void *h_src_bytes, std::size_t count, int level,
                   enzo::target::FieldGroupIndex group)
      : ScopedTypedStage(count) {
    if (count > 0 && h_src_bytes != nullptr && stage_.has_value()) {
      std::memcpy(stage_->host(), h_src_bytes, bytes_);
      stage_->upload(bytes_, level, group);
    }
  }

  std::size_t count_ = 0;
  std::size_t bytes_ = 0;
  std::optional<enzo::device_pool::ScopedStagingBuffer> stage_;
};

// Movable RAII pooled device slab with automatic release on destruction and
// unified-memory delegation. Suitable for scoped temporary device workspaces
// and non-static container members (use PersistentDeviceBuffer for static
// process-lifetime caches).
class ScopedDeviceSlab {
 public:
  ScopedDeviceSlab() = default;

  explicit ScopedDeviceSlab(std::size_t bytes, bool zero_fill = false) {
    allocate(bytes, zero_fill);
  }

  ~ScopedDeviceSlab() noexcept { release(); }

  ScopedDeviceSlab(const ScopedDeviceSlab &) = delete;
  ScopedDeviceSlab &operator=(const ScopedDeviceSlab &) = delete;

  ScopedDeviceSlab(ScopedDeviceSlab &&other) noexcept
      : d_ptr_(std::exchange(other.d_ptr_, nullptr)), bytes_(std::exchange(other.bytes_, 0)) {}

  // Transfers ownership of the pooled device slab, releasing any previously held allocation.
  ScopedDeviceSlab &operator=(ScopedDeviceSlab &&other) noexcept {
    if (this != &other) {
      release();
      d_ptr_ = std::exchange(other.d_ptr_, nullptr);
      bytes_ = std::exchange(other.bytes_, 0);
    }
    return *this;
  }

  // Ensures a 128-byte aligned pooled slab of exactly align128(bytes), reallocating only when
  // the aligned size changes. Optionally zeroes the slab and routes through host pool on USM.
  void *allocate(std::size_t bytes, bool zero_fill = false) {
    if (bytes == 0) {
      release();
      return nullptr;
    }
    const std::size_t aligned = align128(bytes);
    if (d_ptr_ == nullptr || bytes_ != aligned) {
      release();
      d_ptr_ = enzo::target::unified_memory_compiled()
                   ? enzo::device_pool::alloc_host_slab(aligned)
                   : enzo::device_pool::alloc_device_slab(aligned);
      bytes_ = (d_ptr_ != nullptr) ? aligned : 0;
    }
    if (zero_fill && d_ptr_ != nullptr) {
      zero();
    }
    return d_ptr_;
  }

  // Zero-fills the entire allocated slab via memset (USM) or device_pool::zero_device_slab.
  void zero() noexcept {
    if (d_ptr_ == nullptr || bytes_ == 0) {
      return;
    }
    if (enzo::target::unified_memory_compiled()) {
      std::memset(d_ptr_, 0, bytes_);
    } else {
      enzo::device_pool::zero_device_slab(d_ptr_, bytes_);
    }
  }

  // Uploads up to bytes_ from h_src (using memmove on USM to tolerate overlapping addresses).
  void upload_from(const void *h_src, std::size_t copy_bytes, int level = 0,
                   enzo::target::FieldGroupIndex group = enzo::target::FieldGroupIndex::kCount) {
    if (d_ptr_ == nullptr || h_src == nullptr || copy_bytes == 0) {
      return;
    }
    const std::size_t n = (copy_bytes <= bytes_) ? copy_bytes : bytes_;
    if (enzo::target::unified_memory_compiled()) {
      if (d_ptr_ != h_src) {
        std::memmove(d_ptr_, h_src, n);
      }
    } else {
      enzo::device_pool::memcpy_h2d(d_ptr_, h_src, n, level, group);
    }
  }

  // Downloads up to bytes_ into h_dst (using memmove on USM to tolerate overlapping addresses).
  void download_to(
      void *h_dst, std::size_t copy_bytes, int level = 0,
      enzo::target::FieldGroupIndex group = enzo::target::FieldGroupIndex::kCount) const {
    if (d_ptr_ == nullptr || h_dst == nullptr || copy_bytes == 0) {
      return;
    }
    const std::size_t n = (copy_bytes <= bytes_) ? copy_bytes : bytes_;
    if (enzo::target::unified_memory_compiled()) {
      if (h_dst != d_ptr_) {
        std::memmove(h_dst, d_ptr_, n);
      }
    } else {
      enzo::device_pool::memcpy_d2h(h_dst, d_ptr_, n, level, group);
    }
  }

  // Returns the held slab to the host (USM) or device memory pool and clears size metadata.
  void release() noexcept {
    if (d_ptr_ != nullptr) {
      if (enzo::target::unified_memory_compiled()) {
        enzo::device_pool::free_host_slab(d_ptr_, bytes_);
      } else {
        enzo::device_pool::free_device_slab(d_ptr_, bytes_);
      }
      d_ptr_ = nullptr;
      bytes_ = 0;
    }
  }

  void *raw() const noexcept { return d_ptr_; }

  template <typename T>
  T *as() const noexcept {
    return static_cast<T *>(d_ptr_);
  }

  std::size_t bytes() const noexcept { return bytes_; }
  bool empty() const noexcept { return d_ptr_ == nullptr || bytes_ == 0; }

 private:
  void *d_ptr_ = nullptr;
  std::size_t bytes_ = 0;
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

  // Ensures the persistent slab holds at least align128(bytes), reusing the allocation
  // monotonically when capacity is sufficient and freeing/reallocating only on growth.
  // Routes through host slabs under unified memory; returns nullptr if allocation fails.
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

  // Ensures capacity for bytes and uploads h_src (memmove on USM, tracked H2D on discrete).
  void upload(const void *h_src, std::size_t bytes, int level = 0,
              enzo::target::FieldGroupIndex group = enzo::target::FieldGroupIndex::kCount) {
    if (bytes == 0 || h_src == nullptr) {
      return;
    }
    void *dst = ensure_bytes(bytes);
    if (dst == nullptr) {
      return;
    }
    if (enzo::target::unified_memory_compiled()) {
      if (dst != h_src) {
        std::memmove(dst, h_src, bytes);
      }
    } else {
      enzo::device_pool::memcpy_h2d(dst, h_src, bytes, level, group);
    }
  }

  // Ensures capacity for bytes and zeroes that leading range on host (USM) or discrete device.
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

  // Explicitly returns the persistent slab to its owning pool and resets capacity_ to zero.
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

// ---------------------------------------------------------------------------
// Alignment-safe POD wire serialization helpers
// ---------------------------------------------------------------------------

template <typename T>
inline void write_pod_bytes(std::uint8_t *dst, std::size_t &cursor, const T &val) noexcept {
  static_assert(std::is_trivially_copyable_v<T>, "write_pod_bytes requires trivially copyable T");
  std::memcpy(dst + cursor, &val, sizeof(T));
  cursor += sizeof(T);
}

template <typename T>
inline void append_pod_bytes(std::vector<std::uint8_t> &buf, const T &val) {
  static_assert(std::is_trivially_copyable_v<T>, "append_pod_bytes requires trivially copyable T");
  const std::size_t off = buf.size();
  buf.resize(off + sizeof(T));
  std::memcpy(buf.data() + off, &val, sizeof(T));
}

// Appends count trivially copyable elements as raw bytes, avoiding unaligned pointer casts.
template <typename T>
inline void append_array_bytes(std::vector<std::uint8_t> &buf, const T *arr, std::size_t count) {
  static_assert(std::is_trivially_copyable_v<T>,
                "append_array_bytes requires trivially copyable T");
  if (count == 0 || arr == nullptr) {
    return;
  }
  const std::size_t bytes = count * sizeof(T);
  const std::size_t off = buf.size();
  buf.resize(off + bytes);
  std::memcpy(buf.data() + off, arr, bytes);
}

// Deserializes one trivially copyable value if within limit; otherwise returns zero-init T.
template <typename T>
inline T read_pod_bytes(const std::uint8_t *buf, std::size_t &cursor, std::size_t limit) noexcept {
  static_assert(std::is_trivially_copyable_v<T>, "read_pod_bytes requires trivially copyable T");
  T out{};
  if (cursor + sizeof(T) <= limit) {
    std::memcpy(&out, buf + cursor, sizeof(T));
    cursor += sizeof(T);
  }
  return out;
}

// ---------------------------------------------------------------------------
// Generic 3D interior sub-box <-> padded 3D slab host & device helpers
// ---------------------------------------------------------------------------

template <typename T>
inline void pack_subbox_3d_bytes(const T *padded_src, const int dims[3], const int start_idx[3],
                                 const int sub_dims[3], std::uint8_t *tight_dst) noexcept {
  static_assert(std::is_trivially_copyable_v<T>,
                "pack_subbox_3d_bytes requires trivially copyable T");
  if (padded_src == nullptr || tight_dst == nullptr || dims == nullptr || start_idx == nullptr ||
      sub_dims == nullptr) {
    return;
  }
  const int nx = sub_dims[0];
  const int ny = sub_dims[1];
  const int nz = sub_dims[2];
  if (nx <= 0 || ny <= 0 || nz <= 0 || dims[0] <= 0 || dims[1] <= 0) {
    return;
  }
  const std::size_t row_bytes = static_cast<std::size_t>(nx) * sizeof(T);
  std::size_t dst_off = 0;
  for (int k = 0; k < nz; ++k) {
    const int gk = start_idx[2] + k;
    for (int j = 0; j < ny; ++j) {
      const int gj = start_idx[1] + j;
      const std::size_t src_off =
          (static_cast<std::size_t>(gk) * static_cast<std::size_t>(dims[1]) +
           static_cast<std::size_t>(gj)) *
              static_cast<std::size_t>(dims[0]) +
          static_cast<std::size_t>(start_idx[0]);
      std::memcpy(tight_dst + dst_off, padded_src + src_off, row_bytes);
      dst_off += row_bytes;
    }
  }
}

// Scatters a tightly packed 3D sub-box byte stream (row-major x-fastest, size sub_dims)
// into the padded 3D destination array padded_dst of dimensions dims starting at start_idx.
// Copies contiguous x-rows with memcpy; silently returns on null pointers or non-positive dims.
template <typename T>
inline void unpack_subbox_3d_bytes(const std::uint8_t *tight_src, const int dims[3],
                                   const int start_idx[3], const int sub_dims[3],
                                   T *padded_dst) noexcept {
  static_assert(std::is_trivially_copyable_v<T>,
                "unpack_subbox_3d_bytes requires trivially copyable T");
  if (tight_src == nullptr || padded_dst == nullptr || dims == nullptr || start_idx == nullptr ||
      sub_dims == nullptr) {
    return;
  }
  const int nx = sub_dims[0];
  const int ny = sub_dims[1];
  const int nz = sub_dims[2];
  if (nx <= 0 || ny <= 0 || nz <= 0 || dims[0] <= 0 || dims[1] <= 0) {
    return;
  }
  const std::size_t row_bytes = static_cast<std::size_t>(nx) * sizeof(T);
  std::size_t src_off = 0;
  for (int k = 0; k < nz; ++k) {
    const int gk = start_idx[2] + k;
    for (int j = 0; j < ny; ++j) {
      const int gj = start_idx[1] + j;
      const std::size_t dst_off =
          (static_cast<std::size_t>(gk) * static_cast<std::size_t>(dims[1]) +
           static_cast<std::size_t>(gj)) *
              static_cast<std::size_t>(dims[0]) +
          static_cast<std::size_t>(start_idx[0]);
      std::memcpy(padded_dst + dst_off, tight_src + src_off, row_bytes);
      src_off += row_bytes;
    }
  }
}

template <typename T>
inline void pack_subbox_3d(const T *padded_src, const int dims[3], const int start_idx[3],
                           const int sub_dims[3], T *tight_dst) noexcept {
  pack_subbox_3d_bytes<T>(padded_src, dims, start_idx, sub_dims,
                          reinterpret_cast<std::uint8_t *>(tight_dst));
}

// Accumulates (+=) a tightly packed 3D sub-box tight_src of size sub_dims into padded_dst
// (dimensions dims) at offset start_idx using SIMD-vectorized restricted row pointers.
// Silently returns on null pointers or non-positive sub-box/x-y dimensions.
template <typename T>
inline void add_subbox_3d(const T *tight_src, const int dims[3], const int start_idx[3],
                          const int sub_dims[3], T *padded_dst) noexcept {
  if (tight_src == nullptr || padded_dst == nullptr || dims == nullptr || start_idx == nullptr ||
      sub_dims == nullptr) {
    return;
  }
  const int nx = sub_dims[0];
  const int ny = sub_dims[1];
  const int nz = sub_dims[2];
  if (nx <= 0 || ny <= 0 || nz <= 0 || dims[0] <= 0 || dims[1] <= 0) {
    return;
  }
  std::size_t src_off = 0;
  for (int k = 0; k < nz; ++k) {
    const int gk = start_idx[2] + k;
    for (int j = 0; j < ny; ++j) {
      const int gj = start_idx[1] + j;
      const std::size_t dst_off =
          (static_cast<std::size_t>(gk) * static_cast<std::size_t>(dims[1]) +
           static_cast<std::size_t>(gj)) *
              static_cast<std::size_t>(dims[0]) +
          static_cast<std::size_t>(start_idx[0]);
      enzo::RestrictPtr<T> dst_row = padded_dst + dst_off;
      enzo::RestrictPtr<const T> src_row = tight_src + src_off;
#ifdef _OPENMP
#pragma omp simd
#endif
      for (int i = 0; i < nx; ++i) {
        dst_row[i] += src_row[i];
      }
      src_off += static_cast<std::size_t>(nx);
    }
  }
}

// Bitwise-ORs (|=) a tightly packed 3D sub-box tight_src of size sub_dims into padded_dst
// (dimensions dims) at offset start_idx; used for bitmask and flag plane merges.
// Silently returns on null pointers or non-positive sub-box/x-y dimensions.
template <typename T>
inline void or_subbox_3d(const T *tight_src, const int dims[3], const int start_idx[3],
                         const int sub_dims[3], T *padded_dst) noexcept {
  if (tight_src == nullptr || padded_dst == nullptr || dims == nullptr || start_idx == nullptr ||
      sub_dims == nullptr) {
    return;
  }
  const int nx = sub_dims[0];
  const int ny = sub_dims[1];
  const int nz = sub_dims[2];
  if (nx <= 0 || ny <= 0 || nz <= 0 || dims[0] <= 0 || dims[1] <= 0) {
    return;
  }
  std::size_t src_off = 0;
  for (int k = 0; k < nz; ++k) {
    const int gk = start_idx[2] + k;
    for (int j = 0; j < ny; ++j) {
      const int gj = start_idx[1] + j;
      const std::size_t dst_off =
          (static_cast<std::size_t>(gk) * static_cast<std::size_t>(dims[1]) +
           static_cast<std::size_t>(gj)) *
              static_cast<std::size_t>(dims[0]) +
          static_cast<std::size_t>(start_idx[0]);
      for (int i = 0; i < nx; ++i) {
        padded_dst[dst_off + static_cast<std::size_t>(i)] |=
            tight_src[src_off + static_cast<std::size_t>(i)];
      }
      src_off += static_cast<std::size_t>(nx);
    }
  }
}

// Accumulates (+=) the active interior sub-box of a ghost-padded 3D source array
// padded_src into the matching interior of padded_dst (both of shape dims) using
// SIMD-vectorized row loops and optional OpenMP outer-plane parallelism.
template <typename T>
inline void add_padded_interior_3d(const T *padded_src, const int dims[3], const int start_idx[3],
                                   const int act_dims[3], T *padded_dst) noexcept {
  if (padded_src == nullptr || padded_dst == nullptr || dims == nullptr || start_idx == nullptr ||
      act_dims == nullptr) {
    return;
  }
  const int nx = act_dims[0];
  const int ny = act_dims[1];
  const int nz = act_dims[2];
  if (nx <= 0 || ny <= 0 || nz <= 0 || dims[0] <= 0 || dims[1] <= 0) {
    return;
  }
  const std::size_t d0 = static_cast<std::size_t>(dims[0]);
  const std::size_t d1 = static_cast<std::size_t>(dims[1]);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if (!omp_in_parallel() && nz >= 8 && \
                                                  static_cast<std::size_t>(nx) * ny * nz >= 32768)
#endif
  for (int k = 0; k < nz; ++k) {
    const std::size_t gk = static_cast<std::size_t>(start_idx[2] + k);
    for (int j = 0; j < ny; ++j) {
      const std::size_t off = (gk * d1 + static_cast<std::size_t>(start_idx[1] + j)) * d0 +
                              static_cast<std::size_t>(start_idx[0]);
      enzo::RestrictPtr<T> dst_row = padded_dst + off;
      enzo::RestrictPtr<const T> src_row = padded_src + off;
#ifdef _OPENMP
#pragma omp simd
#endif
      for (int i = 0; i < nx; ++i) {
        dst_row[i] += src_row[i];
      }
    }
  }
}

// Accumulates (+=) the active interior sub-box of a ghost-padded 3D source array
// padded_src into a tightly packed row-major destination array tight_dst of shape
// act_dims using SIMD-vectorized rows and optional OpenMP plane parallelism.
template <typename T>
inline void add_padded_to_tight_3d(const T *padded_src, const int dims[3], const int start_idx[3],
                                   const int act_dims[3], T *tight_dst) noexcept {
  if (padded_src == nullptr || tight_dst == nullptr || dims == nullptr || start_idx == nullptr ||
      act_dims == nullptr) {
    return;
  }
  const int nx = act_dims[0];
  const int ny = act_dims[1];
  const int nz = act_dims[2];
  if (nx <= 0 || ny <= 0 || nz <= 0 || dims[0] <= 0 || dims[1] <= 0) {
    return;
  }
  const std::size_t d0 = static_cast<std::size_t>(dims[0]);
  const std::size_t d1 = static_cast<std::size_t>(dims[1]);
  const std::size_t plane_elems = static_cast<std::size_t>(nx) * static_cast<std::size_t>(ny);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if (!omp_in_parallel() && nz >= 8 && \
                                                  plane_elems * nz >= 32768)
#endif
  for (int k = 0; k < nz; ++k) {
    const std::size_t gk = static_cast<std::size_t>(start_idx[2] + k);
    std::size_t dst_off = static_cast<std::size_t>(k) * plane_elems;
    for (int j = 0; j < ny; ++j) {
      const std::size_t src_off = (gk * d1 + static_cast<std::size_t>(start_idx[1] + j)) * d0 +
                                  static_cast<std::size_t>(start_idx[0]);
      enzo::RestrictPtr<T> dst_row = tight_dst + dst_off;
      enzo::RestrictPtr<const T> src_row = padded_src + src_off;
#ifdef _OPENMP
#pragma omp simd
#endif
      for (int i = 0; i < nx; ++i) {
        dst_row[i] += src_row[i];
      }
      dst_off += static_cast<std::size_t>(nx);
    }
  }
}

// Bitwise-ORs (|=) the active interior sub-box of a ghost-padded uint8 mask array
// padded_src into the matching interior of padded_dst (both of shape dims).
inline void or_padded_u8_interior_3d(const std::uint8_t *padded_src, const int dims[3],
                                     const int start_idx[3], const int act_dims[3],
                                     std::uint8_t *padded_dst) noexcept {
  if (padded_src == nullptr || padded_dst == nullptr || dims == nullptr || start_idx == nullptr ||
      act_dims == nullptr) {
    return;
  }
  const int nx = act_dims[0];
  const int ny = act_dims[1];
  const int nz = act_dims[2];
  if (nx <= 0 || ny <= 0 || nz <= 0 || dims[0] <= 0 || dims[1] <= 0) {
    return;
  }
  const std::size_t d0 = static_cast<std::size_t>(dims[0]);
  const std::size_t d1 = static_cast<std::size_t>(dims[1]);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if (!omp_in_parallel() && nz >= 8 && \
                                                  static_cast<std::size_t>(nx) * ny * nz >= 32768)
#endif
  for (int k = 0; k < nz; ++k) {
    const std::size_t gk = static_cast<std::size_t>(start_idx[2] + k);
    for (int j = 0; j < ny; ++j) {
      const std::size_t off = (gk * d1 + static_cast<std::size_t>(start_idx[1] + j)) * d0 +
                              static_cast<std::size_t>(start_idx[0]);
      for (int i = 0; i < nx; ++i) {
        padded_dst[off + static_cast<std::size_t>(i)] |=
            padded_src[off + static_cast<std::size_t>(i)];
      }
    }
  }
}

// Bitwise-ORs (|=) the active interior sub-box of a ghost-padded uint8 mask array
// padded_src into a tightly packed row-major destination array tight_dst of shape act_dims.
inline void or_padded_u8_to_tight_3d(const std::uint8_t *padded_src, const int dims[3],
                                     const int start_idx[3], const int act_dims[3],
                                     std::uint8_t *tight_dst) noexcept {
  if (padded_src == nullptr || tight_dst == nullptr || dims == nullptr || start_idx == nullptr ||
      act_dims == nullptr) {
    return;
  }
  const int nx = act_dims[0];
  const int ny = act_dims[1];
  const int nz = act_dims[2];
  if (nx <= 0 || ny <= 0 || nz <= 0 || dims[0] <= 0 || dims[1] <= 0) {
    return;
  }
  const std::size_t d0 = static_cast<std::size_t>(dims[0]);
  const std::size_t d1 = static_cast<std::size_t>(dims[1]);
  const std::size_t plane_elems = static_cast<std::size_t>(nx) * static_cast<std::size_t>(ny);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if (!omp_in_parallel() && nz >= 8 && \
                                                  plane_elems * nz >= 32768)
#endif
  for (int k = 0; k < nz; ++k) {
    const std::size_t gk = static_cast<std::size_t>(start_idx[2] + k);
    std::size_t dst_off = static_cast<std::size_t>(k) * plane_elems;
    for (int j = 0; j < ny; ++j) {
      const std::size_t src_off = (gk * d1 + static_cast<std::size_t>(start_idx[1] + j)) * d0 +
                                  static_cast<std::size_t>(start_idx[0]);
      for (int i = 0; i < nx; ++i) {
        tight_dst[dst_off + static_cast<std::size_t>(i)] |=
            padded_src[src_off + static_cast<std::size_t>(i)];
      }
      dst_off += static_cast<std::size_t>(nx);
    }
  }
}

#if defined(ENZO_OMP_OFFLOAD_TU) || !defined(ENZO_OMP_OFFLOAD)
namespace detail {

enum class SubboxDeviceOp : int { kUnpack = 0, kPack = 1, kAdd = 2, kOr = 3 };

// Single-source 3D sub-box transfer dispatcher for pack, unpack, additive (+=), and
// bitwise-OR (|=) operations between a padded slab (stride dim0, dim1, offset gs0..gs2)
// and a tightly packed sub-box of extent (nx, ny, nz).
// Inputs/outputs: d_padded_ro/d_tight_mut are used for kPack; d_padded_mut/d_tight_ro for
// kUnpack, kAdd, and kOr. All pointers must be device-resident when gpu_active() is true.
// Uses compile-time Op branching so each instantiated target kernel has zero dead checks
// and launches 256-thread teams capped at INT_MAX; falls back to OpenMP CPU otherwise.
template <SubboxDeviceOp Op, typename T>
inline void dispatch_device_subbox_3d([[maybe_unused]] T *d_padded_mut,
                                      [[maybe_unused]] const T *d_padded_ro,
                                      [[maybe_unused]] T *d_tight_mut,
                                      [[maybe_unused]] const T *d_tight_ro, int dim0, int dim1,
                                      int gs0, int gs1, int gs2, int nx, int ny, int nz) {
  if (nx <= 0 || ny <= 0 || nz <= 0 || dim0 <= 0 || dim1 <= 0) {
    return;
  }
  if constexpr (Op == SubboxDeviceOp::kPack) {
    if (d_padded_ro == nullptr || d_tight_mut == nullptr) {
      return;
    }
  } else {
    if (d_padded_mut == nullptr || d_tight_ro == nullptr) {
      return;
    }
  }
  // Widen strides and offsets to int64_t to prevent overflow on large 3D slabs.
  const std::int64_t nx64 = static_cast<std::int64_t>(nx);
  const std::int64_t nxy = nx64 * static_cast<std::int64_t>(ny);
  const std::int64_t nact = nxy * static_cast<std::int64_t>(nz);
  const std::int64_t d0 = static_cast<std::int64_t>(dim0);
  const std::int64_t d1 = static_cast<std::int64_t>(dim1);
  const std::int64_t g0 = static_cast<std::int64_t>(gs0);
  const std::int64_t g1 = static_cast<std::int64_t>(gs1);
  const std::int64_t g2 = static_cast<std::int64_t>(gs2);

#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
  // GPU offload path: flatten active 3D indices into 256-thread teams with INT_MAX cap.
  if (enzo::target::gpu_active()) {
    enzo::exec::detail::invoke_pre_omp_offload_hook();
    const int dev = enzo::target::target_device();
    const std::int64_t raw_teams = (nact + 255) / 256;
    const std::int64_t max_teams = static_cast<std::int64_t>(std::numeric_limits<int>::max());
    const int n_teams = static_cast<int>((raw_teams < max_teams) ? raw_teams : max_teams);
    if constexpr (Op == SubboxDeviceOp::kPack) {
#pragma omp target teams distribute parallel for device(dev) num_teams(n_teams) thread_limit(256) \
    is_device_ptr(d_padded_ro, d_tight_mut)
      for (std::int64_t idx = 0; idx < nact; ++idx) {
        const std::int64_t k = idx / nxy;
        const std::int64_t rem = idx - k * nxy;
        const std::int64_t j = rem / nx64;
        const std::int64_t i = rem - j * nx64;
        const std::int64_t pidx = ((g2 + k) * d1 + (g1 + j)) * d0 + (g0 + i);
        d_tight_mut[idx] = d_padded_ro[pidx];
      }
    } else {
#pragma omp target teams distribute parallel for device(dev) num_teams(n_teams) thread_limit(256) \
    is_device_ptr(d_padded_mut, d_tight_ro)
      for (std::int64_t idx = 0; idx < nact; ++idx) {
        const std::int64_t k = idx / nxy;
        const std::int64_t rem = idx - k * nxy;
        const std::int64_t j = rem / nx64;
        const std::int64_t i = rem - j * nx64;
        const std::int64_t pidx = ((g2 + k) * d1 + (g1 + j)) * d0 + (g0 + i);
        if constexpr (Op == SubboxDeviceOp::kUnpack) {
          d_padded_mut[pidx] = d_tight_ro[idx];
        } else if constexpr (Op == SubboxDeviceOp::kAdd) {
          d_padded_mut[pidx] += d_tight_ro[idx];
        } else if constexpr (Op == SubboxDeviceOp::kOr) {
          d_padded_mut[pidx] |= d_tight_ro[idx];
        }
      }
    }
    return;
  }
#endif

// Host fallback executes the same flattened index mapping under static OpenMP scheduling.
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
  for (std::int64_t idx = 0; idx < nact; ++idx) {
    const std::int64_t k = idx / nxy;
    const std::int64_t rem = idx - k * nxy;
    const std::int64_t j = rem / nx64;
    const std::int64_t i = rem - j * nx64;
    const std::int64_t pidx = ((g2 + k) * d1 + (g1 + j)) * d0 + (g0 + i);
    if constexpr (Op == SubboxDeviceOp::kPack) {
      d_tight_mut[idx] = d_padded_ro[pidx];
    } else if constexpr (Op == SubboxDeviceOp::kUnpack) {
      d_padded_mut[pidx] = d_tight_ro[idx];
    } else if constexpr (Op == SubboxDeviceOp::kAdd) {
      d_padded_mut[pidx] += d_tight_ro[idx];
    } else if constexpr (Op == SubboxDeviceOp::kOr) {
      d_padded_mut[pidx] |= d_tight_ro[idx];
    }
  }
}

}  // namespace detail

template <typename T>
inline void device_unpack_subbox_3d(T *d_padded_dst, const T *d_tight_src, int dim0, int dim1,
                                    int gs0, int gs1, int gs2, int nx, int ny, int nz) {
  detail::dispatch_device_subbox_3d<detail::SubboxDeviceOp::kUnpack, T>(
      d_padded_dst, nullptr, nullptr, d_tight_src, dim0, dim1, gs0, gs1, gs2, nx, ny, nz);
}

template <typename T>
inline void device_pack_subbox_3d(const T *d_padded_src, T *d_tight_dst, int dim0, int dim1,
                                  int gs0, int gs1, int gs2, int nx, int ny, int nz) {
  detail::dispatch_device_subbox_3d<detail::SubboxDeviceOp::kPack, T>(
      nullptr, d_padded_src, d_tight_dst, nullptr, dim0, dim1, gs0, gs1, gs2, nx, ny, nz);
}

template <typename T>
inline void device_add_subbox_3d(T *d_padded_dst, const T *d_tight_src, int dim0, int dim1, int gs0,
                                 int gs1, int gs2, int nx, int ny, int nz) {
  detail::dispatch_device_subbox_3d<detail::SubboxDeviceOp::kAdd, T>(
      d_padded_dst, nullptr, nullptr, d_tight_src, dim0, dim1, gs0, gs1, gs2, nx, ny, nz);
}

template <typename T>
inline void device_or_subbox_3d(T *d_padded_dst, const T *d_tight_src, int dim0, int dim1, int gs0,
                                int gs1, int gs2, int nx, int ny, int nz) {
  detail::dispatch_device_subbox_3d<detail::SubboxDeviceOp::kOr, T>(
      d_padded_dst, nullptr, nullptr, d_tight_src, dim0, dim1, gs0, gs1, gs2, nx, ny, nz);
}
#endif  // defined(ENZO_OMP_OFFLOAD_TU) || !defined(ENZO_OMP_OFFLOAD)

}  // namespace enzo::staging

#endif  // ENZO_DEVICE_STAGING_H_
