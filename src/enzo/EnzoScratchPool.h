/***********************************************************************
/
/  PER-RANK RE-ENTRANT RAII SCRATCH BUFFER POOL
/
/  PURPOSE:
/    Reuses high-water aligned scratch buffers across per-grid solver
/    invocations and nested Grid method calls within an MPI rank,
/    eliminating per-step new[]/delete[] heap churn while guaranteeing
/    that earlier allocations in the same or outer ScratchScopes never
/    invalidate or alias when subsequent allocations grow.
/
************************************************************************/

#ifndef ENZO_SCRATCH_POOL_DEFINED__
#define ENZO_SCRATCH_POOL_DEFINED__

#include <cstddef>
#include <cstdint>
#include <cstring>
#include <new>
#include <type_traits>
#include <utility>
#include <vector>

namespace enzo {
namespace detail {

class ScratchPool {
 public:
  ScratchPool() = default;
  ~ScratchPool() { clear_slabs(); }

  ScratchPool(const ScratchPool &) = delete;
  ScratchPool &operator=(const ScratchPool &) = delete;

  // Hands out the next slab slot (growing only that slot if needed) and advances active_count_,
  // so earlier live slabs in the same or outer ScratchScopes are never reallocated or aliased.
  void *acquire_bytes(std::size_t bytes) {
    const std::size_t idx = active_count_;
    if (idx == slabs_.size()) {
      slabs_.emplace_back();
    }
    Slab &slab = slabs_[idx];
    if (slab.capacity_bytes < bytes) {
      slab.grow(bytes);
      ++grow_events_;
    }
    active_count_ = idx + 1;
    return slab.ptr;
  }

  std::size_t active_count() const noexcept { return active_count_; }
  std::size_t total_slabs() const noexcept { return slabs_.size(); }
  std::size_t grow_events() const noexcept { return grow_events_; }

  void rewind(std::size_t saved_count) noexcept { active_count_ = saved_count; }

  void reset() noexcept {
    if (active_count_ == 0) {
      clear_slabs();
      grow_events_ = 0;
    }
  }

 private:
  struct Slab {
    static constexpr std::align_val_t kAlignment{alignof(std::max_align_t)};

    void *ptr = nullptr;
    std::size_t capacity_bytes = 0;

    Slab() = default;
    ~Slab() { release(); }

    Slab(const Slab &) = delete;
    Slab &operator=(const Slab &) = delete;

    Slab(Slab &&other) noexcept : ptr(other.ptr), capacity_bytes(other.capacity_bytes) {
      other.ptr = nullptr;
      other.capacity_bytes = 0;
    }

    // Releases any owned buffer and takes ownership of other's allocation and capacity.
    Slab &operator=(Slab &&other) noexcept {
      if (this != &other) {
        release();
        ptr = other.ptr;
        capacity_bytes = other.capacity_bytes;
        other.ptr = nullptr;
        other.capacity_bytes = 0;
      }
      return *this;
    }

    void grow(std::size_t min_bytes) {
      void *new_ptr = ::operator new(min_bytes, kAlignment);
      release();
      ptr = new_ptr;
      capacity_bytes = min_bytes;
    }

    void release() noexcept {
      if (ptr != nullptr) {
        ::operator delete(ptr, kAlignment);
        ptr = nullptr;
        capacity_bytes = 0;
      }
    }
  };

  void clear_slabs() noexcept { slabs_.clear(); }

  std::vector<Slab> slabs_;
  std::size_t active_count_ = 0;
  std::size_t grow_events_ = 0;
};

inline ScratchPool &per_rank_scratch_pool() {
  thread_local ScratchPool pool;
  return pool;
}

}  // namespace detail

// RAII scope reserving reusable scratch buffers from the per-rank pool.
// Supports arbitrary nesting (e.g. FindShocks -> ComputeTemperatureField ->
// ComputePressure) without aliasing or invalidating outer pointers.
class ScratchScope {
 public:
  ScratchScope() : pool_(detail::per_rank_scratch_pool()), saved_count_(pool_.active_count()) {}

  ~ScratchScope() noexcept { pool_.rewind(saved_count_); }

  ScratchScope(const ScratchScope &) = delete;
  ScratchScope &operator=(const ScratchScope &) = delete;
  ScratchScope(ScratchScope &&) = delete;
  ScratchScope &operator=(ScratchScope &&) = delete;

  // Borrows an aligned slab holding at least max(count, 1) trivially destructible elements
  // (up to max_align_t alignment); pointer remains valid only until this ScratchScope exits.
  template <typename T>
  T *alloc(std::size_t count) {
    static_assert(std::is_trivially_destructible_v<T>,
                  "enzo::ScratchScope only supports trivially destructible types");
    static_assert(alignof(T) <= alignof(std::max_align_t),
                  "enzo::ScratchScope does not support over-aligned types");
    const std::size_t n = (count > 0) ? count : 1;
    return static_cast<T *>(pool_.acquire_bytes(n * sizeof(T)));
  }

  // Borrows a slab via alloc<T>(count) and zeroes count elements via memset when count > 0.
  template <typename T>
  T *alloc_zeroed(std::size_t count) {
    T *ptr = alloc<T>(count);
    if (count > 0) {
      std::memset(ptr, 0, count * sizeof(T));
    }
    return ptr;
  }

  static std::size_t active_slabs() noexcept {
    return detail::per_rank_scratch_pool().active_count();
  }

  static std::size_t total_slabs() noexcept {
    return detail::per_rank_scratch_pool().total_slabs();
  }

  static std::size_t grow_events() noexcept {
    return detail::per_rank_scratch_pool().grow_events();
  }

  static void reset_pool() noexcept { detail::per_rank_scratch_pool().reset(); }

 private:
  detail::ScratchPool &pool_;
  std::size_t saved_count_;
};

}  // namespace enzo

#endif  // ENZO_SCRATCH_POOL_DEFINED__
