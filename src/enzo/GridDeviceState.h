/***********************************************************************
/
/  PER-GRID HOST/DEVICE RESIDENCY TRACKER
/
/  PURPOSE:
/    Tracks 2-bit residency state (kUnallocated, kHostValid, kDeviceValid,
/    kBothValid) and pooled discrete device mirrors for each field group
/    on a grid, eliminating redundant H2D and D2H transfers.
/
/    Slow-path methods are compiled out-of-line in GridDeviceState.C so
/    Grid.h consumers do not transitively parse <algorithm> or
/    EnzoDevicePool.h; steady-state seqlock fast paths stay inline.
/
************************************************************************/

#ifndef ENZO_GRID_DEVICE_STATE_H_
#define ENZO_GRID_DEVICE_STATE_H_

#include <array>
#include <atomic>
#include <cstddef>
#include <cstdint>
#include <mutex>

#include "EnzoTarget.h"

namespace enzo {

class GridDeviceState {
 public:
  GridDeviceState() noexcept;
  ~GridDeviceState() noexcept;

  GridDeviceState(const GridDeviceState &) = delete;
  GridDeviceState &operator=(const GridDeviceState &) = delete;

  target::Residency residency(target::FieldGroupIndex idx) const noexcept {
    return state_[slot(idx)].load(std::memory_order_acquire);
  }

  bool is_host_valid(target::FieldGroupIndex idx) const noexcept {
    const target::Residency r = state_[slot(idx)].load(std::memory_order_acquire);
    return r == target::Residency::kHostValid || r == target::Residency::kBothValid;
  }

  bool is_device_valid(target::FieldGroupIndex idx) const noexcept {
    const target::Residency r = state_[slot(idx)].load(std::memory_order_acquire);
    return r == target::Residency::kDeviceValid || r == target::Residency::kBothValid;
  }

  void *device_ptr(target::FieldGroupIndex idx) const noexcept {
    return d_ptr_[slot(idx)].load(std::memory_order_acquire);
  }

  std::size_t device_bytes(target::FieldGroupIndex idx) const noexcept {
    return d_bytes_[slot(idx)].load(std::memory_order_acquire);
  }

  // Record initial host slab allocation for field group idx; under unified
  // memory, alias d_ptr_ to h_slab and mark both sides valid.
  void mark_host_allocated(target::FieldGroupIndex idx, void *h_slab = nullptr,
                           std::size_t bytes = 0) noexcept;

  // Invalidate any discrete device mirror after a host-side write to idx
  // (no-op if kUnallocated; keeps kBothValid under unified memory).
  void mark_host_dirty(target::FieldGroupIndex idx) noexcept;

  // Invalidate host coherence after a device-side write to idx (no-op if
  // kUnallocated; keeps kBothValid under unified memory).
  void mark_device_dirty(target::FieldGroupIndex idx) noexcept;

  // Replace group idx's pooled device slab with an externally allocated
  // buffer new_d_ptr of size new_bytes and set residency to new_state.
  // Callers must externally phase-synchronize slab replacement against any
  // concurrent lock-free require_on_device() readers on the same grid.
  void adopt_device_slab(target::FieldGroupIndex idx, void *new_d_ptr, std::size_t new_bytes,
                         target::Residency new_state) noexcept;

  // Return any discrete device slab for field group idx to EnzoDevicePool
  // and reset its residency to kUnallocated.
  void release_group(target::FieldGroupIndex idx) noexcept;

  // Free all pooled discrete device slabs across every field group and reset
  // all residency states to kUnallocated.
  void release_all() noexcept;

  // Ensure active_bytes of field group idx are resident and coherent on the
  // GPU for the requested AccessMode, returning the device slab pointer (or
  // h_slab under USM, or nullptr when GPU offload is inactive). Seqlock-guarded
  // lock-free fast path for steady-state already-resident slabs eliminates
  // ~100M mutex locks without torn reads or premature publication.
  // Callers must externally phase-synchronize slab release/reallocation
  // (release_group/evict_to_host/slab growth) against concurrent readers.
  void *require_on_device(target::FieldGroupIndex idx, target::AccessMode mode, void *h_slab,
                          std::size_t active_bytes, int level = 0) {
    if (active_bytes == 0 || h_slab == nullptr) {
      return nullptr;
    }
    const std::size_t s = slot(idx);
    if (target::gpu_active() && !target::unified_memory_compiled()) {
      const std::uint64_t s1 = seq_[s].load(std::memory_order_acquire);
      if ((s1 & std::uint64_t(1u)) == 0u) {
        const target::Residency r = state_[s].load(std::memory_order_relaxed);
        void *p = d_ptr_[s].load(std::memory_order_relaxed);
        const std::size_t b = d_bytes_[s].load(std::memory_order_relaxed);
        std::atomic_thread_fence(std::memory_order_acquire);
        if (seq_[s].load(std::memory_order_relaxed) == s1 &&
            (r == target::Residency::kDeviceValid ||
             (r == target::Residency::kBothValid && mode == target::AccessMode::kReadOnly)) &&
            p != nullptr && b >= active_bytes) {
          return p;
        }
      }
    }
    return require_on_device_slow(idx, mode, h_slab, active_bytes, level);
  }

  /* Variant of require_on_device for uniform-stride multi-field slabs where
     bits set in zero_field_mask identify fields known to be identically 0.0:
     uploads contiguous non-zero runs via H2D and zeroes contiguous zero runs
     directly on GPU via zero_device_slab (cuMemsetD8), avoiding PCIe traffic
     for newly appended zero fields (e.g., restart RT fields). */
  void *require_on_device_masked(target::FieldGroupIndex idx, target::AccessMode mode, void *h_slab,
                                 int num_fields, std::size_t field_bytes,
                                 std::uint64_t zero_field_mask, bool host_has_uninit_zeros,
                                 int level = 0);

  // Ensure active_bytes of field group idx are coherent in host slab h_slab
  // for the requested AccessMode, issuing a D2H copy when device data is
  // newer than host. Thread-safe via mtx_; updates residency state.
  void require_on_host(target::FieldGroupIndex idx, target::AccessMode mode, void *h_slab,
                       std::size_t active_bytes, int level = 0) {
    if (active_bytes == 0 || h_slab == nullptr) {
      return;
    }
    const std::size_t s = slot(idx);
    if (target::gpu_active() && !target::unified_memory_compiled()) {
      const std::uint64_t s1 = seq_[s].load(std::memory_order_acquire);
      if ((s1 & std::uint64_t(1u)) == 0u) {
        const target::Residency r = state_[s].load(std::memory_order_relaxed);
        std::atomic_thread_fence(std::memory_order_acquire);
        if (seq_[s].load(std::memory_order_relaxed) == s1 &&
            (r == target::Residency::kHostValid ||
             (r == target::Residency::kBothValid && mode == target::AccessMode::kReadOnly))) {
          return;
        }
      }
    }
    require_on_host_slow(idx, mode, h_slab, active_bytes, level);
  }

  // Free the discrete device slab for field group idx and return freed bytes,
  // first copying device data back to h_slab via D2H unless discard_device is
  // true or the host copy is already valid. Thread-safe via mtx_.
  std::size_t evict_to_host(target::FieldGroupIndex idx, void *h_slab, std::size_t active_bytes,
                            int level = 0, bool discard_device = false);

 private:
  void *require_on_device_slow(target::FieldGroupIndex idx, target::AccessMode mode, void *h_slab,
                               std::size_t active_bytes, int level);
  void require_on_host_slow(target::FieldGroupIndex idx, target::AccessMode mode, void *h_slab,
                            std::size_t active_bytes, int level);

  struct ScopedSeqWrite {
    std::atomic<std::uint64_t> &seq;
    explicit ScopedSeqWrite(std::atomic<std::uint64_t> &s) noexcept : seq(s) {
      // Acquire-release RMW prevents subsequent payload stores from hoisting
      // above the odd sequence transition on weakly ordered architectures.
      seq.fetch_add(1u, std::memory_order_acq_rel);
    }
    ~ScopedSeqWrite() noexcept { seq.fetch_add(1u, std::memory_order_release); }
    ScopedSeqWrite(const ScopedSeqWrite &) = delete;
    ScopedSeqWrite &operator=(const ScopedSeqWrite &) = delete;
  };

  static constexpr std::size_t slot(target::FieldGroupIndex idx) noexcept {
    return static_cast<std::size_t>(idx);
  }

  target::Residency get_state_locked(std::size_t s) const noexcept {
    return state_[s].load(std::memory_order_relaxed);
  }

  void set_state_locked(std::size_t s, target::Residency r) noexcept {
    state_[s].store(r, std::memory_order_release);
  }

  bool is_host_valid_locked(std::size_t s) const noexcept {
    const target::Residency r = get_state_locked(s);
    return r == target::Residency::kHostValid || r == target::Residency::kBothValid;
  }

  bool is_device_valid_locked(std::size_t s) const noexcept {
    const target::Residency r = get_state_locked(s);
    return r == target::Residency::kDeviceValid || r == target::Residency::kBothValid;
  }

  mutable std::mutex mtx_;
  std::array<std::atomic<std::uint64_t>, target::kNumFieldGroups> seq_;
  std::array<std::atomic<target::Residency>, target::kNumFieldGroups> state_;
  std::array<std::atomic<void *>, target::kNumFieldGroups> d_ptr_;
  std::array<std::atomic<std::size_t>, target::kNumFieldGroups> d_bytes_;
};

}  // namespace enzo

#endif  // ENZO_GRID_DEVICE_STATE_H_
