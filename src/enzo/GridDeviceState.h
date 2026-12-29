/***********************************************************************
/
/  PER-GRID HOST/DEVICE RESIDENCY TRACKER
/
/  PURPOSE:
/    Tracks 2-bit residency state (kUnallocated, kHostValid, kDeviceValid,
/    kBothValid) and pooled discrete device mirrors for each field group
/    on a grid, eliminating redundant H2D and D2H transfers.
/
************************************************************************/

#ifndef ENZO_GRID_DEVICE_STATE_H_
#define ENZO_GRID_DEVICE_STATE_H_

#include <algorithm>
#include <array>
#include <atomic>
#include <cstddef>
#include <cstdint>
#include <mutex>

#include "EnzoDevicePool.h"
#include "EnzoTarget.h"
#include "macros_and_parameters.h"

namespace enzo {

class GridDeviceState {
 public:
  GridDeviceState() noexcept {
    for (std::size_t s = 0; s < target::kNumFieldGroups; ++s) {
      seq_[s].store(0u, std::memory_order_relaxed);
      state_[s].store(target::Residency::kUnallocated, std::memory_order_relaxed);
      d_ptr_[s].store(nullptr, std::memory_order_relaxed);
      d_bytes_[s].store(0, std::memory_order_relaxed);
    }
  }

  ~GridDeviceState() noexcept { release_all(); }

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
                           std::size_t bytes = 0) noexcept {
    std::lock_guard<std::mutex> lock(mtx_);
    const std::size_t s = slot(idx);
    ScopedSeqWrite seq_guard(seq_[s]);
    if (target::unified_memory_compiled()) {
      d_ptr_[s].store(h_slab, std::memory_order_release);
      d_bytes_[s].store(bytes, std::memory_order_release);
      set_state_locked(s, target::Residency::kBothValid);
    } else {
      set_state_locked(s, target::Residency::kHostValid);
    }
  }

  // Invalidate any discrete device mirror after a host-side write to idx
  // (no-op if kUnallocated; keeps kBothValid under unified memory).
  void mark_host_dirty(target::FieldGroupIndex idx) noexcept {
    std::lock_guard<std::mutex> lock(mtx_);
    const std::size_t s = slot(idx);
    if (get_state_locked(s) != target::Residency::kUnallocated) {
      ScopedSeqWrite seq_guard(seq_[s]);
      set_state_locked(s, target::unified_memory_compiled() ? target::Residency::kBothValid
                                                            : target::Residency::kHostValid);
    }
  }

  // Invalidate host coherence after a device-side write to idx (no-op if
  // kUnallocated; keeps kBothValid under unified memory).
  void mark_device_dirty(target::FieldGroupIndex idx) noexcept {
    std::lock_guard<std::mutex> lock(mtx_);
    const std::size_t s = slot(idx);
    if (get_state_locked(s) != target::Residency::kUnallocated) {
      ScopedSeqWrite seq_guard(seq_[s]);
      set_state_locked(s, target::unified_memory_compiled() ? target::Residency::kBothValid
                                                            : target::Residency::kDeviceValid);
    }
  }

  // Replace group idx's pooled device slab with an externally allocated
  // buffer new_d_ptr of size new_bytes and set residency to new_state.
  // Callers must externally phase-synchronize slab replacement against any
  // concurrent lock-free require_on_device() readers on the same grid.
  void adopt_device_slab(target::FieldGroupIndex idx, void *new_d_ptr, std::size_t new_bytes,
                         target::Residency new_state) noexcept {
    void *old_p = nullptr;
    std::size_t old_b = 0;
    {
      std::lock_guard<std::mutex> lock(mtx_);
      const std::size_t s = slot(idx);
      ScopedSeqWrite seq_guard(seq_[s]);
      old_p = d_ptr_[s].load(std::memory_order_relaxed);
      old_b = d_bytes_[s].load(std::memory_order_relaxed);
      d_ptr_[s].store(new_d_ptr, std::memory_order_release);
      d_bytes_[s].store(new_bytes, std::memory_order_release);
      set_state_locked(
          s, target::unified_memory_compiled() ? target::Residency::kBothValid : new_state);
    }
    if (old_p != nullptr && old_p != new_d_ptr && !target::unified_memory_compiled()) {
      device_pool::free_device_slab(old_p, old_b);
    }
  }

  // Return any discrete device slab for field group idx to EnzoDevicePool
  // and reset its residency to kUnallocated.
  void release_group(target::FieldGroupIndex idx) noexcept {
    const std::size_t s = slot(idx);
    if (d_ptr_[s].load(std::memory_order_acquire) == nullptr &&
        state_[s].load(std::memory_order_acquire) == target::Residency::kUnallocated) {
      return;
    }
    void *old_p = nullptr;
    std::size_t old_b = 0;
    {
      std::lock_guard<std::mutex> lock(mtx_);
      ScopedSeqWrite seq_guard(seq_[s]);
      old_p = d_ptr_[s].load(std::memory_order_relaxed);
      old_b = d_bytes_[s].load(std::memory_order_relaxed);
      set_state_locked(s, target::Residency::kUnallocated);
      d_ptr_[s].store(nullptr, std::memory_order_release);
      d_bytes_[s].store(0, std::memory_order_release);
    }
    if (old_p != nullptr && !target::unified_memory_compiled()) {
      device_pool::free_device_slab(old_p, old_b);
    }
  }

  // Free all pooled discrete device slabs across every field group and reset
  // all residency states to kUnallocated.
  void release_all() noexcept {
    std::array<void *, target::kNumFieldGroups> old_ptrs{};
    std::array<std::size_t, target::kNumFieldGroups> old_bytes{};
    {
      std::lock_guard<std::mutex> lock(mtx_);
      for (std::size_t s = 0; s < target::kNumFieldGroups; ++s) {
        ScopedSeqWrite seq_guard(seq_[s]);
        old_ptrs[s] = d_ptr_[s].load(std::memory_order_relaxed);
        old_bytes[s] = d_bytes_[s].load(std::memory_order_relaxed);
        set_state_locked(s, target::Residency::kUnallocated);
        d_ptr_[s].store(nullptr, std::memory_order_release);
        d_bytes_[s].store(0, std::memory_order_release);
      }
    }
    if (!target::unified_memory_compiled()) {
      for (std::size_t s = 0; s < target::kNumFieldGroups; ++s) {
        if (old_ptrs[s] != nullptr) {
          device_pool::free_device_slab(old_ptrs[s], old_bytes[s]);
        }
      }
    }
  }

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
    void *slab_to_free = nullptr;
    std::size_t bytes_to_free = 0;
    void *result = nullptr;
    {
      std::lock_guard<std::mutex> lock(mtx_);
      ScopedSeqWrite seq_guard(seq_[s]);

      if (!target::gpu_active()) {
        if (get_state_locked(s) == target::Residency::kUnallocated) {
          set_state_locked(s, target::Residency::kHostValid);
        }
        return nullptr;
      }

      if (target::unified_memory_compiled()) {
        d_ptr_[s].store(h_slab, std::memory_order_release);
        d_bytes_[s].store(active_bytes, std::memory_order_release);
        set_state_locked(s, target::Residency::kBothValid);
        return h_slab;
      }

      // Discrete device mirror mode: allocate and fully populate new_d BEFORE
      // publishing d_ptr_/d_bytes_, and free old cur_d only after publication.
      std::size_t valid_d_bytes = 0;
      const bool was_device_valid = is_device_valid_locked(s);
      void *cur_d = d_ptr_[s].load(std::memory_order_relaxed);
      const std::size_t old_bytes = d_bytes_[s].load(std::memory_order_relaxed);
      if (cur_d == nullptr || old_bytes < active_bytes) {
        void *new_d = device_pool::alloc_device_slab(active_bytes);
        if (cur_d != nullptr) {
          if (mode != target::AccessMode::kWriteOverwrite && was_device_valid && old_bytes > 0) {
            valid_d_bytes = std::min(old_bytes, active_bytes);
            device_pool::memcpy_d2d(new_d, cur_d, valid_d_bytes);
          }
          slab_to_free = cur_d;
          bytes_to_free = old_bytes;
        }
        if (mode != target::AccessMode::kWriteOverwrite && was_device_valid &&
            valid_d_bytes < active_bytes) {
          const std::size_t tail_bytes = active_bytes - valid_d_bytes;
          if (is_host_valid_locked(s)) {
            device_pool::memcpy_h2d(static_cast<char *>(new_d) + valid_d_bytes,
                                    static_cast<const char *>(h_slab) + valid_d_bytes, tail_bytes,
                                    level, idx);
          } else {
            device_pool::zero_device_slab(static_cast<char *>(new_d) + valid_d_bytes, tail_bytes);
          }
        }
        cur_d = new_d;
        d_ptr_[s].store(cur_d, std::memory_order_release);
        d_bytes_[s].store(active_bytes, std::memory_order_release);
      }

      // Synchronize host->device contents if needed and update residency state.
      if (mode == target::AccessMode::kWriteOverwrite) {
        set_state_locked(s, target::Residency::kDeviceValid);
        result = cur_d;
      } else {
        if (!is_device_valid_locked(s)) {
          device_pool::memcpy_h2d(cur_d, h_slab, active_bytes, level, idx);
          set_state_locked(s, (mode == target::AccessMode::kReadOnly)
                                  ? target::Residency::kBothValid
                                  : target::Residency::kDeviceValid);
        } else if (mode == target::AccessMode::kReadWrite) {
          set_state_locked(s, target::Residency::kDeviceValid);
        }
        result = cur_d;
      }
    }
    if (slab_to_free != nullptr) {
      device_pool::free_device_slab(slab_to_free, bytes_to_free);
    }
    return result;
  }

  /* Variant of require_on_device for uniform-stride multi-field slabs where
     bits set in zero_field_mask identify fields known to be identically 0.0:
     uploads contiguous non-zero runs via H2D and zeroes contiguous zero runs
     directly on GPU via zero_device_slab (cuMemsetD8), avoiding PCIe traffic
     for newly appended zero fields (e.g., restart RT fields). */
  void *require_on_device_masked(target::FieldGroupIndex idx, target::AccessMode mode, void *h_slab,
                                 int num_fields, std::size_t field_bytes,
                                 std::uint64_t zero_field_mask, bool host_has_uninit_zeros,
                                 int level = 0) {
    const std::size_t active_bytes = static_cast<std::size_t>(num_fields) * field_bytes;
    if (active_bytes == 0 || h_slab == nullptr) {
      return nullptr;
    }
    if (zero_field_mask == 0 || !target::gpu_active() || target::unified_memory_compiled() ||
        mode == target::AccessMode::kWriteOverwrite) {
      return require_on_device(idx, mode, h_slab, active_bytes, level);
    }

    void *slab_to_free = nullptr;
    std::size_t bytes_to_free = 0;
    void *cur_d = nullptr;
    {
      std::unique_lock<std::mutex> lock(mtx_);
      const std::size_t s = slot(idx);
      cur_d = d_ptr_[s].load(std::memory_order_relaxed);
      const std::size_t cur_b = d_bytes_[s].load(std::memory_order_relaxed);
      if (is_device_valid_locked(s)) {
        if (cur_d == nullptr || cur_b < active_bytes) {
          lock.unlock();
          return require_on_device(idx, mode, h_slab, active_bytes, level);
        }
        if (mode == target::AccessMode::kReadWrite) {
          ScopedSeqWrite seq_guard(seq_[s]);
          set_state_locked(s, target::Residency::kDeviceValid);
        }
        return cur_d;
      }

      ScopedSeqWrite seq_guard(seq_[s]);
      if (cur_d == nullptr || cur_b < active_bytes) {
        void *new_d = device_pool::alloc_device_slab(active_bytes);
        if (cur_d != nullptr) {
          slab_to_free = cur_d;
          bytes_to_free = cur_b;
        }
        cur_d = new_d;
      }

      // Suppress cuMemsetD8 splitting for short zero runs (<16 KiB at slab edges,
      // <64 KiB interior) when host memory is already zeroed, favoring one H2D.
      std::uint64_t eff_zero_mask = zero_field_mask;
      if (!host_has_uninit_zeros && eff_zero_mask != 0) {
        int rf = 0;
        while (rf < num_fields && rf < 64) {
          if (((eff_zero_mask >> rf) & std::uint64_t(1)) == 0) {
            ++rf;
            continue;
          }
          int rf_end = rf + 1;
          while (rf_end < num_fields && rf_end < 64 &&
                 (((eff_zero_mask >> rf_end) & std::uint64_t(1)) != 0)) {
            ++rf_end;
          }
          const std::size_t run_bytes = static_cast<std::size_t>(rf_end - rf) * field_bytes;
          const bool is_edge = (rf == 0 || rf_end == num_fields);
          const std::size_t min_bytes = is_edge ? 16384u : 65536u;
          if (run_bytes < min_bytes) {
            for (int k = rf; k < rf_end; ++k) {
              eff_zero_mask &= ~(std::uint64_t(1) << k);
            }
          }
          rf = rf_end;
        }
      }

      // Upload non-zero spans via H2D and zero remaining masked spans on GPU
      // BEFORE publishing d_ptr_/d_bytes_ and device-valid residency.
      if (eff_zero_mask == 0) {
        device_pool::memcpy_h2d(cur_d, h_slab, active_bytes, level, idx);
      } else {
        device_pool::ScopedBatchH2D local_batch(/*only_if_inactive=*/true);
        int f = 0;
        while (f < num_fields) {
          const bool is_zero = (f < 64) && (((eff_zero_mask >> f) & std::uint64_t(1)) != 0);
          int f_end = f + 1;
          while (f_end < num_fields) {
            const bool next_zero =
                (f_end < 64) && (((eff_zero_mask >> f_end) & std::uint64_t(1)) != 0);
            if (next_zero != is_zero) {
              break;
            }
            ++f_end;
          }
          const std::size_t off = static_cast<std::size_t>(f) * field_bytes;
          const std::size_t len = static_cast<std::size_t>(f_end - f) * field_bytes;
          if (is_zero) {
            device_pool::zero_device_slab(static_cast<char *>(cur_d) + off, len);
          } else {
            device_pool::memcpy_h2d(static_cast<char *>(cur_d) + off,
                                    static_cast<const char *>(h_slab) + off, len, level, idx);
          }
          f = f_end;
        }
      }

      d_ptr_[s].store(cur_d, std::memory_order_release);
      d_bytes_[s].store(active_bytes, std::memory_order_release);
      set_state_locked(s, (mode == target::AccessMode::kReadOnly && !host_has_uninit_zeros)
                              ? target::Residency::kBothValid
                              : target::Residency::kDeviceValid);
    }
    if (slab_to_free != nullptr) {
      device_pool::free_device_slab(slab_to_free, bytes_to_free);
    }
    return cur_d;
  }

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
    std::lock_guard<std::mutex> lock(mtx_);
    ScopedSeqWrite seq_guard(seq_[s]);

    if (!target::gpu_active() || target::unified_memory_compiled()) {
      if (get_state_locked(s) != target::Residency::kUnallocated &&
          !target::unified_memory_compiled() && mode != target::AccessMode::kReadOnly) {
        set_state_locked(s, target::Residency::kHostValid);
      }
      return;
    }

    // Synchronize device->host contents if needed and update residency state.
    if (mode == target::AccessMode::kWriteOverwrite) {
      set_state_locked(s, target::Residency::kHostValid);
      return;
    }

    void *cur_d = d_ptr_[s].load(std::memory_order_relaxed);
    const std::size_t cur_b = d_bytes_[s].load(std::memory_order_relaxed);
    if (!is_host_valid_locked(s) && is_device_valid_locked(s) && cur_d != nullptr) {
      const std::size_t copy_bytes = std::min(active_bytes, cur_b);
      if (copy_bytes > 0) {
        device_pool::memcpy_d2h(h_slab, cur_d, copy_bytes, level, idx);
      }
      set_state_locked(s, (mode == target::AccessMode::kReadOnly) ? target::Residency::kBothValid
                                                                  : target::Residency::kHostValid);
    } else if (mode == target::AccessMode::kReadWrite &&
               get_state_locked(s) != target::Residency::kUnallocated) {
      set_state_locked(s, target::Residency::kHostValid);
    }
  }

  // Free the discrete device slab for field group idx and return freed bytes,
  // first copying device data back to h_slab via D2H unless discard_device is
  // true or the host copy is already valid. Thread-safe via mtx_.
  std::size_t evict_to_host(target::FieldGroupIndex idx, void *h_slab, std::size_t active_bytes,
                            int level = 0, bool discard_device = false) {
    void *cur_d = nullptr;
    std::size_t cur_b = 0;
    {
      std::lock_guard<std::mutex> lock(mtx_);
      const std::size_t s = slot(idx);
      cur_d = d_ptr_[s].load(std::memory_order_relaxed);
      cur_b = d_bytes_[s].load(std::memory_order_relaxed);
      if (!target::gpu_active() || target::unified_memory_compiled() || cur_d == nullptr) {
        return 0;
      }
      ScopedSeqWrite seq_guard(seq_[s]);
      if (!discard_device && !is_host_valid_locked(s) && is_device_valid_locked(s) &&
          h_slab != nullptr && active_bytes > 0) {
        const std::size_t copy_bytes = std::min(active_bytes, cur_b);
        if (copy_bytes > 0) {
          device_pool::memcpy_d2h(h_slab, cur_d, copy_bytes, level, idx);
        }
      }
      const target::Residency cur = get_state_locked(s);
      if (discard_device) {
        if ((cur == target::Residency::kBothValid || cur == target::Residency::kHostValid) &&
            h_slab != nullptr) {
          set_state_locked(s, target::Residency::kHostValid);
        } else {
          set_state_locked(s, target::Residency::kUnallocated);
        }
      } else if (cur != target::Residency::kUnallocated) {
        set_state_locked(s, target::Residency::kHostValid);
      }
      d_ptr_[s].store(nullptr, std::memory_order_release);
      d_bytes_[s].store(0, std::memory_order_release);
    }
    device_pool::free_device_slab(cur_d, cur_b);
    return cur_b;
  }

 private:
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
