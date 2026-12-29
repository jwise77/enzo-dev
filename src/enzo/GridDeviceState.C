/***********************************************************************
/
/  PER-GRID HOST/DEVICE RESIDENCY TRACKER (OUT-OF-LINE IMPLEMENTATION)
/
/  PURPOSE:
/    Out-of-line slow-path implementations for enzo::GridDeviceState so
/    Grid.h consumers do not transitively parse <algorithm> or
/    EnzoDevicePool.h across ~850 translation units.
/
************************************************************************/

#include "GridDeviceState.h"

#include <algorithm>

#include "EnzoDevicePool.h"

namespace enzo {

GridDeviceState::GridDeviceState() noexcept {
  for (std::size_t s = 0; s < target::kNumFieldGroups; ++s) {
    seq_[s].store(0u, std::memory_order_relaxed);
    state_[s].store(target::Residency::kUnallocated, std::memory_order_relaxed);
    d_ptr_[s].store(nullptr, std::memory_order_relaxed);
    d_bytes_[s].store(0, std::memory_order_relaxed);
  }
}

GridDeviceState::~GridDeviceState() noexcept {
  release_all();
}

void GridDeviceState::mark_host_allocated(target::FieldGroupIndex idx, void *h_slab,
                                          std::size_t bytes) noexcept {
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

void GridDeviceState::mark_host_dirty(target::FieldGroupIndex idx) noexcept {
  std::lock_guard<std::mutex> lock(mtx_);
  const std::size_t s = slot(idx);
  if (get_state_locked(s) != target::Residency::kUnallocated) {
    ScopedSeqWrite seq_guard(seq_[s]);
    set_state_locked(s, target::unified_memory_compiled() ? target::Residency::kBothValid
                                                          : target::Residency::kHostValid);
  }
}

void GridDeviceState::mark_device_dirty(target::FieldGroupIndex idx) noexcept {
  std::lock_guard<std::mutex> lock(mtx_);
  const std::size_t s = slot(idx);
  if (get_state_locked(s) != target::Residency::kUnallocated) {
    ScopedSeqWrite seq_guard(seq_[s]);
    set_state_locked(s, target::unified_memory_compiled() ? target::Residency::kBothValid
                                                          : target::Residency::kDeviceValid);
  }
}

// Replace group idx's pooled discrete device slab with externally allocated
// `new_d_ptr` (`new_bytes`) under mtx_ + seqlock publication, returning any
// superseded discrete slab to EnzoDevicePool outside the lock. Under unified
// memory, keeps residency at kBothValid without freeing the old pointer.
void GridDeviceState::adopt_device_slab(target::FieldGroupIndex idx, void *new_d_ptr,
                                        std::size_t new_bytes,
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
    set_state_locked(s,
                     target::unified_memory_compiled() ? target::Residency::kBothValid : new_state);
  }
  if (old_p != nullptr && old_p != new_d_ptr && !target::unified_memory_compiled()) {
    device_pool::free_device_slab(old_p, old_b);
  }
}

void GridDeviceState::release_group(target::FieldGroupIndex idx) noexcept {
  void *old_p = nullptr;
  std::size_t old_b = 0;
  {
    std::lock_guard<std::mutex> lock(mtx_);
    const std::size_t s = slot(idx);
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

// Reset residency to kUnallocated and clear device slab metadata across all
// field groups under mtx_ + per-slot seqlock write guards, then return any
// discrete device slabs to EnzoDevicePool after releasing the mutex.
void GridDeviceState::release_all() noexcept {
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

// Out-of-line slow path for require_on_device() when the lock-free seqlock
// fast path misses. Serializes on mtx_ + ScopedSeqWrite to handle GPU-inactive
// and unified-memory aliasing, grow/reallocate discrete slabs (preserving valid
// prefix via D2D and syncing or zeroing newly appended tail bytes before
// publication), perform H2D upload when stale, and free superseded slabs
// outside the mutex.
void *GridDeviceState::require_on_device_slow(target::FieldGroupIndex idx, target::AccessMode mode,
                                              void *h_slab, std::size_t active_bytes, int level) {
  const std::size_t s = slot(idx);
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

// Masked variant of require_on_device() for uniform-stride multi-field slabs
// (`num_fields * field_bytes` bytes) where set bits in `zero_field_mask` mark
// fields known to be identically zero (e.g., freshly appended RT fields).
//
// Algorithm steps:
//   Step 1: Delegate trivial, GPU-inactive, unified-memory, or overwrite calls
//           to require_on_device(); return immediately if device is already
//           valid and large enough under mtx_.
//   Step 2: Allocate or grow the discrete slab and coalesce short zero runs
//           (<16 KiB at slab edges, <64 KiB interior) into contiguous H2D
//           transfers when host memory is already zero-initialized.
//   Step 3: Upload contiguous non-zero runs via batched H2D and zero remaining
//           masked runs on-device via zero_device_slab before publishing
//           d_ptr_/d_bytes_ and residency under ScopedSeqWrite, freeing any
//           replaced slab outside mtx_.
void *GridDeviceState::require_on_device_masked(target::FieldGroupIndex idx,
                                                target::AccessMode mode, void *h_slab,
                                                int num_fields, std::size_t field_bytes,
                                                std::uint64_t zero_field_mask,
                                                bool host_has_uninit_zeros, int level) {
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

// Out-of-line slow path for require_on_host() when the lock-free seqlock fast
// path misses. Acquires mtx_ + ScopedSeqWrite to copy `min(active_bytes,
// cur_b)` bytes D2H into `h_slab` whenever the discrete device mirror is newer
// than host, and updates residency according to `mode` (or kHostValid on
// kWriteOverwrite / non-USM read-write).
void GridDeviceState::require_on_host_slow(target::FieldGroupIndex idx, target::AccessMode mode,
                                           void *h_slab, std::size_t active_bytes, int level) {
  const std::size_t s = slot(idx);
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

// Evict field group idx's discrete device slab and return the freed byte count
// (0 when GPU offload is inactive, unified memory is compiled, or no slab is
// allocated). Under mtx_ + ScopedSeqWrite, flushes dirty device data back to
// `h_slab` via clamped D2H unless `discard_device` is true, updates residency,
// clears device metadata, and returns the slab to EnzoDevicePool outside mtx_.
std::size_t GridDeviceState::evict_to_host(target::FieldGroupIndex idx, void *h_slab,
                                           std::size_t active_bytes, int level,
                                           bool discard_device) {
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

}  // namespace enzo
