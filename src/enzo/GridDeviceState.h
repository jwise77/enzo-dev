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
#include <cstddef>
#include <cstdint>

#include "EnzoDevicePool.h"
#include "EnzoTarget.h"
#include "macros_and_parameters.h"

namespace enzo {

class GridDeviceState {
 public:
  GridDeviceState() noexcept {
    state_.fill(target::Residency::kUnallocated);
    d_ptr_.fill(nullptr);
    d_bytes_.fill(0);
  }

  ~GridDeviceState() noexcept { release_all(); }

  GridDeviceState(const GridDeviceState &) = delete;
  GridDeviceState &operator=(const GridDeviceState &) = delete;

  target::Residency residency(target::FieldGroupIndex idx) const noexcept {
    return state_[slot(idx)];
  }

  bool is_host_valid(target::FieldGroupIndex idx) const noexcept {
    const target::Residency r = state_[slot(idx)];
    return r == target::Residency::kHostValid || r == target::Residency::kBothValid;
  }

  bool is_device_valid(target::FieldGroupIndex idx) const noexcept {
    const target::Residency r = state_[slot(idx)];
    return r == target::Residency::kDeviceValid || r == target::Residency::kBothValid;
  }

  void *device_ptr(target::FieldGroupIndex idx) const noexcept { return d_ptr_[slot(idx)]; }

  std::size_t device_bytes(target::FieldGroupIndex idx) const noexcept {
    return d_bytes_[slot(idx)];
  }

  void mark_host_allocated(target::FieldGroupIndex idx, void *h_slab = nullptr,
                           std::size_t bytes = 0) noexcept {
    const std::size_t s = slot(idx);
    if (target::unified_memory_compiled()) {
      d_ptr_[s] = h_slab;
      d_bytes_[s] = bytes;
      state_[s] = target::Residency::kBothValid;
    } else {
      state_[s] = target::Residency::kHostValid;
    }
  }

  void mark_host_dirty(target::FieldGroupIndex idx) noexcept {
    const std::size_t s = slot(idx);
    if (state_[s] != target::Residency::kUnallocated) {
      state_[s] = target::unified_memory_compiled() ? target::Residency::kBothValid
                                                    : target::Residency::kHostValid;
    }
  }

  void mark_device_dirty(target::FieldGroupIndex idx) noexcept {
    const std::size_t s = slot(idx);
    if (state_[s] != target::Residency::kUnallocated) {
      state_[s] = target::unified_memory_compiled() ? target::Residency::kBothValid
                                                    : target::Residency::kDeviceValid;
    }
  }

  void adopt_device_slab(target::FieldGroupIndex idx, void *new_d_ptr, std::size_t new_bytes,
                         target::Residency new_state) noexcept {
    const std::size_t s = slot(idx);
    if (d_ptr_[s] != nullptr && d_ptr_[s] != new_d_ptr && !target::unified_memory_compiled()) {
      device_pool::free_device_slab(d_ptr_[s], d_bytes_[s]);
    }
    d_ptr_[s] = new_d_ptr;
    d_bytes_[s] = new_bytes;
    state_[s] = target::unified_memory_compiled() ? target::Residency::kBothValid : new_state;
  }

  void release_group(target::FieldGroupIndex idx) noexcept {
    const std::size_t s = slot(idx);
    if (d_ptr_[s] != nullptr && !target::unified_memory_compiled()) {
      device_pool::free_device_slab(d_ptr_[s], d_bytes_[s]);
    }
    d_ptr_[s] = nullptr;
    d_bytes_[s] = 0;
    state_[s] = target::Residency::kUnallocated;
  }

  void release_all() noexcept {
    for (std::size_t s = 0; s < target::kNumFieldGroups; ++s) {
      if (d_ptr_[s] != nullptr && !target::unified_memory_compiled()) {
        device_pool::free_device_slab(d_ptr_[s], d_bytes_[s]);
      }
      d_ptr_[s] = nullptr;
      d_bytes_[s] = 0;
      state_[s] = target::Residency::kUnallocated;
    }
  }

  void *require_on_device(target::FieldGroupIndex idx, target::AccessMode mode, void *h_slab,
                          std::size_t active_bytes, Eint level = 0) {
    const std::size_t s = slot(idx);
    if (active_bytes == 0 || h_slab == nullptr) {
      return nullptr;
    }

    if (!target::gpu_active()) {
      if (state_[s] == target::Residency::kUnallocated) {
        state_[s] = target::Residency::kHostValid;
      }
      return nullptr;
    }

    if (target::unified_memory_compiled()) {
      d_ptr_[s] = h_slab;
      d_bytes_[s] = active_bytes;
      state_[s] = target::Residency::kBothValid;
      return h_slab;
    }

    // Discrete device mirror mode: ensure pooled device slab covers active_bytes.
    if (d_ptr_[s] == nullptr || d_bytes_[s] < active_bytes) {
      void *new_d = device_pool::alloc_device_slab(active_bytes);
      if (d_ptr_[s] != nullptr) {
        if (mode != target::AccessMode::kWriteOverwrite && is_device_valid(idx) &&
            d_bytes_[s] > 0) {
          device_pool::memcpy_d2d(new_d, d_ptr_[s], std::min(d_bytes_[s], active_bytes));
        }
        device_pool::free_device_slab(d_ptr_[s], d_bytes_[s]);
      }
      d_ptr_[s] = new_d;
      d_bytes_[s] = active_bytes;
    }

    if (mode == target::AccessMode::kWriteOverwrite) {
      state_[s] = target::Residency::kDeviceValid;
      return d_ptr_[s];
    }

    if (!is_device_valid(idx)) {
      device_pool::memcpy_h2d(d_ptr_[s], h_slab, active_bytes, level, idx);
      state_[s] = (mode == target::AccessMode::kReadOnly) ? target::Residency::kBothValid
                                                          : target::Residency::kDeviceValid;
    } else if (mode == target::AccessMode::kReadWrite) {
      state_[s] = target::Residency::kDeviceValid;
    }

    return d_ptr_[s];
  }

  void require_on_host(target::FieldGroupIndex idx, target::AccessMode mode, void *h_slab,
                       std::size_t active_bytes, Eint level = 0) {
    const std::size_t s = slot(idx);
    if (active_bytes == 0 || h_slab == nullptr) {
      return;
    }

    if (!target::gpu_active() || target::unified_memory_compiled()) {
      if (state_[s] != target::Residency::kUnallocated && !target::unified_memory_compiled() &&
          mode != target::AccessMode::kReadOnly) {
        state_[s] = target::Residency::kHostValid;
      }
      return;
    }

    if (mode == target::AccessMode::kWriteOverwrite) {
      state_[s] = target::Residency::kHostValid;
      return;
    }

    if (!is_host_valid(idx) && is_device_valid(idx) && d_ptr_[s] != nullptr) {
      device_pool::memcpy_d2h(h_slab, d_ptr_[s], active_bytes, level, idx);
      state_[s] = (mode == target::AccessMode::kReadOnly) ? target::Residency::kBothValid
                                                          : target::Residency::kHostValid;
    } else if (mode == target::AccessMode::kReadWrite &&
               state_[s] != target::Residency::kUnallocated) {
      state_[s] = target::Residency::kHostValid;
    }
  }

  std::size_t evict_to_host(target::FieldGroupIndex idx, void *h_slab, std::size_t active_bytes,
                            Eint level = 0, bool discard_device = false) {
    const std::size_t s = slot(idx);
    if (!target::gpu_active() || target::unified_memory_compiled() || d_ptr_[s] == nullptr) {
      return 0;
    }
    if (!discard_device && !is_host_valid(idx) && is_device_valid(idx) && h_slab != nullptr &&
        active_bytes > 0) {
      device_pool::memcpy_d2h(h_slab, d_ptr_[s], active_bytes, level, idx);
    }
    const std::size_t freed = d_bytes_[s];
    device_pool::free_device_slab(d_ptr_[s], d_bytes_[s]);
    d_ptr_[s] = nullptr;
    d_bytes_[s] = 0;
    if (discard_device) {
      if ((state_[s] == target::Residency::kBothValid ||
           state_[s] == target::Residency::kHostValid) &&
          h_slab != nullptr) {
        state_[s] = target::Residency::kHostValid;
      } else {
        state_[s] = target::Residency::kUnallocated;
      }
    } else if (state_[s] != target::Residency::kUnallocated) {
      state_[s] = target::Residency::kHostValid;
    }
    return freed;
  }

 private:
  static constexpr std::size_t slot(target::FieldGroupIndex idx) noexcept {
    return static_cast<std::size_t>(idx);
  }

  std::array<target::Residency, target::kNumFieldGroups> state_;
  std::array<void *, target::kNumFieldGroups> d_ptr_;
  std::array<std::size_t, target::kNumFieldGroups> d_bytes_;
};

}  // namespace enzo

#endif  // ENZO_GRID_DEVICE_STATE_H_
