#ifndef ENZO_INCLUDE_ENZO_TARGET_H_
#define ENZO_INCLUDE_ENZO_TARGET_H_

#if defined(ENZO_GPU_GRAPH_DEVICE)
#include "EnzoGraphDeviceStd.h"
#else
#include <atomic>
#include <cctype>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <mutex>
#include <type_traits>
#endif

#include "EnzoTypes.h"

#if defined(_OPENMP) && !defined(ENZO_GPU_GRAPH_DEVICE)
#include <omp.h>
#endif

#if defined(__CUDACC__) || defined(__HIP__)
#define ENZO_HD __host__ __device__
#define ENZO_DEVICE_ONLY __device__
#else
#define ENZO_HD
#define ENZO_DEVICE_ONLY
#endif

#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD) && !defined(ENZO_GPU_GRAPH_DEVICE)
#define ENZO_OMP_PRAGMA(x) _Pragma(#x)
#if _OPENMP >= 202011
#define ENZO_BEGIN_DECLARE_TARGET ENZO_OMP_PRAGMA(omp begin declare target)
#else
#define ENZO_BEGIN_DECLARE_TARGET ENZO_OMP_PRAGMA(omp declare target)
#endif
#define ENZO_END_DECLARE_TARGET ENZO_OMP_PRAGMA(omp end declare target)
#else
#define ENZO_OMP_PRAGMA(x)
#define ENZO_BEGIN_DECLARE_TARGET
#define ENZO_END_DECLARE_TARGET
#endif

#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD) && defined(ENZO_OMP_UNIFIED_MEMORY) && \
    defined(ENZO_OMP_OFFLOAD_TU)
// Purpose: Enforce OpenMP unified-shared-memory semantics for offload translation units and
// provide Enzo's target-offload contract (alignment, field-group bitmasks, residency enums,
// and thread-safe device runtime selection) within namespace enzo::target.
//
// Contract & Design: `omp requires unified_shared_memory` must appear at file scope only in
// translation units compiled with ENZO_OMP_OFFLOAD_TU so pointer-sharing rules match device
// codegen without perturbing plain host TUs. Slab helpers enforce 128-byte coalesced GPU
// alignment (kSlabAlignBytes). RuntimeState uses atomics for lock-free hot reads paired with
// a mutex guarding cold initialization and mode updates.
//
// Layout / Steps:
//   Step 1: Device-resident 128B slab alignment helpers (ENZO_BEGIN_DECLARE_TARGET).
//   Step 2: Device mode, field-group bitmask, access mode, and residency enums.
//   Step 3: Compile-time offload and unified-memory capability predicates.
//   Step 4: Internal RuntimeState storage, ASCII env parsing, and mode application.
//   Step 5: Mutex-guarded public initialization, mode overrides, and mode-name helpers.
//   Step 6: Lock-free public device-active and device-index query accessors.
//
// Residency & Thread-Safety Invariants: MPI ranks local to a node map round-robin onto
// visible devices (local_mpi_rank % num_devices). OMP_TARGET_OFFLOAD=disabled overrides
// ENZO_DEVICE_MODE to kCpu for coherent CPU fallback, while kHostTargetTest routes target
// regions onto the initial host device without requiring GPU hardware. Release stores in
// apply_runtime_mode synchronize with acquire loads on hot query paths.
ENZO_OMP_PRAGMA(omp requires unified_shared_memory)
#endif

namespace enzo::target {

// Step 1: Device-resident 128B alignment helpers for coalesced GPU SoA slab allocations.
// ENZO_BEGIN_DECLARE_TARGET exports slab math to OpenMP target device images.
ENZO_BEGIN_DECLARE_TARGET
inline constexpr std::size_t kSlabAlignBytes = 128;

// Returns element stride guaranteeing 128B alignment; falls back to kSlabAlignBytes elements
// when elem_size does not evenly divide kSlabAlignBytes (e.g., non-power-of-two structs).
constexpr std::size_t slab_elem_alignment(std::size_t elem_size) noexcept {
  return (elem_size == 0)                     ? 1
         : (kSlabAlignBytes % elem_size == 0) ? (kSlabAlignBytes / elem_size)
                                              : kSlabAlignBytes;
}

constexpr std::size_t align_up_elements(std::size_t count, std::size_t elem_size) noexcept {
  const std::size_t align = slab_elem_alignment(elem_size);
  return (count == 0) ? 0 : (((count + align - 1) / align) * align);
}

constexpr std::size_t align_up_bytes(std::size_t bytes) noexcept {
  return (bytes == 0) ? 0 : (((bytes + kSlabAlignBytes - 1) / kSlabAlignBytes) * kSlabAlignBytes);
}
ENZO_END_DECLARE_TARGET

// Step 2: Execution modes and bitmask flags for residency-tracked simulation field groups.
enum class DeviceMode : std::uint8_t {
  kAuto = 0,
  kGpu = 1,
  kCpu = 2,
  kHostTargetTest = 3,
};

enum FieldGroup : std::uint32_t {
  kNone = 0u,
  kBaryons = 1u << 0,
  kOldBaryons = 1u << 1,
  kMhdCt = 1u << 2,
  kOldMhdCt = 1u << 3,
  kPotential = 1u << 4,
  kAccel = 1u << 5,
  kGravMass = 1u << 6,
  kParticles = 1u << 7,
  kFluxes = 1u << 8,
  kRtFields = 1u << 9,
  kFlagging = 1u << 10,
  kGravMassParticles = 1u << 11,
  kParticleAccel = 1u << 12,
  kOldAccel = 1u << 13,
  kAllFields = 0x3FFFu,
};

// Dense 0-based indices matching FieldGroup bits (1u << idx) for fixed-size state arrays.
enum class FieldGroupIndex : std::size_t {
  kBaryons = 0,
  kOldBaryons = 1,
  kMhdCt = 2,
  kOldMhdCt = 3,
  kPotential = 4,
  kAccel = 5,
  kGravMass = 6,
  kParticles = 7,
  kFluxes = 8,
  kRtFields = 9,
  kFlagging = 10,
  kGravMassParticles = 11,
  kParticleAccel = 12,
  kOldAccel = 13,
  kCount = 14,
};

inline constexpr std::size_t kNumFieldGroups = static_cast<std::size_t>(FieldGroupIndex::kCount);

constexpr std::uint32_t field_group_bit(FieldGroupIndex idx) noexcept {
  return 1u << static_cast<std::size_t>(idx);
}

// Access intent and host/device coherence states governing lazy slab transfers.
enum class AccessMode : std::uint8_t {
  kReadOnly = 0,
  kReadWrite = 1,
  kWriteOverwrite = 2,
};

enum class Residency : std::uint8_t {
  kUnallocated = 0,
  kHostValid = 1,
  kDeviceValid = 2,
  kBothValid = 3,
};

// Step 3: Compile-time predicates distinguishing OpenMP offload and USM builds.
#if !defined(ENZO_GPU_GRAPH_DEVICE)
inline constexpr bool offload_compiled() noexcept {
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
  return true;
#else
  return false;
#endif
}

inline constexpr bool unified_memory_compiled() noexcept {
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD) && defined(ENZO_OMP_UNIFIED_MEMORY)
  return true;
#else
  return false;
#endif
}

namespace detail {

// Step 4: Internal atomic device state, ASCII env parsing, and mutex-guarded init.
// Release stores on cold writes pair with acquire loads on lock-free hot queries.
struct RuntimeState {
  std::atomic<bool> initialized{false};
  std::atomic<bool> gpu_active{false};
  std::atomic<DeviceMode> mode{DeviceMode::kAuto};
  std::atomic<int> local_rank{0};
  std::atomic<int> num_devices{0};
  std::atomic<int> host_device{0};
  std::atomic<int> target_device{0};
  std::atomic<int> ranks_sharing_device{1};
};

inline RuntimeState &runtime_state() noexcept {
  static RuntimeState state;
  return state;
}

// Locale-independent ASCII case-insensitive equality for environment-variable parsing.
inline bool iequals_ascii(const char *a, const char *b) noexcept {
  if (a == nullptr || b == nullptr) {
    return false;
  }
  while (*a != '\0' && *b != '\0') {
    const unsigned char ca = static_cast<unsigned char>(*a++);
    const unsigned char cb = static_cast<unsigned char>(*b++);
    if (std::tolower(ca) != std::tolower(cb)) {
      return false;
    }
  }
  return *a == '\0' && *b == '\0';
}

// Reads OMP_TARGET_OFFLOAD (disabled forces CPU) before ENZO_DEVICE_MODE; warns on bad values.
inline DeviceMode parse_env_device_mode() noexcept {
  const char *omp_offload = std::getenv("OMP_TARGET_OFFLOAD");
  if (omp_offload != nullptr && iequals_ascii(omp_offload, "disabled")) {
    return DeviceMode::kCpu;
  }
  const char *env = std::getenv("ENZO_DEVICE_MODE");
  if (env == nullptr || env[0] == '\0' || iequals_ascii(env, "auto")) {
    return DeviceMode::kAuto;
  }
  if (iequals_ascii(env, "gpu")) {
    return DeviceMode::kGpu;
  }
  if (iequals_ascii(env, "cpu")) {
    return DeviceMode::kCpu;
  }
  if (iequals_ascii(env, "host_target")) {
    return DeviceMode::kHostTargetTest;
  }
  std::fprintf(stderr,
               "Warning: unrecognized ENZO_DEVICE_MODE='%s' "
               "(expected auto|gpu|cpu|host_target); defaulting to auto.\n",
               env);
  return DeviceMode::kAuto;
}

// Function-local statics prevent static initialization order hazards across header TUs.
inline std::mutex &runtime_state_mutex() noexcept {
  static std::mutex mtx;
  return mtx;
}

inline std::atomic<bool> &runtime_initialized_flag() noexcept {
  static std::atomic<bool> flag{false};
  return flag;
}

// Applies mode, maps local_mpi_rank round-robin onto n_dev, and updates OpenMP default device.
// kHostTargetTest routes target regions onto host_dev to test offload paths on CPU.
inline void apply_runtime_mode(RuntimeState &st, DeviceMode mode, int local_mpi_rank) noexcept {
  const char *omp_offload = std::getenv("OMP_TARGET_OFFLOAD");
  if (omp_offload != nullptr && iequals_ascii(omp_offload, "disabled")) {
    mode = DeviceMode::kCpu;
  }
  st.initialized.store(true, std::memory_order_release);
  st.mode.store(mode, std::memory_order_release);
  const int safe_rank = (local_mpi_rank >= 0) ? local_mpi_rank : 0;
  st.local_rank.store(safe_rank, std::memory_order_release);

#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
  const int host_dev = omp_get_initial_device();
  const int n_dev = omp_get_num_devices();
  int tgt_dev = host_dev;
  bool active = false;

  // kCpu disables offload; kGpu/kAuto enable GPU offload only when at least one device exists.
  switch (mode) {
    case DeviceMode::kCpu:
      active = false;
      tgt_dev = host_dev;
      omp_set_default_device(host_dev);
      break;
    case DeviceMode::kHostTargetTest:
      active = true;
      tgt_dev = host_dev;
      omp_set_default_device(host_dev);
      break;
    // Explicit GPU mode warns and falls back to native CPU OpenMP when no device is visible.
    case DeviceMode::kGpu:
      if (n_dev > 0) {
        active = true;
        tgt_dev = safe_rank % n_dev;
        omp_set_default_device(tgt_dev);
      } else {
        std::fprintf(stderr,
                     "Warning: ENZO_DEVICE_MODE=gpu requested but omp_get_num_devices() == 0; "
                     "falling back to native CPU OpenMP execution.\n");
        active = false;
        tgt_dev = host_dev;
        omp_set_default_device(host_dev);
      }
      break;
    case DeviceMode::kAuto:
    default:
      if (n_dev > 0) {
        active = true;
        tgt_dev = safe_rank % n_dev;
        omp_set_default_device(tgt_dev);
      } else {
        active = false;
        tgt_dev = host_dev;
        omp_set_default_device(host_dev);
      }
      break;
  }
  // Publish device IDs and active flag with release semantics before marking initialized.
  st.host_device.store(host_dev, std::memory_order_release);
  st.num_devices.store(n_dev, std::memory_order_release);
  st.target_device.store(tgt_dev, std::memory_order_release);
  st.gpu_active.store(active, std::memory_order_release);
#else
  st.host_device.store(0, std::memory_order_release);
  st.num_devices.store(0, std::memory_order_release);
  st.target_device.store(0, std::memory_order_release);
  st.gpu_active.store(false, std::memory_order_release);
#endif
  runtime_initialized_flag().store(true, std::memory_order_release);
}

// Double-checked lazy init so device queries remain valid before explicit runtime startup.
inline void ensure_initialized() noexcept {
  if (!runtime_initialized_flag().load(std::memory_order_acquire)) {
    std::lock_guard<std::mutex> lock(runtime_state_mutex());
    if (!runtime_initialized_flag().load(std::memory_order_relaxed)) {
      apply_runtime_mode(runtime_state(), parse_env_device_mode(), 0);
    }
  }
}

}  // namespace detail

// Step 5: Cold-path public runtime initialization, mode overrides, and mode inspection.
// Serialized via runtime_state_mutex; local_mpi_rank < 0 keeps the prior bound rank.
inline void initialize_device_runtime(int local_mpi_rank = 0) noexcept {
  std::lock_guard<std::mutex> lock(detail::runtime_state_mutex());
  detail::RuntimeState &st = detail::runtime_state();
  detail::apply_runtime_mode(st, detail::parse_env_device_mode(), local_mpi_rank);
}

inline void set_device_mode(DeviceMode mode, int local_mpi_rank = -1) noexcept {
  std::lock_guard<std::mutex> lock(detail::runtime_state_mutex());
  detail::RuntimeState &st = detail::runtime_state();
  const int rank =
      (local_mpi_rank >= 0) ? local_mpi_rank : st.local_rank.load(std::memory_order_relaxed);
  detail::apply_runtime_mode(st, mode, rank);
}

inline DeviceMode device_mode() noexcept {
  detail::ensure_initialized();
  return detail::runtime_state().mode.load(std::memory_order_acquire);
}

// Returns the canonical lowercase label matching ENZO_DEVICE_MODE (fallback "auto").
inline const char *device_mode_name(DeviceMode mode) noexcept {
  switch (mode) {
    case DeviceMode::kAuto:
      return "auto";
    case DeviceMode::kGpu:
      return "gpu";
    case DeviceMode::kCpu:
      return "cpu";
    case DeviceMode::kHostTargetTest:
      return "host_target";
  }
  return "auto";
}

inline const char *device_mode_name() noexcept {
  return device_mode_name(device_mode());
}

// Step 6: Hot-path device status and device-index queries (false/0 when offload is disabled).
// Acquire loads synchronize with release stores in apply_runtime_mode after lazy init.
inline bool gpu_active() noexcept {
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
  detail::ensure_initialized();
  return detail::runtime_state().gpu_active.load(std::memory_order_acquire);
#else
  return false;
#endif
}

inline int num_devices() noexcept {
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
  detail::ensure_initialized();
  return detail::runtime_state().num_devices.load(std::memory_order_acquire);
#else
  return 0;
#endif
}

inline void set_ranks_sharing_device(int count) noexcept {
  detail::runtime_state().ranks_sharing_device.store((count > 1) ? count : 1,
                                                     std::memory_order_release);
}

inline int ranks_sharing_device() noexcept {
  detail::ensure_initialized();
  return detail::runtime_state().ranks_sharing_device.load(std::memory_order_acquire);
}

inline bool device_shared_by_multiple_ranks() noexcept {
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
  return ranks_sharing_device() > 1;
#else
  return false;
#endif
}

// Initial host and selected target device indices for explicit OpenMP device clauses.
inline int host_device() noexcept {
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
  detail::ensure_initialized();
  return detail::runtime_state().host_device.load(std::memory_order_acquire);
#else
  return 0;
#endif
}

inline int target_device() noexcept {
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
  detail::ensure_initialized();
  return detail::runtime_state().target_device.load(std::memory_order_acquire);
#else
  return 0;
#endif
}

#endif  // !defined(ENZO_GPU_GRAPH_DEVICE)

}  // namespace enzo::target

#endif  // ENZO_INCLUDE_ENZO_TARGET_H_
