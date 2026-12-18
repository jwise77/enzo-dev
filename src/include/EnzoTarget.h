#ifndef ENZO_INCLUDE_ENZO_TARGET_H_
#define ENZO_INCLUDE_ENZO_TARGET_H_

#include <atomic>
#include <cctype>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <mutex>
#include <type_traits>

#include "EnzoTypes.h"

#ifdef _OPENMP
#include <omp.h>
#endif

#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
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
ENZO_OMP_PRAGMA(omp requires unified_shared_memory)
#endif

namespace enzo::target {

ENZO_BEGIN_DECLARE_TARGET
inline constexpr std::size_t kSlabAlignBytes = 128;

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

struct RuntimeState {
  bool initialized = false;
  bool gpu_active = false;
  DeviceMode mode = DeviceMode::kAuto;
  int local_rank = 0;
  int num_devices = 0;
  int host_device = 0;
  int target_device = 0;
};

inline RuntimeState &runtime_state() noexcept {
  static RuntimeState state;
  return state;
}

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

inline DeviceMode parse_env_device_mode() noexcept {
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

inline std::mutex &runtime_state_mutex() noexcept {
  static std::mutex mtx;
  return mtx;
}

inline std::atomic<bool> &runtime_initialized_flag() noexcept {
  static std::atomic<bool> flag{false};
  return flag;
}

inline void apply_runtime_mode(RuntimeState &st, DeviceMode mode, int local_mpi_rank) noexcept {
  st.initialized = true;
  st.mode = mode;
  st.local_rank = (local_mpi_rank >= 0) ? local_mpi_rank : 0;

#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
  st.host_device = omp_get_initial_device();
  st.num_devices = omp_get_num_devices();
  st.target_device = st.host_device;
  st.gpu_active = false;

  switch (mode) {
    case DeviceMode::kCpu:
      st.gpu_active = false;
      st.target_device = st.host_device;
      omp_set_default_device(st.host_device);
      break;
    case DeviceMode::kHostTargetTest:
      st.gpu_active = true;
      st.target_device = st.host_device;
      omp_set_default_device(st.host_device);
      break;
    case DeviceMode::kGpu:
      if (st.num_devices > 0) {
        st.gpu_active = true;
        st.target_device = st.local_rank % st.num_devices;
        omp_set_default_device(st.target_device);
      } else {
        std::fprintf(stderr,
                     "Warning: ENZO_DEVICE_MODE=gpu requested but omp_get_num_devices() == 0; "
                     "falling back to native CPU OpenMP execution.\n");
        st.gpu_active = false;
        st.target_device = st.host_device;
        omp_set_default_device(st.host_device);
      }
      break;
    case DeviceMode::kAuto:
    default:
      if (st.num_devices > 0) {
        st.gpu_active = true;
        st.target_device = st.local_rank % st.num_devices;
        omp_set_default_device(st.target_device);
      } else {
        st.gpu_active = false;
        st.target_device = st.host_device;
        omp_set_default_device(st.host_device);
      }
      break;
  }
#else
  st.host_device = 0;
  st.num_devices = 0;
  st.target_device = 0;
  st.gpu_active = false;
#endif
  runtime_initialized_flag().store(true, std::memory_order_release);
}

inline void ensure_initialized() noexcept {
  if (!runtime_initialized_flag().load(std::memory_order_acquire)) {
    std::lock_guard<std::mutex> lock(runtime_state_mutex());
    if (!runtime_initialized_flag().load(std::memory_order_relaxed)) {
      apply_runtime_mode(runtime_state(), parse_env_device_mode(), 0);
    }
  }
}

}  // namespace detail

inline void initialize_device_runtime(int local_mpi_rank = 0) noexcept {
  std::lock_guard<std::mutex> lock(detail::runtime_state_mutex());
  detail::RuntimeState &st = detail::runtime_state();
  detail::apply_runtime_mode(st, detail::parse_env_device_mode(), local_mpi_rank);
}

inline void set_device_mode(DeviceMode mode, int local_mpi_rank = -1) noexcept {
  std::lock_guard<std::mutex> lock(detail::runtime_state_mutex());
  detail::RuntimeState &st = detail::runtime_state();
  const int rank = (local_mpi_rank >= 0) ? local_mpi_rank : st.local_rank;
  detail::apply_runtime_mode(st, mode, rank);
}

inline DeviceMode device_mode() noexcept {
  detail::ensure_initialized();
  return detail::runtime_state().mode;
}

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

inline bool gpu_active() noexcept {
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
  detail::ensure_initialized();
  return detail::runtime_state().gpu_active;
#else
  return false;
#endif
}

inline int num_devices() noexcept {
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
  detail::ensure_initialized();
  return detail::runtime_state().num_devices;
#else
  return 0;
#endif
}

inline int host_device() noexcept {
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
  detail::ensure_initialized();
  return detail::runtime_state().host_device;
#else
  return 0;
#endif
}

inline int target_device() noexcept {
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
  detail::ensure_initialized();
  return detail::runtime_state().target_device;
#else
  return 0;
#endif
}

}  // namespace enzo::target

#endif  // ENZO_INCLUDE_ENZO_TARGET_H_
