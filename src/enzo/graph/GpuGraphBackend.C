/***********************************************************************
/
/  VENDOR-NEUTRAL GPU COMMAND GRAPH BACKEND REGISTRY
/
/  PURPOSE:
/    Lazily instantiates and caches the matching GpuGraphBackend for the
/    active OpenMP target offload backend (Intel Level Zero, NVIDIA CUDA,
/    or future AMD HIP) with clean CPU / disabled fallback.
/
************************************************************************/

#include "graph/GpuGraphBackend.h"

#include <memory>
#include <mutex>

#include "EnzoTarget.h"

namespace enzo::graph {

std::unique_ptr<GpuGraphBackend> create_level_zero_graph_backend() noexcept;
std::unique_ptr<GpuGraphBackend> create_cuda_graph_backend() noexcept;

namespace {

struct BackendRegistry {
  std::mutex mtx;
  bool initialized = false;
  std::unique_ptr<GpuGraphBackend> backend;
};

BackendRegistry &registry() noexcept {
  static BackendRegistry reg;
  return reg;
}

}  // namespace

GpuGraphBackend *active_backend() noexcept {
  if (!enzo::target::gpu_active() ||
      enzo::target::device_mode() == enzo::target::DeviceMode::kHostTargetTest) {
    return nullptr;
  }
  auto &reg = registry();
  std::lock_guard<std::mutex> lock(reg.mtx);
  if (!reg.initialized) {
    reg.initialized = true;
#if defined(ENZO_GPU_GRAPH_LEVEL_ZERO)
    reg.backend = create_level_zero_graph_backend();
#elif defined(ENZO_GPU_GRAPH_CUDA)
    reg.backend = create_cuda_graph_backend();
#endif
  }
  return reg.backend.get();
}

void shutdown_backend() noexcept {
  auto &reg = registry();
  std::lock_guard<std::mutex> lock(reg.mtx);
  reg.backend.reset();
  reg.initialized = false;
}

}  // namespace enzo::graph
