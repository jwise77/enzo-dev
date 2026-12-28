/***********************************************************************
/
/  AMD ROCM / HIP RUNTIME-API GPU COMMAND GRAPH BACKEND (PHASE 5)
/
/  PURPOSE:
/    Implements `enzo::graph::GpuGraphBackend` on AMD ROCm GPUs (MI250X,
/    MI300X, RDNA/CDNA) via dynamic `dlopen("libamdhip64.so")` with zero
/    build-time ROCm/HIP link dependency, sharing raw device pointers
/    allocated by `omp_target_alloc` / `EnzoDevicePool` and providing
/    full `hipGraph*` DAG capture, instantiation, and replay (Tier B
/    predicated burst graphs).
/
************************************************************************/

#include "graph/GpuGraphBackend.h"

#include <cstddef>
#include <cstdint>
#include <cstring>
#include <memory>
#include <mutex>
#include <vector>

#if defined(__unix__)
#include <dlfcn.h>
#endif

#ifdef _OPENMP
#include <omp.h>
#endif

#include "EnzoTarget.h"

namespace enzo::graph {

namespace {

#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD) && defined(ENZO_GPU_GRAPH_HIP) && \
    defined(__unix__)

// Self-contained minimal HIP C ABI definitions (no <hip/hip_runtime.h> required).
using hipError_t = int;
using hipStream_t = void *;
using hipModule_t = void *;
using hipFunction_t = void *;
using hipGraph_t = void *;
using hipGraphExec_t = void *;
using hipGraphNode_t = void *;

constexpr hipError_t kHipSuccess = 0;
constexpr unsigned int kHipStreamNonBlocking = 1u;
constexpr int kHipMemcpyDeviceToDevice = 3;

struct HipDim3 {
  std::uint32_t x;
  std::uint32_t y;
  std::uint32_t z;
};

struct HipKernelNodeParams {
  HipDim3 blockDim;
  void **extra;
  void *func;
  HipDim3 gridDim;
  void **kernelParams;
  unsigned int sharedMemBytes;
};

struct HipMemsetParams {
  void *dst;
  unsigned int elementSize;
  std::size_t height;
  std::size_t pitch;
  unsigned int value;
  std::size_t width;
};

class HipGraphBackend final : public GpuGraphBackend {
 public:
  HipGraphBackend() noexcept { init(); }

  ~HipGraphBackend() override { shutdown(); }

  BackendKind kind() const noexcept override { return BackendKind::kHip; }
  const char *name() const noexcept override { return "HIP"; }
  bool is_available() const noexcept override { return ready_; }
  bool supports_conditional_nodes() const noexcept override { return false; }
  bool supports_indirect_dispatch() const noexcept override { return false; }

  bool load_module(const void *image, std::size_t bytes, ModuleHandle &out_mod) override {
    out_mod = ModuleHandle{};
    if (!ready_ || image == nullptr || bytes == 0 || !bind_device()) {
      return false;
    }
    hipModule_t mod = nullptr;
    if (fn_mod_load_data_(&mod, image) != kHipSuccess || mod == nullptr) {
      return false;
    }
    out_mod.impl = mod;
    return true;
  }

  void unload_module(ModuleHandle mod) noexcept override {
    if (ready_ && mod.impl != nullptr && fn_mod_unload_ != nullptr && bind_device()) {
      fn_mod_unload_(static_cast<hipModule_t>(mod.impl));
    }
  }

  bool get_kernel(ModuleHandle mod, const char *symbol, KernelHandle &out_kern) override {
    out_kern = KernelHandle{};
    if (!ready_ || mod.impl == nullptr || symbol == nullptr || !bind_device()) {
      return false;
    }
    hipFunction_t fn = nullptr;
    if (fn_mod_get_func_(&fn, static_cast<hipModule_t>(mod.impl), symbol) != kHipSuccess ||
        fn == nullptr) {
      return false;
    }
    out_kern.impl = fn;
    return true;
  }

  void destroy_kernel(KernelHandle /*kern*/) noexcept override {
    // hipFunction_t is owned by its parent hipModule_t and freed on hipModuleUnload.
  }

  bool create_graph(GraphHandle &out_graph) override {
    out_graph = GraphHandle{};
    if (!ready_ || !bind_device()) {
      return false;
    }
    hipGraph_t g = nullptr;
    if (fn_graph_create_(&g, 0u) != kHipSuccess || g == nullptr) {
      return false;
    }
    out_graph.impl = g;
    return true;
  }

  void destroy_graph(GraphHandle graph) noexcept override {
    if (ready_ && graph.impl != nullptr && fn_graph_destroy_ != nullptr && bind_device()) {
      fn_graph_destroy_(static_cast<hipGraph_t>(graph.impl));
    }
  }

  bool add_kernel_node(GraphHandle graph, KernelHandle kern, Dim3 grid, Dim3 block,
                       std::uint32_t shared_mem_bytes, const KernelArg *args, std::size_t num_args,
                       const NodeHandle *deps, std::size_t num_deps,
                       NodeHandle &out_node) override {
    out_node = NodeHandle{};
    if (!ready_ || graph.impl == nullptr || kern.impl == nullptr || !bind_device()) {
      return false;
    }
    std::vector<std::vector<std::uint8_t>> arg_storage(num_args);
    std::vector<void *> arg_ptrs(num_args, nullptr);
    for (std::size_t i = 0; i < num_args; ++i) {
      if (args == nullptr || args[i].ptr == nullptr || args[i].size == 0) {
        return false;
      }
      arg_storage[i].resize(args[i].size);
      std::memcpy(arg_storage[i].data(), args[i].ptr, args[i].size);
      arg_ptrs[i] = arg_storage[i].data();
    }

    std::vector<hipGraphNode_t> hip_deps(num_deps, nullptr);
    for (std::size_t i = 0; i < num_deps; ++i) {
      if (deps == nullptr) {
        return false;
      }
      hip_deps[i] = static_cast<hipGraphNode_t>(deps[i].impl);
    }

    HipKernelNodeParams params{};
    params.blockDim = HipDim3{block.x, block.y, block.z};
    params.extra = nullptr;
    params.func = kern.impl;
    params.gridDim = HipDim3{grid.x, grid.y, grid.z};
    params.kernelParams = (num_args > 0) ? arg_ptrs.data() : nullptr;
    params.sharedMemBytes = shared_mem_bytes;

    hipGraphNode_t node = nullptr;
    if (fn_graph_add_kernel_(&node, static_cast<hipGraph_t>(graph.impl),
                             (num_deps > 0) ? hip_deps.data() : nullptr, num_deps,
                             &params) != kHipSuccess ||
        node == nullptr) {
      return false;
    }
    out_node.impl = node;
    return true;
  }

  bool add_indirect_kernel_node(GraphHandle /*graph*/, KernelHandle /*kern*/,
                                const IndirectGroupCount * /*d_group_count*/, Dim3 /*block*/,
                                std::uint32_t /*shared_mem_bytes*/, const KernelArg * /*args*/,
                                std::size_t /*num_args*/, const NodeHandle * /*deps*/,
                                std::size_t /*num_deps*/, NodeHandle &out_node) override {
    out_node = NodeHandle{};
    return false;
  }

  bool add_memset_node(GraphHandle graph, void *d_dst, std::uint8_t value, std::size_t bytes,
                       const NodeHandle *deps, std::size_t num_deps,
                       NodeHandle &out_node) override {
    out_node = NodeHandle{};
    if (!ready_ || graph.impl == nullptr || d_dst == nullptr || bytes == 0 || !bind_device()) {
      return false;
    }
    std::vector<hipGraphNode_t> hip_deps(num_deps, nullptr);
    for (std::size_t i = 0; i < num_deps; ++i) {
      hip_deps[i] = static_cast<hipGraphNode_t>(deps[i].impl);
    }
    HipMemsetParams mp{};
    mp.dst = d_dst;
    mp.elementSize = 1u;
    mp.height = 1u;
    mp.pitch = bytes;
    mp.value = static_cast<unsigned int>(value);
    mp.width = bytes;

    hipGraphNode_t node = nullptr;
    if (fn_graph_add_memset_(&node, static_cast<hipGraph_t>(graph.impl),
                             (num_deps > 0) ? hip_deps.data() : nullptr, num_deps,
                             &mp) != kHipSuccess ||
        node == nullptr) {
      return false;
    }
    out_node.impl = node;
    return true;
  }

  bool add_memcpy_d2d_node(GraphHandle graph, void *d_dst, const void *d_src, std::size_t bytes,
                           const NodeHandle *deps, std::size_t num_deps,
                           NodeHandle &out_node) override {
    out_node = NodeHandle{};
    if (!ready_ || graph.impl == nullptr || d_dst == nullptr || d_src == nullptr || bytes == 0 ||
        !bind_device()) {
      return false;
    }
    std::vector<hipGraphNode_t> hip_deps(num_deps, nullptr);
    for (std::size_t i = 0; i < num_deps; ++i) {
      hip_deps[i] = static_cast<hipGraphNode_t>(deps[i].impl);
    }
    hipGraphNode_t node = nullptr;
    if (fn_graph_add_memcpy_1d_(&node, static_cast<hipGraph_t>(graph.impl),
                                (num_deps > 0) ? hip_deps.data() : nullptr, num_deps, d_dst, d_src,
                                bytes, kHipMemcpyDeviceToDevice) != kHipSuccess ||
        node == nullptr) {
      return false;
    }
    out_node.impl = node;
    return true;
  }

  bool create_conditional_handle(GraphHandle /*graph*/, std::uint32_t /*default_val*/,
                                 CondHandle &out_cond) override {
    out_cond = CondHandle{};
    return false;
  }

  bool add_while_node(GraphHandle /*graph*/, CondHandle /*cond*/, const NodeHandle * /*deps*/,
                      std::size_t /*num_deps*/, NodeHandle &out_node,
                      GraphHandle &out_body_graph) override {
    out_node = NodeHandle{};
    out_body_graph = GraphHandle{};
    return false;
  }

  bool add_if_node(GraphHandle /*graph*/, CondHandle /*cond*/, const NodeHandle * /*deps*/,
                   std::size_t /*num_deps*/, NodeHandle &out_node,
                   GraphHandle &out_body_graph) override {
    out_node = NodeHandle{};
    out_body_graph = GraphHandle{};
    return false;
  }

  bool instantiate(GraphHandle graph, GraphExecHandle &out_exec) override {
    out_exec = GraphExecHandle{};
    if (!ready_ || graph.impl == nullptr || !bind_device()) {
      return false;
    }
    hipGraphExec_t exec = nullptr;
    if (fn_graph_instantiate_(&exec, static_cast<hipGraph_t>(graph.impl), nullptr, nullptr, 0) !=
            kHipSuccess ||
        exec == nullptr) {
      return false;
    }
    out_exec.impl = exec;
    return true;
  }

  void destroy_exec(GraphExecHandle exec) noexcept override {
    if (ready_ && exec.impl != nullptr && fn_graph_exec_destroy_ != nullptr && bind_device()) {
      fn_graph_exec_destroy_(static_cast<hipGraphExec_t>(exec.impl));
    }
  }

  bool launch(GraphExecHandle exec) override {
    if (!ready_ || exec.impl == nullptr) {
      return false;
    }
    std::lock_guard<std::mutex> lock(stream_mtx_);
    if (!bind_device()) {
      return false;
    }
    return fn_graph_launch_(static_cast<hipGraphExec_t>(exec.impl), stream_) == kHipSuccess;
  }

  bool sync() override {
    if (!ready_) {
      return false;
    }
    std::lock_guard<std::mutex> lock(stream_mtx_);
    if (!bind_device()) {
      return false;
    }
    return fn_stream_sync_(stream_) == kHipSuccess;
  }

 private:
  using FnGetDeviceCount = hipError_t (*)(int *);
  using FnSetDevice = hipError_t (*)(int);
  using FnStreamCreateWithFlags = hipError_t (*)(hipStream_t *, unsigned int);
  using FnStreamDestroy = hipError_t (*)(hipStream_t);
  using FnStreamSync = hipError_t (*)(hipStream_t);
  using FnModLoadData = hipError_t (*)(hipModule_t *, const void *);
  using FnModUnload = hipError_t (*)(hipModule_t);
  using FnModGetFunc = hipError_t (*)(hipFunction_t *, hipModule_t, const char *);
  using FnGraphCreate = hipError_t (*)(hipGraph_t *, unsigned int);
  using FnGraphDestroy = hipError_t (*)(hipGraph_t);
  using FnGraphAddKernel = hipError_t (*)(hipGraphNode_t *, hipGraph_t, const hipGraphNode_t *,
                                          std::size_t, const HipKernelNodeParams *);
  using FnGraphAddMemset = hipError_t (*)(hipGraphNode_t *, hipGraph_t, const hipGraphNode_t *,
                                          std::size_t, const HipMemsetParams *);
  using FnGraphAddMemcpy1D = hipError_t (*)(hipGraphNode_t *, hipGraph_t, const hipGraphNode_t *,
                                            std::size_t, void *, const void *, std::size_t, int);
  using FnGraphInstantiate = hipError_t (*)(hipGraphExec_t *, hipGraph_t, hipGraphNode_t *, char *,
                                            std::size_t);
  using FnGraphLaunch = hipError_t (*)(hipGraphExec_t, hipStream_t);
  using FnGraphExecDestroy = hipError_t (*)(hipGraphExec_t);

  template <typename FnT>
  bool resolve(const char *sym, FnT &out) noexcept {
    void *p = dlsym(lib_, sym);
    if (p == nullptr) {
      return false;
    }
    std::memcpy(&out, &p, sizeof(out));
    return true;
  }

  bool bind_device() const noexcept {
    return (dev_id_ >= 0 && fn_set_device_ != nullptr && fn_set_device_(dev_id_) == kHipSuccess);
  }

  void init() noexcept {
    if (!enzo::target::gpu_active() ||
        enzo::target::device_mode() == enzo::target::DeviceMode::kHostTargetTest) {
      return;
    }
    const int dev = enzo::target::target_device();
    if (dev < 0 || dev == omp_get_initial_device()) {
      return;
    }

    lib_ = dlopen("libamdhip64.so", RTLD_LAZY | RTLD_LOCAL);
    if (lib_ == nullptr) {
      lib_ = dlopen("libamdhip64.so.6", RTLD_LAZY | RTLD_LOCAL);
    }
    if (lib_ == nullptr) {
      lib_ = dlopen("libamdhip64.so.5", RTLD_LAZY | RTLD_LOCAL);
    }
    if (lib_ == nullptr) {
      return;
    }

    FnGetDeviceCount fn_dev_cnt = nullptr;
    bool ok = true;
    ok &= resolve("hipGetDeviceCount", fn_dev_cnt);
    ok &= resolve("hipSetDevice", fn_set_device_);
    ok &= resolve("hipStreamCreateWithFlags", fn_stream_create_);
    ok &= resolve("hipStreamDestroy", fn_stream_destroy_);
    ok &= resolve("hipStreamSynchronize", fn_stream_sync_);
    ok &= resolve("hipModuleLoadData", fn_mod_load_data_);
    ok &= resolve("hipModuleUnload", fn_mod_unload_);
    ok &= resolve("hipModuleGetFunction", fn_mod_get_func_);
    ok &= resolve("hipGraphCreate", fn_graph_create_);
    ok &= resolve("hipGraphDestroy", fn_graph_destroy_);
    ok &= resolve("hipGraphAddKernelNode", fn_graph_add_kernel_);
    ok &= resolve("hipGraphAddMemsetNode", fn_graph_add_memset_);
    ok &= resolve("hipGraphAddMemcpyNode1D", fn_graph_add_memcpy_1d_);
    ok &= resolve("hipGraphInstantiate", fn_graph_instantiate_);
    ok &= resolve("hipGraphLaunch", fn_graph_launch_);
    ok &= resolve("hipGraphExecDestroy", fn_graph_exec_destroy_);
    if (!ok) {
      dlclose(lib_);
      lib_ = nullptr;
      return;
    }

    int dev_cnt = 0;
    if (fn_dev_cnt(&dev_cnt) != kHipSuccess || dev_cnt <= 0 || dev >= dev_cnt) {
      dlclose(lib_);
      lib_ = nullptr;
      return;
    }

    const int target_dev = dev;
    if (fn_set_device_(target_dev) != kHipSuccess) {
      dlclose(lib_);
      lib_ = nullptr;
      return;
    }

    hipStream_t st = nullptr;
    if (fn_stream_create_(&st, kHipStreamNonBlocking) != kHipSuccess || st == nullptr) {
      dlclose(lib_);
      lib_ = nullptr;
      return;
    }

    dev_id_ = target_dev;
    stream_ = st;
    ready_ = true;
  }

  void shutdown() noexcept {
    if (ready_ && bind_device()) {
      if (stream_ != nullptr && fn_stream_destroy_ != nullptr) {
        fn_stream_sync_(stream_);
        fn_stream_destroy_(stream_);
        stream_ = nullptr;
      }
    }
    if (lib_ != nullptr) {
      dlclose(lib_);
      lib_ = nullptr;
    }
    dev_id_ = -1;
    ready_ = false;
  }

  std::mutex stream_mtx_;
  void *lib_ = nullptr;
  int dev_id_ = -1;
  hipStream_t stream_ = nullptr;
  bool ready_ = false;

  FnSetDevice fn_set_device_ = nullptr;
  FnStreamCreateWithFlags fn_stream_create_ = nullptr;
  FnStreamDestroy fn_stream_destroy_ = nullptr;
  FnStreamSync fn_stream_sync_ = nullptr;
  FnModLoadData fn_mod_load_data_ = nullptr;
  FnModUnload fn_mod_unload_ = nullptr;
  FnModGetFunc fn_mod_get_func_ = nullptr;
  FnGraphCreate fn_graph_create_ = nullptr;
  FnGraphDestroy fn_graph_destroy_ = nullptr;
  FnGraphAddKernel fn_graph_add_kernel_ = nullptr;
  FnGraphAddMemset fn_graph_add_memset_ = nullptr;
  FnGraphAddMemcpy1D fn_graph_add_memcpy_1d_ = nullptr;
  FnGraphInstantiate fn_graph_instantiate_ = nullptr;
  FnGraphLaunch fn_graph_launch_ = nullptr;
  FnGraphExecDestroy fn_graph_exec_destroy_ = nullptr;
};

#endif  // _OPENMP && ENZO_OMP_OFFLOAD && ENZO_GPU_GRAPH_HIP && __unix__

}  // namespace

std::unique_ptr<GpuGraphBackend> create_hip_graph_backend() noexcept {
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD) && defined(ENZO_GPU_GRAPH_HIP) && \
    defined(__unix__)
  auto b = std::make_unique<HipGraphBackend>();
  if (b->is_available()) {
    return b;
  }
#endif
  return nullptr;
}

}  // namespace enzo::graph
