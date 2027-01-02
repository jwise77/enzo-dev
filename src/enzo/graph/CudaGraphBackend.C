/***********************************************************************
/
/  NVIDIA CUDA DRIVER-API GPU COMMAND GRAPH BACKEND
/
/  PURPOSE:
/    Implements enzo::graph::GpuGraphBackend on NVIDIA GPUs via dynamic
/    dlopen of libcuda.so.1 (zero libcudart/libcuda link dependency),
/    sharing the primary CUcontext and raw CUdeviceptr slabs allocated
/    by omp_target_alloc / EnzoDevicePool, with runtime detection of
/    CUDA 12.4+ hardware conditional graph nodes (WHILE / IF).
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

#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD) && defined(ENZO_GPU_GRAPH_CUDA) && \
    defined(__unix__)

// Self-contained minimal CUDA Driver API C ABI definitions (no <cuda.h> required).
using CUresult = int;
using CUdevice = int;
using CUdeviceptr = std::uint64_t;
using CUcontext = void *;
using CUstream = void *;
using CUevent = void *;
using CUmodule = void *;
using CUfunction = void *;
using CUgraph = void *;
using CUgraphExec = void *;
using CUgraphNode = void *;
using CUgraphConditionalHandle = std::uint64_t;

constexpr CUresult kCudaSuccess = 0;
constexpr unsigned int kCuStreamNonBlocking = 1u;
constexpr unsigned int kCuEventDisableTiming = 2u;
constexpr int kCuMemoryTypeDevice = 2;
constexpr int kCuGraphNodeTypeConditional = 13;
constexpr int kCuGraphCondTypeIf = 0;
constexpr int kCuGraphCondTypeWhile = 1;
constexpr unsigned int kCuGraphCondAssignDefault = 1u;

struct CuKernelNodeParams {
  CUfunction func;
  unsigned int func_dim_gx;
  unsigned int func_dim_gy;
  unsigned int func_dim_gz;
  unsigned int block_dim_x;
  unsigned int block_dim_y;
  unsigned int block_dim_z;
  unsigned int shared_mem_bytes;
  void **kernel_params;
  void **extra;
  void *kern;
  CUcontext ctx;
};
static_assert(sizeof(CuKernelNodeParams) == 72,
              "CuKernelNodeParams must match 72-byte CUDA_KERNEL_NODE_PARAMS_v2 ABI");
static_assert(offsetof(CuKernelNodeParams, func) == 0 &&
                  offsetof(CuKernelNodeParams, kernel_params) == 40,
              "CuKernelNodeParams field offsets must match CUDA Driver API");

struct CuMemsetNodeParams {
  CUdeviceptr dst;
  std::size_t pitch;
  unsigned int value;
  unsigned int element_size;
  std::size_t width;
  std::size_t height;
};

struct CuMemcpy3D {
  std::size_t srcXInBytes;
  std::size_t srcY;
  std::size_t srcZ;
  std::size_t srcLOD;
  int srcMemoryType;
  const void *srcHost;
  CUdeviceptr srcDevice;
  void *srcArray;
  void *reserved0;
  std::size_t srcPitch;
  std::size_t srcHeight;

  std::size_t dstXInBytes;
  std::size_t dstY;
  std::size_t dstZ;
  std::size_t dstLOD;
  int dstMemoryType;
  void *dstHost;
  CUdeviceptr dstDevice;
  void *dstArray;
  void *reserved1;
  std::size_t dstPitch;
  std::size_t dstHeight;

  std::size_t WidthInBytes;
  std::size_t Height;
  std::size_t Depth;
};

// CUDA 12.4+ CUgraphNodeParams (type + 3x reserved32 + union payload padded to 160 bytes).
struct CuGraphConditionalNodeParams {
  CUgraphConditionalHandle handle;
  int type;
  unsigned int size;
  CUgraph *phGraph_out;
  CUcontext ctx;
};

struct CuGraphNodeParams {
  int type;
  int reserved0[3];
  union {
    CuGraphConditionalNodeParams conditional;
    std::uint64_t reserved1[29];
  };
  std::uint64_t reserved2;
};
static_assert(sizeof(CuGraphNodeParams) == 256 && offsetof(CuGraphNodeParams, conditional) == 16,
              "CuGraphNodeParams must match 256-byte CUDA 12.4+ CUgraphNodeParams ABI");

class CudaGraphBackend final : public GpuGraphBackend {
 public:
  CudaGraphBackend() noexcept { init(); }

  ~CudaGraphBackend() override { shutdown(); }

  BackendKind kind() const noexcept override { return BackendKind::kCuda; }
  const char *name() const noexcept override { return "CUDA"; }
  bool is_available() const noexcept override { return ready_; }
  bool supports_conditional_nodes() const noexcept override { return has_conditionals_; }
  bool supports_indirect_dispatch() const noexcept override { return false; }
  void *native_stream() const noexcept override { return ready_ ? stream_ : nullptr; }

  int max_active_blocks_per_sm(KernelHandle kern, std::uint32_t block_size,
                               std::size_t dynamic_smem_bytes = 0u) noexcept override {
    if (!ready_ || kern.impl == nullptr || block_size == 0u ||
        fn_occupancy_max_blocks_ == nullptr || !bind_context()) {
      return 0;
    }
    int num_blocks = 0;
    if (fn_occupancy_max_blocks_(&num_blocks, static_cast<CUfunction>(kern.impl),
                                 static_cast<int>(block_size),
                                 dynamic_smem_bytes) != kCudaSuccess) {
      return 0;
    }
    return num_blocks;
  }

  bool load_module(const void *image, std::size_t bytes, ModuleHandle &out_mod) override {
    out_mod = ModuleHandle{};
    if (!ready_ || image == nullptr || bytes == 0 || !bind_context()) {
      return false;
    }
    CUmodule mod = nullptr;
    if (fn_mod_load_data_ex_(&mod, image, 0, nullptr, nullptr) != kCudaSuccess || mod == nullptr) {
      return false;
    }
    out_mod.impl = mod;
    return true;
  }

  void unload_module(ModuleHandle mod) noexcept override {
    if (ready_ && mod.impl != nullptr && fn_mod_unload_ != nullptr && bind_context()) {
      fn_mod_unload_(static_cast<CUmodule>(mod.impl));
    }
  }

  bool get_kernel(ModuleHandle mod, const char *symbol, KernelHandle &out_kern) override {
    out_kern = KernelHandle{};
    if (!ready_ || mod.impl == nullptr || symbol == nullptr || !bind_context()) {
      return false;
    }
    CUfunction fn = nullptr;
    if (fn_mod_get_func_(&fn, static_cast<CUmodule>(mod.impl), symbol) != kCudaSuccess ||
        fn == nullptr) {
      return false;
    }
    out_kern.impl = fn;
    return true;
  }

  void destroy_kernel(KernelHandle /*kern*/) noexcept override {
    // CUfunction lifetime is owned by its parent CUmodule.
  }

  bool create_graph(GraphHandle &out_graph) override {
    out_graph = GraphHandle{};
    if (!ready_ || !bind_context()) {
      return false;
    }
    CUgraph g = nullptr;
    if (fn_graph_create_(&g, 0u) != kCudaSuccess || g == nullptr) {
      return false;
    }
    out_graph.impl = g;
    return true;
  }

  void destroy_graph(GraphHandle graph) noexcept override {
    if (ready_ && graph.impl != nullptr && fn_graph_destroy_ != nullptr && bind_context()) {
      fn_graph_destroy_(static_cast<CUgraph>(graph.impl));
    }
  }

  bool add_kernel_node(GraphHandle graph, KernelHandle kern, Dim3 grid, Dim3 block,
                       std::uint32_t shared_mem_bytes, const KernelArg *args, std::size_t num_args,
                       const NodeHandle *deps, std::size_t num_deps,
                       NodeHandle &out_node) override {
    out_node = NodeHandle{};
    if (!ready_ || graph.impl == nullptr || kern.impl == nullptr || !bind_context()) {
      return false;
    }
    std::vector<void *> kparams(num_args, nullptr);
    for (std::size_t i = 0; i < num_args; ++i) {
      if (args == nullptr || args[i].ptr == nullptr) {
        return false;
      }
      kparams[i] = const_cast<void *>(args[i].ptr);
    }
    std::vector<CUgraphNode> cdeps(num_deps, nullptr);
    for (std::size_t i = 0; i < num_deps; ++i) {
      cdeps[i] = static_cast<CUgraphNode>(deps[i].impl);
    }

    CuKernelNodeParams p{};
    p.func_dim_gx = grid.x;
    p.func_dim_gy = grid.y;
    p.func_dim_gz = grid.z;
    p.block_dim_x = block.x;
    p.block_dim_y = block.y;
    p.block_dim_z = block.z;
    p.shared_mem_bytes = shared_mem_bytes;
    p.func = static_cast<CUfunction>(kern.impl);
    p.kernel_params = kparams.empty() ? nullptr : kparams.data();
    p.extra = nullptr;

    CUgraphNode node = nullptr;
    const CUresult rc = fn_graph_add_kernel_(&node, static_cast<CUgraph>(graph.impl),
                                             cdeps.empty() ? nullptr : cdeps.data(), num_deps, &p);
    if (rc != kCudaSuccess) {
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
    if (!ready_ || graph.impl == nullptr || d_dst == nullptr || bytes == 0 || !bind_context()) {
      return false;
    }
    std::vector<CUgraphNode> cdeps(num_deps, nullptr);
    for (std::size_t i = 0; i < num_deps; ++i) {
      cdeps[i] = static_cast<CUgraphNode>(deps[i].impl);
    }

    CuMemsetNodeParams p{};
    p.dst = reinterpret_cast<CUdeviceptr>(d_dst);
    p.pitch = 0;
    p.value = static_cast<unsigned int>(value);
    p.element_size = 1;
    p.width = bytes;
    p.height = 1;

    CUgraphNode node = nullptr;
    const CUresult rc =
        fn_graph_add_memset_(&node, static_cast<CUgraph>(graph.impl),
                             cdeps.empty() ? nullptr : cdeps.data(), num_deps, &p, ctx_);
    if (rc != kCudaSuccess) {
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
        !bind_context()) {
      return false;
    }
    std::vector<CUgraphNode> cdeps(num_deps, nullptr);
    for (std::size_t i = 0; i < num_deps; ++i) {
      cdeps[i] = static_cast<CUgraphNode>(deps[i].impl);
    }

    CuMemcpy3D p{};
    p.srcMemoryType = kCuMemoryTypeDevice;
    p.srcDevice = reinterpret_cast<CUdeviceptr>(d_src);
    p.dstMemoryType = kCuMemoryTypeDevice;
    p.dstDevice = reinterpret_cast<CUdeviceptr>(d_dst);
    p.WidthInBytes = bytes;
    p.Height = 1;
    p.Depth = 1;

    CUgraphNode node = nullptr;
    const CUresult rc =
        fn_graph_add_memcpy_(&node, static_cast<CUgraph>(graph.impl),
                             cdeps.empty() ? nullptr : cdeps.data(), num_deps, &p, ctx_);
    if (rc != kCudaSuccess) {
      return false;
    }
    out_node.impl = node;
    return true;
  }

  bool create_conditional_handle(GraphHandle graph, std::uint32_t default_val,
                                 CondHandle &out_cond) override {
    out_cond = CondHandle{};
    if (!has_conditionals_ || graph.impl == nullptr || !bind_context()) {
      return false;
    }
    CUgraphConditionalHandle h = 0;
    const CUresult rc = fn_cond_handle_create_(&h, static_cast<CUgraph>(graph.impl), ctx_,
                                               default_val, kCuGraphCondAssignDefault);
    if (rc != kCudaSuccess) {
      return false;
    }
    out_cond.value = h;
    return true;
  }

  bool add_while_node(GraphHandle graph, CondHandle cond, const NodeHandle *deps,
                      std::size_t num_deps, NodeHandle &out_node,
                      GraphHandle &out_body_graph) override {
    return add_conditional_node(graph, cond, kCuGraphCondTypeWhile, deps, num_deps, out_node,
                                out_body_graph);
  }

  bool add_if_node(GraphHandle graph, CondHandle cond, const NodeHandle *deps, std::size_t num_deps,
                   NodeHandle &out_node, GraphHandle &out_body_graph) override {
    return add_conditional_node(graph, cond, kCuGraphCondTypeIf, deps, num_deps, out_node,
                                out_body_graph);
  }

  bool instantiate(GraphHandle graph, GraphExecHandle &out_exec) override {
    out_exec = GraphExecHandle{};
    if (!ready_ || graph.impl == nullptr || !bind_context()) {
      return false;
    }
    CUgraphExec exec = nullptr;
    const CUresult rc = fn_graph_instantiate_(&exec, static_cast<CUgraph>(graph.impl), 0ULL);
    if (rc != kCudaSuccess || exec == nullptr) {
      return false;
    }
    out_exec.impl = exec;
    return true;
  }

  void destroy_exec(GraphExecHandle exec) noexcept override {
    if (ready_ && exec.impl != nullptr && fn_graph_exec_destroy_ != nullptr && bind_context()) {
      fn_graph_exec_destroy_(static_cast<CUgraphExec>(exec.impl));
    }
  }

  bool memcpy_h2d_async(void *d_dst, const void *h_src, std::size_t bytes) override {
    if (bytes == 0) {
      return true;
    }
    if (!ready_ || d_dst == nullptr || h_src == nullptr || fn_memcpy_htod_async_ == nullptr ||
        !bind_context()) {
      return false;
    }
    std::lock_guard<std::mutex> lock(stream_mtx_);
    const bool ok = fn_memcpy_htod_async_(reinterpret_cast<CUdeviceptr>(d_dst), h_src, bytes,
                                          stream_) == kCudaSuccess;
    if (ok) {
      mark_stream_dirty();
    }
    return ok;
  }

  bool memcpy_d2h_async(void *h_dst, const void *d_src, std::size_t bytes) override {
    if (bytes == 0) {
      return true;
    }
    if (!ready_ || h_dst == nullptr || d_src == nullptr || fn_memcpy_dtoh_async_ == nullptr ||
        !bind_context()) {
      return false;
    }
    std::lock_guard<std::mutex> lock(stream_mtx_);
    const bool ok = fn_memcpy_dtoh_async_(h_dst, reinterpret_cast<CUdeviceptr>(d_src), bytes,
                                          stream_) == kCudaSuccess;
    if (ok) {
      mark_stream_dirty();
    }
    return ok;
  }

  bool memcpy_d2d_async(void *d_dst, const void *d_src, std::size_t bytes) override {
    if (bytes == 0 || d_dst == d_src) {
      return true;
    }
    if (!ready_ || d_dst == nullptr || d_src == nullptr || fn_memcpy_dtod_async_ == nullptr ||
        !bind_context()) {
      return false;
    }
    std::lock_guard<std::mutex> lock(stream_mtx_);
    const bool ok =
        fn_memcpy_dtod_async_(reinterpret_cast<CUdeviceptr>(d_dst),
                              reinterpret_cast<CUdeviceptr>(d_src), bytes, stream_) == kCudaSuccess;
    if (ok) {
      mark_stream_dirty();
    }
    return ok;
  }

  bool memset_d8_async(void *d_dst, std::uint8_t val, std::size_t bytes) override {
    if (bytes == 0) {
      return true;
    }
    if (!ready_ || d_dst == nullptr || fn_memset_d8_async_ == nullptr || !bind_context()) {
      return false;
    }
    std::lock_guard<std::mutex> lock(stream_mtx_);
    const bool ok = fn_memset_d8_async_(reinterpret_cast<CUdeviceptr>(d_dst), val, bytes,
                                        stream_) == kCudaSuccess;
    if (ok) {
      mark_stream_dirty();
    }
    return ok;
  }

  bool launch_kernel(KernelHandle kern, Dim3 grid, Dim3 block, std::uint32_t shared_mem_bytes,
                     const KernelArg *args, std::size_t num_args) override {
    if (!ready_ || kern.impl == nullptr || fn_launch_kernel_ == nullptr || !bind_context()) {
      return false;
    }
    void *stack_params[32];
    std::vector<void *> heap_params;
    void **kparams = nullptr;
    if (num_args > 0) {
      if (args == nullptr) {
        return false;
      }
      if (num_args <= 32u) {
        kparams = stack_params;
      } else {
        heap_params.resize(num_args);
        kparams = heap_params.data();
      }
      for (std::size_t i = 0; i < num_args; ++i) {
        if (args[i].ptr == nullptr) {
          return false;
        }
        kparams[i] = const_cast<void *>(args[i].ptr);
      }
    }
    std::lock_guard<std::mutex> lock(stream_mtx_);
    const bool ok = fn_launch_kernel_(static_cast<CUfunction>(kern.impl), grid.x, grid.y, grid.z,
                                      block.x, block.y, block.z, shared_mem_bytes, stream_, kparams,
                                      nullptr) == kCudaSuccess;
    if (ok) {
      mark_stream_dirty();
    }
    return ok;
  }

  bool launch_kernel_pair_concurrent(KernelHandle kern_a, Dim3 grid_a, Dim3 block_a,
                                     std::uint32_t smem_a, const KernelArg *args_a,
                                     std::size_t num_args_a, KernelHandle kern_b, Dim3 grid_b,
                                     Dim3 block_b, std::uint32_t smem_b, const KernelArg *args_b,
                                     std::size_t num_args_b) override {
    if (!ready_ || kern_a.impl == nullptr || kern_b.impl == nullptr ||
        fn_launch_kernel_ == nullptr || !bind_context()) {
      return false;
    }
    if (aux_stream_ == nullptr || ev_fork_ == nullptr || ev_join_ == nullptr ||
        fn_event_record_ == nullptr || fn_stream_wait_event_ == nullptr) {
      if (!launch_kernel(kern_a, grid_a, block_a, smem_a, args_a, num_args_a)) {
        return false;
      }
      if (!launch_kernel(kern_b, grid_b, block_b, smem_b, args_b, num_args_b)) {
        // `kern_a` is already enqueued on `stream_`; drain before returning false so host
        // fallback never races with the in-flight launch.
        sync();
        return false;
      }
      return true;
    }
    void *stack_a[32];
    void *stack_b[32];
    std::vector<void *> heap_a;
    std::vector<void *> heap_b;
    auto pack_args = [](const KernelArg *args, std::size_t n, void **stk, std::vector<void *> &hp,
                        void **&out) -> bool {
      out = nullptr;
      if (n == 0u) {
        return true;
      }
      if (args == nullptr) {
        return false;
      }
      if (n <= 32u) {
        out = stk;
      } else {
        hp.resize(n);
        out = hp.data();
      }
      for (std::size_t i = 0; i < n; ++i) {
        if (args[i].ptr == nullptr) {
          return false;
        }
        out[i] = const_cast<void *>(args[i].ptr);
      }
      return true;
    };
    void **pa = nullptr;
    void **pb = nullptr;
    if (!pack_args(args_a, num_args_a, stack_a, heap_a, pa) ||
        !pack_args(args_b, num_args_b, stack_b, heap_b, pb)) {
      return false;
    }
    std::lock_guard<std::mutex> lock(stream_mtx_);
    // Dispatch `kern_a` (typically a wide cooperative/straggler kernel requiring co-resident SMs)
    // directly on `stream_` FIRST so it claims its SM block slots before `kern_b` (on `aux_stream_`
    // behind `ev_fork_`) fills the remaining slots, preventing hardware head-of-line blocking.
    bool a_launched = false;
    bool b_launched = false;
    bool ok = (fn_event_record_(ev_fork_, stream_) == kCudaSuccess) &&
              (fn_stream_wait_event_(aux_stream_, ev_fork_, 0u) == kCudaSuccess);
    if (ok) {
      ok = (fn_launch_kernel_(static_cast<CUfunction>(kern_a.impl), grid_a.x, grid_a.y, grid_a.z,
                              block_a.x, block_a.y, block_a.z, smem_a, stream_, pa,
                              nullptr) == kCudaSuccess);
      a_launched = ok;
    }
    if (ok) {
      ok = (fn_launch_kernel_(static_cast<CUfunction>(kern_b.impl), grid_b.x, grid_b.y, grid_b.z,
                              block_b.x, block_b.y, block_b.z, smem_b, aux_stream_, pb,
                              nullptr) == kCudaSuccess);
      b_launched = ok;
    }
    if (ok) {
      ok = (fn_event_record_(ev_join_, aux_stream_) == kCudaSuccess) &&
           (fn_stream_wait_event_(stream_, ev_join_, 0u) == kCudaSuccess);
    }
    if (a_launched || b_launched) {
      mark_stream_dirty();
    }
    if (!ok && (a_launched || b_launched)) {
      // Drain partially enqueued stream(s) before returning false so callers or host fallback
      // cannot overlap or overwrite outputs of an in-flight kernel.
      if (a_launched && fn_stream_sync_ != nullptr) {
        fn_stream_sync_(stream_);
      }
      if (b_launched && fn_stream_sync_ != nullptr) {
        fn_stream_sync_(aux_stream_);
      }
      note_stream_synced();
    }
    return ok;
  }

  bool launch(GraphExecHandle exec) override {
    if (!ready_ || exec.impl == nullptr || !bind_context()) {
      return false;
    }
    std::lock_guard<std::mutex> lock(stream_mtx_);
    const bool ok = fn_graph_launch_(static_cast<CUgraphExec>(exec.impl), stream_) == kCudaSuccess;
    if (ok) {
      mark_stream_dirty();
    }
    return ok;
  }

  bool sync() override {
    if (!ready_ || !bind_context()) {
      return false;
    }
    std::lock_guard<std::mutex> lock(stream_mtx_);
    const bool ok = fn_stream_sync_(stream_) == kCudaSuccess;
    if (ok) {
      note_stream_synced();
    }
    return ok;
  }

 private:
  using FnCuInit = CUresult (*)(unsigned int);
  using FnDriverGetVersion = CUresult (*)(int *);
  using FnDevGet = CUresult (*)(CUdevice *, int);
  using FnRetainPrimaryCtx = CUresult (*)(CUcontext *, CUdevice);
  using FnReleasePrimaryCtx = CUresult (*)(CUdevice);
  using FnCtxSetCurrent = CUresult (*)(CUcontext);
  using FnStreamCreate = CUresult (*)(CUstream *, unsigned int);
  using FnStreamDestroy = CUresult (*)(CUstream);
  using FnStreamSync = CUresult (*)(CUstream);
  using FnEventCreate = CUresult (*)(CUevent *, unsigned int);
  using FnEventDestroy = CUresult (*)(CUevent);
  using FnEventRecord = CUresult (*)(CUevent, CUstream);
  using FnStreamWaitEvent = CUresult (*)(CUstream, CUevent, unsigned int);
  using FnModLoadDataEx = CUresult (*)(CUmodule *, const void *, unsigned int, int *, void **);
  using FnModUnload = CUresult (*)(CUmodule);
  using FnModGetFunc = CUresult (*)(CUfunction *, CUmodule, const char *);
  using FnGraphCreate = CUresult (*)(CUgraph *, unsigned int);
  using FnGraphDestroy = CUresult (*)(CUgraph);
  using FnGraphAddKernel = CUresult (*)(CUgraphNode *, CUgraph, const CUgraphNode *, std::size_t,
                                        const CuKernelNodeParams *);
  using FnGraphAddMemset = CUresult (*)(CUgraphNode *, CUgraph, const CUgraphNode *, std::size_t,
                                        const CuMemsetNodeParams *, CUcontext);
  using FnGraphAddMemcpy = CUresult (*)(CUgraphNode *, CUgraph, const CUgraphNode *, std::size_t,
                                        const CuMemcpy3D *, CUcontext);
  using FnGraphInstantiate = CUresult (*)(CUgraphExec *, CUgraph, std::uint64_t);
  using FnGraphLaunch = CUresult (*)(CUgraphExec, CUstream);
  using FnGraphExecDestroy = CUresult (*)(CUgraphExec);
  using FnLaunchKernel = CUresult (*)(CUfunction, unsigned int, unsigned int, unsigned int,
                                      unsigned int, unsigned int, unsigned int, unsigned int,
                                      CUstream, void **, void **);
  using FnMemcpyHtoDAsync = CUresult (*)(CUdeviceptr, const void *, std::size_t, CUstream);
  using FnMemcpyDtoHAsync = CUresult (*)(void *, CUdeviceptr, std::size_t, CUstream);
  using FnMemcpyDtoDAsync = CUresult (*)(CUdeviceptr, CUdeviceptr, std::size_t, CUstream);
  using FnMemsetD8Async = CUresult (*)(CUdeviceptr, unsigned char, std::size_t, CUstream);
  using FnCondHandleCreate = CUresult (*)(CUgraphConditionalHandle *, CUgraph, CUcontext,
                                          unsigned int, unsigned int);
  using FnGraphAddNode = CUresult (*)(CUgraphNode *, CUgraph, const CUgraphNode *, std::size_t,
                                      CuGraphNodeParams *);
  using FnOccupancyMaxBlocks = CUresult (*)(int *, CUfunction, int, std::size_t);

  bool add_conditional_node(GraphHandle graph, CondHandle cond, int cond_type,
                            const NodeHandle *deps, std::size_t num_deps, NodeHandle &out_node,
                            GraphHandle &out_body_graph) {
    out_node = NodeHandle{};
    out_body_graph = GraphHandle{};
    if (!has_conditionals_ || graph.impl == nullptr || cond.value == 0 || !bind_context()) {
      return false;
    }
    std::vector<CUgraphNode> cdeps(num_deps, nullptr);
    for (std::size_t i = 0; i < num_deps; ++i) {
      cdeps[i] = static_cast<CUgraphNode>(deps[i].impl);
    }

    CuGraphNodeParams params{};
    std::memset(&params, 0, sizeof(params));
    params.type = kCuGraphNodeTypeConditional;
    params.conditional.handle = cond.value;
    params.conditional.type = cond_type;
    params.conditional.size = 1u;
    params.conditional.ctx = ctx_;

    CUgraphNode node = nullptr;
    const CUresult rc =
        fn_graph_add_node_(&node, static_cast<CUgraph>(graph.impl),
                           cdeps.empty() ? nullptr : cdeps.data(), num_deps, &params);
    if (rc != kCudaSuccess || params.conditional.phGraph_out == nullptr ||
        params.conditional.phGraph_out[0] == nullptr) {
      return false;
    }
    out_node.impl = node;
    out_body_graph.impl = params.conditional.phGraph_out[0];
    return true;
  }

  bool bind_context() const noexcept {
    return ctx_ != nullptr && fn_ctx_set_ != nullptr && fn_ctx_set_(ctx_) == kCudaSuccess;
  }

  template <typename Fn>
  bool resolve(const char *sym, Fn &out, const char *fallback = nullptr) noexcept {
    out = reinterpret_cast<Fn>(dlsym(lib_, sym));
    if (out == nullptr && fallback != nullptr) {
      out = reinterpret_cast<Fn>(dlsym(lib_, fallback));
    }
    return out != nullptr;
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

    lib_ = dlopen("libcuda.so.1", RTLD_LAZY | RTLD_LOCAL);
    if (lib_ == nullptr) {
      lib_ = dlopen("libcuda.so", RTLD_LAZY | RTLD_LOCAL);
    }
    if (lib_ == nullptr) {
      return;
    }

    FnCuInit fn_init = nullptr;
    FnDriverGetVersion fn_drv_ver = nullptr;
    const bool ok =
        resolve("cuInit", fn_init) && resolve("cuDriverGetVersion", fn_drv_ver) &&
        resolve("cuDeviceGet", fn_dev_get_) && resolve("cuDevicePrimaryCtxRetain", fn_retain_) &&
        resolve("cuDevicePrimaryCtxRelease_v2", fn_release_, "cuDevicePrimaryCtxRelease") &&
        resolve("cuCtxSetCurrent", fn_ctx_set_) && resolve("cuStreamCreate", fn_stream_create_) &&
        resolve("cuStreamDestroy_v2", fn_stream_destroy_, "cuStreamDestroy") &&
        resolve("cuStreamSynchronize", fn_stream_sync_) &&
        resolve("cuModuleLoadDataEx", fn_mod_load_data_ex_) &&
        resolve("cuModuleUnload", fn_mod_unload_) &&
        resolve("cuModuleGetFunction", fn_mod_get_func_) &&
        resolve("cuGraphCreate", fn_graph_create_) &&
        resolve("cuGraphDestroy", fn_graph_destroy_) &&
        resolve("cuGraphAddKernelNode_v2", fn_graph_add_kernel_, "cuGraphAddKernelNode") &&
        resolve("cuGraphAddMemsetNode", fn_graph_add_memset_) &&
        resolve("cuGraphAddMemcpyNode", fn_graph_add_memcpy_) &&
        resolve("cuGraphInstantiateWithFlags", fn_graph_instantiate_) &&
        resolve("cuGraphLaunch", fn_graph_launch_) &&
        resolve("cuGraphExecDestroy", fn_graph_exec_destroy_);
    resolve("cuLaunchKernel", fn_launch_kernel_);
    resolve("cuMemcpyHtoDAsync_v2", fn_memcpy_htod_async_, "cuMemcpyHtoDAsync");
    resolve("cuMemcpyDtoHAsync_v2", fn_memcpy_dtoh_async_, "cuMemcpyDtoHAsync");
    resolve("cuMemcpyDtoDAsync_v2", fn_memcpy_dtod_async_, "cuMemcpyDtoDAsync");
    resolve("cuMemsetD8Async", fn_memset_d8_async_);
    resolve("cuEventCreate", fn_event_create_);
    resolve("cuEventDestroy_v2", fn_event_destroy_, "cuEventDestroy");
    resolve("cuEventRecord", fn_event_record_);
    resolve("cuStreamWaitEvent", fn_stream_wait_event_);
    resolve("cuOccupancyMaxActiveBlocksPerMultiprocessor", fn_occupancy_max_blocks_);
    if (!ok || fn_init(0u) != kCudaSuccess) {
      dlclose(lib_);
      lib_ = nullptr;
      return;
    }

    CUdevice cudev = -1;
    CUcontext ctx = nullptr;
    if (fn_dev_get_(&cudev, dev) != kCudaSuccess || fn_retain_(&ctx, cudev) != kCudaSuccess ||
        ctx == nullptr || fn_ctx_set_(ctx) != kCudaSuccess) {
      if (ctx != nullptr && cudev >= 0) {
        fn_release_(cudev);
      }
      dlclose(lib_);
      lib_ = nullptr;
      return;
    }

    CUstream st = nullptr;
    if (fn_stream_create_(&st, kCuStreamNonBlocking) != kCudaSuccess || st == nullptr) {
      fn_release_(cudev);
      dlclose(lib_);
      lib_ = nullptr;
      return;
    }

    int drv_ver = 0;
    if (fn_drv_ver(&drv_ver) == kCudaSuccess && drv_ver >= 12040) {
      const bool cond_ok = resolve("cuGraphConditionalHandleCreate", fn_cond_handle_create_) &&
                           resolve("cuGraphAddNode", fn_graph_add_node_);
      has_conditionals_ = cond_ok;
    }

    cudev_ = cudev;
    ctx_ = ctx;
    stream_ = st;
    if (fn_event_create_ != nullptr && fn_event_destroy_ != nullptr &&
        fn_event_record_ != nullptr && fn_stream_wait_event_ != nullptr) {
      CUstream aux = nullptr;
      CUevent evf = nullptr;
      CUevent evj = nullptr;
      if (fn_stream_create_(&aux, kCuStreamNonBlocking) == kCudaSuccess && aux != nullptr &&
          fn_event_create_(&evf, kCuEventDisableTiming) == kCudaSuccess && evf != nullptr &&
          fn_event_create_(&evj, kCuEventDisableTiming) == kCudaSuccess && evj != nullptr) {
        aux_stream_ = aux;
        ev_fork_ = evf;
        ev_join_ = evj;
      } else {
        if (evj != nullptr) {
          fn_event_destroy_(evj);
        }
        if (evf != nullptr) {
          fn_event_destroy_(evf);
        }
        if (aux != nullptr) {
          fn_stream_destroy_(aux);
        }
      }
    }
    ready_ = true;
  }

  void shutdown() noexcept {
    if (ready_ && bind_context()) {
      if (aux_stream_ != nullptr && fn_stream_destroy_ != nullptr) {
        fn_stream_sync_(aux_stream_);
        fn_stream_destroy_(aux_stream_);
        aux_stream_ = nullptr;
      }
      if (ev_fork_ != nullptr && fn_event_destroy_ != nullptr) {
        fn_event_destroy_(ev_fork_);
        ev_fork_ = nullptr;
      }
      if (ev_join_ != nullptr && fn_event_destroy_ != nullptr) {
        fn_event_destroy_(ev_join_);
        ev_join_ = nullptr;
      }
      if (stream_ != nullptr && fn_stream_destroy_ != nullptr) {
        fn_stream_sync_(stream_);
        fn_stream_destroy_(stream_);
        stream_ = nullptr;
      }
    }
    if (cudev_ >= 0 && fn_release_ != nullptr) {
      fn_release_(cudev_);
      cudev_ = -1;
    }
    if (lib_ != nullptr) {
      dlclose(lib_);
      lib_ = nullptr;
    }
    ctx_ = nullptr;
    ready_ = false;
    has_conditionals_ = false;
  }

  std::mutex stream_mtx_;
  void *lib_ = nullptr;
  CUdevice cudev_ = -1;
  CUcontext ctx_ = nullptr;
  CUstream stream_ = nullptr;
  CUstream aux_stream_ = nullptr;
  CUevent ev_fork_ = nullptr;
  CUevent ev_join_ = nullptr;
  bool ready_ = false;
  bool has_conditionals_ = false;

  FnDevGet fn_dev_get_ = nullptr;
  FnRetainPrimaryCtx fn_retain_ = nullptr;
  FnReleasePrimaryCtx fn_release_ = nullptr;
  FnCtxSetCurrent fn_ctx_set_ = nullptr;
  FnStreamCreate fn_stream_create_ = nullptr;
  FnStreamDestroy fn_stream_destroy_ = nullptr;
  FnStreamSync fn_stream_sync_ = nullptr;
  FnEventCreate fn_event_create_ = nullptr;
  FnEventDestroy fn_event_destroy_ = nullptr;
  FnEventRecord fn_event_record_ = nullptr;
  FnStreamWaitEvent fn_stream_wait_event_ = nullptr;
  FnModLoadDataEx fn_mod_load_data_ex_ = nullptr;
  FnModUnload fn_mod_unload_ = nullptr;
  FnModGetFunc fn_mod_get_func_ = nullptr;
  FnGraphCreate fn_graph_create_ = nullptr;
  FnGraphDestroy fn_graph_destroy_ = nullptr;
  FnGraphAddKernel fn_graph_add_kernel_ = nullptr;
  FnGraphAddMemset fn_graph_add_memset_ = nullptr;
  FnGraphAddMemcpy fn_graph_add_memcpy_ = nullptr;
  FnGraphInstantiate fn_graph_instantiate_ = nullptr;
  FnGraphLaunch fn_graph_launch_ = nullptr;
  FnGraphExecDestroy fn_graph_exec_destroy_ = nullptr;
  FnLaunchKernel fn_launch_kernel_ = nullptr;
  FnMemcpyHtoDAsync fn_memcpy_htod_async_ = nullptr;
  FnMemcpyDtoHAsync fn_memcpy_dtoh_async_ = nullptr;
  FnMemcpyDtoDAsync fn_memcpy_dtod_async_ = nullptr;
  FnMemsetD8Async fn_memset_d8_async_ = nullptr;
  FnCondHandleCreate fn_cond_handle_create_ = nullptr;
  FnGraphAddNode fn_graph_add_node_ = nullptr;
  FnOccupancyMaxBlocks fn_occupancy_max_blocks_ = nullptr;
};

#endif  // _OPENMP && ENZO_OMP_OFFLOAD && ENZO_GPU_GRAPH_CUDA && __unix__

}  // namespace

std::unique_ptr<GpuGraphBackend> create_cuda_graph_backend() noexcept {
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD) && defined(ENZO_GPU_GRAPH_CUDA) && \
    defined(__unix__)
  auto b = std::make_unique<CudaGraphBackend>();
  if (b->is_available()) {
    return b;
  }
#endif
  return nullptr;
}

}  // namespace enzo::graph
