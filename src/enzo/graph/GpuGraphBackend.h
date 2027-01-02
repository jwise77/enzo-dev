/***********************************************************************
/
/  VENDOR-NEUTRAL GPU COMMAND GRAPH BACKEND INTERFACE
/
/  PURPOSE:
/    Provides a minimal, zero-link-dependency command graph abstraction
/    shared across NVIDIA (CUDA Driver API), Intel (oneAPI Level Zero),
/    and AMD (ROCm/HIP) backends, operating directly in-place on device
/    pointers allocated by omp_target_alloc / EnzoDevicePool.
/
************************************************************************/

#ifndef ENZO_GRAPH_GPU_GRAPH_BACKEND_H_
#define ENZO_GRAPH_GPU_GRAPH_BACKEND_H_

#include <cstddef>
#include <cstdint>

namespace enzo::graph {

enum class BackendKind : std::uint8_t {
  kNone = 0,
  kCuda = 1,
  kLevelZero = 2,
  kHip = 3,
};

struct Dim3 {
  std::uint32_t x = 1;
  std::uint32_t y = 1;
  std::uint32_t z = 1;
};

// Device-resident 3D workgroup count matching Level Zero `ze_group_count_t`
// layout (12 bytes) for hardware indirect dispatch (`gx == 0` skips execution).
struct IndirectGroupCount {
  std::uint32_t gx = 0;
  std::uint32_t gy = 0;
  std::uint32_t gz = 0;
};
static_assert(sizeof(IndirectGroupCount) == 12,
              "IndirectGroupCount must be 12 bytes to match ze_group_count_t");

// Value-typed kernel argument passed to add_kernel_node / add_indirect_kernel_node.
// `ptr` points to the argument value in host memory (e.g., `&d_ptr` or `&scalar`).
struct KernelArg {
  const void *ptr = nullptr;
  std::size_t size = 0;

  template <typename T>
  static KernelArg from(const T &val) noexcept {
    return KernelArg{static_cast<const void *>(&val), sizeof(T)};
  }
};

struct ModuleHandle {
  void *impl = nullptr;
  explicit operator bool() const noexcept { return impl != nullptr; }
};

struct KernelHandle {
  void *impl = nullptr;
  explicit operator bool() const noexcept { return impl != nullptr; }
};

struct GraphHandle {
  void *impl = nullptr;
  explicit operator bool() const noexcept { return impl != nullptr; }
};

struct GraphExecHandle {
  void *impl = nullptr;
  explicit operator bool() const noexcept { return impl != nullptr; }
};

struct NodeHandle {
  void *impl = nullptr;
  explicit operator bool() const noexcept { return impl != nullptr; }
};

struct CondHandle {
  std::uint64_t value = 0;
  explicit operator bool() const noexcept { return value != 0; }
};

// Abstract command-graph backend implemented by vendor driver-API loaders
// (LevelZeroGraphBackend, CudaGraphBackend, and future HipGraphBackend).
class GpuGraphBackend {
 public:
  virtual ~GpuGraphBackend() = default;

  virtual BackendKind kind() const noexcept = 0;
  virtual const char *name() const noexcept = 0;
  virtual bool is_available() const noexcept = 0;

  // True when hardware conditional graph nodes (WHILE / IF) are supported
  // (Tier A, e.g., CUDA 12.4+). When false, callers use Tier B / B+ bursts.
  virtual bool supports_conditional_nodes() const noexcept = 0;

  // True when hardware indirect dispatch (device-written IndirectGroupCount)
  // is supported (Tier B+, e.g., Level Zero 1.0+).
  virtual bool supports_indirect_dispatch() const noexcept = 0;

  // Load/unload an offline-compiled device binary (.spv / .cubin / .hsaco).
  virtual bool load_module(const void *image, std::size_t bytes, ModuleHandle &out_mod) = 0;
  virtual void unload_module(ModuleHandle mod) noexcept = 0;

  // Resolve/release a named kernel entry point from a loaded module.
  virtual bool get_kernel(ModuleHandle mod, const char *symbol, KernelHandle &out_kern) = 0;
  virtual void destroy_kernel(KernelHandle kern) noexcept = 0;

  // Create/destroy a mutable graph recording container.
  virtual bool create_graph(GraphHandle &out_graph) = 0;
  virtual void destroy_graph(GraphHandle graph) noexcept = 0;

  // Append a direct kernel launch node to `graph`.
  virtual bool add_kernel_node(GraphHandle graph, KernelHandle kern, Dim3 grid, Dim3 block,
                               std::uint32_t shared_mem_bytes, const KernelArg *args,
                               std::size_t num_args, const NodeHandle *deps, std::size_t num_deps,
                               NodeHandle &out_node) = 0;

  // Append a hardware indirect kernel launch reading `d_group_count` from device memory.
  virtual bool add_indirect_kernel_node(GraphHandle graph, KernelHandle kern,
                                        const IndirectGroupCount *d_group_count, Dim3 block,
                                        std::uint32_t shared_mem_bytes, const KernelArg *args,
                                        std::size_t num_args, const NodeHandle *deps,
                                        std::size_t num_deps, NodeHandle &out_node) = 0;

  // Append a byte-fill (memset) node operating on a device pointer.
  virtual bool add_memset_node(GraphHandle graph, void *d_dst, std::uint8_t value,
                               std::size_t bytes, const NodeHandle *deps, std::size_t num_deps,
                               NodeHandle &out_node) = 0;

  // Append a device-to-device memory copy node.
  virtual bool add_memcpy_d2d_node(GraphHandle graph, void *d_dst, const void *d_src,
                                   std::size_t bytes, const NodeHandle *deps, std::size_t num_deps,
                                   NodeHandle &out_node) = 0;

  // Tier A hardware conditional graph nodes (valid when supports_conditional_nodes() == true).
  virtual bool create_conditional_handle(GraphHandle graph, std::uint32_t default_val,
                                         CondHandle &out_cond) = 0;
  virtual bool add_while_node(GraphHandle graph, CondHandle cond, const NodeHandle *deps,
                              std::size_t num_deps, NodeHandle &out_node,
                              GraphHandle &out_body_graph) = 0;
  virtual bool add_if_node(GraphHandle graph, CondHandle cond, const NodeHandle *deps,
                           std::size_t num_deps, NodeHandle &out_node,
                           GraphHandle &out_body_graph) = 0;

  // Finalize `graph` into a replayable executable handle (valid even after destroy_graph).
  virtual bool instantiate(GraphHandle graph, GraphExecHandle &out_exec) = 0;
  virtual void destroy_exec(GraphExecHandle exec) noexcept = 0;

  // Optional stream-ordered async H2D/D2H copies on the backend's execution stream
  // (strictly ordered with launch() / sync()). Return false if unsupported
  // so callers fall back cleanly to synchronous StagingPack transfers.
  virtual bool memcpy_h2d_async(void * /*d_dst*/, const void * /*h_src*/, std::size_t /*bytes*/) {
    return false;
  }
  virtual bool memcpy_d2h_async(void * /*h_dst*/, const void * /*d_src*/, std::size_t /*bytes*/) {
    return false;
  }
  virtual bool memcpy_d2d_async(void * /*d_dst*/, const void * /*d_src*/, std::size_t /*bytes*/) {
    return false;
  }
  virtual bool memset_d8_async(void * /*d_dst*/, std::uint8_t /*val*/, std::size_t /*bytes*/) {
    return false;
  }

  // Optional stream-ordered direct kernel launch on the backend's execution stream
  // (strictly ordered with launch() / memcpy_*_async() / sync()). Return false if
  // unsupported so callers fall back cleanly to graph or OpenMP dispatch.
  virtual bool launch_kernel(KernelHandle /*kern*/, Dim3 /*grid*/, Dim3 /*block*/,
                             std::uint32_t /*shared_mem_bytes*/, const KernelArg * /*args*/,
                             std::size_t /*num_args*/) {
    return false;
  }

  // Optional stream-ordered concurrent fork/join launch of two independent kernels
  // (`kern_a` on the primary stream first, `kern_b` on an auxiliary stream behind a fork event,
  // joined back to the primary stream via device-side events with zero CPU sync). Defaults to
  // sequential launch.
  virtual bool launch_kernel_pair_concurrent(KernelHandle kern_a, Dim3 grid_a, Dim3 block_a,
                                             std::uint32_t smem_a, const KernelArg *args_a,
                                             std::size_t num_args_a, KernelHandle kern_b,
                                             Dim3 grid_b, Dim3 block_b, std::uint32_t smem_b,
                                             const KernelArg *args_b, std::size_t num_args_b) {
    if (!launch_kernel(kern_a, grid_a, block_a, smem_a, args_a, num_args_a)) {
      return false;
    }
    if (!launch_kernel(kern_b, grid_b, block_b, smem_b, args_b, num_args_b)) {
      sync();
      return false;
    }
    return true;
  }

  // Submit `exec` to the backend's dedicated execution queue and wait for completion.
  virtual bool launch(GraphExecHandle exec) = 0;
  virtual bool sync() = 0;

  // Optional native vendor stream handle (e.g., CUstream) for GPU-side event
  // handoff into auxiliary copy streams without host-side stream synchronization.
  virtual void *native_stream() const noexcept { return nullptr; }

  // Optional Layer-1 occupancy query returning max concurrent resident blocks per SM/CU
  // for `kern` at (`block_size`, `dynamic_smem_bytes`), or 0 when unsupported.
  virtual int max_active_blocks_per_sm(KernelHandle /*kern*/, std::uint32_t /*block_size*/,
                                       std::size_t /*dynamic_smem_bytes*/ = 0u) noexcept {
    return 0;
  }
};

// Returns the active GPU graph backend for the current target device, or nullptr
// when GPU offloading is inactive, ENZO_GPU_GRAPHS is disabled, or no driver is available.
GpuGraphBackend *active_backend() noexcept;

// Runtime switch honoring UseGpuGraphs parameter and ENZO_USE_GPU_GRAPHS environment variable.
// Pass `1` to enable, `0` to disable, or `-1` to defer to ENZO_USE_GPU_GRAPHS.
void set_runtime_enabled(int mode) noexcept;
bool graphs_enabled() noexcept;

// Deferred-sync async stream pipelining state for fire-and-forget direct CUDA kernels.
// Controlled by ENZO_GPU_GRAPH_ASYNC (default enabled when graphs_enabled() is true).
bool async_pipeline_enabled() noexcept;
bool has_dirty_stream() noexcept;
void mark_stream_dirty() noexcept;
std::uint64_t current_sync_epoch() noexcept;
void note_stream_synced() noexcept;
void sync_active_backend_if_dirty() noexcept;

// Stream-ordered async H2D upload through a 4-quarter circular pinned host staging ring
// (zero extra VRAM), allowing callers to mutate shadow host metadata and launch subsequent
// kernels/graphs on the same FIFO stream without `cuStreamSynchronize` stalls.
// Returns false when unsupported, unified memory is active, or `bytes` exceeds the quarter cap.
bool upload_h2d_ring_async(GpuGraphBackend *be, void *d_dst, const void *h_src,
                           std::size_t bytes) noexcept;

// Registers a subsystem graph-cache cleanup callback invoked before backend shutdown
// (e.g., PpmLevelGraphCache, GravityLevelGraphCache) so handles/slabs are released
// while the driver context is still alive.
void register_cache_invalidator(void (*fn)() noexcept);

// Registers a level-scoped cache invalidator invoked on RebuildHierarchy(level)
// so only entries at levels >= min_level (or untagged level < 0) are evicted
// without unloading immutable compiled device modules or evicting coarser levels.
void register_level_cache_invalidator(void (*fn)(int min_level) noexcept);

// Invalidates all registered subsystem graph caches (full cleanup + module unload).
void invalidate_all_graph_caches() noexcept;

// Invalidates cached graph entries at AMR levels >= min_level while keeping
// coarser levels warm and compiled GPU modules loaded.
void invalidate_graph_caches_from_level(int min_level) noexcept;

// Releases cached backend resources prior to process exit (optional; called automatically
// at static destruction).
void shutdown_backend() noexcept;

}  // namespace enzo::graph

#endif  // ENZO_GRAPH_GPU_GRAPH_BACKEND_H_
