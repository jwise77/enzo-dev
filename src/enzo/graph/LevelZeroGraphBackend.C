/***********************************************************************
/
/  INTEL LEVEL ZERO GPU COMMAND GRAPH BACKEND
/
/  PURPOSE:
/    Implements enzo::graph::GpuGraphBackend on Intel GPUs (Iris Xe,
/    Arc, Data Center GPU Max / Ponte Vecchio) via dynamic dlopen of
/    libze_loader.so.1 and OpenMP 5.1 `omp_interop` context sharing,
/    requiring zero external Level Zero development headers at build time.
/
************************************************************************/

#include "graph/GpuGraphBackend.h"

#include <cstddef>
#include <cstdint>
#include <limits>
#include <memory>
#include <mutex>

#if defined(__unix__)
#include <dlfcn.h>
#endif

#ifdef _OPENMP
#include <omp.h>
#endif

#include "EnzoTarget.h"

namespace enzo::graph {

namespace {

#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD) && defined(ENZO_GPU_GRAPH_LEVEL_ZERO) && \
    defined(__unix__)

// Self-contained minimal Level Zero v1.0 C ABI types and structure constants.
using ze_result_t = std::int32_t;
using ze_context_handle_t = void *;
using ze_device_handle_t = void *;
using ze_module_handle_t = void *;
using ze_module_build_log_handle_t = void *;
using ze_kernel_handle_t = void *;
using ze_command_queue_handle_t = void *;
using ze_command_list_handle_t = void *;
using ze_event_handle_t = void *;
using ze_fence_handle_t = void *;

constexpr ze_result_t kZeResultSuccess = 0;
constexpr std::uint32_t kZeStypeCommandQueueDesc = 0x0e;
constexpr std::uint32_t kZeStypeCommandListDesc = 0x0f;
constexpr std::uint32_t kZeStypeModuleDesc = 0x1b;
constexpr std::uint32_t kZeStypeKernelDesc = 0x1d;
constexpr std::uint32_t kZeModuleFormatIlSpirv = 0;
constexpr std::uint32_t kZeCommandListFlagInOrder = (1u << 3);

struct ZeModuleDesc {
  std::uint32_t stype = kZeStypeModuleDesc;
  const void *pNext = nullptr;
  std::uint32_t format = kZeModuleFormatIlSpirv;
  std::size_t inputSize = 0;
  const std::uint8_t *pInputModule = nullptr;
  const char *pBuildFlags = nullptr;
  const void *pConstants = nullptr;
};

struct ZeKernelDesc {
  std::uint32_t stype = kZeStypeKernelDesc;
  const void *pNext = nullptr;
  std::uint32_t flags = 0;
  const char *pKernelName = nullptr;
};

struct ZeCommandQueueDesc {
  std::uint32_t stype = kZeStypeCommandQueueDesc;
  const void *pNext = nullptr;
  std::uint32_t ordinal = 0;
  std::uint32_t index = 0;
  std::uint32_t flags = 0;
  std::uint32_t mode = 0;
  std::uint32_t priority = 0;
};

struct ZeCommandListDesc {
  std::uint32_t stype = kZeStypeCommandListDesc;
  const void *pNext = nullptr;
  std::uint32_t commandQueueGroupOrdinal = 0;
  std::uint32_t flags = kZeCommandListFlagInOrder;
};

struct ZeGroupCount {
  std::uint32_t groupCountX = 1;
  std::uint32_t groupCountY = 1;
  std::uint32_t groupCountZ = 1;
};

class LevelZeroGraphBackend final : public GpuGraphBackend {
 public:
  LevelZeroGraphBackend() noexcept { init(); }

  ~LevelZeroGraphBackend() override { shutdown(); }

  BackendKind kind() const noexcept override { return BackendKind::kLevelZero; }
  const char *name() const noexcept override { return "LevelZero"; }
  bool is_available() const noexcept override { return ready_; }
  bool supports_conditional_nodes() const noexcept override { return false; }
  bool supports_indirect_dispatch() const noexcept override { return ready_; }

  bool load_module(const void *image, std::size_t bytes, ModuleHandle &out_mod) override {
    out_mod = ModuleHandle{};
    if (!ready_ || image == nullptr || bytes == 0) {
      return false;
    }
    ZeModuleDesc desc{};
    desc.inputSize = bytes;
    desc.pInputModule = static_cast<const std::uint8_t *>(image);
    ze_module_handle_t mod = nullptr;
    if (fn_mod_create_(ctx_, zdev_, &desc, &mod, nullptr) != kZeResultSuccess || mod == nullptr) {
      return false;
    }
    out_mod.impl = mod;
    return true;
  }

  void unload_module(ModuleHandle mod) noexcept override {
    if (ready_ && mod.impl != nullptr && fn_mod_destroy_ != nullptr) {
      fn_mod_destroy_(static_cast<ze_module_handle_t>(mod.impl));
    }
  }

  bool get_kernel(ModuleHandle mod, const char *symbol, KernelHandle &out_kern) override {
    out_kern = KernelHandle{};
    if (!ready_ || mod.impl == nullptr || symbol == nullptr) {
      return false;
    }
    ZeKernelDesc desc{};
    desc.pKernelName = symbol;
    ze_kernel_handle_t kern = nullptr;
    if (fn_kern_create_(static_cast<ze_module_handle_t>(mod.impl), &desc, &kern) !=
            kZeResultSuccess ||
        kern == nullptr) {
      return false;
    }
    // Enable indirect USM access so kernels can dereference device pointers stored inside
    // descriptor structs (e.g., PpmGridDesc::baryon_slab, MGDevicePatchDesc::sol[]).
    if (fn_kern_set_indirect_ != nullptr) {
      constexpr std::uint32_t kIndirectAll = (1u << 0) | (1u << 1) | (1u << 2);
      if (fn_kern_set_indirect_(kern, kIndirectAll) != kZeResultSuccess) {
        fn_kern_destroy_(kern);
        return false;
      }
    }
    out_kern.impl = kern;
    return true;
  }

  void destroy_kernel(KernelHandle kern) noexcept override {
    if (ready_ && kern.impl != nullptr && fn_kern_destroy_ != nullptr) {
      fn_kern_destroy_(static_cast<ze_kernel_handle_t>(kern.impl));
    }
  }

  bool create_graph(GraphHandle &out_graph) override {
    out_graph = GraphHandle{};
    if (!ready_) {
      return false;
    }
    ZeCommandListDesc cld{};
    ze_command_list_handle_t cl = nullptr;
    if (fn_cl_create_(ctx_, zdev_, &cld, &cl) != kZeResultSuccess || cl == nullptr) {
      return false;
    }
    auto holder = std::make_shared<CmdListHolder>(cl, fn_cl_destroy_);
    out_graph.impl = new GraphBox{std::move(holder)};
    return true;
  }

  void destroy_graph(GraphHandle graph) noexcept override {
    delete static_cast<GraphBox *>(graph.impl);
  }

  bool add_kernel_node(GraphHandle graph, KernelHandle kern, Dim3 grid, Dim3 block,
                       std::uint32_t shared_mem_bytes, const KernelArg *args, std::size_t num_args,
                       const NodeHandle * /*deps*/, std::size_t /*num_deps*/,
                       NodeHandle &out_node) override {
    out_node = NodeHandle{};
    auto *box = static_cast<GraphBox *>(graph.impl);
    if (!ready_ || box == nullptr || !box->holder || box->holder->closed || kern.impl == nullptr ||
        shared_mem_bytes > 0u) {
      return false;
    }
    auto zk = static_cast<ze_kernel_handle_t>(kern.impl);
    std::lock_guard<std::mutex> lock(kernel_bind_mtx_);
    if (!bind_kernel_state(zk, block, args, num_args)) {
      return false;
    }
    ZeGroupCount gc{grid.x, grid.y, grid.z};
    if (fn_cl_launch_(box->holder->cl, zk, &gc, nullptr, 0, nullptr) != kZeResultSuccess) {
      return false;
    }
    if (fn_cl_barrier_(box->holder->cl, nullptr, 0, nullptr) != kZeResultSuccess) {
      return false;
    }
    out_node.impl = box->holder->cl;
    return true;
  }

  bool add_indirect_kernel_node(GraphHandle graph, KernelHandle kern,
                                const IndirectGroupCount *d_group_count, Dim3 block,
                                std::uint32_t shared_mem_bytes, const KernelArg *args,
                                std::size_t num_args, const NodeHandle * /*deps*/,
                                std::size_t /*num_deps*/, NodeHandle &out_node) override {
    out_node = NodeHandle{};
    auto *box = static_cast<GraphBox *>(graph.impl);
    if (!ready_ || box == nullptr || !box->holder || box->holder->closed || kern.impl == nullptr ||
        d_group_count == nullptr || shared_mem_bytes > 0u) {
      return false;
    }
    auto zk = static_cast<ze_kernel_handle_t>(kern.impl);
    std::lock_guard<std::mutex> lock(kernel_bind_mtx_);
    if (!bind_kernel_state(zk, block, args, num_args)) {
      return false;
    }
    const auto *zgc = reinterpret_cast<const ZeGroupCount *>(d_group_count);
    if (fn_cl_indirect_(box->holder->cl, zk, zgc, nullptr, 0, nullptr) != kZeResultSuccess) {
      return false;
    }
    if (fn_cl_barrier_(box->holder->cl, nullptr, 0, nullptr) != kZeResultSuccess) {
      return false;
    }
    out_node.impl = box->holder->cl;
    return true;
  }

  bool add_memset_node(GraphHandle graph, void *d_dst, std::uint8_t value, std::size_t bytes,
                       const NodeHandle * /*deps*/, std::size_t /*num_deps*/,
                       NodeHandle &out_node) override {
    out_node = NodeHandle{};
    auto *box = static_cast<GraphBox *>(graph.impl);
    if (!ready_ || box == nullptr || !box->holder || box->holder->closed || d_dst == nullptr ||
        bytes == 0) {
      return false;
    }
    if (fn_cl_fill_(box->holder->cl, d_dst, &value, sizeof(value), bytes, nullptr, 0, nullptr) !=
        kZeResultSuccess) {
      return false;
    }
    if (fn_cl_barrier_(box->holder->cl, nullptr, 0, nullptr) != kZeResultSuccess) {
      return false;
    }
    out_node.impl = box->holder->cl;
    return true;
  }

  bool add_memcpy_d2d_node(GraphHandle graph, void *d_dst, const void *d_src, std::size_t bytes,
                           const NodeHandle * /*deps*/, std::size_t /*num_deps*/,
                           NodeHandle &out_node) override {
    out_node = NodeHandle{};
    auto *box = static_cast<GraphBox *>(graph.impl);
    if (!ready_ || box == nullptr || !box->holder || box->holder->closed || d_dst == nullptr ||
        d_src == nullptr || bytes == 0) {
      return false;
    }
    if (fn_cl_copy_(box->holder->cl, d_dst, d_src, bytes, nullptr, 0, nullptr) !=
        kZeResultSuccess) {
      return false;
    }
    if (fn_cl_barrier_(box->holder->cl, nullptr, 0, nullptr) != kZeResultSuccess) {
      return false;
    }
    out_node.impl = box->holder->cl;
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
    auto *box = static_cast<GraphBox *>(graph.impl);
    if (!ready_ || box == nullptr || !box->holder) {
      return false;
    }
    if (!box->holder->closed) {
      if (fn_cl_close_(box->holder->cl) != kZeResultSuccess) {
        return false;
      }
      box->holder->closed = true;
    }
    // Share ownership with GraphExecBox so callers may destroy_graph() immediately.
    out_exec.impl = new GraphBox{box->holder};
    return true;
  }

  void destroy_exec(GraphExecHandle exec) noexcept override {
    delete static_cast<GraphBox *>(exec.impl);
  }

  bool launch(GraphExecHandle exec) override {
    auto *box = static_cast<GraphBox *>(exec.impl);
    if (!ready_ || box == nullptr || !box->holder || !box->holder->closed) {
      return false;
    }
    std::lock_guard<std::mutex> lock(queue_mtx_);
    ze_command_list_handle_t cl = box->holder->cl;
    return fn_cq_exec_(cq_, 1, &cl, nullptr) == kZeResultSuccess;
  }

  bool sync() override {
    if (!ready_) {
      return false;
    }
    std::lock_guard<std::mutex> lock(queue_mtx_);
    return fn_cq_sync_(cq_, std::numeric_limits<std::uint64_t>::max()) == kZeResultSuccess;
  }

 private:
  using FnModCreate = ze_result_t (*)(ze_context_handle_t, ze_device_handle_t, const ZeModuleDesc *,
                                      ze_module_handle_t *, ze_module_build_log_handle_t *);
  using FnModDestroy = ze_result_t (*)(ze_module_handle_t);
  using FnKernCreate = ze_result_t (*)(ze_module_handle_t, const ZeKernelDesc *,
                                       ze_kernel_handle_t *);
  using FnKernDestroy = ze_result_t (*)(ze_kernel_handle_t);
  using FnKernSetGs = ze_result_t (*)(ze_kernel_handle_t, std::uint32_t, std::uint32_t,
                                      std::uint32_t);
  using FnKernSetArg = ze_result_t (*)(ze_kernel_handle_t, std::uint32_t, std::size_t,
                                       const void *);
  using FnKernSetIndirect = ze_result_t (*)(ze_kernel_handle_t, std::uint32_t);
  using FnCqCreate = ze_result_t (*)(ze_context_handle_t, ze_device_handle_t,
                                     const ZeCommandQueueDesc *, ze_command_queue_handle_t *);
  using FnCqDestroy = ze_result_t (*)(ze_command_queue_handle_t);
  using FnCqExec = ze_result_t (*)(ze_command_queue_handle_t, std::uint32_t,
                                   ze_command_list_handle_t *, ze_fence_handle_t);
  using FnCqSync = ze_result_t (*)(ze_command_queue_handle_t, std::uint64_t);
  using FnClCreate = ze_result_t (*)(ze_context_handle_t, ze_device_handle_t,
                                     const ZeCommandListDesc *, ze_command_list_handle_t *);
  using FnClDestroy = ze_result_t (*)(ze_command_list_handle_t);
  using FnClLaunch = ze_result_t (*)(ze_command_list_handle_t, ze_kernel_handle_t,
                                     const ZeGroupCount *, ze_event_handle_t, std::uint32_t,
                                     ze_event_handle_t *);
  using FnClIndirect = ze_result_t (*)(ze_command_list_handle_t, ze_kernel_handle_t,
                                       const ZeGroupCount *, ze_event_handle_t, std::uint32_t,
                                       ze_event_handle_t *);
  using FnClFill = ze_result_t (*)(ze_command_list_handle_t, void *, const void *, std::size_t,
                                   std::size_t, ze_event_handle_t, std::uint32_t,
                                   ze_event_handle_t *);
  using FnClCopy = ze_result_t (*)(ze_command_list_handle_t, void *, const void *, std::size_t,
                                   ze_event_handle_t, std::uint32_t, ze_event_handle_t *);
  using FnClBarrier = ze_result_t (*)(ze_command_list_handle_t, ze_event_handle_t, std::uint32_t,
                                      ze_event_handle_t *);
  using FnClClose = ze_result_t (*)(ze_command_list_handle_t);

  struct CmdListHolder {
    ze_command_list_handle_t cl = nullptr;
    FnClDestroy destroy_fn = nullptr;
    bool closed = false;

    CmdListHolder(ze_command_list_handle_t h, FnClDestroy fn) noexcept : cl(h), destroy_fn(fn) {}
    ~CmdListHolder() noexcept {
      if (cl != nullptr && destroy_fn != nullptr) {
        destroy_fn(cl);
      }
    }
    CmdListHolder(const CmdListHolder &) = delete;
    CmdListHolder &operator=(const CmdListHolder &) = delete;
  };

  struct GraphBox {
    std::shared_ptr<CmdListHolder> holder;
  };

  bool bind_kernel_state(ze_kernel_handle_t zk, Dim3 block, const KernelArg *args,
                         std::size_t num_args) noexcept {
    if (fn_kern_set_gs_(zk, block.x, block.y, block.z) != kZeResultSuccess) {
      return false;
    }
    for (std::size_t i = 0; i < num_args; ++i) {
      if (args == nullptr || args[i].ptr == nullptr) {
        return false;
      }
      if (fn_kern_set_arg_(zk, static_cast<std::uint32_t>(i), args[i].size, args[i].ptr) !=
          kZeResultSuccess) {
        return false;
      }
    }
    return true;
  }

  template <typename Fn>
  bool resolve(const char *sym, Fn &out) noexcept {
    out = reinterpret_cast<Fn>(dlsym(lib_, sym));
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

    // Acquire libomptarget's Level Zero context and device handles via OpenMP 5.1 interop.
    omp_interop_t obj = omp_interop_none;
#pragma omp interop init(prefer_type("level_zero"), target, targetsync : obj) device(dev)
    if (obj == omp_interop_none) {
      return;
    }
    int rc_ctx = -1;
    int rc_dev = -1;
    void *ctx_ptr = omp_get_interop_ptr(obj, omp_ipr_device_context, &rc_ctx);
    void *dev_ptr = omp_get_interop_ptr(obj, omp_ipr_device, &rc_dev);
    if (rc_ctx != omp_irc_success || rc_dev != omp_irc_success || ctx_ptr == nullptr ||
        dev_ptr == nullptr) {
#pragma omp interop destroy(obj)
      return;
    }

    lib_ = dlopen("libze_loader.so.1", RTLD_LAZY | RTLD_LOCAL);
    if (lib_ == nullptr) {
      lib_ = dlopen("libze_loader.so", RTLD_LAZY | RTLD_LOCAL);
    }
    if (lib_ == nullptr) {
#pragma omp interop destroy(obj)
      return;
    }

    const bool ok = resolve("zeModuleCreate", fn_mod_create_) &&
                    resolve("zeModuleDestroy", fn_mod_destroy_) &&
                    resolve("zeKernelCreate", fn_kern_create_) &&
                    resolve("zeKernelDestroy", fn_kern_destroy_) &&
                    resolve("zeKernelSetGroupSize", fn_kern_set_gs_) &&
                    resolve("zeKernelSetArgumentValue", fn_kern_set_arg_) &&
                    resolve("zeCommandQueueCreate", fn_cq_create_) &&
                    resolve("zeCommandQueueDestroy", fn_cq_destroy_) &&
                    resolve("zeCommandQueueExecuteCommandLists", fn_cq_exec_) &&
                    resolve("zeCommandQueueSynchronize", fn_cq_sync_) &&
                    resolve("zeCommandListCreate", fn_cl_create_) &&
                    resolve("zeCommandListDestroy", fn_cl_destroy_) &&
                    resolve("zeCommandListAppendLaunchKernel", fn_cl_launch_) &&
                    resolve("zeCommandListAppendLaunchKernelIndirect", fn_cl_indirect_) &&
                    resolve("zeCommandListAppendMemoryFill", fn_cl_fill_) &&
                    resolve("zeCommandListAppendMemoryCopy", fn_cl_copy_) &&
                    resolve("zeCommandListAppendBarrier", fn_cl_barrier_) &&
                    resolve("zeCommandListClose", fn_cl_close_);
    if (!ok) {
      dlclose(lib_);
      lib_ = nullptr;
#pragma omp interop destroy(obj)
      return;
    }
    // Optional on minimal loaders; enables indirect USM pointer dereferencing inside structs.
    resolve("zeKernelSetIndirectAccess", fn_kern_set_indirect_);

    ZeCommandQueueDesc cqd{};
    ze_command_queue_handle_t cq = nullptr;
    if (fn_cq_create_(ctx_ptr, dev_ptr, &cqd, &cq) != kZeResultSuccess || cq == nullptr) {
      dlclose(lib_);
      lib_ = nullptr;
#pragma omp interop destroy(obj)
      return;
    }

    interop_obj_ = obj;
    ctx_ = ctx_ptr;
    zdev_ = dev_ptr;
    cq_ = cq;
    ready_ = true;
  }

  void shutdown() noexcept {
    if (cq_ != nullptr && fn_cq_destroy_ != nullptr) {
      fn_cq_sync_(cq_, std::numeric_limits<std::uint64_t>::max());
      fn_cq_destroy_(cq_);
      cq_ = nullptr;
    }
    if (interop_obj_ != omp_interop_none) {
      omp_interop_t obj = interop_obj_;
#pragma omp interop destroy(obj)
      interop_obj_ = (obj != omp_interop_none) ? omp_interop_none : obj;
    }
    if (lib_ != nullptr) {
      dlclose(lib_);
      lib_ = nullptr;
    }
    ctx_ = nullptr;
    zdev_ = nullptr;
    ready_ = false;
  }

  std::mutex queue_mtx_;
  void *lib_ = nullptr;
  omp_interop_t interop_obj_ = omp_interop_none;
  ze_context_handle_t ctx_ = nullptr;
  ze_device_handle_t zdev_ = nullptr;
  std::mutex kernel_bind_mtx_;
  ze_command_queue_handle_t cq_ = nullptr;
  bool ready_ = false;

  FnModCreate fn_mod_create_ = nullptr;
  FnModDestroy fn_mod_destroy_ = nullptr;
  FnKernCreate fn_kern_create_ = nullptr;
  FnKernDestroy fn_kern_destroy_ = nullptr;
  FnKernSetGs fn_kern_set_gs_ = nullptr;
  FnKernSetArg fn_kern_set_arg_ = nullptr;
  FnKernSetIndirect fn_kern_set_indirect_ = nullptr;
  FnCqCreate fn_cq_create_ = nullptr;
  FnCqDestroy fn_cq_destroy_ = nullptr;
  FnCqExec fn_cq_exec_ = nullptr;
  FnCqSync fn_cq_sync_ = nullptr;
  FnClCreate fn_cl_create_ = nullptr;
  FnClDestroy fn_cl_destroy_ = nullptr;
  FnClLaunch fn_cl_launch_ = nullptr;
  FnClIndirect fn_cl_indirect_ = nullptr;
  FnClFill fn_cl_fill_ = nullptr;
  FnClCopy fn_cl_copy_ = nullptr;
  FnClBarrier fn_cl_barrier_ = nullptr;
  FnClClose fn_cl_close_ = nullptr;
};

#endif  // _OPENMP && ENZO_OMP_OFFLOAD && ENZO_GPU_GRAPH_LEVEL_ZERO && __unix__

}  // namespace

std::unique_ptr<GpuGraphBackend> create_level_zero_graph_backend() noexcept {
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD) && defined(ENZO_GPU_GRAPH_LEVEL_ZERO) && \
    defined(__unix__)
  auto b = std::make_unique<LevelZeroGraphBackend>();
  if (b->is_available()) {
    return b;
  }
#endif
  return nullptr;
}

}  // namespace enzo::graph
