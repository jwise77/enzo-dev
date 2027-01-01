/***********************************************************************
/
/  TYPED GPU GRAPH LAUNCHERS, RECORDER, & DECLARATIVE MODULE LOADER
/
/  PURPOSE:
/    Eliminates manual `KernelArg[]` packing arrays, duplicated linear
/    graph-recording lambdas, repeated `load_module`/`get_kernel`/
/    `destroy_kernel` boilerplate, and inconsistent async H2D/D2H error
/    handling across Enzo's direct-launch and command-graph runtimes.
/
************************************************************************/

#ifndef ENZO_GRAPH_GRAPH_LAUNCH_HELPERS_H_
#define ENZO_GRAPH_GRAPH_LAUNCH_HELPERS_H_

#include <cstddef>
#include <cstdint>
#include <tuple>

#include "EnzoTarget.h"
#include "graph/GpuGraphBackend.h"

namespace enzo::graph {

// ---------------------------------------------------------------------------
// Typed variadic direct kernel launcher
// ---------------------------------------------------------------------------

// Launches `kern` on `be`'s driver stream, packing every argument by value into
// a stack-allocated `KernelArg` array with zero heap allocation.
template <typename... Args>
inline bool launch_typed(GpuGraphBackend *be, KernelHandle kern, Dim3 grid, Dim3 block,
                         std::uint32_t shared_mem_bytes, const Args &...args) noexcept {
  if (be == nullptr || !kern) {
    return false;
  }
  if constexpr (sizeof...(Args) == 0) {
    return be->launch_kernel(kern, grid, block, shared_mem_bytes, nullptr, 0);
  } else {
    const KernelArg packed[sizeof...(Args)] = {KernelArg::from(args)...};
    return be->launch_kernel(kern, grid, block, shared_mem_bytes, packed, sizeof...(Args));
  }
}

// Packs two independent typed kernel argument lists on the stack and invokes
// `be->launch_kernel_pair_concurrent(...)` (primary stream first for cooperative `kern_a`).
template <typename... ArgsA, typename... ArgsB>
inline bool launch_pair_concurrent_typed(GpuGraphBackend *be, KernelHandle kern_a, Dim3 grid_a,
                                         Dim3 block_a, std::uint32_t smem_a,
                                         const std::tuple<ArgsA...> &args_a, KernelHandle kern_b,
                                         Dim3 grid_b, Dim3 block_b, std::uint32_t smem_b,
                                         const std::tuple<ArgsB...> &args_b) noexcept {
  if (be == nullptr || !kern_a || !kern_b) {
    return false;
  }
  auto call_b = [&](const KernelArg *pa, std::size_t na) noexcept {
    if constexpr (sizeof...(ArgsB) == 0) {
      return be->launch_kernel_pair_concurrent(kern_a, grid_a, block_a, smem_a, pa, na, kern_b,
                                               grid_b, block_b, smem_b, nullptr, 0u);
    } else {
      return std::apply(
          [&](const auto &...bs) noexcept {
            const KernelArg pb[sizeof...(ArgsB)] = {KernelArg::from(bs)...};
            return be->launch_kernel_pair_concurrent(kern_a, grid_a, block_a, smem_a, pa, na,
                                                     kern_b, grid_b, block_b, smem_b, pb,
                                                     sizeof...(ArgsB));
          },
          args_b);
    }
  };
  if constexpr (sizeof...(ArgsA) == 0) {
    return call_b(nullptr, 0u);
  } else {
    return std::apply(
        [&](const auto &...as) noexcept {
          const KernelArg pa[sizeof...(ArgsA)] = {KernelArg::from(as)...};
          return call_b(pa, sizeof...(ArgsA));
        },
        args_a);
  }
}

// ---------------------------------------------------------------------------
// Stateful command-graph node recorder
// ---------------------------------------------------------------------------

// Wraps `(GpuGraphBackend *, GraphHandle)` to record linear chains or explicit-dependency
// DAG nodes cleanly with typed arguments and sticky error tracking (`ok()`).
class GraphRecorder {
 public:
  GraphRecorder(GpuGraphBackend *be, GraphHandle graph, NodeHandle initial_dep = {}) noexcept
      : be_(be),
        graph_(graph),
        last_(initial_dep),
        ok_(be != nullptr && static_cast<bool>(graph)) {}

  GpuGraphBackend *backend() const noexcept { return be_; }
  GraphHandle graph() const noexcept { return graph_; }
  NodeHandle last() const noexcept { return last_; }
  bool ok() const noexcept { return ok_; }

  void set_last(NodeHandle node) noexcept { last_ = node; }
  void reset_chain() noexcept { last_ = NodeHandle{}; }
  void fail() noexcept { ok_ = false; }

  // Appends a direct kernel node depending on explicit `deps[0..num_deps)`.
  template <typename... Args>
  NodeHandle add_kernel_deps(KernelHandle kern, Dim3 grid, Dim3 block,
                             std::uint32_t shared_mem_bytes, const NodeHandle *deps,
                             std::size_t num_deps, const Args &...args) noexcept {
    if (!ok_ || !kern) {
      ok_ = false;
      return NodeHandle{};
    }
    NodeHandle node{};
    bool added = false;
    if constexpr (sizeof...(Args) == 0) {
      added = be_->add_kernel_node(graph_, kern, grid, block, shared_mem_bytes, nullptr, 0, deps,
                                   num_deps, node);
    } else {
      const KernelArg packed[sizeof...(Args)] = {KernelArg::from(args)...};
      added = be_->add_kernel_node(graph_, kern, grid, block, shared_mem_bytes, packed,
                                   sizeof...(Args), deps, num_deps, node);
    }
    if (!added) {
      ok_ = false;
      return NodeHandle{};
    }
    last_ = node;
    return node;
  }

  // Appends a direct kernel node linearly chained after `last()` (if valid).
  template <typename... Args>
  NodeHandle add_kernel(KernelHandle kern, Dim3 grid, Dim3 block, std::uint32_t shared_mem_bytes,
                        const Args &...args) noexcept {
    const NodeHandle *deps = last_ ? &last_ : nullptr;
    const std::size_t num_deps = last_ ? 1u : 0u;
    return add_kernel_deps(kern, grid, block, shared_mem_bytes, deps, num_deps, args...);
  }

  // Appends a hardware indirect kernel node depending on explicit `deps[0..num_deps)`.
  template <typename... Args>
  NodeHandle add_indirect_kernel_deps(KernelHandle kern, const IndirectGroupCount *d_group_count,
                                      Dim3 block, std::uint32_t shared_mem_bytes,
                                      const NodeHandle *deps, std::size_t num_deps,
                                      const Args &...args) noexcept {
    if (!ok_ || !kern) {
      ok_ = false;
      return NodeHandle{};
    }
    NodeHandle node{};
    bool added = false;
    if constexpr (sizeof...(Args) == 0) {
      added = be_->add_indirect_kernel_node(graph_, kern, d_group_count, block, shared_mem_bytes,
                                            nullptr, 0, deps, num_deps, node);
    } else {
      const KernelArg packed[sizeof...(Args)] = {KernelArg::from(args)...};
      added = be_->add_indirect_kernel_node(graph_, kern, d_group_count, block, shared_mem_bytes,
                                            packed, sizeof...(Args), deps, num_deps, node);
    }
    if (!added) {
      ok_ = false;
      return NodeHandle{};
    }
    last_ = node;
    return node;
  }

  // Appends a hardware indirect kernel node chained after `last()`.
  template <typename... Args>
  NodeHandle add_indirect_kernel(KernelHandle kern, const IndirectGroupCount *d_group_count,
                                 Dim3 block, std::uint32_t shared_mem_bytes,
                                 const Args &...args) noexcept {
    const NodeHandle *deps = last_ ? &last_ : nullptr;
    const std::size_t num_deps = last_ ? 1u : 0u;
    return add_indirect_kernel_deps(kern, d_group_count, block, shared_mem_bytes, deps, num_deps,
                                    args...);
  }

  // Appends a device memset node chained after `last()` (or explicit deps).
  NodeHandle add_memset_deps(void *d_dst, std::uint8_t value, std::size_t bytes,
                             const NodeHandle *deps, std::size_t num_deps) noexcept {
    if (!ok_) {
      return NodeHandle{};
    }
    NodeHandle node{};
    if (!be_->add_memset_node(graph_, d_dst, value, bytes, deps, num_deps, node)) {
      ok_ = false;
      return NodeHandle{};
    }
    last_ = node;
    return node;
  }

  NodeHandle add_memset(void *d_dst, std::uint8_t value, std::size_t bytes) noexcept {
    const NodeHandle *deps = last_ ? &last_ : nullptr;
    const std::size_t num_deps = last_ ? 1u : 0u;
    return add_memset_deps(d_dst, value, bytes, deps, num_deps);
  }

  // Appends a device-to-device memcpy node chained after `last()` (or explicit deps).
  NodeHandle add_memcpy_d2d_deps(void *d_dst, const void *d_src, std::size_t bytes,
                                 const NodeHandle *deps, std::size_t num_deps) noexcept {
    if (!ok_) {
      return NodeHandle{};
    }
    NodeHandle node{};
    if (!be_->add_memcpy_d2d_node(graph_, d_dst, d_src, bytes, deps, num_deps, node)) {
      ok_ = false;
      return NodeHandle{};
    }
    last_ = node;
    return node;
  }

  NodeHandle add_memcpy_d2d(void *d_dst, const void *d_src, std::size_t bytes) noexcept {
    const NodeHandle *deps = last_ ? &last_ : nullptr;
    const std::size_t num_deps = last_ ? 1u : 0u;
    return add_memcpy_d2d_deps(d_dst, d_src, bytes, deps, num_deps);
  }

  // Appends a Tier A hardware WHILE conditional node chained after `last()` and returns
  // a child `GraphRecorder` bound to the newly created body graph.
  GraphRecorder add_while_node(CondHandle cond, NodeHandle *out_node = nullptr) noexcept {
    GraphHandle body{};
    NodeHandle node{};
    if (!ok_ || !cond) {
      ok_ = false;
      return GraphRecorder(be_, GraphHandle{});
    }
    const NodeHandle *deps = last_ ? &last_ : nullptr;
    const std::size_t num_deps = last_ ? 1u : 0u;
    if (!be_->add_while_node(graph_, cond, deps, num_deps, node, body)) {
      ok_ = false;
      return GraphRecorder(be_, GraphHandle{});
    }
    last_ = node;
    if (out_node != nullptr) {
      *out_node = node;
    }
    return GraphRecorder(be_, body);
  }

  // Appends a Tier A hardware IF conditional node chained after `last()` and returns
  // a child `GraphRecorder` bound to the newly created body graph.
  GraphRecorder add_if_node(CondHandle cond, NodeHandle *out_node = nullptr) noexcept {
    GraphHandle body{};
    NodeHandle node{};
    if (!ok_ || !cond) {
      ok_ = false;
      return GraphRecorder(be_, GraphHandle{});
    }
    const NodeHandle *deps = last_ ? &last_ : nullptr;
    const std::size_t num_deps = last_ ? 1u : 0u;
    if (!be_->add_if_node(graph_, cond, deps, num_deps, node, body)) {
      ok_ = false;
      return GraphRecorder(be_, GraphHandle{});
    }
    last_ = node;
    if (out_node != nullptr) {
      *out_node = node;
    }
    return GraphRecorder(be_, body);
  }

 private:
  GpuGraphBackend *be_ = nullptr;
  GraphHandle graph_{};
  NodeHandle last_{};
  bool ok_ = false;
};

// ---------------------------------------------------------------------------
// Declarative offline-blob module + kernel table loader
// ---------------------------------------------------------------------------

// Maps one kernel entry-point symbol name to a caller-owned `KernelHandle` slot.
// Set `fallback_to_cond = true` for `*_cond` kernels hosted in `enzo_sched_blob`
// when primary modules are built with `NO_RDC`.
struct KernelBinding {
  const char *symbol = nullptr;
  KernelHandle *slot = nullptr;
  bool optional = false;
  bool fallback_to_cond = false;
};

// Manages loading an offline device binary module (plus an optional RDC conditional
// fallback module), resolving a table of `KernelBinding` entries, and cleanly releasing
// every kernel handle and module on teardown or partial-load failure.
class BlobModuleLoader {
 public:
  BlobModuleLoader() = default;

  bool is_loaded() const noexcept { return static_cast<bool>(primary_mod_); }
  ModuleHandle primary_module() const noexcept { return primary_mod_; }
  ModuleHandle cond_module() const noexcept { return cond_mod_; }

  // Loads `primary_blob` (and lazily `cond_blob` if any binding requests fallback),
  // resolving every `bindings[0..count)`. Rolls back all loaded handles on failure.
  bool load(GpuGraphBackend *be, const void *primary_blob, std::size_t primary_bytes,
            const KernelBinding *bindings, std::size_t count, const void *cond_blob = nullptr,
            std::size_t cond_bytes = 0) noexcept {
    if (be == nullptr || primary_blob == nullptr || primary_bytes == 0) {
      return false;
    }
    if (!be->load_module(primary_blob, primary_bytes, primary_mod_)) {
      return false;
    }
    for (std::size_t i = 0; i < count; ++i) {
      const auto &b = bindings[i];
      if (b.symbol == nullptr || b.slot == nullptr) {
        continue;
      }
      *b.slot = KernelHandle{};
      if (be->get_kernel(primary_mod_, b.symbol, *b.slot)) {
        continue;
      }
      if (b.fallback_to_cond && cond_blob != nullptr && cond_bytes > 0) {
        if (!cond_mod_) {
          (void)be->load_module(cond_blob, cond_bytes, cond_mod_);
        }
        if (cond_mod_ && be->get_kernel(cond_mod_, b.symbol, *b.slot)) {
          continue;
        }
      }
      if (!b.optional) {
        unload(be, bindings, count);
        return false;
      }
    }
    return true;
  }

  template <std::size_t N>
  bool load(GpuGraphBackend *be, const void *primary_blob, std::size_t primary_bytes,
            const KernelBinding (&bindings)[N], const void *cond_blob = nullptr,
            std::size_t cond_bytes = 0) noexcept {
    return load(be, primary_blob, primary_bytes, bindings, N, cond_blob, cond_bytes);
  }

  // Destroys every bound kernel handle and unloads primary and conditional modules.
  void unload(GpuGraphBackend *be, const KernelBinding *bindings, std::size_t count) noexcept {
    if (be != nullptr) {
      for (std::size_t i = 0; i < count; ++i) {
        if (bindings[i].slot != nullptr && *bindings[i].slot) {
          be->destroy_kernel(*bindings[i].slot);
          *bindings[i].slot = KernelHandle{};
        }
      }
      if (cond_mod_) {
        be->unload_module(cond_mod_);
        cond_mod_ = ModuleHandle{};
      }
      if (primary_mod_) {
        be->unload_module(primary_mod_);
        primary_mod_ = ModuleHandle{};
      }
    } else {
      for (std::size_t i = 0; i < count; ++i) {
        if (bindings[i].slot != nullptr) {
          *bindings[i].slot = KernelHandle{};
        }
      }
      cond_mod_ = ModuleHandle{};
      primary_mod_ = ModuleHandle{};
    }
  }

  template <std::size_t N>
  void unload(GpuGraphBackend *be, const KernelBinding (&bindings)[N]) noexcept {
    unload(be, bindings, N);
  }

 private:
  ModuleHandle primary_mod_{};
  ModuleHandle cond_mod_{};
};

// ---------------------------------------------------------------------------
// Direct-launch async H2D/D2H/sync helper
// ---------------------------------------------------------------------------

// Stream-ordered helper for optional async H2D staging upload before a direct launch.
// Returns true when no copy is needed (bytes == 0, null, or aliased pointers `d_dst == h_src`)
// or when `be->memcpy_h2d_async` succeeds. Distinct-buffer copies are preserved under USM.
inline bool stage_h2d_if_needed(GpuGraphBackend *be, void *d_dst, const void *h_src,
                                std::size_t bytes) noexcept {
  if (bytes == 0u || d_dst == nullptr || h_src == nullptr || d_dst == h_src) {
    return true;
  }
  return (be != nullptr) && be->memcpy_h2d_async(d_dst, h_src, bytes);
}

// Stream-ordered helper for optional async D2H staging download after a direct launch.
// Returns true when no copy is needed (bytes == 0, null, or aliased pointers `h_dst == d_src`)
// or when `be->memcpy_d2h_async` succeeds. Distinct-buffer copies are preserved under USM.
inline bool stage_d2h_if_needed(GpuGraphBackend *be, void *h_dst, const void *d_src,
                                std::size_t bytes) noexcept {
  if (bytes == 0u || h_dst == nullptr || d_src == nullptr ||
      static_cast<const void *>(h_dst) == d_src) {
    return true;
  }
  return (be != nullptr) && be->memcpy_d2h_async(h_dst, d_src, bytes);
}

// Synchronizes `be` when `force_sync` is true or async pipelining is disabled; otherwise
// leaves work queued on the FIFO driver stream (already marked dirty by `launch_kernel`).
inline bool finish_direct_launch(GpuGraphBackend *be, bool force_sync = false) noexcept {
  if (be == nullptr) {
    return false;
  }
  if (!force_sync && async_pipeline_enabled()) {
    return true;
  }
  return be->sync();
}

// Computes standard 1D grid dimensions for `total_work` elements at `block_size` threads.
inline Dim3 make_grid_1d(std::size_t total_work, std::uint32_t block_size) noexcept {
  if (total_work == 0u || block_size == 0u) {
    return Dim3{0u, 1u, 1u};
  }
  const std::size_t blocks = (total_work + block_size - 1u) / block_size;
  return Dim3{static_cast<std::uint32_t>(blocks), 1u, 1u};
}

}  // namespace enzo::graph

#endif  // ENZO_GRAPH_GRAPH_LAUNCH_HELPERS_H_
