/***********************************************************************
/
/  UNIT TEST: VENDOR-NEUTRAL GPU COMMAND GRAPH RUNTIME (PHASE 0)
/
/  PURPOSE:
/    Validates Phase 0 deliverables across CPU-only, Intel Level Zero
/    (Iris Xe / PVC), and NVIDIA CUDA (sm_61 / sm_90) builds:
/      1. Clean nullptr fallback when GPU offload or graphs are inactive
/      2. Offline module load (`enzo_probe_blob`) & zero-copy in-place
/         execution on `EnzoDevicePool` / `omp_target_alloc` slabs
/      3. Graph lifetime decoupling (`destroy_graph` before `launch(exec)`)
/         and deterministic multi-replay parity with `#pragma omp target`
/      4. Graph `add_memset_node` and `add_memcpy_d2d_node`
/      5. Dynamic device-controlled 10-iteration loop with early bailout
/         at iteration 6 via:
/           - Tier B+ hardware indirect dispatch (Level Zero)
/           - Tier B device-predicated burst (all backends)
/           - Tier A hardware conditional WHILE + IF (CUDA 12.4+)
/
************************************************************************/

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

#include "EnzoOpenMP.h"
#include "EnzoDevicePool.h"
#include "EnzoTarget.h"
#include "graph/EnzoGraphProbeCommon.h"
#include "graph/GpuGraphBackend.h"

namespace enzo::cooling {
void free_device_tables() noexcept {}
}  // namespace enzo::cooling

namespace enzo::lb5diag {
bool enabled() noexcept {
  return false;
}
void add_comm_stat(int, int, double, std::uint64_t, std::uint64_t) noexcept {}
}  // namespace enzo::lb5diag

void my_exit(int status) {
  std::exit(status);
}

#if defined(ENZO_GPU_GRAPHS)
namespace enzo::graph::blobs {
extern const unsigned char enzo_probe_blob[];
extern const std::size_t enzo_probe_blob_size;
}  // namespace enzo::graph::blobs
#endif

namespace {

void check(bool cond, const char *msg) {
  if (!cond) {
    std::fprintf(stderr, "FAIL: %s\n", msg);
    std::exit(1);
  }
}

void check_near(float actual, float expected, float tol, const char *label) {
  if (std::fabs(actual - expected) > tol) {
    std::fprintf(stderr, "FAIL: %s: actual=%.6f expected=%.6f (tol=%g)\n", label, actual, expected,
                 tol);
    std::exit(1);
  }
}

void TestCpuFallbackSafety() {
  check_near(enzo::graph::probe::probe_step_formula(2.0f, 3.0f, 1.5f), 7.5f, 1.0e-6f,
             "ProbeFormulaHost");
  const auto saved = enzo::target::device_mode();
  enzo::target::set_device_mode(enzo::target::DeviceMode::kCpu, 0);
  check(enzo::graph::active_backend() == nullptr,
        "active_backend() must return nullptr in CPU mode");
  enzo::target::set_device_mode(saved, 0);
  std::printf("[PASS] CPU fallback returns nullptr cleanly\n");
}

#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD) && defined(ENZO_GPU_GRAPHS)

void TestZeroCopyOpenMPInteropAndReplay(enzo::graph::GpuGraphBackend *backend,
                                        enzo::graph::ModuleHandle mod) {
  using namespace enzo::graph;
  const int dev = enzo::target::target_device();
  const int n = 64;
  const std::size_t bytes = static_cast<std::size_t>(n) * sizeof(float);

  std::vector<float> h(static_cast<std::size_t>(n), 0.0f);
  for (int i = 0; i < n; ++i) {
    h[static_cast<std::size_t>(i)] = static_cast<float>(i);
  }

  float *d_data = static_cast<float *>(enzo::device_pool::alloc_device_slab(bytes));
  check(d_data != nullptr, "alloc_device_slab(d_data) failed");
  enzo::device_pool::memcpy_h2d(d_data, h.data(), bytes);

  // Step 1: Mutate d_data in-place using standard OpenMP target offload.
#pragma omp target teams distribute parallel for device(dev) is_device_ptr(d_data) firstprivate(n)
  for (int i = 0; i < n; ++i) {
    d_data[i] += 10.0f;
  }

  // Step 2: Record a graph calling `enzo_probe_scale_add`, instantiate, then destroy
  // the mutable GraphHandle BEFORE launching exec twice to verify decoupled lifetimes.
  KernelHandle k_scale{};
  check(backend->get_kernel(mod, "enzo_probe_scale_add", k_scale),
        "get_kernel(enzo_probe_scale_add) failed");

  GraphHandle g{};
  check(backend->create_graph(g), "create_graph failed");

  float scale = 2.0f;
  float bias = 1.5f;
  int n_arg = n;
  const KernelArg args[4] = {KernelArg::from(d_data), KernelArg::from(scale), KernelArg::from(bias),
                             KernelArg::from(n_arg)};
  NodeHandle n0{};
  check(backend->add_kernel_node(g, k_scale, Dim3{2, 1, 1}, Dim3{32, 1, 1}, 0u, args, 4, nullptr, 0,
                                 n0),
        "add_kernel_node(enzo_probe_scale_add) failed");

  GraphExecHandle exec{};
  check(backend->instantiate(g, exec), "instantiate failed");
  backend->destroy_graph(g);

  // Replay the executable graph twice back-to-back.
  check(backend->launch(exec), "launch #1 failed");
  check(backend->launch(exec), "launch #2 failed");
  check(backend->sync(), "sync after replay failed");

  backend->destroy_exec(exec);
  backend->destroy_kernel(k_scale);

  // Step 3: Mutate d_data in-place again via OpenMP target offload and verify parity.
#pragma omp target teams distribute parallel for device(dev) is_device_ptr(d_data) firstprivate(n)
  for (int i = 0; i < n; ++i) {
    d_data[i] += 100.0f;
  }

  enzo::device_pool::memcpy_d2h(h.data(), d_data, bytes);
  enzo::device_pool::free_device_slab(d_data, bytes);

  for (int i = 0; i < n; ++i) {
    float exp_val = static_cast<float>(i) + 10.0f;
    exp_val = enzo::graph::probe::probe_step_formula(exp_val, scale, bias);
    exp_val = enzo::graph::probe::probe_step_formula(exp_val, scale, bias);
    exp_val += 100.0f;
    check_near(h[static_cast<std::size_t>(i)], exp_val, 1.0e-4f, "ZeroCopyReplay");
  }
  std::printf("[PASS] Zero-copy OpenMP <-> %s Graph interop & 2x replay\n", backend->name());
}

void TestMemsetAndMemcpyNodes(enzo::graph::GpuGraphBackend *backend,
                              enzo::graph::ModuleHandle mod) {
  using namespace enzo::graph;
  const int n = 32;
  const std::size_t bytes = static_cast<std::size_t>(n) * sizeof(float);

  float *d_src = static_cast<float *>(enzo::device_pool::alloc_device_slab(bytes));
  float *d_dst = static_cast<float *>(enzo::device_pool::alloc_device_slab(bytes));
  check(d_src != nullptr && d_dst != nullptr, "alloc_device_slab failed");

  std::vector<float> init_val(static_cast<std::size_t>(n), -99.0f);
  enzo::device_pool::memcpy_h2d(d_src, init_val.data(), bytes);
  enzo::device_pool::memcpy_h2d(d_dst, init_val.data(), bytes);

  KernelHandle k_scale{};
  check(backend->get_kernel(mod, "enzo_probe_scale_add", k_scale), "get_kernel failed");

  GraphHandle g{};
  check(backend->create_graph(g), "create_graph failed");

  // Node 0: zero d_src -> Node 1: d_src = 0 * 3 + 7.25 = 7.25 -> Node 2: copy d_src -> d_dst
  NodeHandle n_zero{};
  check(backend->add_memset_node(g, d_src, 0u, bytes, nullptr, 0, n_zero),
        "add_memset_node failed");

  float scale = 3.0f;
  float bias = 7.25f;
  int n_arg = n;
  const KernelArg args[4] = {KernelArg::from(d_src), KernelArg::from(scale), KernelArg::from(bias),
                             KernelArg::from(n_arg)};
  NodeHandle n_kern{};
  check(backend->add_kernel_node(g, k_scale, Dim3{1, 1, 1}, Dim3{32, 1, 1}, 0u, args, 4, &n_zero, 1,
                                 n_kern),
        "add_kernel_node failed");

  NodeHandle n_copy{};
  check(backend->add_memcpy_d2d_node(g, d_dst, d_src, bytes, &n_kern, 1, n_copy),
        "add_memcpy_d2d_node failed");

  GraphExecHandle exec{};
  check(backend->instantiate(g, exec), "instantiate failed");
  backend->destroy_graph(g);

  check(backend->launch(exec), "launch failed");
  check(backend->sync(), "sync failed");

  std::vector<float> h_dst(static_cast<std::size_t>(n), 0.0f);
  enzo::device_pool::memcpy_d2h(h_dst.data(), d_dst, bytes);
  for (int i = 0; i < n; ++i) {
    check_near(h_dst[static_cast<std::size_t>(i)], 7.25f, 1.0e-5f, "MemsetMemcpyD2D");
  }

  backend->destroy_exec(exec);
  backend->destroy_kernel(k_scale);
  enzo::device_pool::free_device_slab(d_src, bytes);
  enzo::device_pool::free_device_slab(d_dst, bytes);
  std::printf("[PASS] Graph memset + kernel + memcpy_d2d chain (%s)\n", backend->name());
}

void TestDynamicBailoutLoopTierB(enzo::graph::GpuGraphBackend *backend,
                                 enzo::graph::ModuleHandle mod) {
  using namespace enzo::graph;
  using enzo::graph::probe::ProbeLoopState;

  const int n = 32;
  const std::size_t data_bytes = static_cast<std::size_t>(n) * sizeof(float);
  const std::size_t st_bytes = sizeof(ProbeLoopState);

  float *d_data = static_cast<float *>(enzo::device_pool::alloc_device_slab(data_bytes));
  auto *d_st = static_cast<ProbeLoopState *>(enzo::device_pool::alloc_device_slab(st_bytes));
  check(d_data != nullptr && d_st != nullptr, "alloc_device_slab failed");

  std::vector<float> h_data(static_cast<std::size_t>(n), 1.0f);
  ProbeLoopState h_st{};
  h_st.iter = 0;
  h_st.max_iters = 10;
  h_st.bailout_at = 6;  // Must run exactly 6 steps and skip ticks 6..9
  h_st.bailed_out = 0;
  h_st.executed_steps = 0;
  h_st.active_branch = 0;
  enzo::device_pool::memcpy_h2d(d_data, h_data.data(), data_bytes);
  enzo::device_pool::memcpy_h2d(d_st, &h_st, st_bytes);

  float scale = 1.5f;
  float bias = 0.5f;
  int n_arg = n;
  const int kBurstTicks = 10;

  if (backend->supports_indirect_dispatch()) {
    auto *d_gc = static_cast<IndirectGroupCount *>(
        enzo::device_pool::alloc_device_slab(sizeof(IndirectGroupCount)));
    check(d_gc != nullptr, "alloc_device_slab(d_gc) failed");

    KernelHandle k_sched{}, k_step{};
    check(backend->get_kernel(mod, "enzo_probe_schedule_indirect", k_sched),
          "get_kernel(enzo_probe_schedule_indirect) failed");
    check(backend->get_kernel(mod, "enzo_probe_indirect_step", k_step),
          "get_kernel(enzo_probe_indirect_step) failed");

    GraphHandle g{};
    check(backend->create_graph(g), "create_graph failed");

    unsigned int groups = 1u;
    const KernelArg sched_args[3] = {KernelArg::from(d_st), KernelArg::from(d_gc),
                                     KernelArg::from(groups)};
    const KernelArg step_args[5] = {KernelArg::from(d_data), KernelArg::from(d_st),
                                    KernelArg::from(scale), KernelArg::from(bias),
                                    KernelArg::from(n_arg)};

    NodeHandle prev{};
    for (int t = 0; t < kBurstTicks; ++t) {
      NodeHandle n_sched{}, n_step{};
      check(backend->add_kernel_node(g, k_sched, Dim3{1, 1, 1}, Dim3{1, 1, 1}, 0u, sched_args, 3,
                                     prev ? &prev : nullptr, prev ? 1u : 0u, n_sched),
            "add_kernel_node(sched_indirect) failed");
      check(backend->add_indirect_kernel_node(g, k_step, d_gc, Dim3{32, 1, 1}, 0u, step_args, 5,
                                              &n_sched, 1, n_step),
            "add_indirect_kernel_node failed");
      prev = n_step;
    }

    GraphExecHandle exec{};
    check(backend->instantiate(g, exec), "instantiate(Tier B+) failed");
    backend->destroy_graph(g);
    check(backend->launch(exec), "launch(Tier B+) failed");
    check(backend->sync(), "sync(Tier B+) failed");

    backend->destroy_exec(exec);
    backend->destroy_kernel(k_sched);
    backend->destroy_kernel(k_step);
    enzo::device_pool::free_device_slab(d_gc, sizeof(IndirectGroupCount));
  } else {
    KernelHandle k_sched{}, k_step{};
    check(backend->get_kernel(mod, "enzo_probe_schedule_predicated", k_sched),
          "get_kernel(enzo_probe_schedule_predicated) failed");
    check(backend->get_kernel(mod, "enzo_probe_predicated_step", k_step),
          "get_kernel(enzo_probe_predicated_step) failed");

    GraphHandle g{};
    check(backend->create_graph(g), "create_graph failed");

    const KernelArg sched_args[1] = {KernelArg::from(d_st)};
    const KernelArg step_args[5] = {KernelArg::from(d_data), KernelArg::from(d_st),
                                    KernelArg::from(scale), KernelArg::from(bias),
                                    KernelArg::from(n_arg)};

    NodeHandle prev{};
    for (int t = 0; t < kBurstTicks; ++t) {
      NodeHandle n_sched{}, n_step{};
      check(backend->add_kernel_node(g, k_sched, Dim3{1, 1, 1}, Dim3{1, 1, 1}, 0u, sched_args, 1,
                                     prev ? &prev : nullptr, prev ? 1u : 0u, n_sched),
            "add_kernel_node(sched_pred) failed");
      check(backend->add_kernel_node(g, k_step, Dim3{1, 1, 1}, Dim3{32, 1, 1}, 0u, step_args, 5,
                                     &n_sched, 1, n_step),
            "add_kernel_node(pred_step) failed");
      prev = n_step;
    }

    GraphExecHandle exec{};
    check(backend->instantiate(g, exec), "instantiate(Tier B) failed");
    backend->destroy_graph(g);
    check(backend->launch(exec), "launch(Tier B) failed");
    check(backend->sync(), "sync(Tier B) failed");

    backend->destroy_exec(exec);
    backend->destroy_kernel(k_sched);
    backend->destroy_kernel(k_step);
  }

  enzo::device_pool::memcpy_d2h(&h_st, d_st, st_bytes);
  enzo::device_pool::memcpy_d2h(h_data.data(), d_data, data_bytes);
  enzo::device_pool::free_device_slab(d_data, data_bytes);
  enzo::device_pool::free_device_slab(d_st, st_bytes);

  check(h_st.iter == 6, "Tier B/B+: iter should equal bailout_at (6)");
  check(h_st.executed_steps == 6, "Tier B/B+: executed_steps should equal 6");
  check(h_st.bailed_out == 1, "Tier B/B+: bailed_out flag should be set");
  float exp_val = 1.0f;
  for (int s = 0; s < 6; ++s) {
    exp_val = enzo::graph::probe::probe_step_formula(exp_val, scale, bias);
  }
  for (int i = 0; i < n; ++i) {
    check_near(h_data[static_cast<std::size_t>(i)], exp_val, 1.0e-4f, "TierB_BailoutLoop");
  }
  std::printf("[PASS] Dynamic bailout loop (%s, %s: 6/10 executed, 4 skipped on device)\n",
              backend->name(),
              backend->supports_indirect_dispatch() ? "Tier B+ indirect" : "Tier B predicated");
}

void TestDynamicBailoutLoopTierA(enzo::graph::GpuGraphBackend *backend,
                                 enzo::graph::ModuleHandle mod) {
  using namespace enzo::graph;
  using enzo::graph::probe::ProbeLoopState;

  if (!backend->supports_conditional_nodes()) {
    std::printf("[SKIP] Tier A hardware WHILE/IF conditional nodes not exposed by %s\n",
                backend->name());
    return;
  }

  KernelHandle k_sched{}, k_step{};
  if (!backend->get_kernel(mod, "enzo_probe_schedule_while", k_sched)) {
    std::printf("[SKIP] Tier A kernel enzo_probe_schedule_while not compiled in module\n");
    return;
  }
  check(backend->get_kernel(mod, "enzo_probe_predicated_step", k_step),
        "get_kernel(enzo_probe_predicated_step) failed");

  const int n = 32;
  const std::size_t data_bytes = static_cast<std::size_t>(n) * sizeof(float);
  const std::size_t st_bytes = sizeof(ProbeLoopState);

  float *d_data = static_cast<float *>(enzo::device_pool::alloc_device_slab(data_bytes));
  auto *d_st = static_cast<ProbeLoopState *>(enzo::device_pool::alloc_device_slab(st_bytes));
  check(d_data != nullptr && d_st != nullptr, "alloc_device_slab failed");

  std::vector<float> h_data(static_cast<std::size_t>(n), 1.0f);
  ProbeLoopState h_st{0, 10, 6, 0, 0, 0};
  enzo::device_pool::memcpy_h2d(d_data, h_data.data(), data_bytes);
  enzo::device_pool::memcpy_h2d(d_st, &h_st, st_bytes);

  GraphHandle root_g{};
  check(backend->create_graph(root_g), "create_graph(root) failed");

  CondHandle while_h{}, if_h{};
  check(backend->create_conditional_handle(root_g, 1u, while_h),
        "create_conditional_handle(while) failed");
  check(backend->create_conditional_handle(root_g, 0u, if_h),
        "create_conditional_handle(if) failed");

  NodeHandle n_while{};
  GraphHandle while_body{};
  check(backend->add_while_node(root_g, while_h, nullptr, 0, n_while, while_body),
        "add_while_node failed");

  const KernelArg sched_args[3] = {KernelArg::from(d_st), KernelArg::from(while_h.value),
                                   KernelArg::from(if_h.value)};
  NodeHandle n_sched{};
  check(backend->add_kernel_node(while_body, k_sched, Dim3{1, 1, 1}, Dim3{1, 1, 1}, 0u, sched_args,
                                 3, nullptr, 0, n_sched),
        "add_kernel_node(schedule_while) failed");

  NodeHandle n_if{};
  GraphHandle if_body{};
  check(backend->add_if_node(while_body, if_h, &n_sched, 1, n_if, if_body), "add_if_node failed");

  float scale = 1.5f;
  float bias = 0.5f;
  int n_arg = n;
  const KernelArg step_args[5] = {KernelArg::from(d_data), KernelArg::from(d_st),
                                  KernelArg::from(scale), KernelArg::from(bias),
                                  KernelArg::from(n_arg)};
  NodeHandle n_step{};
  check(backend->add_kernel_node(if_body, k_step, Dim3{1, 1, 1}, Dim3{32, 1, 1}, 0u, step_args, 5,
                                 nullptr, 0, n_step),
        "add_kernel_node(if_body) failed");

  GraphExecHandle exec{};
  check(backend->instantiate(root_g, exec), "instantiate(Tier A) failed");
  backend->destroy_graph(root_g);

  check(backend->launch(exec), "launch(Tier A) failed");
  check(backend->sync(), "sync(Tier A) failed");

  backend->destroy_exec(exec);
  backend->destroy_kernel(k_sched);
  backend->destroy_kernel(k_step);

  enzo::device_pool::memcpy_d2h(&h_st, d_st, st_bytes);
  enzo::device_pool::memcpy_d2h(h_data.data(), d_data, data_bytes);
  enzo::device_pool::free_device_slab(d_data, data_bytes);
  enzo::device_pool::free_device_slab(d_st, st_bytes);

  check(h_st.iter == 6 && h_st.executed_steps == 6 && h_st.bailed_out == 1,
        "Tier A WHILE/IF bailout state mismatch");
  float exp_val = 1.0f;
  for (int s = 0; s < 6; ++s) {
    exp_val = enzo::graph::probe::probe_step_formula(exp_val, scale, bias);
  }
  for (int i = 0; i < n; ++i) {
    check_near(h_data[static_cast<std::size_t>(i)], exp_val, 1.0e-4f, "TierA_WhileIfLoop");
  }
  std::printf("[PASS] Dynamic bailout loop (%s, Tier A hardware WHILE+IF: 6/10 executed)\n",
              backend->name());
}

#endif  // _OPENMP && ENZO_OMP_OFFLOAD && ENZO_GPU_GRAPHS

}  // namespace

int main() {
  enzo::target::initialize_device_runtime(0);

  TestCpuFallbackSafety();

#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD) && defined(ENZO_GPU_GRAPHS)
  if (enzo::target::gpu_active() &&
      enzo::target::device_mode() != enzo::target::DeviceMode::kHostTargetTest) {
    enzo::graph::GpuGraphBackend *backend = enzo::graph::active_backend();
    check(backend != nullptr && backend->is_available(),
          "Expected active GpuGraphBackend on GPU offload build with ENZO_GPU_GRAPHS");

    enzo::graph::ModuleHandle mod{};
    check(backend->load_module(enzo::graph::blobs::enzo_probe_blob,
                               enzo::graph::blobs::enzo_probe_blob_size, mod),
          "load_module(enzo_probe_blob) failed");

    TestZeroCopyOpenMPInteropAndReplay(backend, mod);
    TestMemsetAndMemcpyNodes(backend, mod);
    TestDynamicBailoutLoopTierB(backend, mod);
    TestDynamicBailoutLoopTierA(backend, mod);

    backend->unload_module(mod);
  } else {
    std::printf("[INFO] GPU inactive at runtime; skipping live GPU graph execution checks\n");
  }
#else
  std::printf("[INFO] Built without ENZO_GPU_GRAPHS; CPU fallback verified\n");
#endif

  enzo::graph::shutdown_backend();
  enzo::device_pool::shutdown();
  std::printf("test_gpu_graph_runtime PASSED\n");
  return 0;
}
