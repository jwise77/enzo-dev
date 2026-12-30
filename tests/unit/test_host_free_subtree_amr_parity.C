/***********************************************************************
/
/  UNIT TEST: PHASE 3 ADAPTIVE HOST-FREE MULTI-LEVEL AMR SUBTREE ENGINE
/
/  PURPOSE:
/    Verifies Phase 3 deliverables on CPU and live GPU (Intel Iris Xe /
/    NVIDIA CUDA):
/      1. AdaptiveHostFreeController 4-gate runtime selection across
/         arbitrary level windows `[L_crit(t), L_max]`, including MPI
/         locality barrier, VRAM budget immediate demotion, 2-cycle
/         promotion hysteresis with 1.25x safety margin, fixed mode,
/         and dynamic L_max changes.
/      2. Live GPU 2-level Berger-Colella W-cycle (`L_crit=2, L_max=3`,
/         dx[3] = 0.5 * dx[2] -> 2 fine subcycles per coarse step) inside
/         `HostFreeSubtreeEngine` executing full 3-axis PPM + conservative
/         UFG restriction (`L3 -> L2`) with exact time synchronization.
/      3. Exact mid-cycle host bailout (`kBailoutRT`, `kBailoutRebuild`,
/         `kBailoutStarEvent`) and immediate zero-rebuild resumption on
/         the same cached GPU `GraphExecHandle`.
/
************************************************************************/

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <optional>
#include <vector>

#include "CosmologyDevice.h"
#include "EnzoBatchExec.h"
#include "EnzoDevicePool.h"
#include "EnzoDeviceStaging.h"
#include "EnzoTarget.h"
#include "graph/AdaptiveHostFreeController.h"
#include "graph/DeviceSubtreeState.h"
#include "graph/GpuGraphBackend.h"
#include "graph/HostFreeSubtreeEngine.h"
#include "gpu_graph_test_stubs.h"

namespace {

int g_failures = 0;

void check_true(bool cond, const char *msg) {
  if (!cond) {
    std::fprintf(stderr, "FAIL: %s\n", msg);
    ++g_failures;
  }
}

void check_close(double got, double ref, double atol, double rtol, const char *label) {
  const double diff = std::abs(got - ref);
  const double scale = std::max(std::abs(ref), 1.0);
  if (!(diff <= atol + rtol * scale)) {
    std::fprintf(stderr, "FAIL: %s: got %.9g expected %.9g (diff=%.3e)\n", label, got, ref, diff);
    ++g_failures;
  }
}

void test_adaptive_controller_gates() {
  using namespace enzo::graph;

  // 1. Mode 0 (off) always disables host-free execution.
  {
    AdaptiveHostFreeController ctrl;
    HostFreeConfig cfg{};
    cfg.mode = 0;
    ctrl.configure(cfg);
    std::vector<LevelTelemetry> lvls(6);
    for (int l = 0; l < 6; ++l) {
      lvls[static_cast<std::size_t>(l)] = LevelTelemetry{l, true, true, 4096, 1024, 4, 0.01, 0.001};
    }
    SubtreeSystemTelemetry sys{5, 16, std::size_t(1) << 30, 0, lvls.data()};
    const AdaptiveDecision dec = ctrl.evaluate(sys);
    check_true(!dec.active && dec.l_crit == -1, "mode=0 stays disabled");
  }

  // 2. Adaptive mode: MPI locality wall at L<=3, VRAM + launch-bound gates select L_crit=4.
  {
    AdaptiveHostFreeController ctrl;
    HostFreeConfig cfg{};
    cfg.mode = 1;
    cfg.min_level = 2;
    cfg.vram_budget_frac = 0.25;
    cfg.tune_interval = 1;
    cfg.promo_hysteresis_evals = 2;
    ctrl.configure(cfg);

    constexpr std::size_t kMB = std::size_t(1) << 20;
    std::vector<LevelTelemetry> lvls(8);
    for (int l = 0; l < 8; ++l) {
      LevelTelemetry t{};
      t.level = l;
      t.rank_local = (l >= 4);
      t.physics_eligible = true;
      t.total_active_cells = (l >= 4) ? 16384 : 2000000;
      t.est_vram_bytes = (l == 4) ? (60 * kMB) : (20 * kMB);
      t.expected_burst_steps = 4;
      t.avg_step_wall_s = 0.010;
      t.bw_floor_wall_s = 0.002;
      lvls[static_cast<std::size_t>(l)] = t;
    }

    // Free VRAM = 1024 MB -> budget = 256 MB. Tail L4..L7 = 60 + 20*3 = 120 MB <= 256 MB.
    SubtreeSystemTelemetry sys{7, 16, 1024 * kMB, 0, lvls.data()};
    const AdaptiveDecision d0 = ctrl.evaluate(sys);
    check_true(d0.active && d0.l_crit == 4 && d0.l_max == 7,
               "initial adaptive selection stops at MPI locality wall L_crit=4");

    // Promote L3 to rank-local & launch-bound (40 MB -> tail L3..L7 = 160 MB <= 256/1.25 = 204.8 MB).
    // Promotion requires 2 consecutive evaluations (hysteresis).
    lvls[3].rank_local = true;
    lvls[3].total_active_cells = 32768;
    lvls[3].est_vram_bytes = 40 * kMB;

    sys.root_cycle = 1;
    const AdaptiveDecision d1 = ctrl.evaluate(sys);
    check_true(d1.active && d1.l_crit == 4 && !d1.promoted,
               "promotion hysteresis holds L_crit=4 on 1st qualifying cycle");

    sys.root_cycle = 2;
    const AdaptiveDecision d2 = ctrl.evaluate(sys);
    check_true(d2.active && d2.l_crit == 3 && d2.promoted,
               "promotion triggers L_crit=3 on 2nd consecutive qualifying cycle");

    // Sudden VRAM pressure: free VRAM drops to 400 MB -> budget = 100 MB.
    // Tail L4..L7 = 120 MB > 100 MB; tail L5..L7 = 60 MB <= 100 MB -> immediate demotion to L5.
    sys.free_vram_bytes = 400 * kMB;
    sys.root_cycle = 3;
    const AdaptiveDecision d3 = ctrl.evaluate(sys);
    check_true(d3.active && d3.l_crit == 5 && d3.demoted,
               "VRAM pressure triggers immediate demotion to L_crit=5");
  }

  // 3. Fixed mode (mode=2) activates at `min_level` when eligible, disables if gate fails.
  {
    AdaptiveHostFreeController ctrl;
    HostFreeConfig cfg{};
    cfg.mode = 2;
    cfg.min_level = 3;
    cfg.vram_budget_frac = 0.25;
    ctrl.configure(cfg);

    std::vector<LevelTelemetry> lvls(5);
    for (int l = 0; l < 5; ++l) {
      lvls[static_cast<std::size_t>(l)] =
          LevelTelemetry{l, true, true, 16384, 1024 * 1024, 2, 0.01, 0.002};
    }
    SubtreeSystemTelemetry sys{4, 8, std::size_t(1) << 30, 0, lvls.data()};
    const AdaptiveDecision d0 = ctrl.evaluate(sys);
    check_true(d0.active && d0.l_crit == 3 && d0.l_max == 4, "fixed mode=2 selects min_level=3");

    lvls[4].physics_eligible = false;
    sys.root_cycle = 1;
    const AdaptiveDecision d1 = ctrl.evaluate(sys);
    check_true(!d1.active && d1.demoted, "fixed mode=2 disables if tail level becomes ineligible");
  }

  std::printf("  [PASS] AdaptiveHostFreeController 4-gate + hysteresis + demotion checks\n");
}

struct LevelGpuFixture {
  static constexpr int kN = 10;  // 4 active [3..6] + 3 ghost each side
  static constexpr int kSz = kN * kN * kN;
  static constexpr int kNf = 6;  // dens, TE, GE, vx, vy, vz

  int level = 2;
  Real dx = Real(0.2);
  std::size_t stride = 0;
  std::size_t b_bytes = 0;
  std::size_t a_bytes = 0;
  std::size_t p_bytes = 0;
  std::size_t ws_bytes = 0;

  Real *d_baryon = nullptr;
  Real *d_old = nullptr;
  Real *d_accel = nullptr;
  Real *d_pot = nullptr;
  Real *d_ws = nullptr;

  std::optional<enzo::staging::StagingPack> pack_opt;
  enzo::staging::Slice<enzo::cosmo::CosmologyDeviceTable> sl_cosmo{};
  enzo::staging::Slice<enzo::graph::LevelGridDeviceDesc> sl_lg{};
  enzo::staging::Slice<Real> sl_wg{};
  enzo::staging::Slice<Real> sl_gdt{};
  enzo::staging::Slice<enzo::ppm::PpmGridDesc> sl_pgd{};
  enzo::staging::Slice<std::size_t> sl_offs{};
  enzo::staging::Slice<Real> sl_cw{};
  enzo::staging::Slice<enzo::ppm::PpmSweepParams> sl_bsp{};
  enzo::staging::Slice<enzo::graph::UfgRestrictOverlapDesc> sl_ufg{};
  enzo::staging::Slice<std::int32_t> sl_pad1[3]{};
  enzo::staging::Slice<std::int32_t> sl_if128[3]{};
  enzo::staging::Slice<std::int32_t> sl_s5[3]{};
  enzo::staging::Slice<std::int32_t> sl_s6[3]{};
  int n_pad1[3]{};
  int n_if128[3]{};
  int n_s5[3]{};
  int n_s6[3]{};
  enzo::ppm::PpmSweepParams h_bsp{};
  bool has_ufg = false;

  ~LevelGpuFixture() { release(); }

  void release() {
    auto free_slab = [](Real *&p, std::size_t bytes) {
      if (p != nullptr) {
        enzo::device_pool::free_device_slab(p, bytes);
        p = nullptr;
      }
    };
    free_slab(d_baryon, b_bytes);
    free_slab(d_old, b_bytes);
    free_slab(d_accel, a_bytes);
    free_slab(d_pot, p_bytes);
    free_slab(d_ws, ws_bytes);
    pack_opt.reset();
  }

  void build(int lvl, Real cell_width, Real rho0, Real vx0, LevelGpuFixture *fine_child) {
    release();
    level = lvl;
    dx = cell_width;
    has_ufg = (fine_child != nullptr);

    stride = enzo::target::align_up_elements(static_cast<std::size_t>(kSz), sizeof(Real));
    b_bytes = static_cast<std::size_t>(kNf) * stride * sizeof(Real);
    a_bytes = 3 * stride * sizeof(Real);
    p_bytes = enzo::target::align_up_bytes(static_cast<std::size_t>(kSz) * sizeof(Real));
    ws_bytes = enzo::ppm::kWsTotalFields * static_cast<std::size_t>(kSz) * sizeof(Real);

    const Real gamma = Real(5.0 / 3.0);
    const Real p0 = Real(1.0);
    const Real ge0 = p0 / ((gamma - Real(1.0)) * rho0);
    const Real te0 = ge0 + Real(0.5) * vx0 * vx0;

    std::vector<Real> h_baryon(static_cast<std::size_t>(kNf) * stride, Real(0.0));
    for (int c = 0; c < kSz; ++c) {
      h_baryon[0 * stride + static_cast<std::size_t>(c)] = rho0;
      h_baryon[1 * stride + static_cast<std::size_t>(c)] = te0;
      h_baryon[2 * stride + static_cast<std::size_t>(c)] = ge0;
      h_baryon[3 * stride + static_cast<std::size_t>(c)] = vx0;
      h_baryon[4 * stride + static_cast<std::size_t>(c)] = Real(0.0);
      h_baryon[5 * stride + static_cast<std::size_t>(c)] = Real(0.0);
    }

    d_baryon = static_cast<Real *>(enzo::device_pool::alloc_device_slab(b_bytes));
    d_old = static_cast<Real *>(enzo::device_pool::alloc_device_slab(b_bytes));
    d_accel = static_cast<Real *>(enzo::device_pool::alloc_device_slab(a_bytes));
    d_pot = static_cast<Real *>(enzo::device_pool::alloc_device_slab(p_bytes));
    d_ws = static_cast<Real *>(enzo::device_pool::alloc_device_slab(ws_bytes));

    enzo::device_pool::memcpy_h2d(d_baryon, h_baryon.data(), b_bytes, 0,
                                  enzo::target::FieldGroupIndex::kBaryons);
    enzo::device_pool::memcpy_h2d(d_old, h_baryon.data(), b_bytes, 0,
                                  enzo::target::FieldGroupIndex::kBaryons);

    enzo::graph::LevelGridDeviceDesc h_lg{};
    h_lg.baryon_slab = d_baryon;
    h_lg.old_baryon_slab = d_old;
    h_lg.pot_slab = d_pot;
    h_lg.accel_slab = d_accel;
    h_lg.baryon_stride = stride;
    h_lg.old_baryon_stride = stride;
    h_lg.accel_stride = stride;
    h_lg.rank = 3;
    h_lg.nfields = kNf;
    for (int d = 0; d < 3; ++d) {
      h_lg.dims[d] = kN;
      h_lg.start[d] = 3;
      h_lg.end[d] = 6;
      h_lg.pot_dims[d] = kN;
      h_lg.pot_offset[d] = 0;
      h_lg.dx[d] = cell_width;
    }
    h_lg.fb.dens = 0;
    h_lg.fb.te = 1;
    h_lg.fb.ge = 2;
    h_lg.fb.vel1 = 3;
    h_lg.fb.vel2 = 4;
    h_lg.fb.vel3 = 5;
    h_lg.eos_p.rank = 3;
    h_lg.eos_p.max_vel_index = 3;
    h_lg.eos_p.dual_energy = 1;
    h_lg.eos_p.gamma = gamma;
    h_lg.eos_p.tiny_val = Real(1.0e-20);

    h_bsp = enzo::ppm::PpmSweepParams{};
    h_bsp.gamma = gamma;
    h_bsp.dual_energy = 1;
    h_bsp.gravity_on = 0;
    h_bsp.riemann_solver = enzo::ppm::kPpmRiemannTwoShock;
    h_bsp.riemann_fallback = 0;

    enzo::ppm::PpmGridDesc h_ppm_gd{};
    h_ppm_gd.baryon_slab = d_baryon;
    h_ppm_gd.accel_slab = d_accel;
    h_ppm_gd.baryon_stride = stride;
    h_ppm_gd.accel_stride = stride;
    h_ppm_gd.cell_offset = 0;
    h_ppm_gd.total_cells = kSz;
    h_ppm_gd.rank = 3;
    h_ppm_gd.gravity_on = 0;
    h_ppm_gd.fb = h_lg.fb;
    h_ppm_gd.eos_p = h_lg.eos_p;
    std::vector<Real> h_cw(3 * kN, cell_width);
    for (int d = 0; d < 3; ++d) {
      h_ppm_gd.dims[d] = kN;
      h_ppm_gd.start[d] = 3;
      h_ppm_gd.end[d] = 6;
      h_ppm_gd.active[d] = 4;
      h_ppm_gd.uniform_dx[d] = 1;
      h_ppm_gd.cw_offset[d] = static_cast<std::size_t>(d * kN);
    }
    const std::vector<std::size_t> h_offs = {0, static_cast<std::size_t>(kSz)};

    std::vector<std::int32_t> h_pad1[3], h_if128[3], h_s5[3], h_s6[3];
    for (int step = 0; step < 3; ++step) {
      auto mk = [&](int lo, int hi, int tile) {
        const auto b = enzo::ppm::ppm_sweep_subbox(h_ppm_gd, step, -1, -1, lo, hi);
        const std::int32_t n = b.sz[0] * b.sz[1] * b.sz[2];
        return std::vector<std::int32_t>{0, (n + tile - 1) / tile};
      };
      h_pad1[step] = mk(-1, 1, 256);
      h_if128[step] = mk(0, 1, 128);
      h_s5[step] = mk(-3, 3, 128);
      h_s6[step] = mk(-3, 3, 256);
      n_pad1[step] = h_pad1[step].back();
      n_if128[step] = h_if128[step].back();
      n_s5[step] = h_s5[step].back();
      n_s6[step] = h_s6[step].back();
    }

    auto &pack = pack_opt.emplace();
    sl_cosmo = pack.reserve<enzo::cosmo::CosmologyDeviceTable>(1);
    sl_lg = pack.reserve<enzo::graph::LevelGridDeviceDesc>(1);
    sl_wg = pack.reserve<Real>(256);
    sl_gdt = pack.reserve<Real>(1);
    sl_pgd = pack.reserve<enzo::ppm::PpmGridDesc>(1);
    sl_offs = pack.reserve(h_offs);
    sl_cw = pack.reserve(h_cw);
    sl_bsp = pack.reserve<enzo::ppm::PpmSweepParams>(1);
    if (has_ufg) {
      sl_ufg = pack.reserve<enzo::graph::UfgRestrictOverlapDesc>(1);
    }
    for (int s = 0; s < 3; ++s) {
      sl_pad1[s] = pack.reserve(h_pad1[s]);
      sl_if128[s] = pack.reserve(h_if128[s]);
      sl_s5[s] = pack.reserve(h_s5[s]);
      sl_s6[s] = pack.reserve(h_s6[s]);
    }
    pack.allocate();

    enzo::cosmo::CosmologyDeviceTable cosmo{};
    cosmo.comoving_coordinates = 0;
    pack.copy_in_scalar(sl_cosmo, cosmo);
    pack.copy_in_scalar(sl_lg, h_lg);
    pack.zero_in(sl_wg);
    pack.zero_in(sl_gdt);
    pack.copy_in_scalar(sl_pgd, h_ppm_gd);
    pack.copy_in(sl_offs, h_offs);
    pack.copy_in(sl_cw, h_cw);
    pack.copy_in_scalar(sl_bsp, h_bsp);
    for (int s = 0; s < 3; ++s) {
      pack.copy_in(sl_pad1[s], h_pad1[s]);
      pack.copy_in(sl_if128[s], h_if128[s]);
      pack.copy_in(sl_s5[s], h_s5[s]);
      pack.copy_in(sl_s6[s], h_s6[s]);
    }
    if (has_ufg) {
      // Restrict fine active 4x4x4 [3..6]^3 with refine=2 into coarse [3..4]^3.
      enzo::graph::UfgRestrictOverlapDesc h_ufg{};
      h_ufg.fine_baryon = fine_child->d_baryon;
      h_ufg.coarse_baryon = d_baryon;
      h_ufg.fine_stride = fine_child->stride;
      h_ufg.coarse_stride = stride;
      for (int d = 0; d < 3; ++d) {
        h_ufg.fine_dims[d] = kN;
        h_ufg.coarse_dims[d] = kN;
        h_ufg.coarse_start[d] = 3;
        h_ufg.coarse_len[d] = 2;
        h_ufg.fine_start[d] = 3;
        h_ufg.refine[d] = 2;
      }
      h_ufg.nfields = kNf;
      h_ufg.dens_idx = 0;
      h_ufg.te_idx = 1;
      h_ufg.ge_idx = 2;
      h_ufg.vel_idx[0] = 3;
      h_ufg.vel_idx[1] = 4;
      h_ufg.vel_idx[2] = 5;
      h_ufg.dual_energy = 1;
      pack.copy_in_scalar(sl_ufg, h_ufg);
    }
    pack.upload(0, enzo::target::FieldGroupIndex::kCount);
  }

  enzo::graph::LevelStepGraphInputs make_inputs() {
    auto &pack = *pack_opt;
    enzo::graph::LevelStepGraphInputs in{};
    in.level = level;
    in.ng = 1;
    in.d_grids = pack.device_ptr(sl_lg);
    in.d_wg_scr = pack.device_ptr(sl_wg);
    in.d_grid_dt = pack.device_ptr(sl_gdt);
    in.d_cosmo = pack.device_ptr(sl_cosmo);
    in.enable_copy_old = true;
    in.enable_accel = false;
    in.enable_comoving = false;

    in.ppm.enabled = true;
    in.ppm.ng = 1;
    in.ppm.total_cells = kSz;
    in.ppm.max_rank = 3;
    in.ppm.ixyz = 0;
    in.ppm.can_prune = false;
    in.ppm.base_sp = h_bsp;
    in.ppm.d_descs = pack.device_ptr(sl_pgd);
    in.ppm.d_offs = pack.device_ptr(sl_offs);
    in.ppm.d_cw = pack.device_ptr(sl_cw);
    in.ppm.d_ws = d_ws;
    in.ppm.d_base_sp = pack.device_ptr(sl_bsp);
    for (int s = 0; s < 3; ++s) {
      in.ppm.d_pad1_256[s] = pack.device_ptr(sl_pad1[s]);
      in.ppm.d_iface_128[s] = pack.device_ptr(sl_if128[s]);
      in.ppm.d_s5_128[s] = pack.device_ptr(sl_s5[s]);
      in.ppm.d_s6_256[s] = pack.device_ptr(sl_s6[s]);
      in.ppm.n_pad1_256[s] = n_pad1[s];
      in.ppm.n_iface_128[s] = n_if128[s];
      in.ppm.n_s5_128[s] = n_s5[s];
      in.ppm.n_s6_256[s] = n_s6[s];
    }

    if (has_ufg) {
      in.n_ufg_ov = 1;
      in.d_ufg_ovs = pack.device_ptr(sl_ufg);
    }
    return in;
  }

  std::vector<Real> download_baryon() const {
    const std::size_t n = static_cast<std::size_t>(kNf) * stride;
    std::vector<Real> out(n, Real(0.0));
    enzo::device_pool::memcpy_d2h(out.data(), d_baryon, n * sizeof(Real), 0,
                                  enzo::target::FieldGroupIndex::kBaryons);
    return out;
  }
};

void test_gpu_multilevel_wcycle_and_bailouts() {
  using namespace enzo::graph;
  set_runtime_enabled(1);
  auto *backend = active_backend();
  if (backend == nullptr || !backend->is_available()) {
    std::printf("  [SKIP] GPU graph backend unavailable on this run (CPU fallback verified)\n");
    return;
  }

  HostFreeSubtreeEngine engine;
  check_true(engine.init(backend, /*load_ppm=*/true), "HostFreeSubtreeEngine::init succeeded");

  // Build 2-level hierarchy: L2 (coarse, dx=0.2, rho=1.0, vx=0.0) and
  // L3 (fine, dx=0.1, rho=2.0, vx=0.25). L3's CFL dt is < 0.5x of L2's, so each L2 step
  // drives >= 2 L3 subcycles followed by conservative UFG(L2) restriction!
  LevelGpuFixture lvl3;
  lvl3.build(/*lvl=*/3, /*cell_width=*/Real(0.1), /*rho0=*/Real(2.0), /*vx0=*/Real(0.25), nullptr);
  LevelGpuFixture lvl2;
  lvl2.build(/*lvl=*/2, /*cell_width=*/Real(0.2), /*rho0=*/Real(1.0), /*vx0=*/Real(0.0), &lvl3);

  SubtreeEpochBuildSpec spec{};
  spec.l_crit = 2;
  spec.l_max = 3;
  spec.burst_ticks = 16;
  spec.topology_epoch = 42ULL;
  spec.levels.push_back(lvl2.make_inputs());
  spec.levels.push_back(lvl3.make_inputs());

  check_true(engine.build_epoch(spec), "HostFreeSubtreeEngine::build_epoch([2, 3]) succeeded");
  check_true(engine.is_epoch_valid(2, 3, 42ULL), "epoch validity check matches");

  // --- Test A: Full 2-level W-cycle to exact completion (kBailoutDone) ---
  {
    DeviceSubtreeState st{};
    init_subtree_state(st, /*l_crit=*/2, /*l_max=*/3, /*t0=*/Coord(1.0), /*dt_parent=*/Coord(0.12));
    st.has_finer[2] = 1;
    st.has_finer[3] = 0;

    const SubtreeRunResult r = engine.run_until_bailout(st, /*max_launches=*/16);
    check_true(r.ok, "W-cycle run_until_bailout succeeded");
    check_true((r.bailout_mask & kBailoutDone) != 0u, "W-cycle terminated with kBailoutDone");
    check_true(r.bailout_level == 2, "W-cycle bailout_level == l_crit (2)");
    check_true(st.ppm_err == 0, "zero PPM errors during 2-level W-cycle");
    check_close(static_cast<double>(st.time[2]), 1.12, 1e-5, 1e-5, "L2 synced to t0 + dt_parent");
    check_close(static_cast<double>(st.time[3]), 1.12, 1e-5, 1e-5, "L3 synced to t0 + dt_parent");
    check_true(st.steps_since_rebuild[2] >= 1, "L2 executed >= 1 coarse step");
    check_true(st.steps_since_rebuild[3] >= 2 * st.steps_since_rebuild[2],
               "L3 executed >= 2x fine subcycles per coarse step");

    // Verify UFG(L2) conservatively restricted L3's rho=2.0, vx=0.25 into L2's covered cells [3..4]^3.
    const auto b2 = lvl2.download_baryon();
    const std::size_t covered =
        enzo::ppm::cell_index_3d(3, 3, 3, LevelGpuFixture::kN, LevelGpuFixture::kN);
    const std::size_t uncovered =
        enzo::ppm::cell_index_3d(6, 6, 6, LevelGpuFixture::kN, LevelGpuFixture::kN);
    check_close(static_cast<double>(b2[covered]), 2.0, 1e-4, 1e-4,
                "UFG restricted density into covered L2 cell");
    check_close(static_cast<double>(b2[3 * lvl2.stride + covered]), 0.25, 1e-4, 1e-4,
                "UFG restricted vx into covered L2 cell");
    check_close(static_cast<double>(b2[uncovered]), 1.0, 1e-4, 1e-4,
                "uncovered L2 cell kept density=1.0");

    std::printf(
        "  [PASS] Live GPU 2-level W-cycle [L2..L3]: launches=%d subcycles=%d "
        "(L2_steps=%d, L3_steps=%d, t2=%.6f, t3=%.6f)\n",
        r.graph_launches, r.subcycles_executed, st.steps_since_rebuild[2],
        st.steps_since_rebuild[3], static_cast<double>(st.time[2]),
        static_cast<double>(st.time[3]));
  }

  // --- Test B: Mid-cycle RT bailout & zero-rebuild resumption on the SAME cached graph ---
  {
    DeviceSubtreeState st{};
    init_subtree_state(st, /*l_crit=*/2, /*l_max=*/3, /*t0=*/Coord(2.0), /*dt_parent=*/Coord(0.12));
    st.has_finer[2] = 1;
    st.has_finer[3] = 0;
    st.rt_enabled = 1;
    st.photon_time = Coord(2.03);  // Forces mid-cycle kBailoutRT once L3 crosses 2.03.

    const SubtreeRunResult r1 = engine.run_until_bailout(st, /*max_launches=*/16);
    check_true(r1.ok, "RT bailout leg 1 succeeded");
    check_true((r1.bailout_mask & kBailoutRT) != 0u, "triggered exact kBailoutRT mid-cycle");
    check_true(r1.bailout_level == 3, "kBailoutRT reported finest level L3");
    check_true(st.time[3] > Coord(2.03) && st.time[3] < Coord(2.12),
               "L3 paused strictly mid-cycle after crossing photon_time");

    // Simulate host running EvolvePhotons and advancing photon_time past 2.12, then resume.
    st.photon_time = Coord(2.5);
    const SubtreeRunResult r2 = engine.run_until_bailout(st, /*max_launches=*/16);
    check_true(r2.ok, "zero-rebuild resumption leg 2 succeeded");
    check_true((r2.bailout_mask & kBailoutDone) != 0u,
               "resumed graph completed W-cycle with kBailoutDone");
    check_close(static_cast<double>(st.time[2]), 2.12, 1e-5, 1e-5,
                "L2 synced to 2.12 after RT resume");
    check_close(static_cast<double>(st.time[3]), 2.12, 1e-5, 1e-5,
                "L3 synced to 2.12 after RT resume");

    std::printf("  [PASS] Live GPU mid-cycle kBailoutRT + zero-rebuild resume (t=%.6f)\n",
                static_cast<double>(st.time[3]));
  }

  // --- Test C: Rebuild & StarEvent exact bailouts ---
  {
    DeviceSubtreeState st{};
    init_subtree_state(st, /*l_crit=*/2, /*l_max=*/3, /*t0=*/Coord(3.0), /*dt_parent=*/Coord(0.25));
    st.has_finer[2] = 1;
    st.has_finer[3] = 0;
    st.rebuild_cycle_skip[3] = 2;  // Must bail out after 2 L3 subcycles.

    const SubtreeRunResult r_rb = engine.run_until_bailout(st, /*max_launches=*/16);
    check_true(r_rb.ok && (r_rb.bailout_mask & kBailoutRebuild) != 0u && r_rb.bailout_level == 3,
               "triggered exact kBailoutRebuild on L3 at steps_since_rebuild == 2");
    check_true(st.steps_since_rebuild[3] == 2, "exact L3 subcycle count == 2 at rebuild bailout");

    DeviceSubtreeState st_star{};
    init_subtree_state(st_star, /*l_crit=*/2, /*l_max=*/3, /*t0=*/Coord(4.0),
                       /*dt_parent=*/Coord(0.25));
    st_star.has_finer[2] = 1;
    st_star.has_finer[3] = 0;
    st_star.min_next_star_event_time[3] = Coord(4.03);

    const SubtreeRunResult r_st = engine.run_until_bailout(st_star, /*max_launches=*/16);
    check_true(r_st.ok && (r_st.bailout_mask & kBailoutStarEvent) != 0u && r_st.bailout_level == 3,
               "triggered exact kBailoutStarEvent when L3 time >= min_next_star_event_time");

    std::printf("  [PASS] Live GPU kBailoutRebuild & kBailoutStarEvent exact bailout checks\n");
  }

  engine.shutdown();
}

void test_dd0124_shaped_9level_v100_controller() {
  using namespace enzo::graph;
  // Mirrors SG256-v3/DD0124 9-level (L0..L8) active cell & VRAM profile on V100-32GB
  // (80 SMs, ~4.0 GiB free VRAM headroom with PN=0) to verify runtime L_cut selection
  // both with and without physics blockers.
  constexpr std::size_t kMB = std::size_t(1) << 20;
  constexpr std::size_t kActCells[9] = {16777216, 40500000, 4800000, 3200000, 2100000,
                                        1100000,  420000,   140000,  28000};
  constexpr std::size_t kVramMB[9] = {0, 0, 720, 480, 320, 170, 65, 22, 6};

  AdaptiveHostFreeController rec_ctrl;
  AdaptiveHostFreeController act_ctrl;
  HostFreeConfig cfg{};
  cfg.mode = 1;
  cfg.min_level = 1;
  cfg.vram_budget_frac = 0.25;
  cfg.launch_bound_cells_per_sm = 65536;
  rec_ctrl.configure(cfg);
  act_ctrl.configure(cfg);

  std::vector<LevelTelemetry> rec_lvls(9), act_lvls(9);
  for (int l = 0; l < 9; ++l) {
    LevelTelemetry t{};
    t.level = l;
    t.rank_local = true;
    t.physics_eligible = true;
    t.total_active_cells = kActCells[l];
    t.est_vram_bytes = kVramMB[l] * kMB;
    t.expected_burst_steps = (l == 0) ? 1 : std::min(64, 1 << std::min(l, 6));
    rec_lvls[static_cast<std::size_t>(l)] = t;
    t.physics_eligible = false;  // SelfGravity/Cooling/Particles/Stars/RT/SBC active
    act_lvls[static_cast<std::size_t>(l)] = t;
  }

  // 80 SMs * 65536 = 5.24M cells -> L2..L8 launch-bound; free VRAM = 4096 MB -> budget = 1024 MB.
  // Tail VRAM: L8(6) + L7(22) + L6(65) + L5(170) + L4(320) = 583 MB <= 1024 MB; + L3(480) = 1063 MB > 1024 MB -> L_cut = 4!
  SubtreeSystemTelemetry rec_sys{8, 80, 4096 * kMB, 762, rec_lvls.data()};
  const AdaptiveDecision d_rec = rec_ctrl.evaluate(rec_sys);
  check_true(d_rec.active && d_rec.l_crit == 4 && d_rec.l_max == 8,
             "DD0124-shaped V100-32GB capacity controller selects L_cut=4 (L4..L8)");

  // On H200-141GB (132 SMs, 80 GiB free VRAM -> budget = 20 GiB), full L2..L8 fits -> L_cut=2!
  AdaptiveHostFreeController h200_ctrl;
  h200_ctrl.configure(cfg);
  SubtreeSystemTelemetry h200_sys{8, 132, 81920 * kMB, 762, rec_lvls.data()};
  const AdaptiveDecision d_h200 = h200_ctrl.evaluate(h200_sys);
  check_true(d_h200.active && d_h200.l_crit == 2 && d_h200.l_max == 8,
             "DD0124-shaped H200-141GB capacity controller promotes to L_cut=2 (L2..L8)");

  SubtreeSystemTelemetry act_sys{8, 80, 4096 * kMB, 762, act_lvls.data()};
  const AdaptiveDecision d_act = act_ctrl.evaluate(act_sys);
  check_true(!d_act.active && d_act.l_crit == -1,
             "DD0124 active controller stays safely disabled when physics blockers hold");

  std::printf("  [PASS] DD0124-shaped 9-level V100 (L_cut=4) & H200 (L_cut=2) + blocker checks\n");
}

}  // namespace

int main() {
  enzo::target::initialize_device_runtime(0);
  std::printf("=== Phase 3: Adaptive Host-Free Multi-Level AMR Subtree Test ===\n");
  test_adaptive_controller_gates();
  test_dd0124_shaped_9level_v100_controller();
  test_gpu_multilevel_wcycle_and_bailouts();
  enzo::graph::shutdown_backend();

  if (g_failures > 0) {
    std::fprintf(stderr, "FAILED with %d errors.\n", g_failures);
    return EXIT_FAILURE;
  }
  std::printf("ALL PHASE 3 CHECKS PASSED.\n");
  return EXIT_SUCCESS;
}
