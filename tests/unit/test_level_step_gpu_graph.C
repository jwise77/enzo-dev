/***********************************************************************
/
/  UNIT TEST: PHASE 2 DEVICE COSMOLOGY, CFL, CLOCK, & LEVEL STEP GRAPH
/
/  PURPOSE:
/    Verifies Phase 2 deliverables on CPU and live GPU (Intel Iris Xe /
/    NVIDIA CUDA):
/      1. CosmologyDevice.h Simpson table + Peebles Friedmann a(t)/da/dt
/         + CosmologyGetUnits + expansion dt parity across z = 99..0.
/      2. Full single-level subcycle GPU graph (`CFL -> DeviceClock &
/         Cosmology -> CopyOld -> Accel -> 3-axis PPM -> Comoving ->
/         AdvanceClock`) executing multiple consecutive subcycles with
/         zero host CFL/clock/dt uploads, including SetLevelTimeStep's
/         1.05x snap to `dt_parent`.
/      3. Conservative 3D fine-to-coarse UFG restriction (`L+1 -> L`)
/         preserving exact mass & momentum integrals.
/
************************************************************************/

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <vector>

#include "CosmologyDevice.h"
#include "EnzoBatchExec.h"
#include "EnzoDevicePool.h"
#include "EnzoDeviceStaging.h"
#include "EnzoTarget.h"
#include "graph/DeviceSubtreeState.h"
#include "graph/GpuGraphBackend.h"
#include "graph/LevelStepGraphBuilder.h"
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

// Builds a standard Planck-like LCDM Simpson cosmology table matching CosmologyTable.C.
void build_test_cosmo_table(std::vector<Coord> &loga, std::vector<Coord> &logt,
                            enzo::cosmo::CosmologyDeviceTable &tbl) {
  constexpr int kBins = 1000;
  loga.resize(kBins);
  logt.resize(kBins);
  tbl.num_bins = kBins;
  tbl.comoving_coordinates = 1;
  tbl.loga_initial = Coord(-6.0);
  tbl.loga_final = Coord(0.0);
  tbl.omega_matter = Real(0.3);
  tbl.omega_lambda = Real(0.7);
  tbl.omega_radiation = Real(0.0);
  tbl.hubble_now = Real(0.7);
  tbl.initial_redshift = Real(99.0);
  tbl.box_size = Real(1.0);
  tbl.max_expansion_rate = Real(0.015);

  auto ageint = [&](double a) {
    const double a2 = a * a;
    const double oc = 1.0 - 0.3 - 0.7;
    return std::pow(0.3 / a + 0.7 * a2 + oc, -0.5);
  };
  const double dloga = (0.0 - (-6.0)) / (kBins - 1);
  double a1 = std::pow(10.0, -6.0 - dloga);
  double f1 = ageint(a1);
  double acc = 0.0;
  for (int i = 0; i < kBins; ++i) {
    const double la = -6.0 + i * dloga;
    loga[static_cast<std::size_t>(i)] = static_cast<Coord>(la);
    const double a2 = std::pow(10.0, la);
    const double a12 = 0.5 * (a1 + a2);
    const double f2 = ageint(a2);
    const double f12 = ageint(a12);
    acc += ((a2 - a1) / 6.0) * (f1 + 4.0 * f12 + f2);
    logt[static_cast<std::size_t>(i)] = static_cast<Coord>(std::log10(acc));
    a1 = a2;
    f1 = f2;
  }
  tbl.d_loga = loga.data();
  tbl.d_logt = logt.data();
}

void test_cosmology_device_host_parity() {
  std::vector<Coord> loga, logt;
  enzo::cosmo::CosmologyDeviceTable tbl{};
  build_test_cosmo_table(loga, logt, tbl);

  // At z = z_init = 99, a_phys = 0.01 -> a_code = 1.0!
  // Find t_code corresponding to a_phys = 0.01 (loga = -2.0).
  const double dloga = 6.0 / 999.0;
  const int idx_z99 = static_cast<int>((-2.0 - (-6.0)) / dloga);
  const double t_h0_z99 =
      std::pow(10.0, static_cast<double>(logt[static_cast<std::size_t>(idx_z99)]));
  const double time_units = 2.52e17 / std::sqrt(0.3) / 0.7 / std::pow(100.0, 1.5);
  const Coord t_code_z99 = static_cast<Coord>(t_h0_z99 / (time_units * (0.7 * 3.24e-18)));

  Coord a_c = Coord(0), dadt_c = Coord(0);
  check_true(enzo::cosmo::cosmo_compute_expansion_factor(tbl, t_code_z99, a_c, dadt_c),
             "cosmo_compute_expansion_factor succeeded at z=99");
  check_close(static_cast<double>(a_c), 1.0, 2e-2, 2e-2, "a_code(z_init) ~ 1.0");
  check_true(dadt_c > Coord(0), "dadt > 0 at z=99");

  Real dt_exp = Real(0);
  check_true(enzo::cosmo::cosmo_compute_expansion_dt(tbl, t_code_z99, dt_exp),
             "cosmo_compute_expansion_dt succeeded");
  check_close(static_cast<double>(dt_exp),
              0.015 * static_cast<double>(a_c) / static_cast<double>(dadt_c), 1e-6, 1e-5,
              "dt_exp = MaxExpansionRate * a / dadt");

  enzo::cosmo::CosmologyUnitsOut u{};
  check_true(enzo::cosmo::cosmo_compute_units(tbl, t_code_z99, u), "cosmo_compute_units succeeded");
  check_true(u.density_units > Real(0) && u.length_units > Real(0) && u.time_units > Real(0),
             "CGS units positive");
}

void test_live_level_step_and_ufg_graph() {
  enzo::graph::set_runtime_enabled(1);
  auto *be = enzo::graph::active_backend();
  if (be == nullptr || !be->is_available()) {
    std::printf("SKIP live GPU LevelStepGraph test (no active GPU graph backend in this run)\n");
    return;
  }
  std::printf("Running live Phase 2 LevelStepGraph & UFG test on backend: %s\n", be->name());

  enzo::graph::LevelStepGraphBuilder builder;
  check_true(builder.init(be, true), "LevelStepGraphBuilder::init succeeded");

  // Build cosmology table on GPU.
  std::vector<Coord> h_loga, h_logt;
  enzo::cosmo::CosmologyDeviceTable h_cosmo{};
  build_test_cosmo_table(h_loga, h_logt, h_cosmo);

  constexpr int kN = 10;  // 10^3 grid with 3 ghost cells -> 4^3 active cells
  constexpr int kSz = kN * kN * kN;
  constexpr int kNf = 6;  // dens, te, ge, vx, vy, vz
  const std::size_t stride = enzo::target::align_up_elements(kSz, sizeof(Real));
  const std::size_t b_bytes = static_cast<std::size_t>(kNf) * stride * sizeof(Real);
  const std::size_t a_bytes = 3u * stride * sizeof(Real);
  const std::size_t p_bytes =
      enzo::target::align_up_bytes(static_cast<std::size_t>(kSz) * sizeof(Real));

  std::vector<Real> h_baryon(static_cast<std::size_t>(kNf) * stride, Real(0.0));
  std::vector<Real> h_pot(kSz, Real(0.0));
  const Real gamma = Real(5.0 / 3.0);
  for (int k = 0; k < kN; ++k) {
    for (int j = 0; j < kN; ++j) {
      for (int i = 0; i < kN; ++i) {
        const std::size_t c = enzo::ppm::cell_index_3d(i, j, k, kN, kN);
        const Real rho = (i < kN / 2) ? Real(1.5) : Real(0.8);
        const Real pres = (i < kN / 2) ? Real(1.2) : Real(0.5);
        const Real vx = Real(0.4);
        const Real vy = Real(-0.2);
        const Real vz = Real(0.1);
        const Real ge = pres / ((gamma - Real(1.0)) * rho);
        const Real te = ge + Real(0.5) * (vx * vx + vy * vy + vz * vz);
        h_baryon[0 * stride + c] = rho;
        h_baryon[1 * stride + c] = te;
        h_baryon[2 * stride + c] = ge;
        h_baryon[3 * stride + c] = vx;
        h_baryon[4 * stride + c] = vy;
        h_baryon[5 * stride + c] = vz;
        // Linear potential phi = 0.2*x -> exact -grad(phi)_x = -0.2!
        h_pot[c] = Real(0.2) * static_cast<Real>(i) * Real(0.1);
      }
    }
  }

  Real *d_baryon = static_cast<Real *>(enzo::device_pool::alloc_device_slab(b_bytes));
  Real *d_old = static_cast<Real *>(enzo::device_pool::alloc_device_slab(b_bytes));
  Real *d_accel = static_cast<Real *>(enzo::device_pool::alloc_device_slab(a_bytes));
  Real *d_pot = static_cast<Real *>(enzo::device_pool::alloc_device_slab(p_bytes));
  Real *d_coarse = static_cast<Real *>(enzo::device_pool::alloc_device_slab(b_bytes));
  const std::size_t ws_bytes =
      enzo::ppm::kWsTotalFields * static_cast<std::size_t>(kSz) * sizeof(Real);
  Real *d_ws = static_cast<Real *>(enzo::device_pool::alloc_device_slab(ws_bytes));

  enzo::device_pool::memcpy_h2d(d_baryon, h_baryon.data(), b_bytes, 0,
                                enzo::target::FieldGroupIndex::kBaryons);
  enzo::device_pool::memcpy_h2d(d_pot, h_pot.data(), static_cast<std::size_t>(kSz) * sizeof(Real),
                                0, enzo::target::FieldGroupIndex::kPotential);

  // Stage metadata + DeviceSubtreeState + cosmology table into one StagingPack.
  constexpr int kLevel = 2;
  enzo::graph::DeviceSubtreeState h_state{};
  h_state.l_crit = kLevel;
  h_state.l_max = kLevel;
  h_state.cur_level = kLevel;
  h_state.courant_safety = Real(0.3);
  h_state.gamma = gamma;
  h_state.dual_energy = 1;
  // Choose t_now around z~10 (early matter era, well inside cosmology table).
  h_state.time[kLevel] = Coord(10.0);
  h_state.old_time[kLevel] = Coord(10.0);
  h_state.a_cur[kLevel] = Coord(1.0);
  // Set dt_parent = 0.045 so CFL dt (~0.017) takes 3 subcycles with 1.05x snap on step 3!
  h_state.dt_parent[kLevel] = Coord(0.045);
  h_state.dt_so_far[kLevel] = Coord(0.0);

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
    h_lg.dx[d] = Real(0.1);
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

  enzo::ppm::PpmSweepParams h_bsp{};
  h_bsp.gamma = gamma;
  h_bsp.dual_energy = 1;
  h_bsp.gravity_on = 1;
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
  h_ppm_gd.gravity_on = 1;
  h_ppm_gd.fb = h_lg.fb;
  h_ppm_gd.eos_p = h_lg.eos_p;
  std::vector<Real> h_cw(3 * kN, Real(0.1));
  for (int d = 0; d < 3; ++d) {
    h_ppm_gd.dims[d] = kN;
    h_ppm_gd.start[d] = 3;
    h_ppm_gd.end[d] = 6;
    h_ppm_gd.active[d] = 4;
    h_ppm_gd.uniform_dx[d] = 1;
    h_ppm_gd.cw_offset[d] = static_cast<std::size_t>(d * kN);
  }
  const std::vector<std::size_t> h_offs = {0, kSz};

  // Build PPM tile offsets for ixyz = 0.
  std::vector<std::int32_t> h_pad1[3], h_if128[3], h_s5[3], h_s6[3];
  for (int step = 0; step < 3; ++step) {
    const int dir = step;
    auto mk = [&](int lo, int hi, int tile) {
      const auto b = enzo::ppm::ppm_sweep_subbox(h_ppm_gd, dir, -1, -1, lo, hi);
      const std::int32_t n = b.sz[0] * b.sz[1] * b.sz[2];
      return std::vector<std::int32_t>{0, (n + tile - 1) / tile};
    };
    h_pad1[step] = mk(-1, 1, 256);
    h_if128[step] = mk(0, 1, 128);
    h_s5[step] = mk(-3, 3, 128);
    h_s6[step] = mk(-3, 3, 256);
  }

  // UFG restriction overlap: restrict active 4x4x4 fine block [3..6]^3 with refine=2 into coarse [1..2]^3.
  enzo::graph::UfgRestrictOverlapDesc h_ufg{};
  h_ufg.fine_baryon = d_baryon;
  h_ufg.coarse_baryon = d_coarse;
  h_ufg.fine_stride = stride;
  h_ufg.coarse_stride = stride;
  for (int d = 0; d < 3; ++d) {
    h_ufg.fine_dims[d] = kN;
    h_ufg.coarse_dims[d] = kN;
    h_ufg.coarse_start[d] = 1;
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

  enzo::staging::StagingPack pack;
  const auto sl_state = pack.reserve<enzo::graph::DeviceSubtreeState>(1);
  const auto sl_loga = pack.reserve(h_loga);
  const auto sl_logt = pack.reserve(h_logt);
  const auto sl_cosmo = pack.reserve<enzo::cosmo::CosmologyDeviceTable>(1);
  const auto sl_lg = pack.reserve<enzo::graph::LevelGridDeviceDesc>(1);
  const auto sl_wg = pack.reserve<Real>(256);
  const auto sl_gdt = pack.reserve<Real>(1);
  const auto sl_pgd = pack.reserve<enzo::ppm::PpmGridDesc>(1);
  const auto sl_offs = pack.reserve(h_offs);
  const auto sl_cw = pack.reserve(h_cw);
  const auto sl_bsp = pack.reserve<enzo::ppm::PpmSweepParams>(1);
  const auto sl_ufg = pack.reserve<enzo::graph::UfgRestrictOverlapDesc>(1);
  enzo::staging::Slice<std::int32_t> sl_pad1[3], sl_if128[3], sl_s5[3], sl_s6[3];
  for (int s = 0; s < 3; ++s) {
    sl_pad1[s] = pack.reserve(h_pad1[s]);
    sl_if128[s] = pack.reserve(h_if128[s]);
    sl_s5[s] = pack.reserve(h_s5[s]);
    sl_s6[s] = pack.reserve(h_s6[s]);
  }
  pack.allocate();
  h_cosmo.d_loga = pack.device_ptr(sl_loga);
  h_cosmo.d_logt = pack.device_ptr(sl_logt);
  pack.copy_in_scalar(sl_state, h_state);
  pack.copy_in(sl_loga, h_loga);
  pack.copy_in(sl_logt, h_logt);
  pack.copy_in_scalar(sl_cosmo, h_cosmo);
  pack.copy_in_scalar(sl_lg, h_lg);
  pack.zero_in(sl_wg);
  pack.zero_in(sl_gdt);
  pack.copy_in_scalar(sl_pgd, h_ppm_gd);
  pack.copy_in(sl_offs, h_offs);
  pack.copy_in(sl_cw, h_cw);
  pack.copy_in_scalar(sl_bsp, h_bsp);
  pack.copy_in_scalar(sl_ufg, h_ufg);
  for (int s = 0; s < 3; ++s) {
    pack.copy_in(sl_pad1[s], h_pad1[s]);
    pack.copy_in(sl_if128[s], h_if128[s]);
    pack.copy_in(sl_s5[s], h_s5[s]);
    pack.copy_in(sl_s6[s], h_s6[s]);
  }
  pack.upload(0, enzo::target::FieldGroupIndex::kCount);

  enzo::graph::LevelStepGraphInputs gin{};
  gin.level = kLevel;
  gin.d_state = pack.device_ptr(sl_state);
  gin.d_cosmo = pack.device_ptr(sl_cosmo);
  gin.d_grids = pack.device_ptr(sl_lg);
  gin.ng = 1;
  gin.d_wg_scr = pack.device_ptr(sl_wg);
  gin.d_grid_dt = pack.device_ptr(sl_gdt);
  gin.enable_copy_old = true;
  gin.enable_accel = true;
  gin.enable_comoving = true;
  gin.ppm.enabled = true;
  gin.ppm.base_sp = h_bsp;
  gin.ppm.d_descs = pack.device_ptr(sl_pgd);
  gin.ppm.d_offs = pack.device_ptr(sl_offs);
  gin.ppm.d_cw = pack.device_ptr(sl_cw);
  gin.ppm.d_ws = d_ws;
  gin.ppm.d_base_sp = pack.device_ptr(sl_bsp);
  gin.ppm.ng = 1;
  gin.ppm.total_cells = kSz;
  gin.ppm.max_rank = 3;
  gin.ppm.ixyz = 0;
  for (int s = 0; s < 3; ++s) {
    gin.ppm.d_pad1_256[s] = pack.device_ptr(sl_pad1[s]);
    gin.ppm.n_pad1_256[s] = h_pad1[s].back();
    gin.ppm.d_iface_128[s] = pack.device_ptr(sl_if128[s]);
    gin.ppm.n_iface_128[s] = h_if128[s].back();
    gin.ppm.d_s5_128[s] = pack.device_ptr(sl_s5[s]);
    gin.ppm.n_s5_128[s] = h_s5[s].back();
    gin.ppm.d_s6_256[s] = pack.device_ptr(sl_s6[s]);
    gin.ppm.n_s6_256[s] = h_s6[s].back();
  }
  gin.d_ufg_ovs = pack.device_ptr(sl_ufg);
  gin.n_ufg_ov = 1;

  // Build and instantiate LevelStepGraph and LevelUfgGraph once.
  enzo::graph::GraphHandle g_step{};
  enzo::graph::GraphExecHandle e_step{};
  enzo::graph::NodeHandle tail{};
  check_true(be->create_graph(g_step), "create LevelStepGraph");
  check_true(builder.append_level_step_nodes(g_step, gin, tail),
             "append_level_step_nodes succeeded");
  check_true(be->instantiate(g_step, e_step), "instantiate LevelStepGraph");
  be->destroy_graph(g_step);

  enzo::graph::GraphHandle g_ufg{};
  enzo::graph::GraphExecHandle e_ufg{};
  enzo::graph::NodeHandle ufg_tail{};
  check_true(be->create_graph(g_ufg), "create LevelUfgGraph");
  check_true(builder.append_level_ufg_nodes(g_ufg, gin, ufg_tail),
             "append_level_ufg_nodes succeeded");
  check_true(be->instantiate(g_ufg, e_ufg), "instantiate LevelUfgGraph");
  be->destroy_graph(g_ufg);

  // Replay LevelStepGraph until dt_so_far reaches dt_parent (zero H2D between subcycles!).
  int n_steps = 0;
  enzo::graph::DeviceSubtreeState cur{};
  for (int iter = 0; iter < 10; ++iter) {
    check_true(be->launch(e_step) && be->sync(), "launch+sync LevelStepGraph");
    ++n_steps;
    cur = pack.download_scalar(sl_state, 0, enzo::target::FieldGroupIndex::kCount);
    if (cur.dt_so_far[kLevel] >= cur.dt_parent[kLevel]) {
      break;
    }
  }
  std::printf("  Completed %d GPU subcycles: time=%.6f (expected 10.045), a_cur=%.6f, err=%d\n",
              n_steps, static_cast<double>(cur.time[kLevel]),
              static_cast<double>(cur.a_cur[kLevel]), cur.ppm_err);
  check_true(n_steps >= 2 && n_steps <= 4, "took 2..4 CFL subcycles to span dt_parent");
  check_close(static_cast<double>(cur.time[kLevel]), 10.045, 1e-5, 1e-5,
              "time snapped cleanly to t0 + dt_parent");
  check_true(cur.level_cycle_count[kLevel] == n_steps && cur.subcycle_counter == n_steps,
             "cycle and subcycle counters incremented on device");
  check_true(cur.bailout_mask == enzo::graph::kBailoutNone && cur.ppm_err == 0,
             "zero numeric bailouts or PPM errors");

  // Verify computed acceleration -grad(phi) == (-0.2, 0, 0) on interior cells.
  std::vector<Real> h_acc_out(3u * stride, Real(0.0));
  enzo::device_pool::memcpy_d2h(h_acc_out.data(), d_accel, a_bytes, 0,
                                enzo::target::FieldGroupIndex::kAccel);
  const std::size_t mid = enzo::ppm::cell_index_3d(5, 5, 5, kN, kN);
  check_close(static_cast<double>(h_acc_out[0 * stride + mid]), -0.2, 1e-4, 1e-4,
              "device accel_x = -dphi/dx = -0.2");
  check_close(static_cast<double>(h_acc_out[1 * stride + mid]), 0.0, 1e-4, 1e-4,
              "device accel_y = 0");

  // Run LevelUfgGraph and verify exact mass conservation of 4x4x4 fine -> 2x2x2 coarse restriction.
  check_true(be->launch(e_ufg) && be->sync(), "launch+sync LevelUfgGraph");
  cur = pack.download_scalar(sl_state, 0, enzo::target::FieldGroupIndex::kCount);
  check_true(cur.steps_since_rebuild[kLevel] == 1, "UFG incremented steps_since_rebuild on device");

  std::vector<Real> h_fine_out(static_cast<std::size_t>(kNf) * stride, Real(0.0));
  std::vector<Real> h_coarse_out(static_cast<std::size_t>(kNf) * stride, Real(0.0));
  enzo::device_pool::memcpy_d2h(h_fine_out.data(), d_baryon, b_bytes, 0,
                                enzo::target::FieldGroupIndex::kBaryons);
  enzo::device_pool::memcpy_d2h(h_coarse_out.data(), d_coarse, b_bytes, 0,
                                enzo::target::FieldGroupIndex::kBaryons);
  double fine_mass = 0.0;
  double fine_px = 0.0;
  for (int k = 3; k <= 6; ++k) {
    for (int j = 3; j <= 6; ++j) {
      for (int i = 3; i <= 6; ++i) {
        const std::size_t c = enzo::ppm::cell_index_3d(i, j, k, kN, kN);
        const double d = static_cast<double>(h_fine_out[0 * stride + c]);
        fine_mass += d;
        fine_px += d * static_cast<double>(h_fine_out[3 * stride + c]);
      }
    }
  }
  double coarse_mass = 0.0;
  double coarse_px = 0.0;
  for (int k = 1; k <= 2; ++k) {
    for (int j = 1; j <= 2; ++j) {
      for (int i = 1; i <= 2; ++i) {
        const std::size_t c = enzo::ppm::cell_index_3d(i, j, k, kN, kN);
        const double d = static_cast<double>(h_coarse_out[0 * stride + c]);
        coarse_mass += 8.0 * d;
        coarse_px += 8.0 * d * static_cast<double>(h_coarse_out[3 * stride + c]);
      }
    }
  }
  check_close(coarse_mass, fine_mass, 1e-4, 1e-5, "UFG restriction conserves total mass exactly");
  check_close(coarse_px, fine_px, 1e-4, 1e-5, "UFG restriction conserves x-momentum exactly");

  // C6.4 regression: LevelStepGraphBuilder must return false (never silently skip hydro)
  // when in.ppm.enabled is true and the builder was initialized without PPM kernels.
  {
    enzo::graph::LevelStepGraphBuilder no_ppm_builder;
    check_true(no_ppm_builder.init(be, /*load_ppm_module=*/false),
               "LevelStepGraphBuilder::init(load_ppm_module=false) succeeded");
    enzo::graph::GraphHandle g_fail{};
    check_true(be->create_graph(g_fail), "create_graph for no-ppm check");
    enzo::graph::NodeHandle t_fail{};
    check_true(!no_ppm_builder.append_level_step_nodes(g_fail, gin, t_fail),
               "append_level_step_nodes returns false when ppm.enabled && !ppm_loaded");
    be->destroy_graph(g_fail);
    no_ppm_builder.shutdown();
  }

  // C6.2 regression: numeric bailout in clock_update (dt_parent <= 0) must NOT advance
  // time[kLevel] or overwrite OldBaryonField / BaryonField on subsequent chained nodes.
  {
    std::vector<Real> h_old_sentinel(static_cast<std::size_t>(kNf) * stride, Real(-777.0));
    enzo::device_pool::memcpy_h2d(d_old, h_old_sentinel.data(), b_bytes, 0,
                                  enzo::target::FieldGroupIndex::kBaryons);
    enzo::graph::DeviceSubtreeState bad_st = cur;
    bad_st.bailout_mask = enzo::graph::kBailoutNone;
    bad_st.dt_so_far[kLevel] = Coord(0.0);
    bad_st.dt_parent[kLevel] = Coord(0.0);  // Triggers kBailoutNumeric in clock_update
    const Coord t_before = bad_st.time[kLevel];
    const int cyc_before = bad_st.level_cycle_count[kLevel];
    pack.copy_in_scalar(sl_state, bad_st);
    pack.upload_slice(sl_state, 0, enzo::target::FieldGroupIndex::kCount);
    check_true(be->launch(e_step) && be->sync(), "launch+sync numeric-bailout guard test");
    const auto after_bad = pack.download_scalar(sl_state, 0, enzo::target::FieldGroupIndex::kCount);
    check_true((after_bad.bailout_mask & enzo::graph::kBailoutNumeric) != 0u,
               "dt_parent=0 sets kBailoutNumeric");
    check_close(static_cast<double>(after_bad.time[kLevel]), static_cast<double>(t_before), 1e-12,
                1e-12, "kBailoutNumeric does not advance time[level]");
    check_true(after_bad.level_cycle_count[kLevel] == cyc_before,
               "kBailoutNumeric does not increment level_cycle_count");
    std::vector<Real> h_old_after(static_cast<std::size_t>(kNf) * stride, Real(0.0));
    enzo::device_pool::memcpy_d2h(h_old_after.data(), d_old, b_bytes, 0,
                                  enzo::target::FieldGroupIndex::kBaryons);
    check_close(static_cast<double>(h_old_after[0 * stride + mid]), -777.0, 1e-6, 1e-6,
                "kBailoutNumeric leaves OldBaryonField untouched");
    std::vector<Real> h_bar_after(static_cast<std::size_t>(kNf) * stride, Real(0.0));
    enzo::device_pool::memcpy_d2h(h_bar_after.data(), d_baryon, b_bytes, 0,
                                  enzo::target::FieldGroupIndex::kBaryons);
    check_close(static_cast<double>(h_bar_after[0 * stride + mid]),
                static_cast<double>(h_fine_out[0 * stride + mid]), 1e-6, 1e-6,
                "kBailoutNumeric leaves BaryonField untouched");
  }

  // C6.3 regression: comoving expansion for Gamma = 1.4 != 5/3 must apply exact pressure-work term.
  {
    const Real gamma14 = Real(1.4);
    const Real rho0 = Real(2.0);
    const Real p0 = Real(1.0);
    const Real vx0 = Real(0.5);
    const Real ge0 = p0 / ((gamma14 - Real(1.0)) * rho0);
    const Real te0 = ge0 + Real(0.5) * vx0 * vx0;
    std::vector<Real> h_g14(static_cast<std::size_t>(kNf) * stride, Real(0.0));
    for (int c = 0; c < kSz; ++c) {
      h_g14[0 * stride + static_cast<std::size_t>(c)] = rho0;
      h_g14[1 * stride + static_cast<std::size_t>(c)] = te0;
      h_g14[2 * stride + static_cast<std::size_t>(c)] = ge0;
      h_g14[3 * stride + static_cast<std::size_t>(c)] = vx0;
    }
    enzo::device_pool::memcpy_h2d(d_baryon, h_g14.data(), b_bytes, 0,
                                  enzo::target::FieldGroupIndex::kBaryons);
    enzo::device_pool::memcpy_h2d(d_old, h_g14.data(), b_bytes, 0,
                                  enzo::target::FieldGroupIndex::kBaryons);
    enzo::graph::LevelGridDeviceDesc h_lg14 = h_lg;
    h_lg14.eos_p.gamma = gamma14;
    pack.copy_in_scalar(sl_lg, h_lg14);
    pack.upload_slice(sl_lg, 0, enzo::target::FieldGroupIndex::kCount);

    enzo::graph::DeviceSubtreeState st14{};
    st14.l_crit = kLevel;
    st14.l_max = kLevel;
    st14.cur_level = kLevel;
    st14.courant_safety = Real(0.3);
    st14.gamma = gamma14;
    st14.dual_energy = 1;
    st14.time[kLevel] = Coord(10.0);
    st14.old_time[kLevel] = Coord(10.0);
    st14.a_cur[kLevel] = Coord(1.0);
    st14.dt_parent[kLevel] = Coord(0.01);
    st14.dt_so_far[kLevel] = Coord(0.0);
    pack.copy_in_scalar(sl_state, st14);
    pack.upload_slice(sl_state, 0, enzo::target::FieldGroupIndex::kCount);

    enzo::graph::LevelStepGraphInputs lin_comov = gin;
    lin_comov.enable_copy_old = true;
    lin_comov.enable_accel = false;
    lin_comov.enable_comoving = true;
    lin_comov.ppm.enabled = false;
    enzo::graph::GraphHandle g_comov{};
    enzo::graph::GraphExecHandle e_comov{};
    enzo::graph::NodeHandle t_comov{};
    check_true(be->create_graph(g_comov), "create_graph for gamma=1.4 comoving test");
    check_true(builder.append_level_step_nodes(g_comov, lin_comov, t_comov),
               "append_level_step_nodes for gamma=1.4 comoving test");
    check_true(be->instantiate(g_comov, e_comov), "instantiate gamma=1.4 comoving graph");
    be->destroy_graph(g_comov);
    check_true(be->launch(e_comov) && be->sync(), "launch+sync gamma=1.4 comoving graph");
    const auto st14_out = pack.download_scalar(sl_state, 0, enzo::target::FieldGroupIndex::kCount);
    std::vector<Real> h_g14_out(static_cast<std::size_t>(kNf) * stride, Real(0.0));
    enzo::device_pool::memcpy_d2h(h_g14_out.data(), d_baryon, b_bytes, 0,
                                  enzo::target::FieldGroupIndex::kBaryons);
    const Real coef_full = static_cast<Real>(st14_out.dt[kLevel] * st14_out.dadt_half[kLevel] /
                                             st14_out.a_half[kLevel]);
    const Real efac = (Real(1.0) - coef_full) / (Real(1.0) + coef_full);
    const Real gterm = Real(3.0) - Real(2.0) / (gamma14 - Real(1.0));  // = -2.0 for gamma=1.4
    const Real exp_te =
        enzo::max(te0 * efac - coef_full * gterm * p0 / rho0, Real(0.5) * te0 * efac);
    const Real exp_ge = ge0 * efac;
    check_close(static_cast<double>(h_g14_out[1 * stride + mid]), static_cast<double>(exp_te), 1e-6,
                1e-5, "gamma=1.4 comoving TE matches exact pressure-work formula");
    check_close(static_cast<double>(h_g14_out[2 * stride + mid]), static_cast<double>(exp_ge), 1e-6,
                1e-5, "gamma=1.4 comoving GE matches exact efac scaling");
    be->destroy_exec(e_comov);
  }

  be->destroy_exec(e_step);
  be->destroy_exec(e_ufg);
  builder.shutdown();
  enzo::device_pool::free_device_slab(d_baryon, b_bytes);
  enzo::device_pool::free_device_slab(d_old, b_bytes);
  enzo::device_pool::free_device_slab(d_accel, a_bytes);
  enzo::device_pool::free_device_slab(d_pot, p_bytes);
  enzo::device_pool::free_device_slab(d_coarse, b_bytes);
  enzo::device_pool::free_device_slab(d_ws, ws_bytes);
}

}  // namespace

int main() {
  enzo::target::initialize_device_runtime(0);
  test_cosmology_device_host_parity();
  test_live_level_step_and_ufg_graph();
  enzo::graph::shutdown_backend();
  if (g_failures > 0) {
    std::fprintf(stderr, "test_level_step_gpu_graph: %d failure(s)\n", g_failures);
    return 1;
  }
  std::printf("PASS: test_level_step_gpu_graph\n");
  return 0;
}
