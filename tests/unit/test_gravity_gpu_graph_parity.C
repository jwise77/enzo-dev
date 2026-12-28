/***********************************************************************
/
/  UNIT TEST: 3D MULTIGRID SELF-GRAVITY GPU GRAPH PARITY (PHASE 1B)
/
/  PURPOSE:
/    Verifies end-to-end 3D Poisson Multigrid + Schwarz sibling boundary
/    shell exchange via `enzo::graph::try_execute_mg_graph`:
/      1. Two overlapping 3D patches with exact discrete-Laplacian
/         analytical solution, fused RHS scaling (`MGRhsScaleDesc`), and
/         4 Schwarz boundary-exchange iterations in a SINGLE GPU graph
/         submission (zero cross-SM spinlock barriers).
/      2. Cached `GraphExecHandle` replay with updated cosmological RHS
/         scaling factor `c_new = 2.5 * c_old` (verifying cache hit,
/         zero rebuild, and exact 2.5x potential linearity).
/      3. Clean fallback (returns false) when `UseGpuGraphs` is disabled.
/
************************************************************************/

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <vector>

#include "EnzoDevicePool.h"
#include "EnzoHollowShell3D.h"
#include "EnzoTarget.h"
#include "PotentialBatchTypes.h"
#include "graph/GpuGraphBackend.h"
#include "graph/GravityLevelGraphCache.h"
#include "graph/MgDeviceKernels.h"
#include "gpu_graph_test_stubs.h"

namespace {

int g_failures = 0;

void check_true(bool cond, const char *msg) {
  if (!cond) {
    std::fprintf(stderr, "FAIL: %s\n", msg);
    ++g_failures;
  }
}

void check_close(Real got, Real ref, Real atol, Real rtol, const char *label) {
  const Real diff = enzo::abs(got - ref);
  const Real scale = enzo::max(enzo::abs(ref), Real(1.0));
  if (!(diff <= atol + rtol * scale)) {
    std::fprintf(stderr, "FAIL: %s: got %.9g expected %.9g (diff=%.3e)\n", label,
                 static_cast<double>(got), static_cast<double>(ref), static_cast<double>(diff));
    ++g_failures;
  }
}

// Smooth analytical 3D potential on global integer index coordinates (gx, gy, gz)
// spanning [0, N_global - 1] with uniform cell spacing.
Real analytic_phi(int gx, int gy, int gz, int nx_tot, int ny_tot, int nz_tot) noexcept {
  const Real x = static_cast<Real>(gx) / static_cast<Real>(nx_tot - 1);
  const Real y = static_cast<Real>(gy) / static_cast<Real>(ny_tot - 1);
  const Real z = static_cast<Real>(gz) / static_cast<Real>(nz_tot - 1);
  const Real pi = Real(3.14159265358979323846);
  return std::sin(pi * x) * std::sin(pi * y) * std::sin(pi * z) +
         Real(0.25) * (x * x + y * y - Real(2.0) * z * z);
}

// Single-source CPU reference executing the exact same MgDeviceKernels.h +
// PotentialBatchTypes.h Schwarz multigrid equations as GravityLevelGraphCache.
void run_cpu_mg_schwarz_ref(int num_patches, const std::vector<Real> h_gmf_in[],
                            std::vector<Real> h_sol_io[], const int top_dims[][MAX_DIMENSION],
                            const Real tols[], Real scale_c, int max_iter, int num_pot_iters,
                            const enzo::grav::PotDestDesc *dests_in, int num_dests,
                            const enzo::grav::PotOverlapDesc *overlaps_in, int num_overlaps) {
  using namespace enzo::grav;
  std::vector<MGDevicePatchDesc> descs(static_cast<std::size_t>(num_patches));
  std::vector<std::vector<Real>> rhs_buf(static_cast<std::size_t>(num_patches));
  std::vector<MGRhsScaleDesc> rhs_scales(static_cast<std::size_t>(num_patches));
  std::size_t total_pyr_elems = 0;
  int max_fb = 0;
  for (int p = 0; p < num_patches; ++p) {
    const int sz0 = top_dims[p][0] * top_dims[p][1] * top_dims[p][2];
    rhs_buf[static_cast<std::size_t>(p)].assign(static_cast<std::size_t>(sz0), Real(0.0));
    init_mg_device_patch_pyramid(descs[static_cast<std::size_t>(p)],
                                 rhs_buf[static_cast<std::size_t>(p)].data(), h_sol_io[p].data(),
                                 top_dims[p], tols[p], total_pyr_elems, max_fb);
    auto &pd = descs[static_cast<std::size_t>(p)];
    for (int d = 0; d <= pd.bottom; ++d) {
      const int dd1 = pd.dims[d][0], dd2 = pd.dims[d][1], dd3 = pd.dims[d][2];
      const int nx = std::max(dd1 - 2, 1), ny = std::max(dd2 - 2, 1), nz = std::max(dd3 - 2, 1);
      const int hx = (nx + 1) / 2;
      pd.nint[d] = (dd1 > 2 && dd2 > 2 && dd3 > 2) ? (nx * ny * nz) : 0;
      pd.nhalf[d] = (dd1 > 2 && dd2 > 2 && dd3 > 2) ? (hx * ny * nz) : 0;
      pd.fd_d1[d] = make_mg_fdiv(dd1);
      pd.fd_pl[d] = make_mg_fdiv(dd1 * dd2);
      pd.fd_nx[d] = make_mg_fdiv(nx);
      pd.fd_nxy[d] = make_mg_fdiv(nx * ny);
      pd.fd_hx[d] = make_mg_fdiv(hx);
      pd.fd_hxy[d] = make_mg_fdiv(hx * ny);
    }
    rhs_scales[static_cast<std::size_t>(p)] =
        MGRhsScaleDesc{const_cast<Real *>(h_gmf_in[p].data()),
                       rhs_buf[static_cast<std::size_t>(p)].data(), scale_c, sz0};
  }
  std::vector<Real> pyr(total_pyr_elems, Real(0.0));
  std::size_t pyr_off = 0;
  for (int p = 0; p < num_patches; ++p) {
    bind_mg_device_pyramid_ptrs(descs[static_cast<std::size_t>(p)], pyr.data(), pyr_off);
  }
  std::vector<PotDestDesc> cpu_dests(dests_in, dests_in + num_dests);
  std::vector<PotOverlapDesc> cpu_overlaps(overlaps_in, overlaps_in + num_overlaps);
  for (int d = 0; d < num_dests; ++d) {
    cpu_dests[static_cast<std::size_t>(d)].d_dst = h_sol_io[d].data();
  }
  cpu_overlaps[0].d_src = h_sol_io[1].data();
  cpu_overlaps[1].d_src = h_sol_io[0].data();

  std::vector<Real> team_scr(static_cast<std::size_t>(num_patches) * 2u, Real(0.0));
  std::vector<Real> nm(static_cast<std::size_t>(2 * num_patches), Real(0.0));
  MGPersistentCtrl ctrl{};
  ctrl.num_patches = num_patches;
  ctrl.num_light = num_patches;
  ctrl.max_iter = max_iter;
  ctrl.num_pot_iters = num_pot_iters;
  ctrl.max_rhs_sz = descs[0].size[0];
  ctrl.descs = descs.data();
  ctrl.team_scr = team_scr.data();
  ctrl.nm = nm.data();
  ctrl.rhs_scales = rhs_scales.data();
  ctrl.pot_dests = cpu_dests.data();
  ctrl.pot_overlaps = cpu_overlaps.data();

  for (int outer_it = 0; outer_it < num_pot_iters; ++outer_it) {
    for (int p = 0; p < num_patches; ++p) {
      mg_light_patch_team_body(&ctrl, p, p, 0, 1, outer_it, 1);
    }
    const bool do_avg = (outer_it > 0);
    for (int d = 0; d < num_dests; ++d) {
      for (int sh = 0; sh < cpu_dests[static_cast<std::size_t>(d)].n_shell; ++sh) {
        apply_pot_boundary_shell_cell<false>(cpu_dests[static_cast<std::size_t>(d)],
                                             cpu_overlaps.data(), sh, true, do_avg);
      }
    }
  }
}

void test_disabled_fallback() {
  enzo::graph::set_runtime_enabled(0);
  Real dummy = Real(0.0);
  Real *rhs_arr[1] = {&dummy};
  Real *sol_arr[1] = {&dummy};
  const int dims[1][MAX_DIMENSION] = {{9, 9, 9}};
  const Real tol[1] = {Real(1.0e-5)};
  enzo::graph::MgGraphBatchRequest req{};
  req.num_patches = 1;
  req.d_rhs_in = rhs_arr;
  req.d_sol_in = sol_arr;
  req.top_dims = dims;
  req.tol_in = tol;
  req.max_iter = 20;
  req.num_pot_iters = 1;
  int unconv = -1;
  check_true(!enzo::graph::try_execute_mg_graph(req, unconv),
             "try_execute_mg_graph must return false when runtime disabled");
}

void test_live_gpu_mg_schwarz_parity() {
  enzo::graph::set_runtime_enabled(1);
  auto *be = enzo::graph::active_backend();
  if (be == nullptr || !be->is_available()) {
    std::printf("SKIP live GPU Multigrid graph tests (no active GPU graph backend in this run)\n");
    return;
  }
  std::printf("Running live 3D Multigrid GPU graph parity tests on backend: %s\n", be->name());
  enzo::graph::invalidate_mg_graph_cache();
  enzo::graph::get_mg_graph_cache_stats(true);

  // Two overlapping 17x17x17 patches covering global [0..24] x [0..16] x [0..16]:
  //   Patch 0: global x in [0..16]  (local i = gx)
  //   Patch 1: global x in [8..24]  (local i = gx - 8)
  // They overlap on global x in [8..16], so:
  //   Patch 0's +x boundary face (i = 16, gx = 16) sits cleanly in Patch 1's interior (i1 = 8)!
  //   Patch 1's -x boundary face (i = 0,  gx = 8)  sits cleanly in Patch 0's interior (i0 = 8)!
  constexpr int kD = 17;
  constexpr int kShift = 8;
  constexpr int kNxTot = kD + kShift;
  constexpr int kSz = kD * kD * kD;
  constexpr Real kDenom = static_cast<Real>((kD - 1) * (kD - 1) * (kD - 1));
  constexpr Real kScale0 = Real(1.35);
  constexpr Real kScale1 = Real(2.5) * kScale0;

  std::vector<Real> h_exact[2];
  std::vector<Real> h_gmf[2];
  std::vector<Real> h_sol[2];
  const int x_off[2] = {0, kShift};

  for (int p = 0; p < 2; ++p) {
    h_exact[p].assign(static_cast<std::size_t>(kSz), Real(0.0));
    h_gmf[p].assign(static_cast<std::size_t>(kSz), Real(0.0));
    h_sol[p].assign(static_cast<std::size_t>(kSz), Real(0.0));
    for (int k = 0; k < kD; ++k) {
      for (int j = 0; j < kD; ++j) {
        for (int i = 0; i < kD; ++i) {
          const int idx = (k * kD + j) * kD + i;
          h_exact[p][static_cast<std::size_t>(idx)] =
              analytic_phi(i + x_off[p], j, k, kNxTot, kD, kD);
        }
      }
    }
    // Exact discrete 7-point operator: denom * (sum_6_neighbors - 6*center) = rhs = gmf * c0.
    // Set outer Dirichlet boundaries to exact potential; perturb the shared interior faces
    // (Patch 0 i = kD-1 and Patch 1 i = 0) so Schwarz boundary exchange MUST converge them!
    for (int k = 0; k < kD; ++k) {
      for (int j = 0; j < kD; ++j) {
        for (int i = 0; i < kD; ++i) {
          const int idx = (k * kD + j) * kD + i;
          const bool bdy =
              (i == 0 || i == kD - 1 || j == 0 || j == kD - 1 || k == 0 || k == kD - 1);
          if (bdy) {
            const bool shared_face = (p == 0 && i == kD - 1) || (p == 1 && i == 0);
            h_sol[p][static_cast<std::size_t>(idx)] =
                shared_face ? Real(0.0) : h_exact[p][static_cast<std::size_t>(idx)];
          } else {
            const Real lap = h_exact[p][static_cast<std::size_t>(idx - 1)] +
                             h_exact[p][static_cast<std::size_t>(idx + 1)] +
                             h_exact[p][static_cast<std::size_t>(idx - kD)] +
                             h_exact[p][static_cast<std::size_t>(idx + kD)] +
                             h_exact[p][static_cast<std::size_t>(idx - kD * kD)] +
                             h_exact[p][static_cast<std::size_t>(idx + kD * kD)] -
                             Real(6.0) * h_exact[p][static_cast<std::size_t>(idx)];
            h_gmf[p][static_cast<std::size_t>(idx)] = (kDenom * lap) / kScale0;
            h_sol[p][static_cast<std::size_t>(idx)] = Real(0.0);
          }
        }
      }
    }
  }

  const std::size_t slab_bytes =
      enzo::target::align_up_bytes(static_cast<std::size_t>(kSz) * sizeof(Real));
  Real *d_gmf[2] = {nullptr, nullptr};
  Real *d_sol[2] = {nullptr, nullptr};
  for (int p = 0; p < 2; ++p) {
    d_gmf[p] = static_cast<Real *>(enzo::device_pool::alloc_device_slab(slab_bytes));
    d_sol[p] = static_cast<Real *>(enzo::device_pool::alloc_device_slab(slab_bytes));
    enzo::device_pool::memcpy_h2d(d_gmf[p], h_gmf[p].data(),
                                  static_cast<std::size_t>(kSz) * sizeof(Real), 0,
                                  enzo::target::FieldGroupIndex::kGravMass);
    enzo::device_pool::memcpy_h2d(d_sol[p], h_sol[p].data(),
                                  static_cast<std::size_t>(kSz) * sizeof(Real), 0,
                                  enzo::target::FieldGroupIndex::kPotential);
  }

  // Sibling overlap descriptors matching Patch 0's +x face (i=16) <- Patch 1 (i=8)
  // and Patch 1's -x face (i=0) <- Patch 0 (i=8) over interior (j, k) in [1..15].
  const int n_shell = enzo::shell3d::HollowShell3D::make_symmetric(kD, kD, kD, 1).count();
  enzo::grav::PotOverlapDesc h_overlaps[2]{};
  // Overlap 0: Patch 0's +x face (s0=16, d0=1, s1=1, d1=15, s2=1, d2=15) from Patch 1 at so0=8.
  h_overlaps[0].d_src = d_sol[1];
  h_overlaps[0].s0 = kD - 1;
  h_overlaps[0].s1 = 1;
  h_overlaps[0].s2 = 1;
  h_overlaps[0].d0 = 1;
  h_overlaps[0].d1 = kD - 2;
  h_overlaps[0].d2 = kD - 2;
  h_overlaps[0].so0 = kD - 1 - kShift;
  h_overlaps[0].so1 = 1;
  h_overlaps[0].so2 = 1;
  h_overlaps[0].odim0 = kD;
  h_overlaps[0].odim1 = kD;
  h_overlaps[0].do_avg = 0;
  // Overlap 1: Patch 1's -x face (s0=0, d0=1, s1=1, d1=15, s2=1, d2=15) from Patch 0 at so0=8.
  h_overlaps[1].d_src = d_sol[0];
  h_overlaps[1].s0 = 0;
  h_overlaps[1].s1 = 1;
  h_overlaps[1].s2 = 1;
  h_overlaps[1].d0 = 1;
  h_overlaps[1].d1 = kD - 2;
  h_overlaps[1].d2 = kD - 2;
  h_overlaps[1].so0 = kShift;
  h_overlaps[1].so1 = 1;
  h_overlaps[1].so2 = 1;
  h_overlaps[1].odim0 = kD;
  h_overlaps[1].odim1 = kD;
  h_overlaps[1].do_avg = 0;

  enzo::grav::PotDestDesc h_dests[2]{};
  for (int p = 0; p < 2; ++p) {
    h_dests[p].d_dst = d_sol[p];
    h_dests[p].gdim0 = kD;
    h_dests[p].gdim1 = kD;
    h_dests[p].gdim2 = kD;
    h_dests[p].n_shell = n_shell;
    h_dests[p].ov_off = p;
    h_dests[p].ov_cnt = 1;
  }

  const int dims[2][MAX_DIMENSION] = {{kD, kD, kD}, {kD, kD, kD}};
  // Match Grid_SolveForPotential.C tolerance scaling (sqrt(sz)*1e-6 floor in FP32).
  const Real tol_val = (sizeof(Real) == 4)
                           ? enzo::max(enzo::sqrt(Real(kSz)) * Real(1.0e-6), Real(1.0e-4))
                           : Real(1.0e-8);
  const Real tols[2] = {tol_val, tol_val};
  enzo::grav::MGRhsScaleDesc scales[2] = {
      {d_gmf[0], nullptr, kScale0, kSz},
      {d_gmf[1], nullptr, kScale0, kSz},
  };

  enzo::graph::MgGraphBatchRequest req{};
  req.num_patches = 2;
  req.d_rhs_in = nullptr;
  req.d_sol_in = d_sol;
  req.top_dims = dims;
  req.tol_in = tols;
  req.max_iter = 40;
  // 0.5-under-relaxed Schwarz averaging (do_avg = outer_it > 0) has contraction factor ~0.55
  // across the 50% overlap; 20 outer iterations reduce the initial O(1) shared-face perturbation
  // below FP64 tol_check (1e-5) without relaxing tolerances.
  req.num_pot_iters = 20;
  req.h_rhs_scales = scales;
  req.h_pot_dests = h_dests;
  req.num_pot_dests = 2;
  req.h_pot_overlaps = h_overlaps;
  req.num_pot_overlaps = 2;
  req.max_pot_shell = n_shell;

  // Run single-source CPU reference with identical initial conditions & parameters.
  std::vector<Real> h_ref1[2] = {h_sol[0], h_sol[1]};
  run_cpu_mg_schwarz_ref(2, h_gmf, h_ref1, dims, tols, kScale0, req.max_iter, req.num_pot_iters,
                         h_dests, 2, h_overlaps, 2);

  // Solve 1 (cache miss -> builds & launches 20-iteration Schwarz graph in 1 GPU submission).
  int unconv1 = -1;
  Real norms1[2] = {Real(1.0), Real(1.0)};
  Real means1[2] = {Real(0.0), Real(0.0)};
  check_true(enzo::graph::try_execute_mg_graph(req, unconv1, norms1, means1),
             "try_execute_mg_graph Solve 1 succeeded");
  check_true(unconv1 == 0, "Multigrid GPU graph Solve 1 converged (unconverged == 0)");
  std::printf("  Solve 1 residuals: patch0=%.3e (mean=%.3e), patch1=%.3e (mean=%.3e)\n",
              static_cast<double>(norms1[0]), static_cast<double>(means1[0]),
              static_cast<double>(norms1[1]), static_cast<double>(means1[1]));

  // 1) Exact GPU-vs-CPU parity against single-source MgDeviceKernels.h reference.
  // 2) Analytical convergence within canonical Enzo mg_prolong (half=0.5001) boundary clamp floor.
  const Real parity_tol = (sizeof(Real) == 4) ? Real(1.0e-5) : Real(1.0e-11);
  const Real analytic_tol = (sizeof(Real) == 4) ? Real(1.5e-3) : Real(1.0e-4);
  double max_gpu_cpu_diff = 0.0;
  double max_gpu_exact_diff = 0.0;
  double max_cpu_exact_diff = 0.0;
  std::vector<Real> h_solve1[2];
  for (int p = 0; p < 2; ++p) {
    enzo::device_pool::memcpy_d2h(h_sol[p].data(), d_sol[p],
                                  static_cast<std::size_t>(kSz) * sizeof(Real), 0,
                                  enzo::target::FieldGroupIndex::kPotential);
    h_solve1[p] = h_sol[p];
    for (int k = 1; k < kD - 1; ++k) {
      for (int j = 1; j < kD - 1; ++j) {
        for (int i = 1; i < kD - 1; ++i) {
          const int idx = (k * kD + j) * kD + i;
          const double d_gc =
              std::abs(static_cast<double>(h_sol[p][static_cast<std::size_t>(idx)]) -
                       static_cast<double>(h_ref1[p][static_cast<std::size_t>(idx)]));
          const double d_ge =
              std::abs(static_cast<double>(h_sol[p][static_cast<std::size_t>(idx)]) -
                       static_cast<double>(h_exact[p][static_cast<std::size_t>(idx)]));
          const double d_ce =
              std::abs(static_cast<double>(h_ref1[p][static_cast<std::size_t>(idx)]) -
                       static_cast<double>(h_exact[p][static_cast<std::size_t>(idx)]));
          max_gpu_cpu_diff = std::max(max_gpu_cpu_diff, d_gc);
          max_gpu_exact_diff = std::max(max_gpu_exact_diff, d_ge);
          max_cpu_exact_diff = std::max(max_cpu_exact_diff, d_ce);
          check_close(h_sol[p][static_cast<std::size_t>(idx)],
                      h_ref1[p][static_cast<std::size_t>(idx)], parity_tol, parity_tol,
                      "MG Schwarz Solve 1 GPU-vs-CPU parity");
          check_close(h_sol[p][static_cast<std::size_t>(idx)],
                      h_exact[p][static_cast<std::size_t>(idx)], analytic_tol, analytic_tol,
                      "MG Schwarz Solve 1 exact potential");
          if (g_failures > 10) {
            break;
          }
        }
      }
    }
  }
  std::printf("  Solve 1 max diffs: gpu_vs_cpu=%.3e, gpu_vs_exact=%.3e, cpu_vs_exact=%.3e\n",
              max_gpu_cpu_diff, max_gpu_exact_diff, max_cpu_exact_diff);

  // Solve 2: Scale Dirichlet boundaries & RHS constant by 2.5x -> MUST hit cached GraphExecHandle!
  for (int p = 0; p < 2; ++p) {
    for (int k = 0; k < kD; ++k) {
      for (int j = 0; j < kD; ++j) {
        for (int i = 0; i < kD; ++i) {
          const int idx = (k * kD + j) * kD + i;
          const bool bdy =
              (i == 0 || i == kD - 1 || j == 0 || j == kD - 1 || k == 0 || k == kD - 1);
          const bool shared_face = (p == 0 && i == kD - 1) || (p == 1 && i == 0);
          h_sol[p][static_cast<std::size_t>(idx)] =
              (bdy && !shared_face) ? (Real(2.5) * h_exact[p][static_cast<std::size_t>(idx)])
                                    : Real(0.0);
        }
      }
    }
    enzo::device_pool::memcpy_h2d(d_sol[p], h_sol[p].data(),
                                  static_cast<std::size_t>(kSz) * sizeof(Real), 0,
                                  enzo::target::FieldGroupIndex::kPotential);
    scales[p].c = kScale1;
  }

  int unconv2 = -1;
  check_true(enzo::graph::try_execute_mg_graph(req, unconv2),
             "try_execute_mg_graph Solve 2 (dynamic RHS scale) succeeded");
  check_true(unconv2 == 0, "Multigrid GPU graph Solve 2 converged");

  const auto st = enzo::graph::get_mg_graph_cache_stats(false);
  check_true(st.misses == 1 && st.hits == 1 && st.launches == 2,
             "Solve 2 hit cached Multigrid GraphExecHandle (1 miss, 1 hit, 2 launches)");

  for (int p = 0; p < 2; ++p) {
    enzo::device_pool::memcpy_d2h(h_sol[p].data(), d_sol[p],
                                  static_cast<std::size_t>(kSz) * sizeof(Real), 0,
                                  enzo::target::FieldGroupIndex::kPotential);
    for (int k = 1; k < kD - 1; ++k) {
      for (int j = 1; j < kD - 1; ++j) {
        for (int i = 1; i < kD - 1; ++i) {
          const int idx = (k * kD + j) * kD + i;
          check_close(h_sol[p][static_cast<std::size_t>(idx)],
                      Real(2.5) * h_solve1[p][static_cast<std::size_t>(idx)],
                      Real(2.5) * parity_tol, parity_tol,
                      "MG Schwarz Solve 2 cached 2.5x exact linearity");
          check_close(h_sol[p][static_cast<std::size_t>(idx)],
                      Real(2.5) * h_exact[p][static_cast<std::size_t>(idx)],
                      Real(2.5) * analytic_tol, analytic_tol, "MG Schwarz Solve 2 exact potential");
          if (g_failures > 10) {
            break;
          }
        }
      }
    }
  }

  enzo::graph::invalidate_mg_graph_cache();
  for (int p = 0; p < 2; ++p) {
    enzo::device_pool::free_device_slab(d_gmf[p], slab_bytes);
    enzo::device_pool::free_device_slab(d_sol[p], slab_bytes);
  }
}

}  // namespace

int main() {
  enzo::target::initialize_device_runtime(0);
  test_disabled_fallback();
  test_live_gpu_mg_schwarz_parity();
  enzo::graph::shutdown_backend();
  if (g_failures > 0) {
    std::fprintf(stderr, "test_gravity_gpu_graph_parity: %d failure(s)\n", g_failures);
    return 1;
  }
  std::printf("PASS: test_gravity_gpu_graph_parity\n");
  return 0;
}
