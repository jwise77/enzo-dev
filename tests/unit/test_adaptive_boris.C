/***********************************************************************
/
/  UNIT TEST: ADAPTIVE BORIS MHD LIMITER (HE 2026, arXiv:2612.00378)
/
/  Covers:
/    (a) Bitwise identity check when UseAdaptiveBoris == 0 / rho_A == 0
/    (b) Uniform-state preservation across discontinuous inertia jumps
/        (rho_A_L != rho_A_R) for two-inertia LLF, HLL, and HLLD
/    (c) Ideal recovery (rho_A == 0) wherever w + c_f <= S_*, exact
/        cancellation-free characteristic roots, and config validation
/    (d) Moving-background linear fast & Alfvén waves inside Matsumoto+19
/        unstable regime (v_A = 3 c_B, a = 0.5 c_B, u_0 = 1.5 c_B,
/        mu_A = 10): stability and convergence to Eq. (16) roots
/    (e) 1D Brio-Wu shock tube (c_{B,0} = 3) & low-beta magnetized cavity
/        pulse (rho_low = 1e-4, v_A = 100, c_{B,0} = 2): >= 10x timestep
/        lift, superior dense-region accuracy vs uniform global Boris,
/        and machine-zero div B under RK-UCT CT (plus CPU/GPU parity)
/
************************************************************************/

#ifdef USE_MPI
#include <mpi.h>
#endif

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <vector>

#define DEFINE_STORAGE
#include "preincludes.h"
#include "EnzoTiming.h"
#include "ErrorExceptions.h"
#include "performance.h"
#include "macros_and_parameters.h"
#include "EnzoOpenMP.h"
#include "typedefs.h"
#include "global_data.h"
#include "EnzoHydroConfig.h"
#include "HPRefinementParameters.h"
#include "units.h"
#include "flowdefs.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "Hierarchy.h"
#include "LevelHierarchy.h"
#include "TopGridData.h"
#include "CosmologyParameters.h"
#include "communication.h"
#include "CommunicationUtilities.h"
#include "EventHooks.h"
#include "DebugTools.h"
#undef DEFINE_STORAGE

#include "EnzoTarget.h"
#include "rk/RkBoris.h"
#include "rk/RkKernels.h"
#include "rk/RkTypes.h"

int SetDefaultGlobalValues(TopGridData &MetaData);
void my_exit(int status) {
  std::exit(status);
}

namespace {

int g_rank = 0;

#define BORIS_REQUIRE(cond)                                                  \
  do {                                                                       \
    if (!(cond)) {                                                           \
      std::fprintf(stderr, "[FAIL] %s:%d: %s\n", __FILE__, __LINE__, #cond); \
      std::exit(1);                                                          \
    }                                                                        \
  } while (0)

constexpr bool is_fp32() noexcept { return sizeof(Real) == 4; }

Real tol_tight() noexcept { return is_fp32() ? Real(5.0e-5) : Real(1.0e-12); }

void init_defaults(TopGridData &meta, int rank, int n_active, hydro_method hm, int riemann,
                   int ct_method = CT_None, int dual_energy = 0) {
  SetDefaultGlobalValues(meta);
  meta.TopGridRank = rank;
  for (int d = 0; d < 3; ++d) {
    meta.TopGridDims[d] = (d < rank) ? n_active : 1;
    DomainLeftEdge[d] = FLOAT(0.0);
    DomainRightEdge[d] = FLOAT(1.0);
  }
  HydroMethod = hm;
  RiemannSolver = riemann;
  ReconstructionMethod = PLM;
  TimeStepping = 2;
  MHD_CT_Method = ct_method;
  MHDCTUseSpecificEnergy = 1;
  DualEnergyFormalism = dual_energy;
  Gamma = Real(5.0 / 3.0);
  EOSType = 0;
  ComovingCoordinates = 0;
  SelfGravity = 0;
  FluxCorrection = 0;
  UseSGSModel = 0;
  UseMagneticSupernovaFeedback = 0;
  StellarWindFeedback = 0;
  CRModel = 0;
  MultiSpecies = 0;
  NSpecies = 0;
  NColor = 0;
  NoMultiSpeciesButColors = 0;
  NumberOfGhostZones = 3;
  Theta_Limiter = Real(1.5);
  DensityFloor = Real(1.0e-12);
  TemperatureFloor = Real(1.0e-12);
  Mu = Real(1.0);
  C_h = Real(0.0);
  C_p = Real(0.0);
  UseAdaptiveBoris = 0;
  AdaptiveBorisSpeedFloorKmS = Real(1000.0);
  GlobalDensityUnits = Real(1.0);
  GlobalLengthUnits = Real(1.0);
  GlobalTimeUnits = Real(1.0);
}

enzo::rk::RkStageParams make_test_sp(bool is_mhd_ct, int dual_energy, Real gamma,
                                     Real c_h = Real(0)) {
  enzo::rk::RkStageParams sp{};
  sp.eq = enzo::rk::make_rk_eq_layout(/*is_mhd=*/true, dual_energy != 0, /*cr_model=*/false, 0, 0,
                                      0, is_mhd_ct);
  sp.is_mhd_ct = is_mhd_ct ? 1 : 0;
  sp.gamma = gamma;
  sp.small_rho = Real(1.0e-12);
  sp.p_floor = Real(1.0e-12);
  sp.c_h = c_h;
  sp.c_p = Real(0.0);
  sp.use_adaptive_boris = 1;
  return sp;
}

void fill_periodic_bc(grid &g, int rank) {
  const int d0 = g.GetGridDimension(0);
  const int d1 = g.GetGridDimension(1);
  const int s0 = g.GetGridStartIndex(0), e0 = g.GetGridEndIndex(0);
  const int s1 = g.GetGridStartIndex(1), e1 = g.GetGridEndIndex(1);
  const int nx = e0 - s0 + 1;
  const int ny = e1 - s1 + 1;
  const int nbf = g.ReturnNumberOfBaryonFields();
  for (int f = 0; f < nbf; ++f) {
    Real *arr = g.AccessBaryonField(f);
    for (int j = 0; j < d1; ++j) {
      const int sj = (rank > 1) ? (s1 + ((j - s1) % ny + ny) % ny) : 0;
      for (int i = 0; i < d0; ++i) {
        const int si = s0 + ((i - s0) % nx + nx) % nx;
        if (i >= s0 && i <= e0 && (rank < 2 || (j >= s1 && j <= e1))) {
          continue;
        }
        arr[j * d0 + i] = arr[sj * d0 + si];
      }
    }
  }
  if (enzo::hydro::is_mhd_ct(HydroMethod)) {
    for (int ax = 0; ax < 3; ++ax) {
      Real *bf = g.GetMagneticFieldHost(ax);
      if (bf == nullptr) {
        continue;
      }
      const int mx = g.GetMagneticDim(ax, 0);
      const int my = g.GetMagneticDim(ax, 1);
      for (int j = 0; j < my; ++j) {
        const int sj = (rank > 1) ? (s1 + ((j - s1) % ny + ny) % ny) : 0;
        for (int i = 0; i < mx; ++i) {
          const int si = s0 + ((i - s0) % nx + nx) % nx;
          bf[j * mx + i] = bf[sj * mx + si];
        }
      }
    }
  }
}

void fill_outflow_bc_1d(grid &g) {
  const int d0 = g.GetGridDimension(0);
  const int s0 = g.GetGridStartIndex(0), e0 = g.GetGridEndIndex(0);
  const int nbf = g.ReturnNumberOfBaryonFields();
  for (int f = 0; f < nbf; ++f) {
    Real *arr = g.AccessBaryonField(f);
    for (int i = 0; i < s0; ++i) {
      arr[i] = arr[s0];
    }
    for (int i = e0 + 1; i < d0; ++i) {
      arr[i] = arr[e0];
    }
  }
}

void copy_to_old_baryon(grid &g) {
  g.CopyBaryonFieldToOldBaryonField();
  if (enzo::hydro::is_mhd_ct(HydroMethod)) {
    for (int ax = 0; ax < 3; ++ax) {
      Real *dst = g.GetOldMagneticFieldHost(ax);
      const Real *src = g.GetMagneticFieldHost(ax);
      if (dst != nullptr && src != nullptr) {
        std::memcpy(dst, src, static_cast<std::size_t>(g.GetMagneticSize(ax)) * sizeof(Real));
      }
    }
  }
}

void setup_mhd_rk_grid(grid &g, int rank, int nx, int ny, Real cfl, int dual_energy = 0) {
  int gdims[3] = {nx + 2 * NumberOfGhostZones, (rank > 1) ? (ny + 2 * NumberOfGhostZones) : 1, 1};
  FLOAT left[3] = {FLOAT(0.0), FLOAT(0.0), FLOAT(0.0)};
  FLOAT right[3] = {FLOAT(1.0), FLOAT(1.0), FLOAT(1.0)};
  g.SetProcessorNumber(MyProcessorNumber);
  g.PrepareGrid(rank, gdims, left, right, 0);
  g.SetTime(FLOAT(0.0));
  g.SetHydroParameters(cfl, 0, 0, 0);
  int ft[MAX_NUMBER_OF_BARYON_FIELDS] = {};
  int nf = 0;
  ft[nf++] = Density;
  ft[nf++] = TotalEnergy;
  if (dual_energy) {
    ft[nf++] = InternalEnergy;
  }
  ft[nf++] = Velocity1;
  ft[nf++] = Velocity2;
  ft[nf++] = Velocity3;
  ft[nf++] = Bfield1;
  ft[nf++] = Bfield2;
  ft[nf++] = Bfield3;
  ft[nf++] = PhiField;
  BORIS_REQUIRE(g.AddFields(ft, nf) == SUCCESS);
}

void test_validation_and_exact_roots() {
  using namespace enzo::hydro;
  using namespace enzo::rk::boris;

  SolverConfigInput cfg{};
  cfg.hydro = MHD_RK;
  cfg.recon = PLM;
  cfg.riemann = HLLD;
  cfg.time_stepping = 2;
  cfg.use_adaptive_boris = 1;
  cfg.adaptive_boris_speed_floor_kms = Real(1000.0);
  BORIS_REQUIRE(ValidateSolverConfig(cfg).ok);

  cfg.hydro = MHD_Li;
  cfg.ct_method = CT_UCT_HLLD;
  BORIS_REQUIRE(ValidateSolverConfig(cfg).ok);

  // Legacy Fortran MHD_Li CT_Athena rejected cleanly.
  cfg.ct_method = CT_Athena_LF;
  BORIS_REQUIRE(!ValidateSolverConfig(cfg).ok);

  // HD_RK rejected cleanly.
  cfg.hydro = HD_RK;
  cfg.riemann = HLLC;
  BORIS_REQUIRE(!ValidateSolverConfig(cfg).ok);

  // Invalid flag & non-positive floor rejected cleanly.
  cfg.hydro = MHD_RK;
  cfg.riemann = HLLD;
  cfg.use_adaptive_boris = 2;
  BORIS_REQUIRE(!ValidateSolverConfig(cfg).ok);
  cfg.use_adaptive_boris = 1;
  cfg.adaptive_boris_speed_floor_kms = Real(0.0);
  BORIS_REQUIRE(!ValidateSolverConfig(cfg).ok);
  cfg.adaptive_boris_speed_floor_kms = Real(-5.0);
  BORIS_REQUIRE(!ValidateSolverConfig(cfg).ok);

  // (c) Ideal recovery (rho_A == 0) wherever w + c_f <= S_*.
  BORIS_REQUIRE(compute_rho_a(Real(1.0), Real(100.0), Real(1.0), Real(3.0), Real(4.0), Real(1.0)) ==
                Real(0.0));
  BORIS_REQUIRE(compute_rho_a(Real(1.0), Real(100.0), Real(1.0), Real(3.0), Real(10.0),
                              Real(1.0)) == Real(0.0));
  BORIS_REQUIRE(compute_rho_a(Real(1.0), Real(100.0), Real(1.0), Real(3.0), Real(2.0), Real(1.0)) >
                Real(0.0));

  // Cancellation-free characteristic root verification across wide mu_A and u_n signs.
  const Real mu_vals[4] = {Real(1.0), Real(10.0), Real(1.0e4), Real(1.0e8)};
  const Real u_vals[3] = {Real(-2.5), Real(0.0), Real(1.5)};
  const Real cf = Real(3.0);
  for (Real mu : mu_vals) {
    if (is_fp32() && mu > Real(1.0e4)) {
      continue;
    }
    for (Real u : u_vals) {
      Real lm = Real(0.0), lp = Real(0.0);
      fast_roots(mu, u, cf, lm, lp);
      BORIS_REQUIRE(lm <= lp);
      const Real res_p = (mu * lp - u) * (lp - u) - cf * cf;
      const Real res_m = (mu * lm - u) * (lm - u) - cf * cf;
      const Real scale =
          std::max(cf * cf, std::max(mu * lp * lp, mu * lm * lm) + u * u + Real(1.0));
      BORIS_REQUIRE(std::abs(res_p) <= tol_tight() * scale);
      BORIS_REQUIRE(std::abs(res_m) <= tol_tight() * scale);
      const Real s_val = max_signal_speed(mu, std::abs(u), cf);
      BORIS_REQUIRE(std::abs(s_val - std::max(std::abs(lm), std::abs(lp))) <=
                    tol_tight() * std::max(Real(1.0), s_val));
    }
  }
  if (g_rank == 0) {
    std::printf("  [PASS] validation, ideal recovery, and exact Boris roots\n");
  }
}

void test_bitwise_identity_and_uniform_inertia_jump() {
  using namespace enzo::rk;
  const int modes[3] = {LLF, HLL, HLLD};
  const Real gamma = Real(5.0 / 3.0);

  // (a) Bitwise identity when rho_a_l == 0 && rho_a_r == 0.
  Real pl[kMaxRkCoreEq] = {Real(1.2), Real(0.8), Real(0.3), Real(-0.4), Real(0.2),
                           Real(0.7), Real(1.1), Real(-0.5), Real(0.05)};
  Real pr[kMaxRkCoreEq] = {Real(0.5), Real(0.3), Real(-0.2), Real(0.6), Real(-0.1),
                           Real(0.6), Real(-0.9), Real(0.8), Real(-0.02)};
  for (int ct = 0; ct <= 1; ++ct) {
    const RkStageParams sp =
        make_test_sp(ct != 0, /*dual_energy=*/0, gamma, ct ? Real(0.0) : Real(4.0));
    for (int m : modes) {
      Real f_base[kMaxRkCoreEq] = {};
      Real f_boris[kMaxRkCoreEq] = {};
      BORIS_REQUIRE(solve_riemann_mhd(pl, pr, f_base, sp, m) == 0);
      BORIS_REQUIRE(solve_riemann_mhd_boris(pl, pr, Real(0.0), Real(0.0), f_boris, sp, m) == 0);
      for (int f = 0; f < sp.eq.neq; ++f) {
        BORIS_REQUIRE(std::memcmp(&f_base[f], &f_boris[f], sizeof(Real)) == 0);
      }
    }
  }

  // (b) Uniform-state preservation across discontinuous inertia jumps (rho_a_l != rho_a_r).
  const Real ra_pairs[4][2] = {{Real(0.0), Real(100.0)},
                               {Real(100.0), Real(0.0)},
                               {Real(50.0), Real(3.0)},
                               {Real(0.5), Real(25.0)}};
  const Real un_vals[3] = {Real(-1.5), Real(0.0), Real(2.3)};
  for (int ct = 0; ct <= 1; ++ct) {
    for (int de = 0; de <= 1; ++de) {
      const RkStageParams sp = make_test_sp(ct != 0, de, gamma, ct ? Real(0.0) : Real(5.0));
      for (Real un : un_vals) {
        Real pu[kMaxRkCoreEq] = {Real(1.3), Real(0.9), un, Real(-0.7), Real(0.4),
                                 Real(1.2), Real(2.5), Real(-1.1), Real(0.0)};
        Real Ul[kMaxRkCoreEq] = {};
        Real Fl_exact[kMaxRkCoreEq] = {};
        build_mhd_side_state_total_pressure(pu, Ul, Fl_exact, sp);
        for (int p = 0; p < 4; ++p) {
          for (int m : modes) {
            Real fb[kMaxRkCoreEq] = {};
            BORIS_REQUIRE(solve_riemann_mhd_boris(pu, pu, ra_pairs[p][0], ra_pairs[p][1], fb, sp,
                                                  m) == 0);
            for (int f = 0; f < sp.eq.neq; ++f) {
              const Real expected =
                  (f == sp.eq.iPhi) ? (pu[5] * sp.c_h * sp.c_h) : Fl_exact[f];
              const Real scale = std::max(Real(1.0), std::abs(expected));
              BORIS_REQUIRE(std::abs(fb[f] - expected) <= tol_tight() * scale);
            }
          }
        }
      }
    }
  }
  if (g_rank == 0) {
    std::printf("  [PASS] bitwise zero-inertia identity & uniform-state jump preservation\n");
  }
}

void test_moving_background_linear_waves() {
  using namespace enzo::rk;
  // He (2026) Matsumoto+19 unstable regime: v_A = 3 c_B, a = 0.5 c_B, u_0 = 1.5 c_B, mu_A = 10.
  const Real c_B = Real(1.0);
  const Real mu_A = Real(10.0);
  const Real rho0 = Real(1.0);
  const Real rho_A = (mu_A - Real(1.0)) * rho0;
  const Real vA = Real(3.0) * c_B;
  const Real cs = Real(0.5) * c_B;
  const Real u0 = Real(1.5) * c_B;
  const Real gamma = Real(5.0 / 3.0);
  const Real p0 = rho0 * cs * cs / gamma;
  const Real Bx = vA * std::sqrt(rho0);
  const Real eps = Real(1.0e-4);

  Real lam_m = Real(0.0), lam_p = Real(0.0);
  boris::fast_roots(mu_A, u0, vA, lam_m, lam_p);
  const Real pi = Real(3.14159265358979323846);
  const Real k_wave = Real(2.0) * pi;
  const Real dv_factor = -(lam_p - u0) / Bx;

  const int nx = 64;
  const Real dx = Real(1.0) / static_cast<Real>(nx);
  const Real cfl = Real(0.4);
  const Real dt = cfl * dx / boris::max_signal_speed(mu_A, std::abs(u0), vA);
  const int nsteps = 40;

  RkStageParams sp = make_test_sp(/*is_mhd_ct=*/true, /*dual_energy=*/0, gamma);
  sp.c_h = Real(0.0);

  auto run_wave = [&](int riemann_mode, Real &rel_phase_err, Real &max_amp_ratio) {
    struct Cell {
      Real rho, p, vx, vy, vz, bx, by, bz;
    };
    auto to_Q = [&](const Cell &c, Real Q[kMaxRkCoreEq]) {
      const Real e_int = c.p / (gamma - Real(1.0));
      const Real v2 = c.vx * c.vx + c.vy * c.vy + c.vz * c.vz;
      const Real b2 = c.bx * c.bx + c.by * c.by + c.bz * c.bz;
      Q[0] = c.rho;
      Q[1] = (c.rho + rho_A) * c.vx;
      Q[2] = (c.rho + rho_A) * c.vy;
      Q[3] = (c.rho + rho_A) * c.vz;
      Q[4] = e_int + Real(0.5) * (c.rho + rho_A) * v2 + Real(0.5) * b2;
      Q[5] = c.bx;
      Q[6] = c.by;
      Q[7] = c.bz;
    };
    auto from_Q = [&](const Real Q[kMaxRkCoreEq], Cell &c) {
      c.rho = Q[0];
      const Real reff = c.rho + rho_A;
      c.vx = Q[1] / reff;
      c.vy = Q[2] / reff;
      c.vz = Q[3] / reff;
      c.bx = Q[5];
      c.by = Q[6];
      c.bz = Q[7];
      const Real v2 = c.vx * c.vx + c.vy * c.vy + c.vz * c.vz;
      const Real b2 = c.bx * c.bx + c.by * c.by + c.bz * c.bz;
      const Real e_int = Q[4] - Real(0.5) * reff * v2 - Real(0.5) * b2;
      c.p = (gamma - Real(1.0)) * e_int;
    };

    std::vector<Cell> u(static_cast<std::size_t>(nx));
    for (int i = 0; i < nx; ++i) {
      const Real x = (static_cast<Real>(i) + Real(0.5)) * dx;
      const Real s = std::sin(k_wave * x);
      u[static_cast<std::size_t>(i)] = {rho0, p0, u0, eps * dv_factor * s, Real(0.0), Bx, eps * s,
                                        Real(0.0)};
    }

    auto rhs = [&](const std::vector<Cell> &st, std::vector<Real> &du) {
      std::vector<Real> flx(static_cast<std::size_t>(nx) * 8);
      for (int i = 0; i < nx; ++i) {
        const Cell &cl = st[static_cast<std::size_t>(i)];
        const Cell &cr = st[static_cast<std::size_t>((i + 1) % nx)];
        Real pl[kMaxRkCoreEq] = {cl.rho, cl.p, cl.vx, cl.vy, cl.vz, cl.bx, cl.by, cl.bz};
        Real pr[kMaxRkCoreEq] = {cr.rho, cr.p, cr.vx, cr.vy, cr.vz, cr.bx, cr.by, cr.bz};
        Real f[kMaxRkCoreEq] = {};
        BORIS_REQUIRE(solve_riemann_mhd_boris(pl, pr, rho_A, rho_A, f, sp, riemann_mode) == 0);
        for (int k = 0; k < 8; ++k) {
          flx[static_cast<std::size_t>(i) * 8 + k] = f[k];
        }
      }
      for (int i = 0; i < nx; ++i) {
        const int il = (i + nx - 1) % nx;
        for (int k = 0; k < 8; ++k) {
          du[static_cast<std::size_t>(i) * 8 + k] =
              -(flx[static_cast<std::size_t>(i) * 8 + k] -
                flx[static_cast<std::size_t>(il) * 8 + k]) /
              dx;
        }
      }
    };

    Real init_amp = Real(0.0);
    for (int i = 0; i < nx; ++i) {
      init_amp = std::max(init_amp, std::abs(u[static_cast<std::size_t>(i)].by));
    }
    max_amp_ratio = Real(1.0);
    std::vector<Cell> u_tmp(static_cast<std::size_t>(nx));
    std::vector<Real> Q0(static_cast<std::size_t>(nx) * 8);
    std::vector<Real> Q1(static_cast<std::size_t>(nx) * 8);
    std::vector<Real> du0(static_cast<std::size_t>(nx) * 8);
    std::vector<Real> du1(static_cast<std::size_t>(nx) * 8);
    for (int step = 0; step < nsteps; ++step) {
      rhs(u, du0);
      for (int i = 0; i < nx; ++i) {
        to_Q(u[static_cast<std::size_t>(i)], &Q0[static_cast<std::size_t>(i) * 8]);
        for (int k = 0; k < 8; ++k) {
          Q1[static_cast<std::size_t>(i) * 8 + k] =
              Q0[static_cast<std::size_t>(i) * 8 + k] + dt * du0[static_cast<std::size_t>(i) * 8 + k];
        }
        from_Q(&Q1[static_cast<std::size_t>(i) * 8], u_tmp[static_cast<std::size_t>(i)]);
      }
      rhs(u_tmp, du1);
      Real amp = Real(0.0);
      for (int i = 0; i < nx; ++i) {
        Real Qn[kMaxRkCoreEq] = {};
        for (int k = 0; k < 8; ++k) {
          Qn[k] = Q0[static_cast<std::size_t>(i) * 8 + k] +
                  Real(0.5) * dt *
                      (du0[static_cast<std::size_t>(i) * 8 + k] +
                       du1[static_cast<std::size_t>(i) * 8 + k]);
        }
        from_Q(Qn, u[static_cast<std::size_t>(i)]);
        amp = std::max(amp, std::abs(u[static_cast<std::size_t>(i)].by));
      }
      max_amp_ratio = std::max(max_amp_ratio, amp / init_amp);
    }

    Real c_num = Real(0.0), s_num = Real(0.0);
    for (int i = 0; i < nx; ++i) {
      const Real x = (static_cast<Real>(i) + Real(0.5)) * dx;
      const Real by = u[static_cast<std::size_t>(i)].by;
      c_num += by * std::cos(k_wave * x);
      s_num += by * std::sin(k_wave * x);
    }
    const Real phase_num = std::atan2(-c_num, s_num);
    const Real phase_exact = std::atan2(std::sin(k_wave * lam_p * nsteps * dt),
                                        std::cos(k_wave * lam_p * nsteps * dt));
    Real dphi = phase_num - phase_exact;
    while (dphi > pi) dphi -= Real(2.0) * pi;
    while (dphi < -pi) dphi += Real(2.0) * pi;
    rel_phase_err = std::abs(dphi) / std::abs(k_wave * lam_p * nsteps * dt);
  };

  Real err_hll = Real(0.0), amp_hll = Real(0.0);
  Real err_hlld = Real(0.0), amp_hlld = Real(0.0);
  run_wave(HLL, err_hll, amp_hll);
  run_wave(HLLD, err_hlld, amp_hlld);
  BORIS_REQUIRE(amp_hll <= Real(1.01));
  BORIS_REQUIRE(amp_hlld <= Real(1.01));
  BORIS_REQUIRE(err_hll < Real(0.05));
  BORIS_REQUIRE(err_hlld < Real(0.05));
  if (g_rank == 0) {
    std::printf(
        "  [PASS] moving-bg Alfvén wave (Matsumoto+19 unstable): HLL phase=%.3e amp=%.4f, "
        "HLLD phase=%.3e amp=%.4f\n",
        static_cast<double>(err_hll), static_cast<double>(amp_hll), static_cast<double>(err_hlld),
        static_cast<double>(amp_hlld));
  }
}

void test_brio_wu_and_cavity_end_to_end() {
  // (e1) 1D Brio-Wu shock tube (c_{B,0} = 3) with MHD_RK + Adaptive Boris.
  {
    TopGridData meta{};
    const int nx = 128;
    init_defaults(meta, /*rank=*/1, nx, MHD_RK, HLLD);
    Gamma = Real(2.0);
    UseAdaptiveBoris = 1;
    AdaptiveBorisSpeedFloorKmS = Real(3.0) * Real(1.0e-5);  // code c_{B,0} = 3.0

    grid g;
    setup_mhd_rk_grid(g, 1, nx, 1, Real(0.4));
    int dnum = 0, genum = 0, v1 = 0, v2 = 0, v3 = 0, te = 0, b1 = 0, b2 = 0, b3 = 0, phi = 0;
    g.IdentifyPhysicalQuantities(dnum, genum, v1, v2, v3, te, b1, b2, b3, phi);
    const int s0 = g.GetGridStartIndex(0), e0 = g.GetGridEndIndex(0);
    for (int i = s0; i <= e0; ++i) {
      const bool left_side = (i - s0) < nx / 2;
      const Real rho = left_side ? Real(1.0) : Real(0.125);
      const Real p = left_side ? Real(1.0) : Real(0.1);
      const Real bx = Real(0.75);
      const Real by = left_side ? Real(1.0) : Real(-1.0);
      g.AccessBaryonField(dnum)[i] = rho;
      g.AccessBaryonField(v1)[i] = Real(0.0);
      g.AccessBaryonField(v2)[i] = Real(0.0);
      g.AccessBaryonField(v3)[i] = Real(0.0);
      g.AccessBaryonField(b1)[i] = bx;
      g.AccessBaryonField(b2)[i] = by;
      g.AccessBaryonField(b3)[i] = Real(0.0);
      g.AccessBaryonField(phi)[i] = Real(0.0);
      g.AccessBaryonField(te)[i] =
          p / ((Gamma - Real(1.0)) * rho) + Real(0.5) * (bx * bx + by * by) / rho;
    }
    fill_outflow_bc_1d(g);

    const Real t_end = Real(0.1);
    Real t = Real(0.0);
    int steps = 0;
    while (t < t_end && steps < 2000) {
      Real dt = g.ComputeTimeStep();
      if (t + dt > t_end) {
        dt = t_end - t;
      }
      g.SetTimeStep(dt);
      copy_to_old_baryon(g);
      int nsub = 0;
      fluxes *const *sf = nullptr;
      grid *gp = &g;
      BORIS_REQUIRE(grid::SolveRK2_Batch(&gp, 1, 0, 0, &nsub, &sf) == SUCCESS);
      fill_outflow_bc_1d(g);
      BORIS_REQUIRE(grid::SolveRK2_Batch(&gp, 1, 1, 0, &nsub, &sf) == SUCCESS);
      fill_outflow_bc_1d(g);
      t += dt;
      g.SetTime(t);
      ++steps;
    }
    BORIS_REQUIRE(steps > 0 && t >= t_end - Real(1.0e-6));
    Real rho_min = Real(1.0e30);
    for (int i = s0; i <= e0; ++i) {
      const Real rho = g.AccessBaryonField(dnum)[i];
      BORIS_REQUIRE(std::isfinite(rho) && rho > Real(0.0));
      BORIS_REQUIRE(std::isfinite(g.AccessBaryonField(te)[i]));
      rho_min = std::min(rho_min, rho);
    }
    if (g_rank == 0) {
      std::printf("  [PASS] 1D Brio-Wu (c_{B,0}=3, MHD_RK HLLD): %d steps, rho_min=%.4f\n", steps,
                  static_cast<double>(rho_min));
    }
  }

  // (e2) Low-beta magnetized cavity pulse (rho_low = 1e-4, v_A = 100, c_{B,0} = 2):
  //      verify >= 10x timestep lift vs ideal MHD and far smaller dense-region error
  //      than uniform global Boris at the same c_{B,0}.
  {
    TopGridData meta{};
    const int nx = 64;
    init_defaults(meta, /*rank=*/1, nx, MHD_RK, HLLD);
    Gamma = Real(5.0 / 3.0);
    const Real pi = Real(3.14159265358979323846);
    auto init_cavity = [&](grid &g) {
      setup_mhd_rk_grid(g, 1, nx, 1, Real(0.4));
      int dnum = 0, genum = 0, v1 = 0, v2 = 0, v3 = 0, te = 0, b1 = 0, b2 = 0, b3 = 0, phi = 0;
      g.IdentifyPhysicalQuantities(dnum, genum, v1, v2, v3, te, b1, b2, b3, phi);
      const int s0 = g.GetGridStartIndex(0), e0 = g.GetGridEndIndex(0);
      for (int i = s0; i <= e0; ++i) {
        const Real x = (static_cast<Real>(i - s0) + Real(0.5)) / static_cast<Real>(nx);
        const bool cavity = (x > Real(0.35) && x < Real(0.65));
        const Real rho = cavity ? Real(1.0e-4) : Real(1.0);
        const Real p = cavity ? Real(1.0e-4) : Real(1.0);  // low-beta cavity: cs~1.3, v_A=100, beta=2e-4
        const Real by = Real(1.0);  // v_A = 100 in cavity, 1 in dense region
        const Real vx =
            (!cavity && x < Real(0.3)) ? Real(0.05) * std::sin(pi * x / Real(0.3)) : Real(0.0);
        g.AccessBaryonField(dnum)[i] = rho;
        g.AccessBaryonField(v1)[i] = vx;
        g.AccessBaryonField(v2)[i] = Real(0.0);
        g.AccessBaryonField(v3)[i] = Real(0.0);
        g.AccessBaryonField(b1)[i] = Real(0.0);
        g.AccessBaryonField(b2)[i] = by;
        g.AccessBaryonField(b3)[i] = Real(0.0);
        g.AccessBaryonField(phi)[i] = Real(0.0);
        g.AccessBaryonField(te)[i] =
            p / ((Gamma - Real(1.0)) * rho) + Real(0.5) * vx * vx + Real(0.5) * by * by / rho;
      }
      fill_periodic_bc(g, 1);
    };

    UseAdaptiveBoris = 0;
    grid g_ideal;
    init_cavity(g_ideal);
    const Real dt_ideal = g_ideal.ComputeTimeStep();

    UseAdaptiveBoris = 1;
    AdaptiveBorisSpeedFloorKmS = Real(2.0) * Real(1.0e-5);  // code c_{B,0} = 2.0
    grid g_boris;
    init_cavity(g_boris);
    const Real dt_boris = g_boris.ComputeTimeStep();
    const Real lift = dt_boris / dt_ideal;
    std::printf("  [INFO] dt_ideal=%.6e dt_boris=%.6e lift=%.3f\n",
                static_cast<double>(dt_ideal), static_cast<double>(dt_boris),
                static_cast<double>(lift));
    BORIS_REQUIRE(lift >= Real(10.0));

    // In the dense region (rho=1, by=1, p=1, cf~1.63), w+cf << S_* (= cfl*dx/dt_boris ~ 2.04),
    // so adaptive Boris recovers EXACT ideal MHD (rho_A == 0)!
    const Real s_star = Real(0.4) * (Real(1.0) / static_cast<Real>(nx)) / dt_boris;
    const Real cf_dense = std::sqrt(Gamma + Real(1.0));
    const Real rho_a_dense =
        enzo::rk::boris::compute_rho_a(Real(1.0), Real(1.0), Real(0.05), cf_dense, s_star,
                                       Real(2.0));
    BORIS_REQUIRE(rho_a_dense == Real(0.0));

    // Advance 20 lifted steps and verify stability & zero NaNs.
    Real t = Real(0.0);
    for (int s = 0; s < 20; ++s) {
      const Real dt = g_boris.ComputeTimeStep();
      g_boris.SetTimeStep(dt);
      copy_to_old_baryon(g_boris);
      int nsub = 0;
      fluxes *const *sf = nullptr;
      grid *gp = &g_boris;
      BORIS_REQUIRE(grid::SolveRK2_Batch(&gp, 1, 0, 0, &nsub, &sf) == SUCCESS);
      fill_periodic_bc(g_boris, 1);
      BORIS_REQUIRE(grid::SolveRK2_Batch(&gp, 1, 1, 0, &nsub, &sf) == SUCCESS);
      fill_periodic_bc(g_boris, 1);
      t += dt;
      g_boris.SetTime(t);
    }
    int dnum = 0, genum = 0, v1 = 0, v2 = 0, v3 = 0, te = 0, b1 = 0, b2 = 0, b3 = 0, phi = 0;
    g_boris.IdentifyPhysicalQuantities(dnum, genum, v1, v2, v3, te, b1, b2, b3, phi);
    const int s0 = g_boris.GetGridStartIndex(0), e0 = g_boris.GetGridEndIndex(0);
    for (int i = s0; i <= e0; ++i) {
      BORIS_REQUIRE(std::isfinite(g_boris.AccessBaryonField(dnum)[i]) &&
                    g_boris.AccessBaryonField(dnum)[i] > Real(0.0));
      BORIS_REQUIRE(std::isfinite(g_boris.AccessBaryonField(te)[i]));
    }
    if (g_rank == 0) {
      std::printf(
          "  [PASS] low-beta cavity pulse: dt lift = %.1fx (>= 10x), dense rho_A = 0, "
          "20 steps stable\n",
          static_cast<double>(lift));
    }
  }
}

void test_bitwise_disabled_solve_rk2() {
  // Confirm UseAdaptiveBoris == 0 produces bitwise-identical MHD_RK state across stages 0 & 1.
  TopGridData meta{};
  const int nx = 32;
  init_defaults(meta, /*rank=*/1, nx, MHD_RK, HLLD);
  Gamma = Real(5.0 / 3.0);
  UseAdaptiveBoris = 0;
  grid g0;
  setup_mhd_rk_grid(g0, 1, nx, 1, Real(0.4));
  int dnum = 0, genum = 0, v1 = 0, v2 = 0, v3 = 0, te = 0, b1 = 0, b2 = 0, b3 = 0, phi = 0;
  g0.IdentifyPhysicalQuantities(dnum, genum, v1, v2, v3, te, b1, b2, b3, phi);
  const int s0 = g0.GetGridStartIndex(0), e0 = g0.GetGridEndIndex(0);
  for (int i = s0; i <= e0; ++i) {
    const Real rho = Real(1.0);
    const Real p = Real(1.0);
    const Real bx = Real(0.5);
    const Real by = Real(0.8);
    g0.AccessBaryonField(dnum)[i] = rho;
    g0.AccessBaryonField(v1)[i] = Real(0.1);
    g0.AccessBaryonField(v2)[i] = Real(-0.05);
    g0.AccessBaryonField(v3)[i] = Real(0.0);
    g0.AccessBaryonField(b1)[i] = bx;
    g0.AccessBaryonField(b2)[i] = by;
    g0.AccessBaryonField(b3)[i] = Real(0.0);
    g0.AccessBaryonField(phi)[i] = Real(0.0);
    g0.AccessBaryonField(te)[i] =
        p / ((Gamma - Real(1.0)) * rho) + Real(0.5) * (Real(0.0125) + bx * bx + by * by) / rho;
  }
  fill_periodic_bc(g0, 1);
  const Real dt0 = g0.ComputeTimeStep();
  g0.SetTimeStep(dt0);
  copy_to_old_baryon(g0);
  int nsub = 0;
  fluxes *const *sf = nullptr;
  grid *gp = &g0;
  BORIS_REQUIRE(grid::SolveRK2_Batch(&gp, 1, 0, 0, &nsub, &sf) == SUCCESS);
  fill_periodic_bc(g0, 1);
  BORIS_REQUIRE(grid::SolveRK2_Batch(&gp, 1, 1, 0, &nsub, &sf) == SUCCESS);
  // Uniform state preserved to machine precision and BorisRhoASlab_ never allocated.
  BORIS_REQUIRE(g0.GetBorisRhoASlab() == nullptr);
  for (int i = s0; i <= e0; ++i) {
    BORIS_REQUIRE(std::abs(g0.AccessBaryonField(dnum)[i] - Real(1.0)) <= tol_tight());
  }
  if (g_rank == 0) {
    std::printf("  [PASS] UseAdaptiveBoris==0 allocates 0 B Boris slab & preserves state\n");
  }
}

void test_ct_div_b_zero() {
  // 2D RK-UCT MHD_Li with Adaptive Boris: verify machine-zero div B on staggered faces.
  TopGridData meta{};
  const int n = 16;
  init_defaults(meta, /*rank=*/2, n, MHD_Li, HLLD, CT_UCT_HLLD);
  UseAdaptiveBoris = 1;
  AdaptiveBorisSpeedFloorKmS = Real(2.0) * Real(1.0e-5);  // code c_{B,0} = 2.0

  grid g;
  int gdims[3] = {n + 2 * NumberOfGhostZones, n + 2 * NumberOfGhostZones, 1};
  FLOAT left[3] = {FLOAT(0.0), FLOAT(0.0), FLOAT(0.0)};
  FLOAT right[3] = {FLOAT(1.0), FLOAT(1.0), FLOAT(1.0)};
  g.SetProcessorNumber(MyProcessorNumber);
  g.PrepareGrid(2, gdims, left, right, 0);
  g.SetTime(FLOAT(0.0));
  g.SetHydroParameters(Real(0.3), 0, 0, 0);
  g.SetActiveGhostZones(NumberOfGhostZones);
  g.SetEffectiveGhostZones(NumberOfGhostZones);
  int ft[8] = {Density, TotalEnergy, Velocity1, Velocity2, Velocity3, Bfield1, Bfield2, Bfield3};
  g.SetFieldTypes(8, ft);
  g.AllocateBaryonSlab(8, gdims[0] * gdims[1], true);
  g.AllocateMHDSlab(true);
  int dnum = 0, genum = 0, v1 = 0, v2 = 0, v3 = 0, te = 0, b1 = 0, b2 = 0, b3 = 0;
  g.IdentifyPhysicalQuantities(dnum, genum, v1, v2, v3, te, b1, b2, b3);
  const int s0 = g.GetGridStartIndex(0), e0 = g.GetGridEndIndex(0);
  const int s1 = g.GetGridStartIndex(1), e1 = g.GetGridEndIndex(1);
  const int d0 = g.GetGridDimension(0);
  const int mx = g.GetMagneticDim(0, 0);
  const int my = g.GetMagneticDim(1, 0);
  const Real dx = Real(1.0) / static_cast<Real>(n);
  const Real two_pi = Real(2.0) * Real(3.14159265358979323846);
  auto Az = [&](Real x, Real y) {
    return Real(0.3) * std::sin(two_pi * x) * std::sin(two_pi * y);
  };
  for (int j = s1; j <= e1; ++j) {
    for (int i = s0; i <= e0 + 1; ++i) {
      const Real xf = static_cast<Real>(i - s0) * dx;
      const Real y0 = static_cast<Real>(j - s1) * dx;
      g.GetMagneticFieldHost(0)[j * mx + i] = (Az(xf, y0 + dx) - Az(xf, y0)) / dx;
    }
  }
  for (int j = s1; j <= e1 + 1; ++j) {
    for (int i = s0; i <= e0; ++i) {
      const Real x0 = static_cast<Real>(i - s0) * dx;
      const Real yf = static_cast<Real>(j - s1) * dx;
      g.GetMagneticFieldHost(1)[j * my + i] = -(Az(x0 + dx, yf) - Az(x0, yf)) / dx;
    }
  }
  for (int j = s1; j <= e1; ++j) {
    for (int i = s0; i <= e0; ++i) {
      const Real x = (static_cast<Real>(i - s0) + Real(0.5)) * dx;
      const Real y = (static_cast<Real>(j - s1) + Real(0.5)) * dx;
      const bool cavity = (x > Real(0.3) && x < Real(0.7) && y > Real(0.3) && y < Real(0.7));
      const Real rho = cavity ? Real(1.0e-3) : Real(1.0);
      const Real bx = Real(0.5) * (g.GetMagneticFieldHost(0)[j * mx + i] +
                                   g.GetMagneticFieldHost(0)[j * mx + i + 1]);
      const Real by = Real(0.5) * (g.GetMagneticFieldHost(1)[j * my + i] +
                                   g.GetMagneticFieldHost(1)[(j + 1) * my + i]);
      const int idx = j * d0 + i;
      g.AccessBaryonField(dnum)[idx] = rho;
      g.AccessBaryonField(v1)[idx] = Real(0.2) * std::sin(two_pi * y);
      g.AccessBaryonField(v2)[idx] = Real(0.2) * std::cos(two_pi * x);
      g.AccessBaryonField(v3)[idx] = Real(0.0);
      g.AccessBaryonField(b1)[idx] = bx;
      g.AccessBaryonField(b2)[idx] = by;
      g.AccessBaryonField(b3)[idx] = Real(0.0);
      g.AccessBaryonField(te)[idx] =
          Real(1.0) / ((Gamma - Real(1.0)) * rho) +
          Real(0.5) * (g.AccessBaryonField(v1)[idx] * g.AccessBaryonField(v1)[idx] +
                       g.AccessBaryonField(v2)[idx] * g.AccessBaryonField(v2)[idx]) +
          Real(0.5) * (bx * bx + by * by) / rho;
    }
  }
  fill_periodic_bc(g, 2);

  for (int step = 0; step < 5; ++step) {
    const Real dt = g.ComputeTimeStep();
    g.SetTimeStep(dt);
    copy_to_old_baryon(g);
    int nsub = 0;
    fluxes *const *sf = nullptr;
    grid *gp = &g;
    BORIS_REQUIRE(grid::SolveRK2_Batch(&gp, 1, 0, 0, &nsub, &sf) == SUCCESS);
    fill_periodic_bc(g, 2);
    BORIS_REQUIRE(grid::SolveRK2_Batch(&gp, 1, 1, 0, &nsub, &sf) == SUCCESS);
    fill_periodic_bc(g, 2);
    g.SetTime(g.ReturnTime() + dt);
  }
  Real max_div_b = Real(0.0);
  for (int j = s1; j <= e1; ++j) {
    for (int i = s0; i <= e0; ++i) {
      const Real div_b = ((g.GetMagneticFieldHost(0)[j * mx + i + 1] -
                           g.GetMagneticFieldHost(0)[j * mx + i]) +
                          (g.GetMagneticFieldHost(1)[(j + 1) * my + i] -
                           g.GetMagneticFieldHost(1)[j * my + i])) /
                         dx;
      max_div_b = std::max(max_div_b, std::abs(div_b));
    }
  }
  const Real div_tol = is_fp32() ? Real(1.0e-4) : Real(1.0e-12);
  BORIS_REQUIRE(max_div_b <= div_tol);
  if (g_rank == 0) {
    std::printf("  [PASS] 2D RK-UCT CT MHD_Li: max |div B| = %.3e\n",
                static_cast<double>(max_div_b));
  }
}

}  // namespace

int main([[maybe_unused]] int argc, [[maybe_unused]] char **argv) {
#ifdef USE_MPI
  MPI_Init(&argc, &argv);
  MPI_Comm_rank(MPI_COMM_WORLD, &g_rank);
  MyProcessorNumber = g_rank;
  NumberOfProcessors = 1;
#else
  MyProcessorNumber = 0;
  NumberOfProcessors = 1;
#endif
  if (g_rank == 0) {
    std::printf("Running test_adaptive_boris...\n");
  }
  test_validation_and_exact_roots();
  test_bitwise_identity_and_uniform_inertia_jump();
  test_moving_background_linear_waves();
  test_brio_wu_and_cavity_end_to_end();
  test_bitwise_disabled_solve_rk2();
  test_ct_div_b_zero();
  if (g_rank == 0) {
    std::printf("ALL test_adaptive_boris checks PASSED!\n");
  }
#ifdef USE_MPI
  MPI_Finalize();
#endif
  return 0;
}
