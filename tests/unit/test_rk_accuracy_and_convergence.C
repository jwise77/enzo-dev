/***********************************************************************
/
/  UNIT TEST: 1D LINEAR ACOUSTIC WAVE CONVERGENCE, CONSERVATION & CONTACT
/             EXACTNESS FOR HD_RK (PLM, PPM, WENO3, WENO5, PPM5) & PPM_DE
/
/  Verifies:
/    - 1D periodic linear acoustic wave convergence over 1 full period:
/        * PPM_DE (TwoShock & HLLC)
/        * HD_RK PLM (RK2 -> 2nd order)
/        * HD_RK PPM (RK2 -> 2nd order, SSPRK3 -> 3rd order)
/        * HD_RK WENO3, WENO5, PPM5 (reference benchmarks)
/    - 1D reflecting-wall exact mass and total-energy conservation for
/      HD_RK PLM and PPM (guards against boundary-stencil flux asymmetry)
/    - Stationary contact discontinuity (Toro-6) exact preservation under
/      HLLC for HD_RK PLM and PPM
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

#include "EnzoTestHelpers.h"
#include "HPRefinementParameters.h"

int SetDefaultGlobalValues(TopGridData &MetaData);
int ReadParameterFile(FILE *fptr, TopGridData &MetaData, Real *Initialdt);
void InitializeRadiativeTransferFields(TopGridData *MetaData);
void my_exit(int status) {
  std::exit(status);
}

namespace {

constexpr double kTwoPi = 6.283185307179586476925286766559;

void init_1d_globals(TopGridData &meta, int n_active, int ngh) {
  SetDefaultGlobalValues(meta);
  meta.TopGridRank = 1;
  meta.TopGridDims[0] = n_active;
  meta.TopGridDims[1] = 1;
  meta.TopGridDims[2] = 1;
  meta.LeftFaceBoundaryCondition[0] = periodic;
  meta.RightFaceBoundaryCondition[0] = periodic;
  DomainLeftEdge[0] = FLOAT(0.0);
  DomainRightEdge[0] = FLOAT(1.0);
  ComovingCoordinates = 0;
  SelfGravity = 0;
  ExternalGravity = 0;
  UniformGravity = 0;
  PointSourceGravity = 0;
  RadiativeCooling = 0;
  MultiSpecies = 0;
  NSpecies = 0;
  NColor = 0;
  NoMultiSpeciesButColors = 0;
  MetalCooling = 0;
  DualEnergyFormalism = 0;
  FluxCorrection = 0;
  UseSGSModel = 0;
  UseDrivingField = 0;
  UseGasDrag = 0;
  UseMagneticSupernovaFeedback = 0;
  StellarWindFeedback = 0;
  CRModel = 0;
  EOSType = 0;
  NumberOfGhostZones = ngh;
  Gamma = Real(5.0 / 3.0);
  DensityFloor = Real(1.0e-20);
  TemperatureFloor = Real(1.0e-10);
  Mu = Real(0.6);
  Theta_Limiter = Real(1.5);
  TimeStepping = 2;
  HPParams.use_char_projection = -1;
  HPParams.use_transverse_laplacian = 0;
  HPParams.use_fofc = 0;
  HPParams.use_ppm_flattening = 0;
  OutputOnDensity = 0;
  StopFirstTimeAtDensity = Real(0.0);
  StopFirstTimeAtMetalEnrichedDensity = Real(0.0);
}

void fill_periodic_ghosts_1d(Real *field, int n_active, int ngh) {
  for (int i = 0; i < ngh; ++i) {
    field[i] = field[i + n_active];
    field[ngh + n_active + i] = field[ngh + i];
  }
}

void fill_reflecting_ghosts_1d(Real *field, int n_active, int ngh, bool flip_sign) {
  const Real sgn = flip_sign ? Real(-1.0) : Real(1.0);
  for (int i = 0; i < ngh; ++i) {
    field[ngh - 1 - i] = sgn * field[ngh + i];
    field[ngh + n_active + i] = sgn * field[ngh + n_active - 1 - i];
  }
}

void setup_1d_grid(grid &g, int n_active, int ngh, int ppm_diff, int ppm_flat, int ppm_steep) {
  int dims[3] = {n_active + 2 * ngh, 1, 1};
  FLOAT left[3] = {FLOAT(0.0), FLOAT(0.0), FLOAT(0.0)};
  FLOAT right[3] = {FLOAT(1.0), FLOAT(1.0), FLOAT(1.0)};
  g.SetProcessorNumber(MyProcessorNumber);
  g.PrepareGrid(1, dims, left, right, 0);
  g.SetTime(FLOAT(0.0));
  g.SetHydroParameters(Real(0.4), ppm_flat, ppm_diff, ppm_steep);
  int ftypes[5] = {Density, TotalEnergy, Velocity1, Velocity2, Velocity3};
  ENZO_TEST_REQUIRE(g.AddFields(ftypes, 5) == SUCCESS);
  g.CopyBaryonFieldToOldBaryonField();
}

double run_acoustic_wave_1d(int hydro_method, int recon, int riemann, int time_stepping,
                            int n_active, double cfl, int char_proj = -1, int ppm_steep = 1) {
  const int ngh = 3;
  TopGridData meta;
  init_1d_globals(meta, n_active, ngh);
  HydroMethod = hydro_method;
  ReconstructionMethod = recon;
  RiemannSolver = riemann;
  TimeStepping = time_stepping;
  HPParams.use_char_projection = char_proj;

  grid g;
  setup_1d_grid(g, n_active, ngh, /*ppm_diff=*/0, /*ppm_flat=*/0, ppm_steep);

  const double gamma_d = 5.0 / 3.0;
  const double rho0 = 1.0;
  const double p0 = 1.0 / gamma_d; /* cs = sqrt(gamma * p0 / rho0) = 1.0 */
  const double cs0 = 1.0;
  const double amp = (sizeof(Real) == 4) ? 1.0e-3 : 1.0e-7;
  const double dx = 1.0 / static_cast<double>(n_active);

  Real *rho = g.AccessDensity();
  Real *etot = g.AccessTotalEnergy();
  Real *vx = g.AccessVelocity1();
  std::vector<double> rho_init(static_cast<std::size_t>(n_active));

  for (int i = 0; i < n_active; ++i) {
    const double x0 = static_cast<double>(i) * dx;
    const double s_avg = -(std::cos(kTwoPi * (x0 + dx)) - std::cos(kTwoPi * x0)) / (kTwoPi * dx);
    const double r = rho0 * (1.0 + amp * s_avg);
    const double v = cs0 * amp * s_avg;
    const double p = p0 * (1.0 + gamma_d * amp * s_avg);
    const double e = p / ((gamma_d - 1.0) * r) + 0.5 * v * v;
    rho[ngh + i] = static_cast<Real>(r);
    vx[ngh + i] = static_cast<Real>(v);
    etot[ngh + i] = static_cast<Real>(e);
    rho_init[static_cast<std::size_t>(i)] = r;
  }

  /* Evolve exactly 1 period T = 1.0 / cs0 = 1.0 with uniform fixed dt. */
  const int nsteps = std::max(1, static_cast<int>(std::ceil(1.0 / (cfl * dx))));
  const double dt = 1.0 / static_cast<double>(nsteps);
  g.SetTimeStep(static_cast<Real>(dt));

  grid *gp = &g;
  int nsub = 0;
  fluxes **sf = nullptr;

  for (int step = 0; step < nsteps; ++step) {
    g.CopyBaryonFieldToOldBaryonField();
    if (hydro_method == PPM_DirectEuler) {
      g.RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
      fill_periodic_ghosts_1d(rho, n_active, ngh);
      fill_periodic_ghosts_1d(vx, n_active, ngh);
      fill_periodic_ghosts_1d(etot, n_active, ngh);
      ENZO_TEST_REQUIRE(g.SolveHydroEquations(step, 0, nullptr, 0) == SUCCESS);
    } else {
      const int nstages = (time_stepping == 3) ? 3 : ((time_stepping == 1) ? 1 : 2);
      for (int st = 0; st < nstages; ++st) {
        g.RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
        fill_periodic_ghosts_1d(rho, n_active, ngh);
        fill_periodic_ghosts_1d(vx, n_active, ngh);
        fill_periodic_ghosts_1d(etot, n_active, ngh);
        ENZO_TEST_REQUIRE(grid::SolveRK2_Batch(&gp, 1, st, 0, &nsub, &sf) == SUCCESS);
      }
    }
    g.SetTime(static_cast<FLOAT>((step + 1) * dt));
  }

  g.RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
  double l1 = 0.0;
  for (int i = 0; i < n_active; ++i) {
    l1 += std::fabs(static_cast<double>(rho[ngh + i]) - rho_init[static_cast<std::size_t>(i)]);
  }
  return l1 / static_cast<double>(n_active);
}

/* Exact nonlinear 1D periodic entropy wave (rho = 1 + A*sin(2*pi*(x - v0*t)), v = v0, P = const)
   has zero nonlinear steepening at any amplitude A, isolating pure spatial order p = 2..5
   when dt is scaled as h^(p/3) under SSPRK3. */
double run_entropy_wave_1d(int recon, int riemann, int time_stepping, int n_active, int nsteps) {
  const int ngh = 3;
  TopGridData meta;
  init_1d_globals(meta, n_active, ngh);
  HydroMethod = HD_RK;
  ReconstructionMethod = recon;
  RiemannSolver = riemann;
  TimeStepping = time_stepping;

  grid g;
  setup_1d_grid(g, n_active, ngh, /*ppm_diff=*/0, /*ppm_flat=*/0, /*ppm_steep=*/0);

  const double gamma_d = 5.0 / 3.0;
  const double v0 = 1.0;
  const double p0 = 1.0 / gamma_d;
  const double amp = 0.05;
  const double dx = 1.0 / static_cast<double>(n_active);

  Real *rho = g.AccessDensity();
  Real *etot = g.AccessTotalEnergy();
  Real *vx = g.AccessVelocity1();
  std::vector<double> rho_init(static_cast<std::size_t>(n_active));

  for (int i = 0; i < n_active; ++i) {
    const double x0 = static_cast<double>(i) * dx;
    const double s_avg = -(std::cos(kTwoPi * (x0 + dx)) - std::cos(kTwoPi * x0)) / (kTwoPi * dx);
    const double r = 1.0 + amp * s_avg;
    const double e = p0 / ((gamma_d - 1.0) * r) + 0.5 * v0 * v0;
    rho[ngh + i] = static_cast<Real>(r);
    vx[ngh + i] = static_cast<Real>(v0);
    etot[ngh + i] = static_cast<Real>(e);
    rho_init[static_cast<std::size_t>(i)] = r;
  }

  const double dt = 1.0 / static_cast<double>(nsteps);
  g.SetTimeStep(static_cast<Real>(dt));
  grid *gp = &g;
  int nsub = 0;
  fluxes **sf = nullptr;
  const int nstages = (time_stepping == 3) ? 3 : ((time_stepping == 1) ? 1 : 2);

  for (int step = 0; step < nsteps; ++step) {
    g.CopyBaryonFieldToOldBaryonField();
    for (int st = 0; st < nstages; ++st) {
      g.RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
      fill_periodic_ghosts_1d(rho, n_active, ngh);
      fill_periodic_ghosts_1d(vx, n_active, ngh);
      fill_periodic_ghosts_1d(etot, n_active, ngh);
      ENZO_TEST_REQUIRE(grid::SolveRK2_Batch(&gp, 1, st, 0, &nsub, &sf) == SUCCESS);
    }
    g.SetTime(static_cast<FLOAT>((step + 1) * dt));
  }

  g.RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
  double l1 = 0.0;
  for (int i = 0; i < n_active; ++i) {
    l1 += std::fabs(static_cast<double>(rho[ngh + i]) - rho_init[static_cast<std::size_t>(i)]);
  }
  return l1 / static_cast<double>(n_active);
}

void test_pure_spatial_theoretical_convergence() {
  if (sizeof(Real) == 4) {
    return; /* FP32 roundoff floor (~1e-6) masks 4th/5th-order spatial rates at N=64. */
  }
  struct Case {
    const char *name;
    int recon;
    double spatial_order;
    int base_steps_n16;
    double min_rate;
  };
  const Case cases[] = {
      {"RK_PLM_spatial", PLM, 2.0, 128, 1.85},     {"RK_WENO3_spatial", WENO3, 3.0, 256, 2.95},
      {"RK_PPM_spatial", PPM, 4.0, 256, 3.90},     {"RK_PPM5_spatial", PPM5, 5.0, 400, 4.85},
      {"RK_WENO5_spatial", WENO5, 5.0, 400, 4.85},
  };
  const int Ns[3] = {16, 32, 64};
  std::printf("\n=== 1D Pure Spatial Convergence (Entropy Wave, T=1, SSPRK3 dt ~ h^(p/3)) ===\n");
  std::printf("%-18s  %10s  %10s  %10s   rate(16->32)  rate(32->64)\n", "Solver", "N=16", "N=32",
              "N=64");
  for (const auto &c : cases) {
    double errs[3] = {};
    for (int k = 0; k < 3; ++k) {
      const double scale = std::pow(static_cast<double>(Ns[k]) / 16.0, c.spatial_order / 3.0);
      const int nsteps = std::max(16, static_cast<int>(std::ceil(c.base_steps_n16 * scale)));
      errs[k] = run_entropy_wave_1d(c.recon, HLLC, /*time_stepping=*/3, Ns[k], nsteps);
    }
    const double r16_32 = std::log2(errs[0] / errs[1]);
    const double r32_64 = std::log2(errs[1] / errs[2]);
    std::printf("%-18s  %10.3e  %10.3e  %10.3e   %11.2f  %12.2f\n", c.name, errs[0], errs[1],
                errs[2], r16_32, r32_64);
    ENZO_TEST_REQUIRE(r32_64 >= c.min_rate);
  }
}

void test_linear_acoustic_wave_convergence() {
  struct Case {
    const char *name;
    int hydro;
    int recon;
    int riemann;
    int ts;
    double cfl;
    int char_proj;
    int ppm_steep;
    double min_rate;
  };
  const Case cases[] = {
      {"PPM_DE_TwoShock", PPM_DirectEuler, PPM, TwoShock, 2, 0.4, 0, 0, 1.90},
      {"PPM_DE_HLLC", PPM_DirectEuler, PPM, HLLC, 2, 0.4, 0, 0, 1.90},
      {"RK_PLM_HLLC_RK2", HD_RK, PLM, HLLC, 2, 0.3, 0, 0, 1.90},
      {"RK_PPM_HLLC_RK2", HD_RK, PPM, HLLC, 2, 0.3, 0, 1, 1.95},
      {"RK_PPM_HLLC_RK3", HD_RK, PPM, HLLC, 3, 0.3, 0, 1, 2.90},
      {"RK_WENO3_HLLC_RK3", HD_RK, WENO3, HLLC, 3, 0.3, 0, 0, 2.95},
      {"RK_PPM5_HLLC_RK3", HD_RK, PPM5, HLLC, 3, 0.3, 0, 0, 2.95},
      {"RK_WENO5_HLLC_RK3", HD_RK, WENO5, HLLC, 3, 0.3, 0, 0, 2.95},
  };
  const int Ns[4] = {16, 32, 64, 128};

  std::printf("\n=== 1D Linear Acoustic Wave Convergence (T=1, amp=%.0e) ===\n",
              (sizeof(Real) == 4) ? 1.0e-3 : 1.0e-7);
  std::printf("%-18s  %10s  %10s  %10s  %10s   rate(32->64)  rate(64->128)\n", "Solver", "N=16",
              "N=32", "N=64", "N=128");
  for (const auto &c : cases) {
    double errs[4] = {};
    for (int k = 0; k < 4; ++k) {
      errs[k] = run_acoustic_wave_1d(c.hydro, c.recon, c.riemann, c.ts, Ns[k], c.cfl, c.char_proj,
                                     c.ppm_steep);
    }
    const double r32_64 = std::log2(errs[1] / errs[2]);
    const double r64_128 = std::log2(errs[2] / errs[3]);
    std::printf("%-18s  %10.3e  %10.3e  %10.3e  %10.3e   %11.2f  %12.2f\n", c.name, errs[0],
                errs[1], errs[2], errs[3], r32_64, r64_128);
    ENZO_TEST_REQUIRE(std::isfinite(errs[3]) && errs[3] > 0.0);
    if (sizeof(Real) == 4) {
      /* In FP32 with amp=1e-3, O(A^2) nonlinear + accumulated float32 roundoff (~1e-5 over 1000+
         stages) dominates by N=32-128 for higher-order schemes; verify small error at N=32,64. */
      ENZO_TEST_REQUIRE(errs[1] < 5.0e-5 && errs[2] < 5.0e-5);
    } else {
      ENZO_TEST_REQUIRE(r64_128 >= c.min_rate);
    }
  }
}

/* 2D periodic oblique nonlinear-flux entropy+shear wave:
     rho(x,y,t) = 1 + 0.1 * sin(2*pi*(x - u0*t)) * cos(2*pi*(y - v0*t))
     vx = u0, vy = v0, P = 1/gamma
   Exact nonlinear solution of the 2D Euler equations; tests genuine 2D multi-dimensional
   finite-volume spatial convergence (O(h^4) for WENO5/PPM5 with HPUseTransverseLaplacian=1
   and O(h^3) for WENO3). */
void fill_periodic_ghosts_2d(Real *field, int nx, int ny, int ngh) {
  const int d0 = nx + 2 * ngh;
  for (int j = ngh; j < ngh + ny; ++j) {
    Real *row = field + static_cast<std::size_t>(j) * static_cast<std::size_t>(d0);
    for (int i = 0; i < ngh; ++i) {
      row[i] = row[i + nx];
      row[ngh + nx + i] = row[ngh + i];
    }
  }
  for (int j = 0; j < ngh; ++j) {
    Real *lo_dst = field + static_cast<std::size_t>(j) * static_cast<std::size_t>(d0);
    const Real *lo_src = field + static_cast<std::size_t>(j + ny) * static_cast<std::size_t>(d0);
    std::memcpy(lo_dst, lo_src, static_cast<std::size_t>(d0) * sizeof(Real));
    Real *hi_dst = field + static_cast<std::size_t>(ngh + ny + j) * static_cast<std::size_t>(d0);
    const Real *hi_src = field + static_cast<std::size_t>(ngh + j) * static_cast<std::size_t>(d0);
    std::memcpy(hi_dst, hi_src, static_cast<std::size_t>(d0) * sizeof(Real));
  }
}

double run_oblique_2d_wave(int recon, int trans_lap, int n_active, int nsteps) {
  const int ngh = 3;
  TopGridData meta;
  init_1d_globals(meta, n_active, ngh);
  meta.TopGridRank = 2;
  meta.TopGridDims[0] = n_active;
  meta.TopGridDims[1] = n_active;
  meta.LeftFaceBoundaryCondition[1] = periodic;
  meta.RightFaceBoundaryCondition[1] = periodic;
  DomainLeftEdge[1] = FLOAT(0.0);
  DomainRightEdge[1] = FLOAT(1.0);
  HydroMethod = HD_RK;
  ReconstructionMethod = recon;
  RiemannSolver = HLLC;
  TimeStepping = 3;
  HPParams.use_transverse_laplacian = trans_lap;

  grid g;
  int dims[3] = {n_active + 2 * ngh, n_active + 2 * ngh, 1};
  FLOAT left[3] = {FLOAT(0.0), FLOAT(0.0), FLOAT(0.0)};
  FLOAT right[3] = {FLOAT(1.0), FLOAT(1.0), FLOAT(1.0)};
  g.SetProcessorNumber(MyProcessorNumber);
  g.PrepareGrid(2, dims, left, right, 0);
  g.SetTime(FLOAT(0.0));
  g.SetHydroParameters(Real(0.4), 0, 0, 0);
  int ftypes[5] = {Density, TotalEnergy, Velocity1, Velocity2, Velocity3};
  ENZO_TEST_REQUIRE(g.AddFields(ftypes, 5) == SUCCESS);

  const double gamma_d = 5.0 / 3.0;
  const double u0 = 1.0, v0 = 1.0;
  const double p0 = 1.0 / gamma_d;
  const double amp = 0.1;
  const double dx = 1.0 / static_cast<double>(n_active);
  const int d0 = dims[0];

  Real *rho = g.AccessDensity();
  Real *etot = g.AccessTotalEnergy();
  Real *vx = g.AccessVelocity1();
  Real *vy = g.AccessVelocity2();
  Real *vz = g.AccessVelocity3();
  std::vector<double> rho_init(static_cast<std::size_t>(n_active * n_active));

  /* Exact 2D cell averages of sin(2*pi*x)*cos(2*pi*y) = <sin(2*pi*x)>_x * <cos(2*pi*y)>_y. */
  for (int j = 0; j < n_active; ++j) {
    const double y0 = static_cast<double>(j) * dx;
    const double cy = (std::sin(kTwoPi * (y0 + dx)) - std::sin(kTwoPi * y0)) / (kTwoPi * dx);
    for (int i = 0; i < n_active; ++i) {
      const double x0 = static_cast<double>(i) * dx;
      const double sx = -(std::cos(kTwoPi * (x0 + dx)) - std::cos(kTwoPi * x0)) / (kTwoPi * dx);
      const double r = 1.0 + amp * sx * cy;
      const double e = p0 / ((gamma_d - 1.0) * r) + 0.5 * (u0 * u0 + v0 * v0);
      const std::size_t idx = static_cast<std::size_t>(ngh + j) * static_cast<std::size_t>(d0) +
                              static_cast<std::size_t>(ngh + i);
      rho[idx] = static_cast<Real>(r);
      vx[idx] = static_cast<Real>(u0);
      vy[idx] = static_cast<Real>(v0);
      vz[idx] = Real(0.0);
      etot[idx] = static_cast<Real>(e);
      rho_init[static_cast<std::size_t>(j * n_active + i)] = r;
    }
  }
  g.CopyBaryonFieldToOldBaryonField();

  const double T = 0.25;
  const double dt = T / static_cast<double>(nsteps);
  g.SetTimeStep(static_cast<Real>(dt));
  grid *gp = &g;
  int nsub = 0;
  fluxes **sf = nullptr;

  for (int step = 0; step < nsteps; ++step) {
    g.CopyBaryonFieldToOldBaryonField();
    for (int st = 0; st < 3; ++st) {
      g.RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
      fill_periodic_ghosts_2d(rho, n_active, n_active, ngh);
      fill_periodic_ghosts_2d(vx, n_active, n_active, ngh);
      fill_periodic_ghosts_2d(vy, n_active, n_active, ngh);
      fill_periodic_ghosts_2d(vz, n_active, n_active, ngh);
      fill_periodic_ghosts_2d(etot, n_active, n_active, ngh);
      ENZO_TEST_REQUIRE(grid::SolveRK2_Batch(&gp, 1, st, 0, &nsub, &sf) == SUCCESS);
    }
    g.SetTime(static_cast<FLOAT>((step + 1) * dt));
  }

  /* Compare against exact shifted 2D cell average at t = T = 0.25 (shifted by u0*T = 0.25). */
  g.RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
  double l1 = 0.0;
  for (int j = 0; j < n_active; ++j) {
    const double y0 = static_cast<double>(j) * dx - v0 * T;
    const double cy = (std::sin(kTwoPi * (y0 + dx)) - std::sin(kTwoPi * y0)) / (kTwoPi * dx);
    for (int i = 0; i < n_active; ++i) {
      const double x0 = static_cast<double>(i) * dx - u0 * T;
      const double sx = -(std::cos(kTwoPi * (x0 + dx)) - std::cos(kTwoPi * x0)) / (kTwoPi * dx);
      const double r_ex = 1.0 + amp * sx * cy;
      const std::size_t idx = static_cast<std::size_t>(ngh + j) * static_cast<std::size_t>(d0) +
                              static_cast<std::size_t>(ngh + i);
      l1 += std::fabs(static_cast<double>(rho[idx]) - r_ex);
    }
  }
  return l1 / static_cast<double>(n_active * n_active);
}

void test_2d_oblique_convergence() {
  if (sizeof(Real) == 4) {
    return;
  }
  struct Case {
    const char *name;
    int recon;
    int trans_lap;
    double order;
    int base_n16;
    double min_rate;
  };
  const Case cases[] = {
      {"2D_WENO3_1Dquad", WENO3, 0, 3.0, 24, 2.85},
      {"2D_PPM5_4thQuad", PPM5, 1, 4.0, 32, 3.85},
      {"2D_WENO5_4thQuad", WENO5, 1, 4.0, 32, 3.85},
  };
  const int Ns[3] = {16, 32, 64};
  std::printf("\n=== 2D Oblique Wave Spatial Convergence (T=0.25, SSPRK3) ===\n");
  std::printf("%-18s  %10s  %10s  %10s   rate(16->32)  rate(32->64)\n", "Solver", "N=16", "N=32",
              "N=64");
  for (const auto &c : cases) {
    double errs[3] = {};
    for (int k = 0; k < 3; ++k) {
      const double scale = std::pow(static_cast<double>(Ns[k]) / 16.0, c.order / 3.0);
      const int nsteps = std::max(8, static_cast<int>(std::ceil(c.base_n16 * scale)));
      errs[k] = run_oblique_2d_wave(c.recon, c.trans_lap, Ns[k], nsteps);
    }
    const double r16_32 = std::log2(errs[0] / errs[1]);
    const double r32_64 = std::log2(errs[1] / errs[2]);
    std::printf("%-18s  %10.3e  %10.3e  %10.3e   %11.2f  %12.2f\n", c.name, errs[0], errs[1],
                errs[2], r16_32, r32_64);
    ENZO_TEST_REQUIRE(r32_64 >= c.min_rate);
  }
}

void test_reflecting_wall_conservation() {
  const int n_active = 64;
  const int ngh = 3;
  const int recons[5] = {PLM, PPM, WENO3, PPM5, WENO5};
  const char *names[5] = {"RK_PLM_HLLC", "RK_PPM_HLLC", "RK_WENO3_HLLC", "RK_PPM5_HLLC",
                          "RK_WENO5_HLLC"};

  for (int r = 0; r < 5; ++r) {
    TopGridData meta;
    init_1d_globals(meta, n_active, ngh);
    HydroMethod = HD_RK;
    ReconstructionMethod = recons[r];
    RiemannSolver = HLLC;
    TimeStepping = (recons[r] == PLM || recons[r] == PPM) ? 2 : 3;
    HPParams.use_fofc = 1;

    grid g;
    setup_1d_grid(g, n_active, ngh, /*ppm_diff=*/1, /*ppm_flat=*/1, /*ppm_steep=*/1);
    Real *rho = g.AccessDensity();
    Real *etot = g.AccessTotalEnergy();
    Real *vx = g.AccessVelocity1();
    const double gm1 = 2.0 / 3.0;
    double mass0 = 0.0, ener0 = 0.0;
    for (int i = 0; i < n_active; ++i) {
      const double x = (static_cast<double>(i) + 0.5) / static_cast<double>(n_active);
      const double d = (x < 0.5) ? 1.0 : 0.125;
      const double p = (x < 0.5) ? 1.0 : 0.1;
      const double v = 0.25 * std::sin(kTwoPi * x);
      const double e = p / (gm1 * d) + 0.5 * v * v;
      rho[ngh + i] = static_cast<Real>(d);
      vx[ngh + i] = static_cast<Real>(v);
      etot[ngh + i] = static_cast<Real>(e);
      mass0 += d;
      ener0 += d * e;
    }

    g.SetTimeStep(Real(0.002));
    grid *gp = &g;
    int nsub = 0;
    fluxes **sf = nullptr;
    const int nstages = (TimeStepping == 3) ? 3 : 2;
    for (int step = 0; step < 50; ++step) {
      g.CopyBaryonFieldToOldBaryonField();
      for (int st = 0; st < nstages; ++st) {
        g.RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
        fill_reflecting_ghosts_1d(rho, n_active, ngh, false);
        fill_reflecting_ghosts_1d(vx, n_active, ngh, true);
        fill_reflecting_ghosts_1d(etot, n_active, ngh, false);
        ENZO_TEST_REQUIRE(grid::SolveRK2_Batch(&gp, 1, st, 0, &nsub, &sf) == SUCCESS);
      }
    }
    g.RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
    double mass1 = 0.0, ener1 = 0.0;
    for (int i = 0; i < n_active; ++i) {
      const double d = static_cast<double>(rho[ngh + i]);
      mass1 += d;
      ener1 += d * static_cast<double>(etot[ngh + i]);
    }
    const double dm = std::fabs(mass1 - mass0) / mass0;
    const double de = std::fabs(ener1 - ener0) / ener0;
    std::printf("  [PASS] Reflecting conservation %s (FOFC+Lapidus): dM/M=%.3e dE/E=%.3e\n",
                names[r], dm, de);
    const double tol = (sizeof(Real) == 4) ? 1.0e-5 : 1.0e-12;
    ENZO_TEST_REQUIRE(dm < tol);
    ENZO_TEST_REQUIRE(de < tol);
  }
}

void test_stationary_contact_exactness() {
  const int n_active = 64;
  const int ngh = 3;
  const int recons[5] = {PLM, PPM, WENO3, PPM5, WENO5};
  const char *names[5] = {"RK_PLM_HLLC", "RK_PPM_HLLC", "RK_WENO3_HLLC", "RK_PPM5_HLLC",
                          "RK_WENO5_HLLC"};

  for (int r = 0; r < 5; ++r) {
    TopGridData meta;
    init_1d_globals(meta, n_active, ngh);
    HydroMethod = HD_RK;
    ReconstructionMethod = recons[r];
    RiemannSolver = HLLC;
    TimeStepping = 2;

    grid g;
    setup_1d_grid(g, n_active, ngh, /*ppm_diff=*/0, /*ppm_flat=*/0, /*ppm_steep=*/1);
    Real *rho = g.AccessDensity();
    Real *etot = g.AccessTotalEnergy();
    Real *vx = g.AccessVelocity1();
    const double gm1 = 2.0 / 3.0;
    std::vector<double> rho0(static_cast<std::size_t>(n_active));
    for (int i = 0; i < n_active; ++i) {
      const double d = (i < n_active / 2) ? 1.4 : 1.0;
      const double p = 1.0;
      rho[ngh + i] = static_cast<Real>(d);
      vx[ngh + i] = Real(0.0);
      etot[ngh + i] = static_cast<Real>(p / (gm1 * d));
      rho0[static_cast<std::size_t>(i)] = d;
    }

    g.SetTimeStep(Real(0.002));
    grid *gp = &g;
    int nsub = 0;
    fluxes **sf = nullptr;
    for (int step = 0; step < 50; ++step) {
      g.CopyBaryonFieldToOldBaryonField();
      for (int st = 0; st < 2; ++st) {
        g.RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
        fill_reflecting_ghosts_1d(rho, n_active, ngh, false);
        fill_reflecting_ghosts_1d(vx, n_active, ngh, true);
        fill_reflecting_ghosts_1d(etot, n_active, ngh, false);
        ENZO_TEST_REQUIRE(grid::SolveRK2_Batch(&gp, 1, st, 0, &nsub, &sf) == SUCCESS);
      }
    }
    g.RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
    double max_err = 0.0;
    for (int i = 0; i < n_active; ++i) {
      max_err = std::max(max_err, std::fabs(static_cast<double>(rho[ngh + i]) -
                                            rho0[static_cast<std::size_t>(i)]));
    }
    std::printf("  [PASS] Stationary contact %s: max|drho|=%.3e\n", names[r], max_err);
    const double tol = (sizeof(Real) == 4) ? 1.0e-6 : 1.0e-13;
    ENZO_TEST_REQUIRE(max_err < tol);
  }
}

void test_hp_param_defaults_and_overrides() {
  /* 1. Default HPCharacteristicProjection == -1 (auto: 1 for ideal HD_RK, 0 for MHD_RK),
        and HasNonDefaultHPParams remains false until explicitly overridden. */
  enzo::hp::HPRefinementParams hp;
  enzo::hp::SetDefaultHPParams(hp);
  ENZO_TEST_REQUIRE(hp.use_char_projection == -1);
  ENZO_TEST_REQUIRE(!enzo::hp::HasNonDefaultHPParams(hp));
  ENZO_TEST_REQUIRE(
      enzo::hp::effective_char_projection(hp, /*is_mhd=*/false, 0, Real(5.0 / 3.0), PPM) == 1);
  ENZO_TEST_REQUIRE(
      enzo::hp::effective_char_projection(hp, /*is_mhd=*/true, 0, Real(5.0 / 3.0), PPM) == 0);

  ENZO_TEST_REQUIRE(enzo::hp::ReadHPParamLine("HPCharacteristicProjection = 0\n", hp));
  ENZO_TEST_REQUIRE(hp.use_char_projection == 0);
  ENZO_TEST_REQUIRE(enzo::hp::HasNonDefaultHPParams(hp));
  ENZO_TEST_REQUIRE(
      enzo::hp::effective_char_projection(hp, /*is_mhd=*/false, 0, Real(5.0 / 3.0), PPM) == 0);

  ENZO_TEST_REQUIRE(enzo::hp::ReadHPParamLine("HPCharacteristicProjection = 1\n", hp));
  ENZO_TEST_REQUIRE(hp.use_char_projection == 1);
  ENZO_TEST_REQUIRE(enzo::hp::HasNonDefaultHPParams(hp));
  ENZO_TEST_REQUIRE(
      enzo::hp::effective_char_projection(hp, /*is_mhd=*/true, 0, Real(5.0 / 3.0), PPM) == 1);

  ENZO_TEST_REQUIRE(enzo::hp::ReadHPParamLine("HPCharacteristicProjection = -1\n", hp));
  ENZO_TEST_REQUIRE(hp.use_char_projection == -1);
  ENZO_TEST_REQUIRE(!enzo::hp::HasNonDefaultHPParams(hp));

  /* 2. required_ghosts_for_recon requests 4 ghosts for WENO5 & PPM5 when shock flattening is on. */
  hp.use_ppm_flattening = 0;
  hp.use_transverse_laplacian = 0;
  hp.use_fofc = 0;
  ENZO_TEST_REQUIRE(enzo::hp::required_ghosts_for_recon(WENO5, 0, 0, 0) == 3);
  ENZO_TEST_REQUIRE(enzo::hp::required_ghosts_for_recon(PPM5, 0, 0, 0) == 3);
  ENZO_TEST_REQUIRE(enzo::hp::required_active_ghosts(enzo::hp::kOrderHigh, hp) == 3);
  hp.use_ppm_flattening = 1;
  ENZO_TEST_REQUIRE(enzo::hp::required_ghosts_for_recon(WENO5, 0, 0, 1) == 4);
  ENZO_TEST_REQUIRE(enzo::hp::required_ghosts_for_recon(PPM5, 0, 0, 1) == 4);
  ENZO_TEST_REQUIRE(enzo::hp::required_active_ghosts(enzo::hp::kOrderHigh, hp) == 4);

  /* 3. HD_RK nonlinear shock-tube evolution: char_proj == -1 (auto) must match char_proj == 1
        bit-for-bit, while char_proj == 0 genuinely selects primitive reconstruction. */
  auto run_sod_rho = [](int recon, int char_proj) -> std::vector<Real> {
    constexpr int n_act = 48;
    constexpr int ngh = 3;
    TopGridData meta;
    init_1d_globals(meta, n_act, ngh);
    HydroMethod = HD_RK;
    ReconstructionMethod = recon;
    RiemannSolver = HLLC;
    TimeStepping = 2;
    HPParams.use_char_projection = char_proj;

    grid g;
    setup_1d_grid(g, n_act, ngh, /*ppm_diff=*/0, /*ppm_flat=*/1,
                  /*ppm_steep=*/(recon == PPM) ? 1 : 0);
    Real *rho = g.AccessDensity();
    Real *etot = g.AccessTotalEnergy();
    Real *vx = g.AccessVelocity1();
    const Real gm1 = Gamma - Real(1.0);
    for (int i = 0; i < n_act; ++i) {
      const bool left = (i < n_act / 2);
      const Real d = left ? Real(1.0) : Real(0.125);
      const Real p = left ? Real(1.0) : Real(0.1);
      const Real u = left ? Real(0.15) : Real(-0.10);
      rho[ngh + i] = d;
      vx[ngh + i] = u;
      etot[ngh + i] = p / (gm1 * d) + Real(0.5) * u * u;
    }
    g.SetTimeStep(Real(0.004));
    grid *gp = &g;
    int nsub = 0;
    fluxes **sf = nullptr;
    for (int step = 0; step < 12; ++step) {
      g.CopyBaryonFieldToOldBaryonField();
      for (int st = 0; st < 2; ++st) {
        g.RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
        fill_reflecting_ghosts_1d(rho, n_act, ngh, false);
        fill_reflecting_ghosts_1d(vx, n_act, ngh, true);
        fill_reflecting_ghosts_1d(etot, n_act, ngh, false);
        ENZO_TEST_REQUIRE(grid::SolveRK2_Batch(&gp, 1, st, 0, &nsub, &sf) == SUCCESS);
      }
    }
    g.RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
    return std::vector<Real>(rho + ngh, rho + ngh + n_act);
  };

  for (int recon : {PPM, WENO5}) {
    const std::vector<Real> r_auto = run_sod_rho(recon, -1);
    const std::vector<Real> r_char = run_sod_rho(recon, 1);
    const std::vector<Real> r_prim = run_sod_rho(recon, 0);
    double max_auto_vs_char = 0.0;
    double max_char_vs_prim = 0.0;
    for (std::size_t i = 0; i < r_auto.size(); ++i) {
      max_auto_vs_char =
          std::max(max_auto_vs_char, std::fabs(static_cast<double>(r_auto[i] - r_char[i])));
      max_char_vs_prim =
          std::max(max_char_vs_prim, std::fabs(static_cast<double>(r_char[i] - r_prim[i])));
    }
    ENZO_TEST_REQUIRE(max_auto_vs_char == 0.0);
    ENZO_TEST_REQUIRE(max_char_vs_prim > 1.0e-5);
  }

  /* 4. ReadParameterFile resolves PPMSteepeningParameter == INT_UNDEFINED to 1 for both uniform
        RK-PPM and adaptive UseHPRefinement = 1 (HPMidOrderScheme = PPM), and 0 for PPM_DE. */
  auto parse_ppm_steep_default = [](const char *deck_body) -> int {
    TopGridData meta;
    SetDefaultGlobalValues(meta);
    Real init_dt = Real(0.0);
    FILE *fp = std::tmpfile();
    ENZO_TEST_REQUIRE(fp != nullptr);
    std::fputs(deck_body, fp);
    std::rewind(fp);
    ENZO_TEST_REQUIRE(ReadParameterFile(fp, meta, &init_dt) == SUCCESS);
    std::fclose(fp);
    return meta.PPMSteepeningParameter;
  };
  ENZO_TEST_REQUIRE(parse_ppm_steep_default("ProblemType = 1\n"
                                            "TopGridRank = 1\n"
                                            "TopGridDimensions = 32\n"
                                            "HydroMethod = 0\n") == 0);
  ENZO_TEST_REQUIRE(parse_ppm_steep_default("ProblemType = 1\n"
                                            "TopGridRank = 1\n"
                                            "TopGridDimensions = 32\n"
                                            "HydroMethod = 3\n"
                                            "ReconstructionMethod = 1\n") == 1);
  ENZO_TEST_REQUIRE(parse_ppm_steep_default("ProblemType = 1\n"
                                            "TopGridRank = 1\n"
                                            "TopGridDimensions = 32\n"
                                            "HydroMethod = 3\n"
                                            "ReconstructionMethod = 0\n"
                                            "UseHPRefinement = 1\n"
                                            "HPMidOrderScheme = 1\n") == 1);
  ENZO_TEST_REQUIRE(parse_ppm_steep_default("ProblemType = 1\n"
                                            "TopGridRank = 1\n"
                                            "TopGridDimensions = 32\n"
                                            "HydroMethod = 3\n"
                                            "ReconstructionMethod = 0\n"
                                            "UseHPRefinement = 1\n"
                                            "HPMidOrderScheme = 3\n") == 0);
  std::printf("  [PASS] test_hp_param_defaults_and_overrides\n");
}

}  // namespace

int main([[maybe_unused]] int argc, [[maybe_unused]] char **argv) {
#ifdef USE_MPI
  MPI_Init(&argc, &argv);
  MPI_Comm_rank(MPI_COMM_WORLD, &MyProcessorNumber);
  MPI_Comm_size(MPI_COMM_WORLD, &NumberOfProcessors);
#else
  MyProcessorNumber = 0;
  NumberOfProcessors = 1;
#endif
  debug = 0;
  test_linear_acoustic_wave_convergence();
  test_pure_spatial_theoretical_convergence();
  test_2d_oblique_convergence();
  test_reflecting_wall_conservation();
  test_stationary_contact_exactness();
  test_hp_param_defaults_and_overrides();
  std::printf("ALL test_rk_accuracy_and_convergence checks PASSED!\n");
#ifdef USE_MPI
  MPI_Finalize();
#endif
  return 0;
}
