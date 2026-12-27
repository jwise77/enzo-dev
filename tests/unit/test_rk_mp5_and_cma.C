/***********************************************************************
/
/  UNIT TEST: MP5 RECONSTRUCTION, ZHANG-SHU CMA LIMITER, & SPECIES FOFC
/
/  Covers:
/    - mp5_cell quartic exactness, scale invariance (1e-28 to 1e+10),
/      strict monotonicity on step/square/Shu-Osher, extremum retention
/    - 1D smooth advection (~5th order) & 2D isentropic vortex (4th-order
/      FV with HPUseTransverseLaplacian = 1) for MP5
/    - 3-way parity (CPU row / GPU fast / general FOFC) for Hydro
/      (CharProj = 0, 1) & Dedner MHD (HLLD), HPCellShockFallback = 1,
/      and UseHPRefinement = 1 with HPHighOrderScheme = 9
/    - Sharp multi-species + 30 passive EnzoChemicalRegistry elements
/      (including C, Si, Fe) + zero-metal vacuum exterior across WENO3,
/      WENO5, PPM5, MP5: non-negativity, exact 0.0 vacuum, sum(X_s)=1,
/      exact mass conservation (serial & 2-rank MPI), [C/Fe] invariance
/    - HPUseSpeciesFOFC = 1 & bit-level finiteness on CPU & mandatory
/      GPU offload (-fopenmp-target-fast), plus HP parameter validation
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
#include <new>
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

#include "EnzoDevicePool.h"
#include "EnzoHydroConfig.h"
#include "EnzoTarget.h"
#include "HPRefinementParameters.h"
#include "rk/RkFOFC.h"
#include "rk/RkKernels.h"
#include "rk/RkReconstructHP.h"
#include "rk/RkTypes.h"

int SetDefaultGlobalValues(TopGridData &MetaData);
void InitializeRadiativeTransferFields(TopGridData *MetaData);
void my_exit(int status) {
  std::exit(status);
}

namespace {

inline constexpr double kTwoPi = 6.283185307179586476925286766559;
inline constexpr double kRelTol = (sizeof(Real) == 4) ? 5.0e-5 : 1.0e-12;
inline constexpr double kSpeciesSumTol = (sizeof(Real) == 4) ? 1.0e-5 : 1.0e-13;
inline constexpr double kMassConsTol = (sizeof(Real) == 4) ? 2.0e-5 : 1.0e-12;

int g_failures = 0;

void CheckTrue(bool cond, const char *msg) {
  if (!cond) {
    std::fprintf(stderr, "FAIL: %s\n", msg);
    ++g_failures;
  }
}

void CheckNear(double got, double exp, double tol, const char *msg) {
  if (!std::isfinite(got) || std::fabs(got - exp) > tol) {
    std::fprintf(stderr, "FAIL: %s (got %.12e, exp %.12e, tol %.3e)\n", msg, got, exp, tol);
    ++g_failures;
  }
}

// Initializes global defaults for standalone RK Hydro/MHD unit-test grids.
void init_meta(TopGridData &meta, int rank, const int dims[3], bool is_mhd, int recon, int ngh) {
  SetDefaultGlobalValues(meta);
  meta.TopGridRank = rank;
  meta.TopGridDims[0] = dims[0];
  meta.TopGridDims[1] = (rank > 1) ? dims[1] : 1;
  meta.TopGridDims[2] = (rank > 2) ? dims[2] : 1;
  for (int d = 0; d < 3; ++d) {
    meta.LeftFaceBoundaryCondition[d] = periodic;
    meta.RightFaceBoundaryCondition[d] = periodic;
    DomainLeftEdge[d] = FLOAT(0.0);
    DomainRightEdge[d] = FLOAT(1.0);
  }
  HydroMethod = is_mhd ? MHD_RK : HD_RK;
  RiemannSolver = is_mhd ? HLLD : HLLC;
  ReconstructionMethod = recon;
  TimeStepping = 3;
  DualEnergyFormalism = 0;
  EOSType = 0;
  Gamma = Real(5.0 / 3.0);
  NumberOfGhostZones = ngh;
  MaxVelocityIndex = is_mhd ? 3 : rank;
  ComovingCoordinates = 0;
  SelfGravity = 0;
  ExternalGravity = 0;
  UniformGravity = 0;
  PointSourceGravity = 0;
  RadiativeCooling = 0;
  MultiSpecies = 0;
  NoMultiSpeciesButColors = 0;
  NSpecies = 0;
  NColor = 0;
  FluxCorrection = 0;
  UseSGSModel = 0;
  UseDrivingField = 0;
  UseGasDrag = 0;
  UseMagneticSupernovaFeedback = 0;
  StellarWindFeedback = 0;
  CRModel = 0;
  DensityFloor = Real(1.0e-20);
  TemperatureFloor = Real(1.0e-10);
  Mu = Real(0.6);
  Theta_Limiter = Real(1.5);
  DivBDampingLength = Real(1.0);
  C_h = Real(2.0);
  C_p = std::sqrt(Real(0.18) * DivBDampingLength * C_h);
  HighOrderParams = enzo::hydro::HighOrderSolverParams{};
  HPParams = enzo::hp::HPRefinementParams{};
  OutputOnDensity = 0;
  StopFirstTimeAtDensity = Real(0.0);
  StopFirstTimeAtMetalEnrichedDensity = Real(0.0);
}

// Fills periodic wrap-around ghost zones on a single grid host slab.
void fill_periodic_ghosts(grid *g, int ngh) {
  g->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
  const int rank = g->GetGridRank();
  const int d0 = g->GetGridDimension(0);
  const int d1 = g->GetGridDimension(1);
  const int d2 = g->GetGridDimension(2);
  const int n0 = d0 - 2 * ngh;
  const int n1 = (rank > 1) ? (d1 - 2 * ngh) : 1;
  const int n2 = (rank > 2) ? (d2 - 2 * ngh) : 1;
  const int nf = g->ReturnNumberOfBaryonFields();
  const std::size_t stride = static_cast<std::size_t>(g->GetBaryonFieldStride());
  Real *slab = g->GetBaryonSlabHost();
  for (int f = 0; f < nf; ++f) {
    Real *field = slab + static_cast<std::size_t>(f) * stride;
    for (int k = 0; k < d2; ++k) {
      const int ks = (rank > 2) ? (ngh + ((k - ngh) % n2 + n2) % n2) : 0;
      for (int j = 0; j < d1; ++j) {
        const int js = (rank > 1) ? (ngh + ((j - ngh) % n1 + n1) % n1) : 0;
        for (int i = 0; i < d0; ++i) {
          const int is = ngh + ((i - ngh) % n0 + n0) % n0;
          if (i != is || j != js || k != ks) {
            field[i + d0 * (j + d1 * k)] = field[is + d0 * (js + d1 * ks)];
          }
        }
      }
    }
  }
}

// Fills zero-gradient outflow ghost zones in x on a 1D grid host slab.
void fill_outflow_ghosts_1d(grid *g, int ngh) {
  g->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
  const int d0 = g->GetGridDimension(0);
  const int nf = g->ReturnNumberOfBaryonFields();
  const std::size_t stride = static_cast<std::size_t>(g->GetBaryonFieldStride());
  Real *slab = g->GetBaryonSlabHost();
  for (int f = 0; f < nf; ++f) {
    Real *field = slab + static_cast<std::size_t>(f) * stride;
    for (int i = 0; i < ngh; ++i) {
      field[i] = field[ngh];
      field[d0 - 1 - i] = field[d0 - 1 - ngh];
    }
  }
}

// Allocates a standalone periodic 1D/2D grid with specified field types and ghost depth.
grid *make_grid(int rank, const int nact[3], int ngh, const int *ftypes, int nfields,
                FLOAT left_edge[3], FLOAT right_edge[3]) {
  grid *g = new grid();
  int dims[3] = {1, 1, 1};
  for (int d = 0; d < rank; ++d) {
    dims[d] = nact[d] + 2 * ngh;
  }
  g->PrepareGrid(rank, dims, left_edge, right_edge, 0);
  g->SetHydroParameters(Real(0.4), 0, 0, 0);
  g->SetNumberOfBaryonFields(nfields);
  g->SetFieldTypes(nfields, ftypes);
  g->AllocateGrids();
  g->SetEffectiveGhostZones(ngh);
  return g;
}

// Advances one grid through a full SSP-RK stage sequence with periodic ghost refills.
void advance_one_step(grid *g, int ngh, Real dt, bool outflow_x = false) {
  g->SetTimeStep(dt);
  g->CopyBaryonFieldToOldBaryonField();
  const int nstages = enzo::rk::rk_stage_weights(TimeStepping, 0).final_stage + 1;
  grid *gs[1] = {g};
  for (int s = 0; s < nstages; ++s) {
    if (outflow_x) {
      fill_outflow_ghosts_1d(g, ngh);
    } else {
      fill_periodic_ghosts(g, ngh);
    }
    const int rc = grid::SolveRK2_Batch(gs, 1, s, 0, nullptr, nullptr);
    CheckTrue(rc == SUCCESS, "SolveRK2_Batch returned SUCCESS");
  }
  g->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
}

// ---- Test 1: mp5_cell & Zhang-Shu passive-scalar unit properties ----
void TestMP5CellUnitProperties() {
  using namespace enzo::rk::hp;
  // Exact quartic polynomial cell-average reproduction: P(x) = x^4 - 0.5*x^3 + 2*x^2 - 3*x + 5.
  auto poly_val = [](double x) {
    return x * x * x * x - 0.5 * x * x * x + 2.0 * x * x - 3.0 * x + 5.0;
  };
  auto poly_avg = [](double a, double b) {
    auto F = [](double x) {
      return 0.2 * x * x * x * x * x - 0.125 * x * x * x * x + (2.0 / 3.0) * x * x * x -
             1.5 * x * x + 5.0 * x;
    };
    return (F(b) - F(a)) / (b - a);
  };
  const double dx = 0.05;
  const double x0 = 1.0;
  // Verify quartic exactness on a monotone region where MP5 leaves the stencil unclipped.
  double qm2 = poly_avg(x0 - 2.5 * dx, x0 - 1.5 * dx);
  double qm1 = poly_avg(x0 - 1.5 * dx, x0 - 0.5 * dx);
  double q0 = poly_avg(x0 - 0.5 * dx, x0 + 0.5 * dx);
  double qp1 = poly_avg(x0 + 0.5 * dx, x0 + 1.5 * dx);
  double qp2 = poly_avg(x0 + 1.5 * dx, x0 + 2.5 * dx);
  double pl = 0.0, mr = 0.0;
  mp5_cell(qm2, qm1, q0, qp1, qp2, 0.0, pl, mr);
  CheckNear(pl, poly_val(x0 + 0.5 * dx), 1.0e-12, "MP5 quartic exactness right face");
  CheckNear(mr, poly_val(x0 - 0.5 * dx), 1.0e-12, "MP5 quartic exactness left face");

  // Scale invariance from 1e-28 to 1e+10 in double precision (and 1e-28f in float).
  const double scales[4] = {1.0e-28, 1.0e-12, 1.0, 1.0e+10};
  const double base_st[5] = {1.0, 1.2, 1.55, 2.1, 2.9};
  double ref_l = 0.0, ref_r = 0.0;
  mp5_cell(base_st[0], base_st[1], base_st[2], base_st[3], base_st[4], 0.0, ref_l, ref_r);
  for (double sc : scales) {
    double sl = 0.0, sr = 0.0;
    mp5_cell(sc * base_st[0], sc * base_st[1], sc * base_st[2], sc * base_st[3], sc * base_st[4],
             0.0, sl, sr);
    CheckNear(sl / sc, ref_l, 1.0e-13, "MP5 scale invariance right face");
    CheckNear(sr / sc, ref_r, 1.0e-13, "MP5 scale invariance left face");
  }
  {
    float fl = 0.0f, fr = 0.0f;
    const float sf = 1.0e-28f;
    mp5_cell(sf * 1.0f, sf * 1.2f, sf * 1.55f, sf * 2.1f, sf * 2.9f, 0.0f, fl, fr);
    CheckTrue(std::isfinite(fl) && std::fabs(fl / sf - static_cast<float>(ref_l)) < 1.0e-5f,
              "MP5 FP32 1e-28 scale invariance");
  }

  // Strict monotonicity on step, square wave, and Shu-Osher-like shock+sine profile.
  const double step[8] = {1.0, 1.0, 1.0, 1.0, 0.1, 0.1, 0.1, 0.1};
  for (int i = 2; i < 6; ++i) {
    mp5_cell(step[i - 2], step[i - 1], step[i], step[i + 1], step[i + 2], 0.0, pl, mr);
    CheckTrue(pl >= 0.1 - 1.0e-14 && pl <= 1.0 + 1.0e-14, "MP5 step right face bounded");
    CheckTrue(mr >= 0.1 - 1.0e-14 && mr <= 1.0 + 1.0e-14, "MP5 step left face bounded");
  }
  const double sq[10] = {0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0, 0.0, 0.0, 0.0};
  for (int i = 2; i < 8; ++i) {
    mp5_cell(sq[i - 2], sq[i - 1], sq[i], sq[i + 1], sq[i + 2], 0.0, pl, mr);
    CheckTrue(pl >= -1.0e-15 && pl <= 1.0 + 1.0e-15, "MP5 square wave right face bounded");
    CheckTrue(mr >= -1.0e-15 && mr <= 1.0 + 1.0e-15, "MP5 square wave left face bounded");
  }
  const double shuo[10] = {3.857, 3.857, 3.857, 1.0, 1.2, 0.8, 1.2, 0.8, 1.2, 0.8};
  for (int i = 2; i < 8; ++i) {
    mp5_cell(shuo[i - 2], shuo[i - 1], shuo[i], shuo[i + 1], shuo[i + 2], 0.0, pl, mr);
    const double lo = std::min({shuo[i - 2], shuo[i - 1], shuo[i], shuo[i + 1], shuo[i + 2]});
    const double hi = std::max({shuo[i - 2], shuo[i - 1], shuo[i], shuo[i + 1], shuo[i + 2]});
    CheckTrue(pl >= lo - 1.0e-12 && pl <= hi + 1.0e-12, "MP5 Shu-Osher right face bounded");
    CheckTrue(mr >= lo - 1.0e-12 && mr <= hi + 1.0e-12, "MP5 Shu-Osher left face bounded");
  }

  // Flattening collapse at flat_f = 1.0.
  mp5_cell(1.0, 0.5, 0.25, 0.125, 0.9, 1.0, pl, mr);
  CheckNear(pl, 0.25, 1.0e-15, "MP5 flat_f=1 collapses right face");
  CheckNear(mr, 0.25, 1.0e-15, "MP5 flat_f=1 collapses left face");

  // Smooth extremum preservation and ~5th-order empirical L2 convergence rate.
  double errs[2] = {};
  for (int k = 0; k < 2; ++k) {
    const int N = (k == 0) ? 32 : 64;
    const double h = 1.0 / static_cast<double>(N);
    std::vector<double> q(static_cast<std::size_t>(N));
    for (int i = 0; i < N; ++i) {
      const double a = static_cast<double>(i) * h;
      q[static_cast<std::size_t>(i)] =
          2.0 + (std::sin(kTwoPi * (a + h)) - std::sin(kTwoPi * a)) / (kTwoPi * h);
    }
    auto at = [&](int idx) { return q[static_cast<std::size_t>(((idx % N) + N) % N)]; };
    double sum2 = 0.0;
    for (int i = 0; i < N; ++i) {
      mp5_cell(at(i - 2), at(i - 1), at(i), at(i + 1), at(i + 2), 0.0, pl, mr);
      const double ex = 2.0 + std::cos(kTwoPi * static_cast<double>(i + 1) * h);
      sum2 += (pl - ex) * (pl - ex);
    }
    errs[k] = std::sqrt(sum2 / static_cast<double>(N));
  }
  const double rate = std::log2(errs[0] / errs[1]);
  std::printf("MP5 cell recon L2 rate (32->64): %.2f (err64=%.3e)\n", rate, errs[1]);
  CheckTrue(rate >= 4.7, "MP5 empirical L2 convergence rate >= 4.7");

  // Zhang-Shu + MP5 passive-scalar limiter checks.
  double vl = -0.3, vr = 1.5;
  limit_passive_scalar_cell_zhang_shu(0.0, 0.0, 0.0, 0.5, 1.0, vl, vr);
  CheckTrue(vl == 0.0 && vr == 0.0, "Zhang-Shu exact 0.0 preservation when q0==0");
  vl = 0.2;
  vr = 0.3;
  limit_passive_scalar_cell_zhang_shu(0.1, 0.2, std::numeric_limits<double>::quiet_NaN(), 0.2, 0.1,
                                      vl, vr);
  CheckTrue(vl == 0.0 && vr == 0.0, "Zhang-Shu zeros faces on NaN q0");
  vl = -1.0;
  vr = 5.0;
  limit_passive_scalar_cell_zhang_shu(0.0, 0.0, 0.01, 0.8, 1.0, vl, vr);
  const double qt = (6.0 * 0.01 - 0.5 * (vl + vr)) * 0.2;
  CheckTrue(vl >= 0.0 && vr >= 0.0 && qt >= -1.0e-15, "Zhang-Shu non-negative & GL mean >= 0");
  CheckTrue(vl <= 1.0 + 1.0e-15 && vr <= 1.0 + 1.0e-15, "Zhang-Shu upper bounded by q_hi5");

  // Zhang-Shu NaN neighbor guard (C3): must fall back to q0 without propagating NaN.
  const double d_nan = std::numeric_limits<double>::quiet_NaN();
  for (int pos = 0; pos < 4; ++pos) {
    double st[4] = {0.1, 0.2, 0.3, 0.4};
    st[pos] = d_nan;
    vl = 0.25;
    vr = 0.25;
    limit_passive_scalar_cell_zhang_shu(st[0], st[1], 0.22, st[2], st[3], vl, vr);
    CheckTrue(std::isfinite(vl) && std::isfinite(vr) && vl == 0.22 && vr == 0.22,
              "Zhang-Shu falls back to q0 on NaN stencil neighbor");
  }
  vl = d_nan;
  vr = 0.25;
  limit_passive_scalar_cell_zhang_shu(0.1, 0.2, 0.22, 0.3, 0.4, vl, vr);
  CheckTrue(std::isfinite(vl) && std::isfinite(vr) && vl == 0.22 && vr == 0.22,
            "Zhang-Shu falls back to q0 on NaN incoming face state");

  // FP32 trace-element PLM slope preservation (C4): no dql*dqr product underflow at 1e-25f.
  {
    const float sc = 1.0e-25f;
    const float sl_mc = plm_slope_limited(1.0f * sc, 2.0f * sc, 3.0f * sc, 1.5f);
    const float sl_vl = plm_vanleer_slope(1.0f * sc, 1.0f * sc);
    CheckTrue(std::isfinite(sl_mc) && std::fabs(sl_mc / sc - 1.0f) < 1.0e-5f,
              "plm_slope_limited FP32 1e-25f no product underflow");
    CheckTrue(std::isfinite(sl_vl) && std::fabs(sl_vl / sc - 1.0f) < 1.0e-5f,
              "plm_vanleer_slope FP32 1e-25f no product underflow");
  }

  // load_species_frac & reconstruct_passive_interface_frac safety (C3, C4):
  // zero/NaN density guard, exact 0.0 vacuum preservation on force_plm=true, & eff_nghost=1 clamp.
  {
    Real test_slab[10] = {};
    // Field 0 = Density, Field 1 = Tracer; 5 padded cells [0..4], start=2, end=2, eff_nghost=1.
    test_slab[0] = std::numeric_limits<Real>::quiet_NaN();
    test_slab[1] = Real(1.0);
    test_slab[2] = Real(1.0);
    test_slab[3] = Real(1.0);
    test_slab[4] = std::numeric_limits<Real>::quiet_NaN();
    test_slab[5 + 0] = std::numeric_limits<Real>::quiet_NaN();
    test_slab[5 + 1] = Real(-1.0e-12);
    test_slab[5 + 2] = Real(0.0);
    test_slab[5 + 3] = Real(0.5);
    test_slab[5 + 4] = std::numeric_limits<Real>::quiet_NaN();
    CheckTrue(enzo::rk::load_species_frac(test_slab, 5, 1, 0, 0) == Real(0.0),
              "load_species_frac guards NaN density");
    test_slab[0] = Real(0.0);
    CheckTrue(enzo::rk::load_species_frac(test_slab, 5, 1, 0, 0) == Real(0.0),
              "load_species_frac guards zero density");

    enzo::rk::RkGridDesc gd_s{};
    gd_s.rank = 1;
    gd_s.eff_nghost = 1;
    gd_s.dims[0] = 5;
    gd_s.start[0] = 2;
    gd_s.end[0] = 2;
    gd_s.active[0] = 1;
    gd_s.baryon_slab = test_slab;
    gd_s.baryon_stride = 5;
    gd_s.bf_map[0] = 0;
    enzo::rk::RkStageParams sp_s{};
    sp_s.eq = enzo::rk::make_rk_eq_layout(false, false, false, 0, 1, 0);
    sp_s.recon = MP5;
    sp_s.theta_limiter = Real(2.0);
    const Real x_vac = enzo::rk::reconstruct_passive_interface_frac(
        gd_s, 0, 1, 0, 2, sp_s, Real(1.0), 1, /*force_plm=*/true);
    CheckTrue(x_vac == Real(0.0), "force_plm preserves exact 0.0 vacuum next to negative/enriched");
    // Face at f_idx=0 with eff_nghost=1 and negative flux (upwind cell 2) must clamp cleanly.
    test_slab[5 + 2] = Real(0.25);
    const Real x_cl = enzo::rk::reconstruct_passive_interface_frac(
        gd_s, 0, 1, 0, 1, sp_s, Real(-1.0), 1, /*force_plm=*/true);
    CheckTrue(std::isfinite(x_cl) && x_cl >= Real(0.0) && x_cl <= Real(0.5),
              "force_plm clamps populated_axis_bounds & enforces [0, x_hi3]");
  }
}

// ---- Test 2: 1D/2D smooth convergence, 3-way parity, shock fallback, HP=9 ----
void TestSmoothConvergenceAndParity() {
  // 1D smooth density wave advection with MP5 + SSP-RK3 (5th-order spatial in FP64).
  if (sizeof(Real) == 8) {
    const int Ns[2] = {32, 64};
    double l1[2] = {};
    for (int r = 0; r < 2; ++r) {
      const int nx = Ns[r];
      const int dims[3] = {nx, 1, 1};
      TopGridData meta{};
      init_meta(meta, 1, dims, false, MP5, 4);
      const int ft[3] = {Density, TotalEnergy, Velocity1};
      FLOAT le[3] = {0.0, 0.0, 0.0}, re[3] = {1.0, 1.0, 1.0};
      grid *g = make_grid(1, dims, 4, ft, 3, le, re);
      const double dx = 1.0 / static_cast<double>(nx);
      const double gm1 = static_cast<double>(Gamma) - 1.0;
      Real *slab = g->GetBaryonSlabHost();
      const std::size_t st = static_cast<std::size_t>(g->GetBaryonFieldStride());
      for (int i = 0; i < nx; ++i) {
        const double x0 = static_cast<double>(i) * dx;
        const double rho =
            1.0 + 0.2 * (std::cos(kTwoPi * x0) - std::cos(kTwoPi * (x0 + dx))) / (kTwoPi * dx);
        const int idx = i + 4;
        slab[idx] = static_cast<Real>(rho);
        slab[st + static_cast<std::size_t>(idx)] = static_cast<Real>(1.0 / (gm1 * rho) + 0.5);
        slab[2 * st + static_cast<std::size_t>(idx)] = Real(1.0);
      }
      const double dt_max = 0.05 * dx;
      const double t_end = 0.2;
      double t = 0.0;
      while (t < t_end - 1.0e-12) {
        const double dt = std::min(dt_max, t_end - t);
        advance_one_step(g, 4, static_cast<Real>(dt));
        t += dt;
      }
      double err = 0.0;
      for (int i = 0; i < nx; ++i) {
        const double x0 = static_cast<double>(i) * dx - t_end;
        const double exact =
            1.0 + 0.2 * (std::cos(kTwoPi * x0) - std::cos(kTwoPi * (x0 + dx))) / (kTwoPi * dx);
        err += std::fabs(static_cast<double>(slab[i + 4]) - exact);
      }
      l1[r] = err / static_cast<double>(nx);
      delete g;
    }
    const double rate1d = std::log2(l1[0] / l1[1]);
    std::printf("1D MP5 sine advection L1 rate (32->64): %.2f (err64=%.3e)\n", rate1d, l1[1]);
    std::fflush(stdout);
    CheckTrue(rate1d >= 4.5, "1D MP5 advection L1 rate >= 4.5");
  }

  // 2D smooth isentropic vortex with MP5 + HPUseTransverseLaplacian = 1 (4th-order FV).
  if (sizeof(Real) == 8) {
    const int Ns[2] = {32, 64};
    double l1[2] = {};
    for (int r = 0; r < 2; ++r) {
      const int n = Ns[r];
      const int dims[3] = {n, n, 1};
      TopGridData meta{};
      init_meta(meta, 2, dims, false, MP5, 4);
      Gamma = Real(1.4);
      HPParams.use_transverse_laplacian = 1;
      HPParams.use_char_projection = 1;
      const int ft[4] = {Density, TotalEnergy, Velocity1, Velocity2};
      FLOAT le[3] = {0.0, 0.0, 0.0}, re[3] = {10.0, 10.0, 1.0};
      grid *g = make_grid(2, dims, 4, ft, 4, le, re);
      const double h = 10.0 / static_cast<double>(n);
      const double gm1 = 0.4;
      const double eps = 5.0;
      const double inv2pi = 1.0 / kTwoPi;
      const double gp_q[3] = {-0.3872983346207417, 0.0, 0.3872983346207417};
      const double gp_w[3] = {5.0 / 18.0, 8.0 / 18.0, 5.0 / 18.0};
      Real *slab = g->GetBaryonSlabHost();
      const std::size_t st = static_cast<std::size_t>(g->GetBaryonFieldStride());
      const int d0 = n + 8;
      auto eval_vortex = [&](double x, double y, double &rho, double &vx, double &vy, double &p) {
        double rx = x - 5.0;
        double ry = y - 5.0;
        rx -= 10.0 * std::round(rx / 10.0);
        ry -= 10.0 * std::round(ry / 10.0);
        const double r2 = rx * rx + ry * ry;
        const double f = std::exp(0.5 * (1.0 - r2));
        const double dT =
            -(gm1 * eps * eps) / (8.0 * 1.4 * 0.25 * kTwoPi * kTwoPi) * std::exp(1.0 - r2);
        const double T = 1.0 + dT;
        rho = std::pow(T, 1.0 / gm1);
        p = rho * T;
        vx = 1.0 - eps * inv2pi * f * ry;
        vy = 1.0 + eps * inv2pi * f * rx;
      };
      auto fill_avg = [&](double shift, double &u0_out, double &u1_out, double &u2_out,
                          double &u3_out, int i, int j) {
        u0_out = u1_out = u2_out = u3_out = 0.0;
        for (int qy = 0; qy < 3; ++qy) {
          for (int qx = 0; qx < 3; ++qx) {
            const double w = gp_w[qx] * gp_w[qy];
            const double x = (static_cast<double>(i) + 0.5 + gp_q[qx]) * h - shift;
            const double y = (static_cast<double>(j) + 0.5 + gp_q[qy]) * h - shift;
            double rho, vx, vy, p;
            eval_vortex(x, y, rho, vx, vy, p);
            u0_out += w * rho;
            u1_out += w * (p / gm1 + 0.5 * rho * (vx * vx + vy * vy));
            u2_out += w * (rho * vx);
            u3_out += w * (rho * vy);
          }
        }
      };
      for (int j = 0; j < n; ++j) {
        for (int i = 0; i < n; ++i) {
          double u0, u1, u2, u3;
          fill_avg(0.0, u0, u1, u2, u3, i, j);
          const std::size_t idx = static_cast<std::size_t>((i + 4) + d0 * (j + 4));
          slab[idx] = static_cast<Real>(u0);
          slab[st + idx] = static_cast<Real>(u1 / u0);
          slab[2 * st + idx] = static_cast<Real>(u2 / u0);
          slab[3 * st + idx] = static_cast<Real>(u3 / u0);
        }
      }
      const double dt_max = 0.1 * h;
      const double t_end = 1.0;
      double t = 0.0;
      while (t < t_end - 1.0e-12) {
        const double dt = std::min(dt_max, t_end - t);
        advance_one_step(g, 4, static_cast<Real>(dt));
        t += dt;
      }
      double err = 0.0;
      for (int j = 0; j < n; ++j) {
        for (int i = 0; i < n; ++i) {
          double u0, u1, u2, u3;
          fill_avg(t_end, u0, u1, u2, u3, i, j);
          const double got = slab[static_cast<std::size_t>((i + 4) + d0 * (j + 4))];
          err += std::fabs(got - u0);
        }
      }
      l1[r] = err / static_cast<double>(n * n);
      delete g;
    }
    const double rate2d = std::log2(l1[0] / l1[1]);
    std::printf("2D MP5 vortex (transverse lap) L1 rate (32->64): %.2f (err32=%.3e, err64=%.3e)\n",
                rate2d, l1[0], l1[1]);
    std::fflush(stdout);
    CheckTrue(rate2d >= 3.8, "2D MP5 4th-order FV vortex L1 rate >= 3.8");
  }

  // True 3-way parity: CPU-row SolveRK2_Batch vs general pointwise eval_interface_core_flux
  // vs GPU fast/SolveRK2_Batch across Hydro/MHD, CharProj={0,1}, ShockFallback={0,1},
  // HPUseShockFlattening={0,1}, and poisoned trimmed outer ghost zones (eff_nghost=3 < ngh=4).
  auto check_face_parity = [&](bool is_mhd, int char_proj, int shock_fb, int shock_flat,
                               bool poison_outer_ghost) {
    const int nx = 16;
    const int ngh = 4;
    const int eff_ngh = (poison_outer_ghost && shock_flat == 0) ? 3 : ngh;
    // Use rank=3 with 1 active cell in y/z for Hydro so Velocity2/Velocity3 shear waves are
    // genuinely active in IdentifyPhysicalQuantities while y/z periodic flux divergences vanish.
    const int rank = is_mhd ? 1 : 3;
    const int dims[3] = {nx, 1, 1};
    TopGridData meta{};
    init_meta(meta, rank, dims, is_mhd, MP5, ngh);
    HPParams.use_char_projection = char_proj;
    HPParams.cell_shock_fallback = shock_fb;
    HPParams.use_ppm_flattening = shock_flat;
    const int ft_hd[5] = {Density, TotalEnergy, Velocity1, Velocity2, Velocity3};
    const int ft_mhd[9] = {Density, TotalEnergy, Velocity1, Velocity2, Velocity3,
                           Bfield1, Bfield2,     Bfield3,   PhiField};
    const int nbf = is_mhd ? 9 : 5;
    FLOAT le[3] = {0.0, 0.0, 0.0}, re[3] = {1.0, 1.0, 1.0};
    const int j0 = (rank > 1) ? ngh : 0;
    const int k0 = (rank > 2) ? ngh : 0;
    const int d0 = nx + 2 * ngh;
    const int d1 = (rank > 1) ? (1 + 2 * ngh) : 1;
    const int d2 = (rank > 2) ? (1 + 2 * ngh) : 1;
    const std::size_t row_off = (static_cast<std::size_t>(k0) * static_cast<std::size_t>(d1) +
                                 static_cast<std::size_t>(j0)) *
                                static_cast<std::size_t>(d0);
    auto build_case_grid = [&]() {
      grid *g = make_grid(rank, dims, ngh, is_mhd ? ft_mhd : ft_hd, nbf, le, re);
      g->SetHydroParameters(Real(0.4), 0, 0, 0);
      Real *slab = g->GetBaryonSlabHost();
      const std::size_t st = static_cast<std::size_t>(g->GetBaryonFieldStride());
      for (int i = 0; i < nx; ++i) {
        const std::size_t idx = row_off + static_cast<std::size_t>(i + ngh);
        const double x = (static_cast<double>(i) + 0.5) / static_cast<double>(nx);
        const bool jmp = ((shock_fb != 0 || shock_flat != 0) && i >= nx / 2);
        const double rho = jmp ? 0.125 : (1.0 + 0.25 * std::sin(kTwoPi * x));
        const double p = jmp ? 0.1 : (1.0 + 0.15 * std::cos(kTwoPi * x));
        const double vx = 0.4 + 0.1 * std::sin(kTwoPi * x);
        const double vy = 0.2 * std::cos(kTwoPi * x);
        const double vz = -0.1 * std::sin(kTwoPi * x);
        double me = 0.0;
        if (is_mhd) {
          const double bx = 0.7;
          const double by = 0.3 * std::cos(kTwoPi * x);
          const double bz = 0.2 * std::sin(kTwoPi * x);
          slab[5 * st + idx] = static_cast<Real>(bx);
          slab[6 * st + idx] = static_cast<Real>(by);
          slab[7 * st + idx] = static_cast<Real>(bz);
          slab[8 * st + idx] = Real(0.05);
          me = 0.5 * (bx * bx + by * by + bz * bz) / rho;
        }
        slab[idx] = static_cast<Real>(rho);
        slab[st + idx] = static_cast<Real>(p / ((static_cast<double>(Gamma) - 1.0) * rho) +
                                           0.5 * (vx * vx + vy * vy + vz * vz) + me);
        slab[2 * st + idx] = static_cast<Real>(vx);
        slab[3 * st + idx] = static_cast<Real>(vy);
        slab[4 * st + idx] = static_cast<Real>(vz);
      }
      fill_periodic_ghosts(g, ngh);
      g->SetEffectiveGhostZones(eff_ngh);
      if (eff_ngh < ngh) {
        const Real qnan = std::numeric_limits<Real>::quiet_NaN();
        for (int f = 0; f < nbf; ++f) {
          Real *fld = slab + static_cast<std::size_t>(f) * st;
          for (int kk = 0; kk < d2; ++kk) {
            for (int jj = 0; jj < d1; ++jj) {
              const std::size_t base =
                  (static_cast<std::size_t>(kk) * static_cast<std::size_t>(d1) +
                   static_cast<std::size_t>(jj)) *
                  static_cast<std::size_t>(d0);
              fld[base] = qnan;
              fld[base + static_cast<std::size_t>(d0 - 1)] = qnan;
              if (rank > 1 && (jj == 0 || jj == d1 - 1 || kk == 0 || kk == d2 - 1)) {
                for (int ii = 0; ii < d0; ++ii) {
                  fld[base + static_cast<std::size_t>(ii)] = qnan;
                }
              }
            }
          }
        }
      }
      return g;
    };

    grid *g_ref = build_case_grid();
    Real *slab_ref = g_ref->GetBaryonSlabHost();
    const std::size_t st = static_cast<std::size_t>(g_ref->GetBaryonFieldStride());

    enzo::rk::RkStageParams sp{};
    sp.eq = enzo::rk::make_rk_eq_layout(is_mhd, false, false, 0, 0, 0);
    sp.eos_p.eos_type = 0;
    sp.eos_p.gamma = Gamma;
    sp.gamma = Gamma;
    sp.recon = MP5;
    sp.riemann = is_mhd ? HLLD : HLLC;
    sp.ppm_diffusion = 0;
    sp.ppm_flattening = 0;
    sp.ppm_steepening = 0;
    sp.use_char_proj = char_proj;
    sp.use_shock_flat = shock_flat;
    sp.cell_shock_fallback = shock_fb;
    sp.cell_shock_threshold = HPParams.shock_threshold;
    sp.small_rho = DensityFloor;
    sp.p_floor = Real(1.0e-20);
    sp.c_h = C_h;
    sp.theta_limiter = Theta_Limiter;

    enzo::rk::RkGridDesc gd{};
    gd.rank = rank;
    gd.eff_nghost = eff_ngh;
    gd.dims[0] = d0;
    gd.dims[1] = d1;
    gd.dims[2] = d2;
    gd.start[0] = ngh;
    gd.start[1] = j0;
    gd.start[2] = k0;
    gd.end[0] = ngh + nx - 1;
    gd.end[1] = j0;
    gd.end[2] = k0;
    gd.active[0] = nx;
    gd.active[1] = 1;
    gd.active[2] = 1;
    gd.flux_dims[0] = nx + 1;
    gd.flux_dims[1] = (rank > 1) ? 2 : 1;
    gd.flux_dims[2] = (rank > 2) ? 2 : 1;
    gd.baryon_slab = slab_ref;
    gd.baryon_stride = st;
    gd.bf_map[sp.eq.iD] = 0;
    gd.bf_map[sp.eq.iEtot] = 1;
    gd.bf_map[sp.eq.iS1] = 2;
    gd.bf_map[sp.eq.iS2] = 3;
    gd.bf_map[sp.eq.iS3] = 4;
    if (is_mhd) {
      gd.bf_map[sp.eq.iBx] = 5;
      gd.bf_map[sp.eq.iBy] = 6;
      gd.bf_map[sp.eq.iBz] = 7;
      gd.bf_map[sp.eq.iPhi] = 8;
    }

    // Path 1 (general pointwise) vs Path 2 (specialized fast pointwise, where applicable).
    std::vector<Real> f_all(static_cast<std::size_t>(nx + 1) * static_cast<std::size_t>(sp.eq.neq),
                            Real(0.0));
    for (int f_idx = 0; f_idx <= nx; ++f_idx) {
      Real f_gen[enzo::rk::kMaxRkCoreEq] = {};
      bool plm_g = false;
      const int e_g =
          enzo::rk::eval_interface_core_flux(gd, 0, j0, k0, 0, f_idx, sp, f_gen, &plm_g);
      CheckTrue(e_g == 0, "MP5 general pointwise flux error flag == 0");
      for (int c = 0; c < sp.eq.neq; ++c) {
        f_all[static_cast<std::size_t>(f_idx) * static_cast<std::size_t>(sp.eq.neq) +
              static_cast<std::size_t>(c)] = f_gen[c];
      }
      if (!is_mhd || char_proj == 0) {
        Real f_fast[enzo::rk::kMaxRkCoreEq] = {};
        bool plm_f = false;
        int e_f = 0;
        if (!is_mhd && char_proj != 0) {
          e_f = enzo::rk::eval_interface_core_flux_fast<false, MP5, -1, true>(
              gd, 0, j0, k0, 0, f_idx, sp, f_fast, &plm_f);
        } else if (!is_mhd && char_proj == 0) {
          e_f = enzo::rk::eval_interface_core_flux_fast<false, -1, -1, false>(
              gd, 0, j0, k0, 0, f_idx, sp, f_fast, &plm_f);
        } else {
          e_f = enzo::rk::eval_interface_core_flux_fast<true, MP5, HLLD, false>(
              gd, 0, j0, k0, 0, f_idx, sp, f_fast, &plm_f);
        }
        CheckTrue(e_f == 0 && plm_g == plm_f, "MP5 fast vs general error/plm flags");
        for (int c = 0; c < sp.eq.neq; ++c) {
          CheckNear(static_cast<double>(f_fast[c]), static_cast<double>(f_gen[c]), kRelTol,
                    "MP5 fast vs general pointwise flux parity");
        }
      }
    }

    // Build exact 1-stage (c1=0, c2=1) reference primitive state from general pointwise fluxes.
    const Real dt = Real(0.004);
    const double dtdx = static_cast<double>(dt) * static_cast<double>(nx);
    const double phi_damp = is_mhd
                                ? std::exp(-static_cast<double>(dt) *
                                           (static_cast<double>(C_h) / static_cast<double>(C_p)) *
                                           (static_cast<double>(C_h) / static_cast<double>(C_p)))
                                : 1.0;
    std::vector<double> u_ref(static_cast<std::size_t>(nbf * nx), 0.0);
    for (int i = 0; i < nx; ++i) {
      const std::size_t c = row_off + static_cast<std::size_t>(i + ngh);
      const Real *fl = &f_all[static_cast<std::size_t>(i) * static_cast<std::size_t>(sp.eq.neq)];
      const Real *fr =
          &f_all[static_cast<std::size_t>(i + 1) * static_cast<std::size_t>(sp.eq.neq)];
      const double rho0 = static_cast<double>(slab_ref[c]);
      const double te0 = static_cast<double>(slab_ref[st + c]);
      const double vx0 = static_cast<double>(slab_ref[2 * st + c]);
      const double vy0 = static_cast<double>(slab_ref[3 * st + c]);
      const double vz0 = static_cast<double>(slab_ref[4 * st + c]);
      const double rho1 =
          rho0 + dtdx * (static_cast<double>(fl[sp.eq.iD]) - static_cast<double>(fr[sp.eq.iD]));
      const double s1 = rho0 * vx0 + dtdx * (static_cast<double>(fl[sp.eq.iS1]) -
                                             static_cast<double>(fr[sp.eq.iS1]));
      const double s2 = rho0 * vy0 + dtdx * (static_cast<double>(fl[sp.eq.iS2]) -
                                             static_cast<double>(fr[sp.eq.iS2]));
      const double s3 = rho0 * vz0 + dtdx * (static_cast<double>(fl[sp.eq.iS3]) -
                                             static_cast<double>(fr[sp.eq.iS3]));
      const double tau = rho0 * te0 + dtdx * (static_cast<double>(fl[sp.eq.iEtot]) -
                                              static_cast<double>(fr[sp.eq.iEtot]));
      u_ref[static_cast<std::size_t>(0 * nx + i)] = rho1;
      u_ref[static_cast<std::size_t>(1 * nx + i)] = tau / rho1;
      u_ref[static_cast<std::size_t>(2 * nx + i)] = s1 / rho1;
      u_ref[static_cast<std::size_t>(3 * nx + i)] = s2 / rho1;
      u_ref[static_cast<std::size_t>(4 * nx + i)] = s3 / rho1;
      if (is_mhd) {
        u_ref[static_cast<std::size_t>(5 * nx + i)] =
            static_cast<double>(slab_ref[5 * st + c]) +
            dtdx * (static_cast<double>(fl[sp.eq.iBx]) - static_cast<double>(fr[sp.eq.iBx]));
        u_ref[static_cast<std::size_t>(6 * nx + i)] =
            static_cast<double>(slab_ref[6 * st + c]) +
            dtdx * (static_cast<double>(fl[sp.eq.iBy]) - static_cast<double>(fr[sp.eq.iBy]));
        u_ref[static_cast<std::size_t>(7 * nx + i)] =
            static_cast<double>(slab_ref[7 * st + c]) +
            dtdx * (static_cast<double>(fl[sp.eq.iBz]) - static_cast<double>(fr[sp.eq.iBz]));
        u_ref[static_cast<std::size_t>(8 * nx + i)] =
            (static_cast<double>(slab_ref[8 * st + c]) +
             dtdx * (static_cast<double>(fl[sp.eq.iPhi]) - static_cast<double>(fr[sp.eq.iPhi]))) *
            phi_damp;
      }
    }
    delete g_ref;

    // Path 3: CPU-row SolveRK2_Batch (reconstruct_row_cpu<MP5>, incl. MHD + CharProj=1).
    const auto saved_mode = enzo::target::device_mode();
    const bool had_gpu = enzo::target::gpu_active();
    enzo::target::set_device_mode(enzo::target::DeviceMode::kCpu, 0);
    {
      grid *g_cpu = build_case_grid();
      g_cpu->SetTimeStep(dt);
      g_cpu->CopyBaryonFieldToOldBaryonField();
      grid *gs[1] = {g_cpu};
      const int rc = grid::SolveRK2_Batch(gs, 1, /*stage=*/0, 0, nullptr, nullptr);
      CheckTrue(rc == SUCCESS, "MP5 CPU-row 1-stage SolveRK2_Batch SUCCESS");
      const Real *sl = g_cpu->GetBaryonSlabHost();
      const std::size_t sc = static_cast<std::size_t>(g_cpu->GetBaryonFieldStride());
      for (int f = 0; f < nbf; ++f) {
        for (int i = 0; i < nx; ++i) {
          const double got = static_cast<double>(
              sl[static_cast<std::size_t>(f) * sc + row_off + static_cast<std::size_t>(i + ngh)]);
          CheckNear(got, u_ref[static_cast<std::size_t>(f * nx + i)], kRelTol,
                    "MP5 CPU-row vs general pointwise 1-stage parity");
        }
      }
      delete g_cpu;
    }
    enzo::target::set_device_mode(saved_mode, 0);

    // Path 4 (when GPU offload is active): GPU SolveRK2_Batch 1-stage update parity.
    if (had_gpu && enzo::target::gpu_active()) {
      grid *g_gpu = build_case_grid();
      g_gpu->SetTimeStep(dt);
      g_gpu->CopyBaryonFieldToOldBaryonField();
      grid *gs[1] = {g_gpu};
      const int rc = grid::SolveRK2_Batch(gs, 1, /*stage=*/0, 0, nullptr, nullptr);
      CheckTrue(rc == SUCCESS, "MP5 GPU 1-stage SolveRK2_Batch SUCCESS");
      g_gpu->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
      const Real *sl = g_gpu->GetBaryonSlabHost();
      const std::size_t sg = static_cast<std::size_t>(g_gpu->GetBaryonFieldStride());
      for (int f = 0; f < nbf; ++f) {
        for (int i = 0; i < nx; ++i) {
          const double got = static_cast<double>(
              sl[static_cast<std::size_t>(f) * sg + row_off + static_cast<std::size_t>(i + ngh)]);
          CheckNear(got, u_ref[static_cast<std::size_t>(f * nx + i)], kRelTol,
                    "MP5 GPU vs general pointwise 1-stage parity");
        }
      }
      delete g_gpu;
    }

    // Exercise UseHPRefinement = 1 with HPHighOrderScheme = 9 via SolveRK2_Batch.
    grid *g_hp = build_case_grid();
    g_hp->SetEffectiveGhostZones(ngh);
    fill_periodic_ghosts(g_hp, ngh);
    HPParams.enabled = 1;
    HPParams.high_scheme = MP5;
    HPParams.max_order = enzo::hp::kOrderHigh;
    g_hp->SetLocalReconstructionOrder(enzo::hp::kOrderHigh);
    advance_one_step(g_hp, ngh, Real(0.005));
    delete g_hp;
  };

  check_face_parity(false, 0, 0, 0, false);
  check_face_parity(false, 1, 0, 0, true);
  check_face_parity(false, 1, 1, 0, false);
  check_face_parity(false, 1, 0, 1, false);
  check_face_parity(true, 0, 0, 0, false);
  check_face_parity(true, 1, 0, 0, true);
  check_face_parity(true, 0, 1, 0, false);
  check_face_parity(true, 1, 0, 1, false);
}

// ---- Test 3: Sharp multi-species + 30 passive elements + zero-metal vacuum ----
void TestSharpMultiSpeciesAndMetals(int my_rank, int n_ranks) {
  const int recons[4] = {WENO3, WENO5, PPM5, MP5};
  // Track 30 periodic-table elements including C(6), Si(14), Fe(26) (39 total <= 40 default max).
  const int n_elem = 30;
  int elem_z[n_elem];
  for (int e = 0; e < n_elem; ++e) {
    elem_z[e] = 6 + e;
  }

  for (int recon : recons) {
    const int nx_glob = 64;
    const int nx = (n_ranks == 2) ? (nx_glob / 2) : nx_glob;
    const int ngh = 4;
    const int dims_glob[3] = {nx_glob, 1, 1};
    TopGridData meta{};
    init_meta(meta, 1, dims_glob, false, recon, ngh);
    MultiSpecies = 1;
    HPParams.use_char_projection = 1;
    HPParams.use_fofc = 1;
    HPParams.use_species_fofc = 1;

    int ftypes[MAX_NUMBER_OF_BARYON_FIELDS] = {};
    int nf = 0;
    ftypes[nf++] = Density;
    ftypes[nf++] = TotalEnergy;
    ftypes[nf++] = Velocity1;
    ftypes[nf++] = ElectronDensity;
    ftypes[nf++] = HIDensity;
    ftypes[nf++] = HIIDensity;
    ftypes[nf++] = HeIDensity;
    ftypes[nf++] = HeIIDensity;
    ftypes[nf++] = HeIIIDensity;
    const int elem_base = nf;
    int idx_c = -1, idx_fe = -1;
    for (int e = 0; e < n_elem; ++e) {
      if (elem_z[e] == 6) {
        idx_c = nf;
      } else if (elem_z[e] == 26) {
        idx_fe = nf;
      }
      ftypes[nf++] = enzo::chem::primary_element_field(elem_z[e]);
    }
    CheckTrue(nf <= MAX_NUMBER_OF_BARYON_FIELDS, "metal test fits MAX_NUMBER_OF_BARYON_FIELDS");

    // Local grid slice in [0, 1] across 1 or 2 MPI ranks.
    const FLOAT x0 = FLOAT(my_rank) / FLOAT(n_ranks);
    const FLOAT x1 = FLOAT(my_rank + 1) / FLOAT(n_ranks);
    FLOAT le[3] = {x0, 0.0, 0.0}, re[3] = {x1, 1.0, 1.0};
    int nact[3] = {nx, 1, 1};
    grid *g = make_grid(1, nact, ngh, ftypes, nf, le, re);
    g->SetProcessorNumber(my_rank);
    NSpecies = 0;
    NColor = INT_UNDEFINED;
    g->SetNumberOfColours();

    const double dx = 1.0 / static_cast<double>(nx_glob);
    const double gm1 = static_cast<double>(Gamma) - 1.0;
    Real *slab = g->GetBaryonSlabHost();
    const std::size_t st = static_cast<std::size_t>(g->GetBaryonFieldStride());

    // Sharp enriched blast/contact inside [0.25, 0.50] surrounded by exact zero-metal vacuum.
    std::vector<double> mass_init(static_cast<std::size_t>(n_elem), 0.0);
    for (int i = 0; i < nx; ++i) {
      const int ig = my_rank * nx + i;
      const double x = (static_cast<double>(ig) + 0.5) * dx;
      const bool enriched = (x >= 0.25 && x < 0.50);
      const double rho = enriched ? 4.0 : 0.25;
      const double p = enriched ? 2.5 : 0.5;
      const double vx = enriched ? 1.5 : 0.5;
      const int c = i + ngh;
      slab[c] = static_cast<Real>(rho);
      slab[st + static_cast<std::size_t>(c)] = static_cast<Real>(p / (gm1 * rho) + 0.5 * vx * vx);
      slab[2 * st + static_cast<std::size_t>(c)] = static_cast<Real>(vx);
      // Primordial species sum exactly to rho.
      const double xhi = enriched ? 0.1 : 0.7;
      const double xhii = enriched ? 0.66 : 0.06;
      const double xhei = enriched ? 0.05 : 0.2;
      const double xheii = enriched ? 0.15 : 0.04;
      const double xheiii = enriched ? 0.04 : 0.0;
      slab[3 * st + static_cast<std::size_t>(c)] =
          static_cast<Real>(rho * (xhii + 0.25 * xheii + 0.5 * xheiii));
      slab[4 * st + static_cast<std::size_t>(c)] = static_cast<Real>(rho * xhi);
      slab[5 * st + static_cast<std::size_t>(c)] = static_cast<Real>(rho * xhii);
      slab[6 * st + static_cast<std::size_t>(c)] = static_cast<Real>(rho * xhei);
      slab[7 * st + static_cast<std::size_t>(c)] = static_cast<Real>(rho * xheii);
      slab[8 * st + static_cast<std::size_t>(c)] = static_cast<Real>(rho * xheiii);
      // Stratified uniform [C/Fe] = 2.0 across enriched slab; exact 0.0 outside.
      for (int e = 0; e < n_elem; ++e) {
        double frac = 0.0;
        if (enriched) {
          frac = (elem_z[e] == 6) ? 2.0e-3 : ((elem_z[e] == 26) ? 1.0e-3 : 1.0e-4 * (e + 1));
        }
        const Real rhos = static_cast<Real>(rho * frac);
        slab[static_cast<std::size_t>(elem_base + e) * st + static_cast<std::size_t>(c)] = rhos;
        mass_init[static_cast<std::size_t>(e)] += static_cast<double>(rhos) * dx;
      }
    }

    // Exchange periodic ghost cells across 1 or 2 ranks before each SSP-RK3 stage.
    auto sync_ghosts = [&]() {
      g->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
      if (n_ranks == 1) {
        fill_periodic_ghosts(g, ngh);
        return;
      }
#ifdef USE_MPI
      const int peer = 1 - my_rank;
      std::vector<Real> send_l(static_cast<std::size_t>(nf * ngh));
      std::vector<Real> send_r(static_cast<std::size_t>(nf * ngh));
      std::vector<Real> recv_l(static_cast<std::size_t>(nf * ngh));
      std::vector<Real> recv_r(static_cast<std::size_t>(nf * ngh));
      for (int f = 0; f < nf; ++f) {
        const Real *fld = slab + static_cast<std::size_t>(f) * st;
        for (int k = 0; k < ngh; ++k) {
          send_l[static_cast<std::size_t>(f * ngh + k)] = fld[ngh + k];
          send_r[static_cast<std::size_t>(f * ngh + k)] = fld[nx + k];
        }
      }
      MPI_Sendrecv(send_l.data(), nf * ngh, enzo::mpi_type<Real>(), peer, 10, recv_r.data(),
                   nf * ngh, enzo::mpi_type<Real>(), peer, 10, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
      MPI_Sendrecv(send_r.data(), nf * ngh, enzo::mpi_type<Real>(), peer, 11, recv_l.data(),
                   nf * ngh, enzo::mpi_type<Real>(), peer, 11, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
      for (int f = 0; f < nf; ++f) {
        Real *fld = slab + static_cast<std::size_t>(f) * st;
        for (int k = 0; k < ngh; ++k) {
          fld[k] = recv_l[static_cast<std::size_t>(f * ngh + k)];
          fld[nx + ngh + k] = recv_r[static_cast<std::size_t>(f * ngh + k)];
        }
      }
#endif
    };

    const Real dt = static_cast<Real>(0.15 * dx / 4.0);
    for (int step = 0; step < 8; ++step) {
      g->SetTimeStep(dt);
      g->CopyBaryonFieldToOldBaryonField();
      grid *gs[1] = {g};
      for (int s = 0; s < 3; ++s) {
        sync_ghosts();
        const int rc = grid::SolveRK2_Batch(gs, 1, s, 0, nullptr, nullptr);
        CheckTrue(rc == SUCCESS, "multi-species blast SolveRK2_Batch SUCCESS");
      }
    }

    // Verify positivity, exact 0.0 vacuum preservation, sum(X_s)=1, mass conservation, & [C/Fe].
    g->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
    std::vector<double> mass_fin(static_cast<std::size_t>(n_elem), 0.0);
    double max_sum_err = 0.0;
    double max_cfe_err = 0.0;
    for (int i = 0; i < nx; ++i) {
      const int ig = my_rank * nx + i;
      const int c = i + ngh;
      const double rho = static_cast<double>(slab[c]);
      CheckTrue(std::isfinite(rho) && rho > 0.0, "multi-species density finite & positive");
      double sp_sum = 0.0;
      for (int sf = 4; sf <= 8; ++sf) {
        const double rs = static_cast<double>(
            slab[static_cast<std::size_t>(sf) * st + static_cast<std::size_t>(c)]);
        CheckTrue(rs >= 0.0, "primordial species non-negative");
        sp_sum += rs / rho;
      }
      max_sum_err = std::max(max_sum_err, std::fabs(sp_sum - 1.0));
      for (int e = 0; e < n_elem; ++e) {
        const Real rhos =
            slab[static_cast<std::size_t>(elem_base + e) * st + static_cast<std::size_t>(c)];
        CheckTrue(std::isfinite(rhos) && rhos >= Real(0.0), "passive element tracer non-negative");
        // Cells well outside the causal blast cone must remain strictly 0.0.
        if (ig >= 56 || ig <= 4) {
          CheckTrue(rhos == Real(0.0), "exact 0.0 preserved in unenriched vacuum exterior");
        }
        mass_fin[static_cast<std::size_t>(e)] += static_cast<double>(rhos) * dx;
      }
      const double rc_val = static_cast<double>(
          slab[static_cast<std::size_t>(idx_c) * st + static_cast<std::size_t>(c)]);
      const double rfe_val = static_cast<double>(
          slab[static_cast<std::size_t>(idx_fe) * st + static_cast<std::size_t>(c)]);
      if (rfe_val > 1.0e-8 * rho) {
        max_cfe_err = std::max(max_cfe_err, std::fabs(rc_val / rfe_val - 2.0));
      }
    }
    CheckTrue(max_sum_err < kSpeciesSumTol, "primordial |sum(X_s) - 1| within tol");
    CheckTrue(max_cfe_err < ((sizeof(Real) == 4) ? 1.0e-3 : 1.0e-6),
              "[C/Fe] ratio preserved without spurious spikes");

#ifdef USE_MPI
    if (n_ranks > 1) {
      std::vector<double> gi(static_cast<std::size_t>(n_elem), 0.0);
      std::vector<double> gf(static_cast<std::size_t>(n_elem), 0.0);
      MPI_Allreduce(mass_init.data(), gi.data(), n_elem, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
      MPI_Allreduce(mass_fin.data(), gf.data(), n_elem, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
      mass_init.swap(gi);
      mass_fin.swap(gf);
    }
#endif
    for (int e = 0; e < n_elem; ++e) {
      const double rel = std::fabs(mass_fin[static_cast<std::size_t>(e)] -
                                   mass_init[static_cast<std::size_t>(e)]) /
                         std::max(mass_init[static_cast<std::size_t>(e)], 1.0e-30);
      CheckTrue(rel < kMassConsTol, "passive element total mass conserved");
    }
    delete g;
  }
}

// ---- Test 4: Species FOFC, bit-level finiteness on CPU/GPU, & parameter checks ----
void TestSpeciesFOFCAndParams() {
  // Parameter round-trip and validation checks.
  {
    enzo::hp::HPRefinementParams p{};
    CheckTrue(enzo::hp::ReadHPParamLine("HPUseSpeciesFOFC = 1\n", p),
              "ReadHPParamLine parses HPUseSpeciesFOFC");
    CheckTrue(enzo::hp::HasNonDefaultHPParams(p), "HasNonDefaultHPParams detects species FOFC");

    FILE *tmp = std::tmpfile();
    CheckTrue(tmp != nullptr, "tmpfile opened for HP round-trip");
    if (tmp != nullptr) {
      enzo::hp::WriteHPParams(tmp, p);
      std::rewind(tmp);
      char line[256] = {};
      enzo::hp::HPRefinementParams p2{};
      while (std::fgets(line, sizeof(line), tmp) != nullptr) {
        enzo::hp::ReadHPParamLine(line, p2);
      }
      std::fclose(tmp);
      CheckTrue(p2.use_species_fofc == 1, "WriteHPParams/ReadHPParamLine round-trips species FOFC");
    }

    // HPUseSpeciesFOFC = 1 without HPUseFOFC = 1 must fail validation.
    bool threw = false;
    try {
      int ngh = 3;
      enzo::hp::ValidateAndNormalizeHPParams(p, ngh, HD_RK, MP5);
    } catch (const EnzoFatalException &) {
      threw = true;
    }
    CheckTrue(threw, "HPUseSpeciesFOFC=1 with HPUseFOFC=0 must throw");

    // HPUseSpeciesFOFC = 2 must fail validation.
    {
      enzo::hp::HPRefinementParams pbad{};
      pbad.use_fofc = 1;
      pbad.use_species_fofc = 2;
      bool bad_threw = false;
      try {
        int ngh_b = 3;
        enzo::hp::ValidateAndNormalizeHPParams(pbad, ngh_b, HD_RK, MP5);
      } catch (const EnzoFatalException &) {
        bad_threw = true;
      }
      CheckTrue(bad_threw, "HPUseSpeciesFOFC=2 must throw");
    }

    // HPUseTransverseLaplacian = 1 with standalone MP5 validates and raises ghosts to 4.
    {
      enzo::hp::HPRefinementParams pt{};
      pt.use_transverse_laplacian = 1;
      int ngh_t = 3;
      enzo::hp::ValidateAndNormalizeHPParams(pt, ngh_t, HD_RK, MP5);
      CheckTrue(ngh_t == 4, "MP5 + HPUseTransverseLaplacian=1 raises ghosts to 4");
    }

    // HPUseSpeciesFOFC = 1 with HPUseFOFC = 1 and HPHighOrderScheme = 9 must succeed & raise ngh=4.
    p.use_fofc = 1;
    p.enabled = 1;
    p.high_scheme = MP5;
    p.max_order = enzo::hp::kOrderHigh;
    int ngh = 3;
    enzo::hp::ValidateAndNormalizeHPParams(p, ngh, HD_RK, MP5);
    CheckTrue(ngh == 4, "MP5 + HPUseFOFC=1 raises ghosts to 4");
  }

  // Regression check: grid::grid() must zero-initialize PPM parameters even in dirty memory.
  {
    alignas(grid) unsigned char buf[sizeof(grid)];
    std::memset(buf, 0x5a, sizeof(buf));
    grid *g_init = new (buf) grid();
    CheckTrue(g_init->ReturnPPMDiffusionParameter() == 0,
              "grid() initializes PPMDiffusionParameter to 0");
    CheckTrue(g_init->ReturnPPMFlatteningParameter() == 0,
              "grid() initializes PPMFlatteningParameter to 0");
    CheckTrue(g_init->ReturnPPMSteepeningParameter() == 0,
              "grid() initializes PPMSteepeningParameter to 0");
    g_init->~grid();
  }

  // Bit-level finiteness check in RkFOFC.h (CPU & mandatory GPU offload under fast-math).
  {
    const Real nan_v = std::numeric_limits<Real>::quiet_NaN();
    const Real ninf_v = -std::numeric_limits<Real>::infinity();
    const Real pinf_v = std::numeric_limits<Real>::infinity();
    int h_flags[6] = {0, 0, 0, 0, 0, 0};
    auto eval_fofc = [&]() {
      h_flags[0] =
          enzo::rk::hp::is_provisional_state_troubled(
              nan_v, Real(0), Real(0), Real(0), Real(1), Real(0), Real(0), Real(0), Real(0),
              Real(0), 0, 0, 0, 0, Real(1), Real(1e-20), Real(1e-20), Real(5.0 / 3.0))
              ? 1
              : 0;
      h_flags[1] =
          enzo::rk::hp::is_provisional_state_troubled(
              Real(1), ninf_v, Real(0), Real(0), Real(1), Real(0), Real(0), Real(0), Real(0),
              Real(0), 0, 0, 0, 0, Real(1), Real(1e-20), Real(1e-20), Real(5.0 / 3.0))
              ? 1
              : 0;
      h_flags[2] =
          enzo::rk::hp::is_provisional_state_troubled(
              Real(1), Real(0), Real(0), Real(0), Real(1), Real(0), Real(0), Real(0), Real(0),
              Real(0), 1, 0, 0, 0, Real(1), Real(1e-20), Real(1e-20), Real(5.0 / 3.0))
              ? 1
              : 0;
      h_flags[3] =
          enzo::rk::hp::is_provisional_state_troubled(
              Real(1), Real(0), Real(0), Real(0), Real(1), nan_v, Real(0), Real(0), Real(0),
              Real(0), 1, 0, 0, 0, Real(1), Real(1e-20), Real(1e-20), Real(5.0 / 3.0))
              ? 1
              : 0;
      h_flags[4] =
          enzo::rk::hp::is_provisional_state_troubled(
              Real(1), Real(0), Real(0), Real(0), Real(1), Real(0), Real(0), Real(0), Real(0),
              nan_v, 1, 1, 1, 0, Real(1), Real(1e-20), Real(1e-20), Real(5.0 / 3.0))
              ? 1
              : 0;
      h_flags[5] =
          enzo::rk::hp::is_provisional_state_troubled(
              pinf_v, Real(0), Real(0), Real(0), Real(1), Real(0), Real(0), Real(0), Real(0),
              Real(0), 0, 0, 0, 0, Real(1), Real(1e-20), Real(1e-20), Real(5.0 / 3.0))
              ? 1
              : 0;
    };
    eval_fofc();
    CheckTrue(h_flags[0] == 1 && h_flags[1] == 1 && h_flags[2] == 0 && h_flags[3] == 1 &&
                  h_flags[4] == 1 && h_flags[5] == 1,
              "CPU RkFOFC bit-level finiteness catches NaN/+Inf/-Inf");
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
    if (enzo::target::gpu_active()) {
      int d_flags[6] = {0, 0, 0, 0, 0, 0};
      const int dev = enzo::target::target_device();
      const Real g_nan = nan_v;
      const Real g_ninf = ninf_v;
      const Real g_pinf = pinf_v;
#pragma omp target device(dev) map(from : d_flags[0 : 6]) firstprivate(g_nan, g_ninf, g_pinf)
      {
        d_flags[0] =
            enzo::rk::hp::is_provisional_state_troubled(
                g_nan, Real(0), Real(0), Real(0), Real(1), Real(0), Real(0), Real(0), Real(0),
                Real(0), 0, 0, 0, 0, Real(1), Real(1e-20), Real(1e-20), Real(5.0 / 3.0))
                ? 1
                : 0;
        d_flags[1] =
            enzo::rk::hp::is_provisional_state_troubled(
                Real(1), g_ninf, Real(0), Real(0), Real(1), Real(0), Real(0), Real(0), Real(0),
                Real(0), 0, 0, 0, 0, Real(1), Real(1e-20), Real(1e-20), Real(5.0 / 3.0))
                ? 1
                : 0;
        d_flags[2] =
            enzo::rk::hp::is_provisional_state_troubled(
                Real(1), Real(0), Real(0), Real(0), Real(1), Real(0), Real(0), Real(0), Real(0),
                Real(0), 1, 0, 0, 0, Real(1), Real(1e-20), Real(1e-20), Real(5.0 / 3.0))
                ? 1
                : 0;
        d_flags[3] =
            enzo::rk::hp::is_provisional_state_troubled(
                Real(1), Real(0), Real(0), Real(0), Real(1), g_nan, Real(0), Real(0), Real(0),
                Real(0), 1, 0, 0, 0, Real(1), Real(1e-20), Real(1e-20), Real(5.0 / 3.0))
                ? 1
                : 0;
        d_flags[4] =
            enzo::rk::hp::is_provisional_state_troubled(
                Real(1), Real(0), Real(0), Real(0), Real(1), Real(0), Real(0), Real(0), Real(0),
                g_nan, 1, 1, 1, 0, Real(1), Real(1e-20), Real(1e-20), Real(5.0 / 3.0))
                ? 1
                : 0;
        d_flags[5] =
            enzo::rk::hp::is_provisional_state_troubled(
                g_pinf, Real(0), Real(0), Real(0), Real(1), Real(0), Real(0), Real(0), Real(0),
                Real(0), 0, 0, 0, 0, Real(1), Real(1e-20), Real(1e-20), Real(5.0 / 3.0))
                ? 1
                : 0;
      }
      CheckTrue(d_flags[0] == 1 && d_flags[1] == 1 && d_flags[2] == 0 && d_flags[3] == 1 &&
                    d_flags[4] == 1 && d_flags[5] == 1,
                "GPU RkFOFC bit-level finiteness catches NaN/+Inf/-Inf under target-fast");
    }
#endif
  }

  // Negative control (I2): draining ramp [0, 0, 1e-4, 1e-2, 1e-2] at CFL nu = 0.30 in uniform
  // smooth flow (core hydro untroubled) MUST produce Z < 0 when HPUseSpeciesFOFC = 0.
  {
    const int nx = 32;
    const int ngh = 4;
    const int dims[3] = {nx, 1, 1};
    TopGridData meta{};
    init_meta(meta, 1, dims, false, MP5, ngh);
    NoMultiSpeciesButColors = 1;
    HPParams.use_fofc = 1;
    HPParams.use_species_fofc = 0;
    const int ft[4] = {Density, TotalEnergy, Velocity1, Metallicity};
    FLOAT le[3] = {0.0, 0.0, 0.0}, re[3] = {1.0, 1.0, 1.0};
    grid *g = make_grid(1, dims, ngh, ft, 4, le, re);
    NSpecies = 0;
    NColor = INT_UNDEFINED;
    g->SetNumberOfColours();
    Real *slab = g->GetBaryonSlabHost();
    const std::size_t st = static_cast<std::size_t>(g->GetBaryonFieldStride());
    for (int i = 0; i < nx; ++i) {
      const int c = i + ngh;
      slab[c] = Real(1.0);
      slab[st + static_cast<std::size_t>(c)] = Real(2.0);
      slab[2 * st + static_cast<std::size_t>(c)] = Real(1.0);
      Real zval = Real(0.0);
      if (i == 15) {
        zval = Real(1.0e-4);
      } else if (i >= 16 && i < 24) {
        zval = Real(1.0e-2);
      }
      slab[3 * st + static_cast<std::size_t>(c)] = zval;
    }
    const Real dt = static_cast<Real>(0.30 / static_cast<double>(nx));
    g->SetTimeStep(dt);
    g->CopyBaryonFieldToOldBaryonField();
    fill_periodic_ghosts(g, ngh);
    grid *gs[1] = {g};
    const int rc = grid::SolveRK2_Batch(gs, 1, /*stage=*/0, 0, nullptr, nullptr);
    CheckTrue(rc == SUCCESS, "draining ramp control HPUseSpeciesFOFC=0 returns SUCCESS");
    g->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
    const Real z15_ctrl = slab[3 * st + static_cast<std::size_t>(15 + ngh)];
    CheckTrue(z15_ctrl < Real(0.0),
              "draining ramp nu=0.30 drives Z_15 < 0 when HPUseSpeciesFOFC=0");
    delete g;
  }
}

// ---- Test 5: Species FOFC draining ramp across interior face (1 rank) & MPI seam (2 ranks) ----
void TestSpeciesFOFCDrainingRamp(int my_rank, int n_ranks) {
  const int nx_glob = 32;
  const int nx = (n_ranks == 2) ? (nx_glob / 2) : nx_glob;
  const int ngh = 4;
  const int dims_glob[3] = {nx_glob, 1, 1};
  TopGridData meta{};
  init_meta(meta, 1, dims_glob, false, MP5, ngh);
  NoMultiSpeciesButColors = 1;
  HPParams.use_fofc = 1;
  HPParams.use_species_fofc = 1;

  const int ft[4] = {Density, TotalEnergy, Velocity1, Metallicity};
  const FLOAT x0 = FLOAT(my_rank) / FLOAT(n_ranks);
  const FLOAT x1 = FLOAT(my_rank + 1) / FLOAT(n_ranks);
  FLOAT le[3] = {x0, 0.0, 0.0}, re[3] = {x1, 1.0, 1.0};
  int nact[3] = {nx, 1, 1};
  grid *g = make_grid(1, nact, ngh, ft, 4, le, re);
  g->SetProcessorNumber(my_rank);
  NSpecies = 0;
  NColor = INT_UNDEFINED;
  g->SetNumberOfColours();

  const double dx = 1.0 / static_cast<double>(nx_glob);
  Real *slab = g->GetBaryonSlabHost();
  const std::size_t st = static_cast<std::size_t>(g->GetBaryonFieldStride());
  double mass_init = 0.0;
  for (int i = 0; i < nx; ++i) {
    const int ig = my_rank * nx + i;
    const int c = i + ngh;
    slab[c] = Real(1.0);
    slab[st + static_cast<std::size_t>(c)] = Real(2.0);
    slab[2 * st + static_cast<std::size_t>(c)] = Real(1.0);
    Real zval = Real(0.0);
    if (ig == 15) {
      zval = Real(1.0e-4);
    } else if (ig >= 16 && ig < 24) {
      zval = Real(1.0e-2);
    }
    slab[3 * st + static_cast<std::size_t>(c)] = zval;
    mass_init += static_cast<double>(zval) * dx;
  }

  auto sync_ghosts_4 = [&]() {
    g->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
    if (n_ranks == 1) {
      fill_periodic_ghosts(g, ngh);
      return;
    }
#ifdef USE_MPI
    const int peer = 1 - my_rank;
    std::vector<Real> send_l(static_cast<std::size_t>(4 * ngh));
    std::vector<Real> send_r(static_cast<std::size_t>(4 * ngh));
    std::vector<Real> recv_l(static_cast<std::size_t>(4 * ngh));
    std::vector<Real> recv_r(static_cast<std::size_t>(4 * ngh));
    for (int f = 0; f < 4; ++f) {
      const Real *fld = slab + static_cast<std::size_t>(f) * st;
      for (int k = 0; k < ngh; ++k) {
        send_l[static_cast<std::size_t>(f * ngh + k)] = fld[ngh + k];
        send_r[static_cast<std::size_t>(f * ngh + k)] = fld[nx + k];
      }
    }
    MPI_Sendrecv(send_l.data(), 4 * ngh, enzo::mpi_type<Real>(), peer, 20, recv_r.data(), 4 * ngh,
                 enzo::mpi_type<Real>(), peer, 20, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
    MPI_Sendrecv(send_r.data(), 4 * ngh, enzo::mpi_type<Real>(), peer, 21, recv_l.data(), 4 * ngh,
                 enzo::mpi_type<Real>(), peer, 21, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
    for (int f = 0; f < 4; ++f) {
      Real *fld = slab + static_cast<std::size_t>(f) * st;
      for (int k = 0; k < ngh; ++k) {
        fld[k] = recv_l[static_cast<std::size_t>(f * ngh + k)];
        fld[nx + ngh + k] = recv_r[static_cast<std::size_t>(f * ngh + k)];
      }
    }
#endif
  };

  // Advance full 3-stage SSP-RK3 step at nu = 0.30 (cell 15 straddles MPI seam on 2 ranks).
  const Real dt = static_cast<Real>(0.30 * dx);
  g->SetTimeStep(dt);
  g->CopyBaryonFieldToOldBaryonField();
  grid *gs[1] = {g};
  for (int s = 0; s < 3; ++s) {
    sync_ghosts_4();
    const int rc = grid::SolveRK2_Batch(gs, 1, s, 0, nullptr, nullptr);
    CheckTrue(rc == SUCCESS, "draining ramp HPUseSpeciesFOFC=1 SolveRK2_Batch SUCCESS");
  }

  g->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
  double mass_fin = 0.0;
  for (int i = 0; i < nx; ++i) {
    const int ig = my_rank * nx + i;
    const Real zval = slab[3 * st + static_cast<std::size_t>(i + ngh)];
    CheckTrue(std::isfinite(zval) && zval >= Real(0.0),
              "draining ramp HPUseSpeciesFOFC=1 tracer non-negative");
    if (ig == 15) {
      CheckTrue(zval > Real(0.0), "draining ramp HPUseSpeciesFOFC=1 keeps Z_15 > 0");
    }
    if (ig < 15) {
      CheckTrue(zval == Real(0.0), "draining ramp HPUseSpeciesFOFC=1 keeps vacuum Z==0.0");
    }
    mass_fin += static_cast<double>(zval) * dx;
  }
#ifdef USE_MPI
  if (n_ranks > 1) {
    double gi = 0.0, gf = 0.0;
    MPI_Allreduce(&mass_init, &gi, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
    MPI_Allreduce(&mass_fin, &gf, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
    mass_init = gi;
    mass_fin = gf;
  }
#endif
  const double rel_err = std::fabs(mass_fin - mass_init) / std::max(mass_init, 1.0e-30);
  CheckTrue(rel_err < kMassConsTol,
            "draining ramp HPUseSpeciesFOFC=1 exact tracer mass conservation");
  delete g;
}

}  // namespace

int main([[maybe_unused]] int argc, [[maybe_unused]] char **argv) {
  int my_rank = 0;
  int n_ranks = 1;
#ifdef USE_MPI
  MPI_Init(&argc, &argv);
  MPI_Comm_rank(MPI_COMM_WORLD, &my_rank);
  MPI_Comm_size(MPI_COMM_WORLD, &n_ranks);
#endif
  MyProcessorNumber = my_rank;
  NumberOfProcessors = n_ranks;
  enzo::target::initialize_device_runtime(my_rank);

  if (my_rank == 0) {
    TestMP5CellUnitProperties();
    TestSmoothConvergenceAndParity();
    TestSpeciesFOFCAndParams();
  }
  TestSpeciesFOFCDrainingRamp(my_rank, n_ranks);
  TestSharpMultiSpeciesAndMetals(my_rank, n_ranks);

  enzo::device_pool::shutdown();
#ifdef USE_MPI
  int global_fail = 0;
  MPI_Allreduce(&g_failures, &global_fail, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
  g_failures = global_fail;
  MPI_Finalize();
#endif
  if (g_failures != 0) {
    if (my_rank == 0) {
      std::fprintf(stderr, "test_rk_mp5_and_cma FAILED (%d failures)\n", g_failures);
    }
    return EXIT_FAILURE;
  }
  if (my_rank == 0) {
    std::printf("test_rk_mp5_and_cma PASSED\n");
  }
  return EXIT_SUCCESS;
}
