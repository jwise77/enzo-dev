/***********************************************************************
/
/  UNIT TEST: PR 1 hp QUANTILE SENSOR, CELL-LOCAL SHOCK FALLBACK,
/             HOT-SHOCK h-GATING, & SPECIES PROLONGATION FLOOR
/
/  Verifies:
/    - enzo::device::is_finite_bits on finite, NaN, and +/-Inf scalars
/    - Parameter I/O, validation, and round-trip for the 6 new HP keys
/    - 3D 256-bin + bin_max quantile exactness vs sorted per-cell
/      max_axis values (planar shock, NaN-to-bin-255, CPU vs GPU parity)
/    - 3-way CPU-row / GPU-fast / FOFC parity of cell-local PLM fallback
/      (core + species + transverse Laplacian suppression) and smooth
/      5th-order convergence preservation
/    - Hot-shock L8 SN vs cold-shock L6 cosmological gating (with and
/      without CellFlaggingMethod = 3, metals, and velocity-jump filter)
/    - Zero-metal (0.0) and trace-species (1e-25) prolongation floor
/    - Multi-rank MPI_BOR sync of MaxSmoothnessMetric & SmoothnessMetric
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
#include <stdexcept>
#include <vector>

#define DEFINE_STORAGE
#include "preincludes.h"
#include "EnzoTiming.h"
#include "ErrorExceptions.h"
#include "performance.h"
#include "macros_and_parameters.h"
#include "EnzoDeviceIntrinsics.h"
#include "EnzoOpenMP.h"
#include "EnzoTarget.h"
#include "typedefs.h"
#include "global_data.h"
#include "phys_constants.h"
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
#include "rk/HPSmoothnessDevice.h"
#include "rk/RkProlongHP.h"

int SetDefaultGlobalValues(TopGridData &MetaData);
int ComputeHPOrderAndImpedanceHierarchy(LevelHierarchyEntry *LevelArray[],
                                        const TopGridData *MetaData);
void my_exit(int status) {
  std::exit(status);
}

namespace {

int g_failures = 0;

void CheckTrue(bool cond, const char *msg) {
  if (!cond) {
    std::fprintf(stderr, "FAIL: %s\n", msg);
    ++g_failures;
  }
}

void CheckNear(double got, double exp, double tol, const char *msg) {
  if (std::fabs(got - exp) > tol || !std::isfinite(got)) {
    std::fprintf(stderr, "FAIL: %s (got %.12e, exp %.12e, tol %.3e)\n", msg, got, exp, tol);
    ++g_failures;
  }
}

constexpr double kTwoPi = 6.283185307179586476925286766559;

void InitBaseGlobals(TopGridData &meta, int rank, int n_active, int ngh) {
  SetDefaultGlobalValues(meta);
  meta.TopGridRank = rank;
  for (int d = 0; d < 3; ++d) {
    meta.TopGridDims[d] = (d < rank) ? n_active : 1;
    meta.LeftFaceBoundaryCondition[d] = periodic;
    meta.RightFaceBoundaryCondition[d] = periodic;
    DomainLeftEdge[d] = FLOAT(0.0);
    DomainRightEdge[d] = FLOAT(1.0);
  }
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
  HydroMethod = HD_RK;
  ReconstructionMethod = WENO5;
  RiemannSolver = HLLC;
  OutputOnDensity = 0;
  StopFirstTimeAtDensity = Real(0.0);
  StopFirstTimeAtMetalEnrichedDensity = Real(0.0);
  EnrichedMetalFraction = Real(1.0e-8);
  enzo::hp::SetDefaultHPParams(HPParams);
}

void FillPeriodic1D(Real *arr, int n_active, int ngh) {
  for (int i = 0; i < ngh; ++i) {
    arr[i] = arr[i + n_active];
    arr[ngh + n_active + i] = arr[ngh + i];
  }
}

void FillOutflow1D(Real *arr, int n_active, int ngh) {
  for (int i = 0; i < ngh; ++i) {
    arr[i] = arr[ngh];
    arr[ngh + n_active + i] = arr[ngh + n_active - 1];
  }
}

void FillOutflow2D(Real *arr, int nx, int ny, int ngh) {
  const int dx = nx + 2 * ngh;
  for (int j = 0; j < ny; ++j) {
    const int jj = j + ngh;
    for (int i = 0; i < ngh; ++i) {
      arr[i + jj * dx] = arr[ngh + jj * dx];
      arr[ngh + nx + i + jj * dx] = arr[ngh + nx - 1 + jj * dx];
    }
  }
  for (int j = 0; j < ngh; ++j) {
    for (int i = 0; i < dx; ++i) {
      arr[i + j * dx] = arr[i + ngh * dx];
      arr[i + (ngh + ny + j) * dx] = arr[i + (ngh + ny - 1) * dx];
    }
  }
}

// Verify IEEE bit-level finiteness check on finite, zero, NaN, and +/-Inf values.
void TestBitLevelFiniteCheck() {
  CheckTrue(enzo::device::is_finite_bits(Real(0.0)), "is_finite_bits(0.0)");
  CheckTrue(enzo::device::is_finite_bits(Real(-0.0)), "is_finite_bits(-0.0)");
  CheckTrue(enzo::device::is_finite_bits(Real(1.2345)), "is_finite_bits(1.2345)");
  CheckTrue(!enzo::device::is_finite_bits(std::numeric_limits<Real>::quiet_NaN()),
            "!is_finite_bits(NaN)");
  CheckTrue(!enzo::device::is_finite_bits(std::numeric_limits<Real>::infinity()),
            "!is_finite_bits(+Inf)");
  CheckTrue(!enzo::device::is_finite_bits(-std::numeric_limits<Real>::infinity()),
            "!is_finite_bits(-Inf)");
  CheckTrue(!enzo::device::is_finite_bits(std::numeric_limits<float>::quiet_NaN()),
            "!is_finite_bits(float NaN)");
  CheckTrue(!enzo::device::is_finite_bits(std::numeric_limits<double>::quiet_NaN()),
            "!is_finite_bits(double NaN)");

  // Verify -0.0 and non-finite inputs cannot poison atomic_max_nonneg_real or smooth_bin_and_clamp.
  Real acc = Real(0.0);
  enzo::device::atomic_max_nonneg_real(&acc, Real(-0.0));
  CheckTrue(acc == Real(0.0) && !std::signbit(acc),
            "atomic_max_nonneg_real(-0.0) does not write negative zero bit pattern");
  enzo::device::atomic_max_nonneg_real(&acc, Real(0.25));
  CheckNear(static_cast<double>(acc), 0.25, 1.0e-12,
            "atomic_max_nonneg_real(+0.25) succeeds after -0.0");
  enzo::device::atomic_max_nonneg_real(&acc, Real(-1.0));
  enzo::device::atomic_max_nonneg_real(&acc, std::numeric_limits<Real>::quiet_NaN());
  enzo::device::atomic_max_nonneg_real(&acc, std::numeric_limits<Real>::infinity());
  CheckNear(static_cast<double>(acc), 0.25, 1.0e-12,
            "atomic_max_nonneg_real ignores negative and non-finite values");

  Real clamped = Real(-1.0);
  const int b_neg0 = enzo::hp::smooth_bin_and_clamp(Real(-0.0), clamped);
  CheckTrue(b_neg0 == 0 && clamped == Real(0.0) && !std::signbit(clamped),
            "smooth_bin_and_clamp(-0.0) canonicalizes to bin 0 and +0.0");

  // Direct NaN propagation checks for Lohner, CW84 shock, and cell_shock_plm_triggered.
  const Real nan_v = std::numeric_limits<Real>::quiet_NaN();
  CheckNear(static_cast<double>(enzo::hp::lohner_indicator_5pt(
                Real(1.0), Real(1.0), nan_v, Real(1.0), Real(1.0), Real(1.0e-20))),
            1.0, 1.0e-12, "lohner_indicator_5pt returns 1.0 on center NaN");
  CheckNear(static_cast<double>(enzo::hp::lohner_indicator_5pt(
                nan_v, Real(1.0), Real(1.0), Real(1.0), Real(1.0), Real(1.0e-20))),
            1.0, 1.0e-12, "lohner_indicator_5pt returns 1.0 on outer NaN");
  CheckNear(static_cast<double>(enzo::hp::patch_shock_indicator(Real(1.0), nan_v, Real(1.0),
                                                                Real(1.0), Real(0.0), Real(0.0))),
            1.0, 1.0e-12, "patch_shock_indicator returns 1.0 on pressure NaN");
  CheckNear(static_cast<double>(enzo::hp::patch_shock_indicator(Real(1.0), Real(1.0), Real(1.0),
                                                                Real(1.0), nan_v, Real(0.0))),
            1.0, 1.0e-12, "patch_shock_indicator returns 1.0 on velocity NaN");
  CheckTrue(enzo::rk::hp::cell_shock_plm_triggered(Real(1.0), Real(1.0), nan_v, Real(1.0),
                                                   Real(1.0), Real(1.0), Real(1.0), Real(1.0),
                                                   Real(1.0), Real(1.0), Real(0.0), Real(0.0),
                                                   Real(1.0e-20), Real(1.0e-20), Real(0.45)),
            "cell_shock_plm_triggered triggers on density NaN");
  CheckTrue(enzo::rk::hp::cell_shock_plm_triggered(Real(1.0), Real(1.0), Real(1.0), Real(1.0),
                                                   Real(1.0), Real(1.0), Real(1.0), nan_v,
                                                   Real(1.0), Real(1.0), Real(0.0), Real(0.0),
                                                   Real(1.0e-20), Real(1.0e-20), Real(0.45)),
            "cell_shock_plm_triggered triggers on pressure NaN");
  CheckTrue(enzo::rk::hp::cell_shock_plm_triggered(Real(1.0), Real(1.0), Real(1.0), Real(1.0),
                                                   Real(1.0), Real(1.0), Real(1.0), Real(1.0),
                                                   Real(1.0), Real(1.0), nan_v, Real(0.0),
                                                   Real(1.0e-20), Real(1.0e-20), Real(0.45)),
            "cell_shock_plm_triggered triggers on velocity NaN");
}

bool ValidationFails(enzo::hp::HPRefinementParams p) {
  try {
    int ngh = 3;
    enzo::hp::ValidateAndNormalizeHPParams(p, ngh, HD_RK, WENO5);
  } catch (const std::exception &) {
    return true;
  } catch (...) {
    return true;
  }
  return false;
}

// Verify parsing, validation bounds, and round-trip serialization of all 6 new HP parameters.
void TestParamValidationAndRoundTrip() {
  using namespace enzo::hp;
  HPRefinementParams p;
  SetDefaultHPParams(p);
  CheckTrue(!HasNonDefaultHPParams(p), "default HP params are non-dirty");

  CheckTrue(ReadHPParamLine("HPSmoothQuantile = 0.98\n", p), "parse HPSmoothQuantile");
  CheckTrue(ReadHPParamLine("HPCellShockFallback = 1\n", p), "parse HPCellShockFallback");
  CheckTrue(ReadHPParamLine("HPShockHRefineMaxLevel = 5\n", p), "parse HPShockHRefineMaxLevel");
  CheckTrue(ReadHPParamLine("HPShockHRefineHotMaxLevel = 9\n", p),
            "parse HPShockHRefineHotMaxLevel");
  CheckTrue(ReadHPParamLine("HPShockHotMinTemp = 5.0e4\n", p), "parse HPShockHotMinTemp");
  CheckTrue(ReadHPParamLine("HPShockHotMinVelJump = 120.0\n", p), "parse HPShockHotMinVelJump");
  CheckTrue(ReadHPParamLine("HPShockHotRequireMetals = 1\n", p), "parse HPShockHotRequireMetals");
  CheckTrue(HasNonDefaultHPParams(p), "modified HP params are dirty");

  // Must accept hot max level exceeding MaximumRefinementLevel.
  MaximumRefinementLevel = 4;
  int ngh = 3;
  p.enabled = 1;
  ValidateAndNormalizeHPParams(p, ngh, HD_RK, WENO5);
  CheckTrue(ngh >= 3, "valid HP config with hot_max > MaximumRefinementLevel succeeds");

  // Round-trip through tmpfile().
  FILE *fp = std::tmpfile();
  CheckTrue(fp != nullptr, "tmpfile for HP round-trip");
  if (fp != nullptr) {
    WriteHPParams(fp, p);
    ENZO_TEST_REQUIRE(std::fseek(fp, 0L, SEEK_SET) == 0);
    HPRefinementParams p2;
    SetDefaultHPParams(p2);
    char line[256];
    while (std::fgets(line, sizeof(line), fp) != nullptr) {
      ReadHPParamLine(line, p2);
    }
    std::fclose(fp);
    CheckNear(static_cast<double>(p2.smooth_quantile), 0.98, 1.0e-6, "round-trip quantile");
    CheckTrue(p2.cell_shock_fallback == 1, "round-trip cell_shock_fallback");
    CheckTrue(p2.shock_h_refine_hot_max_level == 9, "round-trip shock_h_refine_hot_max_level");
    CheckNear(static_cast<double>(p2.shock_hot_min_temp), 5.0e4, 1.0e-1, "round-trip min_temp");
    CheckNear(static_cast<double>(p2.shock_hot_min_vel_jump), 120.0, 1.0e-4, "round-trip dv");
    CheckTrue(p2.shock_hot_require_metals == 1, "round-trip require_metals");
  }

  // Invalid configurations must fail loudly.
  HPRefinementParams bad;
  SetDefaultHPParams(bad);
  bad.smooth_quantile = Real(0.5);
  CheckTrue(ValidationFails(bad), "HPSmoothQuantile = 0.5 fails");
  SetDefaultHPParams(bad);
  bad.smooth_quantile = Real(1.01);
  CheckTrue(ValidationFails(bad), "HPSmoothQuantile = 1.01 fails");
  SetDefaultHPParams(bad);
  bad.smooth_quantile = std::numeric_limits<Real>::quiet_NaN();
  CheckTrue(ValidationFails(bad), "HPSmoothQuantile = NaN fails");
  SetDefaultHPParams(bad);
  bad.cell_shock_fallback = 2;
  CheckTrue(ValidationFails(bad), "HPCellShockFallback = 2 fails");
  SetDefaultHPParams(bad);
  bad.shock_hot_require_metals = -1;
  CheckTrue(ValidationFails(bad), "HPShockHotRequireMetals = -1 fails");
  SetDefaultHPParams(bad);
  bad.shock_hot_min_temp = Real(-1.0);
  CheckTrue(ValidationFails(bad), "HPShockHotMinTemp < 0 fails");
  SetDefaultHPParams(bad);
  bad.shock_hot_min_vel_jump = Real(-1.0);
  CheckTrue(ValidationFails(bad), "HPShockHotMinVelJump < 0 fails");
  SetDefaultHPParams(bad);
  bad.shock_h_refine_max_level = 6;
  bad.shock_h_refine_hot_max_level = 5;
  CheckTrue(ValidationFails(bad), "hot_max < shock_max fails");
  SetDefaultHPParams(bad);
  bad.shock_h_refine_max_level = -1;
  bad.shock_h_refine_hot_max_level = 6;
  CheckTrue(ValidationFails(bad), "hot_max >= 0 with shock_max < 0 fails");
}

// Setup a 3D grid with a smooth 3D wave, optional localized shock blob, and optional NaN cell.
void Populate3DPlanarShockGrid(grid &g, int n_act, int ngh, bool inject_nan,
                               bool inject_shock = true, bool with_dual_energy = false) {
  const int d = n_act + 2 * ngh;
  int dims[3] = {d, d, d};
  FLOAT left[3] = {FLOAT(0.0), FLOAT(0.0), FLOAT(0.0)};
  FLOAT right[3] = {FLOAT(1.0), FLOAT(1.0), FLOAT(1.0)};
  g.SetProcessorNumber(MyProcessorNumber);
  g.PrepareGrid(3, dims, left, right, 0);
  g.SetTime(FLOAT(0.0));
  g.SetHydroParameters(Real(0.3), 0, 0, 0);
  int ftypes[6] = {Density, TotalEnergy, Velocity1, Velocity2, Velocity3, InternalEnergy};
  ENZO_TEST_REQUIRE(g.AddFields(ftypes, with_dual_energy ? 6 : 5) == SUCCESS);

  Real *rho = g.AccessDensity();
  Real *te = g.AccessTotalEnergy();
  Real *vx = g.AccessVelocity1();
  Real *vy = g.AccessVelocity2();
  Real *vz = g.AccessVelocity3();
  Real *ge = with_dual_energy ? g.AccessGasEnergy() : nullptr;
  const double gm1 = static_cast<double>(Gamma - Real(1.0));
  const int mid_i = ngh + n_act / 2;

  for (int k = 0; k < d; ++k) {
    for (int j = 0; j < d; ++j) {
      for (int i = 0; i < d; ++i) {
        const std::size_t idx = static_cast<std::size_t>(i) +
                                static_cast<std::size_t>(d) *
                                    (static_cast<std::size_t>(j) +
                                     static_cast<std::size_t>(d) * static_cast<std::size_t>(k));
        const double x = (static_cast<double>(i - ngh) + 0.5) / n_act;
        const double y = (static_cast<double>(j - ngh) + 0.5) / n_act;
        const double z = (static_cast<double>(k - ngh) + 0.5) / n_act;
        double r =
            1.0 + 0.15 * std::sin(kTwoPi * x) * std::cos(kTwoPi * y) + 0.1 * std::sin(kTwoPi * z);
        double p = 1.0 + 0.08 * std::cos(kTwoPi * x);
        double u = 0.2 * std::sin(kTwoPi * y);
        // Inject a tiny localized shock blob (1 cell out of 16^3 = 4096) so < 1% is shocked.
        if (inject_shock && i == mid_i && j == ngh + 4 && k == ngh + 4) {
          r = 10.0;
          p = 20.0;
          u = -5.0;
        }
        rho[idx] = static_cast<Real>(r);
        vx[idx] = static_cast<Real>(u);
        vy[idx] = Real(0.0);
        vz[idx] = Real(0.0);
        const double e_int = p / (gm1 * r);
        te[idx] = static_cast<Real>(e_int + 0.5 * u * u);
        if (ge != nullptr) {
          ge[idx] = static_cast<Real>(e_int);
        }
      }
    }
  }
  if (inject_nan) {
    const std::size_t c_nan = static_cast<std::size_t>(ngh + 2) +
                              static_cast<std::size_t>(d) *
                                  (static_cast<std::size_t>(ngh + 2) +
                                   static_cast<std::size_t>(d) * static_cast<std::size_t>(ngh + 2));
    if (ge != nullptr) {
      ge[c_nan] = std::numeric_limits<Real>::quiet_NaN();
    } else {
      rho[c_nan] = std::numeric_limits<Real>::quiet_NaN();
    }
  }
}

void Test3DQuantileAndDeviceParity() {
  TopGridData meta;
  const int n_act = 16;
  const int ngh = 4;
  InitBaseGlobals(meta, 3, n_act, ngh);
  HPParams.enabled = 1;
  HPParams.smooth_quantile = Real(0.98);
  HPParams.shock_threshold = Real(0.45);
  HPParams.smooth_threshold = Real(0.18);

  grid g;
  Populate3DPlanarShockGrid(g, n_act, ngh, /*inject_nan=*/false);
  ENZO_TEST_REQUIRE(g.ComputeHPSmoothnessAndOrder() == SUCCESS);

  // Build exact sorted per-cell max_axis reference on host.
  enzo::hp::SmoothnessSensorDesc desc{};
  desc.rank = 3;
  for (int d = 0; d < 3; ++d) {
    desc.dims[d] = g.GetGridDimension(d);
    desc.start[d] = g.GetGridStartIndex(d);
    desc.end[d] = g.GetGridEndIndex(d);
  }
  desc.rho = g.AccessDensity();
  desc.te = g.AccessTotalEnergy();
  desc.vel[0] = g.AccessVelocity1();
  desc.vel[1] = g.AccessVelocity2();
  desc.vel[2] = g.AccessVelocity3();
  desc.high_recon = HPParams.high_scheme;
  desc.gm1 = Gamma - Real(1.0);
  desc.rho_floor = enzo::max(DensityFloor, Real(1.0e-20));
  desc.p_floor = Real(1.0e-20);
  desc.t_floor = enzo::max(TemperatureFloor, Real(1.0e-20));
  desc.shock_threshold = HPParams.shock_threshold;

  const std::int64_t n_cells = static_cast<std::int64_t>(n_act) * n_act * n_act;
  std::vector<Real> s_sorted;
  s_sorted.reserve(static_cast<std::size_t>(n_cells));
  Real e_ref = Real(0.0);
  for (int k = desc.start[2]; k <= desc.end[2]; ++k) {
    for (int j = desc.start[1]; j <= desc.end[1]; ++j) {
      for (int i = desc.start[0]; i <= desc.end[0]; ++i) {
        Real sc = Real(0.0), ec = Real(0.0);
        enzo::hp::eval_smooth_cell(desc, i, j, k, sc, ec);
        s_sorted.push_back(enzo::min(sc, Real(1.0)));
        if (ec > e_ref) {
          e_ref = ec;
        }
      }
    }
  }
  std::sort(s_sorted.begin(), s_sorted.end());
  const std::int64_t tail_allow = static_cast<std::int64_t>(
      (1.0 - static_cast<double>(HPParams.smooth_quantile)) * static_cast<double>(n_cells));
  const Real s_q_sorted = s_sorted[static_cast<std::size_t>(n_cells - 1 - tail_allow)];
  const Real s_max_sorted = s_sorted.back();

  const double bin_w = 1.0 / static_cast<double>(enzo::hp::kSmoothHistBins);
  CheckNear(static_cast<double>(g.GetMaxSmoothnessMetric()), static_cast<double>(s_max_sorted),
            1.0e-6, "3D MaxSmoothnessMetric matches exact sorted max");
  // Bin-max extraction matches sorted quantile within <= 1 bin width (exact when unique in bin).
  CheckNear(static_cast<double>(g.GetSmoothnessMetric()), static_cast<double>(s_q_sorted),
            bin_w + 1.0e-6, "3D SmoothnessMetric matches sorted q=0.98 quantile");
  CheckTrue(g.GetSmoothnessMetric() >= s_q_sorted - Real(1.0e-6),
            "bin-max quantile is never below sorted quantile");
  CheckTrue(g.GetMaxSmoothnessMetric() > HPParams.shock_threshold,
            "shocked cell pushes MaxSmoothnessMetric > shock_threshold");
  CheckTrue(g.GetSmoothnessMetric() < HPParams.smooth_threshold,
            "bulk smooth 3D patch keeps q=0.98 SmoothnessMetric < smooth_threshold");
  CheckTrue(g.GetTruncationErrorMetric() > Real(0.0),
            "truncation error evaluated on non-shocked cells despite shock cell");
  CheckNear(static_cast<double>(g.GetTruncationErrorMetric()), static_cast<double>(e_ref), 1.0e-6,
            "TruncationErrorMetric matches unshocked-cell reference");
  CheckTrue(g.GetLocalReconstructionOrder() == enzo::hp::kOrderHigh,
            "quantile-promoted patch reaches p=4 despite localized shock");

  // CPU vs GPU device-resident parity check when GPU offload is active.
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
  if (enzo::target::gpu_active()) {
    const Real host_max = g.GetMaxSmoothnessMetric();
    const Real host_q = g.GetSmoothnessMetric();
    const Real host_e = g.GetTruncationErrorMetric();
    g.RequireOnDevice(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
    g.SetMaxSmoothnessMetric(Real(0.0));
    g.SetSmoothnessMetric(Real(0.0));
    g.SetTruncationErrorMetric(Real(0.0));
    ENZO_TEST_REQUIRE(g.ComputeHPSmoothnessAndOrder() == SUCCESS);
    const double tol = (sizeof(Real) == 4) ? 1.0e-5 : 1.0e-12;
    CheckNear(static_cast<double>(g.GetMaxSmoothnessMetric()), static_cast<double>(host_max), tol,
              "GPU MaxSmoothnessMetric matches host");
    CheckNear(static_cast<double>(g.GetSmoothnessMetric()), static_cast<double>(host_q), tol,
              "GPU SmoothnessMetric matches host");
    CheckNear(static_cast<double>(g.GetTruncationErrorMetric()), static_cast<double>(host_e), tol,
              "GPU TruncationErrorMetric matches host");
  }
#endif

  // Isolated NaN-to-bin-255 safety checks on purely smooth grids (no co-injected shock blob).
  grid g_nan_rho;
  Populate3DPlanarShockGrid(g_nan_rho, n_act, ngh, /*inject_nan=*/true, /*inject_shock=*/false);
  HPParams.smooth_quantile = Real(1.0);
  ENZO_TEST_REQUIRE(g_nan_rho.ComputeHPSmoothnessAndOrder() == SUCCESS);
  CheckNear(static_cast<double>(g_nan_rho.GetMaxSmoothnessMetric()), 1.0, 1.0e-6,
            "isolated rho NaN on smooth grid routes to bin 255 with value 1.0");
  CheckTrue(enzo::device::is_finite_bits(g_nan_rho.GetSmoothnessMetric()),
            "SmoothnessMetric remains finite with isolated rho NaN cell");

  // DualEnergyFormalism isolated GasEnergy NaN on purely smooth grid must also route to 1.0.
  DualEnergyFormalism = 1;
  grid g_nan_ge;
  Populate3DPlanarShockGrid(g_nan_ge, n_act, ngh, /*inject_nan=*/true, /*inject_shock=*/false,
                            /*with_dual_energy=*/true);
  ENZO_TEST_REQUIRE(g_nan_ge.ComputeHPSmoothnessAndOrder() == SUCCESS);
  CheckNear(static_cast<double>(g_nan_ge.GetMaxSmoothnessMetric()), 1.0, 1.0e-6,
            "isolated DualEnergy GasEnergy NaN on smooth grid routes to bin 255 (1.0)");
  DualEnergyFormalism = 0;

  // Isolated Velocity1 NaN on purely smooth grid must also route to 1.0.
  grid g_nan_vx;
  Populate3DPlanarShockGrid(g_nan_vx, n_act, ngh, /*inject_nan=*/false, /*inject_shock=*/false);
  const int d_tot = n_act + 2 * ngh;
  const std::size_t c_nan_v =
      static_cast<std::size_t>(ngh + 3) +
      static_cast<std::size_t>(d_tot) *
          (static_cast<std::size_t>(ngh + 3) +
           static_cast<std::size_t>(d_tot) * static_cast<std::size_t>(ngh + 3));
  g_nan_vx.AccessVelocity1()[c_nan_v] = std::numeric_limits<Real>::quiet_NaN();
  ENZO_TEST_REQUIRE(g_nan_vx.ComputeHPSmoothnessAndOrder() == SUCCESS);
  CheckNear(static_cast<double>(g_nan_vx.GetMaxSmoothnessMetric()), 1.0, 1.0e-6,
            "isolated Velocity1 NaN on smooth grid routes to bin 255 (1.0)");
}

void RunSod1DSingleStep(int use_fofc, int cell_fb, int use_char, bool force_host,
                        std::vector<Real> &rho_out, std::vector<Real> &z_out) {
  const int n_act = 64;
  const int ngh = 4;
  TopGridData meta;
  InitBaseGlobals(meta, 1, n_act, ngh);
  HydroMethod = HD_RK;
  ReconstructionMethod = WENO5;
  RiemannSolver = HLLC;
  TimeStepping = 2;
  NoMultiSpeciesButColors = 1;
  NColor = 1;
  HPParams.use_fofc = use_fofc;
  HPParams.cell_shock_fallback = cell_fb;
  HPParams.use_char_projection = use_char;

  grid g;
  int dims[3] = {n_act + 2 * ngh, 1, 1};
  FLOAT left[3] = {FLOAT(0.0), FLOAT(0.0), FLOAT(0.0)};
  FLOAT right[3] = {FLOAT(1.0), FLOAT(1.0), FLOAT(1.0)};
  g.SetProcessorNumber(MyProcessorNumber);
  g.PrepareGrid(1, dims, left, right, 0);
  g.SetTime(FLOAT(0.0));
  g.SetHydroParameters(Real(0.3), 0, 0, 0);
  int ftypes[6] = {Density, TotalEnergy, Velocity1, Velocity2, Velocity3, Metallicity};
  ENZO_TEST_REQUIRE(g.AddFields(ftypes, 6) == SUCCESS);

  Real *rho = g.AccessDensity();
  Real *te = g.AccessTotalEnergy();
  Real *vx = g.AccessVelocity1();
  Real *vy = g.AccessVelocity2();
  Real *vz = g.AccessVelocity3();
  Real *met = g.AccessBaryonField(5);
  const double gm1 = static_cast<double>(Gamma - Real(1.0));
  for (int i = 0; i < n_act; ++i) {
    const double x = (static_cast<double>(i) + 0.5) / n_act;
    const bool is_l = (x < 0.5);
    const double r = is_l ? 1.0 : 0.125;
    const double p = is_l ? 1.0 : 0.1;
    rho[ngh + i] = static_cast<Real>(r);
    vx[ngh + i] = Real(0.0);
    vy[ngh + i] = Real(0.0);
    vz[ngh + i] = Real(0.0);
    te[ngh + i] = static_cast<Real>(p / (gm1 * r));
    met[ngh + i] = static_cast<Real>(is_l ? (0.02 * r) : 0.0);
  }
  for (int f = 0; f < 6; ++f) {
    FillOutflow1D(g.AccessBaryonField(f), n_act, ngh);
  }
  g.CopyBaryonFieldToOldBaryonField();
  g.SetTimeStep(Real(0.002));

  grid *gp = &g;
  int nsub = 0;
  fluxes **sf = nullptr;
  const auto prev_mode = enzo::target::device_mode();
  if (force_host && enzo::target::gpu_active()) {
    enzo::target::set_device_mode(enzo::target::DeviceMode::kCpu);
  }
  for (int st = 0; st < 2; ++st) {
    g.RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
    for (int f = 0; f < 6; ++f) {
      FillOutflow1D(g.AccessBaryonField(f), n_act, ngh);
    }
    ENZO_TEST_REQUIRE(grid::SolveRK2_Batch(&gp, 1, st, 0, &nsub, &sf) == SUCCESS);
  }
  if (force_host && prev_mode != enzo::target::device_mode()) {
    enzo::target::set_device_mode(prev_mode);
  }
  g.RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
  rho_out.resize(static_cast<std::size_t>(n_act));
  z_out.resize(static_cast<std::size_t>(n_act));
  for (int i = 0; i < n_act; ++i) {
    rho_out[static_cast<std::size_t>(i)] = rho[ngh + i];
    z_out[static_cast<std::size_t>(i)] = met[ngh + i];
  }
}

void RunSod2DTransverse(int cell_fb, std::vector<Real> &rho_out) {
  const int nx = 24;
  const int ny = 24;
  const int ngh = 4;
  TopGridData meta;
  InitBaseGlobals(meta, 2, nx, ngh);
  HydroMethod = HD_RK;
  ReconstructionMethod = WENO5;
  RiemannSolver = HLLC;
  TimeStepping = 2;
  HPParams.use_transverse_laplacian = 1;
  HPParams.cell_shock_fallback = cell_fb;
  HPParams.use_char_projection = 1;

  grid g;
  int dims[3] = {nx + 2 * ngh, ny + 2 * ngh, 1};
  FLOAT left[3] = {FLOAT(0.0), FLOAT(0.0), FLOAT(0.0)};
  FLOAT right[3] = {FLOAT(1.0), FLOAT(1.0), FLOAT(1.0)};
  g.SetProcessorNumber(MyProcessorNumber);
  g.PrepareGrid(2, dims, left, right, 0);
  g.SetTime(FLOAT(0.0));
  g.SetHydroParameters(Real(0.25), 0, 0, 0);
  int ftypes[5] = {Density, TotalEnergy, Velocity1, Velocity2, Velocity3};
  ENZO_TEST_REQUIRE(g.AddFields(ftypes, 5) == SUCCESS);

  Real *rho = g.AccessDensity();
  Real *te = g.AccessTotalEnergy();
  Real *vx = g.AccessVelocity1();
  Real *vy = g.AccessVelocity2();
  Real *vz = g.AccessVelocity3();
  const int dx = nx + 2 * ngh;
  const double gm1 = static_cast<double>(Gamma - Real(1.0));
  for (int j = 0; j < ny; ++j) {
    for (int i = 0; i < nx; ++i) {
      const std::size_t idx = static_cast<std::size_t>(i + ngh) +
                              static_cast<std::size_t>(j + ngh) * static_cast<std::size_t>(dx);
      const double x = (static_cast<double>(i) + 0.5) / nx;
      const double y = (static_cast<double>(j) + 0.5) / ny;
      const bool is_l = (x + 0.5 * y < 0.75);
      const double r = is_l ? 1.0 : 0.125;
      const double p = is_l ? 1.0 : 0.1;
      rho[idx] = static_cast<Real>(r);
      vx[idx] = Real(0.0);
      vy[idx] = Real(0.0);
      vz[idx] = Real(0.0);
      te[idx] = static_cast<Real>(p / (gm1 * r));
    }
  }
  for (int f = 0; f < 5; ++f) {
    FillOutflow2D(g.AccessBaryonField(f), nx, ny, ngh);
  }
  g.CopyBaryonFieldToOldBaryonField();
  g.SetTimeStep(Real(0.002));

  grid *gp = &g;
  int nsub = 0;
  fluxes **sf = nullptr;
  for (int st = 0; st < 2; ++st) {
    g.RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
    for (int f = 0; f < 5; ++f) {
      FillOutflow2D(g.AccessBaryonField(f), nx, ny, ngh);
    }
    ENZO_TEST_REQUIRE(grid::SolveRK2_Batch(&gp, 1, st, 0, &nsub, &sf) == SUCCESS);
  }
  g.RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
  rho_out.resize(static_cast<std::size_t>(nx) * static_cast<std::size_t>(ny));
  for (int j = 0; j < ny; ++j) {
    for (int i = 0; i < nx; ++i) {
      rho_out[static_cast<std::size_t>(i) +
              static_cast<std::size_t>(j) * static_cast<std::size_t>(nx)] =
          rho[static_cast<std::size_t>(i + ngh) +
              static_cast<std::size_t>(j + ngh) * static_cast<std::size_t>(dx)];
    }
  }
}

// Run a 2D x-aligned planar Sod shock with Metallicity to test transverse shock delegation.
void RunSod2DPlanarX(int use_trans, int cell_fb, std::vector<Real> &rho_out,
                     std::vector<Real> &z_out) {
  const int nx = 32;
  const int ny = 8;
  const int ngh = 4;
  TopGridData meta;
  InitBaseGlobals(meta, 2, nx, ngh);
  meta.TopGridDims[1] = ny;
  HydroMethod = HD_RK;
  ReconstructionMethod = WENO5;
  RiemannSolver = HLLC;
  TimeStepping = 2;
  NoMultiSpeciesButColors = 1;
  NColor = 1;
  HPParams.use_transverse_laplacian = use_trans;
  HPParams.cell_shock_fallback = cell_fb;
  HPParams.use_char_projection = 1;

  grid g;
  int dims[3] = {nx + 2 * ngh, ny + 2 * ngh, 1};
  FLOAT left[3] = {FLOAT(0.0), FLOAT(0.0), FLOAT(0.0)};
  FLOAT right[3] = {FLOAT(1.0), FLOAT(1.0), FLOAT(1.0)};
  g.SetProcessorNumber(MyProcessorNumber);
  g.PrepareGrid(2, dims, left, right, 0);
  g.SetTime(FLOAT(0.0));
  g.SetHydroParameters(Real(0.25), 0, 0, 0);
  int ftypes[6] = {Density, TotalEnergy, Velocity1, Velocity2, Velocity3, Metallicity};
  ENZO_TEST_REQUIRE(g.AddFields(ftypes, 6) == SUCCESS);

  Real *rho = g.AccessDensity();
  Real *te = g.AccessTotalEnergy();
  Real *vx = g.AccessVelocity1();
  Real *vy = g.AccessVelocity2();
  Real *vz = g.AccessVelocity3();
  Real *met = g.AccessBaryonField(5);
  const int dx = nx + 2 * ngh;
  const double gm1 = static_cast<double>(Gamma - Real(1.0));
  for (int j = 0; j < ny; ++j) {
    for (int i = 0; i < nx; ++i) {
      const std::size_t idx = static_cast<std::size_t>(i + ngh) +
                              static_cast<std::size_t>(j + ngh) * static_cast<std::size_t>(dx);
      const double x = (static_cast<double>(i) + 0.5) / nx;
      const bool is_l = (x < 0.5);
      const double r = is_l ? 1.0 : 0.125;
      const double p = is_l ? 1.0 : 0.1;
      rho[idx] = static_cast<Real>(r);
      vx[idx] = Real(0.0);
      vy[idx] = Real(0.0);
      vz[idx] = Real(0.0);
      te[idx] = static_cast<Real>(p / (gm1 * r));
      met[idx] = static_cast<Real>(is_l ? (0.02 * r) : 0.0);
    }
  }
  for (int f = 0; f < 6; ++f) {
    FillOutflow2D(g.AccessBaryonField(f), nx, ny, ngh);
  }
  g.CopyBaryonFieldToOldBaryonField();
  g.SetTimeStep(Real(0.002));

  grid *gp = &g;
  int nsub = 0;
  fluxes **sf = nullptr;
  for (int st = 0; st < 2; ++st) {
    g.RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
    for (int f = 0; f < 6; ++f) {
      FillOutflow2D(g.AccessBaryonField(f), nx, ny, ngh);
    }
    ENZO_TEST_REQUIRE(grid::SolveRK2_Batch(&gp, 1, st, 0, &nsub, &sf) == SUCCESS);
  }
  g.RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
  const int j_mid = ny / 2;
  rho_out.resize(static_cast<std::size_t>(nx));
  z_out.resize(static_cast<std::size_t>(nx));
  for (int i = 0; i < nx; ++i) {
    const std::size_t idx = static_cast<std::size_t>(i + ngh) +
                            static_cast<std::size_t>(j_mid + ngh) * static_cast<std::size_t>(dx);
    rho_out[static_cast<std::size_t>(i)] = rho[idx];
    z_out[static_cast<std::size_t>(i)] = met[idx];
  }
}

double RunSmoothAcousticError(int n_act, int cell_fb) {
  const int ngh = 4;
  TopGridData meta;
  InitBaseGlobals(meta, 1, n_act, ngh);
  HydroMethod = HD_RK;
  ReconstructionMethod = WENO5;
  RiemannSolver = HLLC;
  TimeStepping = 3;
  HPParams.cell_shock_fallback = cell_fb;
  HPParams.use_char_projection = 1;

  grid g;
  int dims[3] = {n_act + 2 * ngh, 1, 1};
  FLOAT left[3] = {FLOAT(0.0), FLOAT(0.0), FLOAT(0.0)};
  FLOAT right[3] = {FLOAT(1.0), FLOAT(1.0), FLOAT(1.0)};
  g.SetProcessorNumber(MyProcessorNumber);
  g.PrepareGrid(1, dims, left, right, 0);
  g.SetTime(FLOAT(0.0));
  g.SetHydroParameters(Real(0.4), 0, 0, 0);
  int ftypes[5] = {Density, TotalEnergy, Velocity1, Velocity2, Velocity3};
  ENZO_TEST_REQUIRE(g.AddFields(ftypes, 5) == SUCCESS);

  const double gamma_d = 5.0 / 3.0;
  const double p0 = 1.0 / gamma_d;
  const double amp = (sizeof(Real) == 4) ? 1.0e-3 : 1.0e-6;
  const double dx = 1.0 / static_cast<double>(n_act);
  Real *rho = g.AccessDensity();
  Real *te = g.AccessTotalEnergy();
  Real *vx = g.AccessVelocity1();
  std::vector<double> rho_init(static_cast<std::size_t>(n_act));
  for (int i = 0; i < n_act; ++i) {
    const double x0 = i * dx;
    const double s_avg = -(std::cos(kTwoPi * (x0 + dx)) - std::cos(kTwoPi * x0)) / (kTwoPi * dx);
    const double r = 1.0 + amp * s_avg;
    const double v = amp * s_avg;
    const double p = p0 * (1.0 + gamma_d * amp * s_avg);
    rho[ngh + i] = static_cast<Real>(r);
    vx[ngh + i] = static_cast<Real>(v);
    te[ngh + i] = static_cast<Real>(p / ((gamma_d - 1.0) * r) + 0.5 * v * v);
    rho_init[static_cast<std::size_t>(i)] = r;
  }
  const int nsteps = std::max(1, static_cast<int>(std::ceil(1.0 / (0.3 * dx))));
  const double dt = 1.0 / static_cast<double>(nsteps);
  g.SetTimeStep(static_cast<Real>(dt));
  grid *gp = &g;
  int nsub = 0;
  fluxes **sf = nullptr;
  for (int step = 0; step < nsteps; ++step) {
    g.CopyBaryonFieldToOldBaryonField();
    for (int st = 0; st < 3; ++st) {
      g.RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
      FillPeriodic1D(rho, n_act, ngh);
      FillPeriodic1D(vx, n_act, ngh);
      FillPeriodic1D(te, n_act, ngh);
      ENZO_TEST_REQUIRE(grid::SolveRK2_Batch(&gp, 1, st, 0, &nsub, &sf) == SUCCESS);
    }
  }
  g.RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
  double l1 = 0.0;
  for (int i = 0; i < n_act; ++i) {
    l1 += std::fabs(static_cast<double>(rho[ngh + i]) - rho_init[static_cast<std::size_t>(i)]);
  }
  return l1 / n_act;
}

void TestCellLocalFallbackAndParity() {
  const double tol = (sizeof(Real) == 4) ? 2.0e-5 : 1.0e-12;
  for (int use_char : {0, 1}) {
    std::vector<Real> rho_cpu, z_cpu, rho_fofc, z_fofc, rho_nofb, z_nofb;
    RunSod1DSingleStep(/*use_fofc=*/0, /*cell_fb=*/1, use_char, /*force_host=*/true, rho_cpu,
                       z_cpu);
    RunSod1DSingleStep(/*use_fofc=*/1, /*cell_fb=*/1, use_char, /*force_host=*/true, rho_fofc,
                       z_fofc);
    RunSod1DSingleStep(/*use_fofc=*/0, /*cell_fb=*/0, use_char, /*force_host=*/true, rho_nofb,
                       z_nofb);

    double max_drho_fofc = 0.0, max_dz_fofc = 0.0, max_drho_nofb = 0.0;
    for (std::size_t i = 0; i < rho_cpu.size(); ++i) {
      max_drho_fofc = std::max(max_drho_fofc, std::fabs(double(rho_cpu[i] - rho_fofc[i])));
      max_dz_fofc = std::max(max_dz_fofc, std::fabs(double(z_cpu[i] - z_fofc[i])));
      max_drho_nofb = std::max(max_drho_nofb, std::fabs(double(rho_cpu[i] - rho_nofb[i])));
    }
    CheckNear(max_drho_fofc, 0.0, tol, "CPU-row vs FOFC core parity with cell_shock_fallback=1");
    CheckNear(max_dz_fofc, 0.0, tol, "CPU-row vs FOFC species parity with cell_shock_fallback=1");
    CheckTrue(max_drho_nofb > 1.0e-5, "cell_shock_fallback=1 actively modifies shocked Sod cells");

#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
    if (enzo::target::gpu_active()) {
      std::vector<Real> rho_gpu, z_gpu;
      RunSod1DSingleStep(/*use_fofc=*/0, /*cell_fb=*/1, use_char, /*force_host=*/false, rho_gpu,
                         z_gpu);
      double max_drho_gpu = 0.0, max_dz_gpu = 0.0;
      for (std::size_t i = 0; i < rho_cpu.size(); ++i) {
        max_drho_gpu = std::max(max_drho_gpu, std::fabs(double(rho_cpu[i] - rho_gpu[i])));
        max_dz_gpu = std::max(max_dz_gpu, std::fabs(double(z_cpu[i] - z_gpu[i])));
      }
      CheckNear(max_drho_gpu, 0.0, tol, "CPU-row vs GPU-fast core parity with cell_shock_fallback");
      CheckNear(max_dz_gpu, 0.0, tol,
                "CPU-row vs GPU-fast species parity with cell_shock_fallback");
    }
#endif
  }

  // Verify 2D transverse Laplacian suppression changes oblique Sod fluxes cleanly.
  std::vector<Real> rho_t_off, rho_t_on;
  RunSod2DTransverse(/*cell_fb=*/0, rho_t_off);
  RunSod2DTransverse(/*cell_fb=*/1, rho_t_on);
  double max_dt = 0.0;
  for (std::size_t i = 0; i < rho_t_off.size(); ++i) {
    CheckTrue(enzo::device::is_finite_bits(rho_t_on[i]) && rho_t_on[i] > Real(0.0),
              "2D transverse shock fallback stays finite & positive");
    max_dt = std::max(max_dt, std::fabs(double(rho_t_on[i] - rho_t_off[i])));
  }
  CheckTrue(max_dt > 1.0e-5, "transverse Laplacian suppression active on oblique shock");

  // Verify 2D planar x-shock with use_trans=1, cell_fb=1 delegates to 1D primitive PLM fallback
  // identically to use_trans=0, cell_fb=1 (both core rho and Metallicity), and differs from fb=0.
  std::vector<Real> rho_px_t1_fb1, z_px_t1_fb1, rho_px_t0_fb1, z_px_t0_fb1;
  std::vector<Real> rho_px_t1_fb0, z_px_t1_fb0;
  RunSod2DPlanarX(/*use_trans=*/1, /*cell_fb=*/1, rho_px_t1_fb1, z_px_t1_fb1);
  RunSod2DPlanarX(/*use_trans=*/0, /*cell_fb=*/1, rho_px_t0_fb1, z_px_t0_fb1);
  RunSod2DPlanarX(/*use_trans=*/1, /*cell_fb=*/0, rho_px_t1_fb0, z_px_t1_fb0);
  double max_px_drho = 0.0, max_px_dz = 0.0, max_px_fb_diff = 0.0;
  for (std::size_t i = 0; i < rho_px_t1_fb1.size(); ++i) {
    max_px_drho = std::max(max_px_drho, std::fabs(double(rho_px_t1_fb1[i] - rho_px_t0_fb1[i])));
    max_px_dz = std::max(max_px_dz, std::fabs(double(z_px_t1_fb1[i] - z_px_t0_fb1[i])));
    max_px_fb_diff =
        std::max(max_px_fb_diff, std::fabs(double(rho_px_t1_fb1[i] - rho_px_t1_fb0[i])));
  }
  CheckNear(max_px_drho, 0.0, tol,
            "2D transverse planar shock delegates to 1D PLM fallback (rho parity)");
  CheckNear(max_px_dz, 0.0, tol,
            "2D transverse planar shock delegates to 1D PLM fallback (metal parity)");
  CheckTrue(max_px_fb_diff > 1.0e-5,
            "2D transverse planar shock actively demotes shocked faces to PLM");

  // Smooth wave convergence: cell_shock_fallback=1 must match cell_shock_fallback=0 identically.
  const double err_off = RunSmoothAcousticError(32, 0);
  const double err_on = RunSmoothAcousticError(32, 1);
  CheckNear(err_on, err_off, (sizeof(Real) == 4) ? 1.0e-7 : 1.0e-14,
            "smooth WENO5 wave unaffected by cell_shock_fallback=1");
}

void SetupHotShockGrid(grid &g, int n_act, int ngh, double temp_k, double z_frac_l, double dv_kms,
                       double z_frac_r = -1.0) {
  if (z_frac_r < 0.0) {
    z_frac_r = z_frac_l;
  }
  const int d = n_act + 2 * ngh;
  int dims[3] = {d, d, d};
  FLOAT left[3] = {FLOAT(0.0), FLOAT(0.0), FLOAT(0.0)};
  FLOAT right[3] = {FLOAT(1.0), FLOAT(1.0), FLOAT(1.0)};
  g.SetProcessorNumber(MyProcessorNumber);
  g.PrepareGrid(3, dims, left, right, 0);
  g.SetTime(FLOAT(0.0));
  g.SetHydroParameters(Real(0.3), 0, 0, 0);
  int ftypes[6] = {Density, TotalEnergy, Velocity1, Velocity2, Velocity3, Metallicity};
  ENZO_TEST_REQUIRE(g.AddFields(ftypes, 6) == SUCCESS);

  // Use simple unit scaling: VelocityUnits = 1 km/s = 1e5 cm/s so code velocity is km/s.
  GlobalDensityUnits = 1.0e-24;
  GlobalLengthUnits = 3.08567758e21;
  GlobalTimeUnits = GlobalLengthUnits / enzo::phys::km_cm;
  GlobalMassUnits = GlobalDensityUnits * std::pow(GlobalLengthUnits, 3.0);
  Real den_u = Real(1.0), len_u = Real(1.0), temp_u = Real(1.0), time_u = Real(1.0);
  Real vel_u = Real(1.0);
  ENZO_TEST_REQUIRE(GetUnits(&den_u, &len_u, &temp_u, &time_u, &vel_u, FLOAT(0.0)) == SUCCESS);

  Real *rho = g.AccessDensity();
  Real *te = g.AccessTotalEnergy();
  Real *vx = g.AccessVelocity1();
  Real *vy = g.AccessVelocity2();
  Real *vz = g.AccessVelocity3();
  Real *met = g.AccessBaryonField(5);
  const double gm1 = static_cast<double>(Gamma - Real(1.0));
  const int mid_i = ngh + n_act / 2;

  for (int k = 0; k < d; ++k) {
    for (int j = 0; j < d; ++j) {
      for (int i = 0; i < d; ++i) {
        const std::size_t idx = static_cast<std::size_t>(i) +
                                static_cast<std::size_t>(d) *
                                    (static_cast<std::size_t>(j) +
                                     static_cast<std::size_t>(d) * static_cast<std::size_t>(k));
        const bool is_l = (i < mid_i);
        const double r = is_l ? 4.0 : 1.0;
        const double t_cell = is_l ? temp_k : (0.1 * temp_k);
        const double e_th = t_cell / (static_cast<double>(Mu) * gm1 * static_cast<double>(temp_u));
        const double u = is_l ? (0.5 * dv_kms) : (-0.5 * dv_kms);
        rho[idx] = static_cast<Real>(r);
        vx[idx] = static_cast<Real>(u);
        vy[idx] = Real(0.0);
        vz[idx] = Real(0.0);
        te[idx] = static_cast<Real>(e_th + 0.5 * u * u);
        met[idx] = static_cast<Real>((is_l ? z_frac_l : z_frac_r) * r);
      }
    }
  }
}

void TestHotShockVsColdShockGating() {
  TopGridData meta;
  const int n_act = 12;
  const int ngh = 4;
  InitBaseGlobals(meta, 3, n_act, ngh);
  HPParams.enabled = 1;
  HPParams.shock_h_refine_max_level = 5;
  HPParams.shock_h_refine_hot_max_level = 9;
  HPParams.shock_hot_min_temp = Real(3.0e4);
  HPParams.shock_hot_min_vel_jump = Real(0.0);
  HPParams.shock_hot_require_metals = 1;
  EnrichedMetalFraction = Real(1.0e-8);
  MinimumPressureJumpForRefinement = Real(0.5);
  MinimumEnergyRatioForRefinement = Real(0.01);
  MaximumRefinementLevel = 9;

  // Case A: Hot (1e6 K) metal-enriched SN shock at L8 with method = {3} and with {1} (no 3).
  for (int method : {3, 1}) {
    for (int m = 0; m < MAX_FLAGGING_METHODS; ++m) {
      CellFlaggingMethod[m] = INT_UNDEFINED;
    }
    CellFlaggingMethod[0] = method;
    grid g_hot;
    SetupHotShockGrid(g_hot, n_act, ngh, 1.0e6, 1.0e-3, 100.0);
    g_hot.ClearFlaggingField();
    int n_flagged = 0;
    ENZO_TEST_REQUIRE(g_hot.SetFlaggingField(n_flagged, /*level=*/8) == SUCCESS);
    CheckTrue(n_flagged > 0, (method == 3) ? "L8 hot SN shock refined with method 3"
                                           : "L8 hot SN shock refined with method 1 (no 3)");
  }

  // Case B: Cold (1e4 K) floor-metallicity shock at L6 is capped (0 flagged).
  for (int m = 0; m < MAX_FLAGGING_METHODS; ++m) {
    CellFlaggingMethod[m] = INT_UNDEFINED;
  }
  CellFlaggingMethod[0] = 3;
  grid g_cold;
  SetupHotShockGrid(g_cold, n_act, ngh, 1.0e4, 1.0e-20, 100.0);
  g_cold.ClearFlaggingField();
  int n_cold = 0;
  ENZO_TEST_REQUIRE(g_cold.SetFlaggingField(n_cold, /*level=*/6) == SUCCESS);
  CheckTrue(n_cold == 0, "L6 cold floor-metal shock is capped (0 flagged)");

  // Case C: Hot (1e6 K) pristine shock at L6 blocked when HPShockHotRequireMetals = 1.
  grid g_prist;
  SetupHotShockGrid(g_prist, n_act, ngh, 1.0e6, 1.0e-20, 100.0);
  g_prist.ClearFlaggingField();
  int n_prist = 0;
  ENZO_TEST_REQUIRE(g_prist.SetFlaggingField(n_prist, /*level=*/6) == SUCCESS);
  CheckTrue(n_prist == 0, "L6 hot pristine shock blocked by HPShockHotRequireMetals=1");

  // Case D: Velocity-jump threshold filters slower hot shock and keeps faster one.
  HPParams.shock_hot_min_vel_jump = Real(500.0);
  grid g_slow;
  SetupHotShockGrid(g_slow, n_act, ngh, 1.0e6, 1.0e-3, 100.0);
  g_slow.ClearFlaggingField();
  int n_slow = 0;
  ENZO_TEST_REQUIRE(g_slow.SetFlaggingField(n_slow, /*level=*/6) == SUCCESS);
  CheckTrue(n_slow == 0, "hot shock below HPShockHotMinVelJump is rejected");

  grid g_fast;
  SetupHotShockGrid(g_fast, n_act, ngh, 1.0e6, 1.0e-3, 600.0);
  g_fast.ClearFlaggingField();
  int n_fast = 0;
  ENZO_TEST_REQUIRE(g_fast.SetFlaggingField(n_fast, /*level=*/6) == SUCCESS);
  CheckTrue(n_fast > 0, "hot shock above HPShockHotMinVelJump is refined");

  // Case E: Zoom-in MustRefineParticles guard suppresses hot-shock flagging when
  // level < MustRefineParticlesRefineToLevel && MustRefineParticlesCreateParticles > 0.
  HPParams.shock_hot_min_vel_jump = Real(0.0);
  MustRefineParticlesCreateParticles = 1;
  MustRefineParticlesRefineToLevel = 8;
  grid g_zoom;
  SetupHotShockGrid(g_zoom, n_act, ngh, 1.0e6, 1.0e-3, 100.0);
  g_zoom.ClearFlaggingField();
  int n_zoom = 0;
  ENZO_TEST_REQUIRE(g_zoom.SetFlaggingField(n_zoom, /*level=*/6) == SUCCESS);
  CheckTrue(n_zoom == 0, "hot-shock flagging respects zoom-in MustRefineParticlesRefineToLevel");
  MustRefineParticlesCreateParticles = 0;
  MustRefineParticlesRefineToLevel = 0;

  // Case F: Uncapped smooth patch (!hp_cap_shock) skips hot-shock host pass cleanly.
  grid g_smooth;
  Populate3DPlanarShockGrid(g_smooth, n_act, ngh, /*inject_nan=*/false, /*inject_shock=*/false);
  g_smooth.ClearFlaggingField();
  for (int m = 0; m < MAX_FLAGGING_METHODS; ++m) {
    CellFlaggingMethod[m] = INT_UNDEFINED;
  }
  CellFlaggingMethod[0] = 3;
  int n_smooth = 0;
  ENZO_TEST_REQUIRE(g_smooth.SetFlaggingField(n_smooth, /*level=*/6) == SUCCESS);
  CheckTrue(g_smooth.GetMaxSmoothnessMetric() <= HPParams.shock_threshold,
            "smooth patch has MaxSmoothnessMetric <= shock_threshold (!hp_cap_shock)");
  CheckTrue(n_smooth == 0, "smooth uncapped patch skips hot-shock refinement");

  // Case G: Asymmetric blastwave into pristine gas (Z_L = 1e-3, Z_R = 0.0) flags leading
  // pristine shock cell via 3-cell (i-1, i, i+1) metallicity stencil matching t_max.
  grid g_asym;
  SetupHotShockGrid(g_asym, n_act, ngh, 1.0e6, 1.0e-3, 100.0, /*z_frac_r=*/0.0);
  g_asym.ClearFlaggingField();
  int n_asym = 0;
  ENZO_TEST_REQUIRE(g_asym.SetFlaggingField(n_asym, /*level=*/6) == SUCCESS);
  CheckTrue(n_asym > 0, "asymmetric blastwave into pristine gas refines with RequireMetals=1");
  const int d_asym = n_act + 2 * ngh;
  const int mid_i = ngh + n_act / 2;
  const std::size_t lead_idx =
      static_cast<std::size_t>(mid_i) +
      static_cast<std::size_t>(d_asym) *
          (static_cast<std::size_t>(ngh + n_act / 2) +
           static_cast<std::size_t>(d_asym) * static_cast<std::size_t>(ngh + n_act / 2));
  CheckTrue(g_asym.GetFlaggingFieldHost()[lead_idx] > 0,
            "leading pristine cell adjacent to enriched blastwave is flagged via 3-cell Z stencil");
}

void TestProlongationZeroAndTraceSpecies() {
  using namespace enzo::rk::hp;
  const int pdim[3] = {8, 8, 8};
  const int cdim[3] = {4, 4, 4};
  const int p_sub[3] = {3, 3, 3};
  const int ref[3] = {2, 2, 2};
  std::vector<Real> p_zero(static_cast<std::size_t>(512), Real(0.0));
  std::vector<Real> c_zero(static_cast<std::size_t>(64), Real(-1.0));
  prolong_field_hp(3, p_zero.data(), pdim, p_sub, ref, c_zero.data(), cdim, FifthOrderWENOZ,
                   /*apply_floor=*/true, Real(0.0));
  for (Real v : c_zero) {
    CheckTrue(v == Real(0.0), "exact 0.0 unenriched tracer stays exactly 0.0");
  }

  std::vector<Real> p_trace(static_cast<std::size_t>(512), Real(0.0));
  for (int k = 0; k < 8; ++k) {
    for (int j = 0; j < 8; ++j) {
      for (int i = 4; i < 8; ++i) {
        p_trace[static_cast<std::size_t>(i) +
                std::size_t(8) * (static_cast<std::size_t>(j) +
                                  std::size_t(8) * static_cast<std::size_t>(k))] = Real(1.0e-25);
      }
    }
  }
  std::vector<Real> c_trace(static_cast<std::size_t>(64), Real(-1.0));
  prolong_field_hp(3, p_trace.data(), pdim, p_sub, ref, c_trace.data(), cdim, FifthOrderWENOZ,
                   /*apply_floor=*/true, Real(0.0));
  Real trace_max = Real(0.0);
  for (Real v : c_trace) {
    CheckTrue(v >= Real(0.0), "trace-species step prolongation stays non-negative");
    if (v > trace_max) {
      trace_max = v;
    }
  }
  CheckTrue(trace_max > Real(0.5e-25) && trace_max < Real(2.0e-25),
            "trace-species 1e-25 step preserves magnitude without inflation");
}

#ifdef USE_MPI
void TestMPIBitPackedShockSync() {
  if (NumberOfProcessors < 2) {
    return;
  }
  TopGridData meta;
  const int n_act = 16;
  const int ngh = 4;
  InitBaseGlobals(meta, 3, n_act, ngh);
  HPParams.enabled = 1;
  HPParams.smooth_quantile = Real(0.98);
  HPParams.shock_threshold = Real(0.45);
  HPParams.smooth_threshold = Real(0.18);
  MaximumRefinementLevel = 0;

  // Grid owned by rank 0 has Max > thresh and Quantile < thresh.
  grid g0;
  Populate3DPlanarShockGrid(g0, n_act, ngh, /*inject_nan=*/false);
  g0.SetProcessorNumber(0);
  if (MyProcessorNumber != 0) {
    g0.SetMaxSmoothnessMetric(Real(0.0));
    g0.SetSmoothnessMetric(Real(0.9));
  }
  LevelHierarchyEntry entry{};
  entry.GridData = &g0;
  entry.NextGridThisLevel = nullptr;
  LevelHierarchyEntry *levels[1] = {&entry};
  ENZO_TEST_REQUIRE(ComputeHPOrderAndImpedanceHierarchy(levels, &meta) == SUCCESS);

  CheckTrue(g0.GetMaxSmoothnessMetric() > HPParams.shock_threshold,
            "MPI_BOR synced MaxSmoothnessMetric > shock_threshold on all ranks");
  CheckTrue(g0.GetSmoothnessMetric() < HPParams.shock_threshold,
            "MPI_BOR synced SmoothnessMetric < shock_threshold on all ranks");
}
#endif

}  // namespace

int main(int argc, char *argv[]) {
#ifdef USE_MPI
  MPI_Init(&argc, &argv);
  MPI_Comm_rank(MPI_COMM_WORLD, &MyProcessorNumber);
  MPI_Comm_size(MPI_COMM_WORLD, &NumberOfProcessors);
#else
  (void)argc;
  (void)argv;
  MyProcessorNumber = 0;
  NumberOfProcessors = 1;
#endif
  enzo::target::initialize_device_runtime(MyProcessorNumber);

  TestBitLevelFiniteCheck();
  TestParamValidationAndRoundTrip();
  Test3DQuantileAndDeviceParity();
  TestCellLocalFallbackAndParity();
  TestHotShockVsColdShockGating();
  TestProlongationZeroAndTraceSpecies();
#ifdef USE_MPI
  TestMPIBitPackedShockSync();
#endif

  if (g_failures > 0) {
    if (MyProcessorNumber == 0) {
      std::fprintf(stderr, "test_hp_quantile_and_hot_shock FAILED (%d failures)\n", g_failures);
    }
#ifdef USE_MPI
    MPI_Finalize();
#endif
    return 1;
  }
  if (MyProcessorNumber == 0) {
    std::printf("test_hp_quantile_and_hot_shock PASSED\n");
  }
#ifdef USE_MPI
  MPI_Finalize();
#endif
  return 0;
}
