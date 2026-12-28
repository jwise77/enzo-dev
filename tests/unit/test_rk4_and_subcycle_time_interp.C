/***********************************************************************
/
/  UNIT TEST: WAVE 4 PR 6 — 5-STAGE 4TH-ORDER SSP-RK(5,4), 2-SOLVE
/             PREDICTOR SELF-GRAVITY, & DENSE-OUTPUT CUBIC HERMITE
/             AMR SUBCYCLE TEMPORAL INTERPOLATION
/
/  Covers:
/    1. Exact Spiteri-Ruuth / Ketcheson SSP-RK(5,4) stage & fallback
/       weights, SSP CFL factor parity across ComputeTimeStep paths,
/       and eval_temporal_parent_cell 4th-order extremum accuracy +
/       stiff cooling jump monotonicity/positivity.
/    2. Uniform-grid 1D acoustic wave, 2D isentropic vortex (MP5 +
/       transverse Laplacian), and 2D MHD_Li CT_FourthOrder Alfven wave
/       (uniform + comoving a(t)) space-time 4th-order convergence at
/       fixed CourantSafetyNumber, OldBaryonField / OldMagneticField
/       bit-exact preservation across all 5 stages, |div(B)| == 0, and
/       0 B idle accumulator retention after stage 4.
/    3. A posteriori FOFC + stage-fallback exact conservation and
/       positivity under TimeStepping = 4 (HD_RK and MHD_Li CT).
/    4. Self-gravity 2-solve predictor/interpolated schedule
/       (RK4GravityPerStage = 0) vs per-stage (RK4GravityPerStage = 1),
/       ConservativeGravityEnergyFlux = 1 coherence, and 2-rank MPI
/       rank symmetry (including rank 1 owning 0 grids on a sublevel).
/    5. 2-level subcycled AMR smooth wave crossing coarse-fine &
/       coarse-coarse multi-patch seams (1-rank & 2-rank MPI): dramatic
/       temporal boundary error reduction & high-order convergence with
/       AMRHighOrderTimeInterp = 1 vs 0, 1-rank vs 2-rank cross-rank
/       parity, stiff post-step cooling jump positivity/monotonicity,
/       EvictInactiveLevelOldFields cleanup, and null-slope restart
/       linear fallback.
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
#include <memory>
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

#include "BrickBatch.h"
#include "EnzoDevicePool.h"
#include "EnzoHydroConfig.h"
#include "EnzoLevelPipeline.h"
#include "EnzoProlongationKernels.h"
#include "EnzoTarget.h"
#include "EvolveLevelHelpers.h"
#include "FastSiblingLocator.h"
#include "HPRefinementParameters.h"
#include "rk/RkCTKernels.h"
#include "rk/RkKernels.h"
#include "rk/RkTypes.h"

int SetDefaultGlobalValues(TopGridData &MetaData);
void InitializeRadiativeTransferFields(TopGridData *MetaData);
int InitializeCosmologyTable();
int CosmologyComputeTimeFromRedshift(FLOAT Redshift, FLOAT *TimeCodeUnits);
int PrepareDensityField(LevelHierarchyEntry *LevelArray[], int level, TopGridData *MetaData,
                        FLOAT When, SiblingGridList **SiblingGridListStorage);
void my_exit(int status) {
  std::exit(status);
}

namespace {

inline constexpr double kPi = 3.1415926535897932384626433832795;
inline constexpr double kTwoPi = 2.0 * kPi;
inline constexpr double kDivBTol = (sizeof(Real) == 4) ? 5.0e-4 : 1.0e-12;
inline constexpr double kConsTol = (sizeof(Real) == 4) ? 5.0e-5 : 1.0e-13;
inline constexpr double kParityTol = (sizeof(Real) == 4) ? 5.0e-5 : 1.0e-11;
inline constexpr double kWeightTol = (sizeof(Real) == 4) ? 5.0e-7 : 1.0e-13;

int g_failures = 0;
bool g_cosmo_initialized = false;

void CheckTrue(bool cond, const char *msg) {
  if (!cond) {
    std::fprintf(stderr, "P%d FAIL: %s\n", MyProcessorNumber, msg);
    ++g_failures;
  }
}

void CheckNear(double got, double exp_val, double tol, const char *msg) {
  if (!std::isfinite(got) || std::fabs(got - exp_val) > tol) {
    std::fprintf(stderr, "P%d FAIL: %s (got %.12e, exp %.12e, tol %.3e)\n", MyProcessorNumber, msg,
                 got, exp_val, tol);
    ++g_failures;
  }
}

void ensure_cosmo_table() {
  ComovingCoordinates = 1;
  OmegaMatterNow = 1.0;
  OmegaLambdaNow = 0.0;
  OmegaRadiationNow = 0.0;
  HubbleConstantNow = 0.7;
  InitialRedshift = 1.0;
  FinalRedshift = 0.0;
  ComovingBoxSize = 1.0;
  CosmologyTableNumberOfBins = 1000;
  CosmologyTableLogaInitial = -6.0;
  CosmologyTableLogaFinal = 0.0;
  if (!g_cosmo_initialized) {
    CheckTrue(InitializeCosmologyTable() != FAIL, "InitializeCosmologyTable succeeded");
    g_cosmo_initialized = true;
  }
  CheckTrue(CosmologyComputeTimeFromRedshift(InitialRedshift, &InitialTimeInCodeUnits) != FAIL,
            "CosmologyComputeTimeFromRedshift(InitialRedshift)");
}

// Configures clean periodic RK defaults in global state for a standalone test scenario.
void init_rk_meta(TopGridData &meta, int rank, const int dims[3], hydro_method hm, int recon,
                  int riemann, int time_stepping, int ngh, int ct_method = CT_None) {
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
  HydroMethod = hm;
  MHD_CT_Method = ct_method;
  MHDCTUseSpecificEnergy = 1;
  MHD_ProjectE = TRUE;
  RiemannSolver = riemann;
  ReconstructionMethod = recon;
  TimeStepping = time_stepping;
  DualEnergyFormalism = 0;
  EOSType = 0;
  Gamma = Real(5.0 / 3.0);
  NumberOfGhostZones = ngh;
  MaxVelocityIndex = (hm == MHD_RK || hm == MHD_Li) ? 3 : rank;
  ComovingCoordinates = 0;
  SelfGravity = 0;
  ExternalGravity = 0;
  UniformGravity = 0;
  PointSourceGravity = 0;
  DiskGravity = 0;
  UseDrivingField = 0;
  UseViscosity = 0;
  UseAmbipolarDiffusion = 0;
  UseResistivity = 0;
  UseGasDrag = 0;
  UseSGSModel = 0;
  UseMagneticSupernovaFeedback = 0;
  StellarWindFeedback = 0;
  RadiativeCooling = 0;
  MultiSpecies = 0;
  NoMultiSpeciesButColors = 0;
  NSpecies = 0;
  NColor = 0;
  CRModel = 0;
  FluxCorrection = 0;
  MaximumRefinementLevel = 0;
  MaximumGravityRefinementLevel = 4;
  DensityFloor = Real(1.0e-15);
  TemperatureFloor = Real(1.0e-15);
  Mu = Real(1.0);
  Theta_Limiter = Real(1.5);
  ConservativeInterpolation = FALSE;
  InterpolationMethod = SecondOrderA;
  OutputOnDensity = 0;
  StopFirstTimeAtDensity = Real(0.0);
  StopFirstTimeAtMetalEnrichedDensity = Real(0.0);
  enzo::hp::SetDefaultHPParams(HPParams);
  HighOrderParams = enzo::hydro::HighOrderSolverParams{};
}

// Convenience host field-slot accessors over contiguous baryon / old-baryon SoA slabs.
Real *bf_host(grid &g, int f) noexcept {
  return g.GetBaryonSlabHost() +
         static_cast<std::size_t>(f) * static_cast<std::size_t>(g.GetBaryonFieldStride());
}
Real *obf_host(grid &g, int f) noexcept {
  return g.GetOldBaryonSlabHost() +
         static_cast<std::size_t>(f) * static_cast<std::size_t>(g.GetOldBaryonFieldStride());
}

// Allocates a single grid with standard RK Hydro or MHD_Li CT fields.
void setup_grid_fields(grid &g, int rank, const int nact[3], int ngh, hydro_method hm,
                       const FLOAT left[3], const FLOAT right[3], int proc = 0, int level = 0,
                       Real cfl = Real(0.4)) {
  int dims[3] = {nact[0] + 2 * ngh, (rank > 1) ? (nact[1] + 2 * ngh) : 1,
                 (rank > 2) ? (nact[2] + 2 * ngh) : 1};
  g.PrepareGrid(rank, dims, const_cast<FLOAT *>(left), const_cast<FLOAT *>(right), 0);
  g.SetLevel(level);
  g.SetTime(FLOAT(0.0));
  g.SetTimeStep(Real(1.0e-3));
  g.SetHydroParameters(cfl, 0, 0, 0);
  g.SetProcessorNumber(proc);
  g.SetActiveGhostZones(ngh);
  g.SetEffectiveGhostZones(ngh);

  int ftypes[MAX_NUMBER_OF_BARYON_FIELDS] = {};
  int nf = 0;
  ftypes[nf++] = Density;
  ftypes[nf++] = TotalEnergy;
  ftypes[nf++] = Velocity1;
  if (rank > 1 || hm == MHD_RK || hm == MHD_Li) {
    ftypes[nf++] = Velocity2;
  }
  if (rank > 2 || hm == MHD_RK || hm == MHD_Li) {
    ftypes[nf++] = Velocity3;
  }
  if (hm == MHD_RK || hm == MHD_Li) {
    ftypes[nf++] = Bfield1;
    ftypes[nf++] = Bfield2;
    ftypes[nf++] = Bfield3;
    if (hm == MHD_RK) {
      ftypes[nf++] = PhiField;
    }
  }
  g.SetFieldTypes(nf, ftypes);
  if (proc == MyProcessorNumber) {
    g.AllocateBaryonSlab(nf, dims[0] * dims[1] * dims[2], true);
    if (hm == MHD_Li) {
      g.AllocateMHDSlab(true);
    }
  }
}

void init_periodic_external_boundary(ExternalBoundary &ext, int rank, const int full_dims[3],
                                     int ngh, hydro_method hm) {
  grid g_ext;
  const FLOAT le[3] = {FLOAT(0.0), FLOAT(0.0), FLOAT(0.0)};
  const FLOAT re[3] = {FLOAT(1.0), FLOAT(1.0), FLOAT(1.0)};
  setup_grid_fields(g_ext, rank, full_dims, ngh, hm, le, re, MyProcessorNumber, 0, Real(0.4));
  ext.Prepare(&g_ext);
  for (int d = 0; d < rank; ++d) {
    CheckTrue(ext.InitializeExternalBoundaryFace(d, periodic, periodic, nullptr, nullptr) != FAIL,
              "InitializeExternalBoundaryFace(periodic)");
  }
  ext.InitializeExternalBoundaryParticles(periodic);
}

void fill_periodic_baryon_ghosts(grid &g) {
  g.RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
  const int rank = g.GetGridRank();
  const int d0 = g.GetGridDimension(0);
  const int d1 = g.GetGridDimension(1);
  const int d2 = g.GetGridDimension(2);
  const int s0 = g.GetGridStartIndex(0), e0 = g.GetGridEndIndex(0);
  const int s1 = g.GetGridStartIndex(1), e1 = g.GetGridEndIndex(1);
  const int s2 = g.GetGridStartIndex(2), e2 = g.GetGridEndIndex(2);
  const int n0 = e0 - s0 + 1;
  const int n1 = e1 - s1 + 1;
  const int n2 = e2 - s2 + 1;
  const int nbf = g.ReturnNumberOfBaryonFields();
  for (int f = 0; f < nbf; ++f) {
    Real *bf = bf_host(g, f);
    for (int k = 0; k < d2; ++k) {
      const int ks = (rank > 2) ? (s2 + (((k - s2) % n2) + n2) % n2) : 0;
      for (int j = 0; j < d1; ++j) {
        const int js = (rank > 1) ? (s1 + (((j - s1) % n1) + n1) % n1) : 0;
        for (int i = 0; i < d0; ++i) {
          if (i >= s0 && i <= e0 && j >= s1 && j <= e1 && k >= s2 && k <= e2) {
            continue;
          }
          const int is = s0 + (((i - s0) % n0) + n0) % n0;
          const std::size_t dst = (static_cast<std::size_t>(k) * d1 + j) * d0 + i;
          const std::size_t src = (static_cast<std::size_t>(ks) * d1 + js) * d0 + is;
          bf[dst] = bf[src];
        }
      }
    }
  }
}

void fill_periodic_ct_mag_ghosts(grid &g) {
  g.RequireOnHost(enzo::target::kMhdCt, enzo::target::AccessMode::kReadWrite);
  const int rank = g.GetGridRank();
  const int s[3] = {g.GetGridStartIndex(0), g.GetGridStartIndex(1), g.GetGridStartIndex(2)};
  const int n[3] = {g.GetGridEndIndex(0) - s[0] + 1, g.GetGridEndIndex(1) - s[1] + 1,
                    g.GetGridEndIndex(2) - s[2] + 1};
  for (int f = 0; f < 3; ++f) {
    Real *bf = g.GetMagneticFieldHost(f);
    if (bf == nullptr) {
      continue;
    }
    const int md0 = g.GetMagneticDim(f, 0);
    const int md1 = g.GetMagneticDim(f, 1);
    const int md2 = g.GetMagneticDim(f, 2);
    for (int k = 0; k < md2; ++k) {
      const int ks = (rank > 2) ? (s[2] + (((k - s[2]) % n[2]) + n[2]) % n[2]) : 0;
      for (int j = 0; j < md1; ++j) {
        const int js = (rank > 1) ? (s[1] + (((j - s[1]) % n[1]) + n[1]) % n[1]) : 0;
        for (int i = 0; i < md0; ++i) {
          const int is = s[0] + (((i - s[0]) % n[0]) + n[0]) % n[0];
          const std::size_t dst = (static_cast<std::size_t>(k) * md1 + j) * md0 + i;
          const std::size_t src = (static_cast<std::size_t>(ks) * md1 + js) * md0 + is;
          bf[dst] = bf[src];
        }
      }
    }
  }
}

double max_ct_div_b(grid &g) {
  g.RequireOnHost(enzo::target::kMhdCt, enzo::target::AccessMode::kReadOnly);
  const int rank = g.GetGridRank();
  const int s0 = g.GetGridStartIndex(0), e0 = g.GetGridEndIndex(0);
  const int s1 = g.GetGridStartIndex(1), e1 = g.GetGridEndIndex(1);
  const int s2 = g.GetGridStartIndex(2), e2 = g.GetGridEndIndex(2);
  const Real *bx = g.GetMagneticFieldHost(0);
  const Real *by = g.GetMagneticFieldHost(1);
  const Real *bz = g.GetMagneticFieldHost(2);
  const int bxd0 = g.GetMagneticDim(0, 0), bxd1 = g.GetMagneticDim(0, 1);
  const int byd0 = g.GetMagneticDim(1, 0), byd1 = g.GetMagneticDim(1, 1);
  const int bzd0 = g.GetMagneticDim(2, 0), bzd1 = g.GetMagneticDim(2, 1);
  const double inv_dx = 1.0 / static_cast<double>(g.GetCellWidth(0, 0));
  const double inv_dy = (rank > 1) ? (1.0 / static_cast<double>(g.GetCellWidth(1, 0))) : 0.0;
  const double inv_dz = (rank > 2) ? (1.0 / static_cast<double>(g.GetCellWidth(2, 0))) : 0.0;
  double max_div = 0.0;
  for (int k = s2; k <= e2; ++k) {
    for (int j = s1; j <= e1; ++j) {
      for (int i = s0; i <= e0; ++i) {
        double div = (static_cast<double>(bx[(k * bxd1 + j) * bxd0 + (i + 1)]) -
                      static_cast<double>(bx[(k * bxd1 + j) * bxd0 + i])) *
                     inv_dx;
        if (rank > 1) {
          div += (static_cast<double>(by[(k * byd1 + (j + 1)) * byd0 + i]) -
                  static_cast<double>(by[(k * byd1 + j) * byd0 + i])) *
                 inv_dy;
        }
        if (rank > 2) {
          div += (static_cast<double>(bz[((k + 1) * bzd1 + j) * bzd0 + i]) -
                  static_cast<double>(bz[(k * bzd1 + j) * bzd0 + i])) *
                 inv_dz;
        }
        max_div = std::max(max_div, std::fabs(div));
      }
    }
  }
  return max_div;
}

// =========================================================================
// Test 1: Stage/fallback weights, SSP CFL factor, & cubic Hermite evaluator
// =========================================================================
void test_weights_cfl_and_hermite_unit() {
  if (MyProcessorNumber != ROOT_PROCESSOR) {
    return;
  }
  // 1a. SSP-RK(5,4) flux weights sum to 1.0 and abscissae match stage combinations.
  double fsum = 0.0;
  double d1sum = 0.0;
  for (int s = 0; s < 5; ++s) {
    const auto sw = enzo::rk::rk_stage_weights(4, s);
    CheckTrue(sw.final_stage == 4, "SSP-RK(5,4) final_stage == 4");
    fsum += static_cast<double>(sw.flux_coef);
    d1sum += static_cast<double>(sw.dense_d1);
    if (s < 4) {
      CheckNear(static_cast<double>(sw.c1 + sw.u_cur_coef), 1.0, kWeightTol,
                "SSP-RK(5,4) stage convex sum c1 + u_cur == 1");
    } else {
      CheckTrue(sw.use_acc_as_base, "SSP-RK(5,4) stage 4 uses accumulator base");
      const double a_sum = static_cast<double>(enzo::rk::rk_stage_weights(4, 2).acc_init_u) +
                           static_cast<double>(enzo::rk::rk_stage_weights(4, 3).acc_add_u) +
                           static_cast<double>(sw.u_cur_coef);
      CheckNear(a_sum, 1.0, kWeightTol, "SSP-RK(5,4) stage 4 convex sum == 1");
    }
  }
  CheckNear(fsum, 1.0, kWeightTol, "SSP-RK(5,4) sum(flux_coef) == 1");
  CheckNear(d1sum, 1.0, kWeightTol, "SSP-RK(5,4) sum(dense_d1) == 1");

  // 1b. Exact SSP-positive fallback weights on stages 0..4 (c2 <= 1 and sum(flux) == 1).
  for (int fb_s = 0; fb_s < 5; ++fb_s) {
    const auto fb = enzo::rk::rk_fallback_stage_weights(4, fb_s);
    CheckTrue(static_cast<double>(fb.c2) <= 1.0 + kWeightTol, "RK4 fallback c2 <= 1");
    double tot_f = static_cast<double>(fb.flux_coef);
    for (int s = fb_s + 1; s < 5; ++s) {
      tot_f += static_cast<double>(enzo::rk::rk_stage_weights(4, s).flux_coef);
    }
    CheckNear(tot_f, 1.0, kWeightTol, "RK4 fallback flux_coef telescopes to 1.0");
  }

  // 1c. SSP CFL factor & host/GPU ComputeTimeStepLevelBatch parity.
  CheckNear(static_cast<double>(enzo::rk::rk_ssp_cfl_factor(4)), 1.50818004918983, 1.0e-6,
            "rk_ssp_cfl_factor(4)");
  CheckNear(static_cast<double>(enzo::rk::rk_ssp_cfl_factor(2)), 1.0, 1.0e-15,
            "rk_ssp_cfl_factor(2) == 1");
  CheckNear(static_cast<double>(enzo::rk::rk_ssp_cfl_factor(3)), 1.0, 1.0e-15,
            "rk_ssp_cfl_factor(3) == 1");
  CheckNear(static_cast<double>(enzo::rk::effective_rk_cfl(Real(0.4), true, 4)),
            0.4 * 1.50818004918983, 1.0e-5, "effective_rk_cfl(0.4, RK, 4)");
  CheckNear(static_cast<double>(enzo::rk::effective_rk_cfl(Real(0.8), true, 4)), 0.95, 1.0e-6,
            "effective_rk_cfl(0.8, RK, 4) capped at 0.95");

  // Verify single-grid ComputeTimeStep vs ComputeTimeStepLevelBatch parity under TimeStepping=4.
  TopGridData meta{};
  const int nact[3] = {16, 16, 16};
  init_rk_meta(meta, 3, nact, HD_RK, WENO5, HLLC, 4, 4);
  const FLOAT left[3] = {FLOAT(0.0), FLOAT(0.0), FLOAT(0.0)};
  const FLOAT right[3] = {FLOAT(1.0), FLOAT(1.0), FLOAT(1.0)};
  grid g;
  setup_grid_fields(g, 3, nact, 4, HD_RK, left, right, MyProcessorNumber, 0, Real(0.4));
  const int sz = g.GetGridSize();
  for (int i = 0; i < sz; ++i) {
    bf_host(g, 0)[i] = Real(1.0);
    bf_host(g, 1)[i] = Real(1.5) + Real(0.5) * Real(0.25);
    bf_host(g, 2)[i] = Real(0.5);
    bf_host(g, 3)[i] = Real(0.0);
    bf_host(g, 4)[i] = Real(0.0);
  }
  const Real dt_single = g.ComputeTimeStep();
  HierarchyEntry he{};
  he.GridData = &g;
  HierarchyEntry *arr[1] = {&he};
  const Real dt_batch = grid::ComputeTimeStepBatched(arr, 1, 0);
  CheckNear(static_cast<double>(dt_batch), static_cast<double>(dt_single), kParityTol,
            "ComputeTimeStep vs ComputeTimeStepLevelBatch parity on TimeStepping=4");
  TimeStepping = 2;
  const Real dt_rk2 = g.ComputeTimeStep();
  CheckNear(static_cast<double>(dt_single / dt_rk2), 1.50818004918983, 1.0e-5,
            "TimeStepping=4 CFL scales dt by 1.50818 relative to TimeStepping=2");

  // 1d. Smoothness-aware + Fritsch-Carlson cubic Hermite evaluator.
  // Smooth temporal extremum q(t) = 1 + 0.2 * cos(2*pi*t) across [-dt/2, +dt/2]: true O(dt^4).
  double err_dt1 = 0.0, err_dt2 = 0.0;
  for (int k = 0; k < 2; ++k) {
    const double dt = (k == 0) ? 0.1 : 0.05;
    const double t0 = -0.3 * dt;
    const double t1 = 0.7 * dt;
    const double th = 0.35;
    const double tm = t0 + th * dt;
    const double q0 = 1.0 + 0.2 * std::cos(kTwoPi * t0);
    const double q1 = 1.0 + 0.2 * std::cos(kTwoPi * t1);
    const double s0 = -0.2 * kTwoPi * std::sin(kTwoPi * t0) * dt;
    const double s1 = -0.2 * kTwoPi * std::sin(kTwoPi * t1) * dt;
    const double q_exact = 1.0 + 0.2 * std::cos(kTwoPi * tm);
    const double q_got = static_cast<double>(enzo::prolong::eval_temporal_parent_cell(
        static_cast<Real>(q0), static_cast<Real>(q1), static_cast<Real>(s0), static_cast<Real>(s1),
        true, static_cast<Real>(1.0 - th), static_cast<Real>(th), true));
    if (k == 0) {
      err_dt1 = std::fabs(q_got - q_exact);
    } else {
      err_dt2 = std::fabs(q_got - q_exact);
    }
  }
  const double herm_order = std::log2(err_dt1 / std::max(err_dt2, 1.0e-30));
  if (sizeof(Real) == 8) {
    CheckTrue(herm_order > 3.9,
              "eval_temporal_parent_cell achieves O(dt^4) across smooth extremum");
  } else {
    CheckTrue(err_dt2 < 1.0e-5, "eval_temporal_parent_cell FP32 accurate across smooth extremum");
  }

  // Stiff post-step cooling jump: must stay strictly in [min, max] and > 0 for all theta.
  for (int m = 1; m < 20; ++m) {
    const Real th = static_cast<Real>(m) / Real(20.0);
    const Real q_val = enzo::prolong::eval_temporal_parent_cell(
        Real(1.0), Real(1.0e-3), Real(2.0), Real(2.0), true, Real(1.0) - th, th, true);
    CheckTrue(q_val >= Real(1.0e-3) && q_val <= Real(1.0),
              "Stiff cooling jump Hermite strictly monotone and positive");
  }
  // Null-slope fallback matches linear bit-identically.
  const Real q_fb = enzo::prolong::eval_temporal_parent_cell(
      Real(1.25), Real(2.75), Real(99.0), Real(-99.0), false, Real(0.3), Real(0.7), true);
  CheckTrue(q_fb == Real(0.3) * Real(1.25) + Real(0.7) * Real(2.75),
            "eval_temporal_parent_cell(has_slopes=false) bit-exact linear");
  std::printf("  [PASS] test_weights_cfl_and_hermite_unit (herm_order=%.2f)\n", herm_order);
}

// =========================================================================
// Test 2: 1D acoustic, 2D vortex, & 2D MHD_Li CT_FourthOrder 4th-order
//         space-time convergence + OldBaryonField preservation + comoving CT
// =========================================================================
double run_1d_acoustic_error(int nx, int time_stepping, bool check_old_preserved) {
  TopGridData meta{};
  const int dims[3] = {nx, 1, 1};
  init_rk_meta(meta, 1, dims, HD_RK, WENO5, HLLC, time_stepping, 4);
  const FLOAT left[3] = {FLOAT(0.0), FLOAT(0.0), FLOAT(0.0)};
  const FLOAT right[3] = {FLOAT(1.0), FLOAT(1.0), FLOAT(1.0)};
  grid g;
  setup_grid_fields(g, 1, dims, 4, HD_RK, left, right, MyProcessorNumber, 0, Real(0.4));

  const double rho0 = 1.0, p0 = 1.0 / static_cast<double>(Gamma);
  const double cs = std::sqrt(static_cast<double>(Gamma) * p0 / rho0);
  // FP64 tests a linear acoustic wave (amp=1e-7); FP32 uses an exact nonlinear entropy advection
  // wave (amp=0.1, zero O(amp^2) steepening) so N=16->32->64 stays well above FP32 roundoff.
  const bool fp32_entropy = (sizeof(Real) == 4);
  const double amp = fp32_entropy ? 0.1 : 1.0e-7;
  const int s0 = g.GetGridStartIndex(0), e0 = g.GetGridEndIndex(0);
  const double dx = 1.0 / static_cast<double>(nx);
  const double gp[2] = {-0.5 / std::sqrt(3.0), 0.5 / std::sqrt(3.0)};
  for (int i = s0; i <= e0; ++i) {
    double rho_a = 0.0, mom_a = 0.0, eng_a = 0.0;
    for (int q = 0; q < 2; ++q) {
      const double x = (static_cast<double>(i - s0) + 0.5 + gp[q]) * dx;
      const double s = std::sin(kTwoPi * x);
      const double rho = rho0 * (1.0 + amp * s);
      const double vx = fp32_entropy ? cs : (cs * amp * s);
      const double p = fp32_entropy ? p0 : (p0 * (1.0 + static_cast<double>(Gamma) * amp * s));
      const double eng = p / (static_cast<double>(Gamma) - 1.0) + 0.5 * rho * vx * vx;
      rho_a += 0.5 * rho;
      mom_a += 0.5 * rho * vx;
      eng_a += 0.5 * eng;
    }
    bf_host(g, 0)[i] = static_cast<Real>(rho_a);
    bf_host(g, 1)[i] = static_cast<Real>(eng_a / rho_a);
    bf_host(g, 2)[i] = static_cast<Real>(mom_a / rho_a);
  }
  fill_periodic_baryon_ghosts(g);
  std::vector<double> rho_init(static_cast<std::size_t>(nx));
  for (int i = 0; i < nx; ++i) {
    rho_init[static_cast<std::size_t>(i)] = static_cast<double>(bf_host(g, 0)[s0 + i]);
  }

  const double t_end = 1.0 / cs;
  const int nstages = enzo::rk::rk_stage_weights(time_stepping, 0).final_stage + 1;
  double t = 0.0;
  int step = 0;
  grid *garr[1] = {&g};
  int nsub[1] = {0};
  fluxes *const *sflux[1] = {nullptr};
  while (t < t_end - 1.0e-12) {
    g.SetTime(static_cast<FLOAT>(t));
    Real dt = g.ComputeTimeStep();
    if (t + static_cast<double>(dt) > t_end) {
      dt = static_cast<Real>(t_end - t);
    }
    g.SetTimeStep(dt);
    fill_periodic_baryon_ghosts(g);
    g.CopyBaryonFieldToOldBaryonField(true);
    std::vector<Real> old_snap;
    if (check_old_preserved && step == 0) {
      g.RequireOnHost(enzo::target::kOldBaryons, enzo::target::AccessMode::kReadOnly);
      const int nbf = g.ReturnNumberOfBaryonFields();
      const int ostr = g.GetOldBaryonFieldStride();
      old_snap.assign(g.GetOldBaryonSlabHost(), g.GetOldBaryonSlabHost() + nbf * ostr);
    }
    for (int st = 0; st < nstages; ++st) {
      if (st > 0) {
        fill_periodic_baryon_ghosts(g);
      }
      CheckTrue(grid::SolveRK2_Batch(garr, 1, st, 0, nsub, sflux) != FAIL,
                "1D acoustic SolveRK2_Batch succeeded");
      if (check_old_preserved && step == 0) {
        g.RequireOnHost(enzo::target::kOldBaryons, enzo::target::AccessMode::kReadOnly);
        const Real *ob = g.GetOldBaryonSlabHost();
        bool exact = true;
        for (std::size_t k = 0; k < old_snap.size(); ++k) {
          if (ob[k] != old_snap[k]) {
            exact = false;
            break;
          }
        }
        CheckTrue(exact, "OldBaryonField preserved bit-exact across all SSP-RK(5,4) stages");
      }
    }
    if (check_old_preserved && step == 0 && time_stepping == 4) {
      CheckTrue(g.GetRk4UAccSlab() == nullptr, "Rk4UAccSlab released (0 B idle) after stage 4");
    }
    t += static_cast<double>(dt);
    ++step;
  }

  g.RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
  double l1 = 0.0;
  for (int i = 0; i < nx; ++i) {
    l1 += std::fabs(static_cast<double>(bf_host(g, 0)[s0 + i]) -
                    rho_init[static_cast<std::size_t>(i)]);
  }
  return l1 / static_cast<double>(nx);
}

double run_2d_vortex_error(int n, int time_stepping) {
  TopGridData meta{};
  const int dims[3] = {n, n, 1};
  init_rk_meta(meta, 2, dims, HD_RK, MP5, HLLC, time_stepping, 4);
  Gamma = Real(1.4);
  HPParams.use_transverse_laplacian = 1;
  HPParams.use_char_projection = 1;
  const FLOAT left[3] = {FLOAT(0.0), FLOAT(0.0), FLOAT(0.0)};
  const FLOAT right[3] = {FLOAT(1.0), FLOAT(1.0), FLOAT(1.0)};
  grid g;
  setup_grid_fields(g, 2, dims, 4, HD_RK, left, right, MyProcessorNumber, 0, Real(0.35));

  const int s0 = g.GetGridStartIndex(0), e0 = g.GetGridEndIndex(0);
  const int s1 = g.GetGridStartIndex(1), e1 = g.GetGridEndIndex(1);
  const int d0 = g.GetGridDimension(0);
  const double dx = 1.0 / static_cast<double>(n);
  const double gm = static_cast<double>(Gamma);
  const double gm1 = gm - 1.0;
  const double eps_v = 0.25;
  const double r0 = 0.1;
  // 2x2 Gauss-Legendre cell averages for true 4th-order FV initialization.
  const double gp[2] = {-0.5 / std::sqrt(3.0), 0.5 / std::sqrt(3.0)};
  auto eval_vortex_cons = [&](double x, double y, double U[4]) {
    const double rx = (x - 0.5) / r0;
    const double ry = (y - 0.5) / r0;
    const double r2 = rx * rx + ry * ry;
    const double ex = std::exp(0.5 * (1.0 - r2));
    const double dvx = -eps_v * ry * ex;
    const double dvy = eps_v * rx * ex;
    const double dT = -0.5 * gm1 / gm * eps_v * eps_v * std::exp(1.0 - r2);
    const double rho = std::pow(1.0 + dT, 1.0 / gm1);
    const double p = std::pow(rho, gm);
    const double vx = 1.0 + dvx;
    const double vy = 1.0 + dvy;
    U[0] = rho;
    U[1] = rho * vx;
    U[2] = rho * vy;
    U[3] = p / gm1 + 0.5 * rho * (vx * vx + vy * vy);
  };

  std::vector<double> rho_init(static_cast<std::size_t>(n * n), 0.0);
  for (int j = s1; j <= e1; ++j) {
    for (int i = s0; i <= e0; ++i) {
      double U[4] = {0, 0, 0, 0};
      for (int qy = 0; qy < 2; ++qy) {
        for (int qx = 0; qx < 2; ++qx) {
          double uq[4];
          eval_vortex_cons((static_cast<double>(i - s0) + 0.5 + gp[qx]) * dx,
                           (static_cast<double>(j - s1) + 0.5 + gp[qy]) * dx, uq);
          for (int c = 0; c < 4; ++c) {
            U[c] += 0.25 * uq[c];
          }
        }
      }
      const std::size_t idx = static_cast<std::size_t>(j) * d0 + i;
      bf_host(g, 0)[idx] = static_cast<Real>(U[0]);
      bf_host(g, 1)[idx] = static_cast<Real>(U[3] / U[0]);
      bf_host(g, 2)[idx] = static_cast<Real>(U[1] / U[0]);
      bf_host(g, 3)[idx] = static_cast<Real>(U[2] / U[0]);
      rho_init[static_cast<std::size_t>((j - s1) * n + (i - s0))] = U[0];
    }
  }
  fill_periodic_baryon_ghosts(g);

  const double t_end = 1.0;
  const int nstages = enzo::rk::rk_stage_weights(time_stepping, 0).final_stage + 1;
  double t = 0.0;
  grid *garr[1] = {&g};
  int nsub[1] = {0};
  fluxes *const *sflux[1] = {nullptr};
  while (t < t_end - 1.0e-12) {
    g.SetTime(static_cast<FLOAT>(t));
    Real dt = g.ComputeTimeStep();
    if (t + static_cast<double>(dt) > t_end) {
      dt = static_cast<Real>(t_end - t);
    }
    g.SetTimeStep(dt);
    fill_periodic_baryon_ghosts(g);
    g.CopyBaryonFieldToOldBaryonField(true);
    for (int st = 0; st < nstages; ++st) {
      if (st > 0) {
        fill_periodic_baryon_ghosts(g);
      }
      CheckTrue(grid::SolveRK2_Batch(garr, 1, st, 0, nsub, sflux) != FAIL,
                "2D vortex SolveRK2_Batch succeeded");
    }
    t += static_cast<double>(dt);
  }
  g.RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
  double l1 = 0.0;
  for (int j = s1; j <= e1; ++j) {
    for (int i = s0; i <= e0; ++i) {
      const std::size_t idx = static_cast<std::size_t>(j) * d0 + i;
      l1 += std::fabs(static_cast<double>(bf_host(g, 0)[idx]) -
                      rho_init[static_cast<std::size_t>((j - s1) * n + (i - s0))]);
    }
  }
  return l1 / static_cast<double>(n * n);
}

double run_2d_ct_alfven_error(int n, int time_stepping, double &divb_out) {
  TopGridData meta{};
  const int dims[3] = {n, n, 1};
  init_rk_meta(meta, 2, dims, MHD_Li, WENO5, HLLD, time_stepping, 4, CT_FourthOrder);
  HPParams.use_transverse_laplacian = 1;
  const FLOAT left[3] = {FLOAT(0.0), FLOAT(0.0), FLOAT(0.0)};
  const FLOAT right[3] = {FLOAT(1.0), FLOAT(1.0), FLOAT(1.0)};
  grid g;
  setup_grid_fields(g, 2, dims, 4, MHD_Li, left, right, MyProcessorNumber, 0, Real(0.3));

  // Oblique (1, 1) circularly polarized Alfven wave with exact face-averaged vector potential Az.
  const double inv_s2 = 1.0 / std::sqrt(2.0);
  const double amp = 0.1;
  const double B_par = 1.0;
  const double rho0 = 1.0;
  const double p0 = 0.1;
  const double k_mag = kTwoPi * std::sqrt(2.0);
  const double dx = 1.0 / static_cast<double>(n);
  const int s0 = g.GetGridStartIndex(0), e0 = g.GetGridEndIndex(0);
  const int s1 = g.GetGridStartIndex(1), e1 = g.GetGridEndIndex(1);

  auto eval_Az = [&](double x, double y) {
    const double phi = kTwoPi * (x + y);
    return B_par * inv_s2 * (y - x) + (amp / k_mag) * std::cos(phi);
  };
  Real *bx = g.GetMagneticFieldHost(0);
  Real *by = g.GetMagneticFieldHost(1);
  Real *bz = g.GetMagneticFieldHost(2);
  const int bxd0 = g.GetMagneticDim(0, 0), byd0 = g.GetMagneticDim(1, 0),
            bzd0 = g.GetMagneticDim(2, 0);
  for (int j = s1; j <= e1; ++j) {
    const double y0 = static_cast<double>(j - s1) * dx;
    const double y1 = y0 + dx;
    for (int i = s0; i <= e0 + 1; ++i) {
      const double x = static_cast<double>(i - s0) * dx;
      bx[j * bxd0 + i] = static_cast<Real>((eval_Az(x, y1) - eval_Az(x, y0)) / dx);
    }
  }
  for (int j = s1; j <= e1 + 1; ++j) {
    const double y = static_cast<double>(j - s1) * dx;
    for (int i = s0; i <= e0; ++i) {
      const double x0 = static_cast<double>(i - s0) * dx;
      const double x1 = x0 + dx;
      by[j * byd0 + i] = static_cast<Real>(-(eval_Az(x1, y) - eval_Az(x0, y)) / dx);
    }
  }
  // Exact cell-averaged Bz via 2x2 Gauss-Legendre.
  const double gp[2] = {-0.5 / std::sqrt(3.0), 0.5 / std::sqrt(3.0)};
  for (int j = s1; j <= e1; ++j) {
    for (int i = s0; i <= e0; ++i) {
      double bza = 0.0;
      for (int qy = 0; qy < 2; ++qy) {
        for (int qx = 0; qx < 2; ++qx) {
          const double x = (static_cast<double>(i - s0) + 0.5 + gp[qx]) * dx;
          const double y = (static_cast<double>(j - s1) + 0.5 + gp[qy]) * dx;
          bza += 0.25 * amp * std::cos(kTwoPi * (x + y));
        }
      }
      bz[j * bzd0 + i] = static_cast<Real>(bza);
    }
  }
  fill_periodic_ct_mag_ghosts(g);
  const int d0 = g.GetGridDimension(0);
  const double gm1 = static_cast<double>(Gamma) - 1.0;
  std::vector<double> bz_init(static_cast<std::size_t>(n * n), 0.0);
  for (int j = s1; j <= e1; ++j) {
    for (int i = s0; i <= e0; ++i) {
      double vx = 0.0, vy = 0.0, vz = 0.0, etot = 0.0, bxc = 0.0, byc = 0.0, bzc = 0.0;
      for (int qy = 0; qy < 2; ++qy) {
        for (int qx = 0; qx < 2; ++qx) {
          const double x = (static_cast<double>(i - s0) + 0.5 + gp[qx]) * dx;
          const double y = (static_cast<double>(j - s1) + 0.5 + gp[qy]) * dx;
          const double phi = kTwoPi * (x + y);
          const double b_perp = amp * std::sin(phi);
          const double bzq = amp * std::cos(phi);
          const double bxq = B_par * inv_s2 - b_perp * inv_s2;
          const double byq = B_par * inv_s2 + b_perp * inv_s2;
          const double vxq = -b_perp * inv_s2;
          const double vyq = b_perp * inv_s2;
          const double vzq = bzq;
          const double e_q = p0 / (gm1 * rho0) + 0.5 * (vxq * vxq + vyq * vyq + vzq * vzq) +
                             0.5 * (bxq * bxq + byq * byq + bzq * bzq) / rho0;
          vx += 0.25 * vxq;
          vy += 0.25 * vyq;
          vz += 0.25 * vzq;
          etot += 0.25 * e_q;
          bxc += 0.25 * bxq;
          byc += 0.25 * byq;
          bzc += 0.25 * bzq;
        }
      }
      const std::size_t idx = static_cast<std::size_t>(j) * d0 + i;
      bf_host(g, 0)[idx] = static_cast<Real>(rho0);
      bf_host(g, 1)[idx] = static_cast<Real>(etot);
      bf_host(g, 2)[idx] = static_cast<Real>(vx);
      bf_host(g, 3)[idx] = static_cast<Real>(vy);
      bf_host(g, 4)[idx] = static_cast<Real>(vz);
      bf_host(g, 5)[idx] = static_cast<Real>(bxc);
      bf_host(g, 6)[idx] = static_cast<Real>(byc);
      bf_host(g, 7)[idx] = static_cast<Real>(bzc);
      bz_init[static_cast<std::size_t>((j - s1) * n + (i - s0))] = bzc;
    }
  }
  fill_periodic_baryon_ghosts(g);

  // One full Alfven period along diagonal (lambda = 1/sqrt(2), v_A = 1 => T = 1/sqrt(2)).
  const double t_end = inv_s2;
  const int nstages = enzo::rk::rk_stage_weights(time_stepping, 0).final_stage + 1;
  double t = 0.0;
  grid *garr[1] = {&g};
  int nsub[1] = {0};
  fluxes *const *sflux[1] = {nullptr};
  bool checked_old_mag = false;
  while (t < t_end - 1.0e-12) {
    g.SetTime(static_cast<FLOAT>(t));
    Real dt = g.ComputeTimeStep();
    if (t + static_cast<double>(dt) > t_end) {
      dt = static_cast<Real>(t_end - t);
    }
    g.SetTimeStep(dt);
    fill_periodic_baryon_ghosts(g);
    fill_periodic_ct_mag_ghosts(g);
    g.CopyBaryonFieldToOldBaryonField(true);
    std::vector<Real> old_bx_snap;
    if (!checked_old_mag && time_stepping == 4) {
      g.RequireOnHost(enzo::target::kOldMhdCt, enzo::target::AccessMode::kReadOnly);
      const Real *obx = g.GetOldMagneticFieldHost(0);
      old_bx_snap.assign(obx, obx + g.GetMagneticSize(0));
    }
    for (int st = 0; st < nstages; ++st) {
      if (st > 0) {
        fill_periodic_baryon_ghosts(g);
        fill_periodic_ct_mag_ghosts(g);
      }
      CheckTrue(grid::SolveRK2_Batch(garr, 1, st, 0, nsub, sflux) != FAIL,
                "2D CT Alfven SolveRK2_Batch succeeded");
      if (!checked_old_mag && time_stepping == 4) {
        g.RequireOnHost(enzo::target::kOldMhdCt, enzo::target::AccessMode::kReadOnly);
        const Real *obx = g.GetOldMagneticFieldHost(0);
        bool exact = true;
        for (std::size_t k = 0; k < old_bx_snap.size(); ++k) {
          if (obx[k] != old_bx_snap[k]) {
            exact = false;
            break;
          }
        }
        CheckTrue(exact, "OldMagneticField preserved bit-exact across all SSP-RK(5,4) stages");
      }
    }
    if (!checked_old_mag && time_stepping == 4) {
      CheckTrue(g.GetRk4BAccSlab(0) == nullptr, "Rk4BAccSlab released after stage 4");
      checked_old_mag = true;
    }
    t += static_cast<double>(dt);
  }
  divb_out = max_ct_div_b(g);
  g.RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
  double l1 = 0.0;
  for (int j = s1; j <= e1; ++j) {
    for (int i = s0; i <= e0; ++i) {
      const std::size_t idx = static_cast<std::size_t>(j) * d0 + i;
      l1 += std::fabs(static_cast<double>(bf_host(g, 7)[idx]) -
                      bz_init[static_cast<std::size_t>((j - s1) * n + (i - s0))]);
    }
  }
  return l1 / static_cast<double>(n * n);
}

void test_comoving_ct_rk4_zero_drift() {
  TopGridData meta{};
  const int dims[3] = {16, 16, 1};
  init_rk_meta(meta, 2, dims, MHD_Li, WENO5, HLLD, 4, 4, CT_FourthOrder);
  ensure_cosmo_table();
  const FLOAT left[3] = {FLOAT(0.0), FLOAT(0.0), FLOAT(0.0)};
  const FLOAT right[3] = {FLOAT(1.0), FLOAT(1.0), FLOAT(1.0)};
  grid g;
  setup_grid_fields(g, 2, dims, 4, MHD_Li, left, right, MyProcessorNumber, 0, Real(0.3));

  const FLOAT t0 = InitialTimeInCodeUnits;
  FLOAT a0 = FLOAT(1.0), da0 = FLOAT(0.0);
  CheckTrue(CosmologyComputeExpansionFactor(t0, &a0, &da0) != FAIL,
            "CosmologyComputeExpansionFactor(t0)");
  // Uniform rest-frame gas + uniform magnetic field: B_tilde = sqrt(a)*B must stay exact!
  const Real bx0 = Real(0.75), by0 = Real(-0.35), bz0 = Real(0.2);
  for (int f = 0; f < 3; ++f) {
    const Real val = (f == 0) ? bx0 : ((f == 1) ? by0 : bz0);
    Real *mf = g.GetMagneticFieldHost(f);
    for (int k = 0; k < g.GetMagneticSize(f); ++k) {
      mf[k] = val;
    }
  }
  const int sz = g.GetGridSize();
  const Real b2 = bx0 * bx0 + by0 * by0 + bz0 * bz0;
  for (int i = 0; i < sz; ++i) {
    bf_host(g, 0)[i] = Real(1.0);
    bf_host(g, 1)[i] = Real(1.5) + Real(0.5) * b2;
    bf_host(g, 2)[i] = Real(0.0);
    bf_host(g, 3)[i] = Real(0.0);
    bf_host(g, 4)[i] = Real(0.0);
    bf_host(g, 5)[i] = bx0;
    bf_host(g, 6)[i] = by0;
    bf_host(g, 7)[i] = bz0;
  }
  g.SetTime(t0);
  const Real dt = Real(0.02);
  FLOAT a1 = FLOAT(1.0), da1 = FLOAT(0.0);
  CheckTrue(CosmologyComputeExpansionFactor(t0 + dt, &a1, &da1) != FAIL,
            "CosmologyComputeExpansionFactor(t0+dt)");
  CheckTrue(a1 > a0, "Comoving expansion factor advances across step");
  g.SetTimeStep(dt);
  g.CopyBaryonFieldToOldBaryonField(true);
  grid *garr[1] = {&g};
  int nsub[1] = {0};
  fluxes *const *sflux[1] = {nullptr};
  for (int st = 0; st < 5; ++st) {
    if (st > 0) {
      fill_periodic_baryon_ghosts(g);
      fill_periodic_ct_mag_ghosts(g);
    }
    CheckTrue(grid::SolveRK2_Batch(garr, 1, st, 0, nsub, sflux) != FAIL,
              "Comoving CT SSP-RK(5,4) SolveRK2_Batch succeeded");
  }
  g.RequireOnHost(enzo::target::kMhdCt, enzo::target::AccessMode::kReadOnly);
  const double scale = std::sqrt(static_cast<double>(a0) / static_cast<double>(a1));
  const int s0 = g.GetGridStartIndex(0), s1 = g.GetGridStartIndex(1);
  const int bxd0 = g.GetMagneticDim(0, 0), byd0 = g.GetMagneticDim(1, 0);
  CheckNear(static_cast<double>(g.GetMagneticFieldHost(0)[s1 * bxd0 + s0]),
            static_cast<double>(bx0) * scale, kConsTol,
            "Comoving CT SSP-RK(5,4) Bx telescopes with zero comoving drift");
  CheckNear(static_cast<double>(g.GetMagneticFieldHost(1)[s1 * byd0 + s0]),
            static_cast<double>(by0) * scale, kConsTol,
            "Comoving CT SSP-RK(5,4) By telescopes with zero comoving drift");
  CheckTrue(max_ct_div_b(g) <= kDivBTol, "Comoving CT SSP-RK(5,4) |div(B)| == 0");
}

void test_convergence_suite() {
  if (MyProcessorNumber != ROOT_PROCESSOR) {
    return;
  }
  // 2a. 1D acoustic wave convergence: SSP-RK(5,4) vs RK2 at fixed CFL.
  const double e16_rk4 = run_1d_acoustic_error(16, 4, /*check_old=*/true);
  const double e32_rk4 = run_1d_acoustic_error(32, 4, false);
  const double e64_rk4 = run_1d_acoustic_error(64, 4, false);
  const double ord_1d_a = std::log2(e16_rk4 / std::max(e32_rk4, 1.0e-30));
  const double ord_1d_b = std::log2(e32_rk4 / std::max(e64_rk4, 1.0e-30));
  const double e64_rk2 = run_1d_acoustic_error(64, 2, false);
  if (sizeof(Real) == 8) {
    CheckTrue(ord_1d_a > 3.7 && ord_1d_b > 3.7,
              "1D acoustic WENO5 + SSP-RK(5,4) achieves > 3.7th-order space-time convergence");
    CheckTrue(e64_rk4 < 0.05 * e64_rk2, "1D acoustic SSP-RK(5,4) beats RK2 by >20x at N=64");
  } else {
    CheckTrue(ord_1d_a > 3.5 && e64_rk4 < 1.0e-5 && e64_rk4 < 0.25 * e64_rk2,
              "1D FP32 WENO5 + SSP-RK(5,4) achieves >3.5th-order (16->32) & beats RK2 at N=64");
  }

  // 2b. 2D isentropic vortex: MP5 + transverse Laplacian + SSP-RK(5,4) vs RK2.
  const double v16_rk4 = run_2d_vortex_error(16, 4);
  const double v32_rk4 = run_2d_vortex_error(32, 4);
  const double v64_rk4 = run_2d_vortex_error(64, 4);
  const double v64_rk2 = run_2d_vortex_error(64, 2);
  const double ord_2d = std::log2(v32_rk4 / std::max(v64_rk4, 1.0e-30));
  if (sizeof(Real) == 8) {
    CheckTrue(ord_2d > 3.7,
              "2D vortex MP5 + TransLap + SSP-RK(5,4) achieves > 3.7th-order convergence");
    CheckTrue(v64_rk4 < 0.5 * v64_rk2, "2D vortex SSP-RK(5,4) beats RK2 at N=64");
  } else {
    CheckTrue(std::log2(v16_rk4 / std::max(v32_rk4, 1.0e-30)) > 2.8 && v64_rk4 < v64_rk2,
              "2D vortex FP32 SSP-RK(5,4) converges cleanly");
  }

  // 2c. 2D MHD_Li CT_FourthOrder Alfven wave + comoving CT zero drift.
  double divb16 = 0.0, divb32 = 0.0, divb64 = 0.0;
  const double a16 = run_2d_ct_alfven_error(16, 4, divb16);
  const double a32 = run_2d_ct_alfven_error(32, 4, divb32);
  const double a64 = run_2d_ct_alfven_error(64, 4, divb64);
  const double ord_ct = std::log2(a32 / std::max(a64, 1.0e-30));
  CheckTrue(divb16 <= kDivBTol && divb32 <= kDivBTol && divb64 <= kDivBTol,
            "2D CT_FourthOrder + SSP-RK(5,4) |div(B)| <= tol");
  if (sizeof(Real) == 8) {
    CheckTrue(ord_ct > 3.7,
              "2D MHD_Li CT_FourthOrder + SSP-RK(5,4) Alfven achieves > 3.7th-order convergence");
  } else {
    CheckTrue(std::log2(a16 / std::max(a32, 1.0e-30)) > 2.8,
              "2D MHD_Li FP32 CT_FourthOrder + SSP-RK(5,4) converges cleanly");
  }
  test_comoving_ct_rk4_zero_drift();

  std::printf(
      "  [PASS] test_convergence_suite (1D=%.2f/%.2f, 2D_vortex=%.2f, 2D_CT=%.2f, divB=%.2e)\n",
      ord_1d_a, ord_1d_b, ord_2d, ord_ct, divb64);
}

// =========================================================================
// Test 3: FOFC + stage-fallback conservation & positivity under TimeStepping=4
// =========================================================================
void test_fofc_and_fallback_conservation() {
  if (MyProcessorNumber != ROOT_PROCESSOR) {
    return;
  }
  // 3a. Strong 1D blast wave with HPUseFOFC = 1, WENO5, TimeStepping = 4.
  TopGridData meta{};
  const int dims[3] = {64, 1, 1};
  init_rk_meta(meta, 1, dims, HD_RK, WENO5, HLLC, 4, 4);
  HPParams.use_fofc = 1;
  const FLOAT left[3] = {FLOAT(0.0), FLOAT(0.0), FLOAT(0.0)};
  const FLOAT right[3] = {FLOAT(1.0), FLOAT(1.0), FLOAT(1.0)};
  grid g;
  setup_grid_fields(g, 1, dims, 4, HD_RK, left, right, MyProcessorNumber, 0, Real(0.3));
  const int s0 = g.GetGridStartIndex(0), e0 = g.GetGridEndIndex(0);
  const double gm1 = static_cast<double>(Gamma) - 1.0;
  for (int i = s0; i <= e0; ++i) {
    const int idx = i - s0;
    const double rho = (idx >= 28 && idx <= 35) ? 10.0 : 1.0e-2;
    const double p = (idx >= 28 && idx <= 35) ? 1.0e3 : 1.0e-3;
    const double vx = (idx < 32) ? 2.0 : -2.0;
    bf_host(g, 0)[i] = static_cast<Real>(rho);
    bf_host(g, 1)[i] = static_cast<Real>(p / (gm1 * rho) + 0.5 * vx * vx);
    bf_host(g, 2)[i] = static_cast<Real>(vx);
  }
  fill_periodic_baryon_ghosts(g);

  auto sum_conserved_1d = [&](grid &gr, double &M, double &P, double &E) {
    gr.RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
    M = P = E = 0.0;
    for (int i = s0; i <= e0; ++i) {
      const double rho = static_cast<double>(bf_host(gr, 0)[i]);
      const double et = static_cast<double>(bf_host(gr, 1)[i]);
      const double vx = static_cast<double>(bf_host(gr, 2)[i]);
      M += rho;
      P += rho * vx;
      E += rho * et;
    }
  };
  double M0 = 0.0, P0 = 0.0, E0 = 0.0;
  sum_conserved_1d(g, M0, P0, E0);

  grid *garr[1] = {&g};
  int nsub[1] = {0};
  fluxes *const *sflux[1] = {nullptr};
  for (int step = 0; step < 3; ++step) {
    const Real dt = g.ComputeTimeStep();
    g.SetTimeStep(dt);
    fill_periodic_baryon_ghosts(g);
    g.CopyBaryonFieldToOldBaryonField(true);
    for (int st = 0; st < 5; ++st) {
      if (st > 0) {
        fill_periodic_baryon_ghosts(g);
      }
      CheckTrue(grid::SolveRK2_Batch(garr, 1, st, 0, nsub, sflux) != FAIL,
                "FOFC blast SSP-RK(5,4) SolveRK2_Batch succeeded");
    }
  }
  double M1 = 0.0, P1 = 0.0, E1 = 0.0;
  sum_conserved_1d(g, M1, P1, E1);
  CheckNear(M1 / M0, 1.0, kConsTol, "FOFC SSP-RK(5,4) mass conserved to machine precision");
  CheckNear(P1, P0, kConsTol * std::max(1.0, M0), "FOFC SSP-RK(5,4) momentum conserved");
  CheckNear(E1 / E0, 1.0, kConsTol, "FOFC SSP-RK(5,4) total energy conserved to machine precision");
  for (int i = s0; i <= e0; ++i) {
    const double rho = static_cast<double>(bf_host(g, 0)[i]);
    const double et = static_cast<double>(bf_host(g, 1)[i]);
    const double vx = static_cast<double>(bf_host(g, 2)[i]);
    const double eint = et - 0.5 * vx * vx;
    CheckTrue(std::isfinite(rho) && rho > 0.0 && std::isfinite(eint) && eint > 0.0,
              "FOFC SSP-RK(5,4) blast stays strictly positive");
  }

  // 3b. Forced stage fallback on stages 1, 2, 3, and 4 with exact flux-register conservation.
  for (int force_st = 1; force_st <= 4; ++force_st) {
    HPParams.use_fofc = 0;
    grid gf;
    setup_grid_fields(gf, 1, dims, 4, HD_RK, left, right, MyProcessorNumber, 0, Real(0.2));
    for (int i = s0; i <= e0; ++i) {
      const double x = (static_cast<double>(i - s0) + 0.5) / 64.0;
      const double rho = 1.0 + 0.2 * std::sin(kTwoPi * x);
      const double vx = 0.3 * std::cos(kTwoPi * x);
      const double p = 1.0 + 0.1 * std::cos(kTwoPi * x);
      bf_host(gf, 0)[i] = static_cast<Real>(rho);
      bf_host(gf, 1)[i] = static_cast<Real>(p / (gm1 * rho) + 0.5 * vx * vx);
      bf_host(gf, 2)[i] = static_cast<Real>(vx);
    }
    fill_periodic_baryon_ghosts(gf);
    double fm0 = 0.0, fp0 = 0.0, fe0 = 0.0;
    sum_conserved_1d(gf, fm0, fp0, fe0);
    const Real dt_safe = gf.ComputeTimeStep() * Real(0.5);
    gf.SetTimeStep(dt_safe);
    gf.CopyBaryonFieldToOldBaryonField(true);
    grid *fgarr[1] = {&gf};
    for (int st = 0; st < 5; ++st) {
      if (st > 0) {
        fill_periodic_baryon_ghosts(gf);
      }
      if (st == force_st) {
        // Inject NaN in one active cell of current stage to force fallback recovery on `force_st`
        // (OldBaryonField remains intact and is restored on fallback retry).
        gf.RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
        bf_host(gf, 0)[s0 + 10] = std::numeric_limits<Real>::quiet_NaN();
      }
      CheckTrue(grid::SolveRK2_Batch(fgarr, 1, st, 0, nsub, sflux) != FAIL,
                "Forced stage-fallback SSP-RK(5,4) SolveRK2_Batch recovered");
    }
    double fm1 = 0.0, fp1 = 0.0, fe1 = 0.0;
    sum_conserved_1d(gf, fm1, fp1, fe1);
    CheckNear(fm1 / fm0, 1.0, kConsTol,
              "Forced stage fallback preserves mass to machine precision");
    CheckNear(fp1, fp0, kConsTol * std::max(1.0, fm0),
              "Forced stage fallback preserves momentum to machine precision");
    CheckNear(fe1 / fe0, 1.0, kConsTol,
              "Forced stage fallback preserves total energy to machine precision");
  }
  std::printf("  [PASS] test_fofc_and_fallback_conservation (FOFC + stages 1..4 fallback)\n");
}

// =========================================================================
// Test 4: Self-gravity 2-solve predictor vs RK4GravityPerStage = 1 +
//         ConservativeGravityEnergyFlux = 1 + 2-rank MPI rank symmetry
// =========================================================================
struct GravRunStats {
  double rho_rms = 0.0;
  double max_gres = 0.0;
};

GravRunStats run_self_gravity_rk4_case(int rk4_grav_per_stage, bool with_asym_sublevel) {
  TopGridData meta{};
  const int dims[3] = {16, 16, 16};
  init_rk_meta(meta, 3, dims, HD_RK, WENO5, HLLC, 4, 4);
  SelfGravity = 1;
  GravitationalConstant = Real(4.0 * kPi);
  HighOrderParams.rk4_gravity_per_stage = rk4_grav_per_stage;
  HighOrderParams.conservative_grav_energy = 1;
  MaximumRefinementLevel = with_asym_sublevel ? 1 : 0;

  // Split 16^3 top grid into two 8x16x16 sibling grids along x (balanced across ranks 0 & 1).
  const int ngrids = 2;
  grid g_arr[2];
  grid sub_g;
  HierarchyEntry he[2];
  HierarchyEntry sub_he;
  LevelHierarchyEntry lhe[2];
  LevelHierarchyEntry sub_lhe;
  HierarchyEntry *Grids[2] = {&he[0], &he[1]};
  LevelHierarchyEntry *LevelArray[MAX_DEPTH_OF_HIERARCHY] = {};
  LevelArray[0] = &lhe[0];

  int local_grids = 0;
  for (int g = 0; g < ngrids; ++g) {
    const int proc = (NumberOfProcessors > 1) ? (g % NumberOfProcessors) : 0;
    const FLOAT left[3] = {FLOAT(0.5 * g), FLOAT(0.0), FLOAT(0.0)};
    const FLOAT right[3] = {FLOAT(0.5 * (g + 1)), FLOAT(1.0), FLOAT(1.0)};
    const int nact[3] = {8, 16, 16};
    setup_grid_fields(g_arr[g], 3, nact, 4, HD_RK, left, right, proc, 0, Real(0.3));
    g_arr[g].SetGravityParameters(TopGridPeriodic);
    if (proc == MyProcessorNumber) {
      ++local_grids;
      const int s0 = g_arr[g].GetGridStartIndex(0), e0 = g_arr[g].GetGridEndIndex(0);
      const int s1 = g_arr[g].GetGridStartIndex(1), e1 = g_arr[g].GetGridEndIndex(1);
      const int s2 = g_arr[g].GetGridStartIndex(2), e2 = g_arr[g].GetGridEndIndex(2);
      const int d0 = g_arr[g].GetGridDimension(0), d1 = g_arr[g].GetGridDimension(1);
      const double dx = 1.0 / 16.0;
      const double gm1 = static_cast<double>(Gamma) - 1.0;
      for (int k = s2; k <= e2; ++k) {
        for (int j = s1; j <= e1; ++j) {
          for (int i = s0; i <= e0; ++i) {
            const double x =
                static_cast<double>(left[0]) + (static_cast<double>(i - s0) + 0.5) * dx;
            const double rho = 1.0 + 0.05 * std::cos(kTwoPi * x);
            const double p = 1.0;
            const std::size_t idx = (static_cast<std::size_t>(k) * d1 + j) * d0 + i;
            bf_host(g_arr[g], 0)[idx] = static_cast<Real>(rho);
            bf_host(g_arr[g], 1)[idx] = static_cast<Real>(p / (gm1 * rho));
            bf_host(g_arr[g], 2)[idx] = Real(0.0);
            bf_host(g_arr[g], 3)[idx] = Real(0.0);
            bf_host(g_arr[g], 4)[idx] = Real(0.0);
          }
        }
      }
    }
    he[g].GridData = &g_arr[g];
    he[g].NextGridThisLevel = (g + 1 < ngrids) ? &he[g + 1] : nullptr;
    he[g].NextGridNextLevel = nullptr;
    he[g].ParentGrid = nullptr;
    lhe[g].GridData = &g_arr[g];
    lhe[g].GridHierarchyEntry = &he[g];
    lhe[g].NextGridThisLevel = (g + 1 < ngrids) ? &lhe[g + 1] : nullptr;
  }

  SiblingGridList sib[2];
  for (int g = 0; g < ngrids; ++g) {
    sib[g].NumberOfSiblings = 2;
    sib[g].GridList = new grid *[2];
    sib[g].GridList[0] = &g_arr[0];
    sib[g].GridList[1] = &g_arr[1];
  }
  SiblingGridList sub_sib[1];
  sub_sib[0].NumberOfSiblings = 1;
  sub_sib[0].GridList = nullptr;
  SiblingGridList *sib_storage[MAX_DEPTH_OF_HIERARCHY] = {};
  sib_storage[0] = sib;

  if (with_asym_sublevel) {
    // Level-1 subgrid owned strictly by rank 0 (rank 1 has 0 local grids on level 1!).
    const FLOAT sle[3] = {FLOAT(0.0), FLOAT(0.25), FLOAT(0.25)};
    const FLOAT sre[3] = {FLOAT(0.25), FLOAT(0.75), FLOAT(0.75)};
    const int snact[3] = {8, 16, 16};
    setup_grid_fields(sub_g, 3, snact, 4, HD_RK, sle, sre, /*proc=*/0, /*level=*/1, Real(0.3));
    sub_g.SetGravityParameters(SubGridIsolated);
    if (MyProcessorNumber == 0) {
      const int s0 = sub_g.GetGridStartIndex(0), e0 = sub_g.GetGridEndIndex(0);
      const int s1 = sub_g.GetGridStartIndex(1), e1 = sub_g.GetGridEndIndex(1);
      const int s2 = sub_g.GetGridStartIndex(2), e2 = sub_g.GetGridEndIndex(2);
      const int d0 = sub_g.GetGridDimension(0), d1 = sub_g.GetGridDimension(1);
      const double dx = 1.0 / 32.0;
      const double gm1 = static_cast<double>(Gamma) - 1.0;
      for (int k = s2; k <= e2; ++k) {
        for (int j = s1; j <= e1; ++j) {
          for (int i = s0; i <= e0; ++i) {
            const double x = static_cast<double>(sle[0]) + (static_cast<double>(i - s0) + 0.5) * dx;
            const double rho = 1.0 + 0.05 * std::cos(kTwoPi * x);
            const double p = 1.0;
            const std::size_t idx = (static_cast<std::size_t>(k) * d1 + j) * d0 + i;
            bf_host(sub_g, 0)[idx] = static_cast<Real>(rho);
            bf_host(sub_g, 1)[idx] = static_cast<Real>(p / (gm1 * rho));
            bf_host(sub_g, 2)[idx] = Real(0.0);
            bf_host(sub_g, 3)[idx] = Real(0.0);
            bf_host(sub_g, 4)[idx] = Real(0.0);
          }
        }
      }
    }
    sub_he.GridData = &sub_g;
    sub_he.ParentGrid = &he[0];
    sub_he.NextGridThisLevel = nullptr;
    sub_he.NextGridNextLevel = nullptr;
    he[0].NextGridNextLevel = &sub_he;
    sub_lhe.GridData = &sub_g;
    sub_lhe.GridHierarchyEntry = &sub_he;
    sub_lhe.NextGridThisLevel = nullptr;
    LevelArray[1] = &sub_lhe;
    sub_sib[0].GridList = new grid *[1];
    sub_sib[0].GridList[0] = &sub_g;
    sib_storage[1] = sub_sib;
  }

  ExternalBoundary ext;
  init_periodic_external_boundary(ext, 3, dims, 4, HD_RK);
  int level_cycle[MAX_DEPTH_OF_HIERARCHY] = {};
  int nsub[2] = {0, 0};
  fluxes **sflux[2] = {nullptr, nullptr};
  std::vector<int> order = {0, 1};
  Real norm = Real(0.0);
  const Real dt = Real(0.01);
  for (int g = 0; g < ngrids; ++g) {
    g_arr[g].SetTimeStep(dt);
  }
  if (with_asym_sublevel) {
    sub_g.SetTimeStep(Real(0.5) * dt);
  }

  // Advance 2 full 5-stage steps on level 0 (and 1 rank-asymmetric sublevel step when enabled).
  const int nsteps = with_asym_sublevel ? 1 : 2;
  for (int step = 0; step < nsteps; ++step) {
    CheckTrue(SetBoundaryConditions(Grids, ngrids, sib, 0, &meta, &ext, LevelArray[0]) != FAIL,
              "Self-gravity SetBoundaryConditions(stage 0)");
    CheckTrue(PrepareDensityField(LevelArray, 0, &meta, FLOAT(0.0), sib_storage) != FAIL,
              "Self-gravity PrepareDensityField(When=0)");
    enzo::level::LevelPipeline::ComputeLevelGravity(Grids, order, ngrids, local_grids, 0, &meta,
                                                    &norm, dt, level_cycle);
    CheckTrue(
        SetAccelerationBoundary(Grids, ngrids, sib, 0, &meta, &ext, LevelArray[0], step) != FAIL,
        "Self-gravity SetAccelerationBoundary(stage 0)");
    for (int st = 0; st < 5; ++st) {
      CheckTrue(enzo::level::LevelPipeline::AdvanceLevelRK2Stage(
                    st, Grids, order, ngrids, local_grids, 0, level_cycle, nsub, sflux, &meta, &ext,
                    sib, LevelArray[0], LevelArray, sib_storage, &norm, dt, false) != FAIL,
                "Self-gravity AdvanceLevelRK2Stage succeeded");
    }
    for (int g = 0; g < ngrids; ++g) {
      g_arr[g].SetTimeNextTimestep();
    }
    if (with_asym_sublevel) {
      HierarchyEntry *SGrids[1] = {&sub_he};
      std::vector<int> sorder = {0};
      int snsub[1] = {0};
      fluxes **ssflux[1] = {nullptr};
      const int sloc = (MyProcessorNumber == 0) ? 1 : 0;
      CheckTrue(SetBoundaryConditions(SGrids, 1, sub_sib, 1, &meta, &ext, LevelArray[1]) != FAIL,
                "Sublevel rank-asymmetric SetBoundaryConditions");
      CheckTrue(PrepareDensityField(LevelArray, 1, &meta, FLOAT(0.0), sib_storage) != FAIL,
                "Sublevel rank-asymmetric PrepareDensityField(When=0)");
      enzo::level::LevelPipeline::ComputeLevelGravity(SGrids, sorder, 1, sloc, 1, &meta, &norm, dt,
                                                      level_cycle);
      CheckTrue(
          SetAccelerationBoundary(SGrids, 1, sub_sib, 1, &meta, &ext, LevelArray[1], 0) != FAIL,
          "Sublevel rank-asymmetric SetAccelerationBoundary");
      for (int st = 0; st < 5; ++st) {
        CheckTrue(enzo::level::LevelPipeline::AdvanceLevelRK2Stage(
                      st, SGrids, sorder, 1, sloc, 1, level_cycle, snsub, ssflux, &meta, &ext,
                      sub_sib, LevelArray[1], LevelArray, sib_storage, &norm, dt, false) != FAIL,
                  "Sublevel rank-asymmetric AdvanceLevelRK2Stage(nloc=0 on rank 1) succeeded");
      }
    }
  }

  // Measure density RMS and verify g_res = g_tot + grad(Phi) == 0 coherence.
  double local_sum2 = 0.0;
  double local_max_gres = 0.0;
  for (int g = 0; g < ngrids; ++g) {
    if (g_arr[g].ReturnProcessorNumber() != MyProcessorNumber) {
      continue;
    }
    g_arr[g].RequireOnHost(enzo::target::kBaryons | enzo::target::kAccel | enzo::target::kPotential,
                           enzo::target::AccessMode::kReadOnly);
    const int s0 = g_arr[g].GetGridStartIndex(0), e0 = g_arr[g].GetGridEndIndex(0);
    const int s1 = g_arr[g].GetGridStartIndex(1), e1 = g_arr[g].GetGridEndIndex(1);
    const int s2 = g_arr[g].GetGridStartIndex(2), e2 = g_arr[g].GetGridEndIndex(2);
    const int d0 = g_arr[g].GetGridDimension(0), d1 = g_arr[g].GetGridDimension(1);
    const Real *rho = bf_host(g_arr[g], 0);
    const Real *ax = g_arr[g].GetAccelerationFieldHost(0);
    const Real *pot = g_arr[g].GetPotentialFieldHost();
    int pdims[3] = {g_arr[g].ReturnGravitatingMassFieldDimension(0),
                    g_arr[g].ReturnGravitatingMassFieldDimension(1),
                    g_arr[g].ReturnGravitatingMassFieldDimension(2)};
    const double dx = static_cast<double>(g_arr[g].GetCellWidth(0, 0));
    const int off0 =
        enzo::nint((g_arr[g].GetGridLeftEdge(0) - g_arr[g].ReturnGravitatingMassFieldLeftEdge(0)) /
                   g_arr[g].GetCellWidth(0, 0));
    const int off1 =
        enzo::nint((g_arr[g].GetGridLeftEdge(1) - g_arr[g].ReturnGravitatingMassFieldLeftEdge(1)) /
                   g_arr[g].GetCellWidth(1, 0));
    const int off2 =
        enzo::nint((g_arr[g].GetGridLeftEdge(2) - g_arr[g].ReturnGravitatingMassFieldLeftEdge(2)) /
                   g_arr[g].GetCellWidth(2, 0));
    for (int k = s2; k <= e2; ++k) {
      for (int j = s1; j <= e1; ++j) {
        for (int i = s0; i <= e0; ++i) {
          const std::size_t idx = (static_cast<std::size_t>(k) * d1 + j) * d0 + i;
          const double dr = static_cast<double>(rho[idx]) - 1.0;
          local_sum2 += dr * dr;
          if (ax != nullptr && pot != nullptr && pdims[0] > 0) {
            const int pi = off0 + (i - s0);
            const int pj = off1 + (j - s1);
            const int pk = off2 + (k - s2);
            const std::size_t pm =
                (static_cast<std::size_t>(pk) * pdims[1] + pj) * pdims[0] + (pi - 1);
            const std::size_t pp =
                (static_cast<std::size_t>(pk) * pdims[1] + pj) * pdims[0] + (pi + 1);
            const double gx_pot =
                -0.5 * (static_cast<double>(pot[pp]) - static_cast<double>(pot[pm])) / dx;
            local_max_gres =
                std::max(local_max_gres, std::fabs(static_cast<double>(ax[idx]) - gx_pot));
          }
        }
      }
    }
  }
  double global_sum2 = local_sum2;
  double global_max_gres = local_max_gres;
#ifdef USE_MPI
  MPI_Allreduce(&local_sum2, &global_sum2, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
  MPI_Allreduce(&local_max_gres, &global_max_gres, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
#endif
  for (int g = 0; g < ngrids; ++g) {
    delete[] sib[g].GridList;
  }
  delete[] sub_sib[0].GridList;
  return {std::sqrt(global_sum2 / (16.0 * 16.0 * 16.0)), global_max_gres};
}

void test_self_gravity_rk4_schedules() {
  const GravRunStats s_2solve =
      run_self_gravity_rk4_case(/*per_stage=*/0, /*with_asym_sublevel=*/false);
  const GravRunStats s_perstg =
      run_self_gravity_rk4_case(/*per_stage=*/1, /*with_asym_sublevel=*/false);
  CheckTrue(std::isfinite(s_2solve.rho_rms) && s_2solve.rho_rms > 0.0,
            "RK4 2-solve predictor self-gravity produced finite growth");
  CheckNear(s_2solve.rho_rms, s_perstg.rho_rms, 1.0e-4,
            "RK4 2-solve predictor agrees closely with RK4GravityPerStage=1");
  CheckTrue(s_2solve.max_gres <= kConsTol,
            "RK4 2-solve predictor keeps g_res = g_tot + grad(Phi) == 0 coherent");
  CheckTrue(s_perstg.max_gres <= kConsTol,
            "RK4GravityPerStage=1 keeps g_res = g_tot + grad(Phi) == 0 coherent");

  // Exercise rank-asymmetric level-1 sublevel (rank 1 owns 0 local grids under -np 2).
  const GravRunStats s_sub_2s =
      run_self_gravity_rk4_case(/*per_stage=*/0, /*with_asym_sublevel=*/true);
  const GravRunStats s_sub_ps =
      run_self_gravity_rk4_case(/*per_stage=*/1, /*with_asym_sublevel=*/true);
  CheckTrue(std::isfinite(s_sub_2s.rho_rms) && std::isfinite(s_sub_ps.rho_rms),
            "RK4 rank-asymmetric sublevel (nloc=0 on rank 1) completed cleanly");
  if (MyProcessorNumber == ROOT_PROCESSOR) {
    std::printf("  [PASS] test_self_gravity_rk4_schedules (2solve=%.6e, perstg=%.6e, gres=%.2e)\n",
                s_2solve.rho_rms, s_perstg.rho_rms, s_2solve.max_gres);
  }
}

// =========================================================================
// Test 5: 2-level subcycled AMR smooth wave crossing coarse-fine &
//         coarse-coarse multi-patch seams (1-rank & 2-rank MPI)
// =========================================================================
double run_amr_subcycle_interp_error(int nc, int amr_ho_interp, bool check_stiff_and_cleanup) {
  TopGridData meta{};
  const int dims[3] = {nc, nc, 1};
  init_rk_meta(meta, 2, dims, HD_RK, WENO5, HLLC, 4, 4);
  MaximumRefinementLevel = 1;
  InterpolationMethod = FourthOrderPPM5;
  HighOrderParams.amr_high_order_time_interp = amr_ho_interp;

  // Level 0: two sibling coarse grids split along x at x = 0.5 (rank 0 and rank 1 under -np 2).
  // Level 1: refined child grid [0.25, 0.75] x [0.25, 0.75] straddling the coarse-coarse seam!
  grid cgrid[2];
  grid fgrid;
  HierarchyEntry che[2];
  HierarchyEntry fhe;
  LevelHierarchyEntry clhe[2];
  LevelHierarchyEntry flhe;
  HierarchyEntry *CGrids[2] = {&che[0], &che[1]};
  LevelHierarchyEntry *LevelArray[MAX_DEPTH_OF_HIERARCHY] = {};
  LevelArray[0] = &clhe[0];
  LevelArray[1] = &flhe;

  const double rho0 = 1.0;
  const double p0 = 1.0 / static_cast<double>(Gamma);
  const double cs = std::sqrt(static_cast<double>(Gamma) * p0 / rho0);
  const double amp = (sizeof(Real) == 4) ? 1.0e-3 : 1.0e-5;
  const double gm = static_cast<double>(Gamma);
  const double gm1 = gm - 1.0;

  // Use cos(2*pi*(x - cs*t)) so x = 0.5 (coarse-coarse seam) is a temporal extremum where
  // |d^2 rho / dt^2| is maximal and linear temporal interpolation suffers full O(dt_c^2) error.
  auto exact_wave = [&](double x, double t, double &rho, double &vx, double &etot) {
    const double s = std::cos(kTwoPi * (x - cs * t));
    rho = rho0 * (1.0 + amp * s);
    vx = cs * amp * s;
    const double p = p0 * (1.0 + gm * amp * s);
    etot = p / (gm1 * rho) + 0.5 * vx * vx;
  };

  int local_coarse = 0;
  const int ncx = nc / 2;
  for (int g = 0; g < 2; ++g) {
    const int proc = (NumberOfProcessors > 1) ? (g % NumberOfProcessors) : 0;
    const FLOAT left[3] = {FLOAT(0.5 * g), FLOAT(0.0), FLOAT(0.0)};
    const FLOAT right[3] = {FLOAT(0.5 * (g + 1)), FLOAT(1.0), FLOAT(1.0)};
    const int nact[3] = {ncx, nc, 1};
    setup_grid_fields(cgrid[g], 2, nact, 4, HD_RK, left, right, proc, 0, Real(0.4));
    if (proc == MyProcessorNumber) {
      ++local_coarse;
      const int s0 = cgrid[g].GetGridStartIndex(0), e0 = cgrid[g].GetGridEndIndex(0);
      const int s1 = cgrid[g].GetGridStartIndex(1), e1 = cgrid[g].GetGridEndIndex(1);
      const int d0 = cgrid[g].GetGridDimension(0);
      const double dx = 1.0 / static_cast<double>(nc);
      const double gp[2] = {-0.5 / std::sqrt(3.0), 0.5 / std::sqrt(3.0)};
      for (int j = s1; j <= e1; ++j) {
        for (int i = s0; i <= e0; ++i) {
          double rho_a = 0.0, vx_a = 0.0, et_a = 0.0;
          for (int qx = 0; qx < 2; ++qx) {
            const double x =
                static_cast<double>(left[0]) + (static_cast<double>(i - s0) + 0.5 + gp[qx]) * dx;
            double r, v, e;
            exact_wave(x, 0.0, r, v, e);
            rho_a += 0.5 * r;
            vx_a += 0.5 * v;
            et_a += 0.5 * e;
          }
          const std::size_t idx = static_cast<std::size_t>(j) * d0 + i;
          bf_host(cgrid[g], 0)[idx] = static_cast<Real>(rho_a);
          bf_host(cgrid[g], 1)[idx] = static_cast<Real>(et_a);
          bf_host(cgrid[g], 2)[idx] = static_cast<Real>(vx_a);
          bf_host(cgrid[g], 3)[idx] = Real(0.0);
        }
      }
    }
    che[g].GridData = &cgrid[g];
    che[g].NextGridThisLevel = (g == 0) ? &che[1] : nullptr;
    che[g].NextGridNextLevel = nullptr;
    che[g].ParentGrid = nullptr;
    clhe[g].GridData = &cgrid[g];
    clhe[g].GridHierarchyEntry = &che[g];
    clhe[g].NextGridThisLevel = (g == 0) ? &clhe[1] : nullptr;
  }

  // Child grid owned by rank 0, parented by cgrid[1] (remote on rank 1 under -np 2!) and
  // overlapping both cgrid[1] interior and cgrid[1]'s left ghost zone (from cgrid[0] seam!).
  const FLOAT fleft[3] = {FLOAT(0.5), FLOAT(0.25), FLOAT(0.0)};
  const FLOAT fright[3] = {FLOAT(0.75), FLOAT(0.75), FLOAT(1.0)};
  const int fnact[3] = {nc / 2, nc, 1};
  setup_grid_fields(fgrid, 2, fnact, 4, HD_RK, fleft, fright, /*proc=*/0, /*level=*/1, Real(0.4));
  fhe.GridData = &fgrid;
  fhe.ParentGrid = &che[1];
  fhe.NextGridThisLevel = nullptr;
  fhe.NextGridNextLevel = nullptr;
  che[1].NextGridNextLevel = &fhe;
  flhe.GridData = &fgrid;
  flhe.GridHierarchyEntry = &fhe;
  flhe.NextGridThisLevel = nullptr;

  SiblingGridList csib[2];
  for (int g = 0; g < 2; ++g) {
    csib[g].NumberOfSiblings = 2;
    csib[g].GridList = new grid *[2];
    csib[g].GridList[0] = &cgrid[0];
    csib[g].GridList[1] = &cgrid[1];
  }
  SiblingGridList fsib[1];
  fsib[0].NumberOfSiblings = 1;
  fsib[0].GridList = new grid *[1];
  fsib[0].GridList[0] = &fgrid;
  SiblingGridList *sib_storage[MAX_DEPTH_OF_HIERARCHY] = {};
  sib_storage[0] = csib;
  sib_storage[1] = fsib;

  ExternalBoundary ext;
  init_periodic_external_boundary(ext, 2, dims, 4, HD_RK);
  int level_cycle[MAX_DEPTH_OF_HIERARCHY] = {};
  int nsub[2] = {0, 0};
  fluxes **sflux[2] = {nullptr, nullptr};
  std::vector<int> corder = {0, 1};
  Real norm = Real(0.0);

  // Take 1 coarse step of dt_c = 0.5 / nc (fixed CFL ~ 0.5*cs) via AdvanceLevelRK2Stage.
  const Real dt_c = static_cast<Real>(0.45 / (cs * static_cast<double>(nc)));
  for (int g = 0; g < 2; ++g) {
    cgrid[g].SetTime(FLOAT(0.0));
    cgrid[g].SetTimeStep(dt_c);
  }
  CheckTrue(SetBoundaryConditions(CGrids, 2, csib, 0, &meta, &ext, LevelArray[0]) != FAIL,
            "AMR coarse SetBoundaryConditions(t=0)");
  for (int st = 0; st < 5; ++st) {
    CheckTrue(enzo::level::LevelPipeline::AdvanceLevelRK2Stage(
                  st, CGrids, corder, 2, local_coarse, 0, level_cycle, nsub, sflux, &meta, &ext,
                  csib, LevelArray[0], LevelArray, sib_storage, &norm, dt_c, false) != FAIL,
              "AMR coarse AdvanceLevelRK2Stage succeeded");
  }
  for (int g = 0; g < 2; ++g) {
    cgrid[g].SetTimeNextTimestep();
  }
  CheckTrue(SetBoundaryConditions(CGrids, 2, csib, 0, &meta, &ext, LevelArray[0]) != FAIL,
            "AMR coarse post-Step-5 SetBoundaryConditions");
  if (amr_ho_interp != 0) {
    CheckTrue(enzo::amr::ExchangeLevelDenseOutputSlopes(CGrids, 2, csib, &meta, 0) != FAIL,
              "AMR coarse ExchangeLevelDenseOutputSlopes");
  }

  // Prolong child grid ghosts at subcycle midpoint theta = 0.5 (t_child = 0.5 * dt_c), crossing
  // the coarse-coarse seam x = 0.5 (where cgrid[1]'s left ghosts came from cgrid[0]!).
  const FLOAT t_mid = FLOAT(0.5) * dt_c;
  fgrid.SetTime(t_mid);
  HierarchyEntry *FGrids[1] = {&fhe};
  CheckTrue(SetBoundaryConditions(FGrids, 1, fsib, 1, &meta, &ext, LevelArray[1]) != FAIL,
            "AMR fine SetBoundaryConditions(theta=0.5)");

  double max_ghost_err = 0.0;
  if (MyProcessorNumber == 0) {
    fgrid.RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
    const int s0 = fgrid.GetGridStartIndex(0);
    const int s1 = fgrid.GetGridStartIndex(1), e1 = fgrid.GetGridEndIndex(1);
    const int d0 = fgrid.GetGridDimension(0);
    const double dx_f = static_cast<double>(fgrid.GetCellWidth(0, 0));
    const double gp[2] = {-0.5 / std::sqrt(3.0), 0.5 / std::sqrt(3.0)};
    // Measure error in left ghost zone (i = s0 - 1, right across the coarse-coarse seam x = 0.5!).
    for (int j = s1; j <= e1; ++j) {
      for (int i = s0 - 2; i < s0; ++i) {
        double rho_ex = 0.0;
        for (int qx = 0; qx < 2; ++qx) {
          const double x =
              static_cast<double>(fleft[0]) + (static_cast<double>(i - s0) + 0.5 + gp[qx]) * dx_f;
          double r, v, e;
          exact_wave(x, static_cast<double>(t_mid), r, v, e);
          rho_ex += 0.5 * r;
        }
        const std::size_t idx = static_cast<std::size_t>(j) * d0 + i;
        max_ghost_err = std::max(max_ghost_err,
                                 std::fabs(static_cast<double>(bf_host(fgrid, 0)[idx]) - rho_ex));
      }
    }
  }
#ifdef USE_MPI
  MPI_Bcast(&max_ghost_err, 1, MPI_DOUBLE, 0, MPI_COMM_WORLD);
#endif

  if (check_stiff_and_cleanup && amr_ho_interp == 1) {
    // 5a. Null-slope restart fallback matches linear bit-identically.
    std::vector<Real> lin_ref;
    for (int g = 0; g < 2; ++g) {
      if (cgrid[g].ReturnProcessorNumber() == MyProcessorNumber) {
        cgrid[g].InvalidateDenseOutputSlopes();
      }
    }
    CheckTrue(SetBoundaryConditions(FGrids, 1, fsib, 1, &meta, &ext, LevelArray[1]) != FAIL,
              "AMR fine SetBoundaryConditions with invalidated slopes");
    if (MyProcessorNumber == 0) {
      fgrid.RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
      lin_ref.assign(bf_host(fgrid, 0), bf_host(fgrid, 0) + fgrid.GetGridSize());
    }
    HighOrderParams.amr_high_order_time_interp = 0;
    CheckTrue(SetBoundaryConditions(FGrids, 1, fsib, 1, &meta, &ext, LevelArray[1]) != FAIL,
              "AMR fine SetBoundaryConditions with AMRHighOrderTimeInterp=0");
    if (MyProcessorNumber == 0) {
      fgrid.RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
      const Real *r0 = bf_host(fgrid, 0);
      bool bit_exact = true;
      for (std::size_t k = 0; k < lin_ref.size(); ++k) {
        if (lin_ref[k] != r0[k]) {
          bit_exact = false;
          break;
        }
      }
      CheckTrue(bit_exact,
                "Null/invalidated dense-output slopes fall back bit-identically to linear");
    }
    HighOrderParams.amr_high_order_time_interp = 1;

    // 5b. Stiff post-step cooling jump in coarse BaryonField stays strictly positive/monotone.
    for (int g = 0; g < 2; ++g) {
      if (cgrid[g].ReturnProcessorNumber() == MyProcessorNumber) {
        cgrid[g].AllocateDenseOutputSlopes(enzo::target::gpu_active(), /*zero_init=*/false);
        cgrid[g].RequireOnHost(enzo::target::kBaryons | enzo::target::kOldBaryons,
                               enzo::target::AccessMode::kReadWrite);
        cgrid[g].EnsureDenseOutputSlopesOnHost();
        const int sz = cgrid[g].GetGridSize();
        const int ds = cgrid[g].GetDenseOutputSlopeStride();
        for (int i = 0; i < sz; ++i) {
          obf_host(cgrid[g], 0)[i] = Real(1.0);
          bf_host(cgrid[g], 0)[i] = Real(1.0e-3);
          obf_host(cgrid[g], 1)[i] = Real(1.0);
          bf_host(cgrid[g], 1)[i] = Real(1.0e-3);
          cgrid[g].GetDenseOutputSlope0Host()[i] = Real(2.0);
          cgrid[g].GetDenseOutputSlope1Host()[i] = Real(2.0);
          cgrid[g].GetDenseOutputSlope0Host()[ds + i] = Real(2.0);
          cgrid[g].GetDenseOutputSlope1Host()[ds + i] = Real(2.0);
        }
        cgrid[g].MarkDenseOutputSlopesHostModified();
      }
    }
    for (double th : {0.25, 0.5, 0.75}) {
      fgrid.SetTime(static_cast<FLOAT>(th) * dt_c);
      CheckTrue(SetBoundaryConditions(FGrids, 1, fsib, 1, &meta, &ext, LevelArray[1]) != FAIL,
                "AMR fine SetBoundaryConditions on stiff cooling jump");
      if (MyProcessorNumber == 0) {
        fgrid.RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
        const int s0 = fgrid.GetGridStartIndex(0);
        const int s1 = fgrid.GetGridStartIndex(1), e1 = fgrid.GetGridEndIndex(1);
        const int d0 = fgrid.GetGridDimension(0);
        for (int j = s1; j <= e1; ++j) {
          const Real rv = bf_host(fgrid, 0)[j * d0 + (s0 - 1)];
          const Real ev = bf_host(fgrid, 1)[j * d0 + (s0 - 1)];
          CheckTrue(
              rv >= Real(0.9e-3) && rv <= Real(1.01) && ev >= Real(0.9e-3) && ev <= Real(1.01),
              "Stiff cooling jump child boundary stays strictly positive & monotone");
        }
      }
    }

    // 5c. EvictInactiveLevelOldFields releases dense-output slopes cleanly (0 B retained).
    EvictInactiveLevelOldFields(LevelArray, 0, /*discard_device=*/true, 0u);
    for (int g = 0; g < 2; ++g) {
      if (cgrid[g].ReturnProcessorNumber() == MyProcessorNumber) {
        CheckTrue(!cgrid[g].HasValidDenseOutputSlopes(),
                  "EvictInactiveLevelOldFields clears HasValidDenseOutputSlopes");
        CheckTrue(cgrid[g].GetDeviceDenseOutputSlopeBytes() == 0u,
                  "EvictInactiveLevelOldFields frees device slope VRAM");
      }
    }
  }

  delete[] csib[0].GridList;
  delete[] csib[1].GridList;
  delete[] fsib[0].GridList;
  return max_ghost_err;
}

void test_amr_subcycle_high_order_time_interp() {
  const double err_lin_16 = run_amr_subcycle_interp_error(16, /*ho=*/0, false);
  const double err_ho_16 = run_amr_subcycle_interp_error(16, /*ho=*/1, false);
  const double err_lin_32 = run_amr_subcycle_interp_error(32, /*ho=*/0, false);
  const double err_ho_32 = run_amr_subcycle_interp_error(32, /*ho=*/1, /*check_stiff=*/true);
  const double ord_ho = std::log2(err_ho_16 / std::max(err_ho_32, 1.0e-30));
  const double ord_lin = std::log2(err_lin_16 / std::max(err_lin_32, 1.0e-30));

  if (sizeof(Real) == 8) {
    CheckTrue(err_ho_32 < 0.05 * err_lin_32,
              "AMRHighOrderTimeInterp=1 reduces subcycle ghost error by >20x vs linear at N=32");
    CheckTrue(ord_ho > 3.5, "AMRHighOrderTimeInterp=1 achieves > 3.5th-order subcycle convergence");
  } else {
    CheckTrue(err_ho_32 < 0.2 * err_lin_32 && err_ho_32 < 2.5e-7,
              "AMRHighOrderTimeInterp=1 FP32 reduces error to ~1 ULP vs linear at N=32");
  }
  if (MyProcessorNumber == ROOT_PROCESSOR) {
    std::printf(
        "  [PASS] test_amr_subcycle_high_order_time_interp (lin=%.2e [p=%.2f], ho=%.2e [p=%.2f], "
        "ratio=%.1fx, ranks=%d)\n",
        err_lin_32, ord_lin, err_ho_32, ord_ho, err_lin_32 / std::max(err_ho_32, 1.0e-30),
        NumberOfProcessors);
  }

  // Also verify 3D SecondOrderA GPU-batch / ExchangeAndInterpolateParentBoundariesDevice path.
  // Measure pure temporal interpolation error by comparing against SecondOrderA prolongation
  // of the exact analytical coarse grid at t = t_mid (isolating temporal error from spatial O(dx^2)).
  {
    auto run_3d_subcycle = [&](int ho_flag) -> double {
      TopGridData meta{};
      const int dims3[3] = {16, 16, 16};
      init_rk_meta(meta, 3, dims3, HD_RK, WENO5, HLLC, 4, 4);
      MaximumRefinementLevel = 1;
      InterpolationMethod = SecondOrderA;
      HighOrderParams.amr_high_order_time_interp = ho_flag;
      grid cg[2];
      grid fg;
      HierarchyEntry che[2], fhe;
      LevelHierarchyEntry clhe[2], flhe;
      HierarchyEntry *CGrids[2] = {&che[0], &che[1]};
      LevelHierarchyEntry *LevelArray[MAX_DEPTH_OF_HIERARCHY] = {};
      LevelArray[0] = &clhe[0];
      LevelArray[1] = &flhe;

      const double rho0 = 1.0, p0 = 1.0 / static_cast<double>(Gamma);
      const double cs = std::sqrt(static_cast<double>(Gamma) * p0 / rho0);
      const double amp = (sizeof(Real) == 4) ? 1.0e-3 : 1.0e-5;
      const double gm = static_cast<double>(Gamma), gm1 = gm - 1.0;
      auto init_coarse_at_time = [&](double t_eval) {
        const double dx = 1.0 / 16.0;
        const double gp[2] = {-0.5 / std::sqrt(3.0), 0.5 / std::sqrt(3.0)};
        for (int g = 0; g < 2; ++g) {
          if (cg[g].ReturnProcessorNumber() != MyProcessorNumber) {
            continue;
          }
          cg[g].RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kWriteOverwrite);
          const int s0 = cg[g].GetGridStartIndex(0), e0 = cg[g].GetGridEndIndex(0);
          const int s1 = cg[g].GetGridStartIndex(1), e1 = cg[g].GetGridEndIndex(1);
          const int s2 = cg[g].GetGridStartIndex(2), e2 = cg[g].GetGridEndIndex(2);
          const int d0 = cg[g].GetGridDimension(0), d1 = cg[g].GetGridDimension(1);
          const double le0 = static_cast<double>(cg[g].GetGridLeftEdge(0));
          for (int k = s2; k <= e2; ++k) {
            for (int j = s1; j <= e1; ++j) {
              for (int i = s0; i <= e0; ++i) {
                double rho_a = 0.0, vx_a = 0.0, et_a = 0.0;
                for (int qx = 0; qx < 2; ++qx) {
                  const double x = le0 + (static_cast<double>(i - s0) + 0.5 + gp[qx]) * dx;
                  const double s = std::cos(kTwoPi * (x - cs * t_eval));
                  const double rho = rho0 * (1.0 + amp * s);
                  const double vx = cs * amp * s;
                  const double p = p0 * (1.0 + gm * amp * s);
                  rho_a += 0.5 * rho;
                  vx_a += 0.5 * vx;
                  et_a += 0.5 * (p / (gm1 * rho) + 0.5 * vx * vx);
                }
                const std::size_t idx = (static_cast<std::size_t>(k) * d1 + j) * d0 + i;
                bf_host(cg[g], 0)[idx] = static_cast<Real>(rho_a);
                bf_host(cg[g], 1)[idx] = static_cast<Real>(et_a);
                bf_host(cg[g], 2)[idx] = static_cast<Real>(vx_a);
                bf_host(cg[g], 3)[idx] = Real(0.0);
                bf_host(cg[g], 4)[idx] = Real(0.0);
              }
            }
          }
        }
      };

      int local_c = 0;
      for (int g = 0; g < 2; ++g) {
        const int proc = (NumberOfProcessors > 1) ? (g % NumberOfProcessors) : 0;
        const FLOAT le[3] = {FLOAT(0.5 * g), FLOAT(0.0), FLOAT(0.0)};
        const FLOAT re[3] = {FLOAT(0.5 * (g + 1)), FLOAT(1.0), FLOAT(1.0)};
        const int nact[3] = {8, 16, 16};
        setup_grid_fields(cg[g], 3, nact, 4, HD_RK, le, re, proc, 0, Real(0.4));
        if (proc == MyProcessorNumber) {
          ++local_c;
        }
        che[g].GridData = &cg[g];
        che[g].NextGridThisLevel = (g == 0) ? &che[1] : nullptr;
        che[g].NextGridNextLevel = nullptr;
        che[g].ParentGrid = nullptr;
        clhe[g].GridData = &cg[g];
        clhe[g].GridHierarchyEntry = &che[g];
        clhe[g].NextGridThisLevel = (g == 0) ? &clhe[1] : nullptr;
      }
      init_coarse_at_time(0.0);

      const FLOAT fle[3] = {FLOAT(0.5), FLOAT(0.25), FLOAT(0.25)};
      const FLOAT fre[3] = {FLOAT(0.75), FLOAT(0.75), FLOAT(0.75)};
      const int fnact[3] = {8, 16, 16};
      setup_grid_fields(fg, 3, fnact, 4, HD_RK, fle, fre, 0, 1, Real(0.4));
      fhe.GridData = &fg;
      fhe.ParentGrid = &che[1];
      fhe.NextGridThisLevel = nullptr;
      fhe.NextGridNextLevel = nullptr;
      che[1].NextGridNextLevel = &fhe;
      flhe.GridData = &fg;
      flhe.GridHierarchyEntry = &fhe;
      flhe.NextGridThisLevel = nullptr;

      SiblingGridList csib[2];
      for (int g = 0; g < 2; ++g) {
        csib[g].NumberOfSiblings = 2;
        csib[g].GridList = new grid *[2];
        csib[g].GridList[0] = &cg[0];
        csib[g].GridList[1] = &cg[1];
      }
      SiblingGridList fsib[1];
      fsib[0].NumberOfSiblings = 1;
      fsib[0].GridList = new grid *[1];
      fsib[0].GridList[0] = &fg;
      SiblingGridList *sib_s[MAX_DEPTH_OF_HIERARCHY] = {};
      sib_s[0] = csib;
      sib_s[1] = fsib;

      ExternalBoundary ext3;
      init_periodic_external_boundary(ext3, 3, dims3, 4, HD_RK);
      int lc[MAX_DEPTH_OF_HIERARCHY] = {};
      int nsub3[2] = {0, 0};
      fluxes **sf3[2] = {nullptr, nullptr};
      std::vector<int> ord3 = {0, 1};
      Real norm3 = Real(0.0);
      const Real dt_c = static_cast<Real>(0.45 / (cs * 16.0));
      for (int g = 0; g < 2; ++g) {
        cg[g].SetTime(FLOAT(0.0));
        cg[g].SetTimeStep(dt_c);
      }
      CheckTrue(SetBoundaryConditions(CGrids, 2, csib, 0, &meta, &ext3, LevelArray[0]) != FAIL,
                "3D AMR coarse SetBoundaryConditions");
      for (int st = 0; st < 5; ++st) {
        CheckTrue(enzo::level::LevelPipeline::AdvanceLevelRK2Stage(
                      st, CGrids, ord3, 2, local_c, 0, lc, nsub3, sf3, &meta, &ext3, csib,
                      LevelArray[0], LevelArray, sib_s, &norm3, dt_c, false) != FAIL,
                  "3D AMR coarse AdvanceLevelRK2Stage");
      }
      for (int g = 0; g < 2; ++g) {
        cg[g].SetTimeNextTimestep();
      }
      CheckTrue(SetBoundaryConditions(CGrids, 2, csib, 0, &meta, &ext3, LevelArray[0]) != FAIL,
                "3D AMR coarse post-Step-5 SetBoundaryConditions");
      if (ho_flag != 0) {
        CheckTrue(enzo::amr::ExchangeLevelDenseOutputSlopes(CGrids, 2, csib, &meta, 0) != FAIL,
                  "3D AMR coarse ExchangeLevelDenseOutputSlopes");
      }
      const FLOAT t_mid = FLOAT(0.5) * dt_c;
      fg.SetTime(t_mid);
      HierarchyEntry *FGrids[1] = {&fhe};
      CheckTrue(SetBoundaryConditions(FGrids, 1, fsib, 1, &meta, &ext3, LevelArray[1]) != FAIL,
                "3D AMR fine SetBoundaryConditions(theta=0.5)");
      std::vector<Real> got_rho;
      if (MyProcessorNumber == 0) {
        fg.RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
        got_rho.assign(bf_host(fg, 0), bf_host(fg, 0) + fg.GetGridSize());
      }

      // Compute exact spatial SecondOrderA reference at t = t_mid (same_time = true).
      init_coarse_at_time(static_cast<double>(t_mid));
      for (int g = 0; g < 2; ++g) {
        cg[g].SetTime(t_mid);
      }
      CheckTrue(SetBoundaryConditions(CGrids, 2, csib, 0, &meta, &ext3, LevelArray[0]) != FAIL,
                "3D AMR exact-ref coarse SetBoundaryConditions");
      CheckTrue(SetBoundaryConditions(FGrids, 1, fsib, 1, &meta, &ext3, LevelArray[1]) != FAIL,
                "3D AMR exact-ref fine SetBoundaryConditions");

      double err3 = 0.0;
      if (MyProcessorNumber == 0) {
        fg.RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
        const int s0 = fg.GetGridStartIndex(0);
        const int s1 = fg.GetGridStartIndex(1), e1 = fg.GetGridEndIndex(1);
        const int s2 = fg.GetGridStartIndex(2), e2 = fg.GetGridEndIndex(2);
        const int d0 = fg.GetGridDimension(0), d1 = fg.GetGridDimension(1);
        for (int k = s2; k <= e2; ++k) {
          for (int j = s1; j <= e1; ++j) {
            const std::size_t idx = (static_cast<std::size_t>(k) * d1 + j) * d0 + (s0 - 1);
            err3 = std::max(err3, std::fabs(static_cast<double>(got_rho[idx]) -
                                            static_cast<double>(bf_host(fg, 0)[idx])));
          }
        }
      }
#ifdef USE_MPI
      MPI_Bcast(&err3, 1, MPI_DOUBLE, 0, MPI_COMM_WORLD);
#endif
      EvictInactiveLevelOldFields(LevelArray, 0, /*discard_device=*/true, 0u);
      delete[] csib[0].GridList;
      delete[] csib[1].GridList;
      delete[] fsib[0].GridList;
      return err3;
    };
    const double e3_lin = run_3d_subcycle(0);
    const double e3_ho = run_3d_subcycle(1);
    CheckTrue(e3_ho < 0.05 * e3_lin,
              "3D SecondOrderA GPU/CPU batch AMRHighOrderTimeInterp=1 beats linear by >20x");
    if (MyProcessorNumber == ROOT_PROCESSOR) {
      std::printf("  [PASS] 3D GPU-batch subcycle AMR (lin=%.2e, ho=%.2e, ratio=%.1fx, ranks=%d)\n",
                  e3_lin, e3_ho, e3_lin / std::max(e3_ho, 1.0e-30), NumberOfProcessors);
    }
  }
}

// =========================================================================
// Test 6: C2 (3-level AMR post-Step-5 epoch + comoving Hubble-drag slopes)
//         & I1 (reflecting external boundary slope symmetry)
// =========================================================================
void test_c2_multilevel_comoving_and_reflecting() {
  // 6a. 3-level AMR hierarchy: level-1 outer coarse-fine ghost slopes must reflect t^{n+1}
  // after SetTimeNextTimestep + SetBoundaryConditions + ExchangeLevelDenseOutputSlopes.
  {
    auto run_3level_l2_err = [&](int ho_flag) -> double {
      TopGridData meta{};
      const int dims[3] = {16, 16, 1};
      init_rk_meta(meta, 2, dims, HD_RK, WENO5, HLLC, 4, 4);
      MaximumRefinementLevel = 2;
      InterpolationMethod = FourthOrderPPM5;
      HighOrderParams.amr_high_order_time_interp = ho_flag;

      const double rho0 = 1.0, p0 = 1.0 / static_cast<double>(Gamma);
      const double cs = std::sqrt(static_cast<double>(Gamma) * p0 / rho0);
      const double amp = (sizeof(Real) == 4) ? 1.0e-2 : 1.0e-5;
      const double gm = static_cast<double>(Gamma), gm1 = gm - 1.0;
      auto exact_w = [&](double x, double t, double &rho, double &vx, double &et) {
        const double s = std::cos(kTwoPi * (x - cs * t));
        rho = rho0 * (1.0 + amp * s);
        vx = cs * amp * s;
        const double p = p0 * (1.0 + gm * amp * s);
        et = p / (gm1 * rho) + 0.5 * vx * vx;
      };
      auto fill_grid = [&](grid &g, double t_init) {
        if (g.ReturnProcessorNumber() != MyProcessorNumber) {
          return;
        }
        g.RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kWriteOverwrite);
        const int s0 = g.GetGridStartIndex(0), e0 = g.GetGridEndIndex(0);
        const int s1 = g.GetGridStartIndex(1), e1 = g.GetGridEndIndex(1);
        const int d0 = g.GetGridDimension(0);
        const double le0 = static_cast<double>(g.GetGridLeftEdge(0));
        const double dx = static_cast<double>(g.GetCellWidth(0, 0));
        const double gp[2] = {-0.5 / std::sqrt(3.0), 0.5 / std::sqrt(3.0)};
        for (int j = s1; j <= e1; ++j) {
          for (int i = s0; i <= e0; ++i) {
            double r_a = 0.0, v_a = 0.0, e_a = 0.0;
            for (int q = 0; q < 2; ++q) {
              double r, v, e;
              exact_w(le0 + (static_cast<double>(i - s0) + 0.5 + gp[q]) * dx, t_init, r, v, e);
              r_a += 0.5 * r;
              v_a += 0.5 * v;
              e_a += 0.5 * e;
            }
            const std::size_t idx = static_cast<std::size_t>(j) * d0 + i;
            bf_host(g, 0)[idx] = static_cast<Real>(r_a);
            bf_host(g, 1)[idx] = static_cast<Real>(e_a);
            bf_host(g, 2)[idx] = static_cast<Real>(v_a);
            bf_host(g, 3)[idx] = Real(0.0);
          }
        }
      };

      grid g0, g1, g2;
      HierarchyEntry h0, h1, h2;
      LevelHierarchyEntry l0, l1, l2;
      LevelHierarchyEntry *LevelArray[MAX_DEPTH_OF_HIERARCHY] = {};
      const FLOAT le0[3] = {FLOAT(0.0), FLOAT(0.0), FLOAT(0.0)};
      const FLOAT re0[3] = {FLOAT(1.0), FLOAT(1.0), FLOAT(1.0)};
      const FLOAT le1[3] = {FLOAT(0.25), FLOAT(0.25), FLOAT(0.0)};
      const FLOAT re1[3] = {FLOAT(0.75), FLOAT(0.75), FLOAT(1.0)};
      const FLOAT le2[3] = {FLOAT(0.25), FLOAT(0.25), FLOAT(0.0)};
      const FLOAT re2[3] = {FLOAT(0.5), FLOAT(0.5), FLOAT(1.0)};
      const int n0[3] = {16, 16, 1};
      const int n1[3] = {16, 16, 1};
      const int n2[3] = {16, 16, 1};
      setup_grid_fields(g0, 2, n0, 4, HD_RK, le0, re0, 0, 0, Real(0.4));
      setup_grid_fields(g1, 2, n1, 4, HD_RK, le1, re1, 0, 1, Real(0.4));
      setup_grid_fields(g2, 2, n2, 4, HD_RK, le2, re2, 0, 2, Real(0.4));
      fill_grid(g0, 0.0);
      fill_grid(g1, 0.0);
      fill_grid(g2, 0.0);

      h0.GridData = &g0;
      h0.NextGridThisLevel = nullptr;
      h0.NextGridNextLevel = &h1;
      h0.ParentGrid = nullptr;
      h1.GridData = &g1;
      h1.NextGridThisLevel = nullptr;
      h1.NextGridNextLevel = &h2;
      h1.ParentGrid = &h0;
      h2.GridData = &g2;
      h2.NextGridThisLevel = nullptr;
      h2.NextGridNextLevel = nullptr;
      h2.ParentGrid = &h1;
      l0.GridData = &g0;
      l0.GridHierarchyEntry = &h0;
      l0.NextGridThisLevel = nullptr;
      l1.GridData = &g1;
      l1.GridHierarchyEntry = &h1;
      l1.NextGridThisLevel = nullptr;
      l2.GridData = &g2;
      l2.GridHierarchyEntry = &h2;
      l2.NextGridThisLevel = nullptr;
      LevelArray[0] = &l0;
      LevelArray[1] = &l1;
      LevelArray[2] = &l2;

      SiblingGridList s0[1], s1[1], s2[1];
      s0[0].NumberOfSiblings = 1;
      s0[0].GridList = new grid *[1]{&g0};
      s1[0].NumberOfSiblings = 1;
      s1[0].GridList = new grid *[1]{&g1};
      s2[0].NumberOfSiblings = 1;
      s2[0].GridList = new grid *[1]{&g2};
      SiblingGridList *sib_s[MAX_DEPTH_OF_HIERARCHY] = {};
      sib_s[0] = s0;
      sib_s[1] = s1;
      sib_s[2] = s2;

      ExternalBoundary ext;
      init_periodic_external_boundary(ext, 2, dims, 4, HD_RK);
      int lc[MAX_DEPTH_OF_HIERARCHY] = {};
      int nsub1[1] = {0};
      fluxes **sf1[1] = {nullptr};
      std::vector<int> ord1 = {0};
      Real norm = Real(0.0);
      const Real dt0 = static_cast<Real>(0.45 / (cs * 16.0));
      const Real dt1 = Real(0.5) * dt0;
      g0.SetTime(FLOAT(0.0));
      g0.SetTimeStep(dt0);
      g1.SetTime(FLOAT(0.0));
      g1.SetTimeStep(dt1);

      HierarchyEntry *G0[1] = {&h0};
      HierarchyEntry *G1[1] = {&h1};
      HierarchyEntry *G2[1] = {&h2};
      const int loc0 = (MyProcessorNumber == 0) ? 1 : 0;

      // Advance level 0 using EvolveLevel's exact post-Step-5 sequence.
      CheckTrue(SetBoundaryConditions(G0, 1, s0, 0, &meta, &ext, LevelArray[0]) != FAIL,
                "3-level L0 SetBoundaryConditions(t=0)");
      for (int st = 0; st < 5; ++st) {
        CheckTrue(enzo::level::LevelPipeline::AdvanceLevelRK2Stage(
                      st, G0, ord1, 1, loc0, 0, lc, nsub1, sf1, &meta, &ext, s0, LevelArray[0],
                      LevelArray, sib_s, &norm, dt0, false) != FAIL,
                  "3-level L0 AdvanceLevelRK2Stage");
      }
      g0.SetTimeNextTimestep();
      CheckTrue(SetBoundaryConditions(G0, 1, s0, 0, &meta, &ext, LevelArray[0]) != FAIL,
                "3-level L0 post-Step-5 SetBoundaryConditions");
      if (ho_flag != 0) {
        CheckTrue(enzo::amr::ExchangeLevelDenseOutputSlopes(G0, 1, s0, &meta, 0) != FAIL,
                  "3-level L0 ExchangeLevelDenseOutputSlopes");
      }

      // Advance level 1 (intermediate parent!) using EvolveLevel's post-Step-5 sequence.
      CheckTrue(SetBoundaryConditions(G1, 1, s1, 1, &meta, &ext, LevelArray[1]) != FAIL,
                "3-level L1 SetBoundaryConditions(t=0)");
      for (int st = 0; st < 5; ++st) {
        CheckTrue(enzo::level::LevelPipeline::AdvanceLevelRK2Stage(
                      st, G1, ord1, 1, loc0, 1, lc, nsub1, sf1, &meta, &ext, s1, LevelArray[1],
                      LevelArray, sib_s, &norm, dt0, false) != FAIL,
                  "3-level L1 AdvanceLevelRK2Stage");
      }
      g1.SetTimeNextTimestep();
      CheckTrue(SetBoundaryConditions(G1, 1, s1, 1, &meta, &ext, LevelArray[1]) != FAIL,
                "3-level L1 post-Step-5 SetBoundaryConditions");
      if (ho_flag != 0) {
        CheckTrue(enzo::amr::ExchangeLevelDenseOutputSlopes(G1, 1, s1, &meta, 1) != FAIL,
                  "3-level L1 ExchangeLevelDenseOutputSlopes");
        if (MyProcessorNumber == 0) {
          g1.EnsureDenseOutputSlopesOnHost();
          const int gs0 = g1.GetGridStartIndex(0);
          const int gs1 = g1.GetGridStartIndex(1);
          const int d0 = g1.GetGridDimension(0);
          const Real s0_ghost =
              g1.GetDenseOutputSlope0Host()[static_cast<std::size_t>(gs1) * d0 + (gs0 - 1)];
          CheckTrue(std::fabs(static_cast<double>(s0_ghost)) > 1.0e-9,
                    "3-level L1 outer parent ghost slope is non-stale after post-Step-5 SBC");
        }
      }

      // Prolong level-2 child ghosts at theta = 0.5 abutting level-1's outer coarse-fine edge.
      const FLOAT t_l2 = FLOAT(0.5) * dt1;
      g2.SetTime(t_l2);
      CheckTrue(SetBoundaryConditions(G2, 1, s2, 2, &meta, &ext, LevelArray[2]) != FAIL,
                "3-level L2 SetBoundaryConditions(theta=0.5)");
      double max_err = 0.0;
      if (MyProcessorNumber == 0) {
        g2.RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
        const int gs0 = g2.GetGridStartIndex(0);
        const int gs1 = g2.GetGridStartIndex(1), ge1 = g2.GetGridEndIndex(1);
        const int d0 = g2.GetGridDimension(0);
        const double dx2 = static_cast<double>(g2.GetCellWidth(0, 0));
        const double gp[2] = {-0.5 / std::sqrt(3.0), 0.5 / std::sqrt(3.0)};
        for (int j = gs1; j <= ge1; ++j) {
          double rho_ex = 0.0;
          for (int q = 0; q < 2; ++q) {
            double r, v, e;
            exact_w(static_cast<double>(le2[0]) + (-0.5 + gp[q]) * dx2, static_cast<double>(t_l2),
                    r, v, e);
            rho_ex += 0.5 * r;
          }
          const double got =
              static_cast<double>(bf_host(g2, 0)[static_cast<std::size_t>(j) * d0 + (gs0 - 1)]);
          max_err = std::max(max_err, std::fabs(got - rho_ex));
        }
      }
#ifdef USE_MPI
      MPI_Bcast(&max_err, 1, MPI_DOUBLE, 0, MPI_COMM_WORLD);
#endif
      EvictInactiveLevelOldFields(LevelArray, 1, /*discard_device=*/true, 0u);
      EvictInactiveLevelOldFields(LevelArray, 0, /*discard_device=*/true, 0u);
      delete[] s0[0].GridList;
      delete[] s1[0].GridList;
      delete[] s2[0].GridList;
      return max_err;
    };
    const double e_l2_lin = run_3level_l2_err(0);
    const double e_l2_ho = run_3level_l2_err(1);
    if (sizeof(Real) == 8) {
      CheckTrue(e_l2_ho < 0.5 * e_l2_lin,
                "3-level AMR L2 outer-edge subcycle prolongation beats linear by >2x");
    } else {
      CheckTrue(e_l2_ho <= e_l2_lin && e_l2_ho < 5.0e-5,
                "3-level AMR L2 FP32 outer-edge subcycle prolongation stays accurate");
    }
    if (MyProcessorNumber == ROOT_PROCESSOR) {
      std::printf("  [PASS] 3-level AMR C2 post-Step-5 slopes (lin=%.2e, ho=%.2e, ratio=%.1fx)\n",
                  e_l2_lin, e_l2_ho, e_l2_lin / std::max(e_l2_ho, 1.0e-30));
    }
  }

  // 6b. Comoving Hubble-drag dense-output slope accuracy (both host & GPU ComovingExpansionTerms).
  {
    ensure_cosmo_table();
    auto run_comoving_hubble_err = [&](int ho_flag) -> double {
      TopGridData meta{};
      const int dims[3] = {16, 16, 1};
      init_rk_meta(meta, 2, dims, HD_RK, WENO5, HLLC, 4, 4);
      ComovingCoordinates = 1;
      MaximumRefinementLevel = 1;
      InterpolationMethod = SecondOrderA;
      HighOrderParams.amr_high_order_time_interp = ho_flag;
      FLOAT t0 = FLOAT(0.0);
      CheckTrue(CosmologyComputeTimeFromRedshift(FLOAT(2.0), &t0) != FAIL,
                "Comoving C2 time from z=2");
      FLOAT a0 = FLOAT(1.0), dadt0 = FLOAT(0.0);
      CheckTrue(CosmologyComputeExpansionFactor(t0, &a0, &dadt0) != FAIL, "Comoving C2 a(t0)");

      // Homogeneous Hubble decay: rho=1, v(t) = v0 * (a0/a(t)), e(t) = e0 * (a0/a(t))^2.
      const double v0 = 0.5;
      const double e_int0 = 0.25;
      const double e0 = e_int0 + 0.5 * v0 * v0;
      grid cg, fg;
      HierarchyEntry che, fhe;
      LevelHierarchyEntry clhe, flhe;
      LevelHierarchyEntry *LevelArray[MAX_DEPTH_OF_HIERARCHY] = {};
      const FLOAT le0[3] = {FLOAT(0.0), FLOAT(0.0), FLOAT(0.0)};
      const FLOAT re0[3] = {FLOAT(1.0), FLOAT(1.0), FLOAT(1.0)};
      const FLOAT fle[3] = {FLOAT(0.25), FLOAT(0.25), FLOAT(0.0)};
      const FLOAT fre[3] = {FLOAT(0.75), FLOAT(0.75), FLOAT(1.0)};
      const int nact[3] = {16, 16, 1};
      setup_grid_fields(cg, 2, nact, 4, HD_RK, le0, re0, 0, 0, Real(0.4));
      setup_grid_fields(fg, 2, nact, 4, HD_RK, fle, fre, 0, 1, Real(0.4));
      if (MyProcessorNumber == 0) {
        const int sz = cg.GetGridSize();
        for (int i = 0; i < sz; ++i) {
          bf_host(cg, 0)[i] = Real(1.0);
          bf_host(cg, 1)[i] = static_cast<Real>(e0);
          bf_host(cg, 2)[i] = static_cast<Real>(v0);
          bf_host(cg, 3)[i] = Real(0.0);
        }
      }
      che.GridData = &cg;
      che.NextGridThisLevel = nullptr;
      che.NextGridNextLevel = &fhe;
      che.ParentGrid = nullptr;
      fhe.GridData = &fg;
      fhe.NextGridThisLevel = nullptr;
      fhe.NextGridNextLevel = nullptr;
      fhe.ParentGrid = &che;
      clhe.GridData = &cg;
      clhe.GridHierarchyEntry = &che;
      clhe.NextGridThisLevel = nullptr;
      flhe.GridData = &fg;
      flhe.GridHierarchyEntry = &fhe;
      flhe.NextGridThisLevel = nullptr;
      LevelArray[0] = &clhe;
      LevelArray[1] = &flhe;

      SiblingGridList csib[1], fsib[1];
      csib[0].NumberOfSiblings = 1;
      csib[0].GridList = new grid *[1]{&cg};
      fsib[0].NumberOfSiblings = 1;
      fsib[0].GridList = new grid *[1]{&fg};
      SiblingGridList *sib_s[MAX_DEPTH_OF_HIERARCHY] = {};
      sib_s[0] = csib;
      sib_s[1] = fsib;

      ExternalBoundary ext;
      init_periodic_external_boundary(ext, 2, dims, 4, HD_RK);
      HierarchyEntry *CGrids[1] = {&che};
      HierarchyEntry *FGrids[1] = {&fhe};
      int lc[MAX_DEPTH_OF_HIERARCHY] = {};
      int nsub1[1] = {0};
      fluxes **sf1[1] = {nullptr};
      std::vector<int> ord1 = {0};
      Real norm = Real(0.0);
      const Real dt_c = static_cast<Real>(0.25 * static_cast<double>(a0 / dadt0));
      cg.SetTime(t0);
      cg.SetTimeStep(dt_c);
      const int loc0 = (MyProcessorNumber == 0) ? 1 : 0;

      CheckTrue(SetBoundaryConditions(CGrids, 1, csib, 0, &meta, &ext, LevelArray[0]) != FAIL,
                "Comoving C2 SetBoundaryConditions(t0)");
      for (int st = 0; st < 5; ++st) {
        CheckTrue(enzo::level::LevelPipeline::AdvanceLevelRK2Stage(
                      st, CGrids, ord1, 1, loc0, 0, lc, nsub1, sf1, &meta, &ext, csib,
                      LevelArray[0], LevelArray, sib_s, &norm, dt_c, false) != FAIL,
                  "Comoving C2 AdvanceLevelRK2Stage");
      }
      cg.SetTimeNextTimestep();
      if (enzo::target::gpu_active()) {
        enzo::level::LevelPipeline::ApplyLevelComovingExpansion(CGrids, 1);
      } else if (MyProcessorNumber == 0) {
        CheckTrue(cg.ComovingExpansionTerms() != FAIL, "Comoving C2 ComovingExpansionTerms");
      }
      CheckTrue(SetBoundaryConditions(CGrids, 1, csib, 0, &meta, &ext, LevelArray[0]) != FAIL,
                "Comoving C2 post-Step-5 SetBoundaryConditions");
      if (ho_flag != 0) {
        CheckTrue(enzo::amr::ExchangeLevelDenseOutputSlopes(CGrids, 1, csib, &meta, 0) != FAIL,
                  "Comoving C2 ExchangeLevelDenseOutputSlopes");
      }

      const FLOAT t_mid = t0 + FLOAT(0.5) * dt_c;
      FLOAT a_mid = FLOAT(1.0), dummy = FLOAT(0.0);
      CheckTrue(CosmologyComputeExpansionFactor(t_mid, &a_mid, &dummy) != FAIL,
                "Comoving C2 a(t_mid)");
      const double v_exact = v0 * static_cast<double>(a0 / a_mid);
      const double e_exact = e0 * std::pow(static_cast<double>(a0 / a_mid), 2);
      fg.SetTime(t_mid);
      CheckTrue(SetBoundaryConditions(FGrids, 1, fsib, 1, &meta, &ext, LevelArray[1]) != FAIL,
                "Comoving C2 fine SetBoundaryConditions(t_mid)");

      double err = 0.0;
      if (MyProcessorNumber == 0) {
        fg.RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
        const int gs0 = fg.GetGridStartIndex(0), gs1 = fg.GetGridStartIndex(1);
        const int d0 = fg.GetGridDimension(0);
        const std::size_t idx = static_cast<std::size_t>(gs1) * d0 + (gs0 - 1);
        const double v_err = std::fabs(static_cast<double>(bf_host(fg, 2)[idx]) - v_exact);
        const double e_err = std::fabs(static_cast<double>(bf_host(fg, 1)[idx]) - e_exact);
        err = std::max(v_err, e_err);
      }
#ifdef USE_MPI
      MPI_Bcast(&err, 1, MPI_DOUBLE, 0, MPI_COMM_WORLD);
#endif
      EvictInactiveLevelOldFields(LevelArray, 0, /*discard_device=*/true, 0u);
      delete[] csib[0].GridList;
      delete[] fsib[0].GridList;
      ComovingCoordinates = 0;
      return err;
    };
    const double e_com_lin = run_comoving_hubble_err(0);
    const double e_com_ho = run_comoving_hubble_err(1);
    CheckTrue(e_com_ho < 0.1 * e_com_lin,
              "Comoving Hubble-drag dense slopes reduce temporal error by >10x vs linear");
    if (MyProcessorNumber == ROOT_PROCESSOR) {
      std::printf("  [PASS] Comoving Hubble-drag C2 slopes (lin=%.2e, ho=%.2e, ratio=%.1fx)\n",
                  e_com_lin, e_com_ho, e_com_lin / std::max(e_com_ho, 1.0e-30));
    }
  }

  // 6c. Reflecting external boundary mirroring of dense-output slopes (I1).
  {
    TopGridData meta{};
    const int dims[3] = {16, 8, 1};
    init_rk_meta(meta, 2, dims, HD_RK, WENO5, HLLC, 4, 4);
    meta.LeftFaceBoundaryCondition[0] = reflecting;
    meta.RightFaceBoundaryCondition[0] = reflecting;
    MaximumRefinementLevel = 1;
    HighOrderParams.amr_high_order_time_interp = 1;

    grid g0;
    HierarchyEntry h0;
    LevelHierarchyEntry l0;
    LevelHierarchyEntry *LevelArray[MAX_DEPTH_OF_HIERARCHY] = {};
    const FLOAT le[3] = {FLOAT(0.0), FLOAT(0.0), FLOAT(0.0)};
    const FLOAT re[3] = {FLOAT(1.0), FLOAT(1.0), FLOAT(1.0)};
    setup_grid_fields(g0, 2, dims, 4, HD_RK, le, re, 0, 0, Real(0.4));
    if (MyProcessorNumber == 0) {
      const int s0 = g0.GetGridStartIndex(0), e0 = g0.GetGridEndIndex(0);
      const int s1 = g0.GetGridStartIndex(1), e1 = g0.GetGridEndIndex(1);
      const int d0 = g0.GetGridDimension(0);
      const double dx = 1.0 / 16.0;
      const double gm1 = static_cast<double>(Gamma) - 1.0;
      for (int j = s1; j <= e1; ++j) {
        for (int i = s0; i <= e0; ++i) {
          const double x = (static_cast<double>(i - s0) + 0.5) * dx;
          const double rho = 1.0 + 0.05 * std::cos(kTwoPi * x);
          const double vx = 0.1 * std::sin(kTwoPi * x);
          const double p = 1.0 + 0.05 * std::cos(kTwoPi * x);
          const std::size_t idx = static_cast<std::size_t>(j) * d0 + i;
          bf_host(g0, 0)[idx] = static_cast<Real>(rho);
          bf_host(g0, 1)[idx] = static_cast<Real>(p / (gm1 * rho) + 0.5 * vx * vx);
          bf_host(g0, 2)[idx] = static_cast<Real>(vx);
          bf_host(g0, 3)[idx] = Real(0.0);
        }
      }
    }
    h0.GridData = &g0;
    h0.NextGridThisLevel = nullptr;
    h0.NextGridNextLevel = nullptr;
    h0.ParentGrid = nullptr;
    l0.GridData = &g0;
    l0.GridHierarchyEntry = &h0;
    l0.NextGridThisLevel = nullptr;
    LevelArray[0] = &l0;
    SiblingGridList sib[1];
    sib[0].NumberOfSiblings = 1;
    sib[0].GridList = new grid *[1]{&g0};
    SiblingGridList *sib_s[MAX_DEPTH_OF_HIERARCHY] = {};
    sib_s[0] = sib;

    ExternalBoundary ext;
    ext.Prepare(&g0);
    boundary_type lbc[MAX_DIMENSION] = {reflecting, periodic, periodic};
    boundary_type rbc[MAX_DIMENSION] = {reflecting, periodic, periodic};
    ext.InitializeExternalBoundaryFace(0, lbc[0], rbc[0], nullptr, nullptr);
    ext.InitializeExternalBoundaryFace(1, lbc[1], rbc[1], nullptr, nullptr);
    HierarchyEntry *G0[1] = {&h0};
    int lc[MAX_DEPTH_OF_HIERARCHY] = {};
    int nsub1[1] = {0};
    fluxes **sf1[1] = {nullptr};
    std::vector<int> ord1 = {0};
    Real norm = Real(0.0);
    const Real dt = Real(0.01);
    g0.SetTime(FLOAT(0.0));
    g0.SetTimeStep(dt);
    const int loc0 = (MyProcessorNumber == 0) ? 1 : 0;

    CheckTrue(SetBoundaryConditions(G0, 1, sib, 0, &meta, &ext, LevelArray[0]) != FAIL,
              "Reflecting I1 SetBoundaryConditions(t=0)");
    for (int st = 0; st < 5; ++st) {
      CheckTrue(enzo::level::LevelPipeline::AdvanceLevelRK2Stage(
                    st, G0, ord1, 1, loc0, 0, lc, nsub1, sf1, &meta, &ext, sib, LevelArray[0],
                    LevelArray, sib_s, &norm, dt, false) != FAIL,
                "Reflecting I1 AdvanceLevelRK2Stage");
    }
    g0.SetTimeNextTimestep();
    CheckTrue(SetBoundaryConditions(G0, 1, sib, 0, &meta, &ext, LevelArray[0]) != FAIL,
              "Reflecting I1 post-Step-5 SetBoundaryConditions");
    CheckTrue(enzo::amr::ExchangeLevelDenseOutputSlopes(G0, 1, sib, &meta, 0) != FAIL,
              "Reflecting I1 ExchangeLevelDenseOutputSlopes");

    if (MyProcessorNumber == 0) {
      g0.EnsureDenseOutputSlopesOnHost();
      const Real *sl0 = g0.GetDenseOutputSlope0Host();
      const Real *sl1 = g0.GetDenseOutputSlope1Host();
      const std::size_t ds = static_cast<std::size_t>(g0.GetDenseOutputSlopeStride());
      const int s0 = g0.GetGridStartIndex(0), e0 = g0.GetGridEndIndex(0);
      const int s1 = g0.GetGridStartIndex(1);
      const int d0 = g0.GetGridDimension(0);
      const std::size_t row = static_cast<std::size_t>(s1) * static_cast<std::size_t>(d0);
      // Verify scalar density slope mirrors evenly and normal velocity slope mirrors oddly.
      for (int off = 0; off < 3; ++off) {
        const std::size_t lg = row + static_cast<std::size_t>(s0 - 1 - off);
        const std::size_t li = row + static_cast<std::size_t>(s0 + off);
        const std::size_t rg = row + static_cast<std::size_t>(e0 + 1 + off);
        const std::size_t ri = row + static_cast<std::size_t>(e0 - off);
        CheckNear(static_cast<double>(sl0[lg]), static_cast<double>(sl0[li]), kConsTol,
                  "Reflecting I1 left ghost S0(rho) == +interior");
        CheckNear(static_cast<double>(sl1[rg]), static_cast<double>(sl1[ri]), kConsTol,
                  "Reflecting I1 right ghost S1(rho) == +interior");
        CheckNear(static_cast<double>(sl0[std::size_t(2) * ds + lg]),
                  -static_cast<double>(sl0[std::size_t(2) * ds + li]), kConsTol,
                  "Reflecting I1 left ghost S0(vx) == -interior");
        CheckNear(static_cast<double>(sl1[std::size_t(2) * ds + rg]),
                  -static_cast<double>(sl1[std::size_t(2) * ds + ri]), kConsTol,
                  "Reflecting I1 right ghost S1(vx) == -interior");
      }
      CheckTrue(std::fabs(static_cast<double>(sl0[std::size_t(2) * ds + row + s0])) > 1.0e-6,
                "Reflecting I1 interior vx slope is non-trivial");
    }
    EvictInactiveLevelOldFields(LevelArray, 0, /*discard_device=*/true, 0u);
    delete[] sib[0].GridList;
    if (MyProcessorNumber == ROOT_PROCESSOR) {
      std::printf("  [PASS] Reflecting boundary I1 slope symmetry\n");
    }
  }
}

// =========================================================================
// Test 7: C3 — RK4 self-gravity particle midpoint centering (t^{n+1/2}) &
//         post-step parent (AccelerationField, PotentialField) endpoint (t^{n+1})
// =========================================================================
void test_c3_rk4_gravity_midpoint_and_endpoint() {
  for (int per_stage : {0, 1}) {
    TopGridData meta{};
    const int dims[3] = {16, 16, 16};
    init_rk_meta(meta, 3, dims, HD_RK, WENO5, HLLC, 4, 4);
    SelfGravity = 1;
    GravitationalConstant = Real(4.0 * kPi);
    HighOrderParams.rk4_gravity_per_stage = per_stage;
    HighOrderParams.conservative_grav_energy = 1;
    MaximumRefinementLevel = 1;

    // Match Test 4's 2-grid level-0 decomposition so GreensRegion(2) stays consistent.
    const int ngrids = 2;
    grid cg[2], fg;
    HierarchyEntry che[2], fhe;
    LevelHierarchyEntry clhe[2], flhe;
    HierarchyEntry *CGrids[2] = {&che[0], &che[1]};
    HierarchyEntry *FGrids[1] = {&fhe};
    LevelHierarchyEntry *LevelArray[MAX_DEPTH_OF_HIERARCHY] = {};
    LevelArray[0] = &clhe[0];
    LevelArray[1] = &flhe;

    const double dx = 1.0 / 16.0;
    const double gm1 = static_cast<double>(Gamma) - 1.0;
    // Drive the moving gravitational potential with drifting Lagrangian DM particles (1 per cell)
    // plus uniform low-density hydro gas and 6 stationary massless tracer particles on cg[0],
    // avoiding Eulerian dep_grid_cic upwind phase error so C3 endpoint/midpoint tolerances stay
    // strictly tighter than the 0.065 stale-c_4 bug.
    const int n_dm = 8 * 16 * 16;
    const int n_tracer = 6;
    const double dm_vy = 0.5;
    std::vector<double> dm_y0[2];
    int loc0 = 0;
    for (int g = 0; g < ngrids; ++g) {
      const int proc = (NumberOfProcessors > 1) ? (g % NumberOfProcessors) : 0;
      const FLOAT le[3] = {FLOAT(0.5 * g), FLOAT(0.0), FLOAT(0.0)};
      const FLOAT re[3] = {FLOAT(0.5 * (g + 1)), FLOAT(1.0), FLOAT(1.0)};
      const int nact[3] = {8, 16, 16};
      setup_grid_fields(cg[g], 3, nact, 4, HD_RK, le, re, proc, 0, Real(0.3));
      cg[g].SetGravityParameters(TopGridPeriodic);
      const int ntot_p = n_dm + ((g == 0) ? n_tracer : 0);
      if (proc == MyProcessorNumber) {
        ++loc0;
        const int s0 = cg[g].GetGridStartIndex(0), e0 = cg[g].GetGridEndIndex(0);
        const int s1 = cg[g].GetGridStartIndex(1), e1 = cg[g].GetGridEndIndex(1);
        const int s2 = cg[g].GetGridStartIndex(2), e2 = cg[g].GetGridEndIndex(2);
        const int d0 = cg[g].GetGridDimension(0), d1 = cg[g].GetGridDimension(1);
        const double rho_g = 1.0e-3;
        const double p_g = 0.01;
        const Real et_g = static_cast<Real>(p_g / (gm1 * rho_g));
        for (int k = s2; k <= e2; ++k) {
          for (int j = s1; j <= e1; ++j) {
            for (int i = s0; i <= e0; ++i) {
              const std::size_t idx = (static_cast<std::size_t>(k) * d1 + j) * d0 + i;
              bf_host(cg[g], 0)[idx] = static_cast<Real>(rho_g);
              bf_host(cg[g], 1)[idx] = et_g;
              bf_host(cg[g], 2)[idx] = Real(0.0);
              bf_host(cg[g], 3)[idx] = Real(0.0);
              bf_host(cg[g], 4)[idx] = Real(0.0);
            }
          }
        }
        // Populate 3D cell-centered drifting DM lattice + 6 massless tracer particles on cg[0].
        cg[g].AllocateNewParticles(ntot_p);
        dm_y0[g].resize(static_cast<std::size_t>(n_dm));
        int pid = 0;
        const PINT id_base = (g == 0) ? 1 : (n_dm + n_tracer + 1);
        for (int k = 0; k < 16; ++k) {
          for (int j = 0; j < 16; ++j) {
            const double yc = (static_cast<double>(j) + 0.5) * dx;
            const double mp = 1.0 + 0.2 * std::cos(kTwoPi * yc);
            for (int i = 0; i < 8; ++i) {
              const double xc = static_cast<double>(le[0]) + (static_cast<double>(i) + 0.5) * dx;
              const double zc = (static_cast<double>(k) + 0.5) * dx;
              dm_y0[g][static_cast<std::size_t>(pid)] = yc;
              cg[g].GetParticlePositionHost(0)[pid] = static_cast<FLOAT>(xc);
              cg[g].GetParticlePositionHost(1)[pid] = static_cast<FLOAT>(yc);
              cg[g].GetParticlePositionHost(2)[pid] = static_cast<FLOAT>(zc);
              cg[g].GetParticleVelocityHost(0)[pid] = Real(0.0);
              cg[g].GetParticleVelocityHost(1)[pid] = static_cast<Real>(dm_vy);
              cg[g].GetParticleVelocityHost(2)[pid] = Real(0.0);
              cg[g].GetParticleMassHost()[pid] = static_cast<Real>(mp);
              cg[g].GetParticleNumberHost()[pid] = id_base + static_cast<PINT>(pid);
              cg[g].GetParticleTypeHost()[pid] = PARTICLE_TYPE_DARK_MATTER;
              ++pid;
            }
          }
        }
        if (g == 0) {
          for (int p = 0; p < n_tracer; ++p) {
            const int ti = n_dm + p;
            const FLOAT yp = FLOAT(0.12) + FLOAT(0.14) * static_cast<FLOAT>(p);
            cg[0].GetParticlePositionHost(0)[ti] = FLOAT(0.25);
            cg[0].GetParticlePositionHost(1)[ti] = yp;
            cg[0].GetParticlePositionHost(2)[ti] = FLOAT(0.5);
            cg[0].GetParticleVelocityHost(0)[ti] = Real(0.0);
            cg[0].GetParticleVelocityHost(1)[ti] = Real(0.0);
            cg[0].GetParticleVelocityHost(2)[ti] = Real(0.0);
            cg[0].GetParticleMassHost()[ti] = Real(1.0e-12);
            cg[0].GetParticleNumberHost()[ti] = id_base + static_cast<PINT>(ti);
            cg[0].GetParticleTypeHost()[ti] = PARTICLE_TYPE_DARK_MATTER;
          }
        }
      }
      cg[g].SetNumberOfParticles(ntot_p);
      che[g].GridData = &cg[g];
      che[g].NextGridThisLevel = (g + 1 < ngrids) ? &che[g + 1] : nullptr;
      che[g].NextGridNextLevel = nullptr;
      che[g].ParentGrid = nullptr;
      clhe[g].GridData = &cg[g];
      clhe[g].GridHierarchyEntry = &che[g];
      clhe[g].NextGridThisLevel = (g + 1 < ngrids) ? &clhe[g + 1] : nullptr;
    }

    const FLOAT fle[3] = {FLOAT(0.0), FLOAT(0.25), FLOAT(0.25)};
    const FLOAT fre[3] = {FLOAT(0.25), FLOAT(0.75), FLOAT(0.75)};
    const int n1[3] = {8, 16, 16};
    setup_grid_fields(fg, 3, n1, 4, HD_RK, fle, fre, 0, 1, Real(0.3));
    fg.SetGravityParameters(SubGridIsolated);
    fhe.GridData = &fg;
    fhe.NextGridThisLevel = nullptr;
    fhe.NextGridNextLevel = nullptr;
    fhe.ParentGrid = &che[0];
    // Keep che[0].NextGridNextLevel = nullptr during level-0 gravity solves so un-evolved
    // child fg does not carve a static rho=0 hole in level-0 PrepareDensityField.
    che[0].NextGridNextLevel = nullptr;
    flhe.GridData = &fg;
    flhe.GridHierarchyEntry = &fhe;
    flhe.NextGridThisLevel = nullptr;

    SiblingGridList csib[2], fsib[1];
    for (int g = 0; g < ngrids; ++g) {
      csib[g].NumberOfSiblings = 2;
      csib[g].GridList = new grid *[2]{&cg[0], &cg[1]};
    }
    fsib[0].NumberOfSiblings = 1;
    fsib[0].GridList = new grid *[1]{&fg};
    SiblingGridList *sib_s[MAX_DEPTH_OF_HIERARCHY] = {};
    sib_s[0] = csib;
    sib_s[1] = fsib;

    ExternalBoundary ext;
    init_periodic_external_boundary(ext, 3, dims, 4, HD_RK);
    int lc[MAX_DEPTH_OF_HIERARCHY] = {};
    int nsub2[2] = {0, 0};
    fluxes **sf2[2] = {nullptr, nullptr};
    std::vector<int> ord2 = {0, 1};
    Real norm = Real(0.0);
    const Real dt = Real(0.004);
    for (int g = 0; g < ngrids; ++g) {
      cg[g].SetTime(FLOAT(0.0));
      cg[g].SetTimeStep(dt);
    }
    fg.SetTime(FLOAT(0.5) * dt);
    fg.SetTimeStep(Real(0.5) * dt);

    CheckTrue(SetBoundaryConditions(CGrids, ngrids, csib, 0, &meta, &ext, LevelArray[0]) != FAIL,
              "C3 SetBoundaryConditions(t=0)");
    CheckTrue(PrepareDensityField(LevelArray, 0, &meta, FLOAT(0.0), sib_s) != FAIL,
              "C3 PrepareDensityField(When=0)");
    enzo::level::LevelPipeline::ComputeLevelGravity(CGrids, ord2, ngrids, loc0, 0, &meta, &norm, dt,
                                                    lc);
    CheckTrue(
        SetAccelerationBoundary(CGrids, ngrids, csib, 0, &meta, &ext, LevelArray[0], 0) != FAIL,
        "C3 SetAccelerationBoundary(t=0)");

    // Record t^n tracer particle & baryon y-acceleration on cg[0] before stage 0.
    std::vector<double> pacc_t0(static_cast<std::size_t>(n_tracer), 0.0);
    std::vector<double> gacc_t0;
    if (MyProcessorNumber == 0) {
      cg[0].RequireOnHost(enzo::target::kParticleAccel | enzo::target::kAccel,
                          enzo::target::AccessMode::kReadOnly);
      for (int p = 0; p < n_tracer; ++p) {
        pacc_t0[static_cast<std::size_t>(p)] =
            static_cast<double>(cg[0].GetParticleAccelerationHost(1)[n_dm + p]);
      }
      gacc_t0.resize(static_cast<std::size_t>(cg[0].GetGridSize()));
      for (int i = 0; i < cg[0].GetGridSize(); ++i) {
        gacc_t0[static_cast<std::size_t>(i)] =
            static_cast<double>(cg[0].GetAccelerationFieldHost(1)[i]);
      }
    }

    // Capture stage-1 gravity in per_stage=0 to verify exact post-stage-4 restoration/midpoint.
    std::vector<double> pacc_st1(static_cast<std::size_t>(n_tracer), 0.0);
    std::vector<double> gacc_st1;
    for (int st = 0; st < 5; ++st) {
      CheckTrue(enzo::level::LevelPipeline::AdvanceLevelRK2Stage(
                    st, CGrids, ord2, ngrids, loc0, 0, lc, nsub2, sf2, &meta, &ext, csib,
                    LevelArray[0], LevelArray, sib_s, &norm, dt, false) != FAIL,
                "C3 AdvanceLevelRK2Stage");
      if (per_stage == 0 && st == 1 && MyProcessorNumber == 0) {
        cg[0].RequireOnHost(enzo::target::kParticleAccel | enzo::target::kAccel,
                            enzo::target::AccessMode::kReadOnly);
        for (int p = 0; p < n_tracer; ++p) {
          pacc_st1[static_cast<std::size_t>(p)] =
              static_cast<double>(cg[0].GetParticleAccelerationHost(1)[n_dm + p]);
        }
        gacc_st1.resize(static_cast<std::size_t>(cg[0].GetGridSize()));
        for (int i = 0; i < cg[0].GetGridSize(); ++i) {
          gacc_st1[static_cast<std::size_t>(i)] =
              static_cast<double>(cg[0].GetAccelerationFieldHost(1)[i]);
        }
      }
    }

    // Record post-stage-4 tracer ParticleAcceleration & parent AccelerationField on cg[0].
    std::vector<double> pacc_post(static_cast<std::size_t>(n_tracer), 0.0);
    std::vector<double> gacc_post;
    if (MyProcessorNumber == 0) {
      cg[0].RequireOnHost(enzo::target::kParticleAccel | enzo::target::kAccel,
                          enzo::target::AccessMode::kReadOnly);
      for (int p = 0; p < n_tracer; ++p) {
        pacc_post[static_cast<std::size_t>(p)] =
            static_cast<double>(cg[0].GetParticleAccelerationHost(1)[n_dm + p]);
      }
      gacc_post.resize(static_cast<std::size_t>(cg[0].GetGridSize()));
      for (int i = 0; i < cg[0].GetGridSize(); ++i) {
        gacc_post[static_cast<std::size_t>(i)] =
            static_cast<double>(cg[0].GetAccelerationFieldHost(1)[i]);
      }
    }

    // Advance parent Time to t^{n+1} and prolong child acceleration boundary at t_child = 0.5*dt.
    for (int g = 0; g < ngrids; ++g) {
      cg[g].SetTimeNextTimestep();
    }
    CheckTrue(SetAccelerationBoundary(FGrids, 1, fsib, 1, &meta, &ext, LevelArray[1], 0) != FAIL,
              "C3 child SetAccelerationBoundary(t=0.5*dt)");
    double child_ay_mid = 0.0;
    if (MyProcessorNumber == 0) {
      fg.RequireOnHost(enzo::target::kAccel, enzo::target::AccessMode::kReadOnly);
      const int s0 = fg.GetGridStartIndex(0), s1 = fg.GetGridStartIndex(1),
                s2 = fg.GetGridStartIndex(2);
      const int d0 = fg.GetGridDimension(0), d1 = fg.GetGridDimension(1);
      child_ay_mid = static_cast<double>(
          fg.GetAccelerationFieldHost(1)[(static_cast<std::size_t>(s2) * d1 + s1) * d0 + (s0 - 1)]);
    }

    // Helper: shift massive DM particle y-positions to exact t_eval and solve reference gravity.
    auto solve_exact_dm_gravity = [&](double t_eval) {
      for (int g = 0; g < ngrids; ++g) {
        if (cg[g].ReturnProcessorNumber() == MyProcessorNumber) {
          cg[g].RequireOnHost(enzo::target::kParticles, enzo::target::AccessMode::kReadWrite);
          FLOAT *py = cg[g].GetParticlePositionHost(1);
          for (int pid = 0; pid < n_dm; ++pid) {
            double y_new = dm_y0[g][static_cast<std::size_t>(pid)] + dm_vy * t_eval;
            y_new -= std::floor(y_new);
            py[pid] = static_cast<FLOAT>(y_new);
          }
        }
      }
      CheckTrue(SetBoundaryConditions(CGrids, ngrids, csib, 0, &meta, &ext, LevelArray[0]) != FAIL,
                "C3 ref SetBoundaryConditions");
      CheckTrue(PrepareDensityField(LevelArray, 0, &meta, FLOAT(0.0), sib_s) != FAIL,
                "C3 ref PrepareDensityField(When=0)");
      enzo::level::LevelPipeline::ComputeLevelGravity(CGrids, ord2, ngrids, loc0, 0, &meta, &norm,
                                                      dt, lc);
      CheckTrue(
          SetAccelerationBoundary(CGrids, ngrids, csib, 0, &meta, &ext, LevelArray[0], 1) != FAIL,
          "C3 ref SetAccelerationBoundary");
    };

    // Reference 1: exact t^{n+1/2} gravity (for tracer midpoint & child prolongation check).
    solve_exact_dm_gravity(0.5 * static_cast<double>(dt));
    std::vector<double> pacc_true_mid(static_cast<std::size_t>(n_tracer), 0.0);
    if (MyProcessorNumber == 0) {
      cg[0].RequireOnHost(enzo::target::kParticleAccel, enzo::target::AccessMode::kReadOnly);
      for (int p = 0; p < n_tracer; ++p) {
        pacc_true_mid[static_cast<std::size_t>(p)] =
            static_cast<double>(cg[0].GetParticleAccelerationHost(1)[n_dm + p]);
      }
    }
    // Prolong exact t^{n+1/2} parent AccelerationField onto fg (fg.Time == cg.Time => theta=1).
    for (int g = 0; g < ngrids; ++g) {
      cg[g].SetTime(FLOAT(0.5) * dt);
    }
    CheckTrue(SetAccelerationBoundary(FGrids, 1, fsib, 1, &meta, &ext, LevelArray[1], 0) != FAIL,
              "C3 ref child SetAccelerationBoundary(exact t^{n+1/2})");
    double child_ay_true_mid = 0.0;
    if (MyProcessorNumber == 0) {
      fg.RequireOnHost(enzo::target::kAccel, enzo::target::AccessMode::kReadOnly);
      const int s0 = fg.GetGridStartIndex(0), s1 = fg.GetGridStartIndex(1),
                s2 = fg.GetGridStartIndex(2);
      const int d0 = fg.GetGridDimension(0), d1 = fg.GetGridDimension(1);
      child_ay_true_mid = static_cast<double>(
          fg.GetAccelerationFieldHost(1)[(static_cast<std::size_t>(s2) * d1 + s1) * d0 + (s0 - 1)]);
    }

    // Reference 2: exact t^{n+1} gravity (for parent AccelerationField endpoint check).
    for (int g = 0; g < ngrids; ++g) {
      cg[g].SetTime(static_cast<FLOAT>(dt));
    }
    solve_exact_dm_gravity(static_cast<double>(dt));

    if (MyProcessorNumber == 0) {
      cg[0].RequireOnHost(enzo::target::kParticleAccel | enzo::target::kAccel,
                          enzo::target::AccessMode::kReadOnly);
      const double exact_tol = (sizeof(Real) == 4) ? 1.0e-4 : 1.0e-11;
      const double c1 = static_cast<double>(enzo::rk::rk_stage_weights(4, 1).when);
      double max_p_mid_err = 0.0;
      double max_p_end_diff = 0.0;
      for (int p = 0; p < n_tracer; ++p) {
        const std::size_t pu = static_cast<std::size_t>(p);
        const double a0 = pacc_t0[pu];
        const double a1 = static_cast<double>(cg[0].GetParticleAccelerationHost(1)[n_dm + p]);
        max_p_mid_err = std::max(max_p_mid_err, std::fabs(pacc_post[pu] - pacc_true_mid[pu]));
        max_p_end_diff = std::max(max_p_end_diff, std::fabs(a1 - pacc_true_mid[pu]));
        if (per_stage == 0) {
          const double a_mid_exact = 0.5 * (a0 + pacc_st1[pu]);
          CheckNear(pacc_post[pu], a_mid_exact, exact_tol,
                    "C3 per_stage=0 ParticleAcceleration == exact 0.5*(F^n + F^pred)");
        }
      }
      // Strictly tight midpoint check (< 2% of half-step shift vs ~100% un-centered bug).
      CheckTrue(max_p_end_diff > 1.0e-4, "C3 moving gravity wave has non-trivial temporal change");
      CheckTrue(max_p_mid_err < 0.02 * max_p_end_diff,
                "C3 ParticleAcceleration after stage 4 is centered at t^{n+1/2}");

      // Verify post-stage-4 parent AccelerationField is at t^{n+1} (NOT left at c_4 = 0.93501).
      const int s0 = cg[0].GetGridStartIndex(0);
      const int s1 = cg[0].GetGridStartIndex(1), e1 = cg[0].GetGridEndIndex(1);
      const int s2 = cg[0].GetGridStartIndex(2);
      const int d0 = cg[0].GetGridDimension(0), d1 = cg[0].GetGridDimension(1);
      double max_g_end_err = 0.0;
      double max_g_delta = 0.0;
      for (int j = s1; j <= e1; ++j) {
        const std::size_t idx = (static_cast<std::size_t>(s2) * d1 + j) * d0 + s0;
        const double g0_v = gacc_t0[idx];
        const double g1_v = static_cast<double>(cg[0].GetAccelerationFieldHost(1)[idx]);
        max_g_end_err = std::max(max_g_end_err, std::fabs(gacc_post[idx] - g1_v));
        max_g_delta = std::max(max_g_delta, std::fabs(g1_v - g0_v));
        if (per_stage == 0) {
          // Stage-1 AccelerationField holds (1 - c_1)*F^n + c_1*F^pred; recover exact F^pred.
          const double g_pred = (gacc_st1[idx] - (1.0 - c1) * g0_v) / c1;
          CheckNear(gacc_post[idx], g_pred, exact_tol,
                    "C3 per_stage=0 parent AccelerationField restored to exact F^pred (not c_4)");
        }
      }
      // Strictly tighter (>3x to >6x) than the stale c_4 = 0.93501 bug (0.065 * dG).
      const double g_tol = (per_stage == 0) ? 0.02 : 0.01;
      CheckTrue(max_g_end_err < g_tol * max_g_delta,
                "C3 parent AccelerationField after stage 4 is at t^{n+1} (not c_4)");
      // Strictly tighter than the stale c_4 child prolongation error (0.5 * 0.065 = 0.0325 * dG).
      const double child_err = std::fabs(child_ay_mid - child_ay_true_mid);
      CheckTrue(child_err < 0.02 * max_g_delta,
                "C3 child SetAccelerationBoundary matches exact t^{n+1/2} reference");
      if (MyProcessorNumber == ROOT_PROCESSOR) {
        std::printf(
            "  [PASS] test_c3_rk4_gravity (per_stage=%d, p_mid_err/shift=%.4f, "
            "g_end_err/dG=%.4f, child_err/dG=%.4f)\n",
            per_stage, max_p_mid_err / std::max(max_p_end_diff, 1.0e-30),
            max_g_end_err / std::max(max_g_delta, 1.0e-30),
            child_err / std::max(max_g_delta, 1.0e-30));
      }
    }
    delete[] csib[0].GridList;
    delete[] csib[1].GridList;
    delete[] fsib[0].GridList;
  }
}

// =========================================================================
// Test 8: C4 — RK-UCT MHD_Li (CT_FourthOrder) AMR subcycle dense-output
//         prolongation (staggered + cell-centered, 1-rank & 2-rank MPI)
// =========================================================================
void test_c4_mhd_ct_amr_subcycle_mpi() {
  auto run_ct_amr = [&](int ho_flag, double &divb_child_out, double &baryon_err_out) -> double {
    TopGridData meta{};
    const int nc = 12;
    const int dims[3] = {nc, nc, nc};
    init_rk_meta(meta, 3, dims, MHD_Li, WENO5, HLLD, 4, 4);
    MHD_CT_Method = CT_FourthOrder;
    MaximumRefinementLevel = 1;
    InterpolationMethod = SecondOrderA;
    HighOrderParams.amr_high_order_time_interp = ho_flag;

    // 3D oblique circularly polarized Alfven wave in the x-y plane (kx = ky = 2*pi, kz = 0).
    const double rho0 = 1.0, p0 = 0.1, b_par = 1.0;
    const double b_perp = (sizeof(Real) == 4) ? 0.1 : 0.05;
    const double angle = std::atan(1.0);  // 45 degrees (kx = ky = 2*pi)
    const double ca = std::cos(angle), sa = std::sin(angle);
    const double k_mag = kTwoPi * std::sqrt(2.0);
    const double v_a = b_par / std::sqrt(rho0);
    const double omega = k_mag * v_a;
    const double gm1 = static_cast<double>(Gamma) - 1.0;

    auto eval_alfven = [&](double x, double y, double t, double &vx, double &vy, double &vz,
                           double &bx, double &by, double &bz, double &et) {
      const double phase = kTwoPi * (x + y) - omega * t;
      const double bp = b_perp * std::sin(phase);
      const double bz_v = b_perp * std::cos(phase);
      // For right-going Alfven wave (phase = k.x - omega*t), dv = -dB / sqrt(rho).
      const double v_perp = -bp / std::sqrt(rho0);
      vz = -bz_v / std::sqrt(rho0);
      vx = -v_perp * sa;
      vy = v_perp * ca;
      bx = b_par * ca - bp * sa;
      by = b_par * sa + bp * ca;
      bz = bz_v;
      et = p0 / (gm1 * rho0) + 0.5 * (vx * vx + vy * vy + vz * vz) +
           0.5 * (bx * bx + by * by + bz * bz) / rho0;
    };

    // Split coarse level into 2 grids across ranks 0 & 1; put child on rank 0 with parent on rank 1
    // (cg[1]) so -np 2 directly exercises cross-rank owner pre-blending in CommunicationSendRegion.
    grid cg[2], fg;
    HierarchyEntry che[2], fhe;
    LevelHierarchyEntry clhe[2], flhe;
    HierarchyEntry *CGrids[2] = {&che[0], &che[1]};
    HierarchyEntry *FGrids[1] = {&fhe};
    LevelHierarchyEntry *LevelArray[MAX_DEPTH_OF_HIERARCHY] = {};
    LevelArray[0] = &clhe[0];
    LevelArray[1] = &flhe;

    auto init_ct_coarse = [&](double t_eval) {
      const double dx = 1.0 / static_cast<double>(nc);
      const double gp[2] = {-0.5 / std::sqrt(3.0), 0.5 / std::sqrt(3.0)};
      for (int g = 0; g < 2; ++g) {
        if (cg[g].ReturnProcessorNumber() != MyProcessorNumber) {
          continue;
        }
        cg[g].RequireOnHost(enzo::target::kBaryons | enzo::target::kMhdCt,
                            enzo::target::AccessMode::kWriteOverwrite);
        const int s0 = cg[g].GetGridStartIndex(0), e0 = cg[g].GetGridEndIndex(0);
        const int s1 = cg[g].GetGridStartIndex(1), e1 = cg[g].GetGridEndIndex(1);
        const int s2 = cg[g].GetGridStartIndex(2), e2 = cg[g].GetGridEndIndex(2);
        const int d0 = cg[g].GetGridDimension(0), d1 = cg[g].GetGridDimension(1);
        const double le0 = static_cast<double>(cg[g].GetGridLeftEdge(0));
        const double le1 = static_cast<double>(cg[g].GetGridLeftEdge(1));
        for (int k = s2; k <= e2; ++k) {
          for (int j = s1; j <= e1; ++j) {
            for (int i = s0; i <= e0; ++i) {
              double vx_a = 0.0, vy_a = 0.0, vz_a = 0.0;
              double bx_a = 0.0, by_a = 0.0, bz_a = 0.0, et_a = 0.0;
              for (int qy = 0; qy < 2; ++qy) {
                for (int qx = 0; qx < 2; ++qx) {
                  const double x = le0 + (static_cast<double>(i - s0) + 0.5 + gp[qx]) * dx;
                  const double y = le1 + (static_cast<double>(j - s1) + 0.5 + gp[qy]) * dx;
                  double vx, vy, vz, bx, by, bz, et;
                  eval_alfven(x, y, t_eval, vx, vy, vz, bx, by, bz, et);
                  vx_a += 0.25 * vx;
                  vy_a += 0.25 * vy;
                  vz_a += 0.25 * vz;
                  bx_a += 0.25 * bx;
                  by_a += 0.25 * by;
                  bz_a += 0.25 * bz;
                  et_a += 0.25 * et;
                }
              }
              const std::size_t idx = (static_cast<std::size_t>(k) * d1 + j) * d0 + i;
              bf_host(cg[g], 0)[idx] = static_cast<Real>(rho0);
              bf_host(cg[g], 1)[idx] = static_cast<Real>(et_a);
              bf_host(cg[g], 2)[idx] = static_cast<Real>(vx_a);
              bf_host(cg[g], 3)[idx] = static_cast<Real>(vy_a);
              bf_host(cg[g], 4)[idx] = static_cast<Real>(vz_a);
              bf_host(cg[g], 5)[idx] = static_cast<Real>(bx_a);
              bf_host(cg[g], 6)[idx] = static_cast<Real>(by_a);
              bf_host(cg[g], 7)[idx] = static_cast<Real>(bz_a);
            }
          }
        }
        // Initialize staggered faces via exact vector potential Az so discrete div(B) == 0.
        auto az_pot = [&](double x, double y) -> double {
          const double phase = kTwoPi * (x + y) - omega * t_eval;
          return b_par * (ca * y - sa * x) + (b_perp / k_mag) * std::cos(phase);
        };
        Real *bx_f = cg[g].GetMagneticFieldHost(0);
        Real *by_f = cg[g].GetMagneticFieldHost(1);
        Real *bz_f = cg[g].GetMagneticFieldHost(2);
        const int bxd0 = cg[g].GetMagneticDim(0, 0), bxd1 = cg[g].GetMagneticDim(0, 1);
        const int byd0 = cg[g].GetMagneticDim(1, 0), byd1 = cg[g].GetMagneticDim(1, 1);
        const int bzd0 = cg[g].GetMagneticDim(2, 0), bzd1 = cg[g].GetMagneticDim(2, 1);
        for (int k = s2; k <= e2; ++k) {
          for (int j = s1; j <= e1; ++j) {
            const double y0 = le1 + static_cast<double>(j - s1) * dx;
            const double y1 = y0 + dx;
            for (int i = s0; i <= e0 + 1; ++i) {
              const double xf = le0 + static_cast<double>(i - s0) * dx;
              bx_f[(static_cast<std::size_t>(k) * bxd1 + j) * bxd0 + i] =
                  static_cast<Real>((az_pot(xf, y1) - az_pot(xf, y0)) / dx);
            }
          }
          for (int j = s1; j <= e1 + 1; ++j) {
            const double yf = le1 + static_cast<double>(j - s1) * dx;
            for (int i = s0; i <= e0; ++i) {
              const double x0 = le0 + static_cast<double>(i - s0) * dx;
              const double x1 = x0 + dx;
              by_f[(static_cast<std::size_t>(k) * byd1 + j) * byd0 + i] =
                  static_cast<Real>(-(az_pot(x1, yf) - az_pot(x0, yf)) / dx);
            }
          }
        }
        for (int k = s2; k <= e2 + 1; ++k) {
          for (int j = s1; j <= e1; ++j) {
            for (int i = s0; i <= e0; ++i) {
              double bz_a = 0.0;
              for (int qy = 0; qy < 2; ++qy) {
                for (int qx = 0; qx < 2; ++qx) {
                  const double x = le0 + (static_cast<double>(i - s0) + 0.5 + gp[qx]) * dx;
                  const double y = le1 + (static_cast<double>(j - s1) + 0.5 + gp[qy]) * dx;
                  bz_a += 0.25 * b_perp * std::cos(kTwoPi * (x + y) - omega * t_eval);
                }
              }
              bz_f[(static_cast<std::size_t>(k) * bzd1 + j) * bzd0 + i] = static_cast<Real>(bz_a);
            }
          }
        }
      }
    };

    int local_c = 0;
    for (int g = 0; g < 2; ++g) {
      const int proc = (NumberOfProcessors > 1) ? (g % NumberOfProcessors) : 0;
      const FLOAT le[3] = {FLOAT(0.5 * g), FLOAT(0.0), FLOAT(0.0)};
      const FLOAT re[3] = {FLOAT(0.5 * (g + 1)), FLOAT(1.0), FLOAT(1.0)};
      const int nact[3] = {nc / 2, nc, nc};
      setup_grid_fields(cg[g], 3, nact, 4, MHD_Li, le, re, proc, 0, Real(0.4));
      if (proc == MyProcessorNumber) {
        ++local_c;
      }
      che[g].GridData = &cg[g];
      che[g].NextGridThisLevel = (g == 0) ? &che[1] : nullptr;
      che[g].NextGridNextLevel = nullptr;
      che[g].ParentGrid = nullptr;
      clhe[g].GridData = &cg[g];
      clhe[g].GridHierarchyEntry = &che[g];
      clhe[g].NextGridThisLevel = (g == 0) ? &clhe[1] : nullptr;
    }
    init_ct_coarse(0.0);

    const FLOAT fle[3] = {FLOAT(0.5), FLOAT(0.25), FLOAT(0.25)};
    const FLOAT fre[3] = {FLOAT(0.75), FLOAT(0.5), FLOAT(0.5)};
    const int fnact[3] = {nc / 2, nc / 2, nc / 2};
    setup_grid_fields(fg, 3, fnact, 4, MHD_Li, fle, fre, /*proc=*/0, /*level=*/1, Real(0.4));
    fhe.GridData = &fg;
    fhe.ParentGrid = &che[1];
    fhe.NextGridThisLevel = nullptr;
    fhe.NextGridNextLevel = nullptr;
    che[1].NextGridNextLevel = &fhe;
    flhe.GridData = &fg;
    flhe.GridHierarchyEntry = &fhe;
    flhe.NextGridThisLevel = nullptr;

    SiblingGridList csib[2], fsib[1];
    for (int g = 0; g < 2; ++g) {
      csib[g].NumberOfSiblings = 2;
      csib[g].GridList = new grid *[2]{&cg[0], &cg[1]};
    }
    fsib[0].NumberOfSiblings = 1;
    fsib[0].GridList = new grid *[1]{&fg};
    SiblingGridList *sib_s[MAX_DEPTH_OF_HIERARCHY] = {};
    sib_s[0] = csib;
    sib_s[1] = fsib;

    ExternalBoundary ext;
    init_periodic_external_boundary(ext, 3, dims, 4, MHD_Li);
    int lc[MAX_DEPTH_OF_HIERARCHY] = {};
    int nsub2[2] = {0, 0};
    fluxes **sf2[2] = {nullptr, nullptr};
    std::vector<int> ord2 = {0, 1};
    Real norm = Real(0.0);
    const Real dt_c = static_cast<Real>(0.35 / (v_a * static_cast<double>(nc)));
    for (int g = 0; g < 2; ++g) {
      cg[g].SetTime(FLOAT(0.0));
      cg[g].SetTimeStep(dt_c);
    }

    CheckTrue(SetBoundaryConditions(CGrids, 2, csib, 0, &meta, &ext, LevelArray[0]) != FAIL,
              "C4 MHD-CT coarse SetBoundaryConditions(t=0)");
    for (int st = 0; st < 5; ++st) {
      CheckTrue(enzo::level::LevelPipeline::AdvanceLevelRK2Stage(
                    st, CGrids, ord2, 2, local_c, 0, lc, nsub2, sf2, &meta, &ext, csib,
                    LevelArray[0], LevelArray, sib_s, &norm, dt_c, false) != FAIL,
                "C4 MHD-CT coarse AdvanceLevelRK2Stage");
    }
    for (int g = 0; g < 2; ++g) {
      cg[g].SetTimeNextTimestep();
    }
    CheckTrue(SetBoundaryConditions(CGrids, 2, csib, 0, &meta, &ext, LevelArray[0]) != FAIL,
              "C4 MHD-CT coarse post-Step-5 SetBoundaryConditions");
    if (ho_flag != 0) {
      CheckTrue(enzo::amr::ExchangeLevelDenseOutputSlopes(CGrids, 2, csib, &meta, 0) != FAIL,
                "C4 MHD-CT coarse ExchangeLevelDenseOutputSlopes");
    }

    const FLOAT t_mid = FLOAT(0.5) * dt_c;
    fg.SetTime(t_mid);
    CheckTrue(SetBoundaryConditions(FGrids, 1, fsib, 1, &meta, &ext, LevelArray[1]) != FAIL,
              "C4 MHD-CT fine SetBoundaryConditions(theta=0.5)");

    // Snapshot prolonged child staggered Bx/By/Bz and cell-centered Bfield1, and measure |div(B)|.
    std::vector<Real> got_bx_f, got_by_f, got_bz_f, got_b1_c;
    double divb_ghost = 0.0;
    if (MyProcessorNumber == 0) {
      fg.RequireOnHost(enzo::target::kBaryons | enzo::target::kMhdCt,
                       enzo::target::AccessMode::kReadOnly);
      got_bx_f.assign(fg.GetMagneticFieldHost(0),
                      fg.GetMagneticFieldHost(0) + fg.GetMagneticSize(0));
      got_by_f.assign(fg.GetMagneticFieldHost(1),
                      fg.GetMagneticFieldHost(1) + fg.GetMagneticSize(1));
      got_bz_f.assign(fg.GetMagneticFieldHost(2),
                      fg.GetMagneticFieldHost(2) + fg.GetMagneticSize(2));
      got_b1_c.assign(bf_host(fg, 5), bf_host(fg, 5) + fg.GetGridSize());
      const int s0 = fg.GetGridStartIndex(0);
      const int s1 = fg.GetGridStartIndex(1), e1 = fg.GetGridEndIndex(1);
      const int s2 = fg.GetGridStartIndex(2), e2 = fg.GetGridEndIndex(2);
      const int bxd0 = fg.GetMagneticDim(0, 0), bxd1 = fg.GetMagneticDim(0, 1);
      const int byd0 = fg.GetMagneticDim(1, 0), byd1 = fg.GetMagneticDim(1, 1);
      const int bzd0 = fg.GetMagneticDim(2, 0), bzd1 = fg.GetMagneticDim(2, 1);
      const double inv_dx = 1.0 / static_cast<double>(fg.GetCellWidth(0, 0));
      const double inv_dy = 1.0 / static_cast<double>(fg.GetCellWidth(1, 0));
      const double inv_dz = 1.0 / static_cast<double>(fg.GetCellWidth(2, 0));
      for (int k = s2; k <= e2; ++k) {
        for (int j = s1; j <= e1; ++j) {
          // Check ghost cells [s0-3, s0-2] whose surrounding faces all belong to the prolonged
          // ghost shell (excluding the uninitialized active child face at i = s0).
          for (int i = s0 - 3; i <= s0 - 2; ++i) {
            const double div =
                (static_cast<double>(
                     got_bx_f[(static_cast<std::size_t>(k) * bxd1 + j) * bxd0 + (i + 1)]) -
                 static_cast<double>(
                     got_bx_f[(static_cast<std::size_t>(k) * bxd1 + j) * bxd0 + i])) *
                    inv_dx +
                (static_cast<double>(
                     got_by_f[(static_cast<std::size_t>(k) * byd1 + (j + 1)) * byd0 + i]) -
                 static_cast<double>(
                     got_by_f[(static_cast<std::size_t>(k) * byd1 + j) * byd0 + i])) *
                    inv_dy +
                (static_cast<double>(
                     got_bz_f[(static_cast<std::size_t>(k + 1) * bzd1 + j) * bzd0 + i]) -
                 static_cast<double>(
                     got_bz_f[(static_cast<std::size_t>(k) * bzd1 + j) * bzd0 + i])) *
                    inv_dz;
            divb_ghost = std::max(divb_ghost, std::fabs(div));
          }
        }
      }
    }

    // Compute exact spatial prolongation reference at t_mid (same_time = true).
    init_ct_coarse(static_cast<double>(t_mid));
    for (int g = 0; g < 2; ++g) {
      cg[g].SetTime(t_mid);
    }
    CheckTrue(SetBoundaryConditions(CGrids, 2, csib, 0, &meta, &ext, LevelArray[0]) != FAIL,
              "C4 MHD-CT exact-ref coarse SetBoundaryConditions");
    CheckTrue(SetBoundaryConditions(FGrids, 1, fsib, 1, &meta, &ext, LevelArray[1]) != FAIL,
              "C4 MHD-CT exact-ref fine SetBoundaryConditions");

    double mag_err = 0.0;
    double cell_err = 0.0;
    if (MyProcessorNumber == 0) {
      fg.RequireOnHost(enzo::target::kBaryons | enzo::target::kMhdCt,
                       enzo::target::AccessMode::kReadOnly);
      const int s0 = fg.GetGridStartIndex(0);
      const int s1 = fg.GetGridStartIndex(1), e1 = fg.GetGridEndIndex(1);
      const int s2 = fg.GetGridStartIndex(2), e2 = fg.GetGridEndIndex(2);
      const int d0 = fg.GetGridDimension(0), d1 = fg.GetGridDimension(1);
      const int bxd0 = fg.GetMagneticDim(0, 0), bxd1 = fg.GetMagneticDim(0, 1);
      const int byd0 = fg.GetMagneticDim(1, 0), byd1 = fg.GetMagneticDim(1, 1);
      const Real *ref_bx = fg.GetMagneticFieldHost(0);
      const Real *ref_by = fg.GetMagneticFieldHost(1);
      const Real *ref_b1 = bf_host(fg, 5);
      for (int k = s2; k <= e2; ++k) {
        for (int j = s1; j <= e1; ++j) {
          const std::size_t bx_idx = (static_cast<std::size_t>(k) * bxd1 + j) * bxd0 + (s0 - 1);
          const std::size_t by_idx = (static_cast<std::size_t>(k) * byd1 + j) * byd0 + (s0 - 1);
          const std::size_t c_idx = (static_cast<std::size_t>(k) * d1 + j) * d0 + (s0 - 1);
          mag_err = std::max(mag_err, std::fabs(static_cast<double>(got_bx_f[bx_idx]) -
                                                static_cast<double>(ref_bx[bx_idx])));
          mag_err = std::max(mag_err, std::fabs(static_cast<double>(got_by_f[by_idx]) -
                                                static_cast<double>(ref_by[by_idx])));
          cell_err = std::max(cell_err, std::fabs(static_cast<double>(got_b1_c[c_idx]) -
                                                  static_cast<double>(ref_b1[c_idx])));
        }
      }
    }
#ifdef USE_MPI
    MPI_Bcast(&mag_err, 1, MPI_DOUBLE, 0, MPI_COMM_WORLD);
    MPI_Bcast(&cell_err, 1, MPI_DOUBLE, 0, MPI_COMM_WORLD);
    MPI_Bcast(&divb_ghost, 1, MPI_DOUBLE, 0, MPI_COMM_WORLD);
#endif
    EvictInactiveLevelOldFields(LevelArray, 0, /*discard_device=*/true, 0u);
    if (ho_flag != 0) {
      for (int g = 0; g < 2; ++g) {
        if (cg[g].ReturnProcessorNumber() == MyProcessorNumber) {
          CheckTrue(!cg[g].HasValidDenseMagSlopes(),
                    "C4 EvictInactiveLevelOldFields clears HasValidDenseMagSlopes");
          CheckTrue(cg[g].GetDeviceDenseOutputSlopeBytes() == 0u,
                    "C4 EvictInactiveLevelOldFields frees staggered mag slope VRAM");
        }
      }
    }
    delete[] csib[0].GridList;
    delete[] csib[1].GridList;
    delete[] fsib[0].GridList;
    divb_child_out = divb_ghost;
    baryon_err_out = cell_err;
    return mag_err;
  };

  double divb_lin = 0.0, divb_ho = 0.0;
  double cell_lin = 0.0, cell_ho = 0.0;
  const double mag_lin = run_ct_amr(0, divb_lin, cell_lin);
  const double mag_ho = run_ct_amr(1, divb_ho, cell_ho);
  CheckTrue(divb_ho <= kDivBTol, "C4 MHD-CT prolonged child ghosts preserve |div(B)| <= tol");
  if (sizeof(Real) == 8) {
    CheckTrue(mag_ho < 0.05 * mag_lin,
              "C4 MHD-CT staggered magnetic Hermite beats linear by >20x (1- & 2-rank MPI)");
    CheckTrue(cell_ho < 0.05 * cell_lin,
              "C4 MHD-CT cell-centered Bfield Hermite beats linear by >20x (1- & 2-rank MPI)");
  } else {
    CheckTrue(mag_ho < 0.1 * mag_lin && cell_ho < 0.1 * cell_lin,
              "C4 MHD-CT FP32 staggered & cell-centered Hermite beats linear by >10x");
  }
  if (MyProcessorNumber == ROOT_PROCESSOR) {
    std::printf(
        "  [PASS] test_c4_mhd_ct_amr_subcycle_mpi (mag: %.2e->%.2e [%.1fx], cell: %.2e->%.2e "
        "[%.1fx], divB=%.2e, ranks=%d)\n",
        mag_lin, mag_ho, mag_lin / std::max(mag_ho, 1.0e-30), cell_lin, cell_ho,
        cell_lin / std::max(cell_ho, 1.0e-30), divb_ho, NumberOfProcessors);
  }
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
  enzo::target::initialize_device_runtime(MyProcessorNumber);
  if (MyProcessorNumber == ROOT_PROCESSOR) {
    std::printf("Running test_rk4_and_subcycle_time_interp (ranks=%d, gpu_active=%d, Real=%zuB)\n",
                NumberOfProcessors, enzo::target::gpu_active() ? 1 : 0, sizeof(Real));
  }

  const char *only = std::getenv("ENZO_RK4_TEST_FILTER");
  auto want = [&](const char *name) {
    return (only == nullptr || *only == '\0' || std::strstr(name, only) != nullptr);
  };
  if (want("weights")) {
    test_weights_cfl_and_hermite_unit();
  }
  if (want("convergence")) {
    test_convergence_suite();
  }
  if (want("fofc")) {
    test_fofc_and_fallback_conservation();
  }
  if (want("gravity_sched")) {
    test_self_gravity_rk4_schedules();
  }
  if (want("amr_subcycle")) {
    test_amr_subcycle_high_order_time_interp();
  }
  if (want("c2")) {
    test_c2_multilevel_comoving_and_reflecting();
  }
  if (want("c3")) {
    test_c3_rk4_gravity_midpoint_and_endpoint();
  }
  if (want("c4")) {
    test_c4_mhd_ct_amr_subcycle_mpi();
  }

  int global_failures = g_failures;
  enzo::device_pool::shutdown();
#ifdef USE_MPI
  MPI_Allreduce(&g_failures, &global_failures, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
  MPI_Finalize();
#endif
  if (global_failures != 0) {
    if (MyProcessorNumber == ROOT_PROCESSOR) {
      std::fprintf(stderr, "test_rk4_and_subcycle_time_interp FAILED (%d failures)\n",
                   global_failures);
    }
    return 1;
  }
  if (MyProcessorNumber == ROOT_PROCESSOR) {
    std::printf("test_rk4_and_subcycle_time_interp PASSED!\n");
  }
  return 0;
}
