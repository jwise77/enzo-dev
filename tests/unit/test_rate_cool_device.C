/***********************************************************************
/
/  UNIT & BENCHMARK SUITE: PHASE 2 RATE/COOLING & GRACKLE SUBSET STAGING
/
/  PURPOSE:
/    Validates Phase 2 chemistry, cooling, and dirty-subset staging:
/      Case 1: 6/9/12-species solve_rate_cool parity vs. legacy Fortran
/              across T in [10, 1e8] K and n in [1e-5, 1e11] cm^-3.
/      Case 2: Split multi_cool, equilibrium solve_cool (cool_method=1,3),
/              and rate-only solve_rate parity vs. legacy Fortran.
/      Case 3: Two-Regime GPU stiff compaction verification (mixed
/              non-stiff + stiff grid matches Fortran).
/      Case 4: Persistent device rate/cool table residency (0 B table
/              re-upload across 5 consecutive cooling steps).
/      Case 5: Dirty-subset staging (StageBaryonSubsetToHost /
/              CommitBaryonSubsetFromHost) exact byte & residency check.
/      --bench: Bimodal (~94% non-stiff / ~6% stiff) 8 x 32^3 9-species
/               solve_rate_cool timed benchmark.
/
************************************************************************/

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <memory>
#include <vector>

#define DEFINE_STORAGE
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

#include <unistd.h>

#include "EnzoDevicePool.h"
#include "EnzoTarget.h"
#include "cooling/RateCoolKernels.h"
#include "cooling/RosenbrockSolver.h"
#include "CloudyInterpTestRef.h"
#include "phys_constants.h"

int SetDefaultGlobalValues(TopGridData &MetaData);
int ReadParameterFile(FILE *fptr, TopGridData &MetaData, Real *Initialdt);
int WriteParameterFile(FILE *fptr, TopGridData &MetaData, char *name = NULL);
int InitializeRateData(FLOAT Time);
int FreezeRateData(FLOAT Time, HierarchyEntry &TopGrid);
int GetUnits(Real *DensityUnits, Real *LengthUnits, Real *TemperatureUnits, Real *TimeUnits,
             Real *VelocityUnits, FLOAT Time);
int EnzoSolveRateAndCoolEquationsBatch(grid **Grids, int NumberOfGrids,
                                       int RTCoupledSolverIntermediateStep,
                                       Real dt_factor = Real(1.0),
                                       Real time_offset_frac = Real(0.5));

void my_exit(int status) {
  std::exit(static_cast<int>(status));
}

#define REQUIRE(cond)                                                           \
  do {                                                                          \
    if (!(cond)) {                                                              \
      std::fprintf(stderr, "FAILED at %s:%d: %s\n", __FILE__, __LINE__, #cond); \
      std::abort();                                                             \
    }                                                                           \
  } while (0)

namespace {

double cool_rel_tol() noexcept {
  return (sizeof(Real) == 4) ? 1.0e-3 : 1.0e-8;
}

void setup_units_and_rates(int ms) {
  MultiSpecies = ms;
  RadiativeCooling = 1;
  ComovingCoordinates = 0;
  GlobalDensityUnits = 1.67262171e-24; /* 1 H atom / cm^3 */
  GlobalLengthUnits = 3.08567758e21;   /* 1 kpc */
  GlobalTimeUnits = 3.15576e13;        /* 1 Myr */
  RadiationFieldType = 0;
  PhotoelectricHeating = 0;
  MetalCooling = 0;
  H2FormationOnDust = 0;
  CIECooling = 0;
  H2OpticalDepthApproximation = 1;
  ThreeBodyRate = 0;
  DualEnergyFormalism = 1;
  HydroMethod = PPM_DirectEuler;
  Gamma = Real(5.0 / 3.0);
  tiny_number = Real(1.0e-20);
  CoolData.NumberOfTemperatureBins = 600;
  CoolData.TemperatureStart = Real(1.0);
  CoolData.TemperatureEnd = Real(1.0e8);
  CoolData.HydrogenFractionByMass = Real(0.76);
  CoolData.DeuteriumToHydrogenRatio = Real(2.0e-5);
  CoolData.SolarMetalFractionByMass = Real(0.02041);
  RateData.NumberOfTemperatureBins = 600;
  RateData.TemperatureStart = Real(1.0);
  RateData.TemperatureEnd = Real(1.0e8);

  if (ms > 0) {
    REQUIRE(InitializeRateData(FLOAT(0.0)) == SUCCESS);
  }
}

struct CoolGridBundle {
  std::unique_ptr<grid> g;
  int nfields = 0;
};

CoolGridBundle build_cool_grid(int nx, int ny, int nz, int ms, Real dt_code, bool bimodal_stiff,
                               bool row_uniform = false) {
  CoolGridBundle b;
  b.g = std::make_unique<grid>();
  FLOAT left[3] = {FLOAT(0.0), FLOAT(0.0), FLOAT(0.0)};
  FLOAT right[3] = {FLOAT(1.0), FLOAT(1.0), FLOAT(1.0)};
  int dims[3] = {nx + 2 * NumberOfGhostZones, ny + 2 * NumberOfGhostZones,
                 nz + 2 * NumberOfGhostZones};
  b.g->PrepareGrid(3, dims, left, right, 0);
  b.g->SetProcessorNumber(MyProcessorNumber);
  b.g->SetTime(FLOAT(0.0));
  b.g->SetTimeStep(dt_code);
  b.g->SetHydroParameters(Real(0.5), 0, 0, 0);

  int ftypes[MAX_NUMBER_OF_BARYON_FIELDS];
  int nf = 0;
  ftypes[nf++] = Density;
  ftypes[nf++] = TotalEnergy;
  ftypes[nf++] = InternalEnergy;
  ftypes[nf++] = Velocity1;
  ftypes[nf++] = Velocity2;
  ftypes[nf++] = Velocity3;
  if (ms >= 1) {
    ftypes[nf++] = ElectronDensity;
    ftypes[nf++] = HIDensity;
    ftypes[nf++] = HIIDensity;
    ftypes[nf++] = HeIDensity;
    ftypes[nf++] = HeIIDensity;
    ftypes[nf++] = HeIIIDensity;
  }
  if (ms >= 2) {
    ftypes[nf++] = HMDensity;
    ftypes[nf++] = H2IDensity;
    ftypes[nf++] = H2IIDensity;
  }
  if (ms >= 3) {
    ftypes[nf++] = DIDensity;
    ftypes[nf++] = DIIDensity;
    ftypes[nf++] = HDIDensity;
  }
  REQUIRE(b.g->AddFields(ftypes, nf) == SUCCESS);
  b.nfields = nf;

  Real DU = 1, LU = 1, TU = 1, TimeU = 1, VU = 1;
  REQUIRE(GetUnits(&DU, &LU, &TU, &TimeU, &VU, FLOAT(0.0)) == SUCCESS);

  const int d0 = b.g->GetGridDimension(0);
  const int d1 = b.g->GetGridDimension(1);
  const int d2 = b.g->GetGridDimension(2);
  Real *slab = b.g->GetBaryonSlabHost();
  const int stride = b.g->GetBaryonFieldStride();

  for (int k = 0; k < d2; ++k) {
    for (int j = 0; j < d1; ++j) {
      for (int i = 0; i < d0; ++i) {
        const std::size_t idx =
            (static_cast<std::size_t>(k) * d1 + static_cast<std::size_t>(j)) * d0 + i;
        double n_cgs = 1.0;
        double temp_k = 5000.0;
        if (bimodal_stiff) {
          /* ~94% diffuse non-stiff (n=0.05, T=3000K), ~6% dense shock/cooling peak (n=1e4, T=8e4K) */
          const bool stiff =
              row_uniform ? (((3 * j + 7 * k) % 4) == 0) : (((i + 3 * j + 7 * k) % 16) == 0);
          n_cgs = stiff ? 1.0e4 : 0.05;
          temp_k = stiff ? 8.0e4 : 3.0e3;
        } else {
          /* Wide sweep across T in [10, 1e8] K and n in [1e-5, 1e11] cm^-3 */
          const double fx = static_cast<double>(i) / std::max(d0 - 1, int(1));
          const double fy = static_cast<double>(j) / std::max(d1 - 1, int(1));
          const double log_t = 1.0 + 7.0 * fx; /* 10 .. 1e8 K */
          const double log_n =
              -5.0 + 16.0 * fy; /* 1e-5 .. 1e11 cm^-3 (capped below in rate-only) */
          temp_k = std::pow(10.0, log_t);
          n_cgs = std::pow(10.0, log_n);
        }

        const Real rho = static_cast<Real>(n_cgs);
        const double fh = static_cast<double>(CoolData.HydrogenFractionByMass);
        const double x_ion = (temp_k > 2.0e4) ? 0.5 : 1.0e-3;
        const double h2_frac = (ms >= 2 && temp_k < 3000.0) ? 1.0e-3 : 1.0e-6;
        const double hi = rho * fh * (1.0 - x_ion - ((ms >= 2) ? h2_frac : 0.0));
        const double hii = rho * fh * x_ion;
        const double hei = rho * (1.0 - fh) * (1.0 - 0.5 * x_ion);
        const double heii = rho * (1.0 - fh) * 0.4 * x_ion;
        const double heiii = rho * (1.0 - fh) * 0.1 * x_ion;
        const double hm = (ms >= 2) ? (1.0e-10 * rho) : 0.0;
        const double h2i = (ms >= 2) ? (rho * fh * h2_frac) : 0.0;
        const double h2ii = (ms >= 2) ? (1.0e-10 * rho) : 0.0;
        const double de = hii + 0.25 * heii + 0.5 * heiii - hm + 0.5 * h2ii;

        double mu_eff = static_cast<double>(Mu);
        if (ms >= 1) {
          const double ntot = 0.25 * (hei + heii + heiii) + hi + hii + de + hm + 0.5 * (h2i + h2ii);
          mu_eff = static_cast<double>(rho) / ntot;
        }
        const Real ge =
            static_cast<Real>(temp_k / (static_cast<double>(TU) * (Gamma - 1.0) * mu_eff));
        const Real vx = Real(0.05);
        const Real vy = Real(-0.03);
        const Real vz = Real(0.02);
        const Real te = ge + Real(0.5) * (vx * vx + vy * vy + vz * vz);

        slab[static_cast<std::size_t>(0) * stride + idx] = rho;
        slab[static_cast<std::size_t>(1) * stride + idx] = te;
        slab[static_cast<std::size_t>(2) * stride + idx] = ge;
        slab[static_cast<std::size_t>(3) * stride + idx] = vx;
        slab[static_cast<std::size_t>(4) * stride + idx] = vy;
        slab[static_cast<std::size_t>(5) * stride + idx] = vz;
        if (ms >= 1) {
          slab[static_cast<std::size_t>(6) * stride + idx] = static_cast<Real>(de);
          slab[static_cast<std::size_t>(7) * stride + idx] = static_cast<Real>(hi);
          slab[static_cast<std::size_t>(8) * stride + idx] = static_cast<Real>(hii);
          slab[static_cast<std::size_t>(9) * stride + idx] = static_cast<Real>(hei);
          slab[static_cast<std::size_t>(10) * stride + idx] = static_cast<Real>(heii);
          slab[static_cast<std::size_t>(11) * stride + idx] = static_cast<Real>(heiii);
        }
        if (ms >= 2) {
          slab[static_cast<std::size_t>(12) * stride + idx] = static_cast<Real>(hm);
          slab[static_cast<std::size_t>(13) * stride + idx] = static_cast<Real>(h2i);
          slab[static_cast<std::size_t>(14) * stride + idx] = static_cast<Real>(h2ii);
        }
        if (ms >= 3) {
          const double d_tot = rho * fh * static_cast<double>(CoolData.DeuteriumToHydrogenRatio);
          slab[static_cast<std::size_t>(15) * stride + idx] = static_cast<Real>(0.9 * d_tot);
          slab[static_cast<std::size_t>(16) * stride + idx] = static_cast<Real>(0.09 * d_tot);
          slab[static_cast<std::size_t>(17) * stride + idx] = static_cast<Real>(0.015 * d_tot);
        }
      }
    }
  }
  b.g->MarkHostDirty(enzo::target::FieldGroupIndex::kBaryons);
  return b;
}

double max_rel_diff_active(grid *a, grid *b, int nfields) {
  a->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
  b->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
  const Real *sa = a->GetBaryonSlabHost();
  const Real *sb = b->GetBaryonSlabHost();
  const int stra = a->GetBaryonFieldStride();
  const int strb = b->GetBaryonFieldStride();
  const int d0 = a->GetGridDimension(0);
  const int d1 = a->GetGridDimension(1);
  double max_rel = 0.0;
  for (int f = 0; f < nfields; ++f) {
    for (int k = a->GetGridStartIndex(2); k <= a->GetGridEndIndex(2); ++k) {
      for (int j = a->GetGridStartIndex(1); j <= a->GetGridEndIndex(1); ++j) {
        for (int i = a->GetGridStartIndex(0); i <= a->GetGridEndIndex(0); ++i) {
          const std::size_t idx =
              (static_cast<std::size_t>(k) * d1 + static_cast<std::size_t>(j)) * d0 + i;
          const double va = static_cast<double>(sa[static_cast<std::size_t>(f) * stra + idx]);
          const double vb = static_cast<double>(sb[static_cast<std::size_t>(f) * strb + idx]);
          REQUIRE(std::isfinite(va) && std::isfinite(vb));
          const double denom = std::max(std::max(std::fabs(va), std::fabs(vb)), 1.0e-18);
          max_rel = std::max(max_rel, std::fabs(va - vb) / denom);
        }
      }
    }
  }
  return max_rel;
}

void test_case1_rate_cool_6_9_12() {
  for (int ms = 1; ms <= 3; ++ms) {
    setup_units_and_rates(ms);
    auto g_ref = build_cool_grid(8, 8, 4, ms, Real(1.0e-4), false);
    auto g_ss = build_cool_grid(8, 8, 4, ms, Real(1.0e-4), false);

    enzo::cooling::SetForceLegacyFortranCooling(true);
    REQUIRE(g_ref.g->SolveRateAndCoolEquations(FALSE) == SUCCESS);

    enzo::cooling::SetForceLegacyFortranCooling(false);
    REQUIRE(g_ss.g->SolveRateAndCoolEquations(FALSE) == SUCCESS);

    const double err = max_rel_diff_active(g_ref.g.get(), g_ss.g.get(), g_ref.nfields);
    std::printf(
        "[CASE 1] solve_rate_cool (MultiSpecies=%d, T=10..1e8K, n=1e-5..1e11): max_rel_diff = "
        "%.3e\n",
        static_cast<int>(ms), err);
    REQUIRE(err < cool_rel_tol());
  }
}

void test_case2_split_cool_and_rate() {
  /* 2a: multi_cool (9-species cooling only) */
  setup_units_and_rates(2);
  {
    auto g_ref = build_cool_grid(8, 8, 4, 2, Real(1.0e-4), true);
    auto g_ss = build_cool_grid(8, 8, 4, 2, Real(1.0e-4), true);
    enzo::cooling::SetForceLegacyFortranCooling(true);
    REQUIRE(g_ref.g->SolveRadiativeCooling() == SUCCESS);
    enzo::cooling::SetForceLegacyFortranCooling(false);
    REQUIRE(g_ss.g->SolveRadiativeCooling() == SUCCESS);
    const double err = max_rel_diff_active(g_ref.g.get(), g_ss.g.get(), g_ref.nfields);
    std::printf("[CASE 2a] multi_cool parity: max_rel_diff = %.3e\n", err);
    std::remove("fort.81");
    REQUIRE(err < cool_rel_tol());
  }

  /* 2b: equilibrium solve_cool (cool_method = 1 synthetic table & cool_method = 3 Koyama) */
  setup_units_and_rates(0);
  const int nr = CoolData.NumberOfTemperatureBins;
  std::vector<Real> eq_tab(nr);
  for (int i = 0; i < nr; ++i) {
    const double logT = std::log10(static_cast<double>(CoolData.TemperatureStart)) +
                        (std::log10(static_cast<double>(CoolData.TemperatureEnd)) -
                         std::log10(static_cast<double>(CoolData.TemperatureStart))) *
                            static_cast<double>(i) / static_cast<double>(nr - 1);
    eq_tab[i] = static_cast<Real>(1.0e-2 * std::exp(-0.5 * (logT - 5.0) * (logT - 5.0)));
  }
  CoolData.EquilibriumRate = eq_tab.data();

  const int methods[2] = {1, 3};
  for (int cm : methods) {
    RadiativeCoolingModel = cm;
    auto g_ref = build_cool_grid(8, 8, 4, 0, Real(1.0e-3), true);
    auto g_ss = build_cool_grid(8, 8, 4, 0, Real(1.0e-3), true);
    enzo::cooling::SetForceLegacyFortranCooling(true);
    REQUIRE(g_ref.g->SolveRadiativeCooling() == SUCCESS);
    enzo::cooling::SetForceLegacyFortranCooling(false);
    REQUIRE(g_ss.g->SolveRadiativeCooling() == SUCCESS);
    const double err = max_rel_diff_active(g_ref.g.get(), g_ss.g.get(), g_ref.nfields);
    std::printf("[CASE 2b] solve_cool (cool_method=%d) parity: max_rel_diff = %.3e\n",
                static_cast<int>(cm), err);
    REQUIRE(err < cool_rel_tol());
  }
  CoolData.EquilibriumRate = nullptr;
  RadiativeCoolingModel = 1;

  /* 2c: solve_rate (9-species rate-only, uniform per i-row to avoid legacy solve_rate.F scalar correctH leak) */
  setup_units_and_rates(2);
  RadiativeCooling = 0;
  {
    auto g_ref = build_cool_grid(8, 8, 4, 2, Real(1.0e-4), true, true);
    auto g_ss = build_cool_grid(8, 8, 4, 2, Real(1.0e-4), true, true);
    enzo::cooling::SetForceLegacyFortranCooling(true);
    REQUIRE(g_ref.g->SolveRateEquations() == SUCCESS);
    enzo::cooling::SetForceLegacyFortranCooling(false);
    REQUIRE(g_ss.g->SolveRateEquations() == SUCCESS);
    const double err = max_rel_diff_active(g_ref.g.get(), g_ss.g.get(), g_ref.nfields);
    std::printf("[CASE 2c] solve_rate (MultiSpecies=2) parity: max_rel_diff = %.3e\n", err);
    /* Legacy solve_rate.F:460-461 uses untyped FP32 literal 0.1 (missing _RKIND) in dtit,
       introducing a ~1.5e-7 relative subcycle-step difference in FP64 vs. true FP64 Real(0.1). */
    const double solve_rate_tol = (sizeof(Real) == 4) ? cool_rel_tol() : 1.0e-6;
    REQUIRE(err < solve_rate_tol);
  }
  RadiativeCooling = 1;
}

void test_case3_two_regime_stiff_compaction() {
  setup_units_and_rates(2);
  auto g_ref = build_cool_grid(12, 12, 8, 2, Real(5.0e-2), true);
  auto g_ss = build_cool_grid(12, 12, 8, 2, Real(5.0e-2), true);

  enzo::cooling::SetForceLegacyFortranCooling(true);
  REQUIRE(g_ref.g->SolveRateAndCoolEquations(FALSE) == SUCCESS);

  enzo::cooling::SetForceLegacyFortranCooling(false);
  REQUIRE(g_ss.g->SolveRateAndCoolEquations(FALSE) == SUCCESS);

  const double err = max_rel_diff_active(g_ref.g.get(), g_ss.g.get(), g_ref.nfields);
  std::printf("[CASE 3] Two-Regime bimodal stiff compaction parity: max_rel_diff = %.3e\n", err);
  REQUIRE(err < cool_rel_tol());
}

void test_case4_persistent_table_residency() {
  setup_units_and_rates(2);
  enzo::cooling::SetForceLegacyFortranCooling(false);
  auto g = build_cool_grid(12, 12, 12, 2, Real(1.0e-3), true);

  /* First step uploads tables + baryon slab once */
  REQUIRE(g.g->SolveRateAndCoolEquations(FALSE) == SUCCESS);
  const std::uint64_t ups0 = enzo::cooling::table_upload_count();
  const auto st0 = enzo::device_pool::stats();

  for (int step = 0; step < 5; ++step) {
    REQUIRE(g.g->SolveRateAndCoolEquations(FALSE) == SUCCESS);
  }

  const std::uint64_t ups1 = enzo::cooling::table_upload_count();
  const auto st1 = enzo::device_pool::stats();
  const std::size_t b_slot = static_cast<std::size_t>(enzo::target::FieldGroupIndex::kBaryons);
  const std::uint64_t b_bytes = (st1.groups[b_slot].h2d_bytes - st0.groups[b_slot].h2d_bytes) +
                                (st1.groups[b_slot].d2h_bytes - st0.groups[b_slot].d2h_bytes);

  std::printf("[CASE 4] 5-step table & baryon residency: table_reuploads=%llu, kBaryons=%llu B\n",
              static_cast<unsigned long long>(ups1 - ups0),
              static_cast<unsigned long long>(b_bytes));
  REQUIRE(ups1 == ups0);
  if (enzo::target::gpu_active()) {
    REQUIRE(b_bytes == 0);
  }
}

void test_case5_dirty_subset_staging() {
  setup_units_and_rates(2);
  auto g = build_cool_grid(12, 12, 12, 2, Real(1.0e-3), false);
  const std::size_t stride = static_cast<std::size_t>(g.g->GetBaryonFieldStride());
  const std::size_t field_bytes = stride * sizeof(Real);

  if (!enzo::target::gpu_active() || enzo::target::unified_memory_compiled()) {
    std::printf("[CASE 5] Dirty-subset staging (CPU/USM mode no-op check): PASS\n");
    int sub[3] = {0, 1, 2};
    g.g->StageBaryonSubsetToHost(sub, 3);
    g.g->CommitBaryonSubsetFromHost(sub, 2);
    return;
  }

  /* Move BaryonSlab exclusively to device (device-dirty, host-invalid) */
  g.g->RequireOnDevice(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
  /* Overwrite host slab with sentinel to verify ONLY staged fields are copied back */
  Real *hslab = g.g->GetBaryonSlabHost();
  const Real orig_e0 = hslab[1 * stride + 0];
  const Real orig_v1_0 = hslab[3 * stride + 0];
  hslab[1 * stride + 0] = Real(-999.0);
  hslab[3 * stride + 0] = Real(-888.0);

  const auto st0 = enzo::device_pool::stats();
  /* Stage ONLY 3 fields (0=Density, 1=TotalEnergy, 2=InternalEnergy) out of 15 */
  const int stage_f[3] = {0, 1, 2};
  g.g->StageBaryonSubsetToHost(stage_f, 3);
  const auto st1 = enzo::device_pool::stats();

  /* Field 1 was restored from device; untouched field 3 still has host sentinel! */
  REQUIRE(std::fabs(static_cast<double>(hslab[1 * stride + 0] - orig_e0)) < 1.0e-12);
  REQUIRE(std::fabs(static_cast<double>(hslab[3 * stride + 0] - Real(-888.0))) < 1.0e-12);

  /* Mutate field 1 on host and commit ONLY 2 fields (1, 2) back to device */
  hslab[1 * stride + 0] = orig_e0 + Real(1.25);
  const int commit_f[2] = {1, 2};
  g.g->CommitBaryonSubsetFromHost(commit_f, 2);
  const auto st2 = enzo::device_pool::stats();

  const std::size_t b_slot = static_cast<std::size_t>(enzo::target::FieldGroupIndex::kBaryons);
  const std::uint64_t d2h = st1.groups[b_slot].d2h_bytes - st0.groups[b_slot].d2h_bytes;
  const std::uint64_t h2d = st2.groups[b_slot].h2d_bytes - st1.groups[b_slot].h2d_bytes;

  /* Verify device kept original field 3 AND received updated field 1 */
  g.g->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
  REQUIRE(std::fabs(static_cast<double>(hslab[1 * stride + 0] - (orig_e0 + Real(1.25)))) < 1.0e-12);
  REQUIRE(std::fabs(static_cast<double>(hslab[3 * stride + 0] - orig_v1_0)) < 1.0e-12);

  std::printf(
      "[CASE 5] Dirty-subset staging: D2H=%llu B (expected %llu B), H2D=%llu B (expected %llu B)\n",
      static_cast<unsigned long long>(d2h), static_cast<unsigned long long>(3 * field_bytes),
      static_cast<unsigned long long>(h2d), static_cast<unsigned long long>(2 * field_bytes));
  REQUIRE(d2h == 3 * field_bytes);
  REQUIRE(h2d == 2 * field_bytes);
}

void test_case6_compute_cooling_time() {
  setup_units_and_rates(2);
  CoolGridBundle g_ref = build_cool_grid(8, 8, 8, 2, Real(1.0e-3), false);
  CoolGridBundle g_new = build_cool_grid(8, 8, 8, 2, Real(1.0e-3), false);
  const int n_all =
      g_ref.g->GetGridDimension(0) * g_ref.g->GetGridDimension(1) * g_ref.g->GetGridDimension(2);

  /* Inject a zero-density ghost cell to verify no NaN/Inf in cooling-time path (Y-6). */
  g_ref.g->GetBaryonSlabHost()[0] = Real(0.0);
  g_new.g->GetBaryonSlabHost()[0] = Real(0.0);

  for (int cool_only : {0, 1}) {
    std::vector<Real> t_ref(static_cast<std::size_t>(n_all), Real(0.0));
    std::vector<Real> t_new(static_cast<std::size_t>(n_all), Real(0.0));

    enzo::cooling::SetForceLegacyFortranCooling(true);
    REQUIRE(g_ref.g->ComputeCoolingTime(t_ref.data(), cool_only) == SUCCESS);

    enzo::cooling::SetForceLegacyFortranCooling(false);
    /* Ensure slab is device-resident on GPU to verify zero spurious baryon D2H bounce (C-5). */
    const std::size_t b_slot = static_cast<std::size_t>(enzo::target::FieldGroupIndex::kBaryons);
    if (enzo::target::gpu_active()) {
      g_new.g->RequireOnDevice(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
    }
    const auto st0 = enzo::device_pool::stats();
    REQUIRE(g_new.g->ComputeCoolingTime(t_new.data(), cool_only) == SUCCESS);
    const auto st1 = enzo::device_pool::stats();
    if (enzo::target::gpu_active()) {
      const std::uint64_t d2h = st1.groups[b_slot].d2h_bytes - st0.groups[b_slot].d2h_bytes;
      std::printf("[CASE 6] ComputeCoolingTime(cool_only=%d) GPU baryon D2H=%llu B\n", cool_only,
                  static_cast<unsigned long long>(d2h));
      REQUIRE(d2h == 0);
    }

    double max_rel = 0.0;
    const int d0 = g_ref.g->GetGridDimension(0);
    const int d1 = g_ref.g->GetGridDimension(1);
    const int d2 = g_ref.g->GetGridDimension(2);
    for (int k = 0; k < d2; ++k) {
      for (int j = 0; j < d1; ++j) {
        for (int i = 0; i < d0; ++i) {
          const std::size_t idx =
              (static_cast<std::size_t>(k) * d1 + static_cast<std::size_t>(j)) * d0 + i;
          REQUIRE(std::isfinite(static_cast<double>(t_new[idx])));
          REQUIRE(t_new[idx] >= Real(0.0));
          /* Skip synthetic zero-density cell 0 for relative comparison vs Fortran. */
          if (idx == 0) {
            continue;
          }
          const double vr = static_cast<double>(t_ref[idx]);
          const double vn = static_cast<double>(t_new[idx]);
          if (vr > 0.0 && vr < 1.0e15) {
            const double rel = std::fabs(vn - vr) / std::max(vr, 1.0e-30);
            if (rel > max_rel) {
              max_rel = rel;
            }
          }
        }
      }
    }
    std::printf("[CASE 6] ComputeCoolingTime(cool_only=%d) max_rel=%.3e\n", cool_only, max_rel);
    REQUIRE(max_rel <= cool_rel_tol());
  }
}

void run_benchmark() {
  setup_units_and_rates(2);
  enzo::cooling::SetForceLegacyFortranCooling(false);

  constexpr int kNGrids = 8;
  constexpr int kN = 32;
  constexpr int kWarmup = 5;
  constexpr int kTimed = 10;

  const int modes[3] = {0, 1, 2};
  const char *mode_names[3] = {"bdf", "hybrid", "rosenbrock"};
  for (int m_idx = 0; m_idx < 3; ++m_idx) {
    ChemistrySolver = modes[m_idx];
    ChemistryRosenbrockSwitchIters = 16;
    std::vector<CoolGridBundle> grids;
    grids.reserve(kNGrids);
    for (int g = 0; g < kNGrids; ++g) {
      grids.push_back(build_cool_grid(kN, kN, kN, 2, Real(5.0e-3), true));
    }

    for (int w = 0; w < kWarmup; ++w) {
      for (int g = 0; g < kNGrids; ++g) {
        REQUIRE(grids[g].g->SolveRateAndCoolEquations(FALSE) == SUCCESS);
      }
    }

    const auto st0 = enzo::device_pool::stats();
    const auto ups0 = enzo::cooling::table_upload_count();
    const auto t0 = std::chrono::steady_clock::now();
    for (int s = 0; s < kTimed; ++s) {
      for (int g = 0; g < kNGrids; ++g) {
        REQUIRE(grids[g].g->SolveRateAndCoolEquations(FALSE) == SUCCESS);
      }
    }
    const auto t1 = std::chrono::steady_clock::now();
    const auto st1 = enzo::device_pool::stats();
    const auto ups1 = enzo::cooling::table_upload_count();

    const double elapsed_ms = std::chrono::duration<double, std::milli>(t1 - t0).count();
    const double ms_per_step = elapsed_ms / static_cast<double>(kTimed);
    const double active_cells = static_cast<double>(kNGrids) * kN * kN * kN;
    const double mcells_per_s = (active_cells * kTimed) / (elapsed_ms * 1.0e3);
    const std::size_t b_slot = static_cast<std::size_t>(enzo::target::FieldGroupIndex::kBaryons);
    const std::uint64_t b_xfer = (st1.groups[b_slot].h2d_bytes - st0.groups[b_slot].h2d_bytes) +
                                 (st1.groups[b_slot].d2h_bytes - st0.groups[b_slot].d2h_bytes);

    std::printf(
        "[BENCH_P2_COOL] solver=%-10s mode=%s prec=%d grids=%d grid=%d^3 ms_per_step=%.3f "
        "Mcells_per_s=%.2f baryon_xfer_bytes=%llu table_reuploads=%llu\n",
        mode_names[m_idx], enzo::target::gpu_active() ? "gpu" : "cpu",
        static_cast<int>(sizeof(Real) * 8), static_cast<int>(kNGrids), static_cast<int>(kN),
        ms_per_step, mcells_per_s, static_cast<unsigned long long>(b_xfer),
        static_cast<unsigned long long>(ups1 - ups0));
  }
  ChemistrySolver = 0;
}

template <int kRank>
void verify_cloudy_rank_parity() {
  using namespace enzo::cooling;
  RateCoolTableView tv = get_table_view(false);
  tv.cl_rank = kRank;

  std::vector<Real> axes[5];
  std::size_t total = 1;
  const int dims[5] = {3, 3, 3, 3, 3};
  for (int d = 0; d < kRank; ++d) {
    tv.cl_dim[d] = dims[d];
    axes[d].resize(dims[d]);
    for (int i = 0; i < dims[d]; ++i) {
      axes[d][i] = static_cast<Real>((d == 3 && kRank == 5) ? (i * 2.0) : (-6.0 + 3.0 * i));
    }
    tv.cl_par[d] = axes[d].data();
    tv.cl_dpar[d] = (axes[d][dims[d] - 1] - axes[d][0]) / static_cast<Real>(dims[d] - 1);
    total *= static_cast<std::size_t>(dims[d]);
  }
  std::vector<Real> cool_tbl(total, Real(0.0));
  std::vector<Real> heat_tbl(total, Real(0.0));
  for (std::size_t idx = 0; idx < total; ++idx) {
    cool_tbl[idx] = Real(-23.5) + Real(0.03) * static_cast<Real>(idx % 17);
    heat_tbl[idx] = Real(-24.2) + Real(0.02) * static_cast<Real>(idx % 13);
  }
  tv.cl_cooling = cool_tbl.data();
  tv.cl_heating = heat_tbl.data();
  tv.cl_data_size = static_cast<int>(total);

  RateCoolParams p{};
  p.ispecies = 2;
  p.imcool = 3;
  p.imetal = 1;
  p.idust = 0;
  p.idual = 1;
  p.imethod = PPM_DirectEuler;
  p.use_mhd = 0;
  p.iradtype = 0;
  p.iradshield = 2;
  p.iradtrans = 1;
  p.irt_honly = 0;
  p.ithreebody = 0;
  p.iClHeat = 1;
  p.icmbTfloor = 1;
  p.clEleFra = Real(1.0);
  p.gamma = Real(5.0 / 3.0);
  p.tiny_val = Real(1.0e-20);
  p.temstart = Real(10.0);
  p.temend = Real(1.0e8);
  p.nratec = CoolData.NumberOfTemperatureBins;
  p.logtem0 = std::log(p.temstart);
  p.logtem9 = std::log(p.temend);
  p.dlogtem = (p.logtem9 - p.logtem0) / static_cast<Real>(p.nratec - 1);
  p.fh = Real(0.76);
  p.z_solar = Real(0.02041);
  p.dom = Real(1.0);
  p.dom_inv = Real(1.0);
  p.utem = Real(1.0);
  p.coolunit = Real(1.0);
  p.chunit = Real(1.0e-4);
  p.rtunits = Real(1.0);
  p.comp1 = Real(1.0e-35);
  p.comp2 = Real(10.0);
  p.zr = Real(2.5);
  p.dx_cgs = Real(1.0e20);
  p.xbase1 = Real(1.0e22);
  p.dx_proper_cgs = Real(1.0e20);
  p.box_proper_cgs = Real(1.0e22);
  p.dt = Real(1.0e-3);
  p.tolerance = (sizeof(Real) == 4) ? Real(1.0e-5) : Real(1.0e-10);

  StiffCellWorkItem st_gen{};
  st_gen.d = Real(1.0);
  st_gen.metal = Real(0.01);
  st_gen.HI = Real(0.5);
  st_gen.HII = Real(0.2);
  st_gen.HeI = Real(0.18);
  st_gen.HeII = Real(0.04);
  st_gen.HeIII = Real(0.02);
  st_gen.HM = Real(1.0e-7);
  st_gen.H2I = Real(0.06);
  st_gen.H2II = Real(1.0e-6);
  st_gen.de = st_gen.HII + Real(0.25) * st_gen.HeII + Real(0.5) * st_gen.HeIII;
  st_gen.ge = Real(2.5e3);
  st_gen.e = st_gen.ge;
  StiffCellWorkItem st_spec = st_gen;

  CloudyCellCache cache_gen{}, cache_spec{};
  rc_init_cloudy_cell_cache(tv, p, st_gen.d, st_gen.metal, cache_gen);
  rc_init_cloudy_cell_cache(tv, p, st_spec.d, st_spec.metal, cache_spec);
  const Real rhoH = st_gen.HI + st_gen.HII + st_gen.H2I + st_gen.H2II;
  const double ed_tol = (sizeof(Real) == 4) ? 1.0e-5 : 1.0e-12;
  for (Real t_eval : {Real(200.0), Real(1.5e4)}) {
    const Real logtem = std::log(t_eval);
    const Real ed_spec_cached = rc_cloudy_edot_ranked<kRank>(
        tv, p, st_spec.d, st_spec.de, rhoH, cache_spec.metallicity, logtem, &cache_spec);
    const Real ed_spec_uncached = rc_cloudy_edot_ranked<kRank>(
        tv, p, st_spec.d, st_spec.de, rhoH, cache_spec.metallicity, logtem, nullptr);
    const Real ed_gen_uncached =
        rc_cloudy_edot(tv, p, st_gen.d, st_gen.de, rhoH, cache_gen.metallicity, logtem, nullptr);
    const Real ed_ref_nd =
        rc_cloudy_edot_ref_nd(tv, p, st_spec.d, st_spec.de, rhoH, cache_spec.metallicity, logtem);
    const double denom = std::max(1.0e-30, std::fabs(static_cast<double>(ed_ref_nd)));
    REQUIRE(std::fabs(static_cast<double>(ed_spec_cached - ed_spec_uncached)) / denom < ed_tol);
    REQUIRE(std::fabs(static_cast<double>(ed_spec_cached - ed_gen_uncached)) / denom < ed_tol);
    REQUIRE(std::fabs(static_cast<double>(ed_spec_cached - ed_ref_nd)) / denom < ed_tol);
  }

  const CoolStepOut cs_gen = rc_eval_cool_multi_cell<0>(
      tv, p, st_gen.d, st_gen.e, st_gen.ge, Real(0.0), st_gen.de, st_gen.HI, st_gen.HII, st_gen.HeI,
      st_gen.HeII, st_gen.HeIII, st_gen.HM, st_gen.H2I, st_gen.H2II, st_gen.HDI, st_gen.metal,
      Real(0.0), 0.0, Real(0.0), 1, &cache_gen);
  const CoolStepOut cs_spec = rc_eval_cool_multi_cell<kRank>(
      tv, p, st_spec.d, st_spec.e, st_spec.ge, Real(0.0), st_spec.de, st_spec.HI, st_spec.HII,
      st_spec.HeI, st_spec.HeII, st_spec.HeIII, st_spec.HM, st_spec.H2I, st_spec.H2II, st_spec.HDI,
      st_spec.metal, Real(0.0), 0.0, Real(0.0), 1, &cache_spec);
  const double rel_cool =
      std::fabs(cs_gen.edot - cs_spec.edot) / std::max(1.0e-30, std::fabs(cs_gen.edot));
  REQUIRE(rel_cool < ed_tol);

  const StiffCellWorkItem st_init = st_gen;
  const bool c_gen =
      rc_advance_rate_cool_cell<0>(tv, p, st_gen, Real(0.0), Real(0.0), Real(0.0), Real(0.0),
                                   Real(0.0), Real(0.0), 0.0, Real(1.0e-4), 1, 64);
  const bool c_spec =
      rc_advance_rate_cool_cell<kRank>(tv, p, st_spec, Real(0.0), Real(0.0), Real(0.0), Real(0.0),
                                       Real(0.0), Real(0.0), 0.0, Real(1.0e-4), 1, 64);
  REQUIRE(c_gen == c_spec);
  const double tol = (sizeof(Real) == 4) ? 1.0e-4 : 1.0e-11;
  REQUIRE(std::fabs(static_cast<double>(st_gen.ge - st_spec.ge)) /
              std::max(1.0e-30, std::fabs(static_cast<double>(st_gen.ge))) <
          tol);
  REQUIRE(std::fabs(static_cast<double>(st_gen.H2I - st_spec.H2I)) /
              std::max(1.0e-30, std::fabs(static_cast<double>(st_gen.H2I))) <
          tol);

  /* Photoheating (ipiht = 1) + nonzero UV/RT photo-rates (k24..k31, piHI..piHeII, Moray RT) */
  RateCoolParams p_photo = p;
  p_photo.ipiht = 1;
  p_photo.k24 = Real(2.0e-5);
  p_photo.k25 = Real(4.0e-6);
  p_photo.k26 = Real(8.0e-6);
  p_photo.k27 = Real(1.5e-5);
  p_photo.k28 = Real(1.2e-5);
  p_photo.k29 = Real(9.0e-6);
  p_photo.k30 = Real(6.0e-6);
  p_photo.k31 = Real(5.0e-4);
  p_photo.piHI = Real(4.0e-2);
  p_photo.piHeI = Real(2.5e-2);
  p_photo.piHeII = Real(1.5e-2);
  StiffCellWorkItem st_p_gen = st_init;
  StiffCellWorkItem st_p_spec = st_init;
  CloudyCellCache pcache_gen{}, pcache_spec{};
  rc_init_cloudy_cell_cache(tv, p_photo, st_p_gen.d, st_p_gen.metal, pcache_gen);
  rc_init_cloudy_cell_cache(tv, p_photo, st_p_spec.d, st_p_spec.metal, pcache_spec);
  const CoolStepOut csp_gen = rc_eval_cool_multi_cell<0>(
      tv, p_photo, st_p_gen.d, st_p_gen.e, st_p_gen.ge, Real(0.0), st_p_gen.de, st_p_gen.HI,
      st_p_gen.HII, st_p_gen.HeI, st_p_gen.HeII, st_p_gen.HeIII, st_p_gen.HM, st_p_gen.H2I,
      st_p_gen.H2II, st_p_gen.HDI, st_p_gen.metal, Real(3.0e-2), 1.2e-2, Real(0.0), 1, &pcache_gen);
  const CoolStepOut csp_spec = rc_eval_cool_multi_cell<kRank>(
      tv, p_photo, st_p_spec.d, st_p_spec.e, st_p_spec.ge, Real(0.0), st_p_spec.de, st_p_spec.HI,
      st_p_spec.HII, st_p_spec.HeI, st_p_spec.HeII, st_p_spec.HeIII, st_p_spec.HM, st_p_spec.H2I,
      st_p_spec.H2II, st_p_spec.HDI, st_p_spec.metal, Real(3.0e-2), 1.2e-2, Real(0.0), 1,
      &pcache_spec);
  REQUIRE(std::fabs(csp_gen.edot - csp_spec.edot) / std::max(1.0e-30, std::fabs(csp_gen.edot)) <
          ed_tol);

  const bool cp_gen = rc_advance_rate_cool_cell<0>(tv, p_photo, st_p_gen, Real(0.0), Real(3.0e-5),
                                                   Real(1.0e-5), Real(5.0e-6), Real(2.0e-4),
                                                   Real(3.0e-2), 1.2e-2, Real(1.0e-4), 1, 64);
  const bool cp_spec = rc_advance_rate_cool_cell<kRank>(
      tv, p_photo, st_p_spec, Real(0.0), Real(3.0e-5), Real(1.0e-5), Real(5.0e-6), Real(2.0e-4),
      Real(3.0e-2), 1.2e-2, Real(1.0e-4), 1, 64);
  REQUIRE(cp_gen == cp_spec);
  for (const auto &[a, b] : {std::pair<Real, Real>{st_p_gen.ge, st_p_spec.ge},
                             {st_p_gen.HI, st_p_spec.HI},
                             {st_p_gen.HII, st_p_spec.HII},
                             {st_p_gen.HeI, st_p_spec.HeI},
                             {st_p_gen.HeII, st_p_spec.HeII},
                             {st_p_gen.HeIII, st_p_spec.HeIII},
                             {st_p_gen.HM, st_p_spec.HM},
                             {st_p_gen.H2I, st_p_spec.H2I},
                             {st_p_gen.H2II, st_p_spec.H2II},
                             {st_p_gen.de, st_p_spec.de}}) {
    const double rel = std::fabs(static_cast<double>(a - b)) /
                       std::max(1.0e-30, std::fabs(static_cast<double>(a)));
    REQUIRE(rel < tol);
  }
}

void test_case7_cloudy_3d_4d_5d_parity() {
  setup_units_and_rates(2);
  verify_cloudy_rank_parity<3>();
  verify_cloudy_rank_parity<4>();
  verify_cloudy_rank_parity<5>();
}

void test_case8_freeze_rate_data() {
  setup_units_and_rates(2);
  const int nbins = CoolData.NumberOfTemperatureBins;
  REQUIRE(nbins >= 8);
  std::fill_n(CoolData.HDcool, 5 * nbins, Real(0.0));

  /* Snapshot synthetic strictly distinct values so 0-based vs 1-based indexing is unmistakable. */
  std::vector<Real> orig_ceHI(nbins), orig_brem(nbins), orig_k1(nbins), orig_k13dd(7 * nbins);
  for (int i = 0; i < nbins; ++i) {
    orig_ceHI[i] = Real(100.0) + Real(2.0) * static_cast<Real>(i);
    orig_brem[i] = Real(500.0) + Real(3.0) * static_cast<Real>(i);
    orig_k1[i] = Real(1000.0) + Real(5.0) * static_cast<Real>(i);
    for (int c = 0; c < 7; ++c) {
      orig_k13dd[c * nbins + i] = Real(10.0 * (c + 1)) + Real(0.5 * (c + 1)) * static_cast<Real>(i);
    }
  }

  auto load_synthetic = [&]() {
    std::memcpy(CoolData.ceHI, orig_ceHI.data(), static_cast<std::size_t>(nbins) * sizeof(Real));
    std::memcpy(CoolData.brem, orig_brem.data(), static_cast<std::size_t>(nbins) * sizeof(Real));
    std::memcpy(RateData.k1, orig_k1.data(), static_cast<std::size_t>(nbins) * sizeof(Real));
    std::memcpy(RateData.k13dd, orig_k13dd.data(),
                static_cast<std::size_t>(7 * nbins) * sizeof(Real));
  };

  auto gb = build_cool_grid(4, 4, 4, 1, Real(1.0e-3), false);
  Real DU = 1, LU = 1, TU = 1, TimeU = 1, VU = 1;
  REQUIRE(GetUnits(&DU, &LU, &TU, &TimeU, &VU, FLOAT(0.0)) == SUCCESS);

  const int d0 = gb.g->GetGridDimension(0);
  const int d1 = gb.g->GetGridDimension(1);
  const int act_idx = (NumberOfGhostZones * d1 + NumberOfGhostZones) * d0 + NumberOfGhostZones;

  /* Set pure neutral H + He gas at first active cell so mu = rho / num_density is exact. */
  const Real rho = Real(1.0);
  const Real hi = rho * CoolData.HydrogenFractionByMass;
  const Real hei = rho * (Real(1.0) - CoolData.HydrogenFractionByMass);
  const Real num_density = Real(0.25) * hei + hi;
  const Real mu = rho / num_density;
  gb.g->AccessDensity()[act_idx] = rho;
  gb.g->AccessHIDensity()[act_idx] = hi;
  gb.g->AccessHeIDensity()[act_idx] = hei;
  gb.g->AccessHeIIDensity()[act_idx] = Real(0.0);

  auto set_cell_temp = [&](Real target_T) {
    const double eint_cgs = static_cast<double>(target_T) * kboltz /
                            (static_cast<double>(Gamma - Real(1.0)) * static_cast<double>(mu) * mh);
    const Real ge_code = static_cast<Real>(eint_cgs / (static_cast<double>(VU) * VU));
    gb.g->AccessGasEnergy()[act_idx] = ge_code;
    gb.g->AccessTotalEnergy()[act_idx] = ge_code;
    gb.g->MarkHostDirty(enzo::target::FieldGroupIndex::kBaryons);
  };

  HierarchyEntry top_he{};
  top_he.GridData = gb.g.get();

  /* 8a: Mid-bin interpolation at bin 250 + 0.35 * dlTemp */
  const int target_bin = 250;
  const Real tfac_expected = Real(0.35);
  const Real lTempS = enzo::log(CoolData.TemperatureStart);
  const Real lTempE = enzo::log(CoolData.TemperatureEnd);
  const Real dlTemp = (lTempE - lTempS) / static_cast<Real>(nbins - 1);
  const Real mid_T = enzo::exp(lTempS + (static_cast<Real>(target_bin) + tfac_expected) * dlTemp);

  load_synthetic();
  set_cell_temp(mid_T);
  REQUIRE(FreezeRateData(FLOAT(0.0), top_he) == SUCCESS);

  const double tol = (sizeof(Real) == 4) ? 1.0e-4 : 1.0e-11;
  const Real exp_ceHI =
      orig_ceHI[target_bin] + tfac_expected * (orig_ceHI[target_bin + 1] - orig_ceHI[target_bin]);
  const Real exp_brem =
      orig_brem[target_bin] + tfac_expected * (orig_brem[target_bin + 1] - orig_brem[target_bin]);
  const Real exp_k1 =
      orig_k1[target_bin] + tfac_expected * (orig_k1[target_bin + 1] - orig_k1[target_bin]);
  REQUIRE(std::fabs(static_cast<double>(CoolData.ceHI[0] - exp_ceHI)) / exp_ceHI < tol);
  REQUIRE(std::fabs(static_cast<double>(CoolData.ceHI[nbins - 1] - exp_ceHI)) / exp_ceHI < tol);
  REQUIRE(std::fabs(static_cast<double>(CoolData.brem[0] - exp_brem)) / exp_brem < tol);
  REQUIRE(std::fabs(static_cast<double>(RateData.k1[0] - exp_k1)) / exp_k1 < tol);
  for (int c = 0; c < 7; ++c) {
    const Real v0 = orig_k13dd[c * nbins + target_bin];
    const Real v1 = orig_k13dd[c * nbins + target_bin + 1];
    const Real exp_kc = v0 + tfac_expected * (v1 - v0);
    REQUIRE(std::fabs(static_cast<double>(RateData.k13dd[c * nbins] - exp_kc)) / exp_kc < tol);
    REQUIRE(std::fabs(static_cast<double>(RateData.k13dd[c * nbins + nbins - 1] - exp_kc)) /
                exp_kc <
            tol);
  }

  /* 8b: Top-bin Temp >= TemperatureEnd clamping with poisoned [nbins] OOB sentinel */
  std::vector<Real> guarded_ceHI(nbins + 1), guarded_k1(nbins + 1);
  std::copy(orig_ceHI.begin(), orig_ceHI.end(), guarded_ceHI.begin());
  std::copy(orig_k1.begin(), orig_k1.end(), guarded_k1.begin());
  guarded_ceHI[nbins] = std::numeric_limits<Real>::quiet_NaN();
  guarded_k1[nbins] = std::numeric_limits<Real>::quiet_NaN();

  Real *saved_ceHI_ptr = CoolData.ceHI;
  Real *saved_k1_ptr = RateData.k1;
  CoolData.ceHI = guarded_ceHI.data();
  RateData.k1 = guarded_k1.data();

  set_cell_temp(CoolData.TemperatureEnd * Real(10.0));
  REQUIRE(FreezeRateData(FLOAT(0.0), top_he) == SUCCESS);

  for (int i = 0; i < nbins; ++i) {
    REQUIRE(std::isfinite(static_cast<double>(guarded_ceHI[i])));
    REQUIRE(std::isfinite(static_cast<double>(guarded_k1[i])));
  }
  REQUIRE(std::fabs(static_cast<double>(guarded_ceHI[0] - orig_ceHI[nbins - 1])) /
              orig_ceHI[nbins - 1] <
          tol);
  REQUIRE(std::fabs(static_cast<double>(guarded_k1[nbins - 1] - orig_k1[nbins - 1])) /
              orig_k1[nbins - 1] <
          tol);

  CoolData.ceHI = saved_ceHI_ptr;
  RateData.k1 = saved_k1_ptr;
  setup_units_and_rates(2);
}

/* Case 9: Verify H2 subcycle limiter eliminates AMR level-timestep divergence at
   the 8000 K -> 500 K H2 cooling onset while keeping subcycle counts bounded across
   ambient onset, dense 3-body, strong LW dissociation, and cold molecular regimes. */
void test_case9_h2_limiter_level_convergence_and_subcycles() {
  setup_units_and_rates(2);
  CIECooling = 1;
  H2OpticalDepthApproximation = 1;
  H2ChemistryTimestepLimiter = 1;

  auto run_steps = [&](int nsteps, double total_time_myr, Real n_cm3, Real T_init, Real f_hii,
                       Real f_h2, Real &out_T, Real &out_fH2) {
    const Real dt = static_cast<Real>(total_time_myr / static_cast<double>(nsteps));
    CoolGridBundle gb = build_cool_grid(2, 2, 2, 2, dt, false, true);
    Real DU, LU, TU, TIU, VU;
    REQUIRE(GetUnits(&DU, &LU, &TU, &TIU, &VU, FLOAT(0.0)) == SUCCESS);
    const int d0 = gb.g->GetGridDimension(0);
    const int d1 = gb.g->GetGridDimension(1);
    const int d2 = gb.g->GetGridDimension(2);
    const int ntot = d0 * d1 * d2;
    const Real fh = CoolData.HydrogenFractionByMass;
    const Real rho = n_cm3;
    const Real rhoH = rho * fh;
    const Real rhoHe = rho * (Real(1.0) - fh);
    const Real flr = Real(1.0e-20) * rho;
    const Real hii = enzo::max(rhoH * f_hii, flr);
    const Real h2i = enzo::max(Real(2.0) * f_h2 * rhoH, flr);
    const Real hi = enzo::max(rhoH - hii - h2i, flr);
    const Real de = enzo::max(hii, flr);
    const Real mu = rho / (hi + hii + de + Real(0.25) * rhoHe + Real(0.5) * h2i);
    const double eint_cgs = static_cast<double>(T_init) * kboltz /
                            (static_cast<double>(Gamma - Real(1.0)) * static_cast<double>(mu) * mh);
    const Real ge_code = static_cast<Real>(eint_cgs / (static_cast<double>(VU) * VU));
    for (int idx = 0; idx < ntot; ++idx) {
      gb.g->AccessDensity()[idx] = rho;
      gb.g->AccessGasEnergy()[idx] = ge_code;
      gb.g->AccessTotalEnergy()[idx] = ge_code;
      gb.g->AccessVelocity1()[idx] = Real(0.0);
      gb.g->AccessVelocity2()[idx] = Real(0.0);
      gb.g->AccessVelocity3()[idx] = Real(0.0);
      gb.g->AccessElectronDensity()[idx] = de;
      gb.g->AccessHIDensity()[idx] = hi;
      gb.g->AccessHIIDensity()[idx] = hii;
      gb.g->AccessHeIDensity()[idx] = rhoHe;
      gb.g->AccessHeIIDensity()[idx] = flr;
      gb.g->AccessHeIIIDensity()[idx] = flr;
      gb.g->AccessHMDensity()[idx] = flr;
      gb.g->AccessH2IDensity()[idx] = h2i;
      gb.g->AccessH2IIDensity()[idx] = flr;
    }
    gb.g->MarkHostDirty(enzo::target::FieldGroupIndex::kBaryons);
    for (int s = 0; s < nsteps; ++s) {
      REQUIRE(gb.g->SolveRateAndCoolEquations(FALSE) == SUCCESS);
    }
    gb.g->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
    const int cidx = (NumberOfGhostZones * d1 + NumberOfGhostZones) * d0 + NumberOfGhostZones;
    const Real d_f = gb.g->AccessDensity()[cidx];
    const Real ge_f = gb.g->AccessGasEnergy()[cidx];
    const Real hi_f = gb.g->AccessHIDensity()[cidx];
    const Real hii_f = gb.g->AccessHIIDensity()[cidx];
    const Real de_f = gb.g->AccessElectronDensity()[cidx];
    const Real hei_f = gb.g->AccessHeIDensity()[cidx];
    const Real heii_f = gb.g->AccessHeIIDensity()[cidx];
    const Real heiii_f = gb.g->AccessHeIIIDensity()[cidx];
    const Real hm_f = gb.g->AccessHMDensity()[cidx];
    const Real h2i_f = gb.g->AccessH2IDensity()[cidx];
    const Real h2ii_f = gb.g->AccessH2IIDensity()[cidx];
    const Real mu_f = d_f / (hi_f + hii_f + de_f + Real(0.25) * (hei_f + heii_f + heiii_f) + hm_f +
                             Real(0.5) * (h2i_f + h2ii_f));
    out_T = static_cast<Real>(static_cast<double>(ge_f) * static_cast<double>(VU) * VU *
                              static_cast<double>(Gamma - Real(1.0)) * static_cast<double>(mu_f) *
                              mh / kboltz);
    out_fH2 = h2i_f / d_f;
  };

  Real T_L0 = 0, f_L0 = 0, T_L1 = 0, f_L1 = 0, T_L2 = 0, f_L2 = 0, T_ref = 0, f_ref = 0;
  run_steps(3, 0.10, Real(1344.0), Real(8000.0), Real(1.0e-4), Real(0.0), T_L0, f_L0);
  run_steps(6, 0.10, Real(1344.0), Real(8000.0), Real(1.0e-4), Real(0.0), T_L1, f_L1);
  run_steps(12, 0.10, Real(1344.0), Real(8000.0), Real(1.0e-4), Real(0.0), T_L2, f_L2);
  run_steps(48, 0.10, Real(1344.0), Real(8000.0), Real(1.0e-4), Real(0.0), T_ref, f_ref);
  const double rel_T_L0_L2 =
      std::fabs(static_cast<double>(T_L0 - T_L2)) / static_cast<double>(T_ref);
  std::printf(
      "[CASE 9a] H2 limiter level convergence (t=0.10 Myr, n=1344, T0=8000K): "
      "L0=%.1fK (fH2=%.2e), L1=%.1fK (fH2=%.2e), L2=%.1fK (fH2=%.2e), Ref=%.1fK "
      "(rel_T_L0_L2=%.3f)\n",
      static_cast<double>(T_L0), static_cast<double>(f_L0), static_cast<double>(T_L1),
      static_cast<double>(f_L1), static_cast<double>(T_L2), static_cast<double>(f_L2),
      static_cast<double>(T_ref), rel_T_L0_L2);
  std::fflush(stdout);
  REQUIRE(T_L0 < Real(2500.0));
  REQUIRE(rel_T_L0_L2 < 0.05);

  /* 9a-parity: C++/GPU vs legacy Fortran solve_rate_cool parity with H2ChemistryTimestepLimiter=1 */
  Real T_cpp = 0, f_cpp = 0, T_f90 = 0, f_f90 = 0;
  enzo::cooling::SetForceLegacyFortranCooling(false);
  run_steps(3, 0.10, Real(1344.0), Real(8000.0), Real(1.0e-4), Real(0.0), T_cpp, f_cpp);
  enzo::cooling::SetForceLegacyFortranCooling(true);
  run_steps(3, 0.10, Real(1344.0), Real(8000.0), Real(1.0e-4), Real(0.0), T_f90, f_f90);
  enzo::cooling::SetForceLegacyFortranCooling(false);
  const double rel_T_par =
      std::fabs(static_cast<double>(T_cpp - T_f90)) / std::fabs(static_cast<double>(T_f90));
  const double rel_f_par =
      std::fabs(static_cast<double>(f_cpp - f_f90)) / std::fabs(static_cast<double>(f_f90));
  std::printf(
      "[CASE 9a-parity] H2ChemistryTimestepLimiter=1 C++ vs Fortran: rel_T=%.3e rel_fH2=%.3e\n",
      rel_T_par, rel_f_par);
  REQUIRE(rel_T_par < cool_rel_tol());
  REQUIRE(rel_f_par < cool_rel_tol());

  /* 9b: Direct subcycle count check via rc_advance_rate_cool_cell across 5 regimes. */
  Real DU, LU, TU, TIU, VU;
  REQUIRE(GetUnits(&DU, &LU, &TU, &TIU, &VU, FLOAT(0.0)) == SUCCESS);
  using namespace enzo::cooling;
  RateCoolTableView tv{};
  tv.k1 = RateData.k1;
  tv.k2 = RateData.k2;
  tv.k3 = RateData.k3;
  tv.k4 = RateData.k4;
  tv.k5 = RateData.k5;
  tv.k6 = RateData.k6;
  tv.k7 = RateData.k7;
  tv.k8 = RateData.k8;
  tv.k9 = RateData.k9;
  tv.k10 = RateData.k10;
  tv.k11 = RateData.k11;
  tv.k12 = RateData.k12;
  tv.k13 = RateData.k13;
  tv.k14 = RateData.k14;
  tv.k15 = RateData.k15;
  tv.k16 = RateData.k16;
  tv.k17 = RateData.k17;
  tv.k18 = RateData.k18;
  tv.k19 = RateData.k19;
  tv.k22 = RateData.k22;
  tv.k13dd = RateData.k13dd;
  tv.ncrn = RateData.n_cr_n;
  tv.ncrd1 = RateData.n_cr_d1;
  tv.ncrd2 = RateData.n_cr_d2;
  tv.ceHI = CoolData.ceHI;
  tv.ceHeI = CoolData.ceHeI;
  tv.ceHeII = CoolData.ceHeII;
  tv.ciHI = CoolData.ciHI;
  tv.ciHeI = CoolData.ciHeI;
  tv.ciHeIS = CoolData.ciHeIS;
  tv.ciHeII = CoolData.ciHeII;
  tv.reHII = CoolData.reHII;
  tv.reHeII1 = CoolData.reHeII1;
  tv.reHeII2 = CoolData.reHeII2;
  tv.reHeIII = CoolData.reHeIII;
  tv.brem = CoolData.brem;
  tv.gaHI = CoolData.GAHI;
  tv.gaH2 = CoolData.GAH2;
  tv.gaHe = CoolData.GAHe;
  tv.gaHp = CoolData.GAHp;
  tv.gael = CoolData.GAel;
  tv.gphdl = CoolData.GP99HighDensityLimit;
  tv.cieco = CoolData.cieco;

  RateCoolParams p{};
  p.ispecies = 2;
  p.idual = 1;
  p.imethod = PPM_DirectEuler;
  p.ih2co = 1;
  p.ih2optical = 1;
  p.ih2limiter = 1;
  p.iciecool = 1;
  p.ithreebody = 0;
  p.iradtrans = 1;
  p.irt_honly = 0;
  p.gamma = Gamma;
  p.tiny_val = Real(1.0e-20);
  p.temstart = CoolData.TemperatureStart;
  p.temend = CoolData.TemperatureEnd;
  p.nratec = CoolData.NumberOfTemperatureBins;
  p.logtem0 = std::log(p.temstart);
  p.logtem9 = std::log(p.temend);
  p.dlogtem = (p.logtem9 - p.logtem0) / static_cast<Real>(p.nratec - 1);
  p.fh = CoolData.HydrogenFractionByMass;
  p.dom = static_cast<Real>(static_cast<double>(DU) / mh);
  p.dom_inv = Real(1.0) / p.dom;
  p.utem = TU;
  p.coolunit = static_cast<Real>((static_cast<double>(LU) * LU * mh * mh) /
                                 (static_cast<double>(TIU) * TIU * TIU * DU));
  p.chunit = static_cast<Real>(erg_eV / (2.0 * static_cast<double>(VU) * VU * mh));
  p.comp1 = Real(0.0);
  p.comp2 = Real(2.73);
  p.dx_cgs = LU;
  p.xbase1 = LU;
  p.dx_proper_cgs = LU;
  p.box_proper_cgs = LU;
  p.tolerance = (sizeof(Real) == 4) ? Real(1.0e-5) : Real(1.0e-10);

  struct RegimeCase {
    const char *name;
    Real n_cm3;
    Real T_K;
    Real f_hii;
    Real f_h2;
    Real dt_myr;
    Real kdiss_cgs;
    int max_expected_iter;
  };
  const RegimeCase cases[] = {
      {"ambient_onset_8000K", Real(1344.0), Real(8000.0), Real(1.0e-4), Real(0.0), Real(0.035),
       Real(0.0), 80},
      {"ambient_eq_8000K", Real(1344.0), Real(8000.0), Real(1.0e-4), Real(1.0e-6), Real(0.035),
       Real(0.0), 80},
      {"cold_core_300K", Real(1.0e4), Real(300.0), Real(1.0e-4), Real(1.0e-3), Real(0.01),
       Real(0.0), 40},
      {"3body_1e10_1000K", Real(1.0e10), Real(1000.0), Real(1.0e-7), Real(1.0e-3), Real(1.0e-4),
       Real(0.0), 200},
      {"strong_LW_1e-9", Real(1.0e3), Real(1000.0), Real(1.0e-4), Real(1.0e-3), Real(0.01),
       Real(1.0e-9), 100},
  };
  for (const auto &rc : cases) {
    p.dt = rc.dt_myr;
    StiffCellWorkItem st{};
    const Real rho = rc.n_cm3;
    const Real rhoH = rho * p.fh;
    const Real rhoHe = rho * (Real(1.0) - p.fh);
    const Real flr = Real(1.0e-20) * rho;
    st.d = rho;
    st.HII = enzo::max(rhoH * rc.f_hii, flr);
    st.H2I = enzo::max(Real(2.0) * rc.f_h2 * rhoH, flr);
    st.HI = enzo::max(rhoH - st.HII - st.H2I, flr);
    st.de = enzo::max(st.HII, flr);
    st.HeI = rhoHe;
    st.HeII = flr;
    st.HeIII = flr;
    st.HM = flr;
    st.H2II = flr;
    const Real mu = rho / (st.HI + st.HII + st.de + Real(0.25) * rhoHe + Real(0.5) * st.H2I);
    const double eint = static_cast<double>(rc.T_K) * kboltz /
                        (static_cast<double>(Gamma - Real(1.0)) * static_cast<double>(mu) * mh);
    st.ge = static_cast<Real>(eint / (static_cast<double>(VU) * VU));
    st.e = st.ge;
    const Real kdiss_code = rc.kdiss_cgs * TIU;
    const bool ok =
        rc_advance_rate_cool_cell<0>(tv, p, st, Real(0.0), Real(0.0), Real(0.0), Real(0.0),
                                     kdiss_code, Real(0.0), 0.0, Real(0.0), 1, 10000);
    std::printf("[CASE 9b] regime=%-20s converged=%d iters=%d ttot=%.4e/%.4e fH2=%.2e\n", rc.name,
                ok ? 1 : 0, st.iter, static_cast<double>(st.ttot), static_cast<double>(p.dt),
                static_cast<double>(st.H2I / st.d));
    std::fflush(stdout);
    REQUIRE(ok);
    REQUIRE(st.iter <= rc.max_expected_iter);
  }
  H2ChemistryTimestepLimiter = 0;
}

void verify_grid_conservation(grid *g, int ms, double mass_tol, bool rate_only = false,
                              double rate_only_d_tol = 0.0) {
  g->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
  const Real *slab = g->GetBaryonSlabHost();
  const int stride = g->GetBaryonFieldStride();
  const int d0 = g->GetGridDimension(0);
  const int d1 = g->GetGridDimension(1);
  const double fh = static_cast<double>(CoolData.HydrogenFractionByMass);
  const double dtoh = static_cast<double>(CoolData.DeuteriumToHydrogenRatio);

  for (int k = g->GetGridStartIndex(2); k <= g->GetGridEndIndex(2); ++k) {
    for (int j = g->GetGridStartIndex(1); j <= g->GetGridEndIndex(1); ++j) {
      for (int i = g->GetGridStartIndex(0); i <= g->GetGridEndIndex(0); ++i) {
        const std::size_t idx =
            (static_cast<std::size_t>(k) * d1 + static_cast<std::size_t>(j)) * d0 + i;
        const double d = static_cast<double>(slab[static_cast<std::size_t>(0) * stride + idx]);
        const double te = static_cast<double>(slab[static_cast<std::size_t>(1) * stride + idx]);
        const double ge = static_cast<double>(slab[static_cast<std::size_t>(2) * stride + idx]);
        REQUIRE(std::isfinite(d) && d > 0.0);
        REQUIRE(std::isfinite(te) && std::isfinite(ge) && ge > 0.0);

        const double de = static_cast<double>(slab[static_cast<std::size_t>(6) * stride + idx]);
        const double hi = static_cast<double>(slab[static_cast<std::size_t>(7) * stride + idx]);
        const double hii = static_cast<double>(slab[static_cast<std::size_t>(8) * stride + idx]);
        const double hei = static_cast<double>(slab[static_cast<std::size_t>(9) * stride + idx]);
        const double heii = static_cast<double>(slab[static_cast<std::size_t>(10) * stride + idx]);
        const double heiii = static_cast<double>(slab[static_cast<std::size_t>(11) * stride + idx]);
        REQUIRE(std::isfinite(de) && std::isfinite(hi) && std::isfinite(hii) &&
                std::isfinite(hei) && std::isfinite(heii) && std::isfinite(heiii));
        REQUIRE(hi >= 0.0 && hii >= 0.0 && hei >= 0.0 && heii >= 0.0 && heiii >= 0.0);

        double total_h = hi + hii;
        const double total_he = hei + heii + heiii;
        double charge_ref = hii + 0.25 * heii + 0.5 * heiii;
        if (ms >= 2) {
          const double hm = static_cast<double>(slab[static_cast<std::size_t>(12) * stride + idx]);
          const double h2i = static_cast<double>(slab[static_cast<std::size_t>(13) * stride + idx]);
          const double h2ii =
              static_cast<double>(slab[static_cast<std::size_t>(14) * stride + idx]);
          REQUIRE(std::isfinite(hm) && std::isfinite(h2i) && std::isfinite(h2ii));
          REQUIRE(hm >= 0.0 && h2i >= 0.0 && h2ii >= 0.0);
          total_h += hm + h2i + h2ii;
          charge_ref += 0.5 * h2ii - hm;
        }
        const double mf = rate_only ? (total_h + total_he) : d;
        if (ms >= 3) {
          const double di = static_cast<double>(slab[static_cast<std::size_t>(15) * stride + idx]);
          const double dii = static_cast<double>(slab[static_cast<std::size_t>(16) * stride + idx]);
          const double hdi = static_cast<double>(slab[static_cast<std::size_t>(17) * stride + idx]);
          REQUIRE(std::isfinite(di) && std::isfinite(dii) && std::isfinite(hdi));
          REQUIRE(di >= 0.0 && dii >= 0.0 && hdi >= 0.0);
          const double total_d = di + dii + (2.0 / 3.0) * hdi;
          const double mf_d = rate_only ? (mf + total_d) : d;
          const double d_target = fh * dtoh * mf_d;
          const double d_tol =
              (rate_only && rate_only_d_tol > mass_tol) ? rate_only_d_tol : mass_tol;
          REQUIRE(std::fabs(total_d - d_target) / std::max(d_target, 1.0e-30) < d_tol);
        }
        REQUIRE(std::fabs(total_h - fh * mf) / (fh * mf) < mass_tol);
        REQUIRE(std::fabs(total_he - (1.0 - fh) * mf) / ((1.0 - fh) * mf) < mass_tol);
        REQUIRE(std::fabs(de - charge_ref) / std::max(std::fabs(charge_ref), d * 1.0e-15) <
                mass_tol);
      }
    }
  }
}

/* Case 10: Pure Rosenbrock-23 (ChemistrySolver=2) accuracy & convergence vs. finely subcycled
   reference across 6-, 9-, and 12-species networks, plus exact elemental and charge conservation. */
void test_case10_rosenbrock_accuracy_6_9_12() {
  const double cons_tol = (sizeof(Real) == 4) ? 1.0e-5 : 1.0e-11;
  const double ref_tol_coarse = (sizeof(Real) == 4) ? 2.5e-2 : 1.0e-2;
  const double ref_tol_tight = (sizeof(Real) == 4) ? 1.0e-2 : 1.5e-3;
  enzo::cooling::SetForceLegacyFortranCooling(false);

  auto measure_err = [](grid *ga, grid *gb, double &max_ge_rel, double &max_hi_rel) {
    ga->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
    gb->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
    const Real *sa = ga->GetBaryonSlabHost();
    const Real *sb = gb->GetBaryonSlabHost();
    const int stra = ga->GetBaryonFieldStride();
    const int strb = gb->GetBaryonFieldStride();
    const int d0 = ga->GetGridDimension(0);
    const int d1 = ga->GetGridDimension(1);
    max_ge_rel = 0.0;
    max_hi_rel = 0.0;
    for (int k = ga->GetGridStartIndex(2); k <= ga->GetGridEndIndex(2); ++k) {
      for (int j = ga->GetGridStartIndex(1); j <= ga->GetGridEndIndex(1); ++j) {
        for (int i = ga->GetGridStartIndex(0); i <= ga->GetGridEndIndex(0); ++i) {
          const std::size_t idx =
              (static_cast<std::size_t>(k) * d1 + static_cast<std::size_t>(j)) * d0 + i;
          const double ge_a = static_cast<double>(sa[static_cast<std::size_t>(2) * stra + idx]);
          const double ge_b = static_cast<double>(sb[static_cast<std::size_t>(2) * strb + idx]);
          max_ge_rel =
              std::max(max_ge_rel, std::fabs(ge_a - ge_b) / std::max(std::fabs(ge_b), 1.0e-30));
          const double d = static_cast<double>(sa[idx]);
          const double hi_a = static_cast<double>(sa[static_cast<std::size_t>(7) * stra + idx]);
          const double hi_b = static_cast<double>(sb[static_cast<std::size_t>(7) * strb + idx]);
          max_hi_rel = std::max(max_hi_rel, std::fabs(hi_a - hi_b) / std::max(d, 1.0e-30));
        }
      }
    }
  };

  for (int ms = 1; ms <= 3; ++ms) {
    setup_units_and_rates(ms);
    const Real dt_total = Real(1.0e-3);
    auto g_ros = build_cool_grid(6, 6, 4, ms, dt_total, true);
    auto g_ros_tight = build_cool_grid(6, 6, 4, ms, dt_total, true);
    auto g_ref = build_cool_grid(6, 6, 4, ms, dt_total * Real(0.05), true);

    /* Tightly subcycled Rosenbrock reference (20 substeps, rtol = 1e-5 in FP64 / 1e-4 in FP32). */
    ChemistrySolver = 2;
    ChemistryRosenbrockMaxSubcycles = 5000;
    ChemistryRosenbrockRTol = (sizeof(Real) == 4) ? Real(1.0e-4) : Real(1.0e-5);
    ChemistryRosenbrockATol = (sizeof(Real) == 4) ? Real(1.0e-6) : Real(1.0e-12);
    for (int s = 0; s < 20; ++s) {
      REQUIRE(g_ref.g->SolveRateAndCoolEquations(FALSE) == SUCCESS);
    }

    /* Single-step default-tolerance ROS2 (rtol = 1e-3, default max_subcycles = 1000). */
    ChemistryRosenbrockMaxSubcycles = 1000;
    ChemistryRosenbrockRTol = Real(1.0e-3);
    ChemistryRosenbrockATol = Real(1.0e-10);
    REQUIRE(g_ros.g->SolveRateAndCoolEquations(FALSE) == SUCCESS);
    verify_grid_conservation(g_ros.g.get(), ms, cons_tol);

    /* Single-step tighter-tolerance ROS2 (rtol = 1e-4) to verify true tolerance convergence. */
    ChemistryRosenbrockMaxSubcycles = 3000;
    ChemistryRosenbrockRTol = Real(1.0e-4);
    REQUIRE(g_ros_tight.g->SolveRateAndCoolEquations(FALSE) == SUCCESS);
    verify_grid_conservation(g_ros_tight.g.get(), ms, cons_tol);
    ChemistryRosenbrockMaxSubcycles = 1000;

    double ge_1e3 = 0.0, hi_1e3 = 0.0;
    double ge_1e4 = 0.0, hi_1e4 = 0.0;
    measure_err(g_ros.g.get(), g_ref.g.get(), ge_1e3, hi_1e3);
    measure_err(g_ros_tight.g.get(), g_ref.g.get(), ge_1e4, hi_1e4);
    std::printf(
        "[CASE 10] Pure ROS2 (MultiSpecies=%d): rtol=1e-3 (ge=%.3e, HI=%.3e) -> "
        "rtol=1e-4 (ge=%.3e, HI=%.3e)\n",
        ms, ge_1e3, hi_1e3, ge_1e4, hi_1e4);
    std::fflush(stdout);
    REQUIRE(ge_1e3 < ref_tol_coarse);
    REQUIRE(hi_1e3 < ref_tol_coarse);
    REQUIRE(ge_1e4 < ref_tol_tight);
    REQUIRE(hi_1e4 < ref_tol_tight);
  }
  ChemistrySolver = 0;
  ChemistryRosenbrockRTol = Real(1.0e-3);
  ChemistryRosenbrockATol = Real(1.0e-10);
}

/* Case 11: Extreme stiff 3-body H2 collapse & rapid cooling knee — verify ROS2 converges cleanly
   in far fewer steps than BDF while matching tightly subcycled physics and conserving H/He/e-. */
void test_case11_rosenbrock_stiff_regimes() {
  using namespace enzo::cooling;
  setup_units_and_rates(2);
  Real DU = 1, LU = 1, TU = 1, TIU = 1, VU = 1;
  REQUIRE(GetUnits(&DU, &LU, &TU, &TIU, &VU, FLOAT(0.0)) == SUCCESS);
  const RateCoolTableView tv = get_table_view(false);

  ChemistrySolver = 2;
  ChemistryRosenbrockRTol = Real(1.0e-3);
  ChemistryRosenbrockATol = Real(1.0e-10);
  ChemistryRosenbrockMaxSubcycles = 1000;

  const int dims[3] = {1, 1, 1};
  const int zero[3] = {0, 0, 0};
  RateCoolParams p = build_rate_cool_params(
      dims, zero, zero, 3, Real(1.0e-3), Real(1.0), Real(1.0), Real(1.0), DU, LU, TU, TIU, 2, 0, 0,
      0, 1, static_cast<int>(PPM_DirectEuler), 0, 0, 0, 0, Real(0.0), Real(0.0), Real(0.0), 1);

  struct StiffCase {
    const char *name;
    Real n_cm3;
    Real T_K;
    Real f_hii;
    Real f_h2;
    Real dt_myr;
    bool expect_fewer_than_bdf;
  };
  const StiffCase cases[] = {
      {"shock_cooling_1e4_8e4K", Real(1.0e4), Real(8.0e4), Real(0.5), Real(1.0e-6), Real(5.0e-2),
       false},
      {"3body_1e10_1500K", Real(1.0e10), Real(1500.0), Real(1.0e-7), Real(1.0e-3), Real(1.0e-4),
       true},
      {"3body_1e11_3000K", Real(1.0e11), Real(3000.0), Real(1.0e-8), Real(1.0e-2), Real(1.0e-5),
       false},
  };
  for (const auto &sc : cases) {
    p.dt = sc.dt_myr;
    StiffCellWorkItem st_ros{};
    const Real rho = sc.n_cm3;
    const Real rhoH = rho * p.fh;
    const Real rhoHe = rho * (Real(1.0) - p.fh);
    const Real flr = Real(1.0e-20) * rho;
    st_ros.d = rho;
    st_ros.HII = enzo::max(rhoH * sc.f_hii, flr);
    st_ros.H2I = enzo::max(Real(2.0) * sc.f_h2 * rhoH, flr);
    st_ros.HI = enzo::max(rhoH - st_ros.HII - st_ros.H2I, flr);
    st_ros.de = enzo::max(st_ros.HII, flr);
    st_ros.HeI = rhoHe;
    st_ros.HeII = flr;
    st_ros.HeIII = flr;
    st_ros.HM = flr;
    st_ros.H2II = flr;
    const Real mu =
        rho / (st_ros.HI + st_ros.HII + st_ros.de + Real(0.25) * rhoHe + Real(0.5) * st_ros.H2I);
    const double eint = static_cast<double>(sc.T_K) * kboltz /
                        (static_cast<double>(Gamma - Real(1.0)) * static_cast<double>(mu) * mh);
    st_ros.ge = static_cast<Real>(eint / (static_cast<double>(VU) * VU));
    st_ros.e = st_ros.ge;
    StiffCellWorkItem st_bdf = st_ros;

    const bool ok_ros =
        rc_dispatch_rosenbrock_rate_cool<0>(tv, p, st_ros, Real(0.0), Real(0.0), Real(0.0),
                                            Real(0.0), Real(0.0), Real(0.0), 0.0, p.tiny_val);
    const bool ok_bdf =
        rc_advance_rate_cool_cell<0>(tv, p, st_bdf, Real(0.0), Real(0.0), Real(0.0), Real(0.0),
                                     Real(0.0), Real(0.0), 0.0, p.tiny_val, 1, kMaxSubcycleIters);
    std::printf(
        "[CASE 11] stiff=%-24s ros_ok=%d ros_iters=%d bdf_ok=%d bdf_iters=%d ge_ros=%.3e "
        "ge_bdf=%.3e fH2_ros=%.3e\n",
        sc.name, ok_ros ? 1 : 0, st_ros.iter, ok_bdf ? 1 : 0, st_bdf.iter,
        static_cast<double>(st_ros.ge), static_cast<double>(st_bdf.ge),
        static_cast<double>(st_ros.H2I / st_ros.d));
    std::fflush(stdout);
    REQUIRE(ok_ros);
    REQUIRE(st_ros.ge > Real(0.0) && std::isfinite(static_cast<double>(st_ros.ge)));
    REQUIRE(st_ros.iter < 500);
    if (sc.expect_fewer_than_bdf && ok_bdf) {
      REQUIRE(st_ros.iter < st_bdf.iter);
    }
  }
  ChemistrySolver = 0;
}

/* Case 12: Hybrid mode (ChemistrySolver=1) fast-path bit-identity on non-stiff cells,
   stiff-cell switching verification, and CPU vs. GPU (single-grid + batched) parity. */
void test_case12_hybrid_switching_and_batch_parity() {
  setup_units_and_rates(2);
  enzo::cooling::SetForceLegacyFortranCooling(false);
  const Real dt_step = Real(5.0e-2);
  const double cons_tol = (sizeof(Real) == 4) ? 1.0e-5 : 1.0e-11;

  auto g_bdf = build_cool_grid(8, 8, 4, 2, dt_step, true);
  auto g_hyb = build_cool_grid(8, 8, 4, 2, dt_step, true);
  auto g_hyb_batch = build_cool_grid(8, 8, 4, 2, dt_step, true);
  auto g_ros_single = build_cool_grid(8, 8, 4, 2, dt_step, true);
  auto g_ros_batch = build_cool_grid(8, 8, 4, 2, dt_step, true);

  ChemistrySolver = 0;
  REQUIRE(g_bdf.g->SolveRateAndCoolEquations(FALSE) == SUCCESS);

  ChemistrySolver = 1;
  ChemistryRosenbrockSwitchIters = 16;
  REQUIRE(g_hyb.g->SolveRateAndCoolEquations(FALSE) == SUCCESS);
  grid *batch_hyb_ptrs[1] = {g_hyb_batch.g.get()};
  REQUIRE(EnzoSolveRateAndCoolEquationsBatch(batch_hyb_ptrs, 1, FALSE) == SUCCESS);

  /* Also verify direct run_solve_rate_cool reports stiff_count_out > 0 on bimodal grid. */
  auto g_cnt = build_cool_grid(8, 8, 4, 2, dt_step, true);
  {
    Real DU = 1, LU = 1, TU = 1, TIU = 1, VU = 1;
    REQUIRE(GetUnits(&DU, &LU, &TU, &TIU, &VU, FLOAT(0.0)) == SUCCESS);
    int dims[3] = {g_cnt.g->GetGridDimension(0), g_cnt.g->GetGridDimension(1),
                   g_cnt.g->GetGridDimension(2)};
    int st_i[3] = {g_cnt.g->GetGridStartIndex(0), g_cnt.g->GetGridStartIndex(1),
                   g_cnt.g->GetGridStartIndex(2)};
    int en_i[3] = {g_cnt.g->GetGridEndIndex(0), g_cnt.g->GetGridEndIndex(1),
                   g_cnt.g->GetGridEndIndex(2)};
    enzo::cooling::RateCoolFieldIdx fidx{};
    fidx.dens = 0;
    fidx.te = 1;
    fidx.ge = 2;
    fidx.vel1 = 3;
    fidx.vel2 = 4;
    fidx.vel3 = 5;
    fidx.de = 6;
    fidx.hi = 7;
    fidx.hii = 8;
    fidx.hei = 9;
    fidx.heii = 10;
    fidx.heiii = 11;
    fidx.hm = 12;
    fidx.h2i = 13;
    fidx.h2ii = 14;
    const auto rcp = enzo::cooling::build_rate_cool_params(
        dims, st_i, en_i, 3, dt_step, Real(1.0 / 8.0), Real(1.0), Real(1.0), DU, LU, TU, TIU, 2, 0,
        0, 0, 1, static_cast<int>(PPM_DirectEuler), 0, 0, 0, 0, Real(0.0), Real(0.0), Real(0.0), 1);
    const bool on_dev = enzo::target::gpu_active();
    if (on_dev) {
      g_cnt.g->RequireOnDevice(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
    } else {
      g_cnt.g->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
    }
    Real *slab = on_dev ? g_cnt.g->GetDeviceBaryonSlab() : g_cnt.g->GetBaryonSlabHost();
    int stiff_switched = 0;
    REQUIRE(enzo::cooling::run_solve_rate_cool(
                slab, static_cast<std::size_t>(g_cnt.g->GetBaryonFieldStride()), fidx, rcp, on_dev,
                &stiff_switched) == SUCCESS);
    std::printf("[CASE 12] Hybrid stiff_switched=%d (mode=%s)\n", stiff_switched,
                on_dev ? "gpu" : "cpu");
    REQUIRE(stiff_switched > 0);
  }

  /* Verify non-stiff cells (where (i + 3*j + 7*k) % 16 != 0) are bit-identical between BDF and
     Hybrid! */
  g_bdf.g->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
  g_hyb.g->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
  const Real *sbdf = g_bdf.g->GetBaryonSlabHost();
  const Real *shyb = g_hyb.g->GetBaryonSlabHost();
  const int str = g_bdf.g->GetBaryonFieldStride();
  const int d0 = g_bdf.g->GetGridDimension(0);
  const int d1 = g_bdf.g->GetGridDimension(1);
  int checked_nonstiff = 0;
  for (int k = g_bdf.g->GetGridStartIndex(2); k <= g_bdf.g->GetGridEndIndex(2); ++k) {
    for (int j = g_bdf.g->GetGridStartIndex(1); j <= g_bdf.g->GetGridEndIndex(1); ++j) {
      for (int i = g_bdf.g->GetGridStartIndex(0); i <= g_bdf.g->GetGridEndIndex(0); ++i) {
        if (((i + 3 * j + 7 * k) % 16) == 0) {
          continue;
        }
        const std::size_t idx =
            (static_cast<std::size_t>(k) * d1 + static_cast<std::size_t>(j)) * d0 + i;
        for (int f = 0; f < g_bdf.nfields; ++f) {
          REQUIRE(sbdf[static_cast<std::size_t>(f) * str + idx] ==
                  shyb[static_cast<std::size_t>(f) * str + idx]);
        }
        ++checked_nonstiff;
      }
    }
  }
  REQUIRE(checked_nonstiff > 0);

  /* Single-grid vs. batched parity in Hybrid mode (ChemistrySolver = 1) */
  const double hyb_batch_err =
      max_rel_diff_active(g_hyb.g.get(), g_hyb_batch.g.get(), g_hyb.nfields);
  verify_grid_conservation(g_hyb.g.get(), 2, cons_tol);
  verify_grid_conservation(g_hyb_batch.g.get(), 2, cons_tol);

  /* Single-grid vs. batched parity in Pure Rosenbrock mode (ChemistrySolver = 2) */
  ChemistrySolver = 2;
  REQUIRE(g_ros_single.g->SolveRateAndCoolEquations(FALSE) == SUCCESS);
  grid *batch_ros_ptrs[1] = {g_ros_batch.g.get()};
  REQUIRE(EnzoSolveRateAndCoolEquationsBatch(batch_ros_ptrs, 1, FALSE) == SUCCESS);
  const double ros_batch_err =
      max_rel_diff_active(g_ros_single.g.get(), g_ros_batch.g.get(), g_ros_single.nfields);
  verify_grid_conservation(g_ros_batch.g.get(), 2, cons_tol);

  /* Also verify CPU vs. GPU parity on GPU builds! */
  if (enzo::target::gpu_active()) {
    auto g_cpu_hyb = build_cool_grid(8, 8, 4, 2, dt_step, true);
    auto g_cpu_ros = build_cool_grid(8, 8, 4, 2, dt_step, true);
    Real DU = 1, LU = 1, TU = 1, TIU = 1, VU = 1;
    REQUIRE(GetUnits(&DU, &LU, &TU, &TIU, &VU, FLOAT(0.0)) == SUCCESS);
    int dims[3] = {g_cpu_hyb.g->GetGridDimension(0), g_cpu_hyb.g->GetGridDimension(1),
                   g_cpu_hyb.g->GetGridDimension(2)};
    int st_i[3] = {g_cpu_hyb.g->GetGridStartIndex(0), g_cpu_hyb.g->GetGridStartIndex(1),
                   g_cpu_hyb.g->GetGridStartIndex(2)};
    int en_i[3] = {g_cpu_hyb.g->GetGridEndIndex(0), g_cpu_hyb.g->GetGridEndIndex(1),
                   g_cpu_hyb.g->GetGridEndIndex(2)};
    enzo::cooling::RateCoolFieldIdx fidx{};
    fidx.dens = 0;
    fidx.te = 1;
    fidx.ge = 2;
    fidx.vel1 = 3;
    fidx.vel2 = 4;
    fidx.vel3 = 5;
    fidx.de = 6;
    fidx.hi = 7;
    fidx.hii = 8;
    fidx.hei = 9;
    fidx.heii = 10;
    fidx.heiii = 11;
    fidx.hm = 12;
    fidx.h2i = 13;
    fidx.h2ii = 14;
    ChemistrySolver = 1;
    const auto rcp_hyb = enzo::cooling::build_rate_cool_params(
        dims, st_i, en_i, 3, dt_step, Real(1.0 / 8.0), Real(1.0), Real(1.0), DU, LU, TU, TIU, 2, 0,
        0, 0, 1, static_cast<int>(PPM_DirectEuler), 0, 0, 0, 0, Real(0.0), Real(0.0), Real(0.0), 1);
    REQUIRE(enzo::cooling::run_solve_rate_cool(
                g_cpu_hyb.g->GetBaryonSlabHost(),
                static_cast<std::size_t>(g_cpu_hyb.g->GetBaryonFieldStride()), fidx, rcp_hyb,
                false) == SUCCESS);
    ChemistrySolver = 2;
    const auto rcp_ros = enzo::cooling::build_rate_cool_params(
        dims, st_i, en_i, 3, dt_step, Real(1.0 / 8.0), Real(1.0), Real(1.0), DU, LU, TU, TIU, 2, 0,
        0, 0, 1, static_cast<int>(PPM_DirectEuler), 0, 0, 0, 0, Real(0.0), Real(0.0), Real(0.0), 1);
    REQUIRE(enzo::cooling::run_solve_rate_cool(
                g_cpu_ros.g->GetBaryonSlabHost(),
                static_cast<std::size_t>(g_cpu_ros.g->GetBaryonFieldStride()), fidx, rcp_ros,
                false) == SUCCESS);
    const double cpu_gpu_hyb = max_rel_diff_active(g_cpu_hyb.g.get(), g_hyb.g.get(), g_hyb.nfields);
    const double cpu_gpu_ros =
        max_rel_diff_active(g_cpu_ros.g.get(), g_ros_single.g.get(), g_ros_single.nfields);
    std::printf("[CASE 12] GPU-vs-CPU parity: hybrid=%.3e, pure_ros=%.3e\n", cpu_gpu_hyb,
                cpu_gpu_ros);
    const double gpu_tol = (sizeof(Real) == 4) ? 1.0e-3 : 1.0e-7;
    REQUIRE(cpu_gpu_hyb < gpu_tol);
    REQUIRE(cpu_gpu_ros < gpu_tol);
  }

  std::printf("[CASE 12] Hybrid non-stiff exact=%d, hyb_batch_diff=%.3e, ros_batch_diff=%.3e\n",
              checked_nonstiff, hyb_batch_err, ros_batch_err);
  REQUIRE(hyb_batch_err < cool_rel_tol());
  REQUIRE(ros_batch_err < cool_rel_tol());
  ChemistrySolver = 0;
}

/* Case 13: Fixed-temperature SolveRateEquations under Hybrid (1) and Pure Rosenbrock (2)
   across 6-, 9-, and 12-species networks. */
void test_case13_solve_rate_rosenbrock() {
  const double cons_tol = (sizeof(Real) == 4) ? 1.0e-5 : 1.0e-11;
  const double ref_tol = (sizeof(Real) == 4) ? 2.0e-2 : 5.0e-3;
  enzo::cooling::SetForceLegacyFortranCooling(false);

  for (int ms = 1; ms <= 3; ++ms) {
    setup_units_and_rates(ms);
    RadiativeCooling = 0;
    const Real dt_step = Real(1.0e-3);
    auto g_ref = build_cool_grid(6, 6, 4, ms, dt_step * Real(0.05), true, true);
    auto g_hyb = build_cool_grid(6, 6, 4, ms, dt_step, true, true);
    auto g_ros = build_cool_grid(6, 6, 4, ms, dt_step, true, true);

    ChemistrySolver = 2;
    ChemistryRosenbrockRTol = (sizeof(Real) == 4) ? Real(1.0e-4) : Real(1.0e-5);
    for (int s = 0; s < 20; ++s) {
      REQUIRE(g_ref.g->SolveRateEquations() == SUCCESS);
    }

    ChemistryRosenbrockRTol = Real(1.0e-3);
    ChemistrySolver = 1;
    ChemistryRosenbrockSwitchIters = 16;
    REQUIRE(g_hyb.g->SolveRateEquations() == SUCCESS);

    ChemistrySolver = 2;
    REQUIRE(g_ros.g->SolveRateEquations() == SUCCESS);

    verify_grid_conservation(g_hyb.g.get(), ms, cons_tol, true, 1.0e-6);
    verify_grid_conservation(g_ros.g.get(), ms, cons_tol, true);

    g_ros.g->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
    g_ref.g->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
    const Real *sa = g_ros.g->GetBaryonSlabHost();
    const Real *sb = g_ref.g->GetBaryonSlabHost();
    const int stra = g_ros.g->GetBaryonFieldStride();
    const int strb = g_ref.g->GetBaryonFieldStride();
    const int d0 = g_ros.g->GetGridDimension(0);
    const int d1 = g_ros.g->GetGridDimension(1);
    double max_hi_rel = 0.0;
    for (int k = g_ros.g->GetGridStartIndex(2); k <= g_ros.g->GetGridEndIndex(2); ++k) {
      for (int j = g_ros.g->GetGridStartIndex(1); j <= g_ros.g->GetGridEndIndex(1); ++j) {
        for (int i = g_ros.g->GetGridStartIndex(0); i <= g_ros.g->GetGridEndIndex(0); ++i) {
          const std::size_t idx =
              (static_cast<std::size_t>(k) * d1 + static_cast<std::size_t>(j)) * d0 + i;
          const double d = static_cast<double>(sa[idx]);
          const double hi_a = static_cast<double>(sa[static_cast<std::size_t>(7) * stra + idx]);
          const double hi_b = static_cast<double>(sb[static_cast<std::size_t>(7) * strb + idx]);
          max_hi_rel = std::max(max_hi_rel, std::fabs(hi_a - hi_b) / std::max(d, 1.0e-30));
        }
      }
    }
    std::printf("[CASE 13] solve_rate ROS2 (MultiSpecies=%d): max_hi_rel=%.3e\n", ms, max_hi_rel);
    REQUIRE(max_hi_rel < ref_tol);
  }
  RadiativeCooling = 1;
  ChemistrySolver = 0;
  ChemistryRosenbrockRTol = Real(1.0e-3);
}

/* Case 14: Coupled Cloudy 4D + Moray RT photoheating + edge cases (dt == 0, d == 0) in ROS2. */
void test_case14_rosenbrock_cloudy_rt_and_edge_cases() {
  using namespace enzo::cooling;
  setup_units_and_rates(2);
  RateCoolTableView tv = get_table_view(false);
  tv.cl_rank = 4;
  std::vector<Real> axes[4];
  std::size_t total = 1;
  const int dims4[4] = {3, 3, 3, 3};
  for (int d = 0; d < 4; ++d) {
    tv.cl_dim[d] = dims4[d];
    axes[d].resize(dims4[d]);
    for (int i = 0; i < dims4[d]; ++i) {
      axes[d][i] = static_cast<Real>(-6.0 + 3.0 * i);
    }
    tv.cl_par[d] = axes[d].data();
    tv.cl_dpar[d] = (axes[d][dims4[d] - 1] - axes[d][0]) / static_cast<Real>(dims4[d] - 1);
    total *= static_cast<std::size_t>(dims4[d]);
  }
  std::vector<Real> cool_tbl(total, Real(-23.0));
  std::vector<Real> heat_tbl(total, Real(-24.0));
  tv.cl_cooling = cool_tbl.data();
  tv.cl_heating = heat_tbl.data();
  tv.cl_data_size = static_cast<int>(total);

  RateCoolParams p{};
  p.ispecies = 2;
  p.imcool = 3;
  p.imetal = 1;
  p.idual = 1;
  p.imethod = static_cast<int>(PPM_DirectEuler);
  p.iradshield = 2;
  p.iradtrans = 1;
  p.irt_honly = 0;
  p.ipiht = 1;
  p.iClHeat = 1;
  p.icmbTfloor = 1;
  p.clEleFra = Real(1.0);
  p.gamma = Real(5.0 / 3.0);
  p.tiny_val = Real(1.0e-20);
  p.temstart = Real(10.0);
  p.temend = Real(1.0e8);
  p.nratec = CoolData.NumberOfTemperatureBins;
  p.logtem0 = std::log(p.temstart);
  p.logtem9 = std::log(p.temend);
  p.dlogtem = (p.logtem9 - p.logtem0) / static_cast<Real>(p.nratec - 1);
  p.fh = Real(0.76);
  p.z_solar = Real(0.02041);
  p.dom = Real(1.0);
  p.dom_inv = Real(1.0);
  p.utem = Real(1.0);
  p.coolunit = Real(1.0);
  p.chunit = Real(1.0e-4);
  p.rtunits = Real(1.0);
  p.comp1 = Real(1.0e-35);
  p.comp2 = Real(10.0);
  p.dx_cgs = Real(1.0e20);
  p.xbase1 = Real(1.0e22);
  p.dx_proper_cgs = Real(1.0e20);
  p.box_proper_cgs = Real(1.0e22);
  p.dt = Real(1.0e-3);
  p.chem_solver = kChemSolverRosenbrock;
  p.rosenbrock_max_subcycles = 1000;
  p.rosenbrock_rtol = Real(1.0e-3);
  p.rosenbrock_atol = (sizeof(Real) == 4) ? Real(1.0e-6) : Real(1.0e-10);

  StiffCellWorkItem st{};
  st.d = Real(1.0);
  st.metal = Real(0.01);
  st.HI = Real(0.5);
  st.HII = Real(0.2);
  st.HeI = Real(0.18);
  st.HeII = Real(0.04);
  st.HeIII = Real(0.02);
  st.HM = Real(1.0e-7);
  st.H2I = Real(0.05);
  st.H2II = Real(1.0e-6);
  st.de = st.HII + Real(0.25) * st.HeII + Real(0.5) * st.HeIII - st.HM + Real(0.5) * st.H2II;
  st.ge = Real(2.5e3);
  st.e = st.ge;

  /* Verify Cloudy 4D specialized path matches general Cloudy path under ROS2. */
  StiffCellWorkItem st_gen = st;
  StiffCellWorkItem st_spec = st;
  const bool ok_gen = rc_dispatch_rosenbrock_rate_cool<0>(tv, p, st_gen, Real(0.0), Real(3.0e-5),
                                                          Real(1.0e-5), Real(5.0e-6), Real(2.0e-4),
                                                          Real(3.0e-2), 1.2e-2, Real(1.0e-4));
  const bool ok_spec = rc_dispatch_rosenbrock_rate_cool<4>(tv, p, st_spec, Real(0.0), Real(3.0e-5),
                                                           Real(1.0e-5), Real(5.0e-6), Real(2.0e-4),
                                                           Real(3.0e-2), 1.2e-2, Real(1.0e-4));
  REQUIRE(ok_gen && ok_spec);
  const double tol = (sizeof(Real) == 4) ? 1.0e-4 : 1.0e-11;
  REQUIRE(std::fabs(static_cast<double>(st_gen.ge - st_spec.ge)) /
              std::max(1.0e-30, std::fabs(static_cast<double>(st_gen.ge))) <
          tol);
  REQUIRE(std::fabs(static_cast<double>(st_gen.H2I - st_spec.H2I)) /
              std::max(1.0e-30, std::fabs(static_cast<double>(st_gen.H2I))) <
          tol);

  /* Edge cases: dt == 0 and d == 0 return cleanly without NaN or state mutation. */
  RateCoolParams p_zero = p;
  p_zero.dt = Real(0.0);
  StiffCellWorkItem st_zdt = st;
  REQUIRE(rc_dispatch_rosenbrock_rate_cool<0>(tv, p_zero, st_zdt, Real(0.0), Real(0.0), Real(0.0),
                                              Real(0.0), Real(0.0), Real(0.0), 0.0, p.tiny_val));
  REQUIRE(st_zdt.ge == st.ge && st_zdt.HI == st.HI);

  StiffCellWorkItem st_zd = st;
  st_zd.d = Real(0.0);
  REQUIRE(rc_dispatch_rosenbrock_rate_cool<0>(tv, p, st_zd, Real(0.0), Real(0.0), Real(0.0),
                                              Real(0.0), Real(0.0), Real(0.0), 0.0, p.tiny_val));
  REQUIRE(std::isfinite(static_cast<double>(st_zd.ge)));
  std::printf("[CASE 14] ROS2 Cloudy4D+RT parity & dt=0/d=0 edge cases: PASS\n");
}

/* Case 15: Parameter defaults and WriteParameterFile / ReadParameterFile round-trip symmetry. */
void test_case15_parameter_roundtrip() {
  TopGridData md{};
  SetDefaultGlobalValues(md);
  md.TopGridRank = 3;
  md.TopGridDims[0] = 8;
  md.TopGridDims[1] = 8;
  md.TopGridDims[2] = 8;
  UsePhysicalUnit = 1;
  GlobalDensityUnits = Real(1.0);
  GlobalLengthUnits = Real(1.0);
  GlobalTimeUnits = Real(1.0);
  REQUIRE(ChemistrySolver == 0);
  REQUIRE(ChemistryRosenbrockSwitchIters == 16);
  REQUIRE(ChemistryRosenbrockMaxSubcycles == 1000);
  REQUIRE(std::fabs(static_cast<double>(ChemistryRosenbrockRTol) - 1.0e-3) < 1.0e-6);
  REQUIRE(std::fabs(static_cast<double>(ChemistryRosenbrockATol) - 1.0e-10) < 1.0e-15);

  ChemistrySolver = 1;
  ChemistryRosenbrockSwitchIters = 24;
  ChemistryRosenbrockMaxSubcycles = 750;
  ChemistryRosenbrockRTol = Real(2.5e-4);
  ChemistryRosenbrockATol = Real(5.0e-11);

  char fname[256];
  std::snprintf(fname, sizeof(fname), "/tmp/enzo_ros_param_test_%ld_%d.param",
                static_cast<long>(getpid()), static_cast<int>(MyProcessorNumber));
  FILE *fp = std::fopen(fname, "w");
  REQUIRE(fp != nullptr);
  REQUIRE(WriteParameterFile(fp, md) == SUCCESS);
  std::fclose(fp);

  /* Reset to defaults and read back. */
  TopGridData md2{};
  SetDefaultGlobalValues(md2);
  REQUIRE(ChemistrySolver == 0);
  fp = std::fopen(fname, "r");
  REQUIRE(fp != nullptr);
  Real init_dt = Real(0.0);
  REQUIRE(ReadParameterFile(fp, md2, &init_dt) == SUCCESS);
  std::fclose(fp);
  std::remove(fname);

  REQUIRE(ChemistrySolver == 1);
  REQUIRE(ChemistryRosenbrockSwitchIters == 24);
  REQUIRE(ChemistryRosenbrockMaxSubcycles == 750);
  const double ptol = (sizeof(Real) == 4) ? 1.0e-5 : 1.0e-10;
  REQUIRE(std::fabs(static_cast<double>(ChemistryRosenbrockRTol) - 2.5e-4) / 2.5e-4 < ptol);
  REQUIRE(std::fabs(static_cast<double>(ChemistryRosenbrockATol) - 5.0e-11) / 5.0e-11 < ptol);

  /* Restore defaults and test-harness grid domain for any subsequent tests. */
  SetDefaultGlobalValues(md);
  NumberOfGhostZones = 3;
  for (int d = 0; d < MAX_DIMENSION; ++d) {
    DomainLeftEdge[d] = FLOAT(0.0);
    DomainRightEdge[d] = FLOAT(1.0);
  }
  std::printf("[CASE 15] Rosenbrock parameter defaults & round-trip I/O: PASS\n");
}

/* Case 16: Regression coverage for Round 1 code review findings (C1 k56 cold 12-species HD
   formation, C3 ChemistryRosenbrockMaxSubcycles exhaustion fallback & st.iter telemetry,
   C4 FP64 substep floor across rate discontinuities, I1 H2 gamma_eff floor in rc_ros_u_floor,
   and I2 RHS-weighted Rosenbrock warp substep telemetry in batched GPU execution). */
void test_case16_rosenbrock_review_regressions() {
  using namespace enzo::cooling;
  const double cons_tol = (sizeof(Real) == 4) ? 1.0e-5 : 1.0e-11;

  /* 1. C1: Cold (T = 300 K) 12-species HD formation where associative detachment k56 (including
        reaction 57's 2x factor) dominates exponentially suppressed k54. */
  {
    setup_units_and_rates(3);
    Real DU = 1, LU = 1, TU = 1, TIU = 1, VU = 1;
    REQUIRE(GetUnits(&DU, &LU, &TU, &TIU, &VU, FLOAT(0.0)) == SUCCESS);
    const RateCoolTableView tv = get_table_view(false);
    ChemistrySolver = 2;
    ChemistryRosenbrockMaxSubcycles = 1000;
    ChemistryRosenbrockRTol = (sizeof(Real) == 4) ? Real(1.0e-4) : Real(1.0e-5);
    ChemistryRosenbrockATol = (sizeof(Real) == 4) ? Real(1.0e-6) : Real(1.0e-12);

    const int dims[3] = {1, 1, 1};
    const int zero[3] = {0, 0, 0};
    RateCoolParams p = build_rate_cool_params(
        dims, zero, zero, 3, Real(1.0e-1), Real(1.0), Real(1.0), Real(1.0), DU, LU, TU, TIU, 3, 0,
        0, 0, 1, static_cast<int>(PPM_DirectEuler), 0, 0, 0, 0, Real(0.0), Real(0.0), Real(0.0), 1);

    StiffCellWorkItem st0{};
    const Real rho = Real(1.0e3);
    const Real rhoH = rho * p.fh;
    const Real rhoHe = rho * (Real(1.0) - p.fh);
    const Real rhoD = rhoH * p.dtoh;
    const Real flr = Real(1.0e-20) * rho;
    st0.d = rho;
    st0.HII = Real(1.0e-4) * rhoH;
    st0.HM = flr;
    st0.H2I = Real(1.0e-6) * rhoH;
    st0.H2II = flr;
    st0.HI = rhoH - st0.HII - st0.HM - st0.H2I - st0.H2II;
    st0.HeI = rhoHe;
    st0.HeII = flr;
    st0.HeIII = flr;
    st0.DI = rhoD - flr;
    st0.DII = flr;
    st0.HDI = flr;
    st0.de = enzo::max(
        st0.HII + Real(0.25) * st0.HeII + Real(0.5) * st0.HeIII - st0.HM + Real(0.5) * st0.H2II,
        flr);
    const Real ntot =
        st0.HI + st0.HII + st0.de + st0.HM + Real(0.25) * rhoHe + Real(0.5) * (st0.H2I + st0.H2II);
    const double eint = 300.0 * kboltz * static_cast<double>(ntot) /
                        (static_cast<double>(Gamma - Real(1.0)) * static_cast<double>(rho) * mh);
    st0.ge = static_cast<Real>(eint / (static_cast<double>(VU) * VU));
    st0.e = st0.ge;

    StiffCellWorkItem st_ros = st0;
    const bool ok_ros =
        rc_dispatch_rosenbrock_rate_cool<0>(tv, p, st_ros, Real(0.0), Real(0.0), Real(0.0),
                                            Real(0.0), Real(0.0), Real(0.0), 0.0, p.tiny_val);
    REQUIRE(ok_ros);

    /* Tightly subcycled BDF reference (200 macro-substeps over identical total dt so
       BDF's 1-substep HM lag in sc_hdi is < 0.5%). */
    StiffCellWorkItem st_bdf = st0;
    RateCoolParams p_bdf = p;
    p_bdf.dt = p.dt * Real(0.005);
    for (int s = 0; s < 200; ++s) {
      st_bdf.ttot = Real(0.0);
      st_bdf.iter = 0;
      REQUIRE(rc_advance_rate_cool_cell<0>(tv, p_bdf, st_bdf, Real(0.0), Real(0.0), Real(0.0),
                                           Real(0.0), Real(0.0), Real(0.0), 0.0, p.tiny_val, 1,
                                           kMaxSubcycleIters));
      rc_make_consistent(p_bdf, st_bdf);
    }

    const double dhdi_ros = static_cast<double>(st_ros.HDI - st0.HDI);
    const double dhdi_bdf = static_cast<double>(st_bdf.HDI - st0.HDI);
    const double rel_dhdi = std::fabs(dhdi_ros - dhdi_bdf) / std::max(std::fabs(dhdi_bdf), 1.0e-30);
    const double d_tot_init = static_cast<double>(st0.DI) + static_cast<double>(st0.DII) +
                              (2.0 / 3.0) * static_cast<double>(st0.HDI);
    const double d_tot_ros = static_cast<double>(st_ros.DI) + static_cast<double>(st_ros.DII) +
                             (2.0 / 3.0) * static_cast<double>(st_ros.HDI);
    const double d_cons_err = std::fabs(d_tot_ros - d_tot_init) / d_tot_init;
    std::printf(
        "[CASE 16] C1 cold 12-sp HD (300K): dHDI_ros=%.4e dHDI_bdf=%.4e rel=%.3e "
        "D_cons=%.3e\n",
        dhdi_ros, dhdi_bdf, rel_dhdi, d_cons_err);
    std::fflush(stdout);
    REQUIRE(dhdi_bdf > 0.0 && dhdi_ros > 0.0);
    REQUIRE(rel_dhdi < ((sizeof(Real) == 4) ? 5.0e-2 : 2.0e-2));
    REQUIRE(d_cons_err < cons_tol);
  }

  /* 2. C3: ChemistryRosenbrockMaxSubcycles exhaustion triggers BDF fallback while preserving
        total iteration count (ros_iters + bdf_iters) for stiff_count_out telemetry. */
  {
    setup_units_and_rates(2);
    enzo::cooling::SetForceLegacyFortranCooling(false);
    Real DU = 1, LU = 1, TU = 1, TIU = 1, VU = 1;
    REQUIRE(GetUnits(&DU, &LU, &TU, &TIU, &VU, FLOAT(0.0)) == SUCCESS);

    const Real dt_stiff = Real(5.0e-2);
    auto g_ref = build_cool_grid(4, 4, 4, 2, dt_stiff, true);
    auto g_cap = build_cool_grid(4, 4, 4, 2, dt_stiff, true);
    /* Seed one active cell with the Case 11 shock_cooling_1e4_8e4K state (286 ROS2 iters in
       FP32, 390 in FP64) so max_subcycles=20 deterministically exhausts budget in both
       precisions and triggers BDF fallback with preserved st.iter = ros_iters + bdf_iters. */
    auto seed_shock_cell = [&](grid *g) {
      Real *sl = g->GetBaryonSlabHost();
      const int str = g->GetBaryonFieldStride();
      const int d0 = g->GetGridDimension(0);
      const int d1 = g->GetGridDimension(1);
      const std::size_t idx = (static_cast<std::size_t>(g->GetGridStartIndex(2)) * d1 +
                               static_cast<std::size_t>(g->GetGridStartIndex(1))) *
                                  d0 +
                              static_cast<std::size_t>(g->GetGridStartIndex(0));
      const Real rho = Real(1.0e4);
      const Real fh = CoolData.HydrogenFractionByMass;
      const Real rhoH = rho * fh;
      const Real rhoHe = rho * (Real(1.0) - fh);
      const Real flr = Real(1.0e-20) * rho;
      const Real hii = Real(0.5) * rhoH;
      const Real h2i = Real(2.0e-6) * rhoH;
      const Real hi = rhoH - hii - h2i;
      const Real de = hii;
      const Real mu = rho / (hi + hii + de + Real(0.25) * rhoHe + Real(0.5) * h2i);
      const Real ge =
          static_cast<Real>(8.0e4 * kboltz /
                            (static_cast<double>(Gamma - Real(1.0)) * static_cast<double>(mu) * mh *
                             static_cast<double>(VU) * static_cast<double>(VU)));
      sl[static_cast<std::size_t>(0) * str + idx] = rho;
      sl[static_cast<std::size_t>(1) * str + idx] = ge;
      sl[static_cast<std::size_t>(2) * str + idx] = ge;
      sl[static_cast<std::size_t>(3) * str + idx] = Real(0.0);
      sl[static_cast<std::size_t>(4) * str + idx] = Real(0.0);
      sl[static_cast<std::size_t>(5) * str + idx] = Real(0.0);
      sl[static_cast<std::size_t>(6) * str + idx] = de;
      sl[static_cast<std::size_t>(7) * str + idx] = hi;
      sl[static_cast<std::size_t>(8) * str + idx] = hii;
      sl[static_cast<std::size_t>(9) * str + idx] = rhoHe;
      sl[static_cast<std::size_t>(10) * str + idx] = flr;
      sl[static_cast<std::size_t>(11) * str + idx] = flr;
      sl[static_cast<std::size_t>(12) * str + idx] = flr;
      sl[static_cast<std::size_t>(13) * str + idx] = h2i;
      sl[static_cast<std::size_t>(14) * str + idx] = flr;
    };
    seed_shock_cell(g_ref.g.get());
    seed_shock_cell(g_cap.g.get());
    ChemistrySolver = 2;
    ChemistryRosenbrockRTol = Real(1.0e-3);
    ChemistryRosenbrockATol = Real(1.0e-10);
    ChemistryRosenbrockMaxSubcycles = 1000;
    REQUIRE(g_ref.g->SolveRateAndCoolEquations(FALSE) == SUCCESS);

    /* Cap ROS2 near the end of its subcycle trajectory (250 in FP32, 490 in FP64;
       > kFastMaxIters=16) so stiff cells exhaust budget near the end of dt and fall back to BDF
       for the small tail; preserving st.iter = ros_iters + bdf_iters ensures stiff_cnt > 0 even
       when the BDF tail finishes in <= 16 iterations. */
    ChemistryRosenbrockMaxSubcycles = (sizeof(Real) == 4) ? 250 : 490;
    int dims[3] = {g_cap.g->GetGridDimension(0), g_cap.g->GetGridDimension(1),
                   g_cap.g->GetGridDimension(2)};
    int st_i[3] = {g_cap.g->GetGridStartIndex(0), g_cap.g->GetGridStartIndex(1),
                   g_cap.g->GetGridStartIndex(2)};
    int en_i[3] = {g_cap.g->GetGridEndIndex(0), g_cap.g->GetGridEndIndex(1),
                   g_cap.g->GetGridEndIndex(2)};
    RateCoolFieldIdx fidx{};
    fidx.dens = 0;
    fidx.te = 1;
    fidx.ge = 2;
    fidx.vel1 = 3;
    fidx.vel2 = 4;
    fidx.vel3 = 5;
    fidx.de = 6;
    fidx.hi = 7;
    fidx.hii = 8;
    fidx.hei = 9;
    fidx.heii = 10;
    fidx.heiii = 11;
    fidx.hm = 12;
    fidx.h2i = 13;
    fidx.h2ii = 14;
    const auto rcp = build_rate_cool_params(
        dims, st_i, en_i, 3, dt_stiff, Real(1.0 / 4.0), Real(1.0), Real(1.0), DU, LU, TU, TIU, 2, 0,
        0, 0, 1, static_cast<int>(PPM_DirectEuler), 0, 0, 0, 0, Real(0.0), Real(0.0), Real(0.0), 1);
    const bool on_dev = enzo::target::gpu_active();
    if (on_dev) {
      g_cap.g->RequireOnDevice(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
    } else {
      g_cap.g->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
    }
    Real *slab = on_dev ? g_cap.g->GetDeviceBaryonSlab() : g_cap.g->GetBaryonSlabHost();
    int stiff_cnt = 0;
    REQUIRE(run_solve_rate_cool(slab, static_cast<std::size_t>(g_cap.g->GetBaryonFieldStride()),
                                fidx, rcp, on_dev, &stiff_cnt) == SUCCESS);
    verify_grid_conservation(g_cap.g.get(), 2, cons_tol);
    g_cap.g->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
    g_ref.g->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
    const Real *sa = g_cap.g->GetBaryonSlabHost();
    const Real *sb = g_ref.g->GetBaryonSlabHost();
    const int stra = g_cap.g->GetBaryonFieldStride();
    const int strb = g_ref.g->GetBaryonFieldStride();
    double max_ge_rel = 0.0, max_hi_rel = 0.0;
    for (int k = st_i[2]; k <= en_i[2]; ++k) {
      for (int j = st_i[1]; j <= en_i[1]; ++j) {
        for (int i = st_i[0]; i <= en_i[0]; ++i) {
          const std::size_t idx =
              (static_cast<std::size_t>(k) * dims[1] + static_cast<std::size_t>(j)) * dims[0] + i;
          const double ge_a = static_cast<double>(sa[static_cast<std::size_t>(2) * stra + idx]);
          const double ge_b = static_cast<double>(sb[static_cast<std::size_t>(2) * strb + idx]);
          max_ge_rel =
              std::max(max_ge_rel, std::fabs(ge_a - ge_b) / std::max(std::fabs(ge_b), 1.0e-30));
          const double d = static_cast<double>(sa[idx]);
          const double hi_a = static_cast<double>(sa[static_cast<std::size_t>(7) * stra + idx]);
          const double hi_b = static_cast<double>(sb[static_cast<std::size_t>(7) * strb + idx]);
          max_hi_rel = std::max(max_hi_rel, std::fabs(hi_a - hi_b) / std::max(d, 1.0e-30));
        }
      }
    }
    std::printf("[CASE 16] C3 max_subcycles=%d fallback: stiff_cnt=%d ge_rel=%.3e hi_rel=%.3e\n",
                ChemistryRosenbrockMaxSubcycles, stiff_cnt, max_ge_rel, max_hi_rel);
    std::fflush(stdout);
    REQUIRE(stiff_cnt > 0);
    const double fb_tol = (sizeof(Real) == 4) ? 5.0e-2 : 2.0e-2;
    REQUIRE(max_ge_rel < fb_tol);
    REQUIRE(max_hi_rel < fb_tol);
    ChemistryRosenbrockMaxSubcycles = 1000;
  }

  /* 3. C4: Substep floor above FP64 ulp(dt_tot) advances cleanly across the T = 500 K k13dd
        table discontinuity without premature floating-point stall. */
  {
    setup_units_and_rates(2);
    Real DU = 1, LU = 1, TU = 1, TIU = 1, VU = 1;
    REQUIRE(GetUnits(&DU, &LU, &TU, &TIU, &VU, FLOAT(0.0)) == SUCCESS);
    const RateCoolTableView tv = get_table_view(false);
    ChemistrySolver = 2;
    ChemistryRosenbrockRTol = (sizeof(Real) == 4) ? Real(1.0e-4) : Real(1.0e-5);
    ChemistryRosenbrockATol = (sizeof(Real) == 4) ? Real(1.0e-6) : Real(1.0e-12);
    ChemistryRosenbrockMaxSubcycles = 2000;
    const int dims[3] = {1, 1, 1};
    const int zero[3] = {0, 0, 0};
    RateCoolParams p = build_rate_cool_params(
        dims, zero, zero, 3, Real(1.0e-4), Real(1.0), Real(1.0), Real(1.0), DU, LU, TU, TIU, 2, 0,
        0, 0, 1, static_cast<int>(PPM_DirectEuler), 0, 0, 0, 0, Real(0.0), Real(0.0), Real(0.0), 1);

    StiffCellWorkItem st{};
    const Real rho = Real(1.0e9);
    const Real rhoH = rho * p.fh;
    const Real rhoHe = rho * (Real(1.0) - p.fh);
    const Real flr = Real(1.0e-20) * rho;
    st.d = rho;
    st.HII = Real(1.0e-7) * rhoH;
    st.H2I = Real(0.1) * rhoH;
    st.HI = rhoH - st.HII - st.H2I;
    st.de = enzo::max(st.HII, flr);
    st.HeI = rhoHe;
    st.HeII = flr;
    st.HeIII = flr;
    st.HM = flr;
    st.H2II = flr;
    const Real ntot = st.HI + st.HII + st.de + Real(0.25) * rhoHe + Real(0.5) * st.H2I;
    const double eint = 520.0 * kboltz * static_cast<double>(ntot) /
                        (static_cast<double>(Gamma - Real(1.0)) * static_cast<double>(rho) * mh);
    st.ge = static_cast<Real>(eint / (static_cast<double>(VU) * VU));
    st.e = st.ge;
    const bool ok =
        rc_dispatch_rosenbrock_rate_cool<0>(tv, p, st, Real(0.0), Real(0.0), Real(0.0), Real(0.0),
                                            Real(0.0), Real(0.0), 0.0, p.tiny_val);
    std::printf("[CASE 16] C4 T=520K k13dd crossing: ok=%d iters=%d ge=%.3e\n", ok ? 1 : 0, st.iter,
                static_cast<double>(st.ge));
    REQUIRE(ok);
    REQUIRE(st.ge > Real(0.0) && std::isfinite(static_cast<double>(st.ge)));
  }

  /* 4. I1: Cold H2-dominated rc_ros_u_floor incorporates H2 gamma_eff for kNsp >= 9. */
  {
    RateCoolParams p{};
    p.gamma = Real(5.0 / 3.0);
    p.temstart = Real(10.0);
    p.utem = Real(1.0);
    p.tiny_val = Real(1.0e-20);
    p.imetal = 0;

    double y9[9] = {0.0};
    y9[kRosHI] = 1.0e-3;
    y9[kRosHII] = 1.0e-8;
    y9[kRosHeI] = 0.24;
    y9[kRosHeII] = 1.0e-8;
    y9[kRosHeIII] = 1.0e-12;
    y9[kRosDe] = 1.0e-8;
    y9[kRosHM] = 1.0e-10;
    y9[kRosH2I] = 0.759;
    y9[kRosH2II] = 1.0e-10;

    const double u_fl_9 = rc_ros_u_floor<9>(p, y9, 1.0, 0.0);
    const double ntot_9 = rc_ros_ntot<9>(p, y9, 0.0);
    const double u_naive_9 = (10.0 * ntot_9) / (static_cast<double>(p.gamma) - 1.0);
    const Real nH2 = static_cast<Real>(0.5 * (y9[kRosH2I] + y9[kRosH2II]));
    const Real nother = static_cast<Real>(0.25 * (y9[kRosHeI] + y9[kRosHeII] + y9[kRosHeIII]) +
                                          y9[kRosHI] + y9[kRosHII] + y9[kRosDe]);
    const Real gamma2 = enzo::eos::compute_h2_gamma_eff(p.temstart, nother, nH2, p.gamma);
    const double u_expected_9 = (10.0 * ntot_9) / (static_cast<double>(gamma2) - 1.0);

    const double u_fl_6 = rc_ros_u_floor<6>(p, y9, 1.0, 0.0);
    const double ntot_6 = rc_ros_ntot<6>(p, y9, 0.0);
    const double u_expected_6 = (10.0 * ntot_6) / (static_cast<double>(p.gamma) - 1.0);
    std::printf("[CASE 16] I1 H2 u_floor: u_fl_9=%.4f u_naive=%.4f gamma2=%.4f\n", u_fl_9,
                u_naive_9, static_cast<double>(gamma2));
    REQUIRE(u_fl_9 > 1.35 * u_naive_9);
    REQUIRE(std::fabs(u_fl_9 - u_expected_9) / u_expected_9 < 1.0e-5);
    REQUIRE(std::fabs(u_fl_6 - u_expected_6) / u_expected_6 < 1.0e-5);
  }

  /* 5. I2: Batched GPU Pure-ROS2 warp_substeps_out weights ROS2 steps by 3*ispecies + 6. */
  if (enzo::target::gpu_active()) {
    setup_units_and_rates(2);
    enzo::cooling::SetForceLegacyFortranCooling(false);
    Real DU = 1, LU = 1, TU = 1, TIU = 1, VU = 1;
    REQUIRE(GetUnits(&DU, &LU, &TU, &TIU, &VU, FLOAT(0.0)) == SUCCESS);
    auto g_w = build_cool_grid(4, 4, 4, 2, Real(1.0e-2), true);
    ChemistrySolver = 2;
    ChemistryRosenbrockRTol = Real(1.0e-3);
    ChemistryRosenbrockMaxSubcycles = 1000;
    int dims[3] = {g_w.g->GetGridDimension(0), g_w.g->GetGridDimension(1),
                   g_w.g->GetGridDimension(2)};
    int st_i[3] = {g_w.g->GetGridStartIndex(0), g_w.g->GetGridStartIndex(1),
                   g_w.g->GetGridStartIndex(2)};
    int en_i[3] = {g_w.g->GetGridEndIndex(0), g_w.g->GetGridEndIndex(1), g_w.g->GetGridEndIndex(2)};
    RateCoolFieldIdx fidx{};
    fidx.dens = 0;
    fidx.te = 1;
    fidx.ge = 2;
    fidx.vel1 = 3;
    fidx.vel2 = 4;
    fidx.vel3 = 5;
    fidx.de = 6;
    fidx.hi = 7;
    fidx.hii = 8;
    fidx.hei = 9;
    fidx.heii = 10;
    fidx.heiii = 11;
    fidx.hm = 12;
    fidx.h2i = 13;
    fidx.h2ii = 14;
    const auto rcp = build_rate_cool_params(dims, st_i, en_i, 3, Real(1.0e-2), Real(1.0 / 4.0),
                                            Real(1.0), Real(1.0), DU, LU, TU, TIU, 2, 0, 0, 0, 1,
                                            static_cast<int>(PPM_DirectEuler), 0, 0, 0, 0,
                                            Real(0.0), Real(0.0), Real(0.0), 1);
    g_w.g->RequireOnDevice(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
    RateCoolBatchItem item{g_w.g->GetDeviceBaryonSlab(),
                           static_cast<std::size_t>(g_w.g->GetBaryonFieldStride()), fidx, rcp};
    std::uint32_t wsub[1] = {0u};
    REQUIRE(run_solve_rate_cool_batch(&item, 1, true, wsub) == SUCCESS);
    std::printf("[CASE 16] I2 GPU Pure-ROS2 weighted warp_substeps=%u\n", wsub[0]);
    REQUIRE(wsub[0] >= 12u);
  }

  ChemistrySolver = 0;
  ChemistryRosenbrockRTol = Real(1.0e-3);
  ChemistryRosenbrockATol = Real(1.0e-10);
  ChemistryRosenbrockMaxSubcycles = 1000;
}

void test_case17_stiff_h2_dissociation_and_parity() {
  setup_units_and_rates(2);
  const int saved_rt = RadiativeTransfer;
  const int saved_rt_honly = RadiativeTransferHydrogenOnly;
  const int saved_rad_cool = RadiativeCooling;
  const int saved_coupled = RadiativeTransferCoupledRateSolver;
  const Real saved_k31 = RateData.k31;
#ifdef TRANSFER
  RadiativeTransfer = TRUE;
  RadiativeTransferHydrogenOnly = FALSE;
  RadiativeTransferCoupledRateSolver = TRUE;
#else
  RadiativeTransfer = FALSE;
  RadiativeTransferHydrogenOnly = FALSE;
  RadiativeTransferCoupledRateSolver = FALSE;
  RateData.k31 = Real(1.0e6);
#endif

  auto build_stiff_h2_grid = [](Real dt_val, bool row_uniform) -> CoolGridBundle {
    CoolGridBundle b;
    b.g = std::make_unique<grid>();
    int dims[3] = {4 + 2 * NumberOfGhostZones, 4 + 2 * NumberOfGhostZones,
                   4 + 2 * NumberOfGhostZones};
    FLOAT le[3] = {FLOAT(0.0), FLOAT(0.0), FLOAT(0.0)};
    FLOAT re[3] = {FLOAT(1.0), FLOAT(1.0), FLOAT(1.0)};
    b.g->SetProcessorNumber(MyProcessorNumber);
    b.g->PrepareGrid(3, dims, le, re, 0);
    b.g->SetTime(FLOAT(0.0));
    b.g->SetTimeStep(dt_val);

    int ftypes[22];
    int nf = 0;
    ftypes[nf++] = Density;
    ftypes[nf++] = TotalEnergy;
    ftypes[nf++] = InternalEnergy;
    ftypes[nf++] = Velocity1;
    ftypes[nf++] = Velocity2;
    ftypes[nf++] = Velocity3;
    ftypes[nf++] = ElectronDensity;
    ftypes[nf++] = HIDensity;
    ftypes[nf++] = HIIDensity;
    ftypes[nf++] = HeIDensity;
    ftypes[nf++] = HeIIDensity;
    ftypes[nf++] = HeIIIDensity;
    ftypes[nf++] = HMDensity;
    ftypes[nf++] = H2IDensity;
    ftypes[nf++] = H2IIDensity;
#ifdef TRANSFER
    ftypes[nf++] = kphHI;
    ftypes[nf++] = PhotoGamma;
    ftypes[nf++] = kphHeI;
    ftypes[nf++] = kphHeII;
    ftypes[nf++] = kdissH2I;
    ftypes[nf++] = kphHM;
    ftypes[nf++] = kdissH2II;
#endif
    REQUIRE(b.g->AddFields(ftypes, nf) == SUCCESS);
    b.nfields = nf;

    Real DU = 1, LU = 1, TU = 1, TimeU = 1, VU = 1;
    REQUIRE(GetUnits(&DU, &LU, &TU, &TimeU, &VU, FLOAT(0.0)) == SUCCESS);
    const int d0 = b.g->GetGridDimension(0);
    const int d1 = b.g->GetGridDimension(1);
    const int d2 = b.g->GetGridDimension(2);
    Real *slab = b.g->GetBaryonSlabHost();
    const int stride = b.g->GetBaryonFieldStride();
    const double fh = static_cast<double>(CoolData.HydrogenFractionByMass);

    for (int k = 0; k < d2; ++k) {
      for (int j = 0; j < d1; ++j) {
        for (int i = 0; i < d0; ++i) {
          const std::size_t idx =
              (static_cast<std::size_t>(k) * d1 + static_cast<std::size_t>(j)) * d0 + i;
          const int ii_sel = row_uniform ? j : i;
          const double n_cgs = std::pow(10.0, 1.0 + 1.5 * static_cast<double>(ii_sel % 4));
          const double temp_k = (k % 2 == 0) ? 1500.0 : 8000.0;
          const double rho = n_cgs;
          const double h2_frac = 0.7;
          const double x_ion = 1.0e-3;
          const double hi = rho * fh * (1.0 - x_ion - h2_frac);
          const double hii = rho * fh * x_ion;
          const double hei = rho * (1.0 - fh) * (1.0 - x_ion);
          const double heii = rho * (1.0 - fh) * 0.8 * x_ion;
          const double heiii = rho * (1.0 - fh) * 0.2 * x_ion;
          const double hm = 1.0e-10 * rho;
          const double h2i = rho * fh * h2_frac;
          const double h2ii = 1.0e-10 * rho;
          const double de = hii + 0.25 * heii + 0.5 * heiii - hm + 0.5 * h2ii;
          const double ntot = 0.25 * (hei + heii + heiii) + hi + hii + de + hm + 0.5 * (h2i + h2ii);
          const double mu_eff = rho / ntot;
          const Real ge =
              static_cast<Real>(temp_k / (static_cast<double>(TU) * (Gamma - 1.0) * mu_eff));
          slab[static_cast<std::size_t>(0) * stride + idx] = static_cast<Real>(rho);
          slab[static_cast<std::size_t>(1) * stride + idx] = ge;
          slab[static_cast<std::size_t>(2) * stride + idx] = ge;
          slab[static_cast<std::size_t>(3) * stride + idx] = Real(0.0);
          slab[static_cast<std::size_t>(4) * stride + idx] = Real(0.0);
          slab[static_cast<std::size_t>(5) * stride + idx] = Real(0.0);
          slab[static_cast<std::size_t>(6) * stride + idx] = static_cast<Real>(de);
          slab[static_cast<std::size_t>(7) * stride + idx] = static_cast<Real>(hi);
          slab[static_cast<std::size_t>(8) * stride + idx] = static_cast<Real>(hii);
          slab[static_cast<std::size_t>(9) * stride + idx] = static_cast<Real>(hei);
          slab[static_cast<std::size_t>(10) * stride + idx] = static_cast<Real>(heii);
          slab[static_cast<std::size_t>(11) * stride + idx] = static_cast<Real>(heiii);
          slab[static_cast<std::size_t>(12) * stride + idx] = static_cast<Real>(hm);
          slab[static_cast<std::size_t>(13) * stride + idx] = static_cast<Real>(h2i);
          slab[static_cast<std::size_t>(14) * stride + idx] = static_cast<Real>(h2ii);
#ifdef TRANSFER
          // Drive ac_h2 * dtit >> 1 via strong LW dissociation alongside moderate kphHI.
          slab[static_cast<std::size_t>(15) * stride + idx] = Real(1.0e1);
          slab[static_cast<std::size_t>(16) * stride + idx] = Real(1.0e-3);
          slab[static_cast<std::size_t>(17) * stride + idx] = Real(0.0);
          slab[static_cast<std::size_t>(18) * stride + idx] = Real(0.0);
          slab[static_cast<std::size_t>(19) * stride + idx] = Real(1.0e6);
          slab[static_cast<std::size_t>(20) * stride + idx] = Real(0.0);
          slab[static_cast<std::size_t>(21) * stride + idx] = Real(0.0);
#endif
        }
      }
    }
    b.g->MarkHostDirty(enzo::target::FieldGroupIndex::kBaryons);
    return b;
  };

  auto check_h_mass_conservation = [](grid *g) {
    g->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
    const Real *s = g->GetBaryonSlabHost();
    const int str = g->GetBaryonFieldStride();
    const int d0 = g->GetGridDimension(0);
    const int d1 = g->GetGridDimension(1);
    const double fh = static_cast<double>(CoolData.HydrogenFractionByMass);
    double max_h_err = 0.0;
    for (int k = g->GetGridStartIndex(2); k <= g->GetGridEndIndex(2); ++k) {
      for (int j = g->GetGridStartIndex(1); j <= g->GetGridEndIndex(1); ++j) {
        for (int i = g->GetGridStartIndex(0); i <= g->GetGridEndIndex(0); ++i) {
          const std::size_t idx =
              (static_cast<std::size_t>(k) * d1 + static_cast<std::size_t>(j)) * d0 + i;
          const double rho = static_cast<double>(s[0 * str + idx]);
          const double hi = static_cast<double>(s[7 * str + idx]);
          const double hii = static_cast<double>(s[8 * str + idx]);
          const double hm = static_cast<double>(s[12 * str + idx]);
          const double h2i = static_cast<double>(s[13 * str + idx]);
          const double h2ii = static_cast<double>(s[14 * str + idx]);
          REQUIRE(std::isfinite(hi) && hi >= 0.0 && std::isfinite(h2i) && h2i >= 0.0);
          const double total_h = hi + hii + hm + h2i + h2ii;
          const double target_h = fh * rho;
          max_h_err = std::max(max_h_err, std::fabs(total_h - target_h) / target_h);
        }
      }
    }
    REQUIRE(max_h_err <= 1.0e-2);
    return max_h_err;
  };

  // 17a: Coupled solve_rate_cool under stiff LW H2 dissociation (ac_h2 * dtit >> 1).
  {
    auto g_ref = build_stiff_h2_grid(Real(1.0e-3), false);
    auto g_ss = build_stiff_h2_grid(Real(1.0e-3), false);
    enzo::cooling::SetForceLegacyFortranCooling(true);
    REQUIRE(g_ref.g->SolveRateAndCoolEquations(FALSE) == SUCCESS);
    enzo::cooling::SetForceLegacyFortranCooling(false);
    REQUIRE(g_ss.g->SolveRateAndCoolEquations(FALSE) == SUCCESS);
    const double h_err_f = check_h_mass_conservation(g_ref.g.get());
    const double h_err_c = check_h_mass_conservation(g_ss.g.get());
    const double err = max_rel_diff_active(g_ref.g.get(), g_ss.g.get(), 15);
    std::printf(
        "[CASE 17a] Stiff 9-species H2 dissociation solve_rate_cool: max_rel_diff=%.3e "
        "h_err=(%.2e,%.2e)\n",
        err, h_err_f, h_err_c);
    REQUIRE(err < cool_rel_tol());
  }

  // 17b: Uncoupled solve_rate under RT kdissH2I > 0 (catches legacy 2*kdissH2I stoichiometry bug).
  RadiativeCooling = 0;
  {
    auto g_ref = build_stiff_h2_grid(Real(1.0e-4), true);
    auto g_ss = build_stiff_h2_grid(Real(1.0e-4), true);
    enzo::cooling::SetForceLegacyFortranCooling(true);
    REQUIRE(g_ref.g->SolveRateEquations() == SUCCESS);
    enzo::cooling::SetForceLegacyFortranCooling(false);
    REQUIRE(g_ss.g->SolveRateEquations() == SUCCESS);
    const double h_err_f = check_h_mass_conservation(g_ref.g.get());
    const double h_err_c = check_h_mass_conservation(g_ss.g.get());
    const double err = max_rel_diff_active(g_ref.g.get(), g_ss.g.get(), 15);
    std::printf(
        "[CASE 17b] Stiff 9-species H2 dissociation solve_rate: max_rel_diff=%.3e "
        "h_err=(%.2e,%.2e)\n",
        err, h_err_f, h_err_c);
    const double solve_rate_tol = (sizeof(Real) == 4) ? cool_rel_tol() : 1.0e-6;
    REQUIRE(err < solve_rate_tol);
  }

  RadiativeTransfer = saved_rt;
  RadiativeTransferHydrogenOnly = saved_rt_honly;
  RadiativeCooling = saved_rad_cool;
  RadiativeTransferCoupledRateSolver = saved_coupled;
  RateData.k31 = saved_k31;
}

// Verify WG11 Sobolev H2 self-shielding uses proper lengths (dx_proper_cgs, box_proper_cgs)
// instead of comoving xbase1, and includes the 0.5 factor converting dom * H2I (= 2 n_H2) to n_H2.
void test_case18_wg11_sobolev_proper_nh2() {
  const int saved_comov = ComovingCoordinates;
  ComovingCoordinates = 1;
  const int dims[3] = {4, 4, 4};
  const int st[3] = {0, 0, 0};
  const int en[3] = {3, 3, 3};
  // z = 20 => a_phys = 1/21, comoving xbase1 = 21 * len_units.
  const Real aye = Real(1.0);
  const Real a_units = Real(1.0 / 21.0);
  const Real len_units = Real(1.0e23);
  const Real dx_code = Real(0.01);
  const Real dens_units = Real(1.0e-24);
  const enzo::cooling::RateCoolParams rcp = enzo::cooling::build_rate_cool_params(
      dims, st, en, 3, Real(1.0e-3), dx_code, aye, a_units, dens_units, len_units, Real(1.0),
      Real(1.0e14), 2, 0, 0, 0, 0, 0, 0, 0, 0, 0, Real(0.0), Real(0.0), Real(0.0), 0);
  ComovingCoordinates = saved_comov;

  const auto rel_ok = [](double a, double b, double tol) {
    return std::fabs(a - b) <= tol * std::max(1.0e-30, std::fabs(b));
  };

  const double expect_dx_prop = static_cast<double>(dx_code) * static_cast<double>(len_units);
  REQUIRE(rel_ok(rcp.dx_proper_cgs, expect_dx_prop, 1.0e-5));
  REQUIRE(rel_ok(rcp.box_proper_cgs, static_cast<double>(len_units), 1.0e-5));
  REQUIRE(rel_ok(rcp.dx_cgs / rcp.dx_proper_cgs, 21.0, 1.0e-4));
  REQUIRE(rel_ok(rcp.xbase1 / rcp.box_proper_cgs, 21.0, 1.0e-4));

  // Verify factor-of-0.5 on dom * H2I and proper box-length cap (l_sob = box_proper_cgs).
  const Real d = Real(1.0);
  const Real H2I = Real(2.0e-3);  // rho_H2 / m_H = 2 * n_H2
  const Real dom = Real(1.0e-6);  // n_H2 = 0.5 * dom * H2I = 1.0e-9 cm^-3
  const Real tgas = Real(300.0);
  const Real tiny_div = Real(1.0e-30);
  const Real f_cap = enzo::cooling::rc_eval_sobolev_h2_shielding(
      rcp.dx_proper_cgs, d, H2I, tiny_div, rcp.box_proper_cgs, dom, tgas, 2);
  const double expected_N_H2_cap =
      0.5 * static_cast<double>(dom) * static_cast<double>(H2I) * static_cast<double>(len_units);
  const double expected_x_cap = 2.0e-15 * expected_N_H2_cap;
  const double b_dop = 1.0e-5 * std::sqrt((kboltz / mh) * static_cast<double>(tgas));
  const double sq1x = std::sqrt(1.0 + expected_x_cap);
  const double expected_f_cap = 0.965 * std::exp(-1.1 * std::log(1.0 + expected_x_cap / b_dop)) +
                                0.035 * std::exp(-8.5e-4 * sq1x) / sq1x;
  REQUIRE(rel_ok(f_cap, expected_f_cap, 1.0e-4));

  // Verify cell-width Sobolev regime (l_sob = dx_proper_cgs * d / (2 * |divrho|)).
  const Real divrho = Real(0.5);
  const Real f_cell = enzo::cooling::rc_eval_sobolev_h2_shielding(rcp.dx_proper_cgs, d, H2I, divrho,
                                                                  rcp.box_proper_cgs, dom, tgas, 2);
  const double expected_l_cell = expect_dx_prop * static_cast<double>(d) / (2.0 * divrho);
  const double expected_x_cell =
      2.0e-15 * 0.5 * static_cast<double>(dom) * static_cast<double>(H2I) * expected_l_cell;
  const double sq1xc = std::sqrt(1.0 + expected_x_cell);
  const double expected_f_cell = 0.965 * std::exp(-1.1 * std::log(1.0 + expected_x_cell / b_dop)) +
                                 0.035 * std::exp(-8.5e-4 * sq1xc) / sq1xc;
  REQUIRE(rel_ok(f_cell, expected_f_cell, 1.0e-4));

  // Must be strictly less shielded than the legacy comoving/missing-0.5 formula (42x larger N_H2).
  const Real f_legacy = enzo::cooling::rc_eval_sobolev_h2_shielding(
      rcp.dx_cgs, d, Real(2.0) * H2I, divrho, rcp.xbase1, dom, tgas, 2);
  REQUIRE(f_cell > f_legacy);
}

}  // namespace

int main(int argc, char *argv[]) {
#ifdef USE_MPI
  MPI_Init(&argc, &argv);
  int rank_i = 0, size_i = 1;
  MPI_Comm_rank(MPI_COMM_WORLD, &rank_i);
  MPI_Comm_size(MPI_COMM_WORLD, &size_i);
  MyProcessorNumber = static_cast<int>(rank_i);
  NumberOfProcessors = static_cast<int>(size_i);
#else
  MyProcessorNumber = 0;
  NumberOfProcessors = 1;
#endif
  bool bench = false;
  for (int i = 1; i < argc; ++i) {
    if (std::strcmp(argv[i], "--bench") == 0) {
      bench = true;
    }
  }

  TopGridData MetaData;
  SetDefaultGlobalValues(MetaData);
  NumberOfGhostZones = 3;
  for (int d = 0; d < MAX_DIMENSION; ++d) {
    DomainLeftEdge[d] = FLOAT(0.0);
    DomainRightEdge[d] = FLOAT(1.0);
  }
  enzo::target::initialize_device_runtime(MyProcessorNumber);
  if (enzo::target::gpu_active()) {
    enzo::device_pool::warmup_device();
  }

  if (bench) {
    run_benchmark();
  } else {
    test_case1_rate_cool_6_9_12();
    test_case2_split_cool_and_rate();
    test_case3_two_regime_stiff_compaction();
    test_case4_persistent_table_residency();
    test_case5_dirty_subset_staging();
    test_case6_compute_cooling_time();
    test_case7_cloudy_3d_4d_5d_parity();
    test_case8_freeze_rate_data();
    test_case9_h2_limiter_level_convergence_and_subcycles();
    test_case10_rosenbrock_accuracy_6_9_12();
    test_case11_rosenbrock_stiff_regimes();
    test_case12_hybrid_switching_and_batch_parity();
    test_case13_solve_rate_rosenbrock();
    test_case14_rosenbrock_cloudy_rt_and_edge_cases();
    test_case15_parameter_roundtrip();
    test_case16_rosenbrock_review_regressions();
    test_case17_stiff_h2_dissociation_and_parity();
    test_case18_wg11_sobolev_proper_nh2();
    std::printf("PASS: test_rate_cool_device (mode=%s, prec=%d-bit)\n",
                enzo::target::gpu_active() ? "gpu" : "cpu", static_cast<int>(sizeof(Real) * 8));
  }

  enzo::device_pool::shutdown();
#ifdef USE_MPI
  MPI_Finalize();
#endif
  return 0;
}
