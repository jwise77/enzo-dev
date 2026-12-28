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

#include "EnzoDevicePool.h"
#include "EnzoTarget.h"
#include "cooling/RateCoolKernels.h"
#include "CloudyInterpTestRef.h"
#include "phys_constants.h"

int SetDefaultGlobalValues(TopGridData &MetaData);
int InitializeRateData(FLOAT Time);
int FreezeRateData(FLOAT Time, HierarchyEntry &TopGrid);
int GetUnits(Real *DensityUnits, Real *LengthUnits, Real *TemperatureUnits, Real *TimeUnits,
             Real *VelocityUnits, FLOAT Time);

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
      "[BENCH_P2_COOL] mode=%s prec=%d grids=%d grid=%d^3 ms_per_step=%.3f "
      "Mcells_per_s=%.2f baryon_xfer_bytes=%llu table_reuploads=%llu\n",
      enzo::target::gpu_active() ? "gpu" : "cpu", static_cast<int>(sizeof(Real) * 8),
      static_cast<int>(kNGrids), static_cast<int>(kN), ms_per_step, mcells_per_s,
      static_cast<unsigned long long>(b_xfer), static_cast<unsigned long long>(ups1 - ups0));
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
    std::printf("PASS: test_rate_cool_device (mode=%s, prec=%d-bit)\n",
                enzo::target::gpu_active() ? "gpu" : "cpu", static_cast<int>(sizeof(Real) * 8));
  }

  enzo::device_pool::shutdown();
#ifdef USE_MPI
  MPI_Finalize();
#endif
  return 0;
}
