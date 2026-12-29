/***********************************************************************
/
/  UNIT & MULTI-RANK MPI/GPU TEST SUITE: COUPLED TWO-SIZE ISM DUST SOLVER
/  AND 2ND-ORDER OUTER CHEMISTRY STRANG SPLITTING
/
/  Verifies:
/    1. CoupledDust* & ChemistryStrangSplit parameter parsing, validation,
/       auto-registration of C/O/Mg/Si/Fe, and Write->Read round-trip.
/    2. CoupledDust::StepCell physics: accretion, clumping, shared O/Si
/       bottleneck partitioning, exact 5-element conservation, implicit-Si
/       fallback parity, thermal sputtering, shattering, and coagulation.
/    3. Fused SolveRateAndCoolEquations / EnzoSolveRateAndCoolEquationsBatch
/       (CPU + GPU when active) and ComputeCoolingTime: metal depletion,
/       live-dust H2 formation (10x small-vs-large scaling), live Bakes &
/       Tielens PE heating with zero double-counting vs legacy PE fields.
/    4. Live-dust Moray FUV optical depth (EvaluateRaySegmentFUVLiveDust /
/       DeviceEvaluateFUVCellSegment) and optically thin diagnostic PE
/       heating (EvaluateCellPEHeatingCodeLiveDust).
/    5. Stellar dust condensation (BuildIndividualStarYieldChannels,
/       C-rich AGB, O-rich AGB, CCSN, SNIa) & newborn star gas+dust
/       birth-tag conservation.
/    6. FieldSchema/passive-scalar/prolongation classification,
/       2nd-order outer Strang splitting convergence (ChemistryStrangSplit
/       0 vs 1), and coarse-level PreStrangBaryonSnapshot OldBaryonField
/       restoration (host + GPU slab residency).
/
************************************************************************/

#ifdef USE_MPI
#include <mpi.h>
#endif

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <memory>
#include <string>
#include <vector>

#include "preincludes.h"
#define DEFINE_STORAGE
#include "EnzoTiming.h"
#include "ErrorExceptions.h"
#include "performance.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "units.h"
#include "flowdefs.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "Hierarchy.h"
#include "TopGridData.h"
#include "LevelHierarchy.h"
#include "CosmologyParameters.h"
#include "StarParticleData.h"
#include "communication.h"
#include "CommunicationUtilities.h"
#include "EventHooks.h"
#include "DebugTools.h"
#undef DEFINE_STORAGE
#undef EXTERN

#include "EnzoChemicalRegistry.h"
#include "EnzoDevicePool.h"
#include "EnzoEOS.h"
#include "EnzoHydroConfig.h"
#include "EnzoLevelPipeline.h"
#include "EnzoProblemInitHelpers.h"
#include "EnzoProlongationKernels.h"
#include "EnzoTarget.h"
#include "Star.h"
#include "cooling/CoupledDust.h"
#include "cooling/PhotoelectricHeating.h"
#include "cooling/RateCoolTypes.h"
#include "phys_constants.h"
#include "star/IndividualStarFeedback.h"
#include "star/IndividualStarParams.h"
#ifdef TRANSFER
#include "rt/MorayDeviceKernels.h"
#endif

int SetDefaultGlobalValues(TopGridData &MetaData);
int InitializeRateData(FLOAT Time);
int InitializeCosmologyTable();
int CosmologyComputeTimeFromRedshift(FLOAT Redshift, FLOAT *TimeCodeUnits);
int GetUnits(Real *DensityUnits, Real *LengthUnits, Real *TemperatureUnits, Real *TimeUnits,
             Real *VelocityUnits, FLOAT Time);
int EnzoSolveRateAndCoolEquationsBatch(grid **Grids, int NumberOfGrids,
                                       int RTCoupledSolverIntermediateStep, Real dt_factor,
                                       Real time_offset_frac);

void my_exit(int status) {
#ifdef USE_MPI
  int init = 0;
  MPI_Initialized(&init);
  if (init) {
    MPI_Abort(MPI_COMM_WORLD, status);
  }
#endif
  std::exit(status);
}

#define REQUIRE(cond)                                                                      \
  do {                                                                                     \
    if (!(cond)) {                                                                         \
      std::fprintf(stderr, "[rank %d] FAILED at %s:%d: %s\n", MyProcessorNumber, __FILE__, \
                   __LINE__, #cond);                                                       \
      my_exit(1);                                                                          \
    }                                                                                      \
  } while (0)

#define REQUIRE_NEAR(a, b, rtol, atol)                                                      \
  do {                                                                                      \
    const double _va = static_cast<double>(a);                                              \
    const double _vb = static_cast<double>(b);                                              \
    const double _diff = std::fabs(_va - _vb);                                              \
    const double _lim = (atol) + (rtol) * std::max(std::fabs(_va), std::fabs(_vb));         \
    if (!std::isfinite(_va) || !std::isfinite(_vb) || _diff > _lim) {                       \
      std::fprintf(stderr,                                                                  \
                   "[rank %d] FAILED at %s:%d: |%.12e - %.12e| = %.4e > %.4e (%s vs %s)\n", \
                   MyProcessorNumber, __FILE__, __LINE__, _va, _vb, _diff, _lim, #a, #b);   \
      my_exit(1);                                                                           \
    }                                                                                       \
  } while (0)

namespace {

double fp_tol() noexcept {
  return (sizeof(Real) == 4) ? 1.0e-4 : 1.0e-11;
}

void reset_test_globals(TopGridData &meta) {
  SetDefaultGlobalValues(meta);
  ComovingCoordinates = 0;
  GlobalDensityUnits = static_cast<Real>(mh);  // 1 H atom / cm^3
  GlobalLengthUnits = static_cast<Real>(kpc_cm);
  GlobalTimeUnits = static_cast<Real>(Myr_s);
  MultiSpecies = 2;
  RadiativeCooling = 1;
  RadiationFieldType = 0;
  PhotoelectricHeating = 0;
  PhotoelectricHeatingRate = static_cast<Real>(8.5e-26);
  MetalCooling = 0;
  H2FormationOnDust = 0;
  CIECooling = 0;
  H2OpticalDepthApproximation = 1;
  ThreeBodyRate = 0;
  DualEnergyFormalism = 1;
  HydroMethod = PPM_DirectEuler;
  Gamma = static_cast<Real>(5.0 / 3.0);
  tiny_number = static_cast<Real>(1.0e-20);
  CoolData.NumberOfTemperatureBins = 600;
  CoolData.TemperatureStart = static_cast<Real>(1.0);
  CoolData.TemperatureEnd = static_cast<Real>(1.0e8);
  CoolData.HydrogenFractionByMass = static_cast<Real>(0.76);
  CoolData.DeuteriumToHydrogenRatio = static_cast<Real>(2.0e-5);
  CoolData.SolarMetalFractionByMass = static_cast<Real>(0.02041);
  RateData.NumberOfTemperatureBins = 600;
  RateData.TemperatureStart = static_cast<Real>(1.0);
  RateData.TemperatureEnd = static_cast<Real>(1.0e8);
  MultiMetals = 0;
  ChemistryStrangSplit = 0;
}

// Computes exact total (gas + dust) mass of each of the 5 dust-forming elements.
struct FiveElementTotals {
  double C = 0.0;
  double O = 0.0;
  double Mg = 0.0;
  double Si = 0.0;
  double Fe = 0.0;
};

FiveElementTotals compute_five_elements(double d_C_S, double d_C_L, double d_MgS, double d_MgL,
                                        double d_FeS, double d_FeL, double rho_C, double rho_O,
                                        double rho_Mg, double rho_Si, double rho_Fe) noexcept {
  const double d_c = d_C_S + d_C_L;
  const double d_mg = d_MgS + d_MgL;
  const double d_fe = d_FeS + d_FeL;
  FiveElementTotals t{};
  t.C = rho_C + d_c;
  t.O = rho_O + static_cast<double>(enzo::dust::kOInMgSil) * d_mg +
        static_cast<double>(enzo::dust::kOInFeSil) * d_fe;
  t.Mg = rho_Mg + static_cast<double>(enzo::dust::kMgInMgSil) * d_mg;
  t.Si = rho_Si + static_cast<double>(enzo::dust::kSiInMgSil) * d_mg +
         static_cast<double>(enzo::dust::kSiInFeSil) * d_fe;
  t.Fe = rho_Fe + static_cast<double>(enzo::dust::kFeInFeSil) * d_fe;
  return t;
}

// ============================================================================
// Test 1: Parameter parsing, validation, auto-registration, and round-trip I/O
// ============================================================================
void test_params_and_validation() {
  TopGridData meta{};
  reset_test_globals(meta);

  auto &dp = enzo::dust::GlobalCoupledDustParams();
  auto &chem = enzo::chem::GlobalConfig();
  REQUIRE(dp.enabled == 0);
  REQUIRE(ChemistryStrangSplit == 0);

  // Parse all CoupledDust* parameters.
  const char *lines[] = {
      "CoupledDust = 1\n",
      "CoupledDustSmallRadius = 1.2e-6\n",
      "CoupledDustLargeRadius = 1.5e-5\n",
      "CoupledDustStickingProbability = 0.45\n",
      "CoupledDustAccretion = 1\n",
      "CoupledDustSputtering = 1\n",
      "CoupledDustShattering = 0\n",
      "CoupledDustCoagulation = 1\n",
      "CoupledDustClumping = 1\n",
      "CoupledDustCoupleDepletion = 1\n",
      "CoupledDustCoupleH2 = 1\n",
      "CoupledDustCouplePEHeat = 1\n",
      "CoupledDustHabingG0 = 2.5\n",
      "CoupledDustInitialDepletion = 0.35\n",
      "CoupledDustInitialSmallFraction = 0.4\n",
      "CoupledDustStellarCondensation = 1\n",
      "CoupledDustAGBCondensationCarbon = 0.25\n",
      "CoupledDustAGBCondensationSilicate = 0.18\n",
      "CoupledDustSNCondensationCarbon = 0.12\n",
      "CoupledDustSNCondensationSilicate = 0.09\n",
      "CoupledDustStellarSmallFraction = 0.15\n",
  };
  for (const char *ln : lines) {
    REQUIRE(enzo::dust::ReadCoupledDustParam(ln, dp) == 1);
  }
  REQUIRE(enzo::dust::ReadCoupledDustParam("UnrelatedParam = 42\n", dp) == 0);

  // Finalize must auto-register C(6), O(8), Mg(12), Si(14), Fe(26).
  chem.atomic_numbers.clear();
  enzo::dust::FinalizeCoupledDustConfig(chem, dp);
  for (int z : {6, 8, 12, 14, 26}) {
    REQUIRE(std::find(chem.atomic_numbers.begin(), chem.atomic_numbers.end(), z) !=
            chem.atomic_numbers.end());
  }
  REQUIRE(chem.scaled_solar_init == 1);

  // Round-trip via tmpfile.
  std::FILE *fp = std::tmpfile();
  REQUIRE(fp != nullptr);
  enzo::dust::WriteCoupledDustParams(fp, dp);
  std::rewind(fp);
  enzo::dust::CoupledDustParams dp2{};
  char buf[512];
  while (std::fgets(buf, sizeof(buf), fp) != nullptr) {
    enzo::dust::ReadCoupledDustParam(buf, dp2);
  }
  std::fclose(fp);

  REQUIRE(dp2.enabled == dp.enabled);
  REQUIRE_NEAR(dp2.a_small, dp.a_small, 1.0e-6, 0.0);
  REQUIRE_NEAR(dp2.a_large, dp.a_large, 1.0e-6, 0.0);
  REQUIRE_NEAR(dp2.sticking_prob, dp.sticking_prob, 1.0e-6, 0.0);
  REQUIRE(dp2.enable_shattering == dp.enable_shattering);
  REQUIRE(dp2.enable_clumping == dp.enable_clumping);
  REQUIRE_NEAR(dp2.habing_g0, dp.habing_g0, 1.0e-6, 0.0);
  REQUIRE_NEAR(dp2.initial_depletion, dp.initial_depletion, 1.0e-6, 0.0);
  REQUIRE_NEAR(dp2.initial_small_fraction, dp.initial_small_fraction, 1.0e-6, 0.0);
  REQUIRE_NEAR(dp2.agb_cond_carbon, dp.agb_cond_carbon, 1.0e-6, 0.0);
  REQUIRE_NEAR(dp2.agb_cond_silicate, dp.agb_cond_silicate, 1.0e-6, 0.0);
  REQUIRE_NEAR(dp2.sn_cond_carbon, dp.sn_cond_carbon, 1.0e-6, 0.0);
  REQUIRE_NEAR(dp2.sn_cond_silicate, dp.sn_cond_silicate, 1.0e-6, 0.0);
  REQUIRE_NEAR(dp2.stellar_small_fraction, dp.stellar_small_fraction, 1.0e-6, 0.0);

  // Validation guards: invalid grain radii, MultiSpecies=0, CEN_METAL_COOLING must throw.
  auto expect_throw = [&](auto &&fn) {
    bool caught = false;
    try {
      fn();
    } catch (const EnzoFatalException &) {
      caught = true;
    }
    REQUIRE(caught);
  };

  {
    auto bad = dp;
    bad.a_small = bad.a_large;
    expect_throw([&]() { enzo::dust::FinalizeCoupledDustConfig(chem, bad); });
  }
  {
    auto bad = dp;
    bad.a_large = std::numeric_limits<Real>::infinity();
    expect_throw([&]() { enzo::dust::FinalizeCoupledDustConfig(chem, bad); });
  }
  {
    auto bad = dp;
    bad.habing_g0 = std::numeric_limits<Real>::quiet_NaN();
    expect_throw([&]() { enzo::dust::FinalizeCoupledDustConfig(chem, bad); });
  }
  {
    auto bad = dp;
    bad.habing_g0 = -std::numeric_limits<Real>::infinity();
    expect_throw([&]() { enzo::dust::FinalizeCoupledDustConfig(chem, bad); });
  }
  {
    auto bad = dp;
    bad.sticking_prob = static_cast<Real>(0.0);
    expect_throw([&]() { enzo::dust::FinalizeCoupledDustConfig(chem, bad); });
  }
  {
    const int saved_ms = MultiSpecies;
    MultiSpecies = 0;
    expect_throw([&]() { enzo::dust::FinalizeCoupledDustConfig(chem, dp); });
    MultiSpecies = saved_ms;
  }
  {
    const int saved_mc = MetalCooling;
    MetalCooling = CEN_METAL_COOLING;
    expect_throw([&]() { enzo::dust::FinalizeCoupledDustConfig(chem, dp); });
    MetalCooling = saved_mc;
  }

  PhotoelectricHeating = 0;
  enzo::dust::ResetCoupledDustDefaults();
}

// ============================================================================
// Test 2: StepCell physics, shared O/Si partitioning, implicit-Si fallback
// ============================================================================
void test_step_cell_physics() {
  enzo::dust::CoupledDustParams p{};
  p.enabled = 1;
  const auto d = enzo::dust::MakeCoupledDustDerived(p);

  // 2a. Cold dense accretion + exact 5-element conservation + clumping sensitivity.
  {
    const Real rho = static_cast<Real>(100.0);
    const Real n_H = static_cast<Real>(100.0);
    const Real T = static_cast<Real>(30.0);
    const Real dt = static_cast<Real>(10.0 * Myr_s);

    Real dCS = rho * static_cast<Real>(1.0e-4);
    Real dCL = rho * static_cast<Real>(1.0e-4);
    Real dMgS = rho * static_cast<Real>(1.0e-4);
    Real dMgL = rho * static_cast<Real>(1.0e-4);
    Real dFeS = rho * static_cast<Real>(1.0e-4);
    Real dFeL = rho * static_cast<Real>(1.0e-4);
    Real rhoC = rho * static_cast<Real>(2.0e-3);
    Real rhoO = rho * static_cast<Real>(5.0e-3);
    Real rhoMg = rho * static_cast<Real>(7.0e-4);
    Real rhoSi = rho * static_cast<Real>(7.0e-4);
    Real rhoFe = rho * static_cast<Real>(1.2e-3);

    const auto before =
        compute_five_elements(dCS, dCL, dMgS, dMgL, dFeS, dFeL, rhoC, rhoO, rhoMg, rhoSi, rhoFe);
    const double d_tot0 = static_cast<double>(dCS + dCL + dMgS + dMgL + dFeS + dFeL);

    enzo::dust::CoupledDustParams p_acc = p;
    p_acc.enable_sputtering = 0;
    p_acc.enable_shattering = 0;
    p_acc.enable_coagulation = 0;
    const auto d_acc = enzo::dust::MakeCoupledDustDerived(p_acc);

    enzo::dust::StepCell(rho, n_H, T, dt, p_acc, d_acc, dCS, dCL, dMgS, dMgL, dFeS, dFeL, rhoC,
                         rhoO, rhoMg, rhoSi, rhoFe, /*explicit_si=*/true);

    const double d_tot1 = static_cast<double>(dCS + dCL + dMgS + dMgL + dFeS + dFeL);
    REQUIRE(d_tot1 > d_tot0);
    REQUIRE(rhoC >= static_cast<Real>(0.0) && rhoO >= static_cast<Real>(0.0));
    REQUIRE(rhoMg >= static_cast<Real>(0.0) && rhoSi >= static_cast<Real>(0.0));
    REQUIRE(rhoFe >= static_cast<Real>(0.0));

    const auto after =
        compute_five_elements(dCS, dCL, dMgS, dMgL, dFeS, dFeL, rhoC, rhoO, rhoMg, rhoSi, rhoFe);
    REQUIRE_NEAR(after.C, before.C, fp_tol(), 1.0e-18);
    REQUIRE_NEAR(after.O, before.O, fp_tol(), 1.0e-18);
    REQUIRE_NEAR(after.Mg, before.Mg, fp_tol(), 1.0e-18);
    REQUIRE_NEAR(after.Si, before.Si, fp_tol(), 1.0e-18);
    REQUIRE_NEAR(after.Fe, before.Fe, fp_tol(), 1.0e-18);

    // Compare clumping = 0 (slower accretion).
    enzo::dust::CoupledDustParams p_noclump = p_acc;
    p_noclump.enable_clumping = 0;
    const auto d_noclump = enzo::dust::MakeCoupledDustDerived(p_noclump);
    Real nc_dCS = rho * static_cast<Real>(1.0e-4);
    Real nc_dCL = rho * static_cast<Real>(1.0e-4);
    Real nc_dMgS = rho * static_cast<Real>(1.0e-4);
    Real nc_dMgL = rho * static_cast<Real>(1.0e-4);
    Real nc_dFeS = rho * static_cast<Real>(1.0e-4);
    Real nc_dFeL = rho * static_cast<Real>(1.0e-4);
    Real nc_C = rho * static_cast<Real>(2.0e-3);
    Real nc_O = rho * static_cast<Real>(5.0e-3);
    Real nc_Mg = rho * static_cast<Real>(7.0e-4);
    Real nc_Si = rho * static_cast<Real>(7.0e-4);
    Real nc_Fe = rho * static_cast<Real>(1.2e-3);
    enzo::dust::StepCell(rho, n_H, T, dt, p_noclump, d_noclump, nc_dCS, nc_dCL, nc_dMgS, nc_dMgL,
                         nc_dFeS, nc_dFeL, nc_C, nc_O, nc_Mg, nc_Si, nc_Fe, true);
    const double nc_tot1 =
        static_cast<double>(nc_dCS + nc_dCL + nc_dMgS + nc_dMgL + nc_dFeS + nc_dFeL);
    REQUIRE(d_tot1 > nc_tot1);
  }

  // 2b. Shared O and Si bottleneck partitioning + implicit-Si fallback parity.
  {
    const Real rho = static_cast<Real>(1.0e3);
    const Real n_H = static_cast<Real>(1.0e3);
    const Real T = static_cast<Real>(20.0);
    const Real dt = static_cast<Real>(500.0 * Myr_s);  // very large dt to hit O/Si bottlenecks

    // Case i: O-starved, Si-rich
    Real dCS = rho * static_cast<Real>(1.0e-4);
    Real dCL = rho * static_cast<Real>(1.0e-4);
    Real dMgS = rho * static_cast<Real>(5.0e-4);
    Real dMgL = rho * static_cast<Real>(5.0e-4);
    Real dFeS = rho * static_cast<Real>(5.0e-4);
    Real dFeL = rho * static_cast<Real>(5.0e-4);
    Real rhoC = rho * static_cast<Real>(1.0e-3);
    Real rhoO = rho * static_cast<Real>(2.0e-4);  // tight O bottleneck
    Real rhoMg = rho * static_cast<Real>(2.0e-3);
    Real rhoSi = rho * static_cast<Real>(2.0e-3);
    Real rhoFe = rho * static_cast<Real>(2.0e-3);
    const auto b_o =
        compute_five_elements(dCS, dCL, dMgS, dMgL, dFeS, dFeL, rhoC, rhoO, rhoMg, rhoSi, rhoFe);
    enzo::dust::StepCell(rho, n_H, T, dt, p, d, dCS, dCL, dMgS, dMgL, dFeS, dFeL, rhoC, rhoO, rhoMg,
                         rhoSi, rhoFe, true);
    REQUIRE(rhoO >= static_cast<Real>(0.0));
    REQUIRE(rhoSi >= static_cast<Real>(0.0));
    const auto a_o =
        compute_five_elements(dCS, dCL, dMgS, dMgL, dFeS, dFeL, rhoC, rhoO, rhoMg, rhoSi, rhoFe);
    REQUIRE_NEAR(a_o.O, b_o.O, fp_tol(), 1.0e-18);
    REQUIRE_NEAR(a_o.Si, b_o.Si, fp_tol(), 1.0e-18);
    REQUIRE_NEAR(a_o.Mg, b_o.Mg, fp_tol(), 1.0e-18);
    REQUIRE_NEAR(a_o.Fe, b_o.Fe, fp_tol(), 1.0e-18);

    // Case ii: Si-starved — compare explicit_si=true vs explicit_si=false with same Si budget.
    Real e_dCS = rho * static_cast<Real>(1.0e-4), e_dCL = rho * static_cast<Real>(1.0e-4);
    Real e_dMgS = rho * static_cast<Real>(5.0e-4), e_dMgL = rho * static_cast<Real>(5.0e-4);
    Real e_dFeS = rho * static_cast<Real>(5.0e-4), e_dFeL = rho * static_cast<Real>(5.0e-4);
    Real e_C = rho * static_cast<Real>(1.0e-3), e_O = rho * static_cast<Real>(5.0e-3);
    Real e_Mg = rho * static_cast<Real>(2.0e-3), e_Si = rho * static_cast<Real>(1.0e-4);
    Real e_Fe = rho * static_cast<Real>(2.0e-3);

    Real i_dCS = e_dCS, i_dCL = e_dCL, i_dMgS = e_dMgS, i_dMgL = e_dMgL;
    Real i_dFeS = e_dFeS, i_dFeL = e_dFeL;
    Real i_C = e_C, i_O = e_O, i_Mg = e_Mg, i_Si = static_cast<Real>(0.0), i_Fe = e_Fe;

    enzo::dust::StepCell(rho, n_H, T, dt, p, d, e_dCS, e_dCL, e_dMgS, e_dMgL, e_dFeS, e_dFeL, e_C,
                         e_O, e_Mg, e_Si, e_Fe, true);
    enzo::dust::StepCell(rho, n_H, T, dt, p, d, i_dCS, i_dCL, i_dMgS, i_dMgL, i_dFeS, i_dFeL, i_C,
                         i_O, i_Mg, i_Si, i_Fe, false, rho * static_cast<Real>(1.0e-4));
    REQUIRE_NEAR(e_dMgS, i_dMgS, fp_tol(), 1.0e-18);
    REQUIRE_NEAR(e_dMgL, i_dMgL, fp_tol(), 1.0e-18);
    REQUIRE_NEAR(e_dFeS, i_dFeS, fp_tol(), 1.0e-18);
    REQUIRE_NEAR(e_dFeL, i_dFeL, fp_tol(), 1.0e-18);
    REQUIRE_NEAR(e_O, i_O, fp_tol(), 1.0e-18);
  }

  // 2c. Hot-gas thermal sputtering: destroys dust, small 10x faster than large, exact return.
  {
    const Real rho = static_cast<Real>(1.0);
    const Real n_H = static_cast<Real>(1.0);
    const Real T = static_cast<Real>(1.0e7);
    const Real dt = static_cast<Real>(0.2 * Myr_s);

    Real dCS = static_cast<Real>(1.0e-3), dCL = static_cast<Real>(1.0e-3);
    Real dMgS = static_cast<Real>(1.0e-3), dMgL = static_cast<Real>(1.0e-3);
    Real dFeS = static_cast<Real>(1.0e-3), dFeL = static_cast<Real>(1.0e-3);
    Real rhoC = static_cast<Real>(0.0), rhoO = static_cast<Real>(0.0);
    Real rhoMg = static_cast<Real>(0.0), rhoSi = static_cast<Real>(0.0),
         rhoFe = static_cast<Real>(0.0);
    const auto before =
        compute_five_elements(dCS, dCL, dMgS, dMgL, dFeS, dFeL, rhoC, rhoO, rhoMg, rhoSi, rhoFe);

    enzo::dust::StepCell(rho, n_H, T, dt, p, d, dCS, dCL, dMgS, dMgL, dFeS, dFeL, rhoC, rhoO, rhoMg,
                         rhoSi, rhoFe, true);
    REQUIRE(dCS < dCL);  // small grains sputter faster than large
    REQUIRE(dMgS < dMgL);
    REQUIRE(dFeS < dFeL);
    REQUIRE(rhoC > static_cast<Real>(0.0) && rhoO > static_cast<Real>(0.0));
    REQUIRE(rhoMg > static_cast<Real>(0.0) && rhoSi > static_cast<Real>(0.0) &&
            rhoFe > static_cast<Real>(0.0));
    const auto after =
        compute_five_elements(dCS, dCL, dMgS, dMgL, dFeS, dFeL, rhoC, rhoO, rhoMg, rhoSi, rhoFe);
    REQUIRE_NEAR(after.C, before.C, fp_tol(), 1.0e-18);
    REQUIRE_NEAR(after.O, before.O, fp_tol(), 1.0e-18);
    REQUIRE_NEAR(after.Mg, before.Mg, fp_tol(), 1.0e-18);
    REQUIRE_NEAR(after.Si, before.Si, fp_tol(), 1.0e-18);
    REQUIRE_NEAR(after.Fe, before.Fe, fp_tol(), 1.0e-18);
  }

  // 2d. Shattering (diffuse gas) & coagulation (dense cold gas) conserve per-type totals.
  {
    const Real rho = static_cast<Real>(1.0);
    Real dCS = static_cast<Real>(1.0e-4), dCL = static_cast<Real>(9.0e-4);
    Real dMgS = static_cast<Real>(1.0e-4), dMgL = static_cast<Real>(9.0e-4);
    Real dFeS = static_cast<Real>(1.0e-4), dFeL = static_cast<Real>(9.0e-4);
    Real rhoC = static_cast<Real>(1.0e-3), rhoO = static_cast<Real>(1.0e-3);
    Real rhoMg = static_cast<Real>(1.0e-3), rhoSi = static_cast<Real>(1.0e-3);
    Real rhoFe = static_cast<Real>(1.0e-3);

    enzo::dust::StepCell(rho, static_cast<Real>(0.1), static_cast<Real>(1.0e4),
                         static_cast<Real>(50.0 * Myr_s), p, d, dCS, dCL, dMgS, dMgL, dFeS, dFeL,
                         rhoC, rhoO, rhoMg, rhoSi, rhoFe, true);
    REQUIRE(dCS > static_cast<Real>(1.0e-4));
    REQUIRE(dCL < static_cast<Real>(9.0e-4));
    REQUIRE_NEAR(static_cast<double>(dCS + dCL), 1.0e-3, fp_tol(), 1.0e-18);
    REQUIRE_NEAR(static_cast<double>(dMgS + dMgL), 1.0e-3, fp_tol(), 1.0e-18);
    REQUIRE_NEAR(static_cast<double>(dFeS + dFeL), 1.0e-3, fp_tol(), 1.0e-18);
    REQUIRE_NEAR(rhoC, 1.0e-3, fp_tol(), 1.0e-18);

    // Coagulation only (disable accretion).
    auto p_coag = p;
    p_coag.enable_accretion = 0;
    const auto d_coag = enzo::dust::MakeCoupledDustDerived(p_coag);
    const Real cS0 = dCS, cL0 = dCL;
    enzo::dust::StepCell(rho, static_cast<Real>(100.0), static_cast<Real>(30.0),
                         static_cast<Real>(50.0 * Myr_s), p_coag, d_coag, dCS, dCL, dMgS, dMgL,
                         dFeS, dFeL, rhoC, rhoO, rhoMg, rhoSi, rhoFe, true);
    REQUIRE(dCS < cS0);
    REQUIRE(dCL > cL0);
    REQUIRE_NEAR(static_cast<double>(dCS + dCL), 1.0e-3, fp_tol(), 1.0e-18);
    REQUIRE_NEAR(rhoC, 1.0e-3, fp_tol(), 1.0e-18);
  }
}

// Helper to construct a 3D grid with standard hydro + MultiSpecies=2 + Metallicity +
// optional FUVRate/PeHeatingRate + registered C/O/Mg/Si/Fe + 6 CoupledDust fields.
std::unique_ptr<grid> make_dust_test_grid(int nx, bool add_fuv_pe_fields,
                                          FLOAT box_width = FLOAT(1.0)) {
  auto g = std::make_unique<grid>();
  int dims[3] = {nx, nx, nx};
  FLOAT left[3] = {FLOAT(0.0), FLOAT(0.0), FLOAT(0.0)};
  FLOAT right[3] = {box_width, box_width, box_width};
  g->PrepareGrid(3, dims, left, right, 0);

  enzo::init::FieldSchema schema;
  schema.add_hydro(3, false, DualEnergyFormalism != 0);
  schema.add_species(MultiSpecies);
  schema.add_metals(true);
  if (add_fuv_pe_fields) {
    schema.add(FUVRate, "FUV_Rate");
    schema.add(PeHeatingRate, "Pe_Heating_Rate");
  }
  enzo::chem::AppendChemicalTracersToSchema(schema, MultiMetals, enzo::chem::GlobalConfig());
  enzo::dust::AppendCoupledDustToSchema(schema, enzo::dust::GlobalCoupledDustParams());

  int nbf = schema.count();
  int ftypes[MAX_NUMBER_OF_BARYON_FIELDS] = {};
  for (int f = 0; f < nbf; ++f) {
    ftypes[f] = schema.entry(f).type;
  }
  g->SetNumberOfBaryonFields(nbf);
  g->SetFieldTypes(nbf, ftypes);
  g->AllocateGrids();
  g->SetProcessorNumber(MyProcessorNumber);
  g->SetTime(FLOAT(0.0));
  g->SetTimeStep(static_cast<Real>(0.1));
  return g;
}

void fill_uniform_dust_grid(grid &g, Real n_H_cm3, Real temp_k, Real z_mass_frac,
                            Real f_h2_init = static_cast<Real>(1.0e-8),
                            Real f_e_init = static_cast<Real>(1.0e-4)) {
  Real d_u = 1, l_u = 1, t_u = 1, ti_u = 1, v_u = 1;
  REQUIRE(GetUnits(&d_u, &l_u, &t_u, &ti_u, &v_u, g.ReturnTime()) == SUCCESS);

  const int ntot = g.GetGridDimension(0) * g.GetGridDimension(1) * g.GetGridDimension(2);
  const Real fH = CoolData.HydrogenFractionByMass;
  const Real rho = n_H_cm3 * static_cast<Real>(mh) / (fH * d_u);
  const Real rho_H = rho * fH;
  const Real rho_He = rho * (static_cast<Real>(1.0) - fH - z_mass_frac);
  const Real rho_H2 = rho_H * f_h2_init;
  const Real rho_HII = rho_H * f_e_init;
  const Real rho_HI = rho_H - rho_HII - rho_H2;
  const Real rho_De = rho_HII;
  const Real rho_HeI = rho_He;

  const Real nd = rho_HI + rho_HII + rho_De + static_cast<Real>(0.5) * rho_H2 +
                  static_cast<Real>(0.25) * rho_HeI;
  const Real eint = (temp_k / t_u) * nd / (rho * (Gamma - static_cast<Real>(1.0)));

  auto set_all = [&](field_type ft, Real val) {
    const int idx = g.FindBaryonFieldIndex(ft);
    if (idx >= 0) {
      Real *p = g.AccessBaryonFieldArray()[idx];
      for (int c = 0; c < ntot; ++c) {
        p[c] = val;
      }
    }
  };
  set_all(Density, rho);
  set_all(TotalEnergy, eint);
  set_all(InternalEnergy, eint);
  set_all(Velocity1, static_cast<Real>(0.0));
  set_all(Velocity2, static_cast<Real>(0.0));
  set_all(Velocity3, static_cast<Real>(0.0));
  set_all(ElectronDensity, rho_De);
  set_all(HIDensity, rho_HI);
  set_all(HIIDensity, rho_HII);
  set_all(HeIDensity, rho_HeI);
  set_all(HeIIDensity, tiny_number * rho);
  set_all(HeIIIDensity, tiny_number * rho);
  set_all(HMDensity, tiny_number * rho);
  set_all(H2IDensity, rho_H2);
  set_all(H2IIDensity, tiny_number * rho);
  set_all(Metallicity, rho * z_mass_frac);

  enzo::chem::InitializeGridChemicalTracerFields(g, nullptr, enzo::chem::GlobalConfig());
}

// ============================================================================
// Test 3: Fused SolveRateAndCoolEquations / Batch (CPU & GPU) + ComputeCoolingTime
// ============================================================================
void test_fused_rate_cool_and_pe() {
  TopGridData meta{};
  reset_test_globals(meta);
  auto &dp = enzo::dust::GlobalCoupledDustParams();
  auto &chem = enzo::chem::GlobalConfig();
  dp.enabled = 1;
  dp.initial_depletion = static_cast<Real>(0.5);
  dp.initial_small_fraction = static_cast<Real>(1.0);
  dp.couple_depletion = 1;
  dp.couple_h2 = 1;
  dp.couple_pe_heat = 1;
  dp.habing_g0 = static_cast<Real>(0.0);  // disable PE heating for H2 formation test first
  dp.enable_accretion = 1;
  dp.enable_sputtering = 1;
  dp.enable_shattering = 1;
  dp.enable_coagulation = 1;
  enzo::dust::FinalizeCoupledDustConfig(chem, dp);
  enzo::chem::FinalizeChemicalRegistryConfig(MultiMetals, chem);
  REQUIRE(InitializeRateData(FLOAT(0.0)) == SUCCESS);

  // Verify field classification helpers.
  for (int di = 0; di < enzo::chem::kNumCoupledDustSpecies; ++di) {
    const int ft = CoupledDustBase + di;
    REQUIRE(enzo::chem::is_coupled_dust_density(ft));
    REQUIRE(enzo::chem::is_passive_mass_scalar(ft));
    REQUIRE(enzo::prolong::is_positive_baryon_field_type(ft));
  }

  // 3a. Cold dense H2 formation: small grains (f_S=1) vs large grains (f_S=0) at equal dust mass.
  const Real n_H = static_cast<Real>(100.0);
  const Real T_init = static_cast<Real>(50.0);
  const Real Z_sol = static_cast<Real>(0.0134);
  const Real dt_step = static_cast<Real>(0.05);  // 0.05 Myr

  dp.enable_accretion = 0;
  dp.enable_shattering = 0;
  dp.enable_coagulation = 0;
  dp.initial_small_fraction = static_cast<Real>(1.0);
  auto g_small = make_dust_test_grid(8, false);
  fill_uniform_dust_grid(*g_small, n_H, T_init, Z_sol);
  g_small->SetTimeStep(dt_step);

  dp.initial_small_fraction = static_cast<Real>(0.0);
  auto g_large = make_dust_test_grid(8, false);
  fill_uniform_dust_grid(*g_large, n_H, T_init, Z_sol);
  g_large->SetTimeStep(dt_step);

  const int ci = 4 + (4 + 4 * 8) * 8;
  auto read_f = [](grid &g, field_type ft, int c) -> double {
    const int idx = g.FindBaryonFieldIndex(ft);
    REQUIRE(idx >= 0);
    return static_cast<double>(g.AccessBaryonFieldArray()[idx][c]);
  };

  // Verify initial dust mass matches between g_small and g_large and Metallicity is invariant.
  double d_small0 = 0.0, d_large0 = 0.0;
  for (int di = 0; di < 6; ++di) {
    const auto ft = static_cast<field_type>(CoupledDustBase + di);
    d_small0 += read_f(*g_small, ft, ci);
    d_large0 += read_f(*g_large, ft, ci);
  }
  REQUIRE(d_small0 > 0.0);
  REQUIRE_NEAR(d_small0, d_large0, fp_tol(), 1.0e-18);

  // Execute via batch driver (automatically runs GPU offload when gpu_active()).
  grid *batch_grids[2] = {g_small.get(), g_large.get()};
  REQUIRE(EnzoSolveRateAndCoolEquationsBatch(batch_grids, 2, FALSE, Real(1.0), Real(0.5)) ==
          SUCCESS);
  g_small->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
  g_large->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);

  const double h2_small = read_f(*g_small, H2IDensity, ci);
  const double h2_large = read_f(*g_large, H2IDensity, ci);
  const double ratio = h2_small / std::max(h2_large, 1.0e-30);
  // Small grains (a_S = 0.01 um) have 10x larger area-to-mass ratio than large grains (0.10 um).
  REQUIRE(ratio > 8.5 && ratio < 11.5);

  // 3b. Full fused kinetics conservation across SolveRateAndCoolEquations (accretion ON).
  dp.enable_accretion = 1;
  dp.enable_shattering = 1;
  dp.enable_coagulation = 1;
  dp.initial_small_fraction = static_cast<Real>(0.5);
  auto g_cons = make_dust_test_grid(8, false);
  fill_uniform_dust_grid(*g_cons, static_cast<Real>(100.0), static_cast<Real>(30.0), Z_sol);
  g_cons->SetTimeStep(static_cast<Real>(1.0));  // 1 Myr

  auto get_totals = [&](grid &g) {
    return compute_five_elements(read_f(g, DustCarbonSmall, ci), read_f(g, DustCarbonLarge, ci),
                                 read_f(g, DustMgSilSmall, ci), read_f(g, DustMgSilLarge, ci),
                                 read_f(g, DustFeSilSmall, ci), read_f(g, DustFeSilLarge, ci),
                                 read_f(g, enzo::chem::primary_element_field(6), ci),
                                 read_f(g, enzo::chem::primary_element_field(8), ci),
                                 read_f(g, enzo::chem::primary_element_field(12), ci),
                                 read_f(g, enzo::chem::primary_element_field(14), ci),
                                 read_f(g, enzo::chem::primary_element_field(26), ci));
  };
  const auto tot0 = get_totals(*g_cons);
  const double rho_cons = read_f(*g_cons, Density, ci);
  // Verify no double-depletion occurred during grid initialization: gas+dust == seeded solar.
  REQUIRE_NEAR(tot0.C, rho_cons * enzo::chem::ScaledSolarMassFraction(Z_sol, 6, 0), fp_tol(),
               1.0e-18);
  REQUIRE_NEAR(tot0.O, rho_cons * enzo::chem::ScaledSolarMassFraction(Z_sol, 8, 0), fp_tol(),
               1.0e-18);
  REQUIRE_NEAR(tot0.Mg, rho_cons * enzo::chem::ScaledSolarMassFraction(Z_sol, 12, 0), fp_tol(),
               1.0e-18);
  REQUIRE_NEAR(tot0.Si, rho_cons * enzo::chem::ScaledSolarMassFraction(Z_sol, 14, 0), fp_tol(),
               1.0e-18);
  REQUIRE_NEAR(tot0.Fe, rho_cons * enzo::chem::ScaledSolarMassFraction(Z_sol, 26, 0), fp_tol(),
               1.0e-18);

  // Verify InitializeGridCoupledDustFields is idempotent on repeat calls.
  const double d_cons_pre_idem =
      read_f(*g_cons, DustCarbonSmall, ci) + read_f(*g_cons, DustCarbonLarge, ci) +
      read_f(*g_cons, DustMgSilSmall, ci) + read_f(*g_cons, DustMgSilLarge, ci) +
      read_f(*g_cons, DustFeSilSmall, ci) + read_f(*g_cons, DustFeSilLarge, ci);
  enzo::dust::InitializeGridCoupledDustFields(*g_cons, dp);
  const auto tot0_idem = get_totals(*g_cons);
  const double d_cons0 = read_f(*g_cons, DustCarbonSmall, ci) +
                         read_f(*g_cons, DustCarbonLarge, ci) +
                         read_f(*g_cons, DustMgSilSmall, ci) + read_f(*g_cons, DustMgSilLarge, ci) +
                         read_f(*g_cons, DustFeSilSmall, ci) + read_f(*g_cons, DustFeSilLarge, ci);
  REQUIRE_NEAR(d_cons0, d_cons_pre_idem, fp_tol(), 1.0e-18);
  REQUIRE_NEAR(tot0_idem.C, tot0.C, fp_tol(), 1.0e-18);
  REQUIRE_NEAR(tot0_idem.O, tot0.O, fp_tol(), 1.0e-18);
  REQUIRE_NEAR(tot0_idem.Mg, tot0.Mg, fp_tol(), 1.0e-18);
  REQUIRE_NEAR(tot0_idem.Si, tot0.Si, fp_tol(), 1.0e-18);
  REQUIRE_NEAR(tot0_idem.Fe, tot0.Fe, fp_tol(), 1.0e-18);

  // Verify InitializeGalaxyGridChemicalTracerFields with disk-only overrides avoids double
  // depletion on un-overridden halo cells while conserving elements on disk cells too.
  {
    auto g_gal = make_dust_test_grid(8, false);
    fill_uniform_dust_grid(*g_gal, static_cast<Real>(10.0), static_cast<Real>(100.0), Z_sol);
    const int ntot_g = g_gal->GetGridSize();
    std::vector<std::uint8_t> is_disk(static_cast<std::size_t>(ntot_g), 0U);
    is_disk[static_cast<std::size_t>(ci)] = 1U;
    const int ci_halo = ci + 1;
    auto chem_gal = chem;
    chem_gal.galaxy_disk_fractions.clear();
    chem_gal.galaxy_halo_fractions.clear();
    for (int z : chem_gal.atomic_numbers) {
      if (z >= 3) {
        chem_gal.galaxy_disk_fractions.push_back(
            enzo::chem::ScaledSolarMassFraction(2.0 * Z_sol, z, 0));
      }
    }
    enzo::chem::InitializeGalaxyGridChemicalTracerFields(*g_gal, is_disk, chem_gal);
    const double rho_gal = read_f(*g_gal, Density, ci);
    const auto tot_disk = get_totals(*g_gal);
    const auto tot_halo = compute_five_elements(
        read_f(*g_gal, DustCarbonSmall, ci_halo), read_f(*g_gal, DustCarbonLarge, ci_halo),
        read_f(*g_gal, DustMgSilSmall, ci_halo), read_f(*g_gal, DustMgSilLarge, ci_halo),
        read_f(*g_gal, DustFeSilSmall, ci_halo), read_f(*g_gal, DustFeSilLarge, ci_halo),
        read_f(*g_gal, enzo::chem::primary_element_field(6), ci_halo),
        read_f(*g_gal, enzo::chem::primary_element_field(8), ci_halo),
        read_f(*g_gal, enzo::chem::primary_element_field(12), ci_halo),
        read_f(*g_gal, enzo::chem::primary_element_field(14), ci_halo),
        read_f(*g_gal, enzo::chem::primary_element_field(26), ci_halo));
    REQUIRE_NEAR(tot_disk.C, rho_gal * enzo::chem::ScaledSolarMassFraction(2.0 * Z_sol, 6, 0),
                 fp_tol(), 1.0e-18);
    REQUIRE_NEAR(tot_halo.C, rho_gal * enzo::chem::ScaledSolarMassFraction(Z_sol, 6, 0), fp_tol(),
                 1.0e-18);
    REQUIRE_NEAR(tot_halo.Fe, rho_gal * enzo::chem::ScaledSolarMassFraction(Z_sol, 26, 0), fp_tol(),
                 1.0e-18);
  }

  grid *cons_arr[1] = {g_cons.get()};
  REQUIRE(EnzoSolveRateAndCoolEquationsBatch(cons_arr, 1, FALSE, Real(1.0), Real(0.5)) == SUCCESS);
  g_cons->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);

  const auto tot1 = get_totals(*g_cons);
  const double d_cons1 = read_f(*g_cons, DustCarbonSmall, ci) +
                         read_f(*g_cons, DustCarbonLarge, ci) +
                         read_f(*g_cons, DustMgSilSmall, ci) + read_f(*g_cons, DustMgSilLarge, ci) +
                         read_f(*g_cons, DustFeSilSmall, ci) + read_f(*g_cons, DustFeSilLarge, ci);
  REQUIRE(d_cons1 > d_cons0);
  REQUIRE_NEAR(tot1.C, tot0.C, fp_tol(), 1.0e-18);
  REQUIRE_NEAR(tot1.O, tot0.O, fp_tol(), 1.0e-18);
  REQUIRE_NEAR(tot1.Mg, tot0.Mg, fp_tol(), 1.0e-18);
  REQUIRE_NEAR(tot1.Si, tot0.Si, fp_tol(), 1.0e-18);
  REQUIRE_NEAR(tot1.Fe, tot0.Fe, fp_tol(), 1.0e-18);

  // 3c. Live-dust Bakes & Tielens PE heating + zero double-counting of legacy PE / PeHeatingRate.
  dp.enable_accretion = 0;
  dp.enable_sputtering = 0;
  dp.enable_shattering = 0;
  dp.enable_coagulation = 0;
  dp.couple_h2 = 0;
  dp.couple_pe_heat = 1;
  dp.habing_g0 = static_cast<Real>(0.0);
  PhotoelectricHeating = 1;  // intentionally ON to prove CoupledDust suppresses double-counting!
  PhotoelectricHeatingRate = static_cast<Real>(1.0e-22);  // huge dummy value if double-counted

  auto g_pe = make_dust_test_grid(8, /*add_fuv_pe_fields=*/true);
  fill_uniform_dust_grid(*g_pe, static_cast<Real>(1.0), static_cast<Real>(100.0), Z_sol,
                         static_cast<Real>(1.0e-12), static_cast<Real>(1.0e-2));
  Real d_u = 1, l_u = 1, t_u = 1, ti_u = 1, v_u = 1;
  REQUIRE(GetUnits(&d_u, &l_u, &t_u, &ti_u, &v_u, g_pe->ReturnTime()) == SUCCESS);

  // Populate FUVRate corresponding to G0 = 10.0 and huge dummy PeHeatingRate to test suppression.
  const double g0_target = 10.0;
  const double fuv_flux_cgs = g0_target * enzo::pe::kHabingFluxCgs;
  const double fuv_code = fuv_flux_cgs / (static_cast<double>(d_u) * static_cast<double>(v_u) *
                                          static_cast<double>(v_u) * static_cast<double>(v_u));
  const int f_fuv = g_pe->FindBaryonFieldIndex(FUVRate);
  const int f_pe = g_pe->FindBaryonFieldIndex(PeHeatingRate);
  const int ntot = 8 * 8 * 8;
  for (int c = 0; c < ntot; ++c) {
    g_pe->AccessBaryonFieldArray()[f_fuv][c] = static_cast<Real>(fuv_code);
    g_pe->AccessBaryonFieldArray()[f_pe][c] = static_cast<Real>(1.0e10);  // must be ignored!
  }
  const Real dt_pe = static_cast<Real>(1.0e-4);  // 100 yr (short -> linear dE = Q_PE/rho * dt)
  g_pe->SetTimeStep(dt_pe);

  const double e0 = read_f(*g_pe, InternalEnergy, ci);
  const auto derived = enzo::dust::MakeCoupledDustDerived(dp);
  const auto diag = enzo::dust::ComputeDustDiagnostics(
      static_cast<Real>(read_f(*g_pe, DustCarbonSmall, ci)),
      static_cast<Real>(read_f(*g_pe, DustCarbonLarge, ci)),
      static_cast<Real>(read_f(*g_pe, DustMgSilSmall, ci)),
      static_cast<Real>(read_f(*g_pe, DustMgSilLarge, ci)),
      static_cast<Real>(read_f(*g_pe, DustFeSilSmall, ci)),
      static_cast<Real>(read_f(*g_pe, DustFeSilLarge, ci)), Z_sol,
      static_cast<Real>(read_f(*g_pe, Density, ci)), d_u, derived);
  const double n_h_pe = (read_f(*g_pe, HIDensity, ci) + read_f(*g_pe, HIIDensity, ci) +
                         read_f(*g_pe, H2IDensity, ci)) *
                        static_cast<double>(d_u) / mh;
  const double n_e = read_f(*g_pe, ElectronDensity, ci) * static_cast<double>(d_u) / mh;
  const double q_pe_expected = static_cast<double>(enzo::dust::DustPhotoelectricHeatingCgs(
      static_cast<Real>(100.0), static_cast<Real>(n_h_pe), static_cast<Real>(n_e), diag.n_d_sigma_d,
      static_cast<Real>(g0_target)));
  const double rho_cgs = read_f(*g_pe, Density, ci) * static_cast<double>(d_u);
  const double de_expected_code = (q_pe_expected / rho_cgs) *
                                  (static_cast<double>(dt_pe) * static_cast<double>(ti_u)) /
                                  (static_cast<double>(v_u) * static_cast<double>(v_u));

  grid *pe_arr[1] = {g_pe.get()};
  REQUIRE(EnzoSolveRateAndCoolEquationsBatch(pe_arr, 1, FALSE, Real(1.0), Real(0.5)) == SUCCESS);
  g_pe->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
  const double de_actual = read_f(*g_pe, InternalEnergy, ci) - e0;
  // Heating dominates over 100 K primordial cooling; within 5% of pure analytic Bakes & Tielens
  // and orders of magnitude below the dummy PeHeatingRate / PhotoelectricHeatingRate!
  REQUIRE(de_actual > 0.0);
  REQUIRE_NEAR(de_actual, de_expected_code, 0.05, 0.0);

  // 3d. ComputeCoolingTime smoke check on host & GPU with CoupledDust active.
  std::vector<Real> cool_time(static_cast<std::size_t>(ntot), static_cast<Real>(0.0));
  REQUIRE(g_pe->ComputeCoolingTime(cool_time.data()) == SUCCESS);
  REQUIRE(std::isfinite(static_cast<double>(cool_time[static_cast<std::size_t>(ci)])));
  REQUIRE(cool_time[static_cast<std::size_t>(ci)] > static_cast<Real>(0.0));

  // 3e. ComovingCoordinates = 1 parity check (z_i = 99, z = 4 -> a = 20, a^2 = 400, 1+z = 5):
  // verifies build_rate_cool_params inv_pe_conv_a3, fuv_flux_to_g0, dx_proper_cgs, and live-dust
  // PE heating + optically thin proper-cell FUV self-shielding match MakePEUnitContext.
  {
    ComovingCoordinates = 1;
    OmegaMatterNow = 0.3;
    OmegaLambdaNow = 0.7;
    OmegaRadiationNow = 0.0;
    HubbleConstantNow = 0.7;
    InitialRedshift = 99.0;
    FinalRedshift = 0.0;
    ComovingBoxSize = 1.0;
    CosmologyTableNumberOfBins = 1000;
    CosmologyTableLogaInitial = -6.0;
    CosmologyTableLogaFinal = 0.0;
    delete[] CosmologyTableLoga;
    delete[] CosmologyTableLogt;
    CosmologyTableLoga = nullptr;
    CosmologyTableLogt = nullptr;
    REQUIRE(InitializeCosmologyTable() == SUCCESS);
    REQUIRE(CosmologyComputeTimeFromRedshift(InitialRedshift, &InitialTimeInCodeUnits) == SUCCESS);

    FLOAT t_z4 = FLOAT(0.0);
    REQUIRE(CosmologyComputeTimeFromRedshift(FLOAT(4.0), &t_z4) == SUCCESS);
    FLOAT a_z4 = FLOAT(1.0), dadt_z4 = FLOAT(0.0);
    REQUIRE(CosmologyComputeExpansionFactor(t_z4, &a_z4, &dadt_z4) == SUCCESS);
    REQUIRE(a_z4 > FLOAT(15.0));

    Real cd_u = 1, cl_u = 1, ct_u = 1, cti_u = 1, cv_u = 1;
    REQUIRE(GetUnits(&cd_u, &cl_u, &ct_u, &cti_u, &cv_u, t_z4) == SUCCESS);
    REQUIRE(InitializeRateData(t_z4) == SUCCESS);

    auto &indiv_p = enzo::star::GlobalIndividualStarParams();
    indiv_p.reset_defaults();
    indiv_p.fuv_heating = 1;
    indiv_p.rt_optically_thin_fuv = 1;

    const Real a_u = static_cast<Real>(1.0 / (1.0 + static_cast<double>(InitialRedshift)));
    const int d_dims[3] = {8, 8, 8};
    const int d_s[3] = {3, 3, 3};
    const int d_e[3] = {4, 4, 4};
    const Real dx_code = static_cast<Real>(1.0 / 8.0);
    const auto rcp = enzo::cooling::build_rate_cool_params(
        d_dims, d_s, d_e, 3, Real(1.0e-6), dx_code, static_cast<Real>(a_z4), a_u, cd_u, cl_u, ct_u,
        cti_u, MultiSpecies, 1, 0, 0, DualEnergyFormalism, static_cast<int>(HydroMethod), 0, 0, 0,
        0, Real(0.0), Real(0.0), Real(0.0), 0);
    const auto pe_ctx_c = enzo::pe::MakePEUnitContext(
        static_cast<double>(cd_u), static_cast<double>(cl_u), static_cast<double>(ct_u),
        static_cast<double>(cti_u), static_cast<double>(cv_u),
        static_cast<double>(indiv_p.fuv_temperature_cutoff), 0.0, 0.76, Gamma, Mu, MultiSpecies, 1,
        true, false, false);
    const double a3_z4 =
        static_cast<double>(a_z4) * static_cast<double>(a_z4) * static_cast<double>(a_z4);
    REQUIRE_NEAR(rcp.inv_pe_conv_a3, pe_ctx_c.inv_pe_conv / a3_z4, 1.0e-4, 0.0);
    REQUIRE_NEAR(rcp.fuv_flux_to_g0, pe_ctx_c.flux_conv / enzo::pe::kHabingFluxCgs, 1.0e-4, 0.0);
    REQUIRE_NEAR(rcp.dx_proper_cgs, static_cast<double>(dx_code) * static_cast<double>(cl_u),
                 1.0e-6, 0.0);
    // Comoving dx_cgs is (1+z) = 5x larger than proper dx_proper_cgs.
    REQUIRE_NEAR(rcp.dx_cgs / rcp.dx_proper_cgs, 5.0, 1.0e-4, 0.0);

    // Run EnzoSolveRateAndCoolEquationsBatch at z = 4 on a refined zoom grid (dx_proper ~ 70 pc)
    // and verify live-dust PE heating with optically thin proper-cell attenuation matches
    // analytic Bakes & Tielens (within 5%), cleanly distinguishing proper vs 5x comoving tau.
    PhotoelectricHeating = 0;
    auto g_c = make_dust_test_grid(8, /*add_fuv_pe_fields=*/true, /*box_width=*/FLOAT(2.0e-3));
    g_c->SetTime(t_z4);
    const Real rho_c_code = static_cast<Real>(1.0 * mh / static_cast<double>(cd_u));
    const Real fH_c = CoolData.HydrogenFractionByMass;
    const Real rho_H_c = rho_c_code * fH_c;
    const Real rho_He_c = rho_c_code * (Real(1.0) - fH_c - Z_sol);
    const Real rho_HII_c = rho_H_c * static_cast<Real>(1.0e-2);
    const Real rho_HI_c = rho_H_c - rho_HII_c;
    const Real nd_c = rho_HI_c + rho_HII_c + rho_HII_c + static_cast<Real>(0.25) * rho_He_c;
    const Real eint_c =
        (static_cast<Real>(100.0) / ct_u) * nd_c / (rho_c_code * (Gamma - static_cast<Real>(1.0)));
    auto set_c = [&](field_type ft, Real v) {
      const int idx = g_c->FindBaryonFieldIndex(ft);
      if (idx >= 0) {
        Real *ptr = g_c->AccessBaryonFieldArray()[idx];
        for (int c = 0; c < ntot; ++c) {
          ptr[c] = v;
        }
      }
    };
    set_c(Density, rho_c_code);
    set_c(TotalEnergy, eint_c);
    set_c(InternalEnergy, eint_c);
    set_c(Velocity1, Real(0.0));
    set_c(Velocity2, Real(0.0));
    set_c(Velocity3, Real(0.0));
    set_c(ElectronDensity, rho_HII_c);
    set_c(HIDensity, rho_HI_c);
    set_c(HIIDensity, rho_HII_c);
    set_c(HeIDensity, rho_He_c);
    set_c(HeIIDensity, tiny_number * rho_c_code);
    set_c(HeIIIDensity, tiny_number * rho_c_code);
    set_c(HMDensity, tiny_number * rho_c_code);
    set_c(H2IDensity, tiny_number * rho_c_code);
    set_c(H2IIDensity, tiny_number * rho_c_code);
    set_c(Metallicity, rho_c_code * Z_sol);
    enzo::chem::InitializeGridChemicalTracerFields(*g_c, nullptr, enzo::chem::GlobalConfig());

    // Set FUVRate corresponding to G0 = 50 in code units using pe_ctx_c.flux_conv.
    const double g0_cosmo = 50.0;
    const double fuv_code_c = (g0_cosmo * enzo::pe::kHabingFluxCgs) * pe_ctx_c.inv_flux_conv;
    set_c(FUVRate, static_cast<Real>(fuv_code_c));
    set_c(PeHeatingRate, Real(0.0));

    // Short physical dt = 10 yr so cooling is negligible and dE is purely linear PE heating.
    const Real dt_c = static_cast<Real>((10.0 * yr_s) / static_cast<double>(cti_u));
    g_c->SetTimeStep(dt_c);

    const double e0_c = read_f(*g_c, InternalEnergy, ci);
    const auto diag_c = enzo::dust::ComputeDustDiagnostics(
        static_cast<Real>(read_f(*g_c, DustCarbonSmall, ci)),
        static_cast<Real>(read_f(*g_c, DustCarbonLarge, ci)),
        static_cast<Real>(read_f(*g_c, DustMgSilSmall, ci)),
        static_cast<Real>(read_f(*g_c, DustMgSilLarge, ci)),
        static_cast<Real>(read_f(*g_c, DustFeSilSmall, ci)),
        static_cast<Real>(read_f(*g_c, DustFeSilLarge, ci)), Z_sol, rho_c_code, cd_u, derived);
    const double dx_prop_cm =
        static_cast<double>(g_c->GetCellWidth(0, 0)) * static_cast<double>(cl_u);
    const double tau_prop = static_cast<double>(enzo::dust::kQAbsFUV) *
                            static_cast<double>(diag_c.n_d_sigma_d) * dx_prop_cm;
    REQUIRE(tau_prop > 0.1 && tau_prop < 2.0);
    const double g0_eff_c = g0_cosmo * std::exp(-tau_prop);
    const double nh_c = static_cast<double>(rho_H_c) * static_cast<double>(cd_u) / mh;
    const double ne_c = static_cast<double>(rho_HII_c) * static_cast<double>(cd_u) / mh;
    const double q_pe_c = static_cast<double>(enzo::dust::DustPhotoelectricHeatingCgs(
        static_cast<Real>(100.0), static_cast<Real>(nh_c), static_cast<Real>(ne_c),
        diag_c.n_d_sigma_d, static_cast<Real>(g0_eff_c)));
    const double rho_cgs_c = static_cast<double>(rho_c_code) * static_cast<double>(cd_u);
    const double de_exp_c = (q_pe_c / rho_cgs_c) *
                            (static_cast<double>(dt_c) * static_cast<double>(cti_u)) /
                            (static_cast<double>(cv_u) * static_cast<double>(cv_u));

    grid *c_arr[1] = {g_c.get()};
    REQUIRE(EnzoSolveRateAndCoolEquationsBatch(c_arr, 1, FALSE, Real(1.0), Real(0.5)) == SUCCESS);
    g_c->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
    const double de_act_c = read_f(*g_c, InternalEnergy, ci) - e0_c;
    REQUIRE(de_act_c > 0.0);
    REQUIRE_NEAR(de_act_c, de_exp_c, 0.05, 0.0);

    indiv_p.reset_defaults();
    ComovingCoordinates = 0;
  }

  PhotoelectricHeating = 0;
  enzo::dust::ResetCoupledDustDefaults();
}

// ============================================================================
// Test 4: Live-dust Moray FUV optical depth & optically thin PE diagnostic
// ============================================================================
void test_live_dust_fuv_and_moray() {
  enzo::dust::CoupledDustParams dp{};
  dp.enabled = 1;
  const auto derived = enzo::dust::MakeCoupledDustDerived(dp);

  const double dens_u = mh;
  const double len_u = pc_cm;
  const Real rho = static_cast<Real>(10.0);
  const Real d_mass = static_cast<Real>(0.05);  // fixed dust mass

  // Compare small-only vs large-only FUV optical depth over 1 cell segment.
  const auto diag_s = enzo::dust::ComputeDustDiagnostics(d_mass, Real(0.0), Real(0.0), Real(0.0),
                                                         Real(0.0), Real(0.0), Real(0.0), rho,
                                                         static_cast<Real>(dens_u), derived);
  const auto diag_l = enzo::dust::ComputeDustDiagnostics(Real(0.0), d_mass, Real(0.0), Real(0.0),
                                                         Real(0.0), Real(0.0), Real(0.0), rho,
                                                         static_cast<Real>(dens_u), derived);
  const double tau_small = enzo::pe::ComputeRaySegmentFUVOpticalDepthLiveDust(
      static_cast<double>(diag_s.n_d_sigma_d), 0.5, len_u);
  const double tau_large = enzo::pe::ComputeRaySegmentFUVOpticalDepthLiveDust(
      static_cast<double>(diag_l.n_d_sigma_d), 0.5, len_u);
  REQUIRE(tau_small > 0.0 && tau_large > 0.0);
  REQUIRE_NEAR(tau_small / tau_large, 10.0, 1.0e-6, 0.0);

  const double expected_tau = static_cast<double>(enzo::dust::kQAbsFUV) *
                              static_cast<double>(diag_s.n_d_sigma_d) * (0.5 * len_u);
  REQUIRE_NEAR(tau_small, expected_tau, fp_tol(), 1.0e-18);

#ifdef TRANSFER
  const Real d_arr[1] = {rho};
  const Real ds_arr[1] = {d_mass};
  const Real z_arr[1] = {Real(0.0)};
  const auto seg_dev = enzo_rt::DeviceEvaluateFUVCellSegment(
      d_arr, z_arr, z_arr, z_arr, z_arr, z_arr, z_arr, z_arr, 0, 2, 0.76, dens_u, len_u, FLOAT(0.5),
      Real(1.0), FLOAT(1.0), Real(1.0e50), Real(8.5), 1.0, ds_arr, z_arr, z_arr, z_arr, z_arr,
      z_arr, /*use_live_dust=*/true, &derived);
  REQUIRE_NEAR(seg_dev.dtau, tau_small, fp_tol(), 1.0e-18);
  REQUIRE(seg_dev.dP > Real(0.0));
  REQUIRE(seg_dev.dfuv_rate > Real(0.0));
#endif

  // Optically thin live-dust diagnostic PE heating with self-shielding & T cutoff.
  const double temp_u = 1.0;
  const double time_u = Myr_s;
  const double vel_u = 1.0e5;
  auto pe_ctx = enzo::pe::MakePEUnitContext(dens_u, len_u, temp_u, time_u, vel_u, 2.0e4, 0.05, 0.76,
                                            Real(5.0 / 3.0), Real(0.6), 2, 0, true, false, false);
  pe_ctx.use_live_dust = 1U;
  pe_ctx.dust_derived = derived;

  const Real rho_HI = rho * Real(0.75);
  const Real rho_HII = rho * Real(0.01);
  const Real rho_HeI = rho * Real(0.24);
  const Real rho_De = rho_HII;
  const Real nd = rho_HI + rho_HII + rho_De + Real(0.25) * rho_HeI;
  const Real eint_cold = Real(100.0) * nd / (rho * (Real(5.0 / 3.0) - Real(1.0)));
  const Real eint_hot = Real(5.0e4) * nd / (rho * (Real(5.0 / 3.0) - Real(1.0)));

  const Real pe_cold = enzo::pe::EvaluateCellPEHeatingCodeLiveDust(
      pe_ctx, 5.0 * enzo::pe::kHabingFluxCgs, 0.5 * pc_cm, rho, eint_cold, eint_cold, Real(0.0),
      Real(0.0), Real(0.0), Real(0.0), Real(0.0), Real(0.0), rho_HI, rho_HII, rho_HeI, Real(0.0),
      Real(0.0), Real(0.0), Real(0.0), Real(0.0), rho_De, Real(0.0), d_mass, Real(0.0), Real(0.0),
      Real(0.0), Real(0.0), Real(0.0));
  const Real pe_hot = enzo::pe::EvaluateCellPEHeatingCodeLiveDust(
      pe_ctx, 5.0 * enzo::pe::kHabingFluxCgs, 0.5 * pc_cm, rho, eint_hot, eint_hot, Real(0.0),
      Real(0.0), Real(0.0), Real(0.0), Real(0.0), Real(0.0), rho_HI, rho_HII, rho_HeI, Real(0.0),
      Real(0.0), Real(0.0), Real(0.0), Real(0.0), rho_De, Real(0.0), d_mass, Real(0.0), Real(0.0),
      Real(0.0), Real(0.0), Real(0.0));
  REQUIRE(pe_cold > Real(0.0));
  REQUIRE(pe_hot == Real(0.0));  // above 2e4 K cutoff

  // High-temperature Bakes & Tielens efficiency cap: at T = 1e7 K, high n_e, eps_pe must stay
  // bounded by the 2e4 K recombination cap (and strictly <= 1.0).
  const Real g0_hi = Real(10.0);
  const Real q_pe_1e7 = enzo::dust::DustPhotoelectricHeatingCgs(
      Real(1.0e7), Real(1.0e3), Real(1.0e3), diag_s.n_d_sigma_d, g0_hi);
  const Real q_pe_2e4 = enzo::dust::DustPhotoelectricHeatingCgs(
      Real(2.0e4), Real(1.0e3), Real(1.0e3), diag_s.n_d_sigma_d, g0_hi);
  const Real q_pe_max = static_cast<Real>(1.3e-3) * g0_hi * diag_s.n_d_sigma_d;
  REQUIRE(q_pe_1e7 > Real(0.0));
  REQUIRE(q_pe_1e7 < q_pe_max);
  REQUIRE(q_pe_1e7 <= q_pe_2e4);
}

// ============================================================================
// Test 5: Stellar dust condensation (AGB C/O gating, CCSN, Pop III, SNIa)
// ============================================================================
void test_stellar_dust_condensation() {
  TopGridData meta{};
  reset_test_globals(meta);
  auto &dp = enzo::dust::GlobalCoupledDustParams();
  auto &chem = enzo::chem::GlobalConfig();
  dp.enabled = 0;
  const auto ch_off = enzo::star::BuildIndividualStarYieldChannels();
  for (field_type ft : ch_off) {
    REQUIRE(!enzo::chem::is_coupled_dust_density(ft));
  }

  dp.enabled = 1;
  dp.stellar_condensation = 1;
  dp.stellar_small_fraction = static_cast<Real>(0.25);
  enzo::dust::FinalizeCoupledDustConfig(chem, dp);
  enzo::chem::FinalizeChemicalRegistryConfig(MultiMetals, chem);
  const auto ch_on = enzo::star::BuildIndividualStarYieldChannels();
  int dust_ch_count = 0;
  for (field_type ft : ch_on) {
    if (enzo::chem::is_coupled_dust_density(ft)) {
      ++dust_ch_count;
    }
  }
  REQUIRE(dust_ch_count == 6);

  // 5a. Direct AGB C-rich vs O-rich stoichiometric condensation checks.
  const double a_c = enzo::chem::AtomicWeightAmu(6);
  const double a_o = enzo::chem::AtomicWeightAmu(8);
  // C-rich AGB: C/O > 1 -> excess C condenses, zero silicates.
  {
    const double mC = 0.20, mO = 0.10, mMg = 0.02, mSi = 0.02, mFe = 0.02;
    const double excess_c = mC - (a_c / a_o) * mO;
    REQUIRE(excess_c > 0.0);
    const auto res =
        enzo::dust::ComputeStoichiometricCondensation(excess_c, mO, mMg, mSi, mFe, 0.20, 0.0);
    REQUIRE_NEAR(res.d_C, 0.20 * excess_c, 1.0e-12, 0.0);
    REQUIRE(res.d_MgSil == 0.0 && res.d_FeSil == 0.0);
    REQUIRE_NEAR(res.consumed_C, res.d_C, 1.0e-12, 0.0);
    REQUIRE(res.consumed_O == 0.0);
  }
  // O-rich AGB: C/O < 1 -> excess O condenses silicates, zero carbon dust.
  {
    const double mC = 0.05, mO = 0.30, mMg = 0.02, mSi = 0.02, mFe = 0.03;
    const double excess_o = mO - (a_o / a_c) * mC;
    REQUIRE(excess_o > 0.0);
    const auto res =
        enzo::dust::ComputeStoichiometricCondensation(mC, excess_o, mMg, mSi, mFe, 0.0, 0.20);
    REQUIRE(res.d_C == 0.0);
    REQUIRE(res.d_MgSil > 0.0 && res.d_FeSil > 0.0);
    REQUIRE_NEAR(res.consumed_Mg, static_cast<double>(enzo::dust::kMgInMgSil) * res.d_MgSil,
                 1.0e-12, 0.0);
    REQUIRE_NEAR(res.consumed_Fe, static_cast<double>(enzo::dust::kFeInFeSil) * res.d_FeSil,
                 1.0e-12, 0.0);
  }

  // 5b. Untabulated Pop III Type II SN vs SNIa through EvaluateAndAdvanceIndividualStarFeedback.
  // Verify Pop III SN condenses dust & deducts from gas-phase C/O/Mg/Si/Fe while SNIa condenses 0.
  {
    Star p3_star;
    p3_star.SetType(PARTICLE_TYPE_INDIVIDUAL_STAR_POPIII);
    p3_star.SetMass(static_cast<Real>(20.0));
    p3_star.SetBirthMass(static_cast<Real>(20.0));
    p3_star.SetMetallicity(static_cast<Real>(0.0));
    p3_star.SetFeedbackFlag(INDIVIDUAL_STAR_POPIIISN);

    enzo::star::IndividualStarFeedbackEvent ev_p3{};
    REQUIRE(enzo::star::EvaluateAndAdvanceIndividualStarFeedback(
        p3_star, FLOAT(1.0), Real(0.01), Real(0.05), GlobalDensityUnits, GlobalLengthUnits,
        GlobalTimeUnits, GlobalLengthUnits / GlobalTimeUnits, ch_on, ev_p3));

    double d_sum_s = 0.0, d_sum_l = 0.0;
    double d_c = 0.0, d_mg = 0.0, d_fe = 0.0;
    double gas_c = 0.0, gas_o = 0.0, gas_mg = 0.0, gas_si = 0.0, gas_fe = 0.0;
    for (std::size_t i = 0; i < ch_on.size(); ++i) {
      const field_type ft = ch_on[i];
      const double y = ev_p3.channel_yields_msun[i];
      if (ft == DustCarbonSmall) {
        d_sum_s += y;
        d_c += y;
      } else if (ft == DustCarbonLarge) {
        d_sum_l += y;
        d_c += y;
      } else if (ft == DustMgSilSmall) {
        d_sum_s += y;
        d_mg += y;
      } else if (ft == DustMgSilLarge) {
        d_sum_l += y;
        d_mg += y;
      } else if (ft == DustFeSilSmall) {
        d_sum_s += y;
        d_fe += y;
      } else if (ft == DustFeSilLarge) {
        d_sum_l += y;
        d_fe += y;
      } else if (ft == enzo::chem::primary_element_field(6)) {
        gas_c = y;
      } else if (ft == enzo::chem::primary_element_field(8)) {
        gas_o = y;
      } else if (ft == enzo::chem::primary_element_field(12)) {
        gas_mg = y;
      } else if (ft == enzo::chem::primary_element_field(14)) {
        gas_si = y;
      } else if (ft == enzo::chem::primary_element_field(26)) {
        gas_fe = y;
      }
    }
    const double d_tot = d_sum_s + d_sum_l;
    REQUIRE(d_tot > 0.0);
    REQUIRE_NEAR(d_sum_s / d_tot, 0.25, 1.0e-12, 0.0);
    // Exact gas+dust conservation against untabulated solar-scaled metal ejecta.
    const double z_ej = ev_p3.ejecta_metal_msun / ev_p3.ejecta_mass_msun;
    const auto totals =
        compute_five_elements(d_c, 0.0, d_mg, 0.0, d_fe, 0.0, gas_c, gas_o, gas_mg, gas_si, gas_fe);
    REQUIRE_NEAR(totals.C, ev_p3.ejecta_mass_msun * enzo::chem::ScaledSolarMassFraction(z_ej, 6, 0),
                 1.0e-12, 1.0e-18);
    REQUIRE_NEAR(totals.O, ev_p3.ejecta_mass_msun * enzo::chem::ScaledSolarMassFraction(z_ej, 8, 0),
                 1.0e-12, 1.0e-18);
    REQUIRE_NEAR(totals.Mg,
                 ev_p3.ejecta_mass_msun * enzo::chem::ScaledSolarMassFraction(z_ej, 12, 0), 1.0e-12,
                 1.0e-18);
    REQUIRE_NEAR(totals.Si,
                 ev_p3.ejecta_mass_msun * enzo::chem::ScaledSolarMassFraction(z_ej, 14, 0), 1.0e-12,
                 1.0e-18);
    REQUIRE_NEAR(totals.Fe,
                 ev_p3.ejecta_mass_msun * enzo::chem::ScaledSolarMassFraction(z_ej, 26, 0), 1.0e-12,
                 1.0e-18);
  }
  // SNIa produces zero direct dust condensation while still depositing W7 C/O/Mg/Si/Fe yields.
  {
    Star snia_star;
    snia_star.SetType(PARTICLE_TYPE_INDIVIDUAL_STAR_WD);
    snia_star.SetMass(static_cast<Real>(1.0));
    snia_star.SetBirthMass(static_cast<Real>(3.0));
    snia_star.SetMetallicity(static_cast<Real>(0.01));
    snia_star.SetFeedbackFlag(INDIVIDUAL_STAR_SNIA);

    enzo::star::IndividualStarFeedbackEvent ev_ia{};
    REQUIRE(enzo::star::EvaluateAndAdvanceIndividualStarFeedback(
        snia_star, FLOAT(1.0), Real(0.01), Real(0.05), GlobalDensityUnits, GlobalLengthUnits,
        GlobalTimeUnits, GlobalLengthUnits / GlobalTimeUnits, ch_on, ev_ia));
    double ia_c = 0.0, ia_o = 0.0, ia_mg = 0.0, ia_si = 0.0, ia_fe = 0.0;
    for (std::size_t i = 0; i < ch_on.size(); ++i) {
      const field_type ft = ch_on[i];
      if (enzo::chem::is_coupled_dust_density(ft)) {
        REQUIRE(ev_ia.channel_yields_msun[i] == 0.0);
      } else if (ft == enzo::chem::primary_element_field(6)) {
        ia_c = ev_ia.channel_yields_msun[i];
      } else if (ft == enzo::chem::primary_element_field(8)) {
        ia_o = ev_ia.channel_yields_msun[i];
      } else if (ft == enzo::chem::primary_element_field(12)) {
        ia_mg = ev_ia.channel_yields_msun[i];
      } else if (ft == enzo::chem::primary_element_field(14)) {
        ia_si = ev_ia.channel_yields_msun[i];
      } else if (ft == enzo::chem::primary_element_field(26)) {
        ia_fe = ev_ia.channel_yields_msun[i];
      }
    }
    REQUIRE_NEAR(ia_c, enzo::chem::SNIaW7YieldMsun(6), 1.0e-12, 0.0);
    REQUIRE_NEAR(ia_o, enzo::chem::SNIaW7YieldMsun(8), 1.0e-12, 0.0);
    REQUIRE_NEAR(ia_mg, enzo::chem::SNIaW7YieldMsun(12), 1.0e-12, 0.0);
    REQUIRE_NEAR(ia_si, enzo::chem::SNIaW7YieldMsun(14), 1.0e-12, 0.0);
    REQUIRE_NEAR(ia_fe, enzo::chem::SNIaW7YieldMsun(26), 1.0e-12, 0.0);
  }
  // With stellar_condensation = 0 and follow_stellar_yields = 0, untabulated Pop III SN still
  // seeds solar-scaled C/O/Mg/Si/Fe gas reservoirs (using chem.solar_table) with 0 dust.
  {
    dp.stellar_condensation = 0;
    Star p3_nocond;
    p3_nocond.SetType(PARTICLE_TYPE_INDIVIDUAL_STAR_POPIII);
    p3_nocond.SetMass(static_cast<Real>(20.0));
    p3_nocond.SetBirthMass(static_cast<Real>(20.0));
    p3_nocond.SetMetallicity(static_cast<Real>(0.0));
    p3_nocond.SetFeedbackFlag(INDIVIDUAL_STAR_POPIIISN);

    enzo::star::IndividualStarFeedbackEvent ev_nc{};
    REQUIRE(enzo::star::EvaluateAndAdvanceIndividualStarFeedback(
        p3_nocond, FLOAT(1.0), Real(0.01), Real(0.05), GlobalDensityUnits, GlobalLengthUnits,
        GlobalTimeUnits, GlobalLengthUnits / GlobalTimeUnits, ch_on, ev_nc));
    const double z_ej = ev_nc.ejecta_metal_msun / ev_nc.ejecta_mass_msun;
    for (std::size_t i = 0; i < ch_on.size(); ++i) {
      const field_type ft = ch_on[i];
      if (enzo::chem::is_coupled_dust_density(ft)) {
        REQUIRE(ev_nc.channel_yields_msun[i] == 0.0);
      } else if (enzo::chem::is_primary_element_density(ft)) {
        const int z = enzo::chem::element_atomic_number(ft);
        if (z == 6 || z == 8 || z == 12 || z == 14 || z == 26) {
          REQUIRE_NEAR(ev_nc.channel_yields_msun[i],
                       ev_nc.ejecta_mass_msun *
                           enzo::chem::ScaledSolarMassFraction(z_ej, z, chem.solar_table),
                       1.0e-12, 1.0e-18);
        }
      }
    }
    dp.stellar_condensation = 1;
  }

  PhotoelectricHeating = 0;
  enzo::dust::ResetCoupledDustDefaults();
}

// ============================================================================
// Test 6: Outer 2nd-order Strang splitting convergence & OldBaryonField restore
// ============================================================================
void test_strang_splitting_and_old_baryons() {
  TopGridData meta{};
  reset_test_globals(meta);
  auto &dp = enzo::dust::GlobalCoupledDustParams();
  auto &chem = enzo::chem::GlobalConfig();
  dp.enabled = 1;
  dp.initial_depletion = static_cast<Real>(0.5);
  dp.enable_accretion = 0;
  dp.enable_sputtering = 0;
  dp.enable_shattering = 0;
  dp.enable_coagulation = 0;
  dp.couple_h2 = 0;
  dp.couple_pe_heat = 0;
  enzo::dust::FinalizeCoupledDustConfig(chem, dp);
  enzo::chem::FinalizeChemicalRegistryConfig(MultiMetals, chem);
  REQUIRE(InitializeRateData(FLOAT(0.0)) == SUCCESS);

  // 6a. Verify SavePreStrangBaryonSnapshot + RestorePreStrangOldBaryons preserves exact
  // pre-half-step OldBaryonField on both host and GPU slabs.
  {
    auto g = make_dust_test_grid(8, false);
    fill_uniform_dust_grid(*g, static_cast<Real>(10.0), static_cast<Real>(5000.0),
                           static_cast<Real>(0.0134));
    g->SetTimeStep(static_cast<Real>(0.05));
    const int ci = 4 + (4 + 4 * 8) * 8;
    const int f_ie = g->FindBaryonFieldIndex(InternalEnergy);
    const Real pre_ie = g->AccessBaryonFieldArray()[f_ie][ci];

    // Simulate PrepareDensityField temporarily growing BaryonSlab_ capacity by +1 slot so
    // device_bytes(kBaryons) exceeds NumberOfBaryonFields * stride * sizeof(Real).
    const int nbf_orig = g->ReturnNumberOfBaryonFields();
    g->EnsureBaryonSlabCapacity(nbf_orig + 1, g->GetGridSize());
    g->FreeBaryonFieldSlot(nbf_orig);
    if (enzo::target::gpu_active()) {
      g->RequireOnDevice(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
    }

    grid *arr[1] = {g.get()};
    HierarchyEntry he{};
    he.GridData = g.get();
    HierarchyEntry *he_arr[1] = {&he};
    enzo::level::PreStrangBaryonSnapshot snap;
    enzo::level::LevelPipeline::SavePreStrangBaryonSnapshot(he_arr, 1, snap);

    // Run half-step chemistry (mutates BaryonField[f_ie] via cooling!).
    REQUIRE(EnzoSolveRateAndCoolEquationsBatch(arr, 1, FALSE, Real(0.5), Real(0.25)) == SUCCESS);
    g->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
    const Real post_half_ie = g->AccessBaryonFieldArray()[f_ie][ci];
    REQUIRE(post_half_ie != pre_ie);

    // Simulate hydro copying post-half-step BaryonField into OldBaryonField.
    REQUIRE(g->CopyBaryonFieldToOldBaryonField() == SUCCESS);
    g->RequireOnHost(enzo::target::kOldBaryons, enzo::target::AccessMode::kReadOnly);
    REQUIRE_NEAR(g->AccessOldBaryonField(f_ie)[ci], post_half_ie, 1.0e-12, 0.0);

    // RestorePreStrangOldBaryons must overwrite OldBaryonField back to exact pre-Strang t_n state.
    enzo::level::LevelPipeline::RestorePreStrangOldBaryons(snap);
    g->RequireOnHost(enzo::target::kOldBaryons, enzo::target::AccessMode::kReadOnly);
    REQUIRE_NEAR(g->AccessOldBaryonField(f_ie)[ci], pre_ie, 1.0e-12, 0.0);
  }

  // 6b. 2nd-order convergence of Strang splitting (Micro(dt/2) -> Hydro_compress(dt) ->
  // Micro(dt/2)) vs 1st-order Lie-Trotter (Hydro_compress(dt) -> Micro(dt)) on coupled
  // compression + heating.
  //
  // We evolve cold neutral gas under smooth adiabatic compression d(ln rho)/dt = alpha,
  // d(ln e)/dt = (gamma - 1)*alpha coupled to Enzo's native uniform photoelectric heating
  // (de/dt = Gamma_PE / rho, negligible cooling so internal rate/cool integration is exact and
  // isolates the pure outer operator-splitting error: O(dt) Lie-Trotter vs O(dt^2) Strang).
  PhotoelectricHeating = 1;
  PhotoelectricHeatingRate = static_cast<Real>(1.0e-25);
  auto run_coupled_evolution = [&](int n_steps, bool strang) -> double {
    const double t_total = 0.05;  // 50 kyr
    const double dt = t_total / static_cast<double>(n_steps);
    const double alpha = 15.0;  // Myr^-1 -> rho grows by exp(0.75) ~ 2.12x

    auto g = make_dust_test_grid(8, false);
    fill_uniform_dust_grid(*g, static_cast<Real>(0.1), static_cast<Real>(50.0),
                           static_cast<Real>(0.0), static_cast<Real>(1.0e-12),
                           static_cast<Real>(1.0e-8));
    g->SetTimeStep(static_cast<Real>(dt));
    grid *arr[1] = {g.get()};

    auto apply_adiabatic_compress = [&](double step_dt) {
      g->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
      const Real f_rho = static_cast<Real>(std::exp(alpha * step_dt));
      const Real f_e =
          static_cast<Real>(std::exp((static_cast<double>(Gamma) - 1.0) * alpha * step_dt));
      const int ntot = 8 * 8 * 8;
      const int nbf = g->ReturnNumberOfBaryonFields();
      int ftypes[MAX_NUMBER_OF_BARYON_FIELDS] = {};
      g->ReturnFieldType(ftypes);
      Real *const *bf = g->AccessBaryonFieldArray();
      for (int f = 0; f < nbf; ++f) {
        const int ft = ftypes[f];
        if (ft == TotalEnergy || ft == InternalEnergy) {
          for (int c = 0; c < ntot; ++c) {
            bf[f][c] *= f_e;
          }
        } else if (ft != Velocity1 && ft != Velocity2 && ft != Velocity3) {
          for (int c = 0; c < ntot; ++c) {
            bf[f][c] *= f_rho;
          }
        }
      }
    };

    for (int s = 0; s < n_steps; ++s) {
      g->SetTime(static_cast<FLOAT>(static_cast<double>(s) * dt));
      if (strang) {
        REQUIRE(EnzoSolveRateAndCoolEquationsBatch(arr, 1, FALSE, Real(0.5), Real(0.25)) ==
                SUCCESS);
        apply_adiabatic_compress(dt);
        REQUIRE(EnzoSolveRateAndCoolEquationsBatch(arr, 1, FALSE, Real(0.5), Real(0.75)) ==
                SUCCESS);
      } else {
        apply_adiabatic_compress(dt);
        REQUIRE(EnzoSolveRateAndCoolEquationsBatch(arr, 1, FALSE, Real(1.0), Real(0.5)) == SUCCESS);
      }
    }
    g->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
    const int ci = 4 + (4 + 4 * 8) * 8;
    const int f_ie = g->FindBaryonFieldIndex(InternalEnergy);
    return static_cast<double>(g->AccessBaryonFieldArray()[f_ie][ci]);
  };

  if (sizeof(Real) == 8) {
    const double e_ref = run_coupled_evolution(128, /*strang=*/true);
    const double err_lie_1 = std::fabs(run_coupled_evolution(4, false) - e_ref);
    const double err_lie_2 = std::fabs(run_coupled_evolution(8, false) - e_ref);
    const double err_str_1 = std::fabs(run_coupled_evolution(4, true) - e_ref);
    const double err_str_2 = std::fabs(run_coupled_evolution(8, true) - e_ref);

    // Lie-Trotter converges at ~1st order (ratio ~2); Strang converges at ~2nd order (ratio ~4)
    // and achieves dramatically smaller absolute error at the same timestep.
    const double order_lie = std::log2(err_lie_1 / std::max(err_lie_2, 1.0e-30));
    const double order_str = std::log2(err_str_1 / std::max(err_str_2, 1.0e-30));
    if (MyProcessorNumber == 0) {
      std::printf(
          "Strang convergence: err_lie=(%.3e, %.3e) order=%.2f | err_str=(%.3e, %.3e) order=%.2f\n",
          err_lie_1, err_lie_2, order_lie, err_str_1, err_str_2, order_str);
      std::fflush(stdout);
    }
    REQUIRE(order_lie > 0.85 && order_lie < 1.25);
    REQUIRE(order_str > 1.85);
    REQUIRE(err_str_2 < 0.05 * err_lie_2);
  } else {
    // FP32 smoke verification that Strang stays closer to fine reference than Lie-Trotter.
    const double e_ref = run_coupled_evolution(64, true);
    const double err_lie = std::fabs(run_coupled_evolution(4, false) - e_ref);
    const double err_str = std::fabs(run_coupled_evolution(4, true) - e_ref);
    REQUIRE(err_str < err_lie);
  }

  PhotoelectricHeating = 0;
  enzo::dust::ResetCoupledDustDefaults();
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

  test_params_and_validation();
  test_step_cell_physics();
  test_fused_rate_cool_and_pe();
  test_live_dust_fuv_and_moray();
  test_stellar_dust_condensation();
  test_strang_splitting_and_old_baryons();

#ifdef USE_MPI
  MPI_Barrier(MPI_COMM_WORLD);
#endif
  if (MyProcessorNumber == 0) {
    std::printf("test_coupled_dust: ALL PASSED (ranks=%d, gpu_active=%d)\n", NumberOfProcessors,
                enzo::target::gpu_active() ? 1 : 0);
  }
#ifdef USE_MPI
  MPI_Finalize();
#endif
  return 0;
}
