/***********************************************************************
/
/  UNIT TEST: EXTENSIBLE CHEMICAL ELEMENT REGISTRY, STARTUP CAPACITY
/             VALIDATION, RK PASSIVE-SCALAR CONSERVATION, & HP POSITIVITY
/
************************************************************************/

#ifdef USE_MPI
#include <mpi.h>
#endif

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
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

#include "EnzoChemicalRegistry.h"
#include "EnzoProblemInitHelpers.h"
#include "EnzoTestHelpers.h"
#include "rk/RkProlongHP.h"

int SetDefaultGlobalValues(TopGridData &MetaData);
void my_exit(int status) {
  std::exit(status);
}

namespace {

int g_checks = 0;

void CheckTrue(bool cond, const char *msg) {
  if (!cond) {
    std::fprintf(stderr, "FAILED: %s\n", (msg != nullptr) ? msg : "(unnamed)");
    std::abort();
  }
  ++g_checks;
}

void CheckEqInt(int actual, int expected, const char *msg) {
  if (actual != expected) {
    std::fprintf(stderr, "FAILED: %s (actual=%d, expected=%d)\n",
                 (msg != nullptr) ? msg : "(unnamed)", actual, expected);
    std::abort();
  }
  ++g_checks;
}

void CheckNear(double actual, double expected, double tol, const char *msg) {
  if (!(std::abs(actual - expected) <= tol)) {
    std::fprintf(stderr, "FAILED: %s (actual=%.16e, expected=%.16e, tol=%.3e)\n",
                 (msg != nullptr) ? msg : "(unnamed)", actual, expected, tol);
    std::abort();
  }
  ++g_checks;
}

void CheckRelNear(double actual, double expected, double rel_tol, const char *msg) {
  const double denom = std::max(std::abs(expected), 1.0e-30);
  const double rel = std::abs(actual - expected) / denom;
  if (!(rel <= rel_tol)) {
    std::fprintf(stderr, "FAILED: %s (actual=%.16e, expected=%.16e, rel=%.3e > %.3e)\n",
                 (msg != nullptr) ? msg : "(unnamed)", actual, expected, rel, rel_tol);
    std::abort();
  }
  ++g_checks;
}

int TestSummary() {
  std::printf("PASS: test_chemical_registry (%d checks)\n", g_checks);
  return 0;
}

void FillPeriodic2DGhosts(grid &g) {
  const int nx = g.GetGridDimension(0);
  const int ny = g.GetGridDimension(1);
  const int gx0 = g.GetGridStartIndex(0);
  const int gx1 = g.GetGridEndIndex(0);
  const int gy0 = g.GetGridStartIndex(1);
  const int gy1 = g.GetGridEndIndex(1);
  const int ax = gx1 - gx0 + 1;
  const int ay = gy1 - gy0 + 1;
  const int nbf = g.ReturnNumberOfBaryonFields();

  for (int f = 0; f < nbf; ++f) {
    Real *bf = g.AccessBaryonField(f);
    if (bf == nullptr) {
      continue;
    }
    for (int j = gy0; j <= gy1; ++j) {
      for (int i = 0; i < gx0; ++i) {
        bf[j * nx + i] = bf[j * nx + (i + ax)];
      }
      for (int i = gx1 + 1; i < nx; ++i) {
        bf[j * nx + i] = bf[j * nx + (i - ax)];
      }
    }
    for (int j = 0; j < gy0; ++j) {
      for (int i = 0; i < nx; ++i) {
        bf[j * nx + i] = bf[(j + ay) * nx + i];
      }
    }
    for (int j = gy1 + 1; j < ny; ++j) {
      for (int i = 0; i < nx; ++i) {
        bf[j * nx + i] = bf[(j - ay) * nx + i];
      }
    }
  }
}

void TestPeriodicTableAndPredicates() {
  CheckEqInt(MAX_NUMBER_OF_BARYON_FIELDS, 40, "Default ENZO_MAX_BARYONS == 40");

  for (int z = 1; z <= enzo::chem::kMaxAtomicNumber; ++z) {
    const field_type ft1 = enzo::chem::primary_element_field(z);
    const field_type ft2 = enzo::chem::pop3_element_field(z);
    CheckTrue(enzo::chem::is_primary_element_density(ft1), "primary element predicate");
    CheckTrue(!enzo::chem::is_pop3_element_density(ft1), "primary not pop3");
    CheckTrue(enzo::chem::is_pop3_element_density(ft2), "pop3 element predicate");
    CheckTrue(enzo::chem::is_passive_mass_scalar(ft1), "primary passive scalar");
    CheckTrue(enzo::chem::is_passive_mass_scalar(ft2), "pop3 passive scalar");
    CheckEqInt(enzo::chem::element_atomic_number(ft1), z, "O(1) primary Z recovery");
    CheckEqInt(enzo::chem::element_atomic_number(ft2), z, "O(1) pop3 Z recovery");
    CheckEqInt(FieldTypeIsDensity(ft1), TRUE, "FieldTypeIsDensity primary");
    CheckEqInt(FieldTypeIsRadiation(ft1), FALSE, "FieldTypeIsRadiation primary");

    const auto &desc = enzo::chem::GetElementDescriptor(z);
    CheckEqInt(desc.atomic_number, z, "Descriptor Z matches");
    CheckTrue(desc.atomic_weight_amu > 0.0, "Positive atomic weight for Z=1..92");
    CheckEqInt(enzo::chem::LookupAtomicNumberBySymbol(desc.symbol), z, "Symbol round-trip");
  }

  CheckTrue(std::strcmp(enzo::chem::BaryonFieldLabel(enzo::chem::primary_element_field(26)),
                        "Fe_Density") == 0,
            "Fe_Density label");
  CheckTrue(std::strcmp(enzo::chem::BaryonFieldLabel(enzo::chem::pop3_element_field(63)),
                        "Eu_Density_2") == 0,
            "Eu_Density_2 label");
  CheckTrue(std::strcmp(enzo::chem::StarAbundanceLabel(enzo::chem::primary_element_field(56)),
                        "Ba_fraction") == 0,
            "Ba_fraction label");
  CheckTrue(std::strcmp(enzo::chem::StarAbundanceLabel(enzo::chem::pop3_element_field(6)),
                        "PopIII_C_fraction") == 0,
            "PopIII_C_fraction label");
  CheckTrue(
      std::strcmp(enzo::chem::BaryonFieldLabel(MetalSNIaSChDensity), "SNIa_sCh_Metal_Density") == 0,
      "SNIa_sCh_Metal_Density label");

  CheckEqInt(FieldTypeIsDensity(FUVRate), FALSE, "FUVRate is not density");
  CheckEqInt(FieldTypeIsDensity(PeHeatingRate), FALSE, "PeHeatingRate is not density");
  CheckEqInt(FieldTypeIsRadiation(FUVRate), TRUE, "FUVRate is radiation");
  CheckEqInt(FieldTypeIsRadiation(PeHeatingRate), TRUE, "PeHeatingRate is radiation");
  CheckTrue(!enzo::chem::is_passive_mass_scalar(ForbiddenRefinement),
            "ForbiddenRefinement excluded from passive mass scalars");
  CheckTrue(!enzo::chem::is_passive_mass_scalar(FDMDensity),
            "FDMDensity excluded from passive mass scalars");

  // Verify Bi (Z=83), Th (Z=90), U (Z=92) weights and Limongi Ti (Z=22) fix.
  CheckNear(enzo::chem::AtomicWeightAmu(83), 208.9804, 1.0e-6, "Bismuth atomic weight");
  CheckNear(enzo::chem::AtomicWeightAmu(92), 238.02891, 1.0e-6, "Uranium atomic weight");
  CheckNear(enzo::chem::LimongiAlphaEnhancementDex(22), 0.23, 1.0e-12, "Limongi Ti Z=22 +0.23 dex");
  CheckNear(enzo::chem::LimongiAlphaEnhancementDex(23), 0.0, 1.0e-12, "Limongi V Z=23 0.0 dex");

  // Verify W7 SNIa yields sum to total W7 ejecta mass.
  double w7_sum = 0.0;
  for (int z = 1; z <= 92; ++z) {
    w7_sum += enzo::chem::SNIaW7YieldMsun(z);
  }
  CheckNear(w7_sum, enzo::chem::SNIaW7YieldMsun(0), 1.0e-9, "W7 SNIa element yields sum to M_tot");

  // Verify scaled solar mass fraction linearity in metallicity.
  const double z_sun_asp = enzo::chem::SolarMetalMassFraction(0);
  const double fe_sun = enzo::chem::ScaledSolarMassFraction(z_sun_asp, 26, 0);
  const double fe_tenth = enzo::chem::ScaledSolarMassFraction(0.1 * z_sun_asp, 26, 0);
  CheckTrue(fe_sun > 1.0e-3 && fe_sun < 2.0e-3, "Solar Fe mass fraction physical range");
  CheckNear(fe_tenth, 0.1 * fe_sun, 1.0e-15, "ScaledSolarMassFraction linearity");
}

void TestFlexibleElementParsingAndStartupCapacityError() {
  std::vector<int> z_list;
  CheckTrue(enzo::chem::ParseElementListParam(
                "StellarYieldsElements = H, he, C N O Ne Mg Si S Ar Ca Ti Cr Fe Ni Sr Ba Eu Bi #19",
                "StellarYieldsElements", z_list),
            "Parse 19 element symbols (> legacy 12 cap)");
  CheckEqInt(static_cast<int>(z_list.size()), 19, "19 distinct elements parsed");
  CheckEqInt(z_list[0], 1, "First symbol H -> 1");
  CheckEqInt(z_list[1], 2, "Case-insensitive he -> 2");
  CheckEqInt(z_list[18], 83, "Last symbol Bi -> 83");

  std::vector<int> z_nums;
  CheckTrue(enzo::chem::ParseElementListParam("StellarYieldsAtomicNumbers = 1 2 6 8 26 26 -1 -1 0",
                                              "StellarYieldsAtomicNumbers", z_nums),
            "Parse legacy atomic numbers with -1/0 sentinels and duplicates");
  CheckEqInt(static_cast<int>(z_nums.size()), 5, "Sentinels dropped & duplicates deduplicated");

  // Build an overflowing schema (> 39 active fields for ENZO_MAX_BARYONS = 40) and verify
  // descriptive startup failure via ValidateBaryonFieldCapacity.
  enzo::chem::ChemicalRegistryConfig cfg;
  cfg.follow_stellar_yields = 1;
  cfg.pop3_formation = 1;
  cfg.pop3_separate_yields = 1;
  cfg.track_agb_metal_density = 1;
  cfg.track_sn_metal_density = 1;
  cfg.snia_model = 2;
  for (int z = 3; z <= 26; ++z) {
    cfg.atomic_numbers.push_back(z);  // 24 primary + 24 PopIII = 48 element fields!
  }

  enzo::init::FieldSchema over_schema;
  over_schema.add_hydro(3, true, true);
  over_schema.add_species(2);
  enzo::chem::AppendChemicalTracersToSchema(over_schema, 2, cfg);
  CheckTrue(over_schema.exceeds_active_capacity(), "Overflow detected in FieldSchema");

  int tmp_ft[MAX_NUMBER_OF_BARYON_FIELDS] = {};
  int tmp_n = 0;
  over_schema.apply_to_fields(tmp_ft, tmp_n);
  const std::string err_msg = enzo::chem::FormatBaryonFieldCapacityError(
      over_schema.total_requested(), tmp_ft, tmp_n, "UnitTestStartupCheck");
  CheckTrue(err_msg.find("-DENZO_MAX_BARYONS=") != std::string::npos,
            "Error message instructs how to reconfigure ENZO_MAX_BARYONS");
  CheckTrue(err_msg.find("chemical_elements=") != std::string::npos,
            "Error message breaks down chemical_elements count");

  bool threw_fatal = false;
  try {
    enzo::chem::ValidateBaryonFieldCapacity(over_schema.total_requested(), tmp_ft, tmp_n,
                                            "UnitTestStartupCheck");
  } catch (const EnzoFatalException &) {
    threw_fatal = true;
  }
  CheckTrue(threw_fatal, "ValidateBaryonFieldCapacity throws EnzoFatalException on overflow");
}

void TestRKMultiElementMassConservationAndHPPositivity() {
  TopGridData meta{};
  SetDefaultGlobalValues(meta);
  MyProcessorNumber = 0;
  NumberOfProcessors = 1;
  ComovingCoordinates = 0;
  HydroMethod = HD_RK;
  DualEnergyFormalism = 1;
  MultiSpecies = 1;
  MultiMetals = 2;
  FluxCorrection = 1;
  ReconstructionMethod = PLM;
  RiemannSolver = HLLC;
  Theta_Limiter = Real(1.5);
  Gamma = Real(5.0 / 3.0);
  EOSType = 0;
  HPParams.use_fofc = 1;

  auto &cfg = enzo::chem::GlobalConfig();
  cfg.clear();
  cfg.follow_stellar_yields = 1;
  cfg.scaled_solar_init = 1;
  cfg.track_agb_metal_density = 1;
  cfg.pop3_formation = 1;
  cfg.track_sn_metal_density = 1;
  cfg.snia_model = 2;
  cfg.rprocess_model = 1;
  // Track H, He + 12 distinct periodic-table elements across light, alpha, iron-peak, s/r-process
  cfg.atomic_numbers = {1, 2, 6, 7, 8, 10, 12, 14, 16, 20, 22, 26, 56, 63};

  enzo::init::FieldSchema schema;
  schema.add_hydro(2, true, true);
  schema.add_species(MultiSpecies);
  enzo::chem::AppendChemicalTracersToSchema(schema, MultiMetals, cfg);
  CheckTrue(!schema.exceeds_active_capacity(),
            "12 elements + 9 channel/metal tracers + 6 species + 6 hydro = 33 < 40");

  grid g;
  int dims[3] = {22, 22, 1};  // 16x16 active + 3 ghost zones
  FLOAT left[3] = {FLOAT(0.0), FLOAT(0.0), FLOAT(0.0)};
  FLOAT right[3] = {FLOAT(1.0), FLOAT(1.0), FLOAT(1.0)};
  g.PrepareGrid(2, dims, left, right, 0);
  g.SetProcessorNumber(0);
  g.ApplyFieldSchema(schema);
  g.AllocateGrids();

  NSpecies = INT_UNDEFINED;
  NColor = INT_UNDEFINED;
  NoMultiSpeciesButColors = FALSE;
  CheckEqInt(g.SetNumberOfColours(), SUCCESS, "SetNumberOfColours succeeds");
  CheckEqInt(NSpecies, 5,
             "NSpecies strictly equals 5 primordial H/He ions (not polluted by metals)");
  // NColor = 1 (Metallicity) + 12 (elements Z>=3) + 1 (AGB) + 2 (PopIII+PISN) + 5 (4 SNIa + SNII) + 1 (RProcess) = 22
  CheckEqInt(NColor, 22, "NColor holds all 22 metal, element, and channel tracer fields");

  // Initialize oblique advecting + compressive density/abundance wave so sum(Z_tracers) ~ 0.35
  // (large enough that the former 1/(1 + sum Z_c) RK flux bug would leak >5% mass in a few steps!).
  int ft[MAX_NUMBER_OF_BARYON_FIELDS] = {};
  const int nbf = g.ReturnNumberOfBaryonFields();
  g.ReturnFieldType(ft);
  const int f_d = FindField(Density, ft, nbf);
  const int f_te = FindField(TotalEnergy, ft, nbf);
  const int f_ge = FindField(InternalEnergy, ft, nbf);
  const int f_vx = FindField(Velocity1, ft, nbf);
  const int f_vy = FindField(Velocity2, ft, nbf);
  const int f_vz = FindField(Velocity3, ft, nbf);
  const int f_de = FindField(ElectronDensity, ft, nbf);
  const int f_hi = FindField(HIDensity, ft, nbf);
  const int f_hii = FindField(HIIDensity, ft, nbf);
  const int f_hei = FindField(HeIDensity, ft, nbf);
  const int f_heii = FindField(HeIIDensity, ft, nbf);
  const int f_heiii = FindField(HeIIIDensity, ft, nbf);
  const int f_met = FindField(Metallicity, ft, nbf);

  const int nx = dims[0];
  const int gx0 = g.GetGridStartIndex(0), gx1 = g.GetGridEndIndex(0);
  const int gy0 = g.GetGridStartIndex(1), gy1 = g.GetGridEndIndex(1);
  for (int j = 0; j < dims[1]; ++j) {
    for (int i = 0; i < dims[0]; ++i) {
      const int idx = j * nx + i;
      const double x = (static_cast<double>(i - gx0) + 0.5) / 16.0;
      const double y = (static_cast<double>(j - gy0) + 0.5) / 16.0;
      const double phase = 2.0 * 3.14159265358979323846 * (x + y);
      const Real rho = static_cast<Real>(1.0 + 0.4 * std::sin(phase));
      const Real vx = static_cast<Real>(0.7 + 0.15 * std::cos(phase));
      const Real vy = static_cast<Real>(-0.45 + 0.1 * std::sin(phase));
      const Real eint = static_cast<Real>(1.5 + 0.3 * std::cos(phase));
      g.AccessBaryonField(f_d)[idx] = rho;
      g.AccessBaryonField(f_vx)[idx] = vx;
      g.AccessBaryonField(f_vy)[idx] = vy;
      g.AccessBaryonField(f_vz)[idx] = Real(0.0);
      g.AccessBaryonField(f_ge)[idx] = eint;
      g.AccessBaryonField(f_te)[idx] = eint + Real(0.5) * (vx * vx + vy * vy);

      g.AccessBaryonField(f_hi)[idx] = Real(0.70) * rho;
      g.AccessBaryonField(f_hii)[idx] = Real(0.06) * rho;
      g.AccessBaryonField(f_hei)[idx] = Real(0.22) * rho;
      g.AccessBaryonField(f_heii)[idx] = Real(0.01) * rho;
      g.AccessBaryonField(f_heiii)[idx] = Real(0.01) * rho;
      g.AccessBaryonField(f_de)[idx] = g.AccessBaryonField(f_hii)[idx] +
                                       Real(0.25) * g.AccessBaryonField(f_heii)[idx] +
                                       Real(0.5) * g.AccessBaryonField(f_heiii)[idx];

      const Real z_loc = static_cast<Real>(0.02 * (1.0 + 0.8 * std::cos(phase)));
      g.AccessBaryonField(f_met)[idx] = z_loc * rho;
    }
  }
  enzo::chem::InitializeGridChemicalTracerFields(g, nullptr, cfg);
  // Give every channel tracer a distinct non-trivial spatial profile so sum(colours/rho) ~ 0.3.
  for (int f = 0; f < nbf; ++f) {
    if (enzo::chem::is_channel_tracer_density(ft[f]) && f != f_met) {
      Real *bf = g.AccessBaryonField(f);
      for (int j = 0; j < dims[1]; ++j) {
        for (int i = 0; i < dims[0]; ++i) {
          const int idx = j * nx + i;
          const double x = (static_cast<double>(i - gx0) + 0.5) / 16.0;
          bf[idx] = g.AccessBaryonField(f_d)[idx] *
                    static_cast<Real>(0.015 * (1.0 + 0.5 * std::sin(6.2831853 * x + f)));
        }
      }
    }
  }
  FillPeriodic2DGhosts(g);

  auto sum_active = [&](int field_slot) -> double {
    const Real *bf = g.AccessBaryonField(field_slot);
    double s = 0.0;
    for (int j = gy0; j <= gy1; ++j) {
      for (int i = gx0; i <= gx1; ++i) {
        s += static_cast<double>(bf[j * nx + i]);
      }
    }
    return s;
  };

  std::vector<double> mass0(static_cast<std::size_t>(nbf), 0.0);
  for (int f = 0; f < nbf; ++f) {
    mass0[static_cast<std::size_t>(f)] = sum_active(f);
  }

  g.SetTimeStep(Real(0.004));
  fluxes *dummy_flux = nullptr;
  for (int step = 0; step < 5; ++step) {
    g.CopyBaryonFieldToOldBaryonField();
    FillPeriodic2DGhosts(g);
    CheckEqInt(g.RungeKutta2_1stStep(&dummy_flux, 0, 0, nullptr), SUCCESS, "RK2 1st step");
    FillPeriodic2DGhosts(g);
    CheckEqInt(g.RungeKutta2_2ndStep(&dummy_flux, 0, 0, nullptr), SUCCESS, "RK2 2nd step");
  }

  CheckRelNear(sum_active(f_d), mass0[static_cast<std::size_t>(f_d)], 1.0e-12,
               "Total baryon density conserved");
  for (int f = 0; f < nbf; ++f) {
    if (enzo::chem::is_element_density(ft[f]) || enzo::chem::is_channel_tracer_density(ft[f])) {
      CheckRelNear(sum_active(f), mass0[static_cast<std::size_t>(f)], 1.0e-12,
                   enzo::chem::BaryonFieldLabel(ft[f]));
    }
  }

  // Test 5th-order WENO5-Z prolongation positivity on a 10^8x sharp element-density front.
  const int pdim[3] = {10, 10, 1};
  const int cdim[3] = {8, 8, 1};
  const int ref[3] = {2, 2, 1};
  const int psub[3] = {3, 3, 0};
  std::vector<Real> parent(100, Real(1.0e-10));
  for (int j = 5; j < 10; ++j) {
    for (int i = 5; i < 10; ++i) {
      parent[static_cast<std::size_t>(j * 10 + i)] = Real(1.0e-2);
    }
  }
  std::vector<Real> child(64, Real(0.0));
  const Real floor_v = Real(1.0e-5) * Real(tiny_number);
  enzo::rk::hp::prolong_field_hp(2, parent.data(), pdim, psub, ref, child.data(), cdim,
                                 FifthOrderWENOZ, /*pos_floor=*/true, floor_v);
  for (std::size_t idx = 0; idx < child.size(); ++idx) {
    CheckTrue(child[idx] >= floor_v, "WENO5-Z prolonged element density strictly positive");
  }
}

}  // namespace

#ifdef USE_MPI
int main(int argc, char **argv) {
  MPI_Init(&argc, &argv);
#else
int main() {
#endif

  TestPeriodicTableAndPredicates();
  TestFlexibleElementParsingAndStartupCapacityError();
  TestRKMultiElementMassConservationAndHPPositivity();

#ifdef USE_MPI
  MPI_Finalize();
#endif
  return TestSummary();
}
