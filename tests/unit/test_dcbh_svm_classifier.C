/***********************************************************************
/
/  UNIT & MPI TEST SUITE: PRIES & WISE (2026) DCBH SVM CLASSIFIER &
/  SMARTSTAR SVM FORMATION / DIRECT-BH LIFECYCLE
/
************************************************************************/

#ifdef USE_MPI
#include "mpi.h"
#endif

#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <limits>
#include <string>
#include <unistd.h>
#include <vector>

#include "preincludes.h"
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
#undef EXTERN

#include "ActiveParticle.h"
#include "ActiveParticle_SmartStar.h"
#include "EnzoTarget.h"
#include "EnzoTestHelpers.h"
#include "phys_constants.h"
#include "star/DcbhSvmClassifier.h"

int SetDefaultGlobalValues(TopGridData &MetaData);
int ReadParameterFile(FILE *fptr, TopGridData &MetaData, Real *Initialdt);
int WriteParameterFile(FILE *fptr, TopGridData &MetaData, char *name = NULL);

void my_exit(int status) {
  std::exit(status);
}

namespace {

// Resolves input/pries_wise_2026_svm.h5 from common CTest working directories.
std::string FindSvmBundlePath() {
  const char *candidates[] = {
      "input/pries_wise_2026_svm.h5",
      "../input/pries_wise_2026_svm.h5",
      "../../input/pries_wise_2026_svm.h5",
  };
  for (const char *path : candidates) {
    std::ifstream ifs(path, std::ios::binary);
    if (ifs.good()) {
      return std::string(path);
    }
  }
  return std::string(candidates[0]);
}

// Verifies all 12 exported models, all 5 feature transforms (including NaN/+-inf/-1.0),
// passes_gate modes 0/1/2 + non-Platt fallback, find_loaded, spatial seed keys, and MPI parity.
void RunAllKernelChecks() {
  const std::string bundle = FindSvmBundlePath();
  struct SubsetExpect {
    const char *name;
    int kernel_type;
  };
  const SubsetExpect subsets[12] = {
      {"star_main", 1},
      {"star_full", 1},
      {"gas_main", 1},
      {"gas_full", 1},
      {"dm_main", 1},
      {"dm_full", 2},
      {"LW_radial_mass_flux", 1},
      {"LW_stellar_mass", 1},
      {"metallicity_LW", 1},
      {"metallicity_radial_mass_flux", 1},
      {"metallicity_stellar_mass", 0},
      {"radial_mass_flux_stellar_mass", 1},
  };

  // Positive radial_mass_flux_gs matches inward accretion (rad_vel_cms < 0) in HDF5 bundle.
  enzo::star::DcbhHaloFeatureInputs halo;
  halo.mass_msun = 5.0e7;
  halo.density_cgs = 1.0e-21;
  halo.temp_k = 8500.0;
  halo.metallicity = 1.0e-6;
  halo.h2_fraction = 1.0e-8;
  halo.rad_vel_cms = -2.0e6;
  halo.j_lw_cgs = 1.0e-19;
  halo.sp_gas = 0.03;
  halo.sp_dm = 0.035;
  halo.rms_vel_kms = 18.0;
  halo.radial_mass_flux_gs = 5.0e24;
  halo.av_dmdz = 1.0e5;
  halo.stellar_mass_msun = 0.0;

  auto &mset = enzo::star::DcbhSvmModelSet::instance();
  mset.reset();
  ENZO_TEST_REQUIRE(mset.find_loaded(bundle, "star_main") == nullptr);

  for (int s = 0; s < 12; ++s) {
    mset.reset();
    const auto &model = mset.ensure_loaded(bundle, subsets[s].name);
    ENZO_TEST_REQUIRE(model.loaded());
    ENZO_TEST_REQUIRE(model.kernel_type == subsets[s].kernel_type);
    ENZO_TEST_REQUIRE(model.has_platt);
    ENZO_TEST_REQUIRE(mset.find_loaded(bundle, subsets[s].name) == &model);
    ENZO_TEST_REQUIRE(mset.find_loaded(bundle, "nonexistent_subset") == nullptr);

    const auto res = model.evaluate(halo);
    ENZO_TEST_REQUIRE(std::isfinite(res.decision_score));
    ENZO_TEST_REQUIRE(std::isfinite(res.gross_scale) && res.gross_scale >= 1.0);
    ENZO_TEST_REQUIRE(std::isfinite(res.probability) && res.probability >= 0.0 &&
                      res.probability <= 1.0);

    // Gate mode 0 (off), mode 1 (decision score threshold crossing), and mode 2 (Platt).
    const std::uint64_t key =
        enzo::star::DcbhSvmModel::make_spatial_seed_key(101, 202, 303, 5, UINT64_C(42));
    ENZO_TEST_REQUIRE(!model.passes_gate(halo, 0, -1.0e9, key));
    ENZO_TEST_REQUIRE(model.passes_gate(halo, 1, res.decision_score - 1.0, key));
    ENZO_TEST_REQUIRE(!model.passes_gate(halo, 1, res.decision_score + 1.0, key));
    const bool g1 = model.passes_gate(halo, 2, 0.0, key);
    const bool g2 = model.passes_gate(halo, 2, 0.0, key);
    ENZO_TEST_REQUIRE(g1 == g2);
    ENZO_TEST_REQUIRE(!model.passes_gate(halo, 2, 1.0, key));

    // Verify exact MPI broadcast parity across ranks.
#ifdef USE_MPI
    double vals[3] = {res.decision_score, res.gross_scale, res.probability};
    double root_vals[3] = {vals[0], vals[1], vals[2]};
    MPI_Bcast(root_vals, 3, MPI_DOUBLE, 0, MPI_COMM_WORLD);
    ENZO_TEST_REQUIRE(std::abs(vals[0] - root_vals[0]) == 0.0);
    ENZO_TEST_REQUIRE(std::abs(vals[1] - root_vals[1]) == 0.0);
    ENZO_TEST_REQUIRE(std::abs(vals[2] - root_vals[2]) == 0.0);
#endif
  }

  // Verify non-Platt mode-2 fallback to decision-score threshold.
  {
    enzo::star::DcbhSvmModel no_platt = mset.ensure_loaded(bundle, "metallicity_stellar_mass");
    no_platt.has_platt = false;
    const auto res = no_platt.evaluate(halo);
    ENZO_TEST_REQUIRE(res.probability == ((res.decision_score > 0.0) ? 1.0 : 0.0));
    ENZO_TEST_REQUIRE(no_platt.passes_gate(halo, 2, res.decision_score - 1.0, UINT64_C(7)));
    ENZO_TEST_REQUIRE(!no_platt.passes_gate(halo, 2, res.decision_score + 1.0, UINT64_C(7)));
  }

  // Verify spatial seed keys distinguish permuted coordinates and large 64-bit time keys.
  const std::uint64_t sk_xyz =
      enzo::star::DcbhSvmModel::make_spatial_seed_key(10, 20, 30, 4, UINT64_C(0x123456789abcdef0));
  const std::uint64_t sk_yxz =
      enzo::star::DcbhSvmModel::make_spatial_seed_key(20, 10, 30, 4, UINT64_C(0x123456789abcdef0));
  const std::uint64_t sk_lvl =
      enzo::star::DcbhSvmModel::make_spatial_seed_key(10, 20, 30, 5, UINT64_C(0x123456789abcdef0));
  ENZO_TEST_REQUIRE(sk_xyz != sk_yxz);
  ENZO_TEST_REQUIRE(sk_xyz != sk_lvl);
  const double u_xyz = enzo::star::DcbhSvmModel::deterministic_uniform(sk_xyz);
  ENZO_TEST_REQUIRE(u_xyz >= 0.0 && u_xyz < 1.0);

  // Verify all 5 transform_ids including NaN, +inf, -inf, and raw_val = -1.0 on kLog10AbsOnePlus.
  const double nan_val = std::nan("");
  const double pos_inf = std::numeric_limits<double>::infinity();
  const double neg_inf = -std::numeric_limits<double>::infinity();
  for (int xid = 0; xid <= 4; ++xid) {
    ENZO_TEST_REQUIRE(
        std::isfinite(enzo::star::DcbhSvmModel::transform_feature(nan_val, xid, 1.0e-20)));
    ENZO_TEST_REQUIRE(
        std::isfinite(enzo::star::DcbhSvmModel::transform_feature(pos_inf, xid, 1.0e-20)));
    ENZO_TEST_REQUIRE(
        std::isfinite(enzo::star::DcbhSvmModel::transform_feature(neg_inf, xid, 1.0e-20)));
  }
  ENZO_TEST_REQUIRE(enzo::star::DcbhSvmModel::transform_feature(-1.0, 0, 1.0e-20) == -20.0);
  ENZO_TEST_REQUIRE(std::abs(enzo::star::DcbhSvmModel::transform_feature(-9.0, 1, 0.0) - 1.0) <
                    1.0e-14);
  ENZO_TEST_REQUIRE(std::abs(enzo::star::DcbhSvmModel::transform_feature(9.0, 2, 0.0) - 1.0) <
                    1.0e-14);
  ENZO_TEST_REQUIRE(enzo::star::DcbhSvmModel::transform_feature(-9.0, 2, 0.0) == 0.0);
  ENZO_TEST_REQUIRE(enzo::star::DcbhSvmModel::transform_feature(-5.0, 3, 0.0) == -1.0);
  ENZO_TEST_REQUIRE(enzo::star::DcbhSvmModel::transform_feature(0.0, 3, 0.0) == 0.0);
  ENZO_TEST_REQUIRE(enzo::star::DcbhSvmModel::transform_feature(5.0, 3, 0.0) == 1.0);
  ENZO_TEST_REQUIRE(enzo::star::DcbhSvmModel::transform_feature(-1.0, 4, 1.0e-20) == -20.0);
  ENZO_TEST_REQUIRE(std::abs(enzo::star::DcbhSvmModel::transform_feature(-11.0, 4, 1.0e-20) - 1.0) <
                    1.0e-14);
}

// Verifies WriteParameterFile / ReadParameterFile round-trip, collective SVM preload, and
// startup validation of all 6 SmartStarSVM* parameters across 1 or 2 MPI ranks.
void RunParamRoundTripAndValidationChecks() {
  const std::string bundle = FindSvmBundlePath();
  std::int64_t root_pid = static_cast<std::int64_t>(getpid());
#ifdef USE_MPI
  MPI_Bcast(&root_pid, 1, enzo::mpi_type<std::int64_t>(), 0, MPI_COMM_WORLD);
#endif
  char path[160] = {0};
  enzo::format_to_buf(path, "/tmp/enzo_svm_param_rt_{}.enzo", root_pid);

  if (MyProcessorNumber == ROOT_PROCESSOR) {
    TopGridData meta_out{};
    SetDefaultGlobalValues(meta_out);
    meta_out.TopGridRank = 3;
    meta_out.TopGridDims[0] = 8;
    meta_out.TopGridDims[1] = 8;
    meta_out.TopGridDims[2] = 8;
    meta_out.ResubmitCommand = NULL;
    meta_out.SimulationUUID = NULL;
#ifdef NEW_PROBLEM_TYPES
    ProblemTypeName = NULL;
#endif
    ParticleSplitterMustRefineIDFile = NULL;
    SmartStarSVMSeeding = 2;
    SmartStarSVMModelFile = const_cast<char *>(bundle.c_str());
    SmartStarSVMSubset = const_cast<char *>("gas_full");
    SmartStarSVMThreshold = Real(0.25);
    SmartStarSVMApertureRadiusPc = Real(35.0);
    SmartStarSVMPromoteDirectBH = 1;
    UsePhysicalUnit = 1;
    GlobalDensityUnits = Real(1.0);
    GlobalLengthUnits = Real(1.0);
    GlobalTimeUnits = Real(1.0);

    FILE *wfp = std::fopen(path, "w");
    ENZO_TEST_REQUIRE(wfp != nullptr);
    ENZO_TEST_REQUIRE(WriteParameterFile(wfp, meta_out) != FAIL);
    std::fclose(wfp);

    // Verify write_if_set skips null string parameters without emitting "(null)".
    SmartStarSVMModelFile = nullptr;
    SmartStarSVMSubset = nullptr;
    char null_path[160] = {0};
    enzo::format_to_buf(null_path, "/tmp/enzo_svm_param_null_{}.enzo", root_pid);
    FILE *nfp = std::fopen(null_path, "w");
    ENZO_TEST_REQUIRE(nfp != nullptr);
    ENZO_TEST_REQUIRE(WriteParameterFile(nfp, meta_out) != FAIL);
    std::fclose(nfp);
    std::ifstream nifs(null_path);
    const std::string ntext((std::istreambuf_iterator<char>(nifs)),
                            std::istreambuf_iterator<char>());
    std::remove(null_path);
    ENZO_TEST_REQUIRE(ntext.find("(null)") == std::string::npos);
    ENZO_TEST_REQUIRE(ntext.find("SmartStarSVMModelFile") == std::string::npos);
    ENZO_TEST_REQUIRE(ntext.find("SmartStarSVMSubset") == std::string::npos);
  }
#ifdef USE_MPI
  MPI_Barrier(MPI_COMM_WORLD);
#endif

  // Collective ReadParameterFile must parse all 6 keys and preload gas_full on every rank.
  auto &mset = enzo::star::DcbhSvmModelSet::instance();
  mset.reset();
  TopGridData meta_in{};
  SetDefaultGlobalValues(meta_in);
  meta_in.TopGridRank = 3;
  meta_in.TopGridDims[0] = 8;
  meta_in.TopGridDims[1] = 8;
  meta_in.TopGridDims[2] = 8;
  meta_in.ResubmitCommand = NULL;
  meta_in.SimulationUUID = NULL;
  Real init_dt = Real(0.0);
  FILE *rfp = std::fopen(path, "r");
  ENZO_TEST_REQUIRE(rfp != nullptr);
  ENZO_TEST_REQUIRE(ReadParameterFile(rfp, meta_in, &init_dt) != FAIL);
  std::fclose(rfp);

  ENZO_TEST_REQUIRE(SmartStarSVMSeeding == 2);
  ENZO_TEST_REQUIRE(SmartStarSVMModelFile != nullptr && bundle == SmartStarSVMModelFile);
  ENZO_TEST_REQUIRE(SmartStarSVMSubset != nullptr &&
                    std::strcmp(SmartStarSVMSubset, "gas_full") == 0);
  ENZO_TEST_REQUIRE(std::abs(static_cast<double>(SmartStarSVMThreshold) - 0.25) < 1.0e-6);
  ENZO_TEST_REQUIRE(std::abs(static_cast<double>(SmartStarSVMApertureRadiusPc) - 35.0) < 1.0e-6);
  ENZO_TEST_REQUIRE(SmartStarSVMPromoteDirectBH == 1);
  ENZO_TEST_REQUIRE(mset.find_loaded(bundle, "gas_full") != nullptr);

  delete[] SmartStarSVMModelFile;
  delete[] SmartStarSVMSubset;
  SmartStarSVMModelFile = const_cast<char *>(bundle.c_str());
  SmartStarSVMSubset = const_cast<char *>("star_main");

#ifdef USE_MPI
  MPI_Barrier(MPI_COMM_WORLD);
#endif
  if (MyProcessorNumber == ROOT_PROCESSOR) {
    std::remove(path);
  }

#ifndef CONFIG_THROW_ABORT
  // Verify invalid SmartStarSVMSeeding and SmartStarSVMApertureRadiusPc fail fast at startup.
  if (MyProcessorNumber == ROOT_PROCESSOR) {
    const char *bad_decks[2] = {
        "SmartStarSVMSeeding = 3\n",
        "SmartStarSVMApertureRadiusPc = -5.0\n",
    };
    for (int bi = 0; bi < 2; ++bi) {
      char bad_path[160] = {0};
      enzo::format_to_buf(bad_path, "/tmp/enzo_svm_bad_{}_{}.enzo", root_pid, bi);
      FILE *bfp = std::fopen(bad_path, "w");
      ENZO_TEST_REQUIRE(bfp != nullptr);
      std::fputs(bad_decks[bi], bfp);
      std::fclose(bfp);

      TopGridData bad_meta{};
      SetDefaultGlobalValues(bad_meta);
      bad_meta.TopGridRank = 3;
      bad_meta.TopGridDims[0] = 8;
      bad_meta.TopGridDims[1] = 8;
      bad_meta.TopGridDims[2] = 8;
      bad_meta.ResubmitCommand = NULL;
      bad_meta.SimulationUUID = NULL;
      FILE *brfp = std::fopen(bad_path, "r");
      ENZO_TEST_REQUIRE(brfp != nullptr);
      bool threw = false;
      try {
        (void)ReadParameterFile(brfp, bad_meta, &init_dt);
      } catch (const EnzoFatalException &) {
        threw = true;
      }
      std::fclose(brfp);
      std::remove(bad_path);
      ENZO_TEST_REQUIRE(threw);
    }
  }
#endif
#ifdef USE_MPI
  MPI_Barrier(MPI_COMM_WORLD);
#endif
}

// Helper subclass exposing protected ActiveParticleType fields for test particle setup.
struct SmartStarTestAccessor : public ActiveParticleType_SmartStar {
  static void Setup(ActiveParticleType_SmartStar *ss, int enabled_id, PINT id, int pclass,
                    FLOAT birth_time, Real mass, FLOAT x, FLOAT y, FLOAT z, grid *owner) {
    auto *acc = static_cast<SmartStarTestAccessor *>(ss);
    acc->type = enabled_id;
    acc->Identifier = id;
    acc->ParticleClass = pclass;
    acc->BirthTime = static_cast<Real>(birth_time);
    acc->Mass = mass;
    acc->oldmass = mass;
    acc->level = 0;
    acc->GridID = 1;
    acc->CurrentGrid = owner;
    acc->pos[0] = x;
    acc->pos[1] = y;
    acc->pos[2] = z;
  }
};

// Helper to build a single converging dense core grid with optional kdissH2I and particles
// and invoke ActiveParticleType_SmartStar::EvaluateFormation on rank 0.
struct SmartStarCoreFixture {
  grid g;
  int dims[3] = {0, 0, 0};
  int gsize = 0;
  int center_idx = 0;
  int kdiss_num = -1;
  std::vector<Real> temp_buf;
  std::vector<Real> metal_buf;
  std::vector<Real> h2_buf;
  std::vector<Real> dm_buf;
  Real density_units = Real(1.0e-22);
  Real length_units = static_cast<Real>(100.0 * pc_cm);
  Real time_units = Real(1.0e15);
  FLOAT dx = FLOAT(1.0 / 8.0);
  double cell_vol_cgs = 0.0;

  void build(int hydro_method, bool with_kdiss, Real kdiss_val) {
    NumberOfGhostZones = 3;
    MaxVelocityIndex = 3;
    HydroMethod = hydro_method;
    DualEnergyFormalism = 0;
    MultiSpecies = 0;
    RadiativeCooling = 0;
    Gamma = static_cast<Real>(5.0 / 3.0);
    ComovingCoordinates = 0;
    MaximumRefinementLevel = 0;
    RefineBy = 2;
    ActiveParticleDensityThreshold = Real(1.0e4);  // 1e4 cm^-3 -> code threshold ~ 167.3
    PopIIIMetalCriticalFraction = Real(1.0e-4);
    PopIIIH2CriticalFraction = Real(1.0e-4);
    SmartStarSMSLifetime = Real(1.0e6);
    SmartStarSpin = Real(0.674351);
    UsePhysicalUnit = 1;
    GlobalDensityUnits = density_units;
    GlobalLengthUnits = length_units;
    GlobalTimeUnits = time_units;
    for (int d = 0; d < MAX_DIMENSION; ++d) {
      DomainLeftEdge[d] = FLOAT(0.0);
      DomainRightEdge[d] = FLOAT(1.0);
      DomainLeftBoundaryCondition[d] = periodic;
      DomainRightBoundaryCondition[d] = periodic;
    }
    for (int m = 0; m < MAX_FLAGGING_METHODS; ++m) {
      CellFlaggingMethod[m] = INT_UNDEFINED;
    }

    // 8^3 active cells across 4 pc box => dx = 0.5 pc < SMS_RESOLUTION (1.0 pc).
    length_units = static_cast<Real>(4.0 * pc_cm);
    GlobalLengthUnits = length_units;
    dx = FLOAT(1.0 / 8.0);
    cell_vol_cgs = std::pow(static_cast<double>(dx) * static_cast<double>(length_units), 3.0);

    for (int d = 0; d < 3; ++d) {
      dims[d] = 8 + 2 * NumberOfGhostZones;
    }
    FLOAT left[3] = {FLOAT(0.0), FLOAT(0.0), FLOAT(0.0)};
    FLOAT right[3] = {FLOAT(1.0), FLOAT(1.0), FLOAT(1.0)};
    g.SetProcessorNumber(ROOT_PROCESSOR);
    g.PrepareGrid(3, dims, left, right, 0);
    g.SetTime(FLOAT(1.25));
    g.SetTimeStep(FLOAT(1.0e-4));

    if (MyProcessorNumber == ROOT_PROCESSOR) {
      Real vel0[3] = {Real(0.0), Real(0.0), Real(0.0)};
      Real b0[3] = {Real(0.0), Real(0.0), Real(0.0)};
      ENZO_TEST_REQUIRE(g.InitializeUniformGrid(Real(1.0), Real(1.0), Real(1.0), vel0, b0) != FAIL);
      if (with_kdiss) {
        int types_to_add[1] = {kdissH2I};
        ENZO_TEST_REQUIRE(g.AddFields(types_to_add, 1) != FAIL);
        g.RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
        kdiss_num = g.FindBaryonFieldIndex(kdissH2I);
        ENZO_TEST_REQUIRE(kdiss_num >= 0);
      }
      gsize = g.GetGridSize();
      Real *rho = g.AccessDensity();
      Real *vx = g.AccessVelocity1();
      Real *vy = g.AccessVelocity2();
      Real *vz = g.AccessVelocity3();
      Real *kdiss = (kdiss_num >= 0) ? g.AccessBaryonField(kdiss_num) : nullptr;
      const int ic = NumberOfGhostZones + 4;
      const int jc = NumberOfGhostZones + 4;
      const int kc = NumberOfGhostZones + 4;
      center_idx = ic + (jc + kc * dims[1]) * dims[0];
      const double xc_peak = (4.5) * static_cast<double>(dx);
      for (int k = 0; k < dims[2]; ++k) {
        const double zf = (k - NumberOfGhostZones) * static_cast<double>(dx);
        const double zc = zf + 0.5 * static_cast<double>(dx);
        for (int j = 0; j < dims[1]; ++j) {
          const double yf = (j - NumberOfGhostZones) * static_cast<double>(dx);
          const double yc = yf + 0.5 * static_cast<double>(dx);
          for (int i = 0; i < dims[0]; ++i) {
            const double xf = (i - NumberOfGhostZones) * static_cast<double>(dx);
            const double xc = xf + 0.5 * static_cast<double>(dx);
            const int idx = i + (j + k * dims[1]) * dims[0];
            rho[idx] = Real(1.0);
            const bool is_zeus = (hydro_method == Zeus_Hydro);
            vx[idx] = static_cast<Real>(-2.0 * ((is_zeus ? xf : xc) - xc_peak));
            vy[idx] = static_cast<Real>(-2.0 * ((is_zeus ? yf : yc) - xc_peak));
            vz[idx] = static_cast<Real>(-2.0 * ((is_zeus ? zf : zc) - xc_peak));
            if (kdiss != nullptr) {
              kdiss[idx] = kdiss_val;
            }
          }
        }
      }
      // Single high-density peak cell exceeding threshold (~167.3) and MASSTHRESHOLD (0.1 Msun).
      rho[center_idx] = Real(300.0);
      temp_buf.assign(static_cast<std::size_t>(gsize), Real(8000.0));
      metal_buf.assign(static_cast<std::size_t>(gsize), Real(0.0));
      h2_buf.assign(static_cast<std::size_t>(gsize), Real(1.0e-8));
      dm_buf.assign(static_cast<std::size_t>(gsize), Real(50.0));
    }
  }

  ActiveParticleFormationData make_formation_data() {
    ActiveParticleFormationData data = data_default;
    data.MaxNumberOfNewParticles = 16;
    data.DensityUnits = density_units;
    data.LengthUnits = length_units;
    data.TemperatureUnits = Real(1.0);
    data.TimeUnits = time_units;
    data.VelocityUnits = length_units / time_units;
    data.MassUnits =
        static_cast<double>(density_units) * std::pow(static_cast<double>(length_units), 3.0);
    data.level = 0;
    data.CellSize = dx;
    data.GridID = 1;
    int ge_num = -1, te_num = -1;
    ENZO_TEST_REQUIRE(g.IdentifyPhysicalQuantities(data.DensNum, ge_num, data.Vel1Num, data.Vel2Num,
                                                   data.Vel3Num, te_num) != FAIL);
    data.TENum = te_num;
    data.GENum = ge_num;
    data.MetalNum = -1;
    data.ColourNum = -1;
    data.GravPotentialNum = -1;
    data.Temperature = temp_buf.data();
    data.TotalMetals = metal_buf.data();
    data.H2Fraction = h2_buf.data();
    data.DarkMatterDensity = dm_buf.data();
    return data;
  }
};

// End-to-end tests of C1 (LW units + kdissH2I + disabled bg), C2 (ParticleMass dx^3 +
// ActiveParticles + type filtering + periodic wrap), C3 (direct-BH mass drain/lifecycle),
// C4 (r2 == 0 central cell + Zeus velocity centering), and C5 (unloaded model guard).
void RunSmartStarFormationAndDirectBhTests() {
  const std::string bundle = FindSvmBundlePath();
  char ss_name[] = "SmartStar";
  if (ActiveParticleType_SmartStar().GetEnabledParticleID() < 0) {
    SmartStarSVMSeeding = 0;
    EnableActiveParticleType(ss_name);
  }
  const int smart_id = ActiveParticleType_SmartStar().GetEnabledParticleID();
  ENZO_TEST_REQUIRE(smart_id >= 0);

  auto &mset = enzo::star::DcbhSvmModelSet::instance();

  // Test C5: EvaluateFormation returns FAIL cleanly when model is not preloaded (no MPI_Bcast).
  {
    mset.reset();
    SmartStarCoreFixture fx;
    fx.build(PPM_DirectEuler, false, Real(0.0));
    SmartStarSVMSeeding = 1;
    SmartStarSVMModelFile = const_cast<char *>(bundle.c_str());
    SmartStarSVMSubset = const_cast<char *>("metallicity_LW");
    SmartStarSVMThreshold = Real(0.0);
    SmartStarSVMApertureRadiusPc = Real(50.0);
    SmartStarSVMPromoteDirectBH = 0;
    if (MyProcessorNumber == ROOT_PROCESSOR) {
      ActiveParticleFormationData data = fx.make_formation_data();
      ENZO_TEST_REQUIRE(ActiveParticleType_SmartStar::EvaluateFormation(&fx.g, data) == FAIL);
      ENZO_TEST_REQUIRE(data.NumberOfNewParticles == 0);
    }
  }

  // Test C1: j_lw_cgs TimeUnits scaling, disabled RadiationFieldType == 0, and local kdissH2I.
  // In metallicity_LW at Z = 0: J21 = 0 -> dec = +41.15 (> 0); J21 = 100 -> dec = -1.18 (< 0);
  // buggy missing /TimeUnits gives J21 = 1e17 -> dec = +16.69 (> 0).
  mset.ensure_loaded(bundle, "metallicity_LW");
  {
    SmartStarCoreFixture fx;
    fx.build(PPM_DirectEuler, false, Real(0.0));
    SmartStarSVMSeeding = 1;
    SmartStarSVMModelFile = const_cast<char *>(bundle.c_str());
    SmartStarSVMSubset = const_cast<char *>("metallicity_LW");
    SmartStarSVMThreshold = Real(0.0);
    SmartStarSVMApertureRadiusPc = Real(50.0);
    SmartStarSVMPromoteDirectBH = 0;
    const Real k31_j100_code =
        static_cast<Real>(1.42e-12 * 100.0 * static_cast<double>(fx.time_units));

    if (MyProcessorNumber == ROOT_PROCESSOR) {
      // (a) RadiationFieldType == 1 with J21 = 100 in code units => dec < 0 => rejected.
      RadiationFieldType = 1;
      TabulatedLWBackground = 0;
      RateData.k31 = k31_j100_code;
      ActiveParticleFormationData d1 = fx.make_formation_data();
      ENZO_TEST_REQUIRE(ActiveParticleType_SmartStar::EvaluateFormation(&fx.g, d1) == SUCCESS);
      ENZO_TEST_REQUIRE(d1.NumberOfNewParticles == 0);

      // (b) RadiationFieldType == 0 disables RateData.k31 => J21 = 0 => dec > 0 => spawns SMS.
      RadiationFieldType = 0;
      RateData.k31 = k31_j100_code;
      ActiveParticleFormationData d2 = fx.make_formation_data();
      ENZO_TEST_REQUIRE(ActiveParticleType_SmartStar::EvaluateFormation(&fx.g, d2) == SUCCESS);
      ENZO_TEST_REQUIRE(d2.NumberOfNewParticles == 1);
      ENZO_TEST_REQUIRE(
          static_cast<ActiveParticleType_SmartStar *>(d2.NewParticles[0])->ParticleClass == SMS);
    }

    // (c) Local 3D kdissH2I = k31(J21=100) with RadiationFieldType == 0 => dec < 0 => rejected.
    SmartStarCoreFixture fx_rt;
    fx_rt.build(PPM_DirectEuler, true, k31_j100_code);
    if (MyProcessorNumber == ROOT_PROCESSOR) {
      RadiationFieldType = 0;
      TabulatedLWBackground = 0;
      RateData.k31 = Real(0.0);
      ActiveParticleFormationData d3 = fx_rt.make_formation_data();
      ENZO_TEST_REQUIRE(ActiveParticleType_SmartStar::EvaluateFormation(&fx_rt.g, d3) == SUCCESS);
      ENZO_TEST_REQUIRE(d3.NumberOfNewParticles == 0);
    }
  }

  // Test C2: ParticleMass dx^3 scaling, non-star filtering, ActiveParticles stars, periodic wrap.
  // In metallicity_stellar_mass at Z = 0: M* = 0 -> dec = +19.29; M* = 100 Msun -> dec = -28.25;
  // buggy missing dx^3 gives M* = 1e5 Msun (here dx=1/8 => 512x) -> dec << -50.
  mset.ensure_loaded(bundle, "metallicity_stellar_mass");
  {
    SmartStarCoreFixture fx;
    fx.build(PPM_DirectEuler, false, Real(0.0));
    SmartStarSVMSeeding = 1;
    SmartStarSVMModelFile = const_cast<char *>(bundle.c_str());
    SmartStarSVMSubset = const_cast<char *>("metallicity_stellar_mass");
    SmartStarSVMApertureRadiusPc = Real(1.8);  // 0.45 in code units (< 0.5 box width)
    SmartStarSVMPromoteDirectBH = 0;

    if (MyProcessorNumber == ROOT_PROCESSOR) {
      const double m_100_code_dens =
          (100.0 * SolarMass) / (static_cast<double>(fx.density_units) * fx.cell_vol_cgs);

      // (a) Non-star particle types (TRACER, BLACK_HOLE, RESET) + existing SmartStar BH ignored.
      fx.g.AllocateNewParticles(3);
      fx.g.SetNumberOfParticles(3);
      FLOAT *px = fx.g.GetParticlePositionHost(0);
      FLOAT *py = fx.g.GetParticlePositionHost(1);
      FLOAT *pz = fx.g.GetParticlePositionHost(2);
      Real *pm = fx.g.GetParticleMassHost();
      int *pt = fx.g.GetParticleTypeHost();
      const FLOAT peak_pos = FLOAT(4.5) * fx.dx;
      for (int p = 0; p < 3; ++p) {
        px[p] = peak_pos;
        py[p] = peak_pos;
        pz[p] = peak_pos;
        pm[p] = static_cast<Real>(m_100_code_dens);
      }
      pt[0] = PARTICLE_TYPE_TRACER;
      pt[1] = PARTICLE_TYPE_BLACK_HOLE;
      pt[2] = PARTICLE_TYPE_RESET;

      auto *existing_bh = new ActiveParticleType_SmartStar();
      SmartStarTestAccessor::Setup(existing_bh, smart_id, 10, BH, FLOAT(0.5),
                                   static_cast<Real>(m_100_code_dens), peak_pos, peak_pos, peak_pos,
                                   &fx.g);
      fx.g.AddActiveParticle(existing_bh);
      delete existing_bh;

      SmartStarSVMThreshold = Real(0.0);
      ActiveParticleFormationData d_nonstar = fx.make_formation_data();
      ENZO_TEST_REQUIRE(ActiveParticleType_SmartStar::EvaluateFormation(&fx.g, d_nonstar) ==
                        SUCCESS);
      ENZO_TEST_REQUIRE(d_nonstar.NumberOfNewParticles == 1);

      // (b) Single 100 Msun PARTICLE_TYPE_STAR across periodic wrap:
      // Peak is at 0.5625; put star at 0.02 => raw |dx| = 0.5425 > 0.45, wrapped |dx| = 0.4575.
      // Use star at 0.99 => raw |dx| = 0.4275, or peak-side wrap: put star at 0.14 => raw = 0.4225.
      // For true periodic wrap: move aperture to 0.48 (1.92 pc) and put star at 0.04 =>
      // raw |0.04 - 0.5625| = 0.5225 > 0.48, wrapped |dx| = 0.4775 <= 0.48!
      SmartStarSVMApertureRadiusPc = Real(1.92);  // 0.48 in code units
      pt[0] = PARTICLE_TYPE_STAR;
      px[0] = FLOAT(0.04);
      py[0] = peak_pos;
      pz[0] = peak_pos;
      // Threshold = 0.0: 100 Msun star counted via periodic wrap => dec = -28.25 < 0 => reject.
      SmartStarSVMThreshold = Real(0.0);
      ActiveParticleFormationData d_wrap = fx.make_formation_data();
      ENZO_TEST_REQUIRE(ActiveParticleType_SmartStar::EvaluateFormation(&fx.g, d_wrap) == SUCCESS);
      ENZO_TEST_REQUIRE(d_wrap.NumberOfNewParticles == 0);
      // With threshold = -50.0: properly dx^3-scaled 100 Msun gives dec = -28.25 > -50 => accept
      // (missing dx^3 would give 51,200 Msun => dec = -92.6 < -50 => would reject!).
      SmartStarSVMThreshold = Real(-50.0);
      ActiveParticleFormationData d_scale = fx.make_formation_data();
      ENZO_TEST_REQUIRE(ActiveParticleType_SmartStar::EvaluateFormation(&fx.g, d_scale) == SUCCESS);
      ENZO_TEST_REQUIRE(d_scale.NumberOfNewParticles == 1);

      // (c) Disable standard star; add finalized ActiveParticleType_SmartStar (POPIII) => counted.
      pt[0] = PARTICLE_TYPE_TRACER;
      auto *existing_pop3 = new ActiveParticleType_SmartStar();
      SmartStarTestAccessor::Setup(existing_pop3, smart_id, 11, POPIII, FLOAT(0.5),
                                   static_cast<Real>(m_100_code_dens), peak_pos, peak_pos, peak_pos,
                                   &fx.g);
      fx.g.AddActiveParticle(existing_pop3);
      delete existing_pop3;

      SmartStarSVMThreshold = Real(0.0);
      ActiveParticleFormationData d_ap_star = fx.make_formation_data();
      ENZO_TEST_REQUIRE(ActiveParticleType_SmartStar::EvaluateFormation(&fx.g, d_ap_star) ==
                        SUCCESS);
      ENZO_TEST_REQUIRE(d_ap_star.NumberOfNewParticles == 0);
    }
  }

  // Test C3 & C4: Direct-BH formation + RemoveMassFromGridAfterFormation mass drain & lifecycle,
  // plus tiny aperture (< dx_pc, testing r2 == 0 central peak cell) and Zeus_Hydro centering.
  mset.ensure_loaded(bundle, "metallicity_stellar_mass");
  for (int hydro_idx = 0; hydro_idx < 2; ++hydro_idx) {
    const int hm = (hydro_idx == 0) ? PPM_DirectEuler : Zeus_Hydro;
    SmartStarCoreFixture fx;
    fx.build(hm, false, Real(0.0));
    SmartStarSVMSeeding = 1;
    SmartStarSVMModelFile = const_cast<char *>(bundle.c_str());
    SmartStarSVMSubset = const_cast<char *>("metallicity_stellar_mass");
    SmartStarSVMThreshold = Real(0.0);
    SmartStarSVMApertureRadiusPc = (hydro_idx == 0) ? Real(0.1) : Real(50.0);  // 0.1 pc < dx_pc=0.5
    SmartStarSVMPromoteDirectBH = 1;

    Real rho_before = Real(0.0);
    if (MyProcessorNumber == ROOT_PROCESSOR) {
      rho_before = fx.g.AccessDensity()[fx.center_idx];
      ActiveParticleFormationData d_bh = fx.make_formation_data();
      ENZO_TEST_REQUIRE(ActiveParticleType_SmartStar::EvaluateFormation(&fx.g, d_bh) == SUCCESS);
      ENZO_TEST_REQUIRE(d_bh.NumberOfNewParticles == 1);
      auto *new_bh = static_cast<ActiveParticleType_SmartStar *>(d_bh.NewParticles[0]);
      ENZO_TEST_REQUIRE(new_bh->ParticleClass == BH);
      ENZO_TEST_REQUIRE(new_bh->ReturnBirthTime() == FLOAT_UNDEFINED);
      ENZO_TEST_REQUIRE(new_bh->ReturnMass() == Real(0.0));

      // Attach newborn BH to grid as ActiveParticleHandler does before AfterEvolveLevel.
      ActiveParticleType *cloned = new_bh->clone();
      cloned->SetID(100 + hydro_idx);
      cloned->AssignCurrentGrid(&fx.g);
      fx.g.AddActiveParticle(cloned);
      delete cloned;
    }
    fx.g.SetNumberOfActiveParticles(1);

    LevelHierarchyEntry lentry{};
    lentry.GridData = &fx.g;
    lentry.NextGridThisLevel = nullptr;
    LevelHierarchyEntry *larr[MAX_DEPTH_OF_HIERARCHY] = {nullptr};
    larr[0] = &lentry;

    ENZO_TEST_REQUIRE(ActiveParticleType_SmartStar::RemoveMassFromGridAfterFormation(
                          fx.dx, larr, 0, smart_id) == SUCCESS);

    if (MyProcessorNumber == ROOT_PROCESSOR) {
      ENZO_TEST_REQUIRE(fx.g.ReturnActiveParticles().size() == 1);
      auto *fin_bh = static_cast<ActiveParticleType_SmartStar *>(fx.g.ReturnActiveParticles()[0]);
      const Real rho_after = fx.g.AccessDensity()[fx.center_idx];
      ENZO_TEST_REQUIRE(fin_bh->ParticleClass == BH);
      ENZO_TEST_REQUIRE(fin_bh->ReturnBirthTime() == fx.g.ReturnTime());
      ENZO_TEST_REQUIRE(fin_bh->ReturnMass() > Real(0.0));
      ENZO_TEST_REQUIRE(fin_bh->StellarAge == 0.0);
      ENZO_TEST_REQUIRE(fin_bh->RadiationLifetime >= 1.0e19);
      ENZO_TEST_REQUIRE(rho_after < rho_before);
      const double mass_err =
          std::abs(static_cast<double>(rho_after + fin_bh->ReturnMass() - rho_before));
      ENZO_TEST_REQUIRE(mass_err <= 1.0e-5 * static_cast<double>(rho_before));

      // Without altering density, RemoveMassFromGridAfterFormation drained the peak cell down
      // to DensityThreshold, so re-running EvaluateFormation must NOT spawn a duplicate BH.
      ActiveParticleFormationData d_repeat = fx.make_formation_data();
      ENZO_TEST_REQUIRE(ActiveParticleType_SmartStar::EvaluateFormation(&fx.g, d_repeat) ==
                        SUCCESS);
      ENZO_TEST_REQUIRE(d_repeat.NumberOfNewParticles == 0);
    }
  }
}

// CLI batch evaluator used by tests/handoff/test_svm_sms_parity.py for 1,000-halo cross-code
// parity checks against the NumPy HDF5 reference and Pasta's evaluator.
void RunCliParityMode(const std::string &subset, const std::string &in_path,
                      const std::string &out_path) {
  auto &mset = enzo::star::DcbhSvmModelSet::instance();
  mset.reset();
  const auto &model = mset.ensure_loaded(FindSvmBundlePath(), subset);

  std::ifstream ifs(in_path);
  ENZO_TEST_REQUIRE(ifs.good());
  std::ofstream ofs(out_path);
  ENZO_TEST_REQUIRE(ofs.good());
  ofs.precision(17);

  enzo::star::DcbhHaloFeatureInputs h;
  while (ifs >> h.mass_msun >> h.density_cgs >> h.temp_k >> h.metallicity >> h.h2_fraction >>
         h.rad_vel_cms >> h.j_lw_cgs >> h.sp_gas >> h.sp_dm >> h.rms_vel_kms >>
         h.radial_mass_flux_gs >> h.av_dmdz >> h.stellar_mass_msun) {
    const auto r = model.evaluate(h);
    ofs << r.decision_score << " " << r.gross_scale << " " << r.probability << "\n";
  }
}

}  // namespace

int main(int argc, char **argv) {
#ifdef USE_MPI
  MPI_Init(&argc, &argv);
  MPI_Comm_rank(MPI_COMM_WORLD, &MyProcessorNumber);
  MPI_Comm_size(MPI_COMM_WORLD, &NumberOfProcessors);
#else
  MyProcessorNumber = 0;
  NumberOfProcessors = 1;
#endif

  enzo::target::initialize_device_runtime(0);

  if (argc == 5 && std::strcmp(argv[1], "--eval-file") == 0) {
    RunCliParityMode(argv[2], argv[3], argv[4]);
  } else {
    RunAllKernelChecks();
    RunParamRoundTripAndValidationChecks();
    RunSmartStarFormationAndDirectBhTests();
  }

#ifdef USE_MPI
  MPI_Finalize();
#endif
  return 0;
}
