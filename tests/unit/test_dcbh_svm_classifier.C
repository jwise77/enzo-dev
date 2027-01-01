#ifdef USE_MPI
#include "mpi.h"
#endif

#include <cmath>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <string>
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
#include "EnzoTestHelpers.h"
#include "star/DcbhSvmClassifier.h"

void my_exit(int status) {
  std::exit(status);
}

namespace {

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

void RunAllKernelChecks() {
  const std::string bundle = FindSvmBundlePath();
  const char *subsets[] = {
      "star_main", "star_full", "gas_main", "gas_full", "dm_full", "metallicity_stellar_mass",
  };
  const int expected_kernels[] = {1, 1, 1, 1, 2, 0};  // poly, poly, poly, poly, rbf, linear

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
  halo.radial_mass_flux_gs = -5.0e24;
  halo.av_dmdz = 1.0e5;
  halo.stellar_mass_msun = 0.0;

  for (int s = 0; s < 6; ++s) {
    auto &mset = enzo::star::DcbhSvmModelSet::instance();
    mset.reset();
    const auto &model = mset.ensure_loaded(bundle, subsets[s]);
    ENZO_TEST_REQUIRE(model.loaded());
    ENZO_TEST_REQUIRE(model.kernel_type == expected_kernels[s]);
    ENZO_TEST_REQUIRE(model.has_platt);

    const auto res = model.evaluate(halo);
    ENZO_TEST_REQUIRE(std::isfinite(res.decision_score));
    ENZO_TEST_REQUIRE(std::isfinite(res.gross_scale) && res.gross_scale >= 1.0);
    ENZO_TEST_REQUIRE(std::isfinite(res.probability) && res.probability >= 0.0 &&
                      res.probability <= 1.0);

    // Deterministic gate repeatability under fixed (grid_id, cell_idx, cycle).
    const std::uint64_t key = enzo::star::DcbhSvmModel::make_seed_key(12, 345, 7);
    const bool g1 = model.passes_gate(halo, 2, 0.0, key);
    const bool g2 = model.passes_gate(halo, 2, 0.0, key);
    ENZO_TEST_REQUIRE(g1 == g2);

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

  // Verify NaN/zero/negative input safety on log10/sign transforms.
  const double nan_val = std::nan("");
  ENZO_TEST_REQUIRE(
      std::isfinite(enzo::star::DcbhSvmModel::transform_feature(nan_val, 0, 1.0e-20)));
  ENZO_TEST_REQUIRE(enzo::star::DcbhSvmModel::transform_feature(-1.0, 0, 1.0e-20) == -20.0);
  ENZO_TEST_REQUIRE(enzo::star::DcbhSvmModel::transform_feature(-5.0, 3, 0.0) == -1.0);
  ENZO_TEST_REQUIRE(enzo::star::DcbhSvmModel::transform_feature(0.0, 3, 0.0) == 0.0);
  ENZO_TEST_REQUIRE(enzo::star::DcbhSvmModel::transform_feature(5.0, 3, 0.0) == 1.0);
}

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

  if (argc == 5 && std::strcmp(argv[1], "--eval-file") == 0) {
    RunCliParityMode(argv[2], argv[3], argv[4]);
  } else {
    RunAllKernelChecks();
  }

#ifdef USE_MPI
  MPI_Finalize();
#endif
  return 0;
}
