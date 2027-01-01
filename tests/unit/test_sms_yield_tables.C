#ifdef USE_MPI
#include "mpi.h"
#endif

#include <cmath>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <string>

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
#include "star/StellarYieldTables.h"

void my_exit(int status) {
  std::exit(status);
}

namespace {

std::string FindSmsBundlePath() {
  const char *candidates[] = {
      "input/nandal_2026_sms_yields.h5",
      "../input/nandal_2026_sms_yields.h5",
      "../../input/nandal_2026_sms_yields.h5",
  };
  for (const char *path : candidates) {
    std::ifstream ifs(path, std::ios::binary);
    if (ifs.good()) {
      return std::string(path);
    }
  }
  return std::string(candidates[0]);
}

void RunCliEval(int mode, const std::string &out_path) {
  auto &tbl = enzo::star::StellarYieldTableSet::instance();
  tbl.clear();
  ENZO_TEST_REQUIRE(tbl.ensure_sms_loaded(FindSmsBundlePath()) == SUCCESS);
  const auto smode = static_cast<enzo::star::SmsMassLossMode>(mode);
  const double masses[2] = {3000.0, 7000.0};
  std::ofstream ofs(out_path);
  ENZO_TEST_REQUIRE(ofs.good());
  ofs << std::setprecision(17);
  for (double m : masses) {
    const double m_ej = tbl.interpolate_sms_yield_msun(smode, m, 0.0, -1);
    const double m_met = tbl.interpolate_sms_yield_msun(smode, m, 0.0, 0);
    const double m_c = tbl.interpolate_sms_yield_msun(smode, m, 0.0, 6);
    const double m_n = tbl.interpolate_sms_yield_msun(smode, m, 0.0, 7);
    const double m_o = tbl.interpolate_sms_yield_msun(smode, m, 0.0, 8);
    ofs << m << " " << m_ej << " " << m_met << " " << m_c << " " << m_n << " " << m_o << " "
        << (m - m_ej) << "\n";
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

  int rc = 0;
  if (argc >= 4 && std::strcmp(argv[1], "--eval-sms") == 0) {
    RunCliEval(std::atoi(argv[2]), argv[3]);
  } else {
    auto &tbl = enzo::star::StellarYieldTableSet::instance();
    tbl.clear();
    ENZO_TEST_REQUIRE(tbl.ensure_sms_loaded(FindSmsBundlePath()) == SUCCESS);
    ENZO_TEST_REQUIRE(tbl.sms_loaded());

    // Exact Nandal+ (2025b) Table 1 anchor row: M = 3026.37 Msun
    const double exp_ej[3] = {302.64, 1498.00, 2158.94};
    const double exp_c[3] = {0.28 + 0.07, 1.73 + 0.47, 4.14 + 0.69};
    const double exp_n[3] = {13.88, 93.03, 138.10};
    const double exp_o[3] = {1.90, 12.31, 44.35};
    for (int m = 0; m < 3; ++m) {
      const auto smode = static_cast<enzo::star::SmsMassLossMode>(m);
      const double mej = tbl.interpolate_sms_yield_msun(smode, 3026.37, 0.0, -1);
      const double mh = tbl.interpolate_sms_yield_msun(smode, 3026.37, 0.0, 1);
      const double mhe = tbl.interpolate_sms_yield_msun(smode, 3026.37, 0.0, 2);
      const double mmet = tbl.interpolate_sms_yield_msun(smode, 3026.37, 0.0, 0);
      const double mc = tbl.interpolate_sms_yield_msun(smode, 3026.37, 0.0, 6);
      const double mn = tbl.interpolate_sms_yield_msun(smode, 3026.37, 0.0, 7);
      const double mo = tbl.interpolate_sms_yield_msun(smode, 3026.37, 0.0, 8);
      const double mne = tbl.interpolate_sms_yield_msun(smode, 3026.37, 0.0, 10);

      ENZO_TEST_REQUIRE(std::abs(mej - exp_ej[m]) <= 1.0e-12);
      ENZO_TEST_REQUIRE(std::abs(mc - exp_c[m]) <= 1.0e-12);
      ENZO_TEST_REQUIRE(std::abs(mn - exp_n[m]) <= 1.0e-12);
      ENZO_TEST_REQUIRE(std::abs(mo - exp_o[m]) <= 1.0e-12);
      ENZO_TEST_REQUIRE(std::abs((mh + mhe + mmet) - mej) <= 1.0e-12 * mej);
      ENZO_TEST_REQUIRE(std::abs((mc + mn + mo + mne) - mmet) <= 1.0e-12 * mej);
      // Verify Z clamping (both Z=0 and Z=0.014 return finite Table 1 yields).
      const double mn_hi = tbl.interpolate_sms_yield_msun(smode, 3026.37, 0.014, 7);
      ENZO_TEST_REQUIRE(std::abs(mn_hi - mn) == 0.0);

#ifdef USE_MPI
      double vals[5] = {mej, mmet, mc, mn, mo};
      double root_vals[5] = {vals[0], vals[1], vals[2], vals[3], vals[4]};
      MPI_Bcast(root_vals, 5, MPI_DOUBLE, 0, MPI_COMM_WORLD);
      for (int c = 0; c < 5; ++c) {
        ENZO_TEST_REQUIRE(vals[c] == root_vals[c]);
      }
#endif
    }
  }

#ifdef USE_MPI
  MPI_Finalize();
#endif
  return rc;
}
