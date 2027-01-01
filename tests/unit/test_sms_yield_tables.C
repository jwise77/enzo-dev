/***********************************************************************
/
/  UNIT & MPI TEST SUITE: NANDAL+ (2025b/2026) SMS CNO WIND YIELDS &
/  SMARTSTAR SMS FEEDBACK, PARAMETER I/O, MERGER, AND RESTART
/
************************************************************************/

#ifdef USE_MPI
#include "mpi.h"
#endif

#include <hdf5.h>

#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iterator>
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
#include "EnzoChemicalRegistry.h"
#include "EnzoFormat.h"
#include "EnzoTarget.h"
#include "EnzoTestHelpers.h"
#include "cooling/CoupledDust.h"
#include "mpi/EnzoMpiExchange.h"
#include "particles/HierarchyAABBIndex.h"
#include "particles/RankActiveParticleTable.h"
#include "phys_constants.h"
#include "star/StellarYieldTables.h"

int SetDefaultGlobalValues(TopGridData &MetaData);
int ReadParameterFile(FILE *fptr, TopGridData &MetaData, Real *Initialdt);
int WriteParameterFile(FILE *fptr, TopGridData &MetaData, char *name = NULL);

void my_exit(int status) {
  std::exit(status);
}

namespace {

// Resolves input/nandal_2026_sms_yields.h5 from common CTest working directories.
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

// Evaluates Nandal+ (2025b) SMS yields at 3000 and 7000 Msun for cross-code parity checks.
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

// Writes a minimal synthetic 3-group SMS HDF5 table on ROOT_PROCESSOR for negative validation.
void WriteCorruptSmsH5OnRoot(const std::string &path, bool non_monotonic_m, bool mej_exceeds_m,
                             bool elem_exceeds_metal) {
  if (MyProcessorNumber != ROOT_PROCESSOR) {
    return;
  }
  const hid_t fid = H5Fcreate(path.c_str(), H5F_ACC_TRUNC, H5P_DEFAULT, H5P_DEFAULT);
  ENZO_TEST_REQUIRE(fid >= 0);

  const double m_vals[2] = {non_monotonic_m ? 5000.0 : 3000.0, non_monotonic_m ? 3000.0 : 5000.0};
  const double z_vals[1] = {0.0};
  const int anums[6] = {-1, 0, 1, 2, 6, 7};
  const double mej0 = mej_exceeds_m ? 3500.0 : 300.0;
  const double met0 = 20.0;
  const double c0 = elem_exceeds_metal ? 15.0 : 5.0;
  const double n0 = elem_exceeds_metal ? 10.0 : 15.0;
  const double y_vals[12] = {
      mej0, met0, 200.0, 80.0, c0, n0, 500.0, 30.0, 340.0, 130.0, 5.0, 25.0,
  };

  const char *kGroups[3] = {"SMS_10pct", "SMS_50pct", "SMS_COcore"};
  for (int g = 0; g < 3; ++g) {
    const hid_t gid = H5Gcreate2(fid, kGroups[g], H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
    ENZO_TEST_REQUIRE(gid >= 0);

    const hsize_t dim_m[1] = {2};
    const hid_t sp_m = H5Screate_simple(1, dim_m, nullptr);
    const hid_t ds_m =
        H5Dcreate2(gid, "M", H5T_NATIVE_DOUBLE, sp_m, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
    ENZO_TEST_REQUIRE(H5Dwrite(ds_m, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, m_vals) >=
                      0);
    H5Dclose(ds_m);
    H5Sclose(sp_m);

    const hsize_t dim_z[1] = {1};
    const hid_t sp_z = H5Screate_simple(1, dim_z, nullptr);
    const hid_t ds_z =
        H5Dcreate2(gid, "Z", H5T_NATIVE_DOUBLE, sp_z, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
    ENZO_TEST_REQUIRE(H5Dwrite(ds_z, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, z_vals) >=
                      0);
    H5Dclose(ds_z);
    H5Sclose(sp_z);

    const hsize_t dim_a[1] = {6};
    const hid_t sp_a = H5Screate_simple(1, dim_a, nullptr);
    const hid_t ds_a = H5Dcreate2(gid, "atomic_numbers", H5T_NATIVE_INT, sp_a, H5P_DEFAULT,
                                  H5P_DEFAULT, H5P_DEFAULT);
    ENZO_TEST_REQUIRE(H5Dwrite(ds_a, H5T_NATIVE_INT, H5S_ALL, H5S_ALL, H5P_DEFAULT, anums) >= 0);
    H5Dclose(ds_a);
    H5Sclose(sp_a);

    const hsize_t dim_y[3] = {2, 1, 6};
    const hid_t sp_y = H5Screate_simple(3, dim_y, nullptr);
    const hid_t ds_y =
        H5Dcreate2(gid, "yields", H5T_NATIVE_DOUBLE, sp_y, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
    ENZO_TEST_REQUIRE(H5Dwrite(ds_y, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, y_vals) >=
                      0);
    H5Dclose(ds_y);
    H5Sclose(sp_y);

    H5Gclose(gid);
  }
  H5Fclose(fid);
}

// Verifies Nandal+ (2025b) Table 1 anchor rows, interior linear interpolation, low/high-mass
// extrapolation, unmodeled heavy elements, non-positive/NaN guards, MPI agreement, invalid
// mode rejection, and corrupted HDF5 rejection.
void RunYieldTableChecks() {
  const std::string bundle = FindSmsBundlePath();
  auto &tbl = enzo::star::StellarYieldTableSet::instance();
  tbl.clear();
  ENZO_TEST_REQUIRE(tbl.ensure_sms_loaded(bundle) == SUCCESS);
  ENZO_TEST_REQUIRE(tbl.sms_loaded());

  // 1. Exact Nandal+ (2025b) Table 1 anchor row: M = 3026.37 Msun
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
    // Z clamping (Z = 0 and Z = 0.014 return identical Table 1 yields).
    ENZO_TEST_REQUIRE(tbl.interpolate_sms_yield_msun(smode, 3026.37, 0.014, 7) == mn);

    // 2. Interior linear interpolation at M = 4500 Msun.
    const auto &grid = tbl.sms_table(smode);
    ENZO_TEST_REQUIRE(grid.nm >= 2);
    const double m_mid = 4500.0;
    int im = 0;
    for (int k = 0; k + 1 < grid.nm; ++k) {
      if (grid.m_grid[static_cast<std::size_t>(k)] <= m_mid &&
          m_mid <= grid.m_grid[static_cast<std::size_t>(k + 1)]) {
        im = k;
        break;
      }
    }
    const double t =
        (m_mid - grid.m_grid[static_cast<std::size_t>(im)]) /
        (grid.m_grid[static_cast<std::size_t>(im + 1)] - grid.m_grid[static_cast<std::size_t>(im)]);
    const double exp_mid_ej = (1.0 - t) * grid.mtot[static_cast<std::size_t>(im * grid.nz)] +
                              t * grid.mtot[static_cast<std::size_t>((im + 1) * grid.nz)];
    const double mid_ej = tbl.interpolate_sms_yield_msun(smode, m_mid, 0.0, -1);
    const double mid_h = tbl.interpolate_sms_yield_msun(smode, m_mid, 0.0, 1);
    const double mid_he = tbl.interpolate_sms_yield_msun(smode, m_mid, 0.0, 2);
    const double mid_met = tbl.interpolate_sms_yield_msun(smode, m_mid, 0.0, 0);
    const double mid_c = tbl.interpolate_sms_yield_msun(smode, m_mid, 0.0, 6);
    const double mid_n = tbl.interpolate_sms_yield_msun(smode, m_mid, 0.0, 7);
    const double mid_o = tbl.interpolate_sms_yield_msun(smode, m_mid, 0.0, 8);
    const double mid_ne = tbl.interpolate_sms_yield_msun(smode, m_mid, 0.0, 10);
    ENZO_TEST_REQUIRE(std::abs(mid_ej - exp_mid_ej) <= 1.0e-12 * exp_mid_ej);
    ENZO_TEST_REQUIRE(std::abs((mid_h + mid_he + mid_met) - mid_ej) <= 1.0e-12 * mid_ej);
    ENZO_TEST_REQUIRE(std::abs((mid_c + mid_n + mid_o + mid_ne) - mid_met) <= 1.0e-12 * mid_ej);

    // 3. Low-mass (500 Msun) and high-mass (25000 Msun) linear extrapolation + closure + N > O.
    const double ext_masses[2] = {500.0, 25000.0};
    for (double me : ext_masses) {
      const double edge_m = (me < grid.m_grid.front()) ? grid.m_grid.front() : grid.m_grid.back();
      const double edge_ej = tbl.interpolate_sms_yield_msun(smode, edge_m, 0.0, -1);
      const double ee = tbl.interpolate_sms_yield_msun(smode, me, 0.0, -1);
      const double eh = tbl.interpolate_sms_yield_msun(smode, me, 0.0, 1);
      const double ehe = tbl.interpolate_sms_yield_msun(smode, me, 0.0, 2);
      const double emet = tbl.interpolate_sms_yield_msun(smode, me, 0.0, 0);
      const double ec = tbl.interpolate_sms_yield_msun(smode, me, 0.0, 6);
      const double en = tbl.interpolate_sms_yield_msun(smode, me, 0.0, 7);
      const double eo = tbl.interpolate_sms_yield_msun(smode, me, 0.0, 8);
      const double ene = tbl.interpolate_sms_yield_msun(smode, me, 0.0, 10);
      ENZO_TEST_REQUIRE(ee > 0.0 && ee < me);
      ENZO_TEST_REQUIRE(std::abs(ee - edge_ej * (me / edge_m)) <= 1.0e-12 * ee);
      ENZO_TEST_REQUIRE(std::abs((eh + ehe + emet) - ee) <= 1.0e-12 * ee);
      ENZO_TEST_REQUIRE(std::abs((ec + en + eo + ene) - emet) <= 1.0e-12 * ee);
      ENZO_TEST_REQUIRE(en > eo);  // Super-solar N/O signature preserved under extrapolation
    }

    // 4. Unmodeled heavy elements (Fe Z=26, Sr Z=38) and non-positive/NaN mass guards.
    ENZO_TEST_REQUIRE(tbl.interpolate_sms_yield_msun(smode, 3026.37, 0.0, 26) == 0.0);
    ENZO_TEST_REQUIRE(tbl.interpolate_sms_yield_msun(smode, 3026.37, 0.0, 38) == 0.0);
    ENZO_TEST_REQUIRE(tbl.interpolate_sms_yield_msun(smode, 0.0, 0.0, -1) == 0.0);
    ENZO_TEST_REQUIRE(tbl.interpolate_sms_yield_msun(smode, -100.0, 0.0, 7) == 0.0);
    ENZO_TEST_REQUIRE(tbl.interpolate_sms_yield_msun(
                          smode, std::numeric_limits<double>::quiet_NaN(), 0.0, -1) == 0.0);

#ifdef USE_MPI
    // 5. Cross-rank MPI_Allreduce exact bit agreement across all ranks.
    double loc[6] = {mej, mmet, mc, mn, mo, mid_ej};
    double gmin[6] = {0.0};
    double gmax[6] = {0.0};
    MPI_Allreduce(loc, gmin, 6, MPI_DOUBLE, MPI_MIN, MPI_COMM_WORLD);
    MPI_Allreduce(loc, gmax, 6, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
    for (int c = 0; c < 6; ++c) {
      ENZO_TEST_REQUIRE(gmin[c] == gmax[c]);
    }
#endif
  }

#ifndef CONFIG_THROW_ABORT
  // 6. Invalid SmsMassLossMode fails fast via EnzoFatalException (no silent fallback).
  for (int bad_mode : {-1, 3}) {
    bool threw_interp = false;
    try {
      (void)tbl.interpolate_sms_yield_msun(static_cast<enzo::star::SmsMassLossMode>(bad_mode),
                                           3026.37, 0.0, -1);
    } catch (const EnzoFatalException &) {
      threw_interp = true;
    }
    ENZO_TEST_REQUIRE(threw_interp);

    bool threw_tbl = false;
    try {
      (void)tbl.sms_table(static_cast<enzo::star::SmsMassLossMode>(bad_mode));
    } catch (const EnzoFatalException &) {
      threw_tbl = true;
    }
    ENZO_TEST_REQUIRE(threw_tbl);
  }

  // 7. Collective rejection of corrupted / non-monotonic HDF5 SMS tables.
  std::int64_t root_pid = static_cast<std::int64_t>(getpid());
#ifdef USE_MPI
  MPI_Bcast(&root_pid, 1, enzo::mpi_type<std::int64_t>(), 0, MPI_COMM_WORLD);
#endif
  const bool cases[3][3] = {
      {true, false, false},  // non-monotonic M axis
      {false, true, false},  // Mej >= M
      {false, false, true},  // sum_{Z>=3} elem > Metal_Mtot
  };
  for (int ci = 0; ci < 3; ++ci) {
    char bad_path[160] = {0};
    enzo::format_to_buf(bad_path, "/tmp/enzo_sms_bad_{}_{}.h5", root_pid, ci);
    WriteCorruptSmsH5OnRoot(bad_path, cases[ci][0], cases[ci][1], cases[ci][2]);
#ifdef USE_MPI
    MPI_Barrier(MPI_COMM_WORLD);
#endif
    bool threw = false;
    try {
      (void)tbl.ensure_sms_loaded(bad_path);
    } catch (const EnzoFatalException &) {
      threw = true;
    }
    ENZO_TEST_REQUIRE(threw);
    ENZO_TEST_REQUIRE(!tbl.sms_loaded());
#ifdef USE_MPI
    MPI_Barrier(MPI_COMM_WORLD);
#endif
    if (MyProcessorNumber == ROOT_PROCESSOR) {
      std::remove(bad_path);
    }
  }
#endif

  // Reload valid bundle cleanly for subsequent tests.
  ENZO_TEST_REQUIRE(tbl.ensure_sms_loaded(bundle) == SUCCESS);
  ENZO_TEST_REQUIRE(tbl.sms_loaded());
}

// Verifies WriteParameterFile / ReadParameterFile round-trip, null filename omission
// (no "(null)"), collective SMS preload, and invalid-parameter startup failure checks.
void RunParamRoundTripAndValidationChecks() {
  const std::string bundle = FindSmsBundlePath();
  std::int64_t root_pid = static_cast<std::int64_t>(getpid());
#ifdef USE_MPI
  MPI_Bcast(&root_pid, 1, enzo::mpi_type<std::int64_t>(), 0, MPI_COMM_WORLD);
#endif
  char path[160] = {0};
  enzo::format_to_buf(path, "/tmp/enzo_sms_param_rt_{}.enzo", root_pid);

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
    SmartStarSMSWindFeedback = 1;
    SmartStarSMSMassLossMode = 2;
    SmartStarSMSYieldsFilename = const_cast<char *>(bundle.c_str());
    SmartStarSMSWindVelocityKmS = Real(450.0);
    UsePhysicalUnit = 1;
    GlobalDensityUnits = Real(1.0);
    GlobalLengthUnits = Real(1.0);
    GlobalTimeUnits = Real(1.0);

    FILE *wfp = std::fopen(path, "w");
    ENZO_TEST_REQUIRE(wfp != nullptr);
    ENZO_TEST_REQUIRE(WriteParameterFile(wfp, meta_out) != FAIL);
    std::fclose(wfp);

    // Null SmartStarSMSYieldsFilename must be omitted cleanly without emitting "(null)".
    SmartStarSMSYieldsFilename = nullptr;
    char null_path[160] = {0};
    enzo::format_to_buf(null_path, "/tmp/enzo_sms_param_null_{}.enzo", root_pid);
    FILE *nfp = std::fopen(null_path, "w");
    ENZO_TEST_REQUIRE(nfp != nullptr);
    ENZO_TEST_REQUIRE(WriteParameterFile(nfp, meta_out) != FAIL);
    std::fclose(nfp);
    std::ifstream nifs(null_path);
    const std::string ntext((std::istreambuf_iterator<char>(nifs)),
                            std::istreambuf_iterator<char>());
    std::remove(null_path);
    ENZO_TEST_REQUIRE(ntext.find("(null)") == std::string::npos);
    ENZO_TEST_REQUIRE(ntext.find("SmartStarSMSYieldsFilename") == std::string::npos);
  }
#ifdef USE_MPI
  MPI_Barrier(MPI_COMM_WORLD);
#endif

  // Collective ReadParameterFile parses all 4 keys and preloads SMS yields on every rank.
  auto &tbl = enzo::star::StellarYieldTableSet::instance();
  tbl.clear();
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

  ENZO_TEST_REQUIRE(SmartStarSMSWindFeedback == 1);
  ENZO_TEST_REQUIRE(SmartStarSMSMassLossMode == 2);
  ENZO_TEST_REQUIRE(SmartStarSMSYieldsFilename != nullptr && bundle == SmartStarSMSYieldsFilename);
  ENZO_TEST_REQUIRE(std::abs(static_cast<double>(SmartStarSMSWindVelocityKmS) - 450.0) < 1.0e-5);
  ENZO_TEST_REQUIRE(tbl.sms_loaded());

  delete[] SmartStarSMSYieldsFilename;
  SmartStarSMSYieldsFilename = const_cast<char *>(bundle.c_str());

#ifdef USE_MPI
  MPI_Barrier(MPI_COMM_WORLD);
#endif
  if (MyProcessorNumber == ROOT_PROCESSOR) {
    std::remove(path);
  }

#ifndef CONFIG_THROW_ABORT
  if (MyProcessorNumber == ROOT_PROCESSOR) {
    const char *bad_decks[3] = {
        "SmartStarSMSWindFeedback = 3\n",
        "SmartStarSMSMassLossMode = 3\n",
        "SmartStarSMSWindVelocityKmS = -10.0\n",
    };
    for (int bi = 0; bi < 3; ++bi) {
      char bad_path[160] = {0};
      enzo::format_to_buf(bad_path, "/tmp/enzo_sms_bad_param_{}_{}.enzo", root_pid, bi);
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

// Accessor exposing protected ActiveParticleType fields for unit-test SmartStar setup.
struct SmsSmartStarAccessor : public ActiveParticleType_SmartStar {
  static void Setup(ActiveParticleType_SmartStar *ss, int enabled_id, PINT id, int pclass,
                    double code_mass, FLOAT birth_time, double rad_life, Real metallicity, FLOAT x,
                    FLOAT y, FLOAT z) {
    auto *acc = static_cast<SmsSmartStarAccessor *>(ss);
    acc->type = enabled_id;
    acc->Identifier = id;
    acc->level = 0;
    acc->GridID = 1;
    acc->Mass = code_mass;
    acc->oldmass = static_cast<Real>(code_mass);
    acc->BirthTime = static_cast<Real>(birth_time);
    acc->ParticleClass = pclass;
    acc->Metallicity = metallicity;
    acc->pos[0] = x;
    acc->pos[1] = y;
    acc->pos[2] = z;
    acc->vel[0] = Real(0.0);
    acc->vel[1] = Real(0.0);
    acc->vel[2] = Real(0.0);
    acc->AccretionRadius = FLOAT(0.05);
    acc->InfluenceRadius = Real(0.05);
    acc->RadiationLifetime = rad_life;
    acc->StellarAge = rad_life;
    acc->SMSEjectedMass = Real(0.0);
    acc->TimeIndex = -1;
  }
};

// Snapshot of conserved hydrodynamic, metal, C/N/O/Ne, and coupled-dust totals across 2 grids.
struct SmsGridTotals {
  double gas_mass_msun = 0.0;
  double total_energy_erg = 0.0;
  double kinetic_energy_erg = 0.0;
  double px_code = 0.0;
  double py_code = 0.0;
  double pz_code = 0.0;
  double metal_z2_msun = 0.0;
  double metal_z3_msun = 0.0;
  double elem_c_msun = 0.0;
  double elem_n_msun = 0.0;
  double elem_o_msun = 0.0;
  double elem_ne_msun = 0.0;
  double dust_tot_msun = 0.0;
};

// Sums active-zone baryon mass, energy, momentum, dual metals, C/N/O/Ne, and dust collectively.
SmsGridTotals SumTwoGridTotals(grid *grids[2], double vcell, double mass_u_msun, double e_conv) {
  double loc[13] = {0.0};
  const field_type ft_c = enzo::chem::primary_element_field(6);
  const field_type ft_n = enzo::chem::primary_element_field(7);
  const field_type ft_o = enzo::chem::primary_element_field(8);
  const field_type ft_ne = enzo::chem::primary_element_field(10);

  for (int gi = 0; gi < 2; ++gi) {
    grid *gd = grids[gi];
    if (gd->ReturnProcessorNumber() != MyProcessorNumber) {
      continue;
    }
    gd->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
    const int gdims[3] = {gd->GetGridDimension(0), gd->GetGridDimension(1),
                          gd->GetGridDimension(2)};
    const int gs[3] = {gd->GetGridStartIndex(0), gd->GetGridStartIndex(1),
                       gd->GetGridStartIndex(2)};
    const int ge_i[3] = {gd->GetGridEndIndex(0), gd->GetGridEndIndex(1), gd->GetGridEndIndex(2)};

    const Real *rho = gd->AccessBaryonField(gd->FindBaryonFieldIndex(Density));
    const Real *te = gd->AccessBaryonField(gd->FindBaryonFieldIndex(TotalEnergy));
    const Real *vx = gd->AccessBaryonField(gd->FindBaryonFieldIndex(Velocity1));
    const Real *vy = gd->AccessBaryonField(gd->FindBaryonFieldIndex(Velocity2));
    const Real *vz = gd->AccessBaryonField(gd->FindBaryonFieldIndex(Velocity3));
    const int idx_z2 = gd->FindBaryonFieldIndex(::Metallicity);
    const int idx_z3 = gd->FindBaryonFieldIndex(SNColour);
    const int idx_c = gd->FindBaryonFieldIndex(ft_c);
    const int idx_n = gd->FindBaryonFieldIndex(ft_n);
    const int idx_o = gd->FindBaryonFieldIndex(ft_o);
    const int idx_ne = gd->FindBaryonFieldIndex(ft_ne);
    const Real *z2 = (idx_z2 >= 0) ? gd->AccessBaryonField(idx_z2) : nullptr;
    const Real *z3 = (idx_z3 >= 0) ? gd->AccessBaryonField(idx_z3) : nullptr;
    const Real *fc = (idx_c >= 0) ? gd->AccessBaryonField(idx_c) : nullptr;
    const Real *fn = (idx_n >= 0) ? gd->AccessBaryonField(idx_n) : nullptr;
    const Real *fo = (idx_o >= 0) ? gd->AccessBaryonField(idx_o) : nullptr;
    const Real *fne = (idx_ne >= 0) ? gd->AccessBaryonField(idx_ne) : nullptr;

    const Real *dust_ptrs[enzo::chem::kNumCoupledDustSpecies] = {nullptr};
    for (int di = 0; di < enzo::chem::kNumCoupledDustSpecies; ++di) {
      const int dfi = gd->FindBaryonFieldIndex(static_cast<field_type>(CoupledDustBase + di));
      if (dfi >= 0) {
        dust_ptrs[di] = gd->AccessBaryonField(dfi);
      }
    }

    for (int k = gs[2]; k <= ge_i[2]; ++k) {
      for (int j = gs[1]; j <= ge_i[1]; ++j) {
        for (int i = gs[0]; i <= ge_i[0]; ++i) {
          const std::size_t idx =
              static_cast<std::size_t>(i) +
              static_cast<std::size_t>(gdims[0]) *
                  (static_cast<std::size_t>(j) + static_cast<std::size_t>(gdims[1]) * k);
          const double r = static_cast<double>(rho[idx]);
          const double v1 = static_cast<double>(vx[idx]);
          const double v2 = static_cast<double>(vy[idx]);
          const double v3 = static_cast<double>(vz[idx]);
          loc[0] += r * vcell * mass_u_msun;
          loc[1] += r * static_cast<double>(te[idx]) * vcell * e_conv;
          loc[2] += 0.5 * r * (v1 * v1 + v2 * v2 + v3 * v3) * vcell * e_conv;
          loc[3] += r * v1 * vcell;
          loc[4] += r * v2 * vcell;
          loc[5] += r * v3 * vcell;
          if (z2 != nullptr)
            loc[6] += static_cast<double>(z2[idx]) * vcell * mass_u_msun;
          if (z3 != nullptr)
            loc[7] += static_cast<double>(z3[idx]) * vcell * mass_u_msun;
          if (fc != nullptr)
            loc[8] += static_cast<double>(fc[idx]) * vcell * mass_u_msun;
          if (fn != nullptr)
            loc[9] += static_cast<double>(fn[idx]) * vcell * mass_u_msun;
          if (fo != nullptr)
            loc[10] += static_cast<double>(fo[idx]) * vcell * mass_u_msun;
          if (fne != nullptr)
            loc[11] += static_cast<double>(fne[idx]) * vcell * mass_u_msun;
          for (int di = 0; di < enzo::chem::kNumCoupledDustSpecies; ++di) {
            if (dust_ptrs[di] != nullptr) {
              loc[12] += static_cast<double>(dust_ptrs[di][idx]) * vcell * mass_u_msun;
            }
          }
        }
      }
    }
  }

  double glb[13] = {0.0};
#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    MPI_Allreduce(loc, glb, 13, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
  } else {
    std::memcpy(glb, loc, sizeof(loc));
  }
#else
  std::memcpy(glb, loc, sizeof(loc));
#endif
  SmsGridTotals out{};
  out.gas_mass_msun = glb[0];
  out.total_energy_erg = glb[1];
  out.kinetic_energy_erg = glb[2];
  out.px_code = glb[3];
  out.py_code = glb[4];
  out.pz_code = glb[5];
  out.metal_z2_msun = glb[6];
  out.metal_z3_msun = glb[7];
  out.elem_c_msun = glb[8];
  out.elem_n_msun = glb[9];
  out.elem_o_msun = glb[10];
  out.elem_ne_msun = glb[11];
  out.dust_tot_msun = glb[12];
  return out;
}

// End-to-end 2-grid (cross-rank MPI seam + GPU offload) SmartStarParticleFeedback tests:
//   - Case 1: Mode 1 continuous ramp (collective lazy load, no premature +dt wind at Age=0.72,
//     exact 50% wind at Age=0.875, residual dump + BH collapse at Age=1.05, mass/energy/momentum
//     conservation, exact C/N/O/Ne yields, zero coupled dust, single-counted dual metals).
//   - Case 2: Mode 2 collapse dump on SNColour-only grid with PopIIISupernovaUseColour=0 and
//     PopIIIMetalCriticalFraction=0.0 (verifying C1 SNColour-only routing & <= boundary).
//   - Case 3: Enriched (non-PopIII) SMS on dual-metal grid routing exclusively to Metallicity.
//   - Case 4: Off-level sg_dx != dx invariance using sg->GetCellWidth(0, 0).
void RunSmartStarSmsWindFeedbackChecks(int smart_id) {
  const double tol = (sizeof(Real) == 4) ? 5.0e-4 : 1.0e-8;
  const std::string bundle = FindSmsBundlePath();
  const int proc0 = 0;
  const int proc1 = (NumberOfProcessors > 1) ? 1 : 0;

  NumberOfGhostZones = 3;
  MaxVelocityIndex = 3;
  HydroMethod = PPM_DirectEuler;
  DualEnergyFormalism = TRUE;
  MultiSpecies = 1;
  RadiativeCooling = 1;
  Gamma = static_cast<Real>(5.0 / 3.0);
  ComovingCoordinates = 0;
  MaximumRefinementLevel = 0;
  RefineBy = 2;
  UsePhysicalUnit = 1;
  GlobalDensityUnits = 1.0e-20;
  GlobalLengthUnits = 1.54283879e20;  // 50 pc => dx = 3.125 pc
  GlobalTimeUnits = 3.15576e13;       // 1 Myr
  GlobalMassUnits = GlobalDensityUnits * std::pow(GlobalLengthUnits, 3.0);
  const double vel_u = GlobalLengthUnits / GlobalTimeUnits;
  const double mass_u_msun = GlobalMassUnits / enzo::phys::SolarMass;
  const double e_conv = GlobalMassUnits * vel_u * vel_u;

  SmartStarFeedback = TRUE;
  SmartStarSMSYieldsFilename = const_cast<char *>(bundle.c_str());
  SmartStarSMSWindVelocityKmS = Real(300.0);
  MultiMetals = 2;

  auto &chem = enzo::chem::GlobalConfig();
  chem.clear();
  chem.follow_stellar_yields = 1;
  chem.atomic_numbers = {6, 7, 8, 10};
  chem.track_wind_density = 1;
  chem.pop3_formation = 1;
  auto &dust_p = enzo::dust::GlobalCoupledDustParams();
  dust_p = enzo::dust::CoupledDustParams{};
  dust_p.enabled = 1;
  enzo::dust::FinalizeCoupledDustConfig(chem, dust_p);
  enzo::chem::FinalizeChemicalRegistryConfig(MultiMetals, chem);
  MultiSpecies = 0;
  RadiativeCooling = 0;

  for (int d = 0; d < 3; ++d) {
    DomainLeftEdge[d] = FLOAT(0.0);
    DomainRightEdge[d] = FLOAT(1.0);
    DomainLeftBoundaryCondition[d] = periodic;
    DomainRightBoundaryCondition[d] = periodic;
  }

  const FLOAT dx = FLOAT(1.0 / 16.0);
  const double vcell = std::pow(static_cast<double>(dx), 3.0);
  const double m_star_msun = 3026.37;
  const double v_wind_cms = 300.0 * km_cm;

  auto &tbl = enzo::star::StellarYieldTableSet::instance();
  ENZO_TEST_REQUIRE(tbl.ensure_sms_loaded(bundle) == SUCCESS);
  const double exp_ej = tbl.interpolate_sms_yield_msun(enzo::star::SmsMassLossMode::kTenPercent,
                                                       m_star_msun, 0.0, -1);
  const double exp_met =
      tbl.interpolate_sms_yield_msun(enzo::star::SmsMassLossMode::kTenPercent, m_star_msun, 0.0, 0);
  const double exp_c =
      tbl.interpolate_sms_yield_msun(enzo::star::SmsMassLossMode::kTenPercent, m_star_msun, 0.0, 6);
  const double exp_n =
      tbl.interpolate_sms_yield_msun(enzo::star::SmsMassLossMode::kTenPercent, m_star_msun, 0.0, 7);
  const double exp_o =
      tbl.interpolate_sms_yield_msun(enzo::star::SmsMassLossMode::kTenPercent, m_star_msun, 0.0, 8);
  const double exp_ne = tbl.interpolate_sms_yield_msun(enzo::star::SmsMassLossMode::kTenPercent,
                                                       m_star_msun, 0.0, 10);

  auto run_two_grid_case = [&](int wind_mode, int use_sn_colour_param, Real pop3_z_crit,
                               Real star_z, bool include_metallicity, bool include_sncolour,
                               FLOAT call_dx, bool test_continuous_ramp) {
    SmartStarSMSWindFeedback = wind_mode;
    SmartStarSMSMassLossMode = 0;
    PopIIISupernovaUseColour = use_sn_colour_param;
    PopIIIMetalCriticalFraction = pop3_z_crit;

    int dims[3] = {8 + 2 * NumberOfGhostZones, 16 + 2 * NumberOfGhostZones,
                   16 + 2 * NumberOfGhostZones};
    FLOAT left0[3] = {FLOAT(0.0), FLOAT(0.0), FLOAT(0.0)};
    FLOAT right0[3] = {FLOAT(0.5), FLOAT(1.0), FLOAT(1.0)};
    FLOAT left1[3] = {FLOAT(0.5), FLOAT(0.0), FLOAT(0.0)};
    FLOAT right1[3] = {FLOAT(1.0), FLOAT(1.0), FLOAT(1.0)};

    grid g0, g1;
    g0.SetProcessorNumber(proc0);
    g1.SetProcessorNumber(proc1);
    g0.SetGridID(301);
    g1.SetGridID(302);
    g0.PrepareGrid(3, dims, left0, right0, 0);
    g1.PrepareGrid(3, dims, left1, right1, 0);
    g0.SetTimeStep(Real(0.05));
    g1.SetTimeStep(Real(0.05));

    std::vector<int> ftypes = {
        Density,
        TotalEnergy,
        InternalEnergy,
        Velocity1,
        Velocity2,
        Velocity3,
        static_cast<int>(enzo::chem::primary_element_field(6)),
        static_cast<int>(enzo::chem::primary_element_field(7)),
        static_cast<int>(enzo::chem::primary_element_field(8)),
        static_cast<int>(enzo::chem::primary_element_field(10)),
        MetalWindMassiveDensity,
    };
    if (include_metallicity) {
      ftypes.push_back(::Metallicity);
    }
    if (include_sncolour) {
      ftypes.push_back(SNColour);
    }
    for (int di = 0; di < enzo::chem::kNumCoupledDustSpecies; ++di) {
      ftypes.push_back(CoupledDustBase + di);
    }

    grid *grids[2] = {&g0, &g1};
    for (grid *gd : grids) {
      if (gd->ReturnProcessorNumber() == MyProcessorNumber) {
        ENZO_TEST_REQUIRE(gd->AddFields(ftypes.data(), static_cast<int>(ftypes.size())) != FAIL);
        const int sz = gd->GetGridSize();
        for (int ft : ftypes) {
          Real *arr = gd->AccessBaryonField(gd->FindBaryonFieldIndex(ft));
          for (int idx = 0; idx < sz; ++idx) {
            arr[idx] = Real(0.0);
          }
        }
        Real *rho = gd->AccessBaryonField(gd->FindBaryonFieldIndex(Density));
        Real *te = gd->AccessBaryonField(gd->FindBaryonFieldIndex(TotalEnergy));
        Real *ge = gd->AccessBaryonField(gd->FindBaryonFieldIndex(InternalEnergy));
        for (int idx = 0; idx < sz; ++idx) {
          rho[idx] = Real(1.0);
          ge[idx] = Real(0.1);
          te[idx] = Real(0.1);
        }
      }
    }

    const double code_mass0 = m_star_msun / (mass_u_msun * vcell);
    if (MyProcessorNumber == proc0) {
      auto *ss = new ActiveParticleType_SmartStar();
      // Place at x = 0.5 - 0.5*dx so 3.5*dx sphere straddles the proc0/proc1 MPI seam.
      SmsSmartStarAccessor::Setup(ss, smart_id, PINT(9101), SMS, code_mass0, FLOAT(0.0), 1.0,
                                  star_z, FLOAT(0.5) - FLOAT(0.5) * dx, FLOAT(0.5), FLOAT(0.5));
      g0.AddActiveParticle(ss);
      delete ss;
    }
    g0.SetNumberOfActiveParticles(1);
    g1.SetNumberOfActiveParticles(0);

    HierarchyEntry h0{}, h1{};
    h0.GridData = &g0;
    h1.GridData = &g1;
    h0.NextGridThisLevel = &h1;
    LevelHierarchyEntry le0{}, le1{};
    le0.GridData = &g0;
    le0.GridHierarchyEntry = &h0;
    le0.NextGridThisLevel = &le1;
    le1.GridData = &g1;
    le1.GridHierarchyEntry = &h1;
    LevelHierarchyEntry *larr[MAX_DEPTH_OF_HIERARCHY] = {nullptr};
    larr[0] = &le0;

    enzo::particles::HierarchyAABBIndex::instance().invalidate_all();

    const SmsGridTotals t0 = SumTwoGridTotals(grids, vcell, mass_u_msun, e_conv);
    const bool expect_pop3 =
        (pop3_z_crit > Real(0.0)) ? (star_z <= pop3_z_crit) : (star_z <= Real(0.0));
    const bool expect_sncol = include_sncolour && (expect_pop3 || !include_metallicity);

    if (test_continuous_ramp) {
      // Clear SMS table first to verify collective pre-loop lazy load on all ranks (I1).
      tbl.clear();
      ENZO_TEST_REQUIRE(!tbl.sms_loaded());

      // Step 1: Age = 0.72 <= 0.75 * tau_sms (while Age + dt = 0.77 > 0.75) -> ZERO wind (C2).
      g0.SetTime(FLOAT(0.72));
      g1.SetTime(FLOAT(0.72));
      ENZO_TEST_REQUIRE(ActiveParticleType_SmartStar::SmartStarParticleFeedback(
                            call_dx, larr, 0, smart_id) == SUCCESS);
      ENZO_TEST_REQUIRE(tbl.sms_loaded());
      const SmsGridTotals t1 = SumTwoGridTotals(grids, vcell, mass_u_msun, e_conv);
      ENZO_TEST_REQUIRE(std::abs(t1.gas_mass_msun - t0.gas_mass_msun) <= tol * exp_ej);
      if (MyProcessorNumber == proc0) {
        auto *ss = static_cast<ActiveParticleType_SmartStar *>(g0.ReturnActiveParticles()[0]);
        ENZO_TEST_REQUIRE(ss->SMSEjectedMass == Real(0.0));
        ENZO_TEST_REQUIRE(ss->ParticleClass == SMS);
      }

      // Step 2: Age = 0.875 -> exact f_cum = 0.50 wind ejection.
      g0.SetTime(FLOAT(0.875));
      g1.SetTime(FLOAT(0.875));
      ENZO_TEST_REQUIRE(ActiveParticleType_SmartStar::SmartStarParticleFeedback(
                            call_dx, larr, 0, smart_id) == SUCCESS);
      const SmsGridTotals t2 = SumTwoGridTotals(grids, vcell, mass_u_msun, e_conv);
      const double half_ej = 0.5 * exp_ej;
      const double half_met = 0.5 * exp_met;
      const double half_e = 0.5 * (half_ej * SolarMass) * v_wind_cms * v_wind_cms;
      ENZO_TEST_REQUIRE(std::abs((t2.gas_mass_msun - t0.gas_mass_msun) - half_ej) / half_ej < tol);
      ENZO_TEST_REQUIRE(std::abs((t2.total_energy_erg - t0.total_energy_erg) - half_e) / half_e <
                        tol);
      ENZO_TEST_REQUIRE(t2.kinetic_energy_erg > 0.0);
      const double p_scale = (half_ej / mass_u_msun) * (v_wind_cms / vel_u);
      ENZO_TEST_REQUIRE(std::abs(t2.px_code) < 1.0e-5 * p_scale);
      ENZO_TEST_REQUIRE(std::abs(t2.py_code) < 1.0e-5 * p_scale);
      ENZO_TEST_REQUIRE(std::abs(t2.pz_code) < 1.0e-5 * p_scale);
      ENZO_TEST_REQUIRE(std::abs(t2.elem_c_msun - 0.5 * exp_c) / (0.5 * exp_c) < tol);
      ENZO_TEST_REQUIRE(std::abs(t2.elem_n_msun - 0.5 * exp_n) / (0.5 * exp_n) < tol);
      ENZO_TEST_REQUIRE(std::abs(t2.elem_o_msun - 0.5 * exp_o) / (0.5 * exp_o) < tol);
      ENZO_TEST_REQUIRE(std::abs(t2.elem_ne_msun - 0.5 * exp_ne) / (0.5 * exp_ne) < tol);
      ENZO_TEST_REQUIRE(t2.dust_tot_msun == 0.0);
      if (expect_sncol) {
        ENZO_TEST_REQUIRE(t2.metal_z2_msun == 0.0);
        ENZO_TEST_REQUIRE(std::abs(t2.metal_z3_msun - half_met) / half_met < tol);
      } else {
        ENZO_TEST_REQUIRE(std::abs(t2.metal_z2_msun - half_met) / half_met < tol);
        ENZO_TEST_REQUIRE(t2.metal_z3_msun == 0.0);
      }
      if (MyProcessorNumber == proc0) {
        auto *ss = static_cast<ActiveParticleType_SmartStar *>(g0.ReturnActiveParticles()[0]);
        const double rem_msun = ss->ReturnMass() * vcell * mass_u_msun;
        ENZO_TEST_REQUIRE(std::abs((rem_msun + half_ej) - m_star_msun) / m_star_msun < tol);
        ENZO_TEST_REQUIRE(std::abs(static_cast<double>(ss->SMSEjectedMass) - half_ej) / half_ej <
                          tol);
        // Verify FP32 oldmass sync prevents spurious UpdateAccretionRateStats rollback (C2).
        ENZO_TEST_REQUIRE(static_cast<Real>(ss->ReturnMass()) - ss->oldmass >= Real(-1.0e-10));
        ENZO_TEST_REQUIRE(ss->ParticleClass == SMS);
      }
    } else {
      // Collapse-only mode: Age = 0.90 < tau_sms -> ZERO wind.
      g0.SetTime(FLOAT(0.90));
      g1.SetTime(FLOAT(0.90));
      ENZO_TEST_REQUIRE(ActiveParticleType_SmartStar::SmartStarParticleFeedback(
                            call_dx, larr, 0, smart_id) == SUCCESS);
      const SmsGridTotals t_pre = SumTwoGridTotals(grids, vcell, mass_u_msun, e_conv);
      ENZO_TEST_REQUIRE(std::abs(t_pre.gas_mass_msun - t0.gas_mass_msun) <= tol * exp_ej);
    }

    // Final step: Age = 1.05 > tau_sms -> full residual dump + promotion to BH.
    g0.SetTime(FLOAT(1.05));
    g1.SetTime(FLOAT(1.05));
    ENZO_TEST_REQUIRE(ActiveParticleType_SmartStar::SmartStarParticleFeedback(call_dx, larr, 0,
                                                                              smart_id) == SUCCESS);
    const SmsGridTotals tf = SumTwoGridTotals(grids, vcell, mass_u_msun, e_conv);
    const double full_e = 0.5 * (exp_ej * SolarMass) * v_wind_cms * v_wind_cms;
    ENZO_TEST_REQUIRE(std::abs((tf.gas_mass_msun - t0.gas_mass_msun) - exp_ej) / exp_ej < tol);
    ENZO_TEST_REQUIRE(std::abs((tf.total_energy_erg - t0.total_energy_erg) - full_e) / full_e <
                      tol);
    const double p_scale_full = (exp_ej / mass_u_msun) * (v_wind_cms / vel_u);
    ENZO_TEST_REQUIRE(std::abs(tf.px_code) < 1.0e-5 * p_scale_full);
    ENZO_TEST_REQUIRE(std::abs(tf.py_code) < 1.0e-5 * p_scale_full);
    ENZO_TEST_REQUIRE(std::abs(tf.pz_code) < 1.0e-5 * p_scale_full);
    ENZO_TEST_REQUIRE(std::abs(tf.elem_c_msun - exp_c) / exp_c < tol);
    ENZO_TEST_REQUIRE(std::abs(tf.elem_n_msun - exp_n) / exp_n < tol);
    ENZO_TEST_REQUIRE(std::abs(tf.elem_o_msun - exp_o) / exp_o < tol);
    ENZO_TEST_REQUIRE(std::abs(tf.elem_ne_msun - exp_ne) / exp_ne < tol);
    ENZO_TEST_REQUIRE(tf.dust_tot_msun == 0.0);
    if (expect_sncol) {
      ENZO_TEST_REQUIRE(tf.metal_z2_msun == 0.0);
      ENZO_TEST_REQUIRE(std::abs(tf.metal_z3_msun - exp_met) / exp_met < tol);
    } else {
      ENZO_TEST_REQUIRE(std::abs(tf.metal_z2_msun - exp_met) / exp_met < tol);
      ENZO_TEST_REQUIRE(tf.metal_z3_msun == 0.0);
    }
    if (MyProcessorNumber == proc0) {
      auto *ss = static_cast<ActiveParticleType_SmartStar *>(g0.ReturnActiveParticles()[0]);
      ENZO_TEST_REQUIRE(ss->ParticleClass == BH);
      const double rem_msun = ss->ReturnMass() * vcell * mass_u_msun;
      ENZO_TEST_REQUIRE(std::abs((rem_msun + exp_ej) - m_star_msun) / m_star_msun < tol);
      ENZO_TEST_REQUIRE(std::abs(static_cast<double>(ss->SMSEjectedMass) - exp_ej) / exp_ej < tol);
    }

    enzo::particles::RankActiveParticleTable::instance().clear();
    enzo::particles::HierarchyAABBIndex::instance().invalidate_all();
  };

  // Case 1: Mode 1 continuous ramp, dual-metal grid, PopIIISupernovaUseColour=1 (C1+C2+I1).
  run_two_grid_case(/*wind_mode=*/1, /*use_sn_colour_param=*/1, /*pop3_z_crit=*/Real(1.0e-6),
                    /*star_z=*/Real(0.0), /*include_metallicity=*/true,
                    /*include_sncolour=*/true, /*call_dx=*/dx, /*test_continuous_ramp=*/true);

  // Case 2: Mode 2 collapse dump, SNColour-only grid, PopIIISupernovaUseColour=0,
  // PopIIIMetalCriticalFraction=0.0 (verifies C1 SNColour-only deposition & <= boundary).
  run_two_grid_case(/*wind_mode=*/2, /*use_sn_colour_param=*/0, /*pop3_z_crit=*/Real(0.0),
                    /*star_z=*/Real(0.0), /*include_metallicity=*/false,
                    /*include_sncolour=*/true, /*call_dx=*/dx, /*test_continuous_ramp=*/false);

  // Case 3: Enriched SMS (z_star > Z_crit) on dual-metal grid -> routes solely to Metallicity.
  run_two_grid_case(/*wind_mode=*/2, /*use_sn_colour_param=*/0, /*pop3_z_crit=*/Real(1.0e-6),
                    /*star_z=*/Real(1.0e-3), /*include_metallicity=*/true,
                    /*include_sncolour=*/true, /*call_dx=*/dx, /*test_continuous_ramp=*/false);

  // Case 4: Off-level call_dx = 2*dx while sg->GetCellWidth(0,0) == dx (verifies C2 sg_dx).
  run_two_grid_case(/*wind_mode=*/2, /*use_sn_colour_param=*/0, /*pop3_z_crit=*/Real(1.0e-6),
                    /*star_z=*/Real(0.0), /*include_metallicity=*/true,
                    /*include_sncolour=*/true, /*call_dx=*/FLOAT(2.0) * dx,
                    /*test_continuous_ramp=*/false);

  chem.clear();
  dust_p = enzo::dust::CoupledDustParams{};
#ifdef USE_MPI
  MPI_Barrier(MPI_COMM_WORLD);
#endif
}

// Verifies SmartMerge SMSEjectedMass conservation, AMR AdjustMassByFactor invariance,
// UpdateAccretionRateStats SMS->POPIII demotion lock when SMSEjectedMass > 0, and legacy
// HDF5 ReadParticles checkpoints missing the SMSEjectedMass dataset.
void RunSmartMergeAccretionAndLegacyRestartChecks(int smart_id) {
  const double tol = (sizeof(Real) == 4) ? 1.0e-5 : 1.0e-12;

  // 1. SmartMerge preserves cumulative SMSEjectedMass [Msun], and AdjustMassByFactor keeps it
  // invariant across AMR level transitions.
  auto *s1 = new ActiveParticleType_SmartStar();
  auto *s2 = new ActiveParticleType_SmartStar();
  SmsSmartStarAccessor::Setup(s1, smart_id, PINT(9201), SMS, 100.0, FLOAT(0.0), 1.0, Real(0.0),
                              FLOAT(0.5), FLOAT(0.5), FLOAT(0.5));
  SmsSmartStarAccessor::Setup(s2, smart_id, PINT(9202), SMS, 50.0, FLOAT(0.1), 1.0, Real(0.0),
                              FLOAT(0.5), FLOAT(0.5), FLOAT(0.5));
  s1->SMSEjectedMass = Real(120.0);
  s2->SMSEjectedMass = Real(80.0);
  s1->SmartMerge(s2);
  ENZO_TEST_REQUIRE(std::abs(static_cast<double>(s1->SMSEjectedMass) - 200.0) <= tol * 200.0);
  ENZO_TEST_REQUIRE(std::abs(s1->ReturnMass() - 150.0) <= tol * 150.0);

  s1->AdjustMassByFactor(8.0);
  ENZO_TEST_REQUIRE(std::abs(s1->ReturnMass() - 1200.0) <= tol * 1200.0);
  ENZO_TEST_REQUIRE(std::abs(static_cast<double>(s1->SMSEjectedMass) - 200.0) <= tol * 200.0);
  delete s1;
  delete s2;

  // 2. UpdateAccretionRateStats demotion lock when SMSEjectedMass > 0 vs demotion when == 0.
  NumberOfGhostZones = 3;
  UsePhysicalUnit = 1;
  ComovingCoordinates = 0;
  GlobalDensityUnits = 1.0e-20;
  GlobalLengthUnits = 3.08567758e18;  // 1 pc box => dx = 0.125 pc < SMS_RESOLUTION (1 pc)
  GlobalTimeUnits = 3.15576e13;       // 1 Myr
  GlobalMassUnits = GlobalDensityUnits * std::pow(GlobalLengthUnits, 3.0);

  int dims[3] = {8 + 2 * NumberOfGhostZones, 8 + 2 * NumberOfGhostZones,
                 8 + 2 * NumberOfGhostZones};
  FLOAT left[3] = {FLOAT(0.0), FLOAT(0.0), FLOAT(0.0)};
  FLOAT right[3] = {FLOAT(1.0), FLOAT(1.0), FLOAT(1.0)};
  grid g;
  g.SetProcessorNumber(0);
  g.SetGridID(401);
  g.PrepareGrid(3, dims, left, right, 0);
  g.SetTime(FLOAT(0.5));  // Age = 0.5 Myr > 10 kyr
  g.SetTimeStep(Real(0.001));
  if (MyProcessorNumber == 0) {
    auto *sms_locked = new ActiveParticleType_SmartStar();
    SmsSmartStarAccessor::Setup(sms_locked, smart_id, PINT(9301), SMS, 10.0, FLOAT(0.0), 1.0,
                                Real(0.0), FLOAT(0.4), FLOAT(0.5), FLOAT(0.5));
    sms_locked->SMSEjectedMass = Real(50.0);
    sms_locked->PushAccretionSample(Real(0.0), Real(0.0));
    g.AddActiveParticle(sms_locked);
    delete sms_locked;

    auto *sms_demote = new ActiveParticleType_SmartStar();
    SmsSmartStarAccessor::Setup(sms_demote, smart_id, PINT(9302), SMS, 10.0, FLOAT(0.0), 1.0,
                                Real(0.0), FLOAT(0.6), FLOAT(0.5), FLOAT(0.5));
    sms_demote->SMSEjectedMass = Real(0.0);
    sms_demote->PushAccretionSample(Real(0.0), Real(0.0));
    g.AddActiveParticle(sms_demote);
    delete sms_demote;
  }
  g.SetNumberOfActiveParticles(2);

  HierarchyEntry h{};
  h.GridData = &g;
  LevelHierarchyEntry le{};
  le.GridData = &g;
  le.GridHierarchyEntry = &h;
  LevelHierarchyEntry *larr[MAX_DEPTH_OF_HIERARCHY] = {nullptr};
  larr[0] = &le;

  const FLOAT dx = FLOAT(1.0 / 8.0);
  ENZO_TEST_REQUIRE(ActiveParticleType_SmartStar::UpdateAccretionRateStats(dx, larr, 0, smart_id) ==
                    SUCCESS);
  if (MyProcessorNumber == 0) {
    auto *p0 = static_cast<ActiveParticleType_SmartStar *>(g.ReturnActiveParticles()[0]);
    auto *p1 = static_cast<ActiveParticleType_SmartStar *>(g.ReturnActiveParticles()[1]);
    ENZO_TEST_REQUIRE(p0->ParticleClass == SMS);     // Locked because SMSEjectedMass > 0
    ENZO_TEST_REQUIRE(p1->ParticleClass == POPIII);  // Demoted because SMSEjectedMass == 0
  }
  enzo::particles::RankActiveParticleTable::instance().clear();

  // 3. Legacy HDF5 ReadParticles without SMSEjectedMass dataset defaults cleanly to 0.0.
  if (MyProcessorNumber == ROOT_PROCESSOR) {
    ActiveParticleList<ActiveParticleType> write_list;
    auto *ws = new ActiveParticleType_SmartStar();
    SmsSmartStarAccessor::Setup(ws, smart_id, PINT(9401), SMS, 42.5, FLOAT(0.25), 1.5, Real(0.0),
                                FLOAT(0.5), FLOAT(0.5), FLOAT(0.5));
    ws->SMSEjectedMass = Real(77.0);
    write_list.insert(*ws);

    char h5_path[160] = {0};
    enzo::format_to_buf(h5_path, "/tmp/enzo_sms_legacy_restart_{}.h5",
                        static_cast<std::int64_t>(getpid()));
    hid_t fid = H5Fcreate(h5_path, H5F_ACC_TRUNC, H5P_DEFAULT, H5P_DEFAULT);
    ENZO_TEST_REQUIRE(fid >= 0);
    ActiveParticleHelpers::WriteParticles<ActiveParticleType_SmartStar>(
        write_list, smart_id, write_list.size(), "SmartStar", fid);
    H5Fclose(fid);

    // Strip SMSEjectedMass dataset to simulate a pre-Phase-1.4 checkpoint file.
    hid_t rw_fid = H5Fopen(h5_path, H5F_ACC_RDWR, H5P_DEFAULT);
    ENZO_TEST_REQUIRE(rw_fid >= 0);
    hid_t grp = H5Gopen2(rw_fid, "SmartStar", H5P_DEFAULT);
    ENZO_TEST_REQUIRE(grp >= 0);
    ENZO_TEST_REQUIRE(H5Ldelete(grp, "SMSEjectedMass", H5P_DEFAULT) >= 0);
    H5Gclose(grp);
    H5Fclose(rw_fid);

    hid_t rd_fid = H5Fopen(h5_path, H5F_ACC_RDONLY, H5P_DEFAULT);
    ENZO_TEST_REQUIRE(rd_fid >= 0);
    ActiveParticleList<ActiveParticleType> read_list;
    int offset = 0;
    const int nread = ActiveParticleHelpers::ReadParticles<ActiveParticleType_SmartStar>(
        read_list, offset, "SmartStar", rd_fid);
    H5Fclose(rd_fid);
    std::remove(h5_path);

    ENZO_TEST_REQUIRE(nread == 1 && read_list.size() == 1);
    auto *rs = static_cast<ActiveParticleType_SmartStar *>(read_list[0]);
    ENZO_TEST_REQUIRE(rs->ReturnID() == PINT(9401));
    ENZO_TEST_REQUIRE(rs->ParticleClass == SMS);
    ENZO_TEST_REQUIRE(std::abs(rs->ReturnMass() - 42.5) <= tol * 42.5);
    ENZO_TEST_REQUIRE(rs->SMSEjectedMass == Real(0.0));
  }
#ifdef USE_MPI
  MPI_Barrier(MPI_COMM_WORLD);
#endif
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
    enzo::target::initialize_device_runtime(0);
    CommunicationDirection = COMMUNICATION_SEND_RECEIVE;
#ifdef USE_MPI
    CommunicationReceiveIndex = 0;
    CommunicationReceiveCurrentDependsOn = COMMUNICATION_NO_DEPENDENCE;
    enzo::mpi::ExchangeContext::global().reset_receives();
#endif

    RunYieldTableChecks();
    RunParamRoundTripAndValidationChecks();

    TopGridData meta{};
    SetDefaultGlobalValues(meta);
    char ss_name[] = "SmartStar";
    EnableActiveParticleType(ss_name);
    ActiveParticleType_SmartStar id_probe;
    const int smart_id = id_probe.GetEnabledParticleID();

    RunSmartStarSmsWindFeedbackChecks(smart_id);
    RunSmartMergeAccretionAndLegacyRestartChecks(smart_id);

    if (MyProcessorNumber == ROOT_PROCESSOR) {
      std::printf("test_sms_yield_tables PASSED (nprocs=%d)\n",
                  static_cast<int>(NumberOfProcessors));
    }
  }

#ifdef USE_MPI
  MPI_Finalize();
#endif
  return rc;
}
