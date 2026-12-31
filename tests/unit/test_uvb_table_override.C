/***********************************************************************
/
/  UNIT TEST: CONFIGURABLE LW & HM12/PASTA UVB BACKGROUND TABLE PATHS
/
/  PURPOSE:
/    Verifies rank-0 broadcast loading, parameter I/O round-trip, and
/    combined RadiationFieldType = 15 + TabulatedLWBackground = 1 rate
/    interpolation for custom LymanWernerTableFile and HM12PhotoratesFile
/    tables across serial and multi-rank MPI runs.
/
************************************************************************/

#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <unistd.h>

#ifdef USE_MPI
#include <mpi.h>
#endif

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

#include "EnzoFormat.h"
#include "EnzoTableBroadcast.h"
#include "EnzoTestHelpers.h"
#include "phys_constants.h"

int SetDefaultGlobalValues(TopGridData &MetaData);
int ReadParameterFile(FILE *fptr, TopGridData &MetaData, Real *Initialdt);
int WriteParameterFile(FILE *fptr, TopGridData &MetaData, char *filename = NULL);
int InitializeLymanWernerTable();
int InitializeHM12Photorates();
int RadiationFieldCalculateRates(FLOAT Time);
int RadiationFieldLymanWernerTable(Real Redshift, Real *J21);
int GetUnits(Real *DensityUnits, Real *LengthUnits, Real *TemperatureUnits, Real *TimeUnits,
             Real *VelocityUnits, FLOAT Time);

void my_exit(int status) {
  std::exit(status);
}

namespace {

void write_root_file_and_bcast_path(const char *prefix, const char *ext, const char *contents,
                                    std::string &path_out) {
  const bool is_root = (MyProcessorNumber == ROOT_PROCESSOR);
  if (is_root) {
    char buf[256] = {0};
    const std::int64_t pid = static_cast<std::int64_t>(getpid());
    enzo::format_to_buf(buf, "/tmp/{}_{}_{}.{}", prefix, NumberOfProcessors, pid, ext);
    path_out = buf;
    FILE *fp = std::fopen(path_out.c_str(), "w");
    ENZO_TEST_REQUIRE(fp != nullptr);
    std::fputs(contents, fp);
    std::fclose(fp);
  }
  enzo::bcast_string(path_out);
}

void remove_root_file(const std::string &path) {
#ifdef USE_MPI
  MPI_Barrier(MPI_COMM_WORLD);
#endif
  if (MyProcessorNumber == ROOT_PROCESSOR && !path.empty()) {
    std::remove(path.c_str());
  }
}

void verify_lw_curve_points() {
  // Table knots: (z=10, J21=1.0), (z=8, J21=2.0), (z=6, J21=4.0) with endpoint clamping.
  const double z_queries[7] = {5.0, 6.0, 7.0, 8.0, 9.0, 10.0, 12.0};
  const double j21_expected[7] = {4.0, 4.0, 3.0, 2.0, 1.5, 1.0, 1.0};
  for (int i = 0; i < 7; ++i) {
    Real j21_got = Real(-1.0);
    ENZO_TEST_REQUIRE(RadiationFieldLymanWernerTable(static_cast<Real>(z_queries[i]), &j21_got) ==
                      SUCCESS);
    ENZO_TEST_REQUIRE(std::isfinite(static_cast<double>(j21_got)));
    ENZO_TEST_REQUIRE(std::abs(static_cast<double>(j21_got) - j21_expected[i]) / j21_expected[i] <
                      1.0e-5);
  }
}

void test_custom_uvb_and_lw_tables() {
  TopGridData meta{};
  ENZO_TEST_REQUIRE(SetDefaultGlobalValues(meta) == SUCCESS);
  ENZO_TEST_REQUIRE(std::strcmp(RadiationData.LymanWernerTableFile, "LW_J21.in") == 0);
  ENZO_TEST_REQUIRE(std::strcmp(RateData.HM12PhotoratesFile, "hm12_photorates.dat") == 0);

  const bool is_root = (MyProcessorNumber == ROOT_PROCESSOR);
  std::string lw_path;
  std::string hm12_path;
  std::string pfile_path;
  std::string out_pfile_path;

  if (is_root) {
    char buf[256] = {0};
    const std::int64_t pid = static_cast<std::int64_t>(getpid());
    enzo::format_to_buf(buf, "/tmp/enzo_lw_custom_{}_{}.in", NumberOfProcessors, pid);
    lw_path = buf;
    enzo::format_to_buf(buf, "/tmp/enzo_hm12_custom_{}_{}.dat", NumberOfProcessors, pid);
    hm12_path = buf;
    enzo::format_to_buf(buf, "/tmp/enzo_uvb_param_{}_{}.enzo", NumberOfProcessors, pid);
    pfile_path = buf;
    enzo::format_to_buf(buf, "/tmp/enzo_uvb_param_out_{}_{}.enzo", NumberOfProcessors, pid);
    out_pfile_path = buf;

    // Ascending LW table verifies automatic descending normalization in InitializeLymanWernerTable.
    FILE *flw = std::fopen(lw_path.c_str(), "w");
    ENZO_TEST_REQUIRE(flw != nullptr);
    std::fputs("# Pasta-Volume exported LW background (z  J21)\n", flw);
    std::fputs("6.000000e+00  4.000000e+00\n", flw);
    std::fputs("8.000000e+00  2.000000e+00\n", flw);
    std::fputs("1.000000e+01  1.000000e+00\n", flw);
    std::fclose(flw);

    FILE *fhm = std::fopen(hm12_path.c_str(), "w");
    ENZO_TEST_REQUIRE(fhm != nullptr);
    std::fputs("# z  HI_i  HI_h[eV/s]  HeI_i  HeI_h[eV/s]  HeII_i  HeII_h[eV/s]  Compton[eV/s]\n",
               fhm);
    std::fputs("6.0  1.0e-12  4.0e-12  5.0e-13  6.0e-12  2.0e-14  8.0e-13  1.0e-18\n", fhm);
    std::fputs("10.0 1.0e-14  4.0e-14  5.0e-15  6.0e-14  2.0e-16  8.0e-15  1.0e-20\n", fhm);
    std::fclose(fhm);

    FILE *fp = std::fopen(pfile_path.c_str(), "w");
    ENZO_TEST_REQUIRE(fp != nullptr);
    enzo::print(fp,
                "ProblemType = 1\n"
                "TopGridRank = 3\n"
                "TopGridDimensions = 8 8 8\n"
                "ComovingCoordinates = 0\n"
                "DensityUnits = 1.67262171e-24\n"
                "LengthUnits = 3.0857e18\n"
                "TimeUnits = 3.1556952e13\n"
                "RadiativeCooling = 1\n"
                "MultiSpecies = 2\n"
                "RadiationFieldType = 15\n"
                "RadiationFieldRedshift = 8.0\n"
                "RadiationRedshiftOn = 20.0\n"
                "RadiationRedshiftFullOn = 15.0\n"
                "RadiationRedshiftDropOff = 0.0\n"
                "RadiationRedshiftOff = 0.0\n"
                "AdjustUVBackground = 0\n"
                "TabulatedLWBackground = 1\n"
                "LymanWernerTableFile = {}\n"
                "HM12PhotoratesFile = {}\n",
                lw_path, hm12_path);
    std::fclose(fp);
  }

  enzo::bcast_string(lw_path);
  enzo::bcast_string(hm12_path);
  enzo::bcast_string(pfile_path);
  enzo::bcast_string(out_pfile_path);

  FILE *fpin = std::fopen(pfile_path.c_str(), "r");
  ENZO_TEST_REQUIRE(fpin != nullptr);
  Real init_dt = Real(0.0);
  ENZO_TEST_REQUIRE(ReadParameterFile(fpin, meta, &init_dt) == SUCCESS);
  std::fclose(fpin);

  ENZO_TEST_REQUIRE(std::strcmp(RadiationData.LymanWernerTableFile, lw_path.c_str()) == 0);
  ENZO_TEST_REQUIRE(std::strcmp(RateData.HM12PhotoratesFile, hm12_path.c_str()) == 0);

  if (is_root) {
    FILE *fpout = std::fopen(out_pfile_path.c_str(), "w");
    ENZO_TEST_REQUIRE(fpout != nullptr);
    ENZO_TEST_REQUIRE(WriteParameterFile(fpout, meta) == SUCCESS);
    std::fclose(fpout);

    std::string written_text;
    ENZO_TEST_REQUIRE(enzo::read_text_file_rank0_bcast(out_pfile_path.c_str(), written_text));
    ENZO_TEST_REQUIRE(written_text.find("LymanWernerTableFile") != std::string::npos);
    ENZO_TEST_REQUIRE(written_text.find("HM12PhotoratesFile") != std::string::npos);
  } else {
    std::string written_text;
    ENZO_TEST_REQUIRE(enzo::read_text_file_rank0_bcast(out_pfile_path.c_str(), written_text));
    ENZO_TEST_REQUIRE(written_text.find(lw_path) != std::string::npos);
    ENZO_TEST_REQUIRE(written_text.find(hm12_path) != std::string::npos);
  }

  ENZO_TEST_REQUIRE(InitializeLymanWernerTable() == SUCCESS);
  ENZO_TEST_REQUIRE(InitializeHM12Photorates() == SUCCESS);
  ENZO_TEST_REQUIRE(RadiationData.NumberOfLWRedshiftBins == 3);
  ENZO_TEST_REQUIRE(RateData.HM12NumberOfRedshiftBins == 2);

  // Verify ascending LW table was normalized to descending order across all 7 query points.
  verify_lw_curve_points();

  // Midpoint z = 8.0 between z = 6 (10^-12) and z = 10 (10^-14) in log10 -> 10^-13 s^-1.
  ENZO_TEST_REQUIRE(RadiationFieldCalculateRates(meta.Time) == SUCCESS);

  Real den_u = Real(0), len_u = Real(0), temp_u = Real(0), time_u = Real(0), vel_u = Real(0);
  ENZO_TEST_REQUIRE(GetUnits(&den_u, &len_u, &temp_u, &time_u, &vel_u, meta.Time) == SUCCESS);
  const double cool_u = (mh * mh * static_cast<double>(len_u) * static_cast<double>(len_u)) /
                        (std::pow(static_cast<double>(time_u), 3.0) * static_cast<double>(den_u));

  const double k24_cgs = static_cast<double>(RateData.k24) / static_cast<double>(time_u);
  const double k25_cgs = static_cast<double>(RateData.k25) / static_cast<double>(time_u);
  const double k26_cgs = static_cast<double>(RateData.k26) / static_cast<double>(time_u);
  const double k31_cgs = static_cast<double>(RateData.k31) / static_cast<double>(time_u);
  const double pihi_cgs = static_cast<double>(CoolData.piHI) * cool_u;
  const double pihei_cgs = static_cast<double>(CoolData.piHeI) * cool_u;
  const double piheii_cgs = static_cast<double>(CoolData.piHeII) * cool_u;

  ENZO_TEST_REQUIRE(std::abs(k24_cgs - 1.0e-13) / 1.0e-13 < 1.0e-5);
  // Note: k25 is HeII photoionization (2e-15 at midpoint), k26 is HeI photoionization (5e-14).
  ENZO_TEST_REQUIRE(std::abs(k25_cgs - 2.0e-15) / 2.0e-15 < 1.0e-5);
  ENZO_TEST_REQUIRE(std::abs(k26_cgs - 5.0e-14) / 5.0e-14 < 1.0e-5);
  // At z = 8.0, LW_J21 = 2.0 -> k31 = 1.42e9 * 2.0 * 1e-21 = 2.84e-12 s^-1.
  ENZO_TEST_REQUIRE(std::abs(k31_cgs - 2.84e-12) / 2.84e-12 < 1.0e-5);
  ENZO_TEST_REQUIRE(std::abs(pihi_cgs - 4.0e-13 * erg_eV) / (4.0e-13 * erg_eV) < 1.0e-5);
  ENZO_TEST_REQUIRE(std::abs(pihei_cgs - 6.0e-13 * erg_eV) / (6.0e-13 * erg_eV) < 1.0e-5);
  ENZO_TEST_REQUIRE(std::abs(piheii_cgs - 8.0e-14 * erg_eV) / (8.0e-14 * erg_eV) < 1.0e-5);

  // Verify descending LW table produces identical interpolation and clamping across all 7 points.
  std::string lw_desc_path;
  write_root_file_and_bcast_path("enzo_lw_desc", "in",
                                 "# Descending LW table\n"
                                 "1.000000e+01  1.000000e+00\n"
                                 "8.000000e+00  2.000000e+00\n"
                                 "6.000000e+00  4.000000e+00\n",
                                 lw_desc_path);
  RadiationData.LymanWernerTableFile = lw_desc_path.c_str();
  ENZO_TEST_REQUIRE(InitializeLymanWernerTable() == SUCCESS);
  verify_lw_curve_points();
  // Also check off-knot z = 9.0 through RadiationFieldCalculateRates (J21 = 1.5).
  RadiationFieldRedshift = Real(9.0);
  ENZO_TEST_REQUIRE(RadiationFieldCalculateRates(meta.Time) == SUCCESS);
  const double k31_z9 = static_cast<double>(RateData.k31) / static_cast<double>(time_u);
  ENZO_TEST_REQUIRE(std::abs(k31_z9 - 1.42e-12 * 1.5) / (1.42e-12 * 1.5) < 1.0e-5);
  // High-z clamping at z = 12.0 must clamp to J21(z=10) = 1.0 rather than extrapolate negative.
  RadiationFieldRedshift = Real(12.0);
  ENZO_TEST_REQUIRE(RadiationFieldCalculateRates(meta.Time) == SUCCESS);
  const double k31_z12 = static_cast<double>(RateData.k31) / static_cast<double>(time_u);
  ENZO_TEST_REQUIRE(std::abs(k31_z12 - 1.42e-12 * 1.0) / (1.42e-12 * 1.0) < 1.0e-5);

  // Verify 1e-99 and 0.0 floored HM12 photorate columns stay finite (no FP32 -inf/NaN).
  std::string hm12_floor_path;
  write_root_file_and_bcast_path(
      "enzo_hm12_floor", "dat",
      "# z  HI_i  HI_h  HeI_i  HeI_h  HeII_i  HeII_h  Compton\n"
      "6.0  1.0e-12  4.0e-12  5.0e-13  6.0e-12  1.0e-99  0.0      1.0e-99\n"
      "10.0 1.0e-14  4.0e-14  5.0e-15  6.0e-14  1.0e-99  1.0e-99  0.0\n",
      hm12_floor_path);
  RateData.HM12PhotoratesFile = hm12_floor_path.c_str();
  ENZO_TEST_REQUIRE(InitializeHM12Photorates() == SUCCESS);
  const double floor_z[3] = {4.0, 8.0, 12.0};
  for (int i = 0; i < 3; ++i) {
    RadiationFieldRedshift = static_cast<Real>(floor_z[i]);
    ENZO_TEST_REQUIRE(RadiationFieldCalculateRates(meta.Time) == SUCCESS);
    ENZO_TEST_REQUIRE(std::isfinite(static_cast<double>(RateData.k24)) &&
                      RateData.k24 >= Real(0.0));
    ENZO_TEST_REQUIRE(std::isfinite(static_cast<double>(RateData.k25)) &&
                      RateData.k25 >= Real(0.0));
    ENZO_TEST_REQUIRE(std::isfinite(static_cast<double>(RateData.k26)) &&
                      RateData.k26 >= Real(0.0));
    ENZO_TEST_REQUIRE(std::isfinite(static_cast<double>(CoolData.piHI)) &&
                      CoolData.piHI >= Real(0.0));
    ENZO_TEST_REQUIRE(std::isfinite(static_cast<double>(CoolData.piHeI)) &&
                      CoolData.piHeI >= Real(0.0));
    ENZO_TEST_REQUIRE(std::isfinite(static_cast<double>(CoolData.piHeII)) &&
                      CoolData.piHeII >= Real(0.0));
  }

  // Verify single-bin (N == 1) LW and HM12 tables clamp cleanly without out-of-bounds reads.
  std::string lw_1bin_path;
  std::string hm12_1bin_path;
  write_root_file_and_bcast_path("enzo_lw_1bin", "in",
                                 "# Single-snapshot LW table\n"
                                 "9.000000e+00  3.500000e+00\n",
                                 lw_1bin_path);
  write_root_file_and_bcast_path("enzo_hm12_1bin", "dat",
                                 "# Single-snapshot HM12 table\n"
                                 "9.0  2.0e-13  8.0e-13  1.0e-13  9.0e-13  1.0e-99  1.0e-99  0.0\n",
                                 hm12_1bin_path);
  RadiationData.LymanWernerTableFile = lw_1bin_path.c_str();
  RateData.HM12PhotoratesFile = hm12_1bin_path.c_str();
  ENZO_TEST_REQUIRE(InitializeLymanWernerTable() == SUCCESS);
  ENZO_TEST_REQUIRE(InitializeHM12Photorates() == SUCCESS);
  ENZO_TEST_REQUIRE(RadiationData.NumberOfLWRedshiftBins == 1);
  ENZO_TEST_REQUIRE(RateData.HM12NumberOfRedshiftBins == 1);
  const double one_bin_z[3] = {5.0, 9.0, 15.0};
  for (int i = 0; i < 3; ++i) {
    RadiationFieldRedshift = static_cast<Real>(one_bin_z[i]);
    ENZO_TEST_REQUIRE(RadiationFieldCalculateRates(meta.Time) == SUCCESS);
    const double k24_1 = static_cast<double>(RateData.k24) / static_cast<double>(time_u);
    const double k31_1 = static_cast<double>(RateData.k31) / static_cast<double>(time_u);
    const double pihi_1 = static_cast<double>(CoolData.piHI) * cool_u;
    ENZO_TEST_REQUIRE(std::abs(k24_1 - 2.0e-13) / 2.0e-13 < 1.0e-5);
    ENZO_TEST_REQUIRE(std::abs(k31_1 - 1.42e-12 * 3.5) / (1.42e-12 * 3.5) < 1.0e-5);
    ENZO_TEST_REQUIRE(std::abs(pihi_1 - 8.0e-13 * erg_eV) / (8.0e-13 * erg_eV) < 1.0e-5);
    ENZO_TEST_REQUIRE(std::isfinite(static_cast<double>(RateData.k25)) &&
                      RateData.k25 >= Real(0.0));
  }

  // Verify malformed / non-monotonic / negative tables are rejected via EnzoFatalException.
  std::string lw_bad_path;
  write_root_file_and_bcast_path("enzo_lw_bad", "in",
                                 "10.0  1.0\n"
                                 "6.0   4.0\n"
                                 "8.0   2.0\n",
                                 lw_bad_path);
  RadiationData.LymanWernerTableFile = lw_bad_path.c_str();
  bool caught_lw_bad = false;
  try {
    InitializeLymanWernerTable();
  } catch (const EnzoFatalException &) {
    caught_lw_bad = true;
  }
  ENZO_TEST_REQUIRE(caught_lw_bad);

  std::string hm12_bad_path;
  write_root_file_and_bcast_path(
      "enzo_hm12_bad", "dat",
      "10.0  1.0e-12  4.0e-12  5.0e-13  6.0e-12  2.0e-14  8.0e-13  1.0e-18\n"
      "6.0   1.0e-14  4.0e-14  5.0e-15  6.0e-14  2.0e-16  8.0e-15  1.0e-20\n",
      hm12_bad_path);
  RateData.HM12PhotoratesFile = hm12_bad_path.c_str();
  bool caught_hm12_bad = false;
  try {
    InitializeHM12Photorates();
  } catch (const EnzoFatalException &) {
    caught_hm12_bad = true;
  }
  ENZO_TEST_REQUIRE(caught_hm12_bad);

  remove_root_file(lw_path);
  remove_root_file(hm12_path);
  remove_root_file(pfile_path);
  remove_root_file(out_pfile_path);
  remove_root_file(lw_desc_path);
  remove_root_file(hm12_floor_path);
  remove_root_file(lw_1bin_path);
  remove_root_file(hm12_1bin_path);
  remove_root_file(lw_bad_path);
  remove_root_file(hm12_bad_path);
}

}  // namespace

int main([[maybe_unused]] int argc, [[maybe_unused]] char **argv) {
#ifdef USE_MPI
  MPI_Init(&argc, &argv);
  int rank = 0, nprocs = 1;
  MPI_Comm_rank(MPI_COMM_WORLD, &rank);
  MPI_Comm_size(MPI_COMM_WORLD, &nprocs);
  MyProcessorNumber = rank;
  NumberOfProcessors = nprocs;
#else
  MyProcessorNumber = 0;
  NumberOfProcessors = 1;
#endif

  test_custom_uvb_and_lw_tables();

#ifdef USE_MPI
  MPI_Finalize();
#endif
  return 0;
}
