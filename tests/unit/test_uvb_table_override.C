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
int RadiationFieldCalculateRates(FLOAT Redshift);
int GetUnits(Real *DensityUnits, Real *LengthUnits, Real *TemperatureUnits, Real *TimeUnits,
             Real *VelocityUnits, FLOAT Time);

void my_exit(int status) {
  std::exit(status);
}

namespace {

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
    const long pid = static_cast<long>(getpid());
    enzo::format_to_buf(buf, "/tmp/enzo_lw_custom_{}_{}.in", NumberOfProcessors, pid);
    lw_path = buf;
    enzo::format_to_buf(buf, "/tmp/enzo_hm12_custom_{}_{}.dat", NumberOfProcessors, pid);
    hm12_path = buf;
    enzo::format_to_buf(buf, "/tmp/enzo_uvb_param_{}_{}.enzo", NumberOfProcessors, pid);
    pfile_path = buf;
    enzo::format_to_buf(buf, "/tmp/enzo_uvb_param_out_{}_{}.enzo", NumberOfProcessors, pid);
    out_pfile_path = buf;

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

  // Midpoint z = 8.0 between z = 6 (10^-12) and z = 10 (10^-14) in log10 -> 10^-13 s^-1
  ENZO_TEST_REQUIRE(RadiationFieldCalculateRates(static_cast<FLOAT>(8.0)) == SUCCESS);

  Real den_u = Real(0), len_u = Real(0), temp_u = Real(0), time_u = Real(0), vel_u = Real(0);
  ENZO_TEST_REQUIRE(GetUnits(&den_u, &len_u, &temp_u, &time_u, &vel_u, meta.Time) == SUCCESS);
  const double cool_u = (enzo::pow(static_cast<double>(den_u), 2.0) / enzo::pow(mh, 2.0)) *
                        static_cast<double>(time_u) /
                        (static_cast<double>(den_u) * enzo::pow(static_cast<double>(vel_u), 2.0));
  // RadiationFieldCalculateRates defines CoolingUnits = (urho / mh^2) * uvel^2 / utim? Let's check ratio directly:
  (void)cool_u;

  const double k24_cgs = static_cast<double>(RateData.k24) / static_cast<double>(time_u);
  const double k25_cgs = static_cast<double>(RateData.k25) / static_cast<double>(time_u);
  const double k26_cgs = static_cast<double>(RateData.k26) / static_cast<double>(time_u);
  const double k31_cgs = static_cast<double>(RateData.k31) / static_cast<double>(time_u);

  ENZO_TEST_REQUIRE(std::abs(k24_cgs - 1.0e-13) / 1.0e-13 < 1.0e-5);
  // Note: k25 is HeII photoionization (2e-15 at midpoint), k26 is HeI photoionization (5e-14)
  ENZO_TEST_REQUIRE(std::abs(k25_cgs - 2.0e-15) / 2.0e-15 < 1.0e-5);
  ENZO_TEST_REQUIRE(std::abs(k26_cgs - 5.0e-14) / 5.0e-14 < 1.0e-5);
  // At z = 8.0, LW_J21 = 2.0 -> k31 = 1.42e9 * 2.0 * 1e-21 = 2.84e-12 s^-1
  ENZO_TEST_REQUIRE(std::abs(k31_cgs - 2.84e-12) / 2.84e-12 < 1.0e-5);
  ENZO_TEST_REQUIRE(CoolData.piHI > Real(0.0));
  ENZO_TEST_REQUIRE(CoolData.piHeI > Real(0.0));
  ENZO_TEST_REQUIRE(CoolData.piHeII > Real(0.0));

#ifdef USE_MPI
  MPI_Barrier(MPI_COMM_WORLD);
#endif
  if (is_root) {
    std::remove(lw_path.c_str());
    std::remove(hm12_path.c_str());
    std::remove(pfile_path.c_str());
    std::remove(out_pfile_path.c_str());
  }
}

}  // namespace

int main(int argc, char **argv) {
#ifdef USE_MPI
  MPI_Init(&argc, &argv);
  int rank = 0, nprocs = 1;
  MPI_Comm_rank(MPI_COMM_WORLD, &rank);
  MPI_Comm_size(MPI_COMM_WORLD, &nprocs);
  MyProcessorNumber = rank;
  NumberOfProcessors = nprocs;
#else
  (void)argc;
  (void)argv;
  MyProcessorNumber = 0;
  NumberOfProcessors = 1;
#endif

  test_custom_uvb_and_lw_tables();

#ifdef USE_MPI
  MPI_Finalize();
#endif
  return 0;
}
