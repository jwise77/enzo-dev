/***********************************************************************
/
/  UNIT TEST: UPSTREAM GITHUB ISSUE FIXES
/    Covers #196, #123, #182, #154, #149, #146, #136, #26, #178, #194, #228
/
************************************************************************/

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <memory>
#include <string>
#include <vector>
#include <unistd.h>

#ifdef USE_MPI
#include <mpi.h>
#endif

#ifndef ENZO_NO_HDF5
#include <hdf5.h>
#endif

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

#include "DumpPathHelpers.h"
#include "EnzoEOS.h"
#include "FastSiblingLocator.h"
#include "GrackleSupport.h"
#include "Grid_WriteGridCommon.h"
#include "RadiationSource.h"
#include "cooling/RateCoolTypes.h"
#include "particles/RankParticleStore.h"
#ifdef TRANSFER
#include "rt/PhotonTimestepKernels.h"
#endif

int SetDefaultGlobalValues(TopGridData &MetaData);
int ReadParameterFile(FILE *fptr, TopGridData &MetaData, Real *Initialdt);
int WriteParameterFile(FILE *fptr, TopGridData &MetaData, char *name = NULL);
int InitializeRateData(FLOAT Time);
int CosmologyReadParameters(FILE *fptr, FLOAT *StopTime, FLOAT *InitTime);
int PrepareDensityField(LevelHierarchyEntry *LevelArray[], int level, TopGridData *MetaData,
                        FLOAT When, SiblingGridList **SiblingGridListStorage);
void AddLevel(LevelHierarchyEntry *LevelArray[], HierarchyEntry *Grid, int level);
void auto_show_version(FILE *fp);
#ifdef TRANSFER
int RadiativeTransferReadParameters(FILE *fptr);
#endif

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

#define REQUIRE_TRUE(cond)                                                      \
  do {                                                                          \
    if (!(cond)) {                                                              \
      std::fprintf(stderr, "FAILED at %s:%d: %s\n", __FILE__, __LINE__, #cond); \
      std::abort();                                                             \
    }                                                                           \
  } while (0)

namespace {

std::string MakeUniqueTmpPath(const char *tag) {
  char buf[256];
  std::snprintf(buf, sizeof(buf), "/tmp/enzo_issue_test_%ld_r%d_%s", static_cast<long>(getpid()),
                MyProcessorNumber, tag);
  return std::string(buf);
}

bool ExpectReadParamFailure(const char *deck_contents) {
  const std::string path = MakeUniqueTmpPath("bad_param.enzo");
  {
    FILE *fp = std::fopen(path.c_str(), "w");
    REQUIRE_TRUE(fp != NULL);
    std::fputs(deck_contents, fp);
    std::fclose(fp);
  }

  TopGridData meta{};
  SetDefaultGlobalValues(meta);
  Real init_dt = Real(0.0);
  FILE *fp = std::fopen(path.c_str(), "r");
  REQUIRE_TRUE(fp != NULL);
  bool threw = false;
  try {
    (void)ReadParameterFile(fp, meta, &init_dt);
  } catch (const EnzoFatalException &) {
    threw = true;
  }
  std::fclose(fp);
  std::remove(path.c_str());
  return threw;
}

// #196: RadiativeTransfer / RadiativeTransferFLD compile-time guard
void TestIssue196() {
#ifndef TRANSFER
  REQUIRE_TRUE(
      ExpectReadParamFailure("ProblemType = 1\n"
                             "TopGridRank = 3\n"
                             "TopGridDimensions = 16 16 16\n"
                             "RadiativeTransfer = 1\n"));
  REQUIRE_TRUE(
      ExpectReadParamFailure("ProblemType = 1\n"
                             "TopGridRank = 3\n"
                             "TopGridDimensions = 16 16 16\n"
                             "RadiativeTransferFLD = 2\n"));
#else
  const std::string path = MakeUniqueTmpPath("ok_rt_196.enzo");
  {
    FILE *fp = std::fopen(path.c_str(), "w");
    REQUIRE_TRUE(fp != NULL);
    std::fputs(
        "ProblemType = 1\n"
        "TopGridRank = 3\n"
        "TopGridDimensions = 16 16 16\n"
        "RadiativeTransfer = 1\n",
        fp);
    std::fclose(fp);
  }
  TopGridData meta{};
  SetDefaultGlobalValues(meta);
  Real init_dt = Real(0.0);
  FILE *fp = std::fopen(path.c_str(), "r");
  REQUIRE_TRUE(fp != NULL);
  REQUIRE_TRUE(ReadParameterFile(fp, meta, &init_dt) == SUCCESS);
  REQUIRE_TRUE(RadiativeTransfer == 1);
  std::fclose(fp);
  std::remove(path.c_str());
#endif
  std::printf("  [PASS] TestIssue196\n");
}

// #123: MustRefineParticles options require CellFlaggingMethod = 8
void TestIssue123() {
  REQUIRE_TRUE(
      ExpectReadParamFailure("ProblemType = 30\n"
                             "TopGridRank = 3\n"
                             "TopGridDimensions = 16 16 16\n"
                             "CellFlaggingMethod = 2 4\n"
                             "MustRefineParticlesCreateParticles = 1\n"));
  REQUIRE_TRUE(
      ExpectReadParamFailure("ProblemType = 30\n"
                             "TopGridRank = 3\n"
                             "TopGridDimensions = 16 16 16\n"
                             "CellFlaggingMethod = 2\n"
                             "MustRefineParticlesRefineToLevel = 2\n"));

  const std::string path = MakeUniqueTmpPath("ok_mrp_123.enzo");
  {
    FILE *fp = std::fopen(path.c_str(), "w");
    REQUIRE_TRUE(fp != NULL);
    std::fputs(
        "ProblemType = 30\n"
        "TopGridRank = 3\n"
        "TopGridDimensions = 16 16 16\n"
        "CellFlaggingMethod = 2 8\n"
        "MustRefineParticlesCreateParticles = 1\n"
        "MustRefineParticlesRefineToLevel = 2\n",
        fp);
    std::fclose(fp);
  }
  TopGridData meta{};
  SetDefaultGlobalValues(meta);
  Real init_dt = Real(0.0);
  FILE *fp = std::fopen(path.c_str(), "r");
  REQUIRE_TRUE(fp != NULL);
  REQUIRE_TRUE(ReadParameterFile(fp, meta, &init_dt) == SUCCESS);
  bool has_4 = false, has_8 = false;
  for (int m = 0; m < MAX_FLAGGING_METHODS; ++m) {
    if (CellFlaggingMethod[m] == 4)
      has_4 = true;
    if (CellFlaggingMethod[m] == 8)
      has_8 = true;
  }
  REQUIRE_TRUE(has_4 && has_8);
  std::fclose(fp);
  std::remove(path.c_str());
  std::printf("  [PASS] TestIssue123\n");
}

// #182: Saved dataset validation for -i and CLI post-processors
void TestIssue182() {
  TopGridData meta{};
  SetDefaultGlobalValues(meta);
  REQUIRE_TRUE(!enzo::io::HasSavedDatasetBoundaryFile(meta));

  char empty_bc[] = "";
  meta.BoundaryConditionName = empty_bc;
  REQUIRE_TRUE(!enzo::io::HasSavedDatasetBoundaryFile(meta));

  char valid_bc[] = "DD0000/data0000.boundary";
  meta.BoundaryConditionName = valid_bc;
  REQUIRE_TRUE(enzo::io::HasSavedDatasetBoundaryFile(meta));
  meta.BoundaryConditionName = NULL;

  const char *msg = enzo::io::SavedDatasetRequiredMessage();
  REQUIRE_TRUE(msg != NULL && std::strstr(msg, "-i") != NULL &&
               std::strstr(msg, "BoundaryConditionName") != NULL);
  std::printf("  [PASS] TestIssue182\n");
}

// #154: Dual-sentinel Grackle ABI float/double write-width detector
void TestIssue154() {
  alignas(double) unsigned char p_a5[16];
  alignas(double) unsigned char p_5a[16];
  std::memset(p_a5, 0xA5, sizeof(p_a5));
  std::memset(p_5a, 0x5A, sizeof(p_5a));
  REQUIRE_TRUE(enzo::grackle::DetectProbeWriteBytes(p_a5, p_5a) == 0);

  // 4-byte float write (even if bit pattern collides with 0xA5A5A5A5!)
  const std::uint32_t adv32 = 0xA5A5A5A5u;
  std::memset(p_a5, 0xA5, sizeof(p_a5));
  std::memset(p_5a, 0x5A, sizeof(p_5a));
  std::memcpy(p_a5, &adv32, sizeof(adv32));
  std::memcpy(p_5a, &adv32, sizeof(adv32));
  REQUIRE_TRUE(enzo::grackle::DetectProbeWriteBytes(p_a5, p_5a) == 4);

  // 8-byte double write (even if high 32 bits collide with 0xA5A5A5A5!)
  const std::uint64_t adv64 = 0xA5A5A5A53F800000ULL;
  std::memset(p_a5, 0xA5, sizeof(p_a5));
  std::memset(p_5a, 0x5A, sizeof(p_5a));
  std::memcpy(p_a5, &adv64, sizeof(adv64));
  std::memcpy(p_5a, &adv64, sizeof(adv64));
  REQUIRE_TRUE(enzo::grackle::DetectProbeWriteBytes(p_a5, p_5a) == 8);
  std::printf("  [PASS] TestIssue154\n");
}

// #149: auto_show_version records Git Branch, Git Revision, and Git Status
void TestIssue149() {
  const std::string path = MakeUniqueTmpPath("ver_149.configure");
  {
    FILE *fp = std::fopen(path.c_str(), "w");
    REQUIRE_TRUE(fp != NULL);
    auto_show_version(fp);
    std::fclose(fp);
  }
  FILE *fp = std::fopen(path.c_str(), "r");
  REQUIRE_TRUE(fp != NULL);
  std::string content;
  char line[512];
  while (std::fgets(line, sizeof(line), fp) != NULL) {
    content += line;
  }
  std::fclose(fp);
  std::remove(path.c_str());

  REQUIRE_TRUE(content.find("Git Branch") != std::string::npos);
  REQUIRE_TRUE(content.find("Git Revision") != std::string::npos);
  REQUIRE_TRUE(content.find("Git Status") != std::string::npos);
  std::printf("  [PASS] TestIssue149\n");
}

// #146: Post-processing read preserves RT parameters and avoids GlobalRadiationSources leak
void TestIssue146() {
#ifdef TRANSFER
  const std::string in_path = MakeUniqueTmpPath("rt_in_146.param");
  const std::string out_path = MakeUniqueTmpPath("rt_out_146.param");
  {
    FILE *fp = std::fopen(in_path.c_str(), "w");
    REQUIRE_TRUE(fp != NULL);
    std::fputs(
        "ProblemType = 1\n"
        "TopGridRank = 3\n"
        "TopGridDimensions = 16 16 16\n"
        "RadiativeTransfer = 1\n"
        "RadiativeTransferRaysPerCell = 12.5\n"
        "RadiativeTransferPeriodicBoundary = 1\n"
        "RadiativeTransferHIIRestrictedTimestep = 1\n"
        "dtPhoton = 0.025\n",
        fp);
    std::fclose(fp);
  }

  TopGridData meta{};
  SetDefaultGlobalValues(meta);
  Real init_dt = Real(0.0);
  FILE *fp = std::fopen(in_path.c_str(), "r");
  REQUIRE_TRUE(fp != NULL);
  REQUIRE_TRUE(ReadParameterFile(fp, meta, &init_dt) == SUCCESS);
  std::rewind(fp);
  REQUIRE_TRUE(RadiativeTransferReadParameters(fp) == SUCCESS);
  RadiationSourceEntry *head1 = GlobalRadiationSources;
  REQUIRE_TRUE(head1 != NULL);

  // Idempotent second call (as in -r restart -> RadiativeTransferInitialize) reuses head1.
  std::rewind(fp);
  REQUIRE_TRUE(RadiativeTransferReadParameters(fp) == SUCCESS);
  REQUIRE_TRUE(GlobalRadiationSources == head1);
  std::fclose(fp);

  REQUIRE_TRUE(std::fabs(RadiativeTransferRaysPerCell - Real(12.5)) < Real(1e-5));
  REQUIRE_TRUE(RadiativeTransferPeriodicBoundary == 1);
  REQUIRE_TRUE(RadiativeTransferHIIRestrictedTimestep == 1);
  REQUIRE_TRUE(std::fabs(dtPhoton - FLOAT(0.025)) < FLOAT(1e-6));

  // Serialize parameter file as Group_WriteAllData does in -g / -M post-processing.
  {
    FILE *out_fp = std::fopen(out_path.c_str(), "w");
    REQUIRE_TRUE(out_fp != NULL);
    char out_name[] = "rt_out_146";
    REQUIRE_TRUE(WriteParameterFile(out_fp, meta, out_name) == SUCCESS);
    std::fclose(out_fp);
  }

  // Zero globals and re-read written parameter file to confirm preservation.
  RadiativeTransferRaysPerCell = Real(0.0);
  RadiativeTransferPeriodicBoundary = 0;
  RadiativeTransferHIIRestrictedTimestep = 0;
  dtPhoton = FLOAT(0.0);

  FILE *chk_fp = std::fopen(out_path.c_str(), "r");
  REQUIRE_TRUE(chk_fp != NULL);
  REQUIRE_TRUE(RadiativeTransferReadParameters(chk_fp) == SUCCESS);
  std::fclose(chk_fp);

  REQUIRE_TRUE(std::fabs(RadiativeTransferRaysPerCell - Real(12.5)) < Real(1e-5));
  REQUIRE_TRUE(RadiativeTransferPeriodicBoundary == 1);
  REQUIRE_TRUE(RadiativeTransferHIIRestrictedTimestep == 1);
  REQUIRE_TRUE(std::fabs(dtPhoton - FLOAT(0.025)) < FLOAT(1e-6));

  std::remove(in_path.c_str());
  std::remove(out_path.c_str());
#endif
  std::printf("  [PASS] TestIssue146\n");
}

// #136: ComputeCoolingTime with zeroed ghost zones across C++/GPU, legacy Fortran, and MS=0
void TestIssue136() {
  TopGridData meta{};
  SetDefaultGlobalValues(meta);
  MultiSpecies = 2;
  RadiativeCooling = 1;
  ComovingCoordinates = 0;
  GlobalDensityUnits = 1.67262171e-24;
  GlobalLengthUnits = 3.08567758e21;
  GlobalTimeUnits = 3.15576e13;
  RadiationFieldType = 8;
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
  REQUIRE_TRUE(InitializeRateData(FLOAT(0.0)) == SUCCESS);

  grid g;
  FLOAT left[3] = {FLOAT(0.0), FLOAT(0.0), FLOAT(0.0)};
  FLOAT right[3] = {FLOAT(1.0), FLOAT(1.0), FLOAT(1.0)};
  const int nx = 4;
  int dims[3] = {nx + 2 * NumberOfGhostZones, nx + 2 * NumberOfGhostZones,
                 nx + 2 * NumberOfGhostZones};
  g.PrepareGrid(3, dims, left, right, 0);
  g.SetProcessorNumber(MyProcessorNumber);
  g.SetTime(FLOAT(0.0));
  g.SetTimeStep(Real(1.0e-3));

  int ftypes[MAX_NUMBER_OF_BARYON_FIELDS];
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
  REQUIRE_TRUE(g.AddFields(ftypes, nf) == SUCCESS);

  const int sz = dims[0] * dims[1] * dims[2];
  // Populate ONLY active interior [GridStartIndex..GridEndIndex]; leave ghost zones at 0.0!
  for (int k = NumberOfGhostZones; k < NumberOfGhostZones + nx; ++k) {
    for (int j = NumberOfGhostZones; j < NumberOfGhostZones + nx; ++j) {
      for (int i = NumberOfGhostZones; i < NumberOfGhostZones + nx; ++i) {
        const int idx = (k * dims[1] + j) * dims[0] + i;
        g.AccessDensity()[idx] = Real(1.0);
        g.AccessTotalEnergy()[idx] = Real(10.0);
        g.AccessGasEnergy()[idx] = Real(10.0);
        g.AccessElectronDensity()[idx] = Real(0.02);
        g.AccessHIDensity()[idx] = Real(0.70);
        g.AccessHIIDensity()[idx] = Real(0.02);
        g.AccessHeIDensity()[idx] = Real(0.24);
        g.AccessHeIIDensity()[idx] = Real(1.0e-4);
        g.AccessHeIIIDensity()[idx] = Real(1.0e-6);
        g.AccessHMDensity()[idx] = Real(1.0e-6);
        g.AccessH2IDensity()[idx] = Real(0.04);
        g.AccessH2IIDensity()[idx] = Real(1.0e-6);
      }
    }
  }

  std::vector<Real> ct(static_cast<std::size_t>(sz), Real(-1.0));
  for (int mode = 0; mode < 2; ++mode) {
    enzo::cooling::SetForceLegacyFortranCooling(mode == 1);
    std::fill(ct.begin(), ct.end(), Real(-1.0));
    REQUIRE_TRUE(g.ComputeCoolingTime(ct.data()) == SUCCESS);
    for (int k = 0; k < dims[2]; ++k) {
      const bool in_k = (k >= NumberOfGhostZones && k < NumberOfGhostZones + nx);
      for (int j = 0; j < dims[1]; ++j) {
        const bool in_j = (j >= NumberOfGhostZones && j < NumberOfGhostZones + nx);
        for (int i = 0; i < dims[0]; ++i) {
          const bool in_i = (i >= NumberOfGhostZones && i < NumberOfGhostZones + nx);
          const int idx = (k * dims[1] + j) * dims[0] + i;
          REQUIRE_TRUE(std::isfinite(static_cast<double>(ct[static_cast<std::size_t>(idx)])));
          if (in_i && in_j && in_k) {
            REQUIRE_TRUE(ct[static_cast<std::size_t>(idx)] > Real(0.0));
          } else {
            REQUIRE_TRUE(ct[static_cast<std::size_t>(idx)] == Real(0.0));
          }
        }
      }
    }
  }
  enzo::cooling::SetForceLegacyFortranCooling(false);
  RadiationFieldType = 0;
  std::printf("  [PASS] TestIssue136\n");
}

// #26: PrepareDensityField with reallevel > MaximumGravityRefinementLevel & NULL SiblingStorage
void TestIssue26() {
  TopGridData meta{};
  SetDefaultGlobalValues(meta);
  SelfGravity = 1;
  MaximumRefinementLevel = 2;
  MaximumGravityRefinementLevel = 0;
  GravitationalConstant = Real(1.0);
  ComovingCoordinates = 0;
  HydroMethod = PPM_DirectEuler;
  DualEnergyFormalism = 0;
  MultiSpecies = 0;
  RadiativeCooling = 0;
  RefineBy = 2;

  meta.TopGridRank = 3;
  for (int d = 0; d < 3; ++d) {
    DomainLeftEdge[d] = FLOAT(0.0);
    DomainRightEdge[d] = FLOAT(1.0);
    meta.TopGridDims[d] = 8;
    meta.LeftFaceBoundaryCondition[d] = periodic;
    meta.RightFaceBoundaryCondition[d] = periodic;
  }
  meta.GravityBoundary = TopGridPeriodic;
  SyncDomainBoundaryConditions(meta.LeftFaceBoundaryCondition, meta.RightFaceBoundaryCondition);

  auto make_hydro_grid = [](FLOAT l[3], FLOAT r[3], int n_act) {
    grid *gp = new grid;
    int dims[3] = {n_act + 2 * NumberOfGhostZones, n_act + 2 * NumberOfGhostZones,
                   n_act + 2 * NumberOfGhostZones};
    gp->PrepareGrid(3, dims, l, r, 0);
    gp->SetProcessorNumber(ROOT_PROCESSOR);
    gp->SetGravityParameters(TopGridPeriodic);
    gp->SetTime(FLOAT(0.0));
    gp->SetTimeStep(Real(0.01));
    int ftypes[5] = {Density, TotalEnergy, Velocity1, Velocity2, Velocity3};
    REQUIRE_TRUE(gp->AddFields(ftypes, 5) == SUCCESS);
    if (MyProcessorNumber == ROOT_PROCESSOR) {
      const int sz = dims[0] * dims[1] * dims[2];
      for (int idx = 0; idx < sz; ++idx) {
        gp->AccessDensity()[idx] = Real(1.0);
        gp->AccessTotalEnergy()[idx] = Real(1.5);
      }
    }
    return gp;
  };

  FLOAT l0[3] = {FLOAT(0.0), FLOAT(0.0), FLOAT(0.0)};
  FLOAT r0[3] = {FLOAT(1.0), FLOAT(1.0), FLOAT(1.0)};
  FLOAT l1[3] = {FLOAT(0.25), FLOAT(0.25), FLOAT(0.25)};
  FLOAT r1[3] = {FLOAT(0.75), FLOAT(0.75), FLOAT(0.75)};

  HierarchyEntry top_he{};
  HierarchyEntry sub_he{};
  top_he.GridData = make_hydro_grid(l0, r0, 8);
  sub_he.GridData = make_hydro_grid(l1, r1, 8);
  sub_he.GridData->SetGravityParameters(SubGridIsolated);

  top_he.ParentGrid = NULL;
  top_he.NextGridThisLevel = NULL;
  top_he.NextGridNextLevel = &sub_he;

  sub_he.ParentGrid = &top_he;
  sub_he.NextGridThisLevel = NULL;
  sub_he.NextGridNextLevel = NULL;

  LevelHierarchyEntry *level_array[MAX_DEPTH_OF_HIERARCHY] = {};
  AddLevel(level_array, &top_he, 0);

  // Pass NULL SiblingGridListStorage with reallevel=1 > MaximumGravityRefinementLevel=0!
  REQUIRE_TRUE(PrepareDensityField(level_array, 1, &meta, FLOAT(0.0), NULL) == SUCCESS);

  for (int lvl = 0; lvl < MAX_DEPTH_OF_HIERARCHY; ++lvl) {
    while (level_array[lvl] != NULL) {
      LevelHierarchyEntry *next = level_array[lvl]->NextGridThisLevel;
      delete level_array[lvl];
      level_array[lvl] = next;
    }
  }
  delete sub_he.GridData;
  delete top_he.GridData;
  SelfGravity = 0;
  std::printf("  [PASS] TestIssue26\n");
}

// #178: Cosmological scale factors in ComputeComovingHIIdot
void TestIssue178() {
#ifdef TRANSFER
  const Real hi = Real(0.75);
  const Real hii = Real(0.01);
  const Real de = Real(0.01);
  const Real kph = Real(50.0);
  const Real kr1 = Real(2.0);
  const Real kr2 = Real(4.0);

  // 1) Pure photoionization (kr1 = kr2 = 0): HIIdot must be invariant with expansion factor a!
  const Real rate_photo_a1 =
      enzo::rt::ComputeComovingHIIdot(Real(1.0), Real(0.0), Real(0.0), hi, hii, de, kph);
  const Real rate_photo_a10 =
      enzo::rt::ComputeComovingHIIdot(Real(1.0e-3), Real(0.0), Real(0.0), hi, hii, de, kph);
  REQUIRE_TRUE(std::fabs(rate_photo_a1 - hi * kph) <= Real(1.0e-12));
  REQUIRE_TRUE(std::fabs(rate_photo_a10 - rate_photo_a1) <= Real(1.0e-12));

  // 2) Pure collisional/recombination (kph = 0): HIIdot must scale as a^-3 (NOT a^-6)!
  const Real rate_coll_a1 =
      enzo::rt::ComputeComovingHIIdot(Real(1.0), kr1, kr2, hi, hii, de, Real(0.0));
  const Real rate_coll_a10 =
      enzo::rt::ComputeComovingHIIdot(Real(1.0e-3), kr1, kr2, hi, hii, de, Real(0.0));
  REQUIRE_TRUE(std::fabs(rate_coll_a10 - Real(1.0e-3) * rate_coll_a1) <=
               Real(1.0e-9) * std::fabs(rate_coll_a1));
#endif
  std::printf("  [PASS] TestIssue178\n");
}

// #194: Periodic particle wrapping on HDF5 output without mutating live ghost-zone coordinates
void TestIssue194() {
  const Coord left = Coord(0.0);
  const Coord right = Coord(1.0);
  const Coord src[5] = {Coord(-1.0e-5), Coord(0.25), Coord(1.0), Coord(1.00025), Coord(-2.25)};

  enzo::ScratchScope scratch;
  // Non-periodic -> zero-copy pointer identity
  const Coord *no_wrap =
      enzo::io::PreparePeriodicParticlePositionsForOutput(src, 5, false, left, right, scratch);
  REQUIRE_TRUE(no_wrap == src);

  // Already in-bounds -> zero-copy pointer identity
  const Coord in_bounds[2] = {Coord(0.0), Coord(0.999)};
  const Coord *already_ok =
      enzo::io::PreparePeriodicParticlePositionsForOutput(in_bounds, 2, true, left, right, scratch);
  REQUIRE_TRUE(already_ok == in_bounds);

  // Out-of-bounds periodic -> wrapped strictly into [0.0, 1.0)
  const Coord *wrapped =
      enzo::io::PreparePeriodicParticlePositionsForOutput(src, 5, true, left, right, scratch);
  REQUIRE_TRUE(wrapped != src);
  for (int i = 0; i < 5; ++i) {
    REQUIRE_TRUE(wrapped[i] >= left && wrapped[i] < right);
  }
  REQUIRE_TRUE(std::fabs(static_cast<double>(wrapped[0] - Coord(0.99999))) < 1.0e-6);
  REQUIRE_TRUE(std::fabs(static_cast<double>(wrapped[1] - Coord(0.25))) < 1.0e-12);
  REQUIRE_TRUE(wrapped[2] == Coord(0.0));
  REQUIRE_TRUE(std::fabs(static_cast<double>(wrapped[3] - Coord(0.00025))) < 1.0e-6);
  REQUIRE_TRUE(std::fabs(static_cast<double>(wrapped[4] - Coord(0.75))) < 1.0e-6);

#ifndef ENZO_NO_HDF5
  // End-to-end HDF5 verification through RankParticleStore::write_rank_particles_hdf5
  // with axis 0 periodic and axis 1 reflecting.
  for (int d = 0; d < 3; ++d) {
    DomainLeftEdge[d] = Coord(0.0);
    DomainRightEdge[d] = Coord(1.0);
  }
  boundary_type lbc[3] = {periodic, reflecting, periodic};
  boundary_type rbc[3] = {periodic, reflecting, periodic};
  SyncDomainBoundaryConditions(lbc, rbc);
  CheckpointRestart = FALSE;
  NumberOfParticleAttributes = 0;
  ParticleTypeInFile = TRUE;
  OutputParticleTypeGrouping = FALSE;

  grid g;
  int dims[3] = {10, 10, 10};
  g.PrepareGrid(3, dims, DomainLeftEdge, DomainRightEdge, 0);
  g.SetProcessorNumber(MyProcessorNumber);
  g.AllocateNewParticles(3);
  g.SetNumberOfParticles(3);
  const Coord raw_x[3] = {Coord(-1.0e-4), Coord(1.0), Coord(1.0005)};
  const Coord raw_y[3] = {Coord(-1.0e-4), Coord(0.5), Coord(1.0005)};
  for (int i = 0; i < 3; ++i) {
    g.GetParticlePositionHost(0)[i] = raw_x[i];
    g.GetParticlePositionHost(1)[i] = raw_y[i];
    g.GetParticlePositionHost(2)[i] = Coord(0.5);
    g.GetParticleVelocityHost(0)[i] = Real(0.0);
    g.GetParticleVelocityHost(1)[i] = Real(0.0);
    g.GetParticleVelocityHost(2)[i] = Real(0.0);
    g.GetParticleMassHost()[i] = Real(1.0);
    g.GetParticleNumberHost()[i] = static_cast<PINT>(i + 1);
    g.GetParticleTypeHost()[i] = PARTICLE_TYPE_DARK_MATTER;
  }

  HierarchyEntry top_he{};
  top_he.GridData = &g;
  auto &store = enzo::particles::RankParticleStore::instance();

  const std::string h5_path = MakeUniqueTmpPath("part_194.h5");
  const hid_t fid = H5Fcreate(h5_path.c_str(), H5F_ACC_TRUNC, H5P_DEFAULT, H5P_DEFAULT);
  REQUIRE_TRUE(fid >= 0);
  REQUIRE_TRUE(store.write_rank_particles_hdf5(static_cast<std::int64_t>(fid), &top_he) == SUCCESS);
  H5Fclose(fid);

  // Live in-memory ghost-zone coordinates must NOT have been mutated!
  REQUIRE_TRUE(g.GetParticlePositionHost(0)[0] == raw_x[0]);
  REQUIRE_TRUE(g.GetParticlePositionHost(0)[1] == raw_x[1]);
  REQUIRE_TRUE(g.GetParticlePositionHost(0)[2] == raw_x[2]);

  // Read back HDF5 datasets and verify periodic axis 0 wrapped, reflecting axis 1 preserved.
  const hid_t rfid = H5Fopen(h5_path.c_str(), H5F_ACC_RDONLY, H5P_DEFAULT);
  REQUIRE_TRUE(rfid >= 0);
  Coord disk_x[3] = {}, disk_y[3] = {};
  const hid_t dx = H5Dopen2(rfid, "/RankParticles/particle_position_x", H5P_DEFAULT);
  const hid_t dy = H5Dopen2(rfid, "/RankParticles/particle_position_y", H5P_DEFAULT);
  REQUIRE_TRUE(dx >= 0 && dy >= 0);
  REQUIRE_TRUE(H5Dread(dx, enzo::hdf5_mem_type<Coord>(), H5S_ALL, H5S_ALL, H5P_DEFAULT, disk_x) >=
               0);
  REQUIRE_TRUE(H5Dread(dy, enzo::hdf5_mem_type<Coord>(), H5S_ALL, H5S_ALL, H5P_DEFAULT, disk_y) >=
               0);
  H5Dclose(dx);
  H5Dclose(dy);
  H5Fclose(rfid);
  std::remove(h5_path.c_str());

  for (int i = 0; i < 3; ++i) {
    REQUIRE_TRUE(disk_x[i] >= Coord(0.0) && disk_x[i] < Coord(1.0));
    REQUIRE_TRUE(disk_y[i] == raw_y[i]);
  }
#endif
  std::printf("  [PASS] TestIssue194\n");
}

// #228: Pure-hydro DualEnergyFormalism incremental cooling TotalEnergy update
void TestIssue228() {
  const Real te_old = Real(5002.5);  // Distinct from ge_old (1.0) + E_kin (5000.0) = 5001.0
  const Real ge_old = Real(1.0);

  // Zero net cooling must NOT overwrite TotalEnergy to ge_old + E_kin.
  REQUIRE_TRUE(enzo::eos::apply_dual_energy_cooling_delta(te_old, ge_old, ge_old) == te_old);

  // Non-zero cooling shifts TotalEnergy by exact Delta(GasEnergy).
  const Real ge_new = Real(0.6);
  const Real te_new = enzo::eos::apply_dual_energy_cooling_delta(te_old, ge_old, ge_new);
  REQUIRE_TRUE(std::fabs(te_new - Real(5002.1)) <= Real(1.0e-5));
  std::printf("  [PASS] TestIssue228\n");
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

  std::printf("Running test_upstream_issue_fixes...\n");
  TestIssue196();
  TestIssue123();
  TestIssue182();
  TestIssue154();
  TestIssue149();
  TestIssue146();
  TestIssue136();
  TestIssue26();
  TestIssue178();
  TestIssue194();
  TestIssue228();
  std::printf("ALL test_upstream_issue_fixes PASSED!\n");

#ifdef USE_MPI
  MPI_Finalize();
#endif
  return 0;
}
