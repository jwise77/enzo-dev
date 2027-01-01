#ifdef USE_MPI
#include "mpi.h"
#endif

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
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

#include "ActiveParticle.h"
#include "ActiveParticle_SmartStar.h"
#include "EnzoTestHelpers.h"
#include "NuclearCutoutTrigger.h"
#include "phys_constants.h"

void my_exit(int status) {
  std::exit(status);
}

int SetDefaultGlobalValues(TopGridData &MetaData);
int ReadParameterFile(FILE *fptr, TopGridData &MetaData, Real *Initialdt);
int WriteParameterFile(FILE *fptr, TopGridData &MetaData, char *name = NULL);
int GetUnits(Real *DensityUnits, Real *LengthUnits, Real *TemperatureUnits, Real *TimeUnits,
             Real *VelocityUnits, FLOAT Time);

namespace {

int EnsureSmartStarEnabled() {
  auto &types = get_active_particle_types();
  const auto it = types.find("SmartStar");
  if (it == types.end() || it->second == nullptr) {
    char name[] = "SmartStar";
    EnableActiveParticleType(name);
  }
  return get_active_particle_types().at("SmartStar")->GetEnabledParticleID();
}

void InitUniformGrid(grid *g, int owner_rank, TopGridData &meta) {
  int dims[3] = {10, 10, 10};  // 4 active + 3 ghosts each side
  FLOAT left[3] = {0.0, 0.0, 0.0};
  FLOAT right[3] = {1.0, 1.0, 1.0};
  if (owner_rank == 0) {
    right[0] = 0.5;
  } else {
    left[0] = 0.5;
  }
  if (NumberOfProcessors == 1) {
    left[0] = 0.0;
    right[0] = 1.0;
  }
  dims[0] = 10;
  g->PrepareGrid(3, dims, left, right, 0);
  g->SetProcessorNumber(owner_rank);
  g->SetTime(meta.Time);
  g->SetTimeStep(Real(1.0e-3));
  if (owner_rank == MyProcessorNumber) {
    const int fields[6] = {Density, TotalEnergy, InternalEnergy, Velocity1, Velocity2, Velocity3};
    int nbf = 6;
    g->SetNumberOfBaryonFields(nbf);
    g->SetFieldTypes(6, fields);
    g->AllocateGrids();
    const int sz = g->GetGridSize();
    for (int i = 0; i < sz; ++i) {
      g->AccessBaryonField(0)[i] = Real(1.0);
      g->AccessBaryonField(1)[i] = Real(1.5);
      g->AccessBaryonField(2)[i] = Real(1.0);
      g->AccessBaryonField(3)[i] = Real(0.2);
      g->AccessBaryonField(4)[i] = Real(-0.1);
      g->AccessBaryonField(5)[i] = Real(0.05);
    }
  }
}

struct SmartStarTestAccessor : public ActiveParticleType_SmartStar {
  static void SetProtected(ActiveParticleType_SmartStar *ss, int ss_id, Real btime) {
    auto *acc = static_cast<SmartStarTestAccessor *>(ss);
    acc->type = ss_id;
    acc->BirthTime = btime;
  }
};

ActiveParticleType_SmartStar *MakeSmartStar(grid *g, int ss_id, PINT pid, int pclass,
                                            const FLOAT pos[3], double m_msun, double mdot_msun_yr,
                                            double m_sph_msun, double r_acc_pc, double mass_units,
                                            double time_units, double len_units) {
  auto *ss = new ActiveParticleType_SmartStar();
  SmartStarTestAccessor::SetProtected(ss, ss_id, Real(0.0));
  ss->SetID(pid);
  ss->AssignCurrentGrid(g);
  ss->SetPosition(const_cast<FLOAT *>(pos));
  Real vel[3] = {Real(0.0), Real(0.0), Real(0.0)};
  ss->SetVelocity(vel);
  ss->ParticleClass = pclass;
  const double dx = static_cast<double>(g->GetCellWidth(0, 0));
  const double mconv_g = dx * dx * dx * mass_units;
  ss->AddMass(m_msun * SolarMass / mconv_g);
  const double mdot_code = (mdot_msun_yr * SolarMass / yr_s) * time_units / mass_units;
  ss->PushAccretionSample(static_cast<Real>(mdot_code), Real(0.0));
  ss->AccretionRadius = static_cast<FLOAT>(r_acc_pc * pc_cm / len_units);
  ss->mass_in_accretion_sphere = static_cast<Real>(m_sph_msun * SolarMass / mconv_g);
  ss->eta_disk = Real(0.1);
  return ss;
}

void TestParameterRoundTrip() {
  TopGridData meta{};
  SetDefaultGlobalValues(meta);
  meta.TopGridRank = 3;
  meta.TopGridDims[0] = 8;
  meta.TopGridDims[1] = 8;
  meta.TopGridDims[2] = 8;
  meta.ResubmitCommand = NULL;
  meta.SimulationUUID = NULL;
#ifdef NEW_PROBLEM_TYPES
  ProblemTypeName = NULL;
#endif
  ParticleSplitterMustRefineIDFile = NULL;
  ENZO_TEST_REQUIRE(NuclearCutoutTrigger == 0);
  ENZO_TEST_REQUIRE(std::abs(static_cast<double>(NuclearCutoutRadiusPc) - 32.0) < 1.0e-12);

  NuclearCutoutTrigger = 1;
  NuclearCutoutSMSMassMsun = Real(2500.0);
  NuclearCutoutMdotMsunYr = Real(0.08);
  NuclearCutoutNSCSigmaMsunPc2 = Real(5.0e5);
  NuclearCutoutLbolErgS = 2.0e43;
  NuclearCutoutColumnNHCm2 = Real(4.0e23);
  NuclearCutoutMinIntervalMyr = Real(1.25);
  NuclearCutoutRadiusPc = Real(48.0);
  NuclearCutoutManifestFilename = const_cast<char *>("custom_cutout.jsonl");

  const std::string ppath = "/tmp/test_cutout_params.enzo";
  if (MyProcessorNumber == ROOT_PROCESSOR) {
    FILE *fp = std::fopen(ppath.c_str(), "w");
    ENZO_TEST_REQUIRE(fp != nullptr);
    ENZO_TEST_REQUIRE(WriteParameterFile(fp, meta) == SUCCESS);
    std::fclose(fp);
  }
#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    MPI_Barrier(MPI_COMM_WORLD);
  }
#endif
  SetDefaultGlobalValues(meta);
  FILE *rfp = std::fopen(ppath.c_str(), "r");
  ENZO_TEST_REQUIRE(rfp != nullptr);
  Real init_dt = Real(0.0);
  ENZO_TEST_REQUIRE(ReadParameterFile(rfp, meta, &init_dt) == SUCCESS);
  std::fclose(rfp);
  ENZO_TEST_REQUIRE(NuclearCutoutTrigger == 1);
  ENZO_TEST_REQUIRE(std::abs(static_cast<double>(NuclearCutoutSMSMassMsun) - 2500.0) < 1.0e-4);
  ENZO_TEST_REQUIRE(std::abs(static_cast<double>(NuclearCutoutMdotMsunYr) - 0.08) < 1.0e-6);
  ENZO_TEST_REQUIRE(std::abs(static_cast<double>(NuclearCutoutNSCSigmaMsunPc2) - 5.0e5) < 1.0);
  ENZO_TEST_REQUIRE(std::abs(NuclearCutoutLbolErgS - 2.0e43) < 1.0e38);
  ENZO_TEST_REQUIRE(std::abs(static_cast<double>(NuclearCutoutColumnNHCm2) - 4.0e23) < 1.0e18);
  ENZO_TEST_REQUIRE(std::abs(static_cast<double>(NuclearCutoutMinIntervalMyr) - 1.25) < 1.0e-6);
  ENZO_TEST_REQUIRE(std::abs(static_cast<double>(NuclearCutoutRadiusPc) - 48.0) < 1.0e-4);
  ENZO_TEST_REQUIRE(std::strcmp(NuclearCutoutManifestFilename, "custom_cutout.jsonl") == 0);
  if (MyProcessorNumber == ROOT_PROCESSOR) {
    std::remove(ppath.c_str());
  }
}

void TestAllFourTriggersAndCooldown() {
  TopGridData meta{};
  SetDefaultGlobalValues(meta);
  meta.TopGridRank = 3;
  meta.TopGridDims[0] = 4;
  meta.TopGridDims[1] = 4;
  meta.TopGridDims[2] = 4;
  meta.Time = Real(1.0);
  meta.CycleNumber = 7;
  meta.DataDumpName = const_cast<char *>("DD");
  meta.WroteData = TRUE;  // skip Group_WriteAllData in unit test
  ComovingCoordinates = FALSE;
  GlobalLengthUnits = static_cast<Real>(100.0 * pc_cm);
  GlobalDensityUnits = Real(1.67262192369e-20);
  GlobalTimeUnits = Real(3.08567758149e12);
  NuclearCutoutTrigger = 1;
  NuclearCutoutRadiusPc = Real(32.0);
  NuclearCutoutMinIntervalMyr = Real(0.5);
  NuclearCutoutManifestFilename = const_cast<char *>("/tmp/test_cutout_manifest.jsonl");
  if (MyProcessorNumber == ROOT_PROCESSOR) {
    std::remove(NuclearCutoutManifestFilename);
  }
  const int ss_id = EnsureSmartStarEnabled();

  Real du = 1, lu = 1, tu = 1, tiu = 1, vu = 1;
  ENZO_TEST_REQUIRE(GetUnits(&du, &lu, &tu, &tiu, &vu, meta.Time) == SUCCESS);
  const double mass_units = static_cast<double>(du) * static_cast<double>(lu) *
                            static_cast<double>(lu) * static_cast<double>(lu);

  LevelHierarchyEntry e0{};
  LevelHierarchyEntry e1{};
  grid g0, g1;
  InitUniformGrid(&g0, 0, meta);
  e0.GridData = &g0;
  e0.NextGridThisLevel = (NumberOfProcessors > 1) ? &e1 : nullptr;
  if (NumberOfProcessors > 1) {
    InitUniformGrid(&g1, 1, meta);
    e1.GridData = &g1;
    e1.NextGridThisLevel = nullptr;
  }
  LevelHierarchyEntry *levels[MAX_DEPTH_OF_HIERARCHY] = {};
  levels[0] = &e0;

  grid *my_g = (MyProcessorNumber == 0 || NumberOfProcessors == 1) ? &g0 : &g1;
  const FLOAT p_pos[3] = {0.25, 0.5, 0.5};

  // Trigger 1: SMS mass + accretion rate.
  enzo::handoff::ResetNuclearCutoutTriggerState();
  if (MyProcessorNumber == 0) {
    my_g->ReturnActiveParticles().insert(*MakeSmartStar(
        my_g, ss_id, 101, SMS, p_pos, 1500.0, 0.06, 0.0, 1.0, mass_units,
        static_cast<double>(tiu), static_cast<double>(lu)));
    my_g->SetNumberOfActiveParticles(1);
  }
  auto d1 = enzo::handoff::EvaluateNuclearCutoutTriggers(levels, meta);
  ENZO_TEST_REQUIRE(d1.triggered);
  ENZO_TEST_REQUIRE(d1.priority == 1);
  ENZO_TEST_REQUIRE(std::strcmp(d1.reason, "sms_accretion") == 0);
  ENZO_TEST_REQUIRE(d1.target_id == 101);
  ENZO_TEST_REQUIRE(std::abs(d1.bulk_vel_cgs[0] - 0.2 * static_cast<double>(vu)) <
                    1.0e-6 * static_cast<double>(vu));

  // Manifest emission + cooldown gating.
  ENZO_TEST_REQUIRE(enzo::handoff::MaybeTriggerNuclearCutoutDump(nullptr, levels, meta, nullptr,
#ifdef TRANSFER
                                                                  nullptr,
#endif
                                                                  0) == SUCCESS);
  if (MyProcessorNumber == ROOT_PROCESSOR) {
    std::ifstream ifs(NuclearCutoutManifestFilename);
    std::string line;
    int nlines = 0;
    while (std::getline(ifs, line)) {
      ++nlines;
      ENZO_TEST_REQUIRE(line.find("\"sms_accretion\"") != std::string::npos);
      ENZO_TEST_REQUIRE(line.find("\"target_id\":101") != std::string::npos);
    }
    ENZO_TEST_REQUIRE(nlines == 1);
  }
  // Second call inside cooldown must not append another line.
  ENZO_TEST_REQUIRE(enzo::handoff::MaybeTriggerNuclearCutoutDump(nullptr, levels, meta, nullptr,
#ifdef TRANSFER
                                                                  nullptr,
#endif
                                                                  0) == SUCCESS);
  if (MyProcessorNumber == ROOT_PROCESSOR) {
    std::ifstream ifs(NuclearCutoutManifestFilename);
    std::string line;
    int nlines = 0;
    while (std::getline(ifs, line)) {
      ++nlines;
    }
    ENZO_TEST_REQUIRE(nlines == 1);
    std::remove(NuclearCutoutManifestFilename);
  }

  // Trigger 4: Obscured active BH inflow column density N_H.
  if (MyProcessorNumber == 0) {
    my_g->ReturnActiveParticles().clear();
    my_g->SetNumberOfActiveParticles(0);
    my_g->ReturnActiveParticles().insert(*MakeSmartStar(
        my_g, ss_id, 202, BH, p_pos, 1.0e4, 1.0e-5, 2.0e6, 2.0, mass_units,
        static_cast<double>(tiu), static_cast<double>(lu)));
    my_g->SetNumberOfActiveParticles(1);
  }
  NuclearCutoutLbolErgS = 1.0e50;  // isolate trigger 4
  auto d4 = enzo::handoff::EvaluateNuclearCutoutTriggers(levels, meta);
  ENZO_TEST_REQUIRE(d4.triggered);
  ENZO_TEST_REQUIRE(d4.priority == 4);
  ENZO_TEST_REQUIRE(std::strcmp(d4.reason, "bh_obscured_inflow") == 0);
  ENZO_TEST_REQUIRE(d4.target_id == 202);

  // Trigger 3: Bolometric accretion luminosity.
  NuclearCutoutLbolErgS = 1.0e41;
  if (MyProcessorNumber == 0) {
    my_g->ReturnActiveParticles().clear();
    my_g->SetNumberOfActiveParticles(0);
    my_g->ReturnActiveParticles().insert(*MakeSmartStar(
        my_g, ss_id, 303, BH, p_pos, 1.0e5, 0.01, 0.0, 2.0, mass_units,
        static_cast<double>(tiu), static_cast<double>(lu)));
    my_g->SetNumberOfActiveParticles(1);
  }
  auto d3 = enzo::handoff::EvaluateNuclearCutoutTriggers(levels, meta);
  ENZO_TEST_REQUIRE(d3.triggered);
  ENZO_TEST_REQUIRE(d3.priority == 3);
  ENZO_TEST_REQUIRE(std::strcmp(d3.reason, "bolometric_luminosity") == 0);
  ENZO_TEST_REQUIRE(d3.target_id == 303);

  // Trigger 2: NSC stellar surface density within 10 pc (via massive Pop II cluster).
  NuclearCutoutLbolErgS = 1.0e50;
  if (MyProcessorNumber == 0) {
    my_g->ReturnActiveParticles().clear();
    my_g->SetNumberOfActiveParticles(0);
    my_g->ReturnActiveParticles().insert(*MakeSmartStar(
        my_g, ss_id, 404, POPII, p_pos, 1.5e8, 0.0, 0.0, 2.0, mass_units,
        static_cast<double>(tiu), static_cast<double>(lu)));
    my_g->SetNumberOfActiveParticles(1);
  }
  auto d2 = enzo::handoff::EvaluateNuclearCutoutTriggers(levels, meta);
  ENZO_TEST_REQUIRE(d2.triggered);
  ENZO_TEST_REQUIRE(d2.priority == 2);
  ENZO_TEST_REQUIRE(std::strcmp(d2.reason, "nsc_surface_density") == 0);
  ENZO_TEST_REQUIRE(d2.target_id == 404);

  if (MyProcessorNumber == 0) {
    my_g->ReturnActiveParticles().clear();
    my_g->SetNumberOfActiveParticles(0);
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

  TestParameterRoundTrip();
  // Also test invalid parameter check via direct state? Verified in ReadParameterFile.
  if (MyProcessorNumber == ROOT_PROCESSOR) {
    std::remove(NuclearCutoutManifestFilename);
  }
  TestAllFourTriggersAndCooldown();

#ifdef USE_MPI
  MPI_Finalize();
#endif
  return 0;
}
