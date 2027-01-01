#ifdef USE_MPI
#include "mpi.h"
#endif

#include <unistd.h>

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

extern char LastFileNameWritten[MAX_LINE_LENGTH];

void my_exit(int status) {
  std::exit(status);
}

int SetDefaultGlobalValues(TopGridData &MetaData);
int ReadParameterFile(FILE *fptr, TopGridData &MetaData, Real *Initialdt);
int WriteParameterFile(FILE *fptr, TopGridData &MetaData, char *name = NULL);
int GetUnits(Real *DensityUnits, Real *LengthUnits, Real *TemperatureUnits, Real *TimeUnits,
             Real *VelocityUnits, FLOAT Time);

namespace {

void SyncMpiBarrier() {
#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    MPI_Barrier(MPI_COMM_WORLD);
  }
#endif
}

long long BroadcastRootPid() {
  long long root_pid = static_cast<long long>(::getpid());
#ifdef USE_MPI
  if (NumberOfProcessors > 1) {
    MPI_Bcast(&root_pid, 1, MPI_LONG_LONG, ROOT_PROCESSOR, MPI_COMM_WORLD);
  }
#endif
  return root_pid;
}

int EnsureSmartStarEnabled() {
  auto &types = get_active_particle_types();
  const auto it = types.find("SmartStar");
  if (it == types.end() || it->second == nullptr) {
    char name[] = "SmartStar";
    EnableActiveParticleType(name);
  }
  ActiveParticleType_info *info = get_active_particle_types().at("SmartStar");
  const int id = info->GetEnabledParticleID();
  if (EnabledActiveParticlesCount <= id) {
    EnabledActiveParticles[id] = info;
    EnabledActiveParticlesCount = id + 1;
  }
  return id;
}

void InitBoxGrid(grid *g, int owner_rank, TopGridData &meta, const FLOAT left[3],
                 const FLOAT right[3], Real rho_val, Real vx_val, Real vy_val, Real vz_val) {
  int dims[3] = {10, 10, 10};  // 4 active + 3 ghosts each side
  g->PrepareGrid(3, dims, const_cast<FLOAT *>(left), const_cast<FLOAT *>(right), 0);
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
      g->AccessBaryonField(0)[i] = rho_val;
      g->AccessBaryonField(1)[i] = Real(1.5);
      g->AccessBaryonField(2)[i] = Real(1.0);
      g->AccessBaryonField(3)[i] = vx_val;
      g->AccessBaryonField(4)[i] = vy_val;
      g->AccessBaryonField(5)[i] = vz_val;
    }
  }
}

void InitUniformGrid(grid *g, int owner_rank, TopGridData &meta) {
  FLOAT left[3] = {0.0, 0.0, 0.0};
  FLOAT right[3] = {1.0, 1.0, 1.0};
  if (NumberOfProcessors > 1) {
    if (owner_rank == 0) {
      right[0] = 0.5;
    } else {
      left[0] = 0.5;
    }
  }
  InitBoxGrid(g, owner_rank, meta, left, right, Real(1.0), Real(0.2), Real(-0.1), Real(0.05));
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
                                            double time_units, double len_units,
                                            const Real *vel_override = nullptr) {
  auto *ss = new ActiveParticleType_SmartStar();
  SmartStarTestAccessor::SetProtected(ss, ss_id, Real(0.0));
  ss->SetID(pid);
  ss->AssignCurrentGrid(g);
  ss->SetPosition(const_cast<FLOAT *>(pos));
  Real vel[3] = {Real(0.0), Real(0.0), Real(0.0)};
  if (vel_override != nullptr) {
    vel[0] = vel_override[0];
    vel[1] = vel_override[1];
    vel[2] = vel_override[2];
  }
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

void SetupCommonMetaAndUnits(TopGridData &meta, double &mass_units, double &len_units,
                             double &time_units, double &vel_units) {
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
  for (int d = 0; d < MAX_DIMENSION; ++d) {
    DomainLeftEdge[d] = FLOAT(0.0);
    DomainRightEdge[d] = FLOAT(1.0);
    DomainLeftBoundaryCondition[d] = periodic;
    DomainRightBoundaryCondition[d] = periodic;
    meta.LeftFaceBoundaryCondition[d] = periodic;
    meta.RightFaceBoundaryCondition[d] = periodic;
  }
  Real du = 1, lu = 1, tu = 1, tiu = 1, vu = 1;
  ENZO_TEST_REQUIRE(GetUnits(&du, &lu, &tu, &tiu, &vu, meta.Time) == SUCCESS);
  len_units = static_cast<double>(lu);
  time_units = static_cast<double>(tiu);
  vel_units = static_cast<double>(vu);
  mass_units = static_cast<double>(du) * len_units * len_units * len_units;
}

void TestParameterRoundTrip(long long root_pid) {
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
  auto &cfg = enzo::handoff::GlobalNuclearCutoutConfig();
  ENZO_TEST_REQUIRE(cfg.trigger == 0);
  ENZO_TEST_REQUIRE(std::abs(cfg.radius_pc - 32.0) < 1.0e-12);

  cfg.trigger = 1;
  cfg.sms_mass_msun = 2500.0;
  cfg.mdot_msun_yr = 0.08;
  cfg.nsc_sigma_msun_pc2 = 5.0e5;
  cfg.lbol_erg_s = 2.0e43;
  cfg.column_nh_cm2 = 1.0e50;  // Verifies double storage survives FP32 builds (> FLT_MAX).
  cfg.min_interval_myr = 1.25;
  cfg.radius_pc = 48.0;
  cfg.manifest_filename = "custom_cutout.jsonl";

  const std::string ppath = "/tmp/test_cutout_params_" + std::to_string(root_pid) + ".enzo";
  if (MyProcessorNumber == ROOT_PROCESSOR) {
    FILE *fp = std::fopen(ppath.c_str(), "w");
    ENZO_TEST_REQUIRE(fp != nullptr);
    ENZO_TEST_REQUIRE(WriteParameterFile(fp, meta) == SUCCESS);
    std::fclose(fp);
  }
  SyncMpiBarrier();
  SetDefaultGlobalValues(meta);
  FILE *rfp = std::fopen(ppath.c_str(), "r");
  ENZO_TEST_REQUIRE(rfp != nullptr);
  Real init_dt = Real(0.0);
  ENZO_TEST_REQUIRE(ReadParameterFile(rfp, meta, &init_dt) == SUCCESS);
  std::fclose(rfp);
  SyncMpiBarrier();
  ENZO_TEST_REQUIRE(cfg.trigger == 1);
  ENZO_TEST_REQUIRE(std::abs(cfg.sms_mass_msun - 2500.0) < 1.0e-4);
  ENZO_TEST_REQUIRE(std::abs(cfg.mdot_msun_yr - 0.08) < 1.0e-6);
  ENZO_TEST_REQUIRE(std::abs(cfg.nsc_sigma_msun_pc2 - 5.0e5) < 1.0);
  ENZO_TEST_REQUIRE(std::abs(cfg.lbol_erg_s - 2.0e43) < 1.0e38);
  ENZO_TEST_REQUIRE(std::abs(cfg.column_nh_cm2 - 1.0e50) < 1.0e44);
  ENZO_TEST_REQUIRE(std::abs(cfg.min_interval_myr - 1.25) < 1.0e-6);
  ENZO_TEST_REQUIRE(std::abs(cfg.radius_pc - 48.0) < 1.0e-4);
  ENZO_TEST_REQUIRE(cfg.manifest_filename == "custom_cutout.jsonl");
  if (MyProcessorNumber == ROOT_PROCESSOR) {
    std::remove(ppath.c_str());
  }
  SyncMpiBarrier();
}

void TestAllFourTriggersAndCooldown(long long root_pid) {
  TopGridData meta{};
  double mass_units = 0.0, len_units = 0.0, time_units = 0.0, vel_units = 0.0;
  SetupCommonMetaAndUnits(meta, mass_units, len_units, time_units, vel_units);
  const std::string mpath = "/tmp/test_cutout_manifest_" + std::to_string(root_pid) + ".jsonl";
  auto &cfg = enzo::handoff::GlobalNuclearCutoutConfig();
  cfg.trigger = 1;
  cfg.radius_pc = 32.0;
  cfg.min_interval_myr = 0.5;
  cfg.manifest_filename = mpath;
  LastFileNameWritten[0] = '\0';
  if (MyProcessorNumber == ROOT_PROCESSOR) {
    std::remove(mpath.c_str());
  }
  SyncMpiBarrier();
  const int ss_id = EnsureSmartStarEnabled();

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

  // TopGridRank < 3 early guard (C2 / Rule 23).
  meta.TopGridRank = 2;
  auto d_rank2 = enzo::handoff::EvaluateNuclearCutoutTriggers(levels, meta);
  ENZO_TEST_REQUIRE(!d_rank2.triggered);
  meta.TopGridRank = 3;

  // Trigger 1: SMS mass + accretion rate.
  enzo::handoff::ResetNuclearCutoutTriggerState();
  if (MyProcessorNumber == 0) {
    my_g->ReturnActiveParticles().insert(*MakeSmartStar(
        my_g, ss_id, 101, SMS, p_pos, 1500.0, 0.06, 0.0, 1.0, mass_units, time_units, len_units));
    my_g->SetNumberOfActiveParticles(1);
  }
  auto d1 = enzo::handoff::EvaluateNuclearCutoutTriggers(levels, meta);
  ENZO_TEST_REQUIRE(d1.triggered);
  ENZO_TEST_REQUIRE(d1.priority == 1);
  ENZO_TEST_REQUIRE(std::strcmp(d1.reason, "sms_accretion") == 0);
  ENZO_TEST_REQUIRE(d1.target_id == 101);
  // ActiveParticle (v=0, m=1500 Msun) is included in COM velocity, reducing vx below 0.2*vel_units.
  ENZO_TEST_REQUIRE(d1.bulk_vel_cgs[0] > 0.0);
  ENZO_TEST_REQUIRE(d1.bulk_vel_cgs[0] < 0.2 * vel_units);

  // Verify LastFileNameWritten is recorded in manifest (C2: RD/TimeDump fidelity).
  std::strcpy(LastFileNameWritten, "RD0002/RedshiftOutput0002");
  ENZO_TEST_REQUIRE(enzo::handoff::MaybeTriggerNuclearCutoutDump(nullptr, levels, meta, nullptr,
#ifdef TRANSFER
                                                                 nullptr,
#endif
                                                                 0) == SUCCESS);
  SyncMpiBarrier();
  if (MyProcessorNumber == ROOT_PROCESSOR) {
    std::ifstream ifs(mpath);
    std::string line;
    int nlines = 0;
    while (std::getline(ifs, line)) {
      ++nlines;
      ENZO_TEST_REQUIRE(line.find("\"RD0002/RedshiftOutput0002\"") != std::string::npos);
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
  // Simulate checkpoint restart: ResetNuclearCutoutTriggerState seeds cooldown from manifest (I3).
  enzo::handoff::ResetNuclearCutoutTriggerState();
  ENZO_TEST_REQUIRE(enzo::handoff::MaybeTriggerNuclearCutoutDump(nullptr, levels, meta, nullptr,
#ifdef TRANSFER
                                                                 nullptr,
#endif
                                                                 0) == SUCCESS);
  SyncMpiBarrier();
  if (MyProcessorNumber == ROOT_PROCESSOR) {
    std::ifstream ifs(mpath);
    std::string line;
    int nlines = 0;
    while (std::getline(ifs, line)) {
      ++nlines;
    }
    ENZO_TEST_REQUIRE(nlines == 1);
  }

  // Advance time past cooldown (0.5 Myr) and confirm another manifest line is appended.
  meta.Time = static_cast<FLOAT>(meta.Time + 0.6 * Myr_s / time_units);
  std::strcpy(LastFileNameWritten, "DD0003/data0003");
  ENZO_TEST_REQUIRE(enzo::handoff::MaybeTriggerNuclearCutoutDump(nullptr, levels, meta, nullptr,
#ifdef TRANSFER
                                                                 nullptr,
#endif
                                                                 0) == SUCCESS);
  SyncMpiBarrier();
  if (MyProcessorNumber == ROOT_PROCESSOR) {
    std::ifstream ifs(mpath);
    std::string line;
    int nlines = 0;
    while (std::getline(ifs, line)) {
      ++nlines;
    }
    ENZO_TEST_REQUIRE(nlines == 2);
    std::remove(mpath.c_str());
  }
  SyncMpiBarrier();
  LastFileNameWritten[0] = '\0';
  meta.Time = Real(1.0);

  // C1 regression: calling DetermineSEDParameters sets class-static LuminosityPerSolarMass
  // in [photons/s/Msun] (~1e47..1e48). A low-mass Pop II cluster must NOT falsely trigger Lbol.
  SmartStarStellarRadiativeFeedback = TRUE;
  SmartStarBHRadiativeFeedback = TRUE;
  if (MyProcessorNumber == 0) {
    my_g->ReturnActiveParticles().clear();
    my_g->SetNumberOfActiveParticles(0);
    auto *pop2 = MakeSmartStar(my_g, ss_id, 150, POPII, p_pos, 100.0, 0.0, 0.0, 1.0, mass_units,
                               time_units, len_units);
    ENZO_TEST_REQUIRE(pop2->DetermineSEDParameters(meta.Time, my_g->GetCellWidth(0, 0)) == SUCCESS);
    ENZO_TEST_REQUIRE(ActiveParticleType_SmartStar::LuminosityPerSolarMass > 1.0e40);
    my_g->ReturnActiveParticles().insert(*pop2);
    my_g->SetNumberOfActiveParticles(1);
  }
  cfg.lbol_erg_s = 1.0e43;
  auto d_no_false_lbol = enzo::handoff::EvaluateNuclearCutoutTriggers(levels, meta);
  ENZO_TEST_REQUIRE(!d_no_false_lbol.triggered);

  // Trigger 4: Obscured active BH inflow column density N_H (placed on Rank 1 when MPI-2).
  if (MyProcessorNumber == 0) {
    my_g->ReturnActiveParticles().clear();
    my_g->SetNumberOfActiveParticles(0);
  }
  const int bh_owner = (NumberOfProcessors > 1) ? 1 : 0;
  const FLOAT bh_pos[3] = {(NumberOfProcessors > 1) ? FLOAT(0.75) : FLOAT(0.25), FLOAT(0.5),
                           FLOAT(0.5)};
  if (MyProcessorNumber == bh_owner) {
    my_g->ReturnActiveParticles().insert(*MakeSmartStar(my_g, ss_id, 202, BH, bh_pos, 1.0e4, 1.0e-5,
                                                        2.0e6, 2.0, mass_units, time_units,
                                                        len_units));
    my_g->SetNumberOfActiveParticles(1);
  }
  cfg.lbol_erg_s = 1.0e50;  // isolate trigger 4
  auto d4 = enzo::handoff::EvaluateNuclearCutoutTriggers(levels, meta);
  ENZO_TEST_REQUIRE(d4.triggered);
  ENZO_TEST_REQUIRE(d4.priority == 4);
  ENZO_TEST_REQUIRE(std::strcmp(d4.reason, "bh_obscured_inflow") == 0);
  ENZO_TEST_REQUIRE(d4.target_id == 202);

  // Trigger 3: Sub-Eddington BH bolometric luminosity (verifies continuous eta scaling, C1).
  cfg.lbol_erg_s = 1.0e41;
  if (MyProcessorNumber == bh_owner) {
    my_g->ReturnActiveParticles().clear();
    my_g->SetNumberOfActiveParticles(0);
    // 1e5 Msun BH at 0.001 Msun/yr is below Mdot_Edd (~0.0022 Msun/yr for eta=0.1) -> thin disk.
    my_g->ReturnActiveParticles().insert(*MakeSmartStar(
        my_g, ss_id, 303, BH, bh_pos, 1.0e5, 0.001, 0.0, 2.0, mass_units, time_units, len_units));
    my_g->SetNumberOfActiveParticles(1);
  }
  auto d3 = enzo::handoff::EvaluateNuclearCutoutTriggers(levels, meta);
  ENZO_TEST_REQUIRE(d3.triggered);
  ENZO_TEST_REQUIRE(d3.priority == 3);
  ENZO_TEST_REQUIRE(std::strcmp(d3.reason, "bolometric_luminosity") == 0);
  ENZO_TEST_REQUIRE(d3.target_id == 303);
  const double expected_eps = 0.1 / 0.9;
  const double expected_lbol = expected_eps * (0.001 * SolarMass / yr_s) * clight * clight;
  ENZO_TEST_REQUIRE(std::abs(d3.metric_value - expected_lbol) / expected_lbol < 1.0e-6);

  // Trigger 2: NSC stellar surface density within 10 pc across periodic seam (x=0.02 & x=0.98).
  cfg.lbol_erg_s = 1.0e50;
  if (MyProcessorNumber == bh_owner) {
    my_g->ReturnActiveParticles().clear();
    my_g->SetNumberOfActiveParticles(0);
  }
  if (MyProcessorNumber == 0) {
    const FLOAT seam_pos_a[3] = {FLOAT(0.02), FLOAT(0.5), FLOAT(0.5)};
    my_g->ReturnActiveParticles().insert(*MakeSmartStar(my_g, ss_id, 404, POPII, seam_pos_a, 6.0e7,
                                                        0.0, 0.0, 2.0, mass_units, time_units,
                                                        len_units));
    my_g->SetNumberOfActiveParticles(1);
  }
  const int seam_owner_b = (NumberOfProcessors > 1) ? 1 : 0;
  if (MyProcessorNumber == seam_owner_b) {
    const FLOAT seam_pos_b[3] = {FLOAT(0.98), FLOAT(0.5), FLOAT(0.5)};
    // Periodic separation is 0.04 * 100 pc = 4 pc < 10 pc; combined 1.2e8 Msun -> Sigma > 3e5.
    my_g->ReturnActiveParticles().insert(*MakeSmartStar(my_g, ss_id, 405, POPII, seam_pos_b, 6.0e7,
                                                        0.0, 0.0, 2.0, mass_units, time_units,
                                                        len_units));
    my_g->SetNumberOfActiveParticles(my_g->ReturnNumberOfActiveParticles() + 1);
  }
  auto d2 = enzo::handoff::EvaluateNuclearCutoutTriggers(levels, meta);
  ENZO_TEST_REQUIRE(d2.triggered);
  ENZO_TEST_REQUIRE(d2.priority == 2);
  ENZO_TEST_REQUIRE(std::strcmp(d2.reason, "nsc_surface_density") == 0);
  ENZO_TEST_REQUIRE(d2.target_id == 404);

  if (MyProcessorNumber == 0 || MyProcessorNumber == 1) {
    my_g->ReturnActiveParticles().clear();
    my_g->SetNumberOfActiveParticles(0);
  }
}

void TestRankInvarianceAndAmrBulkVelocity() {
  TopGridData meta{};
  double mass_units = 0.0, len_units = 0.0, time_units = 0.0, vel_units = 0.0;
  SetupCommonMetaAndUnits(meta, mass_units, len_units, time_units, vel_units);
  auto &cfg = enzo::handoff::GlobalNuclearCutoutConfig();
  cfg.trigger = 1;
  cfg.lbol_erg_s = 1.0e50;
  cfg.radius_pc = 32.0;
  const int ss_id = EnsureSmartStarEnabled();

  // Part A (C2): Low-mass SmartStar on Rank 0 + dense regular PARTICLE_TYPE_STAR cluster on
  // Rank 1 (at x=0.75, > 10 pc away). Must NOT seed regular star on Rank 1 even in 2-rank MPI.
  LevelHierarchyEntry e0{}, e1{};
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
  if (MyProcessorNumber == 0) {
    const FLOAT p0[3] = {FLOAT(0.25), FLOAT(0.5), FLOAT(0.5)};
    my_g->ReturnActiveParticles().insert(*MakeSmartStar(my_g, ss_id, 501, POPII, p0, 10.0, 0.0, 0.0,
                                                        1.0, mass_units, time_units, len_units));
    my_g->SetNumberOfActiveParticles(1);
  }
  const int star_owner = (NumberOfProcessors > 1) ? 1 : 0;
  if (MyProcessorNumber == star_owner) {
    my_g->SetNumberOfParticles(1);
    my_g->AllocateNewParticles(1);
    const double dx = static_cast<double>(my_g->GetCellWidth(0, 0));
    const double cell_mass_msun = dx * dx * dx * mass_units / SolarMass;
    my_g->GetParticlePositionHost(0)[0] = FLOAT(0.75);
    my_g->GetParticlePositionHost(1)[0] = FLOAT(0.5);
    my_g->GetParticlePositionHost(2)[0] = FLOAT(0.5);
    my_g->GetParticleVelocityHost(0)[0] = Real(0.0);
    my_g->GetParticleVelocityHost(1)[0] = Real(0.0);
    my_g->GetParticleVelocityHost(2)[0] = Real(0.0);
    my_g->GetParticleMassHost()[0] = static_cast<Real>(1.5e8 / cell_mass_msun);
    my_g->GetParticleNumberHost()[0] = 9001;
    my_g->GetParticleTypeHost()[0] = PARTICLE_TYPE_STAR;
  }
  auto d_no_seed = enzo::handoff::EvaluateNuclearCutoutTriggers(levels, meta);
  ENZO_TEST_REQUIRE(!d_no_seed.triggered);

  // Removing SmartStar everywhere must globally seed star 9001 identically on 1 and 2 ranks.
  if (MyProcessorNumber == 0) {
    my_g->ReturnActiveParticles().clear();
    my_g->SetNumberOfActiveParticles(0);
  }
  auto d_star_seed = enzo::handoff::EvaluateNuclearCutoutTriggers(levels, meta);
  ENZO_TEST_REQUIRE(d_star_seed.triggered);
  ENZO_TEST_REQUIRE(d_star_seed.priority == 2);
  ENZO_TEST_REQUIRE(d_star_seed.target_id == 9001);

  // Part B (C2): 2-level AMR hierarchy + ActiveParticle momentum in ComputeBulkVelocityCgs.
  // Level 0 covers [0,1]^3 (vx = -1.0, rho = 1.0); Level 1 covers [0.25,0.75]^3 (vx = +2.0,
  // rho = 1.0). With r_cut = 15 pc (0.15 code) around (0.5, 0.5, 0.5), ALL cells inside r_cut
  // belong strictly to Level 1 (Level 0 cells inside [0.25,0.75]^3 are covered and masked out).
  LevelHierarchyEntry c_ent{}, f_ent{};
  grid g_coarse, g_fine;
  const FLOAT l0_lo[3] = {0.0, 0.0, 0.0}, l0_hi[3] = {1.0, 1.0, 1.0};
  const FLOAT l1_lo[3] = {0.25, 0.25, 0.25}, l1_hi[3] = {0.75, 0.75, 0.75};
  InitBoxGrid(&g_coarse, 0, meta, l0_lo, l0_hi, Real(1.0), Real(-1.0), Real(0.0), Real(0.0));
  const int fine_owner = (NumberOfProcessors > 1) ? 1 : 0;
  InitBoxGrid(&g_fine, fine_owner, meta, l1_lo, l1_hi, Real(1.0), Real(2.0), Real(0.0), Real(0.0));
  c_ent.GridData = &g_coarse;
  f_ent.GridData = &g_fine;
  LevelHierarchyEntry *amr_levels[MAX_DEPTH_OF_HIERARCHY] = {};
  amr_levels[0] = &c_ent;
  amr_levels[1] = &f_ent;

  cfg.radius_pc = 15.0;
  const FLOAT ctr[3] = {FLOAT(0.5), FLOAT(0.5), FLOAT(0.5)};
  const Real sms_vel[3] = {Real(4.0), Real(0.0), Real(0.0)};
  if (MyProcessorNumber == fine_owner) {
    // SMS mass = 1.0 * gas mass of 8 fine cells inside r_cut? Give tiny mass first to check gas.
    g_fine.ReturnActiveParticles().insert(*MakeSmartStar(&g_fine, ss_id, 601, SMS, ctr, 1500.0,
                                                         0.06, 0.0, 1.0, mass_units, time_units,
                                                         len_units, sms_vel));
    g_fine.SetNumberOfActiveParticles(1);
  }
  auto d_amr = enzo::handoff::EvaluateNuclearCutoutTriggers(amr_levels, meta);
  ENZO_TEST_REQUIRE(d_amr.triggered);
  ENZO_TEST_REQUIRE(d_amr.priority == 1);
  // Every uncovered gas cell inside r=0.15 around 0.5 belongs to Level 1 (8 cells, dx=0.125,
  // vx=+2.0), while covered Level 0 cells (vx=-1.0) are masked out, and the 1500 Msun SMS has
  // vx=+4.0. Verify exact analytic mass-weighted COM velocity (proves AMR masking + AP momentum).
  const double fine_gas_msun = 8.0 * std::pow(0.125, 3) * mass_units / SolarMass;
  const double expected_vx =
      ((fine_gas_msun * 2.0 + 1500.0 * 4.0) / (fine_gas_msun + 1500.0)) * vel_units;
  ENZO_TEST_REQUIRE(std::abs(d_amr.bulk_vel_cgs[0] - expected_vx) / expected_vx < 1.0e-11);
  ENZO_TEST_REQUIRE(d_amr.bulk_vel_cgs[0] > 2.0 * vel_units);
  ENZO_TEST_REQUIRE(d_amr.bulk_vel_cgs[0] < 4.0 * vel_units);

  if (MyProcessorNumber == fine_owner) {
    g_fine.ReturnActiveParticles().clear();
    g_fine.SetNumberOfActiveParticles(0);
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

  const long long root_pid = BroadcastRootPid();
  TestParameterRoundTrip(root_pid);
  TestAllFourTriggersAndCooldown(root_pid);
  TestRankInvarianceAndAmrBulkVelocity();

#ifdef USE_MPI
  MPI_Finalize();
#endif
  return 0;
}
