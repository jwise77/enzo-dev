/***********************************************************************
/
/  UNIT & MPI INTEGRATION TEST SUITE: SMARTSTAR & ACTIVE PARTICLE TRANSFER
/
/  PURPOSE:
/    Validates:
/      1. Schaerer (2002) Pop III lifetime clamping across [5, 500] Msun
/         (including >500 Msun asymptotic behavior and <5 Msun lower clamp).
/      2. grid::ConvergentMassFlowGauss on both an exact linear radial
/         inflow (non-cubic cells, Galilean invariance, PPM + Zeus modes)
/         and an analytic 1/r^2 radial mass-flux profile.
/      3. ActiveParticleHelpers::WriteParticles / ReadParticles HDF5
/         round-trip with VectorHandler (empty vectors, mixed-length
/         vectors, negative-value sentinel safety, and negative-length
/         validation).
/      4. grid::CommunicationSendActiveParticles in local/serial 3-phase
/         mode (no duplication; works with ENZO_USE_MPI=OFF) and across
/         2 MPI ranks (multi-source -> single target preserving counts,
/         and single-source -> multi-target with out-of-order DependsOn
/         verifying zero dropped particles and zero tag collisions).
/
************************************************************************/

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>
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
#include "mpi/EnzoMpiExchange.h"
#include "CommunicationUtilities.h"
#include "EventHooks.h"
#include "DebugTools.h"
#undef DEFINE_STORAGE
#undef EXTERN

#include "ActiveParticle.h"
#include "ActiveParticle_SmartStar.h"
#include "EnzoTarget.h"
#include "ParticleAttributeHandler.h"
#include "Star.h"
#include "StarTypeDescriptors.h"
#include "particles/RankActiveParticleTable.h"
#include "particles/RankParticleRebin.h"
#include "particles/RankParticleStore.h"
#include "particles/RankStarTable.h"
#include "phys_constants.h"

int CommunicationBufferPurge(void);
int CommunicationReceiveHandler(fluxes **SubgridFluxesEstimate[] = NULL,
                                int NumberOfSubgrids[] = NULL, int FluxFlag = FALSE,
                                TopGridData *MetaData = NULL);
int WriteDataCubes(HierarchyEntry *Grid, int TGdims[], char *base_name, int &GridID,
                   FLOAT WriteTime);

void my_exit(int status) {
  std::exit(status);
}

#define REQUIRE(cond)                                                                              \
  do {                                                                                             \
    if (!(cond)) {                                                                                 \
      std::fprintf(stderr, "[rank %d] FAILED at %s:%d: %s\n", static_cast<int>(MyProcessorNumber), \
                   __FILE__, __LINE__, #cond);                                                     \
      std::abort();                                                                                \
    }                                                                                              \
  } while (0)

namespace {

void InitMinimalEnzoGlobals() {
  NumberOfGhostZones = 3;
  MaxVelocityIndex = 3;
  HydroMethod = PPM_DirectEuler;
  DualEnergyFormalism = 0;
  MultiSpecies = 0;
  RadiativeCooling = 0;
  Gamma = static_cast<Real>(5.0 / 3.0);
  ComovingCoordinates = 0;
  MaximumRefinementLevel = 0;
  RefineBy = 2;
  SmartStarSpin = static_cast<Real>(0.674351);
  PopIIIInitialMassFunction = 0;
  PopIIISupernovaRadius = static_cast<Real>(10.0);
  for (int d = 0; d < MAX_DIMENSION; d++) {
    DomainLeftEdge[d] = FLOAT(0.0);
    DomainRightEdge[d] = FLOAT(1.0);
  }
  for (int i = 0; i < MAX_FLAGGING_METHODS; i++) {
    CellFlaggingMethod[i] = INT_UNDEFINED;
  }
  CommunicationDirection = COMMUNICATION_SEND_RECEIVE;
#ifdef USE_MPI
  CommunicationReceiveIndex = 0;
  CommunicationReceiveCurrentDependsOn = COMMUNICATION_NO_DEPENDENCE;
  enzo::mpi::ExchangeContext::global().reset_receives();
#endif
}

void TestSchaererLifetimeClamping() {
  const double t_5 = enzo::star::ComputePopIIISchaererLifetimeYears(5.0);
  const double t_20 = enzo::star::ComputePopIIISchaererLifetimeYears(20.0);
  const double t_100 = enzo::star::ComputePopIIISchaererLifetimeYears(100.0);
  const double t_500 = enzo::star::ComputePopIIISchaererLifetimeYears(500.0);

  // Valid physical lifetimes in [5, 500] Msun (monotonically decreasing).
  REQUIRE(t_5 > t_20 && t_20 > t_100 && t_100 > t_500);
  REQUIRE(t_500 > 1.5e6 && t_500 < 2.5e6);

  // Masses > 500 Msun must clamp cleanly to the 500 Msun asymptotic lifetime (~1.9 Myr).
  const double high_masses[] = {501.0, 1.0e3, 1.0e4, 1.0e5, 1.0e6};
  for (double m : high_masses) {
    const double t_hi = enzo::star::ComputePopIIISchaererLifetimeYears(m);
    REQUIRE(std::fabs(t_hi - t_500) <= 1.0e-12 * t_500);
  }

  // Masses < 5 Msun must clamp cleanly to the 5 Msun lifetime (no 10^15 yr blowup).
  const double low_masses[] = {0.01, 0.1, 1.0, 4.99};
  for (double m : low_masses) {
    const double t_lo = enzo::star::ComputePopIIISchaererLifetimeYears(m);
    REQUIRE(std::fabs(t_lo - t_5) <= 1.0e-12 * t_5);
  }
}

void TestConvergentMassFlowGauss() {
  const double rel_tol = (sizeof(Real) == 4) ? 5.0e-4 : 1.0e-10;

  // Non-cubic 16x16x16 active grid with distinct cell widths along x, y, z.
  int dims[3] = {16 + 2 * NumberOfGhostZones, 16 + 2 * NumberOfGhostZones,
                 16 + 2 * NumberOfGhostZones};
  FLOAT left[3] = {FLOAT(0.0), FLOAT(0.0), FLOAT(0.0)};
  FLOAT right[3] = {FLOAT(1.0), FLOAT(0.8), FLOAT(0.6)};

  grid g;
  g.SetProcessorNumber(MyProcessorNumber);
  g.PrepareGrid(3, dims, left, right, 0);
  Real uniform_vel[3] = {Real(0.0), Real(0.0), Real(0.0)};
  Real uniform_b[3] = {Real(0.0), Real(0.0), Real(0.0)};
  REQUIRE(g.InitializeUniformGrid(Real(1.0), Real(1.0), Real(1.0), uniform_vel, uniform_b) != FAIL);

  int DensNum = 0, GENum = 0, Vel1Num = 0, Vel2Num = 0, Vel3Num = 0, TENum = 0;
  REQUIRE(g.IdentifyPhysicalQuantities(DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum) != FAIL);

  Real *rho = g.AccessDensity();
  Real *vx = g.AccessVelocity1();
  Real *vy = g.AccessVelocity2();
  Real *vz = g.AccessVelocity3();
  REQUIRE(rho != nullptr && vx != nullptr && vy != nullptr && vz != nullptr);

  FLOAT pos[3] = {FLOAT(0.5), FLOAT(0.4), FLOAT(0.3)};
  Real vstar[3] = {Real(1.25), Real(-0.75), Real(0.5)};
  const FLOAT racc = FLOAT(0.2);
  const Real rho0 = Real(2.5);
  const Real alpha =
      Real(1.7);  // v_gas - v_star = -alpha * (r - r_star) => div(rho*v) = -3*rho0*alpha

  const FLOAT dx = (right[0] - left[0]) / FLOAT(16);
  const FLOAT dy = (right[1] - left[1]) / FLOAT(16);
  const FLOAT dz = (right[2] - left[2]) / FLOAT(16);
  const double dV = static_cast<double>(dx * dy * dz);

  // Case A: Exact linear radial inflow on non-cubic grid (PPM cell-centered) with non-zero vstar.
  HydroMethod = PPM_DirectEuler;
  int n_inside = 0;
  for (int k = 0; k < dims[2]; k++) {
    const FLOAT zc = left[2] + (FLOAT(k - NumberOfGhostZones) + FLOAT(0.5)) * dz;
    for (int j = 0; j < dims[1]; j++) {
      const FLOAT yc = left[1] + (FLOAT(j - NumberOfGhostZones) + FLOAT(0.5)) * dy;
      for (int i = 0; i < dims[0]; i++) {
        const FLOAT xc = left[0] + (FLOAT(i - NumberOfGhostZones) + FLOAT(0.5)) * dx;
        const int idx = i + (j + k * dims[1]) * dims[0];
        rho[idx] = rho0;
        vx[idx] = vstar[0] - alpha * static_cast<Real>(xc - pos[0]);
        vy[idx] = vstar[1] - alpha * static_cast<Real>(yc - pos[1]);
        vz[idx] = vstar[2] - alpha * static_cast<Real>(zc - pos[2]);
        if (i >= NumberOfGhostZones && i < dims[0] - NumberOfGhostZones &&
            j >= NumberOfGhostZones && j < dims[1] - NumberOfGhostZones &&
            k >= NumberOfGhostZones && k < dims[2] - NumberOfGhostZones) {
          const FLOAT r2 = (xc - pos[0]) * (xc - pos[0]) + (yc - pos[1]) * (yc - pos[1]) +
                           (zc - pos[2]) * (zc - pos[2]);
          if (r2 < racc * racc) {
            n_inside++;
          }
        }
      }
    }
  }
  REQUIRE(n_inside > 0);
  const double expected_linear = 3.0 * static_cast<double>(rho0) * static_cast<double>(alpha) *
                                 static_cast<double>(n_inside) * dV;
  const Real mdot_ppm =
      g.ConvergentMassFlowGauss(DensNum, Vel1Num, racc, pos, vstar, Real(0.0), Real(0.0), -1);
  REQUIRE(std::fabs(static_cast<double>(mdot_ppm) - expected_linear) <= rel_tol * expected_linear);

  // Case B: Zeus face-centered velocity stencil on the same non-cubic grid.
  HydroMethod = Zeus_Hydro;
  for (int k = 0; k < dims[2]; k++) {
    const FLOAT zf = left[2] + FLOAT(k - NumberOfGhostZones) * dz;
    for (int j = 0; j < dims[1]; j++) {
      const FLOAT yf = left[1] + FLOAT(j - NumberOfGhostZones) * dy;
      for (int i = 0; i < dims[0]; i++) {
        const FLOAT xf = left[0] + FLOAT(i - NumberOfGhostZones) * dx;
        const int idx = i + (j + k * dims[1]) * dims[0];
        rho[idx] = rho0;
        vx[idx] = vstar[0] - alpha * static_cast<Real>(xf - pos[0]);
        vy[idx] = vstar[1] - alpha * static_cast<Real>(yf - pos[1]);
        vz[idx] = vstar[2] - alpha * static_cast<Real>(zf - pos[2]);
      }
    }
  }
  const Real mdot_zeus =
      g.ConvergentMassFlowGauss(DensNum, Vel1Num, racc, pos, vstar, Real(0.0), Real(0.0), -1);
  REQUIRE(std::fabs(static_cast<double>(mdot_zeus) - expected_linear) <= rel_tol * expected_linear);

  // Case C: Analytic 1/r^2 radial inflow rho*v_r = -Mdot_exact / (4*pi*r^2) smoothed inside r_core.
  HydroMethod = PPM_DirectEuler;
  const double mdot_exact = 4.0 * pi * 0.25;  // exact flux across any sphere enclosing r_core
  const double r_core = 0.08;
  const double v_core = (4.0 / 3.0) * pi * r_core * r_core * r_core;
  for (int k = 0; k < dims[2]; k++) {
    const FLOAT zc = left[2] + (FLOAT(k - NumberOfGhostZones) + FLOAT(0.5)) * dz;
    for (int j = 0; j < dims[1]; j++) {
      const FLOAT yc = left[1] + (FLOAT(j - NumberOfGhostZones) + FLOAT(0.5)) * dy;
      for (int i = 0; i < dims[0]; i++) {
        const FLOAT xc = left[0] + (FLOAT(i - NumberOfGhostZones) + FLOAT(0.5)) * dx;
        const int idx = i + (j + k * dims[1]) * dims[0];
        const double rx = static_cast<double>(xc - pos[0]);
        const double ry = static_cast<double>(yc - pos[1]);
        const double rz = static_cast<double>(zc - pos[2]);
        const double r = std::sqrt(rx * rx + ry * ry + rz * rz);
        rho[idx] = Real(1.0);
        // Smooth radial flux profile: div(rho*v) = -mdot_exact / v_core for r <= r_core, 0 outside
        const double coeff =
            (r <= r_core) ? (-mdot_exact / (3.0 * v_core)) : (-mdot_exact / (4.0 * pi * r * r * r));
        vx[idx] = static_cast<Real>(coeff * rx);
        vy[idx] = static_cast<Real>(coeff * ry);
        vz[idx] = static_cast<Real>(coeff * rz);
      }
    }
  }
  Real zero_vel[3] = {Real(0.0), Real(0.0), Real(0.0)};
  const Real mdot_invr2 =
      g.ConvergentMassFlowGauss(DensNum, Vel1Num, racc, pos, zero_vel, Real(0.0), Real(0.0), -1);
  // Discrete 3D sphere divergence converges to exact mdot_exact within ~15% on 16^3 grid.
  REQUIRE(mdot_invr2 > Real(0.0));
  REQUIRE(std::fabs(static_cast<double>(mdot_invr2) - mdot_exact) < 0.15 * mdot_exact);
}

struct SmartStarInitAccessor : public ActiveParticleType_SmartStar {
  static void InitFields(ActiveParticleType_SmartStar *ss, PINT id, Real mass, FLOAT birth_time,
                         int pclass, const std::vector<Real> &rates,
                         const std::vector<Real> &times) {
    auto *acc = static_cast<SmartStarInitAccessor *>(ss);
    acc->type = ss->GetEnabledParticleID();
    acc->Identifier = id;
    acc->level = 0;
    acc->GridID = 1;
    acc->Mass = mass;
    acc->oldmass = mass;
    acc->BirthTime = static_cast<Real>(birth_time);
    acc->ParticleClass = pclass;
    acc->pos[0] = FLOAT(0.25);
    acc->pos[1] = FLOAT(0.5);
    acc->pos[2] = FLOAT(0.75);
    acc->vel[0] = Real(0.1);
    acc->vel[1] = Real(-0.2);
    acc->vel[2] = Real(0.3);
    acc->AccretionRadius = FLOAT(0.05);
    acc->InfluenceRadius = Real(0.075);
    acc->RadiationLifetime = 2.0;
    acc->StellarAge = 2.0;
    acc->AccretionRate = rates;
    acc->AccretionRateTime = times;
    acc->TimeIndex = static_cast<int>(rates.size()) - 1;
  }
};

ActiveParticleType_SmartStar *MakeSampleSmartStar(PINT id, Real mass, FLOAT birth_time, int pclass,
                                                  const std::vector<Real> &rates,
                                                  const std::vector<Real> &times) {
  ActiveParticleType_SmartStar *ss = new ActiveParticleType_SmartStar();
  SmartStarInitAccessor::InitFields(ss, id, mass, birth_time, pclass, rates, times);
  return ss;
}

#ifndef ENZO_NO_HDF5
void TestHDF5VectorHandlerRoundTrip() {
  if (MyProcessorNumber != ROOT_PROCESSOR) {
    return;
  }

  ActiveParticleList<ActiveParticleType> write_list;
  // Particle 0: empty vectors
  write_list.insert(*MakeSampleSmartStar(100, Real(1.5), FLOAT(-2.5), POPIII, {}, {}));
  // Particle 1: 3 samples including a negative value (must not be stripped by -222222.0 pad!)
  write_list.insert(*MakeSampleSmartStar(101, Real(25.0), FLOAT(0.125), SMS,
                                         {Real(-1.5), Real(0.0), Real(3.25)},
                                         {Real(0.1), Real(0.2), Real(0.3)}));
  // Particle 2: 5 samples (longer row in 2D padded HDF5 dataset)
  write_list.insert(*MakeSampleSmartStar(102, Real(100.0), FLOAT(1.0), BH,
                                         {Real(0.5), Real(1.0), Real(2.0), Real(4.0), Real(8.0)},
                                         {Real(1.0), Real(1.1), Real(1.2), Real(1.3), Real(1.4)}));

  char fname_buf[128] = {0};
  std::snprintf(fname_buf, sizeof(fname_buf), "/tmp/test_smartstar_vector_roundtrip_%ld.h5",
                static_cast<long>(getpid()));
  const std::string fname = fname_buf;
  hid_t file_id = H5Fcreate(fname.c_str(), H5F_ACC_TRUNC, H5P_DEFAULT, H5P_DEFAULT);
  REQUIRE(file_id >= 0);

  const int ss_id = write_list[0]->GetEnabledParticleID();
  ActiveParticleHelpers::WriteParticles<ActiveParticleType_SmartStar>(
      write_list, ss_id, write_list.size(), "SmartStar", file_id);
  H5Fclose(file_id);

  // Read back and verify every particle and variable-length vector.
  hid_t read_file_id = H5Fopen(fname.c_str(), H5F_ACC_RDONLY, H5P_DEFAULT);
  REQUIRE(read_file_id >= 0);
  ActiveParticleList<ActiveParticleType> read_list;
  int offset = 0;
  const int nread = ActiveParticleHelpers::ReadParticles<ActiveParticleType_SmartStar>(
      read_list, offset, "SmartStar", read_file_id);
  H5Fclose(read_file_id);
  std::remove(fname.c_str());

  REQUIRE(nread == 3);
  REQUIRE(offset == 3);
  REQUIRE(read_list.size() == 3);

  const double tol = (sizeof(Real) == 4) ? 1.0e-5 : 1.0e-12;
  for (int i = 0; i < 3; i++) {
    auto *src = static_cast<ActiveParticleType_SmartStar *>(write_list[i]);
    auto *dst = static_cast<ActiveParticleType_SmartStar *>(read_list[i]);
    REQUIRE(dst->ReturnID() == src->ReturnID());
    REQUIRE(dst->ParticleClass == src->ParticleClass);
    REQUIRE(std::fabs(static_cast<double>(dst->ReturnMass() - src->ReturnMass())) <= tol);
    REQUIRE(std::fabs(static_cast<double>(dst->ReturnBirthTime() - src->ReturnBirthTime())) <= tol);
    REQUIRE(dst->AccretionRate.size() == src->AccretionRate.size());
    REQUIRE(dst->AccretionRateTime.size() == src->AccretionRateTime.size());
    for (std::size_t k = 0; k < src->AccretionRate.size(); k++) {
      REQUIRE(std::fabs(static_cast<double>(dst->AccretionRate[k] - src->AccretionRate[k])) <= tol);
      REQUIRE(std::fabs(static_cast<double>(dst->AccretionRateTime[k] -
                                            src->AccretionRateTime[k])) <= tol);
    }
  }

  // Verify M5: VectorHandler::SetAttribute rejects negative lengths with EnzoFatalException.
  VectorHandler<ActiveParticleType_SmartStar, Real, &ActiveParticleType_SmartStar::AccretionRate>
      vh("AccretionRate");
  int bad_len = -5;
  char raw[sizeof(int)];
  std::memcpy(raw, &bad_len, sizeof(int));
  char *ptr = raw;
  bool threw = false;
  try {
    vh.SetAttribute(&ptr, read_list[0]);
  } catch (const EnzoFatalException &) {
    threw = true;
  }
  REQUIRE(threw);
}
#endif

void TestCommunicationSendActiveParticles() {
  int dims[3] = {10, 10, 10};
  FLOAT left[3] = {FLOAT(0.0), FLOAT(0.0), FLOAT(0.0)};
  FLOAT right[3] = {FLOAT(1.0), FLOAT(1.0), FLOAT(1.0)};

  // 1. Local / non-MPI 3-phase POST_RECEIVE / SEND / RECEIVE with DeleteParticles=false
  //    must copy particles exactly once (never no-op in non-MPI, never duplicate in 3-phase).
  {
    grid src, dst;
    src.SetProcessorNumber(MyProcessorNumber);
    dst.SetProcessorNumber(MyProcessorNumber);
    src.SetGridID(10);
    dst.SetGridID(11);
    src.PrepareGrid(3, dims, left, right, 0);
    dst.PrepareGrid(3, dims, left, right, 0);

    auto *p0 = MakeSampleSmartStar(501, Real(12.0), FLOAT(0.5), POPIII, {Real(1.0), Real(2.0)},
                                   {Real(0.5), Real(0.6)});
    src.AddActiveParticle(p0);
    delete p0;
    src.SetNumberOfActiveParticles(1);
    dst.SetNumberOfActiveParticles(0);

    CommunicationDirection = COMMUNICATION_POST_RECEIVE;
    REQUIRE(src.CommunicationSendActiveParticles(&dst, MyProcessorNumber, false) == SUCCESS);
    CommunicationDirection = COMMUNICATION_SEND;
    REQUIRE(src.CommunicationSendActiveParticles(&dst, MyProcessorNumber, false) == SUCCESS);
    CommunicationDirection = COMMUNICATION_RECEIVE;
    REQUIRE(src.CommunicationSendActiveParticles(&dst, MyProcessorNumber, false) == SUCCESS);

    REQUIRE(dst.ReturnNumberOfActiveParticles() == 1);
    REQUIRE(dst.ReturnActiveParticles().size() == 1);
    REQUIRE(src.ReturnNumberOfActiveParticles() == 1);
    auto *got = static_cast<ActiveParticleType_SmartStar *>(dst.ReturnActiveParticles()[0]);
    REQUIRE(got->ReturnID() == 501);
    REQUIRE(got->AccretionRate.size() == 2);
  }

#ifdef USE_MPI
  if (NumberOfProcessors >= 2) {
    // 2. Multi-source -> single target (CombineGrids pattern):
    //    Rank 0 sends srcA (2 SmartStars) and srcB (3 SmartStars) to dst on Rank 1.
    //    dst must end with NumberOfActiveParticles == 5 and ActiveParticles.size() == 5.
    {
      grid srcA, srcB, dst;
      srcA.SetProcessorNumber(0);
      srcB.SetProcessorNumber(0);
      dst.SetProcessorNumber(1);
      srcA.SetGridID(20);
      srcB.SetGridID(21);
      dst.SetGridID(22);
      srcA.PrepareGrid(3, dims, left, right, 0);
      srcB.PrepareGrid(3, dims, left, right, 0);
      dst.PrepareGrid(3, dims, left, right, 0);

      if (MyProcessorNumber == 0) {
        auto *a0 = MakeSampleSmartStar(1001, Real(10.0), FLOAT(0.1), POPIII, {}, {});
        auto *a1 = MakeSampleSmartStar(1002, Real(20.0), FLOAT(0.2), SMS, {Real(0.5), Real(1.5)},
                                       {Real(0.2), Real(0.3)});
        srcA.AddActiveParticle(a0);
        srcA.AddActiveParticle(a1);
        delete a0;
        delete a1;

        auto *b0 =
            MakeSampleSmartStar(2001, Real(30.0), FLOAT(0.3), BH, {Real(1.0), Real(2.0), Real(3.0)},
                                {Real(0.3), Real(0.4), Real(0.5)});
        auto *b1 =
            MakeSampleSmartStar(2002, Real(40.0), FLOAT(0.4), POPII, {Real(4.0)}, {Real(0.4)});
        auto *b2 = MakeSampleSmartStar(2003, Real(50.0), FLOAT(0.5), POPIII,
                                       {Real(5.0), Real(6.0), Real(7.0), Real(8.0)},
                                       {Real(0.5), Real(0.6), Real(0.7), Real(0.8)});
        srcB.AddActiveParticle(b0);
        srcB.AddActiveParticle(b1);
        srcB.AddActiveParticle(b2);
        delete b0;
        delete b1;
        delete b2;
      }
      srcA.SetNumberOfActiveParticles(2);
      srcB.SetNumberOfActiveParticles(3);
      dst.SetNumberOfActiveParticles(0);

      CommunicationReceiveIndex = 0;
      CommunicationReceiveCurrentDependsOn = COMMUNICATION_NO_DEPENDENCE;
      CommunicationDirection = COMMUNICATION_POST_RECEIVE;
      REQUIRE(srcA.CommunicationSendActiveParticles(&dst, 1, false) == SUCCESS);
      REQUIRE(srcB.CommunicationSendActiveParticles(&dst, 1, false) == SUCCESS);

      CommunicationDirection = COMMUNICATION_SEND;
      REQUIRE(srcA.CommunicationSendActiveParticles(&dst, 1, false) == SUCCESS);
      REQUIRE(srcB.CommunicationSendActiveParticles(&dst, 1, false) == SUCCESS);

      REQUIRE(CommunicationReceiveHandler() == SUCCESS);
      CommunicationBufferPurge();

      if (MyProcessorNumber == 1) {
        REQUIRE(dst.ReturnNumberOfActiveParticles() == 5);
        REQUIRE(dst.ReturnActiveParticles().size() == 5);
        std::size_t total_vec_elems = 0;
        for (int i = 0; i < 5; i++) {
          const auto *p =
              static_cast<const ActiveParticleType_SmartStar *>(dst.ReturnActiveParticles()[i]);
          total_vec_elems += p->AccretionRate.size();
        }
        REQUIRE(total_vec_elems == 0 + 2 + 3 + 1 + 4);
      }
    }

    // 3. Single source -> multiple targets with out-of-order DependsOn:
    //    Rank 0 sends src1 -> dst1 (1 particle, 1-elem vector) and src1 -> dst2 (1 particle, 4-elem
    //    vector) on Rank 1; on Rank 1, receive 0 (dst1) depends on receive 1 (dst2) so dst2 is
    //    unpacked BEFORE dst1. Neither target may be dropped and payload tags must not collide.
    {
      grid src1, src2, dst1, dst2;
      src1.SetProcessorNumber(0);
      src2.SetProcessorNumber(0);
      dst1.SetProcessorNumber(1);
      dst2.SetProcessorNumber(1);
      src1.SetGridID(30);
      src2.SetGridID(31);
      dst1.SetGridID(32);
      dst2.SetGridID(33);
      src1.PrepareGrid(3, dims, left, right, 0);
      src2.PrepareGrid(3, dims, left, right, 0);
      dst1.PrepareGrid(3, dims, left, right, 0);
      dst2.PrepareGrid(3, dims, left, right, 0);

      if (MyProcessorNumber == 0) {
        auto *p1 =
            MakeSampleSmartStar(3001, Real(11.0), FLOAT(0.1), POPIII, {Real(1.25)}, {Real(0.1)});
        src1.AddActiveParticle(p1);
        delete p1;

        auto *p2 = MakeSampleSmartStar(3002, Real(22.0), FLOAT(0.2), BH,
                                       {Real(10.0), Real(20.0), Real(30.0), Real(40.0)},
                                       {Real(0.2), Real(0.3), Real(0.4), Real(0.5)});
        src2.AddActiveParticle(p2);
        delete p2;
      }
      src1.SetNumberOfActiveParticles(1);
      src2.SetNumberOfActiveParticles(1);
      dst1.SetNumberOfActiveParticles(0);
      dst2.SetNumberOfActiveParticles(0);

      // Part 3a: same grid_one (src1) sending to BOTH dst1 and dst2 (tests C2 item 2 fix)
      CommunicationReceiveIndex = 0;
      CommunicationReceiveCurrentDependsOn = COMMUNICATION_NO_DEPENDENCE;
      CommunicationDirection = COMMUNICATION_POST_RECEIVE;
      REQUIRE(src1.CommunicationSendActiveParticles(&dst1, 1, false) == SUCCESS);
      REQUIRE(src1.CommunicationSendActiveParticles(&dst2, 1, false) == SUCCESS);

      CommunicationDirection = COMMUNICATION_SEND;
      REQUIRE(src1.CommunicationSendActiveParticles(&dst1, 1, false) == SUCCESS);
      REQUIRE(src1.CommunicationSendActiveParticles(&dst2, 1, false) == SUCCESS);

      REQUIRE(CommunicationReceiveHandler() == SUCCESS);
      CommunicationBufferPurge();

      if (MyProcessorNumber == 1) {
        REQUIRE(dst1.ReturnNumberOfActiveParticles() == 1);
        REQUIRE(dst1.ReturnActiveParticles().size() == 1);
        REQUIRE(dst2.ReturnNumberOfActiveParticles() == 1);
        REQUIRE(dst2.ReturnActiveParticles().size() == 1);
        REQUIRE(dst1.ReturnActiveParticles()[0]->ReturnID() == 3001);
        REQUIRE(dst2.ReturnActiveParticles()[0]->ReturnID() == 3001);
      }

      // Part 3b: out-of-order receive forced via DependsOn (receive 0 waits for receive 1)
      dst1.DeleteActiveParticles();
      dst2.DeleteActiveParticles();
      CommunicationReceiveIndex = 0;
      CommunicationReceiveCurrentDependsOn = COMMUNICATION_NO_DEPENDENCE;
      CommunicationDirection = COMMUNICATION_POST_RECEIVE;
      REQUIRE(src1.CommunicationSendActiveParticles(&dst1, 1, false) == SUCCESS);
      REQUIRE(src2.CommunicationSendActiveParticles(&dst2, 1, false) == SUCCESS);
      if (MyProcessorNumber == 1) {
        // Force receive 0 (src1 -> dst1) to wait until receive 1 (src2 -> dst2) completes first!
        enzo::mpi::ExchangeContext::global().set_receive_depends_on(0, 1);
      }

      CommunicationDirection = COMMUNICATION_SEND;
      REQUIRE(src1.CommunicationSendActiveParticles(&dst1, 1, false) == SUCCESS);
      REQUIRE(src2.CommunicationSendActiveParticles(&dst2, 1, false) == SUCCESS);

      REQUIRE(CommunicationReceiveHandler() == SUCCESS);
      CommunicationBufferPurge();

      if (MyProcessorNumber == 1) {
        REQUIRE(dst1.ReturnNumberOfActiveParticles() == 1);
        REQUIRE(dst2.ReturnNumberOfActiveParticles() == 1);
        auto *r1 = static_cast<ActiveParticleType_SmartStar *>(dst1.ReturnActiveParticles()[0]);
        auto *r2 = static_cast<ActiveParticleType_SmartStar *>(dst2.ReturnActiveParticles()[0]);
        REQUIRE(r1->ReturnID() == 3001);
        REQUIRE(r1->AccretionRate.size() == 1);
        REQUIRE(r2->ReturnID() == 3002);
        REQUIRE(r2->AccretionRate.size() == 4);
      }
    }

    MPI_Barrier(MPI_COMM_WORLD);
  }
#endif
}

struct SmartStarArrayBridge : public ActiveParticleType_SmartStar {
  FLOAT test_vec[3];
};

void TestStarAccreteCompactionAndSolarMass() {
  if (MyProcessorNumber != ROOT_PROCESSOR) {
    return;
  }
  const Real saved_dens = GlobalDensityUnits;
  const Real saved_len = GlobalLengthUnits;
  const Real saved_time = GlobalTimeUnits;
  const double saved_mass = GlobalMassUnits;

  GlobalDensityUnits = Real(1.0);
  GlobalLengthUnits = Real(1.0);
  GlobalTimeUnits = Real(1.0);
  GlobalMassUnits = 1.0;

  grid g;
  int dims[3] = {4, 4, 4};
  FLOAT left[3] = {FLOAT(0.0), FLOAT(0.0), FLOAT(0.0)};
  FLOAT right[3] = {FLOAT(1.0), FLOAT(1.0), FLOAT(1.0)};
  g.SetProcessorNumber(MyProcessorNumber);
  g.PrepareGrid(3, dims, left, right, 0);
  g.SetTime(FLOAT(0.5));
  g.SetTimeStep(Real(0.1));

  const FLOAT pos[3] = {FLOAT(0.5), FLOAT(0.5), FLOAT(0.5)};
  const Real vel[3] = {Real(1.0), Real(0.0), Real(0.0)};
  const Real dv[3] = {Real(2.0), Real(0.0), Real(0.0)};
  const Real angmom[3] = {Real(0.0), Real(0.0), Real(0.0)};
  const FLOAT acc_t[3] = {FLOAT(0.2), FLOAT(0.4), FLOAT(10.0)};
  const Real acc_r[3] = {Real(1.0), Real(2.0), Real(3.0)};

  Star s;
  s.LoadFromPODFields(&g, /*id=*/101, PopIII, /*fb_flag=*/0, /*lvl=*/0, /*gid=*/g.GetGridID(), pos,
                      vel, dv, angmom, Real(100.0), Real(100.0), Real(0.0), Real(0.0), Real(0.0),
                      Real(10.0), Real(0.0), Real(0.0), Real(0.0), false, 3, acc_t, acc_r);

  // Verify RankStarTable overflow packing round-trip for >2 accretion samples.
  auto &star_table = enzo::particles::RankStarTable::instance();
  std::vector<enzo::particles::StarAccretionSamplePOD> overflow_samples;
  const enzo::particles::StarRecordPOD packed_before =
      star_table.make_record_from_star(s, /*local_grid_idx=*/0, &overflow_samples);
  REQUIRE(packed_before.naccretions == 3);
  REQUIRE(overflow_samples.size() == 3);
  Star roundtrip_star;
  star_table.populate_star_from_record_pod(packed_before, overflow_samples.data(), &g,
                                           roundtrip_star);
  REQUIRE(roundtrip_star.GetNumAccretions() == 3);

  roundtrip_star.Accrete();

  // Consumed i=0 (dt=0.4-0.2=0.2, rate=1.0) and i=1 (dt=10.0-0.4=9.6, rate=2.0).
  const Real expected_dm = static_cast<Real>(1.0 * 0.2 + 2.0 * 9.6);
  const Real expected_mass = Real(100.0) + expected_dm;
  REQUIRE(roundtrip_star.GetNumAccretions() == 1);
  REQUIRE(std::abs(roundtrip_star.GetAccretionTimePtr()[0] - FLOAT(10.0)) < FLOAT(1e-6));
  REQUIRE(std::abs(roundtrip_star.GetAccretionRatePtr()[0] - Real(3.0)) < Real(1e-5));
  REQUIRE(std::abs(roundtrip_star.GetLastAccretionRateValue() - Real(2.0)) < Real(1e-5));
  REQUIRE(std::abs(roundtrip_star.GetDeltaMassValue() - expected_dm) < Real(1e-5));
  REQUIRE(std::abs(roundtrip_star.GetMassValue() - expected_mass) < Real(1e-4));
  const Real expected_vx = (Real(100.0) * Real(1.0) + expected_dm * Real(2.0)) / expected_mass;
  REQUIRE(std::abs(roundtrip_star.GetVelocityPtr()[0] - expected_vx) < Real(1e-5));
  REQUIRE(SolarMass == enzo::phys::SolarMass);

  roundtrip_star.ResetAccretion();
  REQUIRE(roundtrip_star.GetDeltaMassValue() == Real(0.0));

  GlobalDensityUnits = saved_dens;
  GlobalLengthUnits = saved_len;
  GlobalTimeUnits = saved_time;
  GlobalMassUnits = saved_mass;
}

void TestUnalignedParticleAttributeHandler() {
  if (MyProcessorNumber != ROOT_PROCESSOR) {
    return;
  }
  SmartStarArrayBridge src;
  src.AccretionRadius = FLOAT(1.25);
  src.MassToBeEjected = Real(3.75);
  src.test_vec[0] = FLOAT(0.125);
  src.test_vec[1] = FLOAT(0.5);
  src.test_vec[2] = FLOAT(0.875);
  src.AccretionRate = {Real(1.5), Real(2.5), Real(3.5)};

  Handler<ActiveParticleType_SmartStar, FLOAT, &ActiveParticleType_SmartStar::AccretionRadius>
      h_rad("AccretionRadius");
  Handler<ActiveParticleType_SmartStar, Real, &ActiveParticleType_SmartStar::MassToBeEjected>
      h_mass("MassToBeEjected");
  ArrayHandler<SmartStarArrayBridge, FLOAT, 3, &SmartStarArrayBridge::test_vec> h_vec("test_vec");
  VectorHandler<ActiveParticleType_SmartStar, Real, &ActiveParticleType_SmartStar::AccretionRate>
      h_rate("AccretionRate");

  std::vector<unsigned char> raw(256, 0);
  char *wptr = reinterpret_cast<char *>(raw.data() + 1);
  h_rad.GetAttribute(&wptr, &src);
  h_mass.GetAttribute(&wptr, &src);
  h_vec.GetAttribute(&wptr, &src);
  h_rate.GetAttribute(&wptr, &src);

  SmartStarArrayBridge dst;
  dst.AccretionRadius = FLOAT(0.0);
  dst.MassToBeEjected = Real(0.0);
  dst.test_vec[0] = FLOAT(0.0);
  dst.test_vec[1] = FLOAT(0.0);
  dst.test_vec[2] = FLOAT(0.0);
  dst.AccretionRate.clear();

  char *rptr = reinterpret_cast<char *>(raw.data() + 1);
  h_rad.SetAttribute(&rptr, &dst);
  h_mass.SetAttribute(&rptr, &dst);
  h_vec.SetAttribute(&rptr, &dst);
  h_rate.SetAttribute(&rptr, &dst);

  REQUIRE(dst.AccretionRadius == src.AccretionRadius);
  REQUIRE(dst.MassToBeEjected == src.MassToBeEjected);
  for (int i = 0; i < 3; ++i) {
    REQUIRE(dst.test_vec[i] == src.test_vec[i]);
  }
  REQUIRE(dst.AccretionRate.size() == src.AccretionRate.size());
  for (std::size_t i = 0; i < src.AccretionRate.size(); ++i) {
    REQUIRE(dst.AccretionRate[i] == src.AccretionRate[i]);
  }
}

void TestMoveSubgridActiveParticles() {
  const int src_proc = 0;
  const int dst_proc = (NumberOfProcessors >= 2) ? 1 : 0;

  grid parent, child;
  int pdims[3] = {10, 10, 10};
  FLOAT pleft[3] = {FLOAT(0.0), FLOAT(0.0), FLOAT(0.0)};
  FLOAT pright[3] = {FLOAT(1.0), FLOAT(1.0), FLOAT(1.0)};
  int cdims[3] = {10, 10, 10};
  FLOAT cleft[3] = {FLOAT(0.25), FLOAT(0.25), FLOAT(0.25)};
  FLOAT cright[3] = {FLOAT(0.75), FLOAT(0.75), FLOAT(0.75)};

  parent.SetProcessorNumber(src_proc);
  child.SetProcessorNumber(dst_proc);
  parent.SetGridID(100);
  child.SetGridID(101);
  parent.PrepareGrid(3, pdims, pleft, pright, 0);
  child.PrepareGrid(3, cdims, cleft, cright, 0);

  int ftypes[1] = {Density};
  REQUIRE(parent.AddFields(ftypes, 1) != FAIL);

  if (MyProcessorNumber == src_proc) {
    auto *p0 = MakeSampleSmartStar(4001, Real(15.0), FLOAT(0.1), POPIII, {Real(1.25)}, {Real(0.1)});
    FLOAT pos0[MAX_DIMENSION] = {FLOAT(0.4), FLOAT(0.4), FLOAT(0.4)};
    p0->SetPosition(pos0);
    parent.AddActiveParticle(p0);
    delete p0;

    auto *p1 = MakeSampleSmartStar(4002, Real(25.0), FLOAT(0.2), BH, {Real(2.0), Real(3.0)},
                                   {Real(0.2), Real(0.3)});
    FLOAT pos1[MAX_DIMENSION] = {FLOAT(0.6), FLOAT(0.6), FLOAT(0.6)};
    p1->SetPosition(pos1);
    parent.AddActiveParticle(p1);
    delete p1;
  }
  parent.SetNumberOfActiveParticles(2);
  child.SetNumberOfActiveParticles(0);

  HierarchyEntry he_parent{}, he_child{};
  he_parent.GridData = &parent;
  he_parent.NextGridNextLevel = &he_child;
  he_child.GridData = &child;
  he_child.ParentGrid = &he_parent;

  LevelHierarchyEntry le_parent{}, le_child{};
  le_parent.GridData = &parent;
  le_parent.GridHierarchyEntry = &he_parent;
  le_child.GridData = &child;
  le_child.GridHierarchyEntry = &he_child;
  LevelHierarchyEntry *larr[MAX_DEPTH_OF_HIERARCHY] = {nullptr};
  larr[0] = &le_parent;
  larr[1] = &le_child;

  TopGridData meta{};
  meta.TopGridRank = 3;
  for (int d = 0; d < 3; ++d) {
    DomainLeftEdge[d] = FLOAT(0.0);
    DomainRightEdge[d] = FLOAT(1.0);
    DomainLeftBoundaryCondition[d] = periodic;
    DomainRightBoundaryCondition[d] = periodic;
    meta.TopGridDims[d] = 4;
    meta.LeftFaceBoundaryCondition[d] = periodic;
    meta.RightFaceBoundaryCondition[d] = periodic;
  }
  MaximumRefinementLevel = 1;

  auto &store = enzo::particles::RankParticleStore::instance();
  auto &ap_table = enzo::particles::RankActiveParticleTable::instance();
  store.shutdown();
  ap_table.clear();
  store.initialize(3, NumberOfParticleAttributes);
  store.ingest_hierarchy(larr, 0);

  REQUIRE(enzo::particles::RebinAndMigrateRankParticles(larr, &meta, 0) == SUCCESS);

  if (MyProcessorNumber == src_proc && src_proc != dst_proc) {
    REQUIRE(parent.ReturnNumberOfActiveParticles() == 0);
    REQUIRE(parent.ReturnActiveParticles().size() == 0);
  }
  if (MyProcessorNumber == dst_proc) {
    REQUIRE(child.ReturnNumberOfActiveParticles() == 2);
    REQUIRE(child.ReturnActiveParticles().size() == 2);
    REQUIRE(ap_table.num_local_total() == 2);
    bool seen4001 = false;
    bool seen4002 = false;
    for (int i = 0; i < 2; ++i) {
      auto *ap = static_cast<ActiveParticleType_SmartStar *>(child.ReturnActiveParticles()[i]);
      if (ap->ReturnID() == 4001) {
        seen4001 = true;
        REQUIRE(ap->AccretionRate.size() == 1);
        REQUIRE(ap->ReturnLevel() == 1);
        REQUIRE(std::abs(ap->ReturnMass() - 120.0) < 1.0e-8);
      } else if (ap->ReturnID() == 4002) {
        seen4002 = true;
        REQUIRE(ap->AccretionRate.size() == 2);
        REQUIRE(ap->ReturnLevel() == 1);
        REQUIRE(std::abs(ap->ReturnMass() - 200.0) < 1.0e-8);
      }
    }
    REQUIRE(seen4001 && seen4002);
  }
  ap_table.clear();
  store.shutdown();
#ifdef USE_MPI
  MPI_Barrier(MPI_COMM_WORLD);
#endif
}

#ifndef ENZO_NO_HDF5
void TestWriteDataCubesMultiRank() {
  const int proc0 = 0;
  const int proc1 = (NumberOfProcessors > 1) ? 1 : 0;

  NumberOfParticleAttributes = 0;
  ComovingCoordinates = 0;
  for (int ci = 0; ci < MAX_CUBE_DUMPS; ++ci) {
    CubeDumps[ci] = nullptr;
  }
  CubeDumps[0] = const_cast<char *>("particle_position_x");
  DataLabel[0] = const_cast<char *>("Density");
  DataUnits[0] = nullptr;

  int dims[3] = {4, 4, 4};
  FLOAT left0[3] = {FLOAT(0.0), FLOAT(0.0), FLOAT(0.0)};
  FLOAT right0[3] = {FLOAT(0.5), FLOAT(1.0), FLOAT(1.0)};
  FLOAT left1[3] = {FLOAT(0.5), FLOAT(0.0), FLOAT(0.0)};
  FLOAT right1[3] = {FLOAT(1.0), FLOAT(1.0), FLOAT(1.0)};

  grid g0, g1;
  g0.SetProcessorNumber(proc0);
  g1.SetProcessorNumber(proc1);
  g0.SetGridID(0);
  g1.SetGridID(1);
  g0.PrepareGrid(3, dims, left0, right0, 0);
  g1.PrepareGrid(3, dims, left1, right1, 0);

  if (MyProcessorNumber == proc0) {
    g0.AllocateNewParticles(2);
    g0.SetNumberOfParticles(2);
    const FLOAT x0_vals[2] = {FLOAT(0.1), FLOAT(0.25)};
    for (int i = 0; i < 2; ++i) {
      g0.GetParticlePositionHost(0)[i] = x0_vals[i];
      g0.GetParticlePositionHost(1)[i] = FLOAT(0.5);
      g0.GetParticlePositionHost(2)[i] = FLOAT(0.5);
      g0.GetParticleNumberHost()[i] = 10 + i;
    }
  }
  if (MyProcessorNumber == proc1) {
    g1.AllocateNewParticles(3);
    g1.SetNumberOfParticles(3);
    const FLOAT x1_vals[3] = {FLOAT(0.6), FLOAT(0.7), FLOAT(0.85)};
    for (int i = 0; i < 3; ++i) {
      g1.GetParticlePositionHost(0)[i] = x1_vals[i];
      g1.GetParticlePositionHost(1)[i] = FLOAT(0.5);
      g1.GetParticlePositionHost(2)[i] = FLOAT(0.5);
      g1.GetParticleNumberHost()[i] = 20 + i;
    }
  }

  HierarchyEntry h0{}, h1{};
  h0.GridData = &g0;
  h1.GridData = &g1;
  h0.NextGridThisLevel = &h1;

  long root_pid = static_cast<long>(getpid());
#ifdef USE_MPI
  MPI_Bcast(&root_pid, 1, MPI_LONG, ROOT_PROCESSOR, MPI_COMM_WORLD);
#endif
  char base_path[128] = {0};
  std::snprintf(base_path, sizeof(base_path), "/tmp/enzo_r4_cube_mpi_%ld", root_pid);
  char h5_path[160] = {0};
  std::snprintf(h5_path, sizeof(h5_path), "%s.particle_position_x", base_path);
  if (MyProcessorNumber == ROOT_PROCESSOR) {
    std::remove(h5_path);
  }
#ifdef USE_MPI
  MPI_Barrier(MPI_COMM_WORLD);
#endif

  int tg_dims[3] = {4, 4, 4};
  int grid_id = 0;
  REQUIRE(WriteDataCubes(&h0, tg_dims, base_path, grid_id, FLOAT(-1.0)) == SUCCESS);

  if (MyProcessorNumber == ROOT_PROCESSOR) {
    hid_t fid = H5Fopen(h5_path, H5F_ACC_RDONLY, H5P_DEFAULT);
    REQUIRE(fid >= 0);
    hid_t did = H5Dopen2(fid, "particle_position_x", H5P_DEFAULT);
    REQUIRE(did >= 0);
    hid_t sid = H5Dget_space(did);
    REQUIRE(sid >= 0);
    hsize_t dset_dims[1] = {0};
    REQUIRE(H5Sget_simple_extent_dims(sid, dset_dims, nullptr) == 1);
    REQUIRE(dset_dims[0] == 5);
    double out_x[5] = {0.0};
    REQUIRE(H5Dread(did, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, out_x) >= 0);
    H5Sclose(sid);
    H5Dclose(did);
    H5Fclose(fid);
    std::remove(h5_path);

    const double expected_x[5] = {0.1, 0.25, 0.6, 0.7, 0.85};
    const double pos_tol = (sizeof(FLOAT) == 4) ? 1.0e-5 : 1.0e-12;
    for (int idx = 0; idx < 5; ++idx) {
      REQUIRE(std::fabs(out_x[idx] - expected_x[idx]) < pos_tol);
    }
  }
  CubeDumps[0] = nullptr;
  g0.DeleteParticles();
  g1.DeleteParticles();
}
#endif

void TestMoveSubgridStarsMultiRank() {
  const int src_proc = 0;
  const int dst_proc = (NumberOfProcessors > 1) ? (NumberOfProcessors - 1) : 0;
  const int saved_natr = NumberOfParticleAttributes;
  NumberOfParticleAttributes = 3;

  auto &store = enzo::particles::RankParticleStore::instance();
  auto &star_table = enzo::particles::RankStarTable::instance();
  store.shutdown();
  star_table.clear();

  grid parent, child;
  parent.SetProcessorNumber(src_proc);
  child.SetProcessorNumber(dst_proc);
  parent.SetGridID(10);
  child.SetGridID(20);

  int pdims[3] = {10, 10, 10};
  int cdims[3] = {14, 10, 10};
  FLOAT pleft[3] = {0.0, 0.0, 0.0};
  FLOAT pright[3] = {1.0, 1.0, 1.0};
  FLOAT cleft[3] = {0.5, 0.0, 0.0};
  FLOAT cright[3] = {1.0, 1.0, 1.0};
  parent.PrepareGrid(3, pdims, pleft, pright, 0);
  child.PrepareGrid(3, cdims, cleft, cright, 0);

  int ftypes[1] = {Density};
  if (MyProcessorNumber == src_proc) {
    REQUIRE(parent.AddFields(ftypes, 1) != FAIL);
    parent.AllocateNewParticles(2);
    parent.SetNumberOfParticles(2);
    // Explicit per-axis coordinates for particle 0 (stays on parent) and particle 1 (moves to child):
    parent.GetParticlePositionHost(0)[0] = FLOAT(0.25);
    parent.GetParticlePositionHost(1)[0] = FLOAT(0.5);
    parent.GetParticlePositionHost(2)[0] = FLOAT(0.5);
    parent.GetParticlePositionHost(0)[1] = FLOAT(0.75);
    parent.GetParticlePositionHost(1)[1] = FLOAT(0.5);
    parent.GetParticlePositionHost(2)[1] = FLOAT(0.5);
    for (int i = 0; i < 2; ++i) {
      for (int d = 0; d < 3; ++d) {
        parent.GetParticleVelocityHost(d)[i] = Real(0.0);
      }
      parent.GetParticleMassHost()[i] = Real((i == 0) ? 10.0 : 20.0);
      parent.GetParticleNumberHost()[i] = PINT(5001 + i);
      parent.GetParticleTypeHost()[i] = PARTICLE_TYPE_SINGLE_STAR;
      parent.GetParticleAttributeHost(0)[i] = Real(0.0);
      parent.GetParticleAttributeHost(1)[i] = Real(10.0);
      parent.GetParticleAttributeHost(2)[i] = Real(0.01);
    }
  }
  if (MyProcessorNumber == dst_proc) {
    REQUIRE(child.AddFields(ftypes, 1) != FAIL);
  }

  HierarchyEntry he_parent{}, he_child{};
  he_parent.GridData = &parent;
  he_parent.NextGridNextLevel = &he_child;
  he_child.GridData = &child;
  he_child.ParentGrid = &he_parent;

  LevelHierarchyEntry le_parent{}, le_child{};
  le_parent.GridData = &parent;
  le_parent.GridHierarchyEntry = &he_parent;
  le_child.GridData = &child;
  le_child.GridHierarchyEntry = &he_child;
  LevelHierarchyEntry *larr[MAX_DEPTH_OF_HIERARCHY] = {nullptr};
  larr[0] = &le_parent;
  larr[1] = &le_child;

  TopGridData meta{};
  meta.TopGridRank = 3;
  for (int d = 0; d < 3; ++d) {
    DomainLeftEdge[d] = FLOAT(0.0);
    DomainRightEdge[d] = FLOAT(1.0);
    DomainLeftBoundaryCondition[d] = periodic;
    DomainRightBoundaryCondition[d] = periodic;
    meta.TopGridDims[d] = 4;
    meta.LeftFaceBoundaryCondition[d] = periodic;
    meta.RightFaceBoundaryCondition[d] = periodic;
  }
  MaximumRefinementLevel = 1;

  store.initialize(3, NumberOfParticleAttributes);
  store.ingest_hierarchy(larr, 0);

  if (MyProcessorNumber == src_proc) {
    const FLOAT p0[3] = {FLOAT(0.25), FLOAT(0.5), FLOAT(0.5)};
    const FLOAT p1[3] = {FLOAT(0.75), FLOAT(0.5), FLOAT(0.5)};
    const Real v0[3] = {Real(0.0), Real(0.0), Real(0.0)};
    const FLOAT acc_t[3] = {FLOAT(0.1), FLOAT(0.3), FLOAT(0.9)};
    const Real acc_r[3] = {Real(1.5), Real(2.5), Real(3.5)};
    Star s0, s1;
    s0.LoadFromPODFields(&parent, PINT(5001), PopIII, 0, 0, 10, p0, v0, v0, v0, Real(10.0),
                         Real(10.0), Real(0.0), Real(0.0), Real(0.0), Real(10.0), Real(0.01),
                         Real(0.0), Real(0.0), false, 0, nullptr, nullptr);
    s1.LoadFromPODFields(&parent, PINT(5002), PopIII, 0, 0, 10, p1, v0, v0, v0, Real(20.0),
                         Real(20.0), Real(0.0), Real(0.0), Real(0.0), Real(10.0), Real(0.01),
                         Real(0.0), Real(0.0), false, 3, acc_t, acc_r);
    star_table.upsert_from_star(s0);
    star_table.upsert_from_star(s1);
  }
  star_table.rebuild_csr_partition(larr);

  REQUIRE(enzo::particles::RebinAndMigrateRankParticles(larr, &meta, 0) == SUCCESS);

  if (src_proc != dst_proc) {
    if (MyProcessorNumber == src_proc) {
      REQUIRE(star_table.num_local_stars() == 1);
      REQUIRE(star_table.find_index_by_id(PINT(5001)) >= 0);
      REQUIRE(star_table.find_index_by_id(PINT(5002)) < 0);
    }
    if (MyProcessorNumber == dst_proc) {
      REQUIRE(star_table.num_local_stars() == 1);
      const int idx = star_table.find_index_by_id(PINT(5002));
      REQUIRE(idx >= 0);
      Star migrated;
      star_table.record_to_star(idx, migrated);
      REQUIRE(migrated.ReturnLevel() == 1);
      REQUIRE(migrated.ReturnGridID() == 20);
      REQUIRE(migrated.GetNumAccretions() == 3);
      REQUIRE(std::abs(migrated.GetAccretionRatePtr()[2] - Real(3.5)) < Real(1e-5));
    }
  } else {
    REQUIRE(star_table.num_local_stars() == 2);
    const int idx0 = star_table.find_index_by_id(PINT(5001));
    const int idx1 = star_table.find_index_by_id(PINT(5002));
    REQUIRE(idx0 >= 0 && idx1 >= 0);
    REQUIRE(star_table.records()[static_cast<std::size_t>(idx0)].level == 0);
    REQUIRE(star_table.records()[static_cast<std::size_t>(idx1)].level == 1);
    REQUIRE(star_table.records()[static_cast<std::size_t>(idx1)].grid_id == 20);
  }

  // Repeated rebin when all ranks are already converged must stay deadlock-free across all ranks.
  REQUIRE(enzo::particles::RebinAndMigrateRankParticles(larr, &meta, 0) == SUCCESS);

  star_table.clear();
  store.shutdown();
  NumberOfParticleAttributes = saved_natr;
#ifdef USE_MPI
  MPI_Barrier(MPI_COMM_WORLD);
#endif
}

}  // namespace

int main([[maybe_unused]] int argc, [[maybe_unused]] char **argv) {
#ifdef USE_MPI
  MPI_Init(&argc, &argv);
  int rank = 0, nprocs = 1;
  MPI_Comm_rank(MPI_COMM_WORLD, &rank);
  MPI_Comm_size(MPI_COMM_WORLD, &nprocs);
  MyProcessorNumber = static_cast<int>(rank);
  NumberOfProcessors = static_cast<int>(nprocs);
#else
  MyProcessorNumber = 0;
  NumberOfProcessors = 1;
#endif

  enzo::target::initialize_device_runtime(0);
  InitMinimalEnzoGlobals();

  char ss_name[] = "SmartStar";
  EnableActiveParticleType(ss_name);

  TestSchaererLifetimeClamping();
  TestConvergentMassFlowGauss();
#ifndef ENZO_NO_HDF5
  TestHDF5VectorHandlerRoundTrip();
#endif
  TestCommunicationSendActiveParticles();
  TestStarAccreteCompactionAndSolarMass();
  TestUnalignedParticleAttributeHandler();
  TestMoveSubgridActiveParticles();
  TestMoveSubgridStarsMultiRank();
#ifndef ENZO_NO_HDF5
  TestWriteDataCubesMultiRank();
#endif

  if (MyProcessorNumber == ROOT_PROCESSOR) {
    std::printf("test_smartstar_and_ap_transfer PASSED (nprocs=%d)\n",
                static_cast<int>(NumberOfProcessors));
  }

#ifdef USE_MPI
  MPI_Finalize();
#endif
  return 0;
}
