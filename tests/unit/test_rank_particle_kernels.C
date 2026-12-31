/***********************************************************************
/
/  UNIT & MULTI-RANK MPI/GPU TEST SUITE: PR 10C RANKPARTICLEKERNELS
/
/  Covers (at 1, 2, and 4 MPI ranks on CPU & discrete GPU):
/    1. Store-backed ParticleAcceleration SoA views, InterpolateRankParticleAccelerationsLevel,
/       and AdvanceRankParticlesLevel (level isolation & analytical KDK parity)
/    2. DepositRankParticlesToLevel across 3 AMR levels with local + cross-rank
/       descendant SparseExchangeNBX sub-box reduction vs. exact per-grid CIC reference
/    3. DepositRankParticleFlaggingLevel (Method 4 + Method 8, 1-bit GPU PMFF
/       bitmask cache, and !AllLocal static-subgrid SparseExchangeNBX reduction)
/    4. ComputeRankParticleCflTimestepLevel (exact N_level reduction + tombstone skip)
/    5. Direct GPU/CPU RunNormalStarFormationDevice -> DeviceAppendRecordPOD ->
/       RunNormalStarFeedbackAppendedDevice -> SpliceAppendsIntoDeviceStore ->
/       zero-D2H-bounce SetNewParticleIndex + MHD 0.5*B^2 invariance
/
************************************************************************/

#ifdef USE_MPI
#include <mpi.h>
#endif

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>

#define DEFINE_STORAGE
#include "EnzoTiming.h"
#include "ErrorExceptions.h"
#include "performance.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "units.h"
#include "flowdefs.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "TopGridData.h"
#include "Hierarchy.h"
#include "LevelHierarchy.h"
#include "CosmologyParameters.h"
#include "Star.h"
#include "StarParticleData.h"
#include "communication.h"
#include "CommunicationUtilities.h"
#include "EventHooks.h"
#include "DebugTools.h"
#undef DEFINE_STORAGE
#undef EXTERN

#include "EnzoCICPrimitives.h"
#include "EnzoDevicePool.h"
#include "EnzoTarget.h"
#include "EnzoTraits.h"
#include "mpi/EnzoMpi.h"
#include "particles/RankParticleKernels.h"
#include "particles/RankParticleRebin.h"
#include "particles/RankParticleStore.h"
#include "phys_constants.h"
#include "star/StarFeedbackKernels.h"

int SetDefaultGlobalValues(TopGridData &MetaData);
int InitializeCosmologyTable();
int CosmologyComputeTimeFromRedshift(FLOAT Redshift, FLOAT *TimeCodeUnits);

void my_exit(int status) {
  std::exit(status);
}

#define CHECK(cond)                                                                 \
  do {                                                                              \
    if (!(cond)) {                                                                  \
      std::fprintf(stderr, "[rank %d] CHECK FAILED at %s:%d: %s\n",                 \
                   static_cast<int>(MyProcessorNumber), __FILE__, __LINE__, #cond); \
      std::abort();                                                                 \
    }                                                                               \
  } while (0)

namespace {

constexpr Real kTol = (sizeof(Real) == 4) ? Real(2.0e-5) : Real(1.0e-11);

void seed_grid_particles(grid &g, int np, Coord x0, Coord x1, Coord y0, Coord y1, Coord z0,
                         Coord z1, Real mass_val, PINT id_base) {
  g.AllocateNewParticles(np);
  g.SetNumberOfParticles(np);
  Coord *px = g.GetParticlePositionHost(0);
  Coord *py = g.GetParticlePositionHost(1);
  Coord *pz = g.GetParticlePositionHost(2);
  Real *vx = g.GetParticleVelocityHost(0);
  Real *vy = g.GetParticleVelocityHost(1);
  Real *vz = g.GetParticleVelocityHost(2);
  Real *pm = g.GetParticleMassHost();
  PINT *pid = g.GetParticleNumberHost();
  int *pt = g.GetParticleTypeHost();
  for (int i = 0; i < np; ++i) {
    const Coord f0 = (Coord((i * 7 + 3) % np) + Coord(0.5)) / Coord(np);
    const Coord f1 = (Coord((i * 11 + 5) % np) + Coord(0.5)) / Coord(np);
    const Coord f2 = (Coord((i * 13 + 1) % np) + Coord(0.5)) / Coord(np);
    px[i] = x0 + f0 * (x1 - x0);
    py[i] = y0 + f1 * (y1 - y0);
    pz[i] = z0 + f2 * (z1 - z0);
    vx[i] = Real(0.15) * Real((i % 5) - 2);
    vy[i] = Real(-0.10) * Real((i % 7) - 3);
    vz[i] = Real(0.20) * Real((i % 3) - 1);
    pm[i] = mass_val * (Real(1.0) + Real(0.05) * Real(i % 4));
    pid[i] = id_base + static_cast<PINT>(i);
    pt[i] = PARTICLE_TYPE_DARK_MATTER;
    for (int a = 0; a < NumberOfParticleAttributes; ++a) {
      if (g.GetParticleAttributeHost(a) != NULL) {
        g.GetParticleAttributeHost(a)[i] = Real(0.0);
      }
    }
  }
}

// ============================================================================
// Subtest 1: Store-backed ParticleAcceleration, Interpolate, & Advance
// ============================================================================

void test_accel_interpolate_and_advance() {
  auto &store = enzo::particles::RankParticleStore::instance();
  store.shutdown();

  ComovingCoordinates = 0;
  SelfGravity = 1;
  ComputePotential = 0;
  TracerParticleOn = 0;
  ProblemType = 0;

  const int ngh = NumberOfGhostZones;
  int dims0[3] = {8 + 2 * ngh, 16 + 2 * ngh, 16 + 2 * ngh};
  int dims1[3] = {8 + 2 * ngh, 8 + 2 * ngh, 8 + 2 * ngh};
  const int p1 = (NumberOfProcessors > 1) ? 1 : 0;

  grid g0a, g0b, g1a;
  g0a.SetProcessorNumber(0);
  g0b.SetProcessorNumber(p1);
  g1a.SetProcessorNumber(0);

  FLOAT l0a[3] = {FLOAT(0.0), FLOAT(0.0), FLOAT(0.0)};
  FLOAT r0a[3] = {FLOAT(0.5), FLOAT(1.0), FLOAT(1.0)};
  FLOAT l0b[3] = {FLOAT(0.5), FLOAT(0.0), FLOAT(0.0)};
  FLOAT r0b[3] = {FLOAT(1.0), FLOAT(1.0), FLOAT(1.0)};
  FLOAT l1a[3] = {FLOAT(0.125), FLOAT(0.25), FLOAT(0.25)};
  FLOAT r1a[3] = {FLOAT(0.375), FLOAT(0.50), FLOAT(0.50)};

  g0a.PrepareGrid(3, dims0, l0a, r0a, 0);
  g0b.PrepareGrid(3, dims0, l0b, r0b, 0);
  g1a.PrepareGrid(3, dims1, l1a, r1a, 0);

  const Real dt0 = Real(0.04);
  const Real dt1 = Real(0.02);
  g0a.SetTimeStep(dt0);
  g0b.SetTimeStep(dt0);
  g1a.SetTimeStep(dt1);
  g0a.SetGravityParameters(TopGridPeriodic);
  g0b.SetGravityParameters(TopGridPeriodic);
  g1a.SetGravityParameters(SubGridIsolated);
  CHECK(g0a.InitializeGravitatingMassField(RefineBy) == SUCCESS);
  CHECK(g0b.InitializeGravitatingMassField(RefineBy) == SUCCESS);
  CHECK(g1a.InitializeGravitatingMassField(RefineBy) == SUCCESS);

  if (MyProcessorNumber == 0) {
    seed_grid_particles(g0a, 24, FLOAT(0.08), FLOAT(0.42), FLOAT(0.15), FLOAT(0.85), FLOAT(0.15),
                        FLOAT(0.85), Real(1.0), 100);
    seed_grid_particles(g1a, 16, FLOAT(0.16), FLOAT(0.34), FLOAT(0.28), FLOAT(0.46), FLOAT(0.28),
                        FLOAT(0.46), Real(8.0), 500);
  }
  if (MyProcessorNumber == p1) {
    seed_grid_particles(g0b, 20, FLOAT(0.58), FLOAT(0.92), FLOAT(0.15), FLOAT(0.85), FLOAT(0.15),
                        FLOAT(0.85), Real(1.0), 300);
  }

  // Populate linear analytical AccelerationField on owned L0 grids:
  //   ax(x,y,z) = 1.5 + 2.0*x - 0.5*y + 0.25*z
  //   ay(x,y,z) = -0.8 + 0.4*x + 1.2*y - 0.6*z
  //   az(x,y,z) = 0.3 - 0.7*x + 0.5*y + 1.1*z
  auto fill_linear_accel = [](grid &g) {
    if (g.ReturnProcessorNumber() != MyProcessorNumber) {
      return;
    }
    const int sz = g.GetGridSize();
    g.AllocateAccelSlab(sz, true);
    const int d0 = g.GetGridDimension(0);
    const int d1 = g.GetGridDimension(1);
    const int d2 = g.GetGridDimension(2);
    const FLOAT cw = g.GetCellWidthSafe(0);
    const FLOAT ox = g.GetCellLeftEdgeOrigin(0);
    const FLOAT oy = g.GetCellLeftEdgeOrigin(1);
    const FLOAT oz = g.GetCellLeftEdgeOrigin(2);
    Real *ax = g.GetAccelerationFieldHost(0);
    Real *ay = g.GetAccelerationFieldHost(1);
    Real *az = g.GetAccelerationFieldHost(2);
    for (int k = 0; k < d2; ++k) {
      const Real zc = static_cast<Real>(oz + (FLOAT(k) + FLOAT(0.5)) * cw);
      for (int j = 0; j < d1; ++j) {
        const Real yc = static_cast<Real>(oy + (FLOAT(j) + FLOAT(0.5)) * cw);
        for (int i = 0; i < d0; ++i) {
          const Real xc = static_cast<Real>(ox + (FLOAT(i) + FLOAT(0.5)) * cw);
          const int idx = (k * d1 + j) * d0 + i;
          ax[idx] = Real(1.5) + Real(2.0) * xc - Real(0.5) * yc + Real(0.25) * zc;
          ay[idx] = Real(-0.8) + Real(0.4) * xc + Real(1.2) * yc - Real(0.6) * zc;
          az[idx] = Real(0.3) - Real(0.7) * xc + Real(0.5) * yc + Real(1.1) * zc;
        }
      }
    }
  };
  fill_linear_accel(g0a);
  fill_linear_accel(g0b);

  HierarchyEntry he0a{}, he0b{}, he1a{};
  he0a.GridData = &g0a;
  he0a.NextGridThisLevel = &he0b;
  he0a.NextGridNextLevel = &he1a;
  he0b.GridData = &g0b;
  he1a.GridData = &g1a;
  he1a.ParentGrid = &he0a;

  LevelHierarchyEntry le0a{}, le0b{}, le1a{};
  le0a.GridData = &g0a;
  le0a.GridHierarchyEntry = &he0a;
  le0a.NextGridThisLevel = &le0b;
  le0b.GridData = &g0b;
  le0b.GridHierarchyEntry = &he0b;
  le1a.GridData = &g1a;
  le1a.GridHierarchyEntry = &he1a;

  LevelHierarchyEntry *LevelArray[MAX_DEPTH_OF_HIERARCHY] = {nullptr};
  LevelArray[0] = &le0a;
  LevelArray[1] = &le1a;

  store.initialize(3, NumberOfParticleAttributes);
  store.ingest_hierarchy(LevelArray, 0);

  // Snapshot initial kinematics on L0 and L1.
  std::vector<Coord> init_l1_x;
  if (MyProcessorNumber == 0) {
    init_l1_x.assign(g1a.GetParticlePositionHost(0),
                     g1a.GetParticlePositionHost(0) + g1a.ReturnNumberOfParticles());
  }

  grid *l0_grids[2] = {&g0a, &g0b};
  HierarchyEntry *l0_hes[2] = {&he0a, &he0b};

  CHECK(enzo::particles::InterpolateRankParticleAccelerationsLevel(l0_grids, 2, 0,
                                                                   DIFFERENCE_TYPE_NORMAL));

  for (grid *g : l0_grids) {
    if (g->ReturnProcessorNumber() != MyProcessorNumber) {
      continue;
    }
    CHECK(g->IsStoreBackedParticleAccelSlice());
    // Sync read-only to verify analytical trilinear gather at x + 0.5*dt*v without invalidating GPU.
    g->RequireOnHost(enzo::target::kParticles | enzo::target::kParticleAccel,
                     enzo::target::AccessMode::kReadOnly);
    const int np = g->ReturnNumberOfParticles();
    std::vector<Coord> x0(g->GetParticlePositionHost(0), g->GetParticlePositionHost(0) + np);
    std::vector<Coord> y0(g->GetParticlePositionHost(1), g->GetParticlePositionHost(1) + np);
    std::vector<Coord> z0(g->GetParticlePositionHost(2), g->GetParticlePositionHost(2) + np);
    std::vector<Real> vx0(g->GetParticleVelocityHost(0), g->GetParticleVelocityHost(0) + np);
    std::vector<Real> vy0(g->GetParticleVelocityHost(1), g->GetParticleVelocityHost(1) + np);
    std::vector<Real> vz0(g->GetParticleVelocityHost(2), g->GetParticleVelocityHost(2) + np);
    for (int i = 0; i < np; ++i) {
      const Real xh = static_cast<Real>(x0[i]) + Real(0.5) * dt0 * vx0[i];
      const Real yh = static_cast<Real>(y0[i]) + Real(0.5) * dt0 * vy0[i];
      const Real zh = static_cast<Real>(z0[i]) + Real(0.5) * dt0 * vz0[i];
      const Real eax = Real(1.5) + Real(2.0) * xh - Real(0.5) * yh + Real(0.25) * zh;
      const Real eay = Real(-0.8) + Real(0.4) * xh + Real(1.2) * yh - Real(0.6) * zh;
      const Real eaz = Real(0.3) - Real(0.7) * xh + Real(0.5) * yh + Real(1.1) * zh;
      CHECK(std::abs(g->GetParticleAccelerationHost(0)[i] - eax) < kTol);
      CHECK(std::abs(g->GetParticleAccelerationHost(1)[i] - eay) < kTol);
      CHECK(std::abs(g->GetParticleAccelerationHost(2)[i] - eaz) < kTol);
    }
  }

  // Snapshot pre-advance L0 kinematics for KDK check.
  struct KinSnap {
    std::vector<Coord> x, y, z;
    std::vector<Real> vx, vy, vz, ax, ay, az;
  };
  KinSnap snap[2];
  for (int gi = 0; gi < 2; ++gi) {
    grid *g = l0_grids[gi];
    if (g->ReturnProcessorNumber() != MyProcessorNumber) {
      continue;
    }
    const int np = g->ReturnNumberOfParticles();
    snap[gi].x.assign(g->GetParticlePositionHost(0), g->GetParticlePositionHost(0) + np);
    snap[gi].y.assign(g->GetParticlePositionHost(1), g->GetParticlePositionHost(1) + np);
    snap[gi].z.assign(g->GetParticlePositionHost(2), g->GetParticlePositionHost(2) + np);
    snap[gi].vx.assign(g->GetParticleVelocityHost(0), g->GetParticleVelocityHost(0) + np);
    snap[gi].vy.assign(g->GetParticleVelocityHost(1), g->GetParticleVelocityHost(1) + np);
    snap[gi].vz.assign(g->GetParticleVelocityHost(2), g->GetParticleVelocityHost(2) + np);
    snap[gi].ax.assign(g->GetParticleAccelerationHost(0), g->GetParticleAccelerationHost(0) + np);
    snap[gi].ay.assign(g->GetParticleAccelerationHost(1), g->GetParticleAccelerationHost(1) + np);
    snap[gi].az.assign(g->GetParticleAccelerationHost(2), g->GetParticleAccelerationHost(2) + np);
  }

  CHECK(enzo::particles::AdvanceRankParticlesLevel(l0_hes, 2, 0));
  if (enzo::target::gpu_active() && !enzo::target::unified_memory_compiled()) {
    const int l0_np = (MyProcessorNumber == 0 ? 24 : 0) + (MyProcessorNumber == p1 ? 20 : 0);
    if (l0_np > 0) {
      CHECK(store.level_residency(0) == enzo::target::Residency::kDeviceValid);
    }
  }

  for (int gi = 0; gi < 2; ++gi) {
    grid *g = l0_grids[gi];
    if (g->ReturnProcessorNumber() != MyProcessorNumber) {
      continue;
    }
    g->RequireOnHost(enzo::target::kParticles, enzo::target::AccessMode::kReadOnly);
    const int np = g->ReturnNumberOfParticles();
    for (int i = 0; i < np; ++i) {
      const Real vxh = snap[gi].vx[i] + Real(0.5) * dt0 * snap[gi].ax[i];
      const Real vyh = snap[gi].vy[i] + Real(0.5) * dt0 * snap[gi].ay[i];
      const Real vzh = snap[gi].vz[i] + Real(0.5) * dt0 * snap[gi].az[i];
      const Coord ex = snap[gi].x[i] + static_cast<Coord>(vxh * dt0);
      const Coord ey = snap[gi].y[i] + static_cast<Coord>(vyh * dt0);
      const Coord ez = snap[gi].z[i] + static_cast<Coord>(vzh * dt0);
      const Real evx = vxh + Real(0.5) * dt0 * snap[gi].ax[i];
      const Real evy = vyh + Real(0.5) * dt0 * snap[gi].ay[i];
      const Real evz = vzh + Real(0.5) * dt0 * snap[gi].az[i];
      CHECK(std::abs(static_cast<Real>(g->GetParticlePositionHost(0)[i] - ex)) < kTol);
      CHECK(std::abs(static_cast<Real>(g->GetParticlePositionHost(1)[i] - ey)) < kTol);
      CHECK(std::abs(static_cast<Real>(g->GetParticlePositionHost(2)[i] - ez)) < kTol);
      CHECK(std::abs(g->GetParticleVelocityHost(0)[i] - evx) < kTol);
      CHECK(std::abs(g->GetParticleVelocityHost(1)[i] - evy) < kTol);
      CHECK(std::abs(g->GetParticleVelocityHost(2)[i] - evz) < kTol);
    }
    g->DeleteParticleAcceleration();
    CHECK(!g->IsStoreBackedParticleAccelSlice());
  }

  // Verify L1 particles were untouched when advancing L0.
  if (MyProcessorNumber == 0) {
    g1a.RequireOnHost(enzo::target::kParticles, enzo::target::AccessMode::kReadOnly);
    for (int i = 0; i < g1a.ReturnNumberOfParticles(); ++i) {
      CHECK(g1a.GetParticlePositionHost(0)[i] == init_l1_x[static_cast<std::size_t>(i)]);
    }
  }
}

// ============================================================================
// Subtest 2: DepositRankParticlesToLevel (3-level local + cross-rank NBX)
// ============================================================================

void test_deposit_rank_particles_multilevel_nbx() {
  auto &store = enzo::particles::RankParticleStore::instance();
  store.shutdown();

  ComovingCoordinates = 0;
  SelfGravity = 1;
  ParticleSubgridDepositMode = CIC_DEPOSIT;
  DepositPositionsParticleSmoothRadius = Real(0.0);

  const int ngh = NumberOfGhostZones;
  int dims[3] = {16 + 2 * ngh, 16 + 2 * ngh, 16 + 2 * ngh};
  int cdims[3] = {8 + 2 * ngh, 8 + 2 * ngh, 8 + 2 * ngh};
  const int p1 = (NumberOfProcessors > 1) ? 1 : 0;
  const int p2 = (NumberOfProcessors > 2) ? 2 : p1;

  grid g_l0, g_l1_loc, g_l1_rem, g_l2_rem, g_ref;
  g_l0.SetProcessorNumber(0);
  g_l1_loc.SetProcessorNumber(0);
  g_l1_rem.SetProcessorNumber(p1);
  g_l2_rem.SetProcessorNumber(p2);
  g_ref.SetProcessorNumber(0);

  FLOAT l0_le[3] = {FLOAT(0.0), FLOAT(0.0), FLOAT(0.0)};
  FLOAT l0_re[3] = {FLOAT(1.0), FLOAT(1.0), FLOAT(1.0)};
  FLOAT l1a_le[3] = {FLOAT(0.125), FLOAT(0.125), FLOAT(0.125)};
  FLOAT l1a_re[3] = {FLOAT(0.375), FLOAT(0.375), FLOAT(0.375)};
  FLOAT l1b_le[3] = {FLOAT(0.50), FLOAT(0.50), FLOAT(0.50)};
  FLOAT l1b_re[3] = {FLOAT(0.75), FLOAT(0.75), FLOAT(0.75)};
  FLOAT l2_le[3] = {FLOAT(0.5625), FLOAT(0.5625), FLOAT(0.5625)};
  FLOAT l2_re[3] = {FLOAT(0.6875), FLOAT(0.6875), FLOAT(0.6875)};

  g_l0.PrepareGrid(3, dims, l0_le, l0_re, 0);
  g_ref.PrepareGrid(3, dims, l0_le, l0_re, 0);
  g_l1_loc.PrepareGrid(3, cdims, l1a_le, l1a_re, 0);
  g_l1_rem.PrepareGrid(3, cdims, l1b_le, l1b_re, 0);
  g_l2_rem.PrepareGrid(3, cdims, l2_le, l2_re, 0);

  g_l0.SetGravityParameters(TopGridPeriodic);
  g_ref.SetGravityParameters(TopGridPeriodic);
  g_l0.SetTimeStep(Real(0.04));
  g_l1_loc.SetTimeStep(Real(0.02));
  g_l1_rem.SetTimeStep(Real(0.02));
  g_l2_rem.SetTimeStep(Real(0.01));

  if (MyProcessorNumber == 0) {
    seed_grid_particles(g_l0, 20, FLOAT(0.1), FLOAT(0.9), FLOAT(0.1), FLOAT(0.9), FLOAT(0.1),
                        FLOAT(0.9), Real(1.0), 1);
    seed_grid_particles(g_l1_loc, 12, FLOAT(0.18), FLOAT(0.32), FLOAT(0.18), FLOAT(0.32),
                        FLOAT(0.18), FLOAT(0.32), Real(8.0), 101);
  }
  if (MyProcessorNumber == p1) {
    seed_grid_particles(g_l1_rem, 14, FLOAT(0.54), FLOAT(0.71), FLOAT(0.54), FLOAT(0.71),
                        FLOAT(0.54), FLOAT(0.71), Real(8.0), 201);
  }
  if (MyProcessorNumber == p2) {
    seed_grid_particles(g_l2_rem, 10, FLOAT(0.58), FLOAT(0.67), FLOAT(0.58), FLOAT(0.67),
                        FLOAT(0.58), FLOAT(0.67), Real(64.0), 301);
  }

  // Also construct an identical single-rank analytical CIC reference on Rank 0!
  if (MyProcessorNumber == 0) {
    CHECK(g_ref.InitializeGravitatingMassFieldParticles(RefineBy) == SUCCESS);
    const int gmf_sz = g_ref.ReturnGravitatingMassFieldParticlesDimension(0) *
                       g_ref.ReturnGravitatingMassFieldParticlesDimension(1) *
                       g_ref.ReturnGravitatingMassFieldParticlesDimension(2);
    g_ref.EnsureGravMassParticlesSlab(gmf_sz, true);
    Real *ref_field = g_ref.GetGravitatingMassFieldParticlesHost();
    const int gmf_dim[3] = {g_ref.ReturnGravitatingMassFieldParticlesDimension(0),
                            g_ref.ReturnGravitatingMassFieldParticlesDimension(1),
                            g_ref.ReturnGravitatingMassFieldParticlesDimension(2)};
    const FLOAT gmf_le[3] = {g_ref.ReturnGravitatingMassFieldParticlesLeftEdge(0),
                             g_ref.ReturnGravitatingMassFieldParticlesLeftEdge(1),
                             g_ref.ReturnGravitatingMassFieldParticlesLeftEdge(2)};
    const FLOAT cs = g_ref.GetCellWidthSafe(0);

    auto dep_ref = [&](int np, Coord x0, Coord x1, Coord y0, Coord y1, Coord z0, Coord z1,
                       Real mass_val, Real mfac) {
      grid tmp;
      tmp.SetProcessorNumber(0);
      tmp.PrepareGrid(3, cdims, l0_le, l0_re, 0);
      seed_grid_particles(tmp, np, x0, x1, y0, y1, z0, z1, mass_val, 1);
      const enzo::cic::DepositParams dp = enzo::cic::make_deposit_params(
          3, gmf_dim, gmf_le, cs, cs, Real(0.02), mfac, false, Real(0.0), false);
      for (int i = 0; i < np; ++i) {
        enzo::cic::deposit_particle_nd<false>(
            tmp.GetParticlePositionHost(0)[i], tmp.GetParticlePositionHost(1)[i],
            tmp.GetParticlePositionHost(2)[i], tmp.GetParticleVelocityHost(0)[i],
            tmp.GetParticleVelocityHost(1)[i], tmp.GetParticleVelocityHost(2)[i],
            tmp.GetParticleMassHost()[i], dp, ref_field);
      }
    };
    dep_ref(20, FLOAT(0.1), FLOAT(0.9), FLOAT(0.1), FLOAT(0.9), FLOAT(0.1), FLOAT(0.9), Real(1.0),
            Real(1.0));
    dep_ref(12, FLOAT(0.18), FLOAT(0.32), FLOAT(0.18), FLOAT(0.32), FLOAT(0.18), FLOAT(0.32),
            Real(8.0), Real(0.125));
    dep_ref(14, FLOAT(0.54), FLOAT(0.71), FLOAT(0.54), FLOAT(0.71), FLOAT(0.54), FLOAT(0.71),
            Real(8.0), Real(0.125));
    dep_ref(10, FLOAT(0.58), FLOAT(0.67), FLOAT(0.58), FLOAT(0.67), FLOAT(0.58), FLOAT(0.67),
            Real(64.0), Real(0.015625));
  }

  HierarchyEntry he0{}, he1a{}, he1b{}, he2{};
  he0.GridData = &g_l0;
  he0.NextGridNextLevel = &he1a;
  he1a.GridData = &g_l1_loc;
  he1a.ParentGrid = &he0;
  he1a.NextGridThisLevel = &he1b;
  he1b.GridData = &g_l1_rem;
  he1b.ParentGrid = &he0;
  he1b.NextGridNextLevel = &he2;
  he2.GridData = &g_l2_rem;
  he2.ParentGrid = &he1b;

  LevelHierarchyEntry le0{}, le1a{}, le1b{}, le2{};
  le0.GridData = &g_l0;
  le0.GridHierarchyEntry = &he0;
  le1a.GridData = &g_l1_loc;
  le1a.GridHierarchyEntry = &he1a;
  le1a.NextGridThisLevel = &le1b;
  le1b.GridData = &g_l1_rem;
  le1b.GridHierarchyEntry = &he1b;
  le2.GridData = &g_l2_rem;
  le2.GridHierarchyEntry = &he2;

  LevelHierarchyEntry *LevelArray[MAX_DEPTH_OF_HIERARCHY] = {nullptr};
  LevelArray[0] = &le0;
  LevelArray[1] = &le1a;
  LevelArray[2] = &le2;

  store.initialize(3, NumberOfParticleAttributes);
  store.ingest_hierarchy(LevelArray, 0);

  HierarchyEntry *l0_arr[1] = {&he0};
  CHECK(enzo::particles::DepositRankParticlesToLevel(l0_arr, 0, 1, 0, FLOAT(0.02)));

  if (MyProcessorNumber == 0) {
    g_l0.RequireOnHost(enzo::target::kGravMassParticles, enzo::target::AccessMode::kReadOnly);
    const Real *got = g_l0.GetGravitatingMassFieldParticlesHost();
    const Real *ref = g_ref.GetGravitatingMassFieldParticlesHost();
    const int gmf_sz = g_l0.ReturnGravitatingMassFieldParticlesDimension(0) *
                       g_l0.ReturnGravitatingMassFieldParticlesDimension(1) *
                       g_l0.ReturnGravitatingMassFieldParticlesDimension(2);
    double sum_got = 0.0;
    double sum_ref = 0.0;
    for (int c = 0; c < gmf_sz; ++c) {
      sum_got += static_cast<double>(got[c]);
      sum_ref += static_cast<double>(ref[c]);
      CHECK(std::abs(got[c] - ref[c]) < Real(10.0) * kTol);
    }
    CHECK(sum_ref > 50.0);
    CHECK(std::abs(sum_got - sum_ref) < 1.0e-4);
  }
}

// ============================================================================
// Subtest 3: DepositRankParticleFlaggingLevel (AllLocal + !AllLocal NBX + MRP)
// ============================================================================

void test_deposit_rank_particle_flagging(TopGridData &base_meta) {
  auto &store = enzo::particles::RankParticleStore::instance();
  store.shutdown();

  TopGridData meta = base_meta;
  CellFlaggingMethod[0] = 4;
  CellFlaggingMethod[1] = 8;
  MinimumMassForRefinement[0] = Real(0.005);
  MinimumMassForRefinementLevelExponent[0] = Real(0.0);
  MustRefineParticlesRefineToLevel = 1;
  MustRefineParticlesMinimumMass = Real(0.0);

  const int ngh = NumberOfGhostZones;
  int dims0[3] = {8 + 2 * ngh, 16 + 2 * ngh, 16 + 2 * ngh};
  const int p1 = (NumberOfProcessors > 1) ? 1 : 0;

  // Test !AllLocal static-subgrid proxy flagging across ranks:
  // Genuine Berger-Rigoutsos AMR topology:
  //   g_l0_a ([0, 0.5]x[0,1]^2 on Rank 0)  -> child g_l1_a ([0.125, 0.375]x[0.25,0.75]^2 on Rank 0)
  //   g_l0_b ([0.5, 1.0]x[0,1]^2 on Rank p1) -> child g_l1_b ([0.625, 0.875]x[0.25,0.75]^2 on Rank 0!)
  int dims1_sub[3] = {8 + 2 * ngh, 16 + 2 * ngh, 16 + 2 * ngh};
  grid g_l0_a, g_l0_b, g_l1_a, g_l1_b;
  g_l0_a.SetProcessorNumber(0);
  g_l0_b.SetProcessorNumber(p1);
  g_l1_a.SetProcessorNumber(0);
  g_l1_b.SetProcessorNumber(0);

  FLOAT l0a[3] = {FLOAT(0.0), FLOAT(0.0), FLOAT(0.0)};
  FLOAT r0a[3] = {FLOAT(0.5), FLOAT(1.0), FLOAT(1.0)};
  FLOAT l0b[3] = {FLOAT(0.5), FLOAT(0.0), FLOAT(0.0)};
  FLOAT r0b[3] = {FLOAT(1.0), FLOAT(1.0), FLOAT(1.0)};
  FLOAT l1a[3] = {FLOAT(0.125), FLOAT(0.25), FLOAT(0.25)};
  FLOAT r1a[3] = {FLOAT(0.375), FLOAT(0.75), FLOAT(0.75)};
  FLOAT l1b[3] = {FLOAT(0.625), FLOAT(0.25), FLOAT(0.25)};
  FLOAT r1b[3] = {FLOAT(0.875), FLOAT(0.75), FLOAT(0.75)};

  g_l0_a.PrepareGrid(3, dims0, l0a, r0a, 0);
  g_l0_b.PrepareGrid(3, dims0, l0b, r0b, 0);
  g_l1_a.PrepareGrid(3, dims1_sub, l1a, r1a, 0);
  g_l1_b.PrepareGrid(3, dims1_sub, l1b, r1b, 0);

  if (MyProcessorNumber == 0) {
    seed_grid_particles(g_l0_a, 8, FLOAT(0.18), FLOAT(0.32), FLOAT(0.30), FLOAT(0.70), FLOAT(0.30),
                        FLOAT(0.70), Real(2.0), 10);
    g_l0_a.GetParticleTypeHost()[0] = PARTICLE_TYPE_MUST_REFINE;
  }
  if (MyProcessorNumber == p1) {
    seed_grid_particles(g_l0_b, 8, FLOAT(0.68), FLOAT(0.82), FLOAT(0.30), FLOAT(0.70), FLOAT(0.30),
                        FLOAT(0.70), Real(2.0), 50);
    g_l0_b.GetParticleTypeHost()[0] = PARTICLE_TYPE_MUST_REFINE;
  }

  HierarchyEntry he0a{}, he0b{}, he1a{}, he1b{};
  he0a.GridData = &g_l0_a;
  he0a.NextGridThisLevel = &he0b;
  he0a.NextGridNextLevel = &he1a;
  he0b.GridData = &g_l0_b;
  he0b.NextGridNextLevel = &he1b;
  he1a.GridData = &g_l1_a;
  he1a.ParentGrid = &he0a;
  he1a.NextGridThisLevel = &he1b;
  he1b.GridData = &g_l1_b;
  he1b.ParentGrid = &he0b;

  LevelHierarchyEntry le0a{}, le0b{}, le1a{}, le1b{};
  le0a.GridData = &g_l0_a;
  le0a.GridHierarchyEntry = &he0a;
  le0a.NextGridThisLevel = &le0b;
  le0b.GridData = &g_l0_b;
  le0b.GridHierarchyEntry = &he0b;
  le1a.GridData = &g_l1_a;
  le1a.GridHierarchyEntry = &he1a;
  le1a.NextGridThisLevel = &le1b;
  le1b.GridData = &g_l1_b;
  le1b.GridHierarchyEntry = &he1b;

  LevelHierarchyEntry *larr_init[MAX_DEPTH_OF_HIERARCHY] = {nullptr};
  larr_init[0] = &le0a;
  store.initialize(3, NumberOfParticleAttributes);
  store.ingest_hierarchy(larr_init, 0);

  // Stage particles locally into L1 static subgrids (keep_local_on_static = true -> proxy slices!).
  LevelHierarchyEntry *larr_both[MAX_DEPTH_OF_HIERARCHY] = {nullptr};
  larr_both[0] = &le0a;
  larr_both[1] = &le1a;
  enzo::particles::RebinOptions opt_static{};
  opt_static.mode = enzo::particles::RebinMode::kFullHierarchy;
  opt_static.keep_local_on_static = true;
  opt_static.sync_remote_counts = false;
  CHECK(enzo::particles::RebinAndMigrateRankParticles(larr_both, &meta, 0, opt_static) == SUCCESS);

  // Now run DepositRankParticleFlaggingLevel on L1 with AllLocal = false!
  CHECK(enzo::particles::DepositRankParticleFlaggingLevel(larr_both, 1, /*ParticleMassMethod=*/0,
                                                          /*MustRefineMethod=*/1,
                                                          /*AllLocal=*/false));
  if (MyProcessorNumber == 0) {
    // Exact analytical total per L1 static subgrid:
    //   8 MRP cells * (1.001 * 0.005) + 8 CIC particles * (avg 1.075 * 16 * (1/32)^3)
    const double expected_per_subgrid = 8.0 * (1.001 * 0.005) + 8.0 * (1.075 * 16.0 / 32768.0);
    for (grid *sg : {&g_l1_a, &g_l1_b}) {
      const Real *pmff = sg->GetParticleMassFlaggingFieldHost();
      CHECK(pmff != nullptr);
      const int gsz = sg->GetGridSize();
      double total_flagged_mass = 0.0;
      int mrp_cells = 0;
      for (int c = 0; c < gsz; ++c) {
        total_flagged_mass += static_cast<double>(pmff[c]);
        if (pmff[c] > Real(0.005)) {
          ++mrp_cells;
        }
      }
      CHECK(std::abs(total_flagged_mass - expected_per_subgrid) <
            static_cast<double>(Real(10.0) * kTol));
      CHECK(mrp_cells == 8);
      sg->DeleteParticleMassFlaggingField();
      sg->ReleaseFlaggingSlab();
    }
  }

  // Migrate to true owner ranks and also verify AllLocal = true (including 1-bit GPU cache path!).
  enzo::particles::RebinOptions opt_owner{};
  opt_owner.mode = enzo::particles::RebinMode::kFullHierarchy;
  opt_owner.keep_local_on_static = false;
  opt_owner.sync_remote_counts = true;
  CHECK(enzo::particles::RebinAndMigrateRankParticles(larr_both, &meta, 0, opt_owner) == SUCCESS);
  CellFlaggingMethod[1] = INT_UNDEFINED;
  CHECK(enzo::particles::DepositRankParticleFlaggingLevel(larr_both, 1, /*ParticleMassMethod=*/0,
                                                          /*MustRefineMethod=*/INT_UNDEFINED,
                                                          /*AllLocal=*/true));
  if (MyProcessorNumber == 0) {
    grid *gptrs[2] = {&g_l1_a, &g_l1_b};
    const std::uint32_t *d_bits = nullptr;
    std::int64_t woff[2] = {-1, -1};
    if (!enzo::particles::TryConsumeRankPMFFBitmask(1, gptrs, 2, d_bits, woff)) {
      for (grid *sg : gptrs) {
        CHECK(sg->GetParticleMassFlaggingFieldHost() != nullptr);
        sg->DeleteParticleMassFlaggingField();
      }
    }
    enzo::particles::ReleaseRankPMFFBitmask();
  }
  CellFlaggingMethod[0] = INT_UNDEFINED;
}

// ============================================================================
// Subtest 4: ComputeRankParticleCflTimestepLevel (exact N_level + tombstone skip)
// ============================================================================

void test_compute_rank_particle_cfl_timestep() {
  auto &store = enzo::particles::RankParticleStore::instance();
  store.shutdown();

  ParticleCourantSafetyNumber = Real(0.8);
  const int ngh = NumberOfGhostZones;
  int dims[3] = {8 + 2 * ngh, 8 + 2 * ngh, 8 + 2 * ngh};
  const int p1 = (NumberOfProcessors > 1) ? 1 : 0;

  grid g0, g1;
  g0.SetProcessorNumber(0);
  g1.SetProcessorNumber(p1);
  FLOAT l0[3] = {FLOAT(0.0), FLOAT(0.0), FLOAT(0.0)};
  FLOAT r0[3] = {FLOAT(0.5), FLOAT(0.5), FLOAT(0.5)};
  FLOAT l1[3] = {FLOAT(0.5), FLOAT(0.0), FLOAT(0.0)};
  FLOAT r1[3] = {FLOAT(1.0), FLOAT(0.5), FLOAT(0.5)};
  g0.PrepareGrid(3, dims, l0, r0, 0);
  g1.PrepareGrid(3, dims, l1, r1, 0);

  if (MyProcessorNumber == 0) {
    seed_grid_particles(g0, 10, FLOAT(0.1), FLOAT(0.4), FLOAT(0.1), FLOAT(0.4), FLOAT(0.1),
                        FLOAT(0.4), Real(1.0), 1);
    g0.GetParticleVelocityHost(1)[3] = Real(-4.0);   // live fastest particle on Rank 0
    g0.GetParticleVelocityHost(0)[7] = Real(100.0);  // will be marked tombstoned!
  }
  if (MyProcessorNumber == p1) {
    seed_grid_particles(g1, 10, FLOAT(0.6), FLOAT(0.9), FLOAT(0.1), FLOAT(0.4), FLOAT(0.1),
                        FLOAT(0.4), Real(1.0), 21);
    g1.GetParticleVelocityHost(2)[5] = Real(5.0);  // live fastest particle on Rank p1
  }

  HierarchyEntry he0{}, he1{};
  he0.GridData = &g0;
  he0.NextGridThisLevel = &he1;
  he1.GridData = &g1;
  LevelHierarchyEntry le0{}, le1{};
  le0.GridData = &g0;
  le0.GridHierarchyEntry = &he0;
  le0.NextGridThisLevel = &le1;
  le1.GridData = &g1;
  le1.GridHierarchyEntry = &he1;
  LevelHierarchyEntry *larr[MAX_DEPTH_OF_HIERARCHY] = {nullptr};
  larr[0] = &le0;

  store.initialize(3, NumberOfParticleAttributes);
  store.ingest_hierarchy(larr, 0);
  if (MyProcessorNumber == 0) {
    // Mark slot 7 deleted without compacting yet to verify kernel skips kDeletedParticleType!
    store.mark_deleted_slot(g0.GetParticleSliceBegin() + 7, nullptr, false);
  }

  HierarchyEntry *arr[2] = {&he0, &he1};
  Real dt_out = Real(0.0);
  const FLOAT a_exp = FLOAT(0.5);
  CHECK(enzo::particles::ComputeRankParticleCflTimestepLevel(arr, 2, 0, a_exp, dt_out));

  // dx = 0.5 / 8 = 0.0625; dx * a_exp = 0.03125.
  // Rank 0 max |v| = 4.0 (or 5.0 when p1 == 0); Rank 1 max |v| = 5.0; ranks >= 2 have 0 particles.
  if (MyProcessorNumber == 0 && p1 != 0) {
    const Real expected = Real(0.8) * Real(0.03125) / Real(4.0);
    CHECK(std::abs(dt_out - expected) < kTol);
  } else if (MyProcessorNumber == p1) {
    const Real expected = Real(0.8) * Real(0.03125) / Real(5.0);
    CHECK(std::abs(dt_out - expected) < kTol);
  } else {
    CHECK(dt_out == static_cast<Real>(huge_number));
  }
}

// ============================================================================
// Subtest 5: Direct GPU Star Formation -> Device Append Splice -> Zero-Bounce ID Sync
// ============================================================================

void test_gpu_star_formation_append_splice_and_id_sync() {
  auto &store = enzo::particles::RankParticleStore::instance();
  store.shutdown();

  const int ngh = NumberOfGhostZones;
  int dims[3] = {6 + 2 * ngh, 6 + 2 * ngh, 6 + 2 * ngh};
  grid g;
  g.SetProcessorNumber(0);
  FLOAT le[3] = {FLOAT(0.0), FLOAT(0.0), FLOAT(0.0)};
  FLOAT re[3] = {FLOAT(1.0), FLOAT(1.0), FLOAT(1.0)};
  g.PrepareGrid(3, dims, le, re, 0);

  int ftypes[10] = {Density,   TotalEnergy, InternalEnergy, Velocity1, Velocity2,
                    Velocity3, Bfield1,     Bfield2,        Bfield3,   Metallicity};
  DualEnergyFormalism = 1;
  HydroMethod = MHD_RK;
  Gamma = Real(5.0 / 3.0);
  Mu = Real(0.6);

  if (MyProcessorNumber == 0) {
    g.AddFields(ftypes, 10);
    const int sz = g.GetGridSize();
    const std::size_t fs = static_cast<std::size_t>(g.GetBaryonFieldStride());
    Real *rho = g.GetBaryonSlabHost() + 0 * fs;
    Real *te = g.GetBaryonSlabHost() + 1 * fs;
    Real *ge = g.GetBaryonSlabHost() + 2 * fs;
    Real *vx = g.GetBaryonSlabHost() + 3 * fs;
    Real *vy = g.GetBaryonSlabHost() + 4 * fs;
    Real *vz = g.GetBaryonSlabHost() + 5 * fs;
    Real *bx = g.GetBaryonSlabHost() + 6 * fs;
    Real *by = g.GetBaryonSlabHost() + 7 * fs;
    Real *bz = g.GetBaryonSlabHost() + 8 * fs;
    Real *met = g.GetBaryonSlabHost() + 9 * fs;
    for (int c = 0; c < sz; ++c) {
      rho[c] = Real(1.0);
      ge[c] = Real(0.01);
      vx[c] = vy[c] = vz[c] = Real(0.0);
      bx[c] = Real(0.3);
      by[c] = Real(-0.4);
      bz[c] = Real(0.5);  // 0.5 * B^2 = 0.25
      te[c] = ge[c] + Real(0.25) / rho[c];
      met[c] = Real(0.02) * rho[c];
    }
    // Create 2 converging high-density star-forming cells inside active interior.
    const int d0 = dims[0], d1 = dims[1];
    auto set_sf_cell = [&](int i, int j, int k) {
      const int c = (k * d1 + j) * d0 + i;
      rho[c] = Real(500.0);
      ge[c] = Real(1.0e-4);
      te[c] = ge[c] + Real(0.25) / rho[c];
      met[c] = Real(0.02) * rho[c];  // metal_dens = 10.0 (Z = 0.02)
      vx[c - 1] = Real(0.2);
      vx[c + 1] = Real(-0.2);
    };
    set_sf_cell(ngh + 1, ngh + 1, ngh + 1);
    set_sf_cell(ngh + 4, ngh + 4, ngh + 4);

    // Seed 6 pre-existing dark matter particles.
    seed_grid_particles(g, 6, FLOAT(0.1), FLOAT(0.9), FLOAT(0.1), FLOAT(0.9), FLOAT(0.1),
                        FLOAT(0.9), Real(2.0), 10);
  }

  HierarchyEntry he{};
  he.GridData = &g;
  LevelHierarchyEntry le_entry{};
  le_entry.GridData = &g;
  le_entry.GridHierarchyEntry = &he;
  LevelHierarchyEntry *larr[MAX_DEPTH_OF_HIERARCHY] = {nullptr};
  larr[0] = &le_entry;

  store.initialize(3, 3);
  store.ingest_hierarchy(larr, 0);

  if (MyProcessorNumber == 0) {
    const bool on_gpu = enzo::target::gpu_active();
    const bool discrete_gpu = on_gpu && !enzo::target::unified_memory_compiled();
    if (on_gpu) {
      store.require_level_on_device(0, enzo::target::AccessMode::kReadWrite);
      g.RequireOnDevice(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
    }

    enzo::star::NormalStarFormationParams sf_prm;
    sf_prm.dim0 = dims[0];
    sf_prm.dim1 = dims[1];
    sf_prm.dim2 = dims[2];
    sf_prm.gs0 = ngh;
    sf_prm.ge0 = dims[0] - ngh - 1;
    sf_prm.gs1 = ngh;
    sf_prm.ge1 = dims[1] - ngh - 1;
    sf_prm.gs2 = ngh;
    sf_prm.ge2 = dims[2] - ngh - 1;
    sf_prm.xstart = g.GetCellLeftEdgeOrigin(0);
    sf_prm.ystart = g.GetCellLeftEdgeOrigin(1);
    sf_prm.zstart = g.GetCellLeftEdgeOrigin(2);
    sf_prm.dx = static_cast<Real>(g.GetCellWidthSafe(0));
    sf_prm.time = Coord(0.5);
    sf_prm.dt = Real(0.05);
    sf_prm.d1 = Real(1.0e-24);
    sf_prm.x1 = static_cast<Real>(enzo::phys::kpc_cm);
    sf_prm.v1 = static_cast<Real>(enzo::phys::km_cm);
    sf_prm.t1 = static_cast<Real>(enzo::phys::Myr_s);
    sf_prm.temp_units = Real(1.0e4);
    sf_prm.gamma = Gamma;
    sf_prm.mu = Mu;
    sf_prm.min_temp = Real(1.0);
    sf_prm.tiny_val = static_cast<Real>(tiny_number);
    sf_prm.odthresh = Real(100.0);
    sf_prm.masseff = Real(0.2);
    sf_prm.smthresh = Real(1.0);
    sf_prm.mintdyn = Real(1.0e6);
    sf_prm.level = 0;
    sf_prm.local_grid_idx = g.GetParticleStoreLocalGridIdx();
    sf_prm.star_type = PARTICLE_TYPE_STAR;
    sf_prm.hydro_method = static_cast<std::int32_t>(HydroMethod);
    sf_prm.dual_energy = 1;
    sf_prm.use_mhd = 1;
    sf_prm.imetal = 1;
    sf_prm.tindsf = 1;
    sf_prm.vel_div_crit = 1;
    sf_prm.self_bound_crit = 0;
    sf_prm.use_jeans = 0;
    sf_prm.f_dens = 0;
    sf_prm.f_te = 1;
    sf_prm.f_ge = 2;
    sf_prm.f_vx = 3;
    sf_prm.f_vy = 4;
    sf_prm.f_vz = 5;
    sf_prm.f_bx = 6;
    sf_prm.f_by = 7;
    sf_prm.f_bz = 8;
    sf_prm.f_metal = 9;
    sf_prm.drain_fields[0] = 9;
    sf_prm.n_drain_fields = 1;

    enzo::particles::DeviceAppendRecordPOD *d_recs = nullptr;
    std::int32_t *d_cnt = nullptr;
    int app_cap = 0;
    store.prepare_device_append_buffer(0, 16, d_recs, d_cnt, app_cap);

    std::int32_t app_begin = -1;
    std::vector<enzo::star::SubgridBox> no_subs;
    Real *bptr = on_gpu ? g.GetDeviceBaryonSlab() : g.GetBaryonSlabHost();
    const std::int32_t created = enzo::star::RunNormalStarFormationDevice(
        bptr, static_cast<std::size_t>(g.GetBaryonFieldStride()), nullptr, sf_prm, no_subs, d_recs,
        d_cnt, static_cast<std::int32_t>(app_cap), app_begin, on_gpu);
    CHECK(app_begin == 0);
    CHECK(created == 2);

    // Run birth-step feedback directly over [app_begin, app_begin + created) on device!
    enzo::star::NormalStarFeedbackParams fb_prm;
    fb_prm.dim0 = dims[0];
    fb_prm.dim1 = dims[1];
    fb_prm.dim2 = dims[2];
    fb_prm.gs0 = ngh;
    fb_prm.ge0 = dims[0] - ngh - 1;
    fb_prm.gs1 = ngh;
    fb_prm.ge1 = dims[1] - ngh - 1;
    fb_prm.gs2 = ngh;
    fb_prm.ge2 = dims[2] - ngh - 1;
    fb_prm.ghost_zones = ngh;
    fb_prm.xstart = sf_prm.xstart;
    fb_prm.ystart = sf_prm.ystart;
    fb_prm.zstart = sf_prm.zstart;
    fb_prm.dx = g.GetCellWidthSafe(0);
    fb_prm.time = sf_prm.time;
    fb_prm.dt = sf_prm.dt;
    fb_prm.velocity_units = Real(1.0e8);
    fb_prm.sn_param = Real(1.0e-5);
    fb_prm.m_eject = Real(0.25);
    fb_prm.yield = Real(0.02);
    fb_prm.distrad = 0;
    fb_prm.diststep = 0;
    fb_prm.distcells = 1;
    fb_prm.dual_energy = 1;
    fb_prm.hydro_method = static_cast<std::int32_t>(HydroMethod);
    fb_prm.use_mhd = 1;
    fb_prm.imetal = 1;
    fb_prm.star_type = PARTICLE_TYPE_STAR;
    fb_prm.f_dens = 0;
    fb_prm.f_te = 1;
    fb_prm.f_ge = 2;
    fb_prm.f_vx = 3;
    fb_prm.f_vy = 4;
    fb_prm.f_vz = 5;
    fb_prm.f_bx = 6;
    fb_prm.f_by = 7;
    fb_prm.f_bz = 8;
    fb_prm.f_metal = 9;

    const Real justburn = enzo::star::RunNormalStarFeedbackAppendedDevice(
        bptr, static_cast<std::size_t>(g.GetBaryonFieldStride()), d_recs, app_begin,
        app_begin + created, fb_prm, on_gpu);
    CHECK(justburn > Real(0.0));

    // Flush mutations: on discrete GPU, SpliceAppendsIntoDeviceStore must keep level 0 device-only!
    store.flush_mutations(0);
    CHECK(g.ReturnNumberOfParticles() == 8);
    if (discrete_gpu) {
      CHECK(store.level_residency(0) == enzo::target::Residency::kDeviceValid);
    }

    // Count & assign monotonic 64-bit particle IDs without pulling pos/vel/mass/attr D2H!
    int new_stars = 0, new_other = 0;
    g.CountUnindexedParticles(new_stars, new_other);
    CHECK(new_stars == 2);
    CHECK(new_other == 0);
    PINT nstar_cnt = 0, nother_cnt = 6, next_id = 1000;
    g.SetNewParticleIndex(nstar_cnt, nother_cnt, next_id);
    CHECK(nstar_cnt == 2);
    CHECK(next_id == 1002);
    if (discrete_gpu) {
      CHECK(store.level_residency(0) == enzo::target::Residency::kDeviceValid);
    }

    // Now pull to host and verify both newly created stars, feedback mass loss, and MHD invariance!
    g.RequireOnHost(enzo::target::kParticles | enzo::target::kBaryons,
                    enzo::target::AccessMode::kReadOnly);
    CHECK(g.GetParticleTypeHost()[6] == PARTICLE_TYPE_STAR);
    CHECK(g.GetParticleTypeHost()[7] == PARTICLE_TYPE_STAR);
    CHECK(g.GetParticleNumberHost()[6] == 1000);
    CHECK(g.GetParticleNumberHost()[7] == 1001);
    const Real star_m_after = g.GetParticleMassHost()[6];
    const Real dm_returned = Real(100.0) - star_m_after;
    CHECK(dm_returned > Real(0.0));
    CHECK(std::abs(g.GetParticleMassHost()[7] - star_m_after) < kTol);
    CHECK(std::abs(g.GetParticleAttributeHost(2)[6] - Real(0.02)) < kTol);
    CHECK(store.find_special_slot(1000) == 6);
    CHECK(store.find_special_slot(1001) == 7);

    const int c0 = ((ngh + 1) * dims[1] + (ngh + 1)) * dims[0] + (ngh + 1);
    const std::size_t fs = static_cast<std::size_t>(g.GetBaryonFieldStride());
    const Real *rho_h = g.GetBaryonSlabHost() + 0 * fs;
    const Real *te_h = g.GetBaryonSlabHost() + 1 * fs;
    const Real *ge_h = g.GetBaryonSlabHost() + 2 * fs;
    const Real *vx_h = g.GetBaryonSlabHost() + 3 * fs;
    const Real *vy_h = g.GetBaryonSlabHost() + 4 * fs;
    const Real *vz_h = g.GetBaryonSlabHost() + 5 * fs;
    const Real *met_h = g.GetBaryonSlabHost() + 9 * fs;
    // Mass conservation: 500 - 100 (birth) + dm_returned (feedback) = 400 + dm_returned!
    const Real expected_rho = Real(400.0) + dm_returned;
    CHECK(std::abs(rho_h[c0] - expected_rho) < Real(10.0) * kTol);
    CHECK(ge_h[c0] > Real(1.0e-4));
    // Metal conservation: drained from 10.0 -> 8.0 at Z=0.02, then enriched by feedback!
    CHECK(met_h[c0] > Real(8.0));
    // MHD TotalEnergy invariant: te = 0.5*v^2 + ge + 0.25 / rho_new (fixed 0.5*B^2 = 0.25!).
    const Real ke = Real(0.5) * (vx_h[c0] * vx_h[c0] + vy_h[c0] * vy_h[c0] + vz_h[c0] * vz_h[c0]);
    CHECK(std::abs(te_h[c0] - (ke + ge_h[c0] + Real(0.25) / rho_h[c0])) < Real(10.0) * kTol);
  }

  HydroMethod = PPM_DirectEuler;
  DualEnergyFormalism = 0;
}

// ============================================================================
// Subtest 6: Critique C-1 & C-2 Regressions + Non-Uniform dt/CellWidth Descriptors
// ============================================================================

void test_critique_c1_c2_and_nonuniform_descriptors() {
  auto &store = enzo::particles::RankParticleStore::instance();
  store.shutdown();

  const int ngh = NumberOfGhostZones;
  int dims0a[3] = {8 + 2 * ngh, 8 + 2 * ngh, 8 + 2 * ngh};
  int dims0b[3] = {16 + 2 * ngh, 8 + 2 * ngh, 8 + 2 * ngh};  // finer dx on L0b for CFL descriptor
  int dims1[3] = {8 + 2 * ngh, 8 + 2 * ngh, 8 + 2 * ngh};

  grid g_l0a, g_l0b, g_l1;
  g_l0a.SetProcessorNumber(0);
  g_l0b.SetProcessorNumber(0);
  g_l1.SetProcessorNumber(0);

  FLOAT l0a[3] = {FLOAT(0.0), FLOAT(0.0), FLOAT(0.0)};
  FLOAT r0a[3] = {FLOAT(0.5), FLOAT(0.5), FLOAT(0.5)};  // dx = 0.0625
  FLOAT l0b[3] = {FLOAT(0.5), FLOAT(0.0), FLOAT(0.0)};
  FLOAT r0b[3] = {FLOAT(1.0), FLOAT(0.25), FLOAT(0.25)};  // dx = 0.03125
  FLOAT l1[3] = {FLOAT(0.125), FLOAT(0.125), FLOAT(0.125)};
  FLOAT r1[3] = {FLOAT(0.375), FLOAT(0.375), FLOAT(0.375)};

  g_l0a.PrepareGrid(3, dims0a, l0a, r0a, 0);
  g_l0b.PrepareGrid(3, dims0b, l0b, r0b, 0);
  g_l1.PrepareGrid(3, dims1, l1, r1, 0);
  g_l0a.SetTimeStep(Real(0.05));
  g_l0b.SetTimeStep(Real(0.10));  // distinct dtFixed exercises non-uniform gp_ptr path!
  g_l1.SetTimeStep(Real(0.025));

  if (MyProcessorNumber == 0) {
    seed_grid_particles(g_l0a, 4, FLOAT(0.15), FLOAT(0.35), FLOAT(0.15), FLOAT(0.35), FLOAT(0.15),
                        FLOAT(0.35), Real(1.0), 100);
    seed_grid_particles(g_l0b, 4, FLOAT(0.60), FLOAT(0.90), FLOAT(0.05), FLOAT(0.20), FLOAT(0.05),
                        FLOAT(0.20), Real(1.0), 200);
    for (int i = 0; i < 4; ++i) {
      g_l0a.GetParticleVelocityHost(0)[i] = Real(1.0);
      g_l0b.GetParticleVelocityHost(0)[i] = Real(2.0);
    }
    seed_grid_particles(g_l1, 2, FLOAT(0.20), FLOAT(0.30), FLOAT(0.20), FLOAT(0.30), FLOAT(0.20),
                        FLOAT(0.30), Real(1.0), 300);
  }

  HierarchyEntry he0a{}, he0b{}, he1{};
  he0a.GridData = &g_l0a;
  he0a.NextGridThisLevel = &he0b;
  he0a.NextGridNextLevel = &he1;
  he0b.GridData = &g_l0b;
  he1.GridData = &g_l1;
  he1.ParentGrid = &he0a;

  LevelHierarchyEntry le0a{}, le0b{}, le1{};
  le0a.GridData = &g_l0a;
  le0a.GridHierarchyEntry = &he0a;
  le0a.NextGridThisLevel = &le0b;
  le0b.GridData = &g_l0b;
  le0b.GridHierarchyEntry = &he0b;
  le1.GridData = &g_l1;
  le1.GridHierarchyEntry = &he1;
  LevelHierarchyEntry *larr[MAX_DEPTH_OF_HIERARCHY] = {nullptr};
  larr[0] = &le0a;
  larr[1] = &le1;

  store.initialize(3, NumberOfParticleAttributes);
  store.ingest_hierarchy(larr, 0);

  if (MyProcessorNumber == 0) {
    // Bind store-backed ParticleAcceleration on L0 grids before fine-level capacity growth!
    g_l0a.AllocateParticleAccelSlab(4, /*include_pot=*/false, /*zero_init=*/true);
    g_l0b.AllocateParticleAccelSlab(4, /*include_pot=*/false, /*zero_init=*/true);
    for (int i = 0; i < 4; ++i) {
      g_l0a.GetParticleAccelerationHost(0)[i] = Real(3.0);
      g_l0b.GetParticleAccelerationHost(0)[i] = Real(4.0);
    }
    store.mark_accel_level_host_dirty(0);

    // Non-uniform CFL descriptor check across g_l0a (dx=0.0625, vx=1) and g_l0b (dx=0.03125, vx=2):
    ParticleCourantSafetyNumber = Real(0.5);
    HierarchyEntry *l0_arr[2] = {&he0a, &he0b};
    Real dt_cfl = Real(0.0);
    CHECK(enzo::particles::ComputeRankParticleCflTimestepLevel(l0_arr, 2, 0, FLOAT(1.0), dt_cfl));
    CHECK(std::abs(dt_cfl - Real(0.5) * (Real(0.03125) / Real(2.0))) < kTol);

    // C-1 regression: append > capacity particles on L1 to force ensure_host_capacity() growth!
    const int old_cap = store.capacity();
    const int l1_gidx = g_l1.GetParticleStoreLocalGridIdx();
    const Coord ppos[3] = {Coord(0.25), Coord(0.25), Coord(0.25)};
    const Real pvel[3] = {Real(0.0), Real(0.0), Real(0.0)};
    const Real pattr[3] = {Real(0.0), Real(0.0), Real(0.0)};
    for (int n = 0; n < old_cap + 64; ++n) {
      store.append_host_particle(1, l1_gidx, ppos, pvel, Real(0.5), 1000 + n,
                                 PARTICLE_TYPE_DARK_MATTER, pattr);
    }
    store.flush_mutations(1);
    CHECK(store.capacity() > old_cap);
    // L0 store-backed ParticleAcceleration MUST survive reallocation intact!
    CHECK(g_l0a.IsStoreBackedParticleAccelSlice());
    CHECK(g_l0b.IsStoreBackedParticleAccelSlice());
    CHECK(g_l0a.GetParticleAccelerationHost(0) != nullptr);
    CHECK(std::abs(g_l0a.GetParticleAccelerationHost(0)[0] - Real(3.0)) < kTol);
    CHECK(std::abs(g_l0b.GetParticleAccelerationHost(0)[0] - Real(4.0)) < kTol);

    //Tombstone one L0 particle and run AdvanceRankParticlesLevel on L0 (non-uniform dtFixed!).
    store.mark_deleted_slot(g_l0a.GetParticleSliceBegin() + 3, nullptr, false);
    CHECK(enzo::particles::AdvanceRankParticlesLevel(l0_arr, 2, 0));
    store.require_level_on_host(0, enzo::target::AccessMode::kReadOnly);
    // g_l0a: vx = 1.0 + 3.0 * 0.05 = 1.15; g_l0b: vx = 2.0 + 4.0 * 0.10 = 2.40!
    CHECK(std::abs(g_l0a.GetParticleVelocityHost(0)[0] - Real(1.15)) < kTol);
    CHECK(std::abs(g_l0b.GetParticleVelocityHost(0)[0] - Real(2.40)) < kTol);

    // C-2 regression: Path A -> Path B fallback (g_l0b has NumberOfBaryonFields == 0)
    // must preserve host PMFF on g_l0a and g_l0b!
    int ftypes[1] = {Density};
    g_l0a.AddFields(ftypes, 1);
    CellFlaggingMethod[0] = 4;
    MinimumMassForRefinement[0] = Real(1.0e-6);
    MinimumMassForRefinementLevelExponent[0] = Real(0.0);
    CHECK(enzo::particles::DepositRankParticleFlaggingLevel(larr, 0, /*ParticleMassMethod=*/0,
                                                            /*MustRefineMethod=*/INT_UNDEFINED,
                                                            /*AllLocal=*/true));
    grid *l0_gptrs[2] = {&g_l0a, &g_l0b};
    const std::uint32_t *d_bits = nullptr;
    std::int64_t woff[2] = {-1, -1};
    CHECK(!enzo::particles::TryConsumeRankPMFFBitmask(0, l0_gptrs, 2, d_bits, woff));
    CHECK(g_l0a.GetParticleMassFlaggingFieldHost() != nullptr);
    CHECK(g_l0b.GetParticleMassFlaggingFieldHost() != nullptr);
    g_l0a.DeleteParticleMassFlaggingField();
    g_l0b.DeleteParticleMassFlaggingField();
    CellFlaggingMethod[0] = INT_UNDEFINED;
  }
}

// ============================================================================
// Subtest 7: 2D + NGP Deposit/Gather, MRP Mode 4 + PopIIISN Fallback, & Star Edge Cases
// ============================================================================

void test_2d_ngp_mrp4_and_star_edge_cases() {
  auto &store = enzo::particles::RankParticleStore::instance();
  store.shutdown();

  // 1) 2D grid NGP deposit + 2D CIC acceleration gather + 2D advance
  const int ngh = NumberOfGhostZones;
  int dims2d[3] = {8 + 2 * ngh, 8 + 2 * ngh, 1};
  grid g2d;
  g2d.SetProcessorNumber(0);
  FLOAT l2[3] = {FLOAT(0.0), FLOAT(0.0), FLOAT(0.0)};
  FLOAT r2[3] = {FLOAT(1.0), FLOAT(1.0), FLOAT(1.0)};
  g2d.PrepareGrid(2, dims2d, l2, r2, 0);
  g2d.SetTimeStep(Real(0.1));
  g2d.SetGravityParameters(TopGridPeriodic);
  CHECK(g2d.InitializeGravitatingMassField(RefineBy) == SUCCESS);

  if (MyProcessorNumber == 0) {
    g2d.AllocateParticleSlab(2);
    g2d.SetNumberOfParticles(2);
    g2d.GetParticlePositionHost(0)[0] = FLOAT(0.25);
    g2d.GetParticlePositionHost(1)[0] = FLOAT(0.25);
    g2d.GetParticlePositionHost(0)[1] = FLOAT(0.75);
    g2d.GetParticlePositionHost(1)[1] = FLOAT(0.75);
    g2d.GetParticleVelocityHost(0)[0] = Real(0.0);
    g2d.GetParticleVelocityHost(1)[0] = Real(0.0);
    g2d.GetParticleVelocityHost(0)[1] = Real(0.0);
    g2d.GetParticleVelocityHost(1)[1] = Real(0.0);
    g2d.GetParticleMassHost()[0] = Real(1.5);
    g2d.GetParticleMassHost()[1] = Real(2.5);
    g2d.GetParticleNumberHost()[0] = 1;
    g2d.GetParticleNumberHost()[1] = 2;
    g2d.GetParticleTypeHost()[0] = PARTICLE_TYPE_DARK_MATTER;
    g2d.GetParticleTypeHost()[1] = PARTICLE_TYPE_DARK_MATTER;
    for (int a = 0; a < NumberOfParticleAttributes; ++a) {
      g2d.GetParticleAttributeHost(a)[0] = Real(0.0);
      g2d.GetParticleAttributeHost(a)[1] = Real(0.0);
    }
    const int sz2 = dims2d[0] * dims2d[1];
    g2d.AllocateAccelSlab(sz2, true);
    for (int c = 0; c < sz2; ++c) {
      g2d.GetAccelerationFieldHost(0)[c] = Real(2.0);
      g2d.GetAccelerationFieldHost(1)[c] = Real(-1.0);
    }
    if (enzo::target::gpu_active()) {
      g2d.RequireOnDevice(enzo::target::kAccel, enzo::target::AccessMode::kReadOnly);
    }
  }

  HierarchyEntry he2d{};
  he2d.GridData = &g2d;
  LevelHierarchyEntry le2d{};
  le2d.GridData = &g2d;
  le2d.GridHierarchyEntry = &he2d;
  LevelHierarchyEntry *larr2d[MAX_DEPTH_OF_HIERARCHY] = {nullptr};
  larr2d[0] = &le2d;

  store.initialize(2, NumberOfParticleAttributes);
  store.ingest_hierarchy(larr2d, 0);

  const int saved_dep_mode = ParticleSubgridDepositMode;
  ParticleSubgridDepositMode = NGP_DEPOSIT;
  HierarchyEntry *h2_arr[1] = {&he2d};
  CHECK(enzo::particles::DepositRankParticlesToLevel(h2_arr, 0, 1, 0, FLOAT(0.0)));
  ParticleSubgridDepositMode = saved_dep_mode;

  grid *g2_arr[1] = {&g2d};
  CHECK(enzo::particles::InterpolateRankParticleAccelerationsLevel(g2_arr, 1, 0,
                                                                   DIFFERENCE_TYPE_NORMAL));
  CHECK(enzo::particles::AdvanceRankParticlesLevel(h2_arr, 1, 0));
  if (MyProcessorNumber == 0) {
    g2d.RequireOnHost(enzo::target::kGravMassParticles, enzo::target::AccessMode::kReadOnly);
    store.require_level_on_host(0, enzo::target::AccessMode::kReadOnly);
    CHECK(std::abs(g2d.GetParticleVelocityHost(0)[0] - Real(0.2)) < kTol);
    CHECK(std::abs(g2d.GetParticleVelocityHost(1)[0] - Real(-0.1)) < kTol);
  }

  // 2) MRP Mode 4 (antirule + and_flag)
  store.shutdown();
  int dims3[3] = {6 + 2 * ngh, 6 + 2 * ngh, 6 + 2 * ngh};
  grid g3;
  g3.SetProcessorNumber(0);
  g3.PrepareGrid(3, dims3, l2, r2, 0);
  if (MyProcessorNumber == 0) {
    seed_grid_particles(g3, 2, FLOAT(0.3), FLOAT(0.7), FLOAT(0.3), FLOAT(0.7), FLOAT(0.3),
                        FLOAT(0.7), Real(2.0), 10);
    g3.GetParticleTypeHost()[0] = PARTICLE_TYPE_MUST_REFINE;
    g3.GetParticleTypeHost()[1] = PARTICLE_TYPE_DARK_MATTER;  // triggers antirule in mode 4!
  }
  HierarchyEntry he3{};
  he3.GridData = &g3;
  LevelHierarchyEntry le3{};
  le3.GridData = &g3;
  le3.GridHierarchyEntry = &he3;
  LevelHierarchyEntry *larr3[MAX_DEPTH_OF_HIERARCHY] = {nullptr};
  larr3[0] = &le3;
  store.initialize(3, NumberOfParticleAttributes);
  store.ingest_hierarchy(larr3, 0);

  const int saved_mrp_create = MustRefineParticlesCreateParticles;
  const int saved_mrp_lvl = MustRefineParticlesRefineToLevel;
  MustRefineParticlesCreateParticles = 4;
  MustRefineParticlesRefineToLevel = 0;
  MinimumMassForRefinement[0] = Real(0.001);
  MinimumMassForRefinementLevelExponent[0] = Real(0.0);
  CHECK(enzo::particles::DepositRankParticleFlaggingLevel(larr3, 0, 0, 1, true));
  if (MyProcessorNumber == 0) {
    CHECK(g3.GetFlaggingFieldHost() == nullptr);  // Y-3: FlaggingField never leaked!
    CHECK(g3.GetParticleMassFlaggingFieldHost() != nullptr);
    g3.DeleteParticleMassFlaggingField();
  }
  MustRefineParticlesCreateParticles = saved_mrp_create;
  MustRefineParticlesRefineToLevel = saved_mrp_lvl;

  // 2b) Nested L2 zoom MRP exclusion: Level-0 and Level-1 coarse DM particles
  // must NOT be treated as MRPs on L0/L1/L2, while Level-2 high-res DM padding
  // (on L0/L1) and Level-2 PARTICLE_TYPE_MUST_REFINE (on L0/L1/L2) remain MRPs.
  {
    const int saved_prob = ProblemType;
    const int saved_mrp_c = MustRefineParticlesCreateParticles;
    const int saved_mrp_l = MustRefineParticlesRefineToLevel;
    const int saved_num_init = CosmologySimulationNumberOfInitialGrids;
    const int saved_s0 = StaticRefineRegionLevel[0];
    const int saved_s1 = StaticRefineRegionLevel[1];
    const Real saved_odm = OmegaDarkMatterNow;
    const Real saved_om = OmegaMatterNow;
    const Real saved_min_m = MustRefineParticlesMinimumMass;
    const int saved_cfm0 = CellFlaggingMethod[0];
    const int saved_cfm1 = CellFlaggingMethod[1];
    const Real saved_mmr0 = MinimumMassForRefinement[0];
    const Real saved_mmre0 = MinimumMassForRefinementLevelExponent[0];

    ProblemType = 30;
    MustRefineParticlesCreateParticles = 3;
    MustRefineParticlesRefineToLevel = 2;
    CosmologySimulationNumberOfInitialGrids = 3;
    StaticRefineRegionLevel[0] = 0;
    StaticRefineRegionLevel[1] = 1;
    OmegaDarkMatterNow = Real(0.2603);
    OmegaMatterNow = Real(0.3089);
    MustRefineParticlesMinimumMass = Real(0.0);
    CellFlaggingMethod[0] = 4;
    CellFlaggingMethod[1] = 8;
    MinimumMassForRefinement[0] = Real(0.001);
    MinimumMassForRefinementLevelExponent[0] = Real(0.0);

    const Real u0 = OmegaDarkMatterNow / OmegaMatterNow;
    // Test both grid::DepositMustRefineParticles and RankParticleKernels on L0, L1, L2.
    for (int test_lvl = 0; test_lvl <= 2; ++test_lvl) {
      const Real lvl_scale =
          (test_lvl == 0) ? Real(1.0) : ((test_lvl == 1) ? Real(8.0) : Real(64.0));
      const Real m_l0_dm = u0 * lvl_scale;               // L0 coarse DM
      const Real m_l1_dm = u0 * lvl_scale / Real(8.0);   // L1 coarse DM (must be excluded!)
      const Real m_l2_dm = u0 * lvl_scale / Real(64.0);  // L2 high-res DM

      // Helper lambda to run a single-particle probe on both CPU Grid and RankParticleStore.
      auto check_single_particle = [&](int ptype, Real pmass, Real creation_t, bool expect_mrp) {
        store.shutdown();
        int dims_p[3] = {8 + 2 * ngh, 8 + 2 * ngh, 8 + 2 * ngh};
        grid gp;
        gp.SetProcessorNumber(0);
        gp.PrepareGrid(3, dims_p, l2, r2, 0);
        if (MyProcessorNumber == 0) {
          seed_grid_particles(gp, 1, FLOAT(0.45), FLOAT(0.55), FLOAT(0.45), FLOAT(0.55),
                              FLOAT(0.45), FLOAT(0.55), pmass, 100);
          gp.GetParticleTypeHost()[0] = ptype;
          gp.GetParticleMassHost()[0] = pmass;
          gp.GetParticleAttributeHost(0)[0] = creation_t;
        }
        // Path 1: Direct grid::DepositMustRefineParticles
        if (MyProcessorNumber == 0) {
          gp.ClearParticleMassFlaggingField();
          const bool keep_ff = (test_lvl == MustRefineParticlesRefineToLevel);
          const int nflag = gp.DepositMustRefineParticles(0, test_lvl, keep_ff);
          CHECK(nflag >= 0);
          if (keep_ff) {
            int nz_ff = 0;
            const int *ff = gp.GetFlaggingFieldHost();
            CHECK(ff != nullptr);
            for (int c = 0; c < gp.GetGridSize(); ++c) {
              if (ff[c] != 0) {
                ++nz_ff;
              }
            }
            CHECK((nz_ff > 0) == expect_mrp);
            gp.DeleteFlaggingField();
          } else {
            CHECK((nflag > 0) == expect_mrp);
          }
          gp.DeleteParticleMassFlaggingField();
        }
        // Path 2: RankParticleKernels::DepositRankParticleFlaggingLevel
        HierarchyEntry hep{};
        hep.GridData = &gp;
        LevelHierarchyEntry lep{};
        lep.GridData = &gp;
        lep.GridHierarchyEntry = &hep;
        LevelHierarchyEntry *larrp[MAX_DEPTH_OF_HIERARCHY] = {nullptr};
        larrp[test_lvl] = &lep;
        store.initialize(3, NumberOfParticleAttributes);
        store.ingest_hierarchy(larrp, test_lvl);
        CHECK(enzo::particles::DepositRankParticleFlaggingLevel(larrp, test_lvl, 0, 1, true));
        if (MyProcessorNumber == 0) {
          const Real *pmff = gp.GetParticleMassFlaggingFieldHost();
          CHECK(pmff != nullptr);
          int nz_pmff = 0;
          for (int c = 0; c < gp.GetGridSize(); ++c) {
            if (pmff[c] > Real(0.0)) {
              ++nz_pmff;
            }
          }
          // On test_lvl < 2, do_method4 is false so nz_pmff > 0 iff Method 8 flagged the cell.
          // On test_lvl == 2, do_method4 is true with and_flag masking PMFF by mrp_flag, so
          // nz_pmff > 0 iff Method 8 flagged the cell!
          CHECK((nz_pmff > 0) == expect_mrp);
          gp.DeleteParticleMassFlaggingField();
        }
      };

      // Level-0 coarse DM: excluded on L0, L1, L2.
      check_single_particle(PARTICLE_TYPE_DARK_MATTER, m_l0_dm, Real(0.0), false);
      // Level-1 coarse DM: EXCLUDED on L0, L1, L2!
      check_single_particle(PARTICLE_TYPE_DARK_MATTER, m_l1_dm, Real(0.0), false);
      // Level-2 high-res padding DM (type 1, original): MRP on L0 & L1, excluded on L2.
      check_single_particle(PARTICLE_TYPE_DARK_MATTER, m_l2_dm, Real(0.0), test_lvl < 2);
      // Level-2 high-res masked DM (type 4): MRP on L0, L1, L2.
      check_single_particle(PARTICLE_TYPE_MUST_REFINE, m_l2_dm, Real(0.0), true);
      // Non-original remnant with L2 mass (creation_time > 0): excluded on L0, L1, L2.
      check_single_particle(PARTICLE_TYPE_DARK_MATTER, m_l2_dm, Real(1.0), false);
    }

    // Mode 4 anti-rule on L0: a co-located L1 coarse DM particle must cancel an L2 MRP cell.
    MustRefineParticlesCreateParticles = 4;
    {
      store.shutdown();
      int dims_a[3] = {8 + 2 * ngh, 8 + 2 * ngh, 8 + 2 * ngh};
      grid ga;
      ga.SetProcessorNumber(0);
      ga.PrepareGrid(3, dims_a, l2, r2, 0);
      if (MyProcessorNumber == 0) {
        seed_grid_particles(ga, 2, FLOAT(0.49), FLOAT(0.51), FLOAT(0.49), FLOAT(0.51), FLOAT(0.49),
                            FLOAT(0.51), u0 / Real(64.0), 200);
        // Place both particles at the exact same coordinate: p0 = L2 MRP, p1 = L1 coarse DM.
        for (int d = 0; d < 3; ++d) {
          ga.GetParticlePositionHost(d)[0] = FLOAT(0.5);
          ga.GetParticlePositionHost(d)[1] = FLOAT(0.5);
        }
        ga.GetParticleTypeHost()[0] = PARTICLE_TYPE_MUST_REFINE;
        ga.GetParticleMassHost()[0] = u0 / Real(64.0);
        ga.GetParticleAttributeHost(0)[0] = Real(0.0);
        ga.GetParticleTypeHost()[1] = PARTICLE_TYPE_DARK_MATTER;
        ga.GetParticleMassHost()[1] = u0 / Real(8.0);  // L1 coarse DM triggers anti-rule!
        ga.GetParticleAttributeHost(0)[1] = Real(0.0);
        ga.ClearParticleMassFlaggingField();
        CHECK(ga.DepositMustRefineParticles(0, 0, false) == 0);
        ga.DeleteParticleMassFlaggingField();
      }
      HierarchyEntry hea{};
      hea.GridData = &ga;
      LevelHierarchyEntry lea{};
      lea.GridData = &ga;
      lea.GridHierarchyEntry = &hea;
      LevelHierarchyEntry *larra[MAX_DEPTH_OF_HIERARCHY] = {nullptr};
      larra[0] = &lea;
      store.initialize(3, NumberOfParticleAttributes);
      store.ingest_hierarchy(larra, 0);
      CHECK(enzo::particles::DepositRankParticleFlaggingLevel(larra, 0, 0, 1, true));
      if (MyProcessorNumber == 0) {
        const Real *pmff = ga.GetParticleMassFlaggingFieldHost();
        CHECK(pmff != nullptr);
        int nz_pmff = 0;
        for (int c = 0; c < ga.GetGridSize(); ++c) {
          if (pmff[c] > Real(0.0)) {
            ++nz_pmff;
          }
        }
        CHECK(nz_pmff == 0);
        ga.DeleteParticleMassFlaggingField();
      }
    }

    // Restore globals.
    ProblemType = saved_prob;
    MustRefineParticlesCreateParticles = saved_mrp_c;
    MustRefineParticlesRefineToLevel = saved_mrp_l;
    CosmologySimulationNumberOfInitialGrids = saved_num_init;
    StaticRefineRegionLevel[0] = saved_s0;
    StaticRefineRegionLevel[1] = saved_s1;
    OmegaDarkMatterNow = saved_odm;
    OmegaMatterNow = saved_om;
    MustRefineParticlesMinimumMass = saved_min_m;
    CellFlaggingMethod[0] = saved_cfm0;
    CellFlaggingMethod[1] = saved_cfm1;
    MinimumMassForRefinement[0] = saved_mmr0;
    MinimumMassForRefinementLevelExponent[0] = saved_mmre0;
  }

  // 3) Star formation edge cases: MultiSpecies=1 + self_bound + use_jeans + tindsf=0,
  //    d0 == 0 total drain (tindsf=1, masseff=1.0) + feedback NaN-safety, and append overflow!
  if (MyProcessorNumber == 0) {
    int sf_types[13] = {Density,     TotalEnergy,     InternalEnergy, Velocity1,  Velocity2,
                        Velocity3,   ElectronDensity, HIDensity,      HIIDensity, HeIDensity,
                        HeIIDensity, HeIIIDensity,    Metallicity};
    g3.AddFields(sf_types, 13);
    const int sz3 = g3.GetGridSize();
    const std::size_t fs = static_cast<std::size_t>(g3.GetBaryonFieldStride());
    for (int c = 0; c < sz3; ++c) {
      g3.GetBaryonSlabHost()[0 * fs + c] = Real(1.0);
      g3.GetBaryonSlabHost()[1 * fs + c] = Real(1.0e-5);
      g3.GetBaryonSlabHost()[2 * fs + c] = Real(1.0e-5);
      for (int f = 3; f <= 5; ++f) {
        g3.GetBaryonSlabHost()[f * fs + c] = Real(0.0);
      }
      g3.GetBaryonSlabHost()[6 * fs + c] = Real(1.0e-4);
      g3.GetBaryonSlabHost()[7 * fs + c] = Real(0.75);
      g3.GetBaryonSlabHost()[8 * fs + c] = Real(0.01);
      g3.GetBaryonSlabHost()[9 * fs + c] = Real(0.24);
      g3.GetBaryonSlabHost()[10 * fs + c] = Real(1.0e-4);
      g3.GetBaryonSlabHost()[11 * fs + c] = Real(1.0e-5);
      g3.GetBaryonSlabHost()[12 * fs + c] = Real(0.02);
    }
    const int ca = ((ngh + 1) * dims3[1] + (ngh + 1)) * dims3[0] + (ngh + 1);
    const int cb = ((ngh + 4) * dims3[1] + (ngh + 4)) * dims3[0] + (ngh + 4);
    for (int cc : {ca, cb}) {
      g3.GetBaryonSlabHost()[0 * fs + cc] = Real(1000.0);
      g3.GetBaryonSlabHost()[7 * fs + cc] = Real(760.0);
      g3.GetBaryonSlabHost()[9 * fs + cc] = Real(240.0);
      g3.GetBaryonSlabHost()[12 * fs + cc] = Real(20.0);
      g3.GetBaryonSlabHost()[3 * fs + (cc - 1)] = Real(0.01);
      g3.GetBaryonSlabHost()[3 * fs + (cc + 1)] = Real(-0.01);
    }

    const bool on_gpu = enzo::target::gpu_active();
    if (on_gpu) {
      g3.RequireOnDevice(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
    }
    Real *bptr = on_gpu ? g3.GetDeviceBaryonSlab() : g3.GetBaryonSlabHost();

    enzo::star::NormalStarFormationParams sf_prm;
    sf_prm.dim0 = dims3[0];
    sf_prm.dim1 = dims3[1];
    sf_prm.dim2 = dims3[2];
    sf_prm.gs0 = ngh;
    sf_prm.ge0 = dims3[0] - ngh - 1;
    sf_prm.gs1 = ngh;
    sf_prm.ge1 = dims3[1] - ngh - 1;
    sf_prm.gs2 = ngh;
    sf_prm.ge2 = dims3[2] - ngh - 1;
    sf_prm.xstart = g3.GetCellLeftEdgeOrigin(0);
    sf_prm.ystart = g3.GetCellLeftEdgeOrigin(1);
    sf_prm.zstart = g3.GetCellLeftEdgeOrigin(2);
    sf_prm.dx = static_cast<Real>(g3.GetCellWidthSafe(0));
    sf_prm.time = Coord(0.2);
    sf_prm.dt = Real(0.1);
    sf_prm.d1 = Real(1.0e-22);
    sf_prm.x1 = static_cast<Real>(enzo::phys::kpc_cm);
    sf_prm.v1 = Real(1.0e4);
    sf_prm.t1 = static_cast<Real>(10.0 * enzo::phys::Myr_s);
    sf_prm.temp_units = Real(1.0e2);
    sf_prm.gamma = Real(5.0 / 3.0);
    sf_prm.mu = Real(0.6);
    sf_prm.min_temp = Real(1.0);
    sf_prm.tiny_val = static_cast<Real>(tiny_number);
    sf_prm.odthresh = Real(100.0);
    sf_prm.masseff = Real(1.0);  // full drain when tindsf == 1 -> rho_new == 0!
    sf_prm.smthresh = Real(1.0);
    sf_prm.mintdyn = Real(1.0e5);
    sf_prm.level = 0;
    sf_prm.local_grid_idx = g3.GetParticleStoreLocalGridIdx();
    sf_prm.star_type = PARTICLE_TYPE_STAR;
    sf_prm.hydro_method = static_cast<std::int32_t>(PPM_DirectEuler);
    sf_prm.dual_energy = 1;
    sf_prm.multi_species = 1;
    sf_prm.imetal = 1;
    sf_prm.tindsf = 1;
    sf_prm.vel_div_crit = 1;
    sf_prm.self_bound_crit = 1;
    sf_prm.use_jeans = 1;
    sf_prm.f_dens = 0;
    sf_prm.f_te = 1;
    sf_prm.f_ge = 2;
    sf_prm.f_vx = 3;
    sf_prm.f_vy = 4;
    sf_prm.f_vz = 5;
    sf_prm.f_de = 6;
    sf_prm.f_hi = 7;
    sf_prm.f_hii = 8;
    sf_prm.f_hei = 9;
    sf_prm.f_heii = 10;
    sf_prm.f_heiii = 11;
    sf_prm.f_metal = 12;
    for (int f = 6; f <= 12; ++f) {
      sf_prm.drain_fields[f - 6] = static_cast<std::int16_t>(f);
    }
    sf_prm.n_drain_fields = 7;

    enzo::particles::DeviceAppendRecordPOD *d_recs = nullptr;
    std::int32_t *d_cnt = nullptr;
    int app_cap = 0;
    store.prepare_device_append_buffer(0, 16, d_recs, d_cnt, app_cap);

    // Deliberately pass append_capacity = 1 for 2 star-forming cells -> must throw overflow!
    bool caught_overflow = false;
    std::int32_t app_begin = -1;
    std::vector<enzo::star::SubgridBox> no_subs;
    try {
      (void)enzo::star::RunNormalStarFormationDevice(bptr, fs, nullptr, sf_prm, no_subs, d_recs,
                                                     d_cnt, /*append_capacity=*/1, app_begin,
                                                     on_gpu);
    } catch (const EnzoFatalException &) {
      caught_overflow = true;
    }
    CHECK(caught_overflow);
    // Clamped count lets flush_mutations drain the 1 valid record cleanly without aborting!
    store.flush_mutations(0);

    // Now run full capacity with d0 == 0 after masseff == 1.0 drain, followed by birth feedback!
    if (on_gpu) {
      g3.RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
    }
    g3.GetBaryonSlabHost()[0 * fs + cb] = Real(1000.0);
    g3.GetBaryonSlabHost()[7 * fs + cb] = Real(760.0);
    g3.GetBaryonSlabHost()[9 * fs + cb] = Real(240.0);
    g3.GetBaryonSlabHost()[12 * fs + cb] = Real(20.0);
    if (on_gpu) {
      g3.RequireOnDevice(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
    }
    store.prepare_device_append_buffer(0, 16, d_recs, d_cnt, app_cap);
    const std::int32_t created2 = enzo::star::RunNormalStarFormationDevice(
        bptr, fs, nullptr, sf_prm, no_subs, d_recs, d_cnt, static_cast<std::int32_t>(app_cap),
        app_begin, on_gpu);
    CHECK(created2 >= 1);

    enzo::star::NormalStarFeedbackParams fb_prm;
    fb_prm.dim0 = dims3[0];
    fb_prm.dim1 = dims3[1];
    fb_prm.dim2 = dims3[2];
    fb_prm.gs0 = ngh;
    fb_prm.ge0 = dims3[0] - ngh - 1;
    fb_prm.gs1 = ngh;
    fb_prm.ge1 = dims3[1] - ngh - 1;
    fb_prm.gs2 = ngh;
    fb_prm.ge2 = dims3[2] - ngh - 1;
    fb_prm.ghost_zones = ngh;
    fb_prm.xstart = sf_prm.xstart;
    fb_prm.ystart = sf_prm.ystart;
    fb_prm.zstart = sf_prm.zstart;
    fb_prm.dx = g3.GetCellWidthSafe(0);
    fb_prm.time = sf_prm.time;
    fb_prm.dt = sf_prm.dt;
    fb_prm.velocity_units = Real(1.0e8);
    fb_prm.sn_param = Real(1.0e-5);
    fb_prm.m_eject = Real(0.25);
    fb_prm.yield = Real(0.02);
    fb_prm.distcells = 1;
    fb_prm.dual_energy = 1;
    fb_prm.hydro_method = static_cast<std::int32_t>(PPM_DirectEuler);
    fb_prm.imetal = 1;
    fb_prm.star_type = PARTICLE_TYPE_STAR;
    fb_prm.f_dens = 0;
    fb_prm.f_te = 1;
    fb_prm.f_ge = 2;
    fb_prm.f_vx = 3;
    fb_prm.f_vy = 4;
    fb_prm.f_vz = 5;
    fb_prm.f_metal = 12;
    for (int f = 6; f <= 11; ++f) {
      fb_prm.scale_fields[f - 6] = static_cast<std::int16_t>(f);
    }
    fb_prm.n_scale_fields = 6;

    const Real jb = enzo::star::RunNormalStarFeedbackAppendedDevice(
        bptr, fs, d_recs, app_begin, app_begin + created2, fb_prm, on_gpu);
    CHECK(jb > Real(0.0));
    store.flush_mutations(0);

    if (on_gpu) {
      g3.RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
    }
    // Verify zero NaN/Inf across all 13 baryon/species/metal fields after d0 == 0 feedback!
    for (int f = 0; f < 13; ++f) {
      CHECK(std::isfinite(static_cast<double>(g3.GetBaryonSlabHost()[f * fs + ca])));
      CHECK(std::isfinite(static_cast<double>(g3.GetBaryonSlabHost()[f * fs + cb])));
    }
    CHECK(g3.GetBaryonSlabHost()[0 * fs + cb] > Real(0.0));

    // Also exercise tindsf = 0 dynamic starfraction branch!
    if (on_gpu) {
      g3.RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
    }
    g3.GetBaryonSlabHost()[0 * fs + cb] = Real(2000.0);
    g3.GetBaryonSlabHost()[7 * fs + cb] = Real(1520.0);
    g3.GetBaryonSlabHost()[9 * fs + cb] = Real(480.0);
    if (on_gpu) {
      g3.RequireOnDevice(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
    }
    sf_prm.tindsf = 0;
    sf_prm.masseff = Real(0.5);
    store.prepare_device_append_buffer(0, 16, d_recs, d_cnt, app_cap);
    const std::int32_t created_t0 = enzo::star::RunNormalStarFormationDevice(
        bptr, fs, nullptr, sf_prm, no_subs, d_recs, d_cnt, static_cast<std::int32_t>(app_cap),
        app_begin, on_gpu);
    CHECK(created_t0 >= 1);
    store.flush_mutations(0);
  }

  // 4) ComovingCoordinates = 1 parity across Deposit, InterpolateAccelerations, and Advance
  store.shutdown();
  const int saved_comov = ComovingCoordinates;
  ComovingCoordinates = 1;
  OmegaMatterNow = Real(0.3);
  OmegaLambdaNow = Real(0.7);
  OmegaRadiationNow = Real(0.0);
  HubbleConstantNow = Real(0.7);
  MaxExpansionRate = Real(0.01);
  InitialRedshift = Real(20.0);
  FinalRedshift = Real(0.0);
  CosmologyTableNumberOfBins = 1000;
  CosmologyTableLogaInitial = Real(-6.0);
  CosmologyTableLogaFinal = Real(0.0);
  CosmologyTableLogtIndex = 0;
  delete[] CosmologyTableLoga;
  delete[] CosmologyTableLogt;
  CosmologyTableLoga = nullptr;
  CosmologyTableLogt = nullptr;
  CHECK(InitializeCosmologyTable() == SUCCESS);
  CHECK(CosmologyComputeTimeFromRedshift(InitialRedshift, &InitialTimeInCodeUnits) == SUCCESS);

  grid gc_rk, gc_ref;
  gc_rk.SetProcessorNumber(0);
  gc_ref.SetProcessorNumber(0);
  gc_rk.PrepareGrid(3, dims3, l2, r2, 0);
  gc_ref.PrepareGrid(3, dims3, l2, r2, 0);
  gc_rk.SetTime(InitialTimeInCodeUnits);
  gc_ref.SetTime(InitialTimeInCodeUnits);
  gc_rk.SetTimeStep(Real(0.02));
  gc_ref.SetTimeStep(Real(0.02));
  gc_rk.SetGravityParameters(TopGridPeriodic);
  gc_ref.SetGravityParameters(TopGridPeriodic);
  CHECK(gc_rk.InitializeGravitatingMassField(RefineBy) == SUCCESS);
  CHECK(gc_ref.InitializeGravitatingMassField(RefineBy) == SUCCESS);

  if (MyProcessorNumber == 0) {
    seed_grid_particles(gc_rk, 4, FLOAT(0.3), FLOAT(0.7), FLOAT(0.3), FLOAT(0.7), FLOAT(0.3),
                        FLOAT(0.7), Real(1.0), 500);
    seed_grid_particles(gc_ref, 4, FLOAT(0.3), FLOAT(0.7), FLOAT(0.3), FLOAT(0.7), FLOAT(0.3),
                        FLOAT(0.7), Real(1.0), 500);
    const int szc = gc_rk.GetGridSize();
    gc_rk.AllocateAccelSlab(szc, true);
    gc_ref.AllocateAccelSlab(szc, true);
    for (int c = 0; c < szc; ++c) {
      for (int d = 0; d < 3; ++d) {
        const Real av = Real(0.5) * static_cast<Real>(d + 1);
        gc_rk.GetAccelerationFieldHost(d)[c] = av;
        gc_ref.GetAccelerationFieldHost(d)[c] = av;
      }
    }
    if (enzo::target::gpu_active()) {
      gc_rk.RequireOnDevice(enzo::target::kAccel, enzo::target::AccessMode::kReadOnly);
    }
  }

  HierarchyEntry hec{};
  hec.GridData = &gc_rk;
  LevelHierarchyEntry lec{};
  lec.GridData = &gc_rk;
  lec.GridHierarchyEntry = &hec;
  LevelHierarchyEntry *larrc[MAX_DEPTH_OF_HIERARCHY] = {nullptr};
  larrc[0] = &lec;
  store.initialize(3, NumberOfParticleAttributes);
  store.ingest_hierarchy(larrc, 0);

  HierarchyEntry *hc_arr[1] = {&hec};
  grid *gc_arr[1] = {&gc_rk};
  CHECK(enzo::particles::DepositRankParticlesToLevel(hc_arr, 0, 1, 0,
                                                     InitialTimeInCodeUnits + FLOAT(0.01)));
  CHECK(enzo::particles::InterpolateRankParticleAccelerationsLevel(gc_arr, 1, 0,
                                                                   DIFFERENCE_TYPE_NORMAL));
  CHECK(enzo::particles::AdvanceRankParticlesLevel(hc_arr, 1, 0));

  if (MyProcessorNumber == 0) {
    const auto saved_mode = enzo::target::device_mode();
    enzo::target::set_device_mode(enzo::target::DeviceMode::kCpu);
    CHECK(gc_ref.InitializeGravitatingMassFieldParticles(RefineBy) == SUCCESS);
    CHECK(gc_ref.ClearGravitatingMassFieldParticles() == SUCCESS);
    CHECK(gc_ref.DepositParticlePositions(&gc_ref, InitialTimeInCodeUnits + FLOAT(0.01),
                                          GRAVITATING_MASS_FIELD_PARTICLES) == SUCCESS);
    gc_ref.ClearParticleAccelerations();
    CHECK(gc_ref.UpdateParticlePosition(Real(0.01)) == SUCCESS);
    CHECK(gc_ref.InterpolateParticlePositions(&gc_ref, DIFFERENCE_TYPE_NORMAL) == SUCCESS);
    CHECK(gc_ref.UpdateParticlePosition(Real(-0.01)) == SUCCESS);
    CHECK(gc_ref.UpdateParticlePositionsFused(Real(0.02)) == SUCCESS);
    enzo::target::set_device_mode(saved_mode);

    gc_rk.RequireOnHost(enzo::target::kGravMassParticles, enzo::target::AccessMode::kReadOnly);
    const int gmf_sz = gc_rk.ReturnGravitatingMassFieldParticlesDimension(0) *
                       gc_rk.ReturnGravitatingMassFieldParticlesDimension(1) *
                       gc_rk.ReturnGravitatingMassFieldParticlesDimension(2);
    for (int c = 0; c < gmf_sz; ++c) {
      CHECK(std::abs(gc_rk.GetGravitatingMassFieldParticlesHost()[c] -
                     gc_ref.GetGravitatingMassFieldParticlesHost()[c]) < Real(10.0) * kTol);
    }

    store.require_level_on_host(0, enzo::target::AccessMode::kReadOnly);
    for (int i = 0; i < 4; ++i) {
      for (int d = 0; d < 3; ++d) {
        CHECK(std::abs(gc_rk.GetParticlePositionHost(d)[i] - gc_ref.GetParticlePositionHost(d)[i]) <
              FLOAT(10.0) * static_cast<FLOAT>(kTol));
        CHECK(std::abs(gc_rk.GetParticleVelocityHost(d)[i] - gc_ref.GetParticleVelocityHost(d)[i]) <
              Real(10.0) * kTol);
      }
    }
  }

  delete[] CosmologyTableLoga;
  delete[] CosmologyTableLogt;
  CosmologyTableLoga = nullptr;
  CosmologyTableLogt = nullptr;
  InitialTimeInCodeUnits = 0;
  ComovingCoordinates = saved_comov;
}

}  // namespace

int main([[maybe_unused]] int argc, [[maybe_unused]] char *argv[]) {
#ifdef USE_MPI
  MPI_Init(&argc, &argv);
  MPI_Comm_rank(MPI_COMM_WORLD, &MyProcessorNumber);
  MPI_Comm_size(MPI_COMM_WORLD, &NumberOfProcessors);
#else
  MyProcessorNumber = 0;
  NumberOfProcessors = 1;
#endif

  TopGridData meta{};
  SetDefaultGlobalValues(meta);
  meta.TopGridRank = 3;
  meta.TopGridDims[0] = 16;
  meta.TopGridDims[1] = 16;
  meta.TopGridDims[2] = 16;
  DomainLeftEdge[0] = DomainLeftEdge[1] = DomainLeftEdge[2] = FLOAT(0.0);
  DomainRightEdge[0] = DomainRightEdge[1] = DomainRightEdge[2] = FLOAT(1.0);
  RefineBy = 2;
  NumberOfParticleAttributes = 3;

  enzo::target::initialize_device_runtime(MyProcessorNumber);

  test_accel_interpolate_and_advance();
  test_deposit_rank_particles_multilevel_nbx();
  test_deposit_rank_particle_flagging(meta);
  test_compute_rank_particle_cfl_timestep();
  test_gpu_star_formation_append_splice_and_id_sync();
  test_critique_c1_c2_and_nonuniform_descriptors();
  test_2d_ngp_mrp4_and_star_edge_cases();

  if (MyProcessorNumber == 0) {
    std::printf("test_rank_particle_kernels: ALL TESTS PASSED (ranks=%d, gpu_active=%d)\n",
                static_cast<int>(NumberOfProcessors), enzo::target::gpu_active() ? 1 : 0);
  }

  enzo::particles::RankParticleStore::instance().shutdown();
  enzo::device_pool::shutdown();
#ifdef USE_MPI
  enzo::mpi::free_registered_types();
  MPI_Finalize();
#endif
  return 0;
}
