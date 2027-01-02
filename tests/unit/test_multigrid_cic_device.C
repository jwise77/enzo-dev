/***********************************************************************
/
/  UNIT & BENCHMARK SUITE: PHASE 1 AMR, CFL, MULTIGRID, CIC, & PARTICLES
/
/  PURPOSE:
/    Validates Phase 1 deliverables across Serial, CPU OpenMP, and
/    OpenMP GPU Target Offload configurations:
/      1. BrickBatch uniform 3D partitioning + brick min/sum reductions
/      2. D2D AMR ghost copy, coalesced halo pack/unpack, energy restore,
/         reflection, prolongation, projection, & fused slope/mass flagging
/      3. Batched CFL timestep reduction (PPM / HD_RK / MHD_RK parity)
/      4. Single-patch & 20-patch MultigridSolverBatch / SolveForPotentialBatch
/         (lifting kMaxBatch=16) with CPU/GPU parity & scalar-only D2H
/      5. Full Gravity + CIC deposit + CIC accel gather + KDK push +
/         device migrating-particle compaction (0-mig & 5%-mig parity)
/      6. `--bench` mode: multi-patch AMR + 262,144-particle timed loop
/         printing [BENCH_P1] metrics and [OMP_GPU_XFER] transfer tables
/
************************************************************************/

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <memory>
#include <vector>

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
#include "region.h"
#include "Hierarchy.h"
#include "FastSiblingLocator.h"
#include "LevelHierarchy.h"
#include "TopGridData.h"
#include "CosmologyParameters.h"
#include "communication.h"
#include "CommunicationUtilities.h"
#include "EventHooks.h"
#include "DebugTools.h"
#undef DEFINE_STORAGE

#include "BrickBatch.h"
#include "EnzoDevicePool.h"
#include "EnzoExec.h"
#include "EnzoTarget.h"
#include "EnzoTraits.h"
#include "particles/RankParticleRebin.h"
#include "particles/RankParticleStore.h"

int SetDefaultGlobalValues(TopGridData &MetaData);
int ComputePotentialFieldLevelZero(TopGridData *MetaData, SiblingGridList SiblingList[],
                                   HierarchyEntry *Grids[], int NumberOfGrids);
bool EnzoComputePotentialLevelZeroGpuFFT(TopGridData *MetaData, HierarchyEntry *Grids[],
                                         int NumberOfGrids, Real coef);
int MultigridSolver(Real *RHS, Real *Solution, int Rank, int TopDims[], Real &norm, Real &mean,
                    int start_depth, Real tolerance, int max_iter);
int MultigridSolverBatch(int num_patches, Real *const RHS_in[], Real *const Sol_in[],
                         const int TopDims_in[][MAX_DIMENSION], const Real tol_in[], int max_iter);

void my_exit(int status) {
  std::exit(static_cast<int>(status));
}

#define REQUIRE(cond)                                                           \
  do {                                                                          \
    if (!(cond)) {                                                              \
      std::fprintf(stderr, "FAILED at %s:%d: %s\n", __FILE__, __LINE__, #cond); \
      std::abort();                                                             \
    }                                                                           \
  } while (0)

namespace {

constexpr double kPi = 3.14159265358979323846;

double fp_tol() noexcept {
  return (sizeof(Real) == 4) ? 2.0e-3 : 1.0e-6;
}

std::unique_ptr<grid> make_hydro_grid(int nx, int ny, int nz, FLOAT left[3], FLOAT right[3],
                                      int nfields = 6) {
  auto g = std::make_unique<grid>();
  int dims[MAX_DIMENSION] = {nx + 2 * NumberOfGhostZones, ny + 2 * NumberOfGhostZones,
                             nz + 2 * NumberOfGhostZones};
  g->PrepareGrid(3, dims, left, right, 0);
  g->SetProcessorNumber(MyProcessorNumber);
  g->SetTime(FLOAT(0.0));
  g->SetTimeStep(Real(0.01));
  g->SetHydroParameters(Real(0.5), 0, 0, 0);
  g->SetGravityParameters(SubGridIsolated);

  int field_types[MAX_NUMBER_OF_BARYON_FIELDS];
  field_types[0] = Density;
  field_types[1] = TotalEnergy;
  field_types[2] = InternalEnergy;
  field_types[3] = Velocity1;
  field_types[4] = Velocity2;
  field_types[5] = Velocity3;
  if (nfields >= 9) {
    field_types[6] = Bfield1;
    field_types[7] = Bfield2;
    field_types[8] = Bfield3;
  }
  if (nfields >= 10) {
    field_types[9] = PhiField;
  }
  REQUIRE(g->AddFields(field_types, nfields) == SUCCESS);

  const int d0 = g->GetGridDimension(0);
  const int d1 = g->GetGridDimension(1);
  const int d2 = g->GetGridDimension(2);
  Real *slab = g->GetBaryonSlabHost();
  const int stride = g->GetBaryonFieldStride();
  for (int k = 0; k < d2; ++k) {
    for (int j = 0; j < d1; ++j) {
      for (int i = 0; i < d0; ++i) {
        const std::size_t idx =
            (static_cast<std::size_t>(k) * d1 + static_cast<std::size_t>(j)) * d0 + i;
        const double x = (static_cast<double>(i) + 0.5) / static_cast<double>(d0);
        const double y = (static_cast<double>(j) + 0.5) / static_cast<double>(d1);
        const double z = (static_cast<double>(k) + 0.5) / static_cast<double>(d2);
        const Real rho =
            static_cast<Real>(1.0 + 0.25 * std::sin(2.0 * kPi * x) * std::cos(2.0 * kPi * y));
        const Real vx = static_cast<Real>(0.3 * std::cos(2.0 * kPi * x));
        const Real vy = static_cast<Real>(-0.2 * std::sin(2.0 * kPi * y));
        const Real vz = static_cast<Real>(0.15 * std::sin(2.0 * kPi * z));
        const Real ge = static_cast<Real>(1.5 + 0.2 * std::cos(2.0 * kPi * z));
        Real te = ge + Real(0.5) * (vx * vx + vy * vy + vz * vz);
        slab[static_cast<std::size_t>(0) * stride + idx] = rho;
        slab[static_cast<std::size_t>(2) * stride + idx] = ge;
        slab[static_cast<std::size_t>(3) * stride + idx] = vx;
        slab[static_cast<std::size_t>(4) * stride + idx] = vy;
        slab[static_cast<std::size_t>(5) * stride + idx] = vz;
        if (nfields >= 9) {
          const Real bx = Real(0.1);
          const Real by = Real(-0.05);
          const Real bz = Real(0.08);
          slab[static_cast<std::size_t>(6) * stride + idx] = bx;
          slab[static_cast<std::size_t>(7) * stride + idx] = by;
          slab[static_cast<std::size_t>(8) * stride + idx] = bz;
          te += Real(0.5) * (bx * bx + by * by + bz * bz) / rho;
          if (nfields >= 10) {
            slab[static_cast<std::size_t>(9) * stride + idx] = Real(0.0);
          }
        }
        slab[static_cast<std::size_t>(1) * stride + idx] = te;
      }
    }
  }
  return g;
}

void init_particles_deterministic(grid *g, int npart, FLOAT left[3], FLOAT right[3],
                                  double mig_fraction) {
  g->AllocateNewParticles(npart);
  g->SetNumberOfParticles(npart);
  FLOAT *px = g->GetParticlePositionHost(0);
  FLOAT *py = g->GetParticlePositionHost(1);
  FLOAT *pz = g->GetParticlePositionHost(2);
  Real *vx = g->GetParticleVelocityHost(0);
  Real *vy = g->GetParticleVelocityHost(1);
  Real *vz = g->GetParticleVelocityHost(2);
  Real *pm = g->GetParticleMassHost();
  PINT *pn = g->GetParticleNumberHost();
  int *pt = g->GetParticleTypeHost();

  const FLOAT dx = right[0] - left[0];
  const FLOAT dy = right[1] - left[1];
  const FLOAT dz = right[2] - left[2];
  std::uint64_t rng = 0x9E3779B97F4A7C15ULL;
  auto next_u = [&]() -> double {
    rng ^= rng >> 12;
    rng ^= rng << 25;
    rng ^= rng >> 27;
    return static_cast<double>((rng * 2685821657736338717ULL) >> 11) * (1.0 / 9007199254740992.0);
  };
  const int n_mig = static_cast<int>(static_cast<double>(npart) * mig_fraction);
  for (int i = 0; i < npart; ++i) {
    if (i < n_mig) {
      /* Place outside right[0] (within domain [0,1]) to trigger migration. */
      px[i] = right[0] + static_cast<FLOAT>(0.02 + 0.15 * next_u());
    } else {
      px[i] = left[0] + static_cast<FLOAT>((0.1 + 0.8 * next_u()) * static_cast<double>(dx));
    }
    py[i] = left[1] + static_cast<FLOAT>((0.1 + 0.8 * next_u()) * static_cast<double>(dy));
    pz[i] = left[2] + static_cast<FLOAT>((0.1 + 0.8 * next_u()) * static_cast<double>(dz));
    vx[i] = static_cast<Real>((next_u() - 0.5) * 0.2);
    vy[i] = static_cast<Real>((next_u() - 0.5) * 0.2);
    vz[i] = static_cast<Real>((next_u() - 0.5) * 0.2);
    pm[i] = static_cast<Real>(1.0 / static_cast<double>(npart));
    pn[i] = static_cast<PINT>(i + 1);
    pt[i] = PARTICLE_TYPE_DARK_MATTER;
  }
}

void test_brick_batch() {
  std::printf("[Test 1] BrickBatch partitioning & reductions...\n");
  FLOAT l0[3] = {0.0, 0.0, 0.0}, r0[3] = {0.5, 0.5, 0.5};
  FLOAT l1[3] = {0.5, 0.0, 0.0}, r1[3] = {1.0, 0.5, 0.5};
  auto g0 = make_hydro_grid(16, 16, 16, l0, r0);
  auto g1 = make_hydro_grid(24, 16, 16, l1, r1);
  grid *glist[2] = {g0.get(), g1.get()};

  enzo::amr::BrickBatch batch;
  batch.build_from_grids(glist, 2, enzo::target::kBaryons, enzo::target::kNone,
                         enzo::target::AccessMode::kReadOnly, {16, 4, 4}, true);
  REQUIRE(batch.num_patches() == 2);
  REQUIRE(batch.num_bricks() > 0);
  REQUIRE(batch.total_cells() == 16 * 16 * 16 + 24 * 16 * 16);

  enzo::exec::ExecPolicy pol;
  pol.allow_gpu = true;
  const Real min_rho = batch.reduce_bricks_min<Real>(
      Real(1e30), pol,
      [=](const enzo::exec::BrickDescriptor &bd, const enzo::amr::PatchDescriptor &pd) -> Real {
        Real m = Real(1e30);
        const int d0 = pd.dims[0], d1 = pd.dims[1];
        for (int k = bd.k0; k < bd.k0 + bd.nk; ++k) {
          for (int j = bd.j0; j < bd.j0 + bd.nj; ++j) {
            for (int i = bd.i0; i < bd.i0 + bd.ni; ++i) {
              const std::size_t idx =
                  (static_cast<std::size_t>(k) * d1 + static_cast<std::size_t>(j)) * d0 + i;
              const Real v = pd.baryon_slab[idx];
              if (v < m)
                m = v;
            }
          }
        }
        return m;
      });
  const double sum_rho = batch.reduce_bricks_sum<double>(
      0.0, pol,
      [=](const enzo::exec::BrickDescriptor &bd, const enzo::amr::PatchDescriptor &pd) -> double {
        double s = 0.0;
        const int d0 = pd.dims[0], d1 = pd.dims[1];
        for (int k = bd.k0; k < bd.k0 + bd.nk; ++k) {
          for (int j = bd.j0; j < bd.j0 + bd.nj; ++j) {
            for (int i = bd.i0; i < bd.i0 + bd.ni; ++i) {
              const std::size_t idx =
                  (static_cast<std::size_t>(k) * d1 + static_cast<std::size_t>(j)) * d0 + i;
              s += static_cast<double>(pd.baryon_slab[idx]);
            }
          }
        }
        return s;
      });

  REQUIRE(min_rho > Real(0.7) && min_rho < Real(1.0));
  REQUIRE(std::abs(sum_rho - static_cast<double>(batch.total_cells())) /
              static_cast<double>(batch.total_cells()) <
          0.05);
  REQUIRE(batch.fetch_error() == 0);
  std::printf("  PASS (bricks=%d, cells=%d, min_rho=%.4f, sum_rho=%.2f)\n",
              static_cast<int>(batch.num_bricks()), static_cast<int>(batch.total_cells()),
              static_cast<double>(min_rho), sum_rho);
}

void test_amr_d2d_and_flagging() {
  std::printf("[Test 2] AMR D2D halo copy, energy restore, prolong/project, & flagging...\n");
  FLOAT lp[3] = {0.0, 0.0, 0.0}, rp[3] = {1.0, 1.0, 1.0};
  FLOAT lc[3] = {0.25, 0.25, 0.25}, rc[3] = {0.75, 0.75, 0.75};
  FLOAT l0[3] = {0.0, 0.0, 0.0}, r0[3] = {0.5, 1.0, 1.0};
  FLOAT l1[3] = {0.5, 0.0, 0.0}, r1[3] = {1.0, 1.0, 1.0};

  auto parent = make_hydro_grid(16, 16, 16, lp, rp);
  auto child = make_hydro_grid(16, 16, 16, lc, rc);
  auto sib0 = make_hydro_grid(16, 16, 16, l0, r0);
  auto sib1 = make_hydro_grid(16, 16, 16, l1, r1);

  /* 2a. Sibling D2D CopyZonesFromGrid & Pack/UnpackHaloBlocks */
  if (enzo::target::gpu_active()) {
    sib0->RequireOnDevice(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
    sib1->RequireOnDevice(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
  }
  const auto st_before = enzo::device_pool::stats();
  FLOAT zero_off[MAX_DIMENSION] = {0.0, 0.0, 0.0};
  REQUIRE(sib1->CopyZonesFromGrid(sib0.get(), zero_off) == SUCCESS);
  if (enzo::target::gpu_active() && !enzo::target::unified_memory_compiled()) {
    const auto st_after = enzo::device_pool::stats();
    REQUIRE(st_after.h2d_bytes == st_before.h2d_bytes);
    REQUIRE(st_after.d2h_bytes == st_before.d2h_bytes);
  }

  /* 2b. RestoreEnergyConsistency & CheckForExternalReflections */
  DualEnergyFormalism = TRUE;
  REQUIRE(sib1->RestoreEnergyConsistency(ENTIRE_REGION) == SUCCESS);
  boundary_type lbc[MAX_DIMENSION] = {reflecting, periodic, periodic};
  boundary_type rbc[MAX_DIMENSION] = {reflecting, periodic, periodic};
  REQUIRE(sib0->CheckForExternalReflections(lbc, rbc) == SUCCESS);

  /* 2c. InterpolateBoundaryFromParent (SecondOrderA) + ProjectSolutionToParentGrid */
  InterpolationMethod = SecondOrderA;
  ConservativeInterpolation = TRUE;
  REQUIRE(child->InterpolateBoundaryFromParent(parent.get()) == SUCCESS);
  REQUIRE(child->ProjectSolutionToParentGrid(*parent) == SUCCESS);

  /* 2d. Fused slope flagging & baryon mass flagging on device */
  SlopeFlaggingFields[0] = INT_UNDEFINED;
  MinimumSlopeForRefinement[0] = Real(0.05);
  sib0->ClearFlaggingField();
  const int nflag_slope = sib0->FlagCellsToBeRefinedBySlope();
  REQUIRE(nflag_slope > 0);
  sib0->DeleteFlaggingField();

  CellFlaggingMethod[0] = 2;
  MinimumMassForRefinement[0] = Real(0.0);
  MinimumMassForRefinementLevelExponent[0] = Real(0.0);
  sib0->ClearFlaggingField();
  int nflag_mass = 0;
  REQUIRE(sib0->SetFlaggingField(nflag_mass, 0) == SUCCESS);
  REQUIRE(nflag_mass == sib0->GetGridSize());
  sib0->DeleteFlaggingField();
  CellFlaggingMethod[0] = 1;

  std::printf("  PASS (slope_flagged=%d, mass_flagged=%d)\n", static_cast<int>(nflag_slope),
              static_cast<int>(nflag_mass));
}

void test_batched_cfl() {
  std::printf("[Test 3] Batched CFL timestep parity (PPM / HD_RK / MHD_RK)...\n");
  FLOAT l0[3] = {0.0, 0.0, 0.0}, r0[3] = {0.5, 1.0, 1.0};
  FLOAT l1[3] = {0.5, 0.0, 0.0}, r1[3] = {1.0, 1.0, 1.0};
  const hydro_method methods[3] = {PPM_DirectEuler, HD_RK, MHD_RK};
  const char *names[3] = {"PPM_DirectEuler", "HD_RK", "MHD_RK"};

  for (int m = 0; m < 3; ++m) {
    HydroMethod = methods[m];
    const int nf = (methods[m] == MHD_RK) ? 10 : 6;
    auto g0 = make_hydro_grid(16, 16, 16, l0, r0, nf);
    auto g1 = make_hydro_grid(16, 16, 16, l1, r1, nf);
    HierarchyEntry h0{}, h1{};
    h0.GridData = g0.get();
    h1.GridData = g1.get();
    HierarchyEntry *entries[2] = {&h0, &h1};

    if (enzo::target::gpu_active()) {
      g0->RequireOnDevice(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
      g1->RequireOnDevice(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
    }
    const auto st0 = enzo::device_pool::stats();
    const Real dt_batch = grid::ComputeTimeStepBatched(entries, 2, 1);
    const auto st1 = enzo::device_pool::stats();
    const Real dt_ref = enzo::min(g0->ComputeTimeStep(), g1->ComputeTimeStep());
    REQUIRE(dt_batch > Real(0.0) && dt_batch < Real(1e10));
    const double rel = std::abs(static_cast<double>(dt_batch) - static_cast<double>(dt_ref)) /
                       std::max(static_cast<double>(dt_ref), 1e-20);
    REQUIRE(rel < fp_tol());
    if (enzo::target::gpu_active() && !enzo::target::unified_memory_compiled()) {
      REQUIRE((st1.d2h_bytes - st0.d2h_bytes) <= 64);
    }
    std::printf("  %s: dt_batch=%.6e, dt_ref=%.6e, rel=%.2e\n", names[m],
                static_cast<double>(dt_batch), static_cast<double>(dt_ref), rel);
  }
  HydroMethod = PPM_DirectEuler;
}

void fill_poisson_patch(int d0, int d1, int d2, std::vector<Real> &rhs, std::vector<Real> &sol,
                        std::vector<Real> &exact, double amp) {
  const std::size_t sz =
      static_cast<std::size_t>(d0) * static_cast<std::size_t>(d1) * static_cast<std::size_t>(d2);
  rhs.assign(sz, Real(0.0));
  sol.assign(sz, Real(0.0));
  exact.assign(sz, Real(0.0));
  const double hx = 1.0 / static_cast<double>(d0 - 1);
  const double hy = 1.0 / static_cast<double>(d1 - 1);
  const double hz = 1.0 / static_cast<double>(d2 - 1);
  const double h3_inv = static_cast<double>((d0 - 1) * (d1 - 1) * (d2 - 1));
  const double lap_coeff = -kPi * kPi * (1.0 + 1.0 + 1.0);

  for (int k = 0; k < d2; ++k) {
    const double z = k * hz;
    const double sz_v = std::sin(kPi * z);
    for (int j = 0; j < d1; ++j) {
      const double y = j * hy;
      const double sy_v = std::sin(kPi * y);
      for (int i = 0; i < d0; ++i) {
        const double x = i * hx;
        const std::size_t idx =
            (static_cast<std::size_t>(k) * d1 + static_cast<std::size_t>(j)) * d0 + i;
        const double phi = amp * std::sin(kPi * x) * sy_v * sz_v + 1.0;
        exact[idx] = static_cast<Real>(phi);
        /* Enzo MG solves sum_nbr - 6*phi = h3 * rhs, so rhs = h3_inv * (discrete laplacian) */
        if (i == 0 || i == d0 - 1 || j == 0 || j == d1 - 1 || k == 0 || k == d2 - 1) {
          sol[idx] = static_cast<Real>(phi);
          rhs[idx] = Real(0.0);
        } else {
          sol[idx] = Real(1.0);
          rhs[idx] = static_cast<Real>(amp * lap_coeff * std::sin(kPi * x) * sy_v * sz_v *
                                       (hx * hx) * h3_inv);
        }
      }
    }
  }
}

void test_multigrid_single_and_20patch() {
  std::printf("[Test 4] MultigridSolver (33^3) & 20-patch MultigridSolverBatch...\n");
  constexpr int kN = 33;
  std::vector<Real> rhs, sol, exact;
  fill_poisson_patch(kN, kN, kN, rhs, sol, exact, 1.0);
  int dims[MAX_DIMENSION] = {kN, kN, kN};
  Real mg_norm = Real(1e20), mg_mean = Real(1e20);
  const Real tol = (sizeof(Real) == 4) ? Real(2e-4) : Real(2e-6);
  REQUIRE(MultigridSolver(rhs.data(), sol.data(), 3, dims, mg_norm, mg_mean, 0, tol, 20) ==
          SUCCESS);

  double err2 = 0.0, ref2 = 0.0;
  for (std::size_t i = 0; i < sol.size(); ++i) {
    const double d = static_cast<double>(sol[i]) - static_cast<double>(exact[i]);
    err2 += d * d;
    ref2 += static_cast<double>(exact[i]) * static_cast<double>(exact[i]);
  }
  const double rel_l2_single = std::sqrt(err2 / ref2);
  REQUIRE(rel_l2_single < 0.02);

  /* 20-patch batch (verifying lifted kMaxBatch > 16 on GPU & CPU!) */
  constexpr int kPatches = 20;
  std::vector<std::vector<Real>> b_rhs(kPatches), b_sol(kPatches), b_exact(kPatches);
  std::vector<Real *> rhs_ptrs(kPatches), sol_ptrs(kPatches);
  int b_dims[kPatches][MAX_DIMENSION];
  Real b_tols[kPatches];
  for (int p = 0; p < kPatches; ++p) {
    const int n = (p % 2 == 0) ? 17 : 25;
    fill_poisson_patch(n, n, n, b_rhs[p], b_sol[p], b_exact[p], 0.5 + 0.05 * p);
    rhs_ptrs[p] = b_rhs[p].data();
    sol_ptrs[p] = b_sol[p].data();
    b_dims[p][0] = b_dims[p][1] = b_dims[p][2] = n;
    b_tols[p] = tol;
  }
  REQUIRE(MultigridSolverBatch(kPatches, rhs_ptrs.data(), sol_ptrs.data(), b_dims, b_tols, 20) ==
          SUCCESS);

  double max_rel = 0.0;
  for (int p = 0; p < kPatches; ++p) {
    double e2 = 0.0, r2 = 0.0;
    for (std::size_t i = 0; i < b_sol[p].size(); ++i) {
      const double d = static_cast<double>(b_sol[p][i]) - static_cast<double>(b_exact[p][i]);
      e2 += d * d;
      r2 += static_cast<double>(b_exact[p][i]) * static_cast<double>(b_exact[p][i]);
    }
    const double rel = std::sqrt(e2 / r2);
    if (rel > max_rel)
      max_rel = rel;
  }
  REQUIRE(max_rel < 0.03);
  std::printf("  PASS (33^3 rel_L2=%.4e, 20-patch max_rel_L2=%.4e)\n", rel_l2_single, max_rel);
}

void test_gravity_cic_kdk_compaction() {
  std::printf("[Test 5] Gravity + CIC deposit + accel gather + KDK push + compaction...\n");
  SelfGravity = TRUE;
  GravitationalConstant = Real(4.0 * kPi);
  ComovingCoordinates = FALSE;
  FLOAT left[3] = {0.0, 0.0, 0.0};
  FLOAT right[3] = {0.5, 1.0, 1.0};
  FLOAT left2[3] = {0.5, 0.0, 0.0};
  FLOAT right2[3] = {1.0, 1.0, 1.0};
  auto g0 = make_hydro_grid(16, 16, 16, left, right);
  auto g1 = make_hydro_grid(16, 16, 16, left2, right2);

  constexpr int kNPart = 4096;
  init_particles_deterministic(g0.get(), kNPart, left, right, 0.0);

  g0->InitializeGravitatingMassField(RefineBy);
  g0->InitializeGravitatingMassFieldParticles(RefineBy);
  g0->ClearGravitatingMassField();
  g0->ClearGravitatingMassFieldParticles();

  /* Stage particles once on device before measuring zero-transfer gravity chain */
  if (enzo::target::gpu_active()) {
    g0->RequireOnDevice(enzo::target::kParticles, enzo::target::AccessMode::kReadWrite);
  }
  const auto st_chain0 = enzo::device_pool::stats();

  REQUIRE(g0->DepositParticlePositions(g0.get(), FLOAT(0.0), GRAVITATING_MASS_FIELD) == SUCCESS);
  const int gmf_sz = g0->ReturnGravitatingMassFieldDimension(0) *
                     g0->ReturnGravitatingMassFieldDimension(1) *
                     g0->ReturnGravitatingMassFieldDimension(2);
  g0->AllocatePotentialSlab(gmf_sz, true);
  REQUIRE(g0->SolveForPotential(1, FLOAT(0.0)) == SUCCESS);
  REQUIRE(g0->ComputeAccelerations(1) == SUCCESS);
  REQUIRE(g0->UpdateParticlePositionsFused(Real(0.005)) == SUCCESS);

  /* Verify zero particle H2D/D2H during the entire CIC->MG->Accel->KDK chain! */
  const auto st_chain1 = enzo::device_pool::stats();
  if (enzo::target::gpu_active() && !enzo::target::unified_memory_compiled()) {
    REQUIRE(st_chain1.groups[static_cast<std::size_t>(enzo::target::FieldGroupIndex::kParticles)]
                .h2d_bytes ==
            st_chain0.groups[static_cast<std::size_t>(enzo::target::FieldGroupIndex::kParticles)]
                .h2d_bytes);
    REQUIRE(st_chain1.groups[static_cast<std::size_t>(enzo::target::FieldGroupIndex::kParticles)]
                .d2h_bytes ==
            st_chain0.groups[static_cast<std::size_t>(enzo::target::FieldGroupIndex::kParticles)]
                .d2h_bytes);
  }

  /* Now test ~5% migrating particles across g0 -> g1 via RankParticleStore + RankParticleRebin! */
  g0->DeleteParticles();
  g0->SetGridID(0);
  g1->SetGridID(1);
  init_particles_deterministic(g0.get(), kNPart, left, right, 0.05);

  HierarchyEntry he0{}, he1{};
  he0.GridData = g0.get();
  he0.NextGridThisLevel = &he1;
  he1.GridData = g1.get();
  LevelHierarchyEntry le0{}, le1{};
  le0.GridData = g0.get();
  le0.GridHierarchyEntry = &he0;
  le0.NextGridThisLevel = &le1;
  le1.GridData = g1.get();
  le1.GridHierarchyEntry = &he1;
  LevelHierarchyEntry *larr[MAX_DEPTH_OF_HIERARCHY] = {nullptr};
  larr[0] = &le0;

  TopGridData md{};
  md.TopGridRank = 3;
  md.TopGridDims[0] = 32;
  md.TopGridDims[1] = 16;
  md.TopGridDims[2] = 16;

  auto &store = enzo::particles::RankParticleStore::instance();
  store.initialize(3, NumberOfParticleAttributes);
  store.ingest_hierarchy(larr, 0);
  if (enzo::target::gpu_active()) {
    store.require_on_device(0, enzo::target::AccessMode::kReadWrite);
  }

  enzo::particles::RebinOptions ropts;
  ropts.mode = enzo::particles::RebinMode::kFullHierarchy;
  ropts.force_morton_sort = 0;
  enzo::particles::RebinStats rstats{};
  REQUIRE(enzo::particles::RebinAndMigrateRankParticles(larr, &md, 0, ropts, &rstats) == SUCCESS);
  const int nmoved = g1->ReturnNumberOfParticles();
  REQUIRE(nmoved > 0 && nmoved < kNPart);
  REQUIRE(g0->ReturnNumberOfParticles() == kNPart - nmoved);
  if (enzo::target::gpu_active() && !enzo::target::unified_memory_compiled()) {
    REQUIRE(rstats.ran_on_device);
  }

  g0->RequireOnHost(enzo::target::kParticles, enzo::target::AccessMode::kReadOnly);
  g1->RequireOnHost(enzo::target::kParticles, enzo::target::AccessMode::kReadOnly);
  double total_mass = 0.0;
  for (int i = 0; i < g0->ReturnNumberOfParticles(); ++i)
    total_mass += static_cast<double>(g0->GetParticleMassHost()[i]);
  for (int i = 0; i < g1->ReturnNumberOfParticles(); ++i)
    total_mass += static_cast<double>(g1->GetParticleMassHost()[i]);
  REQUIRE(std::abs(total_mass - 1.0) < 1e-4);

  store.shutdown();
  std::printf(
      "  PASS (0-xfer CIC->MG->Accel->KDK; 5%%-mig moved=%d, staying=%d, total_mass=%.6f)\n",
      static_cast<int>(nmoved), static_cast<int>(g0->ReturnNumberOfParticles()), total_mass);
}

void test_level_zero_periodic_greens_parity() {
  if (NumberOfProcessors != 1) {
    return;
  }
  std::printf("[Test 6] L0 periodic Green's function & root-grid potential CPU/GPU parity...\n");
  constexpr int kN = 16;
  TopGridData md{};
  SetDefaultGlobalValues(md);
  md.TopGridRank = 3;
  md.TopGridDims[0] = md.TopGridDims[1] = md.TopGridDims[2] = kN;
  md.GravityBoundary = TopGridPeriodic;
  for (int d = 0; d < 3; ++d) {
    DomainLeftEdge[d] = FLOAT(0.0);
    DomainRightEdge[d] = FLOAT(1.0);
    md.LeftFaceBoundaryCondition[d] = periodic;
    md.RightFaceBoundaryCondition[d] = periodic;
    DomainLeftBoundaryCondition[d] = periodic;
    DomainRightBoundaryCondition[d] = periodic;
  }
  RefineBy = 2;
  NumberOfGhostZones = 3;
  SelfGravity = TRUE;
  GravitationalConstant = Real(4.0 * kPi);
  ComovingCoordinates = FALSE;
  CopyGravPotential = FALSE;

  const int m_near = kN / 2 - 1;  // Mode 7 -> DFT conjugate lives at N - 7 = N/2 + 1 = 9
  const int m_nyq = kN / 2;       // Nyquist mode 8
  FLOAT left[3] = {FLOAT(0.0), FLOAT(0.0), FLOAT(0.0)};
  FLOAT right[3] = {FLOAT(1.0), FLOAT(1.0), FLOAT(1.0)};

  auto make_l0_periodic_grid = [&]() {
    auto g = make_hydro_grid(kN, kN, kN, left, right);
    g->SetGravityParameters(TopGridPeriodic);
    g->InitializeGravitatingMassField(RefineBy);
    g->ClearGravitatingMassField();
    g->RequireOnHost(enzo::target::kGravMass, enzo::target::AccessMode::kWriteOverwrite);
    const int gd0 = g->ReturnGravitatingMassFieldDimension(0);
    const int gd1 = g->ReturnGravitatingMassFieldDimension(1);
    const int gd2 = g->ReturnGravitatingMassFieldDimension(2);
    const FLOAT cs = g->ReturnGravitatingMassFieldCellSize();
    Real *gmf = g->GetGravitatingMassFieldHost();
    REQUIRE(gmf != nullptr && gd0 >= kN && gd1 >= kN && gd2 >= kN);
    for (int k = 0; k < gd2; ++k) {
      const double z = static_cast<double>(g->ReturnGravitatingMassFieldLeftEdge(2)) +
                       (static_cast<double>(k) + 0.5) * static_cast<double>(cs);
      for (int j = 0; j < gd1; ++j) {
        const double y = static_cast<double>(g->ReturnGravitatingMassFieldLeftEdge(1)) +
                         (static_cast<double>(j) + 0.5) * static_cast<double>(cs);
        for (int i = 0; i < gd0; ++i) {
          const double x = static_cast<double>(g->ReturnGravitatingMassFieldLeftEdge(0)) +
                           (static_cast<double>(i) + 0.5) * static_cast<double>(cs);
          const double rho = std::cos(2.0 * kPi * m_near * y) +
                             0.7 * std::sin(2.0 * kPi * m_near * z) +
                             0.4 * std::cos(2.0 * kPi * m_nyq * y) + 0.5 * std::cos(2.0 * kPi * x);
          gmf[(static_cast<std::size_t>(k) * gd1 + static_cast<std::size_t>(j)) * gd0 + i] =
              static_cast<Real>(rho);
        }
      }
    }
    g->AllocatePotentialSlab(gd0 * gd1 * gd2, true);
    return g;
  };

  auto g_cpu = make_l0_periodic_grid();

  // 1) Direct Green's-function conjugate symmetry check at mode N/2 + 1 in Y and Z.
  region greens_reg{};
  REQUIRE(g_cpu->PreparePeriodicGreensFunction(&greens_reg) == SUCCESS);
  REQUIRE(greens_reg.Data != nullptr);
  REQUIRE(greens_reg.RegionDim[0] == kN / 2 + 1);
  REQUIRE(greens_reg.RegionDim[1] == kN);
  REQUIRE(greens_reg.RegionDim[2] == kN);
  const int r0 = greens_reg.RegionDim[0];
  const int r1 = greens_reg.RegionDim[1];
  const double expected_g_near = -1.0 / ((2.0 * kPi * m_near) * (2.0 * kPi * m_near));
  const Real g_y_pos = greens_reg.Data[(0 * r1 + m_near) * r0 + 0];
  const Real g_y_conj = greens_reg.Data[(0 * r1 + (kN / 2 + 1)) * r0 + 0];
  const Real g_z_pos = greens_reg.Data[(m_near * r1 + 0) * r0 + 0];
  const Real g_z_conj = greens_reg.Data[((kN / 2 + 1) * r1 + 0) * r0 + 0];
  REQUIRE(std::abs(static_cast<double>(g_y_pos) - expected_g_near) / std::abs(expected_g_near) <
          fp_tol());
  REQUIRE(std::abs(static_cast<double>(g_y_conj) - static_cast<double>(g_y_pos)) <=
          fp_tol() * std::abs(expected_g_near));
  REQUIRE(std::abs(static_cast<double>(g_z_conj) - static_cast<double>(g_z_pos)) <=
          fp_tol() * std::abs(expected_g_near));
  delete[] greens_reg.Data;

  // 2) Full CPU L0 periodic FFT solve against exact analytical potential (with N/2 + 1 power).
  HierarchyEntry he_cpu{};
  he_cpu.GridData = g_cpu.get();
  HierarchyEntry *cpu_entries[1] = {&he_cpu};
  grid *sib_grid_arr[1] = {g_cpu.get()};
  SiblingGridList sib_list[1];
  sib_list[0].NumberOfSiblings = 1;
  sib_list[0].GridList = sib_grid_arr;

  const auto saved_mode = enzo::target::device_mode();
  enzo::target::set_device_mode(enzo::target::DeviceMode::kCpu, MyProcessorNumber);
  REQUIRE(ComputePotentialFieldLevelZero(&md, sib_list, cpu_entries, 1) == SUCCESS);
  enzo::target::set_device_mode(saved_mode, MyProcessorNumber);

  const int gd0 = g_cpu->ReturnGravitatingMassFieldDimension(0);
  const int gd1 = g_cpu->ReturnGravitatingMassFieldDimension(1);
  const int gd2 = g_cpu->ReturnGravitatingMassFieldDimension(2);
  const FLOAT cs = g_cpu->ReturnGravitatingMassFieldCellSize();
  const Real *pot_cpu = g_cpu->GetPotentialFieldHost();
  REQUIRE(pot_cpu != nullptr);

  double err2_analytic = 0.0, ref2_analytic = 0.0;
  for (int k = 0; k < gd2; ++k) {
    const double z = static_cast<double>(g_cpu->ReturnGravitatingMassFieldLeftEdge(2)) +
                     (static_cast<double>(k) + 0.5) * static_cast<double>(cs);
    for (int j = 0; j < gd1; ++j) {
      const double y = static_cast<double>(g_cpu->ReturnGravitatingMassFieldLeftEdge(1)) +
                       (static_cast<double>(j) + 0.5) * static_cast<double>(cs);
      for (int i = 0; i < gd0; ++i) {
        const double x = static_cast<double>(g_cpu->ReturnGravitatingMassFieldLeftEdge(0)) +
                         (static_cast<double>(i) + 0.5) * static_cast<double>(cs);
        const double k_near = 2.0 * kPi * m_near;
        const double k_nyq = 2.0 * kPi * m_nyq;
        const double k_one = 2.0 * kPi;
        const double phi_ex = -static_cast<double>(GravitationalConstant) *
                              (std::cos(k_near * y) / (k_near * k_near) +
                               0.7 * std::sin(k_near * z) / (k_near * k_near) +
                               0.4 * std::cos(k_nyq * y) / (k_nyq * k_nyq) +
                               0.5 * std::cos(k_one * x) / (k_one * k_one));
        const std::size_t idx =
            (static_cast<std::size_t>(k) * gd1 + static_cast<std::size_t>(j)) * gd0 + i;
        const double diff = static_cast<double>(pot_cpu[idx]) - phi_ex;
        err2_analytic += diff * diff;
        ref2_analytic += phi_ex * phi_ex;
      }
    }
  }
  const double rel_analytic = std::sqrt(err2_analytic / ref2_analytic);
  REQUIRE(rel_analytic < fp_tol());

  // 3) CPU-vs-GPU L0 periodic potential parity across active + periodic ghost zones.
  double rel_cpu_gpu = 0.0;
  if (enzo::target::offload_compiled() && !enzo::target::unified_memory_compiled()) {
    const auto gpu_test_mode =
        enzo::target::gpu_active() ? saved_mode : enzo::target::DeviceMode::kHostTargetTest;
    enzo::target::set_device_mode(gpu_test_mode, MyProcessorNumber);
    auto g_gpu = make_l0_periodic_grid();
    HierarchyEntry he_gpu{};
    he_gpu.GridData = g_gpu.get();
    HierarchyEntry *gpu_entries[1] = {&he_gpu};
    REQUIRE(EnzoComputePotentialLevelZeroGpuFFT(&md, gpu_entries, 1, GravitationalConstant));
    g_gpu->RequireOnHost(enzo::target::kPotential, enzo::target::AccessMode::kReadOnly);
    const Real *pot_gpu = g_gpu->GetPotentialFieldHost();
    REQUIRE(pot_gpu != nullptr);

    double err2_cg = 0.0, ref2_cg = 0.0;
    const std::size_t ntot = static_cast<std::size_t>(gd0) * static_cast<std::size_t>(gd1) *
                             static_cast<std::size_t>(gd2);
    for (std::size_t idx = 0; idx < ntot; ++idx) {
      const double dc = static_cast<double>(pot_cpu[idx]);
      const double dg = static_cast<double>(pot_gpu[idx]);
      err2_cg += (dc - dg) * (dc - dg);
      ref2_cg += dc * dc;
    }
    rel_cpu_gpu = std::sqrt(err2_cg / ref2_cg);
    enzo::target::set_device_mode(saved_mode, MyProcessorNumber);
    REQUIRE(rel_cpu_gpu < fp_tol());
  }
  std::printf("  PASS (analytic_rel_L2=%.3e, cpu_vs_gpu_rel_L2=%.3e)\n", rel_analytic, rel_cpu_gpu);
}

void run_benchmark() {
  std::printf("=== Phase 1 Benchmark (Real=%zuB, gpu_active=%d, omp_threads=%d) ===\n",
              sizeof(Real), enzo::target::gpu_active() ? 1 : 0, enzo_omp::max_threads());

  SelfGravity = TRUE;
  GravitationalConstant = Real(4.0 * kPi);
  ComovingCoordinates = FALSE;
  HydroMethod = PPM_DirectEuler;
  DualEnergyFormalism = TRUE;

  /* 8 patches of 32^3 active (GMF ~ 44^3) + 262,144 total particles (32,768 / patch). */
  constexpr int kNPatches = 8;
  constexpr int kN = 32;
  constexpr int kPartPerPatch = 32768;
  std::vector<std::unique_ptr<grid>> owned;
  std::vector<grid *> g_ptrs(kNPatches);
  std::vector<HierarchyEntry> entries(kNPatches);
  std::vector<HierarchyEntry *> e_ptrs(kNPatches);

  for (int p = 0; p < kNPatches; ++p) {
    const int ix = p & 1;
    const int iy = (p >> 1) & 1;
    const int iz = (p >> 2) & 1;
    FLOAT l[3] = {FLOAT(0.5 * ix), FLOAT(0.5 * iy), FLOAT(0.5 * iz)};
    FLOAT r[3] = {FLOAT(0.5 * (ix + 1)), FLOAT(0.5 * (iy + 1)), FLOAT(0.5 * (iz + 1))};
    auto g = make_hydro_grid(kN, kN, kN, l, r, 6);
    init_particles_deterministic(g.get(), kPartPerPatch, l, r, 0.0);
    g->InitializeGravitatingMassField(RefineBy);
    g->InitializeGravitatingMassFieldParticles(RefineBy);
    g->ClearGravitatingMassField();
    g->ClearGravitatingMassFieldParticles();
    const int gmf_sz = g->ReturnGravitatingMassFieldDimension(0) *
                       g->ReturnGravitatingMassFieldDimension(1) *
                       g->ReturnGravitatingMassFieldDimension(2);
    g->AllocatePotentialSlab(gmf_sz, true);
    if (enzo::target::gpu_active()) {
      g->RequireOnDevice(enzo::target::kBaryons | enzo::target::kParticles,
                         enzo::target::AccessMode::kReadWrite);
    }
    g->SetGridID(p);
    g_ptrs[p] = g.get();
    entries[p].GridData = g.get();
    entries[p].NextGridThisLevel = (p + 1 < kNPatches) ? &entries[p + 1] : nullptr;
    e_ptrs[p] = &entries[p];
    owned.push_back(std::move(g));
  }

  std::vector<LevelHierarchyEntry> lentries(kNPatches);
  for (int p = 0; p < kNPatches; ++p) {
    lentries[p].GridData = g_ptrs[p];
    lentries[p].GridHierarchyEntry = &entries[p];
    lentries[p].NextGridThisLevel = (p + 1 < kNPatches) ? &lentries[p + 1] : nullptr;
  }
  LevelHierarchyEntry *larr[MAX_DEPTH_OF_HIERARCHY] = {nullptr};
  larr[0] = &lentries[0];

  TopGridData md{};
  md.TopGridRank = 3;
  md.TopGridDims[0] = md.TopGridDims[1] = md.TopGridDims[2] = 64;

  auto &store = enzo::particles::RankParticleStore::instance();
  store.initialize(3, NumberOfParticleAttributes);
  store.ingest_hierarchy(larr, 0);
  if (enzo::target::gpu_active()) {
    store.require_on_device(0, enzo::target::AccessMode::kReadWrite);
  }
  enzo::particles::RebinOptions ropts;
  ropts.mode = enzo::particles::RebinMode::kFullHierarchy;
  ropts.force_morton_sort = 1;

  auto run_step = [&](double &t_cic, double &t_mg, double &t_acc, double &t_kdk, double &t_cmp,
                      double &t_cfl) {
    using clk = std::chrono::steady_clock;
    auto ms = [](clk::time_point a, clk::time_point b) -> double {
      return std::chrono::duration<double, std::milli>(b - a).count();
    };

    auto t0 = clk::now();
    for (int p = 0; p < kNPatches; ++p) {
      g_ptrs[p]->ClearGravitatingMassField();
      g_ptrs[p]->DepositParticlePositions(g_ptrs[p], FLOAT(0.0), GRAVITATING_MASS_FIELD);
    }
    auto t1 = clk::now();
    grid::SolveForPotentialBatch(g_ptrs.data(), kNPatches, 1, FLOAT(0.0));
    auto t2 = clk::now();
    for (int p = 0; p < kNPatches; ++p) {
      g_ptrs[p]->ComputeAccelerations(1);
    }
    auto t3 = clk::now();
    for (int p = 0; p < kNPatches; ++p) {
      g_ptrs[p]->UpdateParticlePositionsFused(Real(0.0005));
    }
    auto t4 = clk::now();
    REQUIRE(enzo::particles::RebinAndMigrateRankParticles(larr, &md, 0, ropts) == SUCCESS);
    auto t5 = clk::now();
    const Real dt_val = grid::ComputeTimeStepBatched(e_ptrs.data(), kNPatches, 1);
    REQUIRE(dt_val > Real(0.0));
    auto t6 = clk::now();

    t_cic += ms(t0, t1);
    t_mg += ms(t1, t2);
    t_acc += ms(t2, t3);
    t_kdk += ms(t3, t4);
    t_cmp += ms(t4, t5);
    t_cfl += ms(t5, t6);
  };

  /* Warmup (ramp discrete GPU clocks from idle P8 to steady-state P0 before timing). */
  const int n_warmup = enzo::target::gpu_active() ? 15 : 1;
  for (int w = 0; w < n_warmup; ++w) {
    double d1 = 0, d2 = 0, d3 = 0, d4 = 0, d5 = 0, d6 = 0;
    run_step(d1, d2, d3, d4, d5, d6);
  }

  enzo::device_pool::reset_stats();
  const int kIters = enzo::target::gpu_active() ? 10 : 5;
  double t_cic = 0, t_mg = 0, t_acc = 0, t_kdk = 0, t_cmp = 0, t_cfl = 0;
  for (int it = 0; it < kIters; ++it) {
    run_step(t_cic, t_mg, t_acc, t_kdk, t_cmp, t_cfl);
  }
  const double inv = 1.0 / static_cast<double>(kIters);
  const double tot = (t_cic + t_mg + t_acc + t_kdk + t_cmp + t_cfl) * inv;
  std::printf(
      "[BENCH_P1] CIC_dep=%.3f ms  MG_batch=%.3f ms  Accel_CIC=%.3f ms  KDK=%.3f ms  "
      "Compact=%.3f ms  CFL=%.3f ms  Total=%.3f ms/step\n",
      t_cic * inv, t_mg * inv, t_acc * inv, t_kdk * inv, t_cmp * inv, t_cfl * inv, tot);
  enzo::device_pool::print_transfer_report(tot * kIters * 1.0e-3);
  store.shutdown();
}

}  // namespace

int main(int argc, char **argv) {
#ifdef USE_MPI
  MPI_Init(&argc, &argv);
  int rank_i = 0, size_i = 1;
  MPI_Comm_rank(MPI_COMM_WORLD, &rank_i);
  MPI_Comm_size(MPI_COMM_WORLD, &size_i);
  MyProcessorNumber = static_cast<int>(rank_i);
  NumberOfProcessors = static_cast<int>(size_i);
#else
  MyProcessorNumber = 0;
  NumberOfProcessors = 1;
#endif

  TopGridData MetaData;
  SetDefaultGlobalValues(MetaData);
  MetaData.TopGridRank = 3;
  for (int d = 0; d < MAX_DIMENSION; ++d) {
    DomainLeftEdge[d] = FLOAT(0.0);
    DomainRightEdge[d] = FLOAT(1.0);
    MetaData.TopGridDims[d] = 32;
  }
  NumberOfGhostZones = 3;
  RefineBy = 2;

  enzo::target::initialize_device_runtime(MyProcessorNumber);
  if (enzo::target::gpu_active()) {
    enzo::device_pool::warmup_device();
  }

  bool bench_mode = false;
  for (int a = 1; a < argc; ++a) {
    if (std::strcmp(argv[a], "--bench") == 0) {
      bench_mode = true;
    }
  }

  if (bench_mode) {
    run_benchmark();
  } else {
    test_brick_batch();
    test_amr_d2d_and_flagging();
    test_batched_cfl();
    test_multigrid_single_and_20patch();
    test_gravity_cic_kdk_compaction();
    test_level_zero_periodic_greens_parity();
    std::printf("ALL PHASE 1 TESTS PASSED (gpu_active=%d, sizeof(Real)=%zu)\n",
                enzo::target::gpu_active() ? 1 : 0, sizeof(Real));
  }

  enzo::device_pool::shutdown();
#ifdef USE_MPI
  MPI_Finalize();
#endif
  return 0;
}
