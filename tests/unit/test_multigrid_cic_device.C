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
#include "Hierarchy.h"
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

Eint SetDefaultGlobalValues(TopGridData &MetaData);
Eint MultigridSolver(Real *RHS, Real *Solution, Eint Rank, Eint TopDims[], Real &norm, Real &mean,
                     Eint start_depth, Real tolerance, Eint max_iter);
Eint MultigridSolverBatch(Eint num_patches, Real *const RHS_in[], Real *const Sol_in[],
                          const Eint TopDims_in[][MAX_DIMENSION], const Real tol_in[],
                          Eint max_iter);

void my_exit(Eint status) {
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

std::unique_ptr<grid> make_hydro_grid(Eint nx, Eint ny, Eint nz, FLOAT left[3], FLOAT right[3],
                                      Eint nfields = 6) {
  auto g = std::make_unique<grid>();
  Eint dims[MAX_DIMENSION] = {nx + 2 * NumberOfGhostZones, ny + 2 * NumberOfGhostZones,
                              nz + 2 * NumberOfGhostZones};
  g->PrepareGrid(3, dims, left, right, 0);
  g->SetProcessorNumber(MyProcessorNumber);
  g->SetTime(FLOAT(0.0));
  g->SetTimeStep(Real(0.01));
  g->SetHydroParameters(Real(0.5), 0, 0, 0);
  g->SetGravityParameters(SubGridIsolated);

  Eint field_types[MAX_NUMBER_OF_BARYON_FIELDS];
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

  const Eint d0 = g->GetGridDimension(0);
  const Eint d1 = g->GetGridDimension(1);
  const Eint d2 = g->GetGridDimension(2);
  Real *slab = g->GetBaryonSlabHost();
  const Eint stride = g->GetBaryonFieldStride();
  for (Eint k = 0; k < d2; ++k) {
    for (Eint j = 0; j < d1; ++j) {
      for (Eint i = 0; i < d0; ++i) {
        const std::size_t idx =
            (static_cast<std::size_t>(k) * d1 + static_cast<std::size_t>(j)) * d0 + i;
        const double x = (static_cast<double>(i) + 0.5) / static_cast<double>(d0);
        const double y = (static_cast<double>(j) + 0.5) / static_cast<double>(d1);
        const double z = (static_cast<double>(k) + 0.5) / static_cast<double>(d2);
        const Real rho = static_cast<Real>(1.0 + 0.25 * std::sin(2.0 * kPi * x) *
                                                     std::cos(2.0 * kPi * y));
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

void init_particles_deterministic(grid *g, Eint npart, FLOAT left[3], FLOAT right[3],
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
  Eint *pt = g->GetParticleTypeHost();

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
  const Eint n_mig = static_cast<Eint>(static_cast<double>(npart) * mig_fraction);
  for (Eint i = 0; i < npart; ++i) {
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
        const Eint d0 = pd.dims[0], d1 = pd.dims[1];
        for (Eint k = bd.k0; k < bd.k0 + bd.nk; ++k) {
          for (Eint j = bd.j0; j < bd.j0 + bd.nj; ++j) {
            for (Eint i = bd.i0; i < bd.i0 + bd.ni; ++i) {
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
        const Eint d0 = pd.dims[0], d1 = pd.dims[1];
        for (Eint k = bd.k0; k < bd.k0 + bd.nk; ++k) {
          for (Eint j = bd.j0; j < bd.j0 + bd.nj; ++j) {
            for (Eint i = bd.i0; i < bd.i0 + bd.ni; ++i) {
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
  const Eint nflag_slope = sib0->FlagCellsToBeRefinedBySlope();
  REQUIRE(nflag_slope > 0);
  sib0->DeleteFlaggingField();

  CellFlaggingMethod[0] = 2;
  MinimumMassForRefinement[0] = Real(0.0);
  MinimumMassForRefinementLevelExponent[0] = Real(0.0);
  sib0->ClearFlaggingField();
  Eint nflag_mass = 0;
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
    UseMHD = (methods[m] == MHD_RK) ? TRUE : FALSE;
    const Eint nf = (methods[m] == MHD_RK) ? 10 : 6;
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
    const double rel =
        std::abs(static_cast<double>(dt_batch) - static_cast<double>(dt_ref)) /
        std::max(static_cast<double>(dt_ref), 1e-20);
    REQUIRE(rel < fp_tol());
    if (enzo::target::gpu_active() && !enzo::target::unified_memory_compiled()) {
      REQUIRE((st1.d2h_bytes - st0.d2h_bytes) <= 64);
    }
    std::printf("  %s: dt_batch=%.6e, dt_ref=%.6e, rel=%.2e\n", names[m],
                static_cast<double>(dt_batch), static_cast<double>(dt_ref), rel);
  }
  HydroMethod = PPM_DirectEuler;
  UseMHD = FALSE;
}

void fill_poisson_patch(Eint d0, Eint d1, Eint d2, std::vector<Real> &rhs, std::vector<Real> &sol,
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

  for (Eint k = 0; k < d2; ++k) {
    const double z = k * hz;
    const double sz_v = std::sin(kPi * z);
    for (Eint j = 0; j < d1; ++j) {
      const double y = j * hy;
      const double sy_v = std::sin(kPi * y);
      for (Eint i = 0; i < d0; ++i) {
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
  constexpr Eint kN = 33;
  std::vector<Real> rhs, sol, exact;
  fill_poisson_patch(kN, kN, kN, rhs, sol, exact, 1.0);
  Eint dims[MAX_DIMENSION] = {kN, kN, kN};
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
  constexpr Eint kPatches = 20;
  std::vector<std::vector<Real>> b_rhs(kPatches), b_sol(kPatches), b_exact(kPatches);
  std::vector<Real *> rhs_ptrs(kPatches), sol_ptrs(kPatches);
  Eint b_dims[kPatches][MAX_DIMENSION];
  Real b_tols[kPatches];
  for (Eint p = 0; p < kPatches; ++p) {
    const Eint n = (p % 2 == 0) ? 17 : 25;
    fill_poisson_patch(n, n, n, b_rhs[p], b_sol[p], b_exact[p], 0.5 + 0.05 * p);
    rhs_ptrs[p] = b_rhs[p].data();
    sol_ptrs[p] = b_sol[p].data();
    b_dims[p][0] = b_dims[p][1] = b_dims[p][2] = n;
    b_tols[p] = tol;
  }
  REQUIRE(MultigridSolverBatch(kPatches, rhs_ptrs.data(), sol_ptrs.data(), b_dims, b_tols, 20) ==
          SUCCESS);

  double max_rel = 0.0;
  for (Eint p = 0; p < kPatches; ++p) {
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

  constexpr Eint kNPart = 4096;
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
  const Eint gmf_sz = g0->ReturnGravitatingMassFieldDimension(0) *
                      g0->ReturnGravitatingMassFieldDimension(1) *
                      g0->ReturnGravitatingMassFieldDimension(2);
  g0->AllocatePotentialSlab(gmf_sz, true);
  REQUIRE(g0->SolveForPotential(1, FLOAT(0.0)) == SUCCESS);
  REQUIRE(g0->ComputeAccelerations(1) == SUCCESS);
  REQUIRE(g0->UpdateParticlePositionsFused(Real(0.005)) == SUCCESS);

  /* Compaction with 0 migrating particles -> 0 B particle D2H! */
  grid *all_grids[2] = {g0.get(), g1.get()};
  Eint top_dims[3] = {32, 16, 16};
  Eint layout[3] = {2, 1, 1};
  Eint gs0[3] = {0, 16, 32};
  Eint gs1[2] = {0, 16};
  Eint gs2[2] = {0, 16};
  Eint *gstart[3] = {gs0, gs1, gs2};
  Eint gmap[2] = {0, 1};
  Eint *num_to_move = new Eint[NumberOfProcessors];
  for (Eint p = 0; p < NumberOfProcessors; ++p)
    num_to_move[p] = 0;
  particle_data *mig_list = NULL;

  const auto st_mig0 = enzo::device_pool::stats();
  REQUIRE(g0->CompactAndExtractMigratingParticles(all_grids, 2, 0, top_dims, num_to_move, mig_list,
                                                  layout, gstart, gmap) == SUCCESS);
  const auto st_mig1 = enzo::device_pool::stats();
  REQUIRE(num_to_move[MyProcessorNumber] == 0);
  REQUIRE(g0->ReturnNumberOfParticles() == kNPart);
  if (enzo::target::gpu_active() && !enzo::target::unified_memory_compiled()) {
    REQUIRE(st_mig1.groups[static_cast<std::size_t>(enzo::target::FieldGroupIndex::kParticles)]
                .d2h_bytes ==
            st_mig0.groups[static_cast<std::size_t>(enzo::target::FieldGroupIndex::kParticles)]
                .d2h_bytes);
    /* Verify zero particle H2D/D2H during the entire CIC->MG->Accel->KDK chain! */
    REQUIRE(st_mig0.groups[static_cast<std::size_t>(enzo::target::FieldGroupIndex::kParticles)]
                .h2d_bytes ==
            st_chain0.groups[static_cast<std::size_t>(enzo::target::FieldGroupIndex::kParticles)]
                .h2d_bytes);
    REQUIRE(st_mig0.groups[static_cast<std::size_t>(enzo::target::FieldGroupIndex::kParticles)]
                .d2h_bytes ==
            st_chain0.groups[static_cast<std::size_t>(enzo::target::FieldGroupIndex::kParticles)]
                .d2h_bytes);
  }

  /* Now test ~5% migrating particles + COPY_IN on g1 -> exact particle & mass conservation! */
  g0->DeleteParticles();
  init_particles_deterministic(g0.get(), kNPart, left, right, 0.05);
  if (enzo::target::gpu_active()) {
    g0->RequireOnDevice(enzo::target::kParticles, enzo::target::AccessMode::kReadWrite);
  }
  REQUIRE(g0->CompactAndExtractMigratingParticles(all_grids, 2, 0, top_dims, num_to_move, mig_list,
                                                  layout, gstart, gmap) == SUCCESS);
  const Eint nmoved = num_to_move[MyProcessorNumber];
  REQUIRE(nmoved > 0 && nmoved < kNPart);
  REQUIRE(g0->ReturnNumberOfParticles() == kNPart - nmoved);
  REQUIRE(g1->CommunicationTransferParticles(all_grids, 2, 1, top_dims, num_to_move, 0, nmoved,
                                             mig_list, layout, gstart, gmap, COPY_IN) == SUCCESS);
  REQUIRE(g1->ReturnNumberOfParticles() == nmoved);

  g0->RequireOnHost(enzo::target::kParticles, enzo::target::AccessMode::kReadOnly);
  g1->RequireOnHost(enzo::target::kParticles, enzo::target::AccessMode::kReadOnly);
  double total_mass = 0.0;
  for (Eint i = 0; i < g0->ReturnNumberOfParticles(); ++i)
    total_mass += static_cast<double>(g0->GetParticleMassHost()[i]);
  for (Eint i = 0; i < g1->ReturnNumberOfParticles(); ++i)
    total_mass += static_cast<double>(g1->GetParticleMassHost()[i]);
  REQUIRE(std::abs(total_mass - 1.0) < 1e-4);

  delete[] mig_list;
  delete[] num_to_move;
  std::printf("  PASS (0-mig D2H=0 B; 5%%-mig moved=%d, staying=%d, total_mass=%.6f)\n",
              static_cast<int>(nmoved), static_cast<int>(g0->ReturnNumberOfParticles()),
              total_mass);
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
  constexpr Eint kNPatches = 8;
  constexpr Eint kN = 32;
  constexpr Eint kPartPerPatch = 32768;
  std::vector<std::unique_ptr<grid>> owned;
  std::vector<grid *> g_ptrs(kNPatches);
  std::vector<HierarchyEntry> entries(kNPatches);
  std::vector<HierarchyEntry *> e_ptrs(kNPatches);

  for (Eint p = 0; p < kNPatches; ++p) {
    const Eint ix = p & 1;
    const Eint iy = (p >> 1) & 1;
    const Eint iz = (p >> 2) & 1;
    FLOAT l[3] = {FLOAT(0.5 * ix), FLOAT(0.5 * iy), FLOAT(0.5 * iz)};
    FLOAT r[3] = {FLOAT(0.5 * (ix + 1)), FLOAT(0.5 * (iy + 1)), FLOAT(0.5 * (iz + 1))};
    auto g = make_hydro_grid(kN, kN, kN, l, r, 6);
    init_particles_deterministic(g.get(), kPartPerPatch, l, r, 0.0);
    g->InitializeGravitatingMassField(RefineBy);
    g->InitializeGravitatingMassFieldParticles(RefineBy);
    g->ClearGravitatingMassField();
    g->ClearGravitatingMassFieldParticles();
    const Eint gmf_sz = g->ReturnGravitatingMassFieldDimension(0) *
                        g->ReturnGravitatingMassFieldDimension(1) *
                        g->ReturnGravitatingMassFieldDimension(2);
    g->AllocatePotentialSlab(gmf_sz, true);
    if (enzo::target::gpu_active()) {
      g->RequireOnDevice(enzo::target::kBaryons | enzo::target::kParticles,
                         enzo::target::AccessMode::kReadWrite);
    }
    g_ptrs[p] = g.get();
    entries[p].GridData = g.get();
    e_ptrs[p] = &entries[p];
    owned.push_back(std::move(g));
  }

  Eint top_dims[3] = {64, 64, 64};
  Eint layout[3] = {2, 2, 2};
  Eint gs[3] = {0, 32, 64};
  Eint *gstart[3] = {gs, gs, gs};
  Eint gmap[8] = {0, 1, 2, 3, 4, 5, 6, 7};
  std::vector<Eint> nmove(static_cast<std::size_t>(NumberOfProcessors), 0);
  Eint *num_to_move = nmove.data();
  particle_data *mig_list = NULL;

  auto run_step = [&](double &t_cic, double &t_mg, double &t_acc, double &t_kdk, double &t_cmp,
                      double &t_cfl) {
    using clk = std::chrono::steady_clock;
    auto ms = [](clk::time_point a, clk::time_point b) -> double {
      return std::chrono::duration<double, std::milli>(b - a).count();
    };

    auto t0 = clk::now();
    for (Eint p = 0; p < kNPatches; ++p) {
      g_ptrs[p]->ClearGravitatingMassField();
      g_ptrs[p]->DepositParticlePositions(g_ptrs[p], FLOAT(0.0), GRAVITATING_MASS_FIELD);
    }
    auto t1 = clk::now();
    grid::SolveForPotentialBatch(g_ptrs.data(), kNPatches, 1, FLOAT(0.0));
    auto t2 = clk::now();
    for (Eint p = 0; p < kNPatches; ++p) {
      g_ptrs[p]->ComputeAccelerations(1);
    }
    auto t3 = clk::now();
    for (Eint p = 0; p < kNPatches; ++p) {
      g_ptrs[p]->UpdateParticlePositionsFused(Real(0.0005));
    }
    auto t4 = clk::now();
    for (Eint p = 0; p < kNPatches; ++p) {
      std::fill(nmove.begin(), nmove.end(), 0);
      g_ptrs[p]->CompactAndExtractMigratingParticles(g_ptrs.data(), kNPatches, p, top_dims,
                                                     num_to_move, mig_list, layout, gstart, gmap);
      if (mig_list != NULL) {
        delete[] mig_list;
        mig_list = NULL;
      }
    }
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
}

}  // namespace

int main(int argc, char **argv) {
#ifdef USE_MPI
  MPI_Init(&argc, &argv);
  int rank_i = 0, size_i = 1;
  MPI_Comm_rank(MPI_COMM_WORLD, &rank_i);
  MPI_Comm_size(MPI_COMM_WORLD, &size_i);
  MyProcessorNumber = static_cast<Eint>(rank_i);
  NumberOfProcessors = static_cast<Eint>(size_i);
#else
  MyProcessorNumber = 0;
  NumberOfProcessors = 1;
#endif

  TopGridData MetaData;
  SetDefaultGlobalValues(MetaData);
  MetaData.TopGridRank = 3;
  for (Eint d = 0; d < MAX_DIMENSION; ++d) {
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
    std::printf("ALL PHASE 1 TESTS PASSED (gpu_active=%d, sizeof(Real)=%zu)\n",
                enzo::target::gpu_active() ? 1 : 0, sizeof(Real));
  }

  enzo::device_pool::shutdown();
#ifdef USE_MPI
  MPI_Finalize();
#endif
  return 0;
}
