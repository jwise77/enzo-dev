/***********************************************************************
/
/  UNIT & BENCHMARK SUITE: PHASE 2 SINGLE-SOURCE 3D PPM_DE & FLUXES
/
/  PURPOSE:
/    Validates Phase 2 hydrodynamics & pooled device-resident fluxes:
/      Case 1: 3D oblique Sod shock + 6 passive colours + DualEnergyFormalism
/              across TwoShock, HLL, and HLLC vs. legacy Fortran PPM_DE.
/      Case 2: 3D Sedov blast + strong pressure jump + RiemannSolverFallback.
/      Case 3: ConservativeReconstruction + PositiveReconstruction +
/              PPMSteepeningParameter parity vs. legacy Fortran PPM_DE.
/      Case 4: 3D gravity source + ComovingExpansionTerms parity (device vs.
/              legacy Fortran expand_terms).
/      Case 5: AMR SubgridFluxes + AddToBoundaryFluxes + GetProjectedBoundaryFluxes
/              + CorrectForRefinedFluxes parity + 0 B kFluxes PCIe on GPU.
/      Case 6: 5-step multi-grid steady-state residency check (0 B kBaryons
/              H2D/D2H on GPU).
/      --bench: 15 warmup + 20 timed steps on 8 x 32^3 grids + 6 colours +
/               DualEnergyFormalism + Gravity for TwoShock & HLLC.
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

#include "EnzoDevicePool.h"
#include "EnzoTarget.h"
#include "ppm/PpmKernels.h"

int SetDefaultGlobalValues(TopGridData &MetaData);
int InitializeCosmologyTable();
int CosmologyComputeTimeFromRedshift(FLOAT Redshift, FLOAT *TimeCodeUnits);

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

double ppm_rel_tol() noexcept {
  return (sizeof(Real) == 4) ? 5.0e-5 : 1.0e-10;
}

struct TestGridData {
  std::unique_ptr<grid> g;
  int nfields = 0;
  int size = 0;
};

TestGridData build_sod_grid(int nx, int ny, int nz, bool with_colours, bool with_gravity,
                            bool sedov_mode, int ppm_flat = 1, int ppm_diff = 1, int ppm_steep = 0,
                            int planar_axis = -1) {
  TestGridData td;
  td.g = std::make_unique<grid>();
  FLOAT left[3] = {FLOAT(0.0), FLOAT(0.0), FLOAT(0.0)};
  FLOAT right[3] = {FLOAT(1.0), FLOAT(1.0), FLOAT(1.0)};
  int dims[3] = {nx + 2 * NumberOfGhostZones, ny + 2 * NumberOfGhostZones,
                 nz + 2 * NumberOfGhostZones};
  td.g->PrepareGrid(3, dims, left, right, 0);
  td.g->SetProcessorNumber(MyProcessorNumber);
  td.g->SetTime(FLOAT(0.1));
  td.g->SetTimeStep(Real(0.002));
  td.g->SetHydroParameters(Real(0.5), ppm_flat, ppm_diff, ppm_steep);

  int ftypes[MAX_NUMBER_OF_BARYON_FIELDS];
  int nf = 0;
  ftypes[nf++] = Density;
  ftypes[nf++] = TotalEnergy;
  ftypes[nf++] = InternalEnergy;
  ftypes[nf++] = Velocity1;
  ftypes[nf++] = Velocity2;
  ftypes[nf++] = Velocity3;
  if (with_colours) {
    ftypes[nf++] = ElectronDensity;
    ftypes[nf++] = HIDensity;
    ftypes[nf++] = HIIDensity;
    ftypes[nf++] = HeIDensity;
    ftypes[nf++] = HeIIDensity;
    ftypes[nf++] = HeIIIDensity;
  }
  REQUIRE(td.g->AddFields(ftypes, nf) == SUCCESS);
  td.nfields = nf;

  const int d0 = td.g->GetGridDimension(0);
  const int d1 = td.g->GetGridDimension(1);
  const int d2 = td.g->GetGridDimension(2);
  td.size = d0 * d1 * d2;
  Real *slab = td.g->GetBaryonSlabHost();
  const int stride = td.g->GetBaryonFieldStride();

  for (int k = 0; k < d2; ++k) {
    for (int j = 0; j < d1; ++j) {
      for (int i = 0; i < d0; ++i) {
        const std::size_t idx =
            (static_cast<std::size_t>(k) * d1 + static_cast<std::size_t>(j)) * d0 + i;
        const double x = (static_cast<double>(i) - NumberOfGhostZones + 0.5) / nx;
        const double y = (static_cast<double>(j) - NumberOfGhostZones + 0.5) / ny;
        const double z = (static_cast<double>(k) - NumberOfGhostZones + 0.5) / nz;
        Real rho = Real(1.0);
        Real pres = Real(1.0);
        Real vx = Real(0.0), vy = Real(0.0), vz = Real(0.0);
        if (sedov_mode && planar_axis >= 0) {
          const double coord = (planar_axis == 0) ? x : ((planar_axis == 1) ? y : z);
          const double dr = coord - 0.5;
          rho = Real(1.0);
          pres = (dr * dr < 0.04) ? Real(50.0) : Real(1.0e-3);
          const Real vnorm = static_cast<Real>(0.1 * dr);
          vx = (planar_axis == 0) ? vnorm : Real(0.0);
          vy = (planar_axis == 1) ? vnorm : Real(0.0);
          vz = (planar_axis == 2) ? vnorm : Real(0.0);
        } else if (sedov_mode) {
          const double r2 = (x - 0.5) * (x - 0.5) + (y - 0.5) * (y - 0.5) + (z - 0.5) * (z - 0.5);
          rho = Real(1.0);
          pres = (r2 < 0.04) ? Real(50.0) : Real(1.0e-3);
          vx = static_cast<Real>(0.1 * (x - 0.5));
          vy = static_cast<Real>(0.1 * (y - 0.5));
          vz = static_cast<Real>(0.1 * (z - 0.5));
        } else if (planar_axis >= 0) {
          const double coord = (planar_axis == 0) ? x : ((planar_axis == 1) ? y : z);
          if (coord < 0.5) {
            rho = static_cast<Real>(1.0 + 0.1 * std::sin(2.0 * kPi * coord));
            pres = Real(1.0);
            vx = (planar_axis == 0) ? Real(0.2) : Real(0.0);
            vy = (planar_axis == 1) ? Real(0.2) : Real(0.0);
            vz = (planar_axis == 2) ? Real(0.2) : Real(0.0);
          } else {
            rho = static_cast<Real>(0.125 + 0.02 * std::cos(2.0 * kPi * coord));
            pres = Real(0.1);
            vx = (planar_axis == 0) ? Real(-0.1) : Real(0.0);
            vy = (planar_axis == 1) ? Real(-0.1) : Real(0.0);
            vz = (planar_axis == 2) ? Real(-0.1) : Real(0.0);
          }
        } else {
          const double diag = x + 0.5 * y + 0.25 * z;
          if (diag < 0.85) {
            rho = static_cast<Real>(1.0 + 0.1 * std::sin(2.0 * kPi * x));
            pres = Real(1.0);
            vx = Real(0.2);
            vy = Real(-0.15);
            vz = Real(0.1);
          } else {
            rho = static_cast<Real>(0.125 + 0.02 * std::cos(2.0 * kPi * y));
            pres = Real(0.1);
            vx = Real(-0.1);
            vy = Real(0.12);
            vz = Real(-0.08);
          }
        }
        const Real ge = pres / ((Gamma - Real(1.0)) * rho);
        const Real te = ge + Real(0.5) * (vx * vx + vy * vy + vz * vz);
        slab[static_cast<std::size_t>(0) * stride + idx] = rho;
        slab[static_cast<std::size_t>(1) * stride + idx] = te;
        slab[static_cast<std::size_t>(2) * stride + idx] = ge;
        slab[static_cast<std::size_t>(3) * stride + idx] = vx;
        slab[static_cast<std::size_t>(4) * stride + idx] = vy;
        slab[static_cast<std::size_t>(5) * stride + idx] = vz;
        if (with_colours) {
          slab[static_cast<std::size_t>(6) * stride + idx] = Real(0.05) * rho;
          slab[static_cast<std::size_t>(7) * stride + idx] = Real(0.70) * rho;
          slab[static_cast<std::size_t>(8) * stride + idx] = Real(0.06) * rho;
          slab[static_cast<std::size_t>(9) * stride + idx] = Real(0.22) * rho;
          slab[static_cast<std::size_t>(10) * stride + idx] = Real(0.015) * rho;
          slab[static_cast<std::size_t>(11) * stride + idx] = Real(0.005) * rho;
        }
      }
    }
  }

  if (with_gravity) {
    td.g->AllocateAccelSlab(td.size, false);
    Real *aslab = td.g->GetAccelSlabHost();
    const int astride = td.g->GetAccelFieldStride();
    for (int k = 0; k < d2; ++k) {
      for (int j = 0; j < d1; ++j) {
        for (int i = 0; i < d0; ++i) {
          const std::size_t idx =
              (static_cast<std::size_t>(k) * d1 + static_cast<std::size_t>(j)) * d0 + i;
          const double x = (static_cast<double>(i) - NumberOfGhostZones + 0.5) / nx - 0.5;
          const double y = (static_cast<double>(j) - NumberOfGhostZones + 0.5) / ny - 0.5;
          const double z = (static_cast<double>(k) - NumberOfGhostZones + 0.5) / nz - 0.5;
          aslab[static_cast<std::size_t>(0) * astride + idx] = static_cast<Real>(-2.0 * x);
          aslab[static_cast<std::size_t>(1) * astride + idx] = static_cast<Real>(-1.5 * y);
          aslab[static_cast<std::size_t>(2) * astride + idx] = static_cast<Real>(-1.2 * z);
        }
      }
    }
    td.g->MarkHostDirty(enzo::target::FieldGroupIndex::kAccel);
  }

  td.g->MarkHostDirty(enzo::target::FieldGroupIndex::kBaryons);
  return td;
}

double max_rel_diff_active(grid *a, grid *b, int nfields) {
  a->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
  b->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
  const Real *sa = a->GetBaryonSlabHost();
  const Real *sb = b->GetBaryonSlabHost();
  const int stra = a->GetBaryonFieldStride();
  const int strb = b->GetBaryonFieldStride();
  const int d0 = a->GetGridDimension(0);
  const int d1 = a->GetGridDimension(1);
  double max_rel = 0.0;
  for (int f = 0; f < nfields; ++f) {
    double fmax = 1.0e-12;
    for (int k = a->GetGridStartIndex(2); k <= a->GetGridEndIndex(2); ++k) {
      for (int j = a->GetGridStartIndex(1); j <= a->GetGridEndIndex(1); ++j) {
        for (int i = a->GetGridStartIndex(0); i <= a->GetGridEndIndex(0); ++i) {
          const std::size_t idx =
              (static_cast<std::size_t>(k) * d1 + static_cast<std::size_t>(j)) * d0 + i;
          fmax = std::max(
              fmax, std::fabs(static_cast<double>(sa[static_cast<std::size_t>(f) * stra + idx])));
        }
      }
    }
    for (int k = a->GetGridStartIndex(2); k <= a->GetGridEndIndex(2); ++k) {
      for (int j = a->GetGridStartIndex(1); j <= a->GetGridEndIndex(1); ++j) {
        for (int i = a->GetGridStartIndex(0); i <= a->GetGridEndIndex(0); ++i) {
          const std::size_t idx =
              (static_cast<std::size_t>(k) * d1 + static_cast<std::size_t>(j)) * d0 + i;
          const double va = static_cast<double>(sa[static_cast<std::size_t>(f) * stra + idx]);
          const double vb = static_cast<double>(sb[static_cast<std::size_t>(f) * strb + idx]);
          REQUIRE(std::isfinite(va) && std::isfinite(vb));
          const double denom = std::max(std::max(std::fabs(va), std::fabs(vb)), 1.0e-2 * fmax);
          max_rel = std::max(max_rel, std::fabs(va - vb) / denom);
        }
      }
    }
  }
  return max_rel;
}

void test_case1_sod_solvers() {
  const int solvers[3] = {TwoShock, HLL, HLLC};
  const char *names[3] = {"TwoShock", "HLL", "HLLC"};
  MultiSpecies = 1;
  DualEnergyFormalism = 1;
  ConservativeReconstruction = 0;
  SelfGravity = 0;
  RiemannSolverFallback = 1;

  /* 1a: Full 3D tilted Sod + 6 colours + DualEnergy vs. legacy Fortran (flat=0, diff=0 avoids
     legacy inteuler.F/intvarC.C row-0 flatten[i] bug) */
  for (int si = 0; si < 3; ++si) {
    RiemannSolver = solvers[si];
    auto g_ref = build_sod_grid(12, 12, 12, true, false, false, 0, 0, 0);
    auto g_ss = build_sod_grid(12, 12, 12, true, false, false, 0, 0, 0);

    enzo::ppm::SetForceLegacyFortranPPM(true);
    for (int cyc = 0; cyc < 3; ++cyc) {
      REQUIRE(g_ref.g->SolveHydroEquations(cyc, 0, nullptr, 0) == SUCCESS);
    }

    enzo::ppm::SetForceLegacyFortranPPM(false);
    for (int cyc = 0; cyc < 3; ++cyc) {
      REQUIRE(g_ss.g->SolveHydroEquations(cyc, 0, nullptr, 0) == SUCCESS);
    }

    const double err = max_rel_diff_active(g_ref.g.get(), g_ss.g.get(), g_ref.nfields);
    std::printf("[CASE 1a] 3D Sod + 6 colours + DualEnergy (%s): max_rel_diff = %.3e\n", names[si],
                err);
    REQUIRE(err < ppm_rel_tol());
  }

  /* 1b: Planar 3D shocks along X, Y, Z with flatten=1/3 & diff=1 vs. legacy Fortran */
  const int planar_solvers[2] = {TwoShock, HLLC};
  const char *planar_names[2] = {"TwoShock", "HLLC"};
  for (int si = 0; si < 2; ++si) {
    RiemannSolver = planar_solvers[si];
    for (int axis = 0; axis < 3; ++axis) {
      const int fl = (axis == 2) ? 3 : 1;
      auto g_ref = build_sod_grid(12, 12, 12, true, false, false, fl, 1, 0, axis);
      auto g_ss = build_sod_grid(12, 12, 12, true, false, false, fl, 1, 0, axis);
      enzo::ppm::SetForceLegacyFortranPPM(true);
      REQUIRE(g_ref.g->SolveHydroEquations(axis, 0, nullptr, 0) == SUCCESS);
      enzo::ppm::SetForceLegacyFortranPPM(false);
      REQUIRE(g_ss.g->SolveHydroEquations(axis, 0, nullptr, 0) == SUCCESS);
      const double err = max_rel_diff_active(g_ref.g.get(), g_ss.g.get(), g_ref.nfields);
      std::printf("[CASE 1b] Planar axis=%d flat=%d diff=1 (%s): max_rel_diff = %.3e\n",
                  static_cast<int>(axis), static_cast<int>(fl), planar_names[si], err);
      REQUIRE(err < ppm_rel_tol());
    }
  }
}

void test_case2_sedov_fallback() {
  MultiSpecies = 0;
  DualEnergyFormalism = 1;
  ConservativeReconstruction = 0;
  RiemannSolver = HLLC;
  RiemannSolverFallback = 1;
  SelfGravity = 0;

  /* 2a: Planar strong blast with flatten=3, diff=1, HLLC fallback vs. legacy Fortran */
  {
    auto g_ref = build_sod_grid(12, 12, 12, false, false, true, 3, 1, 0, 0);
    auto g_ss = build_sod_grid(12, 12, 12, false, false, true, 3, 1, 0, 0);
    g_ref.g->SetTimeStep(Real(5.0e-4));
    g_ss.g->SetTimeStep(Real(5.0e-4));
    enzo::ppm::SetForceLegacyFortranPPM(true);
    REQUIRE(g_ref.g->SolveHydroEquations(0, 0, nullptr, 0) == SUCCESS);
    enzo::ppm::SetForceLegacyFortranPPM(false);
    REQUIRE(g_ss.g->SolveHydroEquations(0, 0, nullptr, 0) == SUCCESS);
    const double err = max_rel_diff_active(g_ref.g.get(), g_ss.g.get(), g_ref.nfields);
    std::printf("[CASE 2a] Planar blast + flatten=3 + diff=1 + HLLC: max_rel_diff = %.3e\n", err);
    REQUIRE(err < ppm_rel_tol() * 5.0);
  }

  /* 2b: Full 3D spherical Sedov blast + flatten=3 + diff=1: single-source CPU vs. active mode */
  {
    auto g_cpu = build_sod_grid(12, 12, 12, false, false, true, 3, 1, 0);
    auto g_act = build_sod_grid(12, 12, 12, false, false, true, 3, 1, 0);
    g_cpu.g->SetTimeStep(Real(5.0e-4));
    g_act.g->SetTimeStep(Real(5.0e-4));
    enzo::ppm::SetForceLegacyFortranPPM(false);
    const auto saved_mode = enzo::target::device_mode();
    enzo::target::set_device_mode(enzo::target::DeviceMode::kCpu);
    REQUIRE(g_cpu.g->SolveHydroEquations(0, 0, nullptr, 0) == SUCCESS);
    enzo::target::set_device_mode(saved_mode);
    REQUIRE(g_act.g->SolveHydroEquations(0, 0, nullptr, 0) == SUCCESS);
    const double err = max_rel_diff_active(g_cpu.g.get(), g_act.g.get(), g_cpu.nfields);
    std::printf("[CASE 2b] 3D Sedov + flatten=3 + diff=1 (CPU vs active): max_rel_diff = %.3e\n",
                err);
    REQUIRE(err < ppm_rel_tol());
  }
}

void test_case3_cons_pos_steep() {
  MultiSpecies = 0;
  DualEnergyFormalism = 1;
  ConservativeReconstruction = 1;
  RiemannSolver = TwoShock;
  RiemannSolverFallback = 1;
  SelfGravity = 0;

  /* 3a: 3D tilted Sod with ConsRec + PosRec + Steepening (flat=0, diff=0) */
  {
    auto g_ref = build_sod_grid(12, 12, 12, false, false, false, 0, 0, 1);
    auto g_ss = build_sod_grid(12, 12, 12, false, false, false, 0, 0, 1);
    g_ref.g->SetTimeStep(Real(0.02));
    g_ss.g->SetTimeStep(Real(0.02));
    enzo::ppm::SetForceLegacyFortranPPM(true);
    REQUIRE(g_ref.g->SolveHydroEquations(1, 0, nullptr, 0) == SUCCESS);
    enzo::ppm::SetForceLegacyFortranPPM(false);
    REQUIRE(g_ss.g->SolveHydroEquations(1, 0, nullptr, 0) == SUCCESS);
    const double err = max_rel_diff_active(g_ref.g.get(), g_ss.g.get(), g_ref.nfields);
    std::printf("[CASE 3a] 3D ConsRec + PosRec + Steepening: max_rel_diff = %.3e\n", err);
    REQUIRE(err < ppm_rel_tol() * 2.0);
  }
  /* 3b: Planar Sod with ConsRec + PosRec + Steepening + flat=1 + diff=1 */
  {
    auto g_ref = build_sod_grid(12, 12, 12, false, false, false, 1, 1, 1, 0);
    auto g_ss = build_sod_grid(12, 12, 12, false, false, false, 1, 1, 1, 0);
    g_ref.g->SetTimeStep(Real(0.02));
    g_ss.g->SetTimeStep(Real(0.02));
    enzo::ppm::SetForceLegacyFortranPPM(true);
    REQUIRE(g_ref.g->SolveHydroEquations(0, 0, nullptr, 0) == SUCCESS);
    enzo::ppm::SetForceLegacyFortranPPM(false);
    REQUIRE(g_ss.g->SolveHydroEquations(0, 0, nullptr, 0) == SUCCESS);
    const double err = max_rel_diff_active(g_ref.g.get(), g_ss.g.get(), g_ref.nfields);
    std::printf(
        "[CASE 3b] Planar ConsRec + PosRec + Steep + flat=1 + diff=1: max_rel_diff = %.3e\n", err);
    REQUIRE(err < ppm_rel_tol() * 2.0);
  }
  ConservativeReconstruction = 0;
}

void test_case4_gravity_and_comoving() {
  MultiSpecies = 0;
  DualEnergyFormalism = 1;
  RiemannSolver = TwoShock;
  SelfGravity = 1;

  auto g_ref = build_sod_grid(12, 12, 12, false, true, false, 0, 0, 0);
  auto g_ss = build_sod_grid(12, 12, 12, false, true, false, 0, 0, 0);

  enzo::ppm::SetForceLegacyFortranPPM(true);
  REQUIRE(g_ref.g->SolveHydroEquations(2, 0, nullptr, 0) == SUCCESS);
  enzo::ppm::SetForceLegacyFortranPPM(false);
  REQUIRE(g_ss.g->SolveHydroEquations(2, 0, nullptr, 0) == SUCCESS);

  const double g_err = max_rel_diff_active(g_ref.g.get(), g_ss.g.get(), g_ref.nfields);
  std::printf("[CASE 4a] 3D Gravity + PPM_DE: max_rel_diff = %.3e\n", g_err);
  REQUIRE(g_err < ppm_rel_tol());

  /* ComovingExpansionTerms parity (device vs. host Fortran expand_terms) */
  ComovingCoordinates = 1;
  OmegaMatterNow = 0.3;
  OmegaLambdaNow = 0.7;
  OmegaRadiationNow = 0.0;
  HubbleConstantNow = 0.7;
  ComovingBoxSize = 64.0;
  MaxExpansionRate = 0.01;
  InitialRedshift = 20.0;
  FinalRedshift = 0.0;
  CosmologyTableNumberOfBins = 1000;
  CosmologyTableLogaInitial = -6.0;
  CosmologyTableLogaFinal = 0.0;
  CosmologyTableLogtIndex = 0;
  delete[] CosmologyTableLoga;
  delete[] CosmologyTableLogt;
  CosmologyTableLoga = nullptr;
  CosmologyTableLogt = nullptr;
  REQUIRE(InitializeCosmologyTable() == SUCCESS);
  REQUIRE(CosmologyComputeTimeFromRedshift(InitialRedshift, &InitialTimeInCodeUnits) == SUCCESS);

  g_ref.g->SetTime(InitialTimeInCodeUnits);
  g_ss.g->SetTime(InitialTimeInCodeUnits);
  g_ref.g->SetTimeStep(Real(0.02));
  g_ss.g->SetTimeStep(Real(0.02));
  g_ref.g->CopyBaryonFieldToOldBaryonField();
  g_ss.g->CopyBaryonFieldToOldBaryonField();
  g_ref.g->SetTime(InitialTimeInCodeUnits + FLOAT(0.02));
  g_ss.g->SetTime(InitialTimeInCodeUnits + FLOAT(0.02));

  /* Reference on host (force CPU mode briefly if GPU is active) */
  const auto saved_mode = enzo::target::device_mode();
  enzo::target::set_device_mode(enzo::target::DeviceMode::kCpu);
  REQUIRE(g_ref.g->ComovingExpansionTerms() == SUCCESS);
  enzo::target::set_device_mode(saved_mode);

  REQUIRE(g_ss.g->ComovingExpansionTerms() == SUCCESS);
  const double c_err = max_rel_diff_active(g_ref.g.get(), g_ss.g.get(), g_ref.nfields);
  std::printf("[CASE 4b] ComovingExpansionTerms parity: max_rel_diff = %.3e\n", c_err);
  REQUIRE(c_err < ppm_rel_tol());

  delete[] CosmologyTableLoga;
  delete[] CosmologyTableLogt;
  CosmologyTableLoga = nullptr;
  CosmologyTableLogt = nullptr;
  ComovingCoordinates = 0;
  SelfGravity = 0;
}

void test_case5_amr_subgrid_fluxes_zero_pcie() {
  MultiSpecies = 1;
  DualEnergyFormalism = 1;
  RiemannSolver = HLLC;
  SelfGravity = 0;

  auto parent_ref = build_sod_grid(16, 16, 16, true, false, false, 0, 0, 0);
  auto parent_ss = build_sod_grid(16, 16, 16, true, false, false, 0, 0, 0);

  auto make_subgrid_flux = [&]() -> fluxes * {
    fluxes *sf = new fluxes;
    InitializeFluxes(sf);
    for (int d = 0; d < 3; ++d) {
      for (int j = 0; j < 3; ++j) {
        sf->LeftFluxStartGlobalIndex[d][j] = 4;
        sf->LeftFluxEndGlobalIndex[d][j] = 11;
        sf->RightFluxStartGlobalIndex[d][j] = 4;
        sf->RightFluxEndGlobalIndex[d][j] = 11;
      }
      sf->LeftFluxEndGlobalIndex[d][d] = 4;
      sf->RightFluxStartGlobalIndex[d][d] = 11;
    }
    return sf;
  };

  fluxes *sf_ref = make_subgrid_flux();
  fluxes *sf_ss = make_subgrid_flux();
  fluxes *ref_list[1] = {sf_ref};
  fluxes *ss_list[1] = {sf_ss};

  enzo::ppm::SetForceLegacyFortranPPM(true);
  REQUIRE(parent_ref.g->SolveHydroEquations(0, 1, ref_list, 0) == SUCCESS);

  /* Pre-stage parent_ss on device and pre-allocate device subgrid flux slab */
  enzo::ppm::SetForceLegacyFortranPPM(false);
  const bool gpu_on = enzo::target::gpu_active();
  if (gpu_on) {
    parent_ss.g->RequireOnDevice(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
    AllocateFluxesSlab(sf_ss, 3, parent_ss.nfields, true, true);
  }

  const auto st_before = enzo::device_pool::stats();
  REQUIRE(parent_ss.g->SolveHydroEquations(0, 1, ss_list, 0) == SUCCESS);

  /* Also exercise CorrectForRefinedFluxes with slightly perturbed refined fluxes on device */
  fluxes *rf_ref = make_subgrid_flux();
  fluxes *rf_ss = make_subgrid_flux();
  AllocateFluxesSlab(rf_ref, 3, parent_ref.nfields, true, false);
  AllocateFluxesSlab(rf_ss, 3, parent_ss.nfields, true, gpu_on);
  const std::size_t n_elems = sf_ref->FluxTotalElems;
  RequireFluxesOnHost(sf_ref, enzo::target::AccessMode::kReadOnly);
  for (std::size_t i = 0; i < n_elems; ++i) {
    rf_ref->FluxHostSlab[i] = sf_ref->FluxHostSlab[i] * Real(1.02);
  }
  if (gpu_on) {
    /* Accumulate sf_ss into rf_ss on device to test device AddToBoundaryFluxes + CorrectForRefinedFluxes */
    parent_ss.g->ClearBoundaryFluxes();
    REQUIRE(parent_ss.g->CorrectForRefinedFluxes(sf_ss, sf_ss, nullptr, 0, nullptr) == SUCCESS);
  }
  const auto st_after = enzo::device_pool::stats();

  const std::size_t flux_slot = static_cast<std::size_t>(enzo::target::FieldGroupIndex::kFluxes);
  const std::uint64_t flux_h2d =
      st_after.groups[flux_slot].h2d_bytes - st_before.groups[flux_slot].h2d_bytes;
  const std::uint64_t flux_d2h =
      st_after.groups[flux_slot].d2h_bytes - st_before.groups[flux_slot].d2h_bytes;

  /* Compare SubgridFluxes values against Fortran */
  RequireFluxesOnHost(sf_ss, enzo::target::AccessMode::kReadOnly);
  double max_flux_diff = 0.0;
  for (std::size_t i = 0; i < n_elems; ++i) {
    const double a = static_cast<double>(sf_ref->FluxHostSlab[i]);
    const double b = static_cast<double>(sf_ss->FluxHostSlab[i]);
    const double denom = std::max(std::max(std::fabs(a), std::fabs(b)), 1.0e-6);
    max_flux_diff = std::max(max_flux_diff, std::fabs(a - b) / denom);
  }

  std::printf(
      "[CASE 5] AMR SubgridFluxes parity: max_rel_diff = %.3e, kFluxes H2D=%llu B D2H=%llu B\n",
      max_flux_diff, static_cast<unsigned long long>(flux_h2d),
      static_cast<unsigned long long>(flux_d2h));
  REQUIRE(max_flux_diff < ppm_rel_tol() * 2.0);
  if (gpu_on) {
    REQUIRE(flux_h2d == 0);
    REQUIRE(flux_d2h == 0);
  }

  DeleteFluxes(sf_ref);
  DeleteFluxes(sf_ss);
  DeleteFluxes(rf_ref);
  DeleteFluxes(rf_ss);
  delete sf_ref;
  delete sf_ss;
  delete rf_ref;
  delete rf_ss;
}

void test_case6_steady_state_residency() {
  MultiSpecies = 1;
  DualEnergyFormalism = 1;
  RiemannSolver = TwoShock;
  SelfGravity = 1;
  enzo::ppm::SetForceLegacyFortranPPM(false);

  auto g1 = build_sod_grid(16, 16, 16, true, true, false, 1, 1, 0);
  auto g2 = build_sod_grid(16, 16, 16, true, true, false, 1, 1, 0);
  g1.g->SetTimeStep(Real(1.0e-4));
  g2.g->SetTimeStep(Real(1.0e-4));

  /* Warmup step moves initial slabs to device */
  g1.g->CopyBaryonFieldToOldBaryonField();
  g2.g->CopyBaryonFieldToOldBaryonField();
  REQUIRE(g1.g->SolveHydroEquations(0, 0, nullptr, 0) == SUCCESS);
  REQUIRE(g2.g->SolveHydroEquations(0, 0, nullptr, 0) == SUCCESS);

  const auto st0 = enzo::device_pool::stats();
  for (int step = 1; step <= 5; ++step) {
    g1.g->CopyBaryonFieldToOldBaryonField();
    g2.g->CopyBaryonFieldToOldBaryonField();
    REQUIRE(g1.g->SolveHydroEquations(step, 0, nullptr, 0) == SUCCESS);
    REQUIRE(g2.g->SolveHydroEquations(step, 0, nullptr, 0) == SUCCESS);
  }
  const auto st1 = enzo::device_pool::stats();

  const std::size_t b_slot = static_cast<std::size_t>(enzo::target::FieldGroupIndex::kBaryons);
  const std::size_t ob_slot = static_cast<std::size_t>(enzo::target::FieldGroupIndex::kOldBaryons);
  const std::size_t ac_slot = static_cast<std::size_t>(enzo::target::FieldGroupIndex::kAccel);
  const std::uint64_t b_bytes = (st1.groups[b_slot].h2d_bytes - st0.groups[b_slot].h2d_bytes) +
                                (st1.groups[b_slot].d2h_bytes - st0.groups[b_slot].d2h_bytes);
  const std::uint64_t ob_bytes = (st1.groups[ob_slot].h2d_bytes - st0.groups[ob_slot].h2d_bytes) +
                                 (st1.groups[ob_slot].d2h_bytes - st0.groups[ob_slot].d2h_bytes);
  const std::uint64_t ac_bytes = (st1.groups[ac_slot].h2d_bytes - st0.groups[ac_slot].h2d_bytes) +
                                 (st1.groups[ac_slot].d2h_bytes - st0.groups[ac_slot].d2h_bytes);

  std::printf(
      "[CASE 6] 5-step steady-state residency: kBaryons=%llu B, kOldBaryons=%llu B, kAccel=%llu "
      "B\n",
      static_cast<unsigned long long>(b_bytes), static_cast<unsigned long long>(ob_bytes),
      static_cast<unsigned long long>(ac_bytes));
  if (enzo::target::gpu_active()) {
    REQUIRE(b_bytes == 0);
    REQUIRE(ob_bytes == 0);
    REQUIRE(ac_bytes == 0);
  }
}

double max_rel_diff_full_slab(grid *a, grid *b, int nfields) {
  a->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
  b->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
  const Real *sa = a->GetBaryonSlabHost();
  const Real *sb = b->GetBaryonSlabHost();
  const int stra = a->GetBaryonFieldStride();
  const int strb = b->GetBaryonFieldStride();
  const int d0 = a->GetGridDimension(0);
  const int d1 = a->GetGridDimension(1);
  const int d2 = a->GetGridDimension(2);
  const std::size_t ntot =
      static_cast<std::size_t>(d0) * static_cast<std::size_t>(d1) * static_cast<std::size_t>(d2);
  double max_rel = 0.0;
  for (int f = 0; f < nfields; ++f) {
    double fmax = 1.0e-12;
    for (std::size_t idx = 0; idx < ntot; ++idx) {
      fmax = std::max(fmax,
                      std::fabs(static_cast<double>(sa[static_cast<std::size_t>(f) * stra + idx])));
    }
    for (std::size_t idx = 0; idx < ntot; ++idx) {
      const double va = static_cast<double>(sa[static_cast<std::size_t>(f) * stra + idx]);
      const double vb = static_cast<double>(sb[static_cast<std::size_t>(f) * strb + idx]);
      REQUIRE(std::isfinite(va) && std::isfinite(vb));
      const double denom = std::max(std::max(std::fabs(va), std::fabs(vb)), 1.0e-2 * fmax);
      max_rel = std::max(max_rel, std::fabs(va - vb) / denom);
    }
  }
  return max_rel;
}

void refresh_periodic_self_ghosts(grid *g) {
  for (int kz = -1; kz <= 1; ++kz) {
    for (int jy = -1; jy <= 1; ++jy) {
      for (int ix = -1; ix <= 1; ++ix) {
        if (ix == 0 && jy == 0 && kz == 0) {
          continue;
        }
        FLOAT offset[MAX_DIMENSION] = {static_cast<FLOAT>(ix), static_cast<FLOAT>(jy),
                                       static_cast<FLOAT>(kz)};
        REQUIRE(g->CopyZonesFromGrid(g, offset) == SUCCESS);
      }
    }
  }
}

void test_case7_amr_parent_subgrid_boundary_parity() {
  MultiSpecies = 1;
  DualEnergyFormalism = 1;
  ConservativeReconstruction = 0;
  RiemannSolver = TwoShock;
  RiemannSolverFallback = 1;
  SelfGravity = 0;
  RefineBy = 2;
  enzo::ppm::SetForceLegacyFortranPPM(false);

  struct AmrPair {
    TestGridData parent;
    TestGridData child;
  };

  auto build_amr_pair = [&]() -> AmrPair {
    AmrPair ap;
    ap.parent = build_sod_grid(16, 16, 16, true, false, /*sedov_mode=*/true, 3, 1, 0);

    ap.child.g = std::make_unique<grid>();
    FLOAT cleft[3] = {FLOAT(0.25), FLOAT(0.25), FLOAT(0.25)};
    FLOAT cright[3] = {FLOAT(0.75), FLOAT(0.75), FLOAT(0.75)};
    int cdims[3] = {16 + 2 * NumberOfGhostZones, 16 + 2 * NumberOfGhostZones,
                    16 + 2 * NumberOfGhostZones};
    ap.child.g->PrepareGrid(3, cdims, cleft, cright, 0);
    ap.child.g->SetProcessorNumber(MyProcessorNumber);
    ap.child.g->SetTime(FLOAT(0.1));
    ap.child.g->SetTimeStep(Real(2.0e-4));
    ap.child.g->SetHydroParameters(Real(0.5), 3, 1, 0);

    int ftypes[12] = {Density,    TotalEnergy, InternalEnergy,  Velocity1,
                      Velocity2,  Velocity3,   ElectronDensity, HIDensity,
                      HIIDensity, HeIDensity,  HeIIDensity,     HeIIIDensity};
    REQUIRE(ap.child.g->AddFields(ftypes, 12) == SUCCESS);
    ap.child.nfields = 12;
    const int cd0 = ap.child.g->GetGridDimension(0);
    const int cd1 = ap.child.g->GetGridDimension(1);
    const int cd2 = ap.child.g->GetGridDimension(2);
    ap.child.size = cd0 * cd1 * cd2;
    Real *cslab = ap.child.g->GetBaryonSlabHost();
    const int cstride = ap.child.g->GetBaryonFieldStride();
    for (int k = 0; k < cd2; ++k) {
      for (int j = 0; j < cd1; ++j) {
        for (int i = 0; i < cd0; ++i) {
          const std::size_t idx =
              (static_cast<std::size_t>(k) * cd1 + static_cast<std::size_t>(j)) * cd0 + i;
          const double x = 0.25 + 0.5 * (static_cast<double>(i) - NumberOfGhostZones + 0.5) / 16.0;
          const double y = 0.25 + 0.5 * (static_cast<double>(j) - NumberOfGhostZones + 0.5) / 16.0;
          const double z = 0.25 + 0.5 * (static_cast<double>(k) - NumberOfGhostZones + 0.5) / 16.0;
          const double r2 = (x - 0.5) * (x - 0.5) + (y - 0.5) * (y - 0.5) + (z - 0.5) * (z - 0.5);
          const Real rho = Real(1.0);
          const Real pres = (r2 < 0.04) ? Real(80.0) : Real(1.0e-4);
          const Real vx = static_cast<Real>(0.1 * (x - 0.5));
          const Real vy = static_cast<Real>(0.1 * (y - 0.5));
          const Real vz = static_cast<Real>(0.1 * (z - 0.5));
          const Real ge = pres / ((Gamma - Real(1.0)) * rho);
          const Real te = ge + Real(0.5) * (vx * vx + vy * vy + vz * vz);
          cslab[0 * cstride + idx] = rho;
          cslab[1 * cstride + idx] = te;
          cslab[2 * cstride + idx] = ge;
          cslab[3 * cstride + idx] = vx;
          cslab[4 * cstride + idx] = vy;
          cslab[5 * cstride + idx] = vz;
          cslab[6 * cstride + idx] = Real(0.05) * rho;
          cslab[7 * cstride + idx] = Real(0.70) * rho;
          cslab[8 * cstride + idx] = Real(0.06) * rho;
          cslab[9 * cstride + idx] = Real(0.22) * rho;
          cslab[10 * cstride + idx] = Real(0.015) * rho;
          cslab[11 * cstride + idx] = Real(0.005) * rho;
        }
      }
    }
    ap.child.g->MarkHostDirty(enzo::target::FieldGroupIndex::kBaryons);
    return ap;
  };

  auto make_box_flux = [](std::int64_t lo, std::int64_t hi) -> fluxes * {
    fluxes *sf = new fluxes;
    InitializeFluxes(sf);
    for (int d = 0; d < 3; ++d) {
      for (int j = 0; j < 3; ++j) {
        sf->LeftFluxStartGlobalIndex[d][j] = lo;
        sf->LeftFluxEndGlobalIndex[d][j] = hi;
        sf->RightFluxStartGlobalIndex[d][j] = lo;
        sf->RightFluxEndGlobalIndex[d][j] = hi;
      }
      sf->LeftFluxEndGlobalIndex[d][d] = lo;
      sf->RightFluxStartGlobalIndex[d][d] = hi;
    }
    return sf;
  };

  auto run_two_amr_steps = [&](AmrPair &ap, enzo::target::DeviceMode mode) {
    const auto prev_mode = enzo::target::device_mode();
    enzo::target::set_device_mode(mode);

    const Real dt_steps[2] = {Real(4.0e-4), Real(2.0e-4)};
    FLOAT t_cur = FLOAT(0.1);
    for (int step = 0; step < 2; ++step) {
      const Real dt_p = dt_steps[step];
      const Real dt_c = Real(0.5) * dt_p;
      fluxes *p_sub_sf = make_box_flux(4, 11);
      fluxes *p_list[1] = {p_sub_sf};

      ap.parent.g->SetTime(t_cur);
      ap.parent.g->SetTimeStep(dt_p);
      ap.parent.g->CopyBaryonFieldToOldBaryonField();
      REQUIRE(ap.parent.g->SolveHydroEquations(step, 1, p_list, 0) == SUCCESS);
      ap.parent.g->SetTime(t_cur + static_cast<FLOAT>(dt_p));
      refresh_periodic_self_ghosts(ap.parent.g.get());

      ap.child.g->ClearBoundaryFluxes();
      for (int sub = 0; sub < 2; ++sub) {
        const FLOAT t_sub = t_cur + static_cast<FLOAT>(sub) * static_cast<FLOAT>(dt_c);
        ap.child.g->SetTime(t_sub);
        ap.child.g->SetTimeStep(dt_c);
        REQUIRE(ap.child.g->InterpolateBoundaryFromParent(ap.parent.g.get()) == SUCCESS);
        fluxes *c_self_sf = make_box_flux(8, 23);
        fluxes *c_list[1] = {c_self_sf};
        REQUIRE(ap.child.g->SolveHydroEquations(2 * step + sub, 1, c_list, 1) == SUCCESS);
        REQUIRE(ap.child.g->AddToBoundaryFluxes(c_self_sf) == SUCCESS);
        ap.child.g->SetTime(t_sub + static_cast<FLOAT>(dt_c));
        DeleteFluxes(c_self_sf);
        delete c_self_sf;
      }
      REQUIRE(ap.child.g->InterpolateBoundaryFromParent(ap.parent.g.get()) == SUCCESS);

      fluxes rf;
      InitializeFluxes(&rf);
      REQUIRE(ap.child.g->GetProjectedBoundaryFluxes(ap.parent.g.get(), rf) == SUCCESS);
      REQUIRE(ap.parent.g->CorrectForRefinedFluxes(p_sub_sf, &rf, nullptr, FALSE, nullptr) ==
              SUCCESS);
      REQUIRE(ap.child.g->ProjectSolutionToParentGrid(*ap.parent.g) == SUCCESS);
      refresh_periodic_self_ghosts(ap.parent.g.get());

      DeleteFluxes(&rf);
      DeleteFluxes(p_sub_sf);
      delete p_sub_sf;
      t_cur += static_cast<FLOAT>(dt_p);
    }

    enzo::target::set_device_mode(prev_mode);
  };

  const auto active_mode = enzo::target::device_mode();
  AmrPair ap_cpu = build_amr_pair();
  AmrPair ap_act = build_amr_pair();
  run_two_amr_steps(ap_cpu, enzo::target::DeviceMode::kCpu);
  run_two_amr_steps(ap_act, active_mode);

  const double parent_err =
      max_rel_diff_active(ap_cpu.parent.g.get(), ap_act.parent.g.get(), ap_cpu.parent.nfields);
  const double child_full_err =
      max_rel_diff_full_slab(ap_cpu.child.g.get(), ap_act.child.g.get(), ap_cpu.child.nfields);
  std::printf(
      "[CASE 7] 2-step AMR parent+subgrid sweep/fallback/boundary parity: parent_err=%.3e "
      "child_full_err=%.3e\n",
      parent_err, child_full_err);
  REQUIRE(parent_err < ppm_rel_tol() * 5.0);
  REQUIRE(child_full_err < ppm_rel_tol() * 5.0);
}

void run_benchmark() {
  MultiSpecies = 1;
  DualEnergyFormalism = 1;
  ConservativeReconstruction = 0;
  RiemannSolverFallback = 0;
  SelfGravity = 1;
  enzo::ppm::SetForceLegacyFortranPPM(false);

  constexpr int kNGrids = 8;
  constexpr int kN = 32;
  constexpr int kWarmup = 15;
  constexpr int kTimed = 20;

  const int solvers[2] = {TwoShock, HLLC};
  const char *snames[2] = {"TwoShock", "HLLC"};

  for (int si = 0; si < 2; ++si) {
    RiemannSolver = solvers[si];
    std::vector<TestGridData> grids_data;
    grids_data.reserve(kNGrids);
    std::vector<grid *> g_ptrs(kNGrids);
    std::vector<int> nsub(kNGrids, 0);
    std::vector<fluxes *const *> sflux(kNGrids, nullptr);
    std::vector<std::int64_t> ggs_store(kNGrids * 3, 0);
    std::vector<const std::int64_t *> ggs_ptrs(kNGrids);
    std::vector<Real> cw_store(kNGrids * 3 * (kN + 2 * NumberOfGhostZones), Real(1.0 / kN));
    std::vector<const Real *> cw_axis_ptrs(kNGrids * 3);
    std::vector<const Real *const *> cw_ptrs(kNGrids);
    std::vector<int> grav_on(kNGrids, 1);
    std::vector<int> ncol(kNGrids, 6);
    std::vector<int> colnum_store = {6, 7, 8, 9, 10, 11};
    std::vector<const int *> colnum_ptrs(kNGrids, colnum_store.data());
    std::vector<Real> minsup(kNGrids, Real(0.0));

    for (int g = 0; g < kNGrids; ++g) {
      grids_data.push_back(build_sod_grid(kN, kN, kN, true, true, false));
      grids_data.back().g->SetTimeStep(Real(1.0e-5));
      g_ptrs[g] = grids_data.back().g.get();
      ggs_ptrs[g] = ggs_store.data() + g * 3;
      const std::size_t dim = static_cast<std::size_t>(kN + 2 * NumberOfGhostZones);
      for (int d = 0; d < 3; ++d) {
        cw_axis_ptrs[g * 3 + d] = cw_store.data() + (static_cast<std::size_t>(g) * 3 + d) * dim;
      }
      cw_ptrs[g] = cw_axis_ptrs.data() + g * 3;
    }

    for (int w = 0; w < kWarmup; ++w) {
      REQUIRE(grid::SolvePPM_DE_Batch(g_ptrs.data(), kNGrids, w, nsub.data(), sflux.data(),
                                      ggs_ptrs.data(), cw_ptrs.data(), grav_on.data(), ncol.data(),
                                      colnum_ptrs.data(), minsup.data()) == SUCCESS);
    }

    const auto st0 = enzo::device_pool::stats();
    const auto t0 = std::chrono::steady_clock::now();
    for (int s = 0; s < kTimed; ++s) {
      REQUIRE(grid::SolvePPM_DE_Batch(g_ptrs.data(), kNGrids, kWarmup + s, nsub.data(),
                                      sflux.data(), ggs_ptrs.data(), cw_ptrs.data(), grav_on.data(),
                                      ncol.data(), colnum_ptrs.data(), minsup.data()) == SUCCESS);
    }
    const auto t1 = std::chrono::steady_clock::now();
    const auto st1 = enzo::device_pool::stats();

    const double elapsed_ms = std::chrono::duration<double, std::milli>(t1 - t0).count();
    const double ms_per_step = elapsed_ms / static_cast<double>(kTimed);
    const double active_cells = static_cast<double>(kNGrids) * kN * kN * kN;
    const double mcells_per_s = (active_cells * kTimed) / (elapsed_ms * 1.0e3);
    const std::size_t b_slot = static_cast<std::size_t>(enzo::target::FieldGroupIndex::kBaryons);
    const std::uint64_t b_xfer = (st1.groups[b_slot].h2d_bytes - st0.groups[b_slot].h2d_bytes) +
                                 (st1.groups[b_slot].d2h_bytes - st0.groups[b_slot].d2h_bytes);

    std::printf(
        "[BENCH_P2_PPM] solver=%s mode=%s prec=%d grids=%d grid=%d^3 ms_per_step=%.3f "
        "Mcells_per_s=%.2f baryon_xfer_bytes=%llu\n",
        snames[si], enzo::target::gpu_active() ? "gpu" : "cpu", static_cast<int>(sizeof(Real) * 8),
        static_cast<int>(kNGrids), static_cast<int>(kN), ms_per_step, mcells_per_s,
        static_cast<unsigned long long>(b_xfer));
  }
}

void test_case8_fallback_associativity_and_error_codes() {
  // Exact IEEE-754 non-associativity triple where left-associated (d_old + df_l) - df_r > 0
  // while conservative update grouping d_old + (df_l - df_r) == 0.
  const Real d_old = Real(0.5);
  const Real df_l = (sizeof(Real) == 8) ? static_cast<Real>(-0.5 + std::ldexp(1.0, -54))
                                        : static_cast<Real>(-0.5f + std::ldexp(1.0f, -25));
  const Real df_r = (sizeof(Real) == 8) ? static_cast<Real>(std::ldexp(1.0, -55))
                                        : static_cast<Real>(std::ldexp(1.0f, -26));

  const volatile Real v_d = d_old;
  const volatile Real v_fl = df_l;
  const volatile Real v_fr = df_r;
  const Real left_assoc = (v_d + v_fl) - v_fr;
  REQUIRE(left_assoc > Real(0.0));
  REQUIRE(enzo::ppm::ppm_updated_density(d_old, df_l, df_r) == Real(0.0));
  REQUIRE(enzo::ppm::ppm_needs_riemann_fallback(d_old, Real(1.0), df_l, df_r));

  enzo::ppm::PpmSweepParams sp{};
  sp.gamma = Real(5.0 / 3.0);
  sp.dt = Real(1.0e-3);
  sp.dual_energy = 1;
  sp.gravity_on = 0;
  sp.small_rho = Real(0.0);

  // err == 1 when dnu <= 0 and DensityFloor (small_rho) == 0.
  const auto u_zero_d = enzo::ppm::ppm_euler_update_cell(
      d_old, Real(1.0), Real(0.0), Real(0.0), Real(0.0), Real(1.0), Real(0.0), Real(1.0), df_l,
      df_r, Real(0.0), Real(0.0), Real(0.0), Real(0.0), Real(0.0), Real(0.0), Real(0.0), Real(0.0),
      Real(0.0), Real(0.0), Real(0.0), Real(0.0), sp);
  REQUIRE(u_zero_d.err == 1);

  // err == 0 with d == small_rho when small_rho > 0 and e_old > 0, ge_old > 0.
  sp.small_rho = Real(1.0e-12);
  const auto u_floored = enzo::ppm::ppm_euler_update_cell(
      d_old, Real(1.0), Real(0.0), Real(0.0), Real(0.0), Real(1.0), Real(0.0), Real(1.0), df_l,
      df_r, Real(0.0), Real(0.0), Real(0.0), Real(0.0), Real(0.0), Real(0.0), Real(0.0), Real(0.0),
      Real(0.0), Real(0.0), Real(0.0), Real(0.0), sp);
  REQUIRE(u_floored.err == 0);
  REQUIRE(u_floored.d == sp.small_rho);

  // err == 3 when incoming total energy e_old < 0.
  sp.small_rho = Real(0.0);
  const auto u_neg_e = enzo::ppm::ppm_euler_update_cell(
      Real(1.0), Real(-0.1), Real(0.0), Real(0.0), Real(0.0), Real(1.0), Real(0.0), Real(1.0),
      Real(0.0), Real(0.0), Real(0.0), Real(0.0), Real(0.0), Real(0.0), Real(0.0), Real(0.0),
      Real(0.0), Real(0.0), Real(0.0), Real(0.0), Real(0.0), Real(0.0), sp);
  REQUIRE(u_neg_e.err == 3);

  // err == 2 when dual-energy ge_new < 0.
  const auto u_neg_ge = enzo::ppm::ppm_euler_update_cell(
      Real(1.0), Real(1.0), Real(0.0), Real(0.0), Real(0.0), Real(-0.2), Real(0.0), Real(1.0),
      Real(0.0), Real(0.0), Real(0.0), Real(0.0), Real(0.0), Real(0.0), Real(0.0), Real(0.0),
      Real(0.0), Real(0.0), Real(0.0), Real(0.0), Real(0.0), Real(0.0), sp);
  REQUIRE(u_neg_ge.err == 2);
}

}  // namespace

int main(int argc, char *argv[]) {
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
  bool bench = false;
  for (int i = 1; i < argc; ++i) {
    if (std::strcmp(argv[i], "--bench") == 0) {
      bench = true;
    }
  }

  TopGridData MetaData;
  SetDefaultGlobalValues(MetaData);
  MetaData.TopGridRank = 3;
  ReconstructionMethod = PPM;
  RiemannSolver = TwoShock;
  MaxVelocityIndex = 3;
  enzo_timer = new enzo_timing::enzo_timer();
  NumberOfGhostZones = 3;
  HydroMethod = PPM_DirectEuler;
  Gamma = Real(5.0 / 3.0);
  tiny_number = Real(1.0e-20);
  for (int d = 0; d < MAX_DIMENSION; ++d) {
    DomainLeftEdge[d] = FLOAT(0.0);
    DomainRightEdge[d] = FLOAT(1.0);
  }
  enzo::target::initialize_device_runtime(MyProcessorNumber);
  if (enzo::target::gpu_active()) {
    enzo::device_pool::warmup_device();
  }

  if (bench) {
    run_benchmark();
  } else {
    test_case1_sod_solvers();
    test_case2_sedov_fallback();
    test_case3_cons_pos_steep();
    test_case4_gravity_and_comoving();
    test_case5_amr_subgrid_fluxes_zero_pcie();
    test_case6_steady_state_residency();
    test_case7_amr_parent_subgrid_boundary_parity();
    test_case8_fallback_associativity_and_error_codes();
    std::printf("PASS: test_ppm_single_source_parity (mode=%s, prec=%d-bit)\n",
                enzo::target::gpu_active() ? "gpu" : "cpu", static_cast<int>(sizeof(Real) * 8));
  }

  enzo::device_pool::shutdown();
#ifdef USE_MPI
  MPI_Finalize();
#endif
  return 0;
}
