/***********************************************************************
/
/  UNIT TEST: CODE REVIEW REGRESSIONS (PHASE 1)
/
/  PURPOSE:
/    Regression tests covering critical fixes from the whole-codebase
/    review:
/      - C1/C2: MHD compose_total_energy / extract_internal_energy parity
/               and grid::RestoreMHDTotalEnergyAfterCooling (vx == 0)
/      - C3:    3D right-face reflecting BC mirror symmetry on dim=0,1,2
/      - C5:    5D Cloudy non-uniform axis-4 bisection interpolation
/      - C7/26: CosmologyTable bin-0 log10 monotonicity & concurrent lookup
/      - C24:   EnzoDevicePool concurrent host slab alloc/pin/free safety
/
************************************************************************/

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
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

#include "EnzoDevicePool.h"
#include "EnzoEOS.h"
#include "EnzoTarget.h"
#include "EnzoTestHelpers.h"
#include "cooling/RateCoolKernels.h"

Eint SetDefaultGlobalValues(TopGridData &MetaData);
Eint InitializeCosmologyTable();
Eint CosmologyTableComputeTimeFromRedshift(FLOAT z, FLOAT *time);
Eint CosmologyTableComputeExpansionFactor(FLOAT time, FLOAT *a);

void my_exit(Eint status) {
  std::exit(static_cast<int>(status));
}

namespace {

void test_c1_c2_mhd_eos_parity() {
  /* C1: Verify RestoreMHDTotalEnergyAfterCooling does not rotate (rho, vx, vy, vz).
     Choosing vx = 0.0 triggers division-by-zero / Inf under the old rotated call. */
  TopGridData MetaData;
  SetDefaultGlobalValues(MetaData);
  MyProcessorNumber = 0;
  NumberOfProcessors = 1;
  UseMHD = 1;
  DualEnergyFormalism = 1;
  HydroMethod = MHD_RK;
  Gamma = Real(5.0) / Real(3.0);

  grid g;
  Eint dims[MAX_DIMENSION] = {4, 4, 4};
  FLOAT left[MAX_DIMENSION] = {0.0, 0.0, 0.0};
  FLOAT right[MAX_DIMENSION] = {1.0, 1.0, 1.0};
  g.PrepareGrid(3, dims, left, right, 0);
  g.SetProcessorNumber(0);

  Eint init_types[9] = {Density,   TotalEnergy, InternalEnergy, Velocity1, Velocity2,
                        Velocity3, Bfield1,     Bfield2,        Bfield3};
  ENZO_TEST_REQUIRE(g.AddFields(init_types, 9) == SUCCESS);

  const Eint size = dims[0] * dims[1] * dims[2];
  const Eint stride = g.GetBaryonFieldStride();
  Real *slab = g.GetBaryonSlabHost();
  ENZO_TEST_REQUIRE(slab != nullptr);
  const Real rho = Real(2.5);
  const Real ge = Real(3.0);
  const Real vx = Real(0.0);
  const Real vy = Real(1.5);
  const Real vz = Real(-0.5);
  const Real bx = Real(1.0);
  const Real by = Real(2.0);
  const Real bz = Real(-1.0);

  for (Eint n = 0; n < size; ++n) {
    slab[0 * stride + n] = rho;
    slab[1 * stride + n] = Real(0.0);
    slab[2 * stride + n] = ge;
    slab[3 * stride + n] = vx;
    slab[4 * stride + n] = vy;
    slab[5 * stride + n] = vz;
    slab[6 * stride + n] = bx;
    slab[7 * stride + n] = by;
    slab[8 * stride + n] = bz;
  }

  enzo::ctx::HydroFieldIndices h{};
  h.Dens = 0;
  h.TE = 1;
  h.GE = 2;
  h.Vel1 = 3;
  h.Vel2 = 4;
  h.Vel3 = 5;
  enzo::ctx::MHDFieldIndices m{};
  m.B1 = 6;
  m.B2 = 7;
  m.B3 = 8;
  m.active = true;

  g.RestoreMHDTotalEnergyAfterCooling(size, h, m, nullptr);

  const Real expected_te = ge + Real(0.5) * (vx * vx + vy * vy + vz * vz) +
                           Real(0.5) * (bx * bx + by * by + bz * bz) / rho;
  for (Eint n = 0; n < size; ++n) {
    ENZO_TEST_REQUIRE(std::isfinite(static_cast<double>(slab[1 * stride + n])));
    ENZO_TEST_NEAR(slab[1 * stride + n], expected_te, Real(16.0));
  }

  /* C2: extract_internal_energy with dual_energy=false, is_mhd=true, is_zeus=false */
  const Real extracted = enzo::eos::extract_internal_energy(expected_te, Real(0.0), rho, vx, vy, vz,
                                                            bx, by, bz, false, true, false);
  ENZO_TEST_NEAR(extracted, ge, Real(16.0));
  std::printf("  [PASS] C1/C2 MHD EOS compose/extract parity\n");
}

void test_c3_reflecting_bc_symmetry() {
  TopGridData MetaData;
  SetDefaultGlobalValues(MetaData);
  MyProcessorNumber = 0;
  NumberOfProcessors = 1;
  NumberOfGhostZones = 3;
  DomainLeftEdge[0] = DomainLeftEdge[1] = DomainLeftEdge[2] = FLOAT(0.0);
  DomainRightEdge[0] = DomainRightEdge[1] = DomainRightEdge[2] = FLOAT(1.0);

  grid g;
  Eint dims[MAX_DIMENSION] = {10, 10, 10};  // active [3..6], 3 ghosts per side
  FLOAT left[MAX_DIMENSION] = {0.0, 0.0, 0.0};
  FLOAT right[MAX_DIMENSION] = {1.0, 1.0, 1.0};
  g.PrepareGrid(3, dims, left, right, 0);
  g.SetProcessorNumber(0);

  Eint init_types[4] = {Density, Velocity1, Velocity2, Velocity3};
  ENZO_TEST_REQUIRE(g.AddFields(init_types, 4) == SUCCESS);

  const Eint stride = g.GetBaryonFieldStride();
  Real *slab = g.GetBaryonSlabHost();
  ENZO_TEST_REQUIRE(slab != nullptr);
  const Eint d0 = dims[0], d1 = dims[1], d2 = dims[2];
  for (Eint k = 0; k < d2; ++k) {
    for (Eint j = 0; j < d1; ++j) {
      for (Eint i = 0; i < d0; ++i) {
        const Eint idx = i + (j + k * d1) * d0;
        const Real base = Real(100 * k + 10 * j + i + 1);
        slab[0 * stride + idx] = base;
        slab[1 * stride + idx] = base + Real(0.1);
        slab[2 * stride + idx] = base + Real(0.2);
        slab[3 * stride + idx] = base + Real(0.3);
      }
    }
  }

  boundary_type lbc[MAX_DIMENSION] = {reflecting, reflecting, reflecting};
  boundary_type rbc[MAX_DIMENSION] = {reflecting, reflecting, reflecting};
  ENZO_TEST_REQUIRE(g.CheckForExternalReflections(lbc, rbc) == SUCCESS);
  g.RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
  slab = g.GetBaryonSlabHost();

  /* Right face mirrors: ghost (e+1, e+2, e+3) must mirror interior (e, e-1, e-2). */
  const Eint e0 = 6, e1 = 6, e2 = 6;
  const Eint ic = 4, jc = 4, kc = 4;
  for (Eint off = 0; off < 3; ++off) {
    /* dim = 0 */
    const Eint gx = (e0 + 1 + off) + (jc + kc * d1) * d0;
    const Eint ix = (e0 - off) + (jc + kc * d1) * d0;
    ENZO_TEST_NEAR(slab[0 * stride + gx], slab[0 * stride + ix], Real(8.0));
    ENZO_TEST_NEAR(slab[1 * stride + gx], -slab[1 * stride + ix], Real(8.0));

    /* dim = 1 (previously off by 2 cells!) */
    const Eint gy = ic + ((e1 + 1 + off) + kc * d1) * d0;
    const Eint iy = ic + ((e1 - off) + kc * d1) * d0;
    ENZO_TEST_NEAR(slab[0 * stride + gy], slab[0 * stride + iy], Real(8.0));
    ENZO_TEST_NEAR(slab[2 * stride + gy], -slab[2 * stride + iy], Real(8.0));

    /* dim = 2 (previously off by 2 cells!) */
    const Eint gz = ic + (jc + (e2 + 1 + off) * d1) * d0;
    const Eint iz = ic + (jc + (e2 - off) * d1) * d0;
    ENZO_TEST_NEAR(slab[0 * stride + gz], slab[0 * stride + iz], Real(8.0));
    ENZO_TEST_NEAR(slab[3 * stride + gz], -slab[3 * stride + iz], Real(8.0));
  }
  std::printf("  [PASS] C3 3D right-face reflecting BC symmetry (dim=0,1,2)\n");
}

void test_c5_cloudy_5d_axis4_bisection() {
  /* Build a 5D table with non-uniform axis 3 (1-based axis 4: redshift) */
  const Real p0[2] = {Real(0.0), Real(1.0)};
  const Real p1[2] = {Real(0.0), Real(1.0)};
  const Real p2[2] = {Real(0.0), Real(1.0)};
  const Real p3[5] = {Real(0.0), Real(0.1), Real(0.5), Real(2.0), Real(10.0)};
  const Real p4[2] = {Real(0.0), Real(1.0)};

  /* Linear function f = 1 + 2*x0 + 3*x1 + 5*x2 + 7*x3 + 11*x4 */
  std::vector<Real> data(2 * 2 * 2 * 5 * 2, Real(0.0));
  std::size_t idx = 0;
  for (int i0 = 0; i0 < 2; ++i0)
    for (int i1 = 0; i1 < 2; ++i1)
      for (int i2 = 0; i2 < 2; ++i2)
        for (int i3 = 0; i3 < 5; ++i3)
          for (int i4 = 0; i4 < 2; ++i4) {
            data[idx++] = Real(1.0) + Real(2.0) * p0[i0] + Real(3.0) * p1[i1] + Real(5.0) * p2[i2] +
                          Real(7.0) * p3[i3] + Real(11.0) * p4[i4];
          }

  enzo::cooling::RateCoolTableView tv{};
  tv.cl_rank = 5;
  tv.cl_par[0] = p0;
  tv.cl_par[1] = p1;
  tv.cl_par[2] = p2;
  tv.cl_par[3] = p3;
  tv.cl_par[4] = p4;
  tv.cl_dim[0] = 2;
  tv.cl_dim[1] = 2;
  tv.cl_dim[2] = 2;
  tv.cl_dim[3] = 5;
  tv.cl_dim[4] = 2;
  tv.cl_dpar[0] = Real(1.0);
  tv.cl_dpar[1] = Real(1.0);
  tv.cl_dpar[2] = Real(1.0);
  tv.cl_dpar[3] = Real(0.1);  // non-uniform spacing!
  tv.cl_dpar[4] = Real(1.0);

  const Real test_x3[3] = {Real(0.05), Real(1.25), Real(6.0)};
  for (Real x3 : test_x3) {
    const Real x0 = Real(0.25), x1 = Real(0.5), x2 = Real(0.75), x4 = Real(0.4);
    const Real expected = Real(1.0) + Real(2.0) * x0 + Real(3.0) * x1 + Real(5.0) * x2 +
                          Real(7.0) * x3 + Real(11.0) * x4;
    const Real actual = enzo::cooling::rc_cloudy_interp_nd(tv, data.data(), x0, x1, x2, x3, x4);
    ENZO_TEST_NEAR(actual, expected, Real(32.0));
  }
  std::printf("  [PASS] C5 5D Cloudy non-uniform axis-4 bisection\n");
}

void test_c7_c26_cosmology_table() {
  TopGridData MetaData;
  SetDefaultGlobalValues(MetaData);
  ComovingCoordinates = 1;
  OmegaMatterNow = 0.3;
  OmegaLambdaNow = 0.7;
  OmegaRadiationNow = 0.0;
  CosmologyTableNumberOfBins = 200;
  CosmologyTableLogaInitial = -3.0;
  CosmologyTableLogaFinal = 0.0;
  delete[] CosmologyTableLoga;
  delete[] CosmologyTableLogt;
  CosmologyTableLoga = nullptr;
  CosmologyTableLogt = nullptr;

  ENZO_TEST_REQUIRE(InitializeCosmologyTable() == SUCCESS);
  /* C7: Bin 0 must be in log10(t) and strictly less than bin 1 */
  ENZO_TEST_REQUIRE(CosmologyTableLogt[0] < CosmologyTableLogt[1]);
  for (Eint i = 1; i < CosmologyTableNumberOfBins; ++i) {
    ENZO_TEST_REQUIRE(CosmologyTableLogt[i - 1] < CosmologyTableLogt[i]);
  }

  /* C26: Concurrent OpenMP expansion factor lookups without data race */
  int any_bad = 0;
#ifdef _OPENMP
#pragma omp parallel for reduction(| : any_bad)
#endif
  for (int k = 0; k < 64; ++k) {
    const FLOAT z = FLOAT(0.1) + FLOAT(k) * FLOAT(0.5);
    FLOAT t = FLOAT(0.0);
    FLOAT a_out = FLOAT(0.0);
    CosmologyTableComputeTimeFromRedshift(z, &t);
    CosmologyTableComputeExpansionFactor(t, &a_out);
    const FLOAT a_ref = FLOAT(1.0) / (FLOAT(1.0) + z);
    if (std::fabs(static_cast<double>(a_out - a_ref)) > 1.0e-3 * static_cast<double>(a_ref)) {
      any_bad = 1;
    }
  }
  ENZO_TEST_REQUIRE(any_bad == 0);

  delete[] CosmologyTableLoga;
  delete[] CosmologyTableLogt;
  CosmologyTableLoga = nullptr;
  CosmologyTableLogt = nullptr;
  std::printf("  [PASS] C7/C26 CosmologyTable bin-0 log10 & concurrent lookup\n");
}

void test_c24_device_pool_concurrent_pin_free() {
  /* Stress concurrent alloc/pin/free of host slabs across threads. */
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
  for (int i = 0; i < 64; ++i) {
    const std::size_t sz = static_cast<std::size_t>(4096 * ((i % 4) + 1));
    void *p = enzo::device_pool::alloc_host_slab(sz);
    ENZO_TEST_REQUIRE(p != nullptr);
    enzo::device_pool::pin_host_slab(p);
    enzo::device_pool::free_host_slab(p, sz);
  }
  std::printf("  [PASS] C24 EnzoDevicePool concurrent host slab alloc/pin/free\n");
}

}  // namespace

int main() {
  std::printf("Running test_code_review_regressions...\n");
  test_c1_c2_mhd_eos_parity();
  test_c3_reflecting_bc_symmetry();
  test_c5_cloudy_5d_axis4_bisection();
  test_c7_c26_cosmology_table();
  test_c24_device_pool_concurrent_pin_free();
  std::printf("ALL test_code_review_regressions PASSED!\n");
  return 0;
}
