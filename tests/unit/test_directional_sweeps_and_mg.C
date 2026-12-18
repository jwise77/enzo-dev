#define ENZO_FLD_COMMON_PURE_CORE

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <vector>

#include "EnzoTypes.h"
#include "macros_and_parameters.h"
#include "EnzoDirectionalAxis.h"
#include "EnzoFLDCommon.h"
#include "EnzoTestHelpers.h"

extern "C" void FORTRAN_NAME(mg_prolong)(Real *source, Real *dest, Eint *ndim, Eint *sdim1,
                                         Eint *sdim2, Eint *sdim3, Eint *ddim1, Eint *ddim2,
                                         Eint *ddim3);

extern "C" void FORTRAN_NAME(mg_prolong2)(Real *source, Real *dest, Eint *ndim, Eint *sdim1,
                                          Eint *sdim2, Eint *sdim3, Eint *ddim1, Eint *ddim2,
                                          Eint *ddim3);

#ifdef _OPENMP
extern "C" Eint enzo_omp_inner_threads_() {
  return 1;
}
#endif

namespace {

void TestDirectionalAxisAndLaplacian() {
  // 1. Cyclic forward & inverse permutation consistency
  for (int axis = 0; axis < 3; ++axis) {
    for (int comp = 0; comp < 3; ++comp) {
      const int mapped = enzo::axis::kCyclicMap[axis][comp];
      ENZO_TEST_REQUIRE(enzo::axis::kInvCyclicMap[axis][mapped] == comp);
    }
    const int t0 = enzo::axis::kFaceTransverseAxes[axis][0];
    const int t1 = enzo::axis::kFaceTransverseAxes[axis][1];
    ENZO_TEST_REQUIRE(t0 < t1);
    ENZO_TEST_REQUIRE(t0 != axis && t1 != axis);
  }

  // 2. 3D rotational invariance of cell_index_3d under cyclic axis mapping
  const Eint dims[3] = {5, 7, 9};
  for (Eint k = 0; k < dims[2]; ++k) {
    for (Eint j = 0; j < dims[1]; ++j) {
      for (Eint i = 0; i < dims[0]; ++i) {
        const Eint ref = enzo::axis::cell_index_3d(i, j, k, dims[0], dims[1]);
        const Eint phys[3] = {i, j, k};
        for (int axis = 0; axis < 3; ++axis) {
          const Eint d0 = enzo::axis::kCyclicMap[axis][0];
          const Eint d1 = enzo::axis::kCyclicMap[axis][1];
          const Eint d2 = enzo::axis::kCyclicMap[axis][2];
          Eint rebuilt[3] = {0, 0, 0};
          rebuilt[d0] = phys[d0];
          rebuilt[d1] = phys[d1];
          rebuilt[d2] = phys[d2];
          const Eint got =
              enzo::axis::cell_index_3d(rebuilt[0], rebuilt[1], rebuilt[2], dims[0], dims[1]);
          ENZO_TEST_REQUIRE(got == ref);
        }
      }
    }
  }

  // 3. Strided discrete Laplacian exactness on quadratic u(x,y,z) = x^2 + 2*y^2 + 3*z^2
  //    (Laplacian = 2 in 1D, 6 in 2D, 12 in 3D for both step=1 and step=2).
  const double tol = (sizeof(Real) == 4) ? 5e-3 : 1e-10;
  const FLOAT dx[3] = {static_cast<FLOAT>(0.25), static_cast<FLOAT>(0.5), static_cast<FLOAT>(0.2)};

  for (Eint rank = 1; rank <= 3; ++rank) {
    const Eint n[3] = {9, (rank > 1) ? 9 : 1, (rank > 2) ? 9 : 1};
    const std::size_t total = static_cast<std::size_t>(n[0] * n[1] * n[2]);
    std::vector<double> input(total, 0.0);
    std::vector<double> output(total, 0.0);

    for (Eint k = 0; k < n[2]; ++k) {
      for (Eint j = 0; j < n[1]; ++j) {
        for (Eint i = 0; i < n[0]; ++i) {
          const double x = static_cast<double>(i) * static_cast<double>(dx[0]);
          const double y = static_cast<double>(j) * static_cast<double>(dx[1]);
          const double z = static_cast<double>(k) * static_cast<double>(dx[2]);
          input[static_cast<std::size_t>(enzo::axis::cell_index_3d(i, j, k, n[0], n[1]))] =
              x * x + 2.0 * y * y + 3.0 * z * z;
        }
      }
    }

    const double expected = (rank == 1) ? 2.0 : ((rank == 2) ? 6.0 : 12.0);
    for (Eint step = 1; step <= 2; ++step) {
      const Eint start[3] = {step, (rank > 1) ? step : 0, (rank > 2) ? step : 0};
      const Eint end[3] = {n[0] - 1 - step, (rank > 1) ? (n[1] - 1 - step) : 0,
                           (rank > 2) ? (n[2] - 1 - step) : 0};
      std::fill(output.begin(), output.end(), 0.0);
      enzo::axis::apply_strided_laplacian(input.data(), output.data(), n, rank, dx, start, end,
                                          step);

      for (Eint k = start[2]; k <= end[2]; ++k) {
        for (Eint j = start[1]; j <= end[1]; ++j) {
          for (Eint i = start[0]; i <= end[0]; ++i) {
            const double val =
                output[static_cast<std::size_t>(enzo::axis::cell_index_3d(i, j, k, n[0], n[1]))];
            ENZO_TEST_REQUIRE(std::fabs(val - expected) <= tol);
          }
        }
      }
    }
  }
}

void TestMGProlongLinearExactness() {
  const Real interior_tol =
      (sizeof(Real) == 4) ? static_cast<Real>(1e-4) : static_cast<Real>(1e-11);
  const Real boundary_tol = static_cast<Real>(2e-3);

  auto linear_val = [](Real x, Real y, Real z) -> Real {
    return static_cast<Real>(1.5) + static_cast<Real>(2.0) * x - static_cast<Real>(3.0) * y +
           static_cast<Real>(4.0) * z;
  };

  for (Eint ndim = 1; ndim <= 3; ++ndim) {
    // Vertex-centered mg_prolong: coarse (5) -> fine (9)
    {
      Eint s1 = 5, s2 = (ndim >= 2) ? 5 : 1, s3 = (ndim >= 3) ? 5 : 1;
      Eint d1 = 9, d2 = (ndim >= 2) ? 9 : 1, d3 = (ndim >= 3) ? 9 : 1;
      std::vector<Real> src(static_cast<std::size_t>(s1 * s2 * s3), static_cast<Real>(0.0));
      std::vector<Real> dst(static_cast<std::size_t>(d1 * d2 * d3), static_cast<Real>(0.0));

      for (Eint k = 0; k < s3; ++k) {
        const Real z =
            (ndim >= 3) ? static_cast<Real>(k) / static_cast<Real>(s3 - 1) : static_cast<Real>(0.0);
        for (Eint j = 0; j < s2; ++j) {
          const Real y = (ndim >= 2) ? static_cast<Real>(j) / static_cast<Real>(s2 - 1)
                                     : static_cast<Real>(0.0);
          for (Eint i = 0; i < s1; ++i) {
            const Real x = static_cast<Real>(i) / static_cast<Real>(s1 - 1);
            src[static_cast<std::size_t>(i + s1 * (j + s2 * k))] = linear_val(x, y, z);
          }
        }
      }

      FORTRAN_NAME(mg_prolong)(src.data(), dst.data(), &ndim, &s1, &s2, &s3, &d1, &d2, &d3);

      for (Eint k = 0; k < d3; ++k) {
        const Real z =
            (ndim >= 3) ? static_cast<Real>(k) / static_cast<Real>(d3 - 1) : static_cast<Real>(0.0);
        for (Eint j = 0; j < d2; ++j) {
          const Real y = (ndim >= 2) ? static_cast<Real>(j) / static_cast<Real>(d2 - 1)
                                     : static_cast<Real>(0.0);
          for (Eint i = 0; i < d1; ++i) {
            const Real x = static_cast<Real>(i) / static_cast<Real>(d1 - 1);
            const Real got = dst[static_cast<std::size_t>(i + d1 * (j + d2 * k))];
            const Real exp = linear_val(x, y, z);
            const bool is_interior = (i > 0 && i < d1 - 1) && (ndim < 2 || (j > 0 && j < d2 - 1)) &&
                                     (ndim < 3 || (k > 0 && k < d3 - 1));
            ENZO_TEST_REQUIRE(std::fabs(got - exp) <= (is_interior ? interior_tol : boundary_tol));
          }
        }
      }
    }

    // Cell-centered mg_prolong2: coarse (4) -> fine (8)
    {
      Eint s1 = 4, s2 = (ndim >= 2) ? 4 : 1, s3 = (ndim >= 3) ? 4 : 1;
      Eint d1 = 8, d2 = (ndim >= 2) ? 8 : 1, d3 = (ndim >= 3) ? 8 : 1;
      std::vector<Real> src(static_cast<std::size_t>(s1 * s2 * s3), static_cast<Real>(0.0));
      std::vector<Real> dst(static_cast<std::size_t>(d1 * d2 * d3), static_cast<Real>(0.0));

      for (Eint k = 0; k < s3; ++k) {
        const Real z = (ndim >= 3)
                           ? (static_cast<Real>(k) + static_cast<Real>(0.5)) / static_cast<Real>(s3)
                           : static_cast<Real>(0.0);
        for (Eint j = 0; j < s2; ++j) {
          const Real y =
              (ndim >= 2) ? (static_cast<Real>(j) + static_cast<Real>(0.5)) / static_cast<Real>(s2)
                          : static_cast<Real>(0.0);
          for (Eint i = 0; i < s1; ++i) {
            const Real x = (static_cast<Real>(i) + static_cast<Real>(0.5)) / static_cast<Real>(s1);
            src[static_cast<std::size_t>(i + s1 * (j + s2 * k))] = linear_val(x, y, z);
          }
        }
      }

      FORTRAN_NAME(mg_prolong2)(src.data(), dst.data(), &ndim, &s1, &s2, &s3, &d1, &d2, &d3);

      for (Eint k = 0; k < d3; ++k) {
        const Real z = (ndim >= 3)
                           ? (static_cast<Real>(k) + static_cast<Real>(0.5)) / static_cast<Real>(d3)
                           : static_cast<Real>(0.0);
        for (Eint j = 0; j < d2; ++j) {
          const Real y =
              (ndim >= 2) ? (static_cast<Real>(j) + static_cast<Real>(0.5)) / static_cast<Real>(d2)
                          : static_cast<Real>(0.0);
          for (Eint i = 0; i < d1; ++i) {
            const Real x = (static_cast<Real>(i) + static_cast<Real>(0.5)) / static_cast<Real>(d1);
            const Real got = dst[static_cast<std::size_t>(i + d1 * (j + d2 * k))];
            const Real exp = linear_val(x, y, z);
            const bool is_interior = (i > 0 && i < d1 - 1) && (ndim < 2 || (j > 0 && j < d2 - 1)) &&
                                     (ndim < 3 || (k > 0 && k < d3 - 1));
            if (is_interior) {
              ENZO_TEST_REQUIRE(std::fabs(got - exp) <= interior_tol);
            }
          }
        }
      }
    }
  }
}

void TestFLDCommonPureCore() {
  const Real nu0_HI = enzo::fld::IonizationThresholdHz(0);
  const Real nu0_HeI = enzo::fld::IonizationThresholdHz(1);
  const Real nu0_HeII = enzo::fld::IonizationThresholdHz(2);

  ENZO_TEST_REQUIRE(nu0_HI > static_cast<Real>(3.2e15) && nu0_HI < static_cast<Real>(3.4e15));
  ENZO_TEST_REQUIRE(nu0_HeI > nu0_HI);
  ENZO_TEST_REQUIRE(nu0_HeII > nu0_HeI);
  ENZO_TEST_REQUIRE(enzo::fld::IonizationThresholdHz(99) < static_cast<Real>(0.0));

  // Cross-section threshold values and below-threshold rejection
  ENZO_TEST_REQUIRE(enzo::fld::EvalCrossSection(nu0_HI * static_cast<Real>(0.5), 0) <
                    static_cast<Real>(0.0));
  ENZO_TEST_REQUIRE(enzo::fld::EvalCrossSection(nu0_HI, 0) == static_cast<Real>(6.30e-18));
  ENZO_TEST_REQUIRE(enzo::fld::EvalCrossSection(nu0_HeI, 1) == static_cast<Real>(7.42e-18));
  ENZO_TEST_REQUIRE(enzo::fld::EvalCrossSection(nu0_HeII, 2) == static_cast<Real>(1.575e-18));
  ENZO_TEST_REQUIRE(enzo::fld::EvalCrossSection(static_cast<Real>(2.0) * nu0_HI, 0) >
                    static_cast<Real>(0.0));
  ENZO_TEST_REQUIRE(enzo::fld::EvalCrossSection(static_cast<Real>(2.0) * nu0_HI, 0) <
                    static_cast<Real>(6.30e-18));

  // Radiation spectra
  ENZO_TEST_REQUIRE(enzo::fld::EvalRadiationSpectrum(nu0_HI * static_cast<Real>(0.5), 0) <
                    static_cast<Real>(0.0));
  ENZO_TEST_REQUIRE(std::fabs(enzo::fld::EvalRadiationSpectrum(nu0_HI, 0) -
                              static_cast<Real>(1.0)) <= static_cast<Real>(1e-5));
  ENZO_TEST_REQUIRE(enzo::fld::EvalRadiationSpectrum(nu0_HI, 1) > static_cast<Real>(0.0));
  ENZO_TEST_REQUIRE(enzo::fld::EvalRadiationSpectrum(static_cast<Real>(5.0) * nu0_HI, 2, true) ==
                    static_cast<Real>(0.0));
  ENZO_TEST_REQUIRE(enzo::fld::EvalRadiationSpectrum(static_cast<Real>(5.0) * nu0_HI, 2, false) >
                    static_cast<Real>(0.0));

  // Monochromatic radiation integrals (ESpectrum = -1 and -3)
  enzo::fld::RadiationIntegrals mono_hi;
  const bool ok_m1 = enzo::fld::ComputeRadiationIntegrals(
      -1, false, [](Real nu) { return enzo::fld::EvalRadiationSpectrum(nu, 0); },
      [](Real nu, Eint sp) { return enzo::fld::EvalCrossSection(nu, sp); }, mono_hi);
  ENZO_TEST_REQUIRE(ok_m1);
  ENZO_TEST_REQUIRE(mono_hi.intSigE == static_cast<Real>(1.0));
  ENZO_TEST_REQUIRE(mono_hi.intSigESigHI > static_cast<Real>(6.2e-18) &&
                    mono_hi.intSigESigHI <= static_cast<Real>(6.31e-18));
  ENZO_TEST_REQUIRE(mono_hi.intSigESigHeI == static_cast<Real>(0.0));

  enzo::fld::RadiationIntegrals mono_he2;
  const bool ok_m3 = enzo::fld::ComputeRadiationIntegrals(
      -3, true, [](Real nu) { return enzo::fld::EvalRadiationSpectrum(nu, 0); },
      [](Real nu, Eint sp) { return enzo::fld::EvalCrossSection(nu, sp); }, mono_he2);
  ENZO_TEST_REQUIRE(ok_m3);
  ENZO_TEST_REQUIRE(mono_he2.intSigESigHI > static_cast<Real>(0.0));
  ENZO_TEST_REQUIRE(mono_he2.intSigESigHeI > static_cast<Real>(0.0));
  ENZO_TEST_REQUIRE(mono_he2.intSigESigHeII > static_cast<Real>(1.5e-18));

  // Power-law (-1.5) continuum integral: exact int_{nu0}^{inf} (nu/nu0)^{-1.5} dnu = 2*nu0
  enzo::fld::RadiationIntegrals pl;
  const bool ok_pl = enzo::fld::ComputeRadiationIntegrals(
      0, false, [](Real nu) { return enzo::fld::EvalRadiationSpectrum(nu, 0); },
      [](Real nu, Eint sp) { return enzo::fld::EvalCrossSection(nu, sp); }, pl);
  ENZO_TEST_REQUIRE(ok_pl);
  ENZO_TEST_REQUIRE(pl.intSigE > static_cast<Real>(1.5) * nu0_HI &&
                    pl.intSigE < static_cast<Real>(2.05) * nu0_HI);
  ENZO_TEST_REQUIRE(pl.intSigESigHI > static_cast<Real>(0.0));
  ENZO_TEST_REQUIRE(pl.intSigESigHeI > static_cast<Real>(0.0));
  ENZO_TEST_REQUIRE(pl.intSigESigHeII > static_cast<Real>(0.0));
}

}  // namespace

int main() {
  TestDirectionalAxisAndLaplacian();
  TestMGProlongLinearExactness();
  TestFLDCommonPureCore();
  return 0;
}
