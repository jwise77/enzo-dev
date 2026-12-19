#include "EnzoPhysConstants.h"
#include "EnzoTraits.h"
#include "EnzoTypes.h"
#include "macros_and_parameters.h"
#include "phys_constants.h"
#include "EnzoGeometry.h"
#include "EnzoTestHelpers.h"

#include <cmath>
#include <cstdint>
#include <cstdio>

extern "C" void FORTRAN_NAME(enzo_phys_const_probe)(Real *vals);
extern "C" void FORTRAN_NAME(spline)(Real *x, Real *y, Eint *n, Real *yp1, Real *ypn, Real *y2);
extern "C" void FORTRAN_NAME(splint)(Real *xa, Real *ya, Real *y2a, Eint *n, Real *x, Real *y);

int main() {
  // 1. Verify legacy phys_constants.h inline constexpr exports match enzo::phys::*
  static_assert(kboltz == enzo::phys::kboltz);
  static_assert(mh == enzo::phys::mh);
  static_assert(me == enzo::phys::me);
  static_assert(pi == enzo::phys::pi);
  static_assert(h_planck == enzo::phys::h_planck);
  static_assert(erg_eV == enzo::phys::erg_eV);
  static_assert(eV_erg == enzo::phys::eV_erg);
  static_assert(clight == enzo::phys::clight);
  static_assert(GravConst == enzo::phys::GravConst);
  static_assert(sigma_sb == enzo::phys::sigma_sb);
  static_assert(SolarMass == enzo::phys::SolarMass);
  static_assert(Mpc_cm == enzo::phys::Mpc_cm);
  static_assert(kpc_cm == enzo::phys::kpc_cm);
  static_assert(pc_cm == enzo::phys::pc_cm);
  static_assert(Myr_s == enzo::phys::Myr_s);
  static_assert(yr_s == enzo::phys::yr_s);
  static_assert(km_cm == enzo::phys::km_cm);

  // 2. Verify Fortran phys_const.def parity with C++ EnzoPhysConstants.h
  Real fvals[16] = {};
  FORTRAN_NAME(enzo_phys_const_probe)(fvals);

  const double expected[16] = {
      enzo::phys::kboltz,   enzo::phys::mh,        enzo::phys::me,     enzo::phys::pi,
      enzo::phys::h_planck, enzo::phys::erg_eV,    enzo::phys::clight, enzo::phys::GravConst,
      enzo::phys::sigma_sb, enzo::phys::SolarMass, enzo::phys::Mpc_cm, enzo::phys::kpc_cm,
      enzo::phys::pc_cm,    enzo::phys::Myr_s,     enzo::phys::yr_s,   enzo::phys::km_cm,
  };
  for (int i = 0; i < 16; ++i) {
    const Real exp_r = static_cast<Real>(expected[i]);
    const Real rel_err = std::abs(fvals[i] - exp_r) / std::abs(exp_r);
    ENZO_TEST_REQUIRE(rel_err <= static_cast<Real>(10) * enzo::real_epsilon);
  }

  // 3. Verify variadic 3-arg and 4-arg enzo::min / enzo::max
  static_assert(enzo::min(5, 2, 9) == 2);
  static_assert(enzo::max(5, 2, 9) == 9);
  static_assert(enzo::min(10, -3, 4, 0) == -3);
  static_assert(enzo::max(10, -3, 4, 25) == 25);
  ENZO_TEST_NEAR(enzo::min(1.5f, 0.25, 3.0), 0.25, 1.0);
  ENZO_TEST_NEAR(enzo::max(1.5f, 0.25, 3.0L), 3.0L, 1.0L);

  // 4. Verify periodic minimum-image and Euclidean geometry helpers
  const Coord period[3] = {static_cast<Coord>(1.0), static_cast<Coord>(2.0),
                           static_cast<Coord>(4.0)};
  ENZO_TEST_NEAR(
      enzo::geo::periodic_delta(static_cast<Coord>(0.05), static_cast<Coord>(0.95), period[0]),
      static_cast<Coord>(0.1), static_cast<Coord>(10));
  ENZO_TEST_NEAR(
      enzo::geo::periodic_dist2(static_cast<Coord>(0.05), static_cast<Coord>(0.1),
                                static_cast<Coord>(0.2), static_cast<Coord>(0.95),
                                static_cast<Coord>(1.9), static_cast<Coord>(3.8), period),
      static_cast<Coord>(0.1 * 0.1 + 0.2 * 0.2 + 0.4 * 0.4), static_cast<Coord>(20));
  const Coord p1[3] = {static_cast<Coord>(1.0), static_cast<Coord>(2.0), static_cast<Coord>(3.0)};
  const Coord p2[3] = {static_cast<Coord>(4.0), static_cast<Coord>(6.0), static_cast<Coord>(3.0)};
  ENZO_TEST_NEAR(enzo::geo::euclidean_dist(p1, p2), static_cast<Coord>(5.0),
                 static_cast<Coord>(10));

  // 5. Verify shared Fortran cubic spline (clamped & natural BCs)
  constexpr Eint kSplinePts = 5;
  Real xs[kSplinePts], ys[kSplinePts], y2[kSplinePts];
  for (Eint i = 0; i < kSplinePts; ++i) {
    const Real x = static_cast<Real>(i);
    xs[i] = x;
    ys[i] =
        static_cast<Real>(2) * x * x * x - static_cast<Real>(3) * x * x + x + static_cast<Real>(5);
  }
  // Exact derivative y'(x) = 6 x^2 - 6 x + 1 -> y'(0) = 1, y'(4) = 73
  Real yp1 = static_cast<Real>(1.0);
  Real ypn = static_cast<Real>(73.0);
  Eint n_arg = kSplinePts;
  FORTRAN_NAME(spline)(xs, ys, &n_arg, &yp1, &ypn, y2);
  Real xq = static_cast<Real>(2.5);
  Real yq = static_cast<Real>(0.0);
  FORTRAN_NAME(splint)(xs, ys, y2, &n_arg, &xq, &yq);
  const Real y_exact = static_cast<Real>(2) * xq * xq * xq - static_cast<Real>(3) * xq * xq + xq +
                       static_cast<Real>(5);
  ENZO_TEST_NEAR(yq, y_exact, static_cast<Real>(100));

  // Natural spline (yp > 0.99e30) reproduces linear function exactly
  Real ys_lin[kSplinePts];
  for (Eint i = 0; i < kSplinePts; ++i) {
    ys_lin[i] = static_cast<Real>(3) * xs[i] + static_cast<Real>(2);
  }
  Real big_yp = static_cast<Real>(1.0e32);
  FORTRAN_NAME(spline)(xs, ys_lin, &n_arg, &big_yp, &big_yp, y2);
  FORTRAN_NAME(splint)(xs, ys_lin, y2, &n_arg, &xq, &yq);
  ENZO_TEST_NEAR(yq, static_cast<Real>(9.5), static_cast<Real>(100));

  std::puts("test_phys_constants_and_geometry PASSED");
  return 0;
}
