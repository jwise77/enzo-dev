/***********************************************************************
/
/  UNIT TEST: 4TH-ORDER TRANSVERSE FV QUADRATURE, SSPRK3, & FOFC
/
/  Verifies:
/    - Buchmuller & Helzel (2014) face-state de-averaging + point-flux
/      re-averaging achieves O(h^4) flux accuracy on nonlinear flux F = rho*u^2
/      (confirming state-only de-averaging degrades to O(h^2))
/    - Transverse positivity limiter clamps safely onto [floor, face]
/    - 2-slab Shu-Osher SSPRK3 weights sum to 1 and achieve O(dt^3) on du/dt=-u^2
/    - FOFC provisional state checker detects NaN, negative density, negative P
/
************************************************************************/

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <limits>
#include <vector>

#include "HPRefinementParameters.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "rk/RkFOFC.h"
#include "rk/RkTransverseQuad.h"
#include "rk/RkTypes.h"

namespace {

int g_failures = 0;

void CheckTrue(bool cond, const char *msg) {
  if (!cond) {
    std::fprintf(stderr, "FAIL: %s\n", msg);
    ++g_failures;
  }
}

void CheckNear(double got, double exp, double tol, const char *msg) {
  if (std::fabs(got - exp) > tol || !std::isfinite(got)) {
    std::fprintf(stderr, "FAIL: %s (got %.12e, exp %.12e, tol %.3e)\n", msg, got, exp, tol);
    ++g_failures;
  }
}

constexpr double kTwoPi = 6.283185307179586476925286766559;

double RhoPt(double y) {
  return 2.0 + 0.5 * std::sin(kTwoPi * y);
}
double UPt(double y) {
  return 1.5 + 0.4 * std::cos(kTwoPi * y);
}

double SimpsonAvg(double (*fn)(double), double y0, double dy, int nsub = 64) {
  const double h = dy / static_cast<double>(nsub);
  double s = fn(y0) + fn(y0 + dy);
  for (int k = 1; k < nsub; ++k) {
    s += ((k % 2) ? 4.0 : 2.0) * fn(y0 + static_cast<double>(k) * h);
  }
  return (s * h / 3.0) / dy;
}

double FluxPt(double y) {
  return RhoPt(y) * UPt(y) * UPt(y);
}

void TestTransverseQuadrature4thOrder() {
  using namespace enzo::rk::hp;
  const int Ns[3] = {16, 32, 64};
  double err_full[3] = {};
  double err_state_only[3] = {};

  for (int m = 0; m < 3; ++m) {
    const int N = Ns[m];
    const double dy = 1.0 / static_cast<double>(N);
    std::vector<double> rbar(static_cast<std::size_t>(N));
    std::vector<double> ubar(static_cast<std::size_t>(N));
    std::vector<double> fpt(static_cast<std::size_t>(N));
    for (int j = 0; j < N; ++j) {
      rbar[static_cast<std::size_t>(j)] = SimpsonAvg(RhoPt, j * dy, dy);
      ubar[static_cast<std::size_t>(j)] = SimpsonAvg(UPt, j * dy, dy);
    }
    auto at = [&](const std::vector<double> &v, int j) {
      return v[static_cast<std::size_t>(((j % N) + N) % N)];
    };
    double s_state_only = 0.0;
    for (int j = 0; j < N; ++j) {
      const double wc[2] = {at(rbar, j), at(ubar, j)};
      const double wm[2] = {at(rbar, j - 1), at(ubar, j - 1)};
      const double wp[2] = {at(rbar, j + 1), at(ubar, j + 1)};
      const double z[2] = {0.0, 0.0};
      double wpt[2] = {};
      deaverage_face_state_transverse<double, 2>(2, 2, wc, wm, wp, z, z, 1e-10, 1e-10, wpt, -1);
      fpt[static_cast<std::size_t>(j)] = wpt[0] * wpt[1] * wpt[1];
      const double f_ex = SimpsonAvg(FluxPt, j * dy, dy);
      const double e0 = fpt[static_cast<std::size_t>(j)] - f_ex;
      s_state_only += e0 * e0;
    }
    double s_full = 0.0;
    for (int j = 0; j < N; ++j) {
      const double f_avg =
          reaverage_face_flux_scalar(2, at(fpt, j), at(fpt, j - 1), at(fpt, j + 1), 0.0, 0.0);
      const double f_ex = SimpsonAvg(FluxPt, j * dy, dy);
      const double e = f_avg - f_ex;
      s_full += e * e;
    }
    err_state_only[m] = std::sqrt(s_state_only / static_cast<double>(N));
    err_full[m] = std::sqrt(s_full / static_cast<double>(N));
  }

  const double r_so = std::log2(err_state_only[1] / err_state_only[2]);
  const double r_full = std::log2(err_full[1] / err_full[2]);
  std::printf("Transverse quad (32->64): state-only=%.2f (err=%.3e), full BH14=%.2f (err=%.3e)\n",
              r_so, err_state_only[2], r_full, err_full[2]);
  CheckTrue(r_so < 2.2, "State-only de-averaging stays O(h^2)");
  CheckTrue(r_full >= 3.8, "Full state+flux transverse quad achieves O(h^4)");

  /* Positivity limiter */
  const double th = transverse_positivity_theta(1.0, 48.0, 0.1);
  CheckNear(1.0 - (th / 24.0) * 48.0, 0.1, 1.0e-14, "Positivity theta hits exact floor");
  CheckNear(transverse_positivity_theta(1.0, 2.0, 0.1), 1.0, 1.0e-14,
            "Positivity theta leaves safe state untouched");
}

void TestSSPRK3WeightsAndOrder() {
  using namespace enzo::rk;
  double fsum = 0.0;
  for (int s = 0; s < 3; ++s) {
    const auto w = rk_stage_weights(3, s);
    fsum += static_cast<double>(w.flux_coef);
    CheckTrue(w.final_stage == 2, "SSPRK3 final_stage = 2");
  }
  CheckNear(fsum, 1.0, 1.0e-6, "SSPRK3 flux weights sum to 1");

  /* Temporal convergence on du/dt = -u^2, u(0) = 1 -> u(1) = 0.5 */
  const int steps[3] = {10, 20, 40};
  double errs[3] = {};
  for (int k = 0; k < 3; ++k) {
    const double dt = 1.0 / static_cast<double>(steps[k]);
    double u = 1.0;
    for (int n = 0; n < steps[k]; ++n) {
      const double u0 = u;
      for (int s = 0; s < 3; ++s) {
        const auto w = rk_stage_weights(3, s);
        const double c1 = static_cast<double>(w.c1);
        const double c2 = static_cast<double>(w.c2);
        u = c1 * u0 + (1.0 - c1) * u + c2 * dt * (-u * u);
      }
    }
    errs[k] = std::fabs(u - 0.5);
  }
  const double rate = std::log2(errs[1] / errs[2]);
  std::printf("SSPRK3 temporal rate (20->40): %.2f (err=%.3e)\n", rate, errs[2]);
  CheckTrue(rate >= 2.9, "SSPRK3 temporal rate >= 2.9");
}

void TestFOFCDetector() {
  using namespace enzo::rk::hp;
  const double gam = 5.0 / 3.0;
  const double nan = std::numeric_limits<double>::quiet_NaN();
  CheckTrue(!is_provisional_state_troubled(1.0, 0.5, 0.0, 0.0, 2.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0, 0,
                                           0, 0, 0.0, 1e-12, 1e-12, gam),
            "Healthy hydro state not troubled");
  CheckTrue(is_provisional_state_troubled(-0.1, 0.0, 0.0, 0.0, 2.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0, 0,
                                          0, 0, 0.0, 1e-12, 1e-12, gam),
            "Negative density flagged");
  CheckTrue(is_provisional_state_troubled(1.0, 2.0, 0.0, 0.0, 1.5, 0.0, 0.0, 0.0, 0.0, 0.0, 0, 0, 0,
                                          0, 0.0, 1e-12, 1e-12, gam),
            "Negative internal energy flagged");
  CheckTrue(is_provisional_state_troubled(nan, 0.0, 0.0, 0.0, 2.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0, 0, 0,
                                          0, 0.0, 1e-12, 1e-12, gam),
            "NaN density flagged");
  CheckTrue(is_provisional_state_troubled(1.0, 0.0, 0.0, 0.0, 2.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1, 0, 1,
                                          0, -1e-3, 1e-12, 1e-12, gam),
            "Negative dual-energy Eint flagged");
  /* Barotropic EOS (EOSType = 3) with Gamma = 1.0 must NOT flag healthy cells. */
  CheckTrue(!is_provisional_state_troubled(1.0, 0.5, 0.0, 0.0, 0.125, 0.0, 0.0, 0.0, 0.0, 0.0, 0, 0,
                                           0, 3, 0.0, 1e-12, 1e-30, 1.0),
            "Isothermal EOSType=3 Gamma=1.0 healthy cell not troubled");
  /* MHD Phi NaN and negative cosmic-ray energy must be flagged. */
  CheckTrue(is_provisional_state_troubled(1.0, 0.0, 0.0, 0.0, 2.0, 0.1, 0.0, 0.0, nan, 0.1, 1, 1, 0,
                                          0, 0.0, 1e-12, 1e-12, gam),
            "MHD Phi NaN flagged");
  CheckTrue(is_provisional_state_troubled(1.0, 0.0, 0.0, 0.0, 2.0, 0.1, 0.0, 0.0, 0.0, -0.1, 1, 1,
                                          0, 0, 0.0, 1e-12, 1e-12, gam),
            "MHD negative Ecr flagged");
}

void TestHPParameters() {
  using namespace enzo::hp;
  HPRefinementParams p;
  SetDefaultHPParams(p);
  CheckTrue(!HasNonDefaultHPParams(p), "Defaults have HasNonDefaultHPParams == false");
  int nghost = 3;
  ValidateAndNormalizeHPParams(p, nghost, PPM_DirectEuler, PPM);
  CheckTrue(!HasNonDefaultHPParams(p), "ValidateAndNormalizeHPParams keeps defaults non-mutated");
  const double frac_tol = (sizeof(Real) == 4) ? 1.0e-6 : 1.0e-12;
  CheckNear(static_cast<double>(effective_hydro_cost_fraction(p, 0, 0)), 1.0, frac_tol,
            "Auto hydro cost fraction pure hydro");
  CheckNear(static_cast<double>(effective_hydro_cost_fraction(p, 1, 0)), 0.35, frac_tol,
            "Auto hydro cost fraction with chemistry");
  CheckTrue(ReadHPParamLine("HPUseFOFC = 1\n", p), "ReadHPParamLine parses HPUseFOFC");
  CheckTrue(HasNonDefaultHPParams(p), "HasNonDefaultHPParams detects HPUseFOFC = 1");
}

}  // namespace

int main() {
  TestTransverseQuadrature4thOrder();
  TestSSPRK3WeightsAndOrder();
  TestFOFCDetector();
  TestHPParameters();
  if (g_failures != 0) {
    std::fprintf(stderr, "test_hp_transverse_and_ssprk3 FAILED (%d failures)\n", g_failures);
    return EXIT_FAILURE;
  }
  std::printf("test_hp_transverse_and_ssprk3 PASSED\n");
  return EXIT_SUCCESS;
}
