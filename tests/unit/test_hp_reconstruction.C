/***********************************************************************
/
/  UNIT TEST: PR 6A HIGHER-ORDER RECONSTRUCTION & CHARACTERISTIC PROJECTION
/
/  Verifies:
/    - 3rd-order WENO3 (Yamaleev & Carpenter 2009) convergence on smooth wave
/    - 5th-order WENO5-Z (Borges et al. 2008) & PPM5 (Mignone 2014) convergence
/    - Step monotonicity & FP32/FP64 numerical safety
/    - Exact R * L = I round-trip for 5-wave HD, 7-wave MHD (including
/      B_perp = 0, B = 0, and cf = cs degeneracies), and 2-wave GLM
/
************************************************************************/

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <vector>

#include "macros_and_parameters.h"
#include "typedefs.h"
#include "rk/RkReconstructHP.h"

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

double CellAvgCos(double x0, double dx) {
  return (std::sin(kTwoPi * (x0 + dx)) - std::sin(kTwoPi * x0)) / (kTwoPi * dx);
}

void TestConvergenceOrders() {
  using namespace enzo::rk::hp;
  const int Ns[4] = {16, 32, 64, 128};
  double err_plm[4] = {}, err_ppm[4] = {}, err_w3[4] = {}, err_w5[4] = {}, err_p5[4] = {};

  for (int k = 0; k < 4; ++k) {
    const int N = Ns[k];
    const double dx = 1.0 / static_cast<double>(N);
    std::vector<double> q(static_cast<std::size_t>(N));
    for (int i = 0; i < N; ++i) {
      q[static_cast<std::size_t>(i)] = 2.0 + CellAvgCos(static_cast<double>(i) * dx, dx);
    }
    auto at = [&](int i) { return q[static_cast<std::size_t>(((i % N) + N) % N)]; };

    double splm = 0.0, sppm = 0.0, s3 = 0.0, s5 = 0.0, sp5 = 0.0;
    for (int i = 0; i < N; ++i) {
      const double x_face = static_cast<double>(i + 1) * dx;
      const double exact = 2.0 + std::cos(kTwoPi * x_face);
      double pl = 0.0, mr = 0.0;

      plm_cell(at(i - 1), at(i), at(i + 1), 1.5, pl, mr);
      splm += (pl - exact) * (pl - exact);

      ppm_cell(at(i - 2), at(i - 1), at(i), at(i + 1), at(i + 2), 0.0, 0.0, pl, mr);
      sppm += (pl - exact) * (pl - exact);

      weno3_cell(at(i - 2), at(i - 1), at(i), at(i + 1), at(i + 2), pl, mr);
      s3 += (pl - exact) * (pl - exact);

      wenoz5_cell(at(i - 2), at(i - 1), at(i), at(i + 1), at(i + 2), pl, mr);
      s5 += (pl - exact) * (pl - exact);

      ppm5_cell(at(i - 2), at(i - 1), at(i), at(i + 1), at(i + 2), 0.0, pl, mr);
      sp5 += (pl - exact) * (pl - exact);
    }
    err_plm[k] = std::sqrt(splm / static_cast<double>(N));
    err_ppm[k] = std::sqrt(sppm / static_cast<double>(N));
    err_w3[k] = std::sqrt(s3 / static_cast<double>(N));
    err_w5[k] = std::sqrt(s5 / static_cast<double>(N));
    err_p5[k] = std::sqrt(sp5 / static_cast<double>(N));
  }

  const double r_plm = std::log2(err_plm[2] / err_plm[3]);
  const double r_ppm = std::log2(err_ppm[2] / err_ppm[3]);
  const double r_w3 = std::log2(err_w3[2] / err_w3[3]);
  const double r_w5 = std::log2(err_w5[2] / err_w5[3]);
  const double r_p5 = std::log2(err_p5[2] / err_p5[3]);
  std::printf(
      "Convergence rates (64->128): PLM=%.2f (err=%.3e), PPM=%.2f (err=%.3e), "
      "WENO3=%.2f (err=%.3e), WENO5-Z=%.2f (err=%.3e), PPM5=%.2f (err=%.3e)\n",
      r_plm, err_plm[3], r_ppm, err_ppm[3], r_w3, err_w3[3], r_w5, err_w5[3], r_p5, err_p5[3]);
  CheckTrue(r_plm >= 1.9, "PLM empirical L2 rate >= 1.9");
  CheckTrue(r_ppm >= 3.8, "PPM empirical L2 rate >= 3.8");
  CheckTrue(r_w3 >= 2.8, "WENO3 empirical L2 rate >= 2.8");
  CheckTrue(r_w5 >= 4.7, "WENO5-Z empirical L2 rate >= 4.7");
  CheckTrue(r_p5 >= 4.5, "PPM5 empirical L2 rate >= 4.5");

  /* Verify PPM5 preserves 5th-order on both faces across sub-cell phases. */
  for (double ph : {0.1, 0.25, 0.4, 0.5}) {
    double ep[2] = {};
    for (int k = 0; k < 2; ++k) {
      const int N = (k == 0) ? 64 : 128;
      const double dx = 1.0 / static_cast<double>(N);
      std::vector<double> q(static_cast<std::size_t>(N));
      for (int i = 0; i < N; ++i) {
        q[static_cast<std::size_t>(i)] = 2.0 + CellAvgCos((static_cast<double>(i) + ph) * dx, dx);
      }
      auto at = [&](int i) { return q[static_cast<std::size_t>(((i % N) + N) % N)]; };
      double sl = 0.0, sr = 0.0;
      for (int i = 0; i < N; ++i) {
        double pl = 0.0, mr = 0.0;
        ppm5_cell(at(i - 2), at(i - 1), at(i), at(i + 1), at(i + 2), 0.0, pl, mr);
        const double ex_l = 2.0 + std::cos(kTwoPi * (static_cast<double>(i) + ph) * dx);
        const double ex_r = 2.0 + std::cos(kTwoPi * (static_cast<double>(i + 1) + ph) * dx);
        sl += (mr - ex_l) * (mr - ex_l);
        sr += (pl - ex_r) * (pl - ex_r);
      }
      ep[k] =
          std::max(std::sqrt(sl / static_cast<double>(N)), std::sqrt(sr / static_cast<double>(N)));
    }
    CheckTrue(std::log2(ep[0] / ep[1]) >= 4.7, "PPM5 both faces >= 4.7 across phase");
  }
}

void TestMonotonicityAndFP32() {
  using namespace enzo::rk::hp;
  const double q[8] = {1.0, 1.0, 1.0, 1.0, 0.125, 0.125, 0.125, 0.125};
  for (int i = 2; i < 6; ++i) {
    double pl = 0.0, mr = 0.0;
    plm_cell(q[i - 1], q[i], q[i + 1], 1.5, pl, mr);
    CheckTrue(pl >= 0.1249 && pl <= 1.0001 && mr >= 0.1249 && mr <= 1.0001,
              "PLM bounded near step");
    ppm_cell(q[i - 2], q[i - 1], q[i], q[i + 1], q[i + 2], 0.0, 0.0, pl, mr);
    CheckTrue(pl >= 0.1249 && pl <= 1.0001 && mr >= 0.1249 && mr <= 1.0001,
              "PPM bounded near step");
    wenoz5_cell(q[i - 2], q[i - 1], q[i], q[i + 1], q[i + 2], pl, mr);
    CheckTrue(pl >= 0.1249 && pl <= 1.0001 && mr >= 0.1249 && mr <= 1.0001,
              "WENO5-Z bounded near step");
    ppm5_cell(q[i - 2], q[i - 1], q[i], q[i + 1], q[i + 2], 0.0, pl, mr);
    CheckTrue(pl >= 0.1249 && pl <= 1.0001 && mr >= 0.1249 && mr <= 1.0001,
              "PPM5 bounded near step");
  }
  /* Primitive monotonicity guards suppress high-Mach pre-shock spikes. */
  {
    const double hdq = plm_enforce_prim_monotonicity(16.0, 1.0, 0.98, -3.0);
    CheckTrue(1.0 + hdq >= 0.98 && 1.0 - hdq <= 1.02, "PLM prim monotonicity guard");
    double qp = -2.0, qm = 4.0;
    ppm_enforce_prim_monotonicity(16.0, 16.0, 1.0, 0.98, 0.96, qp, qm);
    CheckTrue(qp >= 0.98 && qp <= 1.0 && qm >= 1.0 && qm <= 16.0, "PPM prim monotonicity guard");
  }
  const double ramp[8] = {0.0, 0.0, 0.0, 0.01, 0.2, 1.0, 1.0, 1.0};
  for (int i = 2; i < 6; ++i) {
    double pl = 0.0, mr = 0.0;
    ppm5_cell(ramp[i - 2], ramp[i - 1], ramp[i], ramp[i + 1], ramp[i + 2], 0.0, pl, mr);
    CheckTrue(pl >= -1.0e-12 && pl <= 1.0 + 1.0e-12 && mr >= -1.0e-12 && mr <= 1.0 + 1.0e-12,
              "PPM5 bounded on steep ramp");
  }
  /* Strictly positive convex trough stencil must never emit negative face values. */
  {
    double pl = 0.0, mr = 0.0;
    ppm5_cell(1.0, 0.2, 0.02, 0.001, 0.25, 0.0, pl, mr);
    CheckTrue(pl > 0.0 && mr > 0.0, "PPM5 positive on steep convex trough");
    /* CW84 flattening drops to cell average when flat_f == 1. */
    ppm5_cell(1.0, 0.2, 0.02, 0.001, 0.25, 1.0, pl, mr);
    CheckNear(pl, 0.02, 1.0e-14, "PPM5 flat_f=1 right face");
    CheckNear(mr, 0.02, 1.0e-14, "PPM5 flat_f=1 left face");
    const double chi_shock = cw84_flattening_factor(1.0, 1.0, 0.1, 0.1, 1.0, -1.0);
    CheckTrue(chi_shock > 0.9 && chi_shock <= 1.0, "CW84 detects strong compressive shock");
    const double chi_raref = cw84_flattening_factor(1.0, 1.0, 0.1, 0.1, -1.0, 1.0);
    CheckNear(chi_raref, 0.0, 1.0e-14, "CW84 zero in rarefaction");
  }
  /* Low-speed & FP32 MHD eigen decomposition safety. */
  {
    const auto ef = make_mhd_eigen7(1.0f, 1.0f, 0.8f, 0.3f, -0.2f, 5.0f / 3.0f);
    CheckTrue(std::isfinite(ef.af) && std::isfinite(ef.as) && ef.cf >= ef.cs,
              "MHD eigen7 FP32 finite");
    const auto elow = make_mhd_eigen7(1.0, 1.0e-14, 1.0e-7, 0.0, 0.0, 5.0 / 3.0);
    CheckTrue(std::isfinite(elow.cf) && elow.cf > 0.0, "MHD eigen7 low-speed finite");
    const auto eumb = make_mhd_eigen7(1.0f, 0.6f, 1.0f, 1.0e-5f, 0.0f, 5.0f / 3.0f);
    CheckTrue(std::isfinite(eumb.af) && std::isfinite(eumb.as),
              "MHD eigen7 FP32 near-umbilic finite");
  }
  /* FP32 smoothness safety */
  float plf = 0.0f, mrf = 0.0f;
  wenoz5_cell(1.0f, 1.0f, 1.0f, 1.0f, 1.0f, plf, mrf);
  CheckTrue(std::isfinite(plf) && std::fabs(plf - 1.0f) < 1.0e-6f, "WENO5-Z FP32 constant state");
  ppm5_cell(1.0f, 1.0f, 1.0f, 1.0f, 1.0f, 0.0f, plf, mrf);
  CheckTrue(std::isfinite(plf) && std::fabs(plf - 1.0f) < 1.0e-6f, "PPM5 FP32 constant state");
}

void TestCharacteristicRoundTrips() {
  using namespace enzo::rk::hp;

  /* 5-wave HD */
  const double dWhd[5] = {0.13, -0.42, 0.27, -0.19, 0.85};
  double whd[5] = {}, outhd[5] = {};
  hd_prim_to_char5(dWhd, 1.7, 1.25, whd);
  hd_char5_to_prim(whd, 1.7, 1.25, outhd);
  for (int i = 0; i < 5; ++i) {
    CheckNear(outhd[i], dWhd[i], 1.0e-13, "HD 5-wave R*L = I");
  }

  /* 7-wave MHD: oblique, B_perp = 0, B = 0, and cf = cs triple umbilic */
  const double dWmhd[7] = {0.11, -0.33, 0.21, -0.17, 0.54, 0.09, -0.15};
  const double gamma = 5.0 / 3.0;
  const struct {
    const char *name;
    double rho, p, bx, by, bz;
  } cases[] = {
      {"oblique", 1.3, 0.9, 0.7, 0.4, -0.3},
      {"B_perp=0", 1.2, 0.8, 0.9, 0.0, 0.0},
      {"B=0", 1.0, 1.0, 0.0, 0.0, 0.0},
      {"triple_umbilic", 1.0, 3.0 / 5.0, 1.0, 0.0, 0.0},
  };
  for (const auto &c : cases) {
    const auto eig = make_mhd_eigen7(c.rho, c.p, c.bx, c.by, c.bz, gamma);
    double w[7] = {}, out[7] = {};
    mhd_prim_to_char7(dWmhd, eig, w);
    mhd_char7_to_prim(w, eig, out);
    for (int i = 0; i < 7; ++i) {
      CheckNear(out[i], dWmhd[i], 1.0e-12, c.name);
    }
  }

  /* 2-wave Dedner GLM */
  double wm = 0.0, wp = 0.0, obn = 0.0, ophi = 0.0;
  glm_prim_to_char2(0.31, -0.77, 2.5, wm, wp);
  glm_char2_to_prim(wm, wp, 2.5, obn, ophi);
  CheckNear(obn, 0.31, 1.0e-14, "GLM Bn R*L = I");
  CheckNear(ophi, -0.77, 1.0e-14, "GLM Phi R*L = I");
}

}  // namespace

int main() {
  TestConvergenceOrders();
  TestMonotonicityAndFP32();
  TestCharacteristicRoundTrips();
  if (g_failures != 0) {
    std::fprintf(stderr, "test_hp_reconstruction FAILED (%d failures)\n", g_failures);
    return EXIT_FAILURE;
  }
  std::printf("test_hp_reconstruction PASSED\n");
  return EXIT_SUCCESS;
}
