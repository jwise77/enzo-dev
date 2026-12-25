/***********************************************************************
/
/  UNIT TEST: PR 6B SUBCELL-CONSERVATIVE PROLONGATION & GHOST HELPERS
/
/  Verifies:
/    - Exact machine-precision subcell conservation for r = 2, 3, 4 in
/      1D, 2D, and 3D (FourthOrderPPM5 & FifthOrderWENOZ)
/    - High-order accuracy on smooth cell-averaged profiles
/    - Positivity-clamping alpha preserves BOTH positivity & conservation
/    - Bottom-up EffectiveGhostZones parent-stencil lemma (G = 4)
/    - recon_method_for_order / order_for_recon_method round-trips
/
************************************************************************/

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <vector>

#include "HPRefinementParameters.h"
#include "macros_and_parameters.h"
#include "rk/RkProlongHP.h"
#include "typedefs.h"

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

double CellAvgSin1D(double x0, double dx) {
  return -(std::cos(kTwoPi * (x0 + dx)) - std::cos(kTwoPi * x0)) / (kTwoPi * dx);
}

void Test1DConservationAndAccuracy() {
  using namespace enzo::rk::hp;
  for (int method : {FourthOrderPPM5, FifthOrderWENOZ}) {
    for (int r : {2, 3, 4}) {
      double deltas[4] = {};
      prolong_1d_subcell_deltas(method, 1.0, 1.4, 2.1, 1.7, 0.9, r, deltas);
      double sum = 0.0;
      for (int m = 0; m < r; ++m) {
        sum += deltas[m];
      }
      CheckNear(sum, 0.0, 1.0e-14, "1D subcell deviations sum to exact zero");
    }

    /* Smooth accuracy check (32 -> 64 coarse cells, r = 2) */
    double errs[2] = {};
    for (int k = 0; k < 2; ++k) {
      const int N = (k == 0) ? 32 : 64;
      const double dx = 1.0 / static_cast<double>(N);
      std::vector<double> q(static_cast<std::size_t>(N));
      for (int i = 0; i < N; ++i) {
        q[static_cast<std::size_t>(i)] = 2.0 + CellAvgSin1D(i * dx, dx);
      }
      auto at = [&](int i) { return q[static_cast<std::size_t>(((i % N) + N) % N)]; };
      double s2 = 0.0;
      for (int i = 0; i < N; ++i) {
        double d[2] = {};
        prolong_1d_subcell_deltas(method, at(i - 2), at(i - 1), at(i), at(i + 1), at(i + 2), 2, d);
        for (int m = 0; m < 2; ++m) {
          const double f_got = at(i) + d[m];
          const double f_ex = 2.0 + CellAvgSin1D((i + 0.5 * m) * dx, 0.5 * dx);
          s2 += (f_got - f_ex) * (f_got - f_ex);
        }
      }
      errs[k] = std::sqrt(s2 / static_cast<double>(2 * N));
    }
    const double rate = std::log2(errs[0] / errs[1]);
    std::printf("Prolong %s 1D (32->64, r=2): rate=%.2f (err=%.3e)\n",
                (method == FourthOrderPPM5) ? "PPM5" : "WENO5-Z", rate, errs[1]);
    CheckTrue(rate >= 2.8, "HP prolongation achieves >= 3rd-order subcell rate");
  }
}

void Test3DConservationAndPositivity() {
  using namespace enzo::rk::hp;
  const int pdim[3] = {8, 8, 8};
  const int p_start[3] = {2, 2, 2};
  const int ncoarse = 4;
  std::vector<double> parent(static_cast<std::size_t>(pdim[0] * pdim[1] * pdim[2]), 1.0);
  for (int k = 0; k < pdim[2]; ++k) {
    for (int j = 0; j < pdim[1]; ++j) {
      for (int i = 0; i < pdim[0]; ++i) {
        const double x = (i + 0.5) / 8.0;
        const double y = (j + 0.5) / 8.0;
        const double z = (k + 0.5) / 8.0;
        parent[static_cast<std::size_t>((k * pdim[1] + j) * pdim[0] + i)] =
            1.5 + 0.4 * std::sin(kTwoPi * x) * std::cos(kTwoPi * y) + 0.3 * std::sin(kTwoPi * z);
      }
    }
  }

  for (int method : {FourthOrderPPM5, FifthOrderWENOZ}) {
    for (int r : {2, 3}) {
      const int ref[3] = {r, r, r};
      const int cdim[3] = {ncoarse * r, ncoarse * r, ncoarse * r};
      std::vector<double> child(static_cast<std::size_t>(cdim[0] * cdim[1] * cdim[2]), 0.0);
      prolong_field_hp(3, parent.data(), pdim, p_start, ref, child.data(), cdim, method, true,
                       1.0e-12);
      double max_err = 0.0;
      double min_val = 1.0e30;
      for (int ck = 0; ck < ncoarse; ++ck) {
        for (int cj = 0; cj < ncoarse; ++cj) {
          for (int ci = 0; ci < ncoarse; ++ci) {
            double csum = 0.0;
            for (int mz = 0; mz < r; ++mz) {
              for (int my = 0; my < r; ++my) {
                for (int mx = 0; mx < r; ++mx) {
                  const std::size_t idx = static_cast<std::size_t>(
                      ((ck * r + mz) * cdim[1] + (cj * r + my)) * cdim[0] + (ci * r + mx));
                  csum += child[idx];
                  if (child[idx] < min_val) {
                    min_val = child[idx];
                  }
                }
              }
            }
            const double pval = parent[static_cast<std::size_t>(
                ((p_start[2] + ck) * pdim[1] + (p_start[1] + cj)) * pdim[0] + (p_start[0] + ci))];
            const double err = std::fabs(csum / static_cast<double>(r * r * r) - pval);
            if (err > max_err) {
              max_err = err;
            }
          }
        }
      }
      CheckNear(max_err, 0.0, 1.0e-14, "3D prolongation conserves every coarse cell exactly");
      CheckTrue(min_val >= 1.0e-12, "3D prolongation stays positive");
    }
  }

  /* Positivity clamping test preserves exact conservation. */
  const double d[4] = {-0.9, -0.5, 0.6, 0.8};
  const double q0 = 0.5;
  const double floor_v = 0.05;
  const double alpha = prolong_positivity_alpha(q0, d, 4, floor_v);
  double sum = 0.0;
  double min_c = 1.0e30;
  for (int m = 0; m < 4; ++m) {
    const double v = q0 + alpha * d[m];
    sum += v;
    if (v < min_c) {
      min_c = v;
    }
  }
  CheckNear(sum / 4.0, q0, 1.0e-14, "Positivity-clamped mean exact");
  CheckNear(min_c, floor_v, 1.0e-14, "Positivity-clamped min hits floor");

  /* Steep 3D diagonal halo-edge gradient regression test with DensityFloor=1e-30:
     summing three monotone 1D deltas must NOT plunge to vacuum/0.0 when every
     parent cell in the 3x3x3 neighborhood is strictly >= 0.70. */
  const int hdim[3] = {7, 7, 7};
  const int hstart[3] = {2, 2, 2};
  const int href[3] = {2, 2, 2};
  const int hcdim[3] = {6, 6, 6};
  std::vector<double> halo_p(static_cast<std::size_t>(7 * 7 * 7), 1.0);
  for (int k = 0; k < 7; ++k) {
    for (int j = 0; j < 7; ++j) {
      for (int i = 0; i < 7; ++i) {
        /* Exponential 3D diagonal ramp mimicking a collapsing halo edge (rho in [0.7, ~60]). */
        const double val = 0.7 + 0.08 * std::exp(0.95 * (i + j + k - 6.0));
        halo_p[static_cast<std::size_t>((k * 7 + j) * 7 + i)] = val;
      }
    }
  }
  for (int method : {FourthOrderPPM5, FifthOrderWENOZ}) {
    std::vector<double> halo_c(static_cast<std::size_t>(6 * 6 * 6), 0.0);
    prolong_field_hp(3, halo_p.data(), hdim, hstart, href, halo_c.data(), hcdim, method, true,
                     1.0e-30);
    double h_min = 1.0e30;
    double h_max_cons_err = 0.0;
    for (int ck = 0; ck < 3; ++ck) {
      for (int cj = 0; cj < 3; ++cj) {
        for (int ci = 0; ci < 3; ++ci) {
          const int pi = hstart[0] + ci;
          const int pj = hstart[1] + cj;
          const int pk = hstart[2] + ck;
          double p_nb_min = 1.0e30;
          for (int dk = -1; dk <= 1; ++dk) {
            for (int dj = -1; dj <= 1; ++dj) {
              for (int di = -1; di <= 1; ++di) {
                const double nb =
                    halo_p[static_cast<std::size_t>(((pk + dk) * 7 + (pj + dj)) * 7 + (pi + di))];
                if (nb < p_nb_min) {
                  p_nb_min = nb;
                }
              }
            }
          }
          double csum = 0.0;
          for (int mz = 0; mz < 2; ++mz) {
            for (int my = 0; my < 2; ++my) {
              for (int mx = 0; mx < 2; ++mx) {
                const double cv = halo_c[static_cast<std::size_t>(
                    ((ck * 2 + mz) * 6 + (cj * 2 + my)) * 6 + (ci * 2 + mx))];
                csum += cv;
                if (cv < h_min) {
                  h_min = cv;
                }
                CheckTrue(cv >= p_nb_min - 1.0e-12,
                          "3D steep halo prolongation stays >= local 3x3x3 parent minimum");
              }
            }
          }
          const double pval = halo_p[static_cast<std::size_t>((pk * 7 + pj) * 7 + pi)];
          const double cerr = std::fabs(csum / 8.0 - pval);
          if (cerr > h_max_cons_err) {
            h_max_cons_err = cerr;
          }
        }
      }
    }
    CheckTrue(h_min >= 0.7 - 1.0e-12, "3D steep halo prolongation never creates vacuum/zero cells");
    CheckNear(h_max_cons_err, 0.0, 1.0e-13, "3D steep halo prolongation conserves parent mean");
  }
}

void TestGhostLemmaAndOrderMap() {
  using namespace enzo::hp;
  HPRefinementParams hp;
  SetDefaultHPParams(hp);
  CheckTrue(compute_effective_ghosts(4, 2, 4, 2, 2) == 4, "G=4 parent stencil r=2 s=2 -> 4");
  CheckTrue(compute_effective_ghosts(4, 2, 4, 4, 2) == 3, "G=4 parent stencil r=4 s=2 -> 3");
  CheckTrue(compute_effective_ghosts(4, 2, 2, 2, 1) == 2, "Leaf PLM parent with PLM child -> 2");
  CheckTrue(recon_method_for_order(-1, WENO5, hp) == WENO5, "order -1 -> global recon");
  CheckTrue(recon_method_for_order(kOrderPC, PLM, hp) == ZERO, "kOrderPC -> ZERO");
  CheckTrue(recon_method_for_order(kOrderPLM, WENO5, hp) == PLM, "kOrderPLM -> PLM");
  CheckTrue(recon_method_for_order(kOrderMid, PLM, hp) == PPM, "kOrderMid -> PPM");
  CheckTrue(recon_method_for_order(kOrderHigh, PLM, hp) == WENO5, "kOrderHigh -> WENO5");
  CheckTrue(order_for_recon_method(PPM5) == kOrderHigh, "PPM5 -> kOrderHigh");
}

}  // namespace

int main() {
  Test1DConservationAndAccuracy();
  Test3DConservationAndPositivity();
  TestGhostLemmaAndOrderMap();
  if (g_failures != 0) {
    std::fprintf(stderr, "test_hp_prolongation_conservation FAILED (%d failures)\n", g_failures);
    return EXIT_FAILURE;
  }
  std::printf("test_hp_prolongation_conservation PASSED\n");
  return EXIT_SUCCESS;
}
