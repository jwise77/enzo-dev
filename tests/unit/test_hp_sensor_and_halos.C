/***********************************************************************
/
/  UNIT TEST: PR 6C 3-REGIME hp SENSOR, VALIDATION, & COST MODEL
/
/  Verifies:
/    - 3-regime hysteretic classify_hp_order (shock -> p=1, smooth
/      feature-rich -> p=4, quiescent void -> p=1, hysteresis holds)
/    - UseHPRefinement = 1 validation and ghost-zone auto-promotion to 4
/    - Chemistry-aware hydro cost model weights (pure hydro vs chemistry)
/    - Bottom-up EffectiveGhostZones parent-stencil safety
/
************************************************************************/

#include <cmath>
#include <cstdio>
#include <cstdlib>

#include "HPRefinementParameters.h"
#include "macros_and_parameters.h"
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

void TestThreeRegimeClassifier() {
  using namespace enzo::hp;
  HPRefinementParams hp;
  SetDefaultHPParams(hp);
  hp.enabled = 1;

  /* Shock regime: drops p=4 -> p=1 regardless of truncation error. */
  CheckTrue(classify_hp_order(Real(0.75), Real(0.5), kOrderHigh, hp) == kOrderPLM,
            "Shock regime drops to PLM");
  /* Smooth feature-rich: promotes p=1 -> p=4. */
  CheckTrue(classify_hp_order(Real(0.05), Real(0.02), kOrderPLM, hp) == kOrderHigh,
            "Smooth feature-rich promotes to max_order");
  /* Smooth quiescent void: demotes p=4 -> p=1. */
  CheckTrue(classify_hp_order(Real(0.02), Real(1.0e-5), kOrderHigh, hp) == kOrderPLM,
            "Smooth quiescent void demotes to min_order");
  /* Hysteresis band holds previous order. */
  CheckTrue(classify_hp_order(Real(0.30), Real(0.02), kOrderHigh, hp) == kOrderHigh,
            "Smoothness hysteresis holds p=4");
  CheckTrue(classify_hp_order(Real(0.30), Real(0.02), kOrderPLM, hp) == kOrderPLM,
            "Smoothness hysteresis holds p=1");
  CheckTrue(classify_hp_order(Real(0.05), Real(5.0e-4), kOrderMid, hp) == kOrderMid,
            "Truncation hysteresis holds p=2");
  CheckTrue(classify_hp_order(Real(0.30), Real(0.02), -1, hp) == kOrderPLM,
            "Unset prev_order defaults to min_order");
}

void TestValidationAndGhostPromotion() {
  using namespace enzo::hp;
  HPRefinementParams hp;
  SetDefaultHPParams(hp);
  hp.enabled = 1;
  hp.use_fofc = 1;
  hp.max_order = kOrderHigh;
  int nghost = 3;
  ValidateAndNormalizeHPParams(hp, nghost, HD_RK, WENO5);
  CheckTrue(nghost == 4, "UseHPRefinement=1 + p=4 + FOFC promotes NumberOfGhostZones to 4");

  HPRefinementParams hp_no_extra;
  SetDefaultHPParams(hp_no_extra);
  hp_no_extra.enabled = 1;
  hp_no_extra.use_fofc = 0;
  hp_no_extra.use_transverse_laplacian = 0;
  hp_no_extra.high_scheme = WENO5;
  int ng2 = 3;
  ValidateAndNormalizeHPParams(hp_no_extra, ng2, MHD_RK, PLM);
  CheckTrue(ng2 == 3, "1D WENO5 without FOFC/transverse keeps NumberOfGhostZones == 3");
}

void TestCostModel() {
  using namespace enzo::hp;
  HPRefinementParams hp;
  SetDefaultHPParams(hp);
  hp.enabled = 1;
  constexpr double kTol = (sizeof(Real) == 4) ? 1.0e-6 : 1.0e-12;

  CheckNear(static_cast<double>(compute_hp_hydro_order_cost(kOrderPC, hp, 2)), 0.70, kTol,
            "p=0 RK2 cost");
  CheckNear(static_cast<double>(compute_hp_hydro_order_cost(kOrderPLM, hp, 2)), 1.00, kTol,
            "p=1 RK2 cost");
  CheckNear(static_cast<double>(compute_hp_hydro_order_cost(kOrderMid, hp, 2)), 1.45, kTol,
            "p=2 RK2 cost");
  CheckNear(static_cast<double>(compute_hp_hydro_order_cost(kOrderHigh, hp, 2)), 2.40, kTol,
            "p=4 1D RK2 cost");
  hp.use_transverse_laplacian = 1;
  CheckNear(static_cast<double>(compute_hp_hydro_order_cost(kOrderHigh, hp, 2)), 3.10, kTol,
            "p=4 trans RK2 cost");
  CheckNear(static_cast<double>(compute_hp_hydro_order_cost(kOrderHigh, hp, 3)), 4.65, kTol,
            "p=4 trans SSPRK3 cost");

  hp.use_transverse_laplacian = 0;
  CheckNear(static_cast<double>(compute_hp_grid_work_factor(kOrderHigh, hp, 2, 0, 0)), 2.40, kTol,
            "Pure hydro blended work factor == 2.40");
  CheckNear(static_cast<double>(compute_hp_grid_work_factor(kOrderHigh, hp, 2, 1, 0)),
            1.0 + 0.35 * (2.40 - 1.0), kTol, "Chemistry blended work factor == 1.49");
  CheckTrue(compute_effective_ghosts(4, 2, 4, 2, 2) == 4, "EffectiveGhostZones G=4 r=2 s=2 -> 4");
  CheckTrue(compute_effective_ghosts(4, 2, 4, 4, 2) == 3, "EffectiveGhostZones G=4 r=4 s=2 -> 3");
  CheckTrue(required_active_ghosts(kOrderPC, hp) == 2,
            "Adaptive hp keeps >= 2 ghosts for sensor i+-2");
}

void TestExtremumPreservingSensor() {
  using namespace enzo::hp;
  /* Exact quadratic peak: curvature is constant-sign & uniform -> indicator == 0. */
  const Real q_quad =
      lohner_indicator_5pt(Real(6.0), Real(9.0), Real(10.0), Real(9.0), Real(6.0), Real(1.0e-20));
  CheckTrue(q_quad < Real(1.0e-12), "Smooth quadratic peak gives zero Lohner-5pt");

  /* Resolved smooth cosmological wave crest (lambda = 12 dx, A = 0.5): must stay < 0.18. */
  constexpr double kPi = 3.14159265358979323846;
  auto wave = [&](int m) { return Real(1.0 + 0.5 * std::cos(2.0 * kPi * m / 12.0)); };
  const Real q_crest =
      lohner_indicator_5pt(wave(-2), wave(-1), wave(0), wave(1), wave(2), Real(1.0e-20));
  CheckTrue(q_crest < Real(0.18), "Smooth cosmological cosine crest stays below smooth_threshold");

  /* Step shock & 2:1 contact discontinuity & 1-cell spike: must exceed shock_threshold (0.45). */
  const Real q_step =
      lohner_indicator_5pt(Real(1.0), Real(1.0), Real(1.0), Real(6.0), Real(6.0), Real(1.0e-20));
  CheckTrue(q_step > Real(0.45), "Step shock exceeds shock_threshold");
  const Real q_contact =
      lohner_indicator_5pt(Real(1.0), Real(1.0), Real(1.0), Real(2.0), Real(2.0), Real(1.0e-20));
  CheckTrue(q_contact > Real(0.45), "2:1 contact discontinuity exceeds shock_threshold");
  const Real q_spike =
      lohner_indicator_5pt(Real(1.0), Real(1.0), Real(6.0), Real(1.0), Real(1.0), Real(1.0e-20));
  CheckTrue(q_spike > Real(0.45), "1-cell spike exceeds shock_threshold");

  /* Patch shock indicator ignores gentle adiabatic compression (dp/p=0.5) & flags strong shock. */
  const Real s_weak =
      patch_shock_indicator(Real(1.0), Real(1.0), Real(1.5), Real(1.5), Real(1.0), Real(0.5));
  CheckTrue(s_weak == Real(0.0), "Gentle adiabatic compression (dp/p=0.5) does not trip shock");
  const Real s_strong =
      patch_shock_indicator(Real(1.0), Real(1.0), Real(4.0), Real(4.0), Real(2.0), Real(0.0));
  CheckTrue(s_strong > Real(0.45), "Strong compressive shock (dp/p=3.0) trips shock indicator");
}

}  // namespace

int main() {
  TestThreeRegimeClassifier();
  TestValidationAndGhostPromotion();
  TestCostModel();
  TestExtremumPreservingSensor();
  if (g_failures != 0) {
    std::fprintf(stderr, "test_hp_sensor_and_halos FAILED (%d failures)\n", g_failures);
    return EXIT_FAILURE;
  }
  std::printf("test_hp_sensor_and_halos PASSED\n");
  return EXIT_SUCCESS;
}
