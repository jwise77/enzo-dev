#ifndef ENZO_RIEMANN_2D_PARAMETERS_H_
#define ENZO_RIEMANN_2D_PARAMETERS_H_

#include "macros_and_parameters.h"

namespace enzo {
namespace init {

// Configuration for the 2D Four-Quadrant Riemann Problem (ProblemType = 15).
//
// Defaults match the four-rarefaction (R-R-R-R) problem described as Case 1
// in Liska & Wendroff (2003, SIAM J. Sci. Comput. 25, 995) and Configuration 2
// in Lax & Liu (1998, SIAM J. Sci. Comput. 19, 319) with Gamma = 1.4 on [0, 1]^2
// evolved to StopTime = 0.2:
//   index 0 (Q1, x >= cx, y >= cy): (rho, vx, vy, P) = (1.0,    0.0,     0.0,     1.0)
//   index 1 (Q2, x <  cx, y >= cy): (rho, vx, vy, P) = (0.5197, -0.7259, 0.0,     0.4)
//   index 2 (Q3, x <  cx, y <  cy): (rho, vx, vy, P) = (1.0,    -0.7259, -0.7259, 1.0)
//   index 3 (Q4, x >= cx, y <  cy): (rho, vx, vy, P) = (0.5197, 0.0,     -0.7259, 0.4)
struct Riemann2DParameters {
  FLOAT center[2] = {FLOAT(0.5), FLOAT(0.5)};
  Real density[4] = {Real(1.0), Real(0.5197), Real(1.0), Real(0.5197)};
  Real pressure[4] = {Real(1.0), Real(0.4), Real(1.0), Real(0.4)};
  Real vel_x[4] = {Real(0.0), Real(-0.7259), Real(-0.7259), Real(0.0)};
  Real vel_y[4] = {Real(0.0), Real(0.0), Real(-0.7259), Real(-0.7259)};
  int refine_at_start = FALSE;

  constexpr int select_quadrant(FLOAT x, FLOAT y) const noexcept {
    const bool right = (x >= center[0]);
    const bool upper = (y >= center[1]);
    return upper ? (right ? 0 : 1) : (right ? 3 : 2);
  }

  // Validates 2D four-quadrant Riemann setup (ProblemType = 15) before grid init.
  // Checks top_grid_rank in {2, 3}, adiabatic gamma > 1, strict interior placement
  // of center within [dom_left, dom_right] (code length units), and positive density
  // and pressure across all 4 quadrants. Sets err_out to a static message or nullptr.
  bool validate(int top_grid_rank, Real gamma, const FLOAT dom_left[], const FLOAT dom_right[],
                const char *&err_out) const noexcept {
    if (top_grid_rank < 2 || top_grid_rank > 3) {
      err_out = "TopGridRank must be 2 or 3 for Riemann2D (ProblemType = 15)";
      return false;
    }
    if (!(gamma > Real(1.0))) {
      err_out = "Gamma must be > 1.0 for Riemann2D adiabatic initialization";
      return false;
    }
    if (!(center[0] > dom_left[0] && center[0] < dom_right[0] && center[1] > dom_left[1] &&
          center[1] < dom_right[1])) {
      err_out = "Riemann2DCenter must lie strictly inside DomainLeftEdge..DomainRightEdge";
      return false;
    }
    for (int q = 0; q < 4; ++q) {
      if (!(density[q] > Real(0.0)) || !(pressure[q] > Real(0.0))) {
        err_out =
            "Riemann2DDensity and Riemann2DPressure must be strictly positive in all 4 quadrants";
        return false;
      }
    }
    err_out = nullptr;
    return true;
  }
};

}  // namespace init
}  // namespace enzo

#endif  // ENZO_RIEMANN_2D_PARAMETERS_H_
