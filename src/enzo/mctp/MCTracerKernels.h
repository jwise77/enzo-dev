/***********************************************************************
/
/  SINGLE-SOURCE CPU/GPU MONTE CARLO TRACER ADVECTION KERNELS
/
/  PURPOSE:
/    Pure-value, target-offloadable 6-face categorical probabilistic
/    tracer jump kernel implementing Genel et al. (2013, arXiv:1305.2195)
/    with zero directional or left/right ordering bias and deterministic
/    counter-based PRNG draws.
/
************************************************************************/

#ifndef ENZO_MCTP_MC_TRACER_KERNELS_H_
#define ENZO_MCTP_MC_TRACER_KERNELS_H_

#include <cstddef>
#include <cstdint>

#include "EnzoTarget.h"
#include "EnzoTypes.h"
#include "mctp/MonteCarloTracerTypes.h"

namespace enzo::mctp {

ENZO_BEGIN_DECLARE_TARGET

struct MCAdvectGridGeomPOD {
  int rank;
  int dims[3];
  int start[3];
  int end[3];
  int total_size;
};

struct MCAdvectJumpResult {
  std::int32_t new_cell;
  std::uint8_t moved;
};

// Evaluates the 6-face outgoing mass-flux categorical transfer for a single gas tracer
// initially in active cell `c`.
// `cf_face_mask[c]` bit (2*d + side) == 1 marks a coarse-fine face touching level + 1,
// which is skipped during the coarse-coarse pass and handled during fine subcycles.
inline MCAdvectJumpResult mctp_advect_cell_jump(const MCAdvectGridGeomPOD &gm, int c, PINT uid,
                                                std::uint64_t seed, int cycle, int level,
                                                const Real *old_dens, const Real *mf_x,
                                                const Real *mf_y, const Real *mf_z,
                                                const std::uint8_t *cf_face_mask) noexcept {
  MCAdvectJumpResult out{c, 0u};
  if (c < 0 || c >= gm.total_size || old_dens == nullptr) {
    return out;
  }
  const Real rho0 = old_dens[c];
  if (!(rho0 > static_cast<Real>(0))) {
    return out;
  }

  const std::uint8_t cf_bits = (cf_face_mask != nullptr) ? cf_face_mask[c] : 0u;
  const int s_x = 1;
  const int s_y = gm.dims[0];
  const int s_z = gm.dims[0] * gm.dims[1];
  const int strides[3] = {s_x, s_y, s_z};
  const Real *mfs[3] = {mf_x, mf_y, mf_z};

  Real out_drho[6] = {Real(0), Real(0), Real(0), Real(0), Real(0), Real(0)};
  int dst_cells[6] = {c, c, c, c, c, c};
  Real sum_out = static_cast<Real>(0);

  for (int d = 0; d < gm.rank && d < 3; ++d) {
    if (gm.end[d] <= gm.start[d] || mfs[d] == nullptr) {
      continue;
    }
    const int st = strides[d];
    const int f_lo = 2 * d;
    const int f_hi = 2 * d + 1;

    // Left face of cell c (at index c): outgoing in -d direction when df < 0.
    if ((cf_bits & static_cast<std::uint8_t>(1u << f_lo)) == 0u) {
      const Real df_l = mfs[d][c];
      if (df_l < static_cast<Real>(0)) {
        out_drho[f_lo] = -df_l;
        dst_cells[f_lo] = c - st;
        sum_out += out_drho[f_lo];
      }
    }
    // Right face of cell c (at index c + st): outgoing in +d direction when df > 0.
    if ((cf_bits & static_cast<std::uint8_t>(1u << f_hi)) == 0u) {
      const Real df_r = mfs[d][c + st];
      if (df_r > static_cast<Real>(0)) {
        out_drho[f_hi] = df_r;
        dst_cells[f_hi] = c + st;
        sum_out += out_drho[f_hi];
      }
    }
  }

  if (!(sum_out > static_cast<Real>(0))) {
    return out;
  }

  const Real denom = (sum_out > rho0) ? sum_out : rho0;
  const Real u = mctp_uniform01(seed, uid, cycle, level, kMCStreamAdvect);
  const Real thresh = u * denom;
  if (thresh >= sum_out) {
    return out;
  }

  Real accum = static_cast<Real>(0);
  int picked_face = -1;
  for (int f = 0; f < 6; ++f) {
    if (out_drho[f] > static_cast<Real>(0)) {
      accum += out_drho[f];
      picked_face = f;
      if (thresh < accum) {
        out.new_cell = dst_cells[f];
        out.moved = 1u;
        return out;
      }
    }
  }
  if (picked_face >= 0) {
    out.new_cell = dst_cells[picked_face];
    out.moved = 1u;
  }
  return out;
}

ENZO_END_DECLARE_TARGET

}  // namespace enzo::mctp

#endif  // ENZO_MCTP_MC_TRACER_KERNELS_H_
