/*=======================================================================
  //////////////////////////  ZEUS_UTILITIES  \\\\\\\\\\\\\\\\\\\\\\\\
  ======================================================================= */

#include <cmath>
#include <cstddef>
#include <cstdio>

#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "fortran.def"
#include "EnzoScratchPool.h"

namespace {

// Compute 2nd-order Van Leer monotonic MUSCL reconstruction of zone-centered scalar
// `q` onto cell interfaces `qstar` along a 1D pencil (`base`, `stride`, `line_len`)
// over active bounds `[s_start, s_end]`. Uses harmonic-mean slope limiting (`dq2`)
// and upwind biasing by face velocity `vel` with cell widths `ds` and timestep `dt`
// (code units); allocates slope scratch inside `enzo::ScratchScope`.
inline int VanLeerZoneCentered(const Real *q, int base, int stride, int line_len, int s_start,
                               int s_end, const Real ds[], Real dt, const Real vel[],
                               Real qstar[]) {
  enzo::ScratchScope scratch;
  const std::size_t len = static_cast<std::size_t>(line_len);
  Real *dq1 = scratch.alloc<Real>(len);
  Real *dq2 = scratch.alloc<Real>(len);

  for (int s = s_start - 2; s <= s_end; ++s) {
    dq1[s] = (q[base + (s + 1) * stride] - q[base + s * stride]) * dt / ds[s];
  }

  for (int s = s_start - 1; s <= s_end; ++s) {
    if (dq1[s] * dq1[s - 1] > 0.0) {
      dq2[s] = 2.0 * dq1[s] * dq1[s - 1] / (dq1[s - 1] + dq1[s]);
    } else {
      dq2[s] = 0.0;
    }
  }

  dq2[s_start - 2] = dq1[s_start - 2];
  dq2[s_end + 1] = dq1[s_end];

  for (int s = s_start - 1; s <= s_end + 1; ++s) {
    if (vel[s] > 0.0) {
      qstar[s] = q[base + (s - 1) * stride] + (ds[s - 1] / dt - vel[s]) * 0.5 * dq2[s - 1];
    } else {
      qstar[s] = q[base + s * stride] - (ds[s] / dt + vel[s]) * 0.5 * dq2[s];
    }
  }

  return SUCCESS;
}

// Compute 2nd-order Van Leer monotonic MUSCL reconstruction of staggered face-centered
// velocity `q` onto shifted momentum faces `qstar` along a 1D pencil (`base`, `stride`,
// `line_len`) over active bounds `[s_start, s_end]`. Uses harmonic-mean slope limiting
// (`dq2`) and upwind biasing by zone-averaged velocity `vel` with cell widths `ds` and
// timestep `dt` (code units); allocates slope scratch inside `enzo::ScratchScope`.
inline int VanLeerFaceCentered(const Real *q, int base, int stride, int line_len, int s_start,
                               int s_end, const Real ds[], Real dt, const Real vel[],
                               Real qstar[]) {
  enzo::ScratchScope scratch;
  const std::size_t len = static_cast<std::size_t>(line_len);
  Real *dq1 = scratch.alloc<Real>(len);
  Real *dq2 = scratch.alloc<Real>(len);

  for (int s = s_start - 1; s <= s_end + 1; ++s) {
    dq1[s] = (q[base + (s + 1) * stride] - q[base + s * stride]) * dt / ds[s];
  }

  for (int s = s_start - 1; s <= s_end; ++s) {
    if (dq1[s] * dq1[s + 1] > 0.0) {
      dq2[s] = 2.0 * dq1[s] * dq1[s + 1] / (dq1[s + 1] + dq1[s]);
    } else {
      dq2[s] = 0.0;
    }
  }

  dq2[s_start - 2] = dq1[s_start - 1];
  dq2[s_end + 1] = dq1[s_end + 1];

  for (int s = s_start - 1; s <= s_end + 1; ++s) {
    if (vel[s] > 0.0) {
      qstar[s] = q[base + s * stride] + (ds[s] / dt - vel[s]) * 0.5 * dq2[s - 1];
    } else {
      qstar[s] = q[base + (s + 1) * stride] - (ds[s + 1] / dt + vel[s]) * 0.5 * dq2[s];
    }
  }

  return SUCCESS;
}

}  // namespace

int vanlr1_zc(Real *q, int idim, int jdim, int /*kdim*/, int is, int ie, int j, int k, Real dx[],
              Real dt, Real u[], Real qstar[]) {
  return VanLeerZoneCentered(q, (k * jdim + j) * idim, 1, idim, is, ie, dx, dt, u, qstar);
}

int vanlr1_fc(Real *q, int idim, int jdim, int /*kdim*/, int is, int ie, int j, int k, Real dx[],
              Real dt, Real u[], Real qstar[]) {
  return VanLeerFaceCentered(q, (k * jdim + j) * idim, 1, idim, is, ie, dx, dt, u, qstar);
}

int vanlr2_zc(Real *q, int idim, int jdim, int /*kdim*/, int js, int je, int i, int k, Real dy[],
              Real dt, Real v[], Real qstar[]) {
  return VanLeerZoneCentered(q, k * jdim * idim + i, idim, jdim, js, je, dy, dt, v, qstar);
}

int vanlr2_fc(Real *q, int idim, int jdim, int /*kdim*/, int js, int je, int i, int k, Real dy[],
              Real dt, Real v[], Real qstar[]) {
  return VanLeerFaceCentered(q, k * jdim * idim + i, idim, jdim, js, je, dy, dt, v, qstar);
}

int vanlr3_zc(Real *q, int idim, int jdim, int kdim, int ks, int ke, int i, int j, Real dz[],
              Real dt, Real w[], Real qstar[]) {
  return VanLeerZoneCentered(q, j * idim + i, idim * jdim, kdim, ks, ke, dz, dt, w, qstar);
}

int vanlr3_fc(Real *q, int idim, int jdim, int kdim, int ks, int ke, int i, int j, Real dz[],
              Real dt, Real w[], Real qstar[]) {
  return VanLeerFaceCentered(q, j * idim + i, idim * jdim, kdim, ks, ke, dz, dt, w, qstar);
}
