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

inline Eint VanLeerZoneCentered(const Real *q, Eint base, Eint stride, Eint line_len, Eint s_start,
                                Eint s_end, const Real ds[], Real dt, const Real vel[],
                                Real qstar[]) {
  enzo::ScratchScope scratch;
  const std::size_t len = static_cast<std::size_t>(line_len);
  Real *dq1 = scratch.alloc<Real>(len);
  Real *dq2 = scratch.alloc<Real>(len);

  for (Eint s = s_start - 2; s <= s_end; ++s) {
    dq1[s] = (q[base + (s + 1) * stride] - q[base + s * stride]) * dt / ds[s];
  }

  for (Eint s = s_start - 1; s <= s_end; ++s) {
    if (dq1[s] * dq1[s - 1] > 0.0) {
      dq2[s] = 2.0 * dq1[s] * dq1[s - 1] / (dq1[s - 1] + dq1[s]);
    } else {
      dq2[s] = 0.0;
    }
  }

  dq2[s_start - 2] = dq1[s_start - 2];
  dq2[s_end + 1] = dq1[s_end];

  for (Eint s = s_start - 1; s <= s_end + 1; ++s) {
    if (vel[s] > 0.0) {
      qstar[s] = q[base + (s - 1) * stride] + (ds[s - 1] / dt - vel[s]) * 0.5 * dq2[s - 1];
    } else {
      qstar[s] = q[base + s * stride] - (ds[s] / dt + vel[s]) * 0.5 * dq2[s];
    }
  }

  return SUCCESS;
}

inline Eint VanLeerFaceCentered(const Real *q, Eint base, Eint stride, Eint line_len, Eint s_start,
                                Eint s_end, const Real ds[], Real dt, const Real vel[],
                                Real qstar[]) {
  enzo::ScratchScope scratch;
  const std::size_t len = static_cast<std::size_t>(line_len);
  Real *dq1 = scratch.alloc<Real>(len);
  Real *dq2 = scratch.alloc<Real>(len);

  for (Eint s = s_start - 1; s <= s_end + 1; ++s) {
    dq1[s] = (q[base + (s + 1) * stride] - q[base + s * stride]) * dt / ds[s];
  }

  for (Eint s = s_start - 1; s <= s_end; ++s) {
    if (dq1[s] * dq1[s + 1] > 0.0) {
      dq2[s] = 2.0 * dq1[s] * dq1[s + 1] / (dq1[s + 1] + dq1[s]);
    } else {
      dq2[s] = 0.0;
    }
  }

  dq2[s_start - 2] = dq1[s_start - 1];
  dq2[s_end + 1] = dq1[s_end + 1];

  for (Eint s = s_start - 1; s <= s_end + 1; ++s) {
    if (vel[s] > 0.0) {
      qstar[s] = q[base + s * stride] + (ds[s] / dt - vel[s]) * 0.5 * dq2[s - 1];
    } else {
      qstar[s] = q[base + (s + 1) * stride] - (ds[s + 1] / dt + vel[s]) * 0.5 * dq2[s];
    }
  }

  return SUCCESS;
}

}  // namespace

Eint vanlr1_zc(Real *q, Eint idim, Eint jdim, Eint /*kdim*/, Eint is, Eint ie, Eint j, Eint k,
               Real dx[], Real dt, Real u[], Real qstar[]) {
  return VanLeerZoneCentered(q, (k * jdim + j) * idim, 1, idim, is, ie, dx, dt, u, qstar);
}

Eint vanlr1_fc(Real *q, Eint idim, Eint jdim, Eint /*kdim*/, Eint is, Eint ie, Eint j, Eint k,
               Real dx[], Real dt, Real u[], Real qstar[]) {
  return VanLeerFaceCentered(q, (k * jdim + j) * idim, 1, idim, is, ie, dx, dt, u, qstar);
}

Eint vanlr2_zc(Real *q, Eint idim, Eint jdim, Eint /*kdim*/, Eint js, Eint je, Eint i, Eint k,
               Real dy[], Real dt, Real v[], Real qstar[]) {
  return VanLeerZoneCentered(q, k * jdim * idim + i, idim, jdim, js, je, dy, dt, v, qstar);
}

Eint vanlr2_fc(Real *q, Eint idim, Eint jdim, Eint /*kdim*/, Eint js, Eint je, Eint i, Eint k,
               Real dy[], Real dt, Real v[], Real qstar[]) {
  return VanLeerFaceCentered(q, k * jdim * idim + i, idim, jdim, js, je, dy, dt, v, qstar);
}

Eint vanlr3_zc(Real *q, Eint idim, Eint jdim, Eint kdim, Eint ks, Eint ke, Eint i, Eint j,
               Real dz[], Real dt, Real w[], Real qstar[]) {
  return VanLeerZoneCentered(q, j * idim + i, idim * jdim, kdim, ks, ke, dz, dt, w, qstar);
}

Eint vanlr3_fc(Real *q, Eint idim, Eint jdim, Eint kdim, Eint ks, Eint ke, Eint i, Eint j,
               Real dz[], Real dt, Real w[], Real qstar[]) {
  return VanLeerFaceCentered(q, j * idim + i, idim * jdim, kdim, ks, ke, dz, dt, w, qstar);
}
