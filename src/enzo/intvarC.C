//=======================================================================
//  SUBROUTINE INTVAR
//
//  COMPUTES LEFT AND RIGHT EULERIAN INTERFACE VALUES FOR RIEMANN SOLVER
//
//  written by: Greg Bryan
//  date:       March, 1996
//  modified1:  January, 2010 by JHW (translated to C++)
//
//  PURPOSE:  Uses piecewise parabolic interpolation to compute left-
//    and right interface values to be fed into Riemann solver during
//    one-dimensional sweeps.  This version computes the Eulerian corrections
//    to the left and right states described in section three of Colella &
//    Woodward (1984), JCP.  The routine works on a single variable in
//    one dimension.
//
//-----------------------------------------------------------------------

#include <cmath>
#include <cstdio>
#include "macros_and_parameters.h"
#include "typedefs.h"

void intvarC(Real *qslice, Eint in, Eint is, Eint ie, Eint j, Eint isteep, Real *steepen,
             Eint iflatten, Real *flatten, Real *c1, Real *c2, Real *c3, Real *c4, Real *c5,
             Real *c6, Real *char1, Real *char2, Real *c0, Real *dq, Real *ql, Real *qr, Real *q6,
             Real *qla, Real *qra, Real *ql0, Real *qr0) {
  const Real ft = Real(4.0) / Real(3.0);
  Eint i, index;
  const Eint indexm1 = j * in + is - 1;
  const Eint indexm2 = indexm1 - 1;
  Real qplus, qmnus, qvanl, temp1, temp2, temp3, temp22, temp23;

  // Compute average linear slopes (eqn 1.7) and monotonize (eqn 1.8)
  for (i = is - 2, index = indexm2; i <= ie + 2; i++, index++) {
    qplus = qslice[index + 1] - qslice[index];
    qmnus = qslice[index] - qslice[index - 1];
    if (qplus * qmnus > Real(0.0)) {
      dq[i] = c1[i] * qplus + c2[i] * qmnus;
      qvanl = Real(2.0) * qplus * qmnus / (qmnus + qplus);
      temp1 = enzo::min(enzo::min(enzo::min(enzo::abs(dq[i]), Real(2.0) * enzo::abs(qmnus)),
                                  Real(2.0) * enzo::abs(qplus)),
                        enzo::abs(qvanl));
      dq[i] = temp1 * static_cast<Real>(enzo::sign(dq[i]));
    } else {
      dq[i] = Real(0.0);
    }
  }

  // Construct left and right values (eqn 1.6)
  for (i = is - 1, index = indexm1; i <= ie + 2; i++, index++) {
    ql[i] = c3[i] * qslice[index - 1] + c4[i] * qslice[index] + c5[i] * dq[i - 1] + c6[i] * dq[i];
    qr[i - 1] = ql[i];
  }

  // Steepen if asked for (use precomputed steepening parameter, eqn 1.15)
  if (isteep) {
    for (i = is - 1, index = indexm1; i <= ie + 1; i++, index++) {
      ql[i] = (Real(1.0) - steepen[i]) * ql[i] +
              steepen[i] * (qslice[index - 1] + Real(0.5) * dq[i - 1]);
      qr[i] = (Real(1.0) - steepen[i]) * qr[i] +
              steepen[i] * (qslice[index + 1] - Real(0.5) * dq[i + 1]);
    }
  }

  // Monotonize again (eqn 1.10)
  for (i = is - 1, index = indexm1; i <= ie + 1; i++, index++) {
    temp1 = (qr[i] - qslice[index]) * (qslice[index] - ql[i]);
    temp2 = qr[i] - ql[i];
    temp3 = Real(6.0) * (qslice[index] - Real(0.5) * (qr[i] + ql[i]));
    if (temp1 <= Real(0.0)) {
      ql[i] = qslice[index];
      qr[i] = qslice[index];
    }
    temp22 = temp2 * temp2;
    temp23 = temp2 * temp3;
    if (temp22 < temp23)
      ql[i] = Real(3.0) * qslice[index] - Real(2.0) * qr[i];
    if (temp22 < -temp23)
      qr[i] = Real(3.0) * qslice[index] - Real(2.0) * ql[i];
  }

  // If requested, flatten slopes with flatteners calculated in calcdiss (4.1)
  if (iflatten) {
    for (i = is - 1, index = indexm1; i <= ie + 1; i++, index++) {
      ql[i] = qslice[index] * flatten[i] + ql[i] * (Real(1.0) - flatten[i]);
      qr[i] = qslice[index] * flatten[i] + qr[i] * (Real(1.0) - flatten[i]);
    }
  }

  // Ensure that the L/R values lie between neighboring cell-centered values
  // (Taken from ATHENA, lr_states)
#define CHECK_LR
#ifdef CHECK_LR
  for (i = is - 1, index = indexm1; i <= ie + 1; i++, index++) {
    ql[i] = enzo::max(enzo::min(qslice[index], qslice[index - 1]), ql[i]);
    ql[i] = enzo::min(enzo::max(qslice[index], qslice[index - 1]), ql[i]);
    qr[i] = enzo::max(enzo::min(qslice[index], qslice[index + 1]), qr[i]);
    qr[i] = enzo::min(enzo::max(qslice[index], qslice[index + 1]), qr[i]);
  }
#endif

  // Construct left and right interface values (eqn 1.12 and 3.3)
  for (i = is - 1, index = indexm1; i <= ie + 1; i++, index++) {
    q6[i] = Real(6.0) * (qslice[index] - Real(0.5) * (ql[i] + qr[i]));
    dq[i] = qr[i] - ql[i];
  }

  for (i = is; i <= ie + 1; i++) {
    qla[i] = qr[i - 1] - char1[i - 1] * (dq[i - 1] - (Real(1.0) - ft * char1[i - 1]) * q6[i - 1]);
    qra[i] = ql[i] + char2[i] * (dq[i] + (Real(1.0) - ft * char2[i]) * q6[i]);
  }

  for (i = is; i <= ie + 1; i++) {
    ql0[i] = qr[i - 1] - c0[i - 1] * (dq[i - 1] - (Real(1.0) - ft * c0[i - 1]) * q6[i - 1]);
    qr0[i] = ql[i] - c0[i] * (dq[i] + (Real(1.0) + ft * c0[i]) * q6[i]);
  }
}
