#ifndef RECONSTRUCTION_ROUTINES_H_
#define RECONSTRUCTION_ROUTINES_H_

//#include "macros_and_parameters.h"
//#include <math.h>
//#include <stdio.h>

inline Real Max(Real a1, Real a2, Real a3, Real a4, Real a5, Real a6, Real a7, Real a8, Real a9,
                Real a10, Real a11, Real a12) {
  return enzo::max(a1, a2, a3, a4, a5, a6, a7, a8, a9, a10, a11, a12);
}

inline Real Max(Real a1, Real a2, Real a3, Real a4, Real a5, Real a6, Real a7, Real a8) {
  return enzo::max(a1, a2, a3, a4, a5, a6, a7, a8);
}

inline Real Max(Real a, Real b, Real c) {
  return enzo::max(a, b, c);
}

inline Real Min(Real a, Real b, Real c) {
  return enzo::min(a, b, c);
}

inline Real minmod(Real a, Real b) {
  /*if (a*b <= 0) {
    return 0.0;
    } */
  return 0.5 * (enzo::sign(a) + enzo::sign(b)) * enzo::min(fabs(a), fabs(b));
}

inline Real minmod(Real a, Real b, Real c) {
  /*if (a*b <=0)
    return 0.0;
  if (b*c <=0)
  return 0.0;*/

  /*if (r1 != r2) {
    printf("r1!=r2: r1 = %lf, r2 = %lf, sign(a)=%" ISYM ", sign(b)=%" ISYM ", sign(c)=%" ISYM "\n", 
	   r1, r2, sign(a), sign(b), sign(c));

  }
  return r1;*/
  //return sign(a)*Min(fabs(a), fabs(b), fabs(c));
  return 0.25 * (enzo::sign(a) + enzo::sign(b)) * enzo::abs((enzo::sign(a) + enzo::sign(c))) *
         Min(fabs(a), fabs(b), fabs(c));
}

inline Eint same_sign(Real a, Real b, Real c) {
  /*
  if (a*b <= 0)
    return 0;
  if (b*c <= 0)
    return 0;
    return 1;*/
  return 0.25 * (enzo::sign(a) + enzo::sign(b)) * (enzo::sign(a) + enzo::sign(c));
}

inline Eint which_MIN(Real a, Real b, Real c) {
  if (a < b) {
    if (c < a)
      return 2;
    else
      return 0;
  } else {
    if (c < b)
      return 2;
    else
      return 1;
  }
}

#endif  // RECONSTRUCTION_ROUTINES_H_
