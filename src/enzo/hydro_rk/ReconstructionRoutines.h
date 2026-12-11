//#include "macros_and_parameters.h"
//#include <math.h>
//#include <stdio.h>

inline Real Max(Real a1, Real a2, Real a3, Real a4, Real a5, Real a6, Real a7, Real a8, Real a9,
                Real a10, Real a11, Real a12) {
  Real a = a1;

  if (a2 > a)
    a = a2;

  if (a3 > a)
    a = a3;

  if (a4 > a)
    a = a4;

  if (a5 > a)
    a = a5;

  if (a6 > a)
    a = a6;

  if (a7 > a)
    a = a7;

  if (a8 > a)
    a = a8;

  if (a9 > a)
    a = a9;

  if (a10 > a)
    a = a10;

  if (a11 > a)
    a = a11;

  if (a12 > a)
    a = a12;

  return a;
}

inline Real Max(Real a1, Real a2, Real a3, Real a4, Real a5, Real a6, Real a7, Real a8) {
  Real a = a1;

  if (a2 > a)
    a = a2;

  if (a3 > a)
    a = a3;

  if (a4 > a)
    a = a4;

  if (a5 > a)
    a = a5;

  if (a6 > a)
    a = a6;

  if (a7 > a)
    a = a7;

  if (a8 > a)
    a = a8;

  return a;
}

inline Real Max(Real a, Real b, Real c) {
  if (a > b) {
    if (a > c)
      return a;
    else
      return c;
  } else {
    if (b > c)
      return b;
    else
      return c;
  }
}

inline Real Min(Real a, Real b, Real c) {
  if (a < b) {
    if (c < a)
      return c;
    else
      return a;
  } else {
    if (c < b)
      return c;
    else
      return b;
  }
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
