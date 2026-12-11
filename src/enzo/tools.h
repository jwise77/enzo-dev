inline Eint array3d_index(Eint i, Eint j, Eint k, Eint dimx, Eint dimy, Eint dimz) {
  return i + dimx * (j + k * dimy);
}

inline Real my_MIN(Real a, Real b, Real c) {
  Real r;
  r = (a < b) ? a : b;
  r = (r < c) ? r : c;
  return r;
}

inline double my_MIN(double a, double b, double c) {
  double r;
  r = (a < b) ? a : b;
  r = (r < c) ? r : c;
  return r;
}

inline Real my_MAX(Real a, Real b, Real c) {
  Real r;
  r = (a > b) ? a : b;
  r = (r > c) ? r : c;
  return r;
}
