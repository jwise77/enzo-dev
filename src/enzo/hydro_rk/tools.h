inline Eint array3d_index(Eint i, Eint j, Eint k, Eint dimx, Eint dimy, Eint dimz) {
  return i + dimx * (j + k * dimy);
}

inline float my_MIN(float a, float b, float c) {
  float r;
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

inline long double my_MIN(long double a, long double b, long double c) {
  long double r;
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
