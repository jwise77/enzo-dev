#include "macros_and_parameters.h"

#include <cmath>
#include <cstdio>
#include <cstdlib>

#define REQUIRE(cond)                                                           \
  do {                                                                          \
    if (!(cond)) {                                                              \
      std::fprintf(stderr, "FAILED at %s:%d: %s\n", __FILE__, __LINE__, #cond); \
      std::abort();                                                             \
    }                                                                           \
  } while (0)

#if defined(CONFIG_PFLOAT_16)
using FortranCoord = double;
#else
using FortranCoord = Coord;
#endif

extern "C" void FORTRAN_NAME(enzo_abi_probe)(const Eint *i_in, Eint *i_out, const Real *r_in,
                                             Real *r_out, const FortranCoord *p_in,
                                             FortranCoord *p_out, const PINT *pid_in, PINT *pid_out,
                                             Eint *i_bytes, Eint *r_bytes, Eint *p_bytes,
                                             Eint *pid_bytes);

int main() {
  Eint i_in = 35, i_out = 0;
  Real r_in = static_cast<Real>(1.25), r_out = static_cast<Real>(0.0);
  FortranCoord p_in = static_cast<FortranCoord>(4.25), p_out = static_cast<FortranCoord>(0.0);
  PINT pid_in = 1000, pid_out = 0;
  Eint i_bytes = 0, r_bytes = 0, p_bytes = 0, pid_bytes = 0;

  FORTRAN_NAME(enzo_abi_probe)(&i_in, &i_out, &r_in, &r_out, &p_in, &p_out, &pid_in, &pid_out,
                               &i_bytes, &r_bytes, &p_bytes, &pid_bytes);

  REQUIRE(i_out == 42);
  REQUIRE(r_out == static_cast<Real>(2.5));
  REQUIRE(p_out == static_cast<FortranCoord>(5.75));
  REQUIRE(pid_out == 1003);
  REQUIRE(i_bytes == static_cast<Eint>(sizeof(Eint)));
  REQUIRE(r_bytes == static_cast<Eint>(sizeof(Real)));
  REQUIRE(p_bytes == static_cast<Eint>(sizeof(FortranCoord)));
  REQUIRE(pid_bytes == static_cast<Eint>(sizeof(PINT)));

  std::puts("test_fortran_abi PASSED");
  return 0;
}
