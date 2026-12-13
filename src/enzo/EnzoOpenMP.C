/***********************************************************************
/
/  OPENMP ADAPTIVE PARALLELISM STATE AND FORTRAN BRIDGE
/
************************************************************************/

#include "macros_and_parameters.h"
#include "fortran.def"
#include "EnzoOpenMP.h"

namespace enzo_omp {
int g_inner_threads = 1;
}  // namespace enzo_omp

extern "C" Eint FORTRAN_NAME(enzo_omp_inner_threads)(void) {
  return static_cast<Eint>(enzo_omp::inner_threads());
}
