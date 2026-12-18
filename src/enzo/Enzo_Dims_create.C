#ifdef USE_MPI
#include "mpi.h"
#endif /* USE_MPI */

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include "macros_and_parameters.h"

// External C prototype for MPICH v1.0 routine
extern "C" std::int32_t XXMPI_Dims_create(std::int32_t nnodes, std::int32_t ndims,
                                          std::int32_t dims[]);

Eint Enzo_Dims_create(Eint nnodes, Eint ndims, Eint *dims) {
  Eint nn, mm, i;
  double xn, yn, eps, one_third;

  /* Check for cubes */

  if (ndims == 3) {
    one_third = 1.0 / 3.0;
    eps = 0.1;
    xn = ((double)(nnodes)) + eps;
    yn = enzo::pow(xn, one_third);
    nn = (Eint)(yn);
    mm = nn * nn * nn;

    if (mm == nnodes) {
      for (i = 0; i < ndims; i++) {
        dims[i] = nn;
      }
      return SUCCESS;
    }
  }

  /* Not 3D and cubic */

  int mcpu, rank;
  int mpi_layout[] = {0, 0, 0};
  ;

  mcpu = nnodes;
  rank = ndims;

  for (i = 0; i < 3; i++) {
    mpi_layout[i] = 0;
  }

#ifdef USE_MPI
  if (XXMPI_Dims_create(mcpu, rank, mpi_layout) != MPI_SUCCESS) {
    enzo::print(stderr, "Error in MPI_Dims_create.\n");
    return FAIL;
  }
#else
  XXMPI_Dims_create(mcpu, rank, mpi_layout);
#endif

  for (i = 0; i < ndims; i++) {
    dims[i] = mpi_layout[i];
  }

  return SUCCESS;
}
