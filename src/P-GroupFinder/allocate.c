#include <mpi.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#include "allvars.h"
#include "proto.h"

/* Allocates the per-rank particle array P for Nslab[ThisTask] + Nshadow[ThisTask]
 * particles (local slab plus periodic boundary shadow zones) and shifts the base
 * pointer by -1 to expose 1-based indexing P[1..n] expected by downstream solvers. */
void allocate_memory(void) {
  int n;

  n = Nslab[ThisTask] + Nshadow[ThisTask];

  if (n > 0) {
    if (!(P = (struct particle_data *)malloc(n * sizeof(struct particle_data)))) {
      enzo::print(stderr, "failed to allocate memory. (A)\n");
      MPI_Abort(MPI_COMM_WORLD, 1);
      exit(1);
    }

    P -= 1;
  }
}
