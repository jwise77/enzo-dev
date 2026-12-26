#include <stdio.h>

#include "macros_and_parameters.h"

/*
 * Prints n FLOAT values from array x to log_fptr in rows of m columns
 * using fixed-width scientific notation (%12.4e) for diagnostic dumps.
 */
void fcol(FLOAT *x, int n, int m, FILE *log_fptr) {
  int nrow, mrow;
  int i, j;

  nrow = n / m;
  mrow = n - nrow * m;

  if (mrow > 0) {
    nrow = nrow + 1;
  }

  enzo::print(log_fptr, "\n");

  for (j = 0; j < n; j = j + m) {
    for (i = j; i < enzo::min(j + m, n); i++) {
      enzo::print(log_fptr, "{:12.4e}", x[i]);
    }
    enzo::print(log_fptr, "\n");
  }
}
