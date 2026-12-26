#include <stdio.h>

#include "ErrorExceptions.h"
#include "macros_and_parameters.h"

// Format integer array x[0..n-1] in m-column rows to log_fptr ({:1d} per entry).
// Inputs: x (array of length n), n (element count), m (> 0 columns per row), log_fptr.
// Host-only diagnostic formatting helper.
void icol(int *x, int n, int m, FILE *log_fptr) {
  int nrow, mrow;
  int i, j;

  //if (io_log)
  //{
  nrow = n / m;
  mrow = n - nrow * m;
  if (mrow > 0) {
    nrow = nrow + 1;
  }

  enzo::print(log_fptr, "\n");

  for (j = 0; j < n; j = j + m) {
    for (i = j; i < enzo::min(j + m, n); i++) {
      enzo::print(log_fptr, "{:1d} ", x[i]);
    }
    enzo::print(log_fptr, "\n");
  }
  //}
}
