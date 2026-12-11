#include <stdio.h>

#include "macros_and_parameters.h"

void fcol(FLOAT *x, Eint n, Eint m, FILE *log_fptr) {
  Eint nrow, mrow;
  Eint i, j;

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
