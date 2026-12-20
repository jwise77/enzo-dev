#include <stdio.h>

#include "ErrorExceptions.h"
#include "macros_and_parameters.h"

void fpcol(float *x, int n, int m, FILE *log_fptr) {
  int nrow, mrow;
  int i, j;
  int io_log = 1;

  if (io_log) {
    nrow = n / m;
    mrow = n - nrow * m;
    if (mrow > 0) {
      nrow = nrow + 1;
    }

    enzo::print(log_fptr, "\n");

    for (j = 0; j < n; j = j + m) {
      for (i = j; i < enzo::min(j + m, n); i++) {
        enzo::print(log_fptr, "{:12.4g}", x[i]);
      }
      enzo::print(log_fptr, "\n");
    }
  }
}

void fpcol(double *x, int n, int m, FILE *log_fptr) {
  int nrow, mrow;
  int i, j;
  int io_log = 1;

  if (io_log) {
    nrow = n / m;
    mrow = n - nrow * m;
    if (mrow > 0) {
      nrow = nrow + 1;
    }

    enzo::print(log_fptr, "\n");

    for (j = 0; j < n; j = j + m) {
      for (i = j; i < enzo::min(j + m, n); i++) {
        enzo::print(log_fptr, "{:12.4g}", x[i]);
      }
      enzo::print(log_fptr, "\n");
    }
  }
}
