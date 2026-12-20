#include <stdio.h>

#include "ErrorExceptions.h"
#include "macros_and_parameters.h"

void pcol(FLOAT *x, int n, int m, FILE *log_fptr) {
  int nrow, mrow;
  int i, j;

#ifdef IO_LOG
  int io_log = 1;
#else
  int io_log = 0;
#endif

  if (io_log) {
    nrow = n / m;
    mrow = n - nrow * m;
    if (mrow > 0) {
      nrow = nrow + 1;
    }

    enzo::print(log_fptr, "\n");

    for (j = 0; j < n; j = j + m) {
      for (i = j; i < enzo::min(j + m, n); i++) {
#ifdef CONFIG_PFLOAT_16
        enzo::print(log_fptr, "{:12.4e}", x[i]);
#else
        enzo::print(log_fptr, "{:12.4e}", x[i]);
#endif
      }
      enzo::print(log_fptr, "\n");
    }
  }
}
