#include <stdio.h>

#include "ErrorExceptions.h"
#include "macros_and_parameters.h"

void fcol(Real *x, Eint n, Eint m, FILE *log_fptr) {
  Eint nrow, mrow;
  Eint i, j;

#ifdef IO_LOG
  Eint io_log = 1;
#else
  Eint io_log = 0;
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
        enzo::print(log_fptr, "{:12.4e}", x[i]);
      }
      enzo::print(log_fptr, "\n");
    }
  }
}
