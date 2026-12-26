#include <stdio.h>

#include "ErrorExceptions.h"
#include "macros_and_parameters.h"

// Format and write n Real values from x in rows of m columns ({:12.4e}) to log_fptr.
// Input x is printed verbatim in caller-supplied units; compilation without IO_LOG
// disables output as a no-op. Host-only serial diagnostic routine.
void fcol(Real *x, int n, int m, FILE *log_fptr) {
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
        enzo::print(log_fptr, "{:12.4e}", x[i]);
      }
      enzo::print(log_fptr, "\n");
    }
  }
}
