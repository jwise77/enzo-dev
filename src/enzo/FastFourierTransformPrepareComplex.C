/***********************************************************************
/
/  C WRAPPER FOR FORTRAN COMPLEX FAST FOURIER TRANSFORM
/
/  written by: Robert Harkness
/  date:       May, 2003
/  modified1:
/
/  PURPOSE:
/
/  INPUTS:
/      buffer - field to be FFTed
/      Rank   - rank of FFT
/      DimensionReal[] - declared dimensions of buffer
/      Dimension[]     - active dimensions of buffer
/      direction       - +1 forward, -1 inverse
/
************************************************************************/

#include <stdlib.h>
#include <stdio.h>
#include <math.h>
#include <vector>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"

// Function prototypes

extern "C" void FORTRAN_NAME(prefort)(Real *data, Real *work, Eint *dim1, Eint *dim2, Eint *dim3,
                                      Eint *rdim1, Eint *rdim2, Eint *rdim3, Eint *rank,
                                      Eint *isign);

extern "C" void FORTRAN_NAME(fortfft)(Real *data, Eint *dim1, Eint *dim2, Eint *dim3, Eint *ndim,
                                      Eint *isign);

Eint FastFourierTransformPrepareComplex(Real *buffer, Eint Rank, Eint DimensionReal[],
                                        Eint Dimension[], Eint direction, Eint type) {
  Eint dim, Dim[MAX_DIMENSION], DimReal[MAX_DIMENSION];

  // Error check.

  if (Rank < 1 || Rank > 3) {
    enzo::print(stderr, "FastFourierTransformPrepareComplex: Does not support Rank = {}\n", Rank);
    return FAIL;
  }

  // Copy passed dims to Real dims to make sure they are at least 3d.

  for (dim = 0; dim < Rank; dim++) {
    Dim[dim] = Dimension[dim];
    DimReal[dim] = DimensionReal[dim];
  }
  for (dim = Rank; dim < MAX_DIMENSION; dim++) {
    Dim[dim] = 1;
    DimReal[dim] = 1;
  }

  // Compute size of required temporary buffer.

  Eint size = 1;

  for (dim = 0; dim < Rank; dim++)
    size *= Dimension[dim];

  /* a) real-to-complex or reverse.  This uses a complex-to-complex
        FFT so we must convert real part to complex; done in prefort */

  if (type == REAL_TO_COMPLEX) {
    // Reuse thread-local temporary buffer across FFT slices.
    const std::size_t needed = 2 * static_cast<std::size_t>(size);
    thread_local std::vector<Real> tempbuffer;
    if (tempbuffer.size() < needed) {
      tempbuffer.resize(needed);
    }

    // Prepare and carry out transform.
    Eint dir_inv = -direction;
    FORTRAN_NAME(prefort)(buffer, tempbuffer.data(), &Dim[0], &Dim[1], &Dim[2], &DimReal[0],
                          &DimReal[1], &DimReal[2], &Rank, &dir_inv);
  }

  /* b) complex-to-complex.  Just pass the data to fortfft */

  if (type == COMPLEX_TO_COMPLEX) {
    Eint dir_inv = -direction;
    FORTRAN_NAME(fortfft)(buffer, &Rank, &Dim[0], &Dim[1], &Dim[2], &dir_inv);
  }

  return SUCCESS;
}
