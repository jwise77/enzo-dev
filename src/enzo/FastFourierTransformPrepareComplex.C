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

extern "C" void FORTRAN_NAME(prefort)(Real *data, Real *work, int *dim1, int *dim2, int *dim3,
                                      int *rdim1, int *rdim2, int *rdim3, int *rank, int *isign);

extern "C" void FORTRAN_NAME(fortfft)(void *data, int *ndim, int *dim1, int *dim2, int *dim3,
                                      int *isign);

/* Host-CPU C++ wrapper for Fortran Singleton complex FFTs (prefort for REAL_TO_COMPLEX, fortfft
   for COMPLEX_TO_COMPLEX) of Rank in [1,3]. Pads trailing Dim/DimReal entries to 1, negates
   direction to match the Fortran sign convention, and reuses a thread-local scratch buffer of
   2*prod(Dimension) Reals for real-to-complex transforms. Returns SUCCESS or FAIL. */
int FastFourierTransformPrepareComplex(Real *buffer, int Rank, int DimensionReal[], int Dimension[],
                                       int direction, int type) {
  int dim, Dim[MAX_DIMENSION], DimReal[MAX_DIMENSION];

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

  int size = 1;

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
    int dir_inv = -direction;
    FORTRAN_NAME(prefort)(buffer, tempbuffer.data(), &Dim[0], &Dim[1], &Dim[2], &DimReal[0],
                          &DimReal[1], &DimReal[2], &Rank, &dir_inv);
  }

  /* b) complex-to-complex.  Just pass the data to fortfft */

  if (type == COMPLEX_TO_COMPLEX) {
    int dir_inv = -direction;
    FORTRAN_NAME(fortfft)(buffer, &Rank, &Dim[0], &Dim[1], &Dim[2], &dir_inv);
  }

  return SUCCESS;
}
