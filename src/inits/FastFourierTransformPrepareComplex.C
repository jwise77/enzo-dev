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
#include "macros_and_parameters.h"
 
// Function prototypes
 
extern "C" void FORTRAN_NAME(prefort)(FLOAT *data, FLOAT *work,
				      Eint *dim1, Eint *dim2, Eint *dim3,
				      Eint *rdim1, Eint *rdim2, Eint *rdim3,
				      Eint *rank, Eint *isign);
 
extern "C" void FORTRAN_NAME(fortfft)(FLOAT *data,
                                      Eint *dim1, Eint *dim2, Eint *dim3,
                                      Eint *ndim, Eint *isign);
 
 
 
 
Eint FastFourierTransformPrepareComplex(FLOAT *buffer, Eint Rank,
                                       Eint DimensionReal[],
                                       Eint Dimension[], Eint direction, Eint type)
{
 
  Eint dim, Dim[MAX_DIMENSION], DimReal[MAX_DIMENSION];
 
  // Error check.
 
  if (Rank < 1 || Rank > 3) {
    enzo::print(stderr, "Does not support Rank = {}\n", Rank);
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
 
    // Allocate temporary buffer.
 
    std::int64_t big = 2 * (std::int64_t) size;
 
    FLOAT *tempbuffer = new FLOAT[big];
    enzo::print("Allocate {} FLOATs for FFT temp buffer\n", big);
 
//    FLOAT *tempbuffer = new FLOAT[2*size];
 
    // Prepare and carry out transform.
 
    direction *= -1;
 
    FORTRAN_NAME(prefort)(buffer, tempbuffer, &Dim[0], &Dim[1], &Dim[2],
                          &DimReal[0], &DimReal[1], &DimReal[2], &Rank,
                          &direction);
 
    direction *= -1;
 
  // Clean up.
 
    delete [] tempbuffer;
 
  }
 
  /* b) complex-to-complex.  Just pass the data to fortfft */
 
  if (type == COMPLEX_TO_COMPLEX) {
 
    direction *= -1;
 
    FORTRAN_NAME(fortfft)(buffer, &Rank, &Dim[0], &Dim[1], &Dim[2], &direction);
 
    direction *= -1;
 
   // Scale on inverse.
 
//    if (direction == FFT_INVERSE) {
//      FLOAT factor = 1.0/size;
//      for (int i = 0; i < size*2; i++)
//        buffer[i] *= factor;
//    }
 
  }
 
  return SUCCESS;
 
}
