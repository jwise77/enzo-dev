/***********************************************************************
/
/  COMPUTE A FAST FOURIER TRANSFORM (FORWARD OR INVERSE)
/
/  written by: Greg Bryan
/  date:       March, 1995
/  modified1:  Robert Harkness
/  date:       May, 2003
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
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
 
#ifdef GOT_FFT
# undef GOT_FFT
#endif
 
//  Function prototypes
 
Eint FastFourierTransformSGIMATH(Real *buffer, Eint Rank, Eint DimensionReal[],
                                Eint Dimension[], Eint direction, Eint type);
Eint FastFourierTransformSUNMATH(Real *buffer, Eint Rank, Eint DimensionReal[],
                                Eint Dimension[], Eint direction, Eint type);
Eint FastFourierTransformIBMMATH(Real *buffer, Eint Rank, Eint DimensionReal[],
                                Eint Dimension[], Eint direction, Eint type);
 
Eint FastFourierTransformPrepareComplex(Real *buffer, Eint Rank, Eint DimensionReal[],
                                     Eint Dimension[], Eint direction, Eint type);
 
 
 
 
Eint FastFourierTransform(Real *buffer, Eint Rank, Eint DimensionReal[],
			 Eint Dimension[], Eint direction, Eint type)
{
 
#if defined(IRIS4) && defined(SGI_MATH)
 
  /* Use SGI's library routines. */
 
  if (FastFourierTransformSGIMATH(buffer, Rank, DimensionReal,
				  Dimension, direction, type) == FAIL) {
    ENZO_FAIL("Error in FastFourierTransformSGIMATH.\n");
  }
 
#define GOT_FFT
#endif /* IRIS4 && SGI_MATH */
 
 
#if defined(SUN_MATH)
 
  /* Use SUN's library routines. */
 
#define GOT_FFT
#endif /* SUN_MATH */
 
 
#if defined(IBM_MATH)
 
  /* Use IBM's library routines. */
 
#define GOT_FFT
#endif /* IBM_MATH */
 
 
#ifndef GOT_FFT
 
  /* Catchall: if there is no library FFT, use Fortran Complex by Singleton */
 
  if (FastFourierTransformPrepareComplex(buffer, Rank, DimensionReal,
				         Dimension, direction, type) == FAIL) {
    ENZO_FAIL("Error in FastFourierTransformPrepareComplex.\n");

  }
 
#endif /* GOT_FFT */
 
  return SUCCESS;
}
