/***********************************************************************
/
/  GENERATES A RANDOM FIELD REALIZATION
/
/  written by: Greg Bryan
/  date:       June, 1997
/  modified1:  Robert Harkness
/  date:       May, 2003
/
/  PURPOSE:
/
************************************************************************/

#include <stdlib.h>
#include <stdio.h>
#include <math.h>

#include "macros_and_parameters.h"
#include "global_data.h"
#include "PowerSpectrumParameters.h"
#include "CosmologyParameters.h"

// function prototypes

extern "C" void FORTRAN_NAME(make_field_kpreserving)(FLOAT *field, Eint *nx, Eint *ny, Eint *nz,
                                                     Eint *in, Eint *jn, Eint *kn, Eint *itype,
                                                     Eint *iseed, FLOAT *box, FLOAT *PSTable,
                                                     FLOAT *PSMin, FLOAT *PSStep, Eint *kfcutoff,
                                                     Eint *irangen);
extern "C" void FORTRAN_NAME(make_field)(FLOAT *field, Eint *nx, Eint *ny, Eint *nz, Eint *nxmax,
                                         Eint *nymax, Eint *nzmax, Eint *in, Eint *jn, Eint *kn,
                                         Eint *itype, Eint *iseed, FLOAT *box, FLOAT *PSTable,
                                         FLOAT *PSMin, FLOAT *PSStep, Eint *kfcutoff, Eint *irangen,
                                         Eint *irank);

#ifdef SHIFT_FOR_LARS
extern "C" void FORTRAN_NAME(shift)(FLOAT *field, Eint *nx, Eint *ny, Eint *nz, Eint *in, Eint *jn,
                                    Eint *kn, FLOAT *temp);
#endif /* SHIFT_FOR_LARS */

Eint FastFourierTransform(FLOAT *buffer, Eint Rank, Eint DimensionReal[], Eint Dimension[],
                          Eint direction, Eint type);

Eint GenerateField(Eint Rank, Eint Dims[3], Eint MaxDims[3], Eint WaveNumberCutoff, FLOAT *Field,
                   Eint FieldType, Eint NewCenter[3], Eint Refinement, Eint StartIndex[3],
                   Eint RandomNumberGenerator, Eint Species) {
  FLOAT *Temp, k1, k2, delk, box;
  Eint dim, i, j, k, ii, jj, kk, Extract = FALSE, size = 1, findex, tindex;
  Eint RealDims[3] = {1, 1, 1}, TempDims[3] = {1, 1, 1}, MoveBy[3] = {0, 0, 0};

  /* If Field doesn't correspond to the whole volume, we must allocate a
     temporary field which does. */

  for (dim = 0; dim < Rank; dim++) {
    if (StartIndex[dim] != 0 || Dims[dim] * Refinement != MaxDims[dim])
      Extract = TRUE;
    TempDims[dim] = MaxDims[dim] / Refinement;
    RealDims[dim] = TempDims[dim] + ((dim == 0) ? 2 : 0);
    size *= RealDims[dim];
  }

  enzo::print("GenerateField: Allocate {} bytes for Temp\n", 8 * size);

  if ((Temp = new FLOAT[size]) == NULL) {
    enzo::print(stderr, "GenerateField: malloc failure ({}).\n", size);
    exit(EXIT_FAILURE);
  }

  // Zero the Temp array for non-cubic grids (RH)

  for (i = 0; i < size; i++) {
    Temp[i] = 0.0;
  }

  // Fill in Temp with random phase complex values

  if (debug)
    enzo::print("filling k-space...\n");

  k1 = log(kmin);
  k2 = log(kmax);
  delk = (k2 - k1) / (NumberOfkPoints - 1);
  box = ComovingBoxSize / HubbleConstantNow;

  if (Rank == 3)
    FORTRAN_NAME(make_field_kpreserving)(Temp, TempDims, TempDims + 1, TempDims + 2, RealDims,
                                         RealDims + 1, RealDims + 2, &FieldType, &RandomSeed, &box,
                                         PSLookUpTable[Species], &k1, &delk, &WaveNumberCutoff,
                                         &RandomNumberGenerator);
  else
    FORTRAN_NAME(make_field)(Temp, TempDims, TempDims + 1, TempDims + 2, MaxDims, MaxDims + 1,
                             MaxDims + 2, RealDims, RealDims + 1, RealDims + 2, &FieldType,
                             &RandomSeed, &box, PSLookUpTable[Species], &k1, &delk,
                             &WaveNumberCutoff, &RandomNumberGenerator, &Rank);

  // Perform an inverse FFT

  if (debug)
    enzo::print("transforming...\n");

  if (FastFourierTransform(Temp, Rank, RealDims, TempDims, FFT_INVERSE, REAL_TO_COMPLEX) == FAIL) {
    enzo::print(stderr, "GenerateField: FFT error.\n");
    exit(EXIT_FAILURE);
  }

  if (debug)
    enzo::print("transform complete\n");

  // Shift by 1/2 a cell

#ifdef SHIFT_FOR_LARS
  if (debug)
    enzo::print("shifting...\n");
  FLOAT *Temp2 = new FLOAT[size];
  FORTRAN_NAME(shift)(Temp, TempDims, TempDims + 1, TempDims + 2, RealDims, RealDims + 1,
                      RealDims + 2, Temp2);
  delete[] Temp2;
#endif /* SHIFT_FOR_LARS */

  if (Extract) {
    // Extract the requested volume (if necessary)

    if (debug)
      enzo::print("extracting...\n");

    for (dim = 0; dim < Rank; dim++)
      if (StartIndex[dim] % Refinement != 0) {
        enzo::print(stderr, "Extract: StartIndex[{}] = {} must be divisible by refinement.\n", dim,
                    StartIndex[dim]);
        exit(EXIT_FAILURE);
      }

    for (k = 0; k < Dims[2]; k++) {
      kk = k + StartIndex[2] / Refinement;
      if (kk >= MaxDims[2] / Refinement)
        kk -= MaxDims[2] / Refinement;
      for (j = 0; j < Dims[1]; j++) {
        jj = j + StartIndex[1] / Refinement;
        if (jj >= MaxDims[1] / Refinement)
          jj -= MaxDims[1] / Refinement;
        tindex = (kk * RealDims[1] + jj) * RealDims[0];
        findex = (k * Dims[1] + j) * Dims[0];
        for (i = 0; i < Dims[0]; i++) {
          ii = i + StartIndex[0] / Refinement;
          if (ii >= MaxDims[0] / Refinement)
            ii -= MaxDims[0] / Refinement;
          Field[findex + i] = Temp[tindex + ii];
        }
      }
    }

  } else {
    // Recenter the volume if requested (otherwise just compactify)

    for (dim = 0; dim < Rank; dim++) {
      if (NewCenter[dim] == INT_UNDEFINED)
        MoveBy[dim] = 0;
      else
        MoveBy[dim] = NewCenter[dim] - (MaxDims[dim] / 2 - 1);
      if (enzo::abs(MoveBy[dim]) % Refinement != 0) {
        enzo::print(stderr, "Centering: move by {} {} {} must be divisible by refinement.\n",
                    MoveBy[0], MoveBy[1], MoveBy[2]);
        exit(EXIT_FAILURE);
      }
      MoveBy[dim] /= Refinement;
    }

    if (debug)
      enzo::print("Centering: move by {} {} {}\n", MoveBy[0], MoveBy[1], MoveBy[2]);

    for (k = 0; k < Dims[2]; k++) {
      kk = (k + MoveBy[2] + Dims[2]) % Dims[2];
      for (j = 0; j < Dims[1]; j++) {
        jj = (j + MoveBy[1] + Dims[1]) % Dims[1];
        findex = (k * Dims[1] + j) * (Dims[0] + 0);
        tindex = (kk * Dims[1] + jj) * (Dims[0] + 2);
        ii = (0 + MoveBy[0] + Dims[0]) % Dims[0];
        for (i = 0; i < Dims[0]; i++)
          //	  Field[tindex+((ii+i) % Dims[0])] = Temp[findex + i];
          Field[findex + i] = Temp[tindex + ((ii + i) % Dims[0])];
      }
    }

  } /* end: if (Extract) */

  /* deallocate temporary. */

  delete[] Temp;

  return SUCCESS;
}
