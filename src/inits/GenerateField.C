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

extern "C" void FORTRAN_NAME(make_field_kpreserving)(FLOAT *field, int *nx, int *ny, int *nz,
                                                     int *in, int *jn, int *kn, int *itype,
                                                     int *iseed, FLOAT *box, FLOAT *PSTable,
                                                     FLOAT *PSMin, FLOAT *PSStep, int *kfcutoff,
                                                     int *irangen);
extern "C" void FORTRAN_NAME(make_field)(FLOAT *field, int *nx, int *ny, int *nz, int *nxmax,
                                         int *nymax, int *nzmax, int *in, int *jn, int *kn,
                                         int *itype, int *iseed, FLOAT *box, FLOAT *PSTable,
                                         FLOAT *PSMin, FLOAT *PSStep, int *kfcutoff, int *irangen,
                                         int *irank);

#ifdef SHIFT_FOR_LARS
extern "C" void FORTRAN_NAME(shift)(FLOAT *field, int *nx, int *ny, int *nz, int *in, int *jn,
                                    int *kn, FLOAT *temp);
#endif /* SHIFT_FOR_LARS */

int FastFourierTransform(FLOAT *buffer, int Rank, int DimensionReal[], int Dimension[],
                         int direction, int type);

/*
 * Generates a 1D-3D Gaussian random density or Zel'dovich displacement field.
 *
 * Purpose:
 *   Synthesizes a full-level k-space realization from the tabulated power
 *   spectrum for Species, transforms it to real space via inverse FFT, and
 *   copies either the requested subgrid window or a recentered full-level
 *   volume into caller-owned Field.
 *
 * Physics & Discretization:
 *   FieldType selects density (0) or Zel'dovich displacement along axis 1..3.
 *   Wavenumbers span [log(kmin), log(kmax)] in a box of ComovingBoxSize /
 *   HubbleConstantNow (Mpc) with sharp cutoff WaveNumberCutoff. For Rank == 3,
 *   make_field_kpreserving preserves large-scale modes across refinement;
 *   Temp pads the x-axis by 2 elements (RealDims[0] = TempDims[0] + 2) for
 *   in-place real-to-complex FFT packing.
 *
 * Algorithm:
 *   Step 1: Determine full-level FFT dimensions and allocate padded Temp buffer.
 *   Step 2: Populate k-space realization from the tabulated power spectrum.
 *   Step 3: Transform k-space realization to configuration space via inverse FFT.
 *   Step 4: Optionally apply a half-cell shift when SHIFT_FOR_LARS is enabled.
 *   Step 5: Extract the requested subgrid or recenter the periodic full volume.
 *   Step 6: Free the temporary FFT buffer.
 *
 * Preconditions:
 *   StartIndex[] and recentering shifts MoveBy[] must be divisible by
 *   Refinement; exits via exit(EXIT_FAILURE) on alignment or allocation errors.
 */
int GenerateField(int Rank, int Dims[3], int MaxDims[3], int WaveNumberCutoff, FLOAT *Field,
                  int FieldType, int NewCenter[3], int Refinement, int StartIndex[3],
                  int RandomNumberGenerator, int Species) {
  FLOAT *Temp, k1, k2, delk, box;
  int dim, i, j, k, ii, jj, kk, Extract = FALSE, size = 1, findex, tindex;
  int RealDims[3] = {1, 1, 1}, TempDims[3] = {1, 1, 1}, MoveBy[3] = {0, 0, 0};

  /* Step 1: Determine full-level FFT dimensions and allocate padded Temp buffer. */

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

  // Step 2: Populate k-space realization from the tabulated power spectrum.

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

  // Step 3: Transform k-space realization to configuration space via inverse FFT.

  if (debug)
    enzo::print("transforming...\n");

  if (FastFourierTransform(Temp, Rank, RealDims, TempDims, FFT_INVERSE, REAL_TO_COMPLEX) == FAIL) {
    enzo::print(stderr, "GenerateField: FFT error.\n");
    exit(EXIT_FAILURE);
  }

  if (debug)
    enzo::print("transform complete\n");

  // Step 4: Optionally apply a half-cell shift when SHIFT_FOR_LARS is enabled.

#ifdef SHIFT_FOR_LARS
  if (debug)
    enzo::print("shifting...\n");
  FLOAT *Temp2 = new FLOAT[size];
  FORTRAN_NAME(shift)(Temp, TempDims, TempDims + 1, TempDims + 2, RealDims, RealDims + 1,
                      RealDims + 2, Temp2);
  delete[] Temp2;
#endif /* SHIFT_FOR_LARS */

  if (Extract) {
    // Step 5a: Extract the target subgrid window from the full-level field.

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
    // Step 5b: Recenter the periodic field around NewCenter and strip FFT padding.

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

  // Step 6: Free the temporary FFT buffer.

  delete[] Temp;

  return SUCCESS;
}
