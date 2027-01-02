/***********************************************************************
/
/  COMPUTE A PARALLEL FFT
/
/  written by: Greg Bryan
/  date:       January, 1998
/  modified1:
/
/  PURPOSE:
/
************************************************************************/

#ifdef USE_MPI
#include "mpi.h"
#endif
#include <stdio.h>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "region.h"
#include "Hierarchy.h"
#include "TopGridData.h"
#include "LevelHierarchy.h"
#include "CommunicationUtilities.h"

int CommunicationTranspose(region *FromRegion, int NumberOfFromRegions, region *ToRegion,
                           int NumberOfToRegions, int TransposeOrder);
int FastFourierTransform(Real *buffer, int Rank, int DimensionReal[], int Dimension[],
                         int direction, int type);
void PrintMemoryUsage(const char *str);

namespace {

// Transforms each LastIndex-normal slice of `local_strip` between real and packed
// complex layout using FastFourierTransform (REAL_TO_COMPLEX). TempInts[0] strips
// the two padded real slots along dim 0. OpenMP is disabled for XT3/MKL builds;
// failures latch into `fft_failed` and throw via ENZO_FAIL after the parallel loop.
inline int RunSliceRealToComplexFFT(region &local_strip, int Rank, int LastIndex, int direction) {
  int TempInts[] = {1, 1, 1};
  int slice_size = 1;
  for (int k = 0; k < Rank; ++k) {
    TempInts[k] = local_strip.RegionDim[k] - ((k == 0) ? 2 : 0);
    if (k != LastIndex) {
      slice_size *= local_strip.RegionDim[k];
    }
  }

  if (local_strip.Data != NULL) {
    const int n_slices = local_strip.RegionDim[LastIndex];
    int fft_failed = FALSE;
#if defined(_OPENMP) && !defined(XT3) && !defined(MKL)
#pragma omp parallel for if (n_slices > 1) schedule(static)
#endif
    for (int i = 0; i < n_slices; ++i) {
      if (FastFourierTransform(local_strip.Data + i * slice_size, LastIndex, local_strip.RegionDim,
                               TempInts, direction, REAL_TO_COMPLEX) == FAIL) {
#if defined(_OPENMP) && !defined(XT3) && !defined(MKL)
#pragma omp atomic write
#endif
        fft_failed = TRUE;
      }
    }
    if (fft_failed) {
      ENZO_FAIL("Error in ParallelFFT real-to-complex slice transform.\n");
    }
  }
  return SUCCESS;
}

// Executes 1D in-place complex-to-complex FFTs along `LastIndex` on `local_strip`.
// `nffts` halves the transverse cell product because packed complex values occupy
// two consecutive Real slots. OpenMP is guarded off for XT3/MKL, and errors latch
// atomically so ENZO_FAIL never escapes the parallel region.
inline int RunPencilComplexFFT(region &local_strip, int Rank, int LastIndex, int direction) {
  int nffts = 1;
  int fft_size = local_strip.RegionDim[LastIndex];
  for (int j = 0; j < Rank - 1; ++j) {
    nffts *= local_strip.RegionDim[j];
  }
  nffts /= 2;  // complex FFTs

  if (local_strip.Data != NULL) {
    int fft_failed = FALSE;
#if defined(_OPENMP) && !defined(XT3) && !defined(MKL)
#pragma omp parallel for if (nffts > 1) schedule(static)
#endif
    for (int j = 0; j < nffts; ++j) {
      int local_fft_size = fft_size;
      if (FastFourierTransform(local_strip.Data + j * local_fft_size * 2, 1, &local_fft_size,
                               &local_fft_size, direction, COMPLEX_TO_COMPLEX) == FAIL) {
#if defined(_OPENMP) && !defined(XT3) && !defined(MKL)
#pragma omp atomic write
#endif
        fft_failed = TRUE;
      }
    }
    if (fft_failed) {
      ENZO_FAIL("Error in ParallelFFT complex-to-complex pencil transform.\n");
    }
  }
  return SUCCESS;
}

}  // namespace

// Computes a distributed real-to-complex (FFT_FORWARD) or complex-to-real
// (FFT_INVERSE) FFT of `InRegion[0..NumberOfInRegions-1]` over a periodic domain
// of size `DomainDim[0..Rank-1]`.
//
// Uses two slab decompositions: `strip1` (partitioned along `LastIndex`) for
// slice real-to-complex transforms and `strip0` (partitioned along dim 0 with
// even widths for packed complex storage) for pencil transforms along `LastIndex`
// when `Rank > 1`. If `TransposeOnCompletion` is false, forward output remains in
// `*OutRegion` (owned by the caller) and must be passed back unchanged to the
// matching inverse call, which restores `InRegion` and frees temporary strips.
int CommunicationParallelFFT(region *InRegion, int NumberOfInRegions, region **OutRegion,
                             int *NumberOfOutRegions, int DomainDim[], int Rank, int direction,
                             int TransposeOnCompletion) {
  /* Definitions. */

  int i, dim;
  Real x, DomainCellSize[MAX_DIMENSION];

  PrintMemoryUsage("Enter FFT");

  for (dim = 0; dim < MAX_DIMENSION; dim++)
    DomainCellSize[dim] = (DomainRightEdge[dim] - DomainLeftEdge[dim]) / Real(DomainDim[dim]);

  /* -------------------------------------- */
  /* Generate a description striped along dim 0. */

  region *strip0 = new region[NumberOfProcessors];
  for (i = 0, x = 0; i < NumberOfProcessors; i++) {
    strip0[i].StartIndex[0] = enzo::nint(x / (2.0 * DomainCellSize[0])) * 2;
    x += (DomainRightEdge[0] - DomainLeftEdge[0]) / Real(NumberOfProcessors);
    strip0[i].RegionDim[0] =
        enzo::nint(x / (2.0 * DomainCellSize[0])) * 2 - strip0[i].StartIndex[0];
    for (dim = 1; dim < MAX_DIMENSION; dim++) {
      strip0[i].StartIndex[dim] = 0;
      strip0[i].RegionDim[dim] = DomainDim[dim];
    }
    strip0[i].Processor = i;
    strip0[i].Data = NULL;
  }

  /* -------------------------------------- */
  /* Create regions striped along last dim. */

  region *strip1 = new region[NumberOfProcessors];
  int LastIndex = enzo::max(Rank - 1, 1);
  for (i = 0, x = 0; i < NumberOfProcessors; i++) {
    strip1[i].StartIndex[LastIndex] = enzo::nint(x / DomainCellSize[LastIndex]);
    x += (DomainRightEdge[LastIndex] - DomainLeftEdge[LastIndex]) / Real(NumberOfProcessors);
    strip1[i].RegionDim[LastIndex] =
        enzo::nint(x / DomainCellSize[LastIndex]) - strip1[i].StartIndex[LastIndex];
    for (dim = 0; dim < MAX_DIMENSION; dim++)
      if (dim != LastIndex) {
        strip1[i].StartIndex[dim] = 0;
        strip1[i].RegionDim[dim] = DomainDim[dim];
      }
    strip1[i].Processor = i;
    strip1[i].Data = NULL;
  }

  /* -------------------------------------- */

  if (direction == FFT_FORWARD) {
    /* Copy initial regions to striped1 regions. */

    //    fprintf(stderr, "FFT(%" ISYM"): initial -> strip1\n", MyProcessorNumber);
    if (CommunicationTranspose(InRegion, NumberOfInRegions, strip1, NumberOfProcessors,
                               NORMAL_ORDER) == FAIL) {
      ENZO_FAIL("Error in CommunicationTranspose.\n");
    }

    /* FFT all dims except last (real to complex). */

    RunSliceRealToComplexFFT(strip1[MyProcessorNumber], Rank, LastIndex, direction);

    if (Rank > 1) {
      /* Transpose to striped0 regions (reverse order within blocks). */

      if (CommunicationTranspose(strip1, NumberOfProcessors, strip0, NumberOfProcessors,
                                 TRANSPOSE_FORWARD) == FAIL) {
        ENZO_FAIL("Error in CommunicationTranspose (forward).\n");
      }

      /* FFT last dim (complex to complex). */

      RunPencilComplexFFT(strip0[MyProcessorNumber], Rank, LastIndex, direction);

    }  // end: if (Rank > 1)

    /* Set the output to strip0 unless it's only 1D, then use strip1. */

    *OutRegion = ((Rank > 1) ? strip0 : strip1);
    *NumberOfOutRegions = NumberOfProcessors;

    /* Return data to original layout if requested. */

    if (TransposeOnCompletion) {
      //      fprintf(stderr, "FFT(%" ISYM"): Transpose on Completion\n", MyProcessorNumber);
      if (CommunicationTranspose(*OutRegion, NumberOfProcessors, InRegion, NumberOfInRegions,
                                 ((Rank > 1) ? TRANSPOSE_REVERSE : NORMAL_ORDER)) == FAIL) {
        ENZO_FAIL("Error in CommunicationTranspose.\n");
      }
      *OutRegion = InRegion;
      *NumberOfOutRegions = NumberOfInRegions;
    }

  }  // end: if (direction == FFT_FORWARD)

  /* -------------------------------------- */

  if (direction == FFT_INVERSE) {
    /* Tranpose from original layout to strip0/1 (if necessary). */

    if (TransposeOnCompletion) {
      //      fprintf(stderr, "FFT(%" ISYM"): Transpose on Start\n", MyProcessorNumber);
      if (CommunicationTranspose(InRegion, NumberOfInRegions, ((Rank > 1) ? strip0 : strip1),
                                 NumberOfProcessors,
                                 ((Rank > 1) ? TRANSPOSE_FORWARD : NORMAL_ORDER)) == FAIL) {
        ENZO_FAIL("Error in CommunicationTranspose.\n");
      }
    } else {
      /* Otherwise the data has been preserved in OutRegion, use that. */

      if (Rank > 1) {
        delete[] strip0;
        strip0 = *OutRegion;
      } else {
        delete[] strip1;
        strip1 = *OutRegion;
      }
    }

    if (Rank > 1) {
      /* FFT last dim (complex to complex). */

      RunPencilComplexFFT(strip0[MyProcessorNumber], Rank, LastIndex, direction);

      /* Transpose to striped0 regions (reverse order within blocks). */

      if (CommunicationTranspose(strip0, NumberOfProcessors, strip1, NumberOfProcessors,
                                 TRANSPOSE_REVERSE) == FAIL) {
        ENZO_FAIL("Error in CommunicationTranspose (reverse).\n");
      }

    }  // end: if (Rank > 1)

    /* FFT all dims except last (real to complex). */

    RunSliceRealToComplexFFT(strip1[MyProcessorNumber], Rank, LastIndex, direction);

    /* Copy initial regions to striped1 regions. */

    if (CommunicationTranspose(strip1, NumberOfProcessors, InRegion, NumberOfInRegions,
                               NORMAL_ORDER) == FAIL) {
      ENZO_FAIL("Error in CommunicationTranspose.\n");
    }
    *OutRegion = InRegion;
    *NumberOfOutRegions = NumberOfProcessors;

  }  // End: if (direction == FFT_INVERSE)

  /* Clean up. */

  if (*OutRegion != strip1)
    delete[] strip1;
  if (*OutRegion != strip0)

    delete[] strip0;

  PrintMemoryUsage("Exit FFT");

  return SUCCESS;
}
