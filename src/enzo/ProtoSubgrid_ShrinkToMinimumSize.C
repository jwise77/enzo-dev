/***********************************************************************
/
/  PROTOSUBGRID CLASS (SHRINK FLAGGING CELL COVERAGE TO MINIMUM POSSIBLE)
/
/  written by: Greg Bryan
/  date:       October, 1995
/  modified1:
/
/  PURPOSE:
/
************************************************************************/

#include <stdio.h>
#include <string.h>
#include <vector>
#include "ErrorExceptions.h"
#include "EnzoOpenMP.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "ProtoSubgrid.h"

extern "C" void FORTRAN_NAME(copy3dint)(int *source, int *dest, int *sdim1, int *sdim2, int *sdim3,
                                        int *ddim1, int *ddim2, int *ddim3, int *sstart1,
                                        int *sstart2, int *sstart3, int *dstart1, int *dstart2,
                                        int *dststart3);

// =======================================================================
// Purpose:
//   Shrinks a ProtoSubgrid's axis-aligned bounding box to the tightest
//   extent enclosing all nonzero flagged cells during Berger-Rigoutsos
//   AMR subgrid generation (IdentifyNewSubgridsBySignature).
//
// Discretization & Units:
//   Projects GridFlaggingField onto 1D Signature[0..GridRank-1] arrays,
//   scans from both ends of each axis for the first and last nonzero entry,
//   and crops GridFlaggingField, Signature slices, StartIndex/EndIndex
//   (parent-grid cell indices), and GridLeftEdge/GridRightEdge (code length
//   units) whenever any axis shrinks.
//
// Algorithm Steps:
//   1. Compute missing 1D Signature projections (single fused 3D pass with
//      optional OpenMP reduction, or ComputeSignature fallback for 1D/2D).
//   2. Scan each axis's Signature from both ends to locate tightest Start
//      and End bounds and detect whether shrinking is needed (MoveFlag).
//   3. If MoveFlag is set, copy the cropped GridFlaggingField sub-box,
//      shift Signature arrays, and update GridDimension and physical edges.
//
// MPI / OpenMP Invariants:
//   Operates locally on the calling MPI rank. Uses an OpenMP parallel loop
//   over z-planes only for 3D grids with >= 131,072 cells, d2 >= 4, and
//   !omp_in_parallel(), accumulating into thread-local tl0/tl1 buffers
//   before deterministic thread-order reduction into Signature[0..1].
// =======================================================================
int ProtoSubgrid::ShrinkToMinimumSize() {
  int dim, i, MoveFlag = FALSE, NewGridDim[MAX_DIMENSION], Start[MAX_DIMENSION], End[MAX_DIMENSION];
  FLOAT CellWidth;

  // Step 1: Compute all missing 3D signatures in a single cache-friendly
  // pass instead of 3 separate Fortran project() passes over GridFlaggingField.
  if (GridRank == 3 && (Signature[0] == NULL || Signature[1] == NULL || Signature[2] == NULL)) {
    const int d0 = GridDimension[0];
    const int d1 = GridDimension[1];
    const int d2 = GridDimension[2];
    const bool need0 = (Signature[0] == NULL);
    const bool need1 = (Signature[1] == NULL);
    const bool need2 = (Signature[2] == NULL);
    if (need0) {
      Signature[0] = new int[d0];
      memset(Signature[0], 0, static_cast<size_t>(d0) * sizeof(int));
    }
    if (need1) {
      Signature[1] = new int[d1];
      memset(Signature[1], 0, static_cast<size_t>(d1) * sizeof(int));
    }
    if (need2) {
      Signature[2] = new int[d2];
      memset(Signature[2], 0, static_cast<size_t>(d2) * sizeof(int));
    }
    enzo::RestrictPtr<const int> flg = GridFlaggingField;
    enzo::RestrictPtr<int> s0 = Signature[0];
    enzo::RestrictPtr<int> s1 = Signature[1];
    enzo::RestrictPtr<int> s2 = Signature[2];
#ifdef _OPENMP
    // Parallelize over z-planes above 131,072 cells using thread-local x/y
    // buffers (tl0/tl1) to avoid atomic contention on Signature[0..1].
    const size_t total =
        static_cast<size_t>(d0) * static_cast<size_t>(d1) * static_cast<size_t>(d2);
    const int nt = (total >= 131072u && !omp_in_parallel()) ? enzo_omp::max_threads() : 1;
    if (nt > 1 && d2 >= 4) {
      std::vector<int> tl0(need0 ? static_cast<size_t>(nt) * static_cast<size_t>(d0) : 1u, 0);
      std::vector<int> tl1(need1 ? static_cast<size_t>(nt) * static_cast<size_t>(d1) : 1u, 0);
      int actual_nt = 1;
#pragma omp parallel num_threads(nt)
      {
        const int tid = omp_get_thread_num();
        const int nthr = omp_get_num_threads();
        if (tid == 0) {
          actual_nt = nthr;
        }
        int *l0 = need0 ? (tl0.data() + static_cast<size_t>(tid) * static_cast<size_t>(d0)) : NULL;
        int *l1 = need1 ? (tl1.data() + static_cast<size_t>(tid) * static_cast<size_t>(d1)) : NULL;
        // Each k-slice writes disjoint s2[k] directly while accumulating x/y
        // flags into thread-local l0/l1.
#pragma omp for schedule(static)
        for (int k = 0; k < d2; ++k) {
          int k_sum = 0;
          const size_t k_off =
              static_cast<size_t>(k) * static_cast<size_t>(d1) * static_cast<size_t>(d0);
          for (int j = 0; j < d1; ++j) {
            const int *row = flg + k_off + static_cast<size_t>(j) * static_cast<size_t>(d0);
            int j_sum = 0;
            // Deterministically merge per-thread x and y projections in ascending thread order.
            if (need0) {
              for (int ii = 0; ii < d0; ++ii) {
                const int v = (row[ii] != 0) ? 1 : 0;
                l0[ii] += v;
                j_sum += v;
              }
            } else {
              for (int ii = 0; ii < d0; ++ii) {
                j_sum += (row[ii] != 0) ? 1 : 0;
              }
            }
            if (need1) {
              l1[j] += j_sum;
            }
            k_sum += j_sum;
          }
          if (need2) {
            s2[k] = k_sum;
          }
        }
      }
      // Deterministically merge per-thread x and y projections in ascending thread order.
      if (need0) {
        for (int t = 0; t < actual_nt; ++t) {
          const int *l0 = tl0.data() + static_cast<size_t>(t) * static_cast<size_t>(d0);
          for (int ii = 0; ii < d0; ++ii) {
            s0[ii] += l0[ii];
          }
        }
      }
      if (need1) {
        for (int t = 0; t < actual_nt; ++t) {
          const int *l1 = tl1.data() + static_cast<size_t>(t) * static_cast<size_t>(d1);
          for (int j = 0; j < d1; ++j) {
            s1[j] += l1[j];
          }
        }
      }
    } else
#endif
    {
      // Serial single-pass 3D projection when OpenMP is inactive or grid is small.
      for (int k = 0; k < d2; ++k) {
        int k_sum = 0;
        const size_t k_off =
            static_cast<size_t>(k) * static_cast<size_t>(d1) * static_cast<size_t>(d0);
        for (int j = 0; j < d1; ++j) {
          const int *row = flg + k_off + static_cast<size_t>(j) * static_cast<size_t>(d0);
          int j_sum = 0;
          // Deterministically merge per-thread x and y projections in ascending thread order.
          if (need0) {
            for (int ii = 0; ii < d0; ++ii) {
              const int v = (row[ii] != 0) ? 1 : 0;
              s0[ii] += v;
              j_sum += v;
            }
          } else {
            for (int ii = 0; ii < d0; ++ii) {
              j_sum += (row[ii] != 0) ? 1 : 0;
            }
          }
          if (need1) {
            s1[j] += j_sum;
          }
          k_sum += j_sum;
        }
        if (need2) {
          s2[k] = k_sum;
        }
      }
    }
  } else {
    for (dim = 0; dim < GridRank; dim++)
      this->ComputeSignature(dim);
  }

  // Step 2: Initialize bounds and scan each Signature from both ends for
  // the first and last nonzero flagged plane.

  for (dim = 0; dim < MAX_DIMENSION; dim++) {
    Start[dim] = 0;
    End[dim] = 0;
  }

  for (dim = 0; dim < GridRank; dim++) {
    /* Look for the start. */

    i = 0;
    while (i < GridDimension[dim] && Signature[dim][i] == 0)
      i++;
    if (i != 0)
      MoveFlag = TRUE;
    Start[dim] = i + StartIndex[dim];

    if (i == GridDimension[dim]) {
      ENZO_FAIL("No flagged cells in ProtoSubgrid!");
    }

    /* Look for the end. */

    i = GridDimension[dim] - 1;
    while (i >= 0 && Signature[dim][i] == 0)
      i--;
    End[dim] = i + StartIndex[dim];
    if (i != GridDimension[dim] - 1)
      MoveFlag = TRUE;
  }

  // Step 3: Crop GridFlaggingField, shift Signature slices, and update bounds
  // if any axis shrank.

  if (MoveFlag) {
    int size = 1;
    for (dim = 0; dim < MAX_DIMENSION; dim++) {
      NewGridDim[dim] = End[dim] - Start[dim] + 1;
      size *= NewGridDim[dim];
    }

    /*
    if (debug)
      printf("Shrinking from %" ISYM" %" ISYM" %" ISYM" to %" ISYM" %" ISYM" %" ISYM"\n",
       GridDimension[0], GridDimension[1], GridDimension[2],
       NewGridDim[0], NewGridDim[1], NewGridDim[2]); */

    /* Create new buffer and copy selected region of the GridFlaggingField. */

    int *TempBuffer = new int[size];

    FORTRAN_NAME(copy3dint)(GridFlaggingField, TempBuffer, GridDimension, GridDimension + 1,
                            GridDimension + 2, NewGridDim, NewGridDim + 1, NewGridDim + 2,
                            StartIndex, StartIndex + 1, StartIndex + 2, Start, Start + 1,
                            Start + 2);

    /* Delete old field and put new field in it's place. */

    delete[] GridFlaggingField;
    GridFlaggingField = TempBuffer;

    /* Copy valid parts of the Signatures. */

    for (dim = 0; dim < GridRank; dim++)
      if (StartIndex[dim] != Start[dim])
        for (i = 0; i < NewGridDim[dim]; i++)
          Signature[dim][i] = Signature[dim][i + Start[dim] - StartIndex[dim]];

    /* Set new index information. */

    for (dim = 0; dim < GridRank; dim++) {
      CellWidth = (GridRightEdge[dim] - GridLeftEdge[dim]) / FLOAT(GridDimension[dim]);
      GridDimension[dim] = NewGridDim[dim];
      GridLeftEdge[dim] = GridLeftEdge[dim] + FLOAT(Start[dim] - StartIndex[dim]) * CellWidth;
      GridRightEdge[dim] = GridLeftEdge[dim] + FLOAT(GridDimension[dim]) * CellWidth;
      StartIndex[dim] = Start[dim];
      EndIndex[dim] = End[dim];
    }
  }

  return SUCCESS;
}
