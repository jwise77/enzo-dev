/***********************************************************************
/
/  GRID CLASS (FLAG CELLS TO BE REFINED BY SLOPE)
/
/  written by: Greg Bryan
/  date:       November, 1994
/  modified1:  Alexei Kritsuk, Feb. 2005. Fixed a bug by adding the second
/                              fabs() at around L107. Added a switch on
/                              ProblemType.
/  modified2:  Brian O'Shea, May 2006.  Changed problemtype 30 to just refine
/                              on Density and TotalEnergy (as suggested by 
/                              Alexei Kritsuk).  This is for supernovae.
/
/  PURPOSE:
/
/  RETURNS:
/    number of flagged cells, or -1 on failure
/
************************************************************************/

#include <stdio.h>
#include <math.h>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "EnzoExec.h"
#include "EnzoOpenMP.h"
#include "EnzoTarget.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"

namespace {

struct SlopeFieldList {
  int count = 0;
  int field_idx[MAX_NUMBER_OF_BARYON_FIELDS];
  Real min_slope[MAX_NUMBER_OF_BARYON_FIELDS];
};

}  // namespace

// Purpose:
//   Flags active AMR grid cells where the normalized centered spatial slope of selected baryon
//   fields exceeds refinement thresholds.
//
// Physics & Discretization:
//   For each active dimension (GridDimension[d] > 1) and selected baryon field f, computes
//   0.5 * |f(i + off) - f(i - off)| / max(|f(i)|, tiny_number) and flags cells exceeding
//   min_slope. Restricts checked fields for ProblemType 6 (1 field) and 7, 11, 30 (2 fields);
//   otherwise checks all fields against MinimumSlopeForRefinement[0] when
//   SlopeFlaggingFields[0] == INT_UNDEFINED or the configured SlopeFlaggingFields entries.
//
// Algorithm Steps:
//   Step 1: Validate locality and FlaggingField, normalize unused dimensions to 1, and build
//           the active (field_idx, min_slope) list (SlopeFieldList).
//   Step 2: Select GPU or host execution path and ensure baryon slab and FlaggingField
//           residency in the target memory space.
//   Step 3: Execute the fused 1D active-cell slope kernel (parallel_for_1d) and reduce total
//           flagged cell count (parallel_reduce_sum) when slab storage is available.
//   Step 4: Fall back to dimension-by-dimension host loops for non-slab legacy grids and return
//           total flagged cells.
//
// Residency & Invariants:
//   Executes on GPU via enzo::exec when gpu_active() && !enzo_omp::in_parallel() using device
//   baryon slab and device FlaggingField, or on host otherwise. FlaggingField is incremented per
//   threshold crossing and counted as (flag > 0) over all size cells (including ghosts).
int grid::FlagCellsToBeRefinedBySlope() {
  // Step 1: Return early if non-local, validate FlaggingField, and build SlopeFieldList.
  if (MyProcessorNumber != ProcessorNumber)
    return SUCCESS;

  if (FlaggingField == NULL) {
    enzo::print(stderr, "Flagging Field is undefined.\n");
    return -1;
  }

  for (int dim = GridRank; dim < 3; dim++) {
    GridDimension[dim] = 1;
    GridStartIndex[dim] = 0;
    GridEndIndex[dim] = 0;
  }

  const int d0 = GridDimension[0];
  const int d1 = GridDimension[1];
  const int d2 = GridDimension[2];
  const int s0 = GridStartIndex[0];
  const int s1 = GridStartIndex[1];
  const int s2 = GridStartIndex[2];
  const int e0 = GridEndIndex[0];
  const int e1 = GridEndIndex[1];
  const int e2 = GridEndIndex[2];
  const int size = d0 * d1 * d2;

  int NumberOfFields = NumberOfBaryonFields;
  if (ProblemType == 6)
    NumberOfFields = 1;  // Implosion (AK)
  if (ProblemType == 7)
    NumberOfFields = 2;  // SedovBlast (AK)
  if (ProblemType == 11)
    NumberOfFields = 2;  // RadiatingShock (BWO)
  if (ProblemType == 30)
    NumberOfFields = 2;  // Cosmology (BWO 23 May 2006)

  SlopeFieldList flist{};
  for (int field = 0; field < NumberOfFields; field++) {
    bool doField = false;
    Real min_s = Real(0.0);
    if (SlopeFlaggingFields[0] == INT_UNDEFINED) {
      min_s = MinimumSlopeForRefinement[0];
      doField = true;
    } else {
      for (int g = 0; g < MAX_FLAGGING_METHODS; g++) {
        if (SlopeFlaggingFields[g] == FieldType[field]) {
          min_s = MinimumSlopeForRefinement[g];
          doField = true;
        }
      }
    }
    if (doField) {
      flist.field_idx[flist.count] = field;
      flist.min_slope[flist.count] = min_s;
      flist.count++;
    }
  }

  // Step 2: Select GPU vs. host execution path and synchronize baryon/flagging residency.
  const bool use_gpu = enzo::target::gpu_active() && !enzo_omp::in_parallel();
  const Real *bslab = nullptr;
  int *flag_ptr = nullptr;
  int fstride = 0;
  if (use_gpu) {
    this->RequireOnDevice(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
    this->RequireOnDevice(enzo::target::kFlagging, enzo::target::AccessMode::kReadWrite);
    bslab = this->GetDeviceBaryonSlab();
    flag_ptr = this->GetDeviceFlaggingField();
    fstride = this->GetBaryonFieldStride();
  } else {
    if (enzo::target::gpu_active()) {
      this->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
      this->RequireOnHost(enzo::target::kFlagging, enzo::target::AccessMode::kReadWrite);
    }
    bslab = this->GetBaryonSlabHost();
    flag_ptr = FlaggingField;
    fstride = this->GetBaryonFieldStride();
  }

  const int rank = GridRank;
  const Real tiny_v = static_cast<Real>(tiny_number);

  // Step 3: Run fused active-cell slope kernel and reduction on SoA slab storage.
  if (bslab != nullptr && flag_ptr != nullptr && fstride > 0) {
    enzo::exec::ExecPolicy pol;
    pol.allow_gpu = use_gpu;
    const int nx = e0 - s0 + 1;
    const int ny = e1 - s1 + 1;
    const int nz = e2 - s2 + 1;
    const int active_plane = nx * ny;
    const int active_n = active_plane * nz;
    const int off0 = 1;
    const int off1 = d0;
    const int off2 = d0 * d1;
    if (flist.count > 0 && active_n > 0) {
      // Map flat active-cell index aidx -> (i, j, k) and fuse axis/field checks in registers
      // with a single FlaggingField write per cell across SoA field slabs.
      enzo::exec::parallel_for_1d(active_n, pol, [=](int aidx) {
        const int kk = aidx / active_plane;
        const int rem = aidx - kk * active_plane;
        const int jj = rem / nx;
        const int ii = rem - jj * nx;
        const int i = s0 + ii;
        const int j = s1 + jj;
        const int k = s2 + kk;
        const std::size_t idx = static_cast<std::size_t>(i) + static_cast<std::size_t>(j) * d0 +
                                static_cast<std::size_t>(k) * d0 * d1;
        int add_flags = 0;
        for (int d = 0; d < rank; ++d) {
          const int dim_len = (d == 0) ? d0 : ((d == 1) ? d1 : d2);
          if (dim_len <= 1)
            continue;
          const std::size_t off =
              static_cast<std::size_t>((d == 0) ? off0 : ((d == 1) ? off1 : off2));
          for (int fi = 0; fi < flist.count; ++fi) {
            const Real *fp = bslab + static_cast<std::size_t>(flist.field_idx[fi]) *
                                         static_cast<std::size_t>(fstride);
            const Real denom = enzo::max(enzo::abs(fp[idx]), tiny_v);
            const Real slope = Real(0.5) * enzo::abs((fp[idx + off] - fp[idx - off]) / denom);
            if (slope > flist.min_slope[fi]) {
              add_flags++;
            }
          }
        }
        if (add_flags > 0) {
          flag_ptr[idx] += add_flags;
        }
      });
    }

    // Reduce flagged cell count over all size cells (including ghosts) to match legacy behavior.
    const int NumberOfFlaggedCells = enzo::exec::parallel_reduce_sum<int>(
        size, int(0), pol, [=](int idx) -> int { return (flag_ptr[idx] > 0) ? int(1) : int(0); });
    return NumberOfFlaggedCells;
  }

  // Step 4: Fallback for non-slab legacy host grids (fused without TempBuffer).
  if (use_gpu) {
    this->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
    this->RequireOnHost(enzo::target::kFlagging, enzo::target::AccessMode::kReadWrite);
  }
  for (int dim = 0; dim < GridRank; dim++) {
    if (GridDimension[dim] > 1) {
      const int off = (dim == 0) ? 1 : ((dim == 1) ? d0 : d0 * d1);
      for (int fi = 0; fi < flist.count; ++fi) {
        const Real *fp = BaryonField[flist.field_idx[fi]];
        const Real min_s = flist.min_slope[fi];
        for (int k = s2; k <= e2; k++)
          for (int j = s1; j <= e1; j++)
            for (int i = s0; i <= e0; i++) {
              const int idx = i + j * d0 + k * d1 * d0;
              const Real slope = Real(0.5) * enzo::abs((fp[idx + off] - fp[idx - off]) /
                                                       enzo::max(enzo::abs(fp[idx]), tiny_v));
              if (slope > min_s)
                FlaggingField[idx] += 1;
            }
      }
    }
  }

  int NumberOfFlaggedCells = 0;
  for (int i = 0; i < size; i++)
    if (FlaggingField[i] > 0)
      NumberOfFlaggedCells++;

  return NumberOfFlaggedCells;
}
