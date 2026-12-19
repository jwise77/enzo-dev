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
  Eint count = 0;
  Eint field_idx[MAX_NUMBER_OF_BARYON_FIELDS];
  Real min_slope[MAX_NUMBER_OF_BARYON_FIELDS];
};

}  // namespace

Eint grid::FlagCellsToBeRefinedBySlope() {
  /* Return if this grid is not on this processor. */

  if (MyProcessorNumber != ProcessorNumber)
    return SUCCESS;

  if (FlaggingField == NULL) {
    enzo::print(stderr, "Flagging Field is undefined.\n");
    return -1;
  }

  for (Eint dim = GridRank; dim < 3; dim++) {
    GridDimension[dim] = 1;
    GridStartIndex[dim] = 0;
    GridEndIndex[dim] = 0;
  }

  const Eint d0 = GridDimension[0];
  const Eint d1 = GridDimension[1];
  const Eint d2 = GridDimension[2];
  const Eint s0 = GridStartIndex[0];
  const Eint s1 = GridStartIndex[1];
  const Eint s2 = GridStartIndex[2];
  const Eint e0 = GridEndIndex[0];
  const Eint e1 = GridEndIndex[1];
  const Eint e2 = GridEndIndex[2];
  const Eint size = d0 * d1 * d2;

  Eint NumberOfFields = NumberOfBaryonFields;
  if (ProblemType == 6)
    NumberOfFields = 1;  // Implosion (AK)
  if (ProblemType == 7)
    NumberOfFields = 2;  // SedovBlast (AK)
  if (ProblemType == 11)
    NumberOfFields = 2;  // RadiatingShock (BWO)
  if (ProblemType == 30)
    NumberOfFields = 2;  // Cosmology (BWO 23 May 2006)

  SlopeFieldList flist{};
  for (Eint field = 0; field < NumberOfFields; field++) {
    bool doField = false;
    Real min_s = Real(0.0);
    if (SlopeFlaggingFields[0] == INT_UNDEFINED) {
      min_s = MinimumSlopeForRefinement[0];
      doField = true;
    } else {
      for (Eint g = 0; g < MAX_FLAGGING_METHODS; g++) {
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

  const bool use_gpu = enzo::target::gpu_active() && !enzo_omp::in_parallel();
  const Real *bslab = nullptr;
  Eint *flag_ptr = nullptr;
  Eint fstride = 0;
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

  const Eint rank = GridRank;
  const Real tiny_v = static_cast<Real>(tiny_number);

  if (bslab != nullptr && flag_ptr != nullptr && fstride > 0) {
    enzo::exec::ExecPolicy pol;
    pol.allow_gpu = use_gpu;
    const Eint nx = e0 - s0 + 1;
    const Eint ny = e1 - s1 + 1;
    const Eint nz = e2 - s2 + 1;
    const Eint active_plane = nx * ny;
    const Eint active_n = active_plane * nz;
    const Eint off0 = 1;
    const Eint off1 = d0;
    const Eint off2 = d0 * d1;
    if (flist.count > 0 && active_n > 0) {
      enzo::exec::parallel_for_1d(active_n, pol, [=](Eint aidx) {
        const Eint kk = aidx / active_plane;
        const Eint rem = aidx - kk * active_plane;
        const Eint jj = rem / nx;
        const Eint ii = rem - jj * nx;
        const Eint i = s0 + ii;
        const Eint j = s1 + jj;
        const Eint k = s2 + kk;
        const std::size_t idx = static_cast<std::size_t>(i) + static_cast<std::size_t>(j) * d0 +
                                static_cast<std::size_t>(k) * d0 * d1;
        Eint add_flags = 0;
        for (Eint d = 0; d < rank; ++d) {
          const Eint dim_len = (d == 0) ? d0 : ((d == 1) ? d1 : d2);
          if (dim_len <= 1)
            continue;
          const std::size_t off =
              static_cast<std::size_t>((d == 0) ? off0 : ((d == 1) ? off1 : off2));
          for (Eint fi = 0; fi < flist.count; ++fi) {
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

    const Eint NumberOfFlaggedCells = enzo::exec::parallel_reduce_sum<Eint>(
        size, Eint(0), pol,
        [=](Eint idx) -> Eint { return (flag_ptr[idx] > 0) ? Eint(1) : Eint(0); });
    return NumberOfFlaggedCells;
  }

  /* Fallback for non-slab legacy host grids (still fused without TempBuffer). */
  if (use_gpu) {
    this->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
    this->RequireOnHost(enzo::target::kFlagging, enzo::target::AccessMode::kReadWrite);
  }
  for (Eint dim = 0; dim < GridRank; dim++) {
    if (GridDimension[dim] > 1) {
      const Eint off = (dim == 0) ? 1 : ((dim == 1) ? d0 : d0 * d1);
      for (Eint fi = 0; fi < flist.count; ++fi) {
        const Real *fp = BaryonField[flist.field_idx[fi]];
        const Real min_s = flist.min_slope[fi];
        for (Eint k = s2; k <= e2; k++)
          for (Eint j = s1; j <= e1; j++)
            for (Eint i = s0; i <= e0; i++) {
              const Eint idx = i + j * d0 + k * d1 * d0;
              const Real slope = Real(0.5) * enzo::abs((fp[idx + off] - fp[idx - off]) /
                                                       enzo::max(enzo::abs(fp[idx]), tiny_v));
              if (slope > min_s)
                FlaggingField[idx] += 1;
            }
      }
    }
  }

  Eint NumberOfFlaggedCells = 0;
  for (Eint i = 0; i < size; i++)
    if (FlaggingField[i] > 0)
      NumberOfFlaggedCells++;

  return NumberOfFlaggedCells;
}
