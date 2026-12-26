/***********************************************************************
/
/  GRID CLASS (FLAG CELLS TO BE REFINED BY MASS)
/
/  written by: Greg Bryan
/  date:       November, 1994
/  modified1:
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

int FindField(int f, int farray[], int n);

// Flags cells whose baryon (CellFlaggingMethod == 2) or particle (== 4) mass exceeds
// MinimumMassForRefinement[method] * RefineBy^(level * exponent) (0 for ProblemType == 28; code
// mass units). RestrictFlag != 0 clears existing flags that fail the threshold rather than
// incrementing FlaggingField. Uses a GPU parallel_reduce_sum fast path for baryon mass when
// gpu_active() and MassFlaggingField == NULL; otherwise consumes and frees MassFlaggingField
// or ParticleMassFlaggingField on host and returns the flagged cell count (or -1 on error).
int grid::FlagCellsToBeRefinedByMass(int level, int method, int RestrictFlag) {
  /* Return if this grid is not on this processor. */

  if (MyProcessorNumber != ProcessorNumber)
    return SUCCESS;

  /* error check */

  int ThisFlaggingMethod = CellFlaggingMethod[method];

  if (FlaggingField == NULL) {
    enzo::print(stderr, "Flagging Field is undefined.\n");
    return -1;
  }

  /* compute size */

  int i, size = 1;
  for (int dim = 0; dim < GridRank; dim++)
    size *= GridDimension[dim];

  /* Compute the ModifiedMinimumMass */

  Real ModifiedMinimumMassForRefinement =
      MinimumMassForRefinement[method] *
      enzo::pow(RefineBy, level * MinimumMassForRefinementLevelExponent[method]);
  if (ProblemType == 28)
    ModifiedMinimumMassForRefinement = 0;

  /* Direct device fast path for Method 2 (baryon mass) when MassFlaggingField is omitted. */
  if (enzo::target::gpu_active() && !enzo_omp::in_parallel() && ThisFlaggingMethod == 2 &&
      MassFlaggingField == NULL && NumberOfBaryonFields > 0) {
    const int DensField = FindField(Density, FieldType, NumberOfBaryonFields);
    if (DensField < 0) {
      ENZO_FAIL("Cannot find density.\n");
    }
    Real CellVolume = Real(1.0);
    for (int dim = 0; dim < GridRank; dim++)
      CellVolume *= static_cast<Real>(CellWidth[dim][0]);

    this->RequireOnDevice(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
    this->RequireOnDevice(enzo::target::kFlagging, enzo::target::AccessMode::kReadWrite);
    const Real *d_rho =
        this->GetDeviceBaryonSlab() + static_cast<std::size_t>(DensField) *
                                          static_cast<std::size_t>(this->GetBaryonFieldStride());
    int *d_flag = this->GetDeviceFlaggingField();
    const Real thresh = ModifiedMinimumMassForRefinement;
    const bool restrict_flag = (RestrictFlag != 0);
    // Evaluate rho * dV > thresh on GPU and return the global flagged cell count directly.
    enzo::exec::ExecPolicy pol;
    pol.allow_gpu = true;
    const int NumberOfFlaggedCells =
        enzo::exec::parallel_reduce_sum<int>(size, int(0), pol, [=](int idx) -> int {
          const bool over = (d_rho[idx] * CellVolume > thresh);
          if (restrict_flag) {
            d_flag[idx] = (over && (d_flag[idx] > 0)) ? 1 : 0;
          } else if (over) {
            d_flag[idx] += 1;
          }
          return (d_flag[idx] > 0) ? int(1) : int(0);
        });
    return NumberOfFlaggedCells;
  }

  if (MassFlaggingField == NULL && ThisFlaggingMethod == 2) {
    enzo::print(stderr, "Mass Flagging Field is undefined.\n");
    return -1;
  }

  if (ParticleMassFlaggingField == NULL && ThisFlaggingMethod == 4) {
    enzo::print(stderr, "Mass Flagging Field is undefined.\n");
    return -1;
  }

  if (enzo::target::gpu_active()) {
    this->RequireOnHost(enzo::target::kFlagging, enzo::target::AccessMode::kReadWrite);
  }

  /* Flag points */

  Real *ffield;
  if (ThisFlaggingMethod == 2)
    ffield = MassFlaggingField;
  else if (ThisFlaggingMethod == 4)
    ffield = ParticleMassFlaggingField;
  else {
    ENZO_VFAIL("Unrecognized mass refinement flagging method ({})\n", method)
  }

  /* If RestrictFlag is true, then cells will only be flagged if they
     are flagged by mass.  This happens when using must-refine
     particles and must happen after all of the other flagging
     methods. */

  if (RestrictFlag) {
    for (i = 0; i < size; i++)
      FlaggingField[i] =
          ((ffield[i] > ModifiedMinimumMassForRefinement) && (FlaggingField[i] > 0)) ? 1 : 0;
  } else {
    for (i = 0; i < size; i++)
      FlaggingField[i] += (ffield[i] > ModifiedMinimumMassForRefinement) ? 1 : 0;
  }

  /* Count number of flagged Cells. */

  int NumberOfFlaggedCells = 0;
  for (i = 0; i < size; i++)
    if (FlaggingField[i] > 0)
      NumberOfFlaggedCells++;

  /* remove MassFlaggingField. */

  if (ThisFlaggingMethod == 2) {
    delete[] MassFlaggingField;
    MassFlaggingField = NULL;
  } else if (ThisFlaggingMethod == 4) {
    delete[] ParticleMassFlaggingField;
    ParticleMassFlaggingField = NULL;
  }

  return NumberOfFlaggedCells;
}
