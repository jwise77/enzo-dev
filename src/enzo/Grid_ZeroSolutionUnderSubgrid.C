/***********************************************************************
/
/  GRID CLASS (ZERO THE SOLUTION VECTOR UNDER THE SUBGRID SPECIFIED)
/
/  written by: Greg Bryan
/  date:       February, 1996
/  modified1:
/
/  PURPOSE:
/
/
************************************************************************/

#include <stdio.h>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "EnzoExec.h"
#include "EnzoTarget.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"

/* function prototypes */

Eint grid::ZeroSolutionUnderSubgrid(grid *Subgrid, Eint FieldsToZero, Real Value,
                                    Eint AllProcessors, Eint IncludeGhostZones) {
  /* Return if this grid is not on this processor. */
  //  printf("Valeu:%f\n", Value);
  if (AllProcessors == FALSE)
    if (MyProcessorNumber != ProcessorNumber)
      return SUCCESS;

  /* declarations */

  Eint i, j, k, dim, field, index;
  Eint SubgridStart[MAX_DIMENSION], SubgridEnd[MAX_DIMENSION];

  /* If FieldsToZero is ZERO_UNDER_SUBGRID_FIELD, and Subgrid is NULL,
     initialize the under subgrid fields (which is the next unused
     BaryonField even though this pretty much a dumb thing to do). */

  if (FieldsToZero == ZERO_UNDER_SUBGRID_FIELD && Subgrid == NULL) {
    //    printf("ZeroSUS - ZERO_UNDER_SUBGRID_FIELD && Subgrid == NULL\n");

    Eint size = 1;
    for (dim = 0; dim < MAX_DIMENSION; dim++)
      size *= GridDimension[dim];

    this->FreeBaryonFieldSlot(NumberOfBaryonFields);

    const Eint slab_size = size;
    if ((Unigrid == 1) &&
        ((ProblemType == 30) || (ProblemType == 60) || (ProblemType >= 400)))  //AK
    {
      enzo::print("ZeroSUS - ZERO_UNDER_SUBGRID_FIELD && Subgrid == NULL\n");
      enzo::print("ZeroSUS - Unigrid: {}\n", Unigrid);
      enzo::print("ZeroSUS - ProblemType: {}\n", ProblemType);
      enzo::print("ZeroSUS - NumberOfBaryonFields: {}\n", NumberOfBaryonFields);
      enzo::print("ZeroSUS - Zero field size: {}\n", (Eint)(size * sizeof(Real)));
      enzo::print("ZeroSUS - CAUTION - allocating bogus BaryonField size = 1\n");
      size = 1;
    }

    if (NumberOfBaryonFields > 0) {
      this->EnsureBaryonSlabCapacity(NumberOfBaryonFields + 1, slab_size, NumberOfBaryonFields);
      for (i = 0; i < slab_size; i++)
        BaryonField[NumberOfBaryonFields][i] = 0.0;
    } else {
      this->EnsureBaryonSlabCapacity(1, size, 0);
      for (i = 0; i < size; i++)
        BaryonField[0][i] = 0.0;
    }
    return SUCCESS;
  }

  //  printf("ZeroSUS - Subgrid not NULL\n");

  for (dim = 0; dim < MAX_DIMENSION; dim++) {
    SubgridStart[dim] = 0;
    SubgridEnd[dim] = 0;
  }

  /* Compute start and stop indices of the active region of the subgrid
     within this grid (and check to make sure subgrid is within this grid). */

  FLOAT Left, Right;
  Eint NumberOfGhostZones;

  for (dim = 0; dim < GridRank; dim++) {
    if (IncludeGhostZones == FALSE) {
      if (Subgrid->GridRightEdge[dim] <= GridLeftEdge[dim] ||
          Subgrid->GridLeftEdge[dim] >= GridRightEdge[dim])
        return SUCCESS;

      SubgridStart[dim] =
          enzo::nint((Subgrid->GridLeftEdge[dim] - GridLeftEdge[dim]) / CellWidth[dim][0]) +
          GridStartIndex[dim];
      SubgridEnd[dim] =
          enzo::nint((Subgrid->GridRightEdge[dim] - GridLeftEdge[dim]) / CellWidth[dim][0]) +
          GridStartIndex[dim] - 1;

      SubgridStart[dim] = enzo::max(SubgridStart[dim], GridStartIndex[dim]);
      SubgridEnd[dim] = enzo::min(SubgridEnd[dim], GridEndIndex[dim]);

    }

    // Include ghost zones
    else {
      NumberOfGhostZones = GridStartIndex[dim];
      Left = GridLeftEdge[dim] - CellWidth[dim][0] * NumberOfGhostZones;
      Right = GridRightEdge[dim] + CellWidth[dim][GridDimension[dim] - 1] * NumberOfGhostZones;

      // We only want to mark where the other grids (no ghost zones)
      // overlap with this grid (including the ghost zones).

      if (Subgrid->GridRightEdge[dim] <= Left || Subgrid->GridLeftEdge[dim] >= Right)
        return SUCCESS;

      SubgridStart[dim] = enzo::nint((Subgrid->GridLeftEdge[dim] - Left) / CellWidth[dim][0]);
      SubgridEnd[dim] = enzo::nint((Subgrid->GridRightEdge[dim] - Left) / CellWidth[dim][0]) - 1;

      SubgridStart[dim] = enzo::max(SubgridStart[dim], 0);
      SubgridEnd[dim] = enzo::min(SubgridEnd[dim], GridDimension[dim] - 1);
    }

    //    printf("  ZeroSUS: %" ISYM", %" ISYM", %" ISYM"\n", dim, SubgridStart[dim], SubgridEnd[dim]);
  }

  /* Now that there is overlap, take the appropriate action. */

  if (FieldsToZero == ZERO_ALL_FIELDS) {
    //    printf("  ZeroSUS == ZERO_ALL_FIELDS\n");

    if (RandomForcing) {
      enzo::print("Forcing Fields will be modified (ZeroSUS == ZERO_ALL_FIELDS)\n");
      WARNING_MESSAGE;
    }

    /* Zero all fields in this region. */

    if (enzo::target::gpu_active() && NumberOfBaryonFields > 0) {
      this->RequireOnDevice(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
      Real *d_slab = this->GetDeviceBaryonSlab();
      const Eint fstride = this->GetBaryonFieldStride();
      const Eint gd0 = GridDimension[0], gd1 = GridDimension[1];
      const Eint s0 = SubgridStart[0], s1 = SubgridStart[1], s2 = SubgridStart[2];
      const Eint nx = SubgridEnd[0] - s0 + 1;
      const Eint ny = SubgridEnd[1] - s1 + 1;
      const Eint nz = SubgridEnd[2] - s2 + 1;
      const Eint plane = nx * ny;
      const Eint box = plane * nz;
      const Eint total = box * NumberOfBaryonFields;
      if (total > 0 && d_slab != nullptr) {
        enzo::exec::ExecPolicy pol;
        pol.allow_gpu = true;
        enzo::exec::parallel_for_1d(total, pol, [=](Eint idx) {
          const Eint f = idx / box;
          const Eint rem = idx - f * box;
          const Eint kk = rem / plane;
          const Eint rem2 = rem - kk * plane;
          const Eint jj = rem2 / nx;
          const Eint ii = rem2 - jj * nx;
          const std::size_t cell =
              (static_cast<std::size_t>(s2 + kk) * gd1 + static_cast<std::size_t>(s1 + jj)) * gd0 +
              static_cast<std::size_t>(s0 + ii);
          d_slab[static_cast<std::size_t>(f) * fstride + cell] = Real(0.0);
        });
      }
    } else {
      for (field = 0; field < NumberOfBaryonFields; field++)
        for (k = SubgridStart[2]; k <= SubgridEnd[2]; k++)
          for (j = SubgridStart[1]; j <= SubgridEnd[1]; j++) {
            index = (k * GridDimension[1] + j) * GridDimension[0];
            for (i = SubgridStart[0]; i <= SubgridEnd[0]; i++)
              BaryonField[field][index + i] = 0;
          }
    }
  } else if (FieldsToZero == ZERO_UNDER_SUBGRID_FIELD) {
    //    printf("  ZeroSUS = ZERO_UNDER_SUBGRID_FIELD\n");

    if (BaryonField[NumberOfBaryonFields] == NULL)
      ENZO_FAIL("UNDER_SUBGRID_FIELD not allocated.");

    /* Set points under this subgrid to Value (typically 1). */

    //    printf("    ZeroSUS Value = %10.4e\n", Value);

    if ((Unigrid == 1) &&
        ((ProblemType == 30) || (ProblemType == 60) || (ProblemType >= 400)))  //AK
    {
      enzo::print("    Ignoring BaryonField Assignment!\n");
    } else {
      for (k = SubgridStart[2]; k <= SubgridEnd[2]; k++)
        for (j = SubgridStart[1]; j <= SubgridEnd[1]; j++) {
          index = (k * GridDimension[1] + j) * GridDimension[0];
          for (i = SubgridStart[0]; i <= SubgridEnd[0]; i++)
            BaryonField[NumberOfBaryonFields][index + i] = Value;
        }
    }

  }

  else {
    ENZO_VFAIL("FieldsToZero = {} not recognized.\n", FieldsToZero)
  }

  return SUCCESS;
}
