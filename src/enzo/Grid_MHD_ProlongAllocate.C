/***********************************************************************
/
/  GRID CLASS (ALLOCATES FIELDS FOR DERIVATIVES)
/
/  written by: David Collins
/  date:       2004-2013
/  modified1:
/
/  PURPOSE:  Allocates fields for use in the divergence free interpolation
/            needed for MHDCT.  
/
/  RETURNS:
/    SUCCESS or FAIL
/
************************************************************************/

#include "preincludes.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "fortran.def"
#include "Hierarchy.h"
#include "LevelHierarchy.h"

// Verify all nine transverse and mixed MHDCT magnetic-field derivative arrays
// (DyBx, DzBx, DyzBx, DxBy, DzBy, DxzBy, DxBz, DyBz, DxyBz) contain no NaNs
// across the staggered RefineBy = 2 prolongation dimensions for ChildDim.
// Host-only diagnostic; returns FAIL on the first NaN (skipped on non-owning ranks).
int grid::MHD_DCheck(int *ChildDim, const char *mess) {
  if (ProcessorNumber != MyProcessorNumber)
    return SUCCESS;

  int rf[3] = {2, 2, 2}, i;

  int dXsize = (ChildDim[0] / rf[0] + 2) * (ChildDim[1] / rf[1] + 1) * (ChildDim[2] / rf[2] + 1);
  int dYsize = (ChildDim[0] / rf[0] + 1) * (ChildDim[1] / rf[1] + 2) * (ChildDim[2] / rf[2] + 1);
  int dZsize = (ChildDim[0] / rf[0] + 1) * (ChildDim[1] / rf[1] + 1) * (ChildDim[2] / rf[2] + 2);

  for (i = 0; i < dXsize; i++)
    if (DyBx[i] != DyBx[i]) {
      enzo::print(stderr, "DCheckFail: DyBx\n");
      return FAIL;
    }
  for (i = 0; i < dXsize; i++)
    if (DzBx[i] != DzBx[i]) {
      enzo::print(stderr, "Dcheck Fail: DzBx\n");
      return FAIL;
    }

  for (i = 0; i < dXsize; i++)
    if (DyzBx[i] != DyzBx[i]) {
      enzo::print(stderr, "Dcheck Fail: 3\n");
      return FAIL;
    }

  // Check y-face derivative arrays (DxBy, DzBy, DxzBy) for NaN values.
  for (i = 0; i < dYsize; i++)
    if (DxBy[i] != DxBy[i]) {
      enzo::print(stderr, "Dcheck Fail: 5\n");
      return FAIL;
    }

  for (i = 0; i < dYsize; i++) {
    if (DzBy[i] != DzBy[i]) {
      enzo::print(stderr, "Dcheck Fail::6\n");
      return FAIL;
    }
    if (DxzBy[i] != DxzBy[i]) {
      enzo::print(stderr, "Dcheck Fail: 7\n");
      return FAIL;
    }
  }
  // Check z-face derivative arrays (DxBz, DyBz, DxyBz) for NaN values.
  for (i = 0; i < dZsize; i++) {
    if (DxBz[i] != DxBz[i]) {
      enzo::print(stderr, "Dcheck Fail 8\n");
      return FAIL;
    }
    if (DyBz[i] != DyBz[i]) {
      enzo::print(stderr, "Dcheck Fail9\n");
      return FAIL;
    }
    if (DxyBz[i] != DxyBz[i]) {
      enzo::print(stderr, "Dcheck Fail10\n");
      return FAIL;
    }
  }

  //fprintf(stderr," OK \n");
  return SUCCESS;
}

// Note: This routine assumes that the refinement is always by a factor of two, and thus it is hard-wired.
int grid::MHD_ProlongAllocate(int *ChildDim) {
  //I recognize that this may be a bad plan, hard wiring the refinement in like this.
  //However, since this routine must necessarily have a refinement=2, I'm not worried.
  int rf[3] = {2, 2, 2}, i;

  int dXsize = (ChildDim[0] / rf[0] + 2) * (ChildDim[1] / rf[1] + 1) * (ChildDim[2] / rf[2] + 1);
  int dYsize = (ChildDim[0] / rf[0] + 1) * (ChildDim[1] / rf[1] + 2) * (ChildDim[2] / rf[2] + 1);
  int dZsize = (ChildDim[0] / rf[0] + 1) * (ChildDim[1] / rf[1] + 1) * (ChildDim[2] / rf[2] + 2);

  //delete the derivatives, if they exist.
  MHD_ProlongFree();

  const int total_real = 3 * dXsize + 3 * dYsize + 3 * dZsize;
  const int total_flag = dXsize + dYsize + dZsize;

  // Allocate one contiguous Real block (owned by DyBx) and one contiguous
  // int block (owned by DBxFlag) instead of 12 separate heap allocations.
  DyBx = new Real[total_real]();
  DzBx = DyBx + dXsize;
  DyzBx = DzBx + dXsize;
  DxBy = DyzBx + dXsize;
  DzBy = DxBy + dYsize;
  DxzBy = DzBy + dYsize;
  DxBz = DxzBy + dYsize;
  DyBz = DxBz + dZsize;
  DxyBz = DyBz + dZsize;

  for (i = 0; i < dYsize; i++) {
    DxBy[i] = 0.01;
  }

  DBxFlag = new int[total_flag]();
  DByFlag = DBxFlag + dXsize;
  DBzFlag = DByFlag + dYsize;

  return SUCCESS;
}

// Free the two contiguous host allocations owned by DyBx and DBxFlag and null
// all twelve aliased MHDCT derivative and flag pointers.
int grid::MHD_ProlongFree() {
  delete[] DyBx;
  DyBx = DzBx = DyzBx = NULL;
  DxBy = DzBy = DxzBy = NULL;
  DxBz = DyBz = DxyBz = NULL;

  delete[] DBxFlag;
  DBxFlag = DByFlag = DBzFlag = NULL;
  return SUCCESS;
}
