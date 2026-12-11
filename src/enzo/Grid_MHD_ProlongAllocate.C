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

// This is a wrapper for the prolongation routine.  Since the prolongation algorithm must
// have the most resolved information for the grid, which may not always be contained in one
// other grid, we must first calculate the derivatives that will be used in mhd_interpolate,
// then do the actual interpolation.
// For historic reasons, this is done entirely in one routine, mhd_interpolate (called from
// grid::ProlongFineGrid)
//
// Note: MHDCT only works with RefineBy = 2, thus refinement factors are hard coded.

Eint grid::MHD_DCheck(Eint *ChildDim, const char *mess) {
  if (ProcessorNumber != MyProcessorNumber)
    return SUCCESS;

  Eint rf[3] = {2, 2, 2}, i;

  Eint dXsize = (ChildDim[0] / rf[0] + 2) * (ChildDim[1] / rf[1] + 1) * (ChildDim[2] / rf[2] + 1);
  Eint dYsize = (ChildDim[0] / rf[0] + 1) * (ChildDim[1] / rf[1] + 2) * (ChildDim[2] / rf[2] + 1);
  Eint dZsize = (ChildDim[0] / rf[0] + 1) * (ChildDim[1] / rf[1] + 1) * (ChildDim[2] / rf[2] + 2);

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
Eint grid::MHD_ProlongAllocate(Eint *ChildDim) {
  //I recognize that this may be a bad plan, hard wiring the refinement in like this.
  //However, since this routine must necessarily have a refinement=2, I'm not worried.
  Eint rf[3] = {2, 2, 2}, i;

  Eint dXsize = (ChildDim[0] / rf[0] + 2) * (ChildDim[1] / rf[1] + 1) * (ChildDim[2] / rf[2] + 1);
  Eint dYsize = (ChildDim[0] / rf[0] + 1) * (ChildDim[1] / rf[1] + 2) * (ChildDim[2] / rf[2] + 1);
  Eint dZsize = (ChildDim[0] / rf[0] + 1) * (ChildDim[1] / rf[1] + 1) * (ChildDim[2] / rf[2] + 2);

  //delete the derivatives, if they exist.
  MHD_ProlongFree();

  DyBx = new Real[dXsize];
  for (i = 0; i < dXsize; i++)
    DyBx[i] = 0;
  DzBx = new Real[dXsize];
  for (i = 0; i < dXsize; i++)
    DzBx[i] = 0;
  DyzBx = new Real[dXsize];
  for (i = 0; i < dXsize; i++)
    DyzBx[i] = 0;

  DBxFlag = new Eint[dXsize];
  for (i = 0; i < dXsize; i++)
    DBxFlag[i] = 0;

  DxBy = new Real[dYsize];
  for (i = 0; i < dYsize; i++)
    DxBy[i] = 0.01;
  DzBy = new Real[dYsize];
  for (i = 0; i < dYsize; i++)
    DzBy[i] = 0;
  DxzBy = new Real[dYsize];
  for (i = 0; i < dYsize; i++)
    DxzBy[i] = 0;
  DByFlag = new Eint[dYsize];
  for (i = 0; i < dYsize; i++)
    DByFlag[i] = 0;

  DxBz = new Real[dZsize];
  for (i = 0; i < dZsize; i++)
    DxBz[i] = 0;
  DyBz = new Real[dZsize];
  for (i = 0; i < dZsize; i++)
    DyBz[i] = 0;
  DxyBz = new Real[dZsize];
  for (i = 0; i < dZsize; i++)
    DxyBz[i] = 0;
  DBzFlag = new Eint[dZsize];
  for (i = 0; i < dZsize; i++)
    DBzFlag[i] = 0;

  return SUCCESS;
}

Eint grid::MHD_ProlongFree() {
  if (DyBx != NULL) {
    delete[] DyBx;
    DyBx = NULL;
  }
  if (DzBx != NULL) {
    delete[] DzBx;
    DzBx = NULL;
  }
  if (DyzBx != NULL) {
    delete[] DyzBx;
    DyzBx = NULL;
  }

  if (DBxFlag != NULL) {
    delete[] DBxFlag;
    DBxFlag = NULL;
  }

  if (DxBy != NULL) {
    delete[] DxBy;
    DxBy = NULL;
  }
  if (DzBy != NULL) {
    delete[] DzBy;
    DzBy = NULL;
  }
  if (DxzBy != NULL) {
    delete[] DxzBy;
    DxzBy = NULL;
  }
  if (DByFlag != NULL) {
    delete[] DByFlag;
    DByFlag = NULL;
  }

  if (DxBz != NULL) {
    delete[] DxBz;
    DxBz = NULL;
  }
  if (DyBz != NULL) {
    delete[] DyBz;
    DyBz = NULL;
  }
  if (DxyBz != NULL) {
    delete[] DxyBz;
    DxyBz = NULL;
  }
  if (DBzFlag != NULL) {
    delete[] DBzFlag;
    DBzFlag = NULL;
  }
  return SUCCESS;
}
