/***********************************************************************
/
/  INITIALIZE THE CHAINING MESH FOR THE FAST SIBLING LOCATOR
/
/  written by: Greg Bryan
/  date:       October 2004
/  modified1:
/
/  PURPOSE:
/    In order to speed up the sibling search, we have implemented a chaining
/    mesh approach in order to localize the mesh and minimize the number
/    of grid-grid overlap checks.  This routine initializes the chaining mesh.
/    This parameters here could surely be tuned.
/
/  RETURNS: SUCCESS or FAIL
/
************************************************************************/

#include <string.h>
#include <stdio.h>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "FastSiblingLocator.h"

/*
 * Free all chaining-mesh storage in `Mesh` (legacy per-cell `HeadOfChain` linked lists,
 * `OutsideMesh` linked list, and CSR `ChainOffsets`/`ChainGrids`/`OutsideGrids` arrays),
 * resetting pointers to `NULL` and counts (`OutsideCount`, `MeshSize`) to zero.
 * Host-only CPU teardown; safe regardless of whether legacy or CSR chains were built.
 */
int FastSiblingLocatorFinalize(ChainingMeshStructure *Mesh) {
  int i, dim, size = 1;
  ChainingMeshLink *link, *oldlink;

  /* Calcualte number of mesh points in chaining mesh. */

  for (dim = 0; dim < Mesh->Rank; dim++)
    size *= Mesh->Dimension[dim];

  /* Delete linked list chains (only allocated by legacy FastSiblingLocatorAddGrid). */

  if (Mesh->HeadOfChain != NULL) {
    for (i = 0; i < size; i++) {
      link = Mesh->HeadOfChain[i];
      while (link != NULL) {
        oldlink = link;
        link = oldlink->NextLink;
        delete oldlink;
      }
    }
  }

  /* Delete linked-list for grids outside the mesh. */

  link = Mesh->OutsideMesh;
  while (link != NULL) {
    oldlink = link;
    link = oldlink->NextLink;
    delete oldlink;
  }

  /* Delete the mesh itself. */

  delete[] Mesh->HeadOfChain;
  delete[] Mesh->ChainOffsets;
  delete[] Mesh->ChainGrids;
  delete[] Mesh->OutsideGrids;
  Mesh->HeadOfChain = NULL;
  Mesh->OutsideMesh = NULL;
  Mesh->ChainOffsets = NULL;
  Mesh->ChainGrids = NULL;
  Mesh->OutsideGrids = NULL;
  Mesh->OutsideCount = 0;
  Mesh->MeshSize = 0;

  return SUCCESS;
}
