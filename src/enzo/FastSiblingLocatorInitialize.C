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

// Initializes a ChainingMeshStructure (Mesh) for AMR sibling-grid lookup in Rank
// dimensions (clamped to [0, MAX_DIMENSION]). Sets per-axis resolution to
// min(max(1, TopGridDims[dim] / 4), 128) spanning either the periodic domain
// (FastSiblingLocatorEntireDomain) or the non-periodic RefineRegion, computes CellSize
// and MeshSize, and defers HeadOfChain allocation until FastSiblingLocatorAddGrid().
int FastSiblingLocatorInitialize(ChainingMeshStructure *Mesh, int Rank, int TopGridDims[]) {
  /* Fill out structure. */

  int dim, size = 1;
  const int safe_rank = enzo::max(int(0), enzo::min(Rank, int(MAX_DIMENSION)));
  Mesh->Rank = safe_rank;
  for (dim = 0; dim < MAX_DIMENSION; dim++) {
    Mesh->Dimension[dim] = 1;
    Mesh->LeftEdge[dim] = DomainLeftEdge[dim];
    Mesh->RightEdge[dim] = DomainRightEdge[dim];
    Mesh->CellSize[dim] = Mesh->RightEdge[dim] - Mesh->LeftEdge[dim];
    Mesh->BoundaryType[dim] = periodic;
  }
  for (dim = 0; dim < safe_rank; dim++) {
    //Mesh->Dimension[dim] = 128;  // this should be tuned
    Mesh->Dimension[dim] = enzo::max(int(1), enzo::min(TopGridDims[dim] / 4, int(128)));

    /* Set the chaining mesh size to be the same as the entire domain. */

    if (FastSiblingLocatorEntireDomain) {
      Mesh->LeftEdge[dim] = DomainLeftEdge[dim];
      Mesh->RightEdge[dim] = DomainRightEdge[dim];
      Mesh->BoundaryType[dim] = periodic;
    }

    /* The other option is to just use the AMR refine region. */

    else {
      Mesh->LeftEdge[dim] = RefineRegionLeftEdge[dim];
      Mesh->RightEdge[dim] = RefineRegionRightEdge[dim];
      Mesh->BoundaryType[dim] = outflow;  // i.e. not periodic
    }

    Mesh->CellSize[dim] = (Mesh->RightEdge[dim] - Mesh->LeftEdge[dim]) / Mesh->Dimension[dim];
    size *= Mesh->Dimension[dim];
  }

  /* Defer legacy linked-list HeadOfChain allocation to grid::FastSiblingLocatorAddGrid()
     so CSR FastSiblingLocatorAddGrids() avoids allocating/zeroing 2+ MiB per call. */

  Mesh->HeadOfChain = NULL;
  Mesh->OutsideMesh = NULL;
  Mesh->MeshSize = size;
  Mesh->ChainOffsets = NULL;
  Mesh->ChainGrids = NULL;
  Mesh->OutsideCount = 0;
  Mesh->OutsideGrids = NULL;

  return SUCCESS;
}
