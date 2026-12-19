/***********************************************************************
/
/  GRID CLASS (COPY ACTIVE PARTICLES INTO OR OUT OF GRID)
/
/  written by: Greg Bryan
/  date:       January, 1999
/  modified1:  Robert Harkness
/  date:       April, 2006
/  modified2:  May, 2009 by John Wise: optimized version to transfer
/                particles in one sweep with collective calls.
/  modified3:  July, 2009 by John Wise: adapted for stars
/  modified4:  February, 2012 by John Wise: adapted for active particles
/
/  PURPOSE:
/
************************************************************************/
#include "preincludes.h"

#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "Hierarchy.h"
#include "ActiveParticle.h"

Eint search_lower_bound(Eint *arr, Eint value, Eint low, Eint high, Eint total);

Eint grid::CommunicationTransferActiveParticles(grid *Grids[], Eint NumberOfGrids, Eint ThisGridNum,
                                                Eint TopGridDims[], Eint *&NumberToMove,
                                                Eint StartIndex, Eint EndIndex,
                                                ActiveParticleList<ActiveParticleType> &List,
                                                Eint *Layout, Eint *GStartIndex[], Eint *GridMap,
                                                Eint CopyDirection) {
  /* Declarations. */

  Eint i, dim, grid, proc, grid_num, CenterIndex;
  Eint GridPosition[MAX_DIMENSION];
  Eint *ToGrid;

  for (dim = 0; dim < MAX_DIMENSION; dim++)
    GridPosition[dim] = 0;

  /* ----------------------------------------------------------------- */
  /* Copy active particles out of grid. */

  if (CopyDirection == COPY_OUT) {
    /* If there are no active particles to move, we're done. */

    if (this->NumberOfActiveParticles == 0)
      return SUCCESS;

    //    if (MyProcessorNumber != ProcessorNumber)
    //      return SUCCESS;

    /* Count the number of active particles already moved */

    Eint PreviousTotalToMove = 0;
    for (i = 0; i < NumberOfProcessors; i++)
      PreviousTotalToMove += NumberToMove[i];

    /* Count active particles to move.  Apply perioidic wrap to them. */

    ToGrid = new Eint[this->NumberOfActiveParticles];

    Real DomainWidth[MAX_DIMENSION], DomainWidthInv[MAX_DIMENSION];
    for (dim = 0; dim < MAX_DIMENSION; dim++) {
      DomainWidth[dim] = DomainRightEdge[dim] - DomainLeftEdge[dim];
      DomainWidthInv[dim] = 1.0 / DomainWidth[dim];
    }

    // Periodic boundaries
    for (dim = 0; dim < GridRank; dim++) {
      if (!IsDomainPeriodicAxis(dim) || DomainWidth[dim] <= FLOAT(0.0)) {
        continue;
      }
      for (i = 0; i < this->NumberOfActiveParticles; i++) {
        while (this->ActiveParticles[i]->pos[dim] >= DomainRightEdge[dim])
          this->ActiveParticles[i]->pos[dim] -= DomainWidth[dim];
        while (this->ActiveParticles[i]->pos[dim] < DomainLeftEdge[dim])
          this->ActiveParticles[i]->pos[dim] += DomainWidth[dim];
      }
    }

    for (i = 0; i < this->NumberOfActiveParticles; i++) {
      for (dim = 0; dim < GridRank; dim++) {
        if (Layout[dim] == 1) {
          GridPosition[dim] = 0;
        } else {
          CenterIndex =
              (Eint)(TopGridDims[dim] * (ActiveParticles[i]->pos[dim] - DomainLeftEdge[dim]) *
                     DomainWidthInv[dim]);

          GridPosition[dim] =
              search_lower_bound(GStartIndex[dim], CenterIndex, 0, Layout[dim] - 1, Layout[dim]);
          GridPosition[dim] = enzo::max(enzo::min(GridPosition[dim], Layout[dim] - 1), Eint(0));

        }  // ENDELSE Layout

      }  // ENDFOR dim

      grid_num = GridPosition[0] + Layout[0] * (GridPosition[1] + Layout[1] * GridPosition[2]);
      grid = GridMap[grid_num];
      if (grid != ThisGridNum) {
        proc = Grids[grid]->ReturnProcessorNumber();
        NumberToMove[proc]++;
      }

      ToGrid[i] = grid;

    }  // ENDFOR active particles

    /* Allocate space. */

    /* Move active particles into list */

    Eint n1 = PreviousTotalToMove;

    Eint TotalToMove = 0;
    for (proc = 0; proc < NumberOfProcessors; proc++)
      TotalToMove += NumberToMove[proc];
    Eint NumberToMoveThisGrid = TotalToMove - PreviousTotalToMove;
    Eint NumberLeft = this->NumberOfActiveParticles - NumberToMoveThisGrid;

    if (NumberToMoveThisGrid > 0) {
      for (i = 0; i < this->NumberOfActiveParticles; i++) {
        grid = ToGrid[i];
        if (grid != ThisGridNum) {
          List.copy_and_insert(*ActiveParticles[i]);
          ActiveParticles.mark_for_deletion(i);
          List[n1++]->SetGridID(grid);
        }
      }  // ENDFOR particles

      ActiveParticles.delete_marked_particles();
      this->NumberOfActiveParticles = NumberLeft;

    }  // ENDIF NumberToMoveThisProc > 0

    delete[] ToGrid;

  }  // end: if (COPY_OUT)

  /* ----------------------------------------------------------------- */
  /* Copy active particles back into grid. */

  else {
    /* Count up total number. */

    Eint NumberOfNewActiveParticles = EndIndex - StartIndex;

    /* Copy active particles from buffer */

    if (NumberOfNewActiveParticles > 0) {
      this->AddActiveParticles(List, StartIndex, EndIndex);
    }

  }  // end: if (COPY_IN)

  return SUCCESS;
}
