/***********************************************************************
/
/  GRID CLASS (MOVE APPROPRIATE ACTIVE PARTICLES FROM SPECIFIED GRID 
/              TO THIS GRID)
/
/  written by: John Wise
/  date:       March, 2009
/  modified1:  John Wise -- re-purposed for active particles
/  date:       December, 2011
/
/  NOTES: Adapted from grid::MoveSubgridParticlesFast()
/
************************************************************************/

//
#ifdef USE_MPI
#endif

#include "preincludes.h"
#include <vector>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "Hierarchy.h"
#include "CommunicationUtilities.h"
#include "ActiveParticle.h"

Eint grid::MoveSubgridActiveParticles(Eint NumberOfSubgrids, grid *ToGrids[], Eint AllLocal) {
  /* If there are no stars to move, we're done. */

  if ((NumberOfActiveParticles == 0 && AllLocal == TRUE) || NumberOfSubgrids == 0)
    return SUCCESS;

  Eint i, dim, index;

  /* Initialize. */

  Eint *NumberToMove = new Eint[NumberOfSubgrids];
  for (i = 0; i < NumberOfSubgrids; i++)
    NumberToMove[i] = 0;

  /* Error check. */

  if (BaryonField[NumberOfBaryonFields] == NULL && MyProcessorNumber == ProcessorNumber &&
      NumberOfActiveParticles > 0) {
    ENZO_FAIL("Subgrid field not present.\n");
  }

  Eint *subgrid = NULL;
  std::vector<ActiveParticleList<ActiveParticleType>> remote_lists(
      static_cast<std::size_t>(NumberOfSubgrids));

  /* Loop over particles and count the number in each subgrid. */

  Eint i0 = 0, j0 = 0, k0 = 0;
  ActiveParticleType *np = NULL;

  if (MyProcessorNumber == ProcessorNumber && NumberOfActiveParticles > 0) {
    subgrid = new Eint[NumberOfActiveParticles];
    this->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
    for (i = 0; i < NumberOfActiveParticles; i++) {
      /* Compute index of particle position. */

      i0 = Eint((this->ActiveParticles[i]->pos[0] - CellLeftEdge[0][0]) / CellWidth[0][0]);
      if (GridRank > 1)
        j0 = Eint((this->ActiveParticles[i]->pos[1] - CellLeftEdge[1][0]) / CellWidth[1][0]);
      if (GridRank > 2)
        k0 = Eint((this->ActiveParticles[i]->pos[2] - CellLeftEdge[2][0]) / CellWidth[2][0]);

      i0 = enzo::max(enzo::min(GridEndIndex[0], i0), GridStartIndex[0]);
      j0 = enzo::max(enzo::min(GridEndIndex[1], j0), GridStartIndex[1]);
      k0 = enzo::max(enzo::min(GridEndIndex[2], k0), GridStartIndex[2]);

      index = (k0 * GridDimension[1] + j0) * GridDimension[0] + i0;

      /* Find subgrid number of this particle, add to count, and move
	 star to "fake" grid. */

      subgrid[i] = enzo::nint(BaryonField[NumberOfBaryonFields][index]) - 1;

      if (subgrid[i] < -1 || subgrid[i] > NumberOfSubgrids - 1) {
        ENZO_VFAIL("particle subgrid ({}/{}) out of range\n", subgrid[i], NumberOfSubgrids)
      }

    }  // ENDFOR particles

    Real RefinementFactors[MAX_DIMENSION], MassIncrease = 1.0;
    this->ComputeRefinementFactorsFloat(ToGrids[0], RefinementFactors);
    for (dim = 0; dim < GridRank; dim++)
      MassIncrease *= RefinementFactors[dim];

    for (i = NumberOfActiveParticles - 1; i >= 0; i--) {
      if (subgrid[i] >= 0) {
        const Eint sg = subgrid[i];
        np = this->ActiveParticles[i]->clone();
        this->ActiveParticles.erase(i);
        this->NumberOfActiveParticles--;

        np->CurrentGrid = ToGrids[sg];
        np->IncreaseLevel();
        np->AdjustMassByFactor(MassIncrease);
        np->GridID = ToGrids[sg]->ID;

        if (ToGrids[sg]->ProcessorNumber == MyProcessorNumber) {
          ToGrids[sg]->AddActiveParticle(np);
        } else {
          remote_lists[static_cast<std::size_t>(sg)].copy_and_insert(*np);
        }
        delete np;
        NumberToMove[sg]++;

      }  // end: if (subgrid[i] >= 0)

    }  // end: loop over stars

  }  // end: if (MyProcessorNumber)

  /* Communicate number of send stars to subgrids */

#ifdef USE_MPI
  if (AllLocal == FALSE)
    CommunicationAllReduceValues(NumberToMove, NumberOfSubgrids, MPI_MAX);
#endif

  /* Transfer active particles to remote subgrid processors cleanly without premature erasure. */

  for (Eint sg = 0; sg < NumberOfSubgrids; sg++) {
    if ((MyProcessorNumber == ProcessorNumber ||
         MyProcessorNumber == ToGrids[sg]->ProcessorNumber) &&
        ProcessorNumber != ToGrids[sg]->ProcessorNumber && NumberToMove[sg] > 0) {
      grid send_grid;
      send_grid.SetProcessorNumber(this->ProcessorNumber);
      if (MyProcessorNumber == ProcessorNumber) {
        auto &rlist = remote_lists[static_cast<std::size_t>(sg)];
        send_grid.AddActiveParticles(rlist, 0, rlist.size());
        rlist.clear();
      } else {
        send_grid.SetNumberOfActiveParticles(NumberToMove[sg]);
      }
      if (send_grid.CommunicationSendActiveParticles(ToGrids[sg], ToGrids[sg]->ProcessorNumber) ==
          FAIL) {
        ENZO_FAIL("Error in grid->CommunicationSendActiveParticles.\n");
      }
      send_grid.SetNumberOfActiveParticles(0);
    }
  }

  delete[] NumberToMove;
  delete[] subgrid;

  return SUCCESS;
}
