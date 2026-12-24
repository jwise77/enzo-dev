/***********************************************************************
/
/  RECURSIVELY IDENTIFY NEW SUBGRIDS BY SIGNATURES
/
/  written by: Greg Bryan
/  date:       October, 1995
/  modified1:
/
/  PURPOSE:
/
************************************************************************/

#include <stdio.h>
#include <string.h>
#include <memory>
#include <vector>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "EnzoOpenMP.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "TopGridData.h"
#include "Hierarchy.h"
#include "LevelHierarchy.h"

namespace {

int identify_subgrids_serial(std::vector<ProtoSubgrid *> &SubgridList, int &NumberOfSubgrids) {
  int dim, i, j, NumberOfNewGrids;
  ProtoSubgrid *NewSubgrid, *Subgrid;
  using GridEndPair = int[2];
  const int MaxGridEnds = enzo::min<int>(MAX_NUMBER_OF_SUBGRIDS, 4096);
  std::unique_ptr<GridEndPair[]> GridEnds_owner(new GridEndPair[MaxGridEnds]);
  GridEndPair *GridEnds = GridEnds_owner.get();

  /* Loop over all the grids in the queue SubgridList. */

  if (NumberOfSubgrids > MAX_NUMBER_OF_SUBGRIDS) {
    ENZO_VFAIL(
        "PE {} NumberOfSubgrids > MAX_NUMBER_OF_SUBGRIDS in IdentifyNewSubgridsBySignature\n",
        MyProcessorNumber)
  }

  int index = 0;

  while (index < NumberOfSubgrids) {
    Subgrid = SubgridList[index];

    /* Shrink this subgrid (if necessary) to produce the smallest box. */

    if (Subgrid->ShrinkToMinimumSize() == FAIL) {
      ENZO_FAIL("Error in ProtoSubgrid->ShrinkToMinimumSize.");
    }

    /* Iterate on this grid until it is acceptable. */

    while (Subgrid->AcceptableSubgrid() == FALSE) {
      /* Loop over the dimensions (longest to shortest), compute the
	 1D signatures and then look for zeros in them.  */

      for (i = 0; i < MAX_DIMENSION; i++) {
        /* Find all the zeros in the signature in the ith longest dimension. */

        NumberOfNewGrids = 0;

        if ((dim = Subgrid->ReturnNthLongestDimension(i)) < 0)
          break;

        Subgrid->ComputeSignature(dim);

        if (Subgrid->FindGridsByZeroSignature(dim, NumberOfNewGrids, GridEnds) == FAIL) {
          ENZO_FAIL("Error in ProtoSubgrid->FindGridsByZeroSignature.");
        }

        /* Error check. */

        if (NumberOfNewGrids > MaxGridEnds) {
          ENZO_FAIL("Increase MaxGridEnds in IdentifyNewSubgridsBySignature.");
        }

        /* If there are any new grids created this way, then make them and
	   break out of the loop (note: 1 new grid means no change). */

        if (NumberOfNewGrids > 1) {
          for (j = 0; j < NumberOfNewGrids; j++) {
            NewSubgrid = new ProtoSubgrid;
            Subgrid->CopyToNewSubgrid(dim, GridEnds[j][0], GridEnds[j][1], NewSubgrid);
            if (j == 0) {
              SubgridList[index] = NewSubgrid;
            } else {
              SubgridList.push_back(NewSubgrid);
              NumberOfSubgrids++;
            }
          }

          break;  // break out of the loop over dimensions
        }

      }  // end: for (i = 0; i < MAX_DIMENSION; i++)

      /* If we couldn't partition by simple zeros then try the 2nd deriv. */

      if (NumberOfNewGrids <= 1) {
        int MaxZeroCrossingStrength = -1, StrongestDim = -1, TempInt;

        /* First check large axis ratio and split on that if necessary */

        dim = Subgrid->ReturnNthLongestDimension(0);
        Subgrid->LargeAxisRatioCheck(StrongestDim, GridEnds, CriticalGridRatio);

        if (StrongestDim == -1) {
          /* Now Compute the zero crossings in the second derivaties of all the
	     signatures. */

          for (i = 0; i < 1; i++) {
            if ((dim = Subgrid->ReturnNthLongestDimension(i)) < 0)
              break;

            if (Subgrid->ComputeSecondDerivative(dim, TempInt, &GridEnds[dim * 2]) == FAIL) {
              ENZO_FAIL("Error in ProtoSubgrid->ComputeSecondDerivative.\n");
            }

            int MinimumNewGridWidth;
            MinimumNewGridWidth = enzo::min(GridEnds[dim * 2][1] - GridEnds[dim * 2][0],
                                            GridEnds[dim * 2 + 1][1] - GridEnds[dim * 2 + 1][0]);

            if (TempInt > MaxZeroCrossingStrength and MinimumNewGridWidth > MinimumSubgridEdge) {
              StrongestDim = dim;
              MaxZeroCrossingStrength = TempInt;
            }

          }  // end: for (i = 0; i < MAX_DIMENSION; i++)

          /* If no inflection point splitting creates grids sufficiently thick,
	   split the grid in half along the long axis. */

          if (StrongestDim < 0)
            Subgrid->LargeAxisRatioCheck(StrongestDim, GridEnds, 0.0);

          /* Error check. */

          if (StrongestDim < 0) {
            ENZO_FAIL("Error in IdentifyNewSubgridsBySignature.");
          }

        }  // end: if (StrongestDim == -1)

        /* Create new subgrids (two). */

        SubgridList[index] = new ProtoSubgrid;
        SubgridList.push_back(new ProtoSubgrid);
        NumberOfSubgrids++;
        Subgrid->CopyToNewSubgrid(StrongestDim, GridEnds[StrongestDim * 2][0],
                                  GridEnds[StrongestDim * 2][1], SubgridList[index]);
        Subgrid->CopyToNewSubgrid(StrongestDim, GridEnds[StrongestDim * 2 + 1][0],
                                  GridEnds[StrongestDim * 2 + 1][1],
                                  SubgridList[NumberOfSubgrids - 1]);
      }

      /* Delete the old subgrid and set Subgrid to the (first) new grid. */

      delete Subgrid;
      Subgrid = SubgridList[index];

      /* Shrink this subgrid (if necessary) to produce the smallest box. */

      if (Subgrid->ShrinkToMinimumSize() == FAIL) {
        ENZO_FAIL("Error in ProtoSubgrid->ShrinkToMinimumSize.");
      }

    }  // end: while (Subgrid->AcceptableSubgrid() == FALSE)

    /* Clean up this subgrid now that it is acceptable. */

    Subgrid->CleanUp();

    /* Go to the next grid in the queue. */

    index++;

  }  // end: while (index < NumberOfSubgrids)

  return SUCCESS;
}

}  // namespace

/* function prototypes */

int IdentifyNewSubgridsBySignature(std::vector<ProtoSubgrid *> &SubgridList,
                                   int &NumberOfSubgrids) {
#ifdef _OPENMP
  // When splitting a single large root/coarse grid outside an OpenMP parallel region
  // (e.g. L0 256^3 -> 4,673 subgrids), do a fast BFS split to generate >= 32 independent
  // ProtoSubgrid seeds, then partition all subtrees concurrently across OpenMP threads.
  const int max_t = enzo_omp::max_threads();
  if (NumberOfSubgrids == 1 && !SubgridList.empty() && SubgridList[0] != nullptr && max_t > 1 &&
      !omp_in_parallel()) {
    const int *gd = SubgridList[0]->ReturnGridDimension();
    const std::int64_t vol = static_cast<std::int64_t>(gd[0]) * static_cast<std::int64_t>(gd[1]) *
                             static_cast<std::int64_t>(gd[2]);
    if (vol >= 262144) {
      using GridEndPair = int[2];
      const int MaxGridEnds = enzo::min<int>(MAX_NUMBER_OF_SUBGRIDS, 4096);
      std::unique_ptr<GridEndPair[]> GridEnds_owner(new GridEndPair[MaxGridEnds]);
      GridEndPair *GridEnds = GridEnds_owner.get();

      std::vector<ProtoSubgrid *> done_seeds;
      std::vector<ProtoSubgrid *> work_seeds;
      done_seeds.reserve(64);
      work_seeds.reserve(64);
      work_seeds.push_back(SubgridList[0]);

      const int target_seeds = std::max(32, 4 * max_t);
      while (!work_seeds.empty() && static_cast<int>(work_seeds.size()) < target_seeds) {
        std::vector<ProtoSubgrid *> next_wave;
        next_wave.reserve(work_seeds.size() * 2u);
        for (ProtoSubgrid *Subgrid : work_seeds) {
          if (Subgrid->ShrinkToMinimumSize() == FAIL) {
            ENZO_FAIL("Error in ProtoSubgrid->ShrinkToMinimumSize.");
          }
          if (Subgrid->AcceptableSubgrid() == TRUE) {
            Subgrid->CleanUp();
            done_seeds.push_back(Subgrid);
            continue;
          }
          int NumberOfNewGrids = 0;
          int dim = -1;
          for (int i = 0; i < MAX_DIMENSION; ++i) {
            NumberOfNewGrids = 0;
            if ((dim = Subgrid->ReturnNthLongestDimension(i)) < 0)
              break;
            Subgrid->ComputeSignature(dim);
            if (Subgrid->FindGridsByZeroSignature(dim, NumberOfNewGrids, GridEnds) == FAIL) {
              ENZO_FAIL("Error in ProtoSubgrid->FindGridsByZeroSignature.");
            }
            if (NumberOfNewGrids > MaxGridEnds) {
              ENZO_FAIL("Increase MaxGridEnds in IdentifyNewSubgridsBySignature.");
            }
            if (NumberOfNewGrids > 1) {
              for (int j = 0; j < NumberOfNewGrids; ++j) {
                ProtoSubgrid *ns = new ProtoSubgrid;
                Subgrid->CopyToNewSubgrid(dim, GridEnds[j][0], GridEnds[j][1], ns);
                next_wave.push_back(ns);
              }
              break;
            }
          }
          if (NumberOfNewGrids <= 1) {
            int MaxZeroCrossingStrength = -1, StrongestDim = -1, TempInt = 0;
            dim = Subgrid->ReturnNthLongestDimension(0);
            Subgrid->LargeAxisRatioCheck(StrongestDim, GridEnds, CriticalGridRatio);
            if (StrongestDim == -1) {
              if ((dim = Subgrid->ReturnNthLongestDimension(0)) >= 0) {
                if (Subgrid->ComputeSecondDerivative(dim, TempInt, &GridEnds[dim * 2]) == FAIL) {
                  ENZO_FAIL("Error in ProtoSubgrid->ComputeSecondDerivative.\n");
                }
                const int min_w = enzo::min(GridEnds[dim * 2][1] - GridEnds[dim * 2][0],
                                            GridEnds[dim * 2 + 1][1] - GridEnds[dim * 2 + 1][0]);
                if (TempInt > MaxZeroCrossingStrength && min_w > MinimumSubgridEdge) {
                  StrongestDim = dim;
                  MaxZeroCrossingStrength = TempInt;
                }
              }
              if (StrongestDim < 0) {
                Subgrid->LargeAxisRatioCheck(StrongestDim, GridEnds, 0.0);
              }
              if (StrongestDim < 0) {
                ENZO_FAIL("Error in IdentifyNewSubgridsBySignature.");
              }
            }
            ProtoSubgrid *ns0 = new ProtoSubgrid;
            ProtoSubgrid *ns1 = new ProtoSubgrid;
            Subgrid->CopyToNewSubgrid(StrongestDim, GridEnds[StrongestDim * 2][0],
                                      GridEnds[StrongestDim * 2][1], ns0);
            Subgrid->CopyToNewSubgrid(StrongestDim, GridEnds[StrongestDim * 2 + 1][0],
                                      GridEnds[StrongestDim * 2 + 1][1], ns1);
            next_wave.push_back(ns0);
            next_wave.push_back(ns1);
          }
          delete Subgrid;
        }
        work_seeds.swap(next_wave);
      }

      const int n_work = static_cast<int>(work_seeds.size());
      std::vector<std::vector<ProtoSubgrid *>> par_out(static_cast<std::size_t>(n_work));
      enzo_omp::ParallelExceptionGuard exc_guard;
#pragma omp parallel for if (n_work > 1) schedule(dynamic, 1)
      for (int wi = 0; wi < n_work; ++wi) {
        exc_guard.run([&]() -> int {
          auto &loc = par_out[static_cast<std::size_t>(wi)];
          loc.reserve(64);
          loc.push_back(work_seeds[static_cast<std::size_t>(wi)]);
          int loc_n = 1;
          return identify_subgrids_serial(loc, loc_n);
        });
      }
      exc_guard.check_or_rethrow();

      std::size_t total_out = done_seeds.size();
      for (int wi = 0; wi < n_work; ++wi) {
        total_out += par_out[static_cast<std::size_t>(wi)].size();
      }
      SubgridList.clear();
      SubgridList.reserve(total_out);
      for (ProtoSubgrid *ps : done_seeds) {
        SubgridList.push_back(ps);
      }
      for (int wi = 0; wi < n_work; ++wi) {
        for (ProtoSubgrid *ps : par_out[static_cast<std::size_t>(wi)]) {
          SubgridList.push_back(ps);
        }
      }
      NumberOfSubgrids = static_cast<int>(SubgridList.size());
      if (NumberOfSubgrids > MAX_NUMBER_OF_SUBGRIDS) {
        ENZO_VFAIL(
            "PE {} NumberOfSubgrids > MAX_NUMBER_OF_SUBGRIDS in IdentifyNewSubgridsBySignature\n",
            MyProcessorNumber)
      }
      return SUCCESS;
    }
  }
#endif
  return identify_subgrids_serial(SubgridList, NumberOfSubgrids);
}
