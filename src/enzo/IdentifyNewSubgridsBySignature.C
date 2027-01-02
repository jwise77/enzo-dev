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
#include <algorithm>
#include <array>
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
#include "ProtoSubgrid.h"
#include "TopGridData.h"
#include "Hierarchy.h"
#include "LevelHierarchy.h"

namespace {

// Performs one Berger-Rigoutsos split step on `subgrid`: tries zero-signature
// partitions along dimensions ordered longest-to-shortest, then falls back to
// large-axis-ratio split, strongest second-derivative zero-crossing, or bisection.
// Appends the resulting child ProtoSubgrids to `children_out`.
void split_subgrid_once(ProtoSubgrid *subgrid, std::vector<std::array<int, 2>> &zero_sig_ends,
                        std::vector<ProtoSubgrid *> &children_out) {
  int split_ends[MAX_DIMENSION * 2][2];
  int num_new = 0;

  // Try zero-signature valley splits along dimensions ordered longest-to-shortest.
  for (int i = 0; i < MAX_DIMENSION; ++i) {
    num_new = 0;
    const int dim = subgrid->ReturnNthLongestDimension(i);
    if (dim < 0) {
      break;
    }
    subgrid->ComputeSignature(dim);
    if (subgrid->FindGridsByZeroSignature(dim, num_new, zero_sig_ends) == FAIL) {
      ENZO_FAIL("Error in ProtoSubgrid->FindGridsByZeroSignature.");
    }
    if (num_new > 1) {
      for (int j = 0; j < num_new; ++j) {
        ProtoSubgrid *ns = new ProtoSubgrid;
        subgrid->CopyToNewSubgrid(dim, zero_sig_ends[static_cast<std::size_t>(j)][0],
                                  zero_sig_ends[static_cast<std::size_t>(j)][1], ns);
        children_out.push_back(ns);
      }
      return;
    }
  }

  // No zero-signature gap found: try high-aspect-ratio split, then strongest
  // second-derivative inflection on the longest axis, then unconditional bisection.
  int max_strength = -1;
  int strongest_dim = -1;
  int temp_int = 0;
  subgrid->LargeAxisRatioCheck(strongest_dim, split_ends, CriticalGridRatio);
  if (strongest_dim == -1) {
    const int dim = subgrid->ReturnNthLongestDimension(0);
    if (dim >= 0) {
      if (subgrid->ComputeSecondDerivative(dim, temp_int, &split_ends[dim * 2]) == FAIL) {
        ENZO_FAIL("Error in ProtoSubgrid->ComputeSecondDerivative.\n");
      }
      const int min_w = enzo::min(split_ends[dim * 2][1] - split_ends[dim * 2][0],
                                  split_ends[dim * 2 + 1][1] - split_ends[dim * 2 + 1][0]);
      if (temp_int > max_strength && min_w > MinimumSubgridEdge) {
        strongest_dim = dim;
        max_strength = temp_int;
      }
    }
    if (strongest_dim < 0) {
      subgrid->LargeAxisRatioCheck(strongest_dim, split_ends, 0.0);
    }
    if (strongest_dim < 0) {
      ENZO_FAIL("Error in IdentifyNewSubgridsBySignature.");
    }
  }

  // Instantiate and append the binary child ProtoSubgrid pair.
  ProtoSubgrid *ns0 = new ProtoSubgrid;
  ProtoSubgrid *ns1 = new ProtoSubgrid;
  subgrid->CopyToNewSubgrid(strongest_dim, split_ends[strongest_dim * 2][0],
                            split_ends[strongest_dim * 2][1], ns0);
  subgrid->CopyToNewSubgrid(strongest_dim, split_ends[strongest_dim * 2 + 1][0],
                            split_ends[strongest_dim * 2 + 1][1], ns1);
  children_out.push_back(ns0);
  children_out.push_back(ns1);
}

// Serial Berger-Rigoutsos subgrid extraction loop. Shrinks each candidate
// ProtoSubgrid in `SubgridList` to its minimal flagged bounding box, repeatedly
// splits unacceptable subgrids via `split_subgrid_once` (appending new children
// to `SubgridList` and updating `NumberOfSubgrids`), and frees work buffers.
int identify_subgrids_serial(std::vector<ProtoSubgrid *> &SubgridList, int &NumberOfSubgrids) {
  std::vector<std::array<int, 2>> zero_sig_ends;
  zero_sig_ends.reserve(64);
  std::vector<ProtoSubgrid *> children;
  children.reserve(16);

  int index = 0;
  while (index < NumberOfSubgrids) {
    ProtoSubgrid *Subgrid = SubgridList[index];
    if (Subgrid->ShrinkToMinimumSize() == FAIL) {
      ENZO_FAIL("Error in ProtoSubgrid->ShrinkToMinimumSize.");
    }
    while (Subgrid->AcceptableSubgrid() == FALSE) {
      children.clear();
      split_subgrid_once(Subgrid, zero_sig_ends, children);
      SubgridList[index] = children[0];
      for (std::size_t j = 1; j < children.size(); ++j) {
        SubgridList.push_back(children[j]);
        NumberOfSubgrids++;
      }
      delete Subgrid;
      Subgrid = SubgridList[index];
      if (Subgrid->ShrinkToMinimumSize() == FAIL) {
        ENZO_FAIL("Error in ProtoSubgrid->ShrinkToMinimumSize.");
      }
    }
    Subgrid->CleanUp();
    index++;
  }
  return SUCCESS;
}

}  // namespace

// ---------------------------------------------------------------------------
// IdentifyNewSubgridsBySignature
//
// Purpose: Recursively partitions flagged cells on an AMR level into
//   acceptable ProtoSubgrid bounding boxes using Berger-Rigoutsos signature
//   splitting (`SubgridList` in/out, `NumberOfSubgrids` updated on return).
//
// Parallel Strategy & Determinism:
//   When splitting a single large grid (>= 262,144 cells) outside an OpenMP
//   region without BITWISE_IDENTICALITY, expands the root grid via BFS until
//   at least max(32, 4 * max_threads) independent seed subtrees exist, runs
//   `identify_subgrids_serial` concurrently per seed with dynamic scheduling
//   and exception guarding, and lexicographically stable-sorts the merged
//   subgrids by root-relative cell (StartIndex, EndIndex) so output order is
//   independent of OMP_NUM_THREADS.
//
// Algorithm Steps:
//   Step 1: Precompute inverse cell widths and expand root into BFS seeds.
//   Step 2: Solve independent seed subtrees in parallel across OpenMP threads.
//   Step 3: Flatten results and stable-sort deterministically by cell bounds.
//   Step 4: Fall back to `identify_subgrids_serial` for small/nested calls.
// ---------------------------------------------------------------------------
int IdentifyNewSubgridsBySignature(std::vector<ProtoSubgrid *> &SubgridList,
                                   int &NumberOfSubgrids) {
#if defined(_OPENMP) && !defined(BITWISE_IDENTICALITY)
  const int max_t = enzo_omp::max_threads();
  if (NumberOfSubgrids == 1 && !SubgridList.empty() && SubgridList[0] != nullptr && max_t > 1 &&
      !omp_in_parallel()) {
    const int *gd = SubgridList[0]->ReturnGridDimension();
    const std::int64_t vol = static_cast<std::int64_t>(gd[0]) * static_cast<std::int64_t>(gd[1]) *
                             static_cast<std::int64_t>(gd[2]);
    if (vol >= 262144) {
      // Step 1: Precompute inverse cell widths and run BFS until >= target_seeds.
      const int rank = SubgridList[0]->ReturnGridRank();
      FLOAT root_left[MAX_DIMENSION] = {FLOAT(0), FLOAT(0), FLOAT(0)};
      FLOAT inv_cw[MAX_DIMENSION] = {FLOAT(0), FLOAT(0), FLOAT(0)};
      for (int d = 0; d < rank; ++d) {
        root_left[d] = SubgridList[0]->ReturnGridLeftEdge()[d];
        const FLOAT span = SubgridList[0]->ReturnGridRightEdge()[d] - root_left[d];
        if (gd[d] > 0 && span > FLOAT(0)) {
          inv_cw[d] = static_cast<FLOAT>(gd[d]) / span;
        }
      }

      std::vector<std::array<int, 2>> zero_sig_ends;
      zero_sig_ends.reserve(64);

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
          split_subgrid_once(Subgrid, zero_sig_ends, next_wave);
          delete Subgrid;
        }
        work_seeds.swap(next_wave);
      }

      // Step 2: Partition remaining non-acceptable subtrees across OpenMP threads.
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

      // Step 3: Flatten finished seeds and parallel outputs, then sort by cell bounds.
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
      if (SubgridList.size() > 1) {
        // Canonicalize output order by root-relative cell (StartIndex, EndIndex)
        // so thread count and dynamic seed completion order never alter subgrid order.
        std::stable_sort(
            SubgridList.begin(), SubgridList.end(), [&](ProtoSubgrid *a, ProtoSubgrid *b) {
              for (int d = 0; d < rank; ++d) {
                if (inv_cw[d] > FLOAT(0)) {
                  const int sa =
                      enzo::nint((a->ReturnGridLeftEdge()[d] - root_left[d]) * inv_cw[d]);
                  const int sb =
                      enzo::nint((b->ReturnGridLeftEdge()[d] - root_left[d]) * inv_cw[d]);
                  if (sa != sb) {
                    return sa < sb;
                  }
                } else if (a->ReturnGridLeftEdge()[d] != b->ReturnGridLeftEdge()[d]) {
                  return a->ReturnGridLeftEdge()[d] < b->ReturnGridLeftEdge()[d];
                }
              }
              // Break identical-StartIndex ties using inclusive EndIndex cell bounds.
              for (int d = 0; d < rank; ++d) {
                if (inv_cw[d] > FLOAT(0)) {
                  const int ea =
                      enzo::nint((a->ReturnGridRightEdge()[d] - root_left[d]) * inv_cw[d]) - 1;
                  const int eb =
                      enzo::nint((b->ReturnGridRightEdge()[d] - root_left[d]) * inv_cw[d]) - 1;
                  if (ea != eb) {
                    return ea < eb;
                  }
                } else if (a->ReturnGridRightEdge()[d] != b->ReturnGridRightEdge()[d]) {
                  return a->ReturnGridRightEdge()[d] < b->ReturnGridRightEdge()[d];
                }
              }
              return false;
            });
      }
      NumberOfSubgrids = static_cast<int>(SubgridList.size());
      return SUCCESS;
    }
  }
#endif
  // Step 4: Serial fallback for multi-seed, small-volume, or bitwise-identical builds.
  return identify_subgrids_serial(SubgridList, NumberOfSubgrids);
}
