/***********************************************************************
/
/  ADJUST THE REFINE REGION TO ONLY INCLUDE HIGH-RESOLUTION PARTICLES
/
/  written by: John Wise
/  date:       April, 2009
/  modified1:
/
/  PURPOSE:
/
************************************************************************/

#ifdef USE_MPI
#include <mpi.h>
#endif
#include <stdlib.h>
#include <stdio.h>
#include <math.h>
#include <time.h>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "Hierarchy.h"
#include "TopGridData.h"
#include "LevelHierarchy.h"
#include "Star.h"
#include "CommunicationUtilities.h"
#include "mpi/EnzoMpiCollectives.h"

// Purpose: Dynamically shrink the zoom-in refine region bounding box
// (`RefineRegionLeftEdge`, `RefineRegionRightEdge`) on level
// `RefineRegionAutoAdjust - 1` so it encloses only the highest-resolution
// (minimum-mass) dark-matter particles.
//
// Algorithm & Discretization: Operates in integer cell coordinates on the
// finest static-refine grid spacing `dx` (code length). Faces are traversed in
// randomized order to avoid directional x-face bias, stripping outer slabs
// containing massive particles and falling back to full-face inward contraction
// when interior massive particles remain after a zero-removal pass.
//
// Steps:
//   1. Find global minimum dark-matter particle mass across all levels/ranks.
//   2. Compute finest static-region `dx` and gather local massive particles.
//   3. Quantize particle and refine-region coordinates into cell indices.
//   4. Iteratively shrink randomized faces and synchronize counts/bounds via
//      concurrent non-blocking MPI reductions until zero massive particles remain.
//   5. Convert adjusted cell bounds back to code units and free scratch buffers.
//
// MPI & Conservation Invariants: All ranks participate in collective reductions;
// aborts with `ENZO_FAIL` if the refine region collapses to zero volume.
int AdjustRefineRegion(LevelHierarchyEntry *LevelArray[], TopGridData *MetaData, int EL_level) {
  //if (!(RefineRegionAutoAdjust && EL_level == 0))
  if (!(RefineRegionAutoAdjust >= 1 && EL_level == RefineRegionAutoAdjust - 1))
    return SUCCESS;

  if (RefineRegionLeftEdge[0] == DomainLeftEdge[0] &&
      RefineRegionRightEdge[0] == DomainRightEdge[0])
    return SUCCESS;

  int i, dim, idim, level;
  LevelHierarchyEntry *Temp;
  Real MinParticleMass, dx;
  int MaximumStaticRegionLevel = 0;

  // Step 1: Find the highest-resolution (minimum) particle mass across the
  // entire hierarchy to identify contaminating massive particles.
  MinParticleMass = huge_number;
  for (level = 0; level < MAX_DEPTH_OF_HIERARCHY; level++)
    for (Temp = LevelArray[level]; Temp; Temp = Temp->NextGridThisLevel)
      if (Temp->GridData->FindMinimumParticleMass(MinParticleMass, level) == FAIL) {
        ENZO_FAIL("Error in grid::FindMinimumParticleMass.\n");
      }
  MinParticleMass = CommunicationMinValue(MinParticleMass);

  // Step 2: Compute finest static-region cell width `dx` (code length) and
  // gather local massive particles inside the refine region (count, then fill).
  for (dim = 0; dim < MAX_DIMENSION; dim++) {
  }

  for (i = 0; i < MAX_STATIC_REGIONS; i++)
    MaximumStaticRegionLevel = enzo::max(MaximumStaticRegionLevel, StaticRefineRegionLevel[i] + 1);
  dx = (DomainRightEdge[0] - DomainLeftEdge[0]) /
       (MetaData->TopGridDims[0] * pow(RefineBy, MaximumStaticRegionLevel));

  int face, side, dim1, dim2, NumberOfParticles = 0;
  PINT TotalNumberOfParticles, ParticlesLeft;
  FLOAT *ParticlePos[MAX_DIMENSION];

  // Count number of massive particles first, then allocate memory
  for (level = 0; level < MAX_DEPTH_OF_HIERARCHY; level++)
    for (Temp = LevelArray[level]; Temp; Temp = Temp->NextGridThisLevel)
      if (Temp->GridData->FindMassiveParticles(MinParticleMass, level, ParticlePos,
                                               NumberOfParticles, TRUE) == FAIL) {
        ENZO_FAIL("Error in grid::FindMassiveParticles(count).\n");
      }

  for (dim = 0; dim < MAX_DIMENSION; dim++)
    ParticlePos[dim] = new FLOAT[NumberOfParticles];

  NumberOfParticles = 0;
  for (level = 0; level < MAX_DEPTH_OF_HIERARCHY; level++)
    for (Temp = LevelArray[level]; Temp; Temp = Temp->NextGridThisLevel)
      if (Temp->GridData->FindMassiveParticles(MinParticleMass, level, ParticlePos,
                                               NumberOfParticles, FALSE) == FAIL) {
        ENZO_FAIL("Error in grid::FindMassiveParticles.\n");
      }

  // Step 3: Quantize particle positions and refine-region edges into integer
  // cell indices (`dx` units) and initialize removal flags.
  bool inside;
  bool *RemoveFlag = new bool[NumberOfParticles];
  int *CellPosition[MAX_DIMENSION];
  int RefineRegionLeftEdgeCell[MAX_DIMENSION], RefineRegionRightEdgeCell[MAX_DIMENSION];

  for (dim = 0; dim < MAX_DIMENSION; dim++) {
    CellPosition[dim] = new int[NumberOfParticles];
    for (i = 0; i < NumberOfParticles; i++)
      CellPosition[dim][i] = (int)(ParticlePos[dim][i] / dx);
    delete[] ParticlePos[dim];
  }

  for (i = 0; i < NumberOfParticles; i++)
    RemoveFlag[i] = false;

  for (dim = 0; dim < MAX_DIMENSION; dim++) {
    RefineRegionLeftEdgeCell[dim] = (int)(RefineRegionLeftEdge[dim] / dx);
    RefineRegionRightEdgeCell[dim] = (int)(RefineRegionRightEdge[dim] / dx);
  }

  // Step 4: Iteratively contract randomized faces in cell units until all
  // massive particles are excluded, synchronizing across MPI ranks.
  TotalNumberOfParticles = NumberOfParticles;
#ifdef USE_MPI
  CommunicationAllReduceValues(&TotalNumberOfParticles, 1, MPI_SUM);
#endif /* USE_MPI */

  int irand, threshold;
  PINT nRemoveLast, nRemoveTotal;
  int nRemoveCurrent, NumberToRemove;

  nRemoveTotal = INT_UNDEFINED;
  ParticlesLeft = TotalNumberOfParticles;
  if (rand_init == 0) {
    srand(time(NULL));
    rand_init = 1;
  }

  while (ParticlesLeft > 0) {
    nRemoveLast = nRemoveTotal;
    nRemoveTotal = 0;

    for (irand = 0; irand < 6; irand++) {
      // Randomize which face we pick in order to not favor refining
      // the first (x-dim) ones
      if (MyProcessorNumber == ROOT_PROCESSOR)
        face = rand() % 6;
      CommunicationBroadcastValue(&face, ROOT_PROCESSOR);
      dim = face / 2;
      side = face % 2;
      dim1 = (dim + 1) % MAX_DIMENSION;
      dim2 = (dim + 2) % MAX_DIMENSION;

      // Look for particles in the first and last slab of cells,
      // excluding the cells on edges.

      NumberToRemove = 0;
      if (side == 0) {
        // Left face

        threshold = RefineRegionLeftEdgeCell[dim] + 1;
        for (i = 0; i < NumberOfParticles; i++)
          if (!RemoveFlag[i])
            if (CellPosition[dim][i] <= threshold &&
                CellPosition[dim1][i] > RefineRegionLeftEdgeCell[dim1] &&
                CellPosition[dim1][i] < RefineRegionRightEdgeCell[dim1] &&
                CellPosition[dim2][i] > RefineRegionLeftEdgeCell[dim2] &&
                CellPosition[dim2][i] < RefineRegionRightEdgeCell[dim2])
              NumberToRemove++;

        if (NumberToRemove > 0 || nRemoveLast == 0) {
          nRemoveCurrent = 0;
          RefineRegionLeftEdgeCell[dim]++;
          for (i = 0; i < NumberOfParticles; i++)
            if (!RemoveFlag[i]) {
              inside = true;
              for (idim = 0; idim < MAX_DIMENSION; idim++)
                inside &= (CellPosition[idim][i] > RefineRegionLeftEdgeCell[idim] &&
                           CellPosition[idim][i] < RefineRegionRightEdgeCell[idim]);
              if (!inside) {
                RemoveFlag[i] = true;
                nRemoveCurrent++;
              }
            }  // ENDIF !RemoveFlag

          // If we've removed any particles in the case where we
          // didn't remove any particles in the previous pass
          // (nRemoveLast == 0), reset the counter.
          if (nRemoveCurrent > 0)
            nRemoveLast = INT_UNDEFINED;

        }  // ENDIF any particles to remove

      }  // ENDIF side == 0
      else {
        // Right face

        threshold = RefineRegionRightEdgeCell[dim] - 1;
        for (i = 0; i < NumberOfParticles; i++)
          if (!RemoveFlag[i])
            if (CellPosition[dim][i] >= threshold &&
                CellPosition[dim1][i] > RefineRegionLeftEdgeCell[dim1] &&
                CellPosition[dim1][i] < RefineRegionRightEdgeCell[dim1] &&
                CellPosition[dim2][i] > RefineRegionLeftEdgeCell[dim2] &&
                CellPosition[dim2][i] < RefineRegionRightEdgeCell[dim2])
              NumberToRemove++;

        if (NumberToRemove > 0 || nRemoveLast == 0) {
          nRemoveCurrent = 0;
          RefineRegionRightEdgeCell[dim]--;
          for (i = 0; i < NumberOfParticles; i++)
            if (!RemoveFlag[i]) {
              inside = true;
              for (idim = 0; idim < MAX_DIMENSION; idim++)
                inside &= (CellPosition[idim][i] > RefineRegionLeftEdgeCell[idim] &&
                           CellPosition[idim][i] < RefineRegionRightEdgeCell[idim]);
              if (!inside) {
                RemoveFlag[i] = true;
                nRemoveCurrent++;
              }
            }  // ENDIF !RemoveFlag

          // If we've removed any particles in the case where we
          // didn't remove any particles in the previous pass
          // (nRemoveLast == 0), reset the counter.
          if (nRemoveCurrent > 0)
            nRemoveLast = INT_UNDEFINED;

        }  // ENDIF any particles to remove

      }  // ENDELSE side == 0

      nRemoveTotal += NumberToRemove;
      ParticlesLeft = 0;
      for (i = 0; i < NumberOfParticles; i++)
        if (!RemoveFlag[i])
          ParticlesLeft++;

      // Synchronize over all processors with two concurrent non-blocking reductions
#ifdef USE_MPI
      {
        std::int64_t sum_in = static_cast<std::int64_t>(ParticlesLeft);
        std::int64_t sum_out = 0;
        std::int64_t min_in[7] = {
            static_cast<std::int64_t>(nRemoveLast),
            -static_cast<std::int64_t>(RefineRegionLeftEdgeCell[0]),
            -static_cast<std::int64_t>(RefineRegionLeftEdgeCell[1]),
            -static_cast<std::int64_t>(RefineRegionLeftEdgeCell[2]),
            static_cast<std::int64_t>(RefineRegionRightEdgeCell[0]),
            static_cast<std::int64_t>(RefineRegionRightEdgeCell[1]),
            static_cast<std::int64_t>(RefineRegionRightEdgeCell[2]),
        };
        std::int64_t min_out[7] = {0, 0, 0, 0, 0, 0, 0};
        enzo::mpi::AsyncReduction<std::int64_t> sum_red;
        enzo::mpi::AsyncReduction<std::int64_t> min_red;
        sum_red.start_allreduce(&sum_in, &sum_out, 1, MPI_SUM, MPI_COMM_WORLD);
        min_red.start_allreduce(min_in, min_out, 7, MPI_MIN, MPI_COMM_WORLD);
        sum_red.wait();
        min_red.wait();
        ParticlesLeft = static_cast<PINT>(sum_out);
        nRemoveLast = static_cast<PINT>(min_out[0]);
        RefineRegionLeftEdgeCell[0] = static_cast<int>(-min_out[1]);
        RefineRegionLeftEdgeCell[1] = static_cast<int>(-min_out[2]);
        RefineRegionLeftEdgeCell[2] = static_cast<int>(-min_out[3]);
        RefineRegionRightEdgeCell[0] = static_cast<int>(min_out[4]);
        RefineRegionRightEdgeCell[1] = static_cast<int>(min_out[5]);
        RefineRegionRightEdgeCell[2] = static_cast<int>(min_out[6]);
      }
#endif /* USE_MPI */

      //      if (debug) {
      //	printf("LeftEdge = %" ISYM" %" ISYM" %" ISYM"\n", RefineRegionLeftEdgeCell[0],
      //	       RefineRegionLeftEdgeCell[1], RefineRegionLeftEdgeCell[2]);
      //	printf("RightEdge = %" ISYM" %" ISYM" %" ISYM"\n", RefineRegionRightEdgeCell[0],
      //	       RefineRegionRightEdgeCell[1], RefineRegionRightEdgeCell[2]);
      //	printf("dim %" ISYM", side %" ISYM" :: removed %" ISYM", %" ISYM" particles left\n",
      //	       dim, side, NumberToRemove, ParticlesLeft);
      //      }

      if (ParticlesLeft == 0)
        break;

      for (dim = 0; dim < MAX_DIMENSION; dim++)
        if (RefineRegionLeftEdgeCell[dim] >= RefineRegionRightEdgeCell[dim]) {
          enzo::print(stderr, "Refine region collapsed to nothing!\n");
          enzo::print(stderr, "RefineRegionLeftEdgeCell = {} {} {}\n", RefineRegionLeftEdgeCell[0],
                      RefineRegionLeftEdgeCell[1], RefineRegionLeftEdgeCell[2]);
          enzo::print(stderr, "RefineRegionRightEdgeCell = {} {} {}\n",
                      RefineRegionRightEdgeCell[0], RefineRegionRightEdgeCell[1],
                      RefineRegionRightEdgeCell[2]);
          ENZO_FAIL("Refine region collapsed to nothing!\n");
        }

    }  // ENDFOR region faces

    // Synchronize over all processors
#ifdef USE_MPI
    CommunicationAllReduceValues(&nRemoveTotal, 1, MPI_SUM);
#endif /* USE_MPI */

  }  // ENDWHILE particles left

  // Step 5: Convert shrunk cell bounds back to domain code coordinates and
  // free temporary particle buffers.
  for (dim = 0; dim < MAX_DIMENSION; dim++) {
    RefineRegionLeftEdge[dim] = RefineRegionLeftEdgeCell[dim] * dx;
    RefineRegionRightEdge[dim] = RefineRegionRightEdgeCell[dim] * dx;
  }

  if (MyProcessorNumber == ROOT_PROCESSOR && TotalNumberOfParticles > 0) {
    enzo::print("AdjustRefineRegion: Changed RefineRegionLeftEdge to [{:f} {:f} {:f}]\n",
                RefineRegionLeftEdge[0], RefineRegionLeftEdge[1], RefineRegionLeftEdge[2]);
    enzo::print("AdjustRefineRegion: Changed RefineRegionRightEdge to [{:f} {:f} {:f}]\n",
                RefineRegionRightEdge[0], RefineRegionRightEdge[1], RefineRegionRightEdge[2]);
  }

  delete[] RemoveFlag;
  for (dim = 0; dim < MAX_DIMENSION; dim++)
    delete[] CellPosition[dim];

  return SUCCESS;
}
