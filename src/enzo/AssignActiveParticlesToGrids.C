/***********************************************************************
/
/  AssignActiveParticlesToGrids:
/  Assigning a list of active particles to the appropriate grid.
/
/  written by: Nathan Goldbaum
/  date:       June, 2012
/  modified1:
/
/  PURPOSE: Given a list of active particles, this function will 
/           traverse the hierarchy and assign them to the appropriate 
/           grid.  If a particle with the same ID as the one under 
/           consideration is already assigned to the wrong grid, that 
/           particle is deleted.  If the particle is already assigned 
/           to the correct grid, the mirrored particle is updated.
/
************************************************************************/

#ifdef USE_MPI
#endif

#include "preincludes.h"

#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "units.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "ActiveParticle.h"
#include "Hierarchy.h"
#include "LevelHierarchy.h"
#include "TopGridData.h"
#include "CommunicationUtilities.h"
#include "phys_constants.h"

#define NO_DEBUG_ASSIGN

Eint GenerateGridArray(LevelHierarchyEntry *LevelArray[], Eint level, HierarchyEntry **Grids[]);
Eint CommunicationSyncNumberOfParticles(HierarchyEntry *GridHierarchyPointer[], Eint NumberOfGrids);

Eint AssignActiveParticlesToGrids(ActiveParticleList<ActiveParticleType> &ParticleList,
                                  Eint nParticles, LevelHierarchyEntry *LevelArray[]) {
  Eint LevelMax, SavedGrid, NumberOfGrids = -1, i, level, NumberOfLevelGrids = -1, gridnum;
  Eint dim;
#ifdef USE_MPI
  Eint GlobalLevelMax = -1, SavedGridOffProc = -1;
#endif
  HierarchyEntry **LevelGrids = NULL;
  FLOAT *pos, pos1[3];

  FLOAT period[3];
  for (dim = 0; dim < 3; dim++) {
    period[dim] = DomainRightEdge[dim] - DomainLeftEdge[dim];
  }

  for (i = 0; i < nParticles; i++) {
    pos = ParticleList[i]->ReturnPosition();
    for (dim = 0; dim < 3; dim++) {
      if (IsDomainPeriodicAxis(dim) && period[dim] > FLOAT(0.0)) {
        FLOAT rel = fmod(pos[dim] - DomainLeftEdge[dim], period[dim]);
        if (rel < FLOAT(0.0)) {
          rel += period[dim];
        }
        pos1[dim] = DomainLeftEdge[dim] + rel;
      } else {
        pos1[dim] = pos[dim];
      }
    }
    // Find the grid and processor this particle lives on
    LevelMax = SavedGrid = -1;
#ifdef USE_MPI
    GlobalLevelMax = SavedGridOffProc = -1;
#endif
    for (level = 0; level < MAX_DEPTH_OF_HIERARCHY; level++) {
      NumberOfLevelGrids = GenerateGridArray(LevelArray, level, &LevelGrids);
      for (gridnum = 0; gridnum < NumberOfLevelGrids; gridnum++) {
        if (LevelGrids[gridnum]->GridData->PointInGrid(pos1) == true) {
#ifdef USE_MPI
          SavedGridOffProc = gridnum;
#endif
          if (LevelGrids[gridnum]->GridData->ReturnProcessorNumber() == MyProcessorNumber) {
            if (LevelGrids[gridnum]->GridData->isLocal() == true) {
              SavedGrid = gridnum;
              LevelMax = level;
            }
          }
#ifdef USE_MPI
          GlobalLevelMax = level;
#endif
        }  // if MyProc
      }  // for gridnum
      delete[] LevelGrids;
      LevelGrids = NULL;
    }

    /* Assign the merged particles to grids. */

    if (NumberOfProcessors == 1) {
      if (LevelMax < 0 || SavedGrid < 0) {
        ENZO_VFAIL(
            "AssignActiveParticlesToGrids: particle ID {} at ({:g}, {:g}, {:g}) fell outside all "
            "grids (LevelMax={}, SavedGrid={}).\n",
            ParticleList[i]->ReturnID(), pos1[0], pos1[1], pos1[2], LevelMax, SavedGrid)
      }
      grid *OldGrid = ParticleList[i]->ReturnCurrentGrid();
      Eint ID = ParticleList[i]->ReturnID();
      NumberOfGrids = GenerateGridArray(LevelArray, LevelMax, &LevelGrids);

      OldGrid->RemoveActiveParticle(ID, LevelGrids[SavedGrid]->GridData->ReturnProcessorNumber());
      if (LevelGrids[SavedGrid]->GridData->AddActiveParticle(
              static_cast<ActiveParticleType *>(ParticleList[i])) == FAIL)
        ENZO_FAIL("Active particle grid assignment failed!\n");
    } else {
#ifdef USE_MPI
      if (GlobalLevelMax < 0 || SavedGridOffProc < 0) {
        ENZO_VFAIL(
            "AssignActiveParticlesToGrids: particle ID {} at ({:g}, {:g}, {:g}) fell outside all "
            "grids (GlobalLevelMax={}, SavedGridOffProc={}).\n",
            ParticleList[i]->ReturnID(), pos1[0], pos1[1], pos1[2], GlobalLevelMax,
            SavedGridOffProc)
      }
      NumberOfGrids = GenerateGridArray(LevelArray, GlobalLevelMax, &LevelGrids);
      // We're moving it, make sure that the particle position is fixed (if required).
      ParticleList[i]->SetPositionPeriod(period);
      // Below this effectively removes the particle from the sending proc.
      grid *OldGrid = ParticleList[i]->ReturnCurrentGrid();
      Eint ID = ParticleList[i]->ReturnID();
      OldGrid->RemoveActiveParticle(
          ID, LevelGrids[SavedGridOffProc]->GridData->ReturnProcessorNumber());
      // if this is the receiving proc, add it.
      if (LevelMax == GlobalLevelMax) {
        if (LevelGrids[SavedGrid]->GridData->AddActiveParticle(
                static_cast<ActiveParticleType *>(ParticleList[i])) == FAIL) {
          ENZO_FAIL("Active particle grid assignment failed");
        }
      }
      LevelMax = GlobalLevelMax;
#endif  // endif parallel
    }  // end else

    /* Sync the updated particle counts accross all proccessors */

    CommunicationSyncNumberOfParticles(LevelGrids, NumberOfGrids);

    delete[] LevelGrids;
  }

  return SUCCESS;
}
