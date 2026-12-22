/***********************************************************************
/
/  COMMUNICATION ROUTINE: COLLECT & TRANSFER ACTIVE PARTICLES
/
/  written by: John Wise
/  date:       May, 2009
/  modified:   Regular SoA particle branches retired in PR 10B in favor of
/              RankParticleRebin; Star linked-list branches retired in PR 10D
/              in favor of RankStarTable; retains ActiveParticle collection
/              until PR 10E.
/
************************************************************************/

#ifdef USE_MPI
#include "mpi.h"
#endif /* USE_MPI */

#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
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
#include "FastSiblingLocator.h"
#include "TopGridData.h"
#include "Hierarchy.h"
#include "LevelHierarchy.h"
#include "ActiveParticle.h"
#include "SortCompareFunctions.h"
#include "CommunicationUtilities.h"

int GenerateGridArray(LevelHierarchyEntry *LevelArray[], int level, HierarchyEntry **Grids[]);
int FastSiblingLocatorInitialize(ChainingMeshStructure *Mesh, int Rank, int TopGridDims[]);
int FastSiblingLocatorFinalize(ChainingMeshStructure *Mesh);
int CommunicationShareActiveParticles(int *NumberToMove,
                                      ActiveParticleList<ActiveParticleType> &SendList,
                                      int &NumberOfReceives,
                                      ActiveParticleList<ActiveParticleType> &SharedList,
                                      HierarchyEntry *const *TargetGrids = NULL,
                                      int NumTargetGrids = 0);

int CommunicationCollectParticles(LevelHierarchyEntry *LevelArray[], int level,
                                  bool ParticlesAreLocal, bool SyncNumberOfParticles,
                                  [[maybe_unused]] bool MoveStars, int CollectMode) {
  if (EnabledActiveParticlesCount <= 0) {
    return SUCCESS;
  }

  std::vector<HierarchyEntry *> GridHierarchyPointer_vec;
  std::vector<HierarchyEntry *> SubgridHierarchyPointer_vec;
  GridHierarchyPointer_vec.reserve(64);
  SubgridHierarchyPointer_vec.reserve(64);

  int NumberOfGrids = 0;
  for (LevelHierarchyEntry *Temp = LevelArray[level]; Temp != NULL;
       Temp = Temp->NextGridThisLevel) {
    if (level == 0) {
      Temp->GridHierarchyEntry->GridData->SetGridID(NumberOfGrids);
    }
    GridHierarchyPointer_vec.push_back(Temp->GridHierarchyEntry);
    ++NumberOfGrids;
  }

  int NumberOfSubgrids = 0;
  if (level < MAX_DEPTH_OF_HIERARCHY - 1) {
    for (LevelHierarchyEntry *Temp = LevelArray[level + 1]; Temp != NULL;
         Temp = Temp->NextGridThisLevel) {
      Temp->GridData->SetGridID(NumberOfSubgrids);
      SubgridHierarchyPointer_vec.push_back(Temp->GridHierarchyEntry);
      ++NumberOfSubgrids;
    }
  }

  HierarchyEntry **GridHierarchyPointer = GridHierarchyPointer_vec.data();
  HierarchyEntry **SubgridHierarchyPointer = SubgridHierarchyPointer_vec.data();

  ActiveParticleList<ActiveParticleType> APSendList;
  ActiveParticleList<ActiveParticleType> APSharedList;

  int APNumberOfReceives = 0;
  std::vector<int> APNumberToMove(static_cast<std::size_t>(NumberOfProcessors), 0);
  int Zero = 0;

  if (CollectMode == SUBGRIDS_LOCAL || CollectMode == SUBGRIDS_GLOBAL || CollectMode == ALLGRIDS) {
    if (NumberOfSubgrids == 0) {
      return SUCCESS;
    }

    std::vector<grid *> SubgridPointers(static_cast<std::size_t>(NumberOfSubgrids));
    for (int j = 0; j < NumberOfSubgrids; ++j) {
      SubgridPointers[static_cast<std::size_t>(j)] = SubgridHierarchyPointer[j]->GridData;
    }
    const bool KeepLocal = (CollectMode == SUBGRIDS_LOCAL);
    const int ZeroOnAllProcs = ParticlesAreLocal ? FALSE : TRUE;

    std::vector<int> active_parents;
    active_parents.reserve(static_cast<std::size_t>(NumberOfGrids));
    for (int j = 0; j < NumberOfGrids; ++j) {
      if (GridHierarchyPointer[j]->NextGridNextLevel != NULL &&
          GridHierarchyPointer[j]->GridData->ReturnNumberOfActiveParticles() > 0) {
        active_parents.push_back(j);
      }
    }

    for (int gj : active_parents) {
      GridHierarchyPointer[gj]->GridData->ZeroSolutionUnderSubgrid(NULL, ZERO_UNDER_SUBGRID_FIELD,
                                                                   1.0, ZeroOnAllProcs);
      for (HierarchyEntry *sg = GridHierarchyPointer[gj]->NextGridNextLevel; sg != NULL;
           sg = sg->NextGridThisLevel) {
        const int tid_id = sg->GridData->GetGridID();
        GridHierarchyPointer[gj]->GridData->ZeroSolutionUnderSubgrid(
            sg->GridData, ZERO_UNDER_SUBGRID_FIELD, Real(tid_id + 1), ZeroOnAllProcs);
      }
      int *aptm = APNumberToMove.data();
      GridHierarchyPointer[gj]->GridData->TransferSubgridActiveParticles(
          SubgridPointers.data(), NumberOfSubgrids, aptm, Zero, Zero, APSendList, KeepLocal,
          ParticlesAreLocal, COPY_OUT, FALSE, TRUE);
    }

    std::fill(APNumberToMove.begin(), APNumberToMove.end(), 0);

    int APCounter = 0;
    for (int gj : active_parents) {
      int *aptm = APNumberToMove.data();
      GridHierarchyPointer[gj]->GridData->TransferSubgridActiveParticles(
          SubgridPointers.data(), NumberOfSubgrids, aptm, APCounter, Zero, Zero, APSendList,
          KeepLocal, ParticlesAreLocal, COPY_OUT, FALSE, FALSE);
      GridHierarchyPointer[gj]->GridData->FreeBaryonFieldSlot(
          GridHierarchyPointer[gj]->GridData->ReturnNumberOfBaryonFields());
    }

    if (KeepLocal) {
      APSharedList = APSendList;
      APNumberOfReceives = APNumberToMove[static_cast<std::size_t>(MyProcessorNumber)];
      APSharedList.sort_grid(0, APNumberOfReceives);
    } else {
      CommunicationShareActiveParticles(APNumberToMove.data(), APSendList, APNumberOfReceives,
                                        APSharedList, SubgridHierarchyPointer, NumberOfSubgrids);
    }

    if (APNumberOfReceives > 0) {
      int jstart = 0;
      int jend = 0;
      int *aptm = APNumberToMove.data();
      for (int j = 0; j < NumberOfSubgrids && jend < APNumberOfReceives; ++j) {
        while (APSharedList[jend]->ReturnGridID() <= j) {
          ++jend;
          if (jend == APNumberOfReceives) {
            break;
          }
        }
        if (jstart < jend) {
          SubgridPointers[static_cast<std::size_t>(j)]->TransferSubgridActiveParticles(
              SubgridPointers.data(), NumberOfSubgrids, aptm, jstart, jend, APSharedList, KeepLocal,
              ParticlesAreLocal, COPY_IN);
        }
        jstart = jend;
      }
    }
  }

  if ((CollectMode == SIBLINGS_ONLY || CollectMode == ALLGRIDS) && NumberOfProcessors > 1) {
    std::fill(APNumberToMove.begin(), APNumberToMove.end(), 0);
    int StartNum = 0;
    int *aptm = APNumberToMove.data();
    for (int j = 0; j < NumberOfGrids; ++j) {
      GridHierarchyPointer[j]->GridData->CollectActiveParticles(j, aptm, StartNum, Zero, APSendList,
                                                                COPY_OUT);
    }

    APNumberOfReceives = 0;
    CommunicationShareActiveParticles(APNumberToMove.data(), APSendList, APNumberOfReceives,
                                      APSharedList, GridHierarchyPointer, NumberOfGrids);

    if (APNumberOfReceives > 0) {
      int jstart = 0;
      int jend = 0;
      for (int j = 0; j < NumberOfGrids && jend < APNumberOfReceives; ++j) {
        while (APSharedList[jend]->ReturnGridID() <= j) {
          ++jend;
          if (jend == APNumberOfReceives) {
            break;
          }
        }
        GridHierarchyPointer[j]->GridData->CollectActiveParticles(j, aptm, jstart, jend,
                                                                  APSharedList, COPY_IN);
        jstart = jend;
      }
    }

    if (!SyncNumberOfParticles) {
      for (int i = 0; i < NumberOfGrids; ++i) {
        if (MyProcessorNumber != GridHierarchyPointer[i]->GridData->ReturnProcessorNumber()) {
          GridHierarchyPointer[i]->GridData->SetNumberOfActiveParticles(0);
        }
      }
    }
  }

  return SUCCESS;
}

int CommunicationTransferSubgridSpecialObjects(LevelHierarchyEntry *LevelArray[],
                                               TopGridData *MetaData, int level) {
  if (EnabledActiveParticlesCount <= 0) {
    return SUCCESS;
  }

  HierarchyEntry **Grids = NULL;
  const int NumberOfGrids = GenerateGridArray(LevelArray, level, &Grids);
  if (NumberOfGrids <= 1) {
    delete[] Grids;
    return SUCCESS;
  }

  std::vector<grid *> GridPointers(static_cast<std::size_t>(NumberOfGrids));
  for (int i = 0; i < NumberOfGrids; ++i) {
    Grids[i]->GridData->SetGridID(i);
    GridPointers[static_cast<std::size_t>(i)] = Grids[i]->GridData;
  }

  ChainingMeshStructure ChainingMesh;
  FastSiblingLocatorInitialize(&ChainingMesh, MetaData->TopGridRank, MetaData->TopGridDims);
  FastSiblingLocatorAddGrids(&ChainingMesh, GridPointers.data(), NumberOfGrids);

  std::vector<int> APNumberToMove(static_cast<std::size_t>(NumberOfProcessors), 0);
  ActiveParticleList<ActiveParticleType> APSendList;
  ActiveParticleList<ActiveParticleType> APSharedList;
  int Zero = 0;

  std::vector<int> active_grids;
  active_grids.reserve(static_cast<std::size_t>(NumberOfGrids));
  for (int g1 = 0; g1 < NumberOfGrids; ++g1) {
    grid *g = Grids[g1]->GridData;
    if (g->ReturnProcessorNumber() != MyProcessorNumber ||
        g->ReturnNumberOfActiveParticles() <= 0) {
      continue;
    }
    active_grids.push_back(g1);
    SiblingGridList SiblingList;
    g->FastSiblingLocatorFindSiblings(&ChainingMesh, &SiblingList,
                                      MetaData->LeftFaceBoundaryCondition,
                                      MetaData->RightFaceBoundaryCondition);
    g->ZeroSolutionUnderSubgrid(NULL, ZERO_UNDER_SUBGRID_FIELD);
    for (int g2 = 0; g2 < SiblingList.NumberOfSiblings; ++g2) {
      if (g != SiblingList.GridList[g2]) {
        const int id = SiblingList.GridList[g2]->GetGridID();
        g->ZeroSolutionUnderSubgrid(SiblingList.GridList[g2], ZERO_UNDER_SUBGRID_FIELD,
                                    Real(id + 1), FALSE, TRUE);
      }
    }
    delete[] SiblingList.GridList;

    int *aptm = APNumberToMove.data();
    g->TransferSubgridActiveParticles(GridPointers.data(), NumberOfGrids, aptm, Zero, Zero,
                                      APSendList, false, true, COPY_OUT, TRUE, TRUE);
  }

  FastSiblingLocatorFinalize(&ChainingMesh);

  std::fill(APNumberToMove.begin(), APNumberToMove.end(), 0);
  int APCounter = 0;
  for (int g1 : active_grids) {
    grid *g = Grids[g1]->GridData;
    int *aptm = APNumberToMove.data();
    g->TransferSubgridActiveParticles(GridPointers.data(), NumberOfGrids, aptm, APCounter, Zero,
                                      Zero, APSendList, false, true, COPY_OUT, TRUE, FALSE);
    g->FreeBaryonFieldSlot(g->ReturnNumberOfBaryonFields());
  }

  int APNumberOfReceives = 0;
  CommunicationShareActiveParticles(APNumberToMove.data(), APSendList, APNumberOfReceives,
                                    APSharedList, Grids, NumberOfGrids);

  if (APNumberOfReceives > 0) {
    int ap_start = 0;
    int ap_end = 0;
    int *aptm = APNumberToMove.data();
    for (int j = 0; j < NumberOfGrids && ap_end < APNumberOfReceives; ++j) {
      while (APSharedList[ap_end]->ReturnGridID() <= j) {
        ++ap_end;
        if (ap_end == APNumberOfReceives) {
          break;
        }
      }
      if (ap_end > ap_start) {
        GridPointers[static_cast<std::size_t>(j)]->TransferSubgridActiveParticles(
            GridPointers.data(), NumberOfGrids, aptm, ap_start, ap_end, APSharedList, false, true,
            COPY_IN, TRUE);
      }
      ap_start = ap_end;
    }
  }

  delete[] Grids;
  return SUCCESS;
}
