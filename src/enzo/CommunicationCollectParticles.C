/***********************************************************************
/
/  COMMUNICATION ROUTINE: COLLECT & TRANSFER STARS / ACTIVE PARTICLES
/
/  written by: John Wise
/  date:       May, 2009
/  modified:   Regular SoA particle branches retired in PR 10B in favor of
/              RankParticleRebin; retains Star and ActiveParticle linked-list
/              collection/sibling transfer until PRs 10D-10E.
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
#include "CommunicationUtilities.h"
#include "SortCompareFunctions.h"

int GenerateGridArray(LevelHierarchyEntry *LevelArray[], int level, HierarchyEntry **Grids[]);
int FastSiblingLocatorInitialize(ChainingMeshStructure *Mesh, int Rank, int TopGridDims[]);
int FastSiblingLocatorFinalize(ChainingMeshStructure *Mesh);
int CommunicationSyncNumberOfParticles(HierarchyEntry *GridHierarchyPointer[], int NumberOfGrids);
int CommunicationSyncNumberOfParticles(HierarchyEntry *GridHierarchyPointer1[], int NumberOfGrids1,
                                       HierarchyEntry *GridHierarchyPointer2[], int NumberOfGrids2);
int CommunicationShareStars(int *NumberToMove, star_data *&SendList, int &NumberOfReceives,
                            star_data *&SharedList);
int CommunicationShareActiveParticles(int *NumberToMove,
                                      ActiveParticleList<ActiveParticleType> &SendList,
                                      int &NumberOfReceives,
                                      ActiveParticleList<ActiveParticleType> &SharedList,
                                      HierarchyEntry *const *TargetGrids = NULL,
                                      int NumTargetGrids = 0);

int CommunicationCollectParticles(LevelHierarchyEntry *LevelArray[], int level,
                                  bool ParticlesAreLocal, bool SyncNumberOfParticles,
                                  bool MoveStars, int CollectMode) {
  const bool has_stars = MoveStars && (G_TotalNumberOfStars > 0 || NumberOfStarParticles > 0);
  const bool has_aps = (EnabledActiveParticlesCount > 0);
  if (!has_stars && !has_aps) {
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

  star_data *StarSendList = NULL;
  star_data *StarSharedList = NULL;
  ActiveParticleList<ActiveParticleType> APSendList;
  ActiveParticleList<ActiveParticleType> APSharedList;

  int APNumberOfReceives = 0;
  int StarNumberOfReceives = 0;
  int TotalStars = 0;
  std::vector<int> StarsToMove(static_cast<std::size_t>(NumberOfProcessors), 0);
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
      if (GridHierarchyPointer[j]->NextGridNextLevel != NULL) {
        const int ns = has_stars ? GridHierarchyPointer[j]->GridData->ReturnNumberOfStars() : 0;
        const int nap =
            has_aps ? GridHierarchyPointer[j]->GridData->ReturnNumberOfActiveParticles() : 0;
        if (ns > 0 || nap > 0) {
          active_parents.push_back(j);
        }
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
      int *stm = StarsToMove.data();
      int *aptm = APNumberToMove.data();
      if (has_stars) {
        GridHierarchyPointer[gj]->GridData->TransferSubgridStars(
            SubgridPointers.data(), NumberOfSubgrids, stm, Zero, Zero, StarSendList, KeepLocal,
            ParticlesAreLocal, COPY_OUT, FALSE, TRUE);
      }
      if (has_aps) {
        GridHierarchyPointer[gj]->GridData->TransferSubgridActiveParticles(
            SubgridPointers.data(), NumberOfSubgrids, aptm, Zero, Zero, APSendList, KeepLocal,
            ParticlesAreLocal, COPY_OUT, FALSE, TRUE);
      }
    }

    TotalStars = 0;
    for (int p = 0; p < NumberOfProcessors; ++p) {
      TotalStars += StarsToMove[static_cast<std::size_t>(p)];
      StarsToMove[static_cast<std::size_t>(p)] = 0;
      APNumberToMove[static_cast<std::size_t>(p)] = 0;
    }
    if (TotalStars > 0) {
      StarSendList = new star_data[TotalStars];
    }

    int StarCounter = 0;
    int APCounter = 0;
    for (int gj : active_parents) {
      int *stm = StarsToMove.data();
      int *aptm = APNumberToMove.data();
      if (has_stars) {
        GridHierarchyPointer[gj]->GridData->TransferSubgridStars(
            SubgridPointers.data(), NumberOfSubgrids, stm, StarCounter, Zero, Zero, StarSendList,
            KeepLocal, ParticlesAreLocal, COPY_OUT, FALSE, FALSE);
      }
      if (has_aps) {
        GridHierarchyPointer[gj]->GridData->TransferSubgridActiveParticles(
            SubgridPointers.data(), NumberOfSubgrids, aptm, APCounter, Zero, Zero, APSendList,
            KeepLocal, ParticlesAreLocal, COPY_OUT, FALSE, FALSE);
      } else {
        GridHierarchyPointer[gj]->GridData->FreeBaryonFieldSlot(
            GridHierarchyPointer[gj]->GridData->ReturnNumberOfBaryonFields());
      }
    }

    if (KeepLocal) {
      if (has_stars) {
        StarSharedList = StarSendList;
        StarNumberOfReceives = StarsToMove[static_cast<std::size_t>(MyProcessorNumber)];
        if (StarNumberOfReceives > 1) {
          std::sort(StarSharedList, StarSharedList + StarNumberOfReceives, cmp_star_grid());
        }
      }
      if (has_aps) {
        APSharedList = APSendList;
        APNumberOfReceives = APNumberToMove[static_cast<std::size_t>(MyProcessorNumber)];
        APSharedList.sort_grid(0, APNumberOfReceives);
      }
    } else {
      if (has_stars) {
        CommunicationShareStars(StarsToMove.data(), StarSendList, StarNumberOfReceives,
                                StarSharedList);
      }
      if (has_aps) {
        CommunicationShareActiveParticles(APNumberToMove.data(), APSendList, APNumberOfReceives,
                                          APSharedList, SubgridHierarchyPointer, NumberOfSubgrids);
      }
    }

    if (has_stars && StarNumberOfReceives > 0) {
      int jstart = 0;
      int jend = 0;
      int *stm = StarsToMove.data();
      for (int j = 0; j < NumberOfSubgrids && jend < StarNumberOfReceives; ++j) {
        while (StarSharedList[jend].grid <= j) {
          ++jend;
          if (jend == StarNumberOfReceives) {
            break;
          }
        }
        SubgridPointers[static_cast<std::size_t>(j)]->TransferSubgridStars(
            SubgridPointers.data(), NumberOfSubgrids, stm, jstart, jend, StarSharedList, KeepLocal,
            ParticlesAreLocal, COPY_IN);
        jstart = jend;
      }
    }

    if (has_aps && APNumberOfReceives > 0) {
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

    if (StarSendList != StarSharedList) {
      delete[] StarSendList;
    }
    delete[] StarSharedList;
    StarSendList = NULL;
    StarSharedList = NULL;
  }

  if ((CollectMode == SIBLINGS_ONLY || CollectMode == ALLGRIDS) && NumberOfProcessors > 1) {
    int TotalStarsToMove = 0;
    for (int i = 0; i < NumberOfGrids; ++i) {
      if (GridHierarchyPointer[i]->GridData->ReturnProcessorNumber() != MyProcessorNumber) {
        if (has_stars) {
          TotalStarsToMove += GridHierarchyPointer[i]->GridData->ReturnNumberOfStars();
        }
      }
    }

    if (TotalStarsToMove > 0) {
      StarSendList = new star_data[TotalStarsToMove];
    }
    std::fill(StarsToMove.begin(), StarsToMove.end(), 0);
    std::fill(APNumberToMove.begin(), APNumberToMove.end(), 0);

    if (has_stars) {
      int StartNum = 0;
      int *stm = StarsToMove.data();
      for (int j = 0; j < NumberOfGrids; ++j) {
        GridHierarchyPointer[j]->GridData->CollectStars(j, stm, StartNum, Zero, StarSendList,
                                                        COPY_OUT);
      }
    }
    if (has_aps) {
      int StartNum = 0;
      int *aptm = APNumberToMove.data();
      for (int j = 0; j < NumberOfGrids; ++j) {
        GridHierarchyPointer[j]->GridData->CollectActiveParticles(j, aptm, StartNum, Zero,
                                                                  APSendList, COPY_OUT);
      }
    }

    StarNumberOfReceives = 0;
    APNumberOfReceives = 0;
    if (has_stars) {
      CommunicationShareStars(StarsToMove.data(), StarSendList, StarNumberOfReceives,
                              StarSharedList);
    }
    if (has_aps) {
      CommunicationShareActiveParticles(APNumberToMove.data(), APSendList, APNumberOfReceives,
                                        APSharedList, GridHierarchyPointer, NumberOfGrids);
    }

    if (has_stars && StarNumberOfReceives > 0) {
      int jstart = 0;
      int jend = 0;
      int *stm = StarsToMove.data();
      for (int j = 0; j < NumberOfGrids && jend < StarNumberOfReceives; ++j) {
        while (StarSharedList[jend].grid <= j) {
          ++jend;
          if (jend == StarNumberOfReceives) {
            break;
          }
        }
        GridHierarchyPointer[j]->GridData->CollectStars(j, stm, jstart, jend, StarSharedList,
                                                        COPY_IN);
        jstart = jend;
      }
    }

    if (has_aps && APNumberOfReceives > 0) {
      int jstart = 0;
      int jend = 0;
      int *aptm = APNumberToMove.data();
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

    if (StarSendList != StarSharedList) {
      delete[] StarSendList;
    }
    delete[] StarSharedList;

    if (!SyncNumberOfParticles) {
      for (int i = 0; i < NumberOfGrids; ++i) {
        if (MyProcessorNumber != GridHierarchyPointer[i]->GridData->ReturnProcessorNumber()) {
          if (has_stars) {
            GridHierarchyPointer[i]->GridData->SetNumberOfStars(0);
          }
          if (has_aps) {
            GridHierarchyPointer[i]->GridData->SetNumberOfActiveParticles(0);
          }
        }
      }
    }
  }

  return SUCCESS;
}

int CommunicationTransferSubgridSpecialObjects(LevelHierarchyEntry *LevelArray[],
                                               TopGridData *MetaData, int level) {
  const bool has_stars = (G_TotalNumberOfStars > 0 || NumberOfStarParticles > 0);
  const bool has_aps = (EnabledActiveParticlesCount > 0);
  if (!has_stars && !has_aps) {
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

  std::vector<int> StarsToMove(static_cast<std::size_t>(NumberOfProcessors), 0);
  std::vector<int> APNumberToMove(static_cast<std::size_t>(NumberOfProcessors), 0);
  star_data *StarSendList = NULL;
  star_data *StarSharedList = NULL;
  ActiveParticleList<ActiveParticleType> APSendList;
  ActiveParticleList<ActiveParticleType> APSharedList;
  int Zero = 0;

  std::vector<int> active_grids;
  active_grids.reserve(static_cast<std::size_t>(NumberOfGrids));
  for (int g1 = 0; g1 < NumberOfGrids; ++g1) {
    grid *g = Grids[g1]->GridData;
    if (g->ReturnProcessorNumber() != MyProcessorNumber) {
      continue;
    }
    const int ns = has_stars ? g->ReturnNumberOfStars() : 0;
    const int nap = has_aps ? g->ReturnNumberOfActiveParticles() : 0;
    if (ns <= 0 && nap <= 0) {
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

    int *stm = StarsToMove.data();
    int *aptm = APNumberToMove.data();
    if (has_stars) {
      g->TransferSubgridStars(GridPointers.data(), NumberOfGrids, stm, Zero, Zero, StarSendList,
                              false, true, COPY_OUT, TRUE, TRUE);
    }
    if (has_aps) {
      g->TransferSubgridActiveParticles(GridPointers.data(), NumberOfGrids, aptm, Zero, Zero,
                                        APSendList, false, true, COPY_OUT, TRUE, TRUE);
    }
  }

  FastSiblingLocatorFinalize(&ChainingMesh);

  int TotalStars = 0;
  for (int p = 0; p < NumberOfProcessors; ++p) {
    TotalStars += StarsToMove[static_cast<std::size_t>(p)];
    StarsToMove[static_cast<std::size_t>(p)] = 0;
    APNumberToMove[static_cast<std::size_t>(p)] = 0;
  }
  if (TotalStars > 0) {
    StarSendList = new star_data[TotalStars];
  }

  int StarCounter = 0;
  int APCounter = 0;
  for (int g1 : active_grids) {
    grid *g = Grids[g1]->GridData;
    int *stm = StarsToMove.data();
    int *aptm = APNumberToMove.data();
    if (has_stars) {
      g->TransferSubgridStars(GridPointers.data(), NumberOfGrids, stm, StarCounter, Zero, Zero,
                              StarSendList, false, true, COPY_OUT, TRUE, FALSE);
    }
    if (has_aps) {
      g->TransferSubgridActiveParticles(GridPointers.data(), NumberOfGrids, aptm, APCounter, Zero,
                                        Zero, APSendList, false, true, COPY_OUT, TRUE, FALSE);
    } else {
      g->FreeBaryonFieldSlot(g->ReturnNumberOfBaryonFields());
    }
  }

  int StarNumberOfReceives = 0;
  int APNumberOfReceives = 0;
  if (has_stars) {
    CommunicationShareStars(StarsToMove.data(), StarSendList, StarNumberOfReceives, StarSharedList);
  }
  if (has_aps) {
    CommunicationShareActiveParticles(APNumberToMove.data(), APSendList, APNumberOfReceives,
                                      APSharedList, Grids, NumberOfGrids);
  }

  if (has_stars && StarNumberOfReceives > 0) {
    int kstart = 0;
    int kend = 0;
    int *stm = StarsToMove.data();
    for (int k = 0; k < NumberOfGrids && kend < StarNumberOfReceives; ++k) {
      while (StarSharedList[kend].grid <= k) {
        ++kend;
        if (kend == StarNumberOfReceives) {
          break;
        }
      }
      if (kend > kstart) {
        GridPointers[static_cast<std::size_t>(k)]->TransferSubgridStars(
            GridPointers.data(), NumberOfGrids, stm, kstart, kend, StarSharedList, false, true,
            COPY_IN, TRUE);
      }
      kstart = kend;
    }
  }

  if (has_aps && APNumberOfReceives > 0) {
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

  if (StarSendList != StarSharedList) {
    delete[] StarSendList;
  }
  delete[] StarSharedList;
  delete[] Grids;
  return SUCCESS;
}
