/***********************************************************************
/
/  EVOLVE PHOTONS FUNCTION
/
/  written by: Tom Abel
/  date:       May 2004
/  modified1:  November 2005 by John Wise (parallelized it)
/                
/
/  PURPOSE:
/    This routine is the main photon evolution function. 
/    From here we call first the routines that control the emission:
/    grid::Shine
/  while (stil_photons_to_update)
/    transport all photon packages local to a grid
/    communicate all surviving photon packages to their new parent grids. 
/  endwhile  
/
************************************************************************/

#ifdef USE_MPI
#include "mpi.h"
#endif /* USE_MPI */
#include <stdlib.h>
#include <stdio.h>
#include <math.h>
#include <algorithm>
#include <vector>
#include "preincludes.h"
#include "performance.h"
#include "ErrorExceptions.h"
#include "EnzoTiming.h"
#include "macros_and_parameters.h"
#include "EnzoOpenMP.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "RadiationSource.h"
#include "PhotonPackage.h"
#include "ListOfPhotonsToMove.h"
#include "Hierarchy.h"
#include "TopGridData.h"
#include "LevelHierarchy.h"
#include "GroupPhotonList.h"
#include "PhotonCommunication.h"
#include "CommunicationUtilities.h"

/* function prototypes */
void my_exit(Eint status);
Eint RadiationFieldCalculateRates(FLOAT Time);
Eint CommunicationReceiverPhotons(LevelHierarchyEntry *LevelArray[], bool local_transport,
                                  Eint &keep_transporting);
Eint CommunicationTransferPhotons(LevelHierarchyEntry *LevelArray[],
                                  ListOfPhotonsToMove **AllPhotons, char *kt_global,
                                  Eint &keep_transporting);
Eint RadiativeTransferLoadBalanceRevert(HierarchyEntry **Grids[], Eint *NumberOfGrids);
Eint CommunicationLoadBalancePhotonGrids(HierarchyEntry **Grids[], Eint *NumberOfGrids,
                                         Eint FirstTimeAfterRestart);
Eint RadiativeTransferMoveLocalPhotons(ListOfPhotonsToMove **AllPhotons, Eint &keep_transporting);
Eint GenerateGridArray(LevelHierarchyEntry *LevelArray[], Eint level, HierarchyEntry **Grids[]);
Eint InitializePhotonMessages(void);
Eint InitializePhotonCommunication(void);
Eint FinalizePhotonCommunication(void);
Eint KeepTransportingInitialize(char *&kt_global, bool initial_call);
Eint KeepTransportingFinalize(char *&kt_global, Eint keep_transporting);
Eint KeepTransportingCheck(char *&kt_global, Eint &keep_transporting);
Eint KeepTransportingSend(Eint keep_transporting);
RadiationSourceEntry *DeleteRadiationSource(RadiationSourceEntry *RS);
PhotonPackageEntry *DeletePhotonPackage(PhotonPackageEntry *PP);
Eint CreateSourceClusteringTree(Eint nShine, SuperSourceData *SourceList,
                                LevelHierarchyEntry *LevelArray[]);
Eint CommunicationSyncNumberOfPhotons(LevelHierarchyEntry *LevelArray[]);
Eint RadiativeTransferComputeTimestep(LevelHierarchyEntry *LevelArray[], TopGridData *MetaData,
                                      Real dtLevelAbove, Eint level);
Eint StarParticleFindAll(LevelHierarchyEntry *LevelArray[], Star *&AllStars);
Eint SetSubgridMarker(TopGridData &MetaData, LevelHierarchyEntry *LevelArray[], Eint level,
                      Eint UpdateReplicatedGridsOnly);
void PrintMemoryUsage(const char *str);
void fpcol(double *x, Eint n, Eint m, FILE *log_fptr);
double ReturnWallTime();
void EnzoSetGrackleRTIntermediateStep(Eint step);
void MergePhotonMoveLists(ListOfPhotonsToMove *&Node1, ListOfPhotonsToMove *&Node2);

#ifdef USE_MPI
Eint InitializePhotonReceive(Eint max_size, bool local_transport, MPI_Datatype MPI_PhotonType);
static Eint FirstTimeCalled = TRUE;
static MPI_Datatype MPI_PhotonList;
#endif

//#define NONBLOCKING_RT_OFF  // moved to a compile-time define
#define REPORT_PERF
#define MAX_ITERATIONS 5

#ifdef REPORT_PERF
#define START_PERF() tt0 = ReturnWallTime();
#else
#define START_PERF() ;
#endif
#ifdef REPORT_PERF
#define END_PERF(A)       \
  tt1 = ReturnWallTime(); \
  PerfCounter[A] += tt1 - tt0;
#else
#define END_PERF(A) ;
#endif

/* EvolvePhotons function */
Eint EvolvePhotons(TopGridData *MetaData, LevelHierarchyEntry *LevelArray[], Star *&AllStars,
                   FLOAT GridTime, Eint level, Eint LoopTime) {
  struct ThinGridList {
    grid *ThisGrid;
    ThinGridList *NextGrid;
  };

  bool FirstTime = true;

#ifdef REPORT_PERF
  double ep0, tt0, tt1, PerfCounter[14];
  ep0 = ReturnWallTime();
  for (Eint i = 0; i < 14; i++)
    PerfCounter[i] = 0;
#endif

  if (!RadiativeTransfer)
    return SUCCESS;

  /* Only call on the finest level */

  if (LevelArray[level + 1] != NULL && LoopTime)
    return SUCCESS;

  if (dtPhoton < 0)
    return SUCCESS;

  if (GridTime <= PhotonTime)
    return SUCCESS;

  LCAPERF_START("EvolvePhotons");
  TIMER_START("EvolvePhotons");
  enzo_omp::ScopedProfile prof_rt_total(enzo_omp::PROF_RT_TOTAL, level);

  /* Declarations */

#ifdef USE_MPI
  if (FirstTimeCalled) {
    MPI_Type_contiguous(sizeof(GroupPhotonList), MPI_BYTE, &MPI_PhotonList);
    MPI_Type_commit(&MPI_PhotonList);
    FirstTimeCalled = FALSE;
  }
#endif

  /* For early termination with a background, calculate background
     intensities */

  RadiationFieldCalculateRates(PhotonTime + 0.5 * dtPhoton);

  Eint i, lvl, GridNum;
  LevelHierarchyEntry *Temp;
  RadiationSourceEntry *RS;

  /* Find the finest grid that hosts each radiation source, and store
     them in a GridList */

  ThinGridList *RS_GridList, *NewNode, *TempGridList, *TailNode, *LastNode, *Destroyer;
  HierarchyEntry **Grids[MAX_DEPTH_OF_HIERARCHY];
  Eint nGrids[MAX_DEPTH_OF_HIERARCHY];
  for (lvl = 0; lvl < MAX_DEPTH_OF_HIERARCHY; lvl++)
    if (LevelArray[lvl] != NULL)
      nGrids[lvl] = GenerateGridArray(LevelArray, lvl, &Grids[lvl]);
    else
      nGrids[lvl] = 0;

  RS_GridList = new ThinGridList;
  RS_GridList->NextGrid = NULL;
  TailNode = RS_GridList;
  for (RS = GlobalRadiationSources->NextSource; RS; RS = RS->NextSource) {
    // Search for grid, if not defined. Skip sources that aren't born
    // for PhotonTest
    if (RS->GridID == INT_UNDEFINED && !(RS->CreationTime > PhotonTime && ProblemType == 50)) {
      for (lvl = MAX_DEPTH_OF_HIERARCHY - 1; lvl >= 0; lvl--) {
        for (GridNum = 0; GridNum < nGrids[lvl]; GridNum++) {
          if (MyProcessorNumber == Grids[lvl][GridNum]->GridData->ReturnProcessorNumber())
            if (Grids[lvl][GridNum]->GridData->PointInGrid(RS->Position)) {
              RS->GridID = GridNum;
              RS->GridLevel = lvl;
            }  // ENDIF PointInGrid
        }  // ENDFOR grids
      }  // ENDFOR level
    }  // ENDIF undefined grid

    /* Now we know which grid, we can add to the GridList */

    NewNode = new ThinGridList;
    if (RS->GridLevel != INT_UNDEFINED)
      NewNode->ThisGrid = Grids[RS->GridLevel][RS->GridID]->GridData;
    else
      NewNode->ThisGrid = NULL;
    NewNode->NextGrid = NULL;
    TailNode->NextGrid = NewNode;
    TailNode = NewNode;

  }  // ENDFOR RS

  /* Clear ray tracing timers */

  for (lvl = 0; lvl < MAX_DEPTH_OF_HIERARCHY; lvl++)
    for (i = 0; i < nGrids[lvl]; i++)
      Grids[lvl][i]->GridData->ResetCost(2);

  /**********************************************************************
                       MAIN RADIATION TRANSPORT LOOP
   **********************************************************************/

  Eint NumberOfSources = 0;
  bool DeleteSources = FALSE;

  while (GridTime > PhotonTime) {
    /* Recalculate timestep if this isn't the first loop.  We already
       did this in RadiativeTransferPrepare */

    FLOAT dtLevelAbove;
    if (!FirstTime) {
      dtLevelAbove = LevelArray[level]->GridData->ReturnTimeStep();
      RadiativeTransferComputeTimestep(LevelArray, MetaData, dtLevelAbove, level);
    }

    if (debug && LoopTime == TRUE)
      enzo::print("EvolvePhotons[{}]: dt = {:g}, Time = {:f}, ", level, dtPhoton, PhotonTime);

    /* delete source if we are passed (or before) their lifetime (only
       if not restarting).  We must remove the host grid from the grid
       list as well. */

    RS = GlobalRadiationSources->NextSource;
    LastNode = RS_GridList;
    TempGridList = RS_GridList->NextGrid;
    NumberOfSources = 0;
    DeleteSources = (FirstTime || !(RadiativeTransferAdaptiveTimestep == FALSE &&
                                    RadiativeTransferSourceClustering == TRUE));

    while (RS != NULL) {
      if (((RS->CreationTime + RS->LifeTime) < PhotonTime) && LoopTime == TRUE && DeleteSources) {
        if (debug) {
          enzo::print(stdout, "\nEvolvePhotons: Deleted Source on lifetime limit \n");
          enzo::print(stdout, "EvolvePhotons:  {:g} {:g} {} \n", RS->CreationTime, RS->LifeTime,
                      enzo::full_prec(PhotonTime));
        }
        RS = DeleteRadiationSource(RS);

        // Remove the grid from the list
        LastNode->NextGrid = TempGridList->NextGrid;
        Destroyer = TempGridList;
        TempGridList = TempGridList->NextGrid;
        delete Destroyer;

      } else {
        if (RS->CreationTime < PhotonTime)
          NumberOfSources++;  // count sources
        RS = RS->NextSource;
        LastNode = TempGridList;
        TempGridList = TempGridList->NextGrid;
      }
    }

    if (debug)
      enzo::print(stdout, "{} SRC(s)\n", NumberOfSources);

    if (NumberOfSources == 0) {
      PhotonTime += dtPhoton;
      continue;
    }

    /* Temporarily load balance grids according to the number of ray
     segments.  We'll move the grids back at the end of this
     routine */

    if (RadiativeTransferLoadBalance && NumberOfSources > 0) {
      CommunicationLoadBalancePhotonGrids(Grids, nGrids, MetaData->FirstTimestepAfterRestart);
    }

    /* Build flat list of local grids sorted by descending active size (LPT)
       to avoid per-level OpenMP barriers and straggler imbalance. */
    std::vector<grid *> AllLocalGrids;
    std::vector<grid *> AllLocalGridsNotTop;
    {
      Eint tot_n = 0;
      for (lvl = 0; lvl < MAX_DEPTH_OF_HIERARCHY; lvl++)
        tot_n += nGrids[lvl];
      AllLocalGrids.reserve(static_cast<std::size_t>(tot_n));
      AllLocalGridsNotTop.reserve(static_cast<std::size_t>(tot_n));
      for (lvl = MAX_DEPTH_OF_HIERARCHY - 1; lvl >= 0; lvl--) {
        for (i = 0; i < nGrids[lvl]; i++) {
          grid *g = Grids[lvl][i]->GridData;
          if (g->ReturnProcessorNumber() == MyProcessorNumber) {
            AllLocalGrids.push_back(g);
            if (lvl < MAX_DEPTH_OF_HIERARCHY - 1)
              AllLocalGridsNotTop.push_back(g);
          }
        }
      }
      auto cmp_desc = [](grid *a, grid *b) { return a->GetActiveSize() > b->GetActiveSize(); };
      std::sort(AllLocalGrids.begin(), AllLocalGrids.end(), cmp_desc);
      std::sort(AllLocalGridsNotTop.begin(), AllLocalGridsNotTop.end(), cmp_desc);
    }

    /* Initialize radiation fields */

    START_PERF();
    Eint rt_status = SUCCESS;
    const Eint n_all_loc = static_cast<Eint>(AllLocalGrids.size());
#ifdef _OPENMP
#pragma omp parallel for if (n_all_loc > 1) schedule(dynamic, 1)
#endif
    for (Eint gi = 0; gi < n_all_loc; gi++) {
      if (AllLocalGrids[gi]->InitializeRadiativeTransferFields() == FAIL) {
#ifdef _OPENMP
#pragma omp atomic write
#endif
        rt_status = FAIL;
      }
    }
    if (rt_status == FAIL) {
      ENZO_FAIL("Error in InitializeRadiativeTransferFields.\n");
    }
    END_PERF(0);

    /* create temperature fields for Compton heating */

    if (RadiationXRayComptonHeating) {
      rt_status = SUCCESS;
      for (lvl = MAX_DEPTH_OF_HIERARCHY - 1; lvl >= 0; lvl--) {
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
        for (i = 0; i < nGrids[lvl]; i++)
          if (Grids[lvl][i]->GridData->InitializeTemperatureFieldForComptonHeating() == FAIL) {
#ifdef _OPENMP
#pragma omp atomic write
#endif
            rt_status = FAIL;
          }
      }
      if (rt_status == FAIL) {
        ENZO_FAIL("Error in InitializeTemperatureFieldForComptonHeating.\n");
      }
    }
    /* Initialize Temperature Field for H2 shielding approximation */
    if (RadiativeTransferH2ShieldType == 1 || ProblemType == 50) {
      for (lvl = MAX_DEPTH_OF_HIERARCHY - 1; lvl >= 0; lvl--)
        for (Temp = LevelArray[lvl]; Temp; Temp = Temp->NextGridThisLevel)
          if (Temp->GridData->InitializeTemperatureFieldForH2Shield() == FAIL) {
            ENZO_FAIL("Error in InitializeTemperatureFieldForH2Shield.\n");
          }
    }

#if USE_H2II_LOOKUP
    /* Initialize Temperature Field for H2II cross section approximation */
    if (RadiativeTransferH2IIDiss == TRUE) {
      for (lvl = MAX_DEPTH_OF_HIERARCHY - 1; lvl >= 0; lvl--)
        for (Temp = LevelArray[lvl]; Temp; Temp = Temp->NextGridThisLevel)
          if (Temp->GridData->InitializeTemperatureFieldForH2IICrossSection() == FAIL) {
            ENZO_FAIL("Error in InitializeTemperatureFieldForH2II.\n");
          }
    }
#endif

    for (i = 0; i < 4; i++)
      EscapedPhotonCount[i] = 0.0;

    for (i = 0; i < MAX_NUMBER_OF_BARYON_FIELDS; i++)
      FieldsToInterpolate[i] = FALSE;

    if (NumberOfSources == 0) {
      PhotonTime += dtPhoton;
      continue;
    }

    /* Create tree that clusters the sources if requested.  While
       creating tree (type SuperSource), compute position of the super
       source in each leaf. */

    START_PERF();
    if (RadiativeTransferSourceClustering == TRUE) {
      CreateSourceClusteringTree(0, NULL, LevelArray);
    }
    END_PERF(1);

    // first identify sources and let them radiate
    RS = GlobalRadiationSources->NextSource;
    TempGridList = RS_GridList->NextGrid;

    START_PERF();
    while (RS != NULL) {
      if (TempGridList->ThisGrid != NULL)
        TempGridList->ThisGrid->Shine(RS);
      TempGridList = TempGridList->NextGrid;
      RS = RS->NextSource;
    }  // while still sources
    END_PERF(2);

#ifdef USE_MPI
    if (RadiativeTransferInterpolateField)
      CommunicationAllReduceValues(FieldsToInterpolate, MAX_NUMBER_OF_BARYON_FIELDS, MPI_MAX);
#endif /* USE_MPI */

    /* Initialize interpolated radiation fields */

    //  if (RadiativeTransferInterpolateField)
    //    for (lvl = 0; lvl < MAX_DEPTH_OF_HIERARCHY; lvl++)
    //      for (Temp = LevelArray[lvl]; Temp; Temp = Temp->NextGridThisLevel)
    //	if (Temp->GridData->AllocateInterpolatedRadiation() == FAIL) {
    //	  ENZO_FAIL("Error in grid->AllocateInterpolatedRadiation.\n");
    //	}

    /* Evolve all photons by fixed timestep. */

    ListOfPhotonsToMove *PhotonsToMove = new ListOfPhotonsToMove;
    PhotonsToMove->NextPackageToMove = NULL;

    Eint keep_transporting = 1;
    Eint local_keep_transporting = 1;
    Eint secondary_kt_check = TRUE, iteration = 0;
    char *kt_global = NULL;

    HierarchyEntry **Temp0;
    Eint nGrids0 = GenerateGridArray(LevelArray, 0, &Temp0);
    grid **Grids0 = new grid *[nGrids0];
    for (i = 0; i < nGrids0; i++)
      Grids0[i] = Temp0[i]->GridData;

    /* Initialize nonblocking communication */

    START_PERF();
    InitializePhotonCommunication();
    END_PERF(3);

    /* Transport the rays! */

    PrintMemoryUsage("EvolvePhotons -- before loop");

    const bool use_unified_local_rt =
        (NumberOfProcessors == 1 && !RadiativeTransferInterpolateField &&
         !RadiativeTransferLoadBalance && !RadiationXRayComptonHeating &&
         RadiativeTransferH2ShieldType != 1
#if USE_H2II_LOOKUP
         && RadiativeTransferH2IIDiss != TRUE
#endif
        );

    if (use_unified_local_rt) {
      START_PERF();
      TIMER_START("RayTracing");
      {
        enzo_omp::ScopedProfile prof_rt_tr(enzo_omp::PROF_RT_TRANSPORT, level);
        Eint unified_merges = 0;
        if (grid::EvolvePhotonsUnifiedLocal(Grids, nGrids, Grids0, nGrids0, unified_merges) ==
            FAIL) {
          ENZO_FAIL("Error in grid::EvolvePhotonsUnifiedLocal.\n");
        }
      }
      TIMER_STOP("RayTracing");
      END_PERF(4);
      secondary_kt_check = FALSE;
    }

    while (secondary_kt_check == TRUE && iteration++ < MAX_ITERATIONS) {
#ifdef NONBLOCKING_RT
      KeepTransportingInitialize(kt_global, initial_call);
      initial_call = false;
#endif

      while (keep_transporting != NO_TRANSPORT && keep_transporting != HALT_TRANSPORT) {
#ifndef NONBLOCKING_RT
        InitializePhotonMessages();
#endif
        keep_transporting = 0;
        PhotonsToMove->NextPackageToMove = NULL;
        START_PERF();
#ifndef NONBLOCKING_RT
        keep_transporting = 1;
#endif /* !NONBLOCKING_RT */

        TIMER_START("RayTracing");
        {
          enzo_omp::ScopedProfile prof_rt_tr(enzo_omp::PROF_RT_TRANSPORT, level);
          if (local_keep_transporting) {
            const int rt_max_t = enzo_omp::max_threads();
            struct ActiveRTGrid {
              grid *g;
              grid *parent;
              Eint gnum;
              Eint npkg;
            };
            std::vector<ActiveRTGrid> act_grids;
            for (lvl = MAX_DEPTH_OF_HIERARCHY - 1; lvl >= 0; lvl--) {
              if (nGrids[lvl] == 0)
                continue;
              act_grids.clear();
              Eint total_lvl_pkgs = 0;
              for (Eint gnum = 0; gnum < nGrids[lvl]; gnum++) {
                grid *g = Grids[lvl][gnum]->GridData;
                if (g->ReturnProcessorNumber() != MyProcessorNumber)
                  continue;
                PhotonPackageEntry *head = g->ReturnPhotonPackagePointer();
                if (head == NULL || head->NextPackage == NULL)
                  continue;
                const Eint npkg = g->ReturnNumberOfPhotonPackages();
                grid *pgrid = (Grids[lvl][gnum]->ParentGrid != NULL)
                                  ? Grids[lvl][gnum]->ParentGrid->GridData
                                  : NULL;
                act_grids.push_back({g, pgrid, gnum, npkg});
                total_lvl_pkgs += npkg;
              }
              const Eint n_act = static_cast<Eint>(act_grids.size());
              if (n_act == 0)
                continue;
              if (n_act > 1) {
                std::sort(
                    act_grids.begin(), act_grids.end(),
                    [](const ActiveRTGrid &a, const ActiveRTGrid &b) { return a.npkg > b.npkg; });
              }

              std::vector<ActiveRTGrid> heavy_rt;
              std::vector<ActiveRTGrid> light_rt;
              for (const ActiveRTGrid &ag : act_grids) {
                if (rt_max_t > 1 &&
                    (n_act == 1 || (ag.npkg >= 48 && ag.npkg * 2 > total_lvl_pkgs))) {
                  heavy_rt.push_back(ag);
                } else {
                  light_rt.push_back(ag);
                }
              }

              if (!heavy_rt.empty()) {
                enzo_omp::ScopedNestedGuard heavy_rt_guard(1, rt_max_t);
                for (const ActiveRTGrid &ag : heavy_rt) {
#ifdef BITWISE_IDENTICALITY
                  ag.g->PhotonSortLinkedLists();
#endif
                  ag.g->TransportPhotonPackages(lvl, level, &PhotonsToMove, ag.gnum, Grids0,
                                                nGrids0, ag.parent, ag.g);
                }
              }

              const Eint n_light = static_cast<Eint>(light_rt.size());
              if (n_light == 1) {
                enzo_omp::ScopedNestedGuard single_rt_guard(1, rt_max_t);
                const ActiveRTGrid &ag = light_rt[0];
#ifdef BITWISE_IDENTICALITY
                ag.g->PhotonSortLinkedLists();
#endif
                ag.g->TransportPhotonPackages(lvl, level, &PhotonsToMove, ag.gnum, Grids0, nGrids0,
                                              ag.parent, ag.g);
              } else if (n_light > 1) {
                enzo_omp::ScopedNestedGuard light_rt_guard(rt_max_t, 1);
#ifdef _OPENMP
#pragma omp parallel if (rt_max_t > 1)
#endif
                {
                  ListOfPhotonsToMove ThrMoveHead;
                  ThrMoveHead.NextPackageToMove = NULL;
                  ThrMoveHead.PhotonPackage = NULL;
                  ThrMoveHead.FromGrid = NULL;
                  ThrMoveHead.ToGrid = NULL;
                  ListOfPhotonsToMove *ThrMovePtr = &ThrMoveHead;
#ifdef _OPENMP
#pragma omp for schedule(dynamic, 1)
#endif
                  for (Eint li = 0; li < n_light; li++) {
                    const ActiveRTGrid &ag = light_rt[li];
#ifdef BITWISE_IDENTICALITY
                    ag.g->PhotonSortLinkedLists();
#endif
                    ag.g->TransportPhotonPackages(lvl, level, &ThrMovePtr, ag.gnum, Grids0, nGrids0,
                                                  ag.parent, ag.g);
                  }
                  if (ThrMoveHead.NextPackageToMove != NULL) {
#ifdef _OPENMP
#pragma omp critical(ep_move_merge)
#endif
                    {
                      MergePhotonMoveLists(PhotonsToMove, ThrMoveHead.NextPackageToMove);
                    }
                  }
                }
              }
            }  // loop over levels
          }
        }
        TIMER_STOP("RayTracing");
        END_PERF(4);

        if (PhotonsToMove->NextPackageToMove != NULL)
          keep_transporting = 1;
        else
          keep_transporting = 0;

        //    printf("EvoPH[P%" ISYM"]: keep_transporting = %" ISYM", PhotonsToMove = %x\n",
        //	     MyProcessorNumber, keep_transporting, PhotonsToMove->NextPackageToMove);

        /* Check if there are any photons leaving this grid.  If so, move them. */

        START_PERF();
        TIMER_START("RayCommunication");
        CommunicationTransferPhotons(LevelArray, &PhotonsToMove, kt_global, keep_transporting);
        TIMER_STOP("RayCommunication");
        END_PERF(5);

        /* When all photons have been traced, all of the paused (to be
	 merged) photons are in their correct grid, merge them */

        Eint nmerges = 0;
        if (RadiativeTransferSourceClustering && keep_transporting == 0) {
          for (lvl = MAX_DEPTH_OF_HIERARCHY - 1; lvl >= 0; lvl--)
            for (Temp = LevelArray[lvl]; Temp; Temp = Temp->NextGridThisLevel) {
              nmerges += Temp->GridData->MergePausedPhotonPackages();
            }  // ENDFOR grids
          if (nmerges > 0)
            keep_transporting = TRUE;
        }

        /* Receive keep_transporting messages and take the MAX */

        START_PERF();
        TIMER_START("RayCommunication");
        local_keep_transporting = keep_transporting;
#ifdef NONBLOCKING_RT
        if (keep_transporting != last_keep_transporting)
          KeepTransportingSend(keep_transporting);
        KeepTransportingCheck(kt_global, keep_transporting);
#else /* NONBLOCKING_RT */
        keep_transporting = CommunicationMaxValue(keep_transporting);
#endif
        TIMER_STOP("RayCommunication");
        END_PERF(6);

      }  //  end while keep_transporting

#ifdef NONBLOCKING_RT
      KeepTransportingFinalize(kt_global, keep_transporting);
#ifdef USE_MPI
      InitializePhotonReceive(PHOTON_BUFFER_SIZE, true, MPI_PhotonList);
#endif
      CommunicationReceiverPhotons(LevelArray, false, local_keep_transporting);
      secondary_kt_check = CommunicationMaxValue(local_keep_transporting);
#else /* NONBLOCKING_RT */
      secondary_kt_check = FALSE;
#endif

    }  // ENDWHILE secondary keep_transporting check

    FinalizePhotonCommunication();

    /* Move all finished photon packages back to their original place,
       PhotonPackages.  For the adaptive timestep, we don't carryover
       any photons to the next timestep. */

    START_PERF();
    if (RadiativeTransferAdaptiveTimestep) {
#ifdef _OPENMP
#pragma omp parallel for if (n_all_loc > 1) schedule(dynamic, 1)
#endif
      for (Eint gi = 0; gi < n_all_loc; gi++)
        AllLocalGrids[gi]->DeletePhotonPackages();
    } else {
#ifdef _OPENMP
#pragma omp parallel for if (n_all_loc > 1) schedule(dynamic, 1)
#endif
      for (Eint gi = 0; gi < n_all_loc; gi++)
        AllLocalGrids[gi]->MoveFinishedPhotonsBack();
    }
    END_PERF(7);
    PrintMemoryUsage("EvolvePhotons -- deleted photons");

    /* If we're keeping track of photon escape fractions on multiple
       processors, collect photon counts from all processors */

    FILE *fptr;

    if (RadiativeTransferPhotonEscapeRadius > 0) {
      CommunicationSumValues(EscapedPhotonCount, 4);
      if (MyProcessorNumber == ROOT_PROCESSOR) {
        /* Open f_esc file for writing */

        if (TotalEscapedPhotonCount[0] <= 0) {
          if ((fptr = fopen(PhotonEscapeFilename, "w")) == NULL) {
            ENZO_VFAIL("Error opening file {}\n", PhotonEscapeFilename)
          }
          enzo::print(fptr, "# Time TotalPhotons fesc(0.5rvir) fesc(rvir) fesc(2rvir)\n");
        } else {
          if ((fptr = fopen(PhotonEscapeFilename, "a")) == NULL) {
            ENZO_VFAIL("Error opening file {}\n", PhotonEscapeFilename)
          }
        }

        for (i = 0; i < 4; i++)
          TotalEscapedPhotonCount[i] += EscapedPhotonCount[i];

        enzo::print(fptr, "{} {:g} {:g} {:g} {:g}\n", enzo::full_prec(PhotonTime),
                    TotalEscapedPhotonCount[0],
                    TotalEscapedPhotonCount[1] / TotalEscapedPhotonCount[0],
                    TotalEscapedPhotonCount[2] / TotalEscapedPhotonCount[0],
                    TotalEscapedPhotonCount[3] / TotalEscapedPhotonCount[0]);

        fclose(fptr);

      }  // ENDIF ROOT_PROCESSOR

    }  // ENDIF RTPhotonEscapeRadius

    PhotonTime += dtPhoton;

    delete PhotonsToMove;
    delete[] Grids0;
    delete[] Temp0;

    /* Sync photon counts after ray tracing */

    START_PERF();
    CommunicationSyncNumberOfPhotons(LevelArray);
    END_PERF(11);

    /* Delete baryon fields on temporary "fake" grid on
       ProcessorNumber and revert it back to OriginalProcessorNumber,
       which was saved in CommunicationLoadBalancePhotonGrids.  Photon
       packages must be moved back, too. */

    if (RadiativeTransferLoadBalance && NumberOfSources > 0)
      RadiativeTransferLoadBalanceRevert(Grids, nGrids);

    /************************************************************************/
    /********************* Coupled rate & energy solver *********************/
    /************************************************************************/

    Eint debug_store = debug;
    debug = FALSE;

    // Divide the photo-ionization and photo-heating rates by the
    // number of particles (rho * dx^3)
    const Eint n_nottop = static_cast<Eint>(AllLocalGridsNotTop.size());
    START_PERF();
#ifdef _OPENMP
#pragma omp parallel for if (n_nottop > 1) schedule(dynamic, 1)
#endif
    for (Eint gi = 0; gi < n_nottop; gi++)
      if (AllLocalGridsNotTop[gi]->RadiationPresent() == TRUE)
        AllLocalGridsNotTop[gi]->FinalizeRadiationFields();
    END_PERF(8);

    /* Set the optically-thin H2 dissociation rates */

    START_PERF();
    if (RadiativeTransferOpticallyThinH2) {
      enzo_omp::ScopedProfile prof_rt_lw(enzo_omp::PROF_RT_LW, level);
#ifdef _OPENMP
#pragma omp parallel for if (n_nottop > 1) schedule(dynamic, 1)
#endif
      for (Eint gi = 0; gi < n_nottop; gi++)
        AllLocalGridsNotTop[gi]->AddH2Dissociation(AllStars, NumberOfSources);
    }
    END_PERF(10);

    START_PERF();
    if (RadiativeTransferCoupledRateSolver) {
      enzo_omp::ScopedProfile prof_rt_cpl(enzo_omp::PROF_RT_COUPLED, level);
      std::vector<grid *> rad_grids;
      rad_grids.reserve(static_cast<std::size_t>(n_nottop));
      double total_rad_active = 0.0;
      for (Eint gi = 0; gi < n_nottop; gi++) {
        if (AllLocalGridsNotTop[gi]->RadiationPresent() == TRUE) {
          rad_grids.push_back(AllLocalGridsNotTop[gi]);
          total_rad_active += static_cast<double>(AllLocalGridsNotTop[gi]->GetActiveSize());
        }
      }
      const Eint nrad = static_cast<Eint>(rad_grids.size());
      Eint cpl_status = SUCCESS;
#ifdef USE_GRACKLE
      if (grackle_data->use_grackle == TRUE) {
        if (nrad > 0) {
          if (grid::GrackleWrapperCoupledBatch(rad_grids.data(), nrad) == FAIL)
            cpl_status = FAIL;
        }
      } else
#endif  // USE_GRACKLE
      {
        const int cpl_max_t = enzo_omp::max_threads();
        std::vector<grid *> heavy_rad;
        std::vector<grid *> light_rad;
        heavy_rad.reserve(static_cast<std::size_t>(nrad));
        light_rad.reserve(static_cast<std::size_t>(nrad));
        for (grid *g : rad_grids) {
          const double asz = static_cast<double>(g->GetActiveSize());
          if (cpl_max_t > 1 && asz >= 16384.0 &&
              (nrad < cpl_max_t || asz * static_cast<double>(cpl_max_t) > total_rad_active)) {
            heavy_rad.push_back(g);
          } else {
            light_rad.push_back(g);
          }
        }
        auto run_coupled = [&](grid *g) {
          if (cpl_status == FAIL)
            return;
          Eint RTCoupledSolverIntermediateStep = TRUE;
          if (g->SolveRateAndCoolEquations(RTCoupledSolverIntermediateStep) == FAIL) {
#ifdef _OPENMP
#pragma omp atomic write
#endif
            cpl_status = FAIL;
          }
        };
        if (!heavy_rad.empty()) {
          enzo_omp::ScopedNestedGuard heavy_cpl_guard(1, cpl_max_t);
          for (grid *g : heavy_rad)
            run_coupled(g);
        }
        const Eint n_lrad = static_cast<Eint>(light_rad.size());
        if (n_lrad == 1) {
          enzo_omp::ScopedNestedGuard single_cpl_guard(1, cpl_max_t);
          run_coupled(light_rad[0]);
        } else if (n_lrad > 1) {
          enzo_omp::ScopedNestedGuard light_cpl_guard(cpl_max_t, 1);
#ifdef _OPENMP
#pragma omp parallel for if (cpl_max_t > 1) schedule(dynamic, 1)
#endif
          for (Eint gi = 0; gi < n_lrad; gi++)
            run_coupled(light_rad[gi]);
        }
      }
      if (cpl_status == FAIL) {
        ENZO_FAIL("Error in coupled rate/chemistry solver.\n");
      }
    }
    END_PERF(9);

    /* Clean up temperature field */

    if (RadiationXRayComptonHeating) {
      rt_status = SUCCESS;
      for (lvl = 0; lvl < MAX_DEPTH_OF_HIERARCHY - 1; lvl++) {
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
        for (i = 0; i < nGrids[lvl]; i++)
          if (Grids[lvl][i]->GridData->FinalizeTemperatureFieldForComptonHeating() == FAIL) {
#ifdef _OPENMP
#pragma omp atomic write
#endif
            rt_status = FAIL;
          }
      }
      if (rt_status == FAIL) {
        ENZO_FAIL("Error in FinalizeTemperatureFieldForComptonHeating.\n");
      }
    }
    if (RadiativeTransferH2ShieldType == 1 || ProblemType == 50)
      for (lvl = 0; lvl < MAX_DEPTH_OF_HIERARCHY - 1; lvl++)
        for (Temp = LevelArray[lvl]; Temp; Temp = Temp->NextGridThisLevel)
          if (Temp->GridData->FinalizeTemperatureFieldForH2Shield() == FAIL) {
            ENZO_FAIL("Error in FinalizeTemperatureFieldForH2Shield.\n");
          }
#if USE_H2II_LOOKUP
    if (RadiativeTransferH2IIDiss == TRUE) {
      for (lvl = 0; lvl < MAX_DEPTH_OF_HIERARCHY - 1; lvl++)
        for (Temp = LevelArray[lvl]; Temp; Temp = Temp->NextGridThisLevel)
          if (Temp->GridData->FinalizeTemperatureFieldForH2IICrossSection() == FAIL) {
            ENZO_FAIL("Error in FinalizeTemperatureFieldForH2Shield.\n");
          }
    }
#endif
    debug = debug_store;

    /* If we're using the HII restricted timestep, get the global
       maximum kph in I-fronts. */

    START_PERF();
    if (RadiativeTransferHIIRestrictedTimestep) {
      Real LocalMaximumkph = -1e20;
#ifdef _OPENMP
#pragma omp parallel for if (n_nottop > 1) schedule(static) reduction(max : LocalMaximumkph)
#endif
      for (Eint gi = 0; gi < n_nottop; gi++)
        LocalMaximumkph =
            enzo::max(LocalMaximumkph, AllLocalGridsNotTop[gi]->ReturnMaximumkphIfront());
      LocalMaximumkph = CommunicationMaxValue(LocalMaximumkph);
      MetaData->GlobalMaximumkphIfront = LocalMaximumkph;
    }
    END_PERF(12);

#ifdef DEBUG
    for (lvl = 0; lvl < MAX_DEPTH_OF_HIERARCHY; lvl++)
      for (Temp = LevelArray[lvl]; Temp; Temp = Temp->NextGridThisLevel)
        Temp->GridData->ErrorCheckPhotonNumber(lvl);
#endif

    if (!LoopTime)
      break;

    FirstTime = false;

  }  // ENDWHILE GridTime >= PhotonTime

  /* Cleanup photon memory pool if we're deleting all photons between
     timesteps, i.e. no need to save photons */

  START_PERF();
#ifdef MEMORY_POOL
  const Eint PhotonMemorySize = MEMORY_POOL_SIZE;
  Eint PhotonSize = sizeof(PhotonPackageEntry);
  if (RadiativeTransferAdaptiveTimestep) {
    for (lvl = 0; lvl < MAX_DEPTH_OF_HIERARCHY; lvl++)
      for (Temp = LevelArray[lvl]; Temp; Temp = Temp->NextGridThisLevel)
        Temp->GridData->DeletePhotonPackages(TRUE);
    delete PhotonMemoryPool;
    PhotonMemoryPool = new MPool::MemoryPool(PhotonMemorySize * PhotonSize, PhotonSize,
                                             PhotonMemorySize * PhotonSize / 4);
    for (lvl = 0; lvl < MAX_DEPTH_OF_HIERARCHY; lvl++)
      for (Temp = LevelArray[lvl]; Temp; Temp = Temp->NextGridThisLevel)
        Temp->GridData->InitializePhotonPackages();
  }
#endif
  END_PERF(13);

#ifdef REPORT_PERF
  if (debug)
    enzo::print("EvolvePhotons: total time = {:g}\n", ReturnWallTime() - ep0);
  for (Eint i = 0; i < 1; i++) {  // Only report on ROOT, not all
    CommunicationBarrier();
    if (MyProcessorNumber == i) {
      enzo::print("P{}:", MyProcessorNumber);
      fpcol(PerfCounter, 14, 14, stdout);
      fflush(stdout);
    }
  }
#endif

  /* Double check and clean up photon sources that have expired */

  if (NumberOfSources > 0) {
    RS = GlobalRadiationSources->NextSource;

    /* Clean up photon sources if time is up */
    while (RS != NULL) {
      if (((RS->CreationTime + RS->LifeTime) < PhotonTime) && LoopTime == TRUE && DeleteSources) {
        if (debug) {
          enzo::print(stdout, "\nEvolvePhotons: Deleted Source on lifetime limit \n");
          enzo::print(stdout, "EvolvePhotons:  {:g} {:g} {} \n", RS->CreationTime, RS->LifeTime,
                      enzo::full_prec(PhotonTime));
        }

        RS = DeleteRadiationSource(RS);
        NumberOfSources--;

      } else {
        RS = RS->NextSource;
      }

    }  // end while RS loop
  }  // end source clean up

  /* Delete GridList and Reset Grid IDs in static sources */

  ThinGridList *Orphan;
  TempGridList = RS_GridList;
  while (TempGridList != NULL) {
    Orphan = TempGridList;
    TempGridList = TempGridList->NextGrid;
    if (Orphan != NULL)
      delete Orphan;
  }

  if (ProblemType == 50) {
    for (RS = GlobalRadiationSources->NextSource; RS; RS = RS->NextSource) {
      RS->GridID = INT_UNDEFINED;
      RS->GridLevel = INT_UNDEFINED;
    }
  }

  /* Delete grid lists */

  for (lvl = 0; lvl < MAX_DEPTH_OF_HIERARCHY; lvl++)
    if (nGrids[lvl] > 0)
      delete[] Grids[lvl];

  LCAPERF_STOP("EvolvePhotons");
  TIMER_STOP("EvolvePhotons");
  return SUCCESS;
}
