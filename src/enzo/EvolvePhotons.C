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
#include "EnzoDebugFlag.h"
#include "EnzoOpenMP.h"
#include "EnzoLevelPipeline.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "RadiationSource.h"
#include "PhotonPackage.h"
#include "Hierarchy.h"
#include "TopGridData.h"
#include "LevelHierarchy.h"
#include "GroupPhotonList.h"
#include "CommunicationUtilities.h"
#include "mpi/EnzoMpiCollectives.h"
#include "rt/DistributedSourceLET.h"

/* function prototypes */
void my_exit(int status);
void CommunicationZeroNumberOfPhotons(LevelHierarchyEntry *LevelArray[]);
void *CommunicationBeginSyncNumberOfPhotons(LevelHierarchyEntry *LevelArray[]);
int CommunicationFinishSyncNumberOfPhotons(void *handle, LevelHierarchyEntry *LevelArray[]);
int RadiationFieldCalculateRates(FLOAT Time);
int RadiativeTransferLoadBalanceRevert(HierarchyEntry **Grids[], int *NumberOfGrids);
int CommunicationLoadBalancePhotonGrids(HierarchyEntry **Grids[], int *NumberOfGrids,
                                        int FirstTimeAfterRestart);
int GenerateGridArray(LevelHierarchyEntry *LevelArray[], int level, HierarchyEntry **Grids[]);
RadiationSourceEntry *DeleteRadiationSource(RadiationSourceEntry *RS);
int CreateSourceClusteringTree(int nShine, SuperSourceData *SourceList,
                               LevelHierarchyEntry *LevelArray[]);
int CommunicationSyncNumberOfPhotons(LevelHierarchyEntry *LevelArray[]);
int RadiativeTransferComputeTimestep(LevelHierarchyEntry *LevelArray[], TopGridData *MetaData,
                                     Real dtLevelAbove, int level);
int SetSubgridMarker(TopGridData &MetaData, LevelHierarchyEntry *LevelArray[], int level,
                     int UpdateReplicatedGridsOnly);
void PrintMemoryUsage(const char *str);
void fpcol(double *x, int n, int m, FILE *log_fptr);
double ReturnWallTime();
void EnzoSetGrackleRTIntermediateStep(int step);
int EnzoSolveRateAndCoolEquationsBatch(grid **Grids, int NumberOfGrids,
                                       int RTCoupledSolverIntermediateStep);
extern bool MorayCanComputeTempOnDevice() noexcept;

#define REPORT_PERF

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
int EvolvePhotons(TopGridData *MetaData, LevelHierarchyEntry *LevelArray[], FLOAT GridTime,
                  int level, int LoopTime) {
  struct ThinGridList {
    grid *ThisGrid;
    ThinGridList *NextGrid;
  };

  bool FirstTime = true;
  bool lw_retained_this_call = false;
  int prev_lw_num_sources = -1;
  const bool can_retain_lw =
      (RadiativeTransferOpticallyThinH2 == TRUE && ProblemType != 50 &&
       EnabledActiveParticlesCount == 0 && !enzo::rt::NeedsH2IIRadiationField() &&
       !enzo::rt::NeedsHMRadiationField());

#ifdef REPORT_PERF
  double ep0, tt0, tt1, PerfCounter[14];
  ep0 = ReturnWallTime();
  for (int i = 0; i < 14; i++)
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

  /* For early termination with a background, calculate background
     intensities */

  RadiationFieldCalculateRates(PhotonTime + 0.5 * dtPhoton);

  int i, lvl, GridNum;
  LevelHierarchyEntry *Temp;
  RadiationSourceEntry *RS;

  /* Find the finest grid that hosts each radiation source, and store
     them in a GridList */

  ThinGridList *RS_GridList, *NewNode, *TempGridList, *TailNode, *LastNode, *Destroyer;
  HierarchyEntry **Grids[MAX_DEPTH_OF_HIERARCHY];
  int nGrids[MAX_DEPTH_OF_HIERARCHY];
  for (lvl = 0; lvl < MAX_DEPTH_OF_HIERARCHY; lvl++)
    if (LevelArray[lvl] != NULL)
      nGrids[lvl] = GenerateGridArray(LevelArray, lvl, &Grids[lvl]);
    else
      nGrids[lvl] = 0;

  RS_GridList = new ThinGridList;
  RS_GridList->NextGrid = NULL;
  TailNode = RS_GridList;
  for (RS = GlobalRadiationSources->NextSource; RS; RS = RS->NextSource) {
    // Resolve finest rank-local covering grid in Grids[lvl][0..nGrids[lvl]-1].
    // Verify any pre-populated (GridLevel, GridID) is in-bounds and covers RS->Position.
    bool valid_host = false;
    if (RS->GridLevel >= 0 && RS->GridLevel < MAX_DEPTH_OF_HIERARCHY && RS->GridID >= 0 &&
        RS->GridID < nGrids[RS->GridLevel]) {
      grid *cand = Grids[RS->GridLevel][RS->GridID]->GridData;
      if (cand != NULL && cand->ReturnProcessorNumber() == MyProcessorNumber &&
          cand->PointInGrid(RS->Position)) {
        valid_host = true;
        // Check if a finer local grid covers RS->Position.
        for (lvl = MAX_DEPTH_OF_HIERARCHY - 1; lvl > RS->GridLevel; --lvl) {
          for (GridNum = 0; GridNum < nGrids[lvl]; ++GridNum) {
            if (Grids[lvl][GridNum]->GridData->ReturnProcessorNumber() == MyProcessorNumber &&
                Grids[lvl][GridNum]->GridData->PointInGrid(RS->Position)) {
              RS->GridLevel = lvl;
              RS->GridID = GridNum;
              lvl = -1;
              break;
            }
          }
        }
      }
    }
    if (!valid_host) {
      RS->GridID = INT_UNDEFINED;
      RS->GridLevel = INT_UNDEFINED;
      if (!(RS->CreationTime > PhotonTime && ProblemType == 50)) {
        for (lvl = MAX_DEPTH_OF_HIERARCHY - 1; lvl >= 0; lvl--) {
          for (GridNum = 0; GridNum < nGrids[lvl]; GridNum++) {
            if (MyProcessorNumber == Grids[lvl][GridNum]->GridData->ReturnProcessorNumber())
              if (Grids[lvl][GridNum]->GridData->PointInGrid(RS->Position)) {
                RS->GridID = GridNum;
                RS->GridLevel = lvl;
                lvl = -1;
                break;
              }
          }
        }
      }
    }

    NewNode = new ThinGridList;
    if (RS->GridLevel != INT_UNDEFINED && RS->GridID >= 0 && RS->GridID < nGrids[RS->GridLevel])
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

  int NumberOfSources = 0;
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

    bool sources_changed_this_step = false;
    while (RS != NULL) {
      if (((RS->CreationTime + RS->LifeTime) < PhotonTime) && LoopTime == TRUE && DeleteSources) {
        if (debug) {
          enzo::print(stdout, "\nEvolvePhotons: Deleted Source on lifetime limit \n");
          enzo::print(stdout, "EvolvePhotons:  {:g} {:g} {} \n", RS->CreationTime, RS->LifeTime,
                      enzo::full_prec(PhotonTime));
        }
        RS = DeleteRadiationSource(RS);
        sources_changed_this_step = true;

        // Remove the grid from the list
        LastNode->NextGrid = TempGridList->NextGrid;
        Destroyer = TempGridList;
        TempGridList = TempGridList->NextGrid;
        delete Destroyer;

      } else {
        if (RS->CreationTime < PhotonTime)
          NumberOfSources++;  // count local sources (or static ProblemType 50 sources)
        RS = RS->NextSource;
        LastNode = TempGridList;
        TempGridList = TempGridList->NextGrid;
      }
    }

#ifdef USE_MPI
    if (ProblemType != 50 && NumberOfProcessors > 1) {
      int loc_src_info[2] = {NumberOfSources, sources_changed_this_step ? 1 : 0};
      int glb_src_info[2] = {0, 0};
      MPI_Allreduce(loc_src_info, glb_src_info, 2, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
      NumberOfSources = glb_src_info[0];
      sources_changed_this_step = (glb_src_info[1] > 0);
    }
#endif

    if (prev_lw_num_sources != NumberOfSources || sources_changed_this_step) {
      lw_retained_this_call = false;
    }
    prev_lw_num_sources = NumberOfSources;

    if (debug)
      enzo::print(stdout, "{} SRC(s)\n", NumberOfSources);

    if (NumberOfSources == 0) {
      PhotonTime += dtPhoton;
      if (!LoopTime)
        break;
      FirstTime = false;
      continue;
    }

    /* Temporarily load balance grids according to the number of ray
     segments.  We'll move the grids back at the end of this
     routine */

    if (RadiativeTransferLoadBalance && NumberOfSources > 0) {
      CommunicationLoadBalancePhotonGrids(Grids, nGrids, MetaData->FirstTimestepAfterRestart);
      lw_retained_this_call = false;
    }

    /* Build flat list of local grids sorted by descending active size (LPT)
       to avoid per-level OpenMP barriers and straggler imbalance. */
    std::vector<grid *> AllLocalGrids;
    std::vector<grid *> AllLocalGridsNotTop;
    auto rebuild_local_grid_lists = [&]() {
      AllLocalGrids.clear();
      AllLocalGridsNotTop.clear();
      int tot_n = 0;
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
    };
    rebuild_local_grid_lists();

    /* Initialize radiation fields */

    /* Retain optically thin 1/r^2 LW field across RT substeps 2+ within a
       single EvolvePhotons call whenever sources, AMR grids, and LW ownership
       are unchanged. Reset if any grid's kdissH2I was dirtied by ray tracing. */
    if (lw_retained_this_call) {
      for (grid *g_chk : AllLocalGridsNotTop) {
        if (g_chk->ReturnKdissH2IDirty() == TRUE) {
          lw_retained_this_call = false;
          break;
        }
      }
    }
    const bool retain_lw_step = can_retain_lw && lw_retained_this_call;

    START_PERF();
    int rt_status = SUCCESS;
    const int n_all_loc = static_cast<int>(AllLocalGrids.size());
    if (enzo::level::LevelPipeline::DeviceOffloadActive()) {
      rt_status = grid::InitializeRadiativeTransferFieldsBatch(AllLocalGrids.data(), n_all_loc,
                                                               retain_lw_step);
    } else {
      enzo_omp::ParallelExceptionGuard rt_exc;
#ifdef _OPENMP
#pragma omp parallel for if (n_all_loc > 1) schedule(dynamic, 1)
#endif
      for (int gi = 0; gi < n_all_loc; gi++) {
        if (rt_exc.run([&]() {
              return AllLocalGrids[gi]->InitializeRadiativeTransferFields(retain_lw_step);
            }) == FAIL) {
#ifdef _OPENMP
#pragma omp atomic write
#endif
          rt_status = FAIL;
        }
      }
      if (rt_exc.check_or_rethrow() == FAIL) {
        rt_status = FAIL;
      }
    }
    if (rt_status == FAIL) {
      ENZO_FAIL("Error in InitializeRadiativeTransferFields.\n");
    }
    END_PERF(0);

    /* create temperature fields for Compton heating */

    const bool dev_moray_temp = MorayCanComputeTempOnDevice();
    if (RadiationXRayComptonHeating && !dev_moray_temp) {
      rt_status = SUCCESS;
      for (lvl = MAX_DEPTH_OF_HIERARCHY - 1; lvl >= 0; lvl--) {
        enzo_omp::ParallelExceptionGuard comp_exc;
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
        for (i = 0; i < nGrids[lvl]; i++)
          if (comp_exc.run([&]() {
                return Grids[lvl][i]->GridData->InitializeTemperatureFieldForComptonHeating();
              }) == FAIL) {
#ifdef _OPENMP
#pragma omp atomic write
#endif
            rt_status = FAIL;
          }
        if (comp_exc.check_or_rethrow() == FAIL) {
          rt_status = FAIL;
        }
      }
      if (rt_status == FAIL) {
        ENZO_FAIL("Error in InitializeTemperatureFieldForComptonHeating.\n");
      }
    }
    /* Initialize Temperature Field for H2 shielding approximation */
    if ((RadiativeTransferH2ShieldType == 1 || ProblemType == 50) && !dev_moray_temp) {
      for (lvl = MAX_DEPTH_OF_HIERARCHY - 1; lvl >= 0; lvl--)
        for (Temp = LevelArray[lvl]; Temp; Temp = Temp->NextGridThisLevel)
          if (Temp->GridData->InitializeTemperatureFieldForH2Shield() == FAIL) {
            ENZO_FAIL("Error in InitializeTemperatureFieldForH2Shield.\n");
          }
    }

#if USE_H2II_LOOKUP
    /* Initialize Temperature Field for H2II cross section approximation */
    if (enzo::rt::NeedsH2IIRadiationField()) {
      for (lvl = MAX_DEPTH_OF_HIERARCHY - 1; lvl >= 0; lvl--)
        for (Temp = LevelArray[lvl]; Temp; Temp = Temp->NextGridThisLevel)
          if (Temp->GridData->InitializeTemperatureFieldForH2IICrossSection() == FAIL) {
            ENZO_FAIL("Error in InitializeTemperatureFieldForH2II.\n");
          }
    }
#endif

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

    enzo::mpi::AsyncReduction<int> fields_interp_red;
#ifdef USE_MPI
    if (RadiativeTransferInterpolateField) {
      int local_fti[MAX_NUMBER_OF_BARYON_FIELDS];
      for (i = 0; i < MAX_NUMBER_OF_BARYON_FIELDS; i++)
        local_fti[i] = FieldsToInterpolate[i];
      fields_interp_red.start_allreduce(local_fti, FieldsToInterpolate, MAX_NUMBER_OF_BARYON_FIELDS,
                                        MPI_MAX, MPI_COMM_WORLD);
    }
#endif /* USE_MPI */

    /* Initialize interpolated radiation fields */

    //  if (RadiativeTransferInterpolateField)
    //    for (lvl = 0; lvl < MAX_DEPTH_OF_HIERARCHY; lvl++)
    //      for (Temp = LevelArray[lvl]; Temp; Temp = Temp->NextGridThisLevel)
    //	if (Temp->GridData->AllocateInterpolatedRadiation() == FAIL) {
    //	  ENZO_FAIL("Error in grid->AllocateInterpolatedRadiation.\n");
    //	}

    /* Evolve all photons via unified SoA + Amanatides-Woo 3D DDA engine. */

    PrintMemoryUsage("EvolvePhotons -- before loop");

    START_PERF();
    TIMER_START("RayTracing");
    {
      enzo_omp::ScopedProfile prof_rt_tr(enzo_omp::PROF_RT_TRANSPORT, level);
      if (grid::EvolvePhotonsSoADDA(Grids, nGrids) == FAIL) {
        ENZO_FAIL("Error in grid::EvolvePhotonsSoADDA.\n");
      }
    }
    TIMER_STOP("RayTracing");
    END_PERF(4);

    /* Move all finished photon packages back to their original place,
       PhotonPackages.  For the adaptive timestep, we don't carryover
       any photons to the next timestep. */

    START_PERF();
    if (RadiativeTransferAdaptiveTimestep) {
      enzo_omp::ParallelExceptionGuard del_exc;
#ifdef _OPENMP
#pragma omp parallel for if (n_all_loc > 1) schedule(dynamic, 1)
#endif
      for (int gi = 0; gi < n_all_loc; gi++)
        del_exc.run([&]() { return AllLocalGrids[gi]->DeletePhotonPackages(); });
      if (del_exc.check_or_rethrow() == FAIL) {
        ENZO_FAIL("Error in DeletePhotonPackages.\n");
      }
    } else {
      enzo_omp::ParallelExceptionGuard move_exc;
#ifdef _OPENMP
#pragma omp parallel for if (n_all_loc > 1) schedule(dynamic, 1)
#endif
      for (int gi = 0; gi < n_all_loc; gi++)
        move_exc.run([&]() { return AllLocalGrids[gi]->MoveFinishedPhotonsBack(); });
      if (move_exc.check_or_rethrow() == FAIL) {
        ENZO_FAIL("Error in MoveFinishedPhotonsBack.\n");
      }
    }
    END_PERF(7);
    PrintMemoryUsage("EvolvePhotons -- deleted photons");

    /* Wait for FieldsToInterpolate reduction launched right after Shine(). */
    fields_interp_red.wait();

    PhotonTime += dtPhoton;

    /* Sync photon counts after ray tracing (zero MPI when adaptive timestep zeroed all counts;
       non-blocking MPI_Iallreduce overlapped with finalization/chemistry otherwise). */

    void *photon_sync_handle = nullptr;
    START_PERF();
    if (RadiativeTransferAdaptiveTimestep) {
      CommunicationZeroNumberOfPhotons(LevelArray);
    } else if (NumberOfProcessors > 1) {
      photon_sync_handle = CommunicationBeginSyncNumberOfPhotons(LevelArray);
    }
    END_PERF(11);

    /* Delete baryon fields on temporary "fake" grid on
       ProcessorNumber and revert it back to OriginalProcessorNumber,
       which was saved in CommunicationLoadBalancePhotonGrids.  Photon
       packages must be moved back, too. */

    if (RadiativeTransferLoadBalance && NumberOfSources > 0) {
      if (photon_sync_handle != nullptr) {
        CommunicationFinishSyncNumberOfPhotons(photon_sync_handle, LevelArray);
        photon_sync_handle = nullptr;
      }
      RadiativeTransferLoadBalanceRevert(Grids, nGrids);
      rebuild_local_grid_lists();
      lw_retained_this_call = false;
    }

    /************************************************************************/
    /********************* Coupled rate & energy solver *********************/
    /************************************************************************/

    int debug_store = debug;
    const bool debug_all_store = enzo::debug_all_ranks();
    debug = FALSE;
    enzo::set_debug_all_ranks(false);

    // Divide the photo-ionization and photo-heating rates by the
    // number of particles (rho * dx^3)
    const int n_nottop = static_cast<int>(AllLocalGridsNotTop.size());
    START_PERF();
    if (enzo::level::LevelPipeline::DeviceOffloadActive()) {
      grid::FinalizeRadiationFieldsBatch(AllLocalGridsNotTop.data(), n_nottop);
    } else {
      enzo_omp::ParallelExceptionGuard fin_exc;
#ifdef _OPENMP
#pragma omp parallel for if (n_nottop > 1) schedule(dynamic, 1)
#endif
      for (int gi = 0; gi < n_nottop; gi++)
        if (AllLocalGridsNotTop[gi]->RadiationPresent() == TRUE)
          fin_exc.run([&]() { return AllLocalGridsNotTop[gi]->FinalizeRadiationFields(); });
      if (fin_exc.check_or_rethrow() == FAIL) {
        ENZO_FAIL("Error in FinalizeRadiationFields.\n");
      }
    }
    END_PERF(8);

    /* Launch MaximumkphIfront MPI_Iallreduce immediately after FinalizeRadiationFields
       (which scales MaximumkphIfront by n_H * V) to overlap with LW, coupled chemistry,
       and temperature field cleanup. */
    enzo::mpi::AsyncReduction<Real> max_kph_red;
    if (RadiativeTransferHIIRestrictedTimestep) {
      Real LocalMaximumkph = -1e20;
#ifdef _OPENMP
#pragma omp parallel for if (n_nottop > 1) schedule(static) reduction(max : LocalMaximumkph)
#endif
      for (int gi = 0; gi < n_nottop; gi++)
        LocalMaximumkph =
            enzo::max(LocalMaximumkph, AllLocalGridsNotTop[gi]->ReturnMaximumkphIfront());
#ifdef USE_MPI
      max_kph_red.start_allreduce_scalar(LocalMaximumkph, MPI_MAX, MPI_COMM_WORLD);
#else
      MetaData->GlobalMaximumkphIfront = LocalMaximumkph;
#endif
    }

    /* Set the optically-thin H2 dissociation rates */

    START_PERF();
    if (RadiativeTransferOpticallyThinH2 && !retain_lw_step) {
      enzo_omp::ScopedProfile prof_rt_lw(enzo_omp::PROF_RT_LW, level);
      const bool use_cluster_tree = (RadiativeTransferOpticallyThinSourceClustering == TRUE &&
                                     NumberOfSources >= 10 && SourceClusteringTree != NULL);
      if (ProblemType != 50 && !use_cluster_tree) {
        // Build DistributedSourceLET collectively across all MPI ranks before the grid loop
        // so empty ranks (n_nottop == 0) participate symmetrically and OpenMP grid threads
        // read an immutable LET concurrently.
        enzo::rt::DistributedSourceLET::instance().ensure_built(
            n_nottop > 0 ? AllLocalGridsNotTop.data() : nullptr, n_nottop, PhotonTime);
      }
      if (enzo::level::LevelPipeline::DeviceOffloadActive()) {
        grid::AddH2DissociationBatch(AllLocalGridsNotTop.data(), n_nottop, NumberOfSources);
      } else {
        enzo_omp::ParallelExceptionGuard h2_exc;
#ifdef _OPENMP
#pragma omp parallel for if (n_nottop > 1) schedule(dynamic, 1)
#endif
        for (int gi = 0; gi < n_nottop; gi++)
          h2_exc.run([&]() { return AllLocalGridsNotTop[gi]->AddH2Dissociation(NumberOfSources); });
        if (h2_exc.check_or_rethrow() == FAIL) {
          ENZO_FAIL("Error in AddH2Dissociation.\n");
        }
      }
      if (can_retain_lw) {
        lw_retained_this_call = true;
      }
    }
    END_PERF(10);

    START_PERF();
    if (RadiativeTransferCoupledRateSolver) {
      enzo_omp::ScopedProfile prof_rt_cpl(enzo_omp::PROF_RT_COUPLED, level);
      std::vector<grid *> rad_grids;
      rad_grids.reserve(static_cast<std::size_t>(n_nottop));
      double total_rad_active = 0.0;
      for (int gi = 0; gi < n_nottop; gi++) {
        if (AllLocalGridsNotTop[gi]->RadiationPresent() == TRUE) {
          rad_grids.push_back(AllLocalGridsNotTop[gi]);
          total_rad_active += static_cast<double>(AllLocalGridsNotTop[gi]->GetActiveSize());
        }
      }
      const int nrad = static_cast<int>(rad_grids.size());
      int cpl_status = SUCCESS;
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
        auto run_coupled = [&](grid *g) -> int {
          if (cpl_status == FAIL)
            return FAIL;
          int RTCoupledSolverIntermediateStep = TRUE;
          if (g->SolveRateAndCoolEquations(RTCoupledSolverIntermediateStep) == FAIL) {
#ifdef _OPENMP
#pragma omp atomic write
#endif
            cpl_status = FAIL;
            return FAIL;
          }
          return SUCCESS;
        };
        if (enzo::level::LevelPipeline::DeviceOffloadActive()) {
          if (nrad > 0) {
            if (EnzoSolveRateAndCoolEquationsBatch(rad_grids.data(), nrad, TRUE) == FAIL)
              cpl_status = FAIL;
          }
        } else {
          if (!heavy_rad.empty()) {
            enzo_omp::ScopedNestedGuard heavy_cpl_guard(1, cpl_max_t);
            for (grid *g : heavy_rad)
              run_coupled(g);
          }
          const int n_lrad = static_cast<int>(light_rad.size());
          if (n_lrad == 1) {
            enzo_omp::ScopedNestedGuard single_cpl_guard(1, cpl_max_t);
            run_coupled(light_rad[0]);
          } else if (n_lrad > 1) {
            enzo_omp::ScopedNestedGuard light_cpl_guard(cpl_max_t, 1);
            enzo_omp::ParallelExceptionGuard exc_guard;
#ifdef _OPENMP
#pragma omp parallel for if (cpl_max_t > 1) schedule(dynamic, 1)
#endif
            for (int gi = 0; gi < n_lrad; gi++)
              exc_guard.run([&]() -> int { return run_coupled(light_rad[gi]); });
            if (exc_guard.check_or_rethrow() == FAIL)
              cpl_status = FAIL;
          }
        }
      }
      if (cpl_status == FAIL) {
        ENZO_FAIL("Error in coupled rate/chemistry solver.\n");
      }
    }
    END_PERF(9);

    /* Clean up temperature field */

    if (RadiationXRayComptonHeating && !dev_moray_temp) {
      rt_status = SUCCESS;
      for (lvl = 0; lvl < MAX_DEPTH_OF_HIERARCHY; lvl++) {
        enzo_omp::ParallelExceptionGuard fin_comp_exc;
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
        for (i = 0; i < nGrids[lvl]; i++)
          if (fin_comp_exc.run([&]() {
                return Grids[lvl][i]->GridData->FinalizeTemperatureFieldForComptonHeating();
              }) == FAIL) {
#ifdef _OPENMP
#pragma omp atomic write
#endif
            rt_status = FAIL;
          }
        if (fin_comp_exc.check_or_rethrow() == FAIL) {
          rt_status = FAIL;
        }
      }
      if (rt_status == FAIL) {
        ENZO_FAIL("Error in FinalizeTemperatureFieldForComptonHeating.\n");
      }
    }
    if ((RadiativeTransferH2ShieldType == 1 || ProblemType == 50) && !dev_moray_temp)
      for (lvl = 0; lvl < MAX_DEPTH_OF_HIERARCHY; lvl++)
        for (Temp = LevelArray[lvl]; Temp; Temp = Temp->NextGridThisLevel)
          if (Temp->GridData->FinalizeTemperatureFieldForH2Shield() == FAIL) {
            ENZO_FAIL("Error in FinalizeTemperatureFieldForH2Shield.\n");
          }
#if USE_H2II_LOOKUP
    if (enzo::rt::NeedsH2IIRadiationField()) {
      for (lvl = 0; lvl < MAX_DEPTH_OF_HIERARCHY; lvl++)
        for (Temp = LevelArray[lvl]; Temp; Temp = Temp->NextGridThisLevel)
          if (Temp->GridData->FinalizeTemperatureFieldForH2IICrossSection() == FAIL) {
            ENZO_FAIL("Error in FinalizeTemperatureFieldForH2Shield.\n");
          }
    }
#endif
    debug = debug_store;
    enzo::set_debug_all_ranks(debug_all_store);

    /* Complete overlapped photon count sync & HII restricted timestep max kph reduction. */

    if (photon_sync_handle != nullptr) {
      CommunicationFinishSyncNumberOfPhotons(photon_sync_handle, LevelArray);
      photon_sync_handle = nullptr;
    }

    START_PERF();
    if (RadiativeTransferHIIRestrictedTimestep) {
#ifdef USE_MPI
      MetaData->GlobalMaximumkphIfront = max_kph_red.value();
#endif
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

#ifdef REPORT_PERF
  if (debug)
    enzo::print("EvolvePhotons: total time = {:g}\n", ReturnWallTime() - ep0);
  if (MyProcessorNumber == ROOT_PROCESSOR) {
    enzo::print("P{}:", MyProcessorNumber);
    fpcol(PerfCounter, 14, 14, stdout);
    fflush(stdout);
  }
#endif

  /* Double check and clean up local photon sources that have expired */

  if (GlobalRadiationSources != NULL && GlobalRadiationSources->NextSource != NULL) {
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
