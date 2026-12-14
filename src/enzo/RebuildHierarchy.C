/***********************************************************************
/
/  REBUILD HIERARCHY FUNCTION
/
/  written by: Greg Bryan
/  date:       May, 1995
/  modified1:  August, 1995 by GB
/              Rewritten to rebuild an entire level (and below) at a time.
/  modified2:  February 2004, by Alexei Kritsuk; Added RandomForcing support.
/  modified3:  Robert Harkness
/  date:       March, 2008
/
/  PURPOSE:
/
************************************************************************/

#ifdef USE_MPI
#include "mpi.h"
#endif

#include <stdio.h>
#include <string.h>
#include <time.h>
#include <unordered_map>

#include "EnzoScratchPool.h"
#include "EnzoTiming.h"
#include "ErrorExceptions.h"
#include "performance.h"
#include "macros_and_parameters.h"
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
#include "CommunicationUtilities.h"

/* function prototypes */

void AddLevel(LevelHierarchyEntry *LevelArray[], HierarchyEntry *Grid, Eint level);
Eint FindSubgrids(HierarchyEntry *Grid, Eint level, Eint &TotalFlaggedCells, Eint &FlaggedGrids);
void WriteListOfInts(FILE *fptr, Eint N, Eint nums[]);
Eint ReportMemoryUsage(const char *header = NULL);
Eint DepositParticleMassFlaggingField(LevelHierarchyEntry *LevelArray[], Eint level, bool AllLocal);
Eint DepositActiveParticleMassFlaggingField(LevelHierarchyEntry *LevelArray[], Eint level,
                                            Eint TopGridDims[]);
Eint CommunicationShareGrids(HierarchyEntry *GridHierarchyPointer[], Eint grids,
                             Eint ShareParticles = TRUE);
Eint CommunicationLoadBalanceGrids(HierarchyEntry *GridHierarchyPointer[], Eint NumberOfGrids,
                                   Eint MoveParticles = TRUE);
Eint LoadBalanceHilbertCurve(HierarchyEntry *GridHierarchyPointer[], Eint NumberOfGrids,
                             Eint MoveParticles = TRUE);
Eint CommunicationTransferSubgridParticles(LevelHierarchyEntry *LevelArray[], TopGridData *MetaData,
                                           Eint level);
Eint DetermineSubgridSizeExtrema(std::int64_t NumberOfCells, Eint level,
                                 Eint MaximumStaticSubgridLevel);
Eint CommunicationTransferParticles(grid *GridPointer[], Eint NumberOfGrids, Eint TopGridDims[]);
Eint CommunicationTransferStars(grid *GridPointer[], Eint NumberOfGrids, Eint TopGridDims[]);
Eint CommunicationTransferActiveParticles(grid *GridPointer[], Eint NumberOfGrids,
                                          Eint TopGridDims[]);
Eint CommunicationCollectParticles(LevelHierarchyEntry *LevelArray[], Eint level,
                                   bool ParticlesAreLocal, bool SyncNumberOfParticles,
                                   bool MoveStars, Eint CollectMode);
Eint CommunicationSyncNumberOfParticles(HierarchyEntry *GridHierarchyPointer[], Eint NumberOfGrids);
Eint FastSiblingLocatorInitialize(ChainingMeshStructure *Mesh, Eint Rank, Eint TopGridDims[]);
Eint FastSiblingLocatorFinalize(ChainingMeshStructure *Mesh);
Eint CopyZonesFromOldGrids(LevelHierarchyEntry *OldGrids, TopGridData *MetaData,
                           ChainingMeshStructure ChainingMesh);
#ifdef TRANSFER
Eint SetSubgridMarker(TopGridData &MetaData, LevelHierarchyEntry *LevelArray[], Eint level,
                      Eint UpdateReplicatedGridsOnly);
#endif
double ReturnWallTime(void);

void fpcol(double *x, Eint n, Eint m, FILE *log_fptr);
bool _first = true;
static double RHperf[16];

Eint MustCollectParticlesToLevelZero = FALSE;  // Set only in NestedCosmologySimulationInitialize

#define NO_RH_PERF

/* RebuildHierarchy function */

Eint RebuildHierarchy(TopGridData *MetaData, LevelHierarchyEntry *LevelArray[], Eint level) {
  if (LevelSubCycleCount[level] % RebuildHierarchyCycleSkip[level]) {
    return SUCCESS;
  }

  if (ConductionDynamicRebuildHierarchy) {
    if (TimeSinceRebuildHierarchy[level] < dtRebuildHierarchy[level]) {
      return SUCCESS;
    } else {
      for (Eint i = level; i <= MaximumRefinementLevel; i++) {
        dtRebuildHierarchy[i] = -1.0;
        TimeSinceRebuildHierarchy[i] = 0.0;
      }
    }
  }

  double tt0, tt1;

  /* declarations */

  Eint dbx = 0;

  LCAPERF_START("RebuildHierarchy");
  TIMER_START("RebuildHierarchy");

  if (debug)
    enzo::print("RebuildHierarchy: level = {}\n", level);
  ReportMemoryUsage("Rebuild pos 1");

  bool ParticlesAreLocal, SyncNumberOfParticles = true;
  bool MoveStars = true;
  std::int64_t ncells;
  Eint i, j, k, grids, grids2, subgrids, MoveParticles;
  Eint TotalFlaggedCells, FlaggedGrids;
  LevelHierarchyEntry *Temp;

  if (_first) {
    for (i = 0; i < 16; i++)
      RHperf[i] = 0;
    _first = false;
  }

#ifdef MPI_INSTRUMENTATION
  double tmptime = starttime;
  starttime = MPI_Wtime();
  timer[0] += starttime - tmptime;
  counter[0]++;
#endif /* MPI_INSTRUMENTATION */

  /* --------------------------------------------------------------------- */
  /* For each grid on this level collect all the particles below it.
     Notice that this must be done even for static hierarchy's.  */

  /* Because we're storing particles in "empty" grids that are local
     to the subgrid, keep track of the number of particles stored
     locally.  Zero out NumberOfParticles on other processors, then
     collect the subgrid particles. */

  for (i = level; i < MAX_DEPTH_OF_HIERARCHY; i++)
    for (Temp = LevelArray[i]; Temp; Temp = Temp->NextGridThisLevel)
      if (MyProcessorNumber != Temp->GridData->ReturnProcessorNumber()) {
        Temp->GridData->SetNumberOfParticles(0);
        Temp->GridData->SetNumberOfStars(0);
        Temp->GridData->SetNumberOfActiveParticles(0);
      }

  /* The dynamic grids should be distributed enough to store the
     particles on each grid, so we'll collect the particles at the
     finest static subgrid level, which we find here. */

  Eint MaximumStaticSubgridLevel = -1;
  for (i = 0; i < MAX_STATIC_REGIONS; i++)
    MaximumStaticSubgridLevel = enzo::max(MaximumStaticSubgridLevel, StaticRefineRegionLevel[i]);
  if (MustCollectParticlesToLevelZero == TRUE) {
    MaximumStaticSubgridLevel = -1;  // Force particle collection to level 0 on first call.
    MustCollectParticlesToLevelZero = FALSE;
  }

  /* Calculate number of cells on each level */

  std::int64_t NumberOfCells[MAX_DEPTH_OF_HIERARCHY] = {0};
  if (SubgridSizeAutoAdjust == TRUE) {
    for (i = level; i < MAX_DEPTH_OF_HIERARCHY; i++) {
      NumberOfCells[i] = 0;
      for (Temp = LevelArray[i]; Temp; Temp = Temp->NextGridThisLevel)
        if (MyProcessorNumber == Temp->GridData->ReturnProcessorNumber())
          NumberOfCells[i] += Temp->GridData->GetActiveSize();
    }
    CommunicationAllSumValues(NumberOfCells, MAX_DEPTH_OF_HIERARCHY);
  }

  tt0 = ReturnWallTime();
  for (i = MAX_DEPTH_OF_HIERARCHY - 1; i > level; i--) {
    grids = 0;
    for (Temp = LevelArray[i]; Temp != NULL; Temp = Temp->NextGridThisLevel) {
      grids++;
    }
    if (grids == 0) {
      continue;
    }

    enzo::ScratchScope level_scratch;
    const std::size_t ngrids = static_cast<std::size_t>(grids);
    grid **GridPointer = level_scratch.alloc<grid *>(ngrids);
    grid **ContigiousGridList = level_scratch.alloc<grid *>(ngrids);
    HierarchyEntry **group_parents = level_scratch.alloc<HierarchyEntry *>(ngrids);
    Eint *group_head = level_scratch.alloc<Eint>(ngrids);
    Eint *group_tail = level_scratch.alloc<Eint>(ngrids);
    Eint *next_in_group = level_scratch.alloc<Eint>(ngrids);

    std::unordered_map<HierarchyEntry *, Eint> parent_to_group;
    parent_to_group.reserve(ngrids);
    Eint num_groups = 0;

    /* Find the ancestor at `level` for every grid at level `i` and group them
       in O(N) while preserving exact first-appearance parent and child order. */

    Eint g = 0;
    for (Temp = LevelArray[i]; Temp != NULL; Temp = Temp->NextGridThisLevel, g++) {
      GridPointer[g] = Temp->GridData;
      next_in_group[g] = -1;
      HierarchyEntry *parent = Temp->GridHierarchyEntry->ParentGrid;
      for (j = i - 1; j > level; j--) {
        parent = parent->ParentGrid;
      }

      auto [it, inserted] = parent_to_group.emplace(parent, num_groups);
      if (inserted) {
        const Eint grp = num_groups++;
        group_parents[grp] = parent;
        group_head[grp] = g;
        group_tail[grp] = g;
      } else {
        const Eint grp = it->second;
        next_in_group[group_tail[grp]] = g;
        group_tail[grp] = g;
      }
    }

    for (Eint grp = 0; grp < num_groups; grp++) {
      grids2 = 0;
      for (k = group_head[grp]; k >= 0; k = next_in_group[k]) {
        ContigiousGridList[grids2++] = GridPointer[k];
      }

      group_parents[grp]->GridData->MoveAllStars(grids2, ContigiousGridList,
                                                 MetaData->TopGridDims[0]);
      group_parents[grp]->GridData->MoveAllParticles(grids2, ContigiousGridList);

#ifdef TRANSFER
      /* Rescue all PhotonPackages before the subgrids are deleted. */
      group_parents[grp]->GridData->MoveAllPhotonPackages(grids2, ContigiousGridList);
#endif  // TRANSFER
    }

  }  // end: loop over levels
  tt1 = ReturnWallTime();
  RHperf[0] += tt1 - tt0;

  /* If the initial level is finer than the finest level with static
     subgrids, we must collect all of the particles on the grids' host
     processor before rebuilding.  Before MoveAllParticles did
     this. */

  tt0 = ReturnWallTime();
  if (level > MaximumStaticSubgridLevel) {
    ParticlesAreLocal = false;
    SyncNumberOfParticles = false;
    CommunicationCollectParticles(LevelArray, level, ParticlesAreLocal, SyncNumberOfParticles,
                                  MoveStars, SIBLINGS_ONLY);
    ParticlesAreLocal = true;
    SyncNumberOfParticles = true;
  }
  tt1 = ReturnWallTime();
  RHperf[2] += tt1 - tt0;

  /* --------------------------------------------------------------------- */
  /* if this is level 0 then transfer particles between grids. */

  tt0 = ReturnWallTime();
  if (dbx)
    enzo::print(stderr, "Rebuild pos 2\n");
  ReportMemoryUsage("Rebuild pos 2");
  if (level == 0) {
    grids = 0;
    for (Temp = LevelArray[0]; Temp != NULL; Temp = Temp->NextGridThisLevel) {
      grids++;
    }
    enzo::ScratchScope l0_scratch;
    grid **GridPointer = l0_scratch.alloc<grid *>(static_cast<std::size_t>(grids));
    Eint g = 0;
    Temp = LevelArray[0];
    while (Temp != NULL) {
      Temp->GridData->DebugCheck("Before TransferParticles");
      GridPointer[g++] = Temp->GridData;
      Temp = Temp->NextGridThisLevel;
    }

    CommunicationTransferParticles(GridPointer, grids, MetaData->TopGridDims);
    CommunicationTransferStars(GridPointer, grids, MetaData->TopGridDims);
    CommunicationTransferActiveParticles(GridPointer, grids, MetaData->TopGridDims);

    /* We need to collect particles again */

    if (level > MaximumStaticSubgridLevel) {
      ParticlesAreLocal = false;
      SyncNumberOfParticles = true;
      CommunicationCollectParticles(LevelArray, level, ParticlesAreLocal, SyncNumberOfParticles,
                                    MoveStars, SIBLINGS_ONLY);
      ParticlesAreLocal = true;
      SyncNumberOfParticles = true;
    }

  }  // ENDIF level 0
  tt1 = ReturnWallTime();
  RHperf[1] += tt1 - tt0;

  /* --------------------------------------------------------------------- */
  /* Transfer particle between grids on this level to make sure that
     each grid contains all of the particles that it should (in case
     some particles have moved outside of this grid's boundaries).
     (This does the same as the previous routine but is not optimized
     for level 0 and does not make sure that all particles have been
     transfered).  This must be done after CommunicationCollectParticles.
  */

  if (MoveParticlesBetweenSiblings && level > enzo::max(MaximumStaticSubgridLevel, 0))
    CommunicationTransferSubgridParticles(LevelArray, MetaData, level);

  /* --------------------------------------------------------------------- */
  /* For dynamic hierarchies, rebuild the grid structure. */

  if (dbx)
    enzo::print(stderr, "Rebuild pos 3\n");
  ReportMemoryUsage("Rebuild pos 3");
  if (MetaData->StaticHierarchy == FALSE) {
    //    if (debug) ReportMemoryUsage("Memory usage report: Rebuild 1");

    /* 1) Create a new TempLevelArray in which to keep the old grids. */

    LevelHierarchyEntry *TempLevelArray[MAX_DEPTH_OF_HIERARCHY];
    for (i = level + 1; i < MAX_DEPTH_OF_HIERARCHY; i++) {
      TempLevelArray[i] = LevelArray[i];
      LevelArray[i] = NULL;
    }
    TempLevelArray[level] = LevelArray[level];

    /* 2) Clean up (delete excess baggage) all grids on this level and below.
          And delete the old hierarchy entries at the same time. */

    for (i = level; i < MAX_DEPTH_OF_HIERARCHY; i++) {
      Temp = TempLevelArray[i];

      while (Temp != NULL) {
        Temp->GridData->CleanUp();
        if (i > level)
          delete Temp->GridHierarchyEntry;
        Temp = Temp->NextGridThisLevel;
      }  // end: if (i > level)

    }  // end: loop over levels

    //    if (debug) ReportMemoryUsage("Memory usage report: Rebuild 3");

    /* 3) Rebuild all grids on this level and below.  Note: All the grids
          in LevelArray[level+] have been deleted. */

    for (i = level; i < MAX_DEPTH_OF_HIERARCHY - 1; i++) {
      /* If there are no grids on this level, exit. */

      if (LevelArray[i] == NULL)
        break;

      /* Determine the subgrid minimum and maximum sizes, if
         requested.

         If we are initializing and on our first trip through
         the hierachy, use the number of cells on the parent
         level to estimate the grid efficiency parameters
      */

      if (NumberOfCells[i + 1] == 0)
        ncells = NumberOfCells[i];
      else
        ncells = NumberOfCells[i + 1];

      DetermineSubgridSizeExtrema(ncells, i + 1, MaximumStaticSubgridLevel + 1);

      /* 3a) Generate an array of grids on this level. */

      grids = 0;
      for (Temp = LevelArray[i]; Temp != NULL; Temp = Temp->NextGridThisLevel) {
        grids++;
      }
      enzo::ScratchScope build_scratch;
      HierarchyEntry **GridHierarchyPointer =
          build_scratch.alloc<HierarchyEntry *>(static_cast<std::size_t>(grids));
      j = 0;
      Temp = LevelArray[i];
      while (Temp != NULL) {
        GridHierarchyPointer[j++] = Temp->GridHierarchyEntry;
        Temp = Temp->NextGridThisLevel;
      }

      /* 3b.1) Loop over grids, creating the particle mass flagging
	 field by considering particles on all processors.  They
	 aren't on the local processor anymore to distribute memory
	 usage when running large nested grid runs.  We want to do
	 this in a separate loop from FindSubgrids to improve parallel
	 efficiency. */

      ParticlesAreLocal = (i > MaximumStaticSubgridLevel);
      MoveParticles = (ParticlesAreLocal) ? TRUE : FALSE;

      tt0 = ReturnWallTime();
      DepositParticleMassFlaggingField(LevelArray, i, ParticlesAreLocal);
      tt1 = ReturnWallTime();
      RHperf[3] += tt1 - tt0;

      /* Deposit flagging field for active particles.

     NJG:  This is a hack so that the accretion zone of sink particles are
           resolved at all times.  While this will work fine for small number of
           particles, there will be scaling issues if one tries to do nonlocal
           refinement on large numbers of particles
       */

      tt0 = ReturnWallTime();
      DepositActiveParticleMassFlaggingField(LevelArray, i, MetaData->TopGridDims);
      tt1 = ReturnWallTime();
      RHperf[3] += tt1 - tt0;

      /* 3b.2) Loop over grids creating new (but empty!) subgrids
	 (This also properly fills out the GridHierarchy tree). */

      tt0 = ReturnWallTime();
      TotalFlaggedCells = FlaggedGrids = 0;
      for (j = 0; j < grids; j++)
        FindSubgrids(GridHierarchyPointer[j], i, TotalFlaggedCells, FlaggedGrids);
      CommunicationSumValues(&TotalFlaggedCells, 1);
      CommunicationSumValues(&FlaggedGrids, 1);
      if (debug)
        enzo::print("RebuildHierarchy[{}]: Flagged {}/{} grids. {} flagged cells\n", i,
                    FlaggedGrids, grids, TotalFlaggedCells);
      tt1 = ReturnWallTime();
      RHperf[4] += tt1 - tt0;

      /* Share the new grids among processors. */

      tt0 = ReturnWallTime();
      CommunicationShareGrids(GridHierarchyPointer, grids, MoveParticles);
      tt1 = ReturnWallTime();
      RHperf[5] += tt1 - tt0;

      /* 3c) Combine the many linked-lists of subgrids into the LevelArray
	 linked list. */

      tt0 = ReturnWallTime();
      for (j = 0; j < grids; j++)
        if (GridHierarchyPointer[j]->NextGridNextLevel != NULL)
          AddLevel(LevelArray, GridHierarchyPointer[j]->NextGridNextLevel, i + 1);
      tt1 = ReturnWallTime();
      RHperf[6] += tt1 - tt0;

      /* 3g) loop over parent, and copy particles to new grids
	     (all local to this processor) . */

      /* JHW (May 2009) For levels with static subgrids, the particles
	 are still on the same processor as they were before we
	 entered RebuildHierarchy.  We only collect them on the
	 correct processor after everything is rebuilt when we reach
	 the finest level with static subgrids and after load
	 balancing to distribute memory usage.. */

      tt0 = ReturnWallTime();
      CommunicationCollectParticles(LevelArray, i, ParticlesAreLocal, SyncNumberOfParticles,
                                    MoveStars, SUBGRIDS_LOCAL);
      tt1 = ReturnWallTime();
      RHperf[7] += tt1 - tt0;

      /* 3d) Create an array of the new subgrids. */

      subgrids = 0;
      for (Temp = LevelArray[i + 1]; Temp != NULL; Temp = Temp->NextGridThisLevel) {
        subgrids++;
      }
      HierarchyEntry **SubgridHierarchyPointer =
          build_scratch.alloc<HierarchyEntry *>(static_cast<std::size_t>(subgrids));
      j = 0;
      Temp = LevelArray[i + 1];
      while (Temp != NULL) {
        SubgridHierarchyPointer[j++] = Temp->GridHierarchyEntry;
        Temp = Temp->NextGridThisLevel;
      }

      //Old fine grids are necessary during the interpolation for ensuring DivB = 0 with MHDCT
      //Note that this is a loop the size of N_{new sub grids} * N_{old sub grids}.  Fast Sib locator
      //needs to be employed here.
      if (UseMHDCT) {
        for (j = 0; j < subgrids; j++) {
          if (SubgridHierarchyPointer[j]->GridData->MHD_SendOldFineGrids(
                  TempLevelArray[i + 1], SubgridHierarchyPointer[j]->ParentGrid->GridData,
                  MetaData) == FALSE) {
            ENZO_FAIL("Error in SendOldFineGrids");
          }
        }
      }

      /* 3e) For each new subgrid, interpolate from parent and then
	 copy from old subgrids.  For each old subgrid, decrement the
	 Overlap counter, deleting the grid which it reaches zero. */

      tt0 = ReturnWallTime();
      for (j = 0; j < subgrids; j++) {
        SubgridHierarchyPointer[j]->ParentGrid->GridData->DebugCheck("Rebuild parent");

        if (RandomForcing) {  //AK
          SubgridHierarchyPointer[j]->GridData->AppendForcingToBaryonFields();
          SubgridHierarchyPointer[j]->ParentGrid->GridData->AppendForcingToBaryonFields();
        }

        SubgridHierarchyPointer[j]->GridData->InterpolateFieldValues(
            SubgridHierarchyPointer[j]->ParentGrid->GridData, TempLevelArray[i + 1], MetaData);

        if (RandomForcing) {  //AK
          SubgridHierarchyPointer[j]->GridData->RemoveForcingFromBaryonFields();
          SubgridHierarchyPointer[j]->ParentGrid->GridData->RemoveForcingFromBaryonFields();
        }

        SubgridHierarchyPointer[j]->GridData->DebugCheck("Rebuild child");
      }
      tt1 = ReturnWallTime();
      RHperf[8] += tt1 - tt0;

      /* 3f) Loop over the old grids and copy the data into the new grids.
             This is done in two steps in order to speed up the search,
             first we generate a chaining mesh with a linked list that lists
	     all new subgrids by location.  Then, we use that to generate a
	     sibling list for each of the old grids, and copy the data. */

      tt0 = ReturnWallTime();
      if (dbx)
        enzo::print(stderr, "RH: Initialize FSL \n");
      ChainingMeshStructure ChainingMesh;
      FastSiblingLocatorInitialize(&ChainingMesh, MetaData->TopGridRank, MetaData->TopGridDims);
      tt1 = ReturnWallTime();
      RHperf[9] += tt1 - tt0;

      /*  Add all the new subgrids to the chaining mesh. */

      if (dbx)
        enzo::print(stderr, "RH: FSL AddGrid entry \n");

      tt0 = ReturnWallTime();
      for (j = 0; j < subgrids; j++)
        SubgridHierarchyPointer[j]->GridData->FastSiblingLocatorAddGrid(&ChainingMesh);
      tt1 = ReturnWallTime();
      RHperf[10] += tt1 - tt0;

      if (dbx)
        enzo::print(stderr, "RH: FSL AddGrid exit \n");

      /* Copy data from old to new grids */

      tt0 = ReturnWallTime();
      CopyZonesFromOldGrids(TempLevelArray[i + 1], MetaData, ChainingMesh);
      tt1 = ReturnWallTime();
      RHperf[12] += tt1 - tt0;

      /* Clean up chaining mesh. */

      FastSiblingLocatorFinalize(&ChainingMesh);

      tt0 = ReturnWallTime();
      /* Redistribute grids over processors to Load balance. */
      switch (LoadBalancing) {
        case 1:
        case 2:
        case 3:
          if (i >= LoadBalancingMinLevel && i <= LoadBalancingMaxLevel)
            CommunicationLoadBalanceGrids(SubgridHierarchyPointer, subgrids, MoveParticles);
          break;
        case 4:
          if (i >= LoadBalancingMinLevel && i <= LoadBalancingMaxLevel)
            LoadBalanceHilbertCurve(SubgridHierarchyPointer, subgrids, MoveParticles);
          break;
        default:
          break;
      }
      tt1 = ReturnWallTime();
      RHperf[13] += tt1 - tt0;

      /* If this is the finest level with static subgrids, the grids
	 should be distributed enough to collect the particles on each
	 host processor. */

      tt0 = ReturnWallTime();
      if (i == MaximumStaticSubgridLevel)
        for (j = level; j <= MaximumStaticSubgridLevel + 1; j++)
          if (LevelArray[j] != NULL)
            CommunicationCollectParticles(LevelArray, j, ParticlesAreLocal, SyncNumberOfParticles,
                                          MoveStars, SIBLINGS_ONLY);
      tt1 = ReturnWallTime();
      RHperf[14] += tt1 - tt0;

      /* 3h) Clean up the LevelHierarchy entries for the old subgrids.
	     Also, we can check to see if any old subgrids were missed. */

      while (TempLevelArray[i + 1] != NULL) {
        Temp = TempLevelArray[i + 1]->NextGridThisLevel;

        if (TempLevelArray[i + 1]->GridData != NULL)
          ENZO_FAIL("An old subgrid was not deleted.  Why?");

        /* Remove the LevelHierarchy entry for that grid. */

        delete TempLevelArray[i + 1];
        TempLevelArray[i + 1] = Temp;
      }

    }  // end: loop over levels

  }  // end: if (StaticHierarchy == FALSE)

  /* --------------------------------------------------------------------- */
  /* Redistribute particles: for each grid, move the particles that belong in
     it's subgrids (this only has to be done if we didn't just do a rebuild
      since the rebuild does this as it goes). */

  if (MetaData->StaticHierarchy == TRUE) {
    for (i = level; i < MAX_DEPTH_OF_HIERARCHY - 1; i++) {
      /* If there are no grids on this level, exit. */

      if (LevelArray[i] == NULL)
        break;

      /* 3a) Generate an array of grids on this level and group subgrids by parent in O(N). */

      grids = 0;
      for (Temp = LevelArray[i]; Temp != NULL; Temp = Temp->NextGridThisLevel) {
        grids++;
      }
      subgrids = 0;
      for (Temp = LevelArray[i + 1]; Temp != NULL; Temp = Temp->NextGridThisLevel) {
        subgrids++;
      }

      enzo::ScratchScope static_scratch;
      const std::size_t ngrids = static_cast<std::size_t>(grids);
      const std::size_t nsubgrids = static_cast<std::size_t>(subgrids);
      HierarchyEntry **GridHierarchyPointer = static_scratch.alloc<HierarchyEntry *>(ngrids);
      Eint *parent_head = static_scratch.alloc<Eint>(ngrids);
      Eint *parent_tail = static_scratch.alloc<Eint>(ngrids);
      Eint *parent_count = static_scratch.alloc<Eint>(ngrids);

      j = 0;
      for (Temp = LevelArray[i]; Temp != NULL; Temp = Temp->NextGridThisLevel, j++) {
        GridHierarchyPointer[j] = Temp->GridHierarchyEntry;
        Temp->GridData->SetGridID(j);
        parent_head[j] = -1;
        parent_tail[j] = -1;
        parent_count[j] = 0;
      }

      if (subgrids > 0) {
        grid **SubgridData = static_scratch.alloc<grid *>(nsubgrids);
        Eint *next_child = static_scratch.alloc<Eint>(nsubgrids);
        grid **ToGrids = static_scratch.alloc<grid *>(nsubgrids);

        k = 0;
        for (Temp = LevelArray[i + 1]; Temp != NULL; Temp = Temp->NextGridThisLevel, k++) {
          Temp->GridData->SetGridID(k);
          SubgridData[k] = Temp->GridData;
          next_child[k] = -1;
          const Eint p = Temp->GridHierarchyEntry->ParentGrid->GridData->GetGridID();
          if (parent_head[p] < 0) {
            parent_head[p] = k;
            parent_tail[p] = k;
          } else {
            next_child[parent_tail[p]] = k;
            parent_tail[p] = k;
          }
          parent_count[p]++;
        }

        /* 3g) loop over parent, and copy particles only to its own subgrids. */

        for (j = 0; j < grids; j++) {
          if (parent_count[j] > 0) {
            GridHierarchyPointer[j]->GridData->ZeroSolutionUnderSubgrid(NULL,
                                                                        ZERO_UNDER_SUBGRID_FIELD);

            Eint child_count = 0;
            for (k = parent_head[j]; k >= 0; k = next_child[k]) {
              if (GridHierarchyPointer[j]->GridData->ZeroSolutionUnderSubgrid(
                      SubgridData[k], ZERO_UNDER_SUBGRID_FIELD, Real(child_count + 1)) == FAIL)
                ENZO_FAIL("Error in grid->ZeroSolutionUnderSubgrid.");
              ToGrids[child_count++] = SubgridData[k];
            }

            if (GridHierarchyPointer[j]->GridData->MoveSubgridActiveParticles(child_count, ToGrids,
                                                                              FALSE) == FAIL)
              ENZO_FAIL("Error in grid->MoveSubgridActiveParticles.");

            if (GridHierarchyPointer[j]->GridData->MoveSubgridStars(child_count, ToGrids, FALSE) ==
                FAIL)
              ENZO_FAIL("Error in grid->MoveSubgridStars.");

            if (GridHierarchyPointer[j]->GridData->MoveSubgridParticlesFast(child_count, ToGrids,
                                                                            FALSE) == FAIL)
              ENZO_FAIL("Error in grid->MoveSubgridParticlesFast.");
          }
        }
      }

      /* Set boundary conditions. */

      LevelHierarchyEntry *Temp = LevelArray[i + 1];
      while (Temp != NULL) {
        if (Temp->GridData->InterpolateBoundaryFromParent(
                Temp->GridHierarchyEntry->ParentGrid->GridData) == FAIL)
          ENZO_FAIL("Error in grid->InterpolateBoundaryFromParent.");

        Temp = Temp->NextGridThisLevel;
      }

    }  // end: loop over levels

  }  // end: if (StaticHierarchy == TRUE)

  /* set grid IDs */

  for (i = level; i < MAX_DEPTH_OF_HIERARCHY - 1; i++)
    for (Temp = LevelArray[i], j = 0; Temp; Temp = Temp->NextGridThisLevel, j++)
      Temp->GridData->SetGridID(j);

#ifdef DEBUG_AP
  for (i = level; i < MAX_DEPTH_OF_HIERARCHY - 1; i++)
    for (Temp = LevelArray[i], j = 0; Temp; Temp = Temp->NextGridThisLevel, j++)
      Temp->GridData->DebugActiveParticles(i);
#endif /* DEBUG_AP */

  /* update all SubgridMarkers */

#ifdef TRANSFER
  SetSubgridMarker(*MetaData, LevelArray, level, FALSE);
#endif /* TRANSFER  */

#ifdef MPI_INSTRUMENTATION
  endtime = MPI_Wtime();
  timer[1] += endtime - starttime;
  counter[1]++;
#endif /* MPI_INSTRUMENTATION */

  /* Done for this level. */

#ifdef RH_PERF
#ifdef USE_MPI
  CommunicationReduceValues(RHperf, 16, MPI_MAX);
#endif
  //CommunicationSumValues(RHperf, 16);
  if (debug)
    fpcol(RHperf, 16, 16, stdout);
#endif /* RH_PERF */
  ReportMemoryUsage("Rebuild pos 4");
  TIMER_STOP("RebuildHierarchy");
  LCAPERF_STOP("RebuildHierarchy");
  return SUCCESS;
}
