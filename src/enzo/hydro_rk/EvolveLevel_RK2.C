/***********************************************************************
/
/  EVOLVE LEVEL USING RUNGE-KUTTA2 METHOD
/
/  written by: Peng Wang & Tom Abel 
/  date:       May, 2007
/  modified1:
/
/  PURPOSE:
/         Evolve Hydro & MHD using 2nd order Runge-Kutta method.
/
************************************************************************/
#include "preincludes.h"

#ifdef USE_MPI
#include "mpi.h"
#endif /* USE_MPI */

#include <stdlib.h>
#include <stdio.h>
#include <math.h>
#include <unistd.h>
#include "EnzoTiming.h"
#include "performance.h"
#include "EnzoTiming.h"
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "CommunicationUtilities.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Hierarchy.h"
#include "TopGridData.h"
#include "Grid.h"
#include "FastSiblingLocator.h"
#include "LevelHierarchy.h"
#ifdef TRANSFER
#include "ImplicitProblemABC.h"
#endif

/* function prototypes */

Eint StarParticleInitialize(HierarchyEntry *Grids[], TopGridData *MetaData, Eint NumberOfGrids,
                            LevelHierarchyEntry *LevelArray[], Eint ThisLevel, Star *&AllStars,
                            Eint TotalStarParticleCountPrevious[]);
Eint StarParticleFinalize(HierarchyEntry *Grids[], TopGridData *MetaData, Eint NumberOfGrids,
                          LevelHierarchyEntry *LevelArray[], Eint level, Star *&AllStars,
                          Eint TotalStarParticleCountPrevious[], Eint &OutputNow);
Eint AdjustRefineRegion(LevelHierarchyEntry *LevelArray[], TopGridData *MetaData, Eint EL_level);
Eint ComputeDednerWaveSpeeds(TopGridData *MetaData, LevelHierarchyEntry *LevelArray[], Eint level,
                             FLOAT dt0);
#ifdef TRANSFER
Eint EvolvePhotons(TopGridData *MetaData, LevelHierarchyEntry *LevelArray[], Star *&AllStars,
                   FLOAT GridTime, Eint level, Eint LoopTime = TRUE);
Eint RadiativeTransferPrepare(LevelHierarchyEntry *LevelArray[], Eint level, TopGridData *MetaData,
                              Star *&AllStars, Real dtLevelAbove);
#endif

Eint CreateSiblingList(HierarchyEntry **Grids, Eint NumberOfGrids, SiblingGridList *SiblingList,
                       Eint StaticLevelZero, TopGridData *MetaData, Eint level);
void DeleteFluxes(fluxes *Fluxes);
Eint RebuildHierarchy(TopGridData *MetaData, LevelHierarchyEntry *LevelArray[], Eint level);
Eint ReportMemoryUsage(const char *header = NULL);
Eint UpdateParticlePositions(grid *Grid);
Eint CheckEnergyConservation(HierarchyEntry *Grids[], Eint grid, Eint NumberOfGrids, Eint level,
                             Real dt);
Eint GenerateGridArray(LevelHierarchyEntry *LevelArray[], Eint level, HierarchyEntry **Grids[]);
Eint CallProblemSpecificRoutines(TopGridData *MetaData, HierarchyEntry *ThisGrid, Eint GridNum,
                                 Real *norm, Real TopGridTimeStep, Eint level,
                                 Eint LevelCycleCount[]);  //moo

#ifdef FAST_SIB
Eint PrepareDensityField(LevelHierarchyEntry *LevelArray[], Eint level, TopGridData *MetaData,
                         FLOAT When, SiblingGridList **SiblingGridListStorage);
Eint SetAccelerationBoundary(HierarchyEntry *Grids[], Eint NumberOfGrids,
                             SiblingGridList SiblingList[], Eint level, TopGridData *MetaData,
                             ExternalBoundary *Exterior, LevelHierarchyEntry *Level,
                             Eint CycleNumber);
#else   // !FAST_SIB
Eint PrepareDensityField(LevelHierarchyEntry *LevelArray[], Eint level, TopGridData *MetaData,
                         FLOAT When);
Eint SetAccelerationBoundary(HierarchyEntry *Grids[], Eint NumberOfGrids, Eint level,
                             TopGridData *MetaData, ExternalBoundary *Exterior,
                             LevelHierarchyEntry *Level, Eint CycleNumber);
#endif  // end FAST_SIB

Eint SetBoundaryConditions(HierarchyEntry *Grids[], Eint NumberOfGrids,
                           SiblingGridList SiblingList[], Eint level, TopGridData *MetaData,
                           ExternalBoundary *Exterior);
#ifdef FAST_SIB
Eint SetBoundaryConditions(HierarchyEntry *Grids[], Eint NumberOfGrids,
                           SiblingGridList SiblingList[], Eint level, TopGridData *MetaData,
                           ExternalBoundary *Exterior, LevelHierarchyEntry *Level);
#else
Eint SetBoundaryConditions(HierarchyEntry *Grids[], Eint NumberOfGrids, Eint level,
                           TopGridData *MetaData, ExternalBoundary *Exterior,
                           LevelHierarchyEntry *Level);
#endif

namespace {
#ifdef FAST_SIB
inline Eint InvokeSetBoundaryConditions(HierarchyEntry *Grids[], Eint NumberOfGrids,
                                        SiblingGridList SiblingList[], Eint level,
                                        TopGridData *MetaData, ExternalBoundary *Exterior,
                                        LevelHierarchyEntry *Level) {
  return SetBoundaryConditions(Grids, NumberOfGrids, SiblingList, level, MetaData, Exterior, Level);
}
#else
inline Eint InvokeSetBoundaryConditions(HierarchyEntry *Grids[], Eint NumberOfGrids,
                                        SiblingGridList *, Eint level, TopGridData *MetaData,
                                        ExternalBoundary *Exterior, LevelHierarchyEntry *Level) {
  return SetBoundaryConditions(Grids, NumberOfGrids, level, MetaData, Exterior, Level);
}
#endif
}  // namespace
Eint OutputFromEvolveLevel(LevelHierarchyEntry *LevelArray[], TopGridData *MetaData, Eint level,
                           ExternalBoundary *Exterior, Eint OutputNow
#ifdef TRANSFER
                           ,
                           ImplicitProblemABC *ImplicitSolver
#endif
);

Eint UpdateFromFinerGrids(Eint level, HierarchyEntry *Grids[], Eint NumberOfGrids,
                          Eint NumberOfSubgrids[], fluxes **SubgridFluxesEstimate[],
                          LevelHierarchyEntry *SUBlingList[], TopGridData *MetaData);

#ifdef FAST_SIB
Eint CreateSUBlingList(TopGridData *MetaData, LevelHierarchyEntry *LevelArray[], Eint level,
                       SiblingGridList SiblingList[], LevelHierarchyEntry ***SUBlingList);
#else
Eint CreateSUBlingList(TopGridData *MetaData, LevelHierarchyEntry *LevelArray[], Eint level,
                       LevelHierarchyEntry ***SUBlingList);
#endif /* FAST_SIB */
Eint DeleteSUBlingList(Eint NumberOfGrids, LevelHierarchyEntry **SUBlingList);

// int UpdateFromFinerGrids(HierarchyEntry *Grids[], int NumberOfGrids,
// 			 int NumberOfSubgrids[],
// 			 fluxes **SubgridFluxesEstimate[]);
Eint CommunicationUpdateStarParticleCount(HierarchyEntry *Grids[], TopGridData *MetaData,
                                          Eint NumberOfGrids);
Eint CreateFluxes(HierarchyEntry *Grids[], fluxes **SubgridFluxesEstimate[], Eint NumberOfGrids,
                  Eint NumberOfSubgrids[]);
Eint FinalizeFluxes(HierarchyEntry *Grids[], fluxes **SubgridFluxesEstimate[], Eint NumberOfGrids,
                    Eint NumberOfSubgrids[]);
Eint RadiationFieldUpdate(LevelHierarchyEntry *LevelArray[], Eint level, TopGridData *MetaData);
Eint WriteStreamData(LevelHierarchyEntry *LevelArray[], Eint level, TopGridData *MetaData,
                     Eint *CycleCount, Eint open = FALSE);
//int WriteMovieData(char *basename, int filenumber,
//		   LevelHierarchyEntry *LevelArray[], TopGridData *MetaData,
//		   FLOAT WriteTime);
Eint WriteTracerParticleData(char *basename, Eint filenumber, LevelHierarchyEntry *LevelArray[],
                             TopGridData *MetaData, FLOAT WriteTime);
Eint FastSiblingLocatorInitialize(ChainingMeshStructure *Mesh, Eint Rank, Eint TopGridDims[]);
Eint FastSiblingLocatorFinalize(ChainingMeshStructure *Mesh);
Eint FastSiblingLocatorInitializeStaticChainingMesh(ChainingMeshStructure *Mesh, Eint Rank,
                                                    Eint TopGridDims[]);

double ReturnWallTime();
Eint CallPython(LevelHierarchyEntry *LevelArray[], TopGridData *MetaData, Eint level,
                Eint from_topgrid);
Eint SetLevelTimeStep(HierarchyEntry *Grids[], Eint NumberOfGrids, Eint level,
                      Real *dtThisLevelSoFar, Real *dtThisLevel, Real dtLevelAbove);

void my_exit(Eint status);

/* Counters for performance and cycle counting. */

static Eint MovieCycleCount[MAX_DEPTH_OF_HIERARCHY];
static double LevelZoneCycleCount[MAX_DEPTH_OF_HIERARCHY];
static double LevelZoneCycleCountPerProc[MAX_DEPTH_OF_HIERARCHY];

Eint ComputeRandomForcingNormalization(LevelHierarchyEntry *LevelArray[], Eint level,
                                       TopGridData *MetaData, Real *norm, Real *pTopGridTimeStep);
static Real norm = 0.0;             //AK
static Real TopGridTimeStep = 0.0;  //AK

Eint ComputeStochasticForcing(TopGridData *MetaData, HierarchyEntry *Grids[], Eint NumberOfGrids);

#ifdef STATIC_SIBLING_LIST
static SiblingGridList StaticSiblingList[MAX_NUMBER_OF_SUBGRIDS];
static Eint StaticLevelZero = 1;
#else
static Eint StaticLevelZero = 0;
#endif

extern Eint RK2SecondStepBaryonDeposit;

/* EvolveGrid function */

Eint EvolveLevel_RK2(TopGridData *MetaData, LevelHierarchyEntry *LevelArray[], Eint level,
                     Real dtLevelAbove, ExternalBoundary *Exterior,
#ifdef TRANSFER
                     ImplicitProblemABC *ImplicitSolver,
#endif
                     FLOAT dt0, SiblingGridList *SiblingGridListStorage[]) {

  enzo::print(stderr,
              "The Runge-Kutta EvolveLevel calls have been moved to the main EvolveLevel.\n");
  enzo::print(stderr,
              "Please contact the Enzo team for assistance if you have added functionality here");
  ENZO_FAIL("EvolveLevel_RK2 has been downsized.")

  Eint cycle = 0, counter = 0, grid1;
  HierarchyEntry *NextGrid;
  Eint OutputNow = FALSE;

  char level_name[MAX_LINE_LENGTH];
  enzo::format_to_buf(level_name, "Level_{:02d}", level);

  /* Create a SUBling list of the subgrids */
  LevelHierarchyEntry **SUBlingList;

  FLOAT When;

  /* Create an array (Grids) of all the grids. */

  HierarchyEntry **Grids;
  Eint NumberOfGrids = GenerateGridArray(LevelArray, level, &Grids);
  Eint *NumberOfSubgrids = new Eint[NumberOfGrids];
  fluxes ***SubgridFluxesEstimate = new fluxes **[NumberOfGrids];
  Eint *TotalStarParticleCountPrevious = new Eint[NumberOfGrids];

  /* Initialize the chaining mesh used in the FastSiblingLocator. */

  SiblingGridList *SiblingList = new SiblingGridList[NumberOfGrids];
  CreateSiblingList(Grids, NumberOfGrids, SiblingList, StaticLevelZero, MetaData, level);
  SiblingGridListStorage[level] = SiblingList;

  /* On the top grid, adjust the refine region so that only the finest
     particles are included.  We don't want the more massive particles
     to contaminate the high-resolution region. */

  AdjustRefineRegion(LevelArray, MetaData, level);

  /* ================================================================== */
  /* For each grid: a) interpolate boundaries from its parent.
                    b) copy any overlapping zones.  */

#ifdef FAST_SIB
  SetBoundaryConditions(Grids, NumberOfGrids, SiblingList, level, MetaData, Exterior,
                        LevelArray[level]);
#else
  SetBoundaryConditions(Grids, NumberOfGrids, level, MetaData, Exterior, LevelArray[level]);
#endif

  /* Count the number of colours in the first grid (to define NColor) */

  Grids[0]->GridData->SetNumberOfColours();
  if (debug)
    enzo::print(stdout, "EvolveLevel_RK2: NColor = {}, NSpecies = {}\n", NColor, NSpecies);

  /* Clear the boundary fluxes for all Grids (this will be accumulated over
     the subcycles below (i.e. during one current grid step) and used to by the
     current grid to correct the zones surrounding this subgrid (step #18). */

  for (grid1 = 0; grid1 < NumberOfGrids; grid1++)
    Grids[grid1]->GridData->ClearBoundaryFluxes();

  /* After we calculate the ghost zones, we can initialize streaming
     data files (only on level 0) */

  if (MetaData->FirstTimestepAfterRestart == TRUE && level == 0)
    WriteStreamData(LevelArray, level, MetaData, MovieCycleCount);

  /* ================================================================== */
  /* Loop over grid timesteps until the elapsed time equals the timestep 
     from the level above (or loop once for the top level). */

  while (dtThisLevelSoFar[level] < dtLevelAbove) {
    TIMER_START(level_name);
    SetLevelTimeStep(Grids, NumberOfGrids, level, &dtThisLevelSoFar[level], &dtThisLevel[level],
                     dtLevelAbove);

    /* Streaming movie output (write after all parent grids are
       updated) */

    WriteStreamData(LevelArray, level, MetaData, MovieCycleCount);

    /* Initialize the star particles */

    Star *AllStars = NULL;
    StarParticleInitialize(Grids, MetaData, NumberOfGrids, LevelArray, level, AllStars,
                           TotalStarParticleCountPrevious);

#ifdef TRANSFER
    RadiativeTransferPrepare(LevelArray, level, MetaData, AllStars, dtLevelAbove);
    FLOAT GridTime = Grids[0]->GridData->ReturnTime() + dtThisLevel[level];
    EvolvePhotons(MetaData, LevelArray, AllStars, GridTime, level);
#endif /* TRANSFER */

    CreateFluxes(Grids, SubgridFluxesEstimate, NumberOfGrids, NumberOfSubgrids);

    /* For each grid, compute the number of it's subgrids. */

    for (grid1 = 0; grid1 < NumberOfGrids; grid1++) {
      NextGrid = Grids[grid1]->NextGridNextLevel;
      counter = 0;
      while (NextGrid != NULL) {
        NextGrid = NextGrid->NextGridThisLevel;
        if (++counter > MAX_NUMBER_OF_SUBGRIDS)
          ENZO_FAIL("More subgrids than MAX_NUMBER_OF_SUBGRIDS.");
      }
      NumberOfSubgrids[grid1] = counter + 1;
    }

    /* compute wave speed Reference: Matsumoto, PASJ, 2007, 59, 905 */

    if ((HydroMethod == MHD_RK) && (level == 0))
      ComputeDednerWaveSpeeds(MetaData, LevelArray, level, dt0);

    if (debug1 && HydroMethod == MHD_RK && (MyProcessorNumber == ROOT_PROCESSOR))
      enzo::print(stderr, "wave speeds: timestep: {}  C_h: {:g}  C_p: {:g}\n ",
                  enzo::full_prec(dt0), C_h, C_p);

    When = 0.5;
    //    RK2SecondStepBaryonDeposit = 1;
    if (SelfGravity) {
#ifdef FAST_SIB
      PrepareDensityField(LevelArray, level, MetaData, When, SiblingGridListStorage);
#else   // !FAST_SIB
      PrepareDensityField(LevelArray, level, MetaData, When);
#endif  // end FAST_SIB
    }
    /* Prepare normalization for random forcing. Involves top grid only. */

    ComputeRandomForcingNormalization(LevelArray, 0, MetaData, &norm, &TopGridTimeStep);

    /* Compute stochastic force field via FFT from the specturm. */

    if (DrivenFlowProfile) {
      if (MyProcessorNumber == ROOT_PROCESSOR)
        if (debug)
          enzo::print("Level {}: computing stochastic force field on {} grids...\n", level,
                      NumberOfGrids);
      if (ComputeStochasticForcing(MetaData, Grids, NumberOfGrids) == FAIL) {
        enzo::print(stderr, "Error in ComputeStochasticForcing.\n");
        return FAIL;
      }
      if (MyProcessorNumber == ROOT_PROCESSOR)
        if (debug)
          enzo::print("finished\n");
    }

    /* Solve the radiative transfer */

    /* Compute particle-particle acceleration */

    /*    if (NBodyDirectSummation == TRUE) 
      for (grid1 = 0; grid1 < NumberOfGrids; grid1++)
      Grids[grid1]->GridData->ComputeParticleParticleAcceleration(level); */

    /* ------------------------------------------------------- */
    /* Evolve all grids by timestep dtThisLevel. Predictor Step*/

    for (grid1 = 0; grid1 < NumberOfGrids; grid1++) {
      CallProblemSpecificRoutines(MetaData, Grids[grid1], grid1, &norm, TopGridTimeStep, level,
                                  LevelCycleCount);

      /* Gravity: compute acceleration field for grid and particles. */
      if (SelfGravity) {
        if (level <= MaximumGravityRefinementLevel) {
          if (level > 0)
            Grids[grid1]->GridData->SolveForPotential(level);
          Grids[grid1]->GridData->ComputeAccelerations(level);
          Grids[grid1]->GridData->CopyPotentialToBaryonField();
        }
        // otherwise, use interpolated potential from coarser grid, which is
        // done in PrepareDensity.
      }  // end: if (SelfGravity)

      Grids[grid1]->GridData->ComputeAccelerationFieldExternal();

#ifdef TRANSFER
      /* Radiation Pressure: add to acceleration field */
      Grids[grid1]->GridData->AddRadiationPressureAcceleration();
#endif /* TRANSFER */

      /* Copy current fields (with their boundaries) to the old fields
	  in preparation for the new step. */

      Grids[grid1]->GridData->CopyBaryonFieldToOldBaryonField();

      if (UseHydro) {
        if (HydroMethod == HD_RK)
          Grids[grid1]->GridData->RungeKutta2_1stStep(SubgridFluxesEstimate[grid1],
                                                      NumberOfSubgrids[grid1], level, Exterior);
        else if (HydroMethod == MHD_RK) {
          Grids[grid1]->GridData->MHDRK2_1stStep(SubgridFluxesEstimate[grid1],
                                                 NumberOfSubgrids[grid1], level, Exterior);
        }
        //	if (ComovingCoordinates)
        //	  Grids[grid1]->GridData->ComovingExpansionTerms();
      }
      /* Do this here so that we can get the correct time interpolated boundary condition */
      Grids[grid1]->GridData->SetTimeNextTimestep();

    }  // end loop over grids

#ifdef FAST_SIB
    SetBoundaryConditions(Grids, NumberOfGrids, SiblingList, level, MetaData, Exterior,
                          LevelArray[level]);
#else
    SetBoundaryConditions(Grids, NumberOfGrids, level, MetaData, Exterior, LevelArray[level]);
#endif

    // Recompute potential and accelerations with time centered baryon Field
    // this also does the particles again at the moment so could be made more efficient.

    RK2SecondStepBaryonDeposit = 1;  // set this to (0/1) to (not use/use) this extra step  //#####
    //    printf("SECOND STEP\n");
    if (RK2SecondStepBaryonDeposit && SelfGravity && UseHydro) {
      When = 0.5;
#ifdef FAST_SIB
      PrepareDensityField(LevelArray, level, MetaData, When, SiblingGridListStorage);
#else
      PrepareDensityField(LevelArray, level, MetaData, When);
#endif  // end FAST_SIB

      for (grid1 = 0; grid1 < NumberOfGrids; grid1++) {
        /* Gravity: compute acceleration field for grid and particles. */
        if (RK2SecondStepBaryonDeposit && SelfGravity) {
          if (level <= MaximumGravityRefinementLevel) {
            if (level > 0)
              Grids[grid1]->GridData->SolveForPotential(level);
            Grids[grid1]->GridData->ComputeAccelerations(level);
          }
        }  // end: if (SelfGravity)

        Grids[grid1]->GridData->ComputeAccelerationFieldExternal();

      }  // End of loop over grids

#ifdef SAB
      //Ensure the consistency of the AccelerationField
      SetAccelerationBoundary(Grids, NumberOfGrids, SiblingList, level, MetaData, Exterior,
                              LevelArray[level], LevelCycleCount[level]);

#endif  //SAB.
    }

    for (grid1 = 0; grid1 < NumberOfGrids; grid1++) {
      if (UseHydro) {
        if (HydroMethod == HD_RK)
          Grids[grid1]->GridData->RungeKutta2_2ndStep(SubgridFluxesEstimate[grid1],
                                                      NumberOfSubgrids[grid1], level, Exterior);

        else if (HydroMethod == MHD_RK) {
          Grids[grid1]->GridData->MHDRK2_2ndStep(SubgridFluxesEstimate[grid1],
                                                 NumberOfSubgrids[grid1], level, Exterior);
          if (UseAmbipolarDiffusion)
            Grids[grid1]->GridData->AddAmbipolarDiffusion();

          if (UseResistivity)
            Grids[grid1]->GridData->AddResistivity();

        }  // ENDIF MHD_RK

        /* Add viscosity */

        if (UseViscosity)
          Grids[grid1]->GridData->AddViscosity();

        /* If using comoving co-ordinates, do the expansion terms now. */
        if (ComovingCoordinates)
          Grids[grid1]->GridData->ComovingExpansionTerms();

      }  // ENDIF UseHydro

      /* Solve the cooling and species rate equations. */

      Grids[grid1]->GridData->MultiSpeciesHandler();

      /* Update particle positions (if present). */

      UpdateParticlePositions(Grids[grid1]->GridData);

      /* Include 'star' particle creation and feedback. */

      Grids[grid1]->GridData->StarParticleHandler(Grids[grid1]->NextGridNextLevel, level,
                                                  dtLevelAbove, TopGridTimeStep);

      /* Compute and apply thermal conduction. */
      if (IsotropicConduction || AnisotropicConduction) {
        if (Grids[grid1]->GridData->ConductHeat() == FAIL) {
          enzo::print(stderr, "Error in grid->ConductHeat.\n");
          return FAIL;
        }
      }

      /* Gravity: clean up AccelerationField. */

#ifndef SAB
      if ((level != MaximumGravityRefinementLevel ||
           MaximumGravityRefinementLevel == MaximumRefinementLevel))
        Grids[grid1]->GridData->DeleteAccelerationField();

#endif  //!SAB
      Grids[grid1]->GridData->DeleteParticleAcceleration();

      if (UseFloor)
        Grids[grid1]->GridData->SetFloor();

    }  // end loop over grids

    /* Finalize (accretion, feedback, etc.) star particles */

    StarParticleFinalize(Grids, MetaData, NumberOfGrids, LevelArray, level, AllStars,
                         TotalStarParticleCountPrevious, OutputNow);

    InvokeSetBoundaryConditions(Grids, NumberOfGrids, SiblingList, level, MetaData, Exterior,
                                LevelArray[level]);

    if (UsePoissonDivergenceCleaning != 0) {
      bool local_cleaned = false;
      for (grid1 = 0; grid1 < NumberOfGrids; grid1++) {
        bool grid_cleaned = false;
        Grids[grid1]->GridData->PoissonSolver(level, &grid_cleaned);
        local_cleaned = local_cleaned || grid_cleaned;
      }
      Eint any_cleaned = local_cleaned ? 1 : 0;
      CommunicationAllSumValues(&any_cleaned, 1);
      if (any_cleaned > 0) {
        InvokeSetBoundaryConditions(Grids, NumberOfGrids, SiblingList, level, MetaData, Exterior,
                                    LevelArray[level]);
      }
    }

    OutputFromEvolveLevel(LevelArray, MetaData, level, Exterior, OutputNow
#ifdef TRANSFER
                          ,
                          ImplicitSolver
#endif
    );
    CallPython(LevelArray, MetaData, level, 0);

    /* For each grid, delete the GravitatingMassFieldParticles. */

    for (grid1 = 0; grid1 < NumberOfGrids; grid1++)
      Grids[grid1]->GridData->DeleteGravitatingMassFieldParticles();

    TIMER_STOP(level_name);

    /* ----------------------------------------- */
    /* Evolve the next level down (recursively). */

    MetaData->FirstTimestepAfterRestart = FALSE;

    //    LevelWallTime[level] += ReturnWallTime() - time1;
    if (LevelArray[level + 1] != NULL) {
      if (EvolveLevel_RK2(MetaData, LevelArray, level + 1, dtThisLevel[level], Exterior,
#ifdef TRANSFER
                          ImplicitSolver,
#endif
                          dt0, SiblingGridListStorage) == FAIL) {
        enzo::print(stderr, "Error in EvolveLevel_RK2 ({}).\n", level);
        ENZO_FAIL("");
      }
    }

    /* Update SubcycleNumber and the timestep counter for the
       streaming data if this is the bottom of the hierarchy -- Note
       that this not unique based on which level is the highest, it
       just keeps going */

    if (LevelArray[level + 1] == NULL) {
      MetaData->SubcycleNumber++;
      MetaData->MovieTimestepCounter++;
    }

    /* ------------------------------------------------------- */
    /* For each grid,
     (a) project the subgrid's solution into this grid (step #18)
     (b) correct for the difference between this grid's fluxes and the
         subgrid's fluxes. (step #19) */

    SUBlingList = new LevelHierarchyEntry *[NumberOfGrids];
#ifdef FAST_SIB
    CreateSUBlingList(MetaData, LevelArray, level, SiblingList, &SUBlingList);
#else
    CreateSUBlingList(MetaData, LevelArray, level, &SUBlingList);
#endif /* FAST_SIB */

    UpdateFromFinerGrids(level, Grids, NumberOfGrids, NumberOfSubgrids, SubgridFluxesEstimate,
                         SUBlingList, MetaData);

    DeleteSUBlingList(NumberOfGrids, SUBlingList);

    /* ------------------------------------------------------- */
    /* Add the saved fluxes (in the last subsubgrid entry) to the exterior
       fluxes for this subgrid .
       (Note: this must be done after CorrectForRefinedFluxes). */

    FinalizeFluxes(Grids, SubgridFluxesEstimate, NumberOfGrids, NumberOfSubgrids);

    /* Recompute radiation field, if requested. */

    RadiationFieldUpdate(LevelArray, level, MetaData);

    //dcc cut second potential cut: Duplicate?

    if (SelfGravity && WritePotential) {
      CopyGravPotential = TRUE;
      When = 0.5;

#ifdef FAST_SIB
      PrepareDensityField(LevelArray, level, MetaData, When, SiblingGridListStorage);
#else   // !FAST_SIB
      PrepareDensityField(LevelArray, level, MetaData, When);
#endif  // end FAST_SIB

      for (grid1 = 0; grid1 < NumberOfGrids; grid1++) {
        if (level <= MaximumGravityRefinementLevel) {
          // Compute the potential.

          if (level > 0)
            Grids[grid1]->GridData->SolveForPotential(level);
          Grids[grid1]->GridData->CopyPotentialToBaryonField();
        }
      }  //  end loop over grids
      CopyGravPotential = FALSE;

    }  // if WritePotential

    /* Rebuild the Grids on the next level down.
       Don't bother on the last cycle, as we'll rebuild this grid soon. */

    //    LevelWallTime[level] += ReturnWallTime() - time1;
    if (dtThisLevelSoFar[level] < dtLevelAbove)
      RebuildHierarchy(MetaData, LevelArray, level);

    /* Count up number of grids on this level. */

    Eint GridMemory, NumberOfCells, CellsTotal, Particles;
    Real AxialRatio, GridVolume;

    for (grid1 = 0; grid1 < NumberOfGrids; grid1++) {
      Grids[grid1]->GridData->CollectGridInformation(GridMemory, GridVolume, NumberOfCells,
                                                     AxialRatio, CellsTotal, Particles);
      LevelZoneCycleCount[level] += NumberOfCells;
      TIMER_ADD_CELLS(level, NumberOfCells);
      if (MyProcessorNumber == Grids[grid1]->GridData->ReturnProcessorNumber())
        LevelZoneCycleCountPerProc[level] += NumberOfCells;
    }
    TIMER_SET_NGRIDS(level, NumberOfGrids);

    cycle++;
    LevelCycleCount[level]++;

  }  // while (dtThisLevelSoFar < dtLevelAbove)

  if (debug)
    enzo::print("EvolveLevelRK2[{}]: NumberOfSubCycles = {} ({} total)\n", level, cycle,
                LevelCycleCount[level]);

  /* If possible & desired, report on memory usage. */

  ReportMemoryUsage("Memory usage report: Evolve Level");

  /* Clean up. */

  delete[] NumberOfSubgrids;
  delete[] Grids;
  delete[] SubgridFluxesEstimate;

  dtThisLevel[level] = dtThisLevelSoFar[level] = 0.0;

  /* Clean up the sibling list. */

  if ((StaticLevelZero == 1 && level != 0) || StaticLevelZero == 0) {
    for (Eint grid1 = 0; grid1 < NumberOfGrids; grid1++)
      delete[] SiblingList[grid1].GridList;
    delete[] SiblingList;
  }
  SiblingGridListStorage[level] = NULL;

  return SUCCESS;
}
