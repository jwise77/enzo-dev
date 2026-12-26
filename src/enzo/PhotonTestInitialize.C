/***********************************************************************
/
/  INITIALIZE PHOTON TEST
/
/  written by: Tom Abel
/  date:       Oct 2003-
/  modified1:
/
/  PURPOSE:
/    Set up a number of points sources. Modeled after GB's CollapseTest
/
/  RETURNS: SUCCESS or FAIL
/
************************************************************************/

// This routine intializes a new simulation based on the parameter file.
//
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "EnzoParamIO.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "RadiationSource.h"
#include "Hierarchy.h"
#include "LevelHierarchy.h"
#include "TopGridData.h"
#include "CosmologyParameters.h"
#include "EnzoProblemInitHelpers.h"

void WriteListOfFloats(FILE *fptr, int N, Real floats[]);
void WriteListOfFloats(FILE *fptr, int N, FLOAT floats[]);
void AddLevel(LevelHierarchyEntry *Array[], HierarchyEntry *Grid, int level);
RadiationSourceEntry *DeleteRadiationSource(RadiationSourceEntry *RS);
int ReadPhotonSources(FILE *fptr, FLOAT CurrentTime);
int RebuildHierarchy(TopGridData *MetaData, LevelHierarchyEntry *LevelArray[], int level);

static Real PhotonTestInitialFractionHII = 1.2e-5;
static Real PhotonTestInitialFractionHeII = 1.0e-14;
static Real PhotonTestInitialFractionHeIII = 1.0e-17;
static Real PhotonTestInitialFractionHM = 2.0e-9;
static Real PhotonTestInitialFractionH2I = 2.0e-20;
static Real PhotonTestInitialFractionH2II = 3.0e-14;

// Purpose:
//   Initialize radiative-transfer point-source test problems (ProblemType 50,
//   including second-pass ParallelRootGridIO re-initialization), modeled
//   after CollapseTest. Supports multiple embedded spheres, optional
//   external density/ionization/temperature files, and optional start-time
//   AMR refinement including optical-depth flagging.
//
// Physics, Orchestration & Invariants:
//   - File-static PhotonTestInitialFraction* defaults are updated during
//     parameter parsing; per-sphere arrays (size MAX_SPHERES) default to
//     box-centered unit spheres.
//   - For ProblemType == 50, ReadPhotonSources loads GlobalRadiationSources
//     temporarily so optical-depth refinement (CellFlaggingMethod == 9) can
//     evaluate optical depth; temporary sources are deleted before return
//     because RadiativeTransferInitialize reads them permanently later.
//   - External density files (PhotonTestDensityFilename != NULL) are
//     disallowed with both ParallelRootGridIO and PhotonTestRefineAtStart.
//   - When Reinitialize == true (second pass after CommunicationPartitionGrid),
//     TotalRefinement = -1 populates partitioned local grids without
//     re-registering the global field schema or rewriting Outfptr.
//   - Optical-depth refinement resumes from (level - 1) and calls
//     ProjectHierarchyToParents to restore parent-child consistency.
//
// Algorithm Steps:
//   Step 1: Allocate scratch buffer, initialize sphere/velocity defaults,
//           and rewind the parameter stream.
//   Step 2: Parse PhotonTest* parameters and PhotonTimeStep from fptr.
//   Step 3: Temporarily load radiation sources (ProblemType == 50), check
//           external-density restrictions, and initialize root-level grids.
//   Step 4: Set default MinimumMassForRefinement and run optional standard
//           and optical-depth AMR refinement with parent projection.
//   Step 5: Delete temporary sources; on first pass register field schema
//           and write parameters to Outfptr, then free filename buffers.
//
// MPI / OpenMP / GPU & Preconditions:
//   Host-only collective routine called on all MPI ranks. Every rank reads
//   fptr; unrecognized-parameter warnings and Outfptr writes execute only
//   on ROOT_PROCESSOR. All heap filename buffers are freed before exit.
int PhotonTestInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid, TopGridData &MetaData,
                         bool Reinitialize) {
  /* declarations */

  char line[MAX_LINE_LENGTH];
  char *dummy = new char[MAX_LINE_LENGTH];
  int dim, ret, level, sphere, i;
  int TotalRefinement;
  dummy[0] = 0;

  // Step 1: Initialize sphere and uniform-velocity default parameters.

  char *PhotonTestDensityFilename = NULL, *PhotonTestHIIFractionFilename = NULL,
       *PhotonTestHeIIFractionFilename = NULL, *PhotonTestHeIIIFractionFilename = NULL,
       *PhotonTestTemperatureFilename = NULL;
  int PhotonTestNumberOfSpheres = 1;
  int PhotonTestUseParticles = FALSE;
  int PhotonTestUseColour = FALSE;
  Real PhotonTestInitialTemperature = 1000;
  int PhotonTestSphereType[MAX_SPHERES], PhotonTestSphereConstantPressure[MAX_SPHERES],
      PhotonTestSphereSmoothSurface[MAX_SPHERES];
  Real PhotonTestSphereDensity[MAX_SPHERES], PhotonTestSphereTemperature[MAX_SPHERES],
      PhotonTestSphereVelocity[MAX_SPHERES][MAX_DIMENSION],
      PhotonTestUniformVelocity[MAX_DIMENSION], PhotonTestFracKeplerianRot[MAX_SPHERES],
      PhotonTestSphereTurbulence[MAX_SPHERES], PhotonTestSphereCutOff[MAX_SPHERES],
      PhotonTestSphereAng1[MAX_SPHERES], PhotonTestSphereAng2[MAX_SPHERES],
      PhotonTestSphereSmoothRadius[MAX_SPHERES], PhotonTestSphereRadius[MAX_SPHERES],
      PhotonTestSphereCoreRadius[MAX_SPHERES], PhotonTestSphereHIIFraction[MAX_SPHERES],
      PhotonTestSphereHeIIFraction[MAX_SPHERES], PhotonTestSphereHeIIIFraction[MAX_SPHERES],
      PhotonTestSphereH2IFraction[MAX_SPHERES];
  int PhotonTestSphereNumShells[MAX_SPHERES];
  FLOAT PhotonTestSpherePosition[MAX_SPHERES][MAX_DIMENSION];

  int PhotonTestRefineAtStart = 0;

  rewind(fptr);

  // Set default values
  if (debug) {
    if (Reinitialize) {
      enzo::print(stderr, "PhotonTestInitialize: Reinitializing after root grid split.\n");
    } else {
      enzo::print(stderr, "PhotonTestInitialize: Set up test problem.\n");
    }
  }

  for (sphere = 0; sphere < MAX_SPHERES; sphere++) {
    PhotonTestSphereRadius[sphere] = 0.5;
    PhotonTestSphereCoreRadius[sphere] = 0.1;
    PhotonTestSphereDensity[sphere] = 1.0;
    PhotonTestSphereTemperature[sphere] = 1.0;
    PhotonTestFracKeplerianRot[sphere] = 0.0;
    PhotonTestSphereTurbulence[sphere] = 0.0;
    PhotonTestSphereCutOff[sphere] = 6.5;
    PhotonTestSphereAng1[sphere] = 0;
    PhotonTestSphereAng2[sphere] = 0;
    PhotonTestSphereNumShells[sphere] = 1;
    PhotonTestSphereSmoothRadius[sphere] = 1.2;
    PhotonTestSphereHIIFraction[sphere] = PhotonTestInitialFractionHII;
    PhotonTestSphereHeIIFraction[sphere] = PhotonTestInitialFractionHeII;
    PhotonTestSphereHeIIIFraction[sphere] = PhotonTestInitialFractionHeIII;
    PhotonTestSphereH2IFraction[sphere] = PhotonTestInitialFractionH2I;

    for (dim = 0; dim < MAX_DIMENSION; dim++) {
      PhotonTestSpherePosition[sphere][dim] = 0.5 * (DomainLeftEdge[dim] + DomainRightEdge[dim]);
      PhotonTestSphereVelocity[sphere][dim] = 0;
    }
    PhotonTestSphereType[sphere] = 0;
    PhotonTestSphereConstantPressure[sphere] = FALSE;
    PhotonTestSphereSmoothSurface[sphere] = FALSE;
  }
  for (dim = 0; dim < MAX_DIMENSION; dim++)
    PhotonTestUniformVelocity[dim] = 0;

  // Step 2: Parse PhotonTest* parameters and PhotonTimeStep from fptr.
  while (fgets(line, MAX_LINE_LENGTH, fptr) != NULL) {
    ret = 0;
    /* read parameters */

    ret += enzo::read_param(line, "PhotonTestNumberOfSpheres", PhotonTestNumberOfSpheres);
    ret += enzo::read_param(line, "PhotonTestRefineAtStart", PhotonTestRefineAtStart);
    ret += enzo::read_param(line, "PhotonTestUseParticles", PhotonTestUseParticles);
    ret += enzo::read_param(line, "PhotonTestUseColour", PhotonTestUseColour);
    ret += enzo::read_param(line, "PhotonTestInitialTemperature", PhotonTestInitialTemperature);
    // Optional external 3D field files (density file is incompatible with
    // ParallelRootGridIO and PhotonTestRefineAtStart).
    if (enzo::read_param_str(line, "PhotonTestDensityFilename", dummy, MAX_LINE_LENGTH) == 1) {
      ret++;
      PhotonTestDensityFilename = new char[MAX_LINE_LENGTH];
      enzo::copy_str(PhotonTestDensityFilename, MAX_LINE_LENGTH, dummy);
    }
    if (enzo::read_param_str(line, "PhotonTestHIIFractionFilename", dummy, MAX_LINE_LENGTH) == 1) {
      ret++;
      PhotonTestHIIFractionFilename = new char[MAX_LINE_LENGTH];
      enzo::copy_str(PhotonTestHIIFractionFilename, MAX_LINE_LENGTH, dummy);
    }
    if (enzo::read_param_str(line, "PhotonTestHeIIFractionFilename", dummy, MAX_LINE_LENGTH) == 1) {
      ret++;
      PhotonTestHeIIFractionFilename = new char[MAX_LINE_LENGTH];
      enzo::copy_str(PhotonTestHeIIFractionFilename, MAX_LINE_LENGTH, dummy);
    }
    if (enzo::read_param_str(line, "PhotonTestHeIIIFractionFilename", dummy, MAX_LINE_LENGTH) ==
        1) {
      ret++;
      PhotonTestHeIIIFractionFilename = new char[MAX_LINE_LENGTH];
      enzo::copy_str(PhotonTestHeIIIFractionFilename, MAX_LINE_LENGTH, dummy);
    }
    if (enzo::read_param_str(line, "PhotonTestTemperatureFilename", dummy, MAX_LINE_LENGTH) == 1) {
      ret++;
      PhotonTestTemperatureFilename = new char[MAX_LINE_LENGTH];
      enzo::copy_str(PhotonTestTemperatureFilename, MAX_LINE_LENGTH, dummy);
    }
    ret += enzo::read_param_array(line, "PhotonTestUniformVelocity", PhotonTestUniformVelocity, 3);
    // Per-sphere geometry, thermodynamics, orientation, and shell counts.
    ret += enzo::read_param_indexed(line, "PhotonTestSphereType", PhotonTestSphereType);
    ret += enzo::read_param_indexed(line, "PhotonTestSphereConstantPressure",
                                    PhotonTestSphereConstantPressure);
    ret += enzo::read_param_indexed(line, "PhotonTestSphereSmoothSurface",
                                    PhotonTestSphereSmoothSurface);
    ret += enzo::read_param_indexed(line, "PhotonTestSphereSmoothRadius",
                                    PhotonTestSphereSmoothRadius);
    ret += enzo::read_param_indexed(line, "PhotonTestSphereRadius", PhotonTestSphereRadius);
    ret += enzo::read_param_indexed(line, "PhotonTestSphereCoreRadius", PhotonTestSphereCoreRadius);
    ret += enzo::read_param_indexed(line, "PhotonTestSphereDensity", PhotonTestSphereDensity);
    ret +=
        enzo::read_param_indexed(line, "PhotonTestSphereTemperature", PhotonTestSphereTemperature);
    ret +=
        enzo::read_param_indexed_array(line, "PhotonTestSpherePosition", PhotonTestSpherePosition);
    ret +=
        enzo::read_param_indexed_array(line, "PhotonTestSphereVelocity", PhotonTestSphereVelocity);
    ret += enzo::read_param_indexed(line, "PhotonTestFracKeplerianRot", PhotonTestFracKeplerianRot);
    ret += enzo::read_param_indexed(line, "PhotonTestSphereTurbulence", PhotonTestSphereTurbulence);
    ret += enzo::read_param_indexed(line, "PhotonTestSphereCutOff", PhotonTestSphereCutOff);
    ret += enzo::read_param_indexed(line, "PhotonTestSphereAng1", PhotonTestSphereAng1);
    ret += enzo::read_param_indexed(line, "PhotonTestSphereAng2", PhotonTestSphereAng2);
    ret += enzo::read_param_indexed(line, "PhotonTestSphereNumShells", PhotonTestSphereNumShells);
    // Per-sphere primordial species, RT timestep, and ambient defaults.
    // PhotonTestRefineAtStart is parsed again here for legacy order.
    ret +=
        enzo::read_param_indexed(line, "PhotonTestSphereHIIFraction", PhotonTestSphereHIIFraction);
    ret += enzo::read_param_indexed(line, "PhotonTestSphereHeIIFraction",
                                    PhotonTestSphereHeIIFraction);
    ret += enzo::read_param_indexed(line, "PhotonTestSphereHeIIIFraction",
                                    PhotonTestSphereHeIIIFraction);
    ret +=
        enzo::read_param_indexed(line, "PhotonTestSphereH2IFraction", PhotonTestSphereH2IFraction);

    ret += enzo::read_param(line, "PhotonTestRefineAtStart", PhotonTestRefineAtStart);
    ret += enzo::read_param(line, "PhotonTimeStep", dtPhoton);
    ret += enzo::read_param(line, "PhotonTestInitialFractionHII", PhotonTestInitialFractionHII);
    ret += enzo::read_param(line, "PhotonTestInitialFractionHeII", PhotonTestInitialFractionHeII);
    ret += enzo::read_param(line, "PhotonTestInitialFractionHeIII", PhotonTestInitialFractionHeIII);
    ret += enzo::read_param(line, "PhotonTestInitialFractionHM", PhotonTestInitialFractionHM);
    ret += enzo::read_param(line, "PhotonTestInitialFractionH2I", PhotonTestInitialFractionH2I);
    ret += enzo::read_param(line, "PhotonTestInitialFractionH2II", PhotonTestInitialFractionH2II);

    /* if the line is suspicious, issue a warning */

    if (ret == 0 && strstr(line, "=") &&
        (strstr(line, "PhotonTest") && (strstr(line, "Source") == NULL) && line[0] != '#'))
      if (MyProcessorNumber == ROOT_PROCESSOR)
        enzo::print(stderr, "warning0: {}, the following parameter line was not interpreted:\n{}\n",
                    ret, line);

  }  // end input from parameter file

  // Step 3: Temporarily load radiation sources (ProblemType == 50) for
  // optical-depth refinement; RadiativeTransferInitialize reloads them later.

  rewind(fptr);
  if (ProblemType == 50)
    if (ReadPhotonSources(fptr, MetaData.Time) == FAIL) {
      ENZO_FAIL("Error in ReadPhotonSources.\n");
    }

  PhotonTime = InitialTimeInCodeUnits;

  if (PhotonTestDensityFilename != NULL && ParallelRootGridIO == TRUE)
    ENZO_FAIL("PRGIO and external density files aren't supported yet.");

  /* set up grid */

  int RefineByOpticalDepth = FALSE;
  TotalRefinement = (ParallelRootGridIO == TRUE && Reinitialize) ? -1 : 1;

  HierarchyEntry *CurrentGrid = &TopGrid;

  while (CurrentGrid) {
    CurrentGrid->GridData->PhotonTestInitializeGrid(
        PhotonTestNumberOfSpheres, PhotonTestSphereRadius, PhotonTestSphereCoreRadius,
        PhotonTestSphereDensity, PhotonTestSphereTemperature, PhotonTestSpherePosition,
        PhotonTestSphereVelocity, PhotonTestFracKeplerianRot, PhotonTestSphereTurbulence,
        PhotonTestSphereCutOff, PhotonTestSphereAng1, PhotonTestSphereAng2,
        PhotonTestSphereNumShells, PhotonTestSphereType, PhotonTestSphereConstantPressure,
        PhotonTestSphereSmoothSurface, PhotonTestSphereSmoothRadius, PhotonTestSphereHIIFraction,
        PhotonTestSphereHeIIFraction, PhotonTestSphereHeIIIFraction, PhotonTestSphereH2IFraction,
        PhotonTestUseParticles, PhotonTestUniformVelocity, PhotonTestUseColour,
        PhotonTestInitialTemperature, 0, PhotonTestInitialFractionHII,
        PhotonTestInitialFractionHeII, PhotonTestInitialFractionHeIII, PhotonTestInitialFractionHM,
        PhotonTestInitialFractionH2I, PhotonTestInitialFractionH2II, RefineByOpticalDepth,
        TotalRefinement, PhotonTestDensityFilename, PhotonTestHIIFractionFilename,
        PhotonTestHeIIFractionFilename, PhotonTestHeIIIFractionFilename,
        PhotonTestTemperatureFilename);

    CurrentGrid = CurrentGrid->NextGridThisLevel;

  }  // ENDWHILE

  // Step 4: Set default MinimumMassForRefinement (unless MinimumMass was set)
  // and run optional start-time AMR and optical-depth refinement below.

  enzo::init::SetDefaultMinMassForRefinement(MetaData);

  /* If requested, refine the grid to the desired level. */

  if (PhotonTestRefineAtStart &&
      ((ParallelRootGridIO == FALSE) || (ParallelRootGridIO == TRUE && Reinitialize))) {
    if (PhotonTestDensityFilename != NULL)
      ENZO_FAIL("External density field not supported with RefineAtStart yet.");

    /* Declare, initialize and fill out the LevelArray. */

    LevelHierarchyEntry *LevelArray[MAX_DEPTH_OF_HIERARCHY];
    enzo::init::ClearLevelArray(LevelArray);
    AddLevel(LevelArray, &TopGrid, 0);

    /* Add levels to the maximum depth or until no new levels are created,
       and re-initialize the level after it is created. */

    for (level = 0; level < MaximumRefinementLevel; level++) {
      if (RebuildHierarchy(&MetaData, LevelArray, level) == FAIL) {
        ENZO_FAIL("Error in RebuildHierarchy.\n");
      }
      if (LevelArray[level + 1] == NULL)
        break;
      LevelHierarchyEntry *Temp = LevelArray[level + 1];

      if (Reinitialize)
        TotalRefinement = -1;
      else
        TotalRefinement = enzo::nint(enzo::pow(RefineBy, level + 1));

      while (Temp != NULL) {
        if (Temp->GridData->PhotonTestInitializeGrid(
                PhotonTestNumberOfSpheres, PhotonTestSphereRadius, PhotonTestSphereCoreRadius,
                PhotonTestSphereDensity, PhotonTestSphereTemperature, PhotonTestSpherePosition,
                PhotonTestSphereVelocity, PhotonTestFracKeplerianRot, PhotonTestSphereTurbulence,
                PhotonTestSphereCutOff, PhotonTestSphereAng1, PhotonTestSphereAng2,
                PhotonTestSphereNumShells, PhotonTestSphereType, PhotonTestSphereConstantPressure,
                PhotonTestSphereSmoothSurface, PhotonTestSphereSmoothRadius,
                PhotonTestSphereHIIFraction, PhotonTestSphereHeIIFraction,
                PhotonTestSphereHeIIIFraction, PhotonTestSphereH2IFraction, PhotonTestUseParticles,
                PhotonTestUniformVelocity, PhotonTestUseColour, PhotonTestInitialTemperature,
                level + 1, PhotonTestInitialFractionHII, PhotonTestInitialFractionHeII,
                PhotonTestInitialFractionHeIII, PhotonTestInitialFractionHM,
                PhotonTestInitialFractionH2I, PhotonTestInitialFractionH2II, RefineByOpticalDepth,
                TotalRefinement, NULL, NULL, NULL, NULL, NULL) == FAIL) {
          ENZO_FAIL("Error in PhotonTestInitializeGrid.\n");
        }
        Temp = Temp->NextGridThisLevel;
      }
    }  // end: loop over levels

    /* After we refine on criteria other than optical depth, refine
       again with a radiation field starting at the maximum level
       reached before */

    for (i = 0; i < MAX_FLAGGING_METHODS; i++)
      if (CellFlaggingMethod[i] == 9) {
        RefineByOpticalDepth = TRUE;
        break;
      }

    if (RefineByOpticalDepth) {
      int level2;
      for (level2 = level - 1; level2 < MaximumRefinementLevel; level2++) {
        if (RebuildHierarchy(&MetaData, LevelArray, level2) == FAIL) {
          ENZO_FAIL("Error in RebuildHierarchy.\n");
        }

        if (LevelArray[level2 + 1] == NULL)
          break;
        LevelHierarchyEntry *Temp = LevelArray[level2 + 1];

        if (Reinitialize)
          TotalRefinement = -1;
        else
          TotalRefinement = enzo::nint(enzo::pow(RefineBy, level2 + 1));

        while (Temp != NULL) {
          if (Temp->GridData->PhotonTestInitializeGrid(
                  PhotonTestNumberOfSpheres, PhotonTestSphereRadius, PhotonTestSphereCoreRadius,
                  PhotonTestSphereDensity, PhotonTestSphereTemperature, PhotonTestSpherePosition,
                  PhotonTestSphereVelocity, PhotonTestFracKeplerianRot, PhotonTestSphereTurbulence,
                  PhotonTestSphereCutOff, PhotonTestSphereAng1, PhotonTestSphereAng2,
                  PhotonTestSphereNumShells, PhotonTestSphereType, PhotonTestSphereConstantPressure,
                  PhotonTestSphereSmoothSurface, PhotonTestSphereSmoothRadius,
                  PhotonTestSphereHIIFraction, PhotonTestSphereHeIIFraction,
                  PhotonTestSphereHeIIIFraction, PhotonTestSphereH2IFraction,
                  PhotonTestUseParticles, PhotonTestUniformVelocity, PhotonTestUseColour,
                  PhotonTestInitialTemperature, level2 + 1, PhotonTestInitialFractionHII,
                  PhotonTestInitialFractionHeII, PhotonTestInitialFractionHeIII,
                  PhotonTestInitialFractionHM, PhotonTestInitialFractionH2I,
                  PhotonTestInitialFractionH2II, RefineByOpticalDepth, TotalRefinement, NULL, NULL,
                  NULL, NULL, NULL) == FAIL) {
            ENZO_FAIL("Error in PhotonTestInitializeGrid.\n");
          }
          Temp = Temp->NextGridThisLevel;
        }
      }  // end: loop over levels

      /* Loop back from the bottom, restoring the consistency among levels. */

      if (enzo::init::ProjectHierarchyToParents(LevelArray, MaximumRefinementLevel) == FAIL) {
        ENZO_FAIL("Error in grid->ProjectSolutionToParentGrid.\n");
      }

    } /* ENDIF RefineByOpticalDepth */

  }  // end: if (PhotonTestRefineAtStart)

  // Step 5: Delete temporary sources; on first pass register the global
  // field schema, echo parameters to Outfptr, and free filename buffers.

  RadiationSourceEntry *RS = GlobalRadiationSources->NextSource;
  while (RS != NULL)
    RS = DeleteRadiationSource(RS);

  /* set up field names and units */

  if (!Reinitialize) {
    enzo::init::RegisterGlobalFieldSchema(
        enzo::init::BuildPhotonTestFieldSchema(MetaData.TopGridRank, PhotonTestUseColour != 0,
                                               "colour"),
        false);

    /* Write parameters to parameter output file */

    if (MyProcessorNumber == ROOT_PROCESSOR) {
      enzo::print(Outfptr, "PhotonTestNumberOfSpheres    = {}\n", PhotonTestNumberOfSpheres);
      enzo::print(Outfptr, "PhotonTestRefineAtStart      = {}\n", PhotonTestRefineAtStart);
      enzo::print(Outfptr, "PhotonTestUseParticles       = {}\n", PhotonTestUseParticles);
      enzo::print(Outfptr, "PhotonTestUseColour          = {}\n", PhotonTestUseColour);
      enzo::print(Outfptr, "PhotonTestInitialTemperature = {:f}\n", PhotonTestInitialTemperature);
      enzo::print(Outfptr, "PhotonTestUniformVelocity    = {:f} {:f} {:f}\n",
                  PhotonTestUniformVelocity[0], PhotonTestUniformVelocity[1],
                  PhotonTestUniformVelocity[2]);
      // Echo per-sphere settings at full precision for geometry and chemistry.
      for (sphere = 0; sphere < PhotonTestNumberOfSpheres; sphere++) {
        enzo::print(Outfptr, "PhotonTestSphereType[{}] = {}\n", sphere,
                    PhotonTestSphereType[sphere]);
        enzo::print(Outfptr, "PhotonTestSphereConstantPressure[{}] = {}\n", sphere,
                    PhotonTestSphereConstantPressure[sphere]);
        enzo::print(Outfptr, "PhotonTestSphereSmoothSurface[{}] = {}\n", sphere,
                    PhotonTestSphereSmoothSurface[sphere]);
        enzo::print(Outfptr, "PhotonTestSphereSmoothRadius[{}] = {}\n", sphere,
                    enzo::full_prec(PhotonTestSphereSmoothRadius[sphere]));
        enzo::print(Outfptr, "PhotonTestSphereRadius[{}] = {}\n", sphere,
                    enzo::full_prec(PhotonTestSphereRadius[sphere]));
        enzo::print(Outfptr, "PhotonTestSphereCoreRadius[{}] = {}\n", sphere,
                    enzo::full_prec(PhotonTestSphereCoreRadius[sphere]));
        enzo::print(Outfptr, "PhotonTestSphereDensity[{}] = {:f}\n", sphere,
                    PhotonTestSphereDensity[sphere]);
        enzo::print(Outfptr, "PhotonTestSphereTemperature[{}] = {:f}\n", sphere,
                    PhotonTestSphereTemperature[sphere]);
        enzo::print(Outfptr, "PhotonTestSpherePosition[{}] = ", sphere);
        WriteListOfFloats(Outfptr, MetaData.TopGridRank, PhotonTestSpherePosition[sphere]);
        enzo::print(Outfptr, "PhotonTestSphereVelocity[{}] = ", sphere);
        WriteListOfFloats(Outfptr, MetaData.TopGridRank, PhotonTestSphereVelocity[sphere]);
        // Sphere species fractions, rotation, turbulence, and shell count.
        enzo::print(Outfptr, "PhotonTestSphereHIIFraction[{}] = {}\n", sphere,
                    enzo::full_prec(PhotonTestSphereHIIFraction[sphere]));
        enzo::print(Outfptr, "PhotonTestSphereHeIIFraction[{}] = {}\n", sphere,
                    enzo::full_prec(PhotonTestSphereHeIIFraction[sphere]));
        enzo::print(Outfptr, "PhotonTestSphereHeIIIFraction[{}] = {}\n", sphere,
                    enzo::full_prec(PhotonTestSphereHeIIIFraction[sphere]));
        enzo::print(Outfptr, "PhotonTestSphereH2IFraction[{}] = {}\n", sphere,
                    enzo::full_prec(PhotonTestSphereH2IFraction[sphere]));
        enzo::print(Outfptr, "PhotonTestFracKeplerianRot[{}] = {}\n", sphere,
                    enzo::full_prec(PhotonTestFracKeplerianRot[sphere]));
        enzo::print(Outfptr, "PhotonTestSphereTurbulence[{}] = {}\n", sphere,
                    enzo::full_prec(PhotonTestSphereTurbulence[sphere]));
        enzo::print(Outfptr, "PhotonTestSphereCutOff[{}] = {}\n", sphere,
                    enzo::full_prec(PhotonTestSphereCutOff[sphere]));
        enzo::print(Outfptr, "PhotonTestSphereAng1[{}] = {}\n", sphere,
                    enzo::full_prec(PhotonTestSphereAng1[sphere]));
        enzo::print(Outfptr, "PhotonTestSphereAng2[{}] = {}\n", sphere,
                    enzo::full_prec(PhotonTestSphereAng2[sphere]));
        enzo::print(Outfptr, "PhotonTestSphereNumShells[{}] = {}\n\n", sphere,
                    PhotonTestSphereNumShells[sphere]);
      }
    }
  }  // ENDIF !Reinitialize

  delete[] PhotonTestDensityFilename;
  delete[] PhotonTestHIIFractionFilename;
  delete[] PhotonTestHeIIFractionFilename;
  delete[] PhotonTestHeIIIFractionFilename;
  delete[] PhotonTestTemperatureFilename;
  delete[] dummy;

  return SUCCESS;
}
