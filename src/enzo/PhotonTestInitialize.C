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

void WriteListOfFloats(FILE *fptr, Eint N, Real floats[]);
void WriteListOfFloats(FILE *fptr, Eint N, FLOAT floats[]);
void AddLevel(LevelHierarchyEntry *Array[], HierarchyEntry *Grid, Eint level);
RadiationSourceEntry *DeleteRadiationSource(RadiationSourceEntry *RS);
Eint ReadPhotonSources(FILE *fptr, FLOAT CurrentTime);
Eint RebuildHierarchy(TopGridData *MetaData, LevelHierarchyEntry *LevelArray[], Eint level);

static Real PhotonTestInitialFractionHII = 1.2e-5;
static Real PhotonTestInitialFractionHeII = 1.0e-14;
static Real PhotonTestInitialFractionHeIII = 1.0e-17;
static Real PhotonTestInitialFractionHM = 2.0e-9;
static Real PhotonTestInitialFractionH2I = 2.0e-20;
static Real PhotonTestInitialFractionH2II = 3.0e-14;

Eint PhotonTestInitialize(FILE *fptr, FILE *Outfptr, HierarchyEntry &TopGrid, TopGridData &MetaData,
                          bool Reinitialize) {
  const char *DensName = "Density";
  const char *TEName = "TotalEnergy";
  const char *GEName = "GasEnergy";
  const char *Vel1Name = "x-velocity";
  const char *Vel2Name = "y-velocity";
  const char *Vel3Name = "z-velocity";
  const char *ColourName = "colour";
  const char *ElectronName = "Electron_Density";
  const char *HIName = "HI_Density";
  const char *HIIName = "HII_Density";
  const char *HeIName = "HeI_Density";
  const char *HeIIName = "HeII_Density";
  const char *HeIIIName = "HeIII_Density";
  const char *HMName = "HM_Density";
  const char *H2IName = "H2I_Density";
  const char *H2IIName = "H2II_Density";
  const char *DIName = "DI_Density";
  const char *DIIName = "DII_Density";
  const char *HDIName = "HDI_Density";
  const char *kphHIName = "HI_kph";
  const char *gammaName = "PhotoGamma";
  const char *kphHeIName = "HeI_kph";
  const char *kphHeIIName = "HeII_kph";
  const char *kphHMName = "HM_kph";
  const char *kdissH2IIName = "H2II_kdiss";
  const char *kdissH2IName = "H2I_kdiss";
  const char *RadAccel1Name = "x-RadPressure";
  const char *RadAccel2Name = "y-RadPressure";
  const char *RadAccel3Name = "z-RadPressure";

  /* declarations */

  char line[MAX_LINE_LENGTH];
  char *dummy = new char[MAX_LINE_LENGTH];
  Eint dim, ret, level, sphere, i;
  Eint TotalRefinement;
  dummy[0] = 0;

  /* set default parameters */

  char *PhotonTestDensityFilename = NULL, *PhotonTestHIIFractionFilename = NULL,
       *PhotonTestHeIIFractionFilename = NULL, *PhotonTestHeIIIFractionFilename = NULL,
       *PhotonTestTemperatureFilename = NULL;
  Eint PhotonTestNumberOfSpheres = 1;
  Eint PhotonTestUseParticles = FALSE;
  Eint PhotonTestUseColour = FALSE;
  Real PhotonTestInitialTemperature = 1000;
  Eint PhotonTestSphereType[MAX_SPHERES], PhotonTestSphereConstantPressure[MAX_SPHERES],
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
  Eint PhotonTestSphereNumShells[MAX_SPHERES];
  FLOAT PhotonTestSpherePosition[MAX_SPHERES][MAX_DIMENSION];

  Real PhotonTestOmegaBaryonNow = 0.05;
  Eint PhotonTestRefineAtStart = 0;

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

  /* read input from file */
  while (fgets(line, MAX_LINE_LENGTH, fptr) != NULL) {
    ret = 0;
    /* read parameters */

    ret += enzo::read_param(line, "PhotonTestNumberOfSpheres", PhotonTestNumberOfSpheres);
    ret += enzo::read_param(line, "PhotonTestRefineAtStart", PhotonTestRefineAtStart);
    ret += enzo::read_param(line, "PhotonTestUseParticles", PhotonTestUseParticles);
    ret += enzo::read_param(line, "PhotonTestUseColour", PhotonTestUseColour);
    ret += enzo::read_param(line, "PhotonTestInitialTemperature", PhotonTestInitialTemperature);
    if (enzo::read_param_str(line, "PhotonTestDensityFilename", dummy, MAX_LINE_LENGTH) == 1) {
      ret++;
      PhotonTestDensityFilename = new char[MAX_LINE_LENGTH];
      strcpy(PhotonTestDensityFilename, dummy);
    }
    if (enzo::read_param_str(line, "PhotonTestHIIFractionFilename", dummy, MAX_LINE_LENGTH) == 1) {
      ret++;
      PhotonTestHIIFractionFilename = new char[MAX_LINE_LENGTH];
      strcpy(PhotonTestHIIFractionFilename, dummy);
    }
    if (enzo::read_param_str(line, "PhotonTestHeIIFractionFilename", dummy, MAX_LINE_LENGTH) == 1) {
      ret++;
      PhotonTestHeIIFractionFilename = new char[MAX_LINE_LENGTH];
      strcpy(PhotonTestHeIIFractionFilename, dummy);
    }
    if (enzo::read_param_str(line, "PhotonTestHeIIIFractionFilename", dummy, MAX_LINE_LENGTH) ==
        1) {
      ret++;
      PhotonTestHeIIIFractionFilename = new char[MAX_LINE_LENGTH];
      strcpy(PhotonTestHeIIIFractionFilename, dummy);
    }
    if (enzo::read_param_str(line, "PhotonTestTemperatureFilename", dummy, MAX_LINE_LENGTH) == 1) {
      ret++;
      PhotonTestTemperatureFilename = new char[MAX_LINE_LENGTH];
      strcpy(PhotonTestTemperatureFilename, dummy);
    }
    ret += enzo::read_param_array(line, "PhotonTestUniformVelocity", PhotonTestUniformVelocity, 3);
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
    ret += enzo::read_param(line, "PhotonTestOmegaBaryonNow", PhotonTestOmegaBaryonNow);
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

  /* define sources temporarily in case we want to refine by optical
     depth.  We read them in permanently in RadiativeTransferInitialize() */

  rewind(fptr);
  if (ProblemType == 50)
    if (ReadPhotonSources(fptr, MetaData.Time) == FAIL) {
      ENZO_FAIL("Error in ReadPhotonSources.\n");
    }

  PhotonTime = InitialTimeInCodeUnits;

  if (PhotonTestDensityFilename != NULL && ParallelRootGridIO == TRUE)
    ENZO_FAIL("PRGIO and external density files aren't supported yet.");

  /* set up grid */

  Eint RefineByOpticalDepth = FALSE;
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

  /* Convert minimum initial overdensity for refinement to mass
     (unless MinimumMass itself was actually set). */

  if (MinimumMassForRefinement[0] == FLOAT_UNDEFINED) {
    MinimumMassForRefinement[0] = MinimumOverDensityForRefinement[0];
    for (dim = 0; dim < MetaData.TopGridRank; dim++)
      MinimumMassForRefinement[0] *=
          (DomainRightEdge[dim] - DomainLeftEdge[dim]) / Real(MetaData.TopGridDims[dim]);
  }

  /* If requested, refine the grid to the desired level. */

  if (PhotonTestRefineAtStart &&
      ((ParallelRootGridIO == FALSE) || (ParallelRootGridIO == TRUE && Reinitialize))) {
    if (PhotonTestDensityFilename != NULL)
      ENZO_FAIL("External density field not supported with RefineAtStart yet.");

    /* Declare, initialize and fill out the LevelArray. */

    LevelHierarchyEntry *LevelArray[MAX_DEPTH_OF_HIERARCHY];
    for (level = 0; level < MAX_DEPTH_OF_HIERARCHY; level++)
      LevelArray[level] = NULL;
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
      Eint level2;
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

      for (level = MaximumRefinementLevel; level > 0; level--) {
        LevelHierarchyEntry *Temp = LevelArray[level];
        while (Temp != NULL) {
          if (Temp->GridData->ProjectSolutionToParentGrid(
                  *Temp->GridHierarchyEntry->ParentGrid->GridData) == FAIL) {
            ENZO_FAIL("Error in grid->ProjectSolutionToParentGrid.\n");
          }
          Temp = Temp->NextGridThisLevel;
        }
      }

    } /* ENDIF RefineByOpticalDepth */

  }  // end: if (PhotonTestRefineAtStart)

  /* Delete the temporary sources */

  RadiationSourceEntry *RS = GlobalRadiationSources->NextSource;
  while (RS != NULL)
    RS = DeleteRadiationSource(RS);

  /* set up field names and units */

  if (!Reinitialize) {
    Eint count = 0;
    DataLabel[count++] = (char *)DensName;
    DataLabel[count++] = (char *)TEName;
    if (DualEnergyFormalism)
      DataLabel[count++] = (char *)GEName;
    DataLabel[count++] = (char *)Vel1Name;
    if (MetaData.TopGridRank > 1)
      DataLabel[count++] = (char *)Vel2Name;
    if (MetaData.TopGridRank > 2)
      DataLabel[count++] = (char *)Vel3Name;
    if (MultiSpecies) {
      DataLabel[count++] = (char *)ElectronName;
      DataLabel[count++] = (char *)HIName;
      DataLabel[count++] = (char *)HIIName;
      DataLabel[count++] = (char *)HeIName;
      DataLabel[count++] = (char *)HeIIName;
      DataLabel[count++] = (char *)HeIIIName;
      if (MultiSpecies > 1) {
        DataLabel[count++] = (char *)HMName;
        DataLabel[count++] = (char *)H2IName;
        DataLabel[count++] = (char *)H2IIName;
      }
      if (MultiSpecies > 2) {
        DataLabel[count++] = (char *)DIName;
        DataLabel[count++] = (char *)DIIName;
        DataLabel[count++] = (char *)HDIName;
      }
    }  // if Multispecies
    if (PhotonTestUseColour)
      DataLabel[count++] = (char *)ColourName;

    if (RadiativeTransfer)
      if (MultiSpecies) {
        DataLabel[count++] = (char *)kphHIName;
        DataLabel[count++] = (char *)gammaName;
        if (RadiativeTransferHydrogenOnly == FALSE) {
          DataLabel[count++] = (char *)kphHeIName;
          DataLabel[count++] = (char *)kphHeIIName;
        }
        if (MultiSpecies > 1) {
          DataLabel[count++] = (char *)kdissH2IName;
          DataLabel[count++] = (char *)kdissH2IIName;
          DataLabel[count++] = (char *)kphHMName;
        }
      }  // if RadiativeTransfer

    if (RadiationPressure && RadiativeTransfer) {
      DataLabel[count++] = (char *)RadAccel1Name;
      DataLabel[count++] = (char *)RadAccel2Name;
      DataLabel[count++] = (char *)RadAccel3Name;
    }

    for (i = 0; i < count; i++)
      DataUnits[i] = NULL;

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
