/***********************************************************************
/
/  INITIALIZE THE RADIATIVE TRANSFER MODULE
/
/  written by: John Wise
/  date:       March, 2009
/  modified1:
/
/ PURPOSE: This routine initializes everything that is needed by the
/          ray tracer that is not included in the normal routines.
/
************************************************************************/
#include "preincludes.h"

#include <stdlib.h>
#include <stdio.h>
#include <math.h>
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
#include "Hierarchy.h"
#include "TopGridData.h"
#include "LevelHierarchy.h"
#include "RadiativeTransferHealpixRoutines64.h"
#include "ImplicitProblemABC.h"
#include "gFLDProblem.h"
#include "gFLDSplit.h"
#include "FSProb.h"
// #include "MFProb.h"
// #include "MFSplit.h"
#include "NullProblem.h"
#include "EnzoTableBroadcast.h"

int RadiativeTransferReadParameters(FILE *fptr);
int ReadPhotonSources(FILE *fptr, FLOAT CurrentTime);
int DetermineParallelism(HierarchyEntry *TopGrid, TopGridData &MetaData);
int InitializeRadiativeTransferSpectrumTable(FLOAT Time);

int RadiativeTransferInitialize(char *ParameterFile, HierarchyEntry &TopGrid, TopGridData &MetaData,
                                ExternalBoundary &Exterior, ImplicitProblemABC *&ImplicitSolver,
                                LevelHierarchyEntry *LevelArray[]) {
  const char *kphHIName = "HI_kph";
  const char *gammaName = "PhotoGamma";
  const char *kphHeIName = "HeI_kph";
  const char *kphHeIIName = "HeII_kph";
  const char *kdissH2IName = "H2I_kdiss";
  const char *kphHMName = "HM_kph";
  const char *kdissH2IIName = "H2II_kdiss";
  const char *RadAccel1Name = "RadAccel1";
  const char *RadAccel2Name = "RadAccel2";
  const char *RadAccel3Name = "RadAccel3";
  const char *MetalName = "Metal_Density";
  const char *MetalIaName = "MetalSNIa_Density";
  const char *ColourName = "SN_Colour";
  const char *RaySegName = "Ray_Segments";
  const char *Rad0Name = "Radiation0";
  const char *Rad1Name = "Radiation1";
  const char *Rad2Name = "Radiation2";
  const char *Rad3Name = "Radiation3";

  int i, j, k, level;
  FILE *fptr;
  LevelHierarchyEntry *Temp;
  int NumberOfObsoleteFields;
  int ObsoleteFields[MAX_NUMBER_OF_BARYON_FIELDS];

  if (RadiativeTransfer == FALSE && RadiativeTransferFLD == FALSE && StarParticleFeedback == 0) {
    /* Check for radiation fields and delete them */

    NumberOfObsoleteFields = 13;
    ObsoleteFields[0] = kphHI;
    ObsoleteFields[1] = PhotoGamma;
    ObsoleteFields[2] = kphHeI;
    ObsoleteFields[3] = kphHeII;
    ObsoleteFields[4] = gammaHeI;
    ObsoleteFields[5] = gammaHeII;
    ObsoleteFields[6] = kdissH2I;
    ObsoleteFields[7] = kphHM;
    ObsoleteFields[8] = kdissH2II;
    ObsoleteFields[9] = RaySegments;
    ObsoleteFields[10] = RadPressure0;
    ObsoleteFields[11] = RadPressure1;
    ObsoleteFields[12] = RadPressure2;

    for (level = 0; level < MAX_DEPTH_OF_HIERARCHY; level++)
      for (Temp = LevelArray[level]; Temp; Temp = Temp->NextGridThisLevel)
        Temp->GridData->DeleteObsoleteFields(ObsoleteFields, NumberOfObsoleteFields);

    Exterior.DeleteObsoleteFields(ObsoleteFields, NumberOfObsoleteFields);

    return SUCCESS;
  }

  /* Read and set parameter values and static radiation sources */

  std::string param_text;
  if (!enzo::read_text_file_rank0_bcast(ParameterFile, param_text)) {
    ENZO_VFAIL("Error opening ParameterFile {}\n", ParameterFile)
  }
  const char *param_buf = param_text.empty() ? "\n" : param_text.data();
  const std::size_t param_sz = param_text.empty() ? 1 : param_text.size();
  if ((fptr = fmemopen(const_cast<char *>(param_buf), param_sz, "r")) == NULL) {
    ENZO_VFAIL("Error opening ParameterFile {}\n", ParameterFile)
  }

  RadiativeTransferReadParameters(fptr);
  rewind(fptr);
  if (ProblemType == 50)
    ReadPhotonSources(fptr, MetaData.Time);

  PhotonTime = MetaData.Time;
  MetaData.FLDTime = MetaData.Time;
  MetaData.dtFLD = 0.0;

  fclose(fptr);

  // If FLD solver handles LW radiation, set solver type
  if (RadiativeTransferFLD == 1)
    ImplicitProblem = 2;

  // if using an implicit RT solver, declare the appropriate object here
  if (RadiativeTransferFLD) {
    if (ImplicitProblem == 1)
      ImplicitSolver = new gFLDProblem;
    else if (ImplicitProblem == 2)
      ImplicitSolver = new FSProb;
    else if (ImplicitProblem == 3)
      ImplicitSolver = new gFLDSplit;
    // else if (ImplicitProblem == 4)    // MFProb has been removed
    //   ImplicitSolver = new MFProb;
    // else if (ImplicitProblem == 5)    // MFSplit has been disabled
    //   ImplicitSolver = new MFSplit;
    else
      ImplicitSolver = new NullProblem;
  }

  // if using the FLD solver, initialize it here
#ifdef USE_HYPRE
  if (RadiativeTransferFLD) {
    // first get parallelism information for implicit system
    if (DetermineParallelism(&TopGrid, MetaData) == FAIL)
      ENZO_FAIL("Error in DetermineParallelism.");
    // initialize the implicit solver
    ImplicitSolver->Initialize(TopGrid, MetaData);
  }
#else
  if (RadiativeTransferFLD)
    ENZO_FAIL("Error: cannot use RadiativeTransferFLD without HYPRE.");
#endif

  /* Create all StarParticles from normal particles */

  //  for (level = 0; level < MAX_DEPTH_OF_HIERARCHY; level++)
  //    for (Temp = LevelArray[level]; Temp; Temp = Temp->NextGridThisLevel)
  //      if (Temp->GridData->FindNewStarParticles(level) == FAIL) {
  //	ENZO_FAIL("Error in grid::FindStarParticles.\n");
  //      }

  /* If we're restarting from a non-radiative run, create radiation
     fields.  We will check if the field already exists inside the
     grid routine. */

  bool AddedMetallicity = false;
  int OldNumberOfBaryonFields = 0, FieldsToAdd = 0;
  int TypesToAdd[MAX_NUMBER_OF_BARYON_FIELDS];
  int ExistingTypes[MAX_NUMBER_OF_BARYON_FIELDS];

  for (i = 0; i < MAX_NUMBER_OF_BARYON_FIELDS; i++)
    ExistingTypes[i] = FieldUndefined;

  if (RadiativeTransfer || StarParticleFeedback) {
    if (RadiativeTransfer) {
      TypesToAdd[FieldsToAdd++] = kphHI;
      TypesToAdd[FieldsToAdd++] = PhotoGamma;
      if (RadiativeTransferHydrogenOnly == FALSE) {
        TypesToAdd[FieldsToAdd++] = kphHeI;
        TypesToAdd[FieldsToAdd++] = kphHeII;
      }
      if (MultiSpecies > 1) {
        TypesToAdd[FieldsToAdd++] = kdissH2I;
        if (enzo::rt::NeedsHMRadiationField())
          TypesToAdd[FieldsToAdd++] = kphHM;
        if (enzo::rt::NeedsH2IIRadiationField())
          TypesToAdd[FieldsToAdd++] = kdissH2II;
      }
      if (RadiationPressure)
        for (i = RadPressure0; i <= RadPressure2; i++)
          TypesToAdd[FieldsToAdd++] = i;
      if (PopIIISupernovaUseColour)
        TypesToAdd[FieldsToAdd++] = SNColour;
      if (StarClusterUseMetalField &&
          ((StarParticleFeedback > 0 && StarParticleFeedback != (1 << POP3_STAR)) ||
           SmartStarFeedback > 0)) {
        TypesToAdd[FieldsToAdd++] = Metallicity;
        AddedMetallicity = true;
      }
      if (RadiativeTransferOutputRaySegments)
        TypesToAdd[FieldsToAdd++] = RaySegments;
    }
    // Add metallicity if Pop II star feedback
    if (StarParticleFeedback > 0 && StarParticleFeedback != (1 << POP3_STAR) && !AddedMetallicity)
      TypesToAdd[FieldsToAdd++] = Metallicity;  //#####

    if (StarMakerTypeIaSNe && StarParticleFeedback > 0)
      TypesToAdd[FieldsToAdd++] = MetalSNIaDensity;

    for (i = FieldsToAdd; i < MAX_NUMBER_OF_BARYON_FIELDS; i++)
      TypesToAdd[i] = FieldUndefined;

    /* Check if the fields already exist. */
    OldNumberOfBaryonFields = LevelArray[0]->GridData->ReturnNumberOfBaryonFields();
    LevelArray[0]->GridData->ReturnFieldType(ExistingTypes);

    for (i = 0; i < FieldsToAdd; i++)
      for (j = 0; j < OldNumberOfBaryonFields; j++)
        if (TypesToAdd[i] == ExistingTypes[j]) {
          for (k = i; k < FieldsToAdd; k++)
            TypesToAdd[k] = TypesToAdd[k + 1];
          i--;
          break;
        }  // ENDIF matching type
    FieldsToAdd = 0;
    while (TypesToAdd[FieldsToAdd] != FieldUndefined)
      FieldsToAdd++;

  }  // ENDIF RadiativeTransfer
  else if (RadiativeTransferFLD > 1) {  // do the same for the FLD solver
    TypesToAdd[FieldsToAdd++] = RadiationFreq0;
    if (RadiativeCooling) {
      TypesToAdd[FieldsToAdd++] = kphHI;
      TypesToAdd[FieldsToAdd++] = PhotoGamma;
      if (RadiativeTransferHydrogenOnly == FALSE) {
        TypesToAdd[FieldsToAdd++] = kphHeI;
        TypesToAdd[FieldsToAdd++] = kphHeII;
      }
      if (MultiSpecies > 1) {
        TypesToAdd[FieldsToAdd++] = kdissH2I;
      }
    }

    // don't use the rest
    for (i = FieldsToAdd; i < MAX_NUMBER_OF_BARYON_FIELDS; i++)
      TypesToAdd[i] = FieldUndefined;

    // Check if the fields already exist
    OldNumberOfBaryonFields = LevelArray[0]->GridData->ReturnNumberOfBaryonFields();
    LevelArray[0]->GridData->ReturnFieldType(ExistingTypes);
    for (i = 0; i < FieldsToAdd; i++)
      for (j = 0; j < OldNumberOfBaryonFields; j++)
        if (TypesToAdd[i] == ExistingTypes[j]) {
          for (k = i; k < FieldsToAdd; k++)
            TypesToAdd[k] = TypesToAdd[k + 1];
          i--;
          break;
        }  // ENDIF matching type
    FieldsToAdd = 0;
    while (TypesToAdd[FieldsToAdd] != FieldUndefined)
      FieldsToAdd++;

  }  // ENDIF RadiativeTransferFLD

  // Add the necessary fields
  if (FieldsToAdd > 0 && debug)
    enzo::print(stdout, "RadiativeTransferInitialize: Increasing baryon fields from {} to {}\n",
                OldNumberOfBaryonFields, OldNumberOfBaryonFields + FieldsToAdd);

  // Add an extra 1 because we will need it for flagging/marking cells.
  if (OldNumberOfBaryonFields + FieldsToAdd + 1 > MAX_NUMBER_OF_BARYON_FIELDS)
    ENZO_FAIL(
        "Exceeds MAX_NUMBER_OF_BARYON_FIELDS.  "
        "Please increase and re-compile.");

  std::vector<grid *> all_grids;
  for (level = 0; level < MAX_DEPTH_OF_HIERARCHY; level++)
    for (Temp = LevelArray[level]; Temp; Temp = Temp->NextGridThisLevel)
      all_grids.push_back(Temp->GridData);

  if (FieldsToAdd > 0 && !all_grids.empty()) {
    const int ngrids = static_cast<int>(all_grids.size());
    [[maybe_unused]] const int max_t = enzo_omp::max_threads();
#ifdef _OPENMP
#pragma omp parallel for if (max_t > 1 && ngrids >= 8) schedule(dynamic, 8)
#endif
    for (int gi = 0; gi < ngrids; ++gi) {
      all_grids[static_cast<std::size_t>(gi)]->AddFields(TypesToAdd, FieldsToAdd);
    }
  }

  // Add external boundaries
  for (i = 0; i < FieldsToAdd; i++) {
    Exterior.AddField(TypesToAdd[i]);
  }  // ENDFOR fields

  // Assign the radiation field DataLabels
  for (i = 0; i < FieldsToAdd; i++) {
    switch (TypesToAdd[i]) {
      case kphHI:
        DataLabel[OldNumberOfBaryonFields + i] = (char *)kphHIName;
        break;
      case PhotoGamma:
        DataLabel[OldNumberOfBaryonFields + i] = (char *)gammaName;
        break;
      case kphHeI:
        DataLabel[OldNumberOfBaryonFields + i] = (char *)kphHeIName;
        break;
      case kphHeII:
        DataLabel[OldNumberOfBaryonFields + i] = (char *)kphHeIIName;
        break;
      case kdissH2I:
        DataLabel[OldNumberOfBaryonFields + i] = (char *)kdissH2IName;
        break;
      case kphHM:
        DataLabel[OldNumberOfBaryonFields + i] = (char *)kphHMName;
        break;
      case kdissH2II:
        DataLabel[OldNumberOfBaryonFields + i] = (char *)kdissH2IIName;
        break;
      case RadPressure0:
        DataLabel[OldNumberOfBaryonFields + i] = (char *)RadAccel1Name;
        break;
      case RadPressure1:
        DataLabel[OldNumberOfBaryonFields + i] = (char *)RadAccel2Name;
        break;
      case RadPressure2:
        DataLabel[OldNumberOfBaryonFields + i] = (char *)RadAccel3Name;
        break;
      case Metallicity:
        DataLabel[OldNumberOfBaryonFields + i] = (char *)MetalName;
        break;
      case MetalSNIaDensity:
        DataLabel[OldNumberOfBaryonFields + i] = (char *)MetalIaName;
        break;
      case SNColour:
        DataLabel[OldNumberOfBaryonFields + i] = (char *)ColourName;
        break;
      case RadiationFreq0:
        DataLabel[OldNumberOfBaryonFields + i] = (char *)Rad0Name;
        break;
      case RadiationFreq1:
        DataLabel[OldNumberOfBaryonFields + i] = (char *)Rad1Name;
        break;
      case RadiationFreq2:
        DataLabel[OldNumberOfBaryonFields + i] = (char *)Rad2Name;
        break;
      case RadiationFreq3:
        DataLabel[OldNumberOfBaryonFields + i] = (char *)Rad3Name;
        break;
      case RaySegments:
        DataLabel[OldNumberOfBaryonFields + i] = (char *)RaySegName;
        break;
    }  // ENDSWITCH
    if (debug)
      enzo::print("Adding new field {}\n", DataLabel[OldNumberOfBaryonFields + i]);
  }  // ENDFOR fields

  /* Check for obsolete radiation fields (gammaHeI/II, disabled He/RaySegments,
     and unused HM_kph / H2II_kdiss when optically thin H2 omits them). */

  NumberOfObsoleteFields = 0;
  ObsoleteFields[NumberOfObsoleteFields++] = gammaHeI;
  ObsoleteFields[NumberOfObsoleteFields++] = gammaHeII;
  if (RadiativeTransferHydrogenOnly == TRUE) {
    ObsoleteFields[NumberOfObsoleteFields++] = kphHeI;
    ObsoleteFields[NumberOfObsoleteFields++] = kphHeII;
  }
  if (RadiativeTransferOutputRaySegments == FALSE)
    ObsoleteFields[NumberOfObsoleteFields++] = RaySegments;
  if (!enzo::rt::NeedsHMRadiationField())
    ObsoleteFields[NumberOfObsoleteFields++] = kphHM;
  if (!enzo::rt::NeedsH2IIRadiationField())
    ObsoleteFields[NumberOfObsoleteFields++] = kdissH2II;

  if (NumberOfObsoleteFields > 0 && !all_grids.empty()) {
    // Run index 0 serially so DeleteObsoleteFields updates global DataLabel/DataUnits once.
    all_grids[0]->DeleteObsoleteFields(ObsoleteFields, NumberOfObsoleteFields);
    const int ngrids = static_cast<int>(all_grids.size());
    [[maybe_unused]] const int max_t = enzo_omp::max_threads();
#ifdef _OPENMP
#pragma omp parallel for if (max_t > 1 && ngrids >= 16) schedule(dynamic, 8)
#endif
    for (int gi = 1; gi < ngrids; ++gi) {
      all_grids[static_cast<std::size_t>(gi)]->DeleteObsoleteFields(ObsoleteFields,
                                                                    NumberOfObsoleteFields);
    }
  }

  Exterior.DeleteObsoleteFields(ObsoleteFields, NumberOfObsoleteFields);

  /* If set, initialize spectrum table */
  if (RadiativeTransfer == TRUE && RadiativeTransferTraceSpectrum == TRUE) {
    if (InitializeRadiativeTransferSpectrumTable(MetaData.Time) == FAIL) {
      ENZO_FAIL("Error in InitializeRadiativeTransferSpectrumTable.");
    }
  }

  return SUCCESS;
}
