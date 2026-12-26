/***********************************************************************
/
/  PROJECTS A SECTION OF THE GRID TO A PLANE
/
/  written by: Greg Bryan
/  date:       February, 1996
/  modified1:  Robert Harkness, July 2002
/  modified2:  Robert Harkness, May 2008
/
/  PURPOSE:
/
************************************************************************/

// This function projects a specified region of the grid to a plane,
//   along one of the orthogonal directions.

#include <hdf5.h>
#include <string.h>
#include <stdio.h>
#include <stdlib.h>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "EnzoParamIO.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "Hierarchy.h"
#include "LevelHierarchy.h"
#include "TopGridData.h"
#include "EnzoTableBroadcast.h"
void my_exit(int status);

// HDF5 function prototypes

// function prototypes

int WriteStringAttr(hid_t dset_id, const char *Alabel, const char *String, FILE *log_fptr);
void WriteListOfFloats(FILE *fptr, int N, Real floats[]);
int DepositParticleMassField(HierarchyEntry *Grid, FLOAT Time = -1.0);
int CopyOverlappingZones(grid *CurrentGrid, TopGridData *MetaData,
                         LevelHierarchyEntry *LevelArray[], int level);
int CopyOverlappingParticleMassFields(grid *CurrentGrid, TopGridData *MetaData,
                                      LevelHierarchyEntry *LevelArray[], int level);
int CommunicationReceiveHandler(fluxes **SubgridFluxesEstimate[] = NULL,
                                int NumberOfSubgrids[] = NULL, int FluxFlag = FALSE,
                                TopGridData *MetaData = NULL);

#define NUMBER_OF_PROJECTED_FIELDS 9

// Projects a 3D sub-volume across AMR levels 0..ProjectLevel (plus deeper star-particle-only
// passes) along orthogonal axis ProjectionDimension onto NUMBER_OF_PROJECTED_FIELDS (9) 2D
// planes, writing HDF5 datasets to ProjectionFileName and appending an API trace to ".log".
//
// Physics & outputs: Reads optional ProjectionParameters (rank-0 broadcast) for X-ray energy
// cutoffs (keV) and emissivity table path, plus fraction_data.out for elemental densities.
// Normalizes X-ray-weighted temperature (field 3 by field 1) and metallicity (field 7 by
// field 0) before narrowing Real planes to float for HDF5 writes. Note case 9 (OVII column
// density) in the output switch is unreachable while NUMBER_OF_PROJECTED_FIELDS == 9, and
// FILE_type_id is initialized without being used.
//
// Algorithm steps:
//   Step 1: Select HDF5 datatypes and resolve index/coordinate projection bounds.
//   Step 2: Load optional X-ray and elemental density tables and allocate 2D planes.
//   Step 3: Sync gravity/ghost boundaries and project levels 0..ProjectLevel and deeper stars.
//   Step 4: Open HDF5 output/log files, normalize weighted planes, and write all datasets.
//
// MPI & invariants: Uses two-phase COMMUNICATION_POST_RECEIVE/SEND plus receive-handler sweeps
// for boundary and particle syncs, but performs no MPI reduction across ProjectedField (unlike
// ProjectToPlane2) and writes HDF5 output directly from the caller. Preserves the legacy
// SetTime(ReturnTime() * 1.2) bump before per-grid projection on levels <= ProjectLevel.
int ProjectToPlane(TopGridData &MetaData, LevelHierarchyEntry *LevelArray[], int ProjectStartTemp[],
                   int ProjectEndTemp[], FLOAT ProjectStartCoordinate[],
                   FLOAT ProjectEndCoordinate[], int ProjectLevel, int ProjectionDimension,
                   const char *ProjectionFileName, int ProjectionSmooth,
                   ExternalBoundary *Exterior) {
  int i, j, dim, field, level, size = 1;
  int ProjectDim[MAX_DIMENSION];
  Real *ProjectedField[NUMBER_OF_PROJECTED_FIELDS], TempCellWidth;
  FLOAT ProjectLeft[MAX_DIMENSION], ProjectRight[MAX_DIMENSION];

  FILE *log_fptr;

  const char *dset_name;

  hid_t file_id, dset_id;
  hid_t float_type_id;
  hid_t file_type_id, FILE_type_id;
  hid_t file_dsp_id;

  hsize_t OutDims[2];

  herr_t h5_status;
  herr_t h5_error = -1;

  int io_log = 1;

  // Step 1: Select HDF5 memory/file datatypes for float and FLOAT coordinates.
  int ii = sizeof(float);

  switch (ii) {
    case 4:
      float_type_id = enzo::hdf5_mem_type<float>();
      file_type_id = enzo::hdf5_file_type<float>();
      break;

    case 8:
      float_type_id = enzo::hdf5_mem_type<double>();
      file_type_id = enzo::hdf5_file_type<double>();
      break;

    default:
      float_type_id = enzo::hdf5_mem_type<float>();
      file_type_id = enzo::hdf5_file_type<float>();
  }

  int jj = sizeof(FLOAT);

  switch (jj) {
    case 4:
      FILE_type_id = enzo::hdf5_file_type<float>();
      break;

    case 8:
      FILE_type_id = enzo::hdf5_file_type<double>();
      break;

    case 16:
      FILE_type_id = H5Tcopy(H5T_STD_B8BE);
      H5Tset_size(FILE_type_id, 16);
      break;

    default:
      enzo::print("INCORRECT FLOAT DEFINITION\n");
  }

  /* Copy ProjectStart and ProjectEnd into long int version so we can do
     deep projections. */

  std::int64_t ProjectStart[MAX_DIMENSION], ProjectEnd[MAX_DIMENSION], TotalRefineBy = 1;

  for (dim = 0; dim < MAX_DIMENSION; dim++) {
    ProjectStart[dim] = ProjectStartTemp[dim];
    ProjectEnd[dim] = ProjectEndTemp[dim];
  }

  /* If undefined, set parameters. */

  if (ProjectLevel == INT_UNDEFINED)
    ProjectLevel = 0;

  for (level = 0; level < ProjectLevel; level++)
    TotalRefineBy *= RefineBy;

  for (dim = 0; dim < MetaData.TopGridRank; dim++) {
    /* If the start/end coordinate have been set, use them to set the
       indexes. */

    TempCellWidth = (DomainRightEdge[dim] - DomainLeftEdge[dim]) /
                    Real(MetaData.TopGridDims[dim] * TotalRefineBy);

    if (ProjectStartCoordinate[dim] != FLOAT_UNDEFINED)
      ProjectStart[dim] = enzo::nint<std::int64_t>(
          (ProjectStartCoordinate[dim] - DomainLeftEdge[dim]) / TempCellWidth);

    if (ProjectEndCoordinate[dim] != FLOAT_UNDEFINED)
      ProjectEnd[dim] = enzo::nint<std::int64_t>((ProjectEndCoordinate[dim] - DomainLeftEdge[dim]) /
                                                 TempCellWidth) -
                        1;

    /* If start/end indexes haven't been set, then set some default
       values. */

    if (ProjectStart[dim] == INT_UNDEFINED)
      ProjectStart[dim] = 0;
    if (ProjectEnd[dim] == INT_UNDEFINED)
      ProjectEnd[dim] = MetaData.TopGridDims[dim] * TotalRefineBy - 1;

    /* Compute the dimension and the size. */

    ProjectDim[dim] = ProjectEnd[dim] - ProjectStart[dim] + 1;

    if (dim != ProjectionDimension)
      size *= ProjectDim[dim];

    /* Find the position (this is the same as ProjectStart/EndCoordinate
       if they are set). */

    ProjectLeft[dim] = DomainLeftEdge[dim] + (DomainRightEdge[dim] - DomainLeftEdge[dim]) *
                                                 FLOAT(ProjectStart[dim]) /
                                                 FLOAT(MetaData.TopGridDims[dim] * TotalRefineBy);

    ProjectRight[dim] = DomainLeftEdge[dim] + (DomainRightEdge[dim] - DomainLeftEdge[dim]) *
                                                  FLOAT(ProjectEnd[dim] + 1) /
                                                  FLOAT(MetaData.TopGridDims[dim] * TotalRefineBy);
  }

  if (debug)
    enzo::print("ProjectToPlane: Left = {} {} {}   Right = {} {} {}\n",
                enzo::full_prec(ProjectLeft[0]), enzo::full_prec(ProjectLeft[1]),
                enzo::full_prec(ProjectLeft[2]), enzo::full_prec(ProjectRight[0]),
                enzo::full_prec(ProjectRight[1]), enzo::full_prec(ProjectRight[2]));

  /* Error check. */

  if (ProjectionDimension < 0 || ProjectionDimension > MetaData.TopGridRank) {
    ENZO_VFAIL("Invalid ProjectionDimension ({}).\n", ProjectionDimension)
  }

  /* Step 2: Check to see if ProjectionParameters exists; if so, read via rank-0 broadcast. */

  char line[MAX_LINE_LENGTH], XrayTableFileName[MAX_LINE_LENGTH] = "lookup_metal0.3.data";
  Real XrayLowerCutoffkeV = 0.5, XrayUpperCutoffkeV = 2.5;
  int XrayUseLookupTable = FALSE;

  if (enzo::file_exists_rank0_bcast("ProjectionParameters")) {
    std::string param_text;
    if (enzo::read_text_file_rank0_bcast("ProjectionParameters", param_text)) {
      enzo::MemoryLineReader reader(param_text);
      while (reader.getline(line, MAX_LINE_LENGTH)) {
        enzo::read_param(line, "XrayLowerCutoffkeV", XrayLowerCutoffkeV);
        enzo::read_param(line, "XrayUpperCutoffkeV", XrayUpperCutoffkeV);
        enzo::read_param(line, "XrayTableFileName", XrayTableFileName);
      }
      if (MyProcessorNumber == ROOT_PROCESSOR) {
        enzo::print("XrayLowerCutoffkeV = {:g}\n", XrayLowerCutoffkeV);
        enzo::print("XrayUpperCutoffkeV = {:g}\n", XrayUpperCutoffkeV);
        enzo::print("XrayTableFileName = {}\n", XrayTableFileName);
      }
      XrayUseLookupTable = TRUE;
    }
  }

  if (XrayUseLookupTable == TRUE) {
    if (InitializeXrayEmissivityTable(XrayTableFileName) == FAIL) {
      ENZO_VFAIL("Error preloading X-ray emissivity table {}\n", XrayTableFileName);
    }
  }
  if (enzo::file_exists_rank0_bcast("fraction_data.out")) {
    if (InitializeElementalDensityTable() == FAIL) {
      ENZO_FAIL("Error preloading elemental density table fraction_data.out\n");
    }
  }

  /* Allocate plane. */

  for (field = 0; field < NUMBER_OF_PROJECTED_FIELDS; field++) {
    ProjectedField[field] = new Real[size];

    for (i = 0; i < size; i++)
      ProjectedField[field][i] = 0;
  }

  /* --------------------------------------------------------------- */
  /* Step 3: Loop over AMR levels down to ProjectLevel and accumulate projections. */

  for (level = 0; level <= ProjectLevel; level++) {
    if (LevelArray[level] == NULL) {
      continue;
    }

    LevelHierarchyEntry *Temp = LevelArray[level];
    if (SelfGravity) {
      CommunicationDirection = COMMUNICATION_POST_RECEIVE;
      for (Temp = LevelArray[level]; Temp != NULL; Temp = Temp->NextGridThisLevel) {
        DepositParticleMassField(Temp->GridHierarchyEntry);
      }
      CommunicationDirection = COMMUNICATION_SEND;
      for (Temp = LevelArray[level]; Temp != NULL; Temp = Temp->NextGridThisLevel) {
        DepositParticleMassField(Temp->GridHierarchyEntry);
      }
      if (NumberOfProcessors > 1) {
        CommunicationReceiveHandler();
      }
      CommunicationDirection = COMMUNICATION_SEND_RECEIVE;

      // Exchange overlapping sibling particle-mass fields via two-phase MPI sweep.
      CommunicationDirection = COMMUNICATION_POST_RECEIVE;
      for (Temp = LevelArray[level]; Temp != NULL; Temp = Temp->NextGridThisLevel) {
        CopyOverlappingParticleMassFields(Temp->GridData, &MetaData, LevelArray, level);
      }
      CommunicationDirection = COMMUNICATION_SEND;
      for (Temp = LevelArray[level]; Temp != NULL; Temp = Temp->NextGridThisLevel) {
        CopyOverlappingParticleMassFields(Temp->GridData, &MetaData, LevelArray, level);
      }
      if (NumberOfProcessors > 1) {
        CommunicationReceiveHandler();
      }
      CommunicationDirection = COMMUNICATION_SEND_RECEIVE;

      // Deposit child-grid particles onto parent GMF particle fields for level > 0.
      if (level > 0) {
        CommunicationDirection = COMMUNICATION_POST_RECEIVE;
        for (Temp = LevelArray[level]; Temp != NULL; Temp = Temp->NextGridThisLevel) {
          if (Temp->GridHierarchyEntry->ParentGrid != NULL) {
            Temp->GridHierarchyEntry->ParentGrid->GridData->DepositParticlePositions(
                Temp->GridData, Temp->GridHierarchyEntry->ParentGrid->GridData->ReturnTime(),
                GRAVITATING_MASS_FIELD_PARTICLES);
          }
        }
        CommunicationDirection = COMMUNICATION_SEND;
        for (Temp = LevelArray[level]; Temp != NULL; Temp = Temp->NextGridThisLevel) {
          if (Temp->GridHierarchyEntry->ParentGrid != NULL) {
            Temp->GridHierarchyEntry->ParentGrid->GridData->DepositParticlePositions(
                Temp->GridData, Temp->GridHierarchyEntry->ParentGrid->GridData->ReturnTime(),
                GRAVITATING_MASS_FIELD_PARTICLES);
          }
        }
        if (NumberOfProcessors > 1) {
          CommunicationReceiveHandler();
        }
        CommunicationDirection = COMMUNICATION_SEND_RECEIVE;
      }
    }

    // Sync ghost zones from parents/siblings on refined levels, or external BCs on root.
    if (level > 0) {
      CommunicationDirection = COMMUNICATION_POST_RECEIVE;
      for (Temp = LevelArray[level]; Temp != NULL; Temp = Temp->NextGridThisLevel) {
        Temp->GridData->InterpolateBoundaryFromParent(
            Temp->GridHierarchyEntry->ParentGrid->GridData);
      }
      CommunicationDirection = COMMUNICATION_SEND;
      for (Temp = LevelArray[level]; Temp != NULL; Temp = Temp->NextGridThisLevel) {
        Temp->GridData->InterpolateBoundaryFromParent(
            Temp->GridHierarchyEntry->ParentGrid->GridData);
      }
      if (NumberOfProcessors > 1) {
        CommunicationReceiveHandler();
      }
      CommunicationDirection = COMMUNICATION_SEND_RECEIVE;

      CommunicationDirection = COMMUNICATION_POST_RECEIVE;
      for (Temp = LevelArray[level]; Temp != NULL; Temp = Temp->NextGridThisLevel) {
        CopyOverlappingZones(Temp->GridData, &MetaData, LevelArray, level);
      }
      CommunicationDirection = COMMUNICATION_SEND;
      for (Temp = LevelArray[level]; Temp != NULL; Temp = Temp->NextGridThisLevel) {
        CopyOverlappingZones(Temp->GridData, &MetaData, LevelArray, level);
      }
      if (NumberOfProcessors > 1) {
        CommunicationReceiveHandler();
      }
      CommunicationDirection = COMMUNICATION_SEND_RECEIVE;
    } else {
      for (Temp = LevelArray[0]; Temp != NULL; Temp = Temp->NextGridThisLevel) {
        Temp->GridData->SetExternalBoundaryValues(Exterior);
      }
    }

    /* Local per-grid projection pass on this level. */

    Temp = LevelArray[level];
    while (Temp != NULL) {
      Temp->GridData->ZeroSolutionUnderSubgrid(NULL, ZERO_UNDER_SUBGRID_FIELD);

      if (level <= ProjectLevel) {
        Temp->GridData->CopyBaryonFieldToOldBaryonField();
        Temp->GridData->SetTime(Temp->GridData->ReturnTime() * 1.2);
      }

      LevelHierarchyEntry *Temp2 = LevelArray[level + 1];
      if (level < ProjectLevel)
        while (Temp2 != NULL) {
          Temp->GridData->ZeroSolutionUnderSubgrid(Temp2->GridData, ZERO_UNDER_SUBGRID_FIELD);
          Temp2 = Temp2->NextGridThisLevel;
        }

      Temp->GridData->ProjectToPlane(ProjectLeft, ProjectRight, ProjectDim, ProjectedField,
                                     ProjectionDimension, ProjectionSmooth,
                                     NUMBER_OF_PROJECTED_FIELDS, level, XrayUseLookupTable,
                                     XrayLowerCutoffkeV, XrayUpperCutoffkeV, XrayTableFileName);

      /* Next grid on this level. */

      Temp = Temp->NextGridThisLevel;

    }  // end loop over grids

  }  // end loop over levels

  /* Loop over the rest of levels if doing star particle (to complete
     star particle density fields -- the -1 means only star particle stuff). */

  for (level = ProjectLevel + 1; level < MAX_DEPTH_OF_HIERARCHY; level++) {
    LevelHierarchyEntry *Temp = LevelArray[level];
    while (Temp != NULL) {
      Temp->GridData->ProjectToPlane(ProjectLeft, ProjectRight, ProjectDim, ProjectedField,
                                     ProjectionDimension, ProjectionSmooth,
                                     NUMBER_OF_PROJECTED_FIELDS, -1, XrayUseLookupTable,
                                     XrayLowerCutoffkeV, XrayUpperCutoffkeV, XrayTableFileName);
      Temp = Temp->NextGridThisLevel;
    }
  }

  /* Write out the projected planes. */

  if (debug)
    enzo::print("Writing projected planes to {}.\n", ProjectionFileName);

  char *logname = new char[MAX_NAME_LENGTH];
  enzo::copy_str(logname, MAX_NAME_LENGTH, ProjectionFileName);
  enzo::append_str(logname, MAX_NAME_LENGTH, ".log");
  log_fptr = fopen(logname, "a");
  delete[] logname;

  if (io_log)
    enzo::print(log_fptr, "H5Fopen with Name = {}\n", ProjectionFileName);

  file_id = H5Fcreate(ProjectionFileName, H5F_ACC_TRUNC, H5P_DEFAULT, H5P_DEFAULT);
  if (io_log)
    enzo::print(log_fptr, "H5Fcreate id: {}\n", file_id);
  if (file_id == h5_error) {
    my_exit(EXIT_FAILURE);
  }

  /* Set dimensions (reversed since this is c and we're using f77 order). */

  for (dim = 0, i = 0; dim < MetaData.TopGridRank; dim++)
    if (dim != ProjectionDimension)
      OutDims[1 - i++] = ProjectDim[dim];

  /* Compute the scales. */

  float *float_temp;

  for (dim = 0, i = 0; dim < MetaData.TopGridRank; dim++)
    if (dim != ProjectionDimension) {
      float_temp = new float[ProjectDim[dim]];

      for (j = 0; j < ProjectDim[dim]; j++)
        float_temp[j] =
            float(ProjectLeft[dim] +
                  (Real(j) + 0.5) * (ProjectRight[dim] - ProjectLeft[dim]) / Real(ProjectDim[dim]));

      delete[] float_temp;
    }

  /* Step 4: Normalize weighted fields, narrow to float32, and write HDF5 datasets. */

  float_temp = new float[size];

  for (i = 0; i < NUMBER_OF_PROJECTED_FIELDS; i++) {
    /* for i == 3, divide by x-ray luminosity. */

    if (i == 3)
      for (j = 0; j < size; j++)
        ProjectedField[3][j] /= ProjectedField[1][j];

    /* for i == 7, divide by baryon density. */

    if (i == 7)
      for (j = 0; j < size; j++)
        ProjectedField[7][j] /= ProjectedField[0][j];

    /* Copy to float32 space. */

    for (j = 0; j < size; j++)
      float_temp[j] = float(ProjectedField[i][j]);

    /* Write data. */

    file_dsp_id = H5Screate_simple((std::int32_t)2, OutDims, NULL);
    if (io_log)
      enzo::print(log_fptr, "H5Screate file_dsp_id: {}\n", file_dsp_id);
    if (file_dsp_id == h5_error) {
      my_exit(EXIT_FAILURE);
    }

    switch (i) {
      case 0:
        dset_name = "projected_gas_density";

        if (io_log)
          enzo::print(log_fptr, "H5Dcreate with Name = {}\n", dset_name);

        dset_id = H5Dcreate(file_id, dset_name, file_type_id, file_dsp_id, H5P_DEFAULT);
        if (io_log)
          enzo::print(log_fptr, "H5Dcreate id: {}\n", dset_id);
        if (dset_id == h5_error) {
          my_exit(EXIT_FAILURE);
        }

        WriteStringAttr(dset_id, "Label", "projected_gas_density", log_fptr);
        WriteStringAttr(dset_id, "Units", "Msolar/Mpc^2", log_fptr);
        WriteStringAttr(dset_id, "Format", "e10.3", log_fptr);
        WriteStringAttr(dset_id, "Geometry", "none", log_fptr);
        break;

      // Field 1: X-ray emissivity denominator used to normalize field 3 above.
      case 1:
        dset_name = "projected_x-ray_luminosity_div1e23";

        if (io_log)
          enzo::print(log_fptr, "H5Dcreate with Name = {}\n", dset_name);

        dset_id = H5Dcreate(file_id, dset_name, file_type_id, file_dsp_id, H5P_DEFAULT);
        if (io_log)
          enzo::print(log_fptr, "H5Dcreate id: {}\n", dset_id);
        if (dset_id == h5_error) {
          my_exit(EXIT_FAILURE);
        }

        WriteStringAttr(dset_id, "Label", "projected_x-ray_luminosity_div1e23", log_fptr);
        WriteStringAttr(dset_id, "Units", "none", log_fptr);
        WriteStringAttr(dset_id, "Format", "e10.3", log_fptr);
        WriteStringAttr(dset_id, "Geometry", "none", log_fptr);
        break;

      // Field 2: projected dark-matter column density.
      case 2:
        dset_name = "projected_dm_density";

        if (io_log)
          enzo::print(log_fptr, "H5Dcreate with Name = {}\n", dset_name);

        dset_id = H5Dcreate(file_id, dset_name, file_type_id, file_dsp_id, H5P_DEFAULT);
        if (io_log)
          enzo::print(log_fptr, "H5Dcreate id: {}\n", dset_id);
        if (dset_id == h5_error) {
          my_exit(EXIT_FAILURE);
        }

        WriteStringAttr(dset_id, "Label", "projected_dm_density", log_fptr);
        WriteStringAttr(dset_id, "Units", "Msolar/Mpc^2", log_fptr);
        WriteStringAttr(dset_id, "Format", "e10.3", log_fptr);
        WriteStringAttr(dset_id, "Geometry", "none", log_fptr);
        break;

      // Field 3: X-ray luminosity-weighted temperature (normalized above).
      case 3:
        dset_name = "projected_x-ray_weighted_temperature";

        if (io_log)
          enzo::print(log_fptr, "H5Dcreate with Name = {}\n", dset_name);

        dset_id = H5Dcreate(file_id, dset_name, file_type_id, file_dsp_id, H5P_DEFAULT);
        if (io_log)
          enzo::print(log_fptr, "H5Dcreate id: {}\n", dset_id);
        if (dset_id == h5_error) {
          my_exit(EXIT_FAILURE);
        }

        WriteStringAttr(dset_id, "Label", "projected_x-ray_weighted_temperature", log_fptr);
        WriteStringAttr(dset_id, "Units", "K", log_fptr);
        WriteStringAttr(dset_id, "Format", "e10.3", log_fptr);
        WriteStringAttr(dset_id, "Geometry", "none", log_fptr);
        break;

      // Field 4: projected AMR refinement level.
      case 4:
        dset_name = "projected_level";

        if (io_log)
          enzo::print(log_fptr, "H5Dcreate with Name = {}\n", dset_name);

        dset_id = H5Dcreate(file_id, dset_name, file_type_id, file_dsp_id, H5P_DEFAULT);
        if (io_log)
          enzo::print(log_fptr, "H5Dcreate id: {}\n", dset_id);
        if (dset_id == h5_error) {
          my_exit(EXIT_FAILURE);
        }

        WriteStringAttr(dset_id, "Label", "projected_level", log_fptr);
        WriteStringAttr(dset_id, "Units", "none", log_fptr);
        WriteStringAttr(dset_id, "Format", "f8.3", log_fptr);
        WriteStringAttr(dset_id, "Geometry", "none", log_fptr);
        break;

      // Field 5: thermal Sunyaev-Zel'dovich Compton-y parameter.
      case 5:
        dset_name = "SZ_y_effect";

        if (io_log)
          enzo::print(log_fptr, "H5Dcreate with Name = {}\n", dset_name);

        dset_id = H5Dcreate(file_id, dset_name, file_type_id, file_dsp_id, H5P_DEFAULT);
        if (io_log)
          enzo::print(log_fptr, "H5Dcreate id: {}\n", dset_id);
        if (dset_id == h5_error) {
          my_exit(EXIT_FAILURE);
        }

        WriteStringAttr(dset_id, "Label", "SZ y effect", log_fptr);
        WriteStringAttr(dset_id, "Units", "none", log_fptr);
        WriteStringAttr(dset_id, "Format", "f8.3", log_fptr);
        WriteStringAttr(dset_id, "Geometry", "none", log_fptr);
        break;

      // Field 6: kinematic Sunyaev-Zel'dovich / Doppler DT/T signal.
      case 6:
        dset_name = "DT_over_T_Doppler_effect";

        if (io_log)
          enzo::print(log_fptr, "H5Dcreate with Name = {}\n", dset_name);

        dset_id = H5Dcreate(file_id, dset_name, file_type_id, file_dsp_id, H5P_DEFAULT);
        if (io_log)
          enzo::print(log_fptr, "H5Dcreate id: {}\n", dset_id);
        if (dset_id == h5_error) {
          my_exit(EXIT_FAILURE);
        }

        WriteStringAttr(dset_id, "Label", "DT/T Doppler effect", log_fptr);
        WriteStringAttr(dset_id, "Units", "none", log_fptr);
        WriteStringAttr(dset_id, "Format", "f8.3", log_fptr);
        WriteStringAttr(dset_id, "Geometry", "none", log_fptr);
        break;

      // Field 7: gas-density-weighted metallicity (normalized above).
      case 7:
        dset_name = "Metallicity";

        if (io_log)
          enzo::print(log_fptr, "H5Dcreate with Name = {}\n", dset_name);

        dset_id = H5Dcreate(file_id, dset_name, file_type_id, file_dsp_id, H5P_DEFAULT);
        if (io_log)
          enzo::print(log_fptr, "H5Dcreate id: {}\n", dset_id);
        if (dset_id == h5_error) {
          my_exit(EXIT_FAILURE);
        }

        WriteStringAttr(dset_id, "Label", "Metallicity", log_fptr);
        WriteStringAttr(dset_id, "Units", "none", log_fptr);
        WriteStringAttr(dset_id, "Format", "f8.3", log_fptr);
        WriteStringAttr(dset_id, "Geometry", "none", log_fptr);
        break;

      // Field 8: projected stellar mass surface density.
      case 8:
        dset_name = "projected_star_density";

        if (io_log)
          enzo::print(log_fptr, "H5Dcreate with Name = {}\n", dset_name);

        dset_id = H5Dcreate(file_id, dset_name, file_type_id, file_dsp_id, H5P_DEFAULT);
        if (io_log)
          enzo::print(log_fptr, "H5Dcreate id: {}\n", dset_id);
        if (dset_id == h5_error) {
          my_exit(EXIT_FAILURE);
        }

        WriteStringAttr(dset_id, "Label", "projected_star_density", log_fptr);
        WriteStringAttr(dset_id, "Units", "none", log_fptr);
        WriteStringAttr(dset_id, "Format", "f8.3", log_fptr);
        WriteStringAttr(dset_id, "Geometry", "none", log_fptr);
        break;

      // Field 9: OVII column density (unreachable while NUMBER_OF_PROJECTED_FIELDS == 9).
      case 9:
        dset_name = "OVII column density";

        if (io_log)
          enzo::print(log_fptr, "H5Dcreate with Name = {}\n", dset_name);

        dset_id = H5Dcreate(file_id, dset_name, file_type_id, file_dsp_id, H5P_DEFAULT);
        if (io_log)
          enzo::print(log_fptr, "H5Dcreate id: {}\n", dset_id);
        if (dset_id == h5_error) {
          my_exit(EXIT_FAILURE);
        }

        WriteStringAttr(dset_id, "Label", "OVII column density", log_fptr);
        WriteStringAttr(dset_id, "Units", "cm^-2", log_fptr);
        WriteStringAttr(dset_id, "Format", "f8.3", log_fptr);
        WriteStringAttr(dset_id, "Geometry", "none", log_fptr);
        break;

      default:
        enzo::print(stderr, "No such case in ProjectToPlane\n");
    }

    // Write float32 buffer to dataset and close HDF5 handles with optional logging.
    h5_status = H5Dwrite(dset_id, float_type_id, H5S_ALL, H5S_ALL, H5P_DEFAULT, (void *)float_temp);
    if (io_log)
      enzo::print(log_fptr, "H5Dwrite: {}\n", h5_status);
    if (h5_status == h5_error) {
      my_exit(EXIT_FAILURE);
    }

    h5_status = H5Sclose(file_dsp_id);
    if (io_log)
      enzo::print(log_fptr, "H5Sclose: {}\n", h5_status);
    if (h5_status == h5_error) {
      my_exit(EXIT_FAILURE);
    }

    h5_status = H5Dclose(dset_id);
    if (io_log)
      enzo::print(log_fptr, "H5Dclose: {}\n", h5_status);
    if (h5_status == h5_error) {
      my_exit(EXIT_FAILURE);
    }
  }
  delete[] float_temp;

  h5_status = H5Fclose(file_id);
  if (io_log)
    enzo::print(log_fptr, "H5Fclose: {}\n", h5_status);
  if (h5_status == h5_error) {
    my_exit(EXIT_FAILURE);
  }

  fclose(log_fptr);

  return SUCCESS;
}
