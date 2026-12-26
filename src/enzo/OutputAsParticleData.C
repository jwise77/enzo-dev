/***********************************************************************
/
/  OUTPUTS GRID DATA AS PARTICLE DATA
/
/  written by: Greg Bryan
/  date:       August, 1996
/  modified1:  Robert Harkness, July 2002
/  modified2:  Robert Harkness, May 2008
/
/  PURPOSE:
/
************************************************************************/

#include <hdf5.h>
#include <string.h>
#include <stdio.h>
#include <stdlib.h>

#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "ListOfParticles.h"
#include "Hierarchy.h"
#include "LevelHierarchy.h"
#include "TopGridData.h"
void my_exit(int status);

// HDF5 function prototypes

// function prototypes

int WriteStringAttr(hid_t dset_id, const char *Alabel, const char *String, FILE *log_fptr);

int DepositParticleMassField(HierarchyEntry *Grid, FLOAT Time = -1.0);
int CopyOverlappingZones(grid *CurrentGrid, TopGridData *MetaData,
                         LevelHierarchyEntry *LevelArray[], int level);
int CopyOverlappingParticleMassFields(grid *CurrentGrid, TopGridData *MetaData,
                                      LevelHierarchyEntry *LevelArray[], int level);
int CommunicationReceiveHandler(fluxes **SubgridFluxesEstimate[] = NULL,
                                int NumberOfSubgrids[] = NULL, int FluxFlag = FALSE,
                                TopGridData *MetaData = NULL);

// Export AMR grid baryon fields, dark-matter particles, and star particles within a
// sub-volume as three particle-format HDF5 files (.gas, .dm, and .star).
//
// Purpose & Pipeline Role: Converts unrefined gas cells (up to RegionLevel) plus DM
// and star particles inside the target region into flat particle catalogs for legacy
// post-processing and visualization tools.
//
// Geometry, Units & HDF5 Layout: Resolves RegionLeft/RegionRight in code box units
// from RegionStartCoordinate/RegionEndCoordinate (snapped via enzo::nint at
// RegionLevel) or integer RegionStart/RegionEnd indices, with root cell width
// BaseRadius = (DomainRightEdge[0] - DomainLeftEdge[0]) / TopGridDims[0]. Datasets are
// 2D [component, Npart] written row-by-row from a 1D memory hyperslab: ParticlePosition
// (code units), ParticleVelocity (km/s), ParticleRadius (box), optional ParticleValue
// (category fields), and 64-bit PINT ParticleIndex (DM/star categories i >= 1 only).
// Float datasets follow `sizeof(float)` and stage through a `float` buffer.
//
// Algorithm Steps:
//   Step 1: Choose HDF5 float datatypes and compute RegionLevel box bounds.
//   Step 2: Loop active levels; under SelfGravity run three-phase non-blocking MPI
//           passes for particle-mass deposition and sibling/parent sync, mask cells
//           covered by finer levels (< RegionLevel), and extract per-grid lists.
//   Step 3: Open OAPD.log (if writable), create each category HDF5 file, flatten
//           linked per-grid lists into contiguous FullList arrays, and write datasets.
//   Step 4: Release all per-grid ListOfParticles nodes and close OAPD.log.
//
// MPI & Error Handling: Three-phase POST_RECEIVE / SEND / ReceiveHandler passes avoid
// deadlocks and cross-grid message interference when NumberOfProcessors > 1. HDF5 I/O
// errors terminate immediately via my_exit(EXIT_FAILURE).
int OutputAsParticleData(TopGridData &MetaData, LevelHierarchyEntry *LevelArray[],
                         int RegionStart[], int RegionEnd[], FLOAT RegionStartCoordinate[],
                         FLOAT RegionEndCoordinate[], int RegionLevel, const char *OutputFileName) {
  int i, j, k, dim, level, part, TotalRefineBy = 1;
  Real TempCellWidth, BaseRadius;
  FLOAT RegionLeft[MAX_DIMENSION], RegionRight[MAX_DIMENSION];

  FILE *log_fptr;

  hid_t file_id, dset_id;
  hid_t float_type_id;
  hid_t file_type_id;
  hid_t file_dsp_id, mem_dsp_id;

  herr_t h5_status;
  herr_t h5_error = -1;

  hsize_t Slab_Dims[2];
  int Slab_Rank;
  hsize_t mem_stride, mem_count;
  hsize_t file_stride[2], file_count[2];

  hsize_t mem_offset;
  hsize_t file_offset[2];

  const char *dset_name;

  int io_log = 1;

  // Step 1: Select HDF5 float/file datatypes matching sizeof(float) and resolve
  // RegionLevel cell-index and code-unit coordinate bounds.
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

  /* Set the Cell width of the root grid. */

  BaseRadius = (DomainRightEdge[0] - DomainLeftEdge[0]) / Real(MetaData.TopGridDims[0]);

  /* If undefined, set parameters. */

  if (RegionLevel == INT_UNDEFINED)
    RegionLevel = 0;

  for (level = 0; level < RegionLevel; level++)
    TotalRefineBy *= RefineBy;

  for (dim = 0; dim < MetaData.TopGridRank; dim++) {
    /* If the start/end coordinate have been set, use them to set the
       indexes. */

    TempCellWidth = (DomainRightEdge[dim] - DomainLeftEdge[dim]) /
                    Real(MetaData.TopGridDims[dim] * TotalRefineBy);

    if (RegionStartCoordinate[dim] != FLOAT_UNDEFINED)
      RegionStart[dim] =
          enzo::nint((RegionStartCoordinate[dim] - DomainLeftEdge[dim]) / TempCellWidth);

    if (RegionEndCoordinate[dim] != FLOAT_UNDEFINED)
      RegionEnd[dim] =
          enzo::nint((RegionEndCoordinate[dim] - DomainLeftEdge[dim]) / TempCellWidth) - 1;

    /* If start/end indexes haven't been set, then set some default
       values. */

    if (RegionStart[dim] == INT_UNDEFINED)
      RegionStart[dim] = 0;
    if (RegionEnd[dim] == INT_UNDEFINED)
      RegionEnd[dim] = MetaData.TopGridDims[dim] * TotalRefineBy - 1;

    /* Find the position (this is the same as RegionStart/EndCoordinate
       if they are set). */

    RegionLeft[dim] = DomainLeftEdge[dim] + (DomainRightEdge[dim] - DomainLeftEdge[dim]) *
                                                FLOAT(RegionStart[dim]) /
                                                FLOAT(MetaData.TopGridDims[dim] * TotalRefineBy);

    RegionRight[dim] = DomainLeftEdge[dim] + (DomainRightEdge[dim] - DomainLeftEdge[dim]) *
                                                 FLOAT(RegionEnd[dim] + 1) /
                                                 FLOAT(MetaData.TopGridDims[dim] * TotalRefineBy);
  }

  if (debug)
    enzo::print("OutputAsParticleData: Left = {} {} {}   Right = {} {} {}\n",
                enzo::full_prec(RegionLeft[0]), enzo::full_prec(RegionLeft[1]),
                enzo::full_prec(RegionLeft[2]), enzo::full_prec(RegionRight[0]),
                enzo::full_prec(RegionRight[1]), enzo::full_prec(RegionRight[2]));

  /* Error check. */

  /* Initialize Particle List info (3 output categories: .gas, .dm, .star). */

  constexpr int kNumOutputParticleCategories = 3;
  ListOfParticles *ListOfParticlesHead[kNumOutputParticleCategories];
  int TotalNumberOfParticles[kNumOutputParticleCategories];
  for (i = 0; i < kNumOutputParticleCategories; i++) {
    ListOfParticlesHead[i] = NULL;
    TotalNumberOfParticles[i] = 0;
  }

  /* --------------------------------------------------------------- */
  /* Loop over all the levels */

  // Step 2: Walk active hierarchy levels, sync SelfGravity particle mass fields, mask
  // cells covered by finer levels, and collect per-grid particle lists.
  for (level = 0; level < MAX_DEPTH_OF_HIERARCHY; level++) {
    if (LevelArray[level] == NULL) {
      continue;
    }

    /* If SelfGravity, compute all particle mass fields via level-wide 3-phase non-blocking passes. */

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

      // Phase 2: Exchange overlapping sibling particle-mass ghost zones on this level.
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

      // Phase 3: Deposit finer-level particles into parent GRAVITATING_MASS_FIELD_PARTICLES
      // so coarse/fine boundaries hold consistent particle masses during extraction.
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

    /* Local per-grid extraction pass on this level. */

    Temp = LevelArray[level];
    while (Temp != NULL) {
      for (i = 0; i < kNumOutputParticleCategories; i++) {
        ListOfParticles *TempList = ListOfParticlesHead[i];
        ListOfParticlesHead[i] = new ListOfParticles{};
        ListOfParticlesHead[i]->NextList = TempList;
      }

      /* Initialize the UNDER_SUBGRID_FIELD for this grid. */

      Temp->GridData->ZeroSolutionUnderSubgrid(NULL, ZERO_UNDER_SUBGRID_FIELD);

      LevelHierarchyEntry *Temp2 = LevelArray[level + 1];
      if (level < RegionLevel)
        while (Temp2 != NULL) {
          Temp->GridData->ZeroSolutionUnderSubgrid(Temp2->GridData, ZERO_UNDER_SUBGRID_FIELD);
          Temp2 = Temp2->NextGridThisLevel;
        }

      Temp->GridData->OutputAsParticleData(RegionLeft, RegionRight, ListOfParticlesHead,
                                           BaseRadius);

      for (i = 0; i < kNumOutputParticleCategories; i++)
        TotalNumberOfParticles[i] += ListOfParticlesHead[i]->NumberOfParticles;

      Temp = Temp->NextGridThisLevel;
    }  // end loop over grids
  }  // end loop over levels

  /* Write out the particles. */

  if (debug) {
    enzo::print("TotalNumberOfParticles = {} {} {}\n", TotalNumberOfParticles[0],
                TotalNumberOfParticles[1], TotalNumberOfParticles[2]);
    enzo::print("Writing particle data to {}.\n", OutputFileName);
  }

  // Step 3: Open OAPD.log and write each category (.gas, .dm, .star) HDF5 file by
  // flattening per-grid lists into contiguous FullList buffers.
  log_fptr = fopen("OAPD.log", "a");
  if (log_fptr == NULL) {
    io_log = 0;
  }

  for (i = 0; i < kNumOutputParticleCategories; i++) {
    char FileName[MAX_LINE_LENGTH];
    enzo::copy_str(FileName, OutputFileName);

    if (i == 0)
      enzo::append_str(FileName, ".gas");
    if (i == 1)
      enzo::append_str(FileName, ".dm");
    if (i == 2)
      enzo::append_str(FileName, ".star");

    if (io_log)
      enzo::print(log_fptr, "H5Fcreate with Name = {}\n", FileName);

    file_id = H5Fcreate(FileName, H5F_ACC_TRUNC, H5P_DEFAULT, H5P_DEFAULT);
    if (io_log)
      enzo::print(log_fptr, "H5Fcreate id: {}\n", file_id);
    if (file_id == h5_error) {
      my_exit(EXIT_FAILURE);
    }

    if (TotalNumberOfParticles[i] > 0) {
      /* Allocate a field for these particles. */

      ListOfParticles FullList;
      FullList.ParticleIndex = NULL;
      FullList.NumberOfValues = ListOfParticlesHead[i]->NumberOfValues;
      if (debug)
        enzo::print("NumberOfValues[{}] = {}\n", i, FullList.NumberOfValues);
      for (dim = 0; dim < MetaData.TopGridRank; dim++) {
        FullList.ParticlePosition[dim] = new Real[TotalNumberOfParticles[i]];
        FullList.ParticleVelocity[dim] = new Real[TotalNumberOfParticles[i]];
      }
      FullList.ParticleRadius = new Real[TotalNumberOfParticles[i]];
      for (j = 0; j < FullList.NumberOfValues; j++)
        FullList.ParticleValue[j] = new Real[TotalNumberOfParticles[i]];
      if (i >= 1)
        FullList.ParticleIndex = new PINT[TotalNumberOfParticles[i]];

      /* Copy grid lists into the full list. */

      ListOfParticles *Temp = ListOfParticlesHead[i];
      int count = 0;
      while (Temp != NULL) {
        //     printf("i=%" ISYM" part=%" ISYM" count=%" ISYM"\n", i, Temp->NumberOfParticles, count);
        for (dim = 0; dim < MetaData.TopGridRank; dim++)
          for (part = 0; part < Temp->NumberOfParticles; part++) {
            FullList.ParticlePosition[dim][count + part] = Temp->ParticlePosition[dim][part];
            FullList.ParticleVelocity[dim][count + part] = Temp->ParticleVelocity[dim][part];
          }
        for (part = 0; part < Temp->NumberOfParticles; part++)
          FullList.ParticleRadius[count + part] = Temp->ParticleRadius[part];
        for (j = 0; j < FullList.NumberOfValues; j++)
          for (part = 0; part < Temp->NumberOfParticles; part++)
            FullList.ParticleValue[j][count + part] = Temp->ParticleValue[j][part];
        if (i >= 1)
          for (part = 0; part < Temp->NumberOfParticles; part++)
            FullList.ParticleIndex[count + part] = Temp->ParticleIndex[part];

        count += Temp->NumberOfParticles;
        Temp = Temp->NextList;
      }

      /* Set dimensions of HDF field */

      Slab_Rank = 2;
      Slab_Dims[0] = MetaData.TopGridRank;
      Slab_Dims[1] = TotalNumberOfParticles[i];

      file_dsp_id = H5Screate_simple((std::int32_t)Slab_Rank, Slab_Dims, NULL);
      if (io_log)
        enzo::print(log_fptr, "H5Screate file_dsp_id: {}\n", file_dsp_id);
      if (file_dsp_id == h5_error) {
        my_exit(EXIT_FAILURE);
      }

      file_stride[0] = 1;  // contiguous elements
      file_count[0] = 1;   // one component per call
      file_offset[0] = 0;  // component Part of Npart

      // Data in memory is considered 1D, stride 1, with zero offset

      mem_stride = 1;            // contiguous elements
      mem_count = Slab_Dims[1];  // number of elements in field
      mem_offset = 0;            // zero offset in buffer

      // 1D memory model

      mem_dsp_id = H5Screate_simple((std::int32_t)1, &Slab_Dims[1], NULL);
      if (io_log)
        enzo::print(log_fptr, "H5Screate mem_dsp_id: {}\n", mem_dsp_id);
      if (mem_dsp_id == h5_error) {
        my_exit(EXIT_FAILURE);
      }

      h5_status = H5Sselect_hyperslab(mem_dsp_id, H5S_SELECT_SET, &mem_offset, &mem_stride,
                                      &mem_count, NULL);
      if (io_log)
        enzo::print(log_fptr, "H5Sselect mem slab: {}\n", h5_status);
      if (h5_status == h5_error) {
        my_exit(EXIT_FAILURE);
      }

      /* Create buffer. */

      float *buffer = new float[TotalNumberOfParticles[i]];

      /* Write positions to HDF file. */

      dset_name = "ParticlePosition";

      if (io_log)
        enzo::print(log_fptr, "H5Dcreate with Name = {}\n", dset_name);

      dset_id = H5Dcreate(file_id, dset_name, file_type_id, file_dsp_id, H5P_DEFAULT);
      if (io_log)
        enzo::print(log_fptr, "H5Dcreate id: {}\n", dset_id);
      if (dset_id == h5_error) {
        my_exit(EXIT_FAILURE);
      }

      WriteStringAttr(dset_id, "Label", "xyz_position", log_fptr);
      WriteStringAttr(dset_id, "Units", "none", log_fptr);
      WriteStringAttr(dset_id, "Format", "e10.3", log_fptr);
      WriteStringAttr(dset_id, "Geometry", "none", log_fptr);

      for (j = 0; j < MetaData.TopGridRank; j++) {
        for (k = 0; k < TotalNumberOfParticles[i]; k++)
          buffer[k] = FullList.ParticlePosition[j][k];

        file_stride[1] = 1;
        file_count[1] = TotalNumberOfParticles[i];
        file_offset[1] = 0;

        file_offset[0] = j;

        h5_status = H5Sselect_hyperslab(file_dsp_id, H5S_SELECT_SET, file_offset, file_stride,
                                        file_count, NULL);
        if (io_log)
          enzo::print(log_fptr, "H5Sselect file slab: {}\n", h5_status);
        if (h5_status == h5_error) {
          my_exit(EXIT_FAILURE);
        }

        h5_status =
            H5Dwrite(dset_id, float_type_id, mem_dsp_id, file_dsp_id, H5P_DEFAULT, (void *)buffer);
        if (io_log)
          enzo::print(log_fptr, "H5Dwrite: {}\n", h5_status);
        if (h5_status == h5_error) {
          my_exit(EXIT_FAILURE);
        }

        /* HDF5 problem
        if (j == 0)
        {
          WriteStringAttr(dset_id, "Label", "x_position", log_fptr);
          WriteStringAttr(dset_id, "Units", "none", log_fptr);
          WriteStringAttr(dset_id, "Format", "e10.3", log_fptr);
          WriteStringAttr(dset_id, "Geometry", "none", log_fptr);
        }
 
        if (j == 1)
        {
          WriteStringAttr(dset_id, "Label", "y_position", log_fptr);
          WriteStringAttr(dset_id, "Units", "none", log_fptr);
          WriteStringAttr(dset_id, "Format", "e10.3", log_fptr);
          WriteStringAttr(dset_id, "Geometry", "none", log_fptr);
        }
 
        if (j == 2)
        {
          WriteStringAttr(dset_id, "Label", "z_position", log_fptr);
          WriteStringAttr(dset_id, "Units", "none", log_fptr);
          WriteStringAttr(dset_id, "Format", "e10.3", log_fptr);
          WriteStringAttr(dset_id, "Geometry", "none", log_fptr);
        }
*/
      }

      h5_status = H5Dclose(dset_id);
      if (io_log)
        enzo::print(log_fptr, "H5Dclose: {}\n", h5_status);
      if (h5_status == h5_error) {
        my_exit(EXIT_FAILURE);
      }

      h5_status = H5Sclose(file_dsp_id);
      if (io_log)
        enzo::print(log_fptr, "H5Sclose: {}\n", h5_status);
      if (h5_status == h5_error) {
        my_exit(EXIT_FAILURE);
      }

      /* write velocities (note replication in baryons), sigh. */

      dset_name = "ParticleVelocity";

      Slab_Dims[0] = MetaData.TopGridRank;

      file_dsp_id = H5Screate_simple((std::int32_t)Slab_Rank, Slab_Dims, NULL);
      if (io_log)
        enzo::print(log_fptr, "H5Screate file_dsp_id: {}\n", file_dsp_id);
      if (file_dsp_id == h5_error) {
        my_exit(EXIT_FAILURE);
      }

      if (io_log)
        enzo::print(log_fptr, "H5Dcreate with Name = {}\n", dset_name);

      dset_id = H5Dcreate(file_id, dset_name, file_type_id, file_dsp_id, H5P_DEFAULT);
      if (io_log)
        enzo::print(log_fptr, "H5Dcreate id: {}\n", dset_id);
      if (dset_id == h5_error) {
        my_exit(EXIT_FAILURE);
      }

      WriteStringAttr(dset_id, "Label", "xyz_velocity", log_fptr);
      WriteStringAttr(dset_id, "Units", "km/s", log_fptr);
      WriteStringAttr(dset_id, "Format", "e10.3", log_fptr);
      WriteStringAttr(dset_id, "Geometry", "none", log_fptr);

      // Stage each velocity component into the 1D float buffer and write row j of
      // [TopGridRank, Npart] via a 1D-to-2D HDF5 hyperslab selection.
      for (j = 0; j < MetaData.TopGridRank; j++) {
        for (k = 0; k < TotalNumberOfParticles[i]; k++)
          buffer[k] = FullList.ParticleVelocity[j][k];

        file_stride[1] = 1;
        file_count[1] = TotalNumberOfParticles[i];
        file_offset[1] = 0;

        file_offset[0] = j;

        h5_status = H5Sselect_hyperslab(file_dsp_id, H5S_SELECT_SET, file_offset, file_stride,
                                        file_count, NULL);
        if (io_log)
          enzo::print(log_fptr, "H5Sselect file slab: {}\n", h5_status);
        if (h5_status == h5_error) {
          my_exit(EXIT_FAILURE);
        }

        h5_status =
            H5Dwrite(dset_id, float_type_id, mem_dsp_id, file_dsp_id, H5P_DEFAULT, (void *)buffer);
        if (io_log)
          enzo::print(log_fptr, "H5Dwrite: {}\n", h5_status);
        if (h5_status == h5_error) {
          my_exit(EXIT_FAILURE);
        }

        /* HDF5 problem
        if (j == 0)
        {
          WriteStringAttr(dset_id, "Label", "x_velocity", log_fptr);
          WriteStringAttr(dset_id, "Units", "km/s", log_fptr);
          WriteStringAttr(dset_id, "Format", "e10.3", log_fptr);
          WriteStringAttr(dset_id, "Geometry", "none", log_fptr);
        }
 
        if (j == 1)
        {
          WriteStringAttr(dset_id, "Label", "y_velocity", log_fptr);
          WriteStringAttr(dset_id, "Units", "km/s", log_fptr);
          WriteStringAttr(dset_id, "Format", "e10.3", log_fptr);
          WriteStringAttr(dset_id, "Geometry", "none", log_fptr);
        }
 
        if (j == 2)
        {
          WriteStringAttr(dset_id, "Label", "z_velocity", log_fptr);
          WriteStringAttr(dset_id, "Units", "km/s", log_fptr);
          WriteStringAttr(dset_id, "Format", "e10.3", log_fptr);
          WriteStringAttr(dset_id, "Geometry", "none", log_fptr);
        }
*/
      }

      h5_status = H5Dclose(dset_id);
      if (io_log)
        enzo::print(log_fptr, "H5Dclose: {}\n", h5_status);
      if (h5_status == h5_error) {
        my_exit(EXIT_FAILURE);
      }

      h5_status = H5Sclose(file_dsp_id);
      if (io_log)
        enzo::print(log_fptr, "H5Sclose: {}\n", h5_status);
      if (h5_status == h5_error) {
        my_exit(EXIT_FAILURE);
      }

      /* write radius. */

      dset_name = "ParticleRadius";

      Slab_Dims[0] = 1;

      file_dsp_id = H5Screate_simple((std::int32_t)Slab_Rank, Slab_Dims, NULL);
      if (io_log)
        enzo::print(log_fptr, "H5Screate file_dsp_id: {}\n", file_dsp_id);
      if (file_dsp_id == h5_error) {
        my_exit(EXIT_FAILURE);
      }

      if (io_log)
        enzo::print(log_fptr, "H5Dcreate with Name = {}\n", dset_name);

      dset_id = H5Dcreate(file_id, dset_name, file_type_id, file_dsp_id, H5P_DEFAULT);
      if (io_log)
        enzo::print(log_fptr, "H5Dcreate id: {}\n", dset_id);
      if (dset_id == h5_error) {
        my_exit(EXIT_FAILURE);
      }

      WriteStringAttr(dset_id, "Label", "radius", log_fptr);
      WriteStringAttr(dset_id, "Units", "box", log_fptr);
      WriteStringAttr(dset_id, "Format", "e10.3", log_fptr);
      WriteStringAttr(dset_id, "Geometry", "none", log_fptr);

      // Stage ParticleRadius (box units) into row 0 of [1, Npart] using the shared
      // 1D memory dataspace `mem_dsp_id`.
      for (k = 0; k < TotalNumberOfParticles[i]; k++)
        buffer[k] = FullList.ParticleRadius[k];

      file_stride[1] = 1;
      file_count[1] = TotalNumberOfParticles[i];
      file_offset[1] = 0;

      file_offset[0] = 0;

      h5_status = H5Sselect_hyperslab(file_dsp_id, H5S_SELECT_SET, file_offset, file_stride,
                                      file_count, NULL);
      if (io_log)
        enzo::print(log_fptr, "H5Sselect file slab: {}\n", h5_status);
      if (h5_status == h5_error) {
        my_exit(EXIT_FAILURE);
      }

      h5_status =
          H5Dwrite(dset_id, float_type_id, mem_dsp_id, file_dsp_id, H5P_DEFAULT, (void *)buffer);
      if (io_log)
        enzo::print(log_fptr, "H5Dwrite: {}\n", h5_status);
      if (h5_status == h5_error) {
        my_exit(EXIT_FAILURE);
      }

      h5_status = H5Dclose(dset_id);
      if (io_log)
        enzo::print(log_fptr, "H5Dclose: {}\n", h5_status);
      if (h5_status == h5_error) {
        my_exit(EXIT_FAILURE);
      }

      h5_status = H5Sclose(file_dsp_id);
      if (io_log)
        enzo::print(log_fptr, "H5Sclose: {}\n", h5_status);
      if (h5_status == h5_error) {
        my_exit(EXIT_FAILURE);
      }

      /* write other values. */

      if (io_log)
        enzo::print(log_fptr, "FullList.NumberOfValues {}\n", FullList.NumberOfValues);

      if (FullList.NumberOfValues > 0) {
        dset_name = "ParticleValue";

        Slab_Dims[0] = FullList.NumberOfValues;

        file_dsp_id = H5Screate_simple((std::int32_t)Slab_Rank, Slab_Dims, NULL);
        if (io_log)
          enzo::print(log_fptr, "H5Screate file_dsp_id: {}\n", file_dsp_id);
        if (file_dsp_id == h5_error) {
          my_exit(EXIT_FAILURE);
        }

        if (io_log)
          enzo::print(log_fptr, "H5Dcreate with Name = {}\n", dset_name);

        dset_id = H5Dcreate(file_id, dset_name, file_type_id, file_dsp_id, H5P_DEFAULT);
        if (io_log)
          enzo::print(log_fptr, "H5Dcreate id: {}\n", dset_id);
        if (dset_id == h5_error) {
          my_exit(EXIT_FAILURE);
        }

        /* Can't do this like HDF4 */

        WriteStringAttr(dset_id, "Label", "other values", log_fptr);
        WriteStringAttr(dset_id, "Units", "none", log_fptr);
        WriteStringAttr(dset_id, "Format", "e10.3", log_fptr);
        WriteStringAttr(dset_id, "Geometry", "none", log_fptr);

        for (j = 0; j < FullList.NumberOfValues; j++) {
          for (k = 0; k < TotalNumberOfParticles[i]; k++)
            buffer[k] = FullList.ParticleValue[j][k];

          file_stride[1] = 1;
          file_count[1] = TotalNumberOfParticles[i];
          file_offset[1] = 0;

          file_offset[0] = j;

          h5_status = H5Sselect_hyperslab(file_dsp_id, H5S_SELECT_SET, file_offset, file_stride,
                                          file_count, NULL);
          if (io_log)
            enzo::print(log_fptr, "H5Sselect file slab: {}\n", h5_status);
          if (h5_status == h5_error) {
            my_exit(EXIT_FAILURE);
          }

          h5_status = H5Dwrite(dset_id, float_type_id, mem_dsp_id, file_dsp_id, H5P_DEFAULT,
                               (void *)buffer);
          if (io_log)
            enzo::print(log_fptr, "H5Dwrite: {}\n", h5_status);
          if (h5_status == h5_error) {
            my_exit(EXIT_FAILURE);
          }

          /* HDF5 problem
        if (i == 0 && j == 0)
        {
          WriteStringAttr(dset_id, "Label", "baryon mass", log_fptr);
          WriteStringAttr(dset_id, "Units", "Msolar", log_fptr);
          WriteStringAttr(dset_id, "Format", "none", log_fptr);
          WriteStringAttr(dset_id, "Geometry", "none", log_fptr);
        }
 
        if (i == 0 && j == 1)
        {
          WriteStringAttr(dset_id, "Label", "baryon density", log_fptr);
          WriteStringAttr(dset_id, "Units", "mean", log_fptr);
          WriteStringAttr(dset_id, "Format", "none", log_fptr);
          WriteStringAttr(dset_id, "Geometry", "none", log_fptr);
        }
 
        if (i == 0 && j == 2)
        {
          WriteStringAttr(dset_id, "Label", "temperature", log_fptr);
          WriteStringAttr(dset_id, "Units", "K", log_fptr);
          WriteStringAttr(dset_id, "Format", "none", log_fptr);
          WriteStringAttr(dset_id, "Geometry", "none", log_fptr);
        }
 
        if (i >= 1 && j == 0)
        {
          WriteStringAttr(dset_id, "Label", "dm mass", log_fptr);
          WriteStringAttr(dset_id, "Units", "Msolar", log_fptr);
          WriteStringAttr(dset_id, "Format", "none", log_fptr);
          WriteStringAttr(dset_id, "Geometry", "none", log_fptr);
        }
 
        if (i >= 1 && j == 1)
        {
          WriteStringAttr(dset_id, "Label", "dm density", log_fptr);
          WriteStringAttr(dset_id, "Units", "mean", log_fptr);
          WriteStringAttr(dset_id, "Format", "none", log_fptr);
          WriteStringAttr(dset_id, "Geometry", "none", log_fptr);
        }
*/
        }

        h5_status = H5Dclose(dset_id);
        if (io_log)
          enzo::print(log_fptr, "H5Dclose: {}\n", h5_status);
        if (h5_status == h5_error) {
          my_exit(EXIT_FAILURE);
        }

        h5_status = H5Sclose(file_dsp_id);
        if (io_log)
          enzo::print(log_fptr, "H5Sclose: {}\n", h5_status);
        if (h5_status == h5_error) {
          my_exit(EXIT_FAILURE);
        }
      }

      /* write particle index. */

      // Persist 64-bit PINT particle IDs for DM and star categories (i >= 1) only;
      // writes directly from FullList.ParticleIndex without the float staging buffer.
      if (i >= 1) {
        dset_name = "ParticleIndex";

        Slab_Dims[0] = 1;

        file_dsp_id = H5Screate_simple((std::int32_t)Slab_Rank, Slab_Dims, NULL);
        if (io_log)
          enzo::print(log_fptr, "H5Screate file_dsp_id: {}\n", file_dsp_id);
        if (file_dsp_id == h5_error) {
          my_exit(EXIT_FAILURE);
        }

        if (io_log)
          enzo::print(log_fptr, "H5Dcreate with Name = {}\n", dset_name);

        dset_id =
            H5Dcreate(file_id, dset_name, enzo::hdf5_file_type<PINT>(), file_dsp_id, H5P_DEFAULT);
        if (io_log)
          enzo::print(log_fptr, "H5Dcreate id: {}\n", dset_id);
        if (dset_id == h5_error) {
          my_exit(EXIT_FAILURE);
        }

        WriteStringAttr(dset_id, "Label", "particle_index", log_fptr);
        WriteStringAttr(dset_id, "Units", "none", log_fptr);
        WriteStringAttr(dset_id, "Format", "none", log_fptr);
        WriteStringAttr(dset_id, "Geometry", "none", log_fptr);

        // Select row 0 of [1, Npart] and write native PINT IDs directly.
        file_stride[1] = 1;
        file_count[1] = TotalNumberOfParticles[i];
        file_offset[1] = 0;

        file_offset[0] = 0;

        h5_status = H5Sselect_hyperslab(file_dsp_id, H5S_SELECT_SET, file_offset, file_stride,
                                        file_count, NULL);
        if (io_log)
          enzo::print(log_fptr, "H5Sselect file slab: {}\n", h5_status);
        if (h5_status == h5_error) {
          my_exit(EXIT_FAILURE);
        }

        h5_status = H5Dwrite(dset_id, enzo::hdf5_mem_type<PINT>(), mem_dsp_id, file_dsp_id,
                             H5P_DEFAULT, (void *)FullList.ParticleIndex);
        if (io_log)
          enzo::print(log_fptr, "H5Dwrite: {}\n", h5_status);
        if (h5_status == h5_error) {
          my_exit(EXIT_FAILURE);
        }

        h5_status = H5Dclose(dset_id);
        if (io_log)
          enzo::print(log_fptr, "H5Dclose: {}\n", h5_status);
        if (h5_status == h5_error) {
          my_exit(EXIT_FAILURE);
        }

        h5_status = H5Sclose(file_dsp_id);
        if (io_log)
          enzo::print(log_fptr, "H5Sclose: {}\n", h5_status);
        if (h5_status == h5_error) {
          my_exit(EXIT_FAILURE);
        }
      }

      // Release the shared 1D memory dataspace, float staging buffer, and concatenated
      // FullList arrays once all datasets for this category are written.
      h5_status = H5Sclose(mem_dsp_id);
      if (io_log)
        enzo::print(log_fptr, "H5Sclose: {}\n", h5_status);
      if (h5_status == h5_error) {
        my_exit(EXIT_FAILURE);
      }

      delete[] buffer;
      for (dim = 0; dim < MetaData.TopGridRank; dim++) {
        delete[] FullList.ParticlePosition[dim];
        delete[] FullList.ParticleVelocity[dim];
      }
      delete[] FullList.ParticleRadius;
      for (j = 0; j < FullList.NumberOfValues; j++) {
        delete[] FullList.ParticleValue[j];
      }
      delete[] FullList.ParticleIndex;

    }  // end: if (TotalNumberOfParticles[i] > 0)

    h5_status = H5Fclose(file_id);
    if (io_log)
      enzo::print(log_fptr, "H5Fclose: {}\n", h5_status);
    if (h5_status == h5_error) {
      my_exit(EXIT_FAILURE);
    }

  }  // end: loop over dark matter/baryon particle lists

  // Step 4: Free all temporary per-grid ListOfParticles nodes across all categories.
  for (i = 0; i < kNumOutputParticleCategories; i++) {
    ListOfParticles *Temp = ListOfParticlesHead[i];
    while (Temp != NULL) {
      ListOfParticles *Next = Temp->NextList;
      for (dim = 0; dim < MetaData.TopGridRank; dim++) {
        delete[] Temp->ParticlePosition[dim];
        delete[] Temp->ParticleVelocity[dim];
      }
      delete[] Temp->ParticleRadius;
      for (j = 0; j < Temp->NumberOfValues; j++) {
        delete[] Temp->ParticleValue[j];
      }
      delete[] Temp->ParticleIndex;
      delete Temp;
      Temp = Next;
    }
    ListOfParticlesHead[i] = NULL;
  }

  if (log_fptr != NULL) {
    fclose(log_fptr);
  }

  return SUCCESS;
}
