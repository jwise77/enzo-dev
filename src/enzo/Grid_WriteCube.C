/***********************************************************************
/
/  GRID CLASS (WRITE OUT UNIGRID DATA CUBES)
/
/  written by: Robert Harkness
/  date:       August, 2004
/  modified1:  Robert Harkness
/              May, 2008
/
/  PURPOSE:
/
************************************************************************/

#ifdef USE_MPI
#include <mpi.h>
#endif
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
#include "CommunicationUtilities.h"

void my_exit(int status);

// HDF5 function prototypes

// function prototypes

int FindCube(const char *cube_name);
int WriteStringAttr(hid_t dset_id, const char *Alabel, const char *String, FILE *log_fptr);

//
// Purpose: Write requested unigrid baryon fields, derived Temperature and
//   Dark_Matter_Density cubes, and 1D particle datasets into per-field HDF5
//   files (`<base_name>.<field>`), optionally logging to `.cubelog<grid_id>`.
//
// Inputs/outputs:
//   base_name             - output path prefix for cube and log files.
//   grid_id               - 1-based grid index; > 1 probes existing baryon cubes.
//   TGdims[3]             - global top-grid dimensions defining 3D dataset shape.
//   TotalParticlesOnLevel - total level particle count if >= 0; else summed via MPI.
//   ParticleOffsetOnLevel - 0-based 1D particle hyperslab offset for this grid.
//   Units: baryon, DM-density, velocity, mass, and attribute arrays are cast to
//   32-bit float in code units; Temperature is in K (comoving runs only);
//   ParticlePosition keeps FLOAT precision (128-bit downcast to double for HDF5).
//
// Algorithm steps:
//   Step 1: Map float/FLOAT sizes to HDF5 types, pad dims to 3D, resolve particle counts.
//   Step 2: Project GridLeftEdge onto top-grid offsets and size the active buffer.
//   Step 3: Write requested BaryonField cubes via hyperslab selection.
//   Step 4: Write derived Temperature (comoving) and Dark_Matter_Density cubes.
//   Step 5: Sort particles by ID and append requested 1D particle datasets.
//
// Residency/MPI: Collective barriers synchronize phases across ranks, while only
//   the owning rank (MyProcessorNumber == ProcessorNumber) pulls fields to host
//   (`kAllFields`, `kReadOnly`) and executes independent HDF5 I/O.
int grid::WriteCube(char *base_name, int grid_id, int TGdims[], int TotalParticlesOnLevel,
                    int ParticleOffsetOnLevel) {
  int i, j, k, dim, field, size, ActiveDim[MAX_DIMENSION], output_cube = -1, ndims;
  int gridsize[3] = {0, 0, 0}, StartIndex[3] = {0, 0, 0};
  int TCount = 0, local_part_count = 0, local_part_offset = 0;

  float *temp = nullptr;
  int *tempint = nullptr;
  PINT *tempPINT = nullptr;

  FILE *log_fptr = nullptr;

  // HDF5 identifiers, hyperslab geometry, and output file/dataset name buffers.
  hid_t file_id = -1, dset_id = -1;
  hid_t float_type_id = -1, FLOAT_type_id = -1;
  hid_t file_type_id = -1, FILE_type_id = -1;
  hid_t mem_type_id = -1;
  hid_t mem_dsp_id = -1, file_dsp_id = -1;

  hsize_t OutDim[MAX_DIMENSION], InDim[MAX_DIMENSION];
  hsize_t dbuff_size = 1, m_size = 0, l_size = 0;
  hsize_t mem_stride = 1, mem_count = 0;
  hsize_t m_file_stride = 1, m_file_count = 0;
  hsize_t file_stride[3], file_count[3];
  hsize_t cube_stride[3], cube_count[3];
  hsize_t mem_offset = 0, m_file_offset = 0;
  hsize_t file_offset[3], cube_offset[3];

  herr_t h5_status;
  const herr_t h5_error = -1;

  Coord Left[3];
  const Coord eps = Coord(1.0e-6);

  char id[16], FieldName[MAX_LINE_LENGTH], GlueFile[MAX_LINE_LENGTH], PartName[MAX_LINE_LENGTH],
      LogName[MAX_LINE_LENGTH];

  const char *ParticlePositionLabel[] = {"particle_position_x", "particle_position_y",
                                         "particle_position_z"};
  const char *ParticleVelocityLabel[] = {"particle_velocity_x", "particle_velocity_y",
                                         "particle_velocity_z"};

#ifdef WINDS
  const char *ParticleAttributeLabel[] = {
      "creation_time",  "dynamical_time", "metallicity_fraction", "particle_jet_x",
      "particle_jet_y", "particle_jet_z", "typeia_fraction"};
#else
  const char *ParticleAttributeLabel[] = {"creation_time", "dynamical_time", "metallicity_fraction",
                                          "typeia_fraction"};
#endif
#ifdef IO_LOG
  int io_log = 1;
#else
  int io_log = 0;
#endif

  // Step 1: Map native float and FLOAT widths to HDF5 memory/file datatypes.

  int ii = sizeof(float);

  switch (ii) {
    case 4:
      mem_type_id = enzo::hdf5_mem_type<float>();
      float_type_id = enzo::hdf5_mem_type<float>();
      file_type_id = enzo::hdf5_file_type<float>();
      break;

    case 8:
      mem_type_id = enzo::hdf5_mem_type<double>();
      float_type_id = enzo::hdf5_mem_type<double>();
      file_type_id = enzo::hdf5_file_type<double>();
      break;

    default:
      mem_type_id = enzo::hdf5_mem_type<float>();
      float_type_id = enzo::hdf5_mem_type<float>();
      file_type_id = enzo::hdf5_file_type<float>();
  }

  int jj = sizeof(FLOAT);

  switch (jj) {
    case 4:
      FLOAT_type_id = enzo::hdf5_mem_type<float>();
      FILE_type_id = enzo::hdf5_file_type<float>();
      break;

    case 8:
      FLOAT_type_id = enzo::hdf5_mem_type<double>();
      FILE_type_id = enzo::hdf5_file_type<double>();
      break;

    case 16:
      // 128-bit ParticlePosition is explicitly downcast to double[] before H5Dwrite.
      FLOAT_type_id = enzo::hdf5_mem_type<double>();
      FILE_type_id = enzo::hdf5_file_type<double>();
      break;

    default:
      enzo::print(stderr, "INCORRECT FLOAT DEFINITION\n");
  }

  // Make sure quantities defined at least for 3d

  for (dim = GridRank; dim < 3; dim++) {
    GridDimension[dim] = 1;
    GridStartIndex[dim] = 0;
    GridEndIndex[dim] = 0;
  }

  for (dim = 0; dim < 3; dim++)
    ActiveDim[dim] = GridEndIndex[dim] - GridStartIndex[dim] + 1;

  ndims = GridRank;

  if (MyProcessorNumber == ProcessorNumber) {
    this->RequireOnHost(enzo::target::kAllFields, enzo::target::AccessMode::kReadOnly);
    enzo::format_to_buf(id, 16, "{:04d}", grid_id);

    enzo::copy_str(LogName, base_name);
    enzo::append_str(LogName, ".cubelog");
    enzo::append_str(LogName, id);

    if (io_log) {
      log_fptr = fopen(LogName, "a");
      if (log_fptr == nullptr) {
        io_log = 0;
      } else {
        enzo::print(log_fptr, "Grid_WriteCube\n");
        enzo::print(log_fptr, "  ID {}  {}\n", grid_id, id);
        enzo::print(log_fptr, "  BASE {}\n", base_name);
        enzo::print(log_fptr, "  Left  {:12.4f}  {:12.4f}  {:12.4f}\n", GridLeftEdge[0],
                    GridLeftEdge[1], GridLeftEdge[2]);
        enzo::print(log_fptr, "  Right {:12.4f}  {:12.4f}  {:12.4f}\n", GridRightEdge[0],
                    GridRightEdge[1], GridRightEdge[2]);
      }
    }
  }

  // Resolve total particle count and this grid's 1D file offset (collective if < 0).
  local_part_count = (MyProcessorNumber == ProcessorNumber) ? NumberOfParticles : 0;
  if (TotalParticlesOnLevel >= 0) {
    TCount = TotalParticlesOnLevel;
    local_part_offset = ParticleOffsetOnLevel;
  } else {
    local_part_offset = 0;
    TCount = local_part_count;
#ifdef USE_MPI
    int sum_count = 0;
    MPI_Allreduce(&local_part_count, &sum_count, 1, enzo::mpi_type<int>(), MPI_SUM, MPI_COMM_WORLD);
    TCount = sum_count;
#endif
  }

  // Open existing cube file on subsequent grids/particle offsets, else truncate/create.
  auto open_or_create_cube_dataset = [&](const char *fname, const char *dname, hid_t ftype,
                                         hid_t fdsp, hid_t &out_fid, hid_t &out_did,
                                         bool is_particle_dataset) {
    bool exists = false;
    if (is_particle_dataset ? (local_part_offset > 0) : (grid_id > 1)) {
      if (FILE *probe = fopen(fname, "rb")) {
        fclose(probe);
        exists = true;
      }
    }
    if (exists) {
      out_fid = H5Fopen(fname, H5F_ACC_RDWR, H5P_DEFAULT);
      if (out_fid == h5_error) {
        my_exit(EXIT_FAILURE);
      }
      out_did = H5Dopen(out_fid, dname);
    } else {
      out_fid = H5Fcreate(fname, H5F_ACC_TRUNC, H5P_DEFAULT, H5P_DEFAULT);
      if (out_fid == h5_error) {
        my_exit(EXIT_FAILURE);
      }
      out_did = H5Dcreate(out_fid, dname, ftype, fdsp, H5P_DEFAULT);
    }
    if (out_did == h5_error) {
      my_exit(EXIT_FAILURE);
    }
  };

  CommunicationBarrier();

  if (MyProcessorNumber == ProcessorNumber) {
    // Step 2: Barrier passed; project GridLeftEdge onto global top-grid indices.

    gridsize[0] = TGdims[0];
    gridsize[1] = TGdims[1];
    gridsize[2] = TGdims[2];

    OutDim[0] = TGdims[0];  //TopGridDims[0];
    OutDim[1] = TGdims[1];  //TopGridDims[1];
    OutDim[2] = TGdims[2];  //TopGridDims[2];

    Left[0] = GridLeftEdge[0];
    Left[1] = GridLeftEdge[1];
    Left[2] = GridLeftEdge[2];

    StartIndex[0] = (int)(gridsize[0] * Left[0] + eps);
    StartIndex[1] = (int)(gridsize[1] * Left[1] + eps);
    StartIndex[2] = (int)(gridsize[2] * Left[2] + eps);

    InDim[0] = (GridEndIndex[0] - GridStartIndex[0]) + 1;
    InDim[1] = (GridEndIndex[1] - GridStartIndex[1]) + 1;
    InDim[2] = (GridEndIndex[2] - GridStartIndex[2]) + 1;

    dbuff_size = 1;

    for (i = 0; i < ndims; i++) {
      dbuff_size = dbuff_size * InDim[i];
    }
  }

  if (MyProcessorNumber == ProcessorNumber) {
    // Step 3: Write each baryon field listed in the active cube output table.

    for (field = 0; field < NumberOfBaryonFields; field++) {
      output_cube = FindCube(DataLabel[field]);

      if (output_cube > -1) {
        // Set new GlueFile with field name

        // field = FindField(Density, FieldType, NumberOfBaryonFields);

        // DataLabel[field];

        // strcpy(FieldName, "Density");
        // strcpy(GlueFile, base_name);
        // strcat(GlueFile, ".Density");

        enzo::copy_str(FieldName, DataLabel[field]);
        enzo::copy_str(GlueFile, base_name);
        enzo::append_str(GlueFile, ".");
        enzo::append_str(GlueFile, DataLabel[field]);

        if (io_log)
          enzo::print(log_fptr, "Field name = {}\n", FieldName);
        if (io_log)
          enzo::print(log_fptr, "GlueFile name = {}\n", GlueFile);

        // Open or create cube file using independent I/O (only owning rank writes this grid).

        mem_dsp_id = H5Screate_simple((std::int32_t)3, InDim, NULL);
        if (mem_dsp_id == h5_error) {
          my_exit(EXIT_FAILURE);
        }

        file_dsp_id = H5Screate_simple((std::int32_t)3, OutDim, NULL);
        if (file_dsp_id == h5_error) {
          my_exit(EXIT_FAILURE);
        }

        open_or_create_cube_dataset(GlueFile, FieldName, file_type_id, file_dsp_id, file_id,
                                    dset_id, false);

        // Write out co-ordinate values.  Use the centre of each cell.

        size = dbuff_size;
        temp = new float[size];

        // Copy active part of field into grid

        for (k = GridStartIndex[2]; k <= GridEndIndex[2]; k++)
          for (j = GridStartIndex[1]; j <= GridEndIndex[1]; j++)
            for (i = GridStartIndex[0]; i <= GridEndIndex[0]; i++)
              temp[(i - GridStartIndex[0]) + (j - GridStartIndex[1]) * ActiveDim[0] +
                   (k - GridStartIndex[2]) * ActiveDim[0] * ActiveDim[1]] =
                  float(BaryonField[field][i + j * GridDimension[0] +
                                           k * GridDimension[0] * GridDimension[1]]);

        // Configure hyperslab (legacy file offsets use z, y, x against OutDim).

        file_offset[0] = StartIndex[2];
        file_stride[0] = 1;
        file_count[0] = InDim[2];

        file_offset[1] = StartIndex[1];
        file_stride[1] = 1;
        file_count[1] = InDim[1];

        file_offset[2] = StartIndex[0];
        file_stride[2] = 1;
        file_count[2] = InDim[0];

        cube_offset[0] = 0;
        cube_stride[0] = 1;
        cube_count[0] = InDim[0];

        cube_offset[1] = 0;
        cube_stride[1] = 1;
        cube_count[1] = InDim[1];

        cube_offset[2] = 0;
        cube_stride[2] = 1;
        cube_count[2] = InDim[2];

        // Select memory/file hyperslabs, write active cube, and close HDF5 handles.
        h5_status = H5Sselect_hyperslab(mem_dsp_id, H5S_SELECT_SET, cube_offset, cube_stride,
                                        cube_count, NULL);
        if (h5_status == h5_error) {
          my_exit(EXIT_FAILURE);
        }
        h5_status = H5Sselect_hyperslab(file_dsp_id, H5S_SELECT_SET, file_offset, file_stride,
                                        file_count, NULL);
        if (h5_status == h5_error) {
          my_exit(EXIT_FAILURE);
        }

        h5_status =
            H5Dwrite(dset_id, mem_type_id, mem_dsp_id, file_dsp_id, H5P_DEFAULT, (void *)temp);
        if (h5_status == h5_error) {
          my_exit(EXIT_FAILURE);
        }

        h5_status = H5Dclose(dset_id);
        if (h5_status == h5_error) {
          my_exit(EXIT_FAILURE);
        }

        h5_status = H5Sclose(mem_dsp_id);
        if (h5_status == h5_error) {
          my_exit(EXIT_FAILURE);
        }

        h5_status = H5Sclose(file_dsp_id);
        if (h5_status == h5_error) {
          my_exit(EXIT_FAILURE);
        }

        h5_status = H5Fclose(file_id);
        if (io_log)
          enzo::print(log_fptr, "H5Fclose: {}\n", h5_status);
        if (h5_status == h5_error) {
          my_exit(EXIT_FAILURE);
        }

        delete[] temp;
        temp = nullptr;

      }  // if cube is in active output list

    }  // end of loop over fields

  }  // if MyProcessorNumber

  CommunicationBarrier();

  // Step 4: Write derived Temperature (comoving only) and Dark_Matter_Density cubes.

  if (MyProcessorNumber == ProcessorNumber) {
    output_cube = FindCube("Temperature");

    if (output_cube > -1) {
      if (ComovingCoordinates) {
        enzo::copy_str(FieldName, "Temperature");
        enzo::copy_str(GlueFile, base_name);
        enzo::append_str(GlueFile, ".Temperature");

        if (io_log)
          enzo::print(log_fptr, "Field name = {}\n", FieldName);
        if (io_log)
          enzo::print(log_fptr, "GlueFile name = {}\n", GlueFile);

        // Open or create cube file using independent I/O (only owning rank writes this grid).

        mem_dsp_id = H5Screate_simple((std::int32_t)3, InDim, NULL);
        if (mem_dsp_id == h5_error) {
          my_exit(EXIT_FAILURE);
        }

        file_dsp_id = H5Screate_simple((std::int32_t)3, OutDim, NULL);
        if (file_dsp_id == h5_error) {
          my_exit(EXIT_FAILURE);
        }

        open_or_create_cube_dataset(GlueFile, FieldName, file_type_id, file_dsp_id, file_id,
                                    dset_id, false);

        // Write out co-ordinate values.  Use the centre of each cell.

        size = dbuff_size;
        temp = new float[size];

        int tsize;
        tsize = 1;

        for (dim = 0; dim < GridRank; dim++)
          tsize *= GridDimension[dim];

        Real *temperature = new Real[tsize];

        if (this->ComputeTemperatureField(temperature) == FAIL) {
          ENZO_FAIL("Error in grid->ComputeTemperatureField.\n");
        }

        // Copy active part of field into grid

        for (k = GridStartIndex[2]; k <= GridEndIndex[2]; k++)
          for (j = GridStartIndex[1]; j <= GridEndIndex[1]; j++)
            for (i = GridStartIndex[0]; i <= GridEndIndex[0]; i++)
              temp[(i - GridStartIndex[0]) + (j - GridStartIndex[1]) * ActiveDim[0] +
                   (k - GridStartIndex[2]) * ActiveDim[0] * ActiveDim[1]] =
                  float(temperature[(k * GridDimension[1] + j) * GridDimension[0] + i]);

        // Configure legacy (z, y, x) file hyperslab and unit-strided memory hyperslab.
        file_offset[0] = StartIndex[2];
        file_stride[0] = 1;
        file_count[0] = InDim[2];

        file_offset[1] = StartIndex[1];
        file_stride[1] = 1;
        file_count[1] = InDim[1];

        file_offset[2] = StartIndex[0];
        file_stride[2] = 1;
        file_count[2] = InDim[0];

        cube_offset[0] = 0;
        cube_stride[0] = 1;
        cube_count[0] = InDim[0];

        cube_offset[1] = 0;
        cube_stride[1] = 1;
        cube_count[1] = InDim[1];

        cube_offset[2] = 0;
        cube_stride[2] = 1;
        cube_count[2] = InDim[2];

        // Select hyperslabs, write Temperature (in K, cast to float), and close handles.
        h5_status = H5Sselect_hyperslab(mem_dsp_id, H5S_SELECT_SET, cube_offset, cube_stride,
                                        cube_count, NULL);
        if (h5_status == h5_error) {
          my_exit(EXIT_FAILURE);
        }
        h5_status = H5Sselect_hyperslab(file_dsp_id, H5S_SELECT_SET, file_offset, file_stride,
                                        file_count, NULL);
        if (h5_status == h5_error) {
          my_exit(EXIT_FAILURE);
        }

        h5_status =
            H5Dwrite(dset_id, mem_type_id, mem_dsp_id, file_dsp_id, H5P_DEFAULT, (void *)temp);
        if (h5_status == h5_error) {
          my_exit(EXIT_FAILURE);
        }

        h5_status = H5Dclose(dset_id);
        if (h5_status == h5_error) {
          my_exit(EXIT_FAILURE);
        }

        h5_status = H5Sclose(mem_dsp_id);
        if (h5_status == h5_error) {
          my_exit(EXIT_FAILURE);
        }

        h5_status = H5Sclose(file_dsp_id);
        if (h5_status == h5_error) {
          my_exit(EXIT_FAILURE);
        }

        h5_status = H5Fclose(file_id);
        if (io_log)
          enzo::print(log_fptr, "H5Fclose: {}\n", h5_status);
        if (h5_status == h5_error) {
          my_exit(EXIT_FAILURE);
        }

        delete[] temperature;
        delete[] temp;
        temp = nullptr;

      }  // end: if (ComovingCoordinates)

    }  // if output cube active

  }  // end: if MyProc

  // Step 4b: Deposit (if self-gravitating) and write Dark_Matter_Density cube.

  if (MyProcessorNumber == ProcessorNumber) {
    output_cube = FindCube("Dark_Matter_Density");

    if (output_cube > -1) {
      if (SelfGravity && NumberOfParticles > 0) {
        this->InitializeGravitatingMassFieldParticles(RefineBy);
        this->ClearGravitatingMassFieldParticles();
        this->DepositParticlePositions(this, Time, GRAVITATING_MASS_FIELD_PARTICLES);
      }

      // If present, write out the GravitatingMassFieldParticles

      if (GravitatingMassFieldParticles != NULL) {
        this->RequireOnHost(enzo::target::kGravMassParticles, enzo::target::AccessMode::kReadOnly);
        int GravStartIndex[] = {0, 0, 0}, GravEndIndex[] = {0, 0, 0};

        for (dim = 0; dim < GridRank; dim++) {
          GravStartIndex[dim] =
              enzo::nint((GridLeftEdge[dim] - GravitatingMassFieldParticlesLeftEdge[dim]) /
                         GravitatingMassFieldParticlesCellSize);

          GravEndIndex[dim] =
              enzo::nint((GridRightEdge[dim] - GravitatingMassFieldParticlesLeftEdge[dim]) /
                         GravitatingMassFieldParticlesCellSize) -
              1;

          //  fprintf(stderr, "%" ISYM" %" ISYM" %10.4" FSYM" %10.4" FSYM" %10.4" FSYM" %10.4" FSYM"\n",
          //          GravStartIndex[dim], GravEndIndex[dim],
          //          GridLeftEdge[dim], GridRightEdge[dim],
          //          GravitatingMassFieldParticlesLeftEdge[dim],
          //          GravitatingMassFieldParticlesCellSize);
        }

        enzo::copy_str(FieldName, "Dark_Matter_Density");
        enzo::copy_str(GlueFile, base_name);
        enzo::append_str(GlueFile, ".Dark_Matter_Density");

        if (io_log)
          enzo::print(log_fptr, "Field name = {}\n", FieldName);
        if (io_log)
          enzo::print(log_fptr, "GlueFile name = {}\n", GlueFile);

        // Open or create cube file using independent I/O (only owning rank writes this grid).

        mem_dsp_id = H5Screate_simple((std::int32_t)3, InDim, NULL);
        if (mem_dsp_id == h5_error) {
          my_exit(EXIT_FAILURE);
        }

        file_dsp_id = H5Screate_simple((std::int32_t)3, OutDim, NULL);
        if (file_dsp_id == h5_error) {
          my_exit(EXIT_FAILURE);
        }

        open_or_create_cube_dataset(GlueFile, FieldName, file_type_id, file_dsp_id, file_id,
                                    dset_id, false);

        // Write out co-ordinate values.  Use the centre of each cell.

        size = dbuff_size;

        temp = new float[size];

        // Copy active part of field into grid

        for (k = GravStartIndex[2]; k <= GravEndIndex[2]; k++)
          for (j = GravStartIndex[1]; j <= GravEndIndex[1]; j++)
            for (i = GravStartIndex[0]; i <= GravEndIndex[0]; i++)
              temp[(i - GravStartIndex[0]) + (j - GravStartIndex[1]) * ActiveDim[0] +
                   (k - GravStartIndex[2]) * ActiveDim[0] * ActiveDim[1]] =
                  float(
                      GravitatingMassFieldParticles[i +
                                                    j * GravitatingMassFieldParticlesDimension[0] +
                                                    k * GravitatingMassFieldParticlesDimension[0] *
                                                        GravitatingMassFieldParticlesDimension[1]]);

        // Configure legacy (z, y, x) file hyperslab and unit-strided memory hyperslab.

        file_offset[0] = StartIndex[2];
        file_stride[0] = 1;
        file_count[0] = InDim[2];

        file_offset[1] = StartIndex[1];
        file_stride[1] = 1;
        file_count[1] = InDim[1];

        file_offset[2] = StartIndex[0];
        file_stride[2] = 1;
        file_count[2] = InDim[0];

        cube_offset[0] = 0;
        cube_stride[0] = 1;
        cube_count[0] = InDim[0];

        cube_offset[1] = 0;
        cube_stride[1] = 1;
        cube_count[1] = InDim[1];

        cube_offset[2] = 0;
        cube_stride[2] = 1;
        cube_count[2] = InDim[2];

        // Select hyperslabs, write particle mass density cube, and close HDF5 handles.
        h5_status = H5Sselect_hyperslab(mem_dsp_id, H5S_SELECT_SET, cube_offset, cube_stride,
                                        cube_count, NULL);
        if (h5_status == h5_error) {
          my_exit(EXIT_FAILURE);
        }
        h5_status = H5Sselect_hyperslab(file_dsp_id, H5S_SELECT_SET, file_offset, file_stride,
                                        file_count, NULL);
        if (h5_status == h5_error) {
          my_exit(EXIT_FAILURE);
        }

        h5_status =
            H5Dwrite(dset_id, mem_type_id, mem_dsp_id, file_dsp_id, H5P_DEFAULT, (void *)temp);
        if (h5_status == h5_error) {
          my_exit(EXIT_FAILURE);
        }

        h5_status = H5Dclose(dset_id);
        if (h5_status == h5_error) {
          my_exit(EXIT_FAILURE);
        }

        h5_status = H5Sclose(mem_dsp_id);
        if (h5_status == h5_error) {
          my_exit(EXIT_FAILURE);
        }

        h5_status = H5Sclose(file_dsp_id);
        if (h5_status == h5_error) {
          my_exit(EXIT_FAILURE);
        }

        h5_status = H5Fclose(file_id);
        if (io_log)
          enzo::print(log_fptr, "H5Fclose: {}\n", h5_status);
        if (h5_status == h5_error) {
          my_exit(EXIT_FAILURE);
        }

        delete[] temp;
        temp = nullptr;
      }  // end of (if GravitatingMassFieldParticles != NULL)

    }  // if output cube active

  }  // end: if MyProcessor

  CommunicationBarrier();

  // Step 5: Sort particles by ID and write requested 1D particle datasets.

  if (NumberOfParticles > 0) {
    // get the total particle count TCount

    if (MyProcessorNumber == ProcessorNumber) {
      // Sort particles according to their identifier

      this->SortParticlesByNumber();

      // Particle positions are not converted to 32 bit first.
      // (128 bit numbers are not supported by HDF so convert to 64)

      double *temp_pointer = NULL;

      if (sizeof(FLOAT) == 16)
        temp_pointer = new double[NumberOfParticles];

      m_size = static_cast<hsize_t>(TCount);

      for (dim = 0; dim < GridRank; dim++) {
        output_cube = FindCube(ParticlePositionLabel[dim]);

        if (output_cube > -1) {
          // Convert to 64 if 128, otherwise just write out

          if (sizeof(FLOAT) == 16)
            for (i = 0; i < NumberOfParticles; i++)
              temp_pointer[i] = double(ParticlePosition[dim][i]);
          else
            temp_pointer = (double *)ParticlePosition[dim];

          enzo::copy_str(PartName, ParticlePositionLabel[dim]);
          enzo::copy_str(GlueFile, base_name);
          enzo::append_str(GlueFile, ".");
          enzo::append_str(GlueFile, ParticlePositionLabel[dim]);

          if (io_log)
            enzo::print(log_fptr, "Field name = {}\n", PartName);
          if (io_log)
            enzo::print(log_fptr, "GlueFile name = {}\n", GlueFile);

          file_dsp_id = H5Screate_simple((std::int32_t)1, &m_size, NULL);
          if (file_dsp_id == h5_error) {
            my_exit(EXIT_FAILURE);
          }

          open_or_create_cube_dataset(GlueFile, PartName, FILE_type_id, file_dsp_id, file_id,
                                      dset_id, true);

          l_size = static_cast<hsize_t>(local_part_count);

          mem_dsp_id = H5Screate_simple((std::int32_t)1, &l_size, NULL);
          if (mem_dsp_id == h5_error) {
            my_exit(EXIT_FAILURE);
          }

          // Map this grid's position slice to [local_part_offset, +count) and write.
          m_file_offset = static_cast<hsize_t>(local_part_offset);
          m_file_stride = 1;
          m_file_count = static_cast<hsize_t>(local_part_count);

          mem_offset = 0;
          mem_stride = 1;
          mem_count = static_cast<hsize_t>(local_part_count);

          h5_status = H5Sselect_hyperslab(mem_dsp_id, H5S_SELECT_SET, &mem_offset, &mem_stride,
                                          &mem_count, NULL);
          if (h5_status == h5_error) {
            my_exit(EXIT_FAILURE);
          }

          h5_status = H5Sselect_hyperslab(file_dsp_id, H5S_SELECT_SET, &m_file_offset,
                                          &m_file_stride, &m_file_count, NULL);
          if (h5_status == h5_error) {
            my_exit(EXIT_FAILURE);
          }

          h5_status = H5Dwrite(dset_id, FLOAT_type_id, mem_dsp_id, file_dsp_id, H5P_DEFAULT,
                               (void *)temp_pointer);
          if (h5_status == h5_error) {
            my_exit(EXIT_FAILURE);
          }

          // Close dataspaces/dataset and flush file so subsequent grids see updates.
          h5_status = H5Sclose(mem_dsp_id);
          if (h5_status == h5_error) {
            my_exit(EXIT_FAILURE);
          }

          h5_status = H5Sclose(file_dsp_id);
          if (h5_status == h5_error) {
            my_exit(EXIT_FAILURE);
          }

          h5_status = H5Dclose(dset_id);
          if (h5_status == h5_error) {
            my_exit(EXIT_FAILURE);
          }

          h5_status = H5Fflush(file_id, H5F_SCOPE_GLOBAL);
          if (io_log)
            enzo::print(log_fptr, "H5Fflush: {}\n", h5_status);
          if (h5_status == h5_error) {
            my_exit(EXIT_FAILURE);
          }

          h5_status = H5Fclose(file_id);
          if (io_log)
            enzo::print(log_fptr, "H5Fclose: {}\n", h5_status);
          if (h5_status == h5_error) {
            my_exit(EXIT_FAILURE);
          }

        }  // if output cube active for this dim

      }  // end of loop over dim

      if (sizeof(FLOAT) == 16)
        delete[] temp_pointer;

      // particle velocity

      // Create a temporary buffer (32 bit)

      temp = new float[NumberOfParticles];

      // Copy particle velocities to temp and write them

      for (dim = 0; dim < GridRank; dim++) {
        output_cube = FindCube(ParticleVelocityLabel[dim]);

        if (output_cube > -1) {
          for (i = 0; i < NumberOfParticles; i++)
            temp[i] = float(ParticleVelocity[dim][i]);

          enzo::copy_str(PartName, ParticleVelocityLabel[dim]);
          enzo::copy_str(GlueFile, base_name);
          enzo::append_str(GlueFile, ".");
          enzo::append_str(GlueFile, ParticleVelocityLabel[dim]);

          if (io_log)
            enzo::print(log_fptr, "Field name = {}\n", PartName);
          if (io_log)
            enzo::print(log_fptr, "GlueFile name = {}\n", GlueFile);

          file_dsp_id = H5Screate_simple((std::int32_t)1, &m_size, NULL);
          if (file_dsp_id == h5_error) {
            my_exit(EXIT_FAILURE);
          }

          open_or_create_cube_dataset(GlueFile, PartName, file_type_id, file_dsp_id, file_id,
                                      dset_id, true);

          l_size = static_cast<hsize_t>(local_part_count);

          mem_dsp_id = H5Screate_simple((std::int32_t)1, &l_size, NULL);
          if (mem_dsp_id == h5_error) {
            my_exit(EXIT_FAILURE);
          }

          // Map velocity slice at local_part_offset and select memory/file hyperslabs.
          m_file_offset = static_cast<hsize_t>(local_part_offset);
          m_file_stride = 1;
          m_file_count = static_cast<hsize_t>(local_part_count);

          mem_offset = 0;
          mem_stride = 1;
          mem_count = static_cast<hsize_t>(local_part_count);

          h5_status = H5Sselect_hyperslab(mem_dsp_id, H5S_SELECT_SET, &mem_offset, &mem_stride,
                                          &mem_count, NULL);
          if (h5_status == h5_error) {
            my_exit(EXIT_FAILURE);
          }

          h5_status = H5Sselect_hyperslab(file_dsp_id, H5S_SELECT_SET, &m_file_offset,
                                          &m_file_stride, &m_file_count, NULL);
          if (h5_status == h5_error) {
            my_exit(EXIT_FAILURE);
          }

          h5_status =
              H5Dwrite(dset_id, float_type_id, mem_dsp_id, file_dsp_id, H5P_DEFAULT, (void *)temp);
          if (h5_status == h5_error) {
            my_exit(EXIT_FAILURE);
          }

          // Release HDF5 handles and flush particle velocity dataset to disk.
          h5_status = H5Sclose(mem_dsp_id);
          if (h5_status == h5_error) {
            my_exit(EXIT_FAILURE);
          }

          h5_status = H5Sclose(file_dsp_id);
          if (h5_status == h5_error) {
            my_exit(EXIT_FAILURE);
          }

          h5_status = H5Dclose(dset_id);
          if (h5_status == h5_error) {
            my_exit(EXIT_FAILURE);
          }

          h5_status = H5Fflush(file_id, H5F_SCOPE_GLOBAL);
          if (io_log)
            enzo::print(log_fptr, "H5Fflush: {}\n", h5_status);
          if (h5_status == h5_error) {
            my_exit(EXIT_FAILURE);
          }

          h5_status = H5Fclose(file_id);
          if (io_log)
            enzo::print(log_fptr, "H5Fclose: {}\n", h5_status);
          if (h5_status == h5_error) {
            my_exit(EXIT_FAILURE);
          }

        }  // if output cube active for this dim
      }

      delete[] temp;
      temp = nullptr;

      // particle mass

      output_cube = FindCube("particle_mass");

      if (output_cube > -1) {
        temp = new float[NumberOfParticles];

        for (i = 0; i < NumberOfParticles; i++)
          temp[i] = float(ParticleMass[i]);

        enzo::copy_str(PartName, "particle_mass");
        enzo::copy_str(GlueFile, base_name);
        enzo::append_str(GlueFile, ".particle_mass");

        if (io_log)
          enzo::print(log_fptr, "Field name = {}\n", PartName);
        if (io_log)
          enzo::print(log_fptr, "GlueFile name = {}\n", GlueFile);

        file_dsp_id = H5Screate_simple((std::int32_t)1, &m_size, NULL);
        if (file_dsp_id == h5_error) {
          my_exit(EXIT_FAILURE);
        }

        open_or_create_cube_dataset(GlueFile, PartName, file_type_id, file_dsp_id, file_id, dset_id,
                                    true);

        l_size = static_cast<hsize_t>(local_part_count);

        mem_dsp_id = H5Screate_simple((std::int32_t)1, &l_size, NULL);
        if (mem_dsp_id == h5_error) {
          my_exit(EXIT_FAILURE);
        }

        // Map mass slice at local_part_offset and select memory/file hyperslabs.
        m_file_offset = static_cast<hsize_t>(local_part_offset);
        m_file_stride = 1;
        m_file_count = static_cast<hsize_t>(local_part_count);

        mem_offset = 0;
        mem_stride = 1;
        mem_count = static_cast<hsize_t>(local_part_count);

        h5_status = H5Sselect_hyperslab(mem_dsp_id, H5S_SELECT_SET, &mem_offset, &mem_stride,
                                        &mem_count, NULL);
        if (h5_status == h5_error) {
          my_exit(EXIT_FAILURE);
        }

        h5_status = H5Sselect_hyperslab(file_dsp_id, H5S_SELECT_SET, &m_file_offset, &m_file_stride,
                                        &m_file_count, NULL);
        if (h5_status == h5_error) {
          my_exit(EXIT_FAILURE);
        }

        h5_status =
            H5Dwrite(dset_id, float_type_id, mem_dsp_id, file_dsp_id, H5P_DEFAULT, (void *)temp);
        if (h5_status == h5_error) {
          my_exit(EXIT_FAILURE);
        }

        // Release HDF5 handles and flush particle_mass dataset to disk.
        h5_status = H5Sclose(mem_dsp_id);
        if (h5_status == h5_error) {
          my_exit(EXIT_FAILURE);
        }

        h5_status = H5Sclose(file_dsp_id);
        if (h5_status == h5_error) {
          my_exit(EXIT_FAILURE);
        }

        h5_status = H5Dclose(dset_id);
        if (h5_status == h5_error) {
          my_exit(EXIT_FAILURE);
        }

        h5_status = H5Fflush(file_id, H5F_SCOPE_GLOBAL);
        if (io_log)
          enzo::print(log_fptr, "H5Fflush: {}\n", h5_status);
        if (h5_status == h5_error) {
          my_exit(EXIT_FAILURE);
        }

        h5_status = H5Fclose(file_id);
        if (io_log)
          enzo::print(log_fptr, "H5Fclose: {}\n", h5_status);
        if (h5_status == h5_error) {
          my_exit(EXIT_FAILURE);
        }

        delete[] temp;
        temp = nullptr;

      }  // if output cube active

      // particle_index and particle_type

      output_cube = FindCube("particle_index");

      if (output_cube > -1) {
        tempPINT = new PINT[NumberOfParticles];

        for (i = 0; i < NumberOfParticles; i++)
          tempPINT[i] = ParticleNumber[i];

        enzo::copy_str(PartName, "particle_index");
        enzo::copy_str(GlueFile, base_name);
        enzo::append_str(GlueFile, ".particle_index");

        if (io_log)
          enzo::print(log_fptr, "Field name = {}\n", PartName);
        if (io_log)
          enzo::print(log_fptr, "GlueFile name = {}\n", GlueFile);

        file_dsp_id = H5Screate_simple((std::int32_t)1, &m_size, NULL);
        if (file_dsp_id == h5_error) {
          my_exit(EXIT_FAILURE);
        }

        open_or_create_cube_dataset(GlueFile, PartName, enzo::hdf5_file_type<PINT>(), file_dsp_id,
                                    file_id, dset_id, true);

        l_size = static_cast<hsize_t>(local_part_count);

        mem_dsp_id = H5Screate_simple((std::int32_t)1, &l_size, NULL);
        if (mem_dsp_id == h5_error) {
          my_exit(EXIT_FAILURE);
        }

        // Map 64-bit particle_index slice at local_part_offset and select hyperslabs.
        m_file_offset = static_cast<hsize_t>(local_part_offset);
        m_file_stride = 1;
        m_file_count = static_cast<hsize_t>(local_part_count);

        mem_offset = 0;
        mem_stride = 1;
        mem_count = static_cast<hsize_t>(local_part_count);

        h5_status = H5Sselect_hyperslab(mem_dsp_id, H5S_SELECT_SET, &mem_offset, &mem_stride,
                                        &mem_count, NULL);
        if (h5_status == h5_error) {
          my_exit(EXIT_FAILURE);
        }

        h5_status = H5Sselect_hyperslab(file_dsp_id, H5S_SELECT_SET, &m_file_offset, &m_file_stride,
                                        &m_file_count, NULL);
        if (h5_status == h5_error) {
          my_exit(EXIT_FAILURE);
        }

        h5_status = H5Dwrite(dset_id, enzo::hdf5_mem_type<PINT>(), mem_dsp_id, file_dsp_id,
                             H5P_DEFAULT, (void *)tempPINT);
        if (h5_status == h5_error) {
          my_exit(EXIT_FAILURE);
        }

        // Release HDF5 handles and flush particle_index dataset to disk.
        h5_status = H5Sclose(mem_dsp_id);
        if (h5_status == h5_error) {
          my_exit(EXIT_FAILURE);
        }

        h5_status = H5Sclose(file_dsp_id);
        if (h5_status == h5_error) {
          my_exit(EXIT_FAILURE);
        }

        h5_status = H5Dclose(dset_id);
        if (h5_status == h5_error) {
          my_exit(EXIT_FAILURE);
        }

        h5_status = H5Fflush(file_id, H5F_SCOPE_GLOBAL);
        if (io_log)
          enzo::print(log_fptr, "H5Fflush: {}\n", h5_status);
        if (h5_status == h5_error) {
          my_exit(EXIT_FAILURE);
        }

        h5_status = H5Fclose(file_id);
        if (io_log)
          enzo::print(log_fptr, "H5Fclose: {}\n", h5_status);
        if (h5_status == h5_error) {
          my_exit(EXIT_FAILURE);
        }

        delete[] tempPINT;
        tempPINT = NULL;

      }  // if output cube active

      output_cube = FindCube("particle_type");

      if (output_cube > -1) {
        tempint = new int[NumberOfParticles];

        for (i = 0; i < NumberOfParticles; i++)
          tempint[i] = ParticleType[i];

        enzo::copy_str(PartName, "particle_type");
        enzo::copy_str(GlueFile, base_name);
        enzo::append_str(GlueFile, ".particle_type");

        if (io_log)
          enzo::print(log_fptr, "Field name = {}\n", PartName);
        if (io_log)
          enzo::print(log_fptr, "GlueFile name = {}\n", GlueFile);

        file_dsp_id = H5Screate_simple((std::int32_t)1, &m_size, NULL);
        if (file_dsp_id == h5_error) {
          my_exit(EXIT_FAILURE);
        }

        open_or_create_cube_dataset(GlueFile, PartName, enzo::hdf5_file_type<int>(), file_dsp_id,
                                    file_id, dset_id, true);

        l_size = static_cast<hsize_t>(local_part_count);

        mem_dsp_id = H5Screate_simple((std::int32_t)1, &l_size, NULL);
        if (mem_dsp_id == h5_error) {
          my_exit(EXIT_FAILURE);
        }

        // Map 32-bit particle_type slice at local_part_offset and select hyperslabs.
        m_file_offset = static_cast<hsize_t>(local_part_offset);
        m_file_stride = 1;
        m_file_count = static_cast<hsize_t>(local_part_count);

        mem_offset = 0;
        mem_stride = 1;
        mem_count = static_cast<hsize_t>(local_part_count);

        h5_status = H5Sselect_hyperslab(mem_dsp_id, H5S_SELECT_SET, &mem_offset, &mem_stride,
                                        &mem_count, NULL);
        if (h5_status == h5_error) {
          my_exit(EXIT_FAILURE);
        }

        h5_status = H5Sselect_hyperslab(file_dsp_id, H5S_SELECT_SET, &m_file_offset, &m_file_stride,
                                        &m_file_count, NULL);
        if (h5_status == h5_error) {
          my_exit(EXIT_FAILURE);
        }

        h5_status = H5Dwrite(dset_id, enzo::hdf5_mem_type<int>(), mem_dsp_id, file_dsp_id,
                             H5P_DEFAULT, (void *)tempint);
        if (h5_status == h5_error) {
          my_exit(EXIT_FAILURE);
        }

        // Release HDF5 handles and flush particle_type dataset to disk.
        h5_status = H5Sclose(mem_dsp_id);
        if (h5_status == h5_error) {
          my_exit(EXIT_FAILURE);
        }

        h5_status = H5Sclose(file_dsp_id);
        if (h5_status == h5_error) {
          my_exit(EXIT_FAILURE);
        }

        h5_status = H5Dclose(dset_id);
        if (h5_status == h5_error) {
          my_exit(EXIT_FAILURE);
        }

        h5_status = H5Fflush(file_id, H5F_SCOPE_GLOBAL);
        if (io_log)
          enzo::print(log_fptr, "H5Fflush: {}\n", h5_status);
        if (h5_status == h5_error) {
          my_exit(EXIT_FAILURE);
        }

        h5_status = H5Fclose(file_id);
        if (io_log)
          enzo::print(log_fptr, "H5Fclose: {}\n", h5_status);
        if (h5_status == h5_error) {
          my_exit(EXIT_FAILURE);
        }

        delete[] tempint;
        tempint = nullptr;

      }  // if output cube active

      // particle attributes

      temp = new float[NumberOfParticles];

      const int max_attr_labels =
          static_cast<int>(sizeof(ParticleAttributeLabel) / sizeof(ParticleAttributeLabel[0]));
      for (j = 0; j < NumberOfParticleAttributes && j < max_attr_labels; j++) {
        output_cube = FindCube(ParticleAttributeLabel[j]);

        if (output_cube > -1) {
          for (i = 0; i < NumberOfParticles; i++)
            temp[i] = float(ParticleAttribute[j][i]);

          enzo::copy_str(PartName, ParticleAttributeLabel[j]);
          enzo::copy_str(GlueFile, base_name);
          enzo::append_str(GlueFile, ".");
          enzo::append_str(GlueFile, ParticleAttributeLabel[j]);

          if (io_log)
            enzo::print(log_fptr, "Field name = {}\n", PartName);
          if (io_log)
            enzo::print(log_fptr, "GlueFile name = {}\n", GlueFile);

          file_dsp_id = H5Screate_simple((std::int32_t)1, &m_size, NULL);
          if (file_dsp_id == h5_error) {
            my_exit(EXIT_FAILURE);
          }

          open_or_create_cube_dataset(GlueFile, PartName, file_type_id, file_dsp_id, file_id,
                                      dset_id, true);

          l_size = static_cast<hsize_t>(local_part_count);

          mem_dsp_id = H5Screate_simple((std::int32_t)1, &l_size, NULL);
          if (mem_dsp_id == h5_error) {
            my_exit(EXIT_FAILURE);
          }

          // Map attribute slice at local_part_offset and select memory/file hyperslabs.
          m_file_offset = static_cast<hsize_t>(local_part_offset);
          m_file_stride = 1;
          m_file_count = static_cast<hsize_t>(local_part_count);

          mem_offset = 0;
          mem_stride = 1;
          mem_count = static_cast<hsize_t>(local_part_count);

          h5_status = H5Sselect_hyperslab(mem_dsp_id, H5S_SELECT_SET, &mem_offset, &mem_stride,
                                          &mem_count, NULL);
          if (h5_status == h5_error) {
            my_exit(EXIT_FAILURE);
          }

          h5_status = H5Sselect_hyperslab(file_dsp_id, H5S_SELECT_SET, &m_file_offset,
                                          &m_file_stride, &m_file_count, NULL);
          if (h5_status == h5_error) {
            my_exit(EXIT_FAILURE);
          }

          h5_status =
              H5Dwrite(dset_id, float_type_id, mem_dsp_id, file_dsp_id, H5P_DEFAULT, (void *)temp);
          if (h5_status == h5_error) {
            my_exit(EXIT_FAILURE);
          }

          // Release HDF5 handles and flush particle attribute dataset to disk.
          h5_status = H5Sclose(mem_dsp_id);
          if (h5_status == h5_error) {
            my_exit(EXIT_FAILURE);
          }

          h5_status = H5Sclose(file_dsp_id);
          if (h5_status == h5_error) {
            my_exit(EXIT_FAILURE);
          }

          h5_status = H5Dclose(dset_id);
          if (h5_status == h5_error) {
            my_exit(EXIT_FAILURE);
          }

          h5_status = H5Fflush(file_id, H5F_SCOPE_GLOBAL);
          if (io_log)
            enzo::print(log_fptr, "H5Fflush: {}\n", h5_status);
          if (h5_status == h5_error) {
            my_exit(EXIT_FAILURE);
          }

          h5_status = H5Fclose(file_id);
          if (io_log)
            enzo::print(log_fptr, "H5Fclose: {}\n", h5_status);
          if (h5_status == h5_error) {
            my_exit(EXIT_FAILURE);
          }

        }  // if output cube active for this attribute
      }

      delete[] temp;
      temp = nullptr;

    }  // end: if (MyProcessorNumber)

  }  // end: if (NumberOfParticles > 0)

  if (MyProcessorNumber == ProcessorNumber) {
    if (io_log && log_fptr != nullptr)
      fclose(log_fptr);
  }

  CommunicationBarrier();

  return SUCCESS;
}
