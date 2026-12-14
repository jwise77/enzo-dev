/***********************************************************************
/
/  GRID CLASS (WRITE OUT GRID)
/
/  written by: Greg Bryan
/  date:       November, 1994
/  modified1:  Robert Harkness, July 2002
/  modified2:  Robert Harkness, July 2006
/  modified3:  Robert Harkness, April 2008
/  modified4:  Michael Kuhlen, October 2010, HDF5 hierarchy
/
/  PURPOSE:
/
************************************************************************/

//  Write grid to file pointer fptr
//     (we assume that the grid is at an appropriate stopping point,
//      where the Old values aren't required)

#include <hdf5.h>
#include <string.h>
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
void my_exit(Eint status);

// HDF5 function prototypes

// function prototypes

void WriteListOfFloats(FILE *fptr, Eint N, FLOAT floats[]);
void WriteListOfInts(FILE *fptr, Eint N, Eint nums[]);
Eint WriteStringAttr(hid_t dset_id, const char *Alabel, const char *String, FILE *log_fptr);
Eint FindField(Eint field, Eint farray[], Eint numfields);

Eint GetUnits(Real *DensityUnits, Real *LengthUnits, Real *TemperatureUnits, Real *TimeUnits,
              Real *VelocityUnits, FLOAT Time);

#ifdef IO_64
#define io_type double
#else
#define io_type float
#endif

Eint WriteDataset(hid_t WriteLoc, Real *data_buffer, io_type *tmp_buffer, Eint *DataDims,
                  Eint GridRank, Eint *WriteStartIndex, Eint *WriteEndIndex, Eint *WriteDims,
                  const char *Label, const char *Units, hid_t file_type_id, hid_t float_type_id,
                  FILE *log_fptr) {
  Eint i, j, k, dim;
  herr_t h5_status = 0, h5_error = -1;

  hsize_t OutDims[MAX_DIMENSION];
  for (dim = 0; dim < GridRank; dim++)
    OutDims[GridRank - dim - 1] = WriteDims[dim];
  for (k = WriteStartIndex[2]; k <= WriteEndIndex[2]; k++)
    for (j = WriteStartIndex[1]; j <= WriteEndIndex[1]; j++)
      for (i = WriteStartIndex[0]; i <= WriteEndIndex[0]; i++) {
        tmp_buffer[(i - WriteStartIndex[0]) + (j - WriteStartIndex[1]) * WriteDims[0] +
                   (k - WriteStartIndex[2]) * WriteDims[0] * WriteDims[1]] =
            io_type(data_buffer[i + j * DataDims[0] + k * DataDims[0] * DataDims[1]]);
      }
  hid_t file_dsp_id = H5Screate_simple((std::int32_t)GridRank, OutDims, NULL);
  if (file_dsp_id == h5_error) {
    my_exit(EXIT_FAILURE);
  }
  hid_t dset_id = H5Dcreate(WriteLoc, Label, file_type_id, file_dsp_id, H5P_DEFAULT);
  if (dset_id == h5_error) {
    my_exit(EXIT_FAILURE);
  }
  /* set datafield name and units, etc. */

  WriteStringAttr(dset_id, "Label", Label, log_fptr);
  WriteStringAttr(dset_id, "Units", Units, log_fptr);
  WriteStringAttr(dset_id, "Format", "e10.4", log_fptr);
  WriteStringAttr(dset_id, "Geometry", "Cartesian", log_fptr);
  h5_status = H5Dwrite(dset_id, float_type_id, H5S_ALL, H5S_ALL, H5P_DEFAULT, (void *)tmp_buffer);
  if (h5_status == h5_error) {
    my_exit(EXIT_FAILURE);
  }
  h5_status = H5Sclose(file_dsp_id);
  if (log_fptr)
    enzo::print(log_fptr, "H5Sclose: {}\n", h5_status);
  if (h5_status == h5_error) {
    my_exit(EXIT_FAILURE);
  }

  h5_status = H5Dclose(dset_id);
  if (log_fptr)
    enzo::print(log_fptr, "H5Dclose: {}\n", h5_status);
  if (h5_status == h5_error) {
    my_exit(EXIT_FAILURE);
  }

  return SUCCESS;
}

#ifndef NEW_GRID_IO
Eint grid::Group_WriteGrid(FILE *fptr, char *base_name, Eint grid_id, hid_t file_id) {
  Eint i, j, k, dim, field, size, active_size, ActiveDim[MAX_DIMENSION];
  Eint WriteStartIndex[MAX_DIMENSION], WriteEndIndex[MAX_DIMENSION];
  Eint file_status;

  Real *temperature, *dust_temperature, *cooling_time;

#ifdef IO_64
#define io_type double
#else
#define io_type float
#endif

  io_type *temp, *temp_VelAnyl;

  FILE *log_fptr = NULL;
  FILE *procmap_fptr;

  hid_t group_id, dset_id;
  hid_t float_type_id, FLOAT_type_id;
  hid_t file_type_id, FILE_type_id;
  hid_t file_dsp_id;

  hsize_t OutDims[MAX_DIMENSION];
  hsize_t TempIntArray[1];

  herr_t h5_status;
  herr_t h5_error = -1;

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
  const char *SmoothedDMLabel[] = {"Dark_Matter_Density", "Velocity_Dispersion",
                                   "Particle_x-velocity", "Particle_y-velocity",
                                   "Particle_z-velocity"};
  const char *GriddedSPLabel[] = {"Star_Particle_Density", "Forming_Stellar_Mass_Density",
                                  "SFR_Density", "Average_creation_time"};
#ifdef IO_LOG
  Eint io_log = 1;
#else
  Eint io_log = 0;
#endif

  /* initialize */

  char id[MAX_GROUP_TAG_SIZE];
  enzo::format_to_buf(id, "{:08d}", grid_id);

  /* make sure quantities defined at least for 3d */

  for (dim = GridRank; dim < 3; dim++) {
    GridDimension[dim] = 1;
    GridStartIndex[dim] = 0;
    GridEndIndex[dim] = 0;
  }

  if (WriteBoundary == -1) {
    WriteBoundary = 1;
  }
  if (WriteBoundary == TRUE) {
    for (i = 0; i < 3; i++) {
      WriteStartIndex[i] = 0;
      WriteEndIndex[i] = GridDimension[i] - 1;
    }
  } else {
    for (i = 0; i < 3; i++) {
      WriteStartIndex[i] = GridStartIndex[i];
      WriteEndIndex[i] = GridEndIndex[i];
    }
  }
  for (dim = 0; dim < 3; dim++)
    ActiveDim[dim] = WriteEndIndex[dim] - WriteStartIndex[dim] + 1;

  /* ------------------------------------------------------------------- */
  /* 1) Save general grid class data */

  if (MyProcessorNumber == ROOT_PROCESSOR && HierarchyFileOutputFormat > 0) {
    enzo::print(fptr, "Task              = {}\n", ProcessorNumber);

    enzo::print(fptr, "GridRank          = {}\n", GridRank);

    enzo::print(fptr, "GridDimension     = ");
    WriteListOfInts(fptr, GridRank, GridDimension);

    enzo::print(fptr, "GridStartIndex    = ");
    WriteListOfInts(fptr, GridRank, GridStartIndex);

    enzo::print(fptr, "GridEndIndex      = ");
    WriteListOfInts(fptr, GridRank, GridEndIndex);

    enzo::print(fptr, "GridLeftEdge      = ");
    WriteListOfFloats(fptr, GridRank, GridLeftEdge);

    enzo::print(fptr, "GridRightEdge     = ");
    WriteListOfFloats(fptr, GridRank, GridRightEdge);

    enzo::print(fptr, "Time              = {}\n", enzo::full_prec(Time));

    enzo::print(fptr, "SubgridsAreStatic = {}\n", SubgridsAreStatic);

    enzo::print(fptr, "NumberOfBaryonFields = {}\n", NumberOfBaryonFields);
  }

  char pid[MAX_TASK_TAG_SIZE];
  enzo::format_to_buf(pid, "{:04d}", MyProcessorNumber);

  char gpid[MAX_TASK_TAG_SIZE];
  enzo::format_to_buf(gpid, "{:04d}", ProcessorNumber);

  char *groupfilename = new char[MAX_LINE_LENGTH];
  strcpy(groupfilename, base_name);
  strcat(groupfilename, ".cpu");
  strcat(groupfilename, pid);

  char *procfilename = new char[MAX_LINE_LENGTH];
  strcpy(procfilename, base_name);
  strcat(procfilename, ".cpu");
  strcat(procfilename, gpid);

  char *name = new char[MAX_LINE_LENGTH];
  strcpy(name, "/Grid");
  strcat(name, id);

  if (MyProcessorNumber == ProcessorNumber) {
    char *logname = new char[MAX_LINE_LENGTH];
    strcpy(logname, groupfilename);
    strcat(logname, ".log");
    if (io_log)
      log_fptr = fopen(logname, "a");
    delete[] logname;

    if (io_log)
      enzo::print(log_fptr, "Grid_WriteGrid\n");
    if (io_log)
      enzo::print(log_fptr, "  ID {}  {}\n", grid_id, id);
    if (io_log)
      enzo::print(log_fptr, "  File {}\n", groupfilename);
    if (io_log)
      enzo::print(log_fptr, "  Group {}\n", name);

    /* 
    char *procmap = new char[MAX_LINE_LENGTH];
    strcpy(procmap, base_name);
    strcat(procmap, ".procmap");
    procmap_fptr = fopen(procmap, "a");
    fprintf(procmap_fptr, "%8" ISYM"  %s  Grid%8.8" ISYM"\n", grid_id, procfilename, grid_id);
    fclose(procmap_fptr);
    delete [] procmap;
*/
  }

  /* Open HDF file for writing. */

  if (MyProcessorNumber == ProcessorNumber) {
    this->RequireOnHost(enzo::target::kAllFields, enzo::target::AccessMode::kReadOnly);
    //    if (io_log) fprintf(log_fptr, "H5Fopen group file %s\n", groupfilename);

    //    file_id = H5Fopen(groupfilename, H5F_ACC_RDWR, H5P_DEFAULT);
    //      if( file_id == h5_error ){my_exit(EXIT_FAILURE);}

    if (io_log)
      enzo::print(log_fptr, "H5Gcreate with Name = {}\n", name);

    group_id = H5Gcreate(file_id, name, 0);
    if (io_log)
      enzo::print(log_fptr, "H5Gcreate id: {}\n", group_id);
    if (group_id == h5_error) {
      my_exit(EXIT_FAILURE);
    }
  }

  /* ------------------------------------------------------------------- */
  /* 2) save baryon field quantities (including fields). */

  Eint ii = sizeof(io_type);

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

  Eint jj = sizeof(FLOAT);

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
      FLOAT_type_id = enzo::hdf5_mem_type<long double>();
      FILE_type_id = H5Tcopy(H5T_STD_B8BE);
      H5Tset_size(FILE_type_id, 16);
      break;

    default:
      enzo::print("INCORRECT FLOAT DEFINITION\n");
  }

  if (NumberOfBaryonFields > 0) {
    if (MyProcessorNumber == ROOT_PROCESSOR && HierarchyFileOutputFormat > 0) {
      enzo::print(fptr, "FieldType = ");

      WriteListOfInts(fptr, NumberOfBaryonFields, FieldType);

      enzo::print(fptr, "BaryonFileName = {}\n", procfilename);

      enzo::print(fptr, "CourantSafetyNumber    = {:f}\n", CourantSafetyNumber);
      enzo::print(fptr, "PPMFlatteningParameter = {}\n", PPMFlatteningParameter);
      enzo::print(fptr, "PPMDiffusionParameter  = {}\n", PPMDiffusionParameter);
      enzo::print(fptr, "PPMSteepeningParameter = {}\n", PPMSteepeningParameter);
    }

    if (MyProcessorNumber == ProcessorNumber) {
      MHDCT_ConvertEnergyToSpecificC();  //See docs and Grid_MHDCTEnergyToggle.C for when/if conversion happens

      /* 2a) Set HDF file dimensions (use FORTRAN ordering). */

      for (dim = 0; dim < GridRank; dim++)
        OutDims[GridRank - dim - 1] = ActiveDim[dim];

      /* 2b) Write out co-ordinate values.  Use the centre of each cell. */

      size = 1;
      io_type *tempdim[MAX_DIMENSION];

      for (dim = GridRank - 1; dim >= 0; dim--) {
        /* Compute cell centers and put them in temp. */

        tempdim[dim] = new io_type[GridDimension[dim]];
        for (i = 0; i <= GridEndIndex[dim] - GridStartIndex[dim]; i++)
          tempdim[dim][i] = CellLeftEdge[dim][GridStartIndex[dim] + i] +
                            0.5 * CellWidth[dim][GridStartIndex[dim] + i];
        size *= GridDimension[dim];
      }

      /* create temporary buffer */

      temp = new io_type[size];

      /* 2c) Loop over fields, writing each one. */

      for (field = 0; field < NumberOfBaryonFields; field++) {
        /* copy active part of field into grid */

        for (k = WriteStartIndex[2]; k <= WriteEndIndex[2]; k++)
          for (j = WriteStartIndex[1]; j <= WriteEndIndex[1]; j++)
            for (i = WriteStartIndex[0]; i <= WriteEndIndex[0]; i++)
              temp[(i - WriteStartIndex[0]) + (j - WriteStartIndex[1]) * ActiveDim[0] +
                   (k - WriteStartIndex[2]) * ActiveDim[0] * ActiveDim[1]] =
                  io_type(BaryonField[field][i + j * GridDimension[0] +
                                             k * GridDimension[0] * GridDimension[1]]);

        file_dsp_id = H5Screate_simple((std::int32_t)GridRank, OutDims, NULL);
        if (io_log)
          enzo::print(log_fptr, "H5Screate file_dsp_id: {}\n", file_dsp_id);
        if (file_dsp_id == h5_error) {
          my_exit(EXIT_FAILURE);
        }

        if (io_log)
          enzo::print(log_fptr, "H5Dcreate with Name = {}\n", DataLabel[field]);

        dset_id = H5Dcreate(group_id, DataLabel[field], file_type_id, file_dsp_id, H5P_DEFAULT);
        if (io_log)
          enzo::print(log_fptr, "H5Dcreate id: {}\n", dset_id);
        if (dset_id == h5_error) {
          my_exit(EXIT_FAILURE);
        }

        /* set datafield name and units, etc. */

        if (DataUnits[field] == NULL) {
          DataUnits[field] = "none";
        }

        //printf("OutPut Field2: %" ISYM" \n", field);
        WriteStringAttr(dset_id, "Label", DataLabel[field], log_fptr);
        WriteStringAttr(dset_id, "Units", DataUnits[field], log_fptr);
        WriteStringAttr(dset_id, "Format", "e10.4", log_fptr);
        WriteStringAttr(dset_id, "Geometry", "Cartesian", log_fptr);

        h5_status = H5Dwrite(dset_id, float_type_id, H5S_ALL, H5S_ALL, H5P_DEFAULT, (void *)temp);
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

      }  // end of loop over fields

      if (WriteAcceleration) {
        char *AccelLabel[3] = {"Accel0", "Accel1", "Accel2"};

        for (field = 0; field < GridRank; field++) {
          if (AccelerationField[field] == NULL) {
            continue;
          }
          WriteDataset(group_id, AccelerationField[field], temp, GridDimension, GridRank,
                       WriteStartIndex, WriteEndIndex, ActiveDim, AccelLabel[field], "Smiles",
                       file_type_id, float_type_id, log_fptr);
        }
      }

      if (UseMHDCT) {
        hsize_t MHDOutDims[3];
        Eint MHDActive[3], MHDWriteStartIndex[3], MHDWriteEndIndex[3];
        Eint BiggieSize = (GridDimension[0] + 1) * (GridDimension[1] + 1) * (GridDimension[2] + 1);
        Eint index1, index2;
        io_type *MHDtmp = new io_type[BiggieSize];

        for (field = 0; field < nBfields; field++) {
          if (WriteBoundary == TRUE) {
            for (i = 0; i < 3; i++) {
              MHDWriteStartIndex[i] = 0;
              MHDWriteEndIndex[i] = MagneticDims[field][i] - 1;
            }
          } else {
            for (i = 0; i < 3; i++) {
              MHDWriteStartIndex[i] = MHDStartIndex[field][i];
              MHDWriteEndIndex[i] = MHDEndIndex[field][i];
            }
          }

          for (dim = 0; dim < 3; dim++)
            MHDActive[dim] = MHDWriteEndIndex[dim] - MHDWriteStartIndex[dim] + 1;
          WriteDataset(group_id, MagneticField[field], MHDtmp, MagneticDims[field], GridRank,
                       MHDWriteStartIndex, MHDWriteEndIndex, MHDActive, MHDLabel[field],
                       MHDUnits[0], file_type_id, float_type_id, log_fptr);
        }

        if (MHD_WriteElectric && ElectricField[0] != NULL) {
          for (field = 0; field < nBfields; field++) {
            if (WriteBoundary == TRUE) {
              for (i = 0; i < 3; i++) {
                MHDWriteStartIndex[i] = 0;
                MHDWriteEndIndex[i] = ElectricDims[field][i] - 1;
              }
            } else {
              for (i = 0; i < 3; i++) {
                MHDWriteStartIndex[i] = MHDeStartIndex[field][i];
                MHDWriteEndIndex[i] = MHDeEndIndex[field][i];
              }
            }
            for (dim = 0; dim < 3; dim++)
              MHDActive[dim] = MHDWriteEndIndex[dim] - MHDWriteStartIndex[dim] + 1;

            WriteDataset(group_id, ElectricField[field], MHDtmp, ElectricDims[field], GridRank,
                         MHDWriteStartIndex, MHDWriteEndIndex, MHDActive, MHDeLabel[field],
                         MHDeUnits[0], file_type_id, float_type_id, log_fptr);
            if (AvgElectricField[field] != NULL) {
              char name[30];
              enzo::format_to_buf(name, "AvgElec{}", field);
              WriteDataset(group_id, AvgElectricField[field], MHDtmp, ElectricDims[field], GridRank,
                           MHDWriteStartIndex, MHDWriteEndIndex, MHDActive, name, MHDeUnits[0],
                           file_type_id, float_type_id, log_fptr);
            }
          }
        }  //WriteElectric

        delete[] MHDtmp;

      }  //UseMHDCT

      /* If requested, compute and output the temperature field 
       as well since its such a pain to compute after the fact. */

      if (OutputTemperature) {
        /* Allocate field and compute temperature. */

        temperature = new Real[size];

        if (this->ComputeTemperatureField(temperature) == FAIL) {
          ENZO_FAIL("Error in grid->ComputeTemperatureField.\n");
        }

        /* Copy active part of field into grid */

        for (k = WriteStartIndex[2]; k <= WriteEndIndex[2]; k++)
          for (j = WriteStartIndex[1]; j <= WriteEndIndex[1]; j++)
            for (i = WriteStartIndex[0]; i <= WriteEndIndex[0]; i++)
              temp[(i - WriteStartIndex[0]) + (j - WriteStartIndex[1]) * ActiveDim[0] +
                   (k - WriteStartIndex[2]) * ActiveDim[0] * ActiveDim[1]] =
                  io_type(temperature[(k * GridDimension[1] + j) * GridDimension[0] + i]);

        file_dsp_id = H5Screate_simple((std::int32_t)GridRank, OutDims, NULL);
        if (io_log)
          enzo::print(log_fptr, "H5Screate file_dsp_id: {}\n", file_dsp_id);
        if (file_dsp_id == h5_error) {
          my_exit(EXIT_FAILURE);
        }

        if (io_log)
          enzo::print(log_fptr, "H5Dcreate with Name = Temperature\n");

        dset_id = H5Dcreate(group_id, "Temperature", file_type_id, file_dsp_id, H5P_DEFAULT);
        if (io_log)
          enzo::print(log_fptr, "H5Dcreate id: {}\n", dset_id);
        if (dset_id == h5_error) {
          my_exit(EXIT_FAILURE);
        }

        if (DataUnits[field] == NULL) {
          DataUnits[field] = "none";
        }

        WriteStringAttr(dset_id, "Label", "Temperature", log_fptr);
        WriteStringAttr(dset_id, "Units", "K", log_fptr);
        WriteStringAttr(dset_id, "Format", "e10.4", log_fptr);
        WriteStringAttr(dset_id, "Geometry", "Cartesian", log_fptr);

        h5_status = H5Dwrite(dset_id, float_type_id, H5S_ALL, H5S_ALL, H5P_DEFAULT, (void *)temp);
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

        // If outputing dust temperature, keep temperature field for the calculation.
        if (!OutputDustTemperature) {
          delete[] temperature;
        }

      }  // end: if (OutputTemperature)

      /* If requested, compute and output the dust temperature field 
       as well since its such a pain to compute after the fact. */

      if (OutputDustTemperature != FALSE) {
        /* Get temperature field if we do not already have it. */

        if (!OutputTemperature) {
          temperature = new Real[size];

          if (this->ComputeTemperatureField(temperature) == FAIL) {
            ENZO_FAIL("Error in grid->ComputeTemperatureField.\n");
          }
        }

        /* Allocate field and compute dust temperature. */

        dust_temperature = new Real[size];

        if (this->ComputeDustTemperatureField(temperature, dust_temperature) == FAIL) {
          ENZO_FAIL("Error in grid->ComputeDustTemperatureField.\n");
        }

        /* Copy active part of field into grid */

        for (k = GridStartIndex[2]; k <= GridEndIndex[2]; k++)
          for (j = GridStartIndex[1]; j <= GridEndIndex[1]; j++)
            for (i = GridStartIndex[0]; i <= GridEndIndex[0]; i++)
              temp[(i - GridStartIndex[0]) + (j - GridStartIndex[1]) * ActiveDim[0] +
                   (k - GridStartIndex[2]) * ActiveDim[0] * ActiveDim[1]] =
                  io_type(dust_temperature[(k * GridDimension[1] + j) * GridDimension[0] + i]);

        file_dsp_id = H5Screate_simple((std::int32_t)GridRank, OutDims, NULL);
        if (io_log)
          enzo::print(log_fptr, "H5Screate file_dsp_id: {}\n", file_dsp_id);
        if (file_dsp_id == h5_error) {
          my_exit(EXIT_FAILURE);
        }

        if (io_log)
          enzo::print(log_fptr, "H5Dcreate with Name = Dust_Temperature\n");

        dset_id = H5Dcreate(group_id, "Dust_Temperature", file_type_id, file_dsp_id, H5P_DEFAULT);
        if (io_log)
          enzo::print(log_fptr, "H5Dcreate id: {}\n", dset_id);
        if (dset_id == h5_error) {
          my_exit(EXIT_FAILURE);
        }

        if (DataUnits[field] == NULL) {
          DataUnits[field] = "none";
        }

        WriteStringAttr(dset_id, "Label", "Dust_Temperature", log_fptr);
        WriteStringAttr(dset_id, "Units", "K", log_fptr);
        WriteStringAttr(dset_id, "Format", "e10.4", log_fptr);
        WriteStringAttr(dset_id, "Geometry", "Cartesian", log_fptr);

        h5_status = H5Dwrite(dset_id, float_type_id, H5S_ALL, H5S_ALL, H5P_DEFAULT, (void *)temp);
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

        if (!OutputTemperature) {
          delete[] temperature;
        }
        delete[] dust_temperature;

      }  // end: if (OutputDustTemperature)

      if (VelAnyl) {
        Eint Vel1Num, Vel2Num, Vel3Num;

        for (Eint i = 0; i < NumberOfBaryonFields; i++) {
          switch (FieldType[i]) {
            case Velocity1:
              Vel1Num = i;
              break;
            case Velocity2:
              Vel2Num = i;
              break;
            case Velocity3:
              Vel3Num = i;
              break;
          }
        }

        io_type *curlx;
        io_type *curly;

        if (GridRank == 3) {
          curlx = new io_type[size];
          curly = new io_type[size];
        }

        io_type *curlz = new io_type[size];
        io_type *div = new io_type[size];

        FLOAT dx = CellWidth[0][0], dy = CellWidth[1][0], dz;
        if (GridRank > 2)
          dz = CellWidth[2][0];

        /* Copy active part of field into grid */
        Eint igrid, igridyp1, igridym1, igridzp1, igridzm1;
        for (Eint k = GridStartIndex[2]; k <= GridEndIndex[2]; k++) {
          for (Eint j = GridStartIndex[1]; j <= GridEndIndex[1]; j++) {
            for (Eint i = GridStartIndex[0]; i <= GridEndIndex[0]; i++) {
              igrid = (k * GridDimension[1] + j) * GridDimension[0] + i;
              igridyp1 = (k * GridDimension[1] + j + 1) * GridDimension[0] + i;
              igridym1 = (k * GridDimension[1] + j - 1) * GridDimension[0] + i;
              igridzp1 = ((k + 1) * GridDimension[1] + j) * GridDimension[0] + i;
              igridzm1 = ((k - 1) * GridDimension[1] + j) * GridDimension[0] + i;

              if (GridRank == 3) {
                div[(i - GridStartIndex[0]) + (j - GridStartIndex[1]) * ActiveDim[0] +
                    (k - GridStartIndex[2]) * ActiveDim[0] * ActiveDim[1]] =
                    io_type(
                        (0.5 * (BaryonField[Vel1Num][igrid + 1] - BaryonField[Vel1Num][igrid - 1]) /
                             dx +
                         0.5 * (BaryonField[Vel2Num][igridyp1] - BaryonField[Vel2Num][igridym1]) /
                             dy +
                         0.5 * (BaryonField[Vel3Num][igridzp1] - BaryonField[Vel3Num][igridzm1]) /
                             dz));
                curlx[(i - GridStartIndex[0]) + (j - GridStartIndex[1]) * ActiveDim[0] +
                      (k - GridStartIndex[2]) * ActiveDim[0] * ActiveDim[1]] =
                    io_type(
                        (0.5 * (BaryonField[Vel3Num][igridyp1] - BaryonField[Vel3Num][igridym1]) /
                             dy -
                         0.5 * (BaryonField[Vel2Num][igridzp1] - BaryonField[Vel2Num][igridzm1]) /
                             dz));
                curly[(i - GridStartIndex[0]) + (j - GridStartIndex[1]) * ActiveDim[0] +
                      (k - GridStartIndex[2]) * ActiveDim[0] * ActiveDim[1]] =
                    io_type(
                        (0.5 * (BaryonField[Vel1Num][igridzp1] - BaryonField[Vel1Num][igridzm1]) /
                             dz -
                         0.5 * (BaryonField[Vel3Num][igrid + 1] - BaryonField[Vel3Num][igrid - 1]) /
                             dx));
                curlz[(i - GridStartIndex[0]) + (j - GridStartIndex[1]) * ActiveDim[0] +
                      (k - GridStartIndex[2]) * ActiveDim[0] * ActiveDim[1]] =
                    io_type(
                        (0.5 * (BaryonField[Vel2Num][igrid + 1] - BaryonField[Vel2Num][igrid - 1]) /
                             dx -
                         0.5 * (BaryonField[Vel1Num][igridyp1] - BaryonField[Vel1Num][igridym1]) /
                             dy));
              }

              if (GridRank == 2) {
                div[(i - GridStartIndex[0]) + (j - GridStartIndex[1]) * ActiveDim[0] +
                    (k - GridStartIndex[2]) * ActiveDim[0] * ActiveDim[1]] =
                    io_type(
                        (0.5 * (BaryonField[Vel1Num][igrid + 1] - BaryonField[Vel1Num][igrid - 1]) /
                             dx +
                         0.5 * (BaryonField[Vel2Num][igridyp1] - BaryonField[Vel2Num][igridym1]) /
                             dy));
                curlz[(i - GridStartIndex[0]) + (j - GridStartIndex[1]) * ActiveDim[0] +
                      (k - GridStartIndex[2]) * ActiveDim[0] * ActiveDim[1]] =
                    io_type(
                        (0.5 * (BaryonField[Vel2Num][igrid + 1] - BaryonField[Vel2Num][igrid - 1]) /
                             dx -
                         0.5 * (BaryonField[Vel1Num][igridyp1] - BaryonField[Vel1Num][igridym1]) /
                             dy));
              }
            }
          }
        }

        /* output */

        const char *DataLabelN[4];
        if (GridRank == 2) {
          DataLabelN[0] = "Velocity_Div";
          DataLabelN[1] = "Velocity_Vorticity";
        }
        if (GridRank == 3) {
          DataLabelN[0] = "Velocity_Div";
          DataLabelN[1] = "Velocity_Vorticity1";
          DataLabelN[2] = "Velocity_Vorticity2";
          DataLabelN[3] = "Velocity_Vorticity3";
        }

        Eint tFields = 4;
        if (GridRank == 2)
          tFields = 2;

        for (Eint field = 0; field < tFields; field++) {
          file_dsp_id = H5Screate_simple((std::int32_t)GridRank, OutDims, NULL);
          if (io_log)
            enzo::print(log_fptr, "H5Screate file_dsp_id: {}\n", file_dsp_id);
          if (file_dsp_id == h5_error) {
            my_exit(EXIT_FAILURE);
          }

          if (io_log)
            enzo::print(log_fptr, "H5Dcreate with Name = {}\n", DataLabelN[field]);

          dset_id = H5Dcreate(file_id, DataLabelN[field], file_type_id, file_dsp_id, H5P_DEFAULT);
          if (io_log)
            enzo::print(log_fptr, "H5Dcreate id: {}\n", dset_id);
          if (dset_id == h5_error) {
            my_exit(EXIT_FAILURE);
          }

          /* set datafield name and units, etc. */

          if (DataUnits[field] == NULL) {
            DataUnits[field] = "none";
          }

          WriteStringAttr(dset_id, "Label", DataLabelN[field], log_fptr);
          WriteStringAttr(dset_id, "Units", NULL, log_fptr);
          WriteStringAttr(dset_id, "Format", "e10.4", log_fptr);
          WriteStringAttr(dset_id, "Geometry", "Cartesian", log_fptr);

          switch (field) {
            case 0:
              temp_VelAnyl = div;
              break;
            case 1:
              temp_VelAnyl = curlz;
              break;
            case 2:
              temp_VelAnyl = curly;
              break;
            case 3:
              temp_VelAnyl = curlx;
              break;
          }

          h5_status =
              H5Dwrite(dset_id, float_type_id, H5S_ALL, H5S_ALL, H5P_DEFAULT, (void *)temp_VelAnyl);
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

        if (GridRank == 3) {
          delete curlx;
          delete curly;
        }
        delete curlz;
        delete div;
      }

      if (OutputCoolingTime != FALSE) {
        /* Allocate field and compute cooling time. */

        cooling_time = new Real[size];

        Real TemperatureUnits = 1, DensityUnits = 1, LengthUnits = 1, VelocityUnits = 1,
             TimeUnits = 1, aUnits = 1;

        GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits, Time);

        if (this->ComputeCoolingTime(cooling_time) == FAIL) {
          ENZO_FAIL("Error in grid->ComputeCoolingTime.\n");
        }

        // Make all cooling time values positive and convert to seconds.
        for (i = 0; i < size; i++) {
          cooling_time[i] = fabs(cooling_time[i]) * TimeUnits;
        }

        /* Copy active part of field into grid */

        for (k = GridStartIndex[2]; k <= GridEndIndex[2]; k++)
          for (j = GridStartIndex[1]; j <= GridEndIndex[1]; j++)
            for (i = GridStartIndex[0]; i <= GridEndIndex[0]; i++)
              temp[(i - GridStartIndex[0]) + (j - GridStartIndex[1]) * ActiveDim[0] +
                   (k - GridStartIndex[2]) * ActiveDim[0] * ActiveDim[1]] =
                  io_type(cooling_time[(k * GridDimension[1] + j) * GridDimension[0] + i]);

        file_dsp_id = H5Screate_simple((std::int32_t)GridRank, OutDims, NULL);
        if (io_log)
          enzo::print(log_fptr, "H5Screate file_dsp_id: {}\n", file_dsp_id);
        if (file_dsp_id == h5_error) {
          my_exit(EXIT_FAILURE);
        }

        if (io_log)
          enzo::print(log_fptr, "H5Dcreate with Name = Cooling_Time\n");

        dset_id = H5Dcreate(group_id, "Cooling_Time", file_type_id, file_dsp_id, H5P_DEFAULT);
        if (io_log)
          enzo::print(log_fptr, "H5Dcreate id: {}\n", dset_id);
        if (dset_id == h5_error) {
          my_exit(EXIT_FAILURE);
        }

        if (DataUnits[field] == NULL) {
          DataUnits[field] = "none";
        }

        WriteStringAttr(dset_id, "Label", "Temperature", log_fptr);
        WriteStringAttr(dset_id, "Units", "K", log_fptr);
        WriteStringAttr(dset_id, "Format", "e10.4", log_fptr);
        WriteStringAttr(dset_id, "Geometry", "Cartesian", log_fptr);

        h5_status = H5Dwrite(dset_id, float_type_id, H5S_ALL, H5S_ALL, H5P_DEFAULT, (void *)temp);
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

        delete[] cooling_time;

      }  // if (OutputCoolingTime)

      /* Make sure that there is a copy of dark matter field to save
       (and at the right resolution). */

      if (OutputSmoothedDarkMatter == FALSE) {
        if (SelfGravity && NumberOfParticles > 0) {
          this->InitializeGravitatingMassFieldParticles(RefineBy);
          this->ClearGravitatingMassFieldParticles();
          this->DepositParticlePositions(this, Time, GRAVITATING_MASS_FIELD_PARTICLES);
        }

        /* If present, write out the GravitatingMassFieldParticles. */

        if (GravitatingMassFieldParticles != NULL) {
          /* Set dimensions. */

          Eint StartIndex[] = {0, 0, 0}, EndIndex[] = {0, 0, 0};
          for (dim = 0; dim < GridRank; dim++) {
            StartIndex[dim] =
                enzo::nint((GridLeftEdge[dim] - GravitatingMassFieldParticlesLeftEdge[dim]) /
                           GravitatingMassFieldParticlesCellSize);
            EndIndex[dim] =
                enzo::nint((GridRightEdge[dim] - GravitatingMassFieldParticlesLeftEdge[dim]) /
                           GravitatingMassFieldParticlesCellSize) -
                1;
            //      fprintf(stderr, "%" ISYM" %" ISYM" %10.4" FSYM" %10.4" FSYM" %10.4" FSYM" %10.4" FSYM"\n", StartIndex[dim], EndIndex[dim], GridLeftEdge[dim], GridRightEdge[dim], GravitatingMassFieldParticlesLeftEdge[dim], GravitatingMassFieldParticlesCellSize);
          }

          /* Copy active part of field into grid */

          for (k = StartIndex[2]; k <= EndIndex[2]; k++)
            for (j = StartIndex[1]; j <= EndIndex[1]; j++)
              for (i = StartIndex[0]; i <= EndIndex[0]; i++)
                temp[(i - StartIndex[0]) + (j - StartIndex[1]) * ActiveDim[0] +
                     (k - StartIndex[2]) * ActiveDim[0] * ActiveDim[1]] =
                    io_type(GravitatingMassFieldParticles
                                [i + j * GravitatingMassFieldParticlesDimension[0] +
                                 k * GravitatingMassFieldParticlesDimension[0] *
                                     GravitatingMassFieldParticlesDimension[1]]);

          file_dsp_id = H5Screate_simple((std::int32_t)GridRank, OutDims, NULL);
          if (io_log)
            enzo::print(log_fptr, "H5Screate file_dsp_id: {}\n", file_dsp_id);
          if (file_dsp_id == h5_error) {
            my_exit(EXIT_FAILURE);
          }

          if (io_log)
            enzo::print(log_fptr, "H5Dcreate with Name = Dark_Matter_Density\n");

          dset_id =
              H5Dcreate(group_id, "Dark_Matter_Density", file_type_id, file_dsp_id, H5P_DEFAULT);
          if (io_log)
            enzo::print(log_fptr, "H5Dcreate id: {}\n", dset_id);
          if (dset_id == h5_error) {
            my_exit(EXIT_FAILURE);
          }

          if (DataUnits[field] == NULL) {
            DataUnits[field] = "none";
          }

          WriteStringAttr(dset_id, "Label", "Dark_Matter_Density", log_fptr);
          WriteStringAttr(dset_id, "Units", "", log_fptr);
          WriteStringAttr(dset_id, "Format", "e10.4", log_fptr);
          WriteStringAttr(dset_id, "Geometry", "Cartesian", log_fptr);

          h5_status = H5Dwrite(dset_id, float_type_id, H5S_ALL, H5S_ALL, H5P_DEFAULT, (void *)temp);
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

        }  // end of (if GravitatingMassFieldParticles != NULL)

      }  // ENDIF !OutputSmoothedDarkMatter

      delete[] temp;

      for (dim = 0; dim < GridRank; dim++)
        delete[] tempdim[dim];

      /* Write BoundaryFluxes info (why? it's just recreated when the grid
                                  is read in) */

      MHDCT_ConvertEnergyToConservedC();  //See docs and Grid_MHDCTEnergyToggle.C for when/if conversion happens

    }  // end: if (ProcessorNumber == MyProcessorNumber)
  }  // end: if (NumberOfBaryonFields > 0)

  /* ------------------------------------------------------------------- */
  /* 3) Save particle quantities smoothed (or gridded) to the grid. */

  if (OutputSmoothedDarkMatter > 0 && MyProcessorNumber == ProcessorNumber) {
    size = active_size = 1;
    for (dim = 0; dim < GridRank; dim++) {
      OutDims[GridRank - dim - 1] = ActiveDim[dim];
      size *= GridDimension[dim];
      active_size *= ActiveDim[dim];
    }

    temp = new io_type[active_size];

    Eint NumberOfDMFields;
    switch (OutputSmoothedDarkMatter) {
      case 1:
        NumberOfDMFields = 1;
        break;  // density
      case 2:
        NumberOfDMFields = 5;
        break;  // + rms velocity + 3-velocity
    }  // ENDSWITCH

    for (field = 0; field < NumberOfDMFields; field++) {
      // Only the active part was calculated, so just copy over.
      for (i = 0; i < active_size; i++)
        temp[i] = io_type(InterpolatedField[field][i]);

      file_dsp_id = H5Screate_simple((std::int32_t)GridRank, OutDims, NULL);
      if (io_log)
        enzo::print(log_fptr, "H5Screate file_dsp_id: {}\n", file_dsp_id);
      if (file_dsp_id == h5_error) {
        my_exit(EXIT_FAILURE);
      }

      if (io_log)
        enzo::print(log_fptr, "H5Dcreate with Name = {}\n", SmoothedDMLabel[field]);

      dset_id = H5Dcreate(group_id, SmoothedDMLabel[field], file_type_id, file_dsp_id, H5P_DEFAULT);
      if (io_log)
        enzo::print(log_fptr, "H5Dcreate id: {}\n", dset_id);
      if (dset_id == h5_error) {
        my_exit(EXIT_FAILURE);
      }

      WriteStringAttr(dset_id, "Label", SmoothedDMLabel[field], log_fptr);
      WriteStringAttr(dset_id, "Units", "", log_fptr);
      WriteStringAttr(dset_id, "Format", "e10.4", log_fptr);
      WriteStringAttr(dset_id, "Geometry", "Cartesian", log_fptr);

      h5_status = H5Dwrite(dset_id, float_type_id, H5S_ALL, H5S_ALL, H5P_DEFAULT, (void *)temp);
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

      delete[] InterpolatedField[field];
      InterpolatedField[field] = NULL;

    }  // ENDFOR field

    delete[] temp;

  }  // ENDIF OutputSmoothedDarkMatter

  if (OutputGriddedStarParticle > 0 && MyProcessorNumber == ProcessorNumber) {
#define NumberOfInterpolatedFieldsForDM 10

    size = active_size = 1;
    for (dim = 0; dim < GridRank; dim++) {
      OutDims[GridRank - dim - 1] = ActiveDim[dim];
      size *= GridDimension[dim];
      active_size *= ActiveDim[dim];
    }

    temp = new io_type[active_size];

    // Assign number of fields

    Eint NumberOfSPFields;
    switch (OutputGriddedStarParticle) {
      case 1:
        NumberOfSPFields = 1;
        break;  // particle density
      case 2:
        NumberOfSPFields = 4;
        break;  // + forming star particle density + SFR density, etc.
      default:
        enzo::print(stdout, "Unrecognized value for OutputGriddedStarParticle = {}\n",
                    OutputGriddedStarParticle);
        enzo::print(stdout, "Setting to 1.  Outputting particle density only.\n");
        OutputGriddedStarParticle = 1;
        NumberOfSPFields = 1;
        break;
    }

    // Get gridded star particle field
    if (this->InterpolateStarParticlesToGrid(NumberOfSPFields) == FAIL) {
      ENZO_FAIL("Error in grid->InterpolateStarParticlesToGrid.\n");
    }

    for (field = NumberOfInterpolatedFieldsForDM;
         field < NumberOfInterpolatedFieldsForDM + NumberOfSPFields; field++) {
      // Only the active part was calculated, so just copy over.
      for (i = 0; i < active_size; i++)
        temp[i] = io_type(InterpolatedField[field][i]);

      file_dsp_id = H5Screate_simple((std::int32_t)GridRank, OutDims, NULL);
      if (io_log)
        enzo::print(log_fptr, "H5Screate file_dsp_id: {}\n", file_dsp_id);
      if (file_dsp_id == h5_error) {
        my_exit(EXIT_FAILURE);
      }

      if (io_log)
        enzo::print(log_fptr, "H5Dcreate with Name = {}\n",
                    GriddedSPLabel[field - NumberOfInterpolatedFieldsForDM]);

      dset_id = H5Dcreate(group_id, GriddedSPLabel[field - NumberOfInterpolatedFieldsForDM],
                          file_type_id, file_dsp_id, H5P_DEFAULT);
      if (io_log)
        enzo::print(log_fptr, "H5Dcreate id: {}\n", dset_id);
      if (dset_id == h5_error) {
        my_exit(EXIT_FAILURE);
      }

      WriteStringAttr(dset_id, "Label", GriddedSPLabel[field - NumberOfInterpolatedFieldsForDM],
                      log_fptr);
      WriteStringAttr(dset_id, "Units", "", log_fptr);
      WriteStringAttr(dset_id, "Format", "e10.4", log_fptr);
      WriteStringAttr(dset_id, "Geometry", "Cartesian", log_fptr);

      h5_status = H5Dwrite(dset_id, float_type_id, H5S_ALL, H5S_ALL, H5P_DEFAULT, (void *)temp);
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

      delete[] InterpolatedField[field];
      InterpolatedField[field] = NULL;

    }  // ENDFOR field

    delete[] temp;

  }  // ENDIF OutputGriddedStarParticle

  /* ------------------------------------------------------------------- */
  /* 4) Save particle quantities. */

  if (MyProcessorNumber == ROOT_PROCESSOR && HierarchyFileOutputFormat > 0)
    enzo::print(fptr, "NumberOfParticles   = {}\n", NumberOfParticles);
  if (MyProcessorNumber == ROOT_PROCESSOR && HierarchyFileOutputFormat > 0 &&
      OutputSmoothedDarkMatter > 0 && NumberOfParticles == 0)
    enzo::print(fptr, "ParticleFileName = {}\n", procfilename);

  if (NumberOfParticles > 0) {
    if (MyProcessorNumber == ROOT_PROCESSOR && HierarchyFileOutputFormat > 0)
      enzo::print(fptr, "ParticleFileName = {}\n", procfilename);  // must be same as above

    if (MyProcessorNumber == ProcessorNumber) {
      /* Sort particles according to their identifier. */

      if (OutputParticleTypeGrouping)
        this->SortParticlesByType();
      else
        this->SortParticlesByNumber();

      /* Create a temporary buffer (64 bit). */

      temp = new io_type[NumberOfParticles];

      /* Particle positions are not converted to 32 bit first.
       (128 bit numbers are not supported by HDF so convert to 64). */

      io_type *temp_pointer = NULL;
      long double *long_temp_pointer = NULL;

      TempIntArray[0] = NumberOfParticles;

      for (dim = 0; dim < GridRank; dim++) {
        /* Convert to 64 if 128, either just write out. */

        if (sizeof(FLOAT) == 16) {
          long_temp_pointer = (long double *)ParticlePosition[dim];
        } else {
          temp_pointer = (io_type *)ParticlePosition[dim];
        }

        file_dsp_id = H5Screate_simple((std::int32_t)1, TempIntArray, NULL);
        if (io_log)
          enzo::print(log_fptr, "H5Screate file_dsp_id: {}\n", file_dsp_id);
        if (file_dsp_id == h5_error) {
          my_exit(EXIT_FAILURE);
        }

        if (io_log)
          enzo::print(log_fptr, "H5Dcreate with Name = {}\n", ParticlePositionLabel[dim]);

        dset_id =
            H5Dcreate(group_id, ParticlePositionLabel[dim], FILE_type_id, file_dsp_id, H5P_DEFAULT);
        if (io_log)
          enzo::print(log_fptr, "H5Dcreate id: {}\n", dset_id);
        if (dset_id == h5_error) {
          my_exit(EXIT_FAILURE);
        }

        if (sizeof(FLOAT) == 16) {
          //                                  NOTE: for 128bits this must be FILE_type_id and NOT FLOAT_type_id!
          h5_status = H5Dwrite(dset_id, FILE_type_id, H5S_ALL, H5S_ALL, H5P_DEFAULT,
                               (void *)long_temp_pointer);
          if (io_log)
            enzo::print(log_fptr, "H5Dwrite: {}\n", h5_status);
          if (h5_status == h5_error) {
            my_exit(EXIT_FAILURE);
          }

        } else {
          h5_status =
              H5Dwrite(dset_id, FLOAT_type_id, H5S_ALL, H5S_ALL, H5P_DEFAULT, (void *)temp_pointer);
          if (io_log)
            enzo::print(log_fptr, "H5Dwrite: {}\n", h5_status);
          if (h5_status == h5_error) {
            my_exit(EXIT_FAILURE);
          }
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

      //    if (sizeof(FLOAT) == 16)
      //      delete [] long_temp_pointer;  /* clean up if allocated. */

      /* Copy particle velocities to temp and write them. */

      for (dim = 0; dim < GridRank; dim++) {
        for (i = 0; i < NumberOfParticles; i++)
          temp[i] = io_type(ParticleVelocity[dim][i]);

        file_dsp_id = H5Screate_simple((std::int32_t)1, TempIntArray, NULL);
        if (io_log)
          enzo::print(log_fptr, "H5Screate file_dsp_id: {}\n", file_dsp_id);
        if (file_dsp_id == h5_error) {
          my_exit(EXIT_FAILURE);
        }

        if (io_log)
          enzo::print(log_fptr, "H5Dcreate with Name = {}\n", ParticleVelocityLabel[dim]);

        dset_id =
            H5Dcreate(group_id, ParticleVelocityLabel[dim], file_type_id, file_dsp_id, H5P_DEFAULT);
        if (io_log)
          enzo::print(log_fptr, "H5Dcreate id: {}\n", dset_id);
        if (dset_id == h5_error) {
          my_exit(EXIT_FAILURE);
        }

        h5_status = H5Dwrite(dset_id, float_type_id, H5S_ALL, H5S_ALL, H5P_DEFAULT, (void *)temp);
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

      /* Copy mass to temp and write it. */

      for (i = 0; i < NumberOfParticles; i++)
        temp[i] = io_type(ParticleMass[i]);

      file_dsp_id = H5Screate_simple((std::int32_t)1, TempIntArray, NULL);
      if (io_log)
        enzo::print(log_fptr, "H5Screate file_dsp_id: {}\n", file_dsp_id);
      if (file_dsp_id == h5_error) {
        my_exit(EXIT_FAILURE);
      }

      if (io_log)
        enzo::print(log_fptr, "H5Dcreate with Name = particle_mass\n");

      dset_id = H5Dcreate(group_id, "particle_mass", file_type_id, file_dsp_id, H5P_DEFAULT);
      if (io_log)
        enzo::print(log_fptr, "H5Dcreate id: {}\n", dset_id);
      if (dset_id == h5_error) {
        my_exit(EXIT_FAILURE);
      }

      h5_status = H5Dwrite(dset_id, float_type_id, H5S_ALL, H5S_ALL, H5P_DEFAULT, (void *)temp);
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

      /* Copy number (ID) to temp and write it. */

      PINT *tempPINT = new PINT[NumberOfParticles];

      for (i = 0; i < NumberOfParticles; i++)
        tempPINT[i] = ParticleNumber[i];

      file_dsp_id = H5Screate_simple((std::int32_t)1, TempIntArray, NULL);
      if (io_log)
        enzo::print(log_fptr, "H5Screate file_dsp_id: {}\n", file_dsp_id);
      if (file_dsp_id == h5_error) {
        my_exit(EXIT_FAILURE);
      }

      if (io_log)
        enzo::print(log_fptr, "H5Dcreate with Name = particle_index\n");

      dset_id = H5Dcreate(group_id, "particle_index", enzo::hdf5_file_type<PINT>(), file_dsp_id,
                          H5P_DEFAULT);
      if (io_log)
        enzo::print(log_fptr, "H5Dcreate id: {}\n", dset_id);
      if (dset_id == h5_error) {
        my_exit(EXIT_FAILURE);
      }

      h5_status = H5Dwrite(dset_id, enzo::hdf5_mem_type<PINT>(), H5S_ALL, H5S_ALL, H5P_DEFAULT,
                           (void *)tempPINT);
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

      /* Copy type to temp and write it. */

      if (ParticleTypeInFile == TRUE) {
        Eint *tempint = new Eint[NumberOfParticles];

        if (ParticleType == NULL)
          ENZO_FAIL("Undefined ParticleType!\n");

        for (i = 0; i < NumberOfParticles; i++)
          tempint[i] = ParticleType[i];

        file_dsp_id = H5Screate_simple((std::int32_t)1, TempIntArray, NULL);
        if (io_log)
          enzo::print(log_fptr, "H5Screate file_dsp_id: {}\n", file_dsp_id);
        if (file_dsp_id == h5_error) {
          my_exit(EXIT_FAILURE);
        }

        if (io_log)
          enzo::print(log_fptr, "H5Dcreate with Name = particle_type\n");

        dset_id = H5Dcreate(group_id, "particle_type", enzo::hdf5_file_type<Eint>(), file_dsp_id,
                            H5P_DEFAULT);
        if (io_log)
          enzo::print(log_fptr, "H5Dcreate id: {}\n", dset_id);
        if (dset_id == h5_error) {
          my_exit(EXIT_FAILURE);
        }

        h5_status = H5Dwrite(dset_id, enzo::hdf5_mem_type<Eint>(), H5S_ALL, H5S_ALL, H5P_DEFAULT,
                             (void *)tempint);
        if (io_log)
          enzo::print(log_fptr, "H5Dwrite: {}\n", h5_status);
        if (h5_status == h5_error) {
          my_exit(EXIT_FAILURE);
        }

        if (OutputParticleTypeGrouping)
          this->CreateParticleTypeGrouping(dset_id, file_dsp_id, group_id, file_id);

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

        delete[] tempint;
      }

      /* Copy particle attributes to temp and write them. */

      for (j = 0; j < NumberOfParticleAttributes; j++) {
        for (i = 0; i < NumberOfParticles; i++)
          temp[i] = io_type(ParticleAttribute[j][i]);

        file_dsp_id = H5Screate_simple((std::int32_t)1, TempIntArray, NULL);
        if (io_log)
          enzo::print(log_fptr, "H5Screate file_dsp_id: {}\n", file_dsp_id);
        if (file_dsp_id == h5_error) {
          my_exit(EXIT_FAILURE);
        }

        if (io_log)
          enzo::print(log_fptr, "H5Dcreate with Name = {}\n", ParticleAttributeLabel[j]);

        dset_id =
            H5Dcreate(group_id, ParticleAttributeLabel[j], file_type_id, file_dsp_id, H5P_DEFAULT);
        if (io_log)
          enzo::print(log_fptr, "H5Dcreate id: {}\n", dset_id);
        if (dset_id == h5_error) {
          my_exit(EXIT_FAILURE);
        }

        h5_status = H5Dwrite(dset_id, float_type_id, H5S_ALL, H5S_ALL, H5P_DEFAULT, (void *)temp);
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

      /* clean up */

      delete[] temp;
      delete[] tempPINT;

    }  // end: if (MyProcessorNumber...)
  }  // end: if (NumberOfParticles > 0)

  /* Close HDF group and file. */

  if (MyProcessorNumber == ProcessorNumber) {
    h5_status = H5Gclose(group_id);
    if (io_log)
      enzo::print(log_fptr, "H5Gclose: {}\n", h5_status);

    //     h5_status = H5Fclose(file_id);
    //       if (io_log) fprintf(log_fptr, "H5Fclose: %d\n", h5_status);
    //       if( h5_status == h5_error ){my_exit(EXIT_FAILURE);}
  }

  if (MyProcessorNumber == ProcessorNumber) {
    if (io_log)
      fclose(log_fptr);
  }

  /* 5) Save Gravity info. */

  if (MyProcessorNumber == ROOT_PROCESSOR && HierarchyFileOutputFormat > 0)
    if (SelfGravity)

      enzo::print(fptr, "GravityBoundaryType = {}\n", GravityBoundaryType);

  /* Clean up. */

  delete[] name;
  delete[] procfilename;
  delete[] groupfilename;

  return SUCCESS;
}
#endif
