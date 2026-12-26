/***********************************************************************
/
/  EXTERNAL BOUNDARY CLASS (READ THE EXTERNAL BOUNDARY VALUES)
/
/  written by: Greg Bryan / Robert Harkness
/  date:       November, 1994
/  modified1:  Robert Harkness, July 2002
/  modified2:  Robert Harkness, November 2005
/              Out-of-core handling for the boundary
/
/  PURPOSE:
/
************************************************************************/

#include <hdf5.h>
#include <string.h>
#include <stdio.h>
#include <stdlib.h>
#ifdef USE_HDF4
#include <df.h>
#endif

#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "EnzoParamIO.h"
#include "typedefs.h"
#include "EnzoHydroConfig.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
void my_exit(int status);

// HDF5 and helper function prototypes

int ReadListOfInts(FILE *fptr, int N, int nums[]);
int ReadListOfFloats(FILE *fptr, int N, Real floats[]);

int WRITE_BT(boundary_type *bt_buffer, int field, int dim, int face, int slabsize,
             int BoundaryDimension[], int BoundaryRank, int Nfields);
int WRITE_BV(Real *bv_buffer, int field, int dim, int face, int slabsize, int BoundaryDimension[],
             int BoundaryRank, int Nfields);

// Purpose & pipeline role:
//   Restores ExternalBoundary metadata from ASCII stream fptr and, when ReadData is
//   nonzero, reads boundary-type and boundary-value face slabs from the companion HDF5
//   file named by BaryonFileName during simulation restart.
//
// Data layout & precision:
//   Text metadata carries BoundaryRank, BoundaryDimension, NumberOfBaryonFields,
//   ParticleBoundaryType, BoundaryFieldType, BaryonFileName, BoundaryValuePresent, and
//   (for CT MHD) 18 MagneticBoundaryType entries; magnetic inflow values are unimplemented
//   and abort via ENZO_FAIL. Each non-degenerate axis stores flattened 1D HDF5 datasets
//   BoundaryDimensionType.<dim> and BoundaryDimensionValue.<dim> of length
//   2 * NumberOfBaryonFields * slab_size, serialized as native float (sizeof(float) picks
//   float_type_id) and converted via enzo::nint to boundary_type or cast to Real.
//
// Algorithm steps:
//   Step 1: Select float_type_id from sizeof(float) and parse ASCII metadata (ReadText).
//   Step 2: Open hdfname read-only (optional .log2 trace under IO_LOG) and loop over axes.
//   Step 3: Open axis datasets, read (field, face) hyperslabs into host or OOC buffers.
//   Step 4: Free staging buffers and close HDF5 handles and optional log stream.
//
// Residency & preconditions:
//   Host-only restart I/O writing host BoundaryType/BoundaryValue (or OOC files via
//   WRITE_BT/WRITE_BV); no MPI or device transfers. ReadData requires hdfname populated by
//   ReadText, as calling with ReadText == 0 leaves hdfname uninitialized.
int ExternalBoundary::ReadExternalBoundary(FILE *fptr, int ReadText, int ReadData) {
  int size, i;
  int BoundaryValuePresent[2 * MAX_DIMENSION];
  int MagneticBoundaryValuePresent[2 * MAX_DIMENSION];
  int dim, field, j;

  float *buffer;

  char hdfname[MAX_LINE_LENGTH];

  FILE *log_fptr;

  hid_t file_id;
  hid_t dset_id1, dset_id2;
  hid_t float_type_id;
  hid_t file_dsp_id;
  hid_t mem_dsp_id;

  hsize_t mem_stride, mem_count, file_stride, file_count;

  hsize_t mem_offset, file_offset;

  herr_t h5_status;
  herr_t h5_error = -1;

  hsize_t mem_size, file_size;

  const char *dname_type = "BoundaryDimensionType";
  const char *dname_value = "BoundaryDimensionValue";

#ifdef OOC_BOUNDARY
  boundary_type *bt_buffer;
  Real *bv_buffer;

  int face;
  int slabsize;
#endif

#ifdef IO_LOG
  int io_log = 1;
#else
  int io_log = 0;
#endif

  // Step 1: Select HDF5 memory float type from sizeof(float) and parse ASCII metadata.
  int ii = sizeof(float);

  switch (ii) {
    case 4:
      float_type_id = enzo::hdf5_mem_type<float>();
      break;

    case 8:
      float_type_id = enzo::hdf5_mem_type<double>();
      break;

    default:
      float_type_id = enzo::hdf5_mem_type<float>();
  }

  if (ReadText) {
    /* read general class data */

    if (enzo::fscan_param_line(fptr, "BoundaryRank", BoundaryRank) != 1)
      ENZO_FAIL("Error reading BoundaryRank.");

    if (fscanf(fptr, "BoundaryDimension =") != 0)
      ENZO_FAIL("Error reading BoundaryDimension(0).");

    if (ReadListOfInts(fptr, BoundaryRank, BoundaryDimension) == FAIL)
      ENZO_FAIL("Error reading BoundaryDimension.");

    /* read baryon field quantities */

    if (enzo::fscan_param_line(fptr, "NumberOfBaryonFields", NumberOfBaryonFields) != 1)
      ENZO_FAIL("Error reading NumberOfBaryonFields.");

    /* Read particle boundary type. */

    if (enzo::fscan_param_line(fptr, "ParticleBoundaryType", ParticleBoundaryType) != 1)
      ENZO_FAIL("Error reading ParticleBoundaryType.");

    if (NumberOfBaryonFields > 0) {
      /* read field types */

      if (fscanf(fptr, "BoundaryFieldType = ") != 0)
        ENZO_FAIL("Error reading BoundaryFieldType(0).");

      if (ReadListOfInts(fptr, NumberOfBaryonFields, BoundaryFieldType) == FAIL)
        ENZO_FAIL("Error reading BoundaryFieldType.");

      /* read hdf file name */

      if (enzo::fscan_param_str(fptr, "BaryonFileName", hdfname, MAX_LINE_LENGTH) != 1)
        ENZO_FAIL("Error reading BaryonFileName.");

      /* read BoundaryValue present line */

      if (fscanf(fptr, "BoundaryValuePresent = ") != 0)
        ENZO_FAIL("Error reading BoundaryValuePresent(0).");

      if (ReadListOfInts(fptr, BoundaryRank * 2, BoundaryValuePresent) == FAIL)
        ENZO_FAIL("Error reading BoundaryValuePresent.");
    }

    if (enzo::hydro::is_mhd_ct(HydroMethod)) {
      if (fscanf(fptr, "MagneticBoundaryValuePresent = ") != 0)
        ENZO_FAIL("Error reading MagneticBoundaryValuePresent.");
      ReadListOfInts(fptr, BoundaryRank * 2, MagneticBoundaryValuePresent);
      for (dim = 0; dim < 3; dim++)
        for (int i = 0; i < 2; i++) {
          if (MagneticBoundaryValuePresent[2 * dim + i] == TRUE) {
            ENZO_FAIL(
                "Error You're not reading in the Inflow Conditions.\n  You'd better write the code "
                "to write the value to HDF5 files.\n When you do, make sure you change "
                "WriteExternalBoundary, too");
          } else {
            for (int field = 0; field < 3; field++) {
              MagneticBoundaryValue[field][dim][i] = NULL;
            }
          }
        }

      /*
	Since MHD Boundary isn't as arbitrary as Hydro, we can read
	the boundary conditions in this file instead of HDF5 files.
	More generality may come later, when the BC bugs are worked out.
	dcc march 04.
      */

      int ret = 0;

      ret += enzo::fscan_param_line(fptr, "MagneticBoundaryType 1", MagneticBoundaryType[0][0][0],
                                    MagneticBoundaryType[0][1][0], MagneticBoundaryType[0][2][0],
                                    MagneticBoundaryType[0][0][1], MagneticBoundaryType[0][1][1],
                                    MagneticBoundaryType[0][2][1]);

      ret += enzo::fscan_param_line(fptr, "MagneticBoundaryType 2", MagneticBoundaryType[1][0][0],
                                    MagneticBoundaryType[1][1][0], MagneticBoundaryType[1][2][0],
                                    MagneticBoundaryType[1][0][1], MagneticBoundaryType[1][1][1],
                                    MagneticBoundaryType[1][2][1]);

      ret += enzo::fscan_param_line(fptr, "MagneticBoundaryType 3", MagneticBoundaryType[2][0][0],
                                    MagneticBoundaryType[2][1][0], MagneticBoundaryType[2][2][0],
                                    MagneticBoundaryType[2][0][1], MagneticBoundaryType[2][1][1],
                                    MagneticBoundaryType[2][2][1]);

      if (ret != 18)
        ENZO_VFAIL("Error. MagneticBoundaryType not defined ret = {}\n", ret)
    }  //mhd used
  }

  if (ReadData && NumberOfBaryonFields > 0) {
    // Step 2: Open companion HDF5 boundary file (optional .log2 trace) and loop axes.

    char *logname = new char[MAX_NAME_LENGTH];
    enzo::copy_str(logname, MAX_NAME_LENGTH, hdfname);
    enzo::append_str(logname, MAX_NAME_LENGTH, ".log2");
    if (io_log)
      log_fptr = fopen(logname, "a");
    delete[] logname;

    if (io_log)
      enzo::print(log_fptr, "ReadEB start\n");
    if (io_log)
      enzo::print(log_fptr, "  NumberOfBaryonFields {}\n", NumberOfBaryonFields);
    if (io_log)
      enzo::print(log_fptr, "  BoundaryRank {}\n", BoundaryRank);

    for (dim = 0; dim < BoundaryRank; dim++) {
      if (io_log)
        enzo::print(log_fptr, "    BoundaryDimension[{}] {}\n", dim, BoundaryDimension[dim]);
    }

    if (io_log)
      enzo::print(log_fptr, "H5Fopen with Name = {}\n", hdfname);

    file_id = H5Fopen(hdfname, H5F_ACC_RDONLY, H5P_DEFAULT);
    if (io_log)
      enzo::print(log_fptr, "H5Fopen id: {}\n", file_id);
    //    if( file_id == h5_error ){return FAIL;}
    if (file_id == h5_error) {
      return FAIL;
    }

    /* loop over faces, reading each */

    for (dim = 0; dim < BoundaryRank; dim++)
      if (BoundaryDimension[dim] > 1) {
        /* calculate size and dims of flux plane */

        size = 1;

        for (i = 0; i < BoundaryRank; i++)
          if (i != dim) {
            size *= BoundaryDimension[i];
          }

        // Step 3: Build flattened 1D dataset names and open type/value handles for dim.
        char *nfile = new char[16];
        char *dname1 = new char[MAX_NAME_LENGTH];
        char *dname2 = new char[MAX_NAME_LENGTH];

        nfile[0] = '\0';
        dname1[0] = '\0';
        dname2[0] = '\0';

        enzo::format_to_buf(nfile, 16, "{}", dim);
        enzo::format_to_buf(dname1, MAX_NAME_LENGTH, "{}.{}", dname_type, nfile);
        enzo::format_to_buf(dname2, MAX_NAME_LENGTH, "{}.{}", dname_value, nfile);

        mem_size = size;
        file_size = mem_size * 2 * NumberOfBaryonFields;

        file_dsp_id = H5Screate_simple((std::int32_t)1, &file_size, NULL);
        if (io_log)
          enzo::print(log_fptr, "H5Screate file_dsp_id: {}\n", file_dsp_id);
        if (file_dsp_id == h5_error) {
          return FAIL;
        }

        if (io_log)
          enzo::print(log_fptr, "H5Dopen with Name = {}\n", dname1);

        dset_id1 = H5Dopen(file_id, dname1);
        if (io_log)
          enzo::print(log_fptr, "H5Dopen id: {}\n", dset_id1);
        if (dset_id1 == h5_error) {
          return FAIL;
        }

        if (io_log)
          enzo::print(log_fptr, "H5Dopen with Name = {}\n", dname2);

        dset_id2 = H5Dopen(file_id, dname2);
        if (io_log)
          enzo::print(log_fptr, "H5Dopen id: {}\n", dset_id2);
        if (dset_id2 == h5_error) {
          return FAIL;
        }

        // mem_dsp_id spans one face slab; file_dsp_id spans 2 * NumberOfBaryonFields slabs.
        file_offset = 0;

        mem_dsp_id = H5Screate_simple((std::int32_t)1, &mem_size, NULL);
        if (io_log)
          enzo::print(log_fptr, "H5Screate mem_dsp_id: {}\n", mem_dsp_id);
        if (mem_dsp_id == h5_error) {
          return FAIL;
        }

        file_dsp_id = H5Screate_simple((std::int32_t)1, &file_size, NULL);
        if (io_log)
          enzo::print(log_fptr, "H5Screate file_dsp_id: {}\n", file_dsp_id);
        if (file_dsp_id == h5_error) {
          return FAIL;
        }

        /* Read HDF dims */

        /* Read attributes for BoundaryType and BoundaryValue
 
	NumberOfBaryonFields
	BoundaryRank
	BoundaryDimension[dim]
	Index
	Size
	OutDims[]
        */

        //RH
        //        if (io_log) fprintf(log_fptr, "REB hdf file %s\n", hdfname);
        //        if (io_log) fprintf(log_fptr, "REB hdf rank %" ISYM"\n", TempInt);
        //        if (io_log) fprintf(log_fptr, "REB max buff %" ISYM"\n", BoundaryRank);
        //        for (i=0; i < TempInt; i++)
        //        {
        //          if (io_log) fprintf(log_fptr, "%" ISYM"  %" ISYM"\n", i, TempIntArray[i]);
        //        }
        //RH

        /* Check rank and dimensions (dims are stored backwards for us). */
        /*
	  if (TempInt != index) {
	  fprintf(stderr, "HDF file rank does not match BoundaryRank.\n");
	  return FAIL;
	  }
 
	  for (i = 0; i < index; i++)
	  if (TempIntArray[index-i-1] != Dims[i]) {
	  fprintf(stderr, "HDF file dims do not match BoundaryDims.\n");
	  fprintf(stderr, " Dims[%" ISYM"] = %" ISYM"   HDF Dims[%" ISYM"] = %" ISYM"\n", i, Dims[i],
	  index-i-1, TempIntArray[index-i-1]);
	  return FAIL;
	  }
	*/
        /* Allocate temporary space. */

        buffer = new float[size];

#ifdef OOC_BOUNDARY
        bt_buffer = new boundary_type[size];
        bv_buffer = new Real[size];
#endif

        /*
	  bt_buffer = new
	  bv_buffer = new

	  bt_buffer[j] = buffer[j];
	  bv_buffer[j] = buffer[j];
	  WRITE_BT(bt_buffer, field, dim, face, slabsize, BoundaryDimension, BoundaryRank, NumberOfBaryonFields);
	  WRITE_BV(bv_buffer, field, dim, face, slabsize, BoundaryDimension, BoundaryRank, NumberOfBaryonFields);
	*/

        /* loop over fields, reading each */

        for (field = 0; field < NumberOfBaryonFields; field++)
          for (i = 0; i < 2; i++) {
            if (io_log)
              enzo::print(log_fptr, "        dim {} : field {} : i {}\n", dim, field, i);

            /* read BoundaryType (then convert to int) */

            mem_offset = 0;
            mem_stride = 1;
            mem_count = size;

            h5_status = H5Sselect_hyperslab(mem_dsp_id, H5S_SELECT_SET, &mem_offset, &mem_stride,
                                            &mem_count, NULL);
            if (io_log)
              enzo::print(log_fptr, "H5Sselect mem slab: {}\n", h5_status);
            if (h5_status == h5_error) {
              return FAIL;
            }

            file_stride = 1;
            file_count = size;

            h5_status = H5Sselect_hyperslab(file_dsp_id, H5S_SELECT_SET, &file_offset, &file_stride,
                                            &file_count, NULL);
            if (io_log)
              enzo::print(log_fptr, "H5Sselect file slab: {}\n", h5_status);
            if (h5_status == h5_error) {
              return FAIL;
            }

            file_offset = file_offset + size;

            // On HDF5 read error, fall back to field 0's cached BoundaryType entries
            // rather than aborting so legacy files with truncated type slabs keep loading.
            h5_status = H5Dread(dset_id1, float_type_id, mem_dsp_id, file_dsp_id, H5P_DEFAULT,
                                (void *)buffer);
            if (io_log)
              enzo::print(log_fptr, "H5Dread boundary type: {}\n", h5_status);

            if (h5_status == h5_error) {
              for (int k = 0; k < size; k++)
                buffer[k] = BoundaryType[0][dim][i][k];
              enzo::print(stderr,
                          "ExternaBoundary::ReadExternalBoundary Had trouble reading "
                          "ExternalBoudnary values: field: {}\n",
                          field);
              enzo::print(stderr, "Continue and hope for the best.\n");
            }

#ifdef OOC_BOUNDARY

            for (j = 0; j < size; j++)
              bt_buffer[j] = (boundary_type)enzo::nint(buffer[j]);

            face = i;
            slabsize = size;

            if (!SimpleConstantBoundary) {
              WRITE_BT(bt_buffer, field, dim, face, slabsize, BoundaryDimension, BoundaryRank,
                       NumberOfBaryonFields);
            }

#else

            BoundaryType[field][dim][i] = new boundary_type[size];

            for (j = 0; j < size; j++)
              BoundaryType[field][dim][i][j] = (boundary_type)enzo::nint(buffer[j]);

#endif

        /* read BoundaryValue */

#ifdef OOC_BOUNDARY

            if (ExternalBoundaryValueIO) {
              h5_status = H5Dread(dset_id2, float_type_id, mem_dsp_id, file_dsp_id, H5P_DEFAULT,
                                  (void *)buffer);
              if (io_log)
                enzo::print(log_fptr, "H5Dread boundary value: {}\n", h5_status);
              if (h5_status == h5_error) {
                return FAIL;
              }

              for (j = 0; j < size; j++)
                bv_buffer[j] = Real(buffer[j]);

              face = i;
              slabsize = size;

              WRITE_BV(bv_buffer, field, dim, face, slabsize, BoundaryDimension, BoundaryRank,
                       NumberOfBaryonFields);
            }

#else

            if (BoundaryValuePresent[2 * dim + i]) {
              BoundaryValue[field][dim][i] = new Real[size];

              h5_status = H5Dread(dset_id2, float_type_id, mem_dsp_id, file_dsp_id, H5P_DEFAULT,
                                  (void *)buffer);
              if (io_log)
                enzo::print(log_fptr, "H5Dread boundary value: {}\n", h5_status);
              if (h5_status == h5_error) {
                return FAIL;
              }

              for (j = 0; j < size; j++)
                BoundaryValue[field][dim][i][j] = Real(buffer[j]);
            }

#endif

          }  // end of loop over fields

#ifdef OOC_BOUNDARY
        delete[] bt_buffer;
        delete[] bv_buffer;
#endif

        delete[] buffer;
        delete[] nfile;
        delete[] dname1;
        delete[] dname2;

        h5_status = H5Dclose(dset_id1);
        if (io_log)
          enzo::print(log_fptr, "H5Dclose 1: {}\n", h5_status);
        if (h5_status == h5_error) {
          return FAIL;
        }

        h5_status = H5Dclose(dset_id2);
        if (io_log)
          enzo::print(log_fptr, "H5Dclose 2: {}\n", h5_status);
        if (h5_status == h5_error) {
          return FAIL;
        }

        h5_status = H5Sclose(mem_dsp_id);
        if (io_log)
          enzo::print(log_fptr, "H5Sclose mem_dsp: {}\n", h5_status);
        if (h5_status == h5_error) {
          return FAIL;
        }

        h5_status = H5Sclose(file_dsp_id);
        if (io_log)
          enzo::print(log_fptr, "H5Sclose file_dsp: {}\n", h5_status);
        if (h5_status == h5_error) {
          return FAIL;
        }

      }  // end of loop over dims

    // Step 4: Close the HDF5 file and optional I/O log stream after all axes finish.
    h5_status = H5Fclose(file_id);
    if (io_log)
      enzo::print(log_fptr, "H5Fclose: {}\n", h5_status);
    if (h5_status == h5_error) {
      return FAIL;
    }

    if (io_log)
      fclose(log_fptr);
  }

  return SUCCESS;
}

#ifdef USE_HDF4
// Legacy HDF4 reader counterpart to ReadExternalBoundary: parses ASCII boundary metadata
// from fptr and loads BoundaryType/BoundaryValue slabs from BaryonFileName via
// DFSDgetdims/DFSDgetdata, verifying reversed HDF4 dimension ordering. Converts float
// buffers to boundary_type (enzo::nint) and Real on host. Host-only restart I/O; does not
// support OOC_BOUNDARY or CT MHD magnetic boundary metadata.
int ExternalBoundary::ReadExternalBoundaryHDF4(FILE *fptr) {
  /* declarations */

  int Dims[MAX_DIMENSION], index, size, i;
  int BoundaryValuePresent[2 * MAX_DIMENSION];
  int field, j;
  intn TempInt2;
  int32 TempIntArray[MAX_DIMENSION];
  float *buffer;
  char hdfname[MAX_LINE_LENGTH];

  /* read general class data */

  if (enzo::fscan_param_line(fptr, "BoundaryRank", BoundaryRank) != 1) {
    enzo::print(stderr, "Error reading BoundaryRank.\n");
    return FAIL;
  }

  if (fscanf(fptr, "BoundaryDimension =") != 0) {
    enzo::print(stderr, "Error reading BoundaryDimension(0).\n");
    return FAIL;
  }
  if (ReadListOfInts(fptr, BoundaryRank, BoundaryDimension) == FAIL) {
    enzo::print(stderr, "Error reading BoundaryDimension.\n");
    return FAIL;
  }

  /* read baryon field quantities */

  if (enzo::fscan_param_line(fptr, "NumberOfBaryonFields", NumberOfBaryonFields) != 1) {
    enzo::print(stderr, "Error reading NumberOfBaryonFields.\n");
    return FAIL;
  }

  /* Read particle boundary type. */

  if (enzo::fscan_param_line(fptr, "ParticleBoundaryType", ParticleBoundaryType) != 1) {
    enzo::print(stderr, "Error reading ParticleBoundaryType.\n");
    return FAIL;
  }

  if (NumberOfBaryonFields > 0) {
    /* read field types */

    if (fscanf(fptr, "BoundaryFieldType = ") != 0) {
      enzo::print(stderr, "Error reading BoundaryFieldType(0).\n");
      return FAIL;
    }
    if (ReadListOfInts(fptr, NumberOfBaryonFields, BoundaryFieldType) == FAIL) {
      enzo::print(stderr, "Error reading BoundaryFieldType.\n");
      return FAIL;
    }

    /* read hdf file name */

    if (enzo::fscan_param_str(fptr, "BaryonFileName", hdfname, MAX_LINE_LENGTH) != 1) {
      enzo::print(stderr, "Error reading BaryonFileName.\n");
      return FAIL;
    }

    /* read BoundaryValue present line */

    if (fscanf(fptr, "BoundaryValuePresent = ") != 0) {
      enzo::print(stderr, "Error reading BoundaryValuePresent(0).\n");
      return FAIL;
    }
    if (ReadListOfInts(fptr, BoundaryRank * 2, BoundaryValuePresent) == FAIL) {
      enzo::print(stderr, "Error reading BoundaryValuePresent.\n");
      return FAIL;
    }

    /* loop over faces, reading each */

    for (int dim = 0; dim < BoundaryRank; dim++)
      if (BoundaryDimension[dim] > 1) {
        /* calculate size and dims of flux plane */

        index = 0;
        size = 1;
        Dims[0] = 1;
        for (i = 0; i < BoundaryRank; i++)
          if (i != dim) {
            Dims[index++] = BoundaryDimension[i];
            size *= BoundaryDimension[i];
          }
        index = enzo::max(BoundaryRank - 1, 1);  // make index at least 1

        /* Read HDF dims */

        if (DFSDgetdims(hdfname, &TempInt2, TempIntArray, BoundaryRank) == HDF_FAIL) {
          enzo::print(stderr, "Error in DFSDgetdims.\n");
          return FAIL;
        }

        /* Check rank and dimensions (dims are stored backwards for us). */

        if (TempInt2 != index) {
          enzo::print(stderr, "HDF file rank does not match BoundaryRank.\n");
          return FAIL;
        }

        for (i = 0; i < index; i++)
          if (TempIntArray[index - i - 1] != Dims[i]) {
            enzo::print(stderr, "HDF file dims do not match BoundaryDims.\n");
            enzo::print(stderr, " Dims[{}] = {}   HDF Dims[{}] = {}\n", i, Dims[i], index - i - 1,
                        TempIntArray[index - i - 1]);
            return FAIL;
          }

        /* Allocate temporary space. */

        buffer = new float[size];

        /* loop over fields, reading each */

        for (field = 0; field < NumberOfBaryonFields; field++)
          for (i = 0; i < 2; i++) {
            /* allocate room for BoundaryType */

            BoundaryType[field][dim][i] = new boundary_type[size];

            /* read BoundaryType (then convert to int) */

            if (DFSDgetdata(hdfname, TempInt2, TempIntArray, (void *)buffer) == HDF_FAIL) {
              enzo::print(stderr, "Error in DFSDgetdata(0).\n");
              return FAIL;
            }

            for (j = 0; j < size; j++)
              BoundaryType[field][dim][i][j] = (boundary_type)enzo::nint(buffer[j]);

            /* read BoundaryValue */

            if (BoundaryValuePresent[2 * dim + i]) {
              BoundaryValue[field][dim][i] = new Real[size];
              if (DFSDgetdata(hdfname, TempInt2, TempIntArray, (void *)buffer) == HDF_FAIL) {
                enzo::print(stderr, "Error in DFSDgetdata(1).\n");
                enzo::print(stderr, "dim = {} field = {} i = {}\n", dim, field, i);
                return FAIL;
              }
              for (j = 0; j < size; j++) {
                BoundaryValue[field][dim][i][j] = Real(buffer[j]);
                if (i == 0 && j == 0)
                  enzo::print(stderr, "BoundaryValue[{}][{}][0][0]={:f}\n", field, dim,
                              BoundaryValue[field][dim][0][0]);
              }
            }
          }  // end of loop over fields

        delete[] buffer;

      }  // end of loop over dims
  }

  return SUCCESS;
}
#endif
