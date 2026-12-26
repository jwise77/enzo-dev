/***********************************************************************
/
/  EXTERNAL BOUNDARY CLASS (WRITE THE EXTERNAL BOUNDARY VALUES)
/
/  written by: Greg Bryan / Robert Harkness
/  date:       November, 1994
/  modified1:  Robert Harkness
/  date:       February, 2004
/              Direct or indirect SRB driver
/  modified2:  Robert Harkness
/  date:       November, 2005
/              Out-of-core handling for the boundary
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
#include "EnzoHydroConfig.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
void my_exit(int status);

// HDF5 and helper function prototypes

void WriteListOfInts(FILE *fptr, int N, int nums[]);
void WriteListOfFloats(FILE *fptr, int N, Real floats[]);

int READ_BT(boundary_type *bt_buffer, int field, int dim, int face, int slabsize,
            int BoundaryDimension[], int BoundaryRank, int Nfields);
int READ_BV(Real *bv_buffer, int field, int dim, int face, int slabsize, int BoundaryDimension[],
            int BoundaryRank, int Nfields);

// Purpose & pipeline role:
//   Serializes ExternalBoundary metadata to ASCII stream fptr and, when
//   NumberOfBaryonFields > 0, creates companion HDF5 file hdfname holding per-axis
//   BoundaryType and BoundaryValue face slabs during output/checkpoint writing.
//
// File layout & precision:
//   Emits BoundaryRank, BoundaryDimension, NumberOfBaryonFields, ParticleBoundaryType,
//   BoundaryFieldType, BaryonFileName, BoundaryValuePresent, and (for CT MHD)
//   MagneticBoundaryValuePresent plus 18 MagneticBoundaryType entries; non-null magnetic
//   inflow arrays are unimplemented and return FAIL. Each non-degenerate axis creates 1D
//   datasets BoundaryDimensionType.<dim> and BoundaryDimensionValue.<dim> of length
//   2 * NumberOfBaryonFields * slab_size using native float types selected from
//   sizeof(float) (values cast to float on write), with metadata attributes on dset_id1.
//
// Algorithm steps:
//   Step 1: Zero metadata arrays, pick HDF5 float types, and write ASCII header fields.
//   Step 2: Create hdfname (optional .log trace under IO_LOG) and loop non-degenerate axes.
//   Step 3: Create flattened 1D axis datasets, attach metadata attributes, allocate slabs.
//   Step 4: Write (field, face) hyperslabs (in-core or OOC READ_BT/READ_BV) and close HDF5.
//
// Residency & preconditions:
//   Host-only checkpoint I/O on host-resident boundary arrays (or OOC files); no MPI or
//   device transfers. Calls ENZO_FAIL on H5Fcreate failure and my_exit(EXIT_FAILURE) on
//   subsequent HDF5 errors.
int ExternalBoundary::WriteExternalBoundary(FILE *fptr, const char *hdfname) {
  int dim, field, i, j, index, size;
  int BoundaryValuePresent[MAX_DIMENSION * 2], Temp[MAX_DIMENSION];
  float *buffer;

  FILE *log_fptr;

  hid_t file_id;
  hid_t dset_id1, dset_id2;
  hid_t float_type_id;
  hid_t file_type_id;
  hid_t attr_id;
  hid_t attr_dsp_id;
  hid_t file_dsp_id;
  hid_t mem_dsp_id;

  hsize_t mem_stride, mem_count, file_stride, file_count;

  hsize_t mem_offset, file_offset;

  herr_t h5_status;
  herr_t h5_error = -1;

  hsize_t OutDims[MAX_DIMENSION];
  hsize_t mem_size, file_size;
  hsize_t n_attr;

  int Dims[MAX_DIMENSION];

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

  // Step 1: Zero dimension arrays, choose HDF5 float types, and emit ASCII metadata.
  for (dim = 0; dim < MAX_DIMENSION; dim++)
    Dims[dim] = OutDims[dim] = 0;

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

  // Save general class data

  enzo::print(fptr, "BoundaryRank         = {}\n", BoundaryRank);
  enzo::print(fptr, "BoundaryDimension    = ");

  WriteListOfInts(fptr, BoundaryRank, BoundaryDimension);

  // Save baryon field quantities

  enzo::print(fptr, "NumberOfBaryonFields = {}\n", NumberOfBaryonFields);

  // Save particle boundary type

  enzo::print(fptr, "ParticleBoundaryType = {}\n", ParticleBoundaryType);

  if (NumberOfBaryonFields > 0) {
    enzo::print(fptr, "BoundaryFieldType    = ");

    WriteListOfInts(fptr, NumberOfBaryonFields, BoundaryFieldType);

    enzo::print(fptr, "BaryonFileName       = {}\n", hdfname);

    // Write out information about the BoundaryValue fields

    for (dim = 0; dim < BoundaryRank; dim++)
      for (i = 0; i < 2; i++)
        if (BoundaryValue[0][dim][i] == NULL)
          BoundaryValuePresent[2 * dim + i] = FALSE;
        else
          BoundaryValuePresent[2 * dim + i] = TRUE;

    enzo::print(fptr, "BoundaryValuePresent = ");

    WriteListOfInts(fptr, BoundaryRank * 2, BoundaryValuePresent);

    char *logname = new char[MAX_NAME_LENGTH];

    if (enzo::hydro::is_mhd_ct(HydroMethod)) {
      for (dim = 0; dim < BoundaryRank; dim++)
        for (i = 0; i < 2; i++) {
          if (MagneticBoundaryValue[0][dim][i] == NULL)
            BoundaryValuePresent[2 * dim + i] = FALSE;
          else {
            BoundaryValuePresent[2 * dim + i] = TRUE;
            enzo::print(stderr, "Error You're not writing out the Inflow Conditions.\n");
            enzo::print(stderr, "You'd better write that\n");
            enzo::print(stderr, "MagneticBV[0][{}][{}] ", dim, i);
            return FAIL;
          }
        }
      enzo::print(fptr, "MagneticBoundaryValuePresent = ");
      WriteListOfInts(fptr, BoundaryRank * 2, BoundaryValuePresent);

      /* Since MHD Boundary isn't as arbitrary as Hydro, we can write
	 the boundary conditions in this file. */
      int *buffer2, index2 = 0;
      buffer2 = new int[6];

      for (int field = 0; field < 3; field++) {
        enzo::print(fptr, "MagneticBoundaryType {}      = ", field + 1);
        for (int face = 0; face < 2; face++)
          for (int axis = 0; axis < 3; axis++) {
            buffer2[index2++] = (int)MagneticBoundaryType[field][axis][face];
          }
        WriteListOfInts(fptr, 6, buffer2);
        index2 = 0;
      }  //field
      delete[] buffer2;
    }

    // Step 2: Create/truncate hdfname (optional .log trace) and iterate active axes.
    enzo::copy_str(logname, MAX_NAME_LENGTH, hdfname);
    enzo::append_str(logname, MAX_NAME_LENGTH, ".log");
    if (io_log)
      log_fptr = fopen(logname, "a");
    delete[] logname;

    if (io_log)
      enzo::print(log_fptr, "WriteEB start\n");
    if (io_log)
      enzo::print(log_fptr, "  NumberOfBaryonFields {}\n", NumberOfBaryonFields);
    if (io_log)
      enzo::print(log_fptr, "  BoundaryRank {}\n", BoundaryRank);

    for (dim = 0; dim < BoundaryRank; dim++) {
      if (io_log)
        enzo::print(log_fptr, "    BoundaryDimension[{}] {}\n", dim, BoundaryDimension[dim]);
    }

    if (io_log)
      enzo::print(log_fptr, "H5Fcreate with Name = {}\n", hdfname);

    file_id = H5Fcreate(hdfname, H5F_ACC_TRUNC, H5P_DEFAULT, H5P_DEFAULT);
    if (io_log)
      enzo::print(log_fptr, "H5Fcreate id: {}\n", file_id);
    if (file_id == h5_error)
      ENZO_FAIL("Could not create boundary file");

    for (dim = 0; dim < BoundaryRank; dim++)
      if (BoundaryDimension[dim] > 1) {
        // Calculate size and dims of flux plane

        index = 0;
        size = 1;
        Temp[0] = 1;

        for (i = 0; i < BoundaryRank; i++)
          if (i != dim) {
            Temp[index++] = BoundaryDimension[i];
            size *= BoundaryDimension[i];
          }

        index = enzo::max(BoundaryRank - 1, 1);  // make index at least 1

        // Reverse outdims (for HDF)

        for (i = 0; i < index; i++)
          OutDims[index - i - 1] = Temp[i];

        for (i = 0; i < index; i++) {
          Dims[i] = BoundaryDimension[i];
        }

        if (io_log)
          enzo::print(log_fptr, "    Index {}\n", index);
        for (i = 0; i < index; i++) {
          if (io_log)
            enzo::print(log_fptr, "      OutDims[{}] {}\n", i, (int)OutDims[i]);
        }
        if (io_log)
          enzo::print(log_fptr, "    Size {}\n", size);

        char *nfile = new char[16];
        char *dname1 = new char[MAX_NAME_LENGTH];
        char *dname2 = new char[MAX_NAME_LENGTH];

        nfile[0] = '\0';
        dname1[0] = '\0';
        dname2[0] = '\0';

        enzo::format_to_buf(nfile, 16, "{}", dim);
        enzo::format_to_buf(dname1, MAX_NAME_LENGTH, "{}.{}", dname_type, nfile);
        enzo::format_to_buf(dname2, MAX_NAME_LENGTH, "{}.{}", dname_value, nfile);

        // Step 3: Create flattened 1D type/value datasets (2 * Nfields slabs per axis).
        mem_size = size;
        file_size = mem_size * 2 * NumberOfBaryonFields;

        file_dsp_id = H5Screate_simple((std::int32_t)1, &file_size, NULL);
        if (io_log)
          enzo::print(log_fptr, "H5Screate file_dsp_id: {}\n", file_dsp_id);
        if (file_dsp_id == h5_error) {
          my_exit(EXIT_FAILURE);
        }

        if (io_log)
          enzo::print(log_fptr, "H5Dcreate with Name = {}\n", dname1);

        dset_id1 = H5Dcreate(file_id, dname1, file_type_id, file_dsp_id, H5P_DEFAULT);
        if (io_log)
          enzo::print(log_fptr, "H5Dcreate id: {}\n", dset_id1);
        if (dset_id1 == h5_error) {
          my_exit(EXIT_FAILURE);
        }

        if (io_log)
          enzo::print(log_fptr, "H5Dcreate with Name = {}\n", dname2);

        dset_id2 = H5Dcreate(file_id, dname2, file_type_id, file_dsp_id, H5P_DEFAULT);
        if (io_log)
          enzo::print(log_fptr, "H5Dcreate id: {}\n", dset_id2);
        if (dset_id2 == h5_error) {
          my_exit(EXIT_FAILURE);
        }

        file_offset = 0;

        mem_dsp_id = H5Screate_simple((std::int32_t)1, &mem_size, NULL);
        if (io_log)
          enzo::print(log_fptr, "H5Screate mem_dsp_id: {}\n", mem_dsp_id);
        if (mem_dsp_id == h5_error) {
          my_exit(EXIT_FAILURE);
        }

        file_dsp_id = H5Screate_simple((std::int32_t)1, &file_size, NULL);
        if (io_log)
          enzo::print(log_fptr, "H5Screate file_dsp_id: {}\n", file_dsp_id);
        if (file_dsp_id == h5_error) {
          my_exit(EXIT_FAILURE);
        }

        // Attributes for BoundaryType and BoundaryValue

        n_attr = 1;

        attr_dsp_id = H5Screate_simple((std::int32_t)1, &n_attr, NULL);
        if (io_log)
          enzo::print(log_fptr, "H5Screate_simple: {}\n", attr_dsp_id);
        if (attr_dsp_id == h5_error) {
          my_exit(EXIT_FAILURE);
        }

        attr_id = H5Acreate(dset_id1, "NumberOfBaryonFields", enzo::hdf5_file_type<int>(),
                            attr_dsp_id, H5P_DEFAULT);
        if (io_log)
          enzo::print(log_fptr, "H5Acreate: {}\n", attr_id);
        if (attr_id == h5_error) {
          my_exit(EXIT_FAILURE);
        }

        h5_status = H5Awrite(attr_id, enzo::hdf5_mem_type<int>(), &NumberOfBaryonFields);
        if (io_log)
          enzo::print(log_fptr, "H5Awrite: {}\n", h5_status);
        if (h5_status == h5_error) {
          my_exit(EXIT_FAILURE);
        }

        h5_status = H5Aclose(attr_id);
        if (io_log)
          enzo::print(log_fptr, "H5Aclose: {}\n", h5_status);
        if (h5_status == h5_error) {
          my_exit(EXIT_FAILURE);
        }

        // Write BoundaryRank and active face dimensionality (Index = max(rank - 1, 1)).
        attr_id = H5Acreate(dset_id1, "BoundaryRank", enzo::hdf5_file_type<int>(), attr_dsp_id,
                            H5P_DEFAULT);
        if (io_log)
          enzo::print(log_fptr, "H5Acreate: {}\n", attr_id);
        if (attr_id == h5_error) {
          my_exit(EXIT_FAILURE);
        }

        h5_status = H5Awrite(attr_id, enzo::hdf5_mem_type<int>(), &BoundaryRank);
        if (io_log)
          enzo::print(log_fptr, "H5Awrite: {}\n", h5_status);
        if (h5_status == h5_error) {
          my_exit(EXIT_FAILURE);
        }

        h5_status = H5Aclose(attr_id);
        if (io_log)
          enzo::print(log_fptr, "H5Aclose: {}\n", h5_status);
        if (h5_status == h5_error) {
          my_exit(EXIT_FAILURE);
        }

        attr_id =
            H5Acreate(dset_id1, "Index", enzo::hdf5_file_type<int>(), attr_dsp_id, H5P_DEFAULT);
        if (io_log)
          enzo::print(log_fptr, "H5Acreate: {}\n", attr_id);
        if (attr_id == h5_error) {
          my_exit(EXIT_FAILURE);
        }

        h5_status = H5Awrite(attr_id, enzo::hdf5_mem_type<int>(), &index);
        if (io_log)
          enzo::print(log_fptr, "H5Awrite: {}\n", h5_status);
        if (h5_status == h5_error) {
          my_exit(EXIT_FAILURE);
        }

        h5_status = H5Aclose(attr_id);
        if (io_log)
          enzo::print(log_fptr, "H5Aclose: {}\n", h5_status);
        if (h5_status == h5_error) {
          my_exit(EXIT_FAILURE);
        }

        // Write flattened slab cell count (Size), then recreate dataspace for vector attr.
        attr_id =
            H5Acreate(dset_id1, "Size", enzo::hdf5_file_type<int>(), attr_dsp_id, H5P_DEFAULT);
        if (io_log)
          enzo::print(log_fptr, "H5Acreate: {}\n", attr_id);
        if (attr_id == h5_error) {
          my_exit(EXIT_FAILURE);
        }

        h5_status = H5Awrite(attr_id, enzo::hdf5_mem_type<int>(), &size);
        if (io_log)
          enzo::print(log_fptr, "H5Awrite: {}\n", h5_status);
        if (h5_status == h5_error) {
          my_exit(EXIT_FAILURE);
        }

        h5_status = H5Aclose(attr_id);
        if (io_log)
          enzo::print(log_fptr, "H5Aclose: {}\n", h5_status);
        if (h5_status == h5_error) {
          my_exit(EXIT_FAILURE);
        }

        h5_status = H5Sclose(attr_dsp_id);
        if (io_log)
          enzo::print(log_fptr, "H5Sclose: {}\n", h5_status);
        if (h5_status == h5_error) {
          my_exit(EXIT_FAILURE);
        }

        n_attr = BoundaryRank;

        attr_dsp_id = H5Screate_simple((std::int32_t)1, &n_attr, NULL);
        if (io_log)
          enzo::print(log_fptr, "H5Screate_simple: {}\n", attr_dsp_id);
        if (attr_dsp_id == h5_error) {
          my_exit(EXIT_FAILURE);
        }

        // Store vector attribute BoundaryDimension (length BoundaryRank) on dset_id1.
        attr_id = H5Acreate(dset_id1, "BoundaryDimension", enzo::hdf5_file_type<int>(), attr_dsp_id,
                            H5P_DEFAULT);
        if (io_log)
          enzo::print(log_fptr, "H5Acreate: {}\n", attr_id);
        if (attr_id == h5_error) {
          my_exit(EXIT_FAILURE);
        }

        h5_status = H5Awrite(attr_id, enzo::hdf5_mem_type<int>(), Dims);
        if (io_log)
          enzo::print(log_fptr, "H5Awrite: {}\n", h5_status);
        if (h5_status == h5_error) {
          my_exit(EXIT_FAILURE);
        }

        h5_status = H5Aclose(attr_id);
        if (io_log)
          enzo::print(log_fptr, "H5Aclose: {}\n", h5_status);
        if (h5_status == h5_error) {
          my_exit(EXIT_FAILURE);
        }

        h5_status = H5Sclose(attr_dsp_id);
        if (io_log)
          enzo::print(log_fptr, "H5Sclose: {}\n", h5_status);
        if (h5_status == h5_error) {
          my_exit(EXIT_FAILURE);
        }

        // Allocate temporary space

        /*
    bt_buffer = new
    bv_buffer = new
    READ_BT(bt_buffer, field, dim, face, slabsize, BoundaryDimension, BoundaryRank, NumberOfBaryonFields);
    READ_BV(bv_buffer, field, dim, face, slabsize, BoundaryDimension, BoundaryRank, NumberOfBaryonFields);

    buffer[j] = static_cast<float>(bt_buffer[j]);
    buffer[j] = static_cast<float>(bv_buffer[j]);
*/

        buffer = new float[size];

#ifdef OOC_BOUNDARY
        bt_buffer = new boundary_type[size];
        bv_buffer = new Real[size];
#endif

        // Step 4: Write per-(field, face) type and value slabs, then free axis handles.
        for (field = 0; field < NumberOfBaryonFields; field++)
          for (i = 0; i < 2; i++) {
            if (io_log)
              enzo::print(log_fptr, "        dim {} : field {} : i {}\n", dim, field, i);

        // Write out BoundaryType (convert to float first)

#ifdef OOC_BOUNDARY

            face = i;
            slabsize = size;

            if (ExternalBoundaryTypeIO) {
              if (!SimpleConstantBoundary) {
                READ_BT(bt_buffer, field, dim, face, slabsize, BoundaryDimension, BoundaryRank,
                        NumberOfBaryonFields);
                for (j = 0; j < size; j++)
                  buffer[j] = float(bt_buffer[j]);
              } else {
                for (j = 0; j < size; j++)
                  buffer[j] = float(SimpleConstantBoundaryType);
              }
            }

#else

            for (j = 0; j < size; j++)
              buffer[j] = float(BoundaryType[field][dim][i][j]);
#endif

            // Select memory and contiguous file hyperslabs; advance file_offset by one slab.
            mem_offset = 0;
            mem_stride = 1;
            mem_count = size;

            h5_status = H5Sselect_hyperslab(mem_dsp_id, H5S_SELECT_SET, &mem_offset, &mem_stride,
                                            &mem_count, NULL);
            if (io_log)
              enzo::print(log_fptr, "H5Sselect mem slab: {}\n", h5_status);
            if (h5_status == h5_error) {
              my_exit(EXIT_FAILURE);
            }

            file_stride = 1;
            file_count = size;

            h5_status = H5Sselect_hyperslab(file_dsp_id, H5S_SELECT_SET, &file_offset, &file_stride,
                                            &file_count, NULL);
            if (io_log)
              enzo::print(log_fptr, "H5Sselect file slab: {}\n", h5_status);
            if (h5_status == h5_error) {
              my_exit(EXIT_FAILURE);
            }

            file_offset = file_offset + size;

            h5_status = H5Dwrite(dset_id1, float_type_id, mem_dsp_id, file_dsp_id, H5P_DEFAULT,
                                 (void *)buffer);
            if (io_log)
              enzo::print(log_fptr, "H5Dwrite boundary type: {}\n", h5_status);
            if (h5_status == h5_error) {
              my_exit(EXIT_FAILURE);
            }

        /* write out BoundaryValue */

#ifdef OOC_BOUNDARY

            if (ExternalBoundaryValueIO) {
              face = i;
              slabsize = size;

              READ_BV(bv_buffer, field, dim, face, slabsize, BoundaryDimension, BoundaryRank,
                      NumberOfBaryonFields);

              for (j = 0; j < size; j++)
                buffer[j] = float(bv_buffer[j]);

              h5_status = H5Dwrite(dset_id2, float_type_id, mem_dsp_id, file_dsp_id, H5P_DEFAULT,
                                   (void *)buffer);
              if (io_log)
                enzo::print(log_fptr, "H5Dwrite boundary value: {}\n", h5_status);
              if (h5_status == h5_error) {
                my_exit(EXIT_FAILURE);
              }
            }

#else

            if (BoundaryValue[field][dim][i] != NULL) {
              for (j = 0; j < size; j++)
                buffer[j] = float(BoundaryValue[field][dim][i][j]);

              h5_status = H5Dwrite(dset_id2, float_type_id, mem_dsp_id, file_dsp_id, H5P_DEFAULT,
                                   (void *)buffer);
              if (io_log)
                enzo::print(log_fptr, "H5Dwrite boundary value: {}\n", h5_status);
              if (h5_status == h5_error) {
                my_exit(EXIT_FAILURE);
              }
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
          my_exit(EXIT_FAILURE);
        }

        h5_status = H5Dclose(dset_id2);
        if (io_log)
          enzo::print(log_fptr, "H5Dclose 2: {}\n", h5_status);
        if (h5_status == h5_error) {
          my_exit(EXIT_FAILURE);
        }

        h5_status = H5Sclose(mem_dsp_id);
        if (io_log)
          enzo::print(log_fptr, "H5Sclose mem_dsp: {}\n", h5_status);
        if (h5_status == h5_error) {
          my_exit(EXIT_FAILURE);
        }

        h5_status = H5Sclose(file_dsp_id);
        if (io_log)
          enzo::print(log_fptr, "H5Sclose file_dsp: {}\n", h5_status);
        if (h5_status == h5_error) {
          my_exit(EXIT_FAILURE);
        }

      }  // end of loop over dims

    h5_status = H5Fclose(file_id);
    if (io_log)
      enzo::print(log_fptr, "H5Fclose: {}\n", h5_status);
    if (h5_status == h5_error) {
      my_exit(EXIT_FAILURE);
    }

    if (io_log)
      fclose(log_fptr);
  }

  return SUCCESS;
}
