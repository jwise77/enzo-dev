/***********************************************************************
/
/  READ AN HDF5 FILE
/
/  written by: Robert Harkness
/  date:       June 2002
/  modified1:  Robert Harkness (for 64-bit Inits)
/  date:       December 2003
/              April 2008
/              May 2008
/
/  PURPOSE:
/    Shared HDF5 field and attribute reader for inits / cosmology ICs.
/
/  RETURNS: SUCCESS or FAIL
/
************************************************************************/

#include <hdf5.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "InitsReadFile.h"

namespace enzo {

/*
 * ReadInitsHdf5Field
 *
 * Purpose:
 *   Read a 1D, 2D, or 3D HDF5 field component (`Part` of `Npart`) generated
 *   by `inits` or cosmology IC tools into a ghost-padded destination buffer,
 *   or return the raw packed active slab when `buffer == NULL`.
 *
 * HDF5 Layout & Axis Ordering:
 *   Datasets carry `Component_Rank`, `Component_Size`, `Rank`, and
 *   `Dimensions` attributes. The on-disk dataspace has rank `Rank + 1` with
 *   component index on axis 0 and spatial extents reversed relative to C
 *   column order: `Slab_Dims[1..Rank] = field_dims_attr[Rank - 1 .. 0]`.
 *   Parallel sub-region reads reverse `BufferOffset` and active counts via
 *   `Rank - dim` to match `Slab_Dims`, while the serial branch reads the
 *   full dataset with unreversed `TempIntArray[dim - 1]` counts. Active
 *   values are scattered as `OutT` into `buffer` indexed with `Dim[0]`
 *   fastest (`k * Dim[0] * Dim[1] + j * Dim[0] + i`).
 *
 * Algorithm Steps:
 *   Step 1: Open per-rank diagnostic log (`RHlog.<pid>`) when `IO_LOG` is on.
 *   Step 2: Open the HDF5 file read-only and open the dataset of the same name.
 *   Step 3: Read dataset attributes and build the extended `(Rank + 1)` shape.
 *   Step 4: Validate rank (1-3), `Component_Rank`, and serial dimensions.
 *   Step 5: Allocate the contiguous packed read buffer `*tempbuffer`.
 *   Step 6: Select dataspaces and read the component slab (parallel or serial).
 *   Step 7: Close HDF5 dataset/file handles; return `*tempbuffer` if `buffer == NULL`.
 *   Step 8: Zero `buffer`, scatter and cast the active slab, free `*tempbuffer`.
 *
 * Residency, Ownership & Errors:
 *   Host-only cold startup I/O; each rank opens the file independently.
 *   When `buffer == NULL`, ownership of `new FileBufT[size]` in `*tempbuffer`
 *   transfers to the caller. Otherwise `*tempbuffer` is deleted and set to
 *   `NULL`. HDF5 or metadata errors abort via `ENZO_FAIL` / `ENZO_VFAIL`.
 */
template <typename OutT, typename FileBufT>
int ReadInitsHdf5Field(const char *name, const char *log_prefix, int Rank, int Dim[],
                       int StartIndex[], int EndIndex[], int BufferOffset[], OutT *buffer,
                       FileBufT **tempbuffer, int Part, int Npart) {
  hid_t file_id, dset_id;
  hid_t file_dsp_id, mem_dsp_id;
  hid_t mem_type_id;

  hsize_t xfer_size;
  hsize_t Slab_Dims[4];
  int Slab_Rank;
  hsize_t mem_stride, mem_count, mem_block;
  hsize_t file_stride[4], file_count[4];
  hsize_t slab_stride[4], slab_count[4], slab_block[4];

  hsize_t mem_offset;
  hsize_t file_offset[4];
  hsize_t slab_offset[4];

  herr_t h5_status;
  herr_t h5_error = -1;

  int component_rank_attr;
  int component_size_attr;
  int field_rank_attr;
  int field_dims_attr[3];

  int dim, i, j, k;

  int TempInt;
  int TempIntArray[MAX_DIMENSION];

  FILE *log_fptr = NULL;

#ifdef IO_LOG
  int io_log = 1;
#else
  int io_log = 0;
#endif

  /* Step 1: Open per-rank IO log (RHlog.<pid>) when IO_LOG is enabled. */

  if (io_log) {
    char pid[MAX_TASK_TAG_SIZE];
    enzo::format_to_buf(pid, "{:04d}", MyProcessorNumber);

    char logname[MAX_NAME_LENGTH];
    enzo::format_to_buf(logname, "RHlog.{}", pid);
    log_fptr = fopen(logname, "a");

    enzo::print(log_fptr, "\n");
    enzo::print(log_fptr, "{} file {}\n", log_prefix, name);
    enzo::print(log_fptr, "{} rank {}\n", log_prefix, Rank);

    for (i = 0; i < Rank; i++)
      enzo::print(log_fptr, "{}  {}  {}  {}\n", Dim[i], StartIndex[i], EndIndex[i],
                  BufferOffset[i]);
  }

  mem_type_id = enzo::hdf5_mem_type<FileBufT>();
  if (io_log)
    enzo::print(log_fptr, "{} size of file buffer type is {}\n", log_prefix, (int)sizeof(FileBufT));

  if (name == NULL) {
    ENZO_FAIL("Undefined Name!\n");
  }

  /* Step 2: Open the HDF5 file read-only and dataset with the same name. */

  if (io_log)
    enzo::print(log_fptr, "H5Fopen with Name = {}\n", name);
  file_id = H5Fopen(name, H5F_ACC_RDONLY, H5P_DEFAULT);
  if (debug1)
    enzo::print(stderr, "{} H5Fopen {} on CPU {}\n", log_prefix, name, MyProcessorNumber);
  if (io_log)
    enzo::print(log_fptr, "H5Fopen id: {}\n", file_id);
  if (file_id == h5_error) {
    ENZO_FAIL("IO Problem");
  }

  if (io_log)
    enzo::print(log_fptr, "H5Dopen with Name = {}\n", name);
  dset_id = H5Dopen(file_id, name);
  if (io_log)
    enzo::print(log_fptr, "H5Dopen id: {}\n", dset_id);
  if (dset_id == h5_error) {
    ENZO_FAIL("IO Problem");
  }

  /* Step 3: Read required attributes and build extended (Rank + 1) shape. */

  ReadAttribute(dset_id, &component_rank_attr, "Component_Rank", log_fptr, io_log);
  if (io_log)
    enzo::print(log_fptr, "COMPONENT_RANK {}\n", component_rank_attr);

  ReadAttribute(dset_id, &component_size_attr, "Component_Size", log_fptr, io_log);
  if (io_log)
    enzo::print(log_fptr, "COMPONENT_SIZE {}\n", component_size_attr);

  ReadAttribute(dset_id, &field_rank_attr, "Rank", log_fptr, io_log);
  if (io_log)
    enzo::print(log_fptr, "RANK {}\n", field_rank_attr);

  ReadAttribute(dset_id, field_dims_attr, "Dimensions", log_fptr, io_log);
  if (io_log) {
    for (dim = 0; dim < field_rank_attr; dim++)
      enzo::print(log_fptr, "DIMS {}:  {}\n", dim, (int)field_dims_attr[dim]);
  }

  xfer_size = 1;
  for (dim = 0; dim < field_rank_attr; dim++)
    xfer_size *= field_dims_attr[dim];

  if (io_log)
    enzo::print(log_fptr, "  Grid Elements {}\n", (int)xfer_size);

  TempInt = field_rank_attr;
  for (dim = 0; dim < Rank; dim++)
    TempIntArray[dim] = field_dims_attr[dim];

  Slab_Rank = field_rank_attr + 1;
  Slab_Dims[0] = component_rank_attr;
  for (dim = 1; dim < Slab_Rank; dim++)
    Slab_Dims[dim] = field_dims_attr[Rank - dim];

  if (io_log) {
    enzo::print(log_fptr, "  Extended Rank {}\n", (int)Slab_Rank);
    for (dim = 0; dim < Slab_Rank; dim++)
      enzo::print(log_fptr, "    {}:  {}\n", dim, (int)Slab_Dims[dim]);
  }

  /* Step 4: Validate rank, Component_Rank, and serial dataset dimensions. */

  if (Rank < 1 || Rank > 3) {
    ENZO_VFAIL("Rank {} not supported.\n", Rank)
  }

  if (Npart != component_rank_attr) {
    ENZO_FAIL("Npart and Component_Rank do not agree!\n");
  }

  if (TempInt != Rank) {
    ENZO_VFAIL("Rank mismatch in {}.\n", name)
  }

  if (ParallelRootGridIO == FALSE) {
    for (dim = 0; dim < Rank; dim++) {
      if (TempIntArray[dim] != (EndIndex[dim] - StartIndex[dim] + 1)) {
        enzo::print(stderr, "Dimension mismatch in {}.\n", name);
        enzo::print(stderr, "dim: {}:  {} {} {} | {} {} {}\n", dim, TempIntArray[0],
                    TempIntArray[1], TempIntArray[2], EndIndex[0] - StartIndex[0] + 1,
                    EndIndex[1] - StartIndex[1] + 1, EndIndex[2] - StartIndex[2] + 1);
        ENZO_VFAIL("Dimension mismatch in {}!\n", name)
      }
    }
  }

  /* Step 5: Compute active transfer size and allocate packed *tempbuffer. */

  int size = 1;
  for (dim = 0; dim < Rank; dim++)
    size *= (EndIndex[dim] - StartIndex[dim] + 1);

  if (io_log)
    enzo::print(log_fptr, "Allocate {} elements for *tempbuffer\n", size);

  (*tempbuffer) = new FileBufT[size];

  /* Step 6: Read component slab via parallel sub-box or full serial I/O. */
  if (ParallelRootGridIO == TRUE) {
    if (io_log)
      enzo::print(log_fptr, "{} ParallelRootGridIO\n", log_prefix);

    slab_offset[0] = Part;
    slab_stride[0] = 1;
    slab_count[0] = 1;
    slab_block[0] = 1;

    xfer_size = 1;
    for (dim = 0; dim < Rank; dim++) {
      slab_offset[Rank - dim] = BufferOffset[dim];
      slab_stride[Rank - dim] = 1;
      slab_count[Rank - dim] = EndIndex[dim] - StartIndex[dim] + 1;
      slab_block[Rank - dim] = 1;
      xfer_size *= slab_count[Rank - dim];
    }

    if (io_log) {
      for (dim = 0; dim < Slab_Rank; dim++) {
        enzo::print(log_fptr, "File {}\n", name);
        enzo::print(log_fptr, "Slab [{}] Offset {}, Count {}, Stride {}, Block {}\n", dim,
                    (int)slab_offset[dim], (int)slab_count[dim], (int)slab_stride[dim],
                    (int)slab_block[dim]);
      }
      enzo::print(log_fptr, "Xfer_size {}\n", (int)xfer_size);
    }

    // Build a 1D memory dataspace and matching reversed-axis file hyperslab.
    mem_stride = 1;
    mem_count = xfer_size;
    mem_offset = 0;
    mem_block = 1;

    mem_dsp_id = H5Screate_simple((std::int32_t)1, &xfer_size, NULL);
    if (io_log)
      enzo::print(log_fptr, "H5Screate mem_dsp_id: {}\n", mem_dsp_id);
    if (mem_dsp_id == h5_error) {
      ENZO_FAIL("IO Problem");
    }

    h5_status = H5Sselect_hyperslab(mem_dsp_id, H5S_SELECT_SET, &mem_offset, &mem_stride,
                                    &mem_count, &mem_block);
    if (io_log)
      enzo::print(log_fptr, "H5Sselect mem slab: {}\n", h5_status);
    if (h5_status == h5_error) {
      ENZO_FAIL("IO Problem");
    }

    file_dsp_id = H5Screate_simple((std::int32_t)Slab_Rank, Slab_Dims, NULL);
    if (io_log)
      enzo::print(log_fptr, "H5Screate file_dsp_id: {}\n", file_dsp_id);
    if (file_dsp_id == h5_error) {
      ENZO_FAIL("IO Problem");
    }

    h5_status = H5Sselect_hyperslab(file_dsp_id, H5S_SELECT_SET, slab_offset, slab_stride,
                                    slab_count, slab_block);
    if (io_log)
      enzo::print(log_fptr, "H5Sselect file slab: {}\n", h5_status);
    if (h5_status == h5_error) {
      ENZO_FAIL("IO Problem");
    }

    // Read the sub-box into *tempbuffer, close dataspaces, record slab dims.
    h5_status =
        H5Dread(dset_id, mem_type_id, mem_dsp_id, file_dsp_id, H5P_DEFAULT, (void *)(*tempbuffer));
    if (io_log)
      enzo::print(log_fptr, "H5Dread: {}\n", h5_status);
    if (h5_status == h5_error) {
      ENZO_FAIL("IO Problem");
    }

    h5_status = H5Sclose(mem_dsp_id);
    if (io_log)
      enzo::print(log_fptr, "H5Sclose: {}\n", h5_status);
    if (h5_status == h5_error) {
      ENZO_FAIL("IO Problem");
    }

    h5_status = H5Sclose(file_dsp_id);
    if (io_log)
      enzo::print(log_fptr, "H5Sclose: {}\n", h5_status);
    if (h5_status == h5_error) {
      ENZO_FAIL("IO Problem");
    }

    for (dim = 0; dim < Rank; dim++)
      TempIntArray[dim] = EndIndex[dim] - StartIndex[dim] + 1;

  } else {
    // Serial input reads the full component slab starting at spatial offset 0.
    if (io_log)
      enzo::print(log_fptr, "{} Serial I/O\n", log_prefix);

    mem_stride = 1;
    mem_count = xfer_size;
    mem_offset = 0;

    mem_dsp_id = H5Screate_simple((std::int32_t)1, &xfer_size, NULL);
    if (io_log)
      enzo::print(log_fptr, "H5Screate mem_dsp_id: {}\n", mem_dsp_id);
    if (mem_dsp_id == h5_error) {
      ENZO_FAIL("IO Problem");
    }

    h5_status =
        H5Sselect_hyperslab(mem_dsp_id, H5S_SELECT_SET, &mem_offset, &mem_stride, &mem_count, NULL);
    if (io_log)
      enzo::print(log_fptr, "H5Sselect mem slab: {}\n", h5_status);
    if (h5_status == h5_error) {
      ENZO_FAIL("IO Problem");
    }

    // File hyperslab uses Part on axis 0 and unreversed TempIntArray[dim - 1].
    file_stride[0] = 1;
    file_count[0] = 1;
    file_offset[0] = Part;

    for (dim = 1; dim < Slab_Rank; dim++) {
      file_stride[dim] = 1;
      file_count[dim] = TempIntArray[dim - 1];
      file_offset[dim] = 0;
    }

    file_dsp_id = H5Screate_simple((std::int32_t)Slab_Rank, Slab_Dims, NULL);
    if (io_log)
      enzo::print(log_fptr, "H5Screate file_dsp_id: {}\n", file_dsp_id);
    if (file_dsp_id == h5_error) {
      ENZO_FAIL("IO Problem");
    }

    h5_status = H5Sselect_hyperslab(file_dsp_id, H5S_SELECT_SET, file_offset, file_stride,
                                    file_count, NULL);
    if (io_log)
      enzo::print(log_fptr, "H5Sselect file slab: {}\n", h5_status);
    if (h5_status == h5_error) {
      ENZO_FAIL("IO Problem");
    }

    // Read the full component slab and release memory and file dataspaces.
    h5_status =
        H5Dread(dset_id, mem_type_id, mem_dsp_id, file_dsp_id, H5P_DEFAULT, (void *)(*tempbuffer));
    if (io_log)
      enzo::print(log_fptr, "H5Dread: {}\n", h5_status);
    if (h5_status == h5_error) {
      ENZO_FAIL("IO Problem");
    }

    h5_status = H5Sclose(mem_dsp_id);
    if (io_log)
      enzo::print(log_fptr, "H5Sclose: {}\n", h5_status);
    if (h5_status == h5_error) {
      ENZO_FAIL("IO Problem");
    }

    h5_status = H5Sclose(file_dsp_id);
    if (io_log)
      enzo::print(log_fptr, "H5Sclose: {}\n", h5_status);
    if (h5_status == h5_error) {
      ENZO_FAIL("IO Problem");
    }
  }

  /* Step 7: Close HDF5 dataset and file handles. */
  h5_status = H5Dclose(dset_id);
  if (io_log)
    enzo::print(log_fptr, "H5Dclose: {}\n", h5_status);
  if (h5_status == h5_error) {
    ENZO_FAIL("IO Problem");
  }

  h5_status = H5Fclose(file_id);
  if (io_log)
    enzo::print(log_fptr, "H5Fclose: {}\n", h5_status);
  if (h5_status == h5_error) {
    ENZO_FAIL("IO Problem");
  }

  if (io_log)
    enzo::print(log_fptr, "Dump *tempbuffer xfer_size = {}\n", (int)xfer_size);

  /* Return packed active data in *tempbuffer for caller cleanup if buffer is NULL. */

  if (buffer == NULL) {
    if (io_log) {
      enzo::print(log_fptr, "NULL buffer, return data in *tempbuffer\n");
      fclose(log_fptr);
    }
    return SUCCESS;
  }

  /* Step 8: Zero buffer (including ghosts), scatter active slab, free scratch. */

  if (io_log)
    enzo::print(log_fptr, "Non-NULL buffer, copy *tempbuffer to buffer\n");

  size = 1;
  for (dim = 0; dim < Rank; dim++)
    size *= Dim[dim];

  if (io_log)
    enzo::print(log_fptr, "Buffer = 0, size = {}\n", size);

  for (i = 0; i < size; i++)
    buffer[i] = 0;

  if (Rank == 1) {
    for (i = StartIndex[0]; i <= EndIndex[0]; i++)
      buffer[i] = (OutT)((*tempbuffer)[i - StartIndex[0]]);
  } else if (Rank == 2) {
    for (j = StartIndex[1]; j <= EndIndex[1]; j++)
      for (i = StartIndex[0]; i <= EndIndex[0]; i++)
        buffer[j * Dim[0] + i] =
            (OutT)((*tempbuffer)[(j - StartIndex[1]) * TempIntArray[0] + (i - StartIndex[0])]);
  } else if (Rank == 3) {
    for (k = StartIndex[2]; k <= EndIndex[2]; k++)
      for (j = StartIndex[1]; j <= EndIndex[1]; j++)
        for (i = StartIndex[0]; i <= EndIndex[0]; i++)
          buffer[k * Dim[0] * Dim[1] + j * Dim[0] + i] =
              (OutT)((*tempbuffer)[(k - StartIndex[2]) * TempIntArray[0] * TempIntArray[1] +
                                   (j - StartIndex[1]) * TempIntArray[0] + (i - StartIndex[0])]);
  }

  if (io_log) {
    for (dim = 0; dim < Rank; dim++)
      enzo::print(log_fptr,
                  "Dim[{}] = {}, TempIntArray[{}] = {}, StartIndex[{}] = {}, EndIndex[{}] = {}\n",
                  dim, Dim[dim], dim, TempIntArray[dim], dim, StartIndex[dim], dim, EndIndex[dim]);
    enzo::print(log_fptr, "De-Allocate (*tempbuffer)\n");
  }

  delete[] (*tempbuffer);
  (*tempbuffer) = NULL;

  if (io_log)
    fclose(log_fptr);

  return SUCCESS;
}

template int ReadInitsHdf5Field<Real, Real>(const char *, const char *, int, int[], int[], int[],
                                            int[], Real *, Real **, int, int);

template int ReadInitsHdf5Field<int, int>(const char *, const char *, int, int[], int[], int[],
                                          int[], int *, int **, int, int);

}  // namespace enzo

int ReadFile(const char *name, int Rank, int Dim[], int StartIndex[], int EndIndex[],
             int BufferOffset[], Real *buffer, Real **tempbuffer, int Part, int Npart) {
  return enzo::ReadInitsHdf5Field<Real, Real>(name, "RHDF", Rank, Dim, StartIndex, EndIndex,
                                              BufferOffset, buffer, tempbuffer, Part, Npart);
}

/*
 * ReadAttribute
 *
 * Read an integer scalar or fixed-length integer array attribute (`AttributeName`)
 * from open HDF5 dataset `dset_id` into caller-allocated `Attribute` (sized to
 * match the attribute on disk). Logs HDF5 handle status to `log_fptr` when
 * `io_log` is nonzero and aborts via `ENZO_FAIL` on any open/read/close error.
 * Host-only cold startup I/O.
 */
void ReadAttribute(hid_t dset_id, int *Attribute, const char *AttributeName, FILE *log_fptr,
                   int io_log) {
  hid_t attr_id;
  herr_t h5_status, h5_error = -1;

  if (io_log)
    enzo::print(log_fptr, "H5Aopen_name with Name = {}\n", AttributeName);

  attr_id = H5Aopen_name(dset_id, AttributeName);
  if (io_log)
    enzo::print(log_fptr, "H5Aopen_name id: {}\n", attr_id);
  if (attr_id == h5_error) {
    ENZO_FAIL("IO Problem");
  }

  h5_status = H5Aread(attr_id, enzo::hdf5_mem_type<int>(), Attribute);
  if (io_log)
    enzo::print(log_fptr, "H5Aread: {}\n", h5_status);
  if (h5_status == h5_error) {
    ENZO_FAIL("IO Problem");
  }

  h5_status = H5Aclose(attr_id);
  if (io_log)
    enzo::print(log_fptr, "H5Aclose: {}\n", h5_status);
  if (h5_status == h5_error) {
    ENZO_FAIL("IO Problem");
  }
}
