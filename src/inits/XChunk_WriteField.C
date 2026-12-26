/***********************************************************************
/
/  OUTPUT THE FIELD TO A HDF5 FILE
/
/  written by: Robert Harkness
/  date:       July 2003
/
/  PURPOSE:
/
/  RETURNS: SUCCESS or FAIL
/
************************************************************************/

#include <hdf5.h>
#include <stdio.h>
#include <string.h>
#include <stdlib.h>
#include <assert.h>

#include "macros_and_parameters.h"

// function prototypes

void fcol(FLOAT *x, int n, int m, FILE *log_fptr);

/* Write one component (Part of Npart) of a Rank-D initial-condition field to
 * an HDF5 dataset named Name inside file Name, storing all components in a
 * single (1 + Rank)-D dataset of shape {Npart, Dims[0..Rank-1]}.
 *
 * Replaces the legacy HDF4 DFSD append model with slab hyperslab writes and
 * dataset attributes (Component_Rank, Component_Size, Rank, Dimensions,
 * TopGridStart, TopGridEnd, TopGridDims). Starts[dim]/Ends[dim] entries equal
 * to INT_UNDEFINED are filled in place with 0 and Tops[dim] - 1. Callers must
 * invoke Part = 0 first to create/truncate the file and write metadata, then
 * Part = 1..Npart-1 to append remaining components of equal element count.
 * Unsupported sizeof(FLOAT) values (other than 4 or 8) default to float.
 *
 * Algorithm:
 *   Step 1: Enable optional IO_LOG / DUMP_OK diagnostic outputs.
 *   Step 2: Copy Dims to out_dims and fill undefined top-grid bounds.
 *   Step 3: Construct (1 + Rank)-D slab shape and attribute payloads.
 *   Step 4: Select HDF5 memory/file datatypes for int32 and FLOAT.
 *   Step 5: Build 1D memory and (1 + Rank)-D file hyperslab selections.
 *   Step 6: On Part == 0 create file/dataset and write all 7 attributes;
 *           otherwise reopen existing file and dataset.
 *   Step 7: Write component slab and close all HDF5 and log handles.
 *
 * Serial single-file I/O; aborts via assert on HDF5 failure, else SUCCESS. */
int WriteField(int Rank, int Dims[3], FLOAT *Field, char *Name, int Part, int Npart, int GridRank,
               int Starts[3], int Ends[3], int Tops[3]) {
  hid_t file_id, dset_id, attr_id;
  hid_t file_dsp_id, mem_dsp_id, attr_dsp_id;
  hid_t file_type_id, mem_type_id;
  hid_t int_file_type_id, int_mem_type_id;

  hsize_t out_dims[3];
  hsize_t dimm;
  hsize_t slab_dims[4];
  int slab_rank;
  hsize_t mem_stride, mem_count;
  hsize_t file_stride[4], file_count[4];
  hsize_t attr_count;

  hssize_t mem_offset;
  hssize_t file_offset[4];

  herr_t h5_status;

  int dim;

  int component_rank_attr;
  std::int64_t component_size_attr;
  int field_rank_attr;
  int field_dims_attr[3];

  FILE *dumpfile = NULL;
  FILE *log = NULL;

  /* Step 1: Toggle compile-time diagnostic logs (IO_Log, DumpWF). */
#ifdef IO_LOG
  int io_log = 1;
#else
  int io_log = 0;
#endif

#ifdef DUMP_OK
  int dump_ok = 1;
#else
  int dump_ok = 0;
#endif

  if (dump_ok)
    dumpfile = fopen("DumpWF", "a");
  if (io_log)
    log = fopen("IO_Log", "a");

  if (io_log)
    enzo::print(log, "On entry to WriteField\n");
  if (io_log)
    enzo::print(log, "  Rank {}\n", Rank);
  if (io_log)
    enzo::print(log, "  Dims {}  {}  {}\n", Dims[0], Dims[1], Dims[2]);
  if (io_log)
    enzo::print(log, "  Name {}\n", Name);
  if (io_log)
    enzo::print(log, "  Part {} of {}\n", Part, Npart);

  // Step 2: Copy spatial dimensions (Fortran ordering preserved as-is; GB
  // noted reversal out_dims[Rank-dim-1] = Dims[dim] is unnecessary here).

  for (dim = 0; dim < Rank; dim++) {
    out_dims[dim] = Dims[dim];
  }

  //  reverse these also?

  for (dim = 0; dim < GridRank; dim++) {
    if (Starts[dim] == INT_UNDEFINED)
      Starts[dim] = 0;
    if (Ends[dim] == INT_UNDEFINED)
      Ends[dim] = Tops[dim] - 1;
  }

  // Step 3: Build (1 + Rank)-D slab shape and attribute values.
  slab_rank = Rank + 1;

  slab_dims[0] = Npart;

  for (dim = 1; dim < slab_rank; dim++) {
    slab_dims[dim] = out_dims[dim - 1];
  }

  if (io_log)
    enzo::print(log, "  Extended Rank {}\n", slab_rank);

  for (dim = 0; dim < slab_rank; dim++) {
    if (io_log)
      enzo::print(log, "    {}:  {}\n", dim, (int)slab_dims[dim]);
  }

  dimm = 1;

  for (dim = 0; dim < Rank; dim++) {
    dimm = dimm * Dims[dim];
  }

  if (io_log)
    enzo::print(log, "  Grid Elements {}\n", (unsigned long long)dimm);

  if (dump_ok)
    fcol(Field, (int)dimm, 8, dumpfile);

  component_rank_attr = Npart;
  component_size_attr = static_cast<std::int64_t>(dimm);

  field_rank_attr = Rank;

  for (dim = 0; dim < Rank; dim++) {
    field_dims_attr[dim] = Dims[dim];
  }

  /* HDF5
   
     The HDF4 DFSD interface does not have a direct analogue in HDF5.
     In particular, there is no "append" on open and there are no
     specific features to store rank, dimensions, scales etc.
     These are replaced by dataset attributes, which can be named.
     To eliminate redundancy and to keep the data structure close
     to the original, each ENZO file will contain a single dataset
     of the same name (as opposed to separate datasets for each 
     component).

     The dataspace uses the number of components for each of the
     the dimensions of the dataset as an additional "dimension".
     For example, a 3D scalar field of 4x4x4 points will have a 
     dataspace of {1,4,4,4}, while a 3D vector field of, say,
     {Vx,Vy,Vz} and 4x4x4 points will have a dataspace of {3,4,4,4}.
     
     Slab I/O is used in preparation for parallel I/O.

     It is ASSUMED that this routine is called with
     Part = {0,1,2,...,Npart-1} to write Npart components of equal length
     (the product of the field dimensions {Dims[i] for i=0,Rank-1}.
     Each component is offset in the file by {0,1,2,...,Npart-1} * the field size.

     The rank and dimensions of the field and the number of field
     components are HDF5 attributes.

  */

  // Step 4: Map C++ int32 and FLOAT types to HDF5 memory/file datatypes.
  int_mem_type_id = enzo::hdf5_mem_type<std::int32_t>();
  int_file_type_id = enzo::hdf5_file_type<std::int32_t>();

  int ii = sizeof(FLOAT);

  switch (ii) {
    case 4:
      mem_type_id = enzo::hdf5_mem_type<float>();
      file_type_id = enzo::hdf5_file_type<float>();
      break;

    case 8:
      mem_type_id = enzo::hdf5_mem_type<double>();
      file_type_id = enzo::hdf5_file_type<double>();
      break;

    default:
      mem_type_id = enzo::hdf5_mem_type<float>();
      file_type_id = enzo::hdf5_file_type<float>();
  }

  // Step 5: Model memory buffer as contiguous 1D slice of length dimm.

  mem_stride = 1;    // contiguous elements
  mem_count = dimm;  // number of elements in field
  mem_offset = 0;    // zero offset in buffer

  mem_dsp_id = H5Screate_simple(1, &dimm, NULL);
  if (io_log)
    enzo::print(log, "H5Screate mem_dsp_id: {}\n", (long)mem_dsp_id);
  assert(mem_dsp_id != HDF_FAIL);

  h5_status =
      H5Sselect_hyperslab(mem_dsp_id, H5S_SELECT_SET, &mem_offset, &mem_stride, &mem_count, NULL);
  if (io_log)
    enzo::print(log, "H5Sselect mem slab: {}\n", h5_status);
  assert(h5_status != HDF_FAIL);

  //  Data in the file is (1+Rank)D with Npart components per grid point.
  //  Offset[0] is the component Part of Npart components.  Data for each
  //  Part are contiguous in the file, so stride = 1.

  file_stride[0] = 1;     // contiguous elements
  file_count[0] = 1;      // one component per call
  file_offset[0] = Part;  // component Part of Npart

  for (dim = 1; dim < slab_rank; dim++) {
    file_stride[dim] = 1;                 // contiguous elements
    file_count[dim] = out_dims[dim - 1];  // field dimensions
    file_offset[dim] = 0;                 // complete field, no offset
  }

  file_dsp_id = H5Screate_simple((std::int32_t)slab_rank, slab_dims, NULL);
  if (io_log)
    enzo::print(log, "H5Screate file_dsp_id: {}\n", (long)file_dsp_id);
  assert(file_dsp_id != HDF_FAIL);

  h5_status =
      H5Sselect_hyperslab(file_dsp_id, H5S_SELECT_SET, file_offset, file_stride, file_count, NULL);
  if (io_log)
    enzo::print(log, "H5Sselect file slab: {}\n", h5_status);
  assert(h5_status != HDF_FAIL);

  // Step 6: On Part == 0 create file/dataset and attributes; else reopen.

  if (Part == 0) {
    if (io_log)
      enzo::print(log, "Calling H5Fcreate with Name = {}\n", Name);

    file_id = H5Fcreate(Name, H5F_ACC_TRUNC, H5P_DEFAULT, H5P_DEFAULT);
    if (io_log)
      enzo::print(log, "H5Fcreate id: {}\n", (long)file_id);
    assert(file_id != HDF_FAIL);

    if (io_log)
      enzo::print(log, "Calling H5Dcreate with Name = {}\n", Name);

    dset_id = H5Dcreate(file_id, Name, file_type_id, file_dsp_id, H5P_DEFAULT);
    if (io_log)
      enzo::print(log, "H5Dcreate id: {}\n", (long)dset_id);
    assert(dset_id != HDF_FAIL);

    // Attribute: Component_Rank (number of field components, Npart).
    attr_count = 1;

    attr_dsp_id = H5Screate_simple(1, &attr_count, NULL);
    if (io_log)
      enzo::print(log, "H5Screate_simple: {}\n", (long)attr_dsp_id);
    assert(attr_dsp_id != HDF_FAIL);

    attr_id = H5Acreate(dset_id, "Component_Rank", int_file_type_id, attr_dsp_id, H5P_DEFAULT);
    if (io_log)
      enzo::print(log, "H5Acreate: {}\n", (long)attr_id);
    assert(attr_id != HDF_FAIL);

    h5_status = H5Awrite(attr_id, int_mem_type_id, &component_rank_attr);
    if (io_log)
      enzo::print(log, "H5Awrite: {}\n", h5_status);
    assert(h5_status != HDF_FAIL);

    h5_status = H5Aclose(attr_id);
    if (io_log)
      enzo::print(log, "H5Aclose: {}\n", h5_status);
    assert(h5_status != HDF_FAIL);

    h5_status = H5Sclose(attr_dsp_id);
    if (io_log)
      enzo::print(log, "H5Sclose: {}\n", h5_status);
    assert(h5_status != HDF_FAIL);

    // Attribute: Component_Size (element count per component, int64).
    attr_count = 1;

    attr_dsp_id = H5Screate_simple(1, &attr_count, NULL);
    if (io_log)
      enzo::print(log, "H5Screate_simple: {}\n", (long)attr_dsp_id);
    assert(attr_dsp_id != HDF_FAIL);

    attr_id = H5Acreate(dset_id, "Component_Size", enzo::hdf5_file_type<std::int64_t>(),
                        attr_dsp_id, H5P_DEFAULT);
    if (io_log)
      enzo::print(log, "H5Acreate: {}\n", (long)attr_id);
    assert(attr_id != HDF_FAIL);

    h5_status = H5Awrite(attr_id, enzo::hdf5_mem_type<std::int64_t>(), &component_size_attr);
    if (io_log)
      enzo::print(log, "H5Awrite: {}\n", h5_status);
    assert(h5_status != HDF_FAIL);

    h5_status = H5Aclose(attr_id);
    if (io_log)
      enzo::print(log, "H5Aclose: {}\n", h5_status);
    assert(h5_status != HDF_FAIL);

    h5_status = H5Sclose(attr_dsp_id);
    if (io_log)
      enzo::print(log, "H5Sclose: {}\n", h5_status);
    assert(h5_status != HDF_FAIL);

    // Attribute: Rank (spatial rank of each component).
    attr_count = 1;

    attr_dsp_id = H5Screate_simple(1, &attr_count, NULL);
    if (io_log)
      enzo::print(log, "H5Screate_simple: {}\n", (long)attr_dsp_id);
    assert(attr_dsp_id != HDF_FAIL);

    attr_id = H5Acreate(dset_id, "Rank", int_file_type_id, attr_dsp_id, H5P_DEFAULT);
    if (io_log)
      enzo::print(log, "H5Acreate: {}\n", (long)attr_id);
    assert(attr_id != HDF_FAIL);

    h5_status = H5Awrite(attr_id, int_mem_type_id, &field_rank_attr);
    if (io_log)
      enzo::print(log, "H5Awrite: {}\n", h5_status);
    assert(h5_status != HDF_FAIL);

    h5_status = H5Aclose(attr_id);
    if (io_log)
      enzo::print(log, "H5Aclose: {}\n", h5_status);
    assert(h5_status != HDF_FAIL);

    h5_status = H5Sclose(attr_dsp_id);
    if (io_log)
      enzo::print(log, "H5Sclose: {}\n", h5_status);
    assert(h5_status != HDF_FAIL);

    // Attribute: Dimensions (spatial grid extent along each axis).
    attr_count = Rank;

    attr_dsp_id = H5Screate_simple(1, &attr_count, NULL);
    if (io_log)
      enzo::print(log, "H5Screate_simple: {}\n", (long)attr_dsp_id);
    assert(attr_dsp_id != HDF_FAIL);

    attr_id = H5Acreate(dset_id, "Dimensions", int_file_type_id, attr_dsp_id, H5P_DEFAULT);
    if (io_log)
      enzo::print(log, "H5Acreate: {}\n", (long)attr_id);
    assert(attr_id != HDF_FAIL);

    h5_status = H5Awrite(attr_id, int_mem_type_id, field_dims_attr);
    if (io_log)
      enzo::print(log, "H5Awrite: {}\n", h5_status);
    assert(h5_status != HDF_FAIL);

    h5_status = H5Aclose(attr_id);
    if (io_log)
      enzo::print(log, "H5Aclose: {}\n", h5_status);
    assert(h5_status != HDF_FAIL);

    h5_status = H5Sclose(attr_dsp_id);
    if (io_log)
      enzo::print(log, "H5Sclose: {}\n", h5_status);
    assert(h5_status != HDF_FAIL);

    // Attribute: TopGridStart (inclusive top-grid start indices).
    attr_count = GridRank;

    attr_dsp_id = H5Screate_simple(1, &attr_count, NULL);
    if (io_log)
      enzo::print(log, "H5Screate_simple: {}\n", (long)attr_dsp_id);
    assert(attr_dsp_id != HDF_FAIL);

    attr_id = H5Acreate(dset_id, "TopGridStart", int_file_type_id, attr_dsp_id, H5P_DEFAULT);
    if (io_log)
      enzo::print(log, "H5Acreate: {}\n", (long)attr_id);
    assert(attr_id != HDF_FAIL);

    h5_status = H5Awrite(attr_id, int_mem_type_id, Starts);
    if (io_log)
      enzo::print(log, "H5Awrite: {}\n", h5_status);
    assert(h5_status != HDF_FAIL);

    h5_status = H5Aclose(attr_id);
    if (io_log)
      enzo::print(log, "H5Aclose: {}\n", h5_status);
    assert(h5_status != HDF_FAIL);

    h5_status = H5Sclose(attr_dsp_id);
    if (io_log)
      enzo::print(log, "H5Sclose: {}\n", h5_status);
    assert(h5_status != HDF_FAIL);

    // Attribute: TopGridEnd (inclusive top-grid end indices).
    attr_count = GridRank;

    attr_dsp_id = H5Screate_simple(1, &attr_count, NULL);
    if (io_log)
      enzo::print(log, "H5Screate_simple: {}\n", (long)attr_dsp_id);
    assert(attr_dsp_id != HDF_FAIL);

    attr_id = H5Acreate(dset_id, "TopGridEnd", int_file_type_id, attr_dsp_id, H5P_DEFAULT);
    if (io_log)
      enzo::print(log, "H5Acreate: {}\n", (long)attr_id);
    assert(attr_id != HDF_FAIL);

    h5_status = H5Awrite(attr_id, int_mem_type_id, Ends);
    if (io_log)
      enzo::print(log, "H5Awrite: {}\n", h5_status);
    assert(h5_status != HDF_FAIL);

    h5_status = H5Aclose(attr_id);
    if (io_log)
      enzo::print(log, "H5Aclose: {}\n", h5_status);
    assert(h5_status != HDF_FAIL);

    h5_status = H5Sclose(attr_dsp_id);
    if (io_log)
      enzo::print(log, "H5Sclose: {}\n", h5_status);
    assert(h5_status != HDF_FAIL);

    // Attribute: TopGridDims (full top-grid dimensions).
    attr_count = GridRank;

    attr_dsp_id = H5Screate_simple(1, &attr_count, NULL);
    if (io_log)
      enzo::print(log, "H5Screate_simple: {}\n", (long)attr_dsp_id);
    assert(attr_dsp_id != HDF_FAIL);

    attr_id = H5Acreate(dset_id, "TopGridDims", int_file_type_id, attr_dsp_id, H5P_DEFAULT);
    if (io_log)
      enzo::print(log, "H5Acreate: {}\n", (long)attr_id);
    assert(attr_id != HDF_FAIL);

    h5_status = H5Awrite(attr_id, int_mem_type_id, Tops);
    if (io_log)
      enzo::print(log, "H5Awrite: {}\n", h5_status);
    assert(h5_status != HDF_FAIL);

    h5_status = H5Aclose(attr_id);
    if (io_log)
      enzo::print(log, "H5Aclose: {}\n", h5_status);
    assert(h5_status != HDF_FAIL);

    h5_status = H5Sclose(attr_dsp_id);
    if (io_log)
      enzo::print(log, "H5Sclose: {}\n", h5_status);
    assert(h5_status != HDF_FAIL);

  }

  else

  {
    // Reopen existing HDF5 file and dataset to write component Part > 0.
    if (io_log)
      enzo::print(log, "Calling H5Fopen with Name = {}\n", Name);

    file_id = H5Fopen(Name, H5F_ACC_RDWR, H5P_DEFAULT);
    if (io_log)
      enzo::print(log, "H5Fopen id: {}\n", (long)file_id);
    assert(file_id != HDF_FAIL);

    if (io_log)
      enzo::print(log, "Calling H5Dopen with Name = {}\n", Name);

    dset_id = H5Dopen(file_id, Name);
    if (io_log)
      enzo::print(log, "H5Dopen id: {}\n", (long)dset_id);
    assert(dset_id != HDF_FAIL);
  }

  // Step 7: Write component slab, close HDF5 handles, and flush logs.
  h5_status = H5Dwrite(dset_id, mem_type_id, mem_dsp_id, file_dsp_id, H5P_DEFAULT, Field);
  if (io_log)
    enzo::print(log, "H5Dwrite: {}\n", h5_status);
  assert(h5_status != HDF_FAIL);

  h5_status = H5Dclose(dset_id);
  if (io_log)
    enzo::print(log, "H5Dclose: {}\n", h5_status);
  assert(h5_status != HDF_FAIL);

  h5_status = H5Sclose(mem_dsp_id);
  if (io_log)
    enzo::print(log, "H5Sclose: {}\n", h5_status);
  assert(h5_status != HDF_FAIL);

  h5_status = H5Sclose(file_dsp_id);
  if (io_log)
    enzo::print(log, "H5Sclose: {}\n", h5_status);
  assert(h5_status != HDF_FAIL);

  h5_status = H5Fclose(file_id);
  if (io_log)
    enzo::print(log, "H5Fclose: {}\n", h5_status);
  assert(h5_status != HDF_FAIL);

  if (io_log)
    enzo::print(log, "Exit WriteField\n");

  if (dump_ok)
    fclose(dumpfile);
  if (io_log)
    fclose(log);

  return SUCCESS;
}
