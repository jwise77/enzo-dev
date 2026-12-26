/***********************************************************************
/
/  OUTPUT INT FIELD TO A HDF5 FILE - CHUNKS FOR LARGE ICs
/
/  written by: Robert Harkness
/  date:       August 2005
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
#include <math.h>

#include "macros_and_parameters.h"

// Purpose:
//   Write a 32-bit integer field or particle-type array from inits to an HDF5
//   file using chunked hyperslab I/O so large initial conditions fit in memory.
//
// Data layout and contract:
//   Stores Npart equal-sized components in a single (1+Rank)D dataset named
//   Name inside file Name, with leading axis Npart followed by Dims[0..Rank-1].
//   Part in {0, ..., Npart-1} selects the component slice. Part == 0 truncates
//   and creates the file plus metadata attributes (Component_Rank, Rank,
//   Dimensions, TopGrid* as int32; Component_Size as int64); Part > 0 opens
//   the existing file/dataset for read-write append.
//
// Algorithm steps:
//   Step 1: Open optional IO_LOG/DUMP_OK handles and log entry metadata.
//   Step 2: Normalize dimensions, resolve INT_UNDEFINED bounds, and set attributes.
//   Step 3: Choose rank-dependent chunk geometry and create HDF5 dataspaces.
//   Step 4: Create file/dataset with attributes (Part == 0) or open existing file.
//   Step 5: Stream Field chunks via 1D memory to (1+Rank)D file hyperslabs.
//   Step 6: Close HDF5 dataset, dataspace, file, and optional diagnostic handles.
//
// Preconditions and side effects:
//   Serial host I/O; mutates Starts/Ends in place when INT_UNDEFINED is passed.
//   Aborts via assert() on HDF5 failure and returns SUCCESS otherwise.
int WriteIntField(int Rank, int Dims[3], int *Field, char *Name, int Part, int Npart, int GridRank,
                  int Starts[3], int Ends[3], int Tops[3]) {
  hid_t file_id, dset_id, attr_id;
  hid_t file_dsp_id, mem_dsp_id, attr_dsp_id;
  hid_t int_file_type_id, int_mem_type_id;

  hsize_t out_dims[3];
  hsize_t dimm;
  hsize_t slab_dims[4];
  int slab_rank;
  hsize_t mem_stride, mem_count;
  hsize_t file_stride[4], file_count[4];
  hsize_t attr_count;

  hsize_t bsize = 0;

  hssize_t mem_offset;
  hssize_t file_offset[4];

  herr_t h5_status;

  int dim;

  // HDF5 attribute payload mirrors (64-bit element count) and chunk state.
  int component_rank_attr;
  std::int64_t component_size_attr;
  int field_rank_attr;
  int field_dims_attr[3];

  int chunk;
  int numchunks = 0;

  FILE *dumpfile = NULL;
  FILE *log = NULL;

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

  // Step 1: Open optional IO_LOG/DUMP_OK diagnostic files and log inputs.
  if (dump_ok)
    dumpfile = fopen("DumpWF", "a");
  if (io_log)
    log = fopen("IO_Log", "a");

  if (io_log)
    enzo::print(log, "On entry to WriteIntField\n");
  if (io_log)
    enzo::print(log, "  Rank {}\n", Rank);
  if (io_log)
    enzo::print(log, "  Dims {}  {}  {}\n", Dims[0], Dims[1], Dims[2]);
  if (io_log)
    enzo::print(log, "  Name {}\n", Name);
  if (io_log)
    enzo::print(log, "  Part {} of {}\n", Part, Npart);

  // Step 2: Copy Dims, resolve INT_UNDEFINED bounds, and compute slab layout.
  // Fortran-order reversal (out_dims[Rank-dim-1] = Dims[dim]) is intentionally
  // omitted here so file axes match the caller's ordering.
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

  // Step 3: Resolve 32-bit HDF5 types and rank-dependent chunk geometry.
  int_mem_type_id = enzo::hdf5_mem_type<std::int32_t>();
  int_file_type_id = enzo::hdf5_file_type<std::int32_t>();

  // If Rank = 3, chunk in planes of Y*Z

  if (Rank == 3) {
    numchunks = out_dims[0];
    bsize = out_dims[1] * out_dims[2];
    enzo::print(stderr, "3D Chunk by planes of Y*Z\n");
  }

  if (Rank == 2) {
    numchunks = out_dims[0];
    bsize = out_dims[1];
    enzo::print(stderr, "2D Chunk by rows of Y\n");
  }

  // If Rank = 1, chunk according to size

  if (Rank == 1) {
    numchunks = enzo::nint(enzo::pow(((double)dimm), (1.0 / 3.0)));
    if (numchunks < 1)
      numchunks = 1;
    bsize = dimm / numchunks;
    if (bsize < 1)
      bsize = 1;
    numchunks = (dimm + bsize - 1) / bsize;
    enzo::print(stderr, "1D Chunk by N^(1/3)\n");
  }

  enzo::print(stderr, "Numchunks {}\n", numchunks);
  enzo::print(stderr, "Bsize {}\n", (unsigned long long)bsize);

  mem_dsp_id = H5Screate_simple(1, &bsize, NULL);
  if (io_log)
    enzo::print(log, "H5Screate mem_dsp_id: {}\n", (long)mem_dsp_id);
  assert(mem_dsp_id != HDF_FAIL);

  file_dsp_id = H5Screate_simple(((std::int32_t)slab_rank), slab_dims, NULL);
  if (io_log)
    enzo::print(log, "H5Screate file_dsp_id: {}\n", (long)file_dsp_id);
  assert(file_dsp_id != HDF_FAIL);

  // Step 4: For Part == 0, truncate/create the file, dataset, and metadata
  // attributes; for Part > 0, reopen the existing file and dataset in RW mode.
  if (Part == 0) {
    if (io_log)
      enzo::print(log, "Calling H5Fcreate with Name = {}\n", Name);

    file_id = H5Fcreate(Name, H5F_ACC_TRUNC, H5P_DEFAULT, H5P_DEFAULT);
    if (io_log)
      enzo::print(log, "H5Fcreate id: {}\n", (long)file_id);
    assert(file_id != HDF_FAIL);

    if (io_log)
      enzo::print(log, "Calling H5Dcreate with Name = {}\n", Name);

    dset_id = H5Dcreate(file_id, Name, int_file_type_id, file_dsp_id, H5P_DEFAULT);
    if (io_log)
      enzo::print(log, "H5Dcreate id: {}\n", (long)dset_id);
    assert(dset_id != HDF_FAIL);

    // Attribute Component_Rank: number of components Npart (int32 scalar).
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

    // Attribute Component_Size: total elements per component (int64 scalar).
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

    // Attribute Rank: spatial rank of one field component (int32 scalar).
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

    // Attribute Dimensions: field extent along each spatial axis (length Rank).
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

    // Attribute TopGridStart: normalized 0-based start indices (length GridRank).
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

    // Attribute TopGridEnd: normalized inclusive end indices (length GridRank).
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

    // Attribute TopGridDims: root-grid dimensions (length GridRank).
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

  // Step 5: Stream Field chunks via 1D memory to (1+Rank)D file hyperslabs.
  for (chunk = 0; chunk < numchunks; chunk++) {
    // Data in memory is considered 1D, stride 1, with zero offset
    hsize_t this_chunk_size = bsize;
    if (Rank == 1 && chunk == numchunks - 1) {
      const hsize_t offset = static_cast<hsize_t>(chunk) * bsize;
      this_chunk_size = dimm - offset;
    }

    mem_stride = 1;               // contiguous elements
    mem_count = this_chunk_size;  // number of elements in chunk
    mem_offset = 0;               // zero offset in buffer

    // 1D memory model

    h5_status =
        H5Sselect_hyperslab(mem_dsp_id, H5S_SELECT_SET, &mem_offset, &mem_stride, &mem_count, NULL);
    if (io_log)
      enzo::print(log, "H5Sselect mem slab: {}\n", h5_status);
    assert(h5_status != HDF_FAIL);

    //  Data in the file is (1+Rank)D with Npart components per grid point.
    //  Offset[0] is the component Part of Npart components.  Data for each
    //  Part are contiguous in the file, so stride = 1.

    if (Rank == 1) {
      file_stride[0] = 1;     // contiguous elements
      file_count[0] = 1;      // one component per call
      file_offset[0] = Part;  // component Part of Npart

      file_stride[1] = 1;               // contiguous elements
      file_count[1] = this_chunk_size;  // field dimensions
      file_offset[1] = static_cast<hssize_t>(chunk) * static_cast<hssize_t>(bsize);
    }

    if (Rank == 2) {
      file_stride[0] = 1;     // contiguous elements
      file_count[0] = 1;      // one component per call
      file_offset[0] = Part;  // component Part of Npart

      file_stride[1] = 1;      // contiguous elements
      file_count[1] = 1;       // field dimensions
      file_offset[1] = chunk;  // complete field, no offset

      file_stride[2] = 1;           // contiguous elements
      file_count[2] = out_dims[1];  // field dimensions
      file_offset[2] = 0;           // complete field, no offset
    }

    if (Rank == 3) {
      file_stride[0] = 1;     // contiguous elements
      file_count[0] = 1;      // one component per call
      file_offset[0] = Part;  // component Part of Npart

      file_stride[1] = 1;      // contiguous elements
      file_count[1] = 1;       // field dimensions
      file_offset[1] = chunk;  // complete field, no offset

      file_stride[2] = 1;           // contiguous elements
      file_count[2] = out_dims[1];  // field dimensions
      file_offset[2] = 0;           // complete field, no offset

      file_stride[3] = 1;           // contiguous elements
      file_count[3] = out_dims[2];  // field dimensions
      file_offset[3] = 0;           // complete field, no offset
    }

    h5_status = H5Sselect_hyperslab(file_dsp_id, H5S_SELECT_SET, file_offset, file_stride,
                                    file_count, NULL);
    if (io_log)
      enzo::print(log, "H5Sselect file slab: {}\n", h5_status);
    assert(h5_status != HDF_FAIL);
    h5_status = H5Dwrite(dset_id, int_mem_type_id, mem_dsp_id, file_dsp_id, H5P_DEFAULT,
                         &Field[static_cast<std::size_t>(chunk) * bsize]);
    if (io_log)
      enzo::print(log, "H5Dwrite: {}\n", h5_status);
    assert(h5_status != HDF_FAIL);
  }
  // Step 6: Close HDF5 dataset, dataspaces, file, and optional log handles.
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
    enzo::print(log, "Exit WriteIntField\n");

  // Step 1: Open optional IO_LOG/DUMP_OK diagnostic files and log inputs.
  if (dump_ok)
    fclose(dumpfile);
  if (io_log)
    fclose(log);

  return SUCCESS;
}
