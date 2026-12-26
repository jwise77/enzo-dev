/***********************************************************************
/
/  READ HDF5 DATASET ATTRIBUTE
/
/  written by: Robert Harkness
/  date:       July 2002
/  modified1:  Robert Harkness
/  date:       May, 2008
/
/  PURPOSE:
/    Read standard Inits HDF5 dataset metadata attributes using
/    the shared ReadAttribute helper in ReadFile.C.
/
/  RETURNS: SUCCESS or FAILS HARD
/
************************************************************************/

#include <hdf5.h>
#include <stdio.h>
#include <stdlib.h>

#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "InitsReadFile.h"

// Opens Inits HDF5 file Fname (dataset named Fname), extracts integer attributes Rank,
// Dims[0..Rank-1], Component_Rank (NSeg), and Component_Size (LSeg) via ReadAttribute, and
// closes the HDF5 handles. Logs to log_fptr under IO_LOG; aborts via ENZO_FAIL on I/O error.
int ReadAttr(const char *Fname, int *Rank, int Dims[], int *NSeg, int *LSeg, FILE *log_fptr) {
  hid_t file_id, dset_id;
  herr_t h5_status;
  herr_t h5_error = -1;

  int component_rank_attr;
  int component_size_attr;
  int field_rank_attr;
  int field_dims_attr[3];

#ifdef IO_LOG
  int io_log = 1;
#else
  int io_log = 0;
#endif

  // Open the HDF5 file read-only and open the top-level dataset matching Fname.
  if (io_log)
    enzo::print(log_fptr, "H5Fopen with Name = {}\n", Fname);

  file_id = H5Fopen(Fname, H5F_ACC_RDONLY, H5P_DEFAULT);
  if (io_log)
    enzo::print(log_fptr, "H5Fopen id: {}\n", file_id);
  if (file_id == h5_error) {
    ENZO_FAIL("IO Problem");
  }

  if (io_log)
    enzo::print(log_fptr, "H5Dopen with Name = {}\n", Fname);

  dset_id = H5Dopen(file_id, Fname);
  if (io_log)
    enzo::print(log_fptr, "H5Dopen id: {}\n", dset_id);
  if (dset_id == h5_error) {
    ENZO_FAIL("IO Problem");
  }

  // Extract component decomposition and grid dimension attributes from the dataset.
  ReadAttribute(dset_id, &component_rank_attr, "Component_Rank", log_fptr, io_log);
  if (io_log)
    enzo::print(log_fptr, "COMPONENT RANK {}\n", component_rank_attr);

  ReadAttribute(dset_id, &component_size_attr, "Component_Size", log_fptr, io_log);
  if (io_log)
    enzo::print(log_fptr, "COMPONENT SIZE {}\n", component_size_attr);

  ReadAttribute(dset_id, &field_rank_attr, "Rank", log_fptr, io_log);
  if (io_log)
    enzo::print(log_fptr, "RANK {}\n", field_rank_attr);

  ReadAttribute(dset_id, field_dims_attr, "Dimensions", log_fptr, io_log);
  if (io_log) {
    for (int dim = 0; dim < field_rank_attr; dim++)
      enzo::print(log_fptr, "DIMS {}:  {}\n", dim, field_dims_attr[dim]);
  }

  // Close HDF5 dataset/file handles before copying extracted metadata to outputs.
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

  *Rank = field_rank_attr;
  *NSeg = component_rank_attr;
  *LSeg = component_size_attr;

  for (int dim = 0; dim < field_rank_attr; dim++) {
    Dims[dim] = field_dims_attr[dim];
  }

  return SUCCESS;
}
