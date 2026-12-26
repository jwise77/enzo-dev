/************************************************************************
 HDF5 INPUT FOR P-GROUPFINDER
 By John Wise

 Created:       02 Jul 2005
 Last Modified: 03 Mar 2009 (modified HDF4 version to read Packed AMR)
 History:
************************************************************************/

#ifdef USE_HDF5
#include <mpi.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#include "hdf5.h"
#include "allvars.h"
#include "proto.h"

/* Reads nPart floating-point elements from HDF5 dataset `label` in `group_id`, inspects
 * the stored byte width (4, 8, or 12/16 bytes), reads into a temporary buffer, and
 * allocates and converts `*data` to C double. Aborts via MPI_Finalize on HDF5 error. */
void ReadParticleFieldHDF5_DOUBLE(hid_t group_id, const char *label, int nPart, double **data) {
  int n;
  // HDF variables
  hid_t data_id, num_type, data_type_id = H5T_NATIVE_FLOAT;
  hsize_t freal_size;
  float *temp = NULL;

  if ((data_id = H5Dopen(group_id, label)) < 0) {
    enzo::print(stderr, "ReadParticleField: cannot read {}\n", label);
    enzo::print(stderr, "GROUP_ID = {}, DATA_ID = {}\n", group_id, data_id);
    MPI_Finalize();
    exit(1);
  }

  // Get datatype (float, double, long_double)
  num_type = H5Dget_type(data_id);
  freal_size = H5Tget_size(num_type);
  H5Tclose(num_type);
  switch (freal_size) {
    case 4:
      data_type_id = H5T_NATIVE_FLOAT;
      temp = (float *)malloc(sizeof(float) * nPart);
      break;
    case 8:
      data_type_id = H5T_NATIVE_DOUBLE;
      temp = (float *)malloc(2 * sizeof(float) * nPart);
      break;
    case 12:
    case 16:
      data_type_id = H5T_NATIVE_LDOUBLE;
      temp = (float *)malloc(4 * sizeof(float) * nPart);
      break;
    default:
      enzo::print(stderr, "Unsupported float size {} for {}\n", (unsigned long)freal_size, label);
      H5Dclose(data_id);
      MPI_Finalize();
      exit(1);
  }

  if (H5Dread(data_id, data_type_id, H5S_ALL, H5S_ALL, H5P_DEFAULT, (void *)temp) < 0) {
    enzo::print(stderr, "Error reading {}\n", label);
    MPI_Finalize();
    exit(1);
  }

  // Allocate output double array and cast from on-disk float/double/long double buffer.
  (*data) = (double *)malloc(sizeof(double) * nPart);
  double *temp64 = (double *)temp;
  long double *temp128 = (long double *)temp;

  switch (freal_size) {
    case 4:
      for (n = 0; n < nPart; n++)
        (*data)[n] = (double)temp[n];
      break;
    case 8:
      for (n = 0; n < nPart; n++)
        (*data)[n] = (double)temp64[n];
      break;
    case 12:
    case 16:
      for (n = 0; n < nPart; n++)
        (*data)[n] = (double)temp128[n];
      break;
  }

  free(temp);
  H5Dclose(data_id);
}

/************************************************************************/

/* Reads nPart floating-point elements from HDF5 dataset `label` in `group_id`, inspects
 * the stored byte width (4, 8, or 12/16 bytes), reads into a temporary buffer, and
 * allocates and converts `*data` to C float. Aborts via MPI_Finalize on HDF5 error. */
void ReadParticleFieldHDF5_FLOAT(hid_t group_id, const char *label, int nPart, float **data) {
  int n;
  // HDF variables
  hid_t data_id, num_type, data_type_id = H5T_NATIVE_FLOAT;
  hsize_t freal_size;
  float *temp = NULL;

  if ((data_id = H5Dopen(group_id, label)) < 0) {
    enzo::print(stderr, "ReadParticleField: cannot read {}\n", label);
    enzo::print(stderr, "GROUP_ID = {}, DATA_ID = {}\n", group_id, data_id);
    MPI_Finalize();
    exit(1);
  }

  // Get datatype (float, double, long_double)
  num_type = H5Dget_type(data_id);
  freal_size = H5Tget_size(num_type);
  H5Tclose(num_type);
  switch (freal_size) {
    case 4:
      data_type_id = H5T_NATIVE_FLOAT;
      temp = (float *)malloc(sizeof(float) * nPart);
      break;
    case 8:
      data_type_id = H5T_NATIVE_DOUBLE;
      temp = (float *)malloc(2 * sizeof(float) * nPart);
      break;
    case 12:
    case 16:
      data_type_id = H5T_NATIVE_LDOUBLE;
      temp = (float *)malloc(4 * sizeof(float) * nPart);
      break;
    default:
      enzo::print(stderr, "Unsupported float size {} for {}\n", (unsigned long)freal_size, label);
      H5Dclose(data_id);
      MPI_Finalize();
      exit(1);
  }

  if (H5Dread(data_id, data_type_id, H5S_ALL, H5S_ALL, H5P_DEFAULT, (void *)temp) < 0) {
    enzo::print(stderr, "Error reading {}\n", label);
    MPI_Finalize();
    exit(1);
  }

  // Allocate output float array and cast from on-disk float/double/long double buffer.
  (*data) = (float *)malloc(sizeof(float) * nPart);
  double *temp64 = (double *)temp;
  long double *temp128 = (long double *)temp;

  switch (freal_size) {
    case 4:
      for (n = 0; n < nPart; n++)
        (*data)[n] = (float)temp[n];
      break;
    case 8:
      for (n = 0; n < nPart; n++)
        (*data)[n] = (float)temp64[n];
      break;
    case 12:
    case 16:
      for (n = 0; n < nPart; n++)
        (*data)[n] = (float)temp128[n];
      break;
  }

  free(temp);
  H5Dclose(data_id);
}

/************************************************************************/

/* Reads nPart particle ID integers from HDF5 dataset `label` in `group_id` using
 * enzo::hdf5_mem_type<PINT>() and allocates `*data`. Calls MPI_Finalize on HDF5 error. */
void ReadParticleFieldHDF5_INT(hid_t group_id, const char *label, int nPart, PINT **data) {
  int n;
  // HDF variables
  hid_t data_id, data_type_id;
  PINT *temp = NULL;

  if ((data_id = H5Dopen(group_id, label)) < 0) {
    enzo::print(stderr, "ReadParticleField: cannot read {}\n", label);
    enzo::print(stderr, "GROUP_ID = {}, DATA_ID = {}\n", group_id, data_id);
    MPI_Finalize();
    exit(1);
  }

  data_type_id = enzo::hdf5_mem_type<PINT>();
  temp = (PINT *)malloc(sizeof(PINT) * nPart);

  if (H5Dread(data_id, data_type_id, H5S_ALL, H5S_ALL, H5P_DEFAULT, (void *)temp) < 0) {
    enzo::print(stderr, "Error reading {}\n", label);
    MPI_Finalize();
    exit(1);
  }

  (*data) = (PINT *)malloc(sizeof(PINT) * nPart);
  for (n = 0; n < nPart; n++)
    (*data)[n] = (PINT)temp[n];

  free(temp);
  H5Dclose(data_id);
}
#endif
