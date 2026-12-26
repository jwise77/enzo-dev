/*********************************************************************
 *
 *  file    : h5utilities.cpp
 *
 *  Project : Visualization of Adaptive Mesh Refinement Data
 *
 *  Company : Zuse Institute Berlin
 *            All rights reserved.
 *
 *  Author  : Ralf Kaehler                           
 *
 *  Date    : 26.01.2006
 *
 *********************************************************************/

#include "EnzoFormat.h"
#include <stdlib.h>
#include <string.h>
#include <assert.h>
#include <vector>
#include <string>

#include <hdf5.h>

// need the following ifdef to make standalone version of carpet2amira
// independent of hxhdf5 and hence of amira kernel libs ...
//#define CARPET2AMIRA_MAKESTANDALONE
//#ifndef CARPET2AMIRA_MAKESTANDALONE
//#include <hxhdf5/hxhdf5.h>
//#endif

#include "h5utilities.h"

// Inspect HDF5 return status arg (< 0 indicates error). Prints an error naming
// name to stderr, asserts !callAssert, and returns 1 on failure or 0 on success.
int checkErr(int arg, const char *name, const bool callAssert) {
  if (arg < 0) {
    enzo::print(stderr, "Error accessing {}. \n", name);
    assert(!callAssert);
    return 1;
  }
  return 0;
}

// Open HDF5 file at filename in read-only mode (H5F_ACC_RDONLY) using standard
// H5Fopen (legacy Amira hx5set_driver path is disabled via DOIT). Returns file
// handle hid_t (>= 0) on success or negative on failure.
hid_t openH5File(const char *filename) {
  hid_t fileId = -1;

  // need the following ifdef to make standalone version of carpet2amira
  // independent of hxhdf5 and hence of amira kernel libs ...

  //#ifdef CARPET2AMIRA_MAKESTANDALONE
#define DOIT
#ifdef DOIT

  // try to open HDF5 files
  fileId = H5Fopen(filename, H5F_ACC_RDONLY, H5P_DEFAULT);

#else

  hid_t prop = H5Pcreate(H5P_FILE_ACCESS);

  if (prop < 0) {
    err = 1;
  }

  if (!err) {
    if (hx5set_driver(filename, prop) < 0) {
      err = 2;
    }
  }

  if (!err) {
    fileId = H5Fopen(filename, H5F_ACC_RDONLY, prop);
    if (fileId < 0) {
      err = 3;
    }
  }

  if (prop >= 0) {
    H5Pclose(prop);
  }

#endif
#undef DOIT

  return fileId;
}

// Open, read into result using HDF5 memory type type_id, and close attribute
// attrName on loc_id. Returns bitwise OR of checkErr failure flags.
int readAttribute(const hid_t loc_id, const hid_t type_id, const char *attrName, void *result,
                  const bool callAssert) {
  hid_t attr;
  int err = 0;

  err |= checkErr(attr = H5Aopen_name(loc_id, attrName), attrName, callAssert);
  if (attr >= 0) {
    err |= checkErr(H5Aread(attr, type_id, result), attrName, callAssert);
    err |= checkErr(H5Aclose(attr), attrName, callAssert);
  }

  return err;
}

// Create scalar dataspace and write scalar attribute attrName of type type_id
// from buffer onto loc_id. Returns bitwise OR of checkErr failure flags.
int writeScalarAttribute(hid_t loc_id, hid_t type_id, const char *attrName, const void *buffer) {
  hid_t attrs, attr;

  int err = 0;

  err |= checkErr(attrs = H5Screate(H5S_SCALAR), attrName);
  err |= checkErr(attr = H5Acreate(loc_id, attrName, type_id, attrs, H5P_DEFAULT), attrName);
  err |= checkErr(H5Awrite(attr, type_id, buffer), attrName);
  err |= checkErr(H5Sclose(attrs), attrName);
  err |= checkErr(H5Aclose(attr), attrName);

  return (err);
}

// Create 1D dataspace of extent dims and write array attribute attrName of
// type type_id from buffer onto loc_id. Returns bitwise OR of checkErr flags.
int writeArrayAttribute(hid_t loc_id, hid_t type_id, const hsize_t dims, const char *attrName,
                        const void *buffer) {
  hid_t dataspace_id, attribute_id;
  int err = 0;

  err |= checkErr(dataspace_id = H5Screate_simple(1, &dims, NULL), attrName);
  err |= checkErr(attribute_id = H5Acreate(loc_id, attrName, type_id, dataspace_id, H5P_DEFAULT),
                  attrName);
  err |= checkErr(H5Awrite(attribute_id, type_id, buffer), attrName);
  err |= checkErr(H5Aclose(attribute_id), attrName);
  err |= checkErr(H5Sclose(dataspace_id), attrName);

  return err;
}

// Create ndims-dimensional dataset attrName with extents dims on loc_id, write
// buffer of type type_id, and close handles. Returns bitwise OR of checkErr flags.
int writeArrayDataset(hid_t loc_id, hid_t type_id, int ndims, hsize_t *dims, const char *attrName,
                      const void *buffer) {
  hid_t dataspace_id, dataset_id;
  int err = 0;

  err |= checkErr(dataspace_id = H5Screate_simple(ndims, dims, NULL), attrName);
  err |= checkErr(dataset_id = H5Dcreate(loc_id, attrName, type_id, dataspace_id, H5P_DEFAULT),
                  attrName);
  err |= checkErr(H5Dwrite(dataset_id, type_id, H5S_ALL, H5S_ALL, H5P_DEFAULT, buffer), attrName);
  err |= checkErr(H5Dclose(dataset_id), attrName);
  err |= checkErr(H5Sclose(dataspace_id), attrName);

  return err;
}

// Write fixed-length C-string attribute name onto loc_id using a scalar
// dataspace and H5T_C_S1 datatype (clamping empty string size to 1 for HDF5).
int writeStringAttribute(hid_t loc_id, const char *name, const char *data) {
  int err = 0;

  hid_t dataspace, attr, datatype;
  int str_length = strlen(data);
  if (str_length == 0)
    str_length = 1;

  err |= checkErr(dataspace = H5Screate(H5S_SCALAR), data);
  err |= checkErr(datatype = H5Tcopy(H5T_C_S1), data);
  err |= checkErr(H5Tset_size(datatype, str_length), data);
  err |= checkErr(attr = H5Acreate(loc_id, name, datatype, dataspace, H5P_DEFAULT), data);

  err |= checkErr(H5Awrite(attr, datatype, data), data);
  err |= checkErr(H5Sclose(dataspace), data);
  err |= checkErr(H5Aclose(attr), data);
  err |= checkErr(H5Tclose(datatype), data);

  return err;
}

#if 1
// Map an open HDF5 datatype h5type (class, bit width, signedness) to the
// corresponding nativeTypeId enum value; asserts on unsupported HDF5 types.
nativeTypeId h5Type2NativeType(const hid_t h5type) {
  assert(h5type > 0);

  const H5T_class_t h5class = H5Tget_class(h5type);
  const size_t h5prec = H5Tget_precision(h5type);
  const H5T_sign_t h5sign = H5Tget_sign(h5type);

  if (h5class == H5T_FLOAT) {
    if (h5prec == 32) {
      return NTID_float;
    } else if (h5prec == 64) {
      return NTID_double;
    } else {
      assert(0);
    }

    // Map signed 16/32-bit and unsigned 8/16-bit integer HDF5 types (preserving
    // the legacy NDTI_uint8 enumerator spelling).
  } else if (h5class == H5T_INTEGER) {
    if (h5sign == H5T_SGN_2) {
      if (h5prec == 16) {
        return NTID_int16;
      } else if (h5prec == 32) {
        return NTID_int32;
      } else {
        assert(0);
      }
    } else if (h5sign == H5T_SGN_NONE) {
      if (h5prec == 8) {
        return NDTI_uint8;
      } else if (h5prec == 16) {
        return NTID_uint16;
      } else {
        assert(0);
      }

    } else {
      assert(0);
    }

  } else {
    assert(0);
  }

  assert(0);

  return NTID_unknown;
};
#endif
