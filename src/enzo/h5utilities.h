/*********************************************************************
 *
 *  file    : h5utilities.h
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

#ifndef _HDF5_UTILITIES_
#define _HDF5_UTILITIES_

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include <hdf5.h>

typedef int nativeTypeId;
const nativeTypeId NTID_unknown = -1, NTID_float = 0, NTID_double = 1, NTID_int16 = 2,
                   NTID_int32 = 3, NDTI_uint8 = 4, NTID_uint16 = 5;

////////////////////////////////////////////////////
///// HDF5 wrapper functionality
////////////////////////////////////////////////////

int checkErr(int err, const char *name, const bool callAssert = false);

int readAttribute(const hid_t loc_id, const hid_t type_id, const char *attrName, void *result,
                  const bool callAssert = false);

int writeScalarAttribute(hid_t loc_id, hid_t type_id, const char *attrName, const void *buffer);

int writeArrayAttribute(hid_t loc_id, hid_t type_id, const hsize_t dims, const char *attrName,
                        const void *buffer);

int writeArrayDataset(hid_t loc_id, hid_t type_id, int ndims, hsize_t *dims, const char *attrName,
                      const void *buffer);

int writeStringAttribute(hid_t loc_id, const char *datasetname, const char *data);

hid_t openH5File(const char *filename);

nativeTypeId h5Type2NativeType(const hid_t h5type);

#ifdef __cplusplus
#include <cstddef>
#include <vector>

namespace enzo::h5 {

// Create and write a 1D HDF5 dataset named name with count elements (file_type
// on disk, mem_type in memory) under loc_id; skips H5Dwrite when count == 0 or
// data == nullptr and returns true on success.
inline bool write_dataset_1d(hid_t loc_id, const char *name, hid_t file_type, hid_t mem_type,
                             hsize_t count, const void *data) noexcept {
  const hid_t dspace = H5Screate_simple(1, &count, nullptr);
  if (dspace < 0) {
    return false;
  }
  const hid_t dset =
      H5Dcreate2(loc_id, name, file_type, dspace, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
  if (dset < 0) {
    H5Sclose(dspace);
    return false;
  }
  const herr_t st = (count > 0 && data != nullptr)
                        ? H5Dwrite(dset, mem_type, H5S_ALL, H5S_ALL, H5P_DEFAULT, data)
                        : static_cast<herr_t>(0);
  H5Dclose(dset);
  H5Sclose(dspace);
  return st >= 0;
}

// Read a 1D HDF5 dataset named name under loc_id into out using mem_type,
// resizing out to the dataset extent (allowing empty 0-element datasets).
// Returns false if the link is absent or any HDF5 API call fails.
template <typename T>
inline bool read_dataset_1d(hid_t loc_id, const char *name, hid_t mem_type, std::vector<T> &out) {
  if (H5Lexists(loc_id, name, H5P_DEFAULT) <= 0) {
    return false;
  }
  const hid_t dset = H5Dopen2(loc_id, name, H5P_DEFAULT);
  if (dset < 0) {
    return false;
  }
  const hid_t dspace = H5Dget_space(dset);
  const hssize_t npts = (dspace >= 0) ? H5Sget_simple_extent_npoints(dspace) : -1;
  if (dspace >= 0) {
    H5Sclose(dspace);
  }
  if (npts < 0) {
    H5Dclose(dset);
    return false;
  }
  out.resize(static_cast<std::size_t>(npts));
  herr_t st = 0;
  if (npts > 0) {
    st = H5Dread(dset, mem_type, H5S_ALL, H5S_ALL, H5P_DEFAULT, out.data());
  }
  H5Dclose(dset);
  return st >= 0;
}

}  // namespace enzo::h5
#endif  // __cplusplus

#endif
