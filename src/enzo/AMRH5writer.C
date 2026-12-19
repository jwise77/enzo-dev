/***********************************************************************
 *
 *  file    : AMRH5writer.cpp
 *
 *  Project : Visualization of Adaptive Mesh Refinement Data
 *
 *  Company : Zuse Institute Berlin
 *            All rights reserved.
 *
 *  Author  : Ralf Kaehler                           
 *
 *  Date    : 14.01.2006
 *
 *********************************************************************/

#include <stdlib.h>
#include <stdio.h>
#include <string.h>
#include <assert.h>
#include <math.h>
#include "h5utilities.h"

#include "macros_and_parameters.h"
#include "typedefs.h"
#include "AMRH5writer.h"
#include "StarParticleData.h"
#include "phys_constants.h"

AMRHDF5Writer::AMRHDF5Writer()
    : h5DataType(enzo::hdf5_mem_type<Real>()), staggerType(CELL_CENTERED), fieldType(SCALAR) {

      };

void AMRHDF5Writer::AMRHDF5Create(const char *fileName, const Eint *relativeRefinement,
                                  const hid_t dataType, const staggering stag,
                                  const fieldtype field_type, const Eint cycle, const double time,
                                  const double redshift, const Real root_dx, const Eint overwrite,
                                  const Eint writeTimeFile, const Eint nFields,
                                  const Eint ParticlesOn, const Eint nParticleAttr,
                                  char **FieldNames, bool &error) {
  error = false;
  h5DataType = dataType;
  staggerType = stag;
  fieldType = field_type;

  const char *ParticlePositionLabel[] = {"particle_position_x", "particle_position_y",
                                         "particle_position_z"};
  const char *ParticleVelocityLabel[] = {"particle_velocity_x", "particle_velocity_y",
                                         "particle_velocity_z"};
  const char *ParticleOtherLabel[] = {"particle_type", "particle_index", "particle_mass"};
#ifdef WINDS
  const char *ParticleAttributeLabel[] = {
      "creation_time",  "dynamical_time", "metallicity_fraction", "particle_jet_x",
      "particle_jet_y", "particle_jet_z", "typeia_fraction"};
#else
  const char *ParticleAttributeLabel[] = {"creation_time", "dynamical_time", "metallicity_fraction",
                                          "typeia_fraction"};
#endif

  Eint i;

  for (i = 0; i < 3; i++) {
    rootDelta[i] = -1.0;
    relRef[i] = relativeRefinement[i];
    if (relRef[i] != 2) {
      enzo::print(stderr,
                  "AMRHDF5Writer: Only relative refinement factors of 2,2,2 are supported yet. \n");
      error = true;
      return;
    }
  }

  fileId = H5Fcreate(fileName, H5F_ACC_TRUNC, H5P_DEFAULT, H5P_DEFAULT);

  if (fileId < 0) {
    enzo::print(stderr, "Can't open file {} for writing.\n", fileName);
    error = true;
    return;
  }

  /* Write time data to a text file */

  /* Create global attributes */

  hid_t groupId;

  gridId = 0;
  particlegridId = 0;

  /* Create a string array that has the field names */

  Eint NumberOfParticleFields = (ParticlesOn == TRUE) ? 9 + nParticleAttr : 0;
  Eint NumberOfAllFields = nFields + NumberOfParticleFields;
  Eint iField = 0;
  char **HDF5_FieldNames = new char *[NumberOfAllFields];
  for (i = 0; i < NumberOfAllFields; i++)
    HDF5_FieldNames[i] = new char[64]();

  if (ParticlesOn == TRUE) {
    for (i = 0; i < 3; i++)
      enzo::copy_str(HDF5_FieldNames[iField++], 64, ParticlePositionLabel[i]);
    for (i = 0; i < 3; i++)
      enzo::copy_str(HDF5_FieldNames[iField++], 64, ParticleVelocityLabel[i]);
    for (i = 0; i < 3; i++)
      enzo::copy_str(HDF5_FieldNames[iField++], 64, ParticleOtherLabel[i]);
    for (i = 0; i < nParticleAttr; i++)
      enzo::copy_str(HDF5_FieldNames[iField++], 64, ParticleAttributeLabel[i]);
  }  // ENDIF ParticlesOn

  for (i = 0; i < nFields; i++)
    enzo::copy_str(HDF5_FieldNames[iField++], 64, FieldNames[i]);

  /* Write global attributes */

  char str[100];
  hid_t atype;
  enzo::copy_str(str, "/Parameters and Global Attributes");
  checkErr(groupId = H5Gcreate(fileId, str, 0), str);
  writeScalarAttribute(groupId, enzo::hdf5_mem_type<Eint>(), "staggering", &stag);
  writeScalarAttribute(groupId, enzo::hdf5_mem_type<Eint>(), "NumberOfFields", &nFields);
  writeScalarAttribute(groupId, enzo::hdf5_mem_type<Eint>(), "NumberOfParticleFields",
                       &NumberOfParticleFields);

  atype = H5Tcopy(H5T_C_S1);
  H5Tset_size(atype, H5T_VARIABLE);
  writeArrayAttribute(groupId, atype, NumberOfAllFields, "FieldNames", HDF5_FieldNames);
  H5Tclose(atype);

  //  err |= writeScalarAttribute(groupId, enzo::hdf5_mem_type<Eint>(), "ParticlesPresent",
  //			      &ParticlesOn);

  H5Gclose(groupId);

  H5Fflush(fileId, H5F_SCOPE_LOCAL);

  /* Open the accompanying binary index file */

  enzo::copy_str(str, fileName);
  enzo::append_str(str, ".idx");
  if ((index_file = fopen(str, "w")) == NULL) {
    enzo::print(stderr, "Error opening movie index file {}\n", str);
    error = true;
    for (i = 0; i < NumberOfAllFields; i++)
      delete[] HDF5_FieldNames[i];
    delete[] HDF5_FieldNames;
    return;
  }

  // The pi header is to test the endian since this is a binary
  // file.  The root cell spacing is necessary to calculate the dx for
  // all other grids.
  char nFields8bit = (char)NumberOfAllFields;
  char stag8bit = (char)stag;
  Eint field;
  double test_pi = pi;
  fwrite(&test_pi, sizeof(double), 1, index_file);
  fwrite(&root_dx, sizeof(Real), 1, index_file);
  fwrite(&nFields8bit, sizeof(char), 1, index_file);
  fwrite(&stag8bit, sizeof(char), 1, index_file);
  for (field = 0; field < NumberOfAllFields; field++)
    fwrite(HDF5_FieldNames[field], sizeof(char), 64, index_file);

  for (i = 0; i < NumberOfAllFields; i++)
    delete[] HDF5_FieldNames[i];
  delete[] HDF5_FieldNames;

  /* Write a file with all of the topgrid times*/

  FILE *fptr;
  if (writeTimeFile == 1) {
    if (overwrite)
      fptr = fopen("MovieTimes.dat", "w");
    else
      fptr = fopen("MovieTimes.dat", "a");

    if (fptr == NULL) {
      enzo::print(stderr, "AMRHDF5Writer: Error opening MovieTimes.dat.\n");
      error = true;
      return;
    }

    if (overwrite)
      enzo::print(fptr, "# {:>10s} {:>20s} {:>20s}\n", "Cycle", "Time", "Redshift");

    enzo::print(fptr, "  {:10d} {:20.15f} {:20.15f}\n", cycle, time, redshift);
    fclose(fptr);

  }  // ENDIF writeTimeFile
};

AMRHDF5Writer::~AMRHDF5Writer() {

};

herr_t AMRHDF5Writer::WriteTextures(const Eint timeStep, const double physicalTime,
                                    const Eint levelIndex, const double *delta,

                                    const double *physicalOrigin, const double *gridCenter,
                                    const std::int64_t *integerOrigin,

                                    const Eint *dims, const Eint dim, const Eint nFields,
                                    char **names, void **dataPtr)

/* Write a file with a flat, continuous structure (i.e. not grouped) */

{
  char gridDataName[512], fieldName[1024];
  enzo::format_to_buf(gridDataName, "/grid-{}", gridId);

  hid_t gridGrp, dataspace, dataset;
  hsize_t hdims[2] = {(hsize_t)dims[0], (hsize_t)dims[1]};
  Eint err = 0;
  Eint i;

  /* Write index entry */

  char level8bit = (char)levelIndex;
  short shortdims[3] = {(short)dims[0], (short)dims[1], (short)dims[2]};

  if (dim == 0) {
    fwrite(&gridId, sizeof(Eint), 1, index_file);
    fwrite(&physicalTime, sizeof(double), 1, index_file);
    fwrite(&level8bit, sizeof(char), 1, index_file);
    fwrite(integerOrigin, sizeof(std::int64_t), 3, index_file);
    fwrite(shortdims, sizeof(short), 3, index_file);
  }  // ENDIF dim == 0

  /* Write Data */

  // Create or open grid group
  if (dim == 0) {
    gridGrp = H5Gcreate(fileId, gridDataName, 0);

    /* Write attributes */

    err |= writeScalarAttribute(gridGrp, enzo::hdf5_mem_type<Eint>(), "level", &levelIndex);

    err |= writeScalarAttribute(gridGrp, enzo::hdf5_mem_type<Eint>(), "timestep", &timeStep);

    err |= writeScalarAttribute(gridGrp, H5T_NATIVE_DOUBLE, "time", &physicalTime);

    err |= writeArrayAttribute(gridGrp, H5T_NATIVE_DOUBLE, 3, "center", gridCenter);

    err |= writeArrayAttribute(gridGrp, H5T_NATIVE_DOUBLE, 3, "delta", delta);

    err |= writeArrayAttribute(gridGrp, H5T_NATIVE_DOUBLE, 3, "origin", physicalOrigin);

    err |= writeArrayAttribute(gridGrp, H5T_NATIVE_LLONG, 3, "iorigin", integerOrigin);

  } else
    err |= checkErr(gridGrp = H5Gopen(fileId, gridDataName), gridDataName);

  assert(err == 0);
  if (err != 0) {
    if (gridGrp >= 0)
      H5Gclose(gridGrp);
    return -1;
  }

  for (i = 0; i < nFields; i++) {
    enzo::format_to_buf(fieldName, sizeof(fieldName), "{}/{}-dim{}", gridDataName, names[i], dim);

    dataspace = H5Screate_simple(2, hdims, NULL);
    dataset = H5Dcreate(fileId, fieldName, h5DataType, dataspace, H5P_DEFAULT);
    H5Dwrite(dataset, h5DataType, H5S_ALL, H5S_ALL, H5P_DEFAULT, dataPtr[i]);

    H5Dclose(dataset);
    H5Sclose(dataspace);

  } /* ENDFOR: field */

  H5Gclose(gridGrp);
  H5Fflush(fileId, H5F_SCOPE_LOCAL);

  return 0;
}

/***********************************************************************/

void AMRHDF5Writer::AMRHDF5Close() {
  //  writeRemainingMetaData();

  //  H5Tclose (h5DataType);

  // Number of total grids
  fwrite(&gridId, sizeof(Eint), 1, index_file);
  fclose(index_file);

  H5Fclose(fileId);
};

herr_t AMRHDF5Writer::WriteFlat(const Eint timeStep, const double physicalTime,
                                const double redshift, const Eint levelIndex, const double *delta,

                                const double *physicalOrigin, const std::int64_t *integerOrigin,
                                const Eint *bboxflags, const Eint *nghostzones,

                                const Eint *dims, const Eint fieldNum, const Eint nFields,
                                const Eint nParticles, const char *name, const void *dataPtr)

/* Write a file with a flat, continuous structure (i.e. not grouped) */

{
  char gridDataName[512], fieldName[1024];
  enzo::format_to_buf(gridDataName, "/grid-{}", gridId);
  enzo::format_to_buf(fieldName, sizeof(fieldName), "{}/{}", gridDataName, name);

  hid_t gridGrp, dataspace, dataset;
  hsize_t hdims[3] = {(hsize_t)dims[2], (hsize_t)dims[1], (hsize_t)dims[0]};
  Eint err = 0;
  char level8bit = (char)levelIndex;
  short shortdims[3] = {(short)dims[0], (short)dims[1], (short)dims[2]};

  /* Write index entry */

  if (fieldNum == 0) {
    fwrite(&gridId, sizeof(Eint), 1, index_file);
    fwrite(&physicalTime, sizeof(double), 1, index_file);
    fwrite(&timeStep, sizeof(Eint), 1, index_file);
    fwrite(&redshift, sizeof(double), 1, index_file);
    fwrite(&level8bit, sizeof(char), 1, index_file);
    fwrite(integerOrigin, sizeof(std::int64_t), 3, index_file);
    fwrite(shortdims, sizeof(short), 3, index_file);
    fwrite(&nParticles, sizeof(Eint), 1, index_file);
  }

  if (nFields == 0)
    return 0;

  /* Write Data */

  // Create or open grid group
  if (fieldNum == 0) {
    gridGrp = H5Gcreate(fileId, gridDataName, 0);

    /* Write attributes */

    err |= writeScalarAttribute(gridGrp, enzo::hdf5_mem_type<Eint>(), "level", &levelIndex);

    err |= writeScalarAttribute(gridGrp, enzo::hdf5_mem_type<Eint>(), "timestep", &timeStep);

    err |= writeScalarAttribute(gridGrp, H5T_NATIVE_DOUBLE, "time", &physicalTime);

    err |= writeScalarAttribute(gridGrp, H5T_NATIVE_DOUBLE, "redshift", &redshift);

    err |= writeArrayAttribute(gridGrp, enzo::hdf5_mem_type<Eint>(), 6, "cctk_bbox", bboxflags);

    err |= writeArrayAttribute(gridGrp, enzo::hdf5_mem_type<Eint>(), 3, "cctk_nghostzones",
                               nghostzones);

    err |= writeArrayAttribute(gridGrp, H5T_NATIVE_DOUBLE, 3, "delta", delta);

    err |= writeArrayAttribute(gridGrp, H5T_NATIVE_DOUBLE, 3, "origin", physicalOrigin);

    err |= writeArrayAttribute(gridGrp, H5T_NATIVE_LLONG, 3, "iorigin", integerOrigin);

  } else
    err |= checkErr(gridGrp = H5Gopen(fileId, gridDataName), gridDataName);

  assert(err == 0);
  if (err != 0) {
    if (gridGrp >= 0)
      H5Gclose(gridGrp);
    return -1;
  }

  dataspace = H5Screate_simple(3, hdims, hdims);
  dataset = H5Dcreate(fileId, fieldName, h5DataType, dataspace, H5P_DEFAULT);
  H5Dwrite(dataset, h5DataType, H5S_ALL, H5S_ALL, H5P_DEFAULT, dataPtr);

  H5Dclose(dataset);
  H5Sclose(dataspace);
  H5Gclose(gridGrp);
  H5Fflush(fileId, H5F_SCOPE_LOCAL);

  return 0;
}

/***********************************************************************/

herr_t AMRHDF5Writer::writeParticles(const Eint nPart, const Eint nAttributes,
                                     const Eint nBaryonFields, const Eint Rank, void **pos,
                                     void **vel, void *type, void *ID, void *mass, void **attr) {
  Eint dim, i;
  Eint err = 0;
  hid_t gridGrp, dataspace, dataset, PositionDatatype;
  hsize_t hdims = nPart;
  char gridDataName[100];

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

  enzo::format_to_buf(gridDataName, "/grid-{}", gridId);
  if (nBaryonFields > 0)
    gridGrp = H5Gopen(fileId, gridDataName);
  else
    gridGrp = H5Gcreate(fileId, gridDataName, 0);

  err |= writeScalarAttribute(gridGrp, enzo::hdf5_mem_type<Eint>(), "NumberOfParticles", &nPart);
  assert(err == 0);
  if (err != 0) {
    if (gridGrp >= 0)
      H5Gclose(gridGrp);
    return -1;
  }
  if (nPart == 0) {
    H5Gclose(gridGrp);
    return 0;
  }

  /* Write particle data */

  Eint FLOAT_Size = sizeof(FLOAT);
  switch (FLOAT_Size) {
    case 4:
      PositionDatatype = H5T_NATIVE_FLOAT;
      break;
    case 8:
      PositionDatatype = H5T_NATIVE_DOUBLE;
      break;
    case 12:
    case 16:
      PositionDatatype = H5T_NATIVE_LDOUBLE;
      break;
    default:
      PositionDatatype = H5T_NATIVE_FLOAT;
  }  // ENDSWITCH

  for (dim = 0; dim < Rank; dim++) {
    // Position
    dataspace = H5Screate_simple(1, &hdims, &hdims);
    dataset =
        H5Dcreate(gridGrp, ParticlePositionLabel[dim], PositionDatatype, dataspace, H5P_DEFAULT);
    H5Dwrite(dataset, PositionDatatype, H5S_ALL, H5S_ALL, H5P_DEFAULT, pos[dim]);
    H5Dclose(dataset);
    H5Sclose(dataspace);

    // Velocity
    dataspace = H5Screate_simple(1, &hdims, &hdims);
    dataset = H5Dcreate(gridGrp, ParticleVelocityLabel[dim], h5DataType, dataspace, H5P_DEFAULT);
    H5Dwrite(dataset, h5DataType, H5S_ALL, H5S_ALL, H5P_DEFAULT, vel[dim]);
    H5Dclose(dataset);
    H5Sclose(dataspace);

  }  // ENDFOR dim

  // Type
  dataspace = H5Screate_simple(1, &hdims, &hdims);
  dataset =
      H5Dcreate(gridGrp, "particle_type", enzo::hdf5_file_type<Eint>(), dataspace, H5P_DEFAULT);
  H5Dwrite(dataset, enzo::hdf5_mem_type<Eint>(), H5S_ALL, H5S_ALL, H5P_DEFAULT, type);
  H5Dclose(dataset);
  H5Sclose(dataspace);

  // ID
  dataspace = H5Screate_simple(1, &hdims, &hdims);
  dataset =
      H5Dcreate(gridGrp, "particle_index", enzo::hdf5_file_type<PINT>(), dataspace, H5P_DEFAULT);
  H5Dwrite(dataset, enzo::hdf5_mem_type<PINT>(), H5S_ALL, H5S_ALL, H5P_DEFAULT, ID);
  H5Dclose(dataset);
  H5Sclose(dataspace);

  // Mass
  dataspace = H5Screate_simple(1, &hdims, &hdims);
  dataset = H5Dcreate(gridGrp, "particle_mass", h5DataType, dataspace, H5P_DEFAULT);
  H5Dwrite(dataset, h5DataType, H5S_ALL, H5S_ALL, H5P_DEFAULT, mass);
  H5Dclose(dataset);
  H5Sclose(dataspace);

  // Attributes
  for (i = 0; i < nAttributes; i++) {
    dataspace = H5Screate_simple(1, &hdims, &hdims);
    dataset = H5Dcreate(gridGrp, ParticleAttributeLabel[i], h5DataType, dataspace, H5P_DEFAULT);
    H5Dwrite(dataset, h5DataType, H5S_ALL, H5S_ALL, H5P_DEFAULT, attr[i]);
    H5Dclose(dataset);
    H5Sclose(dataspace);
  }  // ENDFOR attributes

  H5Gclose(gridGrp);
  H5Fflush(fileId, H5F_SCOPE_LOCAL);

  return 0;
}

/***********************************************************************/

void AMRHDF5Writer::IncreaseGridCount() {
  gridId++;
}

/* The following 2 functions were made for NON_DM_PARTICLES_MERGED_LEVEL
  - Ji-hoon Kim, Apr. 2010 */

/***********************************************************************/

void AMRHDF5Writer::IncreaseParticleGridCount() {
  particlegridId++;
}

/***********************************************************************/

herr_t AMRHDF5Writer::writeParticles2(
    const Eint nPart, const Eint nAttributes, const Eint nBaryonFields, const Eint Rank, void **pos,
    void **vel, void *type, void *ID, void *mass, void **attr, Eint &alreadyopenedentry,
    Eint &NumberOfStarParticlesOnProcOnLvlEntry,

    const Eint timeStep, const double physicalTime, const double redshift, const Eint levelIndex,
    const double *delta,

    const double *physicalOrigin, const std::int64_t *integerOrigin, const Eint *bboxflags,
    const Eint *nghostzones) {
  Eint dim, i, nPart_recorded_here, nPart_recorded_here_new;
  Eint err = 0;
  hid_t gridGrp, dataspace, dataspace2, dataset, PositionDatatype, attrname;
  hsize_t hdims, hdims2;
  char gridDataName[100];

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

  /* if there's no particle, don't bother,
     but if this is a root-level grid, print them anyway --> for Ralf's visualization purpose! */
  if (nPart == 0 && levelIndex != 0)
    return 0;

  enzo::format_to_buf(gridDataName, "/particlegrid-{}", particlegridId);
  enzo::print(stdout,
              "AMRH5writer: nPart = {} (NofSP_OnProcOnLvl = {}), alreadyopenedentry = {}, "
              "gridDataName = {}\n",
              nPart, NumberOfStarParticlesOnProcOnLvlEntry, alreadyopenedentry,
              gridDataName);  //#####

  if (alreadyopenedentry == FALSE) {
    gridGrp = H5Gcreate(fileId_particle, gridDataName, 0);

    err |= writeScalarAttribute(gridGrp, enzo::hdf5_mem_type<Eint>(), "level", &levelIndex);
    err |= writeScalarAttribute(gridGrp, enzo::hdf5_mem_type<Eint>(), "timestep", &timeStep);
    err |= writeScalarAttribute(gridGrp, H5T_NATIVE_DOUBLE, "time", &physicalTime);
    err |= writeScalarAttribute(gridGrp, H5T_NATIVE_DOUBLE, "redshift", &redshift);
    err |= writeArrayAttribute(gridGrp, enzo::hdf5_mem_type<Eint>(), 6, "cctk_bbox", bboxflags);
    err |= writeArrayAttribute(gridGrp, enzo::hdf5_mem_type<Eint>(), 3, "cctk_nghostzones",
                               nghostzones);
    err |= writeArrayAttribute(gridGrp, H5T_NATIVE_DOUBLE, 3, "delta", delta);
    err |= writeArrayAttribute(gridGrp, H5T_NATIVE_DOUBLE, 3, "origin", physicalOrigin);
    err |= writeArrayAttribute(gridGrp, H5T_NATIVE_LLONG, 3, "iorigin", integerOrigin);
    err |= writeScalarAttribute(gridGrp, enzo::hdf5_mem_type<Eint>(), "NumberOfStarParticles",
                                &NumberOfStarParticles);
    err |= writeScalarAttribute(gridGrp, enzo::hdf5_mem_type<Eint>(),
                                "NumberOfStarParticlesOnProcOnLvlEntry",
                                &NumberOfStarParticlesOnProcOnLvlEntry);
    err |=
        writeScalarAttribute(gridGrp, enzo::hdf5_mem_type<Eint>(), "nPart_recorded_here", &nPart);
  } else {
    gridGrp = H5Gopen(fileId_particle, gridDataName);

    attrname = H5Aopen_name(gridGrp, "nPart_recorded_here");
    H5Aread(attrname, enzo::hdf5_mem_type<Eint>(), &nPart_recorded_here);

    // increase the recorded number of star particles
    nPart_recorded_here_new = nPart_recorded_here + nPart;
    H5Awrite(attrname, enzo::hdf5_mem_type<Eint>(), &nPart_recorded_here_new);
    H5Aclose(attrname);

    enzo::print(stdout, "nPart_recorded_here was {}, is now {} \n", nPart_recorded_here,
                nPart_recorded_here_new);  //#####
  }

  assert(err == 0);
  if (err != 0) {
    if (gridGrp >= 0)
      H5Gclose(gridGrp);
    return -1;
  }
  if (nPart == 0) {
    H5Gclose(gridGrp);
    return 0;
  }

  /* Write particle data */

  Eint FLOAT_Size = sizeof(FLOAT);
  switch (FLOAT_Size) {
    case 4:
      PositionDatatype = H5T_NATIVE_FLOAT;
      break;
    case 8:
      PositionDatatype = H5T_NATIVE_DOUBLE;
      break;
    case 12:
    case 16:
      PositionDatatype = H5T_NATIVE_LDOUBLE;
      break;
    default:
      PositionDatatype = H5T_NATIVE_FLOAT;
  }  // ENDSWITCH

  if (alreadyopenedentry == FALSE) {
    //When creating the group, the size is NumberOfStarParticlesOnProcEntry
    hdims = NumberOfStarParticlesOnProcOnLvlEntry;

    // setting the maximum size to be NULL is critical,
    // in order to extend the size later with H5Dextend
    dataspace = H5Screate_simple(1, &hdims, NULL);

    for (dim = 0; dim < Rank; dim++) {
      // Position
      dataset =
          H5Dcreate(gridGrp, ParticlePositionLabel[dim], PositionDatatype, dataspace, H5P_DEFAULT);
      H5Dwrite(dataset, PositionDatatype, H5S_ALL, H5S_ALL, H5P_DEFAULT, pos[dim]);
      H5Dclose(dataset);

      // Velocity
      dataset = H5Dcreate(gridGrp, ParticleVelocityLabel[dim], h5DataType, dataspace, H5P_DEFAULT);
      H5Dwrite(dataset, h5DataType, H5S_ALL, H5S_ALL, H5P_DEFAULT, vel[dim]);
      H5Dclose(dataset);

    }  // ENDFOR dim

    // Type
    dataset =
        H5Dcreate(gridGrp, "particle_type", enzo::hdf5_file_type<Eint>(), dataspace, H5P_DEFAULT);
    H5Dwrite(dataset, enzo::hdf5_mem_type<Eint>(), H5S_ALL, H5S_ALL, H5P_DEFAULT, type);
    H5Dclose(dataset);

    // ID
    dataset =
        H5Dcreate(gridGrp, "particle_index", enzo::hdf5_file_type<PINT>(), dataspace, H5P_DEFAULT);
    H5Dwrite(dataset, enzo::hdf5_mem_type<PINT>(), H5S_ALL, H5S_ALL, H5P_DEFAULT, ID);
    H5Dclose(dataset);

    // Mass
    dataset = H5Dcreate(gridGrp, "particle_mass", h5DataType, dataspace, H5P_DEFAULT);
    H5Dwrite(dataset, h5DataType, H5S_ALL, H5S_ALL, H5P_DEFAULT, mass);
    H5Dclose(dataset);

    // Attributes
    for (i = 0; i < nAttributes; i++) {
      dataset = H5Dcreate(gridGrp, ParticleAttributeLabel[i], h5DataType, dataspace, H5P_DEFAULT);
      H5Dwrite(dataset, h5DataType, H5S_ALL, H5S_ALL, H5P_DEFAULT, attr[i]);
      H5Dclose(dataset);
    }  // ENDFOR attributes

    H5Sclose(dataspace);

    //    alreadyopenedentry = TRUE;  //now it is fully open   //#####

  } else {
    // When group alreadyopened,
    // first extend the filespace, and then append the new particles at the end

    hsize_t file_count[1], file_offset[1];

    file_offset[0] = nPart_recorded_here;
    file_count[0] = nPart;

    hdims = NumberOfStarParticlesOnProcOnLvlEntry;  //file
    hdims2 = nPart;                                 //memory

    dataspace = H5Screate_simple(1, &hdims, NULL);
    dataspace2 = H5Screate_simple(1, &hdims2, NULL);
    H5Sselect_hyperslab(dataspace, H5S_SELECT_SET, file_offset, NULL, file_count, NULL);

    for (dim = 0; dim < Rank; dim++) {
      // Position
      dataset = H5Dopen(gridGrp, ParticlePositionLabel[dim]);
      H5Dwrite(dataset, PositionDatatype, dataspace2, dataspace, H5P_DEFAULT, pos[dim]);
      H5Dclose(dataset);

      // Velocity
      dataset = H5Dopen(gridGrp, ParticleVelocityLabel[dim]);
      H5Dwrite(dataset, h5DataType, dataspace2, dataspace, H5P_DEFAULT, vel[dim]);
      H5Dclose(dataset);

    }  // ENDFOR dim

    // Type
    dataset = H5Dopen(gridGrp, "particle_type");
    H5Dwrite(dataset, enzo::hdf5_mem_type<Eint>(), dataspace2, dataspace, H5P_DEFAULT, type);
    H5Dclose(dataset);

    // ID
    dataset = H5Dopen(gridGrp, "particle_index");
    H5Dwrite(dataset, enzo::hdf5_mem_type<PINT>(), dataspace2, dataspace, H5P_DEFAULT, ID);
    H5Dclose(dataset);

    // Mass
    dataset = H5Dopen(gridGrp, "particle_mass");
    H5Dwrite(dataset, h5DataType, dataspace2, dataspace, H5P_DEFAULT, mass);
    H5Dclose(dataset);

    // Attributes
    for (i = 0; i < nAttributes; i++) {
      dataset = H5Dopen(gridGrp, ParticleAttributeLabel[i]);
      H5Dwrite(dataset, h5DataType, dataspace2, dataspace, H5P_DEFAULT, attr[i]);
      H5Dclose(dataset);
    }  // ENDFOR attributes

    H5Sclose(dataspace);
    H5Sclose(dataspace2);

  }  // ENDIF alreadyopenedentry

  H5Gclose(gridGrp);
  H5Fflush(fileId_particle, H5F_SCOPE_LOCAL);

  return 0;
}

/* The following 4 functions were made for NON_DM_PARTICLES_IN_MERGED_ALL
  - Ji-hoon Kim, Apr. 2010 */

/***********************************************************************/

void AMRHDF5Writer::IncreaseOutputParticleCount() {
  output_particle++;
}

/***********************************************************************/

void AMRHDF5Writer::AMRHDF5CloseSeparateParticles() {
  H5Fclose(fileId_particle);
}

/***********************************************************************/

void AMRHDF5Writer::AMRHDF5CreateSeparateParticles(const char *fileName, const Eint ParticlesOn,
                                                   const Eint nParticleAttr, bool &error) {
  error = false;

  const char *ParticlePositionLabel[] = {"particle_position_x", "particle_position_y",
                                         "particle_position_z"};
  const char *ParticleVelocityLabel[] = {"particle_velocity_x", "particle_velocity_y",
                                         "particle_velocity_z"};
  const char *ParticleOtherLabel[] = {"particle_type", "particle_index", "particle_mass"};
#ifdef WINDS
  const char *ParticleAttributeLabel[] = {
      "creation_time",  "dynamical_time", "metallicity_fraction", "particle_jet_x",
      "particle_jet_y", "particle_jet_z", "typeia_fraction"};
#else
  const char *ParticleAttributeLabel[] = {"creation_time", "dynamical_time", "metallicity_fraction",
                                          "typeia_fraction"};
#endif

  Eint i;

  fileId_particle = H5Fcreate(fileName, H5F_ACC_TRUNC, H5P_DEFAULT, H5P_DEFAULT);

  if (fileId_particle < 0) {
    enzo::print(stderr, "Can't open file {} for writing.\n", fileName);
    error = true;
    return;
  }

  /* Write time data to a text file */

  /* Create global attributes */

  hid_t groupId;

  gridId = 0;
  output_particle = 0;  //This is the counter when recording particles in separate hdf5 file

  /* Create a string array that has the field names */

  Eint NumberOfParticleFields = (ParticlesOn == TRUE) ? 9 + nParticleAttr : 0;
  Eint iField = 0;
  char **HDF5_FieldNames = new char *[NumberOfParticleFields];
  for (i = 0; i < NumberOfParticleFields; i++)
    HDF5_FieldNames[i] = new char[64];

  if (ParticlesOn == TRUE) {
    for (i = 0; i < 3; i++)
      enzo::copy_str(HDF5_FieldNames[iField++], 64, ParticlePositionLabel[i]);
    for (i = 0; i < 3; i++)
      enzo::copy_str(HDF5_FieldNames[iField++], 64, ParticleVelocityLabel[i]);
    for (i = 0; i < 3; i++)
      enzo::copy_str(HDF5_FieldNames[iField++], 64, ParticleOtherLabel[i]);
    for (i = 0; i < nParticleAttr; i++)
      enzo::copy_str(HDF5_FieldNames[iField++], 64, ParticleAttributeLabel[i]);
  }  // ENDIF ParticlesOn

  /* Write global attributes */

  char str[100];
  hid_t atype;
  enzo::copy_str(str, "/Parameters and Global Attributes");
  checkErr(groupId = H5Gcreate(fileId_particle, str, 0), str);
  if (groupId < 0) {
    error = true;
    for (i = 0; i < NumberOfParticleFields; i++)
      delete[] HDF5_FieldNames[i];
    delete[] HDF5_FieldNames;
    return;
  }
  writeScalarAttribute(groupId, enzo::hdf5_mem_type<Eint>(), "NumberOfParticleFields",
                       &NumberOfParticleFields);

  atype = H5Tcopy(H5T_C_S1);
  H5Tset_size(atype, H5T_VARIABLE);
  writeArrayAttribute(groupId, atype, NumberOfParticleFields, "FieldNames", HDF5_FieldNames);
  H5Tclose(atype);
  for (i = 0; i < NumberOfParticleFields; i++)
    delete[] HDF5_FieldNames[i];
  delete[] HDF5_FieldNames;

  H5Gclose(groupId);

  H5Fflush(fileId_particle, H5F_SCOPE_LOCAL);
};

/***********************************************************************/

herr_t AMRHDF5Writer::writeSeparateParticles(const Eint nPart, const Eint nAttributes,
                                             const Eint Rank, void **pos, void **vel, void *type,
                                             void *ID, void *mass, void **attr, double physicalTime,
                                             double redshift, Eint &alreadyopenedentry,
                                             Eint &NumberOfStarParticlesOnProcEntry) {
  Eint dim, i, nPart_recorded_here, nPart_recorded_here_new;
  Eint err = 0;
  hsize_t hdims, hdims2;

  hid_t partGrp, dataspace, dataspace2, dataset, PositionDatatype, attrname;
  char partDataName[100];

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

  if (nPart == 0)
    return 0;

  enzo::format_to_buf(partDataName, "/Timestep-{}", output_particle);
  //  fprintf(stdout, "AMRH5writer: nPart = %" ISYM ", alreadyopenedentry = %" ISYM ", partDataName = %s\n",
  //	  nPart, alreadyopenedentry, partDataName);
  //  fprintf(stdout, "fileId_particle = %g\n", fileId_particle);

  if (alreadyopenedentry == FALSE) {
    partGrp = H5Gcreate(fileId_particle, partDataName, 0);
    err |= writeScalarAttribute(partGrp, enzo::hdf5_mem_type<Eint>(), "NumberOfStarParticles",
                                &NumberOfStarParticles);
    err |=
        writeScalarAttribute(partGrp, enzo::hdf5_mem_type<Eint>(),
                             "NumberOfStarParticlesOnProcEntry", &NumberOfStarParticlesOnProcEntry);
    err |=
        writeScalarAttribute(partGrp, enzo::hdf5_mem_type<Eint>(), "nPart_recorded_here", &nPart);
    err |= writeScalarAttribute(partGrp, H5T_NATIVE_DOUBLE, "time", &physicalTime);
    err |= writeScalarAttribute(partGrp, H5T_NATIVE_DOUBLE, "redshift", &redshift);
  } else {
    partGrp = H5Gopen(fileId_particle, partDataName);

    attrname = H5Aopen_name(partGrp, "nPart_recorded_here");
    H5Aread(attrname, enzo::hdf5_mem_type<Eint>(), &nPart_recorded_here);

    // increase the recorded number of star particles
    nPart_recorded_here_new = nPart_recorded_here + nPart;
    H5Awrite(attrname, enzo::hdf5_mem_type<Eint>(), &nPart_recorded_here_new);
    H5Aclose(attrname);

    //  fprintf(stdout, "AMRH5writer: nPart = %" ISYM ", alreadyopenedentry = %" ISYM ", partDataName = %s\n"
    //	  "nPart_recorded_here was %d, is now %d \n",
    //	  nPart, alreadyopenedentry, partDataName,
    //	  nPart_recorded_here, nPart_recorded_here_new);
  }

  assert(err == 0);
  if (err != 0) {
    if (partGrp >= 0)
      H5Gclose(partGrp);
    return -1;
  }

  /* Write particle data */

  Eint FLOAT_Size = sizeof(FLOAT);
  switch (FLOAT_Size) {
    case 4:
      PositionDatatype = H5T_NATIVE_FLOAT;
      break;
    case 8:
      PositionDatatype = H5T_NATIVE_DOUBLE;
      break;
    case 12:
    case 16:
      PositionDatatype = H5T_NATIVE_LDOUBLE;
      break;
    default:
      PositionDatatype = H5T_NATIVE_FLOAT;
  }  // ENDSWITCH

  if (alreadyopenedentry == FALSE) {
    //When creating the group, the size is NumberOfStarParticlesOnProcEntry
    hdims = NumberOfStarParticlesOnProcEntry;

    //setting the maximum size to be NULL is critical,
    // in order to extend the size later with H5Dextend
    dataspace = H5Screate_simple(1, &hdims, NULL);

    for (dim = 0; dim < Rank; dim++) {
      // Position
      dataset =
          H5Dcreate(partGrp, ParticlePositionLabel[dim], PositionDatatype, dataspace, H5P_DEFAULT);
      H5Dwrite(dataset, PositionDatatype, H5S_ALL, H5S_ALL, H5P_DEFAULT, pos[dim]);
      H5Dclose(dataset);

      // Velocity
      dataset = H5Dcreate(partGrp, ParticleVelocityLabel[dim], h5DataType, dataspace, H5P_DEFAULT);
      H5Dwrite(dataset, h5DataType, H5S_ALL, H5S_ALL, H5P_DEFAULT, vel[dim]);
      H5Dclose(dataset);

    }  // ENDFOR dim

    // Type
    dataset =
        H5Dcreate(partGrp, "particle_type", enzo::hdf5_file_type<Eint>(), dataspace, H5P_DEFAULT);
    H5Dwrite(dataset, enzo::hdf5_mem_type<Eint>(), H5S_ALL, H5S_ALL, H5P_DEFAULT, type);
    H5Dclose(dataset);

    // ID
    dataset =
        H5Dcreate(partGrp, "particle_index", enzo::hdf5_file_type<PINT>(), dataspace, H5P_DEFAULT);
    H5Dwrite(dataset, enzo::hdf5_mem_type<PINT>(), H5S_ALL, H5S_ALL, H5P_DEFAULT, ID);
    H5Dclose(dataset);

    // Mass
    dataset = H5Dcreate(partGrp, "particle_mass", h5DataType, dataspace, H5P_DEFAULT);
    H5Dwrite(dataset, h5DataType, H5S_ALL, H5S_ALL, H5P_DEFAULT, mass);
    H5Dclose(dataset);

    // Attributes
    for (i = 0; i < nAttributes; i++) {
      dataset = H5Dcreate(partGrp, ParticleAttributeLabel[i], h5DataType, dataspace, H5P_DEFAULT);
      H5Dwrite(dataset, h5DataType, H5S_ALL, H5S_ALL, H5P_DEFAULT, attr[i]);
      H5Dclose(dataset);
    }  // ENDFOR attributes

    H5Sclose(dataspace);

    alreadyopenedentry = TRUE;  //now it is fully open

  } else {
    // When group alreadyopened,
    // first extend the filespace, and then append the new particles at the end

    hsize_t file_count[1], file_offset[1];

    file_offset[0] = nPart_recorded_here;
    file_count[0] = nPart;

    hdims = NumberOfStarParticlesOnProcEntry;  //file
    hdims2 = nPart;                            //memory

    dataspace = H5Screate_simple(1, &hdims, NULL);
    dataspace2 = H5Screate_simple(1, &hdims2, NULL);
    H5Sselect_hyperslab(dataspace, H5S_SELECT_SET, file_offset, NULL, file_count, NULL);

    for (dim = 0; dim < Rank; dim++) {
      // Position
      dataset = H5Dopen(partGrp, ParticlePositionLabel[dim]);
      H5Dwrite(dataset, PositionDatatype, dataspace2, dataspace, H5P_DEFAULT, pos[dim]);
      H5Dclose(dataset);

      // Velocity
      dataset = H5Dopen(partGrp, ParticleVelocityLabel[dim]);
      H5Dwrite(dataset, h5DataType, dataspace2, dataspace, H5P_DEFAULT, vel[dim]);
      H5Dclose(dataset);

    }  // ENDFOR dim

    // Type
    dataset = H5Dopen(partGrp, "particle_type");
    H5Dwrite(dataset, enzo::hdf5_mem_type<Eint>(), dataspace2, dataspace, H5P_DEFAULT, type);
    H5Dclose(dataset);

    // ID
    dataset = H5Dopen(partGrp, "particle_index");
    H5Dwrite(dataset, enzo::hdf5_mem_type<PINT>(), dataspace2, dataspace, H5P_DEFAULT, ID);
    H5Dclose(dataset);

    // Mass
    dataset = H5Dopen(partGrp, "particle_mass");
    H5Dwrite(dataset, h5DataType, dataspace2, dataspace, H5P_DEFAULT, mass);
    H5Dclose(dataset);

    // Attributes
    for (i = 0; i < nAttributes; i++) {
      dataset = H5Dopen(partGrp, ParticleAttributeLabel[i]);
      H5Dwrite(dataset, h5DataType, dataspace2, dataspace, H5P_DEFAULT, attr[i]);
      H5Dclose(dataset);
    }  // ENDFOR attributes

    H5Sclose(dataspace);
    H5Sclose(dataspace2);

  }  // ENDIF alreadyopenedentry

  H5Gclose(partGrp);
  H5Fflush(fileId_particle, H5F_SCOPE_LOCAL);

  return 0;
}
