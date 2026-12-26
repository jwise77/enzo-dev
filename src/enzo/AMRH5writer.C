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

// Purpose: Create the primary AMR visualization HDF5 output file, initialize
// root grid metadata, write global field-name tables, and open companion
// binary index (.idx) and ASCII MovieTimes.dat files.
//
// Schema & Units: Assumes 2:2:2 parent-to-child refinement ratios across all
// three axes. Writes grid/particle field metadata to `/Parameters and Global
// Attributes`, writes endianness sentinel `pi` and code-unit `root_dx` to
// `<fileName>.idx`, and optionally logs `(cycle, time, redshift)` in code
// time units to `MovieTimes.dat`.
//
// Steps:
//   1. Validate 2:2:2 refinement ratios, create HDF5 file, and reset counters.
//   2. Build combined particle and baryon field-name tables and write global
//      HDF5 attributes.
//   3. Open the binary `.idx` file and write endianness sentinel and header.
//   4. Optionally create or append `MovieTimes.dat` with cycle, time, redshift.
//
// Residency & Invariants: Serial file I/O executed by the writing rank; sets
// `error = true` and returns early on invalid refinement or I/O failure.
void AMRHDF5Writer::AMRHDF5Create(const char *fileName, const int *relativeRefinement,
                                  const hid_t dataType, const staggering stag,
                                  const fieldtype field_type, const int cycle, const double time,
                                  const double redshift, const Real root_dx, const int overwrite,
                                  const int writeTimeFile, const int nFields, const int ParticlesOn,
                                  const int nParticleAttr, char **FieldNames, bool &error) {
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

  // Step 1: Validate 2:2:2 refinement ratios, create HDF5 file, and reset counters.
  int i;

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

  // Step 2: Build combined particle and baryon field-name tables and write
  // global HDF5 attributes under `/Parameters and Global Attributes`.
  hid_t groupId;

  gridId = 0;
  particlegridId = 0;

  int NumberOfParticleFields = (ParticlesOn == TRUE) ? 9 + nParticleAttr : 0;
  int NumberOfAllFields = nFields + NumberOfParticleFields;
  int iField = 0;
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

  char str[100];
  hid_t atype;
  enzo::copy_str(str, "/Parameters and Global Attributes");
  checkErr(groupId = H5Gcreate(fileId, str, 0), str);
  writeScalarAttribute(groupId, enzo::hdf5_mem_type<int>(), "staggering", &stag);
  writeScalarAttribute(groupId, enzo::hdf5_mem_type<int>(), "NumberOfFields", &nFields);
  writeScalarAttribute(groupId, enzo::hdf5_mem_type<int>(), "NumberOfParticleFields",
                       &NumberOfParticleFields);

  atype = H5Tcopy(H5T_C_S1);
  H5Tset_size(atype, H5T_VARIABLE);
  writeArrayAttribute(groupId, atype, NumberOfAllFields, "FieldNames", HDF5_FieldNames);
  H5Tclose(atype);

  //  err |= writeScalarAttribute(groupId, enzo::hdf5_mem_type<int>(), "ParticlesPresent",
  //			      &ParticlesOn);

  H5Gclose(groupId);

  H5Fflush(fileId, H5F_SCOPE_LOCAL);

  // Step 3: Open the binary `.idx` index file; `pi` records endianness and
  // `root_dx` (code length) lets readers compute cell spacing on any level.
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

  char nFields8bit = (char)NumberOfAllFields;
  char stag8bit = (char)stag;
  int field;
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

  // Step 4: Optionally create or append `MovieTimes.dat` with topgrid time.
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

// Write 2D slice textures (`<field>-dim<dim>`) for grid `gridId` into the flat
// HDF5 layout and emit the companion `.idx` record when `dim == 0`.
// Inputs: `physicalTime` (code/physical time), `delta` and `physicalOrigin`
// (`gridCenter`) in code length units, `integerOrigin` in level cell units.
// Serial HDF5/stdio I/O on the owning rank; returns 0 on success or -1 on error.
herr_t AMRHDF5Writer::WriteTextures(const int timeStep, const double physicalTime,
                                    const int levelIndex, const double *delta,

                                    const double *physicalOrigin, const double *gridCenter,
                                    const std::int64_t *integerOrigin,

                                    const int *dims, const int dim, const int nFields, char **names,
                                    void **dataPtr) {
  char gridDataName[512], fieldName[1024];
  enzo::format_to_buf(gridDataName, "/grid-{}", gridId);

  hid_t gridGrp, dataspace, dataset;
  hsize_t hdims[2] = {(hsize_t)dims[0], (hsize_t)dims[1]};
  int err = 0;
  int i;

  /* Write index entry */

  char level8bit = (char)levelIndex;
  short shortdims[3] = {(short)dims[0], (short)dims[1], (short)dims[2]};

  if (dim == 0) {
    fwrite(&gridId, sizeof(int), 1, index_file);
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

    err |= writeScalarAttribute(gridGrp, enzo::hdf5_mem_type<int>(), "level", &levelIndex);

    err |= writeScalarAttribute(gridGrp, enzo::hdf5_mem_type<int>(), "timestep", &timeStep);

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
  fwrite(&gridId, sizeof(int), 1, index_file);
  fclose(index_file);

  H5Fclose(fileId);
};

// Write a single 3D baryon field `name` for `/grid-<gridId>` in the flat HDF5
// hierarchy and append its `.idx` entry when `fieldNum == 0`.
// Inputs: `physicalTime`, `delta`, and `physicalOrigin` in code units,
// `integerOrigin` in level cell units, `dims` in cells (written in Z,Y,X HDF5 order).
// Serial HDF5/stdio I/O on the owning rank; returns 0 on success or -1 on error.
herr_t AMRHDF5Writer::WriteFlat(const int timeStep, const double physicalTime,
                                const double redshift, const int levelIndex, const double *delta,

                                const double *physicalOrigin, const std::int64_t *integerOrigin,
                                const int *bboxflags, const int *nghostzones,

                                const int *dims, const int fieldNum, const int nFields,
                                const int nParticles, const char *name, const void *dataPtr) {
  char gridDataName[512], fieldName[1024];
  enzo::format_to_buf(gridDataName, "/grid-{}", gridId);
  enzo::format_to_buf(fieldName, sizeof(fieldName), "{}/{}", gridDataName, name);

  hid_t gridGrp, dataspace, dataset;
  hsize_t hdims[3] = {(hsize_t)dims[2], (hsize_t)dims[1], (hsize_t)dims[0]};
  int err = 0;
  char level8bit = (char)levelIndex;
  short shortdims[3] = {(short)dims[0], (short)dims[1], (short)dims[2]};

  /* Write index entry */

  if (fieldNum == 0) {
    fwrite(&gridId, sizeof(int), 1, index_file);
    fwrite(&physicalTime, sizeof(double), 1, index_file);
    fwrite(&timeStep, sizeof(int), 1, index_file);
    fwrite(&redshift, sizeof(double), 1, index_file);
    fwrite(&level8bit, sizeof(char), 1, index_file);
    fwrite(integerOrigin, sizeof(std::int64_t), 3, index_file);
    fwrite(shortdims, sizeof(short), 3, index_file);
    fwrite(&nParticles, sizeof(int), 1, index_file);
  }

  if (nFields == 0)
    return 0;

  /* Write Data */

  // Create or open grid group
  if (fieldNum == 0) {
    gridGrp = H5Gcreate(fileId, gridDataName, 0);

    /* Write attributes */

    err |= writeScalarAttribute(gridGrp, enzo::hdf5_mem_type<int>(), "level", &levelIndex);

    err |= writeScalarAttribute(gridGrp, enzo::hdf5_mem_type<int>(), "timestep", &timeStep);

    err |= writeScalarAttribute(gridGrp, H5T_NATIVE_DOUBLE, "time", &physicalTime);

    err |= writeScalarAttribute(gridGrp, H5T_NATIVE_DOUBLE, "redshift", &redshift);

    err |= writeArrayAttribute(gridGrp, enzo::hdf5_mem_type<int>(), 6, "cctk_bbox", bboxflags);

    err |= writeArrayAttribute(gridGrp, enzo::hdf5_mem_type<int>(), 3, "cctk_nghostzones",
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

// Write `nPart` particles (positions in `FLOAT`/code length, velocities,
// types, `PINT` IDs, masses, and `nAttributes` attributes in `h5DataType`)
// into `/grid-<gridId>` in the open `fileId` HDF5 file.
// Opens the existing group when `nBaryonFields > 0` or creates it otherwise.
// Serial HDF5 I/O; returns 0 on success or -1 if attribute writing fails.
herr_t AMRHDF5Writer::writeParticles(const int nPart, const int nAttributes,
                                     const int nBaryonFields, const int Rank, void **pos,
                                     void **vel, void *type, void *ID, void *mass, void **attr) {
  int dim, i;
  int err = 0;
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

  err |= writeScalarAttribute(gridGrp, enzo::hdf5_mem_type<int>(), "NumberOfParticles", &nPart);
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

  // Step 2: Select native HDF5 type for `FLOAT` positions and write initial
  // extendable 1D datasets when `alreadyopenedentry == FALSE`.
  int FLOAT_Size = sizeof(FLOAT);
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
      H5Dcreate(gridGrp, "particle_type", enzo::hdf5_file_type<int>(), dataspace, H5P_DEFAULT);
  H5Dwrite(dataset, enzo::hdf5_mem_type<int>(), H5S_ALL, H5S_ALL, H5P_DEFAULT, type);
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

// Purpose: Write or append star/active particle arrays for one processor and
// AMR level into `/particlegrid-<particlegridId>` inside `fileId_particle`
// (used by `NON_DM_PARTICLES_MERGED_LEVEL`).
//
// Schema & Units: Pre-allocates extendable 1D HDF5 datasets sized to
// `NumberOfStarParticlesOnProcOnLvlEntry` on first call (`alreadyopenedentry ==
// FALSE`), writing positions (`FLOAT`, code length), velocities, types, `PINT`
// IDs, masses, and auxiliary attributes, then appends via hyperslab offsets.
//
// Steps:
//   1. Skip empty non-root grids and create or open `/particlegrid-<id>`
//      while updating `nPart_recorded_here`.
//   2. Map `FLOAT` byte width to native HDF5 type and write initial datasets.
//   3. Append subsequent particle batches using 1D HDF5 hyperslabs and flush.
//
// Residency & Invariants: Serial HDF5 I/O per processor/level; `gridId` /
// `particlegridId` must advance only after all particles on the entry finish.
herr_t AMRHDF5Writer::writeParticles2(
    const int nPart, const int nAttributes, const int nBaryonFields, const int Rank, void **pos,
    void **vel, void *type, void *ID, void *mass, void **attr, int &alreadyopenedentry,
    int &NumberOfStarParticlesOnProcOnLvlEntry,

    const int timeStep, const double physicalTime, const double redshift, const int levelIndex,
    const double *delta,

    const double *physicalOrigin, const std::int64_t *integerOrigin, const int *bboxflags,
    const int *nghostzones) {
  int dim, i, nPart_recorded_here, nPart_recorded_here_new;
  int err = 0;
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

  // Step 1: Skip empty non-root grids (root level kept for visualization)
  // and create or open `/particlegrid-<id>` with updated particle counts.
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

    err |= writeScalarAttribute(gridGrp, enzo::hdf5_mem_type<int>(), "level", &levelIndex);
    err |= writeScalarAttribute(gridGrp, enzo::hdf5_mem_type<int>(), "timestep", &timeStep);
    err |= writeScalarAttribute(gridGrp, H5T_NATIVE_DOUBLE, "time", &physicalTime);
    err |= writeScalarAttribute(gridGrp, H5T_NATIVE_DOUBLE, "redshift", &redshift);
    err |= writeArrayAttribute(gridGrp, enzo::hdf5_mem_type<int>(), 6, "cctk_bbox", bboxflags);
    err |= writeArrayAttribute(gridGrp, enzo::hdf5_mem_type<int>(), 3, "cctk_nghostzones",
                               nghostzones);
    err |= writeArrayAttribute(gridGrp, H5T_NATIVE_DOUBLE, 3, "delta", delta);
    err |= writeArrayAttribute(gridGrp, H5T_NATIVE_DOUBLE, 3, "origin", physicalOrigin);
    err |= writeArrayAttribute(gridGrp, H5T_NATIVE_LLONG, 3, "iorigin", integerOrigin);
    err |= writeScalarAttribute(gridGrp, enzo::hdf5_mem_type<PINT>(), "NumberOfStarParticles",
                                &NumberOfStarParticles);
    err |= writeScalarAttribute(gridGrp, enzo::hdf5_mem_type<int>(),
                                "NumberOfStarParticlesOnProcOnLvlEntry",
                                &NumberOfStarParticlesOnProcOnLvlEntry);
    err |= writeScalarAttribute(gridGrp, enzo::hdf5_mem_type<int>(), "nPart_recorded_here", &nPart);
  } else {
    gridGrp = H5Gopen(fileId_particle, gridDataName);

    attrname = H5Aopen_name(gridGrp, "nPart_recorded_here");
    H5Aread(attrname, enzo::hdf5_mem_type<int>(), &nPart_recorded_here);

    // increase the recorded number of star particles
    nPart_recorded_here_new = nPart_recorded_here + nPart;
    H5Awrite(attrname, enzo::hdf5_mem_type<int>(), &nPart_recorded_here_new);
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

  // Step 2: Select native HDF5 type for `FLOAT` positions and write initial
  // extendable 1D datasets when `alreadyopenedentry == FALSE`.
  int FLOAT_Size = sizeof(FLOAT);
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
        H5Dcreate(gridGrp, "particle_type", enzo::hdf5_file_type<int>(), dataspace, H5P_DEFAULT);
    H5Dwrite(dataset, enzo::hdf5_mem_type<int>(), H5S_ALL, H5S_ALL, H5P_DEFAULT, type);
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
    // Step 3: Group already exists; select file hyperslab at
    // `nPart_recorded_here` and append the next batch of `nPart` particles.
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
    H5Dwrite(dataset, enzo::hdf5_mem_type<int>(), dataspace2, dataspace, H5P_DEFAULT, type);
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

// Create a separate HDF5 file (`fileId_particle`) for merged star-particle
// output across all grids and write `/Parameters and Global Attributes`.
// Inputs: `fileName`, `ParticlesOn` flag, `nParticleAttr` extra attribute count.
// Output: sets `error = true` if file or global-group creation fails.
// Serial HDF5 I/O; resets `gridId` and `output_particle` to 0.
void AMRHDF5Writer::AMRHDF5CreateSeparateParticles(const char *fileName, const int ParticlesOn,
                                                   const int nParticleAttr, bool &error) {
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

  int i;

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

  int NumberOfParticleFields = (ParticlesOn == TRUE) ? 9 + nParticleAttr : 0;
  int iField = 0;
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
  writeScalarAttribute(groupId, enzo::hdf5_mem_type<int>(), "NumberOfParticleFields",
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

// Purpose: Write or append merged star-particle datasets for the current
// output snapshot into `/Timestep-<output_particle>` in `fileId_particle`
// (used by `NON_DM_PARTICLES_IN_MERGED_ALL`).
//
// Schema & Units: Pre-allocates 1D extendable datasets sized to
// `NumberOfStarParticlesOnProcEntry` on first call (`alreadyopenedentry ==
// FALSE`), storing `FLOAT` positions (code length), `h5DataType` velocities,
// masses, and attributes, `int` types, and `PINT` IDs; appends via hyperslab.
//
// Steps:
//   1. Skip empty batches and create or open `/Timestep-<output_particle>`
//      while updating `nPart_recorded_here`.
//   2. Determine native HDF5 type for `FLOAT` positions and write initial
//      datasets when `alreadyopenedentry == FALSE`.
//   3. Select 1D HDF5 hyperslabs at `nPart_recorded_here` to append batches.
//
// Residency & Invariants: Serial HDF5 I/O; sets `alreadyopenedentry = TRUE`
// after creating the timestep datasets and flushes locally on return.
herr_t AMRHDF5Writer::writeSeparateParticles(const int nPart, const int nAttributes, const int Rank,
                                             void **pos, void **vel, void *type, void *ID,
                                             void *mass, void **attr, double physicalTime,
                                             double redshift, int &alreadyopenedentry,
                                             int &NumberOfStarParticlesOnProcEntry) {
  int dim, i, nPart_recorded_here, nPart_recorded_here_new;
  int err = 0;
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

  // Step 1: Skip empty batches and create or open `/Timestep-<id>` metadata.
  if (nPart == 0)
    return 0;

  enzo::format_to_buf(partDataName, "/Timestep-{}", output_particle);
  //  fprintf(stdout, "AMRH5writer: nPart = %" ISYM ", alreadyopenedentry = %" ISYM ", partDataName = %s\n",
  //	  nPart, alreadyopenedentry, partDataName);
  //  fprintf(stdout, "fileId_particle = %g\n", fileId_particle);

  if (alreadyopenedentry == FALSE) {
    partGrp = H5Gcreate(fileId_particle, partDataName, 0);
    err |= writeScalarAttribute(partGrp, enzo::hdf5_mem_type<PINT>(), "NumberOfStarParticles",
                                &NumberOfStarParticles);
    err |=
        writeScalarAttribute(partGrp, enzo::hdf5_mem_type<int>(),
                             "NumberOfStarParticlesOnProcEntry", &NumberOfStarParticlesOnProcEntry);
    err |= writeScalarAttribute(partGrp, enzo::hdf5_mem_type<int>(), "nPart_recorded_here", &nPart);
    err |= writeScalarAttribute(partGrp, H5T_NATIVE_DOUBLE, "time", &physicalTime);
    err |= writeScalarAttribute(partGrp, H5T_NATIVE_DOUBLE, "redshift", &redshift);
  } else {
    partGrp = H5Gopen(fileId_particle, partDataName);

    attrname = H5Aopen_name(partGrp, "nPart_recorded_here");
    H5Aread(attrname, enzo::hdf5_mem_type<int>(), &nPart_recorded_here);

    // increase the recorded number of star particles
    nPart_recorded_here_new = nPart_recorded_here + nPart;
    H5Awrite(attrname, enzo::hdf5_mem_type<int>(), &nPart_recorded_here_new);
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

  // Step 2: Select native HDF5 type for `FLOAT` positions and create initial
  // extendable 1D datasets sized to `NumberOfStarParticlesOnProcEntry`.
  int FLOAT_Size = sizeof(FLOAT);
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
        H5Dcreate(partGrp, "particle_type", enzo::hdf5_file_type<int>(), dataspace, H5P_DEFAULT);
    H5Dwrite(dataset, enzo::hdf5_mem_type<int>(), H5S_ALL, H5S_ALL, H5P_DEFAULT, type);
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
    // Step 3: Append new particles at `nPart_recorded_here` using hyperslabs.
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
    H5Dwrite(dataset, enzo::hdf5_mem_type<int>(), dataspace2, dataspace, H5P_DEFAULT, type);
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
