/***********************************************************************
/
/  GRID CLASS (WRITE OUT GRID HIERARCHY INFORMATION IN HDF5)
/
/  written by: Michael Kuhlen
/  date:       October, 2010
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
#include "global_data.h"
#include "HPRefinementParameters.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"

void my_exit(int status);

// from HDF5 1.8.7+  (H5_VERSION_GE, H5_VERSION_LE)
/* macros for comparing the version */
#define HDF5_VERSION_GE(Maj, Min, Rel)                                               \
  (((H5_VERS_MAJOR == Maj) && (H5_VERS_MINOR == Min) && (H5_VERS_RELEASE >= Rel)) || \
   ((H5_VERS_MAJOR == Maj) && (H5_VERS_MINOR > Min)) || (H5_VERS_MAJOR > Maj))

#define HDF5_VERSION_LE(Maj, Min, Rel)                                               \
  (((H5_VERS_MAJOR == Maj) && (H5_VERS_MINOR == Min) && (H5_VERS_RELEASE <= Rel)) || \
   ((H5_VERS_MAJOR == Maj) && (H5_VERS_MINOR < Min)) || (H5_VERS_MAJOR < Maj))

// set this if you want to soft links to the daughter and parent
// grids, and external links to the data file
#define WITH_HDF5_LINKS

//#define IO_LOG

int HDF5_WriteAttribute(hid_t group_id, const char *AttributeName, std::int32_t Attribute,
                        FILE *log_fptr);
int HDF5_WriteAttribute(hid_t group_id, const char *AttributeName, std::int64_t Attribute,
                        FILE *log_fptr);
int HDF5_WriteAttribute(hid_t group_id, const char *AttributeName, float Attribute, FILE *log_fptr);
int HDF5_WriteAttribute(hid_t group_id, const char *AttributeName, double Attribute,
                        FILE *log_fptr);
int HDF5_WriteAttribute(hid_t group_id, const char *AttributeName, long double Attribute,
                        FILE *log_fptr);
int HDF5_WriteAttribute(hid_t group_id, const char *AttributeName, int *Attribute,
                        int NumberOfElements, FILE *log_fptr);
int HDF5_WriteAttribute(hid_t group_id, const char *AttributeName, char *Attribute, FILE *log_fptr);

int HDF5_WriteDataset(hid_t group_id, const char *DatasetName, int Dataset, FILE *log_fptr);
int HDF5_WriteDataset(hid_t group_id, const char *DatasetName, int *Dataset, int NumberOfElements,
                      FILE *log_fptr);
int HDF5_WriteDataset(hid_t group_id, const char *DatasetName, FLOAT *Dataset, int NumberOfElements,
                      FILE *log_fptr);

/*
 * Purpose:
 *   Serializes AMR grid metadata, geometry datasets, external data-file links, and
 *   parent/daughter hierarchy soft links for one grid into an HDF5 level group.
 *
 * File Layout & Precision Notes:
 *   Creates Group Grid{:08d} inside level_group_id and writes GridGlobalPosition as integer
 *   level indices (GridLeftEdge - DomainLeftEdge) / CellWidth so long double positions can
 *   be reconstructed cleanly even where HDF5 lacks native long double support. Writes
 *   hp-adaptivity metrics (LocalReconstructionOrder, Active/EffectiveGhostZones,
 *   SmoothnessMetric, TruncationErrorMetric) whenever non-default values are present.
 *
 * Algorithm Steps:
 *   Step 1: Create the Grid{:08d} HDF5 group under level_group_id.
 *   Step 2: Write grid scalar/array attributes, optional HP metrics, and link metadata.
 *   Step 3: Write grid geometry datasets, GridGlobalPosition, and NumberOfParticles.
 *   Step 4: Create an external link GridData to <base_name>.cpuXXXX (HDF5 >= 1.8).
 *   Step 5: Create soft links for DaughterGrids and ParentGrids, then close the HDF5 group.
 *
 * Residency & Invariants:
 *   Called during hierarchy output on the writing rank; optional WITH_HDF5_LINKS controls
 *   creation of HDF5 external/soft links.
 */
int grid::WriteHierarchyInformationHDF5(char *base_name, hid_t level_group_id, int level,
                                        int ParentGridIDs[], int NumberOfDaughterGrids,
                                        int DaughterGridIDs[], int NextGridThisLevelID,
                                        int NextGridNextLevelID, FILE *log_fptr) {
  char GroupName[MAX_LINE_LENGTH];
  char BaryonFileName[MAX_LINE_LENGTH], *ParticleFileName = BaryonFileName;
  char LinkName[MAX_LINE_LENGTH], TargetName[MAX_LINE_LENGTH];

  int GridGlobalPosition[MAX_DIMENSION];

  hid_t group_id, subgroup_id;

  herr_t h5_status;

  int io_log = 0;
#ifdef IO_LOG
  io_log = 1;
#endif

  enzo::format_to_buf(BaryonFileName, "{}.cpu{:04d}", base_name, ProcessorNumber);

  // Step 1: Create HDF5 group for this grid under level_group_id.

  enzo::format_to_buf(GroupName, "Grid{:08d}", ID);

  if (io_log)
    enzo::print(log_fptr, "Calling H5Gcreate with Name {}\n", GroupName);
  group_id = H5Gcreate(level_group_id, GroupName, 0);
  if (io_log)
    enzo::print(log_fptr, "H5Gcreate: group_id = {}\n", group_id);

  // Step 2: Write grid attributes, optional HP metrics, and neighbor grid IDs.

  // Task
  HDF5_WriteAttribute(group_id, "Task", ProcessorNumber, log_fptr);

  // GridRank
  HDF5_WriteAttribute(group_id, "GridRank", GridRank, log_fptr);

  // Time
  HDF5_WriteAttribute(group_id, "Time", Time, log_fptr);

  // OldTime
  HDF5_WriteAttribute(group_id, "OldTime", OldTime, log_fptr);

  // SubgridsAreStatic
  HDF5_WriteAttribute(group_id, "SubgridsAreStatic", SubgridsAreStatic, log_fptr);

  // NumberOfBaryonFields
  HDF5_WriteAttribute(group_id, "NumberOfBaryonFields", NumberOfBaryonFields, log_fptr);

  if (NumberOfBaryonFields > 0) {
    // FieldType
    HDF5_WriteAttribute(group_id, "FieldType", FieldType, NumberOfBaryonFields, log_fptr);

    // BaryonFileName
    HDF5_WriteAttribute(group_id, "BaryonFileName", BaryonFileName, log_fptr);

    // CourantSafetyNumber
    HDF5_WriteAttribute(group_id, "CourantSafetyNumber", CourantSafetyNumber, log_fptr);

    // PPMFlatteningParameter
    HDF5_WriteAttribute(group_id, "PPMFlatteningParameter", PPMFlatteningParameter, log_fptr);

    // PPMDiffusionParameter
    HDF5_WriteAttribute(group_id, "PPMDiffusionParameter", PPMDiffusionParameter, log_fptr);

    // PPMSteepeningParameter
    HDF5_WriteAttribute(group_id, "PPMSteepeningParameter", PPMSteepeningParameter, log_fptr);

    if (enzo::hp::HasNonDefaultHPParams(HPParams) || LocalReconstructionOrder >= 0 ||
        ActiveGhostZones != NumberOfGhostZones || EffectiveGhostZones != NumberOfGhostZones ||
        SmoothnessMetric > Real(0.0) || MaxSmoothnessMetric > Real(0.0) ||
        TruncationErrorMetric > Real(0.0)) {
      HDF5_WriteAttribute(group_id, "LocalReconstructionOrder", LocalReconstructionOrder, log_fptr);
      HDF5_WriteAttribute(group_id, "ActiveGhostZones", ActiveGhostZones, log_fptr);
      HDF5_WriteAttribute(group_id, "EffectiveGhostZones", EffectiveGhostZones, log_fptr);
      HDF5_WriteAttribute(group_id, "SmoothnessMetric", SmoothnessMetric, log_fptr);
      HDF5_WriteAttribute(group_id, "MaxSmoothnessMetric", MaxSmoothnessMetric, log_fptr);
      HDF5_WriteAttribute(group_id, "TruncationErrorMetric", TruncationErrorMetric, log_fptr);
    }
  }

  if (NumberOfParticles > 0) {
    // ParticleFileName
    HDF5_WriteAttribute(group_id, "ParticleFileName", ParticleFileName, log_fptr);
  }

  if (SelfGravity) {
    // GravityBoundaryType
    HDF5_WriteAttribute(group_id, "GravityBoundaryType", GravityBoundaryType, log_fptr);
  }

  // NumberOfDaughterGrids
  HDF5_WriteAttribute(group_id, "NumberOfDaughterGrids", NumberOfDaughterGrids, log_fptr);

  // NextGridThisLevelID
  HDF5_WriteAttribute(group_id, "NextGridThisLevelID", NextGridThisLevelID, log_fptr);

  // NextGridNextLevelID
  HDF5_WriteAttribute(group_id, "NextGridNextLevelID", NextGridNextLevelID, log_fptr);

  // Step 3: Write grid geometry datasets, GridGlobalPosition, and NumberOfParticles.

  // GridDimension
  HDF5_WriteDataset(group_id, "GridDimension", GridDimension, GridRank, log_fptr);

  // GridStartIndex
  HDF5_WriteDataset(group_id, "GridStartIndex", GridStartIndex, GridRank, log_fptr);

  // GridEndIndex
  HDF5_WriteDataset(group_id, "GridEndIndex", GridEndIndex, GridRank, log_fptr);

  // GridLeftEdge
  HDF5_WriteDataset(group_id, "GridLeftEdge", GridLeftEdge, GridRank, log_fptr);

  // GridRightEdge
  HDF5_WriteDataset(group_id, "GridRightEdge", GridRightEdge, GridRank, log_fptr);

  // GridGlobalPosition

  // This is LeftGridEdge[] expressed in integer indices of this
  // level, i.e. running from 0 to RootGridDimension[] *
  // RefinementFactors[]**level - 1. This may be useful for
  // re-calculating positions in long double precision (which is not
  // universally supported by HDF5) at runtime.

  for (int i = 0; i < GridRank; i++)
    GridGlobalPosition[i] = (int)((GridLeftEdge[i] - DomainLeftEdge[i]) / CellWidth[i][0]);

  HDF5_WriteDataset(group_id, "GridGlobalPosition", GridGlobalPosition, GridRank, log_fptr);

  // NumberOfParticles
  HDF5_WriteDataset(group_id, "NumberOfParticles", NumberOfParticles, log_fptr);

  // Step 4: Create external link to grid data in .cpuXXXX file (HDF5 1.8+).

#ifdef WITH_HDF5_LINKS

#if HDF5_VERSION_GE(1, 8, 0)
  enzo::format_to_buf(TargetName, "Grid{:08d}", ID);
  enzo::format_to_buf(LinkName, "GridData");
  if (io_log)
    enzo::print(log_fptr, "H5Lcreate_external: {}:{} -> {}\n", BaryonFileName, TargetName,
                LinkName);
  h5_status =
      H5Lcreate_external(BaryonFileName, TargetName, group_id, LinkName, H5P_DEFAULT, H5P_DEFAULT);

  if (io_log)
    enzo::print(log_fptr, "H5Lcreate_external: status = {}\n", h5_status);
#endif  // HDF5_VERSION_GE(1,8,0)

#endif

  // Step 5: Create soft links to daughter grids (and parent grids below), then close.
  if (NumberOfDaughterGrids > 0) {
    // create DaughterGrids subgroup
    enzo::format_to_buf(GroupName, "DaughterGrids");
    if (io_log)
      enzo::print(log_fptr, "Calling H5Gcreate with Name {}\n", GroupName);
    subgroup_id = H5Gcreate(group_id, GroupName, 0);
    if (io_log)
      enzo::print(log_fptr, "H5Gcreate: subgroup_id = {}\n", subgroup_id);

    // write daughter grid id array
    HDF5_WriteAttribute(subgroup_id, "DaughterGridIDs", DaughterGridIDs, NumberOfDaughterGrids,
                        log_fptr);

#ifdef WITH_HDF5_LINKS
    // create soft links to daughter grids
    for (int i = 0; i < NumberOfDaughterGrids; i++) {
      enzo::format_to_buf(LinkName, "DaughterGrid{:04d}", i);
      enzo::format_to_buf(TargetName, "/Level{}/Grid{:08d}", level + 1, DaughterGridIDs[i]);

#if HDF5_VERSION_GE(1, 8, 0)
      if (io_log)
        enzo::print(log_fptr, "H5Lcreate_soft: {} -> {}\n", TargetName, LinkName);
      h5_status = H5Lcreate_soft(TargetName, subgroup_id, LinkName, H5P_DEFAULT, H5P_DEFAULT);
      if (io_log)
        enzo::print(log_fptr, "H5Lcreate_soft: status = {}\n", h5_status);
#else
      if (io_log)
        enzo::print(log_fptr, "H5Glink: {} -> {}\n", TargetName, LinkName);
      h5_status = H5Glink(subgroup_id, H5G_LINK_SOFT, TargetName, LinkName);
      if (io_log)
        enzo::print(log_fptr, "H5Glink: status = {}\n", h5_status);
#endif  // HDF5_VERSION_GE(1,8,0)
    }
#endif

    h5_status = H5Gclose(subgroup_id);
    if (io_log)
      enzo::print(log_fptr, "H5Gclose: status = {}\n", h5_status);
  }

#ifdef WITH_HDF5_LINKS
  // ***** Links to parent grids *****
  if (level > 0) {
    // create ParentGrids subgroup
    enzo::format_to_buf(GroupName, "ParentGrids");
    if (io_log)
      enzo::print(log_fptr, "Calling H5Gcreate with Name {}\n", GroupName);
    subgroup_id = H5Gcreate(group_id, GroupName, 0);
    if (io_log)
      enzo::print(log_fptr, "H5Gcreate: subgroup_id = {}\n", subgroup_id);

    for (int i = 0; i < level; i++) {
      enzo::format_to_buf(LinkName, "ParentGrid_Level{}", i);
      enzo::format_to_buf(TargetName, "/Level{}/Grid{:08d}", i, ParentGridIDs[level - 1 - i]);

#if HDF5_VERSION_GE(1, 8, 0)

      if (io_log)
        enzo::print(log_fptr, "H5Lcreate_soft: {} -> {}\n", TargetName, LinkName);
      h5_status = H5Lcreate_soft(TargetName, subgroup_id, LinkName, H5P_DEFAULT, H5P_DEFAULT);
      if (io_log)
        enzo::print(log_fptr, "H5Lcreate_soft: status = {}\n", h5_status);
#else
      if (io_log)
        enzo::print(log_fptr, "H5Glink: {} -> {}\n", TargetName, LinkName);
      h5_status = H5Glink(subgroup_id, H5G_LINK_SOFT, TargetName, LinkName);
      if (io_log)
        enzo::print(log_fptr, "H5Glink: status = {}\n", h5_status);
#endif  // HDF5_VERSION_GE(1,8,0)
    }

    h5_status = H5Gclose(subgroup_id);
    if (io_log)
      enzo::print(log_fptr, "H5Gclose: status = {}\n", h5_status);
  }
#endif

  // ***** Close this grid *****
  h5_status = H5Gclose(group_id);
  if (io_log)
    enzo::print(log_fptr, "H5Gclose: status = {}\n", h5_status);

  return SUCCESS;
}

// HDF5 utility routines (to write attributes and datasets)

// int
int HDF5_WriteAttribute(hid_t group_id, const char *AttributeName, std::int32_t Attribute,
                        FILE *log_fptr) {
  hid_t dspace_id, attr_id;

  herr_t h5_status;

  int io_log = 0;
#ifdef IO_LOG
  io_log = 1;
#endif

  dspace_id = H5Screate(H5S_SCALAR);
  if (io_log)
    enzo::print(log_fptr, "H5Screate: dspace_id = {}\n", dspace_id);

  attr_id = H5Acreate(group_id, AttributeName, enzo::hdf5_file_type<int>(), dspace_id, H5P_DEFAULT);
  if (io_log)
    enzo::print(log_fptr, "H5Acreate: attr_id = {}\n", attr_id);

  h5_status = H5Awrite(attr_id, enzo::hdf5_mem_type<int>(), &Attribute);
  if (io_log)
    enzo::print(log_fptr, "H5Awrite: status = {}\n", h5_status);

  h5_status = H5Aclose(attr_id);
  if (io_log)
    enzo::print(log_fptr, "H5Aclose: status = {}\n", h5_status);

  h5_status = H5Sclose(dspace_id);
  if (io_log)
    enzo::print(log_fptr, "H5Sclose: status = {}\n", h5_status);

  return SUCCESS;
}

/*
 * Creates and writes a scalar 64-bit integer HDF5 attribute AttributeName on group_id,
 * optionally logging HDF5 handles and status codes to log_fptr.
 */
int HDF5_WriteAttribute(hid_t group_id, const char *AttributeName, std::int64_t Attribute,
                        FILE *log_fptr) {
  hid_t dspace_id, attr_id;

  herr_t h5_status;

  int io_log = 0;
#ifdef IO_LOG
  io_log = 1;
#endif

  dspace_id = H5Screate(H5S_SCALAR);
  if (io_log)
    enzo::print(log_fptr, "H5Screate: dspace_id = {}\n", dspace_id);

  attr_id = H5Acreate(group_id, AttributeName, enzo::hdf5_file_type<std::int64_t>(), dspace_id,
                      H5P_DEFAULT);
  if (io_log)
    enzo::print(log_fptr, "H5Acreate: attr_id = {}\n", attr_id);

  h5_status = H5Awrite(attr_id, enzo::hdf5_mem_type<std::int64_t>(), &Attribute);
  if (io_log)
    enzo::print(log_fptr, "H5Awrite: status = {}\n", h5_status);

  h5_status = H5Aclose(attr_id);
  if (io_log)
    enzo::print(log_fptr, "H5Aclose: status = {}\n", h5_status);

  h5_status = H5Sclose(dspace_id);
  if (io_log)
    enzo::print(log_fptr, "H5Sclose: status = {}\n", h5_status);

  return SUCCESS;
}

// 32-bit float (Eflt32)
int HDF5_WriteAttribute(hid_t group_id, const char *AttributeName, float Attribute,
                        FILE *log_fptr) {
  hid_t dspace_id, attr_id;

  herr_t h5_status;

  int io_log = 0;
#ifdef IO_LOG
  io_log = 1;
#endif

  dspace_id = H5Screate(H5S_SCALAR);
  if (io_log)
    enzo::print(log_fptr, "H5Screate: dspace_id = {}\n", dspace_id);

  attr_id =
      H5Acreate(group_id, AttributeName, enzo::hdf5_mem_type<float>(), dspace_id, H5P_DEFAULT);
  if (io_log)
    enzo::print(log_fptr, "H5Acreate: attr_id = {}\n", attr_id);

  h5_status = H5Awrite(attr_id, enzo::hdf5_mem_type<float>(), &Attribute);
  if (io_log)
    enzo::print(log_fptr, "H5Awrite: status = {}\n", h5_status);

  h5_status = H5Aclose(attr_id);
  if (io_log)
    enzo::print(log_fptr, "H5Aclose: status = {}\n", h5_status);

  h5_status = H5Sclose(dspace_id);
  if (io_log)
    enzo::print(log_fptr, "H5Sclose: status = {}\n", h5_status);

  return SUCCESS;
}

// 64-bit float (Eflt64)
int HDF5_WriteAttribute(hid_t group_id, const char *AttributeName, double Attribute,
                        FILE *log_fptr) {
  hid_t dspace_id, attr_id;

  herr_t h5_status;

  int io_log = 0;
#ifdef IO_LOG
  io_log = 1;
#endif

  dspace_id = H5Screate(H5S_SCALAR);
  if (io_log)
    enzo::print(log_fptr, "H5Screate: dspace_id = {}\n", dspace_id);

  attr_id =
      H5Acreate(group_id, AttributeName, enzo::hdf5_mem_type<double>(), dspace_id, H5P_DEFAULT);
  if (io_log)
    enzo::print(log_fptr, "H5Acreate: attr_id = {}\n", attr_id);

  h5_status = H5Awrite(attr_id, enzo::hdf5_mem_type<double>(), &Attribute);
  if (io_log)
    enzo::print(log_fptr, "H5Awrite: status = {}\n", h5_status);

  h5_status = H5Aclose(attr_id);
  if (io_log)
    enzo::print(log_fptr, "H5Aclose: status = {}\n", h5_status);

  h5_status = H5Sclose(dspace_id);
  if (io_log)
    enzo::print(log_fptr, "H5Sclose: status = {}\n", h5_status);

  return SUCCESS;
}

// 128-bit float (Eflt128)
int HDF5_WriteAttribute(hid_t group_id, const char *AttributeName, long double Attribute,
                        FILE *log_fptr) {
  hid_t dspace_id, attr_id;

  herr_t h5_status;

  int io_log = 0;
#ifdef IO_LOG
  io_log = 1;
#endif

  dspace_id = H5Screate(H5S_SCALAR);
  if (io_log)
    enzo::print(log_fptr, "H5Screate: dspace_id = {}\n", dspace_id);

  attr_id = H5Acreate(group_id, AttributeName, enzo::hdf5_mem_type<long double>(), dspace_id,
                      H5P_DEFAULT);
  if (io_log)
    enzo::print(log_fptr, "H5Acreate: attr_id = {}\n", attr_id);

  h5_status = H5Awrite(attr_id, enzo::hdf5_mem_type<long double>(), &Attribute);
  if (io_log)
    enzo::print(log_fptr, "H5Awrite: status = {}\n", h5_status);

  h5_status = H5Aclose(attr_id);
  if (io_log)
    enzo::print(log_fptr, "H5Aclose: status = {}\n", h5_status);

  h5_status = H5Sclose(dspace_id);
  if (io_log)
    enzo::print(log_fptr, "H5Sclose: status = {}\n", h5_status);

  return SUCCESS;
}

// int vector
int HDF5_WriteAttribute(hid_t group_id, const char *AttributeName, int *Attribute,
                        int NumberOfElements, FILE *log_fptr) {
  hid_t dspace_id, attr_id;

  hsize_t OutDims[MAX_DIMENSION];

  herr_t h5_status;

  int io_log = 0;
#ifdef IO_LOG
  io_log = 1;
#endif

  OutDims[0] = NumberOfElements;
  dspace_id = H5Screate_simple(1, OutDims, NULL);
  if (io_log)
    enzo::print(log_fptr, "H5Screate_simple: dspace_id = {}\n", dspace_id);

  attr_id = H5Acreate(group_id, AttributeName, enzo::hdf5_file_type<int>(), dspace_id, H5P_DEFAULT);
  if (io_log)
    enzo::print(log_fptr, "H5Acreate: attr_id = {}\n", attr_id);

  h5_status = H5Awrite(attr_id, enzo::hdf5_mem_type<int>(), Attribute);
  if (io_log)
    enzo::print(log_fptr, "H5Awrite: status = {}\n", h5_status);

  h5_status = H5Aclose(attr_id);
  if (io_log)
    enzo::print(log_fptr, "H5Aclose: status = {}\n", h5_status);

  h5_status = H5Sclose(dspace_id);
  if (io_log)
    enzo::print(log_fptr, "H5Sclose: status = {}\n", h5_status);

  return SUCCESS;
}

// string (char vector)
int HDF5_WriteAttribute(hid_t group_id, const char *AttributeName, char *Attribute,
                        FILE *log_fptr) {
  hid_t dspace_id, attr_id, string_type_id;

  hsize_t string_size;

  herr_t h5_status;

  int io_log = 0;
#ifdef IO_LOG
  io_log = 1;
#endif

  dspace_id = H5Screate(H5S_SCALAR);
  if (io_log)
    enzo::print(log_fptr, "H5Screate: dspace_id = {}\n", dspace_id);

  string_type_id = H5Tcopy(H5T_C_S1);
  string_size = (hsize_t)strlen(Attribute);
  h5_status = H5Tset_size(string_type_id, string_size);

  attr_id = H5Acreate(group_id, AttributeName, string_type_id, dspace_id, H5P_DEFAULT);
  if (io_log)
    enzo::print(log_fptr, "H5Acreate: attr_id = {}\n", attr_id);

  h5_status = H5Awrite(attr_id, string_type_id, Attribute);
  if (io_log)
    enzo::print(log_fptr, "H5Awrite: status = {}\n", h5_status);

  h5_status = H5Aclose(attr_id);
  if (io_log)
    enzo::print(log_fptr, "H5Aclose: status = {}\n", h5_status);

  h5_status = H5Sclose(dspace_id);
  if (io_log)
    enzo::print(log_fptr, "H5Sclose: status = {}\n", h5_status);

  h5_status = H5Tclose(string_type_id);
  if (io_log)
    enzo::print(log_fptr, "H5Tclose: status = {}\n", h5_status);

  return SUCCESS;
}

/*
 * Creates and writes a scalar integer HDF5 dataset DatasetName in group_id using
 * enzo::hdf5_file_type<int>() / hdf5_mem_type<int>(), optionally logging to log_fptr.
 */
int HDF5_WriteDataset(hid_t group_id, const char *DatasetName, int Dataset, FILE *log_fptr) {
  hid_t dspace_id, dset_id;

  herr_t h5_status;

  int io_log = 0;
#ifdef IO_LOG
  io_log = 1;
#endif

  dspace_id = H5Screate(H5S_SCALAR);
  if (io_log)
    enzo::print(log_fptr, "H5Screate: dspace_id = {}\n", dspace_id);

  dset_id = H5Dcreate(group_id, DatasetName, enzo::hdf5_file_type<int>(), dspace_id, H5P_DEFAULT);
  if (io_log)
    enzo::print(log_fptr, "H5Dcreate: dset_id = {}\n", dset_id);

  h5_status = H5Dwrite(dset_id, enzo::hdf5_mem_type<int>(), H5S_ALL, H5S_ALL, H5P_DEFAULT,
                       (void *)(&Dataset));
  if (io_log)
    enzo::print(log_fptr, "H5Dwrite: status = {}\n", h5_status);

  h5_status = H5Dclose(dset_id);
  if (io_log)
    enzo::print(log_fptr, "H5Dclose: status = {}\n", h5_status);

  h5_status = H5Sclose(dspace_id);
  if (io_log)
    enzo::print(log_fptr, "H5Sclose: status = {}\n", h5_status);

  return SUCCESS;
}

// int vector
int HDF5_WriteDataset(hid_t group_id, const char *DatasetName, int *Dataset, int NumberOfElements,
                      FILE *log_fptr) {
  hid_t dspace_id, dset_id;

  hsize_t OutDims[MAX_DIMENSION];

  herr_t h5_status;

  int io_log = 0;
#ifdef IO_LOG
  io_log = 1;
#endif

  OutDims[0] = NumberOfElements;
  dspace_id = H5Screate_simple(1, OutDims, NULL);
  if (io_log)
    enzo::print(log_fptr, "H5Screate_simple: dspace_id = {}\n", dspace_id);

  dset_id = H5Dcreate(group_id, DatasetName, enzo::hdf5_file_type<int>(), dspace_id, H5P_DEFAULT);
  if (io_log)
    enzo::print(log_fptr, "H5Dcreate: dset_id = {}\n", dset_id);

  h5_status =
      H5Dwrite(dset_id, enzo::hdf5_mem_type<int>(), H5S_ALL, H5S_ALL, H5P_DEFAULT, (void *)Dataset);
  if (io_log)
    enzo::print(log_fptr, "H5Dwrite: status = {}\n", h5_status);

  h5_status = H5Dclose(dset_id);
  if (io_log)
    enzo::print(log_fptr, "H5Dclose: status = {}\n", h5_status);

  h5_status = H5Sclose(dspace_id);
  if (io_log)
    enzo::print(log_fptr, "H5Sclose: status = {}\n", h5_status);

  return SUCCESS;
}

// FLOAT vector
int HDF5_WriteDataset(hid_t group_id, const char *DatasetName, FLOAT *Dataset, int NumberOfElements,
                      FILE *log_fptr) {
  hid_t dspace_id, dset_id;

  hsize_t OutDims[MAX_DIMENSION];

  herr_t h5_status;

  int io_log = 0;
#ifdef IO_LOG
  io_log = 1;
#endif

  OutDims[0] = NumberOfElements;
  dspace_id = H5Screate_simple(1, OutDims, NULL);
  if (io_log)
    enzo::print(log_fptr, "H5Screate_simple: dspace_id = {}\n", dspace_id);

  dset_id = H5Dcreate(group_id, DatasetName, enzo::hdf5_mem_type<Coord>(), dspace_id, H5P_DEFAULT);
  if (io_log)
    enzo::print(log_fptr, "H5Dcreate: dset_id = {}\n", dset_id);

  h5_status = H5Dwrite(dset_id, enzo::hdf5_mem_type<Coord>(), H5S_ALL, H5S_ALL, H5P_DEFAULT,
                       (void *)Dataset);
  if (io_log)
    enzo::print(log_fptr, "H5Dwrite: status = {}\n", h5_status);

  h5_status = H5Dclose(dset_id);
  if (io_log)
    enzo::print(log_fptr, "H5Dclose: status = {}\n", h5_status);

  h5_status = H5Sclose(dspace_id);
  if (io_log)
    enzo::print(log_fptr, "H5Sclose: status = {}\n", h5_status);

  return SUCCESS;
}
