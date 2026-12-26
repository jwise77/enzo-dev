/***********************************************************************
/
/  INITIALIZE STREAMING DATA FILES
/
/  written by: John Wise
/  date:       July, 2008
/  modified1:
/
/  PURPOSE:  Open and initialize streaming data files.
/
/  RETURNS: ENZO_SUCCESS or FAIL
/
************************************************************************/
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "Hierarchy.h"
#include "TopGridData.h"
#include "CosmologyParameters.h"
#include "fortran.def"
#include "AMRH5writer.h"

/* Initialize streaming movie output when MovieSkipTimestep is defined: write
   movieHeader.dat and, if Movie3DVolumes > 0, create per-rank Amira AMRHDF5
   grid files (and optional separate non-DM particle files) with code-unit
   metadata and MetaData.Time in code units (returns SUCCESS or FAIL). */
int InitializeMovieFile(TopGridData &MetaData, HierarchyEntry &TopGrid) {
  if (MovieSkipTimestep == INT_UNDEFINED)
    return SUCCESS;

  /* If streaming movie output, write header file. */

  FILE *header;
  char *headerName = (char *)"movieHeader.dat";
  int sizeOfFLOAT = sizeof(FLOAT);
  int sizeOfRecord = (7 + MAX_MOVIE_FIELDS) * sizeof(int) + sizeof(Real) + 6 * sizeof(FLOAT);
  char *movieVersion = (char *)"1.3";
  int nMovieFields = 0, dim;
  while (MovieDataField[nMovieFields] != INT_UNDEFINED && nMovieFields < MAX_MOVIE_FIELDS)
    nMovieFields++;

  if ((header = fopen(headerName, "w")) == NULL) {
    enzo::print(stderr, "Error in opening movie header.\n");
    return FAIL;
  }
  enzo::print(header, "MovieVersion = {}\n", movieVersion);
  enzo::print(header, "RootReso = {}\n", MetaData.TopGridDims[0]);
  enzo::print(header, "FLOATSize = {}\n", sizeOfFLOAT);
  enzo::print(header, "RecordSize = {}\n", sizeOfRecord);
  enzo::print(header, "NumFields = {}\n", nMovieFields);
  enzo::print(header, "NumCPUs = {}\n", NumberOfProcessors);
  enzo::print(header, "FileStem = {}\n", NewMovieName);
  fclose(header);

  /* Open Amira Data file, if requested */

  char *AmiraFileName = new char[80];
  int *RefineByArray = new int[3];
  bool error = FALSE;
  hid_t DataType = enzo::hdf5_mem_type<Real>();
  char fileID[16], pid[16];
  Real root_dx = 1.0 / MetaData.TopGridDims[0];

  staggering stag = CELL_CENTERED;
  fieldtype field_type = SCALAR;
  for (dim = 0; dim < MAX_DIMENSION; dim++)
    RefineByArray[dim] = RefineBy;

  enzo::format_to_buf(pid, "_P{:03d}", MyProcessorNumber);
  enzo::format_to_buf(fileID, "{:04d}", NewMovieDumpNumber);

  enzo::copy_str(AmiraFileName, 80, NewMovieName);
  enzo::append_str(AmiraFileName, 80, fileID);
  enzo::append_str(AmiraFileName, 80, pid);
  enzo::append_str(AmiraFileName, 80, ".hdf5");

  /* Collect movie baryon field labels (translating TEMPERATURE_FIELD index). */
  int field;
  int nFields = 0;
  while (MovieDataField[nFields] != INT_UNDEFINED)
    nFields++;

  TopGrid.GridData->ReturnNumberOfBaryonFields();

  char **FieldNames = new char *[nFields];
  for (field = 0; field < nFields; field++) {
    FieldNames[field] = new char[64];

    if (MovieDataField[field] != TEMPERATURE_FIELD)
      enzo::copy_str(FieldNames[field], 64, DataLabel[MovieDataField[field]]);
    else
      enzo::copy_str(FieldNames[field], 64, "Temperature");
  }

  /* Create per-rank Amira HDF5 volume and optional merged particle datasets. */
  if (Movie3DVolumes > 0) {
    MetaData.AmiraGrid.AMRHDF5Create(AmiraFileName, RefineByArray, DataType, stag, field_type,
                                     MetaData.CycleNumber, MetaData.Time, InitialRedshift, root_dx,
                                     1, (MyProcessorNumber == ROOT_PROCESSOR), nFields,
                                     (NewMovieParticleOn > 0 && NewMovieParticleOn < 3),
                                     NumberOfParticleAttributes, FieldNames, error);
    if (error) {
      enzo::print(stderr, "Error in AMRHDF5Writer.\n");
      return FAIL;
    }

    if (NewMovieParticleOn == NON_DM_PARTICLES_MERGED_LEVEL ||
        NewMovieParticleOn == NON_DM_PARTICLES_MERGED_ALL) {
      char *AmiraParticleFileName = new char[80];
      enzo::copy_str(AmiraParticleFileName, 80, NewMovieName);
      enzo::append_str(AmiraParticleFileName, 80, "Particle");
      enzo::append_str(AmiraParticleFileName, 80, fileID);
      enzo::append_str(AmiraParticleFileName, 80, pid);
      enzo::append_str(AmiraParticleFileName, 80, ".hdf5");

      MetaData.AmiraGrid.AMRHDF5CreateSeparateParticles(
          AmiraParticleFileName, (NewMovieParticleOn > 0), NumberOfParticleAttributes, error);
      if (error) {
        enzo::print(stderr, "Error in AMRHDF5Writer.\n");
        return FAIL;
      }
      delete[] AmiraParticleFileName;
    }
  }

  delete[] AmiraFileName;
  delete[] RefineByArray;
  for (field = 0; field < nFields; field++)
    delete[] FieldNames[field];
  delete[] FieldNames;

  return SUCCESS;
}
