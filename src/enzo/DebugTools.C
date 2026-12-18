#include <string.h>
#include <stdio.h>
#include <math.h>
#include <assert.h>
#include "hdf5.h"
#include <sys/time.h>
#include <stdlib.h>

#include "ErrorExceptions.h"
#include "CommunicationUtilities.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"

#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "TopGridData.h"
#include "Hierarchy.h"

void RecursivelySetParticleCount(HierarchyEntry *GridPoint, PINT *Count);

Eint TracerParticlesAddToRestart_DoIt(char *filename, HierarchyEntry *TopGrid,
                                      TopGridData *MetaData) {
  if (TracerParticlesAddToRestart == FALSE)
    return SUCCESS;

  //Adds evenly spaced tracer particles to an existing run (most likely
  //to a restart from a previous enzo version or otherwise generated dataset.)
  //Requires the following flags to be set:
  //TracerParticlesAddToRestart = 1 (this is not written out, only a trigger)
  //TracerParticleOn = 1
  //TracerParticleCreationSpacing = 0.125 (or whatever)
  //TracerParticleCreationLeftEdge = 0 0 0
  //TracerParticleCreationRightEdge= 1 1 1

  char line[MAX_LINE_LENGTH];
  Eint dim;

  // Set default values for parameters

  //  Declared in global_data.h (RH)
  //  FLOAT TracerParticleCreationLeftEdge[MAX_DIMENSION];
  //  FLOAT TracerParticleCreationRightEdge[MAX_DIMENSION];
  //  FLOAT TracerParticleCreationSpacing = FLOAT_UNDEFINED;

  TracerParticleCreationSpacing = FLOAT_UNDEFINED;

  for (dim = 0; dim < MAX_DIMENSION; dim++) {
    TracerParticleCreationLeftEdge[dim] = FLOAT_UNDEFINED;
    TracerParticleCreationRightEdge[dim] = FLOAT_UNDEFINED;
  }

  // Read until out of lines

  FILE *fptr = fopen(filename, "r");

  while (fgets(line, MAX_LINE_LENGTH, fptr) != NULL) {
    // Read tracer particle parameters

    enzo::read_param(line, "TracerParticleCreationSpacing", TracerParticleCreationSpacing);
    enzo::read_param_array(line, "TracerParticleCreationLeftEdge", TracerParticleCreationLeftEdge,
                           3);
    enzo::read_param_array(line, "TracerParticleCreationRightEdge", TracerParticleCreationRightEdge,
                           3);
  }
  fclose(fptr);

  if (debug) {
    enzo::print(stderr, "TracerParticleCreation = {}\n", MetaData->CycleNumber);
    enzo::print(stderr, "TracerParticleCreationSpacing = {:f}\n", TracerParticleCreationSpacing);
    enzo::print(stderr, "TracerParticleCreationLeftEdge = {:f} {:f} {:f}\n",
                TracerParticleCreationLeftEdge[0], TracerParticleCreationLeftEdge[1],
                TracerParticleCreationLeftEdge[2]);
    enzo::print(stderr, "TracerParticleCreationRightEdge = {:f} {:f} {:f}\n",
                TracerParticleCreationRightEdge[0], TracerParticleCreationRightEdge[1],
                TracerParticleCreationRightEdge[2]);
  }

  HierarchyEntry *Temp = TopGrid;
  if (TracerParticleCreationSpacing > 0) {
    while (Temp != NULL) {
      enzo::print(stderr, "adding tracer particles\n");
      if (Temp->GridData->TracerParticleCreateParticles(
              TracerParticleCreationLeftEdge, TracerParticleCreationRightEdge,
              TracerParticleCreationSpacing, MetaData->NumberOfParticles) == FAIL) {
        enzo::print(stderr, "Error in grid->TracerParticleCreateParticles.\n");
        ENZO_FAIL("");
      }
      Temp = Temp->NextGridThisLevel;
    }
  }
  // Get the global particle count

  Eint LocalNumberOfParticles;

  Temp = TopGrid;
  while (Temp != NULL) {
    LocalNumberOfParticles = 0;
    LocalNumberOfParticles = Temp->GridData->ReturnNumberOfParticles();
    if (debug)
      enzo::print("OldLocalParticleCount: {}\n", LocalNumberOfParticles);

#ifdef USE_MPI
    CommunicationAllReduceValues(&LocalNumberOfParticles, 1, MPI_SUM);
#endif /* USE_MPI */
    Temp->GridData->SetNumberOfParticles(LocalNumberOfParticles);

    LocalNumberOfParticles = Temp->GridData->ReturnNumberOfParticles();
    if (debug)
      enzo::print("NewLocalParticleCount: {}\n", LocalNumberOfParticles);

    Temp = Temp->NextGridThisLevel;
  }

  Temp = TopGrid;
  PINT ParticleCount = 0;
  RecursivelySetParticleCount(Temp, &ParticleCount);
  MetaData->NumberOfParticles = ParticleCount;

  return SUCCESS;
}

//Writes an HDF5 cube.  Quick and dirty.
// WriteCube(array, [nx,ny,nz], "ID string", dNum, gNum)
// prints out ID string to std err, along with file name.
// Filename is data111(dNum).grid(gNum)
// datasets are all called "monkey"
// Flow:
// 1.) create filename, print message
// 2.) define size of float
// 3.) create file
// 3.5) invert array dimensions
// 4.) create dataspace, set
// 5.) close file,space,set.
void WriteSingleCube(Real *array, Eint Dims[], char *string, Eint dNum, Eint gNum, char *label) {
  hid_t file_id, dataset_id, dataspace_id, float_type_id;
  constexpr Eint FieldRankOut = 3;
  hsize_t DimsInv[FieldRankOut];

  char filename[64];

  enzo::format_to_buf(filename, "data111{:04d}.grid{:04d}", dNum, gNum);
  enzo::print(stderr, "GPFS WriteCube: {} {} [{},{},{}]\n", string, filename, Dims[0], Dims[1],
              Dims[2]);

#define floatdcc double
  Eint jj = sizeof(floatdcc);
  switch (jj) {
    case 0:
      float_type_id = H5T_NATIVE_INT;
      break;
    case 4:
      float_type_id = enzo::hdf5_mem_type<float>();
      break;
    case 8:
      float_type_id = enzo::hdf5_mem_type<double>();
      break;
    case 16:
      float_type_id = enzo::hdf5_mem_type<long double>();
      break;
    default:
      enzo::print("INCORRECT FLOAT DEFINITION\n");
  }

  //file_id = H5Fcreate(filename, H5F_ACC_TRUNC, H5P_DEFAULT, H5P_DEFAULT);
  file_id = H5Fcreate(filename, H5F_ACC_EXCL, H5P_DEFAULT, H5P_DEFAULT);
  if (file_id == -1) {
    enzo::print(stderr, "ERROR IN ERROR: ignore previous warning.  Opening hdf5 file.\n");
    file_id = H5Fopen(filename, H5F_ACC_RDWR, H5P_DEFAULT);
  }
  for (Eint moo = 0; moo < FieldRankOut; moo++)
    DimsInv[moo] = Dims[FieldRankOut - moo - 1];

  //Create Dataspace
  dataspace_id = H5Screate_simple(FieldRankOut, DimsInv, NULL);

  //create set
  //                       duh, name,      datatype,  shape of data, Something I dont get
  dataset_id = H5Dcreate(file_id, label, float_type_id, dataspace_id, H5P_DEFAULT);

  //Write the Data Set
  //                (set, memory type, mem. space, file space, transfer details, actual data)
  enzo::print(stderr, "Writing set\n");
  H5Dwrite(dataset_id, float_type_id, H5S_ALL, H5S_ALL, H5P_DEFAULT, array);

  H5Sclose(dataspace_id);
  H5Dclose(dataset_id);
  H5Fclose(file_id);
}
