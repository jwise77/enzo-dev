/************************************************************************
 ENZO INPUT FOR P-GROUPFINDER
 By John Wise

 Created:       30 Jun 2005
 Last Modified: 02 Jul 2005
 History:
************************************************************************/
#define MAXFILES 400000
#define MAX_FILE_LENGTH 512

#include <mpi.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#ifdef USE_HDF4
#include "hdf.h"
#endif
#ifdef USE_HDF5
#include "hdf5.h"
#endif

#include "allvars.h"
#include "proto.h"

int **mark = NULL;

void enzoLoadPositions(char *fname, int files) {
  int i, TotalLocal, TotalRecv, ptype_size;
  int *Nslab_recv, *disp_recv, *disp_local;

  ptype_size = sizeof(struct particle_data);
  Nslab_recv = (int *)malloc(sizeof(int) * NTask);
  disp_local = (int *)malloc(sizeof(int) * NTask);
  disp_recv = (int *)malloc(sizeof(int) * NTask);

  allocate_memory();
  TotalLocal = 0;
  for (i = 0; i < NTask; i++) {
    disp_local[i] = TotalLocal;
    TotalLocal += Nslab_local[i];
  }

  /* Now that we've read everything into memory, distribute particles to
     their proper processor based on their slab number */

  if (ThisTask == 0) {
    enzo::print("Sending / Receiving particles to their proper processor...\n");
    fflush(stdout);
  }

  // First gather the number of local particles on each processor
  MPI_Alltoall(Nslab_local, 1, MPI_INT, Nslab_recv, 1, MPI_INT, MPI_COMM_WORLD);

  TotalRecv = 0;
  for (i = 0; i < NTask; i++) {
    disp_recv[i] = TotalRecv;
    TotalRecv += Nslab_recv[i];
  }
  Nlocal = TotalRecv;

  for (i = 0; i < NTask; i++) {
    Nslab_local[i] *= ptype_size;
    Nslab_recv[i] *= ptype_size;
    disp_local[i] *= ptype_size;
    disp_recv[i] *= ptype_size;
  }

  MPI_Alltoallv(Pbuf_local, Nslab_local, disp_local, MPI_BYTE, P + 1, Nslab_recv, disp_recv,
                MPI_BYTE, MPI_COMM_WORLD);

  free(Pbuf_local);
  free(Nslab_local);
  free(NtoLeft_local);
  free(NtoRight_local);
  free(Nslab_recv);
  free(disp_local);
  free(disp_recv);
  free(NpartInGrids);
}

/************************************************************************/

int enzoFindFiles(char *fname) {
  FILE *fptr;
  char hFilename[MAX_FILE_LENGTH], line[1024];
  float redshift = 0.0f, initialRedshift = 0.0f, HubbleConstantNow = 0.0f;
  float TempFloatArray[3] = {0.0f, 0.0f, 0.0f};
  float GridLeftEdge[3], GridRightEdge[3];
  long dummy, NumFiles;
  int inside, dim, staticLevel = -1, finestStaticLevel = -1, TempInt = 0;
  int TopGrid[3] = {0, 0, 0};

  /*********** Get parameters from parameter file ***********/

  if (!(fptr = fopen(fname, "r"))) {
    enzo::print(stderr, "enzoFindFiles: Error opening file {}\n", fname);
    MPI_Finalize();
    exit(1);
  }

  ParticleTypeInFile = 0;
  for (dim = 0; dim < 3; dim++) {
    leftEdge[dim] = 0.0;
    rightEdge[dim] = 1.0;
  }

  while (fgets(line, sizeof(line), fptr) != NULL) {
    enzo::read_param(line, "InitialTime", Time);
    enzo::read_param(line, "InitialCycleNumber", CycleNumber);
    enzo::read_param_array(line, "TopGridDimensions", TopGrid, 3);
    enzo::read_param(line, "CosmologyHubbleConstantNow", HubbleConstantNow);
    enzo::read_param(line, "CosmologyOmegaMatterNow", Omega);
    enzo::read_param(line, "CosmologyOmegaLambdaNow", OmegaLambda);
    enzo::read_param(line, "CosmologyComovingBoxSize", BoxSize);
    enzo::read_param(line, "CosmologyInitialRedshift", initialRedshift);
    enzo::read_param(line, "CosmologyCurrentRedshift", redshift);
    enzo::read_param(line, "#DataCGSConversionFactor[3]", EnzoVelocityUnit);
    enzo::read_param_indexed_scalar(line, "StaticRefineRegionLevel", TempInt, staticLevel);
    enzo::read_param(line, "ParticleTypeInFile", ParticleTypeInFile);

    // Get finest static grid, and only perform analysis there

    const char *val_ptr = nullptr;
    if (enzo::match_indexed_param(line, "StaticRefineRegionLeftEdge", TempInt, val_ptr) &&
        enzo::scan_values(val_ptr, TempFloatArray[0], TempFloatArray[1], TempFloatArray[2]) == 3)
      if (staticLevel > finestStaticLevel)
        for (dim = 0; dim < 3; dim++)
          leftEdge[dim] = TempFloatArray[dim];

    if (enzo::match_indexed_param(line, "StaticRefineRegionRightEdge", TempInt, val_ptr) &&
        enzo::scan_values(val_ptr, TempFloatArray[0], TempFloatArray[1], TempFloatArray[2]) == 3)
      if (staticLevel > finestStaticLevel) {
        for (dim = 0; dim < 3; dim++)
          rightEdge[dim] = TempFloatArray[dim];
        finestStaticLevel = staticLevel;
      }

  }  // END line read

  fclose(fptr);

  /********** Convert to GADGET units **********/

  // rho_crit * omega_M * (comoving_boxsize / rootgrid_reso)^3
  EnzoMassUnit = Omega * (3.0 * pow(HUBBLE * HubbleConstantNow, 2) / 8.0 / PI / GRAVITY) *
                 pow(BoxSize / HubbleConstantNow * CM_PER_MPC, 3) /
                 (TopGrid[0] * TopGrid[1] * TopGrid[2]);
  // Critical density in units of Msun / kpc^3
  RhoCritical0 =
      1.4775867e31 * ((3 * pow(100 * HubbleConstantNow / 3.086e19, 2)) / (8 * M_PI * GRAVITY));

  EnzoTimeUnit =
      CM_PER_MPC * (BoxSize / HubbleConstantNow / (1 + initialRedshift)) / EnzoVelocityUnit;
  BoxSize *= 1e3;
  //  Time *= EnzoTimeUnit / UnitTime_in_s;
  Time = 1.0 / (1.0 + redshift);  // Time = a

  if (ThisTask == 0) {
    enzo::print(stdout,
                "--) Boxsize = {:g} kpc/h\n--) Omega0  = {:f}\n--) OmegaL  = {:f}\n--) Time    = "
                "{:g}\n--) z       = {:f}\n",
                BoxSize, Omega, OmegaLambda, Time, redshift);
    if (finestStaticLevel != -1) {
      enzo::print(stdout,
                  "Looking only in finest grid:\n\t level {}\n\t left edge  = ({:f}, {:f}, "
                  "{:f})\n\t right edge = ({:f}, {:f}, {:f})\n",
                  finestStaticLevel + 1, leftEdge[0], leftEdge[1], leftEdge[2], rightEdge[0],
                  rightEdge[1], rightEdge[2]);
    }
  }

  if (finestStaticLevel != -1)
    BoxSize *= (rightEdge[0] - leftEdge[0]);

  /******* Get number of files and particles from .hierarchy file *******/

  enzo::format_to_buf(hFilename, "{}.hierarchy", fname);
  NumPart = 0;
  NumFiles = 0;
  NpartInGrids = (int *)malloc(sizeof(int) * MAXFILES);
  if (NpartInGrids == NULL) {
    enzo::print(stderr, "enzoFindFiles: Memory allocation failed\n");
    MPI_Finalize();
    exit(1);
  }

  if (!(fptr = fopen(hFilename, "r"))) {
    enzo::print(stderr, "enzoFindFiles: Error opening file {}\n", hFilename);
    free(NpartInGrids);
    MPI_Finalize();
    exit(1);
  }

  if (ThisTask == 0) {
    enzo::print("enzoFindFiles: parsing hierarchy file ...\n");
    fflush(stdout);
  }

  while (fgets(line, sizeof(line), fptr) != NULL) {
    enzo::read_param_array(line, "GridLeftEdge", GridLeftEdge, 3);
    enzo::read_param_array(line, "GridRightEdge", GridRightEdge, 3);
    if (enzo::read_param(line, "NumberOfParticles", dummy) == 1) {
      inside = 1;
      for (dim = 0; dim < 3; dim++)
        inside &= (GridLeftEdge[dim] >= leftEdge[dim] && GridRightEdge[dim] <= rightEdge[dim]);

      // Only count particles if inside the region
      if (inside)
        NumPart += dummy;
      if (NumFiles >= MAXFILES) {
        enzo::print(stderr, "enzoFindFiles: NumFiles ({}) exceeds MAXFILES ({})\n", NumFiles,
                    MAXFILES);
        fclose(fptr);
        free(NpartInGrids);
        MPI_Finalize();
        exit(1);
      }
      NpartInGrids[NumFiles] = dummy;
      NumFiles++;
    }

  }  // END file line read

  fclose(fptr);

  if (ThisTask == 0)
    enzo::print(stdout, "Grids = {}, NumPart = {}\n", NumFiles, NumPart);

  // Reduce NpartInGrids array from MAXFILES to NumFiles
  if (NumFiles > 0) {
    int *shrunk = (int *)realloc(NpartInGrids, (size_t)NumFiles * sizeof(int));
    if (shrunk != NULL)
      NpartInGrids = shrunk;
  }

  return NumFiles;
}

/************************************************************************/

void enzoCountLocalParticles(char *fname, int files) {
  FILE *fptr;
  char buf[MAX_FILE_LENGTH], line[1024];
#ifdef USE_HDF5
  char **filename = (files > 0) ? (char **)calloc((size_t)files, sizeof(char *)) : NULL;
  char dummy_str[MAX_FILE_LENGTH];
#endif
  int i, j, dim, dummy, grid, filecount_local;
  int n, slab, TotalLocal, PbufPlace, ptype_size;
  long long LocalSize;
  PINT *id = NULL;
  int *inside, *level;
  int GridsInside, startIndex = 0, endIndex = 0;
  float GridLeftEdge[3], GridRightEdge[3];
  float cellWidth, rootCellWidth = 0.0f;
  float ln2 = log(2.0);
  double *pos[3] = {NULL, NULL, NULL};
  float *vel[3] = {NULL, NULL, NULL}, *mass = NULL;
  PINT *ptype = NULL;

#if defined(USE_HDF4) || defined(USE_HDF5)
  // Particle HDF labels
  const char *ParticlePositionLabel[] = {"particle_position_x", "particle_position_y",
                                         "particle_position_z"};
  const char *ParticleVelocityLabel[] = {"particle_velocity_x", "particle_velocity_y",
                                         "particle_velocity_z"};
  const char *ParticleMassLabel = "particle_mass";
  const char *ParticleIDLabel = "particle_index";
  const char *ParticleTypeLabel = "particle_type";
#endif

  // HDF variables
#ifdef USE_HDF4
  int32 sd_id;
  intn hdf_status;
#endif
#ifdef USE_HDF5
  hid_t h5_file, group_id;
  herr_t error;
#endif

  ptype_size = sizeof(struct particle_data);

  TotalLocal = 0;
  for (i = 0; i < files; i++)
    if (i % NTask == ThisTask)
      TotalLocal += NpartInGrids[i];

  Nslab = (int *)malloc(sizeof(int) * NTask);
  Nshadow = (int *)malloc(sizeof(int) * NTask);
  Noffset = (int *)malloc(sizeof(int) * NTask);
  NtoLeft = (int *)malloc(sizeof(int) * NTask);
  NtoRight = (int *)malloc(sizeof(int) * NTask);

  LocalSize = (long long)ptype_size * TotalLocal;
  Pbuf_local = (struct particle_data *)malloc(LocalSize);
  Nslab_local = (int *)malloc(sizeof(int) * NTask);
  NtoLeft_local = (int *)malloc(sizeof(int) * NTask);
  NtoRight_local = (int *)malloc(sizeof(int) * NTask);
  level = (int *)malloc(sizeof(int) * files);
  inside = (int *)malloc(sizeof(int) * files);
#ifdef USE_HDF5
  if (filename != NULL) {
    for (i = 0; i < files; i++)
      filename[i] = (char *)calloc(MAX_FILE_LENGTH, 1);
  }
#endif

  for (i = 0; i < files; i++)
    inside[i] = 0;

  Nlocal_in_file = 0;
  for (i = 0; i < NTask; i++)
    Nslab[i] = Nshadow[i] = Noffset[i] = NtoLeft[i] = NtoRight[i] = Nslab_local[i] =
        NtoLeft_local[i] = NtoRight_local[i] = 0;

  /******** Get particle counts and levels in each grid ********/

  enzo::format_to_buf(buf, "{}.hierarchy", fname);
  if (!(fptr = fopen(buf, "r"))) {
    enzo::print(stderr, "enzoLoadParticles: error reading file {}\n", buf);
    MPI_Finalize();
    exit(1);
  }

  if (ThisTask == 0) {
    enzo::print("enzoLoadPositions: parsing hierarchy file ...\n");
    fflush(stdout);
  }

  grid = 0;
  while (fgets(line, sizeof(line), fptr) != NULL) {
    if (enzo::read_param(line, "Grid", dummy) == 1) {
      grid = dummy - 1;
      if (grid < 0 || grid >= files) {
        enzo::print(stderr, "enzoCountLocalParticles: grid index {} out of range [0, {})\n", grid,
                    files);
        fclose(fptr);
        MPI_Finalize();
        exit(1);
      }
    }
    enzo::read_param(line, "GridStartIndex", startIndex);
    enzo::read_param(line, "GridEndIndex", endIndex);
    enzo::read_param_array(line, "GridLeftEdge", GridLeftEdge, 3);
    enzo::read_param_array(line, "GridRightEdge", GridRightEdge, 3);
    if (enzo::read_param(line, "NumberOfParticles", dummy) == 1) {
      // Calculate and store grid level
      cellWidth = (GridRightEdge[0] - GridLeftEdge[0]) / (endIndex - startIndex + 1);
      if (grid == 0)
        rootCellWidth = cellWidth;
      level[grid] = enzo::nint<int>(log(rootCellWidth / cellWidth) / ln2);
      inside[grid] = 1;
      for (dim = 0; dim < 3; dim++)
        inside[grid] &=
            (GridLeftEdge[dim] >= leftEdge[dim] && GridRightEdge[dim] <= rightEdge[dim]);
    }

#ifdef USE_HDF5
    if (enzo::read_param(line, "ParticleFileName", dummy_str) == 1)
      enzo::copy_str(filename[grid], MAX_FILE_LENGTH, dummy_str);
#endif
  }

  fclose(fptr);

  if (ThisTask == 0) {
    GridsInside = 0;
    for (i = 0; i < files; i++)
      GridsInside += inside[i];
    enzo::print(stdout, "enzoCountLocalParticles: reading {} grids ...\n", GridsInside);
    if (GridsInside != files)
      enzo::print(stdout, "enzoCountLocalParticles: excluding {} grids ...\n", files - GridsInside);
    fflush(stdout);
  }

  filecount_local = 0;
  const int progress_step = (files >= 20) ? (files / 20) : 1;
  for (i = 0; i < files; i++) {
    if (i % progress_step == 0 && ThisTask == 0) {
      enzo::print(stdout, "Read {} out of {} grids.\n", i, files);
      fflush(stdout);
    }

    if (i % NTask != ThisTask)
      continue;
    if (!NpartInGrids[i] || !inside[i]) {
      filecount_local++;
      continue;
    }

#ifdef USE_HDF4
    enzo::format_to_buf(buf, "{}.grid{:04d}", fname, i + 1);
    if ((sd_id = SDstart(buf, DFACC_READ)) == FAIL) {
      enzo::print(stderr, "enzoCountLocalParticles: error opening {}\n", buf);
      MPI_Finalize();
      exit(1);
    }
    for (dim = 0; dim < 3; dim++) {
      ReadParticleField_FLOAT64(sd_id, ParticlePositionLabel[dim], NpartInGrids[i], &pos[dim]);
      ReadParticleField_FLOAT32(sd_id, ParticleVelocityLabel[dim], NpartInGrids[i], &vel[dim]);
    }  // ENDFOR dim
    ReadParticleField_FLOAT32(sd_id, ParticleMassLabel, NpartInGrids[i], &mass);
    ReadParticleField_INT(sd_id, ParticleIDLabel, NpartInGrids[i], &id);
    if (ParticleTypeInFile == 1)
      ReadParticleField_INT(sd_id, ParticleTypeLabel, NpartInGrids[i], &ptype);
#endif

#ifdef USE_HDF5
    enzo::format_to_buf(buf, "Grid{:08d}", i + 1);
    if (filename == NULL || filename[i] == NULL || filename[i][0] == '\0') {
      enzo::print(stderr, "enzoCountLocalParticles: missing ParticleFileName for grid {}\n", i);
      MPI_Finalize();
      exit(1);
    }
    if ((h5_file = H5Fopen(filename[i], H5F_ACC_RDONLY, H5P_DEFAULT)) < 0) {
      enzo::print(stderr, "enzoCountLocalParticles: error opening {}\n", filename[i]);
      MPI_Finalize();
      exit(1);
    }
    if ((group_id = H5Gopen(h5_file, buf)) < 0) {
      enzo::print(stderr, "enzoCountLoadParticles: error opening {} in {}\n", buf, filename[i]);
      MPI_Finalize();
      exit(1);
    }
    for (dim = 0; dim < 3; dim++) {
      ReadParticleFieldHDF5_DOUBLE(group_id, ParticlePositionLabel[dim], NpartInGrids[i],
                                   &pos[dim]);
      ReadParticleFieldHDF5_FLOAT(group_id, ParticleVelocityLabel[dim], NpartInGrids[i], &vel[dim]);
    }  // ENDFOR dimension
    ReadParticleFieldHDF5_FLOAT(group_id, ParticleMassLabel, NpartInGrids[i], &mass);
    ReadParticleFieldHDF5_INT(group_id, ParticleIDLabel, NpartInGrids[i], &id);
    if (ParticleTypeInFile == 1)
      ReadParticleFieldHDF5_INT(group_id, ParticleTypeLabel, NpartInGrids[i], &ptype);
#endif

    for (n = 0; n < NpartInGrids[i]; n++) {
      // If outside of finest grid, skip.
      if (mark != NULL)
        if (!mark[filecount_local][n])
          continue;

      // Sometimes when pos = 1, it's deposited in slab = NTask,
      // which doesn't exist.  To avoid this, change pos to zero.
      if (pos[0][n] >= 1.0) {
        enzo::print(stdout, "warning: (grid {}, particle {}) x-position = 1, changing to 0!\n", i,
                    n);
        pos[0][n] = 0.0;
      }

      slab = (int)((pos[0][n] - leftEdge[0]) / (rightEdge[0] - leftEdge[0]) * NTask);
      if (slab < 0)
        slab = 0;
      else if (slab >= NTask)
        slab = NTask - 1;
      PbufPlace = Nlocal_in_file;
      Nslab_local[slab]++;

      for (dim = 0; dim < 3; dim++) {
        Pbuf_local[PbufPlace].Pos[dim] =
            (pos[dim][n] - leftEdge[dim]) * (BoxSize / (rightEdge[dim] - leftEdge[dim]));
        Pbuf_local[PbufPlace].Vel[dim] = vel[dim][n] * EnzoVelocityUnit / UnitVelocity_in_cm_per_s;
      }  // ENDFOR dimension

      if (Pbuf_local[PbufPlace].Pos[0] < slab * BoxSize / NTask + SearchRadius)
        NtoLeft_local[slab]++;

      if (Pbuf_local[PbufPlace].Pos[0] > (slab + 1) * BoxSize / NTask - SearchRadius)
        NtoRight_local[slab]++;

      Pbuf_local[PbufPlace].Mass = mass[n] * EnzoMassUnit / pow(8.0, level[i]) / UnitMass_in_g;

      Pbuf_local[PbufPlace].PartID = id[n];
      if (ParticleTypeInFile == 1)
        Pbuf_local[PbufPlace].Type = (int)ptype[n];
      else
        Pbuf_local[PbufPlace].Type = 1;
      Pbuf_local[PbufPlace].Mfs = 0;
      Pbuf_local[PbufPlace].Sfr = 0;
      Pbuf_local[PbufPlace].Energy = 0;
      Pbuf_local[PbufPlace].Rho = 0;
      Pbuf_local[PbufPlace].Mclouds = 0;
      Pbuf_local[PbufPlace].slab = slab;
      Nlocal_in_file++;

    }  // ENDFOR particles

#ifdef USE_HDF4
    hdf_status = SDend(sd_id);
#endif
#ifdef USE_HDF5
    error = 0;
    error += H5Gclose(group_id);
    error += H5Fclose(h5_file);
    if (error < 0) {
      enzo::print(stderr, "enzoCountLocalParticles: error closing {}\n", filename[i]);
      MPI_Finalize();
      exit(1);
    }
#endif
    for (dim = 0; dim < 3; dim++) {
      free(pos[dim]);
      free(vel[dim]);
    }
    free(id);
    free(mass);
    if (ParticleTypeInFile == 1)
      free(ptype);

    filecount_local++;

  }  // END file loop

  // Delete marking array
  if (mark != NULL) {
    for (i = 0; i < filecount_local; i++)
      if (mark[i] != NULL)
        free(mark[i]);
    free(mark);
  }

#ifdef USE_HDF5
  if (filename != NULL) {
    for (i = 0; i < files; i++)
      free(filename[i]);
    free(filename);
  }
#endif
  free(level);
  free(inside);

  MPI_Allreduce(Nslab_local, Nslab, NTask, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
  MPI_Allreduce(NtoLeft_local, NtoLeft, NTask, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
  MPI_Allreduce(NtoRight_local, NtoRight, NTask, MPI_INT, MPI_SUM, MPI_COMM_WORLD);

  for (i = 0; i < NTask; i++) {
    if (i < NTask - 1)
      Nshadow[i] += NtoLeft[i + 1];
    else
      Nshadow[i] += NtoLeft[0];

    if (i > 0)
      Nshadow[i] += NtoRight[i - 1];
    else
      Nshadow[i] += NtoRight[NTask - 1];
  }

  for (i = 0; i < NTask; i++)
    for (j = 0, Noffset[i] = 0; j < i; j++)
      Noffset[i] += Nslab[j];

  enzo::print(stdout, "[proc {}] Nlocal = {}, Nslab = {}, NtoLeft = {}, NtoRight = {}\n", ThisTask,
              Nlocal_in_file, Nslab[ThisTask], NtoLeft[ThisTask], NtoRight[ThisTask]);

  /* Sort particle buffer by slab */

  if (ThisTask == 0) {
    enzo::print("Sorting particle list by slab...\n");
    fflush(stdout);
  }
  qsort(Pbuf_local, Nlocal_in_file, ptype_size, compare_slab);
}

/************************************************************************/

void MarkInteriorParticles(char *fname, int files) {
#ifdef UNUSED
  FILE *fptr;
  int i, j, n, dim, NumPart0, dummy, grid, ngrid_local, count;
  int nRemove, total_nRemove;
  PINT *id = NULL;
  char buf[MAX_FILE_LENGTH], line[1024];
#ifdef USE_HDF5
  char **filename = (files > 0) ? (char **)calloc((size_t)files, sizeof(char *)) : NULL;
  char dummy_str[MAX_FILE_LENGTH];
#endif
  double *pos[3];
  float maxEdgeLength = 0.0;

#ifdef USE_HDF4
  int32 sd_id;
  intn hdf_status;
#endif
#ifdef USE_HDF5
  hid_t h5_file, group_id;
  herr_t error;
#endif

  const char *ParticlePositionLabel[] = {"particle_position_x", "particle_position_y",
                                         "particle_position_z"};
  const char *ParticleIDLabel = "particle_index";

  NumPart0 = NumPart;
  nRemove = 0;

  // If no static grid, return
  if (leftEdge[0] + leftEdge[1] + leftEdge[2] <= 0.0 &&
      3.0 - rightEdge[0] - rightEdge[1] - rightEdge[2] <= 0.0) {
    if (ThisTask == 0)
      enzo::print(stdout, "MarkInteriorParticles: no static grid. No particles marked.\n");
    return;
  }

  if (ThisTask == 0) {
    enzo::print(stdout, "Marking particles in finest grid ...\n");
    fflush(stdout);
  }

  /* Load particle filenames */

#ifdef USE_HDF5
  if (filename != NULL) {
    for (i = 0; i < files; i++)
      filename[i] = (char *)calloc(MAX_FILE_LENGTH, 1);
  }
  enzo::format_to_buf(buf, "{}.hierarchy", fname);
  if (!(fptr = fopen(buf, "r"))) {
    enzo::print(stderr, "enzoLoadParticles: error reading file {}\n", buf);
    MPI_Finalize();
    exit(1);
  }
  grid = 0;
  while (fgets(line, sizeof(line), fptr) != NULL) {
    if (enzo::read_param(line, "Grid", dummy) == 1) {
      grid = dummy - 1;
      if (grid < 0 || grid >= files) {
        enzo::print(stderr, "MarkInteriorParticles: grid index {} out of range [0, {})\n", grid,
                    files);
        fclose(fptr);
        MPI_Finalize();
        exit(1);
      }
    }
    if (enzo::read_param(line, "ParticleFileName", dummy_str) == 1)
      enzo::copy_str(filename[grid], MAX_FILE_LENGTH, dummy_str);
  }
  fclose(fptr);
#endif

  // Make marking array to indicate which particles in each local grid
  // will be analyzed

  ngrid_local = 0;
  for (i = 0; i < files; i++)
    if (i % NTask == ThisTask)
      ngrid_local++;
  mark = (int **)malloc(sizeof(int) * ngrid_local);

  count = 0;
  for (i = 0; i < files; i++)
    if (i % NTask == ThisTask) {
      if (NpartInGrids[i] > 0) {
        mark[count] = (int *)malloc(sizeof(int) * NpartInGrids[i]);
        for (n = 0; n < NpartInGrids[i]; n++)
          mark[count][n] = 1;
      }
      count++;
    }

  for (dim = 0; dim < 3; dim++)
    pos[dim] = NULL;

  count = 0;
  const int progress_step = (files >= 20) ? (files / 20) : 1;
  for (i = 0; i < files; i++) {
    if (i % progress_step == 0 && ThisTask == 0) {
      enzo::print(stdout, "Read {} out of {} files.\n", i, files);
      fflush(stdout);
    }

    if (i % NTask != ThisTask)
      continue;
    if (!NpartInGrids[i]) {
      count++;
      continue;
    }

#ifdef USE_HDF4
    enzo::format_to_buf(buf, "{}.grid{:04d}", fname, i + 1);
    if ((sd_id = SDstart(buf, DFACC_READ)) == FAIL) {
      enzo::print(stderr, "MarkInteriorParticles: error opening {}\n", buf);
      MPI_Finalize();
      exit(1);
    }
    for (dim = 0; dim < 3; dim++)
      ReadParticleField_FLOAT64(sd_id, ParticlePositionLabel[dim], NpartInGrids[i], &pos[dim]);
    ReadParticleField_INT(sd_id, ParticleIDLabel, NpartInGrids[i], &id);
#endif

#ifdef USE_HDF5
    enzo::format_to_buf(buf, "Grid{:08d}", i + 1);
    if (filename == NULL || filename[i] == NULL || filename[i][0] == '\0') {
      enzo::print(stderr, "MarkInteriorParticles: missing ParticleFileName for grid {}\n", i);
      MPI_Finalize();
      exit(1);
    }
    if ((h5_file = H5Fopen(filename[i], H5F_ACC_RDONLY, H5P_DEFAULT)) < 0) {
      enzo::print(stderr, "MarkInteriorParticles: error opening {}\n", filename[i]);
      MPI_Finalize();
      exit(1);
    }
    if ((group_id = H5Gopen(h5_file, buf)) < 0) {
      enzo::print(stderr, "MarkInteriorParticles: error opening {} in {}\n", buf, filename[i]);
      MPI_Finalize();
      exit(1);
    }
    for (dim = 0; dim < 3; dim++)
      ReadParticleFieldHDF5_DOUBLE(group_id, ParticlePositionLabel[dim], NpartInGrids[i],
                                   &pos[dim]);
    ReadParticleFieldHDF5_INT(group_id, ParticleIDLabel, NpartInGrids[i], &id);
#endif

    for (n = 0; n < NpartInGrids[i]; n++)
      for (dim = 0; dim < 3; dim++)
        if (pos[dim][n] < leftEdge[dim] || pos[dim][n] > rightEdge[dim]) {
          mark[count][n] = 0;
          nRemove++;
          break;
        }

    for (dim = 0; dim < 3; dim++)
      free(pos[dim]);
    free(id);
#ifdef USE_HDF4
    hdf_status = SDend(sd_id);
#endif
#ifdef USE_HDF5
    error = 0;
    error += H5Gclose(group_id);
    error += H5Fclose(h5_file);
    if (error < 0) {
      enzo::print(stderr, "MarkInteriorParticles: error closing {}\n", filename[i]);
      MPI_Finalize();
      exit(1);
    }
#endif

    count++;

  }  // ENDFOR files

  BoxSize *= rightEdge[0] - leftEdge[0];

  // Adjust the total number of particles by summing the number of
  // removed particles
  MPI_Allreduce(&nRemove, &total_nRemove, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
  NumPart -= total_nRemove;

  if (ThisTask == 0) {
    enzo::print(stdout, "Adjusted BoxSize to {:f} kpc\n", BoxSize);
    enzo::print(stdout, "Removed {} particles outside finest grid: NumPart = {}\n",
                NumPart0 - NumPart, NumPart);
  }

#ifdef USE_HDF5
  if (filename != NULL) {
    for (i = 0; i < files; i++)
      free(filename[i]);
    free(filename);
  }
#endif

#endif /* UNUSED */
}

/************************************************************************/

int compare_slab(const void *a, const void *b) {
  struct particle_data *ia = (struct particle_data *)a;
  struct particle_data *ib = (struct particle_data *)b;
  if (ia->slab - ib->slab < 0)
    return -1;
  else if (ia->slab - ib->slab > 0)
    return 1;
  return 0;
}
