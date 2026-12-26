/* This is a wrapper that runs HOP (Daniel Eisenstein and Wayne Hu astro-ph/9712200)
on enzo datasets. It reads in the particle data and hands it off to HOP.
*/

#include <stdio.h>
#include <string.h>
#include "EnzoFormat.h"
#include <stdlib.h>
#include <hdf5.h>
#include <assert.h>
#include <math.h>
#define hssize_t hsize_t
#include "macros.h"
#include "kd.h"
#include "EnzoParamIO.h"

/* return calls */
#define SUCCESS 1
#define FAILURE 0

int total_number_particles = 0, total_number_grids;
int total_number_dm_particles = 0;
int debug = 0, nostars = 1, nopacked = 1;

float OmegaMatterNow = 0.3;
float Hubble = 0.65;  /* in km/s/Mpc */
float boxsize = 50.0; /* in Mpc */
float HopDensityThreshold = 80.0;

int CosmologyParameters(char *filename, float *Hubble, float *OmegaMatterNow, float *boxsize);
int NumberOfGrids(char *hierfilename);
int GetGridInfo(int numberofgrids, char *hierfilename);
int AddParticlesToArrays(int gridnum);

int InterpretCommandLine(int argc, char *argv[], char *myname, int *debug, int *nostars,
                         int *nopacked, char *inputfilename[], float *HopDensityThreshold);

float *xpositions, *ypositions, *zpositions, *particlemasses, *particlecrtime, *particledyntime,
    *particlemetalfrac;
float *dmxpositions, *dmypositions, *dmzpositions, *dmparticlemasses, *dmparticlecrtime,
    *dmparticledyntime, *dmparticlemetalfrac;
int *gridnump, array_position = 0, particle_count = 0;
char **gridfilenames;
long *particleID;
long *dmparticleID;

int *griddx;

float *gridlex, *gridrex;

/* Hop related stuff */

/* extern "C" void hop_main(KD kd);
extern "C" void regroup_main(float dens_outer); */

void hop_main(KD kd);
void regroup_main(float dens_outer);
int kdInit(KD *pkd, int nBucket);

// Standalone HDF5 Enzo HOP halo-finder driver (Eisenstein & Hut 1998,
// astro-ph/9712200). Reads particle datasets directly from the `.hierarchy`
// and HDF5 grid files, runs HOP + regroup, and writes particle and halo tables.
//
// Governing Physics & Normalization:
//   - MassConv = (OmegaMatterNow / Hubble) * boxsize^3 * 2.76e11 [M_sun]
//     equals the total box matter mass (boxsize in Mpc/h), converting unit-
//     normalized particle masses back to solar masses in HopAnalysis.out.
//   - Passes fMass = particle_mass / totalmass into HOP so mean density in
//     the unit box is 1 and HopDensityThreshold (default 80) is overdensity.
//   - When nostars == 1 (default), retains only particles with sentinel
//     metallicity_fraction < 0 (dark matter).
//
// Algorithm Steps:
//   Step 1: Parse CLI options, read cosmology params, and scan grid counts.
//   Step 2: Allocate particle and grid metadata arrays with -1 sentinels.
//   Step 3: Load hierarchy metadata and HDF5 particles; filter DM if nostars.
//   Step 4: Normalize masses to unit sum and populate the KD particle array.
//   Step 5: Run hop_main and regroup_main.
//   Step 6: Read zregroup.tag (incl. realID) and output_hop.den; write
//           Part-Final.txt and HopAnalysis.out (mass, peak, bounding box).
//
// Execution:
//   Serial host executable; reads packed (/Grid{:08d}) or per-grid HDF5 files.
int main(int argc, char *argv[]) {
  char *myname = argv[0];
  int i, j;

  //char *inputfilename=argv[1];
  char *inputfilename = NULL;
  InterpretCommandLine(argc, argv, myname, &debug, &nostars, &nopacked, &inputfilename,
                       &HopDensityThreshold);
  //fprintf(stdout,"HopDensityThreshold = %f\n",HopDensityThreshold);

  // Step 1: Read cosmology parameters and hierarchy grid/particle counts.
  int inlen = (int)strlen(inputfilename);
  const std::size_t file_cap = static_cast<std::size_t>(inlen) + 13;
  char *file = new char[file_cap];
  enzo::copy_str(file, file_cap, inputfilename);
  CosmologyParameters(file, &Hubble, &OmegaMatterNow, &boxsize);
  if (debug) {
    enzo::print(stdout, "Hubble {:f} OmegaMatterNow {:f} boxsize {:f}\n", Hubble, OmegaMatterNow,
                boxsize);
  }

  float MassConv = OmegaMatterNow / Hubble * pow(boxsize, 3) * 2.76e11;

  /* get hierarchy file name */
  char *hierfile = new char[file_cap];
  enzo::copy_str(hierfile, file_cap, inputfilename);
  enzo::append_str(hierfile, file_cap, ".hierarchy");

  int total_number_grids = NumberOfGrids(hierfile);

  enzo::print("there are {} total particles in {} grids\n", total_number_particles,
              total_number_grids);

  enzo::print(stderr, "**starting**\n");

  // Step 2: Allocate global particle arrays (and DM-only copies if nostars).
  xpositions = new float[total_number_particles];
  ypositions = new float[total_number_particles];
  zpositions = new float[total_number_particles];
  particlemasses = new float[total_number_particles];
  particlecrtime = new float[total_number_particles];
  particledyntime = new float[total_number_particles];
  particlemetalfrac = new float[total_number_particles];
  particleID = new long[total_number_particles];
  /* dm only arrays */
  if (nostars) {
    enzo::print(stderr, "**dm only: {} particles**\n", total_number_dm_particles);
    dmxpositions = new float[total_number_dm_particles];
    dmypositions = new float[total_number_dm_particles];
    dmzpositions = new float[total_number_dm_particles];
    dmparticlemasses = new float[total_number_dm_particles];
    dmparticlecrtime = new float[total_number_dm_particles];
    dmparticledyntime = new float[total_number_dm_particles];
    dmparticlemetalfrac = new float[total_number_dm_particles];
    dmparticleID = new long[total_number_dm_particles];
  }

  enzo::print(stderr, "**ending**\n");

  for (i = 0; i < total_number_particles; i++) {
    /* fprintf(stderr,"%i\n",i); */

    xpositions[i] = ypositions[i] = zpositions[i] = particlemasses[i] = particlecrtime[i] =
        particledyntime[i] = particlemetalfrac[i] = -1.0;
    particleID[i] = -1;
  }

  if (nostars) {
    for (i = 0; i < total_number_dm_particles; i++) {
      dmxpositions[i] = dmypositions[i] = dmzpositions[i] = dmparticlemasses[i] =
          dmparticlecrtime[i] = dmparticledyntime[i] = dmparticlemetalfrac[i] = -1.0;
      dmparticleID[i] = -1;
    }
  }

  enzo::print(stderr, "**done setting values**\n");

  /* grid file name info */
  gridfilenames = new char *[total_number_grids];

  /*  number of particles info */
  gridnump = new int[total_number_grids];

  /* grid info */
  griddx = new int[total_number_grids];
  gridlex = new float[total_number_grids];
  gridrex = new float[total_number_grids];

  enzo::print(stderr, "**(1)**\n");

  for (i = 0; i < total_number_grids; i++) {
    gridnump[i] = griddx[i] = -1;
    gridlex[i] = gridrex[i] = -1.0;
    gridfilenames[i] = new char[MAX_LINE_LENGTH];
  }

  // Step 3: Load grid metadata and HDF5 particle datasets, then filter DM.
  GetGridInfo(total_number_grids, hierfile);

  for (i = 0; i < total_number_grids; i++)
    if (gridnump[i] > 0)
      AddParticlesToArrays(i);

  for (i = 0; i < total_number_particles; i++)
    if (xpositions[i] < 0.0 || xpositions[i] > 1.0 || ypositions[i] < 0.0 || ypositions[i] > 1.0 ||
        zpositions[i] < 0.0 || zpositions[i] > 1.0 || particleID[i] < 0 || particlemasses[i] < 0)
      enzo::print(stderr, "uh-oh {:f} {:f} {:f} {} {:f}\n", xpositions[i], ypositions[i],
                  zpositions[i], particleID[i], particlemasses[i]);

  /* copy values into dm-only lists */
  if (nostars) {
    j = 0;
    for (i = 0; i < total_number_particles; i++) {
      if (particlemetalfrac[i] < 0 && j < total_number_dm_particles) {
        dmxpositions[j] = xpositions[i];
        dmypositions[j] = ypositions[i];
        dmzpositions[j] = zpositions[i];
        dmparticlemasses[j] = particlemasses[i];
        dmparticlecrtime[j] = particlecrtime[i];
        dmparticledyntime[j] = particledyntime[i];
        dmparticlemetalfrac[j] = particlemetalfrac[i];
        dmparticleID[j] = particleID[i];
        j += 1;
      }
    }
  }

  if (nostars) {
    delete[] xpositions;
    delete[] ypositions;
    delete[] zpositions;

    delete[] particlemasses;
    delete[] particlecrtime;
    delete[] particledyntime;
    delete[] particlemetalfrac;
    delete[] particleID;
  }

  /* Normalize the masses */

  float totalmass = 0.0;
  if (nostars) {
    for (i = 0; i < total_number_dm_particles; i++) {
      totalmass += dmparticlemasses[i];
    }
  } else {
    for (i = 0; i < total_number_particles; i++) {
      totalmass += particlemasses[i];
    }
  }

  /* outputfile = fopen("dmposindinfo.dat","w");

  fprintf(stderr,"writing file dmposindinfo.dat\n") ;

  for(i=0; i<total_number_particles; i++)
    fprintf(outputfile,"%f\t%f\t%f\t%d\n",xpositions[i],ypositions[i],zpositions[i],particleID[i]);
    
  fclose(outputfile); */

  // Step 4: Initialize KD context and load normalized particle masses/IDs.

  KD kd;
  int nBucket = 16;
  kdInit(&kd, nBucket);
  if (nostars) {
    kd->nActive = total_number_dm_particles;
  } else {
    kd->nActive = total_number_particles;
  }
  kd->p = new PARTICLE[kd->nActive];
  if (kd->p == NULL) {
    enzo::print(stderr, "failed allocating particles.\n");
    exit(EXIT_FAILURE);
  }

  /* printf("getparts SIZE_OF_FLOAT = %d\n",SIZE_OF_FLOAT); */

  /* Copy positions into kd structure. */

  if (nostars) {
    for (i = 0; i < total_number_dm_particles; i++) {
      kd->p[i].r[0] = dmxpositions[i];
      kd->p[i].r[1] = dmypositions[i];
      kd->p[i].r[2] = dmzpositions[i];
      kd->p[i].fMass = dmparticlemasses[i] / totalmass; /* fix the mass so hop is happy*/
      kd->p[i].iID = dmparticleID[i];                   /* S. Skory */
    }
  } else {
    for (i = 0; i < total_number_particles; i++) {
      kd->p[i].r[0] = xpositions[i];
      kd->p[i].r[1] = ypositions[i];
      kd->p[i].r[2] = zpositions[i];
      kd->p[i].fMass = particlemasses[i] / totalmass; /* fix the mass so hop is happy*/
      kd->p[i].iID = particleID[i];                   /* S. Skory */
    }
  }

  // Step 5: Execute HOP density/hill-climbing and regroup stages.

  enzo::print(stderr, "Calling hop...\n");
  hop_main(kd);

  enzo::print(stderr, "Calling regroup...\n");
  regroup_main(HopDensityThreshold);

  // Step 6: Read zregroup.tag (GroupID + realID) and output_hop.den, write
  // Part-Final.txt, and output halo masses and bounding boxes.

  FILE *fptr;
  if ((fptr = fopen("zregroup.tag", "r")) == NULL) {
    enzo::print(stderr, "Error opening regroup output zregroup.tag\n"); /* S Skory */
    exit(EXIT_FAILURE);
  }

  int nActive = 0, nGroups = 0;
  if (fread(&nActive, SIZE_OF_INT, 1, fptr) != 1 || fread(&nGroups, SIZE_OF_INT, 1, fptr) != 1) {
    enzo::print(stderr, "Error reading header from zregroup.tag\n");
    exit(EXIT_FAILURE);
  }
  enzo::print("nActive = {}(={})   nGroups = {}\n", nActive, kd->nActive, nGroups);

  /* Allocate space and read group memberships for the particles. */

  int *GroupID = new int[nActive];
  if (fread(GroupID, SIZE_OF_INT, (size_t)nActive, fptr) != (size_t)nActive) {
    enzo::print(stderr, "Error reading GroupID file zregroup.tag\n"); /* S Skory */
    exit(EXIT_FAILURE);
  }
  int *realID = new int[nActive];
  if (fread(realID, SIZE_OF_INT, (size_t)nActive, fptr) != (size_t)nActive) {
    enzo::print(stderr, "Error reading GroupID file zregroup.tag\n"); /* S Skory */
    exit(EXIT_FAILURE);
  }
  fclose(fptr);

  /* Allocate space and read group memberships for the particles. */

  float *Density = new float[nActive];
  if ((fptr = fopen("output_hop.den", "r")) == NULL) {
    enzo::print(stderr, "Error opening regroup output output_hop.den\n");
    exit(EXIT_FAILURE);
  }
  if (fread(&nActive, SIZE_OF_INT, 1, fptr) != 1) {
    enzo::print(stderr, "Error reading count from output_hop.den\n");
    exit(EXIT_FAILURE);
  }
  if (fread(Density, SIZE_OF_FLOAT, (size_t)nActive, fptr) != (size_t)nActive) {
    enzo::print(stderr, "Error reading GroupID file output_hop.den\n");
    exit(EXIT_FAILURE);
  }
  fclose(fptr);

  /* Allocate and initialize group information. */

  int const NumberOfGroupProperties = 14; /* S Skory */
  float *GroupProperties[NumberOfGroupProperties];
  for (i = 0; i < NumberOfGroupProperties; i++) {
    GroupProperties[i] = new float[nGroups];
    for (j = 0; j < nGroups; j++)
      GroupProperties[i][j] = 0;
  }

  for (j = 0; j < nGroups; j++) { /* S Skory */
    GroupProperties[8][j] = 1.0;  /* S Skory xmin -> xmax is i=9*/
    GroupProperties[10][j] = 1.0; /* S Skory ymin -> ymax is i=11*/
    GroupProperties[12][j] = 1.0; /* S Skory zmin -> zmax is i=13*/
  }

  /* Loop over particles, adding to group properties. */
  FILE *blahfp = fopen("Part-Final.txt", "w"); /* S Skory */
  if (blahfp == NULL) {
    enzo::print(stderr, "Error opening output file Part-Final.txt\n");
    exit(EXIT_FAILURE);
  }
  for (i = 0; i < nActive; i++)
    if ((j = GroupID[i]) >= 0) {
      if (nostars) {
        enzo::print(blahfp, "{} {} {:f} {:f} {:f}\n", realID[i], j, dmxpositions[i],
                    dmypositions[i], dmzpositions[i]);
      } else {
        enzo::print(blahfp, "{} {} {:f} {:f} {:f}\n", realID[i], j, xpositions[i], ypositions[i],
                    zpositions[i]);
      }

      /* Total mass. */
      if (nostars) {
        GroupProperties[0][j] += dmparticlemasses[i] * MassConv * totalmass;
      } else {
        GroupProperties[0][j] += particlemasses[i] * MassConv * totalmass;
      }

      /* Number of points. */

      GroupProperties[3][j] += 1.0;

      /* Max density (and position). */
      if (nostars) {
        if (Density[i] > GroupProperties[4][j]) {
          GroupProperties[4][j] = Density[i];
          GroupProperties[5][j] = dmxpositions[i];
          GroupProperties[6][j] = dmypositions[i];
          GroupProperties[7][j] = dmzpositions[i];
        }
        /* S Skory - below */
        if (dmxpositions[i] < GroupProperties[8][j]) {
          GroupProperties[8][j] = dmxpositions[i];
        }
        if (dmypositions[i] < GroupProperties[10][j]) {
          GroupProperties[10][j] = dmypositions[i];
        }
        if (dmzpositions[i] < GroupProperties[12][j]) {
          GroupProperties[12][j] = dmzpositions[i];
        }

        if (dmxpositions[i] > GroupProperties[9][j]) {
          GroupProperties[9][j] = dmxpositions[i];
        }
        if (dmypositions[i] > GroupProperties[11][j]) {
          GroupProperties[11][j] = dmypositions[i];
        }
        if (dmzpositions[i] > GroupProperties[13][j]) {
          GroupProperties[13][j] = dmzpositions[i];
        }
      } else {
        if (Density[i] > GroupProperties[4][j]) {
          GroupProperties[4][j] = Density[i];
          GroupProperties[5][j] = xpositions[i];
          GroupProperties[6][j] = ypositions[i];
          GroupProperties[7][j] = zpositions[i];
        }
        /* S Skory - below */
        if (xpositions[i] < GroupProperties[8][j]) {
          GroupProperties[8][j] = xpositions[i];
        }
        if (ypositions[i] < GroupProperties[10][j]) {
          GroupProperties[10][j] = ypositions[i];
        }
        if (zpositions[i] < GroupProperties[12][j]) {
          GroupProperties[12][j] = zpositions[i];
        }

        if (xpositions[i] > GroupProperties[9][j]) {
          GroupProperties[9][j] = xpositions[i];
        }
        if (ypositions[i] > GroupProperties[11][j]) {
          GroupProperties[11][j] = ypositions[i];
        }
        if (zpositions[i] > GroupProperties[13][j]) {
          GroupProperties[13][j] = zpositions[i];
        }
      }  // end if nostars if/else
    }

  fclose(blahfp); /* S Skory */

  /* Output group properties. */

  if ((fptr = fopen("HopAnalysis.out", "w")) == NULL) {
    enzo::print(stderr, "Error opening regroup output HopAnalysis.out\n");
    exit(EXIT_FAILURE);
  }

  enzo::print(fptr,
              "#Group     Mass      # part     max dens     x        y       z        xmin     "
              "xmax     ymin     ymax      zmin     zmax\n"); /* S Skory */
  for (j = 0; j < nGroups; j++) {
    enzo::print(fptr, "{}      ", j);
    for (i = 0; i < 14; i++) /* S Skory */
      if (i < 1 || i > 2)
        enzo::print(fptr, " {:.9g} ", GroupProperties[i][j]);
    enzo::print(fptr, "\n");
  }

  fclose(fptr);

  delete[] dmxpositions;
  delete[] dmypositions;
  delete[] dmzpositions;

  delete[] dmparticlemasses;
  delete[] dmparticlecrtime;
  delete[] dmparticledyntime;
  delete[] dmparticlemetalfrac;
  delete[] dmparticleID;
}

/*------------------------- CosmologyParameters(char) --------------- 
 *
 *   Reads CosmologyHubbleConstantNow, CosmologyOmegaMatterNow, and
 *   CosmologyComovingBoxSize from the Enzo parameter file. Returns 1.
 *
 *-------------------------------------------------------------*/
int CosmologyParameters(char *filename, float *Hubble, float *OmegaMatterNow, float *boxsize) {
  if (debug)
    enzo::print(stdout, "in CosmologyParameters\n");

  FILE *file;
  char *line = new char[MAX_LINE_LENGTH];

  if (debug)
    enzo::print(stdout, "data file: {}\n", filename);

  file = fopen(filename, "r");
  if (file == NULL) {
    enzo::print(stderr, "Error opening file {}: exiting\n", filename);
    exit(1);
  }

  /* read through hierarchy file, counting # of grids
   lines that start with "Grid = " are the beginning of a new
   piece of grid info */
  while (fgets(line, MAX_LINE_LENGTH, file) != NULL) {
    if (strncmp(line, "CosmologyHubbleConstantNow", 26) == 0) {
      enzo::read_param(line, "CosmologyHubbleConstantNow", *(Hubble));
    }

    if (strncmp(line, "CosmologyOmegaMatterNow", 23) == 0) {
      enzo::read_param(line, "CosmologyOmegaMatterNow", *(OmegaMatterNow));
    }

    if (strncmp(line, "CosmologyComovingBoxSize", 24) == 0) {
      enzo::read_param(line, "CosmologyComovingBoxSize", *(boxsize));
    }
  }

  fclose(file);

  /* clean up dynamically allocated stuff */
  delete[] line;

  if (debug)
    enzo::print(stdout, "exiting CosmologyParameters\n");

  /* return # of grids */
  return 1;
}

/*------------------------- NumberOfGrids(char) --------------- 
 *
 *   Reads the hierarchy file and counts the number of grids.
 *   This will be used shortly thereafter to get all of the 
 *   grid info.
 *
 *-------------------------------------------------------------*/
int NumberOfGrids(char *hierfilename) {
  if (debug)
    enzo::print(stderr, "in NumberOfGrids\n");

  FILE *hierfile;
  char *line = new char[MAX_LINE_LENGTH];
  int numgrids = 0, npartthisgrid = 0;
  int starparttemp = 0;

  if (debug)
    enzo::print(stderr, "hierarchy file: {}\n", hierfilename);

  hierfile = fopen(hierfilename, "r");
  if (hierfile == NULL) {
    enzo::print(stderr, "Error opening file {}: exiting\n", hierfilename);
    exit(1);
  }

  /* read through hierarchy file, counting # of grids
   lines that start with "Grid = " are the beginning of a new
   piece of grid info */
  while (fgets(line, MAX_LINE_LENGTH, hierfile) != NULL) {
    if (strncmp(line, "Grid = ", 7) == 0)
      numgrids++;

    if (strncmp(line, "NumberOfParticles", 17) == 0) {
      if (enzo::read_param(line, "NumberOfParticles", npartthisgrid) == 1)
        total_number_particles += npartthisgrid;
    }

    if (strncmp(line, "NumberOfStarParticles", 21) == 0) {
      int starpart_this_grid = 0;
      if (enzo::read_param(line, "NumberOfStarParticles", starpart_this_grid) == 1)
        starparttemp += starpart_this_grid;
    }
  }

  if (nostars) {
    total_number_dm_particles = total_number_particles - starparttemp;
  }
  fclose(hierfile);

  if (debug)
    enzo::print(stderr, "NumberOfGrids:  there are {} grids\n", numgrids);

  /* clean up dynamically allocated stuff */
  delete[] line;

  if (debug)
    enzo::print(stderr, "exiting NumberOfGrids\n");

  /* return # of grids */
  return numgrids;
}

/*----------------- GetGridInfo(int,char) ------------------------
 *
 *   Reads through grid file and retrieves all important information -
 *   grid dimensions, bounds, level, and file name, and puts them all 
 *   into arrays which were allocated in main().
 *
 *---------------------------------------------------------------- */
int GetGridInfo(int numberofgrids, char *hierfilename) {
  if (debug)
    enzo::print(stderr, "in GetGridInfo\n");
  FILE *hierfile;
  char *line = new char[MAX_LINE_LENGTH];
  char *gfname = new char[MAX_LINE_LENGTH];
  int grid = 0, i;

  int griddimx = 0, griddimy = 0, griddimz = 0, gridsex = 0, gridsey = 0, gridsez = 0, grideex = 0,
      grideey = 0, grideez = 0, nbfields = 0;

  float fjunk;

  if (debug)
    enzo::print(stderr, "hierarchy file: {}\n", hierfilename);

  /* open hierarchy file */
  hierfile = fopen(hierfilename, "r");
  if (hierfile == NULL) {
    enzo::print(stderr, "Error opening hierarchy file {}\n", hierfilename);
    exit(EXIT_FAILURE);
  }

  /* read through hierarchy file, get grid info */
  while (fgets(line, MAX_LINE_LENGTH, hierfile) != NULL) {
    /* lines that start with "Grid =" indicate a new set of grid info */
    if (strncmp(line, "Grid = ", 7) == 0) {
      fgets(line, MAX_LINE_LENGTH, hierfile); /* junk line */
      fgets(line, MAX_LINE_LENGTH, hierfile); /* junk line */
      fgets(line, MAX_LINE_LENGTH, hierfile); /* grid dim */
      enzo::read_param_multi(line, "GridDimension", griddimx, griddimy, griddimz);
      fgets(line, MAX_LINE_LENGTH, hierfile); /* start index */
      enzo::read_param_multi(line, "GridStartIndex", gridsex, gridsey, gridsez);
      fgets(line, MAX_LINE_LENGTH, hierfile); /* end index */
      enzo::read_param_multi(line, "GridEndIndex", grideex, grideey, grideez);
      fgets(line, MAX_LINE_LENGTH, hierfile); /* left edge */
      enzo::read_param_multi(line, "GridLeftEdge", gridlex[grid], fjunk, fjunk);

      fgets(line, MAX_LINE_LENGTH, hierfile); /* right edge */
      enzo::read_param_multi(line, "GridRightEdge", gridrex[grid], fjunk, fjunk);

      for (i = 0; i < 3; i++)
        fgets(line, MAX_LINE_LENGTH, hierfile);
      enzo::read_param(line, "NumberOfBaryonFields", nbfields);

      if (nbfields == 0) {
        fgets(line, MAX_LINE_LENGTH, hierfile);
        enzo::read_param(line, "NumberOfParticles",
                         gridnump[grid]); /* number of particles on this grid */

        fgets(line, MAX_LINE_LENGTH, hierfile);
        enzo::read_param_str(line, "ParticleFileName", gridfilenames[grid], MAX_LINE_LENGTH);

        if (debug)
          enzo::print(stderr, "GetGridInfo:  No baryon fields!  {} {}\n", gridfilenames[grid],
                      gridnump[grid]);

      } else {
        /* "junk" lines */
        for (i = 0; i < 2; i++)
          fgets(line, MAX_LINE_LENGTH, hierfile);

        /* grid file name */
        enzo::read_param_str(line, "BaryonFileName", gridfilenames[grid], MAX_LINE_LENGTH);

        /* "junk" lines */
        for (i = 0; i < 5; i++)
          fgets(line, MAX_LINE_LENGTH, hierfile);

        enzo::read_param(line, "NumberOfParticles",
                         gridnump[grid]); /* number of particles on this grid */

        if (debug)
          enzo::print(stderr, "GetGridInfo: WITH baryon fields!  {} {}\n", gridfilenames[grid],
                      gridnump[grid]);
      }

      /* grid dims - buffers stripped */
      griddx[grid] = 1 + grideex - gridsex;

      grid++; /* increment grid number! */
    }
  }

  fclose(hierfile);

  /* clean up dynamically allocated stuff */
  delete[] line;
  delete[] gfname;

  if (debug)
    enzo::print(stderr, "exiting GetGridInfo\n");

  /* return code - number of grids! */
  return grid;
}

/*----------------- AddParticlesToArrays(int) ------------------------
 *
 *   Opens the grid HDF5 file (or /Grid{:08d} group when nopacked == 0),
 *   reads 64-bit positions, long particle_index, 32-bit particle_mass
 *   (scaled by grid cellvolume to convert density to mass), and optional
 *   star attributes (filled with -1.0f if absent), and appends them into
 *   the global particle arrays after asserting the particle count.
 *
 *---------------------------------------------------------------- */

int AddParticlesToArrays(int gridnum) {
  if (debug)
    enzo::print(stderr, "in AddParticlesToArrays {}\n", gridnum);

  /* are there no particles on this grid?  if not, exit! */
  if (gridnump[gridnum] == 0)
    return SUCCESS;

  /* we only need one of all of the following */
  hid_t file_id;
  hid_t mem_dsp_id, file_dsp_id;
  hid_t dsp_id;
  hid_t typ_id;

  hsize_t size;
  hsize_t dims[4];
  hsize_t xdims[4];
  hsize_t maxdims[4];

  herr_t h5_status;
  herr_t h5_error = -1;

  hid_t pposx_dset_id, pposy_dset_id, pposz_dset_id, pmass_dset_id, pcrtime_dset_id,
      pdyntime_dset_id, pmfrac_dset_id, pID_dset_id;

  int i, ndims;
  float *particle_mass_buffer, *particle_crtime_buffer, *particle_dyntime_buffer,
      *particle_mfrac_buffer;
  ;
  double *particle_posx_buffer, *particle_posy_buffer, *particle_posz_buffer;
  int numberofparticles;
  long *particle_ID_buffer;
  char groupname[20];
  hid_t group_id;

  float cellvolume, deltax;

  deltax = (gridrex[gridnum] - gridlex[gridnum]) / ((float)griddx[gridnum]);

  cellvolume = deltax * deltax * deltax;

  if (debug)
    enzo::print(stderr, "GridFoo:  {:f} {:f} {} {:e} {:e}\n", gridlex[gridnum], gridrex[gridnum],
                griddx[gridnum], deltax, cellvolume);

  /* open file - only once */
  if (debug)
    enzo::print(stderr, "AddParticlesToArrays {} {}\n", gridfilenames[gridnum], gridnump[gridnum]);

  auto check_h5 = [&](bool ok, const char *what, int line_no) {
    if (!ok) {
      enzo::print(stderr, "{}:{} ERROR in AddParticlesToArrays (grid={}): {}\n", __FILE__, line_no,
                  gridnum, what);
      exit(EXIT_FAILURE);
    }
  };

  file_id = H5Fopen(gridfilenames[gridnum], H5F_ACC_RDONLY, H5P_DEFAULT);
  if (file_id == h5_error) {
    enzo::print(stderr, "{}:{} ERROR OPENING HDF5 FILE [{}]: EXITING\n", __FILE__, __LINE__,
                gridfilenames[gridnum]);
    exit(EXIT_FAILURE);
  }

  /* open group in packed AMR file if nopacked = 0 */
  if (nopacked == 0) {
    enzo::format_to_buf(groupname, "/Grid{:08d}", gridnum + 1);
    group_id = H5Gopen(file_id, groupname);
    check_h5(group_id != h5_error, "H5Gopen grid group", __LINE__);
  } else {
    group_id = file_id;
  }

  /*------------------------------ NOTE -------------------------------
    The particle position stuff is 64 bit, whereas the creation time and
    particle masses are 32 bit.  Get particle positions and then go back and
    get the creation time and particle mass info.  */

  /* get particle positions - 64 bit! */
  pposx_dset_id = H5Dopen(group_id, "particle_position_x");
  check_h5(pposx_dset_id != h5_error, "H5Dopen particle_position_x", __LINE__);

  pposy_dset_id = H5Dopen(group_id, "particle_position_y");
  check_h5(pposy_dset_id != h5_error, "H5Dopen particle_position_y", __LINE__);

  pposz_dset_id = H5Dopen(group_id, "particle_position_z");
  check_h5(pposz_dset_id != h5_error, "H5Dopen particle_position_z", __LINE__);

  pID_dset_id = H5Dopen(group_id, "particle_index");
  check_h5(pID_dset_id != h5_error, "H5Dopen particle_index", __LINE__);

  /* open particle pos x dataspace (to get dimensions) */
  dsp_id = H5Dget_space(pposx_dset_id);
  check_h5(dsp_id != h5_error, "H5Dget_space particle_position_x", __LINE__);

  /* get data type (only once!) */
  typ_id = H5Dget_type(pposx_dset_id);
  check_h5(typ_id != h5_error, "H5Dget_type particle_position_x", __LINE__);

  /* get dimensional information from dataspace (only once) */
  ndims = H5Sget_simple_extent_dims(dsp_id, xdims, maxdims);

  /* from the dimensional information, calculate the size of the buffer.
   only once! */
  size = 1;
  if (debug)
    enzo::print(stderr, "Ndims {}\n", ndims);
  for (i = 0; i < ndims; i++) {
    dims[i] = xdims[i];
    size = size * dims[i];
    if (debug)
      enzo::print(stderr, " Dim {}\n", (int)xdims[i]);
  }
  if (debug)
    enzo::print(stderr, "Size {}\n", (int)size);

  file_dsp_id = H5Screate_simple(ndims, dims, NULL);
  check_h5(file_dsp_id != h5_error, "H5Screate_simple file_dsp_id", __LINE__);

  mem_dsp_id = H5Screate_simple(1, &size, NULL);
  check_h5(mem_dsp_id != h5_error, "H5Screate_simple mem_dsp_id", __LINE__);

  if (debug)
    enzo::print(stderr, "(3)\n");
  particle_posx_buffer = new double[(int)size];
  particle_posy_buffer = new double[(int)size];
  particle_posz_buffer = new double[(int)size];
  particle_ID_buffer = new long[(int)size];

  /* read particle position x field into an array */
  h5_status = H5Dread(pposx_dset_id, H5T_NATIVE_DOUBLE, mem_dsp_id, file_dsp_id, H5P_DEFAULT,
                      particle_posx_buffer);
  if (debug)
    enzo::print(stderr, "float read status {} for particle pos x field\n", (int)h5_status);
  check_h5(h5_status != h5_error, "H5Dread particle_position_x", __LINE__);

  /* read particle position y field into an array */
  h5_status = H5Dread(pposy_dset_id, H5T_NATIVE_DOUBLE, mem_dsp_id, file_dsp_id, H5P_DEFAULT,
                      particle_posy_buffer);
  if (debug)
    enzo::print(stderr, "float read status {} for particle pos y field\n", (int)h5_status);
  check_h5(h5_status != h5_error, "H5Dread particle_position_y", __LINE__);

  /* read particle position z field into an array */
  h5_status = H5Dread(pposz_dset_id, H5T_NATIVE_DOUBLE, mem_dsp_id, file_dsp_id, H5P_DEFAULT,
                      particle_posz_buffer);
  if (debug)
    enzo::print(stderr, "float read status {} for particle pos z field\n", (int)h5_status);
  check_h5(h5_status != h5_error, "H5Dread particle_position_z", __LINE__);

  /* read particle ID field into an array */
  h5_status = H5Dread(pID_dset_id, H5T_NATIVE_LONG, mem_dsp_id, file_dsp_id, H5P_DEFAULT,
                      particle_ID_buffer);
  if (debug)
    enzo::print(stderr, "int read status {} for particle index field\n", (int)h5_status);
  check_h5(h5_status != h5_error, "H5Dread particle_index", __LINE__);

  /* close hdf5 file, doing appropriate error checking */
  h5_status = H5Sclose(dsp_id);
  check_h5(h5_status != h5_error, "H5Sclose dsp_id", __LINE__);

  h5_status = H5Tclose(typ_id);
  check_h5(h5_status != h5_error, "H5Tclose typ_id", __LINE__);

  h5_status = H5Sclose(mem_dsp_id);
  check_h5(h5_status != h5_error, "H5Sclose mem_dsp_id", __LINE__);

  h5_status = H5Sclose(file_dsp_id);
  check_h5(h5_status != h5_error, "H5Sclose file_dsp_id", __LINE__);

  /* close all position datasets */
  h5_status = H5Dclose(pposx_dset_id);
  check_h5(h5_status != h5_error, "H5Dclose pposx_dset_id", __LINE__);

  h5_status = H5Dclose(pposy_dset_id);
  check_h5(h5_status != h5_error, "H5Dclose pposy_dset_id", __LINE__);

  h5_status = H5Dclose(pposz_dset_id);
  check_h5(h5_status != h5_error, "H5Dclose pposz_dset_id", __LINE__);

  h5_status = H5Dclose(pID_dset_id);
  check_h5(h5_status != h5_error, "H5Dclose pID_dset_id", __LINE__);

  /* ------------------ get particle mass and creation time info */

  pmass_dset_id = H5Dopen(group_id, "particle_mass");
  check_h5(pmass_dset_id != h5_error, "H5Dopen particle_mass", __LINE__);

  H5E_BEGIN_TRY {
    pcrtime_dset_id = H5Dopen(group_id, "creation_time");
    pdyntime_dset_id = H5Dopen(group_id, "dynamical_time");
    pmfrac_dset_id = H5Dopen(group_id, "metallicity_fraction");
  }
  H5E_END_TRY;

  /* open particle mass dataspace (to get dimensions) */
  /* only once! */
  dsp_id = H5Dget_space(pmass_dset_id);
  check_h5(dsp_id != h5_error, "H5Dget_space particle_mass", __LINE__);

  /* get data type (only once!) */
  typ_id = H5Dget_type(pmass_dset_id);
  check_h5(typ_id != h5_error, "H5Dget_type particle_mass", __LINE__);

  /* get dimensional information from dataspace (only once) */
  ndims = H5Sget_simple_extent_dims(dsp_id, xdims, maxdims);

  /* from the dimensional information, calculate the size of the buffer.
   only once! */
  size = 1;
  if (debug)
    enzo::print(stderr, "Ndims {}\n", ndims);
  for (i = 0; i < ndims; i++) {
    dims[i] = xdims[i];
    size = size * dims[i];
    if (debug)
      enzo::print(stderr, " Dim {}\n", (int)xdims[i]);
  }
  if (debug)
    enzo::print(stderr, "Size {}\n", (int)size);

  file_dsp_id = H5Screate_simple(ndims, dims, NULL);
  check_h5(file_dsp_id != h5_error, "H5Screate_simple mass file_dsp_id", __LINE__);

  mem_dsp_id = H5Screate_simple(1, &size, NULL);
  check_h5(mem_dsp_id != h5_error, "H5Screate_simple mass mem_dsp_id", __LINE__);

  particle_mass_buffer = new float[(int)size];
  particle_crtime_buffer = new float[(int)size];
  particle_dyntime_buffer = new float[(int)size];
  particle_mfrac_buffer = new float[(int)size];

  /* read particle mass field into an array */
  h5_status = H5Dread(pmass_dset_id, H5T_NATIVE_FLOAT, mem_dsp_id, file_dsp_id, H5P_DEFAULT,
                      particle_mass_buffer);
  if (debug)
    enzo::print(stderr, "float read status {} for particle mass field\n", (int)h5_status);
  check_h5(h5_status != h5_error, "H5Dread particle_mass", __LINE__);

  /* read optional star particle attribute datasets, filling sentinel defaults when absent */
  auto read_optional_float = [&](hid_t dset_id, float *buf, const char *name, float fallback) {
    if (dset_id != h5_error) {
      herr_t st = H5Dread(dset_id, H5T_NATIVE_FLOAT, mem_dsp_id, file_dsp_id, H5P_DEFAULT, buf);
      if (debug)
        enzo::print(stderr, "float read status {} for {} field\n", (int)st, name);
      check_h5(st != h5_error, name, __LINE__);
      check_h5(H5Dclose(dset_id) != h5_error, name, __LINE__);
    } else {
      for (int idx = 0; idx < (int)size; ++idx) {
        buf[idx] = fallback;
      }
    }
  };
  read_optional_float(pcrtime_dset_id, particle_crtime_buffer, "creation_time", -1.0f);
  read_optional_float(pdyntime_dset_id, particle_dyntime_buffer, "dynamical_time", -1.0f);
  read_optional_float(pmfrac_dset_id, particle_mfrac_buffer, "metallicity_fraction", -1.0f);

  /* close hdf5 data, doing appropriate error checking */
  h5_status = H5Sclose(dsp_id);
  check_h5(h5_status != h5_error, "H5Sclose mass dsp_id", __LINE__);

  h5_status = H5Tclose(typ_id);
  check_h5(h5_status != h5_error, "H5Tclose mass typ_id", __LINE__);

  h5_status = H5Sclose(mem_dsp_id);
  check_h5(h5_status != h5_error, "H5Sclose mass mem_dsp_id", __LINE__);

  h5_status = H5Sclose(file_dsp_id);
  check_h5(h5_status != h5_error, "H5Sclose mass file_dsp_id", __LINE__);

  h5_status = H5Dclose(pmass_dset_id);
  check_h5(h5_status != h5_error, "H5Dclose pmass_dset_id", __LINE__);

  /* close group if using packed data*/
  if (nopacked == 0) {
    h5_status = H5Gclose(group_id);
    check_h5(h5_status != h5_error, "H5Gclose group_id", __LINE__);
  }

  /* close file */
  h5_status = H5Fclose(file_id);
  check_h5(h5_status != h5_error, "H5Fclose file_id", __LINE__);

  numberofparticles = ((int)size);

  if (numberofparticles != gridnump[gridnum]) {
    enzo::print(stderr, "{}:{} ERROR particle count mismatch on grid {}: {} != {}\n", __FILE__,
                __LINE__, gridnum, numberofparticles, gridnump[gridnum]);
    exit(EXIT_FAILURE);
  }

  for (i = 0; i < numberofparticles; i++) {
    /*  for(i=array_position; i<array_position+numberofparticles; i++){ */
    if (array_position >= total_number_particles) {
      enzo::print(stderr, "HEY KIDS!  TOTAL NUM PARTICLES EXCEEDED ({})!\n\n",
                  total_number_particles);
      exit(EXIT_FAILURE);
    }

    xpositions[array_position] = (double)particle_posx_buffer[i];
    ypositions[array_position] = (double)particle_posy_buffer[i];
    zpositions[array_position] = (double)particle_posz_buffer[i];
    particlemasses[array_position] = particle_mass_buffer[i] * cellvolume;
    particlecrtime[array_position] = particle_crtime_buffer[i];
    particledyntime[array_position] = particle_dyntime_buffer[i];
    particlemetalfrac[array_position] = particle_mfrac_buffer[i];
    particleID[array_position] = particle_ID_buffer[i];

    array_position++;
    particle_count++;
  }

  /* clean up arrays! */
  delete[] particle_posx_buffer;
  delete[] particle_posy_buffer;
  delete[] particle_posz_buffer;
  delete[] particle_mass_buffer;
  delete[] particle_crtime_buffer;
  delete[] particle_dyntime_buffer;
  delete[] particle_mfrac_buffer;
  delete[] particle_ID_buffer;

  if (debug)
    enzo::print(stderr, "exiting AddParticlesToArrays\n");
  return SUCCESS;
}
