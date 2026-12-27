/***********************************************************************
/
/  GRID CLASS (INITIALIZE THE GRID FOR A COLLAPSE TEST)
/
/  written by: Xinyu Li
/  date:       May, 2019
/  modified1:
/
/  PURPOSE: set up problem to collapse a FDM halo
/
/  RETURNS: FAIL or SUCCESS
/
************************************************************************/
#ifdef USE_MPI
#include "mpi.h"
#ifdef USE_MPE
#include "mpe.h"
#endif /* USE_MPE */
#endif /* USE_MPI */

#include <hdf5.h>
#include <stdio.h>
#include <string.h>
#include <stdlib.h>
#include <math.h>

#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "fortran.def"
#include "flowdefs.h"
#include "error.h"
#include "CosmologyParameters.h"
#include "EnzoProblemInitHelpers.h"
#include "InitsReadFile.h"

void my_exit(int status);

#ifdef PROTO /* Remove troublesome HDF PROTO declaration. */
#undef PROTO
#endif

#define READFILE ReadFile

/*
 * Purpose: Initializes a Fuzzy Dark Matter (FDM) halo collapse grid from HDF5 density and
 *   complex wavefunction (RePsi, ImPsi) files, with optional dark matter tracer particles.
 *
 * Physics & Discretization: Loads FDM density and real/imaginary wavefunction slabs into
 *   BaryonField (code units) using parallel root-grid slab offsets when ParallelRootGridIO is
 *   active. When FDMUseParticles > 0, samples 1000 dark matter particles uniformly in volume
 *   inside a 200 pc sphere (cluster_radius = 200 * 3e18 / LengthUnits) centered at (0.5, 0.5, 0.5).
 *
 * Algorithm Steps:
 *   Step 1: Open optional per-rank TSlog diagnostics and determine ReadData and HDF5 offsets.
 *   Step 2: Register FDM collapse baryon/wavefunction fields and set SubgridsAreStatic.
 *   Step 3: On the owning rank, allocate grids and read FDM density, RePsi, and ImPsi files.
 *   Step 4: Sync OldTime, query code-to-CGS units, and compute cosmological expansion factor.
 *   Step 5: If FDMUseParticles > 0, populate 1000 dark matter particles within cluster_radius.
 *
 * Residency & Invariants: Field schema and unit/cosmology setup run on all MPI ranks; HDF5 slab
 *   reads and particle allocation execute only where ProcessorNumber == MyProcessorNumber
 *   (non-owning ranks only set an active-cell particle count estimate when FDMUseParticles > 0).
 */
int grid::ParallelFDMCollapseInitializeGrid(char *FDMCollapseRePsiName, char *FDMCollapseImPsiName,
                                            char *FDMCollapseAbsBdName, int FDMUseParticles,
                                            Real FDMParticleMeanDensity,
                                            int FDMCollapseSubgridsAreStatic, int TotalRefinement) {
  // Step 1: Open optional per-rank TSlog diagnostics and determine ReadData and HDF5 offsets.
  int dim;

  Real *tempbuffer = NULL;

  FILE *log_fptr;

#ifdef IO_LOG
  int io_log = 1;
#else
  int io_log = 0;
#endif

  char pid[MAX_TASK_TAG_SIZE];
  enzo::format_to_buf(pid, "{:04d}", MyProcessorNumber);

  char *logname = new char[MAX_NAME_LENGTH];
  enzo::copy_str(logname, MAX_NAME_LENGTH, "TSlog.");
  enzo::append_str(logname, MAX_NAME_LENGTH, pid);

  if (io_log) {
    log_fptr = fopen(logname, "a");
    enzo::print(log_fptr, "\n");
    enzo::print(log_fptr, "TSIG ParallelRootGridIO = {}\n", ParallelRootGridIO);
    enzo::print(log_fptr, "Processor {}, Target processor {}\n", MyProcessorNumber,
                ProcessorNumber);
    enzo::print(log_fptr, "TotalRefinement = {}\n", TotalRefinement);
  }

  /* Determine if the data should be loaded in or not. */

  int ReadData = TRUE, Offset[] = {0, 0, 0};

  if (ParallelRootGridIO == TRUE && TotalRefinement == 1)
    ReadData = FALSE;

  if (io_log)
    enzo::print(log_fptr, "ReadData = {}\n", ReadData);

  /* Calculate buffer Offset (same as Grid unless doing ParallelRootGridIO
     (TotalRefinement = -1 if used as a signal that we should really load
     in the data regardless of the value of ParallelRootGridIO). */

  if (ParallelRootGridIO == TRUE && TotalRefinement == -1)
    for (dim = 0; dim < GridRank; dim++)
      Offset[dim] = enzo::nint((GridLeftEdge[dim] - DomainLeftEdge[dim]) / CellWidth[dim][0]);

  // Step 2: Register FDM collapse baryon/wavefunction fields and set SubgridsAreStatic.

  this->ApplyFieldSchema(enzo::init::BuildFDMCollapseFieldSchema(GridRank));

  SubgridsAreStatic = FDMCollapseSubgridsAreStatic;

  if (ProcessorNumber == MyProcessorNumber) {
    // Step 3: On the owning rank, allocate grids and read FDM density, RePsi, and ImPsi files.

    if (NumberOfBaryonFields > 0) {
      int DensNum = -1, GENum = -1, Vel1Num = -1, Vel2Num = -1, Vel3Num = -1, TENum = -1,
          B1Num = -1, B2Num = -1, B3Num = -1, PhiNum = -1;
      IdentifyPhysicalQuantities(DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum, B1Num, B2Num,
                                 B3Num, PhiNum);

      int RePsiNum = -1, ImPsiNum = -1;

      RePsiNum = FindField(RePsi, FieldType, NumberOfBaryonFields);
      ImPsiNum = FindField(ImPsi, FieldType, NumberOfBaryonFields);

      /* Determine the size of the fields. */

      int size = 1;
      for (dim = 0; dim < GridRank; dim++)
        size *= GridDimension[dim];

      /* Allocate space for the fields (zero-initialized; unit density default). */

      if (ReadData == TRUE) {
        this->AllocateBaryonSlab(NumberOfBaryonFields, size, true);
        if (FDMCollapseAbsBdName == NULL) {
          for (int i = 0; i < size; i++) {
            BaryonField[0][i] = Real(1.0);
          }
        }
      }

      if (FDMCollapseAbsBdName != NULL && ReadData) {
        if (ReadFile(FDMCollapseAbsBdName, GridRank, GridDimension, GridStartIndex, GridEndIndex,
                     Offset, BaryonField[0], &tempbuffer, 0, 1) == FAIL) {
          ENZO_FAIL("Error reading density field.\n");
        }
      }

      if (FDMCollapseRePsiName != NULL && ReadData) {
        if (ReadFile(FDMCollapseRePsiName, GridRank, GridDimension, GridStartIndex, GridEndIndex,
                     Offset, BaryonField[RePsiNum], &tempbuffer, 0, 1) == FAIL) {
          ENZO_FAIL("Error reading real part of wave function.\n");
        }
      }

      if (FDMCollapseImPsiName != NULL && ReadData) {
        if (ReadFile(FDMCollapseImPsiName, GridRank, GridDimension, GridStartIndex, GridEndIndex,
                     Offset, BaryonField[ImPsiNum], &tempbuffer, 0, 1) == FAIL) {
          ENZO_FAIL("Error reading imaginary part of wave function.\n");
        }
      }

    }  // end: if (NumberOfBaryonFields > 0)
  }  // end: if (ProcessorNumber == MyProcessorNumber)
  OldTime = Time;

  if (io_log)
    fclose(log_fptr);

  // Step 4: Sync OldTime, query code-to-CGS units, and compute cosmological expansion factor.
  Real DensityUnits, LengthUnits, TemperatureUnits, TimeUnits, VelocityUnits;

  FLOAT a, dadt;
  GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits, Time);
  if (ComovingCoordinates) {
    CosmologyComputeExpansionFactor(Time, &a, &dadt);
  } else {
    HubbleConstantNow = 1.0;
    OmegaMatterNow = 1.0;
    a = 1.0;
  }

  // Step 5: If FDMUseParticles > 0, populate 1000 dark matter particles within cluster_radius.
  int CollapseTestParticleCount = 0;
  int SetupLoopCount, npart = 0;
  int ParticleCount = 0;
  double r, theta, phi;
  double cluster_radius = 200 * 3e18 / LengthUnits;

  if (FDMUseParticles > 0) {
    if (ProcessorNumber != MyProcessorNumber) {
      NumberOfParticles = (FDMUseParticles > 0) ? 1 : 0;
      for (dim = 0; dim < GridRank; dim++)
        NumberOfParticles *= (GridEndIndex[dim] - GridStartIndex[dim] + 1);
      return SUCCESS;
    }

    enzo::print(stdout, "FDMCollapse: initialize particles on processor {} \n", MyProcessorNumber);
    for (SetupLoopCount = 0; SetupLoopCount < 1 + enzo::min(FDMUseParticles, 1); SetupLoopCount++) {
      if (SetupLoopCount > 0) {
        /* If particles already exist (coarse particles), then delete. */
        if (NumberOfParticles > 0)
          this->DeleteParticles();
        /* Use count from previous loop to set particle number. */
        NumberOfParticles = npart;
        npart = 0;
        /* Allocate space. */
        this->AllocateNewParticles(NumberOfParticles);
        /* Particle values will be set below. */
      }
      // set some test particles
      ParticleCount = 1000;

      // set many particles
      while (ParticleCount > 0) {
        if (SetupLoopCount > 0) {
          ParticleMass[npart] = FDMParticleMeanDensity;
          ParticleNumber[npart] = CollapseTestParticleCount++;
          ParticleType[npart] = PARTICLE_TYPE_DARK_MATTER;
          // Set random position within cell.
          theta = acos(2 * (FLOAT(rand()) / FLOAT(RAND_MAX) - 0.5));
          phi = 2 * M_PI * (FLOAT(rand()) / FLOAT(RAND_MAX));
          r = cluster_radius * enzo::pow(FLOAT(rand()) / FLOAT(RAND_MAX), 1. / 3.);
          ParticlePosition[0][npart] = 0.5 + r * sin(theta) * cos(phi);
          ParticlePosition[1][npart] = 0.5 + r * sin(theta) * sin(phi);
          ParticlePosition[2][npart] = 0.5 + r * cos(theta);
          ParticleVelocity[0][npart] = 0.0;  //-2.5e6/(LengthUnits/TimeUnits)*sin(theta);
          ParticleVelocity[1][npart] = 0.0;  //2.0e6 /(LengthUnits/TimeUnits);//*cos(theta);
          ParticleVelocity[2][npart] = 0.0;
        }
        ParticleCount--;
        npart++;
      }

      // set particles following the FDM density
      /*
    for (k = 0; k < GridDimension[2]; k++)
    for (j = 0; j < GridDimension[1]; j++)
    for (i = 0; i < GridDimension[0]; i++) {
	  // Compute position 
    	  x = CellLeftEdge[0][i] + 0.5*CellWidth[0][i];
	    if (GridRank > 1)
	      y = CellLeftEdge[1][j] + 0.5*CellWidth[1][j];
	    if (GridRank > 2)
	      z = CellLeftEdge[2][k] + 0.5*CellWidth[2][k];
      
      if (i >= GridStartIndex[0] && i <= GridEndIndex[0] &&
		  j >= GridStartIndex[1] && j <= GridEndIndex[1] &&
		  k >= GridStartIndex[2] && k <= GridEndIndex[2]  ) {
	      ind = GRIDINDEX_NOGHOST(i,j,k);
          indxp = GRIDINDEX_NOGHOST(i+1,j,k);
          indxn = GRIDINDEX_NOGHOST(i-1,j,k); 
          if (GridRank>1){
            indyp = GRIDINDEX_NOGHOST(i,j+1,k);
            indyn = GRIDINDEX_NOGHOST(i,j-1,k); 
          }
          if (GridRank>2){
            indzp = GRIDINDEX_NOGHOST(i,j,k+1);
            indzn = GRIDINDEX_NOGHOST(i,j,k-1);
          }
		  //printf("%" ISYM " %" ISYM " %" ISYM " %" ISYM " \n",size, i,j,k);
          //printf("x,y,z %f %f %f \n",x,y,z);
          //printf("%" ISYM " %" ISYM " %" ISYM " \n",ind,indxp,indxn);

		  ParticleCount += int(BaryonField[FDMDensNum][ind]/ParticleMeanDensity);
	      
		  while (ParticleCount > 1) {
		      if (SetupLoopCount > 0) {
		        ParticleMass[npart] = ParticleMeanDensity;
		        ParticleNumber[npart] = CollapseTestParticleCount++;
		        ParticleType[npart] = PARTICLE_TYPE_DARK_MATTER;

		  // Set random position within cell.
      		    ParticlePosition[0][npart] = x + CellWidth[0][0]*(FLOAT(rand())/FLOAT(RAND_MAX) - 0.5);
		        ParticlePosition[1][npart] = y + CellWidth[1][0]*(FLOAT(rand())/FLOAT(RAND_MAX) - 0.5);
		        ParticlePosition[2][npart] = z + CellWidth[2][0]*(FLOAT(rand())/FLOAT(RAND_MAX) - 0.5);

		  // Set bulk velocity.
          // vx
            vx = (BaryonField[RePsiNum][ind]*(BaryonField[ImPsiNum][indxp]-BaryonField[ImPsiNum][indxn])
                  - BaryonField[ImPsiNum][ind]*(BaryonField[RePsiNum][indxp]-BaryonField[RePsiNum][indxn]))
                  *hmcoef/BaryonField[FDMDensNum][ind]/(2*CellWidth[0][i]);
            //vx = max(vx,10);
            ParticleVelocity[0][npart] = vx;
            //printf("vx %f \n",vx);
            if (GridRank>1){
              vy = (BaryonField[RePsiNum][ind]*(BaryonField[ImPsiNum][indyp]-BaryonField[ImPsiNum][indyn])
                  - BaryonField[ImPsiNum][ind]*(BaryonField[RePsiNum][indyp]-BaryonField[RePsiNum][indyn]))
                  *hmcoef/BaryonField[FDMDensNum][ind]/(2*CellWidth[1][j]);
              //vy = max(vy,10);
              ParticleVelocity[1][npart] = vy;
              //printf("vy %f \n",vy);
            }
            if (GridRank>2){
              vz = (BaryonField[RePsiNum][ind]*(BaryonField[ImPsiNum][indzp]-BaryonField[ImPsiNum][indzn])
                  - BaryonField[ImPsiNum][ind]*(BaryonField[RePsiNum][indzp]-BaryonField[RePsiNum][indzn]))
                  *hmcoef/BaryonField[FDMDensNum][ind]/(2*CellWidth[2][k]);
              //vz = max(vz,10);
              ParticleVelocity[2][npart] = vz;
              //printf("vz %f \n",vz);
            }
           } 
          npart++;
	      ParticleCount -= 1.0;
        }// end while
      }
      }// end for loop over grid */
    }  // end loop SetupLoopCount
    NumberOfParticles = npart;
    enzo::print("FDMCollapseInitialize: Number of Particles = {} on Processor {}\n",
                NumberOfParticles, MyProcessorNumber);

    // turn off quantum pressure, do a pure CDM sim
    // QuantumPressure = 0;
  }
  return SUCCESS;
}
