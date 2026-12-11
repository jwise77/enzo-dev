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

void my_exit(Eint status);

#ifdef PROTO /* Remove troublesome HDF PROTO declaration. */
#undef PROTO
#endif

/********************* PROTOTYPES *********************/
Eint ReadFile(const char *name, Eint Rank, Eint Dims[], Eint StartIndex[], Eint EndIndex[],
              Eint BufferOffset[], Real *buffer, enzo::InitsReal **tempbuffer, Eint Part,
              Eint Npart);

Eint ReadIntFile(char *name, Eint Rank, Eint Dims[], Eint StartIndex[], Eint EndIndex[],
                 Eint BufferOffset[], Eint *buffer, Eint **tempbuffer, Eint Part, Eint Npart);

void ReadAttribute(hid_t dset_id, Eint *Attribute, const char *AttributeName, FILE *log_fptr,
                   Eint io_log);
Eint ReadAttr(char *Fname, Eint *Rank, Eint Dims[], Eint *NSeg, Eint *LSeg, FILE *log_fptr);

Eint GetUnits(Real *DensityUnits, Real *LengthUnits, Real *TemperatureUnits, Real *TimeUnits,
              Real *VelocityUnits, FLOAT Time);
Eint CosmologyComputeExpansionFactor(FLOAT time, FLOAT *a, FLOAT *dadt);

/*******************************************************/
#define READFILE ReadFile

Eint grid::ParallelFDMCollapseInitializeGrid(char *FDMCollapseRePsiName, char *FDMCollapseImPsiName,
                                             char *FDMCollapseAbsBdName, Eint FDMUseParticles,
                                             Real FDMParticleMeanDensity,
                                             Eint FDMCollapseSubgridsAreStatic,
                                             Eint TotalRefinement) {
  /* declarations */
  Eint dim;

  enzo::InitsReal *tempbuffer = NULL;

  FILE *log_fptr;

#ifdef IO_LOG
  Eint io_log = 1;
#else
  Eint io_log = 0;
#endif

  char pid[MAX_TASK_TAG_SIZE];
  enzo::format_to_buf(pid, "{:04d}", MyProcessorNumber);

  char *logname = new char[MAX_NAME_LENGTH];
  strcpy(logname, "TSlog.");
  strcat(logname, pid);

  if (io_log) {
    log_fptr = fopen(logname, "a");
    enzo::print(log_fptr, "\n");
    enzo::print(log_fptr, "TSIG ParallelRootGridIO = {}\n", ParallelRootGridIO);
    enzo::print(log_fptr, "Processor {}, Target processor {}\n", MyProcessorNumber,
                ProcessorNumber);
    enzo::print(log_fptr, "TotalRefinement = {}\n", TotalRefinement);
  }

  /* Determine if the data should be loaded in or not. */

  Eint ReadData = TRUE, Offset[] = {0, 0, 0};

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

  /* create fields */

  NumberOfBaryonFields = 0;
  FieldType[NumberOfBaryonFields++] = Density;
  FieldType[NumberOfBaryonFields++] = TotalEnergy;

  FieldType[NumberOfBaryonFields++] = Velocity1;
  if (GridRank > 1)
    FieldType[NumberOfBaryonFields++] = Velocity2;
  if (GridRank > 2)
    FieldType[NumberOfBaryonFields++] = Velocity3;

  FieldType[NumberOfBaryonFields++] = RePsi;
  FieldType[NumberOfBaryonFields++] = ImPsi;
  FieldType[NumberOfBaryonFields++] = FDMDensity;

  //printf("%" ISYM " \n", NumberOfBaryonFields);
  if (WritePotential)
    FieldType[NumberOfBaryonFields++] = GravPotential;

  /* Set the subgrid static flag. */

  SubgridsAreStatic = FDMCollapseSubgridsAreStatic;

  if (ProcessorNumber == MyProcessorNumber) {
    /* Skip following if NumberOfBaryonFields == 0. */

    if (NumberOfBaryonFields > 0) {
      Eint DensNum = -1, GENum = -1, Vel1Num = -1, Vel2Num = -1, Vel3Num = -1, TENum = -1,
           B1Num = -1, B2Num = -1, B3Num = -1, PhiNum = -1;
      IdentifyPhysicalQuantities(DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum, B1Num, B2Num,
                                 B3Num, PhiNum);

      Eint RePsiNum = -1, ImPsiNum = -1;

      RePsiNum = FindField(RePsi, FieldType, NumberOfBaryonFields);
      ImPsiNum = FindField(ImPsi, FieldType, NumberOfBaryonFields);

      /* Determine the size of the fields. */

      for (dim = 0; dim < GridRank; dim++)

        /* Allocate space for the fields. */

        if (ReadData == TRUE) {
          this->AllocateGrids();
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

  /* Set various units. */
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

  // If use particle, initial particles according to the FDM values and turn off QuantumPressure
  Eint CollapseTestParticleCount = 0;
  Eint SetupLoopCount, npart = 0;
  Eint ParticleCount = 0;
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
