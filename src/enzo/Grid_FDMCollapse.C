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

#include <stdio.h>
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
#include "phys_constants.h"
#include "CosmologyParameters.h"
#include "EnzoProblemInitHelpers.h"
#include "InitsReadFile.h"

#define NTHETA 1000
#define NR 1000

#define READFILE ReadFile

// Initialize a fuzzy dark matter (FDM) halo collapse grid from external code-unit
// wavefunction files (GridRePsi, GridImPsi, and optional absorbing GridDensity) and
// optionally seed 10,000 test dark matter particles of mass ParticleMeanDensity within
// a 1 kpc central box. Reads fields on entry; particle allocation and setup run only on
// the owning rank (MyProcessorNumber == ProcessorNumber), while non-owning ranks set
// NumberOfParticles from the active cell count.
int grid::FDMCollapseInitializeGrid(int UseParticles, Real ParticleMeanDensity) {
  if (MyProcessorNumber == ProcessorNumber) {
    this->RequireOnHost(enzo::target::kBaryons | enzo::target::kParticles,
                        enzo::target::AccessMode::kReadWrite);
  }
  /* declarations */

  int dim, i, size;
  int RePsiNum, ImPsiNum, FDMDensNum;

  /* create fields */

  const enzo::init::FieldSchema schema = enzo::init::BuildFDMCollapseFieldSchema(GridRank);
  this->ApplyFieldSchema(schema);
  RePsiNum = schema.find_or_zero(RePsi);
  ImPsiNum = schema.find_or_zero(ImPsi);
  FDMDensNum = schema.find_or_zero(FDMDensity);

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

  // Determine the size of the fields

  size = 1;

  for (dim = 0; dim < GridRank; dim++)
    size *= GridDimension[dim];
  int Offset[] = {0, 0, 0};
  Real *tempbuffer = NULL;

  // Allocate Fields (zero-initialized; default unit density when not reading absorbing boundary)
  this->AllocateBaryonSlab(NumberOfBaryonFields, size, true);
  if (!FDMCollapseAbsorbingBoundary) {
    for (i = 0; i < size; i++) {
      BaryonField[0][i] = Real(1.0);
    }
  }

  if (FDMCollapseAbsorbingBoundary) {
    // Read Density, use it as the absorption coefficient on the boundary
    if (READFILE("GridDensity", GridRank, GridDimension, GridStartIndex, GridEndIndex, Offset,
                 BaryonField[0], &tempbuffer, 0, 1) == FAIL) {
      ENZO_FAIL("Error reading density.\n");
    }
  }

  // Read wavefunction
  if (READFILE("GridRePsi", GridRank, GridDimension, GridStartIndex, GridEndIndex, Offset,
               BaryonField[RePsiNum], &tempbuffer, 0, 1) == FAIL) {
    ENZO_FAIL("Error reading real part of wave function.\n");
  }

  if (READFILE("GridImPsi", GridRank, GridDimension, GridStartIndex, GridEndIndex, Offset,
               BaryonField[ImPsiNum], &tempbuffer, 0, 1) == FAIL) {
    ENZO_FAIL("Error reading imaginary part of wave function.\n");
  }
  for (i = 0; i < size; i++) {
    BaryonField[FDMDensNum][i] = BaryonField[RePsiNum][i] * BaryonField[RePsiNum][i] +
                                 BaryonField[ImPsiNum][i] * BaryonField[ImPsiNum][i];
  }
  // }

  // If use particle, initial particles according to the FDM values and turn off QuantumPressure
  int CollapseTestParticleCount = 0;
  int SetupLoopCount, npart = 0;
  int ParticleCount = 0;
  double cluster_size = kpc_cm / LengthUnits;

  if (UseParticles > 0) {
    if (ProcessorNumber != MyProcessorNumber) {
      NumberOfParticles = (UseParticles > 0) ? 1 : 0;
      for (dim = 0; dim < GridRank; dim++)
        NumberOfParticles *= (GridEndIndex[dim] - GridStartIndex[dim] + 1);
      return SUCCESS;
    }

    enzo::print(stderr, "initialize particles \n");
    for (SetupLoopCount = 0; SetupLoopCount < 1 + enzo::min(UseParticles, 1); SetupLoopCount++) {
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
      ParticleCount = 10000;

      // set many particles
      while (ParticleCount > 0) {
        if (SetupLoopCount > 0) {
          ParticleMass[npart] = ParticleMeanDensity;
          ParticleNumber[npart] = CollapseTestParticleCount++;
          ParticleType[npart] = PARTICLE_TYPE_DARK_MATTER;
          // Set random position within cell.
          ParticlePosition[0][npart] = 0.5 + cluster_size * (FLOAT(rand()) / FLOAT(RAND_MAX) - 0.5);
          ParticlePosition[1][npart] = 0.5 + cluster_size * (FLOAT(rand()) / FLOAT(RAND_MAX) - 0.5);
          ParticlePosition[2][npart] = 0.5 + cluster_size * (FLOAT(rand()) / FLOAT(RAND_MAX) - 0.5);
          ParticleVelocity[0][npart] = 0.0;  //-2.5e6/(LengthUnits/TimeUnits)*sin(theta);
          ParticleVelocity[1][npart] =
              0.0;  // hmcoef*8*3.1415927;//2.0e6 /(LengthUnits/TimeUnits);//*cos(theta);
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
    enzo::print("Number of Particles {} \n", NumberOfParticles);

    // turn off quantum pressure, do a pure CDM sim
    // QuantumPressure = 0;
  }
  return SUCCESS;
}
