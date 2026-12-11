/***********************************************************************
/
/  GRID CLASS (RUNGE-KUTTA FIRST STEP ON GPU)
/
/  written by: Peng Wang
/  date:       September, 2012
/  modified1:
/
/
************************************************************************/

#include <stdio.h>
#include <math.h>
#include <stdlib.h>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "TopGridData.h"
#include "Grid.h"
#include "CUDAUtil.h"

Eint CosmologyComputeExpansionFactor(FLOAT time, FLOAT *a, FLOAT *dadt);

Eint grid::CudaMHDRK2_1stStep(fluxes *SubgridFluxes[], 
                             Eint NumberOfSubgrids, Eint level,
                             ExternalBoundary *Exterior)
  /*
    NumberOfSubgrids: the actual number of subgrids + 1
    SubgridFluxes[NumberOfSubgrids]
  */
{
  if (ProcessorNumber != MyProcessorNumber) {
    return SUCCESS;
  }

  if (NumberOfBaryonFields == 0) {
    return SUCCESS;
  }

  Eint size = 1;
  for (Eint dim = 0; dim < GridRank; dim++)
    size *= GridDimension[dim];

  /* allocate space for fluxes */
  Eint fluxsize;
  for (Eint subgrid = 0; subgrid < NumberOfSubgrids; subgrid++) {
    for (Eint flux = 0; flux < GridRank; flux++)  {
      
      fluxsize = 1;
      for (Eint j = 0; j < GridRank; j++) {
	fluxsize *= SubgridFluxes[subgrid]->LeftFluxEndGlobalIndex[flux][j] -
	  SubgridFluxes[subgrid]->LeftFluxStartGlobalIndex[flux][j] + 1;
      }
      
      for (Eint j = GridRank; j < 3; j++) {
	SubgridFluxes[subgrid]->LeftFluxStartGlobalIndex[flux][j] = 0;
	SubgridFluxes[subgrid]->LeftFluxEndGlobalIndex[flux][j] = 0;
	SubgridFluxes[subgrid]->RightFluxStartGlobalIndex[flux][j] = 0;
	SubgridFluxes[subgrid]->RightFluxEndGlobalIndex[flux][j] = 0;
      }
       
      for (Eint field = 0; field < NumberOfBaryonFields; field++) {
	if (SubgridFluxes[subgrid]->LeftFluxes[field][flux] == NULL) {
	  SubgridFluxes[subgrid]->LeftFluxes[field][flux]  = new Real[fluxsize];
	}
	if (SubgridFluxes[subgrid]->RightFluxes[field][flux] == NULL)
	  SubgridFluxes[subgrid]->RightFluxes[field][flux] = new Real[fluxsize];
	for (Eint n = 0; n < fluxsize; n++) {
	  SubgridFluxes[subgrid]->LeftFluxes[field][flux][n] = 0.0;
	  SubgridFluxes[subgrid]->RightFluxes[field][flux][n] = 0.0;
	}
      }
      
      for (Eint field = NumberOfBaryonFields; field < MAX_NUMBER_OF_BARYON_FIELDS; field++) {
	SubgridFluxes[subgrid]->LeftFluxes[field][flux] = NULL;
	SubgridFluxes[subgrid]->RightFluxes[field][flux] = NULL;
      }
      
    }  // next flux
    
    for (Eint flux = GridRank; flux < 3; flux++) {
      for (Eint field = 0; field < MAX_NUMBER_OF_BARYON_FIELDS; field++) {
	SubgridFluxes[subgrid]->LeftFluxes[field][flux] = NULL;
	SubgridFluxes[subgrid]->RightFluxes[field][flux] = NULL;
      }
    }
    
  } // end of loop over subgrids

  /* RK2 first step */

  Eint DensNum, GENum, TENum, Vel1Num, Vel2Num, Vel3Num;
  Eint B1Num, B2Num, B3Num, PhiNum;
  this->IdentifyPhysicalQuantities(DensNum, GENum, Vel1Num, Vel2Num, 
                                   Vel3Num, TENum, B1Num, B2Num, B3Num, 
                                   PhiNum);
  Eint IdxBaryon[10] = 
    {DensNum, Vel1Num, Vel2Num, Vel3Num, TENum, B1Num, B2Num, B3Num, PhiNum, GENum};
  Eint DeNum, HINum, HIINum, HeINum, HeIINum, HeIIINum, HMNum, H2INum, H2IINum,
      DINum, DIINum, HDINum;
  if (MultiSpecies)
    this->IdentifySpeciesFields(DeNum, HINum, HIINum, HeINum, HeIINum, HeIIINum, 
                                HMNum, H2INum, H2IINum, DINum, DIINum, HDINum);

  const size_t sizebytes = size*sizeof(Real);
  //
  // Allocate memory on GPU
  //
  this->CudaMHDMallocGPUData();

  //
  // Copy data from CPU to GPU
  //

  // Copy BaryonFields 
  for (Eint i = 0; i < NEQ_MHD; i++) 
    cudaMemcpy(MHDData.Baryon[i], BaryonField[IdxBaryon[i]], sizebytes,
               cudaMemcpyHostToDevice);

  // Copy to old baryon
  for (Eint i = 0; i < NEQ_MHD; i++)
    cudaMemcpy(MHDData.OldBaryon[i], MHDData.Baryon[i], sizebytes,
               cudaMemcpyDeviceToDevice);
  if (SelfGravity || ExternalGravity || UniformGravity || PointSourceGravity) 
    for (Eint i = 0; i < GridRank; i++)
      cudaMemcpy(MHDData.AccelerationField[i], AccelerationField[i], sizebytes, cudaMemcpyHostToDevice);
  if (UseDrivingField) {
    Eint Drive1Num, Drive2Num, Drive3Num;
    if (IdentifyDrivingFields(Drive1Num, Drive2Num, Drive3Num) == FAIL) {
      enzo::print("grid::CudaMHDRK2_1stStep: canot identify driving fields.\n");
      return FAIL;
    }
    cudaMemcpy(MHDData.DrivingForce[0], BaryonField[Drive1Num], sizebytes, cudaMemcpyHostToDevice);
    cudaMemcpy(MHDData.DrivingForce[1], BaryonField[Drive2Num], sizebytes, cudaMemcpyHostToDevice);
    cudaMemcpy(MHDData.DrivingForce[2], BaryonField[Drive3Num], sizebytes, cudaMemcpyHostToDevice);
  }   
  
  if (MultiSpecies) {
    cudaMemcpy(MHDData.Species[0], BaryonField[HINum], sizebytes, cudaMemcpyHostToDevice);
    cudaMemcpy(MHDData.Species[1], BaryonField[HIINum], sizebytes, cudaMemcpyHostToDevice);
    cudaMemcpy(MHDData.Species[2], BaryonField[HeINum], sizebytes, cudaMemcpyHostToDevice);
    cudaMemcpy(MHDData.Species[3], BaryonField[HeIINum], sizebytes, cudaMemcpyHostToDevice);
    cudaMemcpy(MHDData.Species[4], BaryonField[HeIIINum], sizebytes, cudaMemcpyHostToDevice);
    if (MultiSpecies > 1) {
      cudaMemcpy(MHDData.Species[5], BaryonField[HMNum], sizebytes, cudaMemcpyHostToDevice);
      cudaMemcpy(MHDData.Species[6], BaryonField[H2INum], sizebytes, cudaMemcpyHostToDevice);
      cudaMemcpy(MHDData.Species[7], BaryonField[H2IINum], sizebytes, cudaMemcpyHostToDevice);
    }
    if (MultiSpecies > 2) {
      cudaMemcpy(MHDData.Species[8], BaryonField[DINum], sizebytes, cudaMemcpyHostToDevice);
      cudaMemcpy(MHDData.Species[9], BaryonField[DIINum], sizebytes, cudaMemcpyHostToDevice);
      cudaMemcpy(MHDData.Species[10], BaryonField[HDINum], sizebytes, cudaMemcpyHostToDevice);
    }
    // copy to old species
    for (Eint i = 0; i < NSpecies; i++)
      cudaMemcpy(MHDData.OldSpecies[i], MHDData.Species[i], sizebytes,
                 cudaMemcpyDeviceToDevice);
  }
  CUDA_SAFE_CALL( cudaGetLastError() );
  //
  // Solve MHD equations on GPU
  //
  this->CudaSolveMHDEquations(SubgridFluxes, NumberOfSubgrids, 1);

  //
  // Copy results from CPU to GPU                                                    
  //

  for (Eint i = 0; i < NEQ_MHD; i++)
    cudaMemcpy(BaryonField[IdxBaryon[i]], MHDData.Baryon[i], sizebytes,
               cudaMemcpyDeviceToHost);

  if (MultiSpecies) {
    cudaMemcpy(BaryonField[HINum   ], MHDData.Species[0], sizebytes, cudaMemcpyDeviceToHost);
    cudaMemcpy(BaryonField[HIINum  ], MHDData.Species[1], sizebytes, cudaMemcpyDeviceToHost);
    cudaMemcpy(BaryonField[HeINum  ], MHDData.Species[2], sizebytes, cudaMemcpyDeviceToHost);
    cudaMemcpy(BaryonField[HeIINum ], MHDData.Species[3], sizebytes, cudaMemcpyDeviceToHost);
    cudaMemcpy(BaryonField[HeIIINum], MHDData.Species[4], sizebytes, cudaMemcpyDeviceToHost);
    if (MultiSpecies > 1) {
      cudaMemcpy(BaryonField[HMNum  ], MHDData.Species[5], sizebytes, cudaMemcpyDeviceToHost);
      cudaMemcpy(BaryonField[H2INum ], MHDData.Species[6], sizebytes, cudaMemcpyDeviceToHost);
      cudaMemcpy(BaryonField[H2IINum], MHDData.Species[7], sizebytes, cudaMemcpyDeviceToHost);
    }
    if (MultiSpecies > 2) {
      cudaMemcpy(BaryonField[DINum ], MHDData.Species[8], sizebytes, cudaMemcpyDeviceToHost);
      cudaMemcpy(BaryonField[DIINum], MHDData.Species[9], sizebytes, cudaMemcpyDeviceToHost);
      cudaMemcpy(BaryonField[HDINum], MHDData.Species[10],sizebytes, cudaMemcpyDeviceToHost);
    }
  }
  if (NSpecies > 0)
    this->UpdateElectronDensity();

  return SUCCESS;
}

