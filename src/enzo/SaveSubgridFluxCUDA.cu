/***********************************************************************
/
/  SAVE SUBGRID FLUX ON GPU
/
/  written by: Peng Wang 
/  date:       June, 2012
/  modified1:
/
/  PURPOSE:
/         Routines for saving subgrid flux on GPU
/
************************************************************************/

//#include "macros_and_parameters.h"
#include "CUDAUtil.h"
 
__global__ void SaveSubgridFluxKernel(Real *LeftFluxes,
                                      Real *RightFluxes,
                                      const Real* __restrict Flux,
                                      Eint dimx, Eint dimy, Eint dimz,
                                      Eint fistart, Eint fiend,
                                      Eint fjstart, Eint fjend,
                                      Eint lface, Eint rface, Eint dir)
{
  Eint tid = blockIdx.x*blockDim.x + threadIdx.x;
  const Eint nfi = fiend - fistart + 1;
  const Eint nfj = fjend - fjstart + 1;
  Eint i, j;
  if (tid < nfi*nfj) {
    i = (tid % nfi) + fistart;
    j = tid / nfi + fjstart;
    Eint offset = (i-fistart) + (j-fjstart)*nfi;
    Eint lindex, rindex;
    if (dir == 0) {
      lindex = i*dimx + j*dimx*dimy + lface;
      rindex = i*dimx + j*dimx*dimy + rface;
    } else if (dir == 1) {
      lindex = j*dimy + i*dimy*dimz + lface;
      rindex = j*dimy + i*dimy*dimz + rface;
    } else if (dir == 2) {
      lindex = i*dimz + j*dimz*dimx + lface;
      rindex = i*dimz + j*dimz*dimx + rface;
    }
    LeftFluxes[offset] = Flux[lindex];
    RightFluxes[offset] = Flux[rindex];
  }
}

void SaveSubgridFluxCUDA(Real *LeftFlux, Real *RightFlux, Real *Flux,
                         Real *Tmp1, Real *Tmp2,
                         const Eint dimx, const Eint dimy, const Eint dimz,
                         const Eint fistart, const Eint fiend,
                         const Eint fjstart, const Eint fjend,
                         const Eint lface, const Eint rface, const Eint dir)
{
  Eint nf = (fiend - fistart + 1)*(fjend - fjstart + 1);

  SaveSubgridFluxKernel<<<(nf+127)/128, 128>>>
    (Tmp1, Tmp2, Flux, dimx, dimy, dimz, 
     fistart, fiend, fjstart, fjend, lface, rface, dir);
  cudaMemcpy(LeftFlux, Tmp1, nf*sizeof(Real), cudaMemcpyDeviceToHost);
  cudaMemcpy(RightFlux, Tmp2, nf*sizeof(Real), cudaMemcpyDeviceToHost);  
  //  CUDA_SAFE_CALL( cudaGetLastError() );
}                     

