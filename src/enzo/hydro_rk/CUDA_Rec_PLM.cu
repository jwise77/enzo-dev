/***********************************************************************
/
/  PLM RECONSTRUCTION
/
/  written by: Peng Wang
/  date:       May, 2007
/  modified1:
/
/
************************************************************************/

#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "EOS.h"
//#include <math.h>
//#include <cuda.h>
//#include "ReconstructionRoutines.h"
#define GHOST_ZONES 3

#define FABS(A) (A * enzo::sign(A))
__device__ Real minmod(Real a, Real b, Real c) {
  return 0.25 * (enzo::sign(a) + enzo::sign(b)) * FABS((enzo::sign(a) + enzo::sign(c))) *
         enzo::min(enzo::min(FABS(a), FABS(b)), FABS(c));
}

__device__ void cuda_plm_l(Real &vm1, Real &v, Real &vp1, Real &vl_plm, Real Theta_Limiter) {
  Real dv_l, dv_r, dv_m, dv;

  dv_l = (v - vm1) * Theta_Limiter;
  dv_r = (vp1 - v) * Theta_Limiter;
  dv_m = 0.5 * (vp1 - vm1);

  dv = minmod(dv_l, dv_r, dv_m);

  vl_plm = v + 0.5 * dv;
}

__device__ void cuda_plm_r(Real &vm1, Real &v, Real &vp1, Real &vr_plm, Real Theta_Limiter) {
  Real dv_l, dv_r, dv_m, dv;

  dv_l = (v - vm1) * Theta_Limiter;
  dv_r = (vp1 - v) * Theta_Limiter;
  dv_m = 0.5 * (vp1 - vm1);

  dv = minmod(dv_l, dv_r, dv_m);

  vr_plm = v - 0.5 * dv;
}

__device__ void cuda_plm_point(Real &vm1, Real &v, Real &vp1, Real &vl_plm, Real Theta_Limiter) {
  Real dv_l, dv_r, dv_m, dv;

  dv_l = (v - vm1) * Theta_Limiter;
  dv_r = (vp1 - v) * Theta_Limiter;
  dv_m = 0.5 * (vp1 - vm1);

  dv = minmod(dv_l, dv_r, dv_m);

  vl_plm = v + 0.5 * dv;
}

__global__ void cuda_plm_kernel(Real **prim, Real **priml, Real **primr, Eint ActiveSize,
                                Eint field, Real Theta_Limiter) {
  Eint iprim;

  Eint i = blockIdx.x * blockDim.x + threadIdx.x;

  if (i < ActiveSize + 1) {
    iprim = i + GHOST_ZONES - 1;
    cuda_plm_point(prim[field][iprim - 1], prim[field][iprim], prim[field][iprim + 1],
                   priml[field][i], Theta_Limiter);
    cuda_plm_point(prim[field][iprim + 2], prim[field][iprim + 1], prim[field][iprim],
                   primr[field][i], Theta_Limiter);
  }
}

__host__ void cuda_plm(Real **prim, Real **priml, Real **primr, Eint ActiveSize, Eint Neq,
                       Real Theta_Limiter) {
  Eint blocksize = 16;
  dim3 dimBlock(blocksize);
  dim3 dimGrid(ceil(ActiveSize / (Real)blocksize));
  Eint Nzones = ActiveSize + 2 * GHOST_ZONES;
  Real *prim_d[Nzones], *priml_d[Nzones], *primr_d[Nzones];
  cudaMalloc((void **)&prim_d, Nzones * sizeof(Real));
  cudaMalloc((void **)&priml_d, Nzones * sizeof(Real));
  cudaMalloc((void **)&priml_d, Nzones * sizeof(Real));
  for (Eint field = 0; field < Neq; field++) {
    (cudaMemcpy(prim_d, prim[field], Nzones * sizeof(Real), cudaMemcpyHostToDevice));
    (cudaMemcpy(priml_d, priml[field], Nzones * sizeof(Real), cudaMemcpyHostToDevice));
    (cudaMemcpy(primr_d, primr[field], Nzones * sizeof(Real), cudaMemcpyHostToDevice));
    cuda_plm_kernel<<<dimGrid, dimBlock>>>(prim_d, priml_d, primr_d, ActiveSize, field,
                                           Theta_Limiter);
    // only copy left and right values back
    cudaMemcpy(priml_d, priml[field], Nzones * sizeof(Real), cudaMemcpyDeviceToHost);
    cudaMemcpy(primr_d, primr[field], Nzones * sizeof(Real), cudaMemcpyDeviceToHost);
  }
  cudaFree(prim_d);
  cudaFree(priml_d);
  cudaFree(primr_d);
}
__device__ Eint cuda_plm_species(Real **prim, Eint is, Real **species, Real *flux0, Eint ActiveSize,
                                 Real Theta_Limiter, Eint NSpecies)
/* is : starting index of species field in prim */
{
  Eint iprim;
  for (Eint n = 0; n < ActiveSize + 1; n++) {
    iprim = n + GHOST_ZONES - 1;
    if (flux0[n] >= 0) {
      for (Eint field = 0; field < NSpecies; field++) {
        cuda_plm_l(prim[field + is][iprim - 1], prim[field + is][iprim],
                   prim[field + is][iprim + 1], species[field][n], Theta_Limiter);
      }
    } else {
      for (Eint field = 0; field < NSpecies; field++) {
        cuda_plm_r(prim[field + is][iprim], prim[field + is][iprim + 1],
                   prim[field + is][iprim + 2], species[field][n], Theta_Limiter);
      }
    }

    /* renormalize species field */
    Real sum = 0;
    for (Eint field = 0; field < NSpecies; field++) {
      sum += species[field][n];
    }
    for (Eint field = 0; field < NSpecies; field++) {
      species[field][n] /= sum;
    }
  }

  return SUCCESS;
}

__device__ Eint cuda_plm_color(Real **prim, Eint is, Real **color, Real *flux0, Eint ActiveSize,
                               Real Theta_Limiter, Eint NSpecies, Eint NColor)
/* is : starting index of *species* field in prim */
{
  Eint iprim;
  for (Eint n = 0; n < ActiveSize + 1; n++) {
    iprim = n + GHOST_ZONES - 1;
    if (flux0[n] >= 0) {
      for (Eint field = is + NSpecies; field < is + NSpecies + NColor; field++) {
        cuda_plm_l(prim[field][iprim - 1], prim[field][iprim], prim[field][iprim + 1],
                   color[field - is - NSpecies][n], Theta_Limiter);
      }
    } else {
      for (Eint field = is + NSpecies; field < is + NSpecies + NColor; field++) {
        cuda_plm_r(prim[field][iprim], prim[field][iprim + 1], prim[field][iprim + 2],
                   color[field - is - NSpecies][n], Theta_Limiter);
      }
    }
  }

  return SUCCESS;
}
