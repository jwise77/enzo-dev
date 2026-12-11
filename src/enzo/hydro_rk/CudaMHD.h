#ifndef _CUMHD_H_
#define _CUMHD_H_

#include "EnzoTypes.h"
using enzo::Real;

#define NMHD 10
#define MAX_SPECIES 20
#define NBLOCK 128
#define PLM_GHOST_SIZE 2

enum { IdxD, IdxV1, IdxV2, IdxV3, IdxTE, IdxB1, IdxB2, IdxB3, IdxPhi, IdxGE };
enum { IdxS1 = 1, IdxS2 = 2, IdxS3 = 3, IdxTau = 4 };

typedef struct {
  // baryon fields (primitives)
  Real *Baryon[NMHD];
  // old baryon fields
  Real *OldBaryon[NMHD];
  // fluxes
  Real *Flux[NMHD];
  // dU
  Real *dU[NMHD];
  // source terms
  Real *AccelerationField[3], *DrivingForce[3];
  // Color
  Real *Species[MAX_SPECIES];
  Real *OldSpecies[MAX_SPECIES];
  Real *FluxSpecies[MAX_SPECIES];
  Real *dUSpecies[MAX_SPECIES];
  Real **SpeciesArray;
  Real **OldSpeciesArray;
  Real **FluxSpeciesArray;
  Real **dUSpeciesArray;
  // Parameters
  Eint Dimension[3], StartIndex[3], EndIndex[3];
  void *GPUMem;
  size_t GPUMemSize;
  size_t GPUMemOffset;
} cuMHDData;

extern "C" void MHD_HLL_PLMGPU(cuMHDData &Data, Eint dir, Real dx);

extern "C" void ComputeFluxSpeciesGPU(cuMHDData &Data, Eint dir);

extern "C" void ComputedUGPU(cuMHDData &Data, Real dt, Real dx, Eint dir);

extern "C" void MHDGravitySourceGPU(cuMHDData &Data, Real dt);

extern "C" void MHDComovingSourceGPU(cuMHDData &Data, Real dt, Real coef);

extern "C" void MHDDrivingSourceGPU(cuMHDData &Data, Real dt);

extern "C" void MHDDualEnergySourceGPU(cuMHDData &Data, Real dt, Real a, Real dx, Real dy, Real dz);

extern "C" void Density2FractionGPU(cuMHDData &Data);

extern "C" void Fraction2DensityGPU(cuMHDData &Data);

extern "C" void UpdateMHDPrimGPU(cuMHDData &Data, Eint RKStep, Real dt);

extern "C" void MHDSaveSubgridFluxGPU(Real *LeftFlux, Real *RightFlux, Real *Flux, Real *Tmp1,
                                      Real *Tmp2, Real *Tmp3, Real *Tmp4, Real dtdx,
                                      const Eint dimx, const Eint dimy, const Eint dimz,
                                      const Eint fistart, const Eint fiend, const Eint fjstart,
                                      const Eint fjend, const Eint lface, const Eint rface,
                                      Eint dir);
#endif
