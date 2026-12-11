#ifndef _CUPPM_H_
#define _CUPPM_H_

#include "CUDAUtil.h"
#include "fortran.def"
#include "EnzoTypes.h"
using enzo::Real;
#define tiny 1e-20

typedef struct {
  // Input variables
  Real *d, *e, *p, *u, *v, *w, *ge, *col, *gr[3];
  // Transposed storage
  Real *dslice, *eslice, *pslice, *uslice, *vslice, *wslice, 
    *geslice, *colslice, *grslice;
  // Flux variables
  Real *df, *ef, *uf, *vf, *wf, *gef, *colf;
  // PPM temporaray variables
  Real *dls, *drs, *pls, *prs, *gels, *gers, *uls, *urs,
    *vls, *vrs, *wls, *wrs, *pbar, *ubar, *colls, *colrs, *ges, *gesf,
    *diffcoef, *flatten;
  Eint *fallback;
} cuPPMData;

typedef struct {
  // BaryonField index
  Eint DensNum, TENum, Vel1Num, Vel2Num, Vel3Num, GENum;
  Eint MaxNumberOfBaryonFields;
  // Grid parameters
  std::int64_t GridGlobalStart[3];
  Eint GridStartIndex[3];
  Eint GridEndIndex[3];
  Eint GridDimension[3];
  Real dx[3];
  // Hydro parameters
  Real Gamma;
  Eint PPMDiffusionParameter;
  Eint PPMFlatteningParameter;
  Eint PPMSteepeningParameter;
  Eint ConservativeReconstruction;
  Eint PositiveReconstruction;
  Eint GravityOn;
  Eint DualEnergyFormalism;
  Real DualEnergyFormalismEta1;
  Real DualEnergyFormalismEta2;
  Eint PressureFree;
  Real MinimumPressure;
  Eint RiemannSolver;
  Eint RiemannSolverFallback;
  // Color parameters
  Eint NumberOfColours;
  Eint colnum[MAX_COLOR];
} cuPPMParameter;

extern "C" 
void cuPPMInitParameter(cuPPMParameter *Para,
                        Eint DensNum, Eint TENum,
                        Eint Vel1Num, Eint Vel2Num, Eint Vel3Num,
                        Eint GENum, Eint MaxNumberOfBaryonFields,
                        std::int64_t GridGlobalStart[],
                        Eint GridStartIndex[],
                        Eint GridEndIndex[],
                        Eint GridDimension[], 
                        Real dxx, Real dxy, Real dxz,
                        Real Gamma,
                        Eint PPMDiffusionParameter,
                        Eint PPMFlatteningParameter,
                        Eint PPMSteepeningParameter,
                        Eint ConservativeReconstruction,
                        Eint PositiveReconstruction,
                        Eint GravityOn,
                        Eint DualEnergyFormalism,
                        Real DualEnergyFormalismEta1,
                        Real DualEnergyFormalismEta2,
                        Eint PressureFree,
                        Real MinimumPressure,
                        Eint RiemannSolver,
                        Eint RiemannSolverFallback,
                        Eint NumberOfColours, Eint *colnum);

extern "C"
void cuPPMInitData(cuPPMData *Data,
                   cuPPMParameter &Para);

extern "C"
void cuPPMDestroy(cuPPMData &Data, cuPPMParameter &Para);

extern "C"
void cuPPMSetBaryon(cuPPMData &Data, cuPPMParameter &Para,
                    Real *BaryonField[MAX_NUMBER_OF_BARYON_FIELDS],
                    Real *Pressure,
                    Real *AccelerationField[MAX_DIMENSION]);

extern "C"
void cuPPMGetBaryon(cuPPMData &Data, cuPPMParameter &Para,
                    Real *BaryonField[MAX_NUMBER_OF_BARYON_FIELDS]);

extern "C"
void cuPPMSweep(cuPPMData &Data, cuPPMParameter &Para, Real dtFixed, Eint dir);

extern "C"
void cuPPMSaveSubgridFluxes(
  fluxes *SubgridFluxes[], Eint NumberOfSubgrids, std::int64_t GridGlobalStart[],
  cuPPMData &Data, cuPPMParameter &Para, Eint dir);

#endif
