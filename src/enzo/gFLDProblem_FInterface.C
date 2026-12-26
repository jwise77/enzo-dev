/*****************************************************************************
 *                                                                           *
 * Copyright 2006 Daniel R. Reynolds                                         *
 * Copyright 2006 Laboratory for Computational Astrophysics                  *
 * Copyright 2006 Regents of the University of California                    *
 *                                                                           *
 * This software is released under the terms of the "Enzo Public License"    *
 * in the accompanying LICENSE file.                                         *
 *                                                                           *
 *****************************************************************************/
/***********************************************************************
/
/  Gray Flux-Limited Diffusion Implicit Problem Class Fortran 
/  interfaces.
/
/  written by: Daniel Reynolds
/  date:       November, 2006
/  modified1:  July 20, 2007 by John Hayes; added Model to gfldproblem_matrixentries
/              and gfldproblem_diffrhs prototypes.
/
/  PURPOSE: provides C++ interfaces to the relevant Fortran 
/           computational kernels
/
************************************************************************/
#ifdef TRANSFER
#include "gFLDProblem.h"

/* Fortran function prototypes */
extern "C" void FORTRAN_NAME(gfldproblem_matrixentries_3d)(
    double *matentries, Real *Er, Real *Er0, Real *Temp, Real *kappaE, Real *adjvec, int *LimType,
    Real *dt, FLOAT *a, Real *theta, Real *aUnits, Real *LenUnits, Real *ErUnits, Real *dx,
    Real *dy, Real *dz, int *x0s, int *x0e, int *x1s, int *x1e, int *x2s, int *x2e, int *Nx,
    int *Ny, int *Nz, int *NGxl, int *NGxr, int *NGyl, int *NGyr, int *NGzl, int *NGzr, int *xrface,
    int *yrface, int *zrface, int *Model, int *ier);

extern "C" void FORTRAN_NAME(gfldproblem_matrixentries_2d)(
    double *matentries, Real *Er, Real *Er0, Real *Temp, Real *kappaE, Real *adjvec, int *LimType,
    Real *dt, FLOAT *a, Real *theta, Real *aUnits, Real *LenUnits, Real *ErUnits, Real *dx,
    Real *dy, int *x0s, int *x0e, int *x1s, int *x1e, int *Nx, int *Ny, int *NGxl, int *NGxr,
    int *NGyl, int *NGyr, int *xrface, int *yrface, int *Model, int *ier);

extern "C" void FORTRAN_NAME(gfldproblem_matrixentries_1d)(
    double *matentries, Real *Er, Real *Er0, Real *Temp, Real *kappaE, Real *adjvec, int *LimType,
    Real *dt, FLOAT *a, Real *theta, Real *aUnits, Real *LenUnits, Real *ErUnits, Real *dx,
    int *x0s, int *x0e, int *Nx, int *NGxl, int *NGxr, int *xrface, int *Model, int *ier);

extern "C" void FORTRAN_NAME(gfldproblem_setnewtonbcs_3d)(
    double *matentries, Real *rhsentries, FLOAT *a, Real *aUnits, Real *LenUnits, Real *ErUnits,
    Real *dx, Real *dy, Real *dz, int *x0s, int *x0e, int *x1s, int *x1e, int *x2s, int *x2e,
    int *Nx, int *Ny, int *Nz, int *NGxl, int *NGxr, int *NGyl, int *NGyr, int *NGzl, int *NGzr,
    int *BCxL, int *BCxR, int *BCyL, int *BCyR, int *BCzL, int *BCzR, int *xlface, int *xrface,
    int *ylface, int *yrface, int *zlface, int *zrface, int *ier);

extern "C" void FORTRAN_NAME(gfldproblem_setnewtonbcs_2d)(
    double *matentries, Real *rhsentries, FLOAT *a, Real *aUnits, Real *LenUnits, Real *ErUnits,
    Real *dx, Real *dy, int *x0s, int *x0e, int *x1s, int *x1e, int *Nx, int *Ny, int *NGxl,
    int *NGxr, int *NGyl, int *NGyr, int *BCxL, int *BCxR, int *BCyL, int *BCyR, int *xlface,
    int *xrface, int *ylface, int *yrface, int *ier);

extern "C" void FORTRAN_NAME(gfldproblem_setnewtonbcs_1d)(double *matentries, Real *rhsentries,
                                                          FLOAT *a, Real *aUnits, Real *LenUnits,
                                                          Real *ErUnits, Real *dx, int *x0s,
                                                          int *x0e, int *Nx, int *NGxl, int *NGxr,
                                                          int *BCxL, int *BCxR, int *xlface,
                                                          int *xrface, int *ier);

extern "C" void FORTRAN_NAME(gfldproblem_diffrhs_3d)(
    Real *drhs, Real *Er, Real *Er0, Real *Temp, Real *kappaE, int *LimType, FLOAT *a, Real *aUnits,
    Real *LenUnits, Real *ErUnits, Real *dx, Real *dy, Real *dz, int *Nx, int *Ny, int *Nz,
    int *NGxl, int *NGxr, int *NGyl, int *NGyr, int *NGzl, int *NGzr, int *xlface, int *xrface,
    int *ylface, int *yrface, int *zlface, int *zrface, int *Model, int *ier);

extern "C" void FORTRAN_NAME(gfldproblem_diffrhs_2d)(
    Real *drhs, Real *Er, Real *Er0, Real *Temp, Real *kappaE, int *LimType, FLOAT *a, Real *aUnits,
    Real *LenUnits, Real *ErUnits, Real *dx, Real *dy, int *Nx, int *Ny, int *NGxl, int *NGxr,
    int *NGyl, int *NGyr, int *xlface, int *xrface, int *ylface, int *yrface, int *Model, int *ier);

extern "C" void FORTRAN_NAME(gfldproblem_diffrhs_1d)(Real *drhs, Real *Er, Real *Er0, Real *Temp,
                                                     Real *kappaE, int *LimType, FLOAT *a,
                                                     Real *aUnits, Real *LenUnits, Real *ErUnits,
                                                     Real *dx, int *Nx, int *NGxl, int *NGxr,
                                                     int *xlface, int *xrface, int *Model,
                                                     int *ier);

extern "C" void FORTRAN_NAME(gfldproblem_localrhs)(
    Real *Errhs, Real *ecrhs, Real *HIrhs, Real *HeIrhs, Real *HeIIrhs, Real *Ersrc, Real *ecsrc,
    Real *HIsrc, Real *HeIsrc, Real *HeIIsrc, Real *time, Real *vx, Real *vy, Real *vz, Real *rho,
    Real *ec, Real *Er, Real *nHI, Real *nHeI, Real *nHeII, Real *Temp, Real *eh, Real *kappaP,
    Real *kappaE, FLOAT *a, FLOAT *adot, Real *gamma, Real *hfrac, int *model, int *AnalyticChem,
    int *ESpectrum, Real *CompA, Real *Comp_xray, Real *Comp_temp, Real *IsE, Real *IsEsHI,
    Real *IsEsHInu, Real *IsEsHeI, Real *IsEsHeInu, Real *IsEsHeII, Real *IsEsHeIInu,
    int *NTempBins, Real *TempStart, Real *TempEnd, Real *k1Tb, Real *k2Tb, Real *k3Tb, Real *k4Tb,
    Real *k5Tb, Real *k6Tb, Real *ceHITb, Real *ceHeITb, Real *ceHeIITb, Real *ciHITb,
    Real *ciHeITb, Real *ciHeISTb, Real *ciHeIITb, Real *reHIITb, Real *reHeII1Tb, Real *reHeII2Tb,
    Real *reHeIIITb, Real *bremTb, Real *piHI, Real *piHeI, Real *piHeII, Real *aUnits,
    Real *DenUnits, Real *VelUnits, Real *LenUnits, Real *ErUnits, Real *ecUnits, Real *NiUnits,
    Real *ecScale, int *Nchem, Real *dx, Real *dy, Real *dz, int *Nx, int *Ny, int *Nz, int *NGxl,
    int *NGxr, int *NGyl, int *NGyr, int *NGzl, int *NGzr, int *ier);

extern "C" void FORTRAN_NAME(gfldproblem_localjac)(
    Real *Erjac_Er, Real *Erjac_ec, Real *Erjac_HI, Real *Erjac_HeI, Real *Erjac_HeII,
    Real *ecjac_Er, Real *ecjac_ec, Real *ecjac_HI, Real *ecjac_HeI, Real *ecjac_HeII,
    Real *HIjac_Er, Real *HIjac_ec, Real *HIjac_HI, Real *HIjac_HeI, Real *HIjac_HeII,
    Real *HeIjac_Er, Real *HeIjac_ec, Real *HeIjac_HI, Real *HeIjac_HeI, Real *HeIjac_HeII,
    Real *HeIIjac_Er, Real *HeIIjac_ec, Real *HeIIjac_HI, Real *HeIIjac_HeI, Real *HeIIjac_HeII,
    Real *time, Real *Er, Real *ec, Real *nHI, Real *nHeI, Real *nHeII, Real *eh, Real *rho,
    Real *vx, Real *vy, Real *vz, int *Nchem, Real *hfrac, int *model, int *ESpectrum,
    int *probtype, int *dualenergy, FLOAT *a, FLOAT *adot, Real *CompA, Real *Comp_xray,
    Real *Comp_temp, Real *IsE, Real *IsEsHI, Real *IsEsHInu, Real *IsEsHeI, Real *IsEsHeInu,
    Real *IsEsHeII, Real *IsEsHeIInu, Real *PlC0, Real *PlC1, Real *PlC2, Real *PlC3, Real *PlC4,
    Real *RoC0, Real *RoC1, Real *RoC2, Real *RoC3, Real *RoC4, Real *gamma, int *NTempBins,
    Real *TempStart, Real *TempEnd, Real *k1Tb, Real *k2Tb, Real *k3Tb, Real *k4Tb, Real *k5Tb,
    Real *k6Tb, Real *ceHITb, Real *ceHeITb, Real *ceHeIITb, Real *ciHITb, Real *ciHeITb,
    Real *ciHeISTb, Real *ciHeIITb, Real *reHIITb, Real *reHeII1Tb, Real *reHeII2Tb,
    Real *reHeIIITb, Real *bremTb, Real *piHI, Real *piHeI, Real *piHeII, Real *aUnits,
    Real *DenUnits, Real *VelUnits, Real *LenUnits, Real *ErUnits, Real *ecUnits, Real *NiUnits,
    Real *ecScale, Real *dx, Real *dy, Real *dz, int *Nx, int *Ny, int *Nz, int *NGxl, int *NGxr,
    int *NGyl, int *NGyr, int *NGzl, int *NGzr, int *ier);

extern "C" void FORTRAN_NAME(blocksolve)(Real *Amat, Real *xvec, Real *bvec, int *N, int *M,
                                         int *ier);

extern "C" void FORTRAN_NAME(gfldproblem_opacity)(
    Real *kappaP, Real *kappaE, Real *time, Real *rho, Real *n_HI, Real *n_HeI, Real *n_HeII,
    Real *Temperature, FLOAT *a, int *Model, Real *IsE, Real *IsEsHI, Real *IsEsHInu, Real *IsEsHeI,
    Real *IsEsHeInu, Real *IsEsHeII, Real *IsEsHeIInu, Real *PlC0, Real *PlC1, Real *PlC2,
    Real *PlC3, Real *PlC4, Real *EmC0, Real *EmC1, Real *EmC2, Real *EmC3, Real *EmC4,
    Real *aUnits, Real *DenUnits, Real *LenUnits, Real *TimeUnits, Real *NiUnits, int *Nchem,
    int *Nx, int *Ny, int *Nz, int *NGxl, int *NGxr, int *NGyl, int *NGyr, int *NGzl, int *NGzr,
    Real *x0L, Real *x0R, Real *x1L, Real *x1R, Real *x2L, Real *x2R, int *ier);

extern "C" void FORTRAN_NAME(gfldproblem_radiationsource)(
    Real *Ersrc, Real *time, Real *Er, Real *ec, Real *n_HI, Real *n_HeI, Real *n_HeII,
    Real *Temperature, Real *rho, Real *eh, Real *vx, Real *vy, Real *vz, FLOAT *a, int *Model,
    int *ProblemType, int *Nchem, Real *HFrac, int *ESpectrum, Real *NGammaDot, Real *EtaRadius,
    Real *EtaCenter0, Real *EtaCenter1, Real *EtaCenter2, Real *aUnits, Real *DenUnits,
    Real *VelUnits, Real *LenUnits, Real *TimeUnits, Real *ErUnits, Real *ecUnits, Real *NiUnits,
    int *Nx, int *Ny, int *Nz, int *NGxl, int *NGxr, int *NGyl, int *NGyr, int *NGzl, int *NGzr,
    Real *x0L, Real *x0R, Real *x1L, Real *x1R, Real *x2L, Real *x2R, int *ier);

extern "C" void FORTRAN_NAME(gfldproblem_gasenergysource)(
    Real *ecsrc, Real *time, Real *Er, Real *ec, Real *n_HI, Real *n_HeI, Real *n_HeII,
    Real *Temperature, Real *rho, Real *eh, Real *vx, Real *vy, Real *vz, FLOAT *a, int *Model,
    int *ProblemType, int *Nchem, Real *HFrac, Real *aUnits, Real *DenUnits, Real *VelUnits,
    Real *LenUnits, Real *TimeUnits, Real *ErUnits, Real *ecUnits, Real *NiUnits, int *Nx, int *Ny,
    int *Nz, int *NGxl, int *NGxr, int *NGyl, int *NGyr, int *NGzl, int *NGzr, Real *x0L, Real *x0R,
    Real *x1L, Real *x1R, Real *x2L, Real *x2R, int *ier);

extern "C" void FORTRAN_NAME(gfldproblem_chemistrysource)(
    Real *HIsrc, Real *HeIsrc, Real *HeIIsrc, Real *time, Real *Er, Real *ec, Real *n_HI,
    Real *n_HeI, Real *n_HeII, Real *Temperature, Real *rho, Real *eh, Real *vx, Real *vy, Real *vz,
    FLOAT *a, int *Model, int *Nchem, Real *HFrac, Real *aUnits, Real *DenUnits, Real *VelUnits,
    Real *LenUnits, Real *TimeUnits, Real *ErUnits, Real *ecUnits, Real *NiUnits, int *Nx, int *Ny,
    int *Nz, int *NGxl, int *NGxr, int *NGyl, int *NGyr, int *NGzl, int *NGzr, Real *x0L, Real *x0R,
    Real *x1L, Real *x1R, Real *x2L, Real *x2R, int *ier);

extern "C" void FORTRAN_NAME(gfldproblem_analyticinitguess)(
    Real *Er, Real *ec, Real *HI, Real *HeI, Real *HeII, Real *dt, Real *vx, Real *vy, Real *vz,
    Real *rho, Real *eh, Real *src_Er, Real *src_ec, Real *src_HI, Real *src_HeI, Real *src_HeII,
    Real *gamma, Real *HFrac, int *Model, int *ESpectrum, int *DualEnergy, FLOAT *a, FLOAT *adot,
    Real *CompA, Real *Comp_xray, Real *Comp_temp, Real *IsE, Real *IsEsHI, Real *IsEsHInu,
    Real *IsEsHeI, Real *IsEsHeInu, Real *IsEsHeII, Real *IsEsHeIInu, int *NTempBins,
    Real *TempStart, Real *TempEnd, Real *k1Tb, Real *k2Tb, Real *k3Tb, Real *k4Tb, Real *k5Tb,
    Real *k6Tb, Real *ceHITb, Real *ceHeITb, Real *ceHeIITb, Real *ciHITb, Real *ciHeITb,
    Real *ciHeISTb, Real *ciHeIITb, Real *reHIITb, Real *reHeII1Tb, Real *reHeII2Tb,
    Real *reHeIIITb, Real *bremTb, Real *aUnits, Real *DenUnits, Real *VelUnits, Real *LenUnits,
    Real *TimeUnits, Real *ErUnits, Real *ecUnits, Real *NiUnits, Real *ecScale, int *Nchem,
    Real *dx, Real *dy, Real *dz, int *Nx, int *Ny, int *Nz, int *NGxl, int *NGxr, int *NGyl,
    int *NGyr, int *NGzl, int *NGzr, int *ier);

extern "C" void FORTRAN_NAME(gfldproblem_analyticresid)(
    Real *ecres, Real *HIres, Real *HeIres, Real *HeIIres, Real *Er, Real *ec, Real *HI, Real *HeI,
    Real *HeII, Real *Er0, Real *ec0, Real *HI0, Real *HeI0, Real *HeII0, Real *dt, Real *vx,
    Real *vy, Real *vz, Real *rho, Real *eh, Real *src_Er, Real *src_ec, Real *src_HI,
    Real *src_HeI, Real *src_HeII, Real *gamma, Real *HFrac, int *Model, int *DualEnergy, FLOAT *a,
    FLOAT *adot, Real *CompA, Real *Comp_xray, Real *Comp_temp, Real *IsE, Real *IsEsHI,
    Real *IsEsHInu, Real *IsEsHeI, Real *IsEsHeInu, Real *IsEsHeII, Real *IsEsHeIInu,
    int *NTempBins, Real *TempStart, Real *TempEnd, Real *k1Tb, Real *k2Tb, Real *k3Tb, Real *k4Tb,
    Real *k5Tb, Real *k6Tb, Real *ceHITb, Real *ceHeITb, Real *ceHeIITb, Real *ciHITb,
    Real *ciHeITb, Real *ciHeISTb, Real *ciHeIITb, Real *reHIITb, Real *reHeII1Tb, Real *reHeII2Tb,
    Real *reHeIIITb, Real *bremTb, Real *aUnits, Real *DenUnits, Real *VelUnits, Real *LenUnits,
    Real *TimeUnits, Real *ErUnits, Real *ecUnits, Real *NiUnits, Real *ecScale, int *Nchem,
    int *Nx, int *Ny, int *Nz, int *NGxl, int *NGxr, int *NGyl, int *NGyr, int *NGzl, int *NGzr,
    int *ier);

/* C++ interface wrappers */
/* These are each designed to extract as much relevant information 
   as possible from the gFLDProblem class, so that the argument 
   lists are simplified to only the relevant input/output arguments. */

/********/
// Populates the 7/5/3-point (3D/2D/1D) Schur-complement stencil matrix matentries
// for the implicit gray FLD diffusion operator using flux limiter LimType, physical
// timestep dt [s], expansion factor a, and implicitness theta. Inputs Er, Er0
// [ErUnits], Temperature [K], sigA (OpacityE) [cm^-1], and diagonal Schur adjustment
// adjvec reside on the host ghosted subdomain; returns Fortran status (1=SUCCESS,
// 0=FAIL).
int gFLDProblem::MatrixEntries(double *matentries, Real *Er, Real *Er0, Real *Temperature,
                               Real *sigA, Real *adjvec) {
  int xrface = (OnBdry[0][1]) ? 1 : 0;
  int yrface = (OnBdry[1][1]) ? 1 : 0;
  int zrface = (OnBdry[2][1]) ? 1 : 0;
  // Expand 1-based Fortran solver bounds onto Dirichlet faces (BdryType == 1) for HYPRE.
  int x0s = 1, x0e = LocDims[0], x1s = 1, x1e = LocDims[1], x2s = 1, x2e = LocDims[2];
  x0s -= (OnBdry[0][0] && (BdryType[0][0] == 1)) ? 1 : 0;
  x0e += (OnBdry[0][1] && (BdryType[0][1] == 1)) ? 1 : 0;
  x1s -= (OnBdry[1][0] && (BdryType[1][0] == 1)) ? 1 : 0;
  x1e += (OnBdry[1][1] && (BdryType[1][1] == 1)) ? 1 : 0;
  x2s -= (OnBdry[2][0] && (BdryType[2][0] == 1)) ? 1 : 0;
  x2e += (OnBdry[2][1] && (BdryType[2][1] == 1)) ? 1 : 0;
  int ier;
  if (rank == 3) {
    FORTRAN_NAME(gfldproblem_matrixentries_3d)
    (matentries, Er, Er0, Temperature, sigA, adjvec, &LimType, &dt, &a, &theta, &aUnits, &LenUnits,
     &ErUnits, &dx[0], &dx[1], &dx[2], &x0s, &x0e, &x1s, &x1e, &x2s, &x2e, &LocDims[0], &LocDims[1],
     &LocDims[2], &GhDims[0][0], &GhDims[0][1], &GhDims[1][0], &GhDims[1][1], &GhDims[2][0],
     &GhDims[2][1], &xrface, &yrface, &zrface, &Model, &ier);
    return (ier);
  } else if (rank == 2) {
    FORTRAN_NAME(gfldproblem_matrixentries_2d)
    (matentries, Er, Er0, Temperature, sigA, adjvec, &LimType, &dt, &a, &theta, &aUnits, &LenUnits,
     &ErUnits, &dx[0], &dx[1], &x0s, &x0e, &x1s, &x1e, &LocDims[0], &LocDims[1], &GhDims[0][0],
     &GhDims[0][1], &GhDims[1][0], &GhDims[1][1], &xrface, &yrface, &Model, &ier);
    return (ier);
  } else {
    FORTRAN_NAME(gfldproblem_matrixentries_1d)
    (matentries, Er, Er0, Temperature, sigA, adjvec, &LimType, &dt, &a, &theta, &aUnits, &LenUnits,
     &ErUnits, &dx[0], &x0s, &x0e, &LocDims[0], &GhDims[0][0], &GhDims[0][1], &xrface, &Model,
     &ier);
    return (ier);
  }
}

/********/
// Applies external domain boundary conditions (periodic=0, Dirichlet=1, Neumann=2)
// to the assembled Schur-complement stencil matentries and ghosted radiation RHS
// rhsentries, dispatched by problem rank (1D/2D/3D). Uses dx [code], LenUnits,
// ErUnits, aUnits, and expansion factor a on host arrays; returns ier (1=SUCCESS,
// 0=FAIL).
int gFLDProblem::SetNewtonBCs(double *matentries, Real *rhsentries) {
  int xlface = (OnBdry[0][0]) ? 1 : 0;
  int xrface = (OnBdry[0][1]) ? 1 : 0;
  int ylface = (OnBdry[1][0]) ? 1 : 0;
  int yrface = (OnBdry[1][1]) ? 1 : 0;
  int zlface = (OnBdry[2][0]) ? 1 : 0;
  int zrface = (OnBdry[2][1]) ? 1 : 0;
  // Expand 1-based Fortran solver bounds onto Dirichlet faces (BdryType == 1) for HYPRE.
  int x0s = 1, x0e = LocDims[0], x1s = 1, x1e = LocDims[1], x2s = 1, x2e = LocDims[2];
  x0s -= (OnBdry[0][0] && (BdryType[0][0] == 1)) ? 1 : 0;
  x0e += (OnBdry[0][1] && (BdryType[0][1] == 1)) ? 1 : 0;
  x1s -= (OnBdry[1][0] && (BdryType[1][0] == 1)) ? 1 : 0;
  x1e += (OnBdry[1][1] && (BdryType[1][1] == 1)) ? 1 : 0;
  x2s -= (OnBdry[2][0] && (BdryType[2][0] == 1)) ? 1 : 0;
  x2e += (OnBdry[2][1] && (BdryType[2][1] == 1)) ? 1 : 0;
  int ier;
  if (rank == 3) {
    FORTRAN_NAME(gfldproblem_setnewtonbcs_3d)
    (matentries, rhsentries, &a, &aUnits, &LenUnits, &ErUnits, &dx[0], &dx[1], &dx[2], &x0s, &x0e,
     &x1s, &x1e, &x2s, &x2e, &LocDims[0], &LocDims[1], &LocDims[2], &GhDims[0][0], &GhDims[0][1],
     &GhDims[1][0], &GhDims[1][1], &GhDims[2][0], &GhDims[2][1], &BdryType[0][0], &BdryType[0][1],
     &BdryType[1][0], &BdryType[1][1], &BdryType[2][0], &BdryType[2][1], &xlface, &xrface, &ylface,
     &yrface, &zlface, &zrface, &ier);
    return (ier);
  } else if (rank == 2) {
    FORTRAN_NAME(gfldproblem_setnewtonbcs_2d)
    (matentries, rhsentries, &a, &aUnits, &LenUnits, &ErUnits, &dx[0], &dx[1], &x0s, &x0e, &x1s,
     &x1e, &LocDims[0], &LocDims[1], &GhDims[0][0], &GhDims[0][1], &GhDims[1][0], &GhDims[1][1],
     &BdryType[0][0], &BdryType[0][1], &BdryType[1][0], &BdryType[1][1], &xlface, &xrface, &ylface,
     &yrface, &ier);
    return (ier);
  } else {
    FORTRAN_NAME(gfldproblem_setnewtonbcs_1d)
    (matentries, rhsentries, &a, &aUnits, &LenUnits, &ErUnits, &dx[0], &x0s, &x0e, &LocDims[0],
     &GhDims[0][0], &GhDims[0][1], &BdryType[0][0], &BdryType[0][1], &xlface, &xrface, &ier);
    return (ier);
  }
}

/********/
// Evaluates the spatially diffusive radiation RHS -a^-2 * Div(D(Eg)*Grad(Eg)) into
// drhs (same ghosted layout as Er) for rank 1, 2, or 3 using flux limiter LimType.
// Inputs Er, Er0 [ErUnits], Temperature [K], and sigA (OpacityE) [cm^-1] must have
// updated ghost zones on host; external face flags enable boundary transport
// corrections. Returns Fortran status ier (1=SUCCESS, 0=FAIL).
int gFLDProblem::DiffRHS(Real *drhs, Real *Er, Real *Er0, Real *Temperature, Real *sigA) {
  int xlface = (OnBdry[0][0]) ? 1 : 0;
  int xrface = (OnBdry[0][1]) ? 1 : 0;
  int ylface = (OnBdry[1][0]) ? 1 : 0;
  int yrface = (OnBdry[1][1]) ? 1 : 0;
  int zlface = (OnBdry[2][0]) ? 1 : 0;
  int zrface = (OnBdry[2][1]) ? 1 : 0;
  int ier;
  if (rank == 3) {
    FORTRAN_NAME(gfldproblem_diffrhs_3d)
    (drhs, Er, Er0, Temperature, sigA, &LimType, &a, &aUnits, &LenUnits, &ErUnits, &dx[0], &dx[1],
     &dx[2], &LocDims[0], &LocDims[1], &LocDims[2], &GhDims[0][0], &GhDims[0][1], &GhDims[1][0],
     &GhDims[1][1], &GhDims[2][0], &GhDims[2][1], &xlface, &xrface, &ylface, &yrface, &zlface,
     &zrface, &Model, &ier);
    return (ier);
  } else if (rank == 2) {
    FORTRAN_NAME(gfldproblem_diffrhs_2d)
    (drhs, Er, Er0, Temperature, sigA, &LimType, &a, &aUnits, &LenUnits, &ErUnits, &dx[0], &dx[1],
     &LocDims[0], &LocDims[1], &GhDims[0][0], &GhDims[0][1], &GhDims[1][0], &GhDims[1][1], &xlface,
     &xrface, &ylface, &yrface, &Model, &ier);
    return (ier);
  } else {
    FORTRAN_NAME(gfldproblem_diffrhs_1d)
    (drhs, Er, Er0, Temperature, sigA, &LimType, &a, &aUnits, &LenUnits, &ErUnits, &dx[0],
     &LocDims[0], &GhDims[0][0], &GhDims[0][1], &xlface, &xrface, &Model, &ier);
    return (ier);
  }
}

/********/
// Computes cell-local reaction, emission/absorption, Compton, and expansion RHS
// terms for radiation, gas-energy correction, and Nchem in {0, 1, 3} species via
// gfldproblem_localrhs. Inputs/outputs use solver-scaled units (ErUnits, ecUnits,
// NiUnits), Temperature [K], CGS time [s], and adot [s^-1] on host arrays, passing
// private CGS-rescaled cgs_* rate tables so CoolData/RateData globals stay
// unmodified. Returns Fortran status ier (1=SUCCESS, 0=FAIL).
int gFLDProblem::LocalRHS(Real *rhs_Er, Real *rhs_ec, Real *rhs_HI, Real *rhs_HeI, Real *rhs_HeII,
                          Real *src_Er, Real *src_ec, Real *src_HI, Real *src_HeI, Real *src_HeII,
                          Real *time, Real *ec, Real *Er, Real *Temperature, Real *kappaP,
                          Real *kappaE, Real *nHI, Real *nHeI, Real *nHeII) {
  int ier;
  FORTRAN_NAME(gfldproblem_localrhs)
  (rhs_Er, rhs_ec, rhs_HI, rhs_HeI, rhs_HeII, src_Er, src_ec, src_HI, src_HeI, src_HeII, time, vx,
   vy, vz, rho, ec, Er, nHI, nHeI, nHeII, Temperature, eh, kappaP, kappaE, &a, &adot, &Gamma,
   &HFrac, &Model, &AnalyticChem, &ESpectrum, &cgs_comp, &CoolData.comp_xray, &CoolData.temp_xray,
   &intSigE, &intSigESigHI, &intSigESigHInu, &intSigESigHeI, &intSigESigHeInu, &intSigESigHeII,
   &intSigESigHeIInu, &CoolData.NumberOfTemperatureBins, &CoolData.TemperatureStart,
   &CoolData.TemperatureEnd, cgs_k1.data(), cgs_k2.data(), cgs_k3.data(), cgs_k4.data(),
   cgs_k5.data(), cgs_k6.data(), cgs_ceHI.data(), cgs_ceHeI.data(), cgs_ceHeII.data(),
   cgs_ciHI.data(), cgs_ciHeI.data(), cgs_ciHeIS.data(), cgs_ciHeII.data(), cgs_reHII.data(),
   cgs_reHeII1.data(), cgs_reHeII2.data(), cgs_reHeIII.data(), cgs_brem.data(), &cgs_piHI,
   &cgs_piHeI, &cgs_piHeII, &aUnits, &DenUnits, &VelUnits, &LenUnits, &ErUnits, &ecUnits, &NiUnits,
   &ecScale, &Nchem, &dx[0], &dx[1], &dx[2], &LocDims[0], &LocDims[1], &LocDims[2], &GhDims[0][0],
   &GhDims[0][1], &GhDims[1][0], &GhDims[1][1], &GhDims[2][0], &GhDims[2][1], &ier);
  return (ier);
}

/********/
// Computes cell-local analytic Jacobian blocks (*jac_*, solver-scaled units) for the
// coupled radiation, gas-energy correction, and active chemical species system via
// gfldproblem_localjac. Passes DualEnergyFormalism as an integer flag, power-law
// opacity coefficients, and private CGS-rescaled cgs_* rate tables on host arrays
// (time [s], adot [s^-1]). Returns Fortran status ier (1=SUCCESS, 0=FAIL).
int gFLDProblem::LocalJac(Real *Erjac_Er, Real *Erjac_ec, Real *Erjac_HI, Real *Erjac_HeI,
                          Real *Erjac_HeII, Real *ecjac_Er, Real *ecjac_ec, Real *ecjac_HI,
                          Real *ecjac_HeI, Real *ecjac_HeII, Real *HIjac_Er, Real *HIjac_ec,
                          Real *HIjac_HI, Real *HIjac_HeI, Real *HIjac_HeII, Real *HeIjac_Er,
                          Real *HeIjac_ec, Real *HeIjac_HI, Real *HeIjac_HeI, Real *HeIjac_HeII,
                          Real *HeIIjac_Er, Real *HeIIjac_ec, Real *HeIIjac_HI, Real *HeIIjac_HeI,
                          Real *HeIIjac_HeII, Real *time, Real *Er, Real *ec, Real *nHI, Real *nHeI,
                          Real *nHeII) {
  int ier;
  int dualenergy = (DualEnergyFormalism) ? 1 : 0;
  FORTRAN_NAME(gfldproblem_localjac)
  (Erjac_Er, Erjac_ec, Erjac_HI, Erjac_HeI, Erjac_HeII, ecjac_Er, ecjac_ec, ecjac_HI, ecjac_HeI,
   ecjac_HeII, HIjac_Er, HIjac_ec, HIjac_HI, HIjac_HeI, HIjac_HeII, HeIjac_Er, HeIjac_ec, HeIjac_HI,
   HeIjac_HeI, HeIjac_HeII, HeIIjac_Er, HeIIjac_ec, HeIIjac_HI, HeIIjac_HeI, HeIIjac_HeII, time, Er,
   ec, nHI, nHeI, nHeII, eh, rho, vx, vy, vz, &Nchem, &HFrac, &Model, &ESpectrum, &ProblemType,
   &dualenergy, &a, &adot, &cgs_comp, &CoolData.comp_xray, &CoolData.temp_xray, &intSigE,
   &intSigESigHI, &intSigESigHInu, &intSigESigHeI, &intSigESigHeInu, &intSigESigHeII,
   &intSigESigHeIInu, &PlanckOpacityC0, &PlanckOpacityC1, &PlanckOpacityC2, &PlanckOpacityC3,
   &PlanckOpacityC4, &EnergyOpacityC0, &EnergyOpacityC1, &EnergyOpacityC2, &EnergyOpacityC3,
   &EnergyOpacityC4, &Gamma, &CoolData.NumberOfTemperatureBins, &CoolData.TemperatureStart,
   &CoolData.TemperatureEnd, cgs_k1.data(), cgs_k2.data(), cgs_k3.data(), cgs_k4.data(),
   cgs_k5.data(), cgs_k6.data(), cgs_ceHI.data(), cgs_ceHeI.data(), cgs_ceHeII.data(),
   cgs_ciHI.data(), cgs_ciHeI.data(), cgs_ciHeIS.data(), cgs_ciHeII.data(), cgs_reHII.data(),
   cgs_reHeII1.data(), cgs_reHeII2.data(), cgs_reHeIII.data(), cgs_brem.data(), &cgs_piHI,
   &cgs_piHeI, &cgs_piHeII, &aUnits, &DenUnits, &VelUnits, &LenUnits, &ErUnits, &ecUnits, &NiUnits,
   &ecScale, &dx[0], &dx[1], &dx[2], &LocDims[0], &LocDims[1], &LocDims[2], &GhDims[0][0],
   &GhDims[0][1], &GhDims[1][0], &GhDims[1][1], &GhDims[2][0], &GhDims[2][1], &ier);
  return (ier);
}

/********/
int gFLDProblem::BlockSolve(Real *Amat, Real *xvec, Real *bvec, int *N, int *M) {
  int ier;
  FORTRAN_NAME(blocksolve)(Amat, xvec, bvec, N, M, &ier);
  return (ier);
}

/********/
// Evaluates Planck-mean (kappaP) and energy-mean (kappaE) opacities [cm^-1] on the
// host ghosted subdomain from photoionization cross-section ratios (default) or
// power-law density/temperature fits (Model 10, 20-29); Models 0 and 3 zero kappaE.
// Returns Fortran status ier (1=SUCCESS, 0=FAIL).
int gFLDProblem::Opacity(Real *kappaP, Real *kappaE, Real *time, Real *n_HI, Real *n_HeI,
                         Real *n_HeII, Real *Temperature) {
  int ier;
  FORTRAN_NAME(gfldproblem_opacity)
  (kappaP, kappaE, time, rho, n_HI, n_HeI, n_HeII, Temperature, &a, &Model, &intSigE, &intSigESigHI,
   &intSigESigHInu, &intSigESigHeI, &intSigESigHeInu, &intSigESigHeII, &intSigESigHeIInu,
   &PlanckOpacityC0, &PlanckOpacityC1, &PlanckOpacityC2, &PlanckOpacityC3, &PlanckOpacityC4,
   &EnergyOpacityC0, &EnergyOpacityC1, &EnergyOpacityC2, &EnergyOpacityC3, &EnergyOpacityC4,
   &aUnits, &DenUnits, &LenUnits, &TimeUnits, &NiUnits, &Nchem, &LocDims[0], &LocDims[1],
   &LocDims[2], &GhDims[0][0], &GhDims[0][1], &GhDims[1][0], &GhDims[1][1], &GhDims[2][0],
   &GhDims[2][1], &EdgeVals[0][0], &EdgeVals[0][1], &EdgeVals[1][0], &EdgeVals[1][1],
   &EdgeVals[2][0], &EdgeVals[2][1], &ier);
  return (ier);
}

/********/
// Fills external radiation emissivity source Ersrc on the host ghosted subdomain
// via gfldproblem_radiationsource, unpacking IonizationParms[0..4] (NGammaDot,
// EtaRadius, and comoving EtaCenter[0..2]) and comoving subdomain EdgeVals.
// Returns Fortran status ier (1=SUCCESS, 0=FAIL).
int gFLDProblem::RadiationSource(Real *Ersrc, Real *time, Real *Er, Real *ec, Real *n_HI,
                                 Real *n_HeI, Real *n_HeII, Real *Temperature) {
  int ier;
  FORTRAN_NAME(gfldproblem_radiationsource)
  (Ersrc, time, Er, ec, n_HI, n_HeI, n_HeII, Temperature, rho, eh, vx, vy, vz, &a, &Model,
   &ProblemType, &Nchem, &HFrac, &ESpectrum, &IonizationParms[0], &IonizationParms[1],
   &IonizationParms[2], &IonizationParms[3], &IonizationParms[4], &aUnits, &DenUnits, &VelUnits,
   &LenUnits, &TimeUnits, &ErUnits, &ecUnits, &NiUnits, &LocDims[0], &LocDims[1], &LocDims[2],
   &GhDims[0][0], &GhDims[0][1], &GhDims[1][0], &GhDims[1][1], &GhDims[2][0], &GhDims[2][1],
   &EdgeVals[0][0], &EdgeVals[0][1], &EdgeVals[1][0], &EdgeVals[1][1], &EdgeVals[2][0],
   &EdgeVals[2][1], &ier);
  return (ier);
}

/********/
// Fills external gas-energy correction source ecsrc on the host ghosted subdomain
// via gfldproblem_gasenergysource (zero unless ProblemType == 416), passing
// comoving subdomain EdgeVals and unit factors. Returns ier (1=SUCCESS, 0=FAIL).
int gFLDProblem::GasEnergySource(Real *ecsrc, Real *time, Real *Er, Real *ec, Real *n_HI,
                                 Real *n_HeI, Real *n_HeII, Real *Temperature) {
  int ier;
  FORTRAN_NAME(gfldproblem_gasenergysource)
  (ecsrc, time, Er, ec, n_HI, n_HeI, n_HeII, Temperature, rho, eh, vx, vy, vz, &a, &Model,
   &ProblemType, &Nchem, &HFrac, &aUnits, &DenUnits, &VelUnits, &LenUnits, &TimeUnits, &ErUnits,
   &ecUnits, &NiUnits, &LocDims[0], &LocDims[1], &LocDims[2], &GhDims[0][0], &GhDims[0][1],
   &GhDims[1][0], &GhDims[1][1], &GhDims[2][0], &GhDims[2][1], &EdgeVals[0][0], &EdgeVals[0][1],
   &EdgeVals[1][0], &EdgeVals[1][1], &EdgeVals[2][0], &EdgeVals[2][1], &ier);
  return (ier);
}

/********/
// Fills external chemical species source arrays (HIsrc, HeIsrc, HeIIsrc) on the
// host ghosted subdomain via gfldproblem_chemistrysource (zeroed for active
// Nchem in {1, 3}), passing comoving EdgeVals and unit factors. Returns ier
// (1=SUCCESS, 0=FAIL).
int gFLDProblem::ChemistrySource(Real *HIsrc, Real *HeIsrc, Real *HeIIsrc, Real *time, Real *Er,
                                 Real *ec, Real *n_HI, Real *n_HeI, Real *n_HeII,
                                 Real *Temperature) {
  int ier;
  FORTRAN_NAME(gfldproblem_chemistrysource)
  (HIsrc, HeIsrc, HeIIsrc, time, Er, ec, n_HI, n_HeI, n_HeII, Temperature, rho, eh, vx, vy, vz, &a,
   &Model, &Nchem, &HFrac, &aUnits, &DenUnits, &VelUnits, &LenUnits, &TimeUnits, &ErUnits, &ecUnits,
   &NiUnits, &LocDims[0], &LocDims[1], &LocDims[2], &GhDims[0][0], &GhDims[0][1], &GhDims[1][0],
   &GhDims[1][1], &GhDims[2][0], &GhDims[2][1], &EdgeVals[0][0], &EdgeVals[0][1], &EdgeVals[1][0],
   &EdgeVals[1][1], &EdgeVals[2][0], &EdgeVals[2][1], &ier);
  return (ier);
}

/********/
// Updates u in place on host with a cell-local Gauss-Seidel initial guess for the
// quasi-steady-state reaction system over physical timestep deltat [s] via
// gfldproblem_analyticinitguess. Requires extsrc to be populated by a prior
// ComputeRHS call; uses solver-scaled u/extsrc arrays and private CGS-rescaled
// cgs_* rate tables. Returns Fortran status ier (1=SUCCESS, 0=FAIL).
int gFLDProblem::AnalyticInitGuess(EnzoVector *u, Real deltat) {
  int ier;
  int dualenergy = (DualEnergyFormalism) ? 1 : 0;
  Real *Er = u->GetData(0);
  Real *ec = u->GetData(1);
  Real *HI = u->GetData(2);
  Real *HeI = u->GetData(3);
  Real *HeII = u->GetData(4);
  Real *Ersrc = extsrc->GetData(0);
  Real *ecsrc = extsrc->GetData(1);
  Real *HIsrc = extsrc->GetData(2);
  Real *HeIsrc = extsrc->GetData(3);
  Real *HeIIsrc = extsrc->GetData(4);
  FORTRAN_NAME(gfldproblem_analyticinitguess)
  (Er, ec, HI, HeI, HeII, &deltat, vx, vy, vz, rho, eh, Ersrc, ecsrc, HIsrc, HeIsrc, HeIIsrc,
   &Gamma, &HFrac, &Model, &ESpectrum, &dualenergy, &a, &adot, &cgs_comp, &CoolData.comp_xray,
   &CoolData.temp_xray, &intSigE, &intSigESigHI, &intSigESigHInu, &intSigESigHeI, &intSigESigHeInu,
   &intSigESigHeII, &intSigESigHeIInu, &CoolData.NumberOfTemperatureBins,
   &CoolData.TemperatureStart, &CoolData.TemperatureEnd, cgs_k1.data(), cgs_k2.data(),
   cgs_k3.data(), cgs_k4.data(), cgs_k5.data(), cgs_k6.data(), cgs_ceHI.data(), cgs_ceHeI.data(),
   cgs_ceHeII.data(), cgs_ciHI.data(), cgs_ciHeI.data(), cgs_ciHeIS.data(), cgs_ciHeII.data(),
   cgs_reHII.data(), cgs_reHeII1.data(), cgs_reHeII2.data(), cgs_reHeIII.data(), cgs_brem.data(),
   &aUnits, &DenUnits, &VelUnits, &LenUnits, &TimeUnits, &ErUnits, &ecUnits, &NiUnits, &ecScale,
   &Nchem, &dx[0], &dx[1], &dx[2], &LocDims[0], &LocDims[1], &LocDims[2], &GhDims[0][0],
   &GhDims[0][1], &GhDims[1][0], &GhDims[1][1], &GhDims[2][0], &GhDims[2][1], &ier);
  return (ier);
}

/********/
// Evaluates cell-local analytical reaction residuals fu = u - u_analytical for
// gas-energy correction and active chemistry components (indices 1..4; leaves
// radiation component 0 untouched) over physical timestep deltat [s] via
// gfldproblem_analyticresid. Inputs u0, u, extsrc, and output fu are host arrays
// in solver-scaled units; uses private CGS-rescaled cgs_* tables. Returns Fortran
// status ier (1=SUCCESS, 0=FAIL).
int gFLDProblem::AnalyticResid(EnzoVector *u0, EnzoVector *u, EnzoVector *fu, Real deltat) {
  int ier;
  int dualenergy = (DualEnergyFormalism) ? 1 : 0;
  Real *Er0 = u0->GetData(0);
  Real *ec0 = u0->GetData(1);
  Real *HI0 = u0->GetData(2);
  Real *HeI0 = u0->GetData(3);
  Real *HeII0 = u0->GetData(4);
  Real *Er = u->GetData(0);
  Real *ec = u->GetData(1);
  Real *HI = u->GetData(2);
  Real *HeI = u->GetData(3);
  Real *HeII = u->GetData(4);
  Real *ecres = fu->GetData(1);
  Real *HIres = fu->GetData(2);
  Real *HeIres = fu->GetData(3);
  Real *HeIIres = fu->GetData(4);
  Real *Ersrc = extsrc->GetData(0);
  Real *ecsrc = extsrc->GetData(1);
  Real *HIsrc = extsrc->GetData(2);
  Real *HeIsrc = extsrc->GetData(3);
  Real *HeIIsrc = extsrc->GetData(4);
  FORTRAN_NAME(gfldproblem_analyticresid)
  (ecres, HIres, HeIres, HeIIres, Er, ec, HI, HeI, HeII, Er0, ec0, HI0, HeI0, HeII0, &deltat, vx,
   vy, vz, rho, eh, Ersrc, ecsrc, HIsrc, HeIsrc, HeIIsrc, &Gamma, &HFrac, &Model, &dualenergy, &a,
   &adot, &cgs_comp, &CoolData.comp_xray, &CoolData.temp_xray, &intSigE, &intSigESigHI,
   &intSigESigHInu, &intSigESigHeI, &intSigESigHeInu, &intSigESigHeII, &intSigESigHeIInu,
   &CoolData.NumberOfTemperatureBins, &CoolData.TemperatureStart, &CoolData.TemperatureEnd,
   cgs_k1.data(), cgs_k2.data(), cgs_k3.data(), cgs_k4.data(), cgs_k5.data(), cgs_k6.data(),
   cgs_ceHI.data(), cgs_ceHeI.data(), cgs_ceHeII.data(), cgs_ciHI.data(), cgs_ciHeI.data(),
   cgs_ciHeIS.data(), cgs_ciHeII.data(), cgs_reHII.data(), cgs_reHeII1.data(), cgs_reHeII2.data(),
   cgs_reHeIII.data(), cgs_brem.data(), &aUnits, &DenUnits, &VelUnits, &LenUnits, &TimeUnits,
   &ErUnits, &ecUnits, &NiUnits, &ecScale, &Nchem, &LocDims[0], &LocDims[1], &LocDims[2],
   &GhDims[0][0], &GhDims[0][1], &GhDims[1][0], &GhDims[1][1], &GhDims[2][0], &GhDims[2][1], &ier);
  return (ier);
}

#endif
