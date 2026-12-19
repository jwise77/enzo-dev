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
    double *matentries, Real *Er, Real *Er0, Real *Temp, Real *kappaE, Real *adjvec, Eint *LimType,
    Real *dt, FLOAT *a, Real *theta, Real *aUnits, Real *LenUnits, Real *ErUnits, Real *dx,
    Real *dy, Real *dz, Eint *x0s, Eint *x0e, Eint *x1s, Eint *x1e, Eint *x2s, Eint *x2e, Eint *Nx,
    Eint *Ny, Eint *Nz, Eint *NGxl, Eint *NGxr, Eint *NGyl, Eint *NGyr, Eint *NGzl, Eint *NGzr,
    Eint *xrface, Eint *yrface, Eint *zrface, Eint *Model, Eint *ier);

extern "C" void FORTRAN_NAME(gfldproblem_matrixentries_2d)(
    double *matentries, Real *Er, Real *Er0, Real *Temp, Real *kappaE, Real *adjvec, Eint *LimType,
    Real *dt, FLOAT *a, Real *theta, Real *aUnits, Real *LenUnits, Real *ErUnits, Real *dx,
    Real *dy, Eint *x0s, Eint *x0e, Eint *x1s, Eint *x1e, Eint *Nx, Eint *Ny, Eint *NGxl,
    Eint *NGxr, Eint *NGyl, Eint *NGyr, Eint *xrface, Eint *yrface, Eint *Model, Eint *ier);

extern "C" void FORTRAN_NAME(gfldproblem_matrixentries_1d)(
    double *matentries, Real *Er, Real *Er0, Real *Temp, Real *kappaE, Real *adjvec, Eint *LimType,
    Real *dt, FLOAT *a, Real *theta, Real *aUnits, Real *LenUnits, Real *ErUnits, Real *dx,
    Eint *x0s, Eint *x0e, Eint *Nx, Eint *NGxl, Eint *NGxr, Eint *xrface, Eint *Model, Eint *ier);

extern "C" void FORTRAN_NAME(gfldproblem_setnewtonbcs_3d)(
    double *matentries, Real *rhsentries, FLOAT *a, Real *aUnits, Real *LenUnits, Real *ErUnits,
    Real *dx, Real *dy, Real *dz, Eint *x0s, Eint *x0e, Eint *x1s, Eint *x1e, Eint *x2s, Eint *x2e,
    Eint *Nx, Eint *Ny, Eint *Nz, Eint *NGxl, Eint *NGxr, Eint *NGyl, Eint *NGyr, Eint *NGzl,
    Eint *NGzr, Eint *BCxL, Eint *BCxR, Eint *BCyL, Eint *BCyR, Eint *BCzL, Eint *BCzR,
    Eint *xlface, Eint *xrface, Eint *ylface, Eint *yrface, Eint *zlface, Eint *zrface, Eint *ier);

extern "C" void FORTRAN_NAME(gfldproblem_setnewtonbcs_2d)(
    double *matentries, Real *rhsentries, FLOAT *a, Real *aUnits, Real *LenUnits, Real *ErUnits,
    Real *dx, Real *dy, Eint *x0s, Eint *x0e, Eint *x1s, Eint *x1e, Eint *Nx, Eint *Ny, Eint *NGxl,
    Eint *NGxr, Eint *NGyl, Eint *NGyr, Eint *BCxL, Eint *BCxR, Eint *BCyL, Eint *BCyR,
    Eint *xlface, Eint *xrface, Eint *ylface, Eint *yrface, Eint *ier);

extern "C" void FORTRAN_NAME(gfldproblem_setnewtonbcs_1d)(double *matentries, Real *rhsentries,
                                                          FLOAT *a, Real *aUnits, Real *LenUnits,
                                                          Real *ErUnits, Real *dx, Eint *x0s,
                                                          Eint *x0e, Eint *Nx, Eint *NGxl,
                                                          Eint *NGxr, Eint *BCxL, Eint *BCxR,
                                                          Eint *xlface, Eint *xrface, Eint *ier);

extern "C" void FORTRAN_NAME(gfldproblem_diffrhs_3d)(
    Real *drhs, Real *Er, Real *Er0, Real *Temp, Real *kappaE, Eint *LimType, FLOAT *a,
    Real *aUnits, Real *LenUnits, Real *ErUnits, Real *dx, Real *dy, Real *dz, Eint *Nx, Eint *Ny,
    Eint *Nz, Eint *NGxl, Eint *NGxr, Eint *NGyl, Eint *NGyr, Eint *NGzl, Eint *NGzr, Eint *xlface,
    Eint *xrface, Eint *ylface, Eint *yrface, Eint *zlface, Eint *zrface, Eint *Model, Eint *ier);

extern "C" void FORTRAN_NAME(gfldproblem_diffrhs_2d)(Real *drhs, Real *Er, Real *Er0, Real *Temp,
                                                     Real *kappaE, Eint *LimType, FLOAT *a,
                                                     Real *aUnits, Real *LenUnits, Real *ErUnits,
                                                     Real *dx, Real *dy, Eint *Nx, Eint *Ny,
                                                     Eint *NGxl, Eint *NGxr, Eint *NGyl, Eint *NGyr,
                                                     Eint *xlface, Eint *xrface, Eint *ylface,
                                                     Eint *yrface, Eint *Model, Eint *ier);

extern "C" void FORTRAN_NAME(gfldproblem_diffrhs_1d)(Real *drhs, Real *Er, Real *Er0, Real *Temp,
                                                     Real *kappaE, Eint *LimType, FLOAT *a,
                                                     Real *aUnits, Real *LenUnits, Real *ErUnits,
                                                     Real *dx, Eint *Nx, Eint *NGxl, Eint *NGxr,
                                                     Eint *xlface, Eint *xrface, Eint *Model,
                                                     Eint *ier);

extern "C" void FORTRAN_NAME(gfldproblem_localrhs)(
    Real *Errhs, Real *ecrhs, Real *HIrhs, Real *HeIrhs, Real *HeIIrhs, Real *Ersrc, Real *ecsrc,
    Real *HIsrc, Real *HeIsrc, Real *HeIIsrc, Real *time, Real *vx, Real *vy, Real *vz, Real *rho,
    Real *ec, Real *Er, Real *nHI, Real *nHeI, Real *nHeII, Real *Temp, Real *eh, Real *kappaP,
    Real *kappaE, FLOAT *a, FLOAT *adot, Real *gamma, Real *hfrac, Eint *model, Eint *AnalyticChem,
    Eint *ESpectrum, Real *CompA, Real *Comp_xray, Real *Comp_temp, Real *IsE, Real *IsEsHI,
    Real *IsEsHInu, Real *IsEsHeI, Real *IsEsHeInu, Real *IsEsHeII, Real *IsEsHeIInu,
    Eint *NTempBins, Real *TempStart, Real *TempEnd, Real *k1Tb, Real *k2Tb, Real *k3Tb, Real *k4Tb,
    Real *k5Tb, Real *k6Tb, Real *ceHITb, Real *ceHeITb, Real *ceHeIITb, Real *ciHITb,
    Real *ciHeITb, Real *ciHeISTb, Real *ciHeIITb, Real *reHIITb, Real *reHeII1Tb, Real *reHeII2Tb,
    Real *reHeIIITb, Real *bremTb, Real *piHI, Real *piHeI, Real *piHeII, Real *aUnits,
    Real *DenUnits, Real *VelUnits, Real *LenUnits, Real *ErUnits, Real *ecUnits, Real *NiUnits,
    Real *ecScale, Eint *Nchem, Real *dx, Real *dy, Real *dz, Eint *Nx, Eint *Ny, Eint *Nz,
    Eint *NGxl, Eint *NGxr, Eint *NGyl, Eint *NGyr, Eint *NGzl, Eint *NGzr, Eint *ier);

extern "C" void FORTRAN_NAME(gfldproblem_localjac)(
    Real *Erjac_Er, Real *Erjac_ec, Real *Erjac_HI, Real *Erjac_HeI, Real *Erjac_HeII,
    Real *ecjac_Er, Real *ecjac_ec, Real *ecjac_HI, Real *ecjac_HeI, Real *ecjac_HeII,
    Real *HIjac_Er, Real *HIjac_ec, Real *HIjac_HI, Real *HIjac_HeI, Real *HIjac_HeII,
    Real *HeIjac_Er, Real *HeIjac_ec, Real *HeIjac_HI, Real *HeIjac_HeI, Real *HeIjac_HeII,
    Real *HeIIjac_Er, Real *HeIIjac_ec, Real *HeIIjac_HI, Real *HeIIjac_HeI, Real *HeIIjac_HeII,
    Real *time, Real *Er, Real *ec, Real *nHI, Real *nHeI, Real *nHeII, Real *eh, Real *rho,
    Real *vx, Real *vy, Real *vz, Eint *Nchem, Real *hfrac, Eint *model, Eint *ESpectrum,
    Eint *probtype, Eint *dualenergy, FLOAT *a, FLOAT *adot, Real *CompA, Real *Comp_xray,
    Real *Comp_temp, Real *IsE, Real *IsEsHI, Real *IsEsHInu, Real *IsEsHeI, Real *IsEsHeInu,
    Real *IsEsHeII, Real *IsEsHeIInu, Real *PlC0, Real *PlC1, Real *PlC2, Real *PlC3, Real *PlC4,
    Real *RoC0, Real *RoC1, Real *RoC2, Real *RoC3, Real *RoC4, Real *gamma, Eint *NTempBins,
    Real *TempStart, Real *TempEnd, Real *k1Tb, Real *k2Tb, Real *k3Tb, Real *k4Tb, Real *k5Tb,
    Real *k6Tb, Real *ceHITb, Real *ceHeITb, Real *ceHeIITb, Real *ciHITb, Real *ciHeITb,
    Real *ciHeISTb, Real *ciHeIITb, Real *reHIITb, Real *reHeII1Tb, Real *reHeII2Tb,
    Real *reHeIIITb, Real *bremTb, Real *piHI, Real *piHeI, Real *piHeII, Real *aUnits,
    Real *DenUnits, Real *VelUnits, Real *LenUnits, Real *ErUnits, Real *ecUnits, Real *NiUnits,
    Real *ecScale, Real *dx, Real *dy, Real *dz, Eint *Nx, Eint *Ny, Eint *Nz, Eint *NGxl,
    Eint *NGxr, Eint *NGyl, Eint *NGyr, Eint *NGzl, Eint *NGzr, Eint *ier);

extern "C" void FORTRAN_NAME(blocksolve)(Real *Amat, Real *xvec, Real *bvec, Eint *N, Eint *M,
                                         Eint *ier);

extern "C" void FORTRAN_NAME(gfldproblem_opacity)(
    Real *kappaP, Real *kappaE, Real *time, Real *rho, Real *n_HI, Real *n_HeI, Real *n_HeII,
    Real *Temperature, FLOAT *a, Eint *Model, Real *IsE, Real *IsEsHI, Real *IsEsHInu,
    Real *IsEsHeI, Real *IsEsHeInu, Real *IsEsHeII, Real *IsEsHeIInu, Real *PlC0, Real *PlC1,
    Real *PlC2, Real *PlC3, Real *PlC4, Real *EmC0, Real *EmC1, Real *EmC2, Real *EmC3, Real *EmC4,
    Real *aUnits, Real *DenUnits, Real *LenUnits, Real *TimeUnits, Real *NiUnits, Eint *Nchem,
    Eint *Nx, Eint *Ny, Eint *Nz, Eint *NGxl, Eint *NGxr, Eint *NGyl, Eint *NGyr, Eint *NGzl,
    Eint *NGzr, Real *x0L, Real *x0R, Real *x1L, Real *x1R, Real *x2L, Real *x2R, Eint *ier);

extern "C" void FORTRAN_NAME(gfldproblem_radiationsource)(
    Real *Ersrc, Real *time, Real *Er, Real *ec, Real *n_HI, Real *n_HeI, Real *n_HeII,
    Real *Temperature, Real *rho, Real *eh, Real *vx, Real *vy, Real *vz, FLOAT *a, Eint *Model,
    Eint *ProblemType, Eint *Nchem, Real *HFrac, Eint *ESpectrum, Real *NGammaDot, Real *EtaRadius,
    Real *EtaCenter0, Real *EtaCenter1, Real *EtaCenter2, Real *aUnits, Real *DenUnits,
    Real *VelUnits, Real *LenUnits, Real *TimeUnits, Real *ErUnits, Real *ecUnits, Real *NiUnits,
    Eint *Nx, Eint *Ny, Eint *Nz, Eint *NGxl, Eint *NGxr, Eint *NGyl, Eint *NGyr, Eint *NGzl,
    Eint *NGzr, Real *x0L, Real *x0R, Real *x1L, Real *x1R, Real *x2L, Real *x2R, Eint *ier);

extern "C" void FORTRAN_NAME(gfldproblem_gasenergysource)(
    Real *ecsrc, Real *time, Real *Er, Real *ec, Real *n_HI, Real *n_HeI, Real *n_HeII,
    Real *Temperature, Real *rho, Real *eh, Real *vx, Real *vy, Real *vz, FLOAT *a, Eint *Model,
    Eint *ProblemType, Eint *Nchem, Real *HFrac, Real *aUnits, Real *DenUnits, Real *VelUnits,
    Real *LenUnits, Real *TimeUnits, Real *ErUnits, Real *ecUnits, Real *NiUnits, Eint *Nx,
    Eint *Ny, Eint *Nz, Eint *NGxl, Eint *NGxr, Eint *NGyl, Eint *NGyr, Eint *NGzl, Eint *NGzr,
    Real *x0L, Real *x0R, Real *x1L, Real *x1R, Real *x2L, Real *x2R, Eint *ier);

extern "C" void FORTRAN_NAME(gfldproblem_chemistrysource)(
    Real *HIsrc, Real *HeIsrc, Real *HeIIsrc, Real *time, Real *Er, Real *ec, Real *n_HI,
    Real *n_HeI, Real *n_HeII, Real *Temperature, Real *rho, Real *eh, Real *vx, Real *vy, Real *vz,
    FLOAT *a, Eint *Model, Eint *Nchem, Real *HFrac, Real *aUnits, Real *DenUnits, Real *VelUnits,
    Real *LenUnits, Real *TimeUnits, Real *ErUnits, Real *ecUnits, Real *NiUnits, Eint *Nx,
    Eint *Ny, Eint *Nz, Eint *NGxl, Eint *NGxr, Eint *NGyl, Eint *NGyr, Eint *NGzl, Eint *NGzr,
    Real *x0L, Real *x0R, Real *x1L, Real *x1R, Real *x2L, Real *x2R, Eint *ier);

extern "C" void FORTRAN_NAME(gfldproblem_analyticinitguess)(
    Real *Er, Real *ec, Real *HI, Real *HeI, Real *HeII, Real *dt, Real *vx, Real *vy, Real *vz,
    Real *rho, Real *eh, Real *src_Er, Real *src_ec, Real *src_HI, Real *src_HeI, Real *src_HeII,
    Real *gamma, Real *HFrac, Eint *Model, Eint *ESpectrum, Eint *DualEnergy, FLOAT *a, FLOAT *adot,
    Real *CompA, Real *Comp_xray, Real *Comp_temp, Real *IsE, Real *IsEsHI, Real *IsEsHInu,
    Real *IsEsHeI, Real *IsEsHeInu, Real *IsEsHeII, Real *IsEsHeIInu, Eint *NTempBins,
    Real *TempStart, Real *TempEnd, Real *k1Tb, Real *k2Tb, Real *k3Tb, Real *k4Tb, Real *k5Tb,
    Real *k6Tb, Real *ceHITb, Real *ceHeITb, Real *ceHeIITb, Real *ciHITb, Real *ciHeITb,
    Real *ciHeISTb, Real *ciHeIITb, Real *reHIITb, Real *reHeII1Tb, Real *reHeII2Tb,
    Real *reHeIIITb, Real *bremTb, Real *aUnits, Real *DenUnits, Real *VelUnits, Real *LenUnits,
    Real *TimeUnits, Real *ErUnits, Real *ecUnits, Real *NiUnits, Real *ecScale, Eint *Nchem,
    Real *dx, Real *dy, Real *dz, Eint *Nx, Eint *Ny, Eint *Nz, Eint *NGxl, Eint *NGxr, Eint *NGyl,
    Eint *NGyr, Eint *NGzl, Eint *NGzr, Eint *ier);

extern "C" void FORTRAN_NAME(gfldproblem_analyticresid)(
    Real *ecres, Real *HIres, Real *HeIres, Real *HeIIres, Real *Er, Real *ec, Real *HI, Real *HeI,
    Real *HeII, Real *Er0, Real *ec0, Real *HI0, Real *HeI0, Real *HeII0, Real *dt, Real *vx,
    Real *vy, Real *vz, Real *rho, Real *eh, Real *src_Er, Real *src_ec, Real *src_HI,
    Real *src_HeI, Real *src_HeII, Real *gamma, Real *HFrac, Eint *Model, Eint *DualEnergy,
    FLOAT *a, FLOAT *adot, Real *CompA, Real *Comp_xray, Real *Comp_temp, Real *IsE, Real *IsEsHI,
    Real *IsEsHInu, Real *IsEsHeI, Real *IsEsHeInu, Real *IsEsHeII, Real *IsEsHeIInu,
    Eint *NTempBins, Real *TempStart, Real *TempEnd, Real *k1Tb, Real *k2Tb, Real *k3Tb, Real *k4Tb,
    Real *k5Tb, Real *k6Tb, Real *ceHITb, Real *ceHeITb, Real *ceHeIITb, Real *ciHITb,
    Real *ciHeITb, Real *ciHeISTb, Real *ciHeIITb, Real *reHIITb, Real *reHeII1Tb, Real *reHeII2Tb,
    Real *reHeIIITb, Real *bremTb, Real *aUnits, Real *DenUnits, Real *VelUnits, Real *LenUnits,
    Real *TimeUnits, Real *ErUnits, Real *ecUnits, Real *NiUnits, Real *ecScale, Eint *Nchem,
    Eint *Nx, Eint *Ny, Eint *Nz, Eint *NGxl, Eint *NGxr, Eint *NGyl, Eint *NGyr, Eint *NGzl,
    Eint *NGzr, Eint *ier);

/* C++ interface wrappers */
/* These are each designed to extract as much relevant information 
   as possible from the gFLDProblem class, so that the argument 
   lists are simplified to only the relevant input/output arguments. */

/********/
Eint gFLDProblem::MatrixEntries(double *matentries, Real *Er, Real *Er0, Real *Temperature,
                                Real *sigA, Real *adjvec) {
  Eint xrface = (OnBdry[0][1]) ? 1 : 0;
  Eint yrface = (OnBdry[1][1]) ? 1 : 0;
  Eint zrface = (OnBdry[2][1]) ? 1 : 0;
  Eint x0s = 1, x0e = LocDims[0], x1s = 1, x1e = LocDims[1], x2s = 1, x2e = LocDims[2];
  x0s -= (OnBdry[0][0] && (BdryType[0][0] == 1)) ? 1 : 0;
  x0e += (OnBdry[0][1] && (BdryType[0][1] == 1)) ? 1 : 0;
  x1s -= (OnBdry[1][0] && (BdryType[1][0] == 1)) ? 1 : 0;
  x1e += (OnBdry[1][1] && (BdryType[1][1] == 1)) ? 1 : 0;
  x2s -= (OnBdry[2][0] && (BdryType[2][0] == 1)) ? 1 : 0;
  x2e += (OnBdry[2][1] && (BdryType[2][1] == 1)) ? 1 : 0;
  Eint ier;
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
Eint gFLDProblem::SetNewtonBCs(double *matentries, Real *rhsentries) {
  Eint xlface = (OnBdry[0][0]) ? 1 : 0;
  Eint xrface = (OnBdry[0][1]) ? 1 : 0;
  Eint ylface = (OnBdry[1][0]) ? 1 : 0;
  Eint yrface = (OnBdry[1][1]) ? 1 : 0;
  Eint zlface = (OnBdry[2][0]) ? 1 : 0;
  Eint zrface = (OnBdry[2][1]) ? 1 : 0;
  Eint x0s = 1, x0e = LocDims[0], x1s = 1, x1e = LocDims[1], x2s = 1, x2e = LocDims[2];
  x0s -= (OnBdry[0][0] && (BdryType[0][0] == 1)) ? 1 : 0;
  x0e += (OnBdry[0][1] && (BdryType[0][1] == 1)) ? 1 : 0;
  x1s -= (OnBdry[1][0] && (BdryType[1][0] == 1)) ? 1 : 0;
  x1e += (OnBdry[1][1] && (BdryType[1][1] == 1)) ? 1 : 0;
  x2s -= (OnBdry[2][0] && (BdryType[2][0] == 1)) ? 1 : 0;
  x2e += (OnBdry[2][1] && (BdryType[2][1] == 1)) ? 1 : 0;
  Eint ier;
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
Eint gFLDProblem::DiffRHS(Real *drhs, Real *Er, Real *Er0, Real *Temperature, Real *sigA) {
  Eint xlface = (OnBdry[0][0]) ? 1 : 0;
  Eint xrface = (OnBdry[0][1]) ? 1 : 0;
  Eint ylface = (OnBdry[1][0]) ? 1 : 0;
  Eint yrface = (OnBdry[1][1]) ? 1 : 0;
  Eint zlface = (OnBdry[2][0]) ? 1 : 0;
  Eint zrface = (OnBdry[2][1]) ? 1 : 0;
  Eint ier;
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
Eint gFLDProblem::LocalRHS(Real *rhs_Er, Real *rhs_ec, Real *rhs_HI, Real *rhs_HeI, Real *rhs_HeII,
                           Real *src_Er, Real *src_ec, Real *src_HI, Real *src_HeI, Real *src_HeII,
                           Real *time, Real *ec, Real *Er, Real *Temperature, Real *kappaP,
                           Real *kappaE, Real *nHI, Real *nHeI, Real *nHeII) {
  Eint ier;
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
Eint gFLDProblem::LocalJac(Real *Erjac_Er, Real *Erjac_ec, Real *Erjac_HI, Real *Erjac_HeI,
                           Real *Erjac_HeII, Real *ecjac_Er, Real *ecjac_ec, Real *ecjac_HI,
                           Real *ecjac_HeI, Real *ecjac_HeII, Real *HIjac_Er, Real *HIjac_ec,
                           Real *HIjac_HI, Real *HIjac_HeI, Real *HIjac_HeII, Real *HeIjac_Er,
                           Real *HeIjac_ec, Real *HeIjac_HI, Real *HeIjac_HeI, Real *HeIjac_HeII,
                           Real *HeIIjac_Er, Real *HeIIjac_ec, Real *HeIIjac_HI, Real *HeIIjac_HeI,
                           Real *HeIIjac_HeII, Real *time, Real *Er, Real *ec, Real *nHI,
                           Real *nHeI, Real *nHeII) {
  Eint ier;
  Eint dualenergy = (DualEnergyFormalism) ? 1 : 0;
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
Eint gFLDProblem::BlockSolve(Real *Amat, Real *xvec, Real *bvec, Eint *N, Eint *M) {
  Eint ier;
  FORTRAN_NAME(blocksolve)(Amat, xvec, bvec, N, M, &ier);
  return (ier);
}

/********/
Eint gFLDProblem::Opacity(Real *kappaP, Real *kappaE, Real *time, Real *n_HI, Real *n_HeI,
                          Real *n_HeII, Real *Temperature) {
  Eint ier;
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
Eint gFLDProblem::RadiationSource(Real *Ersrc, Real *time, Real *Er, Real *ec, Real *n_HI,
                                  Real *n_HeI, Real *n_HeII, Real *Temperature) {
  Eint ier;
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
Eint gFLDProblem::GasEnergySource(Real *ecsrc, Real *time, Real *Er, Real *ec, Real *n_HI,
                                  Real *n_HeI, Real *n_HeII, Real *Temperature) {
  Eint ier;
  FORTRAN_NAME(gfldproblem_gasenergysource)
  (ecsrc, time, Er, ec, n_HI, n_HeI, n_HeII, Temperature, rho, eh, vx, vy, vz, &a, &Model,
   &ProblemType, &Nchem, &HFrac, &aUnits, &DenUnits, &VelUnits, &LenUnits, &TimeUnits, &ErUnits,
   &ecUnits, &NiUnits, &LocDims[0], &LocDims[1], &LocDims[2], &GhDims[0][0], &GhDims[0][1],
   &GhDims[1][0], &GhDims[1][1], &GhDims[2][0], &GhDims[2][1], &EdgeVals[0][0], &EdgeVals[0][1],
   &EdgeVals[1][0], &EdgeVals[1][1], &EdgeVals[2][0], &EdgeVals[2][1], &ier);
  return (ier);
}

/********/
Eint gFLDProblem::ChemistrySource(Real *HIsrc, Real *HeIsrc, Real *HeIIsrc, Real *time, Real *Er,
                                  Real *ec, Real *n_HI, Real *n_HeI, Real *n_HeII,
                                  Real *Temperature) {
  Eint ier;
  FORTRAN_NAME(gfldproblem_chemistrysource)
  (HIsrc, HeIsrc, HeIIsrc, time, Er, ec, n_HI, n_HeI, n_HeII, Temperature, rho, eh, vx, vy, vz, &a,
   &Model, &Nchem, &HFrac, &aUnits, &DenUnits, &VelUnits, &LenUnits, &TimeUnits, &ErUnits, &ecUnits,
   &NiUnits, &LocDims[0], &LocDims[1], &LocDims[2], &GhDims[0][0], &GhDims[0][1], &GhDims[1][0],
   &GhDims[1][1], &GhDims[2][0], &GhDims[2][1], &EdgeVals[0][0], &EdgeVals[0][1], &EdgeVals[1][0],
   &EdgeVals[1][1], &EdgeVals[2][0], &EdgeVals[2][1], &ier);
  return (ier);
}

/********/
Eint gFLDProblem::AnalyticInitGuess(EnzoVector *u, Real deltat) {
  Eint ier;
  Eint dualenergy = (DualEnergyFormalism) ? 1 : 0;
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
Eint gFLDProblem::AnalyticResid(EnzoVector *u0, EnzoVector *u, EnzoVector *fu, Real deltat) {
  Eint ier;
  Eint dualenergy = (DualEnergyFormalism) ? 1 : 0;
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
