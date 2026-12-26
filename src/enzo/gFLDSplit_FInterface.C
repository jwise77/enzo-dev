/*****************************************************************************
 *                                                                           *
 * Copyright 2009 Daniel R. Reynolds                                         *
 *                                                                           *
 * This software is released under the terms of the "Enzo Public License"    *
 * in the accompanying LICENSE file.                                         *
 *                                                                           *
 *****************************************************************************/
/***********************************************************************
/
/  Gray Flux-Limited Diffusion Split Implicit Problem Class 
/  Fortran interfaces
/
/  written by: Daniel Reynolds
/  date:       July 2009
/
/  PURPOSE: provides C++ interfaces to the relevant Fortran 
/           computational kernels
/
************************************************************************/
#ifdef TRANSFER
#include "gFLDSplit.h"

/* Fortran function prototypes */
extern "C" void FORTRAN_NAME(gfldsplit_setupsystem)(
    double *mat, double *rhs, Real *rhsnorm, Real *E0, Real *E, Real *Temp, Real *Temp0,
    Real *kappaE, Real *eta, Real *dt, FLOAT *a, FLOAT *a0, FLOAT *adot, FLOAT *adot0,
    int *ESpectrum, Real *theta, Real *aUnits, Real *LenUnits, Real *LenUnits0, Real *ErUnits,
    Real *ErUnits0, Real *NiUnits, Real *NiUnits0, int *rank, Real *dx, Real *dy, Real *dz,
    int *BCTypeXl, int *BCTypeXr, int *BCTypeYl, int *BCTypeYr, int *BCTypeZl, int *BCTypeZr,
    int *x0s, int *x0e, int *x1s, int *x1e, int *x2s, int *x2e, int *Nx, int *Ny, int *Nz,
    int *NGxl, int *NGxr, int *NGyl, int *NGyr, int *NGzl, int *NGzr, int *xlface, int *xrface,
    int *ylface, int *yrface, int *zlface, int *zrface, int *ier);

extern "C" void FORTRAN_NAME(gfldsplit_opacity)(
    Real *kappaE, Real *time, Real *rho, Real *n_HI, Real *n_HeI, Real *n_HeII, FLOAT *a,
    int *Model, Real *IsE, Real *IsEsHI, Real *IsEsHInu, Real *IsEsHeI, Real *IsEsHeInu,
    Real *IsEsHeII, Real *IsEsHeIInu, Real *EmC0, Real *EmC1, Real *EmC2, Real *aUnits,
    Real *DenUnits, Real *LenUnits, Real *TimeUnits, Real *NiUnits, int *Nchem, int *Nx, int *Ny,
    int *Nz, int *NGxl, int *NGxr, int *NGyl, int *NGyr, int *NGzl, int *NGzr, Real *x0L, Real *x0R,
    Real *x1L, Real *x1R, Real *x2L, Real *x2R, int *ier);

extern "C" void FORTRAN_NAME(gfldsplit_radiationsource)(
    Real *Ersrc, Real *time, FLOAT *a, int *ProblemType, int *ESpectrum, Real *NGammaDot,
    Real *EtaRadius, Real *EtaCenter, Real *aUnits, Real *LenUnits, Real *TimeUnits, Real *ErUnits,
    int *Nx, int *Ny, int *Nz, int *NGxl, int *NGxr, int *NGyl, int *NGyr, int *NGzl, int *NGzr,
    Real *x0L, Real *x0R, Real *x1L, Real *x1R, Real *x2L, Real *x2R, int *ier);

extern "C" void FORTRAN_NAME(gfldsplit_gasenergysource)(
    Real *ecsrc, Real *time, FLOAT *a, int *ProblemType, Real *aUnits, Real *VelUnits,
    Real *LenUnits, Real *TimeUnits, Real *ecUnits, int *Nx, int *Ny, int *Nz, int *NGxl, int *NGxr,
    int *NGyl, int *NGyr, int *NGzl, int *NGzr, Real *x0L, Real *x0R, Real *x1L, Real *x1R,
    Real *x2L, Real *x2R, int *ier);

extern "C" void FORTRAN_NAME(gfldsplit_chemistrysource)(
    Real *HIsrc, Real *HeIsrc, Real *HeIIsrc, Real *time, FLOAT *a, int *ProblemType, int *Nchem,
    Real *HFrac, Real *aUnits, Real *LenUnits, Real *TimeUnits, Real *NiUnits, int *Nx, int *Ny,
    int *Nz, int *NGxl, int *NGxr, int *NGyl, int *NGyr, int *NGzl, int *NGzr, Real *x0L, Real *x0R,
    Real *x1L, Real *x1R, Real *x2L, Real *x2R, int *ier);

extern "C" void FORTRAN_NAME(gfldsplit_analyticinitguess)(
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

extern "C" void FORTRAN_NAME(gfldsplit_analyticchemistry)(
    Real *Er, Real *ec, Real *HI, Real *HeI, Real *HeII, Real *Er0, Real *ec0, Real *HI0,
    Real *HeI0, Real *HeII0, Real *dt, Real *vx, Real *vy, Real *vz, Real *rho, Real *eh,
    Real *src_ec, Real *src_HI, Real *src_HeI, Real *src_HeII, Real *kappa, Real *gamma,
    Real *HFrac, int *Model, int *ProbType, int *DualEnergy, FLOAT *a, FLOAT *adot, Real *CompA,
    Real *Comp_xray, Real *Comp_temp, Real *IsE, Real *IsEsHI, Real *IsEsHInu, Real *IsEsHeI,
    Real *IsEsHeInu, Real *IsEsHeII, Real *IsEsHeIInu, int *NTempBins, Real *TempStart,
    Real *TempEnd, Real *k1Tb, Real *k2Tb, Real *k3Tb, Real *k4Tb, Real *k5Tb, Real *k6Tb,
    Real *ceHITb, Real *ceHeITb, Real *ceHeIITb, Real *ciHITb, Real *ciHeITb, Real *ciHeISTb,
    Real *ciHeIITb, Real *reHIITb, Real *reHeII1Tb, Real *reHeII2Tb, Real *reHeIIITb, Real *bremTb,
    Real *aUnits, Real *DenUnits, Real *VelUnits, Real *LenUnits, Real *TimeUnits, Real *ErUnits,
    Real *ecUnits, Real *NiUnits, Real *ecScale, int *Nchem, int *Nx, int *Ny, int *Nz, int *NGxl,
    int *NGxr, int *NGyl, int *NGyr, int *NGzl, int *NGzr, int *ier);

/* C++ interface wrappers */
/* These are each designed to extract as much relevant information 
   as possible from the gFLDSplit class, so that the argument 
   lists are simplified to only the relevant input/output arguments. */

/********/
int gFLDSplit::SetupSystem(double *mat, double *rhs, Real *rhsnorm, Real *E0, Real *E, Real *kappaE,
                           Real *Temp, Real *Temp0, Real *eta) {
  int xlface = (OnBdry[0][0]) ? 1 : 0;
  int xrface = (OnBdry[0][1]) ? 1 : 0;
  int ylface = (OnBdry[1][0]) ? 1 : 0;
  int yrface = (OnBdry[1][1]) ? 1 : 0;
  int zlface = (OnBdry[2][0]) ? 1 : 0;
  int zrface = (OnBdry[2][1]) ? 1 : 0;
  int x0s = 1, x0e = LocDims[0], x1s = 1, x1e = LocDims[1], x2s = 1, x2e = LocDims[2];
  int ier;
  FORTRAN_NAME(gfldsplit_setupsystem)
  (mat, rhs, rhsnorm, E0, E, Temp, Temp0, kappaE, eta, &dt, &a, &a0, &adot, &adot0, &ESpectrum,
   &theta, &aUnits, &LenUnits, &LenUnits0, &ErUnits, &ErUnits0, &NiUnits, &NiUnits0, &rank, &dx[0],
   &dx[1], &dx[2], &BdryType[0][0], &BdryType[0][1], &BdryType[1][0], &BdryType[1][1],
   &BdryType[2][0], &BdryType[2][1], &x0s, &x0e, &x1s, &x1e, &x2s, &x2e, &LocDims[0], &LocDims[1],
   &LocDims[2], &GhDims[0][0], &GhDims[0][1], &GhDims[1][0], &GhDims[1][1], &GhDims[2][0],
   &GhDims[2][1], &xlface, &xrface, &ylface, &yrface, &zlface, &zrface, &ier);

  // combine the processor-local rhsnorm values together before returning
  // (since I perform no MPI in F90 modules)
  Real rhssum = 0.0;
#ifdef USE_MPI
  MPI_Datatype DataType = enzo::mpi_type<Real>();
  MPI_Allreduce(rhsnorm, &rhssum, 1, DataType, MPI_SUM, MPI_COMM_WORLD);
#else
  rhssum = *rhsnorm;
#endif
  *rhsnorm = sqrt(rhssum);

  return (ier);
}

/********/
// Evaluates energy-mean opacity kappaE via Fortran kernel gfldsplit_opacity using time-centered
// (a, DenUnits, LenUnits, NiUnits) averaged between old/new epochs and current (aUnits,
// TimeUnits). Pulls HI/HeI/HeII from u when Nchem > 0/1, with spectral integrals intSig* and
// EnergyOpacityC0..C2. Host-only, rank-local, no MPI; returns kernel status ier.
int gFLDSplit::Opacity(Real *kappaE, Real *time, EnzoVector *u) {
  int ier;
  Real *n_HI = NULL;
  Real *n_HeI = NULL;
  Real *n_HeII = NULL;
  if (Nchem > 0)
    n_HI = u->GetData(2);
  if (Nchem > 1) {
    n_HeI = u->GetData(3);
    n_HeII = u->GetData(4);
  }
  FLOAT aval = (a + a0) * 0.5;
  Real dUn = (DenUnits + DenUnits0) * 0.5;
  Real lUn = (LenUnits + LenUnits0) * 0.5;
  Real nUn = (NiUnits + NiUnits0) * 0.5;
  FORTRAN_NAME(gfldsplit_opacity)
  (kappaE, time, rho, n_HI, n_HeI, n_HeII, &aval, &Model, &intSigE, &intSigESigHI, &intSigESigHInu,
   &intSigESigHeI, &intSigESigHeInu, &intSigESigHeII, &intSigESigHeIInu, &EnergyOpacityC0,
   &EnergyOpacityC1, &EnergyOpacityC2, &aUnits, &dUn, &lUn, &TimeUnits, &nUn, &Nchem, &LocDims[0],
   &LocDims[1], &LocDims[2], &GhDims[0][0], &GhDims[0][1], &GhDims[1][0], &GhDims[1][1],
   &GhDims[2][0], &GhDims[2][1], &EdgeVals[0][0], &EdgeVals[0][1], &EdgeVals[1][0], &EdgeVals[1][1],
   &EdgeVals[2][0], &EdgeVals[2][1], &ier);
  return (ier);
}

/********/
// Populates radiation source array Ersrc at time (code units) via Fortran kernel
// gfldsplit_radiationsource using time-centered (a, LenUnits, ErUnits) and current (aUnits,
// TimeUnits). Host-only, rank-local, no MPI; returns kernel status ier.
int gFLDSplit::RadiationSource(Real *Ersrc, Real *time) {
  int ier;
  FLOAT aval = (a + a0) * 0.5;
  Real lUn = (LenUnits + LenUnits0) * 0.5;
  Real rUn = (ErUnits + ErUnits0) * 0.5;
  FORTRAN_NAME(gfldsplit_radiationsource)
  (Ersrc, time, &aval, &ProblemType, &ESpectrum, &NGammaDot, &EtaRadius, EtaCenter, &aUnits, &lUn,
   &TimeUnits, &rUn, &LocDims[0], &LocDims[1], &LocDims[2], &GhDims[0][0], &GhDims[0][1],
   &GhDims[1][0], &GhDims[1][1], &GhDims[2][0], &GhDims[2][1], &EdgeVals[0][0], &EdgeVals[0][1],
   &EdgeVals[1][0], &EdgeVals[1][1], &EdgeVals[2][0], &EdgeVals[2][1], &ier);
  return (ier);
}

/********/
// Populates gas energy correction source array ecsrc at time (code units) via Fortran kernel
// gfldsplit_gasenergysource using time-centered (a, LenUnits) and current (aUnits, VelUnits,
// TimeUnits, ecUnits). Host-only, rank-local, no MPI; returns kernel status ier.
int gFLDSplit::GasEnergySource(Real *ecsrc, Real *time) {
  int ier;
  FLOAT aval = (a + a0) * 0.5;
  Real lUn = (LenUnits + LenUnits0) * 0.5;
  FORTRAN_NAME(gfldsplit_gasenergysource)
  (ecsrc, time, &aval, &ProblemType, &aUnits, &VelUnits, &lUn, &TimeUnits, &ecUnits, &LocDims[0],
   &LocDims[1], &LocDims[2], &GhDims[0][0], &GhDims[0][1], &GhDims[1][0], &GhDims[1][1],
   &GhDims[2][0], &GhDims[2][1], &EdgeVals[0][0], &EdgeVals[0][1], &EdgeVals[1][0], &EdgeVals[1][1],
   &EdgeVals[2][0], &EdgeVals[2][1], &ier);
  return (ier);
}

/********/
// Populates chemistry source arrays (HIsrc, HeIsrc, HeIIsrc) at time (code units) via Fortran
// kernel gfldsplit_chemistrysource using time-centered (a, LenUnits, NiUnits) and current
// (aUnits, TimeUnits). Host-only, rank-local, no MPI; returns kernel status ier.
int gFLDSplit::ChemistrySource(Real *HIsrc, Real *HeIsrc, Real *HeIIsrc, Real *time) {
  int ier;
  FLOAT aval = (a + a0) * 0.5;
  Real lUn = (LenUnits + LenUnits0) * 0.5;
  Real nUn = (NiUnits + NiUnits0) * 0.5;
  FORTRAN_NAME(gfldsplit_chemistrysource)
  (HIsrc, HeIsrc, HeIIsrc, time, &aval, &ProblemType, &Nchem, &HFrac, &aUnits, &lUn, &TimeUnits,
   &nUn, &LocDims[0], &LocDims[1], &LocDims[2], &GhDims[0][0], &GhDims[0][1], &GhDims[1][0],
   &GhDims[1][1], &GhDims[2][0], &GhDims[2][1], &EdgeVals[0][0], &EdgeVals[0][1], &EdgeVals[1][0],
   &EdgeVals[1][1], &EdgeVals[2][0], &EdgeVals[2][1], &ier);
  return (ier);
}

/********/
// Computes an initial guess for u (Er, ec, HI, HeI, HeII) over step deltat [code time] via
// Fortran kernel gfldsplit_analyticinitguess using external sources extsrc, fluid state
// (rho, eh, vx, vy, vz), current-epoch (a, adot, *Units), spectral integrals intSig*, and
// CoolData rate tables (cgs_k*, cgs_ce*, cgs_ci*, cgs_re*, cgs_brem). Host-only, rank-local,
// no MPI; returns kernel status ier.
int gFLDSplit::AnalyticInitGuess(EnzoVector *u, Real deltat) {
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
  FLOAT aval = a;
  FLOAT adval = adot;
  Real dUn = DenUnits;
  Real lUn = LenUnits;
  Real rUn = ErUnits;
  Real nUn = NiUnits;
  FORTRAN_NAME(gfldsplit_analyticinitguess)
  (Er, ec, HI, HeI, HeII, &deltat, vx, vy, vz, rho, eh, Ersrc, ecsrc, HIsrc, HeIsrc, HeIIsrc,
   &Gamma, &HFrac, &Model, &ESpectrum, &dualenergy, &aval, &adval, &cgs_comp, &CoolData.comp_xray,
   &CoolData.temp_xray, &intSigE, &intSigESigHI, &intSigESigHInu, &intSigESigHeI, &intSigESigHeInu,
   &intSigESigHeII, &intSigESigHeIInu, &CoolData.NumberOfTemperatureBins,
   &CoolData.TemperatureStart, &CoolData.TemperatureEnd, cgs_k1.data(), cgs_k2.data(),
   cgs_k3.data(), cgs_k4.data(), cgs_k5.data(), cgs_k6.data(), cgs_ceHI.data(), cgs_ceHeI.data(),
   cgs_ceHeII.data(), cgs_ciHI.data(), cgs_ciHeI.data(), cgs_ciHeIS.data(), cgs_ciHeII.data(),
   cgs_reHII.data(), cgs_reHeII1.data(), cgs_reHeII2.data(), cgs_reHeIII.data(), cgs_brem.data(),
   &aUnits, &dUn, &VelUnits, &lUn, &TimeUnits, &rUn, &ecUnits, &nUn, &ecScale, &Nchem, &dx[0],
   &dx[1], &dx[2], &LocDims[0], &LocDims[1], &LocDims[2], &GhDims[0][0], &GhDims[0][1],
   &GhDims[1][0], &GhDims[1][1], &GhDims[2][0], &GhDims[2][1], &ier);
  return (ier);
}

/********/
// Advances gas energy correction ec and species (HI, HeI, HeII) in u from old state u0 and
// source src over step deltat [code time] via Fortran kernel gfldsplit_analyticchemistry,
// passing OpacityE, fluid state (rho, eh, vx, vy, vz), current-epoch (a, adot, *Units),
// spectral integrals intSig*, and CoolData rate tables. Host-only, rank-local, no MPI;
// returns kernel status ier.
int gFLDSplit::AnalyticChemistry(EnzoVector *u0, EnzoVector *u, EnzoVector *src, Real deltat) {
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
  Real *ecsrc = src->GetData(1);
  Real *HIsrc = src->GetData(2);
  Real *HeIsrc = src->GetData(3);
  Real *HeIIsrc = src->GetData(4);
  FLOAT aval = a;
  FLOAT adval = adot;
  Real dUn = DenUnits;
  Real lUn = LenUnits;
  Real rUn = ErUnits;
  Real nUn = NiUnits;
  FORTRAN_NAME(gfldsplit_analyticchemistry)
  (Er, ec, HI, HeI, HeII, Er0, ec0, HI0, HeI0, HeII0, &deltat, vx, vy, vz, rho, eh, ecsrc, HIsrc,
   HeIsrc, HeIIsrc, OpacityE, &Gamma, &HFrac, &Model, &ProblemType, &dualenergy, &aval, &adval,
   &cgs_comp, &CoolData.comp_xray, &CoolData.temp_xray, &intSigE, &intSigESigHI, &intSigESigHInu,
   &intSigESigHeI, &intSigESigHeInu, &intSigESigHeII, &intSigESigHeIInu,
   &CoolData.NumberOfTemperatureBins, &CoolData.TemperatureStart, &CoolData.TemperatureEnd,
   cgs_k1.data(), cgs_k2.data(), cgs_k3.data(), cgs_k4.data(), cgs_k5.data(), cgs_k6.data(),
   cgs_ceHI.data(), cgs_ceHeI.data(), cgs_ceHeII.data(), cgs_ciHI.data(), cgs_ciHeI.data(),
   cgs_ciHeIS.data(), cgs_ciHeII.data(), cgs_reHII.data(), cgs_reHeII1.data(), cgs_reHeII2.data(),
   cgs_reHeIII.data(), cgs_brem.data(), &aUnits, &dUn, &VelUnits, &lUn, &TimeUnits, &rUn, &ecUnits,
   &nUn, &ecScale, &Nchem, &LocDims[0], &LocDims[1], &LocDims[2], &GhDims[0][0], &GhDims[0][1],
   &GhDims[1][0], &GhDims[1][1], &GhDims[2][0], &GhDims[2][1], &ier);
  return (ier);
}

#endif
