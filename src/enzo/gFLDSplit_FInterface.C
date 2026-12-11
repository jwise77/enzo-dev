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
   Eflt64 *mat, Eflt64 *rhs, Real *rhsnorm, Real *E0, Real *E, Real *Temp, 
   Real *Temp0, Real *kappaE, Real *eta, Real *dt, FLOAT *a, 
   FLOAT *a0, FLOAT *adot, FLOAT *adot0, Eint *ESpectrum, Real *theta, 
   Real *aUnits, Real *LenUnits, Real *LenUnits0, Real *ErUnits, 
   Real *ErUnits0, Real *NiUnits, Real *NiUnits0, Eint *rank, Real *dx, 
   Real *dy, Real *dz, Eint *BCTypeXl, Eint *BCTypeXr, Eint *BCTypeYl, 
   Eint *BCTypeYr, Eint *BCTypeZl, Eint *BCTypeZr, Eint *x0s, Eint *x0e, Eint *x1s, 
   Eint *x1e, Eint *x2s, Eint *x2e, Eint *Nx, Eint *Ny, Eint *Nz, Eint *NGxl, Eint *NGxr, 
   Eint *NGyl, Eint *NGyr, Eint *NGzl, Eint *NGzr, Eint *xlface, Eint *xrface, 
   Eint *ylface, Eint *yrface, Eint *zlface, Eint *zrface, Eint *ier);

extern "C" void FORTRAN_NAME(gfldsplit_opacity)(
   Real *kappaE, Real *time, Real *rho, Real *n_HI, Real *n_HeI, 
   Real *n_HeII, FLOAT *a, Eint *Model, Real *IsE, Real *IsEsHI, 
   Real *IsEsHInu, Real *IsEsHeI, Real *IsEsHeInu, Real *IsEsHeII, 
   Real *IsEsHeIInu, Real *EmC0, Real *EmC1, Real *EmC2, Real *aUnits, 
   Real *DenUnits, Real *LenUnits, Real *TimeUnits, Real *NiUnits, 
   Eint *Nchem, Eint *Nx, Eint *Ny, Eint *Nz, Eint *NGxl, Eint *NGxr, Eint *NGyl, 
   Eint *NGyr, Eint *NGzl, Eint *NGzr, Real *x0L, Real *x0R, Real *x1L, 
   Real *x1R, Real *x2L, Real *x2R, Eint *ier);

extern "C" void FORTRAN_NAME(gfldsplit_radiationsource)(
   Real *Ersrc, Real *time, FLOAT *a, Eint *ProblemType, Eint *ESpectrum, 
   Real *NGammaDot, Real *EtaRadius, Real *EtaCenter, Real *aUnits, 
   Real *LenUnits, Real *TimeUnits, Real *ErUnits, Eint *Nx, Eint *Ny, Eint *Nz, 
   Eint *NGxl, Eint *NGxr, Eint *NGyl, Eint *NGyr, Eint *NGzl, Eint *NGzr, Real *x0L, 
   Real *x0R, Real *x1L, Real *x1R, Real *x2L, Real *x2R, Eint *ier);

extern "C" void FORTRAN_NAME(gfldsplit_gasenergysource)(
   Real *ecsrc, Real *time, FLOAT *a, Eint *ProblemType, Real *aUnits, 
   Real *VelUnits, Real *LenUnits, Real *TimeUnits, Real *ecUnits, 
   Eint *Nx, Eint *Ny, Eint *Nz, Eint *NGxl, Eint *NGxr, Eint *NGyl, Eint *NGyr, 
   Eint *NGzl, Eint *NGzr, Real *x0L, Real *x0R, Real *x1L, Real *x1R, 
   Real *x2L, Real *x2R, Eint *ier);

extern "C" void FORTRAN_NAME(gfldsplit_chemistrysource)(
   Real *HIsrc, Real *HeIsrc, Real *HeIIsrc, Real *time, FLOAT *a, 
   Eint *ProblemType, Eint *Nchem, Real *HFrac, Real *aUnits, Real *LenUnits, 
   Real *TimeUnits, Real *NiUnits, Eint *Nx, Eint *Ny, Eint *Nz, Eint *NGxl, 
   Eint *NGxr, Eint *NGyl, Eint *NGyr, Eint *NGzl, Eint *NGzr, Real *x0L, 
   Real *x0R, Real *x1L, Real *x1R, Real *x2L, Real *x2R, Eint *ier);

extern "C" void FORTRAN_NAME(gfldsplit_analyticinitguess)(
   Real *Er, Real *ec, Real *HI, Real *HeI, Real *HeII, Real *dt, Real *vx, 
   Real *vy, Real *vz, Real *rho, Real *eh, Real *src_Er, Real *src_ec, 
   Real *src_HI, Real *src_HeI, Real *src_HeII, Real *gamma, Real *HFrac, 
   Eint *Model, Eint *ESpectrum, Eint *DualEnergy, FLOAT *a, FLOAT *adot, Real *CompA, 
   Real *Comp_xray, Real *Comp_temp, Real *IsE, Real *IsEsHI, Real *IsEsHInu, 
   Real *IsEsHeI, Real *IsEsHeInu, Real *IsEsHeII, Real *IsEsHeIInu, 
   Eint *NTempBins, Real *TempStart, Real *TempEnd, Real *k1Tb, Real *k2Tb, 
   Real *k3Tb, Real *k4Tb, Real *k5Tb, Real *k6Tb, Real *ceHITb, 
   Real *ceHeITb, Real *ceHeIITb, Real *ciHITb, Real *ciHeITb, Real *ciHeISTb, 
   Real *ciHeIITb, Real *reHIITb, Real *reHeII1Tb, Real *reHeII2Tb, 
   Real *reHeIIITb, Real *bremTb, Real *aUnits, Real *DenUnits, 
   Real *VelUnits, Real *LenUnits, Real *TimeUnits, Real *ErUnits, 
   Real *ecUnits, Real *NiUnits, Real *ecScale, Eint *Nchem, Real *dx, 
   Real *dy, Real *dz, Eint *Nx, Eint *Ny, Eint *Nz, Eint *NGxl, Eint *NGxr, 
   Eint *NGyl, Eint *NGyr, Eint *NGzl, Eint *NGzr, Eint *ier);

extern "C" void FORTRAN_NAME(gfldsplit_analyticchemistry)(
   Real *Er, Real *ec, Real *HI, Real *HeI, Real *HeII, Real *Er0, 
   Real *ec0, Real *HI0, Real *HeI0, Real *HeII0, Real *dt, Real *vx, 
   Real *vy, Real *vz, Real *rho, Real *eh, Real *src_ec, Real *src_HI, 
   Real *src_HeI, Real *src_HeII, Real *kappa, Real *gamma, Real *HFrac, 
   Eint *Model, Eint *ProbType, Eint *DualEnergy, FLOAT *a, FLOAT *adot, 
   Real *CompA, Real *Comp_xray, Real *Comp_temp, Real *IsE, Real *IsEsHI, 
   Real *IsEsHInu, Real *IsEsHeI, Real *IsEsHeInu, Real *IsEsHeII, 
   Real *IsEsHeIInu, Eint *NTempBins, Real *TempStart, Real *TempEnd, 
   Real *k1Tb, Real *k2Tb, Real *k3Tb, Real *k4Tb, Real *k5Tb, Real *k6Tb, 
   Real *ceHITb, Real *ceHeITb, Real *ceHeIITb, Real *ciHITb, Real *ciHeITb, 
   Real *ciHeISTb, Real *ciHeIITb, Real *reHIITb, Real *reHeII1Tb, 
   Real *reHeII2Tb, Real *reHeIIITb, Real *bremTb, Real *aUnits, 
   Real *DenUnits, Real *VelUnits, Real *LenUnits, Real *TimeUnits, 
   Real *ErUnits, Real *ecUnits, Real *NiUnits, Real *ecScale, Eint *Nchem, 
   Eint *Nx, Eint *Ny, Eint *Nz, Eint *NGxl, Eint *NGxr, Eint *NGyl, Eint *NGyr, 
   Eint *NGzl, Eint *NGzr, Eint *ier);



/* C++ interface wrappers */
/* These are each designed to extract as much relevant information 
   as possible from the gFLDSplit class, so that the argument 
   lists are simplified to only the relevant input/output arguments. */

/********/
Eint gFLDSplit::SetupSystem(Eflt64 *mat, Eflt64 *rhs, Real *rhsnorm, Real *E0, 
			   Real *E, Real *kappaE, Real *Temp, Real *Temp0, 
			   Real *eta) 
{
  Eint xlface = (OnBdry[0][0]) ? 1 : 0;
  Eint xrface = (OnBdry[0][1]) ? 1 : 0;
  Eint ylface = (OnBdry[1][0]) ? 1 : 0;
  Eint yrface = (OnBdry[1][1]) ? 1 : 0;
  Eint zlface = (OnBdry[2][0]) ? 1 : 0;
  Eint zrface = (OnBdry[2][1]) ? 1 : 0;
  Eint x0s=1, x0e=LocDims[0], x1s=1, x1e=LocDims[1], x2s=1, x2e=LocDims[2];
  Eint ier;
  FORTRAN_NAME(gfldsplit_setupsystem)
    (mat, rhs, rhsnorm, E0, E, Temp, Temp0, kappaE, eta, &dt, &a, &a0, 
     &adot, &adot0, &ESpectrum, &theta, &aUnits, &LenUnits, &LenUnits0, 
     &ErUnits, &ErUnits0, &NiUnits, &NiUnits0, &rank, &dx[0], &dx[1], 
     &dx[2], &BdryType[0][0], &BdryType[0][1], &BdryType[1][0], &BdryType[1][1], 
     &BdryType[2][0], &BdryType[2][1], &x0s, &x0e, &x1s, &x1e, &x2s, &x2e, 
     &LocDims[0], &LocDims[1], &LocDims[2], &GhDims[0][0], &GhDims[0][1], 
     &GhDims[1][0], &GhDims[1][1], &GhDims[2][0], &GhDims[2][1], &xlface, 
     &xrface, &ylface, &yrface, &zlface, &zrface, &ier);

  // combine the processor-local rhsnorm values together before returning 
  // (since I perform no MPI in F90 modules)
  Real rhssum=0.0;
#ifdef USE_MPI
  MPI_Datatype DataType = (sizeof(Real) == 4) ? MPI_FLOAT : MPI_DOUBLE;
  MPI_Allreduce(rhsnorm, &rhssum, 1, DataType, MPI_SUM, MPI_COMM_WORLD);
#else
  rhssum = *rhsnorm;
#endif
  *rhsnorm = sqrt(rhssum);

  return(ier);
}


/********/
Eint gFLDSplit::Opacity(Real *kappaE, Real *time, EnzoVector *u)
{
  Eint ier;
  Real *n_HI   = NULL;
  Real *n_HeI  = NULL;
  Real *n_HeII = NULL;
  if (Nchem > 0)  n_HI = u->GetData(2);
  if (Nchem > 1)  {
    n_HeI  = u->GetData(3);
    n_HeII = u->GetData(4);
  }
  FLOAT aval = (a+a0)*0.5;
  Real dUn  = (DenUnits + DenUnits0)*0.5;
  Real lUn  = (LenUnits + LenUnits0)*0.5;
  Real nUn  = (NiUnits + NiUnits0)*0.5;
  FORTRAN_NAME(gfldsplit_opacity)
    (kappaE, time, rho, n_HI, n_HeI, n_HeII, &aval, &Model, &intSigE, 
     &intSigESigHI, &intSigESigHInu, &intSigESigHeI, &intSigESigHeInu, 
     &intSigESigHeII, &intSigESigHeIInu, &EnergyOpacityC0, &EnergyOpacityC1, 
     &EnergyOpacityC2, &aUnits, &dUn, &lUn, &TimeUnits, &nUn, &Nchem, 
     &LocDims[0], &LocDims[1], &LocDims[2], &GhDims[0][0], &GhDims[0][1], 
     &GhDims[1][0], &GhDims[1][1], &GhDims[2][0], &GhDims[2][1], &EdgeVals[0][0], 
     &EdgeVals[0][1], &EdgeVals[1][0], &EdgeVals[1][1], &EdgeVals[2][0], 
     &EdgeVals[2][1], &ier);
  return(ier);
}


/********/
Eint gFLDSplit::RadiationSource(Real *Ersrc, Real *time)
{
  Eint ier;
  FLOAT aval = (a+a0)*0.5;
  Real lUn  = (LenUnits + LenUnits0)*0.5;
  Real rUn  = (ErUnits + ErUnits0)*0.5;
  FORTRAN_NAME(gfldsplit_radiationsource)
    (Ersrc, time, &aval, &ProblemType, &ESpectrum, &NGammaDot, &EtaRadius, 
     EtaCenter, &aUnits, &lUn, &TimeUnits, &rUn, &LocDims[0], &LocDims[1], 
     &LocDims[2], &GhDims[0][0], &GhDims[0][1], &GhDims[1][0], &GhDims[1][1], 
     &GhDims[2][0], &GhDims[2][1], &EdgeVals[0][0], &EdgeVals[0][1], 
     &EdgeVals[1][0], &EdgeVals[1][1], &EdgeVals[2][0], &EdgeVals[2][1], &ier);
  return(ier);
}


/********/
Eint gFLDSplit::GasEnergySource(Real *ecsrc, Real *time)
{
  Eint ier;
  FLOAT aval = (a+a0)*0.5;
  Real lUn  = (LenUnits + LenUnits0)*0.5;
  FORTRAN_NAME(gfldsplit_gasenergysource)
    (ecsrc, time, &aval, &ProblemType, &aUnits, &VelUnits, &lUn, 
     &TimeUnits, &ecUnits, &LocDims[0], &LocDims[1], &LocDims[2], &GhDims[0][0], 
     &GhDims[0][1], &GhDims[1][0], &GhDims[1][1], &GhDims[2][0], &GhDims[2][1], 
     &EdgeVals[0][0], &EdgeVals[0][1], &EdgeVals[1][0], &EdgeVals[1][1], 
     &EdgeVals[2][0], &EdgeVals[2][1], &ier);
  return(ier);
}


/********/
Eint gFLDSplit::ChemistrySource(Real *HIsrc, Real *HeIsrc, 
			       Real *HeIIsrc, Real *time)
{
  Eint ier;
  FLOAT aval = (a+a0)*0.5;
  Real lUn  = (LenUnits + LenUnits0)*0.5;
  Real nUn  = (NiUnits + NiUnits0)*0.5;
  FORTRAN_NAME(gfldsplit_chemistrysource)
    (HIsrc, HeIsrc, HeIIsrc, time, &aval, &ProblemType, &Nchem, &HFrac, 
     &aUnits, &lUn, &TimeUnits, &nUn, &LocDims[0], &LocDims[1], &LocDims[2], 
     &GhDims[0][0], &GhDims[0][1], &GhDims[1][0], &GhDims[1][1], &GhDims[2][0], 
     &GhDims[2][1], &EdgeVals[0][0], &EdgeVals[0][1], &EdgeVals[1][0], 
     &EdgeVals[1][1], &EdgeVals[2][0], &EdgeVals[2][1], &ier);
  return(ier);
}


/********/
Eint gFLDSplit::AnalyticInitGuess(EnzoVector *u, Real deltat)
{
  Eint ier;
  Eint dualenergy = (DualEnergyFormalism) ? 1 : 0;
  Real *Er   = u->GetData(0);
  Real *ec   = u->GetData(1);
  Real *HI   = u->GetData(2);
  Real *HeI  = u->GetData(3);
  Real *HeII = u->GetData(4);
  Real *Ersrc   = extsrc->GetData(0);
  Real *ecsrc   = extsrc->GetData(1);
  Real *HIsrc   = extsrc->GetData(2);
  Real *HeIsrc  = extsrc->GetData(3);
  Real *HeIIsrc = extsrc->GetData(4);
  FLOAT aval = a;
  FLOAT adval = adot;
  Real dUn  = DenUnits;
  Real lUn  = LenUnits;
  Real rUn  = ErUnits;
  Real nUn  = NiUnits;
  FORTRAN_NAME(gfldsplit_analyticinitguess)
    (Er, ec, HI, HeI, HeII, &deltat, vx, vy, vz, rho, eh, Ersrc, ecsrc, 
     HIsrc, HeIsrc, HeIIsrc, &Gamma, &HFrac, &Model, &ESpectrum, &dualenergy, 
     &aval, &adval, &CoolData.comp, &CoolData.comp_xray, &CoolData.temp_xray, 
     &intSigE, &intSigESigHI, &intSigESigHInu, &intSigESigHeI, 
     &intSigESigHeInu, &intSigESigHeII, &intSigESigHeIInu, 
     &CoolData.NumberOfTemperatureBins, &CoolData.TemperatureStart, 
     &CoolData.TemperatureEnd, RateData.k1, RateData.k2, RateData.k3, 
     RateData.k4, RateData.k5, RateData.k6, CoolData.ceHI, CoolData.ceHeI, 
     CoolData.ceHeII, CoolData.ciHI, CoolData.ciHeI, CoolData.ciHeIS, 
     CoolData.ciHeII, CoolData.reHII, CoolData.reHeII1, CoolData.reHeII2, 
     CoolData.reHeIII, CoolData.brem, &aUnits, &dUn, &VelUnits, &lUn, 
     &TimeUnits, &rUn, &ecUnits, &nUn, &ecScale, &Nchem, &dx[0], &dx[1], 
     &dx[2], &LocDims[0], &LocDims[1], &LocDims[2], &GhDims[0][0], 
     &GhDims[0][1], &GhDims[1][0], &GhDims[1][1], &GhDims[2][0], 
     &GhDims[2][1], &ier);
  return(ier);
}


/********/
Eint gFLDSplit::AnalyticChemistry(EnzoVector *u0, EnzoVector *u, 
				 EnzoVector *src, Real deltat)
{
  Eint ier;
  Eint dualenergy = (DualEnergyFormalism) ? 1 : 0;
  Real *Er0     = u0->GetData(0);
  Real *ec0     = u0->GetData(1);
  Real *HI0     = u0->GetData(2);
  Real *HeI0    = u0->GetData(3);
  Real *HeII0   = u0->GetData(4);
  Real *Er      = u->GetData(0);
  Real *ec      = u->GetData(1);
  Real *HI      = u->GetData(2);
  Real *HeI     = u->GetData(3);
  Real *HeII    = u->GetData(4);
  Real *ecsrc   = src->GetData(1);
  Real *HIsrc   = src->GetData(2);
  Real *HeIsrc  = src->GetData(3);
  Real *HeIIsrc = src->GetData(4);
  FLOAT aval = a;
  FLOAT adval = adot;
  Real dUn  = DenUnits;
  Real lUn  = LenUnits;
  Real rUn  = ErUnits;
  Real nUn  = NiUnits;
  FORTRAN_NAME(gfldsplit_analyticchemistry)
    (Er, ec, HI, HeI, HeII, Er0, ec0, HI0, HeI0, HeII0, &deltat, vx, vy, 
     vz, rho, eh, ecsrc, HIsrc, HeIsrc, HeIIsrc, OpacityE, &Gamma, 
     &HFrac, &Model, &ProblemType, &dualenergy, &aval, &adval, &CoolData.comp, 
     &CoolData.comp_xray, &CoolData.temp_xray, &intSigE, &intSigESigHI, 
     &intSigESigHInu, &intSigESigHeI, &intSigESigHeInu, &intSigESigHeII, 
     &intSigESigHeIInu, &CoolData.NumberOfTemperatureBins, 
     &CoolData.TemperatureStart, &CoolData.TemperatureEnd, RateData.k1, 
     RateData.k2, RateData.k3, RateData.k4, RateData.k5, RateData.k6, 
     CoolData.ceHI, CoolData.ceHeI, CoolData.ceHeII, CoolData.ciHI, 
     CoolData.ciHeI, CoolData.ciHeIS, CoolData.ciHeII, CoolData.reHII, 
     CoolData.reHeII1, CoolData.reHeII2, CoolData.reHeIII, CoolData.brem, 
     &aUnits, &dUn, &VelUnits, &lUn, &TimeUnits, &rUn, &ecUnits, &nUn, &ecScale, 
     &Nchem, &LocDims[0], &LocDims[1], &LocDims[2], &GhDims[0][0], &GhDims[0][1], 
     &GhDims[1][0], &GhDims[1][1], &GhDims[2][0], &GhDims[2][1], &ier);
  return(ier);
}

#endif
