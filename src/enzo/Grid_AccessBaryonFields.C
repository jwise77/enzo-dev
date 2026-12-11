/***********************************************************************
/
/  GRID CLASS (ACCESS THE BARYON FIELDS)
/
/  written by: Daniel R. Reynolds
/  date:       October, 2006
/  modified1:
/
/  PURPOSE:
/
/  NOTE:
/
************************************************************************/
 
#include <stdio.h>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
 
/* function prototypes */
 
Eint FindField(Eint f, Eint farray[], Eint n);
 
 
// Density field 
Real* grid::AccessDensity() {
  Eint DensNum = -1;
  if ((DensNum = FindField(Density, FieldType, NumberOfBaryonFields))<0)
    return NULL;
  return BaryonField[DensNum];
}

// Total Energy field 
Real* grid::AccessTotalEnergy() {
  Eint EnergyNum = -1;
  if ((EnergyNum = FindField(TotalEnergy,FieldType,NumberOfBaryonFields))<0)
    return NULL;
  return BaryonField[EnergyNum];
}

// Gas Energy field 
Real* grid::AccessGasEnergy() {
  Eint GENum = -1;
  if (((GENum = FindField(InternalEnergy,FieldType,NumberOfBaryonFields))<0) 
      || (DualEnergyFormalism == FALSE)) 
    return NULL;
  return BaryonField[GENum];
}

// Velocity1 field 
Real* grid::AccessVelocity1() {
  Eint Vel1Num = -1;
  if ((Vel1Num = FindField(Velocity1, FieldType, NumberOfBaryonFields))<0)
    return NULL;
  return BaryonField[Vel1Num];
}

// Velocity2 field 
Real* grid::AccessVelocity2() {
  Eint Vel2Num = -1;
  if ((Vel2Num = FindField(Velocity2, FieldType, NumberOfBaryonFields))<0) 
    return NULL;
  return BaryonField[Vel2Num];
}

// Velocity3 field 
Real* grid::AccessVelocity3() {
  Eint Vel3Num = -1;
  if ((Vel3Num = FindField(Velocity3, FieldType, NumberOfBaryonFields))<0) 
    return NULL;
  return BaryonField[Vel3Num];
}

// Electron Density field 
Real* grid::AccessElectronDensity() {
  Eint ENum = -1;
  if ((ENum = FindField(ElectronDensity,FieldType,NumberOfBaryonFields))<0) 
    return NULL;
  return BaryonField[ENum];
}

// Hydrogen-I Density field 
Real* grid::AccessHIDensity() {
  Eint HINum = -1;
  if ((HINum = FindField(HIDensity, FieldType, NumberOfBaryonFields))<0) 
    return NULL;
  return BaryonField[HINum];
}

// Hydrogen-II Density field 
Real* grid::AccessHIIDensity() {
  Eint HIINum = -1;
  if ((HIINum = FindField(HIIDensity, FieldType, NumberOfBaryonFields))<0) 
    return NULL;
  return BaryonField[HIINum];
}

// Helium-I Density field 
Real* grid::AccessHeIDensity() {
  Eint HeINum = -1;
  if ((HeINum = FindField(HeIDensity, FieldType, NumberOfBaryonFields))<0) 
    return NULL;
  return BaryonField[HeINum];
}

// Helium-II Density field 
Real* grid::AccessHeIIDensity() {
  Eint HeIINum = -1;
  if ((HeIINum = FindField(HeIIDensity, FieldType, NumberOfBaryonFields))<0) 
    return NULL;
  return BaryonField[HeIINum];
}

// Helium-III Density field 
Real* grid::AccessHeIIIDensity() {
  Eint HeIIINum = -1;
  if ((HeIIINum = FindField(HeIIIDensity, FieldType, NumberOfBaryonFields))<0) 
    return NULL;
  return BaryonField[HeIIINum];
}

// Molecular Hydrogen Density field 
Real* grid::AccessHMDensity() {
  Eint HMNum = -1;
  if ((HMNum = FindField(HMDensity, FieldType, NumberOfBaryonFields))<0) 
    return NULL;
  return BaryonField[HMNum];
}

// H2I Density field 
Real* grid::AccessH2IDensity() {
  Eint H2INum = -1;
  if ((H2INum = FindField(H2IDensity, FieldType, NumberOfBaryonFields))<0) 
    return NULL;
  return BaryonField[H2INum];
}

// H2II Density field 
Real* grid::AccessH2IIDensity() {
  Eint H2IINum = -1;
  if ((H2IINum = FindField(H2IIDensity, FieldType, NumberOfBaryonFields))<0) 
    return NULL;
  return BaryonField[H2IINum];
}

// DI Density field 
Real* grid::AccessDIDensity() {
  Eint DINum = -1;
  if ((DINum = FindField(DIDensity, FieldType, NumberOfBaryonFields))<0) 
    return NULL;
  return BaryonField[DINum];
}

// DII Density field 
Real* grid::AccessDIIDensity() {
  Eint DIINum = -1;
  if ((DIINum = FindField(DIIDensity, FieldType, NumberOfBaryonFields))<0) 
    return NULL;
  return BaryonField[DIINum];
}

// HDI Density field 
Real* grid::AccessHDIDensity() {
  Eint HDINum = -1;
  if ((HDINum = FindField(HDIDensity, FieldType, NumberOfBaryonFields))<0) 
    return NULL;
  return BaryonField[HDINum];
}

// SN Colour field 
Real* grid::AccessSNColour() {
  Eint SNColourNum = -1;
  if ((SNColourNum = FindField(SNColour, FieldType, NumberOfBaryonFields))<0) 
    return NULL;
  return BaryonField[SNColourNum];
}

// Metallicity field 
Real* grid::AccessMetallicity() {
  Eint MetallicityNum = -1;
  if ((MetallicityNum = FindField(Metallicity, FieldType, NumberOfBaryonFields))<0) 
    return NULL;
  return BaryonField[MetallicityNum];
}

// ExtraType0 field 
Real* grid::AccessExtraType0() {
  Eint ExtraNum = -1;
  if ((ExtraNum = FindField(ExtraType0, FieldType, NumberOfBaryonFields))<0) 
    return NULL;
  return BaryonField[ExtraNum];
}

// ExtraType1 field 
Real* grid::AccessExtraType1() {
  Eint ExtraNum = -1;
  if ((ExtraNum = FindField(ExtraType1, FieldType, NumberOfBaryonFields))<0) 
    return NULL;
  return BaryonField[ExtraNum];
}

// kphHI field 
Real* grid::AccessKPhHI() {
  Eint kphHINum = -1;
  if ((kphHINum = FindField(kphHI, FieldType, NumberOfBaryonFields))<0) 
    return NULL;
  return BaryonField[kphHINum];
}

// PhotoGamma field 
Real* grid::AccessPhotoGamma() {
  Eint PhotoGammaNum = -1;
  if ((PhotoGammaNum = FindField(PhotoGamma, FieldType, NumberOfBaryonFields))<0) 
    return NULL;
  return BaryonField[PhotoGammaNum];
}

// kphHeI field 
Real* grid::AccessKPhHeI() {
  Eint kphHeINum = -1;
  if ((kphHeINum = FindField(kphHeI, FieldType, NumberOfBaryonFields))<0) 
    return NULL;
  return BaryonField[kphHeINum];
}

// Gamma HeI field 
Real* grid::AccessGammaHeI() {
  Eint GammaHeINum = -1;
  if ((GammaHeINum = FindField(gammaHeI, FieldType, NumberOfBaryonFields))<0) 
    return NULL;
  return BaryonField[GammaHeINum];
}

// kphHeII field 
Real* grid::AccessKPhHeII() {
  Eint kphHeIINum = -1;
  if ((kphHeIINum = FindField(kphHeII, FieldType, NumberOfBaryonFields))<0) 
    return NULL;
  return BaryonField[kphHeIINum];
}

// Gamma HeII field 
Real* grid::AccessGammaHeII() {
  Eint GammaHeIINum = -1;
  if ((GammaHeIINum = FindField(gammaHeII, FieldType, NumberOfBaryonFields))<0) 
    return NULL;
  return BaryonField[GammaHeIINum];
}

// kdissH2I field 
Real* grid::AccessKDissH2I() {
  Eint kdissH2Inum = -1;
  if ((kdissH2Inum = FindField(kdissH2I, FieldType, NumberOfBaryonFields))<0) 
    return NULL;
  return BaryonField[kdissH2Inum];
}

// Gravitational Potential field 
Real* grid::AccessGravPotential() {
  Eint GravPotNum = -1;
  if ((GravPotNum = FindField(GravPotential, FieldType, NumberOfBaryonFields))<0) 
    return NULL;
  return BaryonField[GravPotNum];
}

// Acceleration0 field 
Real* grid::AccessAcceleration0() {
  Eint Acceleration0Num = -1;
  if ((Acceleration0Num = FindField(Acceleration0, FieldType, 
				    NumberOfBaryonFields))<0) 
    return NULL;
  return BaryonField[Acceleration0Num];
}

// Acceleration1 field 
Real* grid::AccessAcceleration1() {
  Eint Acceleration1Num = -1;
  if ((Acceleration1Num = FindField(Acceleration1, FieldType, 
				    NumberOfBaryonFields))<0) 
    return NULL;
  return BaryonField[Acceleration1Num];
}

// Acceleration2 Density field 
Real* grid::AccessAcceleration2() {
  Eint Acceleration2Num = -1;
  if ((Acceleration2Num = FindField(Acceleration2, FieldType, 
				    NumberOfBaryonFields))<0) 
    return NULL;
  return BaryonField[Acceleration2Num];
}

// Radiation Pressure0 field 
Real* grid::AccessRadPressure0() {
  Eint RadPressure0Num = -1;
  if ((RadPressure0Num = FindField(RadPressure0, FieldType, 
				   NumberOfBaryonFields))<0) 
    return NULL;
  return BaryonField[RadPressure0Num];
}

// Radiation Pressure1 field 
Real* grid::AccessRadPressure1() {
  Eint RadPressure1Num = -1;
  if ((RadPressure1Num = FindField(RadPressure1, FieldType, 
				   NumberOfBaryonFields))<0) 
    return NULL;
  return BaryonField[RadPressure1Num];
}

// Radiation Pressure2 field 
Real* grid::AccessRadPressure2() {
  Eint RadPressure2Num = -1;
  if ((RadPressure2Num = FindField(RadPressure2, FieldType, 
				   NumberOfBaryonFields))<0) 
    return NULL;
  return BaryonField[RadPressure2Num];
}

// Radiation Energy (Grey, or 0th group)
Real* grid::AccessRadiationFrequency0() {
  Eint RadNum = -1;
  if ((RadNum = FindField(RadiationFreq0, FieldType, 
			  NumberOfBaryonFields))<0) 
    return NULL;
  return BaryonField[RadNum];
}

// Radiation Energy (1st group)
Real* grid::AccessRadiationFrequency1() {
  Eint RadNum = -1;
  if ((RadNum = FindField(RadiationFreq1, FieldType, 
			  NumberOfBaryonFields))<0) 
    return NULL;
  return BaryonField[RadNum];
}

// Radiation Energy (2nd group)
Real* grid::AccessRadiationFrequency2() {
  Eint RadNum = -1;
  if ((RadNum = FindField(RadiationFreq2, FieldType, 
			  NumberOfBaryonFields))<0) 
    return NULL;
  return BaryonField[RadNum];
}

// Radiation Energy (3rd group)
Real* grid::AccessRadiationFrequency3() {
  Eint RadNum = -1;
  if ((RadNum = FindField(RadiationFreq3, FieldType, 
			  NumberOfBaryonFields))<0) 
    return NULL;
  return BaryonField[RadNum];
}

// Radiation Energy (4th group)
Real* grid::AccessRadiationFrequency4() {
  Eint RadNum = -1;
  if ((RadNum = FindField(RadiationFreq4, FieldType, 
			  NumberOfBaryonFields))<0) 
    return NULL;
  return BaryonField[RadNum];
}

// Radiation Energy (5th group)
Real* grid::AccessRadiationFrequency5() {
  Eint RadNum = -1;
  if ((RadNum = FindField(RadiationFreq5, FieldType, 
			  NumberOfBaryonFields))<0) 
    return NULL;
  return BaryonField[RadNum];
}

// Radiation Energy (6th group)
Real* grid::AccessRadiationFrequency6() {
  Eint RadNum = -1;
  if ((RadNum = FindField(RadiationFreq6, FieldType, 
			  NumberOfBaryonFields))<0) 
    return NULL;
  return BaryonField[RadNum];
}

// Radiation Energy (7th group)
Real* grid::AccessRadiationFrequency7() {
  Eint RadNum = -1;
  if ((RadNum = FindField(RadiationFreq7, FieldType, 
			  NumberOfBaryonFields))<0) 
    return NULL;
  return BaryonField[RadNum];
}

// Radiation Energy (8th group)
Real* grid::AccessRadiationFrequency8() {
  Eint RadNum = -1;
  if ((RadNum = FindField(RadiationFreq8, FieldType, 
			  NumberOfBaryonFields))<0) 
    return NULL;
  return BaryonField[RadNum];
}

// Radiation Energy (9th group)
Real* grid::AccessRadiationFrequency9() {
  Eint RadNum = -1;
  if ((RadNum = FindField(RadiationFreq9, FieldType, 
			  NumberOfBaryonFields))<0) 
    return NULL;
  return BaryonField[RadNum];
}

// Emissivity0 field 
Real* grid::AccessEmissivity0() {
  Eint EtaNum = -1;
  if ((EtaNum = FindField(Emissivity0, FieldType, NumberOfBaryonFields))<0) 
    return NULL;
  return BaryonField[EtaNum];
}

