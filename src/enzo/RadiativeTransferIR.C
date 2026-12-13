/***********************************************************************
/
/  Calculate the effect of Infrared radiation on the H^- fraction 
/
/  written by: John Regan - based on the previous work of John Wise
/  date:     September 2014
/  modified1: 
/
/  PURPOSE: Calculate the HM destruction rate
/
/  RETURNS: FAIL or SUCCESS
/
************************************************************************/
#include "preincludes.h"
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "ExternalBoundary.h"
#include "Fluxes.h"
#include "GridList.h"
#include "Grid.h"
#include "PhotonPackage.h"
#include "CosmologyParameters.h"

Eint grid::RadiativeTransferIR(PhotonPackageEntry **PP, FLOAT &dPIR, Eint cellindex, Real tau,
                               FLOAT photonrate, FLOAT *excessrate, Real geo_correction,
                               Eint kphHMNum, Eint gammaNum) {
  // at most use all photons for photo-ionizations
  if (tau > 2.e1)  //Completely Optically Thick
    dPIR = (1.0 + enzo::real_epsilon) * (*PP)->Photons;
  else if (tau > 1.e-4)  //Exponential decline in photons
    dPIR = enzo::min((*PP)->Photons * (1 - expf(-tau)), (*PP)->Photons);
  else  //Optically thin case
    dPIR = enzo::min((*PP)->Photons * tau, (*PP)->Photons);

  //dPIR is the number of absorptions
  dPIR = dPIR * geo_correction;

  // contributions to the photoionization rate is over whole timestep
  // Units = (1/CodeTime)*(1/LengthUnits**3)
  const Real dkph = dPIR * photonrate;
#ifdef _OPENMP
#pragma omp atomic
#endif
  BaryonField[kphHMNum][cellindex] += dkph;
  // the heating rate is just the number of photo ionizations (Units = (1/LengthUnits**3))
  // times the excess energy units here are eV/CodeTime.
  // Units = Ev per time per LengthUnits^3 [Ev/CodeTime/LengthUnits**3]
  const Real dgamma = dPIR * excessrate[IR];
#ifdef _OPENMP
#pragma omp atomic
#endif
  BaryonField[gammaNum][cellindex] += dgamma;

  return SUCCESS;
}
