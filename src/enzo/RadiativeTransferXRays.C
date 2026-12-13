/***********************************************************************
/
/  Calculate the effect of X-Ray radiation on the species
/  HI, HeI and HeII
/
/  written by: John Wise
/  date:     
/  modified1: John Regan
/             Moved to its own function and file from
/             WalkPhotonPackage
/
/  PURPOSE: Calculate the ionisations and xray photons absorbed by HI, HeI and HeII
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
#include "phys_constants.h"

Eint grid::RadiativeTransferXRays(PhotonPackageEntry **PP, FLOAT *dPXray, Eint cellindex,
                                  Eint species, FLOAT ddr, Real tau, FLOAT geo_correction,
                                  FLOAT photonrate, FLOAT *excessrate, Real *ion2_factor,
                                  Real heat_factor, const Eint *kphNum, Eint gammaNum) {
  Real dP1 = 0.0;

  // at most use all photons for photo-ionizations
  if (tau > 2.e1)
    dPXray[species] = (1.0 + enzo::real_epsilon) * (*PP)->Photons;
  else if (tau > 1.e-4)
    dPXray[species] = enzo::min((*PP)->Photons * (1 - expf(-tau)), (*PP)->Photons);
  else
    dPXray[species] = enzo::min((*PP)->Photons * tau, (*PP)->Photons);

  dP1 = dPXray[species] * geo_correction;

  // contributions to the photoionization rate is over whole timestep
  // units are (1/LengthUnits^3)*(1/CodeTime)
  // This needs to be normalised - see Grid_FinalizeRadiationFields.C
  const Real dkph = dP1 * photonrate * ion2_factor[species];
#ifdef _OPENMP
#pragma omp atomic
#endif
  BaryonField[kphNum[species]][cellindex] += dkph;

  // the heating rate is just the number of photo ionizations times
  // the excess energy; units are eV/CodeTime*((1/LengthUnits^3));
  // check Grid_FinalizeRadiationFields.C
  const Real dgamma = dP1 * excessrate[species] * heat_factor;
#ifdef _OPENMP
#pragma omp atomic
#endif
  BaryonField[gammaNum][cellindex] += dgamma;

  return SUCCESS;
}

#define COMPTON 3

Eint grid::RadiativeTransferComptonHeating(PhotonPackageEntry **PP, FLOAT *dPXray, Eint cellindex,
                                           Real LengthUnits, FLOAT photonrate,
                                           Eint TemperatureField, FLOAT ddr, double dN,
                                           Real geo_correction, Eint gammaNum) {
  FLOAT xE = 0.0, ratioE = 0.0, dP1 = 0.0, xray_sigma = 0.0;
  FLOAT excess_heating = 0.0;

  Real tau = 0.0;
  // assume photon energy is much less than the electron rest mass energy
  // nonrelativistic Klein-Nishina cross-section in Rybicki & Lightman (1979)
  xE = (*PP)->Energy / 5.11e5;                                                     // h*nu/(m_e*c^2)
  xray_sigma = sigma_thompson * (1 - 2. * xE + 26. / 5. * xE * xE) * LengthUnits;  //Equation 7.6a

  // also, nonrelativistic energy transfer in Ciotti & Ostriker (2001)
  excess_heating = photonrate * 4 * kboltz * BaryonField[TemperatureField][cellindex] * xE;
  ratioE = 4 * kboltz * BaryonField[TemperatureField][cellindex] * xE / (*PP)->Energy;

  tau = dN * xray_sigma;

  // at most use all photons for Compton scattering
  if (tau > 2.e1)
    dPXray[COMPTON] = (1.0 + enzo::real_epsilon) * (*PP)->Photons;
  else if (tau > 1.e-4)
    dPXray[COMPTON] = enzo::min((*PP)->Photons * (1 - expf(-tau)), (*PP)->Photons);
  else
    dPXray[COMPTON] = enzo::min((*PP)->Photons * tau, (*PP)->Photons);
  dP1 = dPXray[COMPTON] * geo_correction;

  // the heating rate by energy transfer during Compton scattering
  // [dP1] = 1/LengthUnits^3
  // [excess_heating] = eV/CodeTime
  // [BaryonField[gammaNum]] = eV/CodeTime/LengthUnits^3
  // This needs to be nomalised - see Grid_FinalizeRadiationFields.C
  const Real dcompton = dP1 * excess_heating;
#ifdef _OPENMP
#pragma omp atomic
#endif
  BaryonField[gammaNum][cellindex] += dcompton;

  // a photon loses only a fraction of photon energy in Compton scatering,
  // and keeps propagating; to model this with monochromatic energy,
  // we instead subtract #photons (dPXray[COMPTON]_new) from PP
  // (photon energy absorbed) = dPXray[COMPTON]     * (4*kboltz*T*xE)
  //                          = dPXray[COMPTON]_new * (*PP)->Energy
  // See also Kim et al. (2011)
  dPXray[COMPTON] *= ratioE;

  return SUCCESS;
}
