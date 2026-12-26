/***********************************************************************
/
/  Gray Flux-Limited Diffusion Split Implicit Problem Class
/  Radiation spectrum evaluation routine
/
/  written by: Daniel Reynolds
/  date:       July 2009
/  modified1:  Unified via EnzoFLDCommon.h
/
************************************************************************/
#ifdef TRANSFER
#include "gFLDSplit.h"
#include "EnzoFLDCommon.h"

// Purpose: Evaluate the assumed grey radiation energy spectrum weight sigma_E(nu) via
//   EnzoFLDCommon (supports truncated Ricotti 2002 fit for ESpectrum == 2).
// Inputs/Outputs: nu [Hz] -> dimensionless/normalized spectrum value, or < 0 if nu < nu0_HI.
Real gFLDSplit::RadiationSpectrum(Real nu) {
  const enzo::fld::IonizationThresholds thr{hnu0_HI, hnu0_HeI, hnu0_HeII};
  const Real sigma = enzo::fld::EvalRadiationSpectrum(nu, ESpectrum,
                                                      /*support_truncated_ricotti=*/true, thr);
  if (sigma < Real(0.0)) {
    enzo::print(stderr, "gFLDSplit::RadiationSpectrum Error: (nu = {:g}) < (nu0 = {:g})\n", nu,
                enzo::fld::IonizationThresholdHz(0, thr));
  }
  return sigma;
}

#endif
