/***********************************************************************
/
/  Gray Flux-Limited Diffusion Implicit Problem Class
/  Radiation Spectrum Evaluation routine
/
/  written by: Daniel Reynolds
/  date:       March, 2007
/  modified1:  Unified via EnzoFLDCommon.h
/
************************************************************************/
#ifdef TRANSFER
#include "gFLDProblem.h"
#include "EnzoFLDCommon.h"

// Evaluates the unnormalized gray FLD radiation energy spectrum weight sigma_E(nu)
// at frequency nu [Hz] according to ESpectrum and HI/HeI/HeII thresholds [eV].
// Returns a negative value (after logging to stderr) if nu lies below nu0_HI.
// Pure read-only helper on problem metadata; safe for host execution.
Real gFLDProblem::RadiationSpectrum(Real nu) {
  const enzo::fld::IonizationThresholds thr{hnu0_HI, hnu0_HeI, hnu0_HeII};
  const Real sigma = enzo::fld::EvalRadiationSpectrum(nu, ESpectrum,
                                                      /*support_truncated_ricotti=*/false, thr);
  if (sigma < Real(0.0)) {
    enzo::print(stderr, "gFLDProblem::RadiationSpectrum Error: (nu = {:g}) < (nu0 = {:g})\n", nu,
                enzo::fld::IonizationThresholdHz(0, thr));
  }
  return sigma;
}

#endif
