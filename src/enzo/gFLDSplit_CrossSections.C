/***********************************************************************
/
/  Gray Flux-Limited Diffusion Split Implicit Problem Class
/  Species cross-section evaluation routine
/
/  written by: Daniel Reynolds
/  date:       July 2009
/  modified1:  Unified via EnzoFLDCommon.h
/
************************************************************************/
#ifdef TRANSFER
#include "gFLDSplit.h"
#include "EnzoFLDCommon.h"

// Evaluates photoionization cross section sigma(nu) [cm^2] for species 0 (HI), 1 (HeI), or 2
// (HeII) at frequency nu [Hz] using member thresholds (hnu0_HI, hnu0_HeI, hnu0_HeII) [eV].
// Returns -1.0 and logs to stderr if species is invalid or nu falls below threshold; host-only.
Real gFLDSplit::CrossSections(Real nu, int species) {
  const enzo::fld::IonizationThresholds thr{hnu0_HI, hnu0_HeI, hnu0_HeII};
  const Real sigma = enzo::fld::EvalCrossSection(nu, species, thr);
  if (sigma < Real(0.0)) {
    const Real nu0 = enzo::fld::IonizationThresholdHz(species, thr);
    if (nu0 <= Real(0.0)) {
      enzo::print(stderr, "gFLDSplit::CrossSections Error: species {} undefined\n", species);
    } else {
      enzo::print(stderr, "gFLDSplit::CrossSections Error: (nu = {:g}) < {:g}\n", nu, nu0);
    }
  }
  return sigma;
}

#endif
