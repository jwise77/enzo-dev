/***********************************************************************
/
/  Gray Flux-Limited Diffusion Implicit Problem Class
/  Species cross-section evaluation routine
/
/  written by: Daniel Reynolds
/  date:       March, 2007
/  modified1:  Unified via EnzoFLDCommon.h
/
************************************************************************/
#ifdef TRANSFER
#include "gFLDProblem.h"
#include "EnzoFLDCommon.h"

Real gFLDProblem::CrossSections(Real nu, Eint species) {
  const enzo::fld::IonizationThresholds thr{hnu0_HI, hnu0_HeI, hnu0_HeII};
  const Real sigma = enzo::fld::EvalCrossSection(nu, species, thr);
  if (sigma < Real(0.0)) {
    const Real nu0 = enzo::fld::IonizationThresholdHz(species, thr);
    if (nu0 <= Real(0.0)) {
      enzo::print(stderr, "gFLDProblem::CrossSections Error: species {} undefined\n", species);
    } else {
      enzo::print(stderr, "gFLDProblem::CrossSections Error: (nu = {:g}) < {:g}\n", nu, nu0);
    }
  }
  return sigma;
}

#endif
