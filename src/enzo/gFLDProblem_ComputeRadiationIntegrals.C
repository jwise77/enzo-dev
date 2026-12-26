/***********************************************************************
/
/  Gray Flux-Limited Diffusion Implicit Problem Class
/  Radiation Spectrum Integrals Computation routine
/
/  written by: Daniel Reynolds
/  date:       March, 2007
/  modified1:  Unified via EnzoFLDCommon.h
/
************************************************************************/
#ifdef TRANSFER
#include "gFLDProblem.h"
#include "EnzoFLDCommon.h"

// Computes frequency-integrated radiation spectrum and photoionization cross-section
// moments (intSigE, intSigESig{HI,HeI,HeII}, intSigESig{HI,HeI,HeII}nu) via
// enzo::fld::ComputeRadiationIntegrals with thresholds {hnu0_HI, hnu0_HeI, hnu0_HeII}.
// Host-only setup routine; calls ENZO_FAIL if spectrum quadrature fails.
int gFLDProblem::ComputeRadiationIntegrals() {
  if (debug) {
    enzo::print("Entering gFLDProblem::ComputeRadiationIntegrals\n");
  }

  const enzo::fld::IonizationThresholds thr{hnu0_HI, hnu0_HeI, hnu0_HeII};
  enzo::fld::RadiationIntegrals integrals;
  const bool ok = enzo::fld::ComputeRadiationIntegrals(
      ESpectrum, /*support_extra_monochromatic=*/false,
      [this](Real nu) { return this->RadiationSpectrum(nu); },
      [this](Real nu, int species) { return this->CrossSections(nu, species); }, integrals, thr);
  if (!ok) {
    ENZO_FAIL("ComputeRadiationIntegrals Error in evaluating spectrum");
  }

  intSigE = integrals.intSigE;
  intSigESigHI = integrals.intSigESigHI;
  intSigESigHInu = integrals.intSigESigHInu;
  intSigESigHeI = integrals.intSigESigHeI;
  intSigESigHeInu = integrals.intSigESigHeInu;
  intSigESigHeII = integrals.intSigESigHeII;
  intSigESigHeIInu = integrals.intSigESigHeIInu;

  if (debug) {
    enzo::print("  Computed Radiation Integrals:\n");
    enzo::print("    intSigE          = {:22.16e}\n", intSigE);
    enzo::print("    intSigESigHI     = {:22.16e}\n", intSigESigHI);
    enzo::print("    intSigESigHInu   = {:22.16e}\n", intSigESigHInu);
    if (ESpectrum != -1) {
      enzo::print("    intSigESigHeI    = {:22.16e}\n", intSigESigHeI);
      enzo::print("    intSigESigHeInu  = {:22.16e}\n", intSigESigHeInu);
      enzo::print("    intSigESigHeII   = {:22.16e}\n", intSigESigHeII);
      enzo::print("    intSigESigHeIInu = {:22.16e}\n", intSigESigHeIInu);
    }
  }

  return SUCCESS;
}

#endif
