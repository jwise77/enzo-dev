/***********************************************************************
/
/  Gray Flux-Limited Diffusion Split Implicit Problem Class
/  Radiation Spectrum Integrals Computation routine
/
/  written by: Daniel Reynolds
/  date:       July 2009
/  modified1:  Unified via EnzoFLDCommon.h
/
************************************************************************/
#ifdef TRANSFER
#include "gFLDSplit.h"
#include "EnzoFLDCommon.h"

// Evaluates and stores the seven grey FLD photoionization/photoheating spectral integrals
// (intSigE, intSigESig*, intSigESig*nu) over [nu0, inf) via enzo::fld::ComputeRadiationIntegrals
// using RadiationSpectrum and CrossSections with thresholds (hnu0_HI, hnu0_HeI, hnu0_HeII) [eV].
// Enables extra monochromatic spectra (ESpectrum == -2, -3, -10) in addition to -1.
// Host-only setup with no MPI calls; aborts via ENZO_FAIL if spectrum or cross section fails.
int gFLDSplit::ComputeRadiationIntegrals() {
  if (debug) {
    enzo::print("Entering gFLDSplit::ComputeRadiationIntegrals\n");
  }

  const enzo::fld::IonizationThresholds thr{hnu0_HI, hnu0_HeI, hnu0_HeII};
  enzo::fld::RadiationIntegrals integrals;
  const bool ok = enzo::fld::ComputeRadiationIntegrals(
      ESpectrum, /*support_extra_monochromatic=*/true,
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
    if (ESpectrum != -1 && ESpectrum != -10) {
      enzo::print("    intSigESigHeI    = {:22.16e}\n", intSigESigHeI);
      enzo::print("    intSigESigHeInu  = {:22.16e}\n", intSigESigHeInu);
      if (ESpectrum != -2) {
        enzo::print("    intSigESigHeII   = {:22.16e}\n", intSigESigHeII);
        enzo::print("    intSigESigHeIInu = {:22.16e}\n", intSigESigHeIInu);
      }
    }
  }

  return SUCCESS;
}

#endif
