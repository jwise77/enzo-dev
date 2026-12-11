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
/  Radiation spectrum evaluation routine 
/
/  written by: Daniel Reynolds
/  date:       July 2009
/  modified1:  
/
/  PURPOSE: Takes in a frequency and returns the assumed radiation 
/  energy spectrum at that frequency.
/
************************************************************************/
#ifdef TRANSFER
#include "gFLDSplit.h"
#include "phys_constants.h"

Real gFLDSplit::RadiationSpectrum(Real nu) {
  // set necessary constants
  Real nu0 = hnu0_HI * erg_eV / h_planck;  // ionization threshold of Hydrogen (hz)
  Real nu1 = 2.5 * nu0;                    // ionization of Wolf Reyet stars + HeliumI
  Real nu2 = 4.0 * nu0;                    // ionization threshold of HeliumII
  Real GBbrk = 2.5;                        // parameters in Ricotti 2002 fig.4 fit
  Real sigma = 0.0;

  // check that frequency is within the allowed range
  if (nu < nu0) {
    enzo::print(stderr, "gFLDSplit::RadiationSpectrum Error: (nu = {:g}) < (nu0 = {:g})\n", nu,
                nu0);
    return -1.0;
  }

  // evaluate the radiation spectrum based on the internal ESpectrum parameter
  switch (ESpectrum) {
    case 1:
      // T = 1e5 K blackbody spectrum
      sigma = 8.0 * pi * h_planck * enzo::pow(nu / clight, 3) /
              (exp(h_planck * nu / kboltz / 1e5) - 1.0);
      break;

    // SED with photons above 4 Ryd truncated
    case 2:
      if (nu < nu1)
        sigma = 1 / nu0 / enzo::pow(nu / nu0, 1.8);
      else if (nu < nu2)
        sigma = 1 / nu0 / GBbrk / enzo::pow(nu / nu0, 1.8);
      else
        sigma = 0;
      break;

    default:
      // simple power law spectrum with power -1.5
      sigma = enzo::pow((nu / nu0), -1.5);
  }

  return sigma;
}

#endif
