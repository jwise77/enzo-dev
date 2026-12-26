
/***********************************************************************
/
/  STOCHASTIC FORCING CLASS METHOD: Init
/
/  written by: Wolfram Schmidt
/  date:       May, 2005
/  modified1: Oct, 2014: updated to support Enzo 2.4 // P. Grete
			 using huge_number instead of FLT_MAX
/
/  PURPOSE: initializes StochasticForcing object with given parameters; 
/           de facto, this is a parametrized constructor;
/           since the parameters are not known prior to the declaration
/           of the object in Enzo, however, it is defined as a
/           regular method
/
/           Parameters:
/           my_spectral_rank -- dimension of Fouries space = grid rank
/           my_spect_profile -- shape of forcing power spectrum
/                               (1: delta peak, 2: parabolic, 
/                                3: band) 
/           my_alpha -- ratio of domain length to integral length
/                       for each dimension (L = X/alpha)
/           my_band_width -- determines band width of the forcing 
/                            spectrum relative to alpha (maximal 
/                            value = 1)
/           my_intgr_vel -- characteristic velocity scale for each 
/                           dimension (charcteristic force per unit 
/                           mass F = V*V/L)
/           my_auto_corrl -- determines autocorrelation time of the
/                            stochastic force in units of the integral
/                            time scale T = L/V
/           my_soln_weight -- determines weight of solenoidal relative
/                             to dilatational modes (1 = purely 
/                             solenoidal, 0 = purely dilatational)
/
************************************************************************/

#include "preincludes.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "StochasticForcing.h"

void mt_init(unsigned int seed);

// Initialize the StochasticForcing spectral domain, mode amplitudes, and initial
// Ornstein-Uhlenbeck forcing realization. Defined as a method rather than a
// constructor because Enzo reads runtime parameters after object instantiation.
//
// Builds a conjugate-symmetry-reduced Fourier mode table over dimensionless
// wavenumbers normalized by integral scales L_d = domain_length[d] / alpha[d],
// assigns Peak, Parabolic ((a - a1)^2 (a2 - a)^2), or Band amplitudes, scales
// them to characteristic driving acceleration 3 V^2 / (L sqrt(1 - 2*zeta +
// 3*zeta^2)) with Helmholtz solenoidal weight zeta = SolenoidalWeight (Schmidt
// et al. 2009, A&A 494, 127), and projects initial Gaussian deviates.
//
// Algorithm steps (matching inline markers):
//   Step 1: Set physical scales, clamp SolenoidalWeight, and print config.
//   Step 2: Compute wavenumber bounds (i1..i2, j1..j2, k1..k2) and mode mask.
//   Step 3: Evaluate unnormalized mode amplitudes on ROOT_PROCESSOR.
//   Step 4: Normalize amplitudes, build active mask, seed PRNG, and Inject().
//   Step 5: Broadcast mode mask and initial spectrum across MPI_COMM_WORLD.
//
// Preconditions: Collective across all MPI ranks; only ROOT_PROCESSOR evaluates
// the PRNG and full-mode Injection buffers so all ranks share one realization.
// Host-memory only. Returns SUCCESS, or FAIL if NumNonZeroModes == 0.
int StochasticForcing::Init(int my_spectral_rank, forcing_type my_spect_profile, int *my_alpha,
                            Real *domain_length, Real *my_band_width, Real *my_intgr_vel,
                            Real *my_auto_corrl, Real my_soln_weight, int my_seed) {
  i1 = i2 = 0;
  j1 = j2 = 0;
  k1 = k2 = 0;
  decay = 0;

  AmpltThresh = 1.0e-4;  // modes with normalised amplitude smaller than the threshold
                         // are set equal to zero

  SpectralRank = my_spectral_rank;
  SpectProfile = my_spect_profile;

  // Step 1: Set physical integral scales (length, turnover, autocorrelation times).

  for (int dim = 0; dim < SpectralRank; dim++) {
    alpha[dim] = my_alpha[dim];
    BandWidth[dim] = (my_band_width[dim] > 0.0) ? my_band_width[dim] : 0.0;
    IntgrVelocity[dim] = my_intgr_vel[dim];
    IntgrLength[dim] = (alpha[dim] > 0.0) ? (domain_length[dim] / alpha[dim]) : huge_number;
    IntgrTime[dim] =
        (IntgrVelocity[dim] > 0.0) ? (IntgrLength[dim] / IntgrVelocity[dim]) : huge_number;
    AutoCorrlTime[dim] = my_auto_corrl[dim] * IntgrTime[dim];

    Amplitude[dim] = NULL;
    InjectionEven[dim] = NULL;
    InjectionOdd[dim] = NULL;
    SpectrumEven[dim] = NULL;
    SpectrumOdd[dim] = NULL;
  }

  // Clamp solenoidal projection weight to [0, 1] (purely dilatational in 1D).

  if (my_soln_weight >= 1.0)
    SolenoidalWeight = 1.0;
  if (my_soln_weight < 1.0)
    SolenoidalWeight = my_soln_weight;
  if (my_soln_weight <= 0.0)
    SolenoidalWeight = 0.0;
  if (SpectralRank == 1)
    SolenoidalWeight = 0.0;

  if (MyProcessorNumber == ROOT_PROCESSOR) {
    enzo::print(
        "\n### STOCHASTIC FORCING CONFIG ###\nSpectral profile {}\nWeight of solenoidal component "
        "{:f}\nAlpha {} {} {}\nBand width {:f} {:f} {:f}\nIntegral velocity {:f} {:f} "
        "{:f}\nIntegral length {:f} {:f} {:f}\nIntegral time {:f} {:f} {:f}\nAutocorrelation time "
        "{:f} {:f} {:f}\n\n",
        SpectProfile, SolenoidalWeight, alpha[0], alpha[1], alpha[2], BandWidth[0], BandWidth[1],
        BandWidth[2], IntgrVelocity[0], IntgrVelocity[1], IntgrVelocity[2], IntgrLength[0],
        IntgrLength[1], IntgrLength[2], IntgrTime[0], IntgrTime[1], IntgrTime[2], AutoCorrlTime[0],
        AutoCorrlTime[1], AutoCorrlTime[2]);
  }
  // Step 2: Determine wavenumber bounds across conjugate-reduced half-spaces.

  if (SpectralRank > 0) {
    i1 = -2 * alpha[0] + 1;
    if (i1 > 0)
      i1 = 0;
    i2 = 2 * alpha[0] - 1;
    if (i2 < 0)
      i2 = 0;
  }
  if (SpectralRank > 1) {
    j1 = -2 * alpha[1] + 1;
    if (j1 > 0)
      j1 = 0;
    j2 = 2 * alpha[1] - 1;
    if (j2 < 0)
      j2 = 0;
  }
  if (SpectralRank > 2) {
    k1 = -2 * alpha[2] + 1;
    if (k1 > 0)
      k1 = 0;
    k2 = 2 * alpha[2] - 1;
    if (k2 < 0)
      k2 = 0;
  }

  // Count linearly independent modes and allocate active-mode mask.

  NumModes = i2 + j2 * (i2 - i1 + 1) + k2 * (j2 - j1 + 1) * (i2 - i1 + 1);

  mask = new int[NumModes];

  if (MyProcessorNumber == ROOT_PROCESSOR) {
    if (debug)
      enzo::print("Total number of stochastic forcing modes = {}\n", NumModes);

    // Step 3: Allocate and evaluate unnormalized mode amplitudes on root rank.

    for (int dim = 0; dim < SpectralRank; dim++) {
      Amplitude[dim] = new Real[NumModes];
    }

    if (SpectProfile == Peak) {
      for (int n = 0; n < NumModes; n++)
        Amplitude[0][n] = 0.0;

      Amplitude[0][(i2 - 1) / 2] = 1.0;
      Amplitude[0][(i2 - 1) / 2 + 2] = 1.0;
      if (SpectralRank > 1)
        Amplitude[0][(j2 + 1) * (i2 - i1 + 1) / 2 - 1] = 1.0;
      if (SpectralRank > 2)
        Amplitude[0][(k2 + 1) * (j2 - j1 + 1) * (i2 - i1 + 1) / 2 - 1] = 1.0;

    } else {
      int i, j, k, n;
      Real x1, x2;
      Real a, a1 = 1.0, a2 = 1.0;

      a1 = 1.0 - BandWidth[0];
      a2 = 1.0 + BandWidth[0];
      if (debug) {
        enzo::print("i1 = {}, i2 = {}\n", i1, i2);
        enzo::print("a1 = {:f}, a2 = {:f}\n\n", a1, a2);
      }

      /* compute amplitude factors for wave numbers within the interval [a1, a2] */

      for (i = 1; i <= i2; i++) {
        a = 1.0;
        a = Real(i) / Real(alpha[0]);
        x1 = (a - a1);
        x2 = (a2 - a);
        if (SpectProfile == Parabolic) {
          Amplitude[0][i - 1] = x1 * x2;
          if (Amplitude[0][i - 1] <= 0.0)
            Amplitude[0][i - 1] = 0.0;
          Amplitude[0][i - 1] *= Amplitude[0][i - 1];
        } else if (SpectProfile == Band) {
          if ((x1 >= 0.0) && (x2 >= 0.0))
            Amplitude[0][i - 1] = 1.0;
          else
            Amplitude[0][i - 1] = 0.0;
        }
        if (debug) {
          enzo::print("i = {}, a = {:f}\n", i, a);
          enzo::print("x1 = {:f}, x2 = {:f}\n", x1, x2);
          enzo::print("n = {}, Amplitude = {:f}\n", i - 1, Amplitude[0][i - 1]);
        }
      }

      // Derive 2D elliptical shell aspect ratios (g1, g2) from BandWidth[1].
      if (SpectralRank > 1) {
        Real b, b1 = 1.0, b2 = 1.0;
        Real f1 = 0.0, f2 = 0.0;
        Real g1 = 1.0, g2 = 1.0;

        b1 = (a1 > 0.0) ? (1.0 - BandWidth[1]) : 0.0;
        b2 = (a1 > 0.0) ? (1.0 + BandWidth[1]) : 2.0;
        if (b1 > 0.0) {
          f1 = a1;
          g1 = a1 / b1;
          g1 *= g1;
        }
        if (b2 > 0.0) {
          f2 = a2;
          g2 = a2 / b2;
          g2 *= g2;
        }

        if (debug) {
          enzo::print(
              "\nj1 = {}, j2 = {}\nb1 = {:f}, b2 = {:f}\nf1 = {:f}, f2 = {:f}\ng1 = {:f}, g2 = "
              "{:f}\n\n",
              j1, j2, b1, b2, f1, f2, g1, g2);
        }

        /* compute amplitude factors for wave numbers bounded by the
		   ellipses with semi axes a1, b1 and a2, b2, respectively */

        n = i2;
        for (j = 1; j <= j2; j++) {
          b = 0.0;
          if (alpha[1] > 0.0)
            b = Real(j) / Real(alpha[1]);
          b *= b;
          for (i = i1; i <= i2; i++) {
            a = 0.0;
            if (alpha[0] > 0.0)
              a = Real(i) / Real(alpha[0]);
            a *= a;
            // Evaluate normalized elliptical shell distances (x1, x2) in xy-plane.
            x1 = sqrt(a + g1 * b) - f1;
            x2 = f2 - sqrt(a + g2 * b);
            if (SpectProfile == Parabolic) {
              Amplitude[0][n] = x1 * x2;
              if (Amplitude[0][n] <= 0.0)
                Amplitude[0][n] = 0.0;
              Amplitude[0][n] *= Amplitude[0][n];
            } else if (SpectProfile == Band) {
              if ((x1 >= 0.0) && (x2 >= 0.0))
                Amplitude[0][n] = 1.0;
              else
                Amplitude[0][n] = 0.0;
            }

            if (debug) {
              enzo::print(
                  "i = {}, a = {:f}, j = {}, b = {:f}\nx1 = {:f}, x2 = {:f}\nn = {}, Amplitude = "
                  "{:f}\n",
                  i, a, j, b, x1, x2, n, Amplitude[0][n]);
            }

            ++n;
          }
        }

        // Derive 3D ellipsoidal shell aspect ratios (h1, h2) from BandWidth[2].
        if (SpectralRank > 2) {
          Real c, c1 = 1.0, c2 = 1.0;
          Real h1 = 1.0, h2 = 1.0;

          c1 = (b1 > 0.0) ? (1.0 - BandWidth[2]) : 0.0;
          c2 = (b1 > 0.0) ? (1.0 + BandWidth[2]) : 0.0;
          if (c1 > 0.0) {
            h1 = a1 / c1;
            h1 *= h1;
          }
          if (c2 > 0.0) {
            h2 = a2 / c2;
            h2 *= h2;
          }

          if (debug) {
            enzo::print("\nc1 = {:f}, c2 = {:f}\nh1 = {:f}, h2 = {:f}\n\n", c1, c2, h1, h2);
          }

          /* compute amplitude factors for wave numbers bounded by the
		       ellipsoids with semi axes a1, b1, c1 and a2, b2, c2, respectively */

          for (k = 1; k <= k2; k++) {
            c = 0.0;
            if (alpha[2] > 0.0)
              c = Real(k) / Real(alpha[2]);
            c *= c;
            for (j = j1; j <= j2; j++) {
              b = 0.0;
              if (alpha[1] > 0.0)
                b = Real(j) / Real(alpha[1]);
              b *= b;
              for (i = i1; i <= i2; i++) {
                a = 0.0;
                if (alpha[0] > 0.0)
                  a = Real(i) / Real(alpha[0]);
                a *= a;
                // Evaluate ellipsoidal shell distances (x1, x2) and assign weight.
                x1 = sqrt(a + g1 * b + h1 * c) - f1;
                x2 = f2 - sqrt(a + g2 * b + h2 * c);
                if (SpectProfile == Parabolic) {
                  Amplitude[0][n] = x1 * x2;
                  if (Amplitude[0][n] < 0.0)
                    Amplitude[0][n] = 0.0;
                  Amplitude[0][n] *= Amplitude[0][n];
                } else if (SpectProfile == Band) {
                  if ((x1 >= 0.0) && (x2 >= 0.0))
                    Amplitude[0][n] = 1.0;
                  else
                    Amplitude[0][n] = 0.0;
                }

                if (debug) {
                  enzo::print(
                      "i = {}, a = {:f}, j = {}, b = {:f}, k = {}, c = {:f}, x1 = {:f}, x2 = "
                      "{:f}\nn = {}, Amplitude = {:f}\n",
                      i, a, j, b, k, c, x1, x2, n, Amplitude[0][n]);
                }

                ++n;
              }
            }
          }
        }
      }
    }

    // Step 4: Normalize mode amplitudes, build active mask, and seed initial deviates.

    Real norm = 0.0;
    for (int n = 0; n < NumModes; n++)
      norm += 2 * Amplitude[0][n] * Amplitude[0][n];
    norm = 1 / sqrt(norm);

    NumNonZeroModes = 0;
    for (int n = 0; n < NumModes; n++) {
      Amplitude[0][n] *= norm;
      if (Amplitude[0][n] > AmpltThresh) {
        mask[n] = 1;
        ++NumNonZeroModes;
      } else {
        mask[n] = 0;
      }
      if (SpectralRank > 1)
        Amplitude[1][n] = Amplitude[0][n];
      if (SpectralRank > 2)
        Amplitude[2][n] = Amplitude[1][n];
      //if (debug) cout << n << "   " << Amplitude[0][n] << " " << mask[n] << "\n";
    }
    enzo::print("Number of non-zero stochastic forcing modes = {}\n", NumNonZeroModes);

    if (NumNonZeroModes == 0)
      return FAIL;

    for (int dim = 0; dim < SpectralRank; dim++) {
      InjectionEven[dim] = new Real[NumModes];
      InjectionOdd[dim] = new Real[NumModes];

      norm = 3.0 * IntgrVelocity[dim] * IntgrVelocity[dim] /
             (sqrt(1.0 - 2.0 * SolenoidalWeight + 3.0 * SolenoidalWeight * SolenoidalWeight) *
              IntgrLength[dim]);

      //	    if (debug) cout << "Normalization factor[" << dim << "] = " << norm << "\n";

      for (int n = 0; n < NumModes; n++) {
        Amplitude[dim][n] *= norm;
        InjectionEven[dim][n] = 0.0;
        InjectionOdd[dim][n] = 0.0;
      }
    }

    /* initialise new sequence of random numbers */
    mt_init(((unsigned int)my_seed));

    /* compute initial set of random deviates */

    Inject();
  }

  // Step 5: Broadcast active-mode mask and compact spectrum to all MPI ranks.

  CommunicationBroadcastFlags();

  /* determine number of non-zero modes if not root */

  if (MyProcessorNumber != ROOT_PROCESSOR) {
    NumNonZeroModes = 0;
    for (int n = 0; n < NumModes; n++)
      if (mask[n])
        ++NumNonZeroModes;
    if (debug)
      enzo::print("Number of non-zero stochastic forcing modes = {}, proc # {}\n", NumNonZeroModes,
                  MyProcessorNumber);
  }

  /* allocate memory for the forcing spectrum and set inital random deviates */

  for (int dim = 0; dim < SpectralRank; dim++) {
    SpectrumEven[dim] = new Real[NumNonZeroModes];
    SpectrumOdd[dim] = new Real[NumNonZeroModes];

    if (MyProcessorNumber == ROOT_PROCESSOR) {
      for (int n = 0, m = 0; n < NumModes; n++) {
        if (mask[n]) {
          SpectrumEven[dim][m] = InjectionEven[dim][n];
          SpectrumOdd[dim][m] = InjectionOdd[dim][n];
          ++m;
        }
      }
    }
  }

  /* communicate spectrum among processors */

  CommunicationBroadcastSpectrum();

  return SUCCESS;
}
