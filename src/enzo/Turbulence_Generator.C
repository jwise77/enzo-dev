/***********************************************************************
/
/  GENERATE TURBULENT VELOCITY FIELD
/
/  written by: Peng Wang
/  date:       April, 2007
/  modified1: Tom Abel (September 2009) moved normalization outside to 
/                            allow multiple grids and parallel setups
/
/
************************************************************************/

#include <stdlib.h>
#include <math.h>
#include <stdio.h>

#include "macros_and_parameters.h"
extern int NumberOfGhostZones;

double Gaussian(double cs);

// Generate a solenoidal (divergence-free, v = Re(i k x A_k)) 3D turbulent
// velocity field on a grid patch by inverse Fourier transform over wavevectors
// kmin <= |k| <= kmax with step dk (box-normalized wavenumbers in 2*pi/L_box).
//
// Parameters:
//   vel[3][dim0*dim1*dim2] - output velocity field (code velocity units)
//   dim0, dim1, dim2       - active grid dimensions along each axis
//   ind                    - power-law index for v_k^2 ~ k^{-ind} (11/3 for
//                            Kolmogorov, 4 for Larson; modes drawn as
//                            Gaussian((2*pi*|k|)^(-ind/2 - 1)))
//   LeftEdge, CellWidth    - grid geometry arrays (indexed past ghost zones)
//   seed                   - deterministic srand() PRNG seed
//   normalize              - divide by analytic Parseval RMS so adjacent
//                            AMR/MPI grids share the exact same normalization
//
// Host-only; must be called with identical seed and spectral bounds across all
// MPI ranks and grids to keep multi-grid velocity fields continuous.
void Turbulence_Generator(Real **vel, int dim0, int dim1, int dim2, int ind, Real kmin, Real kmax,
                          Real dk, FLOAT **LeftEdge, FLOAT **CellWidth, int seed, bool normalize) {
  int igrid, i, j, k;
  igrid = 0;
  for (k = 0; k < dim2; k++) {
    for (j = 0; j < dim1; j++) {
      for (i = 0; i < dim0; i++, igrid++) {
        vel[0][igrid] = 0.0;
        vel[1][igrid] = 0.0;
        vel[2][igrid] = 0.0;
      }
    }
  }

  enzo::print("Turbulence_Generator: seed={}, kmin={:g}, kmax={:g}, dk = {:g}\n", seed, kmin, kmax,
              dk);
  srand(seed);

  double phix, phiy, phiz, Ax, Ay, Az, AA, Ak0;
  double pi = 4.0 * atan(1.0);
  double k_wave;
  double v_rms2_analytic = 0.0;
  Real kx, ky, kz, k2;
  for (kz = 0; kz <= kmax; kz += dk) {
    enzo::print("kz={:g}\n", kz);
    for (ky = 0; ky <= kmax; ky += dk) {
      for (kx = 0; kx <= kmax; kx += dk) {
        k2 = kx * kx + ky * ky + kz * kz;

        if (k2 < kmin * kmin || k2 > kmax * kmax)
          continue;

        /* Generate complex vector A_k = Ak0*(Ax*exp(i*phix), Ay*exp(i*phiy), Az*exp(iphiz))  */

        Ax = rand();
        Ax /= RAND_MAX;
        Ay = rand();
        Ay /= RAND_MAX;
        Az = rand();
        Az /= RAND_MAX;
        AA = sqrt(Ax * Ax + Ay * Ay + Az * Az);
        Ax /= AA;
        Ay /= AA;
        Az /= AA;

        k_wave = sqrt(k2) * 2.0 * pi;
        Ak0 = Gaussian(pow(k_wave, -ind * 0.5 - 1));

        phix = rand();
        phix = phix / RAND_MAX * 2.0 * pi;
        phiy = rand();
        phiy = phiy / RAND_MAX * 2.0 * pi;
        phiz = rand();
        phiz = phiz / RAND_MAX * 2.0 * pi;

        /* no helicity ( in the case of magnetic fields) */
        phix = phiy = phiz = 0.;

        /* Accumulate analytic Parseval RMS^2 across modes (domain-global and
           grid-independent so AMR/MPI boundaries remain continuous). */
        const double cx = Ak0 * (-ky * Az + kz * Ay);
        const double cy = Ak0 * (-kz * Ax + kx * Az);
        const double cz = Ak0 * (-kx * Ay + ky * Ax);
        v_rms2_analytic += 0.5 * (cx * cx + cy * cy + cz * cz);

        /* Fourier transform A_k to v(x) 
	  v(x) = Sum_k{Re(ik x A_k)}*/

        igrid = 0;
        for (k = 0; k < dim2; k++) {
          for (j = 0; j < dim1; j++) {
            for (i = 0; i < dim0; i++, igrid++) {
              int ii = i + NumberOfGhostZones;
              int jj = j + NumberOfGhostZones;
              int kk = k + NumberOfGhostZones;
              double x = LeftEdge[0][ii] + (0.5) * CellWidth[0][ii];
              double y = LeftEdge[1][jj] + (0.5) * CellWidth[1][jj];
              double z = LeftEdge[2][kk] + (0.5) * CellWidth[2][kk];
              double kdotx = 2.0 * pi * (kx * x + ky * y + kz * z);
              vel[0][igrid] += Ak0 * (-ky * Az * sin(kdotx + phiz) + kz * Ay * sin(kdotx + phiy));
              vel[1][igrid] += Ak0 * (-kz * Ax * sin(kdotx + phix) + kx * Az * sin(kdotx + phiz));
              vel[2][igrid] += Ak0 * (-kx * Ay * sin(kdotx + phiy) + ky * Ax * sin(kdotx + phix));
            }
          }
        }
        //	   printf("%" GSYM" \n", CellWidth[0][0]);
      }
    }
  }

  /* Normalize to unit domain-global 3D RMS velocity using the analytic Parseval
     norm so adjacent AMR/MPI grids share the exact same normalization factor. */
  if (normalize) {
    const int size = dim0 * dim1 * dim2;
    const Real v_rms = static_cast<Real>(std::sqrt(v_rms2_analytic));
    if (v_rms > Real(0.0)) {
      for (int dim = 0; dim < MAX_DIMENSION; dim++) {
        for (int n = 0; n < size; n++) {
          vel[dim][n] /= v_rms;
        }
      }
    }
  }

  return;
}

void Turbulence_Generator(Real **vel, int dim0, int dim1, int dim2, int ind, Real kmin, Real kmax,
                          Real dk, FLOAT **LeftEdge, FLOAT **CellWidth, int seed) {
  Turbulence_Generator(vel, dim0, dim1, dim2, ind, kmin, kmax, dk, LeftEdge, CellWidth, seed,
                       false);
}
