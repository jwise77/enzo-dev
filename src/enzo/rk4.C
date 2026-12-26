#include <stdio.h>
#include <math.h>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "fortran.def"

#define IDX(a, b, c) (((c) * jn + (b)) * in + (a))

/*
 * Purpose & Pipeline Role:
 *   Advances the complex fuzzy/wave dark matter wavefunction
 *   psi = repsi + i * impsi over timestep dt through the kinetic
 *   operator in Grid::SchrodingerSolver using classical 4-stage,
 *   4th-order Runge-Kutta (RK4), operator-split from gravity kicks.
 *
 * Governing Equations & Discretization:
 *   Solves d(psi)/dt = i * (hmcoef / 2) * Laplacian(psi), split into
 *   coupled real/imaginary PDEs:
 *     d(repsi)/dt = -(hmcoef / 2) * Laplacian(impsi),
 *     d(impsi)/dt = +(hmcoef / 2) * Laplacian(repsi),
 *   where hmcoef = hbar / (m * a^2) in code units. Spatial second
 *   derivatives use the 5-point 4th-order centered stencil with weights
 *   (-1/12, 4/3, -5/2, 4/3, -1/12) / dx^2 per active axis (1..rank),
 *   clamping stencil indices to [0, n-1]. Because the operator L is
 *   linear and time-independent, stages 2..4 compute k_m directly as
 *   k_1 + alpha_m * dt * L(k_{m-1}).
 *
 * Inputs / Outputs:
 *   repsi, impsi - real and imaginary wavefunction fields (in * jn * kn)
 *   in, jn, kn   - declared 3D grid dimensions
 *   rank         - active dimensionality (1, 2, or 3)
 *   dt           - timestep in code time units
 *   dx, dy, dz   - cell width arrays along each axis (code length)
 *   hmcoef       - reduced Planck mass-scale factor hbar / (m * a^2)
 *
 * Algorithm Steps:
 *   Step 1: Allocate stage buffers and evaluate RK4 stage 1 (r1, i1).
 *   Step 2: Evaluate RK4 stage 2 predictor (r2, i2) at t + dt/2.
 *   Step 3: Evaluate RK4 stage 3 predictor (r3, i3) at t + dt/2.
 *   Step 4: Evaluate RK4 stage 4 predictor (r4, i4) at t + dt.
 *   Step 5: Apply RK4 weighted update to repsi/impsi and free buffers.
 *
 * Residency & Invariants:
 *   Single-grid host C++ routine with no MPI or OpenMP calls.
 */
int rk4(Real *repsi, Real *impsi, int in, int jn, int kn, int rank, Real dt, Real dx[], Real dy[],
        Real dz[], double hmcoef)

{
  // Step 1: Allocate RK4 stage buffers and evaluate stage 1 rates.
  int i, j, k;
  int size = in * jn * kn;

  Real *r1 = new Real[size];
  Real *i1 = new Real[size];
  Real *r2 = new Real[size];
  Real *i2 = new Real[size];
  Real *r3 = new Real[size];
  Real *i3 = new Real[size];
  Real *r4 = new Real[size];
  Real *i4 = new Real[size];

  for (k = 0; k < kn; k++) {
    for (j = 0; j < jn; j++) {
      for (i = 0; i < in; i++) {
        // 4th-order x-axis kinetic Laplacian with clamped boundary taps
        r1[IDX(i, j, k)] = -1. *
                           (-1. / 12. *
                                (impsi[IDX(enzo::max(i - 2, 0), j, k)] +
                                 impsi[IDX(enzo::min(i + 2, in - 1), j, k)]) +
                            4. / 3. *
                                (impsi[IDX(enzo::max(i - 1, 0), j, k)] +
                                 impsi[IDX(enzo::min(i + 1, in - 1), j, k)]) -
                            5. / 2. * impsi[IDX(i, j, k)]) /
                           (dx[i] * dx[i]) / 2. * hmcoef;
        i1[IDX(i, j, k)] = (-1. / 12. *
                                (repsi[IDX(enzo::max(i - 2, 0), j, k)] +
                                 repsi[IDX(enzo::min(i + 2, in - 1), j, k)]) +
                            4. / 3. *
                                (repsi[IDX(enzo::max(i - 1, 0), j, k)] +
                                 repsi[IDX(enzo::min(i + 1, in - 1), j, k)]) -
                            5. / 2. * repsi[IDX(i, j, k)]) /
                           (dx[i] * dx[i]) / 2. * hmcoef;

        // 4th-order y-axis Laplacian contribution when rank > 1
        if (rank > 1) {
          r1[IDX(i, j, k)] += -1. *
                              (-1. / 12. *
                                   (impsi[IDX(i, enzo::max(j - 2, 0), k)] +
                                    impsi[IDX(i, enzo::min(j + 2, jn - 1), k)]) +
                               4. / 3. *
                                   (impsi[IDX(i, enzo::max(j - 1, 0), k)] +
                                    impsi[IDX(i, enzo::min(j + 1, jn - 1), k)]) -
                               5. / 2. * impsi[IDX(i, j, k)]) /
                              (dy[j] * dy[j]) / 2. * hmcoef;
          i1[IDX(i, j, k)] += (-1. / 12. *
                                   (repsi[IDX(i, enzo::max(j - 2, 0), k)] +
                                    repsi[IDX(i, enzo::min(j + 2, jn - 1), k)]) +
                               4. / 3. *
                                   (repsi[IDX(i, enzo::max(j - 1, 0), k)] +
                                    repsi[IDX(i, enzo::min(j + 1, jn - 1), k)]) -
                               5. / 2. * repsi[IDX(i, j, k)]) /
                              (dy[j] * dy[j]) / 2. * hmcoef;

        }  // end rank > 1
        // 4th-order z-axis Laplacian contribution when rank > 2
        if (rank > 2) {
          r1[IDX(i, j, k)] += -1. *
                              (-1. / 12. *
                                   (impsi[IDX(i, j, enzo::max(k - 2, 0))] +
                                    impsi[IDX(i, j, enzo::min(k + 2, kn - 1))]) +
                               4. / 3. *
                                   (impsi[IDX(i, j, enzo::max(k - 1, 0))] +
                                    impsi[IDX(i, j, enzo::min(k + 1, kn - 1))]) -
                               5. / 2. * impsi[IDX(i, j, k)]) /
                              (dz[k] * dz[k]) / 2. * hmcoef;
          i1[IDX(i, j, k)] += (-1. / 12. *
                                   (repsi[IDX(i, j, enzo::max(k - 2, 0))] +
                                    repsi[IDX(i, j, enzo::min(k + 2, kn - 1))]) +
                               4. / 3. *
                                   (repsi[IDX(i, j, enzo::max(k - 1, 0))] +
                                    repsi[IDX(i, j, enzo::min(k + 1, kn - 1))]) -
                               5. / 2. * repsi[IDX(i, j, k)]) /
                              (dz[k] * dz[k]) / 2. * hmcoef;

        }  // end rank > 2
      }  // end loop over i
    }  // end loop over j
  }  // end loop over k

  // Step 2: Evaluate stage 2 rates k2 = k1 + (dt/2) * L(k1).
  for (k = 0; k < kn; k++) {
    for (j = 0; j < jn; j++) {
      for (i = 0; i < in; i++) {
        r2[IDX(i, j, k)] =
            r1[IDX(i, j, k)] -
            (-1. / 12. *
                 (i1[IDX(enzo::max(i - 2, 0), j, k)] + i1[IDX(enzo::min(i + 2, in - 1), j, k)]) +
             4. / 3. *
                 (i1[IDX(enzo::max(i - 1, 0), j, k)] + i1[IDX(enzo::min(i + 1, in - 1), j, k)]) -
             5. / 2. * i1[IDX(i, j, k)]) /
                (dx[i] * dx[i]) / 2. * hmcoef * dt / 2.;
        i2[IDX(i, j, k)] =
            i1[IDX(i, j, k)] +
            (-1. / 12. *
                 (r1[IDX(enzo::max(i - 2, 0), j, k)] + r1[IDX(enzo::min(i + 2, in - 1), j, k)]) +
             4. / 3. *
                 (r1[IDX(enzo::max(i - 1, 0), j, k)] + r1[IDX(enzo::min(i + 1, in - 1), j, k)]) -
             5. / 2. * r1[IDX(i, j, k)]) /
                (dx[i] * dx[i]) / 2. * hmcoef * dt / 2.;

        // Stage 2 y-axis Laplacian contribution
        if (rank > 1) {
          r2[IDX(i, j, k)] +=
              -(-1. / 12. *
                    (i1[IDX(i, enzo::max(j - 2, 0), k)] + i1[IDX(i, enzo::min(j + 2, jn - 1), k)]) +
                4. / 3. *
                    (i1[IDX(i, enzo::max(j - 1, 0), k)] + i1[IDX(i, enzo::min(j + 1, jn - 1), k)]) -
                5. / 2. * i1[IDX(i, j, k)]) /
              (dy[j] * dy[j]) / 2. * hmcoef * dt / 2.;
          i2[IDX(i, j, k)] +=
              (-1. / 12. *
                   (r1[IDX(i, enzo::max(j - 2, 0), k)] + r1[IDX(i, enzo::min(j + 2, jn - 1), k)]) +
               4. / 3. *
                   (r1[IDX(i, enzo::max(j - 1, 0), k)] + r1[IDX(i, enzo::min(j + 1, jn - 1), k)]) -
               5. / 2. * r1[IDX(i, j, k)]) /
              (dy[j] * dy[j]) / 2. * hmcoef * dt / 2.;

        }  // end rank > 1
        // Stage 2 z-axis Laplacian contribution
        if (rank > 2) {
          r2[IDX(i, j, k)] +=
              -(-1. / 12. *
                    (i1[IDX(i, j, enzo::max(k - 2, 0))] + i1[IDX(i, j, enzo::min(k + 2, kn - 1))]) +
                4. / 3. *
                    (i1[IDX(i, j, enzo::max(k - 1, 0))] + i1[IDX(i, j, enzo::min(k + 1, kn - 1))]) -
                5. / 2. * i1[IDX(i, j, k)]) /
              (dz[k] * dz[k]) / 2. * hmcoef * dt / 2.;
          i2[IDX(i, j, k)] +=
              (-1. / 12. *
                   (r1[IDX(i, j, enzo::max(k - 2, 0))] + r1[IDX(i, j, enzo::min(k + 2, kn - 1))]) +
               4. / 3. *
                   (r1[IDX(i, j, enzo::max(k - 1, 0))] + r1[IDX(i, j, enzo::min(k + 1, kn - 1))]) -
               5. / 2. * r1[IDX(i, j, k)]) /
              (dz[k] * dz[k]) / 2. * hmcoef * dt / 2.;

        }  // end rank > 2
      }  // end loop over i
    }  // end loop over j
  }  // end loop over k

  // Step 3: Evaluate stage 3 rates k3 = k1 + (dt/2) * L(k2).
  for (k = 0; k < kn; k++) {
    for (j = 0; j < jn; j++) {
      for (i = 0; i < in; i++) {
        r3[IDX(i, j, k)] =
            r1[IDX(i, j, k)] -
            (-1. / 12. *
                 (i2[IDX(enzo::max(i - 2, 0), j, k)] + i2[IDX(enzo::min(i + 2, in - 1), j, k)]) +
             4. / 3. *
                 (i2[IDX(enzo::max(i - 1, 0), j, k)] + i2[IDX(enzo::min(i + 1, in - 1), j, k)]) -
             5. / 2. * i2[IDX(i, j, k)]) /
                (dx[i] * dx[i]) / 2. * hmcoef * dt / 2.;
        i3[IDX(i, j, k)] =
            i1[IDX(i, j, k)] +
            (-1. / 12. *
                 (r2[IDX(enzo::max(i - 2, 0), j, k)] + r2[IDX(enzo::min(i + 2, in - 1), j, k)]) +
             4. / 3. *
                 (r2[IDX(enzo::max(i - 1, 0), j, k)] + r2[IDX(enzo::min(i + 1, in - 1), j, k)]) -
             5. / 2. * r2[IDX(i, j, k)]) /
                (dx[i] * dx[i]) / 2. * hmcoef * dt / 2.;

        // Stage 3 y-axis Laplacian contribution
        if (rank > 1) {
          r3[IDX(i, j, k)] +=
              -(-1. / 12. *
                    (i2[IDX(i, enzo::max(j - 2, 0), k)] + i2[IDX(i, enzo::min(j + 2, jn - 1), k)]) +
                4. / 3. *
                    (i2[IDX(i, enzo::max(j - 1, 0), k)] + i2[IDX(i, enzo::min(j + 1, jn - 1), k)]) -
                5. / 2. * i2[IDX(i, j, k)]) /
              (dy[j] * dy[j]) / 2. * hmcoef * dt / 2.;
          i3[IDX(i, j, k)] +=
              (-1. / 12. *
                   (r2[IDX(i, enzo::max(j - 2, 0), k)] + r2[IDX(i, enzo::min(j + 2, jn - 1), k)]) +
               4. / 3. *
                   (r2[IDX(i, enzo::max(j - 1, 0), k)] + r2[IDX(i, enzo::min(j + 1, jn - 1), k)]) -
               5. / 2. * r2[IDX(i, j, k)]) /
              (dy[j] * dy[j]) / 2. * hmcoef * dt / 2.;

        }  // end rank > 1
        // Stage 3 z-axis Laplacian contribution
        if (rank > 2) {
          r3[IDX(i, j, k)] +=
              -(-1. / 12. *
                    (i2[IDX(i, j, enzo::max(k - 2, 0))] + i2[IDX(i, j, enzo::min(k + 2, kn - 1))]) +
                4. / 3. *
                    (i2[IDX(i, j, enzo::max(k - 1, 0))] + i2[IDX(i, j, enzo::min(k + 1, kn - 1))]) -
                5. / 2. * i2[IDX(i, j, k)]) /
              (dz[k] * dz[k]) / 2. * hmcoef * dt / 2.;
          i3[IDX(i, j, k)] +=
              (-1. / 12. *
                   (r2[IDX(i, j, enzo::max(k - 2, 0))] + r2[IDX(i, j, enzo::min(k + 2, kn - 1))]) +
               4. / 3. *
                   (r2[IDX(i, j, enzo::max(k - 1, 0))] + r2[IDX(i, j, enzo::min(k + 1, kn - 1))]) -
               5. / 2. * r2[IDX(i, j, k)]) /
              (dz[k] * dz[k]) / 2. * hmcoef * dt / 2.;

        }  // end rank > 2
      }  // end loop over i
    }  // end loop over j
  }  // end loop over k

  // Step 4: Evaluate stage 4 rates k4 = k1 + dt * L(k3).
  for (k = 0; k < kn; k++) {
    for (j = 0; j < jn; j++) {
      for (i = 0; i < in; i++) {
        r4[IDX(i, j, k)] =
            r1[IDX(i, j, k)] -
            (-1. / 12. *
                 (i3[IDX(enzo::max(i - 2, 0), j, k)] + i3[IDX(enzo::min(i + 2, in - 1), j, k)]) +
             4. / 3. *
                 (i3[IDX(enzo::max(i - 1, 0), j, k)] + i3[IDX(enzo::min(i + 1, in - 1), j, k)]) -
             5. / 2. * i3[IDX(i, j, k)]) /
                (dx[i] * dx[i]) / 2. * hmcoef * dt;
        i4[IDX(i, j, k)] =
            i1[IDX(i, j, k)] +
            (-1. / 12. *
                 (r3[IDX(enzo::max(i - 2, 0), j, k)] + r3[IDX(enzo::min(i + 2, in - 1), j, k)]) +
             4. / 3. *
                 (r3[IDX(enzo::max(i - 1, 0), j, k)] + r3[IDX(enzo::min(i + 1, in - 1), j, k)]) -
             5. / 2. * r3[IDX(i, j, k)]) /
                (dx[i] * dx[i]) / 2. * hmcoef * dt;

        // Stage 4 y-axis Laplacian contribution
        if (rank > 1) {
          r4[IDX(i, j, k)] +=
              -(-1. / 12. *
                    (i3[IDX(i, enzo::max(j - 2, 0), k)] + i3[IDX(i, enzo::min(j + 2, jn - 1), k)]) +
                4. / 3. *
                    (i3[IDX(i, enzo::max(j - 1, 0), k)] + i3[IDX(i, enzo::min(j + 1, jn - 1), k)]) -
                5. / 2. * i3[IDX(i, j, k)]) /
              (dy[j] * dy[j]) / 2. * hmcoef * dt;
          i4[IDX(i, j, k)] +=
              (-1. / 12. *
                   (r3[IDX(i, enzo::max(j - 2, 0), k)] + r3[IDX(i, enzo::min(j + 2, jn - 1), k)]) +
               4. / 3. *
                   (r3[IDX(i, enzo::max(j - 1, 0), k)] + r3[IDX(i, enzo::min(j + 1, jn - 1), k)]) -
               5. / 2. * r3[IDX(i, j, k)]) /
              (dy[j] * dy[j]) / 2. * hmcoef * dt;

        }  // end rank > 1
        // Stage 4 z-axis Laplacian contribution
        if (rank > 2) {
          r4[IDX(i, j, k)] +=
              -(-1. / 12. *
                    (i3[IDX(i, j, enzo::max(k - 2, 0))] + i3[IDX(i, j, enzo::min(k + 2, kn - 1))]) +
                4. / 3. *
                    (i3[IDX(i, j, enzo::max(k - 1, 0))] + i3[IDX(i, j, enzo::min(k + 1, kn - 1))]) -
                5. / 2. * i3[IDX(i, j, k)]) /
              (dz[k] * dz[k]) / 2. * hmcoef * dt;
          i4[IDX(i, j, k)] +=
              (-1. / 12. *
                   (r3[IDX(i, j, enzo::max(k - 2, 0))] + r3[IDX(i, j, enzo::min(k + 2, kn - 1))]) +
               4. / 3. *
                   (r3[IDX(i, j, enzo::max(k - 1, 0))] + r3[IDX(i, j, enzo::min(k + 1, kn - 1))]) -
               5. / 2. * r3[IDX(i, j, k)]) /
              (dz[k] * dz[k]) / 2. * hmcoef * dt;

        }  // end rank > 2
      }  // end loop over i
    }  // end loop over j
  }  // end loop over k

  // Step 5: Combine RK4 stages into repsi/impsi and release scratch arrays.
  for (k = 0; k < kn; k++) {
    for (j = 0; j < jn; j++) {
      for (i = 0; i < in; i++) {
        repsi[IDX(i, j, k)] = repsi[IDX(i, j, k)] + (r1[IDX(i, j, k)] + 2. * r2[IDX(i, j, k)] +
                                                     2. * r3[IDX(i, j, k)] + r4[IDX(i, j, k)]) /
                                                        6. * dt;
        impsi[IDX(i, j, k)] = impsi[IDX(i, j, k)] + (i1[IDX(i, j, k)] + 2. * i2[IDX(i, j, k)] +
                                                     2. * i3[IDX(i, j, k)] + i4[IDX(i, j, k)]) /
                                                        6. * dt;
      }  // end loop over i
    }  // end loop over j
  }  // end loop over k

  delete[] r1;
  delete[] i1;
  delete[] r2;
  delete[] i2;
  delete[] r3;
  delete[] i3;
  delete[] r4;
  delete[] i4;

  return SUCCESS;
}
