/***********************************************************************
/
/  GRID CLASS (UPDATE PARTICLE VELOCITY FROM ACCELERATIONS)
/
/  written by: Greg Bryan
/  date:       May, 1995
/  modified1:
/
/  PURPOSE:
/
/  NOTE:
/
************************************************************************/

#include <stdio.h>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "EnzoExec.h"
#include "EnzoOpenMP.h"
#include "EnzoTarget.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "ActiveParticle.h"

/* function prototypes */

#define VELOCITY_METHOD3

/*
  Purpose:
    Advance particle and ActiveParticle velocities by TimeStep in code units
    using precomputed gravitational/drag accelerations.

  Governing Physics & Discretization:
    Integrates dv/dt = -(dadt/a)*v + g over TimeStep using a(Time + TimeStep).
    Under the default VELOCITY_METHOD3 scheme, comoving expansion damping is
    applied semi-implicitly via coef = 0.5*(dadt/a)*TimeStep, coef1 = 1 - coef,
    and coef2 = 1 / (1 + coef), yielding v_new = (coef1*v + g*dt)*coef2.

  Algorithm Steps:
    Step 1: Verify rank ownership, particle presence, and acceleration arrays;
            evaluate expansion factor and Hubble drag multipliers.
    Step 2: Update standard ParticleVelocity on GPU or OpenMP CPU.
    Step 3: Print diagnostic particle state when ProblemType == 29.
    Step 4: Update ActiveParticle velocities on host with the same scheme.

  Residency & Invariants:
    Owning MPI rank only. GPU path acquires kParticles (kReadWrite) and
    kParticleAccel (kReadOnly), syncing particles back to host if ProblemType == 29.
*/
int grid::UpdateParticleVelocity(Real TimeStep) {
  // Step 1: Return early if non-owning rank, empty grid, or unaccelerated step.

  if (ProcessorNumber != MyProcessorNumber)
    return SUCCESS;

  if ((NumberOfParticles == 0 && NumberOfActiveParticles == 0) || ParticleAcceleration[0] == NULL)
    return SUCCESS;

  FLOAT a = 1.0, dadt;
#if defined(VELOCITY_METHOD1) || defined(VELOCITY_METHOD2)
  Real VelocityMidStep;
#endif
  int i, dim;

  FLOAT coef = 0.0, coef1 = 1.0, coef2 = 1.0;

  /* If using comoving coordinates, divide by a(t) first. */

  if (ComovingCoordinates)
    if (CosmologyComputeExpansionFactor(Time + TimeStep, &a, &dadt) == FAIL) {
      ENZO_FAIL("Error in CsomologyComputeExpansionFactors.");
    }

  /* Loop over dimensions. */
  [[maybe_unused]] const int inner_nt = enzo_omp::inner_threads();
  for (int d = 0; d < GridRank; d++) {
    if (ParticleAcceleration[d] == NULL) {
      ENZO_FAIL("No ParticleAcceleration present.");
    }
  }
  if (ComovingCoordinates) {
    coef = 0.5 * dadt / a * TimeStep;
    coef1 = 1.0 - coef;
    coef2 = 1.0 / (1.0 + coef);
  }
  // Step 2: Advance standard ParticleVelocity via GPU offload or OpenMP CPU loops.
  if (enzo::target::gpu_active() && NumberOfParticles > 0) {
    // Acquire device particle/acceleration views and launch a fused 1D velocity kernel.
    this->RequireOnDevice(enzo::target::kParticles, enzo::target::AccessMode::kReadWrite);
    this->RequireOnDevice(enzo::target::kParticleAccel, enzo::target::AccessMode::kReadOnly);
    Real *vx = this->GetDeviceParticleVelocity(0);
    Real *vy = (GridRank > 1) ? this->GetDeviceParticleVelocity(1) : nullptr;
    Real *vz = (GridRank > 2) ? this->GetDeviceParticleVelocity(2) : nullptr;
    const Real *ax = this->GetDeviceParticleAcceleration(0);
    const Real *ay = (GridRank > 1) ? this->GetDeviceParticleAcceleration(1) : nullptr;
    const Real *az = (GridRank > 2) ? this->GetDeviceParticleAcceleration(2) : nullptr;
    const int rank = GridRank;
    const bool comov = (ComovingCoordinates != 0);
#if defined(VELOCITY_METHOD1) || defined(VELOCITY_METHOD2)
    const FLOAT a_val = a;
    const FLOAT dadt_val = dadt;
#endif
    enzo::exec::ExecPolicy pol;
    pol.allow_gpu = true;
    enzo::exec::parallel_for_1d(NumberOfParticles, pol, [=](int pidx) {
      // Apply the configured VELOCITY_METHOD* integration rule per axis.
      auto step_v = [&](Real &v, Real acc_v) {
        if (comov) {
#ifdef VELOCITY_METHOD1
          const Real vm = v + acc_v * Real(0.5) * TimeStep;
          v += (-vm * static_cast<Real>(dadt_val / a_val) + acc_v) * TimeStep;
#endif
#ifdef VELOCITY_METHOD2
          v += (-v * static_cast<Real>(dadt_val / a_val) + acc_v) * TimeStep;
#endif
#ifdef VELOCITY_METHOD3
          v = static_cast<Real>((coef1 * v + acc_v * TimeStep) * coef2);
#endif
        } else {
          v += acc_v * TimeStep;
        }
      };
      step_v(vx[pidx], ax[pidx]);
      if (rank > 1 && vy != nullptr && ay != nullptr)
        step_v(vy[pidx], ay[pidx]);
      if (rank > 2 && vz != nullptr && az != nullptr)
        step_v(vz[pidx], az[pidx]);
    });
    // Diagnostic ProblemType 29 reads particle arrays on host below.
    if (ProblemType == 29) {
      this->RequireOnHost(enzo::target::kParticles, enzo::target::AccessMode::kReadOnly);
    }
  } else {
    // Host OpenMP path: dispatch independent static loops per spatial dimension.
#ifdef _OPENMP
#pragma omp parallel if (inner_nt > 1 && NumberOfParticles >= 32768) num_threads(inner_nt)
#endif
    for (int d = 0; d < GridRank; d++) {
      Real *vel = ParticleVelocity[d];
      const Real *acc = ParticleAcceleration[d];
      if (ComovingCoordinates) {
#ifdef _OPENMP
#pragma omp for schedule(static) nowait
#endif
        for (int pidx = 0; pidx < NumberOfParticles; pidx++) {
#ifdef VELOCITY_METHOD1
          Real VelocityMidStep = vel[pidx] + acc[pidx] * 0.5 * TimeStep;
          vel[pidx] += (-VelocityMidStep * dadt / a + acc[pidx]) * TimeStep;
#endif /* VELOCITY_METHOD1 */
#ifdef VELOCITY_METHOD2
          Real VelocityMidStep = vel[pidx];
          vel[pidx] += (-VelocityMidStep * dadt / a + acc[pidx]) * TimeStep;
#endif /* VELOCITY_METHOD2 */
#ifdef VELOCITY_METHOD3
          vel[pidx] = (coef1 * vel[pidx] + acc[pidx] * TimeStep) * coef2;
#endif /* VELOCITY_METHOD3 */
        }
      } else {
#ifdef _OPENMP
#pragma omp for schedule(static) nowait
#endif
        for (int pidx = 0; pidx < NumberOfParticles; pidx++)
          vel[pidx] += acc[pidx] * TimeStep;
      }
    }
  }

  // Step 3: Print diagnostic particle state for ProblemType 29 test verification.
  if (ProblemType == 29) {
    for (i = 0; i < NumberOfParticles; i++)
      enzo::print("id={}  {:f} {:f} {:f}  {:e} {:e} {:e} \n", ParticleNumber[i],
                  ParticlePosition[0][i], ParticlePosition[1][i], ParticlePosition[2][i],
                  ParticleVelocity[0][i], ParticleVelocity[1][i], ParticleVelocity[2][i]);
  }

  // Step 4: Advance ActiveParticle velocities on host with the same comoving/proper scheme.
  if (NumberOfActiveParticles > 0) {
    if (ComovingCoordinates) {
      if (CosmologyComputeExpansionFactor(Time + TimeStep, &a, &dadt) == FAIL) {
        ENZO_FAIL("Error in CsomologyComputeExpansionFactors.");
      }

      coef = 0.5 * dadt / a * TimeStep;
      coef1 = 1.0 - coef;
      coef2 = 1.0 / (1.0 + coef);

      for (i = 0; i < NumberOfActiveParticles; i++) {
        Real *apvel = ActiveParticles[i]->ReturnVelocity();

        for (dim = 0; dim < GridRank; dim++) {
#ifdef VELOCITY_METHOD1

          /* i) partially time-centered. */

          VelocityMidStep = apvel[dim] + ActiveParticleAcceleration[dim][i] * 0.5 * TimeStep;

          apvel[dim] +=
              (-VelocityMidStep * dadt / a + ActiveParticleAcceleration[dim][i]) * TimeStep;

#endif /* VELOCITY_METHOD1 */

#ifdef VELOCITY_METHOD2

          /* ii) partially backward. */

          VelocityMidStep = apvel[dim];

          apvel[dim] +=
              (-VelocityMidStep * dadt / a + ActiveParticleAcceleration[dim][i]) * TimeStep;

#endif /* VELOCITY_METHOD2 */

#ifdef VELOCITY_METHOD3

          /* iii) Semi-implicit way */

          apvel[dim] = (coef1 * apvel[dim] + ActiveParticleAcceleration[dim][i] * TimeStep) * coef2;

#endif /* VELOCITY_METHOD3 */
        }
        ActiveParticles[i]->SetVelocity(apvel);
      }
    } else {
      /* Otherwise, just add the acceleration. */

      for (i = 0; i < NumberOfActiveParticles; i++) {
        Real *apvel = ActiveParticles[i]->ReturnVelocity();

        for (dim = 0; dim < GridRank; dim++)
          apvel[dim] += ActiveParticleAcceleration[dim][i] * TimeStep;

        ActiveParticles[i]->SetVelocity(apvel);
      }
    }
  }

  return SUCCESS;
}
