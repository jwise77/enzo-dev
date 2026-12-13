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
#include "EnzoOpenMP.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "ActiveParticle.h"

/* function prototypes */

#define VELOCITY_METHOD3

Eint CosmologyComputeExpansionFactor(FLOAT time, FLOAT *a, FLOAT *dadt);

Eint grid::UpdateParticleVelocity(Real TimeStep) {
  /* Return if this doesn't concern us. */

  if (ProcessorNumber != MyProcessorNumber)
    return SUCCESS;

  if ((NumberOfParticles == 0 && NumberOfActiveParticles == 0) || ParticleAcceleration[0] == NULL)
    return SUCCESS;

  FLOAT a = 1.0, dadt;
#if defined(VELOCITY_METHOD1) || defined(VELOCITY_METHOD2)
  Real VelocityMidStep;
#endif
  Eint i, dim;

  FLOAT coef = 0.0, coef1 = 1.0, coef2 = 1.0;

  /* If using comoving coordinates, divide by a(t) first. */

  if (ComovingCoordinates)
    if (CosmologyComputeExpansionFactor(Time + TimeStep, &a, &dadt) == FAIL) {
      ENZO_FAIL("Error in CsomologyComputeExpansionFactors.");
    }

  /* Loop over dimensions. */
  [[maybe_unused]] const int inner_nt = enzo_omp::inner_threads();
  for (Eint d = 0; d < GridRank; d++) {
    if (ParticleAcceleration[d] == NULL) {
      ENZO_FAIL("No ParticleAcceleration present.");
    }
  }
  if (ComovingCoordinates) {
    coef = 0.5 * dadt / a * TimeStep;
    coef1 = 1.0 - coef;
    coef2 = 1.0 / (1.0 + coef);
  }
#ifdef _OPENMP
#pragma omp parallel if (inner_nt > 1 && NumberOfParticles >= 32768) num_threads(inner_nt)
#endif
  for (Eint d = 0; d < GridRank; d++) {
    Real *vel = ParticleVelocity[d];
    const Real *acc = ParticleAcceleration[d];
    if (ComovingCoordinates) {
#ifdef _OPENMP
#pragma omp for schedule(static) nowait
#endif
      for (Eint pidx = 0; pidx < NumberOfParticles; pidx++) {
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
      for (Eint pidx = 0; pidx < NumberOfParticles; pidx++)
        vel[pidx] += acc[pidx] * TimeStep;
    }
  }

  if (ProblemType == 29) {
    for (i = 0; i < NumberOfParticles; i++)
      enzo::print("id={}  {:f} {:f} {:f}  {:e} {:e} {:e} \n", ParticleNumber[i],
                  ParticlePosition[0][i], ParticlePosition[1][i], ParticlePosition[2][i],
                  ParticleVelocity[0][i], ParticleVelocity[1][i], ParticleVelocity[2][i]);
  }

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
