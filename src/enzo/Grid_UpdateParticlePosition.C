/***********************************************************************
/
/  GRID CLASS (UPDATE PARTICLE POSITION FOR VELOCITY)
/
/  written by: Greg Bryan
/  date:       May, 1995
/  modified1:  David Collins
/  date:       July, 2009
/              Added OffProcessorUpdate.  This is to fix an error in 
/              DepositParticlePositions wherein particles need to be updated
/              before being interpolated into the Parent grid's
/              GravitatingMassFieldParticles, and the Parent may
/              be on a different process.
/           
/
/  PURPOSE:
/
/  NOTE:
/
************************************************************************/

#include <stdio.h>
#include <math.h>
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

Eint CosmologyComputeExpansionFactor(FLOAT time, FLOAT *a, FLOAT *dadt);

Eint grid::UpdateParticlePosition(Real TimeStep, Eint OffProcessorUpdate) {
  /* Return if this doesn't concern us. */
  /* OffProcessorUpdate defaults to FALSE */
  if (ProcessorNumber != MyProcessorNumber && OffProcessorUpdate == FALSE)
    return SUCCESS;

  if (NumberOfParticles == 0 && NumberOfActiveParticles == 0)
    return SUCCESS;

  FLOAT a = 1.0, dadt;
  Eint i, dim;

  //  if (debug)
  //    printf("UpdateParticlePosition: moving %" ISYM" particles forward by %" FSYM".\n",
  //	   NumberOfParticles, TimeStep);

  /* If using comoving coordinates, divide the acceleration by a(t) first.
     (We use abs(TimeStep) because this routine is occasionally used to
     move particles forward dt and then immediately reverse this (-dt);
     using abs(dt) keeps things consistent). */

  if (ComovingCoordinates)
    if (CosmologyComputeExpansionFactor(Time + 0.5 * fabs(TimeStep), &a, &dadt) == FAIL) {
      ENZO_FAIL("Error in CsomologyComputeExpansionFactors.");
    }

  Real Coefficient = TimeStep / a;
  /* Loop over dimensions. */

  if (NumberOfParticles > 0) {
    [[maybe_unused]] const int inner_nt = enzo_omp::inner_threads();
    for (dim = 0; dim < GridRank; dim++) {
      if (ParticleVelocity[dim] == NULL) {
        ENZO_FAIL("No ParticleVelocity present.");
      }
    }
#ifdef _OPENMP
#pragma omp parallel if (inner_nt > 1 && NumberOfParticles >= 32768) num_threads(inner_nt)
#endif
    for (Eint d = 0; d < GridRank; d++) {
      FLOAT *pos = ParticlePosition[d];
      const Real *vel = ParticleVelocity[d];
#ifdef _OPENMP
#pragma omp for schedule(static) nowait
#endif
      for (Eint pidx = 0; pidx < NumberOfParticles; pidx++)
        pos[pidx] += Coefficient * vel[pidx];
    }
  }

  if (NumberOfActiveParticles > 0) {
    for (i = 0; i < NumberOfActiveParticles; i++) {
      FLOAT *appos;
      Real *apvel;
      appos = ActiveParticles[i]->ReturnPosition();
      apvel = ActiveParticles[i]->ReturnVelocity();

      for (dim = 0; dim < GridRank; dim++)
        appos[dim] += Coefficient * apvel[dim];

      ActiveParticles[i]->SetPosition(appos);

      FLOAT period[3];
      for (dim = 0; dim < 3; dim++) {
        period[dim] = DomainRightEdge[dim] - DomainLeftEdge[dim];
      }
      ActiveParticles[i]->SetPositionPeriod(period);
    }
  }
  return SUCCESS;
}

Eint grid::UpdateParticlePositionsFused(Real TimeStep) {
  if (ProcessorNumber != MyProcessorNumber)
    return SUCCESS;

  if (NumberOfParticles == 0)
    return SUCCESS;

  const Real half_dt = Real(0.5) * TimeStep;
  FLOAT a = 1.0, dadt = 0.0;
  if (ComovingCoordinates) {
    if (CosmologyComputeExpansionFactor(Time + half_dt, &a, &dadt) == FAIL) {
      ENZO_FAIL("Error in CosmologyComputeExpansionFactors.");
    }
  }

  const Real pos_coef = TimeStep / a;
  for (Eint d = 0; d < GridRank; d++) {
    if (ParticleVelocity[d] == NULL) {
      ENZO_FAIL("No ParticleVelocity present.");
    }
  }

  [[maybe_unused]] const int inner_nt = enzo_omp::inner_threads();
  [[maybe_unused]] const bool use_omp =
      (inner_nt >= enzo_omp::max_threads() && inner_nt > 1 && NumberOfParticles >= 2048);

  if (ParticleAcceleration[0] == NULL) {
#ifdef _OPENMP
#pragma omp parallel if (use_omp)
#endif
    for (Eint d = 0; d < GridRank; d++) {
      FLOAT * __restrict__ pos = ParticlePosition[d];
      const Real * __restrict__ vel = ParticleVelocity[d];
#ifdef _OPENMP
#pragma omp for schedule(static) nowait
#endif
      for (Eint pidx = 0; pidx < NumberOfParticles; pidx++)
        pos[pidx] += pos_coef * vel[pidx];
    }
    return SUCCESS;
  }

  for (Eint d = 0; d < GridRank; d++) {
    if (ParticleAcceleration[d] == NULL) {
      ENZO_FAIL("No ParticleAcceleration present.");
    }
  }

  if (ComovingCoordinates) {
    const FLOAT coef = 0.5 * dadt / a * half_dt;
    const FLOAT coef1 = 1.0 - coef;
    const FLOAT coef2 = 1.0 / (1.0 + coef);
#ifdef _OPENMP
#pragma omp parallel if (use_omp)
#endif
    for (Eint d = 0; d < GridRank; d++) {
      FLOAT * __restrict__ pos = ParticlePosition[d];
      Real * __restrict__ vel = ParticleVelocity[d];
      const Real * __restrict__ acc = ParticleAcceleration[d];
#ifdef _OPENMP
#pragma omp for schedule(static) nowait
#endif
      for (Eint pidx = 0; pidx < NumberOfParticles; pidx++) {
        const Real a_dt = acc[pidx] * half_dt;
        const Real v_half = (coef1 * vel[pidx] + a_dt) * coef2;
        pos[pidx] += pos_coef * v_half;
        vel[pidx] = (coef1 * v_half + a_dt) * coef2;
      }
    }
  } else {
#ifdef _OPENMP
#pragma omp parallel if (use_omp)
#endif
    for (Eint d = 0; d < GridRank; d++) {
      FLOAT * __restrict__ pos = ParticlePosition[d];
      Real * __restrict__ vel = ParticleVelocity[d];
      const Real * __restrict__ acc = ParticleAcceleration[d];
#ifdef _OPENMP
#pragma omp for schedule(static) nowait
#endif
      for (Eint pidx = 0; pidx < NumberOfParticles; pidx++) {
        const Real a_dt = acc[pidx] * half_dt;
        const Real v_half = vel[pidx] + a_dt;
        pos[pidx] += pos_coef * v_half;
        vel[pidx] = v_half + a_dt;
      }
    }
  }

  return SUCCESS;
}
