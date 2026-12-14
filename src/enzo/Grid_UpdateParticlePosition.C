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
    for (dim = 0; dim < GridRank; dim++) {
      if (ParticleVelocity[dim] == NULL) {
        ENZO_FAIL("No ParticleVelocity present.");
      }
    }
    if (enzo::target::gpu_active()) {
      this->RequireOnDevice(enzo::target::kParticles, enzo::target::AccessMode::kReadWrite);
      FLOAT *px = this->GetDeviceParticlePosition(0);
      FLOAT *py = (GridRank > 1) ? this->GetDeviceParticlePosition(1) : nullptr;
      FLOAT *pz = (GridRank > 2) ? this->GetDeviceParticlePosition(2) : nullptr;
      const Real *vx = this->GetDeviceParticleVelocity(0);
      const Real *vy = (GridRank > 1) ? this->GetDeviceParticleVelocity(1) : nullptr;
      const Real *vz = (GridRank > 2) ? this->GetDeviceParticleVelocity(2) : nullptr;
      const Eint rank = GridRank;
      enzo::exec::ExecPolicy pol;
      pol.allow_gpu = true;
      enzo::exec::parallel_for_1d(NumberOfParticles, pol, [=](Eint pidx) {
        px[pidx] += Coefficient * vx[pidx];
        if (rank > 1 && py != nullptr && vy != nullptr)
          py[pidx] += Coefficient * vy[pidx];
        if (rank > 2 && pz != nullptr && vz != nullptr)
          pz[pidx] += Coefficient * vz[pidx];
      });
    } else {
      [[maybe_unused]] const int inner_nt = enzo_omp::inner_threads();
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

  if (enzo::target::gpu_active()) {
    this->RequireOnDevice(enzo::target::kParticles, enzo::target::AccessMode::kReadWrite);
    FLOAT *px = this->GetDeviceParticlePosition(0);
    FLOAT *py = (GridRank > 1) ? this->GetDeviceParticlePosition(1) : nullptr;
    FLOAT *pz = (GridRank > 2) ? this->GetDeviceParticlePosition(2) : nullptr;
    Real *vx = this->GetDeviceParticleVelocity(0);
    Real *vy = (GridRank > 1) ? this->GetDeviceParticleVelocity(1) : nullptr;
    Real *vz = (GridRank > 2) ? this->GetDeviceParticleVelocity(2) : nullptr;
    const Eint rank = GridRank;
    enzo::exec::ExecPolicy pol;
    pol.allow_gpu = true;

    if (ParticleAcceleration[0] == NULL) {
      enzo::exec::parallel_for_1d(NumberOfParticles, pol, [=](Eint pidx) {
        px[pidx] += pos_coef * vx[pidx];
        if (rank > 1 && py != nullptr && vy != nullptr)
          py[pidx] += pos_coef * vy[pidx];
        if (rank > 2 && pz != nullptr && vz != nullptr)
          pz[pidx] += pos_coef * vz[pidx];
      });
      return SUCCESS;
    }

    for (Eint d = 0; d < GridRank; d++) {
      if (ParticleAcceleration[d] == NULL) {
        ENZO_FAIL("No ParticleAcceleration present.");
      }
    }
    this->RequireOnDevice(enzo::target::kParticleAccel, enzo::target::AccessMode::kReadOnly);
    const Real *ax = this->GetDeviceParticleAcceleration(0);
    const Real *ay = (GridRank > 1) ? this->GetDeviceParticleAcceleration(1) : nullptr;
    const Real *az = (GridRank > 2) ? this->GetDeviceParticleAcceleration(2) : nullptr;

    if (ComovingCoordinates) {
      const FLOAT coef = 0.5 * dadt / a * half_dt;
      const FLOAT coef1 = 1.0 - coef;
      const FLOAT coef2 = 1.0 / (1.0 + coef);
      enzo::exec::parallel_for_1d(NumberOfParticles, pol, [=](Eint pidx) {
        {
          const Real a_dt = ax[pidx] * half_dt;
          const Real v_half = (coef1 * vx[pidx] + a_dt) * coef2;
          px[pidx] += pos_coef * v_half;
          vx[pidx] = (coef1 * v_half + a_dt) * coef2;
        }
        if (rank > 1 && py != nullptr && vy != nullptr && ay != nullptr) {
          const Real a_dt = ay[pidx] * half_dt;
          const Real v_half = (coef1 * vy[pidx] + a_dt) * coef2;
          py[pidx] += pos_coef * v_half;
          vy[pidx] = (coef1 * v_half + a_dt) * coef2;
        }
        if (rank > 2 && pz != nullptr && vz != nullptr && az != nullptr) {
          const Real a_dt = az[pidx] * half_dt;
          const Real v_half = (coef1 * vz[pidx] + a_dt) * coef2;
          pz[pidx] += pos_coef * v_half;
          vz[pidx] = (coef1 * v_half + a_dt) * coef2;
        }
      });
    } else {
      enzo::exec::parallel_for_1d(NumberOfParticles, pol, [=](Eint pidx) {
        {
          const Real a_dt = ax[pidx] * half_dt;
          const Real v_half = vx[pidx] + a_dt;
          px[pidx] += pos_coef * v_half;
          vx[pidx] = v_half + a_dt;
        }
        if (rank > 1 && py != nullptr && vy != nullptr && ay != nullptr) {
          const Real a_dt = ay[pidx] * half_dt;
          const Real v_half = vy[pidx] + a_dt;
          py[pidx] += pos_coef * v_half;
          vy[pidx] = v_half + a_dt;
        }
        if (rank > 2 && pz != nullptr && vz != nullptr && az != nullptr) {
          const Real a_dt = az[pidx] * half_dt;
          const Real v_half = vz[pidx] + a_dt;
          pz[pidx] += pos_coef * v_half;
          vz[pidx] = v_half + a_dt;
        }
      });
    }
    return SUCCESS;
  }

  [[maybe_unused]] const int inner_nt = enzo_omp::inner_threads();
  [[maybe_unused]] const bool use_omp =
      (inner_nt >= enzo_omp::max_threads() && inner_nt > 1 && NumberOfParticles >= 2048);

  if (ParticleAcceleration[0] == NULL) {
#ifdef _OPENMP
#pragma omp parallel if (use_omp)
#endif
    for (Eint d = 0; d < GridRank; d++) {
      FLOAT *__restrict__ pos = ParticlePosition[d];
      const Real *__restrict__ vel = ParticleVelocity[d];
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
      FLOAT *__restrict__ pos = ParticlePosition[d];
      Real *__restrict__ vel = ParticleVelocity[d];
      const Real *__restrict__ acc = ParticleAcceleration[d];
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
      FLOAT *__restrict__ pos = ParticlePosition[d];
      Real *__restrict__ vel = ParticleVelocity[d];
      const Real *__restrict__ acc = ParticleAcceleration[d];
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
