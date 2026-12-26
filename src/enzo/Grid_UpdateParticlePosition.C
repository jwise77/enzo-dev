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
#include <cstdint>
#include <cstring>
#include <vector>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "EnzoBatchExec.h"
#include "EnzoDeviceStaging.h"
#include "EnzoExec.h"
#include "EnzoLevelPipeline.h"
#include "EnzoOpenMP.h"
#include "EnzoTarget.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "Hierarchy.h"
#include "ActiveParticle.h"

/* function prototypes */

namespace {

// Device- and host-callable particle drift and leapfrog step helpers.
ENZO_BEGIN_DECLARE_TARGET

inline void drift_particle_axis(FLOAT *pos, const Real *vel, int pidx, Real pos_coef) noexcept {
  pos[pidx] += pos_coef * vel[pidx];
}

// Drift a single particle along up to GridRank axes by pos_coef * vel (code units).
inline void drift_particle_axes(FLOAT *px, FLOAT *py, FLOAT *pz, const Real *vx, const Real *vy,
                                const Real *vz, int pidx, int rank, Real pos_coef) noexcept {
  drift_particle_axis(px, vx, pidx, pos_coef);
  if (rank > 1 && py != nullptr && vy != nullptr) {
    drift_particle_axis(py, vy, pidx, pos_coef);
  }
  if (rank > 2 && pz != nullptr && vz != nullptr) {
    drift_particle_axis(pz, vz, pidx, pos_coef);
  }
}

// Advance one particle coordinate and velocity across a kick-drift-kick step (or
// pure drift if !has_accel). Applies comoving Hubble drag via coef1/coef2 when enabled.
inline void advance_particle_axis(FLOAT *pos, Real *vel, const Real *acc, int pidx, bool has_accel,
                                  bool comoving, Real half_dt, Real pos_coef, FLOAT coef1,
                                  FLOAT coef2) noexcept {
  if (!has_accel) {
    drift_particle_axis(pos, vel, pidx, pos_coef);
    return;
  }
  const Real a_dt = acc[pidx] * half_dt;
  if (comoving) {
    const Real v_half = static_cast<Real>((coef1 * vel[pidx] + a_dt) * coef2);
    pos[pidx] += pos_coef * v_half;
    vel[pidx] = static_cast<Real>((coef1 * v_half + a_dt) * coef2);
  } else {
    const Real v_half = vel[pidx] + a_dt;
    pos[pidx] += pos_coef * v_half;
    vel[pidx] = v_half + a_dt;
  }
}

// Advance one particle's position and velocity across up to GridRank active axes.
inline void advance_particle_axes(FLOAT *px, FLOAT *py, FLOAT *pz, Real *vx, Real *vy, Real *vz,
                                  const Real *ax, const Real *ay, const Real *az, int pidx,
                                  int rank, bool has_accel, bool comoving, Real half_dt,
                                  Real pos_coef, FLOAT coef1, FLOAT coef2) noexcept {
  advance_particle_axis(px, vx, ax, pidx, has_accel, comoving, half_dt, pos_coef, coef1, coef2);
  if (rank > 1 && py != nullptr && vy != nullptr && (!has_accel || ay != nullptr)) {
    advance_particle_axis(py, vy, ay, pidx, has_accel, comoving, half_dt, pos_coef, coef1, coef2);
  }
  if (rank > 2 && pz != nullptr && vz != nullptr && (!has_accel || az != nullptr)) {
    advance_particle_axis(pz, vz, az, pidx, has_accel, comoving, half_dt, pos_coef, coef1, coef2);
  }
}

// End target-callable particle drift and leapfrog helpers.
ENZO_END_DECLARE_TARGET

}  // namespace

/* Drift standard particles and ActiveParticles by TimeStep / a(t) in code units.
   Supports OffProcessorUpdate != FALSE for remote parent-grid mass deposition,
   GPU execution on owning ranks, and reversible negative-TimeStep shifts. Marks
   StarParticlesDirty when stars are present on the owning rank. */
int grid::UpdateParticlePosition(Real TimeStep, int OffProcessorUpdate) {
  /* Return if this doesn't concern us. */
  /* OffProcessorUpdate defaults to FALSE */
  if (ProcessorNumber != MyProcessorNumber && OffProcessorUpdate == FALSE)
    return SUCCESS;

  if (NumberOfParticles == 0 && NumberOfActiveParticles == 0)
    return SUCCESS;

  FLOAT a = 1.0, dadt;
  int i, dim;

  //  if (debug)
  //    printf("UpdateParticlePosition: moving %" ISYM" particles forward by %" FSYM".\n",
  //     NumberOfParticles, TimeStep);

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
    if (ProcessorNumber == MyProcessorNumber && NumberOfStars > 0) {
      StarParticlesDirty = true;
    }
    for (dim = 0; dim < GridRank; dim++) {
      if (ParticleVelocity[dim] == NULL) {
        ENZO_FAIL("No ParticleVelocity present.");
      }
    }
    if (enzo::target::gpu_active() && ProcessorNumber == MyProcessorNumber) {
      // Stage particle buffers on device and fuse all active axes into one 1D kernel.
      this->RequireOnDevice(enzo::target::kParticles, enzo::target::AccessMode::kReadWrite);
      FLOAT *px = this->GetDeviceParticlePosition(0);
      FLOAT *py = (GridRank > 1) ? this->GetDeviceParticlePosition(1) : nullptr;
      FLOAT *pz = (GridRank > 2) ? this->GetDeviceParticlePosition(2) : nullptr;
      const Real *vx = this->GetDeviceParticleVelocity(0);
      const Real *vy = (GridRank > 1) ? this->GetDeviceParticleVelocity(1) : nullptr;
      const Real *vz = (GridRank > 2) ? this->GetDeviceParticleVelocity(2) : nullptr;
      const int rank = GridRank;
      enzo::exec::ExecPolicy pol;
      pol.allow_gpu = true;
      enzo::exec::parallel_for_1d(NumberOfParticles, pol, [=](int pidx) {
        drift_particle_axes(px, py, pz, vx, vy, vz, pidx, rank, Coefficient);
      });
    } else {
      // Host fallback: parallelize large particle arrays with non-blocking axis loops.
      [[maybe_unused]] const int inner_nt = enzo_omp::inner_threads();
#ifdef _OPENMP
#pragma omp parallel if (inner_nt > 1 && NumberOfParticles >= 32768) num_threads(inner_nt)
#endif
      for (int d = 0; d < GridRank; d++) {
        FLOAT *pos = ParticlePosition[d];
        const Real *vel = ParticleVelocity[d];
#ifdef _OPENMP
#pragma omp for schedule(static) nowait
#endif
        for (int pidx = 0; pidx < NumberOfParticles; pidx++)
          drift_particle_axis(pos, vel, pidx, Coefficient);
      }
    }
  }

  // Advance ActiveParticles on host using the same midpoint comoving drift factor.
  if (NumberOfActiveParticles > 0) {
    for (i = 0; i < NumberOfActiveParticles; i++) {
      FLOAT *appos;
      Real *apvel;
      appos = ActiveParticles[i]->ReturnPosition();
      apvel = ActiveParticles[i]->ReturnVelocity();

      for (dim = 0; dim < GridRank; dim++)
        appos[dim] += Coefficient * apvel[dim];

      ActiveParticles[i]->SetPosition(appos);
    }
  }
  return SUCCESS;
}

/*
  Purpose:
    Fuse the symplectic kick-drift-kick particle update (or pure drift when no
    accelerations are attached) into a single pass over grid particles for
    improved cache reuse and minimal GPU kernel-launch overhead.

  Governing Physics & Discretization:
    Evaluates the comoving expansion factor a and dadt at midpoint Time + 0.5*dt,
    computing code-unit drift factor pos_coef = dt / a and semi-implicit Hubble
    drag multipliers coef1 = 1 - 0.5*(dadt/a)*half_dt and
    coef2 = 1 / (1 + 0.5*(dadt/a)*half_dt) across half_dt = 0.5 * TimeStep.

  Algorithm Steps:
    Step 1: Verify grid ownership, particle presence, star-cache dirty state,
            velocity pointers, and midpoint expansion factor.
    Step 2: On active GPU targets, stage particles (and accelerations) and
            dispatch a single 1D fused drift or kick-drift-kick kernel.
    Step 3: On host, run pure OpenMP drift when ParticleAcceleration[0] is NULL.
    Step 4: On host, run OpenMP fused kick-drift-kick with RestrictPtr views for
            comoving or non-comoving coordinates.

  Residency & Invariants:
    Executes only on the owning MPI rank (ProcessorNumber == MyProcessorNumber).
    GPU mode acquires kParticles (kReadWrite) and kParticleAccel (kReadOnly).
    Marks StarParticlesDirty = true when NumberOfStars > 0.
*/
int grid::UpdateParticlePositionsFused(Real TimeStep) {
  // Step 1: Check rank ownership, validate velocity arrays, and compute midpoint a(t).
  if (ProcessorNumber != MyProcessorNumber)
    return SUCCESS;

  if (NumberOfParticles == 0)
    return SUCCESS;

  if (NumberOfStars > 0) {
    StarParticlesDirty = true;
  }

  const Real half_dt = Real(0.5) * TimeStep;
  FLOAT a = 1.0, dadt = 0.0;
  if (ComovingCoordinates) {
    if (CosmologyComputeExpansionFactor(Time + half_dt, &a, &dadt) == FAIL) {
      ENZO_FAIL("Error in CosmologyComputeExpansionFactors.");
    }
  }

  const Real pos_coef = TimeStep / a;
  for (int d = 0; d < GridRank; d++) {
    if (ParticleVelocity[d] == NULL) {
      ENZO_FAIL("No ParticleVelocity present.");
    }
  }

  // Step 2: GPU path fusing drift or kick-drift-kick across all dimensions.
  if (enzo::target::gpu_active()) {
    this->RequireOnDevice(enzo::target::kParticles, enzo::target::AccessMode::kReadWrite);
    FLOAT *px = this->GetDeviceParticlePosition(0);
    FLOAT *py = (GridRank > 1) ? this->GetDeviceParticlePosition(1) : nullptr;
    FLOAT *pz = (GridRank > 2) ? this->GetDeviceParticlePosition(2) : nullptr;
    Real *vx = this->GetDeviceParticleVelocity(0);
    Real *vy = (GridRank > 1) ? this->GetDeviceParticleVelocity(1) : nullptr;
    Real *vz = (GridRank > 2) ? this->GetDeviceParticleVelocity(2) : nullptr;
    const int rank = GridRank;
    enzo::exec::ExecPolicy pol;
    pol.allow_gpu = true;

    if (ParticleAcceleration[0] == NULL) {
      enzo::exec::parallel_for_1d(NumberOfParticles, pol, [=](int pidx) {
        drift_particle_axes(px, py, pz, vx, vy, vz, pidx, rank, pos_coef);
      });
      return SUCCESS;
    }

    for (int d = 0; d < GridRank; d++) {
      if (ParticleAcceleration[d] == NULL) {
        ENZO_FAIL("No ParticleAcceleration present.");
      }
    }
    this->RequireOnDevice(enzo::target::kParticleAccel, enzo::target::AccessMode::kReadOnly);
    const Real *ax = this->GetDeviceParticleAcceleration(0);
    const Real *ay = (GridRank > 1) ? this->GetDeviceParticleAcceleration(1) : nullptr;
    const Real *az = (GridRank > 2) ? this->GetDeviceParticleAcceleration(2) : nullptr;

    // Precompute semi-implicit Hubble drag factors once on host for the device lambda.
    const bool comoving = (ComovingCoordinates != 0);
    FLOAT coef1 = FLOAT(1.0);
    FLOAT coef2 = FLOAT(1.0);
    if (comoving) {
      const FLOAT coef = FLOAT(0.5) * dadt / a * half_dt;
      coef1 = FLOAT(1.0) - coef;
      coef2 = FLOAT(1.0) / (FLOAT(1.0) + coef);
    }
    enzo::exec::parallel_for_1d(NumberOfParticles, pol, [=](int pidx) {
      advance_particle_axes(px, py, pz, vx, vy, vz, ax, ay, az, pidx, rank, true, comoving, half_dt,
                            pos_coef, coef1, coef2);
    });
    return SUCCESS;
  }

  // Enable OpenMP only when full thread team is available and particle count justifies it.
  [[maybe_unused]] const int inner_nt = enzo_omp::inner_threads();
  [[maybe_unused]] const bool use_omp =
      (inner_nt >= enzo_omp::max_threads() && inner_nt > 1 && NumberOfParticles >= 2048);

  // Step 3: CPU drift-only path when no accelerations exist.
  if (ParticleAcceleration[0] == NULL) {
#ifdef _OPENMP
#pragma omp parallel if (use_omp)
#endif
    for (int d = 0; d < GridRank; d++) {
      enzo::RestrictPtr<FLOAT> pos = ParticlePosition[d];
      enzo::RestrictPtr<const Real> vel = ParticleVelocity[d];
#ifdef _OPENMP
#pragma omp for schedule(static) nowait
#endif
      for (int pidx = 0; pidx < NumberOfParticles; pidx++)
        drift_particle_axis(pos, vel, pidx, pos_coef);
    }
    return SUCCESS;
  }

  for (int d = 0; d < GridRank; d++) {
    if (ParticleAcceleration[d] == NULL) {
      ENZO_FAIL("No ParticleAcceleration present.");
    }
  }

  // Step 4: CPU fused kick-drift-kick using RestrictPtr for vectorization.
  if (ComovingCoordinates) {
    const FLOAT coef = 0.5 * dadt / a * half_dt;
    const FLOAT coef1 = 1.0 - coef;
    const FLOAT coef2 = 1.0 / (1.0 + coef);
#ifdef _OPENMP
#pragma omp parallel if (use_omp)
#endif
    for (int d = 0; d < GridRank; d++) {
      enzo::RestrictPtr<FLOAT> pos = ParticlePosition[d];
      enzo::RestrictPtr<Real> vel = ParticleVelocity[d];
      enzo::RestrictPtr<const Real> acc = ParticleAcceleration[d];
#ifdef _OPENMP
#pragma omp for schedule(static) nowait
#endif
      for (int pidx = 0; pidx < NumberOfParticles; pidx++) {
        advance_particle_axis(pos, vel, acc, pidx, true, true, half_dt, pos_coef, coef1, coef2);
      }
    }
  } else {
    // Non-comoving coordinates: pure velocity kicks with unit drag multipliers.
#ifdef _OPENMP
#pragma omp parallel if (use_omp)
#endif
    for (int d = 0; d < GridRank; d++) {
      enzo::RestrictPtr<FLOAT> pos = ParticlePosition[d];
      enzo::RestrictPtr<Real> vel = ParticleVelocity[d];
      enzo::RestrictPtr<const Real> acc = ParticleAcceleration[d];
#ifdef _OPENMP
#pragma omp for schedule(static) nowait
#endif
      for (int pidx = 0; pidx < NumberOfParticles; pidx++) {
        advance_particle_axis(pos, vel, acc, pidx, true, false, half_dt, pos_coef, FLOAT(1.0),
                              FLOAT(1.0));
      }
    }
  }

  return SUCCESS;
}
