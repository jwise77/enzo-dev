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

struct UppGridDesc {
  FLOAT *px;
  FLOAT *py;
  FLOAT *pz;
  Real *vx;
  Real *vy;
  Real *vz;
  const Real *ax;
  const Real *ay;
  const Real *az;
  int npart;
  int rank;
  int has_accel;
  int comoving;
  Real half_dt;
  Real pos_coef;
  FLOAT coef1;
  FLOAT coef2;
};

ENZO_BEGIN_DECLARE_TARGET

inline void drift_particle_axis(FLOAT *pos, const Real *vel, int pidx, Real pos_coef) noexcept {
  pos[pidx] += pos_coef * vel[pidx];
}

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

ENZO_END_DECLARE_TARGET

}  // namespace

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
    if (ProcessorNumber == MyProcessorNumber && NumberOfStars > 0) {
      StarParticlesDirty = true;
    }
    for (dim = 0; dim < GridRank; dim++) {
      if (ParticleVelocity[dim] == NULL) {
        ENZO_FAIL("No ParticleVelocity present.");
      }
    }
    if (enzo::target::gpu_active() && ProcessorNumber == MyProcessorNumber) {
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

int grid::UpdateParticlePositionsFused(Real TimeStep) {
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

  [[maybe_unused]] const int inner_nt = enzo_omp::inner_threads();
  [[maybe_unused]] const bool use_omp =
      (inner_nt >= enzo_omp::max_threads() && inner_nt > 1 && NumberOfParticles >= 2048);

  if (ParticleAcceleration[0] == NULL) {
#ifdef _OPENMP
#pragma omp parallel if (use_omp)
#endif
    for (int d = 0; d < GridRank; d++) {
      FLOAT *__restrict__ pos = ParticlePosition[d];
      const Real *__restrict__ vel = ParticleVelocity[d];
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

  if (ComovingCoordinates) {
    const FLOAT coef = 0.5 * dadt / a * half_dt;
    const FLOAT coef1 = 1.0 - coef;
    const FLOAT coef2 = 1.0 / (1.0 + coef);
#ifdef _OPENMP
#pragma omp parallel if (use_omp)
#endif
    for (int d = 0; d < GridRank; d++) {
      FLOAT *__restrict__ pos = ParticlePosition[d];
      Real *__restrict__ vel = ParticleVelocity[d];
      const Real *__restrict__ acc = ParticleAcceleration[d];
#ifdef _OPENMP
#pragma omp for schedule(static) nowait
#endif
      for (int pidx = 0; pidx < NumberOfParticles; pidx++) {
        advance_particle_axis(pos, vel, acc, pidx, true, true, half_dt, pos_coef, coef1, coef2);
      }
    }
  } else {
#ifdef _OPENMP
#pragma omp parallel if (use_omp)
#endif
    for (int d = 0; d < GridRank; d++) {
      FLOAT *__restrict__ pos = ParticlePosition[d];
      Real *__restrict__ vel = ParticleVelocity[d];
      const Real *__restrict__ acc = ParticleAcceleration[d];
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

bool enzo::level::LevelPipeline::UpdateParticlePositionsLevelDevice(HierarchyEntry *Grids[],
                                                                    int NumberOfGrids) {
  if (!enzo::target::gpu_active() || TracerParticleOn || ProblemType == 23 || ProblemType == 29) {
    return false;
  }
  if (NumberOfGrids <= 0 || Grids == nullptr) {
    return true;
  }

  constexpr std::int32_t kTile = 256;
  std::vector<UppGridDesc> h_descs;
  std::vector<enzo::batch::BatchTile> h_tiles;
  h_descs.reserve(static_cast<std::size_t>(NumberOfGrids));

  for (int g1 = 0; g1 < NumberOfGrids; ++g1) {
    grid *g = Grids[g1]->GridData;
    if (g == nullptr || g->ProcessorNumber != MyProcessorNumber) {
      continue;
    }
    const Real dt = g->dtFixed;
    if (dt < Real(0) || g->NumberOfActiveParticles > 0) {
      return false;
    }
    if (g->NumberOfParticles <= 0) {
      continue;
    }
    if (g->NumberOfStars > 0) {
      g->MarkStarParticlesDirty();
    }
    for (int d = 0; d < g->GridRank; ++d) {
      if (g->ParticleVelocity[d] == NULL) {
        ENZO_FAIL("No ParticleVelocity present.");
      }
    }
    const bool has_accel = (g->ParticleAcceleration[0] != NULL);
    if (has_accel) {
      for (int d = 0; d < g->GridRank; ++d) {
        if (g->ParticleAcceleration[d] == NULL) {
          ENZO_FAIL("No ParticleAcceleration present.");
        }
      }
    }

    const Real half_dt = Real(0.5) * dt;
    FLOAT a = 1.0, dadt = 0.0;
    if (ComovingCoordinates) {
      if (CosmologyComputeExpansionFactor(g->Time + half_dt, &a, &dadt) == FAIL) {
        ENZO_FAIL("Error in CosmologyComputeExpansionFactors.");
      }
    }

    g->RequireOnDevice(enzo::target::kParticles, enzo::target::AccessMode::kReadWrite);
    if (has_accel) {
      g->RequireOnDevice(enzo::target::kParticleAccel, enzo::target::AccessMode::kReadOnly);
    }

    UppGridDesc gd{};
    gd.px = g->GetDeviceParticlePosition(0);
    gd.py = (g->GridRank > 1) ? g->GetDeviceParticlePosition(1) : nullptr;
    gd.pz = (g->GridRank > 2) ? g->GetDeviceParticlePosition(2) : nullptr;
    gd.vx = g->GetDeviceParticleVelocity(0);
    gd.vy = (g->GridRank > 1) ? g->GetDeviceParticleVelocity(1) : nullptr;
    gd.vz = (g->GridRank > 2) ? g->GetDeviceParticleVelocity(2) : nullptr;
    gd.ax = has_accel ? g->GetDeviceParticleAcceleration(0) : nullptr;
    gd.ay = (has_accel && g->GridRank > 1) ? g->GetDeviceParticleAcceleration(1) : nullptr;
    gd.az = (has_accel && g->GridRank > 2) ? g->GetDeviceParticleAcceleration(2) : nullptr;
    gd.npart = g->NumberOfParticles;
    gd.rank = g->GridRank;
    gd.has_accel = has_accel ? 1 : 0;
    gd.comoving = ComovingCoordinates ? 1 : 0;
    gd.half_dt = half_dt;
    gd.pos_coef = static_cast<Real>(dt / a);
    if (ComovingCoordinates) {
      const FLOAT coef = FLOAT(0.5) * dadt / a * half_dt;
      gd.coef1 = FLOAT(1.0) - coef;
      gd.coef2 = FLOAT(1.0) / (FLOAT(1.0) + coef);
    } else {
      gd.coef1 = FLOAT(1.0);
      gd.coef2 = FLOAT(1.0);
    }

    const std::int32_t di = static_cast<std::int32_t>(h_descs.size());
    h_descs.push_back(gd);
    enzo::batch::append_batch_tiles(h_tiles, di, static_cast<std::int32_t>(gd.npart), kTile);
  }

  if (h_tiles.empty()) {
    return true;
  }

  enzo::staging::StagingPack pack;
  auto s_descs = pack.reserve(h_descs);
  auto s_tiles = pack.reserve(h_tiles);
  pack.allocate();
  pack.copy_in(s_descs, h_descs);
  pack.copy_in(s_tiles, h_tiles);
  pack.upload();

  const auto *d_descs = pack.device_ptr(s_descs);
  const auto *d_tiles = pack.device_ptr(s_tiles);

  enzo::batch::for_each_tiled_batch<kTile>(
      d_tiles, h_tiles.size(), [d_descs](std::int32_t desc_idx, std::int32_t pidx_i32) noexcept {
        const UppGridDesc gd = d_descs[desc_idx];
        const int pidx = static_cast<int>(pidx_i32);
        if (pidx < gd.npart) {
          advance_particle_axes(gd.px, gd.py, gd.pz, gd.vx, gd.vy, gd.vz, gd.ax, gd.ay, gd.az, pidx,
                                gd.rank, gd.has_accel != 0, gd.comoving != 0, gd.half_dt,
                                gd.pos_coef, gd.coef1, gd.coef2);
        }
      });

  return true;
}
