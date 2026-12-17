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
#include "EnzoDevicePool.h"
#include "EnzoExec.h"
#include "EnzoGpuBatch.h"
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
  Eint npart;
  Eint rank;
  Eint has_accel;
  Eint comoving;
  Real half_dt;
  Real pos_coef;
  FLOAT coef1;
  FLOAT coef2;
};

struct UppTile {
  Eint desc_idx;
  Eint start_idx;
};

}  // namespace

bool EnzoGpuBatch::UpdateParticlePositionsLevelDevice(HierarchyEntry *Grids[], Eint NumberOfGrids) {
  if (!enzo::target::gpu_active() || TracerParticleOn || ProblemType == 23 || ProblemType == 29) {
    return false;
  }
  if (NumberOfGrids <= 0 || Grids == nullptr) {
    return true;
  }

  constexpr Eint kTile = 256;
  std::vector<UppGridDesc> h_descs;
  std::vector<UppTile> h_tiles;
  h_descs.reserve(static_cast<std::size_t>(NumberOfGrids));

  for (Eint g1 = 0; g1 < NumberOfGrids; ++g1) {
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
    for (Eint d = 0; d < g->GridRank; ++d) {
      if (g->ParticleVelocity[d] == NULL) {
        ENZO_FAIL("No ParticleVelocity present.");
      }
    }
    const bool has_accel = (g->ParticleAcceleration[0] != NULL);
    if (has_accel) {
      for (Eint d = 0; d < g->GridRank; ++d) {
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

    const Eint di = static_cast<Eint>(h_descs.size());
    h_descs.push_back(gd);
    for (Eint p0 = 0; p0 < gd.npart; p0 += kTile) {
      h_tiles.push_back({di, p0});
    }
  }

  if (h_tiles.empty()) {
    return true;
  }

  auto align16 = [](std::size_t n) noexcept -> std::size_t { return (n + 15u) & ~std::size_t(15u); };
  const std::size_t desc_bytes = h_descs.size() * sizeof(UppGridDesc);
  const std::size_t tile_bytes = h_tiles.size() * sizeof(UppTile);
  const std::size_t off_tiles = align16(desc_bytes);
  const std::size_t total_bytes = align16(off_tiles + tile_bytes);

  thread_local std::vector<std::uint8_t> h_pack;
  if (h_pack.size() < total_bytes) {
    h_pack.resize(total_bytes);
  }
  std::memcpy(h_pack.data(), h_descs.data(), desc_bytes);
  std::memcpy(h_pack.data() + off_tiles, h_tiles.data(), tile_bytes);

  std::uint8_t *d_pack = nullptr;
  if (enzo::target::unified_memory_compiled()) {
    d_pack = h_pack.data();
  } else {
    d_pack = static_cast<std::uint8_t *>(enzo::device_pool::alloc_device_slab(total_bytes));
    enzo::device_pool::memcpy_h2d(d_pack, h_pack.data(), total_bytes, 0,
                                  enzo::target::FieldGroupIndex::kCount);
  }

  const auto *d_descs = reinterpret_cast<const UppGridDesc *>(d_pack);
  const auto *d_tiles = reinterpret_cast<const UppTile *>(d_pack + off_tiles);
  const std::size_t nthr = h_tiles.size() * static_cast<std::size_t>(kTile);

#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
#pragma omp target teams distribute parallel for thread_limit(256) is_device_ptr(d_descs, d_tiles)
#endif
  for (std::size_t wi = 0; wi < nthr; ++wi) {
    const std::size_t bid = wi / static_cast<std::size_t>(kTile);
    const Eint tid = static_cast<Eint>(wi - bid * static_cast<std::size_t>(kTile));
    const UppTile tile = d_tiles[bid];
    const UppGridDesc gd = d_descs[tile.desc_idx];
    const Eint pidx = tile.start_idx + tid;
    if (pidx >= gd.npart) {
      continue;
    }
    if (gd.has_accel == 0) {
      gd.px[pidx] += gd.pos_coef * gd.vx[pidx];
      if (gd.rank > 1 && gd.py != nullptr && gd.vy != nullptr) {
        gd.py[pidx] += gd.pos_coef * gd.vy[pidx];
      }
      if (gd.rank > 2 && gd.pz != nullptr && gd.vz != nullptr) {
        gd.pz[pidx] += gd.pos_coef * gd.vz[pidx];
      }
    } else if (gd.comoving != 0) {
      {
        const Real a_dt = gd.ax[pidx] * gd.half_dt;
        const Real v_half = static_cast<Real>((gd.coef1 * gd.vx[pidx] + a_dt) * gd.coef2);
        gd.px[pidx] += gd.pos_coef * v_half;
        gd.vx[pidx] = static_cast<Real>((gd.coef1 * v_half + a_dt) * gd.coef2);
      }
      if (gd.rank > 1 && gd.py != nullptr && gd.vy != nullptr && gd.ay != nullptr) {
        const Real a_dt = gd.ay[pidx] * gd.half_dt;
        const Real v_half = static_cast<Real>((gd.coef1 * gd.vy[pidx] + a_dt) * gd.coef2);
        gd.py[pidx] += gd.pos_coef * v_half;
        gd.vy[pidx] = static_cast<Real>((gd.coef1 * v_half + a_dt) * gd.coef2);
      }
      if (gd.rank > 2 && gd.pz != nullptr && gd.vz != nullptr && gd.az != nullptr) {
        const Real a_dt = gd.az[pidx] * gd.half_dt;
        const Real v_half = static_cast<Real>((gd.coef1 * gd.vz[pidx] + a_dt) * gd.coef2);
        gd.pz[pidx] += gd.pos_coef * v_half;
        gd.vz[pidx] = static_cast<Real>((gd.coef1 * v_half + a_dt) * gd.coef2);
      }
    } else {
      {
        const Real a_dt = gd.ax[pidx] * gd.half_dt;
        const Real v_half = gd.vx[pidx] + a_dt;
        gd.px[pidx] += gd.pos_coef * v_half;
        gd.vx[pidx] = v_half + a_dt;
      }
      if (gd.rank > 1 && gd.py != nullptr && gd.vy != nullptr && gd.ay != nullptr) {
        const Real a_dt = gd.ay[pidx] * gd.half_dt;
        const Real v_half = gd.vy[pidx] + a_dt;
        gd.py[pidx] += gd.pos_coef * v_half;
        gd.vy[pidx] = v_half + a_dt;
      }
      if (gd.rank > 2 && gd.pz != nullptr && gd.vz != nullptr && gd.az != nullptr) {
        const Real a_dt = gd.az[pidx] * gd.half_dt;
        const Real v_half = gd.vz[pidx] + a_dt;
        gd.pz[pidx] += gd.pos_coef * v_half;
        gd.vz[pidx] = v_half + a_dt;
      }
    }
  }

  if (!enzo::target::unified_memory_compiled()) {
    enzo::device_pool::free_device_slab(d_pack, total_bytes);
  }
  return true;
}
