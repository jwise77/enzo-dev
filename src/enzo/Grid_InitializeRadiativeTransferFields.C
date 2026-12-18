/***********************************************************************
/
/  GRID CLASS (INITIALIZE RADIATIVE TRANSFER FIELDS)
/
/  written by: Tom Abel
/  date:       June, 2003
/  modified1:
/
/ PURPOSE: we initialize photo and heating rates and the acceleration
/          field from radiation pressure.
/
/  RETURNS: FAIL or SUCCESS
/
************************************************************************/
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <cstdint>
#include <vector>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "EnzoDevicePool.h"
#include "EnzoTarget.h"
#include "typedefs.h"
#include "global_data.h"
#include "ExternalBoundary.h"
#include "Fluxes.h"
#include "GridList.h"
#include "Grid.h"

Eint FindField(Eint field, Eint farray[], Eint numfields);

namespace {

struct RTZeroFieldJob {
  Real *d_ptr = nullptr;
  std::int32_t size = 0;
};

struct RTZeroTile {
  std::int32_t job_idx = 0;
  std::int32_t cell_start = 0;
};

void ZeroRTFieldJobsDevice(const std::vector<RTZeroFieldJob> &jobs) {
  if (jobs.empty())
    return;
  constexpr std::int32_t kTile = 256;
  const std::size_t nj = jobs.size();
  std::vector<RTZeroTile> h_tiles;
  h_tiles.reserve(nj * 4);
  for (std::size_t i = 0; i < nj; i++) {
    const std::int32_t sz = jobs[i].size;
    for (std::int32_t cs = 0; cs < sz; cs += kTile) {
      h_tiles.push_back({static_cast<std::int32_t>(i), cs});
    }
  }
  if (h_tiles.empty())
    return;

  const std::size_t job_bytes = nj * sizeof(RTZeroFieldJob);
  const std::size_t tiles_off = (job_bytes + 127u) & ~std::size_t(127u);
  const std::size_t tiles_bytes = h_tiles.size() * sizeof(RTZeroTile);
  const std::size_t pack_bytes = tiles_off + tiles_bytes;

  enzo::device_pool::ScopedStagingBuffer stage(pack_bytes);
  std::memcpy(stage.host(), jobs.data(), job_bytes);
  std::memcpy(stage.host() + tiles_off, h_tiles.data(), tiles_bytes);
  stage.upload(pack_bytes, 0, enzo::target::FieldGroupIndex::kCount);

  const auto *d_jobs = reinterpret_cast<const RTZeroFieldJob *>(stage.device());
  const auto *d_tiles = reinterpret_cast<const RTZeroTile *>(stage.device() + tiles_off);
  const std::uint32_t total_threads =
      static_cast<std::uint32_t>(h_tiles.size()) * static_cast<std::uint32_t>(kTile);

#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
#pragma omp target teams distribute parallel for thread_limit(256) is_device_ptr(d_jobs, d_tiles)
#elif defined(_OPENMP)
#pragma omp parallel for schedule(static)
#endif
  for (std::uint32_t wi = 0; wi < total_threads; wi++) {
    const std::uint32_t bid = wi >> 8;
    const std::int32_t tid = static_cast<std::int32_t>(wi & 255u);
    const RTZeroTile tile = d_tiles[bid];
    const RTZeroFieldJob job = d_jobs[tile.job_idx];
    const std::int32_t c = tile.cell_start + tid;
    if (c < job.size) {
      job.d_ptr[c] = Real(0.0);
    }
  }
}

}  // namespace

Eint grid::InitializeRadiativeTransferFieldsBatch(grid *const *grids, Eint ngrids) {
  if (ngrids <= 0)
    return SUCCESS;

  if (!enzo::target::gpu_active()) {
    Eint status = SUCCESS;
#ifdef _OPENMP
#pragma omp parallel for if (ngrids > 1) schedule(dynamic, 1)
#endif
    for (Eint gi = 0; gi < ngrids; gi++) {
      if (grids[gi]->InitializeRadiativeTransferFields() == FAIL) {
#ifdef _OPENMP
#pragma omp atomic write
#endif
        status = FAIL;
      }
    }
    return status;
  }

  std::vector<RTZeroFieldJob> jobs;
  jobs.reserve(static_cast<std::size_t>(ngrids) * 8);

  const bool fused_lw_allstars = (RadiativeTransferOpticallyThinH2 == TRUE && ProblemType != 50 &&
                                  EnabledActiveParticlesCount == 0);

  for (Eint gi = 0; gi < ngrids; gi++) {
    grid *g = grids[gi];
    if (g == nullptr || MyProcessorNumber != g->ProcessorNumber)
      continue;

    const bool need_ray_zero = (g->HasRadiation == TRUE || g->RTFieldsDirty == TRUE);
    const bool need_lw_zero = (MultiSpecies > 1 && !RadiativeTransferFLD &&
                               (!fused_lw_allstars || g->kdissH2IDirty == TRUE));

    if (!need_ray_zero && !need_lw_zero) {
      g->HasRadiation = FALSE;
      g->MaximumkphIfront = 0;
      g->IndexOfMaximumkph = INT_UNDEFINED;
      continue;
    }

    g->RequireOnDevice(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
    Real *const d_slab = g->GetDeviceBaryonSlab();
    const std::int64_t fstride = static_cast<std::int64_t>(g->GetBaryonFieldStride());

    Eint kphHINum = 0, gammaNum = 0, kphHeINum = 0, kphHeIINum = 0, kdissH2INum = 0, kphHMNum = 0,
         kdissH2IINum = 0;
    g->IdentifyRadiativeTransferFields(kphHINum, gammaNum, kphHeINum, kphHeIINum, kdissH2INum,
                                       kphHMNum, kdissH2IINum);

    std::int32_t sz = 1;
    for (Eint dim = 0; dim < g->GridRank; dim++)
      sz *= static_cast<std::int32_t>(g->GridDimension[dim]);

    auto add_slot = [&](Eint fnum) {
      if (fnum >= 0 && d_slab != nullptr) {
        jobs.push_back({d_slab + static_cast<std::int64_t>(fnum) * fstride, sz});
      }
    };

    if (need_ray_zero) {
      add_slot(kphHINum);
      add_slot(gammaNum);
      if (RadiativeTransferHydrogenOnly == FALSE) {
        add_slot(kphHeINum);
        add_slot(kphHeIINum);
      }
      if (MultiSpecies > 1 && !RadiativeTransferFLD) {
        add_slot(kphHMNum);
        add_slot(kdissH2IINum);
      }
      if (RadiationPressure) {
        Eint RPresNum1 = 0, RPresNum2 = 0, RPresNum3 = 0;
        g->IdentifyRadiationPressureFields(RPresNum1, RPresNum2, RPresNum3);
        add_slot(RPresNum1);
        add_slot(RPresNum2);
        add_slot(RPresNum3);
      }
      if (RadiativeTransferLoadBalance) {
        const Eint RaySegNum = FindField(RaySegments, g->FieldType, g->NumberOfBaryonFields);
        add_slot(RaySegNum);
      }
      g->RTFieldsDirty = FALSE;
    }

    if (need_lw_zero) {
      add_slot(kdissH2INum);
      if (fused_lw_allstars) {
        g->kdissH2IDirty = FALSE;
        g->kdissH2IActiveNonZero = FALSE;
      }
    }

    g->HasRadiation = FALSE;
    g->MaximumkphIfront = 0;
    g->IndexOfMaximumkph = INT_UNDEFINED;
  }

  ZeroRTFieldJobsDevice(jobs);
  return SUCCESS;
}

Eint grid::InitializeRadiativeTransferFields() {
  if (MyProcessorNumber != ProcessorNumber)
    return SUCCESS;

  if (enzo::target::gpu_active() &&
      DeviceState_.is_device_valid(enzo::target::FieldGroupIndex::kBaryons)) {
    grid *self = this;
    return grid::InitializeRadiativeTransferFieldsBatch(&self, 1);
  }

  const bool need_ray_zero = (HasRadiation == TRUE || RTFieldsDirty == TRUE);
  const bool fused_lw_allstars = (RadiativeTransferOpticallyThinH2 == TRUE && ProblemType != 50 &&
                                  EnabledActiveParticlesCount == 0);
  const bool need_lw_zero =
      (MultiSpecies > 1 && !RadiativeTransferFLD && (!fused_lw_allstars || kdissH2IDirty == TRUE));

  if (!need_ray_zero && !need_lw_zero) {
    HasRadiation = FALSE;
    MaximumkphIfront = 0;
    IndexOfMaximumkph = INT_UNDEFINED;
    return SUCCESS;
  }

  Eint kphHINum, gammaNum, kphHeINum, kphHeIINum, kdissH2INum, kdissH2IINum, kphHMNum;
  IdentifyRadiativeTransferFields(kphHINum, gammaNum, kphHeINum, kphHeIINum, kdissH2INum, kphHMNum,
                                  kdissH2IINum);

  std::size_t size = 1;
  for (Eint dim = 0; dim < GridRank; dim++)
    size *= static_cast<std::size_t>(GridDimension[dim]);
  const std::size_t nbytes = size * sizeof(Real);

  if (need_ray_zero) {
    memset(BaryonField[kphHINum], 0, nbytes);
    memset(BaryonField[gammaNum], 0, nbytes);

    if (RadiativeTransferHydrogenOnly == FALSE) {
      memset(BaryonField[kphHeINum], 0, nbytes);
      memset(BaryonField[kphHeIINum], 0, nbytes);
    }

    if (MultiSpecies > 1 && !RadiativeTransferFLD) {
      memset(BaryonField[kphHMNum], 0, nbytes);
      memset(BaryonField[kdissH2IINum], 0, nbytes);
    }

    if (RadiationPressure) {
      Eint RPresNum1, RPresNum2, RPresNum3;
      IdentifyRadiationPressureFields(RPresNum1, RPresNum2, RPresNum3);
      memset(BaryonField[RPresNum1], 0, nbytes);
      memset(BaryonField[RPresNum2], 0, nbytes);
      memset(BaryonField[RPresNum3], 0, nbytes);
    }

    if (RadiativeTransferLoadBalance) {
      Eint RaySegNum = FindField(RaySegments, FieldType, NumberOfBaryonFields);
      memset(BaryonField[RaySegNum], 0, nbytes);
    }

    RTFieldsDirty = FALSE;
  }

  if (need_lw_zero) {
    memset(BaryonField[kdissH2INum], 0, nbytes);
    if (fused_lw_allstars) {
      kdissH2IDirty = FALSE;
      kdissH2IActiveNonZero = FALSE;
    }
  }

  HasRadiation = FALSE;
  MaximumkphIfront = 0;
  IndexOfMaximumkph = INT_UNDEFINED;

  return SUCCESS;
}
