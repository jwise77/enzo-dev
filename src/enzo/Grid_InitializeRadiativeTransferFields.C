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
#include "EnzoBatchExec.h"
#include "EnzoDeviceStaging.h"
#include "EnzoTarget.h"
#include "typedefs.h"
#include "global_data.h"
#include "ExternalBoundary.h"
#include "Fluxes.h"
#include "GridList.h"
#include "Grid.h"

namespace {

struct RTZeroFieldJob {
  Real *d_ptr = nullptr;
  std::int32_t size = 0;
};

void ZeroRTFieldJobsDevice(const std::vector<RTZeroFieldJob> &jobs) {
  if (jobs.empty())
    return;
  constexpr std::int32_t kTile = 256;
  const std::vector<enzo::batch::BatchTile> h_tiles = enzo::batch::build_batch_tiles(
      jobs.size(), [&](std::size_t i) { return jobs[i].size; }, kTile);
  if (h_tiles.empty())
    return;

  enzo::staging::StagingPack pack;
  auto s_jobs = pack.reserve(jobs);
  auto s_tiles = pack.reserve(h_tiles);
  pack.allocate();
  pack.copy_in(s_jobs, jobs);
  pack.copy_in(s_tiles, h_tiles);
  pack.upload();

  const auto *d_jobs = pack.device_ptr(s_jobs);
  const auto *d_tiles = pack.device_ptr(s_tiles);

  enzo::batch::for_each_tiled_batch<kTile>(d_tiles, h_tiles.size(),
                                           [d_jobs](std::int32_t job_idx, std::int32_t c) noexcept {
                                             const RTZeroFieldJob job = d_jobs[job_idx];
                                             if (c < job.size) {
                                               job.d_ptr[c] = Real(0.0);
                                             }
                                           });
}

}  // namespace

int grid::InitializeRadiativeTransferFieldsBatch(grid *const *grids, int ngrids,
                                                 bool skip_kdiss_h2i) {
  if (ngrids <= 0)
    return SUCCESS;

  if (!enzo::target::gpu_active()) {
    int status = SUCCESS;
#ifdef _OPENMP
#pragma omp parallel for if (ngrids > 1) schedule(dynamic, 1)
#endif
    for (int gi = 0; gi < ngrids; gi++) {
      if (grids[gi]->InitializeRadiativeTransferFields(skip_kdiss_h2i) == FAIL) {
#ifdef _OPENMP
#pragma omp atomic write
#endif
        status = FAIL;
      }
    }
    return status;
  }

  std::vector<RTZeroFieldJob> jobs;
  std::vector<grid *> host_grids;
  jobs.reserve(static_cast<std::size_t>(ngrids) * 8);
  host_grids.reserve(static_cast<std::size_t>(ngrids));

  const bool fused_lw_allstars = (RadiativeTransferOpticallyThinH2 == TRUE && ProblemType != 50 &&
                                  EnabledActiveParticlesCount == 0);

  for (int gi = 0; gi < ngrids; gi++) {
    grid *g = grids[gi];
    if (g == nullptr || MyProcessorNumber != g->ProcessorNumber)
      continue;

    const bool need_ray_zero = (g->HasRadiation == TRUE || g->RTFieldsDirty == TRUE);
    const bool need_lw_zero = (!skip_kdiss_h2i && MultiSpecies > 1 && !RadiativeTransferFLD &&
                               (!fused_lw_allstars || g->kdissH2IDirty == TRUE));

    if (!need_ray_zero && !need_lw_zero) {
      g->HasRadiation = FALSE;
      g->MaximumkphIfront = 0;
      g->IndexOfMaximumkph = INT_UNDEFINED;
      continue;
    }

    if (!g->GetDeviceState().is_device_valid(enzo::target::FieldGroupIndex::kBaryons)) {
      host_grids.push_back(g);
      continue;
    }

    g->RequireOnDevice(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
    Real *const d_slab = g->GetDeviceBaryonSlab();
    const std::int64_t fstride = static_cast<std::int64_t>(g->GetBaryonFieldStride());

    int kphHINum = 0, gammaNum = 0, kphHeINum = 0, kphHeIINum = 0, kdissH2INum = 0, kphHMNum = 0,
        kdissH2IINum = 0;
    g->IdentifyRadiativeTransferFields(kphHINum, gammaNum, kphHeINum, kphHeIINum, kdissH2INum,
                                       kphHMNum, kdissH2IINum);

    std::int32_t sz = 1;
    for (int dim = 0; dim < g->GridRank; dim++)
      sz *= static_cast<std::int32_t>(g->GridDimension[dim]);

    auto add_slot = [&](int fnum) {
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
        int RPresNum1 = 0, RPresNum2 = 0, RPresNum3 = 0;
        g->IdentifyRadiationPressureFields(RPresNum1, RPresNum2, RPresNum3);
        add_slot(RPresNum1);
        add_slot(RPresNum2);
        add_slot(RPresNum3);
      }
      if (RadiativeTransferOutputRaySegments) {
        const int RaySegNum = FindField(RaySegments, g->FieldType, g->NumberOfBaryonFields);
        add_slot(RaySegNum);
      }
      g->RTFieldsDirty = FALSE;
    }

    if (need_lw_zero) {
      add_slot(kdissH2INum);
      if (fused_lw_allstars) {
        g->kdissH2IDirty = FALSE;
        g->kdissH2IActiveNonZero = FALSE;
        g->kdissH2ICacheGen = 0;
      }
    }

    g->HasRadiation = FALSE;
    g->MaximumkphIfront = 0;
    g->IndexOfMaximumkph = INT_UNDEFINED;
  }

  ZeroRTFieldJobsDevice(jobs);

  const int n_host = static_cast<int>(host_grids.size());
  if (n_host > 0) {
    int status = SUCCESS;
#ifdef _OPENMP
#pragma omp parallel for if (n_host > 1) schedule(dynamic, 1)
#endif
    for (int hi = 0; hi < n_host; hi++) {
      if (host_grids[hi]->InitializeRadiativeTransferFields(skip_kdiss_h2i) == FAIL) {
#ifdef _OPENMP
#pragma omp atomic write
#endif
        status = FAIL;
      }
    }
    return status;
  }
  return SUCCESS;
}

int grid::InitializeRadiativeTransferFields(bool skip_kdiss_h2i) {
  if (MyProcessorNumber != ProcessorNumber)
    return SUCCESS;

  if (enzo::target::gpu_active() &&
      DeviceState_.is_device_valid(enzo::target::FieldGroupIndex::kBaryons)) {
    grid *self = this;
    return grid::InitializeRadiativeTransferFieldsBatch(&self, 1, skip_kdiss_h2i);
  }

  const bool need_ray_zero = (HasRadiation == TRUE || RTFieldsDirty == TRUE);
  const bool fused_lw_allstars = (RadiativeTransferOpticallyThinH2 == TRUE && ProblemType != 50 &&
                                  EnabledActiveParticlesCount == 0);
  const bool need_lw_zero = (!skip_kdiss_h2i && MultiSpecies > 1 && !RadiativeTransferFLD &&
                             (!fused_lw_allstars || kdissH2IDirty == TRUE));

  if (!need_ray_zero && !need_lw_zero) {
    HasRadiation = FALSE;
    MaximumkphIfront = 0;
    IndexOfMaximumkph = INT_UNDEFINED;
    return SUCCESS;
  }

  int kphHINum, gammaNum, kphHeINum, kphHeIINum, kdissH2INum, kdissH2IINum, kphHMNum;
  IdentifyRadiativeTransferFields(kphHINum, gammaNum, kphHeINum, kphHeIINum, kdissH2INum, kphHMNum,
                                  kdissH2IINum);

  std::size_t size = 1;
  for (int dim = 0; dim < GridRank; dim++)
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
      if (kphHMNum >= 0)
        memset(BaryonField[kphHMNum], 0, nbytes);
      if (kdissH2IINum >= 0)
        memset(BaryonField[kdissH2IINum], 0, nbytes);
    }

    if (RadiationPressure) {
      int RPresNum1, RPresNum2, RPresNum3;
      IdentifyRadiationPressureFields(RPresNum1, RPresNum2, RPresNum3);
      memset(BaryonField[RPresNum1], 0, nbytes);
      memset(BaryonField[RPresNum2], 0, nbytes);
      memset(BaryonField[RPresNum3], 0, nbytes);
    }

    if (RadiativeTransferOutputRaySegments) {
      int RaySegNum = FindField(RaySegments, FieldType, NumberOfBaryonFields);
      if (RaySegNum >= 0)
        memset(BaryonField[RaySegNum], 0, nbytes);
    }

    RTFieldsDirty = FALSE;
  }

  if (need_lw_zero) {
    memset(BaryonField[kdissH2INum], 0, nbytes);
    if (fused_lw_allstars) {
      kdissH2IDirty = FALSE;
      kdissH2IActiveNonZero = FALSE;
      kdissH2ICacheGen = 0;
    }
  }

  HasRadiation = FALSE;
  MaximumkphIfront = 0;
  IndexOfMaximumkph = INT_UNDEFINED;

  return SUCCESS;
}
