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
#include "star/IndividualStarParams.h"

namespace {

struct RTZeroFieldJob {
  Real *d_ptr = nullptr;
  std::int32_t size = 0;
};

// Launches a single batched device kernel across all dirty RT field slots queued in
// jobs, using 256-element tile offsets staged via StagingPack to zero each field
// slice in GPU memory without per-field kernel launch overhead.
void ZeroRTFieldJobsDevice(const std::vector<RTZeroFieldJob> &jobs) {
  if (jobs.empty())
    return;
  constexpr std::int32_t kTile = 256;
  const std::vector<std::int32_t> h_toffs = enzo::batch::build_tile_offsets(
      jobs.size(), [&](std::size_t i) { return jobs[i].size; }, kTile);
  if (h_toffs.back() <= 0)
    return;

  enzo::staging::StagingPack pack;
  auto s_jobs = pack.reserve(jobs);
  auto s_toffs = pack.reserve(h_toffs);
  pack.allocate();
  pack.copy_in(s_jobs, jobs);
  pack.copy_in(s_toffs, h_toffs);
  pack.upload();

  const auto *d_jobs = pack.device_ptr(s_jobs);
  const auto *d_toffs = pack.device_ptr(s_toffs);

  enzo::batch::for_each_tile_offsets_batch<kTile>(
      d_toffs, jobs.size(), h_toffs.back(),
      [d_jobs](std::int32_t job_idx, std::int32_t c) noexcept {
        const RTZeroFieldJob job = d_jobs[job_idx];
        if (c < job.size) {
          job.d_ptr[c] = Real(0.0);
        }
      });
}

}  // namespace

// Purpose:
//   Clears radiative-transfer (RT) photoionization, photoheating, radiation-pressure,
//   ray-segment, FUV/photoelectric heating, and Lyman-Werner H2I dissociation fields
//   across a batch of grids prior to each radiative-transfer step.
//
// Physics & Field Coupling:
//   Resets ray-traced rate fields whenever HasRadiation or RTFieldsDirty is set, and
//   resets kdissH2I unless skip_kdiss_h2i is true or a fused optically-thin AllStars
//   pass already caches clean kdissH2I state. Clears HasRadiation, MaximumkphIfront,
//   and IndexOfMaximumkph on every owned grid.
//
// Algorithm Steps:
//   Step 1: On CPU-only runs, dispatch per-grid InitializeRadiativeTransferFields via
//           OpenMP dynamic scheduling and aggregate failures atomically.
//   Step 2: On GPU-active runs, filter owned grids, evaluate ray/LW zeroing predicates,
//           reset RT tracking metadata, and defer grids without valid device baryon
//           slabs to host_grids.
//   Step 3: Acquire read-write device access to baryon slabs on GPU-valid grids and
//           enqueue dirty RT field slot pointers and cell counts into jobs.
//   Step 4: Execute ZeroRTFieldJobsDevice once for all device slots, then zero any
//           remaining host_grids in parallel via OpenMP.
//
// Residency & Invariants:
//   Processes only grids owned by MyProcessorNumber. Maintains host/device coherence
//   via RequireOnDevice(kBaryons, kReadWrite) before dispatching device zeroing.
int grid::InitializeRadiativeTransferFieldsBatch(grid *const *grids, int ngrids,
                                                 bool skip_kdiss_h2i) {
  if (ngrids <= 0)
    return SUCCESS;

  // Step 1: Dispatch CPU-only batches directly to per-grid initialization via OpenMP.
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

  // Step 2: Classify owned grids into device-resident jobs vs. host fallbacks.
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

    // Step 3: Stage read-write device slab access and enqueue dirty RT field slices.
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

    // Enqueue photoionization, heating, radiation pressure, ray, and FUV/PE slots.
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
      if (enzo::star::GlobalIndividualStarParams().fuv_heating != 0 &&
          enzo::star::GlobalIndividualStarParams().rt_optically_thin_fuv == 0) {
        add_slot(FindField(FUVRate, g->FieldType, g->NumberOfBaryonFields));
        add_slot(FindField(PeHeatingRate, g->FieldType, g->NumberOfBaryonFields));
      }
      g->RTFieldsDirty = FALSE;
    }

    // Enqueue H2I Lyman-Werner slot and clear fused AllStars cache state when dirty.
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

  // Step 4: Launch one batched device zeroing kernel, then zero host-only grids.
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

// Resets radiative-transfer photoionization, photoheating, radiation-pressure, FUV,
// and optionally Lyman-Werner H2I dissociation fields (unless skip_kdiss_h2i is true)
// before each RT step on the owning MPI rank. Delegates device-resident grids to
// InitializeRadiativeTransferFieldsBatch; on host grids zeroes BaryonField arrays
// immediately while setting ZeroBaryonFieldMask_ bits for lazy discrete-GPU zeroing.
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

  /* Always zero host buffer immediately so direct AccessBaryonField() callers observe zeros,
     while tagging slab-owned RT fields in ZeroBaryonFieldMask_ so discrete-GPU RequireOnDevice
     still skips PCIe H2D of zero fields and zeroes them via cuMemsetD8Async. */
  const bool tag_dev_zero =
      enzo::target::gpu_active() && !enzo::target::unified_memory_compiled() &&
      !DeviceState_.is_device_valid(enzo::target::FieldGroupIndex::kBaryons) && BaryonSlab_ != NULL;
  auto zero_rt_field = [&](int fidx) noexcept {
    if (fidx < 0 || BaryonField[fidx] == NULL) {
      return;
    }
    memset(BaryonField[fidx], 0, nbytes);
    if (tag_dev_zero && fidx < 64 && IsSlabOwnedBaryonPtr(BaryonField[fidx])) {
      const std::uint64_t bit = std::uint64_t(1) << fidx;
      ZeroBaryonFieldMask_ |= bit;
      ZeroBaryonFieldHostPendingMask_ &= ~bit;
    }
  };

  // Zero ray-traced ionization, heating, radiation-pressure, ray-segment, and FUV fields.
  if (need_ray_zero) {
    zero_rt_field(kphHINum);
    zero_rt_field(gammaNum);

    if (RadiativeTransferHydrogenOnly == FALSE) {
      zero_rt_field(kphHeINum);
      zero_rt_field(kphHeIINum);
    }

    if (MultiSpecies > 1 && !RadiativeTransferFLD) {
      if (kphHMNum >= 0)
        zero_rt_field(kphHMNum);
      if (kdissH2IINum >= 0)
        zero_rt_field(kdissH2IINum);
    }

    if (RadiationPressure) {
      int RPresNum1, RPresNum2, RPresNum3;
      IdentifyRadiationPressureFields(RPresNum1, RPresNum2, RPresNum3);
      zero_rt_field(RPresNum1);
      zero_rt_field(RPresNum2);
      zero_rt_field(RPresNum3);
    }

    if (RadiativeTransferOutputRaySegments) {
      int RaySegNum = FindField(RaySegments, FieldType, NumberOfBaryonFields);
      if (RaySegNum >= 0)
        zero_rt_field(RaySegNum);
    }

    if (enzo::star::GlobalIndividualStarParams().fuv_heating != 0 &&
        enzo::star::GlobalIndividualStarParams().rt_optically_thin_fuv == 0) {
      zero_rt_field(FindField(FUVRate, FieldType, NumberOfBaryonFields));
      zero_rt_field(FindField(PeHeatingRate, FieldType, NumberOfBaryonFields));
    }

    RTFieldsDirty = FALSE;
  }

  // Zero H2I Lyman-Werner rate and clear fused AllStars cache state when dirty.
  if (need_lw_zero) {
    zero_rt_field(kdissH2INum);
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
