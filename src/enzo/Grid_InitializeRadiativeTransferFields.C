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

ENZO_BEGIN_DECLARE_TARGET

struct RTZeroFieldJob {
  Real *d_ptr = nullptr;
  std::int32_t size = 0;
};

struct RTZeroGridJob {
  Real *d_slab = nullptr;
  std::int64_t fstride = 0;
  std::uint64_t field_mask = 0;
  std::int32_t size = 0;
};

inline int ctz64_dev(std::uint64_t x) noexcept {
#if defined(__GNUC__) || defined(__clang__)
  return __builtin_ctzll(x);
#else
  int c = 0;
  while ((x & 1ull) == 0ull) {
    x >>= 1;
    ++c;
  }
  return c;
#endif
}

struct alignas(16) RTZeroVec16 {
  std::uint64_t lo = 0ull;
  std::uint64_t hi = 0ull;
};

ENZO_END_DECLARE_TARGET

// Launches a single coalesced batched GPU kernel that zeroes all bitmask-selected RT fields
// per grid in one pass (reducing job descriptors & tile-offset binary searches by ~9x).
// Uses 128-bit vector stores (4x fewer tiles/threads) when all slabs and field strides are
// 16-byte aligned with sufficient stride padding (100% of pooled GPU baryon slabs).
void ZeroRTGridJobsDevice(const std::vector<RTZeroGridJob> &jobs) {
  if (jobs.empty())
    return;
  constexpr std::int32_t kTile = 256;
  constexpr std::int32_t kElemsPerVec = static_cast<std::int32_t>(16u / sizeof(Real));
  bool all_vec16 = (sizeof(Real) <= 8u);
  if (all_vec16) {
    for (const RTZeroGridJob &j : jobs) {
      const std::uintptr_t addr = reinterpret_cast<std::uintptr_t>(j.d_slab);
      const std::int64_t stride_bytes = j.fstride * static_cast<std::int64_t>(sizeof(Real));
      const std::int64_t padded_elems = (static_cast<std::int64_t>(j.size) + kElemsPerVec - 1) &
                                        ~(static_cast<std::int64_t>(kElemsPerVec) - 1);
      if ((addr & 15u) != 0u || (stride_bytes & 15) != 0 || padded_elems > j.fstride) {
        all_vec16 = false;
        break;
      }
    }
  }

  if (all_vec16) {
    const std::vector<std::int32_t> h_toffs = enzo::batch::build_tile_offsets(
        jobs.size(),
        [&](std::size_t i) { return (jobs[i].size + kElemsPerVec - 1) / kElemsPerVec; }, kTile);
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
        [d_jobs](std::int32_t job_idx, std::int32_t v) noexcept {
          const RTZeroGridJob job = d_jobs[job_idx];
          const std::int32_t nvec = (job.size + kElemsPerVec - 1) / kElemsPerVec;
          if (v < nvec) {
            const std::int64_t vstride = job.fstride / kElemsPerVec;
            auto *const vslab = reinterpret_cast<RTZeroVec16 *>(job.d_slab);
            const RTZeroVec16 z{};
            std::uint64_t m = job.field_mask;
            while (m != 0ull) {
              const int f = ctz64_dev(m);
              m &= (m - 1ull);
              vslab[static_cast<std::int64_t>(f) * vstride + v] = z;
            }
          }
        });
    return;
  }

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
        const RTZeroGridJob job = d_jobs[job_idx];
        if (c < job.size) {
          std::uint64_t m = job.field_mask;
          while (m != 0ull) {
            const int f = ctz64_dev(m);
            m &= (m - 1ull);
            job.d_slab[static_cast<std::int64_t>(f) * job.fstride + c] = Real(0.0);
          }
        }
      });
}

// Fallback single-field zeroer for rare baryon field indices >= 64.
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
//   Step 2: On GPU-active runs, classify owned grids in parallel across OpenMP threads,
//           reset RT tracking metadata, acquire read-write device access on GPU-valid
//           grids, and build per-grid bitmask zeroing jobs (deferring host grids).
//   Step 3: Compact per-grid bitmask jobs and launch ZeroRTGridJobsDevice once for all
//           device slots, then zero any remaining host_grids in parallel via OpenMP.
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

  // Step 2: Classify owned grids in parallel into bitmasked GPU jobs vs. host fallbacks.
  const bool fused_lw_allstars = (RadiativeTransferOpticallyThinH2 == TRUE && ProblemType != 50 &&
                                  EnabledActiveParticlesCount == 0);
  const bool want_fuv_zero = (enzo::star::GlobalIndividualStarParams().fuv_heating != 0 &&
                              enzo::star::GlobalIndividualStarParams().rt_optically_thin_fuv == 0);

  struct RTInitPrepSlot {
    std::uint8_t kind = 0;  // 0=skip, 1=gpu, 2=host
    RTZeroGridJob job{};
    int extra_fnums[12] = {};
    int extra_cnt = 0;
  };
  thread_local std::vector<RTInitPrepSlot> prep;
  prep.resize(static_cast<std::size_t>(ngrids));

  // Memoize RT field-index bitmasks on the first owned grid's FieldType layout to eliminate
  // ~11 linear FieldType scans per dirty grid (~37k grids x 179 RT steps).
  int ref_nbf = 0;
  int ref_ft[MAX_NUMBER_OF_BARYON_FIELDS] = {};
  std::uint64_t ref_ray_mask = 0ull;
  std::uint64_t ref_lw_mask = 0ull;
  int ref_ray_extra[12] = {};
  int ref_ray_extra_cnt = 0;
  int ref_lw_extra = -1;
  for (int gi = 0; gi < ngrids; ++gi) {
    grid *g0 = grids[gi];
    if (g0 != nullptr && MyProcessorNumber == g0->ProcessorNumber && g0->NumberOfBaryonFields > 0 &&
        g0->NumberOfBaryonFields <= MAX_NUMBER_OF_BARYON_FIELDS) {
      ref_nbf = g0->NumberOfBaryonFields;
      std::memcpy(ref_ft, g0->FieldType, static_cast<std::size_t>(ref_nbf) * sizeof(int));
      int kphHINum = 0, gammaNum = 0, kphHeINum = 0, kphHeIINum = 0, kdissH2INum = 0, kphHMNum = 0,
          kdissH2IINum = 0;
      g0->IdentifyRadiativeTransferFields(kphHINum, gammaNum, kphHeINum, kphHeIINum, kdissH2INum,
                                          kphHMNum, kdissH2IINum);
      auto add_ref_ray = [&](int fnum) {
        if (fnum >= 0) {
          if (fnum < 64) {
            ref_ray_mask |= (1ull << fnum);
          } else if (ref_ray_extra_cnt < 12) {
            ref_ray_extra[ref_ray_extra_cnt++] = fnum;
          }
        }
      };
      add_ref_ray(kphHINum);
      add_ref_ray(gammaNum);
      if (RadiativeTransferHydrogenOnly == FALSE) {
        add_ref_ray(kphHeINum);
        add_ref_ray(kphHeIINum);
      }
      if (MultiSpecies > 1 && !RadiativeTransferFLD) {
        add_ref_ray(kphHMNum);
        add_ref_ray(kdissH2IINum);
      }
      if (RadiationPressure) {
        int RPresNum1 = 0, RPresNum2 = 0, RPresNum3 = 0;
        g0->IdentifyRadiationPressureFields(RPresNum1, RPresNum2, RPresNum3);
        add_ref_ray(RPresNum1);
        add_ref_ray(RPresNum2);
        add_ref_ray(RPresNum3);
      }
      if (RadiativeTransferOutputRaySegments) {
        add_ref_ray(FindField(RaySegments, g0->FieldType, g0->NumberOfBaryonFields));
      }
      if (want_fuv_zero) {
        add_ref_ray(FindField(FUVRate, g0->FieldType, g0->NumberOfBaryonFields));
        add_ref_ray(FindField(PeHeatingRate, g0->FieldType, g0->NumberOfBaryonFields));
      }
      if (kdissH2INum >= 0) {
        if (kdissH2INum < 64) {
          ref_lw_mask = (1ull << kdissH2INum);
        } else {
          ref_lw_extra = kdissH2INum;
        }
      }
      break;
    }
  }

  RTInitPrepSlot *const prep_ptr = prep.data();
#ifdef _OPENMP
#pragma omp parallel for if (ngrids >= 64) schedule(static)
#endif
  for (int gi = 0; gi < ngrids; gi++) {
    RTInitPrepSlot &sl = prep_ptr[static_cast<std::size_t>(gi)];
    sl.kind = 0;
    sl.extra_cnt = 0;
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
      sl.kind = 2;
      continue;
    }

    g->RequireOnDevice(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
    Real *const d_slab = g->GetDeviceBaryonSlab();
    const std::int64_t fstride = static_cast<std::int64_t>(g->GetBaryonFieldStride());

    std::int32_t sz = 1;
    for (int dim = 0; dim < g->GridRank; dim++)
      sz *= static_cast<std::int32_t>(g->GridDimension[dim]);

    std::uint64_t mask = 0ull;
    const bool layout_match =
        (ref_nbf > 0 && g->NumberOfBaryonFields == ref_nbf &&
         std::memcmp(g->FieldType, ref_ft, static_cast<std::size_t>(ref_nbf) * sizeof(int)) == 0);
    if (layout_match && d_slab != nullptr) {
      if (need_ray_zero) {
        mask |= ref_ray_mask;
        for (int ei = 0; ei < ref_ray_extra_cnt; ++ei) {
          sl.extra_fnums[sl.extra_cnt++] = ref_ray_extra[ei];
        }
        g->RTFieldsDirty = FALSE;
      }
      if (need_lw_zero) {
        mask |= ref_lw_mask;
        if (ref_lw_extra >= 0 && sl.extra_cnt < 12) {
          sl.extra_fnums[sl.extra_cnt++] = ref_lw_extra;
        }
        if (fused_lw_allstars) {
          g->kdissH2IDirty = FALSE;
          g->kdissH2IActiveNonZero = FALSE;
          g->kdissH2ICacheGen = 0;
        }
      }
    } else {
      int kphHINum = 0, gammaNum = 0, kphHeINum = 0, kphHeIINum = 0, kdissH2INum = 0, kphHMNum = 0,
          kdissH2IINum = 0;
      g->IdentifyRadiativeTransferFields(kphHINum, gammaNum, kphHeINum, kphHeIINum, kdissH2INum,
                                         kphHMNum, kdissH2IINum);

      auto add_slot = [&](int fnum) {
        if (fnum >= 0 && d_slab != nullptr) {
          if (fnum < 64) {
            mask |= (1ull << fnum);
          } else if (sl.extra_cnt < 12) {
            sl.extra_fnums[sl.extra_cnt++] = fnum;
          }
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
        if (want_fuv_zero) {
          add_slot(FindField(FUVRate, g->FieldType, g->NumberOfBaryonFields));
          add_slot(FindField(PeHeatingRate, g->FieldType, g->NumberOfBaryonFields));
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
    }

    g->HasRadiation = FALSE;
    g->MaximumkphIfront = 0;
    g->IndexOfMaximumkph = INT_UNDEFINED;

    if ((mask != 0ull || sl.extra_cnt > 0) && d_slab != nullptr && sz > 0) {
      sl.kind = 1;
      sl.job = RTZeroGridJob{d_slab, fstride, mask, sz};
    }
  }

  // Step 3: Compact jobs and launch one coalesced GPU kernel, then zero host-only grids.
  thread_local std::vector<RTZeroGridJob> grid_jobs;
  thread_local std::vector<RTZeroFieldJob> extra_jobs;
  thread_local std::vector<grid *> host_grids;
  grid_jobs.clear();
  extra_jobs.clear();
  host_grids.clear();
  grid_jobs.reserve(static_cast<std::size_t>(ngrids));
  for (int gi = 0; gi < ngrids; gi++) {
    const RTInitPrepSlot &sl = prep[static_cast<std::size_t>(gi)];
    if (sl.kind == 1) {
      if (sl.job.field_mask != 0ull) {
        grid_jobs.push_back(sl.job);
      }
      for (int ei = 0; ei < sl.extra_cnt; ++ei) {
        extra_jobs.push_back(
            {sl.job.d_slab + static_cast<std::int64_t>(sl.extra_fnums[ei]) * sl.job.fstride,
             sl.job.size});
      }
    } else if (sl.kind == 2) {
      host_grids.push_back(grids[gi]);
    }
  }

  ZeroRTGridJobsDevice(grid_jobs);
  if (!extra_jobs.empty()) {
    ZeroRTFieldJobsDevice(extra_jobs);
  }

  const int n_host = static_cast<int>(host_grids.size());
  if (n_host > 0) {
    grid *const *const host_grid_ptr = host_grids.data();
    int status = SUCCESS;
#ifdef _OPENMP
#pragma omp parallel for if (n_host > 1) schedule(dynamic, 1)
#endif
    for (int hi = 0; hi < n_host; hi++) {
      if (host_grid_ptr[hi]->InitializeRadiativeTransferFields(skip_kdiss_h2i) == FAIL) {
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
