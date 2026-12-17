#define DEBUG 0
#define MYPROC MyProcessorNumber == ProcessorNumber

/***********************************************************************
/
/  GRID CLASS (FINALIZE THE PHOTO-RATES BY DIVIDING BY NUMBER OF PARTICLES)
/
/  written by: John Wise
/  date:       June, 2009
/  modified1:
/
/  PURPOSE: 
/
************************************************************************/

#include <stdlib.h>
#include <stdio.h>
#include <math.h>
#include <cstdint>
#include <vector>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "EnzoDevicePool.h"
#include "EnzoTarget.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "fortran.def"
#include "Grid.h"
#include "phys_constants.h"

Eint GetUnits(Real *DensityUnits, Real *LengthUnits, Real *TemperatureUnits, Real *TimeUnits,
              Real *VelocityUnits, FLOAT Time);

#ifdef TRANSFER
namespace {

ENZO_BEGIN_DECLARE_TARGET
inline Real safe_rt_div(Real num, double denom) noexcept {
  if (num == Real(0) || denom <= 0.0)
    return Real(0);
  constexpr double kMaxVal = (sizeof(Real) == 4) ? 1.0e35 : 1.0e300;
  double q = static_cast<double>(num) / denom;
  if (q > kMaxVal)
    q = kMaxVal;
  else if (q < -kMaxVal)
    q = -kMaxVal;
  return static_cast<Real>(q);
}
ENZO_END_DECLARE_TARGET

struct RTFinalizeGridDesc {
  Real *d_slab = nullptr;
  std::int64_t field_stride = 0;
  std::int32_t dim0 = 0, dim1 = 0;
  std::int32_t gs0 = 0, gs1 = 0, gs2 = 0;
  std::int32_t nx = 0, ny = 0, nz = 0;
  Real factor = Real(1);
  std::int16_t f_hi = -1, f_hei = -1, f_heii = -1, f_h2i = -1, f_hm = -1, f_h2ii = -1;
  std::int16_t f_kphHI = -1, f_gamma = -1, f_kphHeI = -1, f_kphHeII = -1;
  std::int16_t f_kdissH2I = -1, f_kphHM = -1, f_kdissH2II = -1;
  std::int32_t max_kph_idx = -1;
  std::uint8_t do_he = 0;
  std::uint8_t do_ms2 = 0;
  std::uint8_t do_kdiss = 0;
};

}  // namespace
#endif

Eint grid::FinalizeRadiationFieldsBatch(grid *const *grids, Eint ngrids) {
  if (ngrids <= 0)
    return SUCCESS;

#ifdef TRANSFER
  if (!enzo::target::gpu_active()) {
#ifdef _OPENMP
#pragma omp parallel for if (ngrids > 1) schedule(dynamic, 1)
#endif
    for (Eint gi = 0; gi < ngrids; gi++) {
      if (grids[gi] != nullptr && grids[gi]->RadiationPresent() == TRUE) {
        grids[gi]->FinalizeRadiationFields();
      }
    }
    return SUCCESS;
  }

  Real LengthUnits, TimeUnits, TemperatureUnits, VelocityUnits, DensityUnits;
  if (GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits,
               PhotonTime) == FAIL) {
    ENZO_FAIL("Error in GetUnits.\n");
  }
  const Real DensityConversion = DensityUnits / mh;

  std::vector<RTFinalizeGridDesc> descs;
  std::vector<grid *> active_grids;
  std::vector<std::int64_t> prefix;
  descs.reserve(static_cast<std::size_t>(ngrids));
  active_grids.reserve(static_cast<std::size_t>(ngrids));
  prefix.reserve(static_cast<std::size_t>(ngrids) + 1);
  prefix.push_back(0);

  for (Eint gi = 0; gi < ngrids; gi++) {
    grid *g = grids[gi];
    if (g == nullptr || MyProcessorNumber != g->ProcessorNumber || g->RadiationPresent() != TRUE)
      continue;

    g->RequireOnDevice(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);

    Eint DeNum = 0, HINum = 0, HIINum = 0, HeINum = 0, HeIINum = 0, HeIIINum = 0, HMNum = 0,
         H2INum = 0, H2IINum = 0, DINum = 0, DIINum = 0, HDINum = 0;
    if (g->IdentifySpeciesFields(DeNum, HINum, HIINum, HeINum, HeIINum, HeIIINum, HMNum, H2INum,
                                 H2IINum, DINum, DIINum, HDINum) == FAIL) {
      ENZO_FAIL("Error in grid->IdentifySpeciesFields.\n");
    }
    Eint kphHINum = 0, gammaNum = 0, kphHeINum = 0, kphHeIINum = 0, kdissH2INum = 0, kphHMNum = 0,
         kdissH2IINum = 0;
    g->IdentifyRadiativeTransferFields(kphHINum, gammaNum, kphHeINum, kphHeIINum, kdissH2INum,
                                       kphHMNum, kdissH2IINum);

    Real CellVolume = Real(1.0);
    for (Eint dim = 0; dim < g->GridRank; dim++)
      CellVolume *= g->CellWidth[dim][0];

    RTFinalizeGridDesc d;
    d.d_slab = g->GetDeviceBaryonSlab();
    d.field_stride = static_cast<std::int64_t>(g->GetBaryonFieldStride());
    d.dim0 = static_cast<std::int32_t>(g->GridDimension[0]);
    d.dim1 = static_cast<std::int32_t>(g->GridDimension[1]);
    d.gs0 = static_cast<std::int32_t>(g->GridStartIndex[0]);
    d.gs1 = static_cast<std::int32_t>(g->GridStartIndex[1]);
    d.gs2 = static_cast<std::int32_t>(g->GridStartIndex[2]);
    d.nx = static_cast<std::int32_t>(g->GridEndIndex[0] - g->GridStartIndex[0] + 1);
    d.ny = static_cast<std::int32_t>(g->GridEndIndex[1] - g->GridStartIndex[1] + 1);
    d.nz = static_cast<std::int32_t>(g->GridEndIndex[2] - g->GridStartIndex[2] + 1);
    d.factor = DensityConversion * CellVolume;
    d.f_hi = static_cast<std::int16_t>(HINum);
    d.f_hei = static_cast<std::int16_t>(HeINum);
    d.f_heii = static_cast<std::int16_t>(HeIINum);
    d.f_h2i = static_cast<std::int16_t>(H2INum);
    d.f_hm = static_cast<std::int16_t>(HMNum);
    d.f_h2ii = static_cast<std::int16_t>(H2IINum);
    d.f_kphHI = static_cast<std::int16_t>(kphHINum);
    d.f_gamma = static_cast<std::int16_t>(gammaNum);
    d.f_kphHeI = static_cast<std::int16_t>(kphHeINum);
    d.f_kphHeII = static_cast<std::int16_t>(kphHeIINum);
    d.f_kdissH2I = static_cast<std::int16_t>(kdissH2INum);
    d.f_kphHM = static_cast<std::int16_t>(kphHMNum);
    d.f_kdissH2II = static_cast<std::int16_t>(kdissH2IINum);
    d.max_kph_idx =
        (g->IndexOfMaximumkph >= 0) ? static_cast<std::int32_t>(g->IndexOfMaximumkph) : -1;
    d.do_he = (RadiativeTransferHydrogenOnly == FALSE) ? 1 : 0;
    d.do_ms2 = (MultiSpecies > 1 && !RadiativeTransferFLD) ? 1 : 0;
    d.do_kdiss = (d.do_ms2 && !RadiativeTransferUseH2Shielding) ? 1 : 0;

    descs.push_back(d);
    active_grids.push_back(g);
    const std::int64_t nact =
        static_cast<std::int64_t>(d.nx) * static_cast<std::int64_t>(d.ny) * d.nz;
    prefix.push_back(prefix.back() + nact);
  }

  const std::size_t ng = descs.size();
  const std::int64_t total_cells = prefix.back();
  if (ng == 0 || total_cells <= 0)
    return SUCCESS;

  const std::size_t desc_bytes = ng * sizeof(RTFinalizeGridDesc);
  const std::size_t pfx_bytes = (ng + 1) * sizeof(std::int64_t);
  const std::size_t hi_bytes = ng * sizeof(Real);
  auto *d_descs =
      static_cast<RTFinalizeGridDesc *>(enzo::device_pool::alloc_device_slab(desc_bytes));
  auto *d_pfx = static_cast<std::int64_t *>(enzo::device_pool::alloc_device_slab(pfx_bytes));
  auto *d_hi_max = static_cast<Real *>(enzo::device_pool::alloc_device_slab(hi_bytes));
  enzo::device_pool::memcpy_h2d(d_descs, descs.data(), desc_bytes, 0,
                                enzo::target::FieldGroupIndex::kCount);
  enzo::device_pool::memcpy_h2d(d_pfx, prefix.data(), pfx_bytes, 0,
                                enzo::target::FieldGroupIndex::kCount);
  const std::int32_t ng_i32 = static_cast<std::int32_t>(ng);

#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
#pragma omp target teams distribute parallel for thread_limit(256) \
    is_device_ptr(d_descs, d_pfx, d_hi_max)
#elif defined(_OPENMP)
#pragma omp parallel for schedule(static)
#endif
  for (std::int64_t c = 0; c < total_cells; c++) {
    std::int32_t lo = 0, hi = ng_i32 - 1;
    while (lo < hi) {
      const std::int32_t mid = (lo + hi + 1) >> 1;
      if (d_pfx[mid] <= c)
        lo = mid;
      else
        hi = mid - 1;
    }
    const RTFinalizeGridDesc &d = d_descs[lo];
    const std::int64_t rem = c - d_pfx[lo];
    const std::int32_t nxy = d.nx * d.ny;
    const std::int32_t kk = static_cast<std::int32_t>(rem / nxy);
    const std::int32_t r2 = static_cast<std::int32_t>(rem - static_cast<std::int64_t>(kk) * nxy);
    const std::int32_t jj = r2 / d.nx;
    const std::int32_t ii = r2 - jj * d.nx;
    const std::int32_t index = ((kk + d.gs2) * d.dim1 + (jj + d.gs1)) * d.dim0 + (ii + d.gs0);

    Real *const slab = d.d_slab;
    const std::int64_t fs = d.field_stride;
    const double d_factor = static_cast<double>(d.factor);
    const Real hi_val = slab[static_cast<std::int64_t>(d.f_hi) * fs + index];
    const double denom_hi = d_factor * static_cast<double>(hi_val);
    slab[static_cast<std::int64_t>(d.f_kphHI) * fs + index] =
        safe_rt_div(slab[static_cast<std::int64_t>(d.f_kphHI) * fs + index], denom_hi);
    slab[static_cast<std::int64_t>(d.f_gamma) * fs + index] =
        safe_rt_div(slab[static_cast<std::int64_t>(d.f_gamma) * fs + index], denom_hi);

    if (d.do_he) {
      const Real hei_val = slab[static_cast<std::int64_t>(d.f_hei) * fs + index];
      const Real heii_val = slab[static_cast<std::int64_t>(d.f_heii) * fs + index];
      slab[static_cast<std::int64_t>(d.f_kphHeI) * fs + index] = safe_rt_div(
          slab[static_cast<std::int64_t>(d.f_kphHeI) * fs + index],
          0.25 * d_factor * static_cast<double>(hei_val));
      slab[static_cast<std::int64_t>(d.f_kphHeII) * fs + index] = safe_rt_div(
          slab[static_cast<std::int64_t>(d.f_kphHeII) * fs + index],
          0.25 * d_factor * static_cast<double>(heii_val));
    }
    if (d.do_ms2) {
      if (d.do_kdiss) {
        const Real h2i_val = slab[static_cast<std::int64_t>(d.f_h2i) * fs + index];
        slab[static_cast<std::int64_t>(d.f_kdissH2I) * fs + index] = safe_rt_div(
            slab[static_cast<std::int64_t>(d.f_kdissH2I) * fs + index],
            d_factor * static_cast<double>(h2i_val));
      }
      const Real hm_val = slab[static_cast<std::int64_t>(d.f_hm) * fs + index];
      const Real h2ii_val = slab[static_cast<std::int64_t>(d.f_h2ii) * fs + index];
      slab[static_cast<std::int64_t>(d.f_kphHM) * fs + index] = safe_rt_div(
          slab[static_cast<std::int64_t>(d.f_kphHM) * fs + index],
          d_factor * static_cast<double>(hm_val));
      slab[static_cast<std::int64_t>(d.f_kdissH2II) * fs + index] = safe_rt_div(
          slab[static_cast<std::int64_t>(d.f_kdissH2II) * fs + index],
          d_factor * static_cast<double>(h2ii_val));
    }
    if (index == d.max_kph_idx) {
      d_hi_max[lo] = hi_val;
    }
  }

  bool any_max = false;
  for (std::size_t i = 0; i < ng; i++) {
    if (descs[i].max_kph_idx >= 0) {
      any_max = true;
      break;
    }
  }
  if (any_max) {
    std::vector<Real> h_hi_max(ng, Real(1.0));
    enzo::device_pool::memcpy_d2h(h_hi_max.data(), d_hi_max, hi_bytes, 0,
                                  enzo::target::FieldGroupIndex::kCount);
    for (std::size_t i = 0; i < ng; i++) {
      if (descs[i].max_kph_idx >= 0) {
        active_grids[i]->MaximumkphIfront = safe_rt_div(
            active_grids[i]->MaximumkphIfront,
            static_cast<double>(descs[i].factor) * static_cast<double>(h_hi_max[i]));
      }
    }
  }

  enzo::device_pool::free_device_slab(d_hi_max, hi_bytes);
  enzo::device_pool::free_device_slab(d_pfx, pfx_bytes);
  enzo::device_pool::free_device_slab(d_descs, desc_bytes);
#endif
  return SUCCESS;
}

Eint grid::FinalizeRadiationFields(void) {
  if (MyProcessorNumber != ProcessorNumber)
    return SUCCESS;

#ifdef TRANSFER
  if (enzo::target::gpu_active()) {
    grid *self = this;
    return grid::FinalizeRadiationFieldsBatch(&self, 1);
  }

  Eint i, j, k, index, dim;
  Real CellVolume = 1;

  for (dim = 0; dim < GridRank; dim++)
    CellVolume *= CellWidth[dim][0];

  /* Find Multi-species fields. */

  Eint DeNum, HINum, HIINum, HeINum, HeIINum, HeIIINum, HMNum, H2INum, H2IINum, DINum, DIINum,
      HDINum;
  if (IdentifySpeciesFields(DeNum, HINum, HIINum, HeINum, HeIINum, HeIIINum, HMNum, H2INum, H2IINum,
                            DINum, DIINum, HDINum) == FAIL) {
    ENZO_FAIL("Error in grid->IdentifySpeciesFields.\n");
  }

  /* Find radiative transfer fields. */

  Eint kphHINum, gammaNum, kphHeINum, kphHeIINum, kdissH2INum, kphHMNum, kdissH2IINum;
  IdentifyRadiativeTransferFields(kphHINum, gammaNum, kphHeINum, kphHeIINum, kdissH2INum, kphHMNum,
                                  kdissH2IINum);

  /* Get units. */

  Real LengthUnits, TimeUnits, TemperatureUnits, VelocityUnits, DensityUnits;
  if (GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits, &TimeUnits, &VelocityUnits,
               PhotonTime) == FAIL) {
    ENZO_FAIL("Error in GetUnits.\n");
  }

  Real DensityConversion = DensityUnits / mh;
  Real factor = DensityConversion * CellVolume;

  const double d_factor = static_cast<double>(factor);
  for (k = GridStartIndex[2]; k <= GridEndIndex[2]; k++)
    for (j = GridStartIndex[1]; j <= GridEndIndex[1]; j++) {
      index = GRIDINDEX_NOGHOST(GridStartIndex[0], j, k);
      for (i = GridStartIndex[0]; i <= GridEndIndex[0]; i++, index++) {
        const double denom_hi = d_factor * static_cast<double>(BaryonField[HINum][index]);
        BaryonField[kphHINum][index] = safe_rt_div(BaryonField[kphHINum][index], denom_hi);
        BaryonField[gammaNum][index] =
            safe_rt_div(BaryonField[gammaNum][index], denom_hi);  // divide by N_HI = n_HI*(dx)^3
      }  // ENDFOR i
    }  // ENDFOR j

  if (RadiativeTransferHydrogenOnly == FALSE)
    for (k = GridStartIndex[2]; k <= GridEndIndex[2]; k++)
      for (j = GridStartIndex[1]; j <= GridEndIndex[1]; j++) {
        index = GRIDINDEX_NOGHOST(GridStartIndex[0], j, k);
        for (i = GridStartIndex[0]; i <= GridEndIndex[0]; i++, index++) {
          BaryonField[kphHeINum][index] = safe_rt_div(
              BaryonField[kphHeINum][index],
              0.25 * d_factor * static_cast<double>(BaryonField[HeINum][index]));
          BaryonField[kphHeIINum][index] = safe_rt_div(
              BaryonField[kphHeIINum][index],
              0.25 * d_factor * static_cast<double>(BaryonField[HeIINum][index]));
        }  // ENDFOR i
      }  // ENDFOR j

  if (MultiSpecies > 1 && !RadiativeTransferFLD)
    for (k = GridStartIndex[2]; k <= GridEndIndex[2]; k++)
      for (j = GridStartIndex[1]; j <= GridEndIndex[1]; j++) {
        index = GRIDINDEX_NOGHOST(GridStartIndex[0], j, k);
        for (i = GridStartIndex[0]; i <= GridEndIndex[0]; i++, index++) {
          if (!RadiativeTransferUseH2Shielding) {
            BaryonField[kdissH2INum][index] = safe_rt_div(
                BaryonField[kdissH2INum][index],
                d_factor * static_cast<double>(BaryonField[H2INum][index]));
          }
          BaryonField[kphHMNum][index] = safe_rt_div(
              BaryonField[kphHMNum][index],
              d_factor * static_cast<double>(BaryonField[HMNum][index]));
          BaryonField[kdissH2IINum][index] = safe_rt_div(
              BaryonField[kdissH2IINum][index],
              d_factor * static_cast<double>(BaryonField[H2IINum][index]));
        }  // ENDFOR i
      }  // ENDFOR j

  if (this->IndexOfMaximumkph >= 0)
    this->MaximumkphIfront = safe_rt_div(
        this->MaximumkphIfront,
        d_factor * static_cast<double>(BaryonField[HINum][IndexOfMaximumkph]));

#endif /* TRANSFER */

  return SUCCESS;
}

#ifdef TRANSFER
Eint grid::CountRadiationCells(void) {
  if (MyProcessorNumber != ProcessorNumber)
    return 0;

  if (!HasRadiation && !RTFieldsDirty)
    return 0;

  Eint kphHINum = 0, gammaNum = 0, kphHeINum = 0, kphHeIINum = 0, kdissH2INum = 0, kphHMNum = 0,
       kdissH2IINum = 0;
  if (IdentifyRadiativeTransferFields(kphHINum, gammaNum, kphHeINum, kphHeIINum, kdissH2INum,
                                      kphHMNum, kdissH2IINum) == FAIL) {
    enzo::print(stdout, "Error in grid->IdentifyRadiativeTransferFields.\n");
    return 0;
  }

  Eint size = 1;
  for (Eint dim = 0; dim < GridRank; dim++)
    size *= GridDimension[dim];

  if (enzo::target::gpu_active()) {
    this->RequireOnDevice(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
    const Real *const d_kph =
        this->GetDeviceBaryonSlab() + static_cast<std::int64_t>(kphHINum) *
                                          static_cast<std::int64_t>(this->GetBaryonFieldStride());
    const std::int32_t sz = static_cast<std::int32_t>(size);
    constexpr std::int32_t kMaxWorkers = 8192;
    const std::int32_t workers = (sz < kMaxWorkers) ? sz : kMaxWorkers;
    std::int32_t ncells = 0;
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
#pragma omp target teams distribute parallel for num_teams(32) thread_limit(256) \
    is_device_ptr(d_kph) reduction(+ : ncells)
#elif defined(_OPENMP)
#pragma omp parallel for schedule(static) reduction(+ : ncells)
#endif
    for (std::int32_t w = 0; w < workers; w++) {
      std::int32_t loc = 0;
      for (std::int32_t idx = w; idx < sz; idx += workers) {
        if (d_kph[idx] > Real(1.0))
          loc++;
      }
      ncells += loc;
    }
    return static_cast<Eint>(ncells);
  }

  Eint ncells = 0;
  for (Eint i = 0; i < size; i++)
    if (BaryonField[kphHINum][i] > 1)
      ncells++;

  return ncells;
}
#endif /* TRANSFER */
