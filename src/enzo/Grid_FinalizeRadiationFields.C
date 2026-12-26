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
#include "EnzoBatchExec.h"
#include "EnzoBoxGeometry.h"
#include "EnzoDeviceStaging.h"
#include "EnzoTarget.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "fortran.def"
#include "Grid.h"
#include "Hierarchy.h"
#include "LevelHierarchy.h"
#include "phys_constants.h"
#include "EnzoOpenMP.h"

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

inline Real finalize_rt_cell(std::size_t index, double d_factor, bool do_he, bool do_ms2,
                             bool do_kdiss, const Real *hi, Real *kphHI, Real *gamma,
                             const Real *hei, Real *kphHeI, const Real *heii, Real *kphHeII,
                             const Real *h2i, Real *kdissH2I, const Real *hm, Real *kphHM,
                             const Real *h2ii, Real *kdissH2II) noexcept {
  const Real hi_val = hi[index];
  const double denom_hi = d_factor * static_cast<double>(hi_val);
  kphHI[index] = safe_rt_div(kphHI[index], denom_hi);
  gamma[index] = safe_rt_div(gamma[index], denom_hi);

  if (do_he) {
    const Real hei_val = hei[index];
    const Real heii_val = heii[index];
    kphHeI[index] = safe_rt_div(kphHeI[index], 0.25 * d_factor * static_cast<double>(hei_val));
    kphHeII[index] = safe_rt_div(kphHeII[index], 0.25 * d_factor * static_cast<double>(heii_val));
  }
  if (do_ms2) {
    if (do_kdiss) {
      const Real h2i_val = h2i[index];
      kdissH2I[index] = safe_rt_div(kdissH2I[index], d_factor * static_cast<double>(h2i_val));
    }
    if (kphHM != nullptr && hm != nullptr) {
      const Real hm_val = hm[index];
      kphHM[index] = safe_rt_div(kphHM[index], d_factor * static_cast<double>(hm_val));
    }
    if (kdissH2II != nullptr && h2ii != nullptr) {
      const Real h2ii_val = h2ii[index];
      kdissH2II[index] = safe_rt_div(kdissH2II[index], d_factor * static_cast<double>(h2ii_val));
    }
  }
  return hi_val;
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

int grid::FinalizeRadiationFieldsBatch(grid *const *grids, int ngrids) {
  if (ngrids <= 0)
    return SUCCESS;

#ifdef TRANSFER
  if (!enzo::target::gpu_active()) {
    enzo_omp::ParallelExceptionGuard exc_guard;
#ifdef _OPENMP
#pragma omp parallel for if (ngrids > 1) schedule(dynamic, 1)
#endif
    for (int gi = 0; gi < ngrids; gi++) {
      if (grids[gi] != nullptr && grids[gi]->RadiationPresent() == TRUE) {
        exc_guard.run([&]() { return grids[gi]->FinalizeRadiationFields(); });
      }
    }
    return exc_guard.check_or_rethrow();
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

  for (int gi = 0; gi < ngrids; gi++) {
    grid *g = grids[gi];
    if (g == nullptr || MyProcessorNumber != g->ProcessorNumber || g->RadiationPresent() != TRUE)
      continue;

    g->RequireOnDevice(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);

    int DeNum = 0, HINum = 0, HIINum = 0, HeINum = 0, HeIINum = 0, HeIIINum = 0, HMNum = 0,
        H2INum = 0, H2IINum = 0, DINum = 0, DIINum = 0, HDINum = 0;
    if (g->IdentifySpeciesFields(DeNum, HINum, HIINum, HeINum, HeIINum, HeIIINum, HMNum, H2INum,
                                 H2IINum, DINum, DIINum, HDINum) == FAIL) {
      ENZO_FAIL("Error in grid->IdentifySpeciesFields.\n");
    }
    int kphHINum = 0, gammaNum = 0, kphHeINum = 0, kphHeIINum = 0, kdissH2INum = 0, kphHMNum = 0,
        kdissH2IINum = 0;
    g->IdentifyRadiativeTransferFields(kphHINum, gammaNum, kphHeINum, kphHeIINum, kdissH2INum,
                                       kphHMNum, kdissH2IINum);

    Real CellVolume = Real(1.0);
    for (int dim = 0; dim < g->GridRank; dim++)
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

  constexpr std::int32_t kTile = 256;
  const std::vector<std::int32_t> h_toffs = enzo::batch::build_tile_offsets(
      ng, [&](std::size_t i) { return descs[i].nx * descs[i].ny * descs[i].nz; }, kTile);

  enzo::staging::StagingPack pack;
  auto s_descs = pack.reserve(descs);
  auto s_toffs = pack.reserve(h_toffs);
  auto s_hi_max = pack.reserve<Real>(ng);
  pack.allocate();
  pack.copy_in(s_descs, descs);
  pack.copy_in(s_toffs, h_toffs);
  pack.zero_in(s_hi_max);
  pack.upload();

  const auto *d_descs = pack.device_ptr(s_descs);
  const auto *d_toffs = pack.device_ptr(s_toffs);
  auto *d_hi_max = pack.device_ptr(s_hi_max);

  enzo::batch::for_each_tile_offsets_batch<kTile>(
      d_toffs, ng, h_toffs.back(), [d_descs, d_hi_max](std::int32_t lo, std::int32_t rem) noexcept {
        const RTFinalizeGridDesc &d = d_descs[lo];
        const std::int32_t nxy = d.nx * d.ny;
        const std::int32_t nact = nxy * d.nz;
        if (rem >= nact)
          return;
        std::int32_t ii = 0, jj = 0, kk = 0;
        enzo::geo::unflatten_3d_plane(rem, d.nx, nxy, ii, jj, kk);
        const std::size_t index =
            enzo::geo::grid_offset_3d(ii + d.gs0, jj + d.gs1, kk + d.gs2, d.dim0, d.dim1);

        Real *const slab = d.d_slab;
        const std::int64_t fs = d.field_stride;
        const bool do_he = (d.do_he != 0);
        const bool do_ms2 = (d.do_ms2 != 0);
        const bool do_kdiss = (d.do_kdiss != 0);
        const bool do_kph_hm = (do_ms2 && d.f_kphHM >= 0 && d.f_hm >= 0);
        const bool do_kdiss_h2ii = (do_ms2 && d.f_kdissH2II >= 0 && d.f_h2ii >= 0);
        const Real hi_val = finalize_rt_cell(
            index, static_cast<double>(d.factor), do_he, do_ms2, do_kdiss,
            slab + static_cast<std::int64_t>(d.f_hi) * fs,
            slab + static_cast<std::int64_t>(d.f_kphHI) * fs,
            slab + static_cast<std::int64_t>(d.f_gamma) * fs,
            do_he ? (slab + static_cast<std::int64_t>(d.f_hei) * fs) : nullptr,
            do_he ? (slab + static_cast<std::int64_t>(d.f_kphHeI) * fs) : nullptr,
            do_he ? (slab + static_cast<std::int64_t>(d.f_heii) * fs) : nullptr,
            do_he ? (slab + static_cast<std::int64_t>(d.f_kphHeII) * fs) : nullptr,
            do_kdiss ? (slab + static_cast<std::int64_t>(d.f_h2i) * fs) : nullptr,
            do_kdiss ? (slab + static_cast<std::int64_t>(d.f_kdissH2I) * fs) : nullptr,
            do_kph_hm ? (slab + static_cast<std::int64_t>(d.f_hm) * fs) : nullptr,
            do_kph_hm ? (slab + static_cast<std::int64_t>(d.f_kphHM) * fs) : nullptr,
            do_kdiss_h2ii ? (slab + static_cast<std::int64_t>(d.f_h2ii) * fs) : nullptr,
            do_kdiss_h2ii ? (slab + static_cast<std::int64_t>(d.f_kdissH2II) * fs) : nullptr);
        if (static_cast<std::int32_t>(index) == d.max_kph_idx) {
          d_hi_max[lo] = hi_val;
        }
      });

  bool any_max = false;
  for (std::size_t i = 0; i < ng; i++) {
    if (descs[i].max_kph_idx >= 0) {
      any_max = true;
      break;
    }
  }
  if (any_max) {
    pack.download_slice(s_hi_max);
    const auto *h_hi_max = pack.host_ptr(s_hi_max);
    for (std::size_t i = 0; i < ng; i++) {
      if (descs[i].max_kph_idx >= 0) {
        active_grids[i]->MaximumkphIfront =
            safe_rt_div(active_grids[i]->MaximumkphIfront,
                        static_cast<double>(descs[i].factor) * static_cast<double>(h_hi_max[i]));
      }
    }
  }
#endif
  return SUCCESS;
}

int grid::FinalizeRadiationFields(void) {
  if (MyProcessorNumber != ProcessorNumber)
    return SUCCESS;

#ifdef TRANSFER
  if (enzo::target::gpu_active()) {
    grid *self = this;
    return grid::FinalizeRadiationFieldsBatch(&self, 1);
  }

  int i, j, k, dim;
  Real CellVolume = 1;

  for (dim = 0; dim < GridRank; dim++)
    CellVolume *= CellWidth[dim][0];

  /* Find Multi-species fields. */

  int DeNum, HINum, HIINum, HeINum, HeIINum, HeIIINum, HMNum, H2INum, H2IINum, DINum, DIINum,
      HDINum;
  if (IdentifySpeciesFields(DeNum, HINum, HIINum, HeINum, HeIINum, HeIIINum, HMNum, H2INum, H2IINum,
                            DINum, DIINum, HDINum) == FAIL) {
    ENZO_FAIL("Error in grid->IdentifySpeciesFields.\n");
  }

  /* Find radiative transfer fields. */

  int kphHINum, gammaNum, kphHeINum, kphHeIINum, kdissH2INum, kphHMNum, kdissH2IINum;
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
  const bool do_he = (RadiativeTransferHydrogenOnly == FALSE);
  const bool do_ms2 = (MultiSpecies > 1 && !RadiativeTransferFLD);
  const bool do_kdiss = (do_ms2 && !RadiativeTransferUseH2Shielding);
  const bool do_kph_hm = (do_ms2 && kphHMNum >= 0 && HMNum >= 0);
  const bool do_kdiss_h2ii = (do_ms2 && kdissH2IINum >= 0 && H2IINum >= 0);
  const Real *hi_p = BaryonField[HINum];
  Real *kphHI_p = BaryonField[kphHINum];
  Real *gamma_p = BaryonField[gammaNum];
  const Real *hei_p = do_he ? BaryonField[HeINum] : nullptr;
  Real *kphHeI_p = do_he ? BaryonField[kphHeINum] : nullptr;
  const Real *heii_p = do_he ? BaryonField[HeIINum] : nullptr;
  Real *kphHeII_p = do_he ? BaryonField[kphHeIINum] : nullptr;
  const Real *h2i_p = do_kdiss ? BaryonField[H2INum] : nullptr;
  Real *kdissH2I_p = do_kdiss ? BaryonField[kdissH2INum] : nullptr;
  const Real *hm_p = do_kph_hm ? BaryonField[HMNum] : nullptr;
  Real *kphHM_p = do_kph_hm ? BaryonField[kphHMNum] : nullptr;
  const Real *h2ii_p = do_kdiss_h2ii ? BaryonField[H2IINum] : nullptr;
  Real *kdissH2II_p = do_kdiss_h2ii ? BaryonField[kdissH2IINum] : nullptr;

  for (k = GridStartIndex[2]; k <= GridEndIndex[2]; k++) {
    for (j = GridStartIndex[1]; j <= GridEndIndex[1]; j++) {
      std::size_t index =
          enzo::geo::grid_offset_3d(GridStartIndex[0], j, k, GridDimension[0], GridDimension[1]);
      for (i = GridStartIndex[0]; i <= GridEndIndex[0]; i++, index++) {
        finalize_rt_cell(index, d_factor, do_he, do_ms2, do_kdiss, hi_p, kphHI_p, gamma_p, hei_p,
                         kphHeI_p, heii_p, kphHeII_p, h2i_p, kdissH2I_p, hm_p, kphHM_p, h2ii_p,
                         kdissH2II_p);
      }  // ENDFOR i
    }  // ENDFOR j
  }  // ENDFOR k

  if (this->IndexOfMaximumkph >= 0)
    this->MaximumkphIfront =
        safe_rt_div(this->MaximumkphIfront,
                    d_factor * static_cast<double>(BaryonField[HINum][IndexOfMaximumkph]));

#endif /* TRANSFER */

  return SUCCESS;
}

#ifdef TRANSFER
int grid::CountRadiationCells(void) {
  if (MyProcessorNumber != ProcessorNumber)
    return 0;

  if (!HasRadiation && !RTFieldsDirty)
    return 0;

  int kphHINum = 0, gammaNum = 0, kphHeINum = 0, kphHeIINum = 0, kdissH2INum = 0, kphHMNum = 0,
      kdissH2IINum = 0;
  if (IdentifyRadiativeTransferFields(kphHINum, gammaNum, kphHeINum, kphHeIINum, kdissH2INum,
                                      kphHMNum, kdissH2IINum) == FAIL) {
    enzo::print(stdout, "Error in grid->IdentifyRadiativeTransferFields.\n");
    return 0;
  }

  int size = 1;
  for (int dim = 0; dim < GridRank; dim++)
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
    return static_cast<int>(ncells);
  }

  int ncells = 0;
  for (int i = 0; i < size; i++)
    if (BaryonField[kphHINum][i] > 1)
      ncells++;

  return ncells;
}

int FindMaxRadiationLevelDevice(LevelHierarchyEntry *LevelArray[]) {
  if (!enzo::target::gpu_active() || LevelArray == nullptr) {
    return -1;
  }
  struct RadLevelGridDesc {
    const Real *d_kph = nullptr;
    std::int32_t size = 0;
    std::int32_t level = 0;
  };
  static thread_local std::vector<RadLevelGridDesc> h_rdescs;
  static thread_local std::vector<std::int32_t> h_rtoffs;
  h_rdescs.clear();
  h_rtoffs.clear();
  h_rtoffs.push_back(0);

  for (int l = MAX_DEPTH_OF_HIERARCHY - 1; l >= 0; --l) {
    for (LevelHierarchyEntry *Temp = LevelArray[l]; Temp != nullptr;
         Temp = Temp->NextGridThisLevel) {
      grid *g = Temp->GridData;
      if (g->ReturnProcessorNumber() != MyProcessorNumber ||
          (!g->RadiationPresent() && !g->ReturnRTFieldsDirty())) {
        continue;
      }
      int kphHINum = 0, gammaNum = 0, kphHeINum = 0, kphHeIINum = 0, kdissH2INum = 0,
          kphHMNum = 0, kdissH2IINum = 0;
      if (g->IdentifyRadiativeTransferFields(kphHINum, gammaNum, kphHeINum, kphHeIINum,
                                             kdissH2INum, kphHMNum, kdissH2IINum) == FAIL) {
        enzo::print(stdout, "Error in grid->IdentifyRadiativeTransferFields.\n");
        continue;
      }
      int sz = 1;
      const int rank = g->GetGridRank();
      for (int dim = 0; dim < rank; ++dim) {
        sz *= g->GetGridDimension(dim);
      }
      if (sz <= 0) {
        continue;
      }
      g->RequireOnDevice(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
      const Real *d_kph = g->GetDeviceBaryonSlab() +
                          static_cast<std::int64_t>(kphHINum) *
                              static_cast<std::int64_t>(g->GetBaryonFieldStride());
      h_rdescs.push_back({d_kph, static_cast<std::int32_t>(sz), static_cast<std::int32_t>(l)});
      enzo::batch::append_tile_offset(h_rtoffs, sz, 256);
    }
  }

  if (h_rdescs.empty() || h_rtoffs.back() <= 0) {
    return -1;
  }

  enzo::staging::StagingPack rpack;
  const auto s_descs = rpack.reserve(h_rdescs);
  const auto s_toffs = rpack.reserve(h_rtoffs);
  const auto s_hits = rpack.reserve<std::int32_t>(MAX_DEPTH_OF_HIERARCHY);
  rpack.allocate();
  rpack.copy_in(s_descs, h_rdescs);
  rpack.copy_in(s_toffs, h_rtoffs);
  rpack.zero_in(s_hits);
  rpack.upload(0, enzo::target::FieldGroupIndex::kCount);
  const RadLevelGridDesc *d_descs = rpack.device_ptr(s_descs);
  const std::int32_t *d_toffs = rpack.device_ptr(s_toffs);
  std::int32_t *d_hits = rpack.device_ptr(s_hits);
  enzo::batch::for_each_tile_offsets_batch<256>(
      d_toffs, h_rdescs.size(), h_rtoffs.back(),
      [d_descs, d_hits](std::int32_t gi, std::int32_t idx) noexcept {
        const RadLevelGridDesc gd = d_descs[gi];
        if (idx < gd.size && gd.d_kph[idx] > Real(1.0)) {
          d_hits[gd.level] = 1;
        }
      });
  rpack.download_slice(s_hits, 0, enzo::target::FieldGroupIndex::kCount);
  const std::int32_t *h_hits = rpack.host_ptr(s_hits);
  for (int l = MAX_DEPTH_OF_HIERARCHY - 1; l >= 0; --l) {
    if (h_hits[l] != 0) {
      return l;
    }
  }
  return -1;
}
#endif /* TRANSFER */
