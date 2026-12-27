/***********************************************************************
/
/  PER-GRID HOST ENTRYPOINTS FOR RK2 HYDRO/MHD SOLVER & FLUX HELPERS
/
/  PURPOSE:
/    Pure host TU delegating RungeKutta2_{1st,2nd}Step and
/    MHDRK2_{1st,2nd}Step to grid::SolveRK2_Batch, and implementing
/    ZeroFluxes (device-slab-aware).
/
************************************************************************/

#include <cstddef>

#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "EnzoHydroConfig.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "EnzoDevicePool.h"
#include "EnzoHydroStageCommon.h"
#include "EnzoTiming.h"
#include "rk/RkTypes.h"

// Zeroes AMR subgrid boundary flux buffers on the owning MPI rank. Batches
// device-slab clears via `ScopedBatchZero` (flushed once after the loop) and
// updates `FluxDeviceValid`/`FluxHostValid` coherence flags independently so
// host-only or device-only slabs are never prematurely allocated or synced.
void grid::ZeroFluxes(fluxes *SubgridFluxes[], int NumberOfSubgrids) {
  if (ProcessorNumber != MyProcessorNumber || SubgridFluxes == nullptr) {
    return;
  }

  enzo::device_pool::ScopedBatchZero batch_zero;
  for (int subgrid = 0; subgrid < NumberOfSubgrids; ++subgrid) {
    fluxes *sf = SubgridFluxes[subgrid];
    if (sf == nullptr) {
      continue;
    }
    if (sf->FluxDeviceSlab != nullptr && sf->FluxSlabBytes > 0) {
      enzo::device_pool::zero_device_slab(sf->FluxDeviceSlab, sf->FluxSlabBytes);
      sf->FluxDeviceValid = true;
    }
    if (sf->LeftFluxes[0][0] == nullptr) {
      sf->FluxHostValid = false;
      continue;
    }
    for (int flux = 0; flux < GridRank; ++flux) {
      int fluxsize = 1;
      for (int j = 0; j < GridRank; ++j) {
        fluxsize *= sf->LeftFluxEndGlobalIndex[flux][j] - sf->LeftFluxStartGlobalIndex[flux][j] + 1;
      }
      for (int field = 0; field < NumberOfBaryonFields; ++field) {
        for (int n = 0; n < fluxsize; ++n) {
          sf->LeftFluxes[field][flux][n] = Real(0.0);
          sf->RightFluxes[field][flux][n] = Real(0.0);
        }
      }
    }
    sf->FluxHostValid = true;
  }
  batch_zero.flush();
}

// First stage (predictor) of hydro RK2 for this grid on the owning MPI rank.
// Stores `SubgridFluxes`, allocates/zeroes device-preferred flux slabs (when
// GPU is active and SGS is disabled), and delegates to `grid::SolveRK2_Batch`.
int grid::RungeKutta2_1stStep(fluxes *SubgridFluxes[], int NumberOfSubgrids, int level,
                              ExternalBoundary * /*Exterior*/) {
  if (ProcessorNumber != MyProcessorNumber || NumberOfBaryonFields == 0) {
    return SUCCESS;
  }
  this->SubgridFluxStorage = SubgridFluxes;
  this->NumberOfSubgrids = NumberOfSubgrids;
  const bool prefer_dev = enzo::target::gpu_active() && (UseSGSModel == 0);
  enzo::hydro::AllocateAndZeroSubgridFluxes(SubgridFluxes, NumberOfSubgrids, GridRank,
                                            NumberOfBaryonFields, prefer_dev);
  grid *self = this;
  fluxes *const *sf = SubgridFluxes;
  return grid::SolveRK2_Batch(&self, 1, /*stage=*/0, level, &NumberOfSubgrids, &sf,
                              static_cast<int>(enzo::rk::RkRegionMode::kFull), nullptr, nullptr);
}

// Second stage (corrector) of hydro RK2 for this grid on the owning MPI rank,
// reusing subgrid flux storage prepared by RungeKutta2_1stStep via
// `grid::SolveRK2_Batch` (`stage = 1`).
int grid::RungeKutta2_2ndStep(fluxes *SubgridFluxes[], int NumberOfSubgrids, int level,
                              ExternalBoundary * /*Exterior*/) {
  if (ProcessorNumber != MyProcessorNumber || NumberOfBaryonFields == 0) {
    return SUCCESS;
  }
  grid *self = this;
  fluxes *const *sf = SubgridFluxes;
  return grid::SolveRK2_Batch(&self, 1, /*stage=*/1, level, &NumberOfSubgrids, &sf,
                              static_cast<int>(enzo::rk::RkRegionMode::kFull), nullptr, nullptr);
}

// First stage (predictor) of Dedner MHD RK2 for this grid on the owning MPI
// rank. Records `SubgridFluxes`, allocates/zeroes flux slabs (preferring GPU
// when SGS and magnetic SN feedback are off), and invokes `grid::SolveRK2_Batch`
// (`stage = 0`) under the "MHDRK2" timer scope.
int grid::MHDRK2_1stStep(fluxes *SubgridFluxes[], int NumberOfSubgrids, int level,
                         ExternalBoundary * /*Exterior*/) {
  if (ProcessorNumber != MyProcessorNumber || NumberOfBaryonFields == 0) {
    return SUCCESS;
  }
  TIMER_START("MHDRK2");
  this->SubgridFluxStorage = SubgridFluxes;
  this->NumberOfSubgrids = NumberOfSubgrids;
  const bool prefer_dev =
      enzo::target::gpu_active() && (UseSGSModel == 0) && (UseMagneticSupernovaFeedback == 0);
  enzo::hydro::AllocateAndZeroSubgridFluxes(SubgridFluxes, NumberOfSubgrids, GridRank,
                                            NumberOfBaryonFields, prefer_dev);
  grid *self = this;
  fluxes *const *sf = SubgridFluxes;
  const int ret =
      grid::SolveRK2_Batch(&self, 1, /*stage=*/0, level, &NumberOfSubgrids, &sf,
                           static_cast<int>(enzo::rk::RkRegionMode::kFull), nullptr, nullptr);
  TIMER_STOP("MHDRK2");
  return ret;
}

// Second stage (corrector) of Dedner MHD RK2 for this grid on the owning MPI
// rank, delegating `stage = 1` to `grid::SolveRK2_Batch` under the "MHDRK2"
// timer scope and reusing flux buffers allocated in MHDRK2_1stStep.
int grid::MHDRK2_2ndStep(fluxes *SubgridFluxes[], int NumberOfSubgrids, int level,
                         ExternalBoundary * /*Exterior*/) {
  if (ProcessorNumber != MyProcessorNumber || NumberOfBaryonFields == 0) {
    return SUCCESS;
  }
  TIMER_START("MHDRK2");
  grid *self = this;
  fluxes *const *sf = SubgridFluxes;
  const int ret =
      grid::SolveRK2_Batch(&self, 1, /*stage=*/1, level, &NumberOfSubgrids, &sf,
                           static_cast<int>(enzo::rk::RkRegionMode::kFull), nullptr, nullptr);
  TIMER_STOP("MHDRK2");
  return ret;
}

void grid::UpdateMaxDensityDiagnosticsHost(enzo::ScratchScope &scratch) {
  enzo::hydro::UpdateMaxDensityDiagnostics(this, BaryonField, FieldType, NumberOfBaryonFields,
                                           this->GetGridSize(), scratch);
}
