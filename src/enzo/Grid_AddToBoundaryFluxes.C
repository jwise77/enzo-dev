/***********************************************************************
/
/  GRID CLASS (ADD FLUXES IN ARGUMENT TO THE BOUNDARY FLUXES OF THIS GRID)
/
/  written by: Greg Bryan
/  date:       November, 1994
/  modified1:
/
/  PURPOSE:
/
/  RETURNS:
/    SUCCESS or FAIL
/
************************************************************************/

// Solve the hydro equations with the solver, saving the subgrid fluxes
//

#include <stdio.h>
#include <cstring>
#include <vector>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "EnzoBatchExec.h"
#include "EnzoDeviceStaging.h"
#include "EnzoExec.h"
#include "EnzoLevelPipeline.h"
#include "EnzoTarget.h"
#include "graph/GraphCacheUtils.h"
#include "graph/PdfDeviceKernels.h"
#if defined(ENZO_GPU_GRAPHS)
#include "graph/SbcGraphRuntime.h"
#endif
#include "typedefs.h"
#include "EnzoHydroConfig.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "Hierarchy.h"

/* function prototypes */

int grid::AddToBoundaryFluxes(fluxes *BoundaryFluxesToBeAdded) {
  /* Return if this doesn't concern us. */

  if (ProcessorNumber != MyProcessorNumber || !enzo::hydro::is_active(HydroMethod))
    return SUCCESS;

  int i, j, dim, field;

  /* Error check */

  if (BoundaryFluxes == NULL) {
    ENZO_FAIL("grid->AddToBoundarFluxes BoundaryFluxes not defined.\n");
  }

  if (BoundaryFluxesToBeAdded == NULL) {
    ENZO_FAIL("grid->AddToBoundarFluxes BoundaryFluxesToBeAdded not defined.\n");
  }

  if (NumberOfBaryonFields <= 0) {
    return SUCCESS;
  }

  if (enzo::target::gpu_active() &&
      (BoundaryFluxes->FluxDeviceValid || BoundaryFluxesToBeAdded->FluxDeviceValid)) {
    RequireFluxesOnDevice(BoundaryFluxes, GridRank, NumberOfBaryonFields,
                          enzo::target::AccessMode::kReadWrite);
    RequireFluxesOnDevice(BoundaryFluxesToBeAdded, GridRank, NumberOfBaryonFields,
                          enzo::target::AccessMode::kReadOnly);
    if (BoundaryFluxes->FluxDeviceSlab != nullptr &&
        BoundaryFluxesToBeAdded->FluxDeviceSlab != nullptr &&
        BoundaryFluxes->FluxTotalElems == BoundaryFluxesToBeAdded->FluxTotalElems &&
        BoundaryFluxes->FluxTotalElems > 0) {
      Real *d_dst = BoundaryFluxes->FluxDeviceSlab;
      const Real *d_src = BoundaryFluxesToBeAdded->FluxDeviceSlab;
      const int n_elems = static_cast<int>(BoundaryFluxes->FluxTotalElems);
      enzo::exec::ExecPolicy pol;
      pol.allow_gpu = true;
      enzo::exec::parallel_for_1d(n_elems, pol, [=](int idx) { d_dst[idx] += d_src[idx]; });
      return SUCCESS;
    }
  }

  RequireFluxesOnHost(BoundaryFluxes, enzo::target::AccessMode::kReadWrite);
  RequireFluxesOnHost(BoundaryFluxesToBeAdded, enzo::target::AccessMode::kReadOnly);

  /* add the fluxes of the structure pointed to by the argument to
     the fluxes of this grid. */

  for (dim = 0; dim < GridRank; dim++) {
    /* compute size (in floats) of flux storage and then copy.  */

    int size = 1;
    for (j = 0; j < GridRank; j++)
      size *= BoundaryFluxesToBeAdded->LeftFluxEndGlobalIndex[dim][j] -
              BoundaryFluxesToBeAdded->LeftFluxStartGlobalIndex[dim][j] + 1;

    /* copy */

    for (field = 0; field < NumberOfBaryonFields; field++)
      for (i = 0; i < size; i++) {
        BoundaryFluxes->LeftFluxes[field][dim][i] +=
            BoundaryFluxesToBeAdded->LeftFluxes[field][dim][i];
        BoundaryFluxes->RightFluxes[field][dim][i] +=
            BoundaryFluxesToBeAdded->RightFluxes[field][dim][i];
      }
  }

  return SUCCESS;
}

// Batch-accumulate subgrid boundary flux estimates into owning grids' BoundaryFluxes
// device slabs via a single tile-offset kernel launch (code flux units). Requires
// active hydro, GPU offload (_OPENMP && ENZO_OMP_OFFLOAD), and valid flux device slabs;
// falls back per-grid to grid::AddToBoundaryFluxes when device slabs are unavailable.
bool enzo::level::LevelPipeline::AddToBoundaryFluxesLevelDevice(
    [[maybe_unused]] HierarchyEntry *Grids[], [[maybe_unused]] fluxes **SubgridFluxesEstimate[],
    [[maybe_unused]] int NumberOfGrids, [[maybe_unused]] int NumberOfSubgrids[]) {
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
  if (!FluxCorrection || !enzo::hydro::is_active(HydroMethod) || !enzo::target::gpu_active() ||
      NumberOfGrids <= 0) {
    return false;
  }

  using enzo::pdf::FluxAddDesc;

  // Thread-local descriptor and tile-offset vectors avoid per-level heap reallocations.
  thread_local std::vector<FluxAddDesc> h_descs;
  thread_local std::vector<std::int32_t> h_toffs;
  h_descs.clear();
  h_toffs.clear();
  h_descs.reserve(static_cast<std::size_t>(NumberOfGrids));
  h_toffs.reserve(static_cast<std::size_t>(NumberOfGrids) + 1u);
  h_toffs.push_back(0);

  // Collect device-resident flux slab pairs, falling back per-grid if unallocated on GPU.
  for (int grid1 = 0; grid1 < NumberOfGrids; ++grid1) {
    grid *g = Grids[grid1]->GridData;
    if (g->ProcessorNumber != MyProcessorNumber || g->NumberOfBaryonFields <= 0) {
      continue;
    }
    fluxes *dst_f = g->BoundaryFluxes;
    fluxes *src_f = SubgridFluxesEstimate[grid1][NumberOfSubgrids[grid1] - 1];
    if (dst_f == NULL) {
      ENZO_FAIL("grid->AddToBoundarFluxes BoundaryFluxes not defined.\n");
    }
    if (src_f == NULL) {
      ENZO_FAIL("grid->AddToBoundarFluxes BoundaryFluxesToBeAdded not defined.\n");
    }
    if (dst_f->FluxDeviceValid || src_f->FluxDeviceValid) {
      RequireFluxesOnDevice(dst_f, g->GridRank, g->NumberOfBaryonFields,
                            enzo::target::AccessMode::kReadWrite);
      RequireFluxesOnDevice(src_f, g->GridRank, g->NumberOfBaryonFields,
                            enzo::target::AccessMode::kReadOnly);
      if (dst_f->FluxDeviceSlab != nullptr && src_f->FluxDeviceSlab != nullptr &&
          dst_f->FluxTotalElems == src_f->FluxTotalElems && dst_f->FluxTotalElems > 0) {
        h_descs.push_back(FluxAddDesc{dst_f->FluxDeviceSlab, src_f->FluxDeviceSlab,
                                      static_cast<int>(dst_f->FluxTotalElems)});
        enzo::batch::append_tile_offset(h_toffs, static_cast<std::int64_t>(dst_f->FluxTotalElems),
                                        256);
        continue;
      }
    }
    if (g->AddToBoundaryFluxes(src_f) == FAIL) {
      ENZO_FAIL("Error in grid->AddToBoundaryFluxes.\n");
    }
  }

  const std::size_t ng = h_descs.size();
  const std::int32_t total_tiles = h_toffs.back();
  if (ng == 0 || total_tiles <= 0) {
    return true;
  }

  // Stage descriptors and prefix tile offsets in a 4-slot persistent pinned staging ring
  // to avoid per-substep pool locks and async stream stalls on back-to-back flux_add calls.
  static enzo::graph::AsyncStagingRing<4> s_flux_add_ring;

  const std::size_t descs_bytes = ng * sizeof(FluxAddDesc);
  const std::size_t toffs_off = enzo::staging::align128(descs_bytes);
  const std::size_t toffs_bytes = h_toffs.size() * sizeof(std::int32_t);
  const std::size_t total_bytes = enzo::staging::align128(toffs_off + toffs_bytes);
  const bool um = enzo::target::unified_memory_compiled();

  auto *slot = s_flux_add_ring.acquire(total_bytes);
  if (slot == nullptr || slot->h_buf == nullptr || slot->device_or_host() == nullptr) {
    return false;
  }

  std::memcpy(slot->h_buf, h_descs.data(), descs_bytes);
  std::memcpy(slot->h_buf + toffs_off, h_toffs.data(), toffs_bytes);

  std::uint8_t *d_base = slot->device_or_host();
  const auto *d_descs = reinterpret_cast<const FluxAddDesc *>(d_base);
  const auto *d_toffs = reinterpret_cast<const std::int32_t *>(d_base + toffs_off);

#if defined(ENZO_GPU_GRAPHS)
  if (enzo::sbc::runtime::try_launch_flux_add_direct(d_base, slot->h_buf,
                                                     um ? std::size_t(0) : total_bytes, d_descs,
                                                     d_toffs, ng, total_tiles)) {
    enzo::graph::AsyncStagingRing<4>::mark_busy(slot);
    return true;
  }
#endif

  if (!um) {
    enzo::device_pool::memcpy_h2d(d_base, slot->h_buf, total_bytes, 0,
                                  enzo::target::FieldGroupIndex::kCount);
  }

  enzo::batch::for_each_tile_offsets_batch<256>(
      d_toffs, ng, total_tiles, [d_descs](std::int32_t seg, std::int32_t local) noexcept {
        enzo::pdf::flux_add_item(d_descs, seg, local);
      });
  return true;
#else
  return false;
#endif
}
