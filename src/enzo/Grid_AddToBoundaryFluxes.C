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
#include "EnzoDevicePool.h"
#include "EnzoExec.h"
#include "EnzoGpuBatch.h"
#include "EnzoTarget.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "Hierarchy.h"

/* function prototypes */

Eint grid::AddToBoundaryFluxes(fluxes *BoundaryFluxesToBeAdded) {
  /* Return if this doesn't concern us. */

  if (ProcessorNumber != MyProcessorNumber || !UseHydro)
    return SUCCESS;

  Eint i, j, dim, field;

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
      const Eint n_elems = static_cast<Eint>(BoundaryFluxes->FluxTotalElems);
      enzo::exec::ExecPolicy pol;
      pol.allow_gpu = true;
      enzo::exec::parallel_for_1d(n_elems, pol, [=](Eint idx) { d_dst[idx] += d_src[idx]; });
      return SUCCESS;
    }
  }

  RequireFluxesOnHost(BoundaryFluxes, enzo::target::AccessMode::kReadWrite);
  RequireFluxesOnHost(BoundaryFluxesToBeAdded, enzo::target::AccessMode::kReadOnly);

  /* add the fluxes of the structure pointed to by the argument to
     the fluxes of this grid. */

  for (dim = 0; dim < GridRank; dim++) {
    /* compute size (in floats) of flux storage and then copy.  */

    Eint size = 1;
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

bool EnzoGpuBatch::AddToBoundaryFluxesLevelDevice(HierarchyEntry *Grids[],
                                                  fluxes **SubgridFluxesEstimate[],
                                                  Eint NumberOfGrids, Eint NumberOfSubgrids[]) {
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
  if (!FluxCorrection || !UseHydro || !enzo::target::gpu_active() || NumberOfGrids <= 0) {
    return false;
  }

  struct FluxAddDesc {
    Real *d_dst;
    const Real *d_src;
    std::size_t elem_offset;
  };

  std::vector<FluxAddDesc> h_descs;
  std::vector<std::size_t> h_offs;
  h_descs.reserve(static_cast<std::size_t>(NumberOfGrids));
  h_offs.reserve(static_cast<std::size_t>(NumberOfGrids) + 1);
  h_offs.push_back(0);
  std::size_t total_elems = 0;

  for (Eint grid1 = 0; grid1 < NumberOfGrids; ++grid1) {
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
        h_descs.push_back(
            FluxAddDesc{dst_f->FluxDeviceSlab, src_f->FluxDeviceSlab, total_elems});
        total_elems += static_cast<std::size_t>(dst_f->FluxTotalElems);
        h_offs.push_back(total_elems);
        continue;
      }
    }
    if (g->AddToBoundaryFluxes(src_f) == FAIL) {
      ENZO_FAIL("Error in grid->AddToBoundaryFluxes.\n");
    }
  }

  const std::size_t ng = h_descs.size();
  if (ng == 0 || total_elems == 0) {
    return true;
  }

  const std::size_t descs_bytes = ng * sizeof(FluxAddDesc);
  const std::size_t offs_off = (descs_bytes + 15u) & ~std::size_t(15u);
  const std::size_t offs_bytes = (ng + 1) * sizeof(std::size_t);
  const std::size_t pack_bytes = offs_off + offs_bytes;
  enzo::device_pool::ScopedStagingBuffer stage(pack_bytes);
  std::memcpy(stage.host(), h_descs.data(), descs_bytes);
  std::memcpy(stage.host() + offs_off, h_offs.data(), offs_bytes);
  stage.upload(pack_bytes, 0, enzo::target::FieldGroupIndex::kCount);

  const auto *d_descs = reinterpret_cast<const FluxAddDesc *>(stage.device());
  const auto *d_offs = reinterpret_cast<const std::size_t *>(stage.device() + offs_off);
  const int dev = enzo::target::target_device();

#pragma omp target teams distribute parallel for thread_limit(256) \
    is_device_ptr(d_descs, d_offs) device(dev) firstprivate(ng, total_elems)
  for (std::size_t w = 0; w < total_elems; ++w) {
    std::size_t lo = 0;
    std::size_t hi = ng;
    while (lo + 1 < hi) {
      const std::size_t mid = lo + ((hi - lo) >> 1);
      if (d_offs[mid] <= w) {
        lo = mid;
      } else {
        hi = mid;
      }
    }
    const FluxAddDesc &fd = d_descs[lo];
    const std::size_t local = w - fd.elem_offset;
    fd.d_dst[local] += fd.d_src[local];
  }
  return true;
#else
  (void)Grids;
  (void)SubgridFluxesEstimate;
  (void)NumberOfGrids;
  (void)NumberOfSubgrids;
  return false;
#endif
}
