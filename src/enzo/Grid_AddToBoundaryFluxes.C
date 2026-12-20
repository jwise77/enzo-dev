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

bool enzo::level::LevelPipeline::AddToBoundaryFluxesLevelDevice(
    [[maybe_unused]] HierarchyEntry *Grids[], [[maybe_unused]] fluxes **SubgridFluxesEstimate[],
    [[maybe_unused]] int NumberOfGrids, [[maybe_unused]] int NumberOfSubgrids[]) {
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
  if (!FluxCorrection || !enzo::hydro::is_active(HydroMethod) || !enzo::target::gpu_active() ||
      NumberOfGrids <= 0) {
    return false;
  }

  struct FluxAddDesc {
    Real *d_dst;
    const Real *d_src;
  };

  std::vector<FluxAddDesc> h_descs;
  std::vector<std::size_t> h_offs;
  h_descs.reserve(static_cast<std::size_t>(NumberOfGrids));
  h_offs.reserve(static_cast<std::size_t>(NumberOfGrids) + 1);
  h_offs.push_back(0);
  std::size_t total_elems = 0;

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
        h_descs.push_back(FluxAddDesc{dst_f->FluxDeviceSlab, src_f->FluxDeviceSlab});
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

  enzo::staging::StagingPack pack;
  const auto s_descs = pack.reserve<FluxAddDesc>(h_descs);
  const auto s_offs = pack.reserve<std::size_t>(h_offs);
  pack.allocate();
  pack.copy_in(s_descs, h_descs);
  pack.copy_in(s_offs, h_offs);
  pack.upload(0, enzo::target::FieldGroupIndex::kCount);

  const auto *d_descs = pack.device_ptr(s_descs);
  const auto *d_offs = pack.device_ptr(s_offs);

  enzo::batch::for_each_segmented(d_offs, ng, total_elems,
                                  [d_descs](std::size_t seg, std::size_t local) noexcept {
                                    const FluxAddDesc &fd = d_descs[seg];
                                    fd.d_dst[local] += fd.d_src[local];
                                  });
  return true;
#else
  return false;
#endif
}
