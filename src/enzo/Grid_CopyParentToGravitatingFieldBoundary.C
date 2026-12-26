/***********************************************************************
/
/  GRID CLASS (COPY PARENT DENSITY TO THE EXTRA BOUNDARY REGION OF
/              GRAVITATING MASS FIELD)
/
/  written by: Greg Bryan
/  date:       July, 1995
/  modified1:
/
/  PURPOSE:
/    The GravitatingMassField can have boundary points that will not be
/      set by the grid points on this level.  This routine sets those
/      points using a first-order interpolation from the parent grid.
/
/    Note: this must be the first routine called after clearing field.
/
/  RETURNS: FAIL or SUCCESS
/
************************************************************************/

#ifdef USE_MPI
#include "mpi.h"
#endif /* USE_MPI */

#include <stdio.h>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "EnzoDevicePool.h"
#include "EnzoExec.h"
#include "EnzoOpenMP.h"
#include "EnzoTarget.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "communication.h"
#include "mpi/EnzoMpiExchange.h"

/* function prototypes */

extern "C" void FORTRAN_NAME(prolong)(Real *source, Real *dest, int *ndim, int *sdim1, int *sdim2,
                                      int *sdim3, int *ddim1, int *ddim2, int *ddim3, int *start1,
                                      int *start2, int *start3, int *refine1, int *refine2,
                                      int *refine3);

/* InterpolateBoundaryFromParent function */

#ifdef USE_MPI
namespace {
// Out-of-line helper so Clang 19 OpenMP offload keeps GPU lambda ordinals stable.
void stage_copy_parent_gmf_receive(grid *self, grid *parent_grid) {
  enzo::mpi::stage_grid_receive(self, parent_grid, 4, /*parallel_safe=*/true, /*g2_readonly=*/true,
                                [self, parent_grid](fluxes **[], int[], TopGridData *) -> int {
                                  return self->CopyParentToGravitatingFieldBoundary(parent_grid);
                                });
}
}  // namespace
#endif /* USE_MPI */

// Purpose & pipeline role:
//   Fills the outer boundary buffer of a SubGridIsolated subgrid's GravitatingMassField
//   (GMF) from ParentGrid's GMF before the subgrid Poisson solve deposits interior mass.
//   Must be called first after clearing the subgrid GMF.
//
// Discretization:
//   Maps parent GMF cells onto the boundary shell using nearest-neighbor integer-index
//   prolongation (default NO_INTERPOLATE_LINEAR; compile-time INTERPOLATE_LINEAR invokes
//   Fortran prolong). Adds +1.0 under ComovingCoordinates to match Enzo's comoving
//   overdensity offset and zeroes the interior box [SubGridExtra, dim - SubGridExtra).
//
// Algorithm steps:
//   Step 1: Screen non-local/non-SubGridIsolated grids; compute refinement & patch bounds.
//   Step 2: Stage MPI receive or fetch cross-rank parent GMF slab, shifting offsets.
//   Step 3: Fill boundary shell (+comoving offset) and zero interior on GPU or host.
//   Step 4: Release temporary remote-parent GMF storage when not ExchangeContext-owned.
//
// Residency & invariants:
//   In MPI receive mode, direct_parent_gmf is borrowed from ExchangeContext and freed by
//   the caller after callback return (never delete[]d here). GPU path marks child GMF
//   kWriteOverwrite, parent GMF kReadOnly, and stages non-UM remote slabs via device_pool.
int grid::CopyParentToGravitatingFieldBoundary(grid *ParentGrid) {
  //  return SUCCESS;
  /* If this doesn't concern us, return. */

  if (this->CommunicationMethodShouldExit(ParentGrid))
    return SUCCESS;

  /* This routine is only required for subgrids. */

  if (GravityBoundaryType != SubGridIsolated)
    return SUCCESS;

  /* Declarations. */

  int ParentOffset[MAX_DIMENSION], ParentStartIndex[MAX_DIMENSION], ParentTempDim[MAX_DIMENSION],
      Refinement[MAX_DIMENSION], ParentDim[MAX_DIMENSION], SubGridExtra[MAX_DIMENSION], dim;
  [[maybe_unused]] int size = 1;

  // Step 1: Compute refinement factors and unused-dimension defaults.

  ParentGrid->ComputeRefinementFactors(this, Refinement);

  /* Set unused dims to zero. */

  for (dim = GridRank; dim < MAX_DIMENSION; dim++) {
    ParentOffset[dim] = ParentStartIndex[dim] = SubGridExtra[dim] = 0;
    ParentTempDim[dim] = ParentDim[dim] = 1;
  }

  /* Compute the ParentOffset (in grid units) and ParentStartIndex and
     the region dim (in parent units). */

  for (dim = 0; dim < GridRank; dim++) {
    SubGridExtra[dim] = enzo::nint((GridLeftEdge[dim] - GravitatingMassFieldLeftEdge[dim]) /
                                   GravitatingMassFieldCellSize);
    // SubGridExtra[dim] = nint((CellLeftEdge[dim][0] -
    //  			      GravitatingMassFieldLeftEdge[dim])
    //  			     /GravitatingMassFieldCellSize);
    ParentOffset[dim] = enzo::nint(
        (GravitatingMassFieldLeftEdge[dim] - ParentGrid->GravitatingMassFieldLeftEdge[dim]) /
        GravitatingMassFieldCellSize);
    ParentStartIndex[dim] = ParentOffset[dim] / Refinement[dim] - 1;
    ParentTempDim[dim] =
        (ParentOffset[dim] + GravitatingMassFieldDimension[dim] - 1) / Refinement[dim] -
        ParentStartIndex[dim] + 3;
    ParentDim[dim] = ParentGrid->GravitatingMassFieldDimension[dim];
    size *= GravitatingMassFieldDimension[dim];
    if (ParentStartIndex[dim] < 0 || ParentStartIndex[dim] + ParentTempDim[dim] > ParentDim[dim]) {
      ENZO_VFAIL("ParentStartIndex[{}] = {} ParentTempDim = {}({}).\n", dim, ParentStartIndex[dim],
                 ParentTempDim[dim], ParentDim[dim])
    }
  }

  /* If posting a receive, then record details of call. */

#ifdef USE_MPI
  if (CommunicationDirection == COMMUNICATION_POST_RECEIVE &&
      ProcessorNumber != ParentGrid->ProcessorNumber && MyProcessorNumber == ProcessorNumber) {
    stage_copy_parent_gmf_receive(this, ParentGrid);
  }
#endif /* USE_MPI */

  // Step 2: Fetch parent GMF patch from another rank when needed and rebase ParentOffset
  // and ParentDim onto the received sub-volume.

  Real *direct_parent_gmf = NULL;
  if (ProcessorNumber != ParentGrid->ProcessorNumber) {
#ifdef USE_MPI
    if (CommunicationDirection == COMMUNICATION_RECEIVE) {
      direct_parent_gmf = static_cast<Real *>(enzo::mpi::ExchangeContext::current_receive_buffer());
    } else
#endif
    {
      ParentGrid->CommunicationSendRegion(ParentGrid, ProcessorNumber, GRAVITATING_MASS_FIELD,
                                          NEW_ONLY, ParentStartIndex, ParentTempDim);
      if (CommunicationDirection == COMMUNICATION_POST_RECEIVE ||
          CommunicationDirection == COMMUNICATION_SEND)
        return SUCCESS;
    }
    for (dim = 0; dim < GridRank; dim++) {
      ParentOffset[dim] -= Refinement[dim] * ParentStartIndex[dim];
      ParentDim[dim] = ParentTempDim[dim];
    }
  }

  /* Return if this is not our concern. */

  if (ProcessorNumber != MyProcessorNumber)
    return SUCCESS;

  Real *ParentGMF =
      (direct_parent_gmf != NULL) ? direct_parent_gmf : ParentGrid->GravitatingMassField;

  /* Interpolate (linear interpolation) */

#define NO_INTERPOLATE_LINEAR

#ifdef INTERPOLATE_LINEAR

  FORTRAN_NAME(prolong)(ParentGMF, GravitatingMassField, &GridRank, ParentDim, ParentDim + 1,
                        ParentDim + 2, GravitatingMassFieldDimension,
                        GravitatingMassFieldDimension + 1, GravitatingMassFieldDimension + 2,
                        ParentOffset, ParentOffset + 1, ParentOffset + 2, Refinement,
                        Refinement + 1, Refinement + 2);

#else /* INTERPOLATE_LINEAR */

  /* Interpolate (nearest neighbour) */

  if (ParentGMF == NULL)
    ENZO_FAIL("NO GMF in PARENT");

  // Step 3: Fused nearest-neighbor boundary fill, comoving +1.0 offset, interior zeroing.
  const int gdim0 = GravitatingMassFieldDimension[0];
  const int gdim1 = GravitatingMassFieldDimension[1];
  const int gdim2 = GravitatingMassFieldDimension[2];
  const int pdim0 = ParentDim[0];
  const int pdim1 = ParentDim[1];
  const int ex0 = SubGridExtra[0];
  const int ex1 = SubGridExtra[1];
  const int ex2 = SubGridExtra[2];
  const int ex0_hi = gdim0 - ex0;
  const int ex1_hi = gdim1 - ex1;
  const int ex2_hi = gdim2 - ex2;
  const Real comov_off = ComovingCoordinates ? Real(1.0) : Real(0.0);
  [[maybe_unused]] const int inner_nt = enzo_omp::inner_threads();

  // GPU path: stage remote parent slab via device_pool if non-UM, then fill via 1D kernel.
  if (enzo::target::gpu_active()) {
    this->RequireOnDevice(enzo::target::kGravMass, enzo::target::AccessMode::kWriteOverwrite);
    Real *d_dst = this->GetDeviceGravitatingMassField();
    const Real *d_src = nullptr;
    Real *d_tmp_parent = nullptr;
    std::size_t tmp_bytes = 0;
    if (direct_parent_gmf != NULL) {
      tmp_bytes =
          static_cast<std::size_t>(ParentDim[0]) * ParentDim[1] * ParentDim[2] * sizeof(Real);
      if (enzo::target::unified_memory_compiled()) {
        d_src = direct_parent_gmf;
      } else {
        d_tmp_parent = static_cast<Real *>(enzo::device_pool::alloc_device_slab(tmp_bytes));
        enzo::device_pool::memcpy_h2d(d_tmp_parent, direct_parent_gmf, tmp_bytes, 0,
                                      enzo::target::FieldGroupIndex::kGravMass);
        d_src = d_tmp_parent;
      }
    } else {
      ParentGrid->RequireOnDevice(enzo::target::kGravMass, enzo::target::AccessMode::kReadOnly);
      d_src = ParentGrid->GetDeviceGravitatingMassField();
    }
    // Fused 1D kernel zeroes the interior cube and copies parent GMF + offset outside.
    const int po0 = ParentOffset[0];
    const int po1 = ParentOffset[1];
    const int po2 = ParentOffset[2];
    const int r0 = (GridRank > 0) ? Refinement[0] : 1;
    const int r1 = (GridRank > 1) ? Refinement[1] : 1;
    const int r2 = (GridRank > 2) ? Refinement[2] : 1;
    const int gplane = gdim0 * gdim1;
    const int total = gplane * gdim2;
    enzo::exec::ExecPolicy pol;
    pol.allow_gpu = true;
    enzo::exec::parallel_for_1d(total, pol, [=](int idx) {
      const int k = idx / gplane;
      const int rem = idx - k * gplane;
      const int j = rem / gdim0;
      const int i = rem - j * gdim0;
      if (k >= ex2 && k < ex2_hi && j >= ex1 && j < ex1_hi && i >= ex0 && i < ex0_hi) {
        d_dst[idx] = Real(0.0);
      } else {
        const int kp = (k + po2) / r2;
        const int jp = (j + po1) / r1;
        const int ip = (i + po0) / r0;
        const std::size_t pidx =
            (static_cast<std::size_t>(kp) * pdim1 + static_cast<std::size_t>(jp)) * pdim0 +
            static_cast<std::size_t>(ip);
        d_dst[idx] = d_src[pidx] + comov_off;
      }
    });
    if (d_tmp_parent != nullptr) {
      enzo::device_pool::free_device_slab(d_tmp_parent, tmp_bytes);
    }
  } else {
    // Host OpenMP path: split interior rows along i to skip per-cell bounds checks.
#ifdef _OPENMP
#pragma omp parallel for collapse(2) if (inner_nt > 1 && size >= 32768) num_threads(inner_nt) \
    schedule(static)
#endif
    for (int k = 0; k < gdim2; k++) {
      for (int j = 0; j < gdim1; j++) {
        const int kparent = enzo::nint((k + ParentOffset[2]) / Refinement[2]);
        const int jparent = enzo::nint((j + ParentOffset[1]) / Refinement[1]);
        const int parentindex = (kparent * pdim1 + jparent) * pdim0;
        const int gbase = (k * gdim1 + j) * gdim0;
        const bool interior_kj = (k >= ex2 && k < ex2_hi && j >= ex1 && j < ex1_hi);
        if (!interior_kj) {
          for (int i = 0; i < gdim0; i++) {
            const int iparent = enzo::nint((i + ParentOffset[0]) / Refinement[0]);
            GravitatingMassField[gbase + i] = ParentGMF[parentindex + iparent] + comov_off;
          }
        } else {
          for (int i = 0; i < ex0; i++) {
            const int iparent = enzo::nint((i + ParentOffset[0]) / Refinement[0]);
            GravitatingMassField[gbase + i] = ParentGMF[parentindex + iparent] + comov_off;
          }
          for (int i = ex0; i < ex0_hi; i++) {
            GravitatingMassField[gbase + i] = Real(0.0);
          }
          for (int i = ex0_hi; i < gdim0; i++) {
            const int iparent = enzo::nint((i + ParentOffset[0]) / Refinement[0]);
            GravitatingMassField[gbase + i] = ParentGMF[parentindex + iparent] + comov_off;
          }
        }
      }
    }
  }

#endif /* INTERPOLATE_LINEAR */

  // Step 4: Free non-ExchangeContext temporary copy of a remote parent's GMF
  // (direct_parent_gmf is owned and freed by ExchangeContext after callback completes).
  if (direct_parent_gmf == NULL && MyProcessorNumber != ParentGrid->ProcessorNumber) {
    delete[] ParentGrid->GravitatingMassField;
    ParentGrid->GravitatingMassField = NULL;
  }

#ifdef INTERPOLATE_LINEAR
  if (ComovingCoordinates)
    for (int i = 0; i < size; i++)
      GravitatingMassField[i] += 1.0;

  for (int k = SubGridExtra[2]; k < GravitatingMassFieldDimension[2] - SubGridExtra[2]; k++)
    for (int j = SubGridExtra[1]; j < GravitatingMassFieldDimension[1] - SubGridExtra[1]; j++) {
      int gravityindex =
          (k * GravitatingMassFieldDimension[1] + j) * GravitatingMassFieldDimension[0] +
          SubGridExtra[0];
      for (int i = SubGridExtra[0]; i < GravitatingMassFieldDimension[0] - SubGridExtra[0];
           i++, gravityindex++)
        GravitatingMassField[gravityindex] = 0;
    }
#endif

  return SUCCESS;
}
