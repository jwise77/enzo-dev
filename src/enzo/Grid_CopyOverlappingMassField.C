/***********************************************************************
/
/  GRID CLASS (COPY OVERLAPPING MASSFIELD TO TARGET OTHER GRID)
/
/  written by: Greg Bryan
/  date:       May, 1995
/  modified1:
/
/  PURPOSE:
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
#include "EnzoTarget.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "communication.h"
#include "mpi/EnzoMpiExchange.h"

#ifdef USE_MPI
namespace {
// Out-of-line helper so Clang 19 OpenMP offload keeps GPU lambda ordinals stable.
void stage_copy_overlapping_mass_receive(grid *self, grid *other_grid,
                                         FLOAT edge_offset[MAX_DIMENSION], int rank) {
  enzo::mpi::stage_grid_edge_offset_receive(
      self, other_grid, edge_offset, rank, 8,
      /*parallel_safe=*/true, /*g2_readonly=*/false,
      [](grid *s, grid *o, FLOAT eo[MAX_DIMENSION]) { return s->CopyOverlappingMassField(o, eo); });
}
}  // namespace
#endif /* USE_MPI */

// Copy the overlapping region of OtherGrid's GravitatingMassField into this grid's
// GravitatingMassField, accounting for periodic shifts via EdgeOffset (code length units).
//
// Role: Exchanges gravitating mass density (code mass/volume) across sibling or shifted
// periodic subgrids when assembling the potential source field on an AMR level.
//
// Steps:
//   1. Return early if non-local and intersect this grid's shifted mass box with OtherGrid.
//   2. Convert the physical overlap into GravitatingMassField cell index ranges.
//   3. Stage MPI receive metadata and call CommunicationSendRegion for off-rank OtherGrid.
//   4. Copy the 3D overlap slice on GPU or CPU and release temporary remote OtherGrid fields.
//
// Preconditions: On GPU runs, this grid's kGravMass is staged kReadWrite on device; same-rank
// OtherGrid is staged kReadOnly on device, while cross-rank data arrives on host and is freed.
int grid::CopyOverlappingMassField(grid *OtherGrid, FLOAT EdgeOffset[MAX_DIMENSION]) {
  // Step 1: Check rank involvement, verify OtherGrid, and test physical overlap.
  if (MyProcessorNumber != ProcessorNumber && MyProcessorNumber != OtherGrid->ProcessorNumber)
    return SUCCESS;

  if (OtherGrid == NULL) {
    ENZO_FAIL("Grid_CopyOverlappingMassField: NULL OtherGrid!\n");
  }

  this->DebugCheck("CopyOverlappingMassField");

  /* declarations */

  int i, j, k, dim, thisindex, otherindex;
  FLOAT Left[MAX_DIMENSION], Right[MAX_DIMENSION];

  /* Do a quick check to see if there is any overlap. */

  for (dim = 0; dim < GridRank; dim++) {
    Left[dim] = enzo::max(GravitatingMassFieldLeftEdge[dim] + EdgeOffset[dim],
                          OtherGrid->GridLeftEdge[dim]);

    Right[dim] = enzo::min(GravitatingMassFieldLeftEdge[dim] + EdgeOffset[dim] +
                               GravitatingMassFieldCellSize * GravitatingMassFieldDimension[dim],
                           OtherGrid->GridRightEdge[dim]);

    if (Left[dim] >= Right[dim])
      return SUCCESS;
  }

  // Step 2: Convert physical overlap bounds into cell index ranges on both grids.

  int Start[MAX_DIMENSION], End[MAX_DIMENSION], StartOther[MAX_DIMENSION];
  int ThisDim[MAX_DIMENSION], OtherDim[MAX_DIMENSION], Dim[MAX_DIMENSION];

  /* compute start and stop indicies of overlapping region for both this
     grid and the Other grid. */

  for (dim = 0; dim < MAX_DIMENSION; dim++) {
    Start[dim] = End[dim] = StartOther[dim] = 0;
    ThisDim[dim] = OtherDim[dim] = 1;
  }

  for (dim = 0; dim < GridRank; dim++) {
    /* Convert Left/Right to index positions in this grid. */

    Start[dim] = enzo::nint((Left[dim] - (GravitatingMassFieldLeftEdge[dim] + EdgeOffset[dim])) /
                            GravitatingMassFieldCellSize);
    End[dim] = enzo::nint((Right[dim] - (GravitatingMassFieldLeftEdge[dim] + EdgeOffset[dim])) /
                          GravitatingMassFieldCellSize) -
               1;

    if (End[dim] - Start[dim] < 0)
      return SUCCESS;

    /* Compute index positions in the other grid. */

    StartOther[dim] = enzo::nint((Left[dim] - OtherGrid->GravitatingMassFieldLeftEdge[dim]) /
                                 OtherGrid->GravitatingMassFieldCellSize);

    /* copy dimensions into temporary space */

    ThisDim[dim] = GravitatingMassFieldDimension[dim];
    OtherDim[dim] = OtherGrid->GravitatingMassFieldDimension[dim];
  }

  /* Calculate dimensions */

  for (dim = 0; dim < MAX_DIMENSION; dim++)
    Dim[dim] = End[dim] - Start[dim] + 1;

  // Step 3: Stage MPI receive callback and transfer remote GravitatingMassField slice.

#ifdef USE_MPI
  if (CommunicationDirection == COMMUNICATION_POST_RECEIVE &&
      ProcessorNumber != OtherGrid->ProcessorNumber && MyProcessorNumber == ProcessorNumber) {
    stage_copy_overlapping_mass_receive(this, OtherGrid, EdgeOffset, GridRank);
  }
#endif /* USE_MPI */

  /* Copy data from other processor if needed (modify ParentDim and
     ParentStartIndex to reflect the fact that we are only coping part of
     the grid. */

  if (ProcessorNumber != OtherGrid->ProcessorNumber) {
    OtherGrid->CommunicationSendRegion(OtherGrid, ProcessorNumber, GRAVITATING_MASS_FIELD, NEW_ONLY,
                                       StartOther, Dim);
    if (CommunicationDirection == COMMUNICATION_POST_RECEIVE ||
        CommunicationDirection == COMMUNICATION_SEND)
      return SUCCESS;
    for (dim = 0; dim < GridRank; dim++) {
      OtherDim[dim] = Dim[dim];
      StartOther[dim] = 0;
    }
  }

  /* Return if this is not our concern. */

  if (ProcessorNumber != MyProcessorNumber)
    return SUCCESS;

  // Step 4: Copy overlapping GravitatingMassField slice via GPU kernel or CPU loop.

  if (enzo::target::gpu_active()) {
    this->RequireOnDevice(enzo::target::kGravMass, enzo::target::AccessMode::kReadWrite);
    Real *d_dst = this->GetDeviceGravitatingMassField();
    const Real *d_src = nullptr;
    Real *d_tmp_other = nullptr;
    std::size_t tmp_bytes = 0;
    // Resolve device source pointer: direct on-rank slab, unified pointer, or H2D staging.
    if (ProcessorNumber == OtherGrid->ProcessorNumber) {
      OtherGrid->RequireOnDevice(enzo::target::kGravMass, enzo::target::AccessMode::kReadOnly);
      d_src = OtherGrid->GetDeviceGravitatingMassField();
    } else {
      tmp_bytes = static_cast<std::size_t>(OtherDim[0]) * OtherDim[1] * OtherDim[2] * sizeof(Real);
      if (enzo::target::unified_memory_compiled()) {
        d_src = OtherGrid->GravitatingMassField;
      } else {
        d_tmp_other = static_cast<Real *>(enzo::device_pool::alloc_device_slab(tmp_bytes));
        enzo::device_pool::memcpy_h2d(d_tmp_other, OtherGrid->GravitatingMassField, tmp_bytes, 0,
                                      enzo::target::FieldGroupIndex::kGravMass);
        d_src = d_tmp_other;
      }
    }
    // Launch flattened 1D-index kernel across the 3D Dim overlap slice.
    const int d0 = Dim[0], d1 = Dim[1], d2 = Dim[2];
    const int s0 = Start[0], s1 = Start[1], s2 = Start[2];
    const int so0 = StartOther[0], so1 = StartOther[1], so2 = StartOther[2];
    const int td0 = ThisDim[0], td1 = ThisDim[1];
    const int od0 = OtherDim[0], od1 = OtherDim[1];
    const int plane = d0 * d1;
    const int total = plane * d2;
    enzo::exec::ExecPolicy pol;
    pol.allow_gpu = true;
    enzo::exec::parallel_for_1d(total, pol, [=](int idx) {
      const int kk = idx / plane;
      const int rem = idx - kk * plane;
      const int jj = rem / d0;
      const int ii = rem - jj * d0;
      const std::size_t tidx =
          (static_cast<std::size_t>(kk + s2) * td1 + static_cast<std::size_t>(jj + s1)) * td0 +
          static_cast<std::size_t>(ii + s0);
      const std::size_t oidx =
          (static_cast<std::size_t>(kk + so2) * od1 + static_cast<std::size_t>(jj + so1)) * od0 +
          static_cast<std::size_t>(ii + so0);
      d_dst[tidx] = d_src[oidx];
    });
    if (d_tmp_other != nullptr) {
      enzo::device_pool::free_device_slab(d_tmp_other, tmp_bytes);
    }
  } else {
    // CPU fallback: copy contiguous x-pencils across the 3D overlap box.
    for (k = 0; k < Dim[2]; k++)
      for (j = 0; j < Dim[1]; j++) {
        thisindex = ((k + Start[2]) * ThisDim[1] + (j + Start[1])) * ThisDim[0] + (0 + Start[0]);
        otherindex = ((k + StartOther[2]) * OtherDim[1] + (j + StartOther[1])) * OtherDim[0] +
                     (0 + StartOther[0]);
        for (i = 0; i < Dim[0]; i++, thisindex++, otherindex++)
          GravitatingMassField[thisindex] = OtherGrid->GravitatingMassField[otherindex];
      }
  }

  /* Clean up if we have transfered data. */

  if (MyProcessorNumber != OtherGrid->ProcessorNumber)

    OtherGrid->DeleteAllFields();

  return SUCCESS;
}
