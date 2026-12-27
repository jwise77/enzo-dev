/***********************************************************************
/
/  GRID CLASS (PREPARE FIRST GUESS TO GRAVITATIONAL POTENTIAL)
/
/  written by: Greg Bryan
/  date:       January, 1998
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

#define NO_SPLINE

/* function prototypes */

#ifdef SPLINE

extern "C" void FORTRAN_NAME(int_spline)(Real *source, Real *dest, int *ndim, int *sdim1,
                                         int *sdim2, int *sdim3, int *ddim1, int *ddim2, int *ddim3,
                                         int *start1, int *start2, int *start3, int *refine1,
                                         int *refine2, int *refine3, Real *temp1, Real *temp2);
#else  /* SPLINE */

extern "C" void FORTRAN_NAME(prolong)(Real *source, Real *dest, int *ndim, int *sdim1, int *sdim2,
                                      int *sdim3, int *ddim1, int *ddim2, int *ddim3, int *start1,
                                      int *start2, int *start3, int *refine1, int *refine2,
                                      int *refine3);
#endif /* SPLINE */

#ifdef USE_MPI
namespace {
// Out-of-line helper so Clang 19 OpenMP offload keeps GPU lambda ordinals stable.
void stage_prepare_potential_receive(grid *self, grid *parent_grid) {
  enzo::mpi::stage_grid_receive(self, parent_grid, 7, /*parallel_safe=*/true, /*g2_readonly=*/true,
                                [self, parent_grid](fluxes **[], int[], TopGridData *) -> int {
                                  return self->PreparePotentialField(parent_grid);
                                });
}
}  // namespace
#endif /* USE_MPI */

// Purpose:
//   Prepares the initial guess for this grid's PotentialField on the GravitatingMassField mesh
//   by prolongating the coarser ParentGrid->PotentialField prior to the gravity solve.
//
// Discretization & Interpolation:
//   Maps this grid's GravitatingMassField bounding box into ParentGrid's index space
//   (ParentOffset, ParentStartIndex, ParentTempDim) with a 1-cell parent halo. By default
//   (#ifndef SPLINE), performs 3D cell-centered trilinear prolongation with parent coordinates
//   clamped to [0.5001, sdim - 0.5001]; falls back to Fortran prolong for GridRank < 3 or
//   int_spline when #ifdef SPLINE is enabled.
//
// Algorithm Steps:
//   Step 1: Validate ParentGrid, check communication-phase early exit, and allocate the local
//           PotentialField slab when owned on this rank.
//   Step 2: Compute parent-grid overlap indices and exchange off-processor parent potential
//           data via MPI (stage_prepare_potential_receive / CommunicationSendRegion).
//   Step 3: Prolongate ParentPot onto PotentialField via int_spline, the 3D GPU kernel, the 3D
//           OpenMP CPU loop, or Fortran prolong.
//   Step 4: Emit optional debug diagnostics and free temporary off-processor parent potential
//           storage not owned by ExchangeContext.
//
// MPI / OpenMP / GPU Residency & Invariants:
//   Participates in Enzo's multi-phase receive-post/send/receive MPI protocol via
//   CommunicationDirection. In 3D GPU mode, stages off-processor host buffers via unified
//   memory or enzo::device_pool::alloc_device_slab + memcpy_h2d, reads ParentGrid device
//   potential directly when co-resident, and writes PotentialField on device (kWriteOverwrite).
int grid::PreparePotentialField(grid *ParentGrid) {
  // Step 1: Validate ParentGrid, honor MPI phase early-exit, and allocate PotentialField slab.
  if (ParentGrid == NULL)
    ENZO_FAIL("Undefined ParentGrid!\n");

  if (this->CommunicationMethodShouldExit(ParentGrid))
    return SUCCESS;

  int dim, size = 1;
  for (dim = 0; dim < GridRank; dim++)
    size *= GravitatingMassFieldDimension[dim];

  // Only allocated outside COMMUNICATION_POST_RECEIVE; CommunicationMethodShouldExit() handles
  // non-send modes when both grids reside on the same rank.
  if (MyProcessorNumber == ProcessorNumber &&
      CommunicationDirection != COMMUNICATION_POST_RECEIVE) {
    if (PotentialField == NULL)
      this->AllocatePotentialSlab(size, false);
  }

  // Step 2: Compute parent-grid overlap bounds and exchange off-rank parent potential data.
  int ParentOffset[MAX_DIMENSION], ParentStartIndex[MAX_DIMENSION], ParentTempDim[MAX_DIMENSION],
      Refinement[MAX_DIMENSION], ParentDim[MAX_DIMENSION];

  /* Compute refinement factors. */

  ParentGrid->ComputeRefinementFactors(this, Refinement);

  /* Set unused dims to zero. */

  for (dim = GridRank; dim < MAX_DIMENSION; dim++) {
    ParentOffset[dim] = ParentStartIndex[dim] = 0;
    ParentTempDim[dim] = ParentDim[dim] = 1;
  }

  /* Compute the ParentOffset (in grid units) and ParentStartIndex and
     the region dim (in parent units). */

  for (dim = 0; dim < GridRank; dim++) {
    const FLOAT gm_dx = (CellWidth[dim] != NULL) ? CellWidth[dim][0] : GravitatingMassFieldCellSize;
    ParentOffset[dim] = enzo::nint(
        (GravitatingMassFieldLeftEdge[dim] - ParentGrid->GravitatingMassFieldLeftEdge[dim]) /
        gm_dx);
    ParentStartIndex[dim] = ParentOffset[dim] / Refinement[dim] - 1;
    ParentTempDim[dim] =
        (ParentOffset[dim] + GravitatingMassFieldDimension[dim] - 1) / Refinement[dim] -
        ParentStartIndex[dim] + 3;
    ParentDim[dim] = ParentGrid->GravitatingMassFieldDimension[dim];
    if (ParentStartIndex[dim] < 0 || ParentStartIndex[dim] + ParentTempDim[dim] > ParentDim[dim]) {
      ENZO_VFAIL("ParentStartIndex[{}] = {} ParentTempDim = {}({}).\n", dim, ParentStartIndex[dim],
                 ParentTempDim[dim], ParentDim[dim])
    }
  }

  /* If posting a receive, then record details of call. */

#ifdef USE_MPI
  if (CommunicationDirection == COMMUNICATION_POST_RECEIVE &&
      ProcessorNumber != ParentGrid->ProcessorNumber && MyProcessorNumber == ProcessorNumber) {
    stage_prepare_potential_receive(this, ParentGrid);
  }
#endif /* USE_MPI */

  /* Copy data from other processor if needed (modify ParentDim and
     ParentStartIndex to reflect the fact that we are only coping part of
     the grid. */

  Real *direct_parent_pot = NULL;
  if (ProcessorNumber != ParentGrid->ProcessorNumber) {
#ifdef USE_MPI
    if (CommunicationDirection == COMMUNICATION_RECEIVE) {
      direct_parent_pot = static_cast<Real *>(enzo::mpi::ExchangeContext::current_receive_buffer());
    } else
#endif
    {
      ParentGrid->CommunicationSendRegion(ParentGrid, ProcessorNumber, POTENTIAL_FIELD, NEW_ONLY,
                                          ParentStartIndex, ParentTempDim);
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

  Real *ParentPot = (direct_parent_pot != NULL) ? direct_parent_pot : ParentGrid->PotentialField;

  // Step 3: Prolongate ParentPot onto PotentialField on GPU, OpenMP CPU, or Fortran.
#ifdef SPLINE

  int size1 =
      GravitatingMassFieldDimension[0] * (GravitatingMassFieldDimension[1] / Refinement[1] + 2);
  int size2 = GravitatingMassFieldDimension[0] * GravitatingMassFieldDimension[1] *
              (GravitatingMassFieldDimension[2] / Refinement[2] + 2);
  Real *Temp1 = new Real[size1];
  Real *Temp2 = new Real[size2];

  FORTRAN_NAME(int_spline)(ParentPot, PotentialField, &GridRank, ParentDim, ParentDim + 1,
                           ParentDim + 2, GravitatingMassFieldDimension,
                           GravitatingMassFieldDimension + 1, GravitatingMassFieldDimension + 2,
                           ParentOffset, ParentOffset + 1, ParentOffset + 2, Refinement,
                           Refinement + 1, Refinement + 2, Temp1, Temp2);

  delete[] Temp1;
  delete[] Temp2;

#else /* SPLINE */

  [[maybe_unused]] const int inner_nt = enzo_omp::inner_threads();
  if (GridRank == 3 && enzo::target::gpu_active()) {
    this->EnsurePotentialSlab(size, false);
    this->RequireOnDevice(enzo::target::kPotential, enzo::target::AccessMode::kWriteOverwrite);
    Real *d_dst = this->GetDevicePotentialField();
    const Real *d_src = nullptr;
    Real *d_tmp_parent = nullptr;
    std::size_t tmp_bytes = 0;
    // Stage received MPI parent buffer onto device (or reuse unified memory / co-resident slab).
    if (direct_parent_pot != NULL) {
      tmp_bytes =
          static_cast<std::size_t>(ParentDim[0]) * ParentDim[1] * ParentDim[2] * sizeof(Real);
      if (enzo::target::unified_memory_compiled()) {
        d_src = direct_parent_pot;
      } else {
        d_tmp_parent = static_cast<Real *>(enzo::device_pool::alloc_device_slab(tmp_bytes));
        enzo::device_pool::memcpy_h2d(d_tmp_parent, direct_parent_pot, tmp_bytes, 0,
                                      enzo::target::FieldGroupIndex::kPotential);
        d_src = d_tmp_parent;
      }
    } else {
      ParentGrid->RequireOnDevice(enzo::target::kPotential, enzo::target::AccessMode::kReadOnly);
      d_src = ParentGrid->GetDevicePotentialField();
    }

    // Precompute reciprocal refinement factors and clamp bounds [0.5001, sdim - 0.5001].
    const int ddim1 = GravitatingMassFieldDimension[0];
    const int ddim2 = GravitatingMassFieldDimension[1];
    const int sdim1 = ParentDim[0];
    const int sdim2 = ParentDim[1];
    const int sdim3 = ParentDim[2];
    const int start1 = ParentOffset[0];
    const int start2 = ParentOffset[1];
    const int start3 = ParentOffset[2];
    const Real fact1 = Real(1.0) / Real(Refinement[0]);
    const Real fact2 = Real(1.0) / Real(Refinement[1]);
    const Real fact3 = Real(1.0) / Real(Refinement[2]);
    const Real half = Real(0.5001);
    const Real edge1 = Real(sdim1) - half;
    const Real edge2 = Real(sdim2) - half;
    const Real edge3 = Real(sdim3) - half;
    const int sstride = sdim1 * sdim2;
    const int dplane = ddim1 * ddim2;
    enzo::exec::ExecPolicy pol;
    pol.allow_gpu = true;
    // Map flat child index idx -> clamped parent cell-center coords and trilinearly interpolate.
    enzo::exec::parallel_for_1d(size, pol, [=](int idx) {
      const int k0 = idx / dplane;
      const int rem = idx - k0 * dplane;
      const int j0 = rem / ddim1;
      const int i0 = rem - j0 * ddim1;
      const int k = k0 + 1, j = j0 + 1, i = i0 + 1;

      const Real z = enzo::min(enzo::max((Real(k + start3) - Real(0.5)) * fact3, half), edge3);
      const int k1 = static_cast<int>(z + Real(0.5)) - 1;
      const Real dz = Real(k1 + 1) + Real(0.5) - z;
      const Real om_dz = Real(1.0) - dz;

      const Real y = enzo::min(enzo::max((Real(j + start2) - Real(0.5)) * fact2, half), edge2);
      const int j1 = static_cast<int>(y + Real(0.5)) - 1;
      const Real dy = Real(j1 + 1) + Real(0.5) - y;
      const Real om_dy = Real(1.0) - dy;

      const Real x = enzo::min(enzo::max((Real(i + start1) - Real(0.5)) * fact1, half), edge1);
      const int i1 = static_cast<int>(x + Real(0.5)) - 1;
      const Real dx = Real(i1 + 1) + Real(0.5) - x;
      const Real om_dx = Real(1.0) - dx;

      // Blend the 8 surrounding parent potential values with y-z face weights w00..w11.
      const Real w00 = dy * dz;
      const Real w01 = om_dy * dz;
      const Real w10 = dy * om_dz;
      const Real w11 = om_dy * om_dz;
      const std::size_t s00 = static_cast<std::size_t>(k1) * sstride +
                              static_cast<std::size_t>(j1) * sdim1 + static_cast<std::size_t>(i1);
      const std::size_t s01 = s00 + sdim1;
      const std::size_t s10 = s00 + sstride;
      const std::size_t s11 = s10 + sdim1;
      d_dst[idx] = (d_src[s00] * dx + d_src[s00 + 1] * om_dx) * w00 +
                   (d_src[s01] * dx + d_src[s01 + 1] * om_dx) * w01 +
                   (d_src[s10] * dx + d_src[s10 + 1] * om_dx) * w10 +
                   (d_src[s11] * dx + d_src[s11 + 1] * om_dx) * w11;
    });
    if (d_tmp_parent != nullptr) {
      enzo::device_pool::free_device_slab(d_tmp_parent, tmp_bytes);
    }
  } else if (GridRank == 3) {
    // Host OpenMP path for 3D trilinear prolongation matching the GPU kernel above.
    const int ddim1 = GravitatingMassFieldDimension[0];
    const int ddim2 = GravitatingMassFieldDimension[1];
    const int ddim3 = GravitatingMassFieldDimension[2];
    const int sdim1 = ParentDim[0];
    const int sdim2 = ParentDim[1];
    const int sdim3 = ParentDim[2];
    const int start1 = ParentOffset[0];
    const int start2 = ParentOffset[1];
    const int start3 = ParentOffset[2];
    const Real fact1 = Real(1.0) / Real(Refinement[0]);
    const Real fact2 = Real(1.0) / Real(Refinement[1]);
    const Real fact3 = Real(1.0) / Real(Refinement[2]);
    const Real half = Real(0.5001);
    const Real edge1 = Real(sdim1) - half;
    const Real edge2 = Real(sdim2) - half;
    const Real edge3 = Real(sdim3) - half;
    const int sstride = sdim1 * sdim2;
#ifdef _OPENMP
#pragma omp parallel for collapse(2) if (inner_nt > 1 && size >= 32768) num_threads(inner_nt) \
    schedule(static)
#endif
    for (int k = 1; k <= ddim3; k++) {
      for (int j = 1; j <= ddim2; j++) {
        // Precompute parent k1/j1 indices and y-z weights once per (j, k) pencil.
        Real z = (Real(k + start3) - Real(0.5)) * fact3;
        if (z < half)
          z = half;
        if (z > edge3)
          z = edge3;
        const int k1 = static_cast<int>(z + Real(0.5)) - 1;
        const Real dz = Real(k1 + 1) + Real(0.5) - z;
        const Real om_dz = Real(1.0) - dz;

        Real y = (Real(j + start2) - Real(0.5)) * fact2;
        if (y < half)
          y = half;
        if (y > edge2)
          y = edge2;
        const int j1 = static_cast<int>(y + Real(0.5)) - 1;
        const Real dy = Real(j1 + 1) + Real(0.5) - y;
        const Real om_dy = Real(1.0) - dy;

        const Real w00 = dy * dz;
        const Real w01 = om_dy * dz;
        const Real w10 = dy * om_dz;
        const Real w11 = om_dy * om_dz;

        // Hoist the 4 parent pencil pointers and stream along contiguous x cells.
        const Real *s00 = ParentPot + k1 * sstride + j1 * sdim1;
        const Real *s01 = s00 + sdim1;
        const Real *s10 = s00 + sstride;
        const Real *s11 = s10 + sdim1;
        Real *dst = PotentialField + ((k - 1) * ddim2 + (j - 1)) * ddim1;

        for (int i = 1; i <= ddim1; i++) {
          Real x = (Real(i + start1) - Real(0.5)) * fact1;
          if (x < half)
            x = half;
          if (x > edge1)
            x = edge1;
          const int i1 = static_cast<int>(x + Real(0.5)) - 1;
          const Real dx = Real(i1 + 1) + Real(0.5) - x;
          const Real om_dx = Real(1.0) - dx;
          dst[i - 1] = (s00[i1] * dx + s00[i1 + 1] * om_dx) * w00 +
                       (s01[i1] * dx + s01[i1 + 1] * om_dx) * w01 +
                       (s10[i1] * dx + s10[i1 + 1] * om_dx) * w10 +
                       (s11[i1] * dx + s11[i1 + 1] * om_dx) * w11;
        }
      }
    }
  } else {
    // 1D/2D fallback uses the Fortran prolong kernel.
    FORTRAN_NAME(prolong)(ParentPot, PotentialField, &GridRank, ParentDim, ParentDim + 1,
                          ParentDim + 2, GravitatingMassFieldDimension,
                          GravitatingMassFieldDimension + 1, GravitatingMassFieldDimension + 2,
                          ParentOffset, ParentOffset + 1, ParentOffset + 2, Refinement,
                          Refinement + 1, Refinement + 2);
  }

#endif /* SPLINE */

  // Step 4: Emit optional debug diagnostics and free non-ExchangeContext off-rank parent data.
#ifdef POTENTIALDEBUGOUTPUT
  for (int i = 0; i < GridDimension[0] + 6; i++) {
    int igrid = GRIDINDEX_NOGHOST(i, (6 + GridDimension[0]) / 2, (6 + GridDimension[0]) / 2);
    int igrid2 = (18 * (*(ParentDim + 1)) + 18) * (*ParentDim) + i;
    enzo::print("i: {} \tParent {:g}  \t Sub {:g}\n", i, ParentPot[igrid2], PotentialField[igrid]);
  }

  Real maxPot = -1e30, minPot = 1e30;
  for (int i = 0; i < size; i++) {
    maxPot = enzo::max(maxPot, PotentialField[i]);
    minPot = enzo::min(minPot, PotentialField[i]);
  }
  if (debug1)
    enzo::print("PreparePotential: Potential minimum: {:g} \t maximum: {:g}\n", minPot, maxPot);
#endif

  // direct_parent_pot is owned and freed by ExchangeContext after callback completes.
  if (direct_parent_pot == NULL && MyProcessorNumber != ParentGrid->ProcessorNumber) {
    delete[] ParentGrid->PotentialField;
    ParentGrid->PotentialField = NULL;
  }

  return SUCCESS;
}
