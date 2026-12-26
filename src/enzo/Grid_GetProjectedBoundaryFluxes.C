/***********************************************************************
/
/  GRID CLASS: PROJECT (DOWNSAMPLE) THIS GRIDS FLUXES BY GIVEN REFINEMENT
/
/  written by: Greg Bryan
/  date:       November, 1994
/  modified1: David Collins, 2005
/              Updated algebra so Cosmological Expansion is also
/              conservative.  This fix also came with fixes to euler.src and
/              Grid_GetProjectedBoundaryFluxes.C, so make sure you get those.
/
/  PURPOSE:
/
/  NOTE: This routine assumes that the fluxes structure and current grid
/        have the same baryon fields.
/
************************************************************************/

#ifdef USE_MPI
#include "mpi.h"
#endif /* USE_MPI */

#include <stdio.h>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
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

int CommunicationSendFluxes(fluxes *Fluxes, int ToProc, int NumberOfFields, int Rank);
int CommunicationReceiveFluxes(fluxes *Fluxes, int FromProc, int NumberOfFields, int Rank);
void DeleteFluxes(fluxes *Fluxes);

#ifdef USE_MPI
namespace {
// Stages an asynchronous MPI receive entry (call_type 11, parallel-safe) in
// ExchangeContext for deferred boundary flux projection and parent flux correction
// during COMMUNICATION_POST_RECEIVE when the child grid resides on a remote rank.
void stage_projected_flux_receive(grid *self, grid *parent_grid) {
  int igrid = -1, isubgrid = 0, subling = 0;
  enzo::mpi::ExchangeContext::global().get_staged_flux_args(igrid, isubgrid, subling);
  enzo::mpi::ReceiveMeta meta;
  meta.grid_one = self;
  meta.grid_two = parent_grid;
  meta.flux_parent_igrid = igrid;
  meta.depends_on = CommunicationReceiveCurrentDependsOn;
  meta.call_type = 11;
  meta.parallel_safe = true;
  meta.callback = [self, parent_grid, igrid, isubgrid, subling](fluxes **sfe[], int ns[],
                                                                TopGridData *md) -> int {
    fluxes LocalFluxRefined;
    InitializeFluxes(&LocalFluxRefined);
    if (self->GetProjectedBoundaryFluxes(parent_grid, LocalFluxRefined) == FAIL) {
      DeleteFluxes(&LocalFluxRefined);
      return FAIL;
    }
    const int rc = parent_grid->CorrectForRefinedFluxes(sfe[igrid][isubgrid], &LocalFluxRefined,
                                                        sfe[igrid][ns[igrid] - 1], subling, md);
    DeleteFluxes(&LocalFluxRefined);
    return rc;
  };
  enzo::mpi::ExchangeContext::global().stage_receive_meta(std::move(meta));
}
}  // namespace
#endif /* USE_MPI */

// Purpose & pipeline role:
//   Downsamples this subgrid's conservative BoundaryFluxes onto ParentGrid's
//   coarser face resolution in ProjectedFluxes and transfers or stages the
//   projected fluxes across MPI ranks for CorrectForRefinedFluxes.
//
// Discretization & units:
//   Maps global face index bounds by integer division using ParentGrid's
//   RefinementFactors and averages fine subface flux densities by
//   dArea = 1 / prod(RefinementFactors) so area-integrated fluxes match the
//   parent mesh. Runs on FluxDeviceSlab via parallel_for_1d when GPU offload is
//   active and FluxDeviceValid is set, or on host LeftFluxes/RightFluxes otherwise.
//
// Algorithm steps:
//   Step 1: Check communication exit guards, compute RefinementFactors, and
//           map ProjectedFluxes global face index bounds.
//   Step 2: Allocate ProjectedFluxes and downsample fine boundary fluxes on GPU
//           or host (skipped during COMMUNICATION_POST_RECEIVE).
//   Step 3: Stage deferred MPI receive metadata, receive remote ProjectedFluxes,
//           or send ProjectedFluxes to ParentGrid->ProcessorNumber and free it.
//
// Residency & invariants:
//   On the owning child rank, uses RequireFluxesOnDevice(kReadOnly) for GPU
//   projection or RequireFluxesOnHost(kReadOnly) for CPU projection; assumes
//   ProjectedFluxes shares this grid's NumberOfBaryonFields.
int grid::GetProjectedBoundaryFluxes(grid *ParentGrid, fluxes &ProjectedFluxes) {
  // Step 1: Exit early if unneeded; compute refinement factors and coarse face bounds.

  if (ParentGrid->CommunicationMethodShouldExit(this) || NumberOfBaryonFields == 0)
    return SUCCESS;

  /* Compute the subgrid's refinement factors (for step #19) */

  int RefinementFactors[MAX_DIMENSION];
  ParentGrid->ComputeRefinementFactors(this, RefinementFactors);

  int i, j, k, i1, j1, k1, dim, Dims[3], field;
  int ProjectedDims[MAX_DIMENSION];

  /* If the BoundaryFluxes structure doesn't exist yet, then create it. */

  if (BoundaryFluxes == NULL)
    this->PrepareBoundaryFluxes();

  /* fill out Flux indicies */

  for (dim = 0; dim < GridRank; dim++)
    for (i = 0; i < GridRank; i++) {
      ProjectedFluxes.LeftFluxStartGlobalIndex[dim][i] =
          BoundaryFluxes->LeftFluxStartGlobalIndex[dim][i] / RefinementFactors[i];
      ProjectedFluxes.LeftFluxEndGlobalIndex[dim][i] =
          BoundaryFluxes->LeftFluxEndGlobalIndex[dim][i] / RefinementFactors[i];
      ProjectedFluxes.RightFluxStartGlobalIndex[dim][i] =
          BoundaryFluxes->RightFluxStartGlobalIndex[dim][i] / RefinementFactors[i];
      ProjectedFluxes.RightFluxEndGlobalIndex[dim][i] =
          BoundaryFluxes->RightFluxEndGlobalIndex[dim][i] / RefinementFactors[i];
    }

  // Step 2: Allocate ProjectedFluxes and average fine fluxes onto coarse parent faces.
  if (CommunicationDirection != COMMUNICATION_POST_RECEIVE) {
    const bool local_child = (MyProcessorNumber == ProcessorNumber);
    const bool use_gpu_proj =
        (local_child && enzo::target::gpu_active() && BoundaryFluxes->FluxDeviceValid &&
         BoundaryFluxes->FluxDeviceSlab != nullptr);

    AllocateFluxesSlab(&ProjectedFluxes, GridRank, NumberOfBaryonFields, /*zero_init=*/true,
                       /*prefer_device=*/use_gpu_proj);

    if (use_gpu_proj && ProjectedFluxes.FluxDeviceSlab != nullptr) {
      RequireFluxesOnDevice(BoundaryFluxes, GridRank, NumberOfBaryonFields,
                            enzo::target::AccessMode::kReadOnly);
      const Real *d_src = BoundaryFluxes->FluxDeviceSlab;
      Real *d_dst = ProjectedFluxes.FluxDeviceSlab;
      const int nfields = NumberOfBaryonFields;
      const int rf0 = (GridRank > 0) ? RefinementFactors[0] : 1;
      const int rf1 = (GridRank > 1) ? RefinementFactors[1] : 1;
      const int rf2 = (GridRank > 2) ? RefinementFactors[2] : 1;
      const int total_ref = rf0 * rf1 * rf2;
      const Real dArea = Real(1.0) / static_cast<Real>(total_ref);
      enzo::exec::ExecPolicy pol;
      pol.allow_gpu = true;

      // Compute coarse face dimensions and slab strides for each active normal axis.
      for (dim = 0; dim < GridRank; dim++) {
        if (GridDimension[dim] <= 1) {
          continue;
        }
        Dims[0] = Dims[1] = Dims[2] = 1;
        for (i = 0; i < GridRank; i++) {
          Dims[i] = BoundaryFluxes->LeftFluxEndGlobalIndex[dim][i] -
                    BoundaryFluxes->LeftFluxStartGlobalIndex[dim][i] + 1;
        }
        for (i = 0; i < 3; i++) {
          ProjectedDims[i] = (i != dim) ? (Dims[i] / RefinementFactors[i]) : 1;
        }
        const int d0 = Dims[0];
        const int d1 = Dims[1];
        const int p0 = ProjectedDims[0];
        const int p1 = ProjectedDims[1];
        const int p2 = ProjectedDims[2];
        const int pface = p0 * p1 * p2;
        const std::size_t src_dim_off = BoundaryFluxes->FluxDimOffset[dim];
        const std::size_t src_face = static_cast<std::size_t>(BoundaryFluxes->FluxFaceSize[dim]);
        const std::size_t dst_dim_off = ProjectedFluxes.FluxDimOffset[dim];
        const std::size_t dst_face = static_cast<std::size_t>(ProjectedFluxes.FluxFaceSize[dim]);
        const int rx = (dim == 0) ? 1 : rf0;
        const int ry = (dim == 1) ? 1 : rf1;
        const int rz = (dim == 2) ? 1 : rf2;
        // Launch 1D device kernel averaging fine subface patches (2 sides x nfields).
        const int nwork = 2 * nfields * pface;
        enzo::exec::parallel_for_1d(nwork, pol, [=](int tid) {
          const int side_field = tid / pface;
          const int pidx = tid - side_field * pface;
          const int kk1 = pidx / (p0 * p1);
          const int rem = pidx - kk1 * (p0 * p1);
          const int jj1 = rem / p0;
          const int ii1 = rem - jj1 * p0;
          const std::size_t sbase = src_dim_off + static_cast<std::size_t>(side_field) * src_face;
          Real sum = Real(0.0);
          for (int ok = 0; ok < rz; ++ok) {
            const int sk = kk1 * rz + ok;
            for (int oj = 0; oj < ry; ++oj) {
              const int sj = jj1 * ry + oj;
              for (int oi = 0; oi < rx; ++oi) {
                const int si = ii1 * rx + oi;
                sum += d_src[sbase + static_cast<std::size_t>((sk * d1 + sj) * d0 + si)];
              }
            }
          }
          d_dst[dst_dim_off + static_cast<std::size_t>(side_field) * dst_face +
                static_cast<std::size_t>(pidx)] = sum * dArea;
        });
      }
    } else {
      if (local_child) {
        RequireFluxesOnHost(BoundaryFluxes, enzo::target::AccessMode::kReadOnly);
      }
      // Average fine fluxes across each active normal axis on the host CPU.
      for (dim = 0; dim < GridRank; dim++) {
        Dims[0] = Dims[1] = Dims[2] = 1;
        for (i = 0; i < GridRank; i++)
          Dims[i] = BoundaryFluxes->LeftFluxEndGlobalIndex[dim][i] -
                    BoundaryFluxes->LeftFluxStartGlobalIndex[dim][i] + 1;

        int TotalRefinement = 1;
        for (i = 0; i < 3; i++) {
          TotalRefinement *= RefinementFactors[i];
          if (i != dim)
            ProjectedDims[i] = Dims[i] / RefinementFactors[i];
          else
            ProjectedDims[i] = 1;
        }
        Real dArea = 1.0 / Real(TotalRefinement);

        // Accumulate area-weighted fine-cell fluxes into coarse parent face bins on host.
        if (GridDimension[dim] > 1 && local_child) {
          for (field = 0; field < NumberOfBaryonFields; field++) {
            for (k = 0; k < Dims[2]; k++) {
              k1 = k / RefinementFactors[2];
              for (j = 0; j < Dims[1]; j++) {
                j1 = j / RefinementFactors[1];
                for (i = 0; i < Dims[0]; i++) {
                  i1 = i / RefinementFactors[0];
                  *(ProjectedFluxes.LeftFluxes[field][dim] + i1 + j1 * ProjectedDims[0] +
                    k1 * ProjectedDims[0] * ProjectedDims[1]) +=
                      (*(BoundaryFluxes->LeftFluxes[field][dim] + i + j * Dims[0] +
                         k * Dims[0] * Dims[1])) *
                      dArea;
                  *(ProjectedFluxes.RightFluxes[field][dim] + i1 + j1 * ProjectedDims[0] +
                    k1 * ProjectedDims[0] * ProjectedDims[1]) +=
                      (*(BoundaryFluxes->RightFluxes[field][dim] + i + j * Dims[0] +
                         k * Dims[0] * Dims[1])) *
                      dArea;
                }
              }
            }
          }
        }
      }
    }
  }  // ENDIF !COMMUNICATION_POST_RECEIVE

  // Step 3: Stage deferred MPI receive callback, receive remote fluxes, or send to parent.

#ifdef USE_MPI
  if (CommunicationDirection == COMMUNICATION_POST_RECEIVE &&
      ProcessorNumber != MyProcessorNumber) {
    stage_projected_flux_receive(this, ParentGrid);
  }
#endif /* USE_MPI */

  /* If appropriate, receive data and exit. */

  if (ProcessorNumber != MyProcessorNumber) {
    if (CommunicationReceiveFluxes(&ProjectedFluxes, ProcessorNumber, NumberOfBaryonFields,
                                   GridRank) == FAIL) {
      ENZO_FAIL("Error in CommunicationReceiveFluxes.\n");
    }
    return SUCCESS;
  }

  /* Send fluxes and delete. */

  if (ParentGrid->ProcessorNumber != ProcessorNumber) {
    if (CommunicationSendFluxes(&ProjectedFluxes, ParentGrid->ProcessorNumber, NumberOfBaryonFields,
                                GridRank) == FAIL) {
      ENZO_FAIL("Error in CommunicationSendFluxes.\n");
    }
    DeleteFluxes(&ProjectedFluxes);
  }

  return SUCCESS;
}
