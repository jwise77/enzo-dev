/***********************************************************************
/
/  GRID CLASS (ADD OVERLAPPING PARTICLEMASSFIELD TO TARGET MASSFIELD)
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

Eint grid::AddOverlappingParticleMassField(grid *OtherGrid, FLOAT EdgeOffset[MAX_DIMENSION]) {
  if (MyProcessorNumber != ProcessorNumber && MyProcessorNumber != OtherGrid->ProcessorNumber)
    return SUCCESS;

  //  fprintf(stderr, "AddOverlappiongMassField: %" ISYM " %" ISYM "", this, OtherGrid);

  /* declarations */

  Eint i, j, k, dim, thisindex, otherindex;
  FLOAT Left[MAX_DIMENSION], Right[MAX_DIMENSION];

  /* Do a quick check to see if there is any overlap. */

  for (dim = 0; dim < GridRank; dim++) {
    Left[dim] = enzo::max(GravitatingMassFieldLeftEdge[dim] + EdgeOffset[dim],
                          OtherGrid->GravitatingMassFieldParticlesLeftEdge[dim]);

    Right[dim] = enzo::min(
        //	  GridRightEdge[dim] +
        //	  GridLeftEdge[dim] - GravitatingMassFieldLeftEdge[dim] +
        GravitatingMassFieldLeftEdge[dim] +
            GravitatingMassFieldCellSize * GravitatingMassFieldDimension[dim] + EdgeOffset[dim],
        OtherGrid->GravitatingMassFieldParticlesLeftEdge[dim] +
            OtherGrid->GravitatingMassFieldParticlesCellSize *
                OtherGrid->GravitatingMassFieldParticlesDimension[dim]);

    if (Left[dim] + 0.5 * GravitatingMassFieldCellSize >= Right[dim])
      return SUCCESS;
  }

  /* There is some overlap, so copy overlapping region */

  Eint Start[MAX_DIMENSION], End[MAX_DIMENSION], StartOther[MAX_DIMENSION];
  Eint ThisDim[MAX_DIMENSION], OtherDim[MAX_DIMENSION], Dim[MAX_DIMENSION];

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

    /* Compute index positions in the other grid. */

    StartOther[dim] =
        enzo::nint((Left[dim] - OtherGrid->GravitatingMassFieldParticlesLeftEdge[dim]) /
                   OtherGrid->GravitatingMassFieldParticlesCellSize);

    /* copy dimensions into temporary space */

    ThisDim[dim] = GravitatingMassFieldDimension[dim];
    OtherDim[dim] = OtherGrid->GravitatingMassFieldParticlesDimension[dim];
  }

  /* Calculate dimensions */

  for (dim = 0; dim < MAX_DIMENSION; dim++)
    Dim[dim] = End[dim] - Start[dim] + 1;

  /* If posting a receive, then record details of call. */

#ifdef USE_MPI
  if (CommunicationDirection == COMMUNICATION_POST_RECEIVE &&
      MyProcessorNumber == ProcessorNumber) {
    CommunicationReceiveGridOne[CommunicationReceiveIndex] = this;
    CommunicationReceiveGridTwo[CommunicationReceiveIndex] = OtherGrid;
    CommunicationReceiveCallType[CommunicationReceiveIndex] = 6;
    for (dim = 0; dim < GridRank; dim++)
      CommunicationReceiveArgument[dim][CommunicationReceiveIndex] = EdgeOffset[dim];
  }
#endif /* USE_MPI */

  /* Copy data from other processor if needed (modify ParentDim and
     ParentStartIndex to reflect the fact that we are only coping part of
     the grid. */

  if (ProcessorNumber != OtherGrid->ProcessorNumber) {
    OtherGrid->CommunicationSendRegion(OtherGrid, ProcessorNumber, GRAVITATING_MASS_FIELD_PARTICLES,
                                       NEW_ONLY, StartOther, Dim);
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

  /* Add zones */

  if (enzo::target::gpu_active()) {
    this->RequireOnDevice(enzo::target::kGravMass, enzo::target::AccessMode::kReadWrite);
    Real *d_dst = this->GetDeviceGravitatingMassField();
    const Real *d_src = nullptr;
    Real *d_tmp_other = nullptr;
    std::size_t tmp_bytes = 0;
    if (ProcessorNumber == OtherGrid->ProcessorNumber) {
      OtherGrid->RequireOnDevice(enzo::target::kGravMassParticles,
                                 enzo::target::AccessMode::kReadOnly);
      d_src = OtherGrid->GetDeviceGravitatingMassFieldParticles();
    } else {
      tmp_bytes = static_cast<std::size_t>(OtherDim[0]) * OtherDim[1] * OtherDim[2] * sizeof(Real);
      if (enzo::target::unified_memory_compiled()) {
        d_src = OtherGrid->GravitatingMassFieldParticles;
      } else {
        d_tmp_other = static_cast<Real *>(enzo::device_pool::alloc_device_slab(tmp_bytes));
        enzo::device_pool::memcpy_h2d(d_tmp_other, OtherGrid->GravitatingMassFieldParticles,
                                      tmp_bytes, 0,
                                      enzo::target::FieldGroupIndex::kGravMassParticles);
        d_src = d_tmp_other;
      }
    }
    const Eint d0 = Dim[0], d1 = Dim[1], d2 = Dim[2];
    const Eint s0 = Start[0], s1 = Start[1], s2 = Start[2];
    const Eint so0 = StartOther[0], so1 = StartOther[1], so2 = StartOther[2];
    const Eint td0 = ThisDim[0], td1 = ThisDim[1];
    const Eint od0 = OtherDim[0], od1 = OtherDim[1];
    const Eint plane = d0 * d1;
    const Eint total = plane * d2;
    enzo::exec::ExecPolicy pol;
    pol.allow_gpu = true;
    enzo::exec::parallel_for_1d(total, pol, [=](Eint idx) {
      const Eint kk = idx / plane;
      const Eint rem = idx - kk * plane;
      const Eint jj = rem / d0;
      const Eint ii = rem - jj * d0;
      const std::size_t tidx =
          (static_cast<std::size_t>(kk + s2) * td1 + static_cast<std::size_t>(jj + s1)) * td0 +
          static_cast<std::size_t>(ii + s0);
      const std::size_t oidx =
          (static_cast<std::size_t>(kk + so2) * od1 + static_cast<std::size_t>(jj + so1)) * od0 +
          static_cast<std::size_t>(ii + so0);
      d_dst[tidx] += d_src[oidx];
    });
    if (d_tmp_other != nullptr) {
      enzo::device_pool::free_device_slab(d_tmp_other, tmp_bytes);
    }
  } else {
    for (k = 0; k < Dim[2]; k++)
      for (j = 0; j < Dim[1]; j++) {
        thisindex = ((k + Start[2]) * ThisDim[1] + (j + Start[1])) * ThisDim[0] + (0 + Start[0]);
        otherindex = ((k + StartOther[2]) * OtherDim[1] + (j + StartOther[1])) * OtherDim[0] +
                     (0 + StartOther[0]);
        for (i = 0; i < Dim[0]; i++, thisindex++, otherindex++)
          GravitatingMassField[thisindex] += OtherGrid->GravitatingMassFieldParticles[otherindex];
      }
  }

  /* Clean up if we have transfered data. */

  if (MyProcessorNumber != OtherGrid->ProcessorNumber)
    OtherGrid->DeleteAllFields();

  return SUCCESS;
}
