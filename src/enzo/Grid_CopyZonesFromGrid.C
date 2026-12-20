/***********************************************************************
/
/  GRID CLASS (COPY OVERLAPPING ZONES FROM GRID IN ARGUMENT TO THIS GRID)
/
/  written by: Greg Bryan
/  date:       November, 1994
/  modified1:
/
/  PURPOSE:
/
/  RETURNS: FAIL or SUCCESS
/
************************************************************************/

// This routine copies zones which overlap from the grid in the argument
//   to the current grid.  We use only the active region of the OtherGrid,
//   but copy into the entire region (including boundaries) of this grid.
//
// The input argument EdgeOffset is the amount the corner of this grid is
//   considered to have moved for grid comparison and copying purposes.
//   See Grid_CheckForOverlappingZones for more details.

#ifdef USE_MPI
#include "mpi.h"
#endif /* USE_MPI */

#include <stdio.h>
#include <math.h>
#include <cstdint>
#include <cstring>
#include <vector>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "EnzoBatchExec.h"
#include "EnzoBoxGeometry.h"
#include "EnzoDevicePool.h"
#include "EnzoDeviceStaging.h"
#include "EnzoExec.h"
#include "EnzoTarget.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "communication.h"

extern "C" void FORTRAN_NAME(copy3drel)(Real *source, Real *dest, int *dim1, int *dim2, int *dim3,
                                        int *sdim1, int *sdim2, int *sdim3, int *ddim1, int *ddim2,
                                        int *ddim3, int *sstart1, int *sstart2, int *sstart3,
                                        int *dstart1, int *dstart2, int *dstart3);

int grid::CopyZonesFromGridFields(grid *OtherGrid, FLOAT EdgeOffset[MAX_DIMENSION], int FieldStart,
                                  int FieldEnd) {
  if (ProcessorNumber != MyProcessorNumber || OtherGrid->ProcessorNumber != MyProcessorNumber)
    return SUCCESS;

  if (NumberOfBaryonFields == 0)
    return SUCCESS;

  const int f_begin = enzo::max(FieldStart, int(0));
  const int f_end =
      (FieldEnd < 0 || FieldEnd > NumberOfBaryonFields) ? NumberOfBaryonFields : FieldEnd;
  if (f_begin >= f_end)
    return SUCCESS;

  FLOAT GridLeft[MAX_DIMENSION];
  FLOAT GridRight[MAX_DIMENSION];
  for (int dim = 0; dim < GridRank; dim++) {
    GridLeft[dim] = CellLeftEdge[dim][0] + EdgeOffset[dim];
    GridRight[dim] = CellLeftEdge[dim][GridDimension[dim] - 1] +
                     CellWidth[dim][GridDimension[dim] - 1] + EdgeOffset[dim];
  }
  for (int dim = 0; dim < GridRank; dim++)
    if (GridLeft[dim] >= OtherGrid->GridRightEdge[dim] ||
        GridRight[dim] <= OtherGrid->GridLeftEdge[dim])
      return SUCCESS;

  FLOAT Left[MAX_DIMENSION];
  FLOAT Right[MAX_DIMENSION];
  int Start[MAX_DIMENSION], End[MAX_DIMENSION];
  int StartOther[MAX_DIMENSION], Dim[MAX_DIMENSION];
  int OtherDim[MAX_DIMENSION];
  for (int dim = 0; dim < MAX_DIMENSION; dim++) {
    Start[dim] = 0;
    End[dim] = 0;
    StartOther[dim] = 0;
    OtherDim[dim] = 1;
    Dim[dim] = 1;
  }
  for (int dim = 0; dim < GridRank; dim++) {
    if (GridDimension[dim] > 1) {
      Left[dim] = enzo::max(GridLeft[dim], OtherGrid->GridLeftEdge[dim]);
      Right[dim] = enzo::min(GridRight[dim], OtherGrid->GridRightEdge[dim]);
      Start[dim] = enzo::nint((Left[dim] - GridLeft[dim]) / CellWidth[dim][0]);
      End[dim] = enzo::nint((Right[dim] - GridLeft[dim]) / CellWidth[dim][0]) - 1;
      if (End[dim] - Start[dim] < 0)
        return SUCCESS;
      Dim[dim] = End[dim] - Start[dim] + 1;
      StartOther[dim] =
          enzo::nint((Left[dim] - OtherGrid->CellLeftEdge[dim][0]) / CellWidth[dim][0]);
      OtherDim[dim] = OtherGrid->GridDimension[dim];
    }
  }

  if (enzo::target::gpu_active() && AccelerationHack == FALSE &&
      OtherGrid->AccelerationHack == FALSE) {
    OtherGrid->RequireOnDevice(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
    this->RequireOnDevice(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
    const Real *src_slab = OtherGrid->GetDeviceBaryonSlab();
    Real *dst_slab = this->GetDeviceBaryonSlab();
    const int src_stride = OtherGrid->GetBaryonFieldStride();
    const int dst_stride = this->GetBaryonFieldStride();
    const int d0 = Dim[0];
    const int d1 = Dim[1];
    const int d2 = Dim[2];
    const int nfields = f_end - f_begin;
    const int sdim0 = OtherDim[0];
    const int sdim1 = OtherDim[1];
    const int ddim0 = GridDimension[0];
    const int ddim1 = GridDimension[1];
    const int s0 = StartOther[0];
    const int s1 = StartOther[1];
    const int s2 = StartOther[2];
    const int ds0 = Start[0];
    const int ds1 = Start[1];
    const int ds2 = Start[2];
    const int plane = d0 * d1;
    const int box = plane * d2;
    const int total = box * nfields;
    if (total > 0 && src_slab != nullptr && dst_slab != nullptr) {
      enzo::exec::ExecPolicy pol;
      pol.allow_gpu = true;
      enzo::exec::parallel_for_1d(total, pol, [=](int idx) {
        const int fl = idx / box;
        const int rem = idx - fl * box;
        int i = 0, j = 0, k = 0;
        enzo::geo::unflatten_3d_plane(rem, d0, plane, i, j, k);
        const int f = f_begin + fl;
        const std::size_t si = static_cast<std::size_t>(f) * static_cast<std::size_t>(src_stride) +
                               enzo::geo::grid_offset_3d(i + s0, j + s1, k + s2, sdim0, sdim1);
        const std::size_t di = static_cast<std::size_t>(f) * static_cast<std::size_t>(dst_stride) +
                               enzo::geo::grid_offset_3d(i + ds0, j + ds1, k + ds2, ddim0, ddim1);
        dst_slab[di] = src_slab[si];
      });
    }
  } else {
    if (enzo::target::gpu_active()) {
      OtherGrid->RequireOnHost(
          (OtherGrid->AccelerationHack != FALSE) ? enzo::target::kAccel : enzo::target::kBaryons,
          enzo::target::AccessMode::kReadOnly);
      this->RequireOnHost(
          (this->AccelerationHack != FALSE) ? enzo::target::kAccel : enzo::target::kBaryons,
          enzo::target::AccessMode::kReadWrite);
    }
    for (int field = f_begin; field < f_end; field++) {
      FORTRAN_NAME(copy3drel)(OtherGrid->BaryonField[field], BaryonField[field], Dim, Dim + 1,
                              Dim + 2, OtherDim, OtherDim + 1, OtherDim + 2, GridDimension,
                              GridDimension + 1, GridDimension + 2, StartOther, StartOther + 1,
                              StartOther + 2, Start, Start + 1, Start + 2);
    }
  }
#ifdef TRANSFER
  if (OtherGrid->RTFieldsDirty || OtherGrid->HasRadiation)
    this->MarkRTFieldsDirty();
  if (OtherGrid->kdissH2IDirty || OtherGrid->kdissH2IActiveNonZero)
    this->MarkKdissH2IDirty();
#endif
  return SUCCESS;
}

namespace {

struct CopyZoneBoxDesc {
  const Real *src_slab;
  Real *dst_slab;
  std::size_t src_stride;
  std::size_t dst_stride;
  int sdim0, sdim1;
  int ddim0, ddim1;
  int s0, s1, s2;
  int ds0, ds1, ds2;
  int d0, d1, d2;
  int plane, box;
  int nbf, total;
};

}  // namespace

int grid::CopyZonesFromOldGridsBatchDevice(const LocalCopyPair *pairs, int count) {
  if (count <= 0 || pairs == NULL) {
    return SUCCESS;
  }
  FLOAT LocalZero[MAX_DIMENSION] = {0, 0, 0};
  if (!enzo::target::gpu_active()) {
    for (int p = 0; p < count; ++p) {
      grid *dst = pairs[p].dst;
      grid *src = pairs[p].src;
      dst->CopyZonesFromGridFields(src, LocalZero, 0, dst->NumberOfBaryonFields);
    }
    return SUCCESS;
  }

  std::vector<CopyZoneBoxDesc> h_boxes;
  std::vector<enzo::batch::BatchTile> h_tiles;
  h_boxes.reserve(static_cast<std::size_t>(count));

  for (int p = 0; p < count; ++p) {
    grid *src = pairs[p].src;
    grid *dst = pairs[p].dst;
    if (src == NULL || dst == NULL)
      continue;
    if (dst->ProcessorNumber != MyProcessorNumber || src->ProcessorNumber != MyProcessorNumber)
      continue;
    if (dst->NumberOfBaryonFields <= 0)
      continue;

    if (dst->GridRank != 3 || dst->AccelerationHack != FALSE || src->AccelerationHack != FALSE ||
        src->NumberOfBaryonFields != dst->NumberOfBaryonFields) {
      dst->CopyZonesFromGridFields(src, LocalZero, 0, dst->NumberOfBaryonFields);
      continue;
    }

    FLOAT GridLeft[MAX_DIMENSION], GridRight[MAX_DIMENSION];
    bool overlaps = true;
    for (int dim = 0; dim < dst->GridRank; ++dim) {
      GridLeft[dim] = dst->CellLeftEdge[dim][0];
      GridRight[dim] = dst->CellLeftEdge[dim][dst->GridDimension[dim] - 1] +
                       dst->CellWidth[dim][dst->GridDimension[dim] - 1];
      if (GridLeft[dim] >= src->GridRightEdge[dim] || GridRight[dim] <= src->GridLeftEdge[dim]) {
        overlaps = false;
        break;
      }
    }
    if (!overlaps)
      continue;

    int Start[MAX_DIMENSION] = {0, 0, 0};
    int StartOther[MAX_DIMENSION] = {0, 0, 0};
    int Dim[MAX_DIMENSION] = {1, 1, 1};
    for (int dim = 0; dim < dst->GridRank; ++dim) {
      if (dst->GridDimension[dim] > 1) {
        const FLOAT Left = enzo::max(GridLeft[dim], src->GridLeftEdge[dim]);
        const FLOAT Right = enzo::min(GridRight[dim], src->GridRightEdge[dim]);
        Start[dim] = enzo::nint((Left - GridLeft[dim]) / dst->CellWidth[dim][0]);
        const int End = enzo::nint((Right - GridLeft[dim]) / dst->CellWidth[dim][0]) - 1;
        if (End - Start[dim] < 0) {
          overlaps = false;
          break;
        }
        Dim[dim] = End - Start[dim] + 1;
        StartOther[dim] = enzo::nint((Left - src->CellLeftEdge[dim][0]) / dst->CellWidth[dim][0]);
      }
    }
    if (!overlaps)
      continue;

    src->RequireOnDevice(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
    dst->RequireOnDevice(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
    const Real *src_slab = src->GetDeviceBaryonSlab();
    Real *dst_slab = dst->GetDeviceBaryonSlab();
    if (src_slab == nullptr || dst_slab == nullptr) {
      dst->CopyZonesFromGridFields(src, LocalZero, 0, dst->NumberOfBaryonFields);
      continue;
    }

#ifdef TRANSFER
    if (src->RTFieldsDirty || src->HasRadiation)
      dst->MarkRTFieldsDirty();
    if (src->kdissH2IDirty || src->kdissH2IActiveNonZero)
      dst->MarkKdissH2IDirty();
#endif

    CopyZoneBoxDesc bd{};
    bd.src_slab = src_slab;
    bd.dst_slab = dst_slab;
    bd.src_stride = static_cast<std::size_t>(src->GetBaryonFieldStride());
    bd.dst_stride = static_cast<std::size_t>(dst->GetBaryonFieldStride());
    bd.sdim0 = src->GridDimension[0];
    bd.sdim1 = src->GridDimension[1];
    bd.ddim0 = dst->GridDimension[0];
    bd.ddim1 = dst->GridDimension[1];
    bd.s0 = StartOther[0];
    bd.s1 = StartOther[1];
    bd.s2 = StartOther[2];
    bd.ds0 = Start[0];
    bd.ds1 = Start[1];
    bd.ds2 = Start[2];
    bd.d0 = Dim[0];
    bd.d1 = Dim[1];
    bd.d2 = Dim[2];
    bd.plane = Dim[0] * Dim[1];
    bd.box = bd.plane * Dim[2];
    bd.nbf = dst->NumberOfBaryonFields;
    bd.total = bd.box * bd.nbf;
    if (bd.total <= 0)
      continue;

    const int bi = static_cast<int>(h_boxes.size());
    h_boxes.push_back(bd);
    enzo::batch::append_batch_tiles(h_tiles, static_cast<std::int32_t>(bi),
                                    static_cast<std::int32_t>(bd.box));
  }

  if (h_tiles.empty()) {
    return SUCCESS;
  }

  enzo::staging::StagingPack pack;
  const auto s_boxes = pack.reserve<CopyZoneBoxDesc>(h_boxes);
  const auto s_tiles = pack.reserve<enzo::batch::BatchTile>(h_tiles);
  pack.allocate();
  pack.copy_in(s_boxes, h_boxes);
  pack.copy_in(s_tiles, h_tiles);
  pack.upload(0, enzo::target::FieldGroupIndex::kCount);

  const auto *d_boxes = pack.device_ptr(s_boxes);
  const auto *d_tiles = pack.device_ptr(s_tiles);

  enzo::batch::for_each_tiled_batch<256>(
      d_tiles, h_tiles.size(), [=](std::int32_t box_idx, std::int32_t cell_idx_i32) {
        const CopyZoneBoxDesc bd = d_boxes[box_idx];
        const int cell_idx = static_cast<int>(cell_idx_i32);
        if (cell_idx >= bd.box)
          return;
        int i = 0, j = 0, k = 0;
        enzo::geo::unflatten_3d_plane(cell_idx, bd.d0, bd.plane, i, j, k);
        const std::size_t si0 =
            enzo::geo::grid_offset_3d(i + bd.s0, j + bd.s1, k + bd.s2, bd.sdim0, bd.sdim1);
        const std::size_t di0 =
            enzo::geo::grid_offset_3d(i + bd.ds0, j + bd.ds1, k + bd.ds2, bd.ddim0, bd.ddim1);
        for (int f = 0; f < bd.nbf; ++f) {
          bd.dst_slab[static_cast<std::size_t>(f) * bd.dst_stride + di0] =
              bd.src_slab[static_cast<std::size_t>(f) * bd.src_stride + si0];
        }
      });

  return SUCCESS;
}

int grid::CopyZonesFromGrid(grid *OtherGrid, FLOAT EdgeOffset[MAX_DIMENSION]) {
  /* Return if this doesn't involve us. */

  if (ProcessorNumber != MyProcessorNumber && OtherGrid->ProcessorNumber != MyProcessorNumber)
    return SUCCESS;

  if (NumberOfBaryonFields == 0)
    return SUCCESS;

  this->DebugCheck("CopyZonesFromGrid (before)");

  /* declarations */

  int i, j, k, dim, loop, iLoop, field, otherindexB;
  Real vx, vy, vz, v2, rho, bx, by, bz, b2;

  bool shiftPos = false, shiftNeg = false;
  Real delta = 0.0;
  FLOAT L = 0.0;

  if (ShearingBoundaryDirection != -1) {
    L = (DomainRightEdge[ShearingBoundaryDirection] - DomainLeftEdge[ShearingBoundaryDirection]);

    delta = L * AngularVelocity * VelocityGradient;

    //printf("L: %" GSYM" Delta: %" GSYM" %" GSYM" (%" GSYM" %" GSYM")\n", L, delta, delta, AngularVelocity, VelocityGradient);

    if (fabs(EdgeOffset[ShearingBoundaryDirection] - FLOAT(1.0) * L) <=
        CellWidth[ShearingBoundaryDirection][0] * 0.1)
      shiftPos = true;
    else
      shiftPos = false;
    if (fabs(EdgeOffset[ShearingBoundaryDirection] + FLOAT(1.0) * L) <=
        CellWidth[ShearingBoundaryDirection][0] * 0.1)
      shiftNeg = true;
    else
      shiftNeg = false;
  }

  bool isShearing = (ShearingBoundaryDirection != -1 && (shiftNeg || shiftPos));

  /* Compute the left and right edges of this grid (including ghost zones). */

  FLOAT GridLeft[MAX_DIMENSION];
  FLOAT GridRight[MAX_DIMENSION];

  for (dim = 0; dim < GridRank; dim++) {
    GridLeft[dim] = CellLeftEdge[dim][0] + EdgeOffset[dim];
    GridRight[dim] = CellLeftEdge[dim][GridDimension[dim] - 1] +
                     CellWidth[dim][GridDimension[dim] - 1] + EdgeOffset[dim];
  }

  /* Do a quick check to see if there is any overlap. */

  for (dim = 0; dim < GridRank; dim++)
    if (GridLeft[dim] >= OtherGrid->GridRightEdge[dim] ||
        GridRight[dim] <= OtherGrid->GridLeftEdge[dim])
      return SUCCESS;

  /* There is some overlap, so copy overlapping region */

  //FLOAT Left, Right;
  FLOAT Left[MAX_DIMENSION];
  FLOAT Right[MAX_DIMENSION];
  int Start[MAX_DIMENSION], End[MAX_DIMENSION];
  int StartOther[MAX_DIMENSION], Dim[MAX_DIMENSION];
  int OtherDim[MAX_DIMENSION];

  /* compute start and stop indicies of overlapping region for both this
     grid and the Other grid. */

  for (dim = 0; dim < MAX_DIMENSION; dim++) {
    Start[dim] = 0;
    End[dim] = 0;
    StartOther[dim] = 0;
    OtherDim[dim] = 1;
    Dim[dim] = 1;
  }

  //bool isShearing=false;

  for (dim = 0; dim < GridRank; dim++) {
    if (GridDimension[dim] > 1) {
      //printf("Dim %" ISYM "", dim);
      /* Compute left and right positions in problem space.
	 note: include buffer zones of this grid but not the other grid. */

      Left[dim] = enzo::max(GridLeft[dim], OtherGrid->GridLeftEdge[dim]);
      Right[dim] = enzo::min(GridRight[dim], OtherGrid->GridRightEdge[dim]);

      /* Convert this to index positions in this grid */

      Start[dim] = enzo::nint((Left[dim] - GridLeft[dim]) / CellWidth[dim][0]);
      End[dim] = enzo::nint((Right[dim] - GridLeft[dim]) / CellWidth[dim][0]) - 1;

      if (ShearingVelocityDirection == dim && isShearing) {
        Start[dim] = (int)ceil((Left[dim] - GridLeft[dim]) / CellWidth[dim][0]);
        End[dim] = (int)ceil((Right[dim] - GridLeft[dim]) / CellWidth[dim][0]) - 1;

        if (Start[dim] >= GridDimension[dim] || End[dim] >= GridDimension[dim])
          return SUCCESS;
      }

      if (End[dim] - Start[dim] < 0)
        return SUCCESS;

      Dim[dim] = End[dim] - Start[dim] + 1;

      /* Compute index positions in the other grid */

      StartOther[dim] =
          enzo::nint((Left[dim] - OtherGrid->CellLeftEdge[dim][0]) / CellWidth[dim][0]);

      if (isShearing && ShearingVelocityDirection == dim) {
        StartOther[dim] =
            (int)floor((Left[dim] - OtherGrid->CellLeftEdge[dim][0]) / CellWidth[dim][0]);
      }

      /* Copy dimensions into temporary space */

      OtherDim[dim] = OtherGrid->GridDimension[dim];
    }
  }

  //Shearing Boundary Variables
  int thisindex, otherindex = 0;
  FLOAT a = 0.0, b = 0.0;
  FLOAT val1 = -9999;
  FLOAT val2 = -9999;

  if (isShearing) {
    a = (CellLeftEdge[ShearingVelocityDirection][Start[ShearingVelocityDirection]] +
         EdgeOffset[ShearingVelocityDirection] -
         OtherGrid
             ->CellLeftEdge[ShearingVelocityDirection][StartOther[ShearingVelocityDirection]]) /
        CellWidth[ShearingVelocityDirection][Start[ShearingVelocityDirection]];

    b = 1.0 - a;
  }

  /* Calculate dimensions */

  // for (dim = 0; dim < MAX_DIMENSION; dim++)

  //need extra cell if you want to do shearing boundaries
  //and that needs to be communicated from other grids possibly

  int ShearingCommunicationDims[MAX_DIMENSION];

  for (dim = 0; dim < MAX_DIMENSION; dim++) {
    ShearingCommunicationDims[dim] = Dim[dim];
    if (isShearing && dim == ShearingVelocityDirection)
      ShearingCommunicationDims[dim] = Dim[dim] + 1;
  }

  /* If posting a receive, then record details of call. */

#ifdef USE_MPI
  if (CommunicationDirection == COMMUNICATION_POST_RECEIVE &&
      MyProcessorNumber == ProcessorNumber) {
    CommunicationReceiveGridOne[CommunicationReceiveIndex] = this;
    CommunicationReceiveGridTwo[CommunicationReceiveIndex] = OtherGrid;
    CommunicationReceiveCallType[CommunicationReceiveIndex] = 2;
    for (dim = 0; dim < GridRank; dim++)
      CommunicationReceiveArgument[dim][CommunicationReceiveIndex] = EdgeOffset[dim];
  }
#endif /* USE_MPI */

  /* Copy data from other processor if needed (modify OtherDim and
     StartOther to reflect the fact that we are only coping part of
     the grid. */

  if (traceMPI)
    enzo::print(tracePtr, "CopyZones SendRegion from {} to {}\n", ProcessorNumber,
                OtherGrid->ProcessorNumber);

  Real *direct_recv_buf = NULL;
  if (ProcessorNumber != OtherGrid->ProcessorNumber) {
#ifdef USE_MPI
    if (!isShearing && !UseMHDCT && CommunicationDirection == COMMUNICATION_RECEIVE) {
      direct_recv_buf = CommunicationReceiveBuffer[CommunicationReceiveIndex];
      CommunicationReceiveBuffer[CommunicationReceiveIndex] = NULL;
    } else
#endif
    {
      OtherGrid->CommunicationSendRegion(OtherGrid, ProcessorNumber, ALL_FIELDS, NEW_ONLY,
                                         StartOther, ShearingCommunicationDims);

      if (CommunicationDirection == COMMUNICATION_POST_RECEIVE ||
          CommunicationDirection == COMMUNICATION_SEND)
        return SUCCESS;
    }

    for (dim = 0; dim < GridRank; dim++) {
      OtherDim[dim] = ShearingCommunicationDims[dim];
      StartOther[dim] = 0;
    }
  }

  /* Return if this is not our concern. */

  if (ProcessorNumber != MyProcessorNumber)
    return SUCCESS;

  // If DualEnergyFormalism is turned off, subtract v and b from Etotal to get int

  int iden = 0, ivx = 0, ivy = 0, ivz = 0, ietot = 0, ieint = 0, iBx = 0, iBy = 0, iBz = 0;
  if (isShearing) {
    iden = FindField(Density, FieldType, NumberOfBaryonFields);
    ivx = FindField(Velocity1, FieldType, NumberOfBaryonFields);
    ivy = FindField(Velocity2, FieldType, NumberOfBaryonFields);
    ivz = FindField(Velocity3, FieldType, NumberOfBaryonFields);
    ietot = FindField(TotalEnergy, FieldType, NumberOfBaryonFields);
    if (DualEnergyFormalism)
      ieint = FindField(InternalEnergy, FieldType, NumberOfBaryonFields);

    if (UseMHD) {
      iBx = FindField(Bfield1, FieldType, NumberOfBaryonFields);
      iBy = FindField(Bfield2, FieldType, NumberOfBaryonFields);
      if (GridRank == 3)
        iBz = FindField(Bfield3, FieldType, NumberOfBaryonFields);
    }
  }

  //   PrintToScreenBoundaries(BaryonField[ieint], "int before a copy");
  //   PrintToScreenBoundaries(BaryonField[ietot], "Etot before a copy");

  /* Copy zones */

  int addDim[3] = {1, OtherDim[0], OtherDim[0] * OtherDim[1]};
  int velocityTypes[3] = {Velocity1, Velocity2, Velocity3};

  if (!isShearing) {
    const int RegionSize = OtherDim[0] * OtherDim[1] * OtherDim[2];
    if (enzo::target::gpu_active() && !UseMHDCT &&
        AccelerationHack == OtherGrid->AccelerationHack) {
      const bool accel_mode = (AccelerationHack != FALSE);
      const std::uint32_t fg_mask = accel_mode ? enzo::target::kAccel : enzo::target::kBaryons;
      const auto xfer_grp = accel_mode ? enzo::target::FieldGroupIndex::kAccel
                                       : enzo::target::FieldGroupIndex::kBaryons;
      this->RequireOnDevice(fg_mask, enzo::target::AccessMode::kReadWrite);
      Real *dst_slab = accel_mode ? this->GetDeviceAccelSlab() : this->GetDeviceBaryonSlab();
      const int dst_stride =
          accel_mode ? this->GetAccelFieldStride() : this->GetBaryonFieldStride();
      const int d0 = Dim[0];
      const int d1 = Dim[1];
      const int d2 = Dim[2];
      const int nbf = NumberOfBaryonFields;
      const int sdim0 = OtherDim[0];
      const int sdim1 = OtherDim[1];
      const int ddim0 = GridDimension[0];
      const int ddim1 = GridDimension[1];
      const int s0 = StartOther[0];
      const int s1 = StartOther[1];
      const int s2 = StartOther[2];
      const int ds0 = Start[0];
      const int ds1 = Start[1];
      const int ds2 = Start[2];
      const int plane = d0 * d1;
      const int box = plane * d2;
      const int total = box * nbf;

      if (direct_recv_buf == NULL) {
        OtherGrid->RequireOnDevice(fg_mask, enzo::target::AccessMode::kReadOnly);
        const Real *src_slab =
            accel_mode ? OtherGrid->GetDeviceAccelSlab() : OtherGrid->GetDeviceBaryonSlab();
        const int src_stride =
            accel_mode ? OtherGrid->GetAccelFieldStride() : OtherGrid->GetBaryonFieldStride();
        if (total > 0 && src_slab != nullptr && dst_slab != nullptr) {
          enzo::exec::ExecPolicy pol;
          pol.allow_gpu = true;
          enzo::exec::parallel_for_1d(total, pol, [=](int idx) {
            const int f = idx / box;
            const int rem = idx - f * box;
            int i = 0, j = 0, k = 0;
            enzo::geo::unflatten_3d_plane(rem, d0, plane, i, j, k);
            const std::size_t si =
                static_cast<std::size_t>(f) * static_cast<std::size_t>(src_stride) +
                enzo::geo::grid_offset_3d(i + s0, j + s1, k + s2, sdim0, sdim1);
            const std::size_t di =
                static_cast<std::size_t>(f) * static_cast<std::size_t>(dst_stride) +
                enzo::geo::grid_offset_3d(i + ds0, j + ds1, k + ds2, ddim0, ddim1);
            dst_slab[di] = src_slab[si];
          });
        }
      } else {
        const std::size_t buf_elems =
            static_cast<std::size_t>(nbf) * static_cast<std::size_t>(RegionSize);
        const std::size_t buf_bytes = buf_elems * sizeof(Real);
        if (total > 0 && buf_bytes > 0 && dst_slab != nullptr) {
          Real *d_recv = nullptr;
          if (enzo::target::unified_memory_compiled()) {
            d_recv = direct_recv_buf;
          } else {
            d_recv = static_cast<Real *>(enzo::device_pool::alloc_device_slab(buf_bytes));
            enzo::device_pool::memcpy_h2d(d_recv, direct_recv_buf, buf_bytes, 0, xfer_grp);
          }
          const Real *src_buf = d_recv;
          enzo::exec::ExecPolicy pol;
          pol.allow_gpu = true;
          enzo::exec::parallel_for_1d(total, pol, [=](int idx) {
            const int f = idx / box;
            const int rem = idx - f * box;
            int i = 0, j = 0, k = 0;
            enzo::geo::unflatten_3d_plane(rem, d0, plane, i, j, k);
            const std::size_t si =
                static_cast<std::size_t>(f) * static_cast<std::size_t>(RegionSize) +
                enzo::geo::grid_offset_3d(i + s0, j + s1, k + s2, sdim0, sdim1);
            const std::size_t di =
                static_cast<std::size_t>(f) * static_cast<std::size_t>(dst_stride) +
                enzo::geo::grid_offset_3d(i + ds0, j + ds1, k + ds2, ddim0, ddim1);
            dst_slab[di] = src_buf[si];
          });
          if (!enzo::target::unified_memory_compiled()) {
            enzo::device_pool::free_device_slab(d_recv, buf_bytes);
          }
        }
      }
      delete[] direct_recv_buf;
    } else {
      if (enzo::target::gpu_active()) {
        if (direct_recv_buf == NULL && OtherGrid->ProcessorNumber == MyProcessorNumber) {
          OtherGrid->RequireOnHost((OtherGrid->AccelerationHack != FALSE) ? enzo::target::kAccel
                                                                          : enzo::target::kBaryons,
                                   enzo::target::AccessMode::kReadOnly);
        }
        this->RequireOnHost(
            (this->AccelerationHack != FALSE) ? enzo::target::kAccel : enzo::target::kBaryons,
            enzo::target::AccessMode::kReadWrite);
      }
      for (field = 0; field < NumberOfBaryonFields; field++) {
        Real *src_field = (direct_recv_buf != NULL) ? &direct_recv_buf[field * RegionSize]
                                                    : OtherGrid->BaryonField[field];
        FORTRAN_NAME(copy3drel)(src_field, BaryonField[field], Dim, Dim + 1, Dim + 2, OtherDim,
                                OtherDim + 1, OtherDim + 2, GridDimension, GridDimension + 1,
                                GridDimension + 2, StartOther, StartOther + 1, StartOther + 2,
                                Start, Start + 1, Start + 2);
      }
      delete[] direct_recv_buf;
    }
  }

  if (isShearing) {
    if (enzo::target::gpu_active()) {
      if (ProcessorNumber == OtherGrid->ProcessorNumber) {
        OtherGrid->RequireOnHost(
            (OtherGrid->AccelerationHack != FALSE) ? enzo::target::kAccel : enzo::target::kBaryons,
            enzo::target::AccessMode::kReadOnly);
      }
      this->RequireOnHost(
          (this->AccelerationHack != FALSE) ? enzo::target::kAccel : enzo::target::kBaryons,
          enzo::target::AccessMode::kReadWrite);
    }
    for (field = 0; field < NumberOfBaryonFields; field++)
      for (k = 0; k < Dim[2]; k++)
        for (j = 0; j < Dim[1]; j++) {
          thisindex = (0 + Start[0]) + (j + Start[1]) * GridDimension[0] +
                      (k + Start[2]) * GridDimension[0] * GridDimension[1];
          otherindex = (0 + StartOther[0]) + (j + StartOther[1]) * OtherDim[0] +
                       (k + StartOther[2]) * OtherDim[0] * OtherDim[1];
          for (i = 0; i < Dim[0]; i++, thisindex++, otherindex++) {
            otherindexB = otherindex + addDim[ShearingVelocityDirection];

            val1 = OtherGrid->BaryonField[field][otherindex];
            val2 = OtherGrid->BaryonField[field][otherindexB];

            if (DualEnergyFormalism == 0 && FieldType[field] == TotalEnergy) {
              for (loop = 0; loop < 2; loop++) {
                iLoop = otherindex;
                if (loop == 1)
                  iLoop = otherindexB;

                v2 = 0.0;
                rho = OtherGrid->BaryonField[iden][iLoop];
                vx = OtherGrid->BaryonField[ivx][iLoop];
                vy = OtherGrid->BaryonField[ivy][iLoop];
                if (GridRank == 3)
                  vz = OtherGrid->BaryonField[ivz][iLoop];
                else
                  vz = 0.0;
                v2 = vx * vx + vy * vy + vz * vz;

                b2 = 0.0;
                if (UseMHD) {
                  bx = OtherGrid->BaryonField[iBx][iLoop];
                  by = OtherGrid->BaryonField[iBy][iLoop];
                  if (GridRank == 3)
                    bz = OtherGrid->BaryonField[iBz][iLoop];
                  else
                    bz = 0.0;
                  b2 = bx * bx + by * by + bz * bz;
                }

                if (loop == 0)
                  val1 = val1 - 0.5 * v2 - 0.5 * b2 / rho;
                else if (loop == 1)
                  val2 = val2 - 0.5 * v2 - 0.5 * b2 / rho;
              }
            }

            BaryonField[field][thisindex] = (Real)(b * val1 + a * val2);

            if (FieldType[field] == velocityTypes[ShearingVelocityDirection]) {
              if (shiftNeg) {
                BaryonField[field][thisindex] -= delta;
              } else if (shiftPos) {
                BaryonField[field][thisindex] += delta;
              }
            }
          }  // ENDFOR i
        }  // ENDFOR j
  }  // ENDIF isShearing

  //Update the energys due to sheared boundaries
  if (isShearing) {
    for (k = 0; k < Dim[2]; k++)
      for (j = 0; j < Dim[1]; j++) {
        thisindex = (0 + Start[0]) + (j + Start[1]) * GridDimension[0] +
                    (k + Start[2]) * GridDimension[0] * GridDimension[1];
        for (i = 0; i < Dim[0]; i++, thisindex++) {
          rho = BaryonField[iden][thisindex];
          vx = BaryonField[ivx][thisindex];
          vy = BaryonField[ivy][thisindex];
          if (GridRank == 3)
            vz = BaryonField[ivz][thisindex];
          else
            vz = 0.0;
          v2 = vx * vx + vy * vy + vz * vz;

          b2 = 0.0;
          if (UseMHD) {
            bx = BaryonField[iBx][thisindex];
            by = BaryonField[iBy][thisindex];
            if (GridRank == 3)
              bz = BaryonField[iBz][thisindex];
            else
              bz = 0.0;
            b2 = bx * bx + by * by + bz * bz;
          }

          if (DualEnergyFormalism == 0) {
            BaryonField[ietot][thisindex] =
                BaryonField[ietot][thisindex] + 0.5 * v2 + 0.5 * b2 / rho;
          } else {
            BaryonField[ietot][thisindex] =
                BaryonField[ieint][thisindex] + 0.5 * v2 + 0.5 * b2 / rho;
          }
        }
      }
  }

  if (UseMHDCT) {
    //
    // Face Centered Magnetic Field
    //

    // set up some Magnetic Field properties
    // The DimToAdd business controlls whether or not to add the first active
    // face centered field.  (i.e., Bzf(z=0) on the z boundary.)
    // Only the right edge, face centered field (i.e. Bzf(z=1) on the z face) is coppied
    // for boundary calls.  This ensures correct periodicity. dcc.

    int MHDDim[3][3], MHDOtherDim[3][3], MHDShift[3][3];

    for (field = 0; field < 3; field++)
      for (dim = 0; dim < 3; dim++) {
        MHDShift[field][dim] = 0;
        MHDDim[field][dim] = Dim[dim] + ((field == dim) ? 1 : 0);
        MHDOtherDim[field][dim] = OtherDim[dim] + ((field == dim) ? 1 : 0);
      }

    if (enzo::target::gpu_active()) {
      if (OtherGrid->ProcessorNumber == MyProcessorNumber) {
        OtherGrid->RequireOnHost(enzo::target::kMhdCt, enzo::target::AccessMode::kReadOnly);
      }
      this->RequireOnHost(enzo::target::kMhdCt, enzo::target::AccessMode::kReadWrite);
    }

    for (field = 0; field < 3; field++) {
      if (MagneticField[field] == NULL)
        ENZO_VFAIL("Severe Error: Grid_CopyZonesFromGrid.  MagneticField[{}] == NULL..\n", field);

      for (k = 0; k < MHDDim[field][2]; k++)
        for (j = 0; j < MHDDim[field][1]; j++)
          for (i = 0; i < MHDDim[field][0]; i++) {
            thisindex = ((i + Start[0] + MHDShift[field][0]) +
                         (j + Start[1] + MHDShift[field][1]) * MagneticDims[field][0] +
                         (k + Start[2] + MHDShift[field][2]) * MagneticDims[field][1] *
                             MagneticDims[field][0]);

            otherindex = ((i + StartOther[0] + MHDShift[field][0]) +
                          (j + StartOther[1] + MHDShift[field][1]) * (MHDOtherDim[field][0]) +
                          (k + StartOther[2] + MHDShift[field][2]) *
                              (MHDOtherDim[field][0] * MHDOtherDim[field][1]));

            //MagneticField[field][thisindex] = ((dccCounter < 0 )? 0 : OtherGrid->MagneticField[field][otherindex]);
            MagneticField[field][thisindex] = OtherGrid->MagneticField[field][otherindex];
          }  //i
    }  //field

    /* Clean up if we have transfered data. */
  }  //UseMHDCT

  /* Clean up if we have transfered data. */

  if (MyProcessorNumber != OtherGrid->ProcessorNumber &&
      !(CommunicationDirection == COMMUNICATION_RECEIVE && !isShearing && !UseMHDCT))
    OtherGrid->DeleteAllFields();

#ifdef TRANSFER
  if (OtherGrid->RTFieldsDirty || OtherGrid->HasRadiation ||
      ProcessorNumber != OtherGrid->ProcessorNumber)
    this->MarkRTFieldsDirty();
  if (OtherGrid->kdissH2IDirty || OtherGrid->kdissH2IActiveNonZero ||
      ProcessorNumber != OtherGrid->ProcessorNumber)
    this->MarkKdissH2IDirty();
#endif

  this->DebugCheck("CopyZonesFromGrid (after)");
  //  PrintToScreenBoundaries(BaryonField[ieint], "int after a copy");
  //   PrintToScreenBoundaries(BaryonField[ietot], "Etot after a copy");
  //  printf("***Labels copy %" ISYM " \n", FieldType[ivy]);

  return SUCCESS;
}
