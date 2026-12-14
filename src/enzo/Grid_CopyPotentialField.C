/***********************************************************************
/
/  GRID CLASS (COPY OVERLAPPING OVERLAPPING POTENTIAL FIELD)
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
#include <unordered_map>
#include <vector>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "EnzoDevicePool.h"
#include "EnzoExec.h"
#include "EnzoTarget.h"
#include "PotentialBatchTypes.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "communication.h"

Eint CopyPotentialFieldAverage = 0;

namespace {

using enzo::grav::PotDestDesc;
using enzo::grav::PotOverlapDesc;

struct PotBatchState {
  bool recording = false;
  std::unordered_map<grid *, std::size_t> dest_index;
  std::vector<PotDestDesc> dest_descs;
  std::vector<std::vector<PotOverlapDesc>> overlaps_by_dest;
};

PotBatchState &pot_batch_state() {
  static PotBatchState st;
  return st;
}

}  // namespace

namespace enzo::grav {

void ExtractCopyPotentialBatch(std::vector<PotDestDesc> &out_dests,
                               std::vector<PotOverlapDesc> &out_overlaps, Eint &out_max_n_shell) {
  out_dests.clear();
  out_overlaps.clear();
  out_max_n_shell = 0;

  PotBatchState &st = pot_batch_state();
  const bool was_recording = st.recording;
  st.recording = false;
  if (!was_recording || st.dest_descs.empty()) {
    st.dest_index.clear();
    st.dest_descs.clear();
    st.overlaps_by_dest.clear();
    return;
  }

  out_dests.reserve(st.dest_descs.size());
  for (std::size_t d = 0; d < st.dest_descs.size(); ++d) {
    const auto &ovs = st.overlaps_by_dest[d];
    if (ovs.empty()) {
      continue;
    }
    PotDestDesc dd = st.dest_descs[d];
    if (dd.d_dst == nullptr || dd.gdim0 < 2 || dd.gdim1 < 2 || dd.gdim2 < 2) {
      continue;
    }
    dd.n_shell = 2 * dd.gdim0 * dd.gdim1 + 2 * dd.gdim0 * (dd.gdim2 - 2) +
                 2 * (dd.gdim1 - 2) * (dd.gdim2 - 2);
    dd.ov_off = static_cast<Eint>(out_overlaps.size());
    dd.ov_cnt = static_cast<Eint>(ovs.size());
    for (const PotOverlapDesc &ov : ovs) {
      out_overlaps.push_back(ov);
    }
    if (dd.n_shell > out_max_n_shell) {
      out_max_n_shell = dd.n_shell;
    }
    out_dests.push_back(dd);
  }

  st.dest_index.clear();
  st.dest_descs.clear();
  st.overlaps_by_dest.clear();
}

}  // namespace enzo::grav

void grid::BeginCopyPotentialBatch() {
  PotBatchState &st = pot_batch_state();
  st.dest_index.clear();
  st.dest_descs.clear();
  st.overlaps_by_dest.clear();
  st.recording = enzo::target::gpu_active();
}

Eint grid::FlushCopyPotentialBatch() {
  std::vector<PotDestDesc> h_dests;
  std::vector<PotOverlapDesc> h_overlaps;
  Eint max_n_shell = 0;
  enzo::grav::ExtractCopyPotentialBatch(h_dests, h_overlaps, max_n_shell);

  const Eint ndest = static_cast<Eint>(h_dests.size());
  if (ndest == 0 || max_n_shell <= 0) {
    return SUCCESS;
  }

  const std::size_t dest_bytes = enzo::target::align_up_bytes(h_dests.size() * sizeof(PotDestDesc));
  const std::size_t ov_bytes =
      enzo::target::align_up_bytes(h_overlaps.size() * sizeof(PotOverlapDesc));
  const std::size_t slab_bytes = dest_bytes + ov_bytes;

  std::uint8_t *d_slab = nullptr;
  const PotDestDesc *d_dests = nullptr;
  const PotOverlapDesc *d_overlaps = nullptr;
  if (enzo::target::unified_memory_compiled()) {
    d_dests = h_dests.data();
    d_overlaps = h_overlaps.data();
  } else {
    d_slab = static_cast<std::uint8_t *>(enzo::device_pool::alloc_device_slab(slab_bytes));
    auto *d_d = reinterpret_cast<PotDestDesc *>(d_slab);
    auto *d_o = reinterpret_cast<PotOverlapDesc *>(d_slab + dest_bytes);
    enzo::device_pool::memcpy_h2d(d_d, h_dests.data(), h_dests.size() * sizeof(PotDestDesc), 0,
                                  enzo::target::FieldGroupIndex::kCount);
    enzo::device_pool::memcpy_h2d(d_o, h_overlaps.data(),
                                  h_overlaps.size() * sizeof(PotOverlapDesc), 0,
                                  enzo::target::FieldGroupIndex::kCount);
    d_dests = d_d;
    d_overlaps = d_o;
  }

  enzo::exec::ExecPolicy pol;
  pol.allow_gpu = true;
  enzo::exec::parallel_for_1d(ndest * max_n_shell, pol, [=](Eint w) {
    const Eint d = w / max_n_shell;
    const PotDestDesc &dd = d_dests[d];
    const Eint idx = w - d * max_n_shell;
    if (idx >= dd.n_shell) {
      return;
    }
    enzo::grav::apply_pot_boundary_shell_cell(dd, d_overlaps, idx, false, false);
  });

  if (d_slab != nullptr) {
    enzo::device_pool::free_device_slab(d_slab, slab_bytes);
  }
  return SUCCESS;
}

Eint grid::CopyPotentialField(grid *OtherGrid, FLOAT EdgeOffset[MAX_DIMENSION]) {
  /* Return if this doesn't involve us. */

  if (ProcessorNumber != MyProcessorNumber && OtherGrid->ProcessorNumber != MyProcessorNumber)
    return SUCCESS;

  /* declarations */

  Eint dim, OnlyBoundary = FALSE;

  /* Compute the left and right edges of this grid (including ghost zones). */
#ifdef UNUSED
  FLOAT AnyOffset = EdgeOffset[0] + EdgeOffset[1] + EdgeOffset[2];
#endif /* UNUSED */
  FLOAT GridLeft[MAX_DIMENSION], GridRight[MAX_DIMENSION];
  FLOAT OtherGridLeft[MAX_DIMENSION], OtherGridRight[MAX_DIMENSION];
  for (dim = 0; dim < GridRank; dim++) {
    GridLeft[dim] = GravitatingMassFieldLeftEdge[dim] + EdgeOffset[dim];
    GridRight[dim] =
        GridLeft[dim] + GravitatingMassFieldDimension[dim] * GravitatingMassFieldCellSize;
    if (CopyPotentialFieldAverage > 0) {
      OnlyBoundary = TRUE;
      OtherGridLeft[dim] =
          OtherGrid->GravitatingMassFieldLeftEdge[dim] + OtherGrid->GravitatingMassFieldCellSize;
      OtherGridRight[dim] = OtherGrid->GravitatingMassFieldLeftEdge[dim] +
                            (OtherGrid->GravitatingMassFieldDimension[dim] - 1) *
                                //	(OtherGrid->GravitatingMassFieldDimension[dim])*
                                OtherGrid->GravitatingMassFieldCellSize;
      //      OtherGridLeft[dim] = OtherGrid->CellLeftEdge[dim][0];
      //      OtherGridRight[dim] = OtherGrid->CellLeftEdge[dim][0] +
      //	OtherGrid->GridDimension[dim]*OtherGrid->CellWidth[dim][0];
    } else {
      OtherGridLeft[dim] = OtherGrid->GridLeftEdge[dim];
      OtherGridRight[dim] = OtherGrid->GridRightEdge[dim];
    }

    /* This little bit of logic makes sure that the outside edges of
       the cube get copied by modifying the OtherGrid edges.  Only do
       it if this is a periodic boundary copy in another dimension. */

#ifdef UNUSED
    if (fabs(AnyOffset) > 0 && EdgeOffset[dim] == 0) {
      if (enzo::nint((OtherGrid->GridLeftEdge[dim] - DomainLeftEdge[dim]) / CellWidth[dim][0]) == 0)
        OtherGridLeft[dim] = OtherGrid->CellLeftEdge[dim][0];
      FLOAT OtherGridRE = OtherGrid->CellLeftEdge[dim][0] +
                          OtherGrid->GridDimension[dim] * OtherGrid->CellWidth[dim][0];
      if (enzo::nint((OtherGridRE - DomainRightEdge[dim]) / CellWidth[dim][0]) == 0)
        OtherGridRight[dim] = OtherGridRE;
    }
#endif /* UNUSED */
  }

  /* Do a quick check to see if there is any overlap. */

  for (dim = 0; dim < GridRank; dim++)
    if (GridLeft[dim] >= OtherGridRight[dim] || GridRight[dim] <= OtherGridLeft[dim])
      return SUCCESS;

  /* There is some overlap, so copy overlapping region */

  FLOAT Left, Right;
  Eint Start[MAX_DIMENSION], End[MAX_DIMENSION];
  Eint StartOther[MAX_DIMENSION], Dim[MAX_DIMENSION];
  Eint OtherDim[MAX_DIMENSION];

  /* compute start and stop indicies of overlapping region for both this
     grid and the Other grid. */

  for (dim = 0; dim < MAX_DIMENSION; dim++) {
    Start[dim] = End[dim] = StartOther[dim] = 0;
    OtherDim[dim] = 1;
  }

  for (dim = 0; dim < GridRank; dim++)
    if (GridDimension[dim] > 1) {
      /* Compute left and right positions in problem space.
	 note: include buffer zones of this grid but not the other grid. */

      Left = enzo::max(GridLeft[dim], OtherGridLeft[dim]);
      Right = enzo::min(GridRight[dim], OtherGridRight[dim]);

      /* Convert this to index positions in this grid */

      Start[dim] = enzo::nint((Left - GridLeft[dim]) / CellWidth[dim][0]);
      End[dim] = enzo::nint((Right - GridLeft[dim]) / CellWidth[dim][0]) - 1;

      if (End[dim] - Start[dim] < 0)
        return SUCCESS;

      /* Compute index positions in the other grid */

      StartOther[dim] =
          enzo::nint((Left - OtherGrid->GravitatingMassFieldLeftEdge[dim]) / CellWidth[dim][0]);

      /* Copy dimensions into temporary space */

      OtherDim[dim] = OtherGrid->GravitatingMassFieldDimension[dim];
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
    CommunicationReceiveCallType[CommunicationReceiveIndex] = 9;
    for (dim = 0; dim < GridRank; dim++)
      CommunicationReceiveArgument[dim][CommunicationReceiveIndex] = EdgeOffset[dim];
  }
#endif /* USE_MPI */

  /* Copy data from other processor if needed (modify OtherDim and
     StartOther to reflect the fact that we are only coping part of
     the grid. */

  if (ProcessorNumber != OtherGrid->ProcessorNumber) {
    OtherGrid->CommunicationSendRegion(OtherGrid, ProcessorNumber, POTENTIAL_FIELD, NEW_ONLY,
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

  /* Copy zones */

  if (enzo::target::gpu_active()) {
    this->RequireOnDevice(enzo::target::kPotential, enzo::target::AccessMode::kReadWrite);
    Real *d_dst = this->GetDevicePotentialField();
    Real *d_src = nullptr;
    Real *d_tmp_other = nullptr;
    std::size_t tmp_bytes = 0;
    if (ProcessorNumber == OtherGrid->ProcessorNumber) {
      OtherGrid->RequireOnDevice(enzo::target::kPotential, enzo::target::AccessMode::kReadOnly);
      d_src = OtherGrid->GetDevicePotentialField();
      PotBatchState &bst = pot_batch_state();
      if (bst.recording && OnlyBoundary == TRUE && GridRank == 3 &&
          GravitatingMassFieldDimension[0] >= 2 && GravitatingMassFieldDimension[1] >= 2 &&
          GravitatingMassFieldDimension[2] >= 2 && d_dst != nullptr && d_src != nullptr) {
        auto it = bst.dest_index.find(this);
        std::size_t slot = 0;
        if (it == bst.dest_index.end()) {
          slot = bst.dest_descs.size();
          bst.dest_index.emplace(this, slot);
          PotDestDesc dd{};
          dd.d_dst = d_dst;
          dd.gdim0 = GravitatingMassFieldDimension[0];
          dd.gdim1 = GravitatingMassFieldDimension[1];
          dd.gdim2 = GravitatingMassFieldDimension[2];
          bst.dest_descs.push_back(dd);
          bst.overlaps_by_dest.emplace_back();
        } else {
          slot = it->second;
        }
        PotOverlapDesc ov{};
        ov.d_src = d_src;
        ov.s0 = Start[0];
        ov.s1 = Start[1];
        ov.s2 = Start[2];
        ov.d0 = Dim[0];
        ov.d1 = Dim[1];
        ov.d2 = Dim[2];
        ov.so0 = StartOther[0];
        ov.so1 = StartOther[1];
        ov.so2 = StartOther[2];
        ov.odim0 = OtherDim[0];
        ov.odim1 = OtherDim[1];
        ov.do_avg = (CopyPotentialFieldAverage == 2) ? 1 : 0;
        bst.overlaps_by_dest[slot].push_back(ov);
        return SUCCESS;
      }
    } else {
      tmp_bytes = static_cast<std::size_t>(OtherDim[0]) * OtherDim[1] * OtherDim[2] * sizeof(Real);
      if (enzo::target::unified_memory_compiled()) {
        d_src = OtherGrid->PotentialField;
      } else {
        d_tmp_other = static_cast<Real *>(enzo::device_pool::alloc_device_slab(tmp_bytes));
        enzo::device_pool::memcpy_h2d(d_tmp_other, OtherGrid->PotentialField, tmp_bytes, 0,
                                      enzo::target::FieldGroupIndex::kPotential);
        d_src = d_tmp_other;
      }
    }
    const Eint d0 = Dim[0], d1 = Dim[1], d2 = Dim[2];
    const Eint s0 = Start[0], s1 = Start[1], s2 = Start[2];
    const Eint so0 = StartOther[0], so1 = StartOther[1], so2 = StartOther[2];
    const Eint gdim0 = GravitatingMassFieldDimension[0];
    const Eint gdim1 = GravitatingMassFieldDimension[1];
    const Eint gdim2 = GravitatingMassFieldDimension[2];
    const Eint odim0 = OtherDim[0], odim1 = OtherDim[1];
    const Eint rank = GridRank;
    const bool only_bnd = (OnlyBoundary == TRUE);
    const bool do_avg = (CopyPotentialFieldAverage == 2);
    const Eint plane = d0 * d1;
    const Eint total = plane * d2;
    enzo::exec::ExecPolicy pol;
    pol.allow_gpu = true;
    enzo::exec::parallel_for_1d(total, pol, [=](Eint idx) {
      const Eint k = idx / plane;
      const Eint rem = idx - k * plane;
      const Eint j = rem / d0;
      const Eint i = rem - j * d0;
      if (only_bnd) {
        const bool on_jk = (rank > 1 && (j + s1 == 0 || j + s1 == gdim1 - 1)) ||
                           (rank > 2 && (k + s2 == 0 || k + s2 == gdim2 - 1));
        if (!on_jk) {
          const bool on_x_left = (s0 == 0 && i == 0);
          const bool on_x_right = (s0 + d0 == gdim0 && i == d0 - 1);
          if (!on_x_left && !on_x_right)
            return;
        }
      }
      const std::size_t tidx =
          (static_cast<std::size_t>(k + s2) * gdim1 + static_cast<std::size_t>(j + s1)) * gdim0 +
          static_cast<std::size_t>(i + s0);
      const std::size_t oidx =
          (static_cast<std::size_t>(k + so2) * odim1 + static_cast<std::size_t>(j + so1)) * odim0 +
          static_cast<std::size_t>(i + so0);
      d_dst[tidx] = do_avg ? (Real(0.5) * (d_dst[tidx] + d_src[oidx])) : d_src[oidx];
    });
    if (d_tmp_other != nullptr) {
      enzo::device_pool::free_device_slab(d_tmp_other, tmp_bytes);
    }
  } else {
    Eint i, j, k, thisindex, otherindex, OnBoundary;
    for (k = 0; k < Dim[2]; k++)
      for (j = 0; j < Dim[1]; j++) {
        thisindex = ((k + Start[2]) * GravitatingMassFieldDimension[1] + (j + Start[1])) *
                        GravitatingMassFieldDimension[0] +
                    Start[0];
        otherindex = (0 + StartOther[0]) + (j + StartOther[1]) * OtherDim[0] +
                     (k + StartOther[2]) * OtherDim[0] * OtherDim[1];

        /* Determine if we are on the j or k boundary. */

        OnBoundary = FALSE;
        if (GridRank > 1 &&
            (j + Start[1] == 0 || j + Start[1] == GravitatingMassFieldDimension[1] - 1))
          OnBoundary = TRUE;
        if (GridRank > 2 &&
            (k + Start[2] == 0 || k + Start[2] == GravitatingMassFieldDimension[2] - 1))
          OnBoundary = TRUE;

        if (OnlyBoundary == TRUE && OnBoundary == FALSE) {
          /* Only copy the endpoints. */

          if (CopyPotentialFieldAverage == 2) {
            if (Start[0] == 0)
              PotentialField[thisindex] =
                  0.5 * (PotentialField[thisindex] + OtherGrid->PotentialField[otherindex]);
            if (Start[0] + Dim[0] == GravitatingMassFieldDimension[0])
              PotentialField[thisindex + Dim[0] - 1] =
                  0.5 * (PotentialField[thisindex + Dim[0] - 1] +
                         OtherGrid->PotentialField[otherindex + Dim[0] - 1]);
          } else {
            if (Start[0] == 0)
              PotentialField[thisindex] = OtherGrid->PotentialField[otherindex];
            if (Start[0] + Dim[0] == GravitatingMassFieldDimension[0])
              PotentialField[thisindex + Dim[0] - 1] =
                  OtherGrid->PotentialField[otherindex + Dim[0] - 1];
          }

        } else {
          /* Copy the whole line. */

          if (CopyPotentialFieldAverage == 2)
            for (i = 0; i < Dim[0]; i++, thisindex++, otherindex++)
              PotentialField[thisindex] =
                  0.5 * (PotentialField[thisindex] + OtherGrid->PotentialField[otherindex]);
          else
            for (i = 0; i < Dim[0]; i++, thisindex++, otherindex++)
              PotentialField[thisindex] = OtherGrid->PotentialField[otherindex];
        }
      }
  }

  /* Clean up if we have transfered data. */

  if (MyProcessorNumber != OtherGrid->ProcessorNumber)
    OtherGrid->DeleteAllFields();

  return SUCCESS;
}
