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
#include <cstring>
#include <map>
#include <optional>
#include <unordered_map>
#include <vector>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "EnzoBoxGeometry.h"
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
#include "FastSiblingLocator.h"
#include "Hierarchy.h"
#include "TopGridData.h"
#include "communication.h"
#include "mpi/EnzoMpiExchange.h"
#include "mpi/EnzoMpiNeighborhood.h"

int CopyPotentialFieldAverage = 0;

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

// Computes the 3D overlap index box (Start, Dim in dst; StartOther, OtherDim in src) between
// dst's GravitatingMassField shifted by EdgeOffset (code length units) and either src's
// 1-cell-inset GravitatingMassField (when only_boundary is true) or src's active grid domain.
// Returns false if disjoint or zero-width along any active axis. Host-only; assumes uniform dx.
bool compute_potential_overlap_box(grid *dst, grid *src, const FLOAT EdgeOffset[MAX_DIMENSION],
                                   bool only_boundary, int Start[MAX_DIMENSION],
                                   int Dim[MAX_DIMENSION], int StartOther[MAX_DIMENSION],
                                   int OtherDim[MAX_DIMENSION]) {
  const int rank = dst->GetGridRank();
  FLOAT GridLeft[MAX_DIMENSION], GridRight[MAX_DIMENSION];
  FLOAT OtherGridLeft[MAX_DIMENSION], OtherGridRight[MAX_DIMENSION];
  const FLOAT dst_dx = dst->ReturnGravitatingMassFieldCellSize();
  const FLOAT src_dx = src->ReturnGravitatingMassFieldCellSize();
  for (int dim = 0; dim < rank; ++dim) {
    GridLeft[dim] = dst->ReturnGravitatingMassFieldLeftEdge(dim) + EdgeOffset[dim];
    GridRight[dim] = GridLeft[dim] + dst->ReturnGravitatingMassFieldDimension(dim) * dst_dx;
    if (only_boundary) {
      OtherGridLeft[dim] = src->ReturnGravitatingMassFieldLeftEdge(dim) + src_dx;
      OtherGridRight[dim] = src->ReturnGravitatingMassFieldLeftEdge(dim) +
                            (src->ReturnGravitatingMassFieldDimension(dim) - 1) * src_dx;
    } else {
      OtherGridLeft[dim] = src->GetGridLeftEdge(dim);
      OtherGridRight[dim] = src->GetGridRightEdge(dim);
    }
    if (GridLeft[dim] >= OtherGridRight[dim] || GridRight[dim] <= OtherGridLeft[dim]) {
      return false;
    }
  }
  // Default inactive axes to unit extent, then map the intersecting physical span to cell indices.
  for (int dim = 0; dim < MAX_DIMENSION; ++dim) {
    Start[dim] = 0;
    Dim[dim] = 1;
    StartOther[dim] = 0;
    OtherDim[dim] = 1;
  }
  for (int dim = 0; dim < rank; ++dim) {
    if (dst->GetGridDimension(dim) > 1) {
      const FLOAT Left = enzo::max(GridLeft[dim], OtherGridLeft[dim]);
      const FLOAT Right = enzo::min(GridRight[dim], OtherGridRight[dim]);
      const FLOAT cw = dst->GetCellWidth(dim, 0);
      Start[dim] = enzo::nint((Left - GridLeft[dim]) / cw);
      const int End = enzo::nint((Right - GridLeft[dim]) / cw) - 1;
      if (End - Start[dim] < 0) {
        return false;
      }
      Dim[dim] = End - Start[dim] + 1;
      StartOther[dim] = enzo::nint((Left - src->ReturnGravitatingMassFieldLeftEdge(dim)) / cw);
      OtherDim[dim] = src->ReturnGravitatingMassFieldDimension(dim);
    }
  }
  return true;
}

// Compacts per-destination potential overlap vectors into flat device-ready PotDestDesc and
// PotOverlapDesc arrays, computing each destination's 1-cell outer shell count via
// HollowShell3D::make_symmetric and tracking out_max_n_shell for strided GPU launch. When
// src_ov_buf_off is provided, remaps per-overlap staging offsets into out_ov_buf_off. Host-only;
// clears dest_descs and overlaps_by_dest on exit.
void finalize_pot_dests(std::vector<PotDestDesc> &dest_descs,
                        std::vector<std::vector<PotOverlapDesc>> &overlaps_by_dest,
                        std::vector<PotDestDesc> &out_dests,
                        std::vector<PotOverlapDesc> &out_overlaps, int &out_max_n_shell,
                        std::vector<std::size_t> *src_ov_buf_off,
                        std::vector<std::size_t> *out_ov_buf_off) {
  out_dests.clear();
  out_overlaps.clear();
  if (out_ov_buf_off != nullptr) {
    out_ov_buf_off->clear();
  }
  out_max_n_shell = 0;
  out_dests.reserve(dest_descs.size());
  std::size_t flat_in = 0;
  std::vector<std::size_t> ov_base(dest_descs.size(), 0);
  if (src_ov_buf_off != nullptr) {
    // Drop empty or sub-2-cell grids; pack active destinations and record max shell extent.
    for (std::size_t d = 0; d < dest_descs.size(); ++d) {
      ov_base[d] = flat_in;
      flat_in += overlaps_by_dest[d].size();
    }
  }
  // Drop empty or sub-2-cell grids; pack active destinations and record max shell extent.
  for (std::size_t d = 0; d < dest_descs.size(); ++d) {
    const auto &ovs = overlaps_by_dest[d];
    if (ovs.empty()) {
      continue;
    }
    PotDestDesc dd = dest_descs[d];
    if (dd.d_dst == nullptr || dd.gdim0 < 2 || dd.gdim1 < 2 || dd.gdim2 < 2) {
      continue;
    }
    dd.n_shell =
        enzo::shell3d::HollowShell3D::make_symmetric(dd.gdim0, dd.gdim1, dd.gdim2, 1).count();
    dd.ov_off = static_cast<int>(out_overlaps.size());
    dd.ov_cnt = static_cast<int>(ovs.size());
    for (std::size_t oi = 0; oi < ovs.size(); ++oi) {
      out_overlaps.push_back(ovs[oi]);
      if (src_ov_buf_off != nullptr && out_ov_buf_off != nullptr) {
        out_ov_buf_off->push_back((*src_ov_buf_off)[ov_base[d] + oi]);
      }
    }
    if (dd.n_shell > out_max_n_shell) {
      out_max_n_shell = dd.n_shell;
    }
    out_dests.push_back(dd);
  }
  dest_descs.clear();
  overlaps_by_dest.clear();
}

// Ends the thread-local potential batch recording session and compacts all accumulated local
// boundary overlaps into contiguous host descriptor vectors via finalize_pot_dests. Host-only;
// resets PotBatchState::recording even when no overlaps were recorded.
void ExtractCopyPotentialBatch(std::vector<PotDestDesc> &out_dests,
                               std::vector<PotOverlapDesc> &out_overlaps, int &out_max_n_shell) {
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
  st.dest_index.clear();
  finalize_pot_dests(st.dest_descs, st.overlaps_by_dest, out_dests, out_overlaps, out_max_n_shell);
}

// Executes a batched GPU outer-shell potential copy/average pass across ndest destination grids
// using a strided 1D parallel_for_1d over ndest * max_n_shell work items. Allocates a single
// aligned EnzoDevicePool slab for h_dests and h_overlaps on discrete GPUs (or aliases host
// pointers under unified memory). Requires destination and source kPotential on device.
int ApplyPotentialBatchDevice(const PotDestDesc *h_dests, int ndest,
                              const PotOverlapDesc *h_overlaps, int noverlaps, int max_n_shell,
                              bool override_do_avg, bool do_avg_override) {
  if (ndest <= 0 || noverlaps <= 0 || max_n_shell <= 0) {
    return SUCCESS;
  }
  const std::size_t dest_raw_bytes = static_cast<std::size_t>(ndest) * sizeof(PotDestDesc);
  const std::size_t ov_raw_bytes = static_cast<std::size_t>(noverlaps) * sizeof(PotOverlapDesc);
  const std::size_t dest_bytes = enzo::target::align_up_bytes(dest_raw_bytes);
  const std::size_t ov_bytes = enzo::target::align_up_bytes(ov_raw_bytes);
  const std::size_t slab_bytes = dest_bytes + ov_bytes;

  std::uint8_t *d_slab = nullptr;
  const PotDestDesc *d_dests = nullptr;
  const PotOverlapDesc *d_overlaps = nullptr;
  if (enzo::target::unified_memory_compiled()) {
    d_dests = h_dests;
    d_overlaps = h_overlaps;
  } else {
    d_slab = static_cast<std::uint8_t *>(enzo::device_pool::alloc_device_slab(slab_bytes));
    auto *d_d = reinterpret_cast<PotDestDesc *>(d_slab);
    auto *d_o = reinterpret_cast<PotOverlapDesc *>(d_slab + dest_bytes);
    enzo::device_pool::memcpy_h2d(d_d, h_dests, dest_raw_bytes, 0,
                                  enzo::target::FieldGroupIndex::kCount);
    enzo::device_pool::memcpy_h2d(d_o, h_overlaps, ov_raw_bytes, 0,
                                  enzo::target::FieldGroupIndex::kCount);
    d_dests = d_d;
    d_overlaps = d_o;
  }

  // Launch a uniform-stride 1D grid over (dest, shell_idx); excess threads exit early.
  enzo::exec::ExecPolicy pol;
  pol.allow_gpu = true;
  const std::int64_t stride_shell = static_cast<std::int64_t>(max_n_shell);
  enzo::exec::parallel_for_1d(
      static_cast<std::int64_t>(ndest) * stride_shell, pol, [=](std::int64_t w) {
        const int d = static_cast<int>(w / stride_shell);
        const PotDestDesc &dd = d_dests[d];
        const int idx = static_cast<int>(w - static_cast<std::int64_t>(d) * stride_shell);
        if (idx >= dd.n_shell) {
          return;
        }
        enzo::grav::apply_pot_boundary_shell_cell(dd, d_overlaps, idx, override_do_avg,
                                                  do_avg_override);
      });

  if (d_slab != nullptr) {
    enzo::device_pool::free_device_slab(d_slab, slab_bytes);
  }
  return SUCCESS;
}

}  // namespace enzo::grav

void grid::BeginCopyPotentialBatch() {
  PotBatchState &st = pot_batch_state();
  st.dest_index.clear();
  st.dest_descs.clear();
  st.overlaps_by_dest.clear();
  st.recording = enzo::target::gpu_active();
}

// Drains the active PotBatchState recording queue and dispatches the batched GPU outer-shell
// boundary potential kernel via ApplyPotentialBatchDevice.
int grid::FlushCopyPotentialBatch() {
  std::vector<PotDestDesc> h_dests;
  std::vector<PotOverlapDesc> h_overlaps;
  int max_n_shell = 0;
  enzo::grav::ExtractCopyPotentialBatch(h_dests, h_overlaps, max_n_shell);
  return enzo::grav::ApplyPotentialBatchDevice(h_dests.data(), static_cast<int>(h_dests.size()),
                                               h_overlaps.data(),
                                               static_cast<int>(h_overlaps.size()), max_n_shell);
}

#ifdef USE_MPI
namespace {
// Out-of-line helper so Clang 19 OpenMP offload keeps GPU lambda ordinals stable.
void stage_copy_potential_receive(grid *self, grid *other_grid, FLOAT edge_offset[MAX_DIMENSION],
                                  int rank) {
  enzo::mpi::stage_grid_edge_offset_receive(
      self, other_grid, edge_offset, rank, 9, /*parallel_safe=*/true, /*g2_readonly=*/false,
      [](grid *s, grid *o, FLOAT eo[MAX_DIMENSION]) { return s->CopyPotentialField(o, eo); });
}
}  // namespace
#endif /* USE_MPI */

// Purpose: Copies or 0.5-averages overlapping gravitational potential zones from
// OtherGrid->PotentialField into this->PotentialField shifted by EdgeOffset (code length units),
// used during subgrid potential boundary sweeps on AMR levels > 0.
//
// Physics & Mode: CopyPotentialFieldAverage == 0 copies OtherGrid's active grid box into all
// overlapping cells of this grid (including ghost zones). Values > 0 enable OnlyBoundary mode,
// restricting sources to OtherGrid's 1-cell-inset GravitatingMassField and updating only this
// grid's 1-cell outer boundary shell (1 = overwrite, 2 = average 0.5 * (dst + src)).
//
// Algorithm Steps:
//   Step 1: Compute shifted destination and source bounding boxes and exit if disjoint.
//   Step 2: Map the physical overlap interval to integer cell ranges on both grids.
//   Step 3: Execute MPI CommunicationSendRegion for POTENTIAL_FIELD when grids differ in rank.
//   Step 4: On GPU, record local 3D boundary overlaps into PotBatchState or launch the 1D
//           device copy/average kernel (staging remote host buffers if not unified memory).
//   Step 5: On CPU, apply boundary-endpoint or full-line copy/average loops and free temporary
//           off-rank OtherGrid fields.
//
// Residency & Invariants: Honors CommunicationDirection (POST_RECEIVE, SEND, RECEIVE); GPU
// paths require kPotential on device; remote OtherGrid fields are deleted after consumption.
int grid::CopyPotentialField(grid *OtherGrid, FLOAT EdgeOffset[MAX_DIMENSION]) {
  /* Return if this doesn't involve us. */

  if (ProcessorNumber != MyProcessorNumber && OtherGrid->ProcessorNumber != MyProcessorNumber)
    return SUCCESS;

  /* declarations */

  int dim, OnlyBoundary = FALSE;

  // Step 1: Compute shifted destination and source bounding boxes and check for overlap.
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
  }

  /* Do a quick check to see if there is any overlap. */

  for (dim = 0; dim < GridRank; dim++)
    if (GridLeft[dim] >= OtherGridRight[dim] || GridRight[dim] <= OtherGridLeft[dim])
      return SUCCESS;

  /* There is some overlap, so copy overlapping region */

  FLOAT Left, Right;
  int Start[MAX_DIMENSION], End[MAX_DIMENSION];
  int StartOther[MAX_DIMENSION], Dim[MAX_DIMENSION];
  int OtherDim[MAX_DIMENSION];

  // Step 2: Convert the overlapping physical span into cell index ranges on both grids.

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
      ProcessorNumber != OtherGrid->ProcessorNumber && MyProcessorNumber == ProcessorNumber) {
    stage_copy_potential_receive(this, OtherGrid, EdgeOffset, GridRank);
  }
#endif /* USE_MPI */

  // Step 3: Transfer POTENTIAL_FIELD from OtherGrid's rank when grids reside on different ranks.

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

  // Step 4: Execute GPU batch recording or direct device copy, or fall back to CPU loops.

  if (enzo::target::gpu_active()) {
    this->RequireOnDevice(enzo::target::kPotential, enzo::target::AccessMode::kReadWrite);
    Real *d_dst = this->GetDevicePotentialField();
    Real *d_src = nullptr;
    std::optional<enzo::device_pool::ScopedStagingBuffer> remote_stage;
    if (ProcessorNumber == OtherGrid->ProcessorNumber) {
      OtherGrid->RequireOnDevice(enzo::target::kPotential, enzo::target::AccessMode::kReadOnly);
      d_src = OtherGrid->GetDevicePotentialField();
      PotBatchState &bst = pot_batch_state();
      if (bst.recording && OnlyBoundary == TRUE && GridRank == 3 &&
          GravitatingMassFieldDimension[0] >= 2 && GravitatingMassFieldDimension[1] >= 2 &&
          GravitatingMassFieldDimension[2] >= 2 && d_dst != nullptr && d_src != nullptr) {
        // Enqueue local 3D outer-shell overlap for deferred batched kernel execution.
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
      // Stage off-rank host PotentialField data to the device unless unified memory is active.
      const std::size_t tmp_bytes =
          static_cast<std::size_t>(OtherDim[0]) * OtherDim[1] * OtherDim[2] * sizeof(Real);
      if (enzo::target::unified_memory_compiled()) {
        d_src = OtherGrid->PotentialField;
      } else {
        remote_stage.emplace(tmp_bytes);
        std::memcpy(remote_stage->host(), OtherGrid->PotentialField, tmp_bytes);
        remote_stage->upload(tmp_bytes, 0, enzo::target::FieldGroupIndex::kPotential);
        d_src = reinterpret_cast<Real *>(remote_stage->device());
      }
    }
    // Flatten the 3D overlap box onto 1D device threads, skipping interior cells if OnlyBoundary.
    const int d0 = Dim[0], d1 = Dim[1], d2 = Dim[2];
    const int s0 = Start[0], s1 = Start[1], s2 = Start[2];
    const int so0 = StartOther[0], so1 = StartOther[1], so2 = StartOther[2];
    const int gdim0 = GravitatingMassFieldDimension[0];
    const int gdim1 = GravitatingMassFieldDimension[1];
    const int gdim2 = GravitatingMassFieldDimension[2];
    const int odim0 = OtherDim[0], odim1 = OtherDim[1];
    const int rank = GridRank;
    const bool only_bnd = (OnlyBoundary == TRUE);
    const bool do_avg = (CopyPotentialFieldAverage == 2);
    const int plane = d0 * d1;
    const int total = plane * d2;
    // Launch a uniform-stride 1D grid over (dest, shell_idx); excess threads exit early.
    enzo::exec::ExecPolicy pol;
    pol.allow_gpu = true;
    enzo::exec::parallel_for_1d(total, pol, [=](int idx) {
      const int k = idx / plane;
      const int rem = idx - k * plane;
      const int j = rem / d0;
      const int i = rem - j * d0;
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
  } else {
    // Step 5: CPU path copies or averages either outer boundary endpoints or full scanlines.
    int i, j, k, thisindex, otherindex, OnBoundary;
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
