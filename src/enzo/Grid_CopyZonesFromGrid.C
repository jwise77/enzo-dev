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
#include <algorithm>
#include <cstdint>
#include <cstring>
#include <map>
#include <optional>
#include <unordered_map>
#include <vector>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "EnzoBatchExec.h"
#include "EnzoBoxGeometry.h"
#include "EnzoDevicePool.h"
#include "EnzoDeviceStaging.h"
#include "EnzoExec.h"
#include "EnzoGravXrank.h"
#include "EnzoOpenMP.h"
#include "EnzoTarget.h"
#include "MhdCtDeviceKernels.h"
#include "graph/RhDeviceKernels.h"
#if defined(ENZO_GPU_GRAPHS)
#include "graph/SbcGraphRuntime.h"
#endif
#include "mpi/EnzoMpi.h"
#include "mpi/EnzoMpiGpuIpcP2P.h"
#include "typedefs.h"
#include "EnzoHydroConfig.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "communication.h"
#include "mpi/EnzoMpiExchange.h"
#include "mpi/EnzoMpiNeighborhood.h"

extern "C" void FORTRAN_NAME(copy3drel)(Real *source, Real *dest, int *dim1, int *dim2, int *dim3,
                                        int *sdim1, int *sdim2, int *sdim3, int *ddim1, int *ddim2,
                                        int *ddim3, int *sstart1, int *sstart2, int *sstart3,
                                        int *dstart1, int *dstart2, int *dstart3);

// Copies a contiguous baryon field range [FieldStart, FieldEnd) from the active
// region of OtherGrid into the full region (including ghost zones) of this grid.
//
// Inputs and units: EdgeOffset, CellLeftEdge, CellWidth, and GridLeft/RightEdge
// use code coordinates (FLOAT/Coord); FieldEnd < 0 or > NumberOfBaryonFields
// clamps to NumberOfBaryonFields. Both grids must share CellWidth[dim][0] so
// enzo::nint maps overlap edges onto exact cell indices.
//
// Algorithm steps:
//   Step 1: Verify rank locality and clamp the requested field slice.
//   Step 2: Compute the shifted bounding box and discrete overlap extents.
//   Step 3: Copy the overlap via a flat 1D GPU slab kernel or CPU copy3drel.
//   Step 4: Propagate TRANSFER radiation dirty flags when present.
//
// Residency: rank-local only; acquires kBaryons on device (read-only on
// OtherGrid, read-write on this) when gpu_active() is true.
int grid::CopyZonesFromGridFields(grid *OtherGrid, FLOAT EdgeOffset[MAX_DIMENSION], int FieldStart,
                                  int FieldEnd) {
  // Step 1: Verify both grids reside locally and clamp [FieldStart, FieldEnd).
  if (ProcessorNumber != MyProcessorNumber || OtherGrid->ProcessorNumber != MyProcessorNumber)
    return SUCCESS;

  if (NumberOfBaryonFields == 0)
    return SUCCESS;

  const int f_begin = enzo::max(FieldStart, int(0));
  const int f_end =
      (FieldEnd < 0 || FieldEnd > NumberOfBaryonFields) ? NumberOfBaryonFields : FieldEnd;
  if (f_begin >= f_end)
    return SUCCESS;

  // Step 2: Shift this grid's full box (including ghosts) by EdgeOffset and test
  // for overlap against OtherGrid's active region.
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

  // Map the physical overlap onto cell indices in this grid (Start..End) and
  // OtherGrid (StartOther), leaving inactive dimensions at unit extent.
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

  // Step 3: Copy overlapping cells on GPU using a flat 4D (field, k, j, i)
  // index space with 64-bit slab strides, or fall back to CPU copy3drel.
  if (enzo::target::gpu_active()) {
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
    // Use std::size_t for field*stride so multi-field slab offsets never wrap
    // 32-bit int; unflatten_3d_plane extracts local (i, j, k) inside the box.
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
      OtherGrid->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
      this->RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
    }
    for (int field = f_begin; field < f_end; field++) {
      FORTRAN_NAME(copy3drel)(OtherGrid->BaryonField[field], BaryonField[field], Dim, Dim + 1,
                              Dim + 2, OtherDim, OtherDim + 1, OtherDim + 2, GridDimension,
                              GridDimension + 1, GridDimension + 2, StartOther, StartOther + 1,
                              StartOther + 2, Start, Start + 1, Start + 2);
    }
  }
  // Step 4: Propagate RT and H2 dissociation dirty flags to the destination.
#ifdef TRANSFER
  if (OtherGrid->RTFieldsDirty || OtherGrid->HasRadiation)
    this->MarkRTFieldsDirty();
  if (OtherGrid->kdissH2IDirty || OtherGrid->kdissH2IActiveNonZero)
    this->MarkKdissH2IDirty();
#endif
  return SUCCESS;
}

namespace {

struct RawXrankCopy {
  grid *src = nullptr;
  grid *dst = nullptr;
  int s0 = 0, s1 = 0, s2 = 0;
  int ds0 = 0, ds1 = 0, ds2 = 0;
  int d0 = 0, d1 = 0, d2 = 0;
  int nbf = 0;
  std::size_t elems = 0;
  std::size_t buf_off = 0;
};

struct XrankPackDesc {
  const Real *src_slab = nullptr;
  std::size_t src_stride = 0;
  int sdim0 = 1, sdim1 = 1;
  int s0 = 0, s1 = 0, s2 = 0;
  int d0 = 1, d1 = 1, d2 = 1;
  int plane = 1, box = 0, nbf = 0;
  std::size_t buf_off = 0;
};

struct XrankUnpackDesc {
  Real *dst_slab = nullptr;
  std::size_t dst_stride = 0;
  int ddim0 = 1, ddim1 = 1;
  int ds0 = 0, ds1 = 0, ds2 = 0;
  int d0 = 1, d1 = 1, d2 = 1;
  int plane = 1, box = 0, nbf = 0;
  std::size_t buf_off = 0;
};

using CopyZoneBoxDesc = enzo::rh_dev::CopyZoneBoxDesc;

}  // namespace

// Batched level-rebuild transfer that copies overlapping baryon sub-boxes from
// old grids to new grids for both rank-local (local_pairs) and cross-rank
// (remote_pairs) pairs in one coalesced pass.
//
// Geometry and units: compute_cz_geom assumes 3D grids with identical
// NumberOfBaryonFields, zero EdgeOffset, and matching CellWidth[dim][0] in code
// coordinates, intersecting src's active region with dst's full domain (ghosts
// included) via intersect_boxes_3d.
//
// Algorithm steps (host path: Steps 1-7; GPU path: Steps 8-11):
//   Step 1: Define 3D overlap helper and destination-grouped local OpenMP copy
//           scheduler (field-chunked on small levels, LPT-sorted).
//   Step 2: Bucket host remote pairs by peer rank into contiguous PeerSpan
//           offsets, size persistent static buffers, and set TRANSFER flags.
//   Step 3: Post large-count-safe MPI_Irecv spans on Tag::kCopyZonesFromOldGrids.
//   Step 4: Pack outbound host sub-boxes in parallel with OpenMP.
//   Step 5: Post large-count-safe MPI_Isend spans.
//   Step 6: Overlap rank-local OpenMP copies while MPI transfers are in flight.
//   Step 7: Wait with MPI_Waitall and unpack destination-grouped tasks in
//           parallel without racing on shared (dst, field) slices.
//   Step 8: On GPU, bucket remote pairs by sorted peer rank, require kBaryons
//           on device, and allocate SendRecvSlabPair staging buffers.
//   Step 9: Pre-post MPI_Irecv spans, pack outbound sub-boxes on GPU via
//           StagingPack and for_each_tile_offsets_batch<256>, and sync D2H.
//   Step 10: Post coalesced P2P sends overlapped with rank-local device
//            copies (CopyZonesFromOldGridsBatchDevice).
//   Step 11: Wait, upload one coalesced H2D receive buffer, and scatter into
//            destination kBaryons slabs via for_each_tile_offsets_batch<256>.
//
// Concurrency and residency: host send/recv vectors are function-static and
// single-threaded (host main thread only). OpenMP tasks isolate disjoint
// (dst, field) slices and trap exceptions with ParallelExceptionGuard. Remote
// destination ties preserve bucket order via deterministic (dst ptr, index)
// sorting. GPU path keeps baryon slabs on device except for the two coalesced
// staging transfers.
int grid::CopyZonesFromOldGridsBatch(const LocalCopyPair *local_pairs, int local_count,
                                     [[maybe_unused]] const LocalCopyPair *remote_pairs,
                                     [[maybe_unused]] int remote_count) {
  // Step 1: Define 3D overlap geometry (cross-rank MPI) and local OpenMP copy
  // scheduler used on both the immediate-local and overlapped-MPI host paths.
#ifdef USE_MPI
  auto compute_cz_geom = [](const grid *src, const grid *dst, int Start[MAX_DIMENSION],
                            int StartOther[MAX_DIMENSION], int Dim[MAX_DIMENSION]) -> bool {
    if (src == NULL || dst == NULL || dst->NumberOfBaryonFields <= 0 || dst->GridRank != 3 ||
        src->GridRank != 3 || src->NumberOfBaryonFields != dst->NumberOfBaryonFields) {
      return false;
    }
    FLOAT GridLeft[MAX_DIMENSION], GridRight[MAX_DIMENSION];
    int dst_lo[3] = {0, 0, 0};
    int dst_hi[3] = {0, 0, 0};
    int src_in_dst_lo[3] = {0, 0, 0};
    int src_in_dst_hi[3] = {0, 0, 0};
    for (int dim = 0; dim < dst->GridRank; ++dim) {
      GridLeft[dim] = dst->CellLeftEdge[dim][0];
      GridRight[dim] = dst->CellLeftEdge[dim][dst->GridDimension[dim] - 1] +
                       dst->CellWidth[dim][dst->GridDimension[dim] - 1];
      if (GridLeft[dim] >= src->GridRightEdge[dim] || GridRight[dim] <= src->GridLeftEdge[dim]) {
        return false;
      }
      if (dst->GridDimension[dim] > 1) {
        const FLOAT dx = dst->CellWidth[dim][0];
        dst_hi[dim] = dst->GridDimension[dim] - 1;
        src_in_dst_lo[dim] = enzo::nint((src->GridLeftEdge[dim] - GridLeft[dim]) / dx);
        src_in_dst_hi[dim] = enzo::nint((src->GridRightEdge[dim] - GridLeft[dim]) / dx) - 1;
      }
    }
    // Intersect dst's full index box against src's active box in dst index
    // space, then compute the corresponding StartOther offset in src.
    int ov_lo[3] = {0, 0, 0};
    int ov_hi[3] = {0, 0, 0};
    if (!enzo::geo::intersect_boxes_3d(dst_lo, dst_hi, src_in_dst_lo, src_in_dst_hi, ov_lo,
                                       ov_hi)) {
      return false;
    }
    for (int dim = 0; dim < MAX_DIMENSION; ++dim) {
      Start[dim] = 0;
      StartOther[dim] = 0;
      Dim[dim] = 1;
    }
    for (int dim = 0; dim < dst->GridRank; ++dim) {
      if (dst->GridDimension[dim] > 1) {
        const FLOAT Left = enzo::max(GridLeft[dim], src->GridLeftEdge[dim]);
        Start[dim] = ov_lo[dim];
        Dim[dim] = ov_hi[dim] - ov_lo[dim] + 1;
        StartOther[dim] = enzo::nint((Left - src->CellLeftEdge[dim][0]) / dst->CellWidth[dim][0]);
      }
    }
    return true;
  };
#endif  // USE_MPI

  if (!enzo::target::gpu_active()) {
    // Group local pairs by destination grid so parallel tasks never contend on
    // the same (dst, field) slab slice.
    auto run_local_host_copies = [&]() {
      if (local_count <= 0 || local_pairs == NULL)
        return;
      std::unordered_map<grid *, std::vector<grid *>> local_by_dest;
      local_by_dest.reserve(static_cast<std::size_t>(local_count) * 2);
      std::vector<grid *> dest_list;
      dest_list.reserve(static_cast<std::size_t>(local_count));
      for (int p = 0; p < local_count; ++p) {
        grid *src = local_pairs[p].src;
        grid *dst = local_pairs[p].dst;
        if (src == NULL || dst == NULL)
          continue;
        auto &srcs = local_by_dest[dst];
        if (srcs.empty())
          dest_list.push_back(dst);
        srcs.push_back(src);
      }
      struct HostCopyTask {
        grid *dst;
        const std::vector<grid *> *srcs;
        int f_start;
        int f_end;
        std::int64_t work;
      };
      // Split large grids across field chunks only when destination count is
      // small relative to OpenMP threads, balancing load without extra overhead.
      const int copy_max_t = enzo_omp::max_threads();
      const bool allow_field_split =
          (copy_max_t > 1 && static_cast<int>(dest_list.size()) < 2 * copy_max_t);
      std::vector<HostCopyTask> tasks;
      tasks.reserve(dest_list.size() * (allow_field_split ? 4 : 1));
      for (grid *dst : dest_list) {
        const auto &srcs = local_by_dest[dst];
        const int nbf = dst->NumberOfBaryonFields;
        const int gsz = dst->GetGridSize();
        if (nbf <= 0)
          continue;
        if (allow_field_split && gsz >= 16384 && nbf > 2) {
          const int chunk = (gsz >= 65536) ? 2 : 5;
          for (int fs = 0; fs < nbf; fs += chunk) {
            const int fe = enzo::min(fs + chunk, nbf);
            tasks.push_back({dst, &srcs, fs, fe,
                             static_cast<std::int64_t>(gsz) * static_cast<std::int64_t>(fe - fs)});
          }
        } else {
          tasks.push_back({dst, &srcs, 0, nbf,
                           static_cast<std::int64_t>(gsz) * static_cast<std::int64_t>(nbf)});
        }
      }
      // Longest-processing-time-first ordering minimizes tail imbalance under
      // dynamic(1); ParallelExceptionGuard prevents escapes from OpenMP.
      const int ntasks = static_cast<int>(tasks.size());
      if (ntasks > 1) {
        std::sort(tasks.begin(), tasks.end(),
                  [](const HostCopyTask &a, const HostCopyTask &b) { return a.work > b.work; });
      }
      const HostCopyTask *tasks_ptr = tasks.data();
      enzo_omp::ParallelExceptionGuard copy_exc;
#ifdef _OPENMP
#pragma omp parallel for if (ntasks > 1) schedule(dynamic, 1)
#endif
      for (int ti = 0; ti < ntasks; ++ti) {
        copy_exc.run([&]() -> int {
          grid *dst = tasks_ptr[ti].dst;
          const auto &srcs = *(tasks_ptr[ti].srcs);
          const int fs = tasks_ptr[ti].f_start;
          const int fe = tasks_ptr[ti].f_end;
          FLOAT LocalZero[MAX_DIMENSION] = {0, 0, 0};
          for (grid *src : srcs) {
            if (dst->CopyZonesFromGridFields(src, LocalZero, fs, fe) == FAIL) {
              return FAIL;
            }
          }
          return SUCCESS;
        });
      }
      if (copy_exc.check_or_rethrow() == FAIL) {
        ENZO_FAIL("Error in CopyZonesFromGridFields (host batch).\n");
      }
    };

#ifdef USE_MPI
    if (remote_count <= 0 || remote_pairs == NULL || NumberOfProcessors <= 1) {
      run_local_host_copies();
      return SUCCESS;
    }

    // Step 2: Bucket cross-rank pairs by peer rank, skipping self-copies and
    // zero-volume overlaps, and mark TRANSFER dirty flags on receive targets.
    std::vector<int> send_peer_idx(static_cast<std::size_t>(NumberOfProcessors), -1);
    std::vector<int> recv_peer_idx(static_cast<std::size_t>(NumberOfProcessors), -1);
    std::vector<int> send_peers;
    std::vector<int> recv_peers;
    std::vector<std::vector<RawXrankCopy>> send_buckets;
    std::vector<std::vector<RawXrankCopy>> recv_buckets;

    for (int p = 0; p < remote_count; ++p) {
      grid *src = remote_pairs[p].src;
      grid *dst = remote_pairs[p].dst;
      if (src == NULL || dst == NULL)
        continue;
      const int sp = src->ProcessorNumber;
      const int dp = dst->ProcessorNumber;
      if (sp == dp || (sp != MyProcessorNumber && dp != MyProcessorNumber))
        continue;
      int Start[MAX_DIMENSION], StartOther[MAX_DIMENSION], Dim[MAX_DIMENSION];
      if (!compute_cz_geom(src, dst, Start, StartOther, Dim))
        continue;
      const int nbf = dst->NumberOfBaryonFields;
      const std::size_t box = static_cast<std::size_t>(Dim[0]) * static_cast<std::size_t>(Dim[1]) *
                              static_cast<std::size_t>(Dim[2]);
      const std::size_t elems = box * static_cast<std::size_t>(nbf);
      if (elems == 0)
        continue;
      RawXrankCopy rc{src,      dst,      StartOther[0], StartOther[1], StartOther[2], Start[0],
                      Start[1], Start[2], Dim[0],        Dim[1],        Dim[2],        nbf,
                      elems,    0};
      // Map each peer rank to a compact bucket slot in O(1); receive entries
      // eagerly propagate TRANSFER dirty flags before packing begins.
      if (sp == MyProcessorNumber) {
        int &idx = send_peer_idx[static_cast<std::size_t>(dp)];
        if (idx < 0) {
          idx = static_cast<int>(send_peers.size());
          send_peers.push_back(dp);
          send_buckets.emplace_back();
        }
        send_buckets[static_cast<std::size_t>(idx)].push_back(rc);
      } else {
        int &idx = recv_peer_idx[static_cast<std::size_t>(sp)];
        if (idx < 0) {
          idx = static_cast<int>(recv_peers.size());
          recv_peers.push_back(sp);
          recv_buckets.emplace_back();
        }
        recv_buckets[static_cast<std::size_t>(idx)].push_back(rc);
#ifdef TRANSFER
        if (src->RTFieldsDirty || src->HasRadiation)
          dst->MarkRTFieldsDirty();
        if (src->kdissH2IDirty || src->kdissH2IActiveNonZero)
          dst->MarkKdissH2IDirty();
#endif
      }
    }

    // Flatten per-peer buckets into contiguous PeerSpan offsets and pack/unpack
    // task lists.
    std::vector<enzo::grav_xrank::PeerSpan> send_spans;
    std::vector<enzo::grav_xrank::PeerSpan> recv_spans;
    send_spans.reserve(send_peers.size());
    recv_spans.reserve(recv_peers.size());
    std::vector<RawXrankCopy> flat_packs;
    std::vector<RawXrankCopy> flat_unpacks;
    std::size_t total_send = 0;
    std::size_t total_recv = 0;

    for (std::size_t b = 0; b < send_peers.size(); ++b) {
      const std::size_t off = total_send;
      for (RawXrankCopy &rc : send_buckets[b]) {
        rc.buf_off = total_send;
        flat_packs.push_back(rc);
        total_send += rc.elems;
      }
      send_spans.push_back({send_peers[b], off, total_send - off});
    }
    for (std::size_t b = 0; b < recv_peers.size(); ++b) {
      const std::size_t off = total_recv;
      for (RawXrankCopy &rc : recv_buckets[b]) {
        rc.buf_off = total_recv;
        flat_unpacks.push_back(rc);
        total_recv += rc.elems;
      }
      recv_spans.push_back({recv_peers[b], off, total_recv - off});
    }

    // Grow-only function-static staging buffers (host main thread only) avoid
    // repeated heap churn across consecutive level rebuilds.
    static std::vector<Real> s_cz_send_buf;
    static std::vector<Real> s_cz_recv_buf;
    if (s_cz_send_buf.size() < total_send) {
      s_cz_send_buf.resize(total_send);
    }
    if (s_cz_recv_buf.size() < total_recv) {
      s_cz_recv_buf.resize(total_recv);
    }
    Real *send_ptr = (total_send > 0) ? s_cz_send_buf.data() : nullptr;
    Real *recv_ptr = (total_recv > 0) ? s_cz_recv_buf.data() : nullptr;

    constexpr int kCopyOldTag = enzo::mpi::Tag::kCopyZonesFromOldGrids;
    const MPI_Datatype mpi_real = enzo::mpi_type<Real>();
    std::vector<MPI_Request> recv_reqs;
    std::vector<MPI_Request> send_reqs;
    recv_reqs.reserve(recv_spans.size());
    send_reqs.reserve(send_spans.size());

    // 1) Post all large-count-safe MPI_Irecv first so incoming rendezvous matches immediately.
    for (const auto &rs : recv_spans) {
      if (rs.count == 0)
        continue;
      enzo::mpi::irecv_large(recv_ptr + rs.offset, rs.count, mpi_real, rs.peer, kCopyOldTag,
                             MPI_COMM_WORLD, recv_reqs);
    }

    // 2) Parallel OpenMP pack of outbound sub-boxes (with field-chunk splitting on small levels).
    if (!flat_packs.empty() && send_ptr != nullptr) {
      struct PackSlice {
        int pi;
        int f0;
        int f1;
        std::size_t work;
      };
      const int max_t = enzo_omp::max_threads();
      const int np = static_cast<int>(flat_packs.size());
      const bool split_f = (max_t > 1 && np < 2 * max_t);
      std::vector<PackSlice> pslices;
      pslices.reserve(static_cast<std::size_t>(np) * (split_f ? 4 : 1));
      for (int pi = 0; pi < np; ++pi) {
        const RawXrankCopy &rc = flat_packs[static_cast<std::size_t>(pi)];
        const std::size_t bsz = static_cast<std::size_t>(rc.d0) * static_cast<std::size_t>(rc.d1) *
                                static_cast<std::size_t>(rc.d2);
        if (split_f && bsz >= 2048 && rc.nbf > 2) {
          const int chunk = (bsz >= 16384) ? 2 : 5;
          for (int fs = 0; fs < rc.nbf; fs += chunk) {
            const int fe = enzo::min(fs + chunk, rc.nbf);
            pslices.push_back({pi, fs, fe, bsz * static_cast<std::size_t>(fe - fs)});
          }
        } else {
          pslices.push_back({pi, 0, rc.nbf, rc.elems});
        }
      }
      // Copy contiguous x-rows into field-major send segments via std::memcpy.
      const int nps = static_cast<int>(pslices.size());
      const RawXrankCopy *packs_ptr = flat_packs.data();
      const PackSlice *pslices_ptr = pslices.data();
#ifdef _OPENMP
#pragma omp parallel for if (nps > 1) schedule(dynamic, 1)
#endif
      for (int si = 0; si < nps; ++si) {
        const PackSlice sl = pslices_ptr[si];
        const RawXrankCopy &rc = packs_ptr[sl.pi];
        const int sdim0 = rc.src->GridDimension[0];
        const int sdim1 = rc.src->GridDimension[1];
        const std::size_t row_bytes = static_cast<std::size_t>(rc.d0) * sizeof(Real);
        const std::size_t bsz = static_cast<std::size_t>(rc.d0) * static_cast<std::size_t>(rc.d1) *
                                static_cast<std::size_t>(rc.d2);
        for (int f = sl.f0; f < sl.f1; ++f) {
          const Real *sf = rc.src->BaryonField[f];
          Real *dst_f = send_ptr + rc.buf_off + static_cast<std::size_t>(f) * bsz;
          if (sf == nullptr) {
            std::memset(dst_f, 0, bsz * sizeof(Real));
            continue;
          }
          for (int k = 0; k < rc.d2; ++k) {
            const std::size_t sk_off =
                static_cast<std::size_t>(k + rc.s2) * static_cast<std::size_t>(sdim1);
            Real *dst_k =
                dst_f + static_cast<std::size_t>(k) * static_cast<std::size_t>(rc.d1) * rc.d0;
            for (int j = 0; j < rc.d1; ++j) {
              const std::size_t soff =
                  (sk_off + static_cast<std::size_t>(j + rc.s1)) * static_cast<std::size_t>(sdim0) +
                  static_cast<std::size_t>(rc.s0);
              std::memcpy(dst_k + static_cast<std::size_t>(j) * rc.d0, sf + soff, row_bytes);
            }
          }
        }
      }
    }

    // 3) Post all large-count-safe MPI_Isend.
    for (const auto &ss : send_spans) {
      if (ss.count == 0)
        continue;
      enzo::mpi::isend_large(send_ptr + ss.offset, ss.count, mpi_real, ss.peer, kCopyOldTag,
                             MPI_COMM_WORLD, send_reqs);
    }

    // 4) Overlap rank-local OpenMP copies while MPI is in flight.
    run_local_host_copies();

    // 5) Wait on inbound receives first so parallel unpacking overlaps outbound send drain.
    if (!recv_reqs.empty()) {
      MPI_Waitall(static_cast<int>(recv_reqs.size()), recv_reqs.data(), MPI_STATUSES_IGNORE);
    }
    if (!flat_unpacks.empty() && recv_ptr != nullptr) {
      const int nu = static_cast<int>(flat_unpacks.size());
      std::vector<int> dst_order(static_cast<std::size_t>(nu));
      for (int i = 0; i < nu; ++i)
        dst_order[static_cast<std::size_t>(i)] = i;
      std::sort(dst_order.begin(), dst_order.end(), [&](int a, int b) {
        const grid *da = flat_unpacks[static_cast<std::size_t>(a)].dst;
        const grid *db = flat_unpacks[static_cast<std::size_t>(b)].dst;
        return (da != db) ? (da < db) : (a < b);
      });
      std::vector<int> group_offs;
      group_offs.reserve(static_cast<std::size_t>(nu) + 1);
      group_offs.push_back(0);
      for (int i = 1; i < nu; ++i) {
        if (flat_unpacks[static_cast<std::size_t>(dst_order[static_cast<std::size_t>(i)])].dst !=
            flat_unpacks[static_cast<std::size_t>(dst_order[static_cast<std::size_t>(i - 1)])]
                .dst) {
          group_offs.push_back(i);
        }
      }
      group_offs.push_back(nu);
      const int ngroups = static_cast<int>(group_offs.size()) - 1;

      // Partition destination groups into field chunks when thread count exceeds
      // group count; overlapping sources for one dst stay serialized in one task.
      struct UnpackTask {
        int gi;
        int f0;
        int f1;
      };
      const int max_t = enzo_omp::max_threads();
      const bool split_f = (max_t > 1 && ngroups < 2 * max_t);
      std::vector<UnpackTask> utasks;
      utasks.reserve(static_cast<std::size_t>(ngroups) * (split_f ? 4 : 1));
      for (int gi = 0; gi < ngroups; ++gi) {
        const int g0 = group_offs[static_cast<std::size_t>(gi)];
        const int g1 = group_offs[static_cast<std::size_t>(gi + 1)];
        const int nbf = flat_unpacks[static_cast<std::size_t>(dst_order[g0])].nbf;
        std::size_t g_cells = 0;
        for (int p = g0; p < g1; ++p) {
          const RawXrankCopy &rc = flat_unpacks[static_cast<std::size_t>(dst_order[p])];
          g_cells += static_cast<std::size_t>(rc.d0) * static_cast<std::size_t>(rc.d1) *
                     static_cast<std::size_t>(rc.d2);
        }
        if (split_f && g_cells >= 2048 && nbf > 2) {
          const int chunk = (g_cells >= 16384) ? 2 : 5;
          for (int fs = 0; fs < nbf; fs += chunk) {
            utasks.push_back({gi, fs, enzo::min(fs + chunk, nbf)});
          }
        } else {
          utasks.push_back({gi, 0, nbf});
        }
      }
      // Scatter contiguous x-rows from field-major receive segments into dst.
      const int nut = static_cast<int>(utasks.size());
      const RawXrankCopy *unpacks_ptr = flat_unpacks.data();
      const int *dst_order_ptr = dst_order.data();
      const int *group_offs_ptr = group_offs.data();
      const UnpackTask *utasks_ptr = utasks.data();
#ifdef _OPENMP
#pragma omp parallel for if (nut > 1) schedule(dynamic, 1)
#endif
      for (int ti = 0; ti < nut; ++ti) {
        const UnpackTask ut = utasks_ptr[ti];
        const int g0 = group_offs_ptr[ut.gi];
        const int g1 = group_offs_ptr[ut.gi + 1];
        for (int p = g0; p < g1; ++p) {
          const RawXrankCopy &rc = unpacks_ptr[dst_order_ptr[p]];
          const int ddim0 = rc.dst->GridDimension[0];
          const int ddim1 = rc.dst->GridDimension[1];
          const std::size_t row_bytes = static_cast<std::size_t>(rc.d0) * sizeof(Real);
          const std::size_t bsz = static_cast<std::size_t>(rc.d0) *
                                  static_cast<std::size_t>(rc.d1) * static_cast<std::size_t>(rc.d2);
          for (int f = ut.f0; f < ut.f1; ++f) {
            // Skip null destination slots and copy x-rows with std::size_t offsets.
            Real *df = rc.dst->BaryonField[f];
            if (df == nullptr)
              continue;
            const Real *src_f = recv_ptr + rc.buf_off + static_cast<std::size_t>(f) * bsz;
            for (int k = 0; k < rc.d2; ++k) {
              const std::size_t dk_off =
                  static_cast<std::size_t>(k + rc.ds2) * static_cast<std::size_t>(ddim1);
              const Real *src_k =
                  src_f + static_cast<std::size_t>(k) * static_cast<std::size_t>(rc.d1) * rc.d0;
              for (int j = 0; j < rc.d1; ++j) {
                const std::size_t doff = (dk_off + static_cast<std::size_t>(j + rc.ds1)) *
                                             static_cast<std::size_t>(ddim0) +
                                         static_cast<std::size_t>(rc.ds0);
                std::memcpy(df + doff, src_k + static_cast<std::size_t>(j) * rc.d0, row_bytes);
              }
            }
          }
        }
      }
    }
    // Drain outbound sends after inbound face scattering finishes.
    if (!send_reqs.empty()) {
      MPI_Waitall(static_cast<int>(send_reqs.size()), send_reqs.data(), MPI_STATUSES_IGNORE);
    }
    return SUCCESS;
#else
    run_local_host_copies();
    return SUCCESS;
#endif
  }

  // Step 8: GPU path -- delegate directly when no remote pairs exist; otherwise
  // bucket cross-rank pairs by ascending peer rank for deterministic span layout.
#ifdef USE_MPI
  if (remote_count <= 0 || remote_pairs == NULL || NumberOfProcessors <= 1) {
    if (local_count > 0 && local_pairs != NULL) {
      return CopyZonesFromOldGridsBatchDevice(local_pairs, local_count);
    }
    return SUCCESS;
  }

  std::map<int, std::vector<RawXrankCopy>> send_by_peer;
  std::map<int, std::vector<RawXrankCopy>> recv_by_peer;

  for (int p = 0; p < remote_count; ++p) {
    grid *src = remote_pairs[p].src;
    grid *dst = remote_pairs[p].dst;
    if (src == NULL || dst == NULL)
      continue;
    const int sp = src->ProcessorNumber;
    const int dp = dst->ProcessorNumber;
    if (sp == dp || (sp != MyProcessorNumber && dp != MyProcessorNumber))
      continue;
    int Start[MAX_DIMENSION], StartOther[MAX_DIMENSION], Dim[MAX_DIMENSION];
    if (!compute_cz_geom(src, dst, Start, StartOther, Dim))
      continue;
    const int nbf = dst->NumberOfBaryonFields;
    const std::size_t box = static_cast<std::size_t>(Dim[0]) * static_cast<std::size_t>(Dim[1]) *
                            static_cast<std::size_t>(Dim[2]);
    const std::size_t elems = box * static_cast<std::size_t>(nbf);
    if (elems == 0)
      continue;
    RawXrankCopy rc{src,      dst,      StartOther[0], StartOther[1], StartOther[2], Start[0],
                    Start[1], Start[2], Dim[0],        Dim[1],        Dim[2],        nbf,
                    elems,    0};
    if (sp == MyProcessorNumber) {
      send_by_peer[dp].push_back(rc);
    } else {
      recv_by_peer[sp].push_back(rc);
#ifdef TRANSFER
      if (src->RTFieldsDirty || src->HasRadiation)
        dst->MarkRTFieldsDirty();
      if (src->kdissH2IDirty || src->kdissH2IActiveNonZero)
        dst->MarkKdissH2IDirty();
#endif
    }
  }

  // Build device pack/unpack descriptors and cumulative 256-element tile offsets
  // while ensuring each participating grid's kBaryons slab is resident on device.
  std::vector<enzo::grav_xrank::PeerSpan> send_spans, recv_spans;
  std::vector<XrankPackDesc> h_packs;
  std::vector<std::int32_t> h_ptoffs;
  h_ptoffs.push_back(0);
  std::vector<XrankUnpackDesc> h_unpacks;
  std::vector<std::int32_t> h_utoffs;
  h_utoffs.push_back(0);
  std::size_t total_send = 0, total_recv = 0;

  for (auto &kv : send_by_peer) {
    const std::size_t peer_off = total_send;
    for (RawXrankCopy &rc : kv.second) {
      rc.src->RequireOnDevice(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
      XrankPackDesc pd{};
      pd.src_slab = rc.src->GetDeviceBaryonSlab();
      pd.src_stride = static_cast<std::size_t>(rc.src->GetBaryonFieldStride());
      pd.sdim0 = rc.src->GridDimension[0];
      pd.sdim1 = rc.src->GridDimension[1];
      pd.s0 = rc.s0;
      pd.s1 = rc.s1;
      pd.s2 = rc.s2;
      pd.d0 = rc.d0;
      pd.d1 = rc.d1;
      pd.d2 = rc.d2;
      pd.plane = rc.d0 * rc.d1;
      pd.box = pd.plane * rc.d2;
      pd.nbf = rc.nbf;
      pd.buf_off = total_send;
      h_packs.push_back(pd);
      enzo::batch::append_tile_offset(h_ptoffs, static_cast<std::int64_t>(rc.elems), 256);
      total_send += rc.elems;
    }
    send_spans.push_back({kv.first, peer_off, total_send - peer_off});
  }
  // Register receive-side XrankUnpackDesc descriptors and tile offsets in
  // matching ascending peer order before allocating device staging slabs.
  for (auto &kv : recv_by_peer) {
    const std::size_t peer_off = total_recv;
    for (RawXrankCopy &rc : kv.second) {
      rc.dst->RequireOnDevice(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
      XrankUnpackDesc ud{};
      ud.dst_slab = rc.dst->GetDeviceBaryonSlab();
      ud.dst_stride = static_cast<std::size_t>(rc.dst->GetBaryonFieldStride());
      ud.ddim0 = rc.dst->GridDimension[0];
      ud.ddim1 = rc.dst->GridDimension[1];
      ud.ds0 = rc.ds0;
      ud.ds1 = rc.ds1;
      ud.ds2 = rc.ds2;
      ud.d0 = rc.d0;
      ud.d1 = rc.d1;
      ud.d2 = rc.d2;
      ud.plane = rc.d0 * rc.d1;
      ud.box = ud.plane * rc.d2;
      ud.nbf = rc.nbf;
      ud.buf_off = total_recv;
      h_unpacks.push_back(ud);
      enzo::batch::append_tile_offset(h_utoffs, static_cast<std::int64_t>(rc.elems), 256);
      total_recv += rc.elems;
    }
    recv_spans.push_back({kv.first, peer_off, total_recv - peer_off});
  }

  auto &gipc = enzo::mpi::NodeGpuIpcP2P::get(enzo::mpi::GpuIpcChannelId::kDefault);
  const bool ipc_ready = gipc.ensure_initialized();
  bool all_ipc_send = ipc_ready;
  bool all_ipc_recv = ipc_ready;
  if (ipc_ready) {
    for (const auto &ss : send_spans) {
      if (ss.count > 0 && !gipc.is_intra_node_peer(ss.peer)) {
        all_ipc_send = false;
        break;
      }
    }
    for (const auto &rs : recv_spans) {
      if (rs.count > 0 && !gipc.is_intra_node_peer(rs.peer)) {
        all_ipc_recv = false;
        break;
      }
    }
  }
  enzo::mpi::SendRecvSlabPair<Real> send_slab(total_send, /*on_dev=*/true, all_ipc_send);
  enzo::mpi::SendRecvSlabPair<Real> recv_slab(total_recv, /*on_dev=*/true, all_ipc_recv);

  constexpr int kCopyOldTag = enzo::mpi::Tag::kCopyZonesFromOldGrids;
  const MPI_Datatype mpi_real = enzo::mpi_type<Real>();
  enzo::mpi::GpuPeerSpanExchange<Real> gpu_ipc_xfer(enzo::mpi::GpuIpcChannelId::kDefault);

  // 1) Prepare hybrid NVLink IPC / MPI receives before GPU pack.
  gpu_ipc_xfer.prepare(send_spans, recv_spans, recv_slab, mpi_real, kCopyOldTag, MPI_COMM_WORLD);

  // 2) Pack all outbound sub-boxes directly from device kBaryons + 1 D2H.
  if (h_ptoffs.back() > 0 && send_slab.bytes() > 0) {
    enzo::staging::StagingPack ppack;
    const auto s_p = ppack.reserve(h_packs);
    const auto s_t = ppack.reserve(h_ptoffs);
    ppack.allocate();
    ppack.copy_in(s_p, h_packs);
    ppack.copy_in(s_t, h_ptoffs);
    ppack.upload(0, enzo::target::FieldGroupIndex::kCount);
    const auto *d_p = ppack.device_ptr(s_p);
    const auto *d_t = ppack.device_ptr(s_t);
    Real *out_buf = send_slab.device_ptr();
    enzo::batch::for_each_tile_offsets_batch<256>(
        d_t, h_packs.size(), h_ptoffs.back(),
        [d_p, out_buf](std::int32_t desc_idx, std::int32_t elem_i32) noexcept {
          const XrankPackDesc pd = d_p[desc_idx];
          const std::uint32_t box = static_cast<std::uint32_t>(pd.box);
          const std::uint32_t total = box * static_cast<std::uint32_t>(pd.nbf);
          const std::uint32_t elem = static_cast<std::uint32_t>(elem_i32);
          if (elem >= total || pd.src_slab == nullptr)
            return;
          const std::uint32_t f = elem / box;
          const std::uint32_t cell_idx = elem - f * box;
          std::uint32_t i = 0, j = 0, k = 0;
          enzo::geo::unflatten_3d_plane(cell_idx, static_cast<std::uint32_t>(pd.d0),
                                        static_cast<std::uint32_t>(pd.plane), i, j, k);
          const std::size_t si0 =
              enzo::geo::grid_offset_3d(static_cast<int>(i) + pd.s0, static_cast<int>(j) + pd.s1,
                                        static_cast<int>(k) + pd.s2, pd.sdim0, pd.sdim1);
          out_buf[pd.buf_off + static_cast<std::size_t>(elem)] =
              pd.src_slab[static_cast<std::size_t>(f) * pd.src_stride + si0];
        });
  }

  // 3) Dispatch direct NVLink GPU IPC sends (or D2H + MPI fallback for inter-node peers).
  gpu_ipc_xfer.send(send_slab, 0, enzo::target::FieldGroupIndex::kBaryons);

  // 4) Overlap rank-local device-to-device CopyZonesFromOldGridsBatchDevice.
  if (local_count > 0 && local_pairs != NULL) {
    CopyZonesFromOldGridsBatchDevice(local_pairs, local_count);
  }

  // 5) Complete inbound receives (direct NVLink IPC or MPI+H2D) and scatter on GPU.
  gpu_ipc_xfer.finish_recv(send_slab, recv_slab, 0, enzo::target::FieldGroupIndex::kBaryons);
  if (h_utoffs.back() > 0 && recv_slab.bytes() > 0) {
    enzo::staging::StagingPack upack;
    const auto s_u = upack.reserve(h_unpacks);
    const auto s_t = upack.reserve(h_utoffs);
    upack.allocate();
    upack.copy_in(s_u, h_unpacks);
    upack.copy_in(s_t, h_utoffs);
    upack.upload(0, enzo::target::FieldGroupIndex::kCount);
    const auto *d_u = upack.device_ptr(s_u);
    const auto *d_t = upack.device_ptr(s_t);
    const Real *in_buf = recv_slab.device_ptr();
    enzo::batch::for_each_tile_offsets_batch<256>(
        d_t, h_unpacks.size(), h_utoffs.back(),
        [d_u, in_buf](std::int32_t desc_idx, std::int32_t elem_i32) noexcept {
          const XrankUnpackDesc ud = d_u[desc_idx];
          const std::uint32_t box = static_cast<std::uint32_t>(ud.box);
          const std::uint32_t total = box * static_cast<std::uint32_t>(ud.nbf);
          const std::uint32_t elem = static_cast<std::uint32_t>(elem_i32);
          if (elem >= total || ud.dst_slab == nullptr)
            return;
          const std::uint32_t f = elem / box;
          const std::uint32_t cell_idx = elem - f * box;
          std::uint32_t i = 0, j = 0, k = 0;
          enzo::geo::unflatten_3d_plane(cell_idx, static_cast<std::uint32_t>(ud.d0),
                                        static_cast<std::uint32_t>(ud.plane), i, j, k);
          const std::size_t di0 =
              enzo::geo::grid_offset_3d(static_cast<int>(i) + ud.ds0, static_cast<int>(j) + ud.ds1,
                                        static_cast<int>(k) + ud.ds2, ud.ddim0, ud.ddim1);
          ud.dst_slab[static_cast<std::size_t>(f) * ud.dst_stride + di0] =
              in_buf[ud.buf_off + static_cast<std::size_t>(elem)];
        });
  }
  // Drain any fallback MPI outbound sends after inbound face scattering finishes.
  gpu_ipc_xfer.finish_send();
#else
  if (local_count > 0 && local_pairs != NULL) {
    CopyZonesFromOldGridsBatchDevice(local_pairs, local_count);
  }
#endif
  return SUCCESS;
}

// Batched rank-local device-to-device copy of overlapping baryon sub-boxes from
// old grids to new grids with a single descriptor upload and fused kernel launch.
//
// Inputs and units: pairs[0..count) lists rank-local (src, dst) grid pairs with
// zero EdgeOffset and matching CellWidth[dim][0] in code coordinates. Non-3D
// pairs, mismatched field counts, or null device slabs fall back per pair to
// CopyZonesFromGridFields after flushing pending H2D migrations.
//
// Algorithm steps:
//   Step 1: Guard empty input and dispatch non-GPU fallback per pair.
//   Step 2: Reuse thread_local host descriptor/tile-offset vectors and open a
//           ScopedBatchH2D scope to coalesce device migrations across all pairs.
//   Step 3: Compute overlap boxes, require kBaryons on device, propagate
//           TRANSFER flags, and append 256-cell tile offsets.
//   Step 4: Upload descriptors via one StagingPack and launch
//           for_each_tile_offsets_batch<256> to copy all fields per cell.
//
// Residency: keeps kBaryons on device and uses thread_local host staging vectors
// (safe across independent host threads, zero per-call heap churn).
int grid::CopyZonesFromOldGridsBatchDevice(const LocalCopyPair *pairs, int count) {
  // Step 1: Return on empty input or dispatch serially when GPU is inactive.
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

  // Step 2: Reuse thread_local descriptor and cumulative 256-cell tile-offset
  // arrays inside a ScopedBatchH2D scope so migrations coalesce.
  static thread_local std::vector<CopyZoneBoxDesc> h_boxes;
  static thread_local std::vector<std::int32_t> h_toffs;
  h_boxes.clear();
  h_toffs.clear();
  h_boxes.reserve(static_cast<std::size_t>(count));
  h_toffs.reserve(static_cast<std::size_t>(count) + 1);
  h_toffs.push_back(0);

  // Fast parallel steady-state path: when count >= 128 and every eligible pair's src/dst
  // are already strictly device-resident with matching 3D schemas, compute overlap descriptors
  // across OpenMP threads without serializing on RequireOnDevice checks.
  bool all_fast_resident = (count >= 128);
  if (all_fast_resident) {
    for (int p = 0; p < count; ++p) {
      grid *src = pairs[p].src;
      grid *dst = pairs[p].dst;
      if (src == NULL || dst == NULL) {
        continue;
      }
      if (dst->ProcessorNumber != MyProcessorNumber || src->ProcessorNumber != MyProcessorNumber ||
          dst->NumberOfBaryonFields <= 0) {
        continue;
      }
      if (dst->GridRank != 3 || src->NumberOfBaryonFields != dst->NumberOfBaryonFields ||
          !src->IsBaryonsStrictlyDeviceResident() || !dst->IsBaryonsStrictlyDeviceResident() ||
          src->GetDeviceBaryonSlab() == nullptr || dst->GetDeviceBaryonSlab() == nullptr) {
        all_fast_resident = false;
        break;
      }
    }
  }

  if (all_fast_resident) {
    static thread_local std::vector<CopyZoneBoxDesc> cand_boxes;
    static thread_local std::vector<std::uint8_t> cand_valid;
    cand_boxes.resize(static_cast<std::size_t>(count));
    cand_valid.assign(static_cast<std::size_t>(count), 0u);
    CopyZoneBoxDesc *const cand_boxes_ptr = cand_boxes.data();
    std::uint8_t *const cand_valid_ptr = cand_valid.data();
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
    for (int p = 0; p < count; ++p) {
      grid *src = pairs[p].src;
      grid *dst = pairs[p].dst;
      if (src == NULL || dst == NULL || dst->ProcessorNumber != MyProcessorNumber ||
          src->ProcessorNumber != MyProcessorNumber || dst->NumberOfBaryonFields <= 0) {
        continue;
      }
      FLOAT GridLeft[3], GridRight[3];
      bool overlaps = true;
      for (int dim = 0; dim < 3; ++dim) {
        GridLeft[dim] = dst->CellLeftEdge[dim][0];
        GridRight[dim] = dst->CellLeftEdge[dim][dst->GridDimension[dim] - 1] +
                         dst->CellWidth[dim][dst->GridDimension[dim] - 1];
        if (GridLeft[dim] >= src->GridRightEdge[dim] || GridRight[dim] <= src->GridLeftEdge[dim]) {
          overlaps = false;
          break;
        }
      }
      if (!overlaps) {
        continue;
      }
      int Start[3] = {0, 0, 0};
      int StartOther[3] = {0, 0, 0};
      int Dim[3] = {1, 1, 1};
      for (int dim = 0; dim < 3; ++dim) {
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
      if (!overlaps) {
        continue;
      }
      CopyZoneBoxDesc bd{};
      bd.src_slab = src->GetDeviceBaryonSlab();
      bd.dst_slab = dst->GetDeviceBaryonSlab();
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
      if (bd.total > 0) {
        cand_boxes_ptr[static_cast<std::size_t>(p)] = bd;
        cand_valid_ptr[static_cast<std::size_t>(p)] = 1u;
      }
    }
    for (int p = 0; p < count; ++p) {
      if (cand_valid[static_cast<std::size_t>(p)] == 0u) {
        continue;
      }
#ifdef TRANSFER
      grid *src = pairs[p].src;
      grid *dst = pairs[p].dst;
      if (src->RTFieldsDirty || src->HasRadiation)
        dst->MarkRTFieldsDirty();
      if (src->kdissH2IDirty || src->kdissH2IActiveNonZero)
        dst->MarkKdissH2IDirty();
#endif
      const CopyZoneBoxDesc &bd = cand_boxes[static_cast<std::size_t>(p)];
      h_boxes.push_back(bd);
      enzo::batch::append_tile_offset(h_toffs, static_cast<std::int64_t>(bd.box), 256);
    }
  } else {
    // Step 3: Filter rank-local 3D pairs and compute src/dst overlap extents.
    enzo::device_pool::ScopedBatchH2D batch_h2d;
    for (int p = 0; p < count; ++p) {
      grid *src = pairs[p].src;
      grid *dst = pairs[p].dst;
      if (src == NULL || dst == NULL)
        continue;
      if (dst->ProcessorNumber != MyProcessorNumber || src->ProcessorNumber != MyProcessorNumber)
        continue;
      if (dst->NumberOfBaryonFields <= 0)
        continue;

      if (dst->GridRank != 3 || src->NumberOfBaryonFields != dst->NumberOfBaryonFields) {
        batch_h2d.flush();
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

      // Convert physical overlap edges into dst (with ghosts) and src index
      // ranges assuming matching CellWidth[dim][0].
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

      // Require device kBaryons slabs (flushing to host copy if unavailable) and
      // record a flat CopyZoneBoxDesc plus its cumulative 256-cell tile offset.
      if (!src->IsBaryonsStrictlyDeviceResident()) {
        src->RequireOnDevice(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
      }
      if (!dst->IsBaryonsStrictlyDeviceResident()) {
        dst->RequireOnDevice(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
      }
      const Real *src_slab = src->GetDeviceBaryonSlab();
      Real *dst_slab = dst->GetDeviceBaryonSlab();
      if (src_slab == nullptr || dst_slab == nullptr) {
        batch_h2d.flush();
        dst->CopyZonesFromGridFields(src, LocalZero, 0, dst->NumberOfBaryonFields);
        continue;
      }

#ifdef TRANSFER
      if (src->RTFieldsDirty || src->HasRadiation)
        dst->MarkRTFieldsDirty();
      if (src->kdissH2IDirty || src->kdissH2IActiveNonZero)
        dst->MarkKdissH2IDirty();
#endif

      // Store 64-bit slab strides and map each variable-size 3D overlap onto
      // 256-cell tiles via cumulative offsets in h_toffs.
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

      h_boxes.push_back(bd);
      enzo::batch::append_tile_offset(h_toffs, static_cast<std::int64_t>(bd.box), 256);
    }
    batch_h2d.flush();
  }

  // Step 4: Upload descriptors once and launch a single tiled kernel copying
  // all fields per cell with 64-bit slab strides.
  if (h_boxes.empty() || h_toffs.back() <= 0) {
    return SUCCESS;
  }

  enzo::staging::StagingPack pack;
  const auto s_boxes = pack.reserve<CopyZoneBoxDesc>(h_boxes);
  const auto s_toffs = pack.reserve<std::int32_t>(h_toffs);
  pack.allocate();
  pack.copy_in(s_boxes, h_boxes);
  pack.copy_in(s_toffs, h_toffs);

  const auto *d_boxes = pack.device_ptr(s_boxes);
  const auto *d_toffs = pack.device_ptr(s_toffs);

  enzo::batch::dispatch_with_staging(
      pack,
      [&]([[maybe_unused]] void *d_stage, [[maybe_unused]] const void *h_stage,
          [[maybe_unused]] std::size_t h2d_bytes) -> bool {
#if defined(ENZO_GPU_GRAPHS)
        return enzo::sbc::runtime::try_launch_rh_copy_zones_direct(
            d_stage, h_stage, h2d_bytes, d_boxes, d_toffs, h_boxes.size(), h_toffs.back());
#else
        return false;
#endif
      },
      [&]() {
        enzo::batch::for_each_tile_offsets_batch<256>(
            d_toffs, h_boxes.size(), h_toffs.back(),
            [=](std::int32_t box_idx, std::int32_t cell_idx_i32) {
              enzo::rh_dev::copy_zone_box_item(d_boxes, box_idx, cell_idx_i32);
            });
      });

  return SUCCESS;
}

#ifdef USE_MPI
namespace {
// Out-of-line helper so Clang 19 OpenMP offload keeps GPU lambda ordinals stable.
void stage_copy_zones_receive(grid *self, grid *other_grid, FLOAT edge_offset[MAX_DIMENSION],
                              int rank, bool g2_readonly, enzo::amr::BoundaryFieldTarget target) {
  enzo::mpi::stage_grid_edge_offset_receive(self, other_grid, edge_offset, rank, 2,
                                            /*parallel_safe=*/true, g2_readonly,
                                            [target](grid *s, grid *o, FLOAT eo[MAX_DIMENSION]) {
                                              return s->CopyZonesFromGrid(o, eo, target);
                                            });
}
}  // namespace
#endif /* USE_MPI */

int grid::CopyZonesFromGrid(grid *OtherGrid, FLOAT EdgeOffset[MAX_DIMENSION]) {
  return this->CopyZonesFromGrid(OtherGrid, EdgeOffset, enzo::amr::BoundaryFieldTarget::Baryons);
}

int grid::CopyAccelerationZonesFromGrid(grid *OtherGrid, FLOAT EdgeOffset[MAX_DIMENSION]) {
  return this->CopyZonesFromGrid(OtherGrid, EdgeOffset,
                                 enzo::amr::BoundaryFieldTarget::Acceleration);
}

// Copies overlapping zones from OtherGrid's active region into this grid's full
// domain (including ghosts), shifted by EdgeOffset in code coordinates, for
// either baryon fields or gravitational acceleration fields.
//
// Physics and discretization:
//   - Shearing boundaries activate when ShearingBoundaryDirection != -1 and
//     EdgeOffset equals +-L within 0.1*dx (L = domain width). The routine
//     fetches one extra cell along ShearingVelocityDirection, linearly
//     interpolates with weights b = 1 - a and a, shifts the shearing velocity
//     by +-delta (delta = L * AngularVelocity * VelocityGradient), and when
//     DualEnergyFormalism == 0 interpolates specific internal energy
//     E_tot - 0.5*v^2 - 0.5*B^2/rho before reconstructing E_tot to avoid
//     spurious thermal heating.
//   - MHD-CT face-centered MagneticField[0..2] copies one extra right-edge face
//     along each component's normal axis to preserve divergence-free periodicity.
//
// Algorithm steps:
//   Step 1: Check rank participation, resolve target fields, and detect shear.
//   Step 2: Compute shifted overlap bounds, interpolation weights (a, b), and
//           ShearingCommunicationDims.
//   Step 3: Stage or execute cross-rank MPI transfer (direct receive buffer or
//           CommunicationSendRegion) and normalize OtherDim/StartOther.
//   Step 4: Allocate acceleration slab if needed and look up shearing indices.
//   Step 5: Copy non-shearing cell-centered fields on GPU (flat 1D kernel,
//           staging direct_recv_buf if non-UM) or CPU (copy3drel).
//   Step 6: Interpolate sheared fields, shift velocity by +-delta, and rebuild
//           TotalEnergy from interpolated internal energy.
//   Step 7: Copy staggered MHD-CT face-centered magnetic fields on host.
//   Step 8: Release temporary cross-rank buffers and propagate TRANSFER flags.
//
// MPI and GPU residency: non-shearing, non-MHD-CT (or acceleration) transfers
// may use ExchangeContext::current_receive_buffer() (owned and freed by
// ExchangeContext). Shearing and MHD-CT paths migrate required groups to host.
int grid::CopyZonesFromGrid(grid *OtherGrid, FLOAT EdgeOffset[MAX_DIMENSION],
                            enzo::amr::BoundaryFieldTarget target) {
  // Step 1: Return early if neither grid is local or target has no fields.
  /* Return if this doesn't involve us. */

  if (ProcessorNumber != MyProcessorNumber && OtherGrid->ProcessorNumber != MyProcessorNumber)
    return SUCCESS;

  const bool accel_mode = enzo::amr::is_accel_target(target);
  const int nbf = this->GetBoundaryTargetNumFields(target);
  if (nbf <= 0)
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

  // Step 6: Linearly interpolate sheared fields on host along
  // ShearingVelocityDirection and apply the +-delta velocity jump.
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

  const bool can_direct_recv = !isShearing && (accel_mode || !enzo::hydro::is_mhd_ct(HydroMethod));

  /* If posting a receive, then record details of call. */

#ifdef USE_MPI
  if (CommunicationDirection == COMMUNICATION_POST_RECEIVE &&
      ProcessorNumber != OtherGrid->ProcessorNumber && MyProcessorNumber == ProcessorNumber) {
    stage_copy_zones_receive(this, OtherGrid, EdgeOffset, GridRank, can_direct_recv, target);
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
    const int send_field = accel_mode ? ACCELERATION_FIELDS : ALL_FIELDS;
#ifdef USE_MPI
    if (can_direct_recv && CommunicationDirection == COMMUNICATION_RECEIVE) {
      direct_recv_buf = static_cast<Real *>(enzo::mpi::ExchangeContext::current_receive_buffer());
    } else
#endif
    {
      OtherGrid->CommunicationSendRegion(OtherGrid, ProcessorNumber, send_field, NEW_ONLY,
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

  if (accel_mode && AccelerationField[0] == NULL) {
    this->AllocateAccelSlab(this->GetGridSize(), true);
  }

  // If DualEnergyFormalism is turned off, subtract v and b from Etotal to get int

  int iden = 0, ivx = 0, ivy = 0, ivz = 0, ietot = 0, ieint = 0, iBx = 0, iBy = 0, iBz = 0;
  if (isShearing && !accel_mode) {
    iden = FindField(Density, FieldType, NumberOfBaryonFields);
    ivx = FindField(Velocity1, FieldType, NumberOfBaryonFields);
    ivy = FindField(Velocity2, FieldType, NumberOfBaryonFields);
    ivz = FindField(Velocity3, FieldType, NumberOfBaryonFields);
    ietot = FindField(TotalEnergy, FieldType, NumberOfBaryonFields);
    if (DualEnergyFormalism)
      ieint = FindField(InternalEnergy, FieldType, NumberOfBaryonFields);

    if (enzo::hydro::is_mhd(HydroMethod)) {
      iBx = FindField(Bfield1, FieldType, NumberOfBaryonFields);
      iBy = FindField(Bfield2, FieldType, NumberOfBaryonFields);
      if (GridRank == 3)
        iBz = FindField(Bfield3, FieldType, NumberOfBaryonFields);
    }
  }

  /* Copy zones */

  int addDim[3] = {1, OtherDim[0], OtherDim[0] * OtherDim[1]};
  int velocityTypes[3] = {Velocity1, Velocity2, Velocity3};
  const std::uint32_t fg_mask = accel_mode ? enzo::target::kAccel : enzo::target::kBaryons;

  if (!isShearing) {
    const int RegionSize = OtherDim[0] * OtherDim[1] * OtherDim[2];
    const bool mhd_ct_gpu_res =
        this->IsFieldGroupDeviceValid(enzo::target::FieldGroupIndex::kBaryons) ||
        this->IsFieldGroupDeviceValid(enzo::target::FieldGroupIndex::kMhdCt) ||
        OtherGrid->IsFieldGroupDeviceValid(enzo::target::FieldGroupIndex::kBaryons) ||
        OtherGrid->IsFieldGroupDeviceValid(enzo::target::FieldGroupIndex::kMhdCt);
    if (enzo::target::gpu_active() &&
        (accel_mode || !enzo::hydro::is_mhd_ct(HydroMethod) ||
         (OtherGrid->ProcessorNumber == MyProcessorNumber && mhd_ct_gpu_res)) &&
        (OtherGrid->ProcessorNumber == MyProcessorNumber || direct_recv_buf != NULL)) {
      const auto xfer_grp = accel_mode ? enzo::target::FieldGroupIndex::kAccel
                                       : enzo::target::FieldGroupIndex::kBaryons;
      this->RequireOnDevice(fg_mask, enzo::target::AccessMode::kReadWrite);
      Real *dst_slab = this->GetDeviceBoundaryTargetSlab(target);
      const int dst_stride = this->GetBoundaryTargetStride(target);
      const int d0 = Dim[0];
      const int d1 = Dim[1];
      const int d2 = Dim[2];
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

      // Local GPU-to-GPU copy flattening (field, k, j, i) with std::size_t slab
      // strides to avoid 32-bit overflow on large multi-field slabs.
      if (direct_recv_buf == NULL) {
        OtherGrid->RequireOnDevice(fg_mask, enzo::target::AccessMode::kReadOnly);
        const Real *src_slab = OtherGrid->GetDeviceBoundaryTargetSlab(target);
        const int src_stride = OtherGrid->GetBoundaryTargetStride(target);
        // Use std::size_t for field*stride so multi-field slab offsets never wrap 32-bit int.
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
        // Unpack packed MPI receive buffer (RegionSize field stride); alias
        // directly under unified memory or upload through ScopedStagingBuffer.
        const std::size_t buf_elems =
            static_cast<std::size_t>(nbf) * static_cast<std::size_t>(RegionSize);
        const std::size_t buf_bytes = buf_elems * sizeof(Real);
        if (total > 0 && buf_bytes > 0 && dst_slab != nullptr) {
          const Real *src_buf = nullptr;
          std::optional<enzo::device_pool::ScopedStagingBuffer> recv_stage;
          if (enzo::target::unified_memory_compiled()) {
            src_buf = direct_recv_buf;
          } else {
            recv_stage.emplace(buf_bytes);
            std::memcpy(recv_stage->host(), direct_recv_buf, buf_bytes);
            recv_stage->upload(buf_bytes, 0, xfer_grp);
            src_buf = reinterpret_cast<const Real *>(recv_stage->device());
          }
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
        }
      }
      // direct_recv_buf is owned and freed by ExchangeContext after callback completes.
    } else {
      if (enzo::target::gpu_active()) {
        if (direct_recv_buf == NULL && OtherGrid->ProcessorNumber == MyProcessorNumber) {
          OtherGrid->RequireOnHost(fg_mask, enzo::target::AccessMode::kReadOnly);
        }
        this->RequireOnHost(fg_mask, enzo::target::AccessMode::kReadWrite);
      }
      for (field = 0; field < nbf; field++) {
        Real *src_field = (direct_recv_buf != NULL)
                              ? &direct_recv_buf[field * RegionSize]
                              : OtherGrid->GetBoundaryTargetFieldHost(target, field);
        Real *dst_field = this->GetBoundaryTargetFieldHost(target, field);
        if (src_field != NULL && dst_field != NULL) {
          FORTRAN_NAME(copy3drel)(src_field, dst_field, Dim, Dim + 1, Dim + 2, OtherDim,
                                  OtherDim + 1, OtherDim + 2, GridDimension, GridDimension + 1,
                                  GridDimension + 2, StartOther, StartOther + 1, StartOther + 2,
                                  Start, Start + 1, Start + 2);
        }
      }
      // direct_recv_buf is owned and freed by ExchangeContext after callback completes.
    }
  }

  // Step 6: Linearly interpolate sheared fields on host along
  // ShearingVelocityDirection and apply the +-delta velocity jump.
  if (isShearing) {
    if (enzo::target::gpu_active()) {
      if (ProcessorNumber == OtherGrid->ProcessorNumber) {
        OtherGrid->RequireOnHost(fg_mask, enzo::target::AccessMode::kReadOnly);
      }
      this->RequireOnHost(fg_mask, enzo::target::AccessMode::kReadWrite);
    }
    for (field = 0; field < nbf; field++) {
      Real *other_field = OtherGrid->GetBoundaryTargetFieldHost(target, field);
      Real *this_field = this->GetBoundaryTargetFieldHost(target, field);
      if (other_field == NULL || this_field == NULL) {
        continue;
      }
      for (k = 0; k < Dim[2]; k++)
        for (j = 0; j < Dim[1]; j++) {
          thisindex = (0 + Start[0]) + (j + Start[1]) * GridDimension[0] +
                      (k + Start[2]) * GridDimension[0] * GridDimension[1];
          otherindex = (0 + StartOther[0]) + (j + StartOther[1]) * OtherDim[0] +
                       (k + StartOther[2]) * OtherDim[0] * OtherDim[1];
          for (i = 0; i < Dim[0]; i++, thisindex++, otherindex++) {
            otherindexB = otherindex + addDim[ShearingVelocityDirection];

            val1 = other_field[otherindex];
            val2 = other_field[otherindexB];

            // Without DualEnergyFormalism, subtract kinetic and magnetic energy
            // at both stencil endpoints before interpolating thermal energy.
            if (!accel_mode && DualEnergyFormalism == 0 && FieldType[field] == TotalEnergy) {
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
                if (enzo::hydro::is_mhd(HydroMethod)) {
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

            this_field[thisindex] = static_cast<Real>(b * val1 + a * val2);

            if (!accel_mode && FieldType[field] == velocityTypes[ShearingVelocityDirection]) {
              if (shiftNeg) {
                this_field[thisindex] -= delta;
              } else if (shiftPos) {
                this_field[thisindex] += delta;
              }
            }
          }  // ENDFOR i
        }  // ENDFOR j
    }
  }  // ENDIF isShearing

  //Update the energys due to sheared boundaries
  if (isShearing && !accel_mode) {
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
          if (enzo::hydro::is_mhd(HydroMethod)) {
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

  if (!accel_mode && enzo::hydro::is_mhd_ct(HydroMethod)) {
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

    bool copied_mhd_gpu = false;
    const bool mhd_ct_copy_gpu_res =
        this->IsFieldGroupDeviceValid(enzo::target::FieldGroupIndex::kBaryons) ||
        this->IsFieldGroupDeviceValid(enzo::target::FieldGroupIndex::kMhdCt) ||
        OtherGrid->IsFieldGroupDeviceValid(enzo::target::FieldGroupIndex::kBaryons) ||
        OtherGrid->IsFieldGroupDeviceValid(enzo::target::FieldGroupIndex::kMhdCt);
    if (enzo::target::gpu_active() && OtherGrid->ProcessorNumber == MyProcessorNumber &&
        mhd_ct_copy_gpu_res) {
      OtherGrid->EnsureMHDSlabAdopted();
      this->EnsureMHDSlabAdopted();
      OtherGrid->RequireOnDevice(enzo::target::kMhdCt, enzo::target::AccessMode::kReadOnly);
      this->RequireOnDevice(enzo::target::kMhdCt, enzo::target::AccessMode::kReadWrite);
      const Real *d_src_mhd = OtherGrid->GetDeviceMHDSlab();
      Real *d_dst_mhd = this->GetDeviceMHDSlab();
      if (d_src_mhd != nullptr && d_dst_mhd != nullptr) {
        enzo::mhd_ct::CopyMagDesc c{};
        c.src_mhd = d_src_mhd;
        c.dst_mhd = d_dst_mhd;
        int ntot = 0;
        for (int f = 0; f < 3; ++f) {
          c.soff[f] = OtherGrid->GetMHDFieldOffset(f);
          c.doff[f] = this->GetMHDFieldOffset(f);
          c.n[f] = MHDDim[f][0] * MHDDim[f][1] * MHDDim[f][2];
          c.md0[f] = MHDDim[f][0];
          c.md1[f] = MHDDim[f][1];
          c.dd0[f] = MagneticDims[f][0];
          c.dd1[f] = MagneticDims[f][1];
          c.sd0[f] = MHDOtherDim[f][0];
          c.sd1[f] = MHDOtherDim[f][1];
          c.st[f] = Start[f];
          c.so[f] = StartOther[f];
          ntot += c.n[f];
        }
        c.ntot = ntot;
        enzo::mhd_ct::launch_copy_magnetic_field(c, /*run_on_gpu=*/true);
        copied_mhd_gpu = true;
      }
    }

    if (!copied_mhd_gpu) {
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

              MagneticField[field][thisindex] = OtherGrid->MagneticField[field][otherindex];
            }  //i
      }  //field
    }

    /* Clean up if we have transfered data. */
  }  //UseMHDCT

  /* Clean up if we have transfered data. */

  if (MyProcessorNumber != OtherGrid->ProcessorNumber &&
      !(CommunicationDirection == COMMUNICATION_RECEIVE && can_direct_recv)) {
    if (accel_mode) {
      OtherGrid->ReleaseAccelSlab();
      OtherGrid->ReleaseOldAccelSlab();
    } else {
      OtherGrid->DeleteAllFields();
    }
  }

#ifdef TRANSFER
  if (!accel_mode) {
    if (OtherGrid->RTFieldsDirty || OtherGrid->HasRadiation ||
        ProcessorNumber != OtherGrid->ProcessorNumber)
      this->MarkRTFieldsDirty();
    if (OtherGrid->kdissH2IDirty || OtherGrid->kdissH2IActiveNonZero ||
        ProcessorNumber != OtherGrid->ProcessorNumber)
      this->MarkKdissH2IDirty();
  }
#endif

  this->DebugCheck("CopyZonesFromGrid (after)");
  //  PrintToScreenBoundaries(BaryonField[ieint], "int after a copy");
  //   PrintToScreenBoundaries(BaryonField[ietot], "Etot after a copy");
  //  printf("***Labels copy %" ISYM " \n", FieldType[ivy]);

  return SUCCESS;
}
