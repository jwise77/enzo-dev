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
#include "EnzoOpenMP.h"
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

void finalize_pot_dests(std::unordered_map<grid *, std::size_t> &dest_index,
                        std::vector<PotDestDesc> &dest_descs,
                        std::vector<std::vector<PotOverlapDesc>> &overlaps_by_dest,
                        std::vector<PotDestDesc> &out_dests,
                        std::vector<PotOverlapDesc> &out_overlaps, int &out_max_n_shell,
                        std::vector<std::size_t> *src_ov_buf_off = nullptr,
                        std::vector<std::size_t> *out_ov_buf_off = nullptr) {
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
    for (std::size_t d = 0; d < dest_descs.size(); ++d) {
      ov_base[d] = flat_in;
      flat_in += overlaps_by_dest[d].size();
    }
  }
  for (std::size_t d = 0; d < dest_descs.size(); ++d) {
    const auto &ovs = overlaps_by_dest[d];
    if (ovs.empty()) {
      continue;
    }
    PotDestDesc dd = dest_descs[d];
    if (dd.d_dst == nullptr || dd.gdim0 < 2 || dd.gdim1 < 2 || dd.gdim2 < 2) {
      continue;
    }
    dd.n_shell = 2 * dd.gdim0 * dd.gdim1 + 2 * dd.gdim0 * (dd.gdim2 - 2) +
                 2 * (dd.gdim1 - 2) * (dd.gdim2 - 2);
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
  dest_index.clear();
  dest_descs.clear();
  overlaps_by_dest.clear();
}

}  // namespace

namespace enzo::grav {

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
  finalize_pot_dests(st.dest_index, st.dest_descs, st.overlaps_by_dest, out_dests, out_overlaps,
                     out_max_n_shell);
}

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

void BuildLevelPotentialExchangePlan(HierarchyEntry *Grids[], int NumberOfGrids,
                                     SiblingGridList *SiblingList, TopGridData *MetaData,
                                     LevelPotentialExchangePlan &plan, bool use_gpu) {
  plan = LevelPotentialExchangePlan{};
  if (Grids == nullptr || MetaData == nullptr || NumberOfGrids <= 0 || MetaData->TopGridRank != 3) {
    return;
  }

  auto get_pot_ptr = [use_gpu](grid *g) noexcept -> Real * {
    return use_gpu ? g->GetDevicePotentialField() : g->GetPotentialFieldHost();
  };

  std::unordered_map<grid *, std::size_t> loc_idx;
  std::vector<PotDestDesc> loc_dests;
  std::vector<std::vector<PotOverlapDesc>> loc_ovs;

  struct RawRemoteFace {
    int peer = 0;
    grid *dst = nullptr;
    grid *src = nullptr;
    int s0 = 0, s1 = 0, s2 = 0;
    int d0 = 0, d1 = 0, d2 = 0;
    int so0 = 0, so1 = 0, so2 = 0;
    int odim0 = 1, odim1 = 1;
    std::size_t elems = 0;
  };
  std::map<int, std::vector<RawRemoteFace>> send_by_peer;
  std::map<int, std::vector<RawRemoteFace>> recv_by_peer;
  int local_recv_xrank_overlaps = 0;

  auto record_dest = [&](std::unordered_map<grid *, std::size_t> &idx_map,
                         std::vector<PotDestDesc> &dests,
                         std::vector<std::vector<PotOverlapDesc>> &ovs, grid *dst) -> std::size_t {
    auto it = idx_map.find(dst);
    if (it != idx_map.end()) {
      return it->second;
    }
    const std::size_t slot = dests.size();
    idx_map.emplace(dst, slot);
    PotDestDesc dd{};
    dd.d_dst = get_pot_ptr(dst);
    dd.gdim0 = dst->ReturnGravitatingMassFieldDimension(0);
    dd.gdim1 = dst->ReturnGravitatingMassFieldDimension(1);
    dd.gdim2 = dst->ReturnGravitatingMassFieldDimension(2);
    dests.push_back(dd);
    ovs.emplace_back();
    return slot;
  };

  for (int g1 = 0; g1 < NumberOfGrids; ++g1) {
    grid *dst = Grids[g1]->GridData;
    const int dst_proc = dst->ReturnProcessorNumber();
    const int nsib = SiblingList[g1].NumberOfSiblings;

    auto process_src = [&](grid *src) {
      const int src_proc = src->ReturnProcessorNumber();
      if (dst_proc != MyProcessorNumber && src_proc != MyProcessorNumber) {
        return;
      }
      const FLOAT cle_lo[3] = {dst->GetCellLeftEdge(0, 0), dst->GetCellLeftEdge(1, 0),
                               dst->GetCellLeftEdge(2, 0)};
      const FLOAT cle_hi[3] = {dst->GetCellLeftEdge(0, dst->GetGridDimension(0) - 1),
                               dst->GetCellLeftEdge(1, dst->GetGridDimension(1) - 1),
                               dst->GetCellLeftEdge(2, dst->GetGridDimension(2) - 1)};
      enzo::geo::enumerate_periodic_images_3d(
          3, cle_lo, cle_hi, MetaData->LeftFaceBoundaryCondition,
          MetaData->RightFaceBoundaryCondition, DomainLeftEdge, DomainRightEdge,
          /*include_zero_shift=*/true, [&](const FLOAT EdgeOffset[MAX_DIMENSION]) {
            int Start[MAX_DIMENSION], Dim[MAX_DIMENSION], StartOther[MAX_DIMENSION],
                OtherDim[MAX_DIMENSION];
            if (!compute_potential_overlap_box(dst, src, EdgeOffset, /*only_boundary=*/true, Start,
                                               Dim, StartOther, OtherDim)) {
              return;
            }
            if (dst_proc != src_proc) {
              const std::size_t elems = static_cast<std::size_t>(Dim[0]) *
                                        static_cast<std::size_t>(Dim[1]) *
                                        static_cast<std::size_t>(Dim[2]);
              if (src_proc == MyProcessorNumber) {
                send_by_peer[dst_proc].push_back(
                    {dst_proc, dst, src, Start[0], Start[1], Start[2], Dim[0], Dim[1], Dim[2],
                     StartOther[0], StartOther[1], StartOther[2], OtherDim[0], OtherDim[1], elems});
              } else if (dst_proc == MyProcessorNumber) {
                ++local_recv_xrank_overlaps;
                recv_by_peer[src_proc].push_back(
                    {src_proc, dst, src, Start[0], Start[1], Start[2], Dim[0], Dim[1], Dim[2],
                     StartOther[0], StartOther[1], StartOther[2], OtherDim[0], OtherDim[1], elems});
              }
            } else if (dst_proc == MyProcessorNumber) {
              Real *d_src = get_pot_ptr(src);
              Real *d_dst = get_pot_ptr(dst);
              if (d_src == nullptr || d_dst == nullptr) {
                return;
              }
              const std::size_t slot = record_dest(loc_idx, loc_dests, loc_ovs, dst);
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
              loc_ovs[slot].push_back(ov);
            }
          });
    };

    for (int s2 = 0; s2 < nsib; ++s2) {
      process_src(SiblingList[g1].GridList[s2]);
    }
    process_src(dst);
  }

#ifdef USE_MPI
  if (use_gpu && NumberOfProcessors > 1) {
    MPI_Allreduce(&local_recv_xrank_overlaps, &plan.global_xrank_overlaps, 1, enzo::mpi_type<int>(),
                  MPI_SUM, MPI_COMM_WORLD);
  } else {
    plan.global_xrank_overlaps = local_recv_xrank_overlaps;
  }
#else
  plan.global_xrank_overlaps = local_recv_xrank_overlaps;
#endif

  plan.local_dest_grids.clear();
  for (const auto &kv : loc_idx) {
    plan.local_dest_grids.push_back(kv.first);
  }
  finalize_pot_dests(loc_idx, loc_dests, loc_ovs, plan.local_dests, plan.local_overlaps,
                     plan.max_local_shell);

  for (const auto &kv : send_by_peer) {
    const std::size_t peer_off = plan.total_send_elems;
    for (const RawRemoteFace &rf : kv.second) {
      PotFacePackDesc fd{};
      fd.d_src = get_pot_ptr(rf.src);
      fd.odim0 = rf.odim0;
      fd.odim1 = rf.odim1;
      fd.so0 = rf.so0;
      fd.so1 = rf.so1;
      fd.so2 = rf.so2;
      fd.d0 = rf.d0;
      fd.d1 = rf.d1;
      fd.d2 = rf.d2;
      fd.buf_off = plan.total_send_elems;
      plan.send_faces.push_back(fd);
      plan.total_send_elems += rf.elems;
    }
    plan.send_spans.push_back({kv.first, peer_off, plan.total_send_elems - peer_off});
  }

  // Group inbound overlaps per local destination grid in canonical (peer, grid1, s2) order.
  std::unordered_map<grid *, std::size_t> recv_idx;
  std::vector<PotDestDesc> recv_dests_raw;
  std::vector<std::vector<PotOverlapDesc>> recv_ovs_raw;
  std::vector<std::vector<std::size_t>> recv_offs_by_dest;
  for (const auto &kv : recv_by_peer) {
    const std::size_t peer_off = plan.total_recv_elems;
    for (const RawRemoteFace &rf : kv.second) {
      auto it = recv_idx.find(rf.dst);
      std::size_t slot = 0;
      if (it == recv_idx.end()) {
        slot = recv_dests_raw.size();
        recv_idx.emplace(rf.dst, slot);
        PotDestDesc dd{};
        dd.d_dst = get_pot_ptr(rf.dst);
        dd.gdim0 = rf.dst->ReturnGravitatingMassFieldDimension(0);
        dd.gdim1 = rf.dst->ReturnGravitatingMassFieldDimension(1);
        dd.gdim2 = rf.dst->ReturnGravitatingMassFieldDimension(2);
        recv_dests_raw.push_back(dd);
        recv_ovs_raw.emplace_back();
        recv_offs_by_dest.emplace_back();
      } else {
        slot = it->second;
      }
      PotOverlapDesc ov{};
      ov.d_src = nullptr;
      ov.s0 = rf.s0;
      ov.s1 = rf.s1;
      ov.s2 = rf.s2;
      ov.d0 = rf.d0;
      ov.d1 = rf.d1;
      ov.d2 = rf.d2;
      ov.so0 = 0;
      ov.so1 = 0;
      ov.so2 = 0;
      ov.odim0 = rf.d0;
      ov.odim1 = rf.d1;
      recv_ovs_raw[slot].push_back(ov);
      recv_offs_by_dest[slot].push_back(plan.total_recv_elems);
      plan.total_recv_elems += rf.elems;
    }
    plan.recv_spans.push_back({kv.first, peer_off, plan.total_recv_elems - peer_off});
  }

  std::vector<std::size_t> flat_recv_offs;
  for (const auto &v : recv_offs_by_dest) {
    flat_recv_offs.insert(flat_recv_offs.end(), v.begin(), v.end());
  }
  plan.recv_dest_grids.clear();
  for (const auto &kv : recv_idx) {
    plan.recv_dest_grids.push_back(kv.first);
  }
  finalize_pot_dests(recv_idx, recv_dests_raw, recv_ovs_raw, plan.recv_dests, plan.recv_overlaps,
                     plan.max_recv_shell, &flat_recv_offs, &plan.recv_ov_buf_off);
}

int ExchangeAndApplyPotentialFacesDevice(LevelPotentialExchangePlan &plan, bool do_avg,
                                         [[maybe_unused]] int level, [[maybe_unused]] Real *h_send,
                                         [[maybe_unused]] Real *d_send,
                                         [[maybe_unused]] Real *h_recv,
                                         [[maybe_unused]] Real *d_recv) {
#ifdef USE_MPI
  constexpr int kPotFaceTag = enzo::mpi::Tag::kPotentialFace;
  const MPI_Datatype mpi_real = enzo::mpi_type<Real>();
  const auto send_slab =
      enzo::mpi::SendRecvSlabPair<Real>::borrow(h_send, d_send, plan.total_send_elems, true);
  const auto recv_slab =
      enzo::mpi::SendRecvSlabPair<Real>::borrow(h_recv, d_recv, plan.total_recv_elems, true);
  std::vector<MPI_Request> requests;

  // 1) Pack all outbound boundary faces in 1 batched GPU kernel + 1 D2H.
  if (!plan.send_faces.empty() && plan.total_send_elems > 0) {
    int max_face_elems = 0;
    for (const PotFacePackDesc &fd : plan.send_faces) {
      const int n = fd.d0 * fd.d1 * fd.d2;
      if (n > max_face_elems) {
        max_face_elems = n;
      }
    }
    const int nfaces = static_cast<int>(plan.send_faces.size());
    const std::size_t desc_bytes = plan.send_faces.size() * sizeof(PotFacePackDesc);
    const PotFacePackDesc *d_faces = nullptr;
    PotFacePackDesc *d_faces_alloc = nullptr;
    const bool usm = enzo::target::unified_memory_compiled();
    if (usm) {
      d_faces = plan.send_faces.data();
    } else {
      d_faces_alloc =
          static_cast<PotFacePackDesc *>(enzo::device_pool::alloc_device_slab(desc_bytes));
      enzo::device_pool::memcpy_h2d(d_faces_alloc, plan.send_faces.data(), desc_bytes, level,
                                    enzo::target::FieldGroupIndex::kCount);
      d_faces = d_faces_alloc;
    }
    Real *out_buf = send_slab.device_ptr();
    enzo::exec::ExecPolicy pol;
    pol.allow_gpu = true;
    const std::int64_t stride_face = static_cast<std::int64_t>(max_face_elems);
    enzo::exec::parallel_for_1d(
        static_cast<std::int64_t>(nfaces) * stride_face, pol, [=](std::int64_t w) {
          const int fi = static_cast<int>(w / stride_face);
          const int idx = static_cast<int>(w - static_cast<std::int64_t>(fi) * stride_face);
          const PotFacePackDesc fd = d_faces[fi];
          const int plane = fd.d0 * fd.d1;
          const int tot = plane * fd.d2;
          if (idx >= tot || fd.d_src == nullptr) {
            return;
          }
          const int k = idx / plane;
          const int rem = idx - k * plane;
          const int j = rem / fd.d0;
          const int i = rem - j * fd.d0;
          const std::size_t sidx =
              (static_cast<std::size_t>(k + fd.so2) * static_cast<std::size_t>(fd.odim1) +
               static_cast<std::size_t>(j + fd.so1)) *
                  static_cast<std::size_t>(fd.odim0) +
              static_cast<std::size_t>(i + fd.so0);
          out_buf[fd.buf_off + static_cast<std::size_t>(idx)] = fd.d_src[sidx];
        });
    if (d_faces_alloc != nullptr) {
      enzo::device_pool::free_device_slab(d_faces_alloc, desc_bytes);
    }
    send_slab.sync_d2h(level, enzo::target::FieldGroupIndex::kPotential);
  }

  // 2) Launch coalesced MPI-3 neighborhood exchange (MPI_Ineighbor_alltoallv).
  const enzo::mpi::NeighborhoodPlanKey nb_key{enzo::mpi::NeighborhoodSlot::kPotentialFace, level, 1,
                                              0};
  enzo::mpi::exchange_peer_spans_collective_async(nb_key, send_slab.mpi_ptr(), plan.send_spans,
                                                  recv_slab.mpi_ptr(), plan.recv_spans, mpi_real,
                                                  kPotFaceTag, MPI_COMM_WORLD, requests);

  // 3) Overlap rank-local shell copies on GPU while MPI super-buffers are in flight.
  if (!plan.local_dests.empty()) {
    ApplyPotentialBatchDevice(plan.local_dests.data(), static_cast<int>(plan.local_dests.size()),
                              plan.local_overlaps.data(),
                              static_cast<int>(plan.local_overlaps.size()), plan.max_local_shell,
                              /*override_do_avg=*/true, /*do_avg_override=*/do_avg);
    for (grid *dg : plan.local_dest_grids) {
      dg->MarkDeviceDirty(enzo::target::FieldGroupIndex::kPotential);
    }
  }

  // 4) Complete MPI super-buffer transfers.
  if (!requests.empty()) {
    MPI_Waitall(static_cast<int>(requests.size()), requests.data(), MPI_STATUSES_IGNORE);
  }

  // 5) 1 H2D + 1 batched GPU scatter/average kernel for all inbound cross-rank faces.
  if (!plan.recv_dests.empty() && plan.total_recv_elems > 0) {
    Real *in_buf = recv_slab.device_ptr();
    recv_slab.sync_h2d(level, enzo::target::FieldGroupIndex::kPotential);
    std::vector<PotOverlapDesc> bound_ovs = plan.recv_overlaps;
    for (std::size_t i = 0; i < bound_ovs.size(); ++i) {
      bound_ovs[i].d_src = in_buf + plan.recv_ov_buf_off[i];
    }
    ApplyPotentialBatchDevice(plan.recv_dests.data(), static_cast<int>(plan.recv_dests.size()),
                              bound_ovs.data(), static_cast<int>(bound_ovs.size()),
                              plan.max_recv_shell, /*override_do_avg=*/true,
                              /*do_avg_override=*/do_avg);
    for (grid *dg : plan.recv_dest_grids) {
      dg->MarkDeviceDirty(enzo::target::FieldGroupIndex::kPotential);
    }
  }
#else
  if (!plan.local_dests.empty()) {
    ApplyPotentialBatchDevice(plan.local_dests.data(), static_cast<int>(plan.local_dests.size()),
                              plan.local_overlaps.data(),
                              static_cast<int>(plan.local_overlaps.size()), plan.max_local_shell,
                              /*override_do_avg=*/true, /*do_avg_override=*/do_avg);
  }
#endif
  return SUCCESS;
}

namespace {

void apply_pot_dests_host(const std::vector<PotDestDesc> &dests,
                          const std::vector<PotOverlapDesc> &overlaps, bool do_avg,
                          const Real *in_buf = nullptr,
                          const std::vector<std::size_t> *ov_buf_offs = nullptr) noexcept {
  const int ndest = static_cast<int>(dests.size());
  if (ndest <= 0) {
    return;
  }
  [[maybe_unused]] const bool par_apply = (ndest >= 2 && overlaps.size() >= 8u);
#ifdef _OPENMP
#pragma omp parallel for if (par_apply) schedule(dynamic, 1)
#endif
  for (int d = 0; d < ndest; ++d) {
    const PotDestDesc &dd = dests[static_cast<std::size_t>(d)];
    Real *__restrict__ dst = dd.d_dst;
    const int g0 = dd.gdim0;
    const int g1 = dd.gdim1;
    const int g2 = dd.gdim2;
    const int ov_end = dd.ov_off + dd.ov_cnt;
    for (int oi = dd.ov_off; oi < ov_end; ++oi) {
      const PotOverlapDesc &o = overlaps[static_cast<std::size_t>(oi)];
      const Real *__restrict__ src =
          (in_buf != nullptr && ov_buf_offs != nullptr)
              ? (in_buf + (*ov_buf_offs)[static_cast<std::size_t>(oi)])
              : o.d_src;
      if (src == nullptr) {
        continue;
      }
      const int d0 = o.d0;
      const int d1 = o.d1;
      const int d2 = o.d2;
      const int s0 = o.s0;
      const int s1 = o.s1;
      const int s2 = o.s2;
      const int so0 = o.so0;
      const int so1 = o.so1;
      const int so2 = o.so2;
      const int odim0 = o.odim0;
      const int odim1 = o.odim1;
      const bool touch_x0 = (s0 == 0);
      const bool touch_x1 = (s0 + d0 == g0);
      for (int k = 0; k < d2; ++k) {
        const bool on_k = (k + s2 == 0 || k + s2 == g2 - 1);
        const std::size_t dst_k = static_cast<std::size_t>(k + s2) * static_cast<std::size_t>(g1);
        const std::size_t src_k =
            static_cast<std::size_t>(k + so2) * static_cast<std::size_t>(odim1);
        for (int j = 0; j < d1; ++j) {
          const bool on_jk = on_k || (j + s1 == 0 || j + s1 == g1 - 1);
          const std::size_t tidx =
              (dst_k + static_cast<std::size_t>(j + s1)) * static_cast<std::size_t>(g0) +
              static_cast<std::size_t>(s0);
          const std::size_t oidx =
              (src_k + static_cast<std::size_t>(j + so1)) * static_cast<std::size_t>(odim0) +
              static_cast<std::size_t>(so0);
          if (!on_jk) {
            if (do_avg) {
              if (touch_x0) {
                dst[tidx] = Real(0.5) * (dst[tidx] + src[oidx]);
              }
              if (touch_x1) {
                dst[tidx + d0 - 1] = Real(0.5) * (dst[tidx + d0 - 1] + src[oidx + d0 - 1]);
              }
            } else {
              if (touch_x0) {
                dst[tidx] = src[oidx];
              }
              if (touch_x1) {
                dst[tidx + d0 - 1] = src[oidx + d0 - 1];
              }
            }
          } else if (do_avg) {
            Real *__restrict__ drow = dst + tidx;
            const Real *__restrict__ srow = src + oidx;
#ifdef _OPENMP
#pragma omp simd
#endif
            for (int i = 0; i < d0; ++i) {
              drow[i] = Real(0.5) * (drow[i] + srow[i]);
            }
          } else {
            std::memcpy(dst + tidx, src + oidx, static_cast<std::size_t>(d0) * sizeof(Real));
          }
        }
      }
    }
  }
}

}  // namespace

PotHostProfStats &GlobalPotHostProfStats() noexcept {
  static PotHostProfStats s;
  return s;
}

int ExchangeAndApplyPotentialFacesHost(LevelPotentialExchangePlan &plan, bool do_avg,
                                       [[maybe_unused]] int level,
                                       [[maybe_unused]] std::vector<Real> &h_send,
                                       [[maybe_unused]] std::vector<Real> &h_recv) {
  const bool prof_on = enzo_omp::profile_enabled();
  auto &ps = GlobalPotHostProfStats();
  if (prof_on) {
    ps.exch_calls += 1;
  }
#ifdef USE_MPI
  const bool has_sends = !plan.send_spans.empty() && plan.total_send_elems > 0;
  const bool has_recvs = !plan.recv_spans.empty() && plan.total_recv_elems > 0;
  std::vector<MPI_Request> requests;
  const double tp0 = prof_on ? enzo_omp::profile_wtime() : 0.0;
  if (has_sends || has_recvs) {
    if (has_sends && h_send.size() < plan.total_send_elems) {
      h_send.resize(plan.total_send_elems);
    }
    if (has_recvs && h_recv.size() < plan.total_recv_elems) {
      h_recv.resize(plan.total_recv_elems);
    }

    constexpr int kPotFaceTag = enzo::mpi::Tag::kPotentialFace;
    const MPI_Datatype mpi_real = enzo::mpi_type<Real>();
    requests.reserve(plan.send_spans.size() + plan.recv_spans.size());

    // Post receives immediately before packing so inbound transfers can match without delay.
    if (has_recvs) {
      for (const auto &rs : plan.recv_spans) {
        std::size_t rem = rs.count;
        std::size_t off = rs.offset;
        while (rem > 0) {
          const std::size_t chunk = std::min(rem, enzo::mpi::kLargeChunkLimit);
          MPI_Request req = MPI_REQUEST_NULL;
          MPI_Irecv(h_recv.data() + off, enzo::mpi_count(chunk), mpi_real, rs.peer, kPotFaceTag,
                    MPI_COMM_WORLD, &req);
          requests.push_back(req);
          off += chunk;
          rem -= chunk;
        }
      }
    }

    if (has_sends) {
      const int nfaces = static_cast<int>(plan.send_faces.size());
#ifdef _OPENMP
#pragma omp parallel for if (nfaces >= 2 && plan.total_send_elems >= 4096u) schedule(dynamic, 1)
#endif
      for (int fi = 0; fi < nfaces; ++fi) {
        const PotFacePackDesc &fd = plan.send_faces[static_cast<std::size_t>(fi)];
        if (fd.d_src == nullptr) {
          continue;
        }
        Real *dst = h_send.data() + fd.buf_off;
        const std::size_t row_bytes = static_cast<std::size_t>(fd.d0) * sizeof(Real);
        std::size_t out_off = 0;
        for (int k = 0; k < fd.d2; ++k) {
          const std::size_t sk =
              static_cast<std::size_t>(k + fd.so2) * static_cast<std::size_t>(fd.odim1);
          for (int j = 0; j < fd.d1; ++j) {
            const std::size_t sidx =
                (sk + static_cast<std::size_t>(j + fd.so1)) * static_cast<std::size_t>(fd.odim0) +
                static_cast<std::size_t>(fd.so0);
            std::memcpy(dst + out_off, fd.d_src + sidx, row_bytes);
            out_off += static_cast<std::size_t>(fd.d0);
          }
        }
      }

      for (const auto &ss : plan.send_spans) {
        std::size_t rem = ss.count;
        std::size_t off = ss.offset;
        while (rem > 0) {
          const std::size_t chunk = std::min(rem, enzo::mpi::kLargeChunkLimit);
          MPI_Request req = MPI_REQUEST_NULL;
          MPI_Isend(h_send.data() + off, enzo::mpi_count(chunk), mpi_real, ss.peer, kPotFaceTag,
                    MPI_COMM_WORLD, &req);
          requests.push_back(req);
          off += chunk;
          rem -= chunk;
        }
      }
    }
  }
  const double tp1 = prof_on ? enzo_omp::profile_wtime() : 0.0;
  if (prof_on) ps.t_pack_s += (tp1 - tp0);

  // Overlap rank-local potential shell copies while P2P MPI transfers are in flight.
  if (!plan.local_dests.empty()) {
    apply_pot_dests_host(plan.local_dests, plan.local_overlaps, do_avg);
  }
  const double tp2 = prof_on ? enzo_omp::profile_wtime() : 0.0;
  if (prof_on) ps.t_local_s += (tp2 - tp1);

  if (!requests.empty()) {
    MPI_Waitall(static_cast<int>(requests.size()), requests.data(), MPI_STATUSES_IGNORE);
  }
  const double tp3 = prof_on ? enzo_omp::profile_wtime() : 0.0;
  if (prof_on) ps.t_wait_s += (tp3 - tp2);

  if (has_recvs && !plan.recv_dests.empty()) {
    apply_pot_dests_host(plan.recv_dests, plan.recv_overlaps, do_avg, h_recv.data(),
                         &plan.recv_ov_buf_off);
  }
  if (prof_on) ps.t_apply_s += (enzo_omp::profile_wtime() - tp3);
#else
  if (!plan.local_dests.empty()) {
    apply_pot_dests_host(plan.local_dests, plan.local_overlaps, do_avg);
  }
#endif
  return SUCCESS;
}

HostPotentialExchangeSession::~HostPotentialExchangeSession() noexcept { finalize(); }

void HostPotentialExchangeSession::finalize() noexcept {
#ifdef USE_MPI
  int finalized = 0;
  MPI_Finalized(&finalized);
  if (!finalized) {
    for (MPI_Request &req : recv_reqs_) {
      if (req != MPI_REQUEST_NULL) {
        MPI_Request_free(&req);
      }
    }
    for (MPI_Request &req : send_reqs_) {
      if (req != MPI_REQUEST_NULL) {
        MPI_Request_free(&req);
      }
    }
  }
  recv_reqs_.clear();
  send_reqs_.clear();
#endif
  plan_ = nullptr;
  h_send_ = nullptr;
  h_recv_ = nullptr;
  has_sends_ = false;
  has_recvs_ = false;
  recvs_started_ = false;
}

void HostPotentialExchangeSession::init(LevelPotentialExchangePlan &plan,
                                        [[maybe_unused]] int level, std::vector<Real> &h_send,
                                        std::vector<Real> &h_recv) {
  finalize();
  plan_ = &plan;
  h_send_ = &h_send;
  h_recv_ = &h_recv;
#ifdef USE_MPI
  has_sends_ = !plan.send_spans.empty() && plan.total_send_elems > 0;
  has_recvs_ = !plan.recv_spans.empty() && plan.total_recv_elems > 0;
  if (has_sends_ && h_send.size() < plan.total_send_elems) {
    h_send.resize(plan.total_send_elems);
  }
  if (has_recvs_ && h_recv.size() < plan.total_recv_elems) {
    h_recv.resize(plan.total_recv_elems);
  }
  constexpr int kPotFaceTag = enzo::mpi::Tag::kPotentialFace;
  const MPI_Datatype mpi_real = enzo::mpi_type<Real>();
  if (has_recvs_) {
    recv_reqs_.reserve(plan.recv_spans.size());
    for (const auto &rs : plan.recv_spans) {
      std::size_t rem = rs.count;
      std::size_t off = rs.offset;
      while (rem > 0) {
        const std::size_t chunk = std::min(rem, enzo::mpi::kLargeChunkLimit);
        MPI_Request req = MPI_REQUEST_NULL;
        MPI_Recv_init(h_recv.data() + off, enzo::mpi_count(chunk), mpi_real, rs.peer, kPotFaceTag,
                      MPI_COMM_WORLD, &req);
        recv_reqs_.push_back(req);
        off += chunk;
        rem -= chunk;
      }
    }
  }
  if (has_sends_) {
    send_reqs_.reserve(plan.send_spans.size());
    for (const auto &ss : plan.send_spans) {
      std::size_t rem = ss.count;
      std::size_t off = ss.offset;
      while (rem > 0) {
        const std::size_t chunk = std::min(rem, enzo::mpi::kLargeChunkLimit);
        MPI_Request req = MPI_REQUEST_NULL;
        MPI_Send_init(h_send.data() + off, enzo::mpi_count(chunk), mpi_real, ss.peer, kPotFaceTag,
                      MPI_COMM_WORLD, &req);
        send_reqs_.push_back(req);
        off += chunk;
        rem -= chunk;
      }
    }
  }
#endif
}

void HostPotentialExchangeSession::start_receives() {
#ifdef USE_MPI
  if (!recv_reqs_.empty() && !recvs_started_) {
    const bool prof_on = enzo_omp::profile_enabled();
    const double t0 = prof_on ? enzo_omp::profile_wtime() : 0.0;
    MPI_Startall(static_cast<int>(recv_reqs_.size()), recv_reqs_.data());
    recvs_started_ = true;
    if (prof_on) {
      GlobalPotHostProfStats().t_pack_s += (enzo_omp::profile_wtime() - t0);
    }
  }
#endif
}

int HostPotentialExchangeSession::exchange_and_apply(bool do_avg) {
  if (plan_ == nullptr) {
    return SUCCESS;
  }
  const bool prof_on = enzo_omp::profile_enabled();
  auto &ps = GlobalPotHostProfStats();
  if (prof_on) {
    ps.exch_calls += 1;
  }
#ifdef USE_MPI
  const double tp0 = prof_on ? enzo_omp::profile_wtime() : 0.0;
  if (!recv_reqs_.empty() && !recvs_started_) {
    MPI_Startall(static_cast<int>(recv_reqs_.size()), recv_reqs_.data());
    recvs_started_ = true;
  }
  if (has_sends_) {
    const int nfaces = static_cast<int>(plan_->send_faces.size());
    Real *send_base = h_send_->data();
#ifdef _OPENMP
#pragma omp parallel for if (nfaces >= 2 && plan_->total_send_elems >= 4096u) schedule(dynamic, 1)
#endif
    for (int fi = 0; fi < nfaces; ++fi) {
      const PotFacePackDesc &fd = plan_->send_faces[static_cast<std::size_t>(fi)];
      if (fd.d_src == nullptr) {
        continue;
      }
      Real *dst = send_base + fd.buf_off;
      const std::size_t row_bytes = static_cast<std::size_t>(fd.d0) * sizeof(Real);
      std::size_t out_off = 0;
      for (int k = 0; k < fd.d2; ++k) {
        const std::size_t sk =
            static_cast<std::size_t>(k + fd.so2) * static_cast<std::size_t>(fd.odim1);
        for (int j = 0; j < fd.d1; ++j) {
          const std::size_t sidx =
              (sk + static_cast<std::size_t>(j + fd.so1)) * static_cast<std::size_t>(fd.odim0) +
              static_cast<std::size_t>(fd.so0);
          std::memcpy(dst + out_off, fd.d_src + sidx, row_bytes);
          out_off += static_cast<std::size_t>(fd.d0);
        }
      }
    }
    if (!send_reqs_.empty()) {
      MPI_Startall(static_cast<int>(send_reqs_.size()), send_reqs_.data());
    }
  }
  const double tp1 = prof_on ? enzo_omp::profile_wtime() : 0.0;
  if (prof_on) {
    ps.t_pack_s += (tp1 - tp0);
  }

  // Overlap rank-local potential shell copies while P2P MPI transfers are in flight.
  if (!plan_->local_dests.empty()) {
    apply_pot_dests_host(plan_->local_dests, plan_->local_overlaps, do_avg);
  }
  const double tp2 = prof_on ? enzo_omp::profile_wtime() : 0.0;
  if (prof_on) {
    ps.t_local_s += (tp2 - tp1);
  }

  // Complete inbound receives first and immediately apply received boundary faces while outbound
  // send requests finish draining in parallel.
  if (!recv_reqs_.empty()) {
    MPI_Waitall(static_cast<int>(recv_reqs_.size()), recv_reqs_.data(), MPI_STATUSES_IGNORE);
    recvs_started_ = false;
  }
  const double tp3 = prof_on ? enzo_omp::profile_wtime() : 0.0;
  if (prof_on) {
    ps.t_wait_s += (tp3 - tp2);
  }

  if (has_recvs_ && !plan_->recv_dests.empty()) {
    apply_pot_dests_host(plan_->recv_dests, plan_->recv_overlaps, do_avg, h_recv_->data(),
                         &plan_->recv_ov_buf_off);
  }
  const double tp4 = prof_on ? enzo_omp::profile_wtime() : 0.0;
  if (prof_on) {
    ps.t_apply_s += (tp4 - tp3);
  }

  if (!send_reqs_.empty()) {
    MPI_Waitall(static_cast<int>(send_reqs_.size()), send_reqs_.data(), MPI_STATUSES_IGNORE);
    if (prof_on) {
      ps.t_wait_s += (enzo_omp::profile_wtime() - tp4);
    }
  }
#else
  if (!plan_->local_dests.empty()) {
    apply_pot_dests_host(plan_->local_dests, plan_->local_overlaps, do_avg);
  }
#endif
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

int grid::CopyPotentialField(grid *OtherGrid, FLOAT EdgeOffset[MAX_DIMENSION]) {
  /* Return if this doesn't involve us. */

  if (ProcessorNumber != MyProcessorNumber && OtherGrid->ProcessorNumber != MyProcessorNumber)
    return SUCCESS;

  /* declarations */

  int dim, OnlyBoundary = FALSE;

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
  int Start[MAX_DIMENSION], End[MAX_DIMENSION];
  int StartOther[MAX_DIMENSION], Dim[MAX_DIMENSION];
  int OtherDim[MAX_DIMENSION];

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
      ProcessorNumber != OtherGrid->ProcessorNumber && MyProcessorNumber == ProcessorNumber) {
    stage_copy_potential_receive(this, OtherGrid, EdgeOffset, GridRank);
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
    std::optional<enzo::device_pool::ScopedStagingBuffer> remote_stage;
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
