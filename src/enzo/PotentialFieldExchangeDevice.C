/***********************************************************************
/
/  LEVEL-WIDE POTENTIAL HALO EXCHANGE PLANNER & MPI DRIVERS
/
/  PURPOSE:
/    Extracted from Grid_CopyPotentialField.C. Builds cross-rank and
/    rank-local potential boundary shell plans and executes overlapped
/    GPU (collective neighborhood) or CPU (chunked direct P2P) exchanges.
/
************************************************************************/

// Step 2: Reduce global cross-rank overlap count and finalize local batch.
#ifdef USE_MPI
#include "mpi.h"
#endif /* USE_MPI */

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <map>
#include <unordered_map>
#include <vector>

#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "EnzoBatchExec.h"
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
#include "FastSiblingLocator.h"
#include "Grid.h"
#include "Hierarchy.h"
#include "TopGridData.h"
#include "communication.h"
#include "mpi/EnzoMpi.h"
#include "mpi/EnzoMpiNeighborhood.h"

namespace enzo::grav {

// ---------------------------------------------------------------------------
// BuildLevelPotentialExchangePlan
//
// Purpose: Constructs a reusable per-level communication and shell-copy plan
//   for exchanging overlapping gravitational potential boundary zones across
//   periodic domain images, rank-local siblings, and remote MPI peers.
//
// Geometry & Plan Layout:
//   Enumerates 3D periodic image shifts (`enumerate_periodic_images_3d`) for
//   each destination grid and its FastSiblingLocator siblings (plus self),
//   extracting boundary-shell intersections (`only_boundary = true`). Local
//   overlaps populate `plan.local_dests`/`local_overlaps`; cross-rank faces
//   where `MyProcessorNumber` owns the source pack into peer-ordered
//   `plan.send_faces` (`PotFacePackDesc`) and `send_spans`; inbound cross-rank
//   faces are grouped in canonical `(peer, grid1, s2)` order into
//   `plan.recv_dests`/`recv_overlaps` with flat staging offsets
//   `plan.recv_ov_buf_off`.
//
// Algorithm Steps:
//   Step 1: Enumerate periodic sibling/self boundary overlaps and classify local
//           vs outbound/inbound cross-rank faces.
//   Step 2: Reduce global cross-rank overlap count (GPU MPI) and finalize local
//           destination descriptors.
//   Step 3: Build peer-contiguous outbound `PotFacePackDesc` descriptors/spans.
//   Step 4: Group inbound remote faces per destination grid and finalize.
//
// MPI / GPU Preconditions:
//   `use_gpu` selects device vs host potential pointers. When `use_gpu &&
//   NumberOfProcessors > 1`, `MPI_Allreduce` on `global_xrank_overlaps` is
//   collective across `MPI_COMM_WORLD`. Populates plans only for 3D runs
//   (`MetaData->TopGridRank == 3`).
// ---------------------------------------------------------------------------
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

  // Helper: register a destination grid once and allocate its overlap bucket.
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

  // Step 1: Enumerate periodic sibling + self boundary overlaps for each dst grid.
  for (int g1 = 0; g1 < NumberOfGrids; ++g1) {
    grid *dst = Grids[g1]->GridData;
    const int dst_proc = dst->ReturnProcessorNumber();
    const int nsib = SiblingList[g1].NumberOfSiblings;

    auto process_src = [&](grid *src) {
      const int src_proc = src->ReturnProcessorNumber();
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
              // Cross-rank boundary face: bin by peer rank for coalesced MPI.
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
              // Rank-local overlap: record directly into local shell batch.
              Real *d_src = get_pot_ptr(src);
              Real *d_dst = get_pot_ptr(dst);
              if (d_src == nullptr || d_dst == nullptr) {
                return;
              }
              const std::size_t slot = record_dest(loc_idx, loc_dests, loc_ovs, dst);
              // Append overlap descriptor and record its offset into the flat recv slab.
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

  // Step 2: Reduce global cross-rank overlap count and finalize local batch.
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
  loc_idx.clear();
  finalize_pot_dests(loc_dests, loc_ovs, plan.local_dests, plan.local_overlaps,
                     plan.max_local_shell);

  // Step 3: Pack outbound remote faces into peer-ordered contiguous spans.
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

  // Step 4: Group inbound overlaps per local destination in canonical (peer, grid1, s2) order.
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
      // Append overlap descriptor and record its offset into the flat recv slab.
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

  // Flatten per-dest buffer offsets and finalize GPU/CPU inbound descriptors.
  std::vector<std::size_t> flat_recv_offs;
  for (const auto &v : recv_offs_by_dest) {
    flat_recv_offs.insert(flat_recv_offs.end(), v.begin(), v.end());
  }
  plan.recv_dest_grids.clear();
  for (const auto &kv : recv_idx) {
    plan.recv_dest_grids.push_back(kv.first);
  }
  recv_idx.clear();
  finalize_pot_dests(recv_dests_raw, recv_ovs_raw, plan.recv_dests, plan.recv_overlaps,
                     plan.max_recv_shell, &flat_recv_offs, &plan.recv_ov_buf_off);
}

// Executes the GPU-accelerated potential halo exchange for `plan`: packs
// outbound boundary faces in one batched tiled GPU kernel + D2H sync, starts
// coalesced MPI-3 neighborhood transfers (`MPI_Ineighbor_alltoallv`) while
// overlapping rank-local `ApplyPotentialBatchDevice` shell updates, waits on
// MPI, and scatters/averages (`do_avg`) inbound faces via H2D + batched GPU
// kernel. Marks all modified local/inbound grids device-dirty for `kPotential`.
int ExchangeAndApplyPotentialFacesDevice(LevelPotentialExchangePlan &plan, bool do_avg,
                                         [[maybe_unused]] int level, [[maybe_unused]] Real *h_send,
                                         [[maybe_unused]] Real *d_send,
                                         [[maybe_unused]] Real *h_recv,
                                         [[maybe_unused]] Real *d_recv) {
  // Step 2: Reduce global cross-rank overlap count and finalize local batch.
#ifdef USE_MPI
  constexpr int kPotFaceTag = enzo::mpi::Tag::kPotentialFace;
  const MPI_Datatype mpi_real = enzo::mpi_type<Real>();
  const auto send_slab =
      enzo::mpi::SendRecvSlabPair<Real>::borrow(h_send, d_send, plan.total_send_elems, true);
  const auto recv_slab =
      enzo::mpi::SendRecvSlabPair<Real>::borrow(h_recv, d_recv, plan.total_recv_elems, true);
  std::vector<MPI_Request> requests;

  // 1) Pack all outbound boundary faces in 1 batched tiled GPU kernel + 1 D2H.
  if (!plan.send_faces.empty() && plan.total_send_elems > 0) {
    struct FacePackCount {
      // Device-callable work-item counter for batched face packing.
      ENZO_BEGIN_DECLARE_TARGET
      inline std::int32_t operator()(const PotFacePackDesc &fd) const noexcept {
        return fd.d0 * fd.d1 * fd.d2;
      }
      ENZO_END_DECLARE_TARGET
    };
    Real *out_buf = send_slab.device_ptr();
    enzo::batch::launch_tiled_items<256>(
        plan.send_faces, FacePackCount{},
        [out_buf](const PotFacePackDesc &fd, std::int32_t, std::int32_t idx) noexcept {
          if (fd.d_src == nullptr) {
            return;
          }
          int i = 0;
          int j = 0;
          int k = 0;
          enzo::geo::unflatten_3d_plane(idx, fd.d0, fd.d0 * fd.d1, i, j, k);
          const std::size_t sidx =
              enzo::geo::grid_offset_3d(i + fd.so0, j + fd.so1, k + fd.so2, fd.odim0, fd.odim1);
          out_buf[fd.buf_off + static_cast<std::size_t>(idx)] = fd.d_src[sidx];
        },
        level);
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

// Host CPU potential boundary-shell scatter/averaging kernel. Iterates over
// destination grids in parallel (`ndest >= 2`) and applies each overlap from
// either a local source pointer (`o.d_src`) or unpacked MPI receive buffer
// (`in_buf + (*ov_buf_offs)[oi]`). Updates only the 6 boundary faces of each
// `GravitatingMassField` (full SIMD rows on `j`/`k` outer planes, x-endpoints
// only on interior rows), averaging (`0.5*(dst+src)`) if `do_avg` or overwriting.
void apply_pot_dests_host(const std::vector<PotDestDesc> &dests,
                          const std::vector<PotOverlapDesc> &overlaps, bool do_avg,
                          const Real *in_buf = nullptr,
                          const std::vector<std::size_t> *ov_buf_offs = nullptr) noexcept {
  const int ndest = static_cast<int>(dests.size());
  if (ndest <= 0) {
    return;
  }
#ifdef _OPENMP
#pragma omp parallel for if (ndest >= 2) schedule(dynamic, 1)
#endif
  for (int d = 0; d < ndest; ++d) {
    const PotDestDesc &dd = dests[static_cast<std::size_t>(d)];
    enzo::RestrictPtr<Real> dst = dd.d_dst;
    const int g0 = dd.gdim0;
    const int g1 = dd.gdim1;
    const int g2 = dd.gdim2;
    const int ov_end = dd.ov_off + dd.ov_cnt;
    for (int oi = dd.ov_off; oi < ov_end; ++oi) {
      // Resolve source pointer (unpacked MPI staging buffer vs rank-local grid).
      const PotOverlapDesc &o = overlaps[static_cast<std::size_t>(oi)];
      enzo::RestrictPtr<const Real> src =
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
            // Interior (j, k) row: only update x=0 or x=g0-1 shell endpoints.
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
            // Outer j/k boundary plane: SIMD-vectorized average over full d0 row.
            enzo::RestrictPtr<Real> drow = dst + tidx;
            enzo::RestrictPtr<const Real> srow = src + oidx;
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

// Executes the host CPU potential halo exchange for `plan`: pre-posts
// `irecv_large` receives, OpenMP-packs outbound faces into `h_send` and posts
// `isend_large` sends, overlaps rank-local `apply_pot_dests_host` updates
// while MPI P2P transfers complete (`MPI_Waitall`), and scatters/averages
// (`do_avg`) received `h_recv` overlaps into destination grids.
int ExchangeAndApplyPotentialFacesHost(LevelPotentialExchangePlan &plan, bool do_avg,
                                       [[maybe_unused]] int level,
                                       [[maybe_unused]] std::vector<Real> &h_send,
                                       [[maybe_unused]] std::vector<Real> &h_recv) {
  // Step 2: Reduce global cross-rank overlap count and finalize local batch.
#ifdef USE_MPI
  const bool has_sends = !plan.send_spans.empty() && plan.total_send_elems > 0;
  const bool has_recvs = !plan.recv_spans.empty() && plan.total_recv_elems > 0;
  std::vector<MPI_Request> requests;
  if (has_sends || has_recvs) {
    if (has_sends && h_send.size() < plan.total_send_elems) {
      h_send.resize(plan.total_send_elems);
    }
    if (has_recvs && h_recv.size() < plan.total_recv_elems) {
      h_recv.resize(plan.total_recv_elems);
    }

    constexpr int kPotFaceTag = enzo::mpi::Tag::kPotentialFace;
    const MPI_Datatype mpi_real = enzo::mpi_type<Real>();
    requests.reserve(plan.recv_spans.size() + plan.send_spans.size());

    // 1) Pre-post all non-blocking MPI_Irecv before host packing so incoming rendezvous matches.
    if (has_recvs) {
      for (const PotPeerSpan &rs : plan.recv_spans) {
        if (rs.count > 0) {
          enzo::mpi::irecv_large(h_recv.data() + rs.offset, rs.count, mpi_real, rs.peer,
                                 kPotFaceTag, MPI_COMM_WORLD, requests);
        }
      }
    }

    // 2) Pack outbound face sub-boxes in parallel across OpenMP threads, then post MPI_Isend.
    if (has_sends) {
      const int nfaces = static_cast<int>(plan.send_faces.size());
#ifdef _OPENMP
#pragma omp parallel for if (nfaces >= 2) schedule(dynamic, 1)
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
      for (const PotPeerSpan &ss : plan.send_spans) {
        if (ss.count > 0) {
          enzo::mpi::isend_large(h_send.data() + ss.offset, ss.count, mpi_real, ss.peer,
                                 kPotFaceTag, MPI_COMM_WORLD, requests);
        }
      }
    }
  }

  // Overlap rank-local potential shell copies while P2P MPI transfers are in flight.
  if (!plan.local_dests.empty()) {
    apply_pot_dests_host(plan.local_dests, plan.local_overlaps, do_avg);
  }

  if (!requests.empty()) {
    MPI_Waitall(static_cast<int>(requests.size()), requests.data(), MPI_STATUSES_IGNORE);
  }

  if (has_recvs && !plan.recv_dests.empty()) {
    apply_pot_dests_host(plan.recv_dests, plan.recv_overlaps, do_avg, h_recv.data(),
                         &plan.recv_ov_buf_off);
  }
#else
  if (!plan.local_dests.empty()) {
    apply_pot_dests_host(plan.local_dests, plan.local_overlaps, do_avg);
  }
#endif
  return SUCCESS;
}

}  // namespace enzo::grav
