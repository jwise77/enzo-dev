/***********************************************************************
/
/  COALESCED HOST-PATH GRAVITATING MASS OVERLAP MPI EXCHANGE
/
/  PURPOSE:
/    Implements enzo::grav::HostMassOverlapExchange for 3D multi-rank
/    sibling overlap communication during PrepareGravitatingMassField2a
/    (additive PMF accumulation) and CopyOverlappingMassField (GMF copy).
/
************************************************************************/

#ifdef USE_MPI
#include <mpi.h>
#endif

#include <algorithm>
#include <cstddef>
#include <cstring>
#include <unordered_map>
#include <vector>

#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "EnzoBoxGeometry.h"
#include "PrepareDensityFieldHostExchange.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "FastSiblingLocator.h"
#include "Grid.h"
#include "Hierarchy.h"
#include "TopGridData.h"
#include "mpi/EnzoMpi.h"

namespace enzo::grav {

#ifdef USE_MPI
namespace {

struct HostMassOverlapBox {
  int s0 = 0;
  int s1 = 0;
  int s2 = 0;
  int d0 = 0;
  int d1 = 0;
  int d2 = 0;
  int so0 = 0;
  int so1 = 0;
  int so2 = 0;
  int odim0 = 1;
  int odim1 = 1;
  std::size_t elems = 0;
};

// Computes the 3D cell-index intersection between destination GMF and source
// GMF (kCopyGmf) or PMF (kAddPmf) shifted by periodic offset EdgeOffset.
bool compute_host_mass_overlap_box(grid *dst, grid *src, const FLOAT EdgeOffset[MAX_DIMENSION],
                                   HostMassOverlapOp op, HostMassOverlapBox &out) noexcept {
  const FLOAT dst_dx = dst->ReturnGravitatingMassFieldCellSize();
  const FLOAT src_dx = (op == HostMassOverlapOp::kCopyGmf)
                           ? src->ReturnGravitatingMassFieldCellSize()
                           : src->ReturnGravitatingMassFieldParticlesCellSize();
  if (dst_dx <= FLOAT(0.0) || src_dx <= FLOAT(0.0)) {
    return false;
  }
  FLOAT left[MAX_DIMENSION];
  FLOAT right[MAX_DIMENSION];
  for (int dim = 0; dim < 3; ++dim) {
    const FLOAT dst_le = dst->ReturnGravitatingMassFieldLeftEdge(dim) + EdgeOffset[dim];
    const FLOAT dst_re = dst_le + dst_dx * dst->ReturnGravitatingMassFieldDimension(dim);
    FLOAT src_le = FLOAT(0.0);
    FLOAT src_re = FLOAT(0.0);
    if (op == HostMassOverlapOp::kCopyGmf) {
      src_le = src->GetGridLeftEdge(dim);
      src_re = src->GetGridRightEdge(dim);
    } else {
      src_le = src->ReturnGravitatingMassFieldParticlesLeftEdge(dim);
      src_re = src_le + src_dx * src->ReturnGravitatingMassFieldParticlesDimension(dim);
    }
    left[dim] = enzo::max(dst_le, src_le);
    right[dim] = enzo::min(dst_re, src_re);
    if (op == HostMassOverlapOp::kCopyGmf) {
      if (left[dim] >= right[dim]) {
        return false;
      }
    } else {
      if (left[dim] + FLOAT(0.5) * dst_dx >= right[dim]) {
        return false;
      }
    }
  }
  // Compute cell-index overlap bounds and source/destination strides.
  int start[3] = {0, 0, 0};
  int dim_n[3] = {1, 1, 1};
  int start_other[3] = {0, 0, 0};
  int other_dim[3] = {1, 1, 1};
  for (int dim = 0; dim < 3; ++dim) {
    const FLOAT dst_le = dst->ReturnGravitatingMassFieldLeftEdge(dim) + EdgeOffset[dim];
    const FLOAT src_field_le = (op == HostMassOverlapOp::kCopyGmf)
                                   ? src->ReturnGravitatingMassFieldLeftEdge(dim)
                                   : src->ReturnGravitatingMassFieldParticlesLeftEdge(dim);
    start[dim] = enzo::nint((left[dim] - dst_le) / dst_dx);
    const int end_i = enzo::nint((right[dim] - dst_le) / dst_dx) - 1;
    if (end_i < start[dim]) {
      return false;
    }
    dim_n[dim] = end_i - start[dim] + 1;
    start_other[dim] = enzo::nint((left[dim] - src_field_le) / src_dx);
    other_dim[dim] = (op == HostMassOverlapOp::kCopyGmf)
                         ? src->ReturnGravitatingMassFieldDimension(dim)
                         : src->ReturnGravitatingMassFieldParticlesDimension(dim);
  }
  out.s0 = start[0];
  out.s1 = start[1];
  out.s2 = start[2];
  out.d0 = dim_n[0];
  out.d1 = dim_n[1];
  out.d2 = dim_n[2];
  out.so0 = start_other[0];
  out.so1 = start_other[1];
  out.so2 = start_other[2];
  out.odim0 = other_dim[0];
  out.odim1 = other_dim[1];
  out.elems = static_cast<std::size_t>(dim_n[0]) * static_cast<std::size_t>(dim_n[1]) *
              static_cast<std::size_t>(dim_n[2]);
  return out.elems > 0;
}

}  // namespace
#endif  // USE_MPI

// Enumerates all 3D periodic cross-rank sibling overlaps, coalesces send/recv
// spans per peer rank inside pooled SendRecvSlabPair<Real> buffers, posts
// irecv_large receives, packs outbound faces with OpenMP, and posts isend_large.
// Caller must invoke wait_and_apply() after local work to complete transfers.
void HostMassOverlapExchange::build_and_start([[maybe_unused]] HierarchyEntry *Grids[],
                                              [[maybe_unused]] int NumberOfGrids,
                                              [[maybe_unused]] SiblingGridList *SiblingList,
                                              [[maybe_unused]] TopGridData *MetaData,
                                              [[maybe_unused]] HostMassOverlapOp op,
                                              [[maybe_unused]] int mpi_tag) {
#ifdef USE_MPI
  op_ = op;
  send_reqs_.clear();
  recv_reqs_.clear();
  shm_recvs_.clear();
  recv_dests_.clear();
  recv_items_.clear();
  send_slab_.reset();
  recv_slab_.reset();
  total_send_elems_ = 0;
  total_recv_elems_ = 0;
  if (Grids == nullptr || SiblingList == nullptr || MetaData == nullptr || NumberOfGrids <= 0) {
    return;
  }

  struct RawSend {
    const Real *src_ptr = nullptr;
    HostMassOverlapBox box;
    std::size_t buf_off = 0;
  };
  struct RawRecv {
    grid *dst = nullptr;
    HostMassOverlapBox box;
  };
  const int nranks = std::max(1, NumberOfProcessors);
  static std::vector<std::vector<RawSend>> send_by_peer;
  static std::vector<std::vector<RawRecv>> recv_by_peer;
  static std::vector<int> send_peers;
  static std::vector<int> recv_peers;
  if (static_cast<int>(send_by_peer.size()) < nranks) {
    send_by_peer.resize(static_cast<std::size_t>(nranks));
  }
  if (static_cast<int>(recv_by_peer.size()) < nranks) {
    recv_by_peer.resize(static_cast<std::size_t>(nranks));
  }
  send_peers.clear();
  recv_peers.clear();

  // Step 1: Collect cross-rank periodic overlap boxes grouped by peer rank.
  for (int g1 = 0; g1 < NumberOfGrids; ++g1) {
    grid *dst = Grids[g1]->GridData;
    const int dst_proc = dst->ReturnProcessorNumber();
    const int nsib = SiblingList[g1].NumberOfSiblings;
    if (nsib <= 0) {
      continue;
    }
    const FLOAT cle_lo[3] = {dst->GetCellLeftEdge(0, 0), dst->GetCellLeftEdge(1, 0),
                             dst->GetCellLeftEdge(2, 0)};
    const FLOAT cle_hi[3] = {dst->GetCellLeftEdge(0, dst->GetGridDimension(0) - 1),
                             dst->GetCellLeftEdge(1, dst->GetGridDimension(1) - 1),
                             dst->GetCellLeftEdge(2, dst->GetGridDimension(2) - 1)};
    for (int s2 = 0; s2 < nsib; ++s2) {
      grid *src = SiblingList[g1].GridList[s2];
      const int src_proc = src->ReturnProcessorNumber();
      if (dst_proc == src_proc ||
          (dst_proc != MyProcessorNumber && src_proc != MyProcessorNumber)) {
        continue;
      }
      enzo::geo::enumerate_periodic_images_3d(
          3, cle_lo, cle_hi, MetaData->LeftFaceBoundaryCondition,
          MetaData->RightFaceBoundaryCondition, DomainLeftEdge, DomainRightEdge,
          /*include_zero_shift=*/true, [&](const FLOAT EdgeOffset[MAX_DIMENSION]) {
            HostMassOverlapBox box;
            if (!compute_host_mass_overlap_box(dst, src, EdgeOffset, op, box)) {
              return;
            }
            if (src_proc == MyProcessorNumber) {
              const Real *sp = (op == HostMassOverlapOp::kCopyGmf)
                                   ? src->GetGravitatingMassFieldHost()
                                   : src->GetGravitatingMassFieldParticlesHost();
              auto &vec = send_by_peer[static_cast<std::size_t>(dst_proc)];
              if (vec.empty()) {
                send_peers.push_back(dst_proc);
              }
              vec.push_back({sp, box, 0});
            } else {
              auto &vec = recv_by_peer[static_cast<std::size_t>(src_proc)];
              if (vec.empty()) {
                recv_peers.push_back(src_proc);
              }
              vec.push_back({dst, box});
            }
          });
    }
  }

  std::sort(send_peers.begin(), send_peers.end());
  std::sort(recv_peers.begin(), recv_peers.end());

  // Step 2: Flatten outbound spans and group inbound overlaps by destination grid.
  struct PeerSpan {
    int peer = 0;
    std::size_t off = 0;
    std::size_t count = 0;
  };
  static std::vector<RawSend> flat_sends;
  static std::vector<PeerSpan> send_spans;
  flat_sends.clear();
  send_spans.clear();
  send_spans.reserve(send_peers.size());
  for (int p : send_peers) {
    const std::size_t peer_off = total_send_elems_;
    auto &vec = send_by_peer[static_cast<std::size_t>(p)];
    for (RawSend &rs : vec) {
      rs.buf_off = total_send_elems_;
      total_send_elems_ += rs.box.elems;
      flat_sends.push_back(rs);
    }
    vec.clear();
    send_spans.push_back({p, peer_off, total_send_elems_ - peer_off});
  }

  // Group inbound overlaps by destination grid so OpenMP unpacking is conflict-free.
  std::unordered_map<grid *, std::size_t> dst_idx;
  std::vector<std::vector<RecvItem>> items_by_dst;
  static std::vector<PeerSpan> recv_spans;
  recv_spans.clear();
  recv_spans.reserve(recv_peers.size());
  for (int p : recv_peers) {
    const std::size_t peer_off = total_recv_elems_;
    auto &vec = recv_by_peer[static_cast<std::size_t>(p)];
    for (const RawRecv &rr : vec) {
      auto it = dst_idx.find(rr.dst);
      std::size_t slot = 0;
      if (it == dst_idx.end()) {
        slot = recv_dests_.size();
        dst_idx.emplace(rr.dst, slot);
        RecvDest rd{};
        rd.dst_ptr = rr.dst->GetGravitatingMassFieldHost();
        rd.tdim0 = rr.dst->ReturnGravitatingMassFieldDimension(0);
        rd.tdim1 = rr.dst->ReturnGravitatingMassFieldDimension(1);
        recv_dests_.push_back(rd);
        items_by_dst.emplace_back();
      } else {
        slot = it->second;
      }
      RecvItem item{};
      item.s0 = rr.box.s0;
      item.s1 = rr.box.s1;
      item.s2 = rr.box.s2;
      item.d0 = rr.box.d0;
      item.d1 = rr.box.d1;
      item.d2 = rr.box.d2;
      item.buf_off = total_recv_elems_;
      items_by_dst[slot].push_back(item);
      total_recv_elems_ += rr.box.elems;
    }
    vec.clear();
    recv_spans.push_back({p, peer_off, total_recv_elems_ - peer_off});
  }
  for (std::size_t d = 0; d < recv_dests_.size(); ++d) {
    recv_dests_[d].begin = recv_items_.size();
    recv_items_.insert(recv_items_.end(), items_by_dst[d].begin(), items_by_dst[d].end());
    recv_dests_[d].end = recv_items_.size();
  }

  // Step 3: Borrow grow-only persistent host slabs, post irecv_large (or SHM), pack, and send.
  static std::vector<Real> g_mass_send_pool;
  static std::vector<Real> g_mass_recv_pool;
  const MPI_Datatype mpi_real = enzo::mpi_type<Real>();
  auto &shm = enzo::mpi::NodeShmP2PChannel::get(enzo::mpi::ShmP2PChannelId::kMassOverlap);
  shm.ensure_initialized();
  // Borrow persistent slabs and launch non-blocking receives before packing sends.
  if (total_recv_elems_ > 0) {
    if (g_mass_recv_pool.size() < total_recv_elems_) {
      g_mass_recv_pool.resize(total_recv_elems_);
    }
    recv_slab_ = enzo::mpi::SendRecvSlabPair<Real>::borrow(g_mass_recv_pool.data(), nullptr,
                                                           total_recv_elems_, /*on_dev=*/false);
    recv_reqs_.reserve(recv_spans.size());
    shm_recvs_.reserve(recv_spans.size());
    for (const PeerSpan &sp : recv_spans) {
      if (shm.can_fit_bytes(sp.count * sizeof(Real))) {
        shm_recvs_.push_back({sp.peer, sp.off, sp.count});
      } else {
        enzo::mpi::irecv_large(recv_slab_.host_ptr() + sp.off, sp.count, mpi_real, sp.peer, mpi_tag,
                               MPI_COMM_WORLD, recv_reqs_);
      }
    }
  }
  if (total_send_elems_ > 0) {
    if (g_mass_send_pool.size() < total_send_elems_) {
      g_mass_send_pool.resize(total_send_elems_);
    }
    send_slab_ = enzo::mpi::SendRecvSlabPair<Real>::borrow(g_mass_send_pool.data(), nullptr,
                                                           total_send_elems_, /*on_dev=*/false);
    Real *send_base = send_slab_.host_ptr();
    const int nsend = static_cast<int>(flat_sends.size());
#ifdef _OPENMP
#pragma omp parallel for if (nsend >= 2 && total_send_elems_ >= 4096u) schedule(dynamic, 1)
#endif
    for (int idx = 0; idx < nsend; ++idx) {
      const RawSend &rs = flat_sends[static_cast<std::size_t>(idx)];
      Real *dst = send_base + rs.buf_off;
      if (rs.src_ptr == nullptr) {
        std::memset(dst, 0, rs.box.elems * sizeof(Real));
        continue;
      }
      const std::size_t row_bytes = static_cast<std::size_t>(rs.box.d0) * sizeof(Real);
      std::size_t out_off = 0;
      for (int k = 0; k < rs.box.d2; ++k) {
        const std::size_t sk =
            static_cast<std::size_t>(k + rs.box.so2) * static_cast<std::size_t>(rs.box.odim1);
        for (int j = 0; j < rs.box.d1; ++j) {
          const std::size_t sidx = (sk + static_cast<std::size_t>(j + rs.box.so1)) *
                                       static_cast<std::size_t>(rs.box.odim0) +
                                   static_cast<std::size_t>(rs.box.so0);
          std::memcpy(dst + out_off, rs.src_ptr + sidx, row_bytes);
          out_off += static_cast<std::size_t>(rs.box.d0);
        }
      }
    }
    send_reqs_.reserve(send_spans.size());
    for (const PeerSpan &sp : send_spans) {
      if (shm.can_fit_bytes(sp.count * sizeof(Real))) {
        shm.send_bytes(sp.peer, send_base + sp.off, sp.count * sizeof(Real));
      } else {
        enzo::mpi::isend_large(send_base + sp.off, sp.count, mpi_real, sp.peer, mpi_tag,
                               MPI_COMM_WORLD, send_reqs_);
      }
    }
  }
#endif  // USE_MPI
}

// Completes inbound receives first so OpenMP destination-grouped unpacking
// (deterministic ascending peer/overlap order) overlaps outbound send drainage.
void HostMassOverlapExchange::wait_and_apply() {
#ifdef USE_MPI
  if (!shm_recvs_.empty()) {
    auto &shm = enzo::mpi::NodeShmP2PChannel::get(enzo::mpi::ShmP2PChannelId::kMassOverlap);
    shm.wait_and_copy_recvs(shm_recvs_, recv_slab_.host_ptr());
    shm_recvs_.clear();
  }
  if (!recv_reqs_.empty()) {
    MPI_Waitall(static_cast<int>(recv_reqs_.size()), recv_reqs_.data(), MPI_STATUSES_IGNORE);
    recv_reqs_.clear();
  }
  if (!recv_dests_.empty() && recv_slab_.host_ptr() != nullptr) {
    const Real *recv_base = recv_slab_.host_ptr();
    const int ndests = static_cast<int>(recv_dests_.size());
    const HostMassOverlapOp op = op_;
#ifdef _OPENMP
#pragma omp parallel for if (ndests >= 2 && total_recv_elems_ >= 4096u) schedule(dynamic, 1)
#endif
    for (int di = 0; di < ndests; ++di) {
      const RecvDest &rd = recv_dests_[static_cast<std::size_t>(di)];
      if (rd.dst_ptr == nullptr) {
        continue;
      }
      for (std::size_t ii = rd.begin; ii < rd.end; ++ii) {
        const RecvItem &it = recv_items_[ii];
        const Real *src = recv_base + it.buf_off;
        const int d0 = it.d0;
        std::size_t in_off = 0;
        if (op == HostMassOverlapOp::kCopyGmf) {
          const std::size_t row_bytes = static_cast<std::size_t>(d0) * sizeof(Real);
          for (int k = 0; k < it.d2; ++k) {
            const std::size_t dk =
                static_cast<std::size_t>(k + it.s2) * static_cast<std::size_t>(rd.tdim1);
            for (int j = 0; j < it.d1; ++j) {
              const std::size_t didx =
                  (dk + static_cast<std::size_t>(j + it.s1)) * static_cast<std::size_t>(rd.tdim0) +
                  static_cast<std::size_t>(it.s0);
              std::memcpy(rd.dst_ptr + didx, src + in_off, row_bytes);
              in_off += static_cast<std::size_t>(d0);
            }
          }
        } else {
          // Additive PMF accumulation preserves ascending peer/overlap summation order.
          for (int k = 0; k < it.d2; ++k) {
            const std::size_t dk =
                static_cast<std::size_t>(k + it.s2) * static_cast<std::size_t>(rd.tdim1);
            for (int j = 0; j < it.d1; ++j) {
              Real *dst_row =
                  rd.dst_ptr +
                  (dk + static_cast<std::size_t>(j + it.s1)) * static_cast<std::size_t>(rd.tdim0) +
                  static_cast<std::size_t>(it.s0);
              const Real *src_row = src + in_off;
              for (int i = 0; i < d0; ++i) {
                dst_row[i] += src_row[i];
              }
              in_off += static_cast<std::size_t>(d0);
            }
          }
        }
      }
    }
  }
  if (!send_reqs_.empty()) {
    MPI_Waitall(static_cast<int>(send_reqs_.size()), send_reqs_.data(), MPI_STATUSES_IGNORE);
    send_reqs_.clear();
  }
  recv_slab_.reset();
  send_slab_.reset();
#endif  // USE_MPI
}

}  // namespace enzo::grav
