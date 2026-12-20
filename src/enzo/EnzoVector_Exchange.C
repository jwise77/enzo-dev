/*****************************************************************************
 *                                                                           *
 * Copyright 2005 Daniel R. Reynolds                                         *
 * Copyright 2005 Laboratory for Computational Astrophysics                  *
 * Copyright 2005 Regents of the University of California                    *
 *                                                                           *
 * This software is released under the terms of the "Enzo Public License"    *
 * in the accompanying LICENSE file.                                         *
 *                                                                           *
 *****************************************************************************/
/***********************************************************************
/
/  UNIFIED EnzoVector GHOST-CELL EXCHANGE (MPI-3 NEIGHBORHOOD COLLECTIVE)
/
/  Consolidates EnzoVector_Exchange.C, EnzoVector_ExchangeStart.C, and
/  EnzoVector_ExchangeEnd.C into a single implementation backed by
/  enzo::mpi::NeighborhoodGraphPlan (MPI_Dist_graph_create_adjacent +
/  MPI_Ineighbor_alltoallv). Handles self-periodic faces locally,
/  deduplicates remote neighbor ranks (safe for 2-rank periodic and
/  multi-axis shared neighbors), and fixes the non-MPI x1L Ng0r typo.
/
************************************************************************/

#ifdef USE_MPI
#include <mpi.h>
#endif

#include <algorithm>
#include <cstddef>
#include <map>
#include <vector>

#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "EnzoVector.h"
#include "mpi/EnzoMpiNeighborhood.h"

struct FaceSlice {
  int dim = 0;   // 0, 1, 2
  int side = 0;  // 0 = left face, 1 = right face
  int beg[3] = {0, 0, 0};
  int end[3] = {0, 0, 0};
  std::size_t elems_per_species = 0;
};

namespace {

inline FaceSlice make_face_slice(bool is_send, int dim, int side, const int len[3],
                                 const int ngl[3], const int ngr[3]) {
  FaceSlice s{};
  s.dim = dim;
  s.side = side;
  for (int d = 0; d < 3; ++d) {
    s.beg[d] = 0;
    s.end[d] = len[d];
  }
  if (is_send) {
    if (side == 1) {
      // Right active boundary sent to right neighbor's left ghost (width ngl[dim]).
      s.beg[dim] = len[dim] - ngr[dim] - ngl[dim];
      s.end[dim] = len[dim] - ngr[dim];
    } else {
      // Left active boundary sent to left neighbor's right ghost (width ngr[dim]).
      s.beg[dim] = ngl[dim];
      s.end[dim] = ngl[dim] + ngr[dim];
    }
  } else {
    if (side == 0) {
      s.beg[dim] = 0;
      s.end[dim] = ngl[dim];
    } else {
      s.beg[dim] = len[dim] - ngr[dim];
      s.end[dim] = len[dim];
    }
  }
  s.elems_per_species = static_cast<std::size_t>(enzo::max(0, s.end[0] - s.beg[0])) *
                        static_cast<std::size_t>(enzo::max(0, s.end[1] - s.beg[1])) *
                        static_cast<std::size_t>(enzo::max(0, s.end[2] - s.beg[2]));
  return s;
}

inline void copy_self_periodic_face(Real *const *data, int s_beg, int s_end, int dim, int recv_side,
                                    const int len[3], const int ngl[3], const int ngr[3]) {
  const FaceSlice src = make_face_slice(/*is_send=*/true, dim, 1 - recv_side, len, ngl, ngr);
  const FaceSlice dst = make_face_slice(/*is_send=*/false, dim, recv_side, len, ngl, ngr);
  const int nx = dst.end[0] - dst.beg[0];
  const int ny = dst.end[1] - dst.beg[1];
  const int nz = dst.end[2] - dst.beg[2];
  for (int l = s_beg; l < s_end; ++l) {
    Real *f = data[l];
    for (int k = 0; k < nz; ++k) {
      for (int j = 0; j < ny; ++j) {
        const std::size_t d_row =
            (static_cast<std::size_t>(k + dst.beg[2]) * len[1] + (j + dst.beg[1])) * len[0] +
            dst.beg[0];
        const std::size_t s_row =
            (static_cast<std::size_t>(k + src.beg[2]) * len[1] + (j + src.beg[1])) * len[0] +
            src.beg[0];
        for (int i = 0; i < nx; ++i) {
          f[d_row + i] = f[s_row + i];
        }
      }
    }
  }
}

}  // namespace

struct PlannedFace {
  FaceSlice slice;
  std::size_t offset_elems = 0;
};

struct PeerLayout {
  std::vector<int> peers;
  std::vector<PlannedFace> faces;
  std::vector<std::size_t> counts_per_sp;
  std::vector<std::size_t> displs_per_sp;
  std::size_t total_per_sp = 0;

  void build(const std::map<int, std::vector<FaceSlice>> &face_map) {
    peers.clear();
    faces.clear();
    counts_per_sp.clear();
    displs_per_sp.clear();
    total_per_sp = 0;
    for (const auto &kv : face_map) {
      peers.push_back(kv.first);
      const std::size_t peer_off = total_per_sp;
      for (const FaceSlice &sl : kv.second) {
        faces.push_back({sl, total_per_sp});
        total_per_sp += sl.elems_per_species;
      }
      counts_per_sp.push_back(total_per_sp - peer_off);
      displs_per_sp.push_back(peer_off);
    }
  }
};

struct ExchangeChannel {
  std::vector<Real> send_buf;
  std::vector<Real> recv_buf;
  int active_comp = -1;
  bool in_flight = false;
#ifdef USE_MPI
  std::vector<MPI_Request> reqs;
#endif
};

struct EnzoVectorExchangeState {
  int myrank = 0;
  bool initialized = false;
  int len[3] = {0, 0, 0};
  int ngl[3] = {0, 0, 0};
  int ngr[3] = {0, 0, 0};
  int nspecies = 0;

  PeerLayout send_plan;
  PeerLayout recv_plan;
  ExchangeChannel chan_all;
  ExchangeChannel chan_comp;

#ifdef USE_MPI
  enzo::mpi::NeighborhoodGraphPlan graph;
#endif

  void ensure_initialized(const int nbors[3][2], int Nx0, int Nx1, int Nx2, int Ng0l, int Ng0r,
                          int Ng1l, int Ng1r, int Ng2l, int Ng2r, int Nspecies) {
    if (initialized) {
      return;
    }
    len[0] = Nx0 + Ng0l + Ng0r;
    len[1] = Nx1 + Ng1l + Ng1r;
    len[2] = Nx2 + Ng2l + Ng2r;
    ngl[0] = Ng0l;
    ngl[1] = Ng1l;
    ngl[2] = Ng2l;
    ngr[0] = Ng0r;
    ngr[1] = Ng1r;
    ngr[2] = Ng2r;
    nspecies = Nspecies;

#ifdef USE_MPI
    MPI_Comm_rank(MPI_COMM_WORLD, &myrank);
    const int proc_null = MPI_PROC_NULL;
#else
    myrank = 0;
    const int proc_null = -3;
#endif

    // Build canonical per-peer face lists so sends (dim=0..2, side=1,0) match
    // receives (dim=0..2, side=0,1) 1-to-1, even for 2-rank periodic and
    // multi-axis shared neighbors. Self-periodic faces are handled locally.
    std::map<int, std::vector<FaceSlice>> send_map;
    std::map<int, std::vector<FaceSlice>> recv_map;

    for (int dim = 0; dim < 3; ++dim) {
      for (int s : {1, 0}) {
        const int p = nbors[dim][s];
        if (p != proc_null && p != myrank) {
          send_map[p].push_back(make_face_slice(/*is_send=*/true, dim, s, len, ngl, ngr));
        }
      }
      for (int s : {0, 1}) {
        const int p = nbors[dim][s];
        if (p != proc_null && p != myrank) {
          recv_map[p].push_back(make_face_slice(/*is_send=*/false, dim, s, len, ngl, ngr));
        }
      }
    }

    send_plan.build(send_map);
    recv_plan.build(recv_map);

#ifdef USE_MPI
    if (!recv_plan.peers.empty() || !send_plan.peers.empty()) {
      graph.build(recv_plan.peers, send_plan.peers, MPI_COMM_WORLD);
    }
#endif
    initialized = true;
  }

  template <bool IsPack>
  void transfer_faces(Real *const *data, int s_beg, int s_end, std::vector<Real> &buf,
                      const PeerLayout &layout) const {
    const std::size_t ns = static_cast<std::size_t>(s_end - s_beg);
    if constexpr (IsPack) {
      buf.resize(layout.total_per_sp * ns);
    }
    for (std::size_t pi = 0; pi < layout.peers.size(); ++pi) {
      const std::size_t peer_base = layout.displs_per_sp[pi] * ns;
      const std::size_t peer_end =
          (pi + 1 < layout.peers.size()) ? layout.displs_per_sp[pi + 1] : layout.total_per_sp;
      std::size_t local_off = 0;
      for (int l = s_beg; l < s_end; ++l) {
        Real *f = data[l];
        for (const PlannedFace &pf : layout.faces) {
          if (pf.offset_elems < layout.displs_per_sp[pi] || pf.offset_elems >= peer_end) {
            continue;
          }
          const FaceSlice &sl = pf.slice;
          for (int k = sl.beg[2]; k < sl.end[2]; ++k) {
            for (int j = sl.beg[1]; j < sl.end[1]; ++j) {
              const std::size_t row = (static_cast<std::size_t>(k) * len[1] + j) * len[0];
              for (int i = sl.beg[0]; i < sl.end[0]; ++i) {
                if constexpr (IsPack) {
                  buf[peer_base + local_off++] = f[row + i];
                } else {
                  f[row + i] = buf[peer_base + local_off++];
                }
              }
            }
          }
        }
      }
    }
  }

  void start_range(ExchangeChannel &chan, [[maybe_unused]] Real *const *data,
                   [[maybe_unused]] int s_beg, [[maybe_unused]] int s_end,
                   [[maybe_unused]] int tag) {
#ifdef USE_MPI
    chan.reqs.clear();
    if (!recv_plan.peers.empty() || !send_plan.peers.empty()) {
      const std::size_t ns = static_cast<std::size_t>(s_end - s_beg);
      transfer_faces<true>(data, s_beg, s_end, chan.send_buf, send_plan);
      chan.recv_buf.resize(recv_plan.total_per_sp * ns);
      if (ns == 1) {
        graph.exchange_async(chan.send_buf.data(), send_plan.counts_per_sp, send_plan.displs_per_sp,
                             chan.recv_buf.data(), recv_plan.counts_per_sp, recv_plan.displs_per_sp,
                             enzo::mpi_type<Real>(), tag, chan.reqs);
      } else {
        std::vector<std::size_t> sc(send_plan.peers.size()), sd(send_plan.peers.size());
        std::vector<std::size_t> rc(recv_plan.peers.size()), rd(recv_plan.peers.size());
        for (std::size_t i = 0; i < send_plan.peers.size(); ++i) {
          sc[i] = send_plan.counts_per_sp[i] * ns;
          sd[i] = send_plan.displs_per_sp[i] * ns;
        }
        for (std::size_t i = 0; i < recv_plan.peers.size(); ++i) {
          rc[i] = recv_plan.counts_per_sp[i] * ns;
          rd[i] = recv_plan.displs_per_sp[i] * ns;
        }
        graph.exchange_async(chan.send_buf.data(), sc, sd, chan.recv_buf.data(), rc, rd,
                             enzo::mpi_type<Real>(), tag, chan.reqs);
      }
    }
#endif
    chan.in_flight = true;
  }

  void end_range(ExchangeChannel &chan, Real *const *data, int s_beg, int s_end,
                 const int nbors[3][2]) {
#ifdef USE_MPI
    if (!chan.reqs.empty()) {
      MPI_Waitall(static_cast<int>(chan.reqs.size()), chan.reqs.data(), MPI_STATUSES_IGNORE);
      chan.reqs.clear();
    }
#endif
    transfer_faces<false>(data, s_beg, s_end, chan.recv_buf, recv_plan);
    for (int dim = 0; dim < 3; ++dim) {
      for (int side = 0; side < 2; ++side) {
        if (nbors[dim][side] == myrank) {
          copy_self_periodic_face(data, s_beg, s_end, dim, side, len, ngl, ngr);
        }
      }
    }
    chan.in_flight = false;
    chan.active_comp = -1;
  }
};

void EnzoVector::destroy_exchange_state() noexcept {
  delete exchange_state_;
  exchange_state_ = nullptr;
}

int EnzoVector::exchange_start() {
  if (exchange_state_ == nullptr) {
    exchange_state_ = new EnzoVectorExchangeState();
  }
  exchange_state_->ensure_initialized(Nbors, Nx0, Nx1, Nx2, Ng0l, Ng0r, Ng1l, Ng1r, Ng2l, Ng2r,
                                      Nspecies);
  exchange_state_->start_range(exchange_state_->chan_all, data, 0, Nspecies,
                               enzo::mpi::Tag::kEnzoVectorAll);
  return SUCCESS;
}

int EnzoVector::exchange_end() {
  if (exchange_state_ == nullptr || !exchange_state_->chan_all.in_flight) {
    return SUCCESS;
  }
  exchange_state_->end_range(exchange_state_->chan_all, data, 0, Nspecies, Nbors);
  return SUCCESS;
}

int EnzoVector::exchange() {
  if (exchange_start() != SUCCESS) {
    return FAIL;
  }
  return exchange_end();
}

int EnzoVector::exchange_start_component(int ivar) {
  if (ivar < 0 || ivar >= Nspecies) {
    enzo::print(stderr, "EnzoVector::exchange_start_component error: illegal var = {}\n", ivar);
    return FAIL;
  }
  if (exchange_state_ == nullptr) {
    exchange_state_ = new EnzoVectorExchangeState();
  }
  exchange_state_->ensure_initialized(Nbors, Nx0, Nx1, Nx2, Ng0l, Ng0r, Ng1l, Ng1r, Ng2l, Ng2r,
                                      Nspecies);
  exchange_state_->chan_comp.active_comp = ivar;
  exchange_state_->start_range(exchange_state_->chan_comp, data, ivar, ivar + 1,
                               enzo::mpi::Tag::kEnzoVectorComponent);
  return SUCCESS;
}

int EnzoVector::exchange_end_component(int ivar) {
  if (exchange_state_ == nullptr || !exchange_state_->chan_comp.in_flight) {
    return SUCCESS;
  }
  const int c = (ivar >= 0 && ivar < Nspecies) ? ivar : exchange_state_->chan_comp.active_comp;
  exchange_state_->end_range(exchange_state_->chan_comp, data, c, c + 1, Nbors);
  return SUCCESS;
}

int EnzoVector::exchange_component(int ivar) {
  if (exchange_start_component(ivar) != SUCCESS) {
    return FAIL;
  }
  return exchange_end_component(ivar);
}
