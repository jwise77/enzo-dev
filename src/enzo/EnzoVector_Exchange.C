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

// Constructs a 3D index box in padded local array coordinates (len = Nx + ngl
// + ngr) for either an active boundary send slab (is_send == true) or a ghost
// receive slab (is_send == false) along axis dim (0..2) and face side (0/1).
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

  // Flattens a per-rank map of FaceSlice slabs into contiguous per-species
  // buffer offsets (displs_per_sp), counts (counts_per_sp), and peer ranks.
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
  std::vector<Real> self_buf;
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
  PeerLayout self_send_plan;
  PeerLayout self_recv_plan;
  ExchangeChannel chan_all;
  ExchangeChannel chan_comp;

#ifdef USE_MPI
  enzo::mpi::NeighborhoodGraphPlan graph;
#endif

  // Caches padded grid dimensions, ghost widths, neighbor topology, and MPI
  // neighborhood communication plans on first exchange. Separates self-periodic
  // faces (p == myrank) from remote peers (p != proc_null) and builds the
  // MPI_Dist_graph_create_adjacent communicator over MPI_COMM_WORLD.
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
    // multi-axis shared neighbors. Self-periodic faces use the same simultaneous
    // pack-before-unpack PeerLayout so 1-rank and multi-rank exchanges agree.
    std::map<int, std::vector<FaceSlice>> send_map;
    std::map<int, std::vector<FaceSlice>> recv_map;
    std::map<int, std::vector<FaceSlice>> self_send_map;
    std::map<int, std::vector<FaceSlice>> self_recv_map;

    for (int dim = 0; dim < 3; ++dim) {
      for (int s : {1, 0}) {
        const int p = nbors[dim][s];
        if (p == proc_null) {
          continue;
        }
        FaceSlice sl = make_face_slice(/*is_send=*/true, dim, s, len, ngl, ngr);
        if (p == myrank) {
          self_send_map[0].push_back(sl);
        } else {
          send_map[p].push_back(sl);
        }
      }
      // Mirror send face order (side 1, 0) with receive order (side 0, 1) so
      // peer buffer segments align identically across ranks.
      for (int s : {0, 1}) {
        const int p = nbors[dim][s];
        if (p == proc_null) {
          continue;
        }
        FaceSlice sl = make_face_slice(/*is_send=*/false, dim, s, len, ngl, ngr);
        if (p == myrank) {
          self_recv_map[0].push_back(sl);
        } else {
          recv_map[p].push_back(sl);
        }
      }
    }

    // Flatten per-rank face maps into contiguous layouts and build the MPI graph.
    send_plan.build(send_map);
    recv_plan.build(recv_map);
    self_send_plan.build(self_send_map);
    self_recv_plan.build(self_recv_map);

#ifdef USE_MPI
    graph.build(recv_plan.peers, send_plan.peers, MPI_COMM_WORLD);
#endif
    initialized = true;
  }

  // Packs active boundary slabs into buf (IsPack == true) or unpacks received
  // ghost slabs from buf (IsPack == false) for species [s_beg, s_end) along
  // layout in row-major (k, j, i) order so multi-species peer buffers stay
  // contiguous.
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

  // Packs boundary slabs and posts nonblocking MPI_Ineighbor_alltoallv transfers
  // on chan for species [s_beg, s_end), scaling peer counts/displs by ns when
  // ns > 1. Packs self_send_plan into chan.self_buf before returning so
  // self-periodic faces observe pre-exchange boundary values.
  void start_range(ExchangeChannel &chan, Real *const *data, int s_beg, int s_end,
                   [[maybe_unused]] int tag) {
#ifdef USE_MPI
    chan.reqs.clear();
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
#endif
    transfer_faces<true>(data, s_beg, s_end, chan.self_buf, self_send_plan);
    chan.in_flight = true;
  }

  // Completes in-flight MPI neighborhood requests on chan, unpacks remote and
  // self-periodic ghost slabs into data[s_beg..s_end), and marks chan idle.
  void end_range(ExchangeChannel &chan, Real *const *data, int s_beg, int s_end) {
#ifdef USE_MPI
    if (!chan.reqs.empty()) {
      MPI_Waitall(static_cast<int>(chan.reqs.size()), chan.reqs.data(), MPI_STATUSES_IGNORE);
      chan.reqs.clear();
    }
#endif
    transfer_faces<false>(data, s_beg, s_end, chan.recv_buf, recv_plan);
    transfer_faces<false>(data, s_beg, s_end, chan.self_buf, self_recv_plan);
    chan.in_flight = false;
    chan.active_comp = -1;
  }
};

void EnzoVector::destroy_exchange_state() noexcept {
  delete exchange_state_;
  exchange_state_ = nullptr;
}

// Lazily initializes exchange_state_ and posts an asynchronous all-species
// ghost exchange on chan_all. Collective over MPI_COMM_WORLD; pair with
// exchange_end().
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
  exchange_state_->end_range(exchange_state_->chan_all, data, 0, Nspecies);
  return SUCCESS;
}

int EnzoVector::exchange() {
  if (exchange_start() != SUCCESS) {
    return FAIL;
  }
  return exchange_end();
}

// Validates ivar in [0, Nspecies) and posts an asynchronous single-species
// ghost exchange on chan_comp using a distinct MPI tag so it may overlap
// chan_all. Collective over MPI_COMM_WORLD; pair with exchange_end_component().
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

// Completes an in-flight single-species ghost exchange on chan_comp for ivar
// (falling back to active_comp if ivar is out of range) and unpacks ghosts.
int EnzoVector::exchange_end_component(int ivar) {
  if (exchange_state_ == nullptr || !exchange_state_->chan_comp.in_flight) {
    return SUCCESS;
  }
  const int c = (ivar >= 0 && ivar < Nspecies) ? ivar : exchange_state_->chan_comp.active_comp;
  exchange_state_->end_range(exchange_state_->chan_comp, data, c, c + 1);
  return SUCCESS;
}

int EnzoVector::exchange_component(int ivar) {
  if (exchange_start_component(ivar) != SUCCESS) {
    return FAIL;
  }
  return exchange_end_component(ivar);
}
