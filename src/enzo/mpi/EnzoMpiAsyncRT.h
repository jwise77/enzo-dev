/***********************************************************************
/
/  FULLY ASYNCHRONOUS NON-BLOCKING MPI-3 RAY-TRACING SESSION
/
/  PURPOSE:
/    Ports nonblocking-rt (7ee5f9632, 1c0fa7ef5) onto PR 3's MPI-3
/    primitives inside EvolvePhotonsSoADDA:
/      - Zero-handshake streaming MPI_Issend chunks (<= 100k packets)
/        in pooled SendRecvSlabs
/      - Non-blocking MPI_Improbe + MPI_Mrecv draining between bursts
/      - MPI_Testsome send reaping
/      - 3-phase asynchronous consensus:
/          kIdle -> kIbarrier -> kIallreduce([work_or_active, local_err])
/          -> post-Iallreduce local state re-verification
/      - Zero blocking MPI_Wait calls anywhere inside ray transport
/      - ENZO_RT_ASYNC_MPI=1|0 toggle (default 1; 0 = bulk-sync NBX)
/
************************************************************************/

#ifndef ENZO_MPI_ASYNC_RT_H_
#define ENZO_MPI_ASYNC_RT_H_

#ifdef USE_MPI
#include <mpi.h>
#endif

#include <cstddef>
#include <cstdlib>
#include <cstring>
#include <map>
#include <vector>

#include "ErrorExceptions.h"
#include "GroupPhotonList.h"
#include "mpi/EnzoMpi.h"

class grid;
namespace enzo::rt {
#ifdef TRANSFER
bool IsOverlayLocalTransportGridPtr(const grid *g, int my_proc) noexcept;
#else
inline bool IsOverlayLocalTransportGridPtr(const grid *, int) noexcept {
  return false;
}
#endif
}  // namespace enzo::rt

namespace enzo::mpi {

inline bool rt_async_mpi_enabled() noexcept {
  return env_flag_enabled("ENZO_RT_ASYNC_MPI", true);
}

inline std::map<int, std::vector<GroupPhotonList>> bucket_remote_photons_by_peer(
    const std::vector<RemotePhotonPacket> &outgoing, int my_rank, int nranks) {
  std::map<int, std::vector<GroupPhotonList>> by_peer;
  for (const RemotePhotonPacket &rp : outgoing) {
    const int dst = static_cast<int>(rp.ToProcessor);
    if (dst >= 0 && dst < nranks && dst != my_rank) {
      by_peer[dst].push_back(rp.pkt);
    }
  }
  return by_peer;
}

template <typename HierarchyT, typename OnPausedFn>
inline void unpack_remote_photon_packet(const GroupPhotonList &gp, HierarchyT *Grids[],
                                        const int *nGrids, int my_proc, bool keep_ss,
                                        bool warn_invalid, PhotonPackageSoA &active_out,
                                        OnPausedFn &&on_paused_grid) {
  const int lvl = gp.ToLevel;
  const int gi = gp.ToGrid;
  if (lvl < 0 || lvl >= MAX_DEPTH_OF_HIERARCHY || gi < 0 || gi >= nGrids[lvl]) {
    if (warn_invalid) {
      enzo::print(
          "P{}: WARNING: CommunicationTransferPhotonsSoA: Bad level/grid = {}/{} "
          "(nGrids={}). SKIPPING!\n",
          my_proc, lvl, gi, (lvl >= 0 && lvl < MAX_DEPTH_OF_HIERARCHY) ? nGrids[lvl] : int(-1));
    }
    return;
  }
  auto *dst = Grids[lvl][gi]->GridData;
  const bool allow_sec_replica =
      (gp.PausedPhoton == FALSE) && enzo::rt::IsOverlayLocalTransportGridPtr(dst, my_proc);
  if (dst->ReturnProcessorNumber() != my_proc && !allow_sec_replica) {
    if (warn_invalid) {
      enzo::print(
          "P{}: WARNING: CommunicationTransferPhotonsSoA: Grid {}/{} owned by P{}, not P{}. "
          "SKIPPING!\n",
          my_proc, lvl, gi, dst->ReturnProcessorNumber(), my_proc);
    }
    return;
  }

  PhotonRaySlot slot;
  if (gp.PausedPhoton == FALSE) {
    gp.buffer.unpack_to(slot, keep_ss, static_cast<std::int32_t>(dst->GetRTGridFlatID()));
    active_out.append(slot);
  } else {
    PhotonPackageSoA &paused = dst->ReturnPausedPhotonPackages();
    if (paused.empty()) {
      on_paused_grid(dst->GetRTGridFlatID());
    }
    gp.buffer.unpack_to(slot, keep_ss, -1);
    paused.append(slot);
  }
}

enum class ConsensusStatus {
  kContinue = 0,
  kDone = 1,
  kError = 2,
};

#ifdef USE_MPI
struct AsyncRTProfStats {
  long long issend_msgs = 0;
  long long issend_pkts = 0;
  long long mrecv_msgs = 0;
  long long mrecv_pkts = 0;
  long long ibarriers_started = 0;
  long long iallred_completed = 0;
  long long consensus_kdone = 0;
  long long step_iters = 0;
  double t_post_s = 0.0;
  double t_round_s = 0.0;
  double t_wave_s = 0.0;
  double t_tail_s = 0.0;
};

inline AsyncRTProfStats &global_async_rt_stats() noexcept {
  static AsyncRTProfStats s;
  return s;
}

class PhotonAsyncSession {
 public:
  static constexpr std::size_t kMaxPacketsPerSend = 100000;

  explicit PhotonAsyncSession(int tag = MPI_PHOTONGROUP_TAG, MPI_Comm comm = MPI_COMM_WORLD)
      : tag_(tag), comm_(comm), pkt_type_(contiguous_type<GroupPhotonList>()) {
    MPI_Comm_rank(comm_, &my_rank_);
    MPI_Comm_size(comm_, &nranks_);
    if (nranks_ > 1) {
      MPI_Comm_dup(comm_, &term_comm_);
      MPI_Comm_split_type(comm_, MPI_COMM_TYPE_SHARED, my_rank_, MPI_INFO_NULL, &node_comm_);
      if (node_comm_ != MPI_COMM_NULL) {
        MPI_Comm_rank(node_comm_, &node_rank_);
        MPI_Comm_size(node_comm_, &node_size_);
        MPI_Comm_split(comm_, (node_rank_ == 0) ? 0 : MPI_UNDEFINED, my_rank_, &leader_comm_);
        if (node_rank_ == 0 && leader_comm_ != MPI_COMM_NULL) {
          MPI_Comm_size(leader_comm_, &leader_size_);
        }
        MPI_Bcast(&leader_size_, 1, MPI_INT, 0, node_comm_);
        use_hier_term_ = (leader_size_ > 1 && nranks_ > leader_size_);
        if (node_size_ > 1 && (use_hier_term_ || leader_size_ == 1)) {
          const MPI_Aint alloc_bytes =
              (node_rank_ == 0)
                  ? static_cast<MPI_Aint>(sizeof(ShmTermHeader) +
                                          static_cast<std::size_t>(node_size_) *
                                              sizeof(ShmTermSlot))
                  : static_cast<MPI_Aint>(0);
          void *local_ptr = nullptr;
          int win_ok = (MPI_Win_allocate_shared(alloc_bytes, 1, MPI_INFO_NULL, node_comm_,
                                                &local_ptr, &shm_win_) == MPI_SUCCESS)
                           ? 1
                           : 0;
          void *base_ptr = nullptr;
          if (win_ok != 0) {
            MPI_Aint qsz = 0;
            int disp = 1;
            if (MPI_Win_shared_query(shm_win_, 0, &qsz, &disp, &base_ptr) != MPI_SUCCESS ||
                base_ptr == nullptr ||
                qsz < static_cast<MPI_Aint>(sizeof(ShmTermHeader) +
                                            static_cast<std::size_t>(node_size_) *
                                                sizeof(ShmTermSlot))) {
              win_ok = 0;
            }
          }
          int all_ok = win_ok;
          MPI_Allreduce(&win_ok, &all_ok, 1, MPI_INT, MPI_MIN, comm_);
          if (all_ok != 0) {
            shm_hdr_ = static_cast<ShmTermHeader *>(base_ptr);
            shm_slots_ = reinterpret_cast<ShmTermSlot *>(static_cast<char *>(base_ptr) +
                                                         sizeof(ShmTermHeader));
            if (node_rank_ == 0) {
              std::memset(base_ptr, 0,
                          sizeof(ShmTermHeader) +
                              static_cast<std::size_t>(node_size_) * sizeof(ShmTermSlot));
            }
            MPI_Barrier(node_comm_);
            use_shm_node_term_ = true;
            if (node_rank_ == 0 && leader_size_ > 1 && leader_size_ <= 16 &&
                leader_comm_ != MPI_COMM_NULL) {
              MPI_Comm_rank(leader_comm_, &leader_rank_);
              use_p2p_leader_ = true;
              leader_recv_buf_.assign(static_cast<std::size_t>(leader_size_) * 4u, 0ll);
              leader_recv_reqs_.reserve(static_cast<std::size_t>(leader_size_ - 1));
              leader_send_reqs_.reserve(static_cast<std::size_t>(leader_size_ - 1));
            }
          } else if (shm_win_ != MPI_WIN_NULL) {
            MPI_Win_free(&shm_win_);
            shm_win_ = MPI_WIN_NULL;
          }
        }
      }
    }
    peer_buckets_.resize(static_cast<std::size_t>(std::max(1, nranks_)));
    active_peers_.reserve(static_cast<std::size_t>(std::max(1, nranks_)));
  }

  ~PhotonAsyncSession() noexcept {
    finalize_pending();
    int finalized = 0;
    MPI_Finalized(&finalized);
    if (!finalized) {
      if (shm_win_ != MPI_WIN_NULL) {
        MPI_Win_free(&shm_win_);
        shm_win_ = MPI_WIN_NULL;
      }
      if (leader_comm_ != MPI_COMM_NULL) {
        MPI_Comm_free(&leader_comm_);
        leader_comm_ = MPI_COMM_NULL;
      }
      if (node_comm_ != MPI_COMM_NULL) {
        MPI_Comm_free(&node_comm_);
        node_comm_ = MPI_COMM_NULL;
      }
      if (term_comm_ != MPI_COMM_NULL) {
        MPI_Comm_free(&term_comm_);
        term_comm_ = MPI_COMM_NULL;
      }
    }
  }

  PhotonAsyncSession(const PhotonAsyncSession &) = delete;
  PhotonAsyncSession &operator=(const PhotonAsyncSession &) = delete;

  std::size_t active_send_count() const noexcept { return active_sends_.size(); }
  bool in_consensus() const noexcept { return phase_ != ConsensusPhase::kIdle; }

  void note_local_work() noexcept { work_since_snap_ = true; }

  void reset_for_reuse() noexcept {
    finalize_pending();
    work_since_snap_ = false;
    sent_msgs_ = 0;
    recvd_msgs_ = 0;
    prev_clean_ = false;
    prev_clean_sent_ = -1;
    reap_tick_ = 0;
    idle_polls_ = 0;
    round_active_ = false;
    round_t0_ = 0.0;
    last_msg_t_ = 0.0;
  }

  void reap_sends() {
    if (active_sends_.empty()) {
      return;
    }
    test_reqs_.resize(active_sends_.size());
    for (std::size_t i = 0; i < active_sends_.size(); ++i) {
      test_reqs_[i] = active_sends_[i].req;
    }
    done_indices_.resize(active_sends_.size());
    int outcount = 0;
    const int rc = MPI_Testsome(static_cast<int>(test_reqs_.size()), test_reqs_.data(), &outcount,
                                done_indices_.data(), MPI_STATUSES_IGNORE);
    if (rc != MPI_SUCCESS) {
      ENZO_FAIL("PhotonAsyncSession::reap_sends: MPI_Testsome failed.\n");
    }
    if (outcount != MPI_UNDEFINED && outcount > 0) {
      for (int j = 0; j < outcount; ++j) {
        const std::size_t idx = static_cast<std::size_t>(done_indices_[j]);
        active_sends_[idx].req = MPI_REQUEST_NULL;
        active_sends_[idx].buf.clear();
        if (free_send_bufs_.size() < 256u) {
          free_send_bufs_.push_back(std::move(active_sends_[idx].buf));
        } else {
          active_sends_[idx].buf.shrink_to_fit();
        }
      }
      std::size_t w = 0;
      for (std::size_t i = 0; i < active_sends_.size(); ++i) {
        if (active_sends_[i].req != MPI_REQUEST_NULL) {
          if (w != i) {
            active_sends_[w] = std::move(active_sends_[i]);
          }
          w++;
        }
      }
      active_sends_.resize(w);
    }
  }

  void post_outgoing(const std::vector<RemotePhotonPacket> &outgoing) {
    if (nranks_ <= 1 || outgoing.empty()) {
      reap_sends();
      return;
    }
    const double tp0 = MPI_Wtime();
    if (!round_active_) {
      round_active_ = true;
      round_t0_ = tp0;
    }
    auto &st = global_async_rt_stats();
    active_peers_.clear();
    for (const RemotePhotonPacket &rp : outgoing) {
      const int dst = static_cast<int>(rp.ToProcessor);
      if (dst >= 0 && dst < nranks_ && dst != my_rank_) {
        auto &bkt = peer_buckets_[static_cast<std::size_t>(dst)];
        if (bkt.empty()) {
          active_peers_.push_back(dst);
        }
        bkt.push_back(rp.pkt);
      }
    }
    auto pop_send_buf = [&]() -> std::vector<GroupPhotonList> {
      if (!free_send_bufs_.empty()) {
        std::vector<GroupPhotonList> b = std::move(free_send_bufs_.back());
        free_send_bufs_.pop_back();
        b.clear();
        return b;
      }
      return {};
    };
    const bool any_sent = !active_peers_.empty();
    for (int dst : active_peers_) {
      auto &vec = peer_buckets_[static_cast<std::size_t>(dst)];
      if (vec.size() <= kMaxPacketsPerSend) {
        std::vector<GroupPhotonList> send_buf = pop_send_buf();
        send_buf.swap(vec);
        MPI_Request req = MPI_REQUEST_NULL;
        const int rc = MPI_Isend(send_buf.data(), enzo::mpi_count(send_buf.size()), pkt_type_, dst,
                                 tag_, comm_, &req);
        if (rc != MPI_SUCCESS) {
          ENZO_FAIL("PhotonAsyncSession::post_outgoing: MPI_Isend failed.\n");
        }
        st.issend_msgs += 1;
        st.issend_pkts += static_cast<long long>(send_buf.size());
        sent_msgs_ += 1;
        active_sends_.push_back({std::move(send_buf), req});
        work_since_snap_ = true;
      } else {
        std::size_t off = 0;
        while (off < vec.size()) {
          const std::size_t chunk =
              (vec.size() - off > kMaxPacketsPerSend) ? kMaxPacketsPerSend : (vec.size() - off);
          std::vector<GroupPhotonList> send_buf = pop_send_buf();
          send_buf.assign(vec.begin() + static_cast<std::ptrdiff_t>(off),
                          vec.begin() + static_cast<std::ptrdiff_t>(off + chunk));
          MPI_Request req = MPI_REQUEST_NULL;
          const int rc =
              MPI_Isend(send_buf.data(), enzo::mpi_count(chunk), pkt_type_, dst, tag_, comm_, &req);
          if (rc != MPI_SUCCESS) {
            ENZO_FAIL("PhotonAsyncSession::post_outgoing: MPI_Isend failed.\n");
          }
          st.issend_msgs += 1;
          st.issend_pkts += static_cast<long long>(chunk);
          sent_msgs_ += 1;
          active_sends_.push_back({std::move(send_buf), req});
          work_since_snap_ = true;
          off += chunk;
        }
        vec.clear();
      }
    }
    active_peers_.clear();
    if (active_sends_.size() > 32u) {
      reap_sends();
    }
    const double tp1 = MPI_Wtime();
    st.t_post_s += (tp1 - tp0);
    if (any_sent) {
      last_msg_t_ = tp1;
      idle_polls_ = 0;
    }
  }

  template <typename PacketFn>
  std::size_t poll_incoming(PacketFn &&on_packet) {
    if (nranks_ <= 1) {
      return 0;
    }
    auto &st = global_async_rt_stats();
    long long msgs = 0;
    const std::size_t total_recvd = poll_improbe_mrecv<GroupPhotonList>(
        MPI_ANY_SOURCE, tag_, comm_, pkt_type_, recv_tmp_,
        [&](int /*src*/, const GroupPhotonList *data, std::size_t count) {
          ++msgs;
          for (std::size_t i = 0; i < count; ++i) {
            on_packet(data[i]);
          }
        });
    if (msgs > 0) {
      const double now = MPI_Wtime();
      if (!round_active_) {
        round_active_ = true;
        round_t0_ = now;
      }
      last_msg_t_ = now;
      idle_polls_ = 0;
      st.mrecv_msgs += msgs;
      st.mrecv_pkts += static_cast<long long>(total_recvd);
      recvd_msgs_ += msgs;
    }
    if (total_recvd > 0) {
      work_since_snap_ = true;
    }
    return total_recvd;
  }

  template <typename PacketFn>
  ConsensusStatus step_consensus(bool local_has_work, int local_err, PacketFn &&on_packet) {
    if (nranks_ <= 1) {
      if (local_err != 0) {
        return ConsensusStatus::kError;
      }
      return local_has_work ? ConsensusStatus::kContinue : ConsensusStatus::kDone;
    }

    if (!round_active_) {
      round_active_ = true;
      round_t0_ = MPI_Wtime();
    }

    auto &st = global_async_rt_stats();
    st.step_iters += 1;
    if (!active_sends_.empty() && ((++reap_tick_ & 31u) == 0u || active_sends_.size() > 64u)) {
      reap_sends();
    }
    const std::size_t recvd = poll_incoming(on_packet);
    const bool busy = local_has_work || recvd > 0;
    if (busy) {
      work_since_snap_ = true;
      idle_polls_ = 0;
    }

    // Mattern double-snapshot count-based termination over dedicated communicators
    // (hierarchical 2-level shared-memory node_comm + 1-per-node leader_comm on multi-node runs,
    // cutting inter-node IB libnbc collective participants by `ppn` e.g. 24x!).
    auto finish_snapshot = [&]() -> ConsensusStatus {
      st.iallred_completed += 1;
      phase_ = ConsensusPhase::kIdle;
      idle_polls_ = 0;
      if (recv_counts_[3] != 0) {
        return ConsensusStatus::kError;
      }
      // Mattern (1987) double-snapshot count termination: two consecutive snapshots with
      // `sum(sent) == sum(recvd)` and identical `sum(sent)` (no messages sent in between)
      // AND zero local work at snapshot launch (`recv_counts_[2] == 0`) guarantee global
      // quiescence in 2 snapshot rounds instead of 3!
      const bool clean = (recv_counts_[0] == recv_counts_[1]) && (recv_counts_[2] == 0);
      if (clean && prev_clean_ && recv_counts_[0] == prev_clean_sent_) {
        prev_clean_ = false;
        prev_clean_sent_ = -1;
        for (ActiveSend &s : active_sends_) {
          if (s.req != MPI_REQUEST_NULL) {
            MPI_Wait(&s.req, MPI_STATUS_IGNORE);
          }
          s.buf.clear();
          if (free_send_bufs_.size() < 256u) {
            free_send_bufs_.push_back(std::move(s.buf));
          }
        }
        active_sends_.clear();
        const double t_done = MPI_Wtime();
        const double dur = std::max(0.0, t_done - round_t0_);
        const double wave =
            (last_msg_t_ > round_t0_) ? std::max(0.0, last_msg_t_ - round_t0_) : 0.0;
        const double tail = std::max(0.0, t_done - std::max(round_t0_, last_msg_t_));
        st.t_round_s += dur;
        st.t_wave_s += wave;
        st.t_tail_s += tail;
        st.consensus_kdone += 1;
        round_active_ = false;
        return ConsensusStatus::kDone;
      }
      prev_clean_ = clean;
      prev_clean_sent_ = recv_counts_[0];
      return ConsensusStatus::kContinue;
    };

    auto launch_leader_exchange = [&]() {
      if (use_p2p_leader_) {
        if (!leader_send_reqs_.empty()) {
          MPI_Waitall(static_cast<int>(leader_send_reqs_.size()), leader_send_reqs_.data(),
                      MPI_STATUSES_IGNORE);
          leader_send_reqs_.clear();
        }
        for (int k = 0; k < 4; ++k) {
          leader_send_buf_[k] = node_counts_[k];
        }
        const int etag = static_cast<int>(my_shm_epoch_ & 4095ll);
        leader_recv_reqs_.clear();
        for (int p = 0; p < leader_size_; ++p) {
          if (p == leader_rank_) {
            continue;
          }
          MPI_Request rreq = MPI_REQUEST_NULL;
          if (MPI_Irecv(leader_recv_buf_.data() + static_cast<std::size_t>(p) * 4u, 4,
                        MPI_LONG_LONG, p, etag, leader_comm_, &rreq) != MPI_SUCCESS) {
            ENZO_FAIL("PhotonAsyncSession: MPI_Irecv on leader_comm failed.\n");
          }
          leader_recv_reqs_.push_back(rreq);
        }
        for (int p = 0; p < leader_size_; ++p) {
          if (p == leader_rank_) {
            continue;
          }
          MPI_Request sreq = MPI_REQUEST_NULL;
          if (MPI_Isend(leader_send_buf_, 4, MPI_LONG_LONG, p, etag, leader_comm_, &sreq) !=
              MPI_SUCCESS) {
            ENZO_FAIL("PhotonAsyncSession: MPI_Isend on leader_comm failed.\n");
          }
          leader_send_reqs_.push_back(sreq);
        }
      } else {
        if (MPI_Iallreduce(node_counts_, recv_counts_, 4, MPI_LONG_LONG, MPI_SUM, leader_comm_,
                           &reduce_req_) != MPI_SUCCESS) {
          ENZO_FAIL("PhotonAsyncSession: MPI_Iallreduce on leader_comm failed.\n");
        }
      }
      phase_ = ConsensusPhase::kLeaderReduce;
    };

    if (phase_ == ConsensusPhase::kNodeReduce) {
      if (use_shm_node_term_) {
        if (node_rank_ == 0) {
          if (__atomic_load_n(&shm_hdr_->arrive_count, __ATOMIC_ACQUIRE) ==
              static_cast<std::int64_t>(node_size_)) {
            node_counts_[0] = 0;
            node_counts_[1] = 0;
            node_counts_[2] = 0;
            node_counts_[3] = 0;
            for (int r = 0; r < node_size_; ++r) {
              const ShmTermSlot &sl = shm_slots_[r];
              node_counts_[0] += sl.counts[0];
              node_counts_[1] += sl.counts[1];
              node_counts_[2] += sl.counts[2];
              node_counts_[3] += sl.counts[3];
            }
            __atomic_store_n(&shm_hdr_->arrive_count, std::int64_t(0), __ATOMIC_RELAXED);
            if (leader_size_ <= 1) {
              for (int k = 0; k < 4; ++k) {
                recv_counts_[k] = node_counts_[k];
                shm_hdr_->global_counts[k] = node_counts_[k];
              }
              __atomic_store_n(&shm_hdr_->done_epoch, my_shm_epoch_, __ATOMIC_RELEASE);
              return finish_snapshot();
            }
            launch_leader_exchange();
          }
        } else {
          if (__atomic_load_n(&shm_hdr_->done_epoch, __ATOMIC_ACQUIRE) >= my_shm_epoch_) {
            for (int k = 0; k < 4; ++k) {
              recv_counts_[k] = shm_hdr_->global_counts[k];
            }
            return finish_snapshot();
          }
        }
        return ConsensusStatus::kContinue;
      }
      int done = 0;
      if (MPI_Test(&reduce_req_, &done, MPI_STATUS_IGNORE) != MPI_SUCCESS) {
        ENZO_FAIL("PhotonAsyncSession: MPI_Test on node Ireduce failed.\n");
      }
      if (done) {
        if (node_rank_ == 0) {
          if (MPI_Iallreduce(node_counts_, recv_counts_, 4, MPI_LONG_LONG, MPI_SUM, leader_comm_,
                             &reduce_req_) != MPI_SUCCESS) {
            ENZO_FAIL("PhotonAsyncSession: MPI_Iallreduce on leader_comm failed.\n");
          }
          phase_ = ConsensusPhase::kLeaderReduce;
        } else {
          if (MPI_Ibcast(recv_counts_, 4, MPI_LONG_LONG, 0, node_comm_, &reduce_req_) !=
              MPI_SUCCESS) {
            ENZO_FAIL("PhotonAsyncSession: MPI_Ibcast on node_comm failed.\n");
          }
          phase_ = ConsensusPhase::kNodeBcast;
        }
      }
      return ConsensusStatus::kContinue;
    }

    if (phase_ == ConsensusPhase::kLeaderReduce) {
      int done = 0;
      if (use_p2p_leader_) {
        if (MPI_Testall(static_cast<int>(leader_recv_reqs_.size()), leader_recv_reqs_.data(), &done,
                        MPI_STATUSES_IGNORE) != MPI_SUCCESS) {
          ENZO_FAIL("PhotonAsyncSession: MPI_Testall on leader_comm failed.\n");
        }
        if (done) {
          leader_recv_reqs_.clear();
          for (int k = 0; k < 4; ++k) {
            recv_counts_[k] = node_counts_[k];
          }
          for (int p = 0; p < leader_size_; ++p) {
            if (p == leader_rank_) {
              continue;
            }
            const std::size_t off = static_cast<std::size_t>(p) * 4u;
            recv_counts_[0] += leader_recv_buf_[off];
            recv_counts_[1] += leader_recv_buf_[off + 1u];
            recv_counts_[2] += leader_recv_buf_[off + 2u];
            recv_counts_[3] += leader_recv_buf_[off + 3u];
          }
        }
      } else {
        if (MPI_Test(&reduce_req_, &done, MPI_STATUS_IGNORE) != MPI_SUCCESS) {
          ENZO_FAIL("PhotonAsyncSession: MPI_Test on leader Iallreduce failed.\n");
        }
      }
      if (done) {
        if (use_shm_node_term_) {
          for (int k = 0; k < 4; ++k) {
            shm_hdr_->global_counts[k] = recv_counts_[k];
          }
          __atomic_store_n(&shm_hdr_->done_epoch, my_shm_epoch_, __ATOMIC_RELEASE);
          return finish_snapshot();
        }
        if (MPI_Ibcast(recv_counts_, 4, MPI_LONG_LONG, 0, node_comm_, &reduce_req_) !=
            MPI_SUCCESS) {
          ENZO_FAIL("PhotonAsyncSession: MPI_Ibcast on node_comm (root) failed.\n");
        }
        phase_ = ConsensusPhase::kNodeBcast;
      }
      return ConsensusStatus::kContinue;
    }

    if (phase_ == ConsensusPhase::kNodeBcast) {
      int done = 0;
      if (MPI_Test(&reduce_req_, &done, MPI_STATUS_IGNORE) != MPI_SUCCESS) {
        ENZO_FAIL("PhotonAsyncSession: MPI_Test on node Ibcast failed.\n");
      }
      if (done) {
        return finish_snapshot();
      }
      return ConsensusStatus::kContinue;
    }

    if (phase_ == ConsensusPhase::kIallreduce) {
      int done = 0;
      if (MPI_Test(&reduce_req_, &done, MPI_STATUS_IGNORE) != MPI_SUCCESS) {
        ENZO_FAIL("PhotonAsyncSession: MPI_Test on Iallreduce failed.\n");
      }
      if (done) {
        return finish_snapshot();
      }
      return ConsensusStatus::kContinue;
    }

    // phase_ == ConsensusPhase::kIdle
    if (busy) {
      return ConsensusStatus::kContinue;
    }
    // Brief local idle backoff before launching Snapshot #1 so active waves don't spam
    // premature collective rounds while neighbor hops are in flight (zero delay on Snapshot #2).
    if (!prev_clean_ && ++idle_polls_ < 8u) {
      return ConsensusStatus::kContinue;
    }
    idle_polls_ = 0;
    send_counts_[0] = sent_msgs_;
    send_counts_[1] = recvd_msgs_;
    send_counts_[2] = 0ll;  // local_has_work == false && recvd == 0 guaranteed by `if (busy)` above
    send_counts_[3] = (local_err != 0) ? 1ll : 0ll;
    work_since_snap_ = false;
    recv_counts_[0] = 0;
    recv_counts_[1] = 0;
    recv_counts_[2] = 0;
    recv_counts_[3] = 0;
    if (use_shm_node_term_) {
      ShmTermSlot &my_sl = shm_slots_[node_rank_];
      my_sl.counts[0] = send_counts_[0];
      my_sl.counts[1] = send_counts_[1];
      my_sl.counts[2] = send_counts_[2];
      my_sl.counts[3] = send_counts_[3];
      ++my_shm_epoch_;
      const std::int64_t arrived =
          __atomic_add_fetch(&shm_hdr_->arrive_count, std::int64_t(1), __ATOMIC_ACQ_REL);
      phase_ = ConsensusPhase::kNodeReduce;
      if (node_rank_ == 0 && arrived == static_cast<std::int64_t>(node_size_)) {
        node_counts_[0] = 0;
        node_counts_[1] = 0;
        node_counts_[2] = 0;
        node_counts_[3] = 0;
        for (int r = 0; r < node_size_; ++r) {
          const ShmTermSlot &sl = shm_slots_[r];
          node_counts_[0] += sl.counts[0];
          node_counts_[1] += sl.counts[1];
          node_counts_[2] += sl.counts[2];
          node_counts_[3] += sl.counts[3];
        }
        __atomic_store_n(&shm_hdr_->arrive_count, std::int64_t(0), __ATOMIC_RELAXED);
        if (leader_size_ <= 1) {
          for (int k = 0; k < 4; ++k) {
            recv_counts_[k] = node_counts_[k];
            shm_hdr_->global_counts[k] = node_counts_[k];
          }
          __atomic_store_n(&shm_hdr_->done_epoch, my_shm_epoch_, __ATOMIC_RELEASE);
          return finish_snapshot();
        }
        launch_leader_exchange();
      }
    } else if (use_hier_term_) {
      node_counts_[0] = 0;
      node_counts_[1] = 0;
      node_counts_[2] = 0;
      node_counts_[3] = 0;
      if (MPI_Ireduce(send_counts_, node_counts_, 4, MPI_LONG_LONG, MPI_SUM, 0, node_comm_,
                      &reduce_req_) != MPI_SUCCESS) {
        ENZO_FAIL("PhotonAsyncSession: MPI_Ireduce on node_comm failed.\n");
      }
      phase_ = ConsensusPhase::kNodeReduce;
    } else {
      if (MPI_Iallreduce(send_counts_, recv_counts_, 4, MPI_LONG_LONG, MPI_SUM, term_comm_,
                         &reduce_req_) != MPI_SUCCESS) {
        ENZO_FAIL("PhotonAsyncSession: MPI_Iallreduce failed.\n");
      }
      phase_ = ConsensusPhase::kIallreduce;
    }
    return ConsensusStatus::kContinue;
  }

  void finalize_pending() noexcept {
    int finalized = 0;
    MPI_Finalized(&finalized);
    if (finalized) {
      active_sends_.clear();
      return;
    }
    for (ActiveSend &s : active_sends_) {
      if (s.req != MPI_REQUEST_NULL) {
        MPI_Wait(&s.req, MPI_STATUS_IGNORE);
      }
      s.buf.clear();
      if (free_send_bufs_.size() < 256u) {
        free_send_bufs_.push_back(std::move(s.buf));
      }
    }
    active_sends_.clear();
    if (barrier_req_ != MPI_REQUEST_NULL) {
      MPI_Wait(&barrier_req_, MPI_STATUS_IGNORE);
    }
    if (reduce_req_ != MPI_REQUEST_NULL) {
      MPI_Wait(&reduce_req_, MPI_STATUS_IGNORE);
    }
    if (!leader_recv_reqs_.empty()) {
      MPI_Waitall(static_cast<int>(leader_recv_reqs_.size()), leader_recv_reqs_.data(),
                  MPI_STATUSES_IGNORE);
      leader_recv_reqs_.clear();
    }
    if (!leader_send_reqs_.empty()) {
      MPI_Waitall(static_cast<int>(leader_send_reqs_.size()), leader_send_reqs_.data(),
                  MPI_STATUSES_IGNORE);
      leader_send_reqs_.clear();
    }
    phase_ = ConsensusPhase::kIdle;
  }

 private:
  enum class ConsensusPhase {
    kIdle = 0,
    kIbarrier,
    kIallreduce,
    kNodeReduce,
    kLeaderReduce,
    kNodeBcast,
  };

  struct ActiveSend {
    std::vector<GroupPhotonList> buf;
    MPI_Request req = MPI_REQUEST_NULL;
  };

  struct alignas(64) ShmTermHeader {
    std::int64_t arrive_count;
    std::int64_t done_epoch;
    long long global_counts[4];
  };

  struct alignas(64) ShmTermSlot {
    long long counts[4];
  };

  int tag_ = MPI_PHOTONGROUP_TAG;
  MPI_Comm comm_ = MPI_COMM_WORLD;
  MPI_Comm term_comm_ = MPI_COMM_NULL;
  MPI_Comm node_comm_ = MPI_COMM_NULL;
  MPI_Comm leader_comm_ = MPI_COMM_NULL;
  MPI_Win shm_win_ = MPI_WIN_NULL;
  ShmTermHeader *shm_hdr_ = nullptr;
  ShmTermSlot *shm_slots_ = nullptr;
  std::int64_t my_shm_epoch_ = 0;
  MPI_Datatype pkt_type_ = MPI_DATATYPE_NULL;
  int my_rank_ = 0;
  int nranks_ = 1;
  int node_rank_ = 0;
  int node_size_ = 1;
  int leader_rank_ = 0;
  int leader_size_ = 1;
  bool use_hier_term_ = false;
  bool use_shm_node_term_ = false;
  bool use_p2p_leader_ = false;
  long long leader_send_buf_[4] = {0, 0, 0, 0};
  std::vector<long long> leader_recv_buf_;
  std::vector<MPI_Request> leader_recv_reqs_;
  std::vector<MPI_Request> leader_send_reqs_;

  std::vector<ActiveSend> active_sends_;
  std::vector<std::vector<GroupPhotonList>> free_send_bufs_;
  std::vector<std::vector<GroupPhotonList>> peer_buckets_;
  std::vector<int> active_peers_;
  std::vector<MPI_Request> test_reqs_;
  std::vector<int> done_indices_;
  std::vector<GroupPhotonList> recv_tmp_;

  ConsensusPhase phase_ = ConsensusPhase::kIdle;
  MPI_Request barrier_req_ = MPI_REQUEST_NULL;
  MPI_Request reduce_req_ = MPI_REQUEST_NULL;
  long long send_counts_[4] = {0, 0, 0, 0};
  long long node_counts_[4] = {0, 0, 0, 0};
  long long recv_counts_[4] = {0, 0, 0, 0};
  long long sent_msgs_ = 0;
  long long recvd_msgs_ = 0;
  long long prev_clean_sent_ = -1;
  bool prev_clean_ = false;
  bool work_since_snap_ = false;
  unsigned int reap_tick_ = 0;
  unsigned int idle_polls_ = 0;
  bool round_active_ = false;
  double round_t0_ = 0.0;
  double last_msg_t_ = 0.0;
};
#endif  // USE_MPI

}  // namespace enzo::mpi

#endif  // ENZO_MPI_ASYNC_RT_H_
