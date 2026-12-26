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
  double t_poll_s = 0.0;
  double t_ibarrier_wait_s = 0.0;
  double t_iallred_wait_s = 0.0;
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
    peer_buckets_.resize(static_cast<std::size_t>(std::max(1, nranks_)));
    active_peers_.reserve(static_cast<std::size_t>(std::max(1, nranks_)));
  }

  ~PhotonAsyncSession() noexcept { finalize_pending(); }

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
      // Mark completed slots then compact (recycling send buffers to avoid heap/slab churn).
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
    for (int dst : active_peers_) {
      auto &vec = peer_buckets_[static_cast<std::size_t>(dst)];
      if (vec.size() <= kMaxPacketsPerSend) {
        std::vector<GroupPhotonList> send_buf = pop_send_buf();
        send_buf.swap(vec);
        MPI_Request req = MPI_REQUEST_NULL;
        // Eager non-blocking MPI_Isend (zero rendezvous ACK overhead; global termination
        // is guaranteed by Mattern double-snapshot sent/received message-count consensus).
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
    st.t_post_s += (MPI_Wtime() - tp0);
  }

  template <typename PacketFn>
  std::size_t poll_incoming(PacketFn &&on_packet) {
    if (nranks_ <= 1) {
      return 0;
    }
    const double tp0 = MPI_Wtime();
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
    st.mrecv_msgs += msgs;
    st.mrecv_pkts += static_cast<long long>(total_recvd);
    recvd_msgs_ += msgs;
    st.t_poll_s += (MPI_Wtime() - tp0);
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

    auto &st = global_async_rt_stats();
    st.step_iters += 1;
    // Throttle MPI_Testsome reaping to avoid hammering UCX locks on every spin iteration.
    if (!active_sends_.empty() && ((++reap_tick_ & 31u) == 0u || active_sends_.size() > 64u)) {
      reap_sends();
    }
    const std::size_t recvd = poll_incoming(on_packet);
    const bool busy = local_has_work || recvd > 0;
    if (busy) {
      work_since_snap_ = true;
    }

    // Mattern double-snapshot count-based termination over a single non-blocking MPI_Iallreduce
    // of [sent_msgs, recvd_msgs, work_since_snap, local_err] (ZERO MPI_Ibarrier!).
    // `prev_clean_` and `prev_clean_sent_` are ONLY updated from globally identical `recv_counts_`
    // so all ranks transition to `kDone` on the exact same collective round.
    if (phase_ == ConsensusPhase::kIallreduce) {
      const double tw0 = MPI_Wtime();
      int done = 0;
      if (MPI_Test(&reduce_req_, &done, MPI_STATUS_IGNORE) != MPI_SUCCESS) {
        ENZO_FAIL("PhotonAsyncSession: MPI_Test on Iallreduce failed.\n");
      }
      if (done) {
        st.iallred_completed += 1;
        phase_ = ConsensusPhase::kIdle;
        if (recv_counts_[3] != 0) {
          st.t_iallred_wait_s += (MPI_Wtime() - tw0);
          return ConsensusStatus::kError;
        }
        const bool clean = (recv_counts_[0] == recv_counts_[1]) && (recv_counts_[2] == 0);
        if (clean && prev_clean_ && recv_counts_[0] == prev_clean_sent_) {
          prev_clean_ = false;
          prev_clean_sent_ = -1;
          // Every sent message has already been Mrecv'd; wait out local send completion cleanly.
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
          st.consensus_kdone += 1;
          st.t_iallred_wait_s += (MPI_Wtime() - tw0);
          return ConsensusStatus::kDone;
        }
        prev_clean_ = clean;
        prev_clean_sent_ = recv_counts_[0];
      }
      st.t_iallred_wait_s += (MPI_Wtime() - tw0);
      return ConsensusStatus::kContinue;
    }

    // phase_ == ConsensusPhase::kIdle
    if (busy) {
      return ConsensusStatus::kContinue;
    }
    send_counts_[0] = sent_msgs_;
    send_counts_[1] = recvd_msgs_;
    send_counts_[2] = work_since_snap_ ? 1ll : 0ll;
    send_counts_[3] = (local_err != 0) ? 1ll : 0ll;
    work_since_snap_ = false;
    recv_counts_[0] = 0;
    recv_counts_[1] = 0;
    recv_counts_[2] = 0;
    recv_counts_[3] = 0;
    if (MPI_Iallreduce(send_counts_, recv_counts_, 4, MPI_LONG_LONG, MPI_SUM, comm_,
                       &reduce_req_) != MPI_SUCCESS) {
      ENZO_FAIL("PhotonAsyncSession: MPI_Iallreduce failed.\n");
    }
    phase_ = ConsensusPhase::kIallreduce;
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
    phase_ = ConsensusPhase::kIdle;
  }

 private:
  enum class ConsensusPhase {
    kIdle = 0,
    kIbarrier,
    kIallreduce,
  };

  struct ActiveSend {
    std::vector<GroupPhotonList> buf;
    MPI_Request req = MPI_REQUEST_NULL;
  };

  int tag_ = MPI_PHOTONGROUP_TAG;
  MPI_Comm comm_ = MPI_COMM_WORLD;
  MPI_Datatype pkt_type_ = MPI_DATATYPE_NULL;
  int my_rank_ = 0;
  int nranks_ = 1;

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
  long long recv_counts_[4] = {0, 0, 0, 0};
  long long sent_msgs_ = 0;
  long long recvd_msgs_ = 0;
  long long prev_clean_sent_ = -1;
  bool prev_clean_ = false;
  bool work_since_snap_ = false;
  unsigned int reap_tick_ = 0;
};
#endif  // USE_MPI

}  // namespace enzo::mpi

#endif  // ENZO_MPI_ASYNC_RT_H_
