/***********************************************************************
/
/  DYNAMIC MPI-3 EXCHANGE CONTEXT IMPLEMENTATION
/
************************************************************************/

#include "mpi/EnzoMpiExchange.h"

#include <algorithm>
#include <unordered_set>
#include <vector>

#include "ErrorExceptions.h"
#include "EnzoOpenMP.h"
#include "EnzoTarget.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "communication.h"
#include "lb/EnzoLB5Diag.h"
#include "lb/EnzoTopology.h"

double ReturnWallTime(void);

namespace enzo::mpi {

namespace {
#ifdef _OPENMP
void *g_cur_recv_buf = nullptr;
std::size_t g_cur_recv_bytes = 0;
int g_cur_recv_idx = 0;
int g_cur_recv_arg = 0;
#pragma omp threadprivate(g_cur_recv_buf, g_cur_recv_bytes, g_cur_recv_idx, g_cur_recv_arg)
#else
void *g_cur_recv_buf = nullptr;
std::size_t g_cur_recv_bytes = 0;
int g_cur_recv_idx = 0;
int g_cur_recv_arg = 0;
#endif

constexpr int kSendReapInterval = 30;
}  // namespace

ExchangeContext &ExchangeContext::global() noexcept {
  static ExchangeContext ctx;
  return ctx;
}

void *ExchangeContext::current_receive_buffer() noexcept {
  return g_cur_recv_buf;
}

std::size_t ExchangeContext::current_receive_bytes() noexcept {
  return g_cur_recv_bytes;
}

int ExchangeContext::current_receive_index() noexcept {
  return g_cur_recv_idx;
}

int ExchangeContext::current_receive_arg() noexcept {
  return g_cur_recv_arg;
}

std::size_t ExchangeContext::pending_receive_count() const noexcept {
#ifdef USE_MPI
  return receives_.size() + mprobes_.size();
#else
  return 0;
#endif
}

void ExchangeContext::reset_receives() noexcept {
#ifdef USE_MPI
  recv_reqs_.clear();
  receives_.clear();
  mprobes_.clear();
  staged_meta_.reset();
#endif
  CommunicationReceiveIndex = 0;
  CommunicationReceiveCurrentDependsOn = COMMUNICATION_NO_DEPENDENCE;
}

#ifdef USE_MPI

int ExchangeContext::post_receive(MPI_Request req, SendRecvSlab slab, ReceiveMeta meta) {
  const int slot = static_cast<int>(receives_.size());
  if (meta.depends_on == slot) {
    meta.depends_on = COMMUNICATION_NO_DEPENDENCE;
  }
  PendingReceive pr;
  pr.meta = std::move(meta);
  pr.slab = std::move(slab);
  pr.done = (req == MPI_REQUEST_NULL);
  recv_reqs_.push_back(req);
  receives_.push_back(std::move(pr));
  CommunicationReceiveIndex = static_cast<int>(receives_.size());
  return slot;
}

void ExchangeContext::stage_receive_meta(ReceiveMeta meta) {
  staged_meta_.emplace(std::move(meta));
}

void ExchangeContext::clear_staged_receive_meta() noexcept {
  staged_meta_.reset();
}

int ExchangeContext::commit_staged_receive(MPI_Request req, SendRecvSlab slab,
                                           int depends_on_override) {
  if (!staged_meta_.has_value()) {
    ENZO_FAIL("ExchangeContext::commit_staged_receive called without staged metadata.\n");
  }
  ReceiveMeta meta = std::move(*staged_meta_);
  staged_meta_.reset();
  if (depends_on_override != -2) {
    meta.depends_on = depends_on_override;
  }
  return post_receive(req, std::move(slab), std::move(meta));
}

int ExchangeContext::post_mprobe_receive(int source, int tag, MPI_Comm comm, ReceiveMeta meta) {
  const int slot = static_cast<int>(receives_.size());
  if (meta.depends_on == slot) {
    meta.depends_on = COMMUNICATION_NO_DEPENDENCE;
  }
  // Reserve a placeholder receive slot so callers' depends_on indices remain stable.
  PendingReceive pr;
  pr.meta = std::move(meta);
  pr.done = false;
  recv_reqs_.push_back(MPI_REQUEST_NULL);
  receives_.push_back(std::move(pr));

  PendingMprobe pm;
  pm.source = source;
  pm.tag = tag;
  pm.comm = comm;
  pm.recv_slot = slot;
  pm.matched = false;
  mprobes_.push_back(std::move(pm));
  CommunicationReceiveIndex = static_cast<int>(receives_.size());
  return slot;
}

int ExchangeContext::poll_mprobes() {
  if (mprobes_.empty()) {
    return 0;
  }
  int matched_now = 0;
  // Preserve strict per-(source, tag) FIFO ordering by only probing the earliest
  // unmatched entry for each (source, tag) pair.
  std::vector<std::pair<int, int>> blocked_pairs;
  for (PendingMprobe &pm : mprobes_) {
    if (pm.matched) {
      continue;
    }
    const auto key = std::make_pair(pm.source, pm.tag);
    if (std::find(blocked_pairs.begin(), blocked_pairs.end(), key) != blocked_pairs.end()) {
      continue;
    }
    int flag = 0;
    MPI_Message msg = MPI_MESSAGE_NULL;
    MPI_Status status;
    const int rc = MPI_Improbe(pm.source, pm.tag, pm.comm, &flag, &msg, &status);
    if (rc != MPI_SUCCESS) {
      ENZO_FAIL("ExchangeContext: MPI_Improbe failed.\n");
    }
    if (flag) {
      int nbytes = 0;
      MPI_Get_count(&status, MPI_BYTE, &nbytes);
      const std::size_t bytes = (nbytes > 0) ? static_cast<std::size_t>(nbytes) : 0;
      SendRecvSlab slab = SendRecvSlab::alloc_host(bytes);
      MPI_Request req = MPI_REQUEST_NULL;
      const int mrc = MPI_Imrecv(slab.data(), nbytes, MPI_BYTE, &msg, &req);
      if (mrc != MPI_SUCCESS) {
        ENZO_FAIL("ExchangeContext: MPI_Imrecv failed.\n");
      }
      if (enzo::lb5diag::enabled()) {
        enzo::lb5diag::add_comm_stat(enzo::lb5diag::COMM_MPI_IMRECV, enzo::lb5diag::current_level(),
                                     0.0, bytes);
      }
      receives_[static_cast<std::size_t>(pm.recv_slot)].slab = std::move(slab);
      recv_reqs_[static_cast<std::size_t>(pm.recv_slot)] = req;
      pm.matched = true;
      matched_now++;
    } else {
      blocked_pairs.push_back(key);
    }
  }
  return matched_now;
}

void ExchangeContext::release_send_slot(int slot) noexcept {
  PendingSend &ps = sends_[static_cast<std::size_t>(slot)];
  if (!ps.active) {
    return;
  }
  ps.slab.reset();
  ps.req = MPI_REQUEST_NULL;
  ps.tag = 0;
  ps.active = false;
  free_send_slots_.push_back(slot);
  if (active_send_count_ > 0) {
    active_send_count_--;
  }
}

void ExchangeContext::collect_active_send_reqs() {
  test_reqs_.clear();
  test_slots_.clear();
  const int nslots = static_cast<int>(sends_.size());
  for (int i = 0; i < nslots; ++i) {
    const PendingSend &ps = sends_[static_cast<std::size_t>(i)];
    if (ps.active) {
      test_reqs_.push_back(ps.req);
      test_slots_.push_back(i);
    }
  }
}

void ExchangeContext::reap_sends() {
  if (active_send_count_ == 0) {
    return;
  }
  collect_active_send_reqs();
  if (test_reqs_.empty()) {
    return;
  }
  const int nact = static_cast<int>(test_reqs_.size());
  done_indices_.resize(static_cast<std::size_t>(nact));
  int outcount = 0;
  const int rc =
      MPI_Testsome(nact, test_reqs_.data(), &outcount, done_indices_.data(), MPI_STATUSES_IGNORE);
  if (rc != MPI_SUCCESS) {
    ENZO_FAIL("ExchangeContext::reap_sends: MPI_Testsome failed.\n");
  }
  if (outcount != MPI_UNDEFINED) {
    for (int j = 0; j < outcount; ++j) {
      const int idx = done_indices_[static_cast<std::size_t>(j)];
      release_send_slot(test_slots_[static_cast<std::size_t>(idx)]);
    }
  }
}

int ExchangeContext::purge_sends() {
  reap_sends();
  return SUCCESS;
}

int ExchangeContext::cancel_sends_by_tag(int tag) {
  if (active_send_count_ == 0) {
    return SUCCESS;
  }
  const int nslots = static_cast<int>(sends_.size());
  for (int i = 0; i < nslots; ++i) {
    PendingSend &ps = sends_[static_cast<std::size_t>(i)];
    if (!ps.active) {
      continue;
    }
    // Check stored tag explicitly BEFORE MPI_Test (never read uninitialized Status.MPI_TAG).
    if (ps.tag == tag) {
      int done = 0;
      const int rc = MPI_Test(&ps.req, &done, MPI_STATUS_IGNORE);
      if (rc != MPI_SUCCESS) {
        ENZO_FAIL("ExchangeContext::cancel_sends_by_tag: MPI_Test failed.\n");
      }
      if (!done) {
        MPI_Cancel(&ps.req);
        MPI_Wait(&ps.req, MPI_STATUS_IGNORE);
      }
      release_send_slot(i);
    } else {
      int done = 0;
      const int rc = MPI_Test(&ps.req, &done, MPI_STATUS_IGNORE);
      if (rc != MPI_SUCCESS) {
        ENZO_FAIL("ExchangeContext::cancel_sends_by_tag: MPI_Test failed.\n");
      }
      if (done) {
        release_send_slot(i);
      }
    }
  }
  return SUCCESS;
}

void ExchangeContext::drain_all_sends() {
  while (active_send_count_ > 0) {
    collect_active_send_reqs();
    if (test_reqs_.empty()) {
      break;
    }
    const int nact = static_cast<int>(test_reqs_.size());
    const double diag_t0 = enzo::lb5diag::enabled() ? ReturnWallTime() : 0.0;
    const int rc = MPI_Waitall(nact, test_reqs_.data(), MPI_STATUSES_IGNORE);
    if (enzo::lb5diag::enabled()) {
      enzo::lb5diag::add_comm_stat(enzo::lb5diag::COMM_MPI_WAITALL, enzo::lb5diag::current_level(),
                                   ReturnWallTime() - diag_t0, 0);
    }
    if (rc != MPI_SUCCESS) {
      ENZO_FAIL("ExchangeContext::drain_all_sends: MPI_Waitall failed.\n");
    }
    for (int slot : test_slots_) {
      release_send_slot(slot);
    }
  }
}

int ExchangeContext::post_send(SendRecvSlab slab, int count, MPI_Datatype type, int dest, int tag,
                               MPI_Comm comm) {
  if (++send_call_count_ % kSendReapInterval == 0) {
    reap_sends();
  }

  int slot = -1;
  if (!free_send_slots_.empty()) {
    slot = free_send_slots_.back();
    free_send_slots_.pop_back();
  } else {
    slot = static_cast<int>(sends_.size());
    sends_.emplace_back();
  }

  PendingSend &ps = sends_[static_cast<std::size_t>(slot)];
  ps.slab = std::move(slab);
  ps.tag = tag;
  ps.req = MPI_REQUEST_NULL;
  const int rc = MPI_Isend(ps.slab.data(), count, type, dest, tag, comm, &ps.req);
  if (rc != MPI_SUCCESS) {
    ps.slab.reset();
    free_send_slots_.push_back(slot);
    ENZO_FAIL("ExchangeContext::post_send: MPI_Isend failed.\n");
  }
  if (enzo::lb5diag::enabled()) {
    int type_size = 1;
    MPI_Type_size(type, &type_size);
    const std::uint64_t bytes = static_cast<std::uint64_t>(std::max(0, count)) *
                                static_cast<std::uint64_t>(std::max(0, type_size));
    enzo::lb5diag::add_comm_stat(enzo::lb5diag::COMM_MPI_ISEND, enzo::lb5diag::current_level(), 0.0,
                                 bytes);
  }
  ps.active = true;
  active_send_count_++;
  return SUCCESS;
}

void ExchangeContext::finish_receive_slot(int slot) {
  PendingReceive &pr = receives_[static_cast<std::size_t>(slot)];
  pr.slab.reset();
  pr.meta.callback.reset();
  pr.done = true;
}

#endif  // USE_MPI

int ExchangeContext::wait_and_process_all(fluxes **SubgridFluxesEstimate[], int NumberOfSubgrids[],
                                          TopGridData *MetaData) {
#ifdef USE_MPI
  if (staged_meta_.has_value()) {
    ENZO_FAIL("ExchangeContext::wait_and_process_all: orphaned staged receive metadata.\n");
  }

  CommunicationDirection = COMMUNICATION_RECEIVE;
  const int total_receives = static_cast<int>(receives_.size());
  if (total_receives == 0) {
    reap_sends();
    CommunicationReceiveIndex = 0;
    CommunicationDirection = COMMUNICATION_SEND_RECEIVE;
    return SUCCESS;
  }

  // Track which receive slots are backed by an unmatched mprobe.
  std::vector<std::uint8_t> is_unmatched_mprobe(static_cast<std::size_t>(total_receives), 0);
  int unmatched_mprobes = 0;
  for (const PendingMprobe &pm : mprobes_) {
    if (!pm.matched) {
      is_unmatched_mprobe[static_cast<std::size_t>(pm.recv_slot)] = 1;
      unmatched_mprobes++;
    }
  }

  done_indices_.resize(static_cast<std::size_t>(total_receives));
  done_statuses_.resize(static_cast<std::size_t>(total_receives));

  std::vector<int> ready_parallel;
  std::vector<int> wave;
  std::vector<int> next_ready;
  std::unordered_set<const void *> locked_targets;

  int completed = 0;
  bool no_error_so_far = true;

  auto run_slot = [&](int idx, bool update_global_idx) -> int {
    PendingReceive &pr = receives_[static_cast<std::size_t>(idx)];
    const std::size_t nbytes = pr.slab.bytes();
    const bool sample_staging = (LoadBalancing == 5 && nbytes >= 65536u);
    const double t_stage0 = sample_staging ? ReturnWallTime() : 0.0;
    g_cur_recv_buf = pr.slab.data();
    g_cur_recv_bytes = nbytes;
    g_cur_recv_idx = idx;
    g_cur_recv_arg = pr.meta.user_arg;
    if (update_global_idx) {
      CommunicationReceiveIndex = idx;
    }
    const int rc = pr.meta.callback(SubgridFluxesEstimate, NumberOfSubgrids, MetaData);
    g_cur_recv_buf = nullptr;
    g_cur_recv_bytes = 0;
    g_cur_recv_arg = 0;
    if (sample_staging && rc != FAIL) {
      enzo::topo::RecordLocalStagingSample(nbytes, ReturnWallTime() - t_stage0);
    }
    return rc;
  };

  while (completed < total_receives) {
    // Poll matched-probe receives when present.
    if (unmatched_mprobes > 0) {
      const int newly_matched = poll_mprobes();
      if (newly_matched > 0) {
        for (const PendingMprobe &pm : mprobes_) {
          if (pm.matched && is_unmatched_mprobe[static_cast<std::size_t>(pm.recv_slot)]) {
            is_unmatched_mprobe[static_cast<std::size_t>(pm.recv_slot)] = 0;
            unmatched_mprobes--;
          }
        }
      }
    }

    int n_complete = 0;
    bool has_live_req = false;
    for (int i = 0; i < total_receives; ++i) {
      if (recv_reqs_[static_cast<std::size_t>(i)] != MPI_REQUEST_NULL) {
        has_live_req = true;
        break;
      }
    }

    if (has_live_req) {
      const double t1 = ReturnWallTime();
      if (unmatched_mprobes > 0) {
        MPI_Testsome(total_receives, recv_reqs_.data(), &n_complete, done_indices_.data(),
                     done_statuses_.data());
      } else {
        MPI_Waitsome(total_receives, recv_reqs_.data(), &n_complete, done_indices_.data(),
                     done_statuses_.data());
      }
      CommunicationTime += ReturnWallTime() - t1;
    }

    if (n_complete != MPI_UNDEFINED && n_complete > 0) {
      for (int k = 0; k < n_complete; ++k) {
        if (done_statuses_[static_cast<std::size_t>(k)].MPI_ERROR != 0) {
          const int slot = done_indices_[static_cast<std::size_t>(k)];
          if (no_error_so_far) {
            enzo::print(stderr, "MPI Error on processor {}. Error number {} on request {}\n",
                        MyProcessorNumber, done_statuses_[static_cast<std::size_t>(k)].MPI_ERROR,
                        slot);
            no_error_so_far = false;
          }
          enzo::print(stdout, "P({}) index {} -- mpi error {} (Type = {}, Grid1 = {:p})\n",
                      MyProcessorNumber, slot,
                      done_statuses_[static_cast<std::size_t>(k)].MPI_ERROR,
                      receives_[static_cast<std::size_t>(slot)].meta.call_type,
                      receives_[static_cast<std::size_t>(slot)].meta.grid_one);
        }
      }
    }

    reap_sends();

    bool any_progress = false;
    bool made_progress = true;
    while (made_progress) {
      made_progress = false;
      ready_parallel.clear();

      for (int idx = 0; idx < total_receives; ++idx) {
        const PendingReceive &pr = receives_[static_cast<std::size_t>(idx)];
        if (pr.done || is_unmatched_mprobe[static_cast<std::size_t>(idx)] ||
            recv_reqs_[static_cast<std::size_t>(idx)] != MPI_REQUEST_NULL) {
          continue;
        }
        const int dep = pr.meta.depends_on;
        if (dep != COMMUNICATION_NO_DEPENDENCE && dep >= 0 && dep < total_receives && dep != idx &&
            !receives_[static_cast<std::size_t>(dep)].done) {
          continue;
        }

        if (!pr.meta.parallel_safe || enzo_omp::max_threads() <= 1 || enzo::target::gpu_active()) {
          if (!ready_parallel.empty()) {
            break;
          }
          if (run_slot(idx, /*update_global_idx=*/true) == FAIL) {
            ENZO_VFAIL("Error in ExchangeContext handler, method {}\n", pr.meta.call_type)
          }
          finish_receive_slot(idx);
          completed++;
          made_progress = true;
          any_progress = true;
        } else {
          ready_parallel.push_back(idx);
        }
      }

      while (!ready_parallel.empty()) {
        wave.clear();
        next_ready.clear();
        locked_targets.clear();

        for (int ridx : ready_parallel) {
          const ReceiveMeta &m = receives_[static_cast<std::size_t>(ridx)].meta;
          const void *g1 = m.grid_one;
          const void *g2 = m.g2_readonly ? nullptr : m.grid_two;
          const void *flux_key =
              (m.flux_parent_igrid >= 0 && SubgridFluxesEstimate != nullptr)
                  ? static_cast<const void *>(&SubgridFluxesEstimate[m.flux_parent_igrid])
                  : nullptr;
          const bool conflict =
              (g1 != nullptr && locked_targets.find(g1) != locked_targets.end()) ||
              (g2 != nullptr && locked_targets.find(g2) != locked_targets.end()) ||
              (flux_key != nullptr && locked_targets.find(flux_key) != locked_targets.end());
          if (g1 != nullptr) {
            locked_targets.insert(g1);
          }
          if (g2 != nullptr) {
            locked_targets.insert(g2);
          }
          if (flux_key != nullptr) {
            locked_targets.insert(flux_key);
          }
          if (!conflict) {
            wave.push_back(ridx);
          } else {
            next_ready.push_back(ridx);
          }
        }

        const int nwave = static_cast<int>(wave.size());
        if (nwave == 1) {
          const int ridx = wave[0];
          const int ctype = receives_[static_cast<std::size_t>(ridx)].meta.call_type;
          if (run_slot(ridx, /*update_global_idx=*/true) == FAIL) {
            ENZO_VFAIL("Error in ExchangeContext handler, method {}\n", ctype)
          }
          finish_receive_slot(ridx);
          completed++;
        } else if (nwave > 1) {
          int failed_idx = -1;
          enzo_omp::ScopedNestedGuard recv_guard(nwave, 1);
          enzo_omp::ParallelExceptionGuard exc_guard;
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 1)
#endif
          for (int wi = 0; wi < nwave; ++wi) {
            const int ridx = wave[static_cast<std::size_t>(wi)];
            exc_guard.run([&]() -> int {
              if (run_slot(ridx, /*update_global_idx=*/false) == FAIL) {
#ifdef _OPENMP
#pragma omp critical
#endif
                {
                  if (failed_idx < 0 || ridx < failed_idx) {
                    failed_idx = ridx;
                  }
                }
                return FAIL;
              }
              return SUCCESS;
            });
          }
          if (exc_guard.check_or_rethrow() == FAIL || failed_idx >= 0) {
            if (failed_idx >= 0) {
              ENZO_VFAIL("Error in ExchangeContext handler, method {}\n",
                         receives_[static_cast<std::size_t>(failed_idx)].meta.call_type)
            }
            ENZO_FAIL("Error in ExchangeContext parallel receive wave.\n");
          }
          for (int wi = 0; wi < nwave; ++wi) {
            finish_receive_slot(wave[static_cast<std::size_t>(wi)]);
          }
          completed += nwave;
        }

        ready_parallel.swap(next_ready);
        made_progress = true;
        any_progress = true;
      }
    }
    if (!has_live_req && unmatched_mprobes == 0 && !any_progress && completed < total_receives) {
      ENZO_VFAIL(
          "ExchangeContext::wait_and_process_all: dependency cycle prevented completing {}/{} "
          "receives.\n",
          completed, total_receives);
    }
  }

  reset_receives();
  reap_sends();
  CommunicationReceiveIndex = 0;
  CommunicationReceiveCurrentDependsOn = COMMUNICATION_NO_DEPENDENCE;
  CommunicationDirection = COMMUNICATION_SEND_RECEIVE;
#endif  // USE_MPI

  return SUCCESS;
}

}  // namespace enzo::mpi
