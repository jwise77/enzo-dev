/***********************************************************************
/
/  DYNAMIC MPI-3 EXCHANGE CONTEXT IMPLEMENTATION
/
************************************************************************/

#include "mpi/EnzoMpiExchange.h"

#include <algorithm>
#include <unordered_map>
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
#include "lb/EnzoLBTimer.h"
#include "lb/EnzoTopology.h"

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

constexpr std::size_t kMinSendReapInterval = 64;

#ifdef USE_MPI
// Disjoint-Set Union (DSU) conflict-free parallel receive bucket scheduler.
//
// Each parallel-safe receive callback writes to up to three shared objects:
//   1. `grid_one` (always treated as writable),
//   2. `grid_two` (writable unless `g2_readonly` is true), and
//   3. `&SubgridFluxesEstimate[flux_parent_igrid]` (when `flux_parent_igrid >= 0`).
//
// Unioning the writable object keys touched by each ready callback partitions
// `par_batch` in O(M * alpha(M)) time into connected components (`buckets`) whose
// write sets are pairwise disjoint. This avoids O(M^2) greedy wave rescanning
// when thousands of fine grids deposit into shared coarse grids. Sorting
// `bucket_order` descending by bucket size schedules long serial chains first
// under OpenMP `schedule(dynamic, 1)`, while `ScopedNestedGuard` prevents nested
// OpenMP oversubscription and `ParallelExceptionGuard` keeps C++ exceptions from
// escaping the parallel region.
struct ConflictFreeReceiveBuckets {
  std::unordered_map<const void *, int> key_to_id;
  std::vector<int> dsu_parent;
  std::vector<int> item_rep_key;
  std::vector<int> root_to_bucket;
  std::vector<std::vector<int>> buckets;
  std::vector<int> bucket_order;

  // Iterative Disjoint-Set Union root lookup with full path compression over
  // dsu_parent (non-recursive to avoid stack growth on long chains).
  int dsu_find(int x) noexcept {
    int r = x;
    while (dsu_parent[static_cast<std::size_t>(r)] != r) {
      r = dsu_parent[static_cast<std::size_t>(r)];
    }
    while (dsu_parent[static_cast<std::size_t>(x)] != r) {
      const int nxt = dsu_parent[static_cast<std::size_t>(x)];
      dsu_parent[static_cast<std::size_t>(x)] = r;
      x = nxt;
    }
    return r;
  }

  void dsu_union(int a, int b) noexcept {
    a = dsu_find(a);
    b = dsu_find(b);
    if (a != b) {
      dsu_parent[static_cast<std::size_t>(b)] = a;
    }
  }

  int intern_key(const void *ptr) {
    auto [it, inserted] = key_to_id.emplace(ptr, static_cast<int>(dsu_parent.size()));
    if (inserted) {
      dsu_parent.push_back(it->second);
    }
    return it->second;
  }

  // Partitions par_batch into pairwise write-disjoint buckets by unioning each
  // callback's writable keys (grid_one, grid_two unless g2_readonly, and
  // &SubgridFluxesEstimate[flux_parent_igrid]), then sorts bucket_order by
  // descending bucket size for dynamic OpenMP scheduling. Caller must keep
  // SubgridFluxesEstimate valid for the duration of the wave.
  template <typename ReceiveVec>
  void build(const std::vector<int> &par_batch, const ReceiveVec &receives,
             fluxes **SubgridFluxesEstimate[]) {
    key_to_id.clear();
    dsu_parent.clear();
    buckets.clear();
    bucket_order.clear();
    item_rep_key.resize(par_batch.size());

    // Phase 1: Intern and union writable object keys for each ready receive;
    // items touching no keyed object retain rep == -1.
    for (std::size_t bi = 0; bi < par_batch.size(); ++bi) {
      const int ridx = par_batch[bi];
      const ReceiveMeta &m = receives[static_cast<std::size_t>(ridx)].meta;
      const void *g1 = m.grid_one;
      const void *g2 = m.g2_readonly ? nullptr : m.grid_two;
      const void *flux_key =
          (m.flux_parent_igrid >= 0 && SubgridFluxesEstimate != nullptr)
              ? static_cast<const void *>(&SubgridFluxesEstimate[m.flux_parent_igrid])
              : nullptr;
      int rep = -1;
      if (g1 != nullptr) {
        rep = intern_key(g1);
      }
      if (g2 != nullptr) {
        const int k2 = intern_key(g2);
        if (rep < 0) {
          rep = k2;
        } else {
          dsu_union(rep, k2);
        }
      }
      if (flux_key != nullptr) {
        const int k3 = intern_key(flux_key);
        if (rep < 0) {
          rep = k3;
        } else {
          dsu_union(rep, k3);
        }
      }
      item_rep_key[bi] = rep;
    }

    // Phase 2: Assign dense bucket IDs per DSU root; unkeyed items (rep < 0)
    // become independent singleton buckets.
    root_to_bucket.assign(dsu_parent.size(), -1);
    for (std::size_t bi = 0; bi < par_batch.size(); ++bi) {
      const int ridx = par_batch[bi];
      const int rep = item_rep_key[bi];
      if (rep < 0) {
        buckets.emplace_back(1, ridx);
      } else {
        const int root = dsu_find(rep);
        int &bidx = root_to_bucket[static_cast<std::size_t>(root)];
        if (bidx < 0) {
          bidx = static_cast<int>(buckets.size());
          buckets.emplace_back();
        }
        buckets[static_cast<std::size_t>(bidx)].push_back(ridx);
      }
    }

    // Phase 3: Sort bucket indices descending by cardinality so schedule(dynamic, 1)
    // dispatches the longest serial chains first.
    const int nbuckets = static_cast<int>(buckets.size());
    if (nbuckets > 1) {
      bucket_order.resize(static_cast<std::size_t>(nbuckets));
      for (int bi = 0; bi < nbuckets; ++bi) {
        bucket_order[static_cast<std::size_t>(bi)] = bi;
      }
      std::sort(bucket_order.begin(), bucket_order.end(), [&](int a, int b) {
        return buckets[static_cast<std::size_t>(a)].size() >
               buckets[static_cast<std::size_t>(b)].size();
      });
    }
  }
};
#endif  // USE_MPI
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

// Clears all queued receives, matched probes, and staged metadata and resets
// legacy CommunicationReceiveIndex/DependsOn globals. Leaves active sends intact.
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

// Registers an already-posted MPI_Request (or MPI_REQUEST_NULL if immediately
// ready) with its owning SendRecvSlab, clears self-dependency, updates
// CommunicationReceiveIndex, and returns the assigned slot index.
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

// Consumes metadata saved by stage_receive_meta and registers it via
// post_receive. depends_on_override != -2 replaces meta.depends_on (-2 keeps
// the staged value because -1 means COMMUNICATION_NO_DEPENDENCE).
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

// Reserves a placeholder receive slot (MPI_REQUEST_NULL, done = false) and
// queues a PendingMprobe entry for dynamic-size MPI_Improbe/MPI_Imrecv
// matching. Pre-reserving keeps callers' depends_on slot indices stable across
// mixed static and dynamic receives. Returns the reserved slot index.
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

// Sweeps unmatched PendingMprobe entries with MPI_Improbe and posts MPI_Imrecv
// into freshly pooled host slabs sized to each matched message, returning the
// count matched during this call. Fails via ENZO_FAIL on MPI error.
int ExchangeContext::poll_mprobes() {
  if (mprobes_.empty()) {
    return 0;
  }
  int matched_now = 0;
  // Preserve strict per-(source, tag) FIFO ordering by only probing the earliest
  // unmatched entry for each (source, tag) pair.
  std::unordered_set<std::uint64_t> blocked_pairs;
  for (PendingMprobe &pm : mprobes_) {
    if (pm.matched) {
      continue;
    }
    const std::uint64_t key =
        (static_cast<std::uint64_t>(static_cast<std::uint32_t>(pm.source)) << 32) |
        static_cast<std::uint64_t>(static_cast<std::uint32_t>(pm.tag));
    if (blocked_pairs.find(key) != blocked_pairs.end()) {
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
      // Allocate an exact-sized pooled host slab, bind the MPI_Imrecv request
      // to the pre-reserved recv_slot, and record unmatched keys to block reordering.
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
      blocked_pairs.insert(key);
    }
  }
  return matched_now;
}

// Returns an active send slot to free_send_slots_ in O(1) via swap-and-pop on
// active_send_slots_, updates the swapped slot's active_pos, resets the owning
// slab/request/tag, and decrements active_send_count_. No-op if inactive.
void ExchangeContext::release_send_slot(int slot) noexcept {
  PendingSend &ps = sends_[static_cast<std::size_t>(slot)];
  if (!ps.active) {
    return;
  }
  if (ps.active_pos >= 0 && static_cast<std::size_t>(ps.active_pos) < active_send_slots_.size()) {
    const int pos = ps.active_pos;
    const int back_slot = active_send_slots_.back();
    active_send_slots_[static_cast<std::size_t>(pos)] = back_slot;
    sends_[static_cast<std::size_t>(back_slot)].active_pos = pos;
    active_send_slots_.pop_back();
  }
  ps.active_pos = -1;
  ps.slab.reset();
  ps.req = MPI_REQUEST_NULL;
  ps.tag = 0;
  ps.active = false;
  free_send_slots_.push_back(slot);
  if (active_send_count_ > 0) {
    active_send_count_--;
  }
}

// Gathers active send MPI_Request handles and matching slot indices into the
// reusable scratch buffers test_reqs_ and test_slots_.
void ExchangeContext::collect_active_send_reqs() {
  test_reqs_.clear();
  test_slots_.clear();
  test_reqs_.reserve(active_send_slots_.size());
  test_slots_.reserve(active_send_slots_.size());
  for (int slot : active_send_slots_) {
    const PendingSend &ps = sends_[static_cast<std::size_t>(slot)];
    if (ps.active) {
      test_reqs_.push_back(ps.req);
      test_slots_.push_back(slot);
    }
  }
}

// Polls all active sends with non-blocking MPI_Testsome and releases completed
// slots and their owning slabs back to the free list and memory pool. Fails via
// ENZO_FAIL on MPI error.
void ExchangeContext::reap_sends() {
  if (active_send_count_ == 0) {
    return;
  }
  collect_active_send_reqs();
  if (test_reqs_.empty()) {
    return;
  }
  const int nact = static_cast<int>(test_reqs_.size());
  if (done_indices_.size() < static_cast<std::size_t>(nact)) {
    done_indices_.resize(static_cast<std::size_t>(nact));
  }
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

// Scans send slots to cancel and wait out active sends carrying tag, while
// opportunistically reaping already-completed sends with other tags. Reads the
// stored ps.tag before MPI_Test so Status.MPI_TAG is never read uninitialized.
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

// Blocks in MPI_Waitall until all remaining active sends finish (recorded under
// COMM_MPI_WAITALL when lb5diag is active) and releases their slots and slabs.
void ExchangeContext::drain_all_sends() {
  while (active_send_count_ > 0) {
    collect_active_send_reqs();
    if (test_reqs_.empty()) {
      break;
    }
    const int nact = static_cast<int>(test_reqs_.size());
    int rc = MPI_SUCCESS;
    {
      enzo::lb5diag::ScopedCommTimer diag_timer(enzo::lb5diag::COMM_MPI_WAITALL);
      rc = MPI_Waitall(nact, test_reqs_.data(), MPI_STATUSES_IGNORE);
    }
    if (rc != MPI_SUCCESS) {
      ENZO_FAIL("ExchangeContext::drain_all_sends: MPI_Waitall failed.\n");
    }
    for (int slot : test_slots_) {
      release_send_slot(slot);
    }
  }
}

// Posts an MPI_Isend from an owning SendRecvSlab stored in a recycled slot,
// triggering amortized reap_sends() every max(kMinSendReapInterval, active/2)
// calls and recording lb5diag byte counts when enabled. Rolls back the slot
// and fails via ENZO_FAIL if MPI_Isend returns an error.
int ExchangeContext::post_send(SendRecvSlab slab, int count, MPI_Datatype type, int dest, int tag,
                               MPI_Comm comm) {
  ++send_call_count_;
  if (send_call_count_ >= next_reap_send_call_) {
    reap_sends();
    next_reap_send_call_ =
        send_call_count_ + std::max(kMinSendReapInterval, active_send_count_ / 2);
  }

  int slot = -1;
  if (!free_send_slots_.empty()) {
    slot = free_send_slots_.back();
    free_send_slots_.pop_back();
  } else {
    slot = static_cast<int>(sends_.size());
    sends_.emplace_back();
  }

  // Populate the slot with explicit tag metadata (used by cancel_sends_by_tag),
  // launch MPI_Isend, and roll back ownership on error.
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
  ps.active_pos = static_cast<int>(active_send_slots_.size());
  active_send_slots_.push_back(slot);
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

// Drains all posted static receives and dynamic matched-probe receives until
// completion, dispatching callbacks in dependency order and reaping finished
// sends.
//
// Scheduling & Data Structures:
//   Uses an O(N) singly linked dependency graph (dep_head/dep_next), a compact
//   swap-and-pop live_reqs array for MPI_Waitsome/MPI_Testsome, and write-set
//   DSU coloring (ConflictFreeReceiveBuckets) to execute parallel-safe ready
//   callbacks in conflict-free OpenMP waves (serialized when gpu_active() or
//   single-threaded).
//
// Algorithm Steps:
//   Step 1: Verify no orphaned staged_meta_, index unmatched mprobes, build the
//           O(N) dependency graph, and seed already-arrived slots.
//   Step 2: Poll unmatched mprobes and advance live_reqs (MPI_Waitsome only
//           when ready queues are empty and no mprobes remain unmatched;
//           otherwise non-blocking MPI_Testsome to avoid stalling mprobes and
//           to coalesce fuller parallel buckets).
//   Step 3: Log MPI errors, enqueue newly arrived slots, compact live_reqs via
//           descending swap-and-pop, and reap completed sends amortized.
//   Step 4: Drain ready_serial callbacks serially (Step 4a), then dispatch
//           ready_parallel callbacks through ConflictFreeReceiveBuckets (Step
//           4b) under ScopedNestedGuard and ParallelExceptionGuard.
//   Step 5: Detect dependency cycles if stalled, reset receive state, and reap
//           remaining completed sends.
//
// MPI / OpenMP / GPU Invariants:
//   Thread-local g_cur_recv_* state isolates active buffers across OpenMP
//   threads; CommunicationReceiveIndex is mutated only on serial paths; C++
//   exceptions are captured and rethrown outside the OpenMP region; returns
//   SUCCESS immediately when USE_MPI is disabled.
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

  // Step 1: Track which receive slots are backed by an unmatched mprobe.
  std::vector<std::uint8_t> is_unmatched_mprobe(static_cast<std::size_t>(total_receives), 0);
  int unmatched_mprobes = 0;
  for (const PendingMprobe &pm : mprobes_) {
    if (!pm.matched) {
      is_unmatched_mprobe[static_cast<std::size_t>(pm.recv_slot)] = 1;
      unmatched_mprobes++;
    }
  }

  // O(N) dependency adjacency list + compact live request array so neither MPI_Waitsome
  // nor dependency unblocking ever performs an O(total_receives) scan per wakeup!
  std::vector<int> dep_head(static_cast<std::size_t>(total_receives), -1);
  std::vector<int> dep_next(static_cast<std::size_t>(total_receives), -1);
  std::vector<std::uint8_t> arrived(static_cast<std::size_t>(total_receives), 0);
  std::vector<std::uint8_t> enqueued(static_cast<std::size_t>(total_receives), 0);
  std::vector<MPI_Request> live_reqs;
  std::vector<int> live_slots;
  live_reqs.reserve(static_cast<std::size_t>(total_receives));
  live_slots.reserve(static_cast<std::size_t>(total_receives));

  std::vector<int> ready_serial;
  std::vector<int> ready_parallel;
  const bool allow_parallel = (enzo_omp::max_threads() > 1 && !enzo::target::gpu_active());

  // Enqueue into ready_serial or ready_parallel once arrived and dependency-free;
  // gpu_active() forces serial callback execution.
  auto try_enqueue_ready = [&](int idx) {
    const std::size_t u = static_cast<std::size_t>(idx);
    if (enqueued[u] || receives_[u].done || !arrived[u]) {
      return;
    }
    const int dep = receives_[u].meta.depends_on;
    if (dep != COMMUNICATION_NO_DEPENDENCE && dep >= 0 && dep < total_receives && dep != idx &&
        !receives_[static_cast<std::size_t>(dep)].done) {
      return;
    }
    enqueued[u] = 1;
    if (!allow_parallel || !receives_[u].meta.parallel_safe) {
      ready_serial.push_back(idx);
    } else {
      ready_parallel.push_back(idx);
    }
  };

  // Populate dep_head/dep_next child lists, register live MPI requests, and
  // mark MPI_REQUEST_NULL non-mprobe slots immediately arrived.
  int completed = 0;
  for (int idx = 0; idx < total_receives; ++idx) {
    const std::size_t u = static_cast<std::size_t>(idx);
    const int dep = receives_[u].meta.depends_on;
    if (dep != COMMUNICATION_NO_DEPENDENCE && dep >= 0 && dep < total_receives && dep != idx) {
      dep_next[u] = dep_head[static_cast<std::size_t>(dep)];
      dep_head[static_cast<std::size_t>(dep)] = idx;
    }
    if (receives_[u].done) {
      completed++;
      continue;
    }
    if (!is_unmatched_mprobe[u]) {
      if (recv_reqs_[u] != MPI_REQUEST_NULL) {
        live_reqs.push_back(recv_reqs_[u]);
        live_slots.push_back(idx);
      } else {
        arrived[u] = 1;
      }
    }
  }
  for (int idx = 0; idx < total_receives; ++idx) {
    if (arrived[static_cast<std::size_t>(idx)]) {
      try_enqueue_ready(idx);
    }
  }

  done_indices_.resize(static_cast<std::size_t>(total_receives));
  done_statuses_.resize(static_cast<std::size_t>(total_receives));

  ConflictFreeReceiveBuckets par_buckets;

  bool no_error_so_far = true;
  std::size_t completed_since_reap = 0;

  // Bind thread-local g_cur_recv_* state for one callback and time >= 64 KiB
  // staging under LoadBalancing == 5, clearing pointers before returning.
  auto run_slot = [&](int idx, bool update_global_idx) -> int {
    PendingReceive &pr = receives_[static_cast<std::size_t>(idx)];
    const std::size_t nbytes = pr.slab.bytes();
    enzo::lb::ScopedCallbackTimer stage_timer(
        LoadBalancing == 5 && nbytes >= 65536u,
        [nbytes](double dt) noexcept { enzo::topo::RecordLocalStagingSample(nbytes, dt); });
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
    if (rc == FAIL) {
      stage_timer.cancel();
    }
    return rc;
  };

  // Release the finished slot slab/callback and enqueue unblocked dependents.
  auto complete_slot_and_unblock = [&](int idx) {
    finish_receive_slot(idx);
    completed++;
    completed_since_reap++;
    for (int child = dep_head[static_cast<std::size_t>(idx)]; child != -1;
         child = dep_next[static_cast<std::size_t>(child)]) {
      try_enqueue_ready(child);
    }
  };

  while (completed < total_receives) {
    // Step 2: Poll unmatched matched-probe receives when present.
    if (unmatched_mprobes > 0) {
      const int newly_matched = poll_mprobes();
      if (newly_matched > 0) {
        for (const PendingMprobe &pm : mprobes_) {
          const int slot = pm.recv_slot;
          const std::size_t u = static_cast<std::size_t>(slot);
          if (pm.matched && is_unmatched_mprobe[u]) {
            is_unmatched_mprobe[u] = 0;
            unmatched_mprobes--;
            if (recv_reqs_[u] != MPI_REQUEST_NULL) {
              live_reqs.push_back(recv_reqs_[u]);
              live_slots.push_back(slot);
            } else {
              arrived[u] = 1;
              try_enqueue_ready(slot);
            }
          }
        }
      }
    }

    // Use blocking MPI_Waitsome only when nothing is ready and no mprobes stay
    // unmatched; unmatched mprobes require non-blocking MPI_Testsome to poll.
    int n_complete = 0;
    const bool has_live_req = !live_reqs.empty();
    if (has_live_req && ready_serial.empty() && ready_parallel.empty()) {
      const int n_live = static_cast<int>(live_reqs.size());
      if (done_indices_.size() < static_cast<std::size_t>(n_live)) {
        done_indices_.resize(static_cast<std::size_t>(n_live));
      }
      if (done_statuses_.size() < static_cast<std::size_t>(n_live)) {
        done_statuses_.resize(static_cast<std::size_t>(n_live));
      }
      const double t1 = ReturnWallTime();
      if (unmatched_mprobes > 0) {
        MPI_Testsome(n_live, live_reqs.data(), &n_complete, done_indices_.data(),
                     done_statuses_.data());
      } else {
        MPI_Waitsome(n_live, live_reqs.data(), &n_complete, done_indices_.data(),
                     done_statuses_.data());
      }
      CommunicationTime += ReturnWallTime() - t1;
    } else if (has_live_req) {
      // Non-blocking drain of any already-arrived requests to build fuller parallel buckets.
      const int n_live = static_cast<int>(live_reqs.size());
      if (done_indices_.size() < static_cast<std::size_t>(n_live)) {
        done_indices_.resize(static_cast<std::size_t>(n_live));
      }
      if (done_statuses_.size() < static_cast<std::size_t>(n_live)) {
        done_statuses_.resize(static_cast<std::size_t>(n_live));
      }
      const double t1 = ReturnWallTime();
      MPI_Testsome(n_live, live_reqs.data(), &n_complete, done_indices_.data(),
                   done_statuses_.data());
      CommunicationTime += ReturnWallTime() - t1;
    }

    // Step 3: Process completed requests, compact live_reqs, and reap sends.
    if (n_complete != MPI_UNDEFINED && n_complete > 0) {
      for (int k = 0; k < n_complete; ++k) {
        const int live_idx = done_indices_[static_cast<std::size_t>(k)];
        const int slot = live_slots[static_cast<std::size_t>(live_idx)];
        if (done_statuses_[static_cast<std::size_t>(k)].MPI_ERROR != 0) {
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
        recv_reqs_[static_cast<std::size_t>(slot)] = MPI_REQUEST_NULL;
        arrived[static_cast<std::size_t>(slot)] = 1;
        try_enqueue_ready(slot);
      }

      // Compact live_reqs / live_slots in O(n_complete) via descending swap-and-pop.
      if (n_complete > 1) {
        std::sort(done_indices_.begin(), done_indices_.begin() + n_complete);
      }
      for (int k = n_complete - 1; k >= 0; --k) {
        const std::size_t pos =
            static_cast<std::size_t>(done_indices_[static_cast<std::size_t>(k)]);
        const std::size_t back = live_reqs.size() - 1;
        if (pos != back) {
          live_reqs[pos] = live_reqs[back];
          live_slots[pos] = live_slots[back];
        }
        live_reqs.pop_back();
        live_slots.pop_back();
      }
    }

    if (active_send_count_ > 0 &&
        (live_reqs.empty() ||
         completed_since_reap >= std::max(kMinSendReapInterval, active_send_count_ / 2))) {
      reap_sends();
      completed_since_reap = 0;
    }

    bool any_progress = false;
    while (!ready_serial.empty() || !ready_parallel.empty()) {
      any_progress = true;

      // Step 4a: Drain serial-only ready receives (safe to update global index).
      if (!ready_serial.empty()) {
        std::vector<int> ser_batch;
        ser_batch.swap(ready_serial);
        for (int idx : ser_batch) {
          const int ctype = receives_[static_cast<std::size_t>(idx)].meta.call_type;
          if (run_slot(idx, /*update_global_idx=*/true) == FAIL) {
            ENZO_VFAIL("Error in ExchangeContext handler, method {}\n", ctype)
          }
          complete_slot_and_unblock(idx);
        }
      }

      // Step 4b: Drain parallel-safe ready receives via ConflictFreeReceiveBuckets
      // (see file-local header comment for DSU write-set invariant).
      if (!ready_parallel.empty()) {
        std::vector<int> par_batch;
        par_batch.swap(ready_parallel);
        par_buckets.build(par_batch, receives_, SubgridFluxesEstimate);

        const int nbuckets = static_cast<int>(par_buckets.buckets.size());
        if (nbuckets == 1) {
          for (int ridx : par_buckets.buckets[0]) {
            const int ctype = receives_[static_cast<std::size_t>(ridx)].meta.call_type;
            if (run_slot(ridx, /*update_global_idx=*/true) == FAIL) {
              ENZO_VFAIL("Error in ExchangeContext handler, method {}\n", ctype)
            }
            complete_slot_and_unblock(ridx);
          }
        } else if (nbuckets > 1) {
          int failed_idx = -1;
          enzo_omp::ScopedNestedGuard recv_guard(nbuckets, 1);
          enzo_omp::ParallelExceptionGuard exc_guard;
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 1)
#endif
          for (int oi = 0; oi < nbuckets; ++oi) {
            const auto &bvec = par_buckets.buckets[static_cast<std::size_t>(
                par_buckets.bucket_order[static_cast<std::size_t>(oi)])];
            exc_guard.run([&]() -> int {
              for (int ridx : bvec) {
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
              }
              return SUCCESS;
            });
          }
          // Check captured OpenMP exceptions and report lowest failing ridx
          // deterministically before unblocking dependent children.
          if (exc_guard.check_or_rethrow() == FAIL || failed_idx >= 0) {
            if (failed_idx >= 0) {
              ENZO_VFAIL("Error in ExchangeContext handler, method {}\n",
                         receives_[static_cast<std::size_t>(failed_idx)].meta.call_type)
            }
            ENZO_FAIL("Error in ExchangeContext parallel receive wave.\n");
          }
          for (const auto &bvec : par_buckets.buckets) {
            for (int ridx : bvec) {
              complete_slot_and_unblock(ridx);
            }
          }
        }
      }
    }

    // Step 5: Fail if a dependency cycle stalls progress with no pending MPI work.
    if (live_reqs.empty() && unmatched_mprobes == 0 && !any_progress &&
        completed < total_receives) {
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
