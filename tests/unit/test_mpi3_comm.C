/***********************************************************************
/
/  UNIT & MULTI-RANK MPI TEST SUITE: PR 3 MPI-3 COMMUNICATION SUBSYSTEM
/
/  Covers:
/    1. Topology (world/node_comm/node_leader_comm) & thread-safe MPI
/       datatype registry
/    2. ExchangeContext: >200k-message send arena stress (no ceiling, no
/       LastActiveIndex leak), typed deleter, cancel_sends_by_tag (no
/       uninitialized Status.MPI_TAG read), matched-probe per-(source, tag)
/       FIFO ordering, and deterministic OpenMP conflict-free waves
/    3. Async collectives (AsyncReduction, AsyncBcast, AsyncAllgather,
/       AsyncBarrier) + chunked large-count transfer verification
/    4. SparseExchangeNBX (nbx vs alltoall exact parity, empty ranks,
/       single-sender fanout, multi-chunk transfers)
/    5. NeighborhoodGraphPlan & EnzoVector 1/2/4-rank periodic parity
/       (including 2-rank periodic Nbors[d][0] == Nbors[d][1], self-
/       periodic faces, exchange/exchange_start/exchange_end/component)
/    6. PhotonAsyncSession 3-phase consensus edge cases: late arrivals,
/       1->4 fanout cascades, pause/merge quiescence, non-adaptive
/       carryover termination, error propagation, and bulk-sync parity
/
************************************************************************/

#ifdef USE_MPI
#include <mpi.h>
#endif

#include <atomic>
#include <cassert>
#include <cmath>
#include <cstring>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <map>
#include <unistd.h>
#include <vector>

#define DEFINE_STORAGE
#include "EnzoTiming.h"
#include "ErrorExceptions.h"
#include "performance.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "units.h"
#include "flowdefs.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "region.h"
#include "TopGridData.h"
#include "Hierarchy.h"
#include "LevelHierarchy.h"
#include "CosmologyParameters.h"
#include "Star.h"
#include "StarParticleData.h"
#include "communication.h"
#include "CommunicationUtilities.h"
#include "EventHooks.h"
#include "DebugTools.h"
#undef DEFINE_STORAGE
#undef EXTERN
#include "EnzoVector.h"
#include "mpi/EnzoMpi.h"
#include "mpi/EnzoMpiExchange.h"
#include "mpi/EnzoMpiCollectives.h"
#include "mpi/EnzoMpiFOF.h"
#include "mpi/EnzoMpiSparseNBX.h"
#include "mpi/EnzoMpiNeighborhood.h"
#include "mpi/EnzoMpiAsyncRT.h"
#include "particles/RankActiveParticleTable.h"

int CommunicationTranspose(region *FromRegion, int NumberOfFromRegions, region *ToRegion,
                           int NumberOfToRegions, int TransposeOrder);
void CommunicationTransposeResetCache() noexcept;
int CommunicationCombineGrids(HierarchyEntry *OldHierarchy, HierarchyEntry **NewHierarchyPointer,
                              FLOAT WriteTime, int RestartDump = FALSE);
int CommunicationReceiveHandler(fluxes **SubgridFluxesEstimate[] = NULL,
                                int NumberOfSubgrids[] = NULL, int FluxFlag = FALSE,
                                TopGridData *MetaData = NULL);
int CheckForStopNext(const TopGridData &MetaData, int Restart, int &Stop, int &StoppedByStopNext);
int PollFileDirectedOutputSignals(TopGridData *MetaData, int &WriteOutput, int &ExitEnzo,
                                  int &CheckpointDump);

void my_exit(int status) {
#ifdef USE_MPI
  int init = 0;
  MPI_Initialized(&init);
  if (init) {
    MPI_Abort(MPI_COMM_WORLD, status);
  }
#endif
  std::exit(status);
}

namespace {

int g_rank = 0;
int g_size = 1;
int g_failures = 0;

void check(bool cond, const char *msg) {
  if (!cond) {
    std::fprintf(stderr, "[P%d] FAIL: %s\n", g_rank, msg);
    g_failures++;
  }
}

struct DummyTypeA {
  std::int64_t id;
  double val;
};

struct DummyTypeB {
  int a, b, c;
};

#ifdef USE_MPI
std::atomic<int> g_typed_deleter_calls{0};

void count_typed_delete(void *p) {
  g_typed_deleter_calls.fetch_add(1, std::memory_order_relaxed);
  delete[] static_cast<std::int64_t *>(p);
}
#endif

// Test 1: Topology & thread-safe datatype registry
void test_topology_and_types() {
  auto &topo = enzo::mpi::Topology::instance();
  check(topo.initialized(), "Topology initialized");
  check(topo.world_rank() == g_rank, "Topology world_rank matches MPI");
  check(topo.world_size() == g_size, "Topology world_size matches MPI");
  check(topo.node_size() >= 1 && topo.node_rank() >= 0 && topo.node_rank() < topo.node_size(),
        "Topology node_rank in [0, node_size)");
  check(topo.num_nodes() >= 1 && topo.node_id() >= 0 && topo.node_id() < topo.num_nodes(),
        "Topology node_id in [0, num_nodes)");
  check(static_cast<int>(topo.node_global_ranks().size()) == topo.node_size(),
        "Topology node_global_ranks size matches node_size");

#ifdef USE_MPI
  MPI_Datatype t_a_ref = enzo::mpi::contiguous_type<DummyTypeA>();
  MPI_Datatype t_b_ref = enzo::mpi::contiguous_type<DummyTypeB>();
  bool ok = true;
#ifdef _OPENMP
#pragma omp parallel for reduction(&& : ok)
#endif
  for (int i = 0; i < 64; ++i) {
    const bool eq_a = (enzo::mpi::contiguous_type<DummyTypeA>() == t_a_ref);
    const bool eq_b = (enzo::mpi::contiguous_type<DummyTypeB>() == t_b_ref);
    ok = ok && eq_a && eq_b;
  }
  check(ok, "Thread-safe contiguous_type<T>() returns stable MPI_Datatype");
#endif
}

// Test 2: ExchangeContext (>200k sends, typed deleter, cancel_by_tag, mprobe FIFO, OpenMP waves)
void test_exchange_context() {
#ifdef USE_MPI
  auto &ctx = enzo::mpi::ExchangeContext::global();
  ctx.reset_receives();
  ctx.drain_all_sends();

  // 2a. >200,000-message send arena stress (proves 200k ceiling & LastActiveIndex leak are gone).
  if (g_size >= 2) {
    const int kNumMsgs = 205000;
    const int peer = (g_rank + 1) % g_size;
    const int src = (g_rank + g_size - 1) % g_size;
    const int kStressTag = 22100;
    const int kBatch = 1000;
    std::vector<int> recv_vals(static_cast<std::size_t>(kBatch), 0);
    std::vector<MPI_Request> rreqs(static_cast<std::size_t>(kBatch), MPI_REQUEST_NULL);

    g_typed_deleter_calls.store(0);
    int total_sent = 0;
    while (total_sent < kNumMsgs) {
      const int n = enzo::min(kBatch, kNumMsgs - total_sent);
      for (int i = 0; i < n; ++i) {
        MPI_Irecv(&recv_vals[static_cast<std::size_t>(i)], 1, MPI_INT, src, kStressTag,
                  MPI_COMM_WORLD, &rreqs[static_cast<std::size_t>(i)]);
      }
      for (int i = 0; i < n; ++i) {
        int *payload = new int[1];
        payload[0] = total_sent + i;
        ctx.post_send(enzo::mpi::SendRecvSlab::from_typed(payload, sizeof(int)), 1, MPI_INT, peer,
                      kStressTag, MPI_COMM_WORLD);
      }
      MPI_Waitall(n, rreqs.data(), MPI_STATUSES_IGNORE);
      for (int i = 0; i < n; ++i) {
        if (recv_vals[static_cast<std::size_t>(i)] != total_sent + i) {
          check(false, "ExchangeContext 205k stress payload mismatch");
          break;
        }
      }
      ctx.reap_sends();
      total_sent += n;
    }
    ctx.drain_all_sends();
    check(ctx.active_send_count() == 0, "ExchangeContext all 205k sends reaped cleanly");
    check(ctx.send_arena_capacity() < 50000,
          "ExchangeContext free-list reused slots instead of growing to 205k");

    // 2b. Typed custom deleter invocation + cancel_sends_by_tag (no uninitialized Status.MPI_TAG).
    g_typed_deleter_calls.store(0);
    std::int64_t *custom_buf = new std::int64_t[4]{1, 2, 3, 4};
    ctx.post_send(enzo::mpi::SendRecvSlab::from_raw(custom_buf, 32, count_typed_delete), 4,
                  MPI_INT64_T, peer, 22199, MPI_COMM_WORLD);
    ctx.cancel_sends_by_tag(22199);
    ctx.drain_all_sends();
    check(g_typed_deleter_calls.load() == 1,
          "ExchangeContext invoked custom typed deleter exactly once on cancel");
    MPI_Barrier(MPI_COMM_WORLD);

    // 2c. Matched-probe FIFO ordering for multiple variable-size messages from same source.
    const int kMprobeTag = 22205;
    std::vector<int> received_order;
    std::vector<int> received_sizes;
    int fake_g1 = 0;
    for (int m = 0; m < 4; ++m) {
      enzo::mpi::ReceiveMeta meta;
      meta.grid_one = &fake_g1;
      meta.depends_on = -1;
      meta.call_type = 22;
      meta.parallel_safe = false;
      meta.callback = [&received_order, &received_sizes](fluxes **[], int[], TopGridData *) -> int {
        const auto bytes = enzo::mpi::ExchangeContext::current_receive_bytes();
        const int *p =
            static_cast<const int *>(enzo::mpi::ExchangeContext::current_receive_buffer());
        const int cnt = static_cast<int>(bytes / sizeof(int));
        received_sizes.push_back(cnt);
        received_order.push_back(cnt > 0 ? p[0] : -1);
        return SUCCESS;
      };
      ctx.post_mprobe_receive(src, kMprobeTag, MPI_COMM_WORLD, std::move(meta));
    }
    for (int m = 0; m < 4; ++m) {
      const int cnt = 10 + m * 17;
      int *buf = new int[static_cast<std::size_t>(cnt)];
      for (int k = 0; k < cnt; ++k) {
        buf[k] = 1000 * m + k;
      }
      ctx.post_send(
          enzo::mpi::SendRecvSlab::from_typed(buf, static_cast<std::size_t>(cnt) * sizeof(int)),
          cnt, MPI_INT, peer, kMprobeTag, MPI_COMM_WORLD);
    }
    ctx.wait_and_process_all(nullptr, nullptr, nullptr);
    ctx.drain_all_sends();
    bool fifo_ok = (received_order.size() == 4);
    for (int m = 0; fifo_ok && m < 4; ++m) {
      fifo_ok = (received_order[static_cast<std::size_t>(m)] == 1000 * m) &&
                (received_sizes[static_cast<std::size_t>(m)] == 10 + m * 17);
    }
    check(fifo_ok, "ExchangeContext mprobe preserves strict per-(source,tag) FIFO order");

    // 2d. Conflict-free OpenMP wave determinism (disjoint + conflicting targets + depends_on).
    int target_a = 0, target_b = 0;
    std::vector<int> trace_a, trace_b;
    for (int i = 0; i < 4; ++i) {
      int *rb = new int[1]{0};
      MPI_Request rq = MPI_REQUEST_NULL;
      MPI_Irecv(rb, 1, MPI_INT, src, 22300 + i, MPI_COMM_WORLD, &rq);
      const bool on_a = (i < 3);
      std::vector<int> *tr = on_a ? &trace_a : &trace_b;
      int seq_id = i;
      enzo::mpi::ReceiveMeta meta;
      meta.grid_one = on_a ? &target_a : &target_b;
      meta.depends_on = (i == 2) ? 0 : -1;
      meta.call_type = 1;
      meta.parallel_safe = true;
      meta.callback = [tr, seq_id](fluxes **[], int[], TopGridData *) -> int {
        tr->push_back(seq_id);
        return SUCCESS;
      };
      ctx.post_receive(rq, enzo::mpi::SendRecvSlab::from_typed(rb, sizeof(int)), std::move(meta));
    }
    for (int i = 0; i < 4; ++i) {
      int *sb = new int[1]{i};
      ctx.post_send(enzo::mpi::SendRecvSlab::from_typed(sb, sizeof(int)), 1, MPI_INT, peer,
                    22300 + i, MPI_COMM_WORLD);
    }
    ctx.wait_and_process_all(nullptr, nullptr, nullptr);
    ctx.drain_all_sends();
    check(trace_a.size() == 3 && trace_b.size() == 1 && trace_a[0] == 0 && trace_a[1] == 1 &&
              trace_a[2] == 2 && trace_b[0] == 3,
          "ExchangeContext OpenMP conflict waves preserve strict target/depends_on order");
  }
#endif
}

// Test 3: Async collectives + chunked large-count transfer
void test_async_collectives_and_large_count() {
#ifdef USE_MPI
  // AsyncReduction
  std::int64_t loc_sum = static_cast<std::int64_t>(g_rank + 1);
  std::int64_t glob_sum = 0;
  enzo::mpi::AsyncReduction<std::int64_t> red;
  red.start_allreduce(&loc_sum, &glob_sum, 1, MPI_SUM, MPI_COMM_WORLD);
  red.wait();
  const std::int64_t expected_sum = static_cast<std::int64_t>(g_size) * (g_size + 1) / 2;
  check(glob_sum == expected_sum, "AsyncReduction MPI_Iallreduce sum matches");

  // AsyncBcast
  std::vector<int> bcast_buf(16, (g_rank == 0) ? 42 : 0);
  enzo::mpi::AsyncBcast<int> bcast;
  bcast.start(bcast_buf.data(), 16, 0, MPI_COMM_WORLD);
  bcast.wait();
  bool bcast_ok = true;
  for (int v : bcast_buf) {
    bcast_ok = bcast_ok && (v == 42);
  }
  check(bcast_ok, "AsyncBcast MPI_Ibcast matches");

  // AsyncAllgather
  int my_val = 100 + g_rank;
  std::vector<int> ag_buf(static_cast<std::size_t>(g_size), -1);
  enzo::mpi::AsyncAllgather<int> ag;
  ag.start(&my_val, 1, ag_buf.data(), MPI_COMM_WORLD);
  ag.wait();
  bool ag_ok = true;
  for (int r = 0; r < g_size; ++r) {
    ag_ok = ag_ok && (ag_buf[static_cast<std::size_t>(r)] == 100 + r);
  }
  check(ag_ok, "AsyncAllgather MPI_Iallgather matches");

  // AsyncBarrier
  enzo::mpi::AsyncBarrier bar;
  bar.start(MPI_COMM_WORLD);
  bar.wait();

  // Chunked large-count helpers using small test chunk_limit=17.
  const std::size_t N = 100;
  std::vector<double> bbuf(N, 0.0);
  if (g_rank == 0) {
    for (std::size_t i = 0; i < N; ++i) {
      bbuf[i] = static_cast<double>(i) * 1.5 + 0.25;
    }
  }
  enzo::mpi::bcast_large(bbuf.data(), N, MPI_DOUBLE, 0, MPI_COMM_WORLD, /*chunk_limit=*/17);
  bool large_ok = true;
  for (std::size_t i = 0; i < N; ++i) {
    if (bbuf[i] != static_cast<double>(i) * 1.5 + 0.25) {
      large_ok = false;
      break;
    }
  }
  check(large_ok, "bcast_large multi-chunk transfer exact");

  if (g_size >= 2) {
    const int peer = (g_rank + 1) % g_size;
    const int src = (g_rank + g_size - 1) % g_size;
    std::vector<int> sbuf(N), rbuf(N, -1);
    for (std::size_t i = 0; i < N; ++i) {
      sbuf[i] = g_rank * 1000 + static_cast<int>(i);
    }
    std::vector<MPI_Request> reqs;
    enzo::mpi::irecv_large(rbuf.data(), N, MPI_INT, src, 22400, MPI_COMM_WORLD, reqs, 17);
    enzo::mpi::isend_large(sbuf.data(), N, MPI_INT, peer, 22400, MPI_COMM_WORLD, reqs, 17);
    MPI_Waitall(static_cast<int>(reqs.size()), reqs.data(), MPI_STATUSES_IGNORE);
    bool p2p_ok = true;
    for (std::size_t i = 0; i < N; ++i) {
      if (rbuf[i] != src * 1000 + static_cast<int>(i)) {
        p2p_ok = false;
        break;
      }
    }
    check(p2p_ok, "isend_large/irecv_large multi-chunk transfer exact");
  }
#endif
}

// Test 4: SparseExchangeNBX vs alltoall exact parity
void test_sparse_nbx() {
#ifdef USE_MPI
  if (g_size < 2) {
    return;
  }
  // Asymmetric sparse pattern: rank 0 fans out to all others; last rank sends nothing.
  std::map<int, std::vector<std::int64_t>> sends;
  if (g_rank == 0) {
    for (int dst = 1; dst < g_size; ++dst) {
      const std::size_t cnt = static_cast<std::size_t>(50 + dst * 33);
      auto &v = sends[dst];
      for (std::size_t k = 0; k < cnt; ++k) {
        v.push_back(static_cast<std::int64_t>(dst * 10000 + static_cast<int>(k)));
      }
    }
  } else if (g_rank < g_size - 1) {
    sends[0].push_back(static_cast<std::int64_t>(g_rank * 777));
    sends[0].push_back(static_cast<std::int64_t>(g_rank * 777 + 1));
  }

  std::map<int, std::vector<std::int64_t>> got_nbx, got_a2a;
  enzo::mpi::SparseExchangeNBX<std::int64_t>(
      sends, 22500, MPI_COMM_WORLD,
      [&](int src, const std::int64_t *d, std::size_t n) {
        got_nbx[src].insert(got_nbx[src].end(), d, d + n);
      },
      /*chunk_limit=*/19, /*force_mode=*/1);
  enzo::mpi::SparseExchangeNBX<std::int64_t>(
      sends, 22501, MPI_COMM_WORLD,
      [&](int src, const std::int64_t *d, std::size_t n) {
        got_a2a[src].insert(got_a2a[src].end(), d, d + n);
      },
      /*chunk_limit=*/19, /*force_mode=*/0);
  check(got_nbx == got_a2a, "SparseExchangeNBX matches alltoall fallback identically");

  // Back-to-back NBX epochs reusing the identical tag under asymmetric 1-way
  // traffic (exercises epoch-alternating duplicate communicators so early
  // Ibarrier finishers cannot have epoch e+1 Issends matched in epoch e).
  MPI_Comm sub_comm = MPI_COMM_NULL;
  MPI_Comm_dup(MPI_COMM_WORLD, &sub_comm);
  bool epochs_ok = true;
  for (int ep = 0; ep < 32; ++ep) {
    std::map<int, std::vector<std::int64_t>> ep_sends;
    if (g_rank == g_size - 1) {
      ep_sends[0].push_back(static_cast<std::int64_t>(1000 + ep));
    }
    std::vector<std::int64_t> ep_recvd;
    enzo::mpi::SparseExchangeNBX<std::int64_t>(
        ep_sends, 22500, sub_comm,
        [&](int src, const std::int64_t *d, std::size_t n) {
          if (src != g_size - 1) {
            epochs_ok = false;
          }
          ep_recvd.insert(ep_recvd.end(), d, d + n);
        },
        /*chunk_limit=*/19, /*force_mode=*/1);
    if (g_rank == 0) {
      if (ep_recvd.size() != 1 || ep_recvd[0] != static_cast<std::int64_t>(1000 + ep)) {
        epochs_ok = false;
      }
    } else if (!ep_recvd.empty()) {
      epochs_ok = false;
    }
  }
  MPI_Comm_free(&sub_comm);
  check(epochs_ok, "SparseExchangeNBX back-to-back same-tag epochs stay strictly isolated");
#endif
}

// Test 5: NeighborhoodGraphPlan & EnzoVector 1/2/4-rank periodic parity
void test_enzo_vector_periodic() {
  const int nx = 6, ny = 5, nz = 4;
  const int ng = 2;
  const int nsp = 2;
#ifdef USE_MPI
  const int proc_null = MPI_PROC_NULL;
#else
  const int proc_null = -3;
#endif
  // Decompose along x0 with periodic BCs (covers 1-rank self, 2-rank Nbors[0][0]==Nbors[0][1],
  // and 4-rank distinct x0 neighbors, plus self-periodic y/z).
  const int left_x = (g_rank + g_size - 1) % g_size;
  const int right_x = (g_rank + 1) % g_size;
  const int gx = nx * g_size;

  EnzoVector vec(nx, ny, nz, ng, ng, ng, ng, ng, ng, nsp, left_x, right_x, g_rank, g_rank, g_rank,
                 g_rank);
  const int lx = nx + 2 * ng;
  const int ly = ny + 2 * ng;
  const int lz = nz + 2 * ng;

  auto expected_val = [&](int gi, int gj, int gk, int sp) -> Real {
    const int wi = ((gi % gx) + gx) % gx;
    const int wj = ((gj % ny) + ny) % ny;
    const int wk = ((gk % nz) + nz) % nz;
    return static_cast<Real>(sp * 100000 + wk * 10000 + wj * 100 + wi);
  };

  auto fill_interior = [&]() {
    for (int s = 0; s < nsp; ++s) {
      Real *d = vec.GetData(s);
      for (int k = 0; k < lz; ++k) {
        for (int j = 0; j < ly; ++j) {
          for (int i = 0; i < lx; ++i) {
            const bool inside =
                (i >= ng && i < ng + nx && j >= ng && j < ng + ny && k >= ng && k < ng + nz);
            d[(k * ly + j) * lx + i] =
                inside ? expected_val(g_rank * nx + (i - ng), j - ng, k - ng, s) : Real(-999);
          }
        }
      }
    }
  };

  // Full-vector exchange()
  fill_interior();
  vec.exchange();
  bool full_ok = true;
  for (int s = 0; s < nsp; ++s) {
    for (int k = ng; k < ng + nz; ++k) {
      for (int j = ng; j < ng + ny; ++j) {
        for (int i = 0; i < lx; ++i) {
          if (vec(i, j, k, s) != expected_val(g_rank * nx + (i - ng), j - ng, k - ng, s)) {
            full_ok = false;
          }
        }
      }
    }
    // Check y/z self-periodic faces (simultaneous pack-before-unpack fills the 6 faces).
    for (int k = ng; k < ng + nz; ++k) {
      for (int j = 0; j < ly; ++j) {
        for (int i = ng; i < ng + nx; ++i) {
          if (vec(i, j, k, s) != expected_val(g_rank * nx + (i - ng), j - ng, k - ng, s)) {
            full_ok = false;
          }
        }
      }
    }
    for (int k = 0; k < lz; ++k) {
      for (int j = ng; j < ng + ny; ++j) {
        for (int i = ng; i < ng + nx; ++i) {
          if (vec(i, j, k, s) != expected_val(g_rank * nx + (i - ng), j - ng, k - ng, s)) {
            full_ok = false;
          }
        }
      }
    }
  }
  check(full_ok, "EnzoVector::exchange() periodic ghost parity across 1/2/4 ranks");

  // Component exchange_start_component / exchange_end_component on species 1.
  fill_interior();
  vec.exchange_start_component(1);
  vec.exchange_end_component(1);
  bool comp_ok = true;
  for (int k = ng; k < ng + nz; ++k) {
    for (int j = ng; j < ng + ny; ++j) {
      for (int i = 0; i < lx; ++i) {
        if (vec(i, j, k, 1) != expected_val(g_rank * nx + (i - ng), j - ng, k - ng, 1)) {
          comp_ok = false;
        }
      }
    }
  }
  // Species 0 ghosts must remain untouched (-999).
  if (vec(0, ng, ng, 0) != Real(-999)) {
    comp_ok = false;
  }
  check(comp_ok, "EnzoVector component async exchange parity and isolation");

#ifdef USE_MPI
  // Verify collective symmetry when some ranks have 0 remote neighbors (Bug #1 regression).
  if (g_size >= 2) {
    std::vector<int> src_p, dst_p;
    std::vector<std::size_t> sc, sd, rc, rd;
    std::vector<int> sbuf, rbuf;
    if (g_rank == 0) {
      dst_p.push_back(1);
      src_p.push_back(1);
      sc = {3};
      sd = {0};
      rc = {3};
      rd = {0};
      sbuf = {10, 20, 30};
      rbuf.assign(3, -1);
    } else if (g_rank == 1) {
      dst_p.push_back(0);
      src_p.push_back(0);
      sc = {3};
      sd = {0};
      rc = {3};
      rd = {0};
      sbuf = {40, 50, 60};
      rbuf.assign(3, -1);
    }
    enzo::mpi::NeighborhoodGraphPlan asym_plan;
    asym_plan.build(src_p, dst_p, MPI_COMM_WORLD);
    std::vector<MPI_Request> reqs;
    asym_plan.exchange_async(sbuf.data(), sc, sd, rbuf.data(), rc, rd, MPI_INT, 22450, reqs);
    if (!reqs.empty()) {
      MPI_Waitall(static_cast<int>(reqs.size()), reqs.data(), MPI_STATUSES_IGNORE);
    }
    bool asym_ok = true;
    if (g_rank == 0) {
      asym_ok = (rbuf == std::vector<int>{40, 50, 60});
    } else if (g_rank == 1) {
      asym_ok = (rbuf == std::vector<int>{10, 20, 30});
    }
    check(asym_ok, "NeighborhoodGraphPlan symmetric with 0-neighbor ranks");
  }
#endif

  // Suppress unused variable warnings for non-MPI builds.
  [[maybe_unused]] const int unused_pn = proc_null;
}

// Test 6: PhotonAsyncSession 3-phase consensus edge cases
void test_photon_async_session() {
#ifdef USE_MPI
  if (g_size < 2) {
    return;
  }

  auto make_pkt = [&](int dst_rank, int id, char paused) -> RemotePhotonPacket {
    RemotePhotonPacket rp{};
    rp.ToProcessor = dst_rank;
    rp.pkt.PausedPhoton = paused;
    rp.pkt.ToLevel = 0;
    rp.pkt.ToGrid = id;
    return rp;
  };

  // 6a. 1->4 cascade + late arrival after entering Ibarrier + paused merge quiescence.
  {
    enzo::mpi::PhotonAsyncSession sess(22600, MPI_COMM_WORLD);
    std::vector<int> work_q;
    std::vector<int> paused_q;
    int seen_total = 0;

    if (g_rank == 0) {
      std::vector<RemotePhotonPacket> out;
      for (int r = 1; r < g_size; ++r) {
        out.push_back(make_pkt(r, 100 + r, FALSE));
      }
      sess.post_outgoing(out);
    }

    auto on_pkt = [&](const GroupPhotonList &gp) {
      if (gp.PausedPhoton != FALSE) {
        paused_q.push_back(gp.ToGrid);
      } else {
        work_q.push_back(gp.ToGrid);
      }
      seen_total++;
    };

    int idle_spins = 0;
    bool late_pending = (g_rank == 0);
    for (;;) {
      sess.poll_incoming(on_pkt);
      if (!work_q.empty()) {
        const int id = work_q.back();
        work_q.pop_back();
        // Split once into a second hop returning to rank 0 as paused.
        if (id >= 100 && id < 200) {
          std::vector<RemotePhotonPacket> reply;
          reply.push_back(make_pkt(0, 200 + id, TRUE));
          sess.post_outgoing(reply);
        }
        continue;
      }
      if (!paused_q.empty()) {
        // Simulate local paused merge producing one more hop back to rank 1.
        const int pid = paused_q.back();
        paused_q.pop_back();
        if (pid >= 300 && pid < 400) {
          std::vector<RemotePhotonPacket> again;
          again.push_back(make_pkt(1, 500 + pid, FALSE));
          sess.post_outgoing(again);
          continue;
        }
      }
      // Deliberately hold rank 0 out of Ibarrier for 5 spins so other ranks
      // enter Ibarrier first, then inject the late packet before consensus completes.
      if (late_pending && idle_spins == 5) {
        std::vector<RemotePhotonPacket> late;
        late.push_back(make_pkt(g_size - 1, 900, FALSE));
        sess.post_outgoing(late);
        late_pending = false;
      }
      idle_spins++;
      const auto st = sess.step_consensus(late_pending, 0, on_pkt);
      if (st == enzo::mpi::ConsensusStatus::kDone) {
        break;
      }
      if (st == enzo::mpi::ConsensusStatus::kError) {
        check(false, "PhotonAsyncSession unexpected error in cascade test");
        break;
      }
    }

    int global_seen = 0;
    MPI_Allreduce(&seen_total, &global_seen, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
    const int expected_seen = 3 * (g_size - 1) + 1;  // init + paused replies + re-sent + 1 late
    check(global_seen == expected_seen,
          "PhotonAsyncSession 1->N cascade + late arrival + pause merge exact count");
  }

  // 6b. Error propagation exits cleanly on all ranks with zero deadlock.
  {
    enzo::mpi::PhotonAsyncSession sess(22601, MPI_COMM_WORLD);
    const int local_err = (g_rank == g_size - 1) ? 1 : 0;
    enzo::mpi::ConsensusStatus final_st = enzo::mpi::ConsensusStatus::kContinue;
    auto noop = [](const GroupPhotonList &) {};
    for (;;) {
      final_st = sess.step_consensus(false, local_err, noop);
      if (final_st != enzo::mpi::ConsensusStatus::kContinue) {
        break;
      }
    }
    check(final_st == enzo::mpi::ConsensusStatus::kError,
          "PhotonAsyncSession propagates error cleanly to all ranks");
  }
#endif
}

}  // namespace

// Test 6: PR 8 coalesced AsyncReduction, AsyncAllgather, framed NBX<char>, and EnzoVector norms
void test_pr8_collectives_and_vector_norms() {
#ifdef USE_MPI
  // Concurrent SUM + MIN with negated int64_t (matches AdjustRefineRegion pattern).
  std::int64_t sum_in = static_cast<std::int64_t>(g_rank + 1);
  std::int64_t sum_out = 0;
  std::int64_t min_in[3] = {static_cast<std::int64_t>(10 - g_rank),
                            -static_cast<std::int64_t>(g_rank * 3),
                            static_cast<std::int64_t>(100 + g_rank)};
  std::int64_t min_out[3] = {0, 0, 0};
  enzo::mpi::AsyncReduction<std::int64_t> sum_red, min_red;
  sum_red.start_allreduce(&sum_in, &sum_out, 1, MPI_SUM, MPI_COMM_WORLD);
  min_red.start_allreduce(min_in, min_out, 3, MPI_MIN, MPI_COMM_WORLD);
  sum_red.wait();
  min_red.wait();
  const std::int64_t exp_sum = static_cast<std::int64_t>(g_size * (g_size + 1) / 2);
  check(sum_out == exp_sum, "concurrent AsyncReduction SUM exact");
  check(min_out[0] == static_cast<std::int64_t>(10 - (g_size - 1)),
        "concurrent AsyncReduction MIN slot 0 exact");
  check(-min_out[1] == static_cast<std::int64_t>((g_size - 1) * 3),
        "concurrent AsyncReduction negated MAX slot 1 exact");
  check(min_out[2] == 100, "concurrent AsyncReduction MIN slot 2 exact");

  // AsyncAllgather overlap check.
  std::int32_t my_cnt = static_cast<std::int32_t>(g_rank * 7 + 3);
  std::vector<std::int32_t> all_cnt(static_cast<std::size_t>(g_size), -1);
  enzo::mpi::AsyncAllgather<std::int32_t> ag;
  ag.start(&my_cnt, 1, all_cnt.data(), MPI_COMM_WORLD);
  int work = 0;
  for (int k = 0; k < 64; ++k) {
    work += k;
  }
  ag.wait();
  check(work == 2016, "AsyncAllgather overlapped work intact");
  bool ag_ok = true;
  for (int r = 0; r < g_size; ++r) {
    if (all_cnt[static_cast<std::size_t>(r)] != static_cast<std::int32_t>(r * 7 + 3)) {
      ag_ok = false;
    }
  }
  check(ag_ok, "AsyncAllgather overlap exact");

  // Multi-type framed SparseExchangeNBX<char> (matches CommunicationShareActiveParticles).
  if (g_size >= 2) {
    std::map<int, std::vector<char>> peer_send;
    if (g_rank == 0) {
      for (int dst = 1; dst < g_size; ++dst) {
        std::vector<char> &buf = peer_send[dst];
        for (std::int32_t t = 0; t < 2; ++t) {
          const std::int32_t payload_val = dst * 100 + t;
          const std::int32_t hdr[3] = {t, 1, static_cast<std::int32_t>(sizeof(std::int32_t))};
          const std::size_t off = buf.size();
          buf.resize(off + sizeof(hdr) + sizeof(std::int32_t));
          std::memcpy(buf.data() + off, hdr, sizeof(hdr));
          std::memcpy(buf.data() + off + sizeof(hdr), &payload_val, sizeof(payload_val));
        }
      }
    }
    std::map<int, std::vector<char>> peer_recv;
    enzo::mpi::SparseExchangeNBX<char>(
        peer_send, enzo::mpi::Tag::kShareActiveParticlesNbx, MPI_COMM_WORLD,
        [&](int src, const char *data, std::size_t count) {
          auto &v = peer_recv[src];
          v.insert(v.end(), data, data + count);
        },
        /*chunk_limit=*/11, /*force_mode=*/1);
    bool frame_ok = true;
    if (g_rank == 0) {
      frame_ok = peer_recv.empty();
    } else {
      const auto it = peer_recv.find(0);
      if (it == peer_recv.end()) {
        frame_ok = false;
      } else {
        const auto &b = it->second;
        std::size_t pos = 0;
        int seen = 0;
        while (pos + 3 * sizeof(std::int32_t) <= b.size()) {
          std::int32_t hdr[3] = {0, 0, 0};
          std::memcpy(hdr, b.data() + pos, sizeof(hdr));
          pos += sizeof(hdr);
          std::int32_t val = -1;
          std::memcpy(&val, b.data() + pos, sizeof(val));
          pos += static_cast<std::size_t>(hdr[2]);
          if (hdr[0] != seen || hdr[1] != 1 || val != g_rank * 100 + seen) {
            frame_ok = false;
          }
          ++seen;
        }
        if (seen != 2 || pos != b.size()) {
          frame_ok = false;
        }
      }
    }
    check(frame_ok, "SparseExchangeNBX<char> multi-type framed stream exact");
  }
#endif

  // EnzoVector local-reduction helpers match global norm methods exactly.
#ifdef USE_MPI
  const int pn = MPI_PROC_NULL;
#else
  const int pn = -3;
#endif
  EnzoVector v(4, 3, 2, 1, 1, 1, 1, 1, 1, 2, pn, pn, pn, pn, pn, pn);
  const int sx = 6, sy = 5;
  for (int sp = 0; sp < 2; ++sp) {
    Real *d = v.GetData(sp);
    for (int k = 1; k < 3; ++k)
      for (int j = 1; j < 4; ++j)
        for (int i = 1; i < 5; ++i)
          d[(k * sy + j) * sx + i] = static_cast<Real>((sp + 1) * 10 + i + j + k + g_rank);
  }
  const Real lsum = v.local_sum_sq();
  const Real lsum0 = v.local_sum_sq_component(0);
  const Real lmax = v.local_max_abs();
  const Real lmax1 = v.local_max_abs_component(1);
  const Real lmin = v.local_min();
#ifdef USE_MPI
  Real gsum = lsum, gsum0 = lsum0, gmax = lmax, gmax1 = lmax1, gmin = lmin;
  if (!v.is_single_rank_domain()) {
    MPI_Allreduce(&lsum, &gsum, 1, enzo::mpi_type<Real>(), MPI_SUM, MPI_COMM_WORLD);
    MPI_Allreduce(&lsum0, &gsum0, 1, enzo::mpi_type<Real>(), MPI_SUM, MPI_COMM_WORLD);
    MPI_Allreduce(&lmax, &gmax, 1, enzo::mpi_type<Real>(), MPI_MAX, MPI_COMM_WORLD);
    MPI_Allreduce(&lmax1, &gmax1, 1, enzo::mpi_type<Real>(), MPI_MAX, MPI_COMM_WORLD);
    MPI_Allreduce(&lmin, &gmin, 1, enzo::mpi_type<Real>(), MPI_MIN, MPI_COMM_WORLD);
  }
#else
  const Real gsum = lsum, gsum0 = lsum0, gmax = lmax, gmax1 = lmax1, gmin = lmin;
#endif
  const Real tol = (sizeof(Real) == 4) ? Real(1e-5) : Real(1e-12);
  check(std::fabs(v.rmsnorm() - std::sqrt(gsum / v.global_size())) < tol,
        "EnzoVector local_sum_sq matches rmsnorm");
  check(std::fabs(v.rmsnorm_component(0) - std::sqrt(gsum0 / v.global_size() * v.num_species())) <
            tol,
        "EnzoVector local_sum_sq_component matches rmsnorm_component");
  check(std::fabs(v.infnorm() - gmax) < tol, "EnzoVector local_max_abs matches infnorm");
  check(std::fabs(v.infnorm_component(1) - gmax1) < tol,
        "EnzoVector local_max_abs_component matches infnorm_component");
  check(std::fabs(v.minval() - gmin) < tol, "EnzoVector local_min matches minval");
}

void test_star_cache_and_sparse_counts() {
  extern void RecordTotalStarParticleCount(HierarchyEntry * Grids[], int NumberOfGrids,
                                           int TotalStarParticleCountPrevious[]);
  extern int CommunicationUpdateStarParticleCount(HierarchyEntry * Grids[], TopGridData * MetaData,
                                                  int NumberOfGrids,
                                                  int TotalStarParticleCountPrevious[]);

  // Verify StarCacheEpoch increments on invalidation.
  const std::uint64_t e0 = enzo::stars::StarCacheEpoch();
  enzo::stars::InvalidateStarCache();
  check(enzo::stars::StarCacheEpoch() == e0 + 1, "StarCacheEpoch increments on invalidate");

  // Build one grid per rank.
  const int ngrids = g_size;
  std::vector<grid> grid_objs(static_cast<std::size_t>(ngrids));
  std::vector<HierarchyEntry> entries(static_cast<std::size_t>(ngrids));
  std::vector<HierarchyEntry *> grid_ptrs(static_cast<std::size_t>(ngrids));
  std::vector<int> prev_star(static_cast<std::size_t>(ngrids), 0);

  const int saved_nsp = NumberOfStarParticles;
  const PINT saved_nop = NumberOfOtherParticles;
  const int saved_npa = NumberOfParticleAttributes;
  NumberOfStarParticles = 10;
  NumberOfOtherParticles = 20;
  NumberOfParticleAttributes = 0;

  int dims[3] = {4, 4, 4};
  FLOAT left[3] = {0.0, 0.0, 0.0};
  FLOAT right[3] = {1.0, 1.0, 1.0};
  for (int i = 0; i < ngrids; ++i) {
    grid_objs[i].PrepareGrid(3, dims, left, right, 0);
    grid_objs[i].SetProcessorNumber(i);
    entries[i].GridData = &grid_objs[i];
    entries[i].NextGridThisLevel = (i + 1 < ngrids) ? &entries[i + 1] : nullptr;
    entries[i].NextGridNextLevel = nullptr;
    entries[i].ParentGrid = nullptr;
    grid_ptrs[i] = &entries[i];
  }

  // Newly constructed grids must be dirty.
  grid &mine = grid_objs[g_rank];
  check(mine.ReturnNewStarScanDirty(), "new grid NewStarScanDirty defaults true");
  check(mine.ReturnStarParticlesDirty(), "new grid StarParticlesDirty defaults true");
  mine.ClearNewStarScanDirty();
  mine.ClearStarParticlesDirty();
  check(!mine.ReturnNewStarScanDirty(), "ClearNewStarScanDirty clears flag");
  check(!mine.ReturnStarParticlesDirty(), "ClearStarParticlesDirty clears flag");

  // Case A: zero changes across all ranks.
  TopGridData meta{};
  RecordTotalStarParticleCount(grid_ptrs.data(), ngrids, prev_star.data());
  check(CommunicationUpdateStarParticleCount(grid_ptrs.data(), &meta, ngrids, prev_star.data()) ==
            SUCCESS,
        "sparse CommunicationUpdateStarParticleCount no-op succeeds");
  check(NumberOfStarParticles == 10, "no-op keeps NumberOfStarParticles");
  check(NumberOfOtherParticles == 20, "no-op keeps NumberOfOtherParticles");

  // Case B: even ranks add 1 star, odd ranks add 1 DM particle.
  RecordTotalStarParticleCount(grid_ptrs.data(), ngrids, prev_star.data());
  mine.SetNumberOfParticles(1);
  mine.AllocateNewParticles(1);
  check(mine.ReturnNewStarScanDirty(), "AllocateNewParticles marks NewStarScanDirty");
  check(mine.ReturnStarParticlesDirty(), "AllocateNewParticles marks StarParticlesDirty");
  mine.DeleteParticles();
  mine.ClearNewStarScanDirty();
  mine.ClearStarParticlesDirty();
  Real pmass[1] = {Real(1.0)};
  PINT pnum[1] = {INT_UNDEFINED};
  int ptype[1] = {(g_rank % 2 == 0) ? PARTICLE_TYPE_STAR : PARTICLE_TYPE_DARK_MATTER};
  FLOAT px[1] = {FLOAT(0.5)}, py[1] = {FLOAT(0.5)}, pz[1] = {FLOAT(0.5)};
  FLOAT *ppos[3] = {px, py, pz};
  Real vx[1] = {Real(0.0)}, vy[1] = {Real(0.0)}, vz[1] = {Real(0.0)};
  Real *pvel[3] = {vx, vy, vz};
  Real *pattr[1] = {nullptr};
  mine.SetParticlePointers(pmass, pnum, ptype, ppos, pvel, pattr);
  check(mine.ReturnNewStarScanDirty(), "SetParticlePointers marks NewStarScanDirty");
  check(mine.ReturnStarParticlesDirty(), "SetParticlePointers marks StarParticlesDirty");
  mine.MarkHasNewParticlesForIndex();

  check(CommunicationUpdateStarParticleCount(grid_ptrs.data(), &meta, ngrids, prev_star.data()) ==
            SUCCESS,
        "sparse CommunicationUpdateStarParticleCount delta succeeds");
  const int expected_stars = 10 + (g_size + 1) / 2;
  const PINT expected_other = 20 + g_size / 2;
  check(NumberOfStarParticles == expected_stars, "sparse delta matches expected star count");
  check(NumberOfOtherParticles == expected_other, "sparse delta matches expected other count");
  check(!mine.ReturnHasNewParticlesForIndex(), "SetNewParticleIndex clears index flag");
  check(mine.ReturnRecordedNumberOfParticles() == 1, "SetNewParticleIndex updates recorded np");
  check(pnum[0] == static_cast<PINT>(30 + g_rank),
        "sparse delta assigns deterministic sequential particle IDs");
  for (int i = 0; i < ngrids; ++i) {
    check(grid_objs[i].ReturnNumberOfParticles() == 1, "remote grid np synchronized");
  }
  // Case C: star-disable / type-change at unchanged NumberOfParticles (cur_np == prev_np)
  // for an already-indexed particle must not roll back or diverge global ID counters.
  if (g_rank == 0) {
    RecordTotalStarParticleCount(grid_ptrs.data(), ngrids, prev_star.data());
    ptype[0] = PARTICLE_TYPE_DARK_MATTER;
    mine.MarkStarParticlesDirty();
  } else {
    RecordTotalStarParticleCount(grid_ptrs.data(), ngrids, prev_star.data());
  }
  const int pre_c_stars = NumberOfStarParticles;
  const PINT pre_c_other = NumberOfOtherParticles;
  check(CommunicationUpdateStarParticleCount(grid_ptrs.data(), &meta, ngrids, prev_star.data()) ==
            SUCCESS,
        "sparse CommunicationUpdateStarParticleCount star-disable delta succeeds");
  check(NumberOfStarParticles == pre_c_stars,
        "star-disable at unchanged np preserves NumberOfStarParticles across all ranks");
  check(NumberOfOtherParticles == pre_c_other,
        "star-disable at unchanged np preserves NumberOfOtherParticles across all ranks");
#ifdef USE_MPI
  {
    int min_s = NumberOfStarParticles, max_s = NumberOfStarParticles;
    PINT min_o = NumberOfOtherParticles, max_o = NumberOfOtherParticles;
    MPI_Allreduce(MPI_IN_PLACE, &min_s, 1, MPI_INT, MPI_MIN, MPI_COMM_WORLD);
    MPI_Allreduce(MPI_IN_PLACE, &max_s, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
    MPI_Allreduce(MPI_IN_PLACE, &min_o, 1, enzo::mpi_type<PINT>(), MPI_MIN, MPI_COMM_WORLD);
    MPI_Allreduce(MPI_IN_PLACE, &max_o, 1, enzo::mpi_type<PINT>(), MPI_MAX, MPI_COMM_WORLD);
    check(min_s == max_s, "NumberOfStarParticles identical across all MPI ranks after Case C");
    check(min_o == max_o, "NumberOfOtherParticles identical across all MPI ranks after Case C");
  }
#endif
  // Detach stack particle pointers before grid destructor runs.
  mine.SetNumberOfParticles(0);
  FLOAT *null_pos[3] = {nullptr, nullptr, nullptr};
  Real *null_vel[3] = {nullptr, nullptr, nullptr};
  mine.SetParticlePointers(nullptr, nullptr, nullptr, null_pos, null_vel, pattr);

  NumberOfStarParticles = saved_nsp;
  NumberOfOtherParticles = saved_nop;
  NumberOfParticleAttributes = saved_npa;
}

void test_scoped_neighborhood_and_persistent() {
#ifdef USE_MPI
  enzo::mpi::set_epoch_validation_enabled(false);
  enzo::mpi::invalidate_level_neighborhood_plans(0);
  enzo::mpi::reset_neighborhood_collective_checks();
  const std::vector<int> nbrs =
      (g_size > 1) ? std::vector<int>{(g_rank + 1) % g_size} : std::vector<int>{};
  const std::vector<int> recv_nbrs =
      (g_size > 1) ? std::vector<int>{(g_rank + g_size - 1) % g_size} : std::vector<int>{};

  const enzo::mpi::NeighborhoodPlanKey k_l0{enzo::mpi::NeighborhoodSlot::kSiblingHaloBaryon, 0, 8,
                                            3};
  const enzo::mpi::NeighborhoodPlanKey k_l0_acc{enzo::mpi::NeighborhoodSlot::kSiblingHaloAccel, 0,
                                                3, 3};
  const enzo::mpi::NeighborhoodPlanKey k_l1{enzo::mpi::NeighborhoodSlot::kSiblingHaloBaryon, 1, 8,
                                            3};
  const enzo::mpi::NeighborhoodPlanKey k_l2{enzo::mpi::NeighborhoodSlot::kSiblingHaloBaryon, 2, 8,
                                            3};

  const std::uint64_t e0_before = enzo::mpi::level_topology_epoch(0);
  const std::uint64_t e1_before = enzo::mpi::level_topology_epoch(1);
  const std::uint64_t e2_before = enzo::mpi::level_topology_epoch(2);

  const auto *p0 = enzo::mpi::get_or_build_collective_plan(k_l0, recv_nbrs, nbrs, MPI_COMM_WORLD);
  const auto *p0a =
      enzo::mpi::get_or_build_collective_plan(k_l0_acc, recv_nbrs, nbrs, MPI_COMM_WORLD);
  const auto *p1 = enzo::mpi::get_or_build_collective_plan(k_l1, recv_nbrs, nbrs, MPI_COMM_WORLD);
  const auto *p2 = enzo::mpi::get_or_build_collective_plan(k_l2, recv_nbrs, nbrs, MPI_COMM_WORLD);
  check(p0 != nullptr && p0a != nullptr && p1 != nullptr && p2 != nullptr, "all 4 plans built");
  check(p0 != p0a, "Baryon and Accel slots coexist independently");
  check(enzo::mpi::neighborhood_plan_registry().size() == 4, "registry holds all 4 plans");

  // Y-R2-2: Cache hit at unchanged epoch bumps hit_count without any collective check.
  const std::uint64_t checks_after_build = enzo::mpi::neighborhood_collective_checks();
  if (g_size > 1) {
    check(checks_after_build == 4, "initial build of 4 plans issues exactly 4 collective checks");
  }
  const auto *p0_hit =
      enzo::mpi::get_or_build_collective_plan(k_l0, recv_nbrs, nbrs, MPI_COMM_WORLD);
  check(p0_hit == p0 && p0->hit_count() >= 2, "epoch cache hit reuses L0 plan");
  check(enzo::mpi::neighborhood_collective_checks() == checks_after_build,
        "epoch fast-path lookup issues zero MPI_Allreduce checks");

  // Y-R2-2: 10 repeated geometry-slot exchanges at fixed epoch issue zero MPI_Allreduce checks.
  {
    struct DummySpan {
      int peer;
      std::size_t offset;
      std::size_t count;
    };
    const std::vector<DummySpan> send_sp =
        (g_size > 1) ? std::vector<DummySpan>{{(g_rank + 1) % g_size, 0, 4}}
                     : std::vector<DummySpan>{};
    const std::vector<DummySpan> recv_sp =
        (g_size > 1) ? std::vector<DummySpan>{{(g_rank + g_size - 1) % g_size, 0, 4}}
                     : std::vector<DummySpan>{};
    const std::uint64_t checks_before_10 = enzo::mpi::neighborhood_collective_checks();
    for (int iter = 0; iter < 10; ++iter) {
      std::vector<int> sbuf(4, g_rank * 100 + iter), rbuf(4, -1);
      std::vector<MPI_Request> reqs;
      enzo::mpi::exchange_peer_spans_collective_async(k_l0, sbuf.data(), send_sp, rbuf.data(),
                                                      recv_sp, MPI_INT, 770 + iter, MPI_COMM_WORLD,
                                                      reqs);
      if (!reqs.empty()) {
        MPI_Waitall(static_cast<int>(reqs.size()), reqs.data(), MPI_STATUSES_IGNORE);
      }
      if (g_size > 1) {
        const int src = (g_rank + g_size - 1) % g_size;
        for (int i = 0; i < 4; ++i) {
          check(rbuf[i] == src * 100 + iter, "geometry-slot fast-path exchange payload matches");
        }
      }
    }
    check(enzo::mpi::neighborhood_collective_checks() == checks_before_10,
          "10 repeated geometry-slot exchanges issue zero MPI_Allreduce checks");
  }

  // Y-R2-2: Scoped invalidation at level 2 keeps L0 and L1 untouched (0 rebuilds), rebuilds L2 once.
  enzo::mpi::invalidate_level_neighborhood_plans(2);
  check(enzo::mpi::level_topology_epoch(0) == e0_before, "L0 epoch preserved");
  check(enzo::mpi::level_topology_epoch(1) == e1_before, "L1 epoch preserved");
  check(enzo::mpi::level_topology_epoch(2) == e2_before + 1, "L2 epoch bumped");
  check(enzo::mpi::neighborhood_plan_registry().size() == 3, "L2 evicted, L0+L1 plans kept");
  const std::uint64_t checks_before_reprobe = enzo::mpi::neighborhood_collective_checks();
  const std::uint64_t l0_hits_before = p0->hit_count();
  const std::uint64_t l1_hits_before = p1->hit_count();
  const auto *p0_after =
      enzo::mpi::get_or_build_collective_plan(k_l0, recv_nbrs, nbrs, MPI_COMM_WORLD);
  const auto *p1_after =
      enzo::mpi::get_or_build_collective_plan(k_l1, recv_nbrs, nbrs, MPI_COMM_WORLD);
  check(p0_after == p0 && p0->hit_count() == l0_hits_before + 1, "L0 not rebuilt after L2 inv");
  check(p1_after == p1 && p1->hit_count() == l1_hits_before + 1, "L1 not rebuilt after L2 inv");
  check(enzo::mpi::neighborhood_collective_checks() == checks_before_reprobe,
        "L0 and L1 hits after L2 invalidation issue zero collective checks");
  const auto *p2_rebuilt =
      enzo::mpi::get_or_build_collective_plan(k_l2, recv_nbrs, nbrs, MPI_COMM_WORLD);
  check(p2_rebuilt != nullptr && p2_rebuilt->hit_count() == 1, "L2 rebuilt exactly once");
  if (g_size > 1) {
    check(enzo::mpi::neighborhood_collective_checks() == checks_before_reprobe + 1,
          "L2 rebuild issues exactly one collective check");
  }

  // Y-R2-2: Two scope values at the same level coexist with distinct peer lists without rebuilds.
  {
    const enzo::mpi::NeighborhoodPlanKey k_scope0{enzo::mpi::NeighborhoodSlot::kSiblingHaloBaryon,
                                                  1, 8, 3, /*scope=*/0};
    const enzo::mpi::NeighborhoodPlanKey k_scope64{enzo::mpi::NeighborhoodSlot::kSiblingHaloBaryon,
                                                   1, 8, 3, /*scope=*/64};
    const std::vector<int> empty_peers;
    const auto *ps64 = enzo::mpi::get_or_build_collective_plan(k_scope64, empty_peers, empty_peers,
                                                               MPI_COMM_WORLD);
    check(ps64 != nullptr && ps64 != p1, "distinct scope token builds independent plan entry");
    const std::uint64_t checks_before_scopes = enzo::mpi::neighborhood_collective_checks();
    for (int iter = 0; iter < 4; ++iter) {
      const auto *h0 =
          enzo::mpi::get_or_build_collective_plan(k_scope0, recv_nbrs, nbrs, MPI_COMM_WORLD);
      const auto *h64 = enzo::mpi::get_or_build_collective_plan(k_scope64, empty_peers, empty_peers,
                                                                MPI_COMM_WORLD);
      check(h0 == p1 && h64 == ps64, "alternating StartGrid scopes coexist without thrashing");
    }
    check(enzo::mpi::neighborhood_collective_checks() == checks_before_scopes,
          "alternating scopes at fixed epoch issue zero collective checks");
  }

  // Y-R2-2: With ENZO_MPI_EPOCH_VALIDATE on, changing dst_peers on one rank without bumping the
  // epoch causes ALL ranks to throw symmetrically.
  if (g_size > 1) {
    const enzo::mpi::NeighborhoodPlanKey k_val{enzo::mpi::NeighborhoodSlot::kSiblingHaloBaryon, 3,
                                               8, 3, 0};
    const auto *pv =
        enzo::mpi::get_or_build_collective_plan(k_val, recv_nbrs, nbrs, MPI_COMM_WORLD);
    check(pv != nullptr, "validation baseline plan built");
    enzo::mpi::set_epoch_validation_enabled(true);
    const std::vector<int> drifted_dst = (g_rank == 0) ? std::vector<int>{} : nbrs;
    int local_threw = 0;
    try {
      (void)enzo::mpi::get_or_build_collective_plan(k_val, recv_nbrs, drifted_dst, MPI_COMM_WORLD);
    } catch (const EnzoFatalException &) {
      local_threw = 1;
    }
    enzo::mpi::set_epoch_validation_enabled(false);
    int min_threw = 0, max_threw = 0;
    MPI_Allreduce(&local_threw, &min_threw, 1, MPI_INT, MPI_MIN, MPI_COMM_WORLD);
    MPI_Allreduce(&local_threw, &max_threw, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
    check(min_threw == 1 && max_threw == 1,
          "ENZO_MPI_EPOCH_VALIDATE throws symmetrically on all ranks when one rank drifts");
  }

  // Selective persistent exchange reuse across 3 iterations.
  if (g_size > 1) {
    std::vector<int> send_buf(4, 0), recv_buf(4, -1);
    const std::vector<std::size_t> cnt = {4};
    const std::vector<std::size_t> dsp = {0};
    for (int iter = 0; iter < 3; ++iter) {
      for (int i = 0; i < 4; ++i) {
        send_buf[i] = g_rank * 100 + iter * 10 + i;
      }
      const bool ok =
          p0->start_persistent(send_buf.data(), cnt, dsp, recv_buf.data(), cnt, dsp, MPI_INT, 777);
      check(ok && p0->has_persistent(), "persistent exchange started");
      p0->wait_persistent();
      const int src = (g_rank + g_size - 1) % g_size;
      for (int i = 0; i < 4; ++i) {
        check(recv_buf[i] == src * 100 + iter * 10 + i, "persistent exchange payload matches");
      }
    }
    // Dynamic exchange_async reuse with varying counts (2 then 4) must not deadlock.
    {
      const int src = (g_rank + g_size - 1) % g_size;
      for (const std::size_t n_elem : {std::size_t{2}, std::size_t{4}}) {
        std::vector<int> dyn_send(n_elem, 0), dyn_recv(n_elem, -1);
        for (std::size_t i = 0; i < n_elem; ++i) {
          dyn_send[i] = g_rank * 1000 + static_cast<int>(n_elem) * 10 + static_cast<int>(i);
        }
        const std::vector<std::size_t> dcnt = {n_elem};
        const std::vector<std::size_t> ddsp = {0};
        std::vector<MPI_Request> reqs;
        p0->exchange_async(dyn_send.data(), dcnt, ddsp, dyn_recv.data(), dcnt, ddsp, MPI_INT, 778,
                           reqs);
        if (!reqs.empty()) {
          MPI_Waitall(static_cast<int>(reqs.size()), reqs.data(), MPI_STATUSES_IGNORE);
        }
        for (std::size_t i = 0; i < n_elem; ++i) {
          check(dyn_recv[i] == src * 1000 + static_cast<int>(n_elem) * 10 + static_cast<int>(i),
                "dynamic exchange_async varying-count payload matches");
        }
      }
    }

    enzo::mpi::invalidate_level_neighborhood_plans(0);
    check(enzo::mpi::neighborhood_plan_registry().empty(), "full invalidation frees persistent");
  } else {
    enzo::mpi::invalidate_level_neighborhood_plans(0);
  }

  // Hierarchical node-leader reduction parity check (Topology::node_comm / node_leader_comm).
  const auto &topo = enzo::mpi::Topology::ensure_initialized();
  std::vector<int> lb_hier(static_cast<std::size_t>(g_size), -1);
  std::vector<int> lb_ref(static_cast<std::size_t>(g_size), -1);
  lb_hier[g_rank] = g_rank + 10;
  lb_ref[g_rank] = g_rank + 10;
  if (g_size > 1) {
    MPI_Allreduce(MPI_IN_PLACE, lb_ref.data(), g_size, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
  }
  // On a single node, gather locally into node-leader array first.
  if (topo.node_comm() != MPI_COMM_NULL && topo.node_size() > 1) {
    MPI_Allreduce(MPI_IN_PLACE, lb_hier.data(), g_size, MPI_INT, MPI_MAX, topo.node_comm());
  }
  if (topo.num_nodes() > 1) {
    if (topo.node_rank() == 0 && topo.node_leader_comm() != MPI_COMM_NULL) {
      MPI_Allreduce(MPI_IN_PLACE, lb_hier.data(), g_size, MPI_INT, MPI_MAX,
                    topo.node_leader_comm());
    }
    if (topo.node_comm() != MPI_COMM_NULL && topo.node_size() > 1) {
      MPI_Bcast(lb_hier.data(), g_size, MPI_INT, 0, topo.node_comm());
    }
  }
  check(lb_hier == lb_ref, "node_leader_comm load-balance reduction matches MPI_COMM_WORLD");
#endif
}

struct TestFofPart {
  double Pos[3];
  PINT PartID;
  int Tag;
};

struct TestFofGroup {
  int Len;
  int Tag;
};

void test_fof_nonblocking_primitives() {
  // 1. exchange_slab_halos with asymmetric left/right counts (explicitly tests P = 2
  //    where leftTask == rightTask, plus 0-count edge handling).
  {
    const int left_task = (g_rank + g_size - 1) % g_size;
    const int right_task = (g_rank + 1) % g_size;
    const std::size_t n_to_left =
        (g_rank == 0 && g_size > 2) ? 0u : static_cast<std::size_t>(1 + g_rank);
    const std::size_t n_to_right = static_cast<std::size_t>(3 + 2 * g_rank);
    const std::size_t n_from_right =
        (right_task == 0 && g_size > 2) ? 0u : static_cast<std::size_t>(1 + right_task);
    const std::size_t n_from_left = static_cast<std::size_t>(3 + 2 * left_task);

    std::vector<TestFofPart> to_left(n_to_left), to_right(n_to_right);
    for (std::size_t i = 0; i < n_to_left; ++i) {
      to_left[i] = {
          {0.1, 0.2, 0.3}, static_cast<PINT>(1000 * g_rank + 100 + static_cast<int>(i)), g_rank};
    }
    for (std::size_t i = 0; i < n_to_right; ++i) {
      to_right[i] = {
          {0.7, 0.8, 0.9}, static_cast<PINT>(1000 * g_rank + 500 + static_cast<int>(i)), g_rank};
    }
    std::vector<TestFofPart> recv_buf(n_from_right + n_from_left + 1);
    const std::size_t got = enzo::mpi::fof::exchange_slab_halos(
        to_left.data(), n_to_left, to_right.data(), n_to_right, recv_buf.data(), n_from_right,
        n_from_left, left_task, right_task, g_size);
    check(got == n_from_right + n_from_left, "exchange_slab_halos total count matches");
    bool halo_ok = true;
    for (std::size_t i = 0; i < n_from_right; ++i) {
      if (recv_buf[i].PartID != static_cast<PINT>(1000 * right_task + 100 + static_cast<int>(i))) {
        halo_ok = false;
      }
    }
    for (std::size_t i = 0; i < n_from_left; ++i) {
      if (recv_buf[n_from_right + i].PartID !=
          static_cast<PINT>(1000 * left_task + 500 + static_cast<int>(i))) {
        halo_ok = false;
      }
    }
    check(halo_ok, "exchange_slab_halos dual-tag ordering exact (including P=2 left==right)");
  }

  // 2. gather_group_particles_nbx onto both dest = 0 and dest = g_size - 1 with an empty rank.
  for (int dest : {0, g_size - 1}) {
    const int nlocal = (g_size >= 3 && g_rank == 1) ? 0 : (2 + g_rank);
    std::vector<TestFofPart> loc(static_cast<std::size_t>(nlocal));
    for (int i = 0; i < nlocal; ++i) {
      loc[static_cast<std::size_t>(i)] = {
          {static_cast<double>(g_rank), static_cast<double>(i), 0.0},
          static_cast<PINT>(g_rank * 100 + i),
          g_rank};
    }
    int total_expected = 0;
    for (int r = 0; r < g_size; ++r) {
      total_expected += (g_size >= 3 && r == 1) ? 0 : (2 + r);
    }
    std::vector<TestFofPart> out(static_cast<std::size_t>((g_rank == dest) ? total_expected : 1));
    const int gathered = enzo::mpi::fof::gather_group_particles_nbx(
        dest, loc.data(), nlocal, (g_rank == dest) ? out.data() : nullptr, g_rank, g_size);
    if (g_rank == dest) {
      check(gathered == total_expected, "gather_group_particles_nbx gathered count exact");
      std::vector<PINT> exp_ids;
      const int n_dest = (g_size >= 3 && dest == 1) ? 0 : (2 + dest);
      for (int i = 0; i < n_dest; ++i) {
        exp_ids.push_back(static_cast<PINT>(dest * 100 + i));
      }
      for (int r = 0; r < g_size; ++r) {
        if (r == dest) {
          continue;
        }
        const int nr = (g_size >= 3 && r == 1) ? 0 : (2 + r);
        for (int i = 0; i < nr; ++i) {
          exp_ids.push_back(static_cast<PINT>(r * 100 + i));
        }
      }
      bool order_ok = (static_cast<int>(exp_ids.size()) == gathered);
      for (int k = 0; order_ok && k < gathered; ++k) {
        if (out[static_cast<std::size_t>(k)].PartID != exp_ids[static_cast<std::size_t>(k)]) {
          order_ok = false;
        }
      }
      check(order_ok, "gather_group_particles_nbx preserves [dest, ascending remote] order");
    }
  }

  // 3. gather_catalogue_root + bcast_elems with zero-group ranks.
  {
    const int my_ng = (g_rank % 2 == 0) ? (g_rank + 2) : 0;
    std::vector<TestFofGroup> my_groups(static_cast<std::size_t>(my_ng));
    for (int i = 0; i < my_ng; ++i) {
      my_groups[static_cast<std::size_t>(i)] = {10 * (g_rank + 1) + i, 1000 * g_rank + i};
    }
    std::vector<int> ng_list(static_cast<std::size_t>(g_size), 0);
    int ng_all = 0;
    for (int r = 0; r < g_size; ++r) {
      ng_list[static_cast<std::size_t>(r)] = (r % 2 == 0) ? (r + 2) : 0;
      ng_all += ng_list[static_cast<std::size_t>(r)];
    }
    std::vector<TestFofGroup> all_groups(static_cast<std::size_t>(ng_all));
    enzo::mpi::fof::gather_catalogue_root(my_groups.data(), my_ng, ng_list.data(),
                                          all_groups.data(), g_rank, g_size);
#ifdef USE_MPI
    enzo::mpi::fof::bcast_elems(all_groups.data(), static_cast<std::size_t>(ng_all), 0,
                                MPI_COMM_WORLD);
#endif
    bool cat_ok = true;
    int cursor = 0;
    for (int r = 0; r < g_size; ++r) {
      for (int i = 0; i < ng_list[static_cast<std::size_t>(r)]; ++i) {
        const auto &g = all_groups[static_cast<std::size_t>(cursor++)];
        if (g.Len != 10 * (r + 1) + i || g.Tag != 1000 * r + i) {
          cat_ok = false;
        }
      }
    }
    check(cat_ok && cursor == ng_all, "gather_catalogue_root + bcast_elems exact");
  }

  // 4. gather_subfind_batch_root with mixed nsubs == 0 and nsubs > 0 workers.
  {
    const int batch_tasks = g_size;
    std::vector<int> batch_lens(static_cast<std::size_t>(batch_tasks));
    for (int t = 0; t < batch_tasks; ++t) {
      batch_lens[static_cast<std::size_t>(t)] = 4 + t;
    }
    const int my_len = batch_lens[static_cast<std::size_t>(g_rank)];
    const int my_nsubs = (g_rank == 1 && g_size > 2) ? 0 : (1 + (g_rank % 2));
    std::vector<int> my_sublen(static_cast<std::size_t>(enzo::max(1, my_nsubs)), 0);
    std::vector<int> my_suboff(static_cast<std::size_t>(enzo::max(1, my_nsubs)), 0);
    for (int s = 0; s < my_nsubs; ++s) {
      my_sublen[static_cast<std::size_t>(s)] = 2 + s;
      my_suboff[static_cast<std::size_t>(s)] = s * 2;
    }
    std::vector<TestFofPart> my_pbuf(static_cast<std::size_t>(my_len));
    for (int i = 0; i < my_len; ++i) {
      my_pbuf[static_cast<std::size_t>(i)] = {
          {0.25 * i, 0.5, 0.75}, static_cast<PINT>(5000 * g_rank + i), g_rank};
    }

    int seen_tasks = 0;
    bool sub_ok = true;
    enzo::mpi::fof::gather_subfind_batch_root(
        batch_tasks, g_rank, my_nsubs, my_sublen.data(), my_suboff.data(), my_pbuf.data(),
        batch_lens.data(),
        [&](int task_idx, int grp_nsubs, int *grp_sublen, int *grp_suboff, TestFofPart *grp_pbuf,
            int grp_len) {
          if (task_idx != seen_tasks) {
            sub_ok = false;
          }
          ++seen_tasks;
          const int exp_nsubs = (task_idx == 1 && g_size > 2) ? 0 : (1 + (task_idx % 2));
          if (grp_nsubs != exp_nsubs || grp_len != 4 + task_idx) {
            sub_ok = false;
          }
          for (int s = 0; s < grp_nsubs; ++s) {
            if (grp_sublen[s] != 2 + s || grp_suboff[s] != s * 2) {
              sub_ok = false;
            }
          }
          for (int i = 0; i < grp_len; ++i) {
            if (grp_pbuf[i].PartID != static_cast<PINT>(5000 * task_idx + i)) {
              sub_ok = false;
            }
          }
        });
    if (g_rank == 0) {
      check(sub_ok && seen_tasks == batch_tasks, "gather_subfind_batch_root deterministic & exact");
    }
  }

  // 5. scatter_input_slabs_nbx with tiny buffer size (3) forcing bounded 2*NTask slot pool
  //    recycling AND pos_x == BoxSize clamping to slab NTask - 1.
  {
    const double box_size = 10.0;
    const int total_input = 37 * g_size;
    std::vector<TestFofPart> local_out(static_cast<std::size_t>(total_input + 8));
    const int got_local = enzo::mpi::fof::scatter_input_slabs_nbx<TestFofPart>(
        local_out.data(), total_input + 8, box_size, g_rank, g_size, /*slab_buf_size=*/3,
        [&](auto &emit) {
          for (int p = 0; p < total_input; ++p) {
            double x = 0.0;
            if (p == total_input - 1) {
              x = box_size;  // Exact right-edge boundary particle -> must clamp to g_size - 1!
            } else if (p == 0) {
              x = -1e-12;  // Slight negative roundoff -> must clamp to 0!
            } else {
              const int target_slab = p % g_size;
              x = (static_cast<double>(target_slab) + 0.5) *
                  (box_size / static_cast<double>(g_size));
            }
            TestFofPart part{{x, 1.0, 2.0}, static_cast<PINT>(90000 + p), p};
            emit(part);
          }
        });

    int global_scattered = got_local;
#ifdef USE_MPI
    MPI_Allreduce(MPI_IN_PLACE, &global_scattered, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
#endif
    check(global_scattered == total_input,
          "scatter_input_slabs_nbx conserves total particle count");
    bool slab_ok = true;
    bool saw_right_boundary = false;
    for (int i = 0; i < got_local; ++i) {
      const int cl = enzo::mpi::fof::compute_slab_index(
          local_out[static_cast<std::size_t>(i)].Pos[0], box_size, g_size);
      if (cl != g_rank) {
        slab_ok = false;
      }
      if (local_out[static_cast<std::size_t>(i)].PartID ==
          static_cast<PINT>(90000 + total_input - 1)) {
        saw_right_boundary = true;
      }
    }
    check(slab_ok, "scatter_input_slabs_nbx delivers every particle to its clamped slab");
    if (g_rank == g_size - 1) {
      check(saw_right_boundary, "pos_x == BoxSize clamped to rank NTask - 1");
    }
  }
}

void test_unified_communication_transpose() {
  const int saved_ut = UnigridTranspose;
  const int saved_fp = First_Pass;

  // Test all 3 UnigridTranspose modes (0, 1, 2):
  //   (a) Full periodic 3D NORMAL_ORDER -> TRANSPOSE_FORWARD -> TRANSPOSE_REVERSE -> NORMAL_ORDER
  //       round-trip reconstruction.
  //   (b) Isolated padded 3D layout where FromRegion only covers [0..4)^3 inside [0..8)^3
  //       ToRegion (causing zero-overlap strips on higher ranks when g_size >= 2 and padded
  //       regions that require ToRegion zero-initialization).
  const int nx = 10, ny = 8, nz = 8;  // nx even for copy3dft / copy3drt complex pairs
  auto val_fn = [](int ix, int iy, int iz) -> Real {
    return static_cast<Real>(1000 * iz + 30 * iy + ix + 1);
  };

  for (int mode : {0, 1, 2}) {
    UnigridTranspose = mode;
    First_Pass = 0;

    // Build initial z-slab decomposition across g_size ranks.
    std::vector<region> in_reg(static_cast<std::size_t>(g_size));
    std::vector<region> strip1(static_cast<std::size_t>(g_size));
    std::vector<region> strip0(static_cast<std::size_t>(g_size));
    for (int r = 0; r < g_size; ++r) {
      const int z0 = (r * nz) / g_size;
      const int z1 = ((r + 1) * nz) / g_size;
      in_reg[static_cast<std::size_t>(r)].StartIndex[0] = 0;
      in_reg[static_cast<std::size_t>(r)].StartIndex[1] = 0;
      in_reg[static_cast<std::size_t>(r)].StartIndex[2] = z0;
      in_reg[static_cast<std::size_t>(r)].RegionDim[0] = nx;
      in_reg[static_cast<std::size_t>(r)].RegionDim[1] = ny;
      in_reg[static_cast<std::size_t>(r)].RegionDim[2] = z1 - z0;
      in_reg[static_cast<std::size_t>(r)].Processor = r;
      in_reg[static_cast<std::size_t>(r)].Data = nullptr;

      const int y0 = (r * ny) / g_size;
      const int y1 = ((r + 1) * ny) / g_size;
      strip1[static_cast<std::size_t>(r)].StartIndex[0] = 0;
      strip1[static_cast<std::size_t>(r)].StartIndex[1] = y0;
      strip1[static_cast<std::size_t>(r)].StartIndex[2] = 0;
      strip1[static_cast<std::size_t>(r)].RegionDim[0] = nx;
      strip1[static_cast<std::size_t>(r)].RegionDim[1] = y1 - y0;
      strip1[static_cast<std::size_t>(r)].RegionDim[2] = nz;
      strip1[static_cast<std::size_t>(r)].Processor = r;
      strip1[static_cast<std::size_t>(r)].Data = nullptr;

      const int half_nx = nx / 2;
      const int x0 = ((r * half_nx) / g_size) * 2;
      const int x1 = (((r + 1) * half_nx) / g_size) * 2;
      strip0[static_cast<std::size_t>(r)].StartIndex[0] = x0;
      strip0[static_cast<std::size_t>(r)].StartIndex[1] = 0;
      strip0[static_cast<std::size_t>(r)].StartIndex[2] = 0;
      strip0[static_cast<std::size_t>(r)].RegionDim[0] = x1 - x0;
      strip0[static_cast<std::size_t>(r)].RegionDim[1] = ny;
      strip0[static_cast<std::size_t>(r)].RegionDim[2] = nz;
      strip0[static_cast<std::size_t>(r)].Processor = r;
      strip0[static_cast<std::size_t>(r)].Data = nullptr;
    }

    // Populate owned in_reg[g_rank].Data.
    {
      region &mine = in_reg[static_cast<std::size_t>(g_rank)];
      const int dz = mine.RegionDim[2];
      mine.Data = new Real[static_cast<std::size_t>(nx * ny * dz)];
      for (int k = 0; k < dz; ++k) {
        for (int j = 0; j < ny; ++j) {
          for (int i = 0; i < nx; ++i) {
            mine.Data[(k * ny + j) * nx + i] = val_fn(i, j, mine.StartIndex[2] + k);
          }
        }
      }
    }

    check(CommunicationTranspose(in_reg.data(), g_size, strip1.data(), g_size, NORMAL_ORDER) ==
              SUCCESS,
          "CommunicationTranspose in->strip1 NORMAL_ORDER succeeds");
    check(CommunicationTranspose(strip1.data(), g_size, strip0.data(), g_size, TRANSPOSE_FORWARD) ==
              SUCCESS,
          "CommunicationTranspose strip1->strip0 TRANSPOSE_FORWARD succeeds");
    check(CommunicationTranspose(strip0.data(), g_size, strip1.data(), g_size, TRANSPOSE_REVERSE) ==
              SUCCESS,
          "CommunicationTranspose strip0->strip1 TRANSPOSE_REVERSE succeeds");
    check(CommunicationTranspose(strip1.data(), g_size, in_reg.data(), g_size, NORMAL_ORDER) ==
              SUCCESS,
          "CommunicationTranspose strip1->in NORMAL_ORDER succeeds");

    bool roundtrip_ok = (in_reg[static_cast<std::size_t>(g_rank)].Data != nullptr);
    if (roundtrip_ok) {
      const region &mine = in_reg[static_cast<std::size_t>(g_rank)];
      for (int k = 0; k < mine.RegionDim[2]; ++k) {
        for (int j = 0; j < ny; ++j) {
          for (int i = 0; i < nx; ++i) {
            if (mine.Data[(k * ny + j) * nx + i] != val_fn(i, j, mine.StartIndex[2] + k)) {
              roundtrip_ok = false;
            }
          }
        }
      }
    }
    check(roundtrip_ok, "CommunicationTranspose 4-step forward/reverse roundtrip exact");
    if (mode == 1) {
      check(First_Pass == 4, "UnigridTranspose=1 increments First_Pass per call");
    }
    delete[] in_reg[static_cast<std::size_t>(g_rank)].Data;
    in_reg[static_cast<std::size_t>(g_rank)].Data = nullptr;

    // (b) Isolated padded layout: single source region on rank 0 covering [0..4, 0..4, 0..4)
    //     transposed into [0..8, 0..8, 0..8) z-striped across all ranks.
    region src_iso{};
    src_iso.StartIndex[0] = 0;
    src_iso.StartIndex[1] = 0;
    src_iso.StartIndex[2] = 0;
    src_iso.RegionDim[0] = 4;
    src_iso.RegionDim[1] = 4;
    src_iso.RegionDim[2] = 4;
    src_iso.Processor = 0;
    src_iso.Data = nullptr;
    if (g_rank == 0) {
      src_iso.Data = new Real[64];
      for (int k = 0; k < 4; ++k) {
        for (int j = 0; j < 4; ++j) {
          for (int i = 0; i < 4; ++i) {
            src_iso.Data[(k * 4 + j) * 4 + i] = Real(100 + (k * 4 + j) * 4 + i);
          }
        }
      }
    }
    std::vector<region> dst_iso(static_cast<std::size_t>(g_size));
    for (int r = 0; r < g_size; ++r) {
      const int z0 = (r * 8) / g_size;
      const int z1 = ((r + 1) * 8) / g_size;
      dst_iso[static_cast<std::size_t>(r)].StartIndex[0] = 0;
      dst_iso[static_cast<std::size_t>(r)].StartIndex[1] = 0;
      dst_iso[static_cast<std::size_t>(r)].StartIndex[2] = z0;
      dst_iso[static_cast<std::size_t>(r)].RegionDim[0] = 8;
      dst_iso[static_cast<std::size_t>(r)].RegionDim[1] = 8;
      dst_iso[static_cast<std::size_t>(r)].RegionDim[2] = z1 - z0;
      dst_iso[static_cast<std::size_t>(r)].Processor = r;
      dst_iso[static_cast<std::size_t>(r)].Data = nullptr;
    }

    check(CommunicationTranspose(&src_iso, 1, dst_iso.data(), g_size, NORMAL_ORDER) == SUCCESS,
          "CommunicationTranspose isolated padded layout succeeds");
    const region &my_dst = dst_iso[static_cast<std::size_t>(g_rank)];
    if (my_dst.StartIndex[2] >= 4) {
      check(my_dst.Data == nullptr, "zero-overlap isolated strip leaves Data null");
    } else {
      bool pad_ok = (my_dst.Data != nullptr);
      for (int k = 0; pad_ok && k < my_dst.RegionDim[2]; ++k) {
        const int gz = my_dst.StartIndex[2] + k;
        for (int j = 0; j < 8; ++j) {
          for (int i = 0; i < 8; ++i) {
            const Real got = my_dst.Data[(k * 8 + j) * 8 + i];
            const Real exp =
                (i < 4 && j < 4 && gz < 4) ? Real(100 + (gz * 4 + j) * 4 + i) : Real(0);
            if (got != exp) {
              pad_ok = false;
            }
          }
        }
      }
      check(pad_ok,
            "isolated padded ToRegion interior exact and padding strictly zero-initialized");
    }
    delete[] dst_iso[static_cast<std::size_t>(g_rank)].Data;
    dst_iso[static_cast<std::size_t>(g_rank)].Data = nullptr;

    // Also verify pre-allocated dirty ToRegion padding zero-fill and FromRegion == ToRegion aliasing:
    if (g_rank == 0) {
      src_iso.Data = new Real[64];
      for (int q = 0; q < 64; ++q) {
        src_iso.Data[q] = Real(200 + q);
      }
    }
    const int my_zlen = dst_iso[static_cast<std::size_t>(g_rank)].RegionDim[2];
    dst_iso[static_cast<std::size_t>(g_rank)].Data = new Real[64 * my_zlen];
    std::fill_n(dst_iso[static_cast<std::size_t>(g_rank)].Data, 64 * my_zlen, Real(-999.0));
    check(CommunicationTranspose(&src_iso, 1, dst_iso.data(), g_size, NORMAL_ORDER) == SUCCESS,
          "CommunicationTranspose pre-allocated ToRegion succeeds");
    bool prealloc_zero_ok = true;
    for (int k = 0; k < my_zlen; ++k) {
      const int gz = dst_iso[static_cast<std::size_t>(g_rank)].StartIndex[2] + k;
      for (int j = 0; j < 8; ++j) {
        for (int i = 0; i < 8; ++i) {
          const Real got = dst_iso[static_cast<std::size_t>(g_rank)].Data[(k * 8 + j) * 8 + i];
          const Real exp = (i < 4 && j < 4 && gz < 4) ? Real(200 + (gz * 4 + j) * 4 + i) : Real(0);
          if (got != exp) {
            prealloc_zero_ok = false;
          }
        }
      }
    }
    check(prealloc_zero_ok, "pre-allocated dirty ToRegion padding zero-filled cleanly");
    // In-place aliased self-transpose (FromRegion == ToRegion):
    check(CommunicationTranspose(dst_iso.data(), g_size, dst_iso.data(), g_size, NORMAL_ORDER) ==
              SUCCESS,
          "in-place aliased FromRegion == ToRegion CommunicationTranspose succeeds");
    bool alias_ok = (dst_iso[static_cast<std::size_t>(g_rank)].Data != nullptr);
    for (int k = 0; alias_ok && k < my_zlen; ++k) {
      const int gz = dst_iso[static_cast<std::size_t>(g_rank)].StartIndex[2] + k;
      for (int j = 0; j < 8; ++j) {
        for (int i = 0; i < 8; ++i) {
          const Real got = dst_iso[static_cast<std::size_t>(g_rank)].Data[(k * 8 + j) * 8 + i];
          const Real exp = (i < 4 && j < 4 && gz < 4) ? Real(200 + (gz * 4 + j) * 4 + i) : Real(0);
          if (got != exp) {
            alias_ok = false;
          }
        }
      }
    }
    check(alias_ok, "in-place aliased FromRegion == ToRegion preserves exact values");
    delete[] dst_iso[static_cast<std::size_t>(g_rank)].Data;
    dst_iso[static_cast<std::size_t>(g_rank)].Data = nullptr;
  }

  CommunicationTransposeResetCache();
  UnigridTranspose = saved_ut;
  First_Pass = saved_fp;
}

void test_pr10f_nonblocking_combine_and_failfast() {
  // 1. Cross-rank COMMUNICATION_SEND_RECEIVE must fail fast on retired blocking branches.
#ifdef USE_MPI
  if (g_size >= 2) {
    int dims[3] = {10, 10, 10};
    FLOAT left[3] = {FLOAT(0.0), FLOAT(0.0), FLOAT(0.0)};
    FLOAT right[3] = {FLOAT(1.0), FLOAT(1.0), FLOAT(1.0)};
    grid g0, g1;
    g0.SetProcessorNumber(0);
    g1.SetProcessorNumber(1);
    g0.PrepareGrid(3, dims, left, right, 0);
    g1.PrepareGrid(3, dims, left, right, 0);
    int ftypes[1] = {Density};
    int nbf_one = 1;
    if (g_rank == 0) {
      g0.AddFields(ftypes, 1);
      g0.AllocateGrids();
    } else {
      g0.SetNumberOfBaryonFields(nbf_one);
    }
    if (g_rank == 1) {
      g1.AddFields(ftypes, 1);
      g1.AllocateGrids();
    } else {
      g1.SetNumberOfBaryonFields(nbf_one);
    }

    int local_threw = 0;
    if (g_rank == 0 || g_rank == 1) {
      CommunicationDirection = COMMUNICATION_SEND_RECEIVE;
      int start_zero[3] = {3, 3, 3};
      int rdim[3] = {4, 4, 4};
      try {
        (void)g0.CommunicationSendRegion(&g1, 1, ALL_FIELDS, NEW_ONLY, start_zero, rdim);
      } catch (const EnzoFatalException &) {
        local_threw = 1;
      }
    } else {
      local_threw = 1;
    }
    int min_threw = 0;
    MPI_Allreduce(&local_threw, &min_threw, 1, MPI_INT, MPI_MIN, MPI_COMM_WORLD);
    check(min_threw == 1, "cross-rank CommunicationSendRegion SEND_RECEIVE fails fast");
  }
#endif

  // 2. Non-blocking CommunicationCombineGrids with ParallelRootGridIO = FALSE and asymmetric
  //    rank-local post-birth/deletion NumberOfParticles skew across level-0 grids.
  {
    const int saved_prgio = ParallelRootGridIO;
    const int saved_npa = NumberOfParticleAttributes;
    const int saved_ngh = NumberOfGhostZones;
    const FLOAT saved_dle[3] = {DomainLeftEdge[0], DomainLeftEdge[1], DomainLeftEdge[2]};
    const FLOAT saved_dre[3] = {DomainRightEdge[0], DomainRightEdge[1], DomainRightEdge[2]};
    ParallelRootGridIO = FALSE;
    NumberOfParticleAttributes = 0;
    NumberOfGhostZones = 3;
    for (int d = 0; d < 3; ++d) {
      DomainLeftEdge[d] = FLOAT(0.0);
      DomainRightEdge[d] = FLOAT(1.0);
    }

    std::vector<grid> old_grids(static_cast<std::size_t>(g_size));
    std::vector<HierarchyEntry> old_entries(static_cast<std::size_t>(g_size));
    int ftypes[1] = {Density};
    int nbf_one = 1;

    for (int r = 0; r < g_size; ++r) {
      const int nx_loc = 4;
      int gdims[3] = {nx_loc + 2 * NumberOfGhostZones, 4 + 2 * NumberOfGhostZones,
                      4 + 2 * NumberOfGhostZones};
      FLOAT gle[3] = {FLOAT(r) / FLOAT(g_size), FLOAT(0.0), FLOAT(0.0)};
      FLOAT gre[3] = {FLOAT(r + 1) / FLOAT(g_size), FLOAT(1.0), FLOAT(1.0)};
      grid &og = old_grids[static_cast<std::size_t>(r)];
      og.SetProcessorNumber(r);
      og.PrepareGrid(3, gdims, gle, gre, 0);
      if (g_rank == r) {
        og.AddFields(ftypes, 1);
        og.AllocateGrids();
        const int sz = gdims[0] * gdims[1] * gdims[2];
        Real *dens = og.AccessDensity();
        for (int q = 0; q < sz; ++q) {
          dens[q] = Real(10.0 * (r + 1));
        }
        // Deliberately mutate NumberOfParticles ONLY on owning rank r (simulating mid-step
        // star birth/deletion without a prior RebuildHierarchy metadata sync)!
        const int np_true = r + 1;
        og.AllocateNewParticles(np_true);
        og.SetNumberOfParticles(np_true);
        for (int p = 0; p < np_true; ++p) {
          og.GetParticlePositionHost(0)[p] = gle[0] + FLOAT(0.5) * (gre[0] - gle[0]);
          og.GetParticlePositionHost(1)[p] = FLOAT(0.25);
          og.GetParticlePositionHost(2)[p] = FLOAT(0.75);
          og.GetParticleVelocityHost(0)[p] = Real(r);
          og.GetParticleVelocityHost(1)[p] = Real(p);
          og.GetParticleVelocityHost(2)[p] = Real(1.0);
          og.GetParticleMassHost()[p] = Real(2.5);
          og.GetParticleNumberHost()[p] = static_cast<PINT>(100 * r + p);
          og.GetParticleTypeHost()[p] = PARTICLE_TYPE_DARK_MATTER;
        }
      } else {
        og.SetNumberOfBaryonFields(nbf_one);
        // Stale remote count (0 instead of r + 1) to test pre-exchange MPI_Allreduce sync!
        og.SetNumberOfParticles(0);
      }

      old_entries[static_cast<std::size_t>(r)].GridData = &old_grids[static_cast<std::size_t>(r)];
      old_entries[static_cast<std::size_t>(r)].ParentGrid = nullptr;
      old_entries[static_cast<std::size_t>(r)].NextGridNextLevel = nullptr;
      old_entries[static_cast<std::size_t>(r)].NextGridThisLevel =
          (r + 1 < g_size) ? &old_entries[static_cast<std::size_t>(r + 1)] : nullptr;
    }

    HierarchyEntry *combined = nullptr;
    check(CommunicationCombineGrids(&old_entries[0], &combined, FLOAT(-1.0)) == SUCCESS,
          "non-blocking CommunicationCombineGrids succeeds");
    const int exp_total_np = g_size * (g_size + 1) / 2;
    check(combined != nullptr && combined->GridData != nullptr &&
              combined->GridData->ReturnNumberOfParticles() == exp_total_np,
          "CommunicationCombineGrids synchronizes total particle count across all ranks");

    if (combined != nullptr && combined->GridData != nullptr &&
        g_rank == combined->GridData->ReturnProcessorNumber()) {
      grid *cg = combined->GridData;
      const Real *cdens = cg->AccessDensity();
      const int d0 = cg->GetGridDimension(0);
      const int d1 = cg->GetGridDimension(1);
      const int ngh = NumberOfGhostZones;
      bool dens_ok = (cdens != nullptr);
      for (int r = 0; dens_ok && r < g_size; ++r) {
        const int ix = ngh + r * 4 + 1;
        const int iy = ngh + 1;
        const int iz = ngh + 1;
        if (cdens[(iz * d1 + iy) * d0 + ix] != Real(10.0 * (r + 1))) {
          dens_ok = false;
        }
      }
      check(dens_ok, "CommunicationCombineGrids gathers all level-0 baryon tiles accurately");

      bool part_ok = true;
      int idx_cursor = 0;
      for (int r = 0; r < g_size; ++r) {
        for (int p = 0; p < r + 1; ++p) {
          if (cg->GetParticleNumberAt(idx_cursor) != static_cast<PINT>(100 * r + p)) {
            part_ok = false;
          }
          ++idx_cursor;
        }
      }
      check(part_ok && idx_cursor == exp_total_np,
            "CommunicationCombineGrids gathers skewed level-0 particle slices in deterministic "
            "order");
    }

    if (combined != nullptr && combined != &old_entries[0]) {
      delete combined->GridData;
      delete combined;
    }
    enzo::particles::RankActiveParticleTable::instance().clear();
    ParallelRootGridIO = saved_prgio;
    NumberOfParticleAttributes = saved_npa;
    NumberOfGhostZones = saved_ngh;
    for (int d = 0; d < 3; ++d) {
      DomainLeftEdge[d] = saved_dle[d];
      DomainRightEdge[d] = saved_dre[d];
    }
  }

  // 3. Non-blocking MHD_ProjectFace across ranks.
  if (g_size >= 1) {
    const hydro_method saved_hm = HydroMethod;
    const int saved_rb = RefineBy;
    const int saved_ngh = NumberOfGhostZones;
    const int saved_pe = MHD_ProjectE;
    const int saved_pb = MHD_ProjectB;
    const FLOAT saved_dle[3] = {DomainLeftEdge[0], DomainLeftEdge[1], DomainLeftEdge[2]};
    const FLOAT saved_dre[3] = {DomainRightEdge[0], DomainRightEdge[1], DomainRightEdge[2]};
    HydroMethod = MHD_Li;
    RefineBy = 2;
    NumberOfGhostZones = 3;
    MHD_ProjectE = FALSE;
    MHD_ProjectB = TRUE;
    for (int d = 0; d < 3; ++d) {
      DomainLeftEdge[d] = FLOAT(0.0);
      DomainRightEdge[d] = FLOAT(1.0);
    }

    const int p_coarse = 0;
    const int p_fine = (g_size > 1) ? 1 : 0;
    const int ngh = NumberOfGhostZones;
    int cdims[3] = {4 + 2 * ngh, 4 + 2 * ngh, 4 + 2 * ngh};
    int fdims[3] = {4 + 2 * ngh, 4 + 2 * ngh, 4 + 2 * ngh};
    // Face-adjacent SUBling geometry: coarse_g covers x in [0.0, 0.5], fine_g covers
    // x in [0.5, 0.75] (cell width 0.0625 == coarse dx 0.125 / 2), sharing face x = 0.5.
    FLOAT cle[3] = {FLOAT(0.0), FLOAT(0.0), FLOAT(0.0)};
    FLOAT cre[3] = {FLOAT(0.5), FLOAT(1.0), FLOAT(1.0)};
    FLOAT fle[3] = {FLOAT(0.5), FLOAT(0.25), FLOAT(0.25)};
    FLOAT fre[3] = {FLOAT(0.75), FLOAT(0.75), FLOAT(0.75)};

    grid coarse_g, fine_g;
    coarse_g.SetProcessorNumber(p_coarse);
    fine_g.SetProcessorNumber(p_fine);
    coarse_g.PrepareGrid(3, cdims, cle, cre, 0);
    fine_g.PrepareGrid(3, fdims, fle, fre, 0);
    int ftypes[1] = {Density};
    int nbf_one = 1;
    if (g_rank == p_coarse) {
      coarse_g.AddFields(ftypes, 1);
      coarse_g.AllocateGrids();
      for (int field = 0; field < 3; ++field) {
        const int msz = coarse_g.MagneticSize[field];
        for (int q = 0; q < msz; ++q) {
          coarse_g.MagneticField[field][q] = Real(1.0);
        }
      }
    } else {
      coarse_g.SetNumberOfBaryonFields(nbf_one);
    }
    if (g_rank == p_fine) {
      fine_g.AddFields(ftypes, 1);
      fine_g.AllocateGrids();
      for (int field = 0; field < 3; ++field) {
        const int msz = fine_g.MagneticSize[field];
        for (int q = 0; q < msz; ++q) {
          fine_g.MagneticField[field][q] = Real(7.5);
        }
      }
    } else {
      fine_g.SetNumberOfBaryonFields(nbf_one);
    }

    boundary_type lbc[3] = {reflecting, reflecting, reflecting};
    boundary_type rbc[3] = {reflecting, reflecting, reflecting};
    CommunicationReceiveIndex = 0;
    CommunicationReceiveCurrentDependsOn = COMMUNICATION_NO_DEPENDENCE;
    CommunicationDirection = COMMUNICATION_POST_RECEIVE;
    check(fine_g.MHD_ProjectFace(coarse_g, lbc, rbc) == SUCCESS,
          "MHD_ProjectFace POST_RECEIVE succeeds");
    CommunicationDirection = COMMUNICATION_SEND;
    check(fine_g.MHD_ProjectFace(coarse_g, lbc, rbc) == SUCCESS, "MHD_ProjectFace SEND succeeds");
    check(CommunicationReceiveHandler() == SUCCESS, "MHD_ProjectFace receive handler succeeds");

    if (g_rank == p_coarse) {
      coarse_g.RequireOnHost(enzo::target::kMhdCt, enzo::target::AccessMode::kReadOnly);
      // Fine grid x_left = 0.5 touches coarse grid x_right = 0.5 (face x = ngh + 4),
      // spanning coarse y, z active cells [1..2] -> indices [ngh + 1 .. ngh + 2].
      const int md0 = coarse_g.MagneticDims[0][0];
      const int md1 = coarse_g.MagneticDims[0][1];
      const Real bx = coarse_g.MagneticField[0][((ngh + 1) * md1 + (ngh + 1)) * md0 + (ngh + 4)];
      check(std::fabs(bx - Real(7.5)) < Real(1e-5),
            "non-blocking MHD_ProjectFace projects fine face B onto coarse face across ranks");
    }

    // 4) Non-blocking 2-stage MHD-CT InterpolateFieldValues + MHD_CIDFromParent + MHD_ProlongFinalize
    //    across a remote ParentGrid and a remote face-adjacent OldFineGrid.
    {
      const int saved_de = DualEnergyFormalism;
      const interpolation_type saved_im = InterpolationMethod;
      const int saved_ci = ConservativeInterpolation;
      DualEnergyFormalism = FALSE;
      InterpolationMethod = SecondOrderA;
      ConservativeInterpolation = TRUE;

      const int p_parent = 0;
      const int p_child = (g_size > 1) ? 1 : 0;
      const int p_old_fine = (g_size > 2) ? 2 : 0;

      TopGridData meta{};
      for (int d = 0; d < MAX_DIMENSION; ++d) {
        meta.LeftFaceBoundaryCondition[d] = reflecting;
        meta.RightFaceBoundaryCondition[d] = reflecting;
      }

      int pdims[3] = {8 + 2 * ngh, 8 + 2 * ngh, 8 + 2 * ngh};
      int chdims[3] = {4 + 2 * ngh, 4 + 2 * ngh, 4 + 2 * ngh};
      FLOAT ple[3] = {FLOAT(0.0), FLOAT(0.0), FLOAT(0.0)};
      FLOAT pre[3] = {FLOAT(1.0), FLOAT(1.0), FLOAT(1.0)};
      FLOAT chle[3] = {FLOAT(0.25), FLOAT(0.25), FLOAT(0.25)};
      FLOAT chre[3] = {FLOAT(0.50), FLOAT(0.50), FLOAT(0.50)};
      FLOAT ofle[3] = {FLOAT(0.50), FLOAT(0.25), FLOAT(0.25)};
      FLOAT ofre[3] = {FLOAT(0.75), FLOAT(0.50), FLOAT(0.50)};

      grid parent_g, child_g, old_fine_g;
      parent_g.SetProcessorNumber(p_parent);
      child_g.SetProcessorNumber(p_child);
      old_fine_g.SetProcessorNumber(p_old_fine);
      parent_g.PrepareGrid(3, pdims, ple, pre, 0);
      child_g.PrepareGrid(3, chdims, chle, chre, 0);
      old_fine_g.PrepareGrid(3, chdims, ofle, ofre, 0);
      parent_g.SetTime(FLOAT(0.5));
      old_fine_g.SetTime(FLOAT(0.5));

      int mhd_ftypes[8] = {Density,   TotalEnergy, Velocity1, Velocity2,
                           Velocity3, Bfield1,     Bfield2,   Bfield3};
      auto init_mhd_grid = [&](grid &g, int owner) {
        g.AddFields(mhd_ftypes, 8);
        if (g_rank == owner) {
          g.AllocateMHDSlab(true);
          const int gsz = g.GetGridDimension(0) * g.GetGridDimension(1) * g.GetGridDimension(2);
          for (int q = 0; q < gsz; ++q) {
            g.AccessBaryonField(0)[q] = Real(2.0);
            g.AccessBaryonField(1)[q] = Real(20.0);
            g.AccessBaryonField(2)[q] = Real(0.0);
            g.AccessBaryonField(3)[q] = Real(0.0);
            g.AccessBaryonField(4)[q] = Real(0.0);
            g.AccessBaryonField(5)[q] = Real(3.25);
            g.AccessBaryonField(6)[q] = Real(3.25);
            g.AccessBaryonField(7)[q] = Real(3.25);
          }
          for (int f = 0; f < 3; ++f) {
            for (int q = 0; q < g.MagneticSize[f]; ++q) {
              g.MagneticField[f][q] = Real(3.25);
            }
          }
        }
      };
      init_mhd_grid(parent_g, p_parent);
      init_mhd_grid(old_fine_g, p_old_fine);
      child_g.InheritProperties(&parent_g);
      child_g.SetProcessorNumber(p_child);

      LevelHierarchyEntry old_fine_entry{};
      old_fine_entry.GridData = &old_fine_g;
      old_fine_entry.NextGridThisLevel = NULL;

      // Stage 3e-A: Parent -> Child prolongation
      CommunicationReceiveIndex = 0;
      CommunicationReceiveCurrentDependsOn = COMMUNICATION_NO_DEPENDENCE;
      CommunicationDirection = COMMUNICATION_POST_RECEIVE;
      check(child_g.InterpolateFieldValues(&parent_g, &old_fine_entry, &meta) == SUCCESS,
            "InterpolateFieldValues POST_RECEIVE succeeds");
      CommunicationDirection = COMMUNICATION_SEND;
      check(child_g.InterpolateFieldValues(&parent_g, &old_fine_entry, &meta) == SUCCESS,
            "InterpolateFieldValues SEND succeeds");
      check(CommunicationReceiveHandler() == SUCCESS,
            "InterpolateFieldValues receive handler succeeds");
      CommunicationDirection = COMMUNICATION_SEND_RECEIVE;

      // Stage 3e-B: OldFineGrid -> Child MHD_CIDFromParent + MHD_ProlongFinalize
      CommunicationReceiveIndex = 0;
      CommunicationReceiveCurrentDependsOn = COMMUNICATION_NO_DEPENDENCE;
      CommunicationDirection = COMMUNICATION_POST_RECEIVE;
      check(child_g.MHD_CIDFromParent(&old_fine_entry, &parent_g, &meta) == SUCCESS,
            "MHD_CIDFromParent POST_RECEIVE succeeds");
      enzo::mpi::ExchangeContext::global().chain_receives_in_post_order(0, true);
      CommunicationDirection = COMMUNICATION_SEND;
      check(child_g.MHD_CIDFromParent(&old_fine_entry, &parent_g, &meta) == SUCCESS,
            "MHD_CIDFromParent SEND succeeds");
      check(CommunicationReceiveHandler() == SUCCESS, "MHD_CIDFromParent receive handler succeeds");
      CommunicationDirection = COMMUNICATION_SEND_RECEIVE;
      if (g_rank == p_child) {
        check(child_g.MHD_ProlongFinalize() == SUCCESS, "MHD_ProlongFinalize succeeds");
        const int md0 = child_g.MagneticDims[0][0];
        const int md1 = child_g.MagneticDims[0][1];
        const Real bx_center =
            child_g.MagneticField[0][((ngh + 2) * md1 + (ngh + 2)) * md0 + (ngh + 2)];
        check(std::fabs(bx_center - Real(3.25)) < Real(1e-5),
              "2-stage non-blocking InterpolateFieldValues + MHD_CID reconstructs exact Bx");
      }

      DualEnergyFormalism = saved_de;
      InterpolationMethod = saved_im;
      ConservativeInterpolation = saved_ci;
    }

    RefineBy = saved_rb;
    HydroMethod = saved_hm;
    NumberOfGhostZones = saved_ngh;
    MHD_ProjectE = saved_pe;
    MHD_ProjectB = saved_pb;
    for (int d = 0; d < 3; ++d) {
      DomainLeftEdge[d] = saved_dle[d];
      DomainRightEdge[d] = saved_dre[d];
    }
  }
}

void test_check_for_stop_next() {
  char orig_cwd[1024] = "";
  if (getcwd(orig_cwd, sizeof(orig_cwd)) == nullptr) {
    check(false, "getcwd succeeded before CheckForStopNext test");
    return;
  }

  char tmpdir[256] = "/tmp/enzo_stopnext_ut_XXXXXX";
  int mk_ok = 1;
  if (MyProcessorNumber == ROOT_PROCESSOR) {
    if (mkdtemp(tmpdir) == nullptr) {
      mk_ok = 0;
    }
  }
  CommunicationBroadcastValue(&mk_ok, ROOT_PROCESSOR);
  check(mk_ok == 1, "mkdtemp succeeded on root processor");
  if (mk_ok != 1) {
    return;
  }
#ifdef USE_MPI
  MPI_Bcast(tmpdir, static_cast<int>(sizeof(tmpdir)), MPI_CHAR, ROOT_PROCESSOR, MPI_COMM_WORLD);
  MPI_Barrier(MPI_COMM_WORLD);
#endif

  if (chdir(tmpdir) != 0) {
    check(false, "chdir into stopNext scratch dir succeeded");
    return;
  }

  const int saved_fdo = FileDirectedOutput;
  TopGridData meta{};
  meta.CycleNumber = 7;

  if (MyProcessorNumber == ROOT_PROCESSOR) {
    FILE *fp = std::fopen("stopNext", "w");
    check(fp != nullptr, "created stopNext signal file");
    if (fp != nullptr) {
      std::fclose(fp);
    }
  }
  CommunicationBarrier();

  // 1. No output written this cycle: stopNext stays on disk and Stop stays FALSE.
  FileDirectedOutput = TRUE;
  meta.WroteData = FALSE;
  int stop = FALSE;
  int stopped_by_next = TRUE;
  check(CheckForStopNext(meta, FALSE, stop, stopped_by_next) == SUCCESS,
        "CheckForStopNext succeeds when WroteData == FALSE");
  check(stop == FALSE && stopped_by_next == FALSE, "stopNext ignored when WroteData == FALSE");
  if (MyProcessorNumber == ROOT_PROCESSOR) {
    check(access("stopNext", F_OK) == 0, "stopNext preserved when WroteData == FALSE");
  }

  // 2. Internal memory-fragmentation Restart dump: stopNext stays on disk.
  meta.WroteData = TRUE;
  stopped_by_next = TRUE;
  check(CheckForStopNext(meta, TRUE, stop, stopped_by_next) == SUCCESS,
        "CheckForStopNext succeeds when Restart == TRUE");
  check(stop == FALSE && stopped_by_next == FALSE,
        "stopNext not consumed by internal Restart dump");
  if (MyProcessorNumber == ROOT_PROCESSOR) {
    check(access("stopNext", F_OK) == 0, "stopNext preserved when Restart == TRUE");
  }

  // 3. FileDirectedOutput disabled: stopNext stays on disk.
  FileDirectedOutput = FALSE;
  stopped_by_next = TRUE;
  check(CheckForStopNext(meta, FALSE, stop, stopped_by_next) == SUCCESS,
        "CheckForStopNext succeeds when FileDirectedOutput == FALSE");
  check(stop == FALSE && stopped_by_next == FALSE,
        "stopNext ignored when FileDirectedOutput == FALSE");
  if (MyProcessorNumber == ROOT_PROCESSOR) {
    check(access("stopNext", F_OK) == 0, "stopNext preserved when FileDirectedOutput == FALSE");
  }
  CommunicationBarrier();

  // 4. Synchronized top-grid output with FileDirectedOutput == TRUE: unlinks stopNext and stops
  //    across all MPI ranks.
  FileDirectedOutput = TRUE;
  stopped_by_next = FALSE;
  check(CheckForStopNext(meta, FALSE, stop, stopped_by_next) == SUCCESS,
        "CheckForStopNext succeeds on synchronized output with stopNext");
  check(stop == TRUE && stopped_by_next == TRUE,
        "CheckForStopNext broadcasts Stop == TRUE and StoppedByStopNext == TRUE to all ranks");
  if (MyProcessorNumber == ROOT_PROCESSOR) {
    check(access("stopNext", F_OK) == -1, "stopNext unlinked after triggering stop");
  }
  CommunicationBarrier();

  // 5. Subsequent output after stopNext was unlinked (or canceled via rm stopNext): does not stop.
  stop = FALSE;
  stopped_by_next = TRUE;
  check(CheckForStopNext(meta, FALSE, stop, stopped_by_next) == SUCCESS,
        "CheckForStopNext succeeds when stopNext is absent");
  check(stop == FALSE && stopped_by_next == FALSE,
        "CheckForStopNext leaves Stop == FALSE when stopNext is absent");

  FileDirectedOutput = saved_fdo;
  if (MyProcessorNumber == ROOT_PROCESSOR) {
    unlink("stopNext");
  }
  CommunicationBarrier();
  check(chdir(orig_cwd) == 0, "restored original working directory");
  CommunicationBarrier();
  if (MyProcessorNumber == ROOT_PROCESSOR) {
    check(rmdir(tmpdir) == 0, "cleaned up stopNext scratch dir");
  }
}

void test_poll_file_directed_output_signals() {
  char orig_cwd[4096];
  check(getcwd(orig_cwd, sizeof(orig_cwd)) != nullptr, "getcwd succeeded for stopNow test");

  char tmpdir[256] = "/tmp/enzo_stopnow_test_XXXXXX";
  int mk_ok = 1;
  if (MyProcessorNumber == ROOT_PROCESSOR) {
    if (mkdtemp(tmpdir) == nullptr) {
      mk_ok = 0;
    }
  }
  CommunicationBroadcastValue(&mk_ok, ROOT_PROCESSOR);
  check(mk_ok == 1, "mkdtemp succeeded on root processor for stopNow test");
  if (mk_ok != 1) {
    return;
  }
#ifdef USE_MPI
  MPI_Bcast(tmpdir, static_cast<int>(sizeof(tmpdir)), MPI_CHAR, ROOT_PROCESSOR, MPI_COMM_WORLD);
  MPI_Barrier(MPI_COMM_WORLD);
#endif

  if (chdir(tmpdir) != 0) {
    check(false, "chdir into stopNow scratch dir succeeded");
    return;
  }

  auto touch_file_on_root = [](const char *fname) {
    if (MyProcessorNumber == ROOT_PROCESSOR) {
      FILE *fp = std::fopen(fname, "w");
      check(fp != nullptr, "created signal file on root");
      if (fp != nullptr) {
        std::fclose(fp);
      }
    }
    CommunicationBarrier();
  };

  const int saved_fdo = FileDirectedOutput;
  TopGridData meta{};
  meta.SubcycleSkipDataDump = 0;
  meta.SubcycleLastDataDump = 0;
  meta.SubcycleNumber = 5;

  // 1. FileDirectedOutput == FALSE: stopNow is ignored and stays on disk.
  touch_file_on_root("stopNow");
  FileDirectedOutput = FALSE;
  int write_out = FALSE, exit_enzo = FALSE, ckpt_dump = FALSE;
  check(PollFileDirectedOutputSignals(&meta, write_out, exit_enzo, ckpt_dump) == SUCCESS,
        "PollFileDirectedOutputSignals succeeds when FileDirectedOutput == FALSE");
  check(write_out == FALSE && exit_enzo == FALSE && ckpt_dump == FALSE,
        "stopNow ignored when FileDirectedOutput == FALSE");
  if (MyProcessorNumber == ROOT_PROCESSOR) {
    check(access("stopNow", F_OK) == 0, "stopNow preserved when FileDirectedOutput == FALSE");
  }
  CommunicationBarrier();

  // 2. stopNow with FileDirectedOutput == TRUE: triggers checkpoint dump + exit on all ranks.
  FileDirectedOutput = TRUE;
  write_out = FALSE;
  exit_enzo = FALSE;
  ckpt_dump = FALSE;
  check(PollFileDirectedOutputSignals(&meta, write_out, exit_enzo, ckpt_dump) == SUCCESS,
        "PollFileDirectedOutputSignals succeeds for stopNow");
  check(write_out == TRUE && exit_enzo == TRUE && ckpt_dump == TRUE,
        "stopNow sets WriteOutput=TRUE, ExitEnzo=TRUE, and CheckpointDump=TRUE on all ranks");
  if (MyProcessorNumber == ROOT_PROCESSOR) {
    check(access("stopNow", F_OK) == -1, "stopNow unlinked after triggering checkpoint stop");
  }
  CommunicationBarrier();

  // 3. outputNow: triggers interpolated output (CheckpointDump remains FALSE, ExitEnzo FALSE).
  touch_file_on_root("outputNow");
  write_out = FALSE;
  exit_enzo = FALSE;
  ckpt_dump = FALSE;
  check(PollFileDirectedOutputSignals(&meta, write_out, exit_enzo, ckpt_dump) == SUCCESS,
        "PollFileDirectedOutputSignals succeeds for outputNow");
  check(write_out == TRUE && exit_enzo == FALSE && ckpt_dump == FALSE,
        "outputNow sets WriteOutput=TRUE with ExitEnzo=FALSE and CheckpointDump=FALSE");
  if (MyProcessorNumber == ROOT_PROCESSOR) {
    check(access("outputNow", F_OK) == -1, "outputNow unlinked after triggering output");
  }
  CommunicationBarrier();

  // 4. checkpointDump: triggers checkpoint output without exiting.
  touch_file_on_root("checkpointDump");
  write_out = FALSE;
  exit_enzo = FALSE;
  ckpt_dump = FALSE;
  check(PollFileDirectedOutputSignals(&meta, write_out, exit_enzo, ckpt_dump) == SUCCESS,
        "PollFileDirectedOutputSignals succeeds for checkpointDump");
  check(write_out == TRUE && exit_enzo == FALSE && ckpt_dump == TRUE,
        "checkpointDump sets WriteOutput=TRUE, CheckpointDump=TRUE, and ExitEnzo=FALSE");
  if (MyProcessorNumber == ROOT_PROCESSOR) {
    check(access("checkpointDump", F_OK) == -1, "checkpointDump unlinked after triggering dump");
  }
  CommunicationBarrier();

  // 5. No signal files present: flags remain FALSE.
  write_out = FALSE;
  exit_enzo = FALSE;
  ckpt_dump = FALSE;
  check(PollFileDirectedOutputSignals(&meta, write_out, exit_enzo, ckpt_dump) == SUCCESS,
        "PollFileDirectedOutputSignals succeeds when no signal files exist");
  check(write_out == FALSE && exit_enzo == FALSE && ckpt_dump == FALSE,
        "all signal flags remain FALSE when no signal files exist");

  FileDirectedOutput = saved_fdo;
  if (MyProcessorNumber == ROOT_PROCESSOR) {
    unlink("stopNow");
    unlink("outputNow");
    unlink("checkpointDump");
  }
  CommunicationBarrier();
  check(chdir(orig_cwd) == 0, "restored original working directory after stopNow test");
  CommunicationBarrier();
  if (MyProcessorNumber == ROOT_PROCESSOR) {
    check(rmdir(tmpdir) == 0, "cleaned up stopNow scratch dir");
  }
}

// Verifies epoch-isolated known_peer_exchange_p2p (multi-epoch, ascending src_rank),
// persistent isend_init_large / irecv_init_large reuse, and PhotonAsyncSession
// reset_for_reuse() Mattern termination across repeated cascades.
void test_known_peer_p2p_and_persistent_large() {
#ifdef USE_MPI
  if (g_size >= 2) {
    // 1. Back-to-back multi-epoch known_peer_exchange_p2p on overlapping peer sets.
    for (int ep = 0; ep < 4; ++ep) {
      std::map<int, std::vector<int>> sends;
      for (int dst = 0; dst < g_size; ++dst) {
        if (dst == g_rank) {
          continue;
        }
        sends[dst] = {ep * 10000 + g_rank * 100 + dst, ep + 1};
      }
      std::vector<int> seen_srcs;
      bool ok = true;
      enzo::mpi::known_peer_exchange_p2p<int>(
          sends, g_size - 1, enzo::mpi::Tag::kKnownPeerP2p, MPI_COMM_WORLD,
          [&](int src, const int *data, std::size_t count) {
            seen_srcs.push_back(src);
            if (count != 2 || data[0] != ep * 10000 + src * 100 + g_rank || data[1] != ep + 1) {
              ok = false;
            }
          });
      bool sorted_ok = (static_cast<int>(seen_srcs.size()) == g_size - 1);
      for (std::size_t i = 1; i < seen_srcs.size(); ++i) {
        if (seen_srcs[i] <= seen_srcs[i - 1]) {
          sorted_ok = false;
        }
      }
      check(ok && sorted_ok,
            "known_peer_exchange_p2p delivers ascending src_rank with zero epoch collision");
    }

    // 1b. Multi-chunk known_peer_exchange_p2p exercising <, ==, and > chunk_limit payloads.
    {
      constexpr std::size_t kTestChunk = 5;
      const std::size_t sizes[4] = {3, kTestChunk, 2 * kTestChunk, 2 * kTestChunk + 3};
      std::map<int, std::vector<int>> sends;
      for (int dst = 0; dst < g_size; ++dst) {
        if (dst == g_rank) {
          continue;
        }
        const std::size_t n = sizes[(g_rank + dst) % 4];
        auto &v = sends[dst];
        v.resize(n);
        for (std::size_t k = 0; k < n; ++k) {
          v[k] = g_rank * 10000 + dst * 100 + static_cast<int>(k);
        }
      }
      std::vector<int> seen_srcs;
      bool chunk_ok = true;
      enzo::mpi::known_peer_exchange_p2p<int>(
          sends, g_size - 1, enzo::mpi::Tag::kKnownPeerP2p, MPI_COMM_WORLD,
          [&](int src, const int *data, std::size_t count) {
            seen_srcs.push_back(src);
            const std::size_t exp_n = sizes[(src + g_rank) % 4];
            if (count != exp_n) {
              chunk_ok = false;
              return;
            }
            for (std::size_t k = 0; k < exp_n; ++k) {
              if (data[k] != src * 10000 + g_rank * 100 + static_cast<int>(k)) {
                chunk_ok = false;
                break;
              }
            }
          },
          kTestChunk);
      check(chunk_ok && static_cast<int>(seen_srcs.size()) == g_size - 1,
            "known_peer_exchange_p2p multi-chunk reassembly matches exact payloads");
    }

    // 2. Persistent isend_init_large / irecv_init_large across 3 start/wait cycles.
    const int send_peer = (g_rank + 1) % g_size;
    const int recv_peer = (g_rank + g_size - 1) % g_size;
    const std::size_t n_elems = 128;
    std::vector<double> send_buf(n_elems, 0.0);
    std::vector<double> recv_buf(n_elems, -1.0);
    std::vector<MPI_Request> sreqs;
    std::vector<MPI_Request> rreqs;
    enzo::mpi::irecv_init_large(recv_buf.data(), n_elems, MPI_DOUBLE, recv_peer, 22701,
                                MPI_COMM_WORLD, rreqs);
    enzo::mpi::isend_init_large(send_buf.data(), n_elems, MPI_DOUBLE, send_peer, 22701,
                                MPI_COMM_WORLD, sreqs);
    bool persist_ok = true;
    for (int cyc = 0; cyc < 3; ++cyc) {
      for (std::size_t i = 0; i < n_elems; ++i) {
        send_buf[i] = static_cast<double>(cyc * 1000 + g_rank * 10 + static_cast<int>(i));
      }
      MPI_Startall(static_cast<int>(rreqs.size()), rreqs.data());
      MPI_Startall(static_cast<int>(sreqs.size()), sreqs.data());
      MPI_Waitall(static_cast<int>(sreqs.size()), sreqs.data(), MPI_STATUSES_IGNORE);
      MPI_Waitall(static_cast<int>(rreqs.size()), rreqs.data(), MPI_STATUSES_IGNORE);
      for (std::size_t i = 0; i < n_elems; ++i) {
        const double exp = static_cast<double>(cyc * 1000 + recv_peer * 10 + static_cast<int>(i));
        if (recv_buf[i] != exp) {
          persist_ok = false;
        }
      }
    }
    for (MPI_Request &r : sreqs) {
      MPI_Request_free(&r);
    }
    for (MPI_Request &r : rreqs) {
      MPI_Request_free(&r);
    }
    check(persist_ok, "isend_init_large/irecv_init_large reusable across multiple cycles");
  }

  // 3. PhotonAsyncSession Mattern double-snapshot termination across reset_for_reuse().
  {
    enzo::mpi::PhotonAsyncSession sess(22702, MPI_COMM_WORLD);
    for (int round = 0; round < 3; ++round) {
      int seen = 0;
      std::vector<RemotePhotonPacket> init_out;
      if (g_size > 1) {
        RemotePhotonPacket rp{};
        rp.ToProcessor = (g_rank + 1) % g_size;
        rp.pkt.PausedPhoton = FALSE;
        rp.pkt.ToLevel = 0;
        rp.pkt.ToGrid = round;
        rp.pkt.buffer.Type = 1;
        init_out.push_back(rp);
        sess.post_outgoing(init_out);
      }
      bool forwarded = (g_size <= 1);
      auto on_pkt = [&](const GroupPhotonList &gp) {
        ++seen;
        if (!forwarded && gp.ToGrid == round) {
          forwarded = true;
          RemotePhotonPacket hop{};
          hop.ToProcessor = (g_rank + 1) % g_size;
          hop.pkt.PausedPhoton = TRUE;
          hop.pkt.ToLevel = 0;
          hop.pkt.ToGrid = round + 100;
          std::vector<RemotePhotonPacket> hops = {hop};
          sess.post_outgoing(hops);
        }
      };
      for (;;) {
        const auto st = sess.step_consensus(false, 0, on_pkt);
        if (st == enzo::mpi::ConsensusStatus::kDone) {
          break;
        }
        if (st == enzo::mpi::ConsensusStatus::kError) {
          check(false, "PhotonAsyncSession Mattern cascade returned error");
          break;
        }
      }
      int global_seen = 0;
      MPI_Allreduce(&seen, &global_seen, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
      const int expected = (g_size > 1) ? (2 * g_size) : 0;
      check(global_seen == expected, "PhotonAsyncSession Mattern termination exact across reuse");
      sess.reset_for_reuse();
    }
  }
#endif
}

int main(int argc, char *argv[]) {
#ifdef USE_MPI
  MPI_Init(&argc, &argv);
  MPI_Comm_rank(MPI_COMM_WORLD, &g_rank);
  MPI_Comm_size(MPI_COMM_WORLD, &g_size);
#else
  [[maybe_unused]] int a = argc;
  [[maybe_unused]] char **b = argv;
#endif
  MyProcessorNumber = g_rank;
  NumberOfProcessors = g_size;
  CommunicationDirection = COMMUNICATION_SEND_RECEIVE;
  CommunicationReceiveCurrentDependsOn = COMMUNICATION_NO_DEPENDENCE;
  CommunicationReceiveIndex = 0;

  enzo::mpi::Topology::instance().initialize();

  test_topology_and_types();
  test_exchange_context();
  test_async_collectives_and_large_count();
  test_sparse_nbx();
  test_enzo_vector_periodic();
  test_photon_async_session();
  test_pr8_collectives_and_vector_norms();
  test_star_cache_and_sparse_counts();
  test_scoped_neighborhood_and_persistent();
  test_fof_nonblocking_primitives();
  test_unified_communication_transpose();
  test_pr10f_nonblocking_combine_and_failfast();
  test_check_for_stop_next();
  test_poll_file_directed_output_signals();
  test_known_peer_p2p_and_persistent_large();

  enzo::mpi::invalidate_level_neighborhood_plans();
  enzo::mpi::Topology::instance().finalize();

#ifdef USE_MPI
  int global_fail = 0;
  MPI_Allreduce(&g_failures, &global_fail, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
  if (g_rank == 0) {
    enzo::print("test_mpi3_comm ({} ranks): {}\n", g_size, global_fail == 0 ? "PASS" : "FAIL");
  }
  MPI_Finalize();
  return (global_fail == 0) ? 0 : 1;
#else
  enzo::print("test_mpi3_comm (serial): {}\n", g_failures == 0 ? "PASS" : "FAIL");
  return (g_failures == 0) ? 0 : 1;
#endif
}
