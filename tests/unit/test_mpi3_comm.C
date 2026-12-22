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
#include "mpi/EnzoMpiSparseNBX.h"
#include "mpi/EnzoMpiNeighborhood.h"
#include "mpi/EnzoMpiAsyncRT.h"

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
        sess.note_local_work();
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
          sess.note_local_work();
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
