/***********************************************************************
/
/  LOAD BALANCING 5 FINE-GRAINED TELEMETRY
/
************************************************************************/

#include "lb/EnzoLB5Diag.h"

#include <algorithm>
#include <array>
#include <atomic>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <mutex>
#include <string>
#include <unordered_map>
#include <utility>

namespace enzo::lb5diag {

namespace {

inline constexpr int kMaxLevels = 32;
inline constexpr std::size_t kFlushThresholdBytes = 2u * 1024u * 1024u;

const char *kCommCatNames[COMM_COUNT] = {"EL_StarIF_local",
                                         "EL_StarIF_comm",
                                         "SBC_Parent",
                                         "SBC_Sib",
                                         "PDF_Pot_local",
                                         "PDF_Pot_comm",
                                         "RH_Collect",
                                         "RH_CopyOld",
                                         "EL_Hydro",
                                         "RT_Total",
                                         "RT_Transport",
                                         "RT_Overlay_Setup",
                                         "RT_Overlay_Refresh",
                                         "RT_Overlay_Bcast",
                                         "RT_Overlay_Emit",
                                         "RT_Overlay_Record",
                                         "RT_Overlay_Teardown",
                                         "MPI_Isend",
                                         "MPI_Imrecv",
                                         "MPI_Waitall",
                                         "MPI_Allgather",
                                         "MPI_Allreduce",
                                         "MPI_Reduce",
                                         "MPI_Bcast"};

struct CommBucket {
  std::atomic<std::uint64_t> count{0};
  std::atomic<std::uint64_t> bytes{0};
  std::mutex time_mtx;
  double time_s = 0.0;
};

struct DiagState {
  std::once_flag init_once;
  std::atomic<int> init_flag{-1};
  std::string dir;
  int rank = 0;
  int numa_id = 0;
  int cycle = 0;
  double sim_time = 0.0;
  std::atomic<int> cur_level{0};

  std::mutex mtx;
  std::string rebal_buf;
  std::string kalman_buf;
  std::string grid_buf;
  std::string place_buf;
  bool rebal_hdr = false;
  bool kalman_hdr = false;
  bool grid_hdr = false;
  bool place_hdr = false;

  std::array<int, kMaxLevels> rebal_call_idx{};
  std::array<int, kMaxLevels> kalman_update_idx{};
  std::unordered_map<const void *, std::pair<double, int>> grid_lb_meta;

  std::array<std::array<CommBucket, kMaxLevels>, COMM_COUNT> comm{};

  // Lazily reads `ENZO_LB5_DIAG_DIR` once via `std::call_once`, publishing `init_flag` with
  // release/acquire ordering so disabled hooks skip locking and environment lookups.
  bool check_enabled() noexcept {
    std::call_once(init_once, [this]() noexcept {
      const char *env = std::getenv("ENZO_LB5_DIAG_DIR");
      if (env != nullptr && env[0] != '\0') {
        dir = env;
        init_flag.store(1, std::memory_order_release);
      } else {
        init_flag.store(0, std::memory_order_release);
      }
    });
    return init_flag.load(std::memory_order_acquire) == 1;
  }

  // Writes `buf` to `path` (`"w"` plus `header` on first flush, `"a"` thereafter) and clears
  // `buf` even if `std::fopen` fails to bound memory. Caller must hold `DiagState::mtx`.
  void write_file(const std::string &path, const char *header, bool &hdr_written,
                  std::string &buf) {
    if (buf.empty()) {
      return;
    }
    const char *mode = hdr_written ? "a" : "w";
    FILE *fp = std::fopen(path.c_str(), mode);
    if (fp == nullptr) {
      buf.clear();
      return;
    }
    if (!hdr_written && header != nullptr) {
      std::fputs(header, fp);
      hdr_written = true;
    }
    std::fwrite(buf.data(), 1, buf.size(), fp);
    std::fclose(fp);
    buf.clear();
  }
};

DiagState &state() noexcept {
  static DiagState s;
  return s;
}

std::string make_rank_path(const std::string &dir, const char *stem, int rank) {
  char name[128];
  std::snprintf(name, sizeof(name), "/%s_rank%02d.csv", stem, rank);
  return dir + name;
}

constexpr const char *kRebalHeader =
    "cycle,level,sim_time,call_idx,num_grids,M_active,total_ranks,imb_est,max_load,mean_load,"
    "moved,parent_coloc_rank,parent_coloc_numa,parent_coloc_node,pre_place,solve_ms,move_ms,"
    "fallback_reason,"
    "parent_cut_rank_before,parent_cut_numa_before,parent_cut_node_before,"
    "parent_cut_rank_after,parent_cut_numa_after,parent_cut_node_after,"
    "sib_cut_rank_before,sib_cut_numa_before,sib_cut_node_before,"
    "sib_cut_rank_after,sib_cut_numa_after,sib_cut_node_after,"
    "comm_bytes_rank_before,comm_bytes_numa_before,comm_bytes_node_before,"
    "comm_bytes_rank_after,comm_bytes_numa_after,comm_bytes_node_after,"
    "est_comm_sec_before,est_comm_sec_after\n";

constexpr const char *kKalmanHeader =
    "cycle,level,sim_time,update_idx,num_samples,calibrated,cold_started,"
    "n_bar,tot_grids,tot_eff_cells,"
    "theta_0_before,theta_cell_before,theta_part_before,theta_ap_before,last_mean_cells_before,"
    "P00_before,P01_before,P11_before,P_part_before,P_ap_before,"
    "theta_0_after,theta_cell_after,theta_part_after,theta_ap_after,last_mean_cells_after,"
    "P00_after,P01_after,P11_after,P_part_after,P_ap_after,"
    "pred_mesh_sec,meas_mesh_sec,innov_mesh_sec,last_k0_mesh,last_k1_mesh,"
    "pred_part_sec,meas_part_sec,innov_part_sec,last_k_part,"
    "pred_ap_sec,meas_ap_sec,innov_ap_sec,last_k_ap,"
    "num_part_leaf,num_ap_leaf\n";

constexpr const char *kGridHeader =
    "cycle,level,grid_id,owner_rank,numa_id,parent_id,parent_rank,"
    "active_cells,ghost_cells,num_particles,num_stars,predicted_cost,"
    "actual_hydro_s,actual_pot_s,actual_cool_s,actual_star_s,actual_total_s,moved_last_lb\n";

constexpr const char *kPlaceHeader =
    "cycle,level,call_idx,grid_id,owner_rank,numa_id,node_id,old_proc,parent_id,parent_rank,"
    "root_subtree_proc,active_cells,num_particles,num_stars,eta_inh,var_inh,"
    "predicted_work_sec,mem_bytes,moved\n";

constexpr const char *kCommHeader = "rank,numa_id,level,category,count,bytes,total_sec\n";

}  // namespace

bool enabled() noexcept {
  return state().check_enabled();
}

// Updates rank, NUMA domain ID, cycle, and simulation time under `DiagState::mtx` when enabled.
// Host-only, thread-safe, noexcept, no MPI.
void set_context(int rank, int numa_id, int cycle, double sim_time) noexcept {
  DiagState &s = state();
  if (!s.check_enabled()) {
    return;
  }
  std::lock_guard<std::mutex> lock(s.mtx);
  s.rank = rank;
  s.numa_id = numa_id;
  s.cycle = cycle;
  s.sim_time = sim_time;
}

// Updates current cycle and simulation time under `DiagState::mtx` when telemetry is enabled.
// Host-only, thread-safe, noexcept, no MPI.
void set_cycle_time(int cycle, double sim_time) noexcept {
  DiagState &s = state();
  if (!s.check_enabled()) {
    return;
  }
  std::lock_guard<std::mutex> lock(s.mtx);
  s.cycle = cycle;
  s.sim_time = sim_time;
}

// Records last predicted compute cost (s) and migration flag keyed by opaque `grid *` pointer
// under `DiagState::mtx`. No-op when disabled or when `grid_ptr` is null.
void set_grid_lb_meta(const void *grid_ptr, double predicted_cost, int moved_last_lb) noexcept {
  DiagState &s = state();
  if (!s.check_enabled() || grid_ptr == nullptr) {
    return;
  }
  std::lock_guard<std::mutex> lock(s.mtx);
  s.grid_lb_meta[grid_ptr] = std::make_pair(predicted_cost, moved_last_lb);
}

// Looks up predicted cost (s) and migration flag for `grid_ptr` under `DiagState::mtx`.
// Zero-initializes both outputs when disabled, null, or not found.
void get_grid_lb_meta(const void *grid_ptr, double &predicted_cost_out,
                      int &moved_last_lb_out) noexcept {
  predicted_cost_out = 0.0;
  moved_last_lb_out = 0;
  DiagState &s = state();
  if (!s.check_enabled() || grid_ptr == nullptr) {
    return;
  }
  std::lock_guard<std::mutex> lock(s.mtx);
  auto it = s.grid_lb_meta.find(grid_ptr);
  if (it != s.grid_lb_meta.end()) {
    predicted_cost_out = it->second.first;
    moved_last_lb_out = it->second.second;
  }
}

// Clears the `grid_lb_meta` pointer map under `DiagState::mtx` (must run on teardown/rebuild
// before freed `grid *` addresses can be reused). No-op when disabled.
void clear_grid_lb_meta() noexcept {
  DiagState &s = state();
  if (!s.check_enabled()) {
    return;
  }
  std::lock_guard<std::mutex> lock(s.mtx);
  s.grid_lb_meta.clear();
}

int next_rebalance_call_idx(int level) noexcept {
  DiagState &s = state();
  const int lv = std::clamp(level, 0, kMaxLevels - 1);
  std::lock_guard<std::mutex> lock(s.mtx);
  return s.rebal_call_idx[static_cast<std::size_t>(lv)]++;
}

int next_kalman_update_idx(int level) noexcept {
  DiagState &s = state();
  const int lv = std::clamp(level, 0, kMaxLevels - 1);
  std::lock_guard<std::mutex> lock(s.mtx);
  return s.kalman_update_idx[static_cast<std::size_t>(lv)]++;
}

void set_current_level(int level) noexcept {
  DiagState &s = state();
  if (!s.check_enabled()) {
    return;
  }
  s.cur_level.store(std::clamp(level, 0, kMaxLevels - 1), std::memory_order_relaxed);
}

int current_level() noexcept {
  return state().cur_level.load(std::memory_order_relaxed);
}

// Formats one `RebalanceEventRow` into `lb_rebalance_events.csv` under `DiagState::mtx`,
// using `"none"` for null `fallback_reason` and flushing at `kFlushThresholdBytes` (2 MiB).
// No-op when `ENZO_LB5_DIAG_DIR` is unset; host-only, thread-safe, no MPI.
void record_rebalance_event(const RebalanceEventRow &r) {
  DiagState &s = state();
  if (!s.check_enabled()) {
    return;
  }
  char line[1024];
  const int n = std::snprintf(
      line, sizeof(line),
      "%d,%d,%.9g,%d,%d,%d,%d,%.6f,%.6e,%.6e,%d,%.2f,%.2f,%.2f,%d,%.4f,%.4f,%s,"
      "%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,"
      "%.3e,%.3e,%.3e,%.3e,%.3e,%.3e,%.6e,%.6e\n",
      r.cycle, r.level, r.sim_time, r.call_idx, r.num_grids, r.m_active, r.total_ranks, r.imb_est,
      r.max_load, r.mean_load, r.moved, r.parent_coloc_rank, r.parent_coloc_numa,
      r.parent_coloc_node, r.pre_place, r.solve_ms, r.move_ms,
      (r.fallback_reason != nullptr) ? r.fallback_reason : "none", r.parent_cut_rank_before,
      r.parent_cut_numa_before, r.parent_cut_node_before, r.parent_cut_rank_after,
      r.parent_cut_numa_after, r.parent_cut_node_after, r.sib_cut_rank_before,
      r.sib_cut_numa_before, r.sib_cut_node_before, r.sib_cut_rank_after, r.sib_cut_numa_after,
      r.sib_cut_node_after, r.comm_bytes_rank_before, r.comm_bytes_numa_before,
      r.comm_bytes_node_before, r.comm_bytes_rank_after, r.comm_bytes_numa_after,
      r.comm_bytes_node_after, r.est_comm_sec_before, r.est_comm_sec_after);
  if (n <= 0) {
    return;
  }
  std::lock_guard<std::mutex> lock(s.mtx);
  s.rebal_buf.append(line, static_cast<std::size_t>(std::min<int>(n, sizeof(line) - 1)));
  if (s.rebal_buf.size() >= kFlushThresholdBytes) {
    s.write_file(s.dir + "/lb_rebalance_events.csv", kRebalHeader, s.rebal_hdr, s.rebal_buf);
  }
}

// Formats pre/post Scale-1 Kalman state, covariance, predictions, innovations, and gains from
// `KalmanTraceRow` into `kalman_filter_trace.csv` under `DiagState::mtx`, flushing at
// `kFlushThresholdBytes` (2 MiB). No-op when disabled; host-only, thread-safe, no MPI.
void record_kalman_trace(const KalmanTraceRow &r) {
  DiagState &s = state();
  if (!s.check_enabled()) {
    return;
  }
  char line[1536];
  const int n = std::snprintf(
      line, sizeof(line),
      "%d,%d,%.9g,%d,%d,%d,%d,%.3f,%.1f,%.3e,"
      "%.6e,%.6e,%.6e,%.6e,%.3f,%.6e,%.6e,%.6e,%.6e,%.6e,"
      "%.6e,%.6e,%.6e,%.6e,%.3f,%.6e,%.6e,%.6e,%.6e,%.6e,"
      "%.6e,%.6e,%.6e,%.6e,%.6e,"
      "%.6e,%.6e,%.6e,%.6e,"
      "%.6e,%.6e,%.6e,%.6e,"
      "%.1f,%.1f\n",
      r.cycle, r.level, r.sim_time, r.update_idx, r.num_samples, r.calibrated, r.cold_started,
      r.n_bar, r.tot_grids, r.tot_eff_cells, r.theta_0_before, r.theta_cell_before,
      r.theta_part_before, r.theta_ap_before, r.last_mean_cells_before, r.p00_before, r.p01_before,
      r.p11_before, r.p_part_before, r.p_ap_before, r.theta_0_after, r.theta_cell_after,
      r.theta_part_after, r.theta_ap_after, r.last_mean_cells_after, r.p00_after, r.p01_after,
      r.p11_after, r.p_part_after, r.p_ap_after, r.pred_mesh_sec, r.meas_mesh_sec, r.innov_mesh_sec,
      r.last_k0_mesh, r.last_k1_mesh, r.pred_part_sec, r.meas_part_sec, r.innov_part_sec,
      r.last_k_part, r.pred_ap_sec, r.meas_ap_sec, r.innov_ap_sec, r.last_k_ap, r.num_part_leaf,
      r.num_ap_leaf);
  if (n <= 0) {
    return;
  }
  std::lock_guard<std::mutex> lock(s.mtx);
  s.kalman_buf.append(line, static_cast<std::size_t>(std::min<int>(n, sizeof(line) - 1)));
  if (s.kalman_buf.size() >= kFlushThresholdBytes) {
    s.write_file(s.dir + "/kalman_filter_trace.csv", kKalmanHeader, s.kalman_hdr, s.kalman_buf);
  }
}

// Formats per-grid phase timings (hydro, potential, cooling, star, total seconds) and metadata
// into `grid_timings_rankXX.csv` under `DiagState::mtx`, flushing at `kFlushThresholdBytes`
// (2 MiB). No-op when disabled; host-only, thread-safe, no MPI.
void record_grid_timing(const GridTimingRow &r) {
  DiagState &s = state();
  if (!s.check_enabled()) {
    return;
  }
  char line[512];
  const int n = std::snprintf(
      line, sizeof(line),
      "%d,%d,%d,%d,%d,%d,%d,%lld,%lld,%lld,%lld,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,%d\n", r.cycle,
      r.level, r.grid_id, r.owner_rank, r.numa_id, r.parent_id, r.parent_rank,
      static_cast<long long>(r.active_cells), static_cast<long long>(r.ghost_cells),
      static_cast<long long>(r.num_particles), static_cast<long long>(r.num_stars),
      r.predicted_cost, r.actual_hydro_s, r.actual_pot_s, r.actual_cool_s, r.actual_star_s,
      r.actual_total_s, r.moved_last_lb);
  if (n <= 0) {
    return;
  }
  std::lock_guard<std::mutex> lock(s.mtx);
  s.grid_buf.append(line, static_cast<std::size_t>(std::min<int>(n, sizeof(line) - 1)));
  if (s.grid_buf.size() >= kFlushThresholdBytes) {
    s.write_file(make_rank_path(s.dir, "grid_timings", s.rank), kGridHeader, s.grid_hdr,
                 s.grid_buf);
  }
}

// Formats post-rebalance grid ownership, topology IDs, inherited stiffness (eta_inh, var_inh),
// predicted work (s), and memory (bytes) into `lb_grid_placement_rankXX.csv` under
// `DiagState::mtx`, flushing at `kFlushThresholdBytes` (2 MiB). No-op if disabled; thread-safe.
void record_grid_placement(const GridPlacementRow &r) {
  DiagState &s = state();
  if (!s.check_enabled()) {
    return;
  }
  char line[512];
  const int n = std::snprintf(
      line, sizeof(line),
      "%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%lld,%lld,%lld,%.4f,%.4f,%.6e,%.3e,%d\n", r.cycle, r.level,
      r.call_idx, r.grid_id, r.owner_rank, r.numa_id, r.node_id, r.old_proc, r.parent_id,
      r.parent_rank, r.root_subtree_proc, static_cast<long long>(r.active_cells),
      static_cast<long long>(r.num_particles), static_cast<long long>(r.num_stars), r.eta_inh,
      r.var_inh, r.predicted_work_sec, r.mem_bytes, r.moved);
  if (n <= 0) {
    return;
  }
  std::lock_guard<std::mutex> lock(s.mtx);
  s.place_buf.append(line, static_cast<std::size_t>(std::min<int>(n, sizeof(line) - 1)));
  if (s.place_buf.size() >= kFlushThresholdBytes) {
    s.write_file(make_rank_path(s.dir, "lb_grid_placement", s.rank), kPlaceHeader, s.place_hdr,
                 s.place_buf);
  }
}

// Atomically increments relaxed `count`/`bytes` counters for `(cat, clamp(level))` and adds
// positive `elapsed_s` (s) under the bucket's `time_mtx`. No-op when disabled or `cat` invalid.
void add_comm_stat(int cat, int level, double elapsed_s, std::uint64_t bytes,
                   std::uint64_t count) noexcept {
  DiagState &s = state();
  if (!s.check_enabled() || cat < 0 || cat >= COMM_COUNT) {
    return;
  }
  const int lv = std::clamp(level, 0, kMaxLevels - 1);
  CommBucket &b = s.comm[static_cast<std::size_t>(cat)][static_cast<std::size_t>(lv)];
  b.count.fetch_add(count, std::memory_order_relaxed);
  if (bytes > 0) {
    b.bytes.fetch_add(bytes, std::memory_order_relaxed);
  }
  if (elapsed_s > 0.0) {
    std::lock_guard<std::mutex> lock(b.time_mtx);
    b.time_s += elapsed_s;
  }
}

// Flushes all four CSV buffers plus non-empty `(category, level)` communication buckets into
// `rank_comm_rankXX.csv` (always rewriting the header via `dummy_hdr = false`).
// Locks `DiagState::mtx` and briefly locks each bucket's `time_mtx` to snapshot elapsed time.
// No-op when disabled; host-only, thread-safe, no MPI.
void flush_all() {
  DiagState &s = state();
  if (!s.check_enabled()) {
    return;
  }
  std::lock_guard<std::mutex> lock(s.mtx);
  s.write_file(s.dir + "/lb_rebalance_events.csv", kRebalHeader, s.rebal_hdr, s.rebal_buf);
  s.write_file(s.dir + "/kalman_filter_trace.csv", kKalmanHeader, s.kalman_hdr, s.kalman_buf);
  s.write_file(make_rank_path(s.dir, "grid_timings", s.rank), kGridHeader, s.grid_hdr, s.grid_buf);
  s.write_file(make_rank_path(s.dir, "lb_grid_placement", s.rank), kPlaceHeader, s.place_hdr,
               s.place_buf);

  // Snapshot each bucket's `time_mtx` briefly so bucket locks are never held across file I/O;
  // `rank_comm` overwrites with a fresh header on every flush (`dummy_hdr = false`).
  std::string comm_buf;
  comm_buf.reserve(4096);
  for (int c = 0; c < COMM_COUNT; ++c) {
    for (int lv = 0; lv < kMaxLevels; ++lv) {
      CommBucket &b = s.comm[static_cast<std::size_t>(c)][static_cast<std::size_t>(lv)];
      const std::uint64_t cnt = b.count.load(std::memory_order_relaxed);
      const std::uint64_t byt = b.bytes.load(std::memory_order_relaxed);
      double t = 0.0;
      {
        std::lock_guard<std::mutex> lk(b.time_mtx);
        t = b.time_s;
      }
      if (cnt == 0 && byt == 0 && t == 0.0) {
        continue;
      }
      char line[256];
      const int n =
          std::snprintf(line, sizeof(line), "%d,%d,%d,%s,%llu,%llu,%.6e\n", s.rank, s.numa_id, lv,
                        kCommCatNames[c], static_cast<unsigned long long>(cnt),
                        static_cast<unsigned long long>(byt), t);
      if (n > 0) {
        comm_buf.append(line, static_cast<std::size_t>(std::min<int>(n, sizeof(line) - 1)));
      }
    }
  }
  if (!comm_buf.empty()) {
    bool dummy_hdr = false;
    s.write_file(make_rank_path(s.dir, "rank_comm", s.rank), kCommHeader, dummy_hdr, comm_buf);
  }
}

}  // namespace enzo::lb5diag
