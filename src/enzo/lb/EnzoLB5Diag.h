/***********************************************************************
/
/  LOAD BALANCING 5 FINE-GRAINED TELEMETRY (diag/lb5-telemetry-17589363)
/
/  PURPOSE:
/    Header-firewalled, env-gated (ENZO_LB5_DIAG_DIR) CSV telemetry for:
/      1. lb_rebalance_events.csv       (rank 0, per LB=5 call / level)
/      2. kalman_filter_trace.csv       (rank 0, per Kalman update step)
/      3. grid_timings_rankXX.csv       (per rank, per local grid / step)
/      4. lb_grid_placement_rank00.csv  (rank 0, post-rebalance snapshot)
/      5. rank_comm_rankXX.csv          (per rank, per level comm/sync/MPI)
/
/    When ENZO_LB5_DIAG_DIR is unset or empty, every hook is a single
/    branch on a cached bool with zero I/O and zero heap allocation.
/
************************************************************************/

#ifndef ENZO_LB5_DIAG_H_
#define ENZO_LB5_DIAG_H_

#include <cstddef>
#include <cstdint>
#include <string>

namespace enzo::lb5diag {

bool enabled() noexcept;
void set_context(int rank, int numa_id, int cycle, double sim_time) noexcept;
void set_cycle_time(int cycle, double sim_time) noexcept;
void set_grid_lb_meta(const void *grid_ptr, double predicted_cost, int moved_last_lb) noexcept;
void get_grid_lb_meta(const void *grid_ptr, double &predicted_cost_out,
                      int &moved_last_lb_out) noexcept;
void clear_grid_lb_meta() noexcept;
int next_rebalance_call_idx(int level) noexcept;
int next_kalman_update_idx(int level) noexcept;

struct RebalanceEventRow {
  int cycle = 0;
  int level = 0;
  double sim_time = 0.0;
  int call_idx = 0;
  int num_grids = 0;
  int m_active = 0;
  int total_ranks = 1;
  double imb_est = 1.0;
  double max_load = 0.0;
  double mean_load = 0.0;
  int moved = 0;
  double parent_coloc_rank = 100.0;
  double parent_coloc_numa = 100.0;
  double parent_coloc_node = 100.0;
  int pre_place = 0;
  double solve_ms = 0.0;
  double move_ms = 0.0;
  const char *fallback_reason = "none";
  int parent_cut_rank_before = 0;
  int parent_cut_numa_before = 0;
  int parent_cut_node_before = 0;
  int parent_cut_rank_after = 0;
  int parent_cut_numa_after = 0;
  int parent_cut_node_after = 0;
  int sib_cut_rank_before = 0;
  int sib_cut_numa_before = 0;
  int sib_cut_node_before = 0;
  int sib_cut_rank_after = 0;
  int sib_cut_numa_after = 0;
  int sib_cut_node_after = 0;
  double comm_bytes_rank_before = 0.0;
  double comm_bytes_numa_before = 0.0;
  double comm_bytes_node_before = 0.0;
  double comm_bytes_rank_after = 0.0;
  double comm_bytes_numa_after = 0.0;
  double comm_bytes_node_after = 0.0;
  double est_comm_sec_before = 0.0;
  double est_comm_sec_after = 0.0;
};

struct KalmanTraceRow {
  int cycle = 0;
  int level = 0;
  double sim_time = 0.0;
  int update_idx = 0;
  int num_samples = 0;
  int calibrated = 0;
  int cold_started = 0;
  double n_bar = 0.0;
  double tot_grids = 0.0;
  double tot_eff_cells = 0.0;
  double theta_0_before = 0.0;
  double theta_cell_before = 0.0;
  double theta_part_before = 0.0;
  double theta_ap_before = 0.0;
  double last_mean_cells_before = 0.0;
  double p00_before = 0.0;
  double p01_before = 0.0;
  double p11_before = 0.0;
  double p_part_before = 0.0;
  double p_ap_before = 0.0;
  double theta_0_after = 0.0;
  double theta_cell_after = 0.0;
  double theta_part_after = 0.0;
  double theta_ap_after = 0.0;
  double last_mean_cells_after = 0.0;
  double p00_after = 0.0;
  double p01_after = 0.0;
  double p11_after = 0.0;
  double p_part_after = 0.0;
  double p_ap_after = 0.0;
  double pred_mesh_sec = 0.0;
  double meas_mesh_sec = 0.0;
  double innov_mesh_sec = 0.0;
  double last_k0_mesh = 0.0;
  double last_k1_mesh = 0.0;
  double pred_part_sec = 0.0;
  double meas_part_sec = 0.0;
  double innov_part_sec = 0.0;
  double last_k_part = 0.0;
  double pred_ap_sec = 0.0;
  double meas_ap_sec = 0.0;
  double innov_ap_sec = 0.0;
  double last_k_ap = 0.0;
  double num_part_leaf = 0.0;
  double num_ap_leaf = 0.0;
};

struct GridTimingRow {
  int cycle = 0;
  int level = 0;
  int grid_id = 0;
  int owner_rank = 0;
  int numa_id = 0;
  int parent_id = -1;
  int parent_rank = -1;
  std::int64_t active_cells = 0;
  std::int64_t ghost_cells = 0;
  std::int64_t num_particles = 0;
  std::int64_t num_stars = 0;
  double predicted_cost = 0.0;
  double actual_hydro_s = 0.0;
  double actual_pot_s = 0.0;
  double actual_cool_s = 0.0;
  double actual_star_s = 0.0;
  double actual_total_s = 0.0;
  int moved_last_lb = 0;
};

struct GridPlacementRow {
  int cycle = 0;
  int level = 0;
  int call_idx = 0;
  int grid_id = 0;
  int owner_rank = 0;
  int numa_id = 0;
  int node_id = 0;
  int old_proc = -1;
  int parent_id = -1;
  int parent_rank = -1;
  int root_subtree_proc = -1;
  std::int64_t active_cells = 0;
  std::int64_t num_particles = 0;
  std::int64_t num_stars = 0;
  double eta_inh = 1.0;
  double var_inh = 1.0;
  double predicted_work_sec = 0.0;
  double mem_bytes = 0.0;
  int moved = 0;
};

enum CommCat : int {
  COMM_EL_STARIF_LOCAL = 0,
  COMM_EL_STARIF_COMM,
  COMM_SBC_PARENT,
  COMM_SBC_SIB,
  COMM_PDF_POT_LOCAL,
  COMM_PDF_POT_COMM,
  COMM_RH_COLLECT,
  COMM_RH_COPYOLD,
  COMM_EL_HYDRO,
  COMM_RT_TOTAL,
  COMM_RT_TRANSPORT,
  COMM_RT_OVERLAY_SETUP,
  COMM_RT_OVERLAY_REFRESH,
  COMM_RT_OVERLAY_BCAST,
  COMM_RT_OVERLAY_EMIT,
  COMM_RT_OVERLAY_RECORD,
  COMM_RT_OVERLAY_TEARDOWN,
  COMM_MPI_ISEND,
  COMM_MPI_IMRECV,
  COMM_MPI_WAITALL,
  COMM_MPI_ALLGATHER,
  COMM_MPI_ALLREDUCE,
  COMM_MPI_REDUCE,
  COMM_MPI_BCAST,
  COMM_COUNT
};

void record_rebalance_event(const RebalanceEventRow &row);
void record_kalman_trace(const KalmanTraceRow &row);
void record_grid_timing(const GridTimingRow &row);
void record_grid_placement(const GridPlacementRow &row);
void add_comm_stat(int cat, int level, double elapsed_s, std::uint64_t bytes = 0,
                   std::uint64_t count = 1) noexcept;
void set_current_level(int level) noexcept;
int current_level() noexcept;

void flush_all();

}  // namespace enzo::lb5diag

#endif  // ENZO_LB5_DIAG_H_
