/***********************************************************************
/
/  TWO-SCALE CENTERED KALMAN & HYBRID SIMT/HOST STIFFNESS COST MODEL
/  (LoadBalancing = 5)
/
************************************************************************/

#include "lb/EnzoCostModel.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <mutex>
#include <vector>

#include "macros_and_parameters.h"
#include "EnzoOpenMP.h"
#include "typedefs.h"
#include "global_data.h"
#include "HPRefinementParameters.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "Hierarchy.h"
#include "particles/RankActiveParticleTable.h"
#include "particles/RankStarTable.h"

namespace enzo::lb {

namespace {

inline constexpr int kMaxTrackedLevels = MAX_DEPTH_OF_HIERARCHY;
// Realistic CPU per-padded-cell baseline (~0.6 us/padded-cell on modern CPUs with
// multi-species/gravity/cooling, reflecting ~2.5-3.5x padded/active ratio) so cold-start
// LevelCostKalman calls match hardware speed vs TierCommModel.
inline constexpr double kRefCellSecCpu = 6.0e-7;
inline constexpr double kRefCellSecGpu = 1.0e-8;

inline double launch_equiv_cells(bool gpu_active) noexcept {
  return gpu_active ? 2048.0 : 64.0;
}

// Applies a 1D scalar Kalman update to a per-entity cost rate `theta` (s/entity) and variance
// `p_var` ((s/entity)^2) given `count` entities and measured `obs_time_sec` (s). When
// `huber_clamp` is true, observations are clamped to [0.33, 3.0] * pred_time to suppress
// outliers. Joseph-stabilized variance keeps `p_var` positive within [min_theta, max_theta].
// Host-only, noexcept, no MPI; `pred_out` accumulates across calls while `innov_out`/`k_out`
// store the most recent update.
void update_scalar_kalman(double &theta, double &p_var, double count, double obs_time_sec,
                          double min_theta, double max_theta, bool huber_clamp,
                          double *pred_out = nullptr, double *innov_out = nullptr,
                          double *k_out = nullptr) noexcept {
  if (!(count > 0.0) || !(obs_time_sec >= 0.0) || !std::isfinite(obs_time_sec)) {
    return;
  }
  const double q_proc = std::max(1.0e-20, 0.04 * theta * theta);
  const double p_pred = p_var + q_proc;
  const double pred_time = count * theta;
  const double z_obs = (huber_clamp && pred_time > 0.0)
                           ? std::clamp(obs_time_sec, 0.33 * pred_time, 3.0 * pred_time)
                           : obs_time_sec;
  const double r_meas =
      std::max(1.0e-16, 0.04 * std::max(z_obs, pred_time) * std::max(z_obs, pred_time));
  const double s_inn = count * count * p_pred + r_meas;
  if (!(s_inn > 0.0)) {
    return;
  }
  const double k_gain = (p_pred * count) / s_inn;
  const double innov = z_obs - pred_time;
  if (pred_out != nullptr)
    *pred_out += pred_time;
  if (innov_out != nullptr)
    *innov_out = innov;
  if (k_out != nullptr)
    *k_out = k_gain;
  theta = std::clamp(theta + k_gain * innov, min_theta, max_theta);
  const double one_minus_kh = 1.0 - k_gain * count;
  p_var = std::max(1.0e-24, one_minus_kh * one_minus_kh * p_pred + k_gain * k_gain * r_meas);
}

struct PendingRankPhaseState {
  std::mutex mtx;
  std::array<RankPhaseSample, kMaxTrackedLevels> acc{};
  std::array<int, kMaxTrackedLevels> subcycles{};
  // Level-wide global stiffness baselines updated across all ranks at each LoadBalancing = 5
  // rebuild (1.0 = physical 1-substep/warp non-stiff cold-start baseline).
  std::array<double, kMaxTrackedLevels> global_mean_wm{};
  std::array<double, kMaxTrackedLevels> global_mean_host_spc{};
  std::array<double, kMaxTrackedLevels> dep_part_sec{};
  std::array<double, kMaxTrackedLevels> star_barrier_sec{};
  PendingRankPhaseState() noexcept {
    global_mean_wm.fill(1.0);
    global_mean_host_spc.fill(0.0);
    dep_part_sec.fill(0.0);
    star_barrier_sec.fill(0.0);
  }
};

PendingRankPhaseState &pending_phase_state() noexcept {
  static PendingRankPhaseState st;
  return st;
}

std::array<LevelCostKalman, kMaxTrackedLevels> &level_kalman_table() noexcept {
  static std::array<LevelCostKalman, kMaxTrackedLevels> tbl;
  return tbl;
}

}  // namespace

// Returns padded cell count (active + ghost zones) across active dimensions, floored at 1.0.
// Returns 1.0 when `g` is null.
double ComputeGridPaddedCells(grid *g) noexcept {
  if (g == nullptr) {
    return 1.0;
  }
  const int rank = std::clamp(g->GetGridRank(), 1, MAX_DIMENSION);
  double padded = 1.0;
  for (int d = 0; d < rank; ++d) {
    padded *= static_cast<double>(std::max<int>(1, g->GetGridDimension(d)));
  }
  return std::max(1.0, padded);
}

// ============================================================================
// Scale 1: Centered 2x2 Mesh + 1D Particle/Active-Star Kalman Filter
// ============================================================================

void LevelCostKalman::Reset(bool gpu_active, double particle_weight,
                            double active_particle_weight) noexcept {
  const double base_cell = gpu_active ? kRefCellSecGpu : kRefCellSecCpu;
  const double n_launch = launch_equiv_cells(gpu_active);
  theta_cell_ = base_cell;
  theta_0_ = n_launch * base_cell;
  theta_part_ = std::max(kMinThetaCellSec, std::max(0.1, particle_weight) * base_cell);
  theta_ap_ = std::max(theta_part_, std::max(1.0, active_particle_weight) * base_cell);
  f_cool_ = gpu_active ? 0.50 : 0.20;
  last_mean_cells_ = 4096.0;

  const double bar0 = theta_0_ + last_mean_cells_ * theta_cell_;
  P00_ = bar0 * bar0;
  P01_ = 0.0;
  P11_ = theta_cell_ * theta_cell_;
  P_part_ = theta_part_ * theta_part_;
  P_ap_ = theta_ap_ * theta_ap_;
  updates_ = 0;
  initialized_ = true;
  warm_started_ = false;
}

// Initializes Scale-1 Kalman parameters from warm-start priors: `theta_0` (s/grid),
// `theta_cell` (s/padded cell), `theta_part` (s/DM particle), `theta_ap` (s/active star or AP),
// `f_cool` (clamped to [0.05, 0.85]), and `mean_cells` (padded cells/grid). Ignores non-finite
// or invalid `theta_cell`/`theta_0` without altering state. Host-only, noexcept, no MPI.
void LevelCostKalman::WarmStart(double theta_0, double theta_cell, double theta_part,
                                double theta_ap, double f_cool, double mean_cells) noexcept {
  if (!std::isfinite(theta_cell) || !(theta_cell > 0.0) || !std::isfinite(theta_0) ||
      !(theta_0 >= 0.0)) {
    return;
  }
  theta_cell_ = std::max(kMinThetaCellSec, theta_cell);
  theta_0_ = std::max(0.0, theta_0);
  theta_part_ = (std::isfinite(theta_part) && theta_part > 0.0)
                    ? std::max(kMinThetaCellSec, theta_part)
                    : std::max(kMinThetaCellSec, 2.0 * theta_cell_);
  theta_ap_ = (std::isfinite(theta_ap) && theta_ap > 0.0)
                  ? std::max(theta_part_, theta_ap)
                  : std::max(theta_part_, 64.0 * theta_cell_);
  f_cool_ = std::isfinite(f_cool) ? std::clamp(f_cool, 0.05, 0.85) : 0.20;
  last_mean_cells_ = (std::isfinite(mean_cells) && mean_cells >= 1.0) ? mean_cells : 4096.0;

  // Conservative initial covariance so online Kalman measurements smoothly refine the warm prior
  // on subcycle 1 without over-trusting database values across differing hardware.
  const double bar0 = theta_0_ + last_mean_cells_ * theta_cell_;
  P00_ = 0.35 * bar0 * bar0;
  P01_ = 0.0;
  P11_ = 0.35 * theta_cell_ * theta_cell_;
  P_part_ = 0.50 * theta_part_ * theta_part_;
  P_ap_ = 0.50 * theta_ap_ * theta_ap_;
  updates_ = 0;
  initialized_ = true;
  warm_started_ = true;
}

// Purpose: Updates this level's Scale-1 online cost model from gathered per-rank subcycle phase
// samples (one averaged `RankPhaseSample` per MPI rank) during LoadBalancing = 5 rebuilds.
//
// Governing Model & Discretization:
//   - Mesh state is mean-centered as x = [theta_bar, theta_cell]^T where
//     theta_bar = theta_0 + n_bar * theta_cell, shifted from `last_mean_cells_` via Jacobian
//     F = [[1, dn], [0, 1]] and updated in Joseph stabilized form
//     P = (I - k h) P (I - k h)^T + k R k^T with Huber clamping ([0.33, 3.0] * pred) after
//     update 0.
//   - A Tikhonov ratio prior (theta_0 - N_launch * theta_cell ~= 0) preserves observability at
//     low rank counts or uniform patch sizes; KKT projection enforces physical bounds with x0
//     invariant so total predicted mesh time suffers zero clipping bias.
//   - Independent 1D scalar Kalman filters estimate `theta_part` and `theta_ap`, while
//     `f_cool_` tracks measured CPU host physics share relative to mesh wall time.
//
// Algorithm Steps:
//   - Step 1: Snapshot pre-update trace and aggregate valid per-rank mesh samples.
//   - Step 2: Anchor first-measurement scale (cold-start or >2.5x warm-start rescaling).
//   - Step 3: Re-center [theta_bar, theta_cell]^T, add process noise, and run Joseph updates.
//   - Step 4: Apply Tikhonov ratio prior, KKT projection, and unpack [theta_0_, theta_cell_].
//   - Step 5: Smooth cooling fraction `f_cool_` from measured CPU host physics share.
//   - Step 6: Update 1D scalar Kalman filters for leaf particles and active stars/APs.
//
// Preconditions & Invariants: Host-only, noexcept, deterministic for a given `samples` array;
// performs no MPI or locking (caller holds exclusive access to this level's filter).
void LevelCostKalman::UpdateFromRankSamples(const RankPhaseSample *samples, int num_ranks,
                                            bool gpu_active, double particle_weight,
                                            double active_particle_weight,
                                            KalmanUpdateTrace *trace_out) noexcept {
  if (!initialized_) {
    Reset(gpu_active, particle_weight, active_particle_weight);
  }
  if (samples == nullptr || num_ranks <= 0) {
    return;
  }

  if (trace_out != nullptr) {
    *trace_out = KalmanUpdateTrace{};
    trace_out->theta_0_before = theta_0_;
    trace_out->theta_cell_before = theta_cell_;
    trace_out->theta_part_before = theta_part_;
    trace_out->theta_ap_before = theta_ap_;
    trace_out->last_mean_cells_before = last_mean_cells_;
    trace_out->p00_before = P00_;
    trace_out->p01_before = P01_;
    trace_out->p11_before = P11_;
    trace_out->p_part_before = P_part_;
    trace_out->p_ap_before = P_ap_;
  }

  // Step 1: Aggregate valid per-rank mesh grid counts, weighted cells, and wall seconds.
  double tot_grids = 0.0;
  double tot_eff_cells = 0.0;
  double tot_mesh_time = 0.0;
  int active_mesh_ranks = 0;

  for (int p = 0; p < num_ranks; ++p) {
    const RankPhaseSample &s = samples[p];
    if (s.num_grids > 0 && s.sum_eta_eff_cells > 0.0 && s.t_mesh_sec > 0.0 &&
        std::isfinite(s.t_mesh_sec) && std::isfinite(s.sum_eta_eff_cells)) {
      tot_grids += static_cast<double>(s.num_grids);
      tot_eff_cells += s.sum_eta_eff_cells;
      tot_mesh_time += s.t_mesh_sec;
      ++active_mesh_ranks;
    }
  }

  if (trace_out != nullptr) {
    trace_out->num_samples = active_mesh_ranks;
    trace_out->tot_grids = tot_grids;
    trace_out->tot_eff_cells = tot_eff_cells;
    trace_out->meas_mesh_sec = tot_mesh_time;
  }

  if (active_mesh_ranks > 0 && tot_grids > 0.0 && tot_eff_cells > 0.0) {
    const double n_bar = std::max(1.0, tot_eff_cells / tot_grids);
    const double n_launch = launch_equiv_cells(gpu_active);
    if (trace_out != nullptr) {
      trace_out->n_bar = n_bar;
    }

    // Step 2: Anchor scale on the first real measurement so initial predictions match hardware
    // speed on subcycle 1 rather than crawling from nominal priors. When warm-started, keep the
    // learned overhead fraction, particle ratios, and `f_cool_`, rescaling multiplicatively
    // only when observed timing diverges by > 2.5x across differing CPU/GPU microarchitectures.
    if (updates_ == 0 && tot_mesh_time > 0.0) {
      if (warm_started_) {
        const double pred_tot = tot_grids * theta_0_ + tot_eff_cells * theta_cell_;
        if (pred_tot > 0.0) {
          const double hw_ratio = tot_mesh_time / pred_tot;
          if (hw_ratio < 0.4 || hw_ratio > 2.5) {
            theta_0_ *= hw_ratio;
            theta_cell_ = std::max(kMinThetaCellSec, theta_cell_ * hw_ratio);
            theta_part_ = std::max(kMinThetaCellSec, theta_part_ * hw_ratio);
            theta_ap_ = std::max(theta_part_, theta_ap_ * hw_ratio);
            const double bar_init = theta_0_ + n_bar * theta_cell_;
            P00_ = 0.35 * bar_init * bar_init;
            P01_ = 0.0;
            P11_ = 0.35 * theta_cell_ * theta_cell_;
            P_part_ = 0.50 * theta_part_ * theta_part_;
            P_ap_ = 0.50 * theta_ap_ * theta_ap_;
            last_mean_cells_ = n_bar;
          }
        }
      } else {
        // Cold-start derives per-cell cost directly and seeds particle/AP priors from weights.
        const double obs_cell =
            std::max(kMinThetaCellSec, tot_mesh_time / (tot_eff_cells + tot_grids * n_launch));
        theta_cell_ = obs_cell;
        theta_0_ = n_launch * obs_cell;
        const double pw = std::max(0.1, particle_weight);
        const double apw = std::max(1.0, active_particle_weight);
        theta_part_ = std::max(kMinThetaCellSec, pw * obs_cell);
        theta_ap_ = std::max(theta_part_, apw * obs_cell);
        const double bar_init = theta_0_ + n_bar * theta_cell_;
        P00_ = 0.25 * bar_init * bar_init;
        P01_ = 0.0;
        P11_ = 0.25 * theta_cell_ * theta_cell_;
        P_part_ = 0.5 * theta_part_ * theta_part_;
        P_ap_ = 0.5 * theta_ap_ * theta_ap_;
        last_mean_cells_ = n_bar;
        if (trace_out != nullptr) {
          trace_out->cold_started = 1;
        }
      }
    }

    // Step 3: Re-center x = [theta_bar, theta_cell]^T at level mean grid size `n_bar`
    // via exact linear Jacobian F = [[1, n_bar - last_mean_cells_], [0, 1]].
    const double dn = n_bar - last_mean_cells_;
    double x0 = theta_0_ + n_bar * theta_cell_;
    double x1 = theta_cell_;
    double p00 = P00_ + 2.0 * dn * P01_ + dn * dn * P11_;
    double p01 = P01_ + dn * P11_;
    double p11 = P11_;
    last_mean_cells_ = n_bar;

    // Add process noise Q.
    p00 += std::max(1.0e-18, 0.03 * x0 * x0);
    p11 += std::max(1.0e-22, 0.03 * x1 * x1);

    auto joseph_update_2d = [&](double h0, double h1, double z, double r_var, bool is_meas) {
      const double ph0 = p00 * h0 + p01 * h1;
      const double ph1 = p01 * h0 + p11 * h1;
      const double s = h0 * ph0 + h1 * ph1 + r_var;
      if (!(s > 1.0e-30) || !std::isfinite(s)) {
        return;
      }
      const double k0 = ph0 / s;
      const double k1 = ph1 / s;
      const double pred = h0 * x0 + h1 * x1;
      const double innov = z - pred;
      if (trace_out != nullptr && is_meas) {
        trace_out->pred_mesh_sec += pred;
        trace_out->innov_mesh_sec += innov;
        trace_out->last_k0_mesh = k0;
        trace_out->last_k1_mesh = k1;
      }
      x0 += k0 * innov;
      x1 += k1 * innov;

      // Joseph stabilized covariance: P = (I - k h) P (I - k h)^T + k R k^T.
      const double a00 = 1.0 - k0 * h0;
      const double a01 = -k0 * h1;
      const double a10 = -k1 * h0;
      const double a11 = 1.0 - k1 * h1;

      const double t00 = a00 * p00 + a01 * p01;
      const double t01 = a00 * p01 + a01 * p11;
      const double t10 = a10 * p00 + a11 * p01;
      const double t11 = a10 * p01 + a11 * p11;

      p00 = std::max(1.0e-22, t00 * a00 + t01 * a01 + k0 * k0 * r_var);
      p01 = 0.5 * ((t00 * a10 + t01 * a11) + (t10 * a00 + t11 * a01)) + k0 * k1 * r_var;
      p11 = std::max(1.0e-26, t10 * a10 + t11 * a11 + k1 * k1 * r_var);
    };

    const double mean_rank_t = tot_mesh_time / static_cast<double>(active_mesh_ranks);
    const bool apply_huber = (updates_ > 0);
    for (int p = 0; p < num_ranks; ++p) {
      const RankPhaseSample &s = samples[p];
      if (s.num_grids <= 0 || !(s.sum_eta_eff_cells > 0.0) || !(s.t_mesh_sec > 0.0) ||
          !std::isfinite(s.t_mesh_sec)) {
        continue;
      }
      const double gp = static_cast<double>(s.num_grids);
      const double h0 = gp;
      const double h1 = s.sum_eta_eff_cells - gp * n_bar;
      const double pred_p = h0 * x0 + h1 * x1;
      const double z_obs = (apply_huber && pred_p > 0.0)
                               ? std::clamp(s.t_mesh_sec, 0.33 * pred_p, 3.0 * pred_p)
                               : s.t_mesh_sec;
      const double scale_t = std::max(z_obs, 0.25 * mean_rank_t);
      const double r_var = std::max(1.0e-16, (0.10 * scale_t) * (0.10 * scale_t));
      joseph_update_2d(h0, h1, z_obs, r_var, true);
    }

    // Step 4: Tikhonov ratio prior theta_0 - N_launch * theta_cell ~= 0
    // (equivalently x0 - (n_bar + N_launch) * x1 ~= 0) keeps the 2x2 system observable even
    // when all patches have identical size (h1 == 0), before KKT projection below.
    const double r_prior =
        std::max(1.0e-16, (1.50 * std::max(x0, 1.0e-8)) * (1.50 * std::max(x0, 1.0e-8)));
    joseph_update_2d(1.0, -(n_bar + n_launch), 0.0, r_prior, false);

    // KKT projection onto {theta_cell >= min_theta_cell, theta_0 = x0 - n_bar * x1 >= 0}
    // while keeping centered x0 = theta_bar invariant so sum_p T_hat_p == x0 * sum_p N_grids_p
    // suffers zero total-time clipping bias.
    const double min_bar = n_bar * kMinThetaCellSec;
    if (!(x0 >= min_bar)) {
      x0 = min_bar;
    }
    const double max_theta_cell = x0 / n_bar;
    // On CPU, fixed per-grid call overhead is bounded by <= kMaxCpuLaunchEquivCells padded cells
    // (theta_0 <= 1024 * theta_cell <=> theta_cell >= x0 / (n_bar + 1024)), preventing finite-rank
    // collinearity from absorbing cell-volume work into flat per-grid theta_0 on large-grid levels.
    constexpr double kMaxCpuLaunchEquivCells = 1024.0;
    const double min_theta_cell =
        gpu_active ? kMinThetaCellSec
                   : std::max(kMinThetaCellSec, x0 / (n_bar + kMaxCpuLaunchEquivCells));
    x1 = std::clamp(x1, min_theta_cell, max_theta_cell);

    theta_cell_ = x1;
    theta_0_ = std::max(0.0, x0 - n_bar * x1);
    P00_ = p00;
    P01_ = p01;
    P11_ = p11;

    // Step 5: Update cooling share `f_cool_` from measured host physics vs mesh time on CPU.
    double tot_host_phys = 0.0;
    for (int p = 0; p < num_ranks; ++p) {
      if (samples[p].sum_host_phys_sec > 0.0 && std::isfinite(samples[p].sum_host_phys_sec)) {
        tot_host_phys += samples[p].sum_host_phys_sec;
      }
    }
    if (!gpu_active && tot_host_phys > 0.0 && tot_mesh_time > 0.0) {
      const double eff_threads = static_cast<double>(std::max<int>(1, enzo_omp::max_threads()));
      const double obs_fc = std::clamp(tot_host_phys / (tot_mesh_time * eff_threads), 0.05, 0.85);
      f_cool_ = (updates_ == 0 && !warm_started_) ? obs_fc : (0.7 * f_cool_ + 0.3 * obs_fc);
    }

    ++updates_;
  }

  // Step 6: Update independent 1D scalar Kalman filters for leaf particles and active
  // stars/APs, gated on level-wide minimum sample counts on CPU so sparse levels stay bounded.
  std::int64_t tot_part_leaf = 0;
  std::int64_t tot_ap_leaf = 0;
  for (int p = 0; p < num_ranks; ++p) {
    if (samples[p].num_part_leaf > 0 && samples[p].t_part_sec > 0.0) {
      tot_part_leaf += samples[p].num_part_leaf;
    }
    if (samples[p].num_ap_leaf > 0 && samples[p].t_ap_sec > 0.0) {
      tot_ap_leaf += samples[p].num_ap_leaf;
    }
  }
  const std::int64_t min_tot_part = gpu_active ? 1 : 256;
  const std::int64_t min_rank_part = gpu_active ? 1 : 16;
  const std::int64_t min_tot_ap = gpu_active ? 1 : 16;
  const double max_theta_part =
      gpu_active ? 1.0e-1 : std::min(1.0e-1, std::max(kMinThetaCellSec, 15.0 * theta_cell_));
  const double max_theta_ap =
      gpu_active ? 1.0 : std::min(1.0, std::max(kMinThetaCellSec, 200.0 * theta_cell_));
  // `updates_` was already incremented for the mesh step, so enable Huber clamping from step 2.
  const bool huber_scalar = (updates_ > 1);

  for (int p = 0; p < num_ranks; ++p) {
    const RankPhaseSample &s = samples[p];
    if (tot_part_leaf >= min_tot_part && s.num_part_leaf >= min_rank_part && s.t_part_sec > 0.0) {
      if (trace_out != nullptr) {
        trace_out->num_part_leaf += static_cast<double>(s.num_part_leaf);
        trace_out->meas_part_sec += s.t_part_sec;
      }
      update_scalar_kalman(theta_part_, P_part_, static_cast<double>(s.num_part_leaf), s.t_part_sec,
                           kMinThetaCellSec, max_theta_part, huber_scalar,
                           (trace_out != nullptr) ? &trace_out->pred_part_sec : nullptr,
                           (trace_out != nullptr) ? &trace_out->innov_part_sec : nullptr,
                           (trace_out != nullptr) ? &trace_out->last_k_part : nullptr);
    }
    if (tot_ap_leaf >= min_tot_ap && s.num_ap_leaf > 0 && s.t_ap_sec > 0.0) {
      if (trace_out != nullptr) {
        trace_out->num_ap_leaf += static_cast<double>(s.num_ap_leaf);
        trace_out->meas_ap_sec += s.t_ap_sec;
      }
      update_scalar_kalman(theta_ap_, P_ap_, static_cast<double>(s.num_ap_leaf), s.t_ap_sec,
                           kMinThetaCellSec, max_theta_ap, huber_scalar,
                           (trace_out != nullptr) ? &trace_out->pred_ap_sec : nullptr,
                           (trace_out != nullptr) ? &trace_out->innov_ap_sec : nullptr,
                           (trace_out != nullptr) ? &trace_out->last_k_ap : nullptr);
    }
  }

  // Capture post-update state and covariance snapshot for optional LB=5 diagnostic traces.
  if (trace_out != nullptr) {
    trace_out->theta_0_after = theta_0_;
    trace_out->theta_cell_after = theta_cell_;
    trace_out->theta_part_after = theta_part_;
    trace_out->theta_ap_after = theta_ap_;
    trace_out->last_mean_cells_after = last_mean_cells_;
    trace_out->p00_after = P00_;
    trace_out->p01_after = P01_;
    trace_out->p11_after = P11_;
    trace_out->p_part_after = P_part_;
    trace_out->p_ap_after = P_ap_;
  }
}

// Predicts single-grid compute time (s) using effective stiffness scaling
// `(1 - f_cool_) + f_cool_ * clamp(eta_g)` on `n_cell_eff` padded cells plus leaf particle,
// active-star/AP, and CIC particle terms. Negative counts are floored at 0 (`n_cell_eff >= 1`).
double LevelCostKalman::PredictGridComputeSec(double eta_g, double n_cell_eff, PINT n_part_leaf,
                                              int n_ap_leaf, PINT n_part_cic) const noexcept {
  const double clamped_eta = std::clamp(eta_g, static_cast<double>(kMinStiffnessEta),
                                        static_cast<double>(kMaxStiffnessEta));
  const double eff_eta = (1.0 - f_cool_) + f_cool_ * clamped_eta;
  const double ce = std::max(1.0, n_cell_eff);
  const double np_leaf = static_cast<double>(std::max<PINT>(0, n_part_leaf));
  const double nap_leaf = static_cast<double>(std::max(0, n_ap_leaf));
  const double np_cic = static_cast<double>(std::max<PINT>(0, n_part_cic));

  return theta_0_ + eff_eta * theta_cell_ * ce + theta_part_ * np_leaf + theta_ap_ * nap_leaf +
         theta_cic() * np_cic;
}

// Computes deterministic CostModel-0 compute proxy in nominal reference seconds using
// hardware baseline cell times and `cfg` structural weights so compute and analytical CRUX
// communication costs share consistent units without wall-clock input. Host-only, noexcept.
double PredictDeterministicStructuralSec(double n_cell_eff, PINT n_part_leaf, int n_ap_leaf,
                                         PINT n_part_cic, bool gpu_active,
                                         const LoadBalanceConfig &cfg) noexcept {
  const double base_cell = gpu_active ? kRefCellSecGpu : kRefCellSecCpu;
  const double t0 = launch_equiv_cells(gpu_active) * base_cell;
  const double ce = std::max(1.0, n_cell_eff);
  const double pw = std::max(0.0, cfg.particle_weight);
  const double apw = std::max(0.0, cfg.active_particle_weight);
  const double np_leaf = static_cast<double>(std::max<PINT>(0, n_part_leaf));
  const double nap_leaf = static_cast<double>(std::max(0, n_ap_leaf));
  const double np_cic = static_cast<double>(std::max<PINT>(0, n_part_cic));

  return t0 +
         base_cell * (ce + pw * np_leaf + apw * nap_leaf + kCicToLeafParticleRatio * pw * np_cic);
}

// ============================================================================
// Scale 2: Hybrid SIMT Warp-Max + Host-Fallback 1D Stiffness Filter
// ============================================================================

void UpdateGridStiffnessKalman(float &eta_hat, float &p_var, double z_obs, bool gpu_active,
                               double active_cells) noexcept {
  if (!std::isfinite(z_obs) || !(z_obs > 0.0)) {
    return;
  }
  const double eta_lo = static_cast<double>(gpu_active ? kMinStiffnessEta : kMinStiffnessEtaCpu);
  const double eta_hi = static_cast<double>(gpu_active ? kMaxStiffnessEta : kMaxStiffnessEtaCpu);
  const double z = std::clamp(z_obs, eta_lo, eta_hi);
  double eta = std::clamp(static_cast<double>(eta_hat), eta_lo, eta_hi);
  double pv = std::clamp(static_cast<double>(p_var), 0.01, 4.0);

  constexpr double kQSteady = 0.01;
  constexpr double kRMeas = 0.15;
  const double innov = z - eta;
  const double sigma_pred = std::sqrt(pv + kQSteady + kRMeas);

  // Innovation-triggered process noise: >3-sigma shock / StarParticle[birth] stiffness jump
  // boosts Kalman gain K_g >= 0.85 so eta_hat adapts in 1-2 subcycles instead of ~22 steps.
  // On CPU, gate shock jump on active_cells >= 512 so tiny-box overhead never spikes eta.
  double q_eff = kQSteady;
  if ((gpu_active || active_cells >= 512.0) && std::abs(innov) > 3.0 * sigma_pred) {
    q_eff = std::max(kQSteady, 6.0 * kRMeas + 0.85 * innov * innov);
  }

  const double p_pred = pv + q_eff;
  const double k_gain = p_pred / (p_pred + kRMeas);
  eta = std::clamp(eta + k_gain * innov, eta_lo, eta_hi);
  pv = std::clamp((1.0 - k_gain) * p_pred, 0.01, 4.0);

  eta_hat = static_cast<float>(eta);
  p_var = static_cast<float>(pv);
}

// Computes volume-overlap-weighted inherited stiffness `out_eta` and inverse-variance pooled
// variance `out_var` from overlapping old same-level grids. Falls back to `parent_eta` and
// `parent_var + 0.5` when no valid overlap exists, clamping outputs to GPU/CPU stiffness bounds
// and variance [0.01, 4.0]. Host-only, noexcept, no MPI.
void ComputeInheritedStiffness(double total_old_vol, double sum_vol_eta, double sum_vol_inv_P,
                               float parent_eta, float parent_var, float &out_eta, float &out_var,
                               bool gpu_active) noexcept {
  const double eta_lo = static_cast<double>(gpu_active ? kMinStiffnessEta : kMinStiffnessEtaCpu);
  const double eta_hi = static_cast<double>(gpu_active ? kMaxStiffnessEta : kMaxStiffnessEtaCpu);
  if (total_old_vol > 0.0 && sum_vol_eta > 0.0 && std::isfinite(sum_vol_eta)) {
    const double e = sum_vol_eta / total_old_vol;
    const double pv = (sum_vol_inv_P > 0.0 && std::isfinite(sum_vol_inv_P))
                          ? (total_old_vol / sum_vol_inv_P)
                          : 1.0;
    out_eta = static_cast<float>(std::clamp(e, eta_lo, eta_hi));
    out_var = static_cast<float>(std::clamp(pv, 0.01, 4.0));
    return;
  }
  const double pe =
      (std::isfinite(parent_eta) && parent_eta > 0.0f) ? static_cast<double>(parent_eta) : 1.0;
  const double pv =
      (std::isfinite(parent_var) && parent_var > 0.0f) ? static_cast<double>(parent_var) : 1.0;
  out_eta = static_cast<float>(std::clamp(pe, eta_lo, eta_hi));
  out_var = static_cast<float>(std::clamp(pv + 0.5, 0.01, 4.0));
}

// Adds positive finite `dt_sec` (s) to the per-level `DepositParticleMass` accumulator excluded
// from `t_part` measurements. Thread-safe via `pend.mtx`; ignores out-of-range levels.
void RecordSubcycleDepPartSec(int level, double dt_sec) noexcept {
  if (level < 0 || level >= kMaxTrackedLevels || !(dt_sec > 0.0) || !std::isfinite(dt_sec)) {
    return;
  }
  PendingRankPhaseState &pend = pending_phase_state();
  std::lock_guard<std::mutex> lock(pend.mtx);
  pend.dep_part_sec[static_cast<std::size_t>(level)] += dt_sec;
}

// Reads and resets the per-level `DepositParticleMass` elapsed accumulator (s).
// Thread-safe via `pend.mtx`; returns 0.0 for out-of-range levels.
double ConsumeSubcycleDepPartSec(int level) noexcept {
  if (level < 0 || level >= kMaxTrackedLevels) {
    return 0.0;
  }
  PendingRankPhaseState &pend = pending_phase_state();
  std::lock_guard<std::mutex> lock(pend.mtx);
  const double out = pend.dep_part_sec[static_cast<std::size_t>(level)];
  pend.dep_part_sec[static_cast<std::size_t>(level)] = 0.0;
  return out;
}

// Adds positive finite `dt_sec` (s) to the per-level star-formation `MPI_Allreduce` barrier
// accumulator excluded from `t_ap` measurements. Thread-safe via `pend.mtx`.
void RecordSubcycleStarBarrierSec(int level, double dt_sec) noexcept {
  if (level < 0 || level >= kMaxTrackedLevels || !(dt_sec > 0.0) || !std::isfinite(dt_sec)) {
    return;
  }
  PendingRankPhaseState &pend = pending_phase_state();
  std::lock_guard<std::mutex> lock(pend.mtx);
  pend.star_barrier_sec[static_cast<std::size_t>(level)] += dt_sec;
}

// Reads and resets the per-level star-formation barrier wait accumulator (s).
// Thread-safe via `pend.mtx`; returns 0.0 for out-of-range levels.
double ConsumeSubcycleStarBarrierSec(int level) noexcept {
  if (level < 0 || level >= kMaxTrackedLevels) {
    return 0.0;
  }
  PendingRankPhaseState &pend = pending_phase_state();
  std::lock_guard<std::mutex> lock(pend.mtx);
  const double out = pend.star_barrier_sec[static_cast<std::size_t>(level)];
  pend.star_barrier_sec[static_cast<std::size_t>(level)] = 0.0;
  return out;
}

// Purpose: End-of-subcycle hook ingesting per-grid GPU warp-max ODE substeps, host-fallback
// physics timers, and DistributedSphereEngine sub-brick cell proxies on `my_proc`, updating
// Scale-2 per-grid stiffness (eta_g, P_g) and enqueueing a `RankPhaseSample` for Scale-1.
//
// Governing Model & Normalization:
//   - Warp count is ceil(active_cells / 32) on GPU (active_cells on CPU); sphere sub-bricks add
//     0.5 * sph_cells / active_cells. On CPU, denominators are regularized by +512 cells so
//     fixed call overhead on small boxes (108-400 active cells) does not spike stiffness.
//   - Multi-rank runs normalize against the cached level-wide global baseline rather than the
//     rank-local mean so isolating a stiff patch onto one GPU (nloc == 1) never self-normalizes
//     eta_g toward 1.0. Active warp and host terms share weights 0.5/0.5 (1.0 if sole source).
//
// Algorithm Steps:
//   - Step 1: Collect local metrics, reset per-grid counters, and compute warp/host proxies.
//   - Step 2: Select local or global baseline and update Scale-2 stiffness filters.
//   - Step 3: Build `RankPhaseSample` with `HPParams` weighting and de-duplicated star counts.
//   - Step 4: Append the sample to the mutex-guarded per-level pending accumulator.
//
// Preconditions & Invariants: Host-only after subcycle kernels complete (no MPI calls); resets
// grid subcycle metrics unconditionally even when CostModel = 0. Mutex-guarded state updates.
void FinalizeLocalSubcycleStiffnessAndPhaseSample(HierarchyEntry *const Grids[], int NumberOfGrids,
                                                  int level, int my_proc, bool gpu_active,
                                                  double t_mesh_sec, double t_part_sec,
                                                  double t_ap_sec) {
  if (Grids == nullptr || NumberOfGrids <= 0 || level < 0 || level >= kMaxTrackedLevels) {
    return;
  }

  std::vector<int> loc_indices;
  loc_indices.reserve(static_cast<std::size_t>(NumberOfGrids));
  std::vector<double> act_cells;
  act_cells.reserve(static_cast<std::size_t>(NumberOfGrids));
  std::vector<double> pad_cells;
  pad_cells.reserve(static_cast<std::size_t>(NumberOfGrids));
  std::vector<double> warp_mult;
  warp_mult.reserve(static_cast<std::size_t>(NumberOfGrids));
  std::vector<double> host_sec_per_cell;
  host_sec_per_cell.reserve(static_cast<std::size_t>(NumberOfGrids));

  double tot_act_cells = 0.0;
  double tot_reg_cells = 0.0;
  double tot_warp_weighted = 0.0;
  double tot_host_sec = 0.0;
  bool any_warp_obs = false;
  bool any_host_obs = false;

  // Step 1: Gather local grid sizes and raw stiffness proxies, then reset per-grid counters.
  for (int gi = 0; gi < NumberOfGrids; ++gi) {
    grid *g = (Grids[gi] != nullptr) ? Grids[gi]->GridData : nullptr;
    if (g == nullptr || g->ReturnProcessorNumber() != my_proc) {
      continue;
    }
    const double ac = std::max(1.0, static_cast<double>(g->GetActiveSize()));
    const double pc = ComputeGridPaddedCells(g);
    const std::uint32_t wsub = g->GetLoadBalanceGpuWarpSubsteps();
    const double hsec = g->GetLoadBalanceHostPhysSec();
    const std::int64_t sph_cells = g->GetLoadBalanceSubsphereCells();
    g->ResetLoadBalanceSubcycleMetrics();

    const double n_warps = gpu_active ? std::max(1.0, std::ceil(ac / 32.0)) : ac;
    double wm = 1.0;
    if (wsub > 0u) {
      wm = std::max(1.0, static_cast<double>(wsub) / n_warps);
      any_warp_obs = true;
    }
    if (sph_cells > 0) {
      wm += 0.5 * (static_cast<double>(sph_cells) / ac);
      any_warp_obs = true;
    }
    if (hsec > 0.0 && std::isfinite(hsec)) {
      any_host_obs = true;
      tot_host_sec += hsec;
    }

    // Regularize denominator with +512 cells on host so fixed call overhead on small boxes
    // (108-400 active cells) does not create inverted 1/N_act stiffness spikes.
    const double reg_den = gpu_active ? ac : (ac + 512.0);
    loc_indices.push_back(gi);
    act_cells.push_back(ac);
    pad_cells.push_back(pc);
    warp_mult.push_back(wm);
    host_sec_per_cell.push_back(std::max(0.0, hsec) / reg_den);
    tot_act_cells += ac;
    tot_reg_cells += reg_den;
    tot_warp_weighted += ac * wm;
  }

  const int nloc = static_cast<int>(loc_indices.size());
  if (nloc == 0) {
    return;
  }

  // Step 2: Compute rank-local active-cell-weighted baselines and read cached global baselines.
  const double local_mean_wm = (any_warp_obs && tot_act_cells > 0.0)
                                   ? std::max(1.0e-6, tot_warp_weighted / tot_act_cells)
                                   : 1.0;
  const double local_mean_host_spc =
      (any_host_obs && tot_reg_cells > 0.0) ? (tot_host_sec / tot_reg_cells) : 0.0;

  double cached_global_wm = 1.0;
  double cached_global_host_spc = 0.0;
  if (level >= 0 && level < kMaxTrackedLevels) {
    PendingRankPhaseState &pend = pending_phase_state();
    std::lock_guard<std::mutex> lock(pend.mtx);
    cached_global_wm = pend.global_mean_wm[static_cast<std::size_t>(level)];
    cached_global_host_spc = pend.global_mean_host_spc[static_cast<std::size_t>(level)];
  }

  // On multi-rank runs (NumberOfProcessors > 1), normalize against the level-wide global baseline
  // (1.0 physical 1-substep/warp cold-start prior, updated across all ranks on every rebuild) so
  // isolating a stiff patch onto its own GPU (`nloc == 1`) never self-normalizes `eta_g -> 1.0`.
  const bool multi_rank = (NumberOfProcessors > 1);
  const double norm_wm = multi_rank
                             ? std::max(1.0e-6, (cached_global_wm > 0.0) ? cached_global_wm : 1.0)
                             : local_mean_wm;
  const double norm_host_spc = (multi_rank && cached_global_host_spc > 1.0e-12)
                                   ? cached_global_host_spc
                                   : ((!multi_rank || nloc > 1) ? local_mean_host_spc : 0.0);
  const bool use_host_norm = (any_host_obs && norm_host_spc > 1.0e-12);

  if ((any_warp_obs || use_host_norm) &&
      EffectiveLoadBalanceCostModel(GlobalLoadBalanceConfig()) == 1) {
    const double w_warp = any_warp_obs ? (use_host_norm ? 0.5 : 1.0) : 0.0;
    const double w_host = use_host_norm ? (any_warp_obs ? 0.5 : 1.0) : 0.0;

    for (int k = 0; k < nloc; ++k) {
      grid *g = Grids[loc_indices[static_cast<std::size_t>(k)]]->GridData;
      const double rel_warp = warp_mult[static_cast<std::size_t>(k)] / norm_wm;
      const double rel_host =
          use_host_norm ? (host_sec_per_cell[static_cast<std::size_t>(k)] / norm_host_spc) : 1.0;
      const double z_obs = w_warp * rel_warp + w_host * rel_host;
      float eta = g->GetLoadBalanceStiffnessEta();
      float pvar = g->GetLoadBalanceStiffnessVar();
      UpdateGridStiffnessKalman(eta, pvar, z_obs, gpu_active,
                                act_cells[static_cast<std::size_t>(k)]);
      g->SetLoadBalanceStiffness(eta, pvar);
    }
  }

  // Step 3: Record rank-local phase sample for Scale-1 Kalman and global stiffness baseline.
  RankPhaseSample sample{};
  sample.t_mesh_sec = std::max(0.0, t_mesh_sec);
  sample.t_part_sec = std::max(0.0, t_part_sec);
  sample.t_ap_sec = std::max(0.0, t_ap_sec);
  sample.sum_act_cells = gpu_active ? tot_act_cells : tot_reg_cells;
  sample.sum_warp_weighted = any_warp_obs ? tot_warp_weighted : 0.0;
  sample.sum_host_phys_sec = any_host_obs ? tot_host_sec : 0.0;
  sample.num_grids = nloc;

  auto &star_tbl = enzo::particles::RankStarTable::instance();
  auto &ap_tbl = enzo::particles::RankActiveParticleTable::instance();
  const int n_live_stars_lvl = std::max(0, star_tbl.level_end(level) - star_tbl.level_begin(level));
  int n_live_aps_lvl = 0;
  for (int tid = 0; tid < EnabledActiveParticlesCount; ++tid) {
    n_live_aps_lvl += std::max(0, ap_tbl.level_end(tid, level) - ap_tbl.level_begin(tid, level));
  }
  sample.num_ap_leaf =
      static_cast<std::int64_t>(n_live_stars_lvl) + static_cast<std::int64_t>(n_live_aps_lvl);

  const double f_cool = GetLevelCostKalman(level).cool_fraction();
  for (int k = 0; k < nloc; ++k) {
    grid *g = Grids[loc_indices[static_cast<std::size_t>(k)]]->GridData;
    const double hp_factor =
        HPParams.enabled ? static_cast<double>(g->ComputeHPGridWorkFactor()) : 1.0;
    const double eff_cells = pad_cells[static_cast<std::size_t>(k)] * hp_factor;
    const double eff_eta =
        (1.0 - f_cool) + f_cool * static_cast<double>(g->GetLoadBalanceStiffnessEta());
    sample.sum_eta_eff_cells += eff_eta * eff_cells;
    sample.num_part_leaf += std::max(0, g->ReturnNumberOfParticles());
  }
  // Subtract ONLY store-backed live RankStarTable stars (not non-store ActiveParticles) from total
  // leaf particles so active stars are not double-billed while DM counts stay exact.
  const auto store_backed_stars = static_cast<std::int64_t>(n_live_stars_lvl);
  sample.num_part_leaf = std::max<std::int64_t>(0, sample.num_part_leaf - store_backed_stars);

  // Step 4: Append into mutex-guarded pending buffer for averaging at next LB=5 rebuild.
  AccumulateLocalRankPhaseSample(level, sample);
}

LevelCostKalman &GetLevelCostKalman(int level) noexcept {
  const int lv = std::clamp(level, 0, kMaxTrackedLevels - 1);
  return level_kalman_table()[static_cast<std::size_t>(lv)];
}

// Resets every level's `LevelCostKalman` using `enzo::target::gpu_active()` and
// `GlobalLoadBalanceConfig()`, and clears all pending phase accumulators, stiffness baselines
// (to 1.0 warp / 0.0 host), and excluded timer buckets under `pend.mtx`. Host-only, noexcept.
void ResetAllLevelCostModels() noexcept {
  const bool gpu_on = enzo::target::gpu_active();
  const LoadBalanceConfig &cfg = GlobalLoadBalanceConfig();
  auto &tbl = level_kalman_table();
  for (int l = 0; l < kMaxTrackedLevels; ++l) {
    tbl[static_cast<std::size_t>(l)].Reset(gpu_on, cfg.particle_weight, cfg.active_particle_weight);
  }
  PendingRankPhaseState &pend = pending_phase_state();
  std::lock_guard<std::mutex> lock(pend.mtx);
  for (int l = 0; l < kMaxTrackedLevels; ++l) {
    pend.acc[static_cast<std::size_t>(l)] = RankPhaseSample{};
    pend.subcycles[static_cast<std::size_t>(l)] = 0;
    pend.global_mean_wm[static_cast<std::size_t>(l)] = 1.0;
    pend.global_mean_host_spc[static_cast<std::size_t>(l)] = 0.0;
    pend.dep_part_sec[static_cast<std::size_t>(l)] = 0.0;
    pend.star_barrier_sec[static_cast<std::size_t>(l)] = 0.0;
  }
}

// Sums one subcycle's rank-local `RankPhaseSample` fields (wall seconds, weighted cells, grid
// and particle/AP counts) into `PendingRankPhaseState::acc[level]` and increments `subcycles`.
// Thread-safe via `pend.mtx`; ignores out-of-range levels. Host-only, noexcept, no MPI.
void AccumulateLocalRankPhaseSample(int level, const RankPhaseSample &sample) noexcept {
  if (level < 0 || level >= kMaxTrackedLevels) {
    return;
  }
  PendingRankPhaseState &pend = pending_phase_state();
  std::lock_guard<std::mutex> lock(pend.mtx);
  const std::size_t lv = static_cast<std::size_t>(level);
  RankPhaseSample &dst = pend.acc[lv];
  dst.t_mesh_sec += sample.t_mesh_sec;
  dst.t_part_sec += sample.t_part_sec;
  dst.t_ap_sec += sample.t_ap_sec;
  dst.sum_eta_eff_cells += sample.sum_eta_eff_cells;
  dst.sum_act_cells += sample.sum_act_cells;
  dst.sum_warp_weighted += sample.sum_warp_weighted;
  dst.sum_host_phys_sec += sample.sum_host_phys_sec;
  dst.num_grids += sample.num_grids;
  dst.num_part_leaf += sample.num_part_leaf;
  dst.num_ap_leaf += sample.num_ap_leaf;
  ++pend.subcycles[lv];
}

// Pops and zeroes `PendingRankPhaseState::acc[level]` and `subcycles[level]` under `pend.mtx`,
// dividing accumulated totals by `nsub` when `nsub > 1` to yield a per-subcycle mean sample.
// Floors positive `num_grids` at 1 after rounding; returns zeroed sample for invalid levels.
RankPhaseSample ConsumeLocalRankPhaseSample(int level) noexcept {
  if (level < 0 || level >= kMaxTrackedLevels) {
    return {};
  }
  PendingRankPhaseState &pend = pending_phase_state();
  std::lock_guard<std::mutex> lock(pend.mtx);
  const std::size_t lv = static_cast<std::size_t>(level);
  RankPhaseSample out = pend.acc[lv];
  const int nsub = pend.subcycles[lv];
  pend.acc[lv] = RankPhaseSample{};
  pend.subcycles[lv] = 0;
  if (nsub > 1) {
    const double inv = 1.0 / static_cast<double>(nsub);
    out.t_mesh_sec *= inv;
    out.t_part_sec *= inv;
    out.t_ap_sec *= inv;
    out.sum_eta_eff_cells *= inv;
    out.sum_act_cells *= inv;
    out.sum_warp_weighted *= inv;
    out.sum_host_phys_sec *= inv;
    if (out.num_grids > 0) {
      out.num_grids = std::max<std::int64_t>(
          1, static_cast<std::int64_t>(std::llround(static_cast<double>(out.num_grids) * inv)));
    }
    out.num_part_leaf =
        static_cast<std::int64_t>(std::llround(static_cast<double>(out.num_part_leaf) * inv));
    out.num_ap_leaf =
        static_cast<std::int64_t>(std::llround(static_cast<double>(out.num_ap_leaf) * inv));
  }
  return out;
}

// Updates cached level-wide active-cell-weighted warp multiplier (>= 1.0) and host physics
// sec/cell baselines from `all_samples[0..num_ranks-1]` produced by LB=5's `MPI_Allgather`.
// Leaves either baseline unchanged if no rank provides finite positive samples. Thread-safe.
void UpdateLevelGlobalStiffnessBaseline(int level, const RankPhaseSample *all_samples,
                                        int num_ranks) noexcept {
  if (level < 0 || level >= kMaxTrackedLevels || all_samples == nullptr || num_ranks <= 0) {
    return;
  }
  double tot_warp_cells = 0.0;
  double tot_warp_weighted = 0.0;
  double tot_host_cells = 0.0;
  double tot_host_sec = 0.0;
  for (int p = 0; p < num_ranks; ++p) {
    const RankPhaseSample &s = all_samples[p];
    if (s.sum_act_cells > 0.0 && std::isfinite(s.sum_act_cells)) {
      if (s.sum_warp_weighted > 0.0 && std::isfinite(s.sum_warp_weighted)) {
        tot_warp_cells += s.sum_act_cells;
        tot_warp_weighted += s.sum_warp_weighted;
      }
      if (s.sum_host_phys_sec > 0.0 && std::isfinite(s.sum_host_phys_sec)) {
        tot_host_cells += s.sum_act_cells;
        tot_host_sec += s.sum_host_phys_sec;
      }
    }
  }
  PendingRankPhaseState &pend = pending_phase_state();
  std::lock_guard<std::mutex> lock(pend.mtx);
  const std::size_t lv = static_cast<std::size_t>(level);
  if (tot_warp_cells > 0.0 && tot_warp_weighted > 0.0) {
    pend.global_mean_wm[lv] = std::max(1.0, tot_warp_weighted / tot_warp_cells);
  }
  if (tot_host_cells > 0.0 && tot_host_sec > 0.0) {
    pend.global_mean_host_spc[lv] = tot_host_sec / tot_host_cells;
  }
}

// ============================================================================
// Subcycle-Weighted Cumulative Straggler Debt Tracker
// ============================================================================

StragglerDebtTracker &StragglerDebtTracker::instance() noexcept {
  static StragglerDebtTracker tr;
  return tr;
}

void StragglerDebtTracker::Reset(int num_ranks) noexcept {
  num_ranks_ = std::max(0, num_ranks);
  for (auto &vec : level_excess_sec_) {
    vec.assign(static_cast<std::size_t>(num_ranks_), 0.0);
  }
}

void StragglerDebtTracker::ClearLevelsAbove(int max_live_level) noexcept {
  const int start_lvl = std::max(0, max_live_level + 1);
  for (int l = start_lvl; l < kMaxLevels; ++l) {
    std::fill(level_excess_sec_[static_cast<std::size_t>(l)].begin(),
              level_excess_sec_[static_cast<std::size_t>(l)].end(), 0.0);
  }
}

// Stores signed per-rank excess load `subcycle_weight * (rank_load_sec[p] - mean_load)` in
// root-step-weighted seconds for `level`, resetting storage if `num_ranks` changes. Positive
// entries denote overloaded stragglers; negative entries credit underloaded ranks. Host-only.
void StragglerDebtTracker::SetLevelExcessLoad(int level, const double *rank_load_sec, int num_ranks,
                                              int subcycle_weight) noexcept {
  if (level < 0 || level >= kMaxLevels || rank_load_sec == nullptr || num_ranks <= 0) {
    return;
  }
  if (num_ranks_ != num_ranks) {
    Reset(num_ranks);
  }
  double mean_load = 0.0;
  for (int p = 0; p < num_ranks; ++p) {
    mean_load += rank_load_sec[p];
  }
  mean_load /= static_cast<double>(num_ranks);

  const double w = static_cast<double>(std::max(1, subcycle_weight));
  std::vector<double> &dst = level_excess_sec_[static_cast<std::size_t>(level)];
  dst.resize(static_cast<std::size_t>(num_ranks), 0.0);
  for (int p = 0; p < num_ranks; ++p) {
    // Signed excess load relative to level mean: positive on overloaded stragglers,
    // negative on underloaded ranks so finer levels counter-balance constructive stacking.
    dst[static_cast<std::size_t>(p)] = w * (rank_load_sec[p] - mean_load);
  }
}

// Sums root-step-weighted excess loads over levels 0..`max_coarse_level`, dividing by
// `target_subcycle_weight` to express cumulative coarse straggler debt in per-subcycle seconds
// of the target fine level. Zero-fills `out_debt_sec` on rank-count mismatch or invalid level.
void StragglerDebtTracker::ComputeCumulativeDebtBelow(int max_coarse_level, int num_ranks,
                                                      std::vector<double> &out_debt_sec,
                                                      int target_subcycle_weight) const {
  out_debt_sec.assign(static_cast<std::size_t>(std::max(0, num_ranks)), 0.0);
  if (num_ranks <= 0 || num_ranks_ != num_ranks || max_coarse_level < 0) {
    return;
  }
  const int hi = std::min(max_coarse_level, kMaxLevels - 1);
  const double inv_target_w = 1.0 / static_cast<double>(std::max(1, target_subcycle_weight));
  // Each level l <= hi already stores root-step-weighted excess
  // `w_l * (L_p^{(l)} - mean(L^{(l)}))`. Dividing their sum by `target_subcycle_weight`
  // expresses cumulative coarse straggler debt in exact per-subcycle seconds of the target fine
  // level.
  for (int l = 0; l <= hi; ++l) {
    const std::vector<double> &v = level_excess_sec_[static_cast<std::size_t>(l)];
    if (static_cast<int>(v.size()) != num_ranks) {
      continue;
    }
    for (int p = 0; p < num_ranks; ++p) {
      out_debt_sec[static_cast<std::size_t>(p)] += inv_target_w * v[static_cast<std::size_t>(p)];
    }
  }
}

}  // namespace enzo::lb
