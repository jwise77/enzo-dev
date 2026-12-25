/***********************************************************************
/
/  TWO-SCALE CENTERED KALMAN & HYBRID SIMT/HOST STIFFNESS COST MODEL
/  (LoadBalancing = 5)
/
/  PURPOSE:
/    1. Scale 1 (LevelCostKalman, RT-6): Mean-centered 2x2 Tikhonov-
/       regularized, KKT-projected mesh Kalman filter [theta_bar, theta_cell]
/       -> [theta_0, theta_cell] >= 0 (100% observable even at P = 1..3 and
/       uniform patch sizes while conserving total predicted mesh time)
/       plus independent 1D scalar Kalman filters for theta_part, theta_cic,
/       and theta_ap.
/    2. Scale 2 (GridStiffnessKalman, RT-7): Hybrid SIMT warp-max GPU cooling
/       ODE substep + thread-normalized host fallback (CPU Grackle, thermal
/       conduction, CR diffusion) + DistributedSphereEngine sub-brick cell
/       proxy 1D stiffness filter with innovation-triggered jump adaptation
/       (1-2 subcycle shock/star-birth response) and volume-overlap-weighted
/       regrid inheritance.
/    3. Subcycle-weighted cumulative straggler debt tracker (RT-9).
/
/    Never include this header from macros_and_parameters.h, Grid.h, or
/    global_data.h.
/
************************************************************************/

#ifndef ENZO_LB_COST_MODEL_H_
#define ENZO_LB_COST_MODEL_H_

#include <array>
#include <cstddef>
#include <cstdint>
#include <vector>

#include "EnzoTypes.h"
#include "lb/EnzoLoadBalanceConfig.h"

class grid;
struct HierarchyEntry;

namespace enzo::lb {

inline constexpr float kMinStiffnessEta = 0.5f;
inline constexpr float kMaxStiffnessEta = 20.0f;
inline constexpr float kMinStiffnessEtaCpu = 0.7f;
inline constexpr float kMaxStiffnessEtaCpu = 3.0f;
inline constexpr float kDefaultStiffnessEta = 1.0f;
inline constexpr float kDefaultStiffnessVar = 1.0f;
inline constexpr double kMinThetaCellSec = 1.0e-11;
inline constexpr double kCicToLeafParticleRatio = 0.35;

// Padded cell count (active + ghost zones) matching hydro/gravity stencil volume.
double ComputeGridPaddedCells(grid *g) noexcept;

struct RankPhaseSample {
  double t_mesh_sec = 0.0;
  double t_part_sec = 0.0;
  double t_ap_sec = 0.0;
  double sum_eta_eff_cells = 0.0;
  double sum_act_cells = 0.0;
  double sum_warp_weighted = 0.0;
  double sum_host_phys_sec = 0.0;
  std::int64_t num_grids = 0;
  std::int64_t num_part_leaf = 0;
  std::int64_t num_ap_leaf = 0;
};

struct KalmanUpdateTrace {
  int num_samples = 0;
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

class LevelCostKalman {
 public:
  LevelCostKalman() noexcept { Reset(false, 2.0, 64.0); }

  void Reset(bool gpu_active, double particle_weight = 2.0,
             double active_particle_weight = 64.0) noexcept;

  // Initializes Scale-1 prior from the warm-start database (interpolated from simulation/layout
  // characteristics on restart) with conservative initial covariance and automatic subcycle-1
  // hardware-speed rescaling if observed timing differs substantially from the database.
  void WarmStart(double theta_0, double theta_cell, double theta_part, double theta_ap,
                 double f_cool, double mean_cells) noexcept;

  // Updates Scale-1 centered 2x2 mesh filter + 1D particle/active-star filters from P rank samples.
  void UpdateFromRankSamples(const RankPhaseSample *samples, int num_ranks, bool gpu_active,
                             double particle_weight = 2.0, double active_particle_weight = 64.0,
                             KalmanUpdateTrace *trace_out = nullptr) noexcept;

  double PredictGridComputeSec(double eta_g, double n_cell_eff, enzo::ParticleID n_part_leaf,
                               int n_ap_leaf, enzo::ParticleID n_part_cic) const noexcept;

  double theta_0() const noexcept { return theta_0_; }
  double theta_cell() const noexcept { return theta_cell_; }
  double theta_part() const noexcept { return theta_part_; }
  double theta_ap() const noexcept { return theta_ap_; }
  double theta_cic() const noexcept { return theta_part_ * kCicToLeafParticleRatio; }
  double cool_fraction() const noexcept { return f_cool_; }
  double mean_eff_cells() const noexcept { return last_mean_cells_; }
  std::uint64_t update_count() const noexcept { return updates_; }
  bool warm_started() const noexcept { return warm_started_; }

 private:
  double theta_0_ = 0.0;
  double theta_cell_ = 1.0e-7;
  double theta_part_ = 2.0e-7;
  double theta_ap_ = 6.4e-6;
  double f_cool_ = 0.20;
  double last_mean_cells_ = 4096.0;

  // 2x2 symmetric covariance for centered state [theta_bar, theta_cell]^T.
  double P00_ = 1.0e-6;
  double P01_ = 0.0;
  double P11_ = 1.0e-12;

  // 1D variances for theta_part and theta_ap.
  double P_part_ = 1.0e-12;
  double P_ap_ = 1.0e-9;

  std::uint64_t updates_ = 0;
  bool initialized_ = false;
  bool warm_started_ = false;
};

// Deterministic structural compute model (CostModel = 0 / ENZO_DETERMINISTIC_LB = 1)
// scaled to nominal reference seconds so compute and CRUX analytical alpha-beta
// communication share consistent units without any wall-clock dependence.
double PredictDeterministicStructuralSec(double n_cell_eff, enzo::ParticleID n_part_leaf,
                                         int n_ap_leaf, enzo::ParticleID n_part_cic,
                                         bool gpu_active, const LoadBalanceConfig &cfg) noexcept;

// Scale 2: Innovation-triggered 1D Kalman update for per-grid relative stiffness (eta_g, P_g).
void UpdateGridStiffnessKalman(float &eta_hat, float &p_var, double z_obs, bool gpu_active = true,
                               double active_cells = 1024.0) noexcept;

// Overlap-weighted stiffness inheritance from overlapping old fine grids (or coarse parent).
void ComputeInheritedStiffness(double total_old_vol, double sum_vol_eta, double sum_vol_inv_P,
                               float parent_eta, float parent_var, float &out_eta, float &out_var,
                               bool gpu_active = true) noexcept;

// Clean per-level subcycle phase timer accumulators (exclude PDF_Pot from t_part and
// MPI_Allreduce barrier wait from t_ap with zero MPI overhead).
void RecordSubcycleDepPartSec(int level, double dt_sec) noexcept;
double ConsumeSubcycleDepPartSec(int level) noexcept;
void RecordSubcycleStarBarrierSec(int level, double dt_sec) noexcept;
double ConsumeSubcycleStarBarrierSec(int level) noexcept;

// Ingests GPU warp-max ODE substep counts + host-fallback physics timers + sphere sub-brick
// cell proxies across local grids at the end of a level subcycle, normalizing against the
// active-cell-weighted level mean so Scale 2 eta_g remains centered around 1.0.
void FinalizeLocalSubcycleStiffnessAndPhaseSample(HierarchyEntry *const Grids[], int NumberOfGrids,
                                                  int level, int my_proc, bool gpu_active,
                                                  double t_mesh_sec, double t_part_sec,
                                                  double t_ap_sec);

// Global per-level runtime state accessors.
LevelCostKalman &GetLevelCostKalman(int level) noexcept;
void ResetAllLevelCostModels() noexcept;

// Rank-local pending subcycle phase accumulator & level-global stiffness normalization baselines
// (updated from SolveTopologyLoadBalanceLevel's existing MPI_Allgather with zero extra collectives).
void AccumulateLocalRankPhaseSample(int level, const RankPhaseSample &sample) noexcept;
RankPhaseSample ConsumeLocalRankPhaseSample(int level) noexcept;
void UpdateLevelGlobalStiffnessBaseline(int level, const RankPhaseSample *all_samples,
                                        int num_ranks) noexcept;

// Subcycle-weighted cumulative straggler debt tracker across levels 0..Lmax (RT-9).
class StragglerDebtTracker {
 public:
  static StragglerDebtTracker &instance() noexcept;

  void Reset(int num_ranks) noexcept;
  void ClearLevelsAbove(int max_live_level) noexcept;
  void SetLevelExcessLoad(int level, const double *rank_load_sec, int num_ranks,
                          int subcycle_weight) noexcept;
  void ComputeCumulativeDebtBelow(int max_coarse_level, int num_ranks,
                                  std::vector<double> &out_debt_sec,
                                  int target_subcycle_weight = 1) const;

 private:
  static constexpr int kMaxLevels = 64;
  int num_ranks_ = 0;
  std::array<std::vector<double>, kMaxLevels> level_excess_sec_{};
};

}  // namespace enzo::lb

#endif  // ENZO_LB_COST_MODEL_H_
