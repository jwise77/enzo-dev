/***********************************************************************
/
/  TOPOLOGY- & TREE-AWARE HYBRID LOAD BALANCING CONFIGURATION
/  (LoadBalancing = 5)
/
/  PURPOSE:
/    Header-firewalled 11-parameter user configuration struct and
/    compile-time solver constants for LoadBalancing = 5.
/    Never include EnzoParamIO.h or heavy STL/MPI headers here.
/
************************************************************************/

#ifndef ENZO_LB_CONFIG_H_
#define ENZO_LB_CONFIG_H_

#include <cstdio>

namespace enzo {
class ParamSection;
}  // namespace enzo

namespace enzo::lb {

// Tuned solver hyperparameters (plan_topology_load_balancing.md Component 2).
inline constexpr double kCommOverlapFactor = 0.85;
inline constexpr double kNetworkTrafficWeight = 0.05;
inline constexpr double kStragglerDebtWeight = 0.35;
inline constexpr double kProxySplitMaxWorkFrac = 0.50;
inline constexpr double kProxySplitMaxMemFrac = 0.45;

struct LoadBalanceConfig {
  // 0 = deterministic structural + analytical CRUX 3D byte/tier alpha-beta;
  // 1 = online centered 2-scale Kalman + contended communication calibration.
  int cost_model = 1;

  // Stage 0 critical-path hysteresis tolerance (max_p(L_p + debt_p) <= (1 + eps) * mean(L)).
  double imbalance_tolerance = 0.05;

  // Hybrid cumulative memory caps across levels 0 .. i+1.
  double rank_memory_headroom = 1.10;
  double node_memory_headroom = 1.15;

  // Cell-equivalent structural particle & active-star/AP weights (prior for CostModel=1;
  // exact weight for CostModel=0).
  double particle_weight = 2.0;
  double active_particle_weight = 64.0;

  // 1 = pre-place empty proxy subgrids before AllocateBaryonSlab / prolongation / CopyZones;
  // 0 = post-copy migration fallback.
  int pre_place_rebuild = 1;

  // Optional topology overrides (0 = automatic hardware discovery).
  int ranks_per_numa = 0;
  int nodes_per_switch = 0;
  int switches_per_group = 0;

  // Diagnostic telemetry verbosity (0 = quiet, 1 = summary, 2 = per-level detail).
  int verbosity = 1;
};

LoadBalanceConfig &GlobalLoadBalanceConfig() noexcept;

bool DeterministicLoadBalanceForced() noexcept;
int EffectiveLoadBalanceCostModel(const LoadBalanceConfig &cfg) noexcept;

void SetDefaultLoadBalanceConfig(LoadBalanceConfig &cfg) noexcept;
int ReadLoadBalanceConfigParam(const char *line, LoadBalanceConfig &cfg);
int ValidateLoadBalanceConfig(const LoadBalanceConfig &cfg);
void WriteLoadBalanceConfigParams(FILE *fptr, const LoadBalanceConfig &cfg);
void WriteLoadBalanceConfigParams(enzo::ParamSection &sec, const LoadBalanceConfig &cfg);

}  // namespace enzo::lb

#endif  // ENZO_LB_CONFIG_H_
