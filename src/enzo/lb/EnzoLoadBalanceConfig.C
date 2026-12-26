/***********************************************************************
/
/  TOPOLOGY- & TREE-AWARE HYBRID LOAD BALANCING CONFIGURATION I/O
/
************************************************************************/

#include "lb/EnzoLoadBalanceConfig.h"

#include <cmath>
#include <cstdlib>
#include <cstring>

#include "EnzoParamIO.h"
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"

namespace enzo::lb {

LoadBalanceConfig &GlobalLoadBalanceConfig() noexcept {
  static LoadBalanceConfig g_cfg{};
  return g_cfg;
}

// Returns true unconditionally under `BITWISE_IDENTICALITY`; otherwise inspects
// `ENZO_DETERMINISTIC_LB`, treating unset/empty or 0/false/FALSE/off/OFF as false.
bool DeterministicLoadBalanceForced() noexcept {
#ifdef BITWISE_IDENTICALITY
  return true;
#else
  const char *env = std::getenv("ENZO_DETERMINISTIC_LB");
  if (env == nullptr || env[0] == '\0') {
    return false;
  }
  return (std::strcmp(env, "0") != 0 && std::strcmp(env, "false") != 0 &&
          std::strcmp(env, "FALSE") != 0 && std::strcmp(env, "off") != 0 &&
          std::strcmp(env, "OFF") != 0);
#endif
}

int EffectiveLoadBalanceCostModel(const LoadBalanceConfig &cfg) noexcept {
  if (DeterministicLoadBalanceForced()) {
    return 0;
  }
  return (cfg.cost_model == 0) ? 0 : 1;
}

void SetDefaultLoadBalanceConfig(LoadBalanceConfig &cfg) noexcept {
  cfg = LoadBalanceConfig{};
}

// Parses one parameter-file `line` against all 11 `LoadBalancing*` keys via `enzo::read_param`,
// returning the count of matched keys (0 if `line` is null or unrecognized). Host-only, no MPI.
int ReadLoadBalanceConfigParam(const char *line, LoadBalanceConfig &cfg) {
  if (line == nullptr) {
    return 0;
  }
  int ret = 0;
  ret += enzo::read_param(line, "LoadBalancingCostModel", cfg.cost_model);
  ret += enzo::read_param(line, "LoadBalancingImbalanceTolerance", cfg.imbalance_tolerance);
  ret += enzo::read_param(line, "LoadBalancingRankMemoryHeadroom", cfg.rank_memory_headroom);
  ret += enzo::read_param(line, "LoadBalancingNodeMemoryHeadroom", cfg.node_memory_headroom);
  ret += enzo::read_param(line, "LoadBalancingParticleWeight", cfg.particle_weight);
  ret += enzo::read_param(line, "LoadBalancingActiveParticleWeight", cfg.active_particle_weight);
  ret += enzo::read_param(line, "LoadBalancingPrePlaceRebuild", cfg.pre_place_rebuild);
  ret += enzo::read_param(line, "LoadBalancingRanksPerNUMA", cfg.ranks_per_numa);
  ret += enzo::read_param(line, "LoadBalancingNodesPerSwitch", cfg.nodes_per_switch);
  ret += enzo::read_param(line, "LoadBalancingSwitchesPerGroup", cfg.switches_per_group);
  ret += enzo::read_param(line, "LoadBalancingVerbosity", cfg.verbosity);
  return ret;
}

// Validates all 11 `LoadBalanceConfig` parameters after parsing, aborting via `ENZO_VFAIL` on
// non-finite, out-of-range, or invalid binary flags (`cost_model` and `pre_place_rebuild` in
// {0, 1}, tolerance in [0, 1], headroom >= 1.0, weights >= 0.0, topology/verbosity >= 0).
// Returns `SUCCESS` when all invariants hold; host-only, no MPI.
int ValidateLoadBalanceConfig(const LoadBalanceConfig &cfg) {
  if (cfg.cost_model != 0 && cfg.cost_model != 1) {
    ENZO_VFAIL("LoadBalancingCostModel = {} must be 0 (structural) or 1 (online Kalman).\n",
               cfg.cost_model);
  }
  if (!std::isfinite(cfg.imbalance_tolerance) || cfg.imbalance_tolerance < 0.0 ||
      cfg.imbalance_tolerance > 1.0) {
    ENZO_VFAIL("LoadBalancingImbalanceTolerance = {:g} must lie in [0.0, 1.0].\n",
               cfg.imbalance_tolerance);
  }
  if (!std::isfinite(cfg.rank_memory_headroom) || cfg.rank_memory_headroom < 1.0) {
    ENZO_VFAIL("LoadBalancingRankMemoryHeadroom = {:g} must be >= 1.0.\n",
               cfg.rank_memory_headroom);
  }
  if (!std::isfinite(cfg.node_memory_headroom) || cfg.node_memory_headroom < 1.0) {
    ENZO_VFAIL("LoadBalancingNodeMemoryHeadroom = {:g} must be >= 1.0.\n",
               cfg.node_memory_headroom);
  }
  if (!std::isfinite(cfg.particle_weight) || cfg.particle_weight < 0.0) {
    ENZO_VFAIL("LoadBalancingParticleWeight = {:g} must be >= 0.0.\n", cfg.particle_weight);
  }
  if (!std::isfinite(cfg.active_particle_weight) || cfg.active_particle_weight < 0.0) {
    ENZO_VFAIL("LoadBalancingActiveParticleWeight = {:g} must be >= 0.0.\n",
               cfg.active_particle_weight);
  }
  // Validate discrete rebuild toggle, topology overrides (0 = auto-discover), and verbosity.
  if (cfg.pre_place_rebuild != 0 && cfg.pre_place_rebuild != 1) {
    ENZO_VFAIL("LoadBalancingPrePlaceRebuild = {} must be 0 or 1.\n", cfg.pre_place_rebuild);
  }
  if (cfg.ranks_per_numa < 0) {
    ENZO_VFAIL("LoadBalancingRanksPerNUMA = {} must be >= 0.\n", cfg.ranks_per_numa);
  }
  if (cfg.nodes_per_switch < 0) {
    ENZO_VFAIL("LoadBalancingNodesPerSwitch = {} must be >= 0.\n", cfg.nodes_per_switch);
  }
  if (cfg.switches_per_group < 0) {
    ENZO_VFAIL("LoadBalancingSwitchesPerGroup = {} must be >= 0.\n", cfg.switches_per_group);
  }
  if (cfg.verbosity < 0) {
    ENZO_VFAIL("LoadBalancingVerbosity = {} must be >= 0.\n", cfg.verbosity);
  }
  return SUCCESS;
}

// Writes all 11 `LoadBalanceConfig` fields in canonical order to an open `enzo::ParamSection`.
// Host-only, no MPI.
void WriteLoadBalanceConfigParams(enzo::ParamSection &sec, const LoadBalanceConfig &cfg) {
  sec.write("LoadBalancingCostModel", cfg.cost_model);
  sec.write("LoadBalancingImbalanceTolerance", cfg.imbalance_tolerance);
  sec.write("LoadBalancingRankMemoryHeadroom", cfg.rank_memory_headroom);
  sec.write("LoadBalancingNodeMemoryHeadroom", cfg.node_memory_headroom);
  sec.write("LoadBalancingParticleWeight", cfg.particle_weight);
  sec.write("LoadBalancingActiveParticleWeight", cfg.active_particle_weight);
  sec.write("LoadBalancingPrePlaceRebuild", cfg.pre_place_rebuild);
  sec.write("LoadBalancingRanksPerNUMA", cfg.ranks_per_numa);
  sec.write("LoadBalancingNodesPerSwitch", cfg.nodes_per_switch);
  sec.write("LoadBalancingSwitchesPerGroup", cfg.switches_per_group);
  sec.write("LoadBalancingVerbosity", cfg.verbosity);
}

void WriteLoadBalanceConfigParams(FILE *fptr, const LoadBalanceConfig &cfg) {
  if (fptr == nullptr) {
    return;
  }
  enzo::ParamSection sec(fptr, "Load Balancing");
  WriteLoadBalanceConfigParams(sec, cfg);
}

}  // namespace enzo::lb
