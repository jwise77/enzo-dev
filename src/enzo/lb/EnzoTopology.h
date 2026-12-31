/***********************************************************************
/
/  MULTI-TIER HARDWARE TOPOLOGY, CGROUP/MPS MEMORY CEILINGS, &
/  CONTENDED TIERED ALPHA-BETA COMMUNICATION MODEL (LoadBalancing = 5)
/
/  PURPOSE:
/    Header-firewalled 6-tier hardware topology discovery (Same-Rank <
/    Same-GPU/NUMA < Same-Node < Same-Switch/Chassis < Same-Dragonfly-Group/Pod
/    < Inter-Group), Slurm/Linux cgroup RAM and shared-GPU MPS VRAM
/    budgeting, and contended decomposed alpha-beta tier calibration.
/
/    Never include this header from macros_and_parameters.h, Grid.h, or
/    global_data.h.
/
************************************************************************/

#ifndef ENZO_LB_TOPOLOGY_H_
#define ENZO_LB_TOPOLOGY_H_

#include <array>
#include <cstddef>
#include <cstdint>
#include <string>
#include <vector>

namespace enzo::topo {

inline constexpr int kNumCommTiers = 6;

// Discrete hardware tier distances d in {0..5}:
//   0: same MPI rank
//   1: same physical GPU (MPS / multi-rank single-GPU) or same NUMA domain
//   2: same shared-memory node, cross-NUMA / cross-GPU
//   3: same leaf switch / Cray EX chassis / Fat-Tree rack
//   4: same Dragonfly electrical group / Fat-Tree pod
//   5: inter-group / global fabric hop
inline constexpr std::array<double, kNumCommTiers> kCruxTierDistanceWeights = {0.0, 1.0, 2.0,
                                                                               4.0, 8.0, 16.0};

struct RankLocation {
  int mpi_rank = 0;
  int topo_index = 0;
  int group_id = 0;
  int switch_id = 0;
  int node_id = 0;
  int numa_id = 0;
  int gpu_domain_id = -1;
  int local_rank = 0;
  int ranks_sharing_gpu = 1;
};

struct TopologyInfo {
  int num_ranks = 1;
  int num_numas = 1;
  int num_nodes = 1;
  int num_switches = 1;
  int num_groups = 1;
  bool gpu_active = false;

  // Indexed by mpi_rank in [0, num_ranks).
  std::vector<RankLocation> ranks;

  // Topology-canonical ordering of MPI ranks (lexicographic by group -> switch
  // -> node -> numa -> gpu_domain -> local_rank -> mpi_rank).
  std::vector<int> topo_to_mpi_rank;
  std::vector<int> mpi_to_topo_index;

  // CSR hierarchy tables:
  //   groups   -> switches
  //   switches -> nodes
  //   nodes    -> numas & ranks
  //   numas    -> ranks
  std::vector<int> group_switch_offsets;
  std::vector<int> group_switches;

  std::vector<int> switch_node_offsets;
  std::vector<int> switch_nodes;

  std::vector<int> node_numa_offsets;
  std::vector<int> node_numas;

  std::vector<int> node_rank_offsets;
  std::vector<int> node_ranks;

  std::vector<int> numa_rank_offsets;
  std::vector<int> numa_ranks;

  // Upward parent maps.
  std::vector<int> switch_to_group;
  std::vector<int> node_to_switch;
  std::vector<int> node_to_group;
  std::vector<int> numa_to_node;

  // Hardware memory ceilings (bytes):
  //   per_rank_vram_usable_bytes[p] = (0.90 * gpu_total_vram) / ranks_sharing_gpu (0 if CPU-only)
  //   per_node_ram_usable_bytes[n]  = 0.85 * min(MemTotal, cgroup v1/v2, Slurm allocation)
  std::vector<double> per_rank_vram_usable_bytes;
  std::vector<double> per_node_ram_usable_bytes;
};

struct TierCommModel {
  // Coalesced per-peer-message latency alpha_d [seconds/msg], alpha_0 = 0.
  std::array<double, kNumCommTiers> alpha_sec = {0.0, 1.0e-6, 2.0e-6, 4.0e-6, 8.0e-6, 16.0e-6};

  // Decomposed inverse bandwidth: gamma_d = gamma_stage + gamma_wire[d] [seconds/byte].
  // Updating only gamma_stage online guarantees strict tier monotonicity d = 1..5.
  double gamma_stage_sec_per_byte = 2.5e-11;
  std::array<double, kNumCommTiers> gamma_wire_sec_per_byte = {0.0,     1.0e-11, 3.0e-11,
                                                               8.0e-11, 1.6e-10, 3.2e-10};

  bool calibrated = false;
  bool deterministic = false;

  double alpha(int tier) const noexcept {
    if (tier <= 0) {
      return 0.0;
    }
    const int d = (tier >= kNumCommTiers) ? (kNumCommTiers - 1) : tier;
    return alpha_sec[static_cast<std::size_t>(d)];
  }

  double gamma(int tier) const noexcept {
    if (tier <= 0) {
      return 0.0;
    }
    const int d = (tier >= kNumCommTiers) ? (kNumCommTiers - 1) : tier;
    return gamma_stage_sec_per_byte + gamma_wire_sec_per_byte[static_cast<std::size_t>(d)];
  }
};

// Pure topology & memory-ceiling parsers (exposed for deterministic unit testing).
bool ParseSlurmTopologyAddr(const char *addr, std::string &group_key_out,
                            std::string &switch_key_out);
bool ParseCrayXname(const char *xname, std::string &group_key_out, std::string &switch_key_out);
bool ParseSlingshotAmaMac(const char *mac_str, int &group_id_out, int &switch_id_out);
bool ParseHostnameRackPrefix(const char *hostname, std::string &group_key_out,
                             std::string &rack_key_out);
bool ParseLinuxCpuList(const char *cpulist_text, std::vector<int> &cpus_out);

std::uint64_t ComputeUsableNodeRamBytes(std::uint64_t proc_meminfo_bytes,
                                        std::uint64_t cgroup_v2_max_bytes,
                                        std::uint64_t cgroup_v1_limit_bytes,
                                        std::uint64_t slurm_node_mem_bytes) noexcept;

double ComputeUsableRankVramBytes(std::uint64_t gpu_total_vram_bytes,
                                  int ranks_sharing_gpu) noexcept;

// Builds complete CSR tables & canonical rank order from per-rank location metadata.
TopologyInfo BuildTopologyFromLocations(const std::vector<RankLocation> &raw_locs,
                                        const std::vector<double> &rank_vram_usable,
                                        const std::vector<double> &node_ram_usable,
                                        bool gpu_active);

// Synthetic cluster builder (e.g., 4,096-node Dragonfly or multi-rack Fat-Tree) for unit tests.
TopologyInfo BuildSyntheticTopology(int num_groups, int switches_per_group, int nodes_per_switch,
                                    int numas_per_node, int ranks_per_numa,
                                    double rank_vram_usable_bytes = 0.0,
                                    double node_ram_usable_bytes = 0.0, bool cyclic_ranks = false,
                                    int ranks_sharing_gpu = 1);

int RankPairTierDistance(const TopologyInfo &topo, int rank_u, int rank_v) noexcept;

// Live runtime topology discovery & caching.
const TopologyInfo &DiscoverHardwareTopology(int ranks_per_numa_override = 0,
                                             int nodes_per_switch_override = 0,
                                             int switches_per_group_override = 0,
                                             bool force_rediscover = false);

// Tiered alpha-beta communication models & gated < 5 ms concurrent contended calibration.
TierCommModel MakeAnalyticalTierCommModel() noexcept;
TierCommModel MakeDefaultCalibratedPriorModel() noexcept;
void EnforceTierModelMonotonicity(TierCommModel &model) noexcept;

TierCommModel &GlobalTierCommModel() noexcept;

void CalibrateTopologyTiers(const TopologyInfo &topo, TierCommModel &model,
                            bool allow_mpi_pingpong);

// Non-stall online local staging inverse-bandwidth 1D Kalman estimator.
void ResetLocalStagingEstimator(double prior_gamma_sec_per_byte = 2.5e-11) noexcept;
void RecordLocalStagingSample(std::size_t bytes, double elapsed_sec) noexcept;
double GetLocalStagingGammaSecPerByte() noexcept;
void ApplyTierCommStagingRates(TierCommModel &model, const double *all_g, int count);
void SyncTierCommStagingRate(TierCommModel &model);

}  // namespace enzo::topo

#endif  // ENZO_LB_TOPOLOGY_H_
