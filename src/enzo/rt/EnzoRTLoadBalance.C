/***********************************************************************
/
/  TWO-TIER ADAPTIVE THIN-PROXY & HOT-PATCH REPLICATION (ATPHR) PLANNER
/  FOR SPARSE-DOMAIN MORAY RADIATIVE TRANSFER
/
************************************************************************/

#include "rt/EnzoRTLoadBalance.h"

#include <algorithm>
#include <cmath>
#include <numeric>
#include <unordered_set>
#include <vector>

#include "lb/EnzoLoadBalanceConfig.h"
#include "lb/LoadBalanceTopologySFC.h"

namespace enzo::rt {

namespace {

// Resets `plan` to an inactive pass-through placing every grid on its
// `home_proc` with `replica_group_index = -1`.
inline void reset_inactive_plan(const RTGridPlanInput *grids, int num_grids,
                                RTLoadBalancePlan &plan) {
  plan = RTLoadBalancePlan{};
  if (num_grids > 0 && grids != nullptr) {
    plan.primary_proc.resize(static_cast<std::size_t>(num_grids));
    plan.replica_group_index.assign(static_cast<std::size_t>(num_grids), -1);
    for (int g = 0; g < num_grids; ++g) {
      plan.primary_proc[static_cast<std::size_t>(g)] = grids[g].home_proc;
    }
  }
}

// Estimates the peak per-rank Tier-1 overlay migration critical-path time [s]
// under the hardware-tiered alpha-beta `comm_model`. Bills setup + return
// bytes per moved grid and coalesced `2 * alpha` latency once per distinct
// undirected `(home, primary)` rank pair.
double estimate_tier1_comm_critical_path(const RTGridPlanInput *grids, int num_grids,
                                         const std::vector<int> &primary_proc,
                                         const enzo::topo::TopologyInfo &topo,
                                         const enzo::topo::TierCommModel &comm_model) {
  const int nranks = std::max(1, topo.num_ranks);
  std::vector<double> rank_comm(static_cast<std::size_t>(nranks), 0.0);
  // Coalesced peer-pair tracking so latency alpha_d is billed once per distinct (home, primary)
  // pair!
  std::unordered_set<std::uint64_t> seen_pairs;
  seen_pairs.reserve(static_cast<std::size_t>(num_grids) * 2u);

  for (int g = 0; g < num_grids; ++g) {
    const int h = std::clamp(grids[g].home_proc, 0, nranks - 1);
    const int p = std::clamp(primary_proc[static_cast<std::size_t>(g)], 0, nranks - 1);
    if (h == p) {
      continue;
    }
    const int tier = enzo::topo::RankPairTierDistance(topo, h, p);
    const double bytes =
        std::max(0.0, grids[g].tier1_setup_bytes) + std::max(0.0, grids[g].tier1_return_bytes);
    double cost = comm_model.gamma(tier) * bytes;
    const std::uint64_t pkey =
        (static_cast<std::uint64_t>(static_cast<std::uint32_t>(std::min(h, p))) << 32) |
        static_cast<std::uint64_t>(static_cast<std::uint32_t>(std::max(h, p)));
    if (seen_pairs.insert(pkey).second) {
      // One coalesced setup round + one coalesced teardown round.
      cost += 2.0 * comm_model.alpha(tier);
    }
    rank_comm[static_cast<std::size_t>(h)] += cost;
    rank_comm[static_cast<std::size_t>(p)] += cost;
  }

  double max_c = 0.0;
  for (double c : rank_comm) {
    max_c = std::max(max_c, c);
  }
  return max_c;
}

// Estimates peak per-rank per-substep Tier-2 replication communication time [s]
// under hierarchical node-leader exchange: one inter-node absorber + reduction
// transfer per participating remote node, plus intra-node fan-out/reduction.
// On CPU shared memory (`!topo.gpu_active`), absorber broadcast is zero-copy;
// leader-side intra-node cost is weighted by 0.5 to reflect overlap.
double estimate_tier2_comm_per_step(const RTGridPlanInput *grids,
                                    const std::vector<RTReplicaGroupPlan> &groups,
                                    const enzo::topo::TopologyInfo &topo,
                                    const enzo::topo::TierCommModel &comm_model) {
  if (groups.empty()) {
    return 0.0;
  }
  const int nranks = std::max(1, topo.num_ranks);
  const int nnodes = std::max(1, topo.num_nodes);
  std::vector<double> rank_comm(static_cast<std::size_t>(nranks), 0.0);
  std::vector<int> node_rep(static_cast<std::size_t>(nnodes), -1);

  for (const RTReplicaGroupPlan &grp : groups) {
    if (grp.num_replicas <= 1 || grp.replica_ranks.empty()) {
      continue;
    }
    const RTGridPlanInput &gi = grids[grp.grid_flat_id];
    const int prim = std::clamp(grp.replica_ranks[0], 0, nranks - 1);
    const int prim_node =
        (prim < static_cast<int>(topo.ranks.size())) ? topo.ranks[prim].node_id : 0;
    const double abs_b = std::max(0.0, gi.tier2_absorber_bytes);
    const double red_b = std::max(0.0, gi.tier2_reduce_bytes);

    std::fill(node_rep.begin(), node_rep.end(), -1);
    for (int r = 1; r < grp.num_replicas; ++r) {
      const int q = std::clamp(grp.replica_ranks[static_cast<std::size_t>(r)], 0, nranks - 1);
      const int q_node = (q < static_cast<int>(topo.ranks.size())) ? topo.ranks[q].node_id : 0;
      if (q_node >= 0 && q_node < nnodes && node_rep[static_cast<std::size_t>(q_node)] < 0) {
        node_rep[static_cast<std::size_t>(q_node)] = q;
      }
    }

    // 1) Inter-node transfer: 1 absorber message + 1 summed rate reduction per participating remote
    //    node (zero inter-node messages for same-node replicas!).
    for (int nid = 0; nid < nnodes; ++nid) {
      const int rep = node_rep[static_cast<std::size_t>(nid)];
      if (rep < 0 || nid == prim_node) {
        continue;
      }
      const int tier = enzo::topo::RankPairTierDistance(topo, prim, rep);
      const double msg_cost =
          2.0 * comm_model.alpha(tier) + comm_model.gamma(tier) * (abs_b + red_b);
      rank_comm[static_cast<std::size_t>(prim)] += msg_cost;
      rank_comm[static_cast<std::size_t>(rep)] += msg_cost;
    }

    // 2) Intra-node shared-memory / NVLink fan-out & reduction across local replicas.
    for (int r = 1; r < grp.num_replicas; ++r) {
      const int q = std::clamp(grp.replica_ranks[static_cast<std::size_t>(r)], 0, nranks - 1);
      const int q_node = (q < static_cast<int>(topo.ranks.size())) ? topo.ranks[q].node_id : 0;
      const int leader = (q_node == prim_node) ? prim : node_rep[static_cast<std::size_t>(q_node)];
      if (q == leader) {
        continue;
      }
      const int tier_loc =
          std::min(2, std::max(1, enzo::topo::RankPairTierDistance(topo, leader, q)));
      // On CPU shared memory (`!topo.gpu_active`), absorber broadcast is zero-copy!
      const double fan_bytes = topo.gpu_active ? (abs_b + red_b) : red_b;
      const double loc_cost = comm_model.alpha(tier_loc) + comm_model.gamma(tier_loc) * fan_bytes;
      rank_comm[static_cast<std::size_t>(q)] += loc_cost;
      rank_comm[static_cast<std::size_t>(leader)] += 0.5 * loc_cost;
    }
  }

  double max_c = 0.0;
  for (double c : rank_comm) {
    max_c = std::max(max_c, c);
  }
  return max_c;
}

}  // namespace

// Purpose:
//   Computes a two-tier Adaptive Thin-Proxy & Hot-Patch Replication (ATPHR)
//   assignment and 48-cone splitting plan for sparse-domain Moray RT grids
//   over an expected window of `cfg.expected_substeps` substeps.
//
// Cost Model & Gate Criteria:
//   Combines topology-aware single-owner Tier-1 placement
//   (`ComputeTopologyAwareAssignment`) with greedy Tier-2 cone replication for
//   super-grids exceeding `eta_rep * (total_trans_sec / nranks)`. Respects
//   hardware-tiered alpha-beta costs, 90% usable VRAM cap, and node-batched
//   break-even amortization. Activates only when multi-substep savings
//   `k_sub * t_home - (k_sub * (t_plan_comp + tau_t2) + eff_tau_t1)` clear the
//   configured hysteresis and `min_benefit_sec` thresholds.
//
// Algorithm Steps:
//   Step 1: Reset fallback, gate co-located single-GPU ranks, collect active load.
//   Step 2: Stage 1 — build ray-flux/parent-child graph and solve Tier-1 primaries.
//   Step 3: Stage 2 — identify super-grids and greedily select Tier-2 replicas.
//   Step 4: Sort replicas by topology distance and assign 48 contiguous base cones.
//   Step 5: Stage 0 — apply critical-path hysteresis gate and commit `out_plan`.
//
// Residency & Invariants:
//   Pure host planner (no MPI collectives or device allocations); deterministic
//   for identical inputs and topology. Never picks a vacated `home_proc` as a
//   secondary replica; leaves grids on `home_proc` when inactive or gated off.
void ComputeATPHRLoadBalancePlan(const RTGridPlanInput *grids, int num_grids,
                                 const RTRayFluxEdge *edges, int num_edges,
                                 const enzo::topo::TopologyInfo &topo,
                                 const enzo::topo::TierCommModel &comm_model,
                                 const double *base_rank_mem_bytes,
                                 const double *base_node_mem_bytes, const RTLoadBalanceConfig &cfg,
                                 RTLoadBalancePlan &out_plan) {
  // Step 1: Reset inactive fallback and exit if RT load balancing is disabled.
  reset_inactive_plan(grids, num_grids, out_plan);
  const int nranks = std::max(1, topo.num_ranks);
  if (grids == nullptr || num_grids <= 0 || nranks <= 1 || cfg.mode <= 0) {
    return;
  }

  // When running with GPU offload and all MPI ranks share a single physical GPU domain
  // (e.g., 2x4 or 8x1 on one GPU), cross-rank RT migration/replication cannot shorten GPU
  // kernel execution and only amplifies host-device and MPI traffic.
  if (cfg.hysteresis > 0.0 && topo.gpu_active && !topo.ranks.empty()) {
    const int ref_node = topo.ranks[0].node_id;
    const int ref_gpu = topo.ranks[0].gpu_domain_id;
    bool all_same_gpu = (ref_gpu >= 0);
    if (all_same_gpu) {
      for (std::size_t r = 1; r < topo.ranks.size(); ++r) {
        if (topo.ranks[r].node_id != ref_node || topo.ranks[r].gpu_domain_id != ref_gpu) {
          all_same_gpu = false;
          break;
        }
      }
    }
    if (all_same_gpu) {
      out_plan.hysteresis_gated_off = true;
      return;
    }
  }

  // Clamp substep horizon and replica threshold; gather active RT grids.
  const int k_sub = std::max(1, cfg.expected_substeps);
  const double eta_rep = std::clamp(cfg.replica_threshold_eta, 0.25, 1.0);
  const bool allow_tier2 = (cfg.mode == 1);

  std::vector<int> act_fids;
  act_fids.reserve(static_cast<std::size_t>(num_grids));
  std::vector<int> fid_to_act(static_cast<std::size_t>(num_grids), -1);
  std::vector<double> home_rank_load(static_cast<std::size_t>(nranks), 0.0);

  // Accumulate per-grid transport + coupled times onto home ranks.
  double total_trans_sec = 0.0;
  double total_rt_sec = 0.0;
  for (int g = 0; g < num_grids; ++g) {
    const double tt = std::max(0.0, grids[g].t_transport_sec);
    const double tc = std::max(0.0, grids[g].t_coupled_sec);
    const double trt = tt + tc;
    const int hp = std::clamp(grids[g].home_proc, 0, nranks - 1);
    home_rank_load[static_cast<std::size_t>(hp)] += trt;
    if (trt > 0.0) {
      fid_to_act[static_cast<std::size_t>(g)] = static_cast<int>(act_fids.size());
      act_fids.push_back(g);
      total_trans_sec += tt;
      total_rt_sec += trt;
    }
  }

  // Record baseline home critical path t_home; exit if no work or unsplit single grid.
  const int n_act = static_cast<int>(act_fids.size());
  out_plan.active_rt_grids = n_act;
  double t_home = 0.0;
  for (double l : home_rank_load) {
    t_home = std::max(t_home, l);
  }
  out_plan.t_home_per_step_sec = t_home;
  out_plan.t_plan_compute_per_step_sec = t_home;
  if (n_act == 0 || !(total_rt_sec > 0.0)) {
    return;
  }

  // Note: under mode == 2 (single-owner Tier-1 only), 1 single active grid cannot be balanced.
  if (n_act == 1 && !allow_tier2) {
    return;
  }

  const double w_trans_target = total_trans_sec / static_cast<double>(nranks);
  // On CPU with verified intra-node shared memory (MPI_Win_allocate_shared or /dev/shm),
  // same-node Tier-2 broadcast and reduction avoid MPI/network copies, so use a tighter cap
  // (0.35x) for same-node replication while keeping cross-node replication gated (> 0.65x).
  const bool cpu_shm_node_avail =
      (!topo.gpu_active && topo.num_ranks > topo.num_nodes && cfg.node_shared_memory_available);
  const double w_trans_cap =
      (cpu_shm_node_avail ? std::min(eta_rep, 0.35) : eta_rep) * w_trans_target;
  const double w_xnode_thresh = 0.65 * w_trans_target;
  const int r_max = (cfg.max_replicas > 0) ? std::min({nranks, kMaxTier2Replicas, cfg.max_replicas})
                                           : std::min(nranks, kMaxTier2Replicas);

  // -------------------------------------------------------------------------
  // Step 2: Stage 1 — Tier-1 primary subtree assignment.
  // -------------------------------------------------------------------------
  std::vector<int> cand_primary = out_plan.primary_proc;
  if (n_act >= 2) {
    // Build CSR adjacency directly into a flat array (zero per-grid heap allocations).
    static std::vector<int> csr_deg;
    static std::vector<int> csr_off;
    static std::vector<int> csr_cur;
    static std::vector<enzo::lb::SiblingCommEdge> flat_edges;
    csr_deg.assign(static_cast<std::size_t>(n_act), 0);

    if (edges != nullptr && num_edges > 0) {
      for (int e = 0; e < num_edges; ++e) {
        const int u = edges[e].u_flat_id;
        const int v = edges[e].v_flat_id;
        if (u >= 0 && u < num_grids && v >= 0 && v < num_grids && edges[e].ray_comm_bytes > 0.0) {
          const int au = fid_to_act[static_cast<std::size_t>(u)];
          const int av = fid_to_act[static_cast<std::size_t>(v)];
          if (au >= 0 && av >= 0 && au != av) {
            csr_deg[static_cast<std::size_t>(au)] += 1;
            csr_deg[static_cast<std::size_t>(av)] += 1;
          }
        }
      }
    }
    for (int a = 0; a < n_act; ++a) {
      const int g = act_fids[static_cast<std::size_t>(a)];
      const int pf = grids[g].parent_flat_id;
      if (pf >= 0 && pf < num_grids) {
        const int pa = fid_to_act[static_cast<std::size_t>(pf)];
        if (pa >= 0 && pa != a) {
          csr_deg[static_cast<std::size_t>(a)] += 1;
          csr_deg[static_cast<std::size_t>(pa)] += 1;
        }
      }
    }

    csr_off.resize(static_cast<std::size_t>(n_act) + 1u);
    int total_dir_edges = 0;
    for (int a = 0; a < n_act; ++a) {
      csr_off[static_cast<std::size_t>(a)] = total_dir_edges;
      total_dir_edges += csr_deg[static_cast<std::size_t>(a)];
    }
    csr_off[static_cast<std::size_t>(n_act)] = total_dir_edges;
    csr_cur.assign(csr_off.begin(), csr_off.begin() + n_act);
    flat_edges.resize(static_cast<std::size_t>(total_dir_edges));

    if (edges != nullptr && num_edges > 0) {
      for (int e = 0; e < num_edges; ++e) {
        const int u = edges[e].u_flat_id;
        const int v = edges[e].v_flat_id;
        const double b = edges[e].ray_comm_bytes;
        if (u >= 0 && u < num_grids && v >= 0 && v < num_grids && b > 0.0) {
          const int au = fid_to_act[static_cast<std::size_t>(u)];
          const int av = fid_to_act[static_cast<std::size_t>(v)];
          if (au >= 0 && av >= 0 && au != av) {
            flat_edges[static_cast<std::size_t>(csr_cur[static_cast<std::size_t>(au)]++)] = {av, b};
            flat_edges[static_cast<std::size_t>(csr_cur[static_cast<std::size_t>(av)]++)] = {au, b};
          }
        }
      }
    }

    // Also include multi-level parent-child ray-containment edges so H II subtrees stay together.
    for (int a = 0; a < n_act; ++a) {
      const int g = act_fids[static_cast<std::size_t>(a)];
      const int pf = grids[g].parent_flat_id;
      if (pf >= 0 && pf < num_grids) {
        const int pa = fid_to_act[static_cast<std::size_t>(pf)];
        if (pa >= 0 && pa != a) {
          const double lc = std::cbrt(static_cast<double>(grids[g].geom.active_cells()));
          const double face_rays = 6.0 * lc * lc * 96.0;
          flat_edges[static_cast<std::size_t>(csr_cur[static_cast<std::size_t>(a)]++)] = {
              pa, face_rays};
          flat_edges[static_cast<std::size_t>(csr_cur[static_cast<std::size_t>(pa)]++)] = {
              a, face_rays};
        }
      }
    }

    // Cap transport weights under Tier-2 so Stage 1 balances residual post-replication
    // work rather than scattering super-grids; amortize setup/return bytes over k_sub.
    std::vector<enzo::lb::GridBalanceItem> items(static_cast<std::size_t>(n_act));
    for (int a = 0; a < n_act; ++a) {
      const int g = act_fids[static_cast<std::size_t>(a)];
      const RTGridPlanInput &gi = grids[g];
      enzo::lb::GridBalanceItem &it = items[static_cast<std::size_t>(a)];
      it.hkey = gi.hkey;
      const double min_post_rep =
          (r_max > 1) ? (std::max(0.0, gi.t_transport_sec) / static_cast<double>(r_max))
                      : std::max(0.0, gi.t_transport_sec);
      const double tt_capped =
          (allow_tier2 && w_trans_cap > 0.0)
              ? std::min(std::max(0.0, gi.t_transport_sec), std::max(w_trans_cap, min_post_rep))
              : std::max(0.0, gi.t_transport_sec);
      it.work_sec = std::max(1.0e-12, tt_capped + std::max(0.0, gi.t_coupled_sec));
      it.mem_bytes = std::max(0.0, gi.tier1_mem_bytes);
      it.num_particles = 0;
      it.current_proc = std::clamp(gi.home_proc, 0, nranks - 1);
      it.old_proc = it.current_proc;
      if (gi.parent_flat_id >= 0 && gi.parent_flat_id < num_grids) {
        it.parent_proc = std::clamp(grids[gi.parent_flat_id].home_proc, 0, nranks - 1);
      } else {
        it.parent_proc = -1;
      }
      it.root_subtree_proc = it.current_proc;
      const double t1_bytes =
          std::max(0.0, gi.tier1_setup_bytes) + std::max(0.0, gi.tier1_return_bytes);
      // Amortize 1-shot Tier-1 overlay transfer across `k_sub` substeps inside the solver!
      it.saved_old_bytes = t1_bytes / static_cast<double>(k_sub);
      it.full_baryon_bytes = it.saved_old_bytes;
      it.sib_edge_begin = csr_off[static_cast<std::size_t>(a)];
      it.sib_edge_end = csr_off[static_cast<std::size_t>(a) + 1u];
    }

    enzo::lb::LoadBalanceConfig lb_cfg{};
    lb_cfg.cost_model = (cfg.cost_model == 0 || IsDeterministicRTLB()) ? 0 : 1;
    // Allow 5% compute headroom in production (hysteresis > 0) so Pass-2 preserves spatial H II
    // ray locality rather than scattering neighboring grids across ranks for tiny <1% gains.
    lb_cfg.imbalance_tolerance = (cfg.hysteresis > 0.0) ? 0.05 : 0.0;
    lb_cfg.rank_memory_headroom = 1.10;
    lb_cfg.node_memory_headroom = 1.15;

    std::vector<int> act_assigned(static_cast<std::size_t>(n_act), 0);
    if (cfg.hysteresis > 0.0 && nranks > 1) {
      // Home-anchored incremental Tier-1 offload: start from home_proc (0 moves) and migrate
      // only excess heavy active grids off overloaded ranks onto topologically closest
      // underloaded ranks, preserving spatial locality and cutting setup/teardown traffic.
      std::vector<double> s1_item_w(static_cast<std::size_t>(n_act), 0.0);
      std::vector<double> s1_load(static_cast<std::size_t>(nranks), 0.0);
      std::vector<double> s1_mem(static_cast<std::size_t>(nranks), 0.0);
      std::vector<double> s1_node_mem(static_cast<std::size_t>(std::max(1, topo.num_nodes)), 0.0);
      if (base_rank_mem_bytes != nullptr) {
        for (int r = 0; r < nranks; ++r) {
          s1_mem[static_cast<std::size_t>(r)] = std::max(0.0, base_rank_mem_bytes[r]);
        }
      }
      if (base_node_mem_bytes != nullptr) {
        for (int n = 0; n < std::max(1, topo.num_nodes); ++n) {
          s1_node_mem[static_cast<std::size_t>(n)] = std::max(0.0, base_node_mem_bytes[n]);
        }
      }
      std::vector<std::vector<int>> rank_grids(static_cast<std::size_t>(nranks));
      double sum_s1_work = 0.0;
      double node_mem_cap_base = 0.0;
      for (double nm : s1_node_mem) {
        node_mem_cap_base = std::max(node_mem_cap_base, nm);
      }
      const double node_mem_limit = (base_node_mem_bytes != nullptr && node_mem_cap_base > 0.0)
                                        ? (lb_cfg.node_memory_headroom * node_mem_cap_base)
                                        : 0.0;
      // Seed each active grid on its home rank, capping replicated super-grid transport load.
      for (int a = 0; a < n_act; ++a) {
        const int g = act_fids[static_cast<std::size_t>(a)];
        const int hp = items[static_cast<std::size_t>(a)].current_proc;
        act_assigned[static_cast<std::size_t>(a)] = hp;
        double eff_w = items[static_cast<std::size_t>(a)].work_sec;
        if (allow_tier2 && w_trans_cap > 0.0 && r_max > 1 &&
            grids[g].t_transport_sec > w_trans_cap * (1.0 + 1.0e-9)) {
          const int dr = std::clamp(
              static_cast<int>(std::ceil(grids[g].t_transport_sec / w_trans_cap)), 1, r_max);
          eff_w = std::max(0.0, grids[g].t_coupled_sec) +
                  grids[g].t_transport_sec / static_cast<double>(dr);
        }
        s1_item_w[static_cast<std::size_t>(a)] = eff_w;
        s1_load[static_cast<std::size_t>(hp)] += eff_w;
        sum_s1_work += eff_w;
        rank_grids[static_cast<std::size_t>(hp)].push_back(a);
      }
      for (int r = 0; r < nranks; ++r) {
        auto &rg = rank_grids[static_cast<std::size_t>(r)];
        if (rg.size() > 1) {
          std::sort(rg.begin(), rg.end(), [&](int aa, int ab) {
            const double wa = s1_item_w[static_cast<std::size_t>(aa)];
            const double wb = s1_item_w[static_cast<std::size_t>(ab)];
            return (wa != wb) ? (wa > wb) : (aa < ab);
          });
        }
      }

      const double target_s1 = sum_s1_work / static_cast<double>(nranks);
      const double hi_thresh = 1.15 * target_s1;
      std::vector<std::uint8_t> moved_flag(static_cast<std::size_t>(n_act), 0);
      std::vector<std::uint8_t> rank_exhausted(static_cast<std::size_t>(nranks), 0);
      std::vector<double> nbr_affinity(static_cast<std::size_t>(nranks), 0.0);
      std::vector<int> touched_ranks;
      touched_ranks.reserve(32);

      // Iteratively shed one heavy grid at a time from the most overloaded rank (> 1.15x).
      const int max_moves = std::min(n_act, 4 * nranks + n_act / 2);
      for (int mv = 0; mv < max_moves; ++mv) {
        int p_hi = -1;
        double max_l = hi_thresh;
        for (int r = 0; r < nranks; ++r) {
          if (rank_exhausted[static_cast<std::size_t>(r)] == 0 &&
              s1_load[static_cast<std::size_t>(r)] > max_l) {
            max_l = s1_load[static_cast<std::size_t>(r)];
            p_hi = r;
          }
        }
        if (p_hi < 0) {
          break;
        }
        const auto &rg = rank_grids[static_cast<std::size_t>(p_hi)];
        if (rg.size() <= 1) {
          rank_exhausted[static_cast<std::size_t>(p_hi)] = 1;
          continue;
        }
        const double excess = max_l - target_s1;
        int best_a = -1;
        int best_q = -1;
        double best_gain = 0.0;
        double best_tie_score = 1.0e300;
        int tested = 0;

        for (int a : rg) {
          if (moved_flag[static_cast<std::size_t>(a)] != 0) {
            continue;
          }
          const auto &it = items[static_cast<std::size_t>(a)];
          const double wa = s1_item_w[static_cast<std::size_t>(a)];
          if (!(wa > 0.0) || wa < std::max(0.015 * target_s1, 0.02 * excess)) {
            continue;
          }
          if (++tested > 48) {
            break;
          }
          // Accumulate neighbor ray-flux affinity to favor moving grids near their neighbors.
          touched_ranks.clear();
          for (int ei = it.sib_edge_begin; ei < it.sib_edge_end; ++ei) {
            const int nb = flat_edges[static_cast<std::size_t>(ei)].neighbor_grid;
            const int nbp = act_assigned[static_cast<std::size_t>(nb)];
            if (nbr_affinity[static_cast<std::size_t>(nbp)] == 0.0) {
              touched_ranks.push_back(nbp);
            }
            nbr_affinity[static_cast<std::size_t>(nbp)] +=
                flat_edges[static_cast<std::size_t>(ei)].comm_bytes;
          }

          // Score feasible destinations balancing load, memory caps, tier cost, and flux affinity.
          int cand_q = -1;
          double cand_score = 1.0e300;
          const int p_node =
              (p_hi < static_cast<int>(topo.ranks.size())) ? topo.ranks[p_hi].node_id : 0;
          for (int q = 0; q < nranks; ++q) {
            if (q == p_hi) {
              continue;
            }
            const double new_q = s1_load[static_cast<std::size_t>(q)] + wa;
            if (new_q >= max_l - 1.0e-12) {
              continue;
            }
            const int q_node =
                (q < static_cast<int>(topo.ranks.size())) ? topo.ranks[q].node_id : 0;
            if (node_mem_limit > 0.0 && q_node != p_node &&
                q_node < static_cast<int>(s1_node_mem.size()) &&
                s1_node_mem[static_cast<std::size_t>(q_node)] + it.mem_bytes > node_mem_limit) {
              continue;
            }
            if (topo.gpu_active && q < static_cast<int>(topo.per_rank_vram_usable_bytes.size())) {
              const double vcap = topo.per_rank_vram_usable_bytes[static_cast<std::size_t>(q)];
              if (vcap > 0.0 && s1_mem[static_cast<std::size_t>(q)] + it.mem_bytes > 0.90 * vcap) {
                continue;
              }
            }
            // Apply tier comm cost, migration penalty, and ray-flux affinity bonus.
            const int tier = enzo::topo::RankPairTierDistance(topo, p_hi, q);
            const double t1_pen =
                comm_model.gamma(tier) * it.saved_old_bytes + 0.05 * comm_model.alpha(tier);
            const double aff_bonus = 0.25 * comm_model.gamma(std::max(1, tier)) *
                                     nbr_affinity[static_cast<std::size_t>(q)];
            const double score = new_q + t1_pen - aff_bonus;
            if (score < cand_score) {
              cand_score = score;
              cand_q = q;
            }
          }
          for (int tr : touched_ranks) {
            nbr_affinity[static_cast<std::size_t>(tr)] = 0.0;
          }
          if (cand_q < 0) {
            continue;
          }
          const double new_pair_max =
              std::max(max_l - wa, s1_load[static_cast<std::size_t>(cand_q)] + wa);
          const double gain = max_l - new_pair_max;
          if (gain > best_gain + 1.0e-12 ||
              (std::abs(gain - best_gain) <= 1.0e-12 && cand_score < best_tie_score)) {
            best_gain = gain;
            best_tie_score = cand_score;
            best_a = a;
            best_q = cand_q;
          }
        }
        // Commit best shedding move and update per-rank load, memory, and grid lists.
        if (best_a < 0 || best_q < 0 || !(best_gain > 1.0e-12)) {
          rank_exhausted[static_cast<std::size_t>(p_hi)] = 1;
          continue;
        }
        const auto &it = items[static_cast<std::size_t>(best_a)];
        const double wa_mv = s1_item_w[static_cast<std::size_t>(best_a)];
        moved_flag[static_cast<std::size_t>(best_a)] = 1;
        act_assigned[static_cast<std::size_t>(best_a)] = best_q;
        s1_load[static_cast<std::size_t>(p_hi)] -= wa_mv;
        s1_load[static_cast<std::size_t>(best_q)] += wa_mv;
        s1_mem[static_cast<std::size_t>(best_q)] += it.mem_bytes;
        const int best_q_node =
            (best_q < static_cast<int>(topo.ranks.size())) ? topo.ranks[best_q].node_id : 0;
        if (best_q_node < static_cast<int>(s1_node_mem.size())) {
          s1_node_mem[static_cast<std::size_t>(best_q_node)] += it.mem_bytes;
        }
        auto &src_vec = rank_grids[static_cast<std::size_t>(p_hi)];
        auto it_rm = std::find(src_vec.begin(), src_vec.end(), best_a);
        if (it_rm != src_vec.end()) {
          src_vec.erase(it_rm);
        }
        rank_grids[static_cast<std::size_t>(best_q)].push_back(best_a);
      }
    } else {
      enzo::lb::ComputeTopologyAwareAssignment(
          items.data(), n_act, flat_edges.empty() ? nullptr : flat_edges.data(),
          static_cast<int>(flat_edges.size()), /*sibling_exchange_phases_per_subcycle=*/1, topo,
          comm_model, base_rank_mem_bytes, base_node_mem_bytes,
          /*rank_straggler_debt_sec=*/nullptr, k_sub, lb_cfg, act_assigned.data(), nullptr);
    }

    for (int a = 0; a < n_act; ++a) {
      const int g = act_fids[static_cast<std::size_t>(a)];
      cand_primary[static_cast<std::size_t>(g)] =
          std::clamp(act_assigned[static_cast<std::size_t>(a)], 0, nranks - 1);
    }
  }

  // -------------------------------------------------------------------------
  // Step 3: Stage 2 — Tier-2 near-field super-grid replication and cone alignment.
  // -------------------------------------------------------------------------
  std::vector<int> super_grids;
  if (allow_tier2 && w_trans_cap > 0.0) {
    for (int a = 0; a < n_act; ++a) {
      const int g = act_fids[static_cast<std::size_t>(a)];
      if (grids[g].t_transport_sec > w_trans_cap * (1.0 + 1.0e-9)) {
        super_grids.push_back(g);
      }
    }
    std::sort(super_grids.begin(), super_grids.end(), [&](int ga, int gb) {
      if (grids[ga].t_transport_sec != grids[gb].t_transport_sec) {
        return grids[ga].t_transport_sec > grids[gb].t_transport_sec;
      }
      return ga < gb;
    });
  }

  // Track projected per-rank compute load (total and transport-only) and VRAM headroom.
  std::vector<double> rank_load(static_cast<std::size_t>(nranks), 0.0);
  std::vector<double> rank_trans(static_cast<std::size_t>(nranks), 0.0);
  std::vector<double> rank_mem(static_cast<std::size_t>(nranks), 0.0);
  if (base_rank_mem_bytes != nullptr) {
    for (int r = 0; r < nranks; ++r) {
      rank_mem[static_cast<std::size_t>(r)] = std::max(0.0, base_rank_mem_bytes[r]);
    }
  }

  std::vector<std::uint8_t> is_super(static_cast<std::size_t>(num_grids), 0);
  for (int g : super_grids) {
    is_super[static_cast<std::size_t>(g)] = 1;
  }

  // Accumulate non-super active grids onto `cand_primary[g]` first.
  for (int a = 0; a < n_act; ++a) {
    const int g = act_fids[static_cast<std::size_t>(a)];
    const int p = cand_primary[static_cast<std::size_t>(g)];
    if (p != grids[g].home_proc) {
      rank_mem[static_cast<std::size_t>(p)] += std::max(0.0, grids[g].tier1_mem_bytes);
    }
    if (is_super[static_cast<std::size_t>(g)] == 0) {
      rank_load[static_cast<std::size_t>(p)] +=
          std::max(0.0, grids[g].t_transport_sec) + std::max(0.0, grids[g].t_coupled_sec);
      rank_trans[static_cast<std::size_t>(p)] += std::max(0.0, grids[g].t_transport_sec);
    }
  }

  std::vector<RTReplicaGroupPlan> cand_groups;
  std::vector<int> cand_group_idx(static_cast<std::size_t>(num_grids), -1);
  std::vector<int> rank_sec_count(static_cast<std::size_t>(nranks), 0);

  if (!super_grids.empty() && r_max > 1) {
    // Pre-reserve every super-grid's expected primary load before selecting secondary
    // replicas so earlier super-grids do not stack secondaries onto primary owners.
    std::vector<double> pre_res_load(super_grids.size(), 0.0);
    std::vector<double> pre_res_trans(super_grids.size(), 0.0);
    for (std::size_t si = 0; si < super_grids.size(); ++si) {
      const int g = super_grids[si];
      const RTGridPlanInput &gi = grids[g];
      const int dr =
          std::clamp(static_cast<int>(std::ceil(gi.t_transport_sec / w_trans_cap)), 1, r_max);
      const double res_t = gi.t_transport_sec / static_cast<double>(dr);
      const double res = gi.t_coupled_sec + res_t;
      pre_res_load[si] = res;
      pre_res_trans[si] = res_t;
      const int pp = std::clamp(cand_primary[static_cast<std::size_t>(g)], 0, nranks - 1);
      rank_load[static_cast<std::size_t>(pp)] += res;
      rank_trans[static_cast<std::size_t>(pp)] += res_t;
    }

    cand_groups.reserve(super_grids.size());
    for (std::size_t si = 0; si < super_grids.size(); ++si) {
      const int g = super_grids[si];
      const RTGridPlanInput &gi = grids[g];
      const int desired_r =
          std::clamp(static_cast<int>(std::ceil(gi.t_transport_sec / w_trans_cap)), 1, r_max);
      const double per_rep_trans = gi.t_transport_sec / static_cast<double>(desired_r);

      // If keeping `primary_proc[g] = home_proc[g]` avoids Tier-1 data movement without making
      // `home_proc[g]` exceed target load after dividing transport by `desired_r`, keep it home!
      const int home_p = std::clamp(gi.home_proc, 0, nranks - 1);
      int prim_p = cand_primary[static_cast<std::size_t>(g)];
      rank_load[static_cast<std::size_t>(prim_p)] =
          std::max(0.0, rank_load[static_cast<std::size_t>(prim_p)] - pre_res_load[si]);
      rank_trans[static_cast<std::size_t>(prim_p)] =
          std::max(0.0, rank_trans[static_cast<std::size_t>(prim_p)] - pre_res_trans[si]);
      if (prim_p != home_p) {
        const double home_proj =
            rank_load[static_cast<std::size_t>(home_p)] + per_rep_trans + gi.t_coupled_sec;
        const double target_tot = total_rt_sec / static_cast<double>(nranks);
        if (home_proj <= std::max(target_tot * 1.10, rank_load[static_cast<std::size_t>(prim_p)] +
                                                         per_rep_trans + gi.t_coupled_sec)) {
          rank_mem[static_cast<std::size_t>(prim_p)] =
              std::max(0.0, rank_mem[static_cast<std::size_t>(prim_p)] - gi.tier1_mem_bytes);
          prim_p = home_p;
          cand_primary[static_cast<std::size_t>(g)] = home_p;
        }
      }

      if (desired_r <= 1) {
        rank_load[static_cast<std::size_t>(prim_p)] += gi.t_transport_sec + gi.t_coupled_sec;
        rank_trans[static_cast<std::size_t>(prim_p)] += gi.t_transport_sec;
        continue;
      }

      std::vector<int> chosen;
      chosen.reserve(static_cast<std::size_t>(desired_r));
      chosen.push_back(prim_p);
      std::vector<std::uint8_t> taken(static_cast<std::size_t>(nranks), 0);
      taken[static_cast<std::size_t>(prim_p)] = 1;
      // Never pick a parked `home_proc` as a secondary replica of a moved Tier-1 grid!
      if (prim_p != home_p) {
        taken[static_cast<std::size_t>(home_p)] = 1;
      }

      const double t2_bytes =
          std::max(0.0, gi.tier2_absorber_bytes) + std::max(0.0, gi.tier2_reduce_bytes);
      const int prim_node_id =
          (prim_p < static_cast<int>(topo.ranks.size())) ? topo.ranks[prim_p].node_id : 0;
      const bool same_node_only =
          (cpu_shm_node_avail && cfg.hysteresis > 0.0 && gi.t_transport_sec <= w_xnode_thresh);

      for (int slot = 1; slot < desired_r; ++slot) {
        int best_q = -1;
        double best_score = 1.0e300;
        for (int q = 0; q < nranks; ++q) {
          if (taken[static_cast<std::size_t>(q)] != 0) {
            continue;
          }
          const int q_node_id =
              (q < static_cast<int>(topo.ranks.size())) ? topo.ranks[q].node_id : 0;
          if (same_node_only && q_node_id != prim_node_id) {
            continue;
          }
          if (topo.gpu_active && q < static_cast<int>(topo.per_rank_vram_usable_bytes.size())) {
            const double vcap = topo.per_rank_vram_usable_bytes[static_cast<std::size_t>(q)];
            if (vcap > 0.0 &&
                rank_mem[static_cast<std::size_t>(q)] + gi.tier2_mem_bytes > 0.90 * vcap) {
              continue;
            }
          }
          const int tier = enzo::topo::RankPairTierDistance(topo, prim_p, q);
          // Apply intra-node shared-memory cost discount only when runtime SHM is verified.
          const double eff_pen_bytes = (cpu_shm_node_avail && q_node_id == prim_node_id)
                                           ? (0.05 * std::max(0.0, gi.tier2_reduce_bytes))
                                           : t2_bytes;
          // Anti-stacking penalty spreads secondary replicas across distinct ranks.
          const double stack_pen =
              0.40 * w_trans_cap * static_cast<double>(rank_sec_count[static_cast<std::size_t>(q)]);
          const double comm_pen =
              0.25 * (comm_model.alpha(tier) + comm_model.gamma(tier) * eff_pen_bytes) +
              1.0e-7 * enzo::topo::kCruxTierDistanceWeights[static_cast<std::size_t>(tier)];
          // Secondary replicas execute ray transport only (never coupled chemistry),
          // so score candidates by transport-phase load rank_trans[q].
          const double score =
              rank_trans[static_cast<std::size_t>(q)] + per_rep_trans + stack_pen + comm_pen;
          if (score < best_score) {
            best_score = score;
            best_q = q;
          }
        }
        if (best_q < 0) {
          break;
        }

        // Byte break-even check when hysteresis > 0: stop adding distant replicas if marginal
        // replica comm exceeds marginal compute reduction. Because node-leader hierarchical
        // broadcast/reduction transfers across inter-node fabric once per participating node,
        // opening a new node amortizes that 1 inter-node transfer across up to `node_batch`
        // available ranks on `q_node`.
        if (cfg.hysteresis > 0.0 && static_cast<int>(chosen.size()) >= 2) {
          const int cur_r = static_cast<int>(chosen.size());
          const int tier = enzo::topo::RankPairTierDistance(topo, prim_p, best_q);
          const int prim_node =
              (prim_p < static_cast<int>(topo.ranks.size())) ? topo.ranks[prim_p].node_id : 0;
          const int q_node =
              (best_q < static_cast<int>(topo.ranks.size())) ? topo.ranks[best_q].node_id : 0;
          bool node_already_present = (q_node == prim_node);
          for (int prev_q : chosen) {
            if (prev_q < static_cast<int>(topo.ranks.size()) &&
                topo.ranks[prev_q].node_id == q_node) {
              node_already_present = true;
              break;
            }
          }
          // Discount intra-node fan-out/reduction only when runtime SHM is verified.
          const double intra_fan_bytes =
              topo.gpu_active
                  ? t2_bytes
                  : ((cpu_shm_node_avail ? 0.05 : 1.0) * std::max(0.0, gi.tier2_reduce_bytes));
          // Same-node replicas incur only intra-node fan-out/reduction bytes.
          if (node_already_present) {
            const double comp_gain = 1.6 * (gi.t_transport_sec / static_cast<double>(cur_r) -
                                            gi.t_transport_sec / static_cast<double>(cur_r + 1));
            const double marginal_comm = comm_model.gamma(std::min(2, tier)) * intra_fan_bytes;
            if (marginal_comm >= comp_gain) {
              break;
            }
          } else {
            // Amortize one inter-node exchange across all available ranks on q_node.
            int avail_on_q_node = 0;
            for (int r = 0; r < nranks; ++r) {
              if (taken[static_cast<std::size_t>(r)] == 0 &&
                  r < static_cast<int>(topo.ranks.size()) && topo.ranks[r].node_id == q_node) {
                ++avail_on_q_node;
              }
            }
            const int node_batch = std::max(1, std::min(desired_r - cur_r, avail_on_q_node));
            const double comp_gain_node =
                1.6 * (gi.t_transport_sec / static_cast<double>(cur_r) -
                       gi.t_transport_sec / static_cast<double>(cur_r + node_batch));
            const double node_comm = 2.0 * comm_model.alpha(tier) +
                                     comm_model.gamma(tier) * t2_bytes +
                                     static_cast<double>(node_batch - 1) *
                                         comm_model.gamma(std::min(2, tier)) * intra_fan_bytes;
            if (node_comm >= comp_gain_node) {
              break;
            }
          }
        }

        taken[static_cast<std::size_t>(best_q)] = 1;
        chosen.push_back(best_q);
      }

      const int actual_r = static_cast<int>(chosen.size());
      if (actual_r <= 1) {
        rank_load[static_cast<std::size_t>(prim_p)] += gi.t_transport_sec + gi.t_coupled_sec;
        rank_trans[static_cast<std::size_t>(prim_p)] += gi.t_transport_sec;
      } else {
        // Step 4: Order secondary replicas by hardware topology distance from
        // `prim_p` so same-node replicas hold contiguous 48-cone sky wedges.
        std::sort(chosen.begin() + 1, chosen.end(), [&](int qa, int qb) {
          const int ta = enzo::topo::RankPairTierDistance(topo, prim_p, qa);
          const int tb = enzo::topo::RankPairTierDistance(topo, prim_p, qb);
          if (ta != tb) {
            return ta < tb;
          }
          const int ia = (qa < static_cast<int>(topo.mpi_to_topo_index.size()))
                             ? topo.mpi_to_topo_index[static_cast<std::size_t>(qa)]
                             : qa;
          const int ib = (qb < static_cast<int>(topo.mpi_to_topo_index.size()))
                             ? topo.mpi_to_topo_index[static_cast<std::size_t>(qb)]
                             : qb;
          return ia < ib;
        });

        rank_load[static_cast<std::size_t>(prim_p)] += gi.t_coupled_sec;

        // Distribute the 48 discrete base cones as contiguous sky wedges, giving any remainder
        // cones (`48 % actual_r`) to the replicas with the lowest pre-existing `rank_load`.
        const int base_cones = 48 / actual_r;
        const int rem_cones = 48 % actual_r;
        std::vector<int> cones_per_rep(static_cast<std::size_t>(actual_r), base_cones);
        if (rem_cones > 0) {
          std::vector<int> order(static_cast<std::size_t>(actual_r));
          std::iota(order.begin(), order.end(), 0);
          std::sort(order.begin(), order.end(), [&](int a, int b) {
            const double la = rank_trans[static_cast<std::size_t>(chosen[a])];
            const double lb = rank_trans[static_cast<std::size_t>(chosen[b])];
            if (la != lb) {
              return la < lb;
            }
            return a > b;  // Break ties away from `prim_p` (index 0) first.
          });
          for (int k = 0; k < rem_cones; ++k) {
            cones_per_rep[static_cast<std::size_t>(order[k])] += 1;
          }
        }

        RTReplicaGroupPlan grp{};
        grp.grid_flat_id = g;
        grp.num_replicas = actual_r;
        int cone_cursor = 0;
        for (int r = 0; r < actual_r; ++r) {
          const int q = chosen[static_cast<std::size_t>(r)];
          const int nc = cones_per_rep[static_cast<std::size_t>(r)];
          const double cone_t = gi.t_transport_sec * (static_cast<double>(nc) / 48.0);
          rank_load[static_cast<std::size_t>(q)] += cone_t;
          rank_trans[static_cast<std::size_t>(q)] += cone_t;
          if (r > 0) {
            rank_mem[static_cast<std::size_t>(q)] += std::max(0.0, gi.tier2_mem_bytes);
            rank_sec_count[static_cast<std::size_t>(q)] += 1;
          }
          for (int k = 0; k < nc && cone_cursor < 48; ++k) {
            grp.cone_to_replica[static_cast<std::size_t>(cone_cursor++)] =
                static_cast<std::uint8_t>(r);
          }
        }
        // Build an interleaved 48-entry table with identical per-replica counts so
        // split-ray sub-cone striping spreads narrow outer grids across replicas while
        // preserving the planner's load-weighted replica shares.
        std::vector<int> rem_counts = cones_per_rep;
        int sub_cursor = 0;
        while (sub_cursor < 48) {
          bool progressed = false;
          for (int r = actual_r - 1; r >= 0 && sub_cursor < 48; --r) {
            if (rem_counts[static_cast<std::size_t>(r)] > 0) {
              grp.subcone_to_replica[static_cast<std::size_t>(sub_cursor++)] =
                  static_cast<std::uint8_t>(r);
              --rem_counts[static_cast<std::size_t>(r)];
              progressed = true;
            }
          }
          if (!progressed) {
            break;
          }
        }
        grp.replica_ranks = std::move(chosen);
        cand_group_idx[static_cast<std::size_t>(g)] = static_cast<int>(cand_groups.size());
        cand_groups.push_back(std::move(grp));
      }
    }
  } else {
    for (int g : super_grids) {
      const int p = cand_primary[static_cast<std::size_t>(g)];
      rank_load[static_cast<std::size_t>(p)] +=
          std::max(0.0, grids[g].t_transport_sec) + std::max(0.0, grids[g].t_coupled_sec);
    }
  }

  // -------------------------------------------------------------------------
  // Step 5: Stage 0 — multi-substep critical-path hysteresis gate.
  // -------------------------------------------------------------------------
  int moved_t1 = 0;
  for (int g = 0; g < num_grids; ++g) {
    if (cand_primary[static_cast<std::size_t>(g)] != grids[g].home_proc) {
      ++moved_t1;
    }
  }
  int sec_replicas = 0;
  for (const RTReplicaGroupPlan &grp : cand_groups) {
    sec_replicas += std::max(0, grp.num_replicas - 1);
  }

  if (moved_t1 == 0 && sec_replicas == 0) {
    return;
  }

  double t_plan_comp = 0.0;
  double sum_plan_comp = 0.0;
  for (double l : rank_load) {
    t_plan_comp = std::max(t_plan_comp, l);
    sum_plan_comp += l;
  }
  const double mean_plan_comp = sum_plan_comp / static_cast<double>(nranks);

  // Price modeled Tier-1/Tier-2 comm and floor Tier-1 overhead at observed cost.
  const double tau_t1 = (moved_t1 > 0) ? estimate_tier1_comm_critical_path(
                                             grids, num_grids, cand_primary, topo, comm_model)
                                       : 0.0;
  const double tau_t2 =
      (sec_replicas > 0) ? estimate_tier2_comm_per_step(grids, cand_groups, topo, comm_model) : 0.0;

  const double eff_tau_t1 = (moved_t1 > 0 || sec_replicas > 0)
                                ? std::max(tau_t1, std::max(0.0, cfg.observed_overlay_overhead_sec))
                                : 0.0;
  const double total_home_sec = static_cast<double>(k_sub) * t_home;
  const double total_plan_sec = static_cast<double>(k_sub) * (t_plan_comp + tau_t2) + eff_tau_t1;
  const double savings_sec = total_home_sec - total_plan_sec;

  bool pass_gate = false;
  if (cfg.hysteresis <= 0.0) {
    pass_gate = (t_plan_comp < t_home * (1.0 - 1.0e-9));
  } else {
    const double req_savings =
        std::max(cfg.hysteresis * total_home_sec, std::max(0.0, cfg.min_benefit_sec));
    pass_gate = (savings_sec > req_savings);
  }

  if (!pass_gate) {
    out_plan.hysteresis_gated_off = true;
    return;
  }

  // Commit accepted ATPHR placement, replica cone maps, and timing telemetry.
  out_plan.active = true;
  out_plan.has_tier1_moves = (moved_t1 > 0);
  out_plan.has_tier2_replicas = (sec_replicas > 0);
  out_plan.primary_proc = std::move(cand_primary);
  out_plan.replica_group_index = std::move(cand_group_idx);
  out_plan.replica_groups = std::move(cand_groups);
  out_plan.tier1_moved_grids = moved_t1;
  out_plan.tier2_replicated_grids = static_cast<int>(out_plan.replica_groups.size());
  out_plan.total_secondary_replicas = sec_replicas;
  out_plan.t_plan_compute_per_step_sec = t_plan_comp;
  out_plan.t_tier1_comm_total_sec = tau_t1;
  out_plan.t_tier2_comm_per_step_sec = tau_t2;
  out_plan.critical_path_imbalance = (mean_plan_comp > 0.0) ? (t_plan_comp / mean_plan_comp) : 1.0;
}

// Returns true to request mid-window breakout re-tiering when at least 3
// substeps remain, mean per-rank RT step time exceeds 1e-5 s, and peak-to-mean
// imbalance exceeds `1 + 2 * max(0.05, hysteresis)`.
bool ShouldTriggerBreakoutRetier(const double *rank_rt_step_sec, int num_ranks,
                                 int remaining_substeps, double hysteresis) noexcept {
  if (rank_rt_step_sec == nullptr || num_ranks <= 1 || remaining_substeps < 3) {
    return false;
  }
  double max_t = 0.0;
  double sum_t = 0.0;
  for (int r = 0; r < num_ranks; ++r) {
    const double v = std::max(0.0, rank_rt_step_sec[r]);
    max_t = std::max(max_t, v);
    sum_t += v;
  }
  const double mean_t = sum_t / static_cast<double>(num_ranks);
  if (!(mean_t > 1.0e-5)) {
    return false;
  }
  const double eff_h = std::max(0.05, hysteresis);
  return (max_t / mean_t) > (1.0 + 2.0 * eff_h);
}

}  // namespace enzo::rt
