/***********************************************************************
/
/  LEVEL-WIDE POTENTIAL HALO EXCHANGE PLANNER & MPI DRIVERS
/
/  PURPOSE:
/    Extracted from Grid_CopyPotentialField.C. Builds cross-rank and
/    rank-local potential boundary shell plans and executes overlapped
/    GPU (collective neighborhood) or CPU (chunked direct P2P) exchanges.
/
************************************************************************/

#ifdef USE_MPI
#include "mpi.h"
#endif /* USE_MPI */

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <map>
#include <unordered_map>
#include <vector>

#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "EnzoBatchExec.h"
#include "EnzoBoxGeometry.h"
#include "EnzoDevicePool.h"
#include "EnzoDeviceStaging.h"
#include "EnzoExec.h"
#include "EnzoOpenMP.h"
#include "EnzoTarget.h"
#include "PotentialBatchTypes.h"
#if defined(ENZO_GPU_GRAPHS)
#include "graph/GravityLevelGraphCache.h"
#include "graph/MgDeviceKernels.h"
#include "graph/SbcGraphRuntime.h"
#endif
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "FastSiblingLocator.h"
#include "Grid.h"
#include "Hierarchy.h"
#include "LevelAdjacencyCache.h"
#include "TopGridData.h"
#include "communication.h"
#include "mpi/EnzoMpi.h"
#include "mpi/EnzoMpiGpuIpcP2P.h"
#include "mpi/EnzoMpiNeighborhood.h"
#include "mpi/EnzoMpiNodeShmP2P.h"

namespace enzo::grav {

struct LevelPotentialExchangePlan::DeviceCache {
  enzo::staging::StagingPack pack;
  const Real *bound_d_recv = nullptr;
  const PotFacePackDesc *d_send_faces = nullptr;
  const std::int32_t *d_send_toffs = nullptr;
  std::size_t n_send_faces = 0;
  std::int64_t send_tiles = 0;
  const PotDestDesc *d_local_dests = nullptr;
  const PotOverlapDesc *d_local_ovs = nullptr;
  const std::int32_t *d_local_toffs = nullptr;
  std::size_t n_local_dests = 0;
  std::int64_t local_tiles = 0;
  const PotDestDesc *d_recv_dests = nullptr;
  const PotOverlapDesc *d_recv_ovs = nullptr;
  const std::int32_t *d_recv_toffs = nullptr;
  std::size_t n_recv_dests = 0;
  std::int64_t recv_tiles = 0;
  std::uint64_t bound_d2p_gen = 0u;
#if defined(ENZO_GPU_GRAPHS)
  const PotShellTile *d_local_shell_tiles = nullptr;
  const int *d_local_d2p = nullptr;
  int n_local_shell_tiles = 0;
  const PotShellTile *d_recv_shell_tiles = nullptr;
  const int *d_recv_d2p = nullptr;
  int n_recv_shell_tiles = 0;
#endif
};

void LevelPotentialExchangePlan::ensure_transfer_slabs(bool need_host_send, bool need_host_recv,
                                                       bool unified_mem) {
  const std::size_t send_bytes = total_send_elems * sizeof(Real);
  const std::size_t recv_bytes = total_recv_elems * sizeof(Real);
  const std::size_t want_h_send = need_host_send ? send_bytes : 0u;
  const std::size_t want_h_recv = need_host_recv ? recv_bytes : 0u;
  const std::size_t want_d_send = unified_mem ? 0u : send_bytes;
  const std::size_t want_d_recv = unified_mem ? 0u : recv_bytes;

  if (cached_h_send_bytes < want_h_send || cached_h_recv_bytes < want_h_recv ||
      cached_d_send_bytes < want_d_send || cached_d_recv_bytes < want_d_recv) {
    release_transfer_slabs();
  }
  if (want_h_send > 0u && cached_h_send == nullptr) {
    cached_h_send = static_cast<Real *>(enzo::device_pool::alloc_host_slab(want_h_send));
    cached_h_send_bytes = want_h_send;
  }
  if (want_h_recv > 0u && cached_h_recv == nullptr) {
    cached_h_recv = static_cast<Real *>(enzo::device_pool::alloc_host_slab(want_h_recv));
    cached_h_recv_bytes = want_h_recv;
  }
  if (unified_mem) {
    cached_d_send = cached_h_send;
    cached_d_recv = cached_h_recv;
    cached_d_send_bytes = 0u;
    cached_d_recv_bytes = 0u;
  } else {
    if (want_d_send > 0u && cached_d_send == nullptr) {
      cached_d_send = static_cast<Real *>(enzo::device_pool::alloc_device_slab(want_d_send));
      cached_d_send_bytes = want_d_send;
    }
    if (want_d_recv > 0u && cached_d_recv == nullptr) {
      cached_d_recv = static_cast<Real *>(enzo::device_pool::alloc_device_slab(want_d_recv));
      cached_d_recv_bytes = want_d_recv;
    }
  }
}

void LevelPotentialExchangePlan::release_transfer_slabs() {
  if (cached_d_send_bytes > 0u || cached_d_recv_bytes > 0u || cached_h_send_bytes > 0u ||
      cached_h_recv_bytes > 0u) {
    enzo::device_pool::sync_async_stream_if_dirty();
  }
  if (cached_d_send != nullptr && cached_d_send_bytes > 0u) {
    enzo::device_pool::free_device_slab(cached_d_send, cached_d_send_bytes);
  }
  if (cached_d_recv != nullptr && cached_d_recv_bytes > 0u) {
    enzo::device_pool::free_device_slab(cached_d_recv, cached_d_recv_bytes);
  }
  if (cached_h_send != nullptr && cached_h_send_bytes > 0u) {
    enzo::device_pool::free_host_slab(cached_h_send, cached_h_send_bytes);
  }
  if (cached_h_recv != nullptr && cached_h_recv_bytes > 0u) {
    enzo::device_pool::free_host_slab(cached_h_recv, cached_h_recv_bytes);
  }
  cached_d_send = nullptr;
  cached_d_recv = nullptr;
  cached_h_send = nullptr;
  cached_h_recv = nullptr;
  cached_d_send_bytes = 0u;
  cached_d_recv_bytes = 0u;
  cached_h_send_bytes = 0u;
  cached_h_recv_bytes = 0u;
}

LevelPotentialExchangePlan::~LevelPotentialExchangePlan() {
  release_transfer_slabs();
  delete dev_cache;
  dev_cache = nullptr;
}

// Releases any cached GPU staging pack and resets all host/device overlap descriptors,
// peer spans, and element counts so the plan can be rebuilt cleanly for a new hierarchy.
void LevelPotentialExchangePlan::clear() {
  release_transfer_slabs();
  delete dev_cache;
  dev_cache = nullptr;
  global_xrank_overlaps = 0;
  local_dests.clear();
  local_dest_grids.clear();
  local_overlaps.clear();
  local_overlap_src_grids.clear();
  max_local_shell = 0;
  send_spans.clear();
  send_faces.clear();
  send_face_src_grids.clear();
  total_send_elems = 0;
  recv_spans.clear();
  recv_dests.clear();
  recv_dest_grids.clear();
  recv_overlaps.clear();
  recv_ov_buf_off.clear();
  max_recv_shell = 0;
  total_recv_elems = 0;
  cached_patch_ov.clear();
  local_dest_to_patch.clear();
  recv_dest_to_patch.clear();
  cached_patch_ov_gen = 0u;
  cached_patch_ov_nloc = -1;
  cached_patch_ov_first = nullptr;
  cached_patch_ov_last = nullptr;
}

/*
 * BuildLevelPotentialExchangePlan
 *
 * Purpose:
 *   Constructs a reusable per-level communication and shell-copy plan for
 *   exchanging overlapping gravitational potential boundary zones across
 *   periodic domain images, rank-local siblings, and remote MPI peers.
 *
 * Geometry & Plan Layout:
 *   Enumerates 3D periodic image shifts (enumerate_periodic_images_3d) for each
 *   destination grid and its FastSiblingLocator siblings (plus self), extracting
 *   boundary-shell intersections (only_boundary = true). Cross-rank overlaps are
 *   split into up to six strictly disjoint 1-cell-thick face slices (Z faces,
 *   trimmed Y strips, trimmed X strips) to eliminate edge double-averaging and
 *   minimize PCIe/MPI traffic. Encodes a 6-bit face-touch mask in
 *   PotOverlapDesc::do_avg (bits 1..6) for fast per-shell-cell filtering.
 *
 * Algorithm Steps:
 *   Step 1: Enumerate periodic sibling/self boundary overlaps in parallel into
 *           thread-local peer bins (for nranks <= 64) or peer maps, classifying
 *           local vs. outbound/inbound cross-rank face slices.
 *   Step 2: Reduce global cross-rank overlap count (GPU MPI) and finalize local
 *           destination descriptors via finalize_pot_dests.
 *   Step 3: Pack outbound remote faces into deterministic peer-ordered spans.
 *   Step 4: Group inbound remote faces per destination grid via flat g1 slot
 *           indexing and finalize inbound descriptors and buffer offsets.
 *
 * MPI / OpenMP / GPU Preconditions:
 *   `use_gpu` selects device vs. host potential pointers. When `use_gpu &&
 *   NumberOfProcessors > 1`, MPI_Allreduce on `global_xrank_overlaps` is
 *   collective across MPI_COMM_WORLD. Operates on 3D runs only.
 */
static void BuildLevelPotentialExchangePlanImpl(HierarchyEntry *Grids[], int NumberOfGrids,
                                                SiblingGridList *SiblingList, TopGridData *MetaData,
                                                LevelPotentialExchangePlan &plan, bool use_gpu,
                                                bool known_zero_xrank) {
  plan.clear();
  if (Grids == nullptr || MetaData == nullptr || NumberOfGrids <= 0 || MetaData->TopGridRank != 3) {
    return;
  }

  auto get_pot_ptr = [use_gpu](grid *g) noexcept -> Real * {
    return use_gpu ? g->GetDevicePotentialField() : g->GetPotentialFieldHost();
  };

  struct RawRemoteFace {
    int peer = 0;
    int g1 = 0;
    grid *dst = nullptr;
    grid *src = nullptr;
    int s0 = 0, s1 = 0, s2 = 0;
    int d0 = 0, d1 = 0, d2 = 0;
    int so0 = 0, so1 = 0, so2 = 0;
    int odim0 = 1, odim1 = 1;
    std::size_t elems = 0;
  };

  const int nranks = std::max(1, NumberOfProcessors);
  const int nthr = (NumberOfGrids >= 32) ? std::max(1, enzo_omp::max_threads()) : 1;
  std::vector<std::vector<PotOverlapDesc>> loc_ovs_by_g1(static_cast<std::size_t>(NumberOfGrids));
  std::vector<std::vector<grid *>> loc_ov_src_by_g1(static_cast<std::size_t>(NumberOfGrids));

  const bool fast_peer_bins = (nranks <= 64);
  std::vector<std::vector<std::vector<RawRemoteFace>>> thr_send_bins;
  std::vector<std::vector<std::vector<RawRemoteFace>>> thr_recv_bins;
  std::map<int, std::vector<RawRemoteFace>> send_by_peer_map;
  std::map<int, std::vector<RawRemoteFace>> recv_by_peer_map;

  if (fast_peer_bins) {
    thr_send_bins.resize(static_cast<std::size_t>(nthr),
                         std::vector<std::vector<RawRemoteFace>>(static_cast<std::size_t>(nranks)));
    thr_recv_bins.resize(static_cast<std::size_t>(nthr),
                         std::vector<std::vector<RawRemoteFace>>(static_cast<std::size_t>(nranks)));
  }

  // Step 1: Enumerate periodic sibling/self boundary overlaps into thread-local peer bins.
  int local_recv_xrank_overlaps = 0;
#ifdef _OPENMP
  const bool run_par = (fast_peer_bins && nthr > 1);
#pragma omp parallel for if (run_par) schedule(static) num_threads(nthr) \
    reduction(+ : local_recv_xrank_overlaps)
#endif
  for (int g1 = 0; g1 < NumberOfGrids; ++g1) {
#ifdef _OPENMP
    const int tid = run_par ? omp_get_thread_num() : 0;
#else
    const int tid = 0;
#endif
    grid *dst = Grids[g1]->GridData;
    const int dst_proc = dst->ReturnProcessorNumber();
    const bool dst_local = (dst_proc == MyProcessorNumber);
    Real *d_dst = dst_local ? get_pot_ptr(dst) : nullptr;
    const int gd0 = dst->ReturnGravitatingMassFieldDimension(0);
    const int gd1 = dst->ReturnGravitatingMassFieldDimension(1);
    const int gd2 = dst->ReturnGravitatingMassFieldDimension(2);
    const FLOAT cle_lo[3] = {dst->GetCellLeftEdge(0, 0), dst->GetCellLeftEdge(1, 0),
                             dst->GetCellLeftEdge(2, 0)};
    const FLOAT cle_hi[3] = {dst->GetCellLeftEdge(0, dst->GetGridDimension(0) - 1),
                             dst->GetCellLeftEdge(1, dst->GetGridDimension(1) - 1),
                             dst->GetCellLeftEdge(2, dst->GetGridDimension(2) - 1)};
    auto &my_loc_ovs = loc_ovs_by_g1[static_cast<std::size_t>(g1)];
    auto &my_loc_srcs = loc_ov_src_by_g1[static_cast<std::size_t>(g1)];
    const int nsib = SiblingList[g1].NumberOfSiblings;

    auto process_src = [&](grid *src) {
      const int src_proc = src->ReturnProcessorNumber();
      if (!dst_local && src_proc != MyProcessorNumber) {
        return;
      }
      enzo::geo::enumerate_periodic_images_3d(
          3, cle_lo, cle_hi, MetaData->LeftFaceBoundaryCondition,
          MetaData->RightFaceBoundaryCondition, DomainLeftEdge, DomainRightEdge,
          /*include_zero_shift=*/(dst != src), [&](const FLOAT EdgeOffset[MAX_DIMENSION]) {
            int Start[MAX_DIMENSION], Dim[MAX_DIMENSION], StartOther[MAX_DIMENSION],
                OtherDim[MAX_DIMENSION];
            if (!compute_potential_overlap_box(dst, src, EdgeOffset, /*only_boundary=*/true, Start,
                                               Dim, StartOther, OtherDim)) {
              return;
            }
            if (dst_proc != src_proc) {
              // Emit up to 6 strictly disjoint 1-cell-thick outer boundary slices.
              auto emit_face_slice = [&](int fs0, int fs1, int fs2, int fd0, int fd1, int fd2) {
                if (fd0 <= 0 || fd1 <= 0 || fd2 <= 0) {
                  return;
                }
                const int fso0 = StartOther[0] + (fs0 - Start[0]);
                const int fso1 = StartOther[1] + (fs1 - Start[1]);
                const int fso2 = StartOther[2] + (fs2 - Start[2]);
                const std::size_t felems = static_cast<std::size_t>(fd0) *
                                           static_cast<std::size_t>(fd1) *
                                           static_cast<std::size_t>(fd2);
                if (src_proc == MyProcessorNumber) {
                  const RawRemoteFace rf{dst_proc, g1,          dst,         src,   fs0,  fs1,
                                         fs2,      fd0,         fd1,         fd2,   fso0, fso1,
                                         fso2,     OtherDim[0], OtherDim[1], felems};
                  if (fast_peer_bins) {
                    thr_send_bins[static_cast<std::size_t>(tid)][static_cast<std::size_t>(dst_proc)]
                        .push_back(rf);
                  } else {
                    send_by_peer_map[dst_proc].push_back(rf);
                  }
                } else if (dst_local) {
                  ++local_recv_xrank_overlaps;
                  const RawRemoteFace rf{src_proc, g1,          dst,         src,   fs0,  fs1,
                                         fs2,      fd0,         fd1,         fd2,   fso0, fso1,
                                         fso2,     OtherDim[0], OtherDim[1], felems};
                  if (fast_peer_bins) {
                    thr_recv_bins[static_cast<std::size_t>(tid)][static_cast<std::size_t>(src_proc)]
                        .push_back(rf);
                  } else {
                    recv_by_peer_map[src_proc].push_back(rf);
                  }
                }
              };
              // Slice Z faces first, then Y/X strips trimmed to interior k/j to prevent overlap.
              if (Start[2] == 0) {
                emit_face_slice(Start[0], Start[1], 0, Dim[0], Dim[1], 1);
              }
              if (Start[2] + Dim[2] == gd2 && !(Start[2] == 0 && Dim[2] == 1)) {
                emit_face_slice(Start[0], Start[1], gd2 - 1, Dim[0], Dim[1], 1);
              }
              const int k_lo = std::max(Start[2], 1);
              const int k_hi = std::min(Start[2] + Dim[2], gd2 - 1);
              if (k_lo < k_hi) {
                const int dk = k_hi - k_lo;
                if (Start[1] == 0) {
                  emit_face_slice(Start[0], 0, k_lo, Dim[0], 1, dk);
                }
                if (Start[1] + Dim[1] == gd1 && !(Start[1] == 0 && Dim[1] == 1)) {
                  emit_face_slice(Start[0], gd1 - 1, k_lo, Dim[0], 1, dk);
                }
                const int j_lo = std::max(Start[1], 1);
                const int j_hi = std::min(Start[1] + Dim[1], gd1 - 1);
                if (j_lo < j_hi) {
                  const int dj = j_hi - j_lo;
                  if (Start[0] == 0) {
                    emit_face_slice(0, j_lo, k_lo, 1, dj, dk);
                  }
                  if (Start[0] + Dim[0] == gd0 && !(Start[0] == 0 && Dim[0] == 1)) {
                    emit_face_slice(gd0 - 1, j_lo, k_lo, 1, dj, dk);
                  }
                }
              }
            } else if (dst_local) {
              // Rank-local overlap: record 6-bit face-touch mask in bits 1..6 of do_avg.
              Real *d_src = get_pot_ptr(src);
              if (d_src == nullptr || d_dst == nullptr) {
                return;
              }
              int fmask = 0;
              // Slice Z faces first, then Y/X strips trimmed to interior k/j to prevent overlap.
              if (Start[2] == 0) {
                fmask |= 1;
              }
              if (Start[2] + Dim[2] == gd2) {
                fmask |= 2;
              }
              if (Start[1] == 0) {
                fmask |= 4;
              }
              if (Start[1] + Dim[1] == gd1) {
                fmask |= 8;
              }
              if (Start[0] == 0) {
                fmask |= 16;
              }
              if (Start[0] + Dim[0] == gd0) {
                fmask |= 32;
              }
              if (fmask == 0) {
                return;
              }
              // Pack overlap box and face mask for batched local boundary-shell application.
              PotOverlapDesc ov{};
              ov.d_src = d_src;
              ov.s0 = Start[0];
              ov.s1 = Start[1];
              ov.s2 = Start[2];
              ov.d0 = Dim[0];
              ov.d1 = Dim[1];
              ov.d2 = Dim[2];
              ov.so0 = StartOther[0];
              ov.so1 = StartOther[1];
              ov.so2 = StartOther[2];
              ov.odim0 = OtherDim[0];
              ov.odim1 = OtherDim[1];
              ov.do_avg = (fmask << 1);
              my_loc_ovs.push_back(ov);
              my_loc_srcs.push_back(src);
            }
          });
    };

    for (int s2 = 0; s2 < nsib; ++s2) {
      process_src(SiblingList[g1].GridList[s2]);
    }
    process_src(dst);
  }

  // Step 2: Reduce global cross-rank overlap count and finalize local shell batch.
#ifdef USE_MPI
  if (use_gpu && NumberOfProcessors > 1 && !known_zero_xrank) {
    MPI_Allreduce(&local_recv_xrank_overlaps, &plan.global_xrank_overlaps, 1, enzo::mpi_type<int>(),
                  MPI_SUM, MPI_COMM_WORLD);
  } else {
    plan.global_xrank_overlaps = known_zero_xrank ? 0 : local_recv_xrank_overlaps;
  }
#else
  plan.global_xrank_overlaps = local_recv_xrank_overlaps;
#endif

  // Finalize local_dests & local_overlaps via shared finalize_pot_dests (zero hashing).
  std::vector<PotDestDesc> loc_dests_raw;
  std::vector<std::vector<PotOverlapDesc>> loc_ovs_raw;
  for (int g1 = 0; g1 < NumberOfGrids; ++g1) {
    auto &ovs = loc_ovs_by_g1[static_cast<std::size_t>(g1)];
    if (ovs.empty()) {
      continue;
    }
    grid *dst = Grids[g1]->GridData;
    Real *d_dst = get_pot_ptr(dst);
    const int gd0 = dst->ReturnGravitatingMassFieldDimension(0);
    const int gd1 = dst->ReturnGravitatingMassFieldDimension(1);
    const int gd2 = dst->ReturnGravitatingMassFieldDimension(2);
    if (d_dst == nullptr || gd0 < 2 || gd1 < 2 || gd2 < 2) {
      continue;
    }
    PotDestDesc dd{};
    dd.d_dst = d_dst;
    dd.gdim0 = gd0;
    dd.gdim1 = gd1;
    dd.gdim2 = gd2;
    loc_dests_raw.push_back(dd);
    loc_ovs_raw.push_back(std::move(ovs));
    plan.local_dest_grids.push_back(dst);
    const auto &srcs_g1 = loc_ov_src_by_g1[static_cast<std::size_t>(g1)];
    plan.local_overlap_src_grids.insert(plan.local_overlap_src_grids.end(), srcs_g1.begin(),
                                        srcs_g1.end());
  }
  finalize_pot_dests(loc_dests_raw, loc_ovs_raw, plan.local_dests, plan.local_overlaps,
                     plan.max_local_shell);

  // Step 3: Build peer-ordered outbound face descriptors and contiguous send spans.
  auto append_send_face = [&](const RawRemoteFace &rf) {
    PotFacePackDesc fd{};
    fd.d_src = get_pot_ptr(rf.src);
    fd.odim0 = rf.odim0;
    fd.odim1 = rf.odim1;
    fd.so0 = rf.so0;
    fd.so1 = rf.so1;
    fd.so2 = rf.so2;
    fd.d0 = rf.d0;
    fd.d1 = rf.d1;
    fd.d2 = rf.d2;
    fd.buf_off = plan.total_send_elems;
    plan.send_faces.push_back(fd);
    plan.send_face_src_grids.push_back(rf.src);
    plan.total_send_elems += rf.elems;
  };

  if (fast_peer_bins) {
    for (int p = 0; p < nranks; ++p) {
      const std::size_t peer_off = plan.total_send_elems;
      for (int t = 0; t < nthr; ++t) {
        for (const RawRemoteFace &rf :
             thr_send_bins[static_cast<std::size_t>(t)][static_cast<std::size_t>(p)]) {
          append_send_face(rf);
        }
      }
      if (plan.total_send_elems > peer_off) {
        plan.send_spans.push_back({p, peer_off, plan.total_send_elems - peer_off});
      }
    }
  } else {
    for (const auto &kv : send_by_peer_map) {
      const std::size_t peer_off = plan.total_send_elems;
      for (const RawRemoteFace &rf : kv.second) {
        append_send_face(rf);
      }
      plan.send_spans.push_back({kv.first, peer_off, plan.total_send_elems - peer_off});
    }
  }

  // Step 4: Group inbound overlaps per local destination grid via flat g1 slot table.
  std::vector<int> recv_slot_by_g1(static_cast<std::size_t>(NumberOfGrids), -1);
  std::vector<PotDestDesc> recv_dests_raw;
  std::vector<std::vector<PotOverlapDesc>> recv_ovs_raw;
  std::vector<std::vector<std::size_t>> recv_offs_by_dest;

  auto append_recv_face = [&](const RawRemoteFace &rf) {
    int slot = recv_slot_by_g1[static_cast<std::size_t>(rf.g1)];
    if (slot < 0) {
      slot = static_cast<int>(recv_dests_raw.size());
      recv_slot_by_g1[static_cast<std::size_t>(rf.g1)] = slot;
      PotDestDesc dd{};
      dd.d_dst = get_pot_ptr(rf.dst);
      dd.gdim0 = rf.dst->ReturnGravitatingMassFieldDimension(0);
      dd.gdim1 = rf.dst->ReturnGravitatingMassFieldDimension(1);
      dd.gdim2 = rf.dst->ReturnGravitatingMassFieldDimension(2);
      plan.recv_dest_grids.push_back(rf.dst);
      recv_dests_raw.push_back(dd);
      recv_ovs_raw.emplace_back();
      recv_offs_by_dest.emplace_back();
    }
    const PotDestDesc &rdd = recv_dests_raw[static_cast<std::size_t>(slot)];
    int fmask = 0;
    if (rf.s2 == 0) {
      fmask |= 1;
    }
    if (rf.s2 + rf.d2 == rdd.gdim2) {
      fmask |= 2;
    }
    if (rf.s1 == 0) {
      fmask |= 4;
    }
    if (rf.s1 + rf.d1 == rdd.gdim1) {
      fmask |= 8;
    }
    if (rf.s0 == 0) {
      fmask |= 16;
    }
    if (rf.s0 + rf.d0 == rdd.gdim0) {
      fmask |= 32;
    }
    // Encode face-touch mask (bits 1..6) and map inbound face slice to flat recv offset.
    PotOverlapDesc ov{};
    ov.d_src = nullptr;
    ov.s0 = rf.s0;
    ov.s1 = rf.s1;
    ov.s2 = rf.s2;
    ov.d0 = rf.d0;
    ov.d1 = rf.d1;
    ov.d2 = rf.d2;
    ov.so0 = 0;
    ov.so1 = 0;
    ov.so2 = 0;
    ov.odim0 = rf.d0;
    ov.odim1 = rf.d1;
    ov.do_avg = (fmask << 1);
    recv_ovs_raw[static_cast<std::size_t>(slot)].push_back(ov);
    recv_offs_by_dest[static_cast<std::size_t>(slot)].push_back(plan.total_recv_elems);
    plan.total_recv_elems += rf.elems;
  };

  // Concatenate per-peer receive bins in deterministic (peer, thread) order.
  if (fast_peer_bins) {
    for (int p = 0; p < nranks; ++p) {
      const std::size_t peer_off = plan.total_recv_elems;
      for (int t = 0; t < nthr; ++t) {
        for (const RawRemoteFace &rf :
             thr_recv_bins[static_cast<std::size_t>(t)][static_cast<std::size_t>(p)]) {
          append_recv_face(rf);
        }
      }
      if (plan.total_recv_elems > peer_off) {
        plan.recv_spans.push_back({p, peer_off, plan.total_recv_elems - peer_off});
      }
    }
  } else {
    for (const auto &kv : recv_by_peer_map) {
      const std::size_t peer_off = plan.total_recv_elems;
      for (const RawRemoteFace &rf : kv.second) {
        append_recv_face(rf);
      }
      plan.recv_spans.push_back({kv.first, peer_off, plan.total_recv_elems - peer_off});
    }
  }

  // Flatten per-destination recv buffer offsets and compact final inbound descriptors.
  std::vector<std::size_t> flat_recv_offs;
  for (const auto &v : recv_offs_by_dest) {
    flat_recv_offs.insert(flat_recv_offs.end(), v.begin(), v.end());
  }
  finalize_pot_dests(recv_dests_raw, recv_ovs_raw, plan.recv_dests, plan.recv_overlaps,
                     plan.max_recv_shell, &flat_recv_offs, &plan.recv_ov_buf_off);
}

void BuildLevelPotentialExchangePlan(HierarchyEntry *Grids[], int NumberOfGrids,
                                     SiblingGridList *SiblingList, TopGridData *MetaData,
                                     LevelPotentialExchangePlan &plan, bool use_gpu) {
  BuildLevelPotentialExchangePlanImpl(Grids, NumberOfGrids, SiblingList, MetaData, plan, use_gpu,
                                      /*known_zero_xrank=*/false);
}

namespace {

// Strictly collective, geometry-hashed record of whether a level has zero cross-rank
// potential overlaps. Never mutated by rank-local invalidations (`grid::~grid()`), so
// every MPI rank makes the exact same collective vs. zero-MPI branching decision.
struct SymZeroXrankRecord {
  bool valid = false;
  bool zero_xrank = false;
  int num_grids = 0;
  int bc[6] = {};
  std::uint64_t geom_hash = 0u;
};

SymZeroXrankRecord g_sym_zero_xrank[2][MAX_DEPTH_OF_HIERARCHY];

inline std::uint64_t fnv1a_mix_u64(std::uint64_t h, std::uint64_t v) noexcept {
  h ^= v;
  return h * 1099511628211ull;
}

std::uint64_t compute_rank_sym_pot_geom_hash(HierarchyEntry *Grids[], int NumberOfGrids) noexcept {
  std::uint64_t h = 14695981039346656037ull;
  h = fnv1a_mix_u64(h, static_cast<std::uint64_t>(NumberOfGrids));
  for (int g = 0; g < NumberOfGrids; ++g) {
    grid *gd = Grids[g]->GridData;
    h = fnv1a_mix_u64(
        h, static_cast<std::uint64_t>(static_cast<std::uint32_t>(gd->ReturnProcessorNumber())));
    for (int d = 0; d < 3; ++d) {
      h = fnv1a_mix_u64(
          h, static_cast<std::uint64_t>(static_cast<std::uint32_t>(gd->GetGridDimension(d))));
      const double le = static_cast<double>(gd->GetGridLeftEdge(d));
      const double re = static_cast<double>(gd->GetGridRightEdge(d));
      std::uint64_t le_bits = 0u;
      std::uint64_t re_bits = 0u;
      std::memcpy(&le_bits, &le, sizeof(le_bits));
      std::memcpy(&re_bits, &re, sizeof(re_bits));
      h = fnv1a_mix_u64(h, le_bits);
      h = fnv1a_mix_u64(h, re_bits);
    }
  }
  return h;
}

struct CachedPotPlan {
  bool valid = false;
  int num_grids = 0;
  std::uint64_t topo_epoch = 0;
  int bc[6] = {};
  std::vector<HierarchyEntry *> entries;
  std::vector<grid *> grids;
  std::vector<std::uint64_t> instance_ids;
  std::vector<int> procs;
  std::vector<grid **> sib_ptrs;
  std::vector<int> sib_counts;
  std::vector<int> gdims;
  LevelPotentialExchangePlan plan;
};

CachedPotPlan g_cached_pot_plans[2][MAX_DEPTH_OF_HIERARCHY];

}  // namespace

// Purpose:
//   Returns a per-level cached host or GPU `LevelPotentialExchangePlan` for `level`, rebuilding
//   it only when hierarchy topology, grid identities, sibling lists, or GMF dimensions change.
//
// Algorithm Steps:
//   Step 1: Fingerprint-check cached entry against `level_topology_epoch(level)`, boundary
//           conditions, `HierarchyEntry*`, `grid*`, monotonic `GridInstanceID`, processor
//           numbers, sibling list pointers/counts, and GMF dimensions (ABA-safe).
//   Step 2: On cache hit, refresh live host or device `PotentialField` pointers on every cached
//           destination/overlap/send descriptor (with collective sync for multi-rank GPU rebuilds)
//           and drop stale `dev_cache` if any device pointer moved.
//   Step 3: On miss, invoke `BuildLevelPotentialExchangePlan(..., use_gpu)` and record the new
//           ABA-safe fingerprint.
//
// Invariants:
//   Invalidated on `grid::~grid()` via `InvalidateCachedHostPotentialPlan(s)` in addition
//   to monotonic `GridInstanceID` and `level_topology_epoch` checks.
LevelPotentialExchangePlan &GetCachedLevelPotentialExchangePlan(int level, HierarchyEntry *Grids[],
                                                                int NumberOfGrids,
                                                                SiblingGridList *SiblingList,
                                                                TopGridData *MetaData,
                                                                bool use_gpu) {
  const int mode_slot = use_gpu ? 1 : 0;
  const int slot = (level >= 0 && level < MAX_DEPTH_OF_HIERARCHY) ? level : 0;
  CachedPotPlan &entry = g_cached_pot_plans[mode_slot][slot];
  const std::uint64_t cur_topo_epoch = enzo::mpi::level_topology_epoch(slot);
  auto get_pot_ptr = [use_gpu](grid *g) noexcept -> Real * {
    return use_gpu ? g->GetDevicePotentialField() : g->GetPotentialFieldHost();
  };

  // Step 1: Validate ABA-safe topology, boundary-condition, and per-grid identity fingerprint.
  bool hit = (entry.valid && entry.num_grids == NumberOfGrids &&
              entry.topo_epoch == cur_topo_epoch && MetaData != nullptr && Grids != nullptr &&
              SiblingList != nullptr && MetaData->TopGridRank == 3);
  if (hit) {
    for (int d = 0; d < 3; ++d) {
      if (entry.bc[d] != static_cast<int>(MetaData->LeftFaceBoundaryCondition[d]) ||
          entry.bc[3 + d] != static_cast<int>(MetaData->RightFaceBoundaryCondition[d])) {
        hit = false;
        break;
      }
    }
  }
  if (hit) {
    for (int g = 0; g < NumberOfGrids; ++g) {
      grid *gd = Grids[g]->GridData;
      const std::size_t idx = static_cast<std::size_t>(g);
      if (Grids[g] != entry.entries[idx] || gd != entry.grids[idx] ||
          gd->GetGridInstanceID() != entry.instance_ids[idx] ||
          gd->ReturnProcessorNumber() != entry.procs[idx] ||
          SiblingList[g].GridList != entry.sib_ptrs[idx] ||
          SiblingList[g].NumberOfSiblings != entry.sib_counts[idx] ||
          gd->ReturnGravitatingMassFieldDimension(0) != entry.gdims[idx * 3u] ||
          gd->ReturnGravitatingMassFieldDimension(1) != entry.gdims[idx * 3u + 1u] ||
          gd->ReturnGravitatingMassFieldDimension(2) != entry.gdims[idx * 3u + 2u]) {
        hit = false;
        break;
      }
    }
  }
  // Step 2: Rebind current host/device PotentialField pointers on cache hit.
  bool ptrs_ok = false;
  bool any_ptr_changed = false;
  if (hit) {
    LevelPotentialExchangePlan &p = entry.plan;
    if (p.local_dests.size() == p.local_dest_grids.size() &&
        p.local_overlaps.size() == p.local_overlap_src_grids.size() &&
        p.send_faces.size() == p.send_face_src_grids.size() &&
        p.recv_dests.size() == p.recv_dest_grids.size()) {
      ptrs_ok = true;
      for (std::size_t i = 0; i < p.local_dests.size(); ++i) {
        Real *ptr = get_pot_ptr(p.local_dest_grids[i]);
        if (ptr == nullptr) {
          ptrs_ok = false;
          break;
        }
        if (p.local_dests[i].d_dst != ptr) {
          p.local_dests[i].d_dst = ptr;
          any_ptr_changed = true;
        }
      }
      if (ptrs_ok) {
        for (std::size_t i = 0; i < p.local_overlaps.size(); ++i) {
          Real *ptr = get_pot_ptr(p.local_overlap_src_grids[i]);
          if (ptr == nullptr) {
            ptrs_ok = false;
            break;
          }
          if (p.local_overlaps[i].d_src != ptr) {
            p.local_overlaps[i].d_src = ptr;
            any_ptr_changed = true;
          }
        }
      }
      // Refresh cross-rank send source and receive destination field pointers.
      if (ptrs_ok) {
        for (std::size_t i = 0; i < p.send_faces.size(); ++i) {
          Real *ptr = get_pot_ptr(p.send_face_src_grids[i]);
          if (ptr == nullptr) {
            ptrs_ok = false;
            break;
          }
          if (p.send_faces[i].d_src != ptr) {
            p.send_faces[i].d_src = ptr;
            any_ptr_changed = true;
          }
        }
      }
      if (ptrs_ok) {
        for (std::size_t i = 0; i < p.recv_dests.size(); ++i) {
          Real *ptr = get_pot_ptr(p.recv_dest_grids[i]);
          if (ptr == nullptr) {
            ptrs_ok = false;
            break;
          }
          if (p.recv_dests[i].d_dst != ptr) {
            p.recv_dests[i].d_dst = ptr;
            any_ptr_changed = true;
          }
        }
      }
    }
  }
  bool single_owner_level = false;
  if (NumberOfProcessors > 1 && Grids != nullptr && NumberOfGrids > 0) {
    const int p0 = Grids[0]->GridData->ReturnProcessorNumber();
    single_owner_level = true;
    for (int g = 1; g < NumberOfGrids; ++g) {
      if (Grids[g]->GridData->ReturnProcessorNumber() != p0) {
        single_owner_level = false;
        break;
      }
    }
  }
  const bool have_sym_geom = (use_gpu && NumberOfProcessors > 1 && MetaData != nullptr &&
                              Grids != nullptr && NumberOfGrids > 0 && MetaData->TopGridRank == 3);
  SymZeroXrankRecord &sym_rec = g_sym_zero_xrank[mode_slot][slot];
  std::uint64_t cur_geom_hash = 0u;
  bool sym_rec_zero = false;
  if (have_sym_geom && !single_owner_level) {
    cur_geom_hash = compute_rank_sym_pot_geom_hash(Grids, NumberOfGrids);
    if (sym_rec.valid && sym_rec.num_grids == NumberOfGrids && sym_rec.geom_hash == cur_geom_hash) {
      bool bc_ok = true;
      for (int d = 0; d < 3; ++d) {
        if (sym_rec.bc[d] != static_cast<int>(MetaData->LeftFaceBoundaryCondition[d]) ||
            sym_rec.bc[3 + d] != static_cast<int>(MetaData->RightFaceBoundaryCondition[d])) {
          bc_ok = false;
          break;
        }
      }
      sym_rec_zero = bc_ok && sym_rec.zero_xrank;
    }
  }
  // When every grid on this level belongs to one rank (or on a strictly collective
  // rank-symmetric geometry match that already proved global_xrank_overlaps == 0),
  // zero cross-rank overlaps exist globally so both the cache-hit gate and any
  // local rebuild skip MPI_Allreduce identically across all ranks.
  const bool rank_sym_zero_xrank = single_owner_level || sym_rec_zero;
  bool cache_hit = hit && ptrs_ok;
#ifdef USE_MPI
  // Keep multi-rank GPU rebuilds collective since BuildLevelPotentialExchangePlan
  // executes MPI_Allreduce on global_xrank_overlaps when use_gpu && NumberOfProcessors > 1.
  if (use_gpu && NumberOfProcessors > 1 && !rank_sym_zero_xrank) {
    int all_hit = cache_hit ? 1 : 0;
    MPI_Allreduce(MPI_IN_PLACE, &all_hit, 1, MPI_INT, MPI_MIN, MPI_COMM_WORLD);
    cache_hit = (all_hit != 0);
  }
#endif
  if (cache_hit) {
    if (any_ptr_changed) {
      ++entry.plan.rebind_generation;
      if (entry.plan.dev_cache != nullptr) {
        delete entry.plan.dev_cache;
        entry.plan.dev_cache = nullptr;
      }
    }
    return entry.plan;
  }

  // Step 3: Rebuild potential exchange plan and snapshot its ABA-safe fingerprint.
  BuildLevelPotentialExchangePlanImpl(Grids, NumberOfGrids, SiblingList, MetaData, entry.plan,
                                      use_gpu, rank_sym_zero_xrank);
  if (have_sym_geom && !single_owner_level && !rank_sym_zero_xrank) {
    sym_rec.valid = true;
    sym_rec.zero_xrank = (entry.plan.global_xrank_overlaps == 0);
    sym_rec.num_grids = NumberOfGrids;
    for (int d = 0; d < 3; ++d) {
      sym_rec.bc[d] = static_cast<int>(MetaData->LeftFaceBoundaryCondition[d]);
      sym_rec.bc[3 + d] = static_cast<int>(MetaData->RightFaceBoundaryCondition[d]);
    }
    sym_rec.geom_hash = cur_geom_hash;
  }
  ++entry.plan.rebind_generation;
  entry.valid = (MetaData != nullptr && Grids != nullptr && SiblingList != nullptr &&
                 NumberOfGrids > 0 && MetaData->TopGridRank == 3);
  entry.num_grids = NumberOfGrids;
  entry.topo_epoch = cur_topo_epoch;
  if (entry.valid) {
    for (int d = 0; d < 3; ++d) {
      entry.bc[d] = static_cast<int>(MetaData->LeftFaceBoundaryCondition[d]);
      entry.bc[3 + d] = static_cast<int>(MetaData->RightFaceBoundaryCondition[d]);
    }
    const std::size_t ng = static_cast<std::size_t>(NumberOfGrids);
    entry.entries.resize(ng);
    entry.grids.resize(ng);
    entry.instance_ids.resize(ng);
    entry.procs.resize(ng);
    entry.sib_ptrs.resize(ng);
    entry.sib_counts.resize(ng);
    entry.gdims.resize(ng * 3u);
    for (int g = 0; g < NumberOfGrids; ++g) {
      grid *gd = Grids[g]->GridData;
      const std::size_t idx = static_cast<std::size_t>(g);
      entry.entries[idx] = Grids[g];
      entry.grids[idx] = gd;
      entry.instance_ids[idx] = gd->GetGridInstanceID();
      entry.procs[idx] = gd->ReturnProcessorNumber();
      entry.sib_ptrs[idx] = SiblingList[g].GridList;
      entry.sib_counts[idx] = SiblingList[g].NumberOfSiblings;
      entry.gdims[idx * 3u] = gd->ReturnGravitatingMassFieldDimension(0);
      entry.gdims[idx * 3u + 1u] = gd->ReturnGravitatingMassFieldDimension(1);
      entry.gdims[idx * 3u + 2u] = gd->ReturnGravitatingMassFieldDimension(2);
    }
  }
  return entry.plan;
}

LevelPotentialExchangePlan &GetCachedHostLevelPotentialExchangePlan(int level,
                                                                    HierarchyEntry *Grids[],
                                                                    int NumberOfGrids,
                                                                    SiblingGridList *SiblingList,
                                                                    TopGridData *MetaData) {
  return GetCachedLevelPotentialExchangePlan(level, Grids, NumberOfGrids, SiblingList, MetaData,
                                             /*use_gpu=*/false);
}

std::uint64_t GetCachedLevelPotentialRebindGeneration(int level, bool use_gpu) noexcept {
  if (level < 0 || level >= MAX_DEPTH_OF_HIERARCHY) {
    return 0u;
  }
  const int mode_slot = use_gpu ? 1 : 0;
  const CachedPotPlan &entry = g_cached_pot_plans[mode_slot][level];
  return entry.valid ? entry.plan.rebind_generation : 0u;
}

/*
 * ExchangeAndApplyPotentialFacesDevice
 *
 * Purpose:
 *   Executes one Schwarz iteration's cross-rank and rank-local gravitational
 *   potential boundary-shell exchange on the GPU using a lazily cached
 *   StagingPack attached to `plan`.
 *
 * Algorithm Steps:
 *   Step 0: Lazily build and upload tile-offset and descriptor tables once per
 *           plan (or when bound `d_recv` changes).
 *   Step 1: Pack outbound boundary faces into `d_send` via tile-offset batch
 *           dispatch and issue one D2H sync (with pre-posted Irecv for <= 4 ranks).
 *   Step 2: Launch direct P2P (irecv_large/isend_large for <= 4 ranks) or
 *           MPI-3 neighborhood collective exchange otherwise.
 *   Step 3: Overlap rank-local outer-shell updates on GPU while MPI is in flight.
 *   Step 4: Complete MPI transfers via MPI_Waitall.
 *   Step 5: Sync inbound `h_recv -> d_recv` and scatter/average cross-rank faces
 *           onto local destination grids, marking modified grids device-dirty.
 *
 * MPI / GPU Residency:
 *   Borrowing `SendRecvSlabPair` avoids per-iteration pool churn; expects all
 *   local `PotentialField` slabs to reside on device.
 */
int ExchangeAndApplyPotentialFacesDevice(LevelPotentialExchangePlan &plan, bool do_avg,
                                         [[maybe_unused]] int level, [[maybe_unused]] Real *h_send,
                                         [[maybe_unused]] Real *d_send,
                                         [[maybe_unused]] Real *h_recv,
                                         [[maybe_unused]] Real *d_recv,
                                         [[maybe_unused]] MgMultiRankTrackBind *mr_track,
                                         [[maybe_unused]] int outer_it) {
#ifdef USE_MPI
  constexpr int kPotFaceTag = enzo::mpi::Tag::kPotentialFace;
  const MPI_Datatype mpi_real = enzo::mpi_type<Real>();
  const auto send_slab =
      enzo::mpi::SendRecvSlabPair<Real>::borrow(h_send, d_send, plan.total_send_elems, true);
  const auto recv_slab =
      enzo::mpi::SendRecvSlabPair<Real>::borrow(h_recv, d_recv, plan.total_recv_elems, true);
  Real *in_buf = recv_slab.device_ptr();

  // Lazily pack and upload all descriptor tables once per plan (and refresh d2p maps on rebind).
  const bool need_d2p = (mr_track != nullptr && plan.cached_patch_ov_gen != 0u);
  if (plan.dev_cache == nullptr || plan.dev_cache->bound_d_recv != in_buf ||
      (need_d2p && plan.dev_cache->bound_d2p_gen != plan.cached_patch_ov_gen)) {
    delete plan.dev_cache;
    plan.dev_cache = new LevelPotentialExchangePlan::DeviceCache();
    auto &c = *plan.dev_cache;
    c.bound_d_recv = in_buf;
    c.bound_d2p_gen = need_d2p ? plan.cached_patch_ov_gen : 0u;

    std::vector<std::int32_t> h_send_toffs;
    if (!plan.send_faces.empty() && plan.total_send_elems > 0) {
      c.n_send_faces = plan.send_faces.size();
      h_send_toffs = enzo::batch::build_tile_offsets(
          c.n_send_faces,
          [&](std::size_t fi) {
            const PotFacePackDesc &fd = plan.send_faces[fi];
            return static_cast<std::int64_t>(fd.d0) * static_cast<std::int64_t>(fd.d1) *
                   static_cast<std::int64_t>(fd.d2);
          },
          256);
      c.send_tiles = h_send_toffs.empty() ? 0 : h_send_toffs.back();
    }

    // Build tile offsets for rank-local boundary-shell destinations.
    std::vector<std::int32_t> h_local_toffs;
    if (!plan.local_dests.empty() && !plan.local_overlaps.empty() && plan.max_local_shell > 0) {
      c.n_local_dests = plan.local_dests.size();
      h_local_toffs = enzo::batch::build_tile_offsets(
          c.n_local_dests,
          [&](std::size_t d) { return static_cast<std::int64_t>(plan.local_dests[d].n_shell); },
          256);
      c.local_tiles = h_local_toffs.empty() ? 0 : h_local_toffs.back();
    }

    // Build tile offsets for inbound remote faces and bind d_src into recv_slab.
    std::vector<std::int32_t> h_recv_toffs;
    std::vector<PotOverlapDesc> bound_recv_ovs;
    if (!plan.recv_dests.empty() && !plan.recv_overlaps.empty() && plan.total_recv_elems > 0 &&
        plan.max_recv_shell > 0 && in_buf != nullptr) {
      c.n_recv_dests = plan.recv_dests.size();
      h_recv_toffs = enzo::batch::build_tile_offsets(
          c.n_recv_dests,
          [&](std::size_t d) { return static_cast<std::int64_t>(plan.recv_dests[d].n_shell); },
          256);
      c.recv_tiles = h_recv_toffs.empty() ? 0 : h_recv_toffs.back();
      bound_recv_ovs = plan.recv_overlaps;
      for (std::size_t i = 0; i < bound_recv_ovs.size(); ++i) {
        bound_recv_ovs[i].d_src = in_buf + plan.recv_ov_buf_off[i];
      }
    }

    // Reserve aligned StagingPack slots for send, local, and recv descriptor tables.
    const auto s_sf =
        c.pack.reserve<PotFacePackDesc>(c.send_tiles > 0 ? plan.send_faces.size() : 0);
    const auto s_st = c.pack.reserve<std::int32_t>(c.send_tiles > 0 ? h_send_toffs.size() : 0);
    const auto s_ld = c.pack.reserve<PotDestDesc>(c.local_tiles > 0 ? plan.local_dests.size() : 0);
    const auto s_lo =
        c.pack.reserve<PotOverlapDesc>(c.local_tiles > 0 ? plan.local_overlaps.size() : 0);
    const auto s_lt = c.pack.reserve<std::int32_t>(c.local_tiles > 0 ? h_local_toffs.size() : 0);
    const auto s_rd = c.pack.reserve<PotDestDesc>(c.recv_tiles > 0 ? plan.recv_dests.size() : 0);
    const auto s_ro = c.pack.reserve<PotOverlapDesc>(c.recv_tiles > 0 ? bound_recv_ovs.size() : 0);
    const auto s_rt = c.pack.reserve<std::int32_t>(c.recv_tiles > 0 ? h_recv_toffs.size() : 0);
#if defined(ENZO_GPU_GRAPHS)
    std::vector<PotShellTile> h_local_stiles;
    std::vector<PotShellTile> h_recv_stiles;
    const bool has_local_d2p =
        (c.local_tiles > 0 && plan.local_dest_to_patch.size() == plan.local_dests.size());
    const bool has_recv_d2p =
        (c.recv_tiles > 0 && plan.recv_dest_to_patch.size() == plan.recv_dests.size());
    if (has_local_d2p) {
      h_local_stiles.reserve(static_cast<std::size_t>(c.local_tiles));
      for (std::size_t d = 0; d < plan.local_dests.size(); ++d) {
        const int nsh = plan.local_dests[d].n_shell;
        for (int sh0 = 0; sh0 < nsh; sh0 += 256) {
          h_local_stiles.push_back({static_cast<int>(d), sh0});
        }
      }
      c.n_local_shell_tiles = static_cast<int>(h_local_stiles.size());
    }
    if (has_recv_d2p) {
      h_recv_stiles.reserve(static_cast<std::size_t>(c.recv_tiles));
      for (std::size_t d = 0; d < plan.recv_dests.size(); ++d) {
        const int nsh = plan.recv_dests[d].n_shell;
        for (int sh0 = 0; sh0 < nsh; sh0 += 256) {
          h_recv_stiles.push_back({static_cast<int>(d), sh0});
        }
      }
      c.n_recv_shell_tiles = static_cast<int>(h_recv_stiles.size());
    }
    const auto s_lst = c.pack.reserve(h_local_stiles);
    const auto s_ld2p = c.pack.reserve<int>(has_local_d2p ? plan.local_dest_to_patch.size() : 0u);
    const auto s_rst = c.pack.reserve(h_recv_stiles);
    const auto s_rd2p = c.pack.reserve<int>(has_recv_d2p ? plan.recv_dest_to_patch.size() : 0u);
#endif

    // Populate host staging buffers, upload once to device, and cache device pointers.
    if (c.send_tiles > 0 || c.local_tiles > 0 || c.recv_tiles > 0) {
      c.pack.allocate();
      if (c.send_tiles > 0) {
        c.pack.copy_in(s_sf, plan.send_faces);
        c.pack.copy_in(s_st, h_send_toffs);
      }
      if (c.local_tiles > 0) {
        c.pack.copy_in(s_ld, plan.local_dests);
        c.pack.copy_in(s_lo, plan.local_overlaps);
        c.pack.copy_in(s_lt, h_local_toffs);
      }
      if (c.recv_tiles > 0) {
        c.pack.copy_in(s_rd, plan.recv_dests);
        c.pack.copy_in(s_ro, bound_recv_ovs);
        c.pack.copy_in(s_rt, h_recv_toffs);
      }
#if defined(ENZO_GPU_GRAPHS)
      if (has_local_d2p) {
        c.pack.copy_in(s_lst, h_local_stiles);
        c.pack.copy_in(s_ld2p, plan.local_dest_to_patch);
      }
      if (has_recv_d2p) {
        c.pack.copy_in(s_rst, h_recv_stiles);
        c.pack.copy_in(s_rd2p, plan.recv_dest_to_patch);
      }
#endif
      c.pack.upload(level, enzo::target::FieldGroupIndex::kCount);
      if (c.send_tiles > 0) {
        c.d_send_faces = c.pack.device_ptr(s_sf);
        c.d_send_toffs = c.pack.device_ptr(s_st);
      }
      if (c.local_tiles > 0) {
        c.d_local_dests = c.pack.device_ptr(s_ld);
        c.d_local_ovs = c.pack.device_ptr(s_lo);
        c.d_local_toffs = c.pack.device_ptr(s_lt);
      }
      if (c.recv_tiles > 0) {
        c.d_recv_dests = c.pack.device_ptr(s_rd);
        c.d_recv_ovs = c.pack.device_ptr(s_ro);
        c.d_recv_toffs = c.pack.device_ptr(s_rt);
      }
#if defined(ENZO_GPU_GRAPHS)
      if (has_local_d2p) {
        c.d_local_shell_tiles = c.pack.device_ptr(s_lst);
        c.d_local_d2p = c.pack.device_ptr(s_ld2p);
      }
      if (has_recv_d2p) {
        c.d_recv_shell_tiles = c.pack.device_ptr(s_rst);
        c.d_recv_d2p = c.pack.device_ptr(s_rd2p);
      }
#endif
    }
  }
  const auto &cache = *plan.dev_cache;

  auto &gipc = enzo::mpi::NodeGpuIpcP2P::get(enzo::mpi::GpuIpcChannelId::kDefault);
  const bool use_gpu_ipc = gipc.ensure_initialized();
  static const bool pot_prefer_mpi_cuda =
      enzo::mpi::env_flag_enabled("ENZO_POT_HYBRID_MPI_CUDA", false);
  enzo::mpi::GpuPeerSpanExchange<Real> gpu_ipc_xfer(enzo::mpi::GpuIpcChannelId::kDefault);
  std::vector<MPI_Request> requests;
  const bool use_direct_p2p = (NumberOfProcessors <= 4);
  if (use_gpu_ipc) {
    gpu_ipc_xfer.prepare(plan.send_spans, plan.recv_spans, recv_slab, mpi_real, kPotFaceTag,
                         MPI_COMM_WORLD, pot_prefer_mpi_cuda);
  } else if (use_direct_p2p) {
    requests.reserve(plan.send_spans.size() + plan.recv_spans.size());
    for (const auto &rs : plan.recv_spans) {
      if (rs.count > 0) {
        enzo::mpi::irecv_large(recv_slab.mpi_ptr() + rs.offset, rs.count, mpi_real, rs.peer,
                               kPotFaceTag, MPI_COMM_WORLD, requests);
      }
    }
  }

  // Step 1: Pack all outbound boundary faces using cached descriptors + NVLink IPC (or D2H).
  if (cache.send_tiles > 0 && plan.total_send_elems > 0) {
    const PotFacePackDesc *d_faces = cache.d_send_faces;
    const std::int32_t *d_toffs = cache.d_send_toffs;
    Real *out_buf = send_slab.device_ptr();
    bool launched_pack = false;
#if defined(ENZO_GPU_GRAPHS)
    launched_pack = enzo::sbc::runtime::try_launch_pot_pack_faces_direct(
        d_faces, d_toffs, out_buf, cache.n_send_faces, cache.send_tiles);
#endif
    if (!launched_pack) {
      enzo::batch::for_each_tile_offsets_batch<256>(
          d_toffs, cache.n_send_faces, cache.send_tiles, [=](std::int32_t fi, std::int32_t idx) {
            const PotFacePackDesc fd = d_faces[fi];
            if (fd.d_src == nullptr) {
              return;
            }
            const int tot = fd.d0 * fd.d1 * fd.d2;
            if (idx >= tot) {
              return;
            }
            int i = 0;
            int j = 0;
            int k = 0;
            enzo::geo::unflatten_3d_plane(idx, fd.d0, fd.d0 * fd.d1, i, j, k);
            const std::size_t sidx =
                enzo::geo::grid_offset_3d(i + fd.so0, j + fd.so1, k + fd.so2, fd.odim0, fd.odim1);
            out_buf[fd.buf_off + static_cast<std::size_t>(idx)] = fd.d_src[sidx];
          });
    }
    if (!use_gpu_ipc) {
      send_slab.sync_d2h(level, enzo::target::FieldGroupIndex::kPotential);
    }
  }

  // Step 2: Launch direct NVLink GPU IPC, direct P2P (<= 4 ranks), or MPI-3 collective.
  if (use_gpu_ipc) {
    const auto &sops = enzo::device_pool::device_stream_ops();
    const bool defer_ipc_flush = (cache.local_tiles > 0 && sops.async_pipeline_enabled != nullptr &&
                                  sops.async_pipeline_enabled());
    gpu_ipc_xfer.send(send_slab, level, enzo::target::FieldGroupIndex::kPotential, defer_ipc_flush);
  } else if (use_direct_p2p) {
    for (const auto &ss : plan.send_spans) {
      if (ss.count > 0) {
        enzo::mpi::isend_large(send_slab.mpi_ptr() + ss.offset, ss.count, mpi_real, ss.peer,
                               kPotFaceTag, MPI_COMM_WORLD, requests);
      }
    }
  } else {
    const enzo::mpi::NeighborhoodPlanKey nb_key{enzo::mpi::NeighborhoodSlot::kPotentialFace, level,
                                                1, 0};
    enzo::mpi::exchange_peer_spans_collective_async(nb_key, send_slab.mpi_ptr(), plan.send_spans,
                                                    recv_slab.mpi_ptr(), plan.recv_spans, mpi_real,
                                                    kPotFaceTag, MPI_COMM_WORLD, requests);
  }

  // Step 3: Overlap rank-local shell copies on GPU while IPC/MPI transfers are in flight.
#if defined(ENZO_GPU_GRAPHS)
  bool tracked_local_ok = true;
#endif
  if (cache.local_tiles > 0) {
    const PotDestDesc *d_dests = cache.d_local_dests;
    const PotOverlapDesc *d_ovs = cache.d_local_ovs;
    const std::int32_t *d_toffs = cache.d_local_toffs;
    bool launched_local = false;
#if defined(ENZO_GPU_GRAPHS)
    if (mr_track != nullptr && mr_track->active && mr_track->d_ctrl != nullptr &&
        cache.d_local_shell_tiles != nullptr && cache.d_local_d2p != nullptr &&
        cache.n_local_shell_tiles > 0) {
      launched_local = enzo::graph::try_launch_mg_pot_shell_track_direct(
          d_dests, d_ovs, cache.d_local_shell_tiles, cache.d_local_d2p,
          static_cast<MGPersistentCtrl *>(mr_track->d_ctrl), mr_track->d_active,
          cache.n_local_shell_tiles, do_avg, 2 * outer_it + 1, mr_track->heavy_thresh,
          mr_track->d_shell_flags_zc);
    }
    if (!launched_local) {
      tracked_local_ok = false;
      launched_local = enzo::sbc::runtime::try_launch_pot_copy_shell_direct(
          d_dests, d_ovs, d_toffs, cache.n_local_dests, cache.local_tiles, true, do_avg);
    }
#endif
    if (!launched_local) {
#if defined(ENZO_GPU_GRAPHS)
      tracked_local_ok = false;
#endif
      enzo::batch::for_each_tile_offsets_batch<256>(
          d_toffs, cache.n_local_dests, cache.local_tiles, [=](std::int32_t d, std::int32_t idx) {
            const PotDestDesc &dd = d_dests[d];
            if (idx >= dd.n_shell) {
              return;
            }
            enzo::grav::apply_pot_boundary_shell_cell(dd, d_ovs, idx, true, do_avg);
          });
    }
    for (grid *dg : plan.local_dest_grids) {
      dg->MarkDeviceDirty(enzo::target::FieldGroupIndex::kPotential);
    }
  }

  // Step 4: Complete IPC/MPI transfers.
  if (use_gpu_ipc) {
    gpu_ipc_xfer.finish_recv(send_slab, recv_slab, level,
                             enzo::target::FieldGroupIndex::kPotential);
  } else if (!requests.empty()) {
    MPI_Waitall(static_cast<int>(requests.size()), requests.data(), MPI_STATUSES_IGNORE);
  }

  // Step 5: Cached-descriptor scatter/average for inbound cross-rank faces (zero H2D on IPC).
#if defined(ENZO_GPU_GRAPHS)
  bool tracked_recv_ok = true;
#endif
  if (cache.recv_tiles > 0 && plan.total_recv_elems > 0) {
    if (!use_gpu_ipc) {
      recv_slab.sync_h2d(level, enzo::target::FieldGroupIndex::kPotential);
    }
    const PotDestDesc *d_dests = cache.d_recv_dests;
    const PotOverlapDesc *d_ovs = cache.d_recv_ovs;
    const std::int32_t *d_toffs = cache.d_recv_toffs;
    bool launched_recv = false;
#if defined(ENZO_GPU_GRAPHS)
    if (mr_track != nullptr && mr_track->active && mr_track->d_ctrl != nullptr &&
        cache.d_recv_shell_tiles != nullptr && cache.d_recv_d2p != nullptr &&
        cache.n_recv_shell_tiles > 0) {
      launched_recv = enzo::graph::try_launch_mg_pot_shell_track_direct(
          d_dests, d_ovs, cache.d_recv_shell_tiles, cache.d_recv_d2p,
          static_cast<MGPersistentCtrl *>(mr_track->d_ctrl), mr_track->d_active,
          cache.n_recv_shell_tiles, do_avg, 2 * outer_it + 2, mr_track->heavy_thresh,
          mr_track->d_shell_flags_zc);
    }
    if (!launched_recv) {
      tracked_recv_ok = false;
      launched_recv = enzo::sbc::runtime::try_launch_pot_copy_shell_direct(
          d_dests, d_ovs, d_toffs, cache.n_recv_dests, cache.recv_tiles, true, do_avg);
    }
#endif
    if (!launched_recv) {
#if defined(ENZO_GPU_GRAPHS)
      tracked_recv_ok = false;
#endif
      enzo::batch::for_each_tile_offsets_batch<256>(
          d_toffs, cache.n_recv_dests, cache.recv_tiles, [=](std::int32_t d, std::int32_t idx) {
            const PotDestDesc &dd = d_dests[d];
            if (idx >= dd.n_shell) {
              return;
            }
            enzo::grav::apply_pot_boundary_shell_cell(dd, d_ovs, idx, true, do_avg);
          });
    }
    for (grid *dg : plan.recv_dest_grids) {
      dg->MarkDeviceDirty(enzo::target::FieldGroupIndex::kPotential);
    }
  }
  if (use_gpu_ipc) {
    gpu_ipc_xfer.finish_send();
  }

  // Step 6: Update heavy-patch active flag only when heavy patches exist (light-only levels
  // stay 100% async on the CUDA stream with zero extra CPU sync or MPI_Allreduce overhead).
  // When either tracked shell launch fell back to an untracked copy, force all light and heavy
  // patches active on the next outer iteration so updated boundaries are never skipped.
  if (mr_track != nullptr && mr_track->active && mr_track->d_active != nullptr) {
#if defined(ENZO_GPU_GRAPHS)
    if (tracked_local_ok && tracked_recv_ok) {
      if (cache.local_tiles > 0 || (cache.recv_tiles > 0 && plan.total_recv_elems > 0)) {
        enzo::device_pool::sync_async_stream_if_dirty();
      }
      const int sh_mask = enzo::graph::read_and_clear_mg_shell_flag();
      mr_track->any_heavy_changed = ((sh_mask & 2) != 0);
      mr_track->force_all_light = false;
    } else {
      mr_track->any_heavy_changed = true;
      mr_track->force_all_light = true;
    }
#else
    mr_track->any_heavy_changed = true;
    mr_track->force_all_light = true;
#endif
  }
#else
  if (!plan.local_dests.empty()) {
    ApplyPotentialBatchDevice(plan.local_dests.data(), static_cast<int>(plan.local_dests.size()),
                              plan.local_overlaps.data(),
                              static_cast<int>(plan.local_overlaps.size()), plan.max_local_shell,
                              /*override_do_avg=*/true, /*do_avg_override=*/do_avg);
  }
#endif
  return SUCCESS;
}

namespace {

// Host CPU potential boundary-shell scatter/averaging kernel. Iterates over
// destination grids in parallel (ndest >= 2) and applies each overlap from
// either a local source pointer (o.d_src) or unpacked MPI receive buffer
// (in_buf + (*ov_buf_offs)[oi]). Updates only the 6 boundary faces of each
// GravitatingMassField (full SIMD rows on j/k outer planes, x-endpoints only
// on interior rows), averaging (0.5*(dst+src)) if do_avg or overwriting.
void apply_pot_dests_host(const std::vector<PotDestDesc> &dests,
                          const std::vector<PotOverlapDesc> &overlaps, bool do_avg,
                          const Real *in_buf = nullptr,
                          const std::vector<std::size_t> *ov_buf_offs = nullptr) noexcept {
  const int ndest = static_cast<int>(dests.size());
  if (ndest <= 0) {
    return;
  }
  [[maybe_unused]] const bool par_apply = (ndest >= 2 && overlaps.size() >= 8u);
#ifdef _OPENMP
#pragma omp parallel for if (par_apply) schedule(dynamic, 1)
#endif
  for (int d = 0; d < ndest; ++d) {
    const PotDestDesc &dd = dests[static_cast<std::size_t>(d)];
    enzo::RestrictPtr<Real> dst = dd.d_dst;
    const int g0 = dd.gdim0;
    const int g1 = dd.gdim1;
    const int g2 = dd.gdim2;
    const int ov_end = dd.ov_off + dd.ov_cnt;
    for (int oi = dd.ov_off; oi < ov_end; ++oi) {
      // Resolve source pointer (unpacked MPI staging buffer vs. rank-local grid).
      const PotOverlapDesc &o = overlaps[static_cast<std::size_t>(oi)];
      enzo::RestrictPtr<const Real> src =
          (in_buf != nullptr && ov_buf_offs != nullptr)
              ? (in_buf + (*ov_buf_offs)[static_cast<std::size_t>(oi)])
              : o.d_src;
      if (src == nullptr) {
        continue;
      }
      const int d0 = o.d0;
      const int d1 = o.d1;
      const int d2 = o.d2;
      const int s0 = o.s0;
      const int s1 = o.s1;
      const int s2 = o.s2;
      const int so0 = o.so0;
      const int so1 = o.so1;
      const int so2 = o.so2;
      const int odim0 = o.odim0;
      const int odim1 = o.odim1;
      const bool touch_x0 = (s0 == 0);
      const bool touch_x1 = (s0 + d0 == g0);
      for (int k = 0; k < d2; ++k) {
        const bool on_k = (k + s2 == 0 || k + s2 == g2 - 1);
        const std::size_t dst_k = static_cast<std::size_t>(k + s2) * static_cast<std::size_t>(g1);
        const std::size_t src_k =
            static_cast<std::size_t>(k + so2) * static_cast<std::size_t>(odim1);
        for (int j = 0; j < d1; ++j) {
          const bool on_jk = on_k || (j + s1 == 0 || j + s1 == g1 - 1);
          const std::size_t tidx =
              (dst_k + static_cast<std::size_t>(j + s1)) * static_cast<std::size_t>(g0) +
              static_cast<std::size_t>(s0);
          const std::size_t oidx =
              (src_k + static_cast<std::size_t>(j + so1)) * static_cast<std::size_t>(odim0) +
              static_cast<std::size_t>(so0);
          if (!on_jk) {
            // Interior (j, k) row: only update x = 0 or x = g0 - 1 shell endpoints.
            if (do_avg) {
              if (touch_x0) {
                dst[tidx] = Real(0.5) * (dst[tidx] + src[oidx]);
              }
              if (touch_x1) {
                dst[tidx + d0 - 1] = Real(0.5) * (dst[tidx + d0 - 1] + src[oidx + d0 - 1]);
              }
            } else {
              if (touch_x0) {
                dst[tidx] = src[oidx];
              }
              if (touch_x1) {
                dst[tidx + d0 - 1] = src[oidx + d0 - 1];
              }
            }
          } else if (do_avg) {
            // Outer j/k boundary plane: SIMD-vectorized average over full d0 row.
            enzo::RestrictPtr<Real> drow = dst + tidx;
            enzo::RestrictPtr<const Real> srow = src + oidx;
#ifdef _OPENMP
#pragma omp simd
#endif
            for (int i = 0; i < d0; ++i) {
              drow[i] = Real(0.5) * (drow[i] + srow[i]);
            }
          } else {
            std::memcpy(dst + tidx, src + oidx, static_cast<std::size_t>(d0) * sizeof(Real));
          }
        }
      }
    }
  }
}

}  // namespace

// Executes the host CPU potential halo exchange for `plan`: pre-posts
// irecv_large receives, OpenMP-packs outbound faces into `h_send` and posts
// isend_large sends, overlaps rank-local apply_pot_dests_host updates while
// MPI P2P transfers complete (MPI_Waitall), and scatters/averages (`do_avg`)
// received `h_recv` overlaps into destination grids.
int ExchangeAndApplyPotentialFacesHost(LevelPotentialExchangePlan &plan, bool do_avg,
                                       [[maybe_unused]] int level,
                                       [[maybe_unused]] std::vector<Real> &h_send,
                                       [[maybe_unused]] std::vector<Real> &h_recv) {
#ifdef USE_MPI
  const bool has_sends = !plan.send_spans.empty() && plan.total_send_elems > 0;
  const bool has_recvs = !plan.recv_spans.empty() && plan.total_recv_elems > 0;
  std::vector<MPI_Request> requests;
  if (has_sends || has_recvs) {
    if (has_sends && h_send.size() < plan.total_send_elems) {
      h_send.resize(plan.total_send_elems);
    }
    if (has_recvs && h_recv.size() < plan.total_recv_elems) {
      h_recv.resize(plan.total_recv_elems);
    }

    constexpr int kPotFaceTag = enzo::mpi::Tag::kPotentialFace;
    const MPI_Datatype mpi_real = enzo::mpi_type<Real>();
    requests.reserve(plan.recv_spans.size() + plan.send_spans.size());

    // 1) Pre-post all non-blocking MPI_Irecv before host packing so incoming rendezvous matches.
    if (has_recvs) {
      for (const PotPeerSpan &rs : plan.recv_spans) {
        if (rs.count > 0) {
          enzo::mpi::irecv_large(h_recv.data() + rs.offset, rs.count, mpi_real, rs.peer,
                                 kPotFaceTag, MPI_COMM_WORLD, requests);
        }
      }
    }

    // 2) Pack outbound face sub-boxes in parallel across OpenMP threads, then post MPI_Isend.
    if (has_sends) {
      const int nfaces = static_cast<int>(plan.send_faces.size());
#ifdef _OPENMP
#pragma omp parallel for if (nfaces >= 2 && plan.total_send_elems >= 4096u) schedule(dynamic, 1)
#endif
      for (int fi = 0; fi < nfaces; ++fi) {
        const PotFacePackDesc &fd = plan.send_faces[static_cast<std::size_t>(fi)];
        if (fd.d_src == nullptr) {
          continue;
        }
        Real *dst = h_send.data() + fd.buf_off;
        const std::size_t row_bytes = static_cast<std::size_t>(fd.d0) * sizeof(Real);
        std::size_t out_off = 0;
        for (int k = 0; k < fd.d2; ++k) {
          const std::size_t sk =
              static_cast<std::size_t>(k + fd.so2) * static_cast<std::size_t>(fd.odim1);
          for (int j = 0; j < fd.d1; ++j) {
            const std::size_t sidx =
                (sk + static_cast<std::size_t>(j + fd.so1)) * static_cast<std::size_t>(fd.odim0) +
                static_cast<std::size_t>(fd.so0);
            std::memcpy(dst + out_off, fd.d_src + sidx, row_bytes);
            out_off += static_cast<std::size_t>(fd.d0);
          }
        }
      }
      for (const PotPeerSpan &ss : plan.send_spans) {
        if (ss.count > 0) {
          enzo::mpi::isend_large(h_send.data() + ss.offset, ss.count, mpi_real, ss.peer,
                                 kPotFaceTag, MPI_COMM_WORLD, requests);
        }
      }
    }
  }

  // Overlap rank-local potential shell copies while P2P MPI transfers are in flight.
  if (!plan.local_dests.empty()) {
    apply_pot_dests_host(plan.local_dests, plan.local_overlaps, do_avg);
  }

  if (!requests.empty()) {
    MPI_Waitall(static_cast<int>(requests.size()), requests.data(), MPI_STATUSES_IGNORE);
  }

  if (has_recvs && !plan.recv_dests.empty()) {
    apply_pot_dests_host(plan.recv_dests, plan.recv_overlaps, do_avg, h_recv.data(),
                         &plan.recv_ov_buf_off);
  }
#else
  if (!plan.local_dests.empty()) {
    apply_pot_dests_host(plan.local_dests, plan.local_overlaps, do_avg);
  }
#endif
  return SUCCESS;
}

HostPotentialExchangeSession::~HostPotentialExchangeSession() noexcept {
  finalize();
}

// Frees persistent MPI_Recv_init / MPI_Send_init requests when MPI is still active
// and clears all session references. Safe to invoke repeatedly.
void HostPotentialExchangeSession::finalize() noexcept {
#ifdef USE_MPI
  int finalized = 0;
  MPI_Finalized(&finalized);
  if (!finalized) {
    if (recvs_started_) {
      for (MPI_Request &req : recv_reqs_) {
        if (req != MPI_REQUEST_NULL) {
          MPI_Cancel(&req);
          MPI_Wait(&req, MPI_STATUS_IGNORE);
        }
      }
      recvs_started_ = false;
    }
    for (MPI_Request &req : recv_reqs_) {
      if (req != MPI_REQUEST_NULL) {
        MPI_Request_free(&req);
      }
    }
    for (MPI_Request &req : send_reqs_) {
      if (req != MPI_REQUEST_NULL) {
        MPI_Request_free(&req);
      }
    }
  }
  recv_reqs_.clear();
  send_reqs_.clear();
  shm_recvs_.clear();
  shm_sends_.clear();
#endif
  plan_ = nullptr;
  h_send_ = nullptr;
  h_recv_ = nullptr;
  has_sends_ = false;
  has_recvs_ = false;
  recvs_started_ = false;
}

// Binds caller-managed fixed host send/recv buffers (e.g., ScratchScope or SendRecvSlabPair)
// to persistent MPI_Recv_init / MPI_Send_init requests and optional /dev/shm P2P spans.
// Callers must keep h_send and h_recv valid until finalize() or destruction.
void HostPotentialExchangeSession::init(LevelPotentialExchangePlan &plan,
                                        [[maybe_unused]] int level, Real *h_send, Real *h_recv) {
  finalize();
  plan_ = &plan;
  h_send_ = h_send;
  h_recv_ = h_recv;
#ifdef USE_MPI
  has_sends_ = !plan.send_spans.empty() && plan.total_send_elems > 0;
  has_recvs_ = !plan.recv_spans.empty() && plan.total_recv_elems > 0;
  constexpr int kPotFaceTag = enzo::mpi::Tag::kPotentialFace;
  const MPI_Datatype mpi_real = enzo::mpi_type<Real>();
  auto &shm = enzo::mpi::NodeShmP2PChannel::get(enzo::mpi::ShmP2PChannelId::kPotential);
  shm.ensure_initialized();
  // Route small intra-node spans over /dev/shm P2P and bind remaining spans to MPI_Recv_init.
  if (has_recvs_) {
    recv_reqs_.reserve(plan.recv_spans.size());
    shm_recvs_.reserve(plan.recv_spans.size());
    for (const PotPeerSpan &rs : plan.recv_spans) {
      if (rs.count > 0) {
        if (shm.can_fit_bytes(rs.count * sizeof(Real))) {
          shm_recvs_.push_back({rs.peer, rs.offset, rs.count});
        } else {
          enzo::mpi::irecv_init_large(h_recv_ + rs.offset, rs.count, mpi_real, rs.peer, kPotFaceTag,
                                      MPI_COMM_WORLD, recv_reqs_);
        }
      }
    }
  }
  // Bind outbound spans to /dev/shm P2P or persistent MPI_Send_init requests.
  if (has_sends_) {
    send_reqs_.reserve(plan.send_spans.size());
    shm_sends_.reserve(plan.send_spans.size());
    for (const PotPeerSpan &ss : plan.send_spans) {
      if (ss.count > 0) {
        if (shm.can_fit_bytes(ss.count * sizeof(Real))) {
          shm_sends_.push_back({ss.peer, ss.offset, ss.count});
        } else {
          enzo::mpi::isend_init_large(h_send_ + ss.offset, ss.count, mpi_real, ss.peer, kPotFaceTag,
                                      MPI_COMM_WORLD, send_reqs_);
        }
      }
    }
  }
#endif
}

// Convenience overload sizing caller-owned std::vector buffers before binding persistent requests.
void HostPotentialExchangeSession::init(LevelPotentialExchangePlan &plan, int level,
                                        std::vector<Real> &h_send, std::vector<Real> &h_recv) {
  if (!plan.send_spans.empty() && plan.total_send_elems > 0 &&
      h_send.size() < plan.total_send_elems) {
    h_send.resize(plan.total_send_elems);
  }
  if (!plan.recv_spans.empty() && plan.total_recv_elems > 0 &&
      h_recv.size() < plan.total_recv_elems) {
    h_recv.resize(plan.total_recv_elems);
  }
  init(plan, level, h_send.data(), h_recv.data());
}

// Pre-posts persistent inbound MPI receives prior to multigrid V-cycles so
// early peer sends land directly in registered buffers.
void HostPotentialExchangeSession::start_receives() {
#ifdef USE_MPI
  if (!recv_reqs_.empty() && !recvs_started_) {
    MPI_Startall(static_cast<int>(recv_reqs_.size()), recv_reqs_.data());
    recvs_started_ = true;
  }
#endif
}

// Packs outbound faces with OpenMP, starts persistent sends, overlaps local
// shell updates, completes inbound receives first, applies received faces, and
// finally completes outbound sends.
int HostPotentialExchangeSession::exchange_and_apply(bool do_avg) {
  if (plan_ == nullptr) {
    return SUCCESS;
  }
#ifdef USE_MPI
  if (!recv_reqs_.empty() && !recvs_started_) {
    MPI_Startall(static_cast<int>(recv_reqs_.size()), recv_reqs_.data());
    recvs_started_ = true;
  }
  if (has_sends_) {
    const int nfaces = static_cast<int>(plan_->send_faces.size());
    Real *send_base = h_send_;
#ifdef _OPENMP
#pragma omp parallel for if (nfaces >= 2 && plan_->total_send_elems >= 4096u) schedule(dynamic, 1)
#endif
    for (int fi = 0; fi < nfaces; ++fi) {
      const PotFacePackDesc &fd = plan_->send_faces[static_cast<std::size_t>(fi)];
      if (fd.d_src == nullptr) {
        continue;
      }
      Real *dst = send_base + fd.buf_off;
      const std::size_t row_bytes = static_cast<std::size_t>(fd.d0) * sizeof(Real);
      std::size_t out_off = 0;
      for (int k = 0; k < fd.d2; ++k) {
        const std::size_t sk =
            static_cast<std::size_t>(k + fd.so2) * static_cast<std::size_t>(fd.odim1);
        for (int j = 0; j < fd.d1; ++j) {
          const std::size_t sidx =
              (sk + static_cast<std::size_t>(j + fd.so1)) * static_cast<std::size_t>(fd.odim0) +
              static_cast<std::size_t>(fd.so0);
          std::memcpy(dst + out_off, fd.d_src + sidx, row_bytes);
          out_off += static_cast<std::size_t>(fd.d0);
        }
      }
    }
    // Dispatch packed payloads over /dev/shm P2P and persistent MPI_Send_init requests.
    if (!shm_sends_.empty()) {
      auto &shm = enzo::mpi::NodeShmP2PChannel::get(enzo::mpi::ShmP2PChannelId::kPotential);
      for (const auto &ss : shm_sends_) {
        shm.send_bytes(ss.peer, send_base + ss.elem_offset, ss.elem_count * sizeof(Real));
      }
    }
    if (!send_reqs_.empty()) {
      MPI_Startall(static_cast<int>(send_reqs_.size()), send_reqs_.data());
    }
  }
  if (!plan_->local_dests.empty()) {
    apply_pot_dests_host(plan_->local_dests, plan_->local_overlaps, do_avg);
  }
  // Complete receives first so inbound shell application overlaps outbound send drain.
  if (!shm_recvs_.empty()) {
    auto &shm = enzo::mpi::NodeShmP2PChannel::get(enzo::mpi::ShmP2PChannelId::kPotential);
    shm.wait_and_copy_recvs(shm_recvs_, h_recv_);
  }
  if (!recv_reqs_.empty()) {
    MPI_Waitall(static_cast<int>(recv_reqs_.size()), recv_reqs_.data(), MPI_STATUSES_IGNORE);
    recvs_started_ = false;
  }
  if (has_recvs_ && !plan_->recv_dests.empty()) {
    apply_pot_dests_host(plan_->recv_dests, plan_->recv_overlaps, do_avg, h_recv_,
                         &plan_->recv_ov_buf_off);
  }
  if (!send_reqs_.empty()) {
    MPI_Waitall(static_cast<int>(send_reqs_.size()), send_reqs_.data(), MPI_STATUSES_IGNORE);
  }
#else
  if (!plan_->local_dests.empty()) {
    apply_pot_dests_host(plan_->local_dests, plan_->local_overlaps, do_avg);
  }
#endif
  return SUCCESS;
}

}  // namespace enzo::grav

// Invalidates all cached per-level host/GPU potential exchange plans (invoked by grid::~grid()).
void InvalidateCachedHostPotentialPlans() noexcept {
  for (int m = 0; m < 2; ++m) {
    for (auto &entry : enzo::grav::g_cached_pot_plans[m]) {
      entry.valid = false;
    }
  }
}

// Invalidates cached host/GPU potential exchange plan for `level` (invoked by grid::~grid()).
void InvalidateCachedHostPotentialPlan(int level) noexcept {
  if (level >= 0 && level < MAX_DEPTH_OF_HIERARCHY) {
    enzo::grav::g_cached_pot_plans[0][level].valid = false;
    enzo::grav::g_cached_pot_plans[1][level].valid = false;
  }
}
