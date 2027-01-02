/***********************************************************************
/
/  COPY A SET OF REGIONS BETWEEN PROCESSORS (UNIFIED NON-BLOCKING TRANSPOSE)
/
/  written by: Greg Bryan
/  date:       January, 1998
/  modified:   Enzo 4.0 unified non-blocking MPI-3 transpose engine
/
/  PURPOSE:
/    Transposes distributed 3D FFT regions across processors for all
/    UnigridTranspose modes (0, 1, 2), supporting periodic and isolated
/    top-grid gravity layouts, pooled SendRecvSlab staging, local self-copy
/    overlap with in-flight non-blocking MPI transfers, and rank-symmetric
/    LRU plan caching with pre-MPI_Finalize communicator teardown.
/
************************************************************************/

#ifdef USE_MPI
#include <mpi.h>
#endif

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <utility>
#include <vector>

#include "EnzoTiming.h"
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "CommunicationUtilities.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "region.h"
#include "communication.h"
#include "Hierarchy.h"
#include "TopGridData.h"
#include "LevelHierarchy.h"
#include "mpi/EnzoMpi.h"
#include "mpi/EnzoMpiNeighborhood.h"

extern "C" void FORTRAN_NAME(copy3d)(Real *source, Real *dest, int *sdim1, int *sdim2, int *sdim3,
                                     int *ddim1, int *ddim2, int *ddim3, int *sstart1, int *sstart2,
                                     int *sstart3, int *dstart1, int *dstart2, int *dststart3);
extern "C" void FORTRAN_NAME(copy3dft)(Real *source, Real *dest, int *sdim1, int *sdim2, int *sdim3,
                                       int *ddim1, int *ddim2, int *ddim3, int *sstart1,
                                       int *sstart2, int *sstart3, int *dstart1, int *dstart2,
                                       int *dststart3);
extern "C" void FORTRAN_NAME(copy3drt)(Real *source, Real *dest, int *sdim1, int *sdim2, int *sdim3,
                                       int *ddim1, int *ddim2, int *ddim3, int *sstart1,
                                       int *sstart2, int *sstart3, int *dstart1, int *dstart2,
                                       int *dststart3);

namespace {

inline constexpr std::size_t kTransposePlanCacheCapacity = 16;

struct TransposeSlice {
  int from_idx = 0;
  int to_idx = 0;
  int overlap_dim[MAX_DIMENSION] = {0, 0, 0};
  int send_start[MAX_DIMENSION] = {0, 0, 0};
  int recv_start[MAX_DIMENSION] = {0, 0, 0};
  std::size_t elems = 0;
  std::size_t slab_offset = 0;
};

struct TransposeLayoutKey {
  int num_from = 0;
  int num_to = 0;
  int transpose_order = 0;
  int num_procs = 1;
  std::uint64_t fnv_hash = 0;
  std::vector<int> raw_meta;

  bool operator==(const TransposeLayoutKey &other) const noexcept {
    return num_from == other.num_from && num_to == other.num_to &&
           transpose_order == other.transpose_order && num_procs == other.num_procs &&
           fnv_hash == other.fnv_hash && raw_meta == other.raw_meta;
  }
};

struct TransposeAxisPlan {
  TransposeLayoutKey key;
  std::uint64_t last_use_tick = 0;

  std::vector<TransposeSlice> local_slices;
  std::size_t max_local_slice_elems = 0;
  std::size_t total_local_elems = 0;

  std::vector<TransposeSlice> send_slices;
  std::vector<TransposeSlice> recv_slices;

  std::vector<int> dst_peers;
  std::vector<std::size_t> send_counts;
  std::vector<std::size_t> send_displs;
  std::size_t total_send_elems = 0;

  std::vector<int> src_peers;
  std::vector<std::size_t> recv_counts;
  std::vector<std::size_t> recv_displs;
  std::size_t total_recv_elems = 0;

  enzo::mpi::NeighborhoodGraphPlan nb_graph;
};

/* Mix one 32-bit integer into a 64-bit FNV-1a hash in little-endian byte order
   to build rank-consistent transpose layout cache keys. */
inline std::uint64_t Fnv1aMixInt(std::uint64_t h, int v) noexcept {
  const auto u = static_cast<std::uint32_t>(v);
  for (int b = 0; b < 4; ++b) {
    const auto byte = static_cast<std::uint8_t>((u >> (8 * b)) & 0xFFu);
    h ^= static_cast<std::uint64_t>(byte);
    h *= 1099511628211ULL;
  }
  return h;
}

/* Serialize From/To region processor ownership, start indices, and dimensions
   along with transpose_order and num_procs into an exact + FNV-1a hashed cache
   key for the transpose plan LRU cache. */
TransposeLayoutKey MakeLayoutKey(const region *from_reg, int num_from, const region *to_reg,
                                 int num_to, int transpose_order, int num_procs) {
  TransposeLayoutKey key;
  key.num_from = num_from;
  key.num_to = num_to;
  key.transpose_order = transpose_order;
  key.num_procs = num_procs;

  const std::size_t meta_ints =
      static_cast<std::size_t>(1 + 2 * MAX_DIMENSION) *
      static_cast<std::size_t>(enzo::max(0, num_from) + enzo::max(0, num_to));
  key.raw_meta.reserve(meta_ints);

  std::uint64_t h = 14695981039346656037ULL;
  h = Fnv1aMixInt(h, num_from);
  h = Fnv1aMixInt(h, num_to);
  h = Fnv1aMixInt(h, transpose_order);
  h = Fnv1aMixInt(h, num_procs);

  auto append_regions = [&](const region *regs, int count) {
    for (int r = 0; r < count; ++r) {
      key.raw_meta.push_back(regs[r].Processor);
      h = Fnv1aMixInt(h, regs[r].Processor);
      for (int d = 0; d < MAX_DIMENSION; ++d) {
        key.raw_meta.push_back(regs[r].StartIndex[d]);
        key.raw_meta.push_back(regs[r].RegionDim[d]);
        h = Fnv1aMixInt(h, regs[r].StartIndex[d]);
        h = Fnv1aMixInt(h, regs[r].RegionDim[d]);
      }
    }
  };

  append_regions(from_reg, num_from);
  append_regions(to_reg, num_to);
  key.fnv_hash = h;
  return key;
}

/* Compute the 3D intersection between from_reg[j] and to_reg[i] in global index
   space, populating overlap dimensions and local send/recv start offsets.
   Returns false when the two regions do not overlap. */
bool ComputeOverlapSlice(const region *from_reg, int j, const region *to_reg, int i,
                         TransposeSlice &out) noexcept {
  out.from_idx = j;
  out.to_idx = i;
  std::size_t elems = 1;
  for (int dim = 0; dim < MAX_DIMENSION; ++dim) {
    const int left = enzo::max(from_reg[j].StartIndex[dim], to_reg[i].StartIndex[dim]);
    const int right = enzo::min(from_reg[j].StartIndex[dim] + from_reg[j].RegionDim[dim],
                                to_reg[i].StartIndex[dim] + to_reg[i].RegionDim[dim]) -
                      1;
    const int ext = right - left + 1;
    if (ext <= 0) {
      out.elems = 0;
      return false;
    }
    out.overlap_dim[dim] = ext;
    out.send_start[dim] = left - from_reg[j].StartIndex[dim];
    out.recv_start[dim] = left - to_reg[i].StartIndex[dim];
    elems *= static_cast<std::size_t>(ext);
  }
  out.elems = elems;
  out.slab_offset = 0;
  return elems > 0;
}

/* Build local self-copy slices and per-peer non-blocking MPI send/recv slice
   lists and CSR spans for one FromRegion -> ToRegion transpose geometry. */
void BuildTransposeAxisPlan(const region *from_reg, int num_from, const region *to_reg, int num_to,
                            int my_proc, int num_procs, TransposeLayoutKey &&key,
                            TransposeAxisPlan &plan) {
  plan = TransposeAxisPlan{};
  plan.key = std::move(key);

  const int nprocs = enzo::max(1, num_procs);
  std::vector<std::vector<TransposeSlice>> per_dst(static_cast<std::size_t>(nprocs));
  std::vector<std::vector<TransposeSlice>> per_src(static_cast<std::size_t>(nprocs));

  // Iterate strictly in ascending (j, i) order so sender packing and receiver
  // unpacking across every ordered (src_proc, dst_proc) pair match 1-to-1.
  for (int j = 0; j < num_from; ++j) {
    const int from_proc = (nprocs > 1) ? from_reg[j].Processor : 0;
    const bool i_am_sender = (nprocs <= 1) || (from_proc == my_proc);
    for (int i = 0; i < num_to; ++i) {
      const int to_proc = (nprocs > 1) ? to_reg[i].Processor : 0;
      const bool i_am_receiver = (nprocs <= 1) || (to_proc == my_proc);
      if (!i_am_sender && !i_am_receiver) {
        continue;
      }

      TransposeSlice slice;
      if (!ComputeOverlapSlice(from_reg, j, to_reg, i, slice)) {
        continue;
      }

      if (i_am_sender && i_am_receiver) {
        slice.slab_offset = plan.total_local_elems;
        plan.total_local_elems += slice.elems;
        plan.max_local_slice_elems = enzo::max(plan.max_local_slice_elems, slice.elems);
        plan.local_slices.push_back(slice);
      } else if (i_am_sender) {
        if (to_proc >= 0 && to_proc < nprocs) {
          per_dst[static_cast<std::size_t>(to_proc)].push_back(slice);
        }
      } else if (i_am_receiver) {
        if (from_proc >= 0 && from_proc < nprocs) {
          per_src[static_cast<std::size_t>(from_proc)].push_back(slice);
        }
      }
    }
  }

  /* Flatten per-destination buckets in ascending rank order into contiguous
     send_slices and CSR peer counts/displacements for MPI staging. */
  for (int p = 0; p < nprocs; ++p) {
    auto &slices = per_dst[static_cast<std::size_t>(p)];
    if (slices.empty()) {
      continue;
    }
    const std::size_t peer_disp = plan.total_send_elems;
    std::size_t peer_count = 0;
    for (TransposeSlice &s : slices) {
      s.slab_offset = plan.total_send_elems;
      plan.total_send_elems += s.elems;
      peer_count += s.elems;
      plan.send_slices.push_back(s);
    }
    plan.dst_peers.push_back(p);
    plan.send_counts.push_back(peer_count);
    plan.send_displs.push_back(peer_disp);
  }

  /* Flatten per-source buckets in ascending rank order so receiver unpacking
     matches sender packing 1-to-1 for every peer. */
  for (int p = 0; p < nprocs; ++p) {
    auto &slices = per_src[static_cast<std::size_t>(p)];
    if (slices.empty()) {
      continue;
    }
    const std::size_t peer_disp = plan.total_recv_elems;
    std::size_t peer_count = 0;
    for (TransposeSlice &s : slices) {
      s.slab_offset = plan.total_recv_elems;
      plan.total_recv_elems += s.elems;
      peer_count += s.elems;
      plan.recv_slices.push_back(s);
    }
    plan.src_peers.push_back(p);
    plan.recv_counts.push_back(peer_count);
    plan.recv_displs.push_back(peer_disp);
  }
}

struct TransposePlanCache {
  std::vector<TransposeAxisPlan> entries;
  std::uint64_t tick = 0;
  int cached_my_proc = -1;
  bool finalize_registered = false;
};

TransposePlanCache &GetPlanCache() noexcept {
  static TransposePlanCache cache;
  return cache;
}

/* Release cached MPI neighborhood graph communicators and clear plan cache
   entries; registered as a pre-MPI_Finalize teardown hook. */
void ResetTransposePlanCacheHook() noexcept {
  TransposePlanCache &cache = GetPlanCache();
  for (TransposeAxisPlan &entry : cache.entries) {
    entry.nb_graph.reset();
  }
  cache.entries.clear();
  cache.tick = 0;
  cache.cached_my_proc = -1;
}

/* Look up or build and LRU-cache the TransposeAxisPlan matching the global
   From/To region layout, resetting cached communicators if my_proc changes. */
TransposeAxisPlan &AcquireTransposePlan(const region *from_reg, int num_from, const region *to_reg,
                                        int num_to, int transpose_order, int my_proc,
                                        int num_procs) {
  TransposePlanCache &cache = GetPlanCache();
  if (!cache.finalize_registered) {
    enzo::mpi::register_finalize_callback(&ResetTransposePlanCacheHook);
    cache.finalize_registered = true;
  }
  if (cache.cached_my_proc != my_proc) {
    for (TransposeAxisPlan &entry : cache.entries) {
      entry.nb_graph.reset();
    }
    cache.entries.clear();
    cache.cached_my_proc = my_proc;
  }

  TransposeLayoutKey key =
      MakeLayoutKey(from_reg, num_from, to_reg, num_to, transpose_order, num_procs);
  const std::uint64_t now = ++cache.tick;

  for (TransposeAxisPlan &entry : cache.entries) {
    if (entry.key == key) {
      entry.last_use_tick = now;
      return entry;
    }
  }

  if (cache.entries.size() < kTransposePlanCacheCapacity) {
    cache.entries.emplace_back();
    TransposeAxisPlan &slot = cache.entries.back();
    BuildTransposeAxisPlan(from_reg, num_from, to_reg, num_to, my_proc, num_procs, std::move(key),
                           slot);
    slot.last_use_tick = now;
    return slot;
  }

  // Every rank issues identical CommunicationTranspose layout sequences, so
  // least-recently-used eviction selects the exact same slot index on all ranks.
  std::size_t victim = 0;
  for (std::size_t idx = 1; idx < cache.entries.size(); ++idx) {
    if (cache.entries[idx].last_use_tick < cache.entries[victim].last_use_tick) {
      victim = idx;
    }
  }
  cache.entries[victim].nb_graph.reset();
  BuildTransposeAxisPlan(from_reg, num_from, to_reg, num_to, my_proc, num_procs, std::move(key),
                         cache.entries[victim]);
  cache.entries[victim].last_use_tick = now;
  return cache.entries[victim];
}

inline std::size_t RegionVolume(const region &reg) noexcept {
  if (reg.RegionDim[0] <= 0 || reg.RegionDim[1] <= 0 || reg.RegionDim[2] <= 0) {
    return 0;
  }
  return static_cast<std::size_t>(reg.RegionDim[0]) * static_cast<std::size_t>(reg.RegionDim[1]) *
         static_cast<std::size_t>(reg.RegionDim[2]);
}

/* Pack a 3D overlap slice from src_reg.Data (zero-filling if null) into
   contiguous dst_buf, applying copy3drt axis rotation for TRANSPOSE_REVERSE. */
void PackTransposeSlice(const region &src_reg, const TransposeSlice &slice, Real *dst_buf,
                        int transpose_order) {
  if (slice.elems == 0) {
    return;
  }
  if (src_reg.Data == nullptr) {
    std::fill_n(dst_buf, slice.elems, static_cast<Real>(0));
    return;
  }
  int zero[3] = {0, 0, 0};
  int sdim[3] = {src_reg.RegionDim[0], src_reg.RegionDim[1], src_reg.RegionDim[2]};
  int ddim[3] = {slice.overlap_dim[0], slice.overlap_dim[1], slice.overlap_dim[2]};
  int dstart[3] = {slice.send_start[0], slice.send_start[1], slice.send_start[2]};
  if (transpose_order == TRANSPOSE_REVERSE) {
    FORTRAN_NAME(copy3drt)(src_reg.Data, dst_buf, &sdim[0], &sdim[1], &sdim[2], &ddim[0], &ddim[1],
                           &ddim[2], &zero[0], &zero[1], &zero[2], &dstart[0], &dstart[1],
                           &dstart[2]);
  } else {
    FORTRAN_NAME(copy3d)(src_reg.Data, dst_buf, &sdim[0], &sdim[1], &sdim[2], &ddim[0], &ddim[1],
                         &ddim[2], &zero[0], &zero[1], &zero[2], &dstart[0], &dstart[1],
                         &dstart[2]);
  }
}

/* Unpack a contiguous slice from src_buf into dst_reg.Data (allocating dst_reg
   on demand), applying copy3dft axis rotation for TRANSPOSE_FORWARD. */
void UnpackTransposeSlice(Real *src_buf, const TransposeSlice &slice, region &dst_reg,
                          int transpose_order) {
  if (slice.elems == 0) {
    return;
  }
  if (dst_reg.Data == nullptr) {
    const std::size_t vol = RegionVolume(dst_reg);
    if (vol == 0) {
      return;
    }
    dst_reg.Data = new Real[vol]();
  }
  int zero[3] = {0, 0, 0};
  int sdim[3] = {slice.overlap_dim[0], slice.overlap_dim[1], slice.overlap_dim[2]};
  int ddim[3] = {dst_reg.RegionDim[0], dst_reg.RegionDim[1], dst_reg.RegionDim[2]};
  int sstart[3] = {slice.recv_start[0], slice.recv_start[1], slice.recv_start[2]};
  if (transpose_order == TRANSPOSE_FORWARD) {
    FORTRAN_NAME(copy3dft)(src_buf, dst_reg.Data, &sdim[0], &sdim[1], &sdim[2], &ddim[0], &ddim[1],
                           &ddim[2], &sstart[0], &sstart[1], &sstart[2], &zero[0], &zero[1],
                           &zero[2]);
  } else {
    FORTRAN_NAME(copy3d)(src_buf, dst_reg.Data, &sdim[0], &sdim[1], &sdim[2], &ddim[0], &ddim[1],
                         &ddim[2], &sstart[0], &sstart[1], &sstart[2], &zero[0], &zero[1],
                         &zero[2]);
  }
}

}  // namespace

void CommunicationTransposeResetCache() noexcept {
  ResetTransposePlanCacheHook();
}

/*
 * CommunicationTranspose
 *
 * Purpose: Redistribute and optionally axis-permute (TRANSPOSE_FORWARD or
 * TRANSPOSE_REVERSE) a 3D distributed array between FromRegion and ToRegion
 * decompositions for top-grid FFT Poisson and turbulence solvers.
 *
 * Algorithm Steps:
 *   Step 1: Acquire or build the rank-symmetric cached TransposeAxisPlan.
 *   Step 2: Pack outbound MPI slices into a pooled SendRecvSlab and post
 *           non-blocking P2P or MPI-3 neighborhood graph transfers.
 *   Step 3: Zero-initialize owned ToRegion buffers (when non-aliased) and
 *           execute local self-transpose copies in overlap with MPI flight.
 *   Step 4: Wait on all MPI_Requests and unpack received peer slabs into
 *           ToRegion.
 *   Step 5: Release non-aliased FromRegion source buffers and increment
 *           First_Pass when using UnigridTranspose == 1.
 *
 * MPI / Memory Residency: Collective across ranks participating in FromRegion
 * and ToRegion; frees FromRegion[i].Data on completion (including aliased
 * FromRegion == ToRegion after staging local slices).
 */
int CommunicationTranspose(region *FromRegion, int NumberOfFromRegions, region *ToRegion,
                           int NumberOfToRegions, int TransposeOrder) {
  TIMER_START("CommunicationTranspose");

  if (UnigridTranspose < 0 || UnigridTranspose > 2) {
    ENZO_VFAIL("Invalid value for UnigridTranspose = {}", UnigridTranspose);
  }

#ifdef USE_MPI
  const int eff_procs = enzo::max(1, NumberOfProcessors);
  const int eff_my_proc = (eff_procs > 1) ? MyProcessorNumber : 0;
#else
  const int eff_procs = 1;
  const int eff_my_proc = 0;
#endif

  /* Step 1: Acquire or build the cached transpose plan for this layout. */
  TransposeAxisPlan &plan =
      AcquireTransposePlan(FromRegion, NumberOfFromRegions, ToRegion, NumberOfToRegions,
                           TransposeOrder, eff_my_proc, eff_procs);

  enzo::mpi::SendRecvSlab send_slab;
  enzo::mpi::SendRecvSlab recv_slab;

#ifdef USE_MPI
  /* Step 2: Pack send slabs and post non-blocking MPI-3/P2P transfers. */
  std::vector<MPI_Request> reqs;
  if (eff_procs > 1) {
    if (plan.total_send_elems > 0) {
      send_slab = enzo::mpi::SendRecvSlab::alloc_host(plan.total_send_elems * sizeof(Real));
      Real *send_ptr = send_slab.as<Real>();
      for (const TransposeSlice &slice : plan.send_slices) {
        PackTransposeSlice(FromRegion[slice.from_idx], slice, send_ptr + slice.slab_offset,
                           TransposeOrder);
      }
    }
    if (plan.total_recv_elems > 0) {
      recv_slab = enzo::mpi::SendRecvSlab::alloc_host(plan.total_recv_elems * sizeof(Real));
    }

#ifdef MPI_INSTRUMENTATION
    starttime = MPI_Wtime();
#endif

    if (UnigridTranspose == 1) {
      if (!plan.nb_graph.valid()) {
        plan.nb_graph.build(plan.src_peers, plan.dst_peers, MPI_COMM_WORLD, /*epoch=*/0,
                            /*geometric_counts=*/true);
      } else {
        plan.nb_graph.record_hit();
      }
      plan.nb_graph.exchange_async(send_slab.data(), plan.send_counts, plan.send_displs,
                                   recv_slab.data(), plan.recv_counts, plan.recv_displs,
                                   enzo::mpi_type<Real>(), MPI_TRANSPOSE_TAG, reqs);
    } else if (!plan.src_peers.empty() || !plan.dst_peers.empty()) {
      enzo::mpi::post_peer_spans_p2p_async(
          send_slab.data(), plan.dst_peers, plan.send_counts, plan.send_displs, recv_slab.data(),
          plan.src_peers, plan.recv_counts, plan.recv_displs, enzo::mpi_type<Real>(),
          MPI_TRANSPOSE_TAG, MPI_COMM_WORLD, reqs);
    }
  }
#endif

  /* Step 3: Zero non-aliased destinations and overlap local self-copies. */
  const bool aliased_regions = (FromRegion == ToRegion);
  if (!aliased_regions) {
    for (int j = 0; j < NumberOfToRegions; ++j) {
      if ((eff_procs <= 1 || ToRegion[j].Processor == eff_my_proc) && ToRegion[j].Data != nullptr) {
        const std::size_t vol = RegionVolume(ToRegion[j]);
        if (vol > 0) {
          std::fill_n(ToRegion[j].Data, vol, static_cast<Real>(0));
        }
      }
    }
  }

  /* Stage local slices via slab or per-slice scratch while MPI is in flight. */
  if (aliased_regions) {
    enzo::mpi::SendRecvSlab local_all;
    if (plan.total_local_elems > 0) {
      local_all = enzo::mpi::SendRecvSlab::alloc_host(plan.total_local_elems * sizeof(Real));
      Real *all_ptr = local_all.as<Real>();
      for (const TransposeSlice &slice : plan.local_slices) {
        PackTransposeSlice(FromRegion[slice.from_idx], slice, all_ptr + slice.slab_offset,
                           TransposeOrder);
      }
    }
    for (int i = 0; i < NumberOfFromRegions; ++i) {
      delete[] FromRegion[i].Data;
      FromRegion[i].Data = NULL;
    }
    if (plan.total_local_elems > 0) {
      Real *all_ptr = local_all.as<Real>();
      for (const TransposeSlice &slice : plan.local_slices) {
        UnpackTransposeSlice(all_ptr + slice.slab_offset, slice, ToRegion[slice.to_idx],
                             TransposeOrder);
      }
    }
  } else if (!plan.local_slices.empty()) {
    enzo::mpi::SendRecvSlab local_tmp =
        enzo::mpi::SendRecvSlab::alloc_host(plan.max_local_slice_elems * sizeof(Real));
    Real *tmp_ptr = local_tmp.as<Real>();
    for (const TransposeSlice &slice : plan.local_slices) {
      PackTransposeSlice(FromRegion[slice.from_idx], slice, tmp_ptr, TransposeOrder);
      UnpackTransposeSlice(tmp_ptr, slice, ToRegion[slice.to_idx], TransposeOrder);
    }
  }

#ifdef USE_MPI
  /* Step 4: Wait on non-blocking MPI transfers and unpack received slabs. */
  if (!reqs.empty()) {
    const int err = MPI_Waitall(static_cast<int>(reqs.size()), reqs.data(), MPI_STATUSES_IGNORE);
    if (err != MPI_SUCCESS) {
      ENZO_FAIL("CommunicationTranspose: MPI_Waitall failed.\n");
    }
  }
#ifdef MPI_INSTRUMENTATION
  if (eff_procs > 1) {
    endtime = MPI_Wtime();
    timer[14] += endtime - starttime;
    counter[14]++;
    CommunicationTime += endtime - starttime;
  }
#endif

  if (eff_procs > 1 && plan.total_recv_elems > 0) {
    Real *recv_ptr = recv_slab.as<Real>();
    for (const TransposeSlice &slice : plan.recv_slices) {
      UnpackTransposeSlice(recv_ptr + slice.slab_offset, slice, ToRegion[slice.to_idx],
                           TransposeOrder);
    }
  }
#endif

  /* Step 5: Release non-aliased FromRegion buffers and update pass count. */
  if (!aliased_regions) {
    for (int i = 0; i < NumberOfFromRegions; ++i) {
      delete[] FromRegion[i].Data;
      FromRegion[i].Data = NULL;
    }
  }

  if (UnigridTranspose == 1) {
    First_Pass++;
  }

  TIMER_STOP("CommunicationTranspose");
  return SUCCESS;
}
