/***********************************************************************
/
/  GRID CLASS (COPY OVERLAPPING OVERLAPPING POTENTIAL FIELD)
/
/  written by: Greg Bryan
/  date:       January, 1998
/  modified1:
/
/  PURPOSE:
/
/  RETURNS: FAIL or SUCCESS
/
************************************************************************/

// This routine copies zones which overlap from the grid in the argument
//   to the current grid.  We use only the active region of the OtherGrid,
//   but copy into the entire region (including boundaries) of this grid.
//
// The input argument EdgeOffset is the amount the corner of this grid is
//   considered to have moved for grid comparison and copying purposes.
//   See Grid_CheckForOverlappingZones for more details.

#ifdef USE_MPI
#include "mpi.h"
#endif /* USE_MPI */

#include <stdio.h>
#include <math.h>
#include <cstdint>
#include <cstring>
#include <map>
#include <optional>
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
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "FastSiblingLocator.h"
#include "Hierarchy.h"
#include "TopGridData.h"
#include "communication.h"
#include "mpi/EnzoMpiExchange.h"
#include "mpi/EnzoMpiNeighborhood.h"

int CopyPotentialFieldAverage = 0;

namespace {

using enzo::grav::PotDestDesc;
using enzo::grav::PotOverlapDesc;

struct PotBatchState {
  bool recording = false;
  std::unordered_map<grid *, std::size_t> dest_index;
  std::vector<PotDestDesc> dest_descs;
  std::vector<std::vector<PotOverlapDesc>> overlaps_by_dest;
};

PotBatchState &pot_batch_state() {
  static PotBatchState st;
  return st;
}

bool compute_potential_overlap_box(grid *dst, grid *src, const FLOAT EdgeOffset[MAX_DIMENSION],
                                   bool only_boundary, int Start[MAX_DIMENSION],
                                   int Dim[MAX_DIMENSION], int StartOther[MAX_DIMENSION],
                                   int OtherDim[MAX_DIMENSION]) {
  const int rank = dst->GetGridRank();
  FLOAT GridLeft[MAX_DIMENSION], GridRight[MAX_DIMENSION];
  FLOAT OtherGridLeft[MAX_DIMENSION], OtherGridRight[MAX_DIMENSION];
  const FLOAT dst_dx = dst->ReturnGravitatingMassFieldCellSize();
  const FLOAT src_dx = src->ReturnGravitatingMassFieldCellSize();
  for (int dim = 0; dim < rank; ++dim) {
    GridLeft[dim] = dst->ReturnGravitatingMassFieldLeftEdge(dim) + EdgeOffset[dim];
    GridRight[dim] = GridLeft[dim] + dst->ReturnGravitatingMassFieldDimension(dim) * dst_dx;
    if (only_boundary) {
      OtherGridLeft[dim] = src->ReturnGravitatingMassFieldLeftEdge(dim) + src_dx;
      OtherGridRight[dim] = src->ReturnGravitatingMassFieldLeftEdge(dim) +
                            (src->ReturnGravitatingMassFieldDimension(dim) - 1) * src_dx;
    } else {
      OtherGridLeft[dim] = src->GetGridLeftEdge(dim);
      OtherGridRight[dim] = src->GetGridRightEdge(dim);
    }
    if (GridLeft[dim] >= OtherGridRight[dim] || GridRight[dim] <= OtherGridLeft[dim]) {
      return false;
    }
  }
  for (int dim = 0; dim < MAX_DIMENSION; ++dim) {
    Start[dim] = 0;
    Dim[dim] = 1;
    StartOther[dim] = 0;
    OtherDim[dim] = 1;
  }
  for (int dim = 0; dim < rank; ++dim) {
    if (dst->GetGridDimension(dim) > 1) {
      const FLOAT Left = enzo::max(GridLeft[dim], OtherGridLeft[dim]);
      const FLOAT Right = enzo::min(GridRight[dim], OtherGridRight[dim]);
      const FLOAT cw = dst->GetCellWidth(dim, 0);
      Start[dim] = enzo::nint((Left - GridLeft[dim]) / cw);
      const int End = enzo::nint((Right - GridLeft[dim]) / cw) - 1;
      if (End - Start[dim] < 0) {
        return false;
      }
      Dim[dim] = End - Start[dim] + 1;
      StartOther[dim] = enzo::nint((Left - src->ReturnGravitatingMassFieldLeftEdge(dim)) / cw);
      OtherDim[dim] = src->ReturnGravitatingMassFieldDimension(dim);
    }
  }
  return true;
}

void finalize_pot_dests(std::unordered_map<grid *, std::size_t> &dest_index,
                        std::vector<PotDestDesc> &dest_descs,
                        std::vector<std::vector<PotOverlapDesc>> &overlaps_by_dest,
                        std::vector<PotDestDesc> &out_dests,
                        std::vector<PotOverlapDesc> &out_overlaps, int &out_max_n_shell,
                        std::vector<std::size_t> *src_ov_buf_off = nullptr,
                        std::vector<std::size_t> *out_ov_buf_off = nullptr) {
  out_dests.clear();
  out_overlaps.clear();
  if (out_ov_buf_off != nullptr) {
    out_ov_buf_off->clear();
  }
  out_max_n_shell = 0;
  out_dests.reserve(dest_descs.size());
  std::size_t flat_in = 0;
  std::vector<std::size_t> ov_base(dest_descs.size(), 0);
  if (src_ov_buf_off != nullptr) {
    for (std::size_t d = 0; d < dest_descs.size(); ++d) {
      ov_base[d] = flat_in;
      flat_in += overlaps_by_dest[d].size();
    }
  }
  for (std::size_t d = 0; d < dest_descs.size(); ++d) {
    const auto &ovs = overlaps_by_dest[d];
    if (ovs.empty()) {
      continue;
    }
    PotDestDesc dd = dest_descs[d];
    if (dd.d_dst == nullptr || dd.gdim0 < 2 || dd.gdim1 < 2 || dd.gdim2 < 2) {
      continue;
    }
    dd.n_shell = 2 * dd.gdim0 * dd.gdim1 + 2 * dd.gdim0 * (dd.gdim2 - 2) +
                 2 * (dd.gdim1 - 2) * (dd.gdim2 - 2);
    dd.ov_off = static_cast<int>(out_overlaps.size());
    dd.ov_cnt = static_cast<int>(ovs.size());
    for (std::size_t oi = 0; oi < ovs.size(); ++oi) {
      out_overlaps.push_back(ovs[oi]);
      if (src_ov_buf_off != nullptr && out_ov_buf_off != nullptr) {
        out_ov_buf_off->push_back((*src_ov_buf_off)[ov_base[d] + oi]);
      }
    }
    if (dd.n_shell > out_max_n_shell) {
      out_max_n_shell = dd.n_shell;
    }
    out_dests.push_back(dd);
  }
  dest_index.clear();
  dest_descs.clear();
  overlaps_by_dest.clear();
}

}  // namespace

namespace enzo::grav {

void ExtractCopyPotentialBatch(std::vector<PotDestDesc> &out_dests,
                               std::vector<PotOverlapDesc> &out_overlaps, int &out_max_n_shell) {
  out_dests.clear();
  out_overlaps.clear();
  out_max_n_shell = 0;

  PotBatchState &st = pot_batch_state();
  const bool was_recording = st.recording;
  st.recording = false;
  if (!was_recording || st.dest_descs.empty()) {
    st.dest_index.clear();
    st.dest_descs.clear();
    st.overlaps_by_dest.clear();
    return;
  }
  finalize_pot_dests(st.dest_index, st.dest_descs, st.overlaps_by_dest, out_dests, out_overlaps,
                     out_max_n_shell);
}

int ApplyPotentialBatchDevice(const PotDestDesc *h_dests, int ndest,
                              const PotOverlapDesc *h_overlaps, int noverlaps, int max_n_shell,
                              bool override_do_avg, bool do_avg_override) {
  if (ndest <= 0 || noverlaps <= 0 || max_n_shell <= 0) {
    return SUCCESS;
  }
  const std::size_t nd = static_cast<std::size_t>(ndest);
  const auto h_toffs = enzo::batch::build_tile_offsets(
      nd, [&](std::size_t d) { return static_cast<std::int64_t>(h_dests[d].n_shell); }, 256);
  if (h_toffs.back() <= 0) {
    return SUCCESS;
  }

  enzo::staging::StagingPack pack;
  const auto s_d = pack.reserve<PotDestDesc>(nd);
  const auto s_o = pack.reserve<PotOverlapDesc>(static_cast<std::size_t>(noverlaps));
  const auto s_t = pack.reserve<std::int32_t>(h_toffs);
  pack.allocate();
  pack.copy_in(s_d, h_dests, nd);
  pack.copy_in(s_o, h_overlaps, static_cast<std::size_t>(noverlaps));
  pack.copy_in(s_t, h_toffs);
  pack.upload(0, enzo::target::FieldGroupIndex::kCount);

  const PotDestDesc *d_dests = pack.device_ptr(s_d);
  const PotOverlapDesc *d_overlaps = pack.device_ptr(s_o);
  const std::int32_t *d_toffs = pack.device_ptr(s_t);

  enzo::batch::for_each_tile_offsets_batch<256>(
      d_toffs, nd, h_toffs.back(), [=](std::int32_t d, std::int32_t idx) {
        const PotDestDesc &dd = d_dests[d];
        if (idx >= dd.n_shell) {
          return;
        }
        enzo::grav::apply_pot_boundary_shell_cell(dd, d_overlaps, idx, override_do_avg,
                                                  do_avg_override);
      });

  return SUCCESS;
}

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
};

LevelPotentialExchangePlan::~LevelPotentialExchangePlan() {
  delete dev_cache;
  dev_cache = nullptr;
}

void LevelPotentialExchangePlan::clear() {
  delete dev_cache;
  dev_cache = nullptr;
  global_xrank_overlaps = 0;
  local_dests.clear();
  local_dest_grids.clear();
  local_overlaps.clear();
  max_local_shell = 0;
  send_spans.clear();
  send_faces.clear();
  total_send_elems = 0;
  recv_spans.clear();
  recv_dests.clear();
  recv_dest_grids.clear();
  recv_overlaps.clear();
  recv_ov_buf_off.clear();
  max_recv_shell = 0;
  total_recv_elems = 0;
}

void BuildLevelPotentialExchangePlan(HierarchyEntry *Grids[], int NumberOfGrids,
                                     SiblingGridList *SiblingList, TopGridData *MetaData,
                                     LevelPotentialExchangePlan &plan, bool use_gpu) {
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

  // Direct g1-indexed local overlaps (zero std::unordered_map hashing).
  static std::vector<std::vector<PotOverlapDesc>> loc_ovs_by_g1;
  if (static_cast<int>(loc_ovs_by_g1.size()) < NumberOfGrids) {
    loc_ovs_by_g1.resize(static_cast<std::size_t>(NumberOfGrids));
  }
  for (int g1 = 0; g1 < NumberOfGrids; ++g1) {
    loc_ovs_by_g1[static_cast<std::size_t>(g1)].clear();
  }

  const bool fast_peer_bins = (nranks <= 64);
  static std::vector<std::vector<std::vector<RawRemoteFace>>> thr_send_bins;
  static std::vector<std::vector<std::vector<RawRemoteFace>>> thr_recv_bins;
  std::map<int, std::vector<RawRemoteFace>> send_by_peer_map;
  std::map<int, std::vector<RawRemoteFace>> recv_by_peer_map;

  if (fast_peer_bins) {
    if (static_cast<int>(thr_send_bins.size()) < nthr) {
      thr_send_bins.resize(static_cast<std::size_t>(nthr));
      thr_recv_bins.resize(static_cast<std::size_t>(nthr));
    }
    for (int t = 0; t < nthr; ++t) {
      auto &sb = thr_send_bins[static_cast<std::size_t>(t)];
      auto &rb = thr_recv_bins[static_cast<std::size_t>(t)];
      if (static_cast<int>(sb.size()) < nranks) {
        sb.resize(static_cast<std::size_t>(nranks));
        rb.resize(static_cast<std::size_t>(nranks));
      }
      for (int p = 0; p < nranks; ++p) {
        sb[static_cast<std::size_t>(p)].clear();
        rb[static_cast<std::size_t>(p)].clear();
      }
    }
  }

  int local_recv_xrank_overlaps = 0;
  const bool run_par = (fast_peer_bins && nthr > 1);
#ifdef _OPENMP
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
    const int nsib = SiblingList[g1].NumberOfSiblings;

    auto process_src = [&](grid *src) {
      const int src_proc = src->ReturnProcessorNumber();
      if (dst_proc != MyProcessorNumber && src_proc != MyProcessorNumber) {
        return;
      }
      enzo::geo::enumerate_periodic_images_3d(
          3, cle_lo, cle_hi, MetaData->LeftFaceBoundaryCondition,
          MetaData->RightFaceBoundaryCondition, DomainLeftEdge, DomainRightEdge,
          /*include_zero_shift=*/true, [&](const FLOAT EdgeOffset[MAX_DIMENSION]) {
            int Start[MAX_DIMENSION], Dim[MAX_DIMENSION], StartOther[MAX_DIMENSION],
                OtherDim[MAX_DIMENSION];
            if (!compute_potential_overlap_box(dst, src, EdgeOffset, /*only_boundary=*/true, Start,
                                               Dim, StartOther, OtherDim)) {
              return;
            }
            if (dst_proc != src_proc) {
              // Slice the 3D overlap volume into up to 6 strictly disjoint 1-cell-thick
              // faces touching dst's outer boundary shell (matching apply_pot_boundary_shell_cell),
              // cutting cross-rank PCIe/MPI traffic by ~6-12x with zero double-averaging on edges.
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
                  const RawRemoteFace rf{dst_proc, g1,   dst,  src,   fs0,         fs1,
                                         fs2,      fd0,  fd1,  fd2,   fso0,        fso1,
                                         fso2,     OtherDim[0], OtherDim[1], felems};
                  if (fast_peer_bins) {
                    thr_send_bins[static_cast<std::size_t>(tid)][static_cast<std::size_t>(dst_proc)]
                        .push_back(rf);
                  } else {
                    send_by_peer_map[dst_proc].push_back(rf);
                  }
                } else if (dst_local) {
                  ++local_recv_xrank_overlaps;
                  const RawRemoteFace rf{src_proc, g1,   dst,  src,   fs0,         fs1,
                                         fs2,      fd0,  fd1,  fd2,   fso0,        fso1,
                                         fso2,     OtherDim[0], OtherDim[1], felems};
                  if (fast_peer_bins) {
                    thr_recv_bins[static_cast<std::size_t>(tid)][static_cast<std::size_t>(src_proc)]
                        .push_back(rf);
                  } else {
                    recv_by_peer_map[src_proc].push_back(rf);
                  }
                }
              };
              // Z faces (full X x Y)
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
                // Y faces (full X x interior Z)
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
                  // X faces (interior Y x interior Z)
                  if (Start[0] == 0) {
                    emit_face_slice(0, j_lo, k_lo, 1, dj, dk);
                  }
                  if (Start[0] + Dim[0] == gd0 && !(Start[0] == 0 && Dim[0] == 1)) {
                    emit_face_slice(gd0 - 1, j_lo, k_lo, 1, dj, dk);
                  }
                }
              }
            } else if (dst_local) {
              Real *d_src = get_pot_ptr(src);
              if (d_src == nullptr || d_dst == nullptr) {
                return;
              }
              int fmask = 0;
              if (Start[2] == 0) fmask |= 1;
              if (Start[2] + Dim[2] == gd2) fmask |= 2;
              if (Start[1] == 0) fmask |= 4;
              if (Start[1] + Dim[1] == gd1) fmask |= 8;
              if (Start[0] == 0) fmask |= 16;
              if (Start[0] + Dim[0] == gd0) fmask |= 32;
              if (fmask == 0) {
                return;
              }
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
            }
          });
    };

    for (int s2 = 0; s2 < nsib; ++s2) {
      process_src(SiblingList[g1].GridList[s2]);
    }
    process_src(dst);
  }

#ifdef USE_MPI
  if (use_gpu && NumberOfProcessors > 1) {
    MPI_Allreduce(&local_recv_xrank_overlaps, &plan.global_xrank_overlaps, 1, enzo::mpi_type<int>(),
                  MPI_SUM, MPI_COMM_WORLD);
  } else {
    plan.global_xrank_overlaps = local_recv_xrank_overlaps;
  }
#else
  plan.global_xrank_overlaps = local_recv_xrank_overlaps;
#endif

  // Finalize local_dests & local_overlaps directly from g1-indexed buckets (zero hashing).
  std::size_t tot_loc_dests = 0;
  std::size_t tot_loc_ovs = 0;
  for (int g1 = 0; g1 < NumberOfGrids; ++g1) {
    const std::size_t c = loc_ovs_by_g1[static_cast<std::size_t>(g1)].size();
    if (c > 0) {
      ++tot_loc_dests;
      tot_loc_ovs += c;
    }
  }
  plan.local_dests.reserve(tot_loc_dests);
  plan.local_dest_grids.reserve(tot_loc_dests);
  plan.local_overlaps.reserve(tot_loc_ovs);
  for (int g1 = 0; g1 < NumberOfGrids; ++g1) {
    const auto &ovs = loc_ovs_by_g1[static_cast<std::size_t>(g1)];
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
    dd.n_shell = 2 * gd0 * gd1 + 2 * gd0 * (gd2 - 2) + 2 * (gd1 - 2) * (gd2 - 2);
    dd.ov_off = static_cast<int>(plan.local_overlaps.size());
    dd.ov_cnt = static_cast<int>(ovs.size());
    plan.local_overlaps.insert(plan.local_overlaps.end(), ovs.begin(), ovs.end());
    if (dd.n_shell > plan.max_local_shell) {
      plan.max_local_shell = dd.n_shell;
    }
    plan.local_dests.push_back(dd);
    plan.local_dest_grids.push_back(dst);
  }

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

  // Group inbound overlaps per local destination grid using flat g1 slot table (zero hashing).
  std::vector<int> recv_slot_by_g1(static_cast<std::size_t>(NumberOfGrids), -1);
  std::vector<grid *> recv_grids_raw;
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
      recv_grids_raw.push_back(rf.dst);
      recv_dests_raw.push_back(dd);
      recv_ovs_raw.emplace_back();
      recv_offs_by_dest.emplace_back();
    }
    const PotDestDesc &rdd = recv_dests_raw[static_cast<std::size_t>(slot)];
    int fmask = 0;
    if (rf.s2 == 0) fmask |= 1;
    if (rf.s2 + rf.d2 == rdd.gdim2) fmask |= 2;
    if (rf.s1 == 0) fmask |= 4;
    if (rf.s1 + rf.d1 == rdd.gdim1) fmask |= 8;
    if (rf.s0 == 0) fmask |= 16;
    if (rf.s0 + rf.d0 == rdd.gdim0) fmask |= 32;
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

  plan.recv_dests.reserve(recv_dests_raw.size());
  plan.recv_dest_grids.reserve(recv_dests_raw.size());
  for (std::size_t d = 0; d < recv_dests_raw.size(); ++d) {
    const auto &ovs = recv_ovs_raw[d];
    PotDestDesc dd = recv_dests_raw[d];
    if (ovs.empty() || dd.d_dst == nullptr || dd.gdim0 < 2 || dd.gdim1 < 2 || dd.gdim2 < 2) {
      continue;
    }
    dd.n_shell = 2 * dd.gdim0 * dd.gdim1 + 2 * dd.gdim0 * (dd.gdim2 - 2) +
                 2 * (dd.gdim1 - 2) * (dd.gdim2 - 2);
    dd.ov_off = static_cast<int>(plan.recv_overlaps.size());
    dd.ov_cnt = static_cast<int>(ovs.size());
    plan.recv_overlaps.insert(plan.recv_overlaps.end(), ovs.begin(), ovs.end());
    plan.recv_ov_buf_off.insert(plan.recv_ov_buf_off.end(), recv_offs_by_dest[d].begin(),
                                recv_offs_by_dest[d].end());
    if (dd.n_shell > plan.max_recv_shell) {
      plan.max_recv_shell = dd.n_shell;
    }
    plan.recv_dests.push_back(dd);
    plan.recv_dest_grids.push_back(recv_grids_raw[d]);
  }
}

int ExchangeAndApplyPotentialFacesDevice(LevelPotentialExchangePlan &plan, bool do_avg,
                                         [[maybe_unused]] int level, [[maybe_unused]] Real *h_send,
                                         [[maybe_unused]] Real *d_send,
                                         [[maybe_unused]] Real *h_recv,
                                         [[maybe_unused]] Real *d_recv) {
#ifdef USE_MPI
  constexpr int kPotFaceTag = enzo::mpi::Tag::kPotentialFace;
  const MPI_Datatype mpi_real = enzo::mpi_type<Real>();
  const auto send_slab =
      enzo::mpi::SendRecvSlabPair<Real>::borrow(h_send, d_send, plan.total_send_elems, true);
  const auto recv_slab =
      enzo::mpi::SendRecvSlabPair<Real>::borrow(h_recv, d_recv, plan.total_recv_elems, true);
  Real *in_buf = recv_slab.device_ptr();

  // Lazily pack and upload ALL descriptor tables (send_faces, local_dests/overlaps,
  // recv_dests/overlaps) ONCE per LevelPotentialExchangePlan in a single H2D,
  // avoiding 3x StagingPack allocations/uploads on every PotentialIteration.
  if (plan.dev_cache == nullptr || plan.dev_cache->bound_d_recv != in_buf) {
    delete plan.dev_cache;
    plan.dev_cache = new LevelPotentialExchangePlan::DeviceCache();
    auto &c = *plan.dev_cache;
    c.bound_d_recv = in_buf;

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

    std::vector<std::int32_t> h_local_toffs;
    if (!plan.local_dests.empty() && !plan.local_overlaps.empty() && plan.max_local_shell > 0) {
      c.n_local_dests = plan.local_dests.size();
      h_local_toffs = enzo::batch::build_tile_offsets(
          c.n_local_dests,
          [&](std::size_t d) { return static_cast<std::int64_t>(plan.local_dests[d].n_shell); },
          256);
      c.local_tiles = h_local_toffs.empty() ? 0 : h_local_toffs.back();
    }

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

    const auto s_sf = c.pack.reserve<PotFacePackDesc>(c.send_tiles > 0 ? plan.send_faces.size() : 0);
    const auto s_st = c.pack.reserve<std::int32_t>(c.send_tiles > 0 ? h_send_toffs.size() : 0);
    const auto s_ld = c.pack.reserve<PotDestDesc>(c.local_tiles > 0 ? plan.local_dests.size() : 0);
    const auto s_lo =
        c.pack.reserve<PotOverlapDesc>(c.local_tiles > 0 ? plan.local_overlaps.size() : 0);
    const auto s_lt = c.pack.reserve<std::int32_t>(c.local_tiles > 0 ? h_local_toffs.size() : 0);
    const auto s_rd = c.pack.reserve<PotDestDesc>(c.recv_tiles > 0 ? plan.recv_dests.size() : 0);
    const auto s_ro =
        c.pack.reserve<PotOverlapDesc>(c.recv_tiles > 0 ? bound_recv_ovs.size() : 0);
    const auto s_rt = c.pack.reserve<std::int32_t>(c.recv_tiles > 0 ? h_recv_toffs.size() : 0);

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
    }
  }
  const auto &cache = *plan.dev_cache;

  std::vector<MPI_Request> requests;

  const bool use_direct_p2p = (NumberOfProcessors <= 4);
  if (use_direct_p2p) {
    requests.reserve(plan.send_spans.size() + plan.recv_spans.size());
    for (const auto &rs : plan.recv_spans) {
      std::size_t rem = rs.count;
      std::size_t off = rs.offset;
      while (rem > 0) {
        const std::size_t chunk = std::min(rem, enzo::mpi::kLargeChunkLimit);
        MPI_Request req = MPI_REQUEST_NULL;
        MPI_Irecv(recv_slab.mpi_ptr() + off, enzo::mpi_count(chunk), mpi_real, rs.peer, kPotFaceTag,
                  MPI_COMM_WORLD, &req);
        requests.push_back(req);
        off += chunk;
        rem -= chunk;
      }
    }
  }

  // 1) Pack all outbound boundary faces using cached descriptors + 1 D2H.
  if (cache.send_tiles > 0 && plan.total_send_elems > 0) {
    const PotFacePackDesc *d_faces = cache.d_send_faces;
    const std::int32_t *d_toffs = cache.d_send_toffs;
    Real *out_buf = send_slab.device_ptr();
    enzo::batch::for_each_tile_offsets_batch<256>(
        d_toffs, cache.n_send_faces, cache.send_tiles, [=](std::int32_t fi, std::int32_t idx) {
          const PotFacePackDesc fd = d_faces[fi];
          const int plane = fd.d0 * fd.d1;
          const int tot = plane * fd.d2;
          if (idx >= tot || fd.d_src == nullptr) {
            return;
          }
          const int k = idx / plane;
          const int rem = idx - k * plane;
          const int j = rem / fd.d0;
          const int i = rem - j * fd.d0;
          const std::size_t sidx =
              (static_cast<std::size_t>(k + fd.so2) * static_cast<std::size_t>(fd.odim1) +
               static_cast<std::size_t>(j + fd.so1)) *
                  static_cast<std::size_t>(fd.odim0) +
              static_cast<std::size_t>(i + fd.so0);
          out_buf[fd.buf_off + static_cast<std::size_t>(idx)] = fd.d_src[sidx];
        });
    send_slab.sync_d2h(level, enzo::target::FieldGroupIndex::kPotential);
  }

  // 2) Launch coalesced MPI exchange (direct P2P for small rank counts, neighborhood collective otherwise).
  if (use_direct_p2p) {
    for (const auto &ss : plan.send_spans) {
      std::size_t rem = ss.count;
      std::size_t off = ss.offset;
      while (rem > 0) {
        const std::size_t chunk = std::min(rem, enzo::mpi::kLargeChunkLimit);
        MPI_Request req = MPI_REQUEST_NULL;
        MPI_Isend(send_slab.mpi_ptr() + off, enzo::mpi_count(chunk), mpi_real, ss.peer, kPotFaceTag,
                  MPI_COMM_WORLD, &req);
        requests.push_back(req);
        off += chunk;
        rem -= chunk;
      }
    }
  } else {
    const enzo::mpi::NeighborhoodPlanKey nb_key{enzo::mpi::NeighborhoodSlot::kPotentialFace, level,
                                                1, 0};
    enzo::mpi::exchange_peer_spans_collective_async(nb_key, send_slab.mpi_ptr(), plan.send_spans,
                                                    recv_slab.mpi_ptr(), plan.recv_spans, mpi_real,
                                                    kPotFaceTag, MPI_COMM_WORLD, requests);
  }

  // 3) Overlap rank-local shell copies on GPU (using cached descriptors) while MPI is in flight.
  if (cache.local_tiles > 0) {
    const PotDestDesc *d_dests = cache.d_local_dests;
    const PotOverlapDesc *d_ovs = cache.d_local_ovs;
    const std::int32_t *d_toffs = cache.d_local_toffs;
    enzo::batch::for_each_tile_offsets_batch<256>(
        d_toffs, cache.n_local_dests, cache.local_tiles, [=](std::int32_t d, std::int32_t idx) {
          const PotDestDesc &dd = d_dests[d];
          if (idx >= dd.n_shell) {
            return;
          }
          enzo::grav::apply_pot_boundary_shell_cell(dd, d_ovs, idx, true, do_avg);
        });
    for (grid *dg : plan.local_dest_grids) {
      dg->MarkDeviceDirty(enzo::target::FieldGroupIndex::kPotential);
    }
  }

  // 4) Complete MPI super-buffer transfers.
  if (!requests.empty()) {
    MPI_Waitall(static_cast<int>(requests.size()), requests.data(), MPI_STATUSES_IGNORE);
  }

  // 5) 1 H2D + 1 cached-descriptor GPU scatter/average kernel for all inbound cross-rank faces.
  if (cache.recv_tiles > 0 && plan.total_recv_elems > 0) {
    recv_slab.sync_h2d(level, enzo::target::FieldGroupIndex::kPotential);
    const PotDestDesc *d_dests = cache.d_recv_dests;
    const PotOverlapDesc *d_ovs = cache.d_recv_ovs;
    const std::int32_t *d_toffs = cache.d_recv_toffs;
    enzo::batch::for_each_tile_offsets_batch<256>(
        d_toffs, cache.n_recv_dests, cache.recv_tiles, [=](std::int32_t d, std::int32_t idx) {
          const PotDestDesc &dd = d_dests[d];
          if (idx >= dd.n_shell) {
            return;
          }
          enzo::grav::apply_pot_boundary_shell_cell(dd, d_ovs, idx, true, do_avg);
        });
    for (grid *dg : plan.recv_dest_grids) {
      dg->MarkDeviceDirty(enzo::target::FieldGroupIndex::kPotential);
    }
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

void apply_pot_dests_host(const std::vector<PotDestDesc> &dests,
                          const std::vector<PotOverlapDesc> &overlaps, bool do_avg,
                          const Real *in_buf = nullptr,
                          const std::vector<std::size_t> *ov_buf_offs = nullptr) noexcept {
  const int ndest = static_cast<int>(dests.size());
  if (ndest <= 0) {
    return;
  }
#ifdef _OPENMP
#pragma omp parallel for if (ndest >= 2) schedule(dynamic, 1)
#endif
  for (int d = 0; d < ndest; ++d) {
    const PotDestDesc &dd = dests[static_cast<std::size_t>(d)];
    Real *__restrict__ dst = dd.d_dst;
    const int g0 = dd.gdim0;
    const int g1 = dd.gdim1;
    const int g2 = dd.gdim2;
    const int ov_end = dd.ov_off + dd.ov_cnt;
    for (int oi = dd.ov_off; oi < ov_end; ++oi) {
      const PotOverlapDesc &o = overlaps[static_cast<std::size_t>(oi)];
      const Real *__restrict__ src =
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
            Real *__restrict__ drow = dst + tidx;
            const Real *__restrict__ srow = src + oidx;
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
    requests.reserve(plan.send_spans.size() + plan.recv_spans.size());

    // Post receives immediately before packing so inbound transfers can match without delay.
    if (has_recvs) {
      for (const auto &rs : plan.recv_spans) {
        std::size_t rem = rs.count;
        std::size_t off = rs.offset;
        while (rem > 0) {
          const std::size_t chunk = std::min(rem, enzo::mpi::kLargeChunkLimit);
          MPI_Request req = MPI_REQUEST_NULL;
          MPI_Irecv(h_recv.data() + off, enzo::mpi_count(chunk), mpi_real, rs.peer, kPotFaceTag,
                    MPI_COMM_WORLD, &req);
          requests.push_back(req);
          off += chunk;
          rem -= chunk;
        }
      }
    }

    if (has_sends) {
      const int nfaces = static_cast<int>(plan.send_faces.size());
#ifdef _OPENMP
#pragma omp parallel for if (nfaces >= 2) schedule(dynamic, 1)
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

      for (const auto &ss : plan.send_spans) {
        std::size_t rem = ss.count;
        std::size_t off = ss.offset;
        while (rem > 0) {
          const std::size_t chunk = std::min(rem, enzo::mpi::kLargeChunkLimit);
          MPI_Request req = MPI_REQUEST_NULL;
          MPI_Isend(h_send.data() + off, enzo::mpi_count(chunk), mpi_real, ss.peer, kPotFaceTag,
                    MPI_COMM_WORLD, &req);
          requests.push_back(req);
          off += chunk;
          rem -= chunk;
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

}  // namespace enzo::grav

void grid::BeginCopyPotentialBatch() {
  PotBatchState &st = pot_batch_state();
  st.dest_index.clear();
  st.dest_descs.clear();
  st.overlaps_by_dest.clear();
  st.recording = enzo::target::gpu_active();
}

int grid::FlushCopyPotentialBatch() {
  std::vector<PotDestDesc> h_dests;
  std::vector<PotOverlapDesc> h_overlaps;
  int max_n_shell = 0;
  enzo::grav::ExtractCopyPotentialBatch(h_dests, h_overlaps, max_n_shell);
  return enzo::grav::ApplyPotentialBatchDevice(h_dests.data(), static_cast<int>(h_dests.size()),
                                               h_overlaps.data(),
                                               static_cast<int>(h_overlaps.size()), max_n_shell);
}

#ifdef USE_MPI
namespace {
// Out-of-line helper so Clang 19 OpenMP offload keeps GPU lambda ordinals stable.
void stage_copy_potential_receive(grid *self, grid *other_grid, FLOAT edge_offset[MAX_DIMENSION],
                                  int rank) {
  enzo::mpi::stage_grid_edge_offset_receive(
      self, other_grid, edge_offset, rank, 9, /*parallel_safe=*/true, /*g2_readonly=*/false,
      [](grid *s, grid *o, FLOAT eo[MAX_DIMENSION]) { return s->CopyPotentialField(o, eo); });
}
}  // namespace
#endif /* USE_MPI */

int grid::CopyPotentialField(grid *OtherGrid, FLOAT EdgeOffset[MAX_DIMENSION]) {
  /* Return if this doesn't involve us. */

  if (ProcessorNumber != MyProcessorNumber && OtherGrid->ProcessorNumber != MyProcessorNumber)
    return SUCCESS;

  /* declarations */

  int dim, OnlyBoundary = FALSE;

  /* Compute the left and right edges of this grid (including ghost zones). */
#ifdef UNUSED
  FLOAT AnyOffset = EdgeOffset[0] + EdgeOffset[1] + EdgeOffset[2];
#endif /* UNUSED */
  FLOAT GridLeft[MAX_DIMENSION], GridRight[MAX_DIMENSION];
  FLOAT OtherGridLeft[MAX_DIMENSION], OtherGridRight[MAX_DIMENSION];
  for (dim = 0; dim < GridRank; dim++) {
    GridLeft[dim] = GravitatingMassFieldLeftEdge[dim] + EdgeOffset[dim];
    GridRight[dim] =
        GridLeft[dim] + GravitatingMassFieldDimension[dim] * GravitatingMassFieldCellSize;
    if (CopyPotentialFieldAverage > 0) {
      OnlyBoundary = TRUE;
      OtherGridLeft[dim] =
          OtherGrid->GravitatingMassFieldLeftEdge[dim] + OtherGrid->GravitatingMassFieldCellSize;
      OtherGridRight[dim] = OtherGrid->GravitatingMassFieldLeftEdge[dim] +
                            (OtherGrid->GravitatingMassFieldDimension[dim] - 1) *
                                //	(OtherGrid->GravitatingMassFieldDimension[dim])*
                                OtherGrid->GravitatingMassFieldCellSize;
      //      OtherGridLeft[dim] = OtherGrid->CellLeftEdge[dim][0];
      //      OtherGridRight[dim] = OtherGrid->CellLeftEdge[dim][0] +
      //	OtherGrid->GridDimension[dim]*OtherGrid->CellWidth[dim][0];
    } else {
      OtherGridLeft[dim] = OtherGrid->GridLeftEdge[dim];
      OtherGridRight[dim] = OtherGrid->GridRightEdge[dim];
    }

    /* This little bit of logic makes sure that the outside edges of
       the cube get copied by modifying the OtherGrid edges.  Only do
       it if this is a periodic boundary copy in another dimension. */

#ifdef UNUSED
    if (fabs(AnyOffset) > 0 && EdgeOffset[dim] == 0) {
      if (enzo::nint((OtherGrid->GridLeftEdge[dim] - DomainLeftEdge[dim]) / CellWidth[dim][0]) == 0)
        OtherGridLeft[dim] = OtherGrid->CellLeftEdge[dim][0];
      FLOAT OtherGridRE = OtherGrid->CellLeftEdge[dim][0] +
                          OtherGrid->GridDimension[dim] * OtherGrid->CellWidth[dim][0];
      if (enzo::nint((OtherGridRE - DomainRightEdge[dim]) / CellWidth[dim][0]) == 0)
        OtherGridRight[dim] = OtherGridRE;
    }
#endif /* UNUSED */
  }

  /* Do a quick check to see if there is any overlap. */

  for (dim = 0; dim < GridRank; dim++)
    if (GridLeft[dim] >= OtherGridRight[dim] || GridRight[dim] <= OtherGridLeft[dim])
      return SUCCESS;

  /* There is some overlap, so copy overlapping region */

  FLOAT Left, Right;
  int Start[MAX_DIMENSION], End[MAX_DIMENSION];
  int StartOther[MAX_DIMENSION], Dim[MAX_DIMENSION];
  int OtherDim[MAX_DIMENSION];

  /* compute start and stop indicies of overlapping region for both this
     grid and the Other grid. */

  for (dim = 0; dim < MAX_DIMENSION; dim++) {
    Start[dim] = End[dim] = StartOther[dim] = 0;
    OtherDim[dim] = 1;
  }

  for (dim = 0; dim < GridRank; dim++)
    if (GridDimension[dim] > 1) {
      /* Compute left and right positions in problem space.
	 note: include buffer zones of this grid but not the other grid. */

      Left = enzo::max(GridLeft[dim], OtherGridLeft[dim]);
      Right = enzo::min(GridRight[dim], OtherGridRight[dim]);

      /* Convert this to index positions in this grid */

      Start[dim] = enzo::nint((Left - GridLeft[dim]) / CellWidth[dim][0]);
      End[dim] = enzo::nint((Right - GridLeft[dim]) / CellWidth[dim][0]) - 1;

      if (End[dim] - Start[dim] < 0)
        return SUCCESS;

      /* Compute index positions in the other grid */

      StartOther[dim] =
          enzo::nint((Left - OtherGrid->GravitatingMassFieldLeftEdge[dim]) / CellWidth[dim][0]);

      /* Copy dimensions into temporary space */

      OtherDim[dim] = OtherGrid->GravitatingMassFieldDimension[dim];
    }

  /* Calculate dimensions */

  for (dim = 0; dim < MAX_DIMENSION; dim++)
    Dim[dim] = End[dim] - Start[dim] + 1;

  /* If posting a receive, then record details of call. */

#ifdef USE_MPI
  if (CommunicationDirection == COMMUNICATION_POST_RECEIVE &&
      ProcessorNumber != OtherGrid->ProcessorNumber && MyProcessorNumber == ProcessorNumber) {
    stage_copy_potential_receive(this, OtherGrid, EdgeOffset, GridRank);
  }
#endif /* USE_MPI */

  /* Copy data from other processor if needed (modify OtherDim and
     StartOther to reflect the fact that we are only coping part of
     the grid. */

  if (ProcessorNumber != OtherGrid->ProcessorNumber) {
    OtherGrid->CommunicationSendRegion(OtherGrid, ProcessorNumber, POTENTIAL_FIELD, NEW_ONLY,
                                       StartOther, Dim);
    if (CommunicationDirection == COMMUNICATION_POST_RECEIVE ||
        CommunicationDirection == COMMUNICATION_SEND)
      return SUCCESS;
    for (dim = 0; dim < GridRank; dim++) {
      OtherDim[dim] = Dim[dim];
      StartOther[dim] = 0;
    }
  }

  /* Return if this is not our concern. */

  if (ProcessorNumber != MyProcessorNumber)
    return SUCCESS;

  /* Copy zones */

  if (enzo::target::gpu_active()) {
    this->RequireOnDevice(enzo::target::kPotential, enzo::target::AccessMode::kReadWrite);
    Real *d_dst = this->GetDevicePotentialField();
    Real *d_src = nullptr;
    std::optional<enzo::device_pool::ScopedStagingBuffer> remote_stage;
    if (ProcessorNumber == OtherGrid->ProcessorNumber) {
      OtherGrid->RequireOnDevice(enzo::target::kPotential, enzo::target::AccessMode::kReadOnly);
      d_src = OtherGrid->GetDevicePotentialField();
      PotBatchState &bst = pot_batch_state();
      if (bst.recording && OnlyBoundary == TRUE && GridRank == 3 &&
          GravitatingMassFieldDimension[0] >= 2 && GravitatingMassFieldDimension[1] >= 2 &&
          GravitatingMassFieldDimension[2] >= 2 && d_dst != nullptr && d_src != nullptr) {
        auto it = bst.dest_index.find(this);
        std::size_t slot = 0;
        if (it == bst.dest_index.end()) {
          slot = bst.dest_descs.size();
          bst.dest_index.emplace(this, slot);
          PotDestDesc dd{};
          dd.d_dst = d_dst;
          dd.gdim0 = GravitatingMassFieldDimension[0];
          dd.gdim1 = GravitatingMassFieldDimension[1];
          dd.gdim2 = GravitatingMassFieldDimension[2];
          bst.dest_descs.push_back(dd);
          bst.overlaps_by_dest.emplace_back();
        } else {
          slot = it->second;
        }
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
        ov.do_avg = (CopyPotentialFieldAverage == 2) ? 1 : 0;
        bst.overlaps_by_dest[slot].push_back(ov);
        return SUCCESS;
      }
    } else {
      const std::size_t tmp_bytes =
          static_cast<std::size_t>(OtherDim[0]) * OtherDim[1] * OtherDim[2] * sizeof(Real);
      if (enzo::target::unified_memory_compiled()) {
        d_src = OtherGrid->PotentialField;
      } else {
        remote_stage.emplace(tmp_bytes);
        std::memcpy(remote_stage->host(), OtherGrid->PotentialField, tmp_bytes);
        remote_stage->upload(tmp_bytes, 0, enzo::target::FieldGroupIndex::kPotential);
        d_src = reinterpret_cast<Real *>(remote_stage->device());
      }
    }
    const int d0 = Dim[0], d1 = Dim[1], d2 = Dim[2];
    const int s0 = Start[0], s1 = Start[1], s2 = Start[2];
    const int so0 = StartOther[0], so1 = StartOther[1], so2 = StartOther[2];
    const int gdim0 = GravitatingMassFieldDimension[0];
    const int gdim1 = GravitatingMassFieldDimension[1];
    const int gdim2 = GravitatingMassFieldDimension[2];
    const int odim0 = OtherDim[0], odim1 = OtherDim[1];
    const int rank = GridRank;
    const bool only_bnd = (OnlyBoundary == TRUE);
    const bool do_avg = (CopyPotentialFieldAverage == 2);
    const int plane = d0 * d1;
    const int total = plane * d2;
    enzo::exec::ExecPolicy pol;
    pol.allow_gpu = true;
    enzo::exec::parallel_for_1d(total, pol, [=](int idx) {
      const int k = idx / plane;
      const int rem = idx - k * plane;
      const int j = rem / d0;
      const int i = rem - j * d0;
      if (only_bnd) {
        const bool on_jk = (rank > 1 && (j + s1 == 0 || j + s1 == gdim1 - 1)) ||
                           (rank > 2 && (k + s2 == 0 || k + s2 == gdim2 - 1));
        if (!on_jk) {
          const bool on_x_left = (s0 == 0 && i == 0);
          const bool on_x_right = (s0 + d0 == gdim0 && i == d0 - 1);
          if (!on_x_left && !on_x_right)
            return;
        }
      }
      const std::size_t tidx =
          (static_cast<std::size_t>(k + s2) * gdim1 + static_cast<std::size_t>(j + s1)) * gdim0 +
          static_cast<std::size_t>(i + s0);
      const std::size_t oidx =
          (static_cast<std::size_t>(k + so2) * odim1 + static_cast<std::size_t>(j + so1)) * odim0 +
          static_cast<std::size_t>(i + so0);
      d_dst[tidx] = do_avg ? (Real(0.5) * (d_dst[tidx] + d_src[oidx])) : d_src[oidx];
    });
  } else {
    int i, j, k, thisindex, otherindex, OnBoundary;
    for (k = 0; k < Dim[2]; k++)
      for (j = 0; j < Dim[1]; j++) {
        thisindex = ((k + Start[2]) * GravitatingMassFieldDimension[1] + (j + Start[1])) *
                        GravitatingMassFieldDimension[0] +
                    Start[0];
        otherindex = (0 + StartOther[0]) + (j + StartOther[1]) * OtherDim[0] +
                     (k + StartOther[2]) * OtherDim[0] * OtherDim[1];

        /* Determine if we are on the j or k boundary. */

        OnBoundary = FALSE;
        if (GridRank > 1 &&
            (j + Start[1] == 0 || j + Start[1] == GravitatingMassFieldDimension[1] - 1))
          OnBoundary = TRUE;
        if (GridRank > 2 &&
            (k + Start[2] == 0 || k + Start[2] == GravitatingMassFieldDimension[2] - 1))
          OnBoundary = TRUE;

        if (OnlyBoundary == TRUE && OnBoundary == FALSE) {
          /* Only copy the endpoints. */

          if (CopyPotentialFieldAverage == 2) {
            if (Start[0] == 0)
              PotentialField[thisindex] =
                  0.5 * (PotentialField[thisindex] + OtherGrid->PotentialField[otherindex]);
            if (Start[0] + Dim[0] == GravitatingMassFieldDimension[0])
              PotentialField[thisindex + Dim[0] - 1] =
                  0.5 * (PotentialField[thisindex + Dim[0] - 1] +
                         OtherGrid->PotentialField[otherindex + Dim[0] - 1]);
          } else {
            if (Start[0] == 0)
              PotentialField[thisindex] = OtherGrid->PotentialField[otherindex];
            if (Start[0] + Dim[0] == GravitatingMassFieldDimension[0])
              PotentialField[thisindex + Dim[0] - 1] =
                  OtherGrid->PotentialField[otherindex + Dim[0] - 1];
          }

        } else {
          /* Copy the whole line. */

          if (CopyPotentialFieldAverage == 2)
            for (i = 0; i < Dim[0]; i++, thisindex++, otherindex++)
              PotentialField[thisindex] =
                  0.5 * (PotentialField[thisindex] + OtherGrid->PotentialField[otherindex]);
          else
            for (i = 0; i < Dim[0]; i++, thisindex++, otherindex++)
              PotentialField[thisindex] = OtherGrid->PotentialField[otherindex];
        }
      }
  }

  /* Clean up if we have transfered data. */

  if (MyProcessorNumber != OtherGrid->ProcessorNumber)
    OtherGrid->DeleteAllFields();

  return SUCCESS;
}
