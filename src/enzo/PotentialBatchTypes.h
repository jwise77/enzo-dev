/***********************************************************************
/
/  SHARED POTENTIAL HALO BATCH & PERSISTENT MULTIGRID TYPES
/
/  PURPOSE:
/    Single-source POD descriptors and outer-shell potential-copy
/    device helper shared by Grid_CopyPotentialField, Grid_SolveForPotential,
/    PrepareDensityField, and MultigridSolver.
/
************************************************************************/

#ifndef ENZO_POTENTIAL_BATCH_TYPES_H_
#define ENZO_POTENTIAL_BATCH_TYPES_H_

#if !defined(ENZO_GPU_GRAPH_DEVICE)
#include <cstddef>
#include <cstdint>
#include <vector>

#ifdef USE_MPI
#include <mpi.h>
#endif
#endif

#include "EnzoDeviceIntrinsics.h"
#include "EnzoHollowShell3D.h"
#include "EnzoTarget.h"
#if !defined(ENZO_GPU_GRAPH_DEVICE)
#include "macros_and_parameters.h"
#include "mpi/EnzoMpiNodeShmP2P.h"
#endif

struct HierarchyEntry;
struct SiblingGridList;
struct TopGridData;
class grid;

namespace enzo::grav {

struct PotFacePackDesc {
  const Real *d_src = nullptr;
  int odim0 = 1;
  int odim1 = 1;
  int so0 = 0;
  int so1 = 0;
  int so2 = 0;
  int d0 = 0;
  int d1 = 0;
  int d2 = 0;
  std::size_t buf_off = 0;
};

struct PotPeerSpan {
  int peer = 0;
  std::size_t offset = 0;
  std::size_t count = 0;
};

struct PotOverlapDesc {
  Real *d_src = nullptr;  // Non-const to avoid non-coherent ld.global.nc across in-kernel barriers.
  int s0 = 0;
  int s1 = 0;
  int s2 = 0;
  int d0 = 0;
  int d1 = 0;
  int d2 = 0;
  int so0 = 0;
  int so1 = 0;
  int so2 = 0;
  int odim0 = 1;
  int odim1 = 1;
  int do_avg = 0;
};

struct PotDestDesc {
  Real *d_dst = nullptr;
  int gdim0 = 1;
  int gdim1 = 1;
  int gdim2 = 1;
  int n_shell = 0;
  int ov_off = 0;
  int ov_cnt = 0;
};

#if !defined(ENZO_GPU_GRAPH_DEVICE)
struct LevelPotentialExchangePlan {
  struct DeviceCache;

  int global_xrank_overlaps = 0;
  std::uint64_t rebind_generation = 0;
  std::vector<PotDestDesc> local_dests;
  std::vector<grid *> local_dest_grids;
  std::vector<PotOverlapDesc> local_overlaps;
  std::vector<grid *> local_overlap_src_grids;
  int max_local_shell = 0;
  std::vector<PotPeerSpan> send_spans;
  std::vector<PotFacePackDesc> send_faces;
  std::vector<grid *> send_face_src_grids;
  std::size_t total_send_elems = 0;
  std::vector<PotPeerSpan> recv_spans;
  std::vector<PotDestDesc> recv_dests;
  std::vector<grid *> recv_dest_grids;
  std::vector<PotOverlapDesc> recv_overlaps;
  std::vector<std::size_t> recv_ov_buf_off;
  int max_recv_shell = 0;
  std::size_t total_recv_elems = 0;
  std::vector<std::uint8_t> cached_patch_ov;
  std::vector<int> local_dest_to_patch;
  std::vector<int> recv_dest_to_patch;
  std::uint64_t cached_patch_ov_gen = 0u;
  int cached_patch_ov_nloc = -1;
  const grid *cached_patch_ov_first = nullptr;
  const grid *cached_patch_ov_last = nullptr;
  DeviceCache *dev_cache = nullptr;
  Real *cached_d_send = nullptr;
  Real *cached_d_recv = nullptr;
  Real *cached_h_send = nullptr;
  Real *cached_h_recv = nullptr;
  std::size_t cached_d_send_bytes = 0;
  std::size_t cached_d_recv_bytes = 0;
  std::size_t cached_h_send_bytes = 0;
  std::size_t cached_h_recv_bytes = 0;

  LevelPotentialExchangePlan() = default;
  ~LevelPotentialExchangePlan();
  LevelPotentialExchangePlan(const LevelPotentialExchangePlan &) = delete;
  LevelPotentialExchangePlan &operator=(const LevelPotentialExchangePlan &) = delete;
  void ensure_transfer_slabs(bool need_host_send, bool need_host_recv, bool unified_mem);
  void release_transfer_slabs();
  void clear();
};

// Shared binding between multi-rank `try_launch_mg_hybrid_heavy_direct` and
// `ExchangeAndApplyPotentialFacesDevice` for per-patch boundary-change gating
// (`gate_active == true`) and collective Schwarz early-exit across MPI ranks.
struct MgMultiRankTrackBind {
  void *d_ctrl = nullptr;
  int *d_active = nullptr;
  int *d_shell_flags_zc = nullptr;
  int heavy_thresh = 524288;
  bool active = false;
  bool early_exit = false;
  bool any_heavy_changed = true;
};
#endif  // !defined(ENZO_GPU_GRAPH_DEVICE)

struct MGRhsScaleDesc {
  Real *gmf = nullptr;
  Real *rhs = nullptr;
  Real c = Real(0.0);
  int sz = 0;
};

ENZO_BEGIN_DECLARE_TARGET
using enzo::device::load_coherent;
using enzo::device::store_coherent;

// Decodes 1-cell-thick hollow boundary shell index `idx_in` of destination grid `dd` and
// copies or averages overlapping sibling/parent potential values from `d_overlaps` in code
// units. Uses L2-coherent loads/stores when `CoherentL2` is true (persistent GPU kernels).
template <bool CoherentL2 = false>
#if defined(__clang__) || defined(__GNUC__)
[[gnu::always_inline]] ENZO_HD
#else
ENZO_HD
#endif
    inline bool apply_pot_boundary_shell_cell(const PotDestDesc &dd,
                                              const PotOverlapDesc *d_overlaps, int idx_in,
                                              bool override_do_avg, bool do_avg_override) noexcept {
  const int g0 = static_cast<int>(dd.gdim0);
  const int g1 = static_cast<int>(dd.gdim1);
  const int g2 = static_cast<int>(dd.gdim2);
  int i = 0;
  int j = 0;
  int k = 0;
  int fbit = 0;
  enzo::shell3d::HollowShell3D::make_symmetric(g0, g1, g2, 1)
      .decode_with_face(idx_in, i, j, k, fbit);
  const std::size_t tidx =
      (static_cast<std::size_t>(k) * static_cast<std::size_t>(g1) + static_cast<std::size_t>(j)) *
          static_cast<std::size_t>(g0) +
      static_cast<std::size_t>(i);
  const Real orig_val = CoherentL2 ? load_coherent(&dd.d_dst[tidx]) : dd.d_dst[tidx];
  Real val = orig_val;
  bool touched = false;
  // Walk all overlapping source boxes in order, overwriting or averaging matching shell cells.
  const int ov_end = static_cast<int>(dd.ov_off + dd.ov_cnt);
  for (int ov = static_cast<int>(dd.ov_off); ov < ov_end; ++ov) {
    const PotOverlapDesc &o = d_overlaps[ov];
    const int fmask = static_cast<int>(o.do_avg) >> 1;
    if (fmask != 0 && (fmask & fbit) == 0) {
      continue;
    }
    const int s0 = static_cast<int>(o.s0);
    const int s1 = static_cast<int>(o.s1);
    const int s2 = static_cast<int>(o.s2);
    if (i >= s0 && i < s0 + static_cast<int>(o.d0) && j >= s1 && j < s1 + static_cast<int>(o.d1) &&
        k >= s2 && k < s2 + static_cast<int>(o.d2)) {
      const std::size_t oidx = (static_cast<std::size_t>(k - s2 + static_cast<int>(o.so2)) *
                                    static_cast<std::size_t>(o.odim1) +
                                static_cast<std::size_t>(j - s1 + static_cast<int>(o.so1))) *
                                   static_cast<std::size_t>(o.odim0) +
                               static_cast<std::size_t>(i - s0 + static_cast<int>(o.so0));
      const Real sval = CoherentL2 ? load_coherent(&o.d_src[oidx]) : o.d_src[oidx];
      const bool use_avg = override_do_avg ? do_avg_override : ((o.do_avg & 1) != 0);
      val = use_avg ? (Real(0.5) * (val + sval)) : sval;
      touched = true;
    }
  }
  if (touched && val != orig_val) {
    if constexpr (CoherentL2) {
      store_coherent(&dd.d_dst[tidx], val);
    } else {
      dd.d_dst[tidx] = val;
    }
    return true;
  }
  return false;
}
ENZO_END_DECLARE_TARGET

#if !defined(ENZO_GPU_GRAPH_DEVICE)
bool compute_potential_overlap_box(grid *dst, grid *src, const FLOAT EdgeOffset[MAX_DIMENSION],
                                   bool only_boundary, int Start[MAX_DIMENSION],
                                   int Dim[MAX_DIMENSION], int StartOther[MAX_DIMENSION],
                                   int OtherDim[MAX_DIMENSION]);

void finalize_pot_dests(std::vector<PotDestDesc> &dest_descs,
                        std::vector<std::vector<PotOverlapDesc>> &overlaps_by_dest,
                        std::vector<PotDestDesc> &out_dests,
                        std::vector<PotOverlapDesc> &out_overlaps, int &out_max_n_shell,
                        std::vector<std::size_t> *src_ov_buf_off = nullptr,
                        std::vector<std::size_t> *out_ov_buf_off = nullptr);

void ExtractCopyPotentialBatch(std::vector<PotDestDesc> &out_dests,
                               std::vector<PotOverlapDesc> &out_overlaps, int &out_max_n_shell);

int ApplyPotentialBatchDevice(const PotDestDesc *h_dests, int ndest,
                              const PotOverlapDesc *h_overlaps, int noverlaps, int max_n_shell,
                              bool override_do_avg = false, bool do_avg_override = false);

void BuildLevelPotentialExchangePlan(HierarchyEntry *Grids[], int NumberOfGrids,
                                     SiblingGridList *SiblingList, TopGridData *MetaData,
                                     LevelPotentialExchangePlan &plan, bool use_gpu = true);

LevelPotentialExchangePlan &GetCachedLevelPotentialExchangePlan(int level, HierarchyEntry *Grids[],
                                                                int NumberOfGrids,
                                                                SiblingGridList *SiblingList,
                                                                TopGridData *MetaData,
                                                                bool use_gpu);

std::uint64_t GetCachedLevelPotentialRebindGeneration(int level, bool use_gpu) noexcept;

LevelPotentialExchangePlan &GetCachedHostLevelPotentialExchangePlan(int level,
                                                                    HierarchyEntry *Grids[],
                                                                    int NumberOfGrids,
                                                                    SiblingGridList *SiblingList,
                                                                    TopGridData *MetaData);

int ExchangeAndApplyPotentialFacesDevice(LevelPotentialExchangePlan &plan, bool do_avg, int level,
                                         Real *h_send, Real *d_send, Real *h_recv, Real *d_recv,
                                         MgMultiRankTrackBind *mr_track = nullptr,
                                         int outer_it = 0);

int ExchangeAndApplyPotentialFacesHost(LevelPotentialExchangePlan &plan, bool do_avg, int level,
                                       std::vector<Real> &h_send, std::vector<Real> &h_recv);

// Persistent MPI_Recv_init / MPI_Send_init halo exchange session for host
// multi-iteration Poisson solves. Pre-posting receives before multigrid
// overlaps neighbor arrivals with V-cycles and avoids unexpected-message queues.
class HostPotentialExchangeSession {
 public:
  HostPotentialExchangeSession() = default;
  ~HostPotentialExchangeSession() noexcept;

  HostPotentialExchangeSession(const HostPotentialExchangeSession &) = delete;
  HostPotentialExchangeSession &operator=(const HostPotentialExchangeSession &) = delete;

  void init(LevelPotentialExchangePlan &plan, int level, Real *h_send, Real *h_recv);
  void init(LevelPotentialExchangePlan &plan, int level, std::vector<Real> &h_send,
            std::vector<Real> &h_recv);
  void start_receives();
  int exchange_and_apply(bool do_avg);
  void finalize() noexcept;

 private:
  LevelPotentialExchangePlan *plan_ = nullptr;
  Real *h_send_ = nullptr;
  Real *h_recv_ = nullptr;
  bool has_sends_ = false;
  bool has_recvs_ = false;
  bool recvs_started_ = false;
#ifdef USE_MPI
  std::vector<MPI_Request> recv_reqs_;
  std::vector<MPI_Request> send_reqs_;
  std::vector<enzo::mpi::ShmP2PRecvSpan> shm_recvs_;
  std::vector<enzo::mpi::ShmP2PRecvSpan> shm_sends_;
#endif
};

int QueryPersistentMultigridTeams() noexcept;

int MultigridSolverPersistentDevice(
    int num_patches, Real *const d_RHS_in[], Real *const d_Sol_in[],
    const int TopDims_in[][MAX_DIMENSION], const Real tol_in[], int max_iter, int num_pot_iters,
    const MGRhsScaleDesc *h_rhs_scales, const PotDestDesc *h_pot_dests, int num_pot_dests,
    const PotOverlapDesc *h_pot_overlaps, int num_pot_overlaps, int max_pot_shell,
    Real *out_norms = nullptr, Real *out_means = nullptr,
    int (*between_iters_cb)(void *, int) = nullptr, void *between_iters_ctx = nullptr,
    const std::uint8_t *h_patch_has_overlap = nullptr, bool skip_final_shell_copy = false,
    int cache_level = -1, MgMultiRankTrackBind *mr_track = nullptr);

int SolveForPotentialIterativeBatchFusedFinal(grid *Grids[], int NumberOfGrids, int level,
                                              FLOAT PotentialTime, int NumIterations,
                                              const PotDestDesc *pot_dests, int num_pot_dests,
                                              const PotOverlapDesc *pot_overlaps,
                                              int num_pot_overlaps, int max_pot_shell);

void RecordPreSolvedLevelPotential(int level, FLOAT eval_time, grid *const *grids, int num_grids);
void ClearPreSolvedLevelPotential(int level) noexcept;
bool ConsumePreSolvedLevelPotential(int level, grid *const *grids, int num_grids);

int SolveForPotentialIterativeBatchWithExchange(grid *Grids[], int NumberOfGrids, int level,
                                                FLOAT PotentialTime, int NumIterations,
                                                int (*between_iters_cb)(void *, int),
                                                void *between_iters_ctx,
                                                const std::uint8_t *h_patch_has_overlap,
                                                MgMultiRankTrackBind *mr_track = nullptr,
                                                bool skip_final_shell_copy = false);
#endif  // !defined(ENZO_GPU_GRAPH_DEVICE)

}  // namespace enzo::grav

#endif  // ENZO_POTENTIAL_BATCH_TYPES_H_
