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

#include <cstddef>
#include <cstdint>
#include <vector>

#include "EnzoTarget.h"
#include "macros_and_parameters.h"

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

struct LevelPotentialExchangePlan {
  int global_xrank_overlaps = 0;
  std::vector<PotDestDesc> local_dests;
  std::vector<grid *> local_dest_grids;
  std::vector<PotOverlapDesc> local_overlaps;
  int max_local_shell = 0;
  std::vector<PotPeerSpan> send_spans;
  std::vector<PotFacePackDesc> send_faces;
  std::size_t total_send_elems = 0;
  std::vector<PotPeerSpan> recv_spans;
  std::vector<PotDestDesc> recv_dests;
  std::vector<grid *> recv_dest_grids;
  std::vector<PotOverlapDesc> recv_overlaps;
  std::vector<std::size_t> recv_ov_buf_off;
  int max_recv_shell = 0;
  std::size_t total_recv_elems = 0;
};

struct MGRhsScaleDesc {
  Real *gmf = nullptr;
  Real *rhs = nullptr;
  Real c = Real(0.0);
  int sz = 0;
};

ENZO_BEGIN_DECLARE_TARGET
template <typename T>
#if defined(__clang__) || defined(__GNUC__)
[[gnu::always_inline]]
#endif
inline T load_coherent(const T *p) noexcept {
#if defined(__NVPTX__)
  static_assert(sizeof(T) == 4 || sizeof(T) == 8,
                "load_coherent expects a 4- or 8-byte scalar type");
  if constexpr (sizeof(T) == 4) {
    std::uint32_t v = 0;
    asm volatile("ld.cg.u32 %0, [%1];" : "=r"(v) : "l"(p) : "memory");
    return __builtin_bit_cast(T, v);
  } else {
    std::uint64_t v = 0;
    asm volatile("ld.cg.u64 %0, [%1];" : "=l"(v) : "l"(p) : "memory");
    return __builtin_bit_cast(T, v);
  }
#elif defined(__AMDGCN__)
  return __atomic_load_n(p, __ATOMIC_RELAXED);
#else
  return *p;
#endif
}

template <typename T>
#if defined(__clang__) || defined(__GNUC__)
[[gnu::always_inline]]
#endif
inline void store_coherent(T *p, T val) noexcept {
#if defined(__NVPTX__)
  static_assert(sizeof(T) == 4 || sizeof(T) == 8,
                "store_coherent expects a 4- or 8-byte scalar type");
  if constexpr (sizeof(T) == 4) {
    const std::uint32_t v = __builtin_bit_cast(std::uint32_t, val);
    asm volatile("st.wt.u32 [%0], %1;" : : "l"(p), "r"(v) : "memory");
  } else {
    const std::uint64_t v = __builtin_bit_cast(std::uint64_t, val);
    asm volatile("st.wt.u64 [%0], %1;" : : "l"(p), "l"(v) : "memory");
  }
#elif defined(__AMDGCN__)
  __atomic_store_n(p, val, __ATOMIC_RELAXED);
#else
  *p = val;
#endif
}

template <bool CoherentL2 = false>
#if defined(__clang__) || defined(__GNUC__)
[[gnu::always_inline]]
#endif
inline void apply_pot_boundary_shell_cell(const PotDestDesc &dd, const PotOverlapDesc *d_overlaps,
                                          int idx_in, bool override_do_avg,
                                          bool do_avg_override) noexcept {
  const int idx = static_cast<int>(idx_in);
  const int g0 = static_cast<int>(dd.gdim0);
  const int g1 = static_cast<int>(dd.gdim1);
  const int g2 = static_cast<int>(dd.gdim2);
  const int nz_in = g2 - 2;
  const int ny_in = g1 - 2;
  const int n_zface = g0 * g1;
  const int n_z = 2 * n_zface;
  const int n_yface = g0 * nz_in;
  const int n_y = 2 * n_yface;
  int i = 0;
  int j = 0;
  int k = 0;
  if (idx < n_z) {
    const int side = (idx >= n_zface) ? 1 : 0;
    const int r = idx - side * n_zface;
    j = r / g0;
    i = r - j * g0;
    k = side ? (g2 - 1) : 0;
  } else if (idx < n_z + n_y) {
    int r = idx - n_z;
    const int side = (r >= n_yface) ? 1 : 0;
    r -= side * n_yface;
    const int kk = r / g0;
    i = r - kk * g0;
    k = 1 + kk;
    j = side ? (g1 - 1) : 0;
  } else {
    int r = idx - n_z - n_y;
    const int n_xface = ny_in * nz_in;
    const int side = (r >= n_xface) ? 1 : 0;
    r -= side * n_xface;
    const int kk = r / ny_in;
    const int jj = r - kk * ny_in;
    k = 1 + kk;
    j = 1 + jj;
    i = side ? (g0 - 1) : 0;
  }
  const std::size_t tidx =
      (static_cast<std::size_t>(k) * static_cast<std::size_t>(g1) + static_cast<std::size_t>(j)) *
          static_cast<std::size_t>(g0) +
      static_cast<std::size_t>(i);
  Real val = CoherentL2 ? load_coherent(&dd.d_dst[tidx]) : dd.d_dst[tidx];
  bool touched = false;
  const int ov_end = static_cast<int>(dd.ov_off + dd.ov_cnt);
  for (int ov = static_cast<int>(dd.ov_off); ov < ov_end; ++ov) {
    const PotOverlapDesc &o = d_overlaps[ov];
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
      const bool use_avg = override_do_avg ? do_avg_override : (o.do_avg != 0);
      val = use_avg ? (Real(0.5) * (val + sval)) : sval;
      touched = true;
    }
  }
  if (touched) {
    if constexpr (CoherentL2) {
      store_coherent(&dd.d_dst[tidx], val);
    } else {
      dd.d_dst[tidx] = val;
    }
  }
}
ENZO_END_DECLARE_TARGET

void ExtractCopyPotentialBatch(std::vector<PotDestDesc> &out_dests,
                               std::vector<PotOverlapDesc> &out_overlaps, int &out_max_n_shell);

int ApplyPotentialBatchDevice(const PotDestDesc *h_dests, int ndest,
                              const PotOverlapDesc *h_overlaps, int noverlaps, int max_n_shell,
                              bool override_do_avg = false, bool do_avg_override = false);

void BuildLevelPotentialExchangePlan(HierarchyEntry *Grids[], int NumberOfGrids,
                                     SiblingGridList *SiblingList, TopGridData *MetaData,
                                     LevelPotentialExchangePlan &plan, bool use_gpu = true);

int ExchangeAndApplyPotentialFacesDevice(LevelPotentialExchangePlan &plan, bool do_avg, int level,
                                         Real *h_send, Real *d_send, Real *h_recv, Real *d_recv);

struct PotHostProfStats {
  double t_plan_s = 0.0;
  double t_mg_s = 0.0;
  double t_pack_s = 0.0;
  double t_local_s = 0.0;
  double t_wait_s = 0.0;
  double t_apply_s = 0.0;
  long long plan_calls = 0;
  long long exch_calls = 0;
};

PotHostProfStats &GlobalPotHostProfStats() noexcept;

int ExchangeAndApplyPotentialFacesHost(LevelPotentialExchangePlan &plan, bool do_avg, int level,
                                       std::vector<Real> &h_send, std::vector<Real> &h_recv);

class HostPotentialExchangeSession {
 public:
  HostPotentialExchangeSession() = default;
  ~HostPotentialExchangeSession() noexcept;

  HostPotentialExchangeSession(const HostPotentialExchangeSession &) = delete;
  HostPotentialExchangeSession &operator=(const HostPotentialExchangeSession &) = delete;

  void init(LevelPotentialExchangePlan &plan, int level, std::vector<Real> &h_send,
            std::vector<Real> &h_recv);
  void start_receives();
  int exchange_and_apply(bool do_avg);
  void finalize() noexcept;

 private:
  LevelPotentialExchangePlan *plan_ = nullptr;
  std::vector<Real> *h_send_ = nullptr;
  std::vector<Real> *h_recv_ = nullptr;
  bool has_sends_ = false;
  bool has_recvs_ = false;
  bool recvs_started_ = false;
#ifdef USE_MPI
  std::vector<MPI_Request> recv_reqs_;
  std::vector<MPI_Request> send_reqs_;
#endif
};

int QueryPersistentMultigridTeams() noexcept;

int MultigridSolverPersistentDevice(int num_patches, Real *const d_RHS_in[], Real *const d_Sol_in[],
                                    const int TopDims_in[][MAX_DIMENSION], const Real tol_in[],
                                    int max_iter, int num_pot_iters,
                                    const MGRhsScaleDesc *h_rhs_scales,
                                    const PotDestDesc *h_pot_dests, int num_pot_dests,
                                    const PotOverlapDesc *h_pot_overlaps, int num_pot_overlaps,
                                    int max_pot_shell, Real *out_norms = nullptr,
                                    Real *out_means = nullptr);

}  // namespace enzo::grav

#endif  // ENZO_POTENTIAL_BATCH_TYPES_H_
