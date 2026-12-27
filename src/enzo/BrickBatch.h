/***********************************************************************
/
/  HALO-OVERLAPPED 3D BRICK BATCH ENGINE & COALESCED MPI HALO EXCHANGE
/
/  PURPOSE:
/    Portable CPU/GPU OpenMP brick batch execution engine:
/      1. Partitions arbitrary AMR patch lists into uniform virtual 3D
/         bricks (zero inter-brick halo copies or MPI traffic) backed by
/         one coalesced <64 KB metadata slab uploaded to the device.
/      2. Provides brick-level min/sum reductions and error-latch checks.
/      3. Provides O(n_cell^2) rank-coalesced MPI super-buffer sibling
/         halo exchange overlapped with batched local D2D sibling copies.
/
************************************************************************/

#ifndef ENZO_BRICK_BATCH_H_
#define ENZO_BRICK_BATCH_H_

#include <cstddef>
#include <cstdint>
#include <type_traits>
#include <vector>

#include "macros_and_parameters.h"
#include "EnzoBoundaryTarget.h"
#include "EnzoDevicePool.h"
#include "EnzoEOS.h"
#include "EnzoExec.h"
#include "EnzoTarget.h"

class grid;
struct HierarchyEntry;
struct SiblingGridList;
struct TopGridData;

namespace enzo::amr {

struct BrickShape {
  int bx = 64;
  int by = 4;
  int bz = 4;
};

struct PatchDescriptor {
  int grid_index = 0;
  int rank = 3;
  int dims[3] = {1, 1, 1};
  int start[3] = {0, 0, 0};
  int end[3] = {0, 0, 0};
  int gmf_dims[3] = {1, 1, 1};
  int gmf_offset[3] = {0, 0, 0};
  int num_fields = 0;
  int field_stride = 0;
  int old_field_stride = 0;
  int accel_stride = 0;
  FLOAT left_edge[3] = {FLOAT(0.0), FLOAT(0.0), FLOAT(0.0)};
  FLOAT cell_width[3] = {FLOAT(1.0), FLOAT(1.0), FLOAT(1.0)};
  FLOAT gmf_cell_size = FLOAT(1.0);
  Real *baryon_slab = nullptr;
  Real *old_baryon_slab = nullptr;
  Real *accel_slab = nullptr;
  Real *potential_field = nullptr;
  Real *grav_mass_field = nullptr;
  int *flagging_field = nullptr;
  enzo::eos::FieldIndexBundle fields{};
};

class BrickBatch {
 public:
  BrickBatch() noexcept = default;
  ~BrickBatch() noexcept { release(); }

  BrickBatch(const BrickBatch &) = delete;
  BrickBatch &operator=(const BrickBatch &) = delete;

  void release() noexcept;

  // Partition local grids in `grids[0..num_grids-1]` into uniform virtual bricks
  // over active interior cells `[GridStartIndex, GridEndIndex]` (or populated effective
  // halo `[start - eff_g, end + eff_g]` clamped to `[0, dims-1]` when `include_ghosts == true`).
  void build_from_grids(grid *const *grids, int num_grids, std::uint32_t read_mask,
                        std::uint32_t write_mask, enzo::target::AccessMode write_mode,
                        BrickShape shape = {}, bool allow_gpu = true, bool include_ghosts = false);

  // Build directly from a HierarchyEntry list (e.g. Grids[] in EvolveLevel / SetLevelTimeStep).
  void build_from_hierarchy(HierarchyEntry *const *entries, int num_grids, std::uint32_t read_mask,
                            std::uint32_t write_mask, enzo::target::AccessMode write_mode,
                            BrickShape shape = {}, bool allow_gpu = true,
                            bool include_ghosts = false);

  // Returns a non-owning `BrickView` exposing host/device brick and error-latch pointers,
  // valid until the next `build_from_*()` or `release()` call on this batch.
  enzo::exec::BrickView view() const noexcept {
    enzo::exec::BrickView v;
    v.h_bricks = h_bricks_;
    v.d_bricks = d_bricks_;
    v.num_bricks = num_bricks_;
    v.total_cells = total_cells_;
    v.h_err_flag = h_err_flag_;
    v.d_err_flag = d_err_flag_;
    return v;
  }

  const PatchDescriptor *patches_ptr() const noexcept {
    return on_device_ ? d_patches_ : h_patches_;
  }
  const PatchDescriptor *host_patches() const noexcept { return h_patches_; }
  const enzo::exec::BrickDescriptor *host_bricks() const noexcept { return h_bricks_; }
  int num_patches() const noexcept { return num_patches_; }
  int num_bricks() const noexcept { return num_bricks_; }
  int max_brick_cells() const noexcept { return max_brick_cells_; }
  int total_cells() const noexcept { return total_cells_; }
  bool on_device() const noexcept { return on_device_; }

  std::int32_t fetch_error() const;
  void clear_error();

  // Computes the minimum of `kernel(brick_desc, patch_desc)` across all bricks starting
  // from `identity_val`, dispatching to GPU when `on_device_ && policy.allow_gpu` else CPU
  // OpenMP. `BrickReduceKernelT` must be `TriviallyCopyable` for offload capture; returns
  // `identity_val` when the batch is empty.
  template <typename ScalarT, typename BrickReduceKernelT>
  ScalarT reduce_bricks_min(ScalarT identity_val, enzo::exec::ExecPolicy policy,
                            BrickReduceKernelT kernel) const {
    static_assert(std::is_trivially_copyable_v<BrickReduceKernelT>,
                  "Offloadable brick reduction kernel must be TriviallyCopyable");
    static_assert(std::is_arithmetic_v<ScalarT>, "Reduction scalar must be arithmetic");
    ScalarT acc = identity_val;
    if (num_bricks_ <= 0) {
      return acc;
    }

// GPU path caps active workers at 8192 with register-local minima before `reduction(min)`.
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
    if (on_device_ && policy.allow_gpu) {
      const int dev = enzo::target::target_device();
      const enzo::exec::BrickDescriptor *d_bricks = d_bricks_;
      const PatchDescriptor *d_patches = d_patches_;
      const int nb = num_bricks_;
      constexpr int kMaxWorkers = 8192;
      const int nw = (nb < kMaxWorkers) ? nb : kMaxWorkers;
      const auto fn = enzo::exec::detail::wrap_offload_callable(kernel);
#pragma omp target teams distribute parallel for thread_limit(256) device(dev) \
    is_device_ptr(d_bricks, d_patches) reduction(min : acc) firstprivate(fn, nb, nw, identity_val)
      for (int wid = 0; wid < nw; ++wid) {
        ScalarT local = identity_val;
        for (int b = wid; b < nb; b += nw) {
          const enzo::exec::BrickDescriptor bd = d_bricks[b];
          const ScalarT v = fn.get()(bd, d_patches[bd.patch_id]);
          if (v < local) {
            local = v;
          }
        }
        if (local < acc) {
          acc = local;
        }
      }
      return acc;
    }
#endif

    // CPU OpenMP fallback avoids nested parallelism when invoked inside an active region.
    const enzo::exec::BrickDescriptor *h_bricks = h_bricks_;
    const PatchDescriptor *h_patches = h_patches_;
    const int nb = num_bricks_;
#ifdef _OPENMP
    const int nt = (policy.cpu_threads > 0) ? policy.cpu_threads : omp_get_max_threads();
#pragma omp parallel for schedule(dynamic, 1) reduction(min : acc)                        \
    num_threads(nt) if ((nb > 1 || total_cells_ >= policy.min_parallel_work) && nt > 1 && \
                            !omp_in_parallel())
#endif
    for (int b = 0; b < nb; ++b) {
      const enzo::exec::BrickDescriptor bd = h_bricks[b];
      const ScalarT v = kernel(bd, h_patches[bd.patch_id]);
      if (v < acc) {
        acc = v;
      }
    }
    return acc;
  }

  // Computes the sum of `kernel(brick_desc, patch_desc)` across all bricks starting from
  // `identity_zero`, dispatching to GPU when `on_device_ && policy.allow_gpu` else CPU
  // OpenMP. `BrickReduceKernelT` must be `TriviallyCopyable` for offload capture; returns
  // `identity_zero` when the batch is empty.
  template <typename ScalarT, typename BrickReduceKernelT>
  ScalarT reduce_bricks_sum(ScalarT identity_zero, enzo::exec::ExecPolicy policy,
                            BrickReduceKernelT kernel) const {
    static_assert(std::is_trivially_copyable_v<BrickReduceKernelT>,
                  "Offloadable brick reduction kernel must be TriviallyCopyable");
    static_assert(std::is_arithmetic_v<ScalarT>, "Reduction scalar must be arithmetic");
    ScalarT acc = identity_zero;
    if (num_bricks_ <= 0) {
      return acc;
    }

// GPU path caps active workers at 8192 with register-local sums before `reduction(+)`.
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
    if (on_device_ && policy.allow_gpu) {
      const int dev = enzo::target::target_device();
      const enzo::exec::BrickDescriptor *d_bricks = d_bricks_;
      const PatchDescriptor *d_patches = d_patches_;
      const int nb = num_bricks_;
      constexpr int kMaxWorkers = 8192;
      const int nw = (nb < kMaxWorkers) ? nb : kMaxWorkers;
      const auto fn = enzo::exec::detail::wrap_offload_callable(kernel);
#pragma omp target teams distribute parallel for thread_limit(256) device(dev) \
    is_device_ptr(d_bricks, d_patches) reduction(+ : acc) firstprivate(fn, nb, nw, identity_zero)
      for (int wid = 0; wid < nw; ++wid) {
        ScalarT local = identity_zero;
        for (int b = wid; b < nb; b += nw) {
          const enzo::exec::BrickDescriptor bd = d_bricks[b];
          local += fn.get()(bd, d_patches[bd.patch_id]);
        }
        acc += local;
      }
      return acc;
    }
#endif

    // CPU OpenMP fallback avoids nested parallelism when invoked inside an active region.
    const enzo::exec::BrickDescriptor *h_bricks = h_bricks_;
    const PatchDescriptor *h_patches = h_patches_;
    const int nb = num_bricks_;
#ifdef _OPENMP
    const int nt = (policy.cpu_threads > 0) ? policy.cpu_threads : omp_get_max_threads();
#pragma omp parallel for schedule(dynamic, 1) reduction(+ : acc)                          \
    num_threads(nt) if ((nb > 1 || total_cells_ >= policy.min_parallel_work) && nt > 1 && \
                            !omp_in_parallel())
#endif
    for (int b = 0; b < nb; ++b) {
      const enzo::exec::BrickDescriptor bd = h_bricks[b];
      acc += kernel(bd, h_patches[bd.patch_id]);
    }
    return acc;
  }

  // Computes the minimum of `kernel(patch_desc, i, j, k)` over every active cell inside all
  // bricks starting from `identity_val`, on GPU when `on_device_ && policy.allow_gpu` else
  // CPU OpenMP. `CellReduceKernelT` must be `TriviallyCopyable`; returns `identity_val` if
  // the batch is empty or `max_brick_cells_ == 0`.
  template <typename ScalarT, typename CellReduceKernelT>
  ScalarT reduce_cells_min(ScalarT identity_val, enzo::exec::ExecPolicy policy,
                           CellReduceKernelT kernel) const {
    static_assert(std::is_trivially_copyable_v<CellReduceKernelT>,
                  "Offloadable cell reduction kernel must be TriviallyCopyable");
    static_assert(std::is_arithmetic_v<ScalarT>, "Reduction scalar must be arithmetic");
    ScalarT acc = identity_val;
    if (num_bricks_ <= 0) {
      return acc;
    }

// GPU path flattens `nb * max_brick_cells_` workers (capped at 65536) for uniform launch.
#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
    if (on_device_ && policy.allow_gpu) {
      const int max_bc = max_brick_cells_;
      if (max_bc <= 0) {
        return acc;
      }
      const int dev = enzo::target::target_device();
      const enzo::exec::BrickDescriptor *d_bricks = d_bricks_;
      const PatchDescriptor *d_patches = d_patches_;
      const int nb = num_bricks_;
      const std::int64_t total_work =
          static_cast<std::int64_t>(nb) * static_cast<std::int64_t>(max_bc);
      constexpr std::int64_t kMaxWorkers = 65536;
      const std::int64_t nw = (total_work < kMaxWorkers) ? total_work : kMaxWorkers;
      const auto fn = enzo::exec::detail::wrap_offload_callable(kernel);
#pragma omp target teams distribute parallel for thread_limit(256) device(dev) \
    is_device_ptr(d_bricks, d_patches) reduction(min : acc)                    \
    firstprivate(fn, max_bc, total_work, nw, identity_val)
      for (std::int64_t wid = 0; wid < nw; ++wid) {
        ScalarT local = identity_val;
        for (std::int64_t w = wid; w < total_work; w += nw) {
          const int b = static_cast<int>(w / max_bc);
          const int t = static_cast<int>(w - static_cast<std::int64_t>(b) * max_bc);
          const enzo::exec::BrickDescriptor bd = d_bricks[b];
          const int ni = bd.ni;
          const int plane = ni * bd.nj;
          const int ncells = plane * bd.nk;
          // Skip padding slots on edge bricks and decode `(ii, jj, kk)` in brick coordinates.
          if (t < ncells) {
            const int kk = t / plane;
            const int rem = t - kk * plane;
            const int jj = rem / ni;
            const int ii = rem - jj * ni;
            const ScalarT v = fn.get()(d_patches[bd.patch_id], bd.i0 + ii, bd.j0 + jj, bd.k0 + kk);
            if (v < local) {
              local = v;
            }
          }
        }
        if (local < acc) {
          acc = local;
        }
      }
      return acc;
    }
#endif

    // CPU OpenMP path keeps cache-friendly `(k, j, i)` traversal inside each brick.
    const enzo::exec::BrickDescriptor *h_bricks = h_bricks_;
    const PatchDescriptor *h_patches = h_patches_;
    const int nb = num_bricks_;
#ifdef _OPENMP
    const int nt = (policy.cpu_threads > 0) ? policy.cpu_threads : omp_get_max_threads();
#pragma omp parallel for schedule(dynamic, 1) reduction(min : acc)                        \
    num_threads(nt) if ((nb > 1 || total_cells_ >= policy.min_parallel_work) && nt > 1 && \
                            !omp_in_parallel())
#endif
    for (int b = 0; b < nb; ++b) {
      const enzo::exec::BrickDescriptor bd = h_bricks[b];
      const PatchDescriptor &pd = h_patches[bd.patch_id];
      for (int k = bd.k0; k < bd.k0 + bd.nk; ++k) {
        for (int j = bd.j0; j < bd.j0 + bd.nj; ++j) {
          for (int i = bd.i0; i < bd.i0 + bd.ni; ++i) {
            const ScalarT v = kernel(pd, i, j, k);
            if (v < acc) {
              acc = v;
            }
          }
        }
      }
    }
    return acc;
  }

 private:
  void upload_metadata(const std::vector<PatchDescriptor> &patches,
                       const std::vector<enzo::exec::BrickDescriptor> &bricks, bool use_device);

  std::uint8_t *h_meta_buf_ = nullptr;
  std::uint8_t *d_meta_buf_ = nullptr;
  std::size_t meta_bytes_ = 0;
  PatchDescriptor *h_patches_ = nullptr;
  PatchDescriptor *d_patches_ = nullptr;
  enzo::exec::BrickDescriptor *h_bricks_ = nullptr;
  enzo::exec::BrickDescriptor *d_bricks_ = nullptr;
  std::int32_t *h_err_flag_ = nullptr;
  std::int32_t *d_err_flag_ = nullptr;
  int num_patches_ = 0;
  int num_bricks_ = 0;
  int max_brick_cells_ = 0;
  int total_cells_ = 0;
  bool on_device_ = false;
};

struct HaloCopyBlock {
  Real *src_slab = nullptr;
  Real *dst_slab = nullptr;
  int src_stride = 0;
  int dst_stride = 0;
  int src_dim0 = 1;
  int src_dim1 = 1;
  int dst_dim0 = 1;
  int dst_dim1 = 1;
  int src_start0 = 0;
  int src_start1 = 0;
  int src_start2 = 0;
  int dst_start0 = 0;
  int dst_start1 = 0;
  int dst_start2 = 0;
  int dim0 = 1;
  int dim1 = 1;
  int dim2 = 1;
  int num_fields = 0;
  std::size_t buf_offset = 0;
  std::size_t total_elems = 0;
};

// Direct batched pack/unpack/D2D copy helpers for surface-halo blocks (also unit-tested).
void PackHaloBlocks(const HaloCopyBlock *h_blocks, int num_blocks, Real *super_buf_ptr,
                    bool on_device);
void UnpackHaloBlocks(const HaloCopyBlock *h_blocks, int num_blocks, const Real *super_buf_ptr,
                      bool on_device);
void ExecuteLocalHaloCopies(const HaloCopyBlock *h_blocks, int num_blocks, bool on_device);

// Reusable RAII session splitting coalesced sibling halo exchange into:
//   begin(..., async_local_d2d): pack outgoing halos, post MPI_Ineighbor_alltoallv,
//     and launch local D2D copies (optionally with `#pragma omp target nowait`).
//   finish(): wait on async local D2D, MPI_Waitall, H2D upload, and unpack remote halos.
class SiblingHaloSession {
 public:
  SiblingHaloSession() noexcept = default;
  ~SiblingHaloSession() noexcept;

  SiblingHaloSession(const SiblingHaloSession &) = delete;
  SiblingHaloSession &operator=(const SiblingHaloSession &) = delete;

  int begin(HierarchyEntry *Grids[], int StartGrid, int EndGrid, SiblingGridList SiblingList[],
            TopGridData *MetaData, int level = 0, bool async_local_d2d = false,
            enzo::amr::BoundaryFieldTarget target = enzo::amr::BoundaryFieldTarget::Baryons);
  bool has_inflight_mpi() const noexcept;
  int finish();
  void release() noexcept;

 private:
  void *impl_ = nullptr;
};

// O(n_cell^2) rank-coalesced MPI super-buffer sibling halo exchange overlapped with
// batched local D2D sibling copies (for non-shearing levels; MHD-CT enabled for Acceleration).
int ExchangeSiblingHalosCoalesced(
    HierarchyEntry *Grids[], int StartGrid, int EndGrid, SiblingGridList SiblingList[],
    TopGridData *MetaData, int level = 0,
    enzo::amr::BoundaryFieldTarget target = enzo::amr::BoundaryFieldTarget::Baryons);

// Linearly blends two same-length arrays (`dst[i] = w0 * a[i] + w1 * b[i]`) on GPU when
// `on_device` is true (or OpenMP CPU otherwise); used for 2-solve RK4 gravity interpolation.
void BlendLinearFieldPair(Real *dst, const Real *a, const Real *b, Real w0, Real w1,
                          std::size_t count, bool on_device) noexcept;

// Initializes outer/unmapped dense-output slopes `(S0, S1)` to `New - Old` and exchanges
// coarse sibling + periodic ghost halos of `(S0, S1)` across all MPI ranks unconditionally.
int ExchangeLevelDenseOutputSlopes(HierarchyEntry *Grids[], int NumberOfGrids,
                                   SiblingGridList SiblingList[], TopGridData *MetaData, int level);

}  // namespace enzo::amr

#endif  // ENZO_BRICK_BATCH_H_
