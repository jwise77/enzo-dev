/***********************************************************************
/
/  HALO-OVERLAPPED 3D BRICK BATCH ENGINE & COALESCED MPI HALO EXCHANGE
/
/  PURPOSE:
/    Layer 3 of Enzo's portable CPU/GPU OpenMP architecture:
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

#include "EnzoDevicePool.h"
#include "EnzoEOSPrimitives.h"
#include "EnzoExec.h"
#include "EnzoTarget.h"
#include "macros_and_parameters.h"

class grid;
struct HierarchyEntry;
struct SiblingGridList;
struct TopGridData;

namespace enzo::amr {

struct BrickShape {
  Eint bx = 64;
  Eint by = 4;
  Eint bz = 4;
};

struct PatchDescriptor {
  Eint grid_index = 0;
  Eint rank = 3;
  Eint dims[3] = {1, 1, 1};
  Eint start[3] = {0, 0, 0};
  Eint end[3] = {0, 0, 0};
  Eint gmf_dims[3] = {1, 1, 1};
  Eint gmf_offset[3] = {0, 0, 0};
  Eint num_fields = 0;
  Eint field_stride = 0;
  Eint old_field_stride = 0;
  Eint accel_stride = 0;
  FLOAT left_edge[3] = {FLOAT(0.0), FLOAT(0.0), FLOAT(0.0)};
  FLOAT cell_width[3] = {FLOAT(1.0), FLOAT(1.0), FLOAT(1.0)};
  FLOAT gmf_cell_size = FLOAT(1.0);
  Real *baryon_slab = nullptr;
  Real *old_baryon_slab = nullptr;
  Real *accel_slab = nullptr;
  Real *potential_field = nullptr;
  Real *grav_mass_field = nullptr;
  Eint *flagging_field = nullptr;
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
  // over active interior cells `[GridStartIndex, GridEndIndex]` (or full `[0, dims-1]`
  // when `include_ghosts == true`).
  void build_from_grids(grid *const *grids, Eint num_grids, std::uint32_t read_mask,
                        std::uint32_t write_mask, enzo::target::AccessMode write_mode,
                        BrickShape shape = {}, bool allow_gpu = true, bool include_ghosts = false);

  // Build directly from a HierarchyEntry list (e.g. Grids[] in EvolveLevel / SetLevelTimeStep).
  void build_from_hierarchy(HierarchyEntry *const *entries, Eint num_grids, std::uint32_t read_mask,
                            std::uint32_t write_mask, enzo::target::AccessMode write_mode,
                            BrickShape shape = {}, bool allow_gpu = true,
                            bool include_ghosts = false);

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
  Eint num_patches() const noexcept { return num_patches_; }
  Eint num_bricks() const noexcept { return num_bricks_; }
  Eint max_brick_cells() const noexcept { return max_brick_cells_; }
  Eint total_cells() const noexcept { return total_cells_; }
  bool on_device() const noexcept { return on_device_; }

  std::int32_t fetch_error() const;
  void clear_error();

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

#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
    if (on_device_ && policy.allow_gpu) {
      const int dev = enzo::target::target_device();
      const enzo::exec::BrickDescriptor *d_bricks = d_bricks_;
      const PatchDescriptor *d_patches = d_patches_;
      const Eint nb = num_bricks_;
      constexpr Eint kMaxWorkers = 8192;
      const Eint nw = (nb < kMaxWorkers) ? nb : kMaxWorkers;
#if defined(__GNUC__) && !defined(__clang__)
      const auto kb = enzo::exec::detail::pack_kernel_bytes(kernel);
#pragma omp target teams distribute parallel for thread_limit(256) device(dev) \
    is_device_ptr(d_bricks, d_patches) reduction(min : acc) firstprivate(kb, nb, nw, identity_val)
      for (Eint wid = 0; wid < nw; ++wid) {
        ScalarT local = identity_val;
        for (Eint b = wid; b < nb; b += nw) {
          const enzo::exec::BrickDescriptor bd = d_bricks[b];
          const ScalarT v = kb.get()(bd, d_patches[bd.patch_id]);
          if (v < local) {
            local = v;
          }
        }
        if (local < acc) {
          acc = local;
        }
      }
#else
#pragma omp target teams distribute parallel for thread_limit(256) device(dev) is_device_ptr( \
        d_bricks, d_patches) reduction(min : acc) firstprivate(kernel, nb, nw, identity_val)
      for (Eint wid = 0; wid < nw; ++wid) {
        ScalarT local = identity_val;
        for (Eint b = wid; b < nb; b += nw) {
          const enzo::exec::BrickDescriptor bd = d_bricks[b];
          const ScalarT v = kernel(bd, d_patches[bd.patch_id]);
          if (v < local) {
            local = v;
          }
        }
        if (local < acc) {
          acc = local;
        }
      }
#endif
      return acc;
    }
#endif

    const enzo::exec::BrickDescriptor *h_bricks = h_bricks_;
    const PatchDescriptor *h_patches = h_patches_;
    const Eint nb = num_bricks_;
#ifdef _OPENMP
    const int nt = (policy.cpu_threads > 0) ? policy.cpu_threads : omp_get_max_threads();
#pragma omp parallel for schedule(dynamic, 1) reduction(min : acc)                        \
    num_threads(nt) if ((nb > 1 || total_cells_ >= policy.min_parallel_work) && nt > 1 && \
                            !omp_in_parallel())
#endif
    for (Eint b = 0; b < nb; ++b) {
      const enzo::exec::BrickDescriptor bd = h_bricks[b];
      const ScalarT v = kernel(bd, h_patches[bd.patch_id]);
      if (v < acc) {
        acc = v;
      }
    }
    return acc;
  }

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

#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
    if (on_device_ && policy.allow_gpu) {
      const int dev = enzo::target::target_device();
      const enzo::exec::BrickDescriptor *d_bricks = d_bricks_;
      const PatchDescriptor *d_patches = d_patches_;
      const Eint nb = num_bricks_;
      constexpr Eint kMaxWorkers = 8192;
      const Eint nw = (nb < kMaxWorkers) ? nb : kMaxWorkers;
#if defined(__GNUC__) && !defined(__clang__)
      const auto kb = enzo::exec::detail::pack_kernel_bytes(kernel);
#pragma omp target teams distribute parallel for thread_limit(256) device(dev) \
    is_device_ptr(d_bricks, d_patches) reduction(+ : acc) firstprivate(kb, nb, nw, identity_zero)
      for (Eint wid = 0; wid < nw; ++wid) {
        ScalarT local = identity_zero;
        for (Eint b = wid; b < nb; b += nw) {
          const enzo::exec::BrickDescriptor bd = d_bricks[b];
          local += kb.get()(bd, d_patches[bd.patch_id]);
        }
        acc += local;
      }
#else
#pragma omp target teams distribute parallel for thread_limit(256) device(dev) is_device_ptr( \
        d_bricks, d_patches) reduction(+ : acc) firstprivate(kernel, nb, nw, identity_zero)
      for (Eint wid = 0; wid < nw; ++wid) {
        ScalarT local = identity_zero;
        for (Eint b = wid; b < nb; b += nw) {
          const enzo::exec::BrickDescriptor bd = d_bricks[b];
          local += kernel(bd, d_patches[bd.patch_id]);
        }
        acc += local;
      }
#endif
      return acc;
    }
#endif

    const enzo::exec::BrickDescriptor *h_bricks = h_bricks_;
    const PatchDescriptor *h_patches = h_patches_;
    const Eint nb = num_bricks_;
#ifdef _OPENMP
    const int nt = (policy.cpu_threads > 0) ? policy.cpu_threads : omp_get_max_threads();
#pragma omp parallel for schedule(dynamic, 1) reduction(+ : acc)                          \
    num_threads(nt) if ((nb > 1 || total_cells_ >= policy.min_parallel_work) && nt > 1 && \
                            !omp_in_parallel())
#endif
    for (Eint b = 0; b < nb; ++b) {
      const enzo::exec::BrickDescriptor bd = h_bricks[b];
      acc += kernel(bd, h_patches[bd.patch_id]);
    }
    return acc;
  }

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

#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
    if (on_device_ && policy.allow_gpu) {
      const Eint max_bc = max_brick_cells_;
      if (max_bc <= 0) {
        return acc;
      }
      const int dev = enzo::target::target_device();
      const enzo::exec::BrickDescriptor *d_bricks = d_bricks_;
      const PatchDescriptor *d_patches = d_patches_;
      const Eint nb = num_bricks_;
      const Eint total_work = nb * max_bc;
      constexpr Eint kMaxWorkers = 8192;
      const Eint nw = (total_work < kMaxWorkers) ? total_work : kMaxWorkers;
#if defined(__GNUC__) && !defined(__clang__)
      const auto kb = enzo::exec::detail::pack_kernel_bytes(kernel);
#pragma omp target teams distribute parallel for thread_limit(256) device(dev) \
    is_device_ptr(d_bricks, d_patches) reduction(min : acc)                    \
    firstprivate(kb, max_bc, total_work, nw, identity_val)
      for (Eint wid = 0; wid < nw; ++wid) {
        ScalarT local = identity_val;
        for (Eint w = wid; w < total_work; w += nw) {
          const Eint b = w / max_bc;
          const Eint t = w - b * max_bc;
          const enzo::exec::BrickDescriptor bd = d_bricks[b];
          const Eint ni = bd.ni;
          const Eint plane = ni * bd.nj;
          const Eint ncells = plane * bd.nk;
          if (t < ncells) {
            const Eint kk = t / plane;
            const Eint rem = t - kk * plane;
            const Eint jj = rem / ni;
            const Eint ii = rem - jj * ni;
            const ScalarT v = kb.get()(d_patches[bd.patch_id], bd.i0 + ii, bd.j0 + jj, bd.k0 + kk);
            if (v < local) {
              local = v;
            }
          }
        }
        if (local < acc) {
          acc = local;
        }
      }
#else
#pragma omp target teams distribute parallel for thread_limit(256) device(dev) \
    is_device_ptr(d_bricks, d_patches) reduction(min : acc)                    \
    firstprivate(kernel, max_bc, total_work, nw, identity_val)
      for (Eint wid = 0; wid < nw; ++wid) {
        ScalarT local = identity_val;
        for (Eint w = wid; w < total_work; w += nw) {
          const Eint b = w / max_bc;
          const Eint t = w - b * max_bc;
          const enzo::exec::BrickDescriptor bd = d_bricks[b];
          const Eint ni = bd.ni;
          const Eint plane = ni * bd.nj;
          const Eint ncells = plane * bd.nk;
          if (t < ncells) {
            const Eint kk = t / plane;
            const Eint rem = t - kk * plane;
            const Eint jj = rem / ni;
            const Eint ii = rem - jj * ni;
            const ScalarT v = kernel(d_patches[bd.patch_id], bd.i0 + ii, bd.j0 + jj, bd.k0 + kk);
            if (v < local) {
              local = v;
            }
          }
        }
        if (local < acc) {
          acc = local;
        }
      }
#endif
      return acc;
    }
#endif

    const enzo::exec::BrickDescriptor *h_bricks = h_bricks_;
    const PatchDescriptor *h_patches = h_patches_;
    const Eint nb = num_bricks_;
#ifdef _OPENMP
    const int nt = (policy.cpu_threads > 0) ? policy.cpu_threads : omp_get_max_threads();
#pragma omp parallel for schedule(dynamic, 1) reduction(min : acc)                        \
    num_threads(nt) if ((nb > 1 || total_cells_ >= policy.min_parallel_work) && nt > 1 && \
                            !omp_in_parallel())
#endif
    for (Eint b = 0; b < nb; ++b) {
      const enzo::exec::BrickDescriptor bd = h_bricks[b];
      const PatchDescriptor &pd = h_patches[bd.patch_id];
      for (Eint k = bd.k0; k < bd.k0 + bd.nk; ++k) {
        for (Eint j = bd.j0; j < bd.j0 + bd.nj; ++j) {
          for (Eint i = bd.i0; i < bd.i0 + bd.ni; ++i) {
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
  Eint num_patches_ = 0;
  Eint num_bricks_ = 0;
  Eint max_brick_cells_ = 0;
  Eint total_cells_ = 0;
  bool on_device_ = false;
};

struct HaloCopyBlock {
  Real *src_slab = nullptr;
  Real *dst_slab = nullptr;
  Eint src_stride = 0;
  Eint dst_stride = 0;
  Eint src_dim0 = 1;
  Eint src_dim1 = 1;
  Eint dst_dim0 = 1;
  Eint dst_dim1 = 1;
  Eint src_start0 = 0;
  Eint src_start1 = 0;
  Eint src_start2 = 0;
  Eint dst_start0 = 0;
  Eint dst_start1 = 0;
  Eint dst_start2 = 0;
  Eint dim0 = 1;
  Eint dim1 = 1;
  Eint dim2 = 1;
  Eint num_fields = 0;
  std::size_t buf_offset = 0;
  std::size_t total_elems = 0;
};

// Direct batched pack/unpack/D2D copy helpers for surface-halo blocks (also unit-tested).
void PackHaloBlocks(const HaloCopyBlock *h_blocks, Eint num_blocks, Real *super_buf_ptr,
                    bool on_device);
void UnpackHaloBlocks(const HaloCopyBlock *h_blocks, Eint num_blocks, const Real *super_buf_ptr,
                      bool on_device);
void ExecuteLocalHaloCopies(const HaloCopyBlock *h_blocks, Eint num_blocks, bool on_device);

// O(n_cell^2) rank-coalesced MPI super-buffer sibling halo exchange overlapped with
// batched local D2D sibling copies (for non-shearing, !UseMHDCT levels).
Eint ExchangeSiblingHalosCoalesced(HierarchyEntry *Grids[], Eint StartGrid, Eint EndGrid,
                                   SiblingGridList SiblingList[], Eint NumberOfGrids,
                                   TopGridData *MetaData, bool use_fast_sib);

}  // namespace enzo::amr

#endif  // ENZO_BRICK_BATCH_H_
