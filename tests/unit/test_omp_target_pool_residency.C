/***********************************************************************
/
/  UNIT TEST: OPENMP TARGET POOL, CONTIGUOUS 128B SLABS, & RESIDENCY
/
/  PURPOSE:
/    Validates Phase 0 deliverables across Serial, CPU OpenMP, and
/    OpenMP Target Offload configurations:
/      1. 128-byte slab alignment & NUMA parallel zeroing + pool reuse
/      2. Contiguous Grid BaryonSlab / OldBaryonSlab / MHDFieldSlab layout
/      3. Slab-safe slot frees, AddFields growth, DeleteObsoleteFields repack,
/         MHDCT in-place energy toggle, and ClearAvgElectricField
/      4. GridDeviceState 2-bit dirty-bit transitions & zero-redundant-copy
/         H2D/D2H invariants (including kWriteOverwrite & D2D CopyToOld)
/      5. Dual-dispatch EnzoExec kernels (parallel_for_1d, for_each_brick,
/         parallel_reduce_min/sum) & EnzoTraits target math in both GPU/target
/         and runtime CPU fallback modes
/
************************************************************************/

#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

#define DEFINE_STORAGE
#include "EnzoTiming.h"
#include "ErrorExceptions.h"
#include "performance.h"
#include "macros_and_parameters.h"
#include "EnzoOpenMP.h"
#include "typedefs.h"
#include "global_data.h"
#include "units.h"
#include "flowdefs.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "Hierarchy.h"
#include "LevelHierarchy.h"
#include "TopGridData.h"
#include "CosmologyParameters.h"
#include "communication.h"
#include "CommunicationUtilities.h"
#include "EventHooks.h"
#include "DebugTools.h"
#undef DEFINE_STORAGE

#include "EnzoDevicePool.h"
#include "EnzoDeviceStaging.h"
#include "EnzoExec.h"
#include "EnzoTarget.h"
#include "EnzoTraits.h"

int SetDefaultGlobalValues(TopGridData &MetaData);

void my_exit(int status) {
  std::exit(static_cast<int>(status));
}

#define REQUIRE(cond)                                                           \
  do {                                                                          \
    if (!(cond)) {                                                              \
      std::fprintf(stderr, "FAILED at %s:%d: %s\n", __FILE__, __LINE__, #cond); \
      std::abort();                                                             \
    }                                                                           \
  } while (0)

namespace {

struct ScaleAndShiftKernel {
  Real *data;
  Real scale;
  Real shift;

  ENZO_BEGIN_DECLARE_TARGET
  inline void operator()(int i) const noexcept {
    const Real v = data[i];
    data[i] = enzo::max(Real(0.0), enzo::abs(v) * scale + shift);
  }
  ENZO_END_DECLARE_TARGET
};

struct MinValueKernel {
  const Real *data;

  ENZO_BEGIN_DECLARE_TARGET
  inline Real operator()(int i) const noexcept { return data[i]; }
  ENZO_END_DECLARE_TARGET
};

struct SumValueKernel {
  const Real *data;

  ENZO_BEGIN_DECLARE_TARGET
  inline double operator()(int i) const noexcept { return static_cast<double>(data[i]); }
  ENZO_END_DECLARE_TARGET
};

struct TileScratch {
  Real buf[64];
};

struct BrickAccumKernel {
  Real *slab;
  int stride;
  int nx;
  int ny;
  Real factor;

  ENZO_BEGIN_DECLARE_TARGET
  inline void exec_cell_range(const enzo::exec::BrickDescriptor &b, TileScratch &scratch,
                              std::int32_t *err_flag) const noexcept {
    if (b.ni > 64) {
      enzo::exec::latch_device_error(err_flag, 1);
      return;
    }
    const int f_off = b.patch_id * stride;
    for (int k = b.k0; k < b.k0 + b.nk; ++k) {
      for (int j = b.j0; j < b.j0 + b.nj; ++j) {
        const int row_base = f_off + (k * ny + j) * nx + b.i0;
        for (int ii = 0; ii < b.ni; ++ii) {
          scratch.buf[ii] = slab[row_base + ii] * factor + Real(1.0);
        }
        for (int ii = 0; ii < b.ni; ++ii) {
          slab[row_base + ii] = scratch.buf[ii];
        }
      }
    }
  }

  inline void exec_cpu_simd(const enzo::exec::BrickDescriptor &b, TileScratch &scratch,
                            std::int32_t *err_flag) const noexcept {
    exec_cell_range(b, scratch, err_flag);
  }

  inline void exec_team(const enzo::exec::BrickDescriptor &b, TileScratch &scratch,
                        std::int32_t *err_flag) const noexcept {
    exec_cell_range(b, scratch, err_flag);
  }
  ENZO_END_DECLARE_TARGET
};

// Pure Real-precision compute-dense EOS/Riemann-proxy kernel (~80 FLOPs/cell)
// to expose consumer GPU FP64 (1:32) vs FP32 throughput differences directly.
struct BrickComputeDenseKernel {
  Real *slab;
  int stride;
  int nx;
  int ny;

  ENZO_BEGIN_DECLARE_TARGET
  inline void exec_cell_range(const enzo::exec::BrickDescriptor &b, TileScratch &scratch,
                              std::int32_t *err_flag) const noexcept {
    if (b.ni > 64) {
      enzo::exec::latch_device_error(err_flag, 1);
      return;
    }
    const Real gamma_m1 = Real(0.6666667);
    const Real exp_adiab = Real(0.2);
    const Real floor_val = Real(1e-6);
    const int f_off = b.patch_id * stride;
    for (int k = b.k0; k < b.k0 + b.nk; ++k) {
      for (int j = b.j0; j < b.j0 + b.nj; ++j) {
        const int row_base = f_off + (k * ny + j) * nx + b.i0;
        for (int ii = 0; ii < b.ni; ++ii) {
          Real v = enzo::max(floor_val, slab[row_base + ii]);
          for (int r = 0; r < 12; ++r) {
            const Real cs = enzo::sqrt(gamma_m1 * v + Real(1.0));
            const Real ps = enzo::pow(v + Real(0.5), exp_adiab);
            v = enzo::max(floor_val, Real(0.5) * (v + cs * ps));
          }
          scratch.buf[ii] = v;
        }
        for (int ii = 0; ii < b.ni; ++ii) {
          slab[row_base + ii] = scratch.buf[ii];
        }
      }
    }
  }

  inline void exec_cpu_simd(const enzo::exec::BrickDescriptor &b, TileScratch &scratch,
                            std::int32_t *err_flag) const noexcept {
    exec_cell_range(b, scratch, err_flag);
  }

  inline void exec_team(const enzo::exec::BrickDescriptor &b, TileScratch &scratch,
                        std::int32_t *err_flag) const noexcept {
    exec_cell_range(b, scratch, err_flag);
  }
  ENZO_END_DECLARE_TARGET
};

void TestAlignmentAndHostPool() {
  const std::size_t test_sizes[] = {1, 16, 17, 31, 32, 33, 22 * 22 * 22, 38 * 38 * 38};
  for (std::size_t n : test_sizes) {
    const std::size_t stride = enzo::target::align_up_elements(n, sizeof(Real));
    REQUIRE(stride >= n);
    REQUIRE((stride * sizeof(Real)) % enzo::target::kSlabAlignBytes == 0);
  }

  enzo::device_pool::trim_free_caches();
  enzo::device_pool::reset_stats();

  const std::size_t elems = 32768;
  const std::size_t bytes = elems * sizeof(Real);
  Real *p1 = static_cast<Real *>(enzo::device_pool::alloc_host_slab(bytes));
  REQUIRE(p1 != nullptr);
  REQUIRE(reinterpret_cast<std::uintptr_t>(p1) % enzo::target::kSlabAlignBytes == 0);

  // Fill non-zero, then NUMA parallel zero-initialize and verify.
  for (std::size_t i = 0; i < elems; ++i) {
    p1[i] = Real(7.5);
  }
  enzo::device_pool::zero_host_slab_numa(p1, elems);
  for (std::size_t i = 0; i < elems; ++i) {
    REQUIRE(p1[i] == Real(0.0));
  }

  enzo::device_pool::free_host_slab(p1, bytes);
  Real *p2 = static_cast<Real *>(enzo::device_pool::alloc_host_slab(bytes));
  REQUIRE(p2 != nullptr);
  REQUIRE(reinterpret_cast<std::uintptr_t>(p2) % enzo::target::kSlabAlignBytes == 0);

  const enzo::device_pool::PoolStats st = enzo::device_pool::stats();
  REQUIRE(st.host_pool_misses == 1);
  REQUIRE(st.host_pool_hits == 1);

  enzo::device_pool::free_host_slab(p2, bytes);
}

void TestGridContiguousSlabsAndSafeOps() {
  // Odd AMR dimension (16 active + 6 ghost = 22 -> 10648 elements, not 128B aligned).
  int dims[3] = {22, 22, 22};
  FLOAT left[3] = {0.0, 0.0, 0.0};
  FLOAT right[3] = {1.0, 1.0, 1.0};
  const int size = dims[0] * dims[1] * dims[2];
  const int expected_stride = grid::ComputePaddedFieldStride(size);
  REQUIRE((static_cast<std::size_t>(expected_stride) * sizeof(Real)) %
              enzo::target::kSlabAlignBytes ==
          0);
  REQUIRE(expected_stride > size);

  HydroMethod = MHD_Li;
  EOSType = 0;
  DualEnergyFormalism = FALSE;
  HydroMethod = MHD_Li;
  MHDCTUseSpecificEnergy = FALSE;
  NumberOfGhostZones = 3;

  grid g;
  g.PrepareGrid(3, dims, left, right, 0);

  int init_types[8] = {Density,   TotalEnergy, Velocity1, Velocity2,
                       Velocity3, Bfield1,     Bfield2,   Bfield3};
  REQUIRE(g.AddFields(init_types, 8) == SUCCESS);

  // Also test AllocateGrids() path (allocates both BaryonSlab and MHDFieldSlab).
  g.DeleteBaryonFields();
  g.AllocateGrids();

  REQUIRE(g.GetBaryonFieldStride() == expected_stride);
  Real *base = g.GetBaryonSlabHost();
  REQUIRE(base != nullptr);
  REQUIRE(reinterpret_cast<std::uintptr_t>(base) % enzo::target::kSlabAlignBytes == 0);

  Real *dens = g.AccessDensity();
  Real *te = g.AccessTotalEnergy();
  Real *vx = g.AccessVelocity1();
  REQUIRE(dens == base);
  REQUIRE(te == base + expected_stride);
  REQUIRE(vx == base + 2 * expected_stride);
  REQUIRE(g.IsSlabOwnedBaryonPtr(dens));
  REQUIRE(g.IsSlabOwnedBaryonPtr(te));
  REQUIRE(g.GetMHDSlabHost() != nullptr);
  REQUIRE(reinterpret_cast<std::uintptr_t>(g.GetMHDSlabHost()) % enzo::target::kSlabAlignBytes ==
          0);

  // Initialize field values for parity checks across CopyToOld, AddFields, DeleteObsoleteFields,
  // and MHDCT in-place energy toggle.
  for (int i = 0; i < size; ++i) {
    dens[i] = Real(2.0);
    te[i] = Real(10.0) + Real(i % 17);
    vx[i] = Real(0.25);
  }

  // Test MHDCT_ConvertEnergyToSpecificC / ConservedC keeps TENum slab-owned and round-trips.
  REQUIRE(g.MHDCT_ConvertEnergyToSpecificC() == SUCCESS);
  REQUIRE(g.AccessTotalEnergy() == te);
  REQUIRE(g.IsSlabOwnedBaryonPtr(g.AccessTotalEnergy()));
  REQUIRE(std::fabs(static_cast<double>(te[5] - Real(7.5))) < 1e-5);
  REQUIRE(g.MHDCT_ConvertEnergyToConservedC() == SUCCESS);
  REQUIRE(g.AccessTotalEnergy() == te);
  REQUIRE(std::fabs(static_cast<double>(te[5] - Real(15.0))) < 1e-5);

  // Test ClearAvgElectricField does not corrupt MHDFieldSlab.
  REQUIRE(g.ClearAvgElectricField() == SUCCESS);

  // Test CopyBaryonFieldToOldBaryonField allocates 128B-padded OldBaryonSlab.
  REQUIRE(g.CopyBaryonFieldToOldBaryonField() == SUCCESS);
  REQUIRE(g.GetOldBaryonFieldStride() == expected_stride);
  REQUIRE(g.GetOldBaryonSlabHost() != nullptr);
  REQUIRE(reinterpret_cast<std::uintptr_t>(g.GetOldBaryonSlabHost()) %
              enzo::target::kSlabAlignBytes ==
          0);
  REQUIRE(g.GetOldBaryonSlabHost()[0] == Real(2.0));
  REQUIRE(g.GetOldBaryonSlabHost()[expected_stride + 5] == Real(15.0));

  // Test AddFields dynamically grows BaryonSlab while preserving existing data and alignment.
  int extra_types[2] = {Metallicity, ExtraType0};
  REQUIRE(g.AddFields(extra_types, 2) == SUCCESS);
  REQUIRE(g.ReturnNumberOfBaryonFields() == 10);
  REQUIRE(g.AccessDensity() == g.GetBaryonSlabHost());
  REQUIRE(g.AccessTotalEnergy() == g.GetBaryonSlabHost() + expected_stride);
  REQUIRE(g.AccessMetallicity() == g.GetBaryonSlabHost() + 8 * expected_stride);
  REQUIRE(g.AccessExtraType0() == g.GetBaryonSlabHost() + 9 * expected_stride);
  REQUIRE(g.AccessDensity()[0] == Real(2.0));
  REQUIRE(std::fabs(static_cast<double>(g.AccessTotalEnergy()[5] - Real(15.0))) < 1e-5);

  // Test DeleteObsoleteFields frees safely without heap corruption and repacks contiguously.
  int obs[1] = {Metallicity};
  REQUIRE(g.DeleteObsoleteFields(obs, 1) == SUCCESS);
  REQUIRE(g.ReturnNumberOfBaryonFields() == 9);
  REQUIRE(g.AccessDensity() == g.GetBaryonSlabHost());
  REQUIRE(g.AccessExtraType0() == g.GetBaryonSlabHost() + 8 * expected_stride);
  REQUIRE(g.IsSlabOwnedBaryonPtr(g.AccessExtraType0()));
  REQUIRE(std::fabs(static_cast<double>(g.AccessTotalEnergy()[5] - Real(15.0))) < 1e-5);

  // Test freeing an out-of-slab scratch slot and an in-slab slot cleanly.
  g.FreeBaryonFieldSlot(8);
  REQUIRE(g.AccessExtraType0() == NULL);

  g.DeleteAllFields();
  REQUIRE(g.GetBaryonSlabHost() == NULL);
  REQUIRE(g.GetOldBaryonSlabHost() == NULL);
  REQUIRE(g.GetMHDSlabHost() == NULL);

  HydroMethod = PPM_DirectEuler;
  HydroMethod = PPM_DirectEuler;
}

void TestResidencyAndDualExec() {
  int dims[3] = {22, 14, 14};
  FLOAT left[3] = {0.0, 0.0, 0.0};
  FLOAT right[3] = {1.0, 1.0, 1.0};
  const int size = dims[0] * dims[1] * dims[2];
  const int stride = grid::ComputePaddedFieldStride(size);

  HydroMethod = PPM_DirectEuler;
  HydroMethod = PPM_DirectEuler;
  NumberOfGhostZones = 3;

  // --- 1. Native CPU mode (zero transfers even in offload builds) ---
  enzo::target::set_device_mode(enzo::target::DeviceMode::kCpu, 0);
  REQUIRE(!enzo::target::gpu_active());

  enzo::device_pool::reset_stats();
  {
    grid g_cpu;
    g_cpu.PrepareGrid(3, dims, left, right, 0);
    int ftypes[2] = {Density, TotalEnergy};
    REQUIRE(g_cpu.AddFields(ftypes, 2) == SUCCESS);

    Real *h_slab = g_cpu.GetBaryonSlabHost();
    for (int i = 0; i < size; ++i) {
      h_slab[i] = Real(-1.0) * Real(1 + (i % 7));
      h_slab[stride + i] = Real(2.0) + Real(i % 5);
    }

    g_cpu.RequireOnDevice(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
    g_cpu.RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
    const enzo::device_pool::PoolStats st_cpu = enzo::device_pool::stats();
    REQUIRE(st_cpu.h2d_bytes == 0);
    REQUIRE(st_cpu.d2h_bytes == 0);

    // Run parallel_for_1d, parallel_reduce_min, parallel_reduce_sum, and for_each_brick on CPU.
    enzo::exec::ExecPolicy pol;
    pol.min_parallel_work = 128;
    enzo::exec::parallel_for_1d(size, pol, ScaleAndShiftKernel{h_slab, Real(2.0), Real(0.5)});
    const Real min_v =
        enzo::exec::parallel_reduce_min(size, Real(1e30), pol, MinValueKernel{h_slab});
    REQUIRE(std::fabs(static_cast<double>(min_v - Real(2.5))) < 1e-5);

    std::vector<enzo::exec::BrickDescriptor> bricks;
    for (int k = 0; k < dims[2]; k += 7) {
      for (int j = 0; j < dims[1]; j += 7) {
        bricks.push_back(enzo::exec::BrickDescriptor{1, 0, j, k, dims[0], 7, 7});
      }
    }
    std::int32_t h_err = 0;
    enzo::exec::BrickView bv;
    bv.h_bricks = bricks.data();
    bv.d_bricks = nullptr;
    bv.num_bricks = static_cast<int>(bricks.size());
    bv.total_cells = size;
    bv.h_err_flag = &h_err;
    bv.d_err_flag = nullptr;

    enzo::exec::for_each_brick<TileScratch>(
        bv, pol, BrickAccumKernel{h_slab, stride, dims[0], dims[1], Real(3.0)});
    REQUIRE(h_err == 0);
    const double cpu_sum =
        enzo::exec::parallel_reduce_sum(size, 0.0, pol, SumValueKernel{h_slab + stride});
    double expected_sum = 0.0;
    for (int i = 0; i < size; ++i) {
      expected_sum += static_cast<double>(Real(3.0) * (Real(2.0) + Real(i % 5)) + Real(1.0));
    }
    REQUIRE(std::fabs(cpu_sum - expected_sum) < 1e-3 * expected_sum);
  }

  // --- 2. OpenMP Target Offload mode (discrete dirty-bit & D2D verification) ---
  if (enzo::target::offload_compiled()) {
    const enzo::target::DeviceMode target_mode = (enzo::target::num_devices() > 0)
                                                     ? enzo::target::DeviceMode::kGpu
                                                     : enzo::target::DeviceMode::kHostTargetTest;
    enzo::target::set_device_mode(target_mode, 0);
    REQUIRE(enzo::target::gpu_active());
    REQUIRE(enzo::device_pool::warmup_device());

    {
      const std::size_t z_elems = 259;
      const std::size_t z_bytes = z_elems * sizeof(Real);
      std::vector<Real> h_zero_buf(z_elems, Real(42.0));
      void *d_zero_buf = enzo::device_pool::alloc_device_slab(z_bytes);
      REQUIRE(d_zero_buf != nullptr);
      enzo::device_pool::memcpy_h2d(d_zero_buf, h_zero_buf.data(), z_bytes);
      enzo::device_pool::zero_device_slab(d_zero_buf, z_bytes);
      enzo::device_pool::memcpy_d2h(h_zero_buf.data(), d_zero_buf, z_bytes);
      for (std::size_t i = 0; i < z_elems; ++i) {
        REQUIRE(h_zero_buf[i] == Real(0.0));
      }
      enzo::device_pool::free_device_slab(d_zero_buf, z_bytes);
    }

    enzo::device_pool::trim_free_caches();
    enzo::device_pool::reset_stats();

    const std::size_t expected_baryon_bytes =
        static_cast<std::size_t>(2) * static_cast<std::size_t>(stride) * sizeof(Real);
    double ref_sum = 0.0;

    {
      grid g_dev;
      g_dev.PrepareGrid(3, dims, left, right, 0);
      int ftypes[2] = {Density, TotalEnergy};
      REQUIRE(g_dev.AddFields(ftypes, 2) == SUCCESS);

      Real *h_slab = g_dev.GetBaryonSlabHost();
      for (int i = 0; i < size; ++i) {
        h_slab[i] = Real(-1.0) * Real(1 + (i % 7));
        h_slab[stride + i] = Real(2.0) + Real(i % 5);
        ref_sum += static_cast<double>(Real(3.0) * (Real(2.0) + Real(i % 5)) + Real(1.0));
      }

      if (!enzo::target::unified_memory_compiled()) {
        REQUIRE(g_dev.GetDeviceState().residency(enzo::target::FieldGroupIndex::kBaryons) ==
                enzo::target::Residency::kHostValid);
      }

      // First read-only sync -> exactly 1 H2D transfer (0 under USM).
      g_dev.RequireOnDevice(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
      REQUIRE(g_dev.GetDeviceBaryonSlab() != nullptr);
      REQUIRE(g_dev.GetDeviceState().residency(enzo::target::FieldGroupIndex::kBaryons) ==
              enzo::target::Residency::kBothValid);
      enzo::device_pool::PoolStats st = enzo::device_pool::stats();
      if (!enzo::target::unified_memory_compiled()) {
        REQUIRE(st.h2d_calls == 1);
        REQUIRE(st.h2d_bytes == expected_baryon_bytes);
        REQUIRE(st.d2h_calls == 0);
      } else {
        REQUIRE(st.h2d_calls == 0);
      }

      // Redundant ReadOnly syncs on device and host -> 0 extra transfers.
      g_dev.RequireOnDevice(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
      g_dev.RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
      st = enzo::device_pool::stats();
      if (!enzo::target::unified_memory_compiled()) {
        REQUIRE(st.h2d_calls == 1);
        REQUIRE(st.d2h_calls == 0);
      }

      // Transition to ReadWrite on device -> 0 extra H2D copies, host becomes dirty.
      g_dev.RequireOnDevice(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
      st = enzo::device_pool::stats();
      if (!enzo::target::unified_memory_compiled()) {
        REQUIRE(st.h2d_calls == 1);
        REQUIRE(g_dev.GetDeviceState().residency(enzo::target::FieldGroupIndex::kBaryons) ==
                enzo::target::Residency::kDeviceValid);
      }

      // Execute target kernels on device slab.
      Real *d_slab = g_dev.GetDeviceBaryonSlab();
      enzo::exec::ExecPolicy pol;
      enzo::exec::parallel_for_1d(size, pol, ScaleAndShiftKernel{d_slab, Real(2.0), Real(0.5)});
      const Real dev_min =
          enzo::exec::parallel_reduce_min(size, Real(1e30), pol, MinValueKernel{d_slab});
      REQUIRE(std::fabs(static_cast<double>(dev_min - Real(2.5))) < 1e-5);

      std::vector<enzo::exec::BrickDescriptor> bricks;
      for (int k = 0; k < dims[2]; k += 7) {
        for (int j = 0; j < dims[1]; j += 7) {
          bricks.push_back(enzo::exec::BrickDescriptor{1, 0, j, k, dims[0], 7, 7});
        }
      }
      const std::size_t brick_bytes = bricks.size() * sizeof(enzo::exec::BrickDescriptor);
      enzo::exec::BrickDescriptor *d_bricks =
          enzo::target::unified_memory_compiled()
              ? bricks.data()
              : static_cast<enzo::exec::BrickDescriptor *>(
                    enzo::device_pool::alloc_device_slab(brick_bytes));
      std::int32_t h_err = 0;
      std::int32_t *d_err = enzo::target::unified_memory_compiled()
                                ? &h_err
                                : static_cast<std::int32_t *>(
                                      enzo::device_pool::alloc_device_slab(sizeof(std::int32_t)));
      if (!enzo::target::unified_memory_compiled()) {
        enzo::device_pool::memcpy_h2d(d_bricks, bricks.data(), brick_bytes);
        enzo::device_pool::memcpy_h2d(d_err, &h_err, sizeof(std::int32_t));
      }

      enzo::exec::BrickView bv;
      bv.h_bricks = bricks.data();
      bv.d_bricks = d_bricks;
      bv.num_bricks = static_cast<int>(bricks.size());
      bv.total_cells = size;
      bv.h_err_flag = &h_err;
      bv.d_err_flag = d_err;

      enzo::exec::for_each_brick<TileScratch>(
          bv, pol, BrickAccumKernel{d_slab, stride, dims[0], dims[1], Real(3.0)});
      if (!enzo::target::unified_memory_compiled()) {
        enzo::device_pool::memcpy_d2h(&h_err, d_err, sizeof(std::int32_t));
        enzo::device_pool::free_device_slab(d_bricks, brick_bytes);
        enzo::device_pool::free_device_slab(d_err, sizeof(std::int32_t));
      }
      REQUIRE(h_err == 0);

      const double dev_sum =
          enzo::exec::parallel_reduce_sum(size, 0.0, pol, SumValueKernel{d_slab + stride});
      REQUIRE(std::fabs(dev_sum - ref_sum) < 1e-3 * ref_sum);

      // Verify D2D CopyBaryonFieldToOldBaryonField uses kWriteOverwrite (0 H2D, 0 D2H, 1 D2D).
      const enzo::device_pool::PoolStats before_copy = enzo::device_pool::stats();
      REQUIRE(g_dev.CopyBaryonFieldToOldBaryonField() == SUCCESS);
      const enzo::device_pool::PoolStats after_copy = enzo::device_pool::stats();
      if (!enzo::target::unified_memory_compiled()) {
        REQUIRE(after_copy.h2d_calls == before_copy.h2d_calls);
        REQUIRE(after_copy.d2h_calls == before_copy.d2h_calls);
        REQUIRE(after_copy.d2d_calls == before_copy.d2d_calls + 1);
        REQUIRE(g_dev.GetDeviceState().residency(enzo::target::FieldGroupIndex::kOldBaryons) ==
                enzo::target::Residency::kDeviceValid);
      }

      // Lazy checkpoint sync to host (ReadOnly) -> 1 D2H transfer, state returns to kBothValid.
      const enzo::device_pool::PoolStats before_ckpt = enzo::device_pool::stats();
      g_dev.RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
      const enzo::device_pool::PoolStats after_ckpt = enzo::device_pool::stats();
      if (!enzo::target::unified_memory_compiled()) {
        REQUIRE(after_ckpt.d2h_calls == before_ckpt.d2h_calls + 1);
        REQUIRE(after_ckpt.d2h_bytes == before_ckpt.d2h_bytes + expected_baryon_bytes);
        REQUIRE(g_dev.GetDeviceState().residency(enzo::target::FieldGroupIndex::kBaryons) ==
                enzo::target::Residency::kBothValid);
      }
      REQUIRE(std::fabs(static_cast<double>(h_slab[0] - Real(2.5))) < 1e-5);
      REQUIRE(std::fabs(static_cast<double>(h_slab[stride] - Real(7.0))) < 1e-5);

      // Next GPU step after checkpoint sync incurs 0 H2D re-uploads!
      g_dev.RequireOnDevice(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
      REQUIRE(enzo::device_pool::stats().h2d_calls == after_ckpt.h2d_calls);
    }

    // Verify device pool reuse on a second identical grid.
    if (!enzo::target::unified_memory_compiled()) {
      const enzo::device_pool::PoolStats before_reuse = enzo::device_pool::stats();
      grid g_reuse;
      g_reuse.PrepareGrid(3, dims, left, right, 0);
      int ftypes[2] = {Density, TotalEnergy};
      REQUIRE(g_reuse.AddFields(ftypes, 2) == SUCCESS);
      g_reuse.RequireOnDevice(enzo::target::kBaryons, enzo::target::AccessMode::kWriteOverwrite);
      const enzo::device_pool::PoolStats after_reuse = enzo::device_pool::stats();
      REQUIRE(after_reuse.dev_pool_hits >= before_reuse.dev_pool_hits + 1);
      REQUIRE(after_reuse.h2d_calls == before_reuse.h2d_calls);
    }
  }
}

void RunPhase0Benchmark() {
  // Realistic single AMR patch: 64^3 active + 3 ghost zones per face = 70^3 cells x 6 fields.
  int dims[3] = {70, 70, 70};
  FLOAT left[3] = {0.0, 0.0, 0.0};
  FLOAT right[3] = {1.0, 1.0, 1.0};
  const int size = dims[0] * dims[1] * dims[2];
  const int nfields = 6;
  const int stride = grid::ComputePaddedFieldStride(size);
  const std::size_t slab_bytes =
      static_cast<std::size_t>(nfields) * static_cast<std::size_t>(stride) * sizeof(Real);
  const int n_iters = 20;

  HydroMethod = PPM_DirectEuler;
  HydroMethod = PPM_DirectEuler;
  NumberOfGhostZones = 3;

  grid g;
  g.PrepareGrid(3, dims, left, right, 0);
  int ftypes[6] = {Density, TotalEnergy, InternalEnergy, Velocity1, Velocity2, Velocity3};
  REQUIRE(g.AddFields(ftypes, nfields) == SUCCESS);

  Real *h_slab = g.GetBaryonSlabHost();
  for (int f = 0; f < nfields; ++f) {
    Real *ptr = h_slab + static_cast<std::size_t>(f) * static_cast<std::size_t>(stride);
    for (int i = 0; i < size; ++i) {
      ptr[i] = Real(1.0) + Real((i + f) % 13) * Real(0.01);
    }
  }

  // Partition all 6 fields into uniform bricks of size (35 x 7 x 7) <= 64 cells in x.
  std::vector<enzo::exec::BrickDescriptor> bricks;
  for (int f = 0; f < nfields; ++f) {
    for (int k = 0; k < dims[2]; k += 7) {
      for (int j = 0; j < dims[1]; j += 7) {
        for (int i = 0; i < dims[0]; i += 35) {
          bricks.push_back(enzo::exec::BrickDescriptor{f, i, j, k, 35, 7, 7});
        }
      }
    }
  }

  const bool use_gpu = enzo::target::gpu_active();
  const int threads = enzo_omp::max_threads();
  std::printf(
      "\n=== Phase 0 Benchmark (70^3 x 6 fields, Real=%d-bit, Slab=%.2f MiB, bricks=%zu) ===\n",
      enzo::real_bits, static_cast<double>(slab_bytes) / (1024.0 * 1024.0), bricks.size());
  std::printf("Mode: %s (gpu_active=%d, device=%d, num_devices=%d, omp_threads=%d)\n",
              enzo::target::device_mode_name(), use_gpu ? 1 : 0, enzo::target::target_device(),
              enzo::target::num_devices(), threads);

  enzo::device_pool::trim_free_caches();
  enzo::device_pool::reset_stats();

  enzo::exec::ExecPolicy pol;
  std::int32_t h_err = 0;
  enzo::exec::BrickDescriptor *d_bricks = nullptr;
  std::int32_t *d_err = nullptr;
  const std::size_t brick_bytes = bricks.size() * sizeof(enzo::exec::BrickDescriptor);

  Real *target_slab = h_slab;
  if (use_gpu) {
    // Initial upload (H2D).
    g.RequireOnDevice(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
    target_slab = g.GetDeviceBaryonSlab();
    if (enzo::target::unified_memory_compiled()) {
      d_bricks = bricks.data();
      d_err = &h_err;
    } else {
      d_bricks = static_cast<enzo::exec::BrickDescriptor *>(
          enzo::device_pool::alloc_device_slab(brick_bytes));
      d_err =
          static_cast<std::int32_t *>(enzo::device_pool::alloc_device_slab(sizeof(std::int32_t)));
      enzo::device_pool::memcpy_h2d(d_bricks, bricks.data(), brick_bytes, 0,
                                    enzo::target::FieldGroupIndex::kCount);
      enzo::device_pool::memcpy_h2d(d_err, &h_err, sizeof(std::int32_t), 0,
                                    enzo::target::FieldGroupIndex::kCount);
    }
  }

  enzo::exec::BrickView bv;
  bv.h_bricks = bricks.data();
  bv.d_bricks = d_bricks;
  bv.num_bricks = static_cast<int>(bricks.size());
  bv.total_cells = size * nfields;
  bv.h_err_flag = &h_err;
  bv.d_err_flag = d_err;

  // Warmup
  enzo::exec::for_each_brick<TileScratch>(
      bv, pol, BrickAccumKernel{target_slab, stride, dims[0], dims[1], Real(1.0001)});
  enzo::exec::for_each_brick<TileScratch>(
      bv, pol, BrickComputeDenseKernel{target_slab, stride, dims[0], dims[1]});
  const Real warm_min =
      enzo::exec::parallel_reduce_min(size, Real(1e30), pol, MinValueKernel{target_slab});
  REQUIRE(warm_min > Real(0.0));
  REQUIRE(g.CopyBaryonFieldToOldBaryonField() == SUCCESS);

  const enzo::device_pool::PoolStats st_before_loop = enzo::device_pool::stats();

  const auto t0 = std::chrono::steady_clock::now();
  Real last_min = Real(0.0);
  for (int it = 0; it < n_iters; ++it) {
    g.RequireOnDevice(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
    enzo::exec::for_each_brick<TileScratch>(
        bv, pol, BrickAccumKernel{target_slab, stride, dims[0], dims[1], Real(0.9999)});
    last_min = enzo::exec::parallel_reduce_min(size, Real(1e30), pol, MinValueKernel{target_slab});
    REQUIRE(g.CopyBaryonFieldToOldBaryonField() == SUCCESS);
  }
  const double mem_loop_s =
      std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
  REQUIRE(last_min > Real(0.0));

  const auto t_alu0 = std::chrono::steady_clock::now();
  for (int it = 0; it < n_iters; ++it) {
    g.RequireOnDevice(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
    enzo::exec::for_each_brick<TileScratch>(
        bv, pol, BrickComputeDenseKernel{target_slab, stride, dims[0], dims[1]});
  }
  const double alu_loop_s =
      std::chrono::duration<double>(std::chrono::steady_clock::now() - t_alu0).count();

  const enzo::device_pool::PoolStats st_after_loop = enzo::device_pool::stats();
  // Steady-state GPU iterations must perform zero H2D or D2H transfers!
  REQUIRE(st_after_loop.h2d_bytes == st_before_loop.h2d_bytes);
  REQUIRE(st_after_loop.d2h_bytes == st_before_loop.d2h_bytes);

  // Final checkpoint readback (1 D2H transfer).
  g.RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
  if (use_gpu && !enzo::target::unified_memory_compiled()) {
    enzo::device_pool::free_device_slab(d_bricks, brick_bytes);
    enzo::device_pool::free_device_slab(d_err, sizeof(std::int32_t));
  }

  const double mem_ms_per_iter = (mem_loop_s * 1e3) / n_iters;
  // Each memory-bound iter touches: BrickAccum (R+W 6 fields), MinReduce (R 1 field),
  // CopyToOld (R+W 6 fields)
  const double bytes_per_iter = static_cast<double>(size) * static_cast<double>(sizeof(Real)) *
                                (2.0 * nfields + 1.0 + 2.0 * nfields);
  const double eff_gbs = (bytes_per_iter * n_iters * 1e-9) / mem_loop_s;
  const double mem_mcells_s = (static_cast<double>(size) * n_iters * 1e-6) / mem_loop_s;

  const double alu_ms_per_iter = (alu_loop_s * 1e3) / n_iters;
  const double alu_mcells_s =
      (static_cast<double>(size) * static_cast<double>(nfields) * n_iters * 1e-6) / alu_loop_s;

  std::printf(
      "[BENCH_MEM] %d iters: %.3f ms/iter | %.2f Mcells/s | %.2f GB/s effective | "
      "steady-state H2D/D2H = 0 B\n",
      n_iters, mem_ms_per_iter, mem_mcells_s, eff_gbs);
  std::printf("[BENCH_ALU] %d iters: %.3f ms/iter | %.2f Mfield-cells/s (Real=%d-bit)\n", n_iters,
              alu_ms_per_iter, alu_mcells_s, enzo::real_bits);
  enzo::device_pool::print_transfer_report(mem_loop_s + alu_loop_s);
}

void TestPersistentDeviceBufferAndEvictDiscard() {
  /* C12: PersistentDeviceBuffer must work cleanly under both discrete and USM builds. */
  if (enzo::target::gpu_active() || enzo::target::unified_memory_compiled()) {
    enzo::staging::PersistentDeviceBuffer pbuf;
    std::vector<std::uint32_t> src(64, 0x12345678u);
    pbuf.upload(src.data(), src.size() * sizeof(std::uint32_t));
    REQUIRE(pbuf.raw() != nullptr);
    REQUIRE(pbuf.capacity() >= src.size() * sizeof(std::uint32_t));
    pbuf.zero(src.size() * sizeof(std::uint32_t));
    pbuf.release();
    REQUIRE(pbuf.empty());
  }

  /* C13: evict_to_host(..., discard_device=true) on a kDeviceValid slot must not mark stale host
     as kHostValid. */
  enzo::GridDeviceState st;
  const std::size_t bytes = 4096;
  void *h_slab = enzo::device_pool::alloc_host_slab(bytes);
  REQUIRE(h_slab != nullptr);
  st.mark_host_allocated(enzo::target::FieldGroupIndex::kBaryons, h_slab, bytes);
  if (enzo::target::gpu_active() && !enzo::target::unified_memory_compiled()) {
    st.require_on_device(enzo::target::FieldGroupIndex::kBaryons,
                         enzo::target::AccessMode::kWriteOverwrite, h_slab, bytes);
    REQUIRE(st.residency(enzo::target::FieldGroupIndex::kBaryons) ==
            enzo::target::Residency::kDeviceValid);
    st.evict_to_host(enzo::target::FieldGroupIndex::kBaryons, h_slab, bytes, 0,
                     /*discard_device=*/true);
    REQUIRE(st.residency(enzo::target::FieldGroupIndex::kBaryons) ==
            enzo::target::Residency::kUnallocated);
  }
  enzo::device_pool::free_host_slab(h_slab, bytes);
}

void TestClampedD2HAndConcurrentReadOnly() {
  const std::size_t small_n = 16;
  const std::size_t big_n = 64;
  const std::size_t small_bytes = small_n * sizeof(Real);
  const std::size_t big_bytes = big_n * sizeof(Real);
  Real *buf = static_cast<Real *>(enzo::device_pool::alloc_host_slab(big_bytes));
  if (!buf) {
    std::fprintf(stderr, "FAIL: alloc_host_slab returned null\n");
    std::abort();
  }

  for (std::size_t i = 0; i < small_n; ++i) {
    buf[i] = static_cast<Real>(i + 1);
  }
  for (std::size_t i = small_n; i < big_n; ++i) {
    buf[i] = Real(777.0);
  }

  {
    enzo::GridDeviceState state;
    state.mark_host_allocated(enzo::target::FieldGroupIndex::kBaryons, buf, small_bytes);
    state.require_on_device(enzo::target::FieldGroupIndex::kBaryons,
                            enzo::target::AccessMode::kReadWrite, buf, small_bytes);

    if (enzo::target::gpu_active() && !enzo::target::unified_memory_compiled()) {
      if (state.device_bytes(enzo::target::FieldGroupIndex::kBaryons) != small_bytes) {
        std::fprintf(stderr, "FAIL: unexpected device_bytes=%zu\n",
                     state.device_bytes(enzo::target::FieldGroupIndex::kBaryons));
        std::abort();
      }
      for (std::size_t i = 0; i < small_n; ++i) {
        buf[i] = Real(-99.0);
      }
      for (std::size_t i = small_n; i < big_n; ++i) {
        buf[i] = Real(777.0);
      }
      // Requesting big_bytes (> d_bytes_) must clamp D2H copy to small_bytes.
      state.require_on_host(enzo::target::FieldGroupIndex::kBaryons,
                            enzo::target::AccessMode::kReadOnly, buf, big_bytes);
      for (std::size_t i = 0; i < small_n; ++i) {
        if (buf[i] != static_cast<Real>(i + 1)) {
          std::fprintf(stderr, "FAIL: require_on_host clamped D2H mismatch at %zu\n", i);
          std::abort();
        }
      }
      for (std::size_t i = small_n; i < big_n; ++i) {
        if (buf[i] != Real(777.0)) {
          std::fprintf(stderr, "FAIL: require_on_host overwrote past d_bytes_ at %zu\n", i);
          std::abort();
        }
      }

      // Transition back to kDeviceValid and verify clamped evict_to_host.
      state.require_on_device(enzo::target::FieldGroupIndex::kBaryons,
                              enzo::target::AccessMode::kReadWrite, buf, small_bytes);
      for (std::size_t i = 0; i < small_n; ++i) {
        buf[i] = Real(-55.0);
      }
      for (std::size_t i = small_n; i < big_n; ++i) {
        buf[i] = Real(888.0);
      }
      state.evict_to_host(enzo::target::FieldGroupIndex::kBaryons, buf, big_bytes, 0, false);
      if (state.device_bytes(enzo::target::FieldGroupIndex::kBaryons) != 0) {
        std::fprintf(stderr, "FAIL: evict_to_host left nonzero device_bytes\n");
        std::abort();
      }
      for (std::size_t i = 0; i < small_n; ++i) {
        if (buf[i] != static_cast<Real>(i + 1)) {
          std::fprintf(stderr, "FAIL: evict_to_host clamped D2H mismatch at %zu\n", i);
          std::abort();
        }
      }
      for (std::size_t i = small_n; i < big_n; ++i) {
        if (buf[i] != Real(888.0)) {
          std::fprintf(stderr, "FAIL: evict_to_host overwrote past d_bytes_ at %zu\n", i);
          std::abort();
        }
      }
    }
    state.release_all();
  }
  enzo::device_pool::free_host_slab(buf, big_bytes);

  // Concurrent OpenMP RequireOnHost(..., kReadOnly) thread-safety test.
  grid g;
  int dims[3] = {8, 8, 8};
  FLOAT left[3] = {0.0, 0.0, 0.0};
  FLOAT right[3] = {1.0, 1.0, 1.0};
  g.PrepareGrid(3, dims, left, right, 0);
  g.SetProcessorNumber(0);
  int ftypes[1] = {Density};
  g.AddFields(ftypes, 1);
  Real *dens = g.AccessDensity();
  const int ncells = dims[0] * dims[1] * dims[2];
  for (int i = 0; i < ncells; ++i) {
    dens[i] = Real(1.0) + static_cast<Real>(i);
  }
  g.RequireOnDevice(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);

  int err = 0;
#ifdef _OPENMP
#pragma omp parallel for reduction(+ : err) num_threads(4)
#endif
  for (int t = 0; t < 16; ++t) {
    g.RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
    const Real *d_host = g.AccessDensity();
    for (int i = 0; i < ncells; ++i) {
      if (d_host[i] != Real(1.0) + static_cast<Real>(i)) {
        err += 1;
        break;
      }
    }
  }
  if (err != 0) {
    std::fprintf(stderr, "FAIL: concurrent RequireOnHost observed corrupted data\n");
    std::abort();
  }
  g.DeleteAllFields();
  std::printf("[PASS] Clamped D2H & concurrent RequireOnHost kReadOnly\n");
}

void TestSlabCapacityGrowthTailResidency() {
  const std::size_t small_n = 512;
  const std::size_t big_n = 2048;
  const std::size_t small_bytes = small_n * sizeof(Real);
  const std::size_t big_bytes = big_n * sizeof(Real);
  Real *buf = static_cast<Real *>(enzo::device_pool::alloc_host_slab(big_bytes));
  if (!buf) {
    std::fprintf(stderr, "FAIL: alloc_host_slab returned null\n");
    std::abort();
  }

  for (std::size_t i = 0; i < big_n; ++i) {
    buf[i] = static_cast<Real>(100 + i);
  }

  {
    enzo::GridDeviceState state;
    // Case 1: kBothValid slab growth must preserve prefix and upload host tail.
    state.mark_host_allocated(enzo::target::FieldGroupIndex::kBaryons, buf, small_bytes);
    void *d_small = state.require_on_device(enzo::target::FieldGroupIndex::kBaryons,
                                            enzo::target::AccessMode::kReadOnly, buf, small_bytes);
    void *d_big = state.require_on_device(enzo::target::FieldGroupIndex::kBaryons,
                                          enzo::target::AccessMode::kReadOnly, buf, big_bytes);
    if (enzo::target::gpu_active()) {
      if (!d_small || !d_big) {
        std::fprintf(stderr, "FAIL: require_on_device returned null\n");
        std::abort();
      }
      if (!enzo::target::unified_memory_compiled()) {
        std::vector<Real> check(big_n, Real(-1.0));
        enzo::device_pool::memcpy_d2h(check.data(), d_big, big_bytes);
        for (std::size_t i = 0; i < big_n; ++i) {
          if (check[i] != static_cast<Real>(100 + i)) {
            std::fprintf(stderr, "FAIL: kBothValid growth mismatch at %zu\n", i);
            std::abort();
          }
        }
      }
    } else if (d_small != nullptr || d_big != nullptr) {
      std::fprintf(stderr, "FAIL: inactive GPU require_on_device returned non-null\n");
      std::abort();
    }
    state.release_all();
  }

  for (std::size_t i = 0; i < small_n; ++i) {
    buf[i] = static_cast<Real>(500 + i);
  }
  for (std::size_t i = small_n; i < big_n; ++i) {
    buf[i] = static_cast<Real>(999.0);
  }

  {
    enzo::GridDeviceState state;
    // Case 2: kDeviceValid slab growth must keep prefix and zero-fill device tail.
    state.mark_host_allocated(enzo::target::FieldGroupIndex::kBaryons, buf, small_bytes);
    state.require_on_device(enzo::target::FieldGroupIndex::kBaryons,
                            enzo::target::AccessMode::kReadWrite, buf, small_bytes);
    for (std::size_t i = 0; i < big_n; ++i) {
      buf[i] = static_cast<Real>(999.0);
    }
    void *d_big = state.require_on_device(enzo::target::FieldGroupIndex::kBaryons,
                                          enzo::target::AccessMode::kReadWrite, buf, big_bytes);
    if (enzo::target::gpu_active()) {
      if (!d_big) {
        std::fprintf(stderr, "FAIL: kDeviceValid require_on_device returned null\n");
        std::abort();
      }
      if (!enzo::target::unified_memory_compiled()) {
        std::vector<Real> check(big_n, Real(-1.0));
        enzo::device_pool::memcpy_d2h(check.data(), d_big, big_bytes);
        for (std::size_t i = 0; i < small_n; ++i) {
          if (check[i] != static_cast<Real>(500 + i)) {
            std::fprintf(stderr, "FAIL: kDeviceValid growth prefix clobbered at %zu\n", i);
            std::abort();
          }
        }
        for (std::size_t i = small_n; i < big_n; ++i) {
          if (check[i] != Real(0.0)) {
            std::fprintf(stderr, "FAIL: kDeviceValid growth tail non-zero at %zu\n", i);
            std::abort();
          }
        }
      }
    } else if (d_big != nullptr) {
      std::fprintf(stderr, "FAIL: inactive GPU kDeviceValid returned non-null\n");
      std::abort();
    }
    state.release_all();
  }
  enzo::device_pool::free_host_slab(buf, big_bytes);

  // Verify grid slab growth via EnsureBaryonSlabCapacity preserves fields & clears new slots.
  grid g;
  int dims[3] = {8, 8, 8};
  FLOAT left[3] = {0.0, 0.0, 0.0};
  FLOAT right[3] = {1.0, 1.0, 1.0};
  g.PrepareGrid(3, dims, left, right, 0);
  g.SetProcessorNumber(0);
  int ftypes[1] = {Density};
  g.AddFields(ftypes, 1);
  Real *dens = g.AccessDensity();
  const int ncells = dims[0] * dims[1] * dims[2];
  for (int i = 0; i < ncells; ++i) {
    dens[i] = Real(2.5);
  }
  g.EnsureBaryonSlabCapacity(3, ncells, 1);
  dens = g.AccessDensity();
  const Real *slab = g.GetBaryonSlabHost();
  const int stride = g.GetBaryonFieldStride();
  for (int i = 0; i < ncells; ++i) {
    if (dens[i] != Real(2.5) || slab[stride + i] != Real(0.0) ||
        slab[2 * stride + i] != Real(0.0)) {
      std::fprintf(stderr, "FAIL: EnsureBaryonSlabCapacity growth corrupted slot values\n");
      std::abort();
    }
  }
  g.FreeBaryonFieldSlot(2);
  g.FreeBaryonFieldSlot(1);
  g.DeleteAllFields();
  std::printf("[PASS] Slab capacity growth tail residency (C-R3-1 & Y-R3-6)\n");
}

void TestPoolHysteresisAndConcurrentShards() {
  // Verify low-water / high-water hysteresis avoids ping-ponging.
  const std::size_t tot = 1000ull * 1024ull * 1024ull;
  bool evicting = false;
  REQUIRE(!enzo::device_pool::should_pressure_evict_old_fields(
      1, 300ull * 1024ull * 1024ull, tot, 64ull * 1024ull * 1024ull, 1ull, true, 200, &evicting));
  REQUIRE(!evicting);
  REQUIRE(enzo::device_pool::should_pressure_evict_old_fields(
      1, 150ull * 1024ull * 1024ull, tot, 64ull * 1024ull * 1024ull, 1ull, true, 200, &evicting));
  REQUIRE(evicting);
  // Between low (200 MB) and high (400 MB), stays evicting.
  REQUIRE(enzo::device_pool::should_pressure_evict_old_fields(
      1, 300ull * 1024ull * 1024ull, tot, 64ull * 1024ull * 1024ull, 1ull, true, 200, &evicting));
  REQUIRE(evicting);
  // Above high-water (400 MB), clears eviction flag.
  REQUIRE(!enzo::device_pool::should_pressure_evict_old_fields(
      1, 450ull * 1024ull * 1024ull, tot, 64ull * 1024ull * 1024ull, 1ull, true, 200, &evicting));
  REQUIRE(!evicting);

  // Y-R2-1: Verify VramInfoCache forces a fresh query on >= 256 MiB requests, cumulative
  // >= 256 MiB delta, and invalidate(), without letting the locked re-check serve stale data.
  {
    enzo::device_pool::VramInfoCache cache;
    std::size_t refresh_count = 0;
    std::size_t mock_free = 1024ull * 1024ull * 1024ull;
    const std::size_t mock_tot = 4096ull * 1024ull * 1024ull;
    const std::int64_t t0_ns = 1'000'000'000ll;
    auto do_refresh = [&](std::size_t &fb, std::size_t &tb) noexcept {
      ++refresh_count;
      fb = mock_free;
      tb = mock_tot;
      cache.store_fresh(fb, tb, t0_ns + static_cast<std::int64_t>(refresh_count));
      return true;
    };
    std::size_t fb = 0, tb = 0;
    // Prime cache.
    REQUIRE(cache.query_cached(4096, fb, tb, t0_ns, do_refresh));
    REQUIRE(refresh_count == 1 && cache.call_count() == 0);
    // Small request within 10 ms hits cache and increments call_count.
    REQUIRE(cache.query_cached(4096, fb, tb, t0_ns + 1000, do_refresh));
    REQUIRE(refresh_count == 1 && cache.call_count() == 1);
    // Single >= 256 MiB request within 10 ms must NOT return stale cache under info_mtx;
    // it must trigger a fresh query and reset call_count to 0.
    mock_free = 512ull * 1024ull * 1024ull;
    REQUIRE(cache.query_cached(256ull * 1024ull * 1024ull, fb, tb, t0_ns + 2000, do_refresh));
    REQUIRE(refresh_count == 2 && cache.call_count() == 0 && fb == mock_free);
    // Cumulative small requests crossing 256 MiB within 10 ms also force a refresh.
    REQUIRE(cache.query_cached(200ull * 1024ull * 1024ull, fb, tb, t0_ns + 3000, do_refresh));
    REQUIRE(refresh_count == 2 && cache.call_count() == 1);
    mock_free = 256ull * 1024ull * 1024ull;
    REQUIRE(cache.query_cached(64ull * 1024ull * 1024ull, fb, tb, t0_ns + 4000, do_refresh));
    REQUIRE(refresh_count == 3 && cache.call_count() == 0 && fb == mock_free);
    // invalidate() after free forces the next small request within 10 ms to refresh.
    REQUIRE(cache.query_cached(4096, fb, tb, t0_ns + 5000, do_refresh));
    REQUIRE(refresh_count == 3 && cache.call_count() == 1);
    cache.invalidate();
    mock_free = 768ull * 1024ull * 1024ull;
    REQUIRE(cache.query_cached(4096, fb, tb, t0_ns + 6000, do_refresh));
    REQUIRE(refresh_count == 4 && cache.call_count() == 0 && fb == mock_free);
  }
  if (enzo::target::gpu_active()) {
    std::size_t fb = 0, tb = 0;
    if (enzo::device_pool::query_vram_info(&fb, &tb) && tb > 0) {
      REQUIRE(enzo::device_pool::vram_info_cached_call_count() == 0);
      REQUIRE(enzo::device_pool::query_vram_info_cached(4096, &fb, &tb));
      REQUIRE(enzo::device_pool::vram_info_cached_call_count() == 1);
      // >= 256 MiB request within 10 ms must issue a fresh cuMemGetInfo and reset call_count.
      REQUIRE(enzo::device_pool::query_vram_info_cached(256ull * 1024ull * 1024ull, &fb, &tb));
      REQUIRE(enzo::device_pool::vram_info_cached_call_count() == 0);
      REQUIRE(enzo::device_pool::query_vram_info_cached(4096, &fb, &tb));
      REQUIRE(enzo::device_pool::vram_info_cached_call_count() == 1);
      enzo::device_pool::trim_free_caches();
      REQUIRE(enzo::device_pool::query_vram_info_cached(4096, &fb, &tb));
      REQUIRE(enzo::device_pool::vram_info_cached_call_count() == 0);
    }
  }

  // Prefetch helper must be a safe no-op on null and non-managed pointers.
  enzo::device_pool::prefetch_managed_to_device(nullptr, 0);
  int stack_x = 0;
  enzo::device_pool::prefetch_managed_to_device(&stack_x, sizeof(stack_x));

  // Concurrent alloc/free stress across threads (exercises sharded locks).
  const std::size_t n_iters = 64;
  const std::size_t sz = 4096;
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
  for (std::size_t i = 0; i < n_iters; ++i) {
    void *h = enzo::device_pool::alloc_host_slab(sz);
    REQUIRE(h != nullptr);
    enzo::device_pool::free_host_slab(h, sz);
    if (enzo::target::gpu_active()) {
      void *d = enzo::device_pool::alloc_device_slab(sz);
      REQUIRE(d != nullptr);
      enzo::device_pool::prefetch_managed_to_device(d, sz);
      enzo::device_pool::free_device_slab(d, sz);
    }
  }
  std::printf("[PASS] Pool hysteresis, prefetch safety, and concurrent sharded alloc/free\n");
}

void TestDeferredRtZeroingAndCompaction() {
  const auto saved_mode = enzo::target::device_mode();
  std::vector<enzo::target::DeviceMode> modes = {enzo::target::DeviceMode::kCpu};
  if (enzo::target::offload_compiled()) {
    modes.push_back((enzo::target::num_devices() > 0) ? enzo::target::DeviceMode::kGpu
                                                      : enzo::target::DeviceMode::kHostTargetTest);
  }

  int dims[3] = {10, 8, 8};
  FLOAT left[3] = {0.0, 0.0, 0.0};
  FLOAT right[3] = {1.0, 1.0, 1.0};
  const int ncells = dims[0] * dims[1] * dims[2];
  const int stride = grid::ComputePaddedFieldStride(ncells);

  auto poison_host_pool_for_fields = [&](int nfields) {
    const std::size_t elems = static_cast<std::size_t>(nfields) * static_cast<std::size_t>(stride);
    const std::size_t bytes = elems * sizeof(Real);
    Real *p = static_cast<Real *>(enzo::device_pool::alloc_host_slab(bytes));
    REQUIRE(p != nullptr);
    for (std::size_t i = 0; i < elems; ++i) {
      p[i] = Real(777.0);
    }
    enzo::device_pool::free_host_slab(p, bytes);
  };

  for (auto mode : modes) {
    enzo::target::set_device_mode(mode, 0);

    // 1. AddFields deferred RT zeroing -> RepackBaryonSlab & EnsureBaryonSlabCapacity growth.
    poison_host_pool_for_fields(4);
    poison_host_pool_for_fields(6);
    {
      grid g;
      g.PrepareGrid(3, dims, left, right, 0);
      g.SetProcessorNumber(0);
      int base_types[2] = {Density, TotalEnergy};
      REQUIRE(g.AddFields(base_types, 2) == SUCCESS);
      for (int i = 0; i < ncells; ++i) {
        g.AccessDensity()[i] = Real(3.25);
        g.AccessTotalEnergy()[i] = Real(9.5);
      }

      int rt_types[2] = {kphHI, kdissH2I};
      REQUIRE(g.AddFields(rt_types, 2) == SUCCESS);
      REQUIRE(g.ReturnNumberOfBaryonFields() == 4);

      // In-place RepackBaryonSlab must materialize deferred zero RT fields on host.
      g.RepackBaryonSlab(4, ncells);
      const Real *slab4 = g.GetBaryonSlabHost();
      for (int i = 0; i < ncells; ++i) {
        REQUIRE(slab4[i] == Real(3.25));
        REQUIRE(slab4[stride + i] == Real(9.5));
        REQUIRE(slab4[2 * stride + i] == Real(0.0));
        REQUIRE(slab4[3 * stride + i] == Real(0.0));
      }

      // Append another deferred RT field, then grow via EnsureBaryonSlabCapacity.
      poison_host_pool_for_fields(5);
      poison_host_pool_for_fields(7);
      int rt_more[1] = {PhotoGamma};
      REQUIRE(g.AddFields(rt_more, 1) == SUCCESS);
      g.EnsureBaryonSlabCapacity(7, ncells, 5);
      const Real *slab7 = g.GetBaryonSlabHost();
      for (int i = 0; i < ncells; ++i) {
        REQUIRE(slab7[i] == Real(3.25));
        REQUIRE(slab7[stride + i] == Real(9.5));
        REQUIRE(slab7[2 * stride + i] == Real(0.0));
        REQUIRE(slab7[3 * stride + i] == Real(0.0));
        REQUIRE(slab7[4 * stride + i] == Real(0.0));
      }

      if (enzo::target::gpu_active()) {
        g.RequireOnDevice(enzo::target::kBaryons, enzo::target::AccessMode::kReadWrite);
        g.RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
        const Real *after = g.GetBaryonSlabHost();
        for (int i = 0; i < ncells; ++i) {
          REQUIRE(after[i] == Real(3.25));
          REQUIRE(after[2 * stride + i] == Real(0.0));
          REQUIRE(after[4 * stride + i] == Real(0.0));
        }
      }
      g.DeleteAllFields();
    }

    // 2. AddFields deferred RT zeroing -> DeleteObsoleteFields compaction (monotone & repacked).
    poison_host_pool_for_fields(5);
    {
      grid g;
      g.PrepareGrid(3, dims, left, right, 0);
      g.SetProcessorNumber(0);
      int init_types[3] = {Density, Metallicity, TotalEnergy};
      REQUIRE(g.AddFields(init_types, 3) == SUCCESS);
      for (int i = 0; i < ncells; ++i) {
        g.AccessDensity()[i] = Real(1.75);
        g.AccessMetallicity()[i] = Real(0.5);
        g.AccessTotalEnergy()[i] = Real(4.25);
      }
      int rt_types[2] = {kphHI, PhotoGamma};
      REQUIRE(g.AddFields(rt_types, 2) == SUCCESS);

      int obs[1] = {Metallicity};
      REQUIRE(g.DeleteObsoleteFields(obs, 1) == SUCCESS);
      REQUIRE(g.ReturnNumberOfBaryonFields() == 4);

      const Real *h_slab = g.GetBaryonSlabHost();
      for (int i = 0; i < ncells; ++i) {
        REQUIRE(h_slab[0 * stride + i] == Real(1.75));
        REQUIRE(h_slab[1 * stride + i] == Real(4.25));
        REQUIRE(h_slab[2 * stride + i] == Real(0.0));
        REQUIRE(h_slab[3 * stride + i] == Real(0.0));
      }

      if (enzo::target::gpu_active()) {
        g.RequireOnDevice(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
        const Real *d_slab = g.GetDeviceBaryonSlab();
        REQUIRE(d_slab != nullptr);
        const double rt_abs_sum = enzo::exec::parallel_reduce_sum(
            ncells, 0.0, enzo::exec::ExecPolicy{true, 64, 0},
            [d_slab, stride](int i) noexcept -> double {
              return static_cast<double>(enzo::abs(d_slab[2 * stride + i]) +
                                         enzo::abs(d_slab[3 * stride + i]));
            });
        REQUIRE(rt_abs_sum == 0.0);
        g.RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
      }
      g.DeleteAllFields();
    }

    // 3. Legacy BaryonField[] adoption (via RequireOnHost or RequireOnDevice)
    //    while ZeroBaryonFieldHostPendingMask_ != 0 on poisoned host pool memory must materialize
    //    pending zero RT fields before copying into the adopted slab.
    for (int via_device = 0; via_device < 2; ++via_device) {
      if (via_device == 1 && !enzo::target::gpu_active()) {
        continue;
      }
      poison_host_pool_for_fields(4);
      poison_host_pool_for_fields(5);
      grid g;
      g.PrepareGrid(3, dims, left, right, 0);
      g.SetProcessorNumber(0);
      int base_types[2] = {Density, TotalEnergy};
      REQUIRE(g.AddFields(base_types, 2) == SUCCESS);
      for (int i = 0; i < ncells; ++i) {
        g.AccessDensity()[i] = Real(3.25);
        g.AccessTotalEnergy()[i] = Real(7.5);
      }
      int rt_types[2] = {kphHI, kdissH2I};
      REQUIRE(g.AddFields(rt_types, 2) == SUCCESS);

      // Populate a legacy raw `new Real[]` field slot via same-rank CommunicationSendRegion
      // (when USE_MPI is enabled) while slots 2 & 3 still have deferred host zeroing pending.
#ifdef USE_MPI
      int all5_types[5] = {Density, TotalEnergy, kphHI, kdissH2I, Metallicity};
      int nbf5 = 5;
      grid src;
      src.PrepareGrid(3, dims, left, right, 0);
      src.SetProcessorNumber(0);
      REQUIRE(src.AddFields(all5_types, 5) == SUCCESS);
      std::fill_n(src.AccessBaryonField(4), ncells, Real(12.5));
      int zero3[3] = {0, 0, 0};
      const int saved_comm_dir = CommunicationDirection;
      CommunicationDirection = COMMUNICATION_SEND_RECEIVE;
      REQUIRE(src.CommunicationSendRegion(&g, 0, /*SendField=*/4, NEW_ONLY, zero3, dims) ==
              SUCCESS);
      CommunicationDirection = saved_comm_dir;
      g.SetFieldTypes(5, all5_types);
      g.SetNumberOfBaryonFields(nbf5);
      REQUIRE(g.AccessBaryonField(4) != nullptr && !g.IsSlabOwnedBaryonPtr(g.AccessBaryonField(4)));
#endif

      if (via_device == 1) {
        g.RequireOnDevice(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
        const Real *d_slab = g.GetDeviceBaryonSlab();
        REQUIRE(d_slab != nullptr);
        const int nf_chk = g.ReturnNumberOfBaryonFields();
        const double err_sum = enzo::exec::parallel_reduce_sum(
            ncells, 0.0, enzo::exec::ExecPolicy{true, 64, 0},
            [d_slab, stride, nf_chk](int i) noexcept -> double {
              double e = static_cast<double>(enzo::abs(d_slab[0 * stride + i] - Real(3.25)) +
                                             enzo::abs(d_slab[1 * stride + i] - Real(7.5)) +
                                             enzo::abs(d_slab[2 * stride + i]) +
                                             enzo::abs(d_slab[3 * stride + i]));
              if (nf_chk == 5) {
                e += static_cast<double>(enzo::abs(d_slab[4 * stride + i] - Real(12.5)));
              }
              return e;
            });
        REQUIRE(err_sum == 0.0);
      }
      g.RequireOnHost(enzo::target::kBaryons, enzo::target::AccessMode::kReadOnly);
      const Real *h_slab = g.GetBaryonSlabHost();
      REQUIRE(h_slab != nullptr);
      for (int i = 0; i < ncells; ++i) {
        REQUIRE(h_slab[0 * stride + i] == Real(3.25));
        REQUIRE(h_slab[1 * stride + i] == Real(7.5));
        REQUIRE(h_slab[2 * stride + i] == Real(0.0));
        REQUIRE(h_slab[3 * stride + i] == Real(0.0));
        if (g.ReturnNumberOfBaryonFields() == 5) {
          REQUIRE(h_slab[4 * stride + i] == Real(12.5));
        }
      }
      g.DeleteAllFields();
    }
  }

  enzo::target::set_device_mode(saved_mode, 0);
  std::printf("[PASS] Deferred RT field zeroing across slab growth/repack & compaction\n");
}

void TestRound2DevicePoolAndSeqlockSafety() {
  // 1. C2: Seqlock concurrent require_on_device(kReadOnly) + populate-before-publish slab growth.
  {
    const std::size_t n_small = 128;
    const std::size_t n_big = 512;
    const std::size_t b_small = n_small * sizeof(Real);
    const std::size_t b_big = n_big * sizeof(Real);
    auto *h_buf = static_cast<Real *>(enzo::device_pool::alloc_host_slab(b_big));
    REQUIRE(h_buf != nullptr);
    for (std::size_t i = 0; i < n_big; ++i) {
      h_buf[i] = static_cast<Real>(i + 10);
    }

    enzo::GridDeviceState st;
    st.mark_host_allocated(enzo::target::FieldGroupIndex::kBaryons, h_buf, b_small);
    void *d0 = st.require_on_device(enzo::target::FieldGroupIndex::kBaryons,
                                    enzo::target::AccessMode::kReadOnly, h_buf, b_small);
    if (enzo::target::gpu_active()) {
      REQUIRE(d0 != nullptr);
      // Concurrent lock-free fast-path readers must all see the exact same pointer.
      int bad_ptr = 0;
#ifdef _OPENMP
#pragma omp parallel for reduction(+ : bad_ptr) num_threads(4)
#endif
      for (int t = 0; t < 32; ++t) {
        void *p = st.require_on_device(enzo::target::FieldGroupIndex::kBaryons,
                                       enzo::target::AccessMode::kReadOnly, h_buf, b_small);
        if (p != d0) {
          bad_ptr += 1;
        }
      }
      REQUIRE(bad_ptr == 0);

      // Growing slab while kBothValid must populate [b_small, b_big) BEFORE publication.
      void *d1 = st.require_on_device(enzo::target::FieldGroupIndex::kBaryons,
                                      enzo::target::AccessMode::kReadOnly, h_buf, b_big);
      REQUIRE(d1 != nullptr);
      REQUIRE(st.device_bytes(enzo::target::FieldGroupIndex::kBaryons) >= b_big);
      const Real *d_real = static_cast<const Real *>(d1);
      const double err_sum = enzo::exec::parallel_reduce_sum(
          static_cast<int>(n_big), 0.0, enzo::exec::ExecPolicy{true, 64, 0},
          [d_real](int i) noexcept -> double {
            return static_cast<double>(enzo::abs(d_real[i] - static_cast<Real>(i + 10)));
          });
      REQUIRE(err_sum == 0.0);
    }
    st.release_all();
    enzo::device_pool::free_host_slab(h_buf, b_big);
  }

  // 2. C4: MappedDeviceErrorFlag zero-copy device write -> immediate host read_and_clear(),
  //    plus ScopedDeferredGpuErrorWindow and flush_deferred_gpu_error_checks().
  {
    enzo::device_pool::MappedDeviceErrorFlag flag;
    const int dev = enzo::target::target_device();
    flag.ensure(dev);
    REQUIRE(flag.device_ptr() != nullptr);
    REQUIRE(flag.read_and_clear() == 0);
    std::int32_t *d_err = flag.device_ptr();
    enzo::exec::parallel_for_1d(1, enzo::exec::ExecPolicy{true, 1, 0},
                                [d_err](std::int64_t) noexcept { d_err[0] = 42; });
    REQUIRE(flag.read_and_clear() == 42);
    REQUIRE(flag.read_and_clear() == 0);
    flag.release();
    REQUIRE(flag.device_ptr() == nullptr);

    REQUIRE(!enzo::device_pool::in_deferred_gpu_error_window());
    {
      enzo::device_pool::ScopedDeferredGpuErrorWindow win;
      REQUIRE(enzo::device_pool::in_deferred_gpu_error_window());
    }
    REQUIRE(!enzo::device_pool::in_deferred_gpu_error_window());

    static int s_test_flush_hits = 0;
    s_test_flush_hits = 0;
    enzo::device_pool::register_deferred_gpu_error_flusher([]() { ++s_test_flush_hits; });
    enzo::device_pool::flush_deferred_gpu_error_checks();
    REQUIRE(s_test_flush_hits == 1);
  }

  // 3. C5: Per-level epoch generations + scratch-grid destructor guard vs. hierarchy grid.
  {
    const std::uint64_t g0_a = enzo::device_pool::level_epoch_cache_generation(0);
    const std::uint64_t g2_a = enzo::device_pool::level_epoch_cache_generation(2);
    const std::uint64_t g3_a = enzo::device_pool::level_epoch_cache_generation(3);
    enzo::device_pool::invalidate_level_epoch_caches(3);
    REQUIRE(enzo::device_pool::level_epoch_cache_generation(0) == g0_a);
    REQUIRE(enzo::device_pool::level_epoch_cache_generation(2) == g2_a);
    REQUIRE(enzo::device_pool::level_epoch_cache_generation(3) > g3_a);

    // Ephemeral scratch particle-bucket grid (ID==0, dim==1, 0 fields) must NOT bump caches.
    const std::uint64_t g0_b = enzo::device_pool::level_epoch_cache_generation(0);
    {
      grid scratch_bucket;
    }
    REQUIRE(enzo::device_pool::level_epoch_cache_generation(0) == g0_b);

    // Real hierarchy grid at level 2 must bump levels >= 2 while preserving coarser parent
    // single-level caches (cross-level caches track child level generations explicitly).
    const std::uint64_t g0_c = enzo::device_pool::level_epoch_cache_generation(0);
    const std::uint64_t g1_c = enzo::device_pool::level_epoch_cache_generation(1);
    const std::uint64_t g2_c = enzo::device_pool::level_epoch_cache_generation(2);
    {
      grid hier_g;
      hier_g.SetLevel(2);
      hier_g.SetGridID(17);
    }
    REQUIRE(enzo::device_pool::level_epoch_cache_generation(0) == g0_c);
    REQUIRE(enzo::device_pool::level_epoch_cache_generation(1) == g1_c);
    REQUIRE(enzo::device_pool::level_epoch_cache_generation(2) > g2_c);
  }

  // 4. C7: VRAM cache evictor hooks, per-level eviction, and VRAM budget helpers.
  {
    static int s_evict_all_hits = 0;
    static int s_evict_lvl_min = -1;
    s_evict_all_hits = 0;
    s_evict_lvl_min = -1;
    enzo::device_pool::register_vram_cache_evictor([]() noexcept { ++s_evict_all_hits; });
    enzo::device_pool::register_vram_cache_level_evictor(
        [](int ml) noexcept { s_evict_lvl_min = ml; });
    enzo::device_pool::evict_registered_vram_caches();
    REQUIRE(s_evict_all_hits == 1);
    enzo::device_pool::evict_registered_vram_caches_from_level(4);
    REQUIRE(s_evict_lvl_min == 4);
    const std::size_t b = enzo::device_pool::vram_cache_budget_bytes(0.03, 64ull * 1024u * 1024u);
    REQUIRE(b <= 64ull * 1024u * 1024u);
    const int slots = enzo::device_pool::vram_cache_max_slots(32);
    REQUIRE(slots >= 1 && slots <= 32);
  }

  // 5. Re-entrant VRAM cache eviction safety under ScopedCacheSlotPin & MappedDeviceErrorFlag::ScopedPin.
  {
    struct TestPinnedCacheSlot {
      bool valid = false;
      bool in_use = false;
      int evictions = 0;
      void *d_slab = nullptr;
      std::size_t bytes = 0;
    };
    static TestPinnedCacheSlot s_pinned_slot{};
    s_pinned_slot = TestPinnedCacheSlot{};
    enzo::device_pool::register_vram_cache_evictor([]() noexcept {
      if (s_pinned_slot.in_use) {
        return;
      }
      if (s_pinned_slot.d_slab != nullptr) {
        enzo::device_pool::free_device_slab(s_pinned_slot.d_slab, s_pinned_slot.bytes);
        s_pinned_slot.d_slab = nullptr;
        s_pinned_slot.bytes = 0;
      }
      if (s_pinned_slot.valid) {
        s_pinned_slot.valid = false;
        ++s_pinned_slot.evictions;
      }
    });

    const std::size_t slot_bytes = 4096u;
    s_pinned_slot.d_slab =
        enzo::target::gpu_active() ? enzo::device_pool::alloc_device_slab(slot_bytes) : nullptr;
    s_pinned_slot.bytes = (s_pinned_slot.d_slab != nullptr) ? slot_bytes : 0u;
    s_pinned_slot.valid = true;

    enzo::device_pool::MappedDeviceErrorFlag pinned_flag;
    if (enzo::target::gpu_active()) {
      pinned_flag.ensure(enzo::target::target_device());
      REQUIRE(pinned_flag.device_ptr() != nullptr);
    }

    {
      enzo::device_pool::ScopedCacheSlotPin slot_pin(s_pinned_slot.in_use);
      enzo::device_pool::MappedDeviceErrorFlag::ScopedPin err_pin(pinned_flag);
      REQUIRE(s_pinned_slot.in_use);
      enzo::device_pool::evict_registered_vram_caches();
      REQUIRE(s_pinned_slot.valid);
      REQUIRE(s_pinned_slot.evictions == 0);
      if (enzo::target::gpu_active()) {
        REQUIRE(s_pinned_slot.d_slab != nullptr);
        REQUIRE(pinned_flag.device_ptr() != nullptr);
      }
    }

    REQUIRE(!s_pinned_slot.in_use);
    enzo::device_pool::evict_registered_vram_caches();
    REQUIRE(!s_pinned_slot.valid);
    REQUIRE(s_pinned_slot.d_slab == nullptr);
    REQUIRE(s_pinned_slot.evictions == 1);
    pinned_flag.release();
  }

  std::printf("[PASS] Round 2 seqlock, MappedDeviceErrorFlag, per-level epoch, & VRAM evictors\n");
}

}  // namespace

int main(int argc, char *argv[]) {
  MyProcessorNumber = 0;
  NumberOfProcessors = 1;
  enzo::target::initialize_device_runtime(0);

  TopGridData MetaData;
  SetDefaultGlobalValues(MetaData);

  bool run_bench = false;
  for (int i = 1; i < argc; ++i) {
    if (std::strcmp(argv[i], "--bench") == 0) {
      run_bench = true;
    }
  }

  if (run_bench) {
    RunPhase0Benchmark();
  } else {
    TestAlignmentAndHostPool();
    TestGridContiguousSlabsAndSafeOps();
    TestResidencyAndDualExec();
    TestPersistentDeviceBufferAndEvictDiscard();
    TestClampedD2HAndConcurrentReadOnly();
    TestSlabCapacityGrowthTailResidency();
    TestPoolHysteresisAndConcurrentShards();
    TestDeferredRtZeroingAndCompaction();
    TestRound2DevicePoolAndSeqlockSafety();
    std::printf(
        "test_omp_target_pool_residency PASSED (offload_compiled=%d, num_devices=%d, usm=%d)\n",
        enzo::target::offload_compiled() ? 1 : 0, enzo::target::num_devices(),
        enzo::target::unified_memory_compiled() ? 1 : 0);
  }

  enzo::device_pool::shutdown();
  return 0;
}
