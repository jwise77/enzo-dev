# Portable OpenMP CPU & GPU Offloading Architecture for Enzo

## 1. Overview & Constraints

This document defines the architecture and phased stacked-PR implementation plan for adding **portable OpenMP 5.1/5.2 GPU target offloading** (`ENZO_OMP_OFFLOAD`) to Enzo while **preserving or improving multicore CPU OpenMP performance**.

- **Branch Stack**: Stacked on `rt-soa-dda` (which builds directly on `openmp_merge`), starting from `perf/gpu-offload`. Implementation proceeds through sequential stacked PRs (Phase 0 through Phase 4).
- **Target Hardware Portability**:
  - **NVIDIA GPUs** (`nvptx64` via Clang/LLVM `libomptarget`, NVIDIA HPC SDK `nvc++ -mp=gpu`, or GCC `-foffload`)
  - **AMD Instinct GPUs** (`amdgcn` via Clang/LLVM, ROCm `amdclang++`, or HPE Cray `CC`)
  - **Intel Data Center GPUs** (`spir64` via Intel `icpx -fiopenmp -fopenmp-targets=spir64`)
  - **Coherent Unified-Memory APUs / Superchips** (NVIDIA Grace-Hopper GH200, AMD MI300A, integrated Xe) via `ENZO_OMP_UNIFIED_MEMORY=ON`
  - **Multicore CPUs** (x86-64 AVX2/AVX-512, ARMv9 SVE/Neon, Power) with or without an accelerator present
- **Zero CPU Regression Mandate**:
  - Pure CPU OpenMP builds (`ENZO_USE_OPENMP=ON, ENZO_OMP_OFFLOAD=OFF`) and Serial builds (`ENZO_USE_OPENMP=OFF`) must retain zero offload overhead and match or exceed `openmp_merge` CPU performance.
  - A GPU-enabled binary (`ENZO_OMP_OFFLOAD=ON`) launched on a CPU-only node (`omp_get_num_devices() == 0` or `ENZO_DEVICE_MODE=cpu`) must dispatch natively to CPU OpenMP + SIMD rather than relying on slow compiler host-emulation of `omp target teams`.
- **Strict Decoupling from Legacy `ECUDA`**:
  - Legacy CUDA solvers (`ENZO_CUDA_SOURCES`: `src/enzo/cuPPM.cu`, `src/enzo/hydro_rk/CudaMHD.cu`, `src/enzo/CUDAUtil.cu`, and `#ifdef ECUDA` blocks) are being deprecated in a parallel development branch. This effort must **never modify or depend on** any `ECUDA` file or code path so both branches merge with zero conflicts.
- **Repository Policy Compliance (`AGENTS.md`)**:
  - **Zero Compiler Warnings**: Every target must compile cleanly under `-O3 -Wall` across C, C++, and Fortran, including `-DENZO_ENABLE_PCH=OFF`.
  - **Precision Types**: Use `src/include/EnzoTypes.h` (`Real`, `Coord`/`FLOAT`, `Eint`, `Euint`, `PINT`) and `src/include/EnzoTraits.h`. Because NVIDIA, AMD, and Intel GPUs lack native 128-bit/80-bit `long double` execution units (leading to silent host/device struct ABI mismatches or compile failures), CMake must reject `ENZO_OMP_OFFLOAD=ON` combined with `ENZO_PARTICLES=128`.
  - **Single-Source Physics & Deduplication**: Share one C++ mathematical implementation across Serial CPU, Multicore CPU OpenMP, and OpenMP GPU target paths. Route EOS, `DualEnergyFormalism`, and MHD magnetic-energy operations through centralized inline helpers.
  - **Pragma & Exception Hygiene**: Guard every `#pragma omp` directive with `#ifdef _OPENMP` (and target directives with `#ifdef ENZO_OMP_OFFLOAD`) so non-OpenMP builds emit zero `-Wunknown-pragmas`. Never throw C++ exceptions (`ENZO_FAIL` / `ENZO_VFAIL`) inside OpenMP or target regions; record errors via atomic error latches and report on host after synchronization.

---

## 2. Why Naive "Single-Pragma" Offloading Regresses on CPU or GPU

Replacing CPU OpenMP loops with bare `#pragma omp target teams distribute parallel for collapse(3)` and relying on `OMP_TARGET_OFFLOAD=DISABLED` for CPUs fails on one side or both due to five fundamental architectural divergences:

1. **`target teams` Host-Fallback Emulation Overhead**: When an offload binary falls back to host execution via `OMP_TARGET_OFFLOAD=DISABLED` or `if(target: false)`, several runtimes emulate multiple `teams` sequentially or spawn oversubscribed nested host thread pools, destroying NUMA affinity and suppressing `#pragma omp simd` vectorization.
2. **Cache-Resident Fusion vs. Global HBM Streaming**:
   - On CPUs (large L1/L2/L3 caches, ~200–400 GB/s DRAM), writing intermediate reconstruction/flux 3D arrays out to DRAM between stages spills L3 cache.
   - On GPUs (1.5–8 TB/s HBM, tiny per-thread cache), `openmp_merge`'s current CPU PPM pattern—allocating `71 * NN` `thread_local std::vector<Real>` workspaces in `src/enzo/Grid_inteuler.C` and copying 3D fields into 2D `dslice`/`eslice` planes in `src/enzo/Grid_xEulerSweep.C`—is illegal inside target regions (`thread_local` / dynamic heap allocation) and wastes HBM bandwidth.
3. **Transverse (`y` / `z`) Sweep Strides**: 1D line sweeps along `y` (stride `nx`) and `z` (stride `nx * ny`) suffer severe cache/HBM stride penalties on **both** CPU SIMD and GPU SIMT warps unless loaded in 2D/3D tiles with on-chip corner-turn transposition.
4. **Scatter Contention (CIC Particle Deposit & Moray RT)**: On 16–128 CPU cores, `openmp_merge`'s zero-atomic thread-privatized tile buffers beat contended cache-line atomics. On 100,000+ GPU threads, per-thread grid copies blow up memory by orders of magnitude, whereas hardware L2 / team-shared `#pragma omp atomic update` runs at ~1 TB/s.
5. **Multigrid Barrier Latency**: On CPUs, `src/enzo/MultigridSolver.C` achieves high performance by keeping **one persistent `#pragma omp parallel` team** open across the entire V-cycle (~0.2 us barriers) and dropping to `#pragma omp single` below 2048 cells. Naive per-stage GPU target launches incur severe host-launch latency across V-cycle depths and `PotentialIterations`; on discrete GPUs, Enzo eliminates this via `MultigridSolverPersistentDevice`—three zero-spill pure-SPMD persistent kernels (`Indep` for 1-team-per-patch batches, `SinglePatchCollab`, and `MultiPatchCollab`) pinned to 1 team per SM with an atomic + `__threadfence()` cross-SM epoch barrier, fused `MGRhsScaleDesc` + `PotentialIterations` + outer-shell `CopyPotentialField`, `MGFastDiv` 1D indexing paired with L2-ping-pong row sweeps, and an exact 1-step `3x3x3` bottom solve (retaining `MultigridSolverBatchDevice` as the fallback for `HOST_FALLBACK`).
6. **Cross-Language C++ / Fortran Device Linking**: Calling Fortran `omp declare target` subroutines from C++ `omp target` regions fails device LTO linking across mixed toolchains (most notably `clang++` + `gfortran`, where `gfortran` cannot emit LLVM device bitcode for `clang-linker-wrapper`). All GPU-offloaded kernels must therefore be **pure single-source C++17/20**.

---

## 3. Five-Layer Deduplicated CPU & GPU Parallel Architecture

To run at peak speed on any architecture without duplicating physics math, staging plumbing, or driver-level batching, Enzo organizes GPU/OpenMP execution into five clean layers:

```text
+-----------------------------------------------------------------------------+
| Layer 5: High-Level AMR Drivers (EvolveLevel, RebuildHierarchy,             |
|          PrepareDensityField, UpdateFromFinerGrids, SetBoundaryConditions)  |
+-----------------------------------------------------------------------------+
| Layer 4: Level Orchestration & Work Partitioning (EnzoLevelPipeline.{h,C})  |
|          WorkPartition (Heavy/Light), flat PPM/gravity/physics/halo facades |
+-----------------------------------------------------------------------------+
| Layer 3: Single-Source Physics & Geometry Kernels                           |
|          EnzoEOS.h, EnzoBoxGeometry.h, EnzoProlongationKernels.h,           |
|          BrickBatch, PPM_DE, RB-MG inline helpers, Rate/Cool, Star, Moray   |
+--------------------------------------+--------------------------------------+
| Layer 2A: Native CPU OpenMP / Serial | Layer 2B: OpenMP GPU Target Dispatch |
| - EnzoExec.h (OffloadCallable<K>)    | - EnzoExec.h + EnzoBatchExec.h       |
| - omp parallel for (dynamic/LPT)     | - for_each_tiled_batch<kTile>        |
| - 64B-aligned L1 stack scratch       | - for_each_segmented (upper_bound)   |
| - thread_local EnzoScratchPool       | - atomic_claim_slot & bitmask ops    |
| - Persistent-team MG V-cycle         | - Persistent all-SM / 1-team-patch MG|
+--------------------------------------+--------------------------------------+
| Layer 1: Slabs, Staging Packs, & Persistent Buffers                         |
|          EnzoDevicePool, EnzoDeviceStaging.h (StagingPack,                  |
|          PersistentDeviceBuffer), EnzoParticleSlabLayout.h,                 |
|          Grid_SlabManagement.C (Host NUMA / USM / Pooled Discrete Mirror)   |
+-----------------------------------------------------------------------------+
```

### Shared Abstraction Modules Across Layers 1–4
- **Layer 1 (`EnzoDeviceStaging.h`, `EnzoParticleSlabLayout.h`, `Grid_SlabManagement.C`)**: `enzo::staging::StagingPack` coalesces heterogeneous descriptor/tile arrays into a single 128-byte-aligned pooled transfer with transparent unified-memory handling; `enzo::staging::PersistentDeviceBuffer` provides leak-safe trivially destructible monotonic device buffers for level/static caches; `enzo::slab::ParticleSlabLayout` and `copy_one_particle_3d` unify particle slab offset arithmetic and device-to-device particle scatter/migration.
- **Layer 2 (`src/include/EnzoExec.h`, `src/enzo/EnzoBatchExec.h`)**: `enzo::exec::detail::OffloadCallable<K>` eliminates compiler-specific GCC/Clang target lambda duplication across `parallel_for_1d`, `parallel_reduce_{min,max,sum}`, `for_each_brick`, and `BrickBatch` reductions; `EnzoBatchExec.h` centralizes flat 256-thread tiled dispatch (`BatchTile`, `for_each_tiled_batch`), prefix-sum segmented dispatch (`upper_bound_segment`, `for_each_segmented`), atomic compaction (`atomic_claim_slot`), and 32-bit bitmask helpers (`bitmask_set_atomic`, `bitmask_test`, `popcount32`).
- **Layer 3 (`EnzoBoxGeometry.h`, `EnzoProlongationKernels.h`, `EnzoEOS.h`)**: Single-source target-offloadable 3D index unflattening/offsets and 27-image periodic shift enumeration (`ExecuteHaloTransfer<HaloTransferMode>` in `BrickBatch.C`), shared `SecondOrderA`/CIC/potential prolongation and DualEnergy restoration kernels, centralized EOS/pressure/sound-speed primitives, and shared `ENZO_BEGIN_DECLARE_TARGET` inline helpers for pointwise physics, rate/cooling, star formation/feedback, PPM, Multigrid (keeping `MultigridSolverPersistentDevice*` entry points distinct to avoid register spilling), and Moray DDA (keeping `RunMorayWavefront{HIOnly,General}Device` entry points distinct).
- **Layer 4 (`EnzoLevelPipeline.{h,C}`)**: Replaces `EnzoGpuBatch.h` with `enzo::level::WorkPartition` and `enzo::level::LevelPipeline`, encapsulating Heavy/Light grid partitioning, host residency synchronization, flat PPM batching, gravity/physics pre-batching, and halo/rebuild facades so high-level AMR drivers remain free of raw GPU staging plumbing.

### Layer 1: 128-Byte Padded Contiguous Slabs & Three Residency Modes

Currently, `grid::AllocateGrids()` (`src/enzo/Grid_AllocateGrids.C`) executes up to 30 separate `new Real[size]` heap allocations per grid (plus separate allocations for `OldBaryonField`, `AccelerationField`, `MagneticField`, `ElectricField`, and particle arrays). Because AMR dimensions include `+ 2 * NumberOfGhostZones` (`+6`), `GridSize` is frequently not a multiple of 64 or 128 bytes.

- **Contiguous 128-Byte Padded Slabs**:
  - Compute `field_stride = align_up(GridSize, 128 / sizeof(Real))` (16 `double`s or 32 `float`s).
  - Allocate one contiguous field-major slab `BaryonSlab` of `CapacityFields * field_stride` elements from `EnzoDevicePool`, and set `BaryonField[f] = BaryonSlab + f * field_stride`.
  - **Backward Compatibility**: Every existing C++ and Fortran routine in Enzo indexes `BaryonField[f][idx]` (`0 <= idx < GridSize`) and continues working untouched, while every field start is simultaneously **64-byte aligned for CPU AVX-512/SVE** and **128-byte aligned for GPU HBM sector coalescing**.
  - **Zero `libomptarget` Lookup Churn**: Offloaded kernels pass a single `Real *d_baryon_slab` base pointer via `is_device_ptr` plus `field_stride`, avoiding `O(N_grids * N_fields)` pointer-table lookups per launch.
  - Apply the same slab layout to `OldBaryonSlab`, `MHDFieldSlab` (`MagneticField[3]`, `ElectricField[3]`, `AvgElectricField[3]`), `GravitySlab` (`PotentialField`, `GravitatingMassField`, `AccelerationField[3]`), and `ParticleSlab` (with geometric growth capacity).

- **Three Hardware Residency Backends (`EnzoDevicePool` + `GridDeviceState`)**:
  1. **Host NUMA First-Touch Mode** (`ENZO_OMP_OFFLOAD=OFF`, or runtime `gpu_active() == false`): Allocates only 128-byte-aligned host slabs. Large grids (`GridSize >= 16384`) are zero-initialized via a parallel OpenMP static loop matching worker thread domains so physical pages fault on local NUMA sockets (dual-socket EPYC/Xeon/Grace). `RequireOnDevice` / `RequireOnHost` compile to no-ops.
  2. **Unified Shared Memory Mode** (`ENZO_OMP_UNIFIED_MEMORY=ON`): Enables `#pragma omp requires unified_shared_memory`. A single coherent slab pointer satisfies `d_BaryonSlab == BaryonSlab`, eliminating all H2D/D2H transfers permanently and enabling zero-copy CPU+GPU co-execution on GH200 / MI300A / integrated APUs.
  3. **Pooled Discrete Device Mirror Mode** (`ENZO_OMP_OFFLOAD=ON`, discrete GPU):
     - `EnzoDevicePool` manages size-binned device slabs (`omp_target_alloc` / `omp_target_free`) and pinned host mirrors to prevent `cudaMalloc`/`hipMalloc` stalls during `RebuildHierarchy`.
     - `GridDeviceState` tracks a 2-bit residency state (`UNALLOCATED`, `HOST_VALID`, `DEVICE_VALID`, `BOTH_VALID`) per field group (`kBaryons`, `kOldBaryons`, `kMhdCt`, `kPotential`, `kAccel`, `kGravMass`, `kParticles`, `kFluxes`, `kRtFields`, `kFlagging`).
     - `grid::RequireOnDevice(mask, AccessMode)` supports `kReadOnly`, `kReadWrite`, and `kWriteOverwrite`. `kWriteOverwrite` (e.g., before device-to-device `CopyBaryonFieldToOldBaryonField` or fresh `AccelerationField`) claims pooled device memory **without** copying stale host data over PCIe.
     - `grid::RequireOnHost(mask, AccessMode)` is placed at HDF5 I/O (`New_Grid_WriteGrid.C`), `libyt` (`ExposeHierarchyToLibyt.C`), Python (`CallPython.C`), and unported host hooks, triggering lazy D2H syncs **only if `!HOST_VALID`** and **only for the requested field group**.
     - `EnzoDevicePool` records H2D/D2H call counts and byte volumes into `enzo_omp::ProfSection` (`PROF_DEV_H2D`, `PROF_DEV_D2H`, `PROF_DEV_ALLOC`) so any accidental transfer regression appears immediately in `ENZO_OMP_PROFILE=1` reports.

#### Mandatory Phase 0 Audit: `BaryonField` Deletion & Temporary Scratch Slots

A codebase audit reveals two legacy patterns in Enzo that would corrupt the heap (`free(): invalid pointer`) if a slab-owned pointer inside `BaryonSlab` were passed to `delete[]`:

1. **Temporary scratch field attached at `BaryonField[NumberOfBaryonFields]`** (one past the last active field) and subsequently freed with `delete[] BaryonField[NumberOfBaryonFields]`:
   - `src/enzo/Grid_DepositBaryons.C`
   - `src/enzo/Grid_ZeroSolutionUnderSubgrid.C`
   - `src/enzo/Grid_StarParticleHandler.C`
   - `src/enzo/Grid_TransferSubgridParticles.C`
   - `src/enzo/Grid_MoveSubgridParticlesFast.C`
   - `src/enzo/Grid_ConvertToCellCenteredRadiation.C`
   - `src/enzo/Grid_RadiationComputeDensities.C`
2. **Whole-grid or individual-slot `delete[] BaryonField[f]` / `OldBaryonField[f]` sites**:
   - Whole-grid teardown: `src/enzo/Grid_destructor.C`, `src/enzo/Grid_CleanUp.C`, `src/enzo/Grid_DeleteBaryonFields.C`, `src/enzo/Grid_DeleteAllFields.C`, `src/enzo/Grid_DeleteAllButParticles.C`
   - Individual field removal/replacement: `src/enzo/Grid_MHDCTEnergyToggle.C`, `src/enzo/Grid_DeleteObsoleteFields.C`, `src/enzo/Grid_DeleteEmissivity.C`, `src/enzo/Grid_InterpolateRadiationFromParent.C`, `src/enzo/TemperatureFieldToolsForComptonHeating.C`, `src/enzo/TemperatureFieldToolsH2Shielding.C`, `src/enzo/ProblemType_Python.C`
   - Temporary communication / projection / interpolation grids: `src/enzo/Grid_CommunicationSendRegion.C`, `src/enzo/Grid_ProjectSolutionToParentGrid.C`, `src/enzo/Grid_MHD_CID.C`, `src/enzo/Grid_WriteGridInterpolate.C`, `src/enzo/Grid_Group_WriteGridInterpolate.C`, `src/enzo/Grid_WriteCubeInterpolate.C`, `src/enzo/Grid_WriteNewMovieData.C`

**Safe Ownership Rule**:
- `grid` tracks `[BaryonSlab_, BaryonSlabEnd_)` and `[OldBaryonSlab_, OldBaryonSlabEnd_)`.
- Add `grid::IsSlabOwnedBaryonPtr(const Real *ptr) const` and `grid::FreeBaryonFieldSlot(Eint slot)` / `grid::AllocBaryonFieldSlot(Eint slot, Eint size)`:
  - Whole-grid teardown routines free any out-of-slab standalone pointers with `delete[]` and return the slab once to `EnzoDevicePool`.
  - `FreeBaryonFieldSlot(slot)` calls `delete[]` **only** if the pointer lies outside `[BaryonSlab_, BaryonSlabEnd_)` and clears `BaryonField[slot] = NULL`.
  - Dynamic field-append paths (e.g., `Grid_InitializeRadiativeTransferFields.C`, `ExternalBoundary_AppendForcingToBaryonFields.C`) grow/repack `BaryonSlab_` cleanly when adding permanent fields, while temporary `BaryonField[NumberOfBaryonFields]` scratch allocations remain safely isolated outside the slab range (or use a dedicated scratch helper).
  - `Grid_MHDCTEnergyToggle.C` updates `BaryonField[TENum]` in place rather than freeing and reallocating a single field slot.

---

### Layer 2: Dual-Dispatch Execution Engine (`EnzoTarget.h` & `EnzoExec.h`)

To guarantee peak native CPU performance even from an offload-compiled binary, `src/include/EnzoExec.h` branches **once outside the kernel launch** (at compile time when `ENZO_OMP_OFFLOAD=OFF`, or via a cached `enzo::exec::gpu_active()` flag at runtime when `ENZO_OMP_OFFLOAD=ON`, controlled by `OpenMPDeviceMode = auto | gpu | cpu` or `ENZO_DEVICE_MODE`):

```cpp
// src/include/EnzoTarget.h
#ifndef ENZO_TARGET_H_
#define ENZO_TARGET_H_

#include <cstdint>
#include <type_traits>

#ifdef _OPENMP
#include <omp.h>
#endif

#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
#define ENZO_OMP_PRAGMA(x) _Pragma(#x)
#if _OPENMP >= 202011
#define ENZO_BEGIN_DECLARE_TARGET ENZO_OMP_PRAGMA(omp begin declare target)
#else
#define ENZO_BEGIN_DECLARE_TARGET ENZO_OMP_PRAGMA(omp declare target)
#endif
#define ENZO_END_DECLARE_TARGET ENZO_OMP_PRAGMA(omp end declare target)
#else
#define ENZO_OMP_PRAGMA(x)
#define ENZO_BEGIN_DECLARE_TARGET
#define ENZO_END_DECLARE_TARGET
#endif

namespace enzo::target {

enum FieldGroup : std::uint32_t {
  kNone       = 0u,
  kBaryons    = 1u << 0,
  kOldBaryons = 1u << 1,
  kMhdCt      = 1u << 2,
  kPotential  = 1u << 3,
  kAccel      = 1u << 4,
  kGravMass   = 1u << 5,
  kParticles  = 1u << 6,
  kFluxes     = 1u << 7,
  kRtFields   = 1u << 8,
  kFlagging   = 1u << 9,
  kAllFields  = 0xFFFFFFFFu
};

enum class AccessMode : std::uint8_t {
  kReadOnly,
  kReadWrite,
  kWriteOverwrite
};

bool offload_compiled() noexcept;
bool gpu_active() noexcept;
int default_device() noexcept;
void initialize_device_runtime(int local_mpi_rank) noexcept;

}  // namespace enzo::target
#endif
```

```cpp
// src/include/EnzoExec.h (conceptual blueprint)
namespace enzo::exec {

template <typename BrickKernelT, typename ScratchT>
void for_each_brick(const BrickBatch &batch, ExecPolicy policy, BrickKernelT kernel) {
  static_assert(std::is_trivially_copyable_v<BrickKernelT>,
                "Offloadable kernels must capture only POD structs and raw pointers");

#if defined(_OPENMP) && defined(ENZO_OMP_OFFLOAD)
  if (enzo::target::gpu_active() && policy.allow_gpu) {
    const Eint n_bricks = batch.num_bricks;
    const BrickDescriptor *d_bricks = batch.d_bricks;
    std::int32_t *d_err = batch.d_err_flag;
    #pragma omp target teams distribute is_device_ptr(d_bricks, d_err)
    for (Eint b = 0; b < n_bricks; ++b) {
      ScratchT scratch;  // Team-shared / cgroup scratch on GPU
      kernel.exec_team(d_bricks[b], scratch, d_err);
    }
    return;
  }
#endif

  // Native CPU OpenMP / Serial path: zero libomptarget overhead, L1 stack scratch, SIMD inner loop
  const Eint n_bricks = batch.num_bricks;
  std::int32_t *h_err = batch.h_err_flag;
#ifdef _OPENMP
  #pragma omp parallel if (n_bricks > 1 || batch.total_cells >= 4096)
#endif
  {
    alignas(64) ScratchT scratch;  // Hot in each core's L1d cache
#ifdef _OPENMP
    #pragma omp for schedule(dynamic, 1)
#endif
    for (Eint b = 0; b < n_bricks; ++b) {
      kernel.exec_cpu_simd(batch.h_bricks[b], scratch, h_err);
    }
  }
}

}  // namespace enzo::exec
```

#### Strict Portable OpenMP 5.1/5.2 Subset Rules
- **Named POD Functors Over Generic Lambdas**: `static_assert(std::is_trivially_copyable_v<KernelT>)` prevents accidental capture of `grid *this`, `std::vector`, host references, or virtual pointers across all compilers (Clang/LLVM, NVHPC, ROCm, Intel `icpx`, Cray `CC`, GCC).
- **Explicit Loop Constructs**: Use `#pragma omp target teams distribute` + `#pragma omp parallel for` (or combined `target teams distribute parallel for`), avoiding compiler-divergent `omp loop bind(...)` where older GCC/ROCm toolchains lag.
- **Precision-Preserving Device Math**: Annotate `enzo::min`, `enzo::max`, `enzo::abs`, `enzo::sign`, `enzo::pow`, `enzo::exp`, and `enzo::nint` in `src/include/EnzoTraits.h` with `ENZO_BEGIN_DECLARE_TARGET` / `ENZO_END_DECLARE_TARGET`.
- **Atomic Error Reporting**: Target kernels record non-zero failure codes into `d_err_flag` via `#pragma omp atomic write` and raise `ENZO_VFAIL(...)` on the host after kernel completion.

---

### Layer 3: Uniform Halo-Overlapped 3D Bricks (`BrickBatch`)

Extending `openmp_merge`'s `FlatPPMGrid` (`src/enzo/EvolveLevel.C`) and `SolveForPotentialBatch` (`src/enzo/MultigridSolver.C`), every local AMR grid on a level—whether one $256^3$ root grid or 500 small $16^3$ subgrids—is partitioned into uniform **Halo-Overlapped 3D Bricks** (`BrickDescriptor { patch_id, i0, j0, k0, ni, nj, nk }`) uploaded once per level stage (<64 KB H2D):

- **Automatic Load Balancing Across Irregular AMR Levels**: Eliminates `HeavyGrids` vs. `LightGrids` special-case loops. Both CPU OpenMP cores (`schedule(dynamic, 1)`) and GPU SMs (`teams distribute`) saturate cleanly across mixed patch sizes.
- **Compile-Time Bounded Scratch for Directional Hydro/MHD Sweeps (`PPM_DE`, `Hydro_RK`, `MHD_RK`, `MHDCT`)**:
  - Explicit finite-volume fluxes over an active 64-cell segment `[i0, i0 + 64)` depend only on read-only input states in `[i0 - 4, i0 + 68)` at the start of the sweep (reading from an immutable input slab / `OldBaryonSlab` or ping-pong sweep buffer and writing updated states to `BaryonSlab`).
  - All intermediate PPM/RK arrays (`qL[72]`, `qR[72]`, `dq[72]`, `flatten[72]`, `flux[65]`) have **fixed compile-time size (~16–24 KB)**, fitting in **64B-aligned L1d stack memory on CPU** (eliminating `71 * NN` heap vectors and 2D slice copies) and **team shared memory on GPU** (eliminating global HBM flux buffers).
- **In-Tile Corner-Turn Transpose for `y` and `z` Sweeps**:
  - Loading an `8 x 64` `(x, y)` or `(x, z)` tile into L1/shared scratch transposes strided `y`/`z` lines on-chip so **DRAM/HBM loads & stores are always contiguous along `x`** while **inner stencil loops vectorize/coalesce contiguously along the sweep axis** on both CPUs and GPUs.

---

### Layer 4: Architecture-Adapted Policies for Irregular Patterns

| Algorithmic Pattern | Native CPU OpenMP Policy | Accelerator Target Policy | Shared Single-Source Core |
| :--- | :--- | :--- | :--- |
| **1. Scatter-Accumulate** (CIC Deposit, Moray RT Rates) | Per-thread privatized tile buffers + parallel reduction (zero CPU cache-line atomic contention, preserving `openmp_merge`) | Hardware L2 or team-shared `#pragma omp atomic update` (zero memory blowup across 100k+ GPU threads) | Shared C++ CIC weight & Amanatides-Woo 3D DDA cell-step math |
| **2. Stream Compaction** (Migrating Particles, Split/Exit Rays, Star Candidates) | 2-pass per-thread count -> prefix offset -> contiguous write (zero atomics) | Hierarchical team atomic-offset + intra-team prefix scan into compact device buffer | Shared boundary predicate, ray-split, & Jeans-criterion functors |
| **3. Multigrid V-Cycle** (`MultigridSolver.C`) | Single persistent `#pragma omp parallel` team across entire V-cycle + `#pragma omp single` below 2048 cells | `MultigridSolverPersistentDevice`: 3 zero-spill pure-SPMD persistent kernels (`Indep`, `SinglePatchCollab`, `MultiPatchCollab`) at 1 block/SM with atomic + `__threadfence()` cross-SM epoch barrier, `MGFastDiv` 1D indexing + L2-ping-pong row sweeps, exact 1-step `3x3x3` bottom solve, and fused `MGRhsScaleDesc` + `PotentialIterations` + outer-shell `CopyPotentialField` (`MultigridSolverBatchDevice` fallback for `HOST_FALLBACK`) | Shared Red-Black GS, defect, restrict, prolong, and outer-shell potential-copy helpers |
| **4. Stiff Variable-Step ODEs** (6/9/12-Species Rate & Cooling) | `schedule(dynamic, 1)` over 64-cell bricks with fast 1-step `#pragma omp simd` path | Fast 1-step bulk pass first, then compacted subcycling launch over stiff cells (prevents SIMT warp divergence at shocks / I-fronts) | Shared C++ rate interpolation & BDF/subcycle ODE integrator |

---

## 4. End-to-End `EvolveLevel` Residency, Halo-Only MPI, & Solver Matrix

```mermaid
flowchart TD
    subgraph Host["Host (CPU + MPI + AMR Hierarchy Control)"]
        H_AMR["Hierarchy Metadata & FastSiblingLocator"]
        H_MPI["MPI Non-Blocking Exchange (Pinned Host or GPU-Aware RDMA)"]
        H_IO["HDF5 Output / libyt / Unported Legacy Hooks"]
        H_StarOO["Star & ActiveParticle OO Lifecycle (0-50 Candidates)"]
    end

    subgraph Device["Accelerator HBM (Persistent Pooled Slabs)"]
        D_Slab["128B-Aligned Grid Slabs: Baryon, OldBaryon, MHD_CT, Gravity, Particles"]
        D_BC["1. Batched Ghost Prolong / Sibling Copy & O(n_cell^2) Rank-Coalesced Halo Pack/Unpack"]
        D_DT["2. Batched CFL ComputeTimeStep Min-Reduction"]
        D_RT["3. Moray SoA + 3D DDA Ray Stream & Atomic Photo-Rates"]
        D_Grav["4. CIC Deposit + Batched Red-Black Multigrid + Fused CIC Accel"]
        D_Hydro["5. Tiled 3D Hydro/MHD (PPM_DE, Hydro_RK, MHD_RK, MHDCT, Zeus)"]
        D_Cool["6. Two-Regime Cell-Local Rate & Cooling ODEs"]
        D_Part["7. KDK Particle Push + Sparse Star Filter & Sphere Feedback"]
        D_UFG["8. D2D Fine-to-Coarse Projection & Subgrid Flux Correction"]
    end

    D_Slab --> D_BC --> D_DT --> D_RT --> D_Grav --> D_Hydro --> D_Cool --> D_Part --> D_UFG --> D_Slab
    D_BC <-->|"O(n_cell^2) Rank-Coalesced Off-Rank Ghost Super-Buffers Only"| H_MPI
    D_Part <-->|"Compact Candidate/Sphere Structs (<4 KB)"| H_StarOO
    D_Slab -.->|"Lazy D2H ONLY on Checkpoint / CPU Fallback"| H_IO
    H_AMR -->|"POD BrickBatch Descriptor Table (<64 KB)"| D_BC
```

### Solver-by-Solver Offload & Transfer Budget Matrix

| Subsystem | Current State (`rt-soa-dda` / `openmp_merge`) | Offload & CPU/GPU Strategy | Steady-State H2D / D2H Traffic |
| :--- | :--- | :--- | :--- |
| **`Grid` Field Memory** | 30x `new Real[size]` in `Grid_AllocateGrids.C` | 128B-padded contiguous slabs in `EnzoDevicePool` + `GridDeviceState` dirty bits | **0 B** inside pure-GPU subcycle |
| **AMR Boundaries & `UpdateFromFinerGrids`** | C++ OpenMP (`SetBoundaryConditions.C`, `UpdateFromFinerGrids.C`) | D2D local prolong/copy/project/flux; virtual `BrickBatch` tiles incur zero inter-brick halo copies or MPI traffic; off-rank MPI uses rank-coalesced super-buffers ($O(1)$ batched GPU pack/unpack launches per level + 1 `MPI_Isend`/`MPI_Irecv` per communicating peer rank overlapped with local D2D sibling copies; `ENZO_GPU_AWARE_MPI` optional) | **Off-rank $O(n_{\text{cell}}^2)$ patch surface halos vs. $O(n_{\text{cell}}^3)$ volume** (0 B w/ GPU-aware MPI) |
| **CFL `ComputeTimeStep`** | `Grid_ComputeTimeStep.C` + `calc_dt.F` / `calc_dt_c.c` | Batched C++ `reduction(min:...)` across all local grids | **32 B** (4 scalar `Real` values) |
| **Subgrid Gravity (`Multigrid`)** | C++ Red-Black GS + `SolveForPotentialBatch` (`MultigridSolver.C`) | Dual-policy: CPU persistent team vs. GPU `MultigridSolverPersistentDevice` (3 zero-spill persistent kernels: `Indep`, `SinglePatchCollab`, `MultiPatchCollab` at 1 block/SM with cross-SM epoch barrier, `MGFastDiv` 1D / L2-ping-pong sweeps, 1-step `3x3x3` bottom solve, and fused `MGRhsScaleDesc` + `PotentialIterations` + outer-shell `CopyPotentialField`; `MultigridSolverBatchDevice` fallback for `HOST_FALLBACK`) | **0 B** potential D2H across fused `PotentialIterations` (compact POD descriptor H2D only) |
| **Root Gravity (`Level 0 FFT`)** | `ComputePotentialFieldLevelZero.C` + `ffte4X.F90` | Phase 1: Stage single scalar `GravitatingMassField` on Level 0; Phase 4: Optional `EnzoDeviceFFT` (`cuFFT`/`rocFFT`/`oneMKL`) via `omp_target_use_device_ptr` | 1 scalar field on Level 0 only (0 B w/ Device FFT) |
| **Particles (CIC & KDK Push)** | C++ fused CIC accel (`Grid_ComputeAccelerations.C`) + F90 deposit (`Grid_DepositPositions.C`) | Dual-policy C++ CIC deposit + fused CIC accel + KDK push + device compaction of migrating particles | **Migrating particles only** (<1–3%) |
| **`PPM_DE` Hydrodynamics** | C++ `Grid_inteuler.C` + 2D slice copies (`Grid_x/y/zEulerSweep.C`) + F77 Riemann/Euler | Single axis-templated 3D tiled C++ sweep (`TwoShock`, `HLL`, `HLLC`, `Conservative`/`Positive`, `DualEnergyFormalism`, device `SubgridFluxes`) | **0 B** |
| **Native 6/9/12-Species Cooling** | Fortran 90 `solve_rate_cool.F90` + `solve_cool.F` | Single-source C++ two-regime cell ODE kernel + persistent device `RateData`/`CoolData`/Cloudy tables | **0 B** |
| **External `Grackle` Library** | Multi-threaded C++ prep (`Grid_GrackleWrapper.C`) | Async pinned host staging of *only* dirty density/energy/species fields for CPU Grackle + direct device-pointer hook for GPU Grackle | Chemistry/energy subset *only* when CPU Grackle is enabled |
| **Moray RT (`TRANSFER`)** | C++ SoA + Amanatides-Woo 3D DDA (`rt-soa-dda`) | Dual-policy batched 3D DDA ray stream (CPU tile privatization vs. GPU atomics + prefix-sum split/merge/exit compaction) | **Off-rank boundary-crossing rays only** |
| **Stars & `ActiveParticles`** | Polymorphic C++ `ActiveParticle_*` + `Star_*` + `star_maker*.F` | Hybrid: GPU candidate filter -> host OO lifecycle on compact candidates -> batched GPU sphere feedback deposition (scaling hydro `TotalEnergy` at fixed $\frac{1}{2}B^2$) | **<4 KB** (4-byte zero count on quiet steps) |
| **`Hydro_RK`, `MHD_RK`, `MHDCT`, `Zeus`, Diffusion** | C++ (`hydro_rk/`, `Zeus*.C`) + F77 (`mhd_li.F`, `pde1dsolver_mhd*.F`) | Axis-templated 3D tiled C++ sweeps, CT electric-field/curl kernels on `MHDFieldSlab`, `ConductHeat`, `CRDiffusion` | **0 B** |
| **`RebuildHierarchy` & HDF5 I/O** | C++ (`RebuildHierarchy.C`, `New_Grid_WriteGrid.C`) | GPU `SetFlaggingField` + D2D `CopyZonesFromOldGrids`; lazy D2H for HDF5 / `libyt` | Flagging masks on regrid; full D2H only on disk dump |

---

## 5. CMake Toolchain Matrix (`cmake/EnzoOpenMPOffload.cmake`)

Add CMake options in `cmake/EnzoOptions.cmake`:
- `ENZO_OMP_OFFLOAD` (`OFF` by default; requires `ENZO_USE_OPENMP=ON`)
- `ENZO_OMP_TARGET_BACKEND` (`AUTO`, `NVIDIA`, `AMD`, `INTEL`, `HOST_FALLBACK`)
- `ENZO_OMP_TARGET_ARCH` (e.g., `sm_80`, `sm_90`, `gfx90a`, `gfx942`, `spir64`, or `native`)
- `ENZO_OMP_UNIFIED_MEMORY` (`OFF` by default; enables `#pragma omp requires unified_shared_memory`)
- `ENZO_GPU_AWARE_MPI` (`OFF` by default; enables direct device-pointer MPI exchanges)

| Compiler Toolchain | Target Accelerators | Offload Compile / Link Flags |
| :--- | :--- | :--- |
| **LLVM / Clang 17–20+** | NVIDIA (`nvptx64`), AMD (`amdgcn`) | `-fopenmp -fopenmp-targets=<triple> -Xopenmp-target=<triple> -march=<arch>` |
| **ROCm `amdclang++`** | AMD Instinct (`gfx90a`, `gfx942`) | `-fopenmp --offload-arch=<arch>` |
| **NVIDIA HPC SDK `nvc++`** | NVIDIA (`cc70`–`cc100`) | `-mp=gpu -gpu=<arch>` |
| **Intel LLVM `icpx`** | Intel Data Center GPU (`spir64`) | `-fiopenmp -fopenmp-targets=spir64` |
| **HPE Cray `CC`** | NVIDIA & AMD (Frontier, Perlmutter, El Capitan) | `-fopenmp` (with `craype-accel-*` module) |
| **GCC `g++` 13/14+** | NVIDIA (`nvptx-none`), AMD (`amdgcn-amdhsa`) | `-fopenmp -foffload=<target>` |

Configure-time guards & default toolchain selection:
- **Default LLVM/Clang Offload Toolchain (`cmake/EnzoSelectOffloadCompiler.cmake`)**: LLVM `libomptarget` (`clang++`, ROCm `amdclang++`, Intel `icpx`, Cray `CC`) is Enzo's default and recommended OpenMP GPU offloading toolchain. When `-DENZO_OMP_OFFLOAD=ON` is configured in a fresh build directory without an explicit `CMAKE_CXX_COMPILER` / `CXX`, CMake automatically enables `ENZO_USE_OPENMP=ON`, probes available LLVM/vendor compilers for a working OpenMP 5.1 target runtime (`omp_target_alloc` / `libomptarget`), and selects the best LLVM toolchain before `project(Enzo ...)` locks compilers (falling back to GCC with a diagnostic warning only if LLVM `libomptarget` is absent on the host).
- Fatal error if `ENZO_OMP_OFFLOAD=ON` and `ENZO_PARTICLES EQUAL 128`.
- Automatic per-source device codegen scoping (`ENZO_OMP_OFFLOAD_SOURCES` via `enzo_mark_offload_sources`): only translation units containing OpenMP target kernels or target runtime calls compile with `-fopenmp-targets` / `--offload-arch` (and `SKIP_PRECOMPILE_HEADERS ON`), keeping Host PCH enabled on the ~850 host-only Enzo files and preventing CUDA/HIP device math header collisions in legacy host files.
- Configure-time `check_cxx_source_compiles` probe verifying a minimal `#pragma omp target` kernel compiles and links.
- MPI-to-GPU binding in `src/enzo/CommunicationInitialize.C`: query node-local rank via `MPI_Comm_split_type(..., MPI_COMM_TYPE_SHARED, ...)` and call `omp_set_default_device(local_rank % num_devices)`.

---

## 6. Stacked PR Roadmap (Phases 0–4)

Each phase corresponds to a self-contained, reviewable, zero-warning PR stacked on `perf/gpu-offload`:

### PR 1 (Phase 0): Unified Memory/Execution Foundation & Contiguous `Grid` Slabs
- **Files**: `cmake/EnzoOptions.cmake`, new `cmake/EnzoOpenMPOffload.cmake`, `src/enzo/CMakeLists.txt`, `src/include/EnzoTarget.h`, `src/include/EnzoExec.h`, `src/include/EnzoTraits.h`, `src/enzo/EnzoOpenMP.h/.C`, `src/enzo/EnzoDevicePool.h/.C`, `src/enzo/GridDeviceState.h`, `src/enzo/Grid.h`, `src/enzo/Grid_AllocateGrids.C`, `src/enzo/Grid_destructor.C`, audited `Grid_Delete*.C` / `Grid_CleanUp.C` / `Grid_MHDCTEnergyToggle.C`, `src/enzo/CommunicationInitialize.C`, `New_Grid_WriteGrid.C`, `tests/unit/test_omp_target_pool_residency.C`.
- **Deliverables**: CMake offload module, runtime `ENZO_DEVICE_MODE=auto|gpu|cpu` selector, 128B-padded contiguous slabs with NUMA first-touch / USM / discrete dirty-bit pool, slab-safe slot deallocation across all audited `delete[] BaryonField[...]` sites, H2D/D2H profiling counters, and residency unit tests.

### PR 2 (Phase 1): `BrickBatch` Engine, AMR Ghost/Projection/Flux Spine, Gravity, & Particles
- **Files**: new `src/enzo/BrickBatch.h/.C`, new `src/enzo/EnzoEOSPrimitives.h`, new `src/enzo/EnzoCICPrimitives.h`, `SetBoundaryConditions.C`, `Grid_CopyZonesFromGrid.C`, `Grid_InterpolateBoundaryFromParent.C`, `UpdateFromFinerGrids.C`, `Grid_ProjectSolutionToParentGrid.C`, `Grid_CorrectForRefinedFluxes.C`, `CommunicationReceiveHandler.C`, `Grid_ComputeTimeStep.C`, `SetLevelTimeStep.C`, `MultigridSolver.C`, `Grid_SolveForPotential.C`, `PrepareDensityField.C`, `Grid_DepositParticlePositions.C`, `Grid_ComputeAccelerations.C`, `Grid_UpdateParticlePosition.C`, `Grid_UpdateParticleVelocity.C`, `Grid_CommunicationTransferParticlesOpt.C`, `CopyZonesFromOldGrids.C`, `Grid_SetFlaggingField.C`, `Grid_SlabManagement.C`, `tests/unit/test_multigrid_cic_device.C`.
- **Deliverables**: Halo-overlapped 3D `BrickBatch` dispatcher (zero inter-brick halo copies or MPI traffic), D2D local AMR operations, $O(n_{\text{cell}}^2)$ patch-surface (vs. $O(n_{\text{cell}}^3)$ volume) rank-coalesced MPI super-buffer halo aggregator ($O(1)$ batched GPU pack/unpack launches + 1 `MPI_Isend`/`MPI_Irecv` per peer rank overlapped with local D2D copies), pure-SPMD cell-parallel & batched-particle CFL reduction, pure-SPMD batched `MultigridSolverBatchDevice` with zero-spill batched RHS scaling, and single-source C++ CIC deposit + fused CIC acceleration gather + KDK push + device migrating-particle compaction.
- **Verified GPU Codegen Invariants (Mandatory for Phases 2–4)**:
  1. **Pure-SPMD Target Loops Only**: Use combined `#pragma omp target teams distribute parallel for thread_limit(256)` for all cell/particle kernels; avoid separated `target teams distribute` + inner `parallel` on fine levels, which forces Clang NVPTX Generic mode.
  2. **32-Team Reduction Cap (`kMaxWorkers = 8192`)**: Cap outer GPU reduction loops to at most 32 teams (`thread_limit(256)`) with inner coalesced register grid-stride loops so LLVM DeviceRTL's 256-slot inter-team reduction scratchpad never overflows.
  3. **Zero Reference-Escapes in Device Functions (`ZERO_DEVICE_MALLOC_FREE`)**: Pass small POD structs (`EOSParams`, `FieldIndexBundle`) and return tuples by value inside `ENZO_BEGIN_DECLARE_TARGET` helpers (never `[&]` lambdas or `Real &` out-parameters on local stack scalars), preventing Clang's pre-inliner `CGOpenMPRuntimeGPU` pass from emitting per-cell device-heap `malloc`/`free`.
  4. **Device-Slab Batch Descriptors (`STACK: 0`)**: Upload multi-patch descriptor arrays (`PatchDescriptor`, `RhsScaleSlot`, `PartCflSlot`, `MGDevicePatchDesc`) to pooled device slabs instead of capturing multi-slot C arrays by value and indexing them dynamically (which spills hundreds of bytes per thread to `.local` DRAM).
  5. **GCC 16 Target Lambda Workaround**: Route generic template lambdas through `enzo::exec::detail::KernelBytes<K>` under `#if defined(__GNUC__) && !defined(__clang__)` to avoid GCC 16 `gimplify_adjust_omp_clauses` ICEs under `ENZO_OMP_TARGET_BACKEND=HOST_FALLBACK`.

### PR 3 (Phase 2): L1/Shared-Tiled 3D `PPM_DE` Hydro & Two-Regime C++ Rate/Cooling
- **Files**: new `src/enzo/ppm/PpmKernels.h`, `src/enzo/ppm/Grid_SolvePPM_DE_Tiled.C`, `src/enzo/Grid_SolvePPM_DE.C`, `src/enzo/EvolveLevel.C`, new `src/enzo/cooling/RateCoolKernels.h`, new `src/enzo/cooling/RateCoolDeviceTables.C`, `src/enzo/Grid_SolveRateAndCoolEquations.C`, `src/enzo/Grid_SolveRadiativeCooling.C`, `src/enzo/Grid_GrackleWrapper.C`, `src/enzo/Grid_InterpolateBoundaryFromParent.C`, `src/enzo/Grid_ProjectSolutionToParentGrid.C`, `src/enzo/Grid_CopyPotentialField.C`, `src/enzo/MultigridSolver.C`, `src/enzo/Grid_SlabManagement.C`, `tests/unit/test_ppm_single_source_parity.C`, `tests/unit/test_rate_cool_device.C`.
- **Deliverables**: Single-source axis-templated 3D tiled `PPM_DE` (with on-chip `y`/`z` transpose, `TwoShock`/`HLL`/`HLLC`, `Conservative`/`Positive` reconstruction, centralized EOS/`DualEnergyFormalism`, and device `SubgridFluxes`), single-source C++ 6/9/12-species rate & cooling ODE kernel with persistent device rate tables, and dirty-subset async `Grackle` staging.
- **AMR & Subgrid Gravity Optimization Pass (Verified in Phase 2)**:
  - **Device-Resident `OldAccelSlab_` (`kOldAccel`) & GPU `EL_SAB`**: Keep both `AccelerationField` and `OldAccelerationField` GPU-resident via D2D snapshots in `CopyBaryonFieldToOldBaryonField`, enabling 100% GPU `SetAccelerationBoundary` (`InterpolateBoundaryFromParentBatch`, `ExchangeSiblingHalosCoalesced`, `CheckForExternalReflections`) with `0 B` `kAccel`/`kOldAccel` PCIe traffic on local AMR hierarchies.
  - **Zero-Spill Batched AMR Prolongation, Projection, & Potential Halos (`STACK: 0`)**: Replaced large by-value struct arrays (`ProjFieldFlags`, `InterpFieldFlags`, `ReflectFieldTable`) with pooled device descriptor slabs and collapsed per-field/per-pair synchronous launches into 2 level-wide launches for `ProjectSolutionToParentGridBatch` (`UFG_Proj`), 1 outer-shell launch for `FlushCopyPotentialBatch` (`PDF_Pot`), and at most 4 ghost-shell-only launches for `InterpolateBoundaryFromParentBatch` (`SBC_Parent`, writing directly to child ghost zones without full-volume fine scratch buffers).
  - **L2-Resident Full-Solve Subgrid Multigrid**: In `MultigridSolverBatchDevice`, multi-patch AMR subgrid batches (`num_patches >= 4` with `max_dim <= 38`, preserving multi-SM fine levels for larger `>= 44^3` patches) execute all V-cycles, team-local norm/mean convergence checks, and RB-GS polish inside one single kernel launch with one end-of-solve D2H check.

### PR 4 (Phase 3): Moray RT (`rt-soa-dda`) & Hybrid Star / `ActiveParticle` Offload
- **Files**: new `src/enzo/rt/MorayDeviceKernels.h`, `src/enzo/PhotonPackage.h`, `src/enzo/RadiativeTransferRayTables.h`, `src/enzo/FindCrossSection.C`, `src/enzo/Grid_WalkPhotonPackage.C`, `src/enzo/EvolvePhotons.C`, `src/enzo/Grid_InitializeRadiativeTransferFields.C`, `src/enzo/Grid_FinalizeRadiationFields.C`, `src/enzo/Grid_AddRadiationPressureAcceleration.C`, `src/enzo/Grid_ComputePhotonTimestepHII.C`, `src/enzo/Grid_ComputePhotonTimestep.C`, `src/enzo/Grid_ComputePhotonTimestepTau.C`, `src/enzo/RadiativeTransferComputeTimestep.C`, `src/enzo/SetSubgridMarker.C`, `src/enzo/CommunicationLoadBalancePhotonGrids.C`, `src/enzo/RadiativeTransferLoadBalanceRevert.C`, `src/enzo/Grid_SlabManagement.C`, new `src/enzo/star/StarFeedbackKernels.h`, new `src/enzo/star/Grid_StarFormationDevice.C`, `src/enzo/Grid_StarParticleHandler.C`, `src/enzo/Grid_AddFeedbackSphere.C`, `src/enzo/ActiveParticle.h`, `src/enzo/ActiveParticle_CenOstriker.h`, `src/enzo/ActiveParticle_Kravtsov.h`, `src/enzo/ActiveParticle_PopIII.h`, `src/enzo/Grid_ActiveParticleHandler.C`, `tests/unit/test_photon_soa_dda.C`, new `tests/unit/test_star_feedback_device.C`.
- **Deliverables (Verified in Phase 3)**:
  - **Dual-Policy Moray RT SoA + 3D DDA (`rt-soa-dda`)**: Preserves CPU zero-atomic tile buffers while adding pure-SPMD GPU wavefront kernels (`RunMorayWavefrontHIOnlyDevice` low-register fast path + `RunMorayWavefrontGeneralDevice` multi-frequency/H2-shielding/Compton/RadPressure/clustering path, `0` device `malloc`/`free`, `LOCAL: 0`) backed by persistent `HealpixRayTableDeviceCache`, epoch-invalidated `SubgridMarkerDeviceCache`, coalesced single-slab metadata/control transfers, pure-SPMD 256-lane `ReduceMorayIfrontMaxDevice`, batched GPU `InitializeRadiativeTransferFieldsBatch` / `FinalizeRadiationFieldsBatch` / `CountRadiationCells`, GPU `AddRadiationPressureAcceleration`, and GPU `ComputePhotonTimestepHII` (`0` full-grid `BaryonSlab` transfers across coupled RT + Rate/Cool subcycles).
  - **Hybrid Star & `ActiveParticle` Offload**: Pure-SPMD GPU candidate cell pre-filter (`FilterStarCandidatesDevice`, 4-byte zero-candidate fast path avoiding host `ZeroSolutionUnderSubgrid` and baryon D2H), GPU `CountActiveNormalStarsDevice`, conserved GPU `NORMAL_STAR` (`star_feedback2`) Manhattan stencil deposition (`RunNormalStarFeedbackDevice`), GPU spherical feedback deposition (`ApplyFeedbackSphereDevice` preserving `DualEnergyFormalism` and fixed $\frac{1}{2}B^2$ MHD energy), `ActiveParticle` GPU zero-candidate pre-filter, and complete `RequireOnHost` residency guards across all remaining global `Star`/`ActiveParticle` host hooks (plus `EnsureBaryonSlabCapacity` and initializer `InitializeRadiativeTransferFields` residency safety fixes).

### PR 5 (Phase 4): Tiled `Hydro_RK`, `MHD_RK`, `MHDCT`, `Zeus`, Diffusion, & Optional Device FFT
- **Files**: `src/enzo/hydro_rk/` (`Grid_Hydro3D.C`, `Grid_MHD3D.C`, `HydroSweep*.C`, `MHDSweep*.C`, `EOS.h`), `Grid_MHD_UpdateMagneticField.C`, `Grid_ComputeElectricField.C`, `Grid_MHD_Curl.C`, `Grid_CenterMagneticField.C`, `Zeus_*Transport.C`, `ZeusSource.C`, `ConductHeat`, `CRDiffusion`, and optional `src/enzo/EnzoDeviceFFT.h/.C` (`cuFFT` / `rocFFT` / `oneMKL`), plus legacy files emitting Clang-only `-Wall` diagnostics.
- **Deliverables**: Full multi-solver parity across Enzo's hydro/MHD/diffusion suite on the unified `BrickBatch` architecture without touching legacy `ECUDA`, plus a **final repo-wide LLVM/Clang strict `-Wall` zero-warning sweep** across all Enzo targets (`enzo`, `inits`, `enzohop`, `ring`, `anyl`, `P-GroupFinder`, `lcaperf`, unit tests) in both 64-bit and 32-bit precision modes (fixing all pre-existing Clang `-Wvla-cxx-extension`, FP32 `-Wliteral-range` / `-Wimplicit-const-int-float-conversion`, `-Wunused-private-field`, `-Wmismatched-new-delete`, `-Wunused-function`, and `-Wself-assign` diagnostics at their root causes with zero `-Wno-*` suppressions).

---

## 7. Verification & Acceptance Criteria

### 1. Zero-Warning Build & Formatting Matrix
Every PR must pass `./scripts/enzo-lint.sh format-check --base rt-soa-dda` and compile with **0 warnings** (`-Wall -O3`) across all GCC configurations and **0 new / `-Wopenmp-target` warnings** on modified/new files under LLVM/Clang `-Wall` during Phases 0–3, culminating in **0 total warnings repo-wide under LLVM/Clang strict `-Wall` (both 64-bit and 32-bit precision)** at the end of Phase 4:

```bash
# Serial CPU (verifies zero -Wunknown-pragmas & no PCH-masked missing includes)
cmake -S . -B build_serial -G Ninja -DCMAKE_BUILD_TYPE=Release -DENZO_ENABLE_PCH=OFF
cmake --build build_serial --parallel 12 > /tmp/build_serial.log 2>&1
grep -iE "warning:" /tmp/build_serial.log

# Multicore CPU OpenMP (verifies native Layer 2A CPU+SIMD performance & zero regressions)
cmake -S . -B build_omp_cpu -G Ninja -DCMAKE_BUILD_TYPE=Release -DENZO_USE_OPENMP=ON
cmake --build build_omp_cpu --parallel 12 > /tmp/build_omp_cpu.log 2>&1

# Portable GPU Offload (tested with both OMP_TARGET_OFFLOAD=MANDATORY and ENZO_DEVICE_MODE=cpu)
cmake -S . -B build_omp_gpu -G Ninja -DCMAKE_BUILD_TYPE=Release \
  -DENZO_USE_OPENMP=ON -DENZO_OMP_OFFLOAD=ON -DENZO_OMP_TARGET_ARCH=<arch>
cmake --build build_omp_gpu --parallel 12 > /tmp/build_omp_gpu.log 2>&1

# FP32 + 32-bit Ints Precision Matrix
cmake -S . -B build_omp_gpu_fp32 -G Ninja -DCMAKE_BUILD_TYPE=Release \
  -DENZO_USE_OPENMP=ON -DENZO_OMP_OFFLOAD=ON \
  -DENZO_PRECISION=32 -DENZO_PARTICLES=32 -DENZO_INTEGERS=32 -DENZO_PARTICLE_IDS=32
```

### 2. Automated CTest Unit & Parity Suite (`tests/unit/`)
- `test_omp_target_pool_residency`: Validates 128-byte slab alignment, slab-safe `FreeBaryonFieldSlot`, `GridDeviceState` dirty-bit transitions, `kWriteOverwrite` zero-transfer allocation, and exact expected H2D/D2H byte counts under both GPU and CPU runtime modes.
- `test_ppm_single_source_parity`: Verifies CPU tiled, GPU tiled, and legacy Fortran `PPM_DE` match to `< 1e-12` relative L2/Linf in FP64 (`< 1e-5` in FP32) across `TwoShock`, `HLL`, `HLLC`, `DualEnergyFormalism`, passive colours, and `SubgridFluxes`.
- `test_multigrid_cic_device`: Verifies batched GPU `MultigridSolverBatch`, C++ CIC mass conservation, and fused CIC acceleration parity against CPU OpenMP.
- `test_rate_cool_device`: Verifies 6-, 9-, and 12-species stiff ODE trajectories across $T \in [10, 10^9]\,\mathrm{K}$ and $n \in [10^{-6}, 10^{12}]\,\mathrm{cm}^{-3}$ against `solve_rate_cool.F90`.
- `test_photon_soa_dda`: Extends `tests/unit/test_photon_soa_dda.C` to validate GPU DDA ray stepping, atomic rate deposition, and ray split/exit compaction.
- `test_gpu_batch_abstractions`: Validates Layers 1–3 (`StagingPack`, `PersistentDeviceBuffer`, `ParticleSlabLayout`, `EnzoExec`/`EnzoBatchExec` tiled/segmented/reduction/compaction/bitmask primitives, `EnzoBoxGeometry`, `EnzoProlongationKernels`, target-offloadable `EnzoEOS.h`, and multi-threaded `thread_local` `EnzoScratchPool`).

### 3. Containerized GTX 1050 (`sm_61`) LLVM 19 + CUDA 12.6 Verification (`Dockerfile`)
On Linux hosts whose distribution ships CUDA 13.x (which dropped offline Pascal `sm_61` support) alongside an NVIDIA GeForce GTX 1050 (2 GiB VRAM, Pascal `sm_61`), use the repository's Ubuntu 24.04 LTS + CUDA 12.6.3 + LLVM 19 `Dockerfile`:

```bash
# Build reusable LLVM 19 + CUDA 12.6.3 sm_61 offload container
docker build -t enzo-llvm-cuda12:latest .

# Configure and build Enzo with default LLVM/Clang NVPTX sm_61 offload (user-owned build dir)
docker run --rm --user 1000:1000 --gpus all \
  -v "$PWD:$PWD" -w "$PWD" enzo-llvm-cuda12:latest \
  cmake -S . -B build_gpu_sm61 -G Ninja -DCMAKE_BUILD_TYPE=Release \
        -DENZO_OMP_OFFLOAD=ON -DENZO_OMP_TARGET_ARCH=sm_61

docker run --rm --user 1000:1000 --gpus all \
  -v "$PWD:$PWD" -w "$PWD" enzo-llvm-cuda12:latest \
  cmake --build build_gpu_sm61 --parallel 12

# Verify real GPU offload (OMP_TARGET_OFFLOAD=MANDATORY) & Phase 0 benchmark/transfer metrics
docker run --rm --user 1000:1000 --gpus all \
  -e OMP_TARGET_OFFLOAD=MANDATORY -e ENZO_OMP_PROFILE=1 \
  -v "$PWD:$PWD" -w "$PWD" enzo-llvm-cuda12:latest \
  ctest --test-dir build_gpu_sm61 --output-on-failure
```

### 4. End-to-End Physics, MPI, CPU/GPU Scaling, & Per-Group H2D/D2H Metrics
- **Physics & Multi-Rank MPI Parity** (sequential 1-rank and 2-rank runs with `env -u OMP_PLACES OMP_PROC_BIND=false mpirun --bind-to none`): `ShockTube`, `DoubleMach`, `Hydro3DCollapse`, `TestGravitySphere`, `CosmologySimulation/dm_only`, `CosmologySimulation/amr_cosmology`, `PhotonTest`, `MHDOrszagTang`.
- **Phase-by-Phase CPU vs. GPU Performance & Transfer Reporting**: Every phase records side-by-side scaling and transfer metrics (`ENZO_OMP_PROFILE=1`):
  - **32-Bit GPU Performance Benchmarking (Phases 1–7)**: Phase 0 established the one-time 64-bit vs. 32-bit GPU baseline on the consumer Pascal GTX 1050 (confirming the expected ~34× FP32 ALU speedup due to Pascal's 1:32 FP64:FP32 throughput ratio). From **Phase 1 onward**, 64-bit GPU performance benchmarks are removed: run GPU performance and scaling benchmarks exclusively in **32-bit precision (`ENZO_PRECISION=32, ENZO_PARTICLES=32, ENZO_INTEGERS=32, ENZO_PARTICLE_IDS=32`)** alongside CPU Serial and CPU OpenMP thread scaling (`1, 2, 4, 6` threads), while limiting 64-bit GPU checks to compilation and fast CTest unit/parity suites.
  - Per-`FieldGroup` `[OMP_GPU_XFER]` / `[OMP_GPU_GRP]` H2D, D2H, and D2D call counts, MiB transferred, effective PCIe/GDDR5 throughput (GB/s), `% of step wall time`, slab pool hit rates, and peak VRAM footprint (respecting the 2 GiB GTX 1050 ceiling via `ENZO_DEVICE_POOL_MAX_MB`, default `256` MiB cached free slabs).
- **CPU Non-Regression Gate**: Benchmark `CosmologySimulation/amr_cosmology` on CPU OpenMP (`ENZO_OMP_OFFLOAD=OFF` and offload binary with `ENZO_DEVICE_MODE=cpu`) against `rt-soa-dda` baseline to confirm equal or faster wall time.
- **GPU Residency Gate**: Confirm via `ENZO_OMP_PROFILE=1` (`[OMP_GPU_XFER]` / `[OMP_GPU_GRP]`) and `nsys` / `rocprof` / `LIBOMPTARGET_PROFILE` that steady-state pure-GPU AMR subcycles execute **zero full-grid `BaryonSlab` transfers** and spend **< 5% of step wall time** in host-device data movement.
