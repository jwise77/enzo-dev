# Portable OpenMP CPU and GPU Offloading Architecture in Enzo 4.0

> **Reference Document Status**
>
> - **Enzo Version:** Enzo 4.0, documented through commit `cb55cab95` on `perf/gpu-tuning` (covering the PR 10–12 architectural stack and the December 2026 CPU, GPU, and I/O tuning sprints).
> - **Companion Guide:** Deep-dive architecture reference for Section 4 of [docs/enzo4_modernization_and_developer_guide.md](./enzo4_modernization_and_developer_guide.md).
> - **Scope:** Implemented five-layer hybrid CPU OpenMP and portable OpenMP 5.1/5.2 GPU target offloading architecture via `ENZO_OMP_OFFLOAD`, covering slab memory, rank-level SoA particle and star stores, residency tracking, solver coverage, GPU codegen invariants, load balancing, toolchain setup, runtime tuning, and verification.

## Executive Overview

Modern supercomputers combine high CPU core counts per node with discrete GPUs or coherent unified-memory accelerators from NVIDIA, AMD, and Intel. Pure MPI execution leaves memory bandwidth on the table and wastes host RAM by replicating adaptive mesh refinement (AMR) hierarchy metadata and cooling tables across every rank. Conversely, vendor-specific CUDA kernels tie a community astrophysics code to a single hardware ecosystem and force developers to maintain divergent solver implementations.

Enzo 4.0 resolves this trade-off by pairing deep multicore CPU OpenMP parallelization with portable OpenMP 5.1/5.2 GPU target offloading under `ENZO_OMP_OFFLOAD`, while retiring legacy `ECUDA` `.cu` solvers and `f2c.h` completely. Rather than decorating legacy loops with naive target pragmas, the codebase organizes memory layout, execution dispatch, single-source C++17/20 physics kernels, level orchestration, and non-blocking MPI-3+ communication into five decoupled layers. Building on that foundation, Enzo 4.0 adds rank-level Structure-of-Arrays (SoA) particle, star, and active-particle stores (`RankParticleStore`, `RankStarTable`, `RankActiveParticleTable`), topology-aware (`LoadBalancing = 5`) and sparse-domain radiative-transfer (`RTLoadBalanceOverlay`) load balancing, a pure OpenMP-target 3D Stockham Level-0 FFT, single-launch persistent SM-pinned Schwarz multigrid, and a pipelined async pinned PCIe bounce ring. Pure CPU OpenMP and serial builds carry zero offload overhead. Moreover, offload-compiled binaries fall back to native CPU OpenMP and SIMD execution on CPU-only nodes instead of relying on slow compiler host emulation.

This reference document explains the physical and hardware motivations behind that five-layer architecture and documents each layer alongside its core source modules. It catalogs current solver offload coverage, steady-state PCIe transfer budgets, and the GPU codegen invariants required for zero-spill compilation. The closing sections provide practical CMake toolchain recipes, containerized build workflows, runtime environment controls, and verified performance and tuning lessons across workstation, integrated, and leadership-class cluster hardware.

## Table of Contents

1. [Hardware Targets, Constraints, and Engineering Principles](#1-hardware-targets-constraints-and-engineering-principles)
2. [Why Naive Single-Pragma Offloading Regresses on CPUs or GPUs](#2-why-naive-single-pragma-offloading-regresses-on-cpus-or-gpus)
3. [The Five-Layer CPU and GPU Execution Architecture](#3-the-five-layer-cpu-and-gpu-execution-architecture)
4. [End-to-End `EvolveLevel` Residency and Subsystem Coverage](#4-end-to-end-evolvelevel-residency-and-subsystem-coverage)
5. [Mandatory GPU Codegen and Portability Invariants](#5-mandatory-gpu-codegen-and-portability-invariants)
6. [CMake Build System, Toolchain Selection, and Containerized Builds](#6-cmake-build-system-toolchain-selection-and-containerized-builds)
7. [Runtime Configuration, Launch Hygiene, and Profiling](#7-runtime-configuration-launch-hygiene-and-profiling)
8. [Verification Suite, Verified Performance, and Planned Extensions](#8-verification-suite-verified-performance-and-planned-extensions)

## 1. Hardware Targets, Constraints, and Engineering Principles

Enzo 4.0 supports five hardware classes from a single portable C++17/20 and Fortran codebase. Discrete NVIDIA GPUs execute `nvptx64` code built with LLVM/Clang 18--23 `libomptarget`, NVIDIA HPC SDK `nvc++`, or GCC `-foffload=nvptx-none`, verified across Pascal `sm_61`, Volta `sm_70`, Ada Lovelace `sm_89`, and Hopper `sm_90`. AMD Instinct accelerators execute `amdgcn` targets under ROCm `amdclang++`, upstream LLVM, or HPE Cray `CC`. Intel data center and integrated accelerators target `spir64` via oneAPI `icpx`, verified on Iris Xe Level Zero. Coherent unified-memory superchips and APUs, including NVIDIA Grace-Hopper GH200, AMD MI300A, and integrated Xe platforms, activate zero-copy memory sharing through `-DENZO_OMP_UNIFIED_MEMORY=ON`. Multicore x86-64, ARMv9, and Power CPUs remain first-class targets whether or not an accelerator is installed.

Four strict engineering constraints govern every module in this stack:

1. **Zero CPU Regression:** Pure CPU OpenMP builds with `ENZO_USE_OPENMP=ON` and `ENZO_OMP_OFFLOAD=OFF`, along with serial builds, incur zero target-runtime overhead. When an offload-compiled binary launches on a CPU-only node, or when `ENZO_DEVICE_MODE=cpu` or `OMP_TARGET_OFFLOAD=disabled` is set, execution branches once above each kernel directly to native CPU OpenMP and SIMD loops.

2. **Complete Retirement of Legacy `ECUDA`:** Legacy vendor-locked CUDA sources including `cuPPM.cu`, `CudaMHD.cu`, and `CUDAUtil.cu`, together with the `ENZO_USE_CUDA` option, all `#ifdef ECUDA` guards, and `f2c.h`, have been deleted from Enzo 4.0. Portable OpenMP target offloading is the sole GPU backend.

3. **Zero Compiler Warnings and Fixed Precision ABI:** Every target compiles with zero warnings under `-O3 -Wall` across GCC, LLVM/Clang, and Intel LLVM, including `-DENZO_ENABLE_PCH=OFF` in both FP64 and FP32 modes. All code uses `src/include/EnzoTypes.h` for `Real`, `Coord` or `FLOAT`, permanent 32-bit `int` and `unsigned int`, and unconditional 64-bit `PINT`, paired with `src/include/EnzoTraits.h`. Because GPUs lack native 80-bit or 128-bit `long double` execution units, CMake rejects combining `ENZO_OMP_OFFLOAD=ON` with `ENZO_PARTICLES=128`. For deep-AMR radiative transfer parity, `ENZO_PARTICLES=64` is the recommended production default because experimental `ENZO_PARTICLES=32` diverges on 10-level AMR RT hierarchies.

4. **Single-Source Physics and Pragma Safety:** Serial CPU, multicore CPU OpenMP, and GPU target paths share one C++ mathematical implementation, routing equation-of-state, `DualEnergyFormalism`, and magnetic-energy operations through `src/enzo/EnzoEOS.h`. Every C and C++ `#pragma omp` directive sits inside `#ifdef _OPENMP`, and offload directives sit inside `#ifdef ENZO_OMP_OFFLOAD`, preventing `-Wunknown-pragmas` in serial builds. Exceptions such as `ENZO_FAIL` and `ENZO_VFAIL` never cross OpenMP or target boundaries. CPU parallel regions capture failures in `enzo_omp::ParallelExceptionGuard`, whereas GPU kernels record atomic error codes via `enzo::exec::latch_device_error` for host reporting after synchronization.

## 2. Why Naive Single-Pragma Offloading Regresses on CPUs or GPUs

Decorating existing CPU OpenMP loops with bare `#pragma omp target teams distribute parallel for collapse(3)` directives and relying on runtime host fallback degrades performance on CPUs, GPUs, or both. Six architectural mismatches between multicore CPUs and massively parallel GPUs explain why Enzo requires a layered design instead of single-pragma offloading.

First, compiler host-fallback emulation for `target teams` introduces severe overhead on CPU-only nodes. When an offload binary drops back to host execution through runtime emulation or an `if(target: false)` clause, several runtimes serialize teams or create oversubscribed nested thread pools. That behavior breaks NUMA locality and suppresses `#pragma omp simd` vectorization. Branching once outside each kernel via `enzo::target::gpu_active()` keeps CPU and GPU dispatch cleanly separated.

Second, CPUs and GPUs optimize opposite memory hierarchies. Multicore CPUs rely on large L1, L2, and L3 caches backed by 200--400 GB/s DRAM, so writing intermediate 3D reconstruction or flux arrays back to main memory evicts hot cache lines. GPUs provide 1.5--8 TB/s high-bandwidth memory (HBM) with tiny per-thread caches. Legacy CPU idioms such as `thread_local std::vector<Real>` workspaces or 2D `dslice` and `eslice` copies are illegal inside target regions and waste memory bandwidth. Fixed compile-time tile buffers satisfy both architectures by staying inside L1 stack memory on CPUs and registers or team-local storage on GPUs.

Third, transverse sweeps along `y` and `z` incur strided memory accesses with strides of `nx` and `nx * ny`. Both CPU SIMD lanes and GPU SIMT warps lose throughput on strided loads unless 2D or 3D tiles are loaded contiguously along `x` and transposed on-chip before stencil evaluation.

Fourth, scatter-accumulate workloads behave oppositely across thread counts. During Cloud-in-Cell (CIC) particle deposition and Moray radiative transfer, thread-privatized tile buffers eliminate cache-line contention across 16--128 CPU cores. Replicating per-thread grids across 100,000+ GPU threads would exhaust VRAM immediately; instead, hardware L2 and team-shared `#pragma omp atomic update` instructions handle GPU accumulation at high throughput with no extra grid storage.

Fifth, multigrid self-gravity exposes launch and barrier latency. On CPUs, `src/enzo/MultigridSolver.C` keeps one persistent `#pragma omp parallel` team open across the entire V-cycle with sub-microsecond barriers and drops to `#pragma omp single` below 2,048 cells. On discrete GPUs, separate kernel launches for each V-cycle level and each `PotentialIterations` pass stall behind host-launch latency. Enzo avoids that overhead through `MultigridSolverPersistentDevice`, which executes entire multi-iteration Schwarz solves inside a single persistent SM-pinned launch using `< 2 us` atomic and `__threadfence()` GPU cross-SM barriers, 3-plane L1-hot wavefront Red-Black Gauss-Seidel (RBGS), and NVPTX warp-shuffle reductions.

Sixth, mixed C++ and Fortran device linking remains fragile across production toolchains. Calling Fortran `omp declare target` subroutines from C++ target regions fails device link-time optimization whenever compilers differ, most notably under `clang++` paired with `gfortran`, because `gfortran` cannot emit LLVM device bitcode for `clang-linker-wrapper`. Every GPU-offloaded physics kernel in Enzo 4.0 is therefore implemented in pure single-source C++17/20.

Finally, default host-runtime OpenMP spin-wait policies actively interfere with asynchronous GPU execution. Spinning idle host threads contend for physical cores and starve CUDA driver callback threads (such as `cuLaunchHostFunc`), creating severe wall-time cliffs on workstation and cluster nodes alike. When GPU offloading is active, `CommunicationInitialize.C` automatically disables spin-wait via `kmp_set_blocktime(0)` unless the user explicitly sets `OMP_WAIT_POLICY` or `KMP_BLOCKTIME`.

## 3. The Five-Layer CPU and GPU Execution Architecture

To sustain high performance on both CPUs and GPUs without duplicating solver equations or staging boilerplate, Enzo 4.0 separates execution into five layers. Data residency and aligned allocation sit at the bottom, followed by dual CPU/GPU dispatch, single-source physics kernels, level-wide batch orchestration, and multi-GPU MPI-3+ scaling at the top.

```text
+-----------------------------------------------------------------------------+
| Layer 5: Multi-GPU, Non-Blocking MPI-3+, Load Balancing & Parallel I/O      |
|          src/enzo/mpi/ (zero blocking P2P MPI, EnzoMpiExchange DSU wave     |
|          scheduler, NeighborhoodGraphPlan, SparseExchangeNBX, AsyncRT),     |
|          src/enzo/lb/ (LB=5 topology/Kalman), RTLoadBalanceOverlay (ATPHR), |
|          DistributedSourceLET, RankStarTable, DistributedSphereEngine,      |
|          RepartitionRootGrids & 8-thread parallel HDF5 pread I/O            |
+-----------------------------------------------------------------------------+
| Layer 4: Level Orchestration & Work Partitioning (EnzoLevelPipeline.{h,C})  |
|          WorkPartition (Heavy/Light), BoundaryFieldTarget (retiring SAB),   |
|          DetermineSubgridSizeExtrema (GPU vs CPU bounds), PPM/RK2/gravity/  |
|          DepositRankParticlesLevel/FlushLevelParticleMutations/halo/RT      |
+-----------------------------------------------------------------------------+
| Layer 3: Single-Source Physics & Geometry Kernels                           |
|          BrickBatch, EnzoEOS.h, EnzoCICPrimitives.h, EnzoBoxGeometry.h,     |
|          EnzoProlongationKernels.h, EnzoScratchPool.h, src/enzo/ppm/        |
|          (VRAM-chunked active-subbox, uniform-dx, upwind TwoShock),         |
|          src/enzo/rk/ (+ hp & non-ideal MHD), src/enzo/cooling/             |
|          (kSpec9Cloudy4D streaming 4D Cloudy), src/enzo/rt/ (Moray SoA+DDA, |
|          8x8x8 brick LW, lazy SubgridMarker), src/enzo/particles/           |
|          (RankParticleStore/Kernels/Rebin, DistributedSphereEngine),        |
|          src/enzo/star/, Stockham L0 GPU FFT, persistent Schwarz MG         |
+--------------------------------------+--------------------------------------+
| Layer 2A: Native CPU OpenMP / Serial | Layer 2B: OpenMP GPU Target Dispatch |
| - EnzoExec.h + EnzoOpenMP.h          | - EnzoExec.h + EnzoBatchExec.h       |
| - choose_grid_threads (tiny-grid cap)| - for_each_tile_offsets_batch        |
| - ParallelExceptionGuard             |   (int32_t prefix offsets)           |
| - 64B-aligned L1 stack scratch       | - OffloadCallable<K> wrapper         |
| - thread_local EnzoScratchPool       | - for_each_tiled_batch<kTile>        |
| - Persistent-team MG V-cycle         | - for_each_segmented (upper_bound)   |
| - Strict IEEE -fno-math-errno SIMD   | - Auto kmp_set_blocktime(0)          |
|                                      | - Persistent SM-pinned Schwarz MG    |
+--------------------------------------+--------------------------------------+
| Layer 1: 128B-Aligned Slabs, Pooled Arenas, Async Bounce Ring & Residency   |
|          EnzoDevicePool.{h,C} (split locks, 64 MiB native/managed arenas,   |
|          4x8 MiB pipelined async pinned bounce ring, ScopedBatchH2D/Zero,   |
|          cuMemsetD8_v2/Async, 1.5 GiB headroom, demand-scaled eviction,     |
|          trim_device_free_caches), GridDeviceState.h (14 FieldGroups,       |
|          require_on_device_masked), RankParticleStore device channels,      |
|          EnzoDeviceStaging.h, Grid_SlabManagement.C                         |
+-----------------------------------------------------------------------------+
```

### 3.1 Layer 1: 128-Byte Aligned Slabs, Pooled Device Arenas, and Residency Tracking

Legacy `grid::AllocateGrids()` issued up to 30 separate `new Real[size]` allocations per AMR patch, alongside individual allocations for old baryon fields, MHD fields, gravity fields, and particle arrays. Because AMR dimensions include `+ 2 * NumberOfGhostZones`, total cell counts rarely align to 64-byte CPU vector lanes or 128-byte GPU memory sectors. Separate allocations also forced `libomptarget` to track tens of thousands of individual pointer mappings on deep AMR hierarchies.

Enzo 4.0 replaces fragmented per-field allocations in `Grid_SlabManagement.C` and `Grid_AllocateGrids.C` with contiguous 128-byte-padded slabs aligned to `enzo::target::kSlabAlignBytes = 128`. Each baryon field begins at `BaryonField[f] = BaryonSlab_ + f * field_stride`, where `align_up_elements` rounds `GridSize` up to multiples of 16 `double` or 32 `float` elements. Every field aligns simultaneously for CPU AVX-512 or SVE vector loads and GPU HBM coalescing while keeping legacy `BaryonField[f][idx]` C++ and Fortran indexing intact. Offloaded kernels receive one `Real *d_baryon_slab` base pointer through `is_device_ptr` together with `field_stride`, eliminating `O(N_grids * N_fields)` runtime pointer lookups.

The same slab convention governs every array family on `class grid` in `src/enzo/Grid.h`: `BaryonSlab_`, `OldBaryonSlab_`, `MHDFieldSlab_`, `OldMHDFieldSlab_`, `PotentialSlab_`, `GravMassSlab_`, `GravMassParticlesSlab_`, `AccelSlab_`, `OldAccelSlab_`, `FlaggingSlab_`, plus transitional `ParticleSlab_` and `ParticleAccelSlab_`. For production particle storage, `RankParticleStore` in `src/enzo/particles/RankParticleStore.{h,C}` replaces fragmented per-grid particle slabs with a single rank-wide, `(level, local_grid_idx)` CSR-segmented Structure-of-Arrays (SoA) container backed by `EnzoDevicePool` host and device channel buffers, monotonic 64-bit particle IDs, tombstone deletion with graveyard logging, and opt-in `/RankParticles` HDF5 checkpoint I/O. Contiguous per-grid particle byte-offset arithmetic and target-callable 3D particle copies remain in `src/enzo/EnzoParticleSlabLayout.h` via `ParticleSlabLayout` and `copy_one_particle_3d` for compatibility paths. Subgrid boundary flux arrays across AMR levels use pooled `LevelFluxArena` storage in `src/enzo/CreateFluxes.C` and `src/enzo/FinalizeFluxes.C` to eliminate per-subcycle heap churn.

Because slab-backed `BaryonField[f]` slots point into the interior of `BaryonSlab_`, calling `delete[] BaryonField[f]` directly would corrupt the heap. `grid` tracks `[BaryonSlab_, BaryonSlabEnd_)` and equivalent bounds for every slab family, exposing `IsSlabOwned*Ptr`, `FreeBaryonFieldSlot`, and `AllocBaryonFieldSlot`. Whole-grid teardown routines free any out-of-slab standalone slots with `delete[]` and return the contiguous slab once to `EnzoDevicePool`. Dynamic field additions repack the slab cleanly through `EnsureBaryonSlabCapacity`, whereas temporary scratch buffers remain outside slab bounds or use `enzo::ScratchScope`.

`EnzoDevicePool.{h,C}` supports three hardware residency modes selected at compile time or runtime:

- **Host NUMA First-Touch Mode:** Active when `ENZO_OMP_OFFLOAD=OFF` or `gpu_active()` is false. Pooled 128-byte-aligned host slabs are zeroed via `zero_host_slab_numa` under `#pragma omp parallel for schedule(static)` whenever `count >= 16384`, faulting physical pages onto local NUMA sockets. Residency hooks compile to no-ops.

- **Unified Shared Memory Mode:** Active when `ENZO_OMP_UNIFIED_MEMORY=ON`, which emits `#pragma omp requires unified_shared_memory` in offload translation units. One coherent slab pointer satisfies `d_ptr == h_slab` and enters `Residency::kBothValid` immediately, removing all H2D and D2H copies on GH200, MI300A, and integrated Xe systems.

- **Pooled Discrete Device Mirror Mode:** Active on discrete GPUs under `ENZO_OMP_OFFLOAD=ON`. To eliminate driver allocation stalls and host lock contention during `RebuildHierarchy`, `DevicePoolState` separates `native_mtx`, `managed_mtx`, and 16 `live_shards` mutexes without nesting locks. Native device allocations up to 8 MiB (`kDevArenaMaxSlabBytes`) sub-allocate from 64 MiB (`kDevArenaChunkBytes`) `omp_target_alloc` arenas. Similarly, CUDA managed fallback slabs up to 4 MiB (`kManagedArenaMaxSlabBytes`) sub-allocate from 64 MiB (`kManagedArenaChunkBytes`) `cuMemAllocManaged` arenas. `VramInfoCache` caches `cuMemGetInfo_v2` queries across a 10 ms TTL, 64 calls, or 256 MiB of allocation delta, invalidating on frees so headroom checks avoid per-allocation driver ioctls. When free VRAM falls below `ENZO_VRAM_HEADROOM_MB`, which defaults to 1536 MiB (1.5 GiB, capped at 25% of total VRAM), new slabs spill safely to CUDA managed memory with `prefetch_managed_to_device` and rate-limited `[OMP_GPU_WARN]` diagnostics. The sticky managed-fallback bypass has been removed so allocations return immediately to native HBM once headroom recovers. Before triggering pressure D2H evictions, `trim_device_free_caches()` reclaims idle cached device slabs without unregistering pinned host slabs. Across deeper AMR levels, `EvolveLevel.C` scales the default pressure-gated eviction watermark dynamically to finer-level demand via `min(default_20pct, max(3 GiB, 2 * finer_baryon_bytes + 2.5 GiB))`, moving inactive `OldBaryonField` and `OldAccelerationField` GPU slabs back to host memory only when finer levels genuinely require headroom. Dead `kGravMass` device slabs are also discarded alongside `kOldBaryons` and `kOldAccel` on `EvolveLevel` exit.

Five staging, zeroing, and I/O utilities in `EnzoDevicePool.h`, `src/enzo/EnzoDeviceStaging.h`, and the HDF5 readers minimize launch, transfer, and restart overhead. A 4-slot by 8 MiB (`kBounceSlots = 4`, `kBounceSlotBytes = 8 MiB`) pipelined asynchronous pinned H2D/D2H bounce ring drives `ScopedBatchH2D`, accumulating small sub-requests per slot and executing a single OpenMP-parallel host-to-pinned `memcpy` before submitting back-to-back `cuMemcpyHtoDAsync` transfers. This eliminates both one-shot slab pinning overhead and small-slab DMA bubbles, lifting V100 `DEV_H2D` throughput from 8.74 to 9.40 GB/s. For zeroing, single-slab `zero_device_slab` calls route through `cuMemsetD8_v2`, while `ScopedBatchZero` and `ScopedBatchH2D` batch multiple clears via `cuMemsetD8Async`. Complementary to batch zeroing, `GridDeviceState::require_on_device_masked` uploads only contiguous non-zero field runs over PCIe and clears known-zero runs (such as newly appended restart RT fields) directly on the GPU. `ScopedStagingBuffer` checks out reusable, monotonically growing pinned-host and device buffer pairs, powering `enzo::staging::StagingPack` to upload heterogeneous descriptor arrays in one 128-byte-aligned H2D transfer. `enzo::staging::PersistentDeviceBuffer` backs static and level-persistent device caches such as HEALPix ray tables, `SubgridMarker` slabs, and Moray ping-pong queues, intentionally using a trivial destructor so process exit never calls `omp_target_free` after `libomptarget` teardown. On the restart I/O side, `Group_ReadAllData.C` and `Grid_Group_ReadGrid.C` cache up to 8 read-only HDF5 file handles, execute 8-thread parallel contiguous HDF5 `pread` and row-scatter loads, and perform parallel deferred first-touch zeroing of restart host baryon slabs in `FlushDeferredGroupReads`.

Per-grid residency is tracked by `GridDeviceState` in `src/enzo/GridDeviceState.h`, which maintains a 2-bit atomic state cycling among `kUnallocated`, `kHostValid`, `kDeviceValid`, and `kBothValid`, plus a pooled device pointer across 14 field groups spanning `kAllFields = 0x3FFFu`. Calling `grid::RequireOnDevice` with `AccessMode::kWriteOverwrite` claims device storage without copying stale host bytes over PCIe. Conversely, `grid::RequireOnHost` guards HDF5 checkpoints, `libyt` hooks, and host-only solvers, triggering lazy D2H copies only when host memory is stale. Every transfer increments per-group counters in `PoolStats` and `enzo_omp::ProfSection`, specifically `PROF_DEV_H2D`, `PROF_DEV_D2H`, and `PROF_DEV_ALLOC`, for `ENZO_OMP_PROFILE=1` reporting.

| Bit | `FieldGroup` | Backing `grid` Slab | Steady-State Residency Behavior |
| :-: | :-- | :-- | :-- |
| 0 | `kBaryons` | `BaryonSlab_` | Device-resident across entire `EvolveLevel` subcycles |
| 1 | `kOldBaryons` | `OldBaryonSlab_` | D2D snapshot; pressure-evicted when inactive across deeper levels |
| 2 | `kMhdCt` | `MHDFieldSlab_` | Face-centered `MagneticField` and `ElectricField` for `MHD_Li` |
| 3 | `kOldMhdCt` | `OldMHDFieldSlab_` | Previous-step face-centered MHD snapshot |
| 4 | `kPotential` | `PotentialSlab_` | Device-resident across `Multigrid`, `PotentialIterations`, and shell copies |
| 5 | `kAccel` | `AccelSlab_` | Device-resident across gravity, `SetAccelerationBoundary`, hydro, and CIC gather |
| 6 | `kGravMass` | `GravMassSlab_` | Device-resident across `PrepareDensityField` and `Multigrid`; discarded on `EvolveLevel` exit |
| 7 | `kParticles` | `RankParticleStore` device channels (legacy `ParticleSlab_`) | Rank-wide SoA resident across CIC deposit, accel gather, KDK push, Morton rebin, and NBX migration |
| 8 | `kFluxes` | Subgrid flux buffers | Pooled via `LevelFluxArena` with batched device pack and correction |
| 9 | `kRtFields` | RT photo-rate fields | Device-resident across Moray RT and coupled `RateCool` subcycles |
| 10 | `kFlagging` | `FlaggingSlab_` | Device-resident during `SetFlaggingField` and `FindSubgrids`; compact flagging D2H on regrid |
| 11 | `kGravMassParticles` | `GravMassParticlesSlab_` | Device-resident across CIC particle deposit and GMF assembly |
| 12 | `kParticleAccel` | `RankParticleStore` accel channels (legacy `ParticleAccelSlab_`) | Store-backed device-resident across fused CIC acceleration gather and velocity kicks |
| 13 | `kOldAccel` | `OldAccelSlab_` | D2D snapshot supporting unified `BoundaryFieldTarget::Acceleration` boundary updates |

### 3.2 Layer 2: Dual-Dispatch Execution Engine and Hybrid CPU Threading

Layer 2 abstracts loop execution so one C++ functor compiles to native OpenMP and SIMD on CPUs and to OpenMP 5.1/5.2 `target teams` kernels on GPUs. `src/include/EnzoTarget.h` defines `ENZO_BEGIN_DECLARE_TARGET` and `ENZO_END_DECLARE_TARGET`, adapting automatically between OpenMP 5.1 `begin declare target` and pre-5.1 `declare target` syntax while expanding empty when offloading is disabled. The same header manages thread-safe runtime mode selection across `DeviceMode::kAuto`, `kGpu`, `kCpu`, and `kHostTargetTest`, controlled through `ENZO_DEVICE_MODE` and `OMP_TARGET_OFFLOAD=disabled`. Callers query active state via `offload_compiled()`, `unified_memory_compiled()`, `gpu_active()`, `target_device()`, and `initialize_device_runtime`.

`src/include/EnzoExec.h` provides the core single-source dispatch primitives: `parallel_for_1d` for 32-bit `int` and 64-bit `std::int64_t` ranges, `parallel_reduce_min`, `parallel_reduce_max`, `parallel_reduce_sum`, and `for_each_brick<ScratchT>`. Every entry point enforces `static_assert(std::is_trivially_copyable_v<KernelT>)` so kernels cannot accidentally capture `grid *this`, `std::vector`, or host references. To preserve portability across GCC `HOST_FALLBACK` builds, `enzo::exec::detail::OffloadCallable<K>` byte-copies generic lambdas under GNU compilers, avoiding GCC's `gimplify_adjust_omp_clauses` internal compiler error. On Clang, Intel LLVM, and NVHPC, the wrapper passes functors directly by value. All GPU reductions cap active workers at `kMaxWorkers = 8192` across 32 teams of 256 threads with inner grid-stride loops so LLVM DeviceRTL's 256-slot inter-team reduction scratchpad never overflows.

Because AMR levels frequently contain hundreds of small patches alongside a few large grids, launching separate GPU kernels per grid saturates host launch latency. `src/enzo/EnzoBatchExec.h` consolidates level-wide dispatch into three reusable patterns. For compact cell-based work across many patches, `build_tile_offsets` and `for_each_tile_offsets_batch<kTile = 256>` replace `O(N_cells / kTile)` 16-byte `BatchTile` descriptors with an `O(N_items)` 4-byte `int32_t` prefix-offset array. That shrinks CPU and H2D metadata footprints by roughly 250x while keeping the `O(log N_items)` binary search 100% warp-uniform; deployment across 9 hot kernels (including `Grid_DepositBaryons`, `EL_Dt`, `ComovingExpansionTerms`, `AddToBoundaryFluxes`, `UFG_Flux`, and `SBC_Parent`) eliminates over 200 MiB of metadata H2D traffic. For general tiled work, `build_batch_tiles` and `for_each_tiled_batch<kTile = 256>` pack heterogeneous patches into flat 256-thread tiles dispatched in one launch. For variable-length workloads such as particles, photon rays, or face fluxes, `upper_bound_segment` and `for_each_segmented` binary-search a prefix-sum offset array in parallel. The header also supplies target-safe `atomic_claim_slot`, `bitmask_set_atomic`, `bitmask_test`, and `popcount32` helpers for two-pass work compaction and flagging bitmasks. On the runtime side, `CommunicationInitialize.C` automatically calls `kmp_set_blocktime(0)` via `dlsym` whenever `gpu_active()` is true (unless `OMP_WAIT_POLICY` or `KMP_BLOCKTIME` is explicitly set), preventing idle host threads from starving CUDA driver callbacks.

On CPU nodes, `src/enzo/EnzoOpenMP.{h,C}` governs hybrid thread budgeting and profiling. `choose_grid_threads` splits `omp_get_max_threads()` cleanly between outer grid loops and inner per-grid kernels using flat single-level parallelism, eliminating nested team-creation thrashing. When running with eight or more threads on small refined grids, it applies a `total_work / 8192` thread cap so synchronization overhead does not dominate tiny patches. `ScopedNestedGuard` tracks inner thread budgets through RAII, and `ParallelExceptionGuard` marshals exceptions safely out of OpenMP parallel regions. Meanwhile, `ScopedProfile` aggregates wall time and transfer bytes across 41 `ProfSection` timers covering gravity, hydro, cooling, radiative transfer, Grackle, hierarchy rebuilds, and device transfers.

### 3.3 Layer 3: Single-Source Physics Kernels and Architecture-Adapted Policies

Layer 3 houses all target-callable geometry, equation-of-state, and physics kernels in pure C++17/20. Shared building blocks sit directly in `src/enzo/`. `BrickBatch.{h,C}` partitions AMR patch lists into virtual halo-overlapped 3D bricks of default shape `64 x 4 x 4` with zero inter-brick halo copies, backed by one coalesced `PatchDescriptor` slab. It also executes $O(n_{\text{cell}}^2)$ rank-coalesced sibling halo transfers through `ExecuteHaloTransfer`, including a parallel hash-free single-rank fast path. Centralized physics primitives reside in `EnzoEOS.h` (EOS types 0--7, NaN-safe floors, `DualEnergyFormalism`, fixed-$B$ MHD energy updates), `EnzoBoundaryTarget.h` (unified `BoundaryFieldTarget` for baryons and accelerations, retiring legacy `SAB`), `EnzoBoxGeometry.h` (3D index unflattening and 27-image periodic shift enumeration), `EnzoProlongationKernels.h` (`SecondOrderA` monotonic prolongation, CIC prolongation, potential prolongation, dual-energy restoration, hollow-shell `r=2` single-buffer `SBC_Parent` with a specialized `(f,sh)` `r=2` kernel), `EnzoCICPrimitives.h` (CIC trilinear weights and fused acceleration gathers), and `EnzoScratchPool.h` (re-entrant thread-local CPU scratch memory). Additional shared optimizations include thread-local caching in `CosmologyComputeExpansionFactor.C` and `CosmologyGetUnits.C`, lazy `HeadOfChain` and small-N `FastSiblingLocator`, 3D-AABB and per-parent `UpdateFromFinerGrids` waves with tiled `UFG_Flux` and deduplicated `UFG_Proj`, direct GPU tile-offset `EL_Dt` with scaled `reduce_cells_min`, and separate GPU vs. CPU subgrid auto-sizing in `DetermineSubgridSizeExtrema.C` (`kGpuMinSubgridEdge = 6..8`, `8,192..131,072` cells vs. `kCpuMinSubgridEdge = 4`, `1,024..16,384` cells) to eliminate empty-volume VRAM bloat.

Six specialized physics subsystems build directly on these shared primitives:

- **Tiled 3D `PPM_DE` Hydrodynamics in `src/enzo/ppm/`:** `PpmTypes.h`, `PpmKernels.h`, and `Grid_SolvePPM_DE_Tiled.C` execute a single-source axis-templated 3D tiled sweep with on-chip `y` and `z` corner-turn transposition. To prevent large AMR levels from spilling transient workspaces into managed memory, `SolvePPM_DE_Batch` chunks levels into VRAM-bounded GPU sub-batches capped at 1 GiB of workspace per batch (dynamically scaled when free VRAM is tight). GPU kernels dispatch over exact active subboxes via `for_each_tile_offsets_batch` with sweep-order ghost-plane pruning, clean uniform-`dx` Stage 2 reconstruction (bypassing steepening and flattening code), compile-time specialized Stage 3 Riemann solvers (`eval_interface_riemann_device<kPpmRiemannTwoShock>`), conservative Stage 3b fallback skips, upwind-only fused passive-colour Pass 4ab for TwoShock, active-only final Stage 5a, tuned `thread_limit`, split Stage 5b/6 updates, and cached field indices and CGS units across uniform batches. On CPUs, the solver adds single-pass `dq` reconstruction, TLS buffer reuse, `x`-inner `y`-sweeps, and Clang AVX-512 SIMD aided by `-fno-math-errno`. Developers can enable `ENZO_PPM_LEGACY_FORTRAN=1` for diagnostic CPU A/B checks against legacy Fortran.

- **Unified `HD_RK`, `MHD_RK`, Non-Ideal MHD, and Hybrid *hp* Refinement in `src/enzo/rk/`:** Replacing the dissolved 70-file `src/enzo/hydro_rk/` directory, `src/enzo/rk/` unifies Runge--Kutta hydro, Dedner GLM MHD, resistivity, ambipolar diffusion, and viscosity into one CPU/GPU solver. Core routines span `RkTypes.h`, `RkKernels.h`, `RkReconstructHP.h`, `RkTransverseQuad.h`, `RkFOFC.h`, `RkProlongHP.h`, `Grid_SolveRK2_Batch.C`, `Grid_RK2Entrypoints.C`, and `Grid_NonIdealMHD_Device.C`. Patches execute in polynomial-order buckets supporting `PLM`, `WENO3`, `WENO5`, and `PPM5` reconstruction alongside `SSPRK3` time integration. The engine also adds fourth-order transverse flux quadrature, a posteriori first-order flux correction (FOFC), and subcell-conservative five-point prolongation. Setting `ENZO_HALO_OVERLAP=1` overlaps interior face and cell computation with sibling halo MPI exchange via `target nowait`, `SiblingHaloSession`, and `RkOverlapSession`.

- **Two-Regime Native Chemistry, Cooling, and Cooling Time in `src/enzo/cooling/`:** `RateCoolTypes.h`, `RateCoolKernels.h`, and `RateCoolDeviceTables.C` solve 6-, 9-, and 12-species stiff ODE networks using persistent device rate tables. Hot GPU paths include a specialized `kSpec9Cloudy4D` 9-species 4D Cloudy kernel (`rc_cloudy_eval_4d` and `rc_cloudy_edot_4d`), streaming 4D Cloudy evaluation, `rc_pow10` and `rc_log10` approximations, and bit-exact nested Cloudy interpolation caches. Cold CIE, 3-body, and dust-temperature (`rc_calc_tdust`) paths are marked `[[gnu::noinline]]` to protect register occupancy on the main cooling hot path. `Grid::ComputeCoolingTime` also runs directly on the GPU with zero baryon D2H copies. Setting `ENZO_COOL_LEGACY_FORTRAN=1` restores CPU Fortran execution for verification. External `Grackle` builds support both native and Grackle Cloudy HDF5 layouts through dirty-subset host staging.

- **Self-Gravity Multigrid and Pure OpenMP-Target 3D Stockham Level-0 FFT (`src/enzo/MultigridSolver.C`, `src/enzo/Grid_ComputeAccelerations.C`, `src/enzo/ComputePotentialFieldLevelZero.C`):** On CPUs, an inline cache-aware vectorized 3D multigrid keeps one persistent OpenMP parallel team active across all V-cycle depths. On discrete GPUs, `MultigridSolverPersistentDevice` pairs hybrid Light (`<= 524,288` cells, raised to `<= 2,097,152` when `num_patches >= 80`) and Heavy dispatch with longest-processing-time-first (LPT) ordering to eliminate SM tail stragglers. When all patches are light with active sibling boundaries across multiple iterations, `use_persistent_schwarz` runs the entire Schwarz loop inside a single persistent SM-pinned launch using `< 2 us` atomic and `__threadfence()` cross-SM GPU barriers, preserving SM L1 coherence across iterations. Inner sweeps employ 3-plane L1-hot wavefront Red-Black Gauss-Seidel (RBGS) with fused defect/norm evaluation, NVPTX warp-shuffle reductions, single-loop convergence pre-checks for L2--L7 Schwarz and `EL_Grav`, an exact single-step `3x3x3` bottom solve, `O(N)` shell-overlap lookup, and fused `MGRhsScaleDesc`, `PotentialIterations`, and outer-shell `CopyPotentialField` updates. Under `HOST_FALLBACK` or higher-order gravity stencils `GRAVITY_4S` and `GRAVITY_6S`, dispatch falls back to `MultigridSolverBatchDevice`. At Level 0, `EnzoComputePotentialLevelZeroGpuFFT` provides a pure OpenMP-target 3D out-of-place Stockham radix-2 FFT with a team-shared single-launch 1D kernel for power-of-2 axes `<= 512`, keeping single-rank periodic Level-0 potential solves 100% device-resident with zero external FFT libraries.

- **Moray SoA/DDA Radiative Transfer, Barnes-Hut LET, and RT Load Balancing in `src/enzo/rt/`:** Moving photon packages from doubly linked lists to a Structure-of-Arrays (SoA) layout with Amanatides--Woo 3D digital differential analyzer (DDA) traversal unlocks both CPU vectorization and GPU offloading. On GPUs, persistent wavefront kernels (`MorayDeviceKernels.h`) split into a low-register `RunMorayWavefrontHIOnlyDevice` fast path and a full-physics `RunMorayWavefrontGeneralDevice` path with tuned `thread_limit`, backed by `HealpixRayTableDeviceCache`, lazy per-grid `SubgridMarkerDeviceCache` with sparse `dctx` patching, and lazy `SetSubgridMarker` materialization in `EvolvePhotons`. `DistributedSourceLET.{h,C}` provides a unified Barnes-Hut locally essential octree (LET) for `8x8x8` brick Lyman--Werner evaluation, parallel `RestartPhotons`, `O(log N)` source host lookup, and a small-source fast path. `PausedRayMerger.{h,C}` merges paused ray streams on GPU, and `RTLoadBalanceOverlay.{h,C}` implements sparse-domain adaptive RT load balancing (ATPHR) gated on measured overlay overhead and single-GPU sharing.

- **Rank-Wide Particles, Stars, ActiveParticles, and Distributed Spheres (`src/enzo/particles/`, `src/enzo/star/`):** `RankParticleStore.{h,C}`, `RankParticleDeviceOps.C`, `RankParticleKernels.{h,C}`, and `RankParticleRebin.{h,C}` execute direct rank-slice GPU and OpenMP particle kernels with store-backed accelerations, device append buffers, zero-hash re-binning, Morton spatial sorting, coarse child bins, deduplicated histograms, fused GPU permutation, and `SparseExchangeNBX` migration. `RankStarTable.{h,C}` and `RankActiveParticleTable.{h,C}` replace per-grid linked lists with rank-wide tables using epoch-gated synchronization and sparse `GridCountDeltaPOD` `MPI_Allgatherv` removals (replacing a 2.74 MB full-hierarchy `MPI_Allreduce`). `DistributedSphereEngine.{h,C}` runs OpenMP-parallel LPT-sorted radial shell gathers and sinks with progressive shell batching (4, 8, 16, ...) backed by `HierarchyAABBIndex.{h,C}` (built lazily on demand), narrowed D2H transfers, and GPU offloading for Method 4 Path B. In `src/enzo/star/`, `FilterStarCandidatesDevice` returns a 4-byte count to skip host sync on quiet steps while `RunNormalStarFeedbackDevice` and `ApplyFeedbackSphereDevice` preserve `DualEnergyFormalism` and fixed $0.5\,B^2$ magnetic energy.

Four irregular algorithmic patterns require distinct execution policies on CPUs and GPUs while sharing one mathematical core:

| Algorithmic Pattern | Native CPU OpenMP Policy | Accelerator Target Policy | Shared Single-Source Core |
| :-- | :-- | :-- | :-- |
| **1. Scatter-Accumulate** | Per-thread privatized tile buffers with parallel reduction for zero atomic contention | Hardware L2 or team-shared `#pragma omp atomic update` with zero extra grid memory | CIC weights in `EnzoCICPrimitives.h` and 3D DDA cell stepping |
| **2. Stream Compaction** | Two-pass per-thread count, prefix offset, and contiguous write without atomics | Atomic slot claiming via `atomic_claim_slot` and segmented dispatch via `for_each_segmented` | Boundary predicates, ray-split logic, and Jeans candidate filters |
| **3. Multigrid V-Cycle** | Persistent single `#pragma omp parallel` team dropping to `single` below 2,048 cells | Single-launch persistent SM-pinned Schwarz MG with `< 2 us` GPU barriers, 3-plane L1-hot wavefront RBGS, and NVPTX warp-shuffle reductions | Red-Black Gauss--Seidel, defect, restriction, prolongation, and shell copy helpers |
| **4. Stiff Variable-Step ODEs** | Dynamic brick scheduling with a fast one-step `#pragma omp simd` bulk path | Fast one-step bulk kernel (`kSpec9Cloudy4D` streaming 4D Cloudy, outlined cold CIE/3-body/dust paths) plus compacted subcycling launch | Rate table interpolation and subcycle ODE integrator in `RateCoolKernels.h` |

### 3.4 Layer 4: Level Orchestration and Work Partitioning

High-level AMR drivers including `EvolveLevel`, `RebuildHierarchy`, `PrepareDensityField`, `UpdateFromFinerGrids`, `SetBoundaryConditions`, and `EvolvePhotons` should describe physics ordering rather than device staging mechanics. `src/enzo/EnzoLevelPipeline.{h,C}` encapsulates level-wide work partitioning and GPU batch facades behind two clean interfaces.

`enzo::level::WorkPartition` classifies local grids on a level into `heavy_grids` and `light_grids` using cell and particle work weights. Heavy grids run sequentially with all `max_threads()` active inside inner kernels. Light grids run concurrently across outer OpenMP threads on CPUs, or sequentially on the host when `gpu_active()` is true so host threads do not contend over GPU submissions, wrapped safely in `ParallelExceptionGuard`.

`enzo::level::LevelPipeline` provides high-level entry points for every batched AMR stage. Hydro and flux stages route through `AdvanceLevelFlatPPM`, `AdvanceLevelRK2Stage`, `ClearLevelBoundaryFluxes`, `AddToBoundaryFluxesLevelDevice`, and `UpdateFromFinerGridsFluxLevelDevice`. Gravity and mass preparation use `ComputeLevelGravity`, `DepositRankParticlesLevel`, `DepositParticleMassFieldLevelDevice`, `PrepareGMF1LevelDevice`, `PrepareGMF2aLevelDevice`, `PrepareGMF2bLevelDevice`, and `CopyOverlappingMassFieldLevelDevice`. Physics, expansion, halo, star, and regrid stages invoke `RunLevelPhysicsPreBatch`, `FlushLevelParticleMutations`, `ApplyLevelComovingExpansion`, `ComovingExpansionTermsLevelDevice`, `TryExchangeSiblingHalos` (taking `BoundaryFieldTarget`), `FindSubgridsLevelDevice`, `ScanNewStarParticleCandidatesDevice`, and `TryConsumeDevicePMFFBitmask` / `ReleaseDevicePMFFBitmask`, paired with bulk host-sync helpers `EnsureGridsOnHost` and `EnsureGridListOnHost`.

### 3.5 Layer 5: Multi-GPU Scaling, Non-Blocking MPI-3+, and Topology Load Balancing

Multi-GPU execution requires eliminating both legacy single-rank GPU guards and blocking MPI bottlenecks. Enzo 4.0 lifts `NumberOfProcessors == 1` GPU guards across pipeline stages and retires all remaining blocking point-to-point MPI calls across Enzo and `P-GroupFinder`, coupling GPU batching directly to the dynamic MPI-3+ subsystem in `src/enzo/mpi/` and topology-aware load balancing in `src/enzo/lb/`.

At startup, `src/enzo/CommunicationInitialize.C` queries the node-local MPI rank through `enzo::mpi::Topology::instance()`, which splits `MPI_COMM_WORLD` via `MPI_COMM_TYPE_SHARED` (with a hostname fallback when shared splitting is unavailable and guarded `MPI_Win_allocate_shared` support), and binds each rank to its accelerator with `enzo::target::initialize_device_runtime(local_rank)`. When `OMP_NUM_THREADS` is unset and `ENZO_OMP_GPU_THREADS=auto` is requested, Enzo caps host OpenMP threads per GPU rank to `clamp(hw_cores / local_ranks, 1, 4)`. It also disables OpenMP spin-wait via `kmp_set_blocktime(0)` when `gpu_active()` is true (unless overridden by `OMP_WAIT_POLICY` or `KMP_BLOCKTIME`), warns whenever intra-node thread counts oversubscribe physical cores, advises setting `UCX_TLS=self,sm` for single-node runs with 32 or more OpenMPI/UCX ranks, and clamps glibc heap arenas via `ENZO_MALLOC_ARENA_MAX` to prevent cross-thread RSS growth.

Communication primitives in `src/enzo/mpi/` replace static receive buffers, `*_PER_LOOP` chunking loops, and blocking P2P exchanges with dynamic, GPU-friendly protocols. `EnzoMpi.{h,C}` supplies `Topology`, including `node_leader_comm()` for hierarchical load balancing, sequential `enzo::mpi::Tag` enums, `poll_improbe_mrecv`, and `SendRecvSlabPair<T>` with optional `-DENZO_GPU_AWARE_MPI=ON` for direct device-pointer transfers. `EnzoMpiExchange.{h,C}` replaces the legacy `O(N^2)` wave-rescanning `locked_targets` loop with an `O(M * alpha(M))` Disjoint-Set Union (DSU) connected-component bucket scheduler that runs disjoint target sets in parallel over OpenMP with deterministic per-bucket ordering. `EnzoMpiNeighborhood.h` implements `NeighborhoodGraphPlan` with scoped level topology epochs, separate baryon and acceleration halo slots, zero-Allreduce geometry exchanges, and persistent MPI-4 neighborhood handles where available. `EnzoMpiSparseNBX.h` executes Hoefler's non-blocking consensus protocol for sparse all-to-all transfers, and `EnzoMpiAsyncRT.h` overlaps Moray photon communication with ray transport under `ENZO_RT_ASYNC_MPI=1`.

Hierarchy and radiative-transfer load balancing live in `src/enzo/lb/` (`EnzoTopology`, `EnzoCostModel`, `LoadBalanceTopologySFC`, `EnzoRebuildLoadBalance`, `EnzoLoadBalanceConfig`, `EnzoLB5Diag`) and `src/enzo/rt/RTLoadBalanceOverlay.{h,C}`. `LoadBalancing = 5` pairs topology- and tree-aware hybrid AMR plus particle partitioning with Kalman cost modeling, flat `P x P` peer tables, Pass-2 non-affinity candidate pruning, and zero-overhead summary telemetry. `RTLoadBalanceOverlay` adds sparse-domain adaptive RT load balancing (ATPHR) gated on measured overlay setup and teardown overhead and disabled automatically when multiple ranks share one GPU. Unconditional compressed sparse row (CSR) `FastSiblingLocator`, memory-aware pre-read `InitialLoadBalanceHierarchy.C`, and restart-time `RepartitionRootGrids` with HDF5 hyperslabs ensure deep AMR hierarchies balance cleanly before heavy grid slabs are allocated.

## 4. End-to-End `EvolveLevel` Residency and Subsystem Coverage

During a steady-state pure-GPU AMR subcycle, baryon, gravity, particle, and radiative-transfer slabs remain resident in accelerator memory from boundary exchange through subgrid flux correction. Only compact descriptor tables, off-rank $O(n_{\text{cell}}^2)$ surface halos, migrating particles, boundary-crossing photon rays, and sparse star-formation candidates cross PCIe. Full-grid D2H copies occur only at HDF5 checkpoints, `libyt` analysis hooks, host-only legacy solvers, or VRAM pressure eviction.

```mermaid
flowchart TD
    subgraph Host["Host (CPU + Non-Blocking MPI-3+ + LB=5 & ATPHR Control)"]
        H_AMR["Hierarchy Metadata, CSR FastSiblingLocator, LB=5 & LevelPipeline"]
        H_MPI["Non-Blocking MPI-3+ (DSU Exchange / Neighborhood / NBX / Async RT)"]
        H_IO["Parallel HDF5 pread / RepartitionRootGrids / libyt / Legacy Solvers"]
        H_StarOO["RankStarTable, ActiveParticles & DistributedSphereEngine"]
    end

    subgraph Device["Accelerator HBM (64 MiB Pooled Arenas + 4x8 MiB Async Bounce Ring)"]
        D_Slab["14 FieldGroup Slabs + RankParticleStore SoA Channels"]
        D_BC["1. Hollow-Shell SBC_Parent, BoundaryFieldTarget & Parallel BrickBatch Halos"]
        D_DT["2. Tile-Offset CFL ComputeTimeStep Min-Reduction (32-Team Capped)"]
        D_RT["3. Moray SoA+DDA, Lazy SubgridMarker, PausedRayMerger & 8x8x8 Brick LW"]
        D_Grav["4. Stockham L0 FFT + Persistent SM-Pinned Schwarz MG + Wavefront RBGS"]
        D_Hydro["5. VRAM-Chunked Active-Subbox PPM_DE or Unified RK2/SSPRK3"]
        D_Cool["6. kSpec9Cloudy4D Streaming 4D Cloudy & 6/9/12-Species RateCool ODEs"]
        D_Part["7. Rank-Slice KDK Push, Morton Rebin, Sparse Star Filter & Sphere Feedback"]
        D_UFG["8. 3D-AABB UFG Waves, Tiled UFG_Flux & D2D Fine-to-Coarse Projection"]
    end

    D_Slab --> D_BC --> D_DT --> D_RT --> D_Grav --> D_Hydro --> D_Cool --> D_Part --> D_UFG --> D_Slab
    D_BC <-->|"O(n_cell^2) Rank-Coalesced Off-Rank Ghost Super-Buffers Only"| H_MPI
    D_Part <-->|"Compact Candidate/Sphere Structs (<4 KB; 4 B on Quiet Steps)"| H_StarOO
    D_Slab -.->|"Lazy D2H ONLY on Checkpoint / Unported Host Hook / Pressure Eviction"| H_IO
    H_AMR -->|"Compact Tile-Offset POD Descriptors via ScopedBatchH2D"| D_BC
```

The table below summarizes current offload coverage across every major Enzo 4.0 subsystem, explicitly distinguishing GPU-accelerated paths from host-guarded CPU-only solvers.

| Subsystem | Primary Source Files | Execution Status | Steady-State H2D / D2H Traffic |
| :-- | :-- | :-- | :-- |
| **`Grid` Field Memory, Pooling, and Bounce Ring** | `EnzoDevicePool.{h,C}`, `GridDeviceState.h`, `Grid_SlabManagement.C`, `CreateFluxes.C` | **GPU + CPU** | **0 B** inside pure-GPU subcycles; 4x8 MiB async pinned bounce ring (`ScopedBatchH2D`) and demand-scaled `Old*` eviction |
| **AMR Boundaries, Prolongation, Projection, and Fluxes** | `BrickBatch.{h,C}`, `EnzoProlongationKernels.h`, `Grid_InterpolateBoundaryFromParent.C`, `Grid_ProjectSolutionToParentGrid.C`, `Grid_CorrectForRefinedFluxes.C`, `Grid_CheckForExternalReflections.C`, `Grid_SetExternalBoundaryValues.C`, `Grid_AddToBoundaryFluxes.C`, `Grid_GetProjectedBoundaryFluxes.C` | **GPU + CPU** | **Off-rank $O(n_{\text{cell}}^2)$ surface halos only**; 0 B with `ENZO_GPU_AWARE_MPI=ON`; hollow-shell `r=2` `SBC_Parent` and tiled `UFG_Flux` |
| **Acceleration Boundaries (`BoundaryFieldTarget`)** | `EnzoBoundaryTarget.h`, `SetBoundaryConditions`, `OldAccelSlab_`, `Grid_CopyBaryonFieldToOldBaryonField.C`, `Grid_CopyPotentialField.C` | **GPU + CPU** | **0 B** local; legacy `SAB` retired; `kAccel` and `kOldAccel` remain D2D resident |
| **CFL `ComputeTimeStep`** | `Grid_ComputeTimeStep.C`, `BrickBatch::reduce_cells_min` | **GPU + CPU** | **32 B** for scalar `Real` reduction outputs via direct tile-offset launch |
| **Subgrid Gravity, `Multigrid`** | `MultigridSolver.C`, `Grid_SolveForPotential.C`, `Grid_PreparePotentialField.C`, `Grid_ComputeAccelerationField.C`, `Grid_CopyOverlappingMassField.C` | **GPU + CPU** | **0 B** potential D2H; single-launch persistent SM-pinned Schwarz MG, 3-plane wavefront RBGS, warp-shuffle reduce |
| **Root Gravity, Level 0 FFT** | `ComputePotentialFieldLevelZero.C`, `Grid_ComputeAccelerations.C`, `CommunicationParallelFFT.C`, `ffte4X.F90` | **GPU (1-rank periodic pow2) + CPU** | **0 B** on single-rank periodic power-of-2 GPU (`EnzoComputePotentialLevelZeroGpuFFT`); CPU FFT fallback otherwise |
| **Particles: `RankParticleStore`, Kernels, and Rebin** | `src/enzo/particles/`: `RankParticleStore.{h,C}`, `RankParticleDeviceOps.C`, `RankParticleKernels.{h,C}`, `RankParticleRebin.{h,C}`, plus `EnzoCICPrimitives.h`, `Grid_DepositBaryons.C` | **GPU + CPU** | **Off-rank migrating particles only** via `SparseExchangeNBX`; Morton sort, fused GPU permute, device append buffer |
| **`PPM_DE` Hydrodynamics** | `src/enzo/ppm/`: `PpmTypes.h`, `PpmKernels.h`, `Grid_SolvePPM_DE_Tiled.C`, plus `Grid_SolveHydroEquations.C`, `Grid_ComovingExpansionTerms.C`, `Grid_RestoreEnergyConsistency.C` | **GPU + CPU** | **0 B**; VRAM-bounded sub-batches (`<= 1 GiB`), active-subbox tile offsets, uniform-`dx` and upwind TwoShock fast paths |
| **`HD_RK`, `MHD_RK`, *hp* Refinement, and Non-Ideal MHD** | `src/enzo/rk/`: `RkTypes.h`, `RkKernels.h`, `RkReconstructHP.h`, `RkTransverseQuad.h`, `RkFOFC.h`, `RkProlongHP.h`, `Grid_SolveRK2_Batch.C`, `Grid_NonIdealMHD_Device.C` | **GPU + CPU** | **0 B**; optional `ENZO_HALO_OVERLAP=1` overlaps interior work with sibling MPI |
| **Native 6/9/12-Species Cooling and `ComputeCoolingTime`** | `src/enzo/cooling/`: `RateCoolTypes.h`, `RateCoolKernels.h`, `RateCoolDeviceTables.C`, plus `Grid_ComputeCoolingTime.C` | **GPU + CPU** | **0 B** via persistent device tables, specialized `kSpec9Cloudy4D` streaming 4D Cloudy, outlined cold paths |
| **External `Grackle` Library** | `Grid_GrackleWrapper.C` | **CPU, Host-Guarded** | Dirty chemistry and energy field subset only when `ENZO_USE_GRACKLE=ON` |
| **Moray RT, Barnes-Hut LET, and `RTLoadBalanceOverlay`** | `src/enzo/rt/`: `MorayDeviceKernels.h`, `DistributedSourceLET.{h,C}`, `PausedRayMerger.{h,C}`, `RTLoadBalanceOverlay.{h,C}`, plus `Grid_WalkPhotonPackage.C`, `Grid_AddH2DissociationFromSources.C`, `Grid_AddRadiationPressureAcceleration.C`, `Grid_InitializeRadiativeTransferFields.C`, `Grid_FinalizeRadiationFields.C`, `Grid_ComputePhotonTimestepHII.C` | **GPU + CPU** | **Off-rank boundary-crossing rays only**; lazy `SubgridMarkerDeviceCache`, `8x8x8` brick LW, ATPHR overlay |
| **Stars, `ActiveParticles`, and Distributed Spheres** | `src/enzo/particles/`: `RankStarTable.{h,C}`, `RankActiveParticleTable.{h,C}`, `DistributedSphereEngine.{h,C}`, `HierarchyAABBIndex.{h,C}`; `src/enzo/star/`: `StarFeedbackKernels.h`, `Grid_StarFormationDevice.C`, `Grid_ApplySphericalFeedbackToGrid.C` | **Hybrid GPU + Host OO** | **< 4 KB** (4 B quiet steps); sparse `Allgatherv` removals, progressive shell batching, GPU Method 4 Path B |
| **`RebuildHierarchy`, Flagging, and Load Balancing** | `src/enzo/lb/*`, `DetermineSubgridSizeExtrema.C`, `Grid_FlagCellsToBeRefinedByMass.C`, `Grid_FlagCellsToBeRefinedBySlope.C`, `Grid_CopyZonesFromGrid.C`, `Grid_InterpolateFieldValues.C`, `Grid_ZeroSolutionUnderSubgrid.C`, `EnzoLevelPipeline.C` | **GPU + CPU** | Compact flagging D2H on regrid; separate GPU/CPU subgrid bounds; D2D `CopyZonesFromOldGrids`; `LB=5` Kalman |
| **Restart I/O, Legacy Solvers, and `libyt`** | `Group_ReadAllData.C`, `Grid_Group_ReadGrid.C`, `MHD_Li`, `Zeus*.C`, `Grid_ConductHeat.C`, `Grid_ComputeCRDiffusion.C`, `Grid_Group_WriteGrid.C`, `ExposeHierarchyToLibyt.C` | **CPU, Host-Guarded** | 8-thread parallel HDF5 `pread`, deferred first-touch zeroing, `RepartitionRootGrids` hyperslabs; lazy `RequireOnHost` D2H for legacy solvers |

## 5. Mandatory GPU Codegen and Portability Invariants

OpenMP target compilers can silently drop into slow execution modes or emit device-side heap allocations when standard C++ idioms cross into device code. Every offloaded kernel in Enzo 4.0 has been verified against `sm_61`, `sm_70` (369 kernels), `sm_89` (374 FP32 and 369 FP64 kernels), `sm_90`, and `spir64` cubin and SPIR-V output, confirming **`maxLOCAL = 0` bytes** across all kernels and zero `malloc`/`free` symbols in PPM, Multigrid, and Moray RT. Developers adding or modifying GPU kernels must maintain eight invariants:

1. **Pure-SPMD Target Loops Only:** Use combined `#pragma omp target teams distribute parallel for thread_limit(256)` for cell, face, and particle sweeps. Splitting `target teams distribute` from an inner `#pragma omp parallel` on fine grids forces Clang NVPTX into Generic mode, which introduces heavy state-machine and shared-memory overhead.

2. **32-Team Reduction Cap:** Cap outer GPU reduction loops to at most 32 teams, matching `kMaxWorkers = 8192` at `thread_limit(256)`, paired with inner coalesced grid-stride loops as implemented in `EnzoExec.h` and `BrickBatch.h`. Exceeding that cap can overflow LLVM DeviceRTL's 256-slot inter-team reduction scratchpad.

3. **Zero Reference Escapes and Zero Device `malloc`/`free`:** Inside `ENZO_BEGIN_DECLARE_TARGET` helpers, pass small POD structs such as `EOSParams`, `FieldIndexBundle`, and `RateCoolParams` by value and return compact tuples by value. Never capture local stack scalars by `[&]` or pass their addresses across non-inlined boundaries. Otherwise, Clang's pre-inliner `CGOpenMPRuntimeGPU` pass converts escaped stack variables into catastrophic per-cell device-heap `malloc` and `free` calls.

4. **Device-Slab Batch Descriptors, Cold-Path Outlining, and Zero `.local` Spills:** Upload multi-patch descriptor arrays through `StagingPack` or pooled device slabs rather than capturing fixed-size C arrays by value and indexing them dynamically, which forces per-thread `.local` DRAM spills. Keep specialized persistent kernels such as `MultigridSolverPersistentDevice*` and `RunMorayWavefront{HIOnly,General}Device` distinct so low-register fast paths never inherit the register footprint of general-purpose paths. Outline rarely taken cold branches (such as `rc_calc_tdust` and cold CIE/3-body cooling paths) with `[[gnu::noinline]]` to preserve hot-path SM occupancy.

5. **64-Bit Flattened Work-Count Indexing:** Compute multi-patch flattened loop bounds such as `total_cells`, `num_tiles * kTile`, and `num_patches * max_brick_cells` in `std::int64_t` or `std::size_t` rather than 32-bit `int` to prevent integer overflow on large AMR levels.

6. **GCC Target Lambda Portability:** Route generic template lambdas through `enzo::exec::detail::wrap_offload_callable` in `src/include/EnzoExec.h`. This byte-copy wrapper keeps `ENZO_OMP_TARGET_BACKEND=HOST_FALLBACK` compiling cleanly under GCC without triggering `gimplify_adjust_omp_clauses` internal compiler errors.

7. **OBJECT-Library Device Image Registration:** Register every translation unit containing `#pragma omp target` directives or target runtime calls in `ENZO_OMP_OFFLOAD_SOURCES` inside `src/enzo/sources.cmake`. `src/enzo/CMakeLists.txt` compiles those 51 files (43 core, including 4 `particles/*.C` modules, and 8 `ENZO_TRANSFER` files, including `rt/PausedRayMerger.C` and `rt/RTLoadBalanceOverlay.C`) into `enzo_omp_offload_objs` with `SKIP_PRECOMPILE_HEADERS ON` and `ENZO_OMP_OFFLOAD_TU=1`, then links `$<TARGET_OBJECTS:enzo_omp_offload_objs>` directly into `enzo` and GPU unit tests. Passing raw object files ensures `clang-linker-wrapper` always registers `.llvm.offloading` device images instead of discarding unreferenced static-archive members.

8. **Precision-Safe Device Math and Pragma Hygiene:** Use target-declared math helpers from `src/include/EnzoTraits.h`, including `enzo::min`, `enzo::max`, `enzo::abs`, `enzo::sign`, `enzo::pow`, `enzo::exp`, and `enzo::nint`. Avoid stray `double` promotions inside FP32 hot loops, guard every OpenMP pragma with `#ifdef _OPENMP` and `#ifdef ENZO_OMP_OFFLOAD`, and report device faults strictly through atomic error latches.

## 6. CMake Build System, Toolchain Selection, and Containerized Builds

OpenMP offloading is configured through five CMake options in `cmake/EnzoOptions.cmake`. Setting `ENZO_OMP_OFFLOAD=ON` activates portable target offloading, auto-enables `ENZO_USE_OPENMP=ON` when unspecified, and aborts at configure time if `ENZO_USE_OPENMP=OFF` or `ENZO_PARTICLES=128`. `ENZO_OMP_TARGET_BACKEND` selects `AUTO`, `NVIDIA`, `AMD`, `INTEL`, or `HOST_FALLBACK`. Meanwhile, `ENZO_OMP_TARGET_ARCH` names the target architecture such as `sm_61`, `sm_70`, `sm_80`, `sm_89`, `sm_90`, `gfx90a`, `gfx942`, `spir64`, or `native`. Two optional flags tune hardware memory paths: `ENZO_OMP_UNIFIED_MEMORY=ON` enables unified shared memory on coherent APUs, and `ENZO_GPU_AWARE_MPI=ON` passes device pointers directly to `SendRecvSlabPair<T>`. On GNU and Clang toolchains, `CMakeLists.txt` also enables strict IEEE-754 `-fno-math-errno` so hardware `sqrt` instructions vectorize cleanly. Retired legacy options `ENZO_INTEGERS`, `ENZO_PARTICLE_IDS`, `ENZO_USE_CUDA`, `ENZO_FAST_SIB`, and `ENZO_MAX_SUBGRIDS` are no longer supported.

Two CMake modules automate portable toolchain discovery and scoped compilation. Before `project(Enzo ...)` locks compilers, `cmake/EnzoSelectOffloadCompiler.cmake` runs whenever `ENZO_OMP_OFFLOAD=ON` and the user has not forced `CMAKE_CXX_COMPILER` or `CXX`. It probes installed toolchains using a live `omp_target_alloc` compile-and-link test, preferring LLVM/Clang 18--23, ROCm `amdclang++`, Intel oneAPI `icpx`, HPE Cray `CC`, and `nvc++` over GCC `-foffload`. Next, `cmake/EnzoOpenMPOffload.cmake` resolves compiler-specific target flags and verifies OpenMP 5.1 target execution with a `check_cxx_source_compiles` probe. That module also discovers versioned Debian/Ubuntu `/usr/lib/llvm-N/lib` and unified `libomptarget-nvptx.bc` bitcode paths automatically. Its `enzo_mark_offload_sources` function restricts dual host-and-device codegen strictly to the 51 translation units listed in `ENZO_OMP_OFFLOAD_SOURCES`, comprising 43 core files and 8 `ENZO_TRANSFER` files. Host PCH and unity builds therefore remain active across the remaining ~850 host-only files.

| Compiler Toolchain | Target Accelerators | Offload Compile and Link Flags in `EnzoOpenMPOffload.cmake` |
| :-- | :-- | :-- |
| **LLVM / Clang 18--23** | NVIDIA `nvptx64`, AMD `amdgcn` | `-fopenmp-targets=<triple> --offload-arch=<arch>` plus auto bitcode path |
| **ROCm `amdclang++`** | AMD Instinct `gfx90a`, `gfx942` | `-fopenmp-targets=amdgcn-amd-amdhsa --offload-arch=<arch>` |
| **Intel oneAPI `icpx`** | Intel Data Center and Xe `spir64` | `-fiopenmp -fopenmp-targets=spir64` plus `-Xs "-device <arch>"` when specialized |
| **NVIDIA HPC SDK `nvc++`** | NVIDIA `cc70`--`cc100` | `-mp=gpu -gpu=<arch>` plus `-gpu=mem:unified` under USM |
| **HPE Cray `CC`** | NVIDIA and AMD clusters | `-fopenmp` paired with `craype-accel-*` environment modules |
| **GCC `g++` 13/14+** | NVIDIA `nvptx-none`, AMD `amdgcn-amdhsa` | `-foffload=<target>` with `-foffload-options=...` |

Linux workstations whose host distribution lacks a compatible CUDA and LLVM `libomptarget` stack can build and test inside the repository's Ubuntu 24.04, CUDA 12.6.3, and LLVM/Clang 23 `Dockerfile`. At image build time, the `Dockerfile` compiles the 14 NVPTX DeviceRTL bitcode sources from `llvm-project release/23.x` into `libomptarget-nvptx.bc` and `libompdevice.a`, preserving warning-free Pascal `sm_61` through Hopper `sm_90` compilation:

```bash
# Build reusable LLVM 23 + CUDA 12.6.3 offload container
docker build -t enzo-llvm-cuda12:latest .

# Configure and compile Enzo with LLVM/Clang 23 NVPTX offload (user-owned build dir)
docker run --rm --user 1000:1000 --gpus all \
  -v "$PWD:$PWD" -w "$PWD" enzo-llvm-cuda12:latest \
  cmake -S . -B build_gpu_sm61 -G Ninja -DCMAKE_BUILD_TYPE=Release \
        -DENZO_OMP_OFFLOAD=ON -DENZO_OMP_TARGET_ARCH=sm_61

docker run --rm --user 1000:1000 --gpus all \
  -v "$PWD:$PWD" -w "$PWD" enzo-llvm-cuda12:latest \
  cmake --build build_gpu_sm61 --parallel 12

# Verify hardware GPU execution (OMP_TARGET_OFFLOAD=MANDATORY) and transfer profiling
docker run --rm --user 1000:1000 --gpus all \
  -e OMP_TARGET_OFFLOAD=MANDATORY -e ENZO_OMP_PROFILE=1 \
  -v "$PWD:$PWD" -w "$PWD" enzo-llvm-cuda12:latest \
  ctest --test-dir build_gpu_sm61 --output-on-failure
```

## 7. Runtime Configuration, Launch Hygiene, and Profiling

Hybrid MPI and OpenMP launches require explicit thread-affinity hygiene. OpenMPI defaults to `--bind-to core` whenever `np <= 2`, which restricts `sched_getaffinity` to a single physical core and traps every OpenMP thread onto its two hyperthreads. Inherited `OMP_PLACES` or `OMP_PROC_BIND=spread` variables compound that bottleneck. Always scrub OpenMP placement variables and disable core pinning when running hybrid simulations:

```bash
env -u OMP_PLACES OMP_PROC_BIND=false OMP_NUM_THREADS=4 \
  mpirun --bind-to none -np 2 ./bin/enzo -d MyProblem.enzo
```

When GPU offloading is active, `CommunicationInitialize.C` automatically disables OpenMP spin-wait via `kmp_set_blocktime(0)` unless `OMP_WAIT_POLICY` or `KMP_BLOCKTIME` is explicitly set, preventing idle host threads from starving CUDA driver callbacks. On single-node OpenMPI/UCX CPU runs with 32 or more ranks and `UCX_TLS` unset, Enzo also emits an advisory to set `UCX_TLS=self,sm` (or `self,sm,cma`) to bypass NIC transport overhead.

When `ENZO_OMP_PROFILE=1` is exported, Enzo reports per-section wall times across `PrepareDensityField`, `EvolveLevel`, `RebuildHierarchy`, radiative transfer, and Grackle. Alongside those timers, `[OMP_GPU_XFER]` and `[OMP_GPU_GRP]` tables record per-group H2D, D2H, and D2D call counts, transferred MiB, effective bandwidth, pool hit rates, and peak VRAM. On memory-constrained GPUs, tuning `ENZO_DEVICE_POOL_MAX_MB` and `ENZO_EVICT_INACTIVE_OLD_FIELDS` balances cache reuse against available VRAM. On high-HBM cards such as 80 GiB H100 GPUs, disabling inactive-slab eviction with `ENZO_EVICT_INACTIVE_OLD_FIELDS=0` and raising the pool cap to 4 GiB avoids unnecessary PCIe traffic.

| Environment Variable | Default | Purpose |
| :-- | :-- | :-- |
| `ENZO_DEVICE_MODE` | `auto` | Select `auto`, `gpu`, `cpu` for native CPU OpenMP with zero offload, or `host_target` for host-device testing; `OMP_TARGET_OFFLOAD=disabled` also forces `cpu` |
| `ENZO_OMP_PROFILE` | `0` | Emit per-section timers, per-`FieldGroup` `[OMP_GPU_XFER]` and `[OMP_GPU_GRP]` transfer bytes and bandwidth, pool hit rates, and peak VRAM when set to `1` |
| `ENZO_OMP_GPU_THREADS` | unset | Set to `auto` when `OMP_NUM_THREADS` is unset to cap host threads per GPU rank between 1 and 4 based on `hw_cores / local_ranks` |
| `OMP_WAIT_POLICY` / `KMP_BLOCKTIME` | auto `0` on GPU | Auto-calls `kmp_set_blocktime(0)` when `gpu_active()` is true and neither variable is set; set `PASSIVE` explicitly for custom thread counts |
| `ENZO_MALLOC_ARENA_MAX` | scaled, 2--16 | Bound glibc per-thread malloc arenas via `mallopt` in hybrid runs; set `0` to opt out, while `MALLOC_ARENA_MAX` takes precedence |
| `ENZO_DEVICE_POOL_MAX_MB` | auto-scaled | Cap cached free device slabs in MiB based on available VRAM, falling back to 4096 MiB; `0` disables device pooling and arenas |
| `ENZO_PINNED_HOST_POOL_MAX_MB` | auto-scaled | Cap pinned host staging pool cache size in MiB |
| `ENZO_HOST_POOL_MAX_MB` | default cap | Cap unpinned host slab pool cache size in MiB |
| `ENZO_EVICT_INACTIVE_OLD_FIELDS` | `auto` | Control eviction of inactive `OldBaryonField` and `OldAccelerationField` GPU slabs: `auto` enables pressure-gated hysteresis, `0` disables D2H spillover while keeping level-exit discard, and `1` always evicts |
| `ENZO_EVICT_LOW_WATER_MB` | demand-scaled | Override free-VRAM threshold in MiB; default scales dynamically to `min(20% VRAM, max(3 GiB, 2 * finer_baryons + 2.5 GiB))` |
| `ENZO_VRAM_HEADROOM_MB` | `1536` (1.5 GiB), <= 25% VRAM | Reserved physical VRAM headroom before falling back to CUDA managed memory |
| `ENZO_CUDA_MANAGED_DEVICE` | `0` | Force CUDA managed memory via `cuMemAllocManaged` for device slabs when non-zero |
| `ENZO_VRAM_SWAP_WARN_PCT` / `_INTERVAL_S` | `25.0` / `30.0` | Threshold percentage of window wall time and interval in seconds for `[OMP_GPU_WARN]` diagnostics; set `off` to disable |
| `ENZO_HALO_OVERLAP` | `0` | Enable asynchronous `target nowait` RK2 interior and sibling halo overlap |
| `ENZO_RT_WAVEFRONT` / `ENZO_RT_MAX_RAYS_PER_LAUNCH` | `1` / auto | Toggle GPU Moray wavefront batching and optionally cap rays processed per launch |
| `ENZO_RT_ASYNC_MPI` | `1` | Overlap Moray photon MPI exchanges with ray transport; `0` selects bulk-sync NBX |
| `ENZO_LW_OPENING_ANGLE` | default | Override Barnes-Hut opening angle for `DistributedSourceLET` Lyman--Werner evaluation |
| `ENZO_DETERMINISTIC_LB` | `0` | Enforce deterministic tie-breaking in `LoadBalancing = 5` and `RTLoadBalanceOverlay` cost models |
| `ENZO_LB5_DIAG_DIR` | unset | Write per-rebuild `LoadBalancing = 5` diagnostic telemetry snapshots into the specified directory |
| `ENZO_INITIAL_HIERARCHY_LB` | default | Override initial hierarchy load-balancing behavior before allocating heavy grid slabs |
| `ENZO_PARTICLE_MORTON_SORT` | `1` | Enable Morton spatial sorting inside `RankParticleRebin` |
| `ENZO_STAR_TRUE_DELETION` / `_LEGACY_OVERLAP` / `_LEGACY_SPHERE_CORNERS` | default | Diagnostic toggles for `RankParticleStore` tombstone deletion and `DistributedSphereEngine` overlap/corner evaluation |
| `ENZO_MPI_NEIGHBORHOOD` / `ENZO_MPI_PERSISTENT` | `1` / `1` | Control MPI-3+ `NeighborhoodGraphPlan` halo exchanges and persistent handles; set `ENZO_MPI_EPOCH_VALIDATE=1` to validate peer graphs |
| `ENZO_PPM_LEGACY_FORTRAN` / `ENZO_COOL_LEGACY_FORTRAN` | `0` / `0` | Diagnostic CPU A/B fallback to legacy Fortran `PPM_DE` or `solve_rate_cool.F90` |

## 8. Verification Suite, Verified Performance, and Planned Extensions

### Build Matrix and Automated CTest Coverage

Every change touching OpenMP, GPU target code, or slab residency should compile with zero warnings across four reference configurations while capping build parallelism explicitly with `--parallel 12`:

```bash
# 1. Serial CPU without PCH (verifies zero -Wunknown-pragmas and clean header hygiene)
cmake -S . -B build_serial -G Ninja -DCMAKE_BUILD_TYPE=Release -DENZO_ENABLE_PCH=OFF
cmake --build build_serial --parallel 12 > /tmp/build_serial.log 2>&1
grep -iE "warning:" /tmp/build_serial.log

# 2. Multicore CPU OpenMP (native Layer 2A CPU and SIMD dispatch)
cmake -S . -B build_omp_cpu -G Ninja -DCMAKE_BUILD_TYPE=Release -DENZO_USE_OPENMP=ON
cmake --build build_omp_cpu --parallel 12 > /tmp/build_omp_cpu.log 2>&1

# 3. Portable GPU Offload in FP64 (sm_61, sm_80, sm_90, gfx90a, gfx942, or spir64)
cmake -S . -B build_omp_gpu -G Ninja -DCMAKE_BUILD_TYPE=Release \
  -DENZO_USE_OPENMP=ON -DENZO_OMP_OFFLOAD=ON -DENZO_OMP_TARGET_ARCH=<arch>
cmake --build build_omp_gpu --parallel 12 > /tmp/build_omp_gpu.log 2>&1

# 4. Portable GPU Offload in FP32 (fixed 32-bit int and 64-bit PINT are always active)
cmake -S . -B build_omp_gpu_fp32 -G Ninja -DCMAKE_BUILD_TYPE=Release \
  -DENZO_USE_OPENMP=ON -DENZO_OMP_OFFLOAD=ON \
  -DENZO_PRECISION=32 -DENZO_PARTICLES=32 -DENZO_OMP_TARGET_ARCH=<arch>
cmake --build build_omp_gpu_fp32 --parallel 12 > /tmp/build_omp_gpu_fp32.log 2>&1
```

In `tests/CMakeLists.txt`, all GPU-capable CTest executables link `$<TARGET_OBJECTS:enzo_omp_offload_objs>` directly and run cleanly under both `ENZO_DEVICE_MODE=cpu` and `OMP_TARGET_OFFLOAD=MANDATORY`:

- **`test_omp_target_pool_residency` and `test_gpu_batch_abstractions`:** Validate Layers 1--3 across slab alignment, `FreeBaryonFieldSlot`, `GridDeviceState` dirty-bit transitions, `kWriteOverwrite` allocation, `VramInfoCache`, adaptive pool sizing, eviction hysteresis, and `[OMP_GPU_WARN]` formatting. They also test `StagingPack`, `PersistentDeviceBuffer`, `ParticleSlabLayout`, tiled and segmented `EnzoBatchExec` loops, `EnzoBoxGeometry`, `EnzoProlongationKernels`, `EnzoEOS.h`, and `EnzoScratchPool`.

- **`test_multigrid_cic_device`:** Validates `MultigridSolverPersistentDevice`, `MultigridSolverBatchDevice`, C++ CIC mass conservation, and fused CIC acceleration parity against CPU OpenMP.

- **`test_ppm_single_source_parity`, `test_rk_mhd_single_source_parity`, and `test_rk_accuracy_and_convergence`:** Verify CPU, GPU, and legacy Fortran `PPM_DE` parity alongside unified `HD_RK` and `MHD_RK` parity across 1 and 2 MPI ranks to $10^{-15}\text{--}10^{-13}$ relative error in FP64. They also cover non-ideal MHD, asynchronous halo overlap, and fifth-order *hp* convergence.

- **`test_rate_cool_device`:** Verifies 6-, 9-, and 12-species stiff ODE trajectories across $T \in [10, 10^9]\,\mathrm{K}$ and $n \in [10^{-6}, 10^{12}]\,\mathrm{cm}^{-3}$. It checks Cloudy metal cooling and GPU `ComputeCoolingTime` against `solve_rate_cool.F90` within `1e-8` in FP64 and `1e-3` for 12-species GPU FP32.

- **`test_photon_soa_dda`, `test_rt_load_balance`, `test_star_feedback_device`, and `test_smartstar_and_ap_transfer`:** Verify Moray SoA and 3D DDA wavefront kernels, atomic photo-rate deposition, `RTLoadBalanceOverlay` sparse-domain load balancing, GPU star candidate pre-filtering, conserved `NORMAL_STAR` and spherical feedback, and SmartStar MPI transfers across 1 and 2 ranks.

- **`test_rank_particle_store`, `test_particle_true_deletion_ids`, `test_rank_particle_io`, `test_rank_particle_rebin_nbx`, and `test_rank_particle_kernels`:** Validate `RankParticleStore` CSR-segmented SoA storage, monotonic 64-bit particle IDs and tombstone deletion, `/RankParticles` HDF5 checkpoint I/O, Morton-sorted re-binning with `SparseExchangeNBX`, and direct rank-slice GPU/OpenMP particle kernels.

- **`test_acceleration_boundary`, `test_distributed_sphere_engine`, `test_distributed_source_let`, and `test_topology_load_balance`:** Validate unified `BoundaryFieldTarget::Acceleration` exchanges, parallel radial shell gathers/sinks with `HierarchyAABBIndex`, Barnes-Hut `DistributedSourceLET` octree Lyman--Werner evaluation, and `LoadBalancing = 5` topology- and tree-aware partitioning.

- **`test_multi_gpu_pdf_rh_parity`, `test_mpi3_comm`, and `test_code_review_regressions`:** Verify multi-GPU `PrepareDensityField`, `RebuildHierarchy`, `NeighborhoodGraphPlan`, `SparseExchangeNBX`, and `SendRecvSlabPair` across 1, 2, and 4 MPI ranks alongside residency and concurrency regression guards.

### Verified Performance and Practical Tuning Lessons

Complete historical and consolidated benchmark tables appear in Section 8 of [docs/enzo4_modernization_and_developer_guide.md](./enzo4_modernization_and_developer_guide.md) and `reports/consolidated_pr12_benchmark_and_optimization_report.md`. Across workstation, integrated, and leadership-class cluster hardware, the five-layer architecture and December 2026 tuning sprints deliver large speedups on both GPUs and multicore CPUs:

- **PACE Phoenix Tesla V100 32 GiB (`sm_70`, FP32, `ENZO_PARTICLES=64`), `SG256-v3 / DD0124` GPU Tuning Sprint:** End-to-end tuning drove single-GPU `EvolveHierarchy` wall time from **150.66 s down to 9.193 s (16.4x speedup)**, surpassing a 192-core Granite Rapids CPU node. Key milestones include VRAM-bounded PPM sub-batching (`L1 EL_Hydro` **105.60 s -> 2.25 s, 47x**; wallclock 150.66 s -> 45.07 s), tightened GPU subgrid bounds (44.33 s -> 29.86 s, eliminating all 251 managed fallbacks), demand-scaled `OldBaryons` eviction (29.86 s -> 19.69 s, `DEV_D2H` 9.21 s -> 0.73 s), `ScopedBatchZero` and `cuMemsetD8_v2` (`PDF_DepPart` **1.725 s -> 0.272 s, 6.34x**), persistent SM-pinned Schwarz MG with 3-plane wavefront RBGS and Stockham L0 FFT, the 4x8 MiB async pinned bounce ring (`DEV_H2D` **8.74 -> 9.40 GB/s**), `for_each_tile_offsets_batch` (**-200 MiB** metadata H2D), and exact active-subbox PPM dispatch plus upwind TwoShock and `kSpec9Cloudy4D` (reaching **9.193 s**). Parallel HDF5 `pread` and deferred first-touch zeroing reduced full restart-plus-cycle outer wallclock to **20.21 s**.

- **Workstation RTX 4060 Ti 8 GiB (`sm_89`, FP32, `ENZO_PARTICLES=64`), `DD0124` (`1P x 8T`):** Moving from the VRAM-limited 2 GiB GTX 1050 to the in-VRAM 8 GiB RTX 4060 Ti accelerated `DD0124` by **10.5x** (411.09 s -> 39.15 s). Narrowing `RequireOnHost` scopes and `DistributedSphereEngine` D2H pulls (`9bdab966f`) then cut runtime another **18.1% to 31.47 s**, dropping total `H2D + D2H` by **82.1%** (71.5 -> 12.5 GiB), `Baryons` H2D by **96.3%** (31.6 -> 1.18 GiB), and `EL_Grav` by **12.6x** (5.90 -> 0.47 s).

- **Discrete NVIDIA Workstation GPU, GTX 1050 `sm_61` in FP32:** A six-stage gravity and particle cycle runs **4.62x** faster than 1 CPU thread and **1.38x** faster than 6 CPU threads with 0 B of field PCIe traffic. A 3D AMR collapse spanning 163 subcycles with hydro, gravity, and cooling speeds up by **7.88x** over 1 thread and **1.80x** over 6 threads with only 4.62% of wall time in PCIe transfers. Meanwhile, a 3D Moray Strömgren sphere across 422 RT subcycles finishes **4.57x** faster than 1 thread and **2.05x** faster than 6 threads with zero RT or baryon D2H traffic.

- **Intel Integrated GPU, Iris Xe `spir64` in FP32 via oneAPI `icpx` 2026.0:** A 2D $512^2$ Noh `PPM_DE` test accelerates by **9.30x** over 1 P-core thread and **5.31x** over 2 threads. On 2D $512^2$ Orszag--Tang `MHD_RK` with `PLM` and `HLLD`, GPU execution improves throughput by **4.46x** over 1 thread and **2.50x** over 2 threads.

- **Multi-GPU Cluster, 3x NVIDIA H100 80 GiB `sm_90` in FP32:** On a 41,881-grid, 12-level, 435.3M-cell cosmological zoom-in radiation-hydrodynamics simulation (`DD1029`), tuning to `3P x 4T` with a 4 GiB device pool and `ENZO_EVICT_INACTIVE_OLD_FIELDS=0` doubled subcycle throughput at **2.04x**. Peak VRAM remained at 64.3 GiB with 0.00% parent--child cuts and a 9.67% PCIe transfer share.

- **PACE Phoenix 192-Core Granite Rapids (`cpu-gnr`, Xeon 6972P) and Multi-Node CPU Scaling:** On `DD0124`, hybrid `LB=1` beats live PR 9 by **1.08x--1.16x** with **13%--49% lower PeakRSS** (18.86 -> 9.68 GiB at `64P x 1T`), while `LB=5 + RT_LB=1` accelerates `RT_Transport` by **1.86x** at `64P x 1T`. On `DD1029`, multi-node hybrid scaling sustains **72.2%** parallel efficiency at 256 cores across 4 nodes, with optimal exclusive single-node `32P x 6T` at **246.81 s** (**2.13x** faster than `192P x 1T`). On a 24-core Xeon node, Moray SoA/DDA accelerated RT by **3.83x--3.97x** while pre-read `InitialLoadBalanceHierarchy` cut peak RSS by 28.4 GiB down to 127.3 GiB at `24P x 1T`.

Three practical tuning rules emerge from these measurements. First, **keep `ENZO_PRECISION=32 -DENZO_PARTICLES=64` on discrete GPUs** for deep-AMR radiative transfer: FP32 halves baryon HBM and PCIe volume relative to FP64 (running **2.21x** faster on VRAM-limited GPUs), whereas experimental `ENZO_PARTICLES=32` fails 10-level AMR RT parity. On CPUs, precision preference depends on cache capacity: on the 96 MiB L3 Ryzen 7 7800X3D, FP32 beats FP64 by **14.7%** (`122.6 vs. 143.8 s` at `1 x 8`), while on smaller-cache Intel cores (i7-8700, 12 MiB L3) FP64 slightly outperforms FP32. Second, **assign 1 MPI rank per discrete GPU with 2--4 host threads** and allow Enzo's automatic `kmp_set_blocktime(0)` to prevent spin-wait stalls; on pure CPU nodes, match `P x T` to grid count and memory bandwidth (e.g., `32P x 6T` on 192-core Granite Rapids, `ENZO_MALLOC_ARENA_MAX` enabled, and `UCX_TLS=self,sm` for >= 32 single-node ranks). Third, **rely on Enzo's separate GPU/CPU subgrid sizing, 1.5 GiB headroom, and demand-scaled eviction watermark** on mid-VRAM GPUs, reserving `ENZO_EVICT_INACTIVE_OLD_FIELDS=0` and larger pool caps for high-HBM cards such as 80 GiB H100s.

### Planned Future Extensions

Three follow-on tracks extend this architecture further:

1. **Multi-GPU `DD1029` Validation and Distributed Level-0 GPU FFT:** Validate the combined `cb55cab95` tuning stack on both 192-core CPU and multi-GPU (`2--8x` H100/V100) `DD1029` runs, and extend Level-0 GPU FFT beyond single-rank periodic grids using multi-rank Stockham FFT or optional `cuFFT`, `rocFFT`, or `oneMKL` backends through `omp_target_use_device_ptr`.

2. **Remaining Particle and Moray PCIe/Compute Reductions:** Add per-channel dirty tracking inside `RankParticleStore` to trim remaining particle H2D/D2H transfers, evaluate local grid-relative FP32 Moray ray stepping (preserving `ENZO_PARTICLES=64` 10-level AMR parity), and offload `DistributedSphereEngine::eval_radial_queries_on_local_grid` to eliminate residual non-I/O `Baryons` D2H during star feedback.

3. **Optional Offloading of Legacy Host-Guarded Solvers:** Evaluate porting `MHD_Li`, `Zeus`, thermal conduction, or cosmic-ray diffusion if prioritized by future science campaigns.
