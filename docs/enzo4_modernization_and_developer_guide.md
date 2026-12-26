# Enzo 4.0 Technical Modernization and Developer's Guide

> **Living Document Status**
>
> - **Baseline Reference:** `upstream/main` at commit `7409c9a3e`, Enzo 2.6 lineage.
> - **Default Branch:** `enzo4` (`origin/enzo4`); historical Enzo 2.6 tip preserved on `legacy/enzo-main` (`7409c9a3e`).
> - **Documented Commit:** `cb55cab95` on `perf/gpu-tuning`, Enzo 4.0.
> - **Total Scope:** 340 commits across 1,944 files, with +350,134 insertions, -282,924 deletions, 247 files added, and 226 deleted.
> - **Included Milestones:** Zero-warning Release baseline, build-time optimization in PR 0, modern precision types and fixed 32-bit `int` / 64-bit `PINT` in PR 1, C++ and Fortran formatting and linting, CPU OpenMP parallelization, Phases 0--8 codebase deduplication, portable OpenMP 5.1/5.2 GPU offloading across Phases 0--3 and PR 2, SmartStar and ParticleSplitter upgrades, six whole-codebase review rounds, MPI-3+ communication and collective cleanup across PRs 3, 8, and 9, unified single-source RK/MHD solvers in PR 4, Enzo 4.0 hydro parameter unification in PR 5, hybrid *hp* refinement across PRs 6A--6D, rank-level SoA particle/star/active-particle stores, `BoundaryFieldTarget`, and full blocking P2P MPI retirement across PRs 10A--10F, topology-aware `LoadBalancing = 5` in PR 11, sparse-domain `RTLoadBalanceOverlay` in PR 12, legacy retirements covering `ECUDA`, `FAST_SIB`, `*_PER_LOOP`, `ENZO_MAX_SUBGRIDS`, and `LoadBalancing` modes 2 and 3, and the December 2026 CPU, GPU, and I/O tuning sprints (pure OpenMP-target 3D Stockham Level-0 FFT, persistent SM-pinned Schwarz multigrid, 4x8 MiB async pinned bounce ring, active-subbox `PPM_DE`, `kSpec9Cloudy4D` cooling, `for_each_tile_offsets_batch`, and 8-thread parallel HDF5 `pread` restart I/O).
> - **Update Cadence:** This guide is maintained as a living document and will be updated as the remaining planned pull requests in Section 15 land.

## Executive Overview

Enzo has served computational astrophysics for three decades as an adaptive mesh refinement (AMR) hydrodynamics and N-body simulation code. Over that history, successive physics modules, solver branches, and machine-specific workarounds accumulated into a heterogeneous codebase. C++98 idioms, preprocessor keyword redefinitions, fixed-form Fortran 77 kernels, and MPI-1 communication limits gradually slowed development. Maintaining such a foundation became progressively harder as modern compilers tightened diagnostics and supercomputers shifted toward fat multicore nodes and GPU accelerators.

This technical document summarizes the full modernization effort carried out between `upstream/main` and Enzo 4.0 at commit `cb55cab95`. The release advances the version number directly from 2.6 to 4.0 to avoid colliding with the abandoned 2013 Enzo 3.0 branch while signaling breaking cleanup in legacy parameters and build options. Four engineering principles guided every subsystem refactor: zero compiler warnings across all configurations, single-source physics shared across CPU and GPU backends, explicit cross-language type safety, and reproducible unit and regression testing.

Part I explains what changed across the codebase, why each redesign was needed physically and computationally, and what downstream effects followed in performance, memory footprint, compile time, and reliability. Part II provides an Enzo 4.0 Developer's Guide covering where subsystems moved, how to use the new C++, Fortran, and Python interfaces, how to build and validate changes, and how to migrate legacy parameter decks and community forks. Part III records known ecosystem compatibility notes, remaining planned pull requests, and the document revision log.

### At-a-Glance Summary

| Dimension | `upstream/main` at `7409c9a3e` | Enzo 4.0 at `cb55cab95` |
| :-- | :-- | :-- |
| **Compiler Warnings under `-O3 -Wall`** | Hundreds across C, C++, and Fortran | **0 warnings** across `enzo` and all 6 auxiliary tools on CPU and GPU |
| **C++ Standard and Formatting** | C++98/11, `*SYM` printf macros, `#define int`/`float` | C++17/20, `<format>`/`{fmt}` via `EnzoFormat.h`, zero keyword macros |
| **Integer and Particle ID ABI** | Variable `ENZO_INTEGERS` and `ENZO_PARTICLE_IDS` | Permanent 32-bit `int` and 64-bit `PINT` plus GNU LTO ABI gate |
| **Deduplication across Phases 0--8** | Duplicated sweeps, EOS, initializers, test scripts | **-37,480 net lines** removed; 55 dead or duplicate source files deleted |
| **Whole-Codebase Bug Audits** | Unaudited copy-paste and concurrency bugs | **198 findings resolved** across 6 review rounds: 146 critical, 52 structural |
| **Clean 12-Core Release Build** | 159.32 s with PCH; 254.37 s without PCH | **115.55 s** with PCH, 1.38x; **58.75 s** unity build, 2.71x--4.33x |
| **Parallel Execution Model** | Pure MPI plus legacy CUDA `ECUDA` | Hybrid MPI, CPU OpenMP, portable OpenMP 5.1/5.2 GPU offload, Stockham L0 FFT, persistent Schwarz MG, 4x8 MiB async bounce ring, `RankParticleStore` |
| **Communication Layer** | Static 150k/200k buffers, `*_PER_LOOP`, optional `FAST_SIB` | Zero blocking P2P MPI, `EnzoMpiExchange` DSU scheduler, `LoadBalancing = 5`, `RTLoadBalanceOverlay`, `RepartitionRootGrids`, CSR `FastSiblingLocator` |
| **Hydro and MHD Solvers** | Split `src/enzo/hydro_rk/` and competing parameters | Unified `src/enzo/rk/`, `TotalEnergyFirst` layout, hybrid *hp* refinement |
| **Automated Unit Test Suite** | None in CMake/CTest | **63 CTest entries across 39 executables** for CPU, GPU, and MPI plus **13 pytest** checks |

## Table of Contents

- **Part I: Architectural Modernization, New Capabilities, and Downstream Impact**
  1. [Zero-Warning Baseline, Style Enforcement, and Build Speedups](#1-zero-warning-baseline-style-enforcement-and-build-speedups)
  2. [Modern Precision Types, Type-Safe Formatting, and Cross-Language ABI Safety](#2-modern-precision-types-type-safe-formatting-and-cross-language-abi-safety)
  3. [Codebase Deduplication and Shared Infrastructure](#3-codebase-deduplication-and-shared-infrastructure)
  4. [Hybrid CPU OpenMP and Portable GPU Target Offloading](#4-hybrid-cpu-openmp-and-portable-gpu-target-offloading)
  5. [MPI-3+ Communication, Load Balancing, and Multi-Node Scaling](#5-mpi-3-communication-load-balancing-and-multi-node-scaling)
  6. [Single-Source RK/MHD Solvers, Enzo 4.0 Parameter Unification, and Hybrid *hp* Refinement](#6-single-source-rkmhd-solvers-enzo-40-parameter-unification-and-hybrid-hp-refinement)
  7. [Radiative Transfer, Cooling, Particle Splitting, and SmartStar Physics](#7-radiative-transfer-cooling-particle-splitting-and-smartstar-physics)
  8. [Downstream Effects: Verified Performance, Memory, and Codebase Cleanup Ledger](#8-downstream-effects-verified-performance-memory-and-codebase-cleanup-ledger)
- **Part II: Enzo 4.0 Developer's Guide and Migration Reference**
  9. [Subsystem Architecture and Where Things Moved](#9-subsystem-architecture-and-where-things-moved)
  10. [Core Developer APIs and Coding Idioms](#10-core-developer-apis-and-coding-idioms)
  11. [Extending Solvers, Physics, Active Particles, and Problem Initializers](#11-extending-solvers-physics-active-particles-and-problem-initializers)
  12. [Build, Format, Lint, Test, and Runtime Execution Workflows](#12-build-format-lint-test-and-runtime-execution-workflows)
  13. [Breaking Changes, Deprecations, and Fork Migration Checklist](#13-breaking-changes-deprecations-and-fork-migration-checklist)
- **Part III: Known Compatibility Notes, Planned Pull Requests, and Revision Log**
  14. [Known Ecosystem Compatibility Notes](#14-known-ecosystem-compatibility-notes)
  15. [Remaining Planned Pull Requests](#15-remaining-planned-pull-requests)
  16. [Document Revision Log](#16-document-revision-log)

## Architecture Overview

```mermaid
flowchart TD
    Drivers["AMR Drivers: EvolveHierarchy, EvolveLevel, RebuildHierarchy, PrepareDensityField"]
    Pipeline["Level Orchestration: EnzoLevelPipeline, BoundaryFieldTarget & BrickBatch"]
    Physics["Single-Source Physics: EnzoEOS, ppm/, rk/, cooling/ (4D Cloudy), rt/ (ATPHR + LET), particles/, star/"]
    Comm["Non-Blocking MPI-3+, LB & I/O: mpi/ (DSU, NBX, AsyncRT), lb/ (LB=5), RepartitionRootGrids, parallel HDF5 pread"]
    ExecCPU["CPU Execution: EnzoExec (OpenMP + SIMD), EnzoScratchPool, Persistent-Team MG"]
    ExecGPU["GPU Execution: EnzoExec + EnzoBatchExec (for_each_tile_offsets_batch), Stockham L0 FFT, Persistent Schwarz MG"]
    Mem["Memory & Core ABI: EnzoDevicePool (64 MiB Arenas + 4x8 MiB Bounce Ring), RankParticleStore, GridDeviceState, EnzoTypes"]

    Drivers --> Pipeline
    Drivers --> Comm
    Pipeline --> Physics
    Physics --> ExecCPU
    Physics --> ExecGPU
    ExecCPU --> Mem
    ExecGPU --> Mem
    Comm --> Mem
```

# Part I: Architectural Modernization, New Capabilities, and Downstream Impact

## 1. Zero-Warning Baseline, Style Enforcement, and Build Speedups

Compiler diagnostics provide the earliest defense against undefined behavior in large simulation codes. Legacy Enzo compiled with hundreds of `-Wall` warnings across C, C++, and Fortran. That noise obscured genuine array-bounds violations, format mismatches, scalar `delete` calls on heap arrays, and uninitialized field indices. Modernization therefore began by establishing a strict zero-warning policy across `enzo_lib`, `enzo`, and all six auxiliary tools: `inits`, `enzohop`, `ring`, `anyl`, `P-GroupFinder`, and `lcaperf`.

Every warning was fixed at its root cause rather than silenced with `-Wno-*` flags or pragma overrides. Array deallocations now use `delete[]`, string literals carry `const char *` types, and unbounded `sprintf` calls gave way to safe formatting. Enabling `-O3` optimization also exposed latent out-of-bounds accesses and logic defects across multiple solvers, which were repaired before structural refactoring began. Only the vendored `ffte4X.F90` / `ffte4X.F` FFT kernel retains an exemption. All first-party C, C++, and Fortran targets now compile with zero warnings under `-O3 -Wall` on GCC, Clang, and Intel `icx`/`icpx`. On Intel LLVM compilers, CMake enforces `-fp-model=precise` so IEEE-754 NaN-safe floors remain valid. On GNU and Clang toolchains, `CMakeLists.txt` enables strict IEEE-754 `-fno-math-errno` so hardware `sqrt` instructions vectorize cleanly.

Automated formatting and static analysis protect that clean baseline across future pull requests. C, C++, and CUDA sources follow Google C++ Style with a 100-column limit configured in `.clang-format`, `.clang-tidy`, and `CPPLINT.cfg`. Free-form `.F90` files use `fprettify` and `fortitude`, whereas fixed-form `.F` files use `findent` without disrupting column-6 continuations or preprocessor guards. Both bulk reformatting commits are recorded in `.git-blame-ignore-revs` so `git blame` remains clean. A unified wrapper script at `scripts/enzo-lint.sh`, optional CMake `format` and `lint` targets, and a CircleCI `format-check` job enforce compliance automatically.

Slow clean and incremental compilation also impeded daily development because nearly every translation unit pulled heavy STL and formatting templates through `macros_and_parameters.h`. PR 0 on branch `perf/compile-time-optimization-v2` attacked compile latency from three directions:

1. **Static `enzo_core` Library:** Formatting and parameter I/O implementations in `EnzoFormat.C` and `EnzoParamIO.C` now compile once into a static library with type-erased dispatch. This step retired `FMT_HEADER_ONLY` whenever `{fmt}` is present.

2. **Header Firewalling:** `EnzoParamIO.h`, `<vector>`, and `<bit>` were removed from `macros_and_parameters.h` and included directly by the 142 callers that require them. Lightweight forward headers including `EnzoGridContextFwd.h`, `PpmTypes.h`, and `RateCoolTypes.h`, together with standalone compilation units `ErrorExceptions.C` and `PhotonPackageRoutines.C`, eliminated wide rebuild cascades.

3. **Compiler Infrastructure:** Precompiled headers via `ENZO_ENABLE_PCH=ON` were expanded across `enzo` and auxiliary tools. CMake now probes `ccache`, `sccache`, and fast linkers such as `mold`, `lld`, and `gold` automatically. Developers can also pass `-DENZO_BUILD_TOOLS=OFF` to skip auxiliary targets or `-DENZO_UNITY_BUILD=ON` to batch C++ sources.

On a 12-core workstation running Ninja Release builds, these changes reduced clean build times from **159.32 s to 115.55 s** with PCH enabled, a **1.38x** speedup. Auxiliary tools compiled **1.93x** faster, while non-PCH builds dropped from **254.37 s to 196.96 s**. Skipping auxiliary tools brought the core build down to **109.22 s**, and selecting the `{fmt}` backend reached **84.88 s**. Enabling unity builds lowered total compile time to **58.75 s**, yielding a **2.71x** gain over baseline PCH and a **4.33x** gain over non-PCH builds. Single-file incremental rebuilds also fell from **3.10 s to 2.70 s**.

## 2. Modern Precision Types, Type-Safe Formatting, and Cross-Language ABI Safety

Legacy Enzo implemented compile-time precision switching by overriding C++ keywords through `#define int long_int` and `#define float double`. That trick broke standard library headers and forced fragile `#undef` blocks around HDF5, MPI, and Python includes. It also required brittle `%" ISYM "` and `%" FSYM "` printf macros across thousands of I/O calls. Worse, toggling general integer width with `ENZO_INTEGERS` invited silent ABI mismatches whenever C++ arrays crossed into Fortran subroutines expecting 32-bit integers.

Enzo 4.0 permanently removes keyword-override macros and centralizes precision types, traits, and I/O in `src/include/`:

| Layer | File | Responsibility |
| :-- | :-- | :-- |
| **Precision Aliases** | `src/include/EnzoTypes.h` | Defines `Real`, `Coord` / `FLOAT`, fixed 32-bit `int` / `unsigned int`, and unconditional 64-bit `PINT` with `static_assert` ABI guards |
| **Subsystem Traits** | `src/include/EnzoTraits.h` | Centralizes `enzo::mpi_type<T>()`, `enzo::hdf5_mem_type<T>()`, `enzo::numpy_type<T>()`, `enzo::libyt_type<T>()`, and precision-safe math |
| **Type-Safe Formatting** | `src/include/EnzoFormat.h` | Provides `enzo::print`, `enzo::format`, `enzo::format_to_buf`, `enzo::full_prec`, and `ENZO_VFAIL` via C++20 `<format>` or C++17 `{fmt}` |
| **Parameter I/O** | `src/include/EnzoParamIO.h` | Provides `enzo::read_param`, `enzo::write_param`, `enzo::write_param_full`, and array/indexed helpers without `sscanf` format bugs |

PR 1 on branch `refactor/fixed-int32` completed the integer ABI standardization across 1,353 files. General indices, grid dimensions, flags, and MPI, Grackle, or HYPRE arguments now use standard 32-bit `int` permanently. Global particle IDs and total particle counts use 64-bit `PINT`, backed by `std::int64_t`, unconditionally. Retired aliases including `Eint`, `Euint`, `enzo::Int`, `enzo::UInt`, `Eflt*`, `long_int`, `MPI_Arg`, and `VOIDP` were removed alongside the `ENZO_INTEGERS` and `ENZO_PARTICLE_IDS` CMake options. Global cell totals and multi-field slab strides that can exceed $2^{31} - 1$ were promoted to `std::int64_t` or `std::size_t` and verified by `tests/unit/test_pint64_and_overflow.C`.

Fortran interfaces were updated in lockstep. Every `.F` and `.F90` source includes `fortran_types.def` immediately after `implicit none` and declares explicit kinds matching C++: `R_PREC` for `Real`, `P_PREC` for `Coord`, 4-byte `integer` for `int`, 4-byte `logical` for `logical`, and `PINT_PREC` for 64-bit `PINT`. Two automated cross-language gates verify that these bindings never drift:

1. **GNU LTO Type-Mismatch Gate:** Configuring with `-DENZO_CHECK_FORTRAN_ABI=ON` compiles C, C++, and Fortran using `-flto=auto -Wlto-type-mismatch -Werror=lto-type-mismatch`.

2. **External Prototype Checker:** Running `./scripts/enzo-lint.sh fortran-abi` invokes `gfortran -fc-prototypes-external` to compare every C++ `FORTRAN_NAME` declaration against compiled Fortran symbols.

During PR 1, these checks audited 168 C++ declarations against 309 Fortran prototypes and uncovered six latent defects that separate compilation had masked. Those fixes included an FP32 stack-corruption mismatch in `solve_rate_cool.F90` where `dx_cgs` was passed as `real64`, `ran1` seed ABI mismatches, and a struct ODR collision resolved by renaming `struct NODE` to `struct NGB_NODE` in `src/P-GroupFinder/ngbtree.c`.

## 3. Codebase Deduplication and Shared Infrastructure

Three decades of parallel feature branches left extensive copy-pasted code across directional sweeps, equations of state, grid preambles, star makers, problem initializers, and verification scripts. When a bug was repaired in one direction or physics module, sibling copies often kept the flaw. A nine-phase deduplication campaign across Phases 0--8 consolidated these repeated paths while enforcing 0-ULP bit-exact parity before and after every refactor commit. Full phase-by-phase records appear in [doc/codebase_deduplication_walkthrough.md](../doc/codebase_deduplication_walkthrough.md).

Across Phases 0--8, the refactor touched 763 files and removed **37,480 net lines**, with +23,595 insertions and -61,075 deletions. It also deleted 55 dead or duplicated source files and eliminated 455 redundant local prototype declarations across 336 files. Every phase landed discovered bug fixes in a dedicated commit before deduplication so behavioral changes and structural cleanup remained strictly separated:

- **Constants, Geometry, and Cross-Target Utilities in Phases 0 and 1:** Physical and astronomical constants moved into `src/include/EnzoPhysConstants.h` as `inline constexpr double` values synchronized with `phys_const.def`. Hardcoded CGS literals were eliminated across `enzo`, `anyl`, and `P-GroupFinder`. Periodic distance helpers moved into `src/enzo/EnzoGeometry.h`, and duplicated HDF5, spline, wall-clock, and MPI-dimension files in `inits`, `ring`, `enzohop`, and `P-GroupFinder` were retired in favor of shared copies.

- **Centralized EOS and Fixed-*B* MHD Energy in Phase 2:** `src/enzo/EnzoEOS.h` now serves as the single target-offloadable source for `EOSType` 0--7, NaN-safe floors, `DualEnergyFormalism` co-updates, and fixed-magnetic-field mass changes. Star formation and accretion routines now scale only the hydrodynamic portion of total energy rather than distorting volumetric $0.5\,B^2$.

- **Pre-Loop Grid Contexts and RAII Scratch Pooling in Phase 3:** `src/enzo/EnzoGridContext.h` and `Grid_BuildGridContext.C` bundle field indices, expansion factors, and unit factors under an explicit `TimeEvalPolicy` selecting `AtGridTime`, `AtHalfStep`, or `AtCustomTime`. Meanwhile, `src/enzo/EnzoScratchPool.h` provides a thread-local re-entrant RAII scratch pool via `enzo::ScratchScope`. That pool reuses high-water aligned buffers across nested `grid` calls without per-step `new[]`/`delete[]` churn.

- **Rank-0 Table Broadcasts and Hierarchy Paths in Phase 4:** `src/enzo/EnzoTableBroadcast.h` migrated all 17 external HDF5 and ASCII table readers to load once on rank 0 and broadcast collectively. This eliminated multi-rank filesystem storms across Cloudy, metal cooling, Lyman--Werner, HM12, radiation spectrum, evolve-refine, and active-particle tables. In `RebuildHierarchy.C`, 4.8 MB of stack arrays and two $O(N^2)$ scans were replaced by $O(N)$ pooled traversals.

- **Unified `EvolveLevel`, Sweeps, and FLD Solvers in Phase 5:** The 680-line `hydro_rk/EvolveLevel_RK2.C` clone was deleted and folded into a single stage loop inside `EvolveLevel.C`. Directional `x`, `y`, and `z` clones in PPM, ZEUS, MHD-CT, and Fortran `flux_hllc.F` / `mg_prolong2.F` collapsed into axis-parameterized templates and shared kernels. Common FLD cross sections, spectra, and norm reductions moved into `EnzoFLDCommon.h`.

- **Subgrid Star Makers and Active Particles in Phase 6:** Shared Cen--Ostriker checks, Jeans tests, and distributed feedback moved into `star_maker_common.F90`. That pass also corrected a 2018 operator-precedence bug in `pop3_maker.F` and ZEUS velocity-staggering typos. `EnzoSubgridKernels.{h,C}` unified Bondi--Hoyle accretion, spherical and jet feedback, and `star_maker8`/`star_maker9`. `StarTypeDescriptors.h` and base lifecycle helpers in `ActiveParticle.{h,C}` deduplicated all nine `ActiveParticle_*` subclasses, anchored against static-archive stripping by `EnsureBuiltinActiveParticlesRegistered()`.

- **Problem and Cosmology Initializers in Phase 7:** `EnzoProblemInitHelpers.{h,C}`, `CosmologySimulationHelpers.{h,C}`, and `InitsReadFile.h` unified field schemas, `RefineAtStart`, HDF5 IC readers, and 3D particle loading across more than 140 problem initializers. This single phase cut **9,903 net lines** while passing 24/24 simulation parity tests, with 23/24 matching bit-for-bit.

- **Shared Python Verification Library in Phase 8:** The `run/enzo_test_utils/` package consolidated 41 `nose` answer-testing scripts, 35 helper and plotting scripts, and 70 `RadiationTransportFLD` scripts. Phase 8 removed **14,087 net lines**, preserved 44/44 exact `gold-standard-v17` cache keys, and added 13 `pytest` unit tests.

## 4. Hybrid CPU OpenMP and Portable GPU Target Offloading

Modern supercomputers combine high core counts per node with discrete GPUs or coherent unified-memory APUs from NVIDIA, AMD, and Intel. Pure MPI execution wastes host memory by replicating hierarchy metadata and cooling tables on every rank. Conversely, vendor-specific CUDA kernels lock a community code to one hardware stack. Enzo 4.0 therefore introduces deep multicore CPU OpenMP parallelization alongside portable OpenMP 5.1/5.2 GPU target offloading via `ENZO_OMP_OFFLOAD`, while retiring legacy `ECUDA` `.cu` solvers and `f2c.h`.

Naive single-pragma GPU offloading frequently degrades CPU performance. Host fallback often emulates `target teams` with poor cache locality and suppressed SIMD vectorization. On the other hand, CPU idioms such as thread-local dynamic vectors and 2D slice copies cannot run inside GPU target regions. Enzo resolves this tension through a five-layer architecture detailed further in [docs/openmp_cpu_gpu_architecture.md](./openmp_cpu_gpu_architecture.md):

1. **Layer 1, Aligned Slabs, Pooled Arenas, Async Bounce Ring, and Residency Tracking:** `grid::AllocateGrids()` packs baryon, old-baryon, MHD, gravity, and flagging arrays into contiguous 128-byte-padded slabs, while `RankParticleStore` replaces per-grid particle slabs with rank-wide CSR-segmented SoA device channels. Every field start aligns simultaneously for CPU AVX-512/SVE and GPU HBM coalescing while keeping legacy `BaryonField[f][idx]` indexing intact. `EnzoDevicePool` uses 64 MiB native (up to 8 MiB slabs) and 64 MiB managed (up to 4 MiB slabs) arenas, a 4-slot by 8 MiB pipelined async pinned H2D/D2H bounce ring (`ScopedBatchH2D` with OpenMP-parallel slot fill), `cuMemsetD8_v2` / `cuMemsetD8Async` batch zeroing, cached `cuMemGetInfo_v2` VRAM queries, 1.5 GiB default VRAM headroom without sticky managed fallback, `trim_device_free_caches()`, demand-scaled eviction hysteresis for inactive `OldBaryonField` and `OldAccelerationField` slabs, and `kGravMass` exit reclaim. `GridDeviceState` tracks 2-bit residency per field group and provides `require_on_device_masked` so known-zero fields clear directly on the GPU without PCIe upload.

2. **Layer 2, Dual CPU/GPU Dispatch:** `src/include/EnzoExec.h` and `src/enzo/EnzoBatchExec.h` execute the same C++ functor through native OpenMP and SIMD loops on CPUs and through compact `for_each_tile_offsets_batch` (`int32_t` prefix offsets, ~250x smaller metadata footprint deployed across 9 hot kernels, cutting over 200 MiB of metadata H2D), `for_each_tiled_batch`, or prefix-sum segmented `target teams` kernels on GPUs. On CPU-only nodes or under `ENZO_DEVICE_MODE=cpu`, an offload binary runs native CPU OpenMP without host-emulation overhead. When GPU offloading is active, `CommunicationInitialize.C` automatically calls `kmp_set_blocktime(0)` (unless overridden by `OMP_WAIT_POLICY` or `KMP_BLOCKTIME`) so spinning host threads never starve CUDA driver callbacks.

3. **Layer 3, Single-Source C++17/20 Physics Kernels:** Mixed C++ and Fortran toolchains cannot cross-link Fortran device bitcode reliably. Every offloaded solver is therefore written in pure C++17/20: VRAM-bounded (`<= 1 GiB` sub-batches) active-subbox tiled `PPM_DE` in `src/enzo/ppm/` (with sweep-order ghost pruning, clean uniform-`dx` Stage 2, specialized TwoShock Stage 3, upwind Pass 4ab, and CPU single-pass `dq` AVX-512 SIMD with `-fno-math-errno`), unified `HD_RK` and `MHD_RK` in `src/enzo/rk/`, native rate/cooling in `src/enzo/cooling/` (featuring specialized `kSpec9Cloudy4D` streaming 4D Cloudy evaluation and `[[gnu::noinline]]` outlined cold paths), direct rank-slice particle kernels in `src/enzo/particles/`, Moray SoA+DDA ray tracing in `src/enzo/rt/`, and star pre-filters and feedback in `src/enzo/star/`. For self-gravity, CPUs use an inline cache-aware vectorized persistent-team `MultigridSolver`, while discrete GPUs run `MultigridSolverPersistentDevice` as a single-launch persistent SM-pinned Schwarz solver using `< 2 us` atomic/`__threadfence()` GPU barriers, 3-plane L1-hot wavefront RBGS, NVPTX warp-shuffle reductions, convergence pre-checks, and LPT ordering. At Level 0, `EnzoComputePotentialLevelZeroGpuFFT` adds a pure OpenMP-target 3D Stockham radix-2 FFT with a team-shared 1D kernel for single-rank periodic power-of-2 solves.

4. **Layer 4, Level Orchestration:** `EnzoLevelPipeline.{h,C}` separates grids into Heavy and Light work buckets and coordinates unified `BoundaryFieldTarget` halo exchanges (retiring legacy `SAB`), parallel hash-free single-rank `BrickBatch` halos, hollow-shell `r=2` `SBC_Parent`, separate GPU vs. CPU subgrid bounds in `DetermineSubgridSizeExtrema.C` (`kGpuMinSubgridEdge = 6..8` vs. `kCpuMinSubgridEdge = 4`), `DepositRankParticlesLevel`, `FlushLevelParticleMutations`, 3D-AABB `UpdateFromFinerGrids` waves with tiled `UFG_Flux`, cosmology thread-local caches, and `RebuildHierarchy` grid copies. High-level AMR drivers remain free of low-level device staging code.

5. **Layer 5, Multi-GPU and Multi-Vendor Portability:** PR 2 lifted `NumberOfProcessors == 1` GPU guards across five pipeline stages, `DepositBaryons`, local subgrid particle distribution, and potential solves, adding pooled `LevelFluxArena` storage. The offload stack compiles 51 translation units (43 core and 8 `ENZO_TRANSFER`) into `enzo_omp_offload_objs` and targets NVIDIA `nvptx64` GPUs via Clang/LLVM 19--23 and CUDA 12.6, verified on `sm_61`, `sm_70` (369 kernels), `sm_89` (374 FP32 / 369 FP64 kernels), and `sm_90` with `maxLOCAL = 0` bytes and zero `malloc`/`free` symbols in PPM, Multigrid, and Moray RT. For deep-AMR radiative transfer parity, `ENZO_PARTICLES=64` is recommended because experimental `ENZO_PARTICLES=32` diverges on 10-level AMR RT hierarchies. The stack also supports Intel `spir64` GPUs via Intel oneAPI `icpx` 2026.0 on Iris Xe Level Zero, AMD `amdgcn` GPUs, and unified-memory APUs under `ENZO_OMP_UNIFIED_MEMORY=ON`.

On pure CPU nodes, hybrid OpenMP optimization also improved deep-level AMR efficiency. Flattened few-grid PPM sweeps, fused 3D CIC acceleration and KDK push loops, tiny-grid thread caps, `ENZO_MALLOC_ARENA_MAX` heap-arena scaling, and startup affinity advisories all reduce thread overhead on small refined patches.

## 5. MPI-3+ Communication, Load Balancing, and Multi-Node Scaling

Legacy Enzo communication relied on static `MAX_RECEIVE_BUFFERS = 150000` and `RequestHandle[200000]` arrays, manual message-tag offsets, and multi-pass `*_PER_LOOP` chunking loops designed to stay beneath those ceilings. An audit performed during PR 3 also identified **384 blocking collective sites** across `src/enzo/`, comprising 149 direct MPI calls and 235 Enzo wrapper calls. At high rank counts or deep AMR levels, those static limits and global barriers constrained both CPU and multi-GPU scaling.

PR 3 on `refactor/mpi3-comm`, PR 8 on `perf/mpi-collectives-cleanup`, and PR 9 on `perf/mpi-scaling-polish` replaced this layer with a dynamic MPI-3+ subsystem inside `src/enzo/mpi/`:

- **Dynamic Core Primitives and Zero Blocking P2P MPI (PRs 3 and 10F):** `EnzoMpi.{h,C}` introduces `Topology` with a `node_leader_comm()` communicator for hierarchical intra-node aggregation (plus hostname fallback for `node_comm` and guarded `MPI_Win_allocate_shared`), `SendRecvSlabPair<T>` supporting optional `-DENZO_GPU_AWARE_MPI`, and sequential `enzo::mpi::Tag` enumerators moved into `src/include/EnzoMpiTags.h`. `EnzoMpiExchange.{h,C}` replaces static request arrays and the `O(N^2)` wave-rescanning `locked_targets` loop with dynamic containers and an `O(M * alpha(M))` Disjoint-Set Union (DSU) connected-component bucket scheduler that runs disjoint target sets in parallel over OpenMP. `EnzoMpiFOF.h` replaces legacy `FriendOfFriend.C`. PR 10F retired all remaining blocking point-to-point MPI calls across Enzo and `P-GroupFinder`, while `CommunicationInitialize.C` advises setting `UCX_TLS=self,sm` for single-node runs with 32 or more OpenMPI/UCX ranks. Meanwhile, `EnzoVector_ExchangeStart.C` and `EnzoVector_ExchangeEnd.C` merged into `EnzoVector_Exchange.C`, cutting 1,215 lines and fixing a self-periodic face-mutation bug.

- **Neighborhood Graphs and Persistent Handles:** `EnzoMpiNeighborhood.h` implements `NeighborhoodGraphPlan` with scoped level topology epochs, separate baryon and acceleration halo slots, zero-Allreduce geometry-slot exchanges, and persistent handles using `MPI_Neighbor_alltoallv_init` or `MPI_Ineighbor_alltoallv_c` where MPI-4 is available. Runtime flags `ENZO_MPI_NEIGHBORHOOD`, `ENZO_MPI_PERSISTENT`, and `ENZO_MPI_EPOCH_VALIDATE=1` control and validate cached peer graphs.

- **Sparse Non-Blocking Exchanges and Async RT:** `EnzoMpiSparseNBX.h` implements Hoefler's non-blocking consensus protocol for sparse all-to-all transfers, including active-particle sharing, without dense $O(P)$ count matrices. `EnzoMpiAsyncRT.h` overlaps Moray photon communication with ray transport under `ENZO_RT_ASYNC_MPI=1`, trimming RT wall time by **3.5%--4.7%** on 6-rank runs while matching bulk-sync results to $1.8 \times 10^{-14}$.

- **Collective Cleanup and Star Dirty Tracking:** Six redundant barriers were deleted, two timing barriers were gated behind `#ifdef SYNC_TIMING`, and 22 debug-only reductions were guarded by an all-ranks debug flag in `EnzoDebugFlag.h` to prevent rank-0-only `-d` deadlocks. Per-grid star dirty flags and sparse star-count deltas replaced unconditional global star-cache invalidations.

- **Retired Chunking Loops and Unconditional Fast Sibling Search:** Dynamic receive containers eliminated the need for `GRIDS_PER_LOOP`, `PARTICLES_PER_LOOP`, `CELLS_PER_LOOP`, and `ProcessorsPerLoop` chunking across nine communication files. `FastSiblingLocator` moved to compressed sparse row (CSR) storage preserving legacy LIFO sibling order, and the `ENZO_FAST_SIB` flag and $O(N^2)$ `#else` fallbacks were deleted completely.

- **Rank-Wide Particles, Stars, Active Particles, and Distributed Spheres (PRs 10A--10E):** `src/enzo/particles/` replaces fragmented per-grid particle and star linked lists with rank-wide, `(level, local_grid_idx)` CSR-segmented SoA containers backed by `EnzoDevicePool`. `RankParticleStore` adds monotonic 64-bit particle IDs, tombstone deletion with graveyard logging, and opt-in `/RankParticles` HDF5 I/O. `RankParticleRebin` performs zero-hash re-binning, Morton sorting, coarse child binning, deduplicated histograms, fused GPU permutation, and `SparseExchangeNBX` migration, while `RankParticleKernels` executes direct rank-slice GPU/OpenMP kernels with store-backed accelerations and device append buffers. `BoundaryFieldTarget` (`EnzoBoundaryTarget.h`) unifies baryon and acceleration boundary exchanges and retires legacy `SAB`. `RankStarTable` and `RankActiveParticleTable` replace `AllStars` and `ActiveParticleFindAll` with epoch-gated synchronization and sparse `GridCountDeltaPOD` `MPI_Allgatherv` removals (eliminating a 2.74 MB full-hierarchy `MPI_Allreduce`). `DistributedSphereEngine` runs OpenMP-parallel LPT-sorted radial shell gathers and sinks with progressive shell batching (4, 8, 16, ...) backed by lazily built `HierarchyAABBIndex`, narrowed D2H transfers, and GPU Method 4 Path B offloading.

- **Topology-Aware Load Balancing, RT Overlay, and Parallel Restart I/O (PRs 11 and 12):** `src/enzo/lb/` (`EnzoTopology`, `EnzoCostModel`, `LoadBalanceTopologySFC`, `EnzoRebuildLoadBalance`, `EnzoLoadBalanceConfig`, `EnzoLB5Diag`) adds `LoadBalancing = 5`, combining topology- and tree-aware hybrid AMR plus particle partitioning with Kalman cost modeling, flat `P x P` peer tables, Pass-2 non-affinity candidate pruning, and zero-overhead summary telemetry. `src/enzo/rt/RTLoadBalanceOverlay.{h,C}` adds sparse-domain adaptive Moray RT load balancing (ATPHR) gated on measured overlay overhead and disabled when multiple ranks share one GPU. `InitialLoadBalanceHierarchy.C` performs memory-aware, parent-locality distribution before reading heavy grid arrays. On a 41,881-grid, 12-level cosmological zoom-in simulation where all subgrids descended from a single root grid, unmodified `upstream/main` hit an out-of-memory kill on a 180 GiB 24-core node at 189.2 GiB unless recompiled with `-DUSE_CYCLIC_CPU_DISTRIBUTION`. Enzo 4.0 balanced that hierarchy automatically from 24.0x imbalance down to **1.010x** with **0.00% parent--child cuts** and **127.33 GiB** peak RSS. For restarts, `RepartitionRootGrids.{h,C}` adds HDF5-hyperslab Level-0 repartitioning, while `Group_ReadAllData.C` and `Grid_Group_ReadGrid.C` cache up to 8 read-only HDF5 handles, execute 8-thread parallel contiguous HDF5 `pread` and row-scatter reads, and perform parallel deferred first-touch zeroing in `FlushDeferredGroupReads`. Obsolete `LoadBalancing` modes 2 and 3, `LoadBalanceSimulatedAnnealing.C`, `CoresPerNode`, `LoadBalancingCycleSkip`, and `ENZO_MAX_SUBGRIDS` were retired.

## 6. Single-Source RK/MHD Solvers, Enzo 4.0 Parameter Unification, and Hybrid *hp* Refinement

### Unified `src/enzo/rk/` Solver Engine

Legacy Enzo isolated its Runge--Kutta hydrodynamics solver `HD_RK` and Dedner GLM MHD solver `MHD_RK` inside `src/enzo/hydro_rk/`. That directory held 70 files with separate C++ and CUDA paths, incompatible field ordering, and copy-pasted sweeps. PR 4 dissolved `src/enzo/hydro_rk/` completely. Thirty-three redundant solver files plus legacy Fortran routines `mhd_dt.F` and `expand_mhd_terms.F` were deleted, 37 initializers and helper files moved into `src/enzo/`, and all RK hydro and MHD kernels unified inside `src/enzo/rk/`.

The new engine compiles from a single C++ source for serial CPUs, OpenMP CPUs, and OpenMP GPU targets. GPU and CPU solutions agree to $10^{-15}\text{--}10^{-13}$ relative error across 1D--3D hydro and MHD benchmarks. Optional asynchronous halo overlap via `ENZO_HALO_OVERLAP` layers `target nowait` execution with sibling transfers through `SiblingHaloSession` and `RkOverlapSession`. Follow-up accuracy work repaired a GLM--HLLD normal-field $B_n^*$ stability defect that crashed 512² FP32 Orszag--Tang runs and inflated 128² FP64 cycle counts from 779 to 393. Kernel refactors also accelerated GPU face-flux routines by **4.9x--19.9x** and subgrid flux packing by **111x** on Intel Iris Xe.

### Enzo 4.0 Parameter and Field-Layout Consolidation

Legacy decks mixed overlapping solver flags such as `HydroMethod`, `UseHydro`, `UseMHD`, and `UseMHDCT` alongside competing floor switches including `SmallRho`, `SmallP`, `SmallEint`, `tiny_pressure`, and `UseFloor`, as well as two incompatible baryon field layouts. PR 5 aligned all four active solvers, `PPM_DirectEuler`, `HD_RK`, `MHD_RK`, and `MHD_Li`, onto canonical `TotalEnergyFirst` ordering and established `HydroMethod` as the single master selector. It also deleted `Grid_SetFloor.C` along with 19 Stanford RK globals spanning `iden..iPhi`, `iD..iCR`, `NEQ_HYDRO`, and `NEQ_MHD`, while centralizing validation in `src/enzo/EnzoHydroConfig.h`.

To preserve continuity for existing studies, `DeprecationTracker` applies version-gated migration across 18 deprecated keys and values. Parameter decks and restarts marked `VersionNumber <= 2.6` automatically map legacy names such as `SmallRho` to `DensityFloor`, `EquationOfState` to `EOSType`, and `HydroMethod = -1` to `NoHydro`, emitting a wrapped root-rank summary warning. Starting in Enzo 4.1, those retired keys will fail fast via `ENZO_VFAIL`.

### Hybrid Spatial and Polynomial-Order *hp* Refinement

Classical AMR refines strictly in space, halving cell width $\Delta x$ on each child level. In smooth vortices, shear layers, or rotating disks, raising the local polynomial reconstruction order can match higher spatial resolution with fewer subgrids and less communication. However, applying fifth-order reconstruction everywhere wastes work across shocks where slope limiters drop to first order.

PRs 6A--6D implemented full hybrid *hp* refinement for `HD_RK` and `MHD_RK` across four stages:

1. **High-Order Kernels and Time Integration in PR 6A:** `RkReconstructHP.h`, `RkTransverseQuad.h`, and `RkFOFC.h` add `WENO3`, WENO5-Z via `WENO5`, and `PPM5` reconstruction with closed-form characteristic projection. They also add fourth-order transverse flux quadrature via `HPUseTransverseLaplacian`, a posteriori first-order flux correction via `HPUseFOFC`, and three-stage `SSPRK3` time stepping under `TimeStepping = 3`. Convergence tests verified fifth-order rates of 4.86--4.98 on 1D acoustic waves, 4.96--5.00 on 1D Alfvén waves, and 4.95--5.06 on 2D isentropic vortices.

2. **Per-Patch Metadata, Trimmed Halos, and Conservative Prolongation in PR 6B:** Each `grid` records `LocalReconstructionOrder`, `ActiveGhostZones`, `EffectiveGhostZones`, `SmoothnessMetric`, and `TruncationErrorMetric`, persisted via optional HDF5 attributes. `RkProlongHP.h` supplies subcell-conservative five-point prolongation via `FourthOrderPPM5` and `FifthOrderWENOZ`, while `Grid_SolveRK2_Batch.C` executes patches in order-specialized buckets with trimmed sibling halos.

3. **Adaptive Sensor and Impedance Matching in PR 6C:** `Grid_ComputeHPSmoothnessAndOrder.C` and `HPRefinementParameters.{h,C}` classify patches into smooth, intermediate, or shocked regimes with hysteresis. The hierarchy pass enforces periodic-aware order-jump impedance buffers between adjacent grids, computes bottom-up ghost counts, and weights load balancing by polynomial order under `UseHPRefinement = 1` and 18 `HP*` parameters.

4. **Solver Trade-Offs in PR 6D and Hydro Comparisons:** Controlled benchmarks clarify where each solver excels. On 2D shock problems at native CFL values of 0.8 vs. 0.4, `PPM_DirectEuler` remains **1.5x--3.2x faster** than two-stage `HD_RK` and preserves 1--2 cell shocks. However, `HD_RK` handles extreme rarefactions such as `FreeExpansionAMR` where `PPM_DirectEuler` failed, and beats `PPM_DirectEuler` on 3D `NohProblem3D`. For MHD, `MHD_Li` constrained transport stays fastest on single-core CPU with the lowest $|\nabla \cdot B|$, whereas `MHD_RK` unlocks GPU acceleration matching CPU divergence metrics to 14 significant digits. Within the RK family, adaptive *hp* refinement runs **1.99x--6.3x faster** than global `WENO5`, cuts AMR subgrid counts by **21.5%** on 2D `SedovBlastAMR`, and reduces angular-momentum drift by **9.0x** on 3D `RotatingCylinder`.

## 7. Radiative Transfer, Cooling, Particle Splitting, and SmartStar Physics

### Moray SoA/DDA Ray Tracing and Radiative Transfer Cleanup

Legacy Moray stored photon packages in doubly linked `PhotonPackageEntry` lists. That layout suffered severe pointer-chasing stalls on CPUs and blocked GPU offloading altogether. Enzo 4.0 rewrote Moray onto a Structure-of-Arrays (SoA) data layout paired with an Amanatides--Woo 3D digital differential analyzer (DDA) traversal in `RadiativeTransferRayTables.{h,C}` and `src/enzo/rt/MorayDeviceKernels.h`. On CPUs, patch-continuous ray streaming with zero-atomic per-thread tile buffers sped up Moray RT by **3.83x--3.97x** on a 24-core node running a 41,881-grid cosmological zoom-in simulation. On GPUs, persistent wavefront queues with tuned `thread_limit`, lazy per-grid `SubgridMarkerDeviceCache` with sparse `dctx` patching, lazy `SetSubgridMarker` materialization in `EvolvePhotons`, and `PausedRayMerger.{h,C}` eliminated baryon and RT field PCIe traffic across more than 400 RT subcycles.

Follow-up updates unified clustered Lyman--Werner dissociation inside `DistributedSourceLET.{h,C}`, a Barnes-Hut locally essential octree (LET) featuring `8x8x8` brick LW evaluation, parallel `RestartPhotons`, `O(log N)` source host lookup, and a small-source fast path, while retaining optically thin Lyman--Werner fields across RT substeps. Sparse-domain adaptive RT load balancing now runs through `RTLoadBalanceOverlay.{h,C}` (ATPHR), gated on measured setup/teardown overhead and single-GPU sharing. They also added a non-ionizing RT toggle, an $H_2$-shielding safety guard, and field gating for `HM_kph` and `H2II_kdiss` when omitted. Legacy inline photon escape-fraction tracking through `RadiativeTransferPhotonEscapeRadius`, `EscapedPhotonCount`, and `fesc*.dat` files was retired in favor of post-processing. Old decks specifying a positive escape radius now emit a root-rank deprecation warning without aborting.

### Single-Source Cooling and Grackle Interoperability

Native multispecies chemistry and cooling in `solve_rate_cool.F90` and `src/enzo/cooling/` gained a single-source C++17/20 device solver in `RateCoolKernels.h` and `RateCoolDeviceTables.C`. That engine supports 6-, 9-, and 12-species networks, `ThreeBodyRate = 5`, decoupled HeI/HeII photoheating floors, native Cloudy metal cooling under `MetalCooling = 3`, and GPU-offloaded `Grid::ComputeCoolingTime` with zero spurious baryon D2H transfers. The December 2026 tuning sprint added a specialized `kSpec9Cloudy4D` 9-species 4D Cloudy kernel (`rc_cloudy_eval_4d` and `rc_cloudy_edot_4d`), streaming 4D Cloudy evaluation, `rc_pow10`/`rc_log10` approximations, bit-exact nested Cloudy caches, and `[[gnu::noinline]]` outlining of cold CIE, 3-body, and dust-temperature (`rc_calc_tdust`) paths to protect hot-path register occupancy. On Grackle builds, Enzo 4.0 adds `max_iterations` configuration and supports Grackle's Cloudy HDF5 table layout alongside native tables.

### SmartStar Active Particles, Rank-Wide Tables, and Particle Splitting

The `ActiveParticle_SmartStar` module received a broad astrophysical upgrade verified by the 621-line unit test suite `tests/unit/test_smartstar_and_ap_transfer.C` and two new 3D test decks, `BBCollapseTestSmartStarParticle.enzo` and `CollapseTestSmartStars.enzo`. Per-grid `Star` and `ActiveParticle` linked lists have migrated to `RankStarTable`, `RankActiveParticleTable`, and `DistributedSphereEngine` (`src/enzo/particles/`), replacing global star transfers with epoch-gated sync, sparse `Allgatherv` removals, progressive shell batching, and GPU Method 4 Path B offloading:

- **Stellar Classes and Formation:** SmartStar now tracks dynamic vector accretion histories and distinguishes Pop II, Pop III, supermassive star (SMS), and black hole classes with IMF seeding and merging. Formation supports Jeans and gravitational-potential-minimum checks paired with post-formation mass evacuation.

- **Accretion, SEDs, and Unified Feedback:** New Gaussian and normalized accretion kernels complement Pop III $> 500\,M_\odot$ constant specific SEDs alongside Pop II, SMS, and BH spectra. Spherical thermal, mechanical, supernova, and BH feedback paths now share `Grid_ApplySphericalFeedbackToGrid.C`.

- **Initial Conditions and Particle Splitting:** `Turbulence_Generator.C` gained RMS normalization, while `CollapseTest` and `TestStarParticle` initializers gained SmartStar configuration options. ActiveParticle MPI transfer fixes were integrated alongside `ParticleSplitter` support for rectangular split regions, must-refine-particle filtering, and GPU residency synchronization.

## 8. Downstream Effects: Verified Performance, Memory, and Codebase Cleanup Ledger

Every architectural redesign above produced measurable gains in build velocity, memory headroom, code reliability, and time-to-solution. The three tables below assemble strictly verified measurements from workstation, laptop, and HPC cluster runs.

### Table 1: Codebase Cleanup, Reliability, and Build-Time Impact

| Metric | Measured Result | Source Verification |
| :-- | :-- | :-- |
| **Deduplication Line Reduction, Phases 0--8** | **-37,480 net lines** across 763 files; 55 dead or duplicate files deleted | `doc/codebase_deduplication_walkthrough.md` |
| **Prototype and Script Consolidation** | 455 redundant prototypes removed across 336 files; 146 Python scripts cut by -14,087 net lines | `reports/pr_refactor-deduplication.md` |
| **Whole-Codebase Bug Audits, Rounds 1--6** | **198 issues resolved**: 146 critical bugs and 52 architectural improvements | `reports/fixes_full-code-review*.md` |
| **Cross-Language Fortran ABI Audit** | 168 C++ declarations vs. 309 Fortran prototypes, 0 mismatches, 6 latent ABI bugs fixed | `reports/pr_refactor_fixed-int32.md` |
| **Collective and Legacy Path Cleanup** | 6 barriers deleted, 22 debug reductions gated, `FAST_SIB`, `*_PER_LOOP`, `ENZO_MAX_SUBGRIDS`, legacy `SAB`, blocking P2P MPI, and 46 per-grid particle/star transfer files removed | PRs 8--12, commit `cb55cab95` |
| **Clean 12-Core Release Build, PCH On** | 159.32 s -> **115.55 s**, **1.38x** faster; auxiliary tools **1.93x** faster | `reports/pr_perf_compile-time-optimization-v2.md` |
| **Clean 12-Core Release Build, Unity** | 159.32 s -> **58.75 s**, **2.71x** vs. PCH on and **4.33x** vs. 254.37 s PCH off | `reports/pr_perf_compile-time-optimization-v2.md` |
| **Automated Test Coverage** | **63 CTest entries across 39 executables** for CPU, MPI, and GPU plus **13 pytest** checks and 79-test push suite | `tests/CMakeLists.txt`, `run/enzo_test_utils/` |

### Table 2: Verified CPU, Single-GPU, and Multi-GPU Performance Benchmarks

| Workload Characteristics | Hardware and Precision | Baseline | Enzo 4.0 Result | Key Gain and Telemetry |
| :-- | :-- | :-- | :-- | :-- |
| **6-stage Gravity + Particle Cycle**, `8 x 32^3` active, `44^3` GMF, 262k particles | GTX 1050 `sm_61` FP32 vs. 1T / 6T CPU | 35.66 ms/step 1T; 10.65 ms 6T | **7.72 ms/step** with persistent MG | **4.62x** vs. 1T, **1.38x** vs. 6T; 0 B field PCIe traffic |
| **3D AMR Collapse**, `32^3` + L0--L2, 163 subcycles, hydro + gravity + cooling | GTX 1050 `sm_61` FP32 vs. 1T / 6T CPU | 58.43 s 1T; 13.33 s 6T; 16.06 s base GPU | **7.41 s** | **7.88x** vs. 1T, **1.80x** vs. 6T, **2.17x** vs. base GPU; 4.62% PCIe share |
| **3D AMR Collapse + `NORMAL_STAR`**, `32^3` + L0--L2, 74 subcycles | GTX 1050 `sm_61` FP32 vs. 1T / 6T CPU | 7.39 s 1T; 1.88 s 6T | **1.09 s** | **6.78x** vs. 1T, **1.72x** vs. 6T; 0 B potential D2H |
| **3D Moray RT Strömgren Sphere**, `64^3`, 422 RT subcycles | GTX 1050 `sm_61` FP32 vs. 1T / 6T CPU | 7.25 s 1T; 3.25 s 6T | **1.59 s** | **4.57x** vs. 1T, **2.05x** vs. 6T; 0 B RT/baryon D2H |
| **2D Noh Hydro**, `512^2`, `PPM_DE` | Intel Iris Xe FP32 vs. 1T / 2T P-core CPU | 30.63 s 1T; 17.48 s 2T | **3.29 s**, 19.18 Mcell/s | **9.30x** vs. 1T, **5.31x** vs. 2T |
| **2D Orszag--Tang MHD**, `512^2`, `PLM+HLLD` | Intel Iris Xe FP32 vs. 1T / 2T P-core CPU | 48.29 s 1T; 26.99 s 2T | **10.81 s**, 11.18 Mcell/s | **4.46x** vs. 1T, **2.50x** vs. 2T; GLM--HLLD crash fixed |
| **Mid-Scale Cosmological Zoom-In RHD**, ~767--790 grids, L0--L9/10, 5.1M--5.5M cells, 739k particles, 12-species + Cloudy + Moray RT | 6-core i7-8700 CPU and oversubscribed 2 GiB GTX 1050 | 1,141.6 s 1x1 FP64 CPU; 1,338.0 s pre-opt GPU | **238.7 s** at 2P x 6T CPU; **389.4 s** at 2P x 3T FP32 GPU | **4.78x** CPU hybrid speedup, 5.05x FP32; **3.44x** GPU speedup with -50% PCIe and -45% peak VRAM in FP32 vs. FP64 |
| **Large-Scale Cosmological Zoom-In RHD**, `256^3` top grid, 41,881 grids, L0--L12, 435.3M cells, 17.2M particles, 27--28 fields, Cloudy, 166 Moray sources | 24-core Xeon node, 180 GiB RAM | Unmodified `upstream/main` OOM at 189.2 GiB; cyclic upstream 155.7 GiB RSS, 42.7 s/RT step | **127.3 GiB** RSS at 24P x 1T; **10.8 s/RT step** at 6P x 4T | **28.4 GiB** lower RSS vs. cyclic upstream; **3.83x--3.97x** faster Moray RT; 0.00% parent--child cuts |
| **Same Large-Scale Cosmological Zoom-In RHD**, 360 s controlled A/B | 3 x NVIDIA H100 80 GiB `sm_90` FP32 | 106 subcycles, 51.7 GiB at 3P x 8T, 2 GiB pool, evict on | **216 subcycles**, **64.3 GiB** peak VRAM at 3P x 4T, 4 GiB pool, evict off | **2.04x** subcycle throughput, ~94 -> ~44--46 min/cycle proj.; 0.00% parent--child cuts; 9.67% PCIe share |
| **SG256-v3 / `DD0124` GPU Tuning Sprint**, `EvolveHierarchy` + restart I/O | Tesla V100 32 GiB `sm_70` FP32, `ENZO_PARTICLES=64` | 150.66 s baseline V100 | **9.193 s** `EvolveHierarchy`; **20.21 s** outer restart+cycle wallclock | **16.4x** speedup beating 192C GNR; `L1 EL_Hydro` **47x**, `DEV_D2H` 9.21 -> 0.73 s, `PDF_DepPart` **6.34x**, `DEV_H2D` 8.74 -> 9.40 GB/s, -200 MiB metadata H2D |
| **`DD0124` Single-GPU Opt Sprint** (`Cycle 319 -> 320`, `1P x 8T`) | RTX 4060 Ti 8 GiB `sm_89` FP32, `ENZO_PARTICLES=64` | 411.09 s GTX 1050; 38.41 s base RTX | **31.47 s** (`9bdab966f`) | **10.5x** vs. GTX 1050; **-18.1%** vs. base RTX; `H2D+D2H` **-82.1%** (71.5 -> 12.5 GiB); `Baryons` H2D **-96.3%**; `EL_Grav` **12.6x** (5.90 -> 0.47 s) |
| **192-Core & Multi-Node CPU Scaling** (`DD0124` and `DD1029`) | PACE Phoenix Xeon 6972P Granite Rapids (192C, 6 NUMA) | Live PR 9 `DD0124`; 64C `DD1029` | `DD0124` **1.08x--1.16x** vs. live PR 9; `DD1029` **246.81 s** at `32P x 6T` | `DD0124` PeakRSS **-13% to -49%** (18.86 -> 9.68 GiB at `64P x 1T`), `RT_Transport` **1.86x** with `LB=5 + RT_LB=1`; `DD1029` **72.2%** eff. at 256C (4 nodes), **2.13x** vs. `192P x 1T` |

Three practical scaling rules stand out across these benchmarks. First, **keep `ENZO_PRECISION=32 -DENZO_PARTICLES=64` on discrete GPUs** for deep-AMR radiative transfer: FP32 halves HBM and PCIe traffic relative to FP64 (running **2.21x faster** on VRAM-limited GPUs), whereas experimental `ENZO_PARTICLES=32` fails 10-level AMR RT parity. On CPUs, precision interacts with cache size: on the 96 MiB L3 Ryzen 7 7800X3D, FP32 beats FP64 by **14.7%** (`122.6 vs. 143.8 s` at `1 x 8`), while on smaller-cache Intel cores (i7-8700, 12 MiB L3) FP64 slightly outperforms FP32. Second, **assign 1 MPI rank per discrete GPU with 2--4 host threads** and let Enzo's automatic `kmp_set_blocktime(0)` prevent spin-wait stalls; on pure CPU nodes, match `P x T` to grid count and memory bandwidth (e.g., `24P x 1T` or `12P x 2T` on 24 cores, `32P x 6T` on 192-core Granite Rapids, `ENZO_MALLOC_ARENA_MAX` enabled, and `UCX_TLS=self,sm` for >= 32 single-node ranks). Third, **rely on Enzo's separate GPU/CPU subgrid bounds (`DetermineSubgridSizeExtrema.C`), 1.5 GiB headroom, and demand-scaled eviction watermark** on mid-VRAM GPUs, reserving `ENZO_EVICT_INACTIVE_OLD_FIELDS=0` and larger pool caps for high-HBM cards such as 80 GiB H100s.

### Table 3: Hybrid *hp* Refinement Accuracy and Wall-Time Trade-Offs on 2 CPU OpenMP Threads

| Test Problem | `PLM`, 2nd Order | Global `WENO5`, 5th Order | Adaptive `hp`, `HPMaxOrder = 4` | Key Result |
| :-- | :-- | :-- | :-- | :-- |
| **`SedovBlastAMR`**, `64^2`, L=2, `HD_RK` | 7.51 s, 91 grids | 22.61 s, 121 grids | **21.18 s, 95 grids** | **21.5% fewer subgrids** than global `WENO5` |
| **`KelvinHelmholtzAMR`**, `64^2`, L=1, ramp 0.02 | 9.12 s, enstrophy 17.16 | 108.00 s, enstrophy 19.53, +13.8% | **19.91 s** | **5.42x faster** than global `WENO5`; $\Delta E/E = 4.5 \times 10^{-14}$ |
| **`KelvinHelmholtzAMR`**, `64^2`, L=1, ramp 0.06 | 9.11 s | 108.31 s | **54.51 s** | **1.99x faster** than global `WENO5` |
| **`MHDDednerOrszagTang`**, `64^2`, `MHD_RK` | 0.87 s, $B_x$ $L_2 = 2.07 \times 10^{-2}$ | 8.87 s, $B_x$ $L_2 = 1.67 \times 10^{-2}$ | **1.40 s** | `WENO5` cuts $B_x$ error **24%** vs. `PLM`; `hp` **6.3x faster** than `WENO5` |
| **`RotatingCylinder`**, `32^3`, L=1, `HD_RK` | 47.61 s, $\Delta L_z/L_z = 1.31 \times 10^{-1}$ | 106.39 s, $\Delta L_z/L_z = 1.46 \times 10^{-2}$ | **95.00 s** | `WENO5` cuts angular-momentum drift **9.0x** vs. `PLM`; `hp` **1.12x faster** |

# Part II: Enzo 4.0 Developer's Guide and Migration Reference

## 9. Subsystem Architecture and Where Things Moved

Enzo 4.0 replaces the flat legacy layout and the isolated `src/enzo/hydro_rk/` subtree with focused subsystem directories under `src/include/` and `src/enzo/`. Developers returning from Enzo 2.6 should consult the directory map and relocation table below before modifying code or rebasing forks.

### Directory Layout of New Files and Subsystems

The tree below shows only newly added files and reorganized subsystem directories introduced since `upstream/main`. Unchanged legacy source files across `src/enzo/`, `src/inits/`, and `run/` remain in place and are omitted for clarity.

```text
.
├── AGENTS.md                         # Mandatory zero-warning, type, deduplication, and lint rules
├── CMakeLists.txt                    # C++17/20, PCH, unity build, Fortran LTO ABI gate
├── Dockerfile                        # CUDA 12.6 + LLVM 23 OpenMP GPU offload build environment
├── cmake/
│   ├── EnzoOptions.cmake             # Build options and retired-option configure guards
│   ├── EnzoOpenMPOffload.cmake       # NVIDIA/AMD/Intel/HOST_FALLBACK target flags
│   ├── EnzoSelectOffloadCompiler.cmake
│   ├── EnzoLint.cmake                # Optional format/lint CMake targets
│   └── FindDependencies.cmake
├── docs/
│   ├── enzo4_modernization_and_developer_guide.md  # This living guide
│   └── openmp_cpu_gpu_architecture.md              # 5-layer CPU/GPU offload deep dive
├── doc/codebase_deduplication_walkthrough.md       # Phases 0--8 refactoring log
├── scripts/
│   ├── enzo-lint.sh                  # Unified C++/Fortran formatter, linter, and fortran-abi gate
│   └── profile_build_time.py         # Per-TU build-time profiler
├── src/include/                      # Static enzo_core library shared across enzo & all 6 tools
│   ├── EnzoTypes.h                   # Real, Coord, int, PINT (64-bit)
│   ├── EnzoTraits.h                  # MPI, HDF5, NumPy, libyt, and math traits
│   ├── EnzoFormat.{h,C}              # <format> / {fmt} printing and ENZO_VFAIL backend
│   ├── EnzoParamIO.{h,C}             # Type-safe parameter readers and writers
│   ├── EnzoPhysConstants.h           # Single-source inline constexpr CGS/astro constants
│   ├── EnzoTarget.h                  # OpenMP target offload macros & runtime mode queries
│   ├── EnzoMpiTags.h                 # Sequential enzo::mpi::Tag enums (re-exported via macros)
│   └── EnzoExec.h                    # Portable CPU/GPU parallel_for & parallel_reduce
├── src/enzo/
│   ├── cooling/                      # Single-source C++ rate/cooling (kSpec9Cloudy4D) & cooling-time
│   ├── lb/                           # LoadBalancing = 5 topology/Kalman AMR + particle balancer
│   ├── mpi/                          # MPI-3+ Topology, DSU Exchange, Neighborhood, NBX, AsyncRT, FOF
│   ├── particles/                    # RankParticleStore/Kernels/Rebin, RankStar/AP, DistributedSphere
│   ├── ppm/                          # VRAM-chunked active-subbox tiled 3D PPM_DE CPU/GPU solver
│   ├── rk/                           # Unified HD_RK / MHD_RK / non-ideal MHD / hp-refinement engine
│   ├── rt/                           # Moray SoA+DDA, DistributedSourceLET, PausedRayMerger, ATPHR
│   ├── star/                         # GPU star formation pre-filters & spherical feedback kernels
│   ├── EnzoBoundaryTarget.h          # Unified baryon/acceleration boundary target (retires SAB)
│   ├── EnzoEOS.h                     # Centralized EOS, DualEnergy, and fixed-B MHD primitives
│   ├── EnzoGridContext.h             # Pre-loop field indices, cosmology, and unit bundles
│   ├── EnzoScratchPool.h             # Re-entrant thread-local RAII scratch allocator
│   ├── EnzoTableBroadcast.h          # Rank-0 file/table reads and collective broadcasts
│   ├── EnzoHydroConfig.h             # Solver validation, field layout, and DeprecationTracker
│   ├── EnzoProblemInitHelpers.{h,C}  # Composable FieldSchema and RefineAtStart helpers
│   ├── EnzoDevicePool.{h,C}          # 64 MiB arenas, 4x8 MiB async bounce ring, VRAM guard, eviction
│   ├── EnzoLevelPipeline.{h,C}       # Heavy/Light partitioning and level batch facades
│   ├── HilbertCurve3D.h              # 3D Hilbert space-filling curve helpers
│   ├── RepartitionRootGrids.{h,C}    # Restart-time Level-0 HDF5 hyperslab repartitioning
│   └── BrickBatch.{h,C}              # Batched AMR halos, prolongation, projection, flagging
├── tests/
│   ├── CMakeLists.txt                # 63 CTest entries across 39 CPU/GPU/MPI executables
│   └── unit/                         # Pure-core and full-library unit tests
└── run/enzo_test_utils/              # Shared loaders, analytical solutions, factories, plotting, FLD
```

### Complete File Relocation and Retirement Map

| Legacy Location on `upstream/main` | Enzo 4.0 Location or Status | Notes |
| :-- | :-- | :-- |
| `src/enzo/hydro_rk/{AGNDisk,Collapse*,GalaxyDisk,MHD*,Turbulence*,SuperNova*}` | Moved to `src/enzo/` | `src/enzo/hydro_rk/` dissolved completely with 0 tracked files |
| `src/enzo/hydro_rk/{Grid_*RK2*,HydroSweep*,MHDSweep*,Riemann_*,Rec_*,HydroLine,MHDLine}` | Replaced by `src/enzo/rk/` | Single-source CPU/GPU `RkKernels.h`, `Grid_SolveRK2_Batch.C`, `Grid_NonIdealMHD_Device.C` |
| `src/enzo/hydro_rk/EvolveLevel_RK2.C` | Deleted; unified in `src/enzo/EvolveLevel.C` | Single `num_hydro_stages` loop for 1, 2, or 3 stages |
| `src/enzo/hydro_rk/EOS.h` | Deleted; unified in `src/enzo/EnzoEOS.h` | Shared across PPM, RK, MHD-CT, cooling, and feedback |
| `src/enzo/hydro_rk/Grid_SetFloor.C` | Deleted; unified in `EnzoEOS.h` and `rk/` | Uses `DensityFloor` and `TemperatureFloor` |
| `src/enzo/mhd_dt.F`, `expand_mhd_terms.F`, `mhd_li*.F`, `pde1dsolver_mhd*.F` | Deleted | Unified into `EnzoEOS.h` and active `MHD_Li` |
| `src/enzo/Grid_{x,y,z}EulerSweep.C` | Unified in `src/enzo/Grid_EulerSweep.C` and `src/enzo/ppm/` | Axis-templated host sweep plus tiled `Grid_SolvePPM_DE_Tiled.C` |
| `src/enzo/flux_hllc.F`, `mg_prolong2.F` | Folded into `flux_hll.F` and `mg_prolong.F` | Shared `flux_hll_common` and `mg_prolong_common` |
| `src/enzo/Zeus_{x,y,z}Transport*.C` | Unified in `src/enzo/ZeusTransport.C` | Axis-templated `ZeusTransportDirection<Axis>`; dead `_FDM` clones deleted |
| `src/enzo/solve_rate_cool.F`, `grid_cic.F` | Replaced by `solve_rate_cool.F90`, `grid_cic.F90`, `src/enzo/cooling/` | Thread-safe F90 plus single-source C++ device kernels |
| `src/enzo/star_maker9.C` | Folded into `src/enzo/star_maker8.C` and `EnzoSubgridKernels.{h,C}` | Shared `star_maker8_impl` with `big_star_mode` toggle |
| `src/enzo/EnzoVector_Exchange{Start,End}.C` | Unified in `src/enzo/EnzoVector_Exchange.C` | Uses `src/enzo/mpi/`; fixes self-periodic face exchange |
| `src/enzo/CommunicationNonblockingRoutines.C`, `CommunicationReceiverPhotons.C`, `PhotonCommunication.h` | Replaced by `src/enzo/mpi/` | Dynamic request tracking; zero static 150k/200k limits |
| `src/enzo/RadiativeTransfer{Ionization,LW,IR,H2II,XRays,MoveLocalPhotons}.C`, `Grid_TransportPhotonPackages.C`, `SplitPhotonPackage.C`, `DeletePhotonPackage.C` | Replaced by SoA/DDA Moray in `Grid_WalkPhotonPackage.C`, `RadiativeTransferRayTables.{h,C}`, `src/enzo/rt/MorayDeviceKernels.h` | Zero linked-list pointer chasing; CPU/GPU single-source DDA |
| `src/enzo/cuPPM.*`, `CUDAUtil.*`, `SaveSubgridFluxCUDA.*`, `transpose_cuda.cuh`, `hydro_rk/*Cuda*`, `hydro_rk/*CUDA*`, `f2c.h` | Retired and deleted; `doc/manual/source/user_guide/CUDAEnzo.rst` removed | Superseded by portable OpenMP 5.1/5.2 GPU offloading |
| `src/enzo/LoadBalanceSimulatedAnnealing.C`, `CommunicationLoadBalanceRootGrids.C`, `DetermineNumberOfNodes.C` | Retired and deleted | Replaced by `InitialLoadBalanceHierarchy.C` and node-leader balancing |
| `src/enzo/ProblemType_Python.*`, `src/enzo/python_bridge/*`, `lcamem.*`, `lcaperf.C` | Retired and deleted | Unmaintained legacy bridges removed |
| `src/inits/{spline.F,wall_clock.c,extern_hdf5.h}`, `src/ring/{Enzo_Dims_create.C,Mpich_V1_Dims_create.c,extern_hdf5.h}`, `src/P-GroupFinder/h5utilities.*` | Deleted; share canonical files in `src/enzo/` and `<hdf5.h>` | Single copy compiled across targets via CMake |
| `src/enzo/Communication{Collect,Share,Transfer}*Particles*.C`, `Communication{Share,Transfer}*Stars*.C`, `CommunicationMergeStarParticle.C`, `Grid_{Move,Transfer,Collect}*Particles*.C`, `Grid_{Move,Transfer,Collect}*Stars*.C`, `Grid_CleanUpMovedParticles.C`, `Grid_ChangeParticleTypeBeforeSN.C`, `ParticleMergeRoutines.C` | Replaced by `src/enzo/particles/` (`RankParticleStore`, `RankParticleRebin`, `RankParticleKernels`) | CSR-segmented SoA store, Morton rebin, `SparseExchangeNBX`, zero blocking P2P |
| `src/enzo/StarParticleFindAll.C`, `ActiveParticleFindAll.C`, `StarBuffer.h`, `StarListRoutines.C`, `Star_{Delete,Disable,FindFeedbackSphere,SphereContained}*.C`, `StarParticleSetRefinementLevel.C`, `ActiveParticle_DisableParticle.C`, `AssignActiveParticlesToGrids.C` | Replaced by `RankStarTable`, `RankActiveParticleTable`, `DistributedSphereEngine`, and `DistributedSourceLET` | Epoch-gated sync, sparse `Allgatherv` removals, progressive shell batching, Barnes-Hut LET |
| `src/enzo/CommunicationLoadBalancePhotonGrids.C`, `RadiativeTransferLoadBalanceRevert.C` | Replaced by `src/enzo/rt/RTLoadBalanceOverlay.{h,C}` and `EnzoRTLoadBalance.{h,C}` | Sparse-domain adaptive RT load balancing (ATPHR) |
| `src/enzo/FriendOfFriend.C` | Replaced by `src/enzo/mpi/EnzoMpiFOF.h` | Non-blocking MPI-3+ FOF helper |
| `src/enzo/TransposeRegionOverlap.C`, `MHDCT_ParameterJuggle.C`, `Grid_MHD_SendOldFineGrids.C` | Retired and deleted | PR 10F blocking P2P MPI cleanup |

## 10. Core Developer APIs and Coding Idioms

Enzo 4.0 enforces a consistent C++17/20 and Fortran 90/2003 style codified in [AGENTS.md](../AGENTS.md). The patterns below show the core idioms required in new or refactored code.

### Precision Types, Traits, and Fortran Kinds

Use standard `int` for indices and counts, `PINT` for global particle IDs and totals, `Real` for baryon fields, and `Coord` or `FLOAT` for coordinates, cell widths, and time. Avoid `sizeof(T) == 8 ? MPI_DOUBLE : MPI_FLOAT` ternaries and legacy printf macros.

```cpp
#include "EnzoFormat.h"
#include "EnzoParamIO.h"
#include "EnzoTraits.h"
#include "EnzoTypes.h"

// Type-safe MPI and HDF5 traits
MPI_Allreduce(&local_val, &global_val, 1, enzo::mpi_type<Real>(), MPI_MAX, MPI_COMM_WORLD);
hid_t mem_type = enzo::hdf5_mem_type<Coord>();

// Precision-preserving math and formatting (no *SYM macros)
Real vmax = enzo::max(vx, vy, vz);
enzo::print(stderr, "Cycle {}: Time = {}, MaxVel = {:.6g}, Npart = {}\n",
            cycle, enzo::full_prec(Time), vmax, TotalNumberOfParticles);

// Type-safe parameter I/O
if (enzo::read_param(line, "DensityFloor", DensityFloor)) ret = 1;
enzo::write_param_full(fptr, "InitialTime", InitialTime);
```

In Fortran subroutines, place `#include "fortran_types.def"` directly after `implicit none` and match C++ kinds explicitly:

```fortran
subroutine example_kernel(dens, pos, nx, npart)
  implicit none
#include "fortran_types.def"
  integer(kind=4), intent(in) :: nx
  PINT_PREC, intent(in) :: npart
  R_PREC, intent(inout) :: dens(nx)
  P_PREC, intent(in) :: pos(nx)
  logical(kind=4) :: active
  active = .true.
  dens(1) = dens(1) + 1.0_RKIND
end subroutine example_kernel
```

### Pre-Loop Grid Contexts, Centralized EOS, and RAII Scratch Memory

Replace repeated 40-line `IdentifyPhysicalQuantities`, `GetUnits`, and `CosmologyComputeExpansionFactor` preambles with `EnzoGridContext.h`. Likewise, route temporary grid workspaces through `enzo::ScratchScope` rather than per-call `new[]` and `delete[]`:

```cpp
#include "EnzoEOS.h"
#include "EnzoGridContext.h"
#include "EnzoScratchPool.h"

enzo::ctx::GridPhysicsContext ctx;
if (this->BuildPhysicsContext(ctx, enzo::ctx::TimeEvalPolicy::AtHalfStep) == FAIL) {
  ENZO_FAIL("Failed to build grid physics context.");
}

// Re-entrant, aligned, zero-churn temporary workspace
enzo::ScratchScope scratch;
Real *pressure = scratch.alloc<Real>(grid_size);
Real *temp_buf = scratch.alloc_zeroed<Real>(grid_size);

// Never return or cache pointers allocated from ScratchScope past scope exit.
```

### Rank-0 Table Broadcasts and MPI-3+ Exchanges

Do not open external ASCII or HDF5 tables independently on every MPI rank. Read once on `ROOT_PROCESSOR` and broadcast with `EnzoTableBroadcast.h`:

```cpp
#include "EnzoTableBroadcast.h"

std::string contents;
if (!enzo::read_text_file_rank0_bcast(filename, contents)) {
  ENZO_VFAIL("Failed to read table file '{}'.\n", filename);
}
enzo::MemoryLineReader reader(contents);
std::string line;
while (reader.getline(line)) {
  // Parse identically on every rank with zero filesystem contention.
}
```

For halo or sparse peer transfers, register a sequential tag in `enzo::mpi::Tag` inside `src/include/EnzoMpiTags.h` (re-exported via `macros_and_parameters.h`) and reuse `NeighborhoodGraphPlan`, `EnzoMpiExchange`, or `SparseExchangeNBX` from `src/enzo/mpi/`. Do not introduce blocking point-to-point MPI calls (`MPI_Send`/`MPI_Recv`), which were fully retired in PR 10F. Always call `invalidate_level_neighborhood_plans()` whenever grid ownership or hierarchy topology changes.

### GPU Residency, Slab Ownership, and OpenMP Hygiene

Any `grid` method reading or writing baryon, potential, acceleration, or particle arrays must respect three invariants:

1. **Declare Residency Explicitly:** Call `RequireOnHost` with `kBaryons` and `AccessMode::kReadOnly` before host-only I/O or unported Fortran routines. Before GPU kernels, call `RequireOnDevice` with `kReadWrite`, or `kWriteOverwrite` when overwriting every element.

2. **Respect Slab Ownership:** Never call `delete[] BaryonField[f]` directly, because slab-backed slots belong to `BaryonSlab_`. Use `FreeBaryonFieldSlot`, `AllocBaryonFieldSlot`, or `IsSlabOwnedBaryonPtr` instead.

3. **Guard Pragmas and Exceptions:** Wrap every C/C++ `#pragma omp` directive in `#ifdef _OPENMP`, and wrap offload directives in `#ifdef ENZO_OMP_OFFLOAD`, so serial builds emit zero `-Wunknown-pragmas`. Never let `ENZO_FAIL` or `ENZO_VFAIL` escape an OpenMP or GPU target region. Capture errors in an atomic latch or `enzo_omp::ParallelExceptionGuard` and throw on the host after synchronization.

## 11. Extending Solvers, Physics, Active Particles, and Problem Initializers

### Adding a Problem Initializer or New Baryon Field

Build problem field layouts with `enzo::init::FieldSchema` from `src/enzo/EnzoProblemInitHelpers.h`. Using a single schema guarantees that `FieldType[]`, `DataLabel[]`, and `DataUnits[]` remain locked to canonical `TotalEnergyFirst` ordering without index drift:

```cpp
#include "EnzoProblemInitHelpers.h"

enzo::init::FieldSchema schema;
schema.add_hydro(MetaData.TopGridRank, /*always_3_vel=*/UseMHD, DualEnergyFormalism)
      .add_mhd(UseMHD, /*has_phi=*/(HydroMethod == MHD_RK), /*has_phip=*/false)
      .add_species(MultiSpecies)
      .add_metals(UseMetals);

// In ProblemInitialize: register global DataLabel/DataUnits and optional RefineAtStart
enzo::init::RegisterGlobalFieldSchema(schema);
// In Grid_*InitializeGrid: populate FieldType[] and allocate slabs
this->ApplyFieldSchema(schema);
```

### Adding a Star-Formation, Feedback, or ActiveParticle Variant

Do not clone an existing `star_maker*.F` or `ActiveParticle_*.C` file when introducing a new model. Reuse Fortran helpers in `src/enzo/star_maker_common.F90` for velocity divergence, Jeans tests, and distributed feedback. For C++ routines, reuse `src/enzo/EnzoSubgridKernels.{h,C}` and stellar tables in `src/enzo/StarTypeDescriptors.h`. New `ActiveParticleType` subclasses should inherit the base no-op lifecycle hooks in `ActiveParticle.h`, reuse `MergeParticlesFOF` and `PopulateFromGridParticle`, and register inside `EnsureBuiltinActiveParticlesRegistered()` in `src/enzo/ActiveParticle.C` so static linking preserves them.

### Writing Single-Source CPU/GPU Physics Kernels

Place device-callable inline math inside `ENZO_BEGIN_DECLARE_TARGET` and `ENZO_END_DECLARE_TARGET` from `src/include/EnzoTarget.h`. Dispatch 1D loops or reductions through `enzo::exec::parallel_for_1d` and `parallel_reduce_*` in `src/include/EnzoExec.h`. Keep device kernels free of `thread_local` storage, dynamic heap allocation, and 128-bit `long double` coordinates, which CMake forbids when `ENZO_OMP_OFFLOAD=ON`.

The example below applies a density floor and computes the peak density across one grid slab. The same functor compiles to OpenMP plus SIMD on CPUs and to `target teams` on GPUs because every captured variable is a POD scalar or raw pointer:

```cpp
#include "EnzoEOS.h"
#include "EnzoExec.h"
#include "EnzoTarget.h"

ENZO_BEGIN_DECLARE_TARGET
inline Real clamp_density(Real rho, Real floor_val) noexcept {
  return enzo::eos::apply_floor(rho, floor_val);
}
ENZO_END_DECLARE_TARGET

void apply_floor_and_find_peak(Real *d_dens, int ncells, Real rho_floor, Real &rho_max_out) {
  enzo::exec::ExecPolicy policy;
  policy.allow_gpu = true;
  policy.min_parallel_work = 4096;

  // Single-source 1D parallel loop (CPU OpenMP or GPU target teams)
  enzo::exec::parallel_for_1d(ncells, policy, [=](int i) {
    d_dens[i] = clamp_density(d_dens[i], rho_floor);
  });

  // Single-source parallel max reduction
  rho_max_out = enzo::exec::parallel_reduce_max<Real>(
      ncells, Real(0), policy, [=](int i) -> Real { return d_dens[i]; });
}
```

Launching separate GPU kernels per AMR patch incurs high host-launch latency on levels with hundreds of small grids. For multi-grid batched work, pack per-grid descriptors and 256-thread tiles into one 128-byte-aligned transfer with `enzo::staging::StagingPack` from `src/enzo/EnzoDeviceStaging.h`, then launch across every grid at once through `enzo::batch::for_each_tiled_batch` in `src/enzo/EnzoBatchExec.h`:

```cpp
#include <vector>

#include "EnzoBatchExec.h"
#include "EnzoDeviceStaging.h"
#include "EnzoEOS.h"

struct GridScaleDesc {
  Real *d_dens = nullptr;
  int ncells = 0;
  Real scale = Real(1);
};

void scale_level_densities_batched(const std::vector<GridScaleDesc> &h_descs, int level) {
  // Partition heterogeneous grid sizes into flat 256-element tiles
  const std::vector<enzo::batch::BatchTile> h_tiles = enzo::batch::build_batch_tiles(
      h_descs.size(), [&](std::size_t g) { return h_descs[g].ncells; }, 256);
  if (h_tiles.empty()) {
    return;
  }

  // Coalesce descriptors and tiles into a single pooled H2D upload (USM-transparent)
  enzo::staging::StagingPack pack;
  auto s_descs = pack.reserve(h_descs);
  auto s_tiles = pack.reserve(h_tiles);
  pack.allocate();
  pack.copy_in(s_descs, h_descs);
  pack.copy_in(s_tiles, h_tiles);
  pack.upload(level);

  const GridScaleDesc *d_descs = pack.device_ptr(s_descs);
  const enzo::batch::BatchTile *d_tiles = pack.device_ptr(s_tiles);

  // One launch updates all grids on the level across CPU OpenMP or GPU target teams
  enzo::batch::for_each_tiled_batch<256>(
      d_tiles, h_tiles.size(), [=](std::int32_t g, std::int64_t idx) {
        const GridScaleDesc desc = d_descs[g];
        if (idx < desc.ncells) {
          desc.d_dens[idx] *= desc.scale;
        }
      });
}
```

For multi-grid levels with many patches, prefer `enzo::batch::build_tile_offsets` and `enzo::batch::for_each_tile_offsets_batch` (`4 B/item` prefix offsets with warp-uniform `O(log N_items)` binary search) over `for_each_tiled_batch` (`16 B/tile`) to minimize CPU and H2D metadata footprints. For variable-length workloads such as particles or photon rays where counts vary sharply across patches, dispatch a prefix-sum offset array through `enzo::batch::for_each_segmented`. Inside any batched pattern, report runtime faults via `enzo::exec::latch_device_error` rather than throwing exceptions inside the kernel.

### Adding Unit and Integration Tests

Place fast C++ or C++/Fortran unit tests inside `tests/unit/` using `ENZO_TEST_REQUIRE` and `ENZO_TEST_NEAR` from `tests/unit/EnzoTestHelpers.h`, then register them via `enzo_add_unit_test` in `tests/CMakeLists.txt`. Pure-core header tests can link solely against `enzo_core` so builds finish in under a second. For integration suites under `run/`, import loaders, analytical solutions, `nose` factories, plotting helpers, and FLD checks from `run/enzo_test_utils/` instead of duplicating verification scripts.

## 12. Build, Format, Lint, Test, and Runtime Execution Workflows

### Common CMake Build Recipes

Always bound parallel build jobs explicitly with `--parallel 12` rather than unconstrained `-j`:

```bash
# 1. Standard Release build (Ninja, PCH on, ccache/fast-linker auto-detected)
cmake -S . -B build -G Ninja -DCMAKE_BUILD_TYPE=Release
cmake --build build --parallel 12
ctest --test-dir build --output-on-failure

# 2. Fast core development build (skip auxiliary tools, enable unity build)
cmake -S . -B build_fast -G Ninja -DCMAKE_BUILD_TYPE=Release \
  -DENZO_BUILD_TOOLS=OFF -DENZO_UNITY_BUILD=ON
cmake --build build_fast --parallel 12

# 3. Header-hygiene check (PCH off) and cross-language Fortran ABI LTO check
cmake -S . -B build_abi -G Ninja -DCMAKE_BUILD_TYPE=Release \
  -DENZO_ENABLE_PCH=OFF -DENZO_CHECK_FORTRAN_ABI=ON
cmake --build build_abi --parallel 12

# 4. Hybrid MPI + CPU OpenMP build
cmake -S . -B build_omp -G Ninja -DCMAKE_BUILD_TYPE=Release -DENZO_USE_OPENMP=ON
cmake --build build_omp --parallel 12

# 5. Portable OpenMP 5.1/5.2 GPU Offload build (NVIDIA / AMD / Intel)
cmake -S . -B build_gpu -G Ninja -DCMAKE_BUILD_TYPE=Release \
  -DENZO_USE_OPENMP=ON -DENZO_OMP_OFFLOAD=ON \
  -DENZO_OMP_TARGET_BACKEND=NVIDIA -DENZO_OMP_TARGET_ARCH=sm_80
cmake --build build_gpu --parallel 12
```

Intel GPUs compile with `-DENZO_OMP_TARGET_BACKEND=INTEL` and `-DENZO_OMP_TARGET_ARCH=spir64` under oneAPI `icx`/`icpx`. AMD Instinct accelerators use `-DENZO_OMP_TARGET_BACKEND=AMD` with `gfx90a` or `gfx942`. On coherent APUs such as GH200, MI300A, or integrated Xe, add `-DENZO_OMP_UNIFIED_MEMORY=ON` to eliminate host--device copies. Linux hosts without a local CUDA and LLVM offload stack can build inside the repository's `Dockerfile`, which bundles CUDA 12.6 and LLVM 23.

### Formatting, Linting, and `git blame` Configuration

`enzo4` (`origin/enzo4`) is the default development branch on GitHub for Enzo 4.0, while `legacy/enzo-main` and `upstream/main` preserve the historical Enzo 2.6 lineage. For concurrent development or AI-assisted sessions, keep the primary repository checkout parked on `enzo4` and work inside isolated git worktrees under `.worktrees/<branch-slug>` (`git worktree add -b <branch> .worktrees/<slug> origin/enzo4`). Pass `--base origin/enzo4` to diff-based formatting and linting commands.

```bash
# Refresh origin/HEAD in clones created before the default-branch switch to enzo4
git remote set-head origin -a

# Configure git blame once to ignore bulk reformatting and fixed-int32 rename commits
git config blame.ignoreRevsFile .git-blame-ignore-revs

# Check or apply C/C++/CUDA and Fortran formatting relative to a base branch
./scripts/enzo-lint.sh format-check --base origin/enzo4
./scripts/enzo-lint.sh format --base origin/enzo4

# Run static analysis (clang-tidy / cpplint + fortitude) and Fortran ABI prototype audit
./scripts/enzo-lint.sh lint --tool auto --build-dir build --base origin/enzo4
./scripts/enzo-lint.sh fortran-abi
```

### MPI and OpenMP Launch Hygiene

OpenMPI defaults to `--bind-to core` when `np <= 2`, trapping all OpenMP threads onto a single physical core unless overridden. Scrub inherited affinity variables before launching hybrid runs:

```bash
env -u OMP_PLACES OMP_PROC_BIND=false OMP_NUM_THREADS=4 \
  mpirun --bind-to none -np 2 ./bin/enzo -d MyProblem.enzo
```

When GPU offloading is active, `CommunicationInitialize.C` automatically disables OpenMP spin-wait via `kmp_set_blocktime(0)` unless `OMP_WAIT_POLICY` or `KMP_BLOCKTIME` is explicitly set. On single-node OpenMPI/UCX CPU runs with 32 or more ranks and `UCX_TLS` unset, Enzo advises setting `UCX_TLS=self,sm` (or `self,sm,cma`) to bypass NIC transport overhead.

### Runtime Environment Variable Quick Reference

| Environment Variable | Default | Purpose |
| :-- | :-- | :-- |
| `ENZO_DEVICE_MODE` | `auto` | Force `cpu`, `gpu`, or `auto` dispatch in offload binaries |
| `ENZO_OMP_PROFILE` | `0` | Emit section timers, H2D/D2H/D2D byte counts, and pool hit rates when set to `1` |
| `ENZO_OMP_GPU_THREADS` | auto | Override host OpenMP thread count during GPU-active phases |
| `OMP_WAIT_POLICY` / `KMP_BLOCKTIME` | auto `0` on GPU | Auto-calls `kmp_set_blocktime(0)` when `gpu_active()` is true and neither variable is set |
| `ENZO_DEVICE_POOL_MAX_MB` | auto-scaled | Cap device slab pool cache size in MiB; `0` disables pooling and managed arena |
| `ENZO_PINNED_HOST_POOL_MAX_MB` | auto-scaled | Cap pinned host staging pool size in MiB |
| `ENZO_HOST_POOL_MAX_MB` | auto-scaled | Cap unpinned host slab pool size in MiB |
| `ENZO_EVICT_INACTIVE_OLD_FIELDS` | `auto` | Control eviction of inactive `OldBaryonField`/`OldAccelerationField` GPU slabs: `auto`, `0`, `1` |
| `ENZO_EVICT_LOW_WATER_MB` | demand-scaled | Override free-VRAM threshold in MiB; default scales to `min(20% VRAM, max(3 GiB, 2 * finer_baryons + 2.5 GiB))` |
| `ENZO_VRAM_HEADROOM_MB` | `1536` (1.5 GiB), <= 25% VRAM | Reserved physical VRAM headroom before falling back to CUDA managed memory |
| `ENZO_CUDA_MANAGED_DEVICE` | `0` | Override managed-memory device fallback behavior on CUDA |
| `ENZO_VRAM_SWAP_WARN_PCT` / `_INTERVAL_S` | `25.0` / `30.0` | Rate-limit `[OMP_GPU_WARN]` managed-memory spillover diagnostics |
| `ENZO_MALLOC_ARENA_MAX` | scaled | Bound glibc per-thread malloc arenas via `mallopt` |
| `ENZO_INITIAL_HIERARCHY_LB` | `1` | Toggle pre-read memory-aware `InitialLoadBalanceHierarchy` |
| `ENZO_DETERMINISTIC_LB` | `0` | Enforce deterministic tie-breaking in `LoadBalancing = 5` and `RTLoadBalanceOverlay` |
| `ENZO_LB5_DIAG_DIR` | unset | Write per-rebuild `LoadBalancing = 5` diagnostic telemetry snapshots |
| `ENZO_PARTICLE_MORTON_SORT` | `1` | Enable Morton spatial sorting inside `RankParticleRebin` |
| `ENZO_STAR_TRUE_DELETION` / `_LEGACY_OVERLAP` / `_LEGACY_SPHERE_CORNERS` | default | Diagnostic toggles for `RankParticleStore` deletion and `DistributedSphereEngine` evaluation |
| `ENZO_RT_ASYNC_MPI` | `1` | `1` enables async non-blocking Moray photon exchange; `0` selects bulk-sync NBX |
| `ENZO_RT_MAX_RAYS_PER_LAUNCH` | auto | Cap rays processed per GPU Moray wavefront launch |
| `ENZO_RT_WAVEFRONT` | `1` | Toggle wavefront Moray ray batching |
| `ENZO_LW_OPENING_ANGLE` | default | Override Barnes-Hut opening angle for `DistributedSourceLET` LW evaluation |
| `ENZO_MPI_NEIGHBORHOOD` | `1` | Enable MPI-3+ `NeighborhoodGraphPlan` halo exchanges |
| `ENZO_MPI_PERSISTENT` | `1` | Enable persistent neighborhood exchange handles when supported |
| `ENZO_MPI_EPOCH_VALIDATE` | `0` | Root-broadcast validate cached neighborhood peer graphs when set to `1` |
| `ENZO_HALO_OVERLAP` | `0` | Enable asynchronous `target nowait` RK halo overlap |
| `ENZO_PPM_LEGACY_FORTRAN` / `ENZO_COOL_LEGACY_FORTRAN` | `0` | Diagnostic A/B fallback to legacy Fortran PPM or rate/cooling on CPU |

## 13. Breaking Changes, Deprecations, and Fork Migration Checklist

### Parameter Migration Table

For parameter files and restarts tagged `VersionNumber <= 2.6`, deprecated hydro keys remain accepted with a rank-0 warning in Enzo 4.0. Beginning in Enzo 4.1, those keys will trigger fatal errors.

| Legacy Parameter or Value | Enzo 4.0 Replacement | Enzo 4.0 / 4.1 Behavior |
| :-- | :-- | :-- |
| `UseHydro`, `UseMHD`, `UseMHDCT` | Master `HydroMethod`: `0` PPM, `2` ZEUS, `3` `HD_RK`, `4` `MHD_RK`, `5` `NoHydro`, `6` `MHD_Li` | Warn and ignore in 4.0; fatal in 4.1 |
| `HydroMethod = -1` | `HydroMethod = 5`, `NoHydro` | Warn and alias in 4.0; fatal in 4.1 |
| `SmallRho`, `SmallT` | `DensityFloor`, `TemperatureFloor` | Warn and alias in 4.0; fatal in 4.1 |
| `EquationOfState` | `EOSType` | Warn and alias in 4.0; fatal in 4.1 |
| `EOSSoundSpeed` | `IsothermalSoundSpeed` | Warn and alias in 4.0; fatal in 4.1 |
| `UseConstantAcceleration`, `ConstantAcceleration` | `UniformGravity`, `UniformGravityConstant` | Warn and alias in 4.0; fatal in 4.1 |
| `SmallP`, `SmallEint`, `tiny_pressure`, `UseFloor`, `MaximumAlvenSpeed`, `PositiveReconstruction`, `MixSpeciesAndColors` | Retired; handled by `DensityFloor`, `TemperatureFloor`, and `EnzoEOS.h` | Warn and ignore in 4.0; fatal in 4.1 |
| `ReconstructionMethod = 7` | `ReconstructionMethod = 5`, `ZERO` | Warn and alias in 4.0; fatal in 4.1 |
| `RadiativeTransferPhotonEscapeRadius` | Retired; compute escape fractions in post-processing | Silent if `<= 0`; root warning if `> 0`; no `fesc*.dat` |
| `LoadBalancing` 2 or 3, `CoresPerNode`, `LoadBalancingCycleSkip` | `LoadBalancing` 0, 1, 4, or 5 (topology- and tree-aware) plus `InitialLoadBalanceHierarchy` | Fatal on `LoadBalancing` 2/3; retired keys removed |

### Retired CMake Options, Macros, and Globals

| Retired Option, Macro, or Symbol | Enzo 4.0 Status and Replacement |
| :-- | :-- |
| `ENZO_INTEGERS`, `ENZO_PARTICLE_IDS` | Removed; CMake aborts on `ENZO_INTEGERS=64` or `ENZO_PARTICLE_IDS=32`. Use fixed 32-bit `int` and 64-bit `PINT`. |
| `ENZO_MAX_SUBGRIDS` | Removed with warning; subgrid and sibling lists are dynamically sized. |
| `ENZO_USE_CUDA` and `#ifdef ECUDA` | Deleted. Use `-DENZO_USE_OPENMP=ON -DENZO_OMP_OFFLOAD=ON`. |
| `ENZO_FAST_SIB` and `#ifdef FAST_SIB` | Deleted. CSR `FastSiblingLocator` is enabled unconditionally. |
| `ENZO_INITS_PRECISION` | Retired; `inits` uses standard `EnzoTypes.h`. |
| `AllStars`, `ActiveParticleFindAll`, legacy `SAB` | Retired. Use `RankStarTable`, `RankActiveParticleTable`, `DistributedSourceLET`, and `BoundaryFieldTarget::Acceleration`. |
| `Eint`, `Euint`, `Eflt*`, `long_int`, `*SYM`, `POW`, `ABS`, `MPI_Arg` | Deleted. Use `int`, `unsigned int`, `Real`, `Coord`, `PINT`, `EnzoFormat.h`, and `EnzoTraits.h`. |
| `iden..iPhi`, `iD..iCR`, `NEQ_HYDRO`, `NEQ_MHD` | Deleted. Use `EnzoHydroConfig.h` and `make_rk_eq_layout` in `src/enzo/rk/RkTypes.h`. |
| `MAX_RECEIVE_BUFFERS`, `*_PER_LOOP` | Deleted. Dynamic `src/enzo/mpi/` containers process full levels in one pass. |

### Fork Rebasing Checklist for Community Developers

`enzo4` (`origin/enzo4`) is the default GitHub branch for Enzo 4.0, while the frozen Enzo 2.6 tip is archived at `legacy/enzo-main`. Developers migrating a long-lived Enzo 2.6 branch onto Enzo 4.0 should rebase onto and target pull requests to `enzo4` using six ordered steps:

1. **Configure Branch and Blame Hygiene:** In clones created before the default-branch switch, refresh `origin/HEAD` with `git remote set-head origin -a`. Run `git config blame.ignoreRevsFile .git-blame-ignore-revs` so history lookups bypass the two bulk reformat commits and the fixed-`int32` rename commit.

2. **Update Types and Formatters:** Replace `float`, `Eint`, and `long_int` assumptions with `Real`, `Coord`, `int`, and `PINT`. Migrate `fprintf` and `sscanf` `*SYM` calls to `EnzoFormat.h` and `EnzoParamIO.h`, and update Fortran routines to `integer(kind=4)` and `PINT_PREC`.

3. **Relocate Touched Solver Files:** Move any branch-local `hydro_rk/` problem initializers into `src/enzo/`. Wire custom solver modifications into `src/enzo/rk/` or `src/enzo/ppm/`.

4. **Update Field Schemas and Parameter Keys:** Convert custom `InitializeGrid` field tables to `enzo::init::FieldSchema` with `TotalEnergyFirst` ordering, and rename deprecated hydro parameters in input decks.

5. **Audit Slab and GPU Residency Boundaries:** Replace direct `delete[] BaryonField[f]` statements with `FreeBaryonFieldSlot`. Move temporary arrays onto `enzo::ScratchScope`, and guard custom grid routines with `RequireOnHost` or `RequireOnDevice`.

6. **Verify Against Automated Gates:** Compile cleanly with `-DENZO_ENABLE_PCH=OFF` and `-DENZO_CHECK_FORTRAN_ABI=ON` at zero warnings, pass `ctest --test-dir build --output-on-failure`, and confirm clean output from `./scripts/enzo-lint.sh format-check` and `fortran-abi`.

# Part III: Known Compatibility Notes, Planned Pull Requests, and Revision Log

## 14. Known Ecosystem Compatibility Notes

### Upstream `yt` Dataset Parsing

Enzo 4.0 writes `VERSION 4.0` into parameter files, which triggers a legacy branch inside current `yt` releases. Specifically, `yt/frontends/enzo/data_structures.py` tests `if version >= 3.0:` and expects INI-formatted `params["Physics"]["ActiveParticles"]` sections from the abandoned 2013 Enzo 3.0 branch. Standard Enzo 4.0 outputs retain flat `Key = Value` parameter files. Opening Enzo 4.0 datasets directly in `yt.load()` therefore requires a one-line upstream fix changing that check to `if version >= 3.0 and "Physics" in params:`.

## 15. Remaining Planned Pull Requests

This revision covers landed work through commit `cb55cab95`. Three planned follow-on tracks remain in design or active validation and will be folded into future updates of this living guide once merged and verified:

- **Multi-GPU `DD1029` Validation and Distributed Level-0 GPU FFT:** Validate the combined `cb55cab95` tuning stack on both 192-core CPU and multi-GPU (`2--8x` H100/V100) `DD1029` runs, and extend Level-0 GPU FFT beyond single-rank periodic grids using multi-rank Stockham FFT or optional `cuFFT`, `rocFFT`, or `oneMKL` backends through `omp_target_use_device_ptr`.

- **Remaining Particle and Moray PCIe/Compute Reductions:** Add per-channel dirty tracking inside `RankParticleStore` to trim remaining particle H2D/D2H transfers, evaluate local grid-relative FP32 Moray ray stepping (preserving `ENZO_PARTICLES=64` 10-level AMR parity), and offload `DistributedSphereEngine::eval_radial_queries_on_local_grid` to eliminate residual non-I/O `Baryons` D2H during star feedback.

- **Optional Offloading of Legacy Host-Guarded Solvers:** Evaluate porting `MHD_Li`, `Zeus`, thermal conduction, or cosmic-ray diffusion if prioritized by future science campaigns.

## 16. Document Revision Log

| Date | Documented Commit | Enzo Version | Summary of Update |
| :-- | :-- | :-: | :-- |
| 2026-12-22 | `e6429b417` | 4.0 | Initial living document covering all 221 commits since `upstream/main` at `7409c9a3e`: zero warnings, PR 0 build optimization, PR 1 fixed `int32`/`PINT64`, style/lint, CPU OpenMP, Phases 0--8 deduplication, GPU offload Phases 0--3 and PR 2, SmartStar and ParticleSplitter, 6 whole-codebase review rounds, PRs 3, 8, and 9 MPI-3+ and collective cleanup, PR 4 unified `rk/`, PR 5 Enzo 4.0 parameters, PRs 6A--6D hybrid *hp* refinement, and legacy retirements. |
| 2026-12-24 | `cb55cab95` | 4.0 | Updated through 340 commits since `7409c9a3e`: added PRs 10A--10F (`RankParticleStore`, `RankParticleRebin`, `RankParticleKernels`, `BoundaryFieldTarget`, `RankStarTable`, `RankActiveParticleTable`, `DistributedSphereEngine`, `DistributedSourceLET`, full retirement of blocking P2P MPI), PR 11 (`LoadBalancing = 5` in `src/enzo/lb/`), PR 12 (`RTLoadBalanceOverlay` and `PausedRayMerger`), `ENZO_MAX_SUBGRIDS` retirement, and December 2026 CPU, GPU, and I/O tuning sprints (Stockham L0 GPU FFT, persistent SM-pinned Schwarz MG, 4x8 MiB async bounce ring, `for_each_tile_offsets_batch`, active-subbox `PPM_DE`, `kSpec9Cloudy4D` cooling, parallel HDF5 `pread`, and V100/RTX 4060 Ti/GNR benchmarks). |
