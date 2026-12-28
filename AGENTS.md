# Enzo Repository Agent & Developer Guidelines (`AGENTS.md`)

## Repository Default Branch, Git Base Refs, & Isolated Worktrees (`enzo4` & `.worktrees/`)

- **Default Branch (`enzo4` / `origin/enzo4`)**: `enzo4` is the default GitHub branch for all Enzo 4.0 development. Branch new work from `enzo4`, target pull requests to `enzo4`, and pass `--base origin/enzo4` (never `origin/main` or `upstream/main`) to diff-scoped format, lint, comment-audit, and code-review tools (`scripts/enzo-lint.sh`, `scripts/audit_comments_and_lengths.py`, `scripts/verify_comment_only_diff.py`).
- **Refreshing `origin/HEAD` in Existing Clones**: If `git branch -r` still reports `origin/HEAD -> origin/main`, refresh the local symbolic ref once with `git remote set-head origin -a`.
- **Frozen Enzo 2.6 Archive Refs (`legacy/enzo-main`, `origin/main`, `upstream/main`)**: `legacy/enzo-main` (together with `origin/main` and `upstream/main` from `enzo-project/enzo-dev`) preserves the historical pre-4.0 Enzo 2.6 fork point (`7409c9a3e`). Do not open Enzo 4.0 pull requests against `main` or `upstream/main`.
- **Mandatory Isolated Git Worktrees (`.worktrees/<slug>`)**:
  - Keep the primary repository checkout (where `.git` is a directory) clean and parked on `enzo4` so concurrent sessions, builds, and reviews never collide.
  - **Never** edit tracked files, switch the primary checkout to a feature branch (`git switch` / `git checkout`), commit, or run CMake/Make builds or test suites directly in the primary workspace root (mechanically blocked by `.agents/hooks.json`).
  - Before editing files, compiling, or running tests, create or reuse an isolated git worktree under `.worktrees/<branch-slug>` (e.g., `git worktree add -b <branch> .worktrees/<slug> origin/enzo4` or `git worktree add .worktrees/<slug> <existing-branch>`), place all build directories inside `.worktrees/<slug>/build*`, and commit from that worktree.
  - Only read-only queries (`read_file`, `git --no-optional-locks ...`), repository/worktree management (`git fetch`, `git worktree`, `git push`, `gh pr`, `git switch enzo4`, `git merge --ff-only`), and shared untracked `reports/` artifacts (excluding the tracked `reports/learned_review_rules.md`) are permitted in the primary workspace root.

## Learned Review Rules (`reports/learned_review_rules.md`)

- **Repository Review Memory**: [`reports/learned_review_rules.md`](reports/learned_review_rules.md) records concrete, project-specific bug patterns, GPU/OpenMP/MPI hazards, ABI/precision pitfalls, and required fixes distilled from past Enzo 4.0 code reviews and pull requests.
- Consult `reports/learned_review_rules.md` before designing, modifying, or reviewing code in areas it covers (such as GPU residency and slab ownership, OpenMP offload/thread safety, MPI collectives, physics/EOS parity, Fortran–C++ ABI, parameter I/O, and AMR/subgrid logic), and update it when novel recurring review lessons emerge.

---

## 1. Zero Compiler Warnings Policy (Mandatory)

**No compiler warnings are allowed anywhere in Enzo.** Every pull request and commit must compile with **zero warnings** across C, C++, and Fortran in optimized `Release` (`-O3`) builds with `-Wall` enabled.

### Scope
- Applies to the core simulation library and executable (`enzo_lib`, `enzo` in `src/enzo/`) **and** all auxiliary targets built by CMake:
  - `inits` (`src/inits/`)
  - `enzohop` (`src/enzohop/`)
  - `ring` (`src/ring/`)
  - `anyl` (`src/anyl/`)
  - `P-GroupFinder` (`src/P-GroupFinder/`)
  - `lcaperf` tools (`src/lcaperf/`)
- Applies across all supported CMake compile-time configurations (32/64-bit grid precision, 32/64/128-bit particle precision, fixed 32-bit `int`/`unsigned int` and 64-bit `PINT`, MPI on/off, OpenMP on/off, radiative transfer on/off, and Grackle/HYPRE integrations).

### Root-Cause Fixes Only — No Suppressions
- **Never** add `-Wno-*` or `-w` flags to `CMakeLists.txt` for Enzo source files (the sole historical exemption is the third-party vendor FFTE kernel `ffte4X.F` / `ffte4X.F90`).
- **Never** silence warnings with `#pragma GCC diagnostic ignored` or `#pragma clang diagnostic ignored`.
- **Never** paper over unused variables with `(void)var;` casts; remove dead variables and unused assignments cleanly while preserving any function-call side effects (`sscanf`, `H5*`, `MPI_*`, etc.).
- Fix warnings at their root cause:
  - Use `delete [] ptr;` (never scalar `delete ptr;`) for every array allocated with `new T[n]`.
  - Initialize local field-index outputs (`DensNum = 0`, `HINum = 0`, etc.) and pointers (`= NULL`) at declaration, after verifying that conditional branches are not missing genuine assignments.
  - Use `const char *` for string literal pointers and label tables.
  - Size string buffers generously and prefer `snprintf(buf, sizeof(buf), ...)` over unbounded `sprintf` / `strcpy` / `strcat`.
  - Add explicit braces `{}` whenever nested `if`/`else` or multi-line indentation is ambiguous.
  - Guard every C/C++ `#pragma omp ...` directive with `#ifdef _OPENMP` ... `#endif` so default `ENZO_USE_OPENMP=OFF` builds never emit `-Wunknown-pragmas` under `-Wall` (Fortran `!$omp` sentinels are comments when OpenMP is disabled and need no preprocessor guard). Never allow C++ exceptions (`ENZO_FAIL` / `ENZO_VFAIL`) to escape an OpenMP parallel region; capture failure state via atomic/critical variables and report after the region exits.

---

## 2. Enzo Precision Types, Formatters & Parameter I/O Rules

Enzo defines explicit compile-time precision type aliases in `src/include/EnzoTypes.h` (re-exported in `src/enzo/macros_and_parameters.h` and auxiliary target headers) and datatype/math traits in `src/include/EnzoTraits.h`, rather than overriding C++ keywords (`#define int` / `#define float` are permanently retired). Always use standard 32-bit `int` / `unsigned int` for general simulation indices and counts, unconditional 64-bit `PINT` (`enzo::ParticleID`, `std::int64_t`) for global particle IDs/counts, and `<cstdint>` (`std::int32_t`, `std::int64_t`) or native C++ types (`float`, `double`, `long double`) for fixed-width or external API interfaces. Never use retired legacy aliases or macros (`Eint`, `Euint`, `enzo::Int`, `enzo::UInt`, `Eint32`, `Eint64`, `long_int`, `Elong_int`, `Eflt`, `Eflt32`, `Eflt64`, `Eflt128`, `float32`, `float64`, `float128`, `MPI_Arg`, `VOIDP`, `*SYM` printf macros, `HDF5_*`, `*DataType`, `POW`, `ABS`, `PEXP`, `MODF`, `sign`, `nint`, `nlongint`, `enzo::InitsReal`).

### Precision Types (`src/include/EnzoTypes.h`)

| Enzo Type | CMake Control | Underlying C++ Type | Typical Use |
| :--- | :--- | :--- | :--- |
| `Real` (`enzo::Real`) | `ENZO_PRECISION=32` (`CONFIG_BFLOAT_4`) or `64` (`CONFIG_BFLOAT_8`) | `float` or `double` | Baryon fields, velocities, particle masses, physics |
| `Coord` / `FLOAT` (`enzo::Coord`) | `ENZO_PARTICLES=32`, `64`, or `128` (`CONFIG_PFLOAT_4/8/16`) | `float`, `double`, or `long double` | Positions, grid edges, cell widths, simulation time |
| `int` / `unsigned int` | Fixed 32-bit (`static_assert(sizeof(int) == 4)`) | `int` / `unsigned int` | Simulation indices, counts, parameters, Fortran integers, MPI/Grackle/HYPRE |
| `PINT` (`enzo::ParticleID`) | Fixed 64-bit (`static_assert(sizeof(PINT) == 8)`) | `std::int64_t` | Global particle IDs and global particle counts |
| `std::int32_t` / `std::int64_t` / `std::size_t` | Fixed-width | 32-bit, 64-bit, or pointer-width integer | Fixed-ABI POD/GPU descriptors, global >2^31-1 totals, multi-field slab strides |

### Traits, Formatting, & Parameter I/O (`src/include/`)
- **Datatype & math traits (`EnzoTraits.h`)**:
  - MPI: `enzo::mpi_type<T>()` and `enzo::mpi_count(n)`.
  - HDF5: `enzo::hdf5_mem_type<T>()`, `enzo::hdf5_file_type<T>()`, and `enzo::hdf5_file_real_type()`.
  - NumPy / libyt: `enzo::numpy_type<T>()`, `enzo::libyt_type<T>()`, and `enzo::set_libyt_user_param(name, len, ptr)`.
  - Precision-preserving math & tolerances: `enzo::min`, `enzo::max`, `enzo::sign`, `enzo::nint<IntT>`, `enzo::abs`, `enzo::exp`, `enzo::modf`, `enzo::pow`, `enzo::real_epsilon`, `enzo::coord_epsilon`.
- **Type-safe formatting (`EnzoFormat.h`)**:
  - Use `enzo::print(fp, fmt, ...)`, `enzo::format(fmt, ...)`, `enzo::format_to_buf(buf, fmt, ...)`, and `ENZO_VFAIL(fmt, ...)` instead of `fprintf`/`printf`/`sprintf` with `*SYM` macros.
  - Wrap full-precision parameter/hierarchy coordinate output with `enzo::full_prec(val)` (replacing `GOUTSYM` and `(FLOAT)` casts).
- **Type-safe parameter I/O (`EnzoParamIO.h`)**:
  - Use `enzo::read_param(line, key, var)`, `enzo::read_param_array(line, key, arr, n)`, `enzo::write_param(...)`, `enzo::write_param_full(...)`, and `enzo::write_param_array(...)` instead of raw `sscanf` / `%" ISYM "` / `%" FSYM "` / `%" PSYM "`.

### Fortran–C/C++ Interface Types
Fortran sources (`.F`, `.F90`) always `#include "fortran_types.def"` after `implicit none` and use standard Fortran `kind=` specifiers matching C++ types explicitly:
- `Real` $\leftrightarrow$ `R_PREC` (`real(kind=RKIND)`, constants: `1.0_RKIND`; complex: `CMPLX_PREC`)
- `Coord` / `FLOAT` $\leftrightarrow$ `P_PREC` (`real(kind=PKIND)`, constants: `1.0_PKIND`)
- `int` $\leftrightarrow$ `integer(kind=4)` (plain integer constants, e.g., `1`)
- `PINT` $\leftrightarrow$ `PINT_PREC` (`integer(kind=8)` / `integer(kind=PINTKIND)`, constants: `1_PINTKIND`)
- `logical` $\leftrightarrow$ `logical(kind=4)` (plain logical constants, e.g., `.true.`)

### Header Ordering
Standard C/C++ and external library headers (`<stdio.h>`, `<hdf5.h>`, `<mpi.h>`, `<grackle.h>`) can be included normally before or alongside Enzo headers, because C++ keywords are never overridden by macros. Place `#include "macros_and_parameters.h"` before internal Enzo class/struct headers (`typedefs.h`, `global_data.h`, `Grid.h`, etc.).

---

## 3. Code Deduplication & Shared Architecture Rules

Enzo has accumulated substantial copy-pasted code across hydro/MHD solvers, `Grid_*.C` methods, star makers, problem initializers, and test scripts. All new code and refactoring must follow a single-source-of-truth design across C/C++, Fortran, optional CUDA, and Python:

### Single-Source Pointwise Physics, Directional Sweeps, & Multi-Path Solvers
- Never copy-paste 1D/2D/3D directional blocks (`x`, `y`, `z`), Hydro vs. MHD reconstruction/flux routines (`src/enzo/hydro_rk/`, PLM/PPM/WENO, HLL/HLLC/HLLD), or serial vs. OpenMP (`src/enzo/EnzoOpenMP.h`) vs. batched (`MultigridSolver` / `MultigridSolverBatch`) vs. optional CUDA (`*.cu`) solver equations.
- Factor repeated directional, stencil, flux, and matrix-row arithmetic into shared `inline` C++ helpers, axis/stride-parameterized templates, or local lambdas operating on lightweight non-owning pointer/span views so every execution path shares one mathematical implementation.

### Centralized EOS, Dual-Energy (`DualEnergyFormalism`), & MHD Energy Primitives
- Do not hand-roll ad-hoc `if (DualEnergyFormalism)` or `TotalEnergy - 0.5*v^2 - 0.5*B^2` branches across `Grid_*.C` source terms, cooling, pressure floors, star/sink routines, or AMR flagging.
- Route sound-speed queries, internal-energy extraction, and heating/cooling/floor updates through shared `inline` helpers (or `EOS` in `src/enzo/hydro_rk/EOS.h` and `Grid` helper methods) that consistently handle non-adiabatic/isothermal `EOSType` (`Gamma == 1` safety), MHD magnetic energy (`UseMHD`, `UseMHDCT`, `HydroMethod == MHD_RK`), co-updates of `GasEnergy` and `TotalEnergy` under `DualEnergyFormalism`, and NaN-safe floor comparisons (`!(val >= floor_val)`).
- When draining or adding gas mass at fixed magnetic field (e.g., star formation or sink accretion), scale only the hydrodynamic portion of `TotalEnergy` rather than scaling `0.5 * B^2`.

### Pre-Loop Grid Contexts, Field-Index Bundles, & Shared `SolverParams`
- Eliminate repeated 30–60 line setup blocks calling `IdentifyPhysicalQuantities`, `IdentifySpeciesFields`, `IdentifyMHDQuantities`, `CosmologyComputeExpansionFactor`, and `GetUnits` across sibling entry points (such as time integration vs. `Grid::ComputeCoolingTime` vs. AMR flagging/diagnostics), which cause subtle `Time` vs. `Time + 0.5*dtFixed` and species-subset drift.
- Group field indices, CGS/comoving unit factors, and cosmological expansion state into reusable POD context structs and helper builders, paired with shared cell load/store helpers and a single POD `SolverParams` struct whenever multiple per-cell or per-grid solver backends share scalar parameters.

### Core Shared Utilities (`src/include/`), Single-Source Constants (`phys_constants.h`), & Zero Dead Code
- Reuse cross-target utilities in `src/include/` (`EnzoTypes.h`, `EnzoTraits.h`, `EnzoFormat.h`, `EnzoParamIO.h`), OpenMP thread budgeting (`src/enzo/EnzoOpenMP.h`), HDF5 helpers (`src/enzo/h5utilities.h`), and existing math/quadrature/interpolation/root-finding helpers across `enzo` and auxiliary targets (`inits`, `enzohop`, `ring`, `anyl`, `P-GroupFinder`) instead of reinventing module-local `my_MIN`/`my_MAX`, binary search, or table lookups.
- Source all physical and astronomical constants from `src/enzo/phys_constants.h` (and shared Fortran `.def` headers); never hardcode magic CGS literals (`1.67e-24`, `1.38e-16`, `6.674e-8`, `1.989e33`, `3.0857e24`, or competing solar metallicities) inside physics routines or problem initializers.
- Declare shared C++ header constants `inline constexpr` so split translation units never emit `-Wunused-variable` under `-Wall`. Extend existing utility overload families coherently rather than adding parallel naming conventions, and verify every new utility has at least one active call site (no dead code).

### Single-Point Configuration & Validated Parameter Structs
- Do not duplicate parameter parsing or scatter loose configuration globals across `*Initialize.C`, `SetDefaultGlobalValues.C`, `ReadParameterFile.C`, and `WriteParameterFile.C`.
- Group related module or problem parameters into a cohesive struct (like `TestProblemData`, `RadiativeTransferParameters`, or `CoolData`), parse and serialize once via `EnzoParamIO.h` (`enzo::read_param`, `enzo::write_param`), validate physical positivity/ordering invariants once at startup (`ENZO_FAIL` / `ENZO_VFAIL`), avoid speculative unimplemented parameter keys, and never apply silent narrower clamps inside `Grid_*` inner loops that contradict documented parameter bounds.
- **Mandatory Parameter Documentation (`doc/manual/source/parameters/index.rst`)**: Every new runtime or problem-initializer parameter—and any change to an existing parameter's name, type, default value, valid bounds, enum options, units, or runtime behavior—**must** be documented in `doc/manual/source/parameters/index.rst` (and any relevant physics or test-problem guide under `doc/manual/source/`) in the same pull request.

### Subgrid Star & Active-Particle Reuse Over File Cloning (`ActiveParticle_*`, `Star`, `star_maker*.F`)
- Never clone an existing `star_maker*.F` or `ActiveParticle_*.C` file to add a star-formation, accretion, or feedback variant, and avoid scattering `if (ParticleType == ...)` cascades across candidate selection, lifetimes, luminosities, and feedback.
- Share Jeans/virial/converging-flow checks, periodic minimum-image displacements, CIC/spherical deposition kernels, stoichiometric metal/species yields, and IMF/lifetime/SED formulas through `ActiveParticleType` base helpers, shared C++ kernel functions, or `constexpr` descriptor tables.

### Shared Hierarchy Communication, Rank-0 Table Broadcasts, & Pooled Scratch Buffers
- Reuse `FastSiblingLocator`, ghost-zone exchanges (`SetBoundaryConditions` / `CommunicationReceiveHandler`), and particle/active-particle mass-deposition exchanges rather than hand-rolling local neighbor searches that break across MPI ranks or periodic/AMR seams; coalesce redundant back-to-back boundary syncs and `DepositParticlePositions` calls within `EvolveLevel`.
- Centralize external HDF5/ASCII table loading (cooling, Cloudy/Grackle, opacity, SED/yields): read and validate on `MyProcessorNumber == ROOT_PROCESSOR` only and broadcast metadata + contiguous arrays via `MPI_Bcast` (`enzo::mpi_type<T>()`).
- Allocate large temporary buffers (grid-, face-, pencil-, or particle-sized workspaces across `Grid_*`, hydro/MHD, cooling, flagging, and subgrid routines) from the thread-local RAII scratch pool (`enzo::ScratchScope` in `src/enzo/EnzoScratchPool.h`, via `alloc<T>(n)` / `alloc_zeroed<T>(n)`) instead of per-call `new[]`/`delete[]`, `malloc`/`free`, `std::vector`, or large stack arrays. Reserve heap allocations for persistent data whose lifetime outlives the current scope (e.g., `BaryonField`, particle arrays, subgrid fluxes, cached tables), never retain or return scratch pointers past their enclosing `ScratchScope`, and size sparse event/candidate worklists to actual counted work items rather than total cell or particle counts.

### Test Suite & Verification Script Deduplication (`tests/unit/` & `run/`)
- Factor common dataset loading, analytical solutions, and assertion logic in `run/` (`*.enzotest`, `scripts.py`, `*__test_*.py`) into shared Python helper modules imported by sibling hydro/MHD/AMR test variants rather than copy-pasting verification scripts.
- Cover newly extracted C++ utilities with unit tests in `tests/unit/` (CTest) and verify distributed features in both serial (1 rank) and multi-rank MPI modes.

---

## 4. Build & Verification Checklist

Always bound parallel build jobs explicitly (e.g., `--parallel 12`, never unconstrained `-j`).

1. **Full Clean `Release` Build & Unit/ABI CTest Suite (0 Warnings Required)**:
   ```bash
   cmake -S . -B build -G Ninja -DCMAKE_BUILD_TYPE=Release
   cmake --build build --parallel 12 2>&1 | tee build.log
   grep -iE "warning:" build.log   # Must produce 0 matches
   ctest --test-dir build --output-on-failure
   ```
   Also verify `-DENZO_ENABLE_PCH=OFF` whenever adding or editing headers so precompiled headers never mask missing `#include` directives.
2. **Configuration Matrix Check (When Touching Type- or `#ifdef`-Sensitive Code)**:
   Verify zero warnings across non-default CMake configurations (each in its own build directory):
   - `-DENZO_ENABLE_PCH=OFF` (catches missing `#include` directives)
   - `-DENZO_CHECK_FORTRAN_ABI=ON` (GNU LTO `-flto=auto -Wlto-type-mismatch -Werror=lto-type-mismatch` cross-language ABI gate)
   - `./scripts/enzo-lint.sh fortran-abi` (`gfortran -fc-prototypes-external` prototype check)
   - `-DENZO_PRECISION=32 -DENZO_PARTICLES=32`
   - `-DENZO_PRECISION=32 -DENZO_PARTICLES=128`
   - `-DENZO_PRECISION=64 -DENZO_PARTICLES=128`
   - `-DENZO_USE_OPENMP=ON`
   - `-DENZO_USE_MPI=OFF -DENZO_USE_HYPRE=OFF`
   - `-DENZO_USE_MPI=OFF -DENZO_USE_HYPRE=OFF -DENZO_USE_OPENMP=ON`
   - `-DENZO_TRANSFER=OFF`
   - `-DENZO_USE_GRACKLE=ON` and `-DENZO_USE_HYPRE=ON` (when installed)
3. **Containerized OpenMP GPU Offload Build & Testing (`Dockerfile`, Mandatory When GPU Detected)**:
   - Whenever `detect-gpu` (or `nvidia-smi` / `lspci`) detects a physical NVIDIA GPU on a host that lacks a native CUDA + LLVM/Clang `libomptarget` toolchain (`toolchain_found: false` / `buildable_gpu_targets_count: 0`), **do not skip GPU verification**—use the repository's `Dockerfile` (`nvidia/cuda:12.6.3-devel-ubuntu24.04` + LLVM/Clang 23 + NVPTX DeviceRTL `libomptarget-nvptx.bc` / `libompdevice.a`).
   - Reuse the prebuilt `enzo-llvm23-cuda12:latest` (or `enzo-llvm-cuda12:latest`) image when present, or build it via `docker build -t enzo-llvm23-cuda12:latest .`.
   - Always pass `--user 1000:1000` (so build directories remain user-owned and isolated `git worktree remove` succeeds cleanly), bind-mount the main repository root at its identical host path (`-v <repo_root>:<repo_root> -w <target_repo_or_worktree_path>` so worktree `.git` pointers resolve inside the container), set `-DCMAKE_RUNTIME_OUTPUT_DIRECTORY=<target>/build_gpu_sm61/bin` so container binaries never overwrite host CPU binaries in `bin/`, set `-DENZO_OMP_OFFLOAD=ON -DENZO_OMP_TARGET_ARCH=sm_<XX>` matching the detected GPU (`arch_hint`, e.g., `sm_61` for GTX 1050), and cap build jobs at `--parallel 12`:
     ```bash
     docker run --rm --user 1000:1000 --gpus all -v /path/to/enzo-dev:/path/to/enzo-dev -w /path/to/target \
       enzo-llvm23-cuda12:latest \
       cmake -S . -B build_gpu_sm61 -G Ninja -DCMAKE_BUILD_TYPE=Release \
             -DCMAKE_RUNTIME_OUTPUT_DIRECTORY=/path/to/target/build_gpu_sm61/bin \
             -DENZO_OMP_OFFLOAD=ON -DENZO_OMP_TARGET_ARCH=sm_61

     docker run --rm --user 1000:1000 --gpus all -v /path/to/enzo-dev:/path/to/enzo-dev -w /path/to/target \
       enzo-llvm23-cuda12:latest \
       cmake --build build_gpu_sm61 --parallel 12 > /tmp/gpu_build_omp.log 2>&1

     # Strict zero compiler warnings required across host and NVPTX device codegen
     grep -iE "warning:" /tmp/gpu_build_omp.log   # Must produce 0 matches

     # Execute GPU unit tests sequentially on hardware with OMP_TARGET_OFFLOAD=MANDATORY
     docker run --rm --user 1000:1000 --gpus all \
       -e OMP_TARGET_OFFLOAD=MANDATORY -e OMP_PROC_BIND=false -e OMP_NUM_THREADS=2 \
       -v /path/to/enzo-dev:/path/to/enzo-dev -w /path/to/target \
       enzo-llvm23-cuda12:latest \
       ctest --test-dir build_gpu_sm61 --output-on-failure -j 1
     ```
   - Clean up temporary `build_gpu_*` directories inside the workspace before finishing (never stage or commit them).
4. **Test Suite & Documentation**:
   - Run affected tests or the CircleCI `push` suite via `run/test_runner.py`.
   - Update `doc/manual/source/parameters/index.rst` (and any affected user/test-problem pages) whenever adding or modifying any parameter, and build Sphinx docs with warnings-as-errors (`python -m sphinx -M html doc/manual/source doc/manual/source/_build -W`, removing `_build` afterward or building into `/tmp/enzo_doc_build`).

---

## 5. Code Formatting & Linting Policy (C/C++/CUDA & Fortran)

Enzo enforces consistent formatting with a **100-character line limit** across all first-party C/C++/CUDA and Fortran sources (preserving fixed-form layout for `.F` files).

### Configuration Files & Scope
- **C/C++/CUDA (Google C++ Style)**:
  - **`.clang-format`** / **`.clang-format-ignore`**: Deterministic formatting (`BasedOnStyle: Google`, `ColumnLimit: 100`, `IndentWidth: 2`, `PointerAlignment: Right`, `SortIncludes: Never`, `ReflowComments: false`). Excludes vendored/third-party code (`src/enzo/uuid/`, `src/P-GroupFinder/nrsrc/`, `src/mpgrafic/`, `src/enzo/f2c.h`), generated `auto_show_*` files, uncompiled `src/inits/OO/`, fixed-form Fortran header `src/inits/cosmo.h`, and Fortran/Cython files.
  - **`.clang-tidy`** *(preferred linter)*: AST-aware checks (`bugprone-*`, `google-*`, `performance-*`, targeted `readability-*`) for systems with Clang installed, using `compile_commands.json` automatically exported by CMake.
  - **`CPPLINT.cfg`** *(fallback linter)*: Google style linter (`linelength=100`) used automatically when `clang-tidy` is absent or no `compile_commands.json` exists.
- **Fortran (`.F90`/`.f90` free-form & `.F`/`.f` fixed-form)**:
  - **`.fprettify.rc`** (`fprettify`): Free-form Fortran (`.F90`/`.f90`) formatting (`indent = 2`, `line-length = 100`, `whitespace = 2`, `enable-decl = true`, `enable-replacements = false`, `case = 1 1 1 0` to lowercase keywords/intrinsics/operators while keeping kind macros like `RKIND`/`PKIND`/`PINTKIND` uppercase and preserving `.lt.`/`.eq.`/`.ne.`).
  - **`findent`** (`-ifixed -ofixed -L132g -i2`): Fixed-form Fortran (`.F`/`.f`) indentation preserving labels, column-6 continuations, comments, and C-preprocessor directives without exceeding 132 code columns.
  - **`.fortran-format-ignore`**: Excludes vendored Fortran (`src/mpgrafic/*`, `src/enzo/ffte4X.F90`, `src/inits/ffte4X.F`), fixed/dual-form include headers (`src/inits/cosmo.h`, `*.def`, `*.inc`), and uncompiled/build directories.
  - **`fortitude.toml`** (`fortitude`): Static analysis for free-form `.F90`/`.f90` files (preprocessed via `gfortran -E -cpp -P`; fixed-form `.F` files remain checked by `gfortran -Wall`).

### Unified Script & Optional CMake Targets
- Normal Enzo builds never require `clang-format`, `clang-tidy`, `cpplint`, `fprettify`, `findent`, or `fortitude`; `cmake/EnzoLint.cmake` registers targets only for tools installed on the host.
- Format or verify modified files before pushing (enforced on PRs by the CircleCI `format-check` job across both C/C++/CUDA and Fortran):
  ```bash
  ./scripts/enzo-lint.sh format-check --base origin/enzo4
  ./scripts/enzo-lint.sh format --base origin/enzo4
  ./scripts/enzo-lint.sh lint --tool auto --build-dir build --base origin/enzo4
  # Restrict to one language family if needed:
  ./scripts/enzo-lint.sh format-check --lang fortran --all
  ./scripts/enzo-lint.sh lint --lang fortran --all
  ```
- When tools are present, CMake also provides opt-in umbrella and per-language targets (`format`, `format-check`, `lint`, plus `format-cpp`, `format-check-cpp`, `lint-cpp`, `format-fortran`, `format-check-fortran`, `lint-fortran`) and compile-time `clang-tidy` integration:
  ```bash
  cmake --build build --target format-check
  cmake --build build --target format
  cmake --build build --target lint
  cmake -S . -B build -G Ninja -DENZO_ENABLE_CLANG_TIDY=ON
  ```

### Preserving `git blame` History
Configure Git locally so `git blame` ignores both the C/C++/CUDA and Fortran bulk reformat commits listed in `.git-blame-ignore-revs`:
```bash
git config blame.ignoreRevsFile .git-blame-ignore-revs
```

---

## 6. Layered GPU/OpenMP Abstraction, Clean Main Drivers, & General Optimization Policy

Enzo's GPU offload and performance work (`refactor/gpu-cleanup`, its multi-round reviews, and subsequent tuning ports) establishes strict boundaries between high-level simulation drivers, reusable hardware/MPI abstractions, and simulation-general optimizations:

### Zero Low-Level Code in Main Enzo Drivers & Orchestration Routines
- Top-level drivers and hierarchy, level, or grid coordinators (`enzo.C`, `EvolveHierarchy.C`, `EvolveLevel.C`, `RebuildHierarchy.C`, `SetBoundaryConditions.C`, `UpdateFromFinerGrids.C`, `PrepareDensityField.C`, `ComputePotentialFieldLevelZero.C`, `MultigridSolver.C`, `RankParticleRebin.C`, and `Grid_*.C` physics entry points) must express high-level physical and algorithmic flow only.
- Never embed raw `#pragma omp target` directives, inline PTX, `__nvvm_*` or SIMD intrinsics, warp shuffle/ballot loops, manual staging byte-offset pointer arithmetic, or ad-hoc `MPI_Isend`/`MPI_Irecv` tag plumbing inside main Enzo routines.
- Isolate target offload launches and low-level batch mechanics inside dedicated `*Device.C` / `*Internal.h` translation units (registered in both `ENZO_SOURCES` and `ENZO_OMP_OFFLOAD_SOURCES`) behind clean domain-level interfaces (`EnzoLevelPipeline`, `BrickBatch`, `RankParticleStore`, etc.).

### Mandatory Reuse of Shared GPU/OpenMP/MPI Abstraction Layers (Zero Code Bloat)
- **Residency & Pool Management (`EnzoTarget.h`, `EnzoDevicePool.h`, `GridDeviceState.h`)**: Manage host/device coherency exclusively via `RequireOnHost` / `RequireOnDevice` (`kReadOnly`, `kReadWrite`, `kWriteOverwrite`). Place `RequireOnHost` strictly *after* early GPU dispatch returns; never mutate fields in-place after `kReadOnly`; never swap raw `new[]` pointers into slab-owned `BaryonField[]`; materialize pending host zero masks before slab resize or repack; synchronize or zero device tail bytes on slab growth; and keep `ENZO_OMP_UNIFIED_MEMORY` delegation coherent.
- **Aligned Staging & Persistent Scratch (`EnzoDeviceStaging.h`, `EnzoScratchPool.h`)**: Use `StagingPack` (128B/256B-aligned multi-slice H2D/D2H packing; never pack unaligned 32-bit arrays directly ahead of 64-bit scalars, structs, or pointers), `ScopedDeviceSlab`, `PersistentDeviceBuffer`, and thread-local `enzo::ScratchScope` (`alloc_zeroed<T>` when accumulating or conditionally writing; zero function-`static` mutable vectors in OpenMP or MPI paths).
- **Portable Device Intrinsics (`EnzoDeviceIntrinsics.h`)**: Centralize all warp shuffles, ballots, value matching (`warp_match_any_i32`), device atomics (`atomic_fetch_add_i32`), volatile coherent loads/stores, and cross-SM cooperative `grid_barrier` in `EnzoDeviceIntrinsics.h` with `[[maybe_unused]]`-clean host stubs and architecture-portable device paths (e.g., shuffle+ballot emulation of `match.any.sync` for pre-Volta SM < 7.0 GPUs, active-mask and explicit full-team launch geometry avoiding Independent Thread Scheduling partial-warp deadlocks on SM >= 7.0, and `ld.volatile` / `bar.sync` + `membar.gl` for cross-SM visibility).
- **Single-Source Execution & Tiled Batch Dispatch (`EnzoExec.h`, `EnzoBatchExec.h`)**: Dispatch 1D kernels and reductions via `enzo::exec::parallel_for_1d` / `parallel_reduce_*` and heterogeneous multi-grid work via `for_each_tiled_batch`, `for_each_tile_offsets_batch`, and `for_each_segmented` (`upper_bound_segment`) using `std::int64_t` flattened work counts. Outline `#pragma omp target` regions inside free function templates taking POD `ENZO_BEGIN_DECLARE_TARGET` functors (never `[&]`-capturing generic lambdas or struct-returning prvalue member expressions in map clauses), and declare all device-referenced `inline constexpr` constants inside `ENZO_BEGIN_DECLARE_TARGET ... ENZO_END_DECLARE_TARGET`.
- **Shared Geometry, Stencils, Chemistry, & Deterministic MPI (`EnzoBoxGeometry.h`, `EnzoHollowShell3D.h`, `EnzoProlongationKernels.h`, `EnzoCICPrimitives.h`, `EnzoMorton3D.h`, `EnzoEOS.h`, `EnzoChemicalRegistry.h`, `include/EnzoMpiTags.h`, `mpi/EnzoMpiExchange.h`, `mpi/EnzoMpiSparseNBX.h`)**: Reuse 27-image periodic enumeration, ghost-shell face decoding (`HollowShell3D::decode_with_face`), prolongation/CIC stencils, canonical `EnzoChemicalRegistry` field resolution (no manual species `switch` ladders), collision-free `enzo::mpi::Tag` constants (never overload `MPI_SENDREGION_TAG`), `SendRecvSlabPair<T>` with 64-bit-safe `irecv_large`/`isend_large`, and dual-communicator epoch-isolated `SparseExchangeNBX` flattened in ascending `src_rank` order.

### Simulation-General & Hardware-Portable Optimization Policy (With Structural AMR Regime Adaptivity)
- **No benchmark-, deck-, or SKU-specific overfitting**: Optimizations must apply broadly across Enzo simulation types and hardware generations rather than targeting one problem deck, fixed grid resolution, rank count, or CPU/GPU model. Never hardcode fixed VRAM scratch caps tuned to a single large GPU (query `enzo::device_pool::query_vram_info` dynamically with bounded fallbacks for smaller GPUs), fixed SM/team array limits too small for modern GPUs, 3D-only / periodic-only / ideal-gas-only assumptions, or approximations that alter physics thresholds (e.g., preserve sub-Kelvin `0 < JeansRefinementColdTemperature < 1 K`, exact 3-way CPU/GPU/FOFC reconstruction limiters, and post-solve `CopyPotentialToBaryonField`).
- **Optimize for common structural multi-scale regimes via scale-free runtime dispatch**: Fast paths for structural edge cases common across simulations—such as the deepest AMR levels having far fewer grids, smaller patches, or sparser particle subsets than coarse ancestor levels—are encouraged when selected by scale-free runtime predicates and backed by single-source math (e.g., 1-warp subtree Berger-Rigoutsos splitting for small patches alongside wave-BFS reductions for large grids; 2-tier 1-warp medium vs. multi-warp large Morton radix sorts; dynamic atomic work-stealing across uneven multigrid patch depths; sparse inline non-DM particle metadata sync plus lazy host grid/level materialization avoiding bulk dark-matter PCIe D2H traffic; and contiguous HDF5 parallel POSIX `pread_all` with automatic `H5Dread` fallback).

### Collective MPI Symmetry, Cache Invalidation, & Verification Discipline
- Every MPI collective and any fast-path or pre-flight guard preceding a collective must depend strictly on **globally rank-symmetric predicates** (never skip or enter a collective based on rank-local grid/pair counts or node-local `node_size()`).
- Wrap throwing host OpenMP grid loops in `enzo_omp::ParallelExceptionGuard` and nested outer loops in `enzo_omp::ScopedNestedGuard`; include hierarchy entry pointers and `grid::~grid()` invalidation in spatial cache fingerprints to prevent allocator ABA bugs; and ensure unit tests invoke production helpers directly rather than testing copied re-implementations.

---

## 7. Inline Commenting, Routine Documentation, & Maximum Routine Length Policy

### Maximum Routine Length (`<= 1,000` Non-Comment Code Lines)
- **No routine across C/C++/CUDA or Fortran may exceed 1,000 non-comment, non-blank code lines.**
- Decompose multi-stage orchestration drivers, restarts/parameter parsers, and grid-level coordinators into cohesive, single-purpose phase helpers (`<= 5` parameters via lightweight file-local POD/reference context structs) at **cold step-, level-, or grid-level boundaries only**—never introduce non-inlined function calls inside per-cell, per-face, per-particle, or per-ray inner loops or disturb `ENZO_BEGIN_DECLARE_TARGET` register-only (`maxLOCAL = 0`) GPU kernels.

### Three-Tier Routine Header Comments (Above Every Non-Trivial Signature)
- **Trivial 1–5 line accessors/setters:** Omit boilerplate unless units, coordinate frames, or memory ownership are subtle.
- **Standard routines (20–100 code lines, plus subtle helpers `< 20` lines):** Place a concise 2–6 line header block immediately above the routine signature stating purpose, inputs/outputs with explicit physical/comoving/code units, and MPI/OpenMP/GPU residency preconditions.
- **Involved routines (`> 100` code lines or non-trivial math, physics, or systems algorithms):** Place a structured multi-paragraph header block immediately above the signature covering:
  1. **Purpose** and role in the timestep/hierarchy pipeline.
  2. **Governing (Astro)physics, Discretization Equations, & Literature References.**
  3. **Numbered Algorithm Steps** matching inline `// Step k:` markers inside the body.
  4. **MPI / OpenMP / GPU Residency & Conservation Invariants.**

### Two-Tier Inline Comments (Zero Opaque `> 40`–45 Line Code Runs)
- Break up any contiguous uncommented code block exceeding ~35–40 code lines (15–25 lines in dense mathematical or low-level kernels) using two concise technical voices:
  - **Enzo Developer Tier:** Explain non-obvious physics and numerical discretizations, exact comoving/proper/code unit conversion factors and evaluation epochs, subtle coupling/masking invariants (`SubgridMarker`, magnetic-energy-preserving mass updates, conservative flux corrections), and opaque legacy identifiers (`aye`, `dom`, `tdef`, `coola`, `k13dd`, `b5`). **Omit tutorial/User's Guide basics** (such as `GridStartIndex..GridEndIndex` vs. ghost zones, general AMR concepts, standard `DualEnergyFormalism` basics, or 0-based C++ vs. 1-based Fortran indexing).
  - **Low-Level Optimization Tier:** Document hardware, compiler, and concurrency invariants explicitly—including `maxLOCAL = 0` scalarization for GPU register SROA, 128-byte SoA slab alignment, persistent `EnzoDevicePool` buffers, lock-free thread-local sparse tiles, 30-bit Morton / 63-bit Hilbert keys, and ascending `src_rank` bucket flattening after `MPI_ANY_SOURCE` NBX exchanges for bitwise MPI determinism.
- Wrap all C/C++/CUDA and `.F90` comments manually to `<= 100` columns (`ReflowComments: false`), and keep fixed-form `.F` comments tab-free (`-Wtabs`) and `<= 100` columns.
- Never add new `#ifdef UNUSED` dead-code blocks; delete dead code outright and rely on Git history. Verify routine lengths, header coverage, and comment-only diffs with `scripts/audit_comments_and_lengths.py` and `scripts/verify_comment_only_diff.py`.
