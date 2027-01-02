# Enzo 4.0 Compile-Time Optimization Playbook (Prior PRs)

This reference summarizes the concrete code patterns, measured speedups, and review lessons from the three prior compile-time optimization pull requests on `jwise77/enzo-dev`.

## Historical Results (12-Core Release, `--parallel 12`)

| PR | Branch / Commits | Clean PCH Build | Unity Build | Worst TU | Key Wins |
| :--- | :--- | :--- | :--- | :--- | :--- |
| **PR 0** | `perf/compile-time-optimization-v2` (5eedc1c0d..63957a18b) | 159.32 s -> 115.55 s (1.38×) | 58.75 s (2.71×) | 9.33 s | Compiled `enzo_core`, slimmed core headers, expanded PCH, tools-skip, unity hygiene |
| **PR 16** | `perf/ci-compile-speedup` (3d45c7342 / 268fe1f34) | CI >30 min -> sharded 6-node matrix | Enabled on 8 matrix variants | — | Decoupled 5 volatile headers from `global_data.h`, fixed `ccache` fallback keys |
| **PR 35** | `perf/compile-time-optimization-v3` (34985c7d7..854a039cb) | 250.62 s -> 186.49 s (1.34×) | 132.64 s (1.89×) | 143.26 s -> 33.87 s (4.23×) | Fixed 4-way Cloudy recursion, split cooling/RK2 TUs, `GridDeviceState.C` firewall, `OBJECT` + `STATIC` shared libs, test PCH reuse |

## Pattern 1: Compiled `enzo_core` Static Library (PR 0)

- Convert header-heavy utility targets (`src/include/CMakeLists.txt`) from `INTERFACE` to `STATIC`.
- Type-erase formatting entry points (`vprint_impl`, `vformat_impl`, `vformat_to_buf_impl`) in `EnzoFormat.C` so `<format>` / `{fmt}` is parsed once instead of across ~1,000 TUs.
- Keep zero-allocation stack formatting under both C++20 `<format>` and `{fmt}` by storing mutable buffer state behind a pointer (`BoundedBufState *`), because `fmt::vformat_to` copies output iterators by value.

## Pattern 2: Header Firewalling & `*Types.h` Splits (PR 0 & PR 35)

- Remove `<algorithm>`, `<vector>`, `<bit>`, `EnzoParamIO.h`, and `EnzoDevicePool.h` from high-fan-out headers (`macros_and_parameters.h`, `ErrorExceptions.h`, `Grid.h`, `GridDeviceState.h`, `PhotonPackage.h`).
- Use forward declarations (`EnzoGridContextFwd.h`) and out-of-line slow paths (`ErrorExceptions.C`, `GridDeviceState.C`, `PhotonPackageRoutines.C`) while keeping lock-free seqlock fast paths and trivial getters inline.
- Split lightweight type structs (`PpmTypes.h`, `RateCoolTypes.h`) out of heavy kernel headers (`PpmKernels.h`, `RateCoolKernels.h`).
- Deduplicate X-macro field lists in a single `.def` file (`src/enzo/PhotonPackageFields.def`) rather than duplicating lists in `.h` and `.C`.
- Decouple volatile feature parameter headers from `global_data.h` using `inline` header globals (PR 16) so changing one feature parameter never invalidates ~900 unrelated `ccache` entries.

## Pattern 3: Fixing Exponential `always_inline` Recursion (PR 35)

- `rc_cloudy_eval_axis` originally made 4 recursive `always_inline` calls per axis (`4^4 = 256` inlined leaves in 5D), blowing `RateCoolDeviceTables.C.o` to 143.26 s (2.63 MB) and `test_rate_cool_device.C.o` to 60.18 s.
- Rewriting to 2 recursive calls (`2^4 = 16` leaves) while keeping identical boundary short-circuits, NaN semantics, and bitwise `rc_lerp` order cut `RateCoolDeviceTables.C.o` to 3.58 s and `test_rate_cool_device.C.o` to 18.53–30.17 s.
- Note from review (`I3`): place stride accumulation after the lower-boundary early return so clamped lookups skip redundant multiplies.

## Pattern 4: Splitting Mixed Host+Device Mega-TUs (PR 35)

- Split `RateCoolDeviceTables.C` into `RateCoolDriverInternal.h`, host-only `RateCoolCpu.C` (outside `ENZO_OMP_OFFLOAD_SOURCES`), `RateCoolBatchDevice.C`, and `RateCoolDeviceTables.C`, paired with non-offload `extern template` instantiations.
- Split 28 host-only `reconstruct_row_cpu` specializations into `src/enzo/rk/Grid_SolveRK2_CpuRecon.C` (outside `ENZO_OMP_OFFLOAD_SOURCES`), cutting `Grid_SolveRK2_Batch.C.o` from 39.76 s to 21.95 s.
- Always restore concise <= 100-column routine header comments on moved routines >= 20 code lines (`I1`), and include direct headers like `<cstring>` (`I2`) so `-DENZO_ENABLE_PCH=OFF` stays clean.

## Pattern 5: `OBJECT` + Thin `STATIC` Shared Test Libraries (PR 35, Review Fix `C1`)

Avoid compiling shared helper sources twice **and** avoid backward static archive cycles under single-pass GNU `ld.bfd`:

```cmake
add_library(enzo_error_objs OBJECT ErrorExceptions.C)
target_link_libraries(enzo_error_objs PRIVATE enzo_lib_deps)
add_library(enzo_error STATIC $<TARGET_OBJECTS:enzo_error_objs>)
target_link_libraries(enzo_error PUBLIC enzo_lib_deps)

# Embed $<TARGET_OBJECTS:enzo_error_objs> directly into enzo_lib
# so enzo_lib consumers never hit static archive ordering cycles.
```

Pair with `target_precompile_headers(${_t} REUSE_FROM enzo_lib)` on host unit tests in `_enzo_lib_unit_tests` (skipping tests with per-file OpenMP offload flags when `ENZO_OMP_OFFLOAD=ON`). In PR 35 this cut the `tests` build phase from 649.44 s (124 steps) to 359.70 s (73 steps).

## Pattern 6: PCH, Offload Pruning, Unity Balancing, & CI Shards (PR 0, PR 16, PR 35)

- **Host PCH (`enzo_pch.hxx`)**: Include stable C/C++/POSIX headers (`<array>`, `<atomic>`, `<mutex>`, `<vector>`), `EnzoTypes.h`/`EnzoTraits.h`/`EnzoFormat.h`, `performance.h`, `ErrorExceptions.h`, `macros_and_parameters.h`, `typedefs.h`, `Fluxes.h`, `GridList.h`, and `ExternalBoundary.h` (guarding `<mpi.h>` and `<hdf5.h>` on `ENZO_USE_MPI`). Never include `global_data.h` or `Grid.h`.
- **Offload pruning**: Remove sources with zero `#pragma omp target` / `enzo::exec` / `enzo::batch` / `omp_target_` calls from `ENZO_OMP_OFFLOAD_SOURCES`.
- **Unity balancing**: Exclude the heaviest solver TUs (`RateCool*.C`, `DistributedSphereEngine.C`, `Grid_SolvePPM_DE_Tiled.C`, `Grid_SolveRK2_*.C`) via `_enzo_unity_skip_sources` so one mega-chunk does not dominate wall time (PR 35 cut slowest unity chunk from 104.86 s to 33.57 s).
- **CI sharding (PR 16)**: Keep `fortran-abi` (GCC LTO, no PCH) and `nopch` (non-unity) on dedicated nodes while pairing unity-enabled matrix variants (`ENZO_UNITY_BUILD=ON`, selective `ENZO_BUILD_TOOLS=OFF`) two per node with branch-independent `ccache` restore-key fallbacks.
