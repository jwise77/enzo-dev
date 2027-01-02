---
name: enzo-compile-optimizer
description: >-
  Diagnose and optimize Enzo 4.0 C/C++/CUDA/Fortran/OpenMP-offload compile times,
  investigate weekly compile-time GitHub regression issues, slim or firewall
  high-fan-out headers, split heavy translation units, fix exponential inline
  recursion, deduplicate unit-test/GPU-blob builds, and tune PCH/unity/CI shard
  settings while preserving zero compiler warnings and exact numerical parity.
---

# Enzo 4.0 Compile-Time Optimizer

## Overview

This skill distills the exact profiling workflow, architectural playbooks, verification matrix, and review pitfalls from Enzo 4.0's prior compile-time optimization pull requests:

- **PR 0** (`perf/compile-time-optimization-v2`, 5eedc1c0d..63957a18b): cut clean 12-core PCH build from 159.32 s to 115.55 s (1.38×), unity build to 58.75 s (2.71×), and `{fmt}` build to 84.88 s (1.88×).
- **PR 16** (`perf/ci-compile-speedup`, 3d45c7342 / 268fe1f34): decoupled volatile feature headers from `global_data.h`, rebalanced CircleCI compile shards to 6 parallel nodes, and fixed branch-independent `ccache` fallback keys.
- **PR 35** (`perf/compile-time-optimization-v3`, 34985c7d7..854a039cb / 2752ef19c): cut clean 12-core PCH build from 250.62 s to 186.49 s (1.34×), unity build to 132.64 s (1.89×), unit-test build CPU time from 649.44 s to 359.70 s (1.81×), and worst single TU from 143.26 s to 33.87 s (4.23×).

Always perform all edits, builds, profiling, and tests inside an isolated git worktree under `.worktrees/perf-compile-time-<slug>` (never in the primary `enzo4` checkout).

## Dependencies

Reuse existing repository and user skills rather than reimplementing their workflows:

- **`code-review-critique`**: Run Round 1 independent critique in an isolated worktree against `origin/enzo4`.
- **`fix-code-review`**: Resolve critique findings and re-verify CPU/GPU builds, lint, and targeted tests.
- **`quick-review-fix-pr`** or **`review-fix-pr`**: Orchestrate the full review, fix, answer-test, and PR pipeline.
- **`enzo-circleci-logs`**: Monitor the 4 required `enzo4` CircleCI checks and fetch failed job logs.
- **`jhw-penbot`**: Write and lint the opening PR summary paragraph with zero code identifiers and zero warnings.

## Quick Start

1. **Create an isolated optimization worktree**:
   ```bash
   git fetch origin enzo4
   git worktree add -b perf/compile-time-<slug> .worktrees/perf-compile-time-<slug> origin/enzo4
   ```
2. **Fetch the latest weekly CI baseline artifact (optional, when investigating a GitHub issue)**:
   ```bash
   python3 scripts/compare_weekly_compile_time.py fetch-baseline \
     --repo jwise77/enzo-dev \
     --artifact-name compile-time-profile \
     --branch enzo4 \
     --out-dir /tmp/enzo_compile_opt/ci_baseline \
     --status-out /tmp/enzo_compile_opt/ci_fetch_status.json
   ```
3. **Measure an uncontended local baseline profile (`--parallel 12`, Release, `ccache` off)**:
   ```bash
   cmake -S . -B build_base -G Ninja -DCMAKE_BUILD_TYPE=Release -DENZO_USE_CCACHE=OFF
   cmake --build build_base --parallel 12 > /tmp/base_build.log 2>&1
   python3 scripts/profile_build_time.py build_base \
     --label base_pch_on --all-targets \
     --json-out /tmp/enzo_compile_opt/base_pch_on.json
   ```
4. **Scan headers and CMake targets for concrete hotspots**:
   ```bash
   python3 .agents/skills/enzo-compile-optimizer/scripts/analyze_compile_hotspots.py scan-headers \
     --repo-root . --min-fanout 50 --top 40 \
     --output /tmp/enzo_compile_opt/header_hotspots.json
   python3 .agents/skills/enzo-compile-optimizer/scripts/analyze_compile_hotspots.py audit-targets \
     --repo-root . --profile /tmp/enzo_compile_opt/base_pch_on.json \
     --output /tmp/enzo_compile_opt/target_audit.json
   ```

## Utility Scripts

- **`scripts/profile_build_time.py`**: Parses `.ninja_log` (and optional Clang `-ftime-trace` JSON), emits per-phase CPU sums, slowest targets, `--compare` Markdown tables, and optional `--all-targets` + metadata JSON (`--git-sha`, `--git-branch`, `--runner-cpu`, `--compiler`, `--cores`, `--timestamp-utc`).
- **`scripts/compare_weekly_compile_time.py`**:
  - `fetch-baseline`: downloads the latest non-expired `compile-time-profile` artifact via GitHub REST API (cross-host redirect safe) into `--out-dir` and writes status JSON to `--status-out`.
  - `evaluate`: evaluates week-over-week `cpu_s` and hardware-matched `wall_s` deltas against `--threshold-pct` (default `10.0`), stages the next artifact directory, and writes GFM-clean summary, issue body, and decision JSON.
- **`.agents/skills/enzo-compile-optimizer/scripts/analyze_compile_hotspots.py`**:
  - `scan-headers --repo-root <dir> --min-fanout <N> --top <N> --output <file>`: computes direct and transitive TU fan-out for internal headers and flags heavy standard/device includes (`<algorithm>`, `<vector>`, `<format>`, `<map>`, `<unordered_map>`, `<regex>`, `<sstream>`, `<iostream>`, `EnzoDevicePool.h`, `EnzoParamIO.h`, `*Kernels.h`). Supports `.json` and `.md` output.
  - `audit-targets --repo-root <dir> [--profile <json>] [--slow-tu-threshold-s <sec>] --output <file>`: detects duplicate source compilation across `enzo_lib` and unit tests, `enzo_lib`-linked tests missing `REUSE_FROM enzo_lib` PCH, `ENZO_OMP_OFFLOAD_SOURCES` entries lacking offload markers, recursive `always_inline` / `ENZO_ALWAYS_INLINE` functions with 3+ self-calls, and slow host TUs missing from `_enzo_unity_skip_sources`.
  - `check-contention --base <json> --cand <json> [--max-fortran-drift-pct 3.5] --output <file>`: checks untouched `fortran` phase CPU drift between two profiles and flags `contended: true` when background load skewed measurements.

All subcommands write structured output to files rather than flooding stdout.

## Optimization Workflow (6 Proven Playbooks)

See [references/prior_prs_playbook.md](./references/prior_prs_playbook.md) for full code patterns and historical before/after metrics.

1. **Profile First and Gate Contention**: Capture `.ninja_log` (and optionally Clang `-ftime-trace` on the top 3–5 slowest TUs). Always compare candidate profiles against baseline with `check-contention`; re-measure uncontended if untouched Fortran CPU time drifted by more than 3.5%.
2. **Eliminate Exponential Inline Recursion and Mega-TU Bloat**: Audit headers for recursive `ENZO_ALWAYS_INLINE` / `always_inline` helpers with >= 3 self-calls per level (like PR 35's 4-way Cloudy axis helper: `4^4 = 256` -> `2^4 = 16` leaves). Split mixed host+device mega-TUs into slim driver, batch device, and host-only CPU files (excluded from `ENZO_OMP_OFFLOAD_SOURCES`) with non-offload `extern template` instantiations.
3. **Firewall High-Fan-Out Headers and Split `*Types.h` from `*Kernels.h`**: Keep `<algorithm>`, `<vector>`, `<format>`, `EnzoDevicePool.h`, `EnzoParamIO.h`, and heavy device headers out of `macros_and_parameters.h`, `ErrorExceptions.h`, `Grid.h`, `GridDeviceState.h`, `PhotonPackage.h`, and `global_data.h`. Move slow-path constructors/methods out-of-line (`.C`), keep seqlock/getter fast paths inline, use `*Fwd.h` forward declarations, and share X-macro field lists in a single `.def` file.
4. **Decouple Volatile Feature Headers from `global_data.h`**: Move feature-specific parameter storage to `inline` globals inside dedicated feature headers and add explicit includes in callers so routine parameter tweaks never invalidate ~900 translation units in `ccache` or incremental builds.
5. **Deduplicate Shared Runtime/Test Compiles via `OBJECT` + Thin `STATIC` Wrappers**: Never compile shared `.C` files separately into both `enzo_lib` and standalone unit tests. Compile once as `enzo_*_objs` (`OBJECT` library), embed `$<TARGET_OBJECTS:...>` directly into `enzo_lib`, and expose thin `STATIC` wrappers only for standalone tests that do not link `enzo_lib`. Reuse `enzo_lib`'s host PCH across unit tests with `target_precompile_headers(... REUSE_FROM enzo_lib)` (skipping per-file offload-marked sources when `ENZO_OMP_OFFLOAD=ON`).
6. **Tune Host PCH, Offload Lists, Unity Batches, and CI Shards**: Keep `global_data.h`, `Grid.h`, and unguarded `<hdf5.h>` out of `enzo_pch.hxx`. Prune host-only files from `ENZO_OMP_OFFLOAD_SOURCES`. Add the slowest host solver TUs (>= 25 s) to `_enzo_unity_skip_sources` so unity builds remain balanced across 12 cores. Rebalance `.circleci/config.yml` shards only when adding/removing heavy matrix configs.

## Mandatory Verification Matrix (This Workstation: 12-Core Host + GTX 1050 `sm_61`)

Run all builds inside the isolated worktree with `--parallel 12` max, redirecting logs to `/tmp/*.log` and confirming zero `warning:` matches:

1. **Default Release (`PCH=ON`)**: full build, `grep -iE "warning:"`, `ctest --output-on-failure`, and `profile_build_time.py` + `check-contention`.
2. **Header Hygiene (`PCH=OFF` + `OpenMP=ON`)**: `-DENZO_ENABLE_PCH=OFF -DENZO_USE_OPENMP=ON` (0 warnings + targeted OpenMP tests with `env -u OMP_PLACES OMP_PROC_BIND=false OMP_NUM_THREADS=2`).
3. **Single-Pass Linker Check (`GNU ld.bfd`)**: `-DENZO_USE_FAST_LINKER=OFF` (catches static archive link-order cycles hidden by `lld`/`mold`).
4. **Unity Build (`ENZO_UNITY_BUILD=ON`)**: 0 warnings + targeted CTest + contention-free profile comparison.
5. **`{fmt}` Backend Check (`ENZO_FORCE_FMTLIB=ON`)**: whenever touching `EnzoFormat.*` or headers included by `enzo_core`.
6. **Lint, Comment, and ABI Gates**:
   - `./scripts/enzo-lint.sh format-check --base origin/enzo4`
   - `./scripts/enzo-lint.sh lint --tool auto --build-dir build_cpu_bfd --base origin/enzo4`
   - `./scripts/enzo-lint.sh fortran-abi`
   - `python3 scripts/audit_comments_and_lengths.py --check-modified --base origin/enzo4 --max-routine-code-lines 1000 --require-headers-min-lines 20`
7. **Containerized OpenMP GPU Offload (`enzo-llvm23-cuda12:latest`, GTX 1050 `sm_61`)**:
   - Build with `--user 1000:1000 --gpus all -v /home/jwise/codes/EnzoWOC/enzo-dev:/home/jwise/codes/EnzoWOC/enzo-dev -w <worktree> -DENZO_OMP_OFFLOAD=ON -DENZO_OMP_TARGET_ARCH=sm_61 -DCMAKE_RUNTIME_OUTPUT_DIRECTORY=<worktree>/build_gpu_sm61/bin`.
   - Confirm 0 host or NVPTX warnings and pass targeted GPU CTests with `OMP_TARGET_OFFLOAD=MANDATORY` and `-j 1`.
8. **Answer-Test Parity**: Run affected `push`-suite answer tests via `run/test_runner.py` against `origin/enzo4` at `--strict=high` before pushing.

## Common Mistakes & Review Pitfalls

- **`C1` Single-pass GNU `ld.bfd` archive cycles (PR 35)**: Extracting helper `STATIC` libraries referenced by `enzo_lib` while tests also link them creates backward archive cycles under GNU `ld.bfd` even when `lld`/`mold` link cleanly. Always compile once as `OBJECT`, embed `$<TARGET_OBJECTS:...>` into `enzo_lib`, and wrap in `STATIC` only for standalone tests.
- **`I1` Missing routine header comments on newly split `.C` files (PR 35)**: Moving routines >= 20 code lines out-of-line into a new `.C` file drops header comments unless explicitly restored (<= 100 columns). Run `scripts/audit_comments_and_lengths.py` before review.
- **`I2` Hidden missing `#include` directives masked by PCH (PR 35)**: Splitting files often relies on `<cstring>`, `<vector>`, or `<algorithm>` coming from `enzo_pch.hxx`. Always verify with `-DENZO_ENABLE_PCH=OFF`.
- **`C-PR0-1` Macro redefinition across reordered headers (PR 0)**: Firewalling headers can expose unguarded `#define` duplicates (e.g., `MAX_PROFILES` in `AnalyzeClusters.h` vs `Grid_AnalyzeClusters.h`). Guard shared macros or move them to one header.
- **`Y-PR0-1` Duplicated X-macro field lists (PR 0)**: Moving struct methods out-of-line must not duplicate field-list macros between `.h` and `.C`. Extract them into a single `.def` file (like `src/enzo/PhotonPackageFields.def`).
- **`Y-PR0-2` `{fmt}` by-value output-iterator copies (PR 0)**: `fmt::vformat_to` copies output iterators by value, silently discarding counter updates stored directly in the iterator under `-DENZO_FORCE_FMTLIB=ON`. Keep mutable state behind a pointer (e.g., `BoundedBufState *`).
- **PCH hazards**: Never include `global_data.h` (`DEFINE_STORAGE` toggles per TU), `Grid.h` (invalidates ~800 TUs on routine edits), or unguarded `<hdf5.h>` (leaks `<mpi.h>` into non-MPI builds) inside `enzo_pch.hxx`.
