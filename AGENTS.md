# Enzo Repository Agent & Developer Guidelines (`AGENTS.md`)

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
- Applies across all supported CMake compile-time configurations (32/64-bit grid precision, 32/64/128-bit particle precision, 32/64-bit integers and particle IDs, MPI on/off, OpenMP on/off, radiative transfer on/off, and Grackle/HYPRE integrations).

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

Enzo defines explicit compile-time precision type aliases in `src/include/EnzoTypes.h` (re-exported in `src/enzo/macros_and_parameters.h` and auxiliary target headers) and datatype/math traits in `src/include/EnzoTraits.h`, rather than overriding C++ keywords (`#define int` / `#define float` are permanently retired). Always use `<cstdint>` (`std::int32_t`, `std::int64_t`) or native C++ types (`int`, `float`, `double`, `long double`) for fixed-width or external API interfaces, and never use retired legacy aliases or macros (`Eint32`, `Eint64`, `long_int`, `Elong_int`, `Eflt`, `Eflt32`, `Eflt64`, `Eflt128`, `float32`, `float64`, `float128`, `MPI_Arg`, `VOIDP`, `*SYM` printf macros, `HDF5_*`, `*DataType`, `POW`, `ABS`, `PEXP`, `MODF`, `sign`, `nint`, `nlongint`).

### Precision Types (`src/include/EnzoTypes.h`)

| Enzo Type | CMake Control | Underlying C++ Type | Typical Use |
| :--- | :--- | :--- | :--- |
| `Real` (`enzo::Real`) | `ENZO_PRECISION=32` (`CONFIG_BFLOAT_4`) or `64` (`CONFIG_BFLOAT_8`) | `float` or `double` | Baryon fields, velocities, particle masses, physics |
| `Coord` / `FLOAT` (`enzo::Coord`) | `ENZO_PARTICLES=32`, `64`, or `128` (`CONFIG_PFLOAT_4/8/16`) | `float`, `double`, or `long double` | Positions, grid edges, cell widths, simulation time |
| `Eint` (`enzo::Int`) | `ENZO_INTEGERS=32` (`SMALL_INTS`) or `64` (`LARGE_INTS`) | `std::int32_t` or `std::int64_t` | Simulation indices, counts, parameters, Fortran integers |
| `Euint` (`enzo::UInt`) | `ENZO_INTEGERS=32` or `64` | `std::uint32_t` or `std::uint64_t` | Unsigned simulation counters/bitmasks |
| `PINT` (`enzo::ParticleID`) | `ENZO_PARTICLE_IDS=32` (`CONFIG_PINT_4`) or `64` (`CONFIG_PINT_8`) | `std::int32_t` or `std::int64_t` | Global particle IDs and global particle counts |
| `enzo::InitsReal` | `INITS32` / `INITS64` | `float`, `double`, or `Real` | `inits` cosmological IC I/O buffers |
| `int` / `std::int32_t` / `std::int64_t` | Fixed-width | `int`, 32-bit, or 64-bit integer | `main(argc, argv)`, MPI counts/ranks, HDF5 rank/herr_t, fixed-ABI data |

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
- `Eint` $\leftrightarrow$ `INTG_PREC` (`integer(kind=IKIND)`, constants: `1_IKIND`)
- `PINT` $\leftrightarrow$ `PINT_PREC` (`integer(kind=PINTKIND)`, constants: `1_PINTKIND`)
- `logical` $\leftrightarrow$ `LOGIC_PREC` (`logical(kind=LKIND)`, constants: `.true._LKIND`)

### Header Ordering
Standard C/C++ and external library headers (`<stdio.h>`, `<hdf5.h>`, `<mpi.h>`, `<grackle.h>`) can be included normally before or alongside Enzo headers, because C++ keywords are never overridden by macros. Place `#include "macros_and_parameters.h"` before internal Enzo class/struct headers (`typedefs.h`, `global_data.h`, `Grid.h`, etc.).

---

## 3. Build & Verification Checklist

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
   - `-DENZO_INTEGERS=32 -DENZO_PARTICLE_IDS=32` (matches CircleCI `test-suite`)
   - `-DENZO_PRECISION=32 -DENZO_PARTICLES=32`
   - `-DENZO_PRECISION=32 -DENZO_PARTICLES=128`
   - `-DENZO_PRECISION=64 -DENZO_PARTICLES=128`
   - `-DENZO_USE_OPENMP=ON`
   - `-DENZO_USE_MPI=OFF -DENZO_USE_HYPRE=OFF`
   - `-DENZO_USE_MPI=OFF -DENZO_USE_HYPRE=OFF -DENZO_USE_OPENMP=ON`
   - `-DENZO_TRANSFER=OFF`
   - `-DENZO_USE_GRACKLE=ON` and `-DENZO_USE_HYPRE=ON` (when installed)
3. **Test Suite & Documentation**:
   - Run affected tests or the CircleCI `push` suite via `run/test_runner.py`.
   - Build Sphinx docs with warnings-as-errors (`python -m sphinx -M html doc/manual/source doc/manual/source/_build -W`) when modifying documentation.

---

## 4. Code Formatting & Linting Policy (C/C++/CUDA & Fortran)

Enzo enforces consistent formatting with a **100-character line limit** across all first-party C/C++/CUDA and Fortran sources (preserving fixed-form layout for `.F` files).

### Configuration Files & Scope
- **C/C++/CUDA (Google C++ Style)**:
  - **`.clang-format`** / **`.clang-format-ignore`**: Deterministic formatting (`BasedOnStyle: Google`, `ColumnLimit: 100`, `IndentWidth: 2`, `PointerAlignment: Right`, `SortIncludes: Never`, `ReflowComments: false`). Excludes vendored/third-party code (`src/enzo/uuid/`, `src/P-GroupFinder/nrsrc/`, `src/mpgrafic/`, `src/enzo/f2c.h`), generated `auto_show_*` files, uncompiled `src/inits/OO/`, fixed-form Fortran header `src/inits/cosmo.h`, and Fortran/Cython files.
  - **`.clang-tidy`** *(preferred linter)*: AST-aware checks (`bugprone-*`, `google-*`, `performance-*`, targeted `readability-*`) for systems with Clang installed, using `compile_commands.json` automatically exported by CMake.
  - **`CPPLINT.cfg`** *(fallback linter)*: Google style linter (`linelength=100`) used automatically when `clang-tidy` is absent or no `compile_commands.json` exists.
- **Fortran (`.F90`/`.f90` free-form & `.F`/`.f` fixed-form)**:
  - **`.fprettify.rc`** (`fprettify`): Free-form Fortran (`.F90`/`.f90`) formatting (`indent = 2`, `line-length = 100`, `whitespace = 2`, `enable-decl = true`, `enable-replacements = false`, `case = 1 1 1 0` to lowercase keywords/intrinsics/operators while keeping kind macros like `RKIND`/`IKIND` uppercase and preserving `.lt.`/`.eq.`/`.ne.`).
  - **`findent`** (`-ifixed -ofixed -L132g -i2`): Fixed-form Fortran (`.F`/`.f`) indentation preserving labels, column-6 continuations, comments, and C-preprocessor directives without exceeding 132 code columns.
  - **`.fortran-format-ignore`**: Excludes vendored Fortran (`src/mpgrafic/*`, `src/enzo/ffte4X.F90`, `src/inits/ffte4X.F`), fixed/dual-form include headers (`src/inits/cosmo.h`, `*.def`, `*.inc`), and uncompiled/build directories.
  - **`fortitude.toml`** (`fortitude`): Static analysis for free-form `.F90`/`.f90` files (preprocessed via `gfortran -E -cpp -P`; fixed-form `.F` files remain checked by `gfortran -Wall`).

### Unified Script & Optional CMake Targets
- Normal Enzo builds never require `clang-format`, `clang-tidy`, `cpplint`, `fprettify`, `findent`, or `fortitude`; `cmake/EnzoLint.cmake` registers targets only for tools installed on the host.
- Format or verify modified files before pushing (enforced on PRs by the CircleCI `format-check` job across both C/C++/CUDA and Fortran):
  ```bash
  ./scripts/enzo-lint.sh format-check --base origin/main
  ./scripts/enzo-lint.sh format --base origin/main
  ./scripts/enzo-lint.sh lint --tool auto --build-dir build --base origin/main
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

