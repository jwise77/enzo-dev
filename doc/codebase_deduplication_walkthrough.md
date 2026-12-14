# Enzo Codebase Deduplication & Modularization Walkthrough (Phases 0–8)

This walkthrough documents all nine phases (Phases 0–8) of the codebase-wide deduplication and modularization effort implementing the rules in [AGENTS.md](../AGENTS.md), starting from `style/google-format-lint` (`b3aceccdc`) through `refactor/dedup-phase8` (`c7970411c`).

## Phase 0 & Phase 1 — Baseline Hygiene, Constants, Geometry, & Cross-Target Utilities (`refactor/dedup-phase0-1`)

Completed **Phase 0**, **Phase 1A**, and **Phase 1B** on branch `refactor/dedup-phase0-1` (branched from `style/google-format-lint` at `b3aceccdc`).

**Net impact (`style/google-format-lint..refactor/dedup-phase0-1`)**: **398 files changed, +633 / −6,231 lines (−5,598 net lines; 21 dead/duplicate files removed)**.

---

## Commits Landed on `refactor/dedup-phase0-1`

### 1. Phase 0 — `31da3148f`: `chore(cleanup,tests): prune dead MHD/header clones, deprecate ECUDA, and share unit test helpers`
- **Legacy CUDA deprecation**: Marked `ENZO_USE_CUDA` deprecated in [EnzoOptions.cmake](../cmake/EnzoOptions.cmake) (`message(DEPRECATION ...)`); left all `.cu`/`.cuh` files and `#ifdef ECUDA` paths untouched. Added `.worktrees/` to [.gitignore](../.gitignore).
- **Dead non-CUDA clones & shadowed headers deleted (10 files)**:
  - Zero-caller compiled Fortran MHD clones: `src/enzo/mhd_li.F`, `src/enzo/mhd_li_ms.F`, `src/enzo/pde1dsolver_mhd.F`, `src/enzo/pde1dsolver_mhd_ms.F` (removed from [sources.cmake](../src/enzo/sources.cmake)).
  - Uncompiled `hydro_rk` orphans: `Riemann_rLLF.C`, `FindSinkParticles.C`, `Grid_CollapseMHD2DInitializeGrid.C`.
  - Shadowed duplicate headers: `src/enzo/AnalyzeClusters.h`, `src/enzo/Grid_AnalyzeClusters.h`, `src/enzo/ReconstructionRoutines.h`.
  - Unimplemented prototype `grid::ComputePressureDualEnergyFormalism` in [Grid.h](../src/enzo/Grid.h) and commented-out `sscanf` blocks in [TestRadiatingStarParticleInitialize.C](../src/enzo/TestRadiatingStarParticleInitialize.C) and [PutSinkRestartInitialize.C](../src/enzo/PutSinkRestartInitialize.C).
- **Shared unit-test harness**: Created [EnzoTestHelpers.h](../tests/unit/EnzoTestHelpers.h) (`ENZO_TEST_REQUIRE`, precision-aware `ENZO_TEST_NEAR`) and migrated [test_enzo_types.C](../tests/unit/test_enzo_types.C), [test_enzo_format.C](../tests/unit/test_enzo_format.C), and [test_fortran_abi.C](../tests/unit/test_fortran_abi.C).

### 2. Phase 1A — `6508ea26b`: `refactor(constants): centralize inline constexpr CGS constants in EnzoPhysConstants.h across targets`
- Created [EnzoPhysConstants.h](../src/include/EnzoPhysConstants.h) in `enzo_core` (`namespace enzo::phys` with `inline constexpr double` CGS, astronomical, and reference solar-metallicity constants).
- Modernized [phys_constants.h](../src/enzo/phys_constants.h) from `#define` macros to `inline constexpr double` re-exports of `enzo::phys::*`.
- Synchronized [phys_const.def](../src/enzo/phys_const.def) (`Myr_s`, `yr_s`, added `km_cm`) and updated [star_maker_ssn.F](../src/enzo/star_maker_ssn.F).
- Replaced all active hardcoded CGS literals across `src/enzo/` (including [FOF_allvars.h](../src/enzo/FOF_allvars.h), [Gadget.h](../src/enzo/Gadget.h), [EOS.h](../src/enzo/hydro_rk/EOS.h), [SetDefaultGlobalValues.C](../src/enzo/SetDefaultGlobalValues.C), and 15 `hydro_rk/*.C` files), `src/anyl/` (5 files), and `src/P-GroupFinder/` ([allvars.h](../src/P-GroupFinder/allvars.h), [main.c](../src/P-GroupFinder/main.c)).

### 3. Phase 1B — `36e43f365`: `refactor(core): deduplicate cross-target utilities, geometry, spline, and unit/field prototypes`
- **Variadic math helpers**: Extended `enzo::min` and `enzo::max` in [EnzoTraits.h](../src/include/EnzoTraits.h) to 3+ arguments, routed `Max`/`Min` in [ReconstructionRoutines.h](../src/enzo/hydro_rk/ReconstructionRoutines.h) through them, and deleted both `src/enzo/tools.h` and `src/enzo/hydro_rk/tools.h`.
- **Shared geometry helpers**: Created [EnzoGeometry.h](../src/enzo/EnzoGeometry.h) (`enzo::geo::periodic_delta`, `periodic_dist2`, `euclidean_dist`), replacing `calc_dist2` (and its headerless cross-TU forward declaration) across [ActiveParticle_GalaxyParticle.C](../src/enzo/ActiveParticle_GalaxyParticle.C) and [Grid_DepositRefinementZone.C](../src/enzo/Grid_DepositRefinementZone.C), wiring [ActiveParticleRoutines.C](../src/enzo/ActiveParticleRoutines.C) `Separation`, and removing unused `Dist` from [ActiveParticle_SmartStar.h](../src/enzo/ActiveParticle_SmartStar.h).
- **Cross-target file deduplication (9 duplicate files deleted)**:
  - `src/P-GroupFinder/h5utilities.{h,c}` -> shared `../enzo/h5utilities.C`.
  - `src/enzohop/extern_hdf5.h`, `src/inits/extern_hdf5.h`, `src/ring/extern_hdf5.h` -> standard `<hdf5.h>` already included.
  - `src/inits/wall_clock.c` -> shared `../enzo/wall_clock.c`.
  - `src/ring/Mpich_V1_Dims_create.c` & `src/ring/Enzo_Dims_create.C` -> shared `../enzo/Mpich_V1_Dims_create.c` & `../enzo/Enzo_Dims_create.C`.
  - `src/inits/spline.F` + duplicated `SPLINE`/`SPLINT` in [chtable.F](../src/enzo/chtable.F) -> shared [spline.F](../src/enzo/spline.F) compiled by both `enzo` and `inits`.
- **Units & canonical prototypes**: Deduplicated the 6-arg and 7-arg overloads in [GetUnits.C](../src/enzo/GetUnits.C), declared canonical prototypes for `GetUnits`, `CosmologyGetUnits`, `CosmologyComputeExpansionFactor`, and `FindField` in [macros_and_parameters.h](../src/enzo/macros_and_parameters.h), [units.h](../src/enzo/units.h), and [CosmologyParameters.h](../src/enzo/CosmologyParameters.h), and removed **455 redundant local prototype declarations across 336 files**.
- **New unit tests**: Added [test_phys_constants_and_geometry.C](../tests/unit/test_phys_constants_and_geometry.C) + [test_phys_const_kernel.F90](../tests/unit/test_phys_const_kernel.F90) in [tests/CMakeLists.txt](../tests/CMakeLists.txt) testing C++/Fortran `phys_const.def` parity, variadic `enzo::min`/`max`, periodic/Euclidean geometry, and shared Fortran cubic spline accuracy (clamped and natural BCs).

---

## Validation Results

| Verification Check | Build / Tool Configuration | Compiler Warnings | CTest / Status |
| :--- | :--- | :---: | :---: |
| **Default `Release`** | `-DCMAKE_BUILD_TYPE=Release` (all 7 targets + tests) | **0** | **4/4 Passed** (0.20 s) |
| **Non-PCH `Release`** | `-DENZO_ENABLE_PCH=OFF` | **0** | **4/4 Passed** (0.21 s) |
| **32-bit Ints / PIDs** | `-DENZO_INTEGERS=32 -DENZO_PARTICLE_IDS=32` | **0** | **4/4 Passed** (0.24 s) |
| **FP32 Baryon / Coord** | `-DENZO_PRECISION=32 -DENZO_PARTICLES=32` | **0** | **4/4 Passed** (0.20 s) |
| **FP128 Coordinates** | `-DENZO_PRECISION=64 -DENZO_PARTICLES=128` | **0** | **4/4 Passed** (0.20 s) |
| **Non-MPI Build** | `-DENZO_USE_MPI=OFF -DENZO_USE_HYPRE=OFF` | **0** in modified files (8 pre-existing in 3 untouched files\*) | **4/4 Passed** (0.20 s) |
| **Format Check** | `./scripts/enzo-lint.sh format-check --base style/google-format-lint` | — | **Passed (exit 0)** |
| **Static Lint** | `./scripts/enzo-lint.sh lint --tool auto --base style/google-format-lint` | — | **Passed (exit 0; 0 findings in new headers/tests)** |

> [!NOTE]
> \*Pre-existing `ENZO_USE_MPI=OFF` warnings observed on `style/google-format-lint` (untouched by Phase 0–2): `-Wunused-variable` on MPI-only locals in `gFLDProblem_lsetup.C:173` (`dtmp2`), `gFLDProblem_Evolve.C:233` (`dtmp`), and `Grid_SetSubgridMarkerFromParent.C:47-53` (`gzsize`, `buffer_index`, `marker_level`, `MarkerRefinement`, `buffer`, `marker`). These can be guarded with `#ifdef USE_MPI` in a small hygiene commit during Phase 4 or Phase 5.

---

## Phase 2 — Centralized EOS, `DualEnergyFormalism`, & Fixed-$B$ MHD Energy (`refactor/dedup-phase2`)

Branched `refactor/dedup-phase2` from `refactor/dedup-phase0-1` (`36e43f365`).

**Net impact (`refactor/dedup-phase0-1..refactor/dedup-phase2`)**: **19 files changed, +1,129 / −785 lines** (including new reusable [EnzoEOS.h](../src/enzo/EnzoEOS.h) and [test_enzo_eos.C](../tests/unit/test_enzo_eos.C); **−352 net lines** across the 16 existing modified source files in Commit 2B).

### 1. Commit 2A — `334b5eede`: `fix(eos,mhd): resolve copy-paste EOS, Jeans, pressure, and fixed-B MHD energy bugs`
Isolated all discovered Phase 2 physics and copy-paste drift bugs before structural deduplication:
- **[EOS.h](../src/enzo/hydro_rk/EOS.h)**: Eliminated per-cell `GetUnits(..., 1)` calls for non-cosmological runs and added simulation `eos_time` support; guarded `Gamma == 1` division-by-zero across barotropic/isothermal `EOSType` (`1..5`, `7`); fixed `EOSType == 7` `p = rho * cs * cs` (was `rho * c_s * cs`) and removed its broken `mode == 2` abort; handled `mode == 0` on two-parameter EOS (`0`, `6`) without leaving `p`/`e` uninitialized.
- **[Grid_ComputePressure.C](../src/enzo/Grid_ComputePressure.C)**: Identified `B1Num..B3Num` alongside `CRNum` via the 11-arg `IdentifyPhysicalQuantities` (fixing uninitialized `B` indices under `CRModel && UseMHD`), unified MHD checks and interpolated `B` fields when `time != Time`, stopped mutating `BaryonField[TENum]` inside a read-only pressure query, and routed `EOSType == 6` through extracted `gas_energy` + floors.
- **[Grid_FlagCellsToBeRefinedByJeansLength.C](../src/enzo/Grid_FlagCellsToBeRefinedByJeansLength.C) & [Grid_FlagCellsToBeRefinedByTotalJeansLength.C](../src/enzo/Grid_FlagCellsToBeRefinedByTotalJeansLength.C)**: Evaluated density-dependent `EOSType > 0` sound speed per cell at the cell's actual density (and internal energy for `EOSType == 6`) rather than once outside the loop at dummy `rho = 1.0`; fixed a NULL `temperature` dereference in `FlagCellsToBeRefinedByTotalJeansLength` for `ProblemType == 60/61`.
- **[Grid_RestoreEnergyConsistency.C](../src/enzo/Grid_RestoreEnergyConsistency.C) & [Grid_ComputeEnergy.C](../src/enzo/Grid_ComputeEnergy.C)**: Used `MaxVelocityIndex` (fixing the off-by-one `GridRank > 0`/`> 1` bug in `Grid_ComputeEnergy.C` that added `Density^2` to `KineticEnergy` in 1D/2D), handled `Zeus_Hydro`, and included `UseMHDCT` (`MHD_Li`) magnetic energy alongside `MHD_RK`.
- **Fixed-$B$ mass & energy updates**: Fixed magnetic energy preservation (`0.5 * B^2` held constant under mass changes), thermal-only `maxGE` capping, and `GENum`/`TENum` co-updates across [Grid_AddFeedbackSphere.C](../src/enzo/Grid_AddFeedbackSphere.C), [Grid_ApplySmartStarParticleFeedback.C](../src/enzo/Grid_ApplySmartStarParticleFeedback.C), [Grid_StarParticleHandler.C](../src/enzo/Grid_StarParticleHandler.C) (moving the `- 0.5*B^2/rho` strip after `ComputeTemperatureField`/`ComputeCoolingTime` and restoring unconditionally after all `star_feedback*` calls), [Grid_RemoveMassFromGrid.C](../src/enzo/Grid_RemoveMassFromGrid.C), and [Grid_AccreteOntoAccretingParticle.C](../src/enzo/Grid_AccreteOntoAccretingParticle.C).

### 2. Commit 2B — `3ca8fe343`: `refactor(eos): centralize EnzoEOS.h primitives across pressure, energy, floor, and feedback routines`
- Created [EnzoEOS.h](../src/enzo/EnzoEOS.h) (`namespace enzo::eos`: pure-core `Mode`, `UnitScale`, `Params`, `is_barotropic`, NaN-safe `apply_floor`, `kinetic_specific`, `magnetic_specific`, `extract_internal_energy`, `compose_total_energy`, `update_mass_and_thermal_at_fixed_B`, `minimum_support_energy_coeff`, and `eval` for `EOSType` 0–7, plus global-convenience adapters `is_mhd_active`, `is_zeus_hydro`, `make_unit_scale`, `make_params`, `make_params_at_time`).
- Converted [EOS.h](../src/enzo/hydro_rk/EOS.h) into a thin inline wrapper delegating to `enzo::eos::eval`.
- Collapsed duplicated `time == Time` / `time != Time` loops in [Grid_ComputePressure.C](../src/enzo/Grid_ComputePressure.C) and `ENTIRE_REGION` / `ONLY_BOUNDARY` blocks in [Grid_RestoreEnergyConsistency.C](../src/enzo/Grid_RestoreEnergyConsistency.C), precomputed `enzo::eos::Params` outside 3D loops in [Grid_ComputeTimeStep.C](../src/enzo/Grid_ComputeTimeStep.C) and Jeans flagging, removed the dead `#if 0` block and fixed `GetUnits(..., Time)` in [Grid_SetFloor.C](../src/enzo/hydro_rk/Grid_SetFloor.C), and routed [Grid_ComputeTemperatureField.C](../src/enzo/Grid_ComputeTemperatureField.C), [Grid_SetMinimumSupport.C](../src/enzo/Grid_SetMinimumSupport.C), [Grid_ClusterSMBHFeedback.C](../src/enzo/Grid_ClusterSMBHFeedback.C), and all feedback/accretion files through `EnzoEOS.h`.
- Added unit test [test_enzo_eos.C](../tests/unit/test_enzo_eos.C) registered in [tests/CMakeLists.txt](../tests/CMakeLists.txt).

### 3. Phase 2 Validation Results

| Verification Check | Build / Test Scope | Compiler Warnings | Status |
| :--- | :--- | :---: | :---: |
| **Default `Release`** | `-DCMAKE_BUILD_TYPE=Release` (all 7 targets + tests) | **0** | **5/5 CTest Passed** (0.25 s) |
| **Non-PCH `Release`** | `-DENZO_ENABLE_PCH=OFF` | **0** | **5/5 CTest Passed** (0.44 s) |
| **32-bit Ints / PIDs** | `-DENZO_INTEGERS=32 -DENZO_PARTICLE_IDS=32` | **0** | **5/5 CTest Passed** (0.25 s) |
| **FP32 Baryon / Coord** | `-DENZO_PRECISION=32 -DENZO_PARTICLES=32` | **0** | **5/5 CTest Passed** (0.25 s) |
| **FP128 Coordinates** | `-DENZO_PRECISION=64 -DENZO_PARTICLES=128` | **0** | **5/5 CTest Passed** (0.63 s) |
| **Non-MPI Build** | `-DENZO_USE_MPI=OFF -DENZO_USE_HYPRE=OFF` | **0** in Phase 2 files (8 pre-existing\*) | **5/5 CTest Passed** (0.28 s) |
| **2A vs 2B Parity** | `sod_amr`, `briowu_ct`, `briowu_rk`, `cr_shock`, `wengen2` | — | **5/5 Bit-Identical** (`h5diff` + `.hierarchy`) |
| **Format & Lint** | `clang-format` + `clang-tidy` on Phase 2 files | — | **Clean (0 findings in new files)** |

---

## Phase 3 — Pre-Loop Grid Contexts (`EnzoGridContext.h`) & Pooled Per-Rank Scratch Buffers (`refactor/dedup-phase3`)

Branched `refactor/dedup-phase3` from `refactor/dedup-phase2` (`3ca8fe343`). Aligned strictly to the single-threaded-per-MPI-rank `style/google-format-lint` base (all OpenMP / `EnzoOpenMP.h` / `thread_local` references removed from both `implementation_plan.md` and Phase 3 code).

**Net impact (`refactor/dedup-phase2..refactor/dedup-phase3`)**: **59 files changed, +2,075 / −2,815 lines (−740 net lines including 4 new files; 2 redundant clone files deleted)**.
**Cumulative Phases 0–3 (`style/google-format-lint..refactor/dedup-phase3`)**: **419 files changed, +3,814 / −9,808 lines (−5,994 net lines; 23 dead/duplicate files removed)**.

### 1. Commit 3A — `ce562d080`: `fix(grid): fix physical-quantity identification, cooling/hydro setup bugs, and velocity leak`
Isolated all discovered Phase 3 field-identification, cooling/Grackle, hydro, CR-diffusion, and memory-leak bugs before structural deduplication:
- **[Grid_IdentifyPhysicalQuantities.C](../src/enzo/Grid_IdentifyPhysicalQuantities.C) & [Grid.h](../src/enzo/Grid.h)**: Added `grid::IdentifyMHDQuantities` (3-arg and 4-arg overloads), fixed 3 `Vel3Num == 0` checks (`< 0`), always zero-initialized output indices even when `!UseMHD`, and collapsed the 5 `IdentifyPhysicalQuantities` overloads onto shared delegation.
- **[Grid_AveragedVelocityAtCell.C](../src/enzo/Grid_AveragedVelocityAtCell.C)**: Changed return type from leaked heap `Real *` to value-returned `std::array<Real, MAX_DIMENSION>`, fixing per-particle leaks in [ActiveParticle_Kravtsov.C](../src/enzo/ActiveParticle_Kravtsov.C), [ActiveParticle_PopIII.C](../src/enzo/ActiveParticle_PopIII.C), and [ActiveParticle_SpringelHernquist.C](../src/enzo/ActiveParticle_SpringelHernquist.C).
- **[Grid_ReturnHydroRKPointers.C](../src/enzo/hydro_rk/Grid_ReturnHydroRKPointers.C)**: Fixed `HD_RK` + `CRModel` leaving `CRNum = 0` (`Density`), and fixed `ReturnOldHydroRKPointers` leaving `Prim[ivy]`/`Prim[ivz]` uninitialized in 1D/2D `MHD_RK`.
- **[Grid_ComputeCoolingTime.C](../src/enzo/Grid_ComputeCoolingTime.C)**: Stopped Grackle's `RadiationFieldRedshift > -1` expansion-factor override from leaking into native Fortran `cool_multi_time` (which corrupted `coolunit` by `(1 + z)^5` in non-comoving runs), and stripped MHD magnetic energy `0.5*B^2/rho` from `totalenergy` in the native cooling-time path (matching `SolveRadiativeCooling` and `SolveRateAndCoolEquations`).
- **[Grid_SolveRateAndCoolEquations.C](../src/enzo/Grid_SolveRateAndCoolEquations.C), [Grid_ComputeLuminosity.C](../src/enzo/Grid_ComputeLuminosity.C), [Grid_GadgetComputeTemperature.C](../src/enzo/Grid_GadgetComputeTemperature.C), [Grid_SolveHydroEquations.C](../src/enzo/Grid_SolveHydroEquations.C), & [Grid_ComputeAnisotropicCRDiffusion.C](../src/enzo/Grid_ComputeAnisotropicCRDiffusion.C)**: Zero-initialized species indices, removed stray `for (dim)` loop around `IdentifyPhysicalQuantities` and fixed `MetalNum != 1` -> `-1` typo in `ComputeLuminosity`, fixed `GetUnits(..., time)` and MHD subtraction in `GadgetComputeTemperature`, prevented subgrid flux-face `flux_size` from clobbering grid `size` in `SolveHydroEquations`, and eliminated the `new Real[GridRank]` heap-buffer-overflow when `GridRank < 3` in `ComputeAnisotropicCRDiffusion`.

### 2. Commit 3B — `fa9d11eec`: `refactor(grid): centralize EnzoGridContext.h, EnzoScratchPool.h, and deduplicate Grid preambles`
- **Single-threaded per-rank scratch pool ([EnzoScratchPool.h](../src/enzo/EnzoScratchPool.h)) & [AGENTS.md](../AGENTS.md)**: Re-entrant segmented aligned-slab RAII pool (`enzo::ScratchScope`) reusing high-water slab capacities across solver steps and nested `Grid` calls with zero per-step `new[]`/`delete[]` churn and zero pointer invalidation on growth (no OpenMP or `thread_local`), documented as a mandatory rule in `AGENTS.md`.
- **Pre-loop grid contexts ([EnzoGridContext.h](../src/enzo/EnzoGridContext.h) & [Grid_BuildGridContext.C](../src/enzo/Grid_BuildGridContext.C))**: Zero-initialized POD bundles (`HydroFieldIndices`, `MHDFieldIndices`, `SpeciesFieldIndices`, `ColourFieldIndices`, `RTFieldIndices`, `CosmoUnitContext`, `GridPhysicsContext`) with explicit `TimeEvalPolicy` (`AtGridTime`, `AtHalfStep`, `AtCustomTime`), `grackle_a_value()`, `grid::GetGridSize`, `grid::BuildUnitContext`, `grid::BuildPhysicsContext`, `grid::ResolveTotalMetalField`, and `grid::PrepareMHDStrippedTotalEnergy` / `RestoreMHDTotalEnergyAfterCooling`.
- **Deleted 2 redundant clone files**: Folded `src/enzo/hydro_rk/Grid_ReturnOldHydroRKPointers.C` into [Grid_ReturnHydroRKPointers.C](../src/enzo/hydro_rk/Grid_ReturnHydroRKPointers.C) and folded `src/enzo/Grid_GadgetComputeTemperatureDEF.C` into [Grid_GadgetComputeTemperature.C](../src/enzo/Grid_GadgetComputeTemperature.C).
- **Migrated 32+ `Grid_*.C` / `ActiveParticle.C` files**: Eliminated repeated setup preambles and pooled hot per-step scratch buffers across cooling/Grackle/conduction/temperature routines, all 4 shock-finding methods in [Grid_FindShocks.C](../src/enzo/Grid_FindShocks.C) (shared `ShockWorkspace`), [Grid_SolveMHD_Li.C](../src/enzo/Grid_SolveMHD_Li.C), [Grid_MHD_ProlongAllocate.C](../src/enzo/Grid_MHD_ProlongAllocate.C) (12 separate allocations consolidated into 2 contiguous blocks), [Grid_SolveHydroEquations.C](../src/enzo/Grid_SolveHydroEquations.C), [Grid_StarParticleHandler.C](../src/enzo/Grid_StarParticleHandler.C), [Grid_ComputeTimeStep.C](../src/enzo/Grid_ComputeTimeStep.C), CR diffusion/streaming (also fixing the `dx` overflow/leak in `ComputeCRDiffusion` and `ComputeCRStreaming`), photon timesteps, AMR flagging routines, and [ActiveParticle.C](../src/enzo/ActiveParticle.C).
- **New unit test**: Added [test_grid_context_and_scratch.C](../tests/unit/test_grid_context_and_scratch.C) in [tests/CMakeLists.txt](../tests/CMakeLists.txt) testing slab pointer stability, nested scope isolation & high-water reuse, zero-initialization, `max_align_t` alignment, exception unwinding, `TimeEvalPolicy` math, Grackle vs native expansion factors, and POD bundle helpers.

### 3. Phase 3 Validation Results

| Verification Check | Build / Test Scope | Compiler Warnings | Status |
| :--- | :--- | :---: | :---: |
| **Default `Release`** | `-DCMAKE_BUILD_TYPE=Release` (all 7 targets + tests) | **0** | **6/6 CTest Passed** (0.30 s) |
| **Non-PCH `Release`** | `-DENZO_ENABLE_PCH=OFF` | **0** | **6/6 CTest Passed** |
| **32-bit Ints / PIDs** | `-DENZO_INTEGERS=32 -DENZO_PARTICLE_IDS=32` | **0** | **6/6 CTest Passed** |
| **FP32 Baryon / Coord** | `-DENZO_PRECISION=32 -DENZO_PARTICLES=32` | **0** | **6/6 CTest Passed** |
| **FP128 Coordinates** | `-DENZO_PRECISION=64 -DENZO_PARTICLES=128` | **0** | **6/6 CTest Passed** |
| **Non-MPI Build** | `-DENZO_USE_MPI=OFF -DENZO_USE_HYPRE=OFF` | **0** in Phase 3 files (8 pre-existing\*) | **6/6 CTest Passed** |
| **No-Transfer Build** | `-DENZO_TRANSFER=OFF` | **0** (fixed `VelocityUnits` unused warning in `Grid_ComputeTimeStep.C`) | **6/6 CTest Passed** |
| **3A vs 3B Parity** | `sod`, `mhdct`, `mhdrk`, `cr`, `cool`, `shock`, `freefall` | — | **7/7 Bit-Identical** (64 HDF5 + 64 `.hierarchy` files) |
| **Format & Lint** | `./scripts/enzo-lint.sh format-check` (387 files) & `clang-tidy` | — | **Clean (0 findings in new headers/test)** |

---

## Phase 4 — Parameter Writers (`EnzoParamIO.h`), Rank-0 Table Broadcasts (`EnzoTableBroadcast.h`), & Hierarchy/BC Comm (`refactor/dedup-phase4`)

Branched `refactor/dedup-phase4` from `refactor/dedup-phase3` (`fa9d11eec`).

**Net impact (`refactor/dedup-phase3..refactor/dedup-phase4`)**: **40 files changed, +2,853 / −1,915 lines** (including new [EnzoTableBroadcast.h](../src/enzo/EnzoTableBroadcast.h) and [test_table_bcast_and_param_roundtrip.C](../tests/unit/test_table_bcast_and_param_roundtrip.C)).
**Cumulative Phases 0–4 (`style/google-format-lint..refactor/dedup-phase4`)**: **442 files changed, +6,666 / −11,722 lines (−5,056 net lines; 23 dead/duplicate files removed)**.

### 1. Commit 4A — `fb625f455`: `fix(io,mpi): fix multi-rank parameter/table drift, file/heap leaks, and non-MPI warnings`
Isolated all discovered multi-rank, file/heap-leak, uninitialized-read, and non-MPI warning bugs before structural deduplication:
- **[ReadParameterFile.C](../src/enzo/ReadParameterFile.C)**: Moved `UseGasDrag = 0` outside `if (MyProcessorNumber == ROOT_PROCESSOR)` so all MPI ranks normalize parameters identically when `HydroMethod != MHD_RK`; removed dead `ReadListOfFloats`/`ReadListOfInts` prototypes.
- **[ReadMetalCoolingRates.C](../src/enzo/ReadMetalCoolingRates.C) & [ReadRadiativeTransferSpectrumTable.C](../src/enzo/ReadRadiativeTransferSpectrumTable.C)**: Gated `metal_cool_rates.out` and `spectrum_table.out` writes to `MyProcessorNumber == ROOT_PROCESSOR`.
- **[ActiveParticle_RadiationParticle.C](../src/enzo/ActiveParticle_RadiationParticle.C)**: Fixed `NUMPARAMS` (`4` -> `5`), opened `RadiationSourcesFileName` once instead of re-opening on every source without `fclose`, advanced `cnode`/`i` per parsed line, and freed the entire `Root` list on open failure.
- **[ExternalBoundary_SetGalaxySimulationBoundary.C](../src/enzo/ExternalBoundary_SetGalaxySimulationBoundary.C)**: Fixed the `ICMVelocity{X,Y,Z}Table[0/1/2]` -> `[f_index]` indexing bug (which read uninitialized memory/overflowed on `f_index == 0`) and guarded `f_index < ICMTableSize`.
- **[ActiveParticle_GalaxyParticle.C](../src/enzo/ActiveParticle_GalaxyParticle.C), [mbh_maker.C](../src/enzo/mbh_maker.C), & [Grid_PoissonSolver.C](../src/enzo/Grid_PoissonSolver.C)**: Fixed missing `fclose` leaks on normal/early-return paths and missing `delete[] divB_p` on the early `monopoleDensity < PoissonDivergenceCleaningThreshold` return.
- **[Grid_ComputeXrayEmissivity.C](../src/enzo/Grid_ComputeXrayEmissivity.C), [Grid_ComputeElementalDensity.C](../src/enzo/Grid_ComputeElementalDensity.C), & [RebuildHierarchy.C](../src/enzo/RebuildHierarchy.C)**: Added missing `fclose` and per-call `ScratchScope` `TotalEmissivity` band integration (fixing stale cached redshift/band sums); separated dynamic `Type == 6` state from static 1D interleaved `{logT, logFrac}` tables (fixing `NULL` `TableDensity`/`TableTemperature` dereferences for `Type < 6` and upper-boundary clamping); zero-initialized `NumberOfCells[MAX_DEPTH_OF_HIERARCHY]`.
- **Eliminated all 8 pre-existing `ENZO_USE_MPI=OFF` warnings**: Scoped MPI-only locals inside `#ifdef USE_MPI` in [gFLDProblem_lsetup.C](../src/enzo/gFLDProblem_lsetup.C), [gFLDProblem_Evolve.C](../src/enzo/gFLDProblem_Evolve.C), and [Grid_SetSubgridMarkerFromParent.C](../src/enzo/Grid_SetSubgridMarkerFromParent.C).

### 2. Commit 4B — `e5f55d867`: `refactor(io,comm): centralize EnzoTableBroadcast.h, EnzoParamIO writers, and O(N) hierarchy/BC paths`
- **Rank-0 table broadcast utility ([EnzoTableBroadcast.h](../src/enzo/EnzoTableBroadcast.h) & [EnzoTraits.h](../src/include/EnzoTraits.h))**: Pure-core `enzo::bcast_value`, `bcast_array`, `bcast_alloc_array`, `bcast_vector`, `bcast_string`, `file_exists_rank0_bcast`, deadlock-safe `read_text_file_rank0_bcast`, and `enzo::MemoryLineReader` (`getline`, `rewind`, `skip_comment_lines`, `scan_tokens`, `scan_param_line`), plus portable `long`/`unsigned long` support in `enzo::mpi_type<T>()`.
- **Migrated all 17 external HDF5/ASCII table readers**:
  - Collective direct rank-0 read + broadcast: [InitializeCloudyCooling.C](../src/enzo/InitializeCloudyCooling.C), [ParticleSplitter.C](../src/enzo/ParticleSplitter.C), [InitializeEquilibriumCoolData.C](../src/enzo/InitializeEquilibriumCoolData.C), [ReadMetalCoolingRates.C](../src/enzo/ReadMetalCoolingRates.C), [ReadMetalCoolingRatios.C](../src/enzo/ReadMetalCoolingRatios.C), [GadgetReadIonizeParams.C](../src/enzo/GadgetReadIonizeParams.C), [InitializeHM12Photorates.C](../src/enzo/InitializeHM12Photorates.C), [InitializeLymanWernerTable.C](../src/enzo/InitializeLymanWernerTable.C), [ReadRadiativeTransferSpectrumTable.C](../src/enzo/ReadRadiativeTransferSpectrumTable.C), [ReadEvolveRefineFile.C](../src/enzo/ReadEvolveRefineFile.C) (also deduplicating the 8-column `MustRefineRegion`/`CoolingRefineRegion` parser), [ActiveParticle_RadiationParticle.C](../src/enzo/ActiveParticle_RadiationParticle.C), [ProjectToPlane.C](../src/enzo/ProjectToPlane.C), and [ProjectToPlane2.C](../src/enzo/ProjectToPlane2.C).
  - Collective preload + cached in-memory lookup (zero per-grid `MPI_Bcast` deadlock risk and zero per-grid `fopen` churn): [ActiveParticle_GalaxyParticle.C](../src/enzo/ActiveParticle_GalaxyParticle.C) (`BeforeEvolveLevel` per-cycle preload), [mbh_maker.C](../src/enzo/mbh_maker.C), [ExternalBoundary_SetGalaxySimulationBoundary.C](../src/enzo/ExternalBoundary_SetGalaxySimulationBoundary.C), [Grid_ComputeXrayEmissivity.C](../src/enzo/Grid_ComputeXrayEmissivity.C), and [Grid_ComputeElementalDensity.C](../src/enzo/Grid_ComputeElementalDensity.C) (canonical prototypes in [Grid.h](../src/enzo/Grid.h) and [ExternalBoundary.h](../src/enzo/ExternalBoundary.h)).
- **Type-safe parameter writers ([EnzoParamIO.h](../src/include/EnzoParamIO.h))**: Added `write_param_if_set`, `write_param_array`, `write_param_multi`, `write_param_indexed`, `write_param_indexed_full`, and `write_param_indexed_array` with precision-aware float formatting (`{:.7g}` / `{:.14g}` / `{:.21g}`) and `char[N]`-safe `const char *` overloads; migrated [WriteParameterFile.C](../src/enzo/WriteParameterFile.C) (all 650 parameter keys verified in exact 1-to-1 order), [CosmologyWriteParameters.C](../src/enzo/CosmologyWriteParameters.C), [WriteUnits.C](../src/enzo/WriteUnits.C), [RadiativeTransferWriteParameters.C](../src/enzo/RadiativeTransferWriteParameters.C), and [GrackleWriteParameters.C](../src/enzo/GrackleWriteParameters.C).
- **Coalesced boundary syncs & $O(N)$ hierarchy traversal**: Pooled `divB_p` via `enzo::ScratchScope` and added `cleaned_out` reporting in [Grid_PoissonSolver.C](../src/enzo/Grid_PoissonSolver.C) so [EvolveLevel.C](../src/enzo/EvolveLevel.C) and `src/enzo/hydro_rk/EvolveLevel_RK2.C` skip the redundant second `SetBoundaryConditions` call whenever no grid cleaned; replaced 4.8 MB of `MAX_NUMBER_OF_SUBGRIDS` stack arrays, dead pre-share zeroing, and both $O(N^2)$ loops in [RebuildHierarchy.C](../src/enzo/RebuildHierarchy.C) with exact-order $O(N)$ `ScratchScope`-backed traversals.
- **New 1-rank & 2-rank MPI unit tests**: Added [test_table_bcast_and_param_roundtrip.C](../tests/unit/test_table_bcast_and_param_roundtrip.C) registered in [tests/CMakeLists.txt](../tests/CMakeLists.txt) (both 1-rank and 2-rank `mpirun --bind-to none -np 2`).

### 3. Phase 4 Validation Results

| Verification Check | Build / Test Scope | Compiler Warnings | Status |
| :--- | :--- | :---: | :---: |
| **Default `Release`** | `-DCMAKE_BUILD_TYPE=Release` (all 7 targets + tests) | **0** | **8/8 CTest Passed** (incl. 2-rank MPI) |
| **Non-PCH `Release`** | `-DENZO_ENABLE_PCH=OFF` | **0** | **8/8 CTest Passed** |
| **32-bit Ints / PIDs** | `-DENZO_INTEGERS=32 -DENZO_PARTICLE_IDS=32` | **0** | **8/8 CTest Passed** |
| **FP32 Baryon / Coord** | `-DENZO_PRECISION=32 -DENZO_PARTICLES=32` | **0** | **8/8 CTest Passed** |
| **FP128 Coordinates** | `-DENZO_PRECISION=64 -DENZO_PARTICLES=128` | **0** | **8/8 CTest Passed** |
| **Non-MPI Build** | `-DENZO_USE_MPI=OFF -DENZO_USE_HYPRE=OFF` | **0** (0 across entire codebase!) | **7/7 CTest Passed** |
| **No-Transfer Build** | `-DENZO_TRANSFER=OFF` | **0** | **8/8 CTest Passed** |
| **4A vs 4B Parity** | `sod` (1r/2r), `mhdct` (1r), `mhdrk` (1r/2r), `cool` (1r/2r), `shock` (1r) | — | **8/8 Bit-Identical** (75 HDF5 + 58 `.hierarchy` files) |
| **Restart Round-Trip** | `SodShockTubeAMR` `-r DD0001/data0001` (`cycle 60 -> 73`) | — | **Passed** |
| **Format & Lint** | `./scripts/enzo-lint.sh format-check` (409 files) & `clang-tidy` | — | **Clean (0 findings in new header/test)** |

---

## Phase 5: Directional Sweeps, `EvolveLevel` Euler/RK Unification, & Multi-Path Solvers (`AGENTS.md` §3.1)

Executed on branch `refactor/dedup-phase5` (branched from `refactor/dedup-phase4` `e5f55d867`) inside the isolated worktree. Total diff across 4 commits: **83 files changed, +4,450 / −11,544 lines (net −7,094 lines)**, **32 redundant `.C`/`.F` files deleted**, `#ifdef ECUDA` / `*.cu` paths preserved untouched, and `Grid_ClusterSMBHFeedback.C` 3-way `jet_dim` deduplication deferred to Phase 6 alongside the other feedback modules.

### 1. Commit 5A — `c4362547d`: `fix(hydro,mhd,fld): fix copy-paste directional sweep, source-term, line-wrapper, and FLD bugs`
- **Hydro/MHD-RK sweeps & stages**: Fixed Cylindrical Z-sweep `NEQ_HYDRO` -> `NEQ_MHD` in `Grid_MHD3D.C`, `HydroSweepX.C` `ENZO_FAIL` -> `return FAIL;` + buffer cleanup on failure across all 6 sweep files, stray unconditional `return FAIL;` after successful fallback in `Grid_{RungeKutta2,MHDRK2}_2ndStep.C`, and missing `#ifdef TRANSFER AddRadiationPressureAcceleration()` in stage-2 midpoint gravity in [EvolveLevel.C](../src/enzo/EvolveLevel.C).
- **Source terms & Riemann solvers**: Fixed `GridRank > 2` guard for `CellWidth[2][0]` in [Grid_SourceTerms.C](../src/enzo/hydro_rk/Grid_SourceTerms.C), `BaryonField[GENum]` in [Grid_MHDSourceTerms.C](../src/enzo/hydro_rk/Grid_MHDSourceTerms.C), ShearingBox `CellLeftEdge[1][j]`/`[2][k]` indexing in both, `Bx_old * Bx_old` in [Grid_UpdateMHDPrim.C](../src/enzo/hydro_rk/Grid_UpdateMHDPrim.C), `NEQ - idual` sizing across MHD line wrappers, and `CRModel` / `Fr[iEint]` fixes in [Riemann_HLL_MHD.C](../src/enzo/hydro_rk/Riemann_HLL_MHD.C) & [Riemann_HLLD_MHD.C](../src/enzo/hydro_rk/Riemann_HLLD_MHD.C).
- **MHD-CT, ZEUS, Jet, & FLD**: Fixed Z-sweep `diffusion_line` bound in [Grid_SolveMHD_Li.C](../src/enzo/Grid_SolveMHD_Li.C), negative precession period guards in [Grid_ClusterSMBHFeedback.C](../src/enzo/Grid_ClusterSMBHFeedback.C), ZEUS transport diagnostic OOB indices, and `dtfac[3]` OOB bound in [gFLDProblem_ComputeTimeStep.C](../src/enzo/gFLDProblem_ComputeTimeStep.C).

### 2. Commit 5B — `47b7e9752`: `refactor(evolve,hydro_rk): unify EvolveLevel Euler/RK stage loop, sweeps, 3D/RK2 stages, and line templates`
- **Unified `EvolveLevel` Euler/RK timestepping**: Deleted dead 680-line `hydro_rk/EvolveLevel_RK2.C`; refactored [EvolveLevel.C](../src/enzo/EvolveLevel.C) into a single `num_hydro_stages = IsRungeKuttaHydro(HydroMethod) ? 2 : 1` stage loop sharing `InvokePrepareDensityField`, `InvokeSetAccelerationBoundary`, `ComputeGridAccelerations`, and `AdvanceGridHydroStage`; shared `SubgridFluxes` allocation and max-density diagnostics in [EnzoHydroStageCommon.h](../src/enzo/EnzoHydroStageCommon.h) across [Grid_SolveHydroEquations.C](../src/enzo/Grid_SolveHydroEquations.C) and RK2 stages.
- **Unified `hydro_rk` architecture**: Created [EnzoDirectionalAxis.h](../src/enzo/EnzoDirectionalAxis.h), [HydroMHDSweep.h](../src/enzo/hydro_rk/HydroMHDSweep.h), [HydroMHDRK2Common.h](../src/enzo/hydro_rk/HydroMHDRK2Common.h), [HydroMHDLineTemplates.h](../src/enzo/hydro_rk/HydroMHDLineTemplates.h), and [HydroMHDRiemannCommon.h](../src/enzo/hydro_rk/HydroMHDRiemannCommon.h) (all temporary buffers pooled via `enzo::ScratchScope`), deleting **21 redundant files** (`EvolveLevel_RK2.C`, `{Hydro,MHD}Sweep{X,Y,Z}.C`, `Grid_SaveMHDSubgridFluxes.C`, `Grid_MHD3D.C`, `MHDLine.C`, and 11 `{HLL,HLLC,HLLD,LLF}_{PLM,PPM,Zero}[_MHD].C` wrappers).

### 3. Commit 5C — `2d045c952`: `refactor(ppm,zeus,mhdct): unify EulerSweep, flux_hll/hllc, ZEUS transport/viscosity, and MHD_Li sweeps`
- **PPM-DE & Fortran HLL/HLLC**: Unified `Grid_{x,y,z}EulerSweep.C` into [Grid_EulerSweep.C](../src/enzo/Grid_EulerSweep.C) (`EulerSweepImpl<Axis>` + `ScratchScope` for all 35 slice buffers) and `Pressure` in [Grid_SolvePPM_DE.C](../src/enzo/Grid_SolvePPM_DE.C); unified `flux_hllc.F` into [flux_hll.F](../src/enzo/flux_hll.F) (`recursive subroutine flux_hll_common`).
- **ZEUS & MHD-CT**: Deleted unreferenced `Zeus_{x,y,z}Transport_FDM.C`, unified `Zeus_{x,y,z}Transport.C` into [ZeusTransport.C](../src/enzo/ZeusTransport.C) (`ZeusTransportDirection<Axis>` + `ScratchScope`), unified `vanlr{1,2,3}_{zc,fc}` in [ZeusUtilities.C](../src/enzo/ZeusUtilities.C), collapsed 3× artificial-viscosity loops in [ZeusSource.C](../src/enzo/ZeusSource.C), migrated `p, v, w` to `ScratchScope` in [Grid_ZeusSolver.C](../src/enzo/Grid_ZeusSolver.C), and collapsed the 3× X/Y/Z sweeps in [Grid_SolveMHD_Li.C](../src/enzo/Grid_SolveMHD_Li.C) (**10 redundant files deleted**).

### 4. Commit 5D — `d0835ceb8`: `refactor(gravity,fld,tests): unify mg_prolong, CGA stencil, ParallelFFT, and FLD helpers with unit tests`
- **Multigrid, CGA, & FFT**: Unified `mg_prolong2.F` into [mg_prolong.F](../src/enzo/mg_prolong.F) (`mg_prolong_common`); unified `multA`/`multA2` via `enzo::axis::apply_strided_laplacian` and migrated solver vectors to `ScratchScope` in [Grid_PoissonSolverCGA.C](../src/enzo/Grid_PoissonSolverCGA.C); factored `RunSliceRealToComplexFFT` and `RunPencilComplexFFT` in [CommunicationParallelFFT.C](../src/enzo/CommunicationParallelFFT.C).
- **FLD unification**: Created [EnzoFLDCommon.h](../src/enzo/EnzoFLDCommon.h) (pure-core cross sections, spectra, and composite Simpson's radiation integrals + `#if defined(TRANSFER)` boundary setup and `enzo::mpi_type<Real>()` timestep norm reduction) and migrated all 10 `gFLDProblem_*` and `gFLDSplit_*` counterparts.
- **New unit test**: Added [test_directional_sweeps_and_mg.C](../tests/unit/test_directional_sweeps_and_mg.C) (compiling `mg_prolong.F` via [tests/CMakeLists.txt](../tests/CMakeLists.txt)) covering cyclic permutation & 3D rotational invariance, strided Laplacian exactness (`step=1,2`), Fortran `mg_prolong`/`mg_prolong2` 1D/2D/3D linear exactness, and pure-core FLD physics.

### 5. Phase 5 Validation Results

| Verification Check | Build / Test Scope | Compiler Warnings | Status |
| :--- | :--- | :---: | :---: |
| **Default `Release`** | `-DCMAKE_BUILD_TYPE=Release` (all 7 targets + tests) | **0** | **9/9 CTest Passed** |
| **Non-PCH `Release`** | `-DENZO_ENABLE_PCH=OFF` | **0** | **9/9 CTest Passed** |
| **32-bit Ints / PIDs** | `-DENZO_INTEGERS=32 -DENZO_PARTICLE_IDS=32` | **0** | **9/9 CTest Passed** |
| **FP32 Baryon / Coord** | `-DENZO_PRECISION=32 -DENZO_PARTICLES=32` | **0** | **9/9 CTest Passed** |
| **FP128 Coordinates** | `-DENZO_PRECISION=64 -DENZO_PARTICLES=128` | **0** | **9/9 CTest Passed** |
| **Non-MPI Build** | `-DENZO_USE_MPI=OFF -DENZO_USE_HYPRE=OFF` | **0** | **8/8 CTest Passed** |
| **No-Transfer Build** | `-DENZO_TRANSFER=OFF` | **0** | **9/9 CTest Passed** |
| **5A vs 5D Parity** | 11 cases / 16 runs (`hdrk`, `mhdrk`, `ppm` TwoShock/HLL/HLLC, `zeus`, `mhdct` on 1r & 2r) | — | **16/16 Bit-Identical** (51 HDF5 + 38 `.hierarchy` files) |
| **Format & Lint** | `./scripts/enzo-lint.sh format-check --base style/google-format-lint` (438 C++ + 6 Fortran) & `clang-tidy` | — | **Clean (0 findings on new Phase 5 headers & test)** |

---

## Phase 6: Subgrid Star Makers, Feedback, `Star` Descriptors, & `ActiveParticleType` Base Helpers (`AGENTS.md` §3.6 + Deferred `Grid_ClusterSMBHFeedback.C`)

Executed on branch `refactor/dedup-phase6` (branched from `refactor/dedup-phase5` `d0835ceb8`) inside the isolated worktree. Total diff across 4 commits: **59 files changed, +3,136 / −4,811 lines (net −1,675 lines)**, `star_maker9.C` deleted and unified into `star_maker8.C`, large temporary buffers migrated to `enzo::ScratchScope`, and static-archive ActiveParticle registration anchored explicitly.

### 1. Commit 6A — `8260c151e`: `fix(subgrid,star,ap): fix subgrid star-maker, feedback, Star, and ActiveParticle bugs`
- **Subgrid & feedback bug fixes**: Fixed missing bounds/guards, uninitialized locals, and copy-paste discrepancies across Fortran star makers/feedback (including the 2018 `/GravConst*dtot` $\to$ `/GravConst/dtot` dynamical-time bug in [pop3_maker.F](../src/enzo/pop3_maker.F) and the ZEUS `vp`/`wp` $x$-staggering copy-paste bug in [pop3_maker.F](../src/enzo/pop3_maker.F) and [cluster_maker.F](../src/enzo/cluster_maker.F)), sink accretion, spherical feedback, `Star` helpers, and `ActiveParticle` subclasses prior to refactoring so all subsequent deduplication commits (`6B`–`6D`) are pure behavior-preserving refactors verified against 6A baselines.
- **Static-archive ActiveParticle registration**: Added `EnsureBuiltinActiveParticlesRegistered()` in [ActiveParticle.C](../src/enzo/ActiveParticle.C) invoking `RegisterActiveParticle_<Name>()` across all 9 `ActiveParticle_*.C` files so `libenzo_lib.a` never drops self-registering particle plugins at link time.

### 2. Commit 6B — `13041547f`: `refactor(star_maker): extract shared Cen-Ostriker checks, ejecta integral, and distributed feedback into star_maker_common.F90`
- Created [star_maker_common.F90](../src/enzo/star_maker_common.F90) (registered in [sources.cmake](../src/enzo/sources.cmake)): `sm_vel_div`, `sm_hopkins_selfbound`, `sm_tdyn_and_jeans`, `sm_star_fraction_threshold`, `sm_populate_new_star`, `sm_avg_neighbor_vel`, `sf_cen_ostriker_mform`, `sf_locate_host_cell`, `sf_clamp_dist_center`, `sf_deposit_momentum_and_te`, `sf_deposit_cell_feedback`, `sf_deposit_dist_cell`, and `sf_deposit_distributed_feedback`.
- Refactored `star_maker1.F`, `star_maker2.F`, `star_maker3.F`, `star_maker3mom.F`, `star_maker4.F`, `star_maker7.F`, `star_maker10.F`, `star_feedback_pn_snia.F`, [pop3_maker.F](../src/enzo/pop3_maker.F) (`pop3_maker` + `pop3_feedback`), and [cluster_maker.F](../src/enzo/cluster_maker.F) (**12 files, +793 / −1,738, net −945 lines**).

### 3. Commit 6C — `446d7104b`: `refactor(subgrid): unify star_maker8/9, Bondi-Hoyle accretion, and spherical/jet feedback kernels`
- Created [EnzoSubgridKernels.h](../src/enzo/EnzoSubgridKernels.h) & [EnzoSubgridKernels.C](../src/enzo/EnzoSubgridKernels.C): `BondiLambdaC`, `ComputeBondiHoyleRadius`, `ComputeBondiHoyleAccretionRate`, `ComputeEddingtonAccretionRateCGS`, `AccumulateGaussianAccretionSphere`, `kFeedbackSphereDilution`, `SphericalTanhRamp`, `SpeciesIndices`, `ScaleMultiSpeciesAtCell`, `SupercellJetEdge`, `CollectSupercellJetEdges`, `ClusterSMBHJetAxes`, `GetClusterSMBHJetAxes`, `ExtractCellCenteredGasVelocity`, and `ComputeGridCellVolume`.
- Unified `star_maker9.C` (`git rm`) into [star_maker8.C](../src/enzo/star_maker8.C) (`star_maker8_impl(..., bool big_star_mode)` + `ScratchScope`), refactored accretion/feedback in `Grid_AccreteOntoAccretingParticle.C`, `Grid_CalculateSmartStarAccretionRate.C`, `Grid_AccreteOntoSmartStarParticle.C`, `Grid_RemoveMassFromGrid.C`, `DetermineSEDParameters.C`, `Grid_AddFeedbackSphere.C`, `Grid_ApplySmartStarParticleFeedback.C`, `Grid_SubtractAccretedMassFromSphere.C`, and collapsed the 3× `jet_dim` branches + `ScratchScope` in deferred [Grid_ClusterSMBHFeedback.C](../src/enzo/Grid_ClusterSMBHFeedback.C) (**14 files, +1,044 / −1,765, net −721 lines**).

### 4. Commit 6D — `8cce3885a`: `refactor(star,ap,tests): centralize StarTypeDescriptors, ActiveParticle base lifecycle helpers, and unit tests`
- Created [StarTypeDescriptors.h](../src/enzo/StarTypeDescriptors.h) (`enzo::star` Type II / PISN mass windows, `ComputePISNHeliumCoreMass`, `ComputePISNEnergyErgs`, `LookupParravanoS49`, `ComputePopIIISchaererRates`) and migrated `Star_SetFeedbackFlag.C`, `Star_HitEndpoint.C`, `Star_CalculateFeedbackParameters.C`, `Star_ComputePhotonRates.C`, `Grid_StarParticleHandler.C`, and `ActiveParticle_SmartStar.C`.
- Shared `grid::CopyDarkMatterFieldForSubgrid` in [Grid_ConvertColorFieldsToFractions.C](../src/enzo/Grid_ConvertColorFieldsToFractions.C), migrated `ActiveParticleType::ConstructData` & `Grid_ActiveParticleHandler.C` buffers to `enzo::ScratchScope`, and added inherited no-op lifecycle hooks + `EnableParticleMassRefinement`, `FinestLevelCellWidth`, `PopulateFromGridParticle`, `InsertGlobalRadiationSource`, `MergeParticlesFOF` (using `ScratchScope`, eliminating C99 VLAs), and `DoubleMergeAndAssignToGrids` in [ActiveParticle.h](../src/enzo/ActiveParticle.h) / [ActiveParticle.C](../src/enzo/ActiveParticle.C), deduplicating all 9 `ActiveParticle_*.{h,C}` subclasses.
- Added [test_subgrid_star_kernels.C](../tests/unit/test_subgrid_star_kernels.C) (registered in [tests/CMakeLists.txt](../tests/CMakeLists.txt) with `FortranCoord` ABI portability across `CONFIG_PFLOAT_16`) covering `star_maker_common.F90` (including `sm_avg_neighbor_vel` PPM & ZEUS $x$/$y$/$z$ staggering), `EnzoSubgridKernels.{h,C}`, and `StarTypeDescriptors.h` (**31 files, +1,102 / −1,200, net −98 lines**).

### 5. Phase 6 Validation Results

| Verification Check | Build / Test Scope | Compiler Warnings | Status |
| :--- | :--- | :---: | :---: |
| **Default `Release`** | `-DCMAKE_BUILD_TYPE=Release` (all 7 targets + tests) | **0** | **10/10 CTest Passed** |
| **Non-PCH `Release`** | `-DENZO_ENABLE_PCH=OFF` | **0** | **10/10 CTest Passed** |
| **32-bit Ints / PIDs** | `-DENZO_INTEGERS=32 -DENZO_PARTICLE_IDS=32` | **0** | **10/10 CTest Passed** |
| **FP32 Baryon / Coord** | `-DENZO_PRECISION=32 -DENZO_PARTICLES=32` | **0** | **10/10 CTest Passed** |
| **FP128 Coordinates** | `-DENZO_PRECISION=64 -DENZO_PARTICLES=128` | **0** | **10/10 CTest Passed** |
| **Non-MPI Build** | `-DENZO_USE_MPI=OFF -DENZO_USE_HYPRE=OFF` | **0** | **9/9 CTest Passed** |
| **No-Transfer Build** | `-DENZO_TRANSFER=OFF` | **0** | **10/10 CTest Passed** |
| **6A vs 6D Parity** | 15 runs (`sm2_sf2_{1,2}r`, `sm3_sf3_{1,2}r`, `sm4_sf4_1r`, `sf3mom_{1,2}r`, `pop3_rad_{1,2}r`, `ap_cen_{1,2}r`, `ap_accrete_1r`, `cluster_smbh_{x,y,z}_1r`) | — | **15/15 0-ULP Bit-Exact** across all initialized datasets & 45 `.hierarchy` files (60 HDF5 files; pre-existing uninitialized `ProblemType=90` `typeia_fraction` heap bytes excluded on `sf3mom_2r`/`pop3_rad_2r`) |
| **Format & Lint** | `./scripts/enzo-lint.sh format-check --base style/google-format-lint` (457 C++ + 2 F90 + 16 F), `fortitude` on `star_maker_common.F90`, `clang-tidy -p nopch` on new C++ files | — | **Clean** (0 format violations, 0 `clang-tidy` findings, 0 unexpected `fortitude` findings beyond repo-wide `MOD002`/`S902`) |

---

## Phase 7 — Problem Initializers, Cosmology / NestedCosmology, 3D Particle Initializers, & HDF5 IC Readers

Implemented on branch `refactor/dedup-phase7` (**150 files changed, +4,881 / −14,784 lines, net −9,903 lines** across 6 commits).

### 1. Commits Landed (`27617f6f5`..`d24c41136`)

- **Commit `7A` (`27617f6f5`) — Initializer Bug Fixes Before Deduplication (44 files, +366 / −504 lines)**:
  - Fixed `FieldType[]` vs `DataLabel[]` index/order drift across problem initializers, `UniformGrid` energy and species initialization bugs, and `RefineAtStart` parent-grid projection order.
- **Commit `7B` (`2e62cacad`) — Core Problem-Init Helpers & Batch 1 (31 files, +853 / −1,719 lines)**:
  - Introduced [EnzoProblemInitHelpers.h](../src/enzo/EnzoProblemInitHelpers.h) and [EnzoProblemInitHelpers.C](../src/enzo/EnzoProblemInitHelpers.C) providing pure-core composable `enzo::init::FieldSchema`, `grid::ApplyFieldSchema`, `RegisterGlobalFieldSchema`, `RunRefineAtStartLoop`, `SetDefaultMinMassForRefinement` / `SetDefaultCosmoMinMassForRefinement`, and `ReadTestProblemChemistryParams` / `WriteTestProblemChemistryParams`.
  - Migrated Batch 1 initializers (`UniformGrid`, `CoolingTest`, `OneZoneFreefallTest`, `HydroShockTubes`, `SodShockTube`, `ShockTube`, `CollapseTest`, `TestGravity`, `SphericalInfall`, `ZeldovichPancake`, `KelvinHelmholtz`, `SedovBlast`, etc.).
- **Commit `7C` (`7706aae69`) — Batch 2 Hydro, MHD, Gravity, Cosmology, & FDM Schemas (61 files, +822 / −2,601 lines)**:
  - Added `FieldSchema::add_fld_rates` and migrated 61 hydro, MHD, gravity, cosmology, and FDM initializer files (removing 22 pre-existing dead `*Num` locals across 4 `Grid_*.C` files).
- **Commit `7D` (`a3d991a11`) — Batch 3 RT/FLD, `hydro_rk`, & Unit Tests (52 files, +1,032 / −2,736 lines)**:
  - Added `BuildPhotonTestFieldSchema`, `BuildRadHydroFLDFieldSchema`, and `HydroRKSchemaOptions` + `BuildHydroRKFieldSchema`; migrated all 12 RT/FLD initializer pairs and all 12 `src/enzo/hydro_rk/` initializer pairs.
  - Added pure-core unit test [test_problem_init_helpers.C](../tests/unit/test_problem_init_helpers.C) (registered in [tests/CMakeLists.txt](../tests/CMakeLists.txt)) testing hydro orders, physics extensions, `MAX_NUMBER_OF_BARYON_FIELDS` clamping, Glover/RT/FLD schemas, and default refinement mass scaling.
- **Commit `7E` (`37976ac55`) — Unified `CosmologySimulation`, `NestedCosmologySimulation`, 3D Particle Initializers, & HDF5 IC Readers (18 files, +2,211 / −7,633 lines, net −5,422 lines)**:
  - **HDF5 IC Readers**: Created [InitsReadFile.h](../src/enzo/InitsReadFile.h) (eliminating 7 duplicate local extern prototype blocks and fixing a stale `char *AttributeName` prototype in `Grid_FDMCollapse.C`), unified [ReadFile.C](../src/enzo/ReadFile.C) and [ReadIntFile.C](../src/enzo/ReadIntFile.C) via a single `enzo::ReadInitsHdf5Field<OutT, FileBufT>` template (fixing the `attr_dsp_id` HDF5 dataspace leak in `ReadIntFile.C`), and deduplicated [ReadAttr.C](../src/enzo/ReadAttr.C) through `ReadAttribute`.
  - **3D Grid Particle Initializers**: Unified [Grid_CosmologyInitializeParticles.C](../src/enzo/Grid_CosmologyInitializeParticles.C) and [Grid_CosmologyReadParticles3D.C](../src/enzo/Grid_CosmologyReadParticles3D.C) via shared `grid::CosmologyReadGridParticlesImpl`, fixing 7+ `tempbuffer`/`int_tempbuffer` heap leaks per grid while preserving exact `/vfact`, displacement, 3D position, `MustRefineParticlesCreateParticles >= 2`, and `#ifdef ICPART_SHIFT8` semantics.
  - **Cosmology & NestedCosmology Initializers**: Created [CosmologySimulationHelpers.h](../src/enzo/CosmologySimulationHelpers.h) and [CosmologySimulationHelpers.C](../src/enzo/CosmologySimulationHelpers.C) (stack-backed `CosmologyGridFileNames` using `"{}.{}"` multi-grid suffixes with zero `new char[]` heap leaks, plus pure-core unit tests in `test_problem_init_helpers.C`), reducing [CosmologySimulationInitialize.C](../src/enzo/CosmologySimulationInitialize.C) and [NestedCosmologySimulationInitialize.C](../src/enzo/NestedCosmologySimulationInitialize.C) to thin wrappers.
  - **Cosmology & NestedCosmology Grid Initializers**: Unified [Grid_CosmologySimulationInitializeGrid.C](../src/enzo/Grid_CosmologySimulationInitializeGrid.C) and [Grid_NestedCosmologySimulationInitializeGrid.C](../src/enzo/Grid_NestedCosmologySimulationInitializeGrid.C) via `grid::CosmologySimulationInitializeGridImpl` and shared `ReadRingParticleSlab` / `ReadUnsortedParticleSlice` HDF5 helpers, fixing the 3x magnetic-energy loop bug in Nested, `GasEnergy` `iGE` field-index clobbering, Ring `H5F_ACC_RDWR` -> `H5F_ACC_RDONLY`, `dset_id == h5_error` checks, and `attr_dsp_id` leak.
- **Commit `7F` (`d24c41136`) — `ENZO_TRANSFER=OFF` & `clang-tidy` Hygiene (3 files, +9 / −3 lines)**:
  - Guarded `RadiationPressure` references in `EnzoProblemInitHelpers.C` with `#ifdef TRANSFER` and cleaned two `clang-tidy` `bugprone-*` diagnostics (`CosmologySimulationHelpers.C`, `Grid_CosmologyInitializeParticles.C`).

### 2. Phase 7 Validation Results

| Verification Check | Build / Test Scope | Compiler Warnings | Status |
| :--- | :--- | :---: | :---: |
| **Default `Release`** | `-DCMAKE_BUILD_TYPE=Release` (all 7 targets + tests) | **0** | **11/11 CTest Passed** |
| **Non-PCH `Release`** | `-DENZO_ENABLE_PCH=OFF` | **0** | **11/11 CTest Passed** |
| **32-bit Ints / PIDs** | `-DENZO_INTEGERS=32 -DENZO_PARTICLE_IDS=32` | **0** | **11/11 CTest Passed** |
| **FP32 Baryon / Coord** | `-DENZO_PRECISION=32 -DENZO_PARTICLES=32` | **0** | **11/11 CTest Passed** |
| **FP128 Coordinates** | `-DENZO_PRECISION=64 -DENZO_PARTICLES=128` | **0** | **11/11 CTest Passed** |
| **Non-MPI Build** | `-DENZO_USE_MPI=OFF -DENZO_USE_HYPRE=OFF` | **0** | **10/10 CTest Passed** |
| **No-Transfer Build** | `-DENZO_TRANSFER=OFF` | **0** | **11/11 CTest Passed** |
| **24-Case Simulation Parity** | 17 general runs (`sod_1r`, `kh_amr_{1,2}r`, `sedov_amr_1r`, `collapse_{1,2}r`, `onezone_ff_1r`, `zeldovich_{1,2}r`, `mhd_metal_ct_1r`, `brio_wu_rk_1r`, `mhd2d_rotor_{1,2}r`, `photon_amr_1r`, `cr_shock_1r`, `fdm_test_1r`, `star_single_1r`) + 7 cosmology/nested/3D-particle runs (`cosmo_serial_1r`, `cosmo_prgio_2r`, `cosmo_ring_2r`, `nested_cosmo_1r`, `nested_cosmo_prgio_2r`, `cosmo_calcpos_2r`, `cosmo_read3d_1r`) | — | **24/24 Passed** (23/24 strictly **0-ULP bit-exact** across every HDF5 dataset, `.hierarchy`, and active parameter dump; `fdm_test_1r` **0-ULP bit-exact** on all 11 deterministic `DD0000` datasets, `.hierarchy`, and active parameters, with bounded sub-cell jitter from `Grid_LightBosonInitialize.C:237` unseeded `rand()` after `uuid/gen_uuid.c` `srandom(getpid()^tv_usec)`) |
| **Format & Static Analysis** | `./scripts/enzo-lint.sh format-check --base style/google-format-lint` (523 C/C++/CUDA + 2 F90 + 16 F), `clang-tidy -p nopch` on new/refactored C++ files | — | **Clean** (0 format violations; 0 non-macro `bugprone-*` diagnostics) |


---

## Phase 8: Integration Test Suite (`run/`) Verification Deduplication

Implemented on branch `refactor/dedup-phase8` (**156 files changed, +4,229 / −18,316 lines, net −14,087 lines** across 6 commits).

### 1. Commits Landed (`ff1bfd6d0`..`c7970411c`)

- **Commit `8A` (`ff1bfd6d0`) — Pre-Existing Test Script Bug Fixes (4 files, +4 / −4 lines)**:
  - Fixed Python `SyntaxError` (`output_data = {(('data', 'mass') : MDM}`) in [test_amr_cosmology.py](../run/CosmologySimulation/amr_cosmology/test_amr_cosmology.py#L119).
  - Fixed undefined `na.array` (`NameError`) in [RotatingCylinder__test_rotating_cylinder.py](../run/Hydro/Hydro-3D/RotatingCylinder/RotatingCylinder__test_rotating_cylinder.py#L22), `self.ps.parameters` (`AttributeError`) in [NohProblem3DAMR__test_noh3damr.py](../run/Hydro/Hydro-3D/NohProblem3DAMR/NohProblem3DAMR__test_noh3damr.py), and deprecated `self.ds.h.all_data()` in [NohProblem2D__test_noh2d.py](../run/Hydro/Hydro-2D/NohProblem2D/NohProblem2D__test_noh2d.py).
- **Commit `8B` (`0bfc859e4`) — Shared `run/enzo_test_utils/` Package, `test_runner.py` Wiring, & Unit Tests (9 files, +2,536 lines)**:
  - Prepended `<repo>/run` to `sys.path` and exported `ENZO_RUN_DIR` in [test_runner.py](../run/test_runner.py#L17-L20) (with `sys.path.append` fallback in every standalone script).
  - Created [loaders.py](../run/enzo_test_utils/loaders.py), [analytical.py](../run/enzo_test_utils/analytical.py) (replacing removed `scipy.integrate.simps` with pure-NumPy `composite_simpson`), [factories.py](../run/enzo_test_utils/factories.py) (preserving exact `nose` function names, `__module__`, and `yt` `AnswerTestingTest` `_type_name`/`_attrs` keys for `gold-standard-v17` cache compatibility), [plotting.py](../run/enzo_test_utils/plotting.py), and [fld.py](../run/enzo_test_utils/fld.py).
  - Added 13-test unit suite [test_enzo_test_utils.py](../run/enzo_test_utils/tests/test_enzo_test_utils.py) and ignored `__pycache__/` in [.gitignore](../.gitignore).
- **Commit `8C` (`e2d63be88`) — Migrate 41 `nose` Answer-Testing Scripts (41 files, +637 / −1,963 lines)**:
  - Migrated duplicated `nose` test scripts across `Cooling/` (4), `Cosmology/` (2), `CosmologySimulation/` (3), `GravitySolver/` (1), `Hydro/Hydro-1D/` (14), `Hydro/Hydro-{2,3}D/` (5), `MHD/{1,2}D/` (9), and `RadiationTransport/` (3) to declarative calls in `enzo_test_utils.factories` (also fixing copy-paste `@requires_outputlog` `.enzo` filename typos in `Toro-2-ShockTubeAMR`, `Toro-3-ShockTube`, and `Toro-4-ShockTube`).
- **Commit `8D` (`dc01fec26`) — Migrate 35 Helper & Plotting Scripts (36 files, +446 / −2,908 lines)**:
  - Migrated `Cooling/*/plot.py` (3), `Cosmology/*/scripts.py` (5), `GravitySolver/BinaryCollapse*/plots.py` (2), all 13 `Hydro/Hydro-1D/{Sod,Toro-*}/make_plots.py`, `Hydro/Hydro-2D/KelvinHelmholtz*/plot.py` (2), `Hydro/Hydro-{2,3}D/NohProblem*/scripts.py` (4), `MHD/1D/MHD_Metal_Advection_*/{tube.py,plot.py}` (4), and `MHD/2D/SedovBlast-MHD-2D-*/scripts.py` (2) to `enzo_test_utils.plotting`.
- **Commit `8E` (`78c0aa8fc`) — Migrate 70 `RadiationTransportFLD/` Check & Plotting Scripts (71 files, +622 / −13,458 lines)**:
  - Collapsed 25 Shapiro-Giroux `sg_*` scripts, 11 Iliev `iliev{1,2}_*` scripts, 17 `rstream{1,3}d_*` scripts (including 9 byte-identical `rstream3d_makeplots.py` files and fixing the `x[i] > 1.0` step-10 copy-paste bug in `RadiationStreamX0/rstream3d_check.py`), 7 Turner-Stone `ts_*` scripts, 5 `rshock{1,3}D_*` scripts, and 5 `CosmologyFLD_RT/movies*.py` scripts onto `enzo_test_utils.fld`.
- **Commit `8F` (`c7970411c`) — Live Integration Polish (2 files, +4 / −3 lines)**:
  - Used `("index", ("x", "y", "z")[axis])` for `ortho_ray` coordinates in `enzo_test_utils.plotting.tube()` (caught by live `MHD_Metal_Advection_Dedner/plot.py` run) and trimmed trailing whitespace in `RotatingCylinder__test_rotating_cylinder.py`.

### 2. Phase 8 Validation Results

| Verification Check | Scope | Result |
| :--- | :--- | :---: |
| **Python Syntax Audit** | All 188 `.py` files in `run/` (`ast.parse`) | **0 `SyntaxError`s** (eliminated 1 pre-existing `SyntaxError` and 30+ `SyntaxWarning`s in migrated files) |
| **`enzo_test_utils` Unit Tests** | `pytest` on `run/enzo_test_utils/tests/test_enzo_test_utils.py` | **13/13 Passed** |
| **`nose` Discovery & Key Parity** | All 44 `*__test_*.py` / `test_*.py` modules imported and compared against pre-refactor AST snapshot | **44/44 Modules, 0 Mismatches** (100% identical function names, `__module__`, class names, `_type_name`, `_attrs`) |
| **Live Enzo Integration Checks** | Real Enzo runs + migrated test/plot execution (`SodShockTube`, `Toro-1-ShockTube`, `Toro-6-ShockTube`, `OneZoneFreefallTest`, `ZeldovichPancake` 1r & 2r MPI, `MHD_Metal_Advection_Dedner`, `MHD2DRotorTest`, `NohProblem2D`, `PhotonTestAMR`, synthetic HDF5 `FLD rstream3d`) | **11/11 Passed** |
| **Format & Diff Hygiene** | `./scripts/enzo-lint.sh format-check --base style/google-format-lint` (523 C/C++/CUDA + 2 F90 + 16 F), `git diff --check refactor/dedup-phase7..HEAD` | **Clean** (0 C/C++/Fortran source files touched in Phase 8; 0 whitespace issues) |

---

## Cumulative Summary (Phases 0–8)

- **Branch Range**: `style/google-format-lint..refactor/dedup-phase8` (`c7970411c`)
- **Total Diff**: **762 files changed, +23,260 insertions, −61,075 deletions (net −37,815 lines removed)**
- **All 9 Planned Phases (Phase 0 through Phase 8) Complete**:
  - 0 compiler warnings (`-O3 -Wall` Release) across all 7 targets and all 7 CMake configurations (`Release`, `nopch`, `i32`, `p32`, `p128`, `nompi`, `notransfer`).
  - All C++ / Fortran CTest unit suites (11/11 MPI, 10/10 non-MPI) and Python `enzo_test_utils` unit tests (13/13) passing.
  - Full `enzo-lint.sh format-check` compliance across 523 C/C++/CUDA + 2 free-form Fortran + 16 fixed-form Fortran files.
