# Core Enzo (`src/enzo/`) Parameter Audit Report (Automated Baseline)

## Executive Summary

| Metric | Count |
| :--- | ---: |
| Total unique code parameters (`src/enzo/`) | 1660 |
| — Core / subsystem parameters | 875 |
| — Problem-type initializer parameters | 785 |
| Unique parameter names in `parameters/index.rst` | 1650 |
| Phantom doc names (non-obsolete, absent from code) | 0 |
| Phantom doc names (already marked obsolete) | 13 |
| Duplicate TOC entries in `parameters/index.rst` | 0 |
| Doc entries referencing legacy `make` flags | 0 |

### Breakdown by Code Status

| Scope : Status | Count |
| :--- | ---: |
| `core_or_subsystem:ACTIVE` | 716 |
| `core_or_subsystem:ACTIVE_CONDITIONAL` | 102 |
| `core_or_subsystem:DEPRECATED_OR_ERROR_STUB` | 3 |
| `core_or_subsystem:DEPRECATED_TRACKED` | 47 |
| `core_or_subsystem:LEGACY_ALIAS` | 3 |
| `core_or_subsystem:OUTPUT_OR_METADATA_ONLY` | 4 |
| `problem_type:ACTIVE` | 706 |
| `problem_type:ACTIVE_CONDITIONAL` | 78 |
| `problem_type:LEGACY_ALIAS` | 1 |

## 1. Suspected Dead / Unused / Write-Only Core Parameters (0)

| Parameter | Status | Target(s) | Read Site(s) | Write Site(s) | In Docs | In `run/*.enzo` |
| :--- | :--- | :--- | :--- | :--- | :--- | ---: |

## 2. Suspected Dead / Unused Problem-Type Parameters (0)

| Parameter | Status | Target(s) | Read Site(s) | Outfptr Only | In Docs | In `run/*.enzo` |
| :--- | :--- | :--- | :--- | :--- | :--- | ---: |

## 3. Core Parameters Read but Not Written in `Write*Parameters.C` (7)

| Parameter | Status | Target(s) | Read Site | Active Uses | In Docs |
| :--- | :--- | :--- | :--- | ---: | :--- |
| `AngularVelocity` | `ACTIVE` | `legacy_angular_velocity`, `CloudAngularVelocity` | `ReadParameterFile.C:1053` | 15 | `DOCUMENTED_IN_PARAM_LIST` |
| `EtaCenter` | `ACTIVE` | `DensityCenter0`, `DensityCenter1` | `RHIonizationSteepInitialize.C:86` | 72 | `DOCUMENTED_IN_PARAM_LIST` |
| `Initialdt` | `ACTIVE` | `Initialdt` | `ReadParameterFile.C:125` | 41 | `DOCUMENTED_IN_PARAM_LIST` |
| `RadHydroChemistry` | `ACTIVE` | `RadHydroChemistry`, `Nchem` | `CosmoIonizationInitialize.C:76` | 348 | `DOCUMENTED_IN_PARAM_LIST` |
| `RadHydroHFraction` | `ACTIVE` | `RadHydroHydrogenMassFraction`, `HFrac` | `CosmoIonizationInitialize.C:80` | 142 | `DOCUMENTED_IN_PARAM_LIST` |
| `RadHydroModel` | `ACTIVE` | `RadHydroModel`, `Model` | `RadHydroConstTestInitialize.C:85` | 214 | `DOCUMENTED_IN_PARAM_LIST` |
| `TracerParticlesAddToRestart` | `ACTIVE` | `TracerParticlesAddToRestart` | `ReadParameterFile.C:1300` | 1 | `DOCUMENTED_IN_PARAM_LIST` |

## 4. Undocumented Active Core / Subsystem Parameters (0)

| Parameter | Code Status | Doc Status | Read Site | Default | Guard(s) |
| :--- | :--- | :--- | :--- | :--- | :--- |

## 5. Undocumented Active Problem-Type Parameters (0)


## 6. Phantom Non-Obsolete Entries in `parameters/index.rst` (0)

| Parameter | Tag(s) | Line(s) | Section | In `run/*.enzo` |
| :--- | :--- | :--- | :--- | ---: |

## 7. Documentation Hygiene Issues

- **Duplicate TOC entries (0)**:
- **Entries mentioning legacy `make` flags (0)**:

## 8. Unrecognized Parameter Keys in `run/**/*.enzo` (0)

