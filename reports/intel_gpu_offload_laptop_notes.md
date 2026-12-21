# Intel GPU Offloading Notes (Laptop Iris Xe & LLVM 23 / oneAPI)

**Date:** 2026-12-21  
**Purpose:** Reference for testing Intel GPU OpenMP offloading locally on this laptop ahead of deployment/tuning on Intel GPU HPC systems (e.g., Data Center GPU Max / Ponte Vecchio on Aurora), particularly for the RK solvers (`src/enzo/rk/`).

---

## Executive Summary

- **Upstream LLVM 23** supports OpenMP GPU offloading to Intel GPUs via `-fopenmp -fopenmp-targets=spirv64-intel` and the Level Zero (`level_zero`) runtime plugin.
- **Arch Linux's packaged LLVM 23** (`clang 23.1.7` / `extra/offload 23.1.7-1`) **does not** ship the Intel SPIR-V device bitcode (`libomptarget-spirv.bc`) or Level Zero plugin—only NVIDIA (`nvptx64`) and AMD (`amdgcn`) offload runtimes are built.
- **Intel oneAPI 2026.0 (`intel-oneapi-toolkit 2026.0.1`) is already installed** on this laptop (`/opt/intel/oneapi/2026.0/bin/{icx,icpx,ifx,sycl-ls}`), and the Linux Intel GPU compute stack (`intel-compute-runtime`, `intel-graphics-compiler`, `level-zero-loader`) is already configured and detects the Iris Xe GPU.
- **Key hardware caveat:** Alder Lake Iris Xe has **no native FP64 (`double`) hardware**. Testing `ENZO_PRECISION=64` / `double` kernels requires enabling Intel's Linux software FP64 emulation (`OverrideDefaultFP64Settings=1` and `IGC_EnableDPEmulation=1`), which is suitable for **functional correctness and porting verification**, not performance benchmarking.

---

## Verified Local Environment

### Hardware & GPU Driver Stack
- **GPU:** `Intel Corporation Alder Lake-UP3 GT2 [Iris Xe Graphics] [8086:46a8]` (Gen12 / Xe-LP, integrated GPU)
- **DRI node:** `/dev/dri/renderD128` present and accessible
- **Installed packages:**
  - `intel-compute-runtime 26.44.40734.8-1` (NEO driver for Level Zero and OpenCL)
  - `intel-graphics-compiler 1:2.43.9-1` (`libigc.so.2`)
  - `level-zero-loader 1.34.0-1` (`libze_loader.so.1`)
  - `spirv-tools 1:1.4.363.0-1`
  - `ocl-icd 2.3.5-1`
- **`clinfo` verification:**
  - Detects `Platform #0: Intel(R) OpenCL Graphics (integrated)` / `Device #0: Intel(R) Iris(R) Xe Graphics` (driver `26.44.40734`).
  - `Double-precision Floating-point support: (n/a)` (no `cl_khr_fp64`).

### Compilers & Offload Runtimes
- **System LLVM/Clang (`clang 23.1.7-1`, `llvm 23.1.7-1`):**
  - `llc --version` confirms `spirv`, `spirv32`, and `spirv64` targets are registered.
  - `clang-23 -fopenmp -fopenmp-targets=spirv64-intel` invokes `SPIRVOpenMPToolChain`, **but fails** because `libomptarget-spirv.bc` is absent.
  - `pacman -Si offload` / `pacman -Fl offload` confirms Arch's `extra/offload 23.1.7-1` only packages `nvptx64-nvidia-cuda` (`libomptarget-nvptx.bc`) and `amdgcn-amd-amdhsa` (`libomptarget-amdgpu.bc`) with optional deps `cuda` and `hsa-rocr` (no `level-zero-loader`, no `libomptarget-spirv.bc`).
  - `flang` is not installed.
- **Intel oneAPI (`intel-oneapi-toolkit 2026.0.1`):**
  - Compilers available at `/opt/intel/oneapi/2026.0/bin/` (and `compiler/2026.0/bin/`): `icx`, `icpx`, `ifx`, and `sycl-ls`.
  - Ships Intel's LLVM-based OpenMP offload runtime (`libomptarget.so`) and Level Zero / OpenCL / SYCL runtime adapters.

---

## Testing Workflows

### Option 1 (Recommended): Intel oneAPI (`icx` / `icpx` / `ifx`)
This matches the standard compiler stack on Intel GPU HPC clusters (e.g., Aurora) and works immediately without building LLVM from source:

```bash
source /opt/intel/oneapi/setvars.sh
sycl-ls   # confirm Level Zero enumerates Iris Xe

# C++ OpenMP offload (portable SPIR-V JIT)
icpx -O3 -fiopenmp -fopenmp-targets=spirv64 kernel.cpp -o kernel

# Fortran OpenMP offload (if needed)
ifx -O3 -fiopenmp -fopenmp-targets=spirv64 kernel.F90 -o kernel
```

### Option 2: Upstream LLVM 23 (`clang-23` + `spirv64-intel`)
If testing pure upstream LLVM 23 portability is specifically required:

1. Install Level Zero headers:
   ```bash
   sudo pacman -S level-zero-headers
   ```
2. Build LLVM 23's `openmp;offload` runtimes from source with:
   ```bash
   cmake -S llvm -B build-llvm23-intel -G Ninja \
     -DCMAKE_BUILD_TYPE=Release \
     -DLLVM_ENABLE_PROJECTS="clang;lld" \
     -DLLVM_ENABLE_RUNTIMES="compiler-rt;openmp;offload" \
     -DLLVM_TARGETS_TO_BUILD="host;SPIRV" \
     -DLIBOMPTARGET_PLUGINS_TO_BUILD="level_zero" \
     -DLIBOMPTARGET_DLOPEN_PLUGINS="level_zero" \
     -DLLVM_RUNTIME_TARGETS="default;spirv64-intel" \
     -DRUNTIMES_spirv64-intel_LLVM_ENABLE_RUNTIMES="openmp"
   ```
3. Compile using:
   ```bash
   clang++ -O3 -fopenmp -fopenmp-targets=spirv64-intel kernel.cpp -o kernel
   ```

> **Note:** Upstream LLVM 23's `spirv64-intel` `DeviceRTL` and `level_zero` plugin are still maturing; advanced OpenMP constructs (complex reductions, USM interop, certain runtime calls) may hit edge cases that already work in Intel oneAPI `icpx`.

---

## Runtime Environment Variables

### Required for FP64 (`double`) Kernels on Iris Xe
Without these, FP64 kernels abort at JIT/runtime on Iris Xe (`double type is not supported on this platform` / `Libomptarget fatal error`):

```bash
export OverrideDefaultFP64Settings=1
export IGC_EnableDPEmulation=1
```

### Device Selection & Verification
```bash
# Force Level Zero GPU backend (default in oneAPI; switch to OPENCL if debugging a Level Zero quirk)
export ONEAPI_DEVICE_SELECTOR="level_zero:gpu"
export LIBOMPTARGET_PLUGIN=LEVEL0

# Verify kernels execute on the GPU (and inspect data mappings/transfers)
export LIBOMPTARGET_INFO=16

# Verbose diagnostics if a kernel fails or falls back to host
export LIBOMPTARGET_DEBUG=1
export ZE_DEBUG=1
```

---

## Caveats: Laptop Iris Xe vs. Intel HPC GPUs (Data Center GPU Max / PVC)

1. **FP64 Emulation vs. Native FP64:**
   - Iris Xe emulates `double` in software via IGC when `IGC_EnableDPEmulation=1` is set.
   - Use Iris Xe for **functional correctness, numerical parity, OpenMP/SPIR-V compilation, and `map(...)` validation** (`ENZO_PRECISION=32` runs natively in hardware; `ENZO_PRECISION=64` runs slowly via emulation).
   - Do **not** draw FP64 performance or kernel-tuning conclusions (register pressure, occupancy, unrolling, vector/subgroup width) from Iris Xe—Ponte Vecchio (Xe-HPC) has native FP64, larger GRFs, HBM2e, and multi-tile architecture.
2. **Integrated (Shared RAM) vs. Discrete (HBM) Memory:**
   - Iris Xe shares system memory with the CPU, masking PCIe/Xe-Link transfer penalties and sometimes masking missing-mapping bugs if USM is used.
   - Always test with explicit `map(to:...)` / `map(from:...)` / `map(tofrom:...)` or explicit device allocations (`omp_target_alloc`) and verify transfers with `LIBOMPTARGET_INFO=16`.
3. **JIT vs. AOT Target Flags:**
   - Use JIT (`-fopenmp-targets=spirv64` or `spirv64-intel`) on the laptop. Reserve AOT flags (e.g., `-Xopenmp-target-backend "-device pvc"`) for actual Ponte Vecchio builds.
4. **Sequential Testing & Memory Hygiene:**
   - Keep GPU test runs sequential on the laptop since the iGPU shares the host's 32 GB RAM ceiling.
