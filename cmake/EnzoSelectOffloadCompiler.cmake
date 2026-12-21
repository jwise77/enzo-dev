# cmake/EnzoSelectOffloadCompiler.cmake
# Pre-project() default compiler selection for ENZO_OMP_OFFLOAD=ON.
# Prefers LLVM/Clang-based OpenMP target toolchains (clang++, amdclang++, icpx,
# Cray CC) and NVIDIA HPC SDK (nvc++) over GCC -foffload whenever the user has
# not explicitly specified CMAKE_C_COMPILER / CMAKE_CXX_COMPILER or CC / CXX.

if (NOT ENZO_OMP_OFFLOAD)
    return()
endif()

# Ergonomic default: -DENZO_OMP_OFFLOAD=ON implies OpenMP unless the user
# explicitly passed -DENZO_USE_OPENMP=OFF.
if (NOT DEFINED ENZO_USE_OPENMP)
    set(ENZO_USE_OPENMP ON CACHE BOOL "Enable OpenMP multithreading")
endif()

# Respect any explicit user compiler selection via CMake args, cache, or env.
if (DEFINED CMAKE_CXX_COMPILER OR DEFINED CMAKE_C_COMPILER
    OR NOT "$ENV{CXX}" STREQUAL "" OR NOT "$ENV{CC}" STREQUAL "")
    return()
endif()

set(_enzo_pre_backend "AUTO")
if (DEFINED ENZO_OMP_TARGET_BACKEND AND NOT "${ENZO_OMP_TARGET_BACKEND}" STREQUAL "")
    string(TOUPPER "${ENZO_OMP_TARGET_BACKEND}" _enzo_pre_backend)
endif()

set(_enzo_pre_arch "")
if (DEFINED ENZO_OMP_TARGET_ARCH)
    set(_enzo_pre_arch "${ENZO_OMP_TARGET_ARCH}")
endif()

# Build prioritized candidate list encoded as "c_bin|cxx_bin|omp_flag|label|is_llvm".
set(_enzo_candidates "")
if (DEFINED ENV{CRAY_ACCEL_TARGET} AND NOT "$ENV{CRAY_ACCEL_TARGET}" STREQUAL "")
    list(APPEND _enzo_candidates "cc|CC|-fopenmp|HPE Cray CCE|1")
endif()

if (_enzo_pre_backend STREQUAL "AMD" OR _enzo_pre_arch MATCHES "^gfx")
    list(APPEND _enzo_candidates
        "amdclang|amdclang++|-fopenmp|AMD ROCm LLVM|1"
        "clang|clang++|-fopenmp|LLVM/Clang|1"
        "clang-23|clang++-23|-fopenmp|LLVM/Clang 23|1"
        "clang-22|clang++-22|-fopenmp|LLVM/Clang 22|1"
        "clang-21|clang++-21|-fopenmp|LLVM/Clang 21|1"
        "clang-20|clang++-20|-fopenmp|LLVM/Clang 20|1"
        "clang-19|clang++-19|-fopenmp|LLVM/Clang 19|1"
        "clang-18|clang++-18|-fopenmp|LLVM/Clang 18|1"
        "gcc|g++|-fopenmp|GNU GCC fallback|0"
    )
elseif (_enzo_pre_backend STREQUAL "INTEL" OR _enzo_pre_arch MATCHES "^spir64")
    list(APPEND _enzo_candidates
        "icx|icpx|-fiopenmp|Intel oneAPI LLVM|1"
        "clang|clang++|-fopenmp|LLVM/Clang|1"
        "gcc|g++|-fopenmp|GNU GCC fallback|0"
    )
else()
    list(APPEND _enzo_candidates
        "clang|clang++|-fopenmp|LLVM/Clang|1"
        "clang-23|clang++-23|-fopenmp|LLVM/Clang 23|1"
        "clang-22|clang++-22|-fopenmp|LLVM/Clang 22|1"
        "clang-21|clang++-21|-fopenmp|LLVM/Clang 21|1"
        "clang-20|clang++-20|-fopenmp|LLVM/Clang 20|1"
        "clang-19|clang++-19|-fopenmp|LLVM/Clang 19|1"
        "clang-18|clang++-18|-fopenmp|LLVM/Clang 18|1"
        "amdclang|amdclang++|-fopenmp|AMD ROCm LLVM|1"
        "icx|icpx|-fiopenmp|Intel oneAPI LLVM|1"
        "nvc|nvc++|-mp|NVIDIA HPC SDK|1"
        "gcc|g++|-fopenmp|GNU GCC fallback|0"
    )
endif()

file(MAKE_DIRECTORY "${CMAKE_BINARY_DIR}/CMakeFiles")
set(_enzo_probe_cpp "${CMAKE_BINARY_DIR}/CMakeFiles/enzo_preproject_omp_probe.cpp")
set(_enzo_probe_bin "${CMAKE_BINARY_DIR}/CMakeFiles/enzo_preproject_omp_probe")
file(WRITE "${_enzo_probe_cpp}"
"#include <omp.h>
int main() {
  int d = omp_get_initial_device();
  void *p = omp_target_alloc(16, d);
  if (!p) return 1;
  omp_target_free(p, d);
  return 0;
}
")

set(_enzo_selected_c "")
set(_enzo_selected_cxx "")
set(_enzo_selected_label "")
set(_enzo_selected_is_llvm "0")
set(_enzo_failed_llvm_cxx "")

foreach(_entry IN LISTS _enzo_candidates)
    string(REPLACE "|" ";" _parts "${_entry}")
    list(GET _parts 0 _c_name)
    list(GET _parts 1 _cxx_name)
    list(GET _parts 2 _omp_flag)
    list(GET _parts 3 _label)
    list(GET _parts 4 _is_llvm)

    unset(_cand_c)
    unset(_cand_cxx)
    set(_cand_hints "")
    if (_cxx_name STREQUAL "icpx")
        set(_cand_hints
            "$ENV{ONEAPI_ROOT}/compiler/latest/bin"
            "/opt/intel/oneapi/compiler/latest/bin"
            "/opt/intel/oneapi/2026.0/bin"
            "/opt/intel/oneapi/2025.0/bin"
            "/opt/intel/oneapi/2024.0/bin")
    endif()
    find_program(_cand_c NAMES "${_c_name}" HINTS ${_cand_hints} NO_CACHE)
    find_program(_cand_cxx NAMES "${_cxx_name}" HINTS ${_cand_hints} NO_CACHE)
    if (NOT _cand_c OR NOT _cand_cxx)
        continue()
    endif()

    # For LLVM/Clang compilers, omp_target_alloc lives in libomptarget.so, which
    # is linked automatically when -fopenmp-targets= is passed (or explicitly via
    # -lomptarget). Resolve Debian/Ubuntu's versioned /usr/lib/llvm-N/lib dir too.
    set(_probe_args "${_omp_flag}")
    if (_is_llvm STREQUAL "1" AND _cxx_name STREQUAL "icpx")
        list(APPEND _probe_args "-fopenmp-targets=spir64")
    elseif (_is_llvm STREQUAL "1" AND _cxx_name MATCHES "clang")
        get_filename_component(_cand_real "${_cand_cxx}" REALPATH)
        get_filename_component(_cand_bindir "${_cand_real}" DIRECTORY)
        get_filename_component(_cand_prefix "${_cand_bindir}" DIRECTORY)
        if (EXISTS "${_cand_prefix}/lib/libomptarget.so")
            list(APPEND _probe_args "-L${_cand_prefix}/lib")
        endif()
        if (_enzo_pre_arch MATCHES "^sm_" OR _enzo_pre_backend STREQUAL "NVIDIA")
            list(APPEND _probe_args "-fopenmp-targets=nvptx64-nvidia-cuda")
            if (_enzo_pre_arch)
                list(APPEND _probe_args "--offload-arch=${_enzo_pre_arch}")
            endif()
            if (EXISTS "${_cand_prefix}/lib/nvptx64-nvidia-cuda/libomptarget-nvptx.bc")
                list(APPEND _probe_args "--libomptarget-nvptx-bc-path=${_cand_prefix}/lib/nvptx64-nvidia-cuda")
            elseif (EXISTS "${_cand_prefix}/lib/libomptarget-nvptx.bc" OR
                    EXISTS "${_cand_prefix}/lib/libomptarget-nvptx-sm_61.bc" OR
                    EXISTS "${_cand_prefix}/lib/libomptarget-nvptx-sm_80.bc")
                list(APPEND _probe_args "--libomptarget-nvptx-bc-path=${_cand_prefix}/lib")
            endif()
        elseif (_enzo_pre_arch MATCHES "^gfx" OR _enzo_pre_backend STREQUAL "AMD")
            list(APPEND _probe_args "-fopenmp-targets=amdgcn-amd-amdhsa")
            if (_enzo_pre_arch)
                list(APPEND _probe_args "--offload-arch=${_enzo_pre_arch}")
            endif()
            if (EXISTS "${_cand_prefix}/lib/libomptarget-amdgpu-gfx90a.bc")
                list(APPEND _probe_args "--libomptarget-amdgpu-bc-path=${_cand_prefix}/lib")
            endif()
        else()
            list(APPEND _probe_args "-lomptarget")
        endif()
    endif()

    execute_process(
        COMMAND "${_cand_cxx}" ${_probe_args} "${_enzo_probe_cpp}" -o "${_enzo_probe_bin}"
        RESULT_VARIABLE _probe_rc
        OUTPUT_QUIET ERROR_QUIET
    )
    file(REMOVE "${_enzo_probe_bin}")

    if (_probe_rc EQUAL 0)
        set(_enzo_selected_c "${_cand_c}")
        set(_enzo_selected_cxx "${_cand_cxx}")
        set(_enzo_selected_label "${_label}")
        set(_enzo_selected_is_llvm "${_is_llvm}")
        break()
    elseif (_is_llvm STREQUAL "1" AND "${_enzo_failed_llvm_cxx}" STREQUAL "")
        set(_enzo_failed_llvm_cxx "${_cand_cxx}")
    endif()
endforeach()

file(REMOVE "${_enzo_probe_cpp}" "${_enzo_probe_bin}")

if (_enzo_selected_cxx)
    set(CMAKE_C_COMPILER "${_enzo_selected_c}" CACHE FILEPATH "C compiler" FORCE)
    set(CMAKE_CXX_COMPILER "${_enzo_selected_cxx}" CACHE FILEPATH "CXX compiler" FORCE)
    set(ENZO_OMP_AUTOSELECTED_COMPILER "${_enzo_selected_label}" CACHE INTERNAL
        "Auto-selected OpenMP offload compiler label")
    if (_enzo_selected_is_llvm STREQUAL "0" AND NOT "${_enzo_failed_llvm_cxx}" STREQUAL "")
        message(WARNING
            "ENZO_OMP_OFFLOAD=ON: Found LLVM '${_enzo_failed_llvm_cxx}' on PATH, but its "
            "OpenMP target runtime (libomptarget) failed to link; falling back to "
            "'${_enzo_selected_cxx}'. Install LLVM openmp/libomptarget for production GPU offloading.")
    else()
        message(STATUS
            "ENZO_OMP_OFFLOAD=ON: Auto-selected default offload toolchain "
            "${_enzo_selected_label} (${_enzo_selected_cxx})")
    endif()
endif()
