# cmake/EnzoOpenMPOffload.cmake
# Portable OpenMP 5.1/5.2 GPU target offloading toolchain configuration

include(CheckCXXSourceCompiles)

string(TOUPPER "${ENZO_OMP_TARGET_BACKEND}" _enzo_omp_backend_req)
set(_enzo_valid_backends AUTO NVIDIA AMD INTEL HOST_FALLBACK)
if (NOT _enzo_omp_backend_req IN_LIST _enzo_valid_backends)
    message(FATAL_ERROR
        "Invalid ENZO_OMP_TARGET_BACKEND='${ENZO_OMP_TARGET_BACKEND}'. "
        "Must be one of: AUTO, NVIDIA, AMD, INTEL, HOST_FALLBACK.")
endif()

function(_enzo_compute_offload_flags backend out_cxx_flags out_link_flags)
    set(_cxx "")
    set(_lnk "")

    if (backend STREQUAL "HOST_FALLBACK")
        # Uses standard host OpenMP 5.1+ target runtime (e.g., libgomp / host plugin)
    elseif (CMAKE_CXX_COMPILER_ID STREQUAL "Clang")
        # Auto-discover Debian/Ubuntu versioned LLVM lib dir (/usr/lib/llvm-N/lib)
        # where libomptarget-*.bc and libomptarget.so live outside Clang's resource dir.
        get_filename_component(_clang_real "${CMAKE_CXX_COMPILER}" REALPATH)
        get_filename_component(_clang_bindir "${_clang_real}" DIRECTORY)
        get_filename_component(_clang_prefix "${_clang_bindir}" DIRECTORY)
        set(_clang_omptarget_libdir "")
        if (EXISTS "${_clang_prefix}/lib/libomptarget.so")
            set(_clang_omptarget_libdir "${_clang_prefix}/lib")
        endif()

        if (backend STREQUAL "NVIDIA")
            list(APPEND _cxx "-fopenmp-targets=nvptx64-nvidia-cuda" "-fopenmp-target-fast")
            list(APPEND _lnk "-fopenmp" "-fopenmp-targets=nvptx64-nvidia-cuda")
            if (ENZO_OMP_TARGET_ARCH)
                list(APPEND _cxx "--offload-arch=${ENZO_OMP_TARGET_ARCH}")
                list(APPEND _lnk "--offload-arch=${ENZO_OMP_TARGET_ARCH}")
            endif()
            if (_clang_omptarget_libdir)
                file(GLOB _nvptx_bc
                     "${_clang_omptarget_libdir}/libomptarget-nvptx-*.bc"
                     "${_clang_omptarget_libdir}/libomptarget-nvptx.bc"
                     "${_clang_omptarget_libdir}/nvptx64-nvidia-cuda/libomptarget-nvptx.bc")
                if (_nvptx_bc)
                    list(GET _nvptx_bc 0 _nvptx_bc_first)
                    get_filename_component(_nvptx_bc_dir "${_nvptx_bc_first}" DIRECTORY)
                    list(APPEND _cxx "--libomptarget-nvptx-bc-path=${_nvptx_bc_dir}")
                    list(APPEND _lnk "--libomptarget-nvptx-bc-path=${_nvptx_bc_dir}"
                                     "-L${_clang_omptarget_libdir}")
                endif()
            endif()
        elseif (backend STREQUAL "AMD")
            list(APPEND _cxx "-fopenmp-targets=amdgcn-amd-amdhsa")
            list(APPEND _lnk "-fopenmp" "-fopenmp-targets=amdgcn-amd-amdhsa")
            if (ENZO_OMP_TARGET_ARCH)
                list(APPEND _cxx "--offload-arch=${ENZO_OMP_TARGET_ARCH}")
                list(APPEND _lnk "--offload-arch=${ENZO_OMP_TARGET_ARCH}")
            endif()
            if (_clang_omptarget_libdir)
                file(GLOB _amdgpu_bc "${_clang_omptarget_libdir}/libomptarget-amdgpu-*.bc")
                if (_amdgpu_bc)
                    list(APPEND _cxx "--libomptarget-amdgpu-bc-path=${_clang_omptarget_libdir}")
                    list(APPEND _lnk "--libomptarget-amdgpu-bc-path=${_clang_omptarget_libdir}"
                                     "-L${_clang_omptarget_libdir}")
                endif()
            endif()
        elseif (backend STREQUAL "INTEL")
            list(APPEND _cxx "-fopenmp-targets=spir64")
            list(APPEND _lnk "-fopenmp" "-fopenmp-targets=spir64")
        endif()
    elseif (CMAKE_CXX_COMPILER_ID STREQUAL "NVHPC")
        list(APPEND _cxx "-mp=gpu")
        list(APPEND _lnk "-mp=gpu")
        if (ENZO_OMP_TARGET_ARCH)
            list(APPEND _cxx "-gpu=${ENZO_OMP_TARGET_ARCH}")
            list(APPEND _lnk "-gpu=${ENZO_OMP_TARGET_ARCH}")
        endif()
        if (ENZO_OMP_UNIFIED_MEMORY)
            list(APPEND _cxx "-gpu=mem:unified")
            list(APPEND _lnk "-gpu=mem:unified")
        endif()
    elseif (CMAKE_CXX_COMPILER_ID STREQUAL "IntelLLVM")
        list(APPEND _cxx "-fiopenmp" "-fopenmp-targets=spir64")
        list(APPEND _lnk "-fiopenmp" "-fopenmp-targets=spir64")
        if (ENZO_OMP_TARGET_ARCH AND NOT ENZO_OMP_TARGET_ARCH STREQUAL "spir64")
            list(APPEND _cxx "-Xs" "-device ${ENZO_OMP_TARGET_ARCH}")
            list(APPEND _lnk "-Xs" "-device ${ENZO_OMP_TARGET_ARCH}")
        endif()
    elseif (CMAKE_CXX_COMPILER_ID STREQUAL "Cray")
        # HPE Cray CC uses craype-accel-* environment modules alongside -fopenmp
    elseif (CMAKE_CXX_COMPILER_ID STREQUAL "GNU")
        if (backend STREQUAL "NVIDIA")
            list(APPEND _cxx "-foffload=nvptx-none")
            list(APPEND _lnk "-foffload=nvptx-none")
            if (ENZO_OMP_TARGET_ARCH)
                list(APPEND _cxx "-foffload-options=nvptx-none=-misa=${ENZO_OMP_TARGET_ARCH}")
                list(APPEND _lnk "-foffload-options=nvptx-none=-misa=${ENZO_OMP_TARGET_ARCH}")
            endif()
        elseif (backend STREQUAL "AMD")
            list(APPEND _cxx "-foffload=amdgcn-amdhsa")
            list(APPEND _lnk "-foffload=amdgcn-amdhsa")
            if (ENZO_OMP_TARGET_ARCH)
                list(APPEND _cxx "-foffload-options=amdgcn-amdhsa=-march=${ENZO_OMP_TARGET_ARCH}")
                list(APPEND _lnk "-foffload-options=amdgcn-amdhsa=-march=${ENZO_OMP_TARGET_ARCH}")
            endif()
        endif()
    endif()

    set(${out_cxx_flags} "${_cxx}" PARENT_SCOPE)
    set(${out_link_flags} "${_lnk}" PARENT_SCOPE)
endfunction()

if (ENZO_PRECISION EQUAL 32)
    set(_enzo_probe_real "float")
else()
    set(_enzo_probe_real "double")
endif()
set(_enzo_omp_probe_source "
#include <cstddef>
#include <omp.h>
#if _OPENMP >= 202011
#pragma omp begin declare target
#else
#pragma omp declare target
#endif
inline ${_enzo_probe_real} enzo_probe_sq(${_enzo_probe_real} v) { return v * v; }
#pragma omp end declare target
int main() {
  int host_dev = omp_get_initial_device();
  int num_dev = omp_get_num_devices();
  int dev = (num_dev > 0) ? 0 : host_dev;
  ${_enzo_probe_real} h[4] = {1.0, 2.0, 3.0, 4.0};
  ${_enzo_probe_real} *d = static_cast<${_enzo_probe_real} *>(omp_target_alloc(sizeof(h), dev));
  if (!d) return 1;
  int rc1 = omp_target_memcpy(d, h, sizeof(h), 0, 0, dev, host_dev);
  #pragma omp target teams distribute parallel for device(dev) is_device_ptr(d)
  for (int i = 0; i < 4; ++i) {
    d[i] = enzo_probe_sq(d[i]);
  }
  int rc2 = omp_target_memcpy(h, d, sizeof(h), 0, 0, host_dev, dev);
  omp_target_free(d, dev);
  return (rc1 == 0 && rc2 == 0 && h[2] == 9.0) ? 0 : 2;
}
")

function(_enzo_probe_offload_backend backend probe_var out_cxx out_lnk)
    _enzo_compute_offload_flags("${backend}" _cand_cxx _cand_lnk)
    set(_saved_flags "${CMAKE_REQUIRED_FLAGS}")
    set(_saved_link_opts "${CMAKE_REQUIRED_LINK_OPTIONS}")
    set(_saved_libs "${CMAKE_REQUIRED_LIBRARIES}")

    set(_flag_str "")
    foreach(_f IN LISTS _cand_cxx)
        string(APPEND _flag_str " ${_f}")
    endforeach()
    set(CMAKE_REQUIRED_FLAGS "${_saved_flags}${_flag_str}")
    set(CMAKE_REQUIRED_LINK_OPTIONS ${_saved_link_opts} ${_cand_lnk})
    set(CMAKE_REQUIRED_LIBRARIES ${_saved_libs} OpenMP::OpenMP_CXX)

    check_cxx_source_compiles("${_enzo_omp_probe_source}" ${probe_var})

    set(CMAKE_REQUIRED_FLAGS "${_saved_flags}")
    set(CMAKE_REQUIRED_LINK_OPTIONS "${_saved_link_opts}")
    set(CMAKE_REQUIRED_LIBRARIES "${_saved_libs}")

    set(${probe_var} "${${probe_var}}" PARENT_SCOPE)
    set(${out_cxx} "${_cand_cxx}" PARENT_SCOPE)
    set(${out_lnk} "${_cand_lnk}" PARENT_SCOPE)
endfunction()

set(ENZO_OMP_RESOLVED_BACKEND "")
set(ENZO_OMP_OFFLOAD_CXX_FLAGS "")
set(ENZO_OMP_OFFLOAD_LINK_FLAGS "")

if (_enzo_omp_backend_req STREQUAL "AUTO")
    set(_enzo_candidate_backends "")
    if (CMAKE_CXX_COMPILER_ID STREQUAL "NVHPC")
        list(APPEND _enzo_candidate_backends NVIDIA)
    elseif (CMAKE_CXX_COMPILER_ID STREQUAL "IntelLLVM")
        list(APPEND _enzo_candidate_backends INTEL)
    elseif (CMAKE_CXX_COMPILER_ID STREQUAL "Cray")
        if ("$ENV{CRAY_ACCEL_TARGET}" MATCHES "^nvidia")
            list(APPEND _enzo_candidate_backends NVIDIA)
        elseif ("$ENV{CRAY_ACCEL_TARGET}" MATCHES "^amd")
            list(APPEND _enzo_candidate_backends AMD)
        else()
            list(APPEND _enzo_candidate_backends HOST_FALLBACK)
        endif()
    elseif (ENZO_OMP_TARGET_ARCH MATCHES "^(sm_|cc)")
        list(APPEND _enzo_candidate_backends NVIDIA)
    elseif (ENZO_OMP_TARGET_ARCH MATCHES "^gfx")
        list(APPEND _enzo_candidate_backends AMD)
    elseif (ENZO_OMP_TARGET_ARCH MATCHES "^spir64")
        list(APPEND _enzo_candidate_backends INTEL)
    else()
        list(APPEND _enzo_candidate_backends NVIDIA AMD HOST_FALLBACK)
    endif()

    foreach(_cand IN LISTS _enzo_candidate_backends)
        _enzo_probe_offload_backend("${_cand}" ENZO_OMP_PROBE_${_cand} _cand_cxx _cand_lnk)
        if (ENZO_OMP_PROBE_${_cand})
            set(ENZO_OMP_RESOLVED_BACKEND "${_cand}")
            set(ENZO_OMP_OFFLOAD_CXX_FLAGS "${_cand_cxx}")
            set(ENZO_OMP_OFFLOAD_LINK_FLAGS "${_cand_lnk}")
            break()
        endif()
    endforeach()

    if (NOT ENZO_OMP_RESOLVED_BACKEND)
        message(FATAL_ERROR
            "ENZO_OMP_OFFLOAD=ON (AUTO): compiler '${CMAKE_CXX_COMPILER}' "
            "(${CMAKE_CXX_COMPILER_ID}) failed OpenMP 5.1 target probe "
            "(omp_target_alloc / omp_target_memcpy / #pragma omp target). "
            "Ensure libomptarget or a target-capable OpenMP runtime is installed.")
    endif()
else()
    _enzo_probe_offload_backend("${_enzo_omp_backend_req}" ENZO_OMP_PROBE_${_enzo_omp_backend_req}
                                _cand_cxx _cand_lnk)
    if (NOT ENZO_OMP_PROBE_${_enzo_omp_backend_req})
        message(FATAL_ERROR
            "ENZO_OMP_OFFLOAD=ON with ENZO_OMP_TARGET_BACKEND=${_enzo_omp_backend_req} "
            "(arch='${ENZO_OMP_TARGET_ARCH}') failed OpenMP 5.1 target probe on "
            "'${CMAKE_CXX_COMPILER}' (${CMAKE_CXX_COMPILER_ID}).")
    endif()
    set(ENZO_OMP_RESOLVED_BACKEND "${_enzo_omp_backend_req}")
    set(ENZO_OMP_OFFLOAD_CXX_FLAGS "${_cand_cxx}")
    set(ENZO_OMP_OFFLOAD_LINK_FLAGS "${_cand_lnk}")
endif()

add_library(enzo_omp_offload INTERFACE)
target_link_libraries(enzo_omp_offload INTERFACE OpenMP::OpenMP_CXX)
if (ENZO_OMP_OFFLOAD_LINK_FLAGS)
    target_link_options(enzo_omp_offload INTERFACE ${ENZO_OMP_OFFLOAD_LINK_FLAGS})
endif()

# Scope device codegen (-fopenmp-targets / --offload-arch) exclusively to
# translation units that contain OpenMP target kernels or target runtime calls,
# keeping host PCH active and preventing device math header collisions on the
# ~850 host-only Enzo files.
function(enzo_mark_offload_sources)
    if (NOT ENZO_OMP_OFFLOAD)
        return()
    endif()
    foreach(_src IN LISTS ARGN)
        set_property(SOURCE "${_src}" APPEND PROPERTY
            COMPILE_DEFINITIONS "ENZO_OMP_OFFLOAD_TU=1")
        set_property(SOURCE "${_src}" PROPERTY
            SKIP_PRECOMPILE_HEADERS ON)
        if (ENZO_OMP_OFFLOAD_CXX_FLAGS)
            set_property(SOURCE "${_src}" APPEND PROPERTY
                COMPILE_OPTIONS "${ENZO_OMP_OFFLOAD_CXX_FLAGS}")
        endif()
    endforeach()
endfunction()

if (CMAKE_CXX_COMPILER_ID STREQUAL "GNU" AND NOT ENZO_OMP_AUTOSELECTED_COMPILER)
    find_program(_enzo_llvm_hint NAMES amdclang++ icpx clang++ nvc++ NO_CACHE)
    if (_enzo_llvm_hint)
        message(WARNING
            "ENZO_OMP_OFFLOAD=ON is configured with GNU (${CMAKE_CXX_COMPILER}), while "
            "'${_enzo_llvm_hint}' is available. LLVM/Clang (libomptarget) is Enzo's recommended "
            "primary toolchain for OpenMP GPU offloading; configure a clean build directory with "
            "-DENZO_OMP_OFFLOAD=ON (or -DCMAKE_C_COMPILER=clang -DCMAKE_CXX_COMPILER=clang++) "
            "to use LLVM.")
    else()
        message(STATUS
            "ENZO_OMP_OFFLOAD=ON: Using GNU (${CMAKE_CXX_COMPILER}); LLVM/Clang (libomptarget) "
            "is recommended for production GPU offloading.")
    endif()
endif()

message(STATUS "OpenMP target offload enabled: backend=${ENZO_OMP_RESOLVED_BACKEND}, "
               "compiler=${CMAKE_CXX_COMPILER_ID}, arch='${ENZO_OMP_TARGET_ARCH}', "
               "USM=${ENZO_OMP_UNIFIED_MEMORY}, GPU_MPI=${ENZO_GPU_AWARE_MPI}")
