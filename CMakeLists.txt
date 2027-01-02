# Root CMakeLists.txt for Enzo
cmake_minimum_required(VERSION 3.20)
if (POLICY CMP0144)
    cmake_policy(SET CMP0144 NEW)
endif()

# When OpenMP target offloading is requested without an explicit compiler,
# prefer LLVM/Clang (libomptarget) over GCC before project() locks compilers.
if (ENZO_OMP_OFFLOAD)
    include("${CMAKE_CURRENT_SOURCE_DIR}/cmake/EnzoSelectOffloadCompiler.cmake")
endif()

project(Enzo LANGUAGES C CXX Fortran)

# C++ standard and formatting backend detection (<format> in C++20, {fmt} fallback in C++17)
option(ENZO_FORCE_FMTLIB "Force C++17 + fmtlib formatting backend instead of C++20 <format>" OFF)
set(ENZO_USE_STD_FORMAT_FLAG OFF)
if (NOT ENZO_FORCE_FMTLIB)
    include(CheckCXXSourceCompiles)
    set(_saved_req_flags "${CMAKE_REQUIRED_FLAGS}")
    set(CMAKE_REQUIRED_FLAGS "-std=c++20")
    check_cxx_source_compiles("
        #include <format>
        #include <string>
        int main() {
            std::string s = std::format(\"{:.14g}\", 3.141592653589793);
            return s.empty() ? 1 : 0;
        }
    " ENZO_HAS_STD_FORMAT)
    set(CMAKE_REQUIRED_FLAGS "${_saved_req_flags}")
    if (ENZO_HAS_STD_FORMAT)
        set(ENZO_USE_STD_FORMAT_FLAG ON)
    endif()
endif()

if (ENZO_USE_STD_FORMAT_FLAG)
    set(CMAKE_CXX_STANDARD 20)
    message(STATUS "C++ formatting backend: C++20 <format>")
else()
    set(CMAKE_CXX_STANDARD 17)
    find_package(fmt QUIET)
    if (NOT fmt_FOUND)
        find_path(ENZO_FMT_INCLUDE_DIR fmt/core.h)
        if (NOT ENZO_FMT_INCLUDE_DIR)
            message(FATAL_ERROR "C++20 <format> unavailable and {fmt} headers (fmt/core.h) not found.")
        endif()
    endif()
    message(STATUS "C++ formatting backend: C++17 + {fmt}")
endif()
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

# Default to an optimized build (the legacy build used CONFIG_OPT=high)
if (NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
    set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()

# Path for custom CMake modules
list(APPEND CMAKE_MODULE_PATH "${CMAKE_CURRENT_SOURCE_DIR}/cmake")

# Set build output directories
if (NOT DEFINED CMAKE_RUNTIME_OUTPUT_DIRECTORY)
    set(CMAKE_RUNTIME_OUTPUT_DIRECTORY "${CMAKE_SOURCE_DIR}/bin")
endif()
set(CMAKE_LIBRARY_OUTPUT_DIRECTORY "${CMAKE_BINARY_DIR}/lib")
set(CMAKE_ARCHIVE_OUTPUT_DIRECTORY "${CMAKE_BINARY_DIR}/lib")
file(MAKE_DIRECTORY "${CMAKE_BINARY_DIR}/lib")
file(MAKE_DIRECTORY "${CMAKE_RUNTIME_OUTPUT_DIRECTORY}")

# Configure compiler flags for Fortran
if (CMAKE_Fortran_COMPILER_ID STREQUAL "GNU")
    include(CheckFortranCompilerFlag)
    set(CMAKE_Fortran_FLAGS "${CMAKE_Fortran_FLAGS} -fno-second-underscore -ffixed-line-length-none -ffree-line-length-none -frecursive -std=legacy -Wuninitialized -Wmaybe-uninitialized -Wcharacter-truncation -Wsurprising -Wunused-label -Wtabs -Wampersand -Wunderflow -Waliasing -Wc-binding-type -Wline-truncation -Wtarget-lifetime -Winteger-division -Wreal-q-constant -Wundefined-do-loop -Wintrinsic-shadow")
    check_fortran_compiler_flag("-fallow-argument-mismatch" HAS_ALLOW_ARGUMENT_MISMATCH)
    set(ENZO_FORTRAN_ALLOW_MISMATCH_FLAG "")
    if (HAS_ALLOW_ARGUMENT_MISMATCH)
        set(ENZO_FORTRAN_ALLOW_MISMATCH_FLAG "-fallow-argument-mismatch")
    endif()
endif()

if (CMAKE_CXX_COMPILER_ID STREQUAL "GNU" OR CMAKE_CXX_COMPILER_ID STREQUAL "Clang"
    OR CMAKE_CXX_COMPILER_ID STREQUAL "IntelLLVM")
    set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -Wall")
endif()
if (CMAKE_C_COMPILER_ID STREQUAL "GNU" OR CMAKE_C_COMPILER_ID STREQUAL "Clang"
    OR CMAKE_C_COMPILER_ID STREQUAL "IntelLLVM")
    set(CMAKE_C_FLAGS "${CMAKE_C_FLAGS} -Wall")
endif()
# Disable unused C math errno side-effects on GNU/Clang (strict IEEE-754 semantics preserved;
# allows hardware scalar/vector vsqrt instructions without branchy libm errno fallbacks).
if (CMAKE_CXX_COMPILER_ID STREQUAL "GNU" OR CMAKE_CXX_COMPILER_ID STREQUAL "Clang")
    set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -fno-math-errno")
endif()
if (CMAKE_C_COMPILER_ID STREQUAL "GNU" OR CMAKE_C_COMPILER_ID STREQUAL "Clang")
    set(CMAKE_C_FLAGS "${CMAKE_C_FLAGS} -fno-math-errno")
endif()
# Intel oneAPI icx/icpx defaults to -fp-model=fast under -O3, which breaks IEEE-754
# NaN-safe floor comparisons (!(val >= floor)) and allows unsafe FP reassociation in
# FP32 hypersonic flows. Match GCC/Clang/NVIDIA/AMD default IEEE-754 precision.
if (CMAKE_CXX_COMPILER_ID STREQUAL "IntelLLVM")
    set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -fp-model=precise")
endif()
if (CMAKE_C_COMPILER_ID STREQUAL "IntelLLVM")
    set(CMAKE_C_FLAGS "${CMAKE_C_FLAGS} -fp-model=precise")
endif()

# Include configuration options and preprocessor definitions
include(EnzoOptions)

# Compile-time optimization switches (evaluated before add_subdirectory(src) so
# enzo_lib, enzo, and all auxiliary tools inherit launcher and linker settings).
option(ENZO_USE_CCACHE "Auto-enable ccache/sccache compiler launcher on host C/C++ builds" ON)
option(ENZO_ENABLE_PCH "Enable CMake precompiled headers for C++ on host builds" ON)
option(ENZO_USE_FAST_LINKER "Use mold/lld/gold linker when available" ON)
option(ENZO_BUILD_TOOLS "Build auxiliary Enzo tools (inits, enzohop, ring, anyl, P-GroupFinder, lcaperf)" ON)
option(ENZO_UNITY_BUILD "Enable CMake unity builds for faster clean C++ compiles" OFF)
set(ENZO_UNITY_BUILD_BATCH_SIZE 16 CACHE STRING "Unity build batch size for C++ sources")

# Cross-language GNU LTO Fortran ABI type-mismatch checking
if (ENZO_CHECK_FORTRAN_ABI)
    if (NOT CMAKE_CXX_COMPILER_ID STREQUAL "GNU" OR NOT CMAKE_Fortran_COMPILER_ID STREQUAL "GNU")
        message(FATAL_ERROR
            "ENZO_CHECK_FORTRAN_ABI=ON requires GNU C++ (g++) and Fortran (gfortran) compilers.")
    endif()
    # Ninja runs multiple link steps concurrently without a GNU Make jobserver,
    # so -flto=auto causes each linker to spawn get_nprocs() lto1 workers (ignoring
    # container cgroup CPU quotas and multiplying Ninja's -j parallelism). Serialize
    # links via a 1-slot Ninja job pool, compile with plain -flto (keeping ccache
    # hashes core-count-independent), and pass a cgroup/env-bounded -flto=<N> at
    # link time (clamped to [2, 12] so GCC lto-wrapper never emits a serial warning).
    if (CMAKE_GENERATOR MATCHES "Ninja")
        set_property(GLOBAL APPEND PROPERTY JOB_POOLS enzo_lto_link=1)
        set(CMAKE_JOB_POOL_LINK enzo_lto_link)
    endif()
    if (NOT DEFINED ENZO_LTO_JOBS OR "${ENZO_LTO_JOBS}" STREQUAL "")
        if (CMAKE_GENERATOR MATCHES "Ninja")
            cmake_host_system_information(RESULT _enzo_lto_cores QUERY NUMBER_OF_LOGICAL_CORES)
            if (EXISTS "/sys/fs/cgroup/cpu.max")
                file(READ "/sys/fs/cgroup/cpu.max" _enzo_cg_max)
                string(STRIP "${_enzo_cg_max}" _enzo_cg_max)
                if (_enzo_cg_max MATCHES "^([0-9]+)[ \t]+([0-9]+)$")
                    set(_enzo_cg_quota "${CMAKE_MATCH_1}")
                    set(_enzo_cg_period "${CMAKE_MATCH_2}")
                    if (_enzo_cg_period GREATER 0)
                        math(EXPR _enzo_cg_cores "(${_enzo_cg_quota} + ${_enzo_cg_period} - 1) / ${_enzo_cg_period}")
                        if (_enzo_cg_cores GREATER 0 AND _enzo_cg_cores LESS _enzo_lto_cores)
                            set(_enzo_lto_cores "${_enzo_cg_cores}")
                        endif()
                    endif()
                endif()
            elseif (EXISTS "/sys/fs/cgroup/cpu/cpu.cfs_quota_us"
                    AND EXISTS "/sys/fs/cgroup/cpu/cpu.cfs_period_us")
                file(READ "/sys/fs/cgroup/cpu/cpu.cfs_quota_us" _enzo_cg_quota)
                file(READ "/sys/fs/cgroup/cpu/cpu.cfs_period_us" _enzo_cg_period)
                string(STRIP "${_enzo_cg_quota}" _enzo_cg_quota)
                string(STRIP "${_enzo_cg_period}" _enzo_cg_period)
                if (_enzo_cg_quota MATCHES "^[0-9]+$" AND _enzo_cg_period MATCHES "^[0-9]+$"
                        AND _enzo_cg_quota GREATER 0 AND _enzo_cg_period GREATER 0)
                    math(EXPR _enzo_cg_cores "(${_enzo_cg_quota} + ${_enzo_cg_period} - 1) / ${_enzo_cg_period}")
                    if (_enzo_cg_cores GREATER 0 AND _enzo_cg_cores LESS _enzo_lto_cores)
                        set(_enzo_lto_cores "${_enzo_cg_cores}")
                    endif()
                endif()
            endif()
            if (DEFINED ENV{CMAKE_BUILD_PARALLEL_LEVEL}
                    AND "$ENV{CMAKE_BUILD_PARALLEL_LEVEL}" MATCHES "^[0-9]+$")
                set(_enzo_env_cores "$ENV{CMAKE_BUILD_PARALLEL_LEVEL}")
                if (_enzo_env_cores GREATER 0 AND _enzo_env_cores LESS _enzo_lto_cores)
                    set(_enzo_lto_cores "${_enzo_env_cores}")
                endif()
            endif()
            if (_enzo_lto_cores LESS 2)
                set(_enzo_lto_cores 2)
            elseif (_enzo_lto_cores GREATER 12)
                set(_enzo_lto_cores 12)
            endif()
            set(_enzo_lto_jobs "${_enzo_lto_cores}")
        else()
            set(_enzo_lto_jobs "auto")
        endif()
    else()
        set(_enzo_lto_jobs "${ENZO_LTO_JOBS}")
    endif()
    set(CMAKE_C_FLAGS "${CMAKE_C_FLAGS} -flto")
    set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -flto")
    set(CMAKE_Fortran_FLAGS "${CMAKE_Fortran_FLAGS} -flto")
    add_link_options(-flto=${_enzo_lto_jobs} -Wlto-type-mismatch -Werror=lto-type-mismatch)
    if (ENZO_ENABLE_PCH)
        set(ENZO_ENABLE_PCH OFF)
        message(STATUS "ENZO_CHECK_FORTRAN_ABI=ON: disabling PCH for GCC LTO compatibility")
    endif()
    message(STATUS
        "Cross-language Fortran ABI LTO checking enabled (-flto compile, -flto=${_enzo_lto_jobs} link, -Werror=lto-type-mismatch)")
endif()

function(enzo_enable_cxx_pch target pch_file)
    if (NOT ENZO_ENABLE_PCH OR CMAKE_CXX_COMPILER MATCHES "nvcc")
        return()
    endif()
    target_precompile_headers(${target} PRIVATE "$<$<COMPILE_LANGUAGE:CXX>:${pch_file}>")
    if (ENZO_CCACHE_ACTIVE AND CMAKE_CXX_COMPILER_ID STREQUAL "GNU")
        target_compile_options(${target} PRIVATE $<$<COMPILE_LANGUAGE:CXX>:-fpch-preprocess>)
    elseif (ENZO_CCACHE_ACTIVE AND (CMAKE_CXX_COMPILER_ID STREQUAL "Clang"
            OR CMAKE_CXX_COMPILER_ID STREQUAL "AppleClang"
            OR CMAKE_CXX_COMPILER_ID STREQUAL "IntelLLVM"))
        target_compile_options(${target} PRIVATE
            "$<$<COMPILE_LANGUAGE:CXX>:-Xclang;-fno-pch-timestamp>")
    endif()
endfunction()

function(enzo_reuse_cxx_pch target owner_target)
    if (NOT ENZO_ENABLE_PCH OR CMAKE_CXX_COMPILER MATCHES "nvcc" OR NOT TARGET ${owner_target})
        return()
    endif()
    target_precompile_headers(${target} REUSE_FROM ${owner_target})
    if (ENZO_CCACHE_ACTIVE AND CMAKE_CXX_COMPILER_ID STREQUAL "GNU")
        target_compile_options(${target} PRIVATE $<$<COMPILE_LANGUAGE:CXX>:-fpch-preprocess>)
    elseif (ENZO_CCACHE_ACTIVE AND (CMAKE_CXX_COMPILER_ID STREQUAL "Clang"
            OR CMAKE_CXX_COMPILER_ID STREQUAL "AppleClang"
            OR CMAKE_CXX_COMPILER_ID STREQUAL "IntelLLVM"))
        target_compile_options(${target} PRIVATE
            "$<$<COMPILE_LANGUAGE:CXX>:-Xclang;-fno-pch-timestamp>")
    endif()
endfunction()

function(enzo_enable_unity_build target)
    if (ENZO_UNITY_BUILD)
        set_target_properties(${target} PROPERTIES
            UNITY_BUILD ON
            UNITY_BUILD_BATCH_SIZE "${ENZO_UNITY_BUILD_BATCH_SIZE}"
        )
    endif()
endfunction()

# Auto-detect ccache or sccache on host C/C++ builds when no explicit launcher
# is configured and CUDA is inactive. Probe an actual cached compile so builds
# fall back cleanly inside containers/sandboxes with a read-only $HOME/.cache.
set(ENZO_CCACHE_ACTIVE OFF)
if (ENZO_USE_CCACHE
    AND NOT DEFINED CMAKE_CXX_COMPILER_LAUNCHER
    AND NOT CMAKE_CXX_COMPILER MATCHES "nvcc|hipcc")
    find_program(ENZO_CCACHE_PROGRAM NAMES ccache sccache)
    if (ENZO_CCACHE_PROGRAM)
        set(_enzo_ccache_sloppiness
            "CCACHE_SLOPPINESS=pch_defines,time_macros,include_file_mtime,include_file_ctime")
        set(_enzo_probe_src "${CMAKE_CURRENT_BINARY_DIR}/CMakeFiles/ccache_probe.cpp")
        set(_enzo_probe_obj "${CMAKE_CURRENT_BINARY_DIR}/CMakeFiles/ccache_probe.o")
        file(WRITE "${_enzo_probe_src}" "int enzo_ccache_probe = 0;\n")
        execute_process(
            COMMAND "${CMAKE_COMMAND}" -E env
                    "${_enzo_ccache_sloppiness}"
                    "${ENZO_CCACHE_PROGRAM}" "${CMAKE_CXX_COMPILER}"
                    -c "${_enzo_probe_src}" -o "${_enzo_probe_obj}"
            RESULT_VARIABLE _enzo_ccache_rc
            OUTPUT_QUIET ERROR_QUIET)
        file(REMOVE "${_enzo_probe_src}" "${_enzo_probe_obj}")
        if (_enzo_ccache_rc EQUAL 0)
            set(_enzo_launcher
                "${CMAKE_COMMAND}" -E env
                "${_enzo_ccache_sloppiness}"
                "${ENZO_CCACHE_PROGRAM}")
            set(CMAKE_C_COMPILER_LAUNCHER "${_enzo_launcher}")
            set(CMAKE_CXX_COMPILER_LAUNCHER "${_enzo_launcher}")
            set(ENZO_CCACHE_ACTIVE ON)
            message(STATUS "Compiler launcher enabled: ${ENZO_CCACHE_PROGRAM}")
        else()
            message(STATUS "Compiler launcher skipped (${ENZO_CCACHE_PROGRAM} cache directory is not writable; set CCACHE_DIR to enable)")
        endif()
    endif()
elseif (DEFINED CMAKE_CXX_COMPILER_LAUNCHER
        AND CMAKE_CXX_COMPILER_LAUNCHER MATCHES "ccache|sccache")
    set(ENZO_CCACHE_ACTIVE ON)
    message(STATUS "Compiler launcher active (explicit): ${CMAKE_CXX_COMPILER_LAUNCHER}")
endif()

# Auto-select a fast linker (mold -> lld -> gold) on non-Apple Unix platforms
# when no explicit -fuse-ld= flag was provided, OpenMP target offloading is inactive,
# and GCC LTO Fortran ABI checking is inactive (lld/mold do not support GCC GIMPLE LTO).
if (ENZO_USE_FAST_LINKER AND UNIX AND NOT APPLE AND NOT ENZO_OMP_OFFLOAD
    AND NOT ENZO_CHECK_FORTRAN_ABI
    AND NOT CMAKE_EXE_LINKER_FLAGS MATCHES "-fuse-ld=")
    include(CheckLinkerFlag)
    foreach(_enzo_ld IN ITEMS mold lld gold)
        string(TOUPPER "${_enzo_ld}" _enzo_ld_upper)
        find_program(ENZO_LINKER_BIN_${_enzo_ld_upper} NAMES ld.${_enzo_ld} ${_enzo_ld})
        if (ENZO_LINKER_BIN_${_enzo_ld_upper})
            check_linker_flag(CXX "-fuse-ld=${_enzo_ld}" ENZO_HAS_CXX_LINKER_${_enzo_ld_upper})
            check_linker_flag(C "-fuse-ld=${_enzo_ld}" ENZO_HAS_C_LINKER_${_enzo_ld_upper})
            if (ENZO_HAS_CXX_LINKER_${_enzo_ld_upper} AND ENZO_HAS_C_LINKER_${_enzo_ld_upper})
                add_link_options("-fuse-ld=${_enzo_ld}")
                message(STATUS "Fast linker enabled: ${_enzo_ld}")
                break()
            endif()
        endif()
    endforeach()
endif()

# Include dependency search
include(FindDependencies)

# Portable OpenMP GPU target offloading toolchain configuration
if (ENZO_OMP_OFFLOAD)
    include(EnzoOpenMPOffload)
endif()

# Vendor-neutral GPU command graph offline module pipeline
include(EnzoGpuGraphs)

# Include metadata generator
include(AutoShowConfig)

# Optional Google C++ style formatting and linting integration
include(EnzoLint)

# Add source directory
add_subdirectory(src)

# Unit & ABI tests
include(CTest)
if (BUILD_TESTING)
    add_subdirectory(tests)
endif()
