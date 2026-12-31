# cmake/EnzoGpuGraphs.cmake
# Vendor-neutral GPU command graph backend detection and offline device-module
# compilation (.spv for Intel Level Zero, .cubin for NVIDIA CUDA, .hsaco for AMD HIP).

string(TOUPPER "${ENZO_GPU_GRAPHS}" _enzo_gpu_graphs_req)
set(_enzo_gpu_graphs_valid AUTO ON OFF)
if (NOT _enzo_gpu_graphs_req IN_LIST _enzo_gpu_graphs_valid)
    message(FATAL_ERROR
        "Invalid ENZO_GPU_GRAPHS='${ENZO_GPU_GRAPHS}'. Must be AUTO, ON, or OFF.")
endif()

set(ENZO_GPU_GRAPH_BACKEND "NONE")
set(ENZO_GPU_GRAPHS_ENABLED FALSE)

if (ENZO_OMP_OFFLOAD AND NOT _enzo_gpu_graphs_req STREQUAL "OFF")
    # Guard against x86_64 host sizeof(long double)==16 vs device sizeof(long double)==8 ABI mismatch.
    if ("CONFIG_PFLOAT_16" IN_LIST ENZO_COMPILE_DEFINITIONS)
        if (_enzo_gpu_graphs_req STREQUAL "ON")
            message(FATAL_ERROR
                "ENZO_GPU_GRAPHS=ON is incompatible with ENZO_PARTICLES=128 (CONFIG_PFLOAT_16): "
                "host sizeof(long double) == 16 differs from GPU device sizeof(long double) == 8, "
                "which breaks host/device POD struct ABI.")
        else()
            message(STATUS
                "GPU command graphs: disabled (incompatible with ENZO_PARTICLES=128 / CONFIG_PFLOAT_16)")
            set(_enzo_gpu_graphs_req "OFF")
        endif()
    endif()
endif()

if (ENZO_OMP_OFFLOAD AND NOT _enzo_gpu_graphs_req STREQUAL "OFF")
    get_filename_component(_cxx_real "${CMAKE_CXX_COMPILER}" REALPATH)
    get_filename_component(_cxx_dir "${_cxx_real}" DIRECTORY)

    if (ENZO_OMP_RESOLVED_BACKEND STREQUAL "INTEL")
        # Locate clang++ (CLC++2021 -> LLVM IR) and llvm-spirv (IR -> SPIR-V)
        find_program(ENZO_SPIRV_CLANG
            NAMES clang++
            HINTS "${_cxx_dir}/compiler" "${_cxx_dir}"
            NO_DEFAULT_PATH)
        if (NOT ENZO_SPIRV_CLANG)
            find_program(ENZO_SPIRV_CLANG NAMES clang++)
        endif()
        find_program(ENZO_LLVM_SPIRV
            NAMES llvm-spirv
            HINTS "${_cxx_dir}/compiler" "${_cxx_dir}")

        if (ENZO_SPIRV_CLANG AND ENZO_LLVM_SPIRV)
            set(ENZO_GPU_GRAPH_BACKEND "LEVEL_ZERO")
            set(ENZO_GPU_GRAPHS_ENABLED TRUE)
            list(APPEND ENZO_COMPILE_DEFINITIONS ENZO_GPU_GRAPHS=1 ENZO_GPU_GRAPH_LEVEL_ZERO=1)
        elseif (_enzo_gpu_graphs_req STREQUAL "ON")
            message(FATAL_ERROR
                "ENZO_GPU_GRAPHS=ON (INTEL): could not find clang++ and llvm-spirv for "
                "offline SPIR-V device module compilation.")
        endif()
    elseif (ENZO_OMP_RESOLVED_BACKEND STREQUAL "NVIDIA")
        # Offline Clang -x cuda --cuda-device-only -fgpu-rdc + nvlink -> .cubin
        if (CMAKE_CXX_COMPILER_ID STREQUAL "Clang")
            set(_cuda_hints "$ENV{CUDA_PATH}" "$ENV{CUDA_HOME}" "/usr/local/cuda")
            find_program(ENZO_CUDA_NVLINK NAMES nvlink HINTS ${_cuda_hints} PATH_SUFFIXES bin)
            find_library(ENZO_CUDA_DEVRT NAMES cudadevrt HINTS ${_cuda_hints}
                PATH_SUFFIXES lib64 lib lib/x64)
            find_path(ENZO_CUDA_INCLUDE_DIR NAMES cuda_runtime.h HINTS ${_cuda_hints}
                PATH_SUFFIXES include)
            if (ENZO_CUDA_NVLINK AND ENZO_CUDA_INCLUDE_DIR)
                get_filename_component(ENZO_CUDA_ROOT "${ENZO_CUDA_INCLUDE_DIR}" DIRECTORY)
                set(ENZO_GPU_GRAPH_BACKEND "CUDA")
                set(ENZO_GPU_GRAPHS_ENABLED TRUE)
                list(APPEND ENZO_COMPILE_DEFINITIONS ENZO_GPU_GRAPHS=1 ENZO_GPU_GRAPH_CUDA=1)
            elseif (_enzo_gpu_graphs_req STREQUAL "ON")
                message(FATAL_ERROR
                    "ENZO_GPU_GRAPHS=ON (NVIDIA): could not find nvlink and cuda_runtime.h "
                    "for Clang offline CUDA cubin compilation.")
            endif()
        elseif (_enzo_gpu_graphs_req STREQUAL "ON")
            message(FATAL_ERROR
                "ENZO_GPU_GRAPHS=ON (NVIDIA): requires Clang (got ${CMAKE_CXX_COMPILER_ID}).")
        endif()
    elseif (ENZO_OMP_RESOLVED_BACKEND STREQUAL "AMD")
        if (CMAKE_CXX_COMPILER_ID STREQUAL "Clang")
            set(ENZO_GPU_GRAPH_BACKEND "HIP")
            set(ENZO_GPU_GRAPHS_ENABLED TRUE)
            list(APPEND ENZO_COMPILE_DEFINITIONS ENZO_GPU_GRAPHS=1 ENZO_GPU_GRAPH_HIP=1)
        elseif (_enzo_gpu_graphs_req STREQUAL "ON")
            message(FATAL_ERROR
                "ENZO_GPU_GRAPHS=ON (AMD): requires Clang (got ${CMAKE_CXX_COMPILER_ID}).")
        endif()
    elseif (_enzo_gpu_graphs_req STREQUAL "ON")
        message(FATAL_ERROR
            "ENZO_GPU_GRAPHS=ON is not supported with ENZO_OMP_RESOLVED_BACKEND="
            "'${ENZO_OMP_RESOLVED_BACKEND}'.")
    endif()
endif()

# Compiles a standalone GPU device module offline (.spv / .cubin / .hsaco) and
# embeds it as a generated C++ byte array (`enzo::graph::blobs::<SYMBOL>`).
# Arguments:
#   OUT_SRC <var>         - receives path to generated .C file (empty if disabled)
#   SYMBOL <ident>        - C++ symbol name inside enzo::graph::blobs
#   INTEL_SRC <path>      - CLC++2021 source file for Intel Level Zero SPIR-V
#   CUDA_HIP_SRC <path>   - CUDA/HIP source file for NVIDIA .cubin / AMD .hsaco
#   DEPENDS <files...>    - optional header dependencies
#   INCLUDES <dirs...>    - optional include directories
function(enzo_add_gpu_graph_blob)
    cmake_parse_arguments(ARG "NO_RDC" "OUT_SRC;SYMBOL;INTEL_SRC;CUDA_HIP_SRC"
                          "DEPENDS;INCLUDES" ${ARGN})
    if (NOT ENZO_GPU_GRAPHS_ENABLED)
        set(${ARG_OUT_SRC} "" PARENT_SCOPE)
        return()
    endif()

    set(_out_dir "${CMAKE_CURRENT_BINARY_DIR}/gpu_graph_blobs")
    file(MAKE_DIRECTORY "${_out_dir}")
    set(_gen_cpp "${_out_dir}/${ARG_SYMBOL}_blob.C")

    set(_inc_flags "-I${CMAKE_SOURCE_DIR}/src/include" "-I${CMAKE_SOURCE_DIR}/src/enzo")
    foreach(_d IN LISTS ARG_INCLUDES)
        list(APPEND _inc_flags "-I${_d}")
    endforeach()

    # Forward precision and gravity-order ABI macros so device kernels match host structs and stencils.
    set(_prec_defs "")
    set(_has_prec_def FALSE)
    foreach(_def IN LISTS ENZO_COMPILE_DEFINITIONS)
        if (_def MATCHES "^CONFIG_[BP]FLOAT_")
            list(APPEND _prec_defs "-D${_def}")
            set(_has_prec_def TRUE)
        elseif (_def STREQUAL "GRAVITY_4S" OR _def STREQUAL "GRAVITY_6S" OR _def MATCHES "^__max_baryons=")
            list(APPEND _prec_defs "-D${_def}")
        endif()
    endforeach()
    if (NOT _has_prec_def)
        list(APPEND _prec_defs "-DCONFIG_BFLOAT_8" "-DCONFIG_PFLOAT_8")
    endif()

    if (ENZO_GPU_GRAPH_BACKEND STREQUAL "LEVEL_ZERO")
        set(_bc_file "${_out_dir}/${ARG_SYMBOL}.bc")
        set(_bin_file "${_out_dir}/${ARG_SYMBOL}.spv")
        add_custom_command(
            OUTPUT "${_bc_file}"
            COMMAND "${ENZO_SPIRV_CLANG}"
                -x cl -cl-std=CLC++2021 -Xclang -fdeclare-opencl-builtins -O3 -Wall
                --target=spir64-unknown-unknown
                -DENZO_GPU_GRAPH_DEVICE=1 -DENZO_GPU_GRAPH_LEVEL_ZERO=1
                ${_prec_defs}
                ${_inc_flags}
                -emit-llvm -c "${ARG_INTEL_SRC}" -o "${_bc_file}"
            DEPENDS "${ARG_INTEL_SRC}" ${ARG_DEPENDS}
            COMMENT "Compiling SPIR-V LLVM bitcode for GPU graph module ${ARG_SYMBOL}"
            VERBATIM)
        add_custom_command(
            OUTPUT "${_bin_file}"
            COMMAND "${ENZO_LLVM_SPIRV}" --spirv-ext=+SPV_INTEL_arbitrary_precision_integers
                "${_bc_file}" -o "${_bin_file}"
            DEPENDS "${_bc_file}"
            COMMENT "Translating SPIR-V binary for GPU graph module ${ARG_SYMBOL}"
            VERBATIM)
    elseif (ENZO_GPU_GRAPH_BACKEND STREQUAL "CUDA")
        set(_arch "${ENZO_OMP_TARGET_ARCH}")
        if (NOT _arch)
            set(_arch "sm_70")
        endif()
        set(_bin_file "${_out_dir}/${ARG_SYMBOL}.cubin")
        # Hardware-agnostic fast FP32 division/sqrt/FTZ flags eliminate hundreds of
        # out-of-line ABI `__cuda_sm3x_div_rn_noftz_f32_slowpath` calls while preserving
        # strict NaN/Inf detection (`isnan`/`isinf`) and full FP64 coordinate precision.
        set(_cuda_math_flags
            -fgpu-flush-denormals-to-zero
            -mllvm -nvptx-prec-divf32=0
            -mllvm -nvptx-prec-sqrtf32=0)
        if (ARG_NO_RDC)
            add_custom_command(
                OUTPUT "${_bin_file}"
                COMMAND "${CMAKE_CXX_COMPILER}"
                    -x cuda --cuda-device-only -O3 -Wall
                    ${_cuda_math_flags}
                    "--cuda-path=${ENZO_CUDA_ROOT}"
                    "--offload-arch=${_arch}"
                    -DENZO_GPU_GRAPH_DEVICE=1 -DENZO_GPU_GRAPH_CUDA=1 -DENZO_GPU_GRAPH_NO_RDC=1
                    ${_prec_defs}
                    ${_inc_flags}
                    -c "${ARG_CUDA_HIP_SRC}" -o "${_bin_file}"
                DEPENDS "${ARG_CUDA_HIP_SRC}" ${ARG_DEPENDS}
                COMMENT "Compiling whole-program CUDA cubin for GPU graph module ${ARG_SYMBOL}"
                VERBATIM)
        else()
            set(_dev_obj "${_out_dir}/${ARG_SYMBOL}.cubin.o")
            add_custom_command(
                OUTPUT "${_dev_obj}"
                COMMAND "${CMAKE_CXX_COMPILER}"
                    -x cuda --cuda-device-only -fgpu-rdc -O3 -Wall
                    ${_cuda_math_flags}
                    "--cuda-path=${ENZO_CUDA_ROOT}"
                    "--offload-arch=${_arch}"
                    -DENZO_GPU_GRAPH_DEVICE=1 -DENZO_GPU_GRAPH_CUDA=1
                    ${_prec_defs}
                    ${_inc_flags}
                    -c "${ARG_CUDA_HIP_SRC}" -o "${_dev_obj}"
                DEPENDS "${ARG_CUDA_HIP_SRC}" ${ARG_DEPENDS}
                COMMENT "Compiling offline CUDA device object for GPU graph module ${ARG_SYMBOL}"
                VERBATIM)
            set(_nvlink_libs "")
            if (ENZO_CUDA_DEVRT)
                list(APPEND _nvlink_libs "${ENZO_CUDA_DEVRT}")
            endif()
            add_custom_command(
                OUTPUT "${_bin_file}"
                COMMAND "${ENZO_CUDA_NVLINK}"
                    "-arch=${_arch}" -m64 "${_dev_obj}" ${_nvlink_libs} -o "${_bin_file}"
                DEPENDS "${_dev_obj}"
                COMMENT "Linking offline CUDA cubin for GPU graph module ${ARG_SYMBOL}"
                VERBATIM)
        endif()
    elseif (ENZO_GPU_GRAPH_BACKEND STREQUAL "HIP")
        set(_arch "${ENZO_OMP_TARGET_ARCH}")
        if (NOT _arch)
            set(_arch "gfx90a")
        endif()
        set(_bin_file "${_out_dir}/${ARG_SYMBOL}.hsaco")
        add_custom_command(
            OUTPUT "${_bin_file}"
            COMMAND "${CMAKE_CXX_COMPILER}"
                -x hip --offload-device-only -O3 -Wall
                "--offload-arch=${_arch}"
                -DENZO_GPU_GRAPH_DEVICE=1 -DENZO_GPU_GRAPH_HIP=1
                ${_prec_defs}
                ${_inc_flags}
                "${ARG_CUDA_HIP_SRC}" -o "${_bin_file}"
            DEPENDS "${ARG_CUDA_HIP_SRC}" ${ARG_DEPENDS}
            COMMENT "Compiling offline HIP hsaco for GPU graph module ${ARG_SYMBOL}"
            VERBATIM)
    endif()

    add_custom_command(
        OUTPUT "${_gen_cpp}"
        COMMAND "${CMAKE_COMMAND}"
            "-DINPUT_FILE=${_bin_file}"
            "-DOUTPUT_FILE=${_gen_cpp}"
            "-DSYMBOL=${ARG_SYMBOL}"
            -P "${CMAKE_SOURCE_DIR}/cmake/EmbedBinaryBlob.cmake"
        DEPENDS "${_bin_file}" "${CMAKE_SOURCE_DIR}/cmake/EmbedBinaryBlob.cmake"
        COMMENT "Embedding GPU graph binary blob ${ARG_SYMBOL}"
        VERBATIM)
    set_source_files_properties("${_gen_cpp}" PROPERTIES GENERATED TRUE)
    set(${ARG_OUT_SRC} "${_gen_cpp}" PARENT_SCOPE)
endfunction()

message(STATUS "GPU command graphs: enabled=${ENZO_GPU_GRAPHS_ENABLED}, "
               "backend=${ENZO_GPU_GRAPH_BACKEND} (request=${ENZO_GPU_GRAPHS})")
