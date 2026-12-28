# cmake/EnzoOptions.cmake
# Configurable options for Enzo build system

# Parameters
set(ENZO_MAX_BARYONS "40" CACHE STRING "Maximum number of baryon fields")
set(ENZO_MAX_TASKS_PER_NODE "8" CACHE STRING "Maximum tasks per node")
set(ENZO_MEMORY_POOL_SIZE "100000" CACHE STRING "Memory pool size")

# Transitional guard for retired compile-time subgrid limit
if (DEFINED ENZO_MAX_SUBGRIDS AND NOT "${ENZO_MAX_SUBGRIDS}" STREQUAL "")
    message(WARNING
        "ENZO_MAX_SUBGRIDS is deprecated and ignored; "
        "subgrid and sibling lists are now dynamically sized.")
endif()

# Numeric Precisions
set(ENZO_PRECISION "64" CACHE STRING "Baryon floating point precision (32, 64)")
set(ENZO_PARTICLES "64" CACHE STRING "Particle position precision (32, 64, 128)")
set(ENZO_IO_PRECISION "32" CACHE STRING "IO precision (32, 64)")

# Transitional guards for retired variable-precision integer options
if (DEFINED ENZO_INTEGERS AND NOT "${ENZO_INTEGERS}" STREQUAL "")
    if (ENZO_INTEGERS EQUAL 32)
        message(WARNING "ENZO_INTEGERS is deprecated and ignored; Enzo now permanently uses 32-bit int.")
    else()
        message(FATAL_ERROR
            "ENZO_INTEGERS=${ENZO_INTEGERS} is no longer supported; "
            "general integers are permanently 32-bit int and particle IDs (PINT) are permanently 64-bit std::int64_t.")
    endif()
endif()
if (DEFINED ENZO_PARTICLE_IDS AND NOT "${ENZO_PARTICLE_IDS}" STREQUAL "")
    if (ENZO_PARTICLE_IDS EQUAL 64)
        message(WARNING "ENZO_PARTICLE_IDS is deprecated and ignored; PINT is now permanently 64-bit std::int64_t.")
    else()
        message(FATAL_ERROR
            "ENZO_PARTICLE_IDS=${ENZO_PARTICLE_IDS} is no longer supported; "
            "particle IDs (PINT) are permanently 64-bit std::int64_t.")
    endif()
endif()

# Feature Flags
option(ENZO_USE_MPI "Enable MPI support" ON)
option(ENZO_USE_OPENMP "Enable OpenMP multithreading" OFF)
option(ENZO_OMP_OFFLOAD "Enable portable OpenMP 5.1/5.2 GPU target offloading" OFF)
set(ENZO_OMP_TARGET_BACKEND "AUTO" CACHE STRING
    "OpenMP target offload backend (AUTO, NVIDIA, AMD, INTEL, HOST_FALLBACK)")
set_property(CACHE ENZO_OMP_TARGET_BACKEND PROPERTY STRINGS AUTO NVIDIA AMD INTEL HOST_FALLBACK)
set(ENZO_OMP_TARGET_ARCH "" CACHE STRING
    "OpenMP target accelerator architecture (e.g., sm_80, sm_90, gfx90a, gfx942, spir64, native)")
option(ENZO_OMP_UNIFIED_MEMORY
    "Enable OpenMP unified shared memory mode (GH200, MI300A, Xe APU)" OFF)
option(ENZO_GPU_AWARE_MPI "Enable direct GPU device-pointer MPI exchanges" OFF)
set(ENZO_GPU_GRAPHS "AUTO" CACHE STRING
    "Enable vendor-neutral GPU command graphs (AUTO, ON, OFF)")
set_property(CACHE ENZO_GPU_GRAPHS PROPERTY STRINGS AUTO ON OFF)
option(ENZO_TASKMAP "Enable taskmap" OFF)
option(ENZO_PACKED_MEM "Enable packed memory with packed AMR" OFF)
option(ENZO_USE_LCAPERF "Enable LCAPERF profiling" OFF)
option(ENZO_USE_PAPI "Enable PAPI hardware counters with LCAPERF" OFF)
option(ENZO_USE_PYTHON "Enable embedded Python interpreter" OFF)
option(ENZO_USE_LIBYT "Enable libyt in situ analysis" OFF)
option(ENZO_LIBYT_INTERACTIVE "Enable libyt interactive prompt" OFF)
option(ENZO_LIBYT_RELOAD "Enable libyt reloading script feature" OFF)
option(ENZO_LIBYT_JUPYTER "Enable libyt Jupyter Notebook feature" OFF)
option(ENZO_NEW_PROBLEM_TYPES "Enable new problem initializers" OFF)
option(ENZO_OOC_BOUNDARY "Enable out-of-core boundary conditions" OFF)
option(ENZO_TESTING "Enable hooks for test suites" OFF)
option(ENZO_TRANSFER "Enable adaptive ray tracing for radiative transfer" ON)
option(ENZO_USE_HYPRE "Enable HYPRE bindings for implicit solvers" OFF)
option(ENZO_EMISSIVITY "Enable emissivity field allocation" OFF)
# Transitional guard for retired HDF4 option
if (DEFINED ENZO_USE_HDF4 AND NOT "${ENZO_USE_HDF4}" STREQUAL "")
    if (ENZO_USE_HDF4)
        message(FATAL_ERROR
            "ENZO_USE_HDF4 is no longer supported; Enzo 4.0 requires HDF5.")
    else()
        message(WARNING
            "ENZO_USE_HDF4 is deprecated and ignored; Enzo 4.0 unconditionally uses HDF5.")
    endif()
endif()
option(ENZO_BITWISE_IDENTICALITY "Use blocking potential solves for bitwise identicality" OFF)
option(ENZO_GRAVITY_4S "Use 4th order gravity solver" OFF)
option(ENZO_USE_GRACKLE "Enable Grackle chemistry and cooling library" OFF)
option(ENZO_PERFORMANCE "Enable performance and timing measurements" ON)
option(ENZO_LOG2ALLOC "Enable power of 2 block size allocations" OFF)
if (APPLE)
    set(_ENZO_USE_UUID_DEFAULT OFF)
else()
    set(_ENZO_USE_UUID_DEFAULT ON)
endif()
option(ENZO_USE_UUID "Enable UUID functionality" ${_ENZO_USE_UUID_DEFAULT})
option(ENZO_CHECK_FORTRAN_ABI "Enable cross-language GNU LTO Fortran ABI type-mismatch checking" OFF)

# Assemble preprocessor definitions into global variable ENZO_COMPILE_DEFINITIONS
set(ENZO_COMPILE_DEFINITIONS
    LINUX
    H5_USE_16_API
    HAVE_UNISTD_H
    HAVE_SYS_TIME_H
    HAVE_STDLIB_H
    __max_baryons=${ENZO_MAX_BARYONS}
    __max_cpu_per_node=${ENZO_MAX_TASKS_PER_NODE}
    __memory_pool_size=${ENZO_MEMORY_POOL_SIZE}
)

if (ENZO_PRECISION EQUAL 32)
    list(APPEND ENZO_COMPILE_DEFINITIONS CONFIG_BFLOAT_4)
elseif (ENZO_PRECISION EQUAL 64)
    list(APPEND ENZO_COMPILE_DEFINITIONS CONFIG_BFLOAT_8)
else()
    message(FATAL_ERROR "Invalid ENZO_PRECISION value '${ENZO_PRECISION}'. Must be 32 or 64.")
endif()

if (ENZO_PARTICLES EQUAL 32)
    list(APPEND ENZO_COMPILE_DEFINITIONS CONFIG_PFLOAT_4)
elseif (ENZO_PARTICLES EQUAL 64)
    list(APPEND ENZO_COMPILE_DEFINITIONS CONFIG_PFLOAT_8)
elseif (ENZO_PARTICLES EQUAL 128)
    list(APPEND ENZO_COMPILE_DEFINITIONS CONFIG_PFLOAT_16)
else()
    message(FATAL_ERROR "Invalid ENZO_PARTICLES value '${ENZO_PARTICLES}'. Must be 32, 64, or 128.")
endif()

if (ENZO_PARTICLES LESS ENZO_PRECISION)
    message(FATAL_ERROR
        "Invalid precision configuration: ENZO_PARTICLES (${ENZO_PARTICLES}) must be >= "
        "ENZO_PRECISION (${ENZO_PRECISION}); 32-bit coordinates/particles with 64-bit "
        "baryon fields are not supported.")
endif()

if (ENZO_IO_PRECISION EQUAL 32)
    list(APPEND ENZO_COMPILE_DEFINITIONS IO_32)
elseif (ENZO_IO_PRECISION EQUAL 64)
    list(APPEND ENZO_COMPILE_DEFINITIONS IO_64)
else()
    message(FATAL_ERROR "Invalid ENZO_IO_PRECISION value '${ENZO_IO_PRECISION}'. Must be 32 or 64.")
endif()

if (ENZO_USE_MPI)
    list(APPEND ENZO_COMPILE_DEFINITIONS USE_MPI)
endif()

if (ENZO_TASKMAP)
    list(APPEND ENZO_COMPILE_DEFINITIONS TASKMAP ENABLE_TASKMAP)
endif()

if (ENZO_PACKED_MEM)
    list(APPEND ENZO_COMPILE_DEFINITIONS USE_HDF5_OUTPUT_BUFFERING)
endif()

if (ENZO_USE_LCAPERF)
    list(APPEND ENZO_COMPILE_DEFINITIONS USE_LCAPERF)
endif()

if (ENZO_USE_PAPI)
    list(APPEND ENZO_COMPILE_DEFINITIONS USE_PAPI)
endif()

if (ENZO_USE_PYTHON)
    list(APPEND ENZO_COMPILE_DEFINITIONS USE_PYTHON)
endif()

if (ENZO_USE_LIBYT)
    list(APPEND ENZO_COMPILE_DEFINITIONS USE_LIBYT)
    if (ENZO_LIBYT_INTERACTIVE)
        list(APPEND ENZO_COMPILE_DEFINITIONS USE_LIBYT_INTERACTIVE)
    endif()
    if (ENZO_LIBYT_RELOAD)
        list(APPEND ENZO_COMPILE_DEFINITIONS USE_LIBYT_RELOAD)
    endif()
    if (ENZO_LIBYT_JUPYTER)
        list(APPEND ENZO_COMPILE_DEFINITIONS USE_LIBYT_JUPYTER)
    endif()
endif()

if (ENZO_NEW_PROBLEM_TYPES)
    list(APPEND ENZO_COMPILE_DEFINITIONS NEW_PROBLEM_TYPES)
endif()

if (ENZO_OOC_BOUNDARY)
    list(APPEND ENZO_COMPILE_DEFINITIONS OOC_BOUNDARY)
endif()

if (ENZO_TESTING)
    list(APPEND ENZO_COMPILE_DEFINITIONS CONFIG_TESTING)
endif()

if (ENZO_TRANSFER)
    list(APPEND ENZO_COMPILE_DEFINITIONS TRANSFER)
endif()

if (ENZO_USE_HYPRE)
    list(APPEND ENZO_COMPILE_DEFINITIONS USE_HYPRE)
endif()

if (ENZO_EMISSIVITY)
    list(APPEND ENZO_COMPILE_DEFINITIONS EMISSIVITY)
endif()

if (ENZO_BITWISE_IDENTICALITY)
    list(APPEND ENZO_COMPILE_DEFINITIONS BITWISE_IDENTICALITY)
endif()

if (ENZO_GRAVITY_4S)
    list(APPEND ENZO_COMPILE_DEFINITIONS GRAVITY_4S)
endif()

if (ENZO_PERFORMANCE)
    list(APPEND ENZO_COMPILE_DEFINITIONS ENZO_PERFORMANCE)
endif()

if (ENZO_USE_GRACKLE)
    list(APPEND ENZO_COMPILE_DEFINITIONS USE_GRACKLE)
endif()

if (ENZO_LOG2ALLOC)
    list(APPEND ENZO_COMPILE_DEFINITIONS USE_LOG2ALLOC)
endif()

if (ENZO_USE_UUID)
    list(APPEND ENZO_COMPILE_DEFINITIONS USE_UUID)
endif()

if (ENZO_OMP_OFFLOAD)
    if (NOT ENZO_USE_OPENMP)
        message(FATAL_ERROR "ENZO_OMP_OFFLOAD=ON requires ENZO_USE_OPENMP=ON.")
    endif()
    if (ENZO_PARTICLES EQUAL 128)
        message(FATAL_ERROR
            "ENZO_OMP_OFFLOAD=ON is incompatible with ENZO_PARTICLES=128 "
            "(accelerators lack native 128-bit/80-bit long double execution units; "
            "use ENZO_PARTICLES=64, or ENZO_PRECISION=32 with ENZO_PARTICLES=32).")
    endif()
    list(APPEND ENZO_COMPILE_DEFINITIONS ENZO_OMP_OFFLOAD)
    if (ENZO_OMP_UNIFIED_MEMORY)
        list(APPEND ENZO_COMPILE_DEFINITIONS ENZO_OMP_UNIFIED_MEMORY)
    endif()
    if (ENZO_GPU_AWARE_MPI)
        list(APPEND ENZO_COMPILE_DEFINITIONS ENZO_GPU_AWARE_MPI)
    endif()
else()
    if (ENZO_OMP_UNIFIED_MEMORY OR ENZO_GPU_AWARE_MPI)
        message(FATAL_ERROR
            "ENZO_OMP_UNIFIED_MEMORY and ENZO_GPU_AWARE_MPI require ENZO_OMP_OFFLOAD=ON.")
    endif()
    string(TOUPPER "${ENZO_GPU_GRAPHS}" _enzo_gpu_graphs_upper)
    if (_enzo_gpu_graphs_upper STREQUAL "ON")
        message(FATAL_ERROR "ENZO_GPU_GRAPHS=ON requires ENZO_OMP_OFFLOAD=ON.")
    endif()
endif()
