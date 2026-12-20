# src/include/CMakeLists.txt
# Compiled core library providing EnzoTypes.h, EnzoTraits.h,
# EnzoFormat.h/.C, and EnzoParamIO.h/.C across all Enzo targets.

add_library(enzo_core STATIC
    EnzoFormat.C
    EnzoParamIO.C
)

target_include_directories(enzo_core PUBLIC
    "${CMAKE_CURRENT_SOURCE_DIR}"
)

if (NOT ENZO_USE_HDF4 AND HDF5_INCLUDE_DIRS)
    target_include_directories(enzo_core PUBLIC ${HDF5_INCLUDE_DIRS})
endif()

if (ENZO_COMPILE_DEFINITIONS)
    target_compile_definitions(enzo_core PRIVATE ${ENZO_COMPILE_DEFINITIONS})
endif()

if (ENZO_USE_STD_FORMAT_FLAG)
    target_compile_definitions(enzo_core PUBLIC ENZO_USE_STD_FORMAT=1)
else()
    target_compile_definitions(enzo_core PUBLIC ENZO_USE_FMTLIB=1)
    if (TARGET fmt::fmt)
        target_link_libraries(enzo_core PUBLIC fmt::fmt)
    elseif (TARGET fmt::fmt-header-only)
        target_compile_definitions(enzo_core PUBLIC FMT_HEADER_ONLY=1)
        target_link_libraries(enzo_core PUBLIC fmt::fmt-header-only)
    elseif (ENZO_FMT_INCLUDE_DIR)
        target_compile_definitions(enzo_core PUBLIC FMT_HEADER_ONLY=1)
        target_include_directories(enzo_core PUBLIC "${ENZO_FMT_INCLUDE_DIR}")
    endif()
endif()
