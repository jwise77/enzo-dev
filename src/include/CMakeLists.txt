# src/include/CMakeLists.txt
# Shared header-only core library providing EnzoTypes.h, EnzoTraits.h,
# EnzoFormat.h, and EnzoParamIO.h across all Enzo targets.

add_library(enzo_core INTERFACE)

target_include_directories(enzo_core INTERFACE
    "${CMAKE_CURRENT_SOURCE_DIR}"
)

if (NOT ENZO_USE_HDF4 AND HDF5_INCLUDE_DIRS)
    target_include_directories(enzo_core INTERFACE ${HDF5_INCLUDE_DIRS})
endif()

if (ENZO_USE_STD_FORMAT_FLAG)
    target_compile_definitions(enzo_core INTERFACE ENZO_USE_STD_FORMAT=1)
else()
    target_compile_definitions(enzo_core INTERFACE ENZO_USE_FMTLIB=1 FMT_HEADER_ONLY=1)
    if (TARGET fmt::fmt-header-only)
        target_link_libraries(enzo_core INTERFACE fmt::fmt-header-only)
    elseif (TARGET fmt::fmt)
        target_link_libraries(enzo_core INTERFACE fmt::fmt)
    elseif (ENZO_FMT_INCLUDE_DIR)
        target_include_directories(enzo_core INTERFACE "${ENZO_FMT_INCLUDE_DIR}")
    endif()
endif()
