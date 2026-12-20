# src/ring/CMakeLists.txt

include(${CMAKE_CURRENT_SOURCE_DIR}/sources.cmake)

set_source_files_properties(../enzo/Mpich_V1_Dims_create.c PROPERTIES LANGUAGE CXX)

add_executable(ring ${RING_SOURCES})
target_link_libraries(ring PRIVATE enzo_core)

target_compile_definitions(ring PRIVATE ${ENZO_COMPILE_DEFINITIONS})

target_include_directories(ring PRIVATE
    ${CMAKE_CURRENT_SOURCE_DIR}
    ${CMAKE_SOURCE_DIR}/src/enzo
)

if (ENZO_USE_HDF4)
    target_link_libraries(ring PRIVATE HDF4::HDF4)
else()
    target_link_libraries(ring PRIVATE ${HDF5_LIBRARIES})
    target_include_directories(ring PRIVATE ${HDF5_INCLUDE_DIRS})
endif()

if (ENZO_USE_MPI)
    target_link_libraries(ring PRIVATE MPI::MPI_CXX)
endif()

target_link_libraries(ring PRIVATE m dl)

if (ENZO_ENABLE_PCH AND NOT CMAKE_CXX_COMPILER MATCHES "nvcc")
    include(WriteIfDifferent)
    set(_ring_pch_content
"#ifndef RING_PCH_HXX_
#define RING_PCH_HXX_
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <vector>
#include \"EnzoTypes.h\"
#include \"EnzoTarget.h\"
#include \"EnzoTraits.h\"
#include \"EnzoFormat.h\"
")
    if (ENZO_USE_MPI)
        string(APPEND _ring_pch_content "#include <mpi.h>\n")
        if (NOT ENZO_USE_HDF4)
            string(APPEND _ring_pch_content "#include <hdf5.h>\n")
        endif()
    endif()
    string(APPEND _ring_pch_content "#endif\n")
    set(_ring_pch_file "${CMAKE_CURRENT_BINARY_DIR}/ring_pch.hxx")
    write_if_different("${_ring_pch_file}" "${_ring_pch_content}")
    enzo_enable_cxx_pch(ring "${_ring_pch_file}")
endif()

if (ENZO_UNITY_BUILD)
    enzo_enable_unity_build(ring)
    set_source_files_properties(../enzo/Mpich_V1_Dims_create.c PROPERTIES
        SKIP_UNITY_BUILD_INCLUSION ON
    )
endif()
