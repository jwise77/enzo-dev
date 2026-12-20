# src/enzohop/CMakeLists.txt

include(${CMAKE_CURRENT_SOURCE_DIR}/sources.cmake)

add_executable(enzohop ${ENZOHOP_SOURCES})

target_compile_definitions(enzohop PRIVATE ${ENZO_COMPILE_DEFINITIONS} OMPI_SKIP_MPICXX=1)

target_include_directories(enzohop PRIVATE
    ${CMAKE_CURRENT_SOURCE_DIR}
    ${CMAKE_SOURCE_DIR}/src/enzo
)

if (ENZO_USE_HDF4)
    target_link_libraries(enzohop PRIVATE HDF4::HDF4)
else()
    target_link_libraries(enzohop PRIVATE ${HDF5_LIBRARIES})
    target_include_directories(enzohop PRIVATE ${HDF5_INCLUDE_DIRS})
endif()

if (ENZO_USE_MPI)
    target_link_libraries(enzohop PRIVATE MPI::MPI_CXX MPI::MPI_Fortran)
endif()

target_link_libraries(enzohop PRIVATE enzo_lib m dl)

if (ENZO_ENABLE_PCH AND NOT CMAKE_CXX_COMPILER MATCHES "nvcc")
    include(WriteIfDifferent)
    set(_enzohop_pch_content
"#ifndef ENZOHOP_PCH_HXX_
#define ENZOHOP_PCH_HXX_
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
        string(APPEND _enzohop_pch_content "#include <mpi.h>\n")
        if (NOT ENZO_USE_HDF4)
            string(APPEND _enzohop_pch_content "#include <hdf5.h>\n")
        endif()
    endif()
    string(APPEND _enzohop_pch_content "#endif\n")
    set(_enzohop_pch_file "${CMAKE_CURRENT_BINARY_DIR}/enzohop_pch.hxx")
    write_if_different("${_enzohop_pch_file}" "${_enzohop_pch_content}")
    enzo_enable_cxx_pch(enzohop "${_enzohop_pch_file}")
endif()

if (ENZO_UNITY_BUILD)
    enzo_enable_unity_build(enzohop)
    set_source_files_properties(HopAnalysis.C hop_regroup.C PROPERTIES
        SKIP_UNITY_BUILD_INCLUSION ON
    )
endif()
