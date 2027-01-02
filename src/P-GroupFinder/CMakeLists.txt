# src/P-GroupFinder/CMakeLists.txt

include(${CMAKE_CURRENT_SOURCE_DIR}/sources.cmake)

set_source_files_properties(${P_GROUPFINDER_SOURCES} PROPERTIES LANGUAGE CXX)

add_executable(P-GroupFinder ${P_GROUPFINDER_SOURCES})
target_link_libraries(P-GroupFinder PRIVATE enzo_core)

target_compile_definitions(P-GroupFinder PRIVATE ${ENZO_COMPILE_DEFINITIONS})

target_include_directories(P-GroupFinder PRIVATE
    ${CMAKE_CURRENT_SOURCE_DIR}
    ${CMAKE_CURRENT_SOURCE_DIR}/nrsrc
    ${CMAKE_SOURCE_DIR}/src/enzo
)

target_compile_definitions(P-GroupFinder PRIVATE USE_HDF5)
target_link_libraries(P-GroupFinder PRIVATE ${HDF5_LIBRARIES})
target_include_directories(P-GroupFinder PRIVATE ${HDF5_INCLUDE_DIRS})

if (ENZO_USE_MPI)
    target_link_libraries(P-GroupFinder PRIVATE MPI::MPI_CXX)
endif()

target_link_libraries(P-GroupFinder PRIVATE m dl)

if (ENZO_ENABLE_PCH AND NOT CMAKE_CXX_COMPILER MATCHES "nvcc")
    include(WriteIfDifferent)
    set(_pgf_pch_content
"#ifndef ENZO_PGROUPFINDER_PCH_HXX_
#define ENZO_PGROUPFINDER_PCH_HXX_
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include \"EnzoTypes.h\"
#include \"EnzoTraits.h\"
#include \"EnzoFormat.h\"
")
    if (ENZO_USE_MPI)
        string(APPEND _pgf_pch_content "#include <mpi.h>\n")
    endif()
    string(APPEND _pgf_pch_content
"#include <hdf5.h>
#endif
")
    set(_pgf_pch_file "${CMAKE_CURRENT_BINARY_DIR}/pgroupfinder_pch.hxx")
    write_if_different("${_pgf_pch_file}" "${_pgf_pch_content}")
    enzo_enable_cxx_pch(P-GroupFinder "${_pgf_pch_file}")
endif()
