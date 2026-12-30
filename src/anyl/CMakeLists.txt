# src/anyl/CMakeLists.txt

include(${CMAKE_CURRENT_SOURCE_DIR}/sources.cmake)

add_executable(anyl ${ANYL_SOURCES})

target_compile_definitions(anyl PRIVATE ${ENZO_COMPILE_DEFINITIONS})

target_include_directories(anyl PRIVATE
    ${CMAKE_CURRENT_SOURCE_DIR}
    ${CMAKE_SOURCE_DIR}/src/enzo
)

target_link_libraries(anyl PRIVATE enzo_lib)

if (ENZO_OMP_OFFLOAD)
    target_sources(anyl PRIVATE
        $<TARGET_OBJECTS:enzo_omp_offload_objs>
        $<TARGET_OBJECTS:enzo_graph_offload_objs>
    )
    set_target_properties(anyl PROPERTIES ENZO_HAS_DIRECT_OFFLOAD_OBJS TRUE)
endif()

if (ENZO_ENABLE_PCH AND NOT CMAKE_CXX_COMPILER MATCHES "nvcc")
    include(WriteIfDifferent)
    set(_anyl_pch_content
"#ifndef ANYL_PCH_HXX_
#define ANYL_PCH_HXX_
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
        string(APPEND _anyl_pch_content "#include <mpi.h>\n")
        string(APPEND _anyl_pch_content "#include <hdf5.h>\n")
    endif()
    if (ENZO_USE_OPENMP)
        string(APPEND _anyl_pch_content "#include <omp.h>\n")
    endif()
    string(APPEND _anyl_pch_content
"#include \"performance.h\"
#include \"ErrorExceptions.h\"
#include \"macros_and_parameters.h\"
#include \"typedefs.h\"
#include \"Fluxes.h\"
#include \"GridList.h\"
#include \"ExternalBoundary.h\"
#endif
")
    set(_anyl_pch_file "${CMAKE_CURRENT_BINARY_DIR}/anyl_pch.hxx")
    write_if_different("${_anyl_pch_file}" "${_anyl_pch_content}")
    enzo_enable_cxx_pch(anyl "${_anyl_pch_file}")
endif()

if (ENZO_UNITY_BUILD)
    enzo_enable_unity_build(anyl)
    set_source_files_properties(AnalyzeCluster.C PROPERTIES
        SKIP_UNITY_BUILD_INCLUSION ON
    )
endif()
