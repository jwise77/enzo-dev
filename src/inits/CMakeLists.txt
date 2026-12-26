# src/inits/CMakeLists.txt

include(${CMAKE_CURRENT_SOURCE_DIR}/sources.cmake)

set_source_files_properties(../enzo/wall_clock.c PROPERTIES LANGUAGE CXX)

add_executable(inits ${INITS_SOURCES})
target_link_libraries(inits PRIVATE enzo_core)

target_compile_definitions(inits PRIVATE ${ENZO_COMPILE_DEFINITIONS})

target_include_directories(inits PRIVATE
    ${CMAKE_CURRENT_SOURCE_DIR}
    ${CMAKE_SOURCE_DIR}/src/enzo
)

if (CMAKE_Fortran_COMPILER_ID STREQUAL "GNU")
    set_source_files_properties(select_fft.F90 fft90.F90
        PROPERTIES COMPILE_FLAGS "-fno-second-underscore -std=legacy")
    set_source_files_properties(ffte4X.F
        PROPERTIES COMPILE_FLAGS "${ENZO_FORTRAN_ALLOW_MISMATCH_FLAG} -w")
endif()

foreach(_inits_src IN LISTS INITS_SOURCES)
    if (_inits_src MATCHES "\\.([Ff]|[Ff]90)$")
        get_filename_component(_inits_fname "${_inits_src}" NAME)
        set_source_files_properties("${_inits_src}" APPEND
            PROPERTY COMPILE_DEFINITIONS "ENZO_FORTRAN_FILE=\"${_inits_fname}\"")
    endif()
endforeach()

if (ENZO_USE_HDF4)
    target_link_libraries(inits PRIVATE HDF4::HDF4)
else()
    target_link_libraries(inits PRIVATE ${HDF5_LIBRARIES})
    target_include_directories(inits PRIVATE ${HDF5_INCLUDE_DIRS})
endif()

if (ENZO_USE_MPI)
    target_link_libraries(inits PRIVATE MPI::MPI_CXX MPI::MPI_Fortran)
endif()

target_link_libraries(inits PRIVATE m dl)

if (ENZO_ENABLE_PCH AND NOT CMAKE_CXX_COMPILER MATCHES "nvcc")
    include(WriteIfDifferent)
    set(_inits_pch_content
"#ifndef INITS_PCH_HXX_
#define INITS_PCH_HXX_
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
        string(APPEND _inits_pch_content "#include <mpi.h>\n")
        if (NOT ENZO_USE_HDF4)
            string(APPEND _inits_pch_content "#include <hdf5.h>\n")
        endif()
    endif()
    string(APPEND _inits_pch_content "#endif\n")
    set(_inits_pch_file "${CMAKE_CURRENT_BINARY_DIR}/inits_pch.hxx")
    write_if_different("${_inits_pch_file}" "${_inits_pch_content}")
    enzo_enable_cxx_pch(inits "${_inits_pch_file}")
endif()

if (ENZO_UNITY_BUILD)
    enzo_enable_unity_build(inits)
    set_source_files_properties(Main.C enzo_seed.C ../enzo/c_message.C ../enzo/wall_clock.c PROPERTIES
        SKIP_UNITY_BUILD_INCLUSION ON
    )
endif()
