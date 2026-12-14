# tests/CMakeLists.txt

function(enzo_add_unit_test name)
    add_executable(${name} ${ARGN})
    target_compile_definitions(${name} PRIVATE ${ENZO_COMPILE_DEFINITIONS})
    target_include_directories(${name} PRIVATE "${CMAKE_SOURCE_DIR}/src/enzo")
    target_link_libraries(${name} PRIVATE enzo_core)
    if (ENZO_USE_MPI)
        target_link_libraries(${name} PRIVATE MPI::MPI_CXX)
    endif()
    if (ENZO_USE_HDF4)
        target_compile_definitions(${name} PRIVATE ENZO_NO_HDF5=1)
    else()
        target_link_libraries(${name} PRIVATE ${HDF5_LIBRARIES})
        target_include_directories(${name} PRIVATE ${HDF5_INCLUDE_DIRS})
    endif()
    add_test(NAME ${name} COMMAND ${name})
endfunction()

enzo_add_unit_test(test_enzo_types unit/test_enzo_types.C)
enzo_add_unit_test(test_enzo_format unit/test_enzo_format.C)
enzo_add_unit_test(test_fortran_abi
    unit/test_fortran_abi.C
    unit/test_fortran_abi_kernel.F90
)
if (ENZO_USE_MPI)
    target_link_libraries(test_fortran_abi PRIVATE MPI::MPI_Fortran)
endif()

enzo_add_unit_test(test_phys_constants_and_geometry
    unit/test_phys_constants_and_geometry.C
    unit/test_phys_const_kernel.F90
    "${CMAKE_SOURCE_DIR}/src/enzo/spline.F"
)
if (ENZO_USE_MPI)
    target_link_libraries(test_phys_constants_and_geometry PRIVATE MPI::MPI_Fortran)
endif()

enzo_add_unit_test(test_enzo_eos unit/test_enzo_eos.C)
enzo_add_unit_test(test_grid_context_and_scratch unit/test_grid_context_and_scratch.C)
