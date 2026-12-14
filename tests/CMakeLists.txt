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

if (ENZO_TRANSFER)
    enzo_add_unit_test(test_photon_soa_dda
        unit/test_photon_soa_dda.C
        "${CMAKE_SOURCE_DIR}/src/enzo/RadiativeTransferRayTables.C"
        "${CMAKE_SOURCE_DIR}/src/enzo/RadiativeTransferHealpixRoutines64.C"
    )
    if (ENZO_USE_OPENMP)
        target_link_libraries(test_photon_soa_dda PRIVATE OpenMP::OpenMP_CXX)
    endif()
endif()
