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
enzo_add_unit_test(test_directional_sweeps_and_mg
    unit/test_directional_sweeps_and_mg.C
    "${CMAKE_SOURCE_DIR}/src/enzo/mg_prolong.F"
)
if (ENZO_USE_MPI)
    target_link_libraries(test_directional_sweeps_and_mg PRIVATE MPI::MPI_Fortran)
endif()

enzo_add_unit_test(test_subgrid_star_kernels
    unit/test_subgrid_star_kernels.C
    "${CMAKE_SOURCE_DIR}/src/enzo/EnzoSubgridKernels.C"
    "${CMAKE_SOURCE_DIR}/src/enzo/bondi_alpha.C"
    "${CMAKE_SOURCE_DIR}/src/enzo/star_maker_common.F90"
)
if (ENZO_USE_MPI)
    target_link_libraries(test_subgrid_star_kernels PRIVATE MPI::MPI_Fortran)
endif()
enzo_add_unit_test(test_table_bcast_and_param_roundtrip
    unit/test_table_bcast_and_param_roundtrip.C
)
enzo_add_unit_test(test_problem_init_helpers
    unit/test_problem_init_helpers.C
)
if (ENZO_USE_MPI AND MPIEXEC_EXECUTABLE)
    set(_mpi_extra_flags "")
    execute_process(
        COMMAND "${MPIEXEC_EXECUTABLE}" --help
        OUTPUT_VARIABLE _mpi_help_out
        ERROR_VARIABLE _mpi_help_err
        OUTPUT_STRIP_TRAILING_WHITESPACE
    )
    set(_mpi_help "${_mpi_help_out} ${_mpi_help_err}")
    if (_mpi_help MATCHES "--bind-to")
        list(APPEND _mpi_extra_flags --bind-to none)
    endif()
    if (_mpi_help MATCHES "--oversubscribe")
        list(APPEND _mpi_extra_flags --oversubscribe)
    endif()
    add_test(
        NAME test_table_bcast_and_param_roundtrip_mpi2
        COMMAND "${MPIEXEC_EXECUTABLE}" ${_mpi_extra_flags} ${MPIEXEC_NUMPROC_FLAG} 2
                ${MPIEXEC_PREFLAGS} $<TARGET_FILE:test_table_bcast_and_param_roundtrip>
                ${MPIEXEC_POSTFLAGS}
    )
    set_tests_properties(test_table_bcast_and_param_roundtrip_mpi2 PROPERTIES
        ENVIRONMENT "OMP_PROC_BIND=false;OMP_NUM_THREADS=1"
    )
endif()
