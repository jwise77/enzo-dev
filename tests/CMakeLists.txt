# tests/CMakeLists.txt

function(enzo_add_unit_test name)
    add_executable(${name} ${ARGN})
    target_compile_definitions(${name} PRIVATE ${ENZO_COMPILE_DEFINITIONS})
    target_include_directories(${name} PRIVATE "${CMAKE_SOURCE_DIR}/src/enzo")
    target_link_libraries(${name} PRIVATE enzo_core)
    if (ENZO_USE_MPI)
        target_link_libraries(${name} PRIVATE MPI::MPI_CXX)
    endif()
    if (ENZO_OMP_OFFLOAD)
        target_link_libraries(${name} PRIVATE enzo_omp_offload)
    elseif (ENZO_USE_OPENMP)
        target_link_libraries(${name} PRIVATE OpenMP::OpenMP_CXX)
    endif()
    target_link_libraries(${name} PRIVATE ${HDF5_LIBRARIES})
    target_include_directories(${name} PRIVATE ${HDF5_INCLUDE_DIRS})
    if (ENZO_USE_GRACKLE)
        target_include_directories(${name} PRIVATE ${GRACKLE_INCLUDE_DIRS})
    endif()
    add_test(NAME ${name} COMMAND ${name})
endfunction()

enzo_add_unit_test(test_enzo_types unit/test_enzo_types.C)
enzo_add_unit_test(test_enzo_format unit/test_enzo_format.C)
enzo_add_unit_test(test_pint64_and_overflow unit/test_pint64_and_overflow.C)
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
target_link_libraries(test_table_bcast_and_param_roundtrip PRIVATE enzo_error)
enzo_add_unit_test(test_problem_init_helpers
    unit/test_problem_init_helpers.C
)
add_executable(test_molecular_cloud_init unit/test_molecular_cloud_init.C)
target_link_libraries(test_molecular_cloud_init PRIVATE enzo_lib)
add_test(NAME test_molecular_cloud_init COMMAND test_molecular_cloud_init)
add_executable(test_time_dump_paths unit/test_time_dump_paths.C)
target_link_libraries(test_time_dump_paths PRIVATE enzo_lib)
add_test(NAME test_time_dump_paths COMMAND test_time_dump_paths)

add_executable(test_upstream_issue_fixes unit/test_upstream_issue_fixes.C)
target_link_libraries(test_upstream_issue_fixes PRIVATE enzo_lib)
add_test(NAME test_upstream_issue_fixes COMMAND test_upstream_issue_fixes)

add_executable(test_uvb_table_override unit/test_uvb_table_override.C)
target_link_libraries(test_uvb_table_override PRIVATE enzo_lib)
add_test(NAME test_uvb_table_override COMMAND test_uvb_table_override)

add_executable(test_dcbh_svm_classifier unit/test_dcbh_svm_classifier.C)
target_link_libraries(test_dcbh_svm_classifier PRIVATE enzo_lib)
add_test(
    NAME test_dcbh_svm_classifier
    COMMAND test_dcbh_svm_classifier
    WORKING_DIRECTORY "${CMAKE_SOURCE_DIR}"
)

add_executable(test_sms_yield_tables unit/test_sms_yield_tables.C)
target_link_libraries(test_sms_yield_tables PRIVATE enzo_lib)
add_test(
    NAME test_sms_yield_tables
    COMMAND test_sms_yield_tables
    WORKING_DIRECTORY "${CMAKE_SOURCE_DIR}"
)

add_executable(test_nuclear_cutout_trigger unit/test_nuclear_cutout_trigger.C)
target_link_libraries(test_nuclear_cutout_trigger PRIVATE enzo_lib)
add_test(
    NAME test_nuclear_cutout_trigger
    COMMAND test_nuclear_cutout_trigger
    WORKING_DIRECTORY "${CMAKE_SOURCE_DIR}"
)

find_package(Python3 COMPONENTS Interpreter QUIET)
if (Python3_Interpreter_FOUND)
    execute_process(
        COMMAND "${Python3_EXECUTABLE}" -c "import numpy, h5py"
        RESULT_VARIABLE _enzo_py_h5_rc
        OUTPUT_QUIET ERROR_QUIET
    )
    if (_enzo_py_h5_rc EQUAL 0)
        add_test(
            NAME test_handoff_unit_equivalence
            COMMAND "${Python3_EXECUTABLE}"
                    "${CMAKE_SOURCE_DIR}/tests/handoff/test_unit_equivalence.py"
        )
        add_test(
            NAME test_handoff_uvb_export_closure
            COMMAND "${Python3_EXECUTABLE}"
                    "${CMAKE_SOURCE_DIR}/tests/handoff/test_uvb_export_closure.py"
        )
        add_test(
            NAME test_handoff_svm_parity
            COMMAND "${Python3_EXECUTABLE}"
                    "${CMAKE_SOURCE_DIR}/tests/handoff/test_svm_sms_parity.py"
        )
        set_tests_properties(test_handoff_svm_parity PROPERTIES
            ENVIRONMENT "ENZO_SVM_TEST_BIN=$<TARGET_FILE:test_dcbh_svm_classifier>;ENZO_SMS_TEST_BIN=$<TARGET_FILE:test_sms_yield_tables>"
        )
        add_test(
            NAME test_handoff_cutout_conservation
            COMMAND "${Python3_EXECUTABLE}"
                    "${CMAKE_SOURCE_DIR}/tests/handoff/test_cutout_conservation.py"
        )
    endif()
endif()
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
        NAME test_uvb_table_override_mpi2
        COMMAND "${MPIEXEC_EXECUTABLE}" ${_mpi_extra_flags} ${MPIEXEC_NUMPROC_FLAG} 2
                ${MPIEXEC_PREFLAGS} $<TARGET_FILE:test_uvb_table_override>
                ${MPIEXEC_POSTFLAGS}
    )
    set_tests_properties(test_uvb_table_override_mpi2 PROPERTIES
        ENVIRONMENT "OMP_PROC_BIND=false;OMP_NUM_THREADS=1"
    )
    add_test(
        NAME test_dcbh_svm_classifier_mpi2
        COMMAND "${MPIEXEC_EXECUTABLE}" ${_mpi_extra_flags} ${MPIEXEC_NUMPROC_FLAG} 2
                ${MPIEXEC_PREFLAGS} $<TARGET_FILE:test_dcbh_svm_classifier>
                ${MPIEXEC_POSTFLAGS}
        WORKING_DIRECTORY "${CMAKE_SOURCE_DIR}"
    )
    set_tests_properties(test_dcbh_svm_classifier_mpi2 PROPERTIES
        ENVIRONMENT "OMP_PROC_BIND=false;OMP_NUM_THREADS=1"
    )
    add_test(
        NAME test_sms_yield_tables_mpi2
        COMMAND "${MPIEXEC_EXECUTABLE}" ${_mpi_extra_flags} ${MPIEXEC_NUMPROC_FLAG} 2
                ${MPIEXEC_PREFLAGS} $<TARGET_FILE:test_sms_yield_tables>
                ${MPIEXEC_POSTFLAGS}
        WORKING_DIRECTORY "${CMAKE_SOURCE_DIR}"
    )
    set_tests_properties(test_sms_yield_tables_mpi2 PROPERTIES
        ENVIRONMENT "OMP_PROC_BIND=false;OMP_NUM_THREADS=1"
    )
    add_test(
        NAME test_nuclear_cutout_trigger_mpi2
        COMMAND "${MPIEXEC_EXECUTABLE}" ${_mpi_extra_flags} ${MPIEXEC_NUMPROC_FLAG} 2
                ${MPIEXEC_PREFLAGS} $<TARGET_FILE:test_nuclear_cutout_trigger>
                ${MPIEXEC_POSTFLAGS}
        WORKING_DIRECTORY "${CMAKE_SOURCE_DIR}"
    )
    set_tests_properties(test_nuclear_cutout_trigger_mpi2 PROPERTIES
        ENVIRONMENT "OMP_PROC_BIND=false;OMP_NUM_THREADS=1"
    )
    add_test(
        NAME test_table_bcast_and_param_roundtrip_mpi2
        COMMAND "${MPIEXEC_EXECUTABLE}" ${_mpi_extra_flags} ${MPIEXEC_NUMPROC_FLAG} 2
                ${MPIEXEC_PREFLAGS} $<TARGET_FILE:test_table_bcast_and_param_roundtrip>
                ${MPIEXEC_POSTFLAGS}
    )
    set_tests_properties(test_table_bcast_and_param_roundtrip_mpi2 PROPERTIES
        ENVIRONMENT "OMP_PROC_BIND=false;OMP_NUM_THREADS=1"
    )
    add_test(
        NAME test_molecular_cloud_init_mpi2
        COMMAND "${MPIEXEC_EXECUTABLE}" ${_mpi_extra_flags} ${MPIEXEC_NUMPROC_FLAG} 2
                ${MPIEXEC_PREFLAGS} $<TARGET_FILE:test_molecular_cloud_init>
                ${MPIEXEC_POSTFLAGS}
    )
    set_tests_properties(test_molecular_cloud_init_mpi2 PROPERTIES
        ENVIRONMENT "OMP_PROC_BIND=false;OMP_NUM_THREADS=1"
    )
endif()

if (ENZO_TRANSFER)
    add_executable(test_photon_soa_dda unit/test_photon_soa_dda.C)
    target_link_libraries(test_photon_soa_dda PRIVATE enzo_lib)
    add_test(NAME test_photon_soa_dda COMMAND test_photon_soa_dda)

    add_executable(test_rt_load_balance unit/test_rt_load_balance.C)
    target_link_libraries(test_rt_load_balance PRIVATE enzo_lib)
    add_test(NAME test_rt_load_balance COMMAND test_rt_load_balance)
    if (ENZO_USE_MPI AND MPIEXEC_EXECUTABLE)
        add_test(
            NAME test_rt_load_balance_mpi2
            COMMAND "${MPIEXEC_EXECUTABLE}" ${_mpi_extra_flags} ${MPIEXEC_NUMPROC_FLAG} 2
                    ${MPIEXEC_PREFLAGS} $<TARGET_FILE:test_rt_load_balance>
                    ${MPIEXEC_POSTFLAGS}
        )
        set_tests_properties(test_rt_load_balance_mpi2 PROPERTIES
            ENVIRONMENT "OMP_PROC_BIND=false;OMP_NUM_THREADS=1"
        )
        add_test(
            NAME test_rt_load_balance_mpi4
            COMMAND "${MPIEXEC_EXECUTABLE}" ${_mpi_extra_flags} ${MPIEXEC_NUMPROC_FLAG} 4
                    ${MPIEXEC_PREFLAGS} $<TARGET_FILE:test_rt_load_balance>
                    ${MPIEXEC_POSTFLAGS}
        )
        set_tests_properties(test_rt_load_balance_mpi4 PROPERTIES
            ENVIRONMENT "OMP_PROC_BIND=false;OMP_NUM_THREADS=1"
        )
    endif()
endif()

add_executable(test_omp_target_pool_residency unit/test_omp_target_pool_residency.C)
target_link_libraries(test_omp_target_pool_residency PRIVATE enzo_lib)
add_test(NAME test_omp_target_pool_residency COMMAND test_omp_target_pool_residency)

enzo_add_gpu_graph_blob(
    OUT_SRC _enzo_gpu_graph_probe_blob_src
    SYMBOL enzo_probe_blob
    INTEL_SRC "${CMAKE_SOURCE_DIR}/src/enzo/graph/EnzoGraphProbe.clcpp"
    CUDA_HIP_SRC "${CMAKE_SOURCE_DIR}/src/enzo/graph/EnzoGraphProbe.cu"
    DEPENDS
        "${CMAKE_SOURCE_DIR}/src/enzo/graph/EnzoGraphKernelCompat.h"
        "${CMAKE_SOURCE_DIR}/src/enzo/graph/EnzoGraphProbeCommon.h"
)
enzo_add_unit_test(test_gpu_graph_runtime
    unit/test_gpu_graph_runtime.C
    ${_enzo_gpu_graph_probe_blob_src}
)
target_link_libraries(test_gpu_graph_runtime PRIVATE enzo_graph_runtime dl)

enzo_add_unit_test(test_ppm_gpu_graph_parity
    unit/test_ppm_gpu_graph_parity.C
    "${CMAKE_SOURCE_DIR}/src/enzo/graph/PpmLevelGraphCache.C"
)
target_link_libraries(test_ppm_gpu_graph_parity PRIVATE
    enzo_graph_runtime
    enzo_graph_blob_ppm
    enzo_graph_blob_sched
    dl
)

enzo_add_unit_test(test_gravity_gpu_graph_parity
    unit/test_gravity_gpu_graph_parity.C
    "${CMAKE_SOURCE_DIR}/src/enzo/graph/GravityLevelGraphCache.C"
)
target_link_libraries(test_gravity_gpu_graph_parity PRIVATE
    enzo_graph_runtime
    enzo_graph_blob_mg
    enzo_graph_blob_sched
    dl
)

enzo_add_unit_test(test_level_step_gpu_graph
    unit/test_level_step_gpu_graph.C
)
target_link_libraries(test_level_step_gpu_graph PRIVATE
    enzo_graph_level_step
    enzo_graph_blob_clock
    enzo_graph_blob_ppm
    enzo_graph_blob_sched
    dl
)

enzo_add_unit_test(test_host_free_subtree_amr_parity
    unit/test_host_free_subtree_amr_parity.C
    "${CMAKE_SOURCE_DIR}/src/enzo/graph/AdaptiveHostFreeController.C"
    "${CMAKE_SOURCE_DIR}/src/enzo/graph/HostFreeSubtreeEngine.C"
)
target_link_libraries(test_host_free_subtree_amr_parity PRIVATE
    enzo_graph_level_step
    enzo_graph_blob_clock
    enzo_graph_blob_ppm
    enzo_graph_blob_sched
    dl
)

enzo_add_unit_test(test_moray_gpu_graph_parity
    unit/test_moray_gpu_graph_parity.C
    "${CMAKE_SOURCE_DIR}/src/enzo/graph/MorayWavefrontGraph.C"
)
target_link_libraries(test_moray_gpu_graph_parity PRIVATE
    enzo_graph_runtime
    enzo_graph_blob_moray
    enzo_graph_blob_sched
    dl
)

add_executable(test_multigrid_cic_device unit/test_multigrid_cic_device.C)
target_link_libraries(test_multigrid_cic_device PRIVATE enzo_lib)
add_test(NAME test_multigrid_cic_device COMMAND test_multigrid_cic_device)

add_executable(test_ppm_single_source_parity unit/test_ppm_single_source_parity.C)
target_link_libraries(test_ppm_single_source_parity PRIVATE enzo_lib)
add_test(NAME test_ppm_single_source_parity COMMAND test_ppm_single_source_parity)

add_executable(test_rate_cool_device unit/test_rate_cool_device.C)
target_link_libraries(test_rate_cool_device PRIVATE enzo_lib)
add_test(NAME test_rate_cool_device COMMAND test_rate_cool_device)

add_executable(test_star_feedback_device unit/test_star_feedback_device.C)
target_link_libraries(test_star_feedback_device PRIVATE enzo_lib)
add_test(NAME test_star_feedback_device COMMAND test_star_feedback_device)

add_executable(test_gpu_batch_abstractions unit/test_gpu_batch_abstractions.C)
target_link_libraries(test_gpu_batch_abstractions PRIVATE enzo_lib)
add_test(NAME test_gpu_batch_abstractions COMMAND test_gpu_batch_abstractions)

add_executable(test_gpu_graph_abstractions unit/test_gpu_graph_abstractions.C)
target_link_libraries(test_gpu_graph_abstractions PRIVATE enzo_lib)
add_test(NAME test_gpu_graph_abstractions COMMAND test_gpu_graph_abstractions)

add_executable(test_code_review_regressions unit/test_code_review_regressions.C)
target_link_libraries(test_code_review_regressions PRIVATE enzo_lib)
add_test(NAME test_code_review_regressions COMMAND test_code_review_regressions)

add_executable(test_smartstar_and_ap_transfer unit/test_smartstar_and_ap_transfer.C)
target_link_libraries(test_smartstar_and_ap_transfer PRIVATE enzo_lib)
add_test(NAME test_smartstar_and_ap_transfer COMMAND test_smartstar_and_ap_transfer)
if (ENZO_USE_MPI AND MPIEXEC_EXECUTABLE)
    add_test(
        NAME test_smartstar_and_ap_transfer_mpi2
        COMMAND "${MPIEXEC_EXECUTABLE}" ${_mpi_extra_flags} ${MPIEXEC_NUMPROC_FLAG} 2
                ${MPIEXEC_PREFLAGS} $<TARGET_FILE:test_smartstar_and_ap_transfer>
                ${MPIEXEC_POSTFLAGS}
    )
    set_tests_properties(test_smartstar_and_ap_transfer_mpi2 PROPERTIES
        ENVIRONMENT "OMP_PROC_BIND=false;OMP_NUM_THREADS=1"
    )
endif()

add_executable(test_multi_gpu_pdf_rh_parity unit/test_multi_gpu_pdf_rh_parity.C)
target_link_libraries(test_multi_gpu_pdf_rh_parity PRIVATE enzo_lib)
add_test(NAME test_multi_gpu_pdf_rh_parity COMMAND test_multi_gpu_pdf_rh_parity)
add_executable(test_amr_proper_nesting unit/test_amr_proper_nesting.C)
target_link_libraries(test_amr_proper_nesting PRIVATE enzo_lib)
add_test(NAME test_amr_proper_nesting COMMAND test_amr_proper_nesting)
if (ENZO_USE_MPI AND MPIEXEC_EXECUTABLE)
    add_test(
        NAME test_amr_proper_nesting_mpi2
        COMMAND "${MPIEXEC_EXECUTABLE}" ${_mpi_extra_flags} ${MPIEXEC_NUMPROC_FLAG} 2
                ${MPIEXEC_PREFLAGS} $<TARGET_FILE:test_amr_proper_nesting>
                ${MPIEXEC_POSTFLAGS}
    )
    set_tests_properties(test_amr_proper_nesting_mpi2 PROPERTIES
        ENVIRONMENT "OMP_PROC_BIND=false;OMP_NUM_THREADS=1"
    )
endif()
if (ENZO_USE_MPI AND MPIEXEC_EXECUTABLE)
    add_test(
        NAME test_multi_gpu_pdf_rh_parity_mpi2
        COMMAND "${MPIEXEC_EXECUTABLE}" ${_mpi_extra_flags} ${MPIEXEC_NUMPROC_FLAG} 2
                ${MPIEXEC_PREFLAGS} $<TARGET_FILE:test_multi_gpu_pdf_rh_parity>
                ${MPIEXEC_POSTFLAGS}
    )
    set_tests_properties(test_multi_gpu_pdf_rh_parity_mpi2 PROPERTIES
        ENVIRONMENT "OMP_PROC_BIND=false;OMP_NUM_THREADS=1"
    )
    add_test(
        NAME test_multi_gpu_pdf_rh_parity_mpi4
        COMMAND "${MPIEXEC_EXECUTABLE}" ${_mpi_extra_flags} ${MPIEXEC_NUMPROC_FLAG} 4
                ${MPIEXEC_PREFLAGS} $<TARGET_FILE:test_multi_gpu_pdf_rh_parity>
                ${MPIEXEC_POSTFLAGS}
    )
    set_tests_properties(test_multi_gpu_pdf_rh_parity_mpi4 PROPERTIES
        ENVIRONMENT "OMP_PROC_BIND=false;OMP_NUM_THREADS=1"
    )
endif()

add_executable(test_mpi3_comm unit/test_mpi3_comm.C)
target_link_libraries(test_mpi3_comm PRIVATE enzo_lib)
add_test(NAME test_mpi3_comm COMMAND test_mpi3_comm)
if (ENZO_USE_MPI AND MPIEXEC_EXECUTABLE)
    add_test(
        NAME test_mpi3_comm_mpi2
        COMMAND "${MPIEXEC_EXECUTABLE}" ${_mpi_extra_flags} ${MPIEXEC_NUMPROC_FLAG} 2
                ${MPIEXEC_PREFLAGS} $<TARGET_FILE:test_mpi3_comm>
                ${MPIEXEC_POSTFLAGS}
    )
    set_tests_properties(test_mpi3_comm_mpi2 PROPERTIES
        ENVIRONMENT "OMP_PROC_BIND=false;OMP_NUM_THREADS=1"
    )
    add_test(
        NAME test_mpi3_comm_mpi4
        COMMAND "${MPIEXEC_EXECUTABLE}" ${_mpi_extra_flags} ${MPIEXEC_NUMPROC_FLAG} 4
                ${MPIEXEC_PREFLAGS} $<TARGET_FILE:test_mpi3_comm>
                ${MPIEXEC_POSTFLAGS}
    )
    set_tests_properties(test_mpi3_comm_mpi4 PROPERTIES
        ENVIRONMENT "OMP_PROC_BIND=false;OMP_NUM_THREADS=1"
    )
endif()

add_executable(test_rk_mhd_single_source_parity unit/test_rk_mhd_single_source_parity.C)
target_link_libraries(test_rk_mhd_single_source_parity PRIVATE enzo_lib)
add_test(NAME test_rk_mhd_single_source_parity COMMAND test_rk_mhd_single_source_parity)

add_executable(test_rk_accuracy_and_convergence unit/test_rk_accuracy_and_convergence.C)
target_link_libraries(test_rk_accuracy_and_convergence PRIVATE enzo_lib)
add_test(NAME test_rk_accuracy_and_convergence COMMAND test_rk_accuracy_and_convergence)

add_executable(test_adaptive_boris unit/test_adaptive_boris.C)
target_link_libraries(test_adaptive_boris PRIVATE enzo_lib)
add_test(NAME test_adaptive_boris COMMAND test_adaptive_boris)
if (ENZO_USE_MPI AND MPIEXEC_EXECUTABLE)
    add_test(
        NAME test_rk_mhd_single_source_parity_mpi2
        COMMAND "${MPIEXEC_EXECUTABLE}" ${_mpi_extra_flags} ${MPIEXEC_NUMPROC_FLAG} 2
                ${MPIEXEC_PREFLAGS} $<TARGET_FILE:test_rk_mhd_single_source_parity>
                ${MPIEXEC_POSTFLAGS}
    )
    set_tests_properties(test_rk_mhd_single_source_parity_mpi2 PROPERTIES
        ENVIRONMENT "OMP_PROC_BIND=false;OMP_NUM_THREADS=1"
    )
endif()

add_executable(test_rank_particle_store unit/test_rank_particle_store.C)
target_link_libraries(test_rank_particle_store PRIVATE enzo_lib)
add_test(NAME test_rank_particle_store COMMAND test_rank_particle_store)

add_executable(test_particle_true_deletion_ids unit/test_particle_true_deletion_ids.C)
target_link_libraries(test_particle_true_deletion_ids PRIVATE enzo_lib)
add_test(NAME test_particle_true_deletion_ids COMMAND test_particle_true_deletion_ids)

add_executable(test_rank_particle_io unit/test_rank_particle_io.C)
target_link_libraries(test_rank_particle_io PRIVATE enzo_lib)
add_test(NAME test_rank_particle_io COMMAND test_rank_particle_io)

add_executable(test_rank_particle_rebin_nbx unit/test_rank_particle_rebin_nbx.C)
target_link_libraries(test_rank_particle_rebin_nbx PRIVATE enzo_lib)
add_test(NAME test_rank_particle_rebin_nbx COMMAND test_rank_particle_rebin_nbx)

add_executable(test_rank_particle_kernels unit/test_rank_particle_kernels.C)
target_link_libraries(test_rank_particle_kernels PRIVATE enzo_lib)
add_test(NAME test_rank_particle_kernels COMMAND test_rank_particle_kernels)

add_executable(test_acceleration_boundary unit/test_acceleration_boundary.C)
target_link_libraries(test_acceleration_boundary PRIVATE enzo_lib)
add_test(NAME test_acceleration_boundary COMMAND test_acceleration_boundary)

add_executable(test_distributed_sphere_engine unit/test_distributed_sphere_engine.C)
target_link_libraries(test_distributed_sphere_engine PRIVATE enzo_lib)
add_test(NAME test_distributed_sphere_engine COMMAND test_distributed_sphere_engine)

add_executable(test_distributed_source_let unit/test_distributed_source_let.C)
target_link_libraries(test_distributed_source_let PRIVATE enzo_lib)
add_test(NAME test_distributed_source_let COMMAND test_distributed_source_let)

add_executable(test_topology_load_balance unit/test_topology_load_balance.C)
target_link_libraries(test_topology_load_balance PRIVATE enzo_lib)
add_test(NAME test_topology_load_balance COMMAND test_topology_load_balance)

add_executable(test_monte_carlo_tracers unit/test_monte_carlo_tracers.C)
target_link_libraries(test_monte_carlo_tracers PRIVATE enzo_lib)
add_test(NAME test_monte_carlo_tracers COMMAND test_monte_carlo_tracers)

if (ENZO_USE_MPI AND MPIEXEC_EXECUTABLE)
    add_test(
        NAME test_rank_particle_kernels_mpi2
        COMMAND "${MPIEXEC_EXECUTABLE}" ${_mpi_extra_flags} ${MPIEXEC_NUMPROC_FLAG} 2
                ${MPIEXEC_PREFLAGS} $<TARGET_FILE:test_rank_particle_kernels>
                ${MPIEXEC_POSTFLAGS}
    )
    set_tests_properties(test_rank_particle_kernels_mpi2 PROPERTIES
        ENVIRONMENT "OMP_PROC_BIND=false;OMP_NUM_THREADS=1"
    )
    add_test(
        NAME test_rank_particle_kernels_mpi4
        COMMAND "${MPIEXEC_EXECUTABLE}" ${_mpi_extra_flags} ${MPIEXEC_NUMPROC_FLAG} 4
                ${MPIEXEC_PREFLAGS} $<TARGET_FILE:test_rank_particle_kernels>
                ${MPIEXEC_POSTFLAGS}
    )
    set_tests_properties(test_rank_particle_kernels_mpi4 PROPERTIES
        ENVIRONMENT "OMP_PROC_BIND=false;OMP_NUM_THREADS=1"
    )
    add_test(
        NAME test_rank_particle_rebin_nbx_mpi2
        COMMAND "${MPIEXEC_EXECUTABLE}" ${_mpi_extra_flags} ${MPIEXEC_NUMPROC_FLAG} 2
                ${MPIEXEC_PREFLAGS} $<TARGET_FILE:test_rank_particle_rebin_nbx>
                ${MPIEXEC_POSTFLAGS}
    )
    set_tests_properties(test_rank_particle_rebin_nbx_mpi2 PROPERTIES
        ENVIRONMENT "OMP_PROC_BIND=false;OMP_NUM_THREADS=1"
    )
    add_test(
        NAME test_rank_particle_rebin_nbx_mpi4
        COMMAND "${MPIEXEC_EXECUTABLE}" ${_mpi_extra_flags} ${MPIEXEC_NUMPROC_FLAG} 4
                ${MPIEXEC_PREFLAGS} $<TARGET_FILE:test_rank_particle_rebin_nbx>
                ${MPIEXEC_POSTFLAGS}
    )
    set_tests_properties(test_rank_particle_rebin_nbx_mpi4 PROPERTIES
        ENVIRONMENT "OMP_PROC_BIND=false;OMP_NUM_THREADS=1"
    )
    add_test(
        NAME test_particle_true_deletion_ids_mpi2
        COMMAND "${MPIEXEC_EXECUTABLE}" ${_mpi_extra_flags} ${MPIEXEC_NUMPROC_FLAG} 2
                ${MPIEXEC_PREFLAGS} $<TARGET_FILE:test_particle_true_deletion_ids>
                ${MPIEXEC_POSTFLAGS}
    )
    set_tests_properties(test_particle_true_deletion_ids_mpi2 PROPERTIES
        ENVIRONMENT "OMP_PROC_BIND=false;OMP_NUM_THREADS=1"
    )
    add_test(
        NAME test_particle_true_deletion_ids_mpi4
        COMMAND "${MPIEXEC_EXECUTABLE}" ${_mpi_extra_flags} ${MPIEXEC_NUMPROC_FLAG} 4
                ${MPIEXEC_PREFLAGS} $<TARGET_FILE:test_particle_true_deletion_ids>
                ${MPIEXEC_POSTFLAGS}
    )
    set_tests_properties(test_particle_true_deletion_ids_mpi4 PROPERTIES
        ENVIRONMENT "OMP_PROC_BIND=false;OMP_NUM_THREADS=1"
    )
    add_test(
        NAME test_rank_particle_io_mpi2
        COMMAND "${MPIEXEC_EXECUTABLE}" ${_mpi_extra_flags} ${MPIEXEC_NUMPROC_FLAG} 2
                ${MPIEXEC_PREFLAGS} $<TARGET_FILE:test_rank_particle_io>
                ${MPIEXEC_POSTFLAGS}
    )
    set_tests_properties(test_rank_particle_io_mpi2 PROPERTIES
        ENVIRONMENT "OMP_PROC_BIND=false;OMP_NUM_THREADS=1"
    )
    add_test(
        NAME test_rank_particle_io_mpi4
        COMMAND "${MPIEXEC_EXECUTABLE}" ${_mpi_extra_flags} ${MPIEXEC_NUMPROC_FLAG} 4
                ${MPIEXEC_PREFLAGS} $<TARGET_FILE:test_rank_particle_io>
                ${MPIEXEC_POSTFLAGS}
    )
    set_tests_properties(test_rank_particle_io_mpi4 PROPERTIES
        ENVIRONMENT "OMP_PROC_BIND=false;OMP_NUM_THREADS=1"
    )
    add_test(
        NAME test_acceleration_boundary_mpi2
        COMMAND "${MPIEXEC_EXECUTABLE}" ${_mpi_extra_flags} ${MPIEXEC_NUMPROC_FLAG} 2
                ${MPIEXEC_PREFLAGS} $<TARGET_FILE:test_acceleration_boundary>
                ${MPIEXEC_POSTFLAGS}
    )
    set_tests_properties(test_acceleration_boundary_mpi2 PROPERTIES
        ENVIRONMENT "OMP_PROC_BIND=false;OMP_NUM_THREADS=1"
    )
    add_test(
        NAME test_distributed_sphere_engine_mpi2
        COMMAND "${MPIEXEC_EXECUTABLE}" ${_mpi_extra_flags} ${MPIEXEC_NUMPROC_FLAG} 2
                ${MPIEXEC_PREFLAGS} $<TARGET_FILE:test_distributed_sphere_engine>
                ${MPIEXEC_POSTFLAGS}
    )
    set_tests_properties(test_distributed_sphere_engine_mpi2 PROPERTIES
        ENVIRONMENT "OMP_PROC_BIND=false;OMP_NUM_THREADS=1"
    )
    add_test(
        NAME test_distributed_sphere_engine_mpi4
        COMMAND "${MPIEXEC_EXECUTABLE}" ${_mpi_extra_flags} ${MPIEXEC_NUMPROC_FLAG} 4
                ${MPIEXEC_PREFLAGS} $<TARGET_FILE:test_distributed_sphere_engine>
                ${MPIEXEC_POSTFLAGS}
    )
    set_tests_properties(test_distributed_sphere_engine_mpi4 PROPERTIES
        ENVIRONMENT "OMP_PROC_BIND=false;OMP_NUM_THREADS=1"
    )
    add_test(
        NAME test_distributed_source_let_mpi2
        COMMAND "${MPIEXEC_EXECUTABLE}" ${_mpi_extra_flags} ${MPIEXEC_NUMPROC_FLAG} 2
                ${MPIEXEC_PREFLAGS} $<TARGET_FILE:test_distributed_source_let>
                ${MPIEXEC_POSTFLAGS}
    )
    set_tests_properties(test_distributed_source_let_mpi2 PROPERTIES
        ENVIRONMENT "OMP_PROC_BIND=false;OMP_NUM_THREADS=1"
    )
    add_test(
        NAME test_distributed_source_let_mpi4
        COMMAND "${MPIEXEC_EXECUTABLE}" ${_mpi_extra_flags} ${MPIEXEC_NUMPROC_FLAG} 4
                ${MPIEXEC_PREFLAGS} $<TARGET_FILE:test_distributed_source_let>
                ${MPIEXEC_POSTFLAGS}
    )
    set_tests_properties(test_distributed_source_let_mpi4 PROPERTIES
        ENVIRONMENT "OMP_PROC_BIND=false;OMP_NUM_THREADS=1"
    )
    add_test(
        NAME test_topology_load_balance_mpi2
        COMMAND "${MPIEXEC_EXECUTABLE}" ${_mpi_extra_flags} ${MPIEXEC_NUMPROC_FLAG} 2
                ${MPIEXEC_PREFLAGS} $<TARGET_FILE:test_topology_load_balance>
                ${MPIEXEC_POSTFLAGS}
    )
    set_tests_properties(test_topology_load_balance_mpi2 PROPERTIES
        ENVIRONMENT "OMP_PROC_BIND=false;OMP_NUM_THREADS=1"
    )
    add_test(
        NAME test_topology_load_balance_mpi4
        COMMAND "${MPIEXEC_EXECUTABLE}" ${_mpi_extra_flags} ${MPIEXEC_NUMPROC_FLAG} 4
                ${MPIEXEC_PREFLAGS} $<TARGET_FILE:test_topology_load_balance>
                ${MPIEXEC_POSTFLAGS}
    )
    set_tests_properties(test_topology_load_balance_mpi4 PROPERTIES
        ENVIRONMENT "OMP_PROC_BIND=false;OMP_NUM_THREADS=1"
    )
    add_test(
        NAME test_monte_carlo_tracers_mpi2
        COMMAND "${MPIEXEC_EXECUTABLE}" ${_mpi_extra_flags} ${MPIEXEC_NUMPROC_FLAG} 2
                ${MPIEXEC_PREFLAGS} $<TARGET_FILE:test_monte_carlo_tracers>
                ${MPIEXEC_POSTFLAGS}
    )
    set_tests_properties(test_monte_carlo_tracers_mpi2 PROPERTIES
        ENVIRONMENT "OMP_PROC_BIND=false;OMP_NUM_THREADS=1"
    )
    add_test(
        NAME test_monte_carlo_tracers_mpi4
        COMMAND "${MPIEXEC_EXECUTABLE}" ${_mpi_extra_flags} ${MPIEXEC_NUMPROC_FLAG} 4
                ${MPIEXEC_PREFLAGS} $<TARGET_FILE:test_monte_carlo_tracers>
                ${MPIEXEC_POSTFLAGS}
    )
    set_tests_properties(test_monte_carlo_tracers_mpi4 PROPERTIES
        ENVIRONMENT "OMP_PROC_BIND=false;OMP_NUM_THREADS=1"
    )
endif()

enzo_add_unit_test(test_chemical_registry unit/test_chemical_registry.C)
target_link_libraries(test_chemical_registry PRIVATE enzo_lib)
if (ENZO_USE_MPI AND MPIEXEC_EXECUTABLE)
    add_test(
        NAME test_chemical_registry_mpi2
        COMMAND "${MPIEXEC_EXECUTABLE}" ${_mpi_extra_flags} ${MPIEXEC_NUMPROC_FLAG} 2
                ${MPIEXEC_PREFLAGS} $<TARGET_FILE:test_chemical_registry>
                ${MPIEXEC_POSTFLAGS}
    )
    set_tests_properties(test_chemical_registry_mpi2 PROPERTIES
        ENVIRONMENT "OMP_PROC_BIND=false;OMP_NUM_THREADS=1"
    )
endif()

enzo_add_unit_test(test_individual_stars unit/test_individual_stars.C)
target_link_libraries(test_individual_stars PRIVATE enzo_lib)
if (ENZO_USE_MPI AND MPIEXEC_EXECUTABLE)
    add_test(
        NAME test_individual_stars_mpi2
        COMMAND "${MPIEXEC_EXECUTABLE}" ${_mpi_extra_flags} ${MPIEXEC_NUMPROC_FLAG} 2
                ${MPIEXEC_PREFLAGS} $<TARGET_FILE:test_individual_stars>
                ${MPIEXEC_POSTFLAGS}
    )
    set_tests_properties(test_individual_stars_mpi2 PROPERTIES
        ENVIRONMENT "OMP_PROC_BIND=false;OMP_NUM_THREADS=1"
    )
    add_test(
        NAME test_individual_stars_mpi4
        COMMAND "${MPIEXEC_EXECUTABLE}" ${_mpi_extra_flags} ${MPIEXEC_NUMPROC_FLAG} 4
                ${MPIEXEC_PREFLAGS} $<TARGET_FILE:test_individual_stars>
                ${MPIEXEC_POSTFLAGS}
    )
    set_tests_properties(test_individual_stars_mpi4 PROPERTIES
        ENVIRONMENT "OMP_PROC_BIND=false;OMP_NUM_THREADS=1"
    )
endif()

enzo_add_unit_test(test_fuv_pe_heating unit/test_fuv_pe_heating.C)
target_link_libraries(test_fuv_pe_heating PRIVATE enzo_lib)
if (ENZO_USE_MPI AND MPIEXEC_EXECUTABLE)
    add_test(
        NAME test_fuv_pe_heating_mpi2
        COMMAND "${MPIEXEC_EXECUTABLE}" ${_mpi_extra_flags} ${MPIEXEC_NUMPROC_FLAG} 2
                ${MPIEXEC_PREFLAGS} $<TARGET_FILE:test_fuv_pe_heating>
                ${MPIEXEC_POSTFLAGS}
    )
    set_tests_properties(test_fuv_pe_heating_mpi2 PROPERTIES
        ENVIRONMENT "OMP_PROC_BIND=false;OMP_NUM_THREADS=1"
    )
    add_test(
        NAME test_fuv_pe_heating_mpi4
        COMMAND "${MPIEXEC_EXECUTABLE}" ${_mpi_extra_flags} ${MPIEXEC_NUMPROC_FLAG} 4
                ${MPIEXEC_PREFLAGS} $<TARGET_FILE:test_fuv_pe_heating>
                ${MPIEXEC_POSTFLAGS}
    )
    set_tests_properties(test_fuv_pe_heating_mpi4 PROPERTIES
        ENVIRONMENT "OMP_PROC_BIND=false;OMP_NUM_THREADS=1"
    )
endif()

add_executable(test_pop3_nsm unit/test_pop3_nsm.C)
target_link_libraries(test_pop3_nsm PRIVATE enzo_lib)
add_test(NAME test_pop3_nsm COMMAND test_pop3_nsm)
if (ENZO_USE_MPI AND MPIEXEC_EXECUTABLE)
    add_test(
        NAME test_pop3_nsm_mpi2
        COMMAND "${MPIEXEC_EXECUTABLE}" ${_mpi_extra_flags} ${MPIEXEC_NUMPROC_FLAG} 2
                ${MPIEXEC_PREFLAGS} $<TARGET_FILE:test_pop3_nsm>
                ${MPIEXEC_POSTFLAGS}
    )
    set_tests_properties(test_pop3_nsm_mpi2 PROPERTIES
        ENVIRONMENT "OMP_PROC_BIND=false;OMP_NUM_THREADS=1"
    )
endif()

enzo_add_unit_test(test_hydro_config_v3 unit/test_hydro_config_v3.C)
enzo_add_unit_test(test_hp_reconstruction unit/test_hp_reconstruction.C)
enzo_add_unit_test(test_hp_transverse_and_ssprk3 unit/test_hp_transverse_and_ssprk3.C)
target_link_libraries(test_hp_transverse_and_ssprk3 PRIVATE enzo_hp_params)
enzo_add_unit_test(test_hp_prolongation_conservation unit/test_hp_prolongation_conservation.C)
target_link_libraries(test_hp_prolongation_conservation PRIVATE enzo_hp_params)
enzo_add_unit_test(test_hp_sensor_and_halos unit/test_hp_sensor_and_halos.C)
target_link_libraries(test_hp_sensor_and_halos PRIVATE enzo_hp_params)
add_executable(test_hp_quantile_and_hot_shock unit/test_hp_quantile_and_hot_shock.C)
target_link_libraries(test_hp_quantile_and_hot_shock PRIVATE enzo_lib)
add_test(NAME test_hp_quantile_and_hot_shock COMMAND test_hp_quantile_and_hot_shock)
if (ENZO_USE_MPI AND MPIEXEC_EXECUTABLE)
    add_test(
        NAME test_hp_quantile_and_hot_shock_mpi2
        COMMAND "${MPIEXEC_EXECUTABLE}" ${_mpi_extra_flags} ${MPIEXEC_NUMPROC_FLAG} 2
                ${MPIEXEC_PREFLAGS} $<TARGET_FILE:test_hp_quantile_and_hot_shock>
                ${MPIEXEC_POSTFLAGS}
    )
    set_tests_properties(test_hp_quantile_and_hot_shock_mpi2 PROPERTIES
        ENVIRONMENT "OMP_PROC_BIND=false;OMP_NUM_THREADS=1"
    )
endif()

add_executable(test_rk_low_mach_riemann unit/test_rk_low_mach_riemann.C)
target_link_libraries(test_rk_low_mach_riemann PRIVATE enzo_lib)
add_test(NAME test_rk_low_mach_riemann COMMAND test_rk_low_mach_riemann)
if (ENZO_USE_MPI AND MPIEXEC_EXECUTABLE)
    add_test(
        NAME test_rk_low_mach_riemann_mpi2
        COMMAND "${MPIEXEC_EXECUTABLE}" ${_mpi_extra_flags} ${MPIEXEC_NUMPROC_FLAG} 2
                ${MPIEXEC_PREFLAGS} $<TARGET_FILE:test_rk_low_mach_riemann>
                ${MPIEXEC_POSTFLAGS}
    )
    set_tests_properties(test_rk_low_mach_riemann_mpi2 PROPERTIES
        ENVIRONMENT "OMP_PROC_BIND=false;OMP_NUM_THREADS=1"
    )
endif()

add_executable(test_rk_mp5_and_cma unit/test_rk_mp5_and_cma.C)
target_link_libraries(test_rk_mp5_and_cma PRIVATE enzo_lib)
add_test(NAME test_rk_mp5_and_cma COMMAND test_rk_mp5_and_cma)
if (ENZO_USE_MPI AND MPIEXEC_EXECUTABLE)
    add_test(
        NAME test_rk_mp5_and_cma_mpi2
        COMMAND "${MPIEXEC_EXECUTABLE}" ${_mpi_extra_flags} ${MPIEXEC_NUMPROC_FLAG} 2
                ${MPIEXEC_PREFLAGS} $<TARGET_FILE:test_rk_mp5_and_cma>
                ${MPIEXEC_POSTFLAGS}
    )
    set_tests_properties(test_rk_mp5_and_cma_mpi2 PROPERTIES
        ENVIRONMENT "OMP_PROC_BIND=false;OMP_NUM_THREADS=1"
    )
endif()

add_executable(test_rk_uct_mhd unit/test_rk_uct_mhd.C)
target_link_libraries(test_rk_uct_mhd PRIVATE enzo_lib)
add_test(NAME test_rk_uct_mhd COMMAND test_rk_uct_mhd)
if (ENZO_USE_MPI AND MPIEXEC_EXECUTABLE)
    add_test(
        NAME test_rk_uct_mhd_mpi2
        COMMAND "${MPIEXEC_EXECUTABLE}" ${_mpi_extra_flags} ${MPIEXEC_NUMPROC_FLAG} 2
                ${MPIEXEC_PREFLAGS} $<TARGET_FILE:test_rk_uct_mhd>
                ${MPIEXEC_POSTFLAGS}
    )
    set_tests_properties(test_rk_uct_mhd_mpi2 PROPERTIES
        ENVIRONMENT "OMP_PROC_BIND=false;OMP_NUM_THREADS=1"
    )
endif()

add_executable(test_rk_conservative_gravity unit/test_rk_conservative_gravity.C)
target_link_libraries(test_rk_conservative_gravity PRIVATE enzo_lib)
add_test(NAME test_rk_conservative_gravity COMMAND test_rk_conservative_gravity)
if (ENZO_USE_MPI AND MPIEXEC_EXECUTABLE)
    add_test(
        NAME test_rk_conservative_gravity_mpi2
        COMMAND "${MPIEXEC_EXECUTABLE}" ${_mpi_extra_flags} ${MPIEXEC_NUMPROC_FLAG} 2
                ${MPIEXEC_PREFLAGS} $<TARGET_FILE:test_rk_conservative_gravity>
                ${MPIEXEC_POSTFLAGS}
    )
    set_tests_properties(test_rk_conservative_gravity_mpi2 PROPERTIES
        ENVIRONMENT "OMP_PROC_BIND=false;OMP_NUM_THREADS=1"
    )
endif()

add_executable(test_rk4_and_subcycle_time_interp unit/test_rk4_and_subcycle_time_interp.C)
target_link_libraries(test_rk4_and_subcycle_time_interp PRIVATE enzo_lib)
add_test(NAME test_rk4_and_subcycle_time_interp COMMAND test_rk4_and_subcycle_time_interp)
if (ENZO_USE_MPI AND MPIEXEC_EXECUTABLE)
    add_test(
        NAME test_rk4_and_subcycle_time_interp_mpi2
        COMMAND "${MPIEXEC_EXECUTABLE}" ${_mpi_extra_flags} ${MPIEXEC_NUMPROC_FLAG} 2
                ${MPIEXEC_PREFLAGS} $<TARGET_FILE:test_rk4_and_subcycle_time_interp>
                ${MPIEXEC_POSTFLAGS}
    )
    set_tests_properties(test_rk4_and_subcycle_time_interp_mpi2 PROPERTIES
        ENVIRONMENT "OMP_PROC_BIND=false;OMP_NUM_THREADS=1"
    )
endif()

add_executable(test_coupled_dust unit/test_coupled_dust.C)
target_link_libraries(test_coupled_dust PRIVATE enzo_lib)
add_test(NAME test_coupled_dust COMMAND test_coupled_dust)
if (ENZO_USE_MPI AND MPIEXEC_EXECUTABLE)
    add_test(
        NAME test_coupled_dust_mpi2
        COMMAND "${MPIEXEC_EXECUTABLE}" ${_mpi_extra_flags} ${MPIEXEC_NUMPROC_FLAG} 2
                ${MPIEXEC_PREFLAGS} $<TARGET_FILE:test_coupled_dust>
                ${MPIEXEC_POSTFLAGS}
    )
    set_tests_properties(test_coupled_dust_mpi2 PROPERTIES
        ENVIRONMENT "OMP_PROC_BIND=false;OMP_NUM_THREADS=1"
    )
endif()

set(_enzo_lib_unit_tests
    test_molecular_cloud_init
    test_time_dump_paths
    test_upstream_issue_fixes
    test_uvb_table_override
    test_dcbh_svm_classifier
    test_sms_yield_tables
    test_nuclear_cutout_trigger
    test_omp_target_pool_residency
    test_multigrid_cic_device
    test_ppm_single_source_parity
    test_rate_cool_device
    test_star_feedback_device
    test_gpu_batch_abstractions
    test_code_review_regressions
    test_smartstar_and_ap_transfer
    test_multi_gpu_pdf_rh_parity
    test_amr_proper_nesting
    test_mpi3_comm
    test_rk_mhd_single_source_parity
    test_rk_accuracy_and_convergence
    test_rank_particle_store
    test_particle_true_deletion_ids
    test_rank_particle_io
    test_rank_particle_rebin_nbx
    test_rank_particle_kernels
    test_acceleration_boundary
    test_distributed_sphere_engine
    test_distributed_source_let
    test_topology_load_balance
    test_monte_carlo_tracers
    test_chemical_registry
    test_individual_stars
    test_fuv_pe_heating
    test_pop3_nsm
    test_hp_quantile_and_hot_shock
    test_rk_low_mach_riemann
    test_rk_mp5_and_cma
    test_rk_uct_mhd
    test_rk_conservative_gravity
    test_rk4_and_subcycle_time_interp
    test_coupled_dust
    test_gpu_graph_abstractions
)
if (ENZO_TRANSFER)
    list(APPEND _enzo_lib_unit_tests
        test_photon_soa_dda
        test_rt_load_balance
    )
endif()

if (ENZO_OMP_OFFLOAD)
    set(_enzo_direct_offload_tests ${_enzo_lib_unit_tests})
    set(_enzo_graph_standalone_tests
        test_gpu_graph_runtime
        test_ppm_gpu_graph_parity
        test_gravity_gpu_graph_parity
        test_level_step_gpu_graph
        test_host_free_subtree_amr_parity
        test_moray_gpu_graph_parity
    )
    if (ENZO_TRANSFER)
        enzo_mark_offload_sources(
            unit/test_photon_soa_dda.C
            unit/test_rt_load_balance.C
        )
    endif()
    foreach(_t IN LISTS _enzo_direct_offload_tests)
        target_sources(${_t} PRIVATE
            $<TARGET_OBJECTS:enzo_omp_offload_objs>
            $<TARGET_OBJECTS:enzo_graph_offload_objs>
        )
        set_target_properties(${_t} PROPERTIES ENZO_HAS_DIRECT_OFFLOAD_OBJS TRUE)
    endforeach()
    foreach(_t IN LISTS _enzo_graph_standalone_tests)
        target_sources(${_t} PRIVATE $<TARGET_OBJECTS:enzo_graph_offload_objs>)
    endforeach()
    set(_enzo_offload_marked_tests
        test_omp_target_pool_residency
        test_multigrid_cic_device
        test_ppm_single_source_parity
        test_rate_cool_device
        test_star_feedback_device
        test_gpu_batch_abstractions
        test_gpu_graph_abstractions
        test_code_review_regressions
        test_smartstar_and_ap_transfer
        test_sms_yield_tables
        test_nuclear_cutout_trigger
        test_multi_gpu_pdf_rh_parity
        test_rk_mhd_single_source_parity
        test_rk_low_mach_riemann
        test_rk_mp5_and_cma
        test_rk_uct_mhd
        test_rk_conservative_gravity
        test_rk4_and_subcycle_time_interp
        test_rk_accuracy_and_convergence
        test_hp_quantile_and_hot_shock
        test_molecular_cloud_init
        test_coupled_dust
    )
    if (ENZO_TRANSFER)
        list(APPEND _enzo_offload_marked_tests
            test_photon_soa_dda
            test_rt_load_balance
        )
    endif()
    enzo_mark_offload_sources(
        unit/test_omp_target_pool_residency.C
        unit/test_gpu_graph_runtime.C
        unit/test_ppm_gpu_graph_parity.C
        unit/test_gravity_gpu_graph_parity.C
        unit/test_level_step_gpu_graph.C
        unit/test_host_free_subtree_amr_parity.C
        unit/test_moray_gpu_graph_parity.C
        unit/test_multigrid_cic_device.C
        unit/test_ppm_single_source_parity.C
        unit/test_rate_cool_device.C
        unit/test_star_feedback_device.C
        unit/test_gpu_batch_abstractions.C
        unit/test_gpu_graph_abstractions.C
        unit/test_code_review_regressions.C
        unit/test_smartstar_and_ap_transfer.C
        unit/test_sms_yield_tables.C
        unit/test_nuclear_cutout_trigger.C
        unit/test_multi_gpu_pdf_rh_parity.C
        unit/test_rk_mhd_single_source_parity.C
        unit/test_rk_low_mach_riemann.C
        unit/test_rk_mp5_and_cma.C
        unit/test_rk_uct_mhd.C
        unit/test_rk_conservative_gravity.C
        unit/test_rk4_and_subcycle_time_interp.C
        unit/test_rk_accuracy_and_convergence.C
        unit/test_hp_quantile_and_hot_shock.C
        unit/test_molecular_cloud_init.C
        unit/test_coupled_dust.C
    )
endif()

# Reuse enzo_lib's host PCH across unit tests that link enzo_lib (skipping
# targets whose test source carries per-file OpenMP offload target flags).
if (ENZO_ENABLE_PCH AND NOT CMAKE_CXX_COMPILER MATCHES "nvcc")
    foreach(_t IN LISTS _enzo_lib_unit_tests)
        if (ENZO_OMP_OFFLOAD AND _t IN_LIST _enzo_offload_marked_tests)
            continue()
        endif()
        target_precompile_headers(${_t} REUSE_FROM enzo_lib)
    endforeach()
endif()
