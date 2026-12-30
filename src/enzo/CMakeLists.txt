# src/enzo/CMakeLists.txt

include(${CMAKE_CURRENT_SOURCE_DIR}/sources.cmake)

# Generate metadata files (auto_show_*.C)
generate_auto_show_files("${CMAKE_CURRENT_BINARY_DIR}")

# Include generated auto_show_*.C
set(ENZO_AUTOGEN_SOURCES
    "${CMAKE_CURRENT_BINARY_DIR}/auto_show_config.C"
    "${CMAKE_CURRENT_BINARY_DIR}/auto_show_flags.C"
    "${CMAKE_CURRENT_BINARY_DIR}/auto_show_version.C"
)

set(ENZO_ALL_LIB_SOURCES ${ENZO_CORE_SOURCES} ${ENZO_AUTOGEN_SOURCES})
if (ENZO_GPU_GRAPHS_ENABLED)
    enzo_add_gpu_graph_blob(
        NO_RDC
        OUT_SRC _enzo_ppm_graph_blob_src
        SYMBOL enzo_ppm_blob
        INTEL_SRC "${CMAKE_CURRENT_SOURCE_DIR}/graph/EnzoGraphKernels_PPM.clcpp"
        CUDA_HIP_SRC "${CMAKE_CURRENT_SOURCE_DIR}/graph/EnzoGraphKernels_PPM.cu"
        DEPENDS
            "${CMAKE_CURRENT_SOURCE_DIR}/graph/EnzoGraphKernelCompat.h"
            "${CMAKE_CURRENT_SOURCE_DIR}/graph/GraphKernelUtils.h"
            "${CMAKE_CURRENT_SOURCE_DIR}/graph/EnzoGraphKernels_PPM_Impl.h"
            "${CMAKE_CURRENT_SOURCE_DIR}/ppm/PpmStageHelpers.h"
            "${CMAKE_CURRENT_SOURCE_DIR}/ppm/PpmKernels.h"
            "${CMAKE_CURRENT_SOURCE_DIR}/EnzoDeviceIntrinsics.h"
            "${CMAKE_CURRENT_SOURCE_DIR}/EnzoEOS.h"
            "${CMAKE_SOURCE_DIR}/src/include/EnzoGraphDeviceStd.h"
    )
    list(APPEND ENZO_ALL_LIB_SOURCES "${_enzo_ppm_graph_blob_src}")
    enzo_add_gpu_graph_blob(
        NO_RDC
        OUT_SRC _enzo_mg_graph_blob_src
        SYMBOL enzo_mg_blob
        INTEL_SRC "${CMAKE_CURRENT_SOURCE_DIR}/graph/EnzoGraphKernels_MG.clcpp"
        CUDA_HIP_SRC "${CMAKE_CURRENT_SOURCE_DIR}/graph/EnzoGraphKernels_MG.cu"
        DEPENDS
            "${CMAKE_CURRENT_SOURCE_DIR}/graph/EnzoGraphKernelCompat.h"
            "${CMAKE_CURRENT_SOURCE_DIR}/graph/GraphKernelUtils.h"
            "${CMAKE_CURRENT_SOURCE_DIR}/graph/EnzoGraphKernels_MG_Impl.h"
            "${CMAKE_CURRENT_SOURCE_DIR}/graph/MgDeviceKernels.h"
            "${CMAKE_CURRENT_SOURCE_DIR}/PotentialBatchTypes.h"
            "${CMAKE_CURRENT_SOURCE_DIR}/EnzoDeviceIntrinsics.h"
            "${CMAKE_CURRENT_SOURCE_DIR}/EnzoHollowShell3D.h"
            "${CMAKE_CURRENT_SOURCE_DIR}/EnzoBoxGeometry.h"
            "${CMAKE_SOURCE_DIR}/src/include/EnzoGraphDeviceStd.h"
    )
    list(APPEND ENZO_ALL_LIB_SOURCES "${_enzo_mg_graph_blob_src}")
    enzo_add_gpu_graph_blob(
        NO_RDC
        OUT_SRC _enzo_clock_graph_blob_src
        SYMBOL enzo_clock_blob
        INTEL_SRC "${CMAKE_CURRENT_SOURCE_DIR}/graph/EnzoGraphKernels_Clock.clcpp"
        CUDA_HIP_SRC "${CMAKE_CURRENT_SOURCE_DIR}/graph/EnzoGraphKernels_Clock.cu"
        DEPENDS
            "${CMAKE_CURRENT_SOURCE_DIR}/graph/EnzoGraphKernelCompat.h"
            "${CMAKE_CURRENT_SOURCE_DIR}/graph/EnzoGraphKernels_Clock_Impl.h"
            "${CMAKE_CURRENT_SOURCE_DIR}/graph/HostFreePhysicsMath.h"
            "${CMAKE_CURRENT_SOURCE_DIR}/graph/DeviceSubtreeState.h"
            "${CMAKE_CURRENT_SOURCE_DIR}/CosmologyDevice.h"
            "${CMAKE_CURRENT_SOURCE_DIR}/EnzoAccelKernels.h"
            "${CMAKE_CURRENT_SOURCE_DIR}/EnzoEOS.h"
            "${CMAKE_CURRENT_SOURCE_DIR}/EnzoDeviceIntrinsics.h"
            "${CMAKE_CURRENT_SOURCE_DIR}/ppm/PpmStageHelpers.h"
            "${CMAKE_SOURCE_DIR}/src/include/EnzoGraphDeviceStd.h"
    )
    list(APPEND ENZO_ALL_LIB_SOURCES "${_enzo_clock_graph_blob_src}")
    enzo_add_gpu_graph_blob(
        OUT_SRC _enzo_sched_graph_blob_src
        SYMBOL enzo_sched_blob
        INTEL_SRC "${CMAKE_CURRENT_SOURCE_DIR}/graph/EnzoGraphKernels_Scheduler.clcpp"
        CUDA_HIP_SRC "${CMAKE_CURRENT_SOURCE_DIR}/graph/EnzoGraphKernels_Scheduler.cu"
        DEPENDS
            "${CMAKE_CURRENT_SOURCE_DIR}/graph/EnzoGraphKernelCompat.h"
            "${CMAKE_CURRENT_SOURCE_DIR}/graph/GraphKernelUtils.h"
            "${CMAKE_CURRENT_SOURCE_DIR}/graph/EnzoGraphKernels_Scheduler_Impl.h"
            "${CMAKE_CURRENT_SOURCE_DIR}/graph/HfLevelCacheSnapshots.h"
            "${CMAKE_CURRENT_SOURCE_DIR}/graph/HostFreePhysicsMath.h"
            "${CMAKE_CURRENT_SOURCE_DIR}/graph/DeviceSubtreeState.h"
            "${CMAKE_CURRENT_SOURCE_DIR}/graph/DeviceMorayState.h"
            "${CMAKE_CURRENT_SOURCE_DIR}/graph/MgDeviceKernels.h"
            "${CMAKE_CURRENT_SOURCE_DIR}/PotentialBatchTypes.h"
            "${CMAKE_CURRENT_SOURCE_DIR}/ppm/PpmStageHelpers.h"
            "${CMAKE_CURRENT_SOURCE_DIR}/EnzoDeviceIntrinsics.h"
            "${CMAKE_SOURCE_DIR}/src/include/EnzoGraphDeviceStd.h"
    )
    list(APPEND ENZO_ALL_LIB_SOURCES "${_enzo_sched_graph_blob_src}")
    enzo_add_gpu_graph_blob(
        NO_RDC
        OUT_SRC _enzo_moray_graph_blob_src
        SYMBOL enzo_moray_blob
        INTEL_SRC "${CMAKE_CURRENT_SOURCE_DIR}/graph/EnzoGraphKernels_Moray.clcpp"
        CUDA_HIP_SRC "${CMAKE_CURRENT_SOURCE_DIR}/graph/EnzoGraphKernels_Moray.cu"
        DEPENDS
            "${CMAKE_CURRENT_SOURCE_DIR}/graph/EnzoGraphKernelCompat.h"
            "${CMAKE_CURRENT_SOURCE_DIR}/graph/GraphKernelUtils.h"
            "${CMAKE_CURRENT_SOURCE_DIR}/graph/EnzoGraphKernels_Moray_Impl.h"
            "${CMAKE_CURRENT_SOURCE_DIR}/graph/DeviceMorayState.h"
            "${CMAKE_CURRENT_SOURCE_DIR}/rt/MorayDeviceKernels.h"
            "${CMAKE_CURRENT_SOURCE_DIR}/rt/PausedRayDeviceKernels.h"
            "${CMAKE_CURRENT_SOURCE_DIR}/EnzoDeviceIntrinsics.h"
            "${CMAKE_CURRENT_SOURCE_DIR}/RadiativeTransferRayTables.h"
            "${CMAKE_CURRENT_SOURCE_DIR}/PhotonPackage.h"
            "${CMAKE_CURRENT_SOURCE_DIR}/PhotonPackageFields.def"
            "${CMAKE_SOURCE_DIR}/src/include/EnzoGraphDeviceStd.h"
    )
    list(APPEND ENZO_ALL_LIB_SOURCES "${_enzo_moray_graph_blob_src}")
    enzo_add_gpu_graph_blob(
        NO_RDC
        OUT_SRC _enzo_sbc_graph_blob_src
        SYMBOL enzo_sbc_blob
        INTEL_SRC "${CMAKE_CURRENT_SOURCE_DIR}/graph/EnzoGraphKernels_SBC.clcpp"
        CUDA_HIP_SRC "${CMAKE_CURRENT_SOURCE_DIR}/graph/EnzoGraphKernels_SBC.cu"
        DEPENDS
            "${CMAKE_CURRENT_SOURCE_DIR}/graph/EnzoGraphKernelCompat.h"
            "${CMAKE_CURRENT_SOURCE_DIR}/graph/GraphKernelUtils.h"
            "${CMAKE_CURRENT_SOURCE_DIR}/graph/EnzoGraphKernels_SBC_Impl.h"
            "${CMAKE_CURRENT_SOURCE_DIR}/graph/kernels/DirectKernels_SbcGrav.h"
            "${CMAKE_CURRENT_SOURCE_DIR}/graph/kernels/DirectKernels_PdfUfg.h"
            "${CMAKE_CURRENT_SOURCE_DIR}/graph/kernels/DirectKernels_ParticleStar.h"
            "${CMAKE_CURRENT_SOURCE_DIR}/graph/kernels/DirectKernels_RhRebin.h"
            "${CMAKE_CURRENT_SOURCE_DIR}/graph/kernels/DirectKernels_HostFree.h"
            "${CMAKE_CURRENT_SOURCE_DIR}/graph/HfLevelCacheSnapshots.h"
            "${CMAKE_CURRENT_SOURCE_DIR}/graph/CflDeviceKernels.h"
            "${CMAKE_CURRENT_SOURCE_DIR}/graph/ParticleStarDeviceKernels.h"
            "${CMAKE_CURRENT_SOURCE_DIR}/graph/PdfDeviceKernels.h"
            "${CMAKE_CURRENT_SOURCE_DIR}/graph/RhDeviceKernels.h"
            "${CMAKE_CURRENT_SOURCE_DIR}/graph/RhSubtreeDeviceKernels.h"
            "${CMAKE_CURRENT_SOURCE_DIR}/graph/RebinDeviceKernels.h"
            "${CMAKE_CURRENT_SOURCE_DIR}/particles/DistributedSphereDeviceKernels.h"
            "${CMAKE_CURRENT_SOURCE_DIR}/particles/EnzoMorton3D.h"
            "${CMAKE_CURRENT_SOURCE_DIR}/graph/SbcDeviceKernels.h"
            "${CMAKE_CURRENT_SOURCE_DIR}/graph/UfgDeviceKernels.h"
            "${CMAKE_CURRENT_SOURCE_DIR}/EnzoAccelKernels.h"
            "${CMAKE_CURRENT_SOURCE_DIR}/EnzoBoxGeometry.h"
            "${CMAKE_CURRENT_SOURCE_DIR}/EnzoCICPrimitives.h"
            "${CMAKE_CURRENT_SOURCE_DIR}/EnzoDeviceIntrinsics.h"
            "${CMAKE_CURRENT_SOURCE_DIR}/EnzoHaloCopyBlock.h"
            "${CMAKE_CURRENT_SOURCE_DIR}/EnzoProlongationKernels.h"
            "${CMAKE_CURRENT_SOURCE_DIR}/EnzoHollowShell3D.h"
            "${CMAKE_CURRENT_SOURCE_DIR}/PotentialBatchTypes.h"
            "${CMAKE_CURRENT_SOURCE_DIR}/EnzoEOS.h"
            "${CMAKE_SOURCE_DIR}/src/include/EnzoGraphDeviceStd.h"
    )
    list(APPEND ENZO_ALL_LIB_SOURCES "${_enzo_sbc_graph_blob_src}")
    enzo_add_gpu_graph_blob(
        NO_RDC
        OUT_SRC _enzo_cool_graph_blob_src
        SYMBOL enzo_cool_blob
        INTEL_SRC "${CMAKE_CURRENT_SOURCE_DIR}/graph/EnzoGraphKernels_Cool.clcpp"
        CUDA_HIP_SRC "${CMAKE_CURRENT_SOURCE_DIR}/graph/EnzoGraphKernels_Cool.cu"
        DEPENDS
            "${CMAKE_CURRENT_SOURCE_DIR}/graph/EnzoGraphKernelCompat.h"
            "${CMAKE_CURRENT_SOURCE_DIR}/graph/GraphKernelUtils.h"
            "${CMAKE_CURRENT_SOURCE_DIR}/graph/EnzoGraphKernels_Cool_Impl.h"
            "${CMAKE_CURRENT_SOURCE_DIR}/cooling/RateCoolKernels.h"
            "${CMAKE_CURRENT_SOURCE_DIR}/cooling/RateCoolTypes.h"
            "${CMAKE_CURRENT_SOURCE_DIR}/EnzoDeviceIntrinsics.h"
            "${CMAKE_CURRENT_SOURCE_DIR}/EnzoEOS.h"
            "${CMAKE_SOURCE_DIR}/src/include/EnzoPhysConstants.h"
            "${CMAKE_SOURCE_DIR}/src/include/EnzoGraphDeviceStd.h"
    )
    list(APPEND ENZO_ALL_LIB_SOURCES "${_enzo_cool_graph_blob_src}")
endif()
if (ENZO_TRANSFER)
    list(APPEND ENZO_ALL_LIB_SOURCES ${ENZO_TRANSFER_SOURCES})
endif()
if (ENZO_USE_UUID)
    list(APPEND ENZO_ALL_LIB_SOURCES ${ENZO_UUID_SOURCES})
endif()

# Compile non-vendor Enzo .c sources as C++ so all Enzo targets share C++ precision/format headers
# (third-party uuid/*.c stays isolated C)
set(ENZO_CXX_COMPAT_C_SOURCES
    Mpich_V1_Dims_create.c
    wall_clock.c
)
set_source_files_properties(${ENZO_CXX_COMPAT_C_SOURCES} PROPERTIES LANGUAGE CXX)

# Shared dependency interface for enzo_lib and OpenMP target offload objects
add_library(enzo_lib_deps INTERFACE)
target_link_libraries(enzo_lib_deps INTERFACE enzo_core)
target_compile_definitions(enzo_lib_deps INTERFACE
    ${ENZO_COMPILE_DEFINITIONS}
    ENZO_DEFAULT_INPUT_DIR="${PROJECT_SOURCE_DIR}/input"
)
target_include_directories(enzo_lib_deps INTERFACE
    ${CMAKE_CURRENT_BINARY_DIR}
    ${CMAKE_CURRENT_SOURCE_DIR}
)

target_link_libraries(enzo_lib_deps INTERFACE ${HDF5_LIBRARIES})
target_include_directories(enzo_lib_deps INTERFACE ${HDF5_INCLUDE_DIRS})

if (ENZO_USE_MPI)
    target_link_libraries(enzo_lib_deps INTERFACE MPI::MPI_CXX MPI::MPI_Fortran)
endif()

if (ENZO_USE_OPENMP)
    target_link_libraries(enzo_lib_deps INTERFACE
        OpenMP::OpenMP_C
        OpenMP::OpenMP_CXX
    )
    if (TARGET OpenMP::OpenMP_Fortran)
        target_link_libraries(enzo_lib_deps INTERFACE OpenMP::OpenMP_Fortran)
    elseif (CMAKE_Fortran_COMPILER_ID STREQUAL "GNU")
        # Enable Fortran OpenMP threadprivate TLS and recursive stack allocation
        # without linking libgomp alongside Clang's libomp (which exports GOMP_*).
        target_compile_options(enzo_lib_deps INTERFACE
            $<$<COMPILE_LANGUAGE:Fortran>:-fopenmp -frecursive>)
    endif()
endif()

if (ENZO_OMP_OFFLOAD)
    target_link_libraries(enzo_lib_deps INTERFACE enzo_omp_offload)
endif()

if (ENZO_USE_GRACKLE)
    if (TARGET Grackle::Grackle)
        target_link_libraries(enzo_lib_deps INTERFACE Grackle::Grackle)
    else()
        target_link_libraries(enzo_lib_deps INTERFACE ${GRACKLE_LIBRARIES})
        target_include_directories(enzo_lib_deps INTERFACE ${GRACKLE_INCLUDE_DIRS})
    endif()
    include(CheckSymbolExists)
    include(CMakePushCheckState)
    cmake_push_check_state(RESET)
    if (TARGET Grackle::Grackle)
        set(CMAKE_REQUIRED_LIBRARIES Grackle::Grackle)
    else()
        set(CMAKE_REQUIRED_INCLUDES "${GRACKLE_INCLUDE_DIRS}")
        set(CMAKE_REQUIRED_LIBRARIES "${GRACKLE_LIBRARIES}")
    endif()
    check_symbol_exists(grimpl_check_consistency_ "grackle.h" ENZO_HAVE_GR_CHECK_CONSISTENCY)
    cmake_pop_check_state()
    if (ENZO_HAVE_GR_CHECK_CONSISTENCY)
        target_compile_definitions(enzo_lib_deps INTERFACE ENZO_HAVE_GR_CHECK_CONSISTENCY=1)
    endif()
endif()

if (ENZO_USE_HYPRE AND TARGET HYPRE::HYPRE)
    target_link_libraries(enzo_lib_deps INTERFACE HYPRE::HYPRE)
elseif (ENZO_USE_HYPRE)
    target_link_libraries(enzo_lib_deps INTERFACE ${HYPRE_LIBRARIES})
    target_include_directories(enzo_lib_deps INTERFACE ${HYPRE_INCLUDE_DIRS})
endif()

if (ENZO_USE_UUID)
    target_link_libraries(enzo_lib_deps INTERFACE ${UUID_LIBRARIES})
    if (UUID_INCLUDE_DIRS)
        target_include_directories(enzo_lib_deps INTERFACE ${UUID_INCLUDE_DIRS})
    endif()
endif()

target_link_libraries(enzo_lib_deps INTERFACE m dl)

if (ENZO_OMP_OFFLOAD)
    # Compile OpenMP target translation units once as an OBJECT library.
    # - Wrap in a static archive for enzo_lib so auxiliary tools (e.g., enzohop) only
    #   pull referenced members and do not inherit DEFINE_STORAGE globals.
    # - Attach raw $<TARGET_OBJECTS:enzo_omp_offload_objs> directly to enzo (and GPU
    #   unit tests) so clang-linker-wrapper always links .llvm.offloading device images
    #   and emits __tgt_register_lib rather than skipping static archive members.
    list(REMOVE_ITEM ENZO_ALL_LIB_SOURCES ${ENZO_OMP_OFFLOAD_SOURCES})
    add_library(enzo_omp_offload_objs OBJECT ${ENZO_OMP_OFFLOAD_SOURCES})
    add_dependencies(enzo_omp_offload_objs enzo_version)
    target_link_libraries(enzo_omp_offload_objs PRIVATE enzo_lib_deps)
    enzo_mark_offload_sources(${ENZO_OMP_OFFLOAD_SOURCES})
    add_library(enzo_omp_offload_lib STATIC $<TARGET_OBJECTS:enzo_omp_offload_objs>)
    target_link_libraries(enzo_omp_offload_lib PUBLIC enzo_lib_deps)
endif()

# Build enzo core library for reuse by tools (enzohop, anyl, etc.)
add_library(enzo_lib STATIC ${ENZO_ALL_LIB_SOURCES})
add_dependencies(enzo_lib enzo_version)
target_link_libraries(enzo_lib PUBLIC enzo_lib_deps)
if (ENZO_OMP_OFFLOAD)
    # Auxiliary targets (e.g., enzohop) link enzo_lib and pull offload members lazily
    # from enzo_omp_offload_lib. Targets that attach raw $<TARGET_OBJECTS:enzo_omp_offload_objs>
    # set ENZO_HAS_DIRECT_OFFLOAD_OBJS=TRUE so clang-linker-wrapper never receives duplicate
    # offload archives alongside raw object files (which triggers nvlink "Internal error:
    # reference to deleted section" on sm_90).
    target_link_libraries(enzo_lib INTERFACE
        $<IF:$<BOOL:$<TARGET_PROPERTY:ENZO_HAS_DIRECT_OFFLOAD_OBJS>>,enzo_omp_offload,enzo_omp_offload_lib>)
    target_link_libraries(enzo_omp_offload_lib PUBLIC enzo_lib)
endif()

# Compiler flags for Fortran
if (CMAKE_Fortran_COMPILER_ID STREQUAL "GNU")
    set_source_files_properties(BlockSolve.F FOF_InitialGuess.F90 FSProb_InitialGuess.F90 FSProb_RadiationSource.F90 FSProb_SetupSystem.F90
        PROPERTIES COMPILE_FLAGS "-fno-second-underscore -std=legacy")
    set_source_files_properties(ffte4X.F90
        PROPERTIES COMPILE_FLAGS "${ENZO_FORTRAN_ALLOW_MISMATCH_FLAG} -w")
endif()

foreach(_enzo_src IN LISTS ENZO_ALL_LIB_SOURCES)
    if (_enzo_src MATCHES "\\.([Ff]|[Ff]90)$")
        get_filename_component(_enzo_fname "${_enzo_src}" NAME)
        set_source_files_properties("${_enzo_src}" APPEND
            PROPERTY COMPILE_DEFINITIONS "ENZO_FORTRAN_FILE=\"${_enzo_fname}\"")
    endif()
endforeach()

# Precompile standard C/C++, MPI, enzo_core precision/format, and stable
# Enzo core headers on host C++ builds.
# Never include global_data.h here because Enzo toggles `DEFINE_STORAGE` per TU.
# Keep Grid.h excluded so routine method edits do not invalidate the PCH.
if (ENZO_ENABLE_PCH
    AND NOT CMAKE_CXX_COMPILER MATCHES "nvcc")
    include(WriteIfDifferent)
    set(_enzo_pch_content
"#ifndef ENZO_PCH_HXX_
#define ENZO_PCH_HXX_
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <cassert>
#include <unistd.h>
#include <execinfo.h>
#include <exception>
#include <vector>
#include \"EnzoTypes.h\"
#include \"EnzoTarget.h\"
#include \"EnzoTraits.h\"
#include \"EnzoFormat.h\"
")
    if (ENZO_USE_MPI)
        string(APPEND _enzo_pch_content "#include <mpi.h>\n")
        # Only precompile <hdf5.h> when MPI is enabled so parallel-HDF5
        # installations never leak <mpi.h> into non-MPI translation units.
        string(APPEND _enzo_pch_content "#include <hdf5.h>\n")
    endif()
    if (ENZO_USE_OPENMP)
        string(APPEND _enzo_pch_content "#include <omp.h>\n")
    endif()
    string(APPEND _enzo_pch_content
"#include \"performance.h\"
#include \"ErrorExceptions.h\"
#include \"macros_and_parameters.h\"
#include \"typedefs.h\"
#include \"Fluxes.h\"
#include \"GridList.h\"
#include \"ExternalBoundary.h\"
#endif
")
    set(_enzo_pch_file "${CMAKE_CURRENT_BINARY_DIR}/enzo_pch.hxx")
    write_if_different("${_enzo_pch_file}" "${_enzo_pch_content}")
    enzo_enable_cxx_pch(enzo_lib "${_enzo_pch_file}")
    if (EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/InitializePythonInterface.C")
        set_source_files_properties(InitializePythonInterface.C PROPERTIES
            SKIP_PRECOMPILE_HEADERS ON
        )
    endif()
    message(STATUS "Host Precompiled Headers (PCH) for enzo_lib: ON")
else()
    message(STATUS "Host Precompiled Headers (PCH) for enzo_lib: OFF")
endif()

if (ENZO_UNITY_BUILD)
    enzo_enable_unity_build(enzo_lib)
    if (NOT ENZO_ENABLE_PCH)
        set_target_properties(enzo_lib PROPERTIES
            UNITY_BUILD_CODE_BEFORE_INCLUDE "#include \"performance.h\"\n"
        )
    endif()
    set(_enzo_unity_skip_sources
        MHD2DTestInitialize.C
        ImplosionInitialize.C
        ProtostellarCollapseInitialize.C
        RadiatingShockInitialize.C
        SedovBlastInitialize.C
        SphericalInfallInitialize.C
        Grid_GalaxySimulationInitializeGrid.C
        TestGravitySphereInitialize.C
        ShockPoolInitialize.C
        WavePoolInitialize.C
        InitializePythonInterface.C
        FOF_ngbtree.C
        FOF_forcetree.C
        FOF_iindexx.C
        FOF_indexx.C
        FOF_selectb.C
        FOF_sort2_flt_int.C
        FOF_sort2_int.C
        CommunicationCombineGrids.C
        CommunicationLoadBalanceGrids.C
        CommunicationPartitionGrid.C
        ComputePotentialFieldLevelZero.C
        ConstructFeedbackZone.C
        CopyZonesFromOldGrids.C
        CreateSmoothedDarkMatterFields.C
        DepositParticleMassFlaggingField.C
        DistributeFeedbackZone.C
        EnzoProblemInitHelpers.C
        EvolveHierarchy.C
        LoadBalanceHilbertCurve.C
        OutputAsParticleData.C
        PrepareDensityField.C
        RadiativeTransferCallFLD.C
        RebuildHierarchy.C
        ReduceFragmentation.C
        SetBoundaryConditions.C
        SetSubgridMarker.C
        UpdateFromFinerGrids.C
        Group_WriteDataHierarchy.C
        OutputDustTemperatureOnly.C
        OutputFromEvolveLevel.C
        OutputPotentialFieldOnly.C
        OutputSmoothedDarkMatterOnly.C
        ProjectToPlane.C
        ProjectToPlane2.C
        ReportMemoryUsage.C
        particles/RankParticleStore.C
        particles/RankParticleDeviceOps.C
        particles/RankParticleRebin.C
        particles/RankParticleKernels.C
        mctp/RankMCTracerStore.C
        mctp/MCTracerAdvect.C
        mctp/MCTracerIO.C
        particles/RankStarChemicalTable.C
        lb/EnzoTopology.C
        lb/EnzoLoadBalanceConfig.C
        lb/EnzoCostModel.C
        lb/EnzoKalmanWarmStart.C
        lb/EnzoLB5Diag.C
        lb/LoadBalanceTopologySFC.C
        lb/EnzoRebuildLoadBalance.C
        rt/EnzoRTCostModel.C
        rt/SuperSourceBuilder.C
        rt/PausedRayMerger.C
        rt/EnzoRTLoadBalance.C
        rt/RTLoadBalanceOverlay.C
        ${ENZO_AUTOGEN_SOURCES}
        ${ENZO_CXX_COMPAT_C_SOURCES}
    )
    if (ENZO_OMP_OFFLOAD)
        list(APPEND _enzo_unity_skip_sources ${ENZO_OMP_OFFLOAD_SOURCES})
    endif()
    set_source_files_properties(${_enzo_unity_skip_sources} PROPERTIES
        SKIP_UNITY_BUILD_INCLUSION ON
    )
    message(STATUS "Unity Build for enzo_lib: ON (batch=${ENZO_UNITY_BUILD_BATCH_SIZE})")
endif()

# Build main enzo executable
add_executable(enzo enzo.C)
target_link_libraries(enzo PRIVATE enzo_lib)
if (ENZO_OMP_OFFLOAD)
    target_sources(enzo PRIVATE $<TARGET_OBJECTS:enzo_omp_offload_objs>)
    set_target_properties(enzo PROPERTIES ENZO_HAS_DIRECT_OFFLOAD_OBJS TRUE)
endif()
