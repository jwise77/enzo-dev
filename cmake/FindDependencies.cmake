# cmake/FindDependencies.cmake
# Dependency management for Enzo

list(APPEND CMAKE_MODULE_PATH "${CMAKE_CURRENT_LIST_DIR}")

# HDF5 Dependency
if (ENZO_USE_HDF4)
    find_package(HDF4 REQUIRED)
else()
    find_package(HDF5 REQUIRED COMPONENTS C)
endif()

# MPI Dependency
if (ENZO_USE_MPI)
    find_package(MPI REQUIRED COMPONENTS C CXX Fortran)
    include(CheckCXXSourceCompiles)
    set(_enzo_saved_req_libs "${CMAKE_REQUIRED_LIBRARIES}")
    set(CMAKE_REQUIRED_LIBRARIES MPI::MPI_CXX)
    check_cxx_source_compiles("
#include <mpi.h>
#if !defined(MPI_VERSION) || MPI_VERSION < 3
#error \"Enzo requires MPI-3 or newer (MPI_VERSION >= 3)\"
#endif
int main() { return 0; }
" ENZO_HAVE_MPI3)
    if (NOT ENZO_HAVE_MPI3)
        set(CMAKE_REQUIRED_LIBRARIES "${_enzo_saved_req_libs}")
        message(FATAL_ERROR
            "Enzo requires an MPI-3 or newer library (MPI_VERSION >= 3). "
            "Set -DENZO_USE_MPI=OFF to build without MPI.")
    endif()
    check_cxx_source_compiles("
#include <mpi.h>
int main() {
    MPI_Count sc[1] = {0}, rc[1] = {0};
    MPI_Aint sd[1] = {0}, rd[1] = {0};
    MPI_Request req = MPI_REQUEST_NULL;
    int dummy = 0;
    return MPI_Ineighbor_alltoallv_c(&dummy, sc, sd, MPI_INT, &dummy, rc, rd, MPI_INT,
                                     MPI_COMM_WORLD, &req);
}
" ENZO_HAVE_MPI_LARGE_COUNT)
    set(CMAKE_REQUIRED_LIBRARIES "${_enzo_saved_req_libs}")
    if (ENZO_HAVE_MPI_LARGE_COUNT)
        list(APPEND ENZO_COMPILE_DEFINITIONS ENZO_HAVE_MPI_LARGE_COUNT)
    endif()
endif()

# OpenMP Dependency
if (ENZO_USE_OPENMP)
    if (CMAKE_Fortran_COMPILER_ID STREQUAL CMAKE_CXX_COMPILER_ID)
        find_package(OpenMP REQUIRED COMPONENTS C CXX Fortran)
    else()
        find_package(OpenMP REQUIRED COMPONENTS C CXX)
    endif()
endif()

# UUID Dependency
if (ENZO_USE_UUID)
    find_package(PkgConfig QUIET)
    if (PKG_CONFIG_FOUND)
        pkg_check_modules(UUID uuid)
    endif()
    if (NOT UUID_FOUND)
        find_path(UUID_INCLUDE_DIR NAMES uuid/uuid.h HINTS /usr/include /usr/local/include)
        find_library(UUID_LIBRARY NAMES uuid HINTS /usr/lib /usr/lib64 /usr/local/lib)
        if (UUID_LIBRARY AND UUID_INCLUDE_DIR)
            set(UUID_FOUND TRUE)
            set(UUID_LIBRARIES ${UUID_LIBRARY})
            set(UUID_INCLUDE_DIRS ${UUID_INCLUDE_DIR})
        endif()
    endif()
endif()

# Grackle Dependency
if (ENZO_USE_GRACKLE)
    find_package(Grackle REQUIRED)
endif()

# HYPRE Dependency
if (ENZO_USE_HYPRE)
    find_package(HYPRE REQUIRED)
endif()

# Python Dependency
if (ENZO_USE_PYTHON)
    find_package(Python3 COMPONENTS Interpreter Development REQUIRED)
endif()
