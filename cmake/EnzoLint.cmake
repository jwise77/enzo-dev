# cmake/EnzoLint.cmake
# Optional C/C++/CUDA (Google C++ style) and Fortran formatting/linting integration.
# Never required for normal Enzo builds; registers targets and compile-time
# checks only for tools actually installed on the system.

option(ENZO_ENABLE_CLANG_TIDY "Run clang-tidy during C++ compilation" OFF)

find_program(ENZO_CLANG_FORMAT
    NAMES clang-format clang-format-23 clang-format-20 clang-format-19
          clang-format-18 clang-format-17 clang-format-16 clang-format-15 clang-format-14)

find_program(ENZO_CLANG_TIDY
    NAMES clang-tidy clang-tidy-23 clang-tidy-20 clang-tidy-19
          clang-tidy-18 clang-tidy-17 clang-tidy-16 clang-tidy-15 clang-tidy-14)

find_program(ENZO_CPPLINT NAMES cpplint)
set(_enzo_has_cpplint FALSE)
if (ENZO_CPPLINT)
    set(_enzo_has_cpplint TRUE)
else()
    find_package(Python3 COMPONENTS Interpreter QUIET)
    if (Python3_Interpreter_FOUND)
        execute_process(
            COMMAND "${Python3_EXECUTABLE}" -m cpplint --version
            RESULT_VARIABLE _enzo_cpplint_rc
            OUTPUT_QUIET ERROR_QUIET)
        if (_enzo_cpplint_rc EQUAL 0)
            set(_enzo_has_cpplint TRUE)
            set(ENZO_CPPLINT "${Python3_EXECUTABLE} -m cpplint")
        endif()
    endif()
endif()

find_program(ENZO_FPRETTIFY NAMES fprettify)
set(_enzo_has_fprettify FALSE)
if (ENZO_FPRETTIFY)
    set(_enzo_has_fprettify TRUE)
else()
    find_package(Python3 COMPONENTS Interpreter QUIET)
    if (Python3_Interpreter_FOUND)
        execute_process(
            COMMAND "${Python3_EXECUTABLE}" -m fprettify --version
            RESULT_VARIABLE _enzo_fprettify_rc
            OUTPUT_QUIET ERROR_QUIET)
        if (_enzo_fprettify_rc EQUAL 0)
            set(_enzo_has_fprettify TRUE)
            set(ENZO_FPRETTIFY "${Python3_EXECUTABLE} -m fprettify")
        endif()
    endif()
endif()

find_program(ENZO_FINDENT NAMES findent)

find_program(ENZO_FORTITUDE NAMES fortitude)
set(_enzo_has_fortitude FALSE)
if (ENZO_FORTITUDE)
    set(_enzo_has_fortitude TRUE)
else()
    find_package(Python3 COMPONENTS Interpreter QUIET)
    if (Python3_Interpreter_FOUND)
        execute_process(
            COMMAND "${Python3_EXECUTABLE}" -m fortitude --version
            RESULT_VARIABLE _enzo_fortitude_rc
            OUTPUT_QUIET ERROR_QUIET)
        if (_enzo_fortitude_rc EQUAL 0)
            set(_enzo_has_fortitude TRUE)
            set(ENZO_FORTITUDE "${Python3_EXECUTABLE} -m fortitude")
        endif()
    endif()
endif()

if (ENZO_CLANG_TIDY)
    set(CMAKE_EXPORT_COMPILE_COMMANDS ON)
    if (ENZO_ENABLE_CLANG_TIDY)
        set(CMAKE_CXX_CLANG_TIDY "${ENZO_CLANG_TIDY}")
        message(STATUS "clang-tidy enabled during C++ compilation: ${ENZO_CLANG_TIDY}")
    endif()
elseif (ENZO_ENABLE_CLANG_TIDY)
    message(WARNING "ENZO_ENABLE_CLANG_TIDY=ON requested, but clang-tidy was not found; skipping.")
endif()

# C/C++/CUDA formatting targets
if (ENZO_CLANG_FORMAT)
    if (NOT TARGET format-cpp)
        add_custom_target(format-cpp
            COMMAND "${CMAKE_SOURCE_DIR}/scripts/enzo-lint.sh" format --lang cpp --all
            WORKING_DIRECTORY "${CMAKE_SOURCE_DIR}"
            COMMENT "Formatting Enzo C/C++/CUDA files with clang-format"
            USES_TERMINAL)
    endif()
    if (NOT TARGET format-check-cpp)
        add_custom_target(format-check-cpp
            COMMAND "${CMAKE_SOURCE_DIR}/scripts/enzo-lint.sh" format-check --lang cpp --all
            WORKING_DIRECTORY "${CMAKE_SOURCE_DIR}"
            COMMENT "Checking Enzo C/C++/CUDA formatting with clang-format"
            USES_TERMINAL)
    endif()
else()
    message(STATUS "clang-format not found: 'format-cpp' and 'format-check-cpp' targets disabled")
endif()

# Fortran formatting targets
if (_enzo_has_fprettify OR ENZO_FINDENT)
    set(_enzo_fortran_fmt_opt "")
    if (NOT (_enzo_has_fprettify AND ENZO_FINDENT))
        set(_enzo_fortran_fmt_opt "--optional")
    endif()
    if (NOT _enzo_has_fprettify)
        message(STATUS "fprettify not found: free-form .F90/.f90 formatting skipped")
    endif()
    if (NOT ENZO_FINDENT)
        message(STATUS "findent not found: fixed-form .F/.f formatting skipped")
    endif()
    if (NOT TARGET format-fortran)
        add_custom_target(format-fortran
            COMMAND "${CMAKE_SOURCE_DIR}/scripts/enzo-lint.sh" format --lang fortran --all ${_enzo_fortran_fmt_opt}
            WORKING_DIRECTORY "${CMAKE_SOURCE_DIR}"
            COMMENT "Formatting Enzo Fortran files (fprettify / findent)"
            USES_TERMINAL)
    endif()
    if (NOT TARGET format-check-fortran)
        add_custom_target(format-check-fortran
            COMMAND "${CMAKE_SOURCE_DIR}/scripts/enzo-lint.sh" format-check --lang fortran --all ${_enzo_fortran_fmt_opt}
            WORKING_DIRECTORY "${CMAKE_SOURCE_DIR}"
            COMMENT "Checking Enzo Fortran formatting (fprettify / findent)"
            USES_TERMINAL)
    endif()
else()
    message(STATUS "Neither fprettify nor findent found: 'format-fortran' and 'format-check-fortran' targets disabled")
endif()

# Umbrella formatting targets
if (ENZO_CLANG_FORMAT OR _enzo_has_fprettify OR ENZO_FINDENT)
    if (NOT TARGET format)
        add_custom_target(format
            COMMAND "${CMAKE_SOURCE_DIR}/scripts/enzo-lint.sh" format --lang all --all --optional
            WORKING_DIRECTORY "${CMAKE_SOURCE_DIR}"
            COMMENT "Formatting Enzo C/C++/CUDA and Fortran files"
            USES_TERMINAL)
    endif()
    if (NOT TARGET format-check)
        add_custom_target(format-check
            COMMAND "${CMAKE_SOURCE_DIR}/scripts/enzo-lint.sh" format-check --lang all --all --optional
            WORKING_DIRECTORY "${CMAKE_SOURCE_DIR}"
            COMMENT "Checking Enzo C/C++/CUDA and Fortran formatting"
            USES_TERMINAL)
    endif()
else()
    message(STATUS "No formatting tools found (clang-format, fprettify, findent): 'format' and 'format-check' targets disabled")
endif()

# C/C++/CUDA linting target
if (ENZO_CLANG_TIDY OR _enzo_has_cpplint)
    if (ENZO_CLANG_TIDY)
        set(_enzo_lint_tool_desc "clang-tidy (preferred)")
    else()
        set(_enzo_lint_tool_desc "cpplint (fallback)")
    endif()
    if (NOT TARGET lint-cpp)
        add_custom_target(lint-cpp
            COMMAND "${CMAKE_SOURCE_DIR}/scripts/enzo-lint.sh" lint
                    --lang cpp --tool auto --build-dir "${CMAKE_BINARY_DIR}" --all
            WORKING_DIRECTORY "${CMAKE_SOURCE_DIR}"
            COMMENT "Linting Enzo C/C++/CUDA files (${_enzo_lint_tool_desc})"
            USES_TERMINAL)
    endif()
else()
    message(STATUS "Neither clang-tidy nor cpplint found: 'lint-cpp' target disabled")
endif()

# Fortran linting target
if (_enzo_has_fortitude)
    if (NOT TARGET lint-fortran)
        add_custom_target(lint-fortran
            COMMAND "${CMAKE_SOURCE_DIR}/scripts/enzo-lint.sh" lint
                    --lang fortran --tool fortitude --all
            WORKING_DIRECTORY "${CMAKE_SOURCE_DIR}"
            COMMENT "Linting Enzo free-form Fortran files with fortitude"
            USES_TERMINAL)
    endif()
else()
    message(STATUS "fortitude not found: 'lint-fortran' target disabled")
endif()

# Umbrella linting target
if (ENZO_CLANG_TIDY OR _enzo_has_cpplint OR _enzo_has_fortitude)
    if (NOT TARGET lint)
        add_custom_target(lint
            COMMAND "${CMAKE_SOURCE_DIR}/scripts/enzo-lint.sh" lint
                    --lang all --tool auto --build-dir "${CMAKE_BINARY_DIR}" --all --optional
            WORKING_DIRECTORY "${CMAKE_SOURCE_DIR}"
            COMMENT "Linting Enzo C/C++/CUDA and Fortran files"
            USES_TERMINAL)
    endif()
else()
    message(STATUS "Neither clang-tidy/cpplint nor fortitude found: 'lint' target disabled")
endif()
