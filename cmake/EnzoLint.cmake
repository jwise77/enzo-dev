# cmake/EnzoLint.cmake
# Optional Google C++ style formatting and linting integration.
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

if (ENZO_CLANG_TIDY)
    set(CMAKE_EXPORT_COMPILE_COMMANDS ON)
    if (ENZO_ENABLE_CLANG_TIDY)
        set(CMAKE_CXX_CLANG_TIDY "${ENZO_CLANG_TIDY}")
        message(STATUS "clang-tidy enabled during C++ compilation: ${ENZO_CLANG_TIDY}")
    endif()
elseif (ENZO_ENABLE_CLANG_TIDY)
    message(WARNING "ENZO_ENABLE_CLANG_TIDY=ON requested, but clang-tidy was not found; skipping.")
endif()

if (ENZO_CLANG_FORMAT)
    if (NOT TARGET format)
        add_custom_target(format
            COMMAND "${CMAKE_SOURCE_DIR}/scripts/enzo-lint.sh" format --all
            WORKING_DIRECTORY "${CMAKE_SOURCE_DIR}"
            COMMENT "Formatting Enzo C/C++/CUDA files with clang-format"
            USES_TERMINAL)
    endif()
    if (NOT TARGET format-check)
        add_custom_target(format-check
            COMMAND "${CMAKE_SOURCE_DIR}/scripts/enzo-lint.sh" format-check --all
            WORKING_DIRECTORY "${CMAKE_SOURCE_DIR}"
            COMMENT "Checking Enzo C/C++/CUDA formatting with clang-format"
            USES_TERMINAL)
    endif()
else()
    message(STATUS "clang-format not found: 'format' and 'format-check' targets disabled")
endif()

if (ENZO_CLANG_TIDY OR _enzo_has_cpplint)
    if (ENZO_CLANG_TIDY)
        set(_enzo_lint_tool_desc "clang-tidy (preferred)")
    else()
        set(_enzo_lint_tool_desc "cpplint (fallback)")
    endif()
    if (NOT TARGET lint)
        add_custom_target(lint
            COMMAND "${CMAKE_SOURCE_DIR}/scripts/enzo-lint.sh" lint
                    --tool auto --build-dir "${CMAKE_BINARY_DIR}" --all
            WORKING_DIRECTORY "${CMAKE_SOURCE_DIR}"
            COMMENT "Linting Enzo C/C++/CUDA files (${_enzo_lint_tool_desc})"
            USES_TERMINAL)
    endif()
else()
    message(STATUS "Neither clang-tidy nor cpplint found: 'lint' target disabled")
endif()
