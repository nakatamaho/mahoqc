cmake_minimum_required(VERSION 3.25)

project(
    MahoQC
    VERSION 0.0.0
    DESCRIPTION "Equation-first, source-independent quantum chemistry program"
    LANGUAGES CXX
)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

# Floating-point contraction is disabled for every target. A fused multiply-add
# occurs only where the code requests one. See docs/design/scalar-types.md.
if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
    add_compile_options(-ffp-contract=off)
else()
    message(FATAL_ERROR "No rule to disable floating-point contraction for ${CMAKE_CXX_COMPILER_ID}")
endif()

option(MAHOQC_ENABLE_SANITIZERS "Build with AddressSanitizer and UndefinedBehaviorSanitizer" OFF)
if(MAHOQC_ENABLE_SANITIZERS)
    add_compile_options(-fsanitize=address,undefined -fno-omit-frame-pointer)
    add_link_options(-fsanitize=address,undefined)
endif()

enable_testing()

# Modules are added here, in dependency order, when their milestone starts.
# See docs/design/architecture.md.

# Python is a development tool only. MahoQC builds without it; the repository
# checks and the regression harness are registered when an interpreter exists.
find_package(Python3 COMPONENTS Interpreter)
if(Python3_Interpreter_FOUND)
    add_test(
        NAME repository-policy
        COMMAND ${CMAKE_SOURCE_DIR}/tools/check-repository-policy.sh
        WORKING_DIRECTORY ${CMAKE_SOURCE_DIR}
    )
    add_test(
        NAME doc-link-checker-tests
        COMMAND Python3::Interpreter ${CMAKE_SOURCE_DIR}/tests/test_doc_links.py
        WORKING_DIRECTORY ${CMAKE_SOURCE_DIR}
    )
    add_test(
        NAME markdown-math-checker-tests
        COMMAND Python3::Interpreter ${CMAKE_SOURCE_DIR}/tests/test_markdown_math.py
        WORKING_DIRECTORY ${CMAKE_SOURCE_DIR}
    )
else()
    message(WARNING "Python 3 not found: the repository checks and the regression "
                    "suite are not registered. A milestone cannot be verified with this build.")
endif()
