# The core module: scalar-type support, mathematical and physical constants,
# units, and error reporting. See docs/design/architecture.md.

add_library(mahoqc_core
    src/constants.cpp
    src/decimal.cpp
    src/error.cpp
    src/math.cpp
    src/numerical_context.cpp
)
add_library(mahoqc::core ALIAS mahoqc_core)

target_include_directories(mahoqc_core PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/include)
target_compile_features(mahoqc_core PUBLIC cxx_std_20)
target_link_libraries(mahoqc_core PUBLIC mahoqc_scalar_types PRIVATE mahoqc_warnings)

add_subdirectory(tests)
