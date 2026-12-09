# The integrals module. Milestone M2, part A: the Boys function and the
# thresholds of docs/design/integrals.md ("Boys function", "Range of the scalar
# type"). The integrals themselves and mahoqc-integrals follow in part B. See
# docs/design/integrals.md.
#
# integrals depends on core, linalg, system, and basis (docs/design/integrals.md,
# "Responsibility and dependencies"); the Boys function needs core only, so the
# other dependencies are linked when the code that uses them is added.

add_library(mahoqc_integrals
    src/boys.cpp
    src/boys_instances.cpp
)
add_library(mahoqc::integrals ALIAS mahoqc_integrals)

target_include_directories(mahoqc_integrals PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/include)
target_compile_features(mahoqc_integrals PUBLIC cxx_std_20)
target_link_libraries(mahoqc_integrals PUBLIC mahoqc::core PRIVATE mahoqc_warnings)

add_subdirectory(tests)
