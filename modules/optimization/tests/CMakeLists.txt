# Typed tests of the optimizer with synthetic providers (docs/verification/
# gradients.md, oracles C and the implementation record of part C): every
# enabled scalar type, mpfr at 256 bits.
add_executable(test_optimization test_optimization.cpp)
target_link_libraries(test_optimization PRIVATE mahoqc::optimization mahoqc_warnings)
add_test(NAME optimization-typed COMMAND test_optimization)
set_tests_properties(optimization-typed PROPERTIES LABELS "M5;optimization")
# The ratio with errors of the energies (docs/verification/mp2-gradients.md, part E).
add_executable(test_energy_errors test_energy_errors.cpp)
target_link_libraries(test_energy_errors PRIVATE mahoqc::optimization mahoqc_warnings)
add_test(NAME optimization-energy-errors COMMAND test_energy_errors)
set_tests_properties(optimization-energy-errors PROPERTIES LABELS "M5;M10;optimization")
# The module boundaries of owner decision D2 and judge decision J2: the
# includes and CMake links of optimization and system.
find_package(Python3 COMPONENTS Interpreter)
if(Python3_Interpreter_FOUND)
    add_test(NAME optimization-module-boundaries
        COMMAND Python3::Interpreter ${CMAKE_CURRENT_SOURCE_DIR}/check_module_boundaries.py ${CMAKE_SOURCE_DIR})
    set_tests_properties(optimization-module-boundaries PROPERTIES LABELS "M5;optimization")
endif()
mahoqc_isolate_directory_tests()
