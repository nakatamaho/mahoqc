add_library(mahoqc_frequencies src/frequencies.cpp)
add_library(mahoqc::frequencies ALIAS mahoqc_frequencies)
target_include_directories(mahoqc_frequencies PUBLIC include)
target_link_libraries(mahoqc_frequencies
    PUBLIC mahoqc::core mahoqc::linalg mahoqc::system
    PRIVATE mahoqc_warnings)

add_executable(test_frequencies tests/test_frequencies.cpp)
target_link_libraries(test_frequencies PRIVATE mahoqc::frequencies mahoqc_warnings)
add_test(NAME frequencies-typed COMMAND test_frequencies)
set_tests_properties(frequencies-typed PROPERTIES LABELS "M5;frequencies")
# Both branch gates with planted errors (docs/verification/mp2-gradients.md, "Tests of the gates and the
# optimizer"). The test compiles the source of the module itself, with an observer.
add_executable(test_gates tests/test_gates.cpp)
target_link_libraries(test_gates PRIVATE mahoqc::frequencies mahoqc_warnings)
add_test(NAME frequencies-gates COMMAND test_gates)
set_tests_properties(frequencies-gates PROPERTIES LABELS "M5;M10;frequencies")
mahoqc_isolate_directory_tests()
