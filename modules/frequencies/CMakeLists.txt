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
mahoqc_isolate_directory_tests()
