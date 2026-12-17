add_library(mahoqc_posthf src/transform.cpp)
add_library(mahoqc::posthf ALIAS mahoqc_posthf)
target_include_directories(mahoqc_posthf PUBLIC include)
target_link_libraries(mahoqc_posthf
    PUBLIC mahoqc::core mahoqc::linalg
    PRIVATE mahoqc_warnings)

add_executable(test_mp2_transform tests/test_transform.cpp)
target_include_directories(test_mp2_transform PRIVATE src)
target_link_libraries(test_mp2_transform PRIVATE mahoqc::posthf mahoqc_warnings)
add_test(NAME mp2-transform COMMAND test_mp2_transform)
set_tests_properties(mp2-transform PROPERTIES LABELS "M6;posthf")
if(MAHOQC_ENABLE_MPFR)
    foreach(bits IN ITEMS 257 512)
        add_test(NAME mp2-transform-${bits} COMMAND test_mp2_transform ${bits})
        set_tests_properties(mp2-transform-${bits} PROPERTIES LABELS "M6;posthf")
    endforeach()
endif()
mahoqc_isolate_directory_tests()
