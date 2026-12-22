add_executable(mahoqc-ci main.cpp)
target_link_libraries(mahoqc-ci PRIVATE mahoqc::ci mahoqc::posthf mahoqc::scf mahoqc::symmetry
    mahoqc::integrals mahoqc::basis mahoqc::system mahoqc::io mahoqc::linalg mahoqc::core mahoqc_warnings)
mahoqc_add_executable_target(mahoqc-ci)

add_executable(test_ci_plan tests/test_plan.cpp)
target_link_libraries(test_ci_plan PRIVATE mahoqc::ci mahoqc::io mahoqc_warnings)
add_test(NAME ci-plan COMMAND test_ci_plan)
set_tests_properties(ci-plan PROPERTIES LABELS "M7;ci")

find_package(Python3 COMPONENTS Interpreter)
if(Python3_Interpreter_FOUND)
    foreach(mode IN ITEMS contract replay labels roundtrip)
        add_test(NAME ci-executable-${mode} COMMAND Python3::Interpreter
            ${CMAKE_CURRENT_SOURCE_DIR}/tests/test_ci.py $<TARGET_FILE:mahoqc-ci>
            $<TARGET_FILE:mahoqc-fcidump> ${mode} ${MAHOQC_ENABLE_BINARY128} ${MAHOQC_ENABLE_MPFR})
        set_tests_properties(ci-executable-${mode} PROPERTIES LABELS "M7;ci")
    endforeach()
endif()
mahoqc_isolate_directory_tests()
